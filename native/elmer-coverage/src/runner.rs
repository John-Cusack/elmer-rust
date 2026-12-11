//! Runs the quick suite: stage each test, run its solver steps in child
//! processes, and fold the child reports into a [`Record`].

use std::fs;
use std::path::{Path, PathBuf};
use std::os::unix::process::CommandExt;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use crate::analyze::{self, sort_blockers};
use crate::child::{failure_lines, fatal_message, ChildReport, Verdict};
use crate::discover::QuickTest;
use crate::record::Record;
use crate::stage::{self, Recipe, Step};

pub struct Config {
    /// The harness binary, re-run as the per-solve child.
    pub exe: PathBuf,
    pub elmergrid: PathBuf,
    /// The pristine `Mesh2D` (an external tool, as Elmer spawns it).
    pub mesh2d: PathBuf,
    pub scratch: PathBuf,
    /// Per solver run.
    pub timeout: Duration,
    /// Delete a staged directory once its test is classified.
    pub clean: bool,
    /// `elmer-mpi-run`, which runs the tests with more than one process
    /// under `mpirun`; without it they are refused as `mpi: np=N`.
    pub mpi_run: Option<PathBuf>,
    /// Grade a match's fields against the golden capture.
    pub fields: Option<crate::fields::FieldCheck>,
}

/// `ELMERSOLVER_STARTINFO`'s first line: the case the test runs.
fn startinfo(dir: &Path) -> Option<String> {
    let text = fs::read_to_string(dir.join("ELMERSOLVER_STARTINFO")).ok()?;
    text.lines().next().map(|l| l.trim().to_string()).filter(|l| !l.is_empty())
}

/// `src/sif.rs:33` out of `thread 'main' panicked at src/sif.rs:33:12:`.
fn panic_location(stderr: &str) -> Option<String> {
    let rest = stderr.lines().find_map(|l| l.split_once("panicked at ").map(|(_, r)| r))?;
    let loc = rest.trim_end_matches(':');
    let mut parts = loc.rsplitn(3, ':');
    let (_col, line, file) = (parts.next()?, parts.next()?, parts.next()?);
    Some(format!("{file}:{line}"))
}

/// The panic line and the message after it.
fn panic_summary(stderr: &str) -> String {
    let mut lines = stderr.lines().skip_while(|l| !l.contains("panicked at "));
    let at = lines.next().unwrap_or("").trim();
    let msg = lines.next().unwrap_or("").trim();
    if at.is_empty() { stderr.lines().next().unwrap_or("").to_string() } else { format!("{at} {msg}") }
}

/// Spawns `exe one ...` and waits up to `limit`.
fn run_child(cfg: &Config, dir: &Path, sif: &str, recipe: &Recipe, static_only: bool) -> ChildReport {
    let out_path = dir.join("child.out");
    let err_path = dir.join("child.err");
    let fail = |detail: String| ChildReport { verdict: Verdict::Error, detail, blockers: vec![], libs: vec![] };
    let (Ok(out), Ok(err)) = (fs::File::create(&out_path), fs::File::create(&err_path)) else {
        return fail("cannot create child output files".into());
    };
    let mut cmd = Command::new("nice");
    cmd.args(["-n", "10"])
        .arg(&cfg.exe)
        .arg("one")
        .arg("--dir")
        .arg(dir)
        .arg("--sif")
        .arg(sif)
        .arg("--modules")
        .arg(recipe.local_modules.join(","))
        .env("OMP_NUM_THREADS", "1")
        .env("RAYON_NUM_THREADS", "1")
        .env("RUST_BACKTRACE", "0")
        .stdin(Stdio::null())
        .stdout(out)
        .stderr(err);
    // The test ran `ViewFactors` before the solver (elmer-physics-heat
    // radiation.rs: the factors then come from the unmodified mesh).
    // Adaptive remeshing spawns `Mesh2D` from the solver (External_ReMesh),
    // found through the `PATH` as Elmer's test macros arrange it.
    if let Some(bin) = cfg.mesh2d.parent() {
        let path = std::env::var_os("PATH").unwrap_or_default();
        let mut dirs = vec![bin.to_path_buf()];
        dirs.extend(std::env::split_paths(&path));
        if let Ok(p) = std::env::join_paths(dirs) {
            cmd.env("PATH", p);
        }
    }
    if recipe.steps.iter().any(|s| matches!(s, Step::ViewFactors)) {
        cmd.env("ELMER_VIEWFACTORS_PRESTEP", "1");
    }
    if static_only {
        cmd.arg("--static");
    }
    let mut child = match cmd.spawn() {
        Ok(c) => c,
        Err(e) => return fail(format!("spawn: {e}")),
    };
    let start = Instant::now();
    let status = loop {
        match child.try_wait() {
            Ok(Some(st)) => break Some(st),
            Ok(None) if start.elapsed() > cfg.timeout => {
                let _ = child.kill();
                let _ = child.wait();
                break None;
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(10)),
            Err(e) => return fail(format!("wait: {e}")),
        }
    };
    let stdout = fs::read_to_string(&out_path).unwrap_or_default();
    let stderr = fs::read_to_string(&err_path).unwrap_or_default();
    let mut report = ChildReport::parse(&stdout);
    match (status, &mut report) {
        (None, r) => {
            let mut r = r.take().unwrap_or_else(|| fail(String::new()));
            r.verdict = Verdict::Error;
            r.detail = format!("timeout after {}s", cfg.timeout.as_secs());
            r.blockers.push("crash: timeout".to_string());
            r
        }
        (Some(_), Some(r)) => r.clone(),
        (Some(st), None) => {
            let mut r = fail(format!("child {st}: {}", panic_summary(&stderr)));
            if let Some(loc) = panic_location(&stderr) {
                r.blockers.push(format!("crash: panic at {loc}"));
            }
            r
        }
    }
}

/// How long a partitioned run may go on after a rank printed a refusal.
const REFUSED_GRACE: Duration = Duration::from_secs(20);

/// One refusal reason of a partitioned run and the ranks that gave it.
#[derive(Debug, PartialEq)]
struct Refusal {
    reason: String,
    ranks: Vec<usize>,
}

/// The `elmer-mpi-run: rank R: refused: <reason>` lines of stderr (or
/// `elmer-mpi-run: refused: <reason>`, without the rank), each reason once,
/// in the order first seen. Every refusing rank prints its own lines
/// before it aborts the job, so the reason is there whichever rank refused.
fn refusal_lines(stderr: &str) -> Vec<Refusal> {
    let mut out: Vec<Refusal> = Vec::new();
    for (head, reason) in stderr.lines().filter_map(|l| l.split_once("refused: ")) {
        let reason = reason.trim();
        let rank = head.split_once("rank ").and_then(|(_, r)| r.trim_end_matches([':', ' ']).parse().ok());
        match out.iter_mut().find(|r| r.reason == reason) {
            Some(r) => r.ranks.extend(rank),
            None => out.push(Refusal { reason: reason.to_string(), ranks: rank.into_iter().collect() }),
        }
    }
    out
}

/// [`refusal_lines`] of the stderr file so far.
fn stderr_refusals(path: &Path) -> Vec<Refusal> {
    refusal_lines(&fs::read_to_string(path).unwrap_or_default())
}

/// The `refused` record of `refusals`, each reason with its ranks, then `note`.
fn refused(refusals: &[Refusal], note: &str) -> ChildReport {
    let detail: Vec<String> = refusals
        .iter()
        .map(|r| match &r.ranks[..] {
            [] => r.reason.clone(),
            [k] => format!("rank {k}: {}", r.reason),
            ks => format!("ranks {}: {}", ks.iter().map(usize::to_string).collect::<Vec<_>>().join(", "), r.reason),
        })
        .collect();
    ChildReport {
        verdict: Verdict::Refused,
        detail: format!("{}{note}", detail.join("; ")),
        blockers: refusals.iter().map(|r| analyze::from_refusal(&r.reason)).collect(),
        libs: vec![],
    }
}

/// `mpirun -np N elmer-mpi-run sif` in `dir`, waiting up to the timeout.
/// Rank 0 writes `TEST.PASSED_N`; the exit codes are `elmer-cli`'s (0
/// solved, 78 refused with `elmer-mpi-run: refused: ...` lines on stderr).
fn run_mpi(cfg: &Config, mpi_run: &Path, dir: &Path, sif: &str, np: u32, recipe: &Recipe) -> ChildReport {
    let fail = |detail: String| ChildReport { verdict: Verdict::Error, detail, blockers: vec![], libs: vec![] };
    let (out_path, err_path) = (dir.join("mpi.out"), dir.join("mpi.err"));
    let (Ok(out), Ok(err)) = (fs::File::create(&out_path), fs::File::create(&err_path)) else {
        return fail("cannot create mpirun output files".into());
    };
    // The O2 `Output File`, for the field check, as the serial child's
    // front end adds it; `elmer-mpi-run` reads the sif itself.
    if let Err(e) = crate::fields::inject_sif(&dir.join(sif), startinfo(dir).as_deref()) {
        return fail(format!("inject Output File into {sif}: {e}"));
    }
    let passed = dir.join(format!("TEST.PASSED_{np}"));
    let _ = fs::remove_file(&passed);
    let mut cmd = Command::new("nice");
    cmd.args(["-n", "10", "mpirun", "--oversubscribe", "-np", &np.to_string()])
        .arg(mpi_run)
        .arg(sif)
        .current_dir(dir)
        .env("HWLOC_COMPONENTS", "-gl")
        .env("OMP_NUM_THREADS", "1")
        .env("RAYON_NUM_THREADS", "1")
        .env("RUST_BACKTRACE", "0")
        .stdin(Stdio::null())
        .stdout(out)
        .stderr(err)
        // Its own process group, so a timeout kills the ranks with mpirun.
        .process_group(0);
    // As for the serial child: the test's ViewFactors step ran, so the
    // radiation factors are not computed from the rewritten mesh.nodes.
    if recipe.steps.iter().any(|s| matches!(s, Step::ViewFactors)) {
        cmd.env("ELMER_VIEWFACTORS_PRESTEP", "1");
    }
    let mut child = match cmd.spawn() {
        Ok(c) => c,
        Err(e) => return fail(format!("spawn mpirun: {e}")),
    };
    let start = Instant::now();
    // A refusal that is not collective (one rank refuses, the others wait
    // in MPI for it) leaves the job running until the timeout. Once a
    // `refused:` line is on stderr the job gets `REFUSED_GRACE` to exit;
    // after that, or at the timeout, the ranks are killed and the case is
    // refused with those reasons.
    let mut refused_at: Option<Instant> = None;
    let mut polled = start;
    let status = loop {
        match child.try_wait() {
            Ok(Some(st)) => break st,
            Ok(None) => {
                if refused_at.is_none() && polled.elapsed() >= Duration::from_secs(1) {
                    polled = Instant::now();
                    if !stderr_refusals(&err_path).is_empty() {
                        refused_at = Some(polled);
                    }
                }
                let hung = refused_at.is_some_and(|t| t.elapsed() > REFUSED_GRACE);
                if hung || start.elapsed() > cfg.timeout {
                    let _ = Command::new("kill").args(["-KILL", "--", &format!("-{}", child.id())]).status();
                    let _ = child.wait();
                    let refusals = stderr_refusals(&err_path);
                    if !refusals.is_empty() {
                        return refused(&refusals, &format!(" (ranks killed {}s after the refusal)", REFUSED_GRACE.as_secs()));
                    }
                    let mut r = fail(format!("timeout after {}s", cfg.timeout.as_secs()));
                    r.blockers.push("crash: timeout".to_string());
                    return r;
                }
                std::thread::sleep(Duration::from_millis(10));
            }
            Err(e) => return fail(format!("wait: {e}")),
        }
    };
    let stdout = fs::read_to_string(&out_path).unwrap_or_default();
    let stderr = fs::read_to_string(&err_path).unwrap_or_default();
    let passed = fs::read_to_string(&passed).ok().map(|s| s.trim().to_string());
    mpi_verdict(status.code(), passed.as_deref(), &stdout, &stderr)
}

/// The verdict of a finished partitioned run from mpirun's exit code, rank
/// 0's `TEST.PASSED_N` and the job's stdout and stderr. A refusal on any
/// rank ends the job through `MPI_Abort`, whose code is that of the first
/// rank to abort, so a run that failed with refusal lines is refused.
fn mpi_verdict(code: Option<i32>, passed: Option<&str>, stdout: &str, stderr: &str) -> ChildReport {
    let refusals = refusal_lines(stderr);
    let mut r = ChildReport { verdict: Verdict::Error, detail: String::new(), blockers: vec![], libs: vec![] };
    match (code, passed) {
        (code, _) if code != Some(0) && !refusals.is_empty() => return refused(&refusals, ""),
        (Some(0), Some("1")) => r.verdict = Verdict::Match,
        (Some(0), Some(_)) => {
            r.verdict = Verdict::Mismatch;
            r.detail = failure_lines(stdout);
        }
        (Some(0), None) => r.verdict = Verdict::NoOracle,
        (code, _) => match fatal_message(stdout) {
            Some(m) => match analyze::capability_gap(&m) {
                Some(gap) => {
                    r.blockers.push(gap);
                    r.verdict = Verdict::Refused;
                    r.detail = m;
                }
                None => {
                    r.blockers.push(format!("fatal: {}", analyze::generic(&m)));
                    r.detail = format!("fatal: {m}");
                }
            },
            None => {
                let last = stderr.lines().rev().find(|l| !l.trim().is_empty()).unwrap_or("");
                r.detail = format!("mpirun exit {code:?}: {last}");
            }
        },
    }
    r
}

/// Runs one test and classifies it.
/// `CompareToReferenceSolution`'s per-solver lines of a run's log,
/// `Solver 1 FAILED: Norm = .. RefNorm = ..`, whitespace collapsed.
pub fn comparison_lines(log: &str) -> Vec<String> {
    log.lines()
        .filter_map(|l| l.split_once("CompareToReferenceSolution:").map(|(_, rest)| rest.trim()))
        .filter(|rest| rest.starts_with("Solver ") && rest.contains("Norm"))
        .map(|rest| rest.split_whitespace().collect::<Vec<_>>().join(" "))
        .collect()
}

pub fn run_test(cfg: &Config, test: &QuickTest) -> Record {
    let recipe = stage::recipe(test);
    let mut blockers = Vec::new();
    let mpi_run = cfg.mpi_run.as_deref().filter(|_| test.nprocs > 1);
    if test.nprocs > 1 && mpi_run.is_none() {
        blockers.push(format!("mpi: np={}", test.nprocs));
    }
    for s in &recipe.steps {
        if let Step::Other(tool) = s {
            blockers.push(format!("prestep: {tool}"));
        }
    }
    // Only a test that can be set up runs; the others get the static screen.
    let static_only = !blockers.is_empty();
    let mut record = Record {
        name: test.name.clone(),
        nprocs: test.nprocs,
        verdict: Verdict::Refused,
        secs: 0.0,
        libs: vec![],
        blockers: vec![],
        detail: String::new(),
        steps: vec![],
    };
    let mesh_steps: Vec<Step> = if static_only { vec![] } else { recipe.steps.clone() };
    let dir = match stage::stage(test, &mesh_steps, &cfg.scratch, &cfg.elmergrid, &cfg.mesh2d) {
        Ok(d) => d,
        Err(e) => {
            record.verdict = Verdict::Error;
            record.detail = format!("stage: {e}");
            record.blockers = blockers;
            return record;
        }
    };
    // `EXECUTE_ELMER_SOLVER(x.sif)` runs ElmerSolver serially even in a
    // test of several ranks (InternalPartitioning_np8 partitions the mesh
    // on one); only `RUN_ELMER_TEST()` runs on the test's ranks.
    let mut serial = Vec::new();
    let mut sifs: Vec<String> = recipe
        .steps
        .iter()
        .filter_map(|s| match s {
            Step::Solve(Some(sif)) => Some((Some(sif.clone()), true)),
            Step::Solve(None) => Some((startinfo(&dir), false)),
            _ => None,
        })
        .map(|(s, one)| {
            serial.push(one);
            s.unwrap_or_default()
        })
        .collect();
    if sifs.is_empty() {
        sifs.push(startinfo(&dir).unwrap_or_default());
        serial.push(false);
    }
    if sifs.iter().any(String::is_empty) {
        record.verdict = Verdict::Error;
        record.detail = "no ELMERSOLVER_STARTINFO".into();
        record.blockers = blockers;
        return record;
    }

    // The runs whose `TEST.PASSED` the test reads before the next one.
    let mut checked: Vec<bool> = Vec::new();
    for s in &recipe.steps {
        match s {
            Step::Solve(_) => checked.push(false),
            Step::CheckPassed => {
                if let Some(c) = checked.last_mut() {
                    *c = true;
                }
            }
            Step::CompareFactors(a, b) => {
                record.steps.push(format!("not checked: compare_files {a} {b} (the factors are computed in process)"));
            }
            _ => {}
        }
    }

    let start = Instant::now();
    let mut verdict: Option<Verdict> = None;
    let mut libs = Vec::new();
    // The files `file(WRITE)` gives each run, just before it.
    let mut writes: Vec<Vec<(&str, &str)>> = vec![Vec::new()];
    for s in &recipe.steps {
        match s {
            Step::Write(f, text) => writes.last_mut().expect("never empty").push((f, text)),
            Step::Solve(_) => writes.push(Vec::new()),
            _ => {}
        }
    }
    for (i, sif) in sifs.iter().enumerate() {
        for (f, text) in &writes[i] {
            if let Err(e) = stage::write_file(&dir, f, text) {
                record.verdict = Verdict::Error;
                record.detail = format!("stage: {e}");
                record.blockers = blockers;
                return record;
            }
        }
        let mut via_mpi = false;
        let r = match mpi_run {
            // The static screen first: a case it refuses is not run.
            Some(bin) if !static_only && !serial[i] => {
                let screen = run_child(cfg, &dir, sif, &recipe, true);
                if screen.verdict == Verdict::Refused && screen.blockers.is_empty() {
                    via_mpi = true;
                    ChildReport { libs: screen.libs, ..run_mpi(cfg, bin, &dir, sif, test.nprocs, &recipe) }
                } else {
                    screen
                }
            }
            _ => run_child(cfg, &dir, sif, &recipe, static_only),
        };
        // ctest judges only the last run's TEST.PASSED, unless the test
        // itself reads the file after an earlier one: a run before it
        // (`EXECUTE_ELMER_SOLVER(x.sif)`) decides nothing by its own
        // reference comparison, as Elmer's next run rewrites the file. A
        // preparatory run without a reference (writing a restart file) or
        // whose own comparison failed is therefore not folded in; its
        // comparisons are kept in `steps`, and a refusal or a failed run
        // still decides. The field check still grades what it wrote.
        let last = i + 1 == sifs.len();
        if !last && !static_only {
            let log = dir.join(if via_mpi { "mpi.out" } else { "native.log" });
            let text = fs::read_to_string(&log).unwrap_or_default();
            record.steps.extend(comparison_lines(&text).into_iter().map(|l| format!("{sif}: {l}")));
        }
        let own_check = checked.get(i).copied().unwrap_or(false);
        let prestep_unchecked = !last && !own_check && matches!(r.verdict, Verdict::NoOracle | Verdict::Mismatch);
        if !prestep_unchecked {
            verdict = Some(match verdict {
                None => r.verdict.clone(),
                Some(v) => v.worst(r.verdict.clone()),
            });
        }
        if !r.detail.is_empty() && record.detail.is_empty() && !prestep_unchecked {
            record.detail = if sifs.len() > 1 { format!("{sif}: {}", r.detail) } else { r.detail.clone() };
        }
        blockers.extend(r.blockers);
        libs.extend(r.libs);
    }
    record.secs = start.elapsed().as_secs_f64();
    record.verdict = verdict.unwrap_or(Verdict::Error);
    if static_only && record.verdict != Verdict::Error {
        record.verdict = Verdict::Refused;
    }
    if let (Verdict::Match, Some(fc)) = (&record.verdict, &cfg.fields) {
        if let Some((v, detail)) = crate::fields::check(fc, &test.name, &dir, &test.source_dir) {
            record.verdict = v;
            record.detail = detail;
        }
    }
    if let Some(detail) = skipped_comparisons(&record.verdict, &recipe.steps) {
        record.verdict = Verdict::Unverified;
        record.detail = detail;
    }
    libs.sort();
    libs.dedup();
    record.libs = libs;
    // A refusal's runtime message restates a solver blocker the screen
    // already named; keep the screen's.
    let has_solver = blockers.iter().any(|b| b.starts_with("solver:") && !b.contains("(no Procedure)"));
    blockers.retain(|b| !(has_solver && b.contains("(no Procedure)")));
    sort_blockers(&mut blockers);
    record.blockers = blockers;
    if cfg.clean && stage::owns_scratch(&cfg.scratch) && dir.parent() == Some(cfg.scratch.as_path()) {
        let _ = fs::remove_dir_all(&dir);
    }
    record
}

/// Why a run that passed everything else is only unverified: its recipe
/// compares view factor files the native path does not write, so some of the
/// test's own assertions were not made. `None` leaves the verdict as it is.
fn skipped_comparisons(verdict: &Verdict, steps: &[Step]) -> Option<String> {
    let n = steps.iter().filter(|s| matches!(s, Step::CompareFactors(..))).count();
    (*verdict == Verdict::Match && n > 0)
        .then(|| format!("{n} compare_files steps of the test were not performed (the factors are computed in process)"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The reference norms alone pass when a view factor method silently
    /// falls back to another; the test's own comparisons are what tells.
    #[test]
    fn a_skipped_factor_comparison_is_never_a_match() {
        let cmp = Step::CompareFactors("vf_a.dat".into(), "vf_b.dat".into());
        let steps = [Step::Solve(None), cmp.clone(), cmp];
        let detail = skipped_comparisons(&Verdict::Match, &steps).unwrap();
        assert!(detail.starts_with("2 compare_files steps"), "{detail}");
        assert_eq!(skipped_comparisons(&Verdict::Match, &steps[..1]), None);
        for worse in [Verdict::Unverified, Verdict::Mismatch, Verdict::NoOracle, Verdict::Refused, Verdict::Error] {
            assert_eq!(skipped_comparisons(&worse, &steps), None);
        }
    }

    /// The reasons of the `refused:` lines, whatever else stderr holds.
    #[test]
    fn refusal_lines_take_the_reasons() {
        let err = "noise\nelmer-mpi-run: refused: anti axial projector (x)\n[rank 3] spin\nelmer-mpi-run: refused: b\n";
        let reasons: Vec<String> = refusal_lines(err).into_iter().map(|r| r.reason).collect();
        assert_eq!(reasons, vec!["anti axial projector (x)", "b"]);
        assert!(refusal_lines("mpirun exit 1\n").is_empty());
    }

    /// A refusal on some ranks only: each refusing rank prints its reason
    /// and aborts the job, and mpirun exits with the first abort's code.
    #[test]
    fn a_refusal_on_some_ranks_is_refused() {
        let err = "elmer-mpi-run: rank 3: refused: unsupported: anti axial projector (x)\n\
                   MPI_ABORT was invoked on rank 3 in communicator MPI_COMM_WORLD\n\
                   elmer-mpi-run: rank 1: refused: unsupported: anti axial projector (x)\n";
        let r = mpi_verdict(Some(78), None, "", err);
        assert!(matches!(r.verdict, Verdict::Refused));
        assert_eq!(r.detail, "ranks 3, 1: unsupported: anti axial projector (x)");
        assert_eq!(r.blockers.len(), 1);
        // Another rank's fatal error aborted first, with its own code.
        let r = mpi_verdict(Some(1), None, "ERROR:: MAIN: x\n", "elmer-mpi-run: rank 2: refused: unsupported: y\n");
        assert!(matches!(r.verdict, Verdict::Refused));
        assert_eq!(r.detail, "rank 2: unsupported: y");
        // No refusal: the fatal error.
        let r = mpi_verdict(Some(1), None, "ERROR:: MAIN: x\n", "");
        assert!(matches!(r.verdict, Verdict::Error));
        assert_eq!(r.detail, "fatal: MAIN: x");
        assert!(matches!(mpi_verdict(Some(0), Some("1"), "", "").verdict, Verdict::Match));
    }

    #[test]
    fn comparison_lines_take_each_solvers_norms() {
        let log = "PartitionMesh: done\n\
                   WARNING:: CompareToReferenceSolution: Solver 1 FAILED:  Norm = 3.81365041E+00  RefNorm = 3.77775139E+00\n\
                   CompareToReferenceSolution: Relative Error to reference norm: 9.502749E-03\n\
                   CompareToReferenceSolution: Solver 2 PASSED:  Norm = 1.0E+00  RefNorm = 1.0E+00\n\
                   WARNING:: CompareToReferenceSolution: FAILED 1 tests out of 2!\n";
        assert_eq!(
            comparison_lines(log),
            vec![
                "Solver 1 FAILED: Norm = 3.81365041E+00 RefNorm = 3.77775139E+00".to_string(),
                "Solver 2 PASSED: Norm = 1.0E+00 RefNorm = 1.0E+00".to_string(),
            ]
        );
    }
}
