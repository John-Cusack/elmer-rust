//! `COVERAGE.md`: counts, the heat + SaveData pool, and the ranked list of
//! missing features.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use crate::analyze::{class_of, provider_of, CLASS_ORDER};
use crate::child::Verdict;
use crate::record::Record;

pub struct Meta {
    /// `origin/main` commit the run was built from.
    pub commit: String,
    pub date: String,
}

/// One row of the ranking.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rank {
    pub blocker: String,
    /// Tests that run clean once this and the rows above it exist.
    pub unlocks: usize,
    pub cumulative: usize,
    /// Tests that list the blocker at all.
    pub blocks: usize,
    /// Tests for which it is the only blocker.
    pub sole: usize,
}

/// Tests the native path does not run to a match.
fn open(records: &[Record]) -> Vec<&Record> {
    records.iter().filter(|r| !matches!(r.verdict, Verdict::Match | Verdict::Unverified | Verdict::NoOracle)).collect()
}

/// Greedy unlock order: at each step the blocker that completes the most
/// still-blocked tests (ties: the blocker listed by most tests, then name).
/// A test unlocks when all its blockers are chosen; the count is an upper
/// bound, because the screen cannot see a gap that only a run would hit.
pub fn rank(records: &[Record], limit: usize) -> Vec<Rank> {
    let tests: Vec<BTreeSet<&str>> = open(records)
        .iter()
        .filter(|r| !r.blockers.is_empty())
        .map(|r| r.blockers.iter().map(String::as_str).collect())
        .collect();
    let mut blocks: BTreeMap<&str, usize> = BTreeMap::new();
    let mut sole: BTreeMap<&str, usize> = BTreeMap::new();
    for t in &tests {
        for b in t {
            *blocks.entry(b).or_default() += 1;
        }
        if t.len() == 1 {
            *sole.entry(t.iter().next().unwrap()).or_default() += 1;
        }
    }
    let mut chosen: BTreeSet<&str> = BTreeSet::new();
    let mut done = vec![false; tests.len()];
    let (mut rows, mut cumulative) = (Vec::new(), 0);
    while rows.len() < limit && chosen.len() < blocks.len() {
        let mut best: Option<(&str, usize)> = None;
        for &cand in blocks.keys().filter(|b| !chosen.contains(*b)) {
            let gain = tests
                .iter()
                .zip(&done)
                .filter(|(t, d)| !**d && t.contains(cand) && t.iter().all(|b| *b == cand || chosen.contains(b)))
                .count();
            let better = match best {
                None => true,
                Some((b, g)) => (gain, blocks[cand]) > (g, blocks[b]),
            };
            if better {
                best = Some((cand, gain));
            }
        }
        let Some((pick, gain)) = best else { break };
        chosen.insert(pick);
        for (t, d) in tests.iter().zip(done.iter_mut()) {
            if !*d && t.iter().all(|b| chosen.contains(b)) {
                *d = true;
            }
        }
        cumulative += gain;
        rows.push(Rank {
            blocker: pick.to_string(),
            unlocks: gain,
            cumulative,
            blocks: blocks[pick],
            sole: sole.get(pick).copied().unwrap_or(0),
        });
    }
    rows
}

/// The heat + SaveData pool of the strategy (section 2.4): serial, only
/// `HeatSolve` and `SaveData` solvers, no test-local plugin and none of the
/// hard features.
pub fn in_heat_pool(r: &Record) -> bool {
    r.nprocs == 1
        && !r.libs.is_empty()
        && r.libs.iter().all(|l| l == "heatsolve" || l == "savedata")
        && !r.blockers.iter().any(|b| matches!(class_of(b), "mpi" | "prestep" | "plugin" | "feature"))
}

fn pct(n: usize, of: usize) -> String {
    if of == 0 {
        "-".into()
    } else {
        format!("{:.1}%", 100.0 * n as f64 / of as f64)
    }
}

fn count(records: &[&Record], v: Verdict) -> usize {
    records.iter().filter(|r| r.verdict == v).count()
}

fn verdict_table(out: &mut String, records: &[&Record]) {
    let n = records.len();
    let _ = writeln!(out, "| Verdict | Tests | Share |\n|---|---:|---:|");
    for (label, v) in [
        ("match (reference norm within tolerance, fields within Tier A)", Verdict::Match),
        ("unverified (reference norm passed, fields or the test's own comparisons not graded)", Verdict::Unverified),
        ("mismatch (ran, reference check failed)", Verdict::Mismatch),
        ("no-oracle (ran, no reference)", Verdict::NoOracle),
        ("refused (missing feature)", Verdict::Refused),
        ("error (fatal solver error, crash, timeout, setup failure)", Verdict::Error),
    ] {
        let c = count(records, v);
        let _ = writeln!(out, "| {label} | {c} | {} |", pct(c, n));
    }
    let _ = writeln!(out, "| **total** | **{n}** | |");
}

/// The tests whose earlier run (`EXECUTE_ELMER_SOLVER(x.sif)`) failed its
/// own reference comparison. ctest judges only the last run's
/// `TEST.PASSED`, so the verdict above does not count them; they are listed
/// so that none is hidden.
fn earlier_runs_section(out: &mut String, records: &[&Record], h: &str) {
    let failed: Vec<&&Record> = records.iter().filter(|r| r.steps.iter().any(|s| s.contains(" FAILED"))).collect();
    let _ = writeln!(out, "\n{h} Earlier runs whose own comparison failed\n");
    let _ = writeln!(
        out,
        "A test that runs ElmerSolver more than once is judged, as ctest judges it, by the last run's \
         `TEST.PASSED` alone; a failed reference comparison of an earlier run (`EXECUTE_ELMER_SOLVER(x.sif)`) \
         does not decide the verdict, while a refusal or a failed earlier run still does. Each earlier run's \
         comparisons are kept in the `steps` column of the results file.\n"
    );
    if failed.is_empty() {
        let _ = writeln!(out, "None.");
        return;
    }
    let _ = writeln!(out, "| Test | Verdict | Earlier run |\n|---|---|---|");
    for r in failed {
        let _ = writeln!(out, "| {} | {} | {} |", md(&r.name), r.verdict.name(), md(&r.steps.join("; ")));
    }
}

/// `COVERAGE.md`: the quick suite, then the non-quick tests outside the
/// held-out seal when a run of them is at hand.
pub fn render(records: &[Record], meta: &Meta, nonquick: Option<(&[Record], &Meta)>) -> String {
    let mut out = String::new();
    let all: Vec<&Record> = records.iter().collect();
    let _ = writeln!(out, "# Quick-suite coverage of the Rust-native Elmer\n");
    let _ = writeln!(
        out,
        "Generated by `elmer-coverage run` from `main` at `{}` on {}. Do not edit by hand; \
         `results.tsv` beside this file has one row per test.\n",
        meta.commit, meta.date
    );
    let _ = writeln!(
        out,
        "Every ctest `quick` test of the pristine build tree (`ctest -N -L quick`) is staged in a scratch \
         directory, its mesh is generated with the pristine `ElmerGrid` exactly as its `runtest.cmake` does, \
         and its `.sif` is run through `elmer-run`'s `NativeEngine` (the engine behind `elmer-cli`) with \
         `elmer-sif` as parser. The oracle is the case's own `Reference Norm` and `Reference Norm Tolerance` \
         (default 1e-5), applied by `CompareToReferenceSolution`; a test matches when `TEST.PASSED` is `1`. \
         A test with more than one process runs under `mpirun -np N elmer-mpi-run` once the static screen \
         passes, and matches when `TEST.PASSED_N` is `1`; without an `elmer-mpi-run` binary next to the \
         harness it is refused as `mpi: np=N`.\n\n\
         With `--golden --tolerances --oracle`, a test whose norm passes is also checked field by field: the \
         run writes the oracle's O2 `Output File`, and every result file of the pristine golden capture is \
         graded against it with the oracle's Tier-A bars (`elmer-oracle grade-fields --tolerances`). A field \
         over its bar makes the test a mismatch; a golden file the run did not write leaves it unverified.\n"
    );
    let _ = writeln!(out, "## Result\n");
    verdict_table(&mut out, &all);
    earlier_runs_section(&mut out, &all, "###");

    let pool: Vec<&Record> = records.iter().filter(|r| in_heat_pool(r)).collect();
    let _ = writeln!(out, "\n## Heat + SaveData pool (strategy 2.4 / 5.4)\n");
    let _ = writeln!(
        out,
        "Serial tests whose solvers are all `HeatSolve` or `SaveData`, with no test-local plugin and none of the hard \
         features (MPI, eigen, p/edge elements, mortar/periodic/contact, DG, mesh levels, multigrid/block, \
         complex/harmonic, scanning). The strategy counts 83-86 such tests.\n"
    );
    verdict_table(&mut out, &pool);
    let rest: Vec<&&Record> = pool.iter().filter(|r| r.verdict != Verdict::Match).collect();
    if !rest.is_empty() {
        let _ = writeln!(out, "\nPool tests that do not match:\n\n| Test | Verdict | First missing / detail |\n|---|---|---|");
        for r in rest {
            let why = r.first().map(str::to_string).unwrap_or_else(|| r.detail.clone());
            let _ = writeln!(out, "| {} | {} | {} |", r.name, r.verdict.name(), md(&why));
        }
    }

    sections(&mut out, records, "##", 40);

    if let Some((nq, nq_meta)) = nonquick {
        nonquick_section(&mut out, nq, nq_meta);
    }

    let _ = writeln!(
        out,
        "\n## Refreshing\n\n```\n. native/swarm-env.sh\n\
         cargo run --release --manifest-path native/Cargo.toml -p elmer-coverage -- run --out native/elmer-coverage\n\
         cargo run --release --manifest-path native/Cargo.toml -p elmer-coverage -- run --out native/elmer-coverage \\\n    \
         --suite nonquick --lane-tree /home/john/firstmate/data/elmer-s0-oracle-opus/heldout/lane-tree \\\n    \
         --golden /home/john/firstmate/data/elmer-s0-oracle-opus/determinism/nonquick-a ...\n```\n\n\
         Pristine binaries run serially at `nice -n 10`; nothing here builds Fortran. The quick-test list comes \
         from `ctest-quick.txt` beside this file (the raw `ctest -N -V -L quick` listing); delete it to list again \
         with ctest (`--ctest-cache` names another file). The non-quick run does the same with `ctest-nonquick.txt` \
         and `results-nonquick.tsv`, and never lists a sealed test there. Each run rewrites `COVERAGE.md` from \
         both results files. Rerun after each major merge and commit `COVERAGE.md`, the results and the caches \
         together."
    );
    out
}

/// The per-test sections of one suite, under headings of level `h`.
fn sections(out: &mut String, records: &[Record], h: &str, rank_limit: usize) {
    let mut by_class: BTreeMap<&str, usize> = BTreeMap::new();
    for r in open(records) {
        if let Some(f) = r.first() {
            *by_class.entry(class_of(f)).or_default() += 1;
        }
    }
    let _ = writeln!(out, "\n{h} First missing feature, by class\n");
    let _ = writeln!(out, "| Class | Tests whose first blocker is of this class |\n|---|---:|");
    for c in CLASS_ORDER {
        if let Some(n) = by_class.get(c) {
            let _ = writeln!(out, "| `{c}` | {n} |");
        }
    }

    let _ = writeln!(out, "\n{h} Missing features, ranked by tests unlocked\n");
    let _ = writeln!(
        out,
        "Greedy order: each row is the blocker that completes the most tests still blocked after the rows above it. \
         *Unlocks* counts tests whose every known blocker is then implemented; it is an upper bound, since a run \
         reports only its first refusal and the screen sees only what it has rules for. *Lists it* counts tests naming \
         the blocker at all; *only blocker* counts tests where it is the sole one. Blockers are `class: name` \
         (classes in `src/analyze.rs`); `stand-in` rows disappear once S1's `elmer-mesh`/`elmer-fe` merge.\n"
    );
    let _ = writeln!(
        out,
        "| # | Blocker | Unlocks | Cumulative | Lists it | Only blocker | Provider on main, not wired into elmer-run |\n|---:|---|---:|---:|---:|---:|---|"
    );
    for (i, r) in rank(records, rank_limit).iter().enumerate() {
        let _ = writeln!(
            out,
            "| {} | `{}` | {} | {} | {} | {} | {} |",
            i + 1,
            md(&r.blocker),
            r.unlocks,
            r.cumulative,
            r.blocks,
            r.sole,
            provider_of(&r.blocker).unwrap_or_default()
        );
    }

    let matched: Vec<&str> = records.iter().filter(|r| r.verdict == Verdict::Match).map(|r| r.name.as_str()).collect();
    let _ = writeln!(out, "\n{h} Matching tests ({})\n", matched.len());
    let _ = writeln!(out, "{}", if matched.is_empty() { "None.".to_string() } else { matched.join(", ") });

    let refused: Vec<&Record> = records.iter().filter(|r| r.verdict == Verdict::Refused).collect();
    if !refused.is_empty() {
        let _ = writeln!(
            out,
            "\n{h} Remaining refusals ({})\n\nEach refused test with its first blocker (the run's refusal, else the \
             static screen's first rule) and, where one is recorded, why it stays.\n\n\
             | Test | Processes | First blocker | Detail | Cause |\n|---|---:|---|---|---|",
            refused.len()
        );
        for r in refused {
            let _ = writeln!(
                out,
                "| {} | {} | {} | {} | {} |",
                r.name,
                r.nprocs,
                md(r.first().unwrap_or("")),
                md(&r.detail),
                known_cause(&r.name)
            );
        }
    }

    for (title, v) in [("Mismatches", Verdict::Mismatch), ("Errors", Verdict::Error), ("Ran without a reference", Verdict::NoOracle)] {
        let rows: Vec<&Record> = records.iter().filter(|r| r.verdict == v).collect();
        if rows.is_empty() {
            continue;
        }
        let _ = writeln!(out, "\n{h} {title} ({})\n\n| Test | Detail | Known blockers | Cause |\n|---|---|---|---|", rows.len());
        for r in rows {
            let _ = writeln!(
                out,
                "| {} | {} | {} | {} |",
                r.name,
                md(&r.detail),
                md(&r.blockers.join("; ")),
                known_cause(&r.name)
            );
        }
    }

    let disagree: Vec<&Record> = records.iter().filter(|r| r.verdict == Verdict::Match && !r.blockers.is_empty()).collect();
    if !disagree.is_empty() {
        let _ = writeln!(out, "\n{h} Screen false positives ({})\n\nMatching tests the static screen still listed blockers for:\n", disagree.len());
        for r in disagree {
            let _ = writeln!(out, "- {}: {}", r.name, md(&r.blockers.join("; ")));
        }
    }

}

fn nonquick_section(out: &mut String, records: &[Record], meta: &Meta) {
    let all: Vec<&Record> = records.iter().collect();
    let _ = writeln!(out, "\n## Non-quick tests outside the held-out seal\n");
    let _ = writeln!(
        out,
        "Generated by `elmer-coverage run --suite nonquick` from `main` at `{}` on {}; `results-nonquick.tsv` \
         beside this file has one row per test.\n\n\
         The set is every test the pristine build registers in `fem/tests/*/CTestTestfile.cmake` without the \
         `quick` label \
         whose directory is in the S0 held-out lane tree (`native/elmer-oracle/heldout`): the sealed directories \
         are not in that tree, so a sealed test is dropped by name before it is staged, run or graded, and \
         `ctest-nonquick.txt` lists the kept tests only. Every eligible ElmerIce directory is sealed, so no ice \
         test is here. Each test runs and is judged exactly as a quick test is, its sources read from the lane \
         tree. The field check grades against the S0 pristine capture of the non-quick tests \
         (`determinism/nonquick-a`, Release arm with the O2 injection). No sensitivity arm was captured for \
         them, so they have no per-field σ_F in `tolerances.json`: each field is graded at the Tier-A \
         cap of 1e-10 (relative to its variable's scale), the bar a quick field gets when every arm agrees \
         bitwise.\n",
        meta.commit, meta.date
    );
    verdict_table(out, &all);
    earlier_runs_section(out, &all, "###");
    sections(out, records, "###", 40);
}

/// Mismatches whose earliest divergence from pristine has been traced and
/// is not in the assembly: shown as the table's *Cause* column. With the
/// UMFPACK port (`elmer-umfpack`) plain direct solves are bitwise Elmer's;
/// in the ElasticSolve cases the displacements are bitwise and only the
/// stress/strain fields of the nodal stress projection differ by ulps.
const KNOWN_CAUSES: &[(&str, &str)] = &[
    ("ElasticAnisotropic2D", "displacement bitwise; stress/strain nodal projection differs by ulps"),
    ("ElasticStressLoad", "displacement bitwise; stress/strain nodal projection differs by ulps"),
    ("StressStressLoad", "displacement within 4e-16 of pristine (not yet traced; UMFPACK solve is the port)"),
    (
        "StressEigen2_np8",
        "kept refused (firstmate decision, inbox 024): the golden is a crash. Rank 7 has no Solver 2 (Potential) \
         elements, and Elmer segfaults there in SaveCurrent (signal 11, test-stderr_8.log) after writing Solver 1's 12 \
         modes, so case.result.7 stops at 12 steps against 25 elsewhere; the test passes on rank 0's norm. The crash \
         is not emulated",
    ),
];

fn known_cause(test: &str) -> &'static str {
    KNOWN_CAUSES.iter().find(|(t, _)| *t == test).map_or("", |(_, c)| c)
}

fn md(s: &str) -> String {
    s.replace('|', "\\|")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_causes_name_their_tests_only() {
        assert!(known_cause("ElasticStressLoad").starts_with("displacement bitwise"));
        assert_eq!(known_cause("HeatGap"), "");
    }

    fn rec(name: &str, verdict: Verdict, blockers: &[&str]) -> Record {
        Record {
            name: name.into(),
            nprocs: 1,
            verdict,
            secs: 0.0,
            libs: vec!["heatsolve".into()],
            blockers: blockers.iter().map(|b| b.to_string()).collect(),
            detail: String::new(),
            steps: vec![],
        }
    }

    #[test]
    fn earlier_failed_comparisons_are_listed() {
        let mut a = rec("InternalPartitioning3", Verdict::Match, &[]);
        a.steps = vec!["part.sif: Solver 1 FAILED: Norm = 3.81365041E+00 RefNorm = 3.77775139E+00".into()];
        let mut b = rec("b", Verdict::Match, &[]);
        b.steps = vec!["init.sif: Solver 1 PASSED: Norm = 1.0E+00 RefNorm = 1.0E+00".into()];
        let mut out = String::new();
        earlier_runs_section(&mut out, &[&a, &b], "###");
        assert!(out.contains("| InternalPartitioning3 | match | part.sif: Solver 1 FAILED"));
        assert!(!out.contains("| b |"));
        let mut none = String::new();
        earlier_runs_section(&mut none, &[&b], "###");
        assert!(none.ends_with("None.\n"));
    }

    #[test]
    fn greedy_ranking_counts_completed_tests() {
        let rs = vec![
            rec("a", Verdict::Refused, &["solver: x"]),
            rec("b", Verdict::Refused, &["solver: x", "feature: y"]),
            rec("c", Verdict::Refused, &["feature: y"]),
            rec("d", Verdict::Refused, &["feature: z", "solver: x"]),
            rec("ok", Verdict::Match, &[]),
        ];
        let r = rank(&rs, 10);
        // `solver: x` alone completes only `a`; `feature: y` alone only `c`.
        // Ties break on how many tests list the blocker: x (3) first.
        assert_eq!(r[0].blocker, "solver: x");
        assert_eq!((r[0].unlocks, r[0].blocks, r[0].sole), (1, 3, 1));
        assert_eq!(r[1].blocker, "feature: y");
        assert_eq!((r[1].unlocks, r[1].cumulative), (2, 3));
        assert_eq!(r[2].blocker, "feature: z");
        assert_eq!(r[2].cumulative, 4);
    }

    #[test]
    fn pool_excludes_hard_features() {
        assert!(in_heat_pool(&rec("a", Verdict::Refused, &["solver: x"])));
        assert!(!in_heat_pool(&rec("b", Verdict::Refused, &["feature: eigenvalue analysis"])));
        let mut mpi = rec("c", Verdict::Refused, &[]);
        mpi.nprocs = 2;
        assert!(!in_heat_pool(&mpi));
    }
}
