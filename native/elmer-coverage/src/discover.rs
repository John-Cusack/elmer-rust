//! The quick suite, as ctest registers it: `ctest -N -V -L quick` lists
//! every quick test with its working directory, task count and source
//! directory without running anything.

use std::path::{Path, PathBuf};
use std::process::Command;

/// One quick test.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QuickTest {
    pub name: String,
    /// The configured directory ctest runs in (`<build>/fem/tests/<dir>`).
    pub work_dir: PathBuf,
    /// The test's source directory (`-DTEST_SOURCE`), holding `runtest.cmake`.
    pub source_dir: PathBuf,
    /// `-DMPIEXEC_NTASKS`.
    pub nprocs: u32,
    pub labels: Vec<String>,
}

/// `-DKEY=value` out of ctest's quoted test command.
fn define<'a>(command: &'a str, key: &str) -> Option<&'a str> {
    let needle = format!("\"-D{key}=");
    let start = command.find(&needle)? + needle.len();
    let end = command[start..].find('"')?;
    Some(&command[start..start + end])
}

/// Parses the output of `ctest -N -V`. Each test prints `N: Test command:`,
/// `N: Working Directory:` and `Labels:` before its `Test #N: name` line.
pub fn parse_ctest(text: &str) -> Vec<QuickTest> {
    let mut tests = Vec::new();
    let (mut command, mut work, mut labels) = (String::new(), String::new(), Vec::new());
    for line in text.lines() {
        if let Some(pos) = line.find("Test command: ") {
            command = line[pos + "Test command: ".len()..].to_string();
        } else if let Some(pos) = line.find("Working Directory: ") {
            work = line[pos + "Working Directory: ".len()..].trim().to_string();
        } else if let Some(rest) = line.strip_prefix("Labels: ") {
            labels = rest.split_whitespace().map(str::to_string).collect();
        } else if let Some(rest) = line.trim_start().strip_prefix("Test").map(str::trim_start).and_then(|r| r.strip_prefix('#')) {
            let Some((_, name)) = rest.split_once(": ") else { continue };
            let nprocs = define(&command, "MPIEXEC_NTASKS").and_then(|n| n.parse().ok()).unwrap_or(1);
            tests.push(QuickTest {
                name: name.trim().to_string(),
                work_dir: PathBuf::from(&work),
                source_dir: PathBuf::from(define(&command, "TEST_SOURCE").unwrap_or("")),
                nprocs,
                labels: std::mem::take(&mut labels),
            });
        }
    }
    tests
}

/// Which registered tests a run covers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Suite {
    /// `ctest -L quick`.
    Quick,
    /// Every `fem/tests` test without the `quick` label whose directory is
    /// in the held-out lane tree.
    NonQuick,
}

impl Suite {
    pub fn parse(s: &str) -> Option<Suite> {
        match s {
            "quick" => Some(Suite::Quick),
            "nonquick" => Some(Suite::NonQuick),
            _ => None,
        }
    }
}

/// Lists the tests carrying `label` in the pristine build tree. This reads
/// ctest's registry only; no test is run.
pub fn list(build_dir: &Path, label: &str) -> Result<Vec<QuickTest>, String> {
    Ok(parse_ctest(&ctest_listing(build_dir, ["-L", label])?))
}

/// The raw `ctest -N -V <selection>` output.
fn ctest_listing(build_dir: &Path, select: [&str; 2]) -> Result<String, String> {
    let out = Command::new("nice")
        .args(["-n", "10", "ctest", "-N", "-V"])
        .args(select)
        .current_dir(build_dir)
        .output()
        .map_err(|e| format!("ctest: {e}"))?;
    if !out.status.success() {
        return Err(format!("ctest -N failed: {}", String::from_utf8_lossy(&out.stderr)));
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

/// [`list`] through a cache file holding the raw ctest listing: when `cache`
/// exists ctest is not run at all; otherwise ctest runs once and its output
/// is saved there. The listing names absolute paths into the build tree,
/// which the run then only reads and executes.
pub fn list_cached(build_dir: &Path, label: &str, cache: &Path) -> Result<Vec<QuickTest>, String> {
    let text = match std::fs::read_to_string(cache) {
        Ok(t) => t,
        Err(_) => {
            let t = ctest_listing(build_dir, ["-L", label])?;
            std::fs::write(cache, &t).map_err(|e| format!("{}: {e}", cache.display()))?;
            t
        }
    };
    Ok(parse_ctest(&text))
}

/// The non-quick tests outside the held-out seal (strategy 5.2 item 9).
///
/// `lane_tree` is the oracle's lane tree: the upstream test tree with every
/// sealed directory removed. A test is kept only when its source directory
/// (`.../fem/tests/<dir>`) exists there, and its source then points into
/// the lane tree, so staging reads nothing from the upstream copy. Tests
/// outside `fem/tests` (ElmerIce is registered apart) are not part of the
/// set. Sealed tests are dropped by name before anything opens them: the
/// cache written here holds the kept tests only, so it can be committed.
pub fn list_unsealed(build_dir: &Path, lane_tree: &Path, cache: &Path) -> Result<Vec<QuickTest>, String> {
    if !lane_tree.join("fem/tests").is_dir() {
        return Err(format!("{}: not a lane tree (no fem/tests)", lane_tree.display()));
    }
    let tests = match std::fs::read_to_string(cache) {
        Ok(t) => parse_ctest(&t),
        Err(_) => registered(&build_dir.join("fem/tests"))?,
    };
    let kept = unsealed(tests, lane_tree);
    std::fs::write(cache, render_ctest(&kept)).map_err(|e| format!("{}: {e}", cache.display()))?;
    Ok(kept)
}

/// The tests registered in `<dir>/*/CTestTestfile.cmake`, as `ctest -N -V`
/// would list them. Reading the files writes nothing, where `ctest -N`
/// leaves `Testing/Temporary/LastTest.log` in the build tree.
pub fn registered(dir: &Path) -> Result<Vec<QuickTest>, String> {
    let mut subdirs: Vec<PathBuf> = std::fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .flatten()
        .map(|e| e.path().join("CTestTestfile.cmake"))
        .filter(|p| p.is_file())
        .collect();
    subdirs.sort();
    let mut tests = Vec::new();
    for f in subdirs {
        let text = std::fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
        tests.extend(parse_testfile(&text));
    }
    Ok(tests)
}

/// The `add_test` / `set_tests_properties` pairs of one `CTestTestfile.cmake`.
pub fn parse_testfile(text: &str) -> Vec<QuickTest> {
    let mut tests: Vec<QuickTest> = Vec::new();
    for (name, args) in crate::stage::calls(text) {
        match name.as_str() {
            "add_test" if args.len() > 1 => {
                let command = format!("\"{}\"", args[1..].join("\" \""));
                tests.push(QuickTest {
                    name: args[0].clone(),
                    work_dir: PathBuf::new(),
                    source_dir: PathBuf::from(define(&command, "TEST_SOURCE").unwrap_or("")),
                    nprocs: define(&command, "MPIEXEC_NTASKS").and_then(|n| n.parse().ok()).unwrap_or(1),
                    labels: vec![],
                });
            }
            "set_tests_properties" => {
                let Some(t) = args.first().and_then(|n| tests.iter_mut().find(|t| &t.name == n)) else { continue };
                for pair in args[1..].windows(2) {
                    match pair[0].as_str() {
                        "LABELS" => t.labels = pair[1].split(';').filter(|l| !l.is_empty()).map(str::to_string).collect(),
                        "WORKING_DIRECTORY" => t.work_dir = PathBuf::from(&pair[1]),
                        _ => {}
                    }
                }
            }
            _ => {}
        }
    }
    tests
}

/// The tests of `tests` whose `fem/tests` directory the lane tree holds,
/// with their source directory moved into it.
pub fn unsealed(tests: Vec<QuickTest>, lane_tree: &Path) -> Vec<QuickTest> {
    const FEM: &str = "fem/tests/";
    tests
        .into_iter()
        .filter_map(|mut t| {
            if t.labels.iter().any(|l| l == "quick") {
                return None;
            }
            let src = t.source_dir.to_string_lossy().into_owned();
            let rel = &src[src.rfind(FEM)? + FEM.len()..];
            if rel.split('/').any(|c| c == "..") {
                return None;
            }
            let dir = rel.split('/').next().filter(|d| !d.is_empty() && *d != ".")?;
            if !lane_tree.join(FEM).join(dir).is_dir() {
                return None;
            }
            t.source_dir = lane_tree.join(FEM).join(rel);
            Some(t)
        })
        .collect()
}

/// A listing [`parse_ctest`] reads back to `tests`.
pub fn render_ctest(tests: &[QuickTest]) -> String {
    let mut out = String::new();
    for (i, t) in tests.iter().enumerate() {
        let n = i + 1;
        out.push_str(&format!(
            "{n}: Test command: /usr/bin/cmake \"-DTEST_SOURCE={}\" \"-DMPIEXEC_NTASKS={}\" \"-P\" \"{}/runtest.cmake\"\n",
            t.source_dir.display(),
            t.nprocs,
            t.source_dir.display()
        ));
        out.push_str(&format!("{n}: Working Directory: {}\n", t.work_dir.display()));
        out.push_str(&format!("Labels: {}\n", t.labels.join(" ")));
        out.push_str(&format!("  Test #{n}: {}\n", t.name));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = r#"
745: Test command: /usr/bin/cmake "-DELMERGRID_BIN=/b/ElmerGrid" "-DTEST_SOURCE=/src/ThermalPipe2D" "-DMPIEXEC_NTASKS=1" "-P" "/src/ThermalPipe2D/runtest.cmake"
745: Working Directory: /b/fem/tests/ThermalPipe2D
Labels: heateq quick serial
  Test #745: ThermalPipe2D
7: Test command: /usr/bin/cmake "-DTEST_SOURCE=/src/Foo" "-DMPIEXEC_NTASKS=2" "-P" "/src/Foo/runtest.cmake"
7: Working Directory: /b/fem/tests/Foo
Labels: quick parallel
  Test    #7: Foo_np2
"#;

    #[test]
    fn parses_name_dirs_and_tasks() {
        let t = parse_ctest(SAMPLE);
        assert_eq!(t.len(), 2);
        assert_eq!(t[0].name, "ThermalPipe2D");
        assert_eq!(t[0].work_dir, PathBuf::from("/b/fem/tests/ThermalPipe2D"));
        assert_eq!(t[0].source_dir, PathBuf::from("/src/ThermalPipe2D"));
        assert_eq!(t[0].nprocs, 1);
        assert_eq!(t[0].labels, ["heateq", "quick", "serial"]);
        assert_eq!((t[1].name.as_str(), t[1].nprocs), ("Foo_np2", 2));
    }

    #[test]
    fn reads_ctest_testfiles() {
        let text = r#"# CMake generated Testfile for
add_test(Foo_np2 "/usr/bin/cmake" "-DTEST_SOURCE=/src/fem/tests/Foo" "-DMPIEXEC_PREFLAGS=" "-DMPIEXEC_NTASKS=2" "-P" "/src/fem/tests/Foo/runtest.cmake")
set_tests_properties(Foo_np2 PROPERTIES  LABELS "parallel;mortar" PROCESSORS "2" WORKING_DIRECTORY "/b/fem/tests/Foo" _BACKTRACE_TRIPLES "a;89;ADD_TEST")
add_test(Foo "/usr/bin/cmake" "-DTEST_SOURCE=/src/fem/tests/Foo" "-P" "/src/fem/tests/Foo/runtest.cmake")
set_tests_properties(Foo PROPERTIES  LABELS "quick;serial" WORKING_DIRECTORY "/b/fem/tests/Foo")
"#;
        let t = parse_testfile(text);
        assert_eq!(t.len(), 2);
        assert_eq!((t[0].name.as_str(), t[0].nprocs), ("Foo_np2", 2));
        assert_eq!(t[0].source_dir, PathBuf::from("/src/fem/tests/Foo"));
        assert_eq!(t[0].work_dir, PathBuf::from("/b/fem/tests/Foo"));
        assert_eq!(t[0].labels, ["parallel", "mortar"]);
        assert_eq!((t[1].nprocs, t[1].labels.as_slice()), (1, &["quick".to_string(), "serial".to_string()][..]));
    }

    /// Only directories the lane tree holds survive, quick tests never do,
    /// and the kept tests read their sources from the lane tree.
    #[test]
    fn seal_filter_keeps_lane_tree_dirs_only() {
        let lane = std::env::temp_dir().join(format!("cov-lane-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&lane);
        std::fs::create_dir_all(lane.join("fem/tests/Open")).unwrap();
        let t = |name: &str, src: &str, labels: &[&str]| QuickTest {
            name: name.into(),
            work_dir: PathBuf::from(format!("/b/fem/tests/{name}")),
            source_dir: PathBuf::from(src),
            nprocs: 1,
            labels: labels.iter().map(|l| l.to_string()).collect(),
        };
        let all = vec![
            t("Open", "/src/fem/tests/Open", &["serial"]),
            t("Sealed", "/src/fem/tests/Sealed", &["serial"]),
            t("OpenQuick", "/src/fem/tests/Open", &["quick"]),
            t("Ice", "/src/elmerice/Tests/Open", &["elmerice"]),
            t("Escape", "/src/fem/tests/../tests/Open", &[]),
            t("Escape2", "/src/fem/tests/Open/../Sealed", &[]),
        ];
        let kept = unsealed(all, &lane);
        assert_eq!(kept.iter().map(|k| k.name.as_str()).collect::<Vec<_>>(), ["Open"]);
        assert_eq!(kept[0].source_dir, lane.join("fem/tests/Open"));
        let back = parse_ctest(&render_ctest(&kept));
        assert_eq!(back, kept);
        assert_eq!(unsealed(back, &lane), kept);
        std::fs::remove_dir_all(&lane).unwrap();
    }
}
