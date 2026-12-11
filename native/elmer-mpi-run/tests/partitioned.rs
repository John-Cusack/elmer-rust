//! `mpirun -np N elmer-mpi-run` on the AngleMetisLayer fixture
//! (`tests/data/angle`) at np = 1..=4: every run must reproduce the pristine
//! serial ElmerSolver norm to 1e-12 relative (`TEST.PASSED[_N]` = 1), also
//! with `Mesh Levels` 2 and 3.
//! Skipped with a message when `mpirun` is not installed. Always
//! `HWLOC_COMPONENTS=-gl`, never more than 4 ranks.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const RUN: &str = env!("CARGO_BIN_EXE_elmer-mpi-run");

fn copy_dir(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap() {
        let e = e.unwrap();
        let dst = to.join(e.file_name());
        if e.file_type().unwrap().is_dir() {
            copy_dir(&e.path(), &dst);
        } else {
            std::fs::copy(e.path(), dst).unwrap();
        }
    }
}

/// A scratch copy of the fixture, so `TEST.PASSED` lands outside the tree.
fn stage(name: &str) -> PathBuf {
    let src = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/angle");
    let dir = std::env::temp_dir().join(format!("elmer-mpi-run-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    copy_dir(&src, &dir);
    dir
}

fn mpirun(np: usize, dir: &Path, sif: &str) -> Option<Output> {
    let mut cmd = Command::new("mpirun");
    // A rank left waiting in a reduction fails the test instead of hanging.
    cmd.args(["--oversubscribe", "--bind-to", "none", "--timeout", "120", "-np", &np.to_string(), RUN, sif])
        .current_dir(dir)
        .env("HWLOC_COMPONENTS", "-gl")
        .env("OMP_NUM_THREADS", "1");
    match cmd.output() {
        Ok(o) => Some(o),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("mpirun not found; skipping np={np}");
            None
        }
        Err(e) => panic!("mpirun: {e}"),
    }
}

fn passes_at(np: usize) {
    let dir = stage(&format!("np{np}"));
    let Some(out) = mpirun(np, &dir, "case.sif") else { return };
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "np={np}:\n{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
    let name = if np > 1 { format!("TEST.PASSED_{np}") } else { "TEST.PASSED".into() };
    let verdict = std::fs::read_to_string(dir.join(&name)).unwrap_or_else(|e| panic!("{name}: {e}\n{stdout}"));
    assert_eq!(verdict.trim(), "1", "np={np}:\n{stdout}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn serial_mesh_at_np1() {
    passes_at(1);
}

#[test]
fn two_partitions() {
    passes_at(2);
}

#[test]
fn three_partitions() {
    passes_at(3);
}

#[test]
fn four_partitions() {
    passes_at(4);
}

/// `case.sif` with `Mesh Levels = levels` and the pristine serial norm of
/// that refined mesh (from its full-precision `Output File`).
fn with_levels(dir: &Path, levels: u32, norm: &str) -> String {
    let sif = std::fs::read_to_string(dir.join("case.sif")).unwrap();
    let sif = sif.replace("Simulation\n", &format!("Simulation\n  Mesh Levels = {levels}\n"));
    let sif = sif.replace("Real 0.16133448050272817", &format!("Real {norm}"));
    let name = format!("levels{levels}.sif");
    std::fs::write(dir.join(&name), sif).unwrap();
    name
}

/// Every rank splits its piece; the new edge and centre nodes get global
/// ids and holders across ranks. Two levels split the first level's new
/// nodes again. Each np must match the serial pristine norm, which the
/// consistent norm only does when every shared new node is counted once.
fn levels_pass_at(levels: u32, norm: &str) {
    for np in 1..=4 {
        let dir = stage(&format!("levels{levels}-np{np}"));
        let sif = with_levels(&dir, levels, norm);
        let Some(out) = mpirun(np, &dir, &sif) else { return };
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "np={np}:\n{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
        let name = if np > 1 { format!("TEST.PASSED_{np}") } else { "TEST.PASSED".into() };
        let verdict = std::fs::read_to_string(dir.join(&name)).unwrap_or_else(|e| panic!("{name}: {e}\n{stdout}"));
        assert_eq!(verdict.trim(), "1", "Mesh Levels = {levels}, np={np}:\n{stdout}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[test]
fn mesh_levels_2() {
    levels_pass_at(2, "0.1639056784545602");
}

#[test]
fn mesh_levels_3() {
    levels_pass_at(3, "0.16525319400846628");
}

/// What the parallel path cannot run is refused (exit 78) on every rank
/// before anything is written.
#[test]
fn direct_solver_is_refused() {
    let dir = stage("direct");
    let sif = std::fs::read_to_string(dir.join("case.sif")).unwrap();
    std::fs::write(dir.join("direct.sif"), sif.replace("Linear System Solver = Iterative", "Linear System Solver = Direct")).unwrap();
    let Some(out) = mpirun(2, &dir, "direct.sif") else { return };
    assert_eq!(out.status.code(), Some(78), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(String::from_utf8_lossy(&out.stderr).contains("Linear System Solver = direct in parallel"));
    assert!(!dir.join("TEST.PASSED_2").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `case.sif` solved with another `Linear System Iterative Method` and
/// preconditioner, against the pristine serial norm of that run.
fn with_method(dir: &Path, method: &str, precond: &str, norm: &str, tol: &str) -> String {
    let sif = std::fs::read_to_string(dir.join("case.sif")).unwrap()
        .replace("Linear System Iterative Method = CG", &format!("Linear System Iterative Method = {method}"))
        .replace("Linear System Preconditioning = none", &format!("Linear System Preconditioning = {precond}"))
        .replace("Bicgstabl Polynomial Degree = 2", "Bicgstabl Polynomial Degree = 4")
        .replace("Real 0.16133448050272817", &format!("Real {norm}"))
        .replace("Tolerance = Real 1e-12", &format!("Tolerance = Real {tol}"));
    let name = format!("{method}-{precond}.sif");
    std::fs::write(dir.join(&name), sif).unwrap();
    name
}

/// The IterativeMethods.F90 methods on the split matrix. Without a
/// preconditioner (or with the diagonal one) the iterates are the serial
/// ones up to rounding; IDR(s) draws its shadow space per rank and ILU(0)
/// becomes block-local across ranks, so those meet the serial norm to the
/// linear tolerance only, as Elmer's parallel runs do.
fn method_passes(method: &str, precond: &str, norm: &str, tol: &str, nps: &[usize]) {
    for &np in nps {
        let dir = stage(&format!("{method}-{precond}-np{np}"));
        let sif = with_method(&dir, method, precond, norm, tol);
        let Some(out) = mpirun(np, &dir, &sif) else { return };
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "np={np}:\n{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
        let name = if np > 1 { format!("TEST.PASSED_{np}") } else { "TEST.PASSED".into() };
        let verdict = std::fs::read_to_string(dir.join(&name)).unwrap_or_else(|e| panic!("{name}: {e}\n{stdout}"));
        assert_eq!(verdict.trim(), "1", "{method}/{precond} np={np}:\n{stdout}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[test]
fn bicgstabl() {
    method_passes("BiCGStabl", "none", "0.16133448028182268", "1e-13", &[1, 2, 3, 4]);
}

#[test]
fn gcr_diagonal() {
    method_passes("GCR", "diagonal", "0.1613344805040867", "1e-13", &[2, 3]);
}

#[test]
fn idrs() {
    method_passes("IDRS", "none", "0.1613344806328535", "1e-8", &[2, 3]);
}

#[test]
fn bicgstabl_block_ilu0() {
    method_passes("BiCGStabl", "ILU0", "0.16133448045348997", "1e-8", &[2, 4]);
}

/// The ParallelSlices quick test at np=2 (`tests/data/slices`, its own
/// `case.sif` and `ElmerGrid 1 2 square.grd` mesh): `Single Mesh`, each
/// rank rotating its copy of the mesh by its `slice` with RigidMeshMapper.
/// Rank 0's norm must meet the test's reference.
#[test]
fn parallel_slices_np2() {
    let src = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/slices");
    let dir = std::env::temp_dir().join(format!("elmer-mpi-run-slices-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    copy_dir(&src, &dir);
    let Some(out) = mpirun(2, &dir, "case.sif") else { return };
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
    let verdict = std::fs::read_to_string(dir.join("TEST.PASSED_2")).unwrap_or_else(|e| panic!("TEST.PASSED_2: {e}\n{stdout}"));
    assert_eq!(verdict.trim(), "1", "{stdout}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `Single Mesh` with a `Post File`: every rank solves the whole mesh, rank
/// 0 writes `TEST.PASSED_<np>`, each rank writes its piece
/// `case_<np>np<rank+1>_t0001.vtu` and rank 0 the `.pvtu` listing them
/// (VtuOutputSolver.F90 `VtuFileNaming`, `WritePvtuFile`).
#[test]
fn single_mesh_writes_partition_pieces() {
    let dir = stage("single-mesh");
    let sif = std::fs::read_to_string(dir.join("case.sif")).unwrap();
    let start = sif.find("\nSolver 2\n").unwrap();
    let end = start + sif[start..].find("\nEnd \n").unwrap() + "\nEnd \n".len();
    let sif = format!("{}{}", &sif[..start], &sif[end..])
        .replacen("Simulation\n", "Simulation\n  Single Mesh = True\n  Post File = \"case.vtu\"\n", 1)
        .replace("Output Intervals = 0", "Output Intervals = 1");
    assert!(sif.contains("Target Boundaries = 1") && !sif.contains("SaveScalars"));
    std::fs::write(dir.join("single.sif"), sif).unwrap();
    let Some(out) = mpirun(3, &dir, "single.sif") else { return };
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(std::fs::read_to_string(dir.join("TEST.PASSED_3")).unwrap().trim(), "1", "{stdout}");
    let mesh = dir.join("angle");
    for p in 1..=3 {
        assert!(mesh.join(format!("case_3np{p}_t0001.vtu")).is_file(), "piece {p}");
    }
    let pvtu = std::fs::read_to_string(mesh.join("case_t0001.pvtu")).unwrap();
    let pieces: Vec<&str> = pvtu.lines().filter(|l| l.contains("<Piece")).map(str::trim).collect();
    assert_eq!(
        pieces,
        ["<Piece Source=\"case_3np1_t0001.vtu\"/>", "<Piece Source=\"case_3np2_t0001.vtu\"/>", "<Piece Source=\"case_3np3_t0001.vtu\"/>"]
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A partition without any of the free surface (FreeSurfaceSolver.F90:318
/// returns there, the others solving over `ParEnv % ActiveComm`) must not
/// leave the others waiting. Two rows of two elements, the lower one on
/// rank 1; the level surface at y = 2 gains 0.5 per step, which `Maximum
/// Displacement` cuts to 0.1. The norm is the solve's, before the cut
/// (FreeSurfaceSolver.F90:862 and 930): 2.2 + 0.5 in the third step.
#[test]
fn a_partition_without_the_free_surface() {
    let dir = std::env::temp_dir().join(format!("elmer-mpi-run-freesurface-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let part = dir.join("box/partitioning.2");
    std::fs::create_dir_all(&part).unwrap();
    let node = |i: usize| format!("{} -1 {} {} 0.0\n", i + 1, i % 3, i / 3);
    let write = |r: usize, name: &str, text: String| std::fs::write(part.join(format!("part.{r}.{name}")), text).unwrap();
    write(1, "header", "6 2 2\n2\n404 2\n202 2\n3 0\n".into());
    write(1, "nodes", (3..9).map(node).collect());
    write(1, "elements", "3 1 404 4 5 8 7\n4 1 404 5 6 9 8\n".into());
    write(1, "boundary", "1 1 3 0 202 8 7\n2 1 4 0 202 9 8\n".into());
    write(2, "header", "6 2 0\n1\n404 2\n3 0\n".into());
    write(2, "nodes", (0..6).map(node).collect());
    write(2, "elements", "1 1 404 1 2 5 4\n2 1 404 2 3 6 5\n".into());
    write(2, "boundary", String::new());
    for r in 1..=2 {
        write(r, "shared", "4 2 1 2\n5 2 1 2\n6 2 1 2\n".into());
    }
    let sif = r#"Header
  Mesh DB "." "box"
End
Simulation
  Coordinate System = Cartesian 2D
  Simulation Type = Transient
  Steady State Max Iterations = 1
  Timestepping Method = BDF
  BDF Order = 1
  Timestep Sizes = 1.0
  Timestep Intervals = 3
  Output Intervals = 0
End
Body 1
  Material = 1
End
Body 2
  Equation = 1
  Material = 1
  Body Force = 1
  Initial Condition = 1
End
Equation 1
  Active Solvers(1) = 1
  Convection = "constant"
End
Solver 1
  Equation = Free
  Variable = Surf
  Procedure = "FreeSurfaceSolver" "FreeSurfaceSolver"
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Max Iterations = 100
  Linear System Convergence Tolerance = 1.0e-13
  Nonlinear System Max Iterations = 1
  Nonlinear System Consistent Norm = True
  Stabilization Method = Stabilized
  Maximum Displacement = Real 0.1
End
Body Force 1
  Surf Accumulation Flux 2 = Real 0.5
End
Material 1
  Convection Velocity 1 = Real 0.0
  Convection Velocity 2 = Real 0.0
End
Initial Condition 1
  Surf = Real 2.0
End
Boundary Condition 1
  Target Boundaries = 1
  Body Id = 2
End
Solver 1 :: Reference Norm = Real 2.7
Solver 1 :: Reference Norm Tolerance = Real 1.0e-10
"#;
    std::fs::write(dir.join("case.sif"), sif).unwrap();
    let Some(out) = mpirun(2, &dir, "case.sif") else { return };
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(std::fs::read_to_string(dir.join("TEST.PASSED_2")).unwrap().trim(), "1", "{stdout}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `Linear System Solver = feti` on the same case, standard and total, the
/// kernel removed by pinned dofs or by Lagrange coefficients, with CPG at
/// 1e-11: the norm of the pristine serial solve to 1e-9 at np = 2..=4.
#[test]
fn feti_schemes() {
    let dir = stage("feti");
    let case = std::fs::read_to_string(dir.join("case.sif")).unwrap();
    let feti = "Linear System Solver = Feti\n  Linear System Direct Method = umfpack\n  Feti Preconditioning = True\n  \
                Feti CPG Projection Iterative = True\n  Linear System Iterative Method = CPG\n";
    for (total, coefficients) in [(false, false), (false, true), (true, false), (true, true)] {
        let sif = case
            .replace(
                "Linear System Solver = Iterative\n  Linear System Iterative Method = CG\n",
                &format!("{feti}  Total Feti = Logical {total}\n  Feti Fixing Using L.C. = Logical {coefficients}\n"),
            )
            .replace("Linear System Convergence Tolerance = 1.0e-8", "Linear System Convergence Tolerance = 1.0e-11")
            .replace("Reference Norm Tolerance = Real 1e-12", "Reference Norm Tolerance = Real 1e-9");
        assert!(sif.contains("CPG") && sif.contains("1.0e-11") && sif.contains("1e-9"));
        std::fs::write(dir.join("feti.sif"), sif).unwrap();
        for np in 2..=4 {
            let name = dir.join(format!("TEST.PASSED_{np}"));
            let _ = std::fs::remove_file(&name);
            let Some(out) = mpirun(np, &dir, "feti.sif") else { return };
            let stdout = String::from_utf8_lossy(&out.stdout);
            let what = format!("np={np}, total {total}, coefficients {coefficients}");
            assert!(out.status.success(), "{what}:\n{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
            let verdict = std::fs::read_to_string(&name).unwrap_or_else(|e| panic!("{what}: {e}\n{stdout}"));
            assert_eq!(verdict.trim(), "1", "{what}:\n{stdout}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Boundary elements between two partitions of an `ElmerGrid -halo` mesh
/// are on both ranks with both parents (`-partnobcoptim`):
/// `DefaultUpdateEquations` adds half on each (DefUtils.F90:4815-4832), and
/// `HeatSolver`'s default path halves once more (`BCAssemblyFraction`,
/// HeatSolve.F90:2664). The norms are the pristine ElmerSolver's at np = 2.
#[test]
fn halo_boundary_elements_are_shared() {
    for (sif, norm) in [("elec.sif", "0.80576613"), ("heat.sif", "0.70584563"), ("heatleg.sif", "0.86521332")] {
        let src = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/halo");
        let dir = std::env::temp_dir().join(format!("elmer-mpi-run-halo-{sif}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        copy_dir(&src, &dir);
        let Some(out) = mpirun(2, &dir, sif) else { return };
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "{sif}:\n{stdout}\n{}", String::from_utf8_lossy(&out.stderr));
        let line = stdout.lines().find(|l| l.contains("ComputeChange: NS")).unwrap_or_default();
        assert!(line.contains(norm), "{sif}: {line}, pristine {norm}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
