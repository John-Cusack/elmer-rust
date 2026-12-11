//! Periodic and mortar projectors checked byte for byte against the
//! pristine `ElmerSolver`'s `Save Projector` files.
//!
//! Each `fixtures/<case>` is an Elmer quick test (`fem/tests/<case>`) whose
//! `.sif` got `Save Projector = Logical True` next to every `Periodic BC` or
//! `Mortar BC` (and an `Output File`); `mesh/` is its ElmerGrid mesh and `expected/` the
//! `p<bc>.dat` / `p<bc>_rsum.dat` files the serial pristine run wrote. The
//! cases cover the automatic overlay (bounding-box scale and translation),
//! explicit `Periodic BC Translate` / `Scale`, two periodic pairs sharing
//! corner nodes, and a nonconforming interface where target nodes fall inside
//! elements (non-trivial weights from `GlobalToLocal`). `mortar_poisson2d`
//! (MortarPoisson2D) has Galerkin projectors between nonmatching meshes,
//! and its `Save Constraint Matrix` output (`cm*.dat`) checks the
//! constraint matrix built from them. `mortar_sum2d` and
//! `mortar_priority2d` are MortarPoisson2Dsum and MortarPoisson2Dpriority
//! without `Plane Projector` (generic Galerkin projectors, rerun in pristine):
//! four projectors summed into one constraint matrix (`Mortar BCs Additive`),
//! the second with `Projector Priority`.

mod support;

use std::path::{Path, PathBuf};

use elmer_core::{ElemId, MeshView, NullLogger, Params};
use elmer_mortar::{
    generate_constraint_matrix, generate_mortar_projectors, generate_periodic_projectors,
    save_constraint_matrix, ConstraintTarget, ProjectorEnv,
};
use support::{Case, FileMesh};

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(name)
}

/// Which projectors a case builds.
#[derive(Clone, Copy)]
enum Kind {
    /// `GeneratePeriodicProjectors`.
    Periodic,
    /// `GenerateProjectors` for solver 1.
    Mortar,
    /// `GenerateProjectors` for solver 1, the projectors only (a vector
    /// field, whose constraint matrix is not compared here).
    MortarProjectors,
    /// `GenerateProjectors` and the constraint matrix of a two-component
    /// field (`AddVectorConstraint`).
    MortarVector,
}

/// Builds every periodic projector of the case, saves them into a scratch
/// directory and compares each expected file byte for byte.
fn check(name: &str) {
    check_kind(name, Kind::Periodic)
}

fn check_kind(name: &str, kind: Kind) {
    let dir = fixture(name);
    let case = Case::read(&dir.join("case.sif"));
    let mesh = FileMesh::read(&dir.join("mesh"), 3);
    let mesh = FileMesh::read(&dir.join("mesh"), case.coord_dim(mesh.bulk_dim()));
    let bcs: Vec<&dyn Params> = case.bcs.iter().map(|b| b as &dyn Params).collect();
    let bc_of = |t: i32| case.bc_of(t);
    let env = ProjectorEnv {
        mesh: &mesh,
        bcs: &bcs,
        bc_of: &bc_of,
        simulation: &case.simulation,
        solver: case.solvers.first().map(|s| s as &dyn Params),
        coord_dim: mesh.dim(),
        log: &NullLogger,
        discont_perm: None,
        edges: None,
        halo: None,
        rotor: None,
        bc_values: None,
    };
    let out = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("elmer-mortar")
        .join(name);
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    let (projectors, stop) = match kind {
        Kind::Periodic => generate_periodic_projectors(&env, &out, 0).unwrap(),
        Kind::Mortar | Kind::MortarProjectors | Kind::MortarVector => generate_mortar_projectors(&env, &[], false, &out, 0)
            .unwrap()
            .expect("Apply Mortar BCs"),
    };
    if let Kind::Mortar | Kind::MortarVector = kind {
        // Every bulk element is active and `Optimize Bandwidth = False`.
        let perm =
            elmer_assembly::initial_permutation(&mesh, &|e: ElemId| (e.0 as usize) < mesh.n_bulk());
        let solver = &case.solvers[0];
        // The scalar cases are a temperature, the vector one ContactPatch2D's
        // two-component displacement.
        let (name, dofs) = if let Kind::MortarVector = kind { ("displacement", 2) } else { ("temperature", 1) };
        let t = ConstraintTarget {
            solver,
            name,
            components: &[],
            dofs,
            dim: mesh.dim(),
            perm: &perm.perm,
            n_rows: perm.n_dofs * dofs,
            flip: None,
        };
        let cm = generate_constraint_matrix(&bcs, &projectors, &t, &NullLogger)
            .unwrap()
            .expect("constraint matrix");
        save_constraint_matrix(&cm, &out.join("cm")).unwrap();
    }
    assert!(!stop);
    assert!(
        projectors.iter().any(Option::is_some),
        "{name}: no projector built"
    );

    let mut expected: Vec<PathBuf> = std::fs::read_dir(dir.join("expected"))
        .unwrap()
        .map(|e| e.unwrap().path())
        // The Save Projector files; `case.result` is for `tests/e2e.rs`.
        .filter(|p| p.extension().is_some_and(|x| x == "dat"))
        .collect();
    expected.sort();
    for want in &expected {
        let file = want.file_name().unwrap();
        let got = out.join(file);
        compare(name, want, &got);
    }
    let written = std::fs::read_dir(&out).unwrap().count();
    assert_eq!(written, expected.len(), "{name}: file count");
}

fn compare(name: &str, want: &Path, got: &Path) {
    let w = std::fs::read_to_string(want).unwrap();
    let g = std::fs::read_to_string(got).unwrap_or_else(|e| panic!("{}: {e}", got.display()));
    for (i, (a, b)) in w.lines().zip(g.lines()).enumerate() {
        assert_eq!(
            a,
            b,
            "{name} {}: line {}",
            want.file_name().unwrap().to_string_lossy(),
            i + 1
        );
    }
    assert_eq!(
        w.lines().count(),
        g.lines().count(),
        "{name}: line count of {}",
        want.display()
    );
    assert_eq!(w, g);
}

#[test]
fn periodic1_two_pairs() {
    check("periodic1");
}

#[test]
fn periodic2_default_overlay() {
    check("periodic2");
}

#[test]
fn periodic_offset() {
    check("periodic_offset");
}

#[test]
fn periodic_nonconforming_weights() {
    check("periodic_nonconforming");
}

#[test]
fn mortar_poisson2d_galerkin() {
    check_kind("mortar_poisson2d", Kind::Mortar);
}

#[test]
fn mortar_sum2d_additive() {
    check_kind("mortar_sum2d", Kind::Mortar);
}

#[test]
fn mortar_priority2d_additive_priority() {
    check_kind("mortar_priority2d", Kind::Mortar);
}

/// ContactPatch2D with `Apply Mortar BCs` in place of the contact: a flat,
/// level, Galerkin projector of a 2D mesh (`FlatInterfaceMeshes`, the flat
/// coordinate detected, then `AddProjectorWeak1D`), and the constraint
/// matrix of its displacement (`AddVectorConstraint`, `Save Constraint
/// Matrix` with `Optimize Bandwidth = False`).
#[test]
fn level_flat2d() {
    check_kind("level_flat2d", Kind::MortarVector);
}

/// ContactPatch2Dtie the same way: a plane, level, Galerkin projector with
/// the plane normal detected (`PlaneInterfaceMeshes`).
#[test]
fn level_plane2d() {
    check_kind("level_plane2d", Kind::MortarProjectors);
}

/// mgdyn_nodalforce2d's two Anti Radial Galerkin pairs
/// (`RadialInterfaceMeshes`, `Mortar BC Scaling` -1).
#[test]
fn level_anti_radial2d() {
    check_kind("level_anti_radial2d", Kind::MortarProjectors);
}
