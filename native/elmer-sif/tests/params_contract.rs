//! The `elmer-core` contract's `Params` option (interfaces.md row 25):
//! `&Section` converts into a `ParamMap` implementing [`Params`].

use elmer_core::params::{ParamMap, Params};

use std::io::Write;
fn parse_body(text: &str) -> elmer_sif::Model {
    // One file per call: the tests of this file run in parallel.
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let k = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = std::env::temp_dir().join(format!("contract-{}-{k}.sif", std::process::id()));
    let path = path.to_str().unwrap().to_string();
    let mut f = std::fs::File::create(&path).unwrap();
    f.write_all(text.as_bytes()).unwrap();
    drop(f);
    let parsed = elmer_sif::parse_file(&path).unwrap();
    std::fs::remove_file(&path).ok();
    assert_eq!(parsed.sif.runs.len(), 1);
    parsed.sif.runs.into_iter().next().unwrap()
}

#[test]
fn section_converts_to_params() {
    let mut run = parse_body(
        "Header\n  Mesh DB \".\" \"m\"\nEnd\nBody 1\n\
         \x20 Name = \"Water\"\n\
         \x20 Density = Real 998.0\n\
         \x20 Viscosity = Real 1.0e-3\n\
         \x20 Equation = Integer 1\n\
         \x20 Active = Logical True\n\
         \x20 Data File = File \"data.dat\"\n\
         End\n",
    );
    elmer_sif::complete::complete_run(&mut run, "contract.sif").unwrap();
    assert_eq!(run.bodies.len(), 1);
    let map = ParamMap::from(&run.bodies[0]);
    // Keys are case-insensitive; scalars read through the typed getters.
    assert_eq!(map.real("DENSITY"), Some(998.0));
    assert_eq!(map.real("viscosity"), Some(1.0e-3));
    assert_eq!(map.integer("equation"), Some(1));
    assert_eq!(map.logical("active"), Some(true));
    // `Str` (quoted text) and `File` both read through `string`; Elmer's
    // `ListAddString` lowercases `Str` at storage, `File` keeps case.
    assert_eq!(map.string("name"), Some("water"));
    assert_eq!(map.string("data file"), Some("data.dat"));
    // A table value is a Dependent, not a constant: typed getters say None.
    let mut run = parse_body(
        "Header\n  Mesh DB \".\" \"m\"\nEnd\nMaterial 1\n\
         \x20 Viscosity = Variable Temperature\n\
         \x20\x20 Real\n\
         \x20\x20\x20 273.0 1.8e-3\n\
         \x20\x20\x20 373.0 0.3e-3\n\
         \x20\x20 End\n\
         End\n",
    );
    elmer_sif::complete::complete_run(&mut run, "contract.sif").unwrap();
    let map = ParamMap::from(&run.materials[0]);
    assert_eq!(map.real("viscosity"), None);
    assert!(map.get("viscosity").is_some());
}

/// `AddVtuOutputSolverHack` / `AddSaveScalarsHack` find an existing solver
/// by its Procedure as written (`FindSolverByProcName`, case-sensitive
/// INDEX): a VTU ResultOutputSolver and a SaveScalars given as `"Lib"
/// "Entry"` stop the hacks; a non-VTU ResultOutputSolver does not.
#[test]
fn post_file_and_scalars_file_hacks_see_existing_solvers() {
    let head = "Header\n  Mesh DB \".\" \"m\"\nEnd\nSimulation\n  Post File = \"case.vtu\"\n  Scalars File = \"s.dat\"\nEnd\n";
    let solvers = |fmt: &str| {
        format!(
            "{head}Solver 1\n  Procedure = \"ResultOutputSolve\" \"ResultOutputSolver\"\n  {fmt}\nEnd\n\
             Solver 2\n  Procedure = \"SaveData\" \"SaveScalars\"\nEnd\n"
        )
    };
    let mut run = parse_body(&solvers("Vtu Format = Logical True"));
    elmer_sif::complete::complete_run(&mut run, "contract.sif").unwrap();
    assert_eq!(run.solvers.len(), 2);
    let mut run = parse_body(&solvers("Gmsh Format = Logical True"));
    elmer_sif::complete::complete_run(&mut run, "contract.sif").unwrap();
    assert_eq!(run.solvers.len(), 3, "a non-VTU ResultOutputSolver gets the VTU one added");
}

/// `CompleteModelKeywords`: a mortar slave hands its normal-tangential and
/// normals keywords to the master boundary condition it names.
#[test]
fn mortar_slave_keywords_reach_the_master_bc() {
    let mut run = parse_body(
        "Header\n  Mesh DB \".\" \"m\"\nEnd\nBoundary Condition 1\n  Mortar BC = 2\n  Normal-Tangential Velocity = True\n  Rotational Normals = Logical True\n  Velocity 1 = 0.0\nEnd\n\
         Boundary Condition 2\n  Name = \"master\"\nEnd\n\
         Boundary Condition 3\n  Contact BC = 9\n  Mass Consistent Normals = True\nEnd\n",
    );
    elmer_sif::complete::complete_run(&mut run, "contract.sif").unwrap();
    let bc = |id: u32| run.bcs.iter().find(|b| b.id == id).unwrap();
    let logical = |id: u32, k: &str| match bc(id).get(k).map(|e| &e.value) {
        Some(elmer_sif::Value::Logical(b)) => Some(*b),
        _ => None,
    };
    assert_eq!(logical(2, "normal-tangential velocity"), Some(true));
    assert_eq!(logical(2, "rotational normals"), Some(true));
    assert!(bc(2).get("velocity 1").is_none());
    assert!(bc(2).get("mortar bc").is_none());
    // A master number past the last boundary condition is skipped.
    assert!(run.bcs.iter().filter(|b| b.get("mass consistent normals").is_some()).count() == 1);
}

/// `CompleteModelKeywords`: with `Use Contact Names`, `<x>_contact` becomes
/// the `Contact BC` of the boundary condition named `<x>`, which then also
/// hands its normals keywords on to it.
#[test]
fn contact_names_pair_a_boundary_with_its_contact_twin() {
    let mut run = parse_body(
        "Header\n  Mesh DB \".\" \"m\"\nEnd\nSimulation\n  Use Contact Names = Logical True\nEnd\n\
         Boundary Condition 1\n  Name = \"top\"\n  Mass Consistent Normals = True\nEnd\n\
         Boundary Condition 2\n  Name = \"top_contact\"\nEnd\n\
         Boundary Condition 3\n  Name = \"topx\"\nEnd\n\
         Boundary Condition 4\n  Name = \"side_contact\"\n  Contact BC = 3\nEnd\n\
         Boundary Condition 5\n  Name = \"side\"\nEnd\n",
    );
    elmer_sif::complete::complete_run(&mut run, "contract.sif").unwrap();
    let bc = |id: u32| run.bcs.iter().find(|b| b.id == id).unwrap();
    let contact = |id: u32| match bc(id).get("contact bc").map(|e| &e.value) {
        Some(elmer_sif::Value::IntArray { values }) => values.first().copied(),
        _ => None,
    };
    assert_eq!(contact(1), Some(2));
    assert_eq!(contact(3), None);
    // A `_contact` boundary that already names its own Contact BC pairs nothing.
    assert_eq!(contact(5), None);
    assert!(bc(2).get("mass consistent normals").is_some());
}
