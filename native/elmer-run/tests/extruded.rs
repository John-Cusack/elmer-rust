//! MinimalExample extruded into a 3D wedge column (`Extruded Mesh Levels`).
//! Its own test binary: the physics crates keep one element basis per
//! process, and this case needs the 3D one.

mod support;

use elmer_core::{SerialComm, Value};
use elmer_run::{run_case, Case};
use support::case::{minimal_example, scratch_case};
use support::logger;
use support::mesh::FileMesh;

#[test]
fn extruded_mesh_runs_on_the_wedge_column() {
    let dir = scratch_case("minimal_example", "extruded");
    let mesh = FileMesh::read(&dir.join("triangle"), 2);
    let mut model = minimal_example();
    model.solvers[0].0.remove("reference norm");
    model.simulation.insert("Ascii Output", Value::Logical(true));
    model.simulation.insert("Extruded Mesh Levels", Value::Integer(vec![3]));
    model.simulation.insert("Coordinate System", Value::Str("cartesian 3d".into()));
    let (log, buf) = logger();
    let case = Case { model, reloads: vec![], mesh: &mesh, case_dir: dir.clone(), mesh_dir: dir.join("triangle") };
    let out = run_case(case, &log, &SerialComm).unwrap_or_else(|e| panic!("{e}\n{}", buf.text()));
    // Three node layers of the triangle: 9 nodes, 2 wedges (706).
    let vtu = std::fs::read_to_string(&out.written[0]).unwrap();
    assert!(vtu.contains("NumberOfPoints=\"9\""), "{vtu}");
    assert!(vtu.contains("NumberOfCells="), "{vtu}");
}

/// The values of the ascii VTU `DataArray` that follows `marker`.
fn data_array(vtu: &str, marker: &str) -> Vec<f64> {
    let mut at = vtu.find(marker).unwrap_or_else(|| panic!("{marker} in {vtu}"));
    at += vtu[at..].find("<DataArray").filter(|_| !marker.starts_with("Name=")).unwrap_or(0);
    let open = at + vtu[at..].find('>').unwrap() + 1;
    let close = open + vtu[open..].find("</DataArray>").unwrap();
    vtu[open..close].split_whitespace().map(|t| t.parse().unwrap()).collect()
}

/// `Extruded Child BC Zero` on `Extruded Mesh Slices`: the bottom and top
/// planes (the body's `Extruded Child BCs`) are held at zero.
#[test]
fn extruded_child_bc_zero_holds_the_planes() {
    let dir = scratch_case("minimal_example", "extruded_child_zero");
    let mesh = FileMesh::read(&dir.join("triangle"), 2);
    let mut model = minimal_example();
    model.solvers[0].0.remove("reference norm");
    model.solvers[0].insert("Extruded Child BC Zero", Value::Logical(true));
    model.simulation.insert("Ascii Output", Value::Logical(true));
    model.simulation.insert("Extruded Mesh Levels", Value::Integer(vec![3]));
    model.simulation.insert("Extruded Mesh Slices", Value::Logical(true));
    model.simulation.insert("Coordinate System", Value::Str("cartesian 3d".into()));
    let (log, buf) = logger();
    let case = Case { model, reloads: vec![], mesh: &mesh, case_dir: dir.clone(), mesh_dir: dir.join("triangle") };
    let out = run_case(case, &log, &SerialComm).unwrap_or_else(|e| panic!("{e}\n{}", buf.text()));
    let vtu = std::fs::read_to_string(&out.written[0]).unwrap();
    let points = data_array(&vtu, "<Points>");
    let t = data_array(&vtu, "Name=\"temperature\"");
    assert_eq!(points.len(), 3 * t.len());
    let z: Vec<f64> = points.chunks(3).map(|p| p[2]).collect();
    let (lo, hi) = (z.iter().copied().fold(f64::MAX, f64::min), z.iter().copied().fold(f64::MIN, f64::max));
    for (zi, ti) in z.iter().zip(&t) {
        if *zi == lo || *zi == hi {
            assert_eq!(*ti, 0.0, "{vtu}");
        }
    }
    assert!(t.iter().any(|&v| v != 0.0), "{vtu}");
}

/// Without `Extruded Mesh Slices` no body has `Extruded Child BCs`.
#[test]
fn extruded_child_bc_zero_needs_the_child_bcs() {
    let dir = scratch_case("minimal_example", "extruded_child_none");
    let mesh = FileMesh::read(&dir.join("triangle"), 2);
    let mut model = minimal_example();
    model.solvers[0].0.remove("reference norm");
    model.solvers[0].insert("Extruded Child BC Zero", Value::Logical(true));
    model.simulation.insert("Extruded Mesh Levels", Value::Integer(vec![3]));
    model.simulation.insert("Coordinate System", Value::Str("cartesian 3d".into()));
    let (log, _buf) = logger();
    let case = Case { model, reloads: vec![], mesh: &mesh, case_dir: dir.clone(), mesh_dir: dir.join("triangle") };
    let Err(err) = run_case(case, &log, &SerialComm) else { panic!("a fatal error") };
    assert!(err.to_string().contains("No \"Extruded Child BCs\" to set"), "{err}");
}
