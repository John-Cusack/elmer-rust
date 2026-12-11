//! Model completion replicated explicitly in `elmer-sif` (report §3.3):
//! legacy-solver injection (`AddEquationBasics`, `MainUtils.F90`), the
//! `Post File` / `Scalars File` output-solver hacks (`ElmerSolver.F90`),
//! and the small `LoadModel` additions (`Solver Input File`, obsolete
//! `Transmittivity` check from `CompleteModelKeywords`).
//!
//! Mortar/contact detection and other mesh-dependent completion belong to
//! later lanes and are not done here.

use crate::model::{Entry, Model, Sif, Value};

/// Apply all completion passes to every run block. Errors are fatal in
/// Elmer (`Fatal`), so they are returned.
pub fn complete(sif: &mut Sif, sif_path: &str) -> Result<(), String> {
    for run in &mut sif.runs {
        complete_run(run, sif_path)?;
    }
    Ok(())
}

/// Complete one run block (one `RUN` segment). Used by the corpus proof to
/// attribute completion failures to the right file.
pub fn complete_run(run: &mut Model, sif_path: &str) -> Result<(), String> {
    legacy_solver_injection(run);
    add_vtu_output_solver(run);
    add_save_scalars_solver(run);
    if run.simulation.is_none() {
        run.simulation = Some(crate::model::Section::default());
    }
    if let Some(sim) = run.simulation.as_mut() {
        sim.entries.push(Entry {
            name: "solver input file".to_string(),
            value: Value::Text { text: sif_path.to_string(), is_file: true },
            partag: None,
            distribute: false,
        });
    }
    check_obsolete_transmittivity(run)?;
    paired_names(run, "use mortar names", "_mortar", "mortar bc");
    paired_names(run, "use contact names", "_contact", "contact bc");
    copy_to_master_bcs(run);
    master_names(run)?;
    Ok(())
}

/// `CompleteModelKeywords` (ModelDescription.F90:3731-3790): a component's
/// `Master Bodies Name` (else `Master Boundaries Name`) becomes `Master
/// Bodies` (`Master Boundaries`): the ids of the bodies (boundary
/// conditions) whose `Name` is that string, in id order. None is a Fatal.
fn master_names(run: &mut Model) -> Result<(), String> {
    let text = |s: &crate::model::Section, key: &str| match s.get(key).map(|e| &e.value) {
        Some(Value::Text { text, .. }) => Some(text.trim_end().to_string()),
        _ => None,
    };
    for i in 0..run.components.len() {
        let (name, bc_mode) = match text(&run.components[i], "master bodies name") {
            Some(n) => (n, false),
            None => match text(&run.components[i], "master boundaries name") {
                Some(n) => (n, true),
                None => continue,
            },
        };
        let sections = if bc_mode { &run.bcs } else { &run.bodies };
        let mut ids: Vec<i32> =
            sections.iter().filter(|s| text(s, "name").as_deref() == Some(name.as_str())).map(|s| s.id as i32).collect();
        ids.sort_unstable();
        let (key, what) = if bc_mode { ("master boundaries", "Master Boundaries") } else { ("master bodies", "Master Bodies") };
        if ids.is_empty() {
            return Err(format!("CompleteModelKeywords: Could not find entities for \"{what}\" with name: {name}"));
        }
        run.components[i].set(Entry { name: key.to_string(), value: Value::IntArray { values: ids }, partag: None, distribute: false });
    }
    Ok(())
}

/// `CompleteModelKeywords` (ModelDescription.F90:3585-3636): with the
/// Simulation's `Use Mortar Names` (`Use Contact Names`), the boundary
/// condition named `<x>_mortar` (`<x>_contact`) becomes the `Mortar BC`
/// (`Contact BC`) of the one named exactly `<x>` (the first such, in id
/// order), unless it already has one itself. Names compare case-sensitively, as `INDEX` does.
fn paired_names(run: &mut Model, switch: &str, suffix: &str, key: &str) {
    let on = run
        .simulation
        .as_ref()
        .is_some_and(|s| matches!(s.get(switch), Some(Entry { value: Value::Logical(true), .. })));
    if !on {
        return;
    }
    let name = |s: &crate::model::Section| match s.get("name").map(|e| &e.value) {
        Some(Value::Text { text, .. }) => Some(text.clone()),
        _ => None,
    };
    let mut order: Vec<usize> = (0..run.bcs.len()).collect();
    order.sort_by_key(|&i| run.bcs[i].id);
    for &i in &order {
        let Some(own) = name(&run.bcs[i]) else { continue };
        let n = match own.find(suffix) {
            Some(n) if n > 0 => n,
            _ => continue,
        };
        if run.bcs[i].get(key).is_some() {
            continue;
        }
        let id = run.bcs[i].id as i32;
        for &j in &order {
            let Some(other) = name(&run.bcs[j]) else { continue };
            if other.trim_end().len() == n && other.as_bytes()[..n] == own.as_bytes()[..n] {
                run.bcs[j].set(Entry {
                    name: key.to_string(),
                    value: Value::IntArray { values: vec![id] },
                    partag: None,
                    distribute: false,
                });
                break;
            }
        }
    }
}

/// `CompleteModelKeywords` (ModelDescription.F90:3640-3666): a boundary
/// condition with `Mortar BC = j` (else `Contact BC = j`) hands its
/// `Mass Consistent Normals`, `Rotational Normals`, `Normal-Tangential
/// Displacement` and `Normal-Tangential Velocity` to boundary condition `j`
/// (`ListCompareAndCopy`: the entry as given, replacing one of that name).
fn copy_to_master_bcs(run: &mut Model) {
    const KEYS: [&str; 4] = [
        "mass consistent normals",
        "rotational normals",
        "normal-tangential displacement",
        "normal-tangential velocity",
    ];
    let first_int = |s: &crate::model::Section, key: &str| -> i64 {
        match s.get(key).map(|e| &e.value) {
            Some(Value::IntArray { values }) => values.first().map_or(0, |&v| v as i64),
            Some(Value::RealArray { values, .. }) => values.first().map_or(0, |&v| v as i64),
            _ => 0,
        }
    };
    let mut order: Vec<usize> = (0..run.bcs.len()).collect();
    order.sort_by_key(|&i| run.bcs[i].id);
    for i in order {
        let mut j = first_int(&run.bcs[i], "mortar bc");
        if j == 0 {
            j = first_int(&run.bcs[i], "contact bc");
        }
        if j <= 0 {
            continue;
        }
        let Some(target) = run.bcs.iter().position(|b| b.id as i64 == j) else { continue };
        for key in KEYS {
            if let Some(e) = run.bcs[i].entries.iter().find(|e| e.name == key).cloned() {
                run.bcs[target].set(e);
            }
        }
    }
}



/// `FindSolverByProcName` (ElmerSolver.F90:1412): the first solver whose
/// `Procedure` string contains `proc` (case-sensitive `INDEX`).
fn find_solver_by_proc(solvers: &[crate::model::Section], proc: &str) -> Option<usize> {
    solvers.iter().position(|s| {
        matches!(
            s.get("procedure"),
            Some(Entry { value: Value::Text { text, .. }, .. }) if text.contains(proc)
        )
    })
}

fn append_solver(run: &mut Model) -> &mut crate::model::Section {
    let id = run.solvers.iter().map(|s| s.id).max().unwrap_or(0) + 1;
    run.solvers.push(crate::model::Section { id, entries: Vec::new() });
    run.solvers.last_mut().unwrap()
}

/// Legacy solvers (`MainUtils.F90:AddEquationBasics`): an `Equation`
/// section whose `Name` is a historical solver name gains the default
/// `Variable` and `Procedure` keywords when absent.
fn legacy_solver_injection(run: &mut Model) {
    // (equation name, variable, dofs-expr, procedure)
    for eq in &mut run.equations {
        let Some(name_entry) = eq.get("name") else { continue };
        let Value::Text { text: eq_name, .. } = &name_entry.value else { continue };
        let (var, proc): (String, &str) = match eq_name.trim().to_lowercase().as_str() {
            "heat equation" => ("temperature".to_string(), "heatsolve heatsolver"),
            "navier-stokes" => ("flow solution[velocity:2 pressure:1]".to_string(), "flowsolve flowsolver"),
            "magnetic induction" => ("magnetic field".to_string(), "magneticsolve magneticsolver"),
            "stress analysis" => ("displacement".to_string(), "stresssolve stresssolver"),
            "mesh update" => ("mesh update".to_string(), "meshsolve meshsolver"),
            _ => continue,
        };
        // NOTE: Elmer keys legacy behaviour off the *solver's* Equation
        // string, not the Equation section Name; the section-level Name
        // form here covers the corpus usage (`Equation = "Heat Equation"`
        // style inputs route through the same defaults when a solver
        // references them). Solver-level strings are handled by the
        // solver lane; see `elmer-solver`.
        if eq.get("variable").is_none() {
            eq.set(Entry {
                name: "variable".to_string(),
                value: Value::Text { text: var, is_file: false },
                partag: None,
                distribute: false,
            });
        }
        if eq.get("procedure").is_none() {
            eq.set(Entry {
                name: "procedure".to_string(),
                value: Value::Text { text: proc.to_string(), is_file: false },
                partag: None,
                distribute: false,
            });
        }
    }
}

/// `Post File = case.vtu` gains an internal ResultOutputSolver
/// (`AddVtuOutputSolverHack`), and `Post File` is removed from Simulation.
fn add_vtu_output_solver(run: &mut Model) {
    let sim = match run.simulation.as_mut() {
        Some(s) => s,
        None => return,
    };
    let post = match sim.get("post file") {
        Some(Entry { value: Value::Text { text, .. }, .. }) => text.clone(),
        _ => return,
    };
    let Some(k) = post.find(".vtu") else { return };
    // An existing ResultOutputSolver that already writes VTU stops the hack
    // ("ResultOutputSolver instance with VTU format already exists").
    if let Some(j) = find_solver_by_proc(&run.solvers, "ResultOutputSolver") {
        let s = &run.solvers[j];
        let vtu = matches!(s.get("vtu format"), Some(Entry { value: Value::Logical(true), .. }))
            || matches!(s.get("output format"), Some(Entry { value: Value::Text { text, .. }, .. }) if text == "vtu");
        if vtu {
            return;
        }
    }
    sim.remove("post file");
    let stem = post[..k].to_string();
    let prefix_hits: Vec<(String, Value)> = sim
        .entries
        .iter()
        .filter(|e| e.name.starts_with("vtu:"))
        .map(|e| {
            let mut n = e.name["vtu:".len()..].to_string();
            if n.starts_with(' ') {
                n.remove(0);
            }
            (n, e.value.clone())
        })
        .collect();
    let ascii = sim.get("ascii output").map(|e| e.value.clone());
    let binary = sim.get("binary output").map(|e| e.value.clone());
    let s = append_solver(run);
    set_entry(s, "procedure", Value::Text { text: "ResultOutputSolve ResultOutputSolver".to_string(), is_file: true });
    set_entry(s, "equation", Value::Text { text: "InternalVtuOutputSolver".to_string(), is_file: false });
    set_entry(s, "output format", Value::Text { text: "vtu".to_string(), is_file: false });
    set_entry(s, "output file name", Value::Text { text: stem, is_file: true });
    set_entry(s, "no matrix", Value::Logical(true));
    set_entry(s, "variable", Value::Text { text: "-global vtu_internal_dummy".to_string(), is_file: false });
    set_entry(s, "exec solver", Value::Text { text: "after saving".to_string(), is_file: false });
    set_entry(s, "save geometry ids", Value::Logical(true));
    for (n, v) in prefix_hits {
        set_entry(s, &n, v);
    }
    if let Some(v) = ascii {
        if s.get("ascii output").is_none() {
            set_entry(s, "ascii output", v);
        }
    }
    if let Some(v) = binary {
        if s.get("binary output").is_none() {
            set_entry(s, "binary output", v);
        }
    }
}

fn set_entry(s: &mut crate::model::Section, name: &str, value: Value) {
    s.set(Entry { name: name.to_string(), value, partag: None, distribute: false });
}

/// `Scalars File = f.dat` gains an internal SaveScalars solver
/// (`AddSaveScalarsHack`).
fn add_save_scalars_solver(run: &mut Model) {
    let sim = match run.simulation.as_ref() {
        Some(s) => s,
        None => return,
    };
    let scalars = match sim.get("scalars file") {
        Some(Entry { value: Value::Text { text, .. }, .. }) => text.clone(),
        _ => return,
    };
    if find_solver_by_proc(&run.solvers, "SaveScalars").is_some() {
        return;
    }
    let prefix_hits: Vec<(String, Value)> = sim
        .entries
        .iter()
        .filter(|e| e.name.starts_with("scalars:"))
        .map(|e| {
            let mut n = e.name["scalars:".len()..].to_string();
            if n.starts_with(' ') {
                n.remove(0);
            }
            (n, e.value.clone())
        })
        .collect();
    let s = append_solver(run);
    set_entry(s, "procedure", Value::Text { text: "SaveData SaveScalars".to_string(), is_file: true });
    set_entry(s, "equation", Value::Text { text: "InternalSaveScalars".to_string(), is_file: false });
    set_entry(s, "filename", Value::Text { text: scalars, is_file: true });
    set_entry(s, "exec solver", Value::Text { text: "after saving".to_string(), is_file: false });
    for (n, v) in prefix_hits {
        set_entry(s, &n, v);
    }
}

fn check_obsolete_transmittivity(run: &Model) -> Result<(), String> {
    for bc in run.bcs.iter().chain(run.materials.iter()) {
        if bc.get("transmittivity").is_some() {
            return Err(
                "obsolete keyword 'transmittivity': use 'transmissivity' instead".to_string(),
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Section;

    fn text(name: &str, t: &str) -> Entry {
        Entry { name: name.into(), value: Value::Text { text: t.into(), is_file: false }, partag: None, distribute: false }
    }

    /// `Master Bodies Name` resolves to the ids of the bodies of that
    /// `Name`; an unknown name is a Fatal (CompleteModelKeywords).
    #[test]
    fn master_bodies_name_becomes_master_bodies() {
        let mut run = Model {
            bodies: vec![
                Section { id: 1, entries: vec![text("name", "air")] },
                Section { id: 2, entries: vec![text("name", "test 1")] },
                Section { id: 3, entries: vec![text("name", "test 1")] },
            ],
            components: vec![Section { id: 1, entries: vec![text("master bodies name", "test 1")] }],
            ..Model::default()
        };
        master_names(&mut run).unwrap();
        assert!(matches!(
            run.components[0].get("master bodies").map(|e| &e.value),
            Some(Value::IntArray { values }) if values == &vec![2, 3]
        ));
        run.components[0] = Section { id: 1, entries: vec![text("master bodies name", "none")] };
        assert!(master_names(&mut run).is_err());
    }
}
