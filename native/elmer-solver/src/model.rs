//! The `.sif` sections the solver framework reads, and the body/boundary
//! lookups built from them (Elmer `Model_t`).

use std::collections::BTreeMap;

use elmer_core::{ParamMap, Params, Value};

/// The parsed model, one [`ParamMap`] per section. Section vectors are
/// indexed by Elmer id minus one (`solvers[0]` is `Solver 1`); `elmer-sif`
/// fills missing ids with empty sections.
#[derive(Clone, Debug, Default)]
pub struct Model {
    pub header: ParamMap,
    pub simulation: ParamMap,
    pub constants: ParamMap,
    pub solvers: Vec<ParamMap>,
    pub equations: Vec<ParamMap>,
    pub bodies: Vec<ParamMap>,
    pub materials: Vec<ParamMap>,
    pub body_forces: Vec<ParamMap>,
    pub initial_conditions: Vec<ParamMap>,
    pub boundary_conditions: Vec<ParamMap>,
    /// `Component <n>` sections (`Model % Components`).
    pub components: Vec<ParamMap>,
    /// Keywords given with `-distribute` (`ListDistTagKeyword`): the entity
    /// kind, its 1-based section and the key. `SetNormalizedKeywords`
    /// divides them by the entity's area or volume.
    pub distributed: Vec<(DistEntity, usize, String)>,
    /// Keywords given with `-rpar <tag>` (`ptr % partag`): the section, its
    /// 1-based number (1 for the Simulation and the Constants), the key and
    /// the tag. `ListSetParameters` scales them (`Apply Nonlinear Control`).
    pub rpar: Vec<(RparSection, usize, String, i64)>,
}

/// The sections whose `-rpar` keywords `ListSetParameters` reaches.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum RparSection {
    Simulation,
    Constants,
    Body,
    BodyForce,
    BoundaryCondition,
    Material,
    Equation,
    Component,
    InitialCondition,
    Solver,
}

impl Model {
    /// The section a `-rpar` keyword is in.
    pub(crate) fn rpar_section_mut(&mut self, sec: RparSection, id: usize) -> Option<&mut ParamMap> {
        let i = id.checked_sub(1)?;
        match sec {
            RparSection::Simulation => Some(&mut self.simulation),
            RparSection::Constants => Some(&mut self.constants),
            RparSection::Body => self.bodies.get_mut(i),
            RparSection::BodyForce => self.body_forces.get_mut(i),
            RparSection::BoundaryCondition => self.boundary_conditions.get_mut(i),
            RparSection::Material => self.materials.get_mut(i),
            RparSection::Equation => self.equations.get_mut(i),
            RparSection::Component => self.components.get_mut(i),
            RparSection::InitialCondition => self.initial_conditions.get_mut(i),
            RparSection::Solver => self.solvers.get_mut(i),
        }
    }
}

/// The sections whose `-distribute` keywords `ListSetParameters` scales
/// (`Mesh % BodyWeight`, `BodyForceWeight`, `BCWeight`, `MaterialWeight`).
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum DistEntity {
    Body,
    BodyForce,
    BoundaryCondition,
    Material,
}

/// The sections that apply to one bulk element, through its body.
#[derive(Copy, Clone, Debug)]
pub struct BodyParams<'a> {
    /// 1-based body id.
    pub body_id: usize,
    pub body: &'a ParamMap,
    pub equation: Option<&'a ParamMap>,
    pub material: Option<&'a ParamMap>,
    pub body_force: Option<&'a ParamMap>,
    pub initial_condition: Option<&'a ParamMap>,
}

/// Integer-list keyword (`Target Boundaries(2) = 1 3`).
pub(crate) fn int_list<'a>(p: &'a ParamMap, key: &str) -> &'a [i32] {
    match p.get(key) {
        Some(Value::Integer(v)) => v,
        _ => &[],
    }
}

impl Model {
    /// `MapInternalExternalBCs` (MeshLoad.F90:466): a boundary element no
    /// boundary condition targets gets the last section with `Default
    /// Internal BC` when it has two parents, with `Default External BC` when
    /// it has one (elements of a lower dimension than the mesh's boundary are
    /// left out). Done here per boundary tag, by adding the tag to that
    /// section's `Target Boundaries`, so every reader of `bc_of_tag` sees it;
    /// a tag whose elements would go to different sections is refused.
    /// Returns the internal and external element counts.
    pub fn map_default_bcs(&mut self, mesh: &dyn elmer_core::MeshView) -> Result<(usize, usize), crate::SolverError> {
        let find = |key: &str| {
            self.boundary_conditions
                .iter()
                .rposition(|b| b.logical(key) == Some(true))
                .map(|i| i + 1)
        };
        let (int_bc, ext_bc) = (find("default internal bc"), find("default external bc"));
        if int_bc.is_none() && ext_bc.is_none() {
            return Ok((0, 0));
        }
        let dim = mesh.dim();
        let nb = mesh.n_bulk() as u32;
        // tag -> (target section per element, counts)
        let mut by_tag: BTreeMap<i32, Option<Option<usize>>> = BTreeMap::new();
        let (mut n_int, mut n_ext) = (0, 0);
        for e in (nb..nb + mesh.n_boundary() as u32).map(elmer_core::ElemId) {
            let el = mesh.element(e);
            if self.bc_of_tag(el.tag).is_some() {
                continue;
            }
            let code = el.etype.0;
            let low = (dim == 3 && code < 300) || (dim == 2 && code < 200);
            let parents = el.parents.iter().filter(|p| p.is_some()).count();
            let target = if low {
                None
            } else if parents == 2 {
                int_bc
            } else if parents == 1 {
                ext_bc
            } else {
                None
            };
            match target {
                Some(b) if Some(b) == int_bc && parents == 2 => n_int += 1,
                Some(_) => n_ext += 1,
                None => {}
            }
            match by_tag.get(&el.tag) {
                None => {
                    by_tag.insert(el.tag, Some(target));
                }
                Some(Some(t)) if *t == target => {}
                _ => {
                    return Err(crate::SolverError::Unsupported(format!(
                        "Default Internal/External BC on boundary {} whose elements differ",
                        el.tag
                    )))
                }
            }
        }
        for (tag, target) in by_tag {
            if let Some(Some(b)) = target {
                let bc = &mut self.boundary_conditions[b - 1];
                let mut list = int_list(bc, "target boundaries").to_vec();
                list.push(tag);
                bc.insert("Target Boundaries", Value::Integer(list));
            }
        }
        Ok((n_int, n_ext))
    }

    /// The sections `LoadModel` adds when the input gives none of a kind
    /// (ModelDescription.F90:1314): `Equation 1` activating every solver,
    /// `Material 1`, `Body Force 1`, `Initial Condition 1`, and `Body 1`
    /// pointing at all four. A front end reading a `.sif` calls this where
    /// Elmer does; a model built by hand keeps exactly what it was given.
    pub fn add_default_sections(&mut self) {
        let named = |name: &str| {
            let mut p = ParamMap::new();
            p.insert("Name", Value::Str(name.into()));
            p
        };
        if self.equations.is_empty() {
            let mut eq = named("default equation 1");
            eq.insert("Active Solvers", Value::Integer((1..=self.solvers.len() as i32).collect()));
            self.equations.push(eq);
        }
        if self.materials.is_empty() {
            self.materials.push(named("default material 1"));
        }
        if self.body_forces.is_empty() {
            self.body_forces.push(named("default body force 1"));
        }
        if self.initial_conditions.is_empty() {
            self.initial_conditions.push(named("default ic 1"));
        }
        if self.bodies.is_empty() {
            let mut body = named("default body 1");
            for k in ["Equation", "Material", "Body Force", "Initial Condition"] {
                body.insert(k, Value::Integer(vec![1]));
            }
            self.bodies.push(body);
        }
    }

    /// 1-based body id for a bulk element tag (MapBodiesAndBCs,
    /// MeshLoad.F90:230). Without any `Target Bodies` or `Default Target`
    /// body the tag is the body id. Otherwise the bodies are visited in
    /// order: one with `Target Bodies` claims the listed tags, one without
    /// claims its own id (unless a `Default Target` body is given); the
    /// first claim wins. An unclaimed tag goes to the `Default Target` body
    /// (the last one flagged), else to no body.
    pub fn body_of_tag(&self, tag: i32) -> Option<usize> {
        let default = self.bodies.iter().rposition(|b| b.logical("default target") == Some(true)).map(|i| i + 1);
        let any_target = self.bodies.iter().any(|b| b.get("target bodies").is_some());
        if !any_target && default.is_none() {
            return (tag >= 1 && (tag as usize) <= self.bodies.len()).then_some(tag as usize);
        }
        for (i, b) in self.bodies.iter().enumerate() {
            let id = i + 1;
            if b.get("target bodies").is_some() {
                if int_list(b, "target bodies").contains(&tag) {
                    return Some(id);
                }
            } else if default.is_none() && tag >= 1 && id == tag as usize {
                return Some(id);
            }
        }
        default
    }

    /// The body a boundary element of `tag` belongs to through its BC's
    /// `Body Id` (MapBodiesAndBCs, MeshLoad.F90:448: `Element % BodyId`),
    /// making it a lower-dimensional element of that body; `None` without.
    pub fn boundary_body(&self, tag: i32) -> Option<usize> {
        let bc = self.bc_of_tag(tag)?;
        let b = self.boundary_conditions[bc - 1].integer("body id")?;
        (b >= 1 && (b as usize) <= self.bodies.len()).then_some(b as usize)
    }

    /// 1-based boundary condition id for a boundary tag (`Target Boundaries`).
    pub fn bc_of_tag(&self, tag: i32) -> Option<usize> {
        self.boundary_conditions
            .iter()
            .position(|bc| int_list(bc, "target boundaries").contains(&tag))
            .or_else(|| {
                self.boundary_conditions.iter().rposition(|bc| {
                    bc.logical("default target") == Some(true) || bc.logical("default bc") == Some(true)
                })
            })
            .map(|i| i + 1)
    }

    /// The section a body's integer keyword (`Material`, `Equation`, ...) points at.
    fn linked<'a>(&self, body: &ParamMap, key: &str, sections: &'a [ParamMap]) -> Option<&'a ParamMap> {
        let k = body.integer(key)?;
        (k >= 1).then(|| sections.get(k as usize - 1)).flatten()
    }

    pub fn body_params(&self, body_id: usize) -> Option<BodyParams<'_>> {
        let body = self.bodies.get(body_id.checked_sub(1)?)?;
        Some(BodyParams {
            body_id,
            body,
            equation: self.linked(body, "equation", &self.equations),
            material: self.linked(body, "material", &self.materials),
            body_force: self.linked(body, "body force", &self.body_forces),
            initial_condition: self.linked(body, "initial condition", &self.initial_conditions),
        })
    }

    /// Whether solver `solver_id` (1-based) is active on body `body_id`:
    /// the body's equation lists it in `Active Solvers`, or sets the
    /// logical keyword named by the solver's `Equation` (CheckElementEquation,
    /// MeshBasics.F90).
    pub fn solver_active_on_body(&self, solver_id: usize, body_id: usize) -> bool {
        let Some(eq) = self.body_params(body_id).and_then(|b| b.equation) else {
            return false;
        };
        if int_list(eq, "active solvers").contains(&(solver_id as i32)) {
            return true;
        }
        let name = self
            .solvers
            .get(solver_id - 1)
            .and_then(|s| s.string("equation"));
        name.is_some_and(|n| eq.logical(n) == Some(true))
    }

    /// Body id -> whether solver `solver_id` is active there.
    pub fn active_bodies(&self, solver_id: usize) -> BTreeMap<usize, bool> {
        (1..=self.bodies.len())
            .map(|b| (b, self.solver_active_on_body(solver_id, b)))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sec(entries: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in entries {
            p.insert(k, v.clone());
        }
        p
    }

    #[test]
    fn body_and_bc_lookup() {
        let m = Model {
            solvers: vec![
                sec(&[("Equation", Value::Str("HeatB".into()))]),
                sec(&[("Equation", Value::Str("HeatA".into()))]),
            ],
            equations: vec![
                sec(&[("Active Solvers", Value::Integer(vec![2]))]),
                sec(&[("heatb", Value::Logical(true))]),
            ],
            bodies: vec![
                sec(&[("Equation", Value::Integer(vec![1])), ("Material", Value::Integer(vec![1]))]),
                sec(&[("Equation", Value::Integer(vec![2])), ("Target Bodies", Value::Integer(vec![7]))]),
            ],
            materials: vec![sec(&[("Heat Conductivity", Value::real(1.0))])],
            boundary_conditions: vec![sec(&[("Target Boundaries", Value::Integer(vec![1, 3]))])],
            ..Model::default()
        };
        assert_eq!(m.body_of_tag(1), Some(1));
        assert_eq!(m.body_of_tag(7), Some(2));
        assert_eq!(m.body_of_tag(9), None);
        // Body 2 has `Target Bodies`, so it does not claim its own id
        // (MapBodiesAndBCs): tag 2 is in no body.
        assert_eq!(m.body_of_tag(2), None);
        assert_eq!(m.bc_of_tag(3), Some(1));
        assert_eq!(m.bc_of_tag(2), None);
        assert!(m.solver_active_on_body(2, 1));
        assert!(!m.solver_active_on_body(1, 1));
        assert!(m.solver_active_on_body(1, 2));
        let bp = m.body_params(1).unwrap();
        assert_eq!(bp.material.unwrap().real("heat conductivity"), Some(1.0));
        assert!(bp.body_force.is_none());
    }
}
