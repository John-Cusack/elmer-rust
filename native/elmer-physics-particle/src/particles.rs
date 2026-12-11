//! `Particle_t` and the location routines of ParticleUtils.F90:
//! `LocateParticles` and `LocateParticleInMeshMarch` (the robust march
//! through the faces, `Particle Locate Robust` on by default), with the
//! `Particle Outlet`, `Particle Wall` and `Particle Reflect` boundaries of
//! the faces (`AssignConstraints` of FindMeshEdges).

use elmer_core::MeshView;

use crate::faces::{
    center, element_nodes, segment_element_inside, segment_element_intersection2, Faces, V3,
};

pub(crate) const PARTICLE_ALLOCATED: i32 = 1;
pub(crate) const PARTICLE_INITIATED: i32 = 3;
pub(crate) const PARTICLE_LOCATED: i32 = 4;
pub(crate) const PARTICLE_FACEBOUNDARY: i32 = 6;
pub(crate) const PARTICLE_HIT: i32 = 8;
pub(crate) const PARTICLE_READY: i32 = 9;
pub(crate) const PARTICLE_FIXEDCOORD: i32 = 10;
pub(crate) const PARTICLE_FIXEDVELO: i32 = 11;
pub(crate) const PARTICLE_WALLBOUNDARY: i32 = 12;
pub(crate) const PARTICLE_LOST: i32 = 13;

/// A particle variable (`Particles % Variables`): one value per particle.
#[derive(Clone, Debug)]
pub(crate) struct ParticleVar {
    pub name: String,
    pub values: Vec<f64>,
}

/// `Particle_t` as far as ParticleDynamics uses it. Element indexes are
/// 1-based with 0 for none, as in the Fortran.
#[derive(Default)]
pub(crate) struct Particles {
    pub dim: usize,
    pub time_order: i32,
    pub number: usize,
    pub coord: Vec<V3>,
    pub velo: Vec<V3>,
    pub force: Vec<V3>,
    pub prev_coord: Vec<V3>,
    pub status: Vec<i32>,
    pub element: Vec<usize>,
    pub face: Vec<usize>,
    /// `Particles % Group` (0 without groups).
    pub group: Vec<i32>,
    pub local_min: V3,
    pub local_max: V3,
    pub global_min: V3,
    pub global_max: V3,
    pub dtime: f64,
    pub time: f64,
    pub vars: Vec<ParticleVar>,
}

impl Particles {
    pub fn var(&self, name: &str) -> Option<usize> {
        self.vars.iter().position(|v| v.name == name)
    }

    /// `ParticleVariableCreate` (one dof).
    pub fn var_create(&mut self, name: &str) -> usize {
        if let Some(i) = self.var(name) {
            return i;
        }
        self.vars.push(ParticleVar {
            name: name.to_string(),
            values: vec![0.0; self.number],
        });
        self.vars.len() - 1
    }

    /// `AllocateParticles` for a fresh set of `n` particles.
    pub fn allocate(&mut self, n: usize) {
        self.coord = vec![[0.0; 3]; n];
        self.velo = vec![[0.0; 3]; n];
        self.force = vec![[0.0; 3]; n];
        self.prev_coord = vec![[0.0; 3]; n];
        self.status = vec![PARTICLE_ALLOCATED; n];
        self.element = vec![0; n];
        self.face = vec![0; n];
        self.group = vec![0; n];
    }

    /// `AllocateParticles` growing to `n` particles: the existing ones keep
    /// their data, the new slots are as [`Particles::allocate`] leaves them.
    pub fn grow(&mut self, n: usize) {
        self.coord.resize(n, [0.0; 3]);
        self.velo.resize(n, [0.0; 3]);
        self.force.resize(n, [0.0; 3]);
        self.prev_coord.resize(n, [0.0; 3]);
        self.status.resize(n, PARTICLE_ALLOCATED);
        self.element.resize(n, 0);
        self.face.resize(n, 0);
        self.group.resize(n, 0);
        for v in &mut self.vars {
            v.values.resize(n, 0.0);
        }
    }

    /// `DeleteLostParticles`: packs the particles that are not lost.
    pub fn delete_lost(&mut self) {
        let prev = self.number;
        if prev == 0 {
            return;
        }
        let keep: Vec<usize> = (0..prev)
            .filter(|&i| self.status[i] != PARTICLE_LOST)
            .collect();
        if keep.len() == prev {
            return;
        }
        let n2 = keep.len();
        macro_rules! pack {
            ($v:expr, $zero:expr) => {{
                let packed: Vec<_> = keep.iter().map(|&i| $v[i]).collect();
                $v[..n2].copy_from_slice(&packed);
                for x in &mut $v[n2..prev] {
                    *x = $zero;
                }
            }};
        }
        pack!(self.coord, [0.0; 3]);
        pack!(self.velo, [0.0; 3]);
        pack!(self.force, [0.0; 3]);
        pack!(self.prev_coord, [0.0; 3]);
        pack!(self.status, PARTICLE_ALLOCATED);
        pack!(self.face, 0);
        pack!(self.element, 0);
        pack!(self.group, 0);
        for v in &mut self.vars {
            pack!(v.values, 0.0);
        }
        self.number = n2;
    }
}

/// The solver keywords the march reads once (`SAVE`d in the Fortran).
pub(crate) struct MarchParams {
    pub stop_at_face: bool,
    pub max_trials: usize,
    pub eps: f64,
}


/// What a face's boundary condition makes of a particle crossing it
/// (`LocateParticleInMeshMarch`): nothing (no boundary, or one without the
/// particle keywords), `Particle Outlet`, `Particle Wall`, `Particle
/// Reflect` or `Particle Tangent`, tested in that order. A tangent face
/// carries its outward unit normal (`NormalVector( FaceElement,
/// ElementNodes, Check=.TRUE. )`).
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub(crate) enum FaceBc {
    #[default]
    None,
    Outlet,
    Wall,
    Reflect,
    Tangent(V3),
}

/// `SolveLinSys2x2( Amat, c, b )`: zero when the matrix is singular.
pub(crate) fn solve_lin_sys_2x2(a: [[f64; 2]; 2], b: [f64; 2]) -> [f64; 2] {
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    if det == 0.0 {
        return [0.0; 2];
    }
    let det = 1.0 / det;
    [det * (a[1][1] * b[0] - a[0][1] * b[1]), det * (a[0][0] * b[1] - a[1][0] * b[0])]
}

/// The `Particle Tangent` branch of `LocateParticleInMeshMarch` in 2-D:
/// with the face's first node `r0`, its edge `r1 - r0` and the outward
/// normal as the basis, the normal component of `rfin - r0`; a positive
/// one (outside) is removed from `rfin`. Returns whether it was.
pub(crate) fn tangent_project(r0: V3, r1: V3, normal: V3, rfin: &mut V3) -> bool {
    let a = [[r1[0] - r0[0], normal[0]], [r1[1] - r0[1], normal[1]]];
    let c = solve_lin_sys_2x2(a, [rfin[0] - r0[0], rfin[1] - r0[1]]);
    if c[1] > 0.0 {
        for d in 0..3 {
            rfin[d] -= c[1] * normal[d];
        }
        true
    } else {
        false
    }
}

/// `NormalVector( FaceElement, ElementNodes )` of a two-node face: the
/// unit `(-y', x')` of `FirstDerivative1D`, unoriented.
fn face_normal(a: V3, b: V3) -> V3 {
    let mut dx = 0.0;
    let mut dy = 0.0;
    for (x, d) in [(a, -0.5), (b, 0.5)] {
        dx += d * x[0];
        dy += d * x[1];
    }
    let det = 1.0 / (dx * dx + dy * dy).sqrt();
    [-dy * det, dx * det, 0.0]
}

/// `LocateParticleInMeshMarch` (robust): follows `rinit -> rfin` from
/// element `elem` (1-based, 0 to start from element 1 at its centre) face
/// by face. Returns the element (0 when lost), the status, the stop face
/// (1-based, 0 for none) and updates `rfin`, `velo` at a wall or a
/// reflecting face. `bcs` gives each face's boundary (none when empty).
#[allow(clippy::too_many_arguments)]
pub(crate) fn march(
    mesh: &dyn MeshView,
    faces: &Faces,
    mp: &MarchParams,
    bcs: &[FaceBc],
    elem: &mut usize,
    rinit: V3,
    rfin: &mut V3,
    init: bool,
    status: &mut i32,
    accurate_at_face: bool,
    stop_face: &mut usize,
    velo: &mut V3,
) {
    let mut do_init = init;
    let use_center = if *elem == 0 {
        do_init = true;
        *elem = 1;
        true
    } else {
        !accurate_at_face
    };
    if !use_center {
        let mut ds2 = 0.0;
        for d in 0..3 {
            ds2 += (rinit[d] - rfin[d]).powi(2);
        }
        if ds2 < f64::EPSILON {
            return;
        }
    }
    let mut prev_element = 0usize;
    *status = PARTICLE_LOST;
    *stop_face = 0;
    let mut element = *elem;
    let mut rtmp = [0.0f64; 3];
    let mut min_lambda = 0.0f64;
    let mut bounce = false;
    // `NextElement` is not reset between the trials.
    let mut next = 0usize;
    for i in 1..=mp.max_trials {
        if use_center {
            rtmp = center(&element_nodes(mesh, element));
        } else if i == 1 {
            rtmp = rinit;
        } else if !bounce {
            for d in 0..3 {
                rtmp[d] += min_lambda * (rfin[d] - rtmp[d]);
            }
        }
        let (face, lambda) = segment_element_intersection2(mesh, faces, element, rtmp, *rfin);
        min_lambda = lambda;
        bounce = false;
        let Some(f) = face else {
            let mut ds2 = 0.0;
            for d in 0..3 {
                ds2 += (rtmp[d] - rfin[d]).powi(2);
            }
            if ds2 < f64::EPSILON {
                *status = PARTICLE_HIT;
            }
            break;
        };
        if min_lambda > 1.0 - mp.eps {
            *status = PARTICLE_HIT;
            break;
        }
        let fc = &faces.faces[f];
        let bc = bcs.get(f).copied().unwrap_or_default();
        match bc {
            FaceBc::Outlet => {
                *status = PARTICLE_LOST;
                break;
            }
            FaceBc::Wall => *status = PARTICLE_WALLBOUNDARY,
            FaceBc::Reflect => {
                // Advance to the face, then mirror the rest of the step in it
                // (a fully elastic collision) and search on from there.
                for d in 0..3 {
                    rtmp[d] += min_lambda * (rfin[d] - rtmp[d]);
                }
                let normal = face_normal(mesh.coord(fc.nodes[0]), mesh.coord(fc.nodes[1]));
                let mut s = 0.0;
                for d in 0..3 {
                    s += (rfin[d] - rtmp[d]) * normal[d];
                }
                let s2 = 2.0 * s;
                for d in 0..3 {
                    rfin[d] -= s2 * normal[d];
                }
                let mut unit = [0.0f64; 3];
                let mut u2 = 0.0;
                for d in 0..3 {
                    unit[d] = rfin[d] - rtmp[d];
                    u2 += unit[d].powi(2);
                }
                let un = u2.sqrt();
                let mut v2 = 0.0;
                for v in velo.iter() {
                    v2 += v.powi(2);
                }
                let speed = v2.sqrt();
                for d in 0..3 {
                    velo[d] = unit[d] / un * speed;
                }
                bounce = true;
                continue;
            }
            FaceBc::Tangent(normal) => {
                // Remove the outward normal component of the end point and
                // search on in the same element.
                let (r0, r1) = (mesh.coord(fc.nodes[0]), mesh.coord(fc.nodes[1]));
                if tangent_project(r0, r1, normal, rfin) {
                    bounce = true;
                }
                continue;
            }
            FaceBc::None => {}
        }
        if bc == FaceBc::None {
            if fc.left != 0 && fc.right != 0 {
                next = if element == fc.left {
                    fc.right
                } else {
                    fc.left
                };
                if mp.stop_at_face && !do_init {
                    *status = PARTICLE_FACEBOUNDARY;
                }
            } else {
                *status = PARTICLE_WALLBOUNDARY;
            }
        }
        if *status == PARTICLE_WALLBOUNDARY || *status == PARTICLE_FACEBOUNDARY {
            *stop_face = f + 1;
            for d in 0..3 {
                rfin[d] = rtmp[d] + min_lambda * (rfin[d] - rtmp[d]);
            }
            *velo = [0.0; 3];
            break;
        }
        if next == prev_element {
            if segment_element_inside(mesh, faces, next, *rfin) {
                element = next;
                *status = PARTICLE_HIT;
                break;
            }
            if segment_element_inside(mesh, faces, element, *rfin) {
                *status = PARTICLE_HIT;
                break;
            }
            *status = PARTICLE_LOST;
            break;
        }
        prev_element = element;
        element = next;
    }
    *elem = if *status == PARTICLE_LOST { 0 } else { element };
}

/// The options of one `LocateParticles` call.
pub(crate) struct Locate<'a> {
    /// `Particle Accurate Always`.
    pub accurate_always: bool,
    /// `Particle Accurate At Face`: a particle the centre-based march stops
    /// at a face is followed again along its true path.
    pub accurate_at_face: bool,
    /// The index of `particle dt` (variable steps): particles that did not
    /// move this step are skipped.
    pub dt_var: Option<usize>,
    /// Each face's boundary.
    pub bcs: &'a [FaceBc],
}

/// `LocateParticles` in one partition.
pub(crate) fn locate_particles(
    mesh: &dyn MeshView,
    faces: &Faces,
    mp: &MarchParams,
    particles: &mut Particles,
    opts: &Locate<'_>,
) {
    // `FaceIndex` carries over from one particle to the next where the march
    // returns before setting it, as the Fortran's local does; so do the
    // `Rfin0`, `Velo0` that the accurate retry saves.
    let mut face_index = 0usize;
    let mut saved: Option<(V3, V3)> = None;
    for no in 0..particles.number {
        let mut status = particles.status[no];
        if status >= PARTICLE_LOST || status < PARTICLE_INITIATED {
            continue;
        }
        if status == PARTICLE_WALLBOUNDARY || status == PARTICLE_FIXEDCOORD {
            continue;
        }
        if let Some(dv) = opts.dt_var {
            if particles.vars[dv].values[no].abs() < f64::MIN_POSITIVE {
                continue;
            }
        }
        let init_location = status < PARTICLE_LOCATED;
        let mut accurate_now = if status == PARTICLE_INITIATED {
            false
        } else {
            opts.accurate_always
        };
        let mut face_index0 = 0usize;
        let mut element0 = 0usize;
        let mut status0 = 0i32;
        let rinit = particles.prev_coord[no];
        let (mut element, mut rfin, mut velo);
        // The label 200 of the Fortran: the accurate retry starts over from
        // the stored particle, with the status the first march left.
        loop {
            element = particles.element[no];
            rfin = particles.coord[no];
            velo = particles.velo[no];
            let mut speed = 0.0;
            for v in velo {
                speed += v.powi(2);
            }
            let speed = speed.sqrt();
            if speed < f64::EPSILON && status > PARTICLE_INITIATED {
                element = usize::MAX;
                break;
            }
            march(
                mesh,
                faces,
                mp,
                opts.bcs,
                &mut element,
                rinit,
                &mut rfin,
                init_location,
                &mut status,
                accurate_now,
                &mut face_index,
                &mut velo,
            );
            if !accurate_now {
                accurate_now = opts.accurate_at_face && face_index > 0;
                if accurate_now {
                    face_index0 = face_index;
                    element0 = element;
                    status0 = status;
                    saved = Some((rfin, velo));
                    continue;
                }
            }
            break;
        }
        if element == usize::MAX {
            continue;
        }
        if face_index0 > 0 && face_index == 0 {
            let (r, v) = saved.expect("saved with the face");
            status = status0;
            rfin = r;
            velo = v;
            element = element0;
            face_index = face_index0;
        }
        if element == 0 {
            // `Rfin0`, `Velo0` are those of the last retry (unset before any:
            // the march's are kept then); the particle is lost unless the
            // retry found it.
            if let Some((r, v)) = saved {
                rfin = r;
                velo = v;
            }
            element = element0;
            face_index = face_index0;
        }
        if element == 0 {
            velo = [0.0; 3];
        }
        particles.element[no] = element;
        particles.status[no] = status;
        particles.face[no] = face_index;
        particles.coord[no] = rfin;
        particles.velo[no] = velo;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tangent_removes_the_outward_component() {
        // The face y = 0 from (0, 0) to (1, 0), outward normal -y.
        let n = [0.0, -1.0, 0.0];
        let mut rfin = [0.5, -0.25, 0.0];
        assert!(tangent_project([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], n, &mut rfin));
        assert_eq!(rfin, [0.5, 0.0, 0.0]);
        // Inside: untouched.
        let mut rfin = [0.5, 0.25, 0.0];
        assert!(!tangent_project([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], n, &mut rfin));
        assert_eq!(rfin, [0.5, 0.25, 0.0]);
        assert_eq!(solve_lin_sys_2x2([[1.0, 2.0], [2.0, 4.0]], [1.0, 1.0]), [0.0, 0.0]);
    }
}
