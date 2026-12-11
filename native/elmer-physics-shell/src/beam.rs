//! `BeamStiffnessMatrix` (SolidMechanicsUtils.F90) of the two-node
//! Timoshenko beam with a condensed bubble (`nd = 3`, `nb = 1`): for
//! ShellSolver's beam sections (`CombineWithShell`: the shell's rotation
//! DOFs and the moment-free axis) and for BeamSolver3D's
//! `TimoshenkoSolver` (with the mass matrix of an eigen analysis), then the
//! rotation to global components.

use elmer_core::{ElemId, ParamMap, Params, Value};
use elmer_fe::invert_matrix;
use elmer_solver::{SolverCtx, SolverError};

use crate::geom::{cross, dot, norm, V3};
use crate::ShellError;

const DOFS: usize = 6;
/// `AEPS = 10 * EPSILON(1.0_dp)`.
const AEPS: f64 = 10.0 * f64::EPSILON;

/// Nodal material and load data of a beam element.
pub(crate) struct BeamInput {
    pub youngs: Vec<f64>,
    pub shear: Vec<f64>,
    pub form_factor: Vec<f64>,
    pub area: Vec<f64>,
    pub torsion: Vec<f64>,
    pub moment2: Vec<f64>,
    pub moment3: Vec<f64>,
    /// `Body Force 1..3` at the nodes.
    pub load: [Vec<f64>; 3],
    /// `Director` or `Principal Direction 2` of the material.
    pub director: Option<V3>,
    pub principal2: Option<V3>,
    /// `Moment-free Axis` (default 3).
    pub moment_free_axis: usize,
    /// `Density` at the nodes when the mass matrix is assembled
    /// (`MassAssembly`).
    pub density: Option<Vec<f64>>,
}

/// The optional arguments of `BeamStiffnessMatrix`.
pub(crate) struct BeamOpts {
    /// `CombineWithShell`: the beam is a section of ShellSolver's model.
    pub combine_with_shell: Option<ShellSection>,
    /// `LargeDeflection`, with `LocalSol` the previous iterate.
    pub large_deflection: bool,
}

/// What `CombineWithShell = .TRUE.` needs (SolidMechanicsUtils.F90:386-487).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct ShellSection {
    /// `Beam Axis Offset 2` and `Beam Axis Offset 3`, when either is given.
    pub offset: Option<[f64; 2]>,
    /// `RotationNeeded`: the shell's rotation-like dofs are the directional
    /// derivatives (neither `Rotate DOFs` nor `Drilling DOFs`).
    pub rotate: bool,
}

/// The element system of `BeamStiffnessMatrix` (`12 x 12`, row-major).
pub(crate) struct BeamLocal {
    pub stiff: Vec<f64>,
    pub force: Vec<f64>,
    /// `RHSForce`: the load before the large-deflection residual.
    pub rhs: Vec<f64>,
    /// The mass matrix of `MassAssembly` (the leading block, uncondensed).
    pub mass: Option<Vec<f64>>,
}

/// The material and body force data `BeamStiffnessMatrix` reads at the
/// element's nodes (SolidMechanicsUtils.F90:134-216): `Density` with
/// `mass` (`MassAssembly`).
pub(crate) fn beam_input(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    mat: &ParamMap,
    bf: Option<&ParamMap>,
    mass: bool,
) -> Result<BeamInput, SolverError> {
    let need = |key: &str, what: &str| -> Result<Vec<f64>, SolverError> {
        ctx.real_at_nodes(mat, key, e)?
            .ok_or_else(|| SolverError::fatal("BeamStiffnessMatrix", format!("{what} needed")))
    };
    let youngs = need("youngs modulus", "Youngs Modulus")?;
    let shear = need("shear modulus", "Shear Modulus")?;
    let form_factor = ctx
        .real_at_nodes(mat, "shear correction factor", e)?
        .unwrap_or_else(|| vec![1.0; 2]);
    let area = need("cross section area", "Cross Section Area")?;
    let torsion = need("torsional constant", "Torsional Constant")?;
    let (moment2, moment3) = match ctx.real_at_nodes(mat, "second moment of area", e)? {
        Some(m) => (m.clone(), m),
        None => (
            need("second moment of area 2", "Second Moment of Area 2")?,
            need("second moment of area 3", "Second Moment of Area 3")?,
        ),
    };
    let density = if mass {
        Some(need("density", "Density")?)
    } else {
        None
    };
    let mut load: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0; 2]);
    if let Some(bf) = bf {
        for (i, l) in load.iter_mut().enumerate() {
            if let Some(v) = ctx.real_at_nodes(bf, &format!("body force {}", i + 1), e)? {
                *l = v;
            }
        }
    }
    let array3 = |key: &str| -> Option<V3> {
        match mat.get(key)? {
            Value::Real { data, .. } => {
                let mut d = [0.0f64; 3];
                for (i, x) in data.iter().take(3).enumerate() {
                    d[i] = *x;
                }
                Some(d)
            }
            _ => None,
        }
    };
    Ok(BeamInput {
        youngs,
        shear,
        form_factor,
        area,
        torsion,
        moment2,
        moment3,
        load,
        director: array3("director"),
        principal2: array3("principal direction 2"),
        moment_free_axis: mat.integer("moment-free axis").unwrap_or(3).clamp(1, 3) as usize,
        density,
    })
}

/// `TangentDirections( Normal, Tangent1, Tangent2 )`.
fn tangent_directions(n: V3) -> (V3, V3) {
    let (n1, n2, n3) = (n[0].abs(), n[1].abs(), n[2].abs());
    let mut t1 = if n1 <= n3 && n2 <= n3 {
        [0.0, -n[2], n[1]]
    } else {
        [-n[1], n[0], 0.0]
    };
    let s = norm(&t1);
    for x in &mut t1 {
        *x /= s;
    }
    let mut t2 = [
        n[1] * t1[2] - n[2] * t1[1],
        n[2] * t1[0] - n[0] * t1[2],
        n[0] * t1[1] - n[1] * t1[0],
    ];
    let s = norm(&t2);
    for x in &mut t2 {
        *x /= s;
    }
    (t1, t2)
}

/// `R^T (K R)` and `R^T F` for `n x n` row-major `K`, `R`.
fn rotate(k: &mut [f64], f: &mut [f64], r: &[f64], n: usize) {
    let mut kr = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for l in 0..n {
                s += k[i * n + l] * r[l * n + j];
            }
            kr[i * n + j] = s;
        }
    }
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for l in 0..n {
                s += r[l * n + i] * kr[l * n + j];
            }
            k[i * n + j] = s;
        }
    }
    let fo: Vec<f64> = (0..n)
        .map(|i| {
            let mut s = 0.0;
            for l in 0..n {
                s += r[l * n + i] * f[l];
            }
            s
        })
        .collect();
    f[..n].copy_from_slice(&fo);
}

/// The beam's local system. `basis(u, L)` gives the three basis functions
/// (the two nodal ones and the bubble) and their derivatives at `u` on the
/// element `[0, L]` (`LocalNodes`) with `DetJ`; `points` are the rule;
/// `prev` the previous solution (large deflection).
pub(crate) fn beam_stiffness(
    xyz: [V3; 2],
    inp: &BeamInput,
    points: &[(f64, f64)],
    basis: &dyn Fn(f64, f64) -> Result<([f64; 3], [f64; 3], f64), ShellError>,
    opts: &BeamOpts,
    prev: &[f64],
) -> Result<BeamLocal, ShellError> {
    let n = 2;
    let nd = 3;
    let nt = nd * DOFS;
    let mut stiff = vec![0.0f64; nt * nt];
    let mut force = vec![0.0f64; nt];
    let mut mass = inp.density.as_ref().map(|_| vec![0.0f64; nt * nt]);
    let mut e1 = [
        xyz[1][0] - xyz[0][0],
        xyz[1][1] - xyz[0][1],
        xyz[1][2] - xyz[0][2],
    ];
    let l = norm(&e1);
    e1 = [1.0 / l * e1[0], 1.0 / l * e1[1], 1.0 / l * e1[2]];
    let (e2, e3) = if let Some(d) = inp.director {
        let nr = norm(&d);
        let e3 = [1.0 / nr * d[0], 1.0 / nr * d[1], 1.0 / nr * d[2]];
        if dot(&e1, &e3).abs() > 100.0 * AEPS {
            return Err(ShellError::Fatal(
                "BeamStiffnessMatrix: Director should be orthogonal to the beam axis".into(),
            ));
        }
        (cross(e3, e1), e3)
    } else {
        let (e2, e3) = if let Some(d) = inp.principal2 {
            let nr = norm(&d);
            let e2 = [1.0 / nr * d[0], 1.0 / nr * d[1], 1.0 / nr * d[2]];
            (e2, cross(e1, e2))
        } else {
            if (0..n).any(|i| (inp.moment3[i] - inp.moment2[i]).abs() > 5.0 * AEPS) {
                return Err(ShellError::Fatal(
                    "BeamStiffnessMatrix: The default principal directions need the same moments of area".into(),
                ));
            }
            tangent_directions(e1)
        };
        if dot(&e1, &e2).abs() > 100.0 * AEPS {
            return Err(ShellError::Fatal(
                "BeamStiffnessMatrix: Principal Direction 2 should be orthogonal to the beam axis"
                    .into(),
            ));
        }
        (e2, e3)
    };
    // SUM( Basis(1:n) * a(1:n) ), n = 2.
    let sum2 = |b: &[f64; 3], a: &[f64]| {
        let mut acc = 0.0;
        for i in 0..2 {
            acc += b[i] * a[i];
        }
        acc
    };
    for &(u, s) in points {
        let (b, db, det_j) = basis(u, l)?;
        let f = [
            sum2(&b, &inp.load[0]),
            sum2(&b, &inp.load[1]),
            sum2(&b, &inp.load[2]),
        ];
        let e = sum2(&b, &inp.youngs);
        let g = sum2(&b, &inp.shear);
        let ff = sum2(&b, &inp.form_factor);
        let a = sum2(&b, &inp.area);
        let ed = [
            g * sum2(&b, &inp.torsion),
            e * sum2(&b, &inp.moment2),
            e * sum2(&b, &inp.moment3),
        ];
        // MOI, Mass_per_Length (the damping enters transient runs only).
        let rho_moi_mpl = inp.density.as_ref().map(|d| {
            let rho = sum2(&b, d);
            (rho, rho / e * (ed[1] + ed[2]), rho * a)
        });
        let ga = ff * g * a;
        let ea = e * a;
        let w = s * det_j;
        let idx = |p: usize, q: usize, i: usize, j: usize| (p * DOFS + i) * nt + q * DOFS + j;
        for p in 0..nd {
            for q in 0..nd {
                stiff[idx(p, q, 0, 0)] += ea * db[q] * db[p] * w;
                stiff[idx(p, q, 1, 1)] += ga * db[q] * db[p] * w;
                stiff[idx(p, q, 2, 2)] += ga * db[q] * db[p] * w;
                if let (Some(m), Some((_, _, mpl))) = (mass.as_mut(), rho_moi_mpl) {
                    for c in 0..3 {
                        m[idx(p, q, c, c)] += mpl * b[q] * b[p] * w;
                    }
                }
                if q >= n {
                    continue;
                }
                stiff[idx(p, q, 1, 5)] -= ga * b[q] * db[p] * w;
                stiff[idx(p, q, 2, 4)] += ga * b[q] * db[p] * w;
            }
            force[p * DOFS] += w * dot(&f, &e1) * b[p];
            force[p * DOFS + 1] += w * dot(&f, &e2) * b[p];
            force[p * DOFS + 2] += w * dot(&f, &e3) * b[p];
            if p >= n {
                continue;
            }
            for q in 0..nd {
                stiff[idx(p, q, 4, 2)] += ga * b[p] * db[q] * w;
                stiff[idx(p, q, 5, 1)] -= ga * b[p] * db[q] * w;
                if q >= n {
                    continue;
                }
                stiff[idx(p, q, 3, 3)] += ed[0] * db[q] * db[p] * w;
                stiff[idx(p, q, 4, 4)] =
                    stiff[idx(p, q, 4, 4)] + ed[1] * db[q] * db[p] * w + ga * b[p] * b[q] * w;
                stiff[idx(p, q, 5, 5)] =
                    stiff[idx(p, q, 5, 5)] + ed[2] * db[q] * db[p] * w + ga * b[p] * b[q] * w;
                if let (Some(m), Some((rho, moi, _))) = (mass.as_mut(), rho_moi_mpl) {
                    m[idx(p, q, 3, 3)] += moi * b[q] * b[p] * w;
                    m[idx(p, q, 4, 4)] += rho / e * ed[1] * b[q] * b[p] * w;
                    m[idx(p, q, 5, 5)] += rho / e * ed[2] * b[q] * b[p] * w;
                }
            }
        }
    }

    // BeamCondensate( 2, 1, 6, 3, Stiff, Force ): the bubble's three
    // displacement dofs.
    let m = n * DOFS;
    let bd = [m, m + 1, m + 2];
    let mut kbb = [0.0f64; 9];
    for i in 0..3 {
        for j in 0..3 {
            // column-major for InvertMatrix
            kbb[i + 3 * j] = stiff[bd[i] * nt + bd[j]];
        }
    }
    invert_matrix(&mut kbb, 3)
        .ok_or_else(|| ShellError::Fatal("BeamCondensate: singular bubble block".into()))?;
    let kbbm = |i: usize, j: usize| kbb[i + 3 * j];
    let fb: [f64; 3] = std::array::from_fn(|i| force[bd[i]]);
    let kfb: [f64; 3] = std::array::from_fn(|i| {
        let mut s = 0.0;
        for j in 0..3 {
            s += kbbm(i, j) * fb[j];
        }
        s
    });
    let mut kbl = vec![[0.0f64; 3]; m];
    for c in 0..m {
        for i in 0..3 {
            let mut s = 0.0;
            for j in 0..3 {
                s += kbbm(i, j) * stiff[bd[j] * nt + c];
            }
            kbl[c][i] = s;
        }
    }
    let mut k = vec![0.0f64; m * m];
    let mut fr = vec![0.0f64; m];
    for r in 0..m {
        let mut s = 0.0;
        for j in 0..3 {
            s += stiff[r * nt + bd[j]] * kfb[j];
        }
        fr[r] = force[r] - s;
        for c in 0..m {
            let mut s = 0.0;
            for j in 0..3 {
                s += stiff[r * nt + bd[j]] * kbl[c][j];
            }
            k[r * m + c] = stiff[r * nt + c] - s;
        }
    }

    // The leading block of the (uncondensed) mass matrix.
    let mut mass = mass.map(|mm| {
        let mut out = vec![0.0f64; m * m];
        for r in 0..m {
            out[r * m..(r + 1) * m].copy_from_slice(&mm[r * nt..r * nt + m]);
        }
        out
    });

    if let Some(shell) = opts.combine_with_shell {
        let mut apply = |r: &[f64]| {
            rotate(&mut k, &mut fr, r, m);
            if let Some(mm) = mass.as_mut() {
                rotate(mm, &mut vec![0.0f64; m], r, m);
            }
        };
        // The beam axis off the mid-surface: u = u_mid + theta x offset.
        if let Some([offset2, offset3]) = shell.offset {
            let mut r = vec![0.0f64; m * m];
            for i in 0..n {
                let i0 = i * DOFS;
                for c in 0..DOFS {
                    r[(i0 + c) * m + i0 + c] = 1.0;
                }
                r[i0 * m + i0 + 4] = offset3;
                r[i0 * m + i0 + 5] = -offset2;
            }
            apply(&r);
        }
        // The rotation variables that conform with the shell's moments.
        if shell.rotate {
            let mut r = vec![0.0f64; m * m];
            for i in 0..n {
                let i0 = i * DOFS;
                r[i0 * m + i0] = 1.0;
                r[(i0 + 1) * m + i0 + 1] = 1.0;
                r[(i0 + 2) * m + i0 + 2] = 1.0;
                r[(i0 + 3) * m + i0 + 4] = 1.0;
                r[(i0 + 4) * m + i0 + 3] = -1.0;
                r[(i0 + 5) * m + i0 + 5] = 1.0;
            }
            apply(&r);
        }
        for p in 0..n {
            let i = p * DOFS + 2 + inp.moment_free_axis;
            for c in 0..m {
                k[i * m + c] = 0.0;
                k[c * m + i] = 0.0;
                if let Some(mm) = mass.as_mut() {
                    mm[i * m + c] = 0.0;
                    mm[c * m + i] = 0.0;
                }
            }
            k[i * m + i] = 1.0e1 * AEPS;
            fr[i] = 0.0;
        }
    }
    // The rotation to global components.
    let mut r = vec![0.0f64; m * m];
    let blk = [e1, e2, e3];
    for i in 0..n {
        let i0 = i * DOFS;
        for a in 0..3 {
            for c in 0..3 {
                r[(i0 + a) * m + i0 + c] = blk[a][c];
                r[(i0 + 3 + a) * m + i0 + 3 + c] = blk[a][c];
            }
        }
    }
    rotate(&mut k, &mut fr, &r, m);
    let rhs = fr.clone();
    if opts.large_deflection {
        for i in 0..m {
            let mut s = 0.0;
            for j in 0..m {
                s += k[i * m + j] * prev[j];
            }
            fr[i] -= s;
        }
    }
    if let Some(mm) = mass.as_mut() {
        let mut dummy = vec![0.0f64; m];
        rotate(mm, &mut dummy, &r, m);
    }
    Ok(BeamLocal {
        stiff: k,
        force: fr,
        rhs,
        mass,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(mass: bool) -> BeamInput {
        let c = |x: f64| vec![x; 2];
        BeamInput {
            youngs: c(2.0),
            shear: c(1.0),
            form_factor: c(1.0),
            area: c(3.0),
            torsion: c(0.5),
            moment2: c(0.25),
            moment3: c(0.25),
            load: [c(0.0), c(0.0), c(0.0)],
            director: None,
            principal2: None,
            moment_free_axis: 3,
            density: mass.then(|| c(5.0)),
        }
    }

    /// The linear basis on `[0, L]` with the product bubble and the
    /// three-point Gauss rule.
    fn product_basis(u: f64, l: f64) -> Result<([f64; 3], [f64; 3], f64), ShellError> {
        let b = [(1.0 - u) / 2.0, (1.0 + u) / 2.0];
        let db = [-1.0 / l, 1.0 / l];
        Ok((
            [b[0], b[1], b[0] * b[1]],
            [db[0], db[1], db[0] * b[1] + b[0] * db[1]],
            l / 2.0,
        ))
    }

    fn gauss3() -> Vec<(f64, f64)> {
        let r = (3.0f64 / 5.0).sqrt();
        vec![(-r, 5.0 / 9.0), (0.0, 8.0 / 9.0), (r, 5.0 / 9.0)]
    }

    const OPTS: BeamOpts = BeamOpts {
        combine_with_shell: None,
        large_deflection: false,
    };

    /// A beam along x: the axial block is EA/L [1 -1; -1 1] and the system
    /// is symmetric.
    #[test]
    fn axial_stiffness_and_symmetry() {
        let l = 2.0;
        let out = beam_stiffness(
            [[0.0; 3], [l, 0.0, 0.0]],
            &input(false),
            &gauss3(),
            &product_basis,
            &OPTS,
            &[],
        )
        .unwrap();
        let k = &out.stiff;
        let ea_l = 2.0 * 3.0 / l;
        assert!((k[0] - ea_l).abs() < 1e-14);
        assert!((k[6] + ea_l).abs() < 1e-14);
        for i in 0..12 {
            for j in 0..12 {
                assert!((k[i * 12 + j] - k[j * 12 + i]).abs() < 1e-12, "{i} {j}");
            }
        }
        assert!(out.mass.is_none());
    }

    /// The translational mass of each displacement component adds up to
    /// rho A L and the rotational one to rho (I2 + I3) L.
    #[test]
    fn mass_matrix_totals() {
        let l = 1.5;
        // A skew axis: the rotation to global components keeps the totals.
        let dir = [1.0 / 3.0f64.sqrt(); 3];
        let out = beam_stiffness(
            [[0.0; 3], [l * dir[0], l * dir[1], l * dir[2]]],
            &input(true),
            &gauss3(),
            &product_basis,
            &OPTS,
            &[],
        )
        .unwrap();
        let m = out.mass.unwrap();
        let block_sum = |c: usize| {
            let mut s = 0.0;
            for p in 0..2 {
                for q in 0..2 {
                    s += m[(p * 6 + c) * 12 + q * 6 + c];
                }
            }
            s
        };
        let total_u: f64 = (0..3).map(block_sum).sum();
        assert!((total_u - 3.0 * 5.0 * 3.0 * l).abs() < 1e-12, "{total_u}");
        let total_theta: f64 = (3..6).map(block_sum).sum();
        // MOI + rho/E (E I2) + rho/E (E I3) = 2 rho (I2 + I3).
        assert!((total_theta - 2.0 * 5.0 * 0.5 * l).abs() < 1e-12, "{total_theta}");
    }

    /// A section of a shell along x with `e2 = y`, `e3 = z` (`Principal
    /// Direction 2 = 0 1 0`): an axis offset `c` along the director moves
    /// the axial displacement to `u1 + c theta2`, so the bending entry of
    /// theta2 gains `EA/L c^2` and couples to u1 by `EA/L c`; the shell's
    /// dofs 4 and 5 are `(-theta2, theta1)` with `RotationNeeded`.
    #[test]
    fn shell_section_offset_and_rotation() {
        let (l, c) = (2.0, 0.5);
        let mut inp = input(true);
        inp.principal2 = Some([0.0, 1.0, 0.0]);
        let run = |offset, rotate| {
            let opts = BeamOpts { combine_with_shell: Some(ShellSection { offset, rotate }), large_deflection: false };
            beam_stiffness([[0.0; 3], [l, 0.0, 0.0]], &inp, &gauss3(), &product_basis, &opts, &[]).unwrap()
        };
        let ea_l = 2.0 * 3.0 / l;
        let plain = run(None, false);
        let off = run(Some([0.25, c]), false);
        let at = |m: &[f64], i: usize, j: usize| m[i * 12 + j];
        assert!((at(&off.stiff, 0, 4) - at(&plain.stiff, 0, 4) - ea_l * c).abs() < 1e-13);
        assert!((at(&off.stiff, 4, 4) - at(&plain.stiff, 4, 4) - ea_l * c * c).abs() < 1e-13);
        // The translational mass is rho A L / 3 on the diagonal.
        let (mp, mo) = (plain.mass.as_ref().unwrap(), off.mass.as_ref().unwrap());
        let ral = 5.0 * 3.0 * l / 3.0;
        assert!((at(mp, 0, 0) - ral).abs() < 1e-13);
        assert!((at(mo, 4, 4) - at(mp, 4, 4) - ral * c * c).abs() < 1e-13);
        let turned = run(None, true);
        assert!((at(&turned.stiff, 3, 3) - at(&plain.stiff, 4, 4)).abs() < 1e-13);
        assert!((at(&turned.stiff, 4, 4) - at(&plain.stiff, 3, 3)).abs() < 1e-13);
        assert!((at(&turned.stiff, 2, 3) + at(&plain.stiff, 2, 4)).abs() < 1e-13);
        // The moment-free axis (3) keeps a minimal stiffness and no mass.
        for o in [&plain, &off, &turned] {
            assert_eq!(at(&o.stiff, 5, 5), 10.0 * AEPS);
            assert_eq!(at(&o.stiff, 5, 0), 0.0);
            assert_eq!(at(o.mass.as_ref().unwrap(), 5, 5), 0.0);
        }
    }

    /// Unequal moments of area need the principal directions.
    #[test]
    fn default_frame_needs_equal_moments() {
        let mut inp = input(false);
        inp.moment3 = vec![1.0; 2];
        let r = beam_stiffness(
            [[0.0; 3], [1.0, 0.0, 0.0]],
            &inp,
            &gauss3(),
            &product_basis,
            &OPTS,
            &[],
        );
        assert!(r.is_err());
    }
}
