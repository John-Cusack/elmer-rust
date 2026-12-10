//! The reluctivity of `WhitneyAVSolver` and `MagnetoDynamicsCalcFields`
//! beyond a constant scalar: the tensor `Reluctivity` of
//! `GetReluctivityTensorR` / `GetReluctivityTensorC` (Utils.F90:259, 296),
//! given at the nodes, and the `Reluctivity Function` evaluated at each
//! integration point with `B` as its three internal variables
//! (`ListInitElementKeyword(mu_h, 'Material', 'Reluctivity Function',
//! EvaluateAtIp=.TRUE., DummyCount=3)`).

use elmer_core::{ElemId, ParamMap, Params, Value};
use elmer_solver::{SolverCtx, SolverError};

use crate::material::PI;

/// The array dimensions of a keyword value (a scalar is 1x1).
fn dims(v: &Value) -> (usize, usize) {
    match v {
        Value::Real { rows, cols, .. } => (*rows, *cols),
        Value::Dependent(d) => (d.rows.max(1), d.cols.max(1)),
        _ => (1, 1),
    }
}

/// Whether the material has a `Reluctivity Function` (`HasReluctivityFunction`).
pub fn has_function(material: &ParamMap) -> bool {
    material.get("reluctivity function").is_some()
}

/// The keyword `GetReluctivityTensorR` reads when it is an array of more
/// than one entry (`HasTensorReluctivity` that does not collapse to the
/// scalar): `Reluctivity`, else `Relative Reluctivity`. `None` for a
/// scalar one, or none.
pub fn tensor_key(material: &ParamMap) -> Option<&'static str> {
    let key = ["reluctivity", "relative reluctivity"].into_iter().find(|k| material.get(k).is_some())?;
    (dims(material.get(key)?) != (1, 1)).then_some(key)
}

/// `GetReluctivity(Material, Acoef_t, n, HasTensorReluctivity)` of an
/// array (WhitneyAVSolver.F90:925-939, CalcFields.F90:1333-1349): the 3x3
/// tensor at each node of `e`, `Acoef_t(i,j,k)`; a column (`SIZE(Acoef_t,2)
/// == 1`) gives the diagonal. `Relative Reluctivity` is times `1/mu0`.
/// `None` without a tensor keyword.
pub fn nodal_tensor(ctx: &SolverCtx<'_>, material: &ParamMap, e: ElemId, caller: &str) -> Result<Option<Vec<[[f64; 3]; 3]>>, SolverError> {
    let Some(key) = tensor_key(material) else { return Ok(None) };
    let Some((rows, cols, mut vals)) = ctx.real_array_at_nodes(material, key, e)? else { return Ok(None) };
    if key == "relative reluctivity" {
        let nu_vacuum = match ctx.constants().real("permeability of vacuum") {
            Some(mu0) => 1.0 / mu0,
            None => 1.0 / (PI * 4.0e-7),
        };
        for v in vals.iter_mut() {
            *v *= nu_vacuum;
        }
    }
    if rows != 3 {
        return Err(SolverError::fatal(caller, "Reluctivity tensor should be of size 3x3"));
    }
    if cols != 1 && cols != 3 {
        return Err(SolverError::Unsupported(format!("{caller}: a 3x{cols} reluctivity array")));
    }
    let rc = rows * cols;
    let n = vals.len() / rc;
    let mut out = vec![[[0.0; 3]; 3]; n];
    for (k, t) in out.iter_mut().enumerate() {
        let v = &vals[k * rc..(k + 1) * rc];
        for i in 0..3 {
            if cols == 1 {
                t[i][i] = v[i];
            } else {
                for j in 0..3 {
                    t[i][j] = v[i * cols + j];
                }
            }
        }
    }
    Ok(Some(out))
}

/// `A_t(i,j) = SUM(Basis(1:n) * Acoef_t(i,j,1:n))`.
pub fn interp_tensor(basis: &[f64], nodes: &[[[f64; 3]; 3]]) -> [[f64; 3]; 3] {
    let mut a = [[0.0; 3]; 3];
    for (i, ai) in a.iter_mut().enumerate() {
        for (j, aij) in ai.iter_mut().enumerate() {
            let mut s = 0.0;
            for (b, t) in basis.iter().zip(nodes) {
                s += b * t[i][j];
            }
            *aij = s;
        }
    }
    a
}

/// `ListGetElementReal(mu_h, Basis, Element, GaussPoint = t, Rdim =
/// mudim, Rtensor = MuTensor, DummyVals = b)` of the material's `Reluctivity
/// Function` at point `t` (1-based) of `e`: the 3x3 tensor.
pub fn function_at(
    ctx: &SolverCtx<'_>,
    material: &ParamMap,
    e: ElemId,
    basis: &[f64],
    t: usize,
    b: &[f64; 3],
    caller: &str,
) -> Result<[[f64; 3]; 3], SolverError> {
    let (rows, cols, v) = ctx
        .element_array_at_ip_dummies(material, "reluctivity function", e, basis, t, b)?
        .ok_or_else(|| SolverError::fatal(caller, "no Reluctivity Function"))?;
    if rows < 3 || cols < 3 {
        return Err(SolverError::fatal(caller, "Specify Reluctivity Function as a full (3x3)-tensor"));
    }
    let mut a = [[0.0; 3]; 3];
    for (i, ai) in a.iter_mut().enumerate() {
        for (j, aij) in ai.iter_mut().enumerate() {
            *aij = v[i * cols + j];
        }
    }
    Ok(a)
}

/// [`function_at`] as `MagnetoDynamicsCalcFields` reads it (CalcFields.F90:
/// 1717-1727): `Fatal` only below a 2-dimensional tensor, and the tensor is
/// only as large as declared (`Nu(k,l) = muTensor(k,l)` for `k, l <=
/// MIN(3, SIZE)`), the rest of `Nu` staying zero.
pub fn function_at_calcfields(
    ctx: &SolverCtx<'_>,
    material: &ParamMap,
    e: ElemId,
    basis: &[f64],
    t: usize,
    b: &[f64; 3],
    caller: &str,
) -> Result<[[f64; 3]; 3], SolverError> {
    let (rows, cols, v) = ctx
        .element_array_at_ip_dummies(material, "reluctivity function", e, basis, t, b)?
        .ok_or_else(|| SolverError::fatal(caller, "no Reluctivity Function"))?;
    if rows * cols == 1 {
        return Err(SolverError::fatal(caller, "Specify Reluctivity Function as a tensor"));
    }
    // A row or column vector: its `Fdim` is not ported.
    if rows < 2 || cols < 2 {
        return Err(SolverError::Unsupported(format!("{caller}: a {rows}x{cols} Reluctivity Function")));
    }
    let mut a = [[0.0; 3]; 3];
    for (i, ai) in a.iter_mut().enumerate().take(rows.min(3)) {
        for (j, aij) in ai.iter_mut().enumerate().take(cols.min(3)) {
            *aij = v[i * cols + j];
        }
    }
    Ok(a)
}

/// The Newton derivative of a `Reluctivity Function` at one point.
pub(crate) struct NewtonTerm {
    pub a_t_der: [[f64; 3]; 3],
    pub b_ip: [f64; 3],
    pub babs: f64,
}

/// A `Reluctivity Function` of `B` at one point: the 3x3 tensor.
pub(crate) type TensorOfB<'a, E> = dyn FnMut(&[f64; 3]) -> Result<[[f64; 3]; 3], E> + 'a;

/// The `HasReluctivityFunction` branch at one point (WhitneyAVSolver.F90:
/// 2168-2185): `B_ip` of the local solution's edge part `aloc_e`, `A_t` the
/// function at `B_ip`, and with Newton (`newton_eps`) the central
/// difference `(F((1+eps) B) - F((1-eps) B)) / (2 eps |B|)`.
pub(crate) fn function_point<E>(
    eval: &mut TensorOfB<'_, E>,
    aloc_e: &[f64],
    curl: &[[f64; 3]],
    newton_eps: Option<f64>,
) -> Result<([[f64; 3]; 3], Option<NewtonTerm>), E> {
    let (b_ip, babs) = crate::local::b_at_point(aloc_e, curl);
    let a_t = eval(&b_ip)?;
    let Some(eps) = newton_eps else { return Ok((a_t, None)) };
    let plus = eval(&b_ip.map(|x| (1.0 + eps) * x))?;
    let minus = eval(&b_ip.map(|x| (1.0 - eps) * x))?;
    let mut a_t_der = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            a_t_der[i][j] = (plus[i][j] - minus[i][j]) / (2.0 * eps * babs);
        }
    }
    Ok((a_t, Some(NewtonTerm { a_t_der, b_ip, babs })))
}
