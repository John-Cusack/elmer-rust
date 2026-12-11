//! Material and source coefficients of `WhitneyAVSolver`, read the way
//! `MagnetoDynamicsUtils` does. Only constant keyword values are taken;
//! anything evaluated per node or point is refused for now.

use elmer_core::{ParamMap, Params, Value};

use crate::error::MagnetoError;

/// Elmer's `PI` (Types.F90).
pub const PI: f64 = std::f64::consts::PI;

/// A constant real array: `(rows, cols, row-major data)`.
pub type ConstArray<'a> = (usize, usize, &'a [f64]);

/// A constant real array keyword.
pub fn const_array<'a>(p: &'a ParamMap, key: &str) -> Result<Option<ConstArray<'a>>, MagnetoError> {
    match p.get(key) {
        None => Ok(None),
        Some(Value::Real { rows, cols, data }) => Ok(Some((*rows, *cols, data))),
        Some(_) => Err(MagnetoError::unsupported(format!("a non-constant value for '{key}'"))),
    }
}

/// A constant scalar keyword (`ListGetConstReal`).
pub fn const_real(p: &ParamMap, key: &str) -> Result<Option<f64>, MagnetoError> {
    match const_array(p, key)? {
        None => Ok(None),
        Some((1, 1, d)) => Ok(Some(d[0])),
        Some(_) => Err(MagnetoError::unsupported(format!("an array value for '{key}'"))),
    }
}

/// `Permeability of Vacuum` from Constants, default `PI * 4.0d-7`.
fn mu_vacuum(constants: &ParamMap) -> Result<f64, MagnetoError> {
    Ok(const_real(constants, "permeability of vacuum")?.unwrap_or(PI * 4.0e-7))
}

/// The scalar reluctivity of a material: `GetReluctivityTensorR`
/// (`Reluctivity`, then `Relative Reluctivity` times `1/mu0`, as a 1x1
/// array), falling back to `GetReluctivityR` (`1/(mu0 mu_r)` from `Relative
/// Permeability`, else `1/Permeability`) (Utils.F90:171, 259).
pub fn reluctivity(material: &ParamMap, constants: &ParamMap) -> Result<f64, MagnetoError> {
    for key in ["h-b curve", "reluctivity function"] {
        if material.get(key).is_some() {
            return Err(MagnetoError::unsupported(format!("material '{key}'")));
        }
    }
    let mu0 = mu_vacuum(constants)?;
    if let Some(nu) = const_real(material, "reluctivity")? {
        return Ok(nu);
    }
    if let Some(r) = const_real(material, "relative reluctivity")? {
        let nu_vacuum = 1.0 / mu0;
        return Ok(nu_vacuum * r);
    }
    if let Some(mur) = const_real(material, "relative permeability")? {
        return Ok(1.0 / (mu0 * mur));
    }
    if let Some(mu) = const_real(material, "permeability")? {
        return Ok(1.0 / mu);
    }
    Err(MagnetoError::Input(
        "Give > Relative Permeability < or > Reluctivity <  for material!".into(),
    ))
}

/// The array of `keys[0]`, else `keys[1]` times `1/mu0`, as a 3x3 tensor
/// (`GetRealArray` in `GetReluctivityTensorC`, Utils.F90:296): its declared
/// size and the tensor, a scalar or a column on the diagonal.
#[allow(clippy::type_complexity)]
fn const_tensor(material: &ParamMap, constants: &ParamMap, keys: [&str; 2]) -> Result<Option<((usize, usize), [[f64; 3]; 3])>, MagnetoError> {
    let (key, factor) = if material.get(keys[0]).is_some() {
        (keys[0], None)
    } else if material.get(keys[1]).is_some() {
        (keys[1], Some(1.0 / mu_vacuum(constants)?))
    } else {
        return Ok(None);
    };
    let Some((rows, cols, d)) = const_array(material, key)? else { return Ok(None) };
    let at = |k: usize| factor.map_or(d[k], |f| f * d[k]);
    let mut t = [[0.0; 3]; 3];
    match (rows, cols) {
        (1, 1) => (0..3).for_each(|i| t[i][i] = at(0)),
        (3, 1) => (0..3).for_each(|i| t[i][i] = at(i)),
        (3, 3) => (0..9).for_each(|k| t[k / 3][k % 3] = at(k)),
        (3, _) => return Err(MagnetoError::unsupported(format!("a 3x{cols} '{key}'"))),
        _ => return Err(MagnetoError::Input("Reluctivity tensor should be of size 3x3".into())),
    }
    Ok(Some(((rows, cols), t)))
}

/// The complex reluctivity of `GetReluctivityTensorC` (Utils.F90:296) where
/// a material gives an array `Reluctivity` or a `Reluctivity im` (or their
/// `Relative` forms): its real and imaginary parts. `None` for a real
/// scalar, or none, which [`reluctivity`] reads.
#[allow(clippy::type_complexity)]
pub fn complex_reluctivity(material: &ParamMap, constants: &ParamMap) -> Result<Option<([[f64; 3]; 3], [[f64; 3]; 3])>, MagnetoError> {
    let re = const_tensor(material, constants, ["reluctivity", "relative reluctivity"])?;
    let im = const_tensor(material, constants, ["reluctivity im", "relative reluctivity im"])?;
    match (re, im) {
        (None, None) | (Some(((1, 1), _)), None) => Ok(None),
        (Some((a, _)), Some((b, _))) if a != b => {
            Err(MagnetoError::Input("GetReluctivityTensorC: Reluctivity and Reluctivity im of different size".into()))
        }
        (re, im) => Ok(Some((re.map_or([[0.0; 3]; 3], |r| r.1), im.map_or([[0.0; 3]; 3], |i| i.1)))),
    }
}

/// `GetElectricConductivityTensor(..., 're', ...)` (MagnetoDynamicsUtils.F90:37):
/// a scalar fills the diagonal, a row or column vector the first three
/// diagonal entries, a matrix the leading 3x3 block.
pub fn conductivity(material: &ParamMap) -> Result<[[f64; 3]; 3], MagnetoError> {
    let mut c = [[0.0; 3]; 3];
    let Some((rows, cols, d)) = const_array(material, "electric conductivity")? else {
        return Ok(c);
    };
    if rows == 1 && cols == 1 {
        for (i, ci) in c.iter_mut().enumerate() {
            ci[i] = d[0];
        }
    } else if rows == 1 {
        for i in 0..cols.min(3) {
            c[i][i] = d[i];
        }
    } else if cols == 1 {
        for i in 0..rows.min(3) {
            c[i][i] = d[i];
        }
    } else {
        for i in 0..rows.min(3) {
            for j in 0..cols.min(3) {
                c[i][j] = d[i * cols + j];
            }
        }
    }
    Ok(c)
}

/// `GetRealVector(list, v, name)` for constant components: `name 1..3`
/// or a `name(3)` array. `None` when no component is given.
pub fn const_vector(p: &ParamMap, name: &str) -> Result<Option<[f64; 3]>, MagnetoError> {
    if let Some((rows, cols, d)) = const_array(p, name)? {
        if rows * cols < 3 {
            return Err(MagnetoError::unsupported(format!("'{name}' with fewer than 3 entries")));
        }
        return Ok(Some([d[0], d[1], d[2]]));
    }
    let mut v = [0.0; 3];
    let mut found = false;
    for (i, vi) in v.iter_mut().enumerate() {
        if let Some(x) = const_real(p, &format!("{name} {}", i + 1))? {
            *vi = x;
            found = true;
        }
    }
    Ok(found.then_some(v))
}


/// A material's `H-B Curve` as `WhitneyAVSolver_Init` leaves it
/// (WhitneyAVSolver.F90:291-304): the real `(n,2)` array turned into a
/// dependence table by `ListRealArrayToDepReal` (Lists.F90:4018), `B` the
/// first column and `H` the second, with cubic coefficients where `Cubic
/// spline for H-B curve` is set and `n > 3`.
pub struct HbCurve {
    pub tv: Vec<f64>,
    pub fv: Vec<f64>,
    pub cubic: Option<Vec<f64>>,
}

impl HbCurve {
    /// `ListGetFun(Material, 'h-b curve', x)`: `InterpolateCurve`.
    pub fn h(&self, b: f64) -> f64 {
        elmer_solver::elmer_expr::curve::interpolate_curve(&self.tv, &self.fv, b, self.cubic.as_deref())
    }

    /// Its `dFdx`: `DerivateCurve`.
    pub fn dh(&self, b: f64) -> f64 {
        elmer_solver::elmer_expr::curve::derivate_curve(&self.tv, &self.fv, b, self.cubic.as_deref())
    }

    /// `IntegrateCurve(TValues, FValues, CubicCoeff, 0, b)`; `None` where
    /// Fortran's `Found` is false.
    pub fn energy(&self, b: f64) -> Option<f64> {
        elmer_solver::elmer_expr::curve::integrate_curve(&self.tv, &self.fv, self.cubic.as_deref(), Some(0.0), Some(b), None)
    }
}

/// The [`HbCurve`] of a material, `None` without `H-B Curve`: the
/// historical real array of two columns (`ListRealArrayToDepReal` in
/// WhitneyAVSolver_Init, with `Cubic spline for H-B curve`), or a scalar
/// table of any variable (`Variable dummy; Real ... End`), which
/// `ListGetFun` interpolates whatever it names (`ListAddDepReal`: cubic
/// with `Real Cubic`).
pub fn hb_curve(material: &ParamMap) -> Result<Option<HbCurve>, MagnetoError> {
    match material.get("h-b curve") {
        None => return Ok(None),
        Some(Value::Dependent(d)) => {
            let elmer_core::DependentKind::Table { x, y, cubic, monotone } = &d.kind else {
                return Err(MagnetoError::unsupported("an H-B Curve that is not a table"));
            };
            if d.rows * d.cols != 1 {
                return Err(MagnetoError::unsupported("an H-B Curve table of array values"));
            }
            if !elmer_solver::elmer_expr::curve::is_strictly_increasing(x) {
                return Err(MagnetoError::Input("ListAddDepReal: Values x in > h-b curve < not monotonically ordered!".into()));
            }
            let cubic = (x.len() > 3 && *cubic).then(|| elmer_solver::elmer_expr::curve::cubic_spline(x, y, *monotone));
            return Ok(Some(HbCurve { tv: x.clone(), fv: y.clone(), cubic }));
        }
        Some(_) => {}
    }
    let Some((n, m, data)) = const_array(material, "h-b curve")? else {
        return Ok(None);
    };
    if m != 2 {
        return Err(MagnetoError::unsupported(format!("an H-B Curve of {m} columns")));
    }
    let tv: Vec<f64> = (0..n).map(|i| data[i * m]).collect();
    let fv: Vec<f64> = (0..n).map(|i| data[i * m + 1]).collect();
    if !elmer_solver::elmer_expr::curve::is_strictly_increasing(&tv) {
        return Err(MagnetoError::Input("ListRealArrayToDepReal: Values x in > H-B Curve < not monotonically ordered!".into()));
    }
    let cubic = (n > 3 && material.logical("cubic spline for h-b curve") == Some(true))
        .then(|| elmer_solver::elmer_expr::curve::cubic_spline(&tv, &fv, false));
    Ok(Some(HbCurve { tv, fv, cubic }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn map(entries: &[(&str, Value)]) -> ParamMap {
        let mut m = ParamMap::new();
        for (k, v) in entries {
            m.insert(k, v.clone());
        }
        m
    }

    #[test]
    fn reluctivity_from_relative_permeability() {
        let m = map(&[("Relative Permeability", Value::real(1000.0))]);
        let nu = reluctivity(&m, &ParamMap::new()).unwrap();
        assert_eq!(nu, 1.0 / (PI * 4.0e-7 * 1000.0));
        let m = map(&[("Reluctivity", Value::real(2.0)), ("Relative Permeability", Value::real(3.0))]);
        assert_eq!(reluctivity(&m, &ParamMap::new()).unwrap(), 2.0);
        assert!(reluctivity(&ParamMap::new(), &ParamMap::new()).is_err());
    }

    #[test]
    fn complex_reluctivity_takes_arrays_and_the_imaginary_part() {
        let none = ParamMap::new();
        let arr = |rows, cols, data: &[f64]| Value::Real { rows, cols, data: data.to_vec() };
        // A real scalar is `reluctivity`'s.
        assert!(complex_reluctivity(&map(&[("Reluctivity", Value::real(2.0))]), &none).unwrap().is_none());
        let full = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0];
        let m = map(&[("Reluctivity", arr(3, 3, &full)), ("Reluctivity Im", arr(3, 3, &[0.5; 9]))]);
        let (re, im) = complex_reluctivity(&m, &none).unwrap().unwrap();
        assert_eq!(re, [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]]);
        assert_eq!(im, [[0.5; 3]; 3]);
        let m = map(&[("Reluctivity Im", Value::real(0.25))]);
        let (re, im) = complex_reluctivity(&m, &none).unwrap().unwrap();
        assert_eq!((re, im[0][0], im[0][1], im[2][2]), ([[0.0; 3]; 3], 0.25, 0.0, 0.25));
        let m = map(&[("Reluctivity", arr(3, 3, &full)), ("Reluctivity Im", Value::real(0.0))]);
        assert!(complex_reluctivity(&m, &none).is_err());
    }

    #[test]
    fn scalar_conductivity_fills_the_diagonal() {
        let m = map(&[("Electric Conductivity", Value::real(5.0))]);
        assert_eq!(conductivity(&m).unwrap(), [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]);
        assert_eq!(conductivity(&ParamMap::new()).unwrap(), [[0.0; 3]; 3]);
    }
}
