//! Vector kernels shared by the methods. Inner products reduce through the
//! [`Communicator`], so a distributed run only has to supply `sum_f64`.

use crate::scalar::IterScalar;
use elmer_core::{Communicator, LinalgError, LinearOperator, Preconditioner, Scalar};

/// `x^H y` (`ddot` for real, `zdotc` for complex).
pub(crate) fn dot<T: IterScalar>(comm: &dyn Communicator, x: &[T], y: &[T]) -> T {
    let mut s = T::zero();
    for (a, b) in x.iter().zip(y) {
        s = s + a.conj() * *b;
    }
    let mut buf = [s.re(), s.im()];
    comm.sum_f64(&mut buf);
    T::from_parts(buf[0], buf[1])
}

/// Euclidean norm (`dnrm2` / `dznrm2`): the square root of the sum of the
/// squared components, each complex entry's real part then its imaginary
/// one, as both the reference BLAS' mid-range accumulator and, in parallel,
/// `SParNorm` / `SParCNorm` add them.
pub(crate) fn nrm2<T: IterScalar>(comm: &dyn Communicator, x: &[T]) -> f64 {
    let mut s = 0.0;
    for v in x {
        s = s + v.re() * v.re() + v.im() * v.im();
    }
    let mut buf = [s];
    comm.sum_f64(&mut buf);
    buf[0].sqrt()
}

/// `y += a x`.
pub(crate) fn axpy<T: Scalar>(a: T, x: &[T], y: &mut [T]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi = *yi + a * *xi;
    }
}

/// `y -= a x`.
pub(crate) fn axmy<T: Scalar>(a: T, x: &[T], y: &mut [T]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi = *yi - a * *xi;
    }
}

/// `r = b - A x`, using `r` as the matvec output.
pub(crate) fn residual<T: Scalar>(a: &dyn LinearOperator<T>, x: &[T], b: &[T], r: &mut [T]) {
    a.apply(x, r);
    for (ri, bi) in r.iter_mut().zip(b) {
        *ri = *bi - *ri;
    }
}

pub(crate) fn check_dims<T: Scalar>(
    method: &str,
    a: &dyn LinearOperator<T>,
    b: &[T],
    x: &[T],
) -> Result<(), LinalgError> {
    let n = b.len();
    if x.len() != n || a.nrows() != n || a.ncols() != n {
        return Err(LinalgError::Dim(format!(
            "{method}: operator is {}x{}, b has {}, x has {}",
            a.nrows(),
            a.ncols(),
            n,
            x.len()
        )));
    }
    Ok(())
}

/// `z = M^-1 r` (the right preconditioner `C_rpcond`).
pub(crate) fn pcond<T: Scalar>(m: &dyn Preconditioner<T>, r: &[T], z: &mut [T]) {
    m.apply(r, z);
}

/// Elmer's divergence test: over the limit or NaN.
pub(crate) fn diverged(res: f64, max_tol: f64) -> bool {
    res > max_tol || res.is_nan()
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64 as C;

    /// The complex norm adds the squared components; a sum of squared
    /// moduli rounds differently for some lengths.
    #[test]
    fn the_complex_norm_sums_the_components() {
        let comm = elmer_core::SerialComm;
        let mut moduli_differ = false;
        for n in 1..100 {
            let z: Vec<C> = (1..=n).map(|k| C::new((k as f64).sin(), (k as f64).cos() * 0.3)).collect();
            let v: Vec<f64> = z.iter().flat_map(|c| [c.re, c.im]).collect();
            assert_eq!(nrm2(&comm, &z).to_bits(), nrm2(&comm, &v).to_bits());
            let moduli = z.iter().fold(0.0, |s, c| s + c.norm() * c.norm()).sqrt();
            moduli_differ |= nrm2(&comm, &z) != moduli;
        }
        assert!(moduli_differ);
    }
}
