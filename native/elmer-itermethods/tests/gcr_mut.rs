//! GCR through a mutable preconditioner (`IterativeSolver::solve_mut`)
//! is GCR: the solutions and residual histories of `solve` are pinned to
//! their bits from before `solve` delegated to `solve_mut`, and `solve_mut`
//! with a stateful preconditioner gives the same bits.

mod common;

use common::*;
use elmer_core::{IterativeSolver, LinalgError, Preconditioner, PreconditionerMut, SerialComm};
use elmer_itermethods::*;
use num_complex::Complex64;

/// `z = r / diag(A)`.
struct Diag<T>(Vec<T>);

impl Preconditioner<f64> for Diag<f64> {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        for ((z, r), d) in z.iter_mut().zip(r).zip(&self.0) {
            *z = r / d;
        }
    }
}

impl Preconditioner<Complex64> for Diag<Complex64> {
    fn apply(&self, r: &[Complex64], z: &mut [Complex64]) {
        for ((z, r), d) in z.iter_mut().zip(r).zip(&self.0) {
            *z = r / d;
        }
    }
}

/// The same preconditioner with a call counter, through the mutable trait.
struct Counting<'a, P> {
    inner: &'a P,
    calls: usize,
}

impl PreconditionerMut<f64> for Counting<'_, Diag<f64>> {
    fn apply_mut(&mut self, r: &[f64], z: &mut [f64]) -> Result<(), LinalgError> {
        self.calls += 1;
        self.inner.apply(r, z);
        Ok(())
    }
}

impl PreconditionerMut<Complex64> for Counting<'_, Diag<Complex64>> {
    fn apply_mut(&mut self, r: &[Complex64], z: &mut [Complex64]) -> Result<(), LinalgError> {
        self.calls += 1;
        self.inner.apply(r, z);
        Ok(())
    }
}

/// A preconditioner that fails on its third step.
struct Failing(usize);

impl PreconditionerMut<f64> for Failing {
    fn apply_mut(&mut self, r: &[f64], z: &mut [f64]) -> Result<(), LinalgError> {
        self.0 += 1;
        if self.0 == 3 {
            return Err(LinalgError::Breakdown { method: "test", detail: "slave failed".into() });
        }
        z.copy_from_slice(r);
        Ok(())
    }
}

fn diag_of<T: elmer_core::Scalar>(a: &elmer_core::CsrMatrix<T>) -> Vec<T> {
    (0..a.nrows)
        .map(|i| {
            let k = (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i).unwrap();
            a.values[k]
        })
        .collect()
}

/// FNV-1a over the bits.
fn fnv(bits: impl IntoIterator<Item = u64>) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for b in bits {
        for byte in b.to_le_bytes() {
            h ^= u64::from(byte);
            h = h.wrapping_mul(0x100000001b3);
        }
    }
    h
}

fn real_case(c: &IterMethodsConfig, mutable: bool) -> (u64, u64, usize) {
    let a = nonsym(40);
    let b = rhs_real(40);
    let m = Diag(diag_of(&a));
    let mut x = vec![0.0; 40];
    let mut g = Gcr::<f64>::new(c);
    let st = if mutable {
        let mut cm = Counting { inner: &m, calls: 0 };
        let st = g.solve_mut(&a, &mut cm, &b, &mut x, &SerialComm).unwrap();
        assert_eq!(cm.calls, st.iterations);
        st
    } else {
        g.solve(&a, &m, &b, &mut x, &SerialComm).unwrap()
    };
    (fnv(x.iter().map(|v| v.to_bits())), fnv(g.history().iter().map(|v| v.to_bits())), st.iterations)
}

fn complex_case(c: &IterMethodsConfig, mutable: bool) -> (u64, u64, usize) {
    let a = helmholtz(30);
    let b = rhs_complex(30);
    let m = Diag(diag_of(&a));
    let mut x = vec![Complex64::new(0.0, 0.0); 30];
    let mut g = Gcr::<Complex64>::new(c);
    let st = if mutable {
        let mut cm = Counting { inner: &m, calls: 0 };
        g.solve_mut(&a, &mut cm, &b, &mut x, &SerialComm).unwrap()
    } else {
        g.solve(&a, &m, &b, &mut x, &SerialComm).unwrap()
    };
    (fnv(x.iter().flat_map(|v| [v.re.to_bits(), v.im.to_bits()])), fnv(g.history().iter().map(|v| v.to_bits())), st.iterations)
}

fn configs() -> [IterMethodsConfig; 3] {
    [
        IterMethodsConfig { gcr_restart: 7, ..cfg("gcr") },
        IterMethodsConfig { gcr_restart: 5, pseudo_complex: PseudoComplex::Interleaved, ..cfg("gcr") },
        cfg("gcr"),
    ]
}

/// The bits of `solve` before the delegation (recorded on 6a485c90's
/// GCR): real restarted, real pseudo-complex restarted, complex. The
/// complex bits are those of the norm that sums squared components
/// (`dznrm2`); with it the complex GCR iterates of
/// VectorHelmholtzWaveguide4 equal Elmer's bit for bit.
const PINNED: [(u64, u64, usize); 3] = [
    (231038102510895447, 3750125910307843450, 65),
    (17020353898345675505, 2034475942483506328, 110),
    (8598610678794896640, 18046716324351999135, 30),
];

#[test]
fn gcr_bits_are_unchanged_by_the_mutable_preconditioner() {
    let [c0, c1, c2] = configs();
    let got = [real_case(&c0, false), real_case(&c1, false), complex_case(&c2, false)];
    assert_eq!(got, PINNED);
    let got_mut = [real_case(&c0, true), real_case(&c1, true), complex_case(&c2, true)];
    assert_eq!(got_mut, PINNED);
}

#[test]
fn a_failing_step_ends_the_solve() {
    let a = nonsym(40);
    let b = rhs_real(40);
    let mut x = vec![0.0; 40];
    let mut m = Failing(0);
    let r = Gcr::<f64>::new(&cfg("gcr")).solve_mut(&a, &mut m, &b, &mut x, &SerialComm);
    assert!(matches!(r, Err(LinalgError::Breakdown { .. })));
    assert_eq!(m.0, 3);
    // The other methods refuse a stateful preconditioner.
    let mut q = Failing(0);
    assert!(BiCgStabL::<f64>::new(&cfg("bicgstabl")).solve_mut(&a, &mut q, &b, &mut x, &SerialComm).is_err());
    assert_eq!(q.0, 0);
}

/// `MaskedDotProd` / `MaskedNorm`: a masked entry's residual does not count.
/// On a diagonal matrix the other entries then take the steps of the system
/// without it, bit for bit.
#[test]
fn a_masked_entry_is_left_out_of_products_and_norms() {
    let diag = |d: &[f64]| {
        let n = d.len();
        elmer_core::CsrMatrix {
            nrows: n,
            ncols: n,
            row_ptr: (0..=n).collect(),
            col_idx: (0..n as u32).collect(),
            values: d.to_vec(),
            diag: Some((0..n).collect()),
        }
    };
    let cfg = IterMethodsConfig { tolerance: 1e-12, max_iterations: 3, ..IterMethodsConfig::default() };
    let run = |d: &[f64], b: &[f64], mask: Option<Vec<bool>>| {
        let mut s = Gcr::<f64>::new(&cfg);
        if let Some(m) = mask {
            s = s.with_mask(m);
        }
        let mut x = vec![0.0; b.len()];
        elmer_core::IterativeSolver::solve(&mut s, &diag(d), &elmer_core::IdentityPrecond, b, &mut x, &elmer_core::SerialComm).unwrap();
        x
    };
    let masked = run(&[2.0, 50.0, 5.0, 3.0], &[1.0, 1e3, 0.3, -0.7], Some(vec![false, true, false, false]));
    let small = run(&[2.0, 5.0, 3.0], &[1.0, 0.3, -0.7], None);
    assert_eq!([masked[0], masked[2], masked[3]], small[..]);
}
