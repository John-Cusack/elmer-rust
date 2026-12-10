//! [`feti_solve`] on in-process ranks against a dense solve of the whole
//! system: a network of unit conductances cut into three subdomains. Rank 0
//! has the base chain 0-1-2-3-4, rank 1 the two teeth 1-5-6 and 3-7-8
//! (joined only through the base, so two floating pieces), rank 2 the loop
//! 2-9-10-1. Node 1 is on all three ranks.

use elmer_core::{CsrMatrix, DirectSolver, LinalgError, ParamMap, SolveStatus, Value};
use elmer_dist::{feti_solve, scale_diagonal, DofLayout, FetiOptions, FetiSystem, ThreadComm};

const NODES: usize = 11;
const EDGES: [&[(usize, usize)]; 3] =
    [&[(0, 1), (1, 2), (2, 3), (3, 4)], &[(1, 5), (5, 6), (3, 7), (7, 8)], &[(2, 9), (9, 10), (10, 1)]];

/// Gaussian elimination with partial pivoting.
#[derive(Default)]
struct Dense(Vec<Vec<f64>>);

impl DirectSolver<f64> for Dense {
    fn factor(&mut self, a: &CsrMatrix<f64>) -> Result<(), LinalgError> {
        self.0 = vec![vec![0.0; a.nrows]; a.nrows];
        for (i, row) in self.0.iter_mut().enumerate() {
            for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                row[a.col_idx[k] as usize] += a.values[k];
            }
        }
        Ok(())
    }

    fn solve_in_place(&self, b: &mut [f64]) -> Result<(), LinalgError> {
        let (mut m, n) = (self.0.clone(), b.len());
        for c in 0..n {
            let p = (c..n).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs())).unwrap();
            if m[p][c].abs() < 1e-13 {
                return Err(LinalgError::Singular(c));
            }
            m.swap(c, p);
            b.swap(c, p);
            let pivot = m[c].clone();
            for i in c + 1..n {
                let f = m[i][c] / pivot[c];
                for (v, p) in m[i].iter_mut().zip(&pivot) {
                    *v -= f * p;
                }
                b[i] -= f * b[c];
            }
        }
        for c in (0..n).rev() {
            let s: f64 = (c + 1..n).map(|j| m[c][j] * b[j]).sum();
            b[c] = (b[c] - s) / m[c][c];
        }
        Ok(())
    }
}

fn csr(m: &[Vec<f64>]) -> CsrMatrix<f64> {
    let mut a = CsrMatrix { nrows: m.len(), ncols: m.len(), row_ptr: vec![0], col_idx: vec![], values: vec![], diag: None };
    for (i, row) in m.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            if v != 0.0 || i == j {
                a.col_idx.push(j as u32);
                a.values.push(v);
            }
        }
        a.row_ptr.push(a.values.len());
    }
    a
}

/// The matrix of `edges` over `nodes` and its load, half an edge's unit
/// source to each end.
fn assemble(nodes: &[usize], edges: &[(usize, usize)]) -> (Vec<Vec<f64>>, Vec<f64>) {
    let n = nodes.len();
    let (mut m, mut b) = (vec![vec![0.0; n]; n], vec![0.0; n]);
    let at = |g: usize| nodes.iter().position(|&x| x == g).unwrap();
    for &(p, q) in edges {
        let (p, q) = (at(p), at(q));
        for (i, j) in [(p, q), (q, p)] {
            m[i][i] += 1.0;
            m[i][j] -= 1.0;
            b[i] += 0.5;
        }
    }
    (m, b)
}

/// Dirichlet values by elimination, the rows identities.
fn eliminate(m: &mut [Vec<f64>], b: &mut [f64], fixed: &[(usize, f64)]) {
    for &(k, v) in fixed {
        for (i, row) in m.iter_mut().enumerate() {
            b[i] -= row[k] * v;
            row[k] = 0.0;
        }
        m[k].fill(0.0);
        m[k][k] = 1.0;
    }
    for &(k, v) in fixed {
        b[k] = v;
    }
}

fn options(total: bool, coefficients: bool, precondition: bool) -> FetiOptions {
    FetiOptions {
        total,
        fixing_by_coefficients: coefficients,
        precondition,
        kernel_tol: 1e-9,
        fixing_tol: 1e-6,
        tol: 1e-12,
        max_iter: 100,
        output: 0,
        abort_not_converged: true,
    }
}

fn check(o: &FetiOptions, fixed: &[(usize, f64)], scaled: bool) {
    let all: Vec<usize> = (0..NODES).collect();
    let (mut m, mut want) = assemble(&all, &EDGES.concat());
    eliminate(&mut m, &mut want, fixed);
    let mut d = Dense::default();
    d.factor(&csr(&m)).unwrap();
    d.solve_in_place(&mut want).unwrap();

    let holders = |g: usize| (0..3).filter(|&r| EDGES[r].iter().any(|&(p, q)| p == g || q == g)).collect::<Vec<_>>();
    let got = ThreadComm::run(3, |c| {
        let me = elmer_core::Communicator::rank(c);
        let nodes: Vec<usize> = (0..NODES).filter(|&g| holders(g).contains(&me)).collect();
        let (mut m, mut b) = assemble(&nodes, EDGES[me]);
        let mine: Vec<(usize, f64)> =
            fixed.iter().filter_map(|&(g, v)| nodes.iter().position(|&x| x == g).map(|i| (i, v))).collect();
        let mut constrained = vec![false; nodes.len()];
        let mut conditions = Vec::new();
        if o.total {
            conditions = mine.iter().map(|&(i, v)| (i as u32, v)).collect();
        } else {
            eliminate(&mut m, &mut b, &mine);
            mine.iter().for_each(|&(i, _)| constrained[i] = true);
        }
        let layout = DofLayout::new(c, nodes.iter().map(|&g| g as u64).collect(), nodes.iter().map(|&g| holders(g)[0]).collect()).unwrap();
        let mut a = csr(&m);
        let mut x = vec![0.0; nodes.len()];
        let scaling = scaled.then(|| scale_diagonal(c, &layout, &mut a, &mut b, &mut x));
        let diag = scaling.as_ref().map(|(d, _)| &d[..]);
        let sys = FetiSystem { a: &a, b: &b, diag, constrained: &constrained, conditions: &conditions };
        let s = feti_solve(c, &layout, &sys, o, &mut Dense::default(), &mut x).unwrap();
        assert_eq!(s.status, SolveStatus::Converged);
        if let Some((d, r)) = &scaling {
            x.iter_mut().zip(d).for_each(|(x, d)| *x *= d * r);
        }
        nodes.into_iter().zip(x).collect::<Vec<_>>()
    });
    for (r, x) in got.iter().enumerate() {
        for &(g, v) in x {
            assert!((v - want[g]).abs() < 1e-9, "rank {r} node {g}: {v} for {} ({o:?}, {fixed:?}, scaled {scaled})", want[g]);
        }
    }
}

/// Both schemes, both ways of removing the kernel, with and without the
/// preconditioner, one condition inside a subdomain and one on an interface.
#[test]
fn matches_the_global_solve() {
    for total in [false, true] {
        for coefficients in [false, true] {
            for precondition in [false, true] {
                let o = options(total, coefficients, precondition);
                check(&o, &[(0, 0.5)], false);
                check(&o, &[(0, 0.5), (3, -1.0)], false);
                check(&o, &[(0, 0.0)], true);
                check(&o, &[(0, 0.0), (3, 0.0)], true);
            }
        }
    }
}

/// A subdomain in two pieces has two kernel vectors; the identity row of an
/// eliminated dof belongs to no piece.
#[test]
fn pieces_of_a_subdomain() {
    let (mut m, mut b) = assemble(&[1, 3, 5, 6, 7, 8], EDGES[1]);
    let (n, comp) = elmer_dist::feti::connected_components(&csr(&m));
    assert_eq!((n, comp), (2, vec![1, 2, 1, 1, 2, 2]));
    eliminate(&mut m, &mut b, &[(0, 0.0)]);
    let (n, comp) = elmer_dist::feti::connected_components(&csr(&m));
    assert_eq!((n, comp), (2, vec![0, 1, 2, 2, 1, 1]));
}

/// What is not ported is refused by name.
#[test]
fn refuses_the_unported_parts() {
    let mut p = ParamMap::new();
    for (k, v) in [("Linear System Iterative Method", "CPG"), ("Linear System Direct Method", "umfpack")] {
        p.insert(k, Value::Str(v.into()));
    }
    p.insert("Feti CPG Projection Iterative", Value::Logical(true));
    p.insert("Linear System Convergence Tolerance", Value::real(1e-8));
    p.insert("Linear System Max Iterations", Value::Integer(vec![10]));
    assert!(FetiOptions::from_params(&p).is_ok());
    for (k, v) in [
        ("Linear System Iterative Method", Value::Str("gcr".into())),
        ("Linear System Direct Method", Value::Str("mumpslocal".into())),
        ("Feti CPG Projection Iterative", Value::Logical(false)),
        ("Feti Use As Preconditioner", Value::Logical(true)),
        ("Linear System Refactorize", Value::Logical(false)),
    ] {
        let mut q = p.clone();
        q.insert(k, v);
        assert!(matches!(FetiOptions::from_params(&q), Err(LinalgError::Unsupported(_))), "{k}");
    }
}
