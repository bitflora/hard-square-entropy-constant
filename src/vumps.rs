//! VUMPS (variational uniform MPS; Zauner-Stauber et al., PRB 97, 045145 (2018);
//! Fishman et al., PRB 98, 235148 (2018)) for the leading eigenvector of the
//! hard-square ROW transfer matrix, as an independent cross-check of the
//! corner-transfer-matrix (CTMRG) value of kappa.
//!
//! IRF form. The row is cut through a site; the bond at the cut carries the
//! spin there plus an index: sector 0 (chi0 states) first, then sector 1
//! (chi1). One MPS step from the cut at site i-1 to the cut at site i is a
//! chi x chi matrix A whose (1,1) block vanishes (no two adjacent occupied
//! sites). The symmetric row transfer matrix T = D V D (D: horizontal
//! exclusion, V: vertical exclusion) is reflection symmetric, so we take
//! A_R = A_L^T, AC symmetric and right environment = left environment L:
//!
//!   left orthonormality  [A_L^T A_L]_bb = I       (each column sector b)
//!   T channel            L  -> mask(A_L^T L A_L)    (mask: zero the 11 block,
//!                                                   = vertical exclusion)
//!   H_AC                 X  -> mask(L X L)          (X symmetric, 11 = 0)
//!   H_C                  Y  -> bdiag(L Y L)         (Y = diag(C0, C1))
//!   kappa(chi)           = lambda_AC / lambda_C
//!
//! The CTMRG code builds its F matrices from the corner fixed point. Here A_L
//! is the fixed point of the variational MPS equations for T, so the estimate
//! at finite chi is different (and it is not eq. 24 of Chan-Rechnitzer).

use crate::float::Float;
use crate::linalg::{gemm_mat, sym_eigen, Mat, SyncPtr};
use rayon::prelude::*;
use std::time::Instant;

pub struct Vumps<T> {
    pub c0: usize,
    pub c1: usize,
    /// left-orthonormal step matrix (chi x chi, 11 block zero)
    pub al: Mat<T>,
    /// Schmidt values, diagonal of C: sector 0 then sector 1, each decreasing
    pub c: Vec<T>,
    /// centre-site matrix, symmetric, 11 block zero, ||AC|| = 1
    pub ac: Mat<T>,
    /// environment at a cut (symmetric, 11 block zero)
    pub l: Mat<T>,
    /// matvec counters [T channel, H_AC, H_C]
    pub mv: [usize; 3],
}

// ------------------------------------------------------------ small helpers

/// a * b (gemm on row-major operands; GPU when enabled and large)
pub fn mm<T: Float>(a: &Mat<T>, b: &Mat<T>) -> Mat<T> {
    assert_eq!(a.cols, b.rows);
    let (m, k, n) = (a.rows, a.cols, b.cols);
    let mut c = Mat::zeros(m, n);
    if m == 0 || n == 0 {
        return c;
    }
    if k == 0 {
        return c;
    }
    let out = SyncPtr(c.d.as_mut_ptr());
    gemm_mat(m, n, k, &a.d, k, &b.d, n, true, false, |i, j, v| unsafe {
        *out.get().add(i * n + j) = v;
    });
    c
}

/// a * b^T
pub fn mm_nt<T: Float>(a: &Mat<T>, b: &Mat<T>) -> Mat<T> {
    assert_eq!(a.cols, b.cols);
    let (m, k, n) = (a.rows, a.cols, b.rows);
    let mut c = Mat::zeros(m, n);
    if m == 0 || n == 0 || k == 0 {
        return c;
    }
    let out = SyncPtr(c.d.as_mut_ptr());
    gemm_mat(m, n, k, &a.d, k, &b.d, k, false, false, |i, j, v| unsafe {
        *out.get().add(i * n + j) = v;
    });
    c
}

/// a^T * b
pub fn tmm<T: Float>(a: &Mat<T>, b: &Mat<T>) -> Mat<T> {
    mm(&a.transpose(), b)
}

/// Symmetric product s^T x s for symmetric x: lower triangle by GEMM, mirrored.
fn congruence<T: Float>(s: &Mat<T>, x: &Mat<T>) -> Mat<T> {
    // y = x s ; out = s^T y = (y^T s)  -> rows of s^T are columns of s
    let y = mm(x, s);
    let st = s.transpose();
    let yt = y.transpose();
    let n = s.cols;
    let k = s.rows;
    let mut c: Mat<T> = Mat::zeros(n, n);
    let out = SyncPtr(c.d.as_mut_ptr());
    gemm_mat(n, n, k, &st.d, k, &yt.d, k, false, true, |i, j, v| unsafe {
        *out.get().add(i * n + j) = v;
        *out.get().add(j * n + i) = v;
    });
    c
}

fn sym_inplace<T: Float>(x: &mut Mat<T>) {
    let n = x.rows;
    let half = T::from_f64(0.5);
    for i in 0..n {
        for j in 0..i {
            let v = (x.d[i * n + j] + x.d[j * n + i]) * half;
            x.d[i * n + j] = v;
            x.d[j * n + i] = v;
        }
    }
}

fn mask<T: Float>(x: &mut Mat<T>, c0: usize) {
    let n = x.cols;
    for i in c0..x.rows {
        for j in c0..n {
            x.d[i * n + j] = T::zero();
        }
    }
}

fn bdiag<T: Float>(x: &mut Mat<T>, c0: usize) {
    let n = x.cols;
    for i in 0..x.rows {
        for j in 0..n {
            if (i < c0) != (j < c0) {
                x.d[i * n + j] = T::zero();
            }
        }
    }
}

fn norm<T: Float>(x: &Mat<T>) -> T {
    x.frob_dot(x).sqrt()
}

fn axpy<T: Float>(y: &mut Mat<T>, a: T, x: &Mat<T>) {
    y.d.par_iter_mut().zip(x.d.par_iter()).for_each(|(p, q)| *p += a * *q);
}

fn block<T: Float>(x: &Mat<T>, r0: usize, r1: usize, c0: usize, c1: usize) -> Mat<T> {
    x.sub_block(r0, r1, c0, c1)
}

fn put_block<T: Float>(x: &mut Mat<T>, r0: usize, c0: usize, b: &Mat<T>) {
    let n = x.cols;
    for i in 0..b.rows {
        x.d[(r0 + i) * n + c0..(r0 + i) * n + c0 + b.cols].copy_from_slice(b.row(i));
    }
}

// ------------------------------------------------------------ Krylov solver

/// Dominant (largest real) eigenpair of a linear operator on matrices by
/// restarted Arnoldi (full re-orthogonalisation; symmetric operators give a
/// tridiagonal H). The small Hessenberg problem is solved by inverse
/// iteration in full precision, seeded by an f64 power iteration.
/// Returns (theta, unit eigvec, log10 relative residual, matvecs).
pub fn krylov_dom<T: Float, F: Fn(&Mat<T>) -> Mat<T>>(
    op: F,
    x0: &Mat<T>,
    kdim: usize,
    log10_tol: f64,
    max_mv: usize,
) -> (T, Mat<T>, f64, usize) {
    let mut x = x0.clone();
    let nx = norm(&x);
    x = x.scale(T::one() / nx);
    let mut mv = 0;
    loop {
        let mut v: Vec<Mat<T>> = vec![x.clone()];
        let mut h = vec![vec![T::zero(); kdim]; kdim + 1];
        let mut m = 0;
        let mut hlast = T::zero();
        for j in 0..kdim {
            let mut w = op(&v[j]);
            mv += 1;
            for _pass in 0..2 {
                for i in 0..=j {
                    let c = v[i].frob_dot(&w);
                    h[i][j] += c;
                    axpy(&mut w, -c, &v[i]);
                }
            }
            let nw = norm(&w);
            h[j + 1][j] = nw;
            m = j + 1;
            hlast = nw;
            if nw.to_f64() <= 1e-300 || j + 1 == kdim {
                break;
            }
            v.push(w.scale(T::one() / nw));
        }
        let (theta, y) = small_dom(&h, m);
        // Ritz vector
        let mut xn = Mat::zeros(x.rows, x.cols);
        for i in 0..m {
            axpy(&mut xn, y[i], &v[i]);
        }
        let nn = norm(&xn);
        xn = xn.scale(T::one() / nn);
        let res = (hlast * y[m - 1]).abs() / (theta.abs() * nn);
        let lr = res.log10_abs();
        if std::env::var_os("HSQ_KDEBUG").is_some() {
            let hd: Vec<String> = (0..m).map(|i| format!("{:.3e}", h[i][i].to_f64())).collect();
            eprintln!("#       krylov m={m} theta={:.6e} lr={lr:.2} hlast={:.2} diag {:?}", theta.to_f64(), hlast.log10_abs(), hd);
        }
        x = xn;
        if lr < log10_tol || mv >= max_mv || m < kdim {
            // make the sign canonical: positive trace-like overlap with x0
            if x.frob_dot(x0).to_f64() < 0.0 {
                x = x.scale(-T::one());
            }
            return (theta, x, lr, mv);
        }
    }
}

/// Largest-real-part eigenpair of the m x m upper Hessenberg h[0..m][0..m].
fn small_dom<T: Float>(h: &[Vec<T>], m: usize) -> (T, Vec<T>) {
    // f64 estimate: power iteration on H + s I
    let hf: Vec<Vec<f64>> = (0..m).map(|i| (0..m).map(|j| h[i][j].to_f64()).collect()).collect();
    let s: f64 = hf.iter().flatten().map(|x| x.abs()).sum::<f64>() + 1e-300;
    let mut y = vec![1.0f64; m];
    let mut th = 0.0;
    for _ in 0..3000 {
        let mut z = vec![0.0; m];
        for i in 0..m {
            for j in 0..m {
                z[i] += hf[i][j] * y[j];
            }
            z[i] += s * y[i];
        }
        let nz = z.iter().map(|x| x * x).sum::<f64>().sqrt();
        let num: f64 = (0..m).map(|i| y[i] * z[i]).sum();
        let den: f64 = y.iter().map(|x| x * x).sum();
        th = num / den - s;
        for i in 0..m {
            y[i] = z[i] / nz;
        }
    }
    // inverse iteration in full precision
    let sigma = T::from_f64(th + th.abs() * 1e-13 + 1e-300);
    let mut yv: Vec<T> = y.iter().map(|x| T::from_f64(*x)).collect();
    for _ in 0..40 {
        let mut a: Vec<Vec<T>> = (0..m)
            .map(|i| (0..m).map(|j| if i == j { h[i][j] - sigma } else { h[i][j] }).collect())
            .collect();
        let mut b = yv.clone();
        // Gaussian elimination, partial pivoting
        for col in 0..m {
            let mut p = col;
            for r in col + 1..m {
                if a[r][col].abs() > a[p][col].abs() {
                    p = r;
                }
            }
            a.swap(col, p);
            b.swap(col, p);
            let piv = a[col][col];
            let piv = if piv == T::zero() { T::eps() * T::from_f64(s) } else { piv };
            for r in col + 1..m {
                let f = a[r][col] / piv;
                if f != T::zero() {
                    for c in col..m {
                        let t = a[col][c];
                        a[r][c] -= f * t;
                    }
                    let t = b[col];
                    b[r] -= f * t;
                }
            }
            a[col][col] = piv;
        }
        for col in (0..m).rev() {
            let mut sum = b[col];
            for c in col + 1..m {
                sum -= a[col][c] * b[c];
            }
            b[col] = sum / a[col][col];
        }
        let nb = b.iter().fold(T::zero(), |acc, x| acc + *x * *x).sqrt();
        let nb = if b.iter().map(|x| x.to_f64()).sum::<f64>() < 0.0 { -nb } else { nb };
        let mut diff = T::zero();
        for i in 0..m {
            let nv = b[i] / nb;
            diff += (nv - yv[i]).abs();
            yv[i] = nv;
        }
        if diff.log10_abs() < -(T::eps().log10_abs().abs()) + 2.0 {
            break;
        }
    }
    // Rayleigh quotient y^T H y / y^T y (exact for an exact eigenvector)
    let mut num = T::zero();
    let mut den = T::zero();
    for i in 0..m {
        let mut hy = T::zero();
        for j in 0..m {
            hy += h[i][j] * yv[j];
        }
        num += yv[i] * hy;
        den += yv[i] * yv[i];
    }
    (num / den, yv)
}

// ------------------------------------------------------------ polar factor

/// Polar factor M (M^T M)^{-1/2} of a tall matrix with near-orthonormal
/// columns (eigenvalues of M^T M floored at 1e3 eps of the largest).
fn polar<T: Float>(mt: &Mat<T>) -> Mat<T> {
    if mt.cols == 0 {
        return mt.clone();
    }
    let g = tmm(mt, mt);
    let (s, v) = sym_eigen(&g);
    let smax = s[0];
    let fl = smax * T::eps() * T::from_f64(1e3);
    let inv: Vec<T> = s.iter().map(|x| T::one() / (if *x > fl { *x } else { fl }).sqrt()).collect();
    let q = mm_nt(&v.scale_cols(&inv), &v);
    mm(mt, &q)
}

fn identity<T: Float>(n: usize) -> Mat<T> {
    let mut m = Mat::zeros(n, n);
    for i in 0..n {
        m.d[i * n + i] = T::one();
    }
    m
}

// ------------------------------------------------------------ VUMPS

pub struct StepOut<T> {
    pub kappa: T,
    /// T-channel eigenvalue (equals kappa at the fixed point)
    #[allow(dead_code)]
    pub lam_l: T,
    pub eps: T,
    pub res: [f64; 3],
}

impl<T: Float> Vumps<T> {
    pub fn chi(&self) -> usize {
        self.c0 + self.c1
    }

    /// chi = 3 (2, 1) start: a symmetric positive AC and C = I.
    pub fn initial() -> Self {
        let (c0, c1) = (2usize, 1usize);
        let chi = c0 + c1;
        let mut ac = Mat::zeros(chi, chi);
        let vals = [[1.0, 0.3, 0.5], [0.3, 0.6, 0.2], [0.5, 0.2, 0.0]];
        for i in 0..chi {
            for j in 0..chi {
                ac.d[i * chi + j] = T::from_f64(vals[i][j]);
            }
        }
        let n = norm(&ac);
        ac = ac.scale(T::one() / n);
        let c = vec![T::one(), T::from_f64(0.5), T::from_f64(0.3)];
        let mut l = identity(chi);
        mask(&mut l, c0);
        let mut v = Vumps { c0, c1, al: Mat::zeros(chi, chi), c, ac, l, mv: [0; 3] };
        v.update_al();
        v
    }

    fn cmat(&self) -> Mat<T> {
        let chi = self.chi();
        let mut m = Mat::zeros(chi, chi);
        for i in 0..chi {
            m.d[i * chi + i] = self.c[i];
        }
        m
    }

    /// A_L from AC and C (C diagonal, positive): A_L = U_AC U_C^T = polar(AC),
    /// per column sector. Returns ||AC - A_L C||.
    pub fn update_al(&mut self) -> T {
        let (c0, chi) = (self.c0, self.chi());
        let m = self.ac.clone();
        let mut al = Mat::zeros(chi, chi);
        let p0 = polar(&block(&m, 0, chi, 0, c0));
        put_block(&mut al, 0, 0, &p0);
        let p1 = polar(&block(&m, 0, c0, c0, chi));
        put_block(&mut al, 0, c0, &p1);
        self.al = al;
        let mut r = self.ac.clone();
        axpy(&mut r, -T::one(), &self.al.scale_cols(&self.c));
        norm(&r)
    }

    /// Diagonalise C blockwise (C symmetric), rotating AC and L to match.
    fn gauge_c(&mut self, cm: &Mat<T>) {
        let (c0, chi) = (self.c0, self.chi());
        let mut w = Mat::zeros(chi, chi);
        let mut cv = vec![T::zero(); chi];
        for (s0, s1) in [(0, c0), (c0, chi)] {
            if s1 == s0 {
                continue;
            }
            let (e, v) = sym_eigen(&block(cm, s0, s1, s0, s1));
            for i in 0..s1 - s0 {
                cv[s0 + i] = e[i];
            }
            put_block(&mut w, s0, s0, &v);
        }
        self.c = cv;
        self.ac = congruence(&w, &self.ac);
        self.l = congruence(&w, &self.l);
    }

    /// One VUMPS iteration with inner relative tolerance 10^log10_tol.
    pub fn step(&mut self, log10_tol: f64, kdim: usize) -> StepOut<T> {
        let c0 = self.c0;
        let max_mv = 400;
        let tslack: f64 = std::env::var("HSQ_TSLACK").ok().and_then(|x| x.parse().ok()).unwrap_or(12.0);
        // left environment: dominant eigenvector of the T channel
        let al = self.al.clone();
        let (lam_l, l, r0, k0) = krylov_dom(
            |x| {
                let mut y = congruence(&al, x);
                mask(&mut y, c0);
                y
            },
            &self.l,
            kdim,
            (log10_tol + tslack).min(-8.0),
            max_mv,
        );
        self.l = l;
        let lref = &self.l;
        let (lam_ac, ac, r1, k1) = krylov_dom(
            |x| {
                let mut y = congruence(lref, x);
                mask(&mut y, c0);
                y
            },
            &self.ac,
            kdim,
            log10_tol,
            max_mv,
        );
        let cm0 = self.cmat();
        let (lam_c, cm, r2, k2) = krylov_dom(
            |y| {
                let mut z = congruence(lref, y);
                bdiag(&mut z, c0);
                z
            },
            &cm0,
            kdim,
            log10_tol,
            max_mv,
        );
        self.mv[0] += k0;
        self.mv[1] += k1;
        self.mv[2] += k2;
        self.ac = ac;
        let mut cm = cm;
        sym_inplace(&mut cm);
        let tr: f64 = (0..cm.rows).map(|i| cm.d[i * cm.cols + i].to_f64()).sum();
        if tr < 0.0 {
            cm = cm.scale(-T::one());
        }
        self.gauge_c(&cm);
        let nc = self.c.iter().fold(T::zero(), |a, x| a + *x * *x).sqrt();
        self.c.iter_mut().for_each(|x| *x = *x / nc);
        // AC must match C's sign: choose the sign that minimises ||AC - A_L C||
        let eps = self.update_al();
        let eps = if eps.to_f64() > 1.0 {
            self.ac = self.ac.scale(-T::one());
            self.update_al()
        } else {
            eps
        };
        if std::env::var_os("HSQ_VERBOSE").is_some() {
            eprintln!("#     mv T {k0} AC {k1} C {k2}; lamL/kappa-1 = {:.2}", (lam_l / (lam_ac / lam_c) - T::one()).log10_abs());
        }
        StepOut { kappa: lam_ac / lam_c, lam_l, eps, res: [r0, r1, r2] }
    }

    /// log10 of the smallest Schmidt value relative to the largest.
    pub fn log10_cmin(&self) -> f64 {
        let cmax = self.c.iter().map(|x| x.to_f64().abs()).fold(0.0, f64::max);
        let lmin = self.c.iter().map(|x| x.log10_abs()).fold(f64::INFINITY, f64::min);
        lmin - cmax.log10()
    }

    /// Grow the bond by up to `nnew` states: the dominant directions of the
    /// two-site residual H2(A_L C A_R) projected on the complement of A_L,
    /// sectors competing by |eigenvalue|. The state itself is unchanged (new
    /// states enter with zero weight) and filled in by the next iterations.
    pub fn expand(&mut self, nnew: usize) -> (usize, usize) {
        let (c0, c1, chi) = (self.c0, self.c1, self.chi());
        let a0 = block(&self.al, 0, chi, 0, c0); // chi x c0
        let a1 = block(&self.al, 0, c0, c0, chi); // c0 x c1
        let l = &self.l;
        let z0 = mm_nt(&a0.scale_cols(&self.c[..c0]), &a0);
        let z1 = mm_nt(&a1.scale_cols(&self.c[c0..]), &a1);
        let lz0l = congruence(l, &z0);
        let lc = block(l, 0, chi, 0, c0); // chi x c0 (= L[:, :c0])
        let mut g0 = congruence(&lc.transpose(), &z1);
        axpy(&mut g0, T::one(), &lz0l);
        let g1 = block(&lz0l, 0, c0, 0, c0);
        let proj = |a: &Mat<T>, g: &Mat<T>| -> Mat<T> {
            let n = a.rows;
            let mut p = identity(n);
            axpy(&mut p, -T::one(), &mm_nt(a, a));
            congruence(&p, g)
        };
        let r0 = proj(&a0, &g0);
        let r1 = proj(&a1, &g1);
        let (e0, v0) = sym_eigen(&r0);
        let (e1, v1) = sym_eigen(&r1);
        let mut cand: Vec<(f64, u8, usize)> = vec![];
        for (i, x) in e0.iter().enumerate() {
            cand.push((x.log10_abs(), 0, i));
        }
        for (i, x) in e1.iter().enumerate() {
            cand.push((x.log10_abs(), 1, i));
        }
        cand.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        cand.truncate(nnew);
        let k0: Vec<usize> = cand.iter().filter(|x| x.1 == 0).map(|x| x.2).collect();
        let k1: Vec<usize> = cand.iter().filter(|x| x.1 == 1).map(|x| x.2).collect();
        let (n0, n1) = (c0 + k0.len(), c1 + k1.len());
        let n = n0 + n1;
        let perm: Vec<usize> = (0..chi).map(|i| if i < c0 { i } else { n0 + i - c0 }).collect();
        let embed = |x: &Mat<T>| -> Mat<T> {
            let mut y = Mat::zeros(n, n);
            for i in 0..chi {
                for j in 0..chi {
                    y.d[perm[i] * n + perm[j]] = x.d[i * chi + j];
                }
            }
            y
        };
        let mut aln = embed(&self.al);
        for (jj, &i) in k0.iter().enumerate() {
            for r in 0..chi {
                aln.d[perm[r] * n + c0 + jj] = v0.d[r * v0.cols + i];
            }
        }
        for (jj, &i) in k1.iter().enumerate() {
            for r in 0..c0 {
                aln.d[perm[r] * n + n0 + c1 + jj] = v1.d[r * v1.cols + i];
            }
        }
        let mut cn = vec![T::zero(); n];
        for i in 0..chi {
            cn[perm[i]] = self.c[i];
        }
        self.ac = embed(&self.ac);
        self.l = embed(&self.l);
        self.al = aln;
        self.c = cn;
        self.c0 = n0;
        self.c1 = n1;
        (k0.len(), k1.len())
    }
}

/// Converge at the current bond dimension. The stopping target (log10) for
/// |kappa change| is max(log10_tol, 2 log10(c_min/c_max) + margin): the VUMPS
/// truncation error scales like the smallest kept Schmidt weight c_min^2
/// (= a_n^4 in CTM language). Inner Krylov tolerance: half the target
/// exponent minus 4 (kappa is quadratic in the state error), and never looser
/// than the last change allows. Two consecutive hits are required.
pub fn converge<T: Float>(
    v: &mut Vumps<T>,
    log10_tol: f64,
    margin: f64,
    max_iter: usize,
    kdim: usize,
    verbose: bool,
) -> (T, usize, f64, T) {
    let mut k_old: Option<T> = None;
    let mut hits = 0;
    let mut it = 0;
    let mut last_eps = 0.0f64;
    let slack: f64 = std::env::var("HSQ_SLACK").ok().and_then(|x| x.parse().ok()).unwrap_or(3.0);
    loop {
        let target = (2.0 * v.log10_cmin() + margin).max(log10_tol);
        // strict: resolve the smallest Schmidt value; adaptive: no tighter than
        // the current gauge error allows (eps shrinks ~1 digit per iteration)
        let strict = (target / 2.0 - 4.0).min(v.log10_cmin() - 6.0).max(log10_tol);
        let inner = strict.max(last_eps - slack).min(-8.0);
        let t0 = Instant::now();
        let s = v.step(inner, kdim);
        it += 1;
        let dk = match k_old {
            Some(k) => (s.kappa - k).abs().log10_abs(),
            None => 0.0,
        };
        if verbose {
            eprintln!(
                "#   it {it}: log10 dk {dk:.2} target {target:.2} inner {inner:.1} eps {:.2} res [{:.1} {:.1} {:.1}] {:.1}s",
                s.eps.log10_abs(),
                s.res[0],
                s.res[1],
                s.res[2],
                t0.elapsed().as_secs_f64()
            );
        }
        last_eps = s.eps.log10_abs();
        k_old = Some(s.kappa);
        if k_old.is_some() && it > 1 && dk < target {
            hits += 1;
        } else {
            hits = 0;
        }
        if hits >= 2 || it >= max_iter {
            return (s.kappa, it, dk, s.eps);
        }
    }
}

// ------------------------------------------------------------ checkpoints
const MAGIC: &[u8; 8] = b"HSQVMP01";

impl<T: Float> Vumps<T> {
    /// Binary checkpoint: magic, type name, c0, c1, c, A_L, AC, L.
    pub fn save(&self, path: &str) -> std::io::Result<u64> {
        use std::io::Write;
        let tmp = format!("{path}.tmp");
        let mut w = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
        let name = T::name();
        let mut total = 0u64;
        let mut hdr = Vec::new();
        hdr.extend_from_slice(MAGIC);
        hdr.extend_from_slice(&(name.len() as u64).to_le_bytes());
        hdr.extend_from_slice(name.as_bytes());
        hdr.extend_from_slice(&(self.c0 as u64).to_le_bytes());
        hdr.extend_from_slice(&(self.c1 as u64).to_le_bytes());
        w.write_all(&hdr)?;
        total += hdr.len() as u64;
        let mut buf = Vec::with_capacity(256);
        for x in self.c.iter().chain(&self.al.d).chain(&self.ac.d).chain(&self.l.d) {
            buf.clear();
            x.write_raw(&mut buf);
            w.write_all(&buf)?;
            total += buf.len() as u64;
        }
        w.flush()?;
        drop(w);
        std::fs::rename(&tmp, path)?;
        Ok(total)
    }

    /// Load a checkpoint (same arithmetic, or MpF of another limb count).
    pub fn load(path: &str) -> std::io::Result<Self> {
        use std::io::Read;
        let mut r = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(path)?);
        let mut rd = |n: usize| -> Vec<u8> {
            let mut b = vec![0u8; n];
            r.read_exact(&mut b).expect("truncated checkpoint");
            b
        };
        assert_eq!(&rd(8)[..], MAGIC, "bad VUMPS checkpoint");
        let nl = u64::from_le_bytes(rd(8).try_into().unwrap()) as usize;
        let name = String::from_utf8(rd(nl)).unwrap();
        let src_limbs: Option<usize> = if name == T::name() {
            None
        } else {
            let ls = name
                .strip_prefix("MpF<")
                .and_then(|r| r.split('>').next())
                .and_then(|x| x.parse().ok())
                .expect("checkpoint arithmetic type mismatch");
            eprintln!("# converting checkpoint from {name} to {}", T::name());
            Some(ls)
        };
        let c0 = u64::from_le_bytes(rd(8).try_into().unwrap()) as usize;
        let c1 = u64::from_le_bytes(rd(8).try_into().unwrap()) as usize;
        let chi = c0 + c1;
        let mut tb = Vec::new();
        T::zero().write_raw(&mut tb);
        let own_len = tb.len();
        let mut next = || match src_limbs {
            None => T::read_raw(&rd(own_len)).0,
            Some(ls) => {
                let b = rd(9 + 8 * ls);
                let neg = b[0] != 0;
                let exp = i64::from_le_bytes(b[1..9].try_into().unwrap());
                let limbs: Vec<u64> =
                    (0..ls).map(|i| u64::from_le_bytes(b[9 + 8 * i..17 + 8 * i].try_into().unwrap())).collect();
                T::from_mp_parts(neg, exp, &limbs)
            }
        };
        let c: Vec<T> = (0..chi).map(|_| next()).collect();
        let mut mats = Vec::new();
        for _ in 0..3 {
            let mut m = Mat::zeros(chi, chi);
            for x in m.d.iter_mut() {
                *x = next();
            }
            mats.push(m);
        }
        let l = mats.pop().unwrap();
        let ac = mats.pop().unwrap();
        let al = mats.pop().unwrap();
        Ok(Vumps { c0, c1, al, c, ac, l, mv: [0; 3] })
    }
}
