#![allow(dead_code)]
//! Dense matrices over a generic `Float`, parallel matmul, and a symmetric
//! eigensolver (Householder tridiagonalisation + implicit QL, after EISPACK
//! tred2/tql2 as in JAMA) with the O(n^3) parts parallelised with rayon.

use crate::float::Float;
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct Mat<T> {
    pub rows: usize,
    pub cols: usize,
    pub d: Vec<T>,
}

impl<T: Float> Mat<T> {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Mat { rows, cols, d: vec![T::zero(); rows * cols] }
    }
    #[inline]
    pub fn at(&self, i: usize, j: usize) -> T {
        self.d[i * self.cols + j]
    }
    #[inline]
    pub fn row(&self, i: usize) -> &[T] {
        &self.d[i * self.cols..(i + 1) * self.cols]
    }
    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: T) {
        self.d[i * self.cols + j] = v;
    }
    pub fn transpose(&self) -> Self {
        let mut t = Mat::zeros(self.cols, self.rows);
        t.d.par_chunks_mut(self.rows.max(1)).enumerate().for_each(|(j, row)| {
            for i in 0..self.rows {
                row[i] = self.d[i * self.cols + j];
            }
        });
        t
    }
    /// self * diag(v)
    pub fn scale_cols(&self, v: &[T]) -> Self {
        assert_eq!(v.len(), self.cols);
        let mut r = self.clone();
        r.d.par_chunks_mut(self.cols.max(1)).for_each(|row| {
            for (x, s) in row.iter_mut().zip(v) {
                *x *= *s;
            }
        });
        r
    }
    /// diag(v) * self
    pub fn scale_rows(&self, v: &[T]) -> Self {
        assert_eq!(v.len(), self.rows);
        let mut r = self.clone();
        r.d.par_chunks_mut(self.cols.max(1)).zip(v.par_iter()).for_each(|(row, s)| {
            for x in row.iter_mut() {
                *x *= *s;
            }
        });
        r
    }
    pub fn scale(&self, s: T) -> Self {
        let mut r = self.clone();
        r.d.par_iter_mut().for_each(|x| *x *= s);
        r
    }
    pub fn add(&self, o: &Self) -> Self {
        assert_eq!((self.rows, self.cols), (o.rows, o.cols));
        let mut r = self.clone();
        r.d.par_iter_mut().zip(o.d.par_iter()).for_each(|(x, y)| *x += *y);
        r
    }
    pub fn matmul(&self, b: &Self) -> Self {
        assert_eq!(self.cols, b.rows, "matmul shape mismatch");
        let (m, k, n) = (self.rows, self.cols, b.cols);
        let mut c = Mat::zeros(m, n);
        if m == 0 || n == 0 || k == 0 {
            return c;
        }
        let out = SyncPtr(c.d.as_mut_ptr());
        gemm_nn(m, n, k, |i| &self.d[i * k..(i + 1) * k], |t, j| b.d[t * n + j], false, |i, j, v| unsafe {
            *out.get().add(i * n + j) = v;
        });
        c
    }
    /// Sum of elementwise products: trace(self^T o).
    pub fn frob_dot(&self, o: &Self) -> T {
        assert_eq!((self.rows, self.cols), (o.rows, o.cols));
        self.d
            .par_chunks(1024)
            .zip(o.d.par_chunks(1024))
            .map(|(a, b)| dot(a, b))
            .reduce(T::zero, |a, b| a + b)
    }
    /// Rows `r` (list of indices) x all cols -> submatrix; columns subset.
    pub fn select_cols(&self, cols: &[usize]) -> Self {
        let mut r = Mat::zeros(self.rows, cols.len());
        for i in 0..self.rows {
            for (jj, &j) in cols.iter().enumerate() {
                r.d[i * cols.len() + jj] = self.d[i * self.cols + j];
            }
        }
        r
    }
    /// Stack blocks [[a, b],[c, d]] (any may be given as zero-size consistent).
    pub fn block2(a: &Self, b: &Self, c: &Self, d: &Self) -> Self {
        let (r0, r1) = (a.rows, c.rows);
        let (c0, c1) = (a.cols, b.cols);
        assert_eq!(b.rows, r0);
        assert_eq!(d.rows, r1);
        assert_eq!(c.cols, c0);
        assert_eq!(d.cols, c1);
        let mut m = Mat::zeros(r0 + r1, c0 + c1);
        let w = c0 + c1;
        for i in 0..r0 {
            m.d[i * w..i * w + c0].copy_from_slice(&a.d[i * c0..(i + 1) * c0]);
            m.d[i * w + c0..(i + 1) * w].copy_from_slice(&b.d[i * c1..(i + 1) * c1]);
        }
        for i in 0..r1 {
            let ii = r0 + i;
            m.d[ii * w..ii * w + c0].copy_from_slice(&c.d[i * c0..(i + 1) * c0]);
            m.d[ii * w + c0..(ii + 1) * w].copy_from_slice(&d.d[i * c1..(i + 1) * c1]);
        }
        m
    }
    /// Vertical stack [a; b].
    pub fn vstack(a: &Self, b: &Self) -> Self {
        assert_eq!(a.cols, b.cols);
        let mut d = a.d.clone();
        d.extend_from_slice(&b.d);
        Mat { rows: a.rows + b.rows, cols: a.cols, d }
    }
    pub fn sub_block(&self, r0: usize, r1: usize, c0: usize, c1: usize) -> Self {
        let mut m = Mat::zeros(r1 - r0, c1 - c0);
        for i in r0..r1 {
            for j in c0..c1 {
                m.d[(i - r0) * (c1 - c0) + (j - c0)] = self.d[i * self.cols + j];
            }
        }
        m
    }
    pub fn max_abs(&self) -> T {
        let mut m = T::zero();
        for x in &self.d {
            let a = x.abs();
            if a > m {
                m = a;
            }
        }
        m
    }
}

#[inline]
pub fn dot<T: Float>(a: &[T], b: &[T]) -> T {
    let mut s = T::acc_new();
    for (x, y) in a.iter().zip(b) {
        T::acc_prod(&mut s, x, y);
    }
    T::acc_get(&s)
}

/// Symmetric eigendecomposition. Returns eigenvalues in DEcreasing order and the
/// matrix of eigenvectors (columns), matching order.
pub fn sym_eigen<T: Float>(a: &Mat<T>) -> (Vec<T>, Mat<T>) {
    let n = a.rows;
    assert_eq!(n, a.cols);
    if n == 0 {
        return (vec![], Mat::zeros(0, 0));
    }
    let mut v = a.clone();
    let mut d = vec![T::zero(); n];
    let mut e = vec![T::zero(); n];
    tred2(n, &mut v, &mut d, &mut e);
    tql2(n, &mut v, &mut d, &mut e);
    // sort decreasing
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| d[j].partial_cmp(&d[i]).unwrap());
    let vals: Vec<T> = idx.iter().map(|&i| d[i]).collect();
    let vecs = v.select_cols(&idx);
    (vals, vecs)
}

fn tred2<T: Float>(n: usize, vm: &mut Mat<T>, d: &mut [T], e: &mut [T]) {
    let zero = T::zero();
    let nn = n;
    let v = &mut vm.d;
    let idx = |i: usize, j: usize| i * nn + j;
    for j in 0..n {
        d[j] = v[idx(n - 1, j)];
    }
    for i in (1..n).rev() {
        let mut scale = zero;
        let mut h = zero;
        for k in 0..i {
            scale += d[k].abs();
        }
        if scale == zero {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = v[idx(i - 1, j)];
                v[idx(i, j)] = zero;
                v[idx(j, i)] = zero;
            }
        } else {
            for k in 0..i {
                d[k] = d[k] / scale;
                h += d[k] * d[k];
            }
            let mut f = d[i - 1];
            let mut g = h.sqrt();
            if f > zero {
                g = -g;
            }
            e[i] = scale * g;
            h = h - f * g;
            d[i - 1] = f - g;
            // store Householder vector in column i, rows 0..i
            for j in 0..i {
                v[idx(j, i)] = d[j];
            }
            // y = S d where S = lower triangle of v[0..i][0..i] (symmetric)
            {
                let vref: &Vec<T> = v;
                let dref: &[T] = d;
                let y: Vec<T> = (0..i)
                    .into_par_iter()
                    .map(|j| {
                        let mut g = zero;
                        // k < j : S[j][k] stored at v[j][k]
                        for k in 0..j {
                            g += vref[j * nn + k] * dref[k];
                        }
                        // k >= j : S[k][j] stored at v[k][j]
                        for k in j..i {
                            g += vref[k * nn + j] * dref[k];
                        }
                        g
                    })
                    .collect();
                e[..i].copy_from_slice(&y);
            }
            f = zero;
            for j in 0..i {
                e[j] = e[j] / h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            // rank-2 update of lower triangle: v[k][j] -= d[j] e[k] + e[j] d[k], 0<=j<=k<i
            {
                let dref: &[T] = d;
                let eref: &[T] = e;
                v[..i * nn].par_chunks_mut(nn).enumerate().for_each(|(k, row)| {
                    let (dk, ek) = (dref[k], eref[k]);
                    for j in 0..=k {
                        row[j] -= dref[j] * ek + eref[j] * dk;
                    }
                });
            }
            for j in 0..i {
                d[j] = v[idx(i - 1, j)];
                v[idx(i, j)] = zero;
            }
        }
        d[i] = h;
    }
    // Accumulate transformations.
    for i in 0..n - 1 {
        v[idx(n - 1, i)] = v[idx(i, i)];
        v[idx(i, i)] = T::one();
        let h = d[i + 1];
        if h != zero {
            for k in 0..=i {
                d[k] = v[idx(k, i + 1)] / h;
            }
            // g_j = sum_k v[k][i+1] v[k][j] for j<=i
            let gs: Vec<T> = {
                let vref: &Vec<T> = v;
                (0..=i)
                    .into_par_iter()
                    .map(|j| {
                        let mut g = zero;
                        for k in 0..=i {
                            g += vref[k * nn + i + 1] * vref[k * nn + j];
                        }
                        g
                    })
                    .collect()
            };
            let dref: &[T] = d;
            v[..(i + 1) * nn].par_chunks_mut(nn).enumerate().for_each(|(k, row)| {
                let dk = dref[k];
                for j in 0..=i {
                    row[j] -= gs[j] * dk;
                }
            });
        }
        for k in 0..=i {
            v[idx(k, i + 1)] = zero;
        }
    }
    for j in 0..n {
        d[j] = v[idx(n - 1, j)];
        v[idx(n - 1, j)] = zero;
    }
    v[idx(n - 1, n - 1)] = T::one();
    e[0] = zero;
}

fn tql2<T: Float>(n: usize, vm: &mut Mat<T>, d: &mut [T], e: &mut [T]) {
    tql2_impl(n, Some(vm), d, e)
}

fn tql2_impl<T: Float>(n: usize, mut vm: Option<&mut Mat<T>>, d: &mut [T], e: &mut [T]) {
    let zero = T::zero();
    let one = T::one();
    let two = T::from_f64(2.0);
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = zero;
    let mut f = zero;
    let mut tst1 = zero;
    let eps = T::eps();
    let nn = n;
    let mut rots: Vec<(usize, T, T)> = Vec::with_capacity(n);
    for l in 0..n {
        let t = d[l].abs() + e[l].abs();
        if t > tst1 {
            tst1 = t;
        }
        let mut m = l;
        while m < n {
            if e[m].abs() <= eps * tst1 {
                break;
            }
            m += 1;
        }
        if m > l {
            let mut iter = 0;
            loop {
                iter += 1;
                assert!(iter < 200, "tql2 failed to converge");
                let mut g = d[l];
                let mut p = (d[l + 1] - g) / (two * e[l]);
                let mut r = T::hypot(p, one);
                if p < zero {
                    r = -r;
                }
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                let dl1 = d[l + 1];
                let mut h = g - d[l];
                for i in l + 2..n {
                    d[i] -= h;
                }
                f += h;
                p = d[m];
                let mut c = one;
                let mut c2 = c;
                let mut c3 = c;
                let el1 = e[l + 1];
                let mut s = zero;
                let mut s2 = zero;
                rots.clear();
                for i in (l..m).rev() {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = T::hypot(p, e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    rots.push((i, c, s));
                }
                // apply rotations to all rows of V in parallel
                if let Some(vm) = vm.as_deref_mut() {
                    let rr = &rots;
                    vm.d.par_chunks_mut(nn).for_each(|row| {
                        for &(i, c, s) in rr.iter() {
                            let h = row[i + 1];
                            row[i + 1] = s * row[i] + c * h;
                            row[i] = c * row[i] - s * h;
                        }
                    });
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
                if !(e[l].abs() > eps * tst1) {
                    break;
                }
            }
        }
        d[l] += f;
        e[l] = zero;
    }
}

/// Eigen-decomposition split into a cheap part (all eigenvalues) and an
/// on-demand part (eigenvectors for selected eigenvalues only).
///
/// A = Q T Q^T by Householder (tred2, Q accumulated explicitly). Eigenvalues of
/// the tridiagonal T come from implicit QL *without* vector accumulation
/// (O(n^2)). Eigenvectors of T for the requested eigenvalues come from inverse
/// iteration (O(n) each, in parallel), are re-orthogonalised inside clusters,
/// and are back-transformed with one matmul Q Z. This replaces the ~3n^3 of
/// rotation accumulation in tql2 with ~n*k*n for k kept vectors.
pub struct SymEig<T> {
    /// eigenvalues, decreasing
    pub vals: Vec<T>,
    q: Mat<T>,
    diag: Vec<T>,
    off: Vec<T>,
}

pub fn sym_eigen_split<T: Float>(a: &Mat<T>) -> SymEig<T> {
    let n = a.rows;
    assert_eq!(n, a.cols);
    if n == 0 {
        return SymEig { vals: vec![], q: Mat::zeros(0, 0), diag: vec![], off: vec![] };
    }
    let mut q = a.clone();
    let mut d = vec![T::zero(); n];
    let mut e = vec![T::zero(); n];
    tred2(n, &mut q, &mut d, &mut e);
    let diag = d.clone();
    let off: Vec<T> = (0..n.saturating_sub(1)).map(|i| e[i + 1]).collect();
    tql2_impl::<T>(n, None, &mut d, &mut e);
    d.sort_by(|x, y| y.partial_cmp(x).unwrap());
    SymEig { vals: d, q, diag, off }
}

impl<T: Float> SymEig<T> {
    /// Eigenvectors (as columns, in the order of `sel`) for eigenvalues
    /// `self.vals[sel[k]]`.
    pub fn vectors(&self, sel: &[usize]) -> Mat<T> {
        let n = self.diag.len();
        let k = sel.len();
        if n == 0 || k == 0 {
            return Mat::zeros(n, k);
        }
        let mut norm = T::zero();
        for i in 0..n {
            let mut r = self.diag[i].abs();
            if i > 0 {
                r += self.off[i - 1].abs();
            }
            if i + 1 < n {
                r += self.off[i].abs();
            }
            if r > norm {
                norm = r;
            }
        }
        let zs: Vec<Vec<T>> = sel
            .par_iter()
            .map(|&j| inverse_iteration(&self.diag, &self.off, self.vals[j], norm))
            .collect();
        // re-orthogonalise within clusters of (relatively) close eigenvalues
        let mut zs = zs;
        let cluster_tol = norm * T::eps().sqrt();
        for a in 0..k {
            for b in 0..a {
                if (self.vals[sel[a]] - self.vals[sel[b]]).abs() < cluster_tol {
                    let p = dot(&zs[a], &zs[b]);
                    let zb = zs[b].clone();
                    for (x, y) in zs[a].iter_mut().zip(&zb) {
                        *x -= p * *y;
                    }
                    let nn = dot(&zs[a], &zs[a]).sqrt();
                    for x in zs[a].iter_mut() {
                        *x = *x / nn;
                    }
                }
            }
        }
        // Z as n x k matrix, then Q Z
        let mut z = Mat::zeros(n, k);
        for (c, col) in zs.iter().enumerate() {
            for r in 0..n {
                z.d[r * k + c] = col[r];
            }
        }
        self.q.matmul(&z)
    }
}

/// z_c <- P_{n-1} ... P_1 z_c for every row z_c of `z` (k x n), reflectors
/// P_i = I - u_i u_i^T / h_i with u_i = a.row(i)[..i]; one reflector at a time,
/// in panels so the reflectors stay in cache.
fn apply_reflectors<T: Float>(a: &Packed<T>, invh: &[T], z: &mut Mat<T>) {
    let n = a.n;
    const RP: usize = 16;
    let mut i0 = 1;
    while i0 < n {
        let i1 = (i0 + RP).min(n);
        z.d.par_chunks_mut(n).for_each(|zr| {
            for i in i0..i1 {
                if invh[i] == T::zero() {
                    continue;
                }
                let u = &a.row(i)[..i];
                let s = -(dot(u, &zr[..i]) * invh[i]);
                for (x, uj) in zr[..i].iter_mut().zip(u) {
                    let mut c = T::acc_new();
                    T::acc_add(&mut c, x);
                    T::acc_prod(&mut c, &s, uj);
                    *x = T::acc_get(&c);
                }
            }
        });
        i0 = i1;
    }
}

/// Same transformation in compact-WY panels (LAPACK dlarft/dlarfb, forward,
/// columnwise): for reflectors i0..i1, H = P_{i1-1} ... P_{i0} = I - V T V^T
/// with V = [u_{i1-1}, ..., u_{i0}], so z <- z - V (T (V^T z)). The three
/// products are GEMMs (GPU when available).
fn apply_reflectors_wy<T: Float>(a: &Packed<T>, invh: &[T], z: &mut Mat<T>) {
    let n = a.n;
    let kz = z.rows;
    const NB: usize = 256;
    let mut i0 = 1;
    while i0 < n {
        let i1 = (i0 + NB).min(n);
        let nb = i1 - i0;
        let len = i1 - 1; // longest reflector in the panel
        // Vt row c = u_{i1-1-c}, zero padded to len
        let mut vt = Mat::<T>::zeros(nb, len);
        vt.d.par_chunks_mut(len).enumerate().for_each(|(c, row)| {
            let i = i1 - 1 - c;
            row[..i].copy_from_slice(&a.row(i)[..i]);
        });
        let tau: Vec<T> = (0..nb).map(|c| invh[i1 - 1 - c]).collect();
        // Gram matrix G = Vt Vt^T (only the strict upper part is used)
        let mut gm = Mat::<T>::zeros(nb, nb);
        {
            let out = SyncPtr(gm.d.as_mut_ptr());
            gemm_mat(nb, nb, len, &vt.d, len, &vt.d, len, false, true, |i, j, v| unsafe {
                *out.get().add(i * nb + j) = v;
                *out.get().add(j * nb + i) = v;
            });
        }
        // T upper triangular: T[c][c] = tau_c, T[0..c][c] = -tau_c T[0..c][0..c] G[0..c][c]
        let mut tm = Mat::<T>::zeros(nb, nb);
        for c in 0..nb {
            tm.set(c, c, tau[c]);
            if tau[c] == T::zero() {
                continue;
            }
            let ntau = -tau[c];
            let col: Vec<T> = (0..c)
                .into_par_iter()
                .map(|r| {
                    let mut acc = T::acc_new();
                    for q in r..c {
                        T::acc_prod(&mut acc, &tm.d[r * nb + q], &gm.d[q * nb + c]);
                    }
                    T::acc_get(&acc) * ntau
                })
                .collect();
            for (r, v) in col.into_iter().enumerate() {
                tm.d[r * nb + c] = v;
            }
        }
        // Y = Vt Z^T (nb x kz)
        let mut y = Mat::<T>::zeros(nb, kz);
        {
            let out = SyncPtr(y.d.as_mut_ptr());
            gemm_mat(nb, kz, len, &vt.d, len, &z.d, n, false, false, |i, j, v| unsafe {
                *out.get().add(i * kz + j) = v;
            });
        }
        // Y2^T = (T Y)^T (kz x nb)
        let mut y2t = Mat::<T>::zeros(kz, nb);
        {
            let out = SyncPtr(y2t.d.as_mut_ptr());
            gemm_mat(nb, kz, nb, &tm.d, nb, &y.d, kz, true, false, |i, j, v| unsafe {
                *out.get().add(j * nb + i) = v;
            });
        }
        drop(y);
        // Z[c][r] -= (Y2^T Vt)[c][r], r < len
        {
            let out = SyncPtr(z.d.as_mut_ptr());
            gemm_mat(kz, len, nb, &y2t.d, nb, &vt.d, len, true, false, |c, r, v| unsafe {
                let p = out.get().add(c * n + r);
                *p = *p - v;
            });
        }
        i0 = i1;
    }
}

/// Unit eigenvector of the symmetric tridiagonal matrix (diag, off) for the
/// (accurately known) eigenvalue `lam`, by inverse iteration with a
/// partially pivoted tridiagonal LU (LAPACK dgttrf/dgtts2 scheme).
fn inverse_iteration<T: Float>(diag: &[T], off: &[T], lam: T, norm: T) -> Vec<T> {
    let n = diag.len();
    if n == 1 {
        return vec![T::one()];
    }
    let zero = T::zero();
    let tiny = norm * T::eps();
    let mut d: Vec<T> = diag.iter().map(|x| *x - lam).collect();
    let mut dl: Vec<T> = off.to_vec(); // becomes multipliers
    let mut du: Vec<T> = off.to_vec();
    let mut du2 = vec![zero; n.saturating_sub(2)];
    let mut piv = vec![false; n - 1];
    for i in 0..n - 1 {
        if d[i].abs() >= dl[i].abs() {
            if d[i] == zero {
                d[i] = tiny;
            }
            let fact = dl[i] / d[i];
            dl[i] = fact;
            d[i + 1] = d[i + 1] - fact * du[i];
        } else {
            let fact = d[i] / dl[i];
            d[i] = dl[i];
            dl[i] = fact;
            let temp = du[i];
            du[i] = d[i + 1];
            d[i + 1] = temp - fact * d[i + 1];
            if i + 2 < n {
                du2[i] = du[i + 1];
                du[i + 1] = -fact * du[i + 1];
            }
            piv[i] = true;
        }
    }
    if d[n - 1] == zero {
        d[n - 1] = tiny;
    }
    // start vector: deterministic, not orthogonal to anything in particular
    let mut b: Vec<T> = (0..n).map(|i| T::one() + T::from_f64(((i * 7919) % 97) as f64 * 1e-3)).collect();
    for _ in 0..3 {
        // forward
        for i in 0..n - 1 {
            if piv[i] {
                let t = b[i];
                b[i] = b[i + 1];
                b[i + 1] = t - dl[i] * b[i];
            } else {
                b[i + 1] = b[i + 1] - dl[i] * b[i];
            }
        }
        // back
        b[n - 1] = b[n - 1] / d[n - 1];
        b[n - 2] = (b[n - 2] - du[n - 2] * b[n - 1]) / d[n - 2];
        for i in (0..n.saturating_sub(2)).rev() {
            b[i] = (b[i] - du[i] * b[i + 1] - du2[i] * b[i + 2]) / d[i];
        }
        let nb = dot(&b, &b).sqrt();
        let inv = T::one() / nb;
        for x in b.iter_mut() {
            *x *= inv;
        }
    }
    b
}

// ------------------------------------------------------------------ kernels

/// Raw pointer that may be shared across rayon tasks writing disjoint elements.
#[derive(Clone, Copy)]
pub struct SyncPtr<T>(pub *mut T);
unsafe impl<T> Sync for SyncPtr<T> {}
unsafe impl<T> Send for SyncPtr<T> {}
impl<T> SyncPtr<T> {
    #[inline]
    pub fn get(&self) -> *mut T {
        self.0
    }
}

const GM: usize = 16; // tile rows
const GN: usize = 16; // tile cols
const GK: usize = 128; // k panel

/// C[i][j] = sum_t A_i[t] B_j[t] for i < m, j < n (only j <= i if `lower`),
/// where `a(i)` and `b(j)` return row slices of length >= k. Each value is
/// passed once to `out(i, j, v)` (from parallel tasks, disjoint (i, j)).
/// Tiled GM x GN with k panels of GK so tiles stream through L2; dot products
/// use the fused accumulator.
pub fn gemm_nt<'a, 'b, T, FA, FB, FO>(m: usize, n: usize, k: usize, a: FA, b: FB, lower: bool, out: FO)
where
    T: Float + 'a + 'b,
    FA: Fn(usize) -> &'a [T] + Sync,
    FB: Fn(usize) -> &'b [T] + Sync,
    FO: Fn(usize, usize, T) + Sync,
{
    let nblk = m.div_ceil(GM);
    let diag = std::env::var_os("HSQ_GEMMDIAG").is_some();
    let rowmax = |r: &[T]| r[..k].iter().map(|x| x.exp2()).max().unwrap_or(i64::MIN);
    let (ea, eb): (Vec<i64>, Vec<i64>) = if diag {
        ((0..m).into_par_iter().map(|i| rowmax(a(i))).collect(), (0..n).into_par_iter().map(|j| rowmax(b(j))).collect())
    } else {
        (vec![], vec![])
    };
    let worst = std::sync::atomic::AtomicI64::new(0);
    let hist: Vec<std::sync::atomic::AtomicU64> = (0..8).map(|_| std::sync::atomic::AtomicU64::new(0)).collect();
    (0..nblk).into_par_iter().for_each(|ib| {
        let i0 = ib * GM;
        let i1 = (i0 + GM).min(m);
        let arows: Vec<&[T]> = (i0..i1).map(|i| &a(i)[..k]).collect();
        let jmax = if lower { i1.min(n) } else { n };
        let mut j0 = 0;
        while j0 < jmax {
            let j1 = (j0 + GN).min(jmax);
            let brows: Vec<&[T]> = (j0..j1).map(|j| &b(j)[..k]).collect();
            let mut acc = [[T::acc_new(); GN]; GM];
            let mut k0 = 0;
            while k0 < k {
                let k1 = (k0 + GK).min(k);
                for (ii, ar) in arows.iter().enumerate() {
                    let ar = &ar[k0..k1];
                    let jlim = if lower { (i0 + ii + 1).min(j1) } else { j1 };
                    for jj in 0..jlim.saturating_sub(j0) {
                        let br = &brows[jj][k0..k1];
                        let c = &mut acc[ii][jj];
                        for (x, y) in ar.iter().zip(br) {
                            T::acc_prod(c, x, y);
                        }
                    }
                }
                k0 = k1;
            }
            for ii in 0..(i1 - i0) {
                let jlim = if lower { (i0 + ii + 1).min(j1) } else { j1 };
                for jj in 0..jlim.saturating_sub(j0) {
                    if diag {
                        let em = T::acc_emax(&acc[ii][jj]);
                        let (x, y) = (ea[i0 + ii], eb[j0 + jj]);
                        if em != i64::MIN && x != i64::MIN && y != i64::MIN {
                            let loss = x + y - em;
                            worst.fetch_max(loss, std::sync::atomic::Ordering::Relaxed);
                            let bkt = match loss { l if l < 32 => 0, l if l < 64 => 1, l if l < 128 => 2, l if l < 256 => 3, l if l < 512 => 4, _ => 5 };
                            hist[bkt].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        }
                    }
                    out(i0 + ii, j0 + jj, T::acc_get(&acc[ii][jj]));
                }
            }
            j0 = j1;
        }
    });
    if diag {
        let h: Vec<u64> = hist.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
        eprintln!("#   gemm {m}x{n}x{k}: worst rowmax-vs-term loss {} bits; hist <32,<64,<128,<256,<512,more {:?}", worst.into_inner(), &h[..6]);
    }
}

/// C[i][j] = sum_t A_i[t] B[t][j], with B given elementwise by `b(t, j)`
/// (t < k, j < n). B is transposed in panels of `GP` columns, so no full copy.
pub fn gemm_nn<'a, T, FA, FB, FO>(m: usize, n: usize, k: usize, a: FA, b: FB, lower: bool, out: FO)
where
    T: Float + 'a,
    FA: Fn(usize) -> &'a [T] + Sync,
    FB: Fn(usize, usize) -> T + Sync,
    FO: Fn(usize, usize, T) + Sync,
{
    const GP: usize = 64;
    let mut bt: Vec<T> = vec![T::zero(); GP * k];
    let mut j0 = 0;
    while j0 < n && !(lower && j0 >= m) {
        let j1 = (j0 + GP).min(n);
        let w = j1 - j0;
        {
            let p = SyncPtr(bt.as_mut_ptr());
            (0..k).into_par_iter().with_min_len(64).for_each(|t| {
                for jj in 0..w {
                    unsafe { *p.get().add(jj * k + t) = b(t, j0 + jj) };
                }
            });
        }
        let btr = &bt;
        // rows i < j0 have no lower-triangle entries in this panel
        let ilo = if lower { j0 } else { 0 };
        gemm_nt(
            m - ilo,
            w,
            k,
            |i| a(i + ilo),
            |jj| &btr[jj * k..(jj + 1) * k],
            false,
            |i, jj, v| {
                if !lower || jj + j0 <= i + ilo {
                    out(i + ilo, jj + j0, v)
                }
            },
        );
        j0 = j1;
    }
}

/// GEMM on strided row-major operands, dispatched to the GPU when available
/// and the product is large enough, else to the CPU kernels above.
/// A: row i = a[i*lda .. i*lda+k]. B: if `bnn`, B[t][j] = b[t*ldb + j]
/// (C = A B); else row j = b[j*ldb .. j*ldb+k] (C = A B^T).
#[allow(clippy::too_many_arguments)]
pub fn gemm_mat<T: Float, FO>(
    m: usize,
    n: usize,
    k: usize,
    a: &[T],
    lda: usize,
    b: &[T],
    ldb: usize,
    bnn: bool,
    lower: bool,
    out: FO,
) where
    FO: Fn(usize, usize, T) + Sync,
{
    if m == 0 || n == 0 {
        return;
    }
    let l = T::mp_limbs();
    static MIN: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    let min = *MIN.get_or_init(|| std::env::var("HSQ_GPU_MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(2e7));
    let gpu = if l > 0 && (m * n * k) as f64 >= min { crate::gpu::get() } else { None };
    if let Some(g) = gpu {
        const BLK: usize = 2048;
        let rec = l + 4;
        let mut buf: Vec<u64> = Vec::with_capacity(BLK.min(m) * BLK.min(n) * rec);
        // contents are fully written by the GPU before being read
        #[allow(clippy::uninit_vec)]
        unsafe {
            buf.set_len(BLK.min(m) * BLK.min(n) * rec)
        };
        let mut i0 = 0;
        while i0 < m {
            let i1 = (i0 + BLK).min(m);
            let mut j0 = 0;
            let jend = if lower { i1.min(n) } else { n };
            while j0 < jend {
                let j1 = (j0 + BLK).min(jend);
                let (bm, bn) = (i1 - i0, j1 - j0);
                let lw = lower && j0 == i0; // diagonal block: lower triangle only
                let bptr = if bnn { b[j0..].as_ptr() } else { b[j0 * ldb..].as_ptr() };
                unsafe {
                    g.gemm_raw(
                        l,
                        bnn,
                        bm,
                        bn,
                        k,
                        a[i0 * lda..].as_ptr() as *const std::ffi::c_void,
                        lda,
                        bptr as *const std::ffi::c_void,
                        ldb,
                        lw,
                        &mut buf[..bm * bn * rec],
                    );
                }
                let bufr = &buf;
                (0..bm).into_par_iter().for_each(|ii| {
                    let jl = if lower { (i0 + ii + 1).min(j1) } else { j1 };
                    for jj in 0..jl.saturating_sub(j0) {
                        let r = &bufr[(ii * bn + jj) * rec..(ii * bn + jj + 1) * rec];
                        out(i0 + ii, j0 + jj, T::acc_get(&T::acc_from_raw(r)));
                    }
                });
                j0 = j1;
            }
            i0 = i1;
        }
        return;
    }
    if bnn {
        gemm_nn(m, n, k, |i| &a[i * lda..i * lda + k], |t, j| b[t * ldb + j], lower, out)
    } else {
        gemm_nt(m, n, k, |i| &a[i * lda..i * lda + k], |j| &b[j * ldb..j * ldb + k], lower, out)
    }
}

/// Symmetric matrix, lower triangle packed by rows: row k (entries 0..=k) at k(k+1)/2.
pub struct Packed<T> {
    pub n: usize,
    pub d: Vec<T>,
}

#[inline]
pub fn poff(k: usize) -> usize {
    k * (k + 1) / 2
}

impl<T: Float> Packed<T> {
    pub fn zeros(n: usize) -> Self {
        Packed { n, d: vec![T::zero(); poff(n)] }
    }
    #[inline]
    pub fn row(&self, k: usize) -> &[T] {
        &self.d[poff(k)..poff(k + 1)]
    }
    /// Disjoint mutable row slices for rows 0..rows.
    fn rows_mut(&mut self, rows: usize) -> Vec<&mut [T]> {
        let mut v = Vec::with_capacity(rows);
        let mut rest: &mut [T] = &mut self.d[..poff(rows)];
        for k in 0..rows {
            let (r, tail) = rest.split_at_mut(k + 1);
            v.push(r);
            rest = tail;
        }
        v
    }
}

/// Row-chunk boundaries for rows 0..rows with roughly equal triangle work.
fn tri_chunks(rows: usize, parts: usize) -> Vec<usize> {
    let mut b = vec![0usize];
    let total = poff(rows) as f64;
    for p in 1..parts {
        let target = total * p as f64 / parts as f64;
        let k = ((2.0 * target).sqrt()) as usize;
        if k > *b.last().unwrap() && k < rows {
            b.push(k);
        }
    }
    b.push(rows);
    b
}

/// Householder tridiagonalisation in place on packed storage, without
/// accumulating Q. On return row i holds the Householder vector u_i in
/// entries 0..i (reflector P_i = I - u_i u_i^T / h_i on components 0..i-1,
/// h_i = 0 meaning identity), and A = Q T Q^T with Q = P_{n-1} ... P_1.
/// Returns (diag of T, off-diagonal T[i][i-1] at index i-1, h).
pub fn tridiagonalize<T: Float>(a: &mut Packed<T>) -> (Vec<T>, Vec<T>, Vec<T>) {
    if T::mp_limbs() > 0 && a.n >= 256 {
        if let Some(g) = crate::gpu::get() {
            return tridiagonalize_gpu(g, a);
        }
    }
    tridiagonalize_cpu(a)
}

/// As `tridiagonalize_cpu`, with the matrix resident on the GPU: the matvec
/// and rank-2 update run there; the O(i) Householder scalars and the
/// combination of the matvec partial sums run here.
fn tridiagonalize_gpu<T: Float>(g: &crate::gpu::Gpu, a: &mut Packed<T>) -> (Vec<T>, Vec<T>, Vec<T>) {
    use std::ffi::c_void;
    let n = a.n;
    let l = T::mp_limbs();
    let zero = T::zero();
    let mut diag = vec![zero; n];
    let mut off = vec![zero; n.saturating_sub(1)];
    let mut hs = vec![zero; n];
    let spl: usize = std::env::var("HSQ_SPL").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let prof = std::env::var_os("HSQ_PROF").is_some();
    let mut tt = [0f64; 4]; // host prep, matvec (+copies), host combine, update kernel
    let rec = l + 4;
    let mut recs: Vec<u64> = vec![0; n * spl * rec];
    let mut row: Vec<T> = vec![zero; n];
    unsafe {
        assert_eq!((g.tri_begin)(l as i32, n as i64, a.d.as_ptr() as *const c_void), 0, "tri_begin");
    }
    for i in (1..n).rev() {
        unsafe {
            assert_eq!((g.tri_get)(poff(i) as i64, (i + 1) as i64, row.as_mut_ptr() as *mut c_void), 0);
        }
        diag[i] = row[i];
        if i == 1 {
            off[0] = row[0];
            continue;
        }
        let mut sc = T::acc_new();
        for x in &row[..i] {
            T::acc_add(&mut sc, &x.abs());
        }
        let scale = T::acc_get(&sc);
        if scale == zero {
            continue;
        }
        let inv = T::one() / scale;
        let mut hacc = T::acc_new();
        for x in row[..i].iter_mut() {
            *x *= inv;
            T::acc_prod(&mut hacc, x, x);
        }
        let mut h = T::acc_get(&hacc);
        let f = row[i - 1];
        let mut gg = h.sqrt();
        if f > zero {
            gg = -gg;
        }
        off[i - 1] = scale * gg;
        h = h - f * gg;
        row[i - 1] = f - gg;
        hs[i] = h;
        let u = &row[..i];
        let t0 = std::time::Instant::now();
        unsafe {
            assert_eq!(
                (g.tri_matvec)(i as i64, u.as_ptr() as *const c_void, spl as i32, recs.as_mut_ptr() as *mut c_void),
                0
            );
        }
        tt[1] += t0.elapsed().as_secs_f64();
        let t0 = std::time::Instant::now();
        let invh = T::one() / h;
        let recr = &recs;
        let p: Vec<T> = (0..i)
            .into_par_iter()
            .with_min_len(256)
            .map(|k| {
                let mut c = T::acc_new();
                for s in 0..spl {
                    let r = &recr[(k * spl + s) * rec..(k * spl + s + 1) * rec];
                    T::acc_add(&mut c, &T::acc_get(&T::acc_from_raw(r)));
                }
                T::acc_get(&c) * invh
            })
            .collect();
        let kk = dot(u, &p) / (h + h);
        let q: Vec<T> = p.iter().zip(u).map(|(pj, uj)| *pj - kk * *uj).collect();
        let nq: Vec<T> = q.iter().map(|x| -*x).collect();
        let nu: Vec<T> = u.iter().map(|x| -*x).collect();
        tt[2] += t0.elapsed().as_secs_f64();
        let t0 = std::time::Instant::now();
        unsafe {
            assert_eq!(
                (g.tri_update)(
                    i as i64,
                    q.as_ptr() as *const c_void,
                    nq.as_ptr() as *const c_void,
                    nu.as_ptr() as *const c_void
                ),
                0
            );
            if prof {
                (g.sync)();
            }
        }
        tt[3] += t0.elapsed().as_secs_f64();
    }
    unsafe {
        assert_eq!((g.tri_end)(a.d.as_mut_ptr() as *mut c_void), 0, "tri_end");
    }
    if prof {
        eprintln!("#     gpu tridiag n={n}: matvec {:.2}s combine {:.2}s update {:.2}s", tt[1], tt[2], tt[3]);
    }
    if n > 0 {
        diag[0] = a.d[0];
    }
    (diag, off, hs)
}

fn tridiagonalize_cpu<T: Float>(a: &mut Packed<T>) -> (Vec<T>, Vec<T>, Vec<T>) {
    let n = a.n;
    let zero = T::zero();
    let mut diag = vec![zero; n];
    let mut off = vec![zero; n.saturating_sub(1)];
    let mut hs = vec![zero; n];
    let threads = rayon::current_num_threads().max(1);
    for i in (1..n).rev() {
        let ri = poff(i);
        diag[i] = a.d[ri + i];
        if i == 1 {
            off[0] = a.d[ri];
            continue;
        }
        let mut sc = T::acc_new();
        for x in &a.d[ri..ri + i] {
            T::acc_add(&mut sc, &x.abs());
        }
        let scale = T::acc_get(&sc);
        if scale == zero {
            continue; // off[i-1] = 0, h = 0
        }
        let inv = T::one() / scale;
        let mut hacc = T::acc_new();
        for x in a.d[ri..ri + i].iter_mut() {
            *x *= inv;
            T::acc_prod(&mut hacc, x, x);
        }
        let mut h = T::acc_get(&hacc);
        let f = a.d[ri + i - 1];
        let mut g = h.sqrt();
        if f > zero {
            g = -g;
        }
        off[i - 1] = scale * g;
        h = h - f * g;
        a.d[ri + i - 1] = f - g;
        hs[i] = h;
        let (sm, urow) = a.d.split_at_mut(ri);
        let u: &[T] = &urow[..i];
        let sm: &[T] = sm; // rows 0..i
        // p = S u, S symmetric (rows 0..i, lower packed): row part + scatter
        let bounds = tri_chunks(i, 2 * threads);
        let parts: Vec<Vec<T>> = bounds
            .par_windows(2)
            .map(|w| {
                let (k0, k1) = (w[0], w[1]);
                let mut loc: Vec<T::Acc> = vec![T::acc_new(); k1];
                for k in k0..k1 {
                    let row = &sm[poff(k)..poff(k + 1)];
                    let uk = u[k];
                    let (lo, hi) = loc.split_at_mut(k);
                    let lk = &mut hi[0];
                    for j in 0..k {
                        T::acc_prod(lk, &row[j], &u[j]);
                        T::acc_prod(&mut lo[j], &row[j], &uk);
                    }
                    T::acc_prod(lk, &row[k], &uk);
                }
                loc.iter().map(|c| T::acc_get(c)).collect()
            })
            .collect();
        let invh = T::one() / h;
        let p: Vec<T> = (0..i)
            .into_par_iter()
            .map(|j| {
                let mut c = T::acc_new();
                for pt in &parts {
                    if j < pt.len() {
                        T::acc_add(&mut c, &pt[j]);
                    }
                }
                T::acc_get(&c) * invh
            })
            .collect();
        let kk = dot(u, &p) / (h + h);
        let q: Vec<T> = p.iter().zip(u).map(|(pj, uj)| *pj - kk * *uj).collect();
        let nq: Vec<T> = q.iter().map(|x| -*x).collect();
        let nu: Vec<T> = u.iter().map(|x| -*x).collect();
        let u: Vec<T> = u.to_vec();
        // S -= u q^T + q u^T on rows 0..i
        let mut rows = a.rows_mut(i);
        rows.par_iter_mut().with_min_len(8).enumerate().for_each(|(k, row)| {
            let (nqk, nuk) = (nq[k], nu[k]);
            for j in 0..=k {
                let mut c = T::acc_new();
                T::acc_add(&mut c, &row[j]);
                T::acc_prod(&mut c, &u[j], &nqk);
                T::acc_prod(&mut c, &q[j], &nuk);
                row[j] = T::acc_get(&c);
            }
        });
    }
    if n > 0 {
        diag[0] = a.d[0];
    }
    (diag, off, hs)
}

/// Eigensolver on packed storage: tridiagonalise in place, QL eigenvalues,
/// and eigenvectors on demand (inverse iteration + reflectors applied to the
/// requested vectors only). Memory: the packed matrix plus the output.
pub struct PackedEig<T> {
    /// eigenvalues, decreasing
    pub vals: Vec<T>,
    a: Packed<T>,
    diag: Vec<T>,
    off: Vec<T>,
    hs: Vec<T>,
}

/// Eigenvalues (unsorted, in place in `d`) of the symmetric tridiagonal
/// matrix with diagonal `d` and off-diagonal `off`, by the rational QL
/// algorithm (EISPACK tqlrat). The inner loop has no square roots and one
/// reciprocal (of r*g, shared by the two quotients e2/r and e2/g).
pub fn tqlrat<T: Float>(d: &mut [T], off: &[T]) {
    let n = d.len();
    if n <= 1 {
        return;
    }
    let zero = T::zero();
    let one = T::one();
    let mut e2: Vec<T> = off.iter().map(|x| *x * *x).collect();
    e2.resize(n, zero);
    let eps = T::eps();
    let (mut f, mut t, mut b, mut c) = (zero, zero, zero, zero);
    for l in 0..n {
        let h = d[l].abs() + e2[l].sqrt();
        if t < h {
            t = h;
            b = eps * t;
            c = b * b;
        }
        let mut m = l;
        while e2[m] > c {
            m += 1;
        }
        if m > l {
            let mut it = 0;
            loop {
                it += 1;
                assert!(it < 100, "tqlrat failed to converge");
                let l1 = l + 1;
                let s = e2[l].sqrt();
                let g = d[l];
                let p = (d[l1] - g) / (s + s);
                let r = T::hypot(p, one);
                d[l] = s / (if p < zero { p - r } else { p + r });
                let h = g - d[l];
                for x in d[l1..].iter_mut() {
                    *x -= h;
                }
                f += h;
                let mut g = d[m];
                if g == zero {
                    g = b;
                }
                let mut h = g;
                let mut s = zero;
                for i in (l..m).rev() {
                    let p = g * h;
                    let r = p + e2[i];
                    e2[i + 1] = s * r;
                    let inv = one / (r * g); // 1/r = g*inv, 1/g = r*inv
                    s = e2[i] * g * inv;
                    d[i + 1] = h + s * (h + d[i]);
                    let mut gn = d[i] - e2[i] * r * inv;
                    if gn == zero {
                        gn = b;
                    }
                    h = gn * p * g * inv;
                    g = gn;
                }
                e2[l] = s * g;
                d[l] = h;
                if h == zero {
                    break;
                }
                if e2[l].abs() <= (c / h).abs() {
                    break;
                }
                e2[l] = h * e2[l];
                if e2[l] == zero {
                    break;
                }
            }
        }
        d[l] += f;
    }
}

pub fn packed_eigen<T: Float>(mut a: Packed<T>) -> PackedEig<T> {
    let n = a.n;
    let t = std::time::Instant::now();
    let (diag, off, hs) = tridiagonalize(&mut a);
    let t1 = t.elapsed().as_secs_f64();
    let mut d = diag.clone();
    tqlrat(&mut d, &off);
    d.sort_by(|x, y| y.partial_cmp(x).unwrap());
    if std::env::var_os("HSQ_PROF").is_some() {
        eprintln!("#   eig n={n}: tridiag {t1:.2}s ql {:.2}s", t.elapsed().as_secs_f64() - t1);
    }
    PackedEig { vals: d, a, diag, off, hs }
}

impl<T: Float> PackedEig<T> {
    /// Eigenvectors for `vals[sel[c]]`, returned as ROWS of a (sel.len() x n) matrix.
    pub fn vectors_t(self, sel: &[usize]) -> Mat<T> {
        let t = std::time::Instant::now();
        let r = self.vectors_t_inner(sel);
        if std::env::var_os("HSQ_PROF").is_some() {
            eprintln!("#   vectors n={} k={}: {:.2}s", r.cols, r.rows, t.elapsed().as_secs_f64());
        }
        r
    }
    fn vectors_t_inner(self, sel: &[usize]) -> Mat<T> {
        let n = self.diag.len();
        let k = sel.len();
        let mut z = Mat::zeros(k, n);
        if n == 0 || k == 0 {
            return z;
        }
        let mut norm = T::zero();
        for i in 0..n {
            let mut r = self.diag[i].abs();
            if i > 0 {
                r += self.off[i - 1].abs();
            }
            if i + 1 < n {
                r += self.off[i].abs();
            }
            if r > norm {
                norm = r;
            }
        }
        z.d.par_chunks_mut(n).zip(sel.par_iter()).for_each(|(row, &j)| {
            let v = inverse_iteration(&self.diag, &self.off, self.vals[j], norm);
            row.copy_from_slice(&v);
        });
        // re-orthogonalise within clusters of close eigenvalues
        let cluster_tol = norm * T::eps().sqrt();
        for a in 0..k {
            for b in 0..a {
                if (self.vals[sel[a]] - self.vals[sel[b]]).abs() < cluster_tol {
                    let zb = z.d[b * n..(b + 1) * n].to_vec();
                    let za = &mut z.d[a * n..(a + 1) * n];
                    let p = dot(za, &zb);
                    for (x, y) in za.iter_mut().zip(&zb) {
                        *x -= p * *y;
                    }
                    let nn = dot(za, za).sqrt();
                    let inv = T::one() / nn;
                    for x in za.iter_mut() {
                        *x *= inv;
                    }
                }
            }
        }
        // v = P_{n-1} ... P_1 z : apply P_1 first
        let invh: Vec<T> = self.hs.iter().map(|h| if *h == T::zero() { T::zero() } else { T::one() / *h }).collect();
        let use_wy = T::mp_limbs() > 0 && n >= 512 && crate::gpu::get().is_some();
        if use_wy {
            apply_reflectors_wy(&self.a, &invh, &mut z);
        } else {
            apply_reflectors(&self.a, &invh, &mut z);
        }
        z
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mpf::MpF;

    fn check_split<T: Float>(n: usize, tol: f64) {
        let mut a = Mat::<T>::zeros(n, n);
        let mut seed = 999u64;
        for i in 0..n {
            for j in 0..=i {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let x = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.1f64.powi((i + j) as i32 / 2);
                a.set(i, j, T::from_f64(x));
                a.set(j, i, T::from_f64(x));
            }
        }
        let (w, _) = sym_eigen(&a);
        let se = sym_eigen_split(&a);
        for (x, y) in w.iter().zip(&se.vals) {
            assert!((*x - *y).abs().to_f64() < tol, "eigenvalue mismatch");
        }
        let sel: Vec<usize> = (0..n).step_by(2).collect();
        let v = se.vectors(&sel);
        let av = a.matmul(&v);
        let wsel: Vec<T> = sel.iter().map(|&i| se.vals[i]).collect();
        let vw = v.scale_cols(&wsel);
        for (x, y) in av.d.iter().zip(&vw.d) {
            assert!((*x - *y).abs().to_f64() < tol, "residual {:e}", (*x - *y).abs().to_f64());
        }
        let vtv = v.transpose().matmul(&v);
        for i in 0..sel.len() {
            for j in 0..sel.len() {
                let t = vtv.at(i, j).to_f64() - if i == j { 1.0 } else { 0.0 };
                assert!(t.abs() < tol * 10.0, "orthogonality {:e}", t);
            }
        }
    }

    fn check_packed<T: Float>(n: usize, tol: f64) {
        let mut a = Mat::<T>::zeros(n, n);
        let mut seed = 4242u64;
        for i in 0..n {
            for j in 0..=i {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let x = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.1f64.powi((i + j) as i32 / 2);
                a.set(i, j, T::from_f64(x));
                a.set(j, i, T::from_f64(x));
            }
        }
        let (w, _) = sym_eigen(&a);
        let mut p = Packed::<T>::zeros(n);
        for i in 0..n {
            for j in 0..=i {
                p.d[poff(i) + j] = a.at(i, j);
            }
        }
        let pe = packed_eigen(p);
        for (x, y) in w.iter().zip(&pe.vals) {
            assert!((*x - *y).abs().to_f64() < tol, "eigenvalue mismatch {:e}", (*x - *y).abs().to_f64());
        }
        let sel: Vec<usize> = (0..n).filter(|i| i % 3 != 1).collect();
        let wsel: Vec<T> = sel.iter().map(|&i| pe.vals[i]).collect();
        let vt = pe.vectors_t(&sel);
        let v = vt.transpose();
        let av = a.matmul(&v);
        let vw = v.scale_cols(&wsel);
        for (x, y) in av.d.iter().zip(&vw.d) {
            assert!((*x - *y).abs().to_f64() < tol, "residual {:e}", (*x - *y).abs().to_f64());
        }
        let vtv = vt.matmul(&v);
        for i in 0..sel.len() {
            for j in 0..sel.len() {
                let t = vtv.at(i, j).to_f64() - if i == j { 1.0 } else { 0.0 };
                assert!(t.abs() < tol * 10.0, "orthogonality {:e}", t);
            }
        }
    }

    #[test]
    fn packed_f64() {
        check_packed::<f64>(45, 1e-12);
    }
    #[test]
    fn packed_mp() {
        check_packed::<MpF<6>>(70, 1e-100);
        check_packed::<MpF<4>>(3, 1e-70);
        check_packed::<MpF<4>>(1, 1e-70);
    }

    #[test]
    fn gemm_shapes() {
        type M = MpF<4>;
        let (m, n, k) = (37, 53, 300);
        let mut seed = 1u64;
        let mut r = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            M::from_f64((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5)
        };
        let a: Vec<M> = (0..m * k).map(|_| r()).collect();
        let b: Vec<M> = (0..k * n).map(|_| r()).collect();
        let mut c1 = vec![M::zero(); m * n];
        let p = SyncPtr(c1.as_mut_ptr());
        gemm_nn(m, n, k, |i| &a[i * k..(i + 1) * k], |t, j| b[t * n + j], false, |i, j, v| unsafe {
            *p.get().add(i * n + j) = v
        });
        let mut c2 = vec![M::zero(); m * n];
        let p2 = SyncPtr(c2.as_mut_ptr());
        gemm_nn(m, n, k, |i| &a[i * k..(i + 1) * k], |t, j| b[t * n + j], true, |i, j, v| unsafe {
            *p2.get().add(i * n + j) = v
        });
        for i in 0..m {
            for j in 0..n {
                let mut s = M::zero();
                for t in 0..k {
                    s += a[i * k + t] * b[t * n + j];
                }
                assert!((s - c1[i * n + j]).abs().to_f64() < 1e-70);
                if j <= i {
                    assert!((s - c2[i * n + j]).abs().to_f64() < 1e-70);
                } else {
                    assert!(c2[i * n + j].to_f64() == 0.0);
                }
            }
        }
    }

    #[test]
    #[ignore]
    fn bench_gemm() {
        type M = MpF<8>;
        let (m, n, k) = (256, 256, 1000);
        let a: Vec<M> = (0..m * k).map(|i| M::from_f64(((i * 7919) % 1000) as f64 / 999.0 - 0.5)).collect();
        let b: Vec<M> = (0..n * k).map(|i| M::from_f64(((i * 104729) % 1000) as f64 / 999.0 - 0.5)).collect();
        let mut c = vec![M::zero(); m * n];
        let p = SyncPtr(c.as_mut_ptr());
        for th in [1usize, 12, 24] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(th).build().unwrap();
            let t = std::time::Instant::now();
            pool.install(|| {
                gemm_nt(m, n, k, |i| &a[i * k..(i + 1) * k], |j| &b[j * k..(j + 1) * k], false, |i, j, v| unsafe {
                    *p.get().add(i * n + j) = v
                })
            });
            let dt = t.elapsed().as_secs_f64();
            println!("gemm_nt threads {th:2}: {:.1} ns/term/thread-equiv, {:.2e} terms/s", dt * 1e9 / (m * n * k) as f64 * th as f64, (m * n * k) as f64 / dt);
        }
    }

    #[test]
    #[ignore]
    fn bench_gpu() {
        crate::gpu::enable(true);
        assert!(crate::gpu::get().is_some(), "no GPU");
        fn one<const L: usize>(m: usize, n: usize, k: usize) {
            let a: Vec<MpF<L>> = (0..m * k).map(|i| MpF::<L>::from_f64(((i * 7919) % 1000) as f64 / 999.0 - 0.5)).collect();
            let b: Vec<MpF<L>> = (0..n * k).map(|i| MpF::<L>::from_f64(((i * 104729) % 1000) as f64 / 999.0 - 0.5)).collect();
            let mut c = vec![MpF::<L>::zero(); m * n];
            let p = SyncPtr(c.as_mut_ptr());
            let t = std::time::Instant::now();
            gemm_mat(m, n, k, &a, k, &b, k, false, false, |i, j, v| unsafe { *p.get().add(i * n + j) = v });
            let dt = t.elapsed().as_secs_f64();
            println!("GPU L={L} {m}x{n}x{k}: {dt:.2}s, {:.2e} terms/s", (m * n * k) as f64 / dt);
        }
        one::<8>(1024, 1024, 2000);
        one::<12>(2048, 2048, 2000);
        one::<12>(2048, 2048, 4000);
    }

    #[test]
    #[ignore]
    fn gpu_wy() {
        crate::gpu::enable(true);
        assert!(crate::gpu::get().is_some(), "no GPU");
        type T = MpF<12>;
        let n = 1300;
        let mut p = Packed::<T>::zeros(n);
        let mut seed = 77u64;
        for i in 0..n {
            for j in 0..=i {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let x = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.8f64.powi((i + j) as i32 / 4);
                p.d[poff(i) + j] = T::from_f64(x) / T::from_f64(7.0);
            }
        }
        let (_, _, hs) = tridiagonalize(&mut p);
        let invh: Vec<T> = hs.iter().map(|h| if *h == T::zero() { T::zero() } else { T::one() / *h }).collect();
        let k = 700;
        let mut z1 = Mat::<T>::zeros(k, n);
        for (i, x) in z1.d.iter_mut().enumerate() {
            *x = T::from_f64(((i * 7919) % 1013) as f64 / 1013.0 - 0.5);
        }
        let mut z2 = z1.clone();
        let t = std::time::Instant::now();
        apply_reflectors(&p, &invh, &mut z1);
        let t1 = t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        apply_reflectors_wy(&p, &invh, &mut z2);
        let t2 = t.elapsed().as_secs_f64();
        let mut worst = f64::NEG_INFINITY;
        for (x, y) in z1.d.iter().zip(&z2.d) {
            let d = (*x - *y).abs();
            if d != T::zero() {
                worst = worst.max(d.log10_abs());
            }
        }
        println!("reflectors n={n} k={k}: plain {t1:.2}s, WY/GPU {t2:.2}s, worst abs diff 1e{worst:.1}");
        assert!(worst < -220.0);
    }

    #[test]
    #[ignore]
    fn gpu_tridiag() {
        crate::gpu::enable(true);
        assert!(crate::gpu::get().is_some(), "no GPU");
        type T = MpF<12>;
        let sizes: Vec<usize> = std::env::var("HSQ_TRI_N").ok().map(|v| v.split(',').map(|x| x.parse().unwrap()).collect()).unwrap_or(vec![300, 1100]);
        let skip_cpu = std::env::var_os("HSQ_TRI_NOCPU").is_some();
        for n in sizes {
            let mut p = Packed::<T>::zeros(n);
            let mut seed = 31u64;
            for i in 0..n {
                for j in 0..=i {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let x = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.7f64.powi((i + j) as i32 / 4);
                    p.d[poff(i) + j] = T::from_f64(x) / T::from_f64(3.0);
                }
            }
            let mut pc = Packed { n, d: p.d.clone() };
            let t = std::time::Instant::now();
            let (dg, og, hg) = tridiagonalize(&mut p);
            let tg = t.elapsed().as_secs_f64();
            if skip_cpu {
                println!("tridiag n={n}: gpu {tg:.2}s");
                continue;
            }
            let t = std::time::Instant::now();
            let (dc, oc, hc) = tridiagonalize_cpu(&mut pc);
            let tc = t.elapsed().as_secs_f64();
            let _ = (hg, hc);
            let (mut eg, mut ec) = (dg.clone(), dc.clone());
            tqlrat(&mut eg, &og);
            tqlrat(&mut ec, &oc);
            eg.sort_by(|x, y| y.partial_cmp(x).unwrap());
            ec.sort_by(|x, y| y.partial_cmp(x).unwrap());
            let mut worst = f64::NEG_INFINITY;
            for (x, y) in eg.iter().zip(&ec) {
                let d = (*x - *y).abs();
                if d != T::zero() {
                    worst = worst.max(d.log10_abs());
                }
            }
            println!("tridiag n={n}: gpu {tg:.2}s cpu {tc:.2}s, eigenvalues: worst absolute diff 1e{worst:.1} (norm ~0.2, eps 1e-231)");
            assert!(worst < -225.0);
        }
    }

    #[test]
    #[ignore]
    fn gpu_vs_cpu() {
        crate::gpu::enable(true);
        assert!(crate::gpu::get().is_some(), "no GPU");
        fn one<const L: usize>(m: usize, n: usize, k: usize, bnn: bool, lower: bool) {
            type T<const L: usize> = MpF<L>;
            let mut seed = 99u64 + m as u64;
            let mut r = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let x = (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
                let e = ((seed >> 5) % 60) as i32 - 30;
                if (seed >> 40) % 17 == 0 { T::<L>::zero() } else { T::<L>::from_f64(x * 2f64.powi(e)) / T::<L>::from_f64(3.0) }
            };
            let lda = k + 3;
            let a: Vec<T<L>> = (0..m * lda).map(|_| r()).collect();
            let (bl, ldb) = if bnn { (k * (n + 5), n + 5) } else { (n * (k + 1), k + 1) };
            let b: Vec<T<L>> = (0..bl).map(|_| r()).collect();
            let mut cg = vec![T::<L>::zero(); m * n];
            let p = SyncPtr(cg.as_mut_ptr());
            gemm_mat(m, n, k, &a, lda, &b, ldb, bnn, lower, |i, j, v| unsafe { *p.get().add(i * n + j) = v });
            let mut worst = f64::NEG_INFINITY;
            let mut nd = 0;
            for i in 0..m {
                for j in 0..n {
                    if lower && j > i {
                        assert!(cg[i * n + j] == T::<L>::zero());
                        continue;
                    }
                    let mut c = T::<L>::acc_new();
                    let mut mx = T::<L>::zero();
                    for t in 0..k {
                        let bv = if bnn { b[t * ldb + j] } else { b[j * ldb + t] };
                        T::<L>::acc_prod(&mut c, &a[i * lda + t], &bv);
                        let pr = (a[i * lda + t] * bv).abs();
                        if pr > mx { mx = pr; }
                    }
                    let d = (T::<L>::acc_get(&c) - cg[i * n + j]).abs();
                    if d != T::<L>::zero() {
                        nd += 1;
                        let rel = d.log10_abs() - mx.log10_abs();
                        if rel > worst { worst = rel; }
                    }
                }
            }
            println!("L={L} {m}x{n}x{k} bnn={bnn} lower={lower} nonzero_diffs={nd}: worst |gpu-cpu|/max term = 1e{worst:.1} (ulp ~1e{:.1})", -(64.0 * L as f64) * 0.30103);
            assert!(worst < -(64.0 * L as f64) * 0.30103 + 6.0);
        }
        one::<4>(70, 90, 1000, false, false);
        one::<4>(90, 70, 1000, true, false);
        one::<8>(300, 300, 300, false, true);
        one::<11>(100, 130, 400, true, false);
        one::<12>(2100, 40, 300, false, false);
        one::<12>(130, 2100, 300, true, true);
    }

    #[test]
    fn split_f64() {
        check_split::<f64>(40, 1e-12);
    }
    #[test]
    fn split_mp() {
        check_split::<MpF<6>>(60, 1e-100);
    }

    fn check<T: Float>(n: usize, tol: f64) {
        // deterministic symmetric test matrix with graded spectrum
        let mut a = Mat::<T>::zeros(n, n);
        let mut seed = 12345u64;
        for i in 0..n {
            for j in 0..=i {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let x = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.1f64.powi((i + j) as i32 / 2);
                a.set(i, j, T::from_f64(x));
                a.set(j, i, T::from_f64(x));
            }
        }
        let (w, v) = sym_eigen(&a);
        // residual ||A V - V W||
        let av = a.matmul(&v);
        let vw = v.scale_cols(&w);
        let mut r = T::zero();
        for (x, y) in av.d.iter().zip(&vw.d) {
            let t = (*x - *y).abs();
            if t > r {
                r = t;
            }
        }
        assert!(r.to_f64() < tol, "residual {:e}", r.to_f64());
        let vtv = v.transpose().matmul(&v);
        for i in 0..n {
            for j in 0..n {
                let t = vtv.at(i, j).to_f64() - if i == j { 1.0 } else { 0.0 };
                assert!(t.abs() < tol * 10.0);
            }
        }
        for i in 1..n {
            assert!(w[i - 1] >= w[i]);
        }
    }

    #[test]
    fn eig_f64() {
        check::<f64>(30, 1e-13);
    }
    #[test]
    fn eig_mp() {
        check::<MpF<4>>(30, 1e-70);
    }
}
