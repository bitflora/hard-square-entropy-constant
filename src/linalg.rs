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
        if m == 0 || n == 0 {
            return c;
        }
        if k == 0 {
            return c;
        }
        let bt = b.transpose();
        c.d.par_chunks_mut(n).enumerate().for_each(|(i, crow)| {
            let arow = &self.d[i * k..(i + 1) * k];
            for j in 0..n {
                let brow = &bt.d[j * k..(j + 1) * k];
                crow[j] = dot(arow, brow);
            }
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
    let mut s = T::zero();
    for (x, y) in a.iter().zip(b) {
        s += *x * *y;
    }
    s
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
