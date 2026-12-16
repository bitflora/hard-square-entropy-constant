//! Corner transfer matrix renormalisation group (CTMRG) for hard squares,
//! following Baxter (J. Stat. Phys. 19, 1978; Ann. Comb. 3, 1999) and the
//! formulation of Chan & Rechnitzer (arXiv:1210.5189, sec. III-B).
//!
//! Matrices are block-structured by the spin (0 = empty, 1 = occupied) at the
//! centre of the corner / end of the half-row:
//!   A(0) = diag(a0) (n0), A(1) = diag(a1) (n1),
//!   F(0,0) = f00 (n0 x n0, symmetric), F(0,1) = f01 (n0 x n1), F(1,0) = f01^T,
//!   F(1,1) = 0 (exclusion).
//! Face weight w(a b; c d) (2x2 layout, a-b, c-d, a-c, b-d adjacent) is
//! z^{(a+b+c+d)/4} if no adjacent pair is doubly occupied, else 0.

use crate::float::Float;
use crate::linalg::{dot, gemm_nn, gemm_nt, packed_eigen, poff, Mat, Packed, SyncPtr};
use rayon::prelude::*;

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

/// Accumulated wall time (ns) in: [expand matmuls, eigensolver, projection matmuls, kappa].
pub static PROF: [AtomicU64; 4] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];
fn prof(i: usize, t: Instant) {
    PROF[i].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
}
pub fn prof_report() -> [f64; 4] {
    let mut r = [0.0; 4];
    for i in 0..4 {
        r[i] = PROF[i].swap(0, Relaxed) as f64 * 1e-9;
    }
    r
}

#[derive(Clone)]
pub struct State<T> {
    pub a0: Vec<T>,
    pub a1: Vec<T>,
    pub f00: Mat<T>,
    pub f01: Mat<T>,
    /// z^{1/4}
    pub z4: T,
}

pub struct StepInfo<T> {
    /// All eigenvalues of the expanded A(0), A(1) after normalisation
    /// (largest = 1), merged, sorted decreasing, with sector label.
    pub spectrum: Vec<(T, u8)>,
}

impl<T: Float> State<T> {
    pub fn initial(z: f64) -> Self {
        let z4 = T::from_f64(z).sqrt().sqrt();
        let mut f00 = Mat::zeros(1, 1);
        f00.set(0, 0, T::one());
        let mut f01 = Mat::zeros(1, 1);
        f01.set(0, 0, z4);
        State { a0: vec![T::one()], a1: vec![z4], f00, f01, z4 }
    }

    pub fn n0(&self) -> usize {
        self.a0.len()
    }
    pub fn n1(&self) -> usize {
        self.a1.len()
    }
    pub fn n(&self) -> usize {
        self.n0() + self.n1()
    }

    /// One CTMRG expansion + truncation to `nkeep` total states.
    ///
    /// Low-memory form: Al(0) and Al(1) are built directly in packed lower
    /// storage, diagonalised in place (no Q), and only the kept eigenvectors
    /// are formed, as rows (P^T). All products are tiled GEMMs on row slices,
    /// with no transposed copies of the big operands. Peak memory is about
    /// 2.3 n^2 numbers (n = total kept states).
    pub fn step(self, nkeep: usize) -> (State<T>, StepInfo<T>) {
        let z4 = self.z4;
        let z2 = z4 * z4;
        let z8 = z4.sqrt();
        let (n0, n1) = (self.n0(), self.n1());
        let n = n0 + n1;
        let t0 = Instant::now();
        let sa0: Vec<T> = self.a0.iter().map(|x| x.sqrt()).collect();
        let sa1: Vec<T> = self.a1.iter().map(|x| x.sqrt()).collect();
        // Al(0) (n x n, packed lower):
        //   [[p, q], [q^T, r]],  p = F00 A0 F00 + z4 F01 A1 F10,
        //   q = z4 F00 A0 F01,   r = z2 F10 A0 F01.
        // With R = [F00 sqrt(A0) | z^(1/8) F01 sqrt(A1)] (n0 x n): p = R R^T.
        let mut al0 = Packed::<T>::zeros(n);
        {
            let mut rm = Mat::zeros(n0, n);
            rm.d.par_chunks_mut(n).enumerate().for_each(|(i, row)| {
                for k in 0..n0 {
                    row[k] = self.f00.d[i * n0 + k] * sa0[k];
                }
                for k in 0..n1 {
                    row[n0 + k] = self.f01.d[i * n1 + k] * sa1[k] * z8;
                }
            });
            let out = SyncPtr(al0.d.as_mut_ptr());
            gemm_nt(n0, n0, n, |i| rm.row(i), |j| rm.row(j), true, |i, j, v| unsafe {
                *out.get().add(poff(i) + j) = v;
            });
            // q^T block: rows n0.., cols 0..n0 : (q^T)[j][i] = z4 sum_k f01[k][j] a0[k] f00[i][k]
            // = z4 * (G R0^T)[j][i] with G = F10 sqrt(A0) (n1 x n0), R0 = F00 sqrt(A0).
            let mut g = Mat::zeros(n1, n0);
            g.d.par_chunks_mut(n0).enumerate().for_each(|(j, row)| {
                for k in 0..n0 {
                    row[k] = self.f01.d[k * n1 + j] * sa0[k];
                }
            });
            gemm_nt(n1, n0, n0, |j| g.row(j), |i| &rm.row(i)[..n0], false, |j, i, v| unsafe {
                *out.get().add(poff(n0 + j) + i) = v * z4;
            });
            drop(rm);
            gemm_nt(n1, n1, n0, |i| g.row(i), |j| g.row(j), true, |i, j, v| unsafe {
                *out.get().add(poff(n0 + i) + n0 + j) = v * z2;
            });
        }
        // Al(1) = z4 p (n0 x n0): the first poff(n0) packed entries of Al(0).
        let mut al1 = Packed::<T>::zeros(n0);
        al1.d.par_iter_mut().zip(al0.d[..poff(n0)].par_iter()).for_each(|(x, y)| *x = *y * z4);
        prof(0, t0);

        let t0 = Instant::now();
        let e1 = packed_eigen(al1);
        let e0 = packed_eigen(al0);
        let (w0, w1) = (e0.vals.clone(), e1.vals.clone());

        // merge spectra and select the nkeep largest
        let mut all: Vec<(T, u8, usize)> = Vec::with_capacity(w0.len() + w1.len());
        for (i, x) in w0.iter().enumerate() {
            all.push((*x, 0, i));
        }
        for (i, x) in w1.iter().enumerate() {
            all.push((*x, 1, i));
        }
        all.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        let nk = nkeep.min(all.len());
        let mut sel0: Vec<usize> = all[..nk].iter().filter(|x| x.1 == 0).map(|x| x.2).collect();
        let mut sel1: Vec<usize> = all[..nk].iter().filter(|x| x.1 == 1).map(|x| x.2).collect();
        sel0.sort();
        sel1.sort();
        assert!(!sel0.is_empty() && !sel1.is_empty(), "empty sector");
        let top = all[0].0;
        let spectrum: Vec<(T, u8)> = all.iter().map(|x| (x.0 / top, x.1)).collect();
        drop(all);
        let p1t = e1.vectors_t(&sel1); // k1 x n0
        let p0t = e0.vectors_t(&sel0); // k0 x n
        prof(1, t0);

        let t0 = Instant::now();
        let a0n: Vec<T> = sel0.iter().map(|&i| w0[i] / top).collect();
        let a1n: Vec<T> = sel1.iter().map(|&i| w1[i] / top).collect();
        let (k0, k1) = (sel0.len(), sel1.len());
        // Fl00 = [[F00, z4 F01], [z4 F10, 0]] (n x n), Fl01 = [z4 F00; z2 F10] (n x n0).
        // W^T = P0^T Fl00 (k0 x n), X^T = P1^T Fl01^T (k1 x n).
        let f00 = &self.f00;
        let f01 = &self.f01;
        let mut wt = Mat::<T>::zeros(k0, n);
        {
            let out = SyncPtr(wt.d.as_mut_ptr());
            // cols j < n0: sum_k Pa[c][k] f00[j][k]  (+ z4 sum_k Pb[c][k] f01[j][k], second pass)
            gemm_nt(k0, n0, n0, |c| &p0t.row(c)[..n0], |j| f00.row(j), false, |c, j, v| unsafe {
                *out.get().add(c * n + j) = v;
            });
            gemm_nt(k0, n0, n1, |c| &p0t.row(c)[n0..], |j| f01.row(j), false, |c, j, v| unsafe {
                let p = out.get().add(c * n + j);
                *p = *p + v * z4;
            });
            // cols n0 + j: z4 sum_k Pa[c][k] f01[k][j]
            gemm_nn(k0, n1, n0, |c| &p0t.row(c)[..n0], |k, j| f01.d[k * n1 + j], false, |c, j, v| unsafe {
                *out.get().add(c * n + n0 + j) = v * z4;
            });
        }
        let mut xt = Mat::<T>::zeros(k1, n);
        {
            let out = SyncPtr(xt.d.as_mut_ptr());
            gemm_nt(k1, n0, n0, |c| p1t.row(c), |j| f00.row(j), false, |c, j, v| unsafe {
                *out.get().add(c * n + j) = v * z4;
            });
            gemm_nn(k1, n1, n0, |c| p1t.row(c), |k, j| f01.d[k * n1 + j], false, |c, j, v| unsafe {
                *out.get().add(c * n + n0 + j) = v * z2;
            });
        }
        drop(self);
        drop(p1t);
        let mut f00n = Mat::<T>::zeros(k0, k0);
        {
            let out = SyncPtr(f00n.d.as_mut_ptr());
            gemm_nt(k0, k0, n, |c| p0t.row(c), |d| wt.row(d), true, |c, d, v| unsafe {
                *out.get().add(c * k0 + d) = v;
                *out.get().add(d * k0 + c) = v;
            });
        }
        drop(wt);
        let mut f01n = Mat::<T>::zeros(k0, k1);
        {
            let out = SyncPtr(f01n.d.as_mut_ptr());
            gemm_nt(k0, k1, n, |c| p0t.row(c), |d| xt.row(d), false, |c, d, v| unsafe {
                *out.get().add(c * k1 + d) = v;
            });
        }
        drop(xt);
        drop(p0t);
        // normalise F to max |entry| = 1
        let fm = f00n.max_abs();
        let fm1 = f01n.max_abs();
        let fmax = if fm > fm1 { fm } else { fm1 };
        let inv = T::one() / fmax;
        f00n.d.par_iter_mut().for_each(|x| *x *= inv);
        f01n.d.par_iter_mut().for_each(|x| *x *= inv);
        prof(2, t0);
        (State { a0: a0n, a1: a1n, f00: f00n, f01: f01n, z4 }, StepInfo { spectrum })
    }

    /// Baxter / Chan-Rechnitzer estimate (eq. 24 of arXiv:1210.5189):
    /// kappa = [sum_a Tr A(a)^4] [sum w Tr(AF AF AF AF)] / [sum Tr A^2 F A^2 F]^2.
    pub fn kappa(&self) -> T {
        let t0 = Instant::now();
        let r = self.kappa_inner();
        prof(3, t0);
        r
    }
    fn kappa_inner(&self) -> T {
        let z4 = self.z4;
        let z2 = z4 * z4;
        let (n0, n1) = (self.n0(), self.n1());
        let sa0: Vec<T> = self.a0.iter().map(|x| x.sqrt()).collect();
        let sa1: Vec<T> = self.a1.iter().map(|x| x.sqrt()).collect();
        // B = sqrt(A) F sqrt(A)
        let mut b00 = Mat::zeros(n0, n0);
        b00.d.par_chunks_mut(n0.max(1)).enumerate().for_each(|(i, row)| {
            for j in 0..n0 {
                row[j] = sa0[i] * self.f00.d[i * n0 + j] * sa0[j];
            }
        });
        let mut b01 = Mat::zeros(n0, n1);
        b01.d.par_chunks_mut(n1.max(1)).enumerate().for_each(|(i, row)| {
            for j in 0..n1 {
                row[j] = sa0[i] * self.f01.d[i * n1 + j] * sa1[j];
            }
        });
        // N1 = sum a^4
        let mut c = T::acc_new();
        for x in self.a0.iter().chain(self.a1.iter()) {
            let x2 = *x * *x;
            T::acc_prod(&mut c, &x2, &x2);
        }
        let n1s = T::acc_get(&c);
        // D = sum_ab ||A(a) F(a,b) A(b)||_F^2
        let d = {
            let p: Vec<T> = (0..n0)
                .into_par_iter()
                .map(|i| {
                    let mut c = T::acc_new();
                    for j in 0..n0 {
                        let x = self.a0[i] * self.f00.d[i * n0 + j] * self.a0[j];
                        T::acc_prod(&mut c, &x, &x);
                    }
                    for j in 0..n1 {
                        let x = self.a0[i] * self.f01.d[i * n1 + j] * self.a1[j];
                        let x2 = x + x;
                        T::acc_prod(&mut c, &x, &x2);
                    }
                    T::acc_get(&c)
                })
                .collect();
            sum(&p)
        };
        // N2 = ||B00^2||^2 + 4 z4 ||B00 B01||^2 + 2 z2 ||B01^T B01||^2
        let s_sq = sym_gram_sq(n0, n0, |i| b00.row(i));
        let mut y = Mat::<T>::zeros(n0, n1);
        {
            let out = SyncPtr(y.d.as_mut_ptr());
            gemm_nn(n0, n1, n0, |i| b00.row(i), |k, j| b01.d[k * n1 + j], false, |i, j, v| unsafe {
                *out.get().add(i * n1 + j) = v;
            });
        }
        let y_sq = frob_sq(&y);
        drop(y);
        let b10 = b01.transpose();
        let u_sq = sym_gram_sq(n1, n0, |i| b10.row(i));
        let n2 = s_sq + y_sq * T::from_f64(4.0) * z4 + u_sq * T::from_f64(2.0) * z2;
        n1s * n2 / (d * d)
    }
}

/// Sum of a vector with the fused accumulator.
fn sum<T: Float>(v: &[T]) -> T {
    let mut c = T::acc_new();
    for x in v {
        T::acc_add(&mut c, x);
    }
    T::acc_get(&c)
}

/// ||M||_F^2 for M = X X^T (m x m, X given by rows of length k), from the lower triangle.
fn sym_gram_sq<'a, T: Float + 'a>(m: usize, k: usize, x: impl Fn(usize) -> &'a [T] + Sync) -> T {
    let mut g = Packed::<T>::zeros(m);
    let out = SyncPtr(g.d.as_mut_ptr());
    gemm_nt(m, m, k, &x, &x, true, |i, j, v| unsafe {
        *out.get().add(poff(i) + j) = v;
    });
    let p: Vec<T> = (0..m)
        .into_par_iter()
        .map(|i| {
            let row = g.row(i);
            let mut c = T::acc_new();
            for j in 0..i {
                let x2 = row[j] + row[j];
                T::acc_prod(&mut c, &row[j], &x2);
            }
            T::acc_prod(&mut c, &row[i], &row[i]);
            T::acc_get(&c)
        })
        .collect();
    sum(&p)
}

fn frob_sq<T: Float>(m: &Mat<T>) -> T {
    let p: Vec<T> = m.d.par_chunks(1024).map(|ch| dot(ch, ch)).collect();
    sum(&p)
}

/// Run CTMRG at fixed size `nkeep` until kappa changes by less than the target
/// or `max_iter` steps. The target (log10) is
///   max(log10_tol, 4*log10(first dropped eigenvalue) + log10_margin),
/// i.e. we converge kappa(n) a fixed margin below its expected truncation
/// error, never below the global tolerance. Two consecutive changes below the
/// target are required. Returns (state, kappa, iterations, last info, log10 dk).
pub fn converge<T: Float>(
    mut st: State<T>,
    nkeep: usize,
    log10_tol: f64,
    log10_margin: f64,
    max_iter: usize,
) -> (State<T>, T, usize, StepInfo<T>, f64) {
    let mut k_old = st.kappa();
    let mut it = 0;
    let mut hits = 0;
    loop {
        let (s2, info) = st.step(nkeep);
        st = s2;
        it += 1;
        let k = st.kappa();
        let dk = (k - k_old).abs().log10_abs();
        k_old = k;
        let drop = info.spectrum.get(nkeep).map(|x| x.0.log10_abs()).unwrap_or(f64::NEG_INFINITY);
        let target = (4.0 * drop + log10_margin).max(log10_tol);
        if dk < target {
            hits += 1;
        } else {
            hits = 0;
        }
        if hits >= 2 || it >= max_iter {
            return (st, k, it, info, dk);
        }
    }
}

// ---------------------------------------------------------------- checkpoints
const MAGIC: &[u8; 8] = b"HSQCTM01";

impl<T: Float> State<T> {
    /// Binary checkpoint: magic, type name, n0, n1, z4, a0, a1, f00, f01.
    /// Streamed through a buffer (no in-memory copy of the state).
    pub fn save(&self, path: &str) -> std::io::Result<u64> {
        use std::io::Write;
        let tmp = format!("{path}.tmp");
        let mut w = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
        let mut total = 0u64;
        let mut put = |w: &mut std::io::BufWriter<std::fs::File>, b: &[u8]| -> std::io::Result<()> {
            total += b.len() as u64;
            w.write_all(b)
        };
        put(&mut w, MAGIC)?;
        let name = T::name();
        put(&mut w, &(name.len() as u64).to_le_bytes())?;
        put(&mut w, name.as_bytes())?;
        put(&mut w, &(self.n0() as u64).to_le_bytes())?;
        put(&mut w, &(self.n1() as u64).to_le_bytes())?;
        let mut buf = Vec::with_capacity(256);
        let mut el = |w: &mut std::io::BufWriter<std::fs::File>, x: &T| -> std::io::Result<()> {
            buf.clear();
            x.write_raw(&mut buf);
            put(w, &buf)
        };
        el(&mut w, &self.z4)?;
        for x in self.a0.iter().chain(&self.a1).chain(&self.f00.d).chain(&self.f01.d) {
            el(&mut w, x)?;
        }
        w.flush()?;
        drop(w);
        std::fs::rename(&tmp, path)?;
        Ok(total)
    }

    pub fn load(path: &str) -> std::io::Result<Self> {
        use std::io::Read;
        let mut r = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(path)?);
        let mut rd = |n: usize| -> Vec<u8> {
            let mut b = vec![0u8; n];
            r.read_exact(&mut b).expect("truncated checkpoint");
            b
        };
        assert_eq!(&rd(8)[..], MAGIC, "bad checkpoint");
        let nl = u64::from_le_bytes(rd(8).try_into().unwrap()) as usize;
        let name = String::from_utf8(rd(nl)).unwrap();
        // Source precision: "MpF<Ls> ..." -> Ls limbs; otherwise must match T.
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
        let n0 = u64::from_le_bytes(rd(8).try_into().unwrap()) as usize;
        let n1 = u64::from_le_bytes(rd(8).try_into().unwrap()) as usize;
        let own = T::zero();
        let mut tb = Vec::new();
        own.write_raw(&mut tb);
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
        let z4 = next();
        let a0: Vec<T> = (0..n0).map(|_| next()).collect();
        let a1: Vec<T> = (0..n1).map(|_| next()).collect();
        let mut f00 = Mat::zeros(n0, n0);
        for x in f00.d.iter_mut() {
            *x = next();
        }
        let mut f01 = Mat::zeros(n0, n1);
        for x in f01.d.iter_mut() {
            *x = next();
        }
        Ok(State { a0, a1, f00, f01, z4 })
    }
}

impl<T: Float> State<T> {
    /// Density rho = Tr M(1) / (Tr M(0) + Tr M(1)), M = A^4 (Baxter eq. 11).
    pub fn density(&self) -> T {
        let p4 = |v: &Vec<T>| {
            let mut s = T::zero();
            for x in v {
                let x2 = *x * *x;
                s += x2 * x2;
            }
            s
        };
        let (m0, m1) = (p4(&self.a0), p4(&self.a1));
        m1 / (m0 + m1)
    }
}
