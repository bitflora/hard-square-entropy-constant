//! CTMRG on the 45-degree rotated lattice (diagonal corners), z = 1 only.
//!
//! Summing out the odd sublattice of Z^2 leaves a 2-state IRF model on the
//! even sublattice, whose lattice axes are the diagonals of Z^2. Each odd site
//! sits at the centre of one face (a diagonal square of even sites), so
//!
//!   W(a,b,c,d) = 1 + [a = b = c = d = 0],
//!
//! with no exclusion between IRF neighbours (they are diagonal in Z^2). Baxter's
//! CTM for this model has corners bounded by diagonal rays of Z^2 and
//! half-rows along diagonals: it truncates a different object from the
//! axis-aligned CTM of `ctmrg.rs`, so kappa(n) approaches kappa along a
//! different path. The IRF lattice has N/2 faces, so kappa = sqrt(kappa_face).
//!
//! Storage: A(a) = diag(a_a), sector 0 first; F is the full symmetric n x n
//! matrix [[F00, F01], [F10, F11]] (F11 != 0 here). With At = diag(A0, A1):
//!
//!   Al(1) = F At F,   Al(0) = Al(1) + [F00 A0 F00 in the (0,0) block],
//!   F'(a,b) = F + [a = b = 0][F00 in the (0,0) block],
//!   keep the n largest eigenvalues of Al(0) and Al(1) together,
//!   F(a,b) <- P(a)^T F'(a,b) P(b).
//!
//! kappa_face = [sum a^4] [Tr B^4 + Tr B00^4] / ||At F At||_F^4, B = sqrt(At) F sqrt(At)
//! (Baxter / Chan-Rechnitzer eq. 24 for this face weight).

use crate::ctmrg::{sum, sym_gram_sq, StepInfo};
use crate::float::Float;
use crate::linalg::{gemm_mat, packed_eigen, poff, Mat, Packed, SyncPtr};
use rayon::prelude::*;

#[derive(Clone)]
pub struct RotState<T> {
    pub a0: Vec<T>,
    pub a1: Vec<T>,
    /// full symmetric n x n, sector 0 rows/cols first
    pub f: Mat<T>,
}

impl<T: Float> RotState<T> {
    pub fn initial() -> Self {
        let mut f = Mat::zeros(2, 2);
        for x in f.d.iter_mut() {
            *x = T::one();
        }
        RotState { a0: vec![T::one()], a1: vec![T::one()], f }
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

    pub fn step(self, nkeep: usize) -> (RotState<T>, StepInfo<T>) {
        let (n0, n) = (self.n0(), self.n());
        let sa: Vec<T> = self.a0.iter().chain(&self.a1).map(|x| x.sqrt()).collect();
        // R = F sqrt(At);  Al(1) = R R^T;  Al(0) = Al(1) + R00 R00^T in the (0,0) block.
        let mut al1 = Packed::<T>::zeros(n);
        let mut al0;
        {
            let mut rm = Mat::zeros(n, n);
            rm.d.par_chunks_mut(n).enumerate().for_each(|(i, row)| {
                for k in 0..n {
                    row[k] = self.f.d[i * n + k] * sa[k];
                }
            });
            let out = SyncPtr(al1.d.as_mut_ptr());
            gemm_mat(n, n, n, &rm.d, n, &rm.d, n, false, true, |i, j, v| unsafe {
                *out.get().add(poff(i) + j) = v;
            });
            al0 = Packed { n, d: al1.d.clone() };
            let out = SyncPtr(al0.d.as_mut_ptr());
            // R00 = rows 0..n0, cols 0..n0 of R (row stride n)
            gemm_mat(n0, n0, n0, &rm.d, n, &rm.d, n, false, true, |i, j, v| unsafe {
                let p = out.get().add(poff(i) + j);
                *p = *p + v;
            });
        }
        let e1 = packed_eigen(al1);
        let e0 = packed_eigen(al0);
        let (w0, w1) = (e0.vals.clone(), e1.vals.clone());
        let mut all: Vec<(T, u8, usize)> = Vec::with_capacity(2 * n);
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
        let p0t = e0.vectors_t(&sel0); // k0 x n
        let p1t = e1.vectors_t(&sel1); // k1 x n
        let a0n: Vec<T> = sel0.iter().map(|&i| w0[i] / top).collect();
        let a1n: Vec<T> = sel1.iter().map(|&i| w1[i] / top).collect();
        let (k0, k1) = (sel0.len(), sel1.len());
        let k = k0 + k1;
        let f = &self.f;
        // W1^T = P1^T F (k1 x n); W0^T = P0^T F + [P0a^T F00, 0] (k0 x n)
        let mut w1t = Mat::<T>::zeros(k1, n);
        {
            let out = SyncPtr(w1t.d.as_mut_ptr());
            gemm_mat(k1, n, n, &p1t.d, n, &f.d, n, true, false, |c, j, v| unsafe {
                *out.get().add(c * n + j) = v;
            });
        }
        let mut fnew = Mat::<T>::zeros(k, k);
        {
            // F01' = P0^T F P1 = P0^T (W1^T)^T ; F11' = W1^T P1
            let out = SyncPtr(fnew.d.as_mut_ptr());
            gemm_mat(k0, k1, n, &p0t.d, n, &w1t.d, n, false, false, |c, d, v| unsafe {
                *out.get().add(c * k + k0 + d) = v;
                *out.get().add((k0 + d) * k + c) = v;
            });
            gemm_mat(k1, k1, n, &w1t.d, n, &p1t.d, n, false, true, |c, d, v| unsafe {
                *out.get().add((k0 + c) * k + k0 + d) = v;
                *out.get().add((k0 + d) * k + k0 + c) = v;
            });
        }
        drop(w1t);
        drop(p1t);
        let mut w0t = Mat::<T>::zeros(k0, n);
        {
            let out = SyncPtr(w0t.d.as_mut_ptr());
            gemm_mat(k0, n, n, &p0t.d, n, &f.d, n, true, false, |c, j, v| unsafe {
                *out.get().add(c * n + j) = v;
            });
            // + P0a^T F00 in columns 0..n0 (P0a = first n0 coords; F00 rows stride n)
            gemm_mat(k0, n0, n0, &p0t.d, n, &f.d, n, true, false, |c, j, v| unsafe {
                let p = out.get().add(c * n + j);
                *p = *p + v;
            });
        }
        drop(self);
        {
            let out = SyncPtr(fnew.d.as_mut_ptr());
            gemm_mat(k0, k0, n, &w0t.d, n, &p0t.d, n, false, true, |c, d, v| unsafe {
                *out.get().add(c * k + d) = v;
                *out.get().add(d * k + c) = v;
            });
        }
        drop(w0t);
        drop(p0t);
        let fmax = fnew.max_abs();
        let inv = T::one() / fmax;
        fnew.d.par_iter_mut().for_each(|x| *x *= inv);
        (RotState { a0: a0n, a1: a1n, f: fnew }, StepInfo { spectrum })
    }

    /// kappa = sqrt(kappa_face), see the module comment.
    pub fn kappa(&self) -> T {
        let (n0, n) = (self.n0(), self.n());
        let at: Vec<T> = self.a0.iter().chain(&self.a1).cloned().collect();
        let sa: Vec<T> = at.iter().map(|x| x.sqrt()).collect();
        let mut b = Mat::zeros(n, n);
        b.d.par_chunks_mut(n).enumerate().for_each(|(i, row)| {
            for j in 0..n {
                row[j] = sa[i] * self.f.d[i * n + j] * sa[j];
            }
        });
        let mut b00 = Mat::zeros(n0, n0);
        b00.d.par_chunks_mut(n0).enumerate().for_each(|(i, row)| {
            row.copy_from_slice(&b.d[i * n..i * n + n0]);
        });
        let mut c = T::acc_new();
        for x in &at {
            let x2 = *x * *x;
            T::acc_prod(&mut c, &x2, &x2);
        }
        let n1s = T::acc_get(&c);
        let d = {
            let p: Vec<T> = (0..n)
                .into_par_iter()
                .map(|i| {
                    let mut c = T::acc_new();
                    for j in 0..n {
                        let x = at[i] * self.f.d[i * n + j] * at[j];
                        T::acc_prod(&mut c, &x, &x);
                    }
                    T::acc_get(&c)
                })
                .collect();
            sum(&p)
        };
        // B symmetric: ||B B^T||^2 = Tr B^4
        let n2 = sym_gram_sq(n, n, &b.d) + sym_gram_sq(n0, n0, &b00.d);
        (n1s * n2 / (d * d)).sqrt()
    }
}

/// Same stopping rule as `ctmrg::converge`.
pub fn converge<T: Float>(
    mut st: RotState<T>,
    nkeep: usize,
    log10_tol: f64,
    log10_margin: f64,
    max_iter: usize,
) -> (RotState<T>, T, usize, StepInfo<T>, f64) {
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
const MAGIC: &[u8; 8] = b"HSQROT01";

impl<T: Float> RotState<T> {
    pub fn save(&self, path: &str) -> std::io::Result<u64> {
        use std::io::Write;
        let tmp = format!("{path}.tmp");
        let mut w = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
        let mut total = 0u64;
        let name = T::name();
        let mut hdr = Vec::new();
        hdr.extend_from_slice(MAGIC);
        hdr.extend_from_slice(&(name.len() as u64).to_le_bytes());
        hdr.extend_from_slice(name.as_bytes());
        hdr.extend_from_slice(&(self.n0() as u64).to_le_bytes());
        hdr.extend_from_slice(&(self.n1() as u64).to_le_bytes());
        w.write_all(&hdr)?;
        total += hdr.len() as u64;
        let mut buf = Vec::with_capacity(256);
        for x in self.a0.iter().chain(&self.a1).chain(&self.f.d) {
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
        let a0: Vec<T> = (0..n0).map(|_| next()).collect();
        let a1: Vec<T> = (0..n1).map(|_| next()).collect();
        let n = n0 + n1;
        let mut f = Mat::zeros(n, n);
        for x in f.d.iter_mut() {
            *x = next();
        }
        Ok(RotState { a0, a1, f })
    }
}
