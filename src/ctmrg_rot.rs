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

use crate::ctmrg::{sum, StepInfo};
use crate::float::Float;
use crate::linalg::{gemm_mat, packed_eigen, poff, Mat, Packed, SyncPtr};
use rayon::prelude::*;

pub struct RotState<T> {
    pub a0: Vec<T>,
    pub a1: Vec<T>,
    /// full symmetric n x n, sector 0 rows/cols first
    pub f: Mat<T>,
    /// cached (Al(1), Al(0)) of this state and its kappa, built by `grams`
    g: Option<(Packed<T>, Packed<T>, T)>,
}

/// Rows / columns per block in the in-place projection (env HSQ_BLK).
fn blk() -> usize {
    std::env::var("HSQ_BLK").ok().and_then(|v| v.parse().ok()).unwrap_or(1024)
}

/// Raw byte view of a slice of plain-data numbers (MpF / f64), for spilling.
fn as_bytes<T>(d: &[T]) -> &[u8] {
    unsafe { std::slice::from_raw_parts(d.as_ptr() as *const u8, std::mem::size_of_val(d)) }
}
fn as_bytes_mut<T>(d: &mut [T]) -> &mut [u8] {
    unsafe { std::slice::from_raw_parts_mut(d.as_mut_ptr() as *mut u8, std::mem::size_of_val(d)) }
}

impl<T: Float> RotState<T> {
    pub fn initial() -> Self {
        let mut f = Mat::zeros(2, 2);
        for x in f.d.iter_mut() {
            *x = T::one();
        }
        RotState { a0: vec![T::one()], a1: vec![T::one()], f, g: None }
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

    /// Build Al(1) = F At F and Al(0) = Al(1) + [F00 A0 F00] (packed), and
    /// kappa of this state from them:
    ///   Tr B^4 = ||S Al(1) S||^2, Tr B00^4 = ||S0 F00 A0 F00 S0||^2, S = sqrt(At).
    /// F is scaled by S in place for the products and scaled back, so the
    /// peak is F plus the two packed matrices: 2 n^2 numbers.
    fn grams(&mut self) {
        if self.g.is_some() {
            return;
        }
        let (n0, n) = (self.n0(), self.n());
        let at: Vec<T> = self.a0.iter().chain(&self.a1).cloned().collect();
        let sa: Vec<T> = at.iter().map(|x| x.sqrt()).collect();
        let isa: Vec<T> = sa.iter().map(|x| if *x == T::zero() { T::zero() } else { T::one() / *x }).collect();
        self.f.d.par_chunks_mut(n).for_each(|row| {
            for k in 0..n {
                row[k] *= sa[k];
            }
        });
        let mut al1 = Packed::<T>::zeros(n);
        let mut al0 = Packed::<T>::zeros(n);
        {
            let out = SyncPtr(al1.d.as_mut_ptr());
            gemm_mat(n, n, n, &self.f.d, n, &self.f.d, n, false, true, |i, j, v| unsafe {
                *out.get().add(poff(i) + j) = v;
            });
            // F00 A0 F00 into the leading (n0 x n0) packed block of Al(0)
            let out = SyncPtr(al0.d.as_mut_ptr());
            gemm_mat(n0, n0, n0, &self.f.d, n, &self.f.d, n, false, true, |i, j, v| unsafe {
                *out.get().add(poff(i) + j) = v;
            });
        }
        self.f.d.par_chunks_mut(n).for_each(|row| {
            for k in 0..n {
                row[k] *= isa[k];
            }
        });
        // kappa of this state
        let s2: Vec<T> = sa.clone();
        let packed_sq = |p: &Packed<T>, m: usize| -> T {
            let v: Vec<T> = (0..m)
                .into_par_iter()
                .map(|i| {
                    let row = p.row(i);
                    let mut c = T::acc_new();
                    for j in 0..i {
                        let x = s2[i] * row[j] * s2[j];
                        let x2 = x + x;
                        T::acc_prod(&mut c, &x, &x2);
                    }
                    let x = s2[i] * row[i] * s2[i];
                    T::acc_prod(&mut c, &x, &x);
                    T::acc_get(&c)
                })
                .collect();
            sum(&v)
        };
        let n2 = packed_sq(&al1, n) + packed_sq(&al0, n0);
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
        let kap = (n1s * n2 / (d * d)).sqrt();
        al0.d.par_iter_mut().zip(al1.d.par_iter()).for_each(|(x, y)| *x += *y);
        self.g = Some((al1, al0, kap));
    }

    /// kappa = sqrt(kappa_face), see the module comment.
    pub fn kappa(&mut self) -> T {
        self.grams();
        self.g.as_ref().unwrap().2
    }

    /// One step to `nkeep` >= n states. Peak memory about 2 n^2 numbers with
    /// HSQ_SPILL=<file> (F goes to that file during the eigen phase), else
    /// about 2.5 n^2. A growth step pads the state with zero-weight sector-1
    /// states first (zero rows of Al, never selected), so the projection can
    /// run in place.
    pub fn step(mut self, nkeep: usize) -> (RotState<T>, StepInfo<T>) {
        self.grams();
        let n_old = self.n();
        let n0 = self.n0();
        assert!(nkeep >= n_old && nkeep <= 2 * n_old, "nkeep {nkeep} outside [n, 2n] (n = {n_old})");
        let n = nkeep;
        let (mut al1, mut al0, _) = self.g.take().unwrap();
        let spill = std::env::var("HSQ_SPILL").ok();
        let mut fmem = Some(std::mem::replace(&mut self.f, Mat::zeros(0, 0)));
        if let Some(path) = &spill {
            use std::io::Write;
            let mut w = std::fs::File::create(path).expect("spill file");
            w.write_all(as_bytes(&fmem.as_ref().unwrap().d)).expect("spill write");
            fmem = None;
        }
        // pad to n: zero rows/cols at the end (sector 1)
        al1.d.resize(poff(n), T::zero());
        al1.n = n;
        al0.d.resize(poff(n), T::zero());
        al0.n = n;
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
        let mut sel0: Vec<usize> = all[..n].iter().filter(|x| x.1 == 0).map(|x| x.2).collect();
        let mut sel1: Vec<usize> = all[..n].iter().filter(|x| x.1 == 1).map(|x| x.2).collect();
        sel0.sort();
        sel1.sort();
        assert!(!sel0.is_empty() && !sel1.is_empty(), "empty sector");
        assert!(all[n - 1].0 > T::zero(), "selected a zero eigenvalue");
        let top = all[0].0;
        let spectrum: Vec<(T, u8)> = all.iter().map(|x| (x.0 / top, x.1)).collect();
        drop(all);
        let p1t = e1.vectors_t(&sel1); // k1 x n
        let p0t = e0.vectors_t(&sel0); // k0 x n
        let a0n: Vec<T> = sel0.iter().map(|&i| w0[i] / top).collect();
        let a1n: Vec<T> = sel1.iter().map(|&i| w1[i] / top).collect();
        let (k0, k1) = (sel0.len(), sel1.len());
        // F back, padded to n x n
        let mut f = match fmem {
            Some(m) if n == n_old => m,
            Some(m) => {
                let mut p = Mat::zeros(n, n);
                p.d.par_chunks_mut(n).take(n_old).enumerate().for_each(|(i, row)| {
                    row[..n_old].copy_from_slice(&m.d[i * n_old..(i + 1) * n_old]);
                });
                p
            }
            None => {
                use std::io::Read;
                let mut p = Mat::zeros(n, n);
                let mut r = std::io::BufReader::with_capacity(1 << 24, std::fs::File::open(spill.as_ref().unwrap()).unwrap());
                for i in 0..n_old {
                    r.read_exact(as_bytes_mut(&mut p.d[i * n..i * n + n_old])).expect("spill read");
                }
                let _ = std::fs::remove_file(spill.as_ref().unwrap());
                p
            }
        };
        let b = blk().min(n);
        let mut tmp: Vec<T> = vec![T::zero(); b * n];
        // pass 1, row blocks: F <- X = F P + [F00 P0a in rows < n0, cols < k0]
        let mut r0 = 0;
        while r0 < n {
            let r1 = (r0 + b).min(n);
            let m = r1 - r0;
            {
                let fr = &f.d[r0 * n..r1 * n];
                let out = SyncPtr(tmp.as_mut_ptr());
                gemm_mat(m, k0, n, fr, n, &p0t.d, n, false, false, |i, c, v| unsafe {
                    *out.get().add(i * n + c) = v;
                });
                gemm_mat(m, k1, n, fr, n, &p1t.d, n, false, false, |i, c, v| unsafe {
                    *out.get().add(i * n + k0 + c) = v;
                });
                if r0 < n0 {
                    gemm_mat(r1.min(n0) - r0, k0, n0, fr, n, &p0t.d, n, false, false, |i, c, v| unsafe {
                        let p = out.get().add(i * n + c);
                        *p = *p + v;
                    });
                }
            }
            f.d[r0 * n..r1 * n].par_iter_mut().zip(tmp[..m * n].par_iter()).for_each(|(x, y)| *x = *y);
            r0 = r1;
        }
        // pass 2, column blocks: X <- P^T X. f00 (rows < k0, cols < k0), f01
        // (rows < k0, cols >= k0), f11 (rows >= k0, cols >= k0); f10 = f01^T after.
        let mut c0 = 0;
        while c0 < n {
            let c1 = (c0 + b).min(n);
            let w = c1 - c0;
            let js = c0.max(k0);
            {
                let out = SyncPtr(tmp.as_mut_ptr());
                gemm_mat(k0, w, n, &p0t.d, n, &f.d[c0..], n, true, false, |c, j, v| unsafe {
                    *out.get().add(c * w + j) = v;
                });
                if c1 > k0 {
                    gemm_mat(k1, c1 - js, n, &p1t.d, n, &f.d[js..], n, true, false, |c, j, v| unsafe {
                        *out.get().add((k0 + c) * w + (js - c0) + j) = v;
                    });
                }
            }
            let fo = SyncPtr(f.d.as_mut_ptr());
            let tr = &tmp;
            (0..n).into_par_iter().for_each(|c| {
                let lo = if c < k0 { c0 } else { js };
                for j in lo..c1 {
                    unsafe { *fo.get().add(c * n + j) = tr[c * w + j - c0] };
                }
            });
            c0 = c1;
        }
        drop(tmp);
        drop(p0t);
        drop(p1t);
        // f10 = f01^T; average the two triangles of f00 and f11
        {
            let half = T::from_f64(0.5);
            let fo = SyncPtr(f.d.as_mut_ptr());
            (0..n).into_par_iter().for_each(|c| unsafe {
                let p = fo.get();
                if c < k0 {
                    for j in 0..c {
                        let v = (*p.add(c * n + j) + *p.add(j * n + c)) * half;
                        *p.add(c * n + j) = v;
                        *p.add(j * n + c) = v;
                    }
                } else {
                    for j in 0..k0 {
                        *p.add(c * n + j) = *p.add(j * n + c);
                    }
                    for j in k0..c {
                        let v = (*p.add(c * n + j) + *p.add(j * n + c)) * half;
                        *p.add(c * n + j) = v;
                        *p.add(j * n + c) = v;
                    }
                }
            });
        }
        let fmax = f.max_abs();
        let inv = T::one() / fmax;
        f.d.par_iter_mut().for_each(|x| *x *= inv);
        let mut st = RotState { a0: a0n, a1: a1n, f, g: None };
        st.grams();
        (st, StepInfo { spectrum })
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
        Ok(RotState { a0, a1, f, g: None })
    }
}
