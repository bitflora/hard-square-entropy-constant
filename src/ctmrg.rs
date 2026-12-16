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
use crate::linalg::{sym_eigen, sym_eigen_split, Mat};
use std::sync::atomic::AtomicBool;

/// Use the split eigensolver (QL values + inverse-iteration vectors); else full tred2/tql2.
pub static SPLIT_EIG: AtomicBool = AtomicBool::new(true);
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
    pub fn step(&self, nkeep: usize) -> (State<T>, StepInfo<T>) {
        let z4 = self.z4;
        let z2 = z4 * z4;
        let (n0, n1) = (self.n0(), self.n1());
        let t0 = Instant::now();
        let f10 = self.f01.transpose();
        let fa0 = self.f00.scale_cols(&self.a0); // F00 A0
        let f01a1 = self.f01.scale_cols(&self.a1); // F01 A1
        let t00 = fa0.matmul(&self.f00); // F00 A0 F00
        let t01 = f01a1.matmul(&f10); // F01 A1 F10
        let p = t00.add(&t01.scale(z4)); // Al(0) block (0,0)
        let q = fa0.matmul(&self.f01).scale(z4); // block (0,1)
        let r = f10.scale_cols(&self.a0).matmul(&self.f01).scale(z2); // block (1,1)
        let al0 = Mat::block2(&p, &q, &q.transpose(), &r);
        let al1 = p.scale(z4);
        prof(0, t0);

        let t0 = Instant::now();
        let split = SPLIT_EIG.load(Relaxed);
        let (w0, w1, e0, e1, f0, f1) = if split {
            let e0 = sym_eigen_split(&al0);
            let e1 = sym_eigen_split(&al1);
            (e0.vals.clone(), e1.vals.clone(), Some(e0), Some(e1), None, None)
        } else {
            let (w0, v0) = sym_eigen(&al0);
            let (w1, v1) = sym_eigen(&al1);
            (w0, w1, None, None, Some(v0), Some(v1))
        };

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

        let (p0, p1) = if split {
            (e0.unwrap().vectors(&sel0), e1.unwrap().vectors(&sel1))
        } else {
            (f0.unwrap().select_cols(&sel0), f1.unwrap().select_cols(&sel1))
        };
        prof(1, t0);
        let t0 = Instant::now();
        let a0n: Vec<T> = sel0.iter().map(|&i| w0[i] / top).collect();
        let a1n: Vec<T> = sel1.iter().map(|&i| w1[i] / top).collect();

        // expanded half-row transfer matrices
        let zero00 = Mat::zeros(n1, n1);
        let fl00 = Mat::block2(&self.f00, &self.f01.scale(z4), &f10.scale(z4), &zero00);
        let fl01 = Mat::vstack(&self.f00.scale(z4), &f10.scale(z2)); // (n0+n1) x n0
        let p0t = p0.transpose();
        let mut f00n = p0t.matmul(&fl00.matmul(&p0));
        let mut f01n = p0t.matmul(&fl01.matmul(&p1));
        // symmetrise f00 (kills roundoff asymmetry)
        let m = f00n.rows;
        let half = T::from_f64(0.5);
        for i in 0..m {
            for j in 0..i {
                let s = (f00n.at(i, j) + f00n.at(j, i)) * half;
                f00n.set(i, j, s);
                f00n.set(j, i, s);
            }
        }
        // normalise F to max |entry| = 1
        let fm = f00n.max_abs();
        let fm1 = f01n.max_abs();
        let fmax = if fm > fm1 { fm } else { fm1 };
        let inv = T::one() / fmax;
        f00n = f00n.scale(inv);
        f01n = f01n.scale(inv);
        let _ = (n0, n1);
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
        let sa0: Vec<T> = self.a0.iter().map(|x| x.sqrt()).collect();
        let sa1: Vec<T> = self.a1.iter().map(|x| x.sqrt()).collect();
        let b00 = self.f00.scale_rows(&sa0).scale_cols(&sa0);
        let b01 = self.f01.scale_rows(&sa0).scale_cols(&sa1);
        // N1
        let mut n1 = T::zero();
        for x in self.a0.iter().chain(self.a1.iter()) {
            let x2 = *x * *x;
            n1 += x2 * x2;
        }
        // D = sum_{ab} Tr B(a,b) B(b,a)... with A^2: Tr A(a)^2 F A(b)^2 F = Tr (B B^T)^... use
        // C(x,y) = A(x) F(x,y) A(y)  -> D = sum_{ab} ||C(a,b)||_F^2
        let c00 = self.f00.scale_rows(&self.a0).scale_cols(&self.a0);
        let c01 = self.f01.scale_rows(&self.a0).scale_cols(&self.a1);
        let d = c00.frob_dot(&c00) + c01.frob_dot(&c01) * T::from_f64(2.0);
        // N2
        let s = b00.matmul(&b00);
        let sb01 = s.matmul(&b01);
        let u = b01.transpose().matmul(&b01);
        let n2 = s.frob_dot(&s)
            + b01.frob_dot(&sb01) * T::from_f64(4.0) * z4
            + u.frob_dot(&u) * T::from_f64(2.0) * z2;
        n1 * n2 / (d * d)
    }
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
    pub fn save(&self, path: &str) -> std::io::Result<u64> {
        let mut out = Vec::new();
        out.extend_from_slice(MAGIC);
        let name = T::name();
        out.extend_from_slice(&(name.len() as u64).to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&(self.n0() as u64).to_le_bytes());
        out.extend_from_slice(&(self.n1() as u64).to_le_bytes());
        self.z4.write_raw(&mut out);
        for x in self.a0.iter().chain(&self.a1).chain(&self.f00.d).chain(&self.f01.d) {
            x.write_raw(&mut out);
        }
        let tmp = format!("{path}.tmp");
        std::fs::write(&tmp, &out)?;
        std::fs::rename(&tmp, path)?;
        Ok(out.len() as u64)
    }

    pub fn load(path: &str) -> std::io::Result<Self> {
        let b = std::fs::read(path)?;
        assert_eq!(&b[..8], MAGIC, "bad checkpoint");
        let nl = u64::from_le_bytes(b[8..16].try_into().unwrap()) as usize;
        let name = std::str::from_utf8(&b[16..16 + nl]).unwrap().to_string();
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
        let mut p = 16 + nl;
        let rd = |p: &mut usize| {
            let v = u64::from_le_bytes(b[*p..*p + 8].try_into().unwrap()) as usize;
            *p += 8;
            v
        };
        let n0 = rd(&mut p);
        let n1 = rd(&mut p);
        let mut next = |p: &mut usize| match src_limbs {
            None => {
                let (x, k) = T::read_raw(&b[*p..]);
                *p += k;
                x
            }
            Some(ls) => {
                let neg = b[*p] != 0;
                let exp = i64::from_le_bytes(b[*p + 1..*p + 9].try_into().unwrap());
                let limbs: Vec<u64> = (0..ls)
                    .map(|i| u64::from_le_bytes(b[*p + 9 + 8 * i..*p + 17 + 8 * i].try_into().unwrap()))
                    .collect();
                *p += 9 + 8 * ls;
                T::from_mp_parts(neg, exp, &limbs)
            }
        };
        let z4 = next(&mut p);
        let a0: Vec<T> = (0..n0).map(|_| next(&mut p)).collect();
        let a1: Vec<T> = (0..n1).map(|_| next(&mut p)).collect();
        let mut f00 = Mat::zeros(n0, n0);
        for x in f00.d.iter_mut() {
            *x = next(&mut p);
        }
        let mut f01 = Mat::zeros(n0, n1);
        for x in f01.d.iter_mut() {
            *x = next(&mut p);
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
