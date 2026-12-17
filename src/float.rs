//! Minimal real-number trait so the algorithms run on f64 (fast debugging) and
//! on `MpF<L>` (production).

use std::fmt::Debug;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

pub trait Float:
    Copy
    + Send
    + Sync
    + Debug
    + PartialOrd
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + MulAssign
{
    /// Fused multiply-accumulate state (see mpf::MpAcc).
    type Acc: Copy + Send + Sync;
    fn acc_new() -> Self::Acc;
    fn acc_prod(acc: &mut Self::Acc, a: &Self, b: &Self);
    fn acc_add(acc: &mut Self::Acc, a: &Self);
    fn acc_get(acc: &Self::Acc) -> Self;
    /// Binary exponent e with |x| in [2^(e-1), 2^e) (i64::MIN for zero).
    fn exp2(&self) -> i64;
    /// Limb count for MpF<L> (0 for other types): GPU offload is MpF-only.
    fn mp_limbs() -> usize {
        0
    }
    /// Accumulator from a GPU record ((L+2) limbs, emax, started).
    fn acc_from_raw(_raw: &[u64]) -> Self::Acc {
        unimplemented!()
    }
    /// Largest term exponent seen by an accumulator (i64::MIN if empty).
    fn acc_emax(acc: &Self::Acc) -> i64;

    fn zero() -> Self;
    fn one() -> Self;
    fn from_f64(x: f64) -> Self;
    fn to_f64(&self) -> f64;
    fn sqrt(&self) -> Self;
    fn abs(&self) -> Self;
    /// Unit roundoff (approx).
    fn eps() -> Self;
    fn to_dec(&self, digits: usize) -> String;
    fn parse(s: &str) -> Self;
    fn log10_abs(&self) -> f64;
    fn name() -> String;
    /// Raw serialisation (fixed width per type).
    fn write_raw(&self, out: &mut Vec<u8>);
    fn read_raw(b: &[u8]) -> (Self, usize);
    /// Build from a multiprecision value: (-1)^neg * M * 2^(exp - 64*len),
    /// M = little-endian limbs (top bit of last limb set). Used to change
    /// precision when resuming a checkpoint.
    fn from_mp_parts(neg: bool, exp: i64, limbs: &[u64]) -> Self;

    fn hypot(a: Self, b: Self) -> Self {
        let (a, b) = (a.abs(), b.abs());
        let (big, small) = if a > b { (a, b) } else { (b, a) };
        if big == Self::zero() {
            return Self::zero();
        }
        let r = small / big;
        big * (Self::one() + r * r).sqrt()
    }
}

impl Float for f64 {
    type Acc = f64;
    fn acc_new() -> f64 {
        0.0
    }
    fn acc_prod(acc: &mut f64, a: &f64, b: &f64) {
        *acc += a * b
    }
    fn acc_add(acc: &mut f64, a: &f64) {
        *acc += a
    }
    fn acc_get(acc: &f64) -> f64 {
        *acc
    }
    fn exp2(&self) -> i64 {
        if *self == 0.0 { i64::MIN } else { self.abs().log2().floor() as i64 + 1 }
    }
    fn acc_emax(acc: &f64) -> i64 {
        acc.exp2()
    }
    fn zero() -> Self {
        0.0
    }
    fn one() -> Self {
        1.0
    }
    fn from_f64(x: f64) -> Self {
        x
    }
    fn to_f64(&self) -> f64 {
        *self
    }
    fn sqrt(&self) -> Self {
        f64::sqrt(*self)
    }
    fn abs(&self) -> Self {
        f64::abs(*self)
    }
    fn eps() -> Self {
        f64::EPSILON
    }
    fn to_dec(&self, digits: usize) -> String {
        format!("{:.*}", digits.min(17), self)
    }
    fn parse(s: &str) -> Self {
        s.replace([' ', '_'], "").parse().unwrap()
    }
    fn log10_abs(&self) -> f64 {
        f64::abs(*self).log10()
    }
    fn name() -> String {
        "f64".into()
    }
    fn write_raw(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.to_le_bytes());
    }
    fn read_raw(b: &[u8]) -> (Self, usize) {
        (f64::from_le_bytes(b[..8].try_into().unwrap()), 8)
    }
    fn from_mp_parts(neg: bool, exp: i64, limbs: &[u64]) -> Self {
        let top = *limbs.last().unwrap();
        if top == 0 {
            return 0.0;
        }
        let v = top as f64 * 2f64.powi(-64) * 2f64.powi(exp as i32);
        if neg { -v } else { v }
    }
}
