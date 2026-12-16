//! Fixed-width multiprecision binary floating point.
//!
//! `MpF<L>` holds a sign, an `i64` binary exponent and an `L`-limb (64 bits each)
//! normalised mantissa. Value = (-1)^neg * m * 2^(exp - 64L), with the top bit of
//! `m[L-1]` set (so the mantissa lies in [1/2, 1)). Zero is m == 0.
//!
//! Arithmetic truncates (no correct rounding). The error per operation is a few
//! ulp; we run with 15+ decimal digits of guard precision so this is irrelevant.
//! The layout is plain limbs so the same algorithms port directly to CUDA.

use std::cmp::Ordering;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::float::Float;

#[derive(Clone, Copy, Debug)]
pub struct MpF<const L: usize> {
    neg: bool,
    exp: i64,
    m: [u64; L],
}

const ZERO_EXP: i64 = i64::MIN / 4;

impl<const L: usize> MpF<L> {
    pub const BITS: u32 = 64 * L as u32;

    #[inline]
    pub fn zero() -> Self {
        MpF { neg: false, exp: ZERO_EXP, m: [0; L] }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.m[L - 1] == 0
    }

    /// Normalise a mantissa held in `m` plus a guard limb `g` (below m[0]).
    #[inline]
    fn normalize(neg: bool, mut exp: i64, mut m: [u64; L], mut g: u64) -> Self {
        // whole-limb shifts
        let mut shifts = 0;
        while m[L - 1] == 0 {
            if shifts > L {
                return Self::zero();
            }
            for i in (1..L).rev() {
                m[i] = m[i - 1];
            }
            m[0] = g;
            g = 0;
            exp -= 64;
            shifts += 1;
        }
        let lz = m[L - 1].leading_zeros();
        if lz > 0 {
            for i in (1..L).rev() {
                m[i] = (m[i] << lz) | (m[i - 1] >> (64 - lz));
            }
            m[0] = (m[0] << lz) | (g >> (64 - lz));
            exp -= lz as i64;
        }
        MpF { neg, exp, m }
    }

    /// Mantissa of `x` shifted right by `d` bits, as (L limbs, guard limb).
    #[inline]
    fn shr_ext(m: &[u64; L], d: u64) -> ([u64; L], u64) {
        // extended array ext[0]=0 (guard), ext[j]=m[j-1] for j=1..=L
        let mut out = [0u64; L];
        let mut g = 0u64;
        if d >= 64 * (L as u64 + 1) {
            return (out, g);
        }
        let q = (d / 64) as usize;
        let r = (d % 64) as u32;
        let ext = |j: usize| -> u64 {
            if j == 0 || j > L { 0 } else { m[j - 1] }
        };
        for i in 0..=L {
            let lo = ext(i + q);
            let hi = ext(i + q + 1);
            let v = if r == 0 { lo } else { (lo >> r) | (hi << (64 - r)) };
            if i == 0 {
                g = v;
            } else {
                out[i - 1] = v;
            }
        }
        (out, g)
    }

    #[inline]
    fn cmp_mag(a: &Self, b: &Self) -> Ordering {
        if a.is_zero() || b.is_zero() {
            return (!a.is_zero()).cmp(&!b.is_zero());
        }
        match a.exp.cmp(&b.exp) {
            Ordering::Equal => {
                for i in (0..L).rev() {
                    match a.m[i].cmp(&b.m[i]) {
                        Ordering::Equal => continue,
                        o => return o,
                    }
                }
                Ordering::Equal
            }
            o => o,
        }
    }

    /// a + b where signs are taken into account.
    #[inline]
    fn add_impl(a: &Self, b: &Self) -> Self {
        if a.is_zero() {
            return *b;
        }
        if b.is_zero() {
            return *a;
        }
        let (big, small) = if Self::cmp_mag(a, b) == Ordering::Less { (b, a) } else { (a, b) };
        let d = (big.exp - small.exp) as u64;
        if d > 64 * (L as u64 + 1) {
            return *big;
        }
        let (sm, sg) = Self::shr_ext(&small.m, d);
        if big.neg == small.neg {
            // magnitude addition, guard limb included
            let g = sg; // big's guard limb is 0
            let mut m = [0u64; L];
            let mut carry = 0u64;
            for i in 0..L {
                let s = big.m[i] as u128 + sm[i] as u128 + carry as u128;
                m[i] = s as u64;
                carry = (s >> 64) as u64;
            }
            if carry != 0 {
                // shift right by one, bring carry in at top (guard is dropped)
                for i in 0..L - 1 {
                    m[i] = (m[i] >> 1) | (m[i + 1] << 63);
                }
                m[L - 1] = (m[L - 1] >> 1) | (1u64 << 63);
                MpF { neg: big.neg, exp: big.exp + 1, m }
            } else {
                let _ = g;
                MpF { neg: big.neg, exp: big.exp, m }
            }
        } else {
            // magnitude subtraction big - small (big >= small)
            let (g, b0) = 0u64.overflowing_sub(sg);
            let mut borrow = b0 as u64;
            let mut m = [0u64; L];
            for i in 0..L {
                let (s1, o1) = big.m[i].overflowing_sub(sm[i]);
                let (s2, o2) = s1.overflowing_sub(borrow);
                m[i] = s2;
                borrow = (o1 || o2) as u64;
            }
            Self::normalize(big.neg, big.exp, m, g)
        }
    }

    #[inline]
    fn mul_impl(a: &Self, b: &Self) -> Self {
        if a.is_zero() || b.is_zero() {
            return Self::zero();
        }
        // We only need the top L+1 limbs of the 2L-limb product; compute the full
        // product for simplicity (L is small).
        // Short product: skip partial products landing below limb L-2. The
        // neglected carries change the result by at most ~L units in the last
        // limb (a few ulp), well inside our guard precision.
        let mut prod = vec_zero_2l::<L>();
        for i in 0..L {
            let ai = a.m[i] as u128;
            let mut carry: u128 = 0;
            let j0 = (L - 2).saturating_sub(i);
            for j in j0..L {
                let t = ai * b.m[j] as u128 + prod[i + j] as u128 + carry;
                prod[i + j] = t as u64;
                carry = t >> 64;
            }
            prod[i + L] = carry as u64;
        }
        let mut m = [0u64; L];
        let exp;
        if prod[2 * L - 1] >> 63 == 1 {
            m = prod.d[1];
            exp = a.exp + b.exp;
        } else {
            for i in 0..L {
                m[i] = (prod[L + i] << 1) | (prod[L + i - 1] >> 63);
            }
            exp = a.exp + b.exp - 1;
        }
        MpF { neg: a.neg != b.neg, exp, m }
    }

    pub fn from_f64_impl(x: f64) -> Self {
        if x == 0.0 {
            return Self::zero();
        }
        let neg = x < 0.0;
        let bits = x.abs().to_bits();
        let e = ((bits >> 52) & 0x7ff) as i64;
        let frac = bits & ((1u64 << 52) - 1);
        let (mant, exp) = if e == 0 {
            (frac, -1074i64)
        } else {
            (frac | (1u64 << 52), e - 1075)
        };
        // value = mant * 2^exp
        let lz = mant.leading_zeros();
        let mut m = [0u64; L];
        m[L - 1] = mant << lz;
        // mant << lz has top bit set; value = (mant<<lz) * 2^(exp - lz)
        // our value = m[L-1] * 2^(64(L-1)) * 2^(e' - 64L) = m[L-1] * 2^(e' - 64)
        MpF { neg, exp: exp - lz as i64 + 64, m }
    }

    pub fn to_f64_impl(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let top = self.m[L - 1];
        let v = (top as f64) * 2f64.powi(-64);
        let e = self.exp;
        let r = if e > 1023 {
            f64::INFINITY
        } else if e < -1100 {
            0.0
        } else {
            v * 2f64.powi(e as i32)
        };
        if self.neg { -r } else { r }
    }

    /// Reciprocal by Newton iteration.
    fn recip(&self) -> Self {
        assert!(!self.is_zero(), "division by zero");
        // scale to mantissa in [1/2,1)
        let mut x = *self;
        let e = x.exp;
        x.exp = 0;
        let neg = x.neg;
        x.neg = false;
        let mut r = Self::from_f64_impl(1.0 / x.to_f64_impl());
        let one = Self::from_f64_impl(1.0);
        let mut bits = 50u32;
        loop {
            // r = r + r*(1 - x r)
            let t = one - x * r;
            r = r + r * t;
            bits *= 2;
            if bits > Self::BITS + 64 {
                break;
            }
        }
        // one extra polishing step
        let t = one - x * r;
        r = r + r * t;
        r.exp -= e;
        r.neg = neg;
        r
    }

    fn sqrt_impl(&self) -> Self {
        if self.is_zero() {
            return *self;
        }
        assert!(!self.neg, "sqrt of negative number");
        let mut x = *self;
        // make exponent even
        let mut e = x.exp;
        if e & 1 != 0 {
            e += 1;
        }
        x.exp -= e; // x in [1/4, 1)
        let mut y = Self::from_f64_impl(1.0 / x.to_f64_impl().sqrt()); // rsqrt
        let half = Self::from_f64_impl(0.5);
        let three_half = Self::from_f64_impl(1.5);
        let mut bits = 50u32;
        loop {
            // y = y (3/2 - x y^2 / 2)
            y = y * (three_half - half * x * y * y);
            bits *= 2;
            if bits > Self::BITS + 64 {
                break;
            }
        }
        y = y * (three_half - half * x * y * y);
        let mut s = x * y;
        s.exp += e / 2;
        s
    }

    /// Decimal string with `digits` digits after the point (truncated).
    pub fn to_decimal(&self, digits: usize) -> String {
        if self.is_zero() {
            return format!("0.{}", "0".repeat(digits));
        }
        // integer N = floor(|x| * 10^digits) as big int (Vec<u64>, little endian)
        // |x| = M * 2^(exp - 64L), M = mantissa integer
        let mut big: Vec<u64> = self.m.to_vec();
        for _ in 0..digits {
            let mut carry: u128 = 0;
            for limb in big.iter_mut() {
                let t = *limb as u128 * 10 + carry;
                *limb = t as u64;
                carry = t >> 64;
            }
            if carry != 0 {
                big.push(carry as u64);
            }
        }
        // shift by (exp - 64L)
        let sh = self.exp - 64 * L as i64;
        if sh >= 0 {
            let q = (sh / 64) as usize;
            let r = (sh % 64) as u32;
            let mut out = vec![0u64; q];
            let mut carry = 0u64;
            for &l in &big {
                out.push(if r == 0 { l } else { (l << r) | carry });
                carry = if r == 0 { 0 } else { l >> (64 - r) };
            }
            out.push(carry);
            big = out;
        } else {
            let s = (-sh) as u64;
            let q = (s / 64) as usize;
            let r = (s % 64) as u32;
            if q >= big.len() {
                big = vec![0];
            } else {
                let src = big[q..].to_vec();
                let mut out = vec![0u64; src.len()];
                for i in 0..src.len() {
                    let lo = src[i];
                    let hi = if i + 1 < src.len() { src[i + 1] } else { 0 };
                    out[i] = if r == 0 { lo } else { (lo >> r) | (hi << (64 - r)) };
                }
                big = out;
            }
        }
        // big int -> decimal string
        let mut dec = Vec::new();
        while big.iter().any(|&x| x != 0) {
            let mut rem: u128 = 0;
            for limb in big.iter_mut().rev() {
                let cur = (rem << 64) | *limb as u128;
                *limb = (cur / 10) as u64;
                rem = cur % 10;
            }
            dec.push(b'0' + rem as u8);
        }
        while dec.len() < digits + 1 {
            dec.push(b'0');
        }
        dec.reverse();
        let s = String::from_utf8(dec).unwrap();
        let (ip, fp) = s.split_at(s.len() - digits);
        format!("{}{}.{}", if self.neg { "-" } else { "" }, ip, fp)
    }

    /// Parse a decimal string like "1.5030..." (no exponent).
    pub fn parse_decimal(s: &str) -> Self {
        let s = s.trim();
        let (neg, s) = if let Some(r) = s.strip_prefix('-') { (true, r) } else { (false, s) };
        let ten = Self::from_f64_impl(10.0);
        let mut v = Self::zero();
        let mut scale = Self::from_f64_impl(1.0);
        let mut after = false;
        for c in s.chars() {
            if c == '.' {
                after = true;
                continue;
            }
            if c == ' ' || c == '_' {
                continue;
            }
            let d = Self::from_f64_impl(c.to_digit(10).expect("bad digit") as f64);
            if after {
                scale = scale / ten;
                v = v + d * scale;
            } else {
                v = v * ten + d;
            }
        }
        if neg { -v } else { v }
    }
}

#[inline]
fn vec_zero_2l<const L: usize>() -> Vec2L<L> {
    Vec2L { d: [[0u64; L]; 2] }
}

/// 2L limbs stored as two [u64; L] halves (avoids generic_const_exprs).
struct Vec2L<const L: usize> {
    d: [[u64; L]; 2],
}

impl<const L: usize> std::ops::Index<usize> for Vec2L<L> {
    type Output = u64;
    #[inline]
    fn index(&self, i: usize) -> &u64 {
        if i < L { &self.d[0][i] } else { &self.d[1][i - L] }
    }
}
impl<const L: usize> std::ops::IndexMut<usize> for Vec2L<L> {
    #[inline]
    fn index_mut(&mut self, i: usize) -> &mut u64 {
        if i < L { &mut self.d[0][i] } else { &mut self.d[1][i - L] }
    }
}
impl<const L: usize> Add for MpF<L> {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Self::add_impl(&self, &o)
    }
}
impl<const L: usize> Sub for MpF<L> {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self::add_impl(&self, &(-o))
    }
}
impl<const L: usize> Mul for MpF<L> {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        Self::mul_impl(&self, &o)
    }
}
impl<const L: usize> Div for MpF<L> {
    type Output = Self;
    #[inline]
    fn div(self, o: Self) -> Self {
        self * o.recip()
    }
}
impl<const L: usize> Neg for MpF<L> {
    type Output = Self;
    #[inline]
    fn neg(mut self) -> Self {
        if !self.is_zero() {
            self.neg = !self.neg;
        }
        self
    }
}
impl<const L: usize> AddAssign for MpF<L> {
    #[inline]
    fn add_assign(&mut self, o: Self) {
        *self = *self + o;
    }
}
impl<const L: usize> SubAssign for MpF<L> {
    #[inline]
    fn sub_assign(&mut self, o: Self) {
        *self = *self - o;
    }
}
impl<const L: usize> MulAssign for MpF<L> {
    #[inline]
    fn mul_assign(&mut self, o: Self) {
        *self = *self * o;
    }
}
impl<const L: usize> PartialEq for MpF<L> {
    fn eq(&self, o: &Self) -> bool {
        self.partial_cmp(o) == Some(Ordering::Equal)
    }
}
impl<const L: usize> PartialOrd for MpF<L> {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        let sa = if self.is_zero() { 0 } else if self.neg { -1 } else { 1 };
        let sb = if o.is_zero() { 0 } else if o.neg { -1 } else { 1 };
        if sa != sb {
            return Some(sa.cmp(&sb));
        }
        if sa == 0 {
            return Some(Ordering::Equal);
        }
        let c = Self::cmp_mag(self, o);
        Some(if sa > 0 { c } else { c.reverse() })
    }
}

impl<const L: usize> Float for MpF<L> {
    fn zero() -> Self {
        Self::zero()
    }
    fn one() -> Self {
        Self::from_f64_impl(1.0)
    }
    fn from_f64(x: f64) -> Self {
        Self::from_f64_impl(x)
    }
    fn to_f64(&self) -> f64 {
        self.to_f64_impl()
    }
    fn sqrt(&self) -> Self {
        self.sqrt_impl()
    }
    fn abs(&self) -> Self {
        let mut s = *self;
        s.neg = false;
        s
    }
    fn eps() -> Self {
        let mut e = Self::one();
        e.exp -= Self::BITS as i64 - 2;
        e
    }
    fn to_dec(&self, digits: usize) -> String {
        self.to_decimal(digits)
    }
    fn parse(s: &str) -> Self {
        Self::parse_decimal(s)
    }
    fn log10_abs(&self) -> f64 {
        if self.is_zero() {
            return f64::NEG_INFINITY;
        }
        let top = self.m[L - 1] as f64 * 2f64.powi(-64);
        top.log10() + self.exp as f64 * std::f64::consts::LOG10_2
    }
    fn write_raw(&self, out: &mut Vec<u8>) {
        out.push(self.neg as u8);
        out.extend_from_slice(&self.exp.to_le_bytes());
        for l in &self.m {
            out.extend_from_slice(&l.to_le_bytes());
        }
    }
    fn read_raw(b: &[u8]) -> (Self, usize) {
        let neg = b[0] != 0;
        let exp = i64::from_le_bytes(b[1..9].try_into().unwrap());
        let mut m = [0u64; L];
        for (i, l) in m.iter_mut().enumerate() {
            *l = u64::from_le_bytes(b[9 + 8 * i..17 + 8 * i].try_into().unwrap());
        }
        (MpF { neg, exp, m }, 9 + 8 * L)
    }
    fn from_mp_parts(neg: bool, exp: i64, limbs: &[u64]) -> Self {
        let ls = limbs.len();
        if limbs[ls - 1] == 0 {
            return Self::zero();
        }
        let mut m = [0u64; L];
        for k in 0..L.min(ls) {
            m[L - 1 - k] = limbs[ls - 1 - k];
        }
        MpF { neg, exp, m }
    }
    fn name() -> String {
        format!("MpF<{}> ({} bits, ~{} digits)", L, 64 * L, (64.0 * L as f64 * 0.30103) as u32)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    type M = MpF<4>;

    #[test]
    fn basic() {
        let a = M::from_f64(1.5);
        let b = M::from_f64(-0.25);
        assert_eq!((a + b).to_f64(), 1.25);
        assert_eq!((a - b).to_f64(), 1.75);
        assert_eq!((a * b).to_f64(), -0.375);
        assert_eq!((a / b).to_f64(), -6.0);
        assert_eq!((b - b).to_f64(), 0.0);
        assert!((M::from_f64(2.0).sqrt().to_f64() - 2f64.sqrt()).abs() < 1e-15);
        assert_eq!(M::from_f64(1.0 / 3.0).to_f64(), 1.0 / 3.0);
        assert_eq!(M::from_f64(1e-300).to_f64(), 1e-300);
    }

    #[test]
    fn third_digits() {
        let t = M::one() / M::from_f64(3.0);
        assert_eq!(t.to_decimal(70), format!("0.{}", "3".repeat(70)));
        let s = M::from_f64(2.0).sqrt();
        // sqrt(2) to 70 digits
        let r = "1.4142135623730950488016887242096980785696718753769480731766797379907";
        assert_eq!(&s.to_decimal(66)[..68], &r[..68]);
        let p = M::parse("1.4142135623730950488016887242096980785696718753769480731766797379907");
        // literal has 67 decimals
        assert!((p - s).abs().log10_abs() < -66.0);
    }
}

#[cfg(test)]
mod bench {
    use super::*;
    use std::time::Instant;
    fn run<const L: usize>() {
        let n = 2_000_000;
        let mut x = MpF::<L>::from_f64(1.000001);
        let y = MpF::<L>::from_f64(0.999999);
        let t = Instant::now();
        for _ in 0..n {
            x = x * y;
        }
        let tm = t.elapsed().as_secs_f64() / n as f64;
        let mut s = MpF::<L>::from_f64(0.1);
        let t = Instant::now();
        for _ in 0..n {
            s = s + x * y;
        }
        let tfma = t.elapsed().as_secs_f64() / n as f64;
        println!("L={L:2} ({:3} bits): mul {:5.1} ns  mul+add {:5.1} ns  [{:?}]", 64 * L, tm * 1e9, tfma * 1e9, (x.to_f64(), s.to_f64()));
    }
    #[test]
    #[ignore]
    fn bench_ops() {
        run::<4>();
        run::<6>();
        run::<7>();
        run::<8>();
        run::<10>();
        run::<12>();
        run::<16>();
    }
}
