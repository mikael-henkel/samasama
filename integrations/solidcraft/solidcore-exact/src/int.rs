//! Arbitrary-size integers for the few operations an exact measure ends with: the products
//! that put a centroidal moment over one denominator, one correctly rounded division, one
//! integer square root. Little-endian 64-bit limbs, no leading zero limbs. The hot loops run on
//! [`crate::wide::Wide`]; these run a handful of times per body.
// Limb loops index limbs below `len()`, bounded by construction.
#![allow(clippy::indexing_slicing)]

use std::cmp::Ordering;

/// A natural number.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Nat(Vec<u64>);

impl Nat {
    /// Zero.
    #[must_use]
    pub fn zero() -> Nat {
        Nat(Vec::new())
    }

    /// From limbs, little-endian.
    #[must_use]
    pub fn from_limbs(limbs: &[u64]) -> Nat {
        let mut n = Nat(limbs.to_vec());
        n.trim();
        n
    }

    /// From a `u128`.
    #[must_use]
    pub fn from_u128(v: u128) -> Nat {
        Nat::from_limbs(&[v as u64, (v >> 64) as u64])
    }

    fn trim(&mut self) {
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
    }

    /// Whether this is zero.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    /// The number of significant bits (0 for zero).
    #[must_use]
    pub fn bits(&self) -> u64 {
        match self.0.last() {
            None => 0,
            Some(&top) => (self.0.len() as u64) * 64 - u64::from(top.leading_zeros()),
        }
    }

    /// Bit `i`.
    #[must_use]
    pub fn bit(&self, i: u64) -> bool {
        let limb = (i / 64) as usize;
        limb < self.0.len() && (self.0[limb] >> (i % 64)) & 1 == 1
    }

    /// Whether any bit below `i` is set.
    #[must_use]
    pub fn any_below(&self, i: u64) -> bool {
        let full = ((i / 64) as usize).min(self.0.len());
        if self.0[..full].iter().any(|&l| l != 0) {
            return true;
        }
        let rest = i % 64;
        full < self.0.len() && rest > 0 && self.0[full] & ((1u64 << rest) - 1) != 0
    }

    /// The low 128 bits.
    #[must_use]
    pub fn low_u128(&self) -> u128 {
        let lo = self.0.first().copied().unwrap_or(0);
        let hi = self.0.get(1).copied().unwrap_or(0);
        u128::from(lo) | (u128::from(hi) << 64)
    }

    /// `self << s`.
    #[must_use]
    pub fn shl(&self, s: u64) -> Nat {
        if self.is_zero() {
            return Nat::zero();
        }
        let (limbs, bits) = ((s / 64) as usize, (s % 64) as u32);
        let mut out = vec![0u64; limbs];
        out.reserve(self.0.len() + 1);
        if bits == 0 {
            out.extend_from_slice(&self.0);
        } else {
            let mut carry = 0u64;
            for &l in &self.0 {
                out.push((l << bits) | carry);
                carry = l >> (64 - bits);
            }
            out.push(carry);
        }
        let mut n = Nat(out);
        n.trim();
        n
    }

    /// `self >> s`, rounded down.
    #[must_use]
    pub fn shr(&self, s: u64) -> Nat {
        let (limbs, bits) = ((s / 64) as usize, (s % 64) as u32);
        if limbs >= self.0.len() {
            return Nat::zero();
        }
        let src = &self.0[limbs..];
        let mut out = Vec::with_capacity(src.len());
        for (i, &l) in src.iter().enumerate() {
            let next = src.get(i + 1).copied().unwrap_or(0);
            out.push(if bits == 0 {
                l
            } else {
                (l >> bits) | (next << (64 - bits))
            });
        }
        let mut n = Nat(out);
        n.trim();
        n
    }

    /// `self + o`.
    #[must_use]
    pub fn add(&self, o: &Nat) -> Nat {
        let (a, b) = if self.0.len() >= o.0.len() {
            (self, o)
        } else {
            (o, self)
        };
        let mut out = Vec::with_capacity(a.0.len() + 1);
        let mut carry = false;
        for (i, &x) in a.0.iter().enumerate() {
            let y = b.0.get(i).copied().unwrap_or(0);
            let (s1, c1) = x.overflowing_add(y);
            let (s2, c2) = s1.overflowing_add(u64::from(carry));
            out.push(s2);
            carry = c1 || c2;
        }
        if carry {
            out.push(1);
        }
        Nat(out)
    }

    /// `self - o`, for `self >= o`.
    #[must_use]
    pub fn sub(&self, o: &Nat) -> Nat {
        debug_assert!(*self >= *o);
        let mut out = Vec::with_capacity(self.0.len());
        let mut borrow = false;
        for (i, &x) in self.0.iter().enumerate() {
            let y = o.0.get(i).copied().unwrap_or(0);
            let (d1, b1) = x.overflowing_sub(y);
            let (d2, b2) = d1.overflowing_sub(u64::from(borrow));
            out.push(d2);
            borrow = b1 || b2;
        }
        let mut n = Nat(out);
        n.trim();
        n
    }

    /// `self * o`.
    #[must_use]
    pub fn mul(&self, o: &Nat) -> Nat {
        if self.is_zero() || o.is_zero() {
            return Nat::zero();
        }
        let mut out = vec![0u64; self.0.len() + o.0.len()];
        for (i, &x) in self.0.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &y) in o.0.iter().enumerate() {
                let t = u128::from(x) * u128::from(y) + u128::from(out[i + j]) + carry;
                out[i + j] = t as u64;
                carry = t >> 64;
            }
            out[i + o.0.len()] = carry as u64;
        }
        let mut n = Nat(out);
        n.trim();
        n
    }

    /// `self * m` for a small factor.
    #[must_use]
    pub fn mul_small(&self, m: u64) -> Nat {
        self.mul(&Nat::from_limbs(&[m]))
    }

    /// `(floor(self / d), self mod d)` for `d > 0`, by shift and subtract: for quotients of a
    /// few dozen bits.
    #[must_use]
    pub fn divrem(&self, d: &Nat) -> (Nat, Nat) {
        debug_assert!(!d.is_zero());
        if *self < *d {
            return (Nat::zero(), self.clone());
        }
        let shift = self.bits() - d.bits();
        let mut r = self.clone();
        let mut q = Nat::zero();
        for i in (0..=shift).rev() {
            let t = d.shl(i);
            if r >= t {
                r = r.sub(&t);
                q = q.add(&Nat::from_limbs(&[1]).shl(i));
            }
        }
        (q, r)
    }

    /// `floor(sqrt(self))`, digit by digit.
    #[must_use]
    pub fn isqrt(&self) -> Nat {
        if self.is_zero() {
            return Nat::zero();
        }
        let mut x = self.clone();
        let mut r = Nat::zero();
        let mut bit_pos = (self.bits() - 1) & !1;
        loop {
            let bit = Nat::from_limbs(&[1]).shl(bit_pos);
            let t = r.add(&bit);
            if x >= t {
                x = x.sub(&t);
                r = r.shr(1).add(&bit);
            } else {
                r = r.shr(1);
            }
            if bit_pos < 2 {
                break;
            }
            bit_pos -= 2;
        }
        r
    }
}

impl PartialOrd for Nat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Nat {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0
            .len()
            .cmp(&other.0.len())
            .then_with(|| self.0.iter().rev().cmp(other.0.iter().rev()))
    }
}

/// A signed integer: a sign and a magnitude (zero is never negative).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Int {
    /// Whether it is below zero.
    pub negative: bool,
    /// Its magnitude.
    pub magnitude: Nat,
}

impl Int {
    /// From a sign and a magnitude.
    #[must_use]
    pub fn new(negative: bool, magnitude: Nat) -> Int {
        let negative = negative && !magnitude.is_zero();
        Int {
            negative,
            magnitude,
        }
    }

    /// From an `i128`.
    #[must_use]
    pub fn from_i128(v: i128) -> Int {
        Int::new(v < 0, Nat::from_u128(v.unsigned_abs()))
    }

    /// Whether this is zero.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.magnitude.is_zero()
    }

    /// `self + o`.
    #[must_use]
    pub fn add(&self, o: &Int) -> Int {
        if self.negative == o.negative {
            return Int::new(self.negative, self.magnitude.add(&o.magnitude));
        }
        match self.magnitude.cmp(&o.magnitude) {
            Ordering::Less => Int::new(o.negative, o.magnitude.sub(&self.magnitude)),
            _ => Int::new(self.negative, self.magnitude.sub(&o.magnitude)),
        }
    }

    /// `-self`.
    #[must_use]
    pub fn neg(&self) -> Int {
        Int::new(!self.negative, self.magnitude.clone())
    }

    /// `self - o`.
    #[must_use]
    pub fn sub(&self, o: &Int) -> Int {
        self.add(&o.neg())
    }

    /// `self * o`.
    #[must_use]
    pub fn mul(&self, o: &Int) -> Int {
        Int::new(
            self.negative != o.negative,
            self.magnitude.mul(&o.magnitude),
        )
    }

    /// `self * m` for a small signed factor.
    #[must_use]
    pub fn mul_small(&self, m: i64) -> Int {
        Int::new(
            self.negative != (m < 0),
            self.magnitude.mul_small(m.unsigned_abs()),
        )
    }
}

/// `2^e` as an `f64`, exactly, for `e` in the normal range.
fn pow2(e: i64) -> f64 {
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// The `f64` nearest `num / (den · 2^scale)` (ties to even), `den > 0`: one rounding of an
/// exact ratio. `None` where the result is not a normal `f64` (zero is returned as zero).
#[must_use]
pub fn ratio_to_f64(num: &Int, den: &Nat, scale: i64) -> Option<f64> {
    if num.is_zero() {
        return Some(0.0);
    }
    if den.is_zero() {
        return None;
    }
    let p = &num.magnitude;
    // s makes p·2^s / den lie in [2^54, 2^56).
    let s = 55 - (p.bits() as i64 - den.bits() as i64);
    let (pp, dd) = if s >= 0 {
        (p.shl(s as u64), den.clone())
    } else {
        (p.clone(), den.shl((-s) as u64))
    };
    let (q, r) = pp.divrem(&dd);
    let qb = q.bits();
    let extra = qb - 53;
    let mut mant = q.shr(extra).low_u128() as u64;
    let half = q.bit(extra - 1);
    let sticky = q.any_below(extra - 1) || !r.is_zero();
    if half && (sticky || mant & 1 == 1) {
        mant += 1;
    }
    // value = mant · 2^(extra - s - scale)
    let e = extra as i64 - s - scale;
    let top = e + 52 + i64::from(mant == 1u64 << 53);
    if !(-1022..=1023).contains(&top) {
        return None;
    }
    // mant ≤ 2^53 is exact in f64, and the product by a power of two is exact in range: split
    // the power so neither factor leaves the normal range.
    let (e1, e2) = (e / 2, e - e / 2);
    let v = (mant as f64) * pow2(e1) * pow2(e2);
    Some(if num.negative { -v } else { v })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn ratio_rounds_to_nearest_even() {
        let one = Nat::from_limbs(&[1]);
        assert_eq!(
            ratio_to_f64(&Int::from_i128(1), &Nat::from_limbs(&[3]), 0),
            Some(1.0 / 3.0)
        );
        assert_eq!(
            ratio_to_f64(&Int::from_i128(-2), &Nat::from_limbs(&[3]), 0),
            Some(-2.0 / 3.0)
        );
        assert_eq!(ratio_to_f64(&Int::from_i128(7), &one, 2), Some(1.75));
        // 2^53 + 1 ties to 2^53; 2^53 + 3 ties to 2^53 + 4.
        let t = (1i128 << 53) + 1;
        assert_eq!(
            ratio_to_f64(&Int::from_i128(t), &one, 0),
            Some(9007199254740992.0)
        );
        let t = (1i128 << 53) + 3;
        assert_eq!(
            ratio_to_f64(&Int::from_i128(t), &one, 0),
            Some(9007199254740996.0)
        );
        for (a, b) in [(10i128, 7u64), (123456789, 1000), (1, 10), (22, 7)] {
            let r = ratio_to_f64(&Int::from_i128(a), &Nat::from_limbs(&[b]), 0).unwrap();
            assert_eq!(r, a as f64 / b as f64);
        }
    }

    #[test]
    fn isqrt_is_floor() {
        for v in [
            0u128,
            1,
            2,
            3,
            4,
            15,
            16,
            17,
            1 << 100,
            (1 << 100) - 1,
            u128::MAX,
        ] {
            let r = Nat::from_u128(v).isqrt().low_u128();
            assert!(
                r * r <= v && (r + 1).checked_mul(r + 1).is_none_or(|x| x > v),
                "{v}"
            );
        }
    }
}
