//! Fixed-width two's complement integers for the exact sums of a measure: `N` 64-bit limbs on
//! the stack, no allocation. Every operation wraps modulo `2^(64N)`; the caller picks `N` from a
//! bit budget that no exact term or sum reaches, so nothing wraps in practice and the result is
//! the exact integer.
// Limb loops index below N, bounded by construction.
#![allow(clippy::indexing_slicing, clippy::needless_range_loop)]

use crate::int::{Int, Nat};

/// A signed integer of `64·N` bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Wide<const N: usize>(pub [u64; N]);

impl<const N: usize> Wide<N> {
    /// Zero.
    pub const ZERO: Self = Wide([0; N]);

    /// From an `i128`, sign extended.
    #[must_use]
    pub fn from_i128(v: i128) -> Self {
        let mut l = [if v < 0 { u64::MAX } else { 0 }; N];
        l[0] = v as u64;
        if N > 1 {
            l[1] = (v >> 64) as u64;
        }
        Wide(l)
    }

    /// Whether it is below zero.
    #[must_use]
    pub fn is_negative(&self) -> bool {
        self.0[N - 1] >> 63 == 1
    }

    /// `self + o`.
    #[must_use]
    #[inline]
    pub fn add(&self, o: &Self) -> Self {
        let mut r = [0u64; N];
        let mut carry = false;
        for i in 0..N {
            let (s1, c1) = self.0[i].overflowing_add(o.0[i]);
            let (s2, c2) = s1.overflowing_add(u64::from(carry));
            r[i] = s2;
            carry = c1 || c2;
        }
        Wide(r)
    }

    /// `-self`.
    #[must_use]
    #[inline]
    pub fn neg(&self) -> Self {
        let mut r = [0u64; N];
        let mut carry = true;
        for i in 0..N {
            let (s, c) = (!self.0[i]).overflowing_add(u64::from(carry));
            r[i] = s;
            carry = c;
        }
        Wide(r)
    }

    /// `self - o`.
    #[must_use]
    #[inline]
    pub fn sub(&self, o: &Self) -> Self {
        self.add(&o.neg())
    }

    fn magnitude(&self) -> ([u64; N], bool) {
        if self.is_negative() {
            (self.neg().0, true)
        } else {
            (self.0, false)
        }
    }

    fn used(l: &[u64; N]) -> usize {
        l.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1)
    }

    /// `self * o`: sign and magnitude, schoolbook over the limbs in use.
    #[must_use]
    #[inline]
    pub fn mul(&self, o: &Self) -> Self {
        let (a, na) = self.magnitude();
        let (b, nb) = o.magnitude();
        let (la, lb) = (Self::used(&a), Self::used(&b));
        let mut r = [0u64; N];
        for i in 0..la {
            let mut carry = 0u128;
            let x = u128::from(a[i]);
            for j in 0..lb.min(N - i) {
                let t = x * u128::from(b[j]) + u128::from(r[i + j]) + carry;
                r[i + j] = t as u64;
                carry = t >> 64;
            }
            if i + lb < N {
                r[i + lb] = carry as u64;
            }
        }
        let w = Wide(r);
        if na == nb { w } else { w.neg() }
    }

    /// The exact value.
    #[must_use]
    pub fn to_int(&self) -> Int {
        let (m, neg) = self.magnitude();
        Int::new(neg, Nat::from_limbs(&m))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn products_and_sums_are_exact() {
        let a = Wide::<4>::from_i128(-(1i128 << 100) + 12345);
        let b = Wide::<4>::from_i128((1i128 << 90) - 7);
        let p = a.mul(&b);
        let exact = Int::from_i128(-(1i128 << 100) + 12345).mul(&Int::from_i128((1i128 << 90) - 7));
        assert_eq!(p.to_int(), exact);
        assert_eq!(p.add(&p.neg()), Wide::ZERO);
        assert_eq!(a.sub(&a), Wide::ZERO);
    }
}
