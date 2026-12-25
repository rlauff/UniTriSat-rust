//! Exact integers shared by the lattice computations.

use rug::Integer;
use std::cmp::Ordering;

/// A value does not fit the lane's integers.
#[derive(Debug)]
pub(super) struct Overflow;

/// Exact integers: checked `i64` or `i128`, or `rug` integers, which do not overflow.
pub(super) trait Ring: Clone + Send + Sync {
    fn from_i64(value: i64) -> Self;
    fn from_u64(value: u64) -> Result<Self, Overflow>;
    /// Whether this is 1 or -1.
    fn is_unit(&self) -> bool;
    fn sign(&self) -> Ordering;
    fn add(&self, other: &Self) -> Result<Self, Overflow>;
    fn sub(&self, other: &Self) -> Result<Self, Overflow>;
    fn mul(&self, other: &Self) -> Result<Self, Overflow>;
    /// Division that is known to be exact; `Overflow` for a zero divisor.
    fn div_exact(&self, other: &Self) -> Result<Self, Overflow>;
    fn neg(&self) -> Result<Self, Overflow>;
}

/// Checked machine integers.
macro_rules! machine {
    ($integer:ty) => {
        impl Ring for $integer {
            #[inline]
            fn from_i64(value: i64) -> Self {
                Self::from(value)
            }
            #[inline]
            fn from_u64(value: u64) -> Result<Self, Overflow> {
                Self::try_from(value).map_err(|_| Overflow)
            }
            #[inline]
            fn is_unit(&self) -> bool {
                self.unsigned_abs() == 1
            }
            #[inline]
            fn sign(&self) -> Ordering {
                self.cmp(&0)
            }
            #[inline]
            fn add(&self, other: &Self) -> Result<Self, Overflow> {
                self.checked_add(*other).ok_or(Overflow)
            }
            #[inline]
            fn sub(&self, other: &Self) -> Result<Self, Overflow> {
                self.checked_sub(*other).ok_or(Overflow)
            }
            #[inline]
            fn mul(&self, other: &Self) -> Result<Self, Overflow> {
                self.checked_mul(*other).ok_or(Overflow)
            }
            #[inline]
            fn div_exact(&self, other: &Self) -> Result<Self, Overflow> {
                self.checked_div(*other).ok_or(Overflow)
            }
            #[inline]
            fn neg(&self) -> Result<Self, Overflow> {
                self.checked_neg().ok_or(Overflow)
            }
        }
    };
}

machine!(i64);
machine!(i128);

#[allow(
    clippy::arithmetic_side_effects,
    reason = "rug integers cannot overflow; the divisor is checked to be nonzero"
)]
impl Ring for Integer {
    fn from_i64(value: i64) -> Self {
        Self::from(value)
    }
    fn from_u64(value: u64) -> Result<Self, Overflow> {
        Ok(Self::from(value))
    }
    fn is_unit(&self) -> bool {
        *self == 1 || *self == -1
    }
    fn sign(&self) -> Ordering {
        self.cmp0()
    }
    fn add(&self, other: &Self) -> Result<Self, Overflow> {
        Ok(Self::from(self + other))
    }
    fn sub(&self, other: &Self) -> Result<Self, Overflow> {
        Ok(Self::from(self - other))
    }
    fn mul(&self, other: &Self) -> Result<Self, Overflow> {
        Ok(Self::from(self * other))
    }
    fn div_exact(&self, other: &Self) -> Result<Self, Overflow> {
        if other.cmp0() == Ordering::Equal {
            return Err(Overflow);
        }
        Ok(Self::from(self.div_exact_ref(other)))
    }
    fn neg(&self) -> Result<Self, Overflow> {
        Ok(Self::from(-self))
    }
}
