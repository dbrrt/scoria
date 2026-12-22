//! Error functions and their inverses.

use crate::coefficients::{
    ERF_0_1, ERFCINV_0, ERFCINV_1, ERFCINV_2, ERFCINV_3, ERFCX_1_2, ERFCX_2_4, ERFCX_4_8,
    ERFCX_HALF_1, ERFCX_TAIL, ERFINV_CENTER,
};
use crate::util::chebyshev;
use scoria_core::Real;

/// exp(sign x^2). Splitting x keeps the rounding error of x^2, which exp would
/// amplify. For |x| < 2^500.
fn exp_square(x: f64, sign: f64) -> f64 {
    let high = f64::from_bits(x.to_bits() & 0xffff_ffff_f800_0000);
    (sign * high * high).exp() * (sign * (x - high) * (x + high)).exp()
}

/// erfcx for x >= 0.5.
fn erfcx_positive(x: f64) -> f64 {
    if x < 1.0 {
        chebyshev(&ERFCX_HALF_1, 0.5, 1.0, x)
    } else if x < 2.0 {
        chebyshev(&ERFCX_1_2, 1.0, 2.0, x)
    } else if x < 4.0 {
        chebyshev(&ERFCX_2_4, 2.0, 4.0, x)
    } else if x < 8.0 {
        chebyshev(&ERFCX_4_8, 4.0, 8.0, x)
    } else {
        let z = 1.0 / x;
        chebyshev(&ERFCX_TAIL, 0.0, 1.0 / 64.0, z * z) * z
    }
}

pub(crate) fn erf_f64(x: f64) -> f64 {
    if x.abs() < 1.0 {
        x * chebyshev(&ERF_0_1, 0.0, 1.0, x * x)
    } else {
        (1.0 - erfc_f64(x.abs())).copysign(x)
    }
}

pub(crate) fn erfc_f64(x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if x < 0.5 {
        if x > -1.0 { 1.0 - erf_f64(x) } else { 2.0 - erfc_f64(-x) }
    } else if x > 30.0 {
        0.0
    } else {
        exp_square(x, -1.0) * erfcx_positive(x)
    }
}

pub(crate) fn erfcx_f64(x: f64) -> f64 {
    if x.is_nan() || x >= 0.5 {
        erfcx_positive(x)
    } else if x > -1.0 {
        exp_square(x, 1.0) * erfc_f64(x)
    } else if x < -30.0 {
        f64::INFINITY
    } else {
        2.0 * exp_square(x, 1.0) - erfcx_positive(-x)
    }
}

/// erfinv for |p| <= 1/2.
fn erfinv_center(p: f64) -> f64 {
    p * chebyshev(&ERFINV_CENTER, 0.0, 0.25, p * p)
}

pub(crate) fn erfinv_f64(p: f64) -> f64 {
    if p.abs() <= 0.5 {
        erfinv_center(p)
    } else {
        // The subtraction is exact. Outside [-1, 1] it gives a negative
        // argument, and so NaN.
        erfcinv_f64(1.0 - p.abs()).copysign(p)
    }
}

pub(crate) fn erfcinv_f64(q: f64) -> f64 {
    if q.is_nan() || !(0.0..=2.0).contains(&q) {
        return f64::NAN;
    }
    if q == 0.0 {
        return f64::INFINITY;
    }
    if (0.5..=1.5).contains(&q) {
        return erfinv_center(1.0 - q);
    }
    if q > 1.0 {
        return -erfcinv_f64(2.0 - q);
    }
    let s = (-q.ln()).sqrt();
    if s < 1.6 {
        chebyshev(&ERFCINV_0, 0.8, 1.6, s)
    } else if s < 3.2 {
        chebyshev(&ERFCINV_1, 1.6, 3.2, s)
    } else if s < 8.0 {
        chebyshev(&ERFCINV_2, 3.2, 8.0, s)
    } else {
        chebyshev(&ERFCINV_3, 8.0, 28.0, s)
    }
}

/// The error function erf(x) = 2/√π ∫₀ˣ e^(−t²) dt.
///
/// - **Special values**: ±1 at ±∞.
/// - **Tested accuracy**: 1e-14 for |x| ≤ 6; 1e-13 for tiny x.
/// - **Method**: Chebyshev fit for |x| < 1, otherwise 1 − [`erfc`]
///   (DLMF 7.2.1, 7.2.2).
///
/// ```
/// use scoria_special::erf;
///
/// assert!((erf(1.0_f64) - 0.8427007929497149).abs() < 1e-15);
/// ```
pub fn erf<T: Real>(x: T) -> T {
    T::from_f64(erf_f64(x.to_f64()))
}

/// The complementary error function erfc(x) = 1 − erf(x), accurate in the tail.
///
/// - **Special values**: 0 at ∞ and 2 at −∞. In `f64` it underflows to 0 above
///   about 27.2.
/// - **Tested accuracy**: 1e-14 for −6 ≤ x ≤ 20; 1e-13 up to 26.5.
/// - **Method**: e^(−x²) times a Chebyshev fit of [`erfcx`] (DLMF 7.2.2).
///
/// ```
/// use scoria_special::erfc;
///
/// // The normal survival function at 10 standard deviations.
/// let p = 0.5 * erfc(10.0 / 2.0_f64.sqrt());
/// assert!((p / 7.61985302416e-24 - 1.0).abs() < 1e-11);
/// ```
pub fn erfc<T: Real>(x: T) -> T {
    T::from_f64(erfc_f64(x.to_f64()))
}

/// The scaled complementary error function e^(x²) erfc(x). It stays finite and
/// nonzero where [`erfc`] underflows.
///
/// - **Special values**: 0 at ∞. In `f64` it overflows to ∞ below about −26.6.
/// - **Tested accuracy**: 1e-14 for −5 ≤ x ≤ 1e3; 1e-13 for −26 ≤ x ≤ 1e300.
/// - **Method**: Chebyshev fits, in 1/x² for large x (DLMF 7.2.2, 7.12.1).
///
/// ```
/// use scoria_special::erfcx;
///
/// assert!((erfcx(50.0_f64) - 0.011281536265323772).abs() < 1e-16);
/// ```
pub fn erfcx<T: Real>(x: T) -> T {
    T::from_f64(erfcx_f64(x.to_f64()))
}

/// The inverse of [`erf`].
///
/// - **Special values**: ±∞ at ±1; NaN outside \[−1, 1\].
/// - **Tested accuracy**: 1e-14 for |p| ≤ 1 − 1e-6; 1e-13 for |p| < 1.
/// - **Method**: Chebyshev fits, in √(−ln(1 − |p|)) for |p| > 1/2.
///
/// ```
/// use scoria_special::{erf, erfinv};
///
/// assert!((erf(erfinv(0.3_f64)) - 0.3).abs() < 1e-15);
/// ```
pub fn erfinv<T: Real>(p: T) -> T {
    T::from_f64(erfinv_f64(p.to_f64()))
}

/// The inverse of [`erfc`]. It resolves tail probabilities that are too close
/// to the end for [`erfinv`].
///
/// - **Special values**: ∞ at 0 and −∞ at 2; NaN outside \[0, 2\].
/// - **Tested accuracy**: 1e-14 for 1e-10 ≤ q ≤ 2 − 1e-10; 1e-13 for
///   1e-307 ≤ q < 2.
/// - **Method**: as [`erfinv`].
///
/// ```
/// use scoria_special::erfcinv;
///
/// // The normal quantile for an upper tail of 2.5%.
/// let z = 2.0_f64.sqrt() * erfcinv(2.0 * 0.025);
/// assert!((z - 1.959963984540054).abs() < 1e-14);
/// ```
pub fn erfcinv<T: Real>(q: T) -> T {
    T::from_f64(erfcinv_f64(q.to_f64()))
}
