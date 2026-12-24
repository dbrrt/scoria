//! Gamma, its logarithm and sign, and factorials.

use crate::coefficients::{FACTORIAL, GAMMA_1_2, LGAMMA_1_2, LGAMMA_2_3, LGAMMA_HALF_1};
use crate::util::{fitted, is_gamma_pole, sin_pi, stirling_correction};
use scoria_core::Real;
use std::f64::consts::PI;

const SQRT_2PI: f64 = 2.506_628_274_631_000_7;
pub(crate) const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_7;

/// Above this magnitude the Stirling series is used.
const STIRLING_MIN: f64 = 20.0;

/// Returns `(p, q)` with gamma(x) = p * p * q, for x >= 10. Splitting the power
/// keeps intermediate results finite wherever gamma(x) is.
pub(crate) fn stirling_factors(x: f64) -> (f64, f64) {
    let p = x.powf((x - 0.5) / 2.0);
    (p, SQRT_2PI * (-x).exp() * stirling_correction(x).exp())
}

/// factor(1) * ... * factor(n). Odd and even factors are multiplied
/// separately, so that the processor can work on both at the same time.
fn product(n: u32, factor: impl Fn(u32) -> f64) -> f64 {
    let (mut odd, mut even) = (1.0, 1.0);
    for i in 1..=n / 2 {
        odd *= factor(2 * i - 1);
        even *= factor(2 * i);
    }
    if n % 2 == 1 {
        odd *= factor(n);
    }
    odd * even
}

/// gamma(x) for 1 <= x < 20.
fn gamma_moderate(x: f64) -> f64 {
    const LANES: usize = 6;
    // (x - 1) (x - 2) ... down to a factor in [1, 2). The remaining factors are
    // replaced by 1, so that there is no branch to mispredict.
    let mut lanes = [1.0; LANES];
    for row in 0..3 {
        for (i, lane) in lanes.iter_mut().enumerate() {
            let factor = x - (row * LANES + i + 1) as f64;
            *lane *= if factor > 1.0 { factor } else { 1.0 };
        }
    }
    let [a, b, c, d, e, f] = lanes;
    // The conversion truncates. The subtraction is exact.
    let base = x - (x as i64 - 1) as f64;
    fitted(&GAMMA_1_2, 1.0, 2.0, base) * (((a * b) * (c * d)) * (e * f))
}

pub(crate) fn gamma_f64(x: f64) -> f64 {
    if x == 0.0 {
        return f64::INFINITY.copysign(x);
    }
    if x.is_nan() || x == f64::NEG_INFINITY || is_gamma_pole(x) {
        return f64::NAN;
    }
    if x > 172.0 {
        return f64::INFINITY;
    }
    if x >= 1.0 && x == x as i64 as f64 {
        return FACTORIAL.get(x as usize - 1).copied().unwrap_or(f64::INFINITY);
    }
    if (1.0..STIRLING_MIN).contains(&x) {
        return gamma_moderate(x);
    }
    if x >= STIRLING_MIN {
        let (p, q) = stirling_factors(x);
        return p * q * p;
    }
    if x > -STIRLING_MIN {
        // Recurrence to [1, 2]. Each factor is formed from x directly, so
        // rounding errors do not build up in the argument.
        let shift = x.floor() - 1.0;
        let base = fitted(&GAMMA_1_2, 1.0, 2.0, x - shift);
        let steps = shift.abs() as u32;
        // Divide by x last: it may be tiny, and then the result is large.
        return base / product(steps - 1, |i| x + f64::from(i)) / x;
    }
    // Reflection written with |x| so that no argument is rounded:
    // gamma(-z) = -pi / (z sin(pi z) gamma(z)). DLMF 5.5.3.
    let z = -x;
    let (p, q) = stirling_factors(z);
    -PI / (z * sin_pi(z)) / p / q / p
}

pub(crate) fn gammaln_f64(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return f64::NAN;
    }
    if is_gamma_pole(x) || x == f64::INFINITY {
        return f64::INFINITY;
    }
    if x < 0.0 {
        let z = -x;
        return if z <= 0.5 {
            gammaln_f64(1.0 + x) - z.ln()
        } else if z < STIRLING_MIN {
            gamma_f64(x).abs().ln()
        } else {
            (PI / (z * sin_pi(z).abs())).ln() - gammaln_f64(z)
        };
    }
    // The fits exclude the factors that vanish at 1 and 2, which preserves
    // relative accuracy next to those zeros.
    let near_zeros = |c: &[f64], lo, hi| (x - 1.0) * (x - 2.0) * fitted(c, lo, hi, x);
    if x < 0.5 {
        gammaln_f64(1.0 + x) - x.ln()
    } else if x < 1.0 {
        near_zeros(&LGAMMA_HALF_1, 0.5, 1.0)
    } else if x < 2.0 {
        near_zeros(&LGAMMA_1_2, 1.0, 2.0)
    } else if x < 3.0 {
        near_zeros(&LGAMMA_2_3, 2.0, 3.0)
    } else if x < STIRLING_MIN {
        gamma_f64(x).ln()
    } else {
        // Factored so that x ln x does not overflow before the result does.
        x * (x.ln() - 1.0) - 0.5 * x.ln() + LN_SQRT_2PI + stirling_correction(x)
    }
}

/// ln(gamma(1 + a)) for 0 <= a <= 1, with relative accuracy for tiny a.
pub(crate) fn gammaln_1p(a: f64) -> f64 {
    a * (a - 1.0) * fitted(&LGAMMA_1_2, 1.0, 2.0, 1.0 + a)
}

pub(crate) fn gammasgn_f64(x: f64) -> f64 {
    if x == 0.0 {
        1.0_f64.copysign(x)
    } else if x > 0.0 {
        1.0
    } else if x.is_nan() || x == f64::NEG_INFINITY || is_gamma_pole(x) {
        f64::NAN
    } else if x as i64 & 1 == 0 {
        // Truncation is the floor plus 1. Large x are poles, so x fits.
        -1.0
    } else {
        1.0
    }
}

/// The gamma function, Γ(x) = ∫₀^∞ tˣ⁻¹ e⁻ᵗ dt, continued to negative x.
///
/// - **Special values**: Γ(+0) = ∞ and Γ(−0) = −∞. The result is NaN at
///   negative integers and −∞. In `f64` it overflows to ∞ above about 171.62.
/// - **Tested accuracy**: 1e-14 for −20 < x ≤ 100; 1e-12 for −170 < x < 171.6.
/// - **Method**: Chebyshev fit with recurrence, the Stirling series and
///   reflection (DLMF 5.5.1, 5.5.3, 5.11.3).
///
/// ```
/// use scoria_special::gamma;
///
/// assert!((gamma(0.5_f64) - std::f64::consts::PI.sqrt()).abs() < 1e-14);
/// ```
pub fn gamma<T: Real>(x: T) -> T {
    T::from_f64(gamma_f64(x.to_f64()))
}

/// The natural logarithm of |Γ(x)|. It stays finite where [`gamma`] overflows.
///
/// Combine it with [`gammasgn`] to recover Γ(x) for negative x.
///
/// - **Special values**: ∞ at zero and negative integers. `gammaln(-∞)` is NaN;
///   SciPy returns −∞.
/// - **Tested accuracy**: 1e-14 for 0.01 ≤ x ≤ 1e6; 1e-12 for
///   1e-300 ≤ x ≤ 1e15 and −100 < x < 0.
/// - **Method**: Chebyshev fits that factor out the zeros at 1 and 2, the
///   Stirling series and reflection (DLMF 5.5.3, 5.11.1).
///
/// ```
/// use scoria_special::gammaln;
///
/// assert!((gammaln(1000.0_f64) - 5905.220423209181).abs() < 1e-10);
/// ```
pub fn gammaln<T: Real>(x: T) -> T {
    T::from_f64(gammaln_f64(x.to_f64()))
}

/// The principal branch of ln Γ(x) for real x.
///
/// - **Special values**: ∞ at zero. NaN for x < 0, where the principal branch
///   is complex; [`gammaln`] gives its real part.
/// - **Tested accuracy**: 1e-14 for 0.01 ≤ x ≤ 1e6; 1e-12 for
///   1e-300 ≤ x ≤ 1e15.
/// - **Method**: as [`gammaln`].
///
/// ```
/// use scoria_special::loggamma;
///
/// assert!((loggamma(3.0_f64) - 2.0_f64.ln()).abs() < 1e-15);
/// assert!(loggamma(-0.5_f64).is_nan());
/// ```
pub fn loggamma<T: Real>(x: T) -> T {
    let x = x.to_f64();
    T::from_f64(if x < 0.0 { f64::NAN } else { gammaln_f64(x) })
}

/// The sign of Γ(x): 1 or −1.
///
/// - **Special values**: the sign of the zero at ±0; NaN at negative integers
///   and −∞.
/// - **Tested accuracy**: exact.
/// - **Method**: parity of ⌊x⌋.
///
/// ```
/// use scoria_special::{gamma, gammaln, gammasgn};
///
/// let x = -0.5_f64;
/// assert!((gammasgn(x) * gammaln(x).exp() - gamma(x)).abs() < 1e-14);
/// ```
pub fn gammasgn<T: Real>(x: T) -> T {
    T::from_f64(gammasgn_f64(x.to_f64()))
}

/// The factorial n! = Γ(n + 1), as a floating-point number.
///
/// - **Special values**: ∞ on overflow: n > 170 for `f64` and n > 34 for
///   `f32`.
/// - **Tested accuracy**: correctly rounded in `f64`.
/// - **Method**: table lookup.
/// - **Difference from SciPy**: SciPy returns 0 for negative n, which `u32`
///   cannot express.
///
/// ```
/// use scoria_special::factorial;
///
/// assert_eq!(factorial::<f64>(5), 120.0);
/// ```
pub fn factorial<T: Real>(n: u32) -> T {
    T::from_f64(FACTORIAL.get(n as usize).copied().unwrap_or(f64::INFINITY))
}
