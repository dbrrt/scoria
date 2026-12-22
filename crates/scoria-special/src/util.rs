//! Numerical helpers shared by the kernels.

use crate::coefficients::{GAUSS_NODES, GAUSS_WEIGHTS};
use std::f64::consts::PI;

/// Evaluates a Chebyshev series fitted on `[lo, hi]` by Clenshaw recurrence.
pub(crate) fn chebyshev(coefficients: &[f64], lo: f64, hi: f64, x: f64) -> f64 {
    let t = ((x - lo) - (hi - x)) / (hi - lo);
    let (mut b1, mut b2) = (0.0, 0.0);
    for &c in coefficients[1..].iter().rev() {
        (b1, b2) = (2.0 * t * b1 - b2 + c, b1);
    }
    t * b1 - b2 + coefficients[0]
}

/// sin(pi x) for finite x. The argument reduction is exact.
pub(crate) fn sin_pi(x: f64) -> f64 {
    let x = x % 2.0;
    let nearest = x.round();
    let s = (PI * (x - nearest)).sin();
    if nearest.abs() == 1.0 { -s } else { s }
}

/// cot(pi x) for finite x. The argument reduction is exact.
pub(crate) fn cot_pi(x: f64) -> f64 {
    1.0 / (PI * (x - x.round())).tan()
}

/// Whether x is a pole of gamma: zero or a negative integer.
pub(crate) fn is_gamma_pole(x: f64) -> bool {
    x <= 0.0 && x.is_finite() && x == x.floor()
}

/// B(2k) / (2k (2k - 1)) for k = 1..=8.
const STIRLING: [f64; 8] = [
    1.0 / 12.0,
    -1.0 / 360.0,
    1.0 / 1260.0,
    -1.0 / 1680.0,
    1.0 / 1188.0,
    -691.0 / 360_360.0,
    1.0 / 156.0,
    -3617.0 / 122_400.0,
];

/// Stirling series remainder: ln(gamma(x)) - ((x - 1/2) ln x - x + ln(2 pi) / 2).
///
/// For x >= 10 the truncation error is below 1e-17. Source: DLMF 5.11.1.
pub(crate) fn stirling_correction(x: f64) -> f64 {
    let z = 1.0 / x;
    let z2 = z * z;
    STIRLING.iter().rev().fold(0.0, |sum, c| sum * z2 + c) * z
}

/// stirling_correction(b) - stirling_correction(a + b) for a > 0 and b >= 10,
/// with relative accuracy for tiny a.
pub(crate) fn stirling_difference(a: f64, b: f64) -> f64 {
    let (z1, z2) = (1.0 / b, 1.0 / (a + b));
    // difference = z1^m - z2^m and power = z2^m for m = 1, 3, 5, ...
    let mut difference = (a * z1) * z2;
    let mut power = z2;
    let squares = difference * (z1 + z2);
    let mut sum = 0.0;
    for c in STIRLING {
        sum += c * difference;
        difference = z1 * z1 * difference + power * squares;
        power *= z2 * z2;
    }
    sum
}

/// ln(1 + u) - u for u > -1, without cancellation near 0.
pub(crate) fn ln_1p_minus(u: f64) -> f64 {
    if !(-0.5..=1.0).contains(&u) {
        return u.ln_1p() - u;
    }
    // ln(1 + u) = 2 atanh(s) and 2s - u = -u s, where |s| <= 1/3.
    let s = u / (2.0 + u);
    let s2 = s * s;
    let series = (1..18).rev().fold(0.0, |sum, k| sum * s2 + 1.0 / f64::from(2 * k + 1));
    2.0 * s * s2 * series - u * s
}

/// Integral of exp(-h(v)) from 0 to `end`, where h is convex, h(0) = 0, and h
/// has the given slope >= 0 and curvature > 0 at 0.
///
/// This gives the tail of a density relative to its value at the cut. The
/// integrand is smooth on the scale of the range where h < 40, so four panels
/// of a 16-point Gauss-Legendre rule reach rounding accuracy.
pub(crate) fn tail_integral(h: impl Fn(f64) -> f64, slope: f64, curvature: f64, end: f64) -> f64 {
    const NEGLIGIBLE: f64 = 40.0;
    const PANELS: u32 = 4;
    let root = slope.hypot((2.0 * NEGLIGIBLE * curvature).sqrt());
    let mut range = (2.0 * NEGLIGIBLE / (slope + root)).min(end);
    // h may grow more slowly than its quadratic model, but only by a little.
    for _ in 0..32 {
        if range >= end || h(range) >= NEGLIGIBLE {
            break;
        }
        range = (1.25 * range).min(end);
    }
    let half = range / f64::from(2 * PANELS);
    let mut sum = 0.0;
    for panel in 0..PANELS {
        let center = f64::from(2 * panel + 1) * half;
        for (node, weight) in GAUSS_NODES.iter().zip(GAUSS_WEIGHTS) {
            let step = half * node;
            sum += weight * ((-h(center - step)).exp() + (-h(center + step)).exp());
        }
    }
    sum * half
}

/// Evaluates b0 + a1 / (b1 + a2 / (b2 + ...)) by the modified Lentz method
/// (DLMF 3.10). `term(n)` returns (a_n, b_n) for n >= 1.
pub(crate) fn continued_fraction(b0: f64, mut term: impl FnMut(f64) -> (f64, f64)) -> f64 {
    const TINY: f64 = 1e-300;
    const MAX_TERMS: u32 = 5_000;
    let nonzero = |x: f64| if x.abs() < TINY { TINY } else { x };
    let mut value = nonzero(b0);
    let (mut c, mut d) = (value, 0.0);
    for n in 1..=MAX_TERMS {
        let (a, b) = term(f64::from(n));
        d = 1.0 / nonzero(b + a * d);
        c = nonzero(b + a / c);
        let factor = c * d;
        value *= factor;
        if (factor - 1.0).abs() < 1e-16 {
            break;
        }
    }
    value
}

/// Finds a positive root by Newton steps on ln x inside a shrinking bracket.
///
/// `step(x)` returns the Newton step in ln x: positive if the root lies above
/// x, or infinite if only the direction is known. A step below `converged`
/// ends the search after it is applied, since convergence is quadratic.
pub(crate) fn solve_log_newton(start: f64, converged: f64, step: impl Fn(f64) -> f64) -> f64 {
    const MAX_STEPS: u32 = 200;
    let (mut low, mut high) = (0.0_f64, f64::INFINITY);
    let mut x = start.clamp(f64::MIN_POSITIVE, f64::MAX);
    for _ in 0..MAX_STEPS {
        let delta = step(x);
        if delta.is_nan() || delta == 0.0 {
            break;
        }
        if delta.abs() <= converged {
            return x * (1.0 + delta);
        }
        if delta > 0.0 {
            low = x
        } else {
            high = x
        }
        let newton = x * delta.exp();
        x = if newton > low && newton < high && delta.is_finite() {
            newton
        } else if low > 0.0 && high.is_finite() {
            low.sqrt() * high.sqrt()
        } else if high.is_finite() {
            high / 16.0
        } else {
            low * 16.0
        };
        if x <= low || x >= high {
            break;
        }
    }
    x
}

/// Standard normal quantile for the lower tail p = 1 - q, from whichever tail
/// is smaller. Used for starting values.
pub(crate) fn normal_quantile(p: f64, q: f64) -> f64 {
    use crate::erf::erfcinv_f64;
    use std::f64::consts::SQRT_2;
    if p < q { -SQRT_2 * erfcinv_f64(2.0 * p) } else { SQRT_2 * erfcinv_f64(2.0 * q) }
}

/// ln(p) where p + q = 1 and the smaller of the two is exact.
pub(crate) fn ln_from_pair(p: f64, q: f64) -> f64 {
    if p <= q { p.ln() } else { (-q).ln_1p() }
}
