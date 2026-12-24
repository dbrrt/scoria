//! Numerical helpers shared by the kernels.

use crate::coefficients::{GAUSS_NODES, GAUSS_WEIGHTS};
use std::f64::consts::PI;

/// Evaluates a polynomial fitted on `[lo, hi]`, whose variable is x mapped to
/// `[-1, 1]`.
pub(crate) fn fitted(coefficients: &[f64], lo: f64, hi: f64, x: f64) -> f64 {
    polynomial(coefficients, ((x - lo) - (hi - x)) / (hi - lo))
}

/// Evaluates a polynomial from its coefficients, constant term first.
///
/// Four interleaved Horner chains in t^4 replace one long chain, so that the
/// processor can work on them at the same time.
pub(crate) fn polynomial(coefficients: &[f64], t: f64) -> f64 {
    let t2 = t * t;
    let t4 = t2 * t2;
    let (chunks, rest) = coefficients.as_chunks::<4>();
    let mut sums = [0.0; 4];
    sums[..rest.len()].copy_from_slice(rest);
    for chunk in chunks.iter().rev() {
        for (sum, c) in sums.iter_mut().zip(chunk) {
            *sum = *sum * t4 + c;
        }
    }
    (sums[0] + t * sums[1]) + t2 * (sums[2] + t * sums[3])
}

/// The integer closest to a finite x, x less that integer (exactly), and whether
/// the integer is odd. A conversion is much faster here than `round` and `%`,
/// which are function calls on the baseline x86-64 target.
fn split_integer(x: f64) -> (f64, bool) {
    // From 2^53 on, every f64 is an even integer.
    if x.abs() >= 9_007_199_254_740_992.0 {
        return (0.0, false);
    }
    // From 2^52 on, x is an integer, and adding 1/2 would round.
    let half = if x.abs() < 4_503_599_627_370_496.0 { 0.5_f64.copysign(x) } else { 0.0 };
    let nearest = (x + half) as i64;
    (x - nearest as f64, nearest & 1 == 1)
}

/// sin(pi x) for finite x. The argument reduction is exact.
pub(crate) fn sin_pi(x: f64) -> f64 {
    let (rest, odd) = split_integer(x);
    let s = (PI * rest).sin();
    if odd { -s } else { s }
}

/// cot(pi x) for finite x. The argument reduction is exact.
pub(crate) fn cot_pi(x: f64) -> f64 {
    1.0 / (PI * (x - x.round())).tan()
}

/// cos(pi x) for finite x. The argument reduction is exact.
pub(crate) fn cos_pi(x: f64) -> f64 {
    let (rest, odd) = split_integer(x);
    let r = rest.abs();
    // Next to a zero, the distance from the zero keeps relative accuracy.
    let c = if r > 0.25 { (PI * (0.5 - r)).sin() } else { (PI * r).cos() };
    if odd { -c } else { c }
}

/// x with its low 27 bits cleared, so that the square is exact.
pub(crate) fn high_part(x: f64) -> f64 {
    f64::from_bits(x.to_bits() & 0xffff_ffff_f800_0000)
}

/// exp(scale x^2). Splitting x keeps the rounding error of x^2, which exp would
/// amplify. The scale is a power of two and |scale x^2| is below 1e4.
pub(crate) fn exp_square(x: f64, scale: f64) -> f64 {
    let high = high_part(x);
    // At most 6e-8 of the exponent remains, so a few terms of the series do.
    let rest = scale * (x - high) * (x + high);
    (scale * high * high).exp() * (1.0 + rest * (1.0 + rest * (0.5 + rest / 6.0)))
}

/// Defines public functions that round the result of an `f64` kernel.
macro_rules! real_functions {
    ($($(#[$meta:meta])* $name:ident($($x:ident),+) = $kernel:expr;)*) => {$(
        $(#[$meta])*
        pub fn $name<T: scoria_core::Real>($($x: T),+) -> T {
            T::from_f64($kernel($($x.to_f64()),+))
        }
    )*};
}
pub(crate) use real_functions;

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

/// 1 / (2k + 3): the series of (atanh(s) - s) / s^3 in s^2.
const ATANH: [f64; 17] = {
    let mut terms = [0.0; 17];
    let mut k = 0;
    while k < terms.len() {
        terms[k] = 1.0 / (2 * k + 3) as f64;
        k += 1;
    }
    terms
};

/// ln(1 + x), as accurate as `f64::ln_1p` to about a rounding error but much
/// faster on common platforms.
pub(crate) fn ln_1p(x: f64) -> f64 {
    let sum = 1.0 + x;
    if sum == 1.0 || !(sum > 0.0 && sum < f64::INFINITY) {
        // Tiny, or outside the domain, or infinite.
        return if sum == 1.0 { x } else { x.ln_1p() };
    }
    // The rounding error of the sum (Knuth's two-sum), to first order.
    let one = sum - x;
    let lost = (1.0 - one) + (x - (sum - one));
    sum.ln() + lost / sum
}

/// ln(1 + u) - u for u > -1, without cancellation near 0.
pub(crate) fn ln_1p_minus(u: f64) -> f64 {
    if !(-0.5..=1.0).contains(&u) {
        return ln_1p(u) - u;
    }
    // ln(1 + u) = 2 atanh(s) and 2s - u = -u s, where |s| <= 1/3.
    let s = u / (2.0 + u);
    let s2 = s * s;
    let terms = if u.abs() < 0.1 { &ATANH[..7] } else { &ATANH[..] };
    let series = polynomial(terms, s2);
    2.0 * s * s2 * series - u * s
}

/// Integral of exp(-h(v)) from 0 to `end`, where h is convex, h(0) = 0, and h
/// has the given slope >= 0 and curvature > 0 at 0.
///
/// This gives the tail of a density relative to its value at the cut. The
/// integrand is smooth on the scale of the range where h < 40, so two panels of a
/// 16-point Gauss-Legendre rule reach rounding accuracy. The first is shorter,
/// because the integrand falls fastest there.
pub(crate) fn tail_integral(h: impl Fn(f64) -> f64, slope: f64, curvature: f64, end: f64) -> f64 {
    tail_integral_in(&[0.4, 1.0], h, slope, curvature, end)
}

/// As [`tail_integral`], with the ends of the panels as fractions of the range.
fn tail_integral_in(
    ends: &[f64],
    h: impl Fn(f64) -> f64,
    slope: f64,
    curvature: f64,
    end: f64,
) -> f64 {
    const NEGLIGIBLE: f64 = 40.0;
    let root = slope.hypot((2.0 * NEGLIGIBLE * curvature).sqrt());
    let mut range = (2.0 * NEGLIGIBLE / (slope + root)).min(end);
    // h may grow more slowly than its quadratic model, but only by a little.
    for _ in 0..32 {
        if range >= end || h(range) >= NEGLIGIBLE {
            break;
        }
        range = (1.25 * range).min(end);
    }
    let (mut start, mut total) = (0.0, 0.0);
    for end in ends {
        let end = end * range;
        let (center, half) = (0.5 * (start + end), 0.5 * (end - start));
        let mut sum = 0.0;
        for (node, weight) in GAUSS_NODES.iter().zip(GAUSS_WEIGHTS) {
            let step = half * node;
            sum += weight * ((-h(center - step)).exp() + (-h(center + step)).exp());
        }
        total += half * sum;
        start = end;
    }
    total
}

/// Above this, quotients kept as numerator and denominator are rescaled.
const RESCALE: f64 = 1e100;

/// Evaluates b0 + a1 / (b1 + a2 / (b2 + ...)) by the forward recurrence of its
/// convergents (DLMF 3.10.2), which needs no division per term. `term(n)`
/// returns (a_n, b_n) for n >= 1, which must be far below 1e200.
pub(crate) fn continued_fraction(b0: f64, mut term: impl FnMut(f64) -> (f64, f64)) -> f64 {
    const MAX_TERMS: u32 = 5_000;
    let (mut top_before, mut top) = (1.0, b0);
    let (mut bottom_before, mut bottom) = (0.0, 1.0);
    for n in 1..=MAX_TERMS {
        let (a, b) = term(f64::from(n));
        (top_before, top) = (top, b * top + a * top_before);
        (bottom_before, bottom) = (bottom, b * bottom + a * bottom_before);
        // Two convergents agree to rounding.
        let (new, old) = (top * bottom_before, top_before * bottom);
        if (new - old).abs() <= 2.3e-16 * new.abs() {
            break;
        }
        if top.abs().max(bottom.abs()) > RESCALE {
            top *= 1.0 / RESCALE;
            top_before *= 1.0 / RESCALE;
            bottom *= 1.0 / RESCALE;
            bottom_before *= 1.0 / RESCALE;
        }
    }
    top / bottom
}

/// Evaluates 1 + r1 + r1 r2 + ... with r_k = n_k / d_k, where `ratio(k)` returns
/// (n_k, d_k). The quotients do not depend on each other, so the processor
/// overlaps their divisions.
pub(crate) fn ratio_series(ratio: impl Fn(f64) -> (f64, f64)) -> f64 {
    let (mut term, mut sum, mut k) = (1.0_f64, 1.0_f64, 0.0);
    while term.abs() > 1e-17 * sum.abs() {
        k += 1.0;
        let (n, d) = ratio(k);
        term *= n / d;
        sum += term;
    }
    sum
}

/// Improves a Newton step for g(u) = ln(T(u)) = ln(p) to Halley's step, where
/// `slope` is |g'|, `curvature` is g''/g', and T bends on the scale 1 / `bend`.
/// Also returns the size below which the step is accurate to rounding.
pub(crate) fn halley(step: f64, slope: f64, curvature: f64, bend: f64) -> (f64, f64) {
    let factor = 1.0 + 0.5 * step * curvature;
    // Far from the root the correction means little.
    let step = if factor.is_finite() { step / factor.clamp(0.5, 2.0) } else { step };
    // The error is about the cube of the step, on the scale where g changes.
    (step, (3e-7 / (bend + slope)).max(4e-16))
}

/// Finds a positive root by Newton steps on ln x inside a shrinking bracket.
///
/// `step(x)` returns the Newton step in ln x and `converged`. The step is
/// positive if the root lies above x, or infinite if only the direction is
/// known. A step below `converged` ends the search after it is applied, since
/// convergence is at least quadratic.
pub(crate) fn solve_log_newton(start: f64, step: impl Fn(f64) -> (f64, f64)) -> f64 {
    const MAX_STEPS: u32 = 200;
    let (mut low, mut high) = (0.0_f64, f64::INFINITY);
    let mut x = start.clamp(f64::MIN_POSITIVE, f64::MAX);
    for _ in 0..MAX_STEPS {
        let (delta, converged) = step(x);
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
    if p <= q { p.ln() } else { ln_1p(-q) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_panels_match_a_finer_rule() {
        let sixteenths: Vec<f64> = (1..=16).map(|k| f64::from(k) / 16.0).collect();
        // The integrands of the incomplete beta function for a + 1 and b + 1,
        // and in the limit of large b those of the incomplete gamma function.
        let mut worst: f64 = 0.0;
        for a in [99.0_f64, 150.0, 1e3, 1e4, 1e6] {
            for b in [99.0_f64, 150.0, 1e3, 1e4, 1e6] {
                for deviations in 0..=60 {
                    let mean = a / (a + b);
                    let sd = (mean * (1.0 - mean) / (a + b)).sqrt();
                    let x = mean - 0.5 * f64::from(deviations) * sd;
                    if x <= 0.0 {
                        continue;
                    }
                    let odds = x / (1.0 - x);
                    let slope = (a - b * odds).max(0.0);
                    let h = |v: f64| slope * v - a * ln_1p_minus(-v) - b * ln_1p_minus(v * odds);
                    let curvature = a + b * odds * odds;
                    let fast = tail_integral(h, slope, curvature, 1.0);
                    let fine = tail_integral_in(&sixteenths, h, slope, curvature, 1.0);
                    worst = worst.max((fast / fine - 1.0).abs());
                }
            }
        }
        assert!(worst < 1e-14, "{worst:e}");
    }

    #[test]
    fn ln_1p_minus_is_continuous_between_its_series() {
        for u in [0.1_f64, -0.1] {
            let (inside, outside) = (u * (1.0 - 1e-15), u);
            let relative = ln_1p_minus(inside) / ln_1p_minus(outside) - 1.0;
            assert!(relative.abs() < 4e-15, "{relative:e}");
        }
    }
}
