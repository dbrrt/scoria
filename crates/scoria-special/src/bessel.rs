//! Bessel functions of real order, and the spherical and Airy functions that
//! follow from them.

use crate::coefficients_more::*;
use crate::gamma::gamma_f64;
use crate::util::{
    cos_pi, fitted, polynomial, ratio_series, real_functions, sin_pi, stirling_correction,
};
use scoria_core::Real;
use std::f64::consts::{E, FRAC_2_PI, FRAC_PI_2, PI, TAU};

/// Recurrences take about |order| + x steps, which this limits.
const MAX_STEPS: f64 = 1e5;

/// (x / 2)^v / gamma(v + 1) for v >= 0.
fn power_over_gamma(v: f64, x: f64) -> f64 {
    if v < 20.0 {
        (0.5 * x).powf(v) / gamma_f64(v + 1.0)
    } else {
        // Stirling form, whose factors do not overflow separately.
        (x / v * (0.5 * E)).powf(v) / (TAU * v).sqrt() * (-stirling_correction(v)).exp()
    }
}

/// Sum of (sign x^2 / 4)^k / (k! (v + 1)_k), DLMF 10.2.2 and 10.25.2.
fn power_series(v: f64, x: f64, sign: f64) -> f64 {
    let z = sign * 0.25 * x * x;
    ratio_series(|k| (z, k * (v + k)))
}

/// Sums of the even and odd terms of a_k(v) / x^k, DLMF 10.17.1, with the terms
/// within each sum multiplied by powers of `sign`.
fn hankel_sums(v: f64, x: f64, sign: f64) -> (f64, f64) {
    let mu = 4.0 * v * v;
    let scale = 0.125 / x;
    let (mut term, mut even, mut odd) = (1.0_f64, 1.0, 0.0);
    for k in 1..60 {
        let n = f64::from(2 * k - 1);
        let next = term * ((mu - n * n) * scale / f64::from(k));
        // The series diverges in the end.
        if next.abs() > term.abs() && f64::from(k) > v {
            break;
        }
        term = if k % 2 == 0 { sign * next } else { next };
        if k % 2 == 0 {
            even += term;
        } else {
            odd += term;
        }
        if term.abs() < 1e-17 {
            break;
        }
    }
    (even, odd)
}

/// Quantities shared by Temme's series for Y and K at |mu| <= 1/2 and x <= 2.
///
/// Source: N. M. Temme, "On the numerical evaluation of the modified Bessel
/// function of the third kind", J. Comput. Phys. 19 (1975), and "On the
/// numerical evaluation of the ordinary Bessel function of the second kind",
/// J. Comput. Phys. 21 (1976).
struct Temme {
    /// (mu pi / sin(mu pi)) (cosh(s) G1 + sinh(s) / s ln(2 / x) G2)
    f: f64,
    /// (x / 2)^-mu gamma(1 + mu)
    p: f64,
    /// (x / 2)^mu gamma(1 - mu)
    q: f64,
}

impl Temme {
    fn new(mu: f64, x: f64) -> Self {
        let g1 = fitted(&TEMME_GAMMA_1, 0.0, 0.25, mu * mu);
        let g2 = fitted(&TEMME_GAMMA_2, 0.0, 0.25, mu * mu);
        let ln = -(0.5 * x).ln();
        let s = mu * ln;
        let sinhc = if s.abs() < 1e-8 { 1.0 } else { s.sinh() / s };
        let angle = mu * PI;
        let reflection = if angle.abs() < 1e-8 { 1.0 } else { angle / angle.sin() };
        let power = s.exp();
        // 1 / gamma(1 +- mu) = G2 -+ mu G1.
        Temme {
            f: reflection * (s.cosh() * g1 + sinhc * ln * g2),
            p: power / (g2 - mu * g1),
            q: 1.0 / (power * (g2 + mu * g1)),
        }
    }

    /// Adds up c_k f_k and c_k (p_k - k f_k) with c_k = (sign x^2 / 4)^k / k!.
    /// `extra` is a multiple of q_k that is added to f_k.
    fn sums(self, mu: f64, x: f64, sign: f64, extra: f64) -> (f64, f64) {
        let Temme { mut f, mut p, mut q } = self;
        let z = sign * 0.25 * x * x;
        let (mut c, mut k) = (1.0_f64, 0.0);
        let mut first = f + extra * q;
        let mut second = p;
        while c.abs() > 1e-20 {
            k += 1.0;
            f = (k * f + p + q) / (k * k - mu * mu);
            p /= k - mu;
            q /= k + mu;
            c *= z / k;
            let g = f + extra * q;
            first += c * g;
            second += c * (p - k * g);
        }
        (first, second)
    }
}

/// (Y_mu(x), Y_mu+1(x)) for |mu| <= 1/2 and 0 < x < 2.
fn y_small(mu: f64, x: f64) -> (f64, f64) {
    let t = Temme::new(mu, x);
    // Y uses f0 = (2 / pi) f and p0, q0 = p / pi, q / pi. Factor out 1 / pi.
    let t = Temme { f: 2.0 * t.f, ..t };
    let half_sine = sin_pi(0.5 * mu);
    let extra = if mu == 0.0 { 0.0 } else { 2.0 / mu * half_sine * half_sine };
    let (first, second) = t.sums(mu, x, -1.0, extra);
    (-first / PI, -second / PI * (2.0 / x))
}

/// p and q with p + iq = H'(x) / H(x) for H = J + iY of order mu, |mu| <= 1/2
/// and x >= 2.
///
/// The continued fraction is DLMF 10.33 applied to the Hankel function, as used
/// by A. R. Barnett, "The calculation of spherical Bessel and Coulomb
/// functions", in Computational Atomic Physics (1996).
fn hankel_log_derivative(mu: f64, x: f64) -> (f64, f64) {
    let steps = (12.0 + 160.0 / x) as u32;
    let (mut re, mut im) = (0.0, 0.0);
    for k in (1..=steps).rev() {
        let k = f64::from(k);
        let a = (k - 0.5) * (k - 0.5) - mu * mu;
        let (b_re, b_im) = (2.0 * x + re, 2.0 * k + im);
        let norm = b_re * b_re + b_im * b_im;
        (re, im) = (a * b_re / norm, -a * b_im / norm);
    }
    // -1 / 2x + i + (i / x) (re + i im)
    (-(0.5 + im) / x, 1.0 + re / x)
}

/// (J_v(x), Y_v(x)) for v >= 0 and x > 0.
fn jy(v: f64, x: f64) -> (f64, f64) {
    if x == f64::INFINITY || v == f64::INFINITY {
        return match (v.is_finite(), x.is_finite()) {
            (true, _) => (0.0, 0.0),
            (_, true) => (0.0, f64::NEG_INFINITY),
            _ => (f64::NAN, f64::NAN),
        };
    }
    if x >= 25.0 && x >= 0.5 * v * v {
        // DLMF 10.17.3 and 10.17.4.
        let (p, q) = hankel_sums(v, x, -1.0);
        let phase = (0.5 * v) % 2.0 + 0.25;
        let ((sin_x, cos_x), (sin, cos)) = (x.sin_cos(), (sin_pi(phase), cos_pi(phase)));
        let (c, s) = (cos_x * cos + sin_x * sin, sin_x * cos - cos_x * sin);
        let amplitude = (FRAC_2_PI / x).sqrt();
        return (amplitude * (p * c - q * s), amplitude * (p * s + q * c));
    }
    let series = 0.25 * x * x <= v + 1.0;
    let j_series = || power_over_gamma(v, x) * power_series(v, x, -1.0);
    if v > MAX_STEPS {
        // Where the series converges fast, Y is beyond the largest f64.
        return if series { (j_series(), f64::NEG_INFINITY) } else { (f64::NAN, f64::NAN) };
    }
    let n = (v + 0.5).floor();
    let mu = v - n;
    let (j, mut y, mut y_next);
    if x < 2.0 {
        j = j_series();
        (y, y_next) = y_small(mu, x);
    } else {
        let (at_v, at_mu, at_next) = downward_j(v, n as u32, x);
        let (p, q) = hankel_log_derivative(mu, x);
        // J' + iY' = (p + iq) (J + iY), solved for Y up to a common factor. The
        // Wronskian J Y' - Y J' = 2 / (pi x) gives that factor.
        let slope = mu / x * at_mu - at_next;
        let other = (p * at_mu - slope) / q;
        let factor = (FRAC_2_PI / (x * q)).sqrt() / at_mu.hypot(other);
        j = if series { j_series() } else { factor * at_v };
        y = factor * other;
        y_next = mu / x * y - (p * y + q * factor * at_mu);
    }
    // Upward recurrence, DLMF 10.6.1. It is stable for Y.
    let mut order = mu;
    for _ in 0..n as u32 {
        order += 1.0;
        (y, y_next) = (y_next, 2.0 * order / x * y_next - y);
        if y == f64::NEG_INFINITY {
            break;
        }
    }
    (j, y)
}

/// (J_v, J_mu, J_mu+1) at x up to a common positive factor, where v = mu + n, by
/// backward recurrence from an order that makes the starting error negligible
/// (F. W. J. Olver and D. J. Sookne, Math. Comp. 26, 1972).
fn downward_j(v: f64, n: u32, x: f64) -> (f64, f64, f64) {
    const BIG: f64 = 1e250;
    let mu = v - f64::from(n);
    // Y-like solutions grow beyond the turning point. The error is the square of
    // the reciprocal growth.
    let mut start = n + (x - v).max(0.0).ceil() as u32;
    let (mut previous, mut growth) = (0.0_f64, 1.0_f64);
    while growth.abs() < 1e10 {
        start += 1;
        (previous, growth) = (growth, 2.0 * (mu + f64::from(start)) / x * growth - previous);
    }
    let (mut above, mut current, mut at_v) = (0.0, 1.0, 0.0);
    let mut k = start;
    loop {
        if k == n {
            at_v = current;
        }
        if k == 0 {
            return (at_v, current, above);
        }
        (above, current) = (current, 2.0 * (mu + f64::from(k)) / x * current - above);
        k -= 1;
        if current.abs() > BIG {
            above /= BIG;
            current /= BIG;
            at_v /= BIG;
        }
    }
}

/// From this order on, the uniform expansion of I and K is used.
const UNIFORM: f64 = 20.0;

/// Whether DLMF 10.17 and 10.40 reach rounding accuracy without cancellation.
fn hankel_applies(v: f64, x: f64) -> bool {
    x >= 25.0 && x >= 0.5 * v * v
}

/// value e^exponent, where the exponential alone may overflow.
fn times_exp(value: f64, exponent: f64) -> f64 {
    let half = (0.5 * exponent).exp();
    value * half * half
}

/// I_v(x), or e^-x I_v(x) if `scaled`, for v >= 0 and x > 0.
fn i_positive(v: f64, x: f64, scaled: bool) -> f64 {
    if x == f64::INFINITY || v == f64::INFINITY {
        return match (v.is_finite(), x.is_finite()) {
            (true, _) if scaled => 0.0,
            (true, _) => x,
            (_, true) => 0.0,
            _ => f64::NAN,
        };
    }
    if v >= UNIFORM {
        ik_uniform(v, x, scaled).0
    } else if hankel_applies(v, x) {
        // DLMF 10.40.1.
        let (even, odd) = hankel_sums(v, x, 1.0);
        let value = (even - odd) / (TAU * x).sqrt();
        if scaled { value } else { times_exp(value, x) }
    } else {
        let value = power_over_gamma(v, x) * power_series(v, x, 1.0);
        if scaled { value * (-x).exp() } else { value }
    }
}

/// K_v(x), or e^x K_v(x) if `scaled`, for v >= 0 and x > 0.
fn k_positive(v: f64, x: f64, scaled: bool) -> f64 {
    if x == f64::INFINITY || v == f64::INFINITY {
        return match (v.is_finite(), x.is_finite()) {
            (true, _) => 0.0,
            (_, true) => f64::INFINITY,
            _ => f64::NAN,
        };
    }
    if v >= UNIFORM {
        return ik_uniform(v, x, scaled).1;
    }
    if x >= 25.0 {
        // DLMF 10.40.2. The terms are positive up to k = v and small after that.
        let (even, odd) = hankel_sums(v, x, 1.0);
        let value = (even + odd) * (FRAC_PI_2 / x).sqrt();
        return if scaled { value } else { times_exp(value, -x) };
    }
    let n = (v + 0.5).floor();
    let mu = v - n;
    let (k, k_next) = if x < 2.0 {
        let (first, second) = Temme::new(mu, x).halved().sums(mu, x, 1.0, 0.0);
        let factor = if scaled { x.exp() } else { 1.0 };
        (factor * first, factor * second * (2.0 / x))
    } else {
        k_integral(mu, x)
    };
    let k = k_upward(mu, n as u32, x, k, k_next);
    if scaled || x < 2.0 { k } else { times_exp(k, -x) }
}

/// K of order mu + n from those of orders mu and mu + 1, by DLMF 10.29.1. All
/// terms are positive.
fn k_upward(mu: f64, n: u32, x: f64, mut k: f64, mut k_next: f64) -> f64 {
    let double = 2.0 / x;
    let mut order = mu;
    for _ in 0..n {
        order += 1.0;
        (k, k_next) = (k_next, order * double * k_next + k);
    }
    k
}

impl Temme {
    /// The starting values for K, where p and q carry a factor 1/2.
    fn halved(self) -> Self {
        Temme { f: self.f, p: 0.5 * self.p, q: 0.5 * self.q }
    }
}

/// e^x times (K_mu(x), K_mu+1(x)) for |mu| <= 1/2 and 2 <= x < 25, from
/// DLMF 10.32.9. The trapezoidal rule converges exponentially here.
fn k_integral(mu: f64, x: f64) -> (f64, f64) {
    let (step, nodes): (f64, &[(f64, f64)]) =
        if x < 8.0 { (K_STEP_2_8, &K_NODES_2_8) } else { (K_STEP_8_25, &K_NODES_8_25) };
    // Powers of e^(mu step) and its reciprocal give cosh(mu t) and sinh(mu t).
    let growth = (mu * step).exp();
    let decay = 1.0 / growth;
    let (mut up, mut down) = (0.5, 0.5);
    // The term at 0 has half the weight.
    let (mut first, mut second) = (0.5, 0.5);
    for &(cosh_minus_1, sinh) in nodes {
        let exponent = x * cosh_minus_1;
        if exponent > 42.0 {
            break;
        }
        up *= growth;
        down *= decay;
        let (weight, cosh_mu) = ((-exponent).exp(), up + down);
        first += weight * cosh_mu;
        // cosh((mu + 1) t)
        second += weight * (cosh_mu * (1.0 + cosh_minus_1) + (up - down) * sinh);
    }
    (step * first, step * second)
}

/// DLMF 10.41.3 and 10.41.4.
fn ik_uniform(v: f64, x: f64, scaled: bool) -> (f64, f64) {
    let z = x / v;
    let root = z.hypot(1.0);
    let ln = if z > 1.0 { -(1.0 / z).asinh() } else { (z / (1.0 + root)).ln() };
    // v eta, less x if scaled.
    let exponent = v * (if scaled { 1.0 / (root + z) } else { root } + ln);
    let p = 1.0 / root;
    let ratio = p / v;
    let (mut even, mut odd, mut power) = (0.0, 0.0, 1.0);
    for (k, row) in OLVER_U.iter().enumerate() {
        let term = power * polynomial(row, p * p);
        if k % 2 == 0 {
            even += term;
        } else {
            odd += term;
        }
        power *= ratio;
    }
    let half = (0.5 * exponent).exp();
    let factor = (p / v).sqrt();
    let i = factor / TAU.sqrt() * (even + odd) * half * half;
    let k = factor * FRAC_PI_2.sqrt() * (even - odd) / half / half;
    (i, k)
}

fn is_integer(v: f64) -> bool {
    v == v.floor()
}

fn parity(v: f64) -> f64 {
    if v % 2.0 == 0.0 { 1.0 } else { -1.0 }
}

/// a x + b y, where an exactly zero coefficient drops an infinite term.
fn combine(a: f64, x: f64, b: f64, y: f64) -> f64 {
    let term = |c: f64, v: f64| if c == 0.0 { 0.0 } else { c * v };
    term(a, x) + term(b, y)
}

fn jv_f64(v: f64, x: f64) -> f64 {
    if v.is_nan() || x.is_nan() {
        return f64::NAN;
    }
    if x < 0.0 {
        return if is_integer(v) && v.is_finite() { parity(v) * jv_f64(v, -x) } else { f64::NAN };
    }
    if v >= 0.0 {
        return if x == 0.0 { f64::from(u8::from(v == 0.0)) } else { jy(v, x).0 };
    }
    // DLMF 10.4.1 and 10.4.7.
    let (j, y) = if x == 0.0 { (0.0, f64::NEG_INFINITY) } else { jy(-v, x) };
    if v == f64::NEG_INFINITY { f64::NAN } else { combine(cos_pi(v), j, sin_pi(v), y) }
}

fn yv_f64(v: f64, x: f64) -> f64 {
    if v.is_nan() || x.is_nan() || x < 0.0 || v == f64::NEG_INFINITY {
        return f64::NAN;
    }
    let (j, y) = if x == 0.0 { (0.0, f64::NEG_INFINITY) } else { jy(v.abs(), x) };
    if v >= 0.0 { y } else { combine(-sin_pi(v), j, cos_pi(v), y) }
}

fn iv_any(v: f64, x: f64, scaled: bool) -> f64 {
    if v.is_nan() || x.is_nan() || v == f64::NEG_INFINITY {
        return f64::NAN;
    }
    if x < 0.0 {
        return if is_integer(v) { parity(v) * iv_any(v, -x, scaled) } else { f64::NAN };
    }
    let order = v.abs();
    let i = if x == 0.0 { f64::from(u8::from(v == 0.0)) } else { i_positive(order, x, scaled) };
    if v >= 0.0 || is_integer(v) {
        return i;
    }
    // DLMF 10.27.2. The scaled K carries e^x, not e^-x.
    let k = if x == 0.0 { f64::INFINITY } else { k_positive(order, x, scaled) };
    let k = if scaled { times_exp(k, -2.0 * x) } else { k };
    combine(1.0, i, -FRAC_2_PI * sin_pi(v), k)
}

fn kv_any(v: f64, x: f64, scaled: bool) -> f64 {
    if v.is_nan() || x.is_nan() || x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        f64::INFINITY
    } else {
        k_positive(v.abs(), x, scaled)
    }
}

real_functions! {
    /// The Bessel function of the first kind Jᵥ(x) of real order.
    ///
    /// The cost grows with v and x in the region x < v² / 2.
    ///
    /// - **Special values**: 0 at x = ∞, where SciPy returns NaN. NaN for x < 0
    ///   unless v is an integer. NaN for |v| > 1e5 where neither the series nor
    ///   the expansion for large x applies.
    /// - **Tested accuracy**: 1e-13 for |v| ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for
    ///   v ≤ 300 and x ≤ 400, and for v ≤ 50 and x ≤ 1e6. For x > |v| and for
    ///   v < 0 it is relative to √(J² + Y²).
    /// - **Method**: power series, backward recurrence normalized by a continued
    ///   fraction, or Hankel's expansion (DLMF 10.2.2, 10.6.1, 10.17.3).
    ///
    /// ```
    /// use scoria_special::jv;
    ///
    /// // J of order 1/2 is sqrt(2 / (pi x)) sin(x).
    /// let expected = (2.0 / (std::f64::consts::PI * 3.0)).sqrt() * 3.0_f64.sin();
    /// assert!((jv(0.5_f64, 3.0) - expected).abs() < 1e-15);
    /// ```
    jv(v, x) = jv_f64;

    /// The Bessel function of the second kind Yᵥ(x) of real order.
    ///
    /// The cost grows with v and x in the region x < v² / 2.
    ///
    /// - **Special values**: −∞ at x = 0 for v ≥ 0. For half-integer v < 0 it is
    ///   0 there, where SciPy returns an infinity. 0 at x = ∞, where SciPy
    ///   returns NaN; NaN for x < 0, and for large orders as [`jv`].
    /// - **Tested accuracy**: as [`jv`].
    /// - **Method**: Temme's series for x < 2, otherwise as [`jv`], then upward
    ///   recurrence (DLMF 10.6.1, 10.17.4).
    ///
    /// ```
    /// use scoria_special::yv;
    ///
    /// // Y of order 1/2 is -sqrt(2 / (pi x)) cos(x).
    /// let expected = -(2.0 / (std::f64::consts::PI * 3.0)).sqrt() * 3.0_f64.cos();
    /// assert!((yv(0.5_f64, 3.0) - expected).abs() < 1e-15);
    /// ```
    yv(v, x) = yv_f64;

    /// The modified Bessel function of the first kind Iᵥ(x) of real order.
    ///
    /// - **Special values**: ∞ at x = ∞, where SciPy returns NaN. NaN for x < 0
    ///   unless v is an integer.
    /// - **Tested accuracy**: 1e-13 for 0 ≤ v ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for
    ///   −5 ≤ v ≤ 300 and x ≤ 600. For v < 0 it is relative to I₋ᵥ + Kᵥ.
    /// - **Method**: power series, the expansion for large x, or the uniform
    ///   expansion for v ≥ 20 (DLMF 10.25.2, 10.40.1, 10.41.3).
    ///
    /// ```
    /// use scoria_special::iv;
    ///
    /// // I of order 1/2 is sqrt(2 / (pi x)) sinh(x).
    /// let expected = (2.0 / (std::f64::consts::PI * 3.0)).sqrt() * 3.0_f64.sinh();
    /// assert!((iv(0.5_f64, 3.0) / expected - 1.0).abs() < 1e-14);
    /// ```
    iv(v, x) = |v, x| iv_any(v, x, false);

    /// The scaled function e^(−|x|) Iᵥ(x), which does not overflow.
    ///
    /// - **Special values**: 0 at x = ∞, where SciPy returns NaN; otherwise as
    ///   [`iv`].
    /// - **Tested accuracy**: as [`iv`].
    /// - **Method**: as [`iv`].
    ///
    /// ```
    /// use scoria_special::{i0e, ive};
    ///
    /// assert!((ive(0.0_f64, 1000.0) / i0e(1000.0) - 1.0).abs() < 1e-14);
    /// ```
    ive(v, x) = |v, x| iv_any(v, x, true);

    /// The modified Bessel function of the second kind Kᵥ(x) of real order.
    ///
    /// - **Special values**: ∞ at x = 0 and 0 at x = ∞; NaN for x < 0. Infinite
    ///   orders give ∞, where SciPy returns NaN.
    /// - **Tested accuracy**: 1e-13 for |v| ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for
    ///   |v| ≤ 300 and x ≤ 600.
    /// - **Method**: Temme's series for x < 2 or the trapezoidal rule on an integral,
    ///   with upward recurrence; the expansion for x ≥ 25; the uniform expansion
    ///   for |v| ≥ 20 (DLMF 10.32.9, 10.29.1, 10.40.2, 10.41.4).
    ///
    /// ```
    /// use scoria_special::kv;
    ///
    /// // K of order 1/2 is sqrt(pi / (2 x)) exp(-x).
    /// let expected = (std::f64::consts::PI / 6.0).sqrt() * (-3.0_f64).exp();
    /// assert!((kv(0.5_f64, 3.0) / expected - 1.0).abs() < 1e-14);
    /// ```
    kv(v, x) = |v, x| kv_any(v, x, false);

    /// The scaled function eˣ Kᵥ(x), which does not underflow.
    ///
    /// - **Special values**: as [`kv`].
    /// - **Tested accuracy**: as [`kv`].
    /// - **Method**: as [`kv`].
    ///
    /// ```
    /// use scoria_special::{k0e, kve};
    ///
    /// assert!((kve(0.0_f64, 1000.0) / k0e(1000.0) - 1.0).abs() < 1e-14);
    /// ```
    kve(v, x) = |v, x| kv_any(v, x, true);
}

/// x^n / (2n + 1)!! with the first correction, for tiny x > 0. The Bessel
/// function of order n + 1/2 would underflow before this does.
fn spherical_leading(n: u32, x: f64, sign: f64) -> f64 {
    let mut value = 1.0 + sign * x * x / (4.0 * f64::from(n) + 6.0);
    for i in 1..=n {
        value *= x / (2.0 * f64::from(i) + 1.0);
        if value == 0.0 {
            break;
        }
    }
    value
}

/// Below this, two terms of the power series are exact to rounding.
const SPHERICAL_TINY: f64 = 1e-4;

/// Below this order, spherical functions have their own fast methods.
const SPHERICAL_SMALL: u32 = 20;

/// x^n / (2n + 1)!! for n < 20.
fn spherical_power(n: u32, x: f64) -> f64 {
    let (mut power, mut factorial) = (1.0, 1.0);
    for i in 1..=n {
        power *= x;
        factorial *= f64::from(2 * i + 1);
    }
    power / factorial
}

/// The function of order n from those of orders 0 and 1, by DLMF 10.51.1. This is
/// stable for y, and for j up to about n = x.
fn spherical_upward(n: u32, x: f64, zeroth: f64, first: f64) -> f64 {
    let inverse = 1.0 / x;
    let (mut current, mut next) = (zeroth, first);
    for k in 1..=n {
        (current, next) = (next, f64::from(2 * k + 1) * inverse * next - current);
        if current == f64::NEG_INFINITY {
            break;
        }
    }
    current
}

fn spherical_factor(x: f64) -> f64 {
    (FRAC_PI_2 / x).sqrt()
}

fn spherical_jn_f64(n: u32, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if x < 0.0 {
        parity(f64::from(n)) * spherical_jn_f64(n, -x)
    } else if x < SPHERICAL_TINY {
        spherical_leading(n, x, -1.0)
    } else if x == f64::INFINITY {
        0.0
    } else if n == 0 {
        x.sin() / x
    } else if n < SPHERICAL_SMALL && 0.25 * x * x <= f64::from(n) + 1.5 {
        spherical_power(n, x) * power_series(f64::from(n) + 0.5, x, -1.0)
    } else if n < SPHERICAL_SMALL && x >= f64::from(n) {
        // DLMF 10.49.3.
        let (sin, cos) = x.sin_cos();
        spherical_upward(n, x, sin / x, (sin / x - cos) / x)
    } else {
        spherical_factor(x) * jy(f64::from(n) + 0.5, x).0
    }
}

fn spherical_yn_f64(n: u32, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if x < 0.0 {
        -parity(f64::from(n)) * spherical_yn_f64(n, -x)
    } else if x == 0.0 {
        f64::NEG_INFINITY
    } else if x == f64::INFINITY {
        0.0
    } else if n == 0 {
        -x.cos() / x
    } else if n < SPHERICAL_SMALL {
        // DLMF 10.49.5.
        let (sin, cos) = x.sin_cos();
        spherical_upward(n, x, -cos / x, -(cos / x + sin) / x)
    } else {
        spherical_factor(x) * jy(f64::from(n) + 0.5, x).1
    }
}

fn spherical_in_f64(n: u32, x: f64) -> f64 {
    if x.is_nan() {
        x
    } else if x < 0.0 {
        parity(f64::from(n)) * spherical_in_f64(n, -x)
    } else if x < SPHERICAL_TINY {
        spherical_leading(n, x, 1.0)
    } else if x == f64::INFINITY {
        x
    } else {
        // Combine the factors so that only the result can overflow.
        let v = f64::from(n) + 0.5;
        if n < SPHERICAL_SMALL && !hankel_applies(v, x) {
            spherical_power(n, x) * power_series(v, x, 1.0)
        } else if x < 100.0 || v > UNIFORM {
            spherical_factor(x) * i_positive(v, x, false)
        } else {
            times_exp(spherical_factor(x) * i_positive(v, x, true), x)
        }
    }
}

fn spherical_kn_f64(n: u32, x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        f64::NAN
    } else if x == 0.0 {
        f64::INFINITY
    } else if x == f64::INFINITY {
        0.0
    } else if n < SPHERICAL_SMALL {
        // DLMF 10.49.12.
        let zeroth = FRAC_PI_2 / x;
        times_exp(k_upward(0.5, n, x, zeroth, zeroth + zeroth / x), -x)
    } else {
        spherical_factor(x) * k_positive(f64::from(n) + 0.5, x, false)
    }
}

/// The spherical Bessel function of the first kind jₙ(x).
///
/// - **Special values**: 1 at x = 0 for n = 0, otherwise 0; 0 at ±∞. For
///   n ≥ 1e5, NaN at the same points as [`jv`].
/// - **Tested accuracy**: 1e-13 for n ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for n ≤ 200
///   and x ≤ 300, and for x ≥ 1e-20. For x > n it is relative to √(j² + y²).
/// - **Method**: for n < 20, the power series or upward recurrence; otherwise
///   √(π / 2x) times [`jv`] of order n + 1/2 (DLMF 10.51.1, 10.47.3).
///
/// ```
/// use scoria_special::spherical_jn;
///
/// assert!((spherical_jn(0, 2.0_f64) - 2.0_f64.sin() / 2.0).abs() < 1e-16);
/// ```
pub fn spherical_jn<T: Real>(n: u32, x: T) -> T {
    T::from_f64(spherical_jn_f64(n, x.to_f64()))
}

/// The spherical Bessel function of the second kind yₙ(x).
///
/// - **Special values**: −∞ at x = 0 and 0 at ±∞. For n ≥ 1e5, NaN at the same
///   points as [`jv`].
/// - **Tested accuracy**: as [`spherical_jn`].
/// - **Method**: upward recurrence for n < 20, otherwise √(π / 2x) times [`yv`] of
///   order n + 1/2 (DLMF 10.51.1, 10.47.4).
///
/// ```
/// use scoria_special::spherical_yn;
///
/// assert!((spherical_yn(0, 2.0_f64) + 2.0_f64.cos() / 2.0).abs() < 1e-16);
/// ```
pub fn spherical_yn<T: Real>(n: u32, x: T) -> T {
    T::from_f64(spherical_yn_f64(n, x.to_f64()))
}

/// The modified spherical Bessel function of the first kind iₙ(x).
///
/// - **Special values**: 1 at x = 0 for n = 0, otherwise 0; ∞ at ∞.
/// - **Tested accuracy**: 1e-13 for n ≤ 20 and 0.1 ≤ x ≤ 100; 1e-11 for n ≤ 200
///   and x ≤ 300, and for x ≥ 1e-20.
/// - **Method**: the power series, or √(π / 2x) times [`iv`] of order n + 1/2
///   (DLMF 10.47.7).
///
/// ```
/// use scoria_special::spherical_in;
///
/// assert!((spherical_in(0, 2.0_f64) - 2.0_f64.sinh() / 2.0).abs() < 1e-14);
/// ```
pub fn spherical_in<T: Real>(n: u32, x: T) -> T {
    T::from_f64(spherical_in_f64(n, x.to_f64()))
}

/// The modified spherical Bessel function of the second kind kₙ(x).
///
/// - **Special values**: ∞ at 0 and 0 at ∞. NaN for x < 0; SciPy returns values
///   without meaning there.
/// - **Tested accuracy**: as [`spherical_in`].
/// - **Method**: upward recurrence for n < 20, otherwise √(π / 2x) times [`kv`] of
///   order n + 1/2 (DLMF 10.51.4, 10.47.9).
///
/// ```
/// use scoria_special::spherical_kn;
///
/// let expected = std::f64::consts::PI / 4.0 * (-2.0_f64).exp();
/// assert!((spherical_kn(0, 2.0_f64) / expected - 1.0).abs() < 1e-14);
/// ```
pub fn spherical_kn<T: Real>(n: u32, x: T) -> T {
    T::from_f64(spherical_kn_f64(n, x.to_f64()))
}

/// Fits of Ai, Ai', Bi and Bi'.
type AiryFits = [&'static [f64]; 4];

const AIRY_M5: AiryFits = [&AI_M5, &AIP_M5, &BI_M5, &BIP_M5];
const AIRY_M3: AiryFits = [&AI_M3, &AIP_M3, &BI_M3, &BIP_M3];
const AIRY_0: AiryFits = [&AI_0, &AIP_0, &BI_0, &BIP_0];
/// From here on, the exponential factor is removed.
const AIRY_1: AiryFits = [&AI_1, &AIP_1, &BI_1, &BIP_1];
const AIRY_2: AiryFits = [&AI_2, &AIP_2, &BI_2, &BIP_2];
const AIRY_4: AiryFits = [&AI_4, &AIP_4, &BI_4, &BIP_4];
const AIRY_TAIL: AiryFits = [&AI_TAIL, &AIP_TAIL, &BI_TAIL, &BIP_TAIL];

/// (Ai, Ai', Bi, Bi'), with the exponential factors removed for x > 0 if
/// `scaled`.
fn airy_f64(x: f64, scaled: bool) -> (f64, f64, f64, f64) {
    let on = |fits: AiryFits, lo, hi, t| {
        let [a, da, b, db] = fits.map(|c| fitted(c, lo, hi, t));
        (a, da, b, db)
    };
    if x.is_nan() {
        return (x, x, x, x);
    }
    if x < -5.0 {
        return airy_oscillating(-x);
    }
    if x < -3.0 {
        return on(AIRY_M5, -5.0, -3.0, x);
    }
    if x < -1.0 {
        return on(AIRY_M3, -3.0, -1.0, x);
    }
    if x == f64::INFINITY {
        return if scaled { (0.0, -x, 0.0, x) } else { (0.0, 0.0, x, x) };
    }
    let root = x.max(0.0).sqrt();
    let zeta = 2.0 / 3.0 * x * root;
    if x <= 1.0 {
        let (a, da, b, db) = on(AIRY_0, -1.0, 1.0, x);
        if !scaled || x <= 0.0 {
            return (a, da, b, db);
        }
        let e = zeta.exp();
        return (a * e, da * e, b / e, db / e);
    }
    let (a, da, b, db) = if x < 2.0 {
        on(AIRY_1, 1.0, 2.0, x)
    } else if x < 4.0 {
        on(AIRY_2, 2.0, 4.0, x)
    } else if x < 9.0 {
        on(AIRY_4, 4.0, 9.0, x)
    } else {
        // DLMF 9.7.5 to 9.7.8.
        let (a, da, b, db) = on(AIRY_TAIL, 0.0, 1.0 / 18.0, 1.0 / zeta);
        let fourth = root.sqrt();
        (a / fourth, da * fourth, b / fourth, db * fourth)
    };
    if scaled {
        return (a, da, b, db);
    }
    // In two factors, since the exponential alone may overflow.
    let half = (0.5 * zeta).exp();
    (a / half / half, da / half / half, b * half * half, db * half * half)
}

/// (Ai, Ai', Bi, Bi') at -z for z > 5, from DLMF 9.7.9 to 9.7.12.
fn airy_oscillating(z: f64) -> (f64, f64, f64, f64) {
    if z == f64::INFINITY {
        // Ai and Bi decay slowly, but their derivatives have no limit.
        return (0.0, f64::NAN, 0.0, f64::NAN);
    }
    let root = z.sqrt();
    let zeta = 2.0 / 3.0 * z * root;
    if zeta == f64::INFINITY {
        return (0.0, 0.0, 0.0, 0.0);
    }
    // 1 / zeta^2 at z = 5
    const END: f64 = 0.018;
    let inverse = 1.0 / zeta;
    let fit = |c: &[f64]| fitted(c, 0.0, END, inverse * inverse);
    let (p, q) = (fit(&AIRY_P), fit(&AIRY_Q) * inverse);
    let (r, s) = (fit(&AIRY_R), fit(&AIRY_S) * inverse);
    let (sin, cos) = zeta.sin_cos();
    // sqrt(2) times the cosine and sine of zeta - pi / 4.
    let (c, d) = (cos + sin, sin - cos);
    let fourth = root.sqrt();
    let size = 1.0 / TAU.sqrt();
    let (even, odd) = (size / fourth, size * fourth);
    (even * (c * p + d * q), odd * (d * r - c * s), even * (c * q - d * p), odd * (c * r + d * s))
}

/// The Airy functions and their derivatives (Ai(x), Ai′(x), Bi(x), Bi′(x)).
///
/// - **Special values**: (0, 0, ∞, ∞) at ∞ and (0, NaN, 0, NaN) at −∞, where
///   SciPy returns NaN throughout.
/// - **Tested accuracy**: 1e-13 for −20 ≤ x ≤ 10; 1e-11 for −1000 ≤ x ≤ 100. For
///   x < −0.5 it is relative to √(Ai² + Bi²), or the same for derivatives.
/// - **Method**: Chebyshev fits, for |x| above 5 to 9 of the slowly varying factors
///   of the asymptotic forms (DLMF 9.7).
///
/// ```
/// use scoria_special::airy;
///
/// let (ai, _, bi, _) = airy(0.0_f64);
/// assert!((ai - 0.3550280538878172).abs() < 1e-15);
/// assert!((bi - 0.6149266274460007).abs() < 1e-15);
/// ```
pub fn airy<T: Real>(x: T) -> (T, T, T, T) {
    let (a, da, b, db) = airy_f64(x.to_f64(), false);
    (T::from_f64(a), T::from_f64(da), T::from_f64(b), T::from_f64(db))
}

/// The Airy functions with their exponential behavior removed:
/// (Ai(x) e^ζ, Ai′(x) e^ζ, Bi(x) e^−ζ, Bi′(x) e^−ζ), where ζ = (2/3) x^(3/2).
///
/// - **Special values**: for x < 0, as in SciPy, the first two results are NaN
///   and the others are those of [`airy`].
/// - **Tested accuracy**: 1e-13 for 0 ≤ x ≤ 10; 1e-11 for x ≤ 1e4.
/// - **Method**: as [`airy`].
///
/// ```
/// use scoria_special::airye;
///
/// // Ai(x) e^zeta tends to 1 / (2 sqrt(pi) x^(1/4)).
/// let (ai, ..) = airye(1e6_f64);
/// let limit = 0.5 / (std::f64::consts::PI.sqrt() * 1e6_f64.powf(0.25));
/// assert!((ai / limit - 1.0).abs() < 1e-9);
/// ```
pub fn airye<T: Real>(x: T) -> (T, T, T, T) {
    let x = x.to_f64();
    let (a, da, b, db) = airy_f64(x, true);
    let (a, da) = if x < 0.0 { (f64::NAN, f64::NAN) } else { (a, da) };
    (T::from_f64(a), T::from_f64(da), T::from_f64(b), T::from_f64(db))
}
