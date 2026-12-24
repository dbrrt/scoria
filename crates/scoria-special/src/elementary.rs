//! Logistic, exponential and logarithmic helpers without cancellation, and the
//! entropy, loss and power-transformation functions built from them.

use crate::util::{ln_1p, ln_1p_minus, real_functions};

fn expit_f64(x: f64) -> f64 {
    // Both forms keep relative accuracy, but the first loses it where e^-x
    // approaches overflow.
    if x > -700.0 { 1.0 / (1.0 + (-x).exp()) } else { x.exp() }
}

fn logit_f64(p: f64) -> f64 {
    if (0.3..=0.65).contains(&p) {
        // p / (1 - p) - 1, whose numerator is exact.
        ln_1p(2.0 * (p - 0.5) / (1.0 - p))
    } else {
        (p / (1.0 - p)).ln()
    }
}

fn log_expit_f64(x: f64) -> f64 {
    x.min(0.0) - ln_1p((-x.abs()).exp())
}

fn exprel_f64(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else if x == f64::INFINITY {
        x
    } else if x > 700.0 {
        // exp overflows before the quotient does.
        let half = (0.5 * x).exp();
        half / x * half
    } else {
        x.exp_m1() / x
    }
}

fn cosm1_f64(x: f64) -> f64 {
    let s = (0.5 * x).sin();
    -2.0 * s * s
}

fn powm1_f64(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    let exponent = y * x.ln();
    if x > 0.0 && exponent.abs() < 0.5 { exponent.exp_m1() } else { x.powf(y) - 1.0 }
}

fn xlogy_f64(x: f64, y: f64) -> f64 {
    if x == 0.0 && !y.is_nan() { 0.0 } else { x * y.ln() }
}

fn xlog1py_f64(x: f64, y: f64) -> f64 {
    if x == 0.0 && !y.is_nan() { 0.0 } else { x * ln_1p(y) }
}

fn entr_f64(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else if x < 0.0 {
        f64::NEG_INFINITY
    } else {
        -x * x.ln()
    }
}

/// ln(x / y) for x, y > 0, accurate next to x = y.
fn ln_ratio(x: f64, y: f64) -> f64 {
    let ratio = x / y;
    if (0.5..=2.0).contains(&ratio) {
        ln_1p((x - y) / y)
    } else if ratio == 0.0 || ratio.is_infinite() {
        x.ln() - y.ln()
    } else {
        ratio.ln()
    }
}

fn rel_entr_f64(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        f64::NAN
    } else if x > 0.0 && y > 0.0 {
        x * ln_ratio(x, y)
    } else if x == 0.0 && y >= 0.0 {
        0.0
    } else {
        f64::INFINITY
    }
}

fn kl_div_f64(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 && y >= 0.0 {
        return y;
    }
    let valid = x > 0.0 && y > 0.0 && x.max(y) < f64::INFINITY;
    if !valid {
        return f64::INFINITY;
    }
    let u = (y - x) / x;
    if u.is_infinite() {
        y
    } else if !(-0.5..=1.0).contains(&u) {
        // No terms cancel.
        x * ln_ratio(x, y) + (y - x)
    } else {
        // x ln(x / y) - x + y = x (u - ln(1 + u)).
        -x * ln_1p_minus(u)
    }
}

fn huber_f64(delta: f64, r: f64) -> f64 {
    if delta.is_nan() || r.is_nan() {
        f64::NAN
    } else if delta < 0.0 {
        f64::INFINITY
    } else if r.abs() <= delta {
        0.5 * r * r
    } else {
        delta * (r.abs() - 0.5 * delta)
    }
}

fn pseudo_huber_f64(delta: f64, r: f64) -> f64 {
    if delta.is_nan() || r.is_nan() {
        f64::NAN
    } else if delta < 0.0 {
        f64::INFINITY
    } else if delta == 0.0 || r == 0.0 {
        0.0
    } else if r.is_infinite() || delta.is_infinite() {
        if r.is_infinite() { f64::INFINITY } else { 0.5 * r * r }
    } else {
        // delta^2 (sqrt(1 + u^2) - 1) without cancellation for small u.
        let u = r / delta;
        if u.is_infinite() {
            return delta * r.abs();
        }
        r * (r / (1.0 + u.hypot(1.0)))
    }
}

/// (e^exponent - 1) / lambda, where exponent = lambda ln(base) and `power` is
/// the direct value of base^lambda.
fn transformed(exponent: f64, lambda: f64, ln_base: f64, power: impl Fn() -> f64) -> f64 {
    if lambda == 0.0 || exponent.abs() < 1e-19 {
        ln_base
    } else if exponent.abs() < 0.5 {
        exponent.exp_m1() / lambda
    } else {
        // powf avoids the error of the rounded exponent.
        (power() - 1.0) / lambda
    }
}

fn boxcox_f64(x: f64, lambda: f64) -> f64 {
    if x.is_nan() || lambda.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    let ln = x.ln();
    transformed(lambda * ln, lambda, ln, || x.powf(lambda))
}

fn boxcox1p_f64(x: f64, lambda: f64) -> f64 {
    if x.is_nan() || lambda.is_nan() || x < -1.0 {
        return f64::NAN;
    }
    let ln = x.ln_1p();
    transformed(lambda * ln, lambda, ln, || {
        // Correct the power for the rounding error of 1 + x.
        let base = 1.0 + x;
        let lost = if x.abs() < 1.0 { x - (base - 1.0) } else { 1.0 - (base - x) };
        let power = base.powf(lambda);
        if lost == 0.0 || base == 0.0 { power } else { power * (1.0 + lambda * (lost / base)) }
    })
}

/// ln(1 + lambda y) / lambda.
fn inverse_transform_ln(y: f64, lambda: f64) -> f64 {
    let product = lambda * y;
    if lambda == 0.0 || (product.abs() < 1e-19 && y.is_finite()) {
        return y;
    }
    // The rounding error of the product matters where 1 + product is small.
    let lost = lambda.mul_add(y, -product);
    let correction = if lost.is_finite() && product > -1.0 { lost / (1.0 + product) } else { 0.0 };
    (product.ln_1p() + correction) / lambda
}

fn inv_boxcox_f64(y: f64, lambda: f64) -> f64 {
    inverse_transform_ln(y, lambda).exp()
}

fn inv_boxcox1p_f64(y: f64, lambda: f64) -> f64 {
    inverse_transform_ln(y, lambda).exp_m1()
}

real_functions! {
    /// The logistic function 1 / (1 + e⁻ˣ).
    ///
    /// - **Special values**: 0 at −∞ and 1 at ∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for −700 ≤ x ≤ 40.
    /// - **Method**: the form in eˣ for negative x (DLMF 4.2.19).
    ///
    /// ```
    /// use scoria_special::expit;
    ///
    /// assert_eq!(expit(0.0_f64), 0.5);
    /// ```
    expit(x) = expit_f64;

    /// The logit ln(p / (1 − p)), the inverse of [`expit`].
    ///
    /// - **Special values**: −∞ at 0 and ∞ at 1; NaN outside \[0, 1\].
    /// - **Tested accuracy**: 1e-14 for 0 < p < 1, including next to 1/2; 1e-12
    ///   down to 1e-300 and up to 1 − 1e-15.
    /// - **Method**: ln(1 + u) with an exact numerator next to 1/2.
    ///
    /// ```
    /// use scoria_special::logit;
    ///
    /// assert!((logit(0.75_f64) - 3.0_f64.ln()).abs() < 1e-15);
    /// ```
    logit(p) = logit_f64;

    /// The logarithm of [`expit`], which stays finite where it underflows.
    ///
    /// - **Special values**: −∞ at −∞ and 0 at ∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for −1e4 ≤ x ≤ 700.
    /// - **Method**: −ln(1 + e⁻ˣ), rearranged for negative x.
    ///
    /// ```
    /// use scoria_special::log_expit;
    ///
    /// assert_eq!(log_expit(-1000.0_f64), -1000.0);
    /// ```
    log_expit(x) = log_expit_f64;

    /// The relative exponential (eˣ − 1) / x.
    ///
    /// - **Special values**: 1 at 0, 0 at −∞ and ∞ at ∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 30; 1e-12 for −1e3 ≤ x ≤ 715.
    /// - **Method**: `exp_m1`, split in two factors where eˣ overflows.
    ///
    /// ```
    /// use scoria_special::exprel;
    ///
    /// assert_eq!(exprel(1e-20_f64), 1.0);
    /// ```
    exprel(x) = exprel_f64;

    /// cos(x) − 1, accurate near zero.
    ///
    /// - **Special values**: NaN at ±∞.
    /// - **Tested accuracy**: 1e-14 for |x| ≤ 6; 1e-12 for tiny x.
    /// - **Method**: −2 sin²(x / 2) (DLMF 4.21.28).
    ///
    /// ```
    /// use scoria_special::cosm1;
    ///
    /// assert!((cosm1(1e-10_f64) / -5e-21 - 1.0).abs() < 1e-15);
    /// ```
    cosm1(x) = cosm1_f64;

    /// xʸ − 1, accurate where xʸ is close to 1.
    ///
    /// - **Special values**: those of `powf`, minus 1; NaN if any argument is.
    /// - **Tested accuracy**: 1e-14 for 0.01 ≤ x ≤ 10 and |y| ≤ 10; 1e-12 for
    ///   1e-100 ≤ x ≤ 1e100 and |y| < 2.5.
    /// - **Method**: `exp_m1` of y ln x where that is small.
    ///
    /// ```
    /// use scoria_special::powm1;
    ///
    /// assert!((powm1(2.0_f64, 1e-20) / (1e-20 * 2.0_f64.ln()) - 1.0).abs() < 1e-15);
    /// ```
    powm1(x, y) = powm1_f64;

    /// x ln(y), which is 0 where x is 0 even if ln(y) is not finite.
    ///
    /// - **Special values**: 0 at x = 0 unless y is NaN; NaN for y < 0 otherwise.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ y ≤ 1e3; 1e-12 for wide ranges.
    /// - **Method**: direct evaluation.
    ///
    /// ```
    /// use scoria_special::xlogy;
    ///
    /// assert_eq!(xlogy(0.0_f64, 0.0), 0.0);
    /// ```
    xlogy(x, y) = xlogy_f64;

    /// x ln(1 + y), which is 0 where x is 0 even if the logarithm is not finite.
    ///
    /// - **Special values**: 0 at x = 0 unless y is NaN; NaN for y < −1 otherwise.
    /// - **Tested accuracy**: 1e-14 for −1 < y ≤ 10; 1e-12 for wide ranges.
    /// - **Method**: direct evaluation.
    ///
    /// ```
    /// use scoria_special::xlog1py;
    ///
    /// assert_eq!(xlog1py(0.0_f64, -1.0), 0.0);
    /// ```
    xlog1py(x, y) = xlog1py_f64;

    /// The elementwise entropy −x ln(x).
    ///
    /// - **Special values**: 0 at 0 and −∞ for x < 0.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ x ≤ 1e3; 1e-12 for
    ///   1e-300 ≤ x ≤ 1e300.
    /// - **Method**: direct evaluation.
    ///
    /// ```
    /// use scoria_special::entr;
    ///
    /// // The entropy of a fair coin is ln 2.
    /// assert_eq!(2.0 * entr(0.5_f64), 2.0_f64.ln());
    /// ```
    entr(x) = entr_f64;

    /// The elementwise relative entropy x ln(x / y).
    ///
    /// - **Special values**: 0 at x = 0 for y ≥ 0; ∞ for negative arguments and
    ///   for x > 0 = y.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ x, y ≤ 1e3, including next to
    ///   x = y; 1e-12 for 1e-100 ≤ x, y ≤ 1e100.
    /// - **Method**: ln(1 + u) with u = (x − y) / y next to x = y.
    ///
    /// ```
    /// use scoria_special::rel_entr;
    ///
    /// assert_eq!(rel_entr(2.0_f64, 2.0), 0.0);
    /// ```
    rel_entr(x, y) = rel_entr_f64;

    /// The Kullback–Leibler divergence term x ln(x / y) − x + y.
    ///
    /// - **Special values**: y at x = 0 for y ≥ 0; ∞ for negative arguments, for
    ///   x > 0 = y, and at infinite arguments, where SciPy returns NaN.
    /// - **Tested accuracy**: as [`rel_entr`].
    /// - **Method**: x (u − ln(1 + u)) with u = (y − x) / x, by a series near 0.
    ///
    /// ```
    /// use scoria_special::kl_div;
    ///
    /// // Close to x = y this is (x - y)^2 / 2y, with full relative accuracy.
    /// let d = 2.0_f64.powi(-30);
    /// assert!((kl_div(1.0 + d, 1.0) / (0.5 * d * d) - 1.0).abs() < 1e-9);
    /// ```
    kl_div(x, y) = kl_div_f64;

    /// The Huber loss: r² / 2 for |r| ≤ δ, and δ (|r| − δ / 2) beyond.
    ///
    /// - **Special values**: ∞ for δ < 0.
    /// - **Tested accuracy**: 1e-14 for δ ≤ 5 and |r| ≤ 10.
    /// - **Method**: direct evaluation.
    ///
    /// ```
    /// use scoria_special::huber;
    ///
    /// assert_eq!(huber(1.0_f64, 3.0), 2.5);
    /// ```
    huber(delta, r) = huber_f64;

    /// The pseudo-Huber loss δ² (√(1 + (r / δ)²) − 1).
    ///
    /// - **Special values**: ∞ for δ < 0 and 0 at δ = 0.
    /// - **Tested accuracy**: 1e-14 for 0.01 ≤ δ ≤ 5 and |r| ≤ 10; 1e-12 for
    ///   1e-50 ≤ δ, |r| ≤ 1e50.
    /// - **Method**: r² / (1 + √(1 + (r / δ)²)), which does not cancel.
    ///
    /// ```
    /// use scoria_special::pseudo_huber;
    ///
    /// assert!((pseudo_huber(3.0_f64, 4.0) - 6.0).abs() < 1e-14);
    /// ```
    pseudo_huber(delta, r) = pseudo_huber_f64;

    /// The Box–Cox transformation (x^λ − 1) / λ, and ln(x) for λ = 0.
    ///
    /// - **Special values**: NaN for x < 0. At x = 0 it is −1 / λ for λ > 0 and
    ///   −∞ otherwise.
    /// - **Tested accuracy**: 1e-14 for 0.01 ≤ x ≤ 100 and |λ| ≤ 3; 1e-12 for
    ///   1e-20 ≤ x ≤ 1e20 and for tiny λ.
    /// - **Method**: `exp_m1` of λ ln x where that is small.
    ///
    /// ```
    /// use scoria_special::boxcox;
    ///
    /// assert_eq!(boxcox(3.0_f64, 2.0), 4.0);
    /// ```
    boxcox(x, lambda) = boxcox_f64;

    /// The Box–Cox transformation of 1 + x, accurate for small x.
    ///
    /// - **Special values**: as [`boxcox`] at 1 + x.
    /// - **Tested accuracy**: 1e-14 for −0.99 ≤ x ≤ 10 and |λ| ≤ 3; 1e-12 for
    ///   1e-20 ≤ x ≤ 1e20 and for tiny λ.
    /// - **Method**: as [`boxcox`], with `ln_1p`.
    ///
    /// ```
    /// use scoria_special::boxcox1p;
    ///
    /// assert_eq!(boxcox1p(1e-20_f64, 0.5), 1e-20);
    /// ```
    boxcox1p(x, lambda) = boxcox1p_f64;

    /// The inverse of [`boxcox`]: (1 + λ y)^(1 / λ), and eʸ for λ = 0.
    ///
    /// - **Special values**: NaN where 1 + λ y < 0.
    /// - **Tested accuracy**: 1e-14 for −3 ≤ y ≤ 6 and |λ| ≤ 3 with
    ///   1 + λ y > 0.05; 1e-12 for |y| ≤ 20 and tiny λ.
    /// - **Method**: exponential of ln(1 + λ y) / λ.
    ///
    /// ```
    /// use scoria_special::inv_boxcox;
    ///
    /// assert!((inv_boxcox(4.0_f64, 2.0) - 3.0).abs() < 1e-14);
    /// ```
    inv_boxcox(y, lambda) = inv_boxcox_f64;

    /// The inverse of [`boxcox1p`], accurate for small results.
    ///
    /// - **Special values**: NaN where 1 + λ y < 0.
    /// - **Tested accuracy**: as [`inv_boxcox`].
    /// - **Method**: as [`inv_boxcox`], with `exp_m1`.
    ///
    /// ```
    /// use scoria_special::inv_boxcox1p;
    ///
    /// assert_eq!(inv_boxcox1p(1e-20_f64, 0.5), 1e-20);
    /// ```
    inv_boxcox1p(y, lambda) = inv_boxcox1p_f64;
}
