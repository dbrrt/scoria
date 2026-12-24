//! Lambert's W, Owen's T and the Kolmogorov distribution.

use crate::coefficients::{GAUSS_NODES, GAUSS_WEIGHTS};
use crate::coefficients_more::LAMBERTW_BRANCH;
use crate::normal::ndtr_f64;
use crate::util::{exp_square, polynomial, real_functions, solve_log_newton};
use scoria_core::Real;
use std::f64::consts::{E, PI, TAU};

/// e - E, the rounding error of the constant.
const E_LOW: f64 = 1.445_646_891_729_250_2e-16;

fn lambertw_f64(x: f64, branch: i32) -> f64 {
    let principal = branch == 0;
    if x.is_nan() || !(principal || branch == -1) || (!principal && x > 0.0) {
        return f64::NAN;
    }
    if x == 0.0 {
        return if principal { x } else { f64::NEG_INFINITY };
    }
    if x == f64::INFINITY {
        return x;
    }
    // e x + 1, the distance from the branch point, without rounding e or e x.
    let distance = E.mul_add(x, 1.0) + E_LOW * x;
    if distance <= 0.0 {
        // The f64 closest to -1/e is taken as the branch point itself.
        return if distance > -1e-16 { -1.0 } else { f64::NAN };
    }
    let p = (2.0 * distance).sqrt();
    let p = if principal { p } else { -p };
    if p.abs() < 0.12 {
        return polynomial(&LAMBERTW_BRANCH, p);
    }
    if principal && x.abs() < 1e-9 {
        return x - x * x;
    }
    let mut w = if principal && x < 0.5 {
        if x < -0.2 {
            polynomial(&LAMBERTW_BRANCH[..6], p)
        } else {
            // Pade approximant at 0.
            x * (1.0 + 0.5 * x) / (1.0 + 1.5 * x)
        }
    } else if principal {
        let ln = x.ln_1p();
        ln * (1.0 - ln.ln_1p() / (2.0 + ln))
    } else if x < -0.2 {
        polynomial(&LAMBERTW_BRANCH[..6], p)
    } else {
        let ln = (-x).ln();
        ln - (-ln).ln()
    };
    // F. N. Fritsch, R. E. Shafer and W. P. Crowley, "Algorithm 443", CACM 16
    // (1973). The error is raised to the fourth power each time.
    for _ in 0..4 {
        // ln(x / w) - w. For small w, x / w is close to 1 and w cancels little.
        let z = (x / w).ln() - w;
        let a = 1.0 + w;
        let b = 2.0 * a * (a + 2.0 / 3.0 * z);
        let error = z / a * ((b - z) / (b - 2.0 * z));
        w *= 1.0 + error;
        if error.abs() < 1e-5 {
            break;
        }
    }
    if w.abs() < 0.5 {
        // The logarithm loses digits here. One Newton step on w - x e^-w.
        w -= (w - x * (-w).exp()) / (1.0 + w);
    }
    w
}

/// T(h, a) for h >= 0 and 0 <= a <= 1 by Gauss-Legendre integration.
fn owens_t_small(h: f64, a: f64) -> f64 {
    // Beyond this, the integrand is below e^-40 of its value at 0.
    let end = if h * a > 9.0 { 9.0 / h } else { a };
    // How fast the Gaussian falls decides how many panels rounding accuracy needs.
    let panels = if h * end < 3.0 { 1 } else { 1 + (h * end / 4.5) as u32 };
    let half = end / f64::from(2 * panels);
    let mut sum = 0.0;
    for panel in 0..panels {
        let center = f64::from(2 * panel + 1) * half;
        for (node, weight) in GAUSS_NODES.iter().zip(GAUSS_WEIGHTS) {
            for x in [center - half * node, center + half * node] {
                sum += weight * (-0.5 * (h * x) * (h * x)).exp() / (1.0 + x * x);
            }
        }
    }
    exp_square(h, -0.5) * sum * half / TAU
}

fn owens_t_f64(h: f64, a: f64) -> f64 {
    if h.is_nan() || a.is_nan() {
        return f64::NAN;
    }
    let (h, slope) = (h.abs(), a.abs());
    let value = if h > 40.0 {
        0.0
    } else if slope <= 1.0 {
        owens_t_small(h, slope)
    } else {
        // Both upper tails keep relative accuracy for large h.
        let scaled = if h == 0.0 { 0.0 } else { h * slope };
        let (q, far) = (ndtr_f64(-h), ndtr_f64(-scaled));
        let rest = if scaled > 40.0 { 0.0 } else { owens_t_small(scaled, 1.0 / slope) };
        0.5 * (q + far) - q * far - rest
    };
    value.copysign(a)
}

/// P(K > y), P(K <= y) and the density of the Kolmogorov distribution, for
/// y > 0.
fn kolmogorov_parts(y: f64) -> (f64, f64, f64) {
    if y < 1.0 {
        // Jacobi's transformation of the theta series, DLMF 20.7.32.
        let scale = TAU.sqrt() / y;
        let (mut lower, mut density) = (0.0, 0.0);
        for k in [5.0, 3.0, 1.0] {
            let exponent = (k * PI / y) * (k * PI / y) / 8.0;
            let term = scale * (-exponent).exp();
            lower += term;
            density += term * (2.0 * exponent - 1.0) / y;
        }
        (1.0 - lower, lower, density)
    } else {
        let (mut upper, mut density) = (0.0, 0.0);
        for (k, sign) in [(4.0, -1.0), (3.0, 1.0), (2.0, -1.0), (1.0, 1.0)] {
            let term = sign * 2.0 * exp_square(k * y, -2.0);
            upper += term;
            density += 4.0 * k * k * y * term;
        }
        (upper, 1.0 - upper, density)
    }
}

fn kolmogorov_f64(y: f64) -> f64 {
    if y.is_nan() {
        y
    } else if y <= 0.0 {
        1.0
    } else if y > 30.0 {
        0.0
    } else {
        kolmogorov_parts(y).0
    }
}

fn kolmogi_f64(p: f64) -> f64 {
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::INFINITY;
    }
    if p == 1.0 {
        return 0.0;
    }
    let q = 1.0 - p;
    let start = if p < 0.5 { (-0.5 * (0.5 * p).ln()).sqrt() } else { 0.6 };
    solve_log_newton(start, |y| {
        let (upper, lower, density) = kolmogorov_parts(y);
        let step = if p < 0.5 {
            if upper <= 0.0 { f64::NEG_INFINITY } else { (upper / p).ln() * upper / (y * density) }
        } else if lower <= 0.0 {
            f64::INFINITY
        } else {
            (q / lower).ln() * lower / (y * density)
        };
        (step, 1e-9)
    })
}

/// A real branch of Lambert's W function, which solves w eʷ = x.
///
/// Branch 0 is the principal one, with W ≥ −1. Branch −1 has W ≤ −1 and is real
/// for −1/e ≤ x < 0.
///
/// - **Special values**: 0 at x = 0 for branch 0, and −∞ for branch −1. The
///   `f64` closest to −1/e gives −1, where SciPy returns NaN. NaN where the
///   branch is not real, where SciPy returns a complex number, and for any other
///   branch.
/// - **Tested accuracy**: 1e-14 for |x| from 1e-3 to 1e3, including next to
///   −1/e; 1e-12 from 1e-300 to 1e300.
/// - **Method**: series at the branch point (DLMF 4.13.6) and the iteration of
///   Fritsch, Shafer and Crowley.
///
/// ```
/// use scoria_special::lambertw;
///
/// assert!((lambertw(1.0_f64, 0) - 0.5671432904097838).abs() < 1e-15);
/// // Both branches solve the same equation.
/// for k in [0, -1] {
///     let w = lambertw(-0.2_f64, k);
///     assert!((w * w.exp() + 0.2).abs() < 1e-15);
/// }
/// ```
pub fn lambertw<T: Real>(x: T, branch: i32) -> T {
    T::from_f64(lambertw_f64(x.to_f64(), branch))
}

real_functions! {
    /// Owen's T function: the probability that X > h and 0 < Y < a X, for
    /// independent standard normal X and Y.
    ///
    /// - **Special values**: atan(a) / 2π at h = 0, and P(X > |h|) / 2 at a = ∞.
    /// - **Tested accuracy**: 1e-14 for |h| ≤ 5 and 0.01 ≤ |a| ≤ 10; 1e-12 for
    ///   |h| ≤ 30 and 1e-3 ≤ |a| ≤ 100.
    /// - **Method**: Gauss–Legendre integration for |a| ≤ 1 and a reflection
    ///   formula beyond (D. B. Owen, Ann. Math. Statist. 27, 1956).
    ///
    /// ```
    /// use scoria_special::owens_t;
    ///
    /// assert!((owens_t(0.0_f64, 1.0) - 0.125).abs() < 1e-16);
    /// ```
    owens_t(h, a) = owens_t_f64;

    /// The survival function of the Kolmogorov distribution, the limit of
    /// √n Dₙ in the two-sided Kolmogorov–Smirnov test.
    ///
    /// - **Special values**: 1 for y ≤ 0 and 0 at ∞.
    /// - **Tested accuracy**: 1e-14 for 0.1 ≤ y ≤ 3; 1e-12 for y ≤ 18.
    /// - **Method**: theta series, in the form that converges faster
    ///   (DLMF 20.7.32).
    ///
    /// ```
    /// use scoria_special::kolmogorov;
    ///
    /// assert!((kolmogorov(1.3580986393225505_f64) - 0.05).abs() < 1e-14);
    /// ```
    kolmogorov(y) = kolmogorov_f64;

    /// The inverse of [`kolmogorov`]: the critical value for a significance p.
    ///
    /// - **Special values**: ∞ at 0 and 0 at 1; NaN outside \[0, 1\].
    /// - **Tested accuracy**: [`kolmogorov`] recovers p ≥ 1e-100 within 1e-12.
    /// - **Method**: Newton iteration on the logarithm of the smaller tail.
    ///
    /// ```
    /// use scoria_special::kolmogi;
    ///
    /// assert!((kolmogi(0.05_f64) - 1.3580986393225505).abs() < 1e-13);
    /// ```
    kolmogi(p) = kolmogi_f64;
}
