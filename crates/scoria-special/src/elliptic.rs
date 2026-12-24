//! Elliptic integrals and functions, built on Carlson's symmetric forms.
//!
//! Source of the duplication algorithms: B. C. Carlson, "Numerical computation
//! of real or complex elliptic integrals", Numerical Algorithms 10 (1995), and
//! DLMF 19.36.

use crate::coefficients_more::{
    ELLIPE_1, ELLIPE_LANDEN, ELLIPE_LOG, ELLIPK_1, ELLIPK_LANDEN, ELLIPK_LOG,
};
use crate::util::{fitted, real_functions};
use scoria_core::Real;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

/// Deviations from the mean below this make the series below accurate.
const SERIES_RANGE: f64 = 0.005;

/// A power of 4 that brings x close to 1.
fn power_of_4(x: f64) -> f64 {
    // The bound keeps the factor finite for subnormal x.
    let exponent = ((x.log2() * 0.5).round() as i32).max(-505);
    // Two factors, since one could be subnormal.
    let half = exponent / 2;
    4.0_f64.powi(-half) * 4.0_f64.powi(half - exponent)
}

/// x * scale, where a nonzero x stays nonzero. The duplication would not end if
/// two arguments underflowed. The integrals depend on such an extreme ratio
/// mostly through its logarithm.
fn rescaled(x: f64, scale: f64) -> f64 {
    if x == 0.0 { 0.0 } else { (x * scale).max(f64::MIN_POSITIVE) }
}

/// Whether both arguments are zero, for integrals that diverge there.
fn two_zeros(x: f64, y: f64, z: f64) -> bool {
    [x, y, z].iter().filter(|&&v| v == 0.0).count() >= 2
}

fn elliprc_f64(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if y == 0.0 {
        return f64::INFINITY;
    }
    if x == f64::INFINITY || y.is_infinite() {
        return 0.0;
    }
    if y < 0.0 {
        // Principal value, DLMF 19.2.20.
        return (x / (x - y)).sqrt() * elliprc_f64(x - y, -y);
    }
    if x == 0.0 {
        return FRAC_PI_2 / y.sqrt();
    }
    // DLMF 19.2.18 and 19.2.19.
    let d = (y - x).abs().sqrt();
    if d == 0.0 {
        1.0 / x.sqrt()
    } else if x < y {
        (d / x.sqrt()).atan() / d
    } else {
        (d / y.sqrt()).asinh() / d
    }
}

pub(crate) fn elliprf_f64(x: f64, y: f64, z: f64) -> f64 {
    if x.is_nan() || y.is_nan() || z.is_nan() || x.min(y).min(z) < 0.0 {
        return f64::NAN;
    }
    if two_zeros(x, y, z) {
        return f64::INFINITY;
    }
    let largest = x.max(y).max(z);
    if largest == f64::INFINITY {
        return 0.0;
    }
    let scale = power_of_4(largest);
    let (mut x, mut y, mut z) = (rescaled(x, scale), rescaled(y, scale), rescaled(z, scale));
    loop {
        let mean = (x + y + z) / 3.0;
        let (dx, dy) = ((mean - x) / mean, (mean - y) / mean);
        let dz = -(dx + dy);
        if dx.abs().max(dy.abs()).max(dz.abs()) < SERIES_RANGE || !mean.is_normal() {
            // DLMF 19.36.1.
            let e2 = dx * dy - dz * dz;
            let e3 = dx * dy * dz;
            let series = 1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0
                - 3.0 * e2 * e3 / 44.0
                - 5.0 * e2 * e2 * e2 / 208.0
                + 3.0 * e3 * e3 / 104.0
                + e2 * e2 * e3 / 16.0;
            return series / mean.sqrt() * scale.sqrt();
        }
        let (rx, ry, rz) = (x.sqrt(), y.sqrt(), z.sqrt());
        let lambda = rx * ry + ry * rz + rz * rx;
        (x, y, z) = (0.25 * (x + lambda), 0.25 * (y + lambda), 0.25 * (z + lambda));
    }
}

/// The series of DLMF 19.36.2, shared by R_D and R_J.
fn fifth_symmetric(e2: f64, e3: f64, e4: f64, e5: f64) -> f64 {
    1.0 - 3.0 * e2 / 14.0 + e3 / 6.0 + 9.0 * e2 * e2 / 88.0 - 3.0 * e4 / 22.0 - 9.0 * e2 * e3 / 52.0
        + 3.0 * e5 / 26.0
        - e2 * e2 * e2 / 16.0
        + 3.0 * e3 * e3 / 40.0
        + 3.0 * e2 * e4 / 20.0
        + 45.0 * e2 * e2 * e3 / 272.0
        - 9.0 * (e3 * e4 + e2 * e5) / 68.0
}

pub(crate) fn elliprd_f64(x: f64, y: f64, z: f64) -> f64 {
    if x.is_nan() || y.is_nan() || z.is_nan() || x.min(y).min(z) < 0.0 {
        return f64::NAN;
    }
    if (x == 0.0 && y == 0.0) || z == 0.0 {
        return f64::INFINITY;
    }
    let largest = x.max(y).max(z);
    if largest == f64::INFINITY {
        return 0.0;
    }
    let scale = power_of_4(largest);
    let (mut x, mut y, mut z) = (rescaled(x, scale), rescaled(y, scale), rescaled(z, scale));
    let (mut sum, mut power) = (0.0, 1.0);
    loop {
        let mean = (x + y + 3.0 * z) / 5.0;
        let (dx, dy) = ((mean - x) / mean, (mean - y) / mean);
        let dz = -(dx + dy) / 3.0;
        if dx.abs().max(dy.abs()).max(dz.abs()) < SERIES_RANGE || !mean.is_normal() {
            let (xy, z2) = (dx * dy, dz * dz);
            let e2 = xy - 6.0 * z2;
            let e3 = (3.0 * xy - 8.0 * z2) * dz;
            let e4 = 3.0 * (xy - z2) * z2;
            let e5 = xy * z2 * dz;
            let last = power * fifth_symmetric(e2, e3, e4, e5) / (mean * mean.sqrt());
            return (3.0 * sum + last) * scale * scale.sqrt();
        }
        let (rx, ry, rz) = (x.sqrt(), y.sqrt(), z.sqrt());
        let lambda = rx * ry + ry * rz + rz * rx;
        sum += power / (rz * (z + lambda));
        power *= 0.25;
        (x, y, z) = (0.25 * (x + lambda), 0.25 * (y + lambda), 0.25 * (z + lambda));
    }
}

fn elliprj_f64(x: f64, y: f64, z: f64, p: f64) -> f64 {
    if x.is_nan() || y.is_nan() || z.is_nan() || x.min(y).min(z) < 0.0 || p.is_nan() || p < 0.0 {
        return f64::NAN;
    }
    if two_zeros(x, y, z) || p == 0.0 {
        return f64::INFINITY;
    }
    let largest = x.max(y).max(z).max(p);
    if largest == f64::INFINITY {
        return 0.0;
    }
    let scale = power_of_4(largest);
    let (mut x, mut y, mut z, mut p) =
        (rescaled(x, scale), rescaled(y, scale), rescaled(z, scale), rescaled(p, scale));
    let (mut sum, mut power) = (0.0, 1.0);
    loop {
        let mean = (x + y + z + 2.0 * p) / 5.0;
        let (dx, dy, dz) = ((mean - x) / mean, (mean - y) / mean, (mean - z) / mean);
        let dp = -0.5 * (dx + dy + dz);
        let deviation = dx.abs().max(dy.abs()).max(dz.abs()).max(dp.abs());
        if deviation < SERIES_RANGE || !mean.is_normal() {
            let (xyz, p2) = (dx * dy * dz, dp * dp);
            let e2 = dx * dy + dx * dz + dy * dz - 3.0 * p2;
            let e3 = xyz + 2.0 * e2 * dp + 4.0 * p2 * dp;
            let e4 = (2.0 * xyz + e2 * dp + 3.0 * p2 * dp) * dp;
            let e5 = xyz * p2;
            let last = power * fifth_symmetric(e2, e3, e4, e5) / (mean * mean.sqrt());
            return (6.0 * sum + last) * scale * scale.sqrt();
        }
        let (rx, ry, rz, rp) = (x.sqrt(), y.sqrt(), z.sqrt(), p.sqrt());
        let lambda = rx * ry + ry * rz + rz * rx;
        let d = (rp + rx) * (rp + ry) * (rp + rz);
        // 1 + (p - x) (p - y) (p - z) / d^2 as 1 - (1 - a) (1 - b) (1 - c), which
        // does not cancel for small p.
        let part = |root: f64| 2.0 * rp / (rp + root);
        let join = |a: f64, b: f64| a * (1.0 - b) + b;
        let argument = join(join(part(rx), part(ry)), part(rz));
        sum += power / d * elliprc_f64(1.0, argument);
        power *= 0.25;
        (x, y, z, p) =
            (0.25 * (x + lambda), 0.25 * (y + lambda), 0.25 * (z + lambda), 0.25 * (p + lambda));
    }
}

fn elliprg_f64(x: f64, y: f64, z: f64) -> f64 {
    if x.is_nan() || y.is_nan() || z.is_nan() || x.min(y).min(z) < 0.0 {
        return f64::NAN;
    }
    let mut sorted = [x, y, z];
    sorted.sort_by(f64::total_cmp);
    let [low, middle, high] = sorted;
    if high == f64::INFINITY {
        return high;
    }
    if middle == 0.0 {
        return 0.5 * high.sqrt();
    }
    let scale = power_of_4(high);
    let (low, middle) = (rescaled(low, scale), rescaled(middle, scale));
    let high = high * scale;
    // DLMF 19.21.10 with the middle argument last, so that no term is negative.
    let sum = middle * elliprf_f64(low, high, middle)
        + (middle - low) * (high - middle) / 3.0 * elliprd_f64(low, high, middle)
        + (low * (high / middle)).sqrt();
    0.5 * sum / scale.sqrt()
}

fn agm_f64(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        return f64::NAN;
    }
    if a < 0.0 && b < 0.0 {
        return -agm_f64(-a, -b);
    }
    if a < 0.0 || b < 0.0 || (a.max(b) == f64::INFINITY && a.min(b) == 0.0) {
        return f64::NAN;
    }
    if a.min(b) == 0.0 {
        return 0.0;
    }
    if a.max(b) == f64::INFINITY {
        return f64::INFINITY;
    }
    let (mut a, mut b) = (a, b);
    // The relative difference is squared each time, so one more mean is enough.
    // The limit only matters for subnormal numbers, which cannot get that close.
    for _ in 0..60 {
        if (a - b).abs() <= 1e-8 * a {
            break;
        }
        (a, b) = (0.5 * a + 0.5 * b, a.sqrt() * b.sqrt());
    }
    0.5 * a + 0.5 * b
}

/// Between this and its reciprocal, one Landen step leaves a small modulus.
const LANDEN_MIN: f64 = 0.0625;

/// k' = sqrt(p) and the squared modulus after an ascending Landen step from
/// m = 1 - p (DLMF 19.8.12), which is at most 0.36 from LANDEN_MIN to its
/// reciprocal.
fn landen(p: f64) -> (f64, f64) {
    let root = p.sqrt();
    let modulus = (1.0 - p) / ((1.0 + root) * (1.0 + root));
    (root, modulus * modulus)
}

/// A polynomial fitted on [0, LANDEN_MIN].
fn end_fit(coefficients: &[f64], p: f64) -> f64 {
    fitted(coefficients, 0.0, LANDEN_MIN, p)
}

pub(crate) fn ellipkm1_f64(p: f64) -> f64 {
    if (LANDEN_MIN..=1.0 / LANDEN_MIN).contains(&p) {
        let (root, z) = landen(p);
        // The constant term stands apart to make m = 0 exact.
        (PI + z * fitted(&ELLIPK_LANDEN, 0.0, 0.36, z)) / (1.0 + root)
    } else if p.is_nan() || p < 0.0 {
        f64::NAN
    } else if p == 0.0 {
        f64::INFINITY
    } else if p > 1.0 {
        // DLMF 19.7.2 for negative m.
        if p == f64::INFINITY { 0.0 } else { ellipkm1_f64(1.0 / p) / p.sqrt() }
    } else {
        // DLMF 19.12.1 has the logarithm.
        end_fit(&ELLIPK_1, p) - p.ln() * end_fit(&ELLIPK_LOG, p)
    }
}

fn ellipk_f64(m: f64) -> f64 {
    ellipkm1_f64(1.0 - m)
}

fn ellipe_f64(m: f64) -> f64 {
    let p = 1.0 - m;
    if (LANDEN_MIN..=1.0 / LANDEN_MIN).contains(&p) {
        // Ivory's series: J. Ivory, Trans. R. Soc. Edinburgh 4 (1798).
        let (root, z) = landen(p);
        (1.0 + root) * (FRAC_PI_4 + z * fitted(&ELLIPE_LANDEN, 0.0, 0.36, z))
    } else if p.is_nan() || p < 0.0 {
        f64::NAN
    } else if p == 0.0 {
        1.0
    } else if p == f64::INFINITY {
        p
    } else if p > 1.0 {
        // DLMF 19.7.2 for negative m.
        p.sqrt() * ellipe_end(1.0 / p)
    } else {
        ellipe_end(p)
    }
}

/// E(1 - p) for 0 < p <= LANDEN_MIN.
fn ellipe_end(p: f64) -> f64 {
    // DLMF 19.12.2 has the logarithm.
    end_fit(&ELLIPE_1, p) - p * p.ln() * end_fit(&ELLIPE_LOG, p)
}

/// An amplitude phi >= 0 as n pi +- r with 0 <= r <= pi / 2.
struct Amplitude {
    turns: f64,
    sign: f64,
    sin: f64,
    cos: f64,
}

fn reduce(phi: f64) -> Amplitude {
    let (sin, cos) = phi.sin_cos();
    let mut turns = (phi / PI).round();
    // sin and cos are accurate, so they decide next to odd multiples of pi / 2.
    let parity = |n: f64| if n % 2.0 == 0.0 { 1.0 } else { -1.0 };
    if parity(turns) * cos < 0.0 {
        turns += if phi / PI > turns { 1.0 } else { -1.0 };
    }
    let sin = parity(turns) * sin;
    Amplitude { turns, sign: 1.0_f64.copysign(sin), sin: sin.abs(), cos: cos.abs() }
}

/// 1 - m sin^2, without cancellation for 0 <= m <= 1.
fn delta_squared(m: f64, sin: f64, cos: f64) -> f64 {
    if m > 0.0 { cos * cos + (1.0 - m) * sin * sin } else { 1.0 - m * sin * sin }
}

fn ellipkinc_f64(phi: f64, m: f64) -> f64 {
    if phi.is_nan() || m.is_nan() {
        return f64::NAN;
    }
    if phi == 0.0 || m == 0.0 {
        return phi;
    }
    if phi < 0.0 {
        return -ellipkinc_f64(-phi, m);
    }
    if phi == f64::INFINITY {
        return if m > 1.0 || m == f64::NEG_INFINITY { f64::NAN } else { phi };
    }
    if m == f64::NEG_INFINITY {
        return 0.0;
    }
    let a = reduce(phi);
    let d2 = delta_squared(m, a.sin, a.cos);
    if d2 < 0.0 || (m > 1.0 && a.turns > 0.0) {
        return f64::NAN;
    }
    // DLMF 19.25.5.
    let part = a.sign * a.sin * elliprf_f64(a.cos * a.cos, d2, 1.0);
    if a.turns == 0.0 { part } else { 2.0 * a.turns * ellipk_f64(m) + part }
}

fn ellipeinc_f64(phi: f64, m: f64) -> f64 {
    if phi.is_nan() || m.is_nan() {
        return f64::NAN;
    }
    if phi == 0.0 || m == 0.0 {
        return phi;
    }
    if phi < 0.0 {
        return -ellipeinc_f64(-phi, m);
    }
    if phi == f64::INFINITY || m == f64::NEG_INFINITY {
        return if m > 1.0 { f64::NAN } else { f64::INFINITY };
    }
    let a = reduce(phi);
    let d2 = delta_squared(m, a.sin, a.cos);
    if d2 < 0.0 || (m > 1.0 && a.turns > 0.0) {
        return f64::NAN;
    }
    let (s, c2) = (a.sin, a.cos * a.cos);
    let s3 = s * s * s;
    let part = if m == 1.0 {
        s
    } else if m > 0.0 && m < 1.0 && d2 > 0.0 {
        // DLMF 19.25.10, whose terms are positive for these m.
        let p = 1.0 - m;
        p * s * elliprf_f64(c2, d2, 1.0)
            + m * p / 3.0 * s3 * elliprd_f64(c2, 1.0, d2)
            + m * s * a.cos / d2.sqrt()
    } else {
        // DLMF 19.25.9, whose terms are positive for negative m.
        s * elliprf_f64(c2, d2, 1.0) - m / 3.0 * s3 * elliprd_f64(c2, d2, 1.0)
    };
    if a.turns == 0.0 { a.sign * part } else { 2.0 * a.turns * ellipe_f64(m) + a.sign * part }
}

/// (sn, cn, dn, am).
fn ellipj_f64(u: f64, m: f64) -> (f64, f64, f64, f64) {
    if !u.is_finite() || !(0.0..=1.0).contains(&m) {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    }
    if m == 1.0 {
        let sech = 1.0 / u.cosh();
        return (u.tanh(), sech, sech, u.sinh().atan());
    }
    // Descending Landen transformation, DLMF 22.20(ii).
    let mut ratios = [0.0; 16];
    let (mut a, mut b, mut c, mut steps) = (1.0_f64, (1.0 - m).sqrt(), m.sqrt(), 0);
    while c > 1e-17 * a && steps < ratios.len() {
        let mean = 0.5 * (a + b);
        b = (a * b).sqrt();
        c = c * c / (4.0 * mean);
        a = mean;
        ratios[steps] = c / a;
        steps += 1;
    }
    let mut phi = f64::from(1_u32 << steps) * a * u;
    for ratio in ratios[..steps].iter().rev() {
        phi = 0.5 * (phi + (ratio * phi.sin()).asin());
    }
    let (sn, cn) = phi.sin_cos();
    (sn, cn, (cn * cn + (1.0 - m) * sn * sn).sqrt(), phi)
}

real_functions! {
    /// Carlson's degenerate integral R_C(x, y).
    ///
    /// For y < 0 this is the principal value.
    ///
    /// - **Special values**: ∞ at y = 0, where SciPy returns NaN; 0 at infinite
    ///   arguments; NaN for x < 0.
    /// - **Tested accuracy**: 1e-14 for 0.01 ≤ x, |y| ≤ 100; 1e-12 for
    ///   1e-50 ≤ x, y ≤ 1e50.
    /// - **Method**: elementary functions (DLMF 19.2.18 to 19.2.20).
    ///
    /// ```
    /// use scoria_special::elliprc;
    ///
    /// assert!((elliprc(0.0_f64, 0.25) - std::f64::consts::PI).abs() < 1e-15);
    /// ```
    elliprc(x, y) = elliprc_f64;

    /// Carlson's symmetric integral of the first kind R_F(x, y, z).
    ///
    /// - **Special values**: ∞ if two arguments are 0, and 0 if one is infinite;
    ///   NaN for negative arguments.
    /// - **Tested accuracy**: 1e-14 for 0.01 ≤ x, y, z ≤ 100, with x = 0
    ///   included; 1e-12 for 1e-50 to 1e50.
    /// - **Method**: duplication (DLMF 19.36.1).
    ///
    /// ```
    /// use scoria_special::elliprf;
    ///
    /// assert!((elliprf(4.0_f64, 4.0, 4.0) - 0.5).abs() < 1e-15);
    /// ```
    elliprf(x, y, z) = elliprf_f64;

    /// Carlson's integral of the second kind R_D(x, y, z), symmetric in x and y.
    ///
    /// - **Special values**: ∞ if x and y are 0 or if z is 0; 0 if an argument is
    ///   infinite; NaN for negative arguments.
    /// - **Tested accuracy**: as [`elliprf`].
    /// - **Method**: duplication (DLMF 19.36.2).
    ///
    /// ```
    /// use scoria_special::elliprd;
    ///
    /// assert!((elliprd(4.0_f64, 4.0, 4.0) - 0.125).abs() < 1e-15);
    /// ```
    elliprd(x, y, z) = elliprd_f64;

    /// Carlson's symmetric integral of the second kind R_G(x, y, z).
    ///
    /// - **Special values**: √z / 2 if x and y are 0; ∞ if an argument is
    ///   infinite; NaN for negative arguments.
    /// - **Tested accuracy**: as [`elliprf`].
    /// - **Method**: [`elliprf`] and [`elliprd`] without cancellation
    ///   (DLMF 19.21.10).
    ///
    /// ```
    /// use scoria_special::elliprg;
    ///
    /// assert!((elliprg(4.0_f64, 4.0, 4.0) - 2.0).abs() < 1e-14);
    /// ```
    elliprg(x, y, z) = elliprg_f64;

    /// Carlson's symmetric integral of the third kind R_J(x, y, z, p), for
    /// p > 0.
    ///
    /// - **Special values**: ∞ if two of x, y and z are 0, and at p = 0, where
    ///   SciPy returns NaN; 0 if an argument is infinite; NaN for negative x, y
    ///   or z.
    /// - **Tested accuracy**: 1e-14 for 0.01 to 100; 1e-12 for 1e-10 to 1e10.
    /// - **Method**: duplication (DLMF 19.36.2 and Carlson 1995).
    /// - **Difference from SciPy**: p < 0 gives NaN, not the principal value.
    ///
    /// ```
    /// use scoria_special::elliprj;
    ///
    /// assert!((elliprj(4.0_f64, 4.0, 4.0, 4.0) - 0.125).abs() < 1e-15);
    /// ```
    elliprj(x, y, z, p) = elliprj_f64;

    /// The arithmetic–geometric mean of a and b.
    ///
    /// - **Special values**: 0 if one argument is 0; NaN for opposite signs.
    /// - **Tested accuracy**: 1e-14 for 1e-3 ≤ a, b ≤ 1e3; 1e-12 for
    ///   1e-150 ≤ a, b ≤ 1e150.
    /// - **Method**: its definition (DLMF 19.8.1).
    ///
    /// ```
    /// use scoria_special::agm;
    ///
    /// assert!((agm(1.0_f64, 2.0_f64.sqrt()) - 1.1981402347355922).abs() < 1e-15);
    /// ```
    agm(a, b) = agm_f64;

    /// The complete elliptic integral of the first kind K(m), where m = k² is
    /// the parameter.
    ///
    /// - **Special values**: ∞ at 1 and 0 at −∞; NaN for m > 1.
    /// - **Tested accuracy**: 1e-14 for −10 ≤ m < 1; 1e-12 for m ≥ −1e100.
    /// - **Method**: a Landen step and a Chebyshev fit; next to m = 1 and for
    ///   m < −15, fits with the logarithm split off (DLMF 19.8.12, 19.7.2,
    ///   19.12.1).
    ///
    /// ```
    /// use scoria_special::ellipk;
    ///
    /// assert!((ellipk(0.5_f64) - 1.8540746773013719).abs() < 1e-15);
    /// ```
    ellipk(m) = ellipk_f64;

    /// K(1 − p), accurate where the parameter is close to 1.
    ///
    /// - **Special values**: ∞ at 0; NaN for p < 0.
    /// - **Tested accuracy**: 1e-14 for 1e-10 ≤ p ≤ 1; 1e-12 for p ≥ 1e-300.
    /// - **Method**: as [`ellipk`].
    ///
    /// ```
    /// use scoria_special::ellipkm1;
    ///
    /// // K(1 - p) tends to ln(4 / sqrt(p)).
    /// assert!((ellipkm1(1e-40_f64) / (4e20_f64).ln() - 1.0).abs() < 1e-15);
    /// ```
    ellipkm1(p) = ellipkm1_f64;

    /// The complete elliptic integral of the second kind E(m), where m = k² is
    /// the parameter.
    ///
    /// - **Special values**: 1 at 1 and ∞ at −∞; NaN for m > 1.
    /// - **Tested accuracy**: as [`ellipk`].
    /// - **Method**: as [`ellipk`] (DLMF 19.7.2, 19.12.2).
    ///
    /// ```
    /// use scoria_special::ellipe;
    ///
    /// assert!((ellipe(0.5_f64) - 1.3506438810476755).abs() < 1e-15);
    /// ```
    ellipe(m) = ellipe_f64;

    /// The incomplete elliptic integral of the first kind F(φ | m).
    ///
    /// - **Special values**: ±∞ at φ = ±∞, and for m = 1 beyond |φ| = π / 2; NaN
    ///   for m > 1 where the integrand is not real.
    /// - **Tested accuracy**: 1e-14 for |φ| < π / 2 and −10 ≤ m ≤ 1; 1e-12 for
    ///   |φ| ≤ 30.
    /// - **Method**: [`elliprf`] after reducing φ (DLMF 19.25.5, 19.2.10).
    /// - **Difference from SciPy**: for m = 1 the `f64` closest to π / 2 is not
    ///   treated as a pole. For m > 1 the integral is evaluated where it is
    ///   real, as SciPy returns NaN.
    ///
    /// ```
    /// use scoria_special::ellipkinc;
    ///
    /// assert_eq!(ellipkinc(0.75_f64, 0.0), 0.75);
    /// ```
    ellipkinc(phi, m) = ellipkinc_f64;

    /// The incomplete elliptic integral of the second kind E(φ | m).
    ///
    /// - **Special values**: ±∞ at φ = ±∞; NaN for m > 1 where the integrand is
    ///   not real.
    /// - **Tested accuracy**: as [`ellipkinc`].
    /// - **Method**: [`elliprf`] and [`elliprd`] after reducing φ, without
    ///   cancellation for m ≤ 1 (DLMF 19.25.9, 19.25.10).
    /// - **Difference from SciPy**: as [`ellipkinc`] for m > 1.
    ///
    /// ```
    /// use scoria_special::ellipeinc;
    ///
    /// assert_eq!(ellipeinc(0.5_f64, 1.0), 0.5_f64.sin());
    /// ```
    ellipeinc(phi, m) = ellipeinc_f64;
}

/// The Jacobi elliptic functions (sn, cn, dn, ph) of argument u and parameter
/// m, where ph is the amplitude.
///
/// - **Special values**: NaN for m outside \[0, 1\] and for infinite u.
/// - **Tested accuracy**: 1e-14 for |u| ≤ 5 and 0 ≤ m < 1; 1e-12 for |u| ≤ 30.
///   For sn and cn the error is absolute.
/// - **Method**: descending Landen transformation (DLMF 22.20(ii)).
///
/// ```
/// use scoria_special::ellipj;
///
/// let (sn, cn, dn, _) = ellipj(0.8_f64, 0.3);
/// assert!((sn * sn + cn * cn - 1.0).abs() < 1e-15);
/// assert!((dn * dn + 0.3 * sn * sn - 1.0).abs() < 1e-15);
/// ```
pub fn ellipj<T: Real>(u: T, m: T) -> (T, T, T, T) {
    let (sn, cn, dn, ph) = ellipj_f64(u.to_f64(), m.to_f64());
    (T::from_f64(sn), T::from_f64(cn), T::from_f64(dn), T::from_f64(ph))
}
