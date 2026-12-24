//! Orthogonal polynomials and Gaussian quadrature rules.

use crate::beta::beta_f64;
use crate::gamma::gamma_f64;
use ndarray::Array1;
use scoria_core::{Error, Real};
use std::f64::consts::PI;

/// Runs p(k + 1) = a(k) p(k) - b(k) p(k - 1) from p(0) = 1 and p(-1) = 0, and
/// returns p(n). Rescaling on the way means that only the result can overflow.
fn recurrence(n: u32, step: impl Fn(f64) -> (f64, f64)) -> f64 {
    /// Above this degree, a NaN should end the loop early.
    const SHORT: u32 = 1_000;
    if n <= SHORT {
        // Without a check per step. Once a value overflows, no later one is
        // finite, so the last one tells.
        let (mut previous, mut current, mut k) = (0.0_f64, 1.0_f64, 0.0);
        for _ in 0..n {
            let (a, b) = step(k);
            k += 1.0;
            (previous, current) = (current, a * current - b * previous);
        }
        if current.is_finite() {
            return current;
        }
    }
    // 2^400, so that scaling is exact.
    const BIG: f64 = 2.582_249_878_086_908_6e120;
    let (mut previous, mut current, mut scale) = (0.0_f64, 1.0_f64, 0_u32);
    let mut k = 0.0;
    for _ in 0..n {
        let (a, b) = step(k);
        k += 1.0;
        (previous, current) = (current, a * current - b * previous);
        if current.is_nan() {
            break;
        }
        if current.abs() > BIG {
            previous /= BIG;
            current /= BIG;
            scale += 1;
        }
    }
    // Three factors reach the largest f64 from the smallest scaled value.
    (0..scale.min(8)).fold(current, |value, _| value * BIG)
}

/// The value of a polynomial of degree n >= 1 at an infinite x, from the sign of
/// its leading coefficient.
fn at_infinity(n: u32, x: f64, leading: f64) -> f64 {
    if n == 0 {
        1.0
    } else if n.is_multiple_of(2) {
        leading * f64::INFINITY
    } else {
        leading * x
    }
}

/// Defines polynomials whose recurrence holds for every finite x.
macro_rules! polynomials {
    ($($(#[$meta:meta])* $name:ident($n:ident $(, $p:ident)*; $x:ident) $leading:expr, $step:expr;)*) => {$(
        $(#[$meta])*
        pub fn $name<T: Real>($n: u32 $(, $p: T)*, $x: T) -> T {
            $(let $p = $p.to_f64();)*
            let $x = $x.to_f64();
            T::from_f64(if $x.is_infinite() $(&& !$p.is_nan())* {
                at_infinity($n, $x, $leading)
            } else if $x.is_nan() $(|| $p.is_nan())* {
                f64::NAN
            } else {
                recurrence($n, $step)
            })
        }
    )*};
}

polynomials! {
    /// The Legendre polynomial Pₙ(x). The cost is proportional to n.
    ///
    /// - **Tested accuracy**: 1e-13 for n ≤ 30 and −1 ≤ x ≤ 3; 1e-11 for n ≤ 300
    ///   and |x| ≤ 1. It is relative to the larger of Pₙ(x) and Pₙ₋₁(x), since
    ///   Pₙ has zeros.
    /// - **Method**: recurrence (DLMF 18.9.1).
    /// - **Difference from SciPy**: the degree is a non-negative integer.
    ///
    /// ```
    /// use scoria_special::eval_legendre;
    ///
    /// assert_eq!(eval_legendre(2, 0.5_f64), -0.125);
    /// ```
    eval_legendre(n; x) 1.0, |k| {
            let inverse = 1.0 / (k + 1.0);
            ((2.0 * k + 1.0) * x * inverse, k * inverse)
        };

    /// The physicists' Hermite polynomial Hₙ(x). The cost is proportional to n.
    ///
    /// - **Tested accuracy**: 1e-13 for n ≤ 30 and |x| ≤ 8; 1e-11 for n ≤ 120 and
    ///   |x| ≤ 15, relative to √(n + 1) times the larger of Hₙ(x) and Hₙ₋₁(x).
    /// - **Method**: recurrence (DLMF 18.9.1).
    /// - **Difference from SciPy**: the degree is a non-negative integer.
    ///
    /// ```
    /// use scoria_special::eval_hermite;
    ///
    /// assert_eq!(eval_hermite(3, 1.0_f64), 8.0 - 12.0);
    /// ```
    eval_hermite(n; x) 1.0, |k| (2.0 * x, 2.0 * k);

    /// The probabilists' Hermite polynomial Heₙ(x). The cost is proportional to
    /// n.
    ///
    /// - **Tested accuracy**: as [`eval_hermite`].
    /// - **Method**: recurrence (DLMF 18.9.1).
    /// - **Difference from SciPy**: the degree is a non-negative integer.
    ///
    /// ```
    /// use scoria_special::eval_hermitenorm;
    ///
    /// assert_eq!(eval_hermitenorm(3, 2.0_f64), 8.0 - 6.0);
    /// ```
    eval_hermitenorm(n; x) 1.0, |k| (x, k);

    /// The Laguerre polynomial Lₙ(x). The cost is proportional to n.
    ///
    /// - **Tested accuracy**: 1e-13 for n ≤ 30 and 0 ≤ x ≤ 60; 1e-11 for n ≤ 300
    ///   and x ≤ 100, relative to the larger of Lₙ(x) and Lₙ₋₁(x).
    /// - **Method**: recurrence (DLMF 18.9.1).
    /// - **Difference from SciPy**: the degree is a non-negative integer.
    ///
    /// ```
    /// use scoria_special::eval_laguerre;
    ///
    /// assert_eq!(eval_laguerre(2, 2.0_f64), 1.0 - 4.0 + 2.0);
    /// ```
    eval_laguerre(n; x) if n.is_multiple_of(2) { 1.0 } else { -1.0 },
        |k| {
            let inverse = 1.0 / (k + 1.0);
            ((2.0 * k + 1.0 - x) * inverse, k * inverse)
        };

    /// The generalized Laguerre polynomial Lₙ⁽ᵅ⁾(x). The cost is proportional to
    /// n.
    ///
    /// - **Tested accuracy**: as [`eval_laguerre`], for −0.4 ≤ α ≤ 5.
    /// - **Method**: recurrence (DLMF 18.9.1).
    /// - **Differences from SciPy**: the degree is a non-negative integer. α ≤ −1
    ///   is evaluated too, where SciPy returns NaN.
    ///
    /// ```
    /// use scoria_special::eval_genlaguerre;
    ///
    /// assert_eq!(eval_genlaguerre(1, 2.0_f64, 0.5), 2.5);
    /// ```
    eval_genlaguerre(n, alpha; x) if n.is_multiple_of(2) { 1.0 } else { -1.0 },
        |k| {
            let inverse = 1.0 / (k + 1.0);
            ((2.0 * k + 1.0 + alpha - x) * inverse, (k + alpha) * inverse)
        };

    /// The Gegenbauer polynomial Cₙ⁽ᵅ⁾(x). The cost is proportional to n.
    ///
    /// - **Special values**: for α = 0 it is 0 for every n ≥ 1, and 1 for n = 0,
    ///   where SciPy returns 0.
    /// - **Tested accuracy**: as [`eval_legendre`], for −0.4 ≤ α ≤ 5 and |x| ≤ 1.
    /// - **Method**: recurrence (DLMF 18.9.1).
    /// - **Difference from SciPy**: the degree is a non-negative integer.
    ///
    /// ```
    /// use scoria_special::{eval_gegenbauer, eval_legendre};
    ///
    /// let p = eval_legendre(5, 0.3_f64);
    /// assert!((eval_gegenbauer(5, 0.5, 0.3) - p).abs() < 1e-15);
    /// ```
    eval_gegenbauer(n, alpha; x) if alpha > 0.0 { 1.0 } else { f64::NAN },
        |k| {
            let inverse = 1.0 / (k + 1.0);
            (2.0 * (k + alpha) * x * inverse, (k + 2.0 * alpha - 1.0) * inverse)
        };

    /// The Jacobi polynomial Pₙ⁽ᵅ·ᵝ⁾(x) for α, β > −1. The cost is proportional
    /// to n.
    ///
    /// - **Tested accuracy**: as [`eval_legendre`], for −0.4 ≤ α, β ≤ 5 and
    ///   |x| ≤ 1.
    /// - **Method**: recurrence (DLMF 18.9.2).
    /// - **Differences from SciPy**: the degree is a non-negative integer. For
    ///   α or β ≤ −1 the result may be NaN.
    ///
    /// ```
    /// use scoria_special::{eval_jacobi, eval_legendre};
    ///
    /// let p = eval_legendre(5, 0.3_f64);
    /// assert!((eval_jacobi(5, 0.0, 0.0, 0.3) - p).abs() < 1e-15);
    /// ```
    eval_jacobi(n, alpha, beta; x) if alpha > -1.0 && beta > -1.0 { 1.0 } else { f64::NAN },
        |k| {
            let sum = alpha + beta;
            if k == 0.0 {
                return (0.5 * (sum + 2.0) * x + 0.5 * (alpha - beta), 0.0);
            }
            let s = 2.0 * k + sum;
            let lead = 2.0 * (k + 1.0) * (k + sum + 1.0);
            let a = (s + 1.0) * ((s + 2.0) * x + (alpha - beta) * sum / s) / lead;
            (a, 2.0 * (k + alpha) * (k + beta) * (s + 2.0) / (lead * s))
        };
}

/// (T_n(x), U_n(x)) by doubling the degree, in O(log n) steps.
fn chebyshev(n: u32, x: f64) -> (f64, f64) {
    if x.is_nan() {
        return (x, x);
    }
    if x.is_infinite() {
        let value = at_infinity(n, x, 1.0);
        return (value, value);
    }
    // T_k, T_(k+1) and U_k for the leading bits k of n. DLMF 18.18.21.
    let (mut t, mut next, mut u) = (1.0, x, 1.0);
    for bit in (0..u32::BITS - n.leading_zeros()).rev() {
        if n >> bit & 1 == 0 {
            (t, next, u) = (2.0 * t * t - 1.0, 2.0 * t * next - x, 2.0 * t * u - 1.0);
        } else {
            (t, next, u) = (2.0 * t * next - x, 2.0 * next * next - 1.0, 2.0 * next * u);
        }
    }
    (t, u)
}

/// The Chebyshev polynomial of the first kind Tₙ(x).
///
/// - **Tested accuracy**: 1e-13 for n ≤ 30 and −1 ≤ x ≤ 3; 1e-11 for n ≤ 300 and
///   |x| ≤ 1, relative to the larger of Tₙ(x) and Tₙ₋₁(x).
/// - **Method**: doubling formulas (DLMF 18.18.21), in O(log n) steps.
/// - **Difference from SciPy**: the degree is a non-negative integer.
///
/// ```
/// use scoria_special::eval_chebyt;
///
/// assert_eq!(eval_chebyt(3, 2.0_f64), 26.0);
/// ```
pub fn eval_chebyt<T: Real>(n: u32, x: T) -> T {
    T::from_f64(chebyshev(n, x.to_f64()).0)
}

/// The Chebyshev polynomial of the second kind Uₙ(x).
///
/// - **Tested accuracy**: as [`eval_chebyt`].
/// - **Method**: as [`eval_chebyt`].
/// - **Difference from SciPy**: the degree is a non-negative integer.
///
/// ```
/// use scoria_special::eval_chebyu;
///
/// assert_eq!(eval_chebyu(3, 2.0_f64), 56.0);
/// ```
pub fn eval_chebyu<T: Real>(n: u32, x: T) -> T {
    T::from_f64(chebyshev(n, x.to_f64()).1)
}

/// The nodes, in ascending order, and weights of a quadrature rule.
pub type Rule = (Array1<f64>, Array1<f64>);

/// A symmetric tridiagonal matrix whose eigenvalues are the nodes, from the
/// recurrence of the orthonormal polynomials.
struct JacobiMatrix {
    diagonal: Vec<f64>,
    /// Off-diagonal entries; entry k couples k - 1 and k, and entry 0 is unused.
    coupling: Vec<f64>,
    /// The integral of the weight function.
    mass: f64,
}

/// The largest exact power of two used to rescale growing polynomials.
const RESCALE: f64 = 1.340_780_792_994_259_7e154;

impl JacobiMatrix {
    /// The number of eigenvalues below x, from the signs of the Sturm sequence.
    fn count_below(&self, x: f64) -> usize {
        let (mut count, mut q) = (0, 1.0_f64);
        for (d, b) in self.diagonal.iter().zip(&self.coupling) {
            q = d - x - b * b / q;
            if q == 0.0 {
                q = f64::MIN_POSITIVE;
            }
            count += usize::from(q < 0.0);
        }
        count
    }

    /// The Newton step -p_n / p_n' at x, and the weight if x is a node.
    fn step_and_weight(&self, x: f64) -> (f64, f64) {
        let n = self.diagonal.len();
        let (mut p0, mut p1) = (0.0_f64, 1.0_f64);
        let (mut d0, mut d1) = (0.0, 0.0);
        let (mut squares, mut scale) = (0.0, 1.0);
        for k in 0..n {
            squares += p1 * p1;
            // The last polynomial is only needed up to a constant factor.
            let next = self.coupling.get(k + 1).copied().unwrap_or(1.0);
            let shifted = x - self.diagonal[k];
            let p2 = (shifted * p1 - self.coupling[k] * p0) / next;
            let d2 = (p1 + shifted * d1 - self.coupling[k] * d0) / next;
            (p0, p1, d0, d1) = (p1, p2, d1, d2);
            if p1.abs() > 1e150 || d1.abs() > 1e150 {
                p0 /= RESCALE;
                p1 /= RESCALE;
                d0 /= RESCALE;
                d1 /= RESCALE;
                squares = squares / RESCALE / RESCALE;
                scale = scale / RESCALE / RESCALE;
            }
        }
        (-p1 / d1, self.mass * (scale / squares))
    }

    /// The node with the given index, by bisection and then guarded Newton steps.
    fn node(&self, index: usize, mut low: f64, mut high: f64) -> f64 {
        // Isolate the node, and come close enough for Newton to converge.
        let (mut below_low, mut below_high) = (0, self.diagonal.len());
        let mut x = 0.5 * (low + high);
        for _ in 0..200 {
            if below_low == index && below_high == index + 1 {
                break;
            }
            let count = self.count_below(x);
            if count <= index {
                (low, below_low) = (x, count);
            } else {
                (high, below_high) = (x, count);
            }
            x = 0.5 * (low + high);
        }
        for _ in 0..100 {
            let step = self.step_and_weight(x).0;
            let target = x + step;
            let inside = target > low && target < high;
            if inside && step.abs() <= 1e-9 * (high - low).min(x.abs()) {
                return target;
            }
            if self.count_below(x) <= index {
                low = x;
            } else {
                high = x;
            }
            let next = if inside { target } else { 0.5 * (low + high) };
            if next == x || step == 0.0 {
                break;
            }
            x = next;
        }
        x
    }

    fn rule(&self, symmetric: bool) -> Rule {
        let n = self.diagonal.len();
        // Gershgorin's theorem bounds the nodes.
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..n {
            let radius = self.coupling[k] + self.coupling.get(k + 1).copied().unwrap_or(0.0);
            low = low.min(self.diagonal[k] - radius);
            high = high.max(self.diagonal[k] + radius);
        }
        let margin = 1e-3 * (high - low).max(1e-3);
        let (mut nodes, mut weights) = (Array1::<f64>::zeros(n), Array1::<f64>::zeros(n));
        for i in 0..n {
            let mirror = n - 1 - i;
            if symmetric && mirror < i {
                nodes[i] = -nodes[mirror];
                weights[i] = weights[mirror];
                continue;
            }
            let center = symmetric && mirror == i;
            nodes[i] = if center { 0.0 } else { self.node(i, low - margin, high + margin) };
            weights[i] = self.step_and_weight(nodes[i]).1;
        }
        (nodes, weights)
    }
}

fn require(valid: bool, argument: &'static str, requirement: &'static str) -> Result<(), Error> {
    if valid { Ok(()) } else { Err(Error::InvalidArgument { argument, requirement }) }
}

fn require_points(n: usize) -> Result<(), Error> {
    // Beyond this the arrays could not be allocated.
    require(n > 0 && n <= isize::MAX as usize / 64, "n", "at least 1 and small enough to allocate")
}

fn jacobi_rule(n: usize, a: f64, b: f64) -> Rule {
    let sum = a + b;
    let diagonal = |k: f64| {
        if a == b {
            0.0
        } else if k == 0.0 {
            (b - a) / (sum + 2.0)
        } else {
            (b - a) * sum / ((2.0 * k + sum) * (2.0 * k + sum + 2.0))
        }
    };
    let square = |k: f64| {
        let s = 2.0 * k + sum;
        if k == 0.0 {
            0.0
        } else if k == 1.0 {
            // A factor that vanishes for a + b = -1 is cancelled here.
            4.0 * (a + 1.0) * (b + 1.0) / (s * s * (s + 1.0))
        } else {
            4.0 * k * (k + a) * (k + b) * (k + sum) / (s * s * (s + 1.0) * (s - 1.0))
        }
    };
    let matrix = JacobiMatrix {
        diagonal: (0..n).map(|k| diagonal(k as f64)).collect(),
        coupling: (0..n).map(|k| square(k as f64).sqrt()).collect(),
        mass: (sum + 1.0).exp2() * beta_f64(a + 1.0, b + 1.0),
    };
    matrix.rule(a == b)
}

fn hermite_rule(n: usize, unit: f64) -> Rule {
    let matrix = JacobiMatrix {
        diagonal: vec![0.0; n],
        coupling: (0..n).map(|k| (k as f64 * unit).sqrt()).collect(),
        mass: (2.0 * PI * unit).sqrt(),
    };
    matrix.rule(true)
}

/// Gauss–Legendre quadrature: nodes and weights for ∫ f(x) dx over \[−1, 1\].
///
/// A rule of n points is exact for polynomials up to degree 2n − 1. Its cost is
/// proportional to n².
///
/// - **Tested accuracy**: 1e-13 for nodes and 1e-11 for weights, for n ≤ 41.
/// - **Method**: Sturm bisection and Newton iteration on the recurrence of the
///   orthonormal polynomials; the weights are Christoffel numbers (DLMF 3.5).
///
/// # Errors
///
/// Fails if n is 0.
///
/// ```
/// use scoria_special::roots_legendre;
///
/// let (x, w) = roots_legendre(5)?;
/// let integral: f64 = x.iter().zip(&w).map(|(x, w)| w * x.exp()).sum();
/// assert!((integral - (1.0_f64.exp() - (-1.0_f64).exp())).abs() < 1e-8);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_legendre(n: usize) -> Result<Rule, Error> {
    require_points(n)?;
    Ok(jacobi_rule(n, 0.0, 0.0))
}

/// Gauss–Chebyshev quadrature of the first kind: nodes and weights for
/// ∫ f(x) / √(1 − x²) dx over \[−1, 1\].
///
/// - **Tested accuracy**: nodes and weights to rounding error.
/// - **Method**: closed form (DLMF 3.5.22, 3.5.23).
///
/// # Errors
///
/// Fails if n is 0.
///
/// ```
/// use scoria_special::roots_chebyt;
///
/// let (x, _) = roots_chebyt(2)?;
/// assert!((x[1] - 0.5_f64.sqrt()).abs() < 1e-15);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_chebyt(n: usize) -> Result<Rule, Error> {
    require_points(n)?;
    let size = n as f64;
    // sin of an odd function of the index makes the nodes exactly symmetric.
    let node = |i| (PI * (2.0 * i as f64 + 1.0 - size) / (2.0 * size)).sin();
    Ok((Array1::from_shape_fn(n, node), Array1::from_elem(n, PI / size)))
}

/// Gauss–Chebyshev quadrature of the second kind: nodes and weights for
/// ∫ f(x) √(1 − x²) dx over \[−1, 1\].
///
/// - **Tested accuracy**: nodes and weights to rounding error.
/// - **Method**: closed form (DLMF 3.5.24, 3.5.25).
///
/// # Errors
///
/// Fails if n is 0.
///
/// ```
/// use scoria_special::roots_chebyu;
///
/// let (x, _) = roots_chebyu(2)?;
/// assert!((x[1] - 0.5).abs() < 1e-15);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_chebyu(n: usize) -> Result<Rule, Error> {
    require_points(n)?;
    let size = n as f64 + 1.0;
    let angle = |i| PI * (2.0 * (i as f64 + 1.0) - size) / (2.0 * size);
    let weight = |i| PI / size * f64::cos(angle(i)).powi(2);
    Ok((Array1::from_shape_fn(n, |i| angle(i).sin()), Array1::from_shape_fn(n, weight)))
}

/// Gauss–Hermite quadrature: nodes and weights for ∫ f(x) e^(−x²) dx over the
/// real line.
///
/// - **Tested accuracy**: as [`roots_legendre`]. For large n the outer weights
///   underflow to 0.
/// - **Method**: as [`roots_legendre`].
///
/// # Errors
///
/// Fails if n is 0.
///
/// ```
/// use scoria_special::roots_hermite;
///
/// // The integral of x^2 e^(-x^2) is sqrt(pi) / 2.
/// let (x, w) = roots_hermite(2)?;
/// let integral: f64 = x.iter().zip(&w).map(|(x, w)| w * x * x).sum();
/// assert!((integral - std::f64::consts::PI.sqrt() / 2.0).abs() < 1e-15);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_hermite(n: usize) -> Result<Rule, Error> {
    require_points(n)?;
    Ok(hermite_rule(n, 0.5))
}

/// Gauss–Hermite quadrature for the probabilists' weight e^(−x²/2).
///
/// - **Tested accuracy**: as [`roots_hermite`].
/// - **Method**: as [`roots_legendre`].
///
/// # Errors
///
/// Fails if n is 0.
///
/// ```
/// use scoria_special::roots_hermitenorm;
///
/// // The variance of a standard normal variable is 1.
/// let (x, w) = roots_hermitenorm(3)?;
/// let variance = x.iter().zip(&w).map(|(x, w)| w * x * x).sum::<f64>() / w.sum();
/// assert!((variance - 1.0).abs() < 1e-14);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_hermitenorm(n: usize) -> Result<Rule, Error> {
    require_points(n)?;
    Ok(hermite_rule(n, 1.0))
}

/// Gauss–Laguerre quadrature: nodes and weights for ∫ f(x) e⁻ˣ dx over
/// \[0, ∞).
///
/// - **Tested accuracy**: as [`roots_legendre`]. For large n the outer weights
///   underflow to 0.
/// - **Method**: as [`roots_legendre`].
///
/// # Errors
///
/// Fails if n is 0.
///
/// ```
/// use scoria_special::roots_laguerre;
///
/// // The integral of x^3 e^-x is 3!.
/// let (x, w) = roots_laguerre(2)?;
/// let integral: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(3)).sum();
/// assert!((integral - 6.0).abs() < 1e-13);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_laguerre(n: usize) -> Result<Rule, Error> {
    roots_genlaguerre(n, 0.0)
}

/// Generalized Gauss–Laguerre quadrature: nodes and weights for
/// ∫ f(x) xᵅ e⁻ˣ dx over \[0, ∞).
///
/// - **Tested accuracy**: as [`roots_laguerre`], for α = −0.5 and 1.5.
/// - **Method**: as [`roots_legendre`].
///
/// # Errors
///
/// Fails if n is 0, and unless −1 < α ≤ 170, where the weights fit in `f64`.
///
/// ```
/// use scoria_special::roots_genlaguerre;
///
/// let (x, _) = roots_genlaguerre(1, 0.5)?;
/// assert!((x[0] - 1.5).abs() < 1e-15);
/// assert!(roots_genlaguerre(1, -1.0).is_err());
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_genlaguerre(n: usize, alpha: f64) -> Result<Rule, Error> {
    require_points(n)?;
    require(alpha > -1.0 && alpha <= 170.0, "alpha", "greater than -1 and at most 170")?;
    let matrix = JacobiMatrix {
        diagonal: (0..n).map(|k| 2.0 * k as f64 + 1.0 + alpha).collect(),
        coupling: (0..n).map(|k| (k as f64 * (k as f64 + alpha)).sqrt()).collect(),
        mass: gamma_f64(alpha + 1.0),
    };
    Ok(matrix.rule(false))
}

/// Gauss–Gegenbauer quadrature: nodes and weights for
/// ∫ f(x) (1 − x²)^(α − 1/2) dx over \[−1, 1\].
///
/// - **Tested accuracy**: as [`roots_legendre`], for α = 0.7 and 3.
/// - **Method**: as [`roots_legendre`].
///
/// # Errors
///
/// Fails if n is 0, and unless −1/2 < α ≤ 500.
///
/// ```
/// use scoria_special::{roots_gegenbauer, roots_legendre};
///
/// // For alpha = 1/2 the weight function is 1.
/// assert_eq!(roots_gegenbauer(6, 0.5)?, roots_legendre(6)?);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_gegenbauer(n: usize, alpha: f64) -> Result<Rule, Error> {
    require_points(n)?;
    require(alpha > -0.5 && alpha <= 500.0, "alpha", "greater than -1/2 and at most 500")?;
    Ok(jacobi_rule(n, alpha - 0.5, alpha - 0.5))
}

/// Gauss–Jacobi quadrature: nodes and weights for ∫ f(x) (1 − x)ᵅ (1 + x)ᵝ dx
/// over \[−1, 1\].
///
/// - **Tested accuracy**: as [`roots_legendre`], for (α, β) = (−0.5, 0.3) and
///   (2, 1.5).
/// - **Method**: as [`roots_legendre`].
///
/// # Errors
///
/// Fails if n is 0, and unless −1 < α, β ≤ 500.
///
/// ```
/// use scoria_special::roots_jacobi;
///
/// let (x, w) = roots_jacobi(1, 1.0, 0.0)?;
/// assert!((x[0] + 1.0 / 3.0).abs() < 1e-15);
/// assert!((w[0] - 2.0).abs() < 1e-14);
/// # Ok::<(), scoria_special::Error>(())
/// ```
pub fn roots_jacobi(n: usize, alpha: f64, beta: f64) -> Result<Rule, Error> {
    const RANGE: &str = "greater than -1 and at most 500";
    require_points(n)?;
    require(alpha > -1.0 && alpha <= 500.0, "alpha", RANGE)?;
    require(beta > -1.0 && beta <= 500.0, "beta", RANGE)?;
    Ok(jacobi_rule(n, alpha, beta))
}
