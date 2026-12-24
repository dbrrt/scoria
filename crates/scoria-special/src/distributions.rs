//! Cumulative probabilities and quantiles of common distributions, as thin
//! layers over the incomplete gamma and beta functions.

use crate::incomplete_beta::{at_odds, inverse_odds, inverse_odds_from};
use crate::normal::{ndtr_f64, ndtri_f64};
use crate::util::real_functions;
use crate::{betainc, betaincc, betainccinv, betaincinv};
use crate::{gammainc, gammaincc, gammainccinv};

/// From here on Student's t is normal to more digits than f64 holds.
const NORMAL_DF: f64 = 1e20;

fn pdtr_f64(k: f64, m: f64) -> f64 {
    if k < 0.0 { f64::NAN } else { gammaincc(k.floor() + 1.0, m) }
}

fn pdtrc_f64(k: f64, m: f64) -> f64 {
    if k < 0.0 { f64::NAN } else { gammainc(k.floor() + 1.0, m) }
}

fn pdtri_f64(k: f64, y: f64) -> f64 {
    if k < 0.0 { f64::NAN } else { gammainccinv(k.floor() + 1.0, y) }
}

/// The parameters (k + 1, n - k) of the beta distribution that gives binomial
/// probabilities, or None if k or p is outside its range.
fn binomial(k: f64, n: f64, p: f64) -> Option<(f64, f64)> {
    let (k, n) = (k.floor(), n.floor());
    let valid = k <= n && n < f64::INFINITY && (0.0..=1.0).contains(&p);
    valid.then_some((k + 1.0, n - k))
}

fn bdtr_f64(k: f64, n: f64, p: f64) -> f64 {
    match binomial(k, n, p) {
        Some((a, _)) if a <= 0.0 => f64::NAN,
        Some((_, 0.0)) => 1.0,
        Some((a, b)) => betaincc(a, b, p),
        None => f64::NAN,
    }
}

fn bdtrc_f64(k: f64, n: f64, p: f64) -> f64 {
    match binomial(k, n, p) {
        Some((a, _)) if a <= 0.0 => 1.0,
        Some((_, 0.0)) => 0.0,
        Some((a, b)) => betainc(a, b, p),
        None => f64::NAN,
    }
}

fn bdtri_f64(k: f64, n: f64, y: f64) -> f64 {
    match binomial(k, n, y) {
        Some((a, b)) if a > 0.0 && b > 0.0 => betainccinv(a, b, y),
        _ => f64::NAN,
    }
}

/// Applies an incomplete beta function to the parameters (n, k + 1).
fn negative_binomial(k: f64, n: f64, p: f64, f: fn(f64, f64, f64) -> f64) -> f64 {
    let (k, n) = (k.floor(), n.floor());
    if k >= 0.0 && n > 0.0 { f(n, k + 1.0, p) } else { f64::NAN }
}

/// Both tails of the F distribution.
fn f_tails(dfn: f64, dfd: f64, x: f64) -> (f64, f64) {
    let valid = dfn > 0.0 && dfd > 0.0 && dfn.max(dfd) < f64::INFINITY && x >= 0.0;
    let tails = if valid { at_odds(0.5 * dfn, 0.5 * dfd, dfn / dfd * x) } else { None };
    tails.unwrap_or((f64::NAN, f64::NAN))
}

fn fdtri_f64(dfn: f64, dfd: f64, p: f64) -> f64 {
    inverse_odds(0.5 * dfn, 0.5 * dfd, p, 1.0 - p) * (dfd / dfn)
}

fn stdtr_f64(df: f64, t: f64) -> f64 {
    if t.is_nan() || df.is_nan() || df <= 0.0 {
        return f64::NAN;
    }
    if df >= NORMAL_DF {
        return ndtr_f64(t);
    }
    if t == 0.0 {
        return 0.5;
    }
    let tail = at_odds(0.5 * df, 0.5, df / t / t).map_or(f64::NAN, |tails| 0.5 * tails.0);
    if t < 0.0 { tail } else { 1.0 - tail }
}

/// An approximation of df / t^2 at the p-quantile t of Student's distribution,
/// or None where the expansion is poor.
fn student_guess(df: f64, p: f64) -> Option<f64> {
    if df < 3.0 || p == 0.0 {
        return None;
    }
    // Abramowitz and Stegun 26.7.5: the expansion around the normal quantile.
    let z = ndtri_f64(p);
    let (z2, w) = (z * z, 1.0 / df);
    if z2 > 3.0 * df || z2 < 1e-4 {
        return None;
    }
    let first = (z2 + 1.0) / 4.0;
    let second = ((5.0 * z2 + 16.0) * z2 + 3.0) / 96.0;
    let third = (((3.0 * z2 + 19.0) * z2 + 17.0) * z2 - 15.0) / 384.0;
    let t = z * (1.0 + w * (first + w * (second + w * third)));
    Some(df / (t * t))
}

fn stdtrit_f64(df: f64, p: f64) -> f64 {
    if df.is_nan() || df <= 0.0 || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if df >= NORMAL_DF {
        return ndtri_f64(p);
    }
    if p > 0.5 {
        return -stdtrit_f64(df, 1.0 - p);
    }
    // Twice the tail is an incomplete beta function of df / (df + t^2).
    let guess = student_guess(df, p);
    let odds = inverse_odds_from(0.5 * df, 0.5, 2.0 * p, 1.0 - 2.0 * p, guess);
    if odds == f64::INFINITY { 0.0 } else { -(df.sqrt() / odds.sqrt()) }
}

real_functions! {
    /// The cumulative probability P(X ≤ x) of a chi-squared distribution with v
    /// degrees of freedom.
    ///
    /// - **Special values**: NaN for negative v or x.
    /// - **Tested accuracy**: 1e-12 for 0.3 ≤ v ≤ 100; 1e-10 for v ≤ 1e4.
    /// - **Method**: [`gammainc`]\(v / 2, x / 2\).
    ///
    /// ```
    /// use scoria_special::chdtr;
    ///
    /// assert!((chdtr(1.0_f64, 3.841458820694124) - 0.95).abs() < 1e-14);
    /// ```
    chdtr(v, x) = |v: f64, x: f64| gammainc(0.5 * v, 0.5 * x);

    /// The survival probability P(X > x) of a chi-squared distribution with v
    /// degrees of freedom, accurate where it is small.
    ///
    /// - **Special values**: NaN for negative v or x.
    /// - **Tested accuracy**: as [`chdtr`].
    /// - **Method**: [`gammaincc`]\(v / 2, x / 2\).
    ///
    /// ```
    /// use scoria_special::chdtrc;
    ///
    /// // With 2 degrees of freedom this is exp(-x / 2).
    /// assert!((chdtrc(2.0_f64, 100.0) / (-50.0_f64).exp() - 1.0).abs() < 1e-13);
    /// ```
    chdtrc(v, x) = |v: f64, x: f64| gammaincc(0.5 * v, 0.5 * x);

    /// The inverse of [`chdtrc`]: the x with survival probability p.
    ///
    /// - **Special values**: ∞ at p = 0 and 0 at p = 1; NaN for p outside
    ///   \[0, 1\] and unless v is positive and finite.
    /// - **Tested accuracy**: [`chdtrc`] recovers p ≥ 1e-100 within 1e-10.
    /// - **Method**: as [`gammainccinv`].
    ///
    /// ```
    /// use scoria_special::chdtri;
    ///
    /// assert!((chdtri(1.0_f64, 0.05) - 3.841458820694124).abs() < 1e-13);
    /// ```
    chdtri(v, p) = |v: f64, p: f64| 2.0 * gammainccinv(0.5 * v, p);

    /// The cumulative probability P(X ≤ x) of a gamma distribution with rate a
    /// and shape b.
    ///
    /// - **Special values**: NaN for negative b or a x.
    /// - **Tested accuracy**: 1e-12 for 0.1 ≤ a ≤ 10 and 0.3 ≤ b ≤ 100.
    /// - **Method**: [`gammainc`]\(b, a x\).
    ///
    /// ```
    /// use scoria_special::gdtr;
    ///
    /// assert!((gdtr(2.0_f64, 1.0, 3.0) - (1.0 - (-6.0_f64).exp())).abs() < 1e-15);
    /// ```
    gdtr(a, b, x) = |a: f64, b: f64, x: f64| gammainc(b, a * x);

    /// The survival probability P(X > x) of a gamma distribution with rate a and
    /// shape b, accurate where it is small.
    ///
    /// - **Special values**: NaN for negative b or a x.
    /// - **Tested accuracy**: as [`gdtr`].
    /// - **Method**: [`gammaincc`]\(b, a x\).
    ///
    /// ```
    /// use scoria_special::gdtrc;
    ///
    /// assert!((gdtrc(2.0_f64, 1.0, 30.0) / (-60.0_f64).exp() - 1.0).abs() < 1e-13);
    /// ```
    gdtrc(a, b, x) = |a: f64, b: f64, x: f64| gammaincc(b, a * x);

    /// The cumulative probability P(X ≤ k) of a Poisson distribution with mean m.
    /// Fractional k are rounded down.
    ///
    /// - **Special values**: NaN for negative k or m.
    /// - **Tested accuracy**: 1e-12 for 0.1 ≤ m ≤ 100.
    /// - **Method**: [`gammaincc`]\(k + 1, m\) (DLMF 8.4.10).
    ///
    /// ```
    /// use scoria_special::pdtr;
    ///
    /// assert!((pdtr(1.0_f64, 2.0) - 3.0 * (-2.0_f64).exp()).abs() < 1e-15);
    /// ```
    pdtr(k, m) = pdtr_f64;

    /// The survival probability P(X > k) of a Poisson distribution with mean m,
    /// accurate where it is small.
    ///
    /// - **Special values**: NaN for negative k or m.
    /// - **Tested accuracy**: as [`pdtr`].
    /// - **Method**: [`gammainc`]\(k + 1, m\).
    ///
    /// ```
    /// use scoria_special::pdtrc;
    ///
    /// assert!((pdtrc(0.0_f64, 1e-10) / 1e-10 - 1.0).abs() < 1e-9);
    /// ```
    pdtrc(k, m) = pdtrc_f64;

    /// The inverse of [`pdtr`] in the mean: the m for which P(X ≤ k) = y.
    ///
    /// - **Special values**: ∞ at y = 0 and 0 at y = 1, where SciPy returns NaN;
    ///   NaN for negative k and for y outside \[0, 1\].
    /// - **Tested accuracy**: [`pdtr`] recovers y ≥ 1e-100 within 1e-10.
    /// - **Method**: as [`gammainccinv`].
    ///
    /// ```
    /// use scoria_special::{pdtr, pdtri};
    ///
    /// assert!((pdtr(3.0, pdtri(3.0_f64, 0.2)) - 0.2).abs() < 1e-14);
    /// ```
    pdtri(k, y) = pdtri_f64;

    /// The cumulative probability P(X ≤ k) of a binomial distribution with n
    /// trials of probability p. Fractional k and n are rounded down.
    ///
    /// - **Special values**: 1 at k = n; NaN for k < 0, k > n and p outside
    ///   \[0, 1\].
    /// - **Tested accuracy**: 1e-12 for n ≤ 200 within 5 standard deviations.
    /// - **Method**: [`betaincc`]\(k + 1, n − k, p\) (DLMF 8.17.5).
    ///
    /// ```
    /// use scoria_special::bdtr;
    ///
    /// assert!((bdtr(3.0_f64, 10.0, 0.5) - 0.171875).abs() < 1e-15);
    /// ```
    bdtr(k, n, p) = bdtr_f64;

    /// The survival probability P(X > k) of a binomial distribution with n trials
    /// of probability p, accurate where it is small.
    ///
    /// - **Special values**: 1 for k < 0 and 0 at k = n; NaN for k > n and p
    ///   outside \[0, 1\].
    /// - **Tested accuracy**: as [`bdtr`].
    /// - **Method**: [`betainc`]\(k + 1, n − k, p\) (DLMF 8.17.5).
    ///
    /// ```
    /// use scoria_special::bdtrc;
    ///
    /// assert!((bdtrc(9.0_f64, 10.0, 0.01) / 1e-20 - 1.0).abs() < 1e-13);
    /// ```
    bdtrc(k, n, p) = bdtrc_f64;

    /// The inverse of [`bdtr`] in p: the success probability for which
    /// P(X ≤ k) = y.
    ///
    /// - **Special values**: 1 at y = 0 and 0 at y = 1; NaN unless 0 ≤ k < n and
    ///   for y outside \[0, 1\].
    /// - **Tested accuracy**: [`bdtr`] recovers y ≥ 1e-5 within 1e-10. For smaller
    ///   y the result can be too close to 1 to resolve.
    /// - **Method**: as [`betainccinv`].
    ///
    /// ```
    /// use scoria_special::bdtri;
    ///
    /// assert!((bdtri(3.0_f64, 10.0, 0.171875) - 0.5).abs() < 1e-14);
    /// ```
    bdtri(k, n, y) = bdtri_f64;

    /// The probability of at most k failures before the n-th success, where p is
    /// the probability of success. Fractional k and n are rounded down.
    ///
    /// - **Special values**: NaN for k < 0, n ≤ 0 and p outside \[0, 1\].
    /// - **Tested accuracy**: 1e-12 for k, n ≤ 200.
    /// - **Method**: [`betainc`]\(n, k + 1, p\).
    ///
    /// ```
    /// use scoria_special::nbdtr;
    ///
    /// assert!((nbdtr(0.0_f64, 5.0, 0.5) - 0.03125).abs() < 1e-16);
    /// ```
    nbdtr(k, n, p) = |k: f64, n: f64, p: f64| negative_binomial(k, n, p, betainc);

    /// The complement of [`nbdtr`], accurate where it is small.
    ///
    /// - **Special values**: NaN at the same points as [`nbdtr`].
    /// - **Tested accuracy**: as [`nbdtr`].
    /// - **Method**: [`betaincc`]\(n, k + 1, p\).
    ///
    /// ```
    /// use scoria_special::nbdtrc;
    ///
    /// assert!((nbdtrc(0.0_f64, 5.0, 0.5) - 0.96875).abs() < 1e-15);
    /// ```
    nbdtrc(k, n, p) = |k: f64, n: f64, p: f64| negative_binomial(k, n, p, betaincc);

    /// The inverse of [`nbdtr`] in p: the success probability for which it
    /// equals y.
    ///
    /// - **Special values**: NaN for k < 0, n ≤ 0 and y outside \[0, 1\].
    /// - **Tested accuracy**: [`nbdtr`] recovers y ≥ 1e-100 within 1e-10.
    /// - **Method**: as [`betaincinv`].
    ///
    /// ```
    /// use scoria_special::nbdtri;
    ///
    /// assert!((nbdtri(0.0_f64, 5.0, 0.03125) - 0.5).abs() < 1e-14);
    /// ```
    nbdtri(k, n, y) = |k: f64, n: f64, y: f64| negative_binomial(k, n, y, betaincinv);

    /// The cumulative probability P(X ≤ x) of an F distribution with dfn and dfd
    /// degrees of freedom.
    ///
    /// - **Special values**: 0 at 0 and 1 at ∞; NaN for x < 0 and unless the
    ///   degrees of freedom are positive and finite.
    /// - **Tested accuracy**: 1e-12 for 1 ≤ dfn, dfd ≤ 100 and 0.03 ≤ x ≤ 30.
    /// - **Method**: incomplete beta function (DLMF 8.17.2) of the odds
    ///   dfn x / dfd, so that no digits are lost for large x.
    ///
    /// ```
    /// use scoria_special::fdtr;
    ///
    /// assert!((fdtr(4.0_f64, 12.0, 3.0) - 0.9375).abs() < 1e-14);
    /// ```
    fdtr(dfn, dfd, x) = |dfn: f64, dfd: f64, x: f64| f_tails(dfn, dfd, x).0;

    /// The survival probability P(X > x) of an F distribution, accurate where it
    /// is small.
    ///
    /// - **Special values**: one minus those of [`fdtr`].
    /// - **Tested accuracy**: as [`fdtr`].
    /// - **Method**: as [`fdtr`].
    ///
    /// ```
    /// use scoria_special::fdtrc;
    ///
    /// assert!((fdtrc(4.0_f64, 12.0, 3.0) - 0.0625).abs() < 1e-15);
    /// ```
    fdtrc(dfn, dfd, x) = |dfn: f64, dfd: f64, x: f64| f_tails(dfn, dfd, x).1;

    /// The inverse of [`fdtr`]: the x with cumulative probability p.
    ///
    /// - **Special values**: 0 at p = 0 and ∞ at p = 1; NaN for p outside
    ///   \[0, 1\] and unless the degrees of freedom are positive and finite.
    /// - **Tested accuracy**: [`fdtr`] recovers p ≥ 1e-100 within 1e-10.
    /// - **Method**: as [`betaincinv`], solved for the odds.
    ///
    /// ```
    /// use scoria_special::fdtri;
    ///
    /// assert!((fdtri(4.0_f64, 12.0, 0.9375) - 3.0).abs() < 1e-12);
    /// ```
    fdtri(dfn, dfd, p) = fdtri_f64;

    /// The cumulative probability P(T ≤ t) of Student's t distribution with df
    /// degrees of freedom.
    ///
    /// - **Special values**: 0 at −∞ and 1 at ∞; the normal distribution for
    ///   df = ∞; NaN for df ≤ 0.
    /// - **Tested accuracy**: 1e-12 for 0.5 ≤ df ≤ 1e3 and −12 ≤ t ≤ 6; 1e-10 for
    ///   t ≥ −1e5.
    /// - **Method**: incomplete beta function (DLMF 8.17.2) of the odds df / t².
    ///
    /// ```
    /// use scoria_special::stdtr;
    ///
    /// assert!((stdtr(1.0_f64, 1.0) - 0.75).abs() < 1e-15);
    /// ```
    stdtr(df, t) = stdtr_f64;

    /// The inverse of [`stdtr`]: the t with cumulative probability p.
    ///
    /// - **Special values**: −∞ at p = 0, where SciPy returns ∞; ∞ at p = 1; NaN
    ///   for p outside \[0, 1\] and df ≤ 0.
    /// - **Tested accuracy**: [`stdtr`] recovers p ≥ 1e-100 within 1e-10.
    /// - **Method**: as [`betaincinv`], solved for the odds.
    ///
    /// ```
    /// use scoria_special::stdtrit;
    ///
    /// assert!((stdtrit(10.0_f64, 0.975) - 2.2281388519862742).abs() < 1e-13);
    /// ```
    stdtrit(df, p) = stdtrit_f64;
}
