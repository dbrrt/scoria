//! Special functions of real arguments, modelled on `scipy.special`.
//!
//! Every function is generic over [`Real`] and accepts `f32` or `f64`. Kernels
//! evaluate in `f64`. The [`mod@array`] module applies the same functions to `ndarray`
//! arrays.
//!
//! # Conventions
//!
//! - Functions never panic. Domain errors give NaN; poles and overflow give an
//!   infinity. NaN input gives NaN.
//! - "Tested accuracy" is the largest relative error allowed against mpmath
//!   reference data for `f64`. For functions with zeros, an absolute error of
//!   the same size is allowed where the result is below 1 in magnitude.
//!   `f32` results are within 1e-6 under the same rules.
//!
//! ```
//! use scoria_special::{beta, gamma};
//!
//! assert_eq!(gamma(5.0), 24.0);
//! assert!((beta(2.0_f64, 3.0) - 1.0 / 12.0).abs() < 1e-15);
//! ```
//!
//! # Probability distributions
//!
//! Cumulative probabilities of common distributions follow directly. For
//! survival functions, use [`erfc`], [`gammaincc`] and [`betaincc`], which stay
//! accurate in the tail.
//!
//! ```
//! use scoria_special::{betainc, betaincc, erfc, gammainc};
//!
//! let close = |got: f64, expected: f64| assert!((got / expected - 1.0).abs() < 1e-13);
//!
//! // Normal: P(Z <= -1.96)
//! close(0.5 * erfc(1.96 / 2.0_f64.sqrt()), 0.024997895148220435);
//! // Chi-squared with 1 degree of freedom: P(X <= 3.84)
//! close(gammainc(1.0 / 2.0, 3.84 / 2.0), 0.9499564787512949);
//! // Beta(2, 5): P(X <= 0.3)
//! close(betainc(2.0, 5.0, 0.3), 0.579825);
//! // Student's t with 10 degrees of freedom: P(T <= 2)
//! let (t, dof) = (2.0_f64, 10.0);
//! close(1.0 - 0.5 * betainc(dof / 2.0, 0.5, dof / (dof + t * t)), 0.9633059826146299);
//! // F with 4 and 12 degrees of freedom: P(F <= 3)
//! let (f, d1, d2) = (3.0, 4.0, 12.0);
//! close(betainc(d1 / 2.0, d2 / 2.0, d1 * f / (d1 * f + d2)), 0.9375);
//! // Binomial with n = 10 and p = 0.5: P(K <= 3)
//! let (k, n, p) = (3.0, 10.0, 0.5);
//! close(betaincc(k + 1.0, n - k, p), 0.171875);
//! ```
#![forbid(unsafe_code)]

pub mod array;
mod beta;
#[rustfmt::skip]
mod coefficients;
mod digamma;
mod erf;
mod gamma;
mod incomplete_beta;
mod incomplete_gamma;
mod util;

pub use beta::{beta, betaln, binom};
pub use digamma::{digamma, polygamma};
pub use erf::{erf, erfc, erfcinv, erfcx, erfinv};
pub use gamma::{factorial, gamma, gammaln, gammasgn, loggamma};
pub use incomplete_beta::{betainc, betaincc, betainccinv, betaincinv};
pub use incomplete_gamma::{gammainc, gammaincc, gammainccinv, gammaincinv};
pub use scoria_core::{Error, Real};

// Runs the README samples as doc tests.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;
