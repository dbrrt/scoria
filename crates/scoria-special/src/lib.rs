//! Special functions of real arguments, modelled on `scipy.special`.
//!
//! Every function is generic over [`Real`] and accepts `f32` or `f64`. Kernels
//! evaluate in `f64`.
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
#![forbid(unsafe_code)]

mod beta;
#[rustfmt::skip]
mod coefficients;
mod digamma;
mod gamma;
mod util;

pub use beta::{beta, betaln, binom};
pub use digamma::{digamma, polygamma};
pub use gamma::{factorial, gamma, gammaln, gammasgn, loggamma};
pub use scoria_core::Real;

// Runs the README samples as doc tests.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;
