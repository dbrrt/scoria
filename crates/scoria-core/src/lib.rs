//! Shared numeric abstractions for the Scoria crates.
#![forbid(unsafe_code)]

mod error;

pub use error::Error;

mod sealed {
    pub trait Sealed {}
    impl Sealed for f32 {}
    impl Sealed for f64 {}
}

/// A real floating-point type supported by Scoria: [`f32`] or [`f64`].
///
/// Kernels evaluate in `f64`. The trait is sealed, so methods can be added
/// later without breaking users.
///
/// ```
/// use scoria_core::Real;
///
/// fn half<T: Real>(x: T) -> T {
///     T::from_f64(x.to_f64() / 2.0)
/// }
/// assert_eq!(half(3.0_f32), 1.5);
/// ```
pub trait Real: Copy + PartialOrd + core::fmt::Debug + sealed::Sealed + 'static {
    /// Converts to `f64` without loss.
    fn to_f64(self) -> f64;
    /// Rounds an `f64` to the nearest value of this type.
    fn from_f64(x: f64) -> Self;
}

impl Real for f64 {
    fn to_f64(self) -> f64 {
        self
    }
    fn from_f64(x: f64) -> Self {
        x
    }
}

impl Real for f32 {
    fn to_f64(self) -> f64 {
        f64::from(self)
    }
    fn from_f64(x: f64) -> Self {
        x as f32
    }
}
