use core::fmt;

/// An error from an array operation or from invalid parameters.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The arguments cannot be broadcast to a common shape.
    ShapeMismatch {
        /// The shape of each argument, in order.
        shapes: Vec<Vec<usize>>,
    },
    /// The result would not fit in the address space.
    TooLarge {
        /// The shape that the result would have.
        shape: Vec<usize>,
    },
    /// A parameter is outside the range that the function supports.
    InvalidArgument {
        /// The name of the parameter.
        argument: &'static str,
        /// What the parameter must be.
        requirement: &'static str,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::ShapeMismatch { shapes } => {
                f.write_str("cannot broadcast shapes ")?;
                for (i, shape) in shapes.iter().enumerate() {
                    write!(f, "{}{shape:?}", if i == 0 { "" } else { ", " })?;
                }
                f.write_str(" together")
            }
            Error::TooLarge { shape } => write!(f, "result of shape {shape:?} is too large"),
            Error::InvalidArgument { argument, requirement } => {
                write!(f, "{argument} must be {requirement}")
            }
        }
    }
}

impl std::error::Error for Error {}
