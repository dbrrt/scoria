//! The special functions applied elementwise to `ndarray` arrays.
//!
//! Each function has the name of its scalar version in the crate root, which
//! documents its values and accuracy. Results are identical to the scalar ones.
//!
//! Functions of one array return an array of the same shape. Functions of
//! several arrays follow NumPy's broadcasting rules and return
//! [`Error::ShapeMismatch`] if the shapes are incompatible. Use
//! [`ndarray::aview0`] to pass a scalar.
//!
//! ```
//! use ndarray::{array, aview0};
//! use scoria_special::array::{gamma, gammainc};
//!
//! assert_eq!(gamma(&array![1.0, 2.0, 5.0]), array![1.0, 1.0, 24.0]);
//!
//! // A fixed shape parameter with an array of points.
//! let p = gammainc(&aview0(&2.0), &array![0.5, 1.0, 2.0])?;
//! assert_eq!(p.shape(), [3]);
//!
//! // Every pair from a column and a row.
//! let table = gammainc(&array![[1.0], [2.0]], &array![0.5, 1.0, 2.0])?;
//! assert_eq!(table.shape(), [2, 3]);
//! # Ok::<(), scoria_special::Error>(())
//! ```

use ndarray::{Array, ArrayRef, DimMax, Dimension, Zip};
use scoria_core::{Error, Real};

type Broadcast<D1, D2> = <D1 as DimMax<D2>>::Output;

/// The common shape under broadcasting rules, checked for size.
fn broadcast_shape<D: Dimension>(shapes: &[&[usize]], item_size: usize) -> Result<D, Error> {
    let rank = shapes.iter().map(|s| s.len()).max().unwrap_or(0);
    let mut dim = D::zeros(rank);
    for from_end in 1..=rank {
        // Missing leading axes count as 1.
        let lengths = shapes.iter().filter_map(|s| Some(s[s.len().checked_sub(from_end)?]));
        let mut common = 1;
        for length in lengths {
            if common == 1 {
                common = length;
            } else if length != 1 && length != common {
                let shapes = shapes.iter().map(|s| s.to_vec()).collect();
                return Err(Error::ShapeMismatch { shapes });
            }
        }
        dim[rank - from_end] = common;
    }
    // ndarray requires the product of the nonzero lengths to fit in isize.
    let bytes = dim
        .slice()
        .iter()
        .filter(|&&n| n != 0)
        .try_fold(item_size, |product, &n| product.checked_mul(n));
    match bytes {
        Some(bytes) if isize::try_from(bytes).is_ok() => Ok(dim),
        _ => Err(Error::TooLarge { shape: dim.slice().to_vec() }),
    }
}

macro_rules! unary {
    ($($name:ident)*) => {$(
        #[doc = concat!("Applies [`", stringify!($name), "`](crate::", stringify!($name), "()) to each element.")]
        pub fn $name<T: Real, D: Dimension>(x: &ArrayRef<T, D>) -> Array<T, D> {
            x.mapv(crate::$name)
        }
    )*};
}

macro_rules! binary {
    ($($name:ident($a:ident, $b:ident))*) => {$(
        #[doc = concat!("Applies [`", stringify!($name), "`](crate::", stringify!($name), "()) with broadcasting.")]
        ///
        /// # Errors
        ///
        /// Fails if the shapes are incompatible or the result is too large.
        pub fn $name<T, D1, D2>(
            $a: &ArrayRef<T, D1>,
            $b: &ArrayRef<T, D2>,
        ) -> Result<Array<T, Broadcast<D1, D2>>, Error>
        where
            T: Real,
            D1: Dimension + DimMax<D2>,
            D2: Dimension,
        {
            let shapes = [$a.shape(), $b.shape()];
            let dim: Broadcast<D1, D2> = broadcast_shape(&shapes, size_of::<T>())?;
            let mismatch = || Error::ShapeMismatch { shapes: shapes.map(<[usize]>::to_vec).into() };
            let $a = $a.broadcast(dim.clone()).ok_or_else(mismatch)?;
            let $b = $b.broadcast(dim).ok_or_else(mismatch)?;
            Ok(Zip::from(&$a).and(&$b).map_collect(|&$a, &$b| crate::$name($a, $b)))
        }
    )*};
}

macro_rules! ternary {
    ($($name:ident($a:ident, $b:ident, $x:ident))*) => {$(
        #[doc = concat!("Applies [`", stringify!($name), "`](crate::", stringify!($name), "()) with broadcasting.")]
        ///
        /// # Errors
        ///
        /// Fails if the shapes are incompatible or the result is too large.
        pub fn $name<T, D1, D2, D3>(
            $a: &ArrayRef<T, D1>,
            $b: &ArrayRef<T, D2>,
            $x: &ArrayRef<T, D3>,
        ) -> Result<Array<T, Broadcast<Broadcast<D1, D2>, D3>>, Error>
        where
            T: Real,
            D1: Dimension + DimMax<D2>,
            D2: Dimension,
            D3: Dimension,
            Broadcast<D1, D2>: DimMax<D3>,
        {
            let shapes = [$a.shape(), $b.shape(), $x.shape()];
            let dim: Broadcast<Broadcast<D1, D2>, D3> = broadcast_shape(&shapes, size_of::<T>())?;
            let mismatch = || Error::ShapeMismatch { shapes: shapes.map(<[usize]>::to_vec).into() };
            let $a = $a.broadcast(dim.clone()).ok_or_else(mismatch)?;
            let $b = $b.broadcast(dim.clone()).ok_or_else(mismatch)?;
            let $x = $x.broadcast(dim).ok_or_else(mismatch)?;
            Ok(Zip::from(&$a).and(&$b).and(&$x).map_collect(|&$a, &$b, &$x| crate::$name($a, $b, $x)))
        }
    )*};
}

unary! { gamma gammaln loggamma gammasgn digamma erf erfc erfcx erfinv erfcinv }

binary! {
    beta(a, b)
    betaln(a, b)
    binom(n, k)
    gammainc(a, x)
    gammaincc(a, x)
    gammaincinv(a, p)
    gammainccinv(a, q)
}

ternary! {
    betainc(a, b, x)
    betaincc(a, b, x)
    betaincinv(a, b, p)
    betainccinv(a, b, q)
}

/// Applies [`polygamma`](crate::polygamma()) of one order to each element.
pub fn polygamma<T: Real, D: Dimension>(n: u32, x: &ArrayRef<T, D>) -> Array<T, D> {
    x.mapv(|x| crate::polygamma(n, x))
}

/// Applies [`factorial`](crate::factorial()) to each element.
pub fn factorial<T: Real, D: Dimension>(n: &ArrayRef<u32, D>) -> Array<T, D> {
    n.mapv(crate::factorial)
}
