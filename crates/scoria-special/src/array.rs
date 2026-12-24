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

/// Applies functions of four arguments, elementwise with broadcasting.
macro_rules! quaternary {
    ($($name:ident($a:ident, $b:ident, $c:ident, $x:ident))*) => {$(
        #[doc = concat!("Applies [`", stringify!($name), "`](crate::", stringify!($name), "()) with broadcasting.")]
        ///
        /// # Errors
        ///
        /// Fails if the shapes are incompatible or the result is too large.
        pub fn $name<T, D1, D2, D3, D4>(
            $a: &ArrayRef<T, D1>,
            $b: &ArrayRef<T, D2>,
            $c: &ArrayRef<T, D3>,
            $x: &ArrayRef<T, D4>,
        ) -> Result<Array<T, Broadcast<Broadcast<D1, D2>, Broadcast<D3, D4>>>, Error>
        where
            T: Real,
            D1: Dimension + DimMax<D2>,
            D2: Dimension,
            D3: Dimension + DimMax<D4>,
            D4: Dimension,
            Broadcast<D1, D2>: DimMax<Broadcast<D3, D4>>,
        {
            let shapes = [$a.shape(), $b.shape(), $c.shape(), $x.shape()];
            let dim: Broadcast<Broadcast<D1, D2>, Broadcast<D3, D4>> =
                broadcast_shape(&shapes, size_of::<T>())?;
            let mismatch = || Error::ShapeMismatch { shapes: shapes.map(<[usize]>::to_vec).into() };
            let $a = $a.broadcast(dim.clone()).ok_or_else(mismatch)?;
            let $b = $b.broadcast(dim.clone()).ok_or_else(mismatch)?;
            let $c = $c.broadcast(dim.clone()).ok_or_else(mismatch)?;
            let $x = $x.broadcast(dim).ok_or_else(mismatch)?;
            let zip = Zip::from(&$a).and(&$b).and(&$c).and(&$x);
            Ok(zip.map_collect(|&$a, &$b, &$c, &$x| crate::$name($a, $b, $c, $x)))
        }
    )*};
}

/// Functions whose first argument is one integer for the whole array.
macro_rules! integer_first {
    ($($name:ident)*) => {$(
        #[doc = concat!("Applies [`", stringify!($name), "`](crate::", stringify!($name), "()) with one n to each element.")]
        pub fn $name<T: Real, D: Dimension>(n: u32, x: &ArrayRef<T, D>) -> Array<T, D> {
            x.mapv(|x| crate::$name(n, x))
        }
    )*};
}

/// Functions of one array with several results.
macro_rules! several {
    ($($name:ident -> ($($index:tt $t:ident),+);)*) => {$(
        #[doc = concat!("Applies [`", stringify!($name), "`](crate::", stringify!($name), "()) to each element, and returns one array per result.")]
        pub fn $name<T: Real, D: Dimension>(x: &ArrayRef<T, D>) -> ($(Array<$t, D>),+) {
            let all = x.mapv(crate::$name);
            ($(all.mapv(|values| values.$index)),+)
        }
    )*};
}

unary! {
    gamma gammaln loggamma gammasgn digamma erf erfc erfcx erfinv erfcinv
    rgamma expit logit log_expit exprel cosm1 entr ndtr log_ndtr ndtri ndtri_exp
    zeta zetac spence exp1 expi dawsn ellipk ellipkm1 ellipe
    j0 j1 y0 y1 i0 i0e i1 i1e k0 k0e k1 k1e kolmogorov kolmogi
}

integer_first! {
    expn spherical_jn spherical_yn spherical_in spherical_kn eval_legendre eval_chebyt
    eval_chebyu eval_hermite eval_hermitenorm eval_laguerre
}

several! {
    sici -> (0 T, 1 T);
    shichi -> (0 T, 1 T);
    fresnel -> (0 T, 1 T);
    airy -> (0 T, 1 T, 2 T, 3 T);
    airye -> (0 T, 1 T, 2 T, 3 T);
}

binary! {
    beta(a, b)
    betaln(a, b)
    binom(n, k)
    gammainc(a, x)
    gammaincc(a, x)
    gammaincinv(a, p)
    gammainccinv(a, q)
    poch(z, m)
    powm1(x, y)
    xlogy(x, y)
    xlog1py(x, y)
    rel_entr(x, y)
    kl_div(x, y)
    huber(delta, r)
    pseudo_huber(delta, r)
    boxcox(x, lambda)
    boxcox1p(x, lambda)
    inv_boxcox(y, lambda)
    inv_boxcox1p(y, lambda)
    chdtr(v, x)
    chdtrc(v, x)
    chdtri(v, p)
    pdtr(k, m)
    pdtrc(k, m)
    pdtri(k, y)
    stdtr(df, t)
    stdtrit(df, p)
    hurwitz_zeta(x, q)
    elliprc(x, y)
    ellipkinc(phi, m)
    ellipeinc(phi, m)
    agm(a, b)
    jv(v, x)
    yv(v, x)
    iv(v, x)
    ive(v, x)
    kv(v, x)
    kve(v, x)
    owens_t(h, a)
}

ternary! {
    betainc(a, b, x)
    betaincc(a, b, x)
    betaincinv(a, b, p)
    betainccinv(a, b, q)
    gdtr(a, b, x)
    gdtrc(a, b, x)
    bdtr(k, n, p)
    bdtrc(k, n, p)
    bdtri(k, n, y)
    nbdtr(k, n, p)
    nbdtrc(k, n, p)
    nbdtri(k, n, y)
    fdtr(dfn, dfd, x)
    fdtrc(dfn, dfd, x)
    fdtri(dfn, dfd, p)
    elliprf(x, y, z)
    elliprd(x, y, z)
    elliprg(x, y, z)
}

quaternary! {
    elliprj(x, y, z, p)
}

/// Four arrays of one shape.
type Four<T, D> = (Array<T, D>, Array<T, D>, Array<T, D>, Array<T, D>);

/// Applies [`ellipj`](crate::ellipj()) with one parameter m to each argument, and
/// returns one array per result.
pub fn ellipj<T: Real, D: Dimension>(u: &ArrayRef<T, D>, m: T) -> Four<T, D> {
    let all = u.mapv(|u| crate::ellipj(u, m));
    (all.mapv(|v| v.0), all.mapv(|v| v.1), all.mapv(|v| v.2), all.mapv(|v| v.3))
}

/// Applies [`multigammaln`](crate::multigammaln()) of one dimension to each
/// element.
pub fn multigammaln<T: Real, D: Dimension>(a: &ArrayRef<T, D>, d: u32) -> Array<T, D> {
    a.mapv(|a| crate::multigammaln(a, d))
}

/// Applies one branch of [`lambertw`](crate::lambertw()) to each element.
pub fn lambertw<T: Real, D: Dimension>(x: &ArrayRef<T, D>, branch: i32) -> Array<T, D> {
    x.mapv(|x| crate::lambertw(x, branch))
}

/// Applies [`eval_genlaguerre`](crate::eval_genlaguerre()) of one degree and
/// parameter to each element.
pub fn eval_genlaguerre<T: Real, D: Dimension>(
    n: u32,
    alpha: T,
    x: &ArrayRef<T, D>,
) -> Array<T, D> {
    x.mapv(|x| crate::eval_genlaguerre(n, alpha, x))
}

/// Applies [`eval_gegenbauer`](crate::eval_gegenbauer()) of one degree and
/// parameter to each element.
pub fn eval_gegenbauer<T: Real, D: Dimension>(n: u32, alpha: T, x: &ArrayRef<T, D>) -> Array<T, D> {
    x.mapv(|x| crate::eval_gegenbauer(n, alpha, x))
}

/// Applies [`eval_jacobi`](crate::eval_jacobi()) of one degree and pair of
/// parameters to each element.
pub fn eval_jacobi<T: Real, D: Dimension>(
    n: u32,
    alpha: T,
    beta: T,
    x: &ArrayRef<T, D>,
) -> Array<T, D> {
    x.mapv(|x| crate::eval_jacobi(n, alpha, beta, x))
}

/// The largest element and ln(sum of e^(x - largest)), or the result of
/// logsumexp if that is already decided by an infinite, missing or NaN element.
fn log_sum<T: Real, D: Dimension>(x: &ArrayRef<T, D>) -> Result<(f64, f64), f64> {
    let (mut largest, mut count) = (f64::NEG_INFINITY, 0.0);
    for x in x.iter().map(|x| x.to_f64()) {
        if x.is_nan() {
            return Err(x);
        }
        if x > largest {
            (largest, count) = (x, 0.0);
        }
        count += f64::from(u8::from(x == largest));
    }
    if largest.is_infinite() {
        return Err(largest);
    }
    // Leaving one largest element out keeps the digits of a small sum.
    let below = x.iter().map(|x| x.to_f64()).filter(|&x| x < largest);
    let rest: f64 = below.map(|x| (x - largest).exp()).sum();
    Ok((largest, (count - 1.0 + rest).ln_1p()))
}

/// ln of the sum of eˣ over all elements, without overflow or underflow.
///
/// - **Special values**: −∞ for an empty array; ∞ if an element is ∞; NaN if an
///   element is NaN.
/// - **Method**: the largest element is factored out.
/// - **Difference from SciPy**: there is no axis, weight or sign argument. Use
///   `ndarray`'s `map_axis` to reduce along an axis.
///
/// ```
/// use ndarray::array;
/// use scoria_special::array::logsumexp;
///
/// let x = array![1000.0_f64, 1000.0];
/// assert_eq!(logsumexp(&x), 1000.0 + 2.0_f64.ln());
/// ```
pub fn logsumexp<T: Real, D: Dimension>(x: &ArrayRef<T, D>) -> T {
    T::from_f64(log_sum(x).map_or_else(|special| special, |(largest, rest)| largest + rest))
}

/// eˣ divided by its sum over all elements.
///
/// - **Special values**: NaN throughout if an element is NaN or ∞, or if all are
///   −∞.
/// - **Method**: exponential of [`log_softmax`].
/// - **Difference from SciPy**: there is no axis argument.
///
/// ```
/// use ndarray::array;
/// use scoria_special::array::softmax;
///
/// assert_eq!(softmax(&array![1000.0_f64, 1000.0]), array![0.5, 0.5]);
/// ```
pub fn softmax<T: Real, D: Dimension>(x: &ArrayRef<T, D>) -> Array<T, D> {
    log_softmax_with(x, f64::exp)
}

/// The logarithm of [`softmax`], which stays finite where that underflows.
///
/// - **Special values**: as [`softmax`].
/// - **Method**: x less [`logsumexp`], without cancelling the largest element.
/// - **Difference from SciPy**: there is no axis argument.
///
/// ```
/// use ndarray::array;
/// use scoria_special::array::log_softmax;
///
/// assert_eq!(log_softmax(&array![1000.0_f64, 0.0]), array![0.0, -1000.0]);
/// ```
pub fn log_softmax<T: Real, D: Dimension>(x: &ArrayRef<T, D>) -> Array<T, D> {
    log_softmax_with(x, |value| value)
}

fn log_softmax_with<T: Real, D: Dimension>(
    x: &ArrayRef<T, D>,
    finish: impl Fn(f64) -> f64,
) -> Array<T, D> {
    match log_sum(x) {
        Ok((largest, rest)) => x.mapv(|x| T::from_f64(finish((x.to_f64() - largest) - rest))),
        Err(_) => x.mapv(|_| T::from_f64(f64::NAN)),
    }
}

/// Applies [`polygamma`](crate::polygamma()) of one order to each element.
pub fn polygamma<T: Real, D: Dimension>(n: u32, x: &ArrayRef<T, D>) -> Array<T, D> {
    x.mapv(|x| crate::polygamma(n, x))
}

/// Applies [`factorial`](crate::factorial()) to each element.
pub fn factorial<T: Real, D: Dimension>(n: &ArrayRef<u32, D>) -> Array<T, D> {
    n.mapv(crate::factorial)
}
