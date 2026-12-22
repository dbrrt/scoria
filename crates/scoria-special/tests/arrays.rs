//! Elementwise and broadcasting application (FR-005 to FR-007).

use ndarray::{Array, ArrayD, Axis, IxDyn, arr0, arr1, arr2, array, aview0};
use scoria_core::Error;
use scoria_special::array as arrays;
use scoria_special::*;

#[track_caller]
fn same(got: f64, expected: f64) {
    assert_eq!(got.to_bits(), expected.to_bits(), "got {got:?}, expected {expected:?}");
}

#[test]
fn unary_functions_match_scalars_for_every_shape() {
    let values: Vec<f64> = (0..24).map(|i| f64::from(i) * 0.37 - 3.1).collect();
    macro_rules! check {
        ($($name:ident)*) => {$(
            for shape in [vec![24], vec![4, 6], vec![2, 3, 4], vec![1, 24, 1, 1]] {
                let x = ArrayD::from_shape_vec(IxDyn(&shape), values.clone()).unwrap();
                let y = arrays::$name(&x);
                assert_eq!(y.shape(), x.shape());
                for (got, &x) in y.iter().zip(&x) {
                    same(*got, $name(x));
                }
            }
        )*};
    }
    check!(gamma gammaln loggamma gammasgn digamma erf erfc erfcx erfinv erfcinv);
}

#[test]
fn layout_does_not_matter() {
    let x = Array::from_shape_fn((3, 4), |(i, j)| 0.5 + i as f64 + 0.1 * j as f64);
    let y = arrays::gamma(&x.t());
    let mut reversed = x.view();
    reversed.invert_axis(Axis(1));
    let z = arrays::gamma(&reversed);
    for ((i, j), &x) in x.indexed_iter() {
        same(y[[j, i]], gamma(x));
        same(z[[i, 3 - j]], gamma(x));
    }
}

#[test]
fn binary_functions_broadcast() {
    let a = array![[1.0], [2.5], [40.0]];
    let b = array![0.5, 1.0, 2.0, 30.0];
    macro_rules! check {
        ($($name:ident)*) => {$(
            let y = arrays::$name(&a, &b).unwrap();
            assert_eq!(y.shape(), [3, 4]);
            for ((i, j), &got) in y.indexed_iter() {
                same(got, $name(a[[i, 0]], b[j]));
            }
        )*};
    }
    check!(beta betaln binom gammainc gammaincc gammaincinv gammainccinv);
}

#[test]
fn ternary_functions_broadcast() {
    let a = Array::from_shape_fn((2, 1, 1), |(i, _, _)| 1.5 + i as f64);
    let b = arr2(&[[2.0], [30.0], [0.5]]);
    let x = arr1(&[0.0, 0.25, 0.5, 1.0]);
    macro_rules! check {
        ($($name:ident)*) => {$(
            let y = arrays::$name(&a, &b, &x).unwrap();
            assert_eq!(y.shape(), [2, 3, 4]);
            for ((i, j, k), &got) in y.indexed_iter() {
                same(got, $name(a[[i, 0, 0]], b[[j, 0]], x[k]));
            }
        )*};
    }
    check!(betainc betaincc betaincinv betainccinv);
}

#[test]
fn scalars_combine_with_arrays() {
    let x = array![1.0, 2.0, 3.0];
    let y = arrays::gammainc(&aview0(&2.0), &x).unwrap();
    assert_eq!(y, x.mapv(|x| gammainc(2.0, x)));
    let y = arrays::beta(&arr0(2.0), &arr0(3.0)).unwrap();
    same(y[()], beta(2.0, 3.0));
}

#[test]
fn integer_arguments() {
    let x = array![0.5, 1.5];
    assert_eq!(arrays::polygamma(2, &x), x.mapv(|x| polygamma(2, x)));
    let y: ndarray::Array1<f64> = arrays::factorial(&array![0_u32, 5, 171]);
    assert_eq!(y, array![1.0, 120.0, f64::INFINITY]);
}

#[test]
fn single_precision() {
    let x = array![0.5_f32, 5.0];
    assert_eq!(arrays::gamma(&x), x.mapv(gamma));
}

#[test]
fn incompatible_shapes_are_an_error() {
    let a = Array::<f64, _>::ones(3);
    let b = Array::<f64, _>::ones(4);
    let error = arrays::beta(&a, &b).unwrap_err();
    assert_eq!(error, Error::ShapeMismatch { shapes: vec![vec![3], vec![4]] });
    assert!(error.to_string().contains("[3], [4]"), "{error}");
    let x = Array::<f64, _>::ones((2, 1));
    let error = arrays::betainc(&x, &a, &b).unwrap_err();
    assert_eq!(error, Error::ShapeMismatch { shapes: vec![vec![2, 1], vec![3], vec![4]] });
    // Rank known only at run time.
    assert!(arrays::beta(&a.into_dyn(), &b.into_dyn()).is_err());
}

#[test]
fn empty_arrays() {
    let empty = Array::<f64, _>::ones((0, 3));
    assert_eq!(arrays::gamma(&empty).shape(), [0, 3]);
    let y = arrays::beta(&empty, &Array::<f64, _>::ones((1, 1))).unwrap();
    assert_eq!(y.shape(), [0, 3]);
    // A length of 0 only broadcasts with 0 and 1.
    assert!(arrays::beta(&empty, &Array::<f64, _>::ones((2, 1))).is_err());
}

#[test]
fn oversized_results_are_an_error() {
    // Two small allocations whose combined shape exceeds the address space.
    let one = arr0(1.0_f64);
    let n = 1_usize << 31;
    let a = one.broadcast((n, 1)).unwrap();
    let b = one.broadcast((1, n)).unwrap();
    assert!(matches!(arrays::beta(&a, &b), Err(Error::TooLarge { .. })));
}
