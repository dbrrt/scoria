//! Accuracy of feature 002 against mpmath reference data (SC-102).
//!
//! Run with `--nocapture` to print the worst error of each function.

mod common;

use common::check_scaled;
use scoria_special::{self as s, *};

/// Tests functions of real arguments: `name(argument indices) core extended`.
macro_rules! real {
    ($($name:ident($($i:literal),+) $core:literal $extended:literal;)*) => {$(
        #[test]
        fn $name() {
            check_scaled(stringify!($name), $core, $extended, |a, single| {
                if single {
                    f64::from(s::$name($(a[$i] as f32),+))
                } else {
                    s::$name($(a[$i]),+)
                }
            });
        }
    )*};
}

/// Tests functions whose first argument is an integer.
macro_rules! integer_first {
    ($($name:ident($($i:literal),*) $core:literal $extended:literal;)*) => {$(
        #[test]
        fn $name() {
            check_scaled(stringify!($name), $core, $extended, |a, single| {
                let n = a[0] as u32;
                if single {
                    f64::from(s::$name::<f32>(n $(, a[$i] as f32)*))
                } else {
                    s::$name::<f64>(n $(, a[$i])*)
                }
            });
        }
    )*};
}

/// Tests one result of a function that returns several.
macro_rules! part {
    ($($file:ident: $name:ident($($i:literal),+).$index:tt $core:literal $extended:literal;)*) => {$(
        #[test]
        fn $file() {
            check_scaled(stringify!($file), $core, $extended, |a, single| {
                if single {
                    f64::from(s::$name($(a[$i] as f32),+).$index)
                } else {
                    s::$name($(a[$i]),+).$index
                }
            });
        }
    )*};
}

mod against_mpmath {
    use super::{check_scaled, s};

    real! {
        rgamma(0) 1e-14 1e-12;
        poch(0, 1) 1e-14 1e-12;
        expit(0) 1e-14 1e-12;
        logit(0) 1e-14 1e-12;
        log_expit(0) 1e-14 1e-12;
        exprel(0) 1e-14 1e-12;
        cosm1(0) 1e-14 1e-12;
        powm1(0, 1) 1e-14 1e-12;
        xlogy(0, 1) 1e-14 1e-12;
        xlog1py(0, 1) 1e-14 1e-12;
        entr(0) 1e-14 1e-12;
        rel_entr(0, 1) 1e-14 1e-12;
        kl_div(0, 1) 1e-14 1e-12;
        huber(0, 1) 1e-14 1e-12;
        pseudo_huber(0, 1) 1e-14 1e-12;
        boxcox(0, 1) 1e-14 1e-12;
        boxcox1p(0, 1) 1e-14 1e-12;
        inv_boxcox(0, 1) 1e-14 1e-12;
        inv_boxcox1p(0, 1) 1e-14 1e-12;
        ndtr(0) 1e-14 1e-12;
        log_ndtr(0) 1e-14 1e-12;
        ndtri(0) 1e-14 1e-12;
        ndtri_exp(0) 1e-14 1e-12;
        chdtr(0, 1) 1e-12 1e-10;
        chdtrc(0, 1) 1e-12 1e-10;
        gdtr(0, 1, 2) 1e-12 1e-10;
        gdtrc(0, 1, 2) 1e-12 1e-10;
        pdtr(0, 1) 1e-12 1e-10;
        pdtrc(0, 1) 1e-12 1e-10;
        bdtr(0, 1, 2) 1e-12 1e-10;
        bdtrc(0, 1, 2) 1e-12 1e-10;
        nbdtr(0, 1, 2) 1e-12 1e-10;
        nbdtrc(0, 1, 2) 1e-12 1e-10;
        fdtr(0, 1, 2) 1e-12 1e-10;
        fdtrc(0, 1, 2) 1e-12 1e-10;
        stdtr(0, 1) 1e-12 1e-10;
        zeta(0) 1e-14 1e-12;
        zetac(0) 1e-14 1e-12;
        hurwitz_zeta(0, 1) 1e-14 1e-12;
        spence(0) 1e-14 1e-12;
        exp1(0) 1e-14 1e-12;
        expi(0) 1e-14 1e-12;
        dawsn(0) 1e-14 1e-12;
        elliprc(0, 1) 1e-14 1e-12;
        elliprf(0, 1, 2) 1e-14 1e-12;
        elliprd(0, 1, 2) 1e-14 1e-12;
        elliprg(0, 1, 2) 1e-14 1e-12;
        elliprj(0, 1, 2, 3) 1e-14 1e-12;
        ellipk(0) 1e-14 1e-12;
        ellipkm1(0) 1e-14 1e-12;
        ellipe(0) 1e-14 1e-12;
        ellipkinc(0, 1) 1e-14 1e-12;
        ellipeinc(0, 1) 1e-14 1e-12;
        agm(0, 1) 1e-14 1e-12;
        j0(0) 1e-14 1e-12;
        j1(0) 1e-14 1e-12;
        y0(0) 1e-14 1e-12;
        y1(0) 1e-14 1e-12;
        i0(0) 1e-14 1e-12;
        i0e(0) 1e-14 1e-12;
        i1(0) 1e-14 1e-12;
        i1e(0) 1e-14 1e-12;
        k0(0) 1e-14 1e-12;
        k0e(0) 1e-14 1e-12;
        k1(0) 1e-14 1e-12;
        k1e(0) 1e-14 1e-12;
        jv(0, 1) 1e-13 1e-11;
        yv(0, 1) 1e-13 1e-11;
        iv(0, 1) 1e-13 1e-11;
        ive(0, 1) 1e-13 1e-11;
        kv(0, 1) 1e-13 1e-11;
        kve(0, 1) 1e-13 1e-11;
        owens_t(0, 1) 1e-14 1e-12;
        kolmogorov(0) 1e-14 1e-12;
    }

    integer_first! {
        factorial2() 1e-14 1e-12;
        expn(1) 1e-14 1e-12;
        spherical_jn(1) 1e-13 1e-11;
        spherical_yn(1) 1e-13 1e-11;
        spherical_in(1) 1e-13 1e-11;
        spherical_kn(1) 1e-13 1e-11;
        eval_legendre(1) 1e-13 1e-11;
        eval_chebyt(1) 1e-13 1e-11;
        eval_chebyu(1) 1e-13 1e-11;
        eval_hermite(1) 1e-13 1e-11;
        eval_hermitenorm(1) 1e-13 1e-11;
        eval_laguerre(1) 1e-13 1e-11;
        eval_genlaguerre(1, 2) 1e-13 1e-11;
        eval_gegenbauer(1, 2) 1e-13 1e-11;
        eval_jacobi(1, 2, 3) 1e-13 1e-11;
    }

    part! {
        sici_si: sici(0).0 1e-14 1e-12;
        sici_ci: sici(0).1 1e-14 1e-12;
        shichi_shi: shichi(0).0 1e-14 1e-12;
        shichi_chi: shichi(0).1 1e-14 1e-12;
        fresnel_s: fresnel(0).0 1e-14 1e-12;
        fresnel_c: fresnel(0).1 1e-14 1e-12;
        ellipj_sn: ellipj(0, 1).0 1e-14 1e-12;
        ellipj_cn: ellipj(0, 1).1 1e-14 1e-12;
        ellipj_dn: ellipj(0, 1).2 1e-14 1e-12;
        airy_ai: airy(0).0 1e-13 1e-11;
        airy_aip: airy(0).1 1e-13 1e-11;
        airy_bi: airy(0).2 1e-13 1e-11;
        airy_bip: airy(0).3 1e-13 1e-11;
        airye_ai: airye(0).0 1e-13 1e-11;
        airye_aip: airye(0).1 1e-13 1e-11;
        airye_bi: airye(0).2 1e-13 1e-11;
        airye_bip: airye(0).3 1e-13 1e-11;
    }
}

#[test]
fn functions_with_integer_parameters() {
    check_scaled("multigammaln", 1e-14, 1e-12, |a, single| {
        let d = a[1] as u32;
        if single { f64::from(multigammaln(a[0] as f32, d)) } else { multigammaln(a[0], d) }
    });
    check_scaled("factorialk", 1e-14, 1e-12, |a, single| {
        let (n, k) = (a[0] as u32, a[1] as u32);
        if single { f64::from(factorialk::<f32>(n, k)) } else { factorialk(n, k) }
    });
    for (file, branch) in [("lambertw_0", 0), ("lambertw_m1", -1)] {
        check_scaled(file, 1e-14, 1e-12, |a, single| {
            if single { f64::from(lambertw(a[0] as f32, branch)) } else { lambertw(a[0], branch) }
        });
    }
}

#[track_caller]
fn close(got: f64, expected: f64, tolerance: f64) {
    assert!((got / expected - 1.0).abs() <= tolerance, "got {got:e}, expected {expected:e}");
}

#[test]
fn distribution_quantiles_recover_the_probability() {
    for p in [1e-100, 1e-20, 1e-5, 0.1, 0.3, 0.5, 0.75, 0.999] {
        for v in [0.7, 1.0, 5.0, 40.0, 300.0] {
            close(chdtrc(v, chdtri(v, p)), p, 1e-10);
            close(pdtr(v.floor(), pdtri(v.floor(), p)), p, 1e-10);
            if p >= 1e-5 {
                // For smaller p the success probability is too close to 1.
                let n = v.floor() + 7.0;
                close(bdtr(v.floor(), n, bdtri(v.floor(), n, p)), p, 1e-10);
            }
            close(nbdtr(v.floor(), 6.0, nbdtri(v.floor(), 6.0, p)), p, 1e-10);
            for w in [2.0, 11.0, 90.0] {
                close(fdtr(v, w, fdtri(v, w, p)), p, 1e-10);
            }
            close(stdtr(v, stdtrit(v, p)), p, 1e-10);
        }
        if p > 1e-15 {
            close(kolmogorov(kolmogi(p)), p, 1e-12);
        }
    }
    // The t quantile next to the median keeps its relative accuracy.
    close(stdtr(5.0, stdtrit(5.0, 0.5 + 1e-9)) - 0.5, 1e-9, 1e-6);
    close(stdtrit(1.0, 0.75), 1.0, 1e-14);
}

#[test]
fn quadrature_rules() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/quadrature.csv");
    let text = std::fs::read_to_string(path).unwrap();
    let (mut worst_node, mut worst_weight) = (0.0_f64, 0.0_f64);
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let fields: Vec<&str> = line.split(',').collect();
        let number = |i: usize| fields[i].parse::<f64>().unwrap();
        let (n, a, b, i) = (number(1) as usize, number(2), number(3), number(4) as usize);
        let (nodes, weights) = match fields[0] {
            "legendre" => roots_legendre(n),
            "hermite" => roots_hermite(n),
            "hermitenorm" => roots_hermitenorm(n),
            "laguerre" => roots_laguerre(n),
            "genlaguerre" => roots_genlaguerre(n, a),
            "gegenbauer" => roots_gegenbauer(n, a),
            "jacobi" => roots_jacobi(n, a, b),
            other => panic!("{other}"),
        }
        .unwrap();
        assert_eq!((nodes.len(), weights.len()), (n, n));
        let node_error = (nodes[i] - number(5)).abs() / number(5).abs().max(1e-2);
        let weight_error = (weights[i] / number(6) - 1.0).abs();
        assert!(node_error < 1e-13, "{line}: node {:e}", nodes[i]);
        assert!(weight_error < 1e-11, "{line}: weight {:e}", weights[i]);
        worst_node = worst_node.max(node_error);
        worst_weight = worst_weight.max(weight_error);
    }
    println!("quadrature: worst node {worst_node:.2e}, worst weight {worst_weight:.2e}");
}
