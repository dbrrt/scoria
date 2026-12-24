//! Baseline timings of feature 002, one or two functions per kernel.

use criterion::{Criterion, criterion_group, criterion_main};
use scoria_special::*;
use std::hint::black_box;

/// Times `f` over 1000 points between `low` and `high`.
fn sweep<T>(c: &mut Criterion, name: &str, low: f64, high: f64, f: impl Fn(f64) -> T) {
    let step = (high - low) / 1000.0;
    let points: Vec<f64> = (0..1000).map(|i| low + (f64::from(i) + 0.5) * step).collect();
    c.bench_function(name, |b| {
        b.iter(|| {
            for &x in &points {
                black_box(f(black_box(x)));
            }
        });
    });
}

fn statistics(c: &mut Criterion) {
    sweep(c, "expit", -30.0, 30.0, expit);
    sweep(c, "log_ndtr", -30.0, 8.0, log_ndtr);
    sweep(c, "stdtr/df = 5", -5.0, 5.0, |t| stdtr(5.0, t));
    sweep(c, "fdtr/5, 10", 0.0, 5.0, |x| fdtr(5.0, 10.0, x));
    sweep(c, "owens_t/a = 0.7", 0.0, 3.0, |h| owens_t(h, 0.7));
    sweep(c, "kolmogorov", 0.0, 3.0, kolmogorov);
    sweep(c, "lambertw", 0.0, 10.0, |x| lambertw(x, 0));
}

fn integrals(c: &mut Criterion) {
    sweep(c, "zeta", 1.0, 30.0, zeta);
    sweep(c, "spence", 0.0, 10.0, spence);
    sweep(c, "exp1", 0.0, 20.0, exp1);
    sweep(c, "sici", 0.0, 50.0, sici);
    sweep(c, "fresnel", 0.0, 10.0, fresnel);
    sweep(c, "elliprf", 0.0, 10.0, |x| elliprf(x, 1.0, 2.0));
    sweep(c, "elliprj", 0.0, 10.0, |x| elliprj(x, 1.0, 2.0, 3.0));
    sweep(c, "ellipk", 0.0, 1.0, ellipk);
    sweep(c, "ellipj/m = 0.5", 0.0, 10.0, |u| ellipj(u, 0.5));
}

fn bessel(c: &mut Criterion) {
    sweep(c, "j0", 0.0, 50.0, j0);
    sweep(c, "k1e", 0.0, 50.0, k1e);
    sweep(c, "jv/v = 2.5", 0.0, 50.0, |x| jv(2.5, x));
    sweep(c, "kv/v = 2.5", 0.0, 50.0, |x| kv(2.5, x));
    sweep(c, "airy", -10.0, 10.0, airy);
}

fn orthogonal(c: &mut Criterion) {
    sweep(c, "eval_legendre/n = 10", -1.0, 1.0, |x| eval_legendre(10, x));
    c.bench_function("roots_legendre/n = 64", |b| b.iter(|| roots_legendre(black_box(64))));
}

criterion_group!(benches, statistics, integrals, bessel, orthogonal);
criterion_main!(benches);
