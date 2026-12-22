//! Baseline timings for the incomplete functions. Each case sweeps 64 inputs.

use criterion::{Criterion, criterion_group, criterion_main};
use scoria_special::*;
use std::hint::black_box;

fn inputs(lo: f64, hi: f64) -> Vec<f64> {
    (0..64).map(|i| lo + (hi - lo) * (f64::from(i) + 0.37) / 64.0).collect()
}

fn incomplete_functions(c: &mut Criterion) {
    let mut group = c.benchmark_group("incomplete_functions");
    let mut unary = |name: &str, xs: Vec<f64>, f: fn(f64) -> f64| {
        group.bench_function(name, |b| b.iter(|| xs.iter().map(|&x| f(black_box(x))).sum::<f64>()));
    };
    unary("gammainc/a=5", inputs(0.0, 20.0), |x| gammainc(5.0, x));
    unary("gammainc/a=1e4", inputs(9e3, 11e3), |x| gammainc(1e4, x));
    unary("gammaincc/a=5", inputs(0.0, 20.0), |x| gammaincc(5.0, x));
    unary("gammaincinv/a=5", inputs(0.0, 1.0), |p| gammaincinv(5.0, p));
    unary("gammainccinv/a=5", inputs(0.0, 1.0), |q| gammainccinv(5.0, q));
    unary("betainc/2,5", inputs(0.0, 1.0), |x| betainc(2.0, 5.0, x));
    unary("betainc/1e4,1e4", inputs(0.48, 0.52), |x| betainc(1e4, 1e4, x));
    unary("betaincc/2,5", inputs(0.0, 1.0), |x| betaincc(2.0, 5.0, x));
    unary("betaincinv/2,5", inputs(0.0, 1.0), |p| betaincinv(2.0, 5.0, p));
    unary("betainccinv/2,5", inputs(0.0, 1.0), |q| betainccinv(2.0, 5.0, q));
    group.finish();
}

criterion_group!(benches, incomplete_functions);
criterion_main!(benches);
