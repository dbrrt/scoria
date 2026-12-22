//! Baseline timings for the error functions. Each case sweeps 64 inputs.

use criterion::{Criterion, criterion_group, criterion_main};
use scoria_special::*;
use std::hint::black_box;

fn inputs(lo: f64, hi: f64) -> Vec<f64> {
    (0..64).map(|i| lo + (hi - lo) * (f64::from(i) + 0.37) / 64.0).collect()
}

fn error_functions(c: &mut Criterion) {
    let mut group = c.benchmark_group("error_functions");
    let mut unary = |name: &str, xs: Vec<f64>, f: fn(f64) -> f64| {
        group.bench_function(name, |b| b.iter(|| xs.iter().map(|&x| f(black_box(x))).sum::<f64>()));
    };
    unary("erf", inputs(-3.0, 3.0), erf);
    unary("erfc", inputs(0.0, 10.0), erfc);
    unary("erfcx", inputs(0.0, 20.0), erfcx);
    unary("erfinv", inputs(-1.0, 1.0), erfinv);
    unary("erfcinv", inputs(0.0, 0.1), erfcinv);
    group.finish();
}

criterion_group!(benches, error_functions);
criterion_main!(benches);
