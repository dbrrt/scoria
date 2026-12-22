//! Baseline timings for the gamma family. Each case sweeps 64 inputs.

use criterion::{Criterion, criterion_group, criterion_main};
use scoria_special::*;
use std::hint::black_box;

fn inputs(lo: f64, hi: f64) -> Vec<f64> {
    (0..64).map(|i| lo + (hi - lo) * (f64::from(i) + 0.37) / 64.0).collect()
}

fn gamma_family(c: &mut Criterion) {
    let mut group = c.benchmark_group("gamma_family");
    let mut unary = |name: &str, xs: Vec<f64>, f: fn(f64) -> f64| {
        group.bench_function(name, |b| b.iter(|| xs.iter().map(|&x| f(black_box(x))).sum::<f64>()));
    };
    unary("gamma/small", inputs(0.0, 20.0), gamma);
    unary("gamma/large", inputs(20.0, 170.0), gamma);
    unary("gamma/negative", inputs(-20.0, 0.0), gamma);
    unary("gammaln/small", inputs(0.0, 20.0), gammaln);
    unary("gammaln/large", inputs(20.0, 1e6), gammaln);
    unary("loggamma", inputs(0.0, 20.0), loggamma);
    unary("gammasgn", inputs(-20.0, 0.0), gammasgn);
    unary("digamma", inputs(0.0, 20.0), digamma);
    unary("trigamma", inputs(0.0, 20.0), |x| polygamma(1, x));
    unary("factorial", inputs(0.0, 170.0), |x| factorial(x as u32));
    unary("beta/small", inputs(0.0, 10.0), |x| beta(x, 2.5));
    unary("beta/large", inputs(10.0, 500.0), |x| beta(x, 20.5));
    unary("betaln", inputs(10.0, 500.0), |x| betaln(x, 20.5));
    unary("binom/integer", inputs(0.0, 100.0), |x| binom(100.0, x.floor()));
    unary("binom/real", inputs(0.0, 100.0), |x| binom(100.5, x));
    group.finish();
}

criterion_group!(benches, gamma_family);
criterion_main!(benches);
