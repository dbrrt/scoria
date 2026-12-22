//! Cost of elementwise application compared with a loop over a slice.

use criterion::{Criterion, criterion_group, criterion_main};
use ndarray::{Array1, aview0};
use scoria_special::{array, gamma, gammainc};
use std::hint::black_box;

fn arrays(c: &mut Criterion) {
    let x = Array1::linspace(0.1, 20.0, 1000);
    let mut group = c.benchmark_group("arrays");
    group.bench_function("gamma/array", |b| b.iter(|| array::gamma(black_box(&x))));
    group.bench_function("gamma/loop", |b| {
        b.iter(|| black_box(&x).iter().map(|&x| gamma(x)).collect::<Vec<f64>>());
    });
    group.bench_function("gammainc/array", |b| {
        b.iter(|| array::gammainc(&aview0(&5.0), black_box(&x)));
    });
    group.bench_function("gammainc/loop", |b| {
        b.iter(|| black_box(&x).iter().map(|&x| gammainc(5.0, x)).collect::<Vec<f64>>());
    });
    group.finish();
}

criterion_group!(benches, arrays);
criterion_main!(benches);
