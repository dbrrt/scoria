//! A million random inputs per function: no panics and no endless loops (SC-004).

use scoria_special::*;
use std::hint::black_box;

const SAMPLES: usize = 1_000_000;

/// SplitMix64, so that the test needs no dependency and is reproducible.
struct Random(u64);

impl Random {
    fn bits(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Mixes arbitrary bit patterns, moderate values, integers and specials.
    fn value(&mut self) -> f64 {
        const SPECIAL: [f64; 8] =
            [0.0, -0.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN, f64::MAX, f64::MIN, 5e-324];
        let bits = self.bits();
        let unit = (bits >> 11) as f64 / (1_u64 << 53) as f64;
        match bits & 7 {
            0..=2 => f64::from_bits(self.bits()),
            3..=4 => (unit - 0.5) * 400.0,
            5 => ((unit - 0.5) * 400.0).round(),
            6 => (unit - 0.5) * 1e10,
            _ => SPECIAL[(bits >> 3) as usize & 7],
        }
    }

    fn order(&mut self) -> u32 {
        let bits = self.bits();
        if bits & 1 == 0 { (bits >> 32) as u32 } else { (bits >> 32) as u32 % 200 }
    }
}

#[test]
fn unary_functions() {
    let mut r = Random(1);
    for f in [gamma, gammaln, loggamma, gammasgn, digamma] {
        for _ in 0..SAMPLES {
            black_box(f(r.value()));
        }
    }
}

#[test]
fn binary_functions() {
    let mut r = Random(2);
    for f in [beta, betaln, binom] {
        for _ in 0..SAMPLES {
            black_box(f(r.value(), r.value()));
        }
    }
}

#[test]
fn integer_argument_functions() {
    let mut r = Random(3);
    for _ in 0..SAMPLES {
        black_box(polygamma(r.order(), r.value()));
        black_box(factorial::<f64>(r.order()));
    }
}

#[test]
fn beta_is_symmetric() {
    let mut r = Random(4);
    for _ in 0..SAMPLES {
        let (a, b) = (r.value(), r.value());
        assert_eq!(beta(a, b).to_bits(), beta(b, a).to_bits(), "beta({a:?}, {b:?})");
    }
}
