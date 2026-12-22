//! A million random inputs per function: no panics and no endless loops (SC-004).

use scoria_special::*;
use std::hint::black_box;
use std::thread;

const SAMPLES: usize = 1_000_000;
const THREADS: usize = 8;

/// Runs `f` on SAMPLES random streams split over threads, since the inverse
/// functions iterate and are slower than the others.
fn parallel(seed: u64, f: impl Fn(&mut Random) + Sync) {
    thread::scope(|scope| {
        for i in 0..THREADS as u64 {
            let f = &f;
            scope.spawn(move || {
                let mut r = Random(seed * 1000 + i);
                for _ in 0..SAMPLES / THREADS {
                    f(&mut r);
                }
            });
        }
    });
}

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

    /// Mostly a probability, sometimes any value.
    fn probability(&mut self) -> f64 {
        let bits = self.bits();
        let unit = (bits >> 11) as f64 / (1_u64 << 53) as f64;
        match bits & 7 {
            0 => self.value(),
            1 => (-700.0 * unit).exp(),
            2 => 1.0 - (-36.0 * unit).exp(),
            _ => unit,
        }
    }

    /// Mostly a valid shape parameter over many magnitudes.
    fn shape(&mut self) -> f64 {
        let bits = self.bits();
        let unit = (bits >> 11) as f64 / (1_u64 << 53) as f64;
        match bits & 7 {
            0 => self.value(),
            1 => ((unit - 0.5) * 1400.0).exp(),
            2..=4 => ((unit - 0.5) * 40.0).exp(),
            _ => unit * 100.0,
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

#[test]
fn error_functions() {
    let mut r = Random(5);
    for f in [erf, erfc, erfcx, erfinv, erfcinv] {
        for _ in 0..SAMPLES {
            black_box(f(r.value()));
            black_box(f(r.probability()));
        }
    }
}

/// Probabilities must lie in [0, 1], or be NaN for invalid input only.
#[track_caller]
fn assert_probability(p: f64, valid: bool, context: &dyn Fn() -> String) {
    let good = if valid { (0.0..=1.0).contains(&p) } else { p.is_nan() };
    assert!(good, "{p:?} for {}", context());
}

#[test]
fn incomplete_gamma_functions() {
    parallel(6, |r| {
        let (a, x) = (r.shape(), r.shape());
        // Half the points lie near the mean, where the methods change.
        let x = if r.bits() & 1 == 0 { x } else { a * (1.0 + 0.1 * (r.probability() - 0.5)) };
        let valid = a >= 0.0 && x >= 0.0 && a + x > 0.0 && !(a.is_infinite() && x.is_infinite());
        let context = || format!("a = {a:?}, x = {x:?}");
        let (p, q) = (gammainc(a, x), gammaincc(a, x));
        assert_probability(p, valid, &context);
        assert_probability(q, valid, &context);
        if valid {
            assert!((p + q - 1.0).abs() < 1e-12, "{p:e} + {q:e} for {}", context());
        }
    });
}

#[test]
fn incomplete_beta_functions() {
    parallel(7, |r| {
        let (a, b, x) = (r.shape(), r.shape(), r.probability());
        let x = if r.bits() & 1 == 0 { x } else { a / (a + b) * (1.0 + 0.1 * (x - 0.5)) };
        let valid = a >= 0.0
            && b >= 0.0
            && a.max(b) > 0.0
            && a.min(b) < f64::INFINITY
            && (0.0..=1.0).contains(&x);
        let context = || format!("a = {a:?}, b = {b:?}, x = {x:?}");
        let (p, q) = (betainc(a, b, x), betaincc(a, b, x));
        assert_probability(p, valid, &context);
        assert_probability(q, valid, &context);
        if valid {
            assert!((p + q - 1.0).abs() < 1e-12, "{p:e} + {q:e} for {}", context());
        }
    });
}

#[test]
fn incomplete_gamma_inverses() {
    parallel(8, |r| {
        let (a, p) = (r.shape(), r.probability());
        for x in [gammaincinv(a, p), gammainccinv(a, p)] {
            let valid = a > 0.0 && a.is_finite() && (0.0..=1.0).contains(&p);
            assert!(!valid || x >= 0.0, "{x:?} for a = {a:?}, p = {p:?}");
        }
    });
}

#[test]
fn incomplete_beta_inverses() {
    parallel(9, |r| {
        let (a, b, p) = (r.shape(), r.shape(), r.probability());
        for x in [betaincinv(a, b, p), betainccinv(a, b, p)] {
            let valid = a > 0.0 && b > 0.0 && a.max(b).is_finite() && (0.0..=1.0).contains(&p);
            let inside = (0.0..=1.0).contains(&x);
            assert!(!valid || inside, "{x:?} for a = {a:?}, b = {b:?}, p = {p:?}");
        }
    });
}

#[test]
fn incomplete_inverses_round_trip() {
    /// Relative error on the smaller tail.
    fn error(p: f64, tails: (f64, f64)) -> f64 {
        if p <= 0.5 { (tails.0 / p - 1.0).abs() } else { (tails.1 / (1.0 - p) - 1.0).abs() }
    }
    parallel(10, |r| {
        let mut parameter = || 0.3 * (10.0 * (r.bits() >> 11) as f64 / (1_u64 << 53) as f64).exp();
        let (a, b) = (parameter(), parameter());
        let p = r.probability();
        if !(1e-12..=1.0 - 1e-12).contains(&p) {
            return;
        }
        let x = gammaincinv(a, p);
        if x > 1e-300 {
            let err = error(p, (gammainc(a, x), gammaincc(a, x)));
            assert!(err < 1e-11, "error {err:e} for a = {a:?}, p = {p:?}, x = {x:?}");
        }
        let x = betaincinv(a, b, p);
        // Close to 1, rounding x alone changes the upper tail too much.
        if x > 1e-300 && x < 0.999 {
            let err = error(p, (betainc(a, b, x), betaincc(a, b, x)));
            assert!(err < 1e-10, "error {err:e} for a = {a:?}, b = {b:?}, p = {p:?}, x = {x:?}");
        }
    });
}
