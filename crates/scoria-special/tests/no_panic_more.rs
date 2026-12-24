//! Random inputs for feature 002: no panics and no endless loops (SC-103).

use scoria_special::*;
use std::hint::black_box;
use std::thread;

const SAMPLES: usize = 1_000_000;
/// For functions whose cost grows with their arguments by design.
const FEWER: usize = 20_000;
const THREADS: usize = 8;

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

    fn unit(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Mixes arbitrary bit patterns, moderate values, integers and specials.
    fn value(&mut self) -> f64 {
        const SPECIAL: [f64; 10] = [
            0.0,
            -0.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::MAX,
            f64::MIN,
            5e-324,
            1.0,
            -1.0,
        ];
        let unit = self.unit();
        match self.bits() % 9 {
            0 | 1 => f64::from_bits(self.bits()),
            2 | 3 => (unit - 0.5) * 60.0,
            4 => ((unit - 0.5) * 60.0).round(),
            5 => unit,
            6 => ((unit - 0.5) * 1400.0).exp(),
            7 => (unit - 0.5) * 1e6,
            _ => SPECIAL[self.bits() as usize % SPECIAL.len()],
        }
    }

    fn values<const N: usize>(&mut self) -> [f64; N] {
        std::array::from_fn(|_| self.value())
    }
}

/// Runs `f` on random streams split over threads.
fn parallel(seed: u64, samples: usize, f: impl Fn(&mut Random) + Sync) {
    thread::scope(|scope| {
        for i in 0..THREADS as u64 {
            let f = &f;
            scope.spawn(move || {
                let mut r = Random(seed * 1000 + i);
                (0..samples / THREADS).for_each(|_| f(&mut r));
            });
        }
    });
}

#[test]
fn unary_functions() {
    parallel(1, SAMPLES, |r| {
        for f in [
            rgamma, expit, logit, log_expit, exprel, cosm1, entr, ndtr, log_ndtr, ndtri, ndtri_exp,
            zeta, zetac, spence, exp1, expi, dawsn, ellipk, ellipkm1, ellipe, j0, j1, y0, y1, i0,
            i0e, i1, i1e, k0, k0e, k1, k1e, kolmogorov, kolmogi,
        ] {
            black_box(f(r.value()));
        }
        let x = r.value();
        black_box((sici(x), shichi(x), fresnel(x), airye(x)));
        black_box((lambertw(x, 0), lambertw(x, -1), multigammaln(x, 5)));
    });
}

#[test]
fn elementary_functions_of_two_arguments() {
    parallel(2, SAMPLES, |r| {
        let [a, b] = r.values();
        for f in [
            poch,
            powm1,
            xlogy,
            xlog1py,
            rel_entr,
            kl_div,
            huber,
            pseudo_huber,
            boxcox,
            boxcox1p,
            inv_boxcox,
            inv_boxcox1p,
            hurwitz_zeta,
            elliprc,
            ellipkinc,
            ellipeinc,
            agm,
            owens_t,
        ] {
            black_box(f(a, b));
        }
        black_box(ellipj(a, b));
        let divergence = kl_div(a, b);
        assert!(divergence.is_nan() || divergence >= 0.0, "{divergence:?} for {a:?}, {b:?}");
    });
}

#[test]
fn distributions() {
    parallel(3, SAMPLES, |r| {
        let [a, b, c] = r.values();
        for p in [chdtr(a, b), chdtrc(a, b), pdtr(a, b), pdtrc(a, b), stdtr(a, b)] {
            assert!(p.is_nan() || (0.0..=1.0).contains(&p), "{p:?} for {a:?}, {b:?}");
        }
        for f in [gdtr, gdtrc, bdtr, bdtrc, nbdtr, nbdtrc, fdtr, fdtrc, bdtri, nbdtri] {
            let p = f(a, b, c);
            assert!(p.is_nan() || (0.0..=1.0).contains(&p), "{p:?} for {a:?}, {b:?}, {c:?}");
        }
        black_box((chdtri(a, b), pdtri(a, b), stdtrit(a, b), fdtri(a, b, c)));
    });
}

#[test]
fn carlson_integrals() {
    parallel(4, SAMPLES, |r| {
        let [x, y, z, p] = r.values();
        for value in [elliprf(x, y, z), elliprd(x, y, z), elliprg(x, y, z), elliprj(x, y, z, p)] {
            assert!(value.is_nan() || value >= 0.0, "{value:?} for {x:?}, {y:?}, {z:?}, {p:?}");
        }
    });
}

#[test]
fn bessel_functions() {
    parallel(5, SAMPLES, |r| {
        let [v, x] = r.values();
        black_box((iv(v, x), ive(v, x), kv(v, x), kve(v, x)));
        let n = r.bits() as u32 % 60;
        black_box((spherical_in(n, x), spherical_kn(r.bits() as u32, x), expn(n, x)));
    });
    // The recurrences of J and Y take up to 1e5 steps, but never more.
    parallel(6, FEWER, |r| {
        let [v, x] = r.values();
        black_box((jv(v, x), yv(v, x), airy(x)));
        black_box((spherical_jn(r.bits() as u32, x), spherical_yn(r.bits() as u32, x)));
    });
}

#[test]
fn integer_functions() {
    parallel(7, FEWER, |r| {
        let (n, k) = (r.bits() >> (r.bits() % 64), r.bits() >> (r.bits() % 64));
        black_box((comb(n, k), perm(n, k), stirling2(n, k)));
        black_box((factorial2::<f64>(n as u32), factorialk::<f64>(n as u32, k as u32)));
        let [a, b, x] = r.values();
        let n = n as u32 % 1000;
        for f in [eval_legendre, eval_hermite, eval_hermitenorm, eval_laguerre] {
            black_box(f(n, x));
        }
        black_box((eval_chebyt(k as u32, x), eval_chebyu(k as u32, x)));
        black_box((eval_genlaguerre(n, a, x), eval_gegenbauer(n, a, x), eval_jacobi(n, a, b, x)));
    });
}

#[test]
fn quadrature_rules() {
    parallel(8, 4_000, |r| {
        let [a, b] = r.values();
        let n = r.bits() as usize % 12;
        let rules = [roots_genlaguerre(n, a), roots_gegenbauer(n, a), roots_jacobi(n, a, b)];
        for (x, w) in rules.into_iter().flatten() {
            assert!(x.iter().chain(&w).all(|v| v.is_finite()), "n = {n}, {a:?}, {b:?}: {x}, {w}");
        }
    });
}
