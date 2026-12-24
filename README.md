<h1 align="center">Scoria</h1>

<p align="center">
<b>SciPy for Rust, starting with special functions.</b>
</p>

<p align="center">
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/License-MIT-blue.svg" /></a>
  <a href="https://www.rust-lang.org/tools/install"><img alt="Rust 1.96 or newer" src="https://img.shields.io/badge/rust-1.96%2B-dea584.svg" /></a>
  <a href="https://github.com/dbrrt/scoria/actions/workflows/ci.yml"><img alt="tests" src="https://img.shields.io/github/actions/workflow/status/dbrrt/scoria/ci.yml?branch=main&label=tests" /></a>
</p>

<p align="center">
  <a href="#install">Install</a> ·
  <a href="#features">Features</a> ·
  <a href="#usage">Usage</a> ·
  <a href="#benchmark">Benchmark</a> ·
  <a href="#build-from-source">Build from source</a> ·
  <a href="#license">License</a>
</p>

```rust
use scoria_special::{beta, binom, gamma};

fn main() {
    println!("{}", gamma(5.0)); // 24
    println!("{}", binom(52.0, 5.0)); // 2598960
    println!("{:.6}", beta(0.5, 0.5)); // 3.141593
}
```

## Install

Scoria needs Rust 1.96 or newer.

```bash
cargo add --git https://github.com/dbrrt/scoria scoria-special
```

## Features

- SciPy's function names, so existing knowledge carries over.
- Every function is tested against high-precision reference values, with its accuracy in the docs.
- Single values and `ndarray` arrays, in `f64` and `f32`.
- Small tail probabilities keep their digits instead of rounding to zero.
- Bad input returns NaN or infinity and never panics.
- Pure Rust, with no C or Fortran to install.

## Usage

Every function takes `f64` or `f32`. The same names in `scoria_special::array` take `ndarray` arrays and broadcast like NumPy.

```rust
use ndarray::{array, aview0};
use scoria_special::array::gammainc;

fn main() -> Result<(), scoria_special::Error> {
    let p = gammainc(&aview0(&2.0), &array![0.5, 1.0, 2.0])?;
    println!("{p:.4}"); // [0.0902, 0.2642, 0.5940]
    Ok(())
}
```

| Name | What it does |
| --- | --- |
| `gamma(x)` | Gamma function |
| `gammaln(x)` | Logarithm of the absolute value of gamma |
| `loggamma(x)` | Logarithm of gamma, for positive `x` |
| `gammasgn(x)` | Sign of gamma |
| `digamma(x)` | Logarithmic derivative of gamma |
| `polygamma(n, x)` | `n`-th derivative of digamma |
| `beta(a, b)` | Beta function |
| `betaln(a, b)` | Logarithm of the absolute value of beta |
| `factorial(n)` | Factorial of an integer |
| `binom(n, k)` | Binomial coefficient, for real `n` and `k` |
| `erf(x)`, `erfc(x)` | Error function and its complement |
| `erfcx(x)` | `erfc(x)` scaled by `exp(x²)` |
| `erfinv(p)`, `erfcinv(q)` | Inverses of `erf` and `erfc` |
| `gammainc(a, x)`, `gammaincc(a, x)` | Regularized incomplete gamma, lower and upper |
| `gammaincinv(a, p)`, `gammainccinv(a, q)` | Their inverses in `x` |
| `betainc(a, b, x)`, `betaincc(a, b, x)` | Regularized incomplete beta and its complement |
| `betaincinv(a, b, p)`, `betainccinv(a, b, q)` | Their inverses in `x` |
| `rgamma`, `poch`, `multigammaln` | Reciprocal gamma, rising factorial, multivariate gamma |
| `comb`, `perm`, `stirling2` | Exact integer counts, or `None` if too large |
| `factorial2`, `factorialk` | Multifactorials |
| `expit`, `logit`, `log_expit` | Logistic function, its inverse and its logarithm |
| `exprel`, `cosm1`, `powm1`, `xlogy`, `xlog1py` | Elementary expressions without loss of digits |
| `entr`, `rel_entr`, `kl_div`, `huber`, `pseudo_huber` | Entropy and loss functions |
| `boxcox`, `boxcox1p`, `inv_boxcox`, `inv_boxcox1p` | Box–Cox transformation and its inverse |
| `ndtr`, `log_ndtr`, `ndtri`, `ndtri_exp` | Normal distribution |
| `chdtr`, `gdtr`, `pdtr`, `bdtr`, `nbdtr`, `fdtr`, `stdtr` | Other distributions, most with a complement (`…c`) and an inverse (`…i`, `stdtrit`) |
| `zeta`, `zetac`, `hurwitz_zeta`, `spence` | Zeta functions and dilogarithm |
| `exp1`, `expi`, `expn`, `sici`, `shichi`, `dawsn`, `fresnel` | Exponential, trigonometric and Fresnel integrals |
| `ellipk`, `ellipkm1`, `ellipe`, `ellipkinc`, `ellipeinc`, `ellipj`, `agm` | Elliptic integrals and functions |
| `elliprc`, `elliprf`, `elliprd`, `elliprg`, `elliprj` | Carlson's elliptic integrals |
| `j0`, `j1`, `y0`, `y1`, `jv`, `yv` | Bessel functions |
| `i0`, `i1`, `k0`, `k1`, `iv`, `kv` | Modified Bessel functions; add `e` for the scaled form |
| `spherical_jn`, `spherical_yn`, `spherical_in`, `spherical_kn` | Spherical Bessel functions |
| `airy`, `airye` | Airy functions |
| `eval_legendre`, `eval_chebyt`, `eval_hermite`, … | Nine families of orthogonal polynomials |
| `roots_legendre`, `roots_chebyt`, `roots_hermite`, … | Nodes and weights of their Gaussian quadrature |
| `lambertw`, `owens_t`, `kolmogorov`, `kolmogi` | Lambert W, Owen's T, Kolmogorov distribution |
| `array::logsumexp`, `array::softmax`, `array::log_softmax` | Reductions over all elements of an array |

Some edge cases differ from SciPy: see the notes on the [first](https://github.com/dbrrt/scoria/blob/ff700a1/specs/001-special-functions/research.md#differences-from-scipy-observed-in-1181) and [second](https://github.com/dbrrt/scoria/blob/ff700a1/specs/002-more-special-functions/research.md#differences-from-scipy-observed-in-1181) set of functions.

## Benchmark

Compared with SciPy 1.18.1, Scoria is faster in 93 of 127 cases. It is 1.65 times as fast on average (geometric mean).

| Case | Scoria (ns) | SciPy (ns) | Speed vs. SciPy |
| --- | ---: | ---: | ---: |
| `iv`, v = 2.3, x 0 to 50 | 101.4 | 460.8 | 4.59× |
| `yv`, v = 2.3, x 0 to 50 | 429.6 | 1773.4 | 4.10× |
| `airy`, x −10 to 10 | 74.9 | 264.8 | 3.53× |
| `kv`, v = 2.3, x 0 to 50 | 145.5 | 368.6 | 2.54× |
| `zeta`, x 1 to 30 | 19.7 | 48.9 | 2.49× |
| `betaincinv`, a = 2, b = 5 | 521.3 | 941.6 | 1.81× |
| `betainc`, a = 2, b = 5 | 36.5 | 52.2 | 1.43× |
| `gamma`, x 0 to 20 | 18.0 | 23.2 | 1.29× |
| `gammainc`, a = 5, x 0 to 20 | 73.4 | 81.1 | 1.10× |
| `erf`, x −3 to 3 | 18.4 | 19.4 | 1.06× |
| `gammaln`, x 0 to 20 | 28.5 | 26.9 | 0.94× |
| `digamma`, x 0 to 20 | 28.5 | 22.8 | 0.80× |
| `betainc`, a = b = 1e4, x 0.48 to 0.52 | 1030.6 | 647.4 | 0.62× |
| `ellipe`, x 0 to 1 | 24.0 | 13.7 | 0.57× |
| `kl_div`, x 0 to 10 | 19.9 | 9.1 | 0.46× |
| `stdtrit`, df = 5 | 1329.0 | 539.1 | 0.41× |

Times are per element, for arrays of 10,000 random `f64` values on one thread of an Intel Core Ultra 7 165H. Above 1× means that Scoria is faster. This is a selection that includes the slowest cases; the [full results](tools/benchmark/RESULTS.md) cover every case and compare accuracy too.

To run it yourself, with [uv](https://docs.astral.sh/uv/) installed:

```bash
uv run --script tools/benchmark/compare.py
```

## Build from source

Clone the repository and run these commands from its root.

| Task | Description |
| --- | --- |
| `cargo test --workspace` | Run the tests |
| `cargo doc --workspace --no-deps --open` | Build and open the API docs |
| `cargo bench -p scoria-special` | Run the benchmarks |
| `uv run --script tools/benchmark/compare.py` | Compare speed and accuracy with SciPy ([results](tools/benchmark/RESULTS.md)) |
| `uv run --script tools/reference/generate.py` | Regenerate the first set of reference data |
| `uv run --script tools/reference/generate_more.py` | Regenerate the second set |

## License

[MIT](LICENSE)
