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
- `f64` and `f32` through the same functions.
- Bad input returns NaN or infinity and never panics.
- Pure Rust, with no C or Fortran to install.

## Usage

The gamma family is ready. Error functions, incomplete gamma and beta, and array support come next.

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

A few edge cases [differ from SciPy](specs/001-special-functions/research.md#differences-from-scipy-observed-in-1181).

## Build from source

Clone the repository and run these commands from its root.

| Task | Description |
| --- | --- |
| `cargo test --workspace` | Run the tests |
| `cargo doc --workspace --no-deps --open` | Build and open the API docs |
| `cargo bench -p scoria-special` | Run the benchmarks |
| `uv run --script tools/reference/generate.py` | Regenerate the reference data |

## License

[MIT](LICENSE)
