# Contract: Scalar API, Gamma Family

All functions are generic over `T: Real` (f32 or f64), never panic, and return NaN for NaN input.

| Signature | At poles and outside the domain |
|-----------|---------------------------------|
| `gamma(x: T) -> T` | signed infinity at zeros; NaN at negative integers and -infinity |
| `gammaln(x: T) -> T` | +infinity at zero and negative integers; NaN at -infinity |
| `loggamma(x: T) -> T` | +infinity at zero; NaN for x < 0 |
| `gammasgn(x: T) -> T` | sign of zero at zeros; NaN at negative integers and -infinity |
| `digamma(x: T) -> T` | -infinity at +0, +infinity at -0; NaN at negative integers and -infinity |
| `polygamma(n: u32, x: T) -> T` | n >= 1: infinity at zero and negative integers, positive for odd n and negative for even n |
| `beta(a: T, b: T) -> T` | +infinity at poles, except the finite integer cases such as beta(-1, 1) = -1 |
| `betaln(a: T, b: T) -> T` | natural log of the absolute value of beta |
| `factorial<T>(n: u32) -> T` | +infinity on overflow |
| `binom(n: T, k: T) -> T` | NaN for negative integer n; 0 for integer k < 0 or integer k > integer n >= 0 |

`gammaln(-infinity)` is NaN; SciPy 1.18.1 returns -infinity.
