# Contract: Scalar API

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
| `erf(x: T) -> T` | none |
| `erfc(x: T) -> T` | none |
| `erfcx(x: T) -> T` | +infinity on overflow |
| `erfinv(p: T) -> T` | signed infinity at -1 and 1; NaN outside [-1, 1] |
| `erfcinv(q: T) -> T` | +infinity at 0, -infinity at 2; NaN outside [0, 2] |
| `gammainc(a: T, x: T) -> T`, `gammaincc` | NaN for negative arguments, for a = x = 0 and for a = x = infinity |
| `gammaincinv(a: T, p: T) -> T`, `gammainccinv` | 0 or +infinity at the end probabilities; NaN outside [0, 1], for a < 0, and for a = 0 or infinity |
| `betainc(a: T, b: T, x: T) -> T`, `betaincc` | NaN for negative a or b, x outside [0, 1], and a, b both 0 or both infinite |
| `betaincinv(a: T, b: T, p: T) -> T`, `betainccinv` | 0 or 1 at the end probabilities; NaN outside [0, 1] and unless a, b are positive and finite |

`gammaln(-infinity)` is NaN; SciPy 1.18.1 returns -infinity.
