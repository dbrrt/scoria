# Contract: Array API

Module `scoria_special::array` holds one function per scalar function, with the same name. Arguments
are `&ArrayRef<T, D>`, so references to owned arrays and views both work. Results are owned arrays.

| Kind | Functions | Returns |
|------|-----------|---------|
| One array | gamma, gammaln, loggamma, gammasgn, digamma, erf, erfc, erfcx, erfinv, erfcinv | `Array<T, D>` |
| One array and an order | `polygamma(n: u32, x)` | `Array<T, D>` |
| Integer array | `factorial(n: &ArrayRef<u32, D>)` | `Array<T, D>` |
| Two arrays | beta, betaln, binom, gammainc, gammaincc, gammaincinv, gammainccinv | `Result<Array<T, _>, Error>` |
| Three arrays | betainc, betaincc, betaincinv, betainccinv | `Result<Array<T, _>, Error>` |

- Several arrays broadcast under NumPy's rules. A scalar is passed as `aview0(&x)`.
- `Error::ShapeMismatch { shapes }` lists every argument's shape.
- `Error::TooLarge { shape }` reports a result that cannot fit in the address space.
- Each element equals the scalar result bit for bit.
