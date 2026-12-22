# Data Model

**Reference dataset** (`crates/scoria-special/tests/data/<function>.csv`)

- Comment lines start with `#` and record the generator and mpmath version.
- Columns: the function's arguments, then `expected`, then `region` (`core` or `extended`).
- Numbers are shortest round-trip decimals of f64 values. mpmath evaluates the exact f64 argument.
- Expected values are finite and normal. Special values belong in the edge-case tests.

**Coefficients** (`src/coefficients.rs`): generated Chebyshev series, factorials and the digamma root.

**Real** (`scoria-core`): sealed trait implemented by f32 and f64 with conversion to and from f64.

**Error**: added with US4, when the first fallible operation exists.
