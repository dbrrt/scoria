//! Exact integer combinatorics and multifactorials.

use crate::coefficients::FACTORIAL;
use scoria_core::Real;

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// The number of ways to choose k of n items, exactly.
///
/// This is SciPy's `comb(n, k, exact=True)`. For real arguments or a
/// floating-point result, use [`binom`](crate::binom()).
///
/// Returns `None` if the result does not fit in `u128`.
///
/// ```
/// use scoria_special::comb;
///
/// assert_eq!(comb(52, 5), Some(2_598_960));
/// assert_eq!(comb(3, 5), Some(0));
/// assert_eq!(comb(1000, 500), None);
/// ```
pub fn comb(n: u64, k: u64) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    let k = k.min(n - k);
    let mut result = 1_u128;
    for i in 1..=k {
        // result * (n - k + i) / i is an integer. Cancelling i first means that
        // only a result that does not fit can overflow.
        let shared = gcd(result, u128::from(i));
        let factor = u128::from(n - k + i) / (u128::from(i) / shared);
        result = (result / shared).checked_mul(factor)?;
    }
    Some(result)
}

/// The number of ordered selections of k of n items, n! / (n − k)!, exactly.
///
/// Returns `None` if the result does not fit in `u128`.
///
/// ```
/// use scoria_special::perm;
///
/// assert_eq!(perm(10, 3), Some(720));
/// assert_eq!(perm(3, 5), Some(0));
/// ```
pub fn perm(n: u64, k: u64) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    // Every factor but the last is at least 2, so an overflow ends long loops.
    (0..k).try_fold(1_u128, |product, i| product.checked_mul(u128::from(n - i)))
}

/// The Stirling number of the second kind: the number of ways to split n items
/// into k nonempty groups, exactly.
///
/// Returns `None` if the result does not fit in `u128`. The cost is bounded for
/// all arguments.
///
/// The method sums C(n, d + j) times associated Stirling numbers over the number
/// j of groups with at least two items, where d = n − k (L. Comtet, *Advanced
/// Combinatorics*, 1974, chapter 5).
///
/// ```
/// use scoria_special::stirling2;
///
/// assert_eq!(stirling2(5, 3), Some(25));
/// assert_eq!(stirling2(0, 0), Some(1));
/// ```
pub fn stirling2(n: u64, k: u64) -> Option<u128> {
    if k > n || (k == 0 && n > 0) {
        return Some(0);
    }
    if k == n || k == 1 {
        return Some(1);
    }
    let d = n - k;
    // The result is at least k^d.
    if d >= 128 {
        return None;
    }
    // Row i holds, for each j, the ways to split i + j items into j groups of
    // at least two. Entries that contribute never exceed the result.
    let groups = d.min(k) as usize;
    let mut row = vec![Some(0_u128); groups + 1];
    row[0] = Some(1);
    for i in 1..=d {
        let mut next = vec![Some(0_u128); groups + 1];
        for j in 1..=groups.min(i as usize) {
            // S(m, j) = j S(m - 1, j) + (m - 1) S(m - 2, j - 1) for m = i + j.
            let join = row[j].and_then(|s| s.checked_mul(j as u128));
            let pair = row[j - 1].and_then(|s| s.checked_mul(u128::from(i) + j as u128 - 1));
            next[j] = join.zip(pair).and_then(|(a, b)| a.checked_add(b));
        }
        row = next;
    }
    (1..=groups)
        .try_fold(0_u128, |sum, j| sum.checked_add(comb(n, d + j as u64)?.checked_mul(row[j]?)?))
}

/// The double factorial n!! = n (n − 2) (n − 4) ⋯, as a floating-point number.
///
/// - **Special values**: 1 at n = 0; ∞ on overflow, for n > 300 in `f64`.
/// - **Tested accuracy**: 1e-14 for every n up to 300.
/// - **Method**: factorial table (DLMF 5.4.2).
///
/// ```
/// use scoria_special::factorial2;
///
/// assert_eq!(factorial2::<f64>(7), 105.0);
/// ```
pub fn factorial2<T: Real>(n: u32) -> T {
    let half = (n / 2) as usize;
    T::from_f64(if n > 300 {
        f64::INFINITY
    } else if n.is_multiple_of(2) {
        FACTORIAL[half] * 2.0_f64.powi(half as i32)
    } else {
        // n!! = n! / (n - 1)!! up to the largest factorial, then a product.
        let start = n.min(169);
        let below = (start / 2) as usize;
        let base = FACTORIAL[start as usize] / (FACTORIAL[below] * 2.0_f64.powi(below as i32));
        (start + 2..=n).step_by(2).fold(base, |product, i| product * f64::from(i))
    })
}

/// The multifactorial n (n − k) (n − 2k) ⋯ over positive factors, as a
/// floating-point number.
///
/// - **Special values**: 1 at n = 0; NaN at k = 0; ∞ on overflow.
/// - **Tested accuracy**: 1e-14 for n < 160 and k ≤ 12.
/// - **Method**: product from the largest factor down.
///
/// ```
/// use scoria_special::factorialk;
///
/// assert_eq!(factorialk::<f64>(10, 3), 10.0 * 7.0 * 4.0 * 1.0);
/// ```
pub fn factorialk<T: Real>(n: u32, k: u32) -> T {
    if k == 0 {
        return T::from_f64(f64::NAN);
    }
    let (mut product, mut factor) = (1.0, n);
    while factor > 1 && product < f64::INFINITY {
        product *= f64::from(factor);
        factor = factor.saturating_sub(k);
    }
    T::from_f64(product)
}
