//! The Scoria half of `tools/benchmark/compare.py`, which starts this program.
//!
//! Usage: `scipy_comparison FUNCTION SECONDS OUTPUT COLUMN...`
//!
//! Each COLUMN is a file of little-endian f64 values holding one argument;
//! columns of length 1 broadcast. The program writes the results to OUTPUT in
//! the same format, then calls the function for about SECONDS and prints the
//! median time of a call in nanoseconds. With SECONDS = 0 nothing is timed.

use ndarray::{Array1, Zip};
use scoria_special::{array, polygamma};
use std::error::Error;
use std::hint::black_box;
use std::time::{Duration, Instant};

type Column = Array1<f64>;

fn read(path: &str) -> Result<Column, Box<dyn Error>> {
    let bytes = std::fs::read(path)?;
    let (chunks, []) = bytes.as_chunks() else {
        return Err(format!("{path}: not a whole number of f64 values").into());
    };
    let values: Vec<f64> = chunks.iter().map(|&chunk| f64::from_le_bytes(chunk)).collect();
    Ok(values.into())
}

fn run(
    seconds: f64,
    output: &str,
    f: impl Fn() -> Result<Column, scoria_special::Error>,
) -> Result<(), Box<dyn Error>> {
    let bytes: Vec<u8> = f()?.iter().flat_map(|v| v.to_le_bytes()).collect();
    std::fs::write(output, bytes)?;
    if seconds <= 0.0 {
        return Ok(());
    }
    let budget = Duration::try_from_secs_f64(seconds)?;
    let start = Instant::now();
    let mut times = Vec::new();
    while start.elapsed() < budget {
        let call = Instant::now();
        // Dropping the result is timed too, as it is in the Python half.
        drop(black_box(f()?));
        times.push(call.elapsed());
    }
    times.sort_unstable();
    println!("{}", times[times.len() / 2].as_nanos());
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [name, seconds, output, columns @ ..] = args.as_slice() else {
        return Err("usage: scipy_comparison FUNCTION SECONDS OUTPUT COLUMN...".into());
    };
    let seconds = seconds.parse()?;
    let columns = columns.iter().map(|path| read(path)).collect::<Result<Vec<_>, _>>()?;

    macro_rules! dispatch {
        (
            $($one:ident)*; $($two:ident)*; $($three:ident)*;
            $($integer:ident)*; $($several:ident)*
        ) => {
            match (name.as_str(), columns.as_slice()) {
                $((stringify!($one), [x]) => run(seconds, output, || Ok(array::$one(black_box(x)))),)*
                $((stringify!($two), [a, x]) => {
                    run(seconds, output, || array::$two(black_box(a), black_box(x)))
                })*
                $((stringify!($three), [a, b, x]) => {
                    run(seconds, output, || array::$three(black_box(a), black_box(b), black_box(x)))
                })*
                // The array versions have one n per call; the reference data has many.
                $((stringify!($integer), [n, x]) if n.len() == 1 => {
                    let n = n[0] as u32;
                    run(seconds, output, || Ok(array::$integer(black_box(n), black_box(x))))
                })*
                $((stringify!($integer), [n, x]) if n.len() == x.len() => run(seconds, output, || {
                    let f = |&n: &f64, &x: &f64| scoria_special::$integer(n as u32, x);
                    Ok(Zip::from(n).and(x).map_collect(f))
                }),)*
                // All results are computed, but only the first is written.
                $((stringify!($several), [x]) => {
                    run(seconds, output, || Ok(array::$several(black_box(x)).0))
                })*
                ("lambertw", [x]) => run(seconds, output, || Ok(array::lambertw(black_box(x), 0))),
                ("elliprj", [x, y, z, p]) => run(seconds, output, || {
                    array::elliprj(black_box(x), black_box(y), black_box(z), black_box(p))
                }),
                ("factorial", [n]) => {
                    let n = n.mapv(|n| n as u32);
                    run(seconds, output, || Ok(array::factorial(black_box(&n))))
                }
                ("polygamma", [n, x]) if n.len() == 1 => {
                    let n = n[0] as u32;
                    run(seconds, output, || Ok(array::polygamma(black_box(n), black_box(x))))
                }
                // The array version has one order per call; the reference data has many.
                ("polygamma", [n, x]) if n.len() == x.len() => run(seconds, output, || {
                    Ok(Zip::from(n).and(x).map_collect(|&n, &x| polygamma(n as u32, x)))
                }),
                _ => Err(format!("no function {name} of {} columns", columns.len()).into()),
            }
        };
    }
    dispatch! {
        gamma gammaln loggamma gammasgn digamma erf erfc erfcx erfinv erfcinv
        rgamma expit logit log_expit exprel cosm1 entr ndtr log_ndtr ndtri ndtri_exp zeta zetac
        spence exp1 expi dawsn ellipk ellipkm1 ellipe j0 j1 y0 y1 i0 i0e i1 i1e k0 k0e k1 k1e
        kolmogorov kolmogi;
        beta betaln binom gammainc gammaincc gammaincinv gammainccinv
        poch powm1 xlogy xlog1py rel_entr kl_div huber pseudo_huber boxcox boxcox1p inv_boxcox
        inv_boxcox1p chdtr chdtrc pdtr pdtrc stdtr stdtrit hurwitz_zeta elliprc ellipkinc ellipeinc
        agm jv yv iv ive kv kve owens_t;
        betainc betaincc betaincinv betainccinv
        gdtr gdtrc bdtr bdtrc nbdtr nbdtrc fdtr fdtrc elliprf elliprd elliprg;
        expn spherical_jn spherical_yn spherical_in spherical_kn eval_legendre eval_chebyt
        eval_chebyu eval_hermite eval_hermitenorm eval_laguerre;
        sici shichi fresnel airy airye
    }
}
