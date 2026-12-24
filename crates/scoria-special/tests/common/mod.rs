//! Loading and checking of generated reference data.

// Each test crate uses only a part of this module.
#![allow(dead_code)]

use std::path::Path;

/// Accuracy targets for one function, from the feature specification.
pub struct Targets {
    pub core: f64,
    pub extended: f64,
    /// Whether the function has zeros, where an absolute error is accepted.
    pub has_zeros: bool,
}

struct Row {
    args: Vec<f64>,
    expected: f64,
    core: bool,
}

fn load(name: &str) -> Vec<Row> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/{name}.csv"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path:?}: {e}"));
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|line| {
            let mut fields: Vec<&str> = line.split(',').collect();
            let core = match fields.pop() {
                Some("core") => true,
                Some("extended") => false,
                other => panic!("{name}: bad region {other:?}"),
            };
            let mut args: Vec<f64> = fields.iter().map(|f| f.parse().unwrap()).collect();
            let expected = args.pop().unwrap();
            Row { args, expected, core }
        })
        .collect()
}

fn error(got: f64, expected: f64, has_zeros: bool) -> f64 {
    if got == expected {
        return 0.0;
    }
    let absolute = (got - expected).abs();
    // Dividing by at least 1 is the absolute-error allowance near zeros.
    let scale = if has_zeros { expected.abs().max(1.0) } else { expected.abs() };
    absolute / scale
}

/// Checks an f64 function against its dataset and prints the worst errors.
pub fn check(name: &str, targets: Targets, f: impl Fn(&[f64]) -> f64) {
    let rows = load(name);
    let mut failures = Vec::new();
    for (region, core, target) in
        [("core", true, targets.core), ("extended", false, targets.extended)]
    {
        let (mut worst, mut at, mut count) = (0.0, Vec::new(), 0);
        for row in rows.iter().filter(|r| r.core == core) {
            count += 1;
            let got = f(&row.args);
            let err = error(got, row.expected, targets.has_zeros);
            if err.is_nan() || err > target {
                failures.push(format!(
                    "{:?}: got {got:e}, expected {:e}, error {err:.2e}",
                    row.args, row.expected
                ));
            }
            if err > worst {
                (worst, at) = (err, row.args.clone());
            }
        }
        println!(
            "{name:10} {region:9} {count:4} points, worst {worst:.2e} at {at:?} (target {target:.0e})"
        );
    }
    assert!(!rows.is_empty(), "{name}: no reference data");
    assert!(
        failures.is_empty(),
        "{name}: {} of {} points miss the target:\n{}",
        failures.len(),
        rows.len(),
        failures.iter().take(15).cloned().collect::<Vec<_>>().join("\n")
    );
}

/// Checks an inverse. Where it is ill-conditioned, recovering the probability
/// (the last argument) through the forward function is accepted instead.
pub fn check_inverse(
    name: &str,
    targets: Targets,
    inverse: impl Fn(&[f64]) -> f64,
    forward: impl Fn(&[f64], f64) -> f64,
) {
    let mut round_trips = 0;
    for row in load(name) {
        let target = if row.core { targets.core } else { targets.extended };
        let x = inverse(&row.args);
        let direct = error(x, row.expected, false);
        if direct <= target {
            continue;
        }
        round_trips += 1;
        let p = *row.args.last().unwrap();
        let recovered = error(forward(&row.args, x), p, false);
        assert!(
            recovered <= target,
            "{name}{:?}: got {x:e}, expected {:e}, round trip error {recovered:.2e}",
            row.args,
            row.expected
        );
    }
    println!("{name}: {round_trips} points accepted by round trip");
}

/// Checks the f32 version at the dataset arguments rounded to f32.
///
/// The f64 kernel supplies the expected value, because the dataset holds
/// values at f64 arguments. `check` validates that kernel.
pub fn check_f32(
    name: &str,
    has_zeros: bool,
    f: impl Fn(&[f32]) -> f32,
    f64_version: impl Fn(&[f64]) -> f64,
) {
    let mut compared = 0;
    for row in load(name) {
        let args: Vec<f32> = row.args.iter().map(|&a| a as f32).collect();
        let wide: Vec<f64> = args.iter().map(|&a| f64::from(a)).collect();
        let expected = f64_version(&wide);
        let normal = f64::from(f32::MIN_POSITIVE)..=f64::from(f32::MAX);
        if !normal.contains(&expected.abs()) {
            continue;
        }
        compared += 1;
        let got = f64::from(f(&args));
        let err = error(got, expected, has_zeros);
        assert!(err <= 1e-6, "{name} f32 {args:?}: got {got:e}, expected {expected:e}");
    }
    assert!(compared > 30, "{name}: only {compared} points representable in f32");
}

/// A row of feature 002, whose error is measured relative to `scale`.
struct ScaledRow {
    args: Vec<f64>,
    expected: f64,
    scale: f64,
    core: bool,
}

fn load_scaled(name: &str) -> Vec<ScaledRow> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/{name}.csv"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path:?}: {e}"));
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|line| {
            let mut fields: Vec<&str> = line.split(',').collect();
            let core = fields.pop() == Some("core");
            let scale = fields.pop().unwrap();
            let mut args: Vec<f64> = fields.iter().map(|f| f.parse().unwrap()).collect();
            let expected: f64 = args.pop().unwrap();
            let scale = if scale.is_empty() { expected.abs() } else { scale.parse().unwrap() };
            ScaledRow { args, expected, scale, core }
        })
        .collect()
}

/// Checks a function of feature 002 in both precisions. `f` receives the
/// arguments and whether to evaluate in f32.
pub fn check_scaled(name: &str, core: f64, extended: f64, f: impl Fn(&[f64], bool) -> f64) {
    let rows = load_scaled(name);
    assert!(rows.len() >= 200, "{name}: only {} points", rows.len());
    let mut failures = Vec::new();
    for (region, in_core, target) in [("core", true, core), ("extended", false, extended)] {
        let (mut worst, mut at, mut count) = (0.0, Vec::new(), 0);
        for row in rows.iter().filter(|r| r.core == in_core) {
            count += 1;
            let got = f(&row.args, false);
            let err =
                if got == row.expected { 0.0 } else { (got - row.expected).abs() / row.scale };
            if err.is_nan() || err > target {
                failures.push(format!(
                    "{:?}: got {got:e}, expected {:e}, error {err:.2e}",
                    row.args, row.expected
                ));
            }
            if err > worst {
                (worst, at) = (err, row.args.clone());
            }
        }
        println!("{name:16} {region:9} {count:4} points, worst {worst:.2e} at {at:?}");
    }
    assert!(
        failures.is_empty(),
        "{name}: {} of {} points miss the target:\n{}",
        failures.len(),
        rows.len(),
        failures.iter().take(12).cloned().collect::<Vec<_>>().join("\n")
    );
    // f32 is compared with the f64 kernel at the rounded arguments.
    let mut compared = 0;
    for row in &rows {
        let args: Vec<f64> = row.args.iter().map(|&a| f64::from(a as f32)).collect();
        let expected = f(&args, false);
        let normal = f64::from(f32::MIN_POSITIVE)..=f64::from(f32::MAX);
        if !normal.contains(&expected.abs()) {
            continue;
        }
        compared += 1;
        let got = f(&args, true);
        assert!((got - expected).abs() <= 1e-6 * expected.abs(), "{name} f32 {args:?}: {got:e}");
    }
    assert!(compared > 30, "{name}: only {compared} points representable in f32");
}
