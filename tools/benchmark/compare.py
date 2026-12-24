# /// script
# requires-python = "==3.13.*"
# dependencies = ["scipy==1.18.1", "numpy==2.5.5"]
# ///
"""Compare the speed and accuracy of scoria-special with scipy.special.

Run from anywhere:  uv run --script tools/benchmark/compare.py
Prints a Markdown report; progress goes to stderr.

Speed: both libraries evaluate the same f64 arrays, single-threaded, and
allocate their results. Each round times Scoria and then SciPy, so that slow
drift of the machine affects both.
Accuracy: both are compared with the mpmath values in
crates/scoria-special/tests/data, using the error definition of the tests.
"""

import argparse
import csv
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from statistics import geometric_mean, median

import numpy as np
import scipy
from scipy import special

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "scoria-special" / "tests" / "data"
# As in tests/reference.rs: an absolute error counts where the result is below 1.
HAS_ZEROS = {"gammaln", "loggamma", "digamma", "polygamma", "betaln"}

# Label, function, arguments. A pair is a range to sample; a number is fixed.
# The ranges follow crates/scoria-special/benches.
CASES = [
    ("gamma, 0 to 20", "gamma", (0, 20)),
    ("gamma, 20 to 170", "gamma", (20, 170)),
    ("gamma, -20 to 0", "gamma", (-20, 0)),
    ("gammaln, 0 to 20", "gammaln", (0, 20)),
    ("gammaln, 20 to 1e6", "gammaln", (20, 1e6)),
    ("loggamma, 0 to 20", "loggamma", (0, 20)),
    ("gammasgn, -20 to 0", "gammasgn", (-20, 0)),
    ("digamma, 0 to 20", "digamma", (0, 20)),
    ("polygamma, n = 1, 0 to 20", "polygamma", 1, (0, 20)),
    ("factorial, 0 to 170", "factorial", (0, 171)),
    ("beta, a 0 to 10, b = 2.5", "beta", (0, 10), 2.5),
    ("beta, a 10 to 500, b = 20.5", "beta", (10, 500), 20.5),
    ("betaln, a 10 to 500, b = 20.5", "betaln", (10, 500), 20.5),
    ("binom, n = 100, integer k", "binom", 100, (0, 101)),
    ("binom, n = 100.5, real k", "binom", 100.5, (0, 100)),
    ("erf, -3 to 3", "erf", (-3, 3)),
    ("erfc, 0 to 10", "erfc", (0, 10)),
    ("erfcx, 0 to 20", "erfcx", (0, 20)),
    ("erfinv, -1 to 1", "erfinv", (-1, 1)),
    ("erfcinv, 0 to 0.1", "erfcinv", (0, 0.1)),
    ("gammainc, a = 5, x 0 to 20", "gammainc", 5, (0, 20)),
    ("gammainc, a = 1e4, x 9e3 to 11e3", "gammainc", 1e4, (9e3, 11e3)),
    ("gammaincc, a = 5, x 0 to 20", "gammaincc", 5, (0, 20)),
    ("gammaincinv, a = 5", "gammaincinv", 5, (0, 1)),
    ("gammainccinv, a = 5", "gammainccinv", 5, (0, 1)),
    ("betainc, a = 2, b = 5", "betainc", 2, 5, (0, 1)),
    ("betainc, a = b = 1e4, x 0.48 to 0.52", "betainc", 1e4, 1e4, (0.48, 0.52)),
    ("betaincc, a = 2, b = 5", "betaincc", 2, 5, (0, 1)),
    ("betaincinv, a = 2, b = 5", "betaincinv", 2, 5, (0, 1)),
    ("betainccinv, a = 2, b = 5", "betainccinv", 2, 5, (0, 1)),
    # Feature 002.
    ("rgamma, 0 to 20", "rgamma", (0, 20)),
    ("poch, z 0 to 20, m = 2.5", "poch", (0, 20), 2.5),
    ("expit, -30 to 30", "expit", (-30, 30)),
    ("logit, 0 to 1", "logit", (0, 1)),
    ("log_expit, -30 to 30", "log_expit", (-30, 30)),
    ("exprel, -5 to 5", "exprel", (-5, 5)),
    ("cosm1, -6 to 6", "cosm1", (-6, 6)),
    ("powm1, x 0 to 10, y = 0.3", "powm1", (0, 10), 0.3),
    ("xlogy, 0 to 10", "xlogy", (0, 10), (0, 10)),
    ("xlog1py, 0 to 10", "xlog1py", (0, 10), (0, 10)),
    ("entr, 0 to 10", "entr", (0, 10)),
    ("rel_entr, 0 to 10", "rel_entr", (0, 10), (0, 10)),
    ("kl_div, 0 to 10", "kl_div", (0, 10), (0, 10)),
    ("huber, delta = 1, r -5 to 5", "huber", 1, (-5, 5)),
    ("pseudo_huber, delta = 1, r -5 to 5", "pseudo_huber", 1, (-5, 5)),
    ("boxcox, x 0 to 10, lambda = 0.5", "boxcox", (0, 10), 0.5),
    ("boxcox1p, x 0 to 10, lambda = 0.5", "boxcox1p", (0, 10), 0.5),
    ("inv_boxcox, y 0 to 10, lambda = 0.5", "inv_boxcox", (0, 10), 0.5),
    ("inv_boxcox1p, y 0 to 10, lambda = 0.5", "inv_boxcox1p", (0, 10), 0.5),
    ("ndtr, -8 to 8", "ndtr", (-8, 8)),
    ("log_ndtr, -30 to 8", "log_ndtr", (-30, 8)),
    ("ndtri, 0 to 1", "ndtri", (0, 1)),
    ("ndtri_exp, -100 to 0", "ndtri_exp", (-100, 0)),
    ("chdtr, v = 5, x 0 to 20", "chdtr", 5, (0, 20)),
    ("chdtrc, v = 5, x 0 to 20", "chdtrc", 5, (0, 20)),
    ("gdtr, a = 2, b = 5, x 0 to 10", "gdtr", 2, 5, (0, 10)),
    ("gdtrc, a = 2, b = 5, x 0 to 10", "gdtrc", 2, 5, (0, 10)),
    ("pdtr, k = 5, m 0 to 20", "pdtr", 5, (0, 20)),
    ("pdtrc, k = 5, m 0 to 20", "pdtrc", 5, (0, 20)),
    ("bdtr, k = 5, n = 20, p 0 to 1", "bdtr", 5, 20, (0, 1)),
    ("bdtrc, k = 5, n = 20, p 0 to 1", "bdtrc", 5, 20, (0, 1)),
    ("nbdtr, k = 5, n = 10, p 0 to 1", "nbdtr", 5, 10, (0, 1)),
    ("nbdtrc, k = 5, n = 10, p 0 to 1", "nbdtrc", 5, 10, (0, 1)),
    ("fdtr, 5 and 10 degrees, x 0 to 5", "fdtr", 5, 10, (0, 5)),
    ("fdtrc, 5 and 10 degrees, x 0 to 5", "fdtrc", 5, 10, (0, 5)),
    ("stdtr, df = 5, t -5 to 5", "stdtr", 5, (-5, 5)),
    ("stdtrit, df = 5", "stdtrit", 5, (0, 1)),
    ("zeta, 1 to 30", "zeta", (1, 30)),
    ("zetac, 1 to 30", "zetac", (1, 30)),
    ("hurwitz_zeta, x 1 to 20, q = 2.5", "hurwitz_zeta", (1, 20), 2.5),
    ("spence, 0 to 10", "spence", (0, 10)),
    ("exp1, 0 to 20", "exp1", (0, 20)),
    ("expi, 0 to 50", "expi", (0, 50)),
    ("expn, n = 3, x 0 to 20", "expn", 3, (0, 20)),
    ("sici, 0 to 50", "sici", (0, 50)),
    ("shichi, 0 to 50", "shichi", (0, 50)),
    ("dawsn, -10 to 10", "dawsn", (-10, 10)),
    ("fresnel, -10 to 10", "fresnel", (-10, 10)),
    ("elliprc, 0 to 10", "elliprc", (0, 10), (0, 10)),
    ("elliprf, 0 to 10", "elliprf", (0, 10), (0, 10), (0, 10)),
    ("elliprd, 0 to 10", "elliprd", (0, 10), (0, 10), (0, 10)),
    ("elliprg, 0 to 10", "elliprg", (0, 10), (0, 10), (0, 10)),
    ("elliprj, 0 to 10", "elliprj", (0, 10), (0, 10), (0, 10), (0, 10)),
    ("ellipk, 0 to 1", "ellipk", (0, 1)),
    ("ellipkm1, 0 to 1", "ellipkm1", (0, 1)),
    ("ellipe, 0 to 1", "ellipe", (0, 1)),
    ("ellipkinc, phi 0 to 1.5, m = 0.5", "ellipkinc", (0, 1.5), 0.5),
    ("ellipeinc, phi 0 to 1.5, m = 0.5", "ellipeinc", (0, 1.5), 0.5),
    ("agm, 0 to 10", "agm", (0, 10), (0, 10)),
    ("j0, 0 to 50", "j0", (0, 50)),
    ("j1, 0 to 50", "j1", (0, 50)),
    ("y0, 0 to 50", "y0", (0, 50)),
    ("y1, 0 to 50", "y1", (0, 50)),
    ("i0, 0 to 50", "i0", (0, 50)),
    ("i0e, 0 to 50", "i0e", (0, 50)),
    ("i1, 0 to 50", "i1", (0, 50)),
    ("i1e, 0 to 50", "i1e", (0, 50)),
    ("k0, 0 to 50", "k0", (0, 50)),
    ("k0e, 0 to 50", "k0e", (0, 50)),
    ("k1, 0 to 50", "k1", (0, 50)),
    ("k1e, 0 to 50", "k1e", (0, 50)),
    ("jv, v = 2.5, x 0 to 50", "jv", 2.5, (0, 50)),
    ("jv, v = 2.3, x 0 to 50", "jv", 2.3, (0, 50)),
    ("yv, v = 2.5, x 0 to 50", "yv", 2.5, (0, 50)),
    ("yv, v = 2.3, x 0 to 50", "yv", 2.3, (0, 50)),
    ("iv, v = 2.5, x 0 to 50", "iv", 2.5, (0, 50)),
    ("iv, v = 2.3, x 0 to 50", "iv", 2.3, (0, 50)),
    ("ive, v = 2.5, x 0 to 50", "ive", 2.5, (0, 50)),
    ("kv, v = 2.5, x 0 to 50", "kv", 2.5, (0, 50)),
    ("kv, v = 2.3, x 0 to 50", "kv", 2.3, (0, 50)),
    ("kve, v = 2.5, x 0 to 50", "kve", 2.5, (0, 50)),
    ("spherical_jn, n = 3, x 0 to 50", "spherical_jn", 3, (0, 50)),
    ("spherical_yn, n = 3, x 0 to 50", "spherical_yn", 3, (0, 50)),
    ("spherical_in, n = 3, x 0 to 50", "spherical_in", 3, (0, 50)),
    ("spherical_kn, n = 3, x 0 to 50", "spherical_kn", 3, (0, 50)),
    ("airy, -10 to 10", "airy", (-10, 10)),
    ("airye, 0 to 10", "airye", (0, 10)),
    ("eval_legendre, n = 10", "eval_legendre", 10, (-1, 1)),
    ("eval_chebyt, n = 10", "eval_chebyt", 10, (-1, 1)),
    ("eval_chebyu, n = 10", "eval_chebyu", 10, (-1, 1)),
    ("eval_hermite, n = 10", "eval_hermite", 10, (-3, 3)),
    ("eval_hermitenorm, n = 10", "eval_hermitenorm", 10, (-3, 3)),
    ("eval_laguerre, n = 10", "eval_laguerre", 10, (0, 10)),
    ("lambertw, 0 to 10", "lambertw", (0, 10)),
    ("owens_t, 0 to 3", "owens_t", (0, 3), (0, 3)),
    ("kolmogorov, 0 to 3", "kolmogorov", (0, 3)),
    ("kolmogi, 0 to 1", "kolmogi", (0, 1)),
]
# Functions that SciPy offers under another name.
SCIPY_NAMES = {"hurwitz_zeta": "zeta"}
# The first argument is an integer.
INTEGER_FIRST = {"factorial", "polygamma", "expn"}
# Data files that are not named after the function. Of several results, only the
# first is compared.
FILES = {
    "sici": "sici_si",
    "shichi": "shichi_shi",
    "fresnel": "fresnel_s",
    "airy": "airy_ai",
    "airye": "airye_ai",
    "lambertw": "lambertw_0",
}
INTEGER_SAMPLES = {"factorial, 0 to 170", "binom, n = 100, integer k"}


def progress(message):
    print(message, file=sys.stderr, flush=True)


def build():
    """Build the Scoria half and return the path of its executable."""
    command = ["cargo", "build", "--release", "--locked", "-p", "scoria-special"]
    command += ["--example", "scipy_comparison", "--message-format", "json"]
    out = subprocess.run(command, cwd=ROOT, check=True, stdout=subprocess.PIPE, text=True).stdout
    built = [json.loads(line).get("executable") for line in out.splitlines()]
    return next(path for path in reversed(built) if path)


def pin():
    """Stay on one of the fastest cores, because some CPUs mix fast and slow ones."""
    if not hasattr(os, "sched_setaffinity"):
        return "not pinned"

    def max_frequency(cpu):
        path = Path(f"/sys/devices/system/cpu/cpu{cpu}/cpufreq/cpuinfo_max_freq")
        return int(path.read_text()) if path.exists() else 0

    cpu = max(os.sched_getaffinity(0), key=max_frequency)
    os.sched_setaffinity(0, {cpu})  # The Scoria process inherits this.
    return f"pinned to CPU {cpu}"


def cpu_name():
    info = Path("/proc/cpuinfo")
    if info.exists():
        for line in info.read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def scoria(program, name, columns, seconds):
    """Return Scoria's results and the median time of a call in ns."""
    with tempfile.TemporaryDirectory() as directory:
        paths = [os.path.join(directory, str(i)) for i in range(len(columns))]
        for path, column in zip(paths, columns):
            np.asarray(column, dtype="<f8").tofile(path)
        output = os.path.join(directory, "output")
        command = [program, name, str(seconds), output, *paths]
        out = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True).stdout
        return np.fromfile(output, dtype="<f8"), float(out) if out else None


def scipy_call(name, columns):
    f = getattr(special, SCIPY_NAMES.get(name, name))
    if name in INTEGER_FIRST or name.startswith(("eval_", "spherical_")):
        columns = [columns[0].astype(np.int64), *columns[1:]]
    return lambda: f(*columns)


def scipy_values(name, columns):
    result = scipy_call(name, columns)()
    # airy, sici and others return a tuple, and lambertw returns complex numbers.
    return np.real(result[0] if isinstance(result, tuple) else result)


def scipy_time(name, columns, seconds):
    """Return the median time of a call in ns."""
    call, times = scipy_call(name, columns), []
    clock = time.perf_counter_ns
    end = clock() + seconds * 1e9
    while clock() < end:
        start = clock()
        call()
        times.append(clock() - start)
    return median(times)


def speed(program, size, rounds, seconds):
    rng = np.random.default_rng(20261223)
    print("| Case | Scoria (ns) | SciPy (ns) | SciPy / Scoria | Range over rounds |")
    print("| --- | ---: | ---: | ---: | ---: |")
    ratios = []
    for label, name, *arguments in CASES:
        progress(f"speed: {label}")
        columns = []
        for argument in arguments:
            if isinstance(argument, tuple):
                column = rng.uniform(*argument, size)
                columns.append(np.floor(column) if label in INTEGER_SAMPLES else column)
            else:
                columns.append(np.array([float(argument)]))
        ours, theirs = [], []
        for _ in range(rounds):
            ours.append(scoria(program, name, columns, seconds)[1] / size)
            theirs.append(scipy_time(name, columns, seconds) / size)
        by_round = [t / o for o, t in zip(ours, theirs)]
        ratios.append(median(by_round))
        print(
            f"| {label} | {median(ours):.1f} | {median(theirs):.1f} | {ratios[-1]:.2f} "
            f"| {min(by_round):.2f} to {max(by_round):.2f} |"
        )
    faster = sum(ratio > 1 for ratio in ratios)
    print(f"\nScoria is faster in {faster} of {len(ratios)} cases. ", end="")
    print(f"The geometric mean of SciPy / Scoria is {geometric_mean(ratios):.2f}.")
    print("Scoria's factorial is a table lookup, while SciPy's evaluates gamma.")


def worst(got, expected, scale):
    """Format the largest error, counting NaN and wrong infinities as failures."""
    if not len(expected):
        return "-"
    with np.errstate(all="ignore"):
        error = np.where(got == expected, 0.0, np.abs(got - expected) / scale)
    finite = np.isfinite(error)
    text = f"{error[finite].max():.1e}" if finite.any() else "-"
    return text if finite.all() else f"{text}, {np.sum(~finite)} not finite"


def accuracy(program):
    print("| Function | Scoria, core | SciPy, core | Scoria, extended | SciPy, extended |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for name in dict.fromkeys(name for _, name, *_ in CASES):
        path = DATA / f"{FILES.get(name, name)}.csv"
        if not path.exists():  # Some inverses are only tested by a round trip.
            continue
        progress(f"accuracy: {name}")
        with open(path) as file:
            head, *rows = csv.reader(line for line in file if not line.startswith("#"))
        table = dict(zip(head, zip(*rows)))
        core = np.array(table.pop("region")) == "core"
        recorded = table.pop("scale", None)
        *columns, expected = [np.array(column, dtype=float) for column in table.values()]
        scale = np.maximum(np.abs(expected), 1.0) if name in HAS_ZEROS else np.abs(expected)
        if recorded and recorded[0]:
            scale = np.array(recorded, dtype=float)
        results = [scoria(program, name, columns, 0)[0], scipy_values(name, columns)]
        cells = [
            worst(got[region], expected[region], scale[region])
            for region in (core, ~core)
            for got in results
        ]
        print(f"| {name} | {' | '.join(cells)} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="*", help="time only these functions, without accuracy")
    parser.add_argument("--size", type=int, default=10_000, help="elements per array")
    parser.add_argument("--rounds", type=int, default=5, help="rounds per case")
    parser.add_argument("--seconds", type=float, default=0.05, help="time per library and round")
    options = parser.parse_args()
    if options.size < 1 or options.rounds < 1 or options.seconds <= 0:
        parser.error("size, rounds and seconds must be positive")

    if options.only:
        CASES[:] = [case for case in CASES if case[1] in options.only]
        if not CASES:
            parser.error("no case matches --only")

    program = build()
    pinned = pin()
    rustc = subprocess.run(["rustc", "--version"], cwd=ROOT, check=True, capture_output=True, text=True)
    print("# Scoria compared with SciPy\n")
    print("Generated by `uv run --script tools/benchmark/compare.py`.\n")
    print(f"- CPU: {cpu_name()}, {pinned}")
    print(f"- {platform.system()} {platform.machine()}, {rustc.stdout.strip()}, release profile")
    print(f"- SciPy {scipy.__version__}, NumPy {np.__version__}, Python {platform.python_version()}")
    print("\n## Speed\n")
    print(f"Nanoseconds per element on f64 arrays of {options.size} random elements, one thread.")
    print(f"Median of {options.rounds} rounds. A ratio above 1 means that Scoria is faster.\n")
    speed(program, options.size, options.rounds, options.seconds)
    if options.only:
        return
    print("\n## Accuracy\n")
    print("Largest error against the mpmath reference data. The regions are defined in the")
    print("plans of features [001](https://github.com/dbrrt/scoria/blob/ff700a1/specs/001-special-functions/plan.md#accuracy-regions) and")
    print("[002](https://github.com/dbrrt/scoria/blob/ff700a1/specs/002-more-special-functions/plan.md#accuracy-regions). Errors are relative, or")
    print(f"absolute below 1 for {', '.join(sorted(HAS_ZEROS))}. For oscillating functions of")
    print("feature 002 they are relative to the local amplitude. Of functions with several results, only")
    print("the first is compared.")
    print("Scoria is developed against these same points, which favours it. Inverses are")
    print("ill-conditioned at some points, where a large error is unavoidable in f64. The digamma")
    print("points include some within 1e-9 of a pole.\n")
    accuracy(program)


if __name__ == "__main__":
    main()
