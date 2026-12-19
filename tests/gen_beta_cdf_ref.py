"""
Reference values of the Beta(a, 1/2) CDF as the reference estimator sees them (Sage's
RealDistribution, i.e. GSL), including the inputs for which GSL returns NaN.

Usage:  sage -python tests/gen_beta_cdf_ref.py     (writes tests/data/beta_cdf.tsv)
"""

import random
from pathlib import Path

from sage.all import RealDistribution

OUT = Path(__file__).resolve().parent / "data" / "beta_cdf.tsv"


def main():
    rng = random.Random(1)
    rows = []
    ks = [2, 3, 4, 5, 10, 50, 200, 1000, 5000, 20000, 80000, 150000, 200003, 262384, 262385, 300000, 520000]
    for k in ks:
        a = (k - 1) / 2
        cdf = RealDistribution("beta", (a, 0.5)).cum_distribution_function
        xs = [rng.random() for _ in range(40)]
        xs += [1 - 10 ** -rng.uniform(0, 16) for _ in range(120)]
        xs += [1 - rng.uniform(0.2, 30) / a for _ in range(120) if a > 30]   # around the peak
        xs += [rng.uniform(0.999, 0.99999) for _ in range(200)]              # GSL NaN territory for large a
        for x in xs:
            if 0 < x < 1:
                rows.append((a, x, float(cdf(x))))
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w") as f:
        for a, x, c in rows:
            f.write(f"{a.hex()}\t{x.hex()}\t{'nan' if c != c else c.hex()}\n")
    print(f"{len(rows)} rows, {sum(c != c for _, _, c in rows)} NaN -> {OUT}")


if __name__ == "__main__":
    main()
