"""
High-precision values of ln I_t(1/2, a), the factor of the Babai probability in corrected mode,
including the inputs where GSL returns NaN (mpmath at 60 digits).

Usage:  sage -python tests/gen_beta_tail_ref.py     (writes tests/data/beta_tail.tsv)
"""

import random
from pathlib import Path

import mpmath

OUT = Path(__file__).resolve().parent / "data" / "beta_tail.tsv"


def ln_tail(t, a):
    """ln I_t(1/2, a) = ln( 2 int_0^sqrt(t) (1 - u^2)^(a-1) du / B(1/2, a) ), by quadrature."""
    top = mpmath.sqrt(t)
    scale = 1 / mpmath.sqrt(a)                 # width of the integrand's bulk
    pts = [mpmath.mpf(0)]
    while pts[-1] + scale < top and len(pts) < 200:
        pts.append(pts[-1] + scale)
    pts.append(top)
    f = lambda u: (1 - u * u) ** (a - 1)
    integral = mpmath.quad(f, pts)
    return mpmath.log(2 * integral) - (mpmath.loggamma(0.5) + mpmath.loggamma(a) - mpmath.loggamma(a + 0.5))


def main():
    mpmath.mp.dps = 60
    rng = random.Random(9)
    rows = []
    for k in (2, 3, 10, 200, 5000, 80000, 262384, 262385, 520000):
        a = (k - 1) / 2
        ts = [10 ** -rng.uniform(0, 12) for _ in range(30)]
        ts += [rng.uniform(0.2, 30) / a for _ in range(30)]          # around the mean 1/(2a)
        ts += [1 - rng.uniform(0.999, 0.99999) for _ in range(20)]   # GSL NaN territory
        for t in ts:
            if 0 < t < 1:
                v = ln_tail(mpmath.mpf(t), mpmath.mpf(a))
                rows.append((a, t, float(v)))
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w") as f:
        for a, t, v in rows:
            f.write(f"{a.hex()}\t{t.hex()}\t{v.hex()}\n")
    print(f"{len(rows)} rows -> {OUT}")


if __name__ == "__main__":
    main()
