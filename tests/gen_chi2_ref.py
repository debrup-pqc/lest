"""
Reference values of the chi-squared CDF as the estimator evaluates it
(RealDistribution('chisquared', k).cum_distribution_function, i.e. GSL gsl_cdf_chisq_P) and of
scipy.special.digamma, for tests/test_chi2.c.

Usage:  sage -python tests/gen_chi2_ref.py      (writes tests/data/chi2_cdf.tsv, tests/data/digamma.tsv)
"""
import random
from pathlib import Path
from sage.all import RealDistribution
from scipy.special import digamma

D = Path(__file__).resolve().parent / "data"
rng = random.Random(5)
with open(D / "chi2_cdf.tsv", "w") as f:
    ks = sorted(set(list(range(1, 80)) + [rng.randint(80, 4000) for _ in range(120)]))
    for k in ks:
        cdf = RealDistribution("chisquared", k).cum_distribution_function
        xs = [0.0, 1e-300, 1e-12, 1e-3]
        for _ in range(25):
            xs.append(k * rng.choice([rng.uniform(0, 0.2), rng.uniform(0.2, 0.9), rng.uniform(0.9, 1.1),
                                      rng.uniform(1.1, 2.5), rng.uniform(2.5, 30)]))
        for x in xs:
            f.write(f"{k}\t{x!r}\t{float(cdf(x))!r}\n")
with open(D / "digamma.tsv", "w") as f:
    xs = [i / 2 for i in range(1, 4001)] + [rng.uniform(0.01, 30000) for _ in range(2000)]
    for x in xs:
        f.write(f"{x!r}\t{float(digamma(x))!r}\n")
