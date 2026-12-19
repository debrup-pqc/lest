# prob.amplify: the working precision 2*ceil(|log2 p|) is only just enough to tell 1 - p^2 from 1.
from sage.all import RealField, log, ceil, exp, pi
from estimator.prob import amplify, amplify_sigma

target = 0.99
print(f"{'s = sigma/q':>12} {'amplify_sigma':>14} {'exact':>14} {'ratio':>7}")
for s in (2.0, 2.5, 2.9321, 3.3, 3.7, 4.2):
    sigma, q = s, 1                                   # only sigma/q matters
    got = amplify_sigma(target, sigma, q)
    R = RealField(4096)
    adv = R(float(exp(-float(pi) * s**2)))           # the same double advantage the estimator uses
    exact = ceil(2 * log(2 - 2 * R(target)) / log(1 - adv**2))
    print(f"{s:12.4f} {float(got):14.6e} {float(exact):14.6e} {float(got / exact):7.3f}")
