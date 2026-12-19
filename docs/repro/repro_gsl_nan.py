# prob.babai uses GSL's Beta CDF, which returns NaN when its continued fraction does not
# converge in 512 iterations. One NaN factor makes the Babai probability NaN, and the primal
# hybrid then treats that block size as infeasible.
from sage.all import RealDistribution
from estimator import LWE, ND
from estimator.lwe_primal import PrimalHybrid
from estimator.simulator import GSA
from estimator.reduction import RC

T = RealDistribution("beta", (131191.5, 0.5))
for x in (0.999150818946324, 0.999181805357265, 0.999196871940651):
    print(f"Beta(131191.5, 1/2).cdf({x}) = {T.cum_distribution_function(x)}")

# The HE-standard n = 2^17 ternary set (schemes.py), BDD with beta = 318:
from estimator.schemes import HESv2_131072_128_ternary as P
P = P.normalize()
m = P.m + P.n
for beta in (317, 318, 320):
    bp = PrimalHybrid.beta_params(beta=beta, params=P, zeta=0, babai=False, mitm=False, m=m,
                                  red_shape_model=GSA, red_cost_model=RC.MATZOV)
    print(beta, "eta", bp.get("eta"), "babai_probability", bp.get("babai_probability"))
print("primal_bdd:", LWE.primal_bdd(P))
