# MATZOV.cost: exp(8 a exp(-2a) tanh(a)).n(30) with a = pi^2 stddev^2. Sage rewrites exp(-2a) as
# cosh(2a) - sinh(2a) and evaluates the tree in 30-bit arithmetic, where those two terms cancel.
from sage.all import RR, pi, exp, tanh, sqrt
import math

for name, sd in (("binary", 0.5), ("CBD eta=1", math.sqrt(0.5)), ("ternary", math.sqrt(2 / 3)), ("CBD eta=2", 1.0)):
    al = pi**2 * RR(sd) ** 2
    sage30 = exp(8 * al * exp(-2 * al) * tanh(al)).n(30)
    a = math.pi**2 * sd**2
    true = math.exp(8 * a * math.exp(-2 * a) * math.tanh(a))
    print(f"{name:10s} stddev={sd:.4f}  .n(30) = {float(sage30):.10f}   true = {true:.10f}   "
          f"per guessed coordinate: {math.log2(true / float(sage30)):+.2e} bits")
print("expression Sage evaluates:", exp(8 * (pi**2 * RR(0.5)**2) * exp(-2 * (pi**2 * RR(0.5)**2)) * tanh(pi**2 * RR(0.5)**2)))
