"""
Shared helpers for the reference-side scripts: load the reference estimator, define the attack table,
serialise parameters/costs to JSON, and run a single attack under a wall-clock limit.
"""

import math
import sys
import time
from functools import partial
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "reference" / "lattice-estimator"
sys.path.insert(0, str(REF))

from sage.all import oo, alarm, cancel_alarm  # noqa: E402
from cysignals.signals import AlarmInterrupt  # noqa: E402

from estimator import LWE, schemes  # noqa: E402,F401
from estimator import nd  # noqa: E402
from estimator.reduction import RC  # noqa: E402
from estimator.simulator import GSA  # noqa: E402
from estimator.lwe_primal import primal_usvp, primal_bdd, primal_hybrid  # noqa: E402
from estimator.lwe_dual import dual, matzov  # noqa: E402
from estimator.lwe_bkw import coded_bkw  # noqa: E402
from estimator.lwe_guess import guess_composition  # noqa: E402
from estimator.gb import arora_gb  # noqa: E402

# Same algorithms, names and models as `LWE.estimate(...)` (defaults: RC.MATZOV + GSA),
# plus the two `LWE.estimate.rough(...)` attacks (Core-SVP / RC.ADPS16).
ATTACKS = {
    "arora-gb": guess_composition(arora_gb),
    "bkw": coded_bkw,
    "usvp": partial(primal_usvp, red_cost_model=RC.MATZOV, red_shape_model=GSA),
    "bdd": partial(primal_bdd, red_cost_model=RC.MATZOV, red_shape_model=GSA),
    "bdd_hybrid": partial(primal_hybrid, mitm=False, babai=False, red_cost_model=RC.MATZOV, red_shape_model=GSA),
    "bdd_mitm_hybrid": partial(primal_hybrid, mitm=True, babai=True, red_cost_model=RC.MATZOV, red_shape_model=GSA),
    "dual": partial(dual, red_cost_model=RC.MATZOV),
    "dual_hybrid": partial(matzov, red_cost_model=RC.MATZOV),
    "rough_usvp": partial(primal_usvp, red_cost_model=RC.ADPS16, red_shape_model="gsa"),
    "rough_dual_hybrid": partial(matzov, red_cost_model=RC.ADPS16),
}

# Cheap attacks (sub-second on everything we measured) vs. expensive search-heavy ones.
CHEAP = ["usvp", "bdd", "dual", "rough_usvp"]
EXPENSIVE = ["dual_hybrid", "rough_dual_hybrid", "bdd_hybrid", "bdd_mitm_hybrid", "bkw", "arora-gb"]


# --- distributions <-> JSON -------------------------------------------------------------

def dist_from_spec(spec):
    kind = spec["kind"]
    if kind == "DiscreteGaussian":
        return nd.DiscreteGaussian(spec["stddev"])
    if kind == "CenteredBinomial":
        return nd.CenteredBinomial(spec["eta"])
    if kind == "Uniform":
        return nd.Uniform(spec["a"], spec["b"])
    if kind == "UniformMod":
        return nd.UniformMod(spec["q"])
    if kind == "SparseTernary":
        return nd.SparseTernary(spec["p"], spec["m"])
    if kind == "TUniform":
        return nd.TUniform(spec["b"])
    if kind == "Binary":
        return nd.Binary
    if kind == "Ternary":
        return nd.Ternary
    raise ValueError(kind)


def params_from_spec(spec):
    m = oo if spec["m"] == "oo" else int(spec["m"])
    return LWE.Parameters(
        n=int(spec["n"]),
        q=int(spec["q"]),
        Xs=dist_from_spec(spec["Xs"]),
        Xe=dist_from_spec(spec["Xe"]),
        m=m,
        tag=spec["id"],
    )


def _jsonable(v):
    """Convert Sage numbers etc. into plain JSON values (big numbers as floats / log2)."""
    if v is oo or v == oo:
        return "oo"
    if isinstance(v, (bool, str)) or v is None:
        return v
    try:
        f = float(v)
        if math.isinf(f):
            return "oo"
        if f == int(f) and abs(f) < 2**53:
            return int(f)
        return f
    except (TypeError, ValueError, OverflowError):
        pass
    try:
        # huge integers / reals that overflow float: store log2
        from sage.all import log
        return {"log2": float(log(v, 2))}
    except Exception:
        return str(v)


COST_KEYS_LOG2 = ("rop", "red", "svp", "guess", "mem", "m", "N", "repetitions", "|S|", "lll")


def cost_to_json(cost):
    out = {}
    for k, v in cost.items():
        if k == "problem":
            continue
        out[k] = _jsonable(v)
        if k in COST_KEYS_LOG2:
            try:
                from sage.all import RR
                # RR has an unbounded exponent; float(log(v, 2)) overflows to inf for v > 2^1024
                out[f"log2_{k}"] = "oo" if v == oo else float(RR(v).log2())
            except Exception:
                pass
    return out


def run_attack(name, params, limit):
    """
    Run one attack with a wall-clock limit. Returns a dict with status in
    {"ok", "inf", "timeout", "error"}, elapsed seconds, and the cost (if any).
    """
    f = ATTACKS[name]
    t0 = time.perf_counter()
    try:
        alarm(limit)
        try:
            cost = f(params)
        finally:
            cancel_alarm()
    except AlarmInterrupt:
        return {"status": "timeout", "seconds": time.perf_counter() - t0, "limit": limit}
    except Exception as e:  # the estimator raises for inapplicable attacks, etc.
        return {"status": "error", "seconds": time.perf_counter() - t0, "error": f"{type(e).__name__}: {e}"[:300]}
    dt = time.perf_counter() - t0
    status = "inf" if cost["rop"] == oo else "ok"
    return {"status": status, "seconds": dt, "cost": cost_to_json(cost)}
