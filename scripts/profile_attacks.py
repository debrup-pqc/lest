"""
Profile each attack of the reference estimator on representative parameter sets.

For every (parameter set, attack) we record:
  * wall-clock time (with a time limit),
  * cProfile self-time grouped by where it is spent (estimator module / Sage / Python),
  * the top functions by self time,
  * call counts vs. *distinct-argument* counts for the hot inner cost functions,
    i.e. how much work is redundant and could be removed by caching.

Usage:  sage -python profile_attacks.py [--limit SECONDS] [--only NAME ...]
Writes: benchmarks/reference-profile/profile.json and prof/<set>__<attack>.prof
"""

import argparse
import cProfile
import json
import pstats
import time
from collections import Counter, defaultdict
from pathlib import Path

import common
from common import ATTACKS, params_from_spec, run_attack
from estimator import reduction, lwe_dual, lwe_primal, prob

OUT = Path(__file__).resolve().parents[1] / "benchmarks" / "reference-profile"

# Representative parameter sets spanning the three families in the dataset.
PROFILE_SETS = [
    {"id": "Kyber512", "n": 512, "q": 3329, "m": 512,
     "Xs": {"kind": "CenteredBinomial", "eta": 3}, "Xe": {"kind": "CenteredBinomial", "eta": 3}},
    {"id": "Kyber1024", "n": 1024, "q": 3329, "m": 1024,
     "Xs": {"kind": "CenteredBinomial", "eta": 2}, "Xe": {"kind": "CenteredBinomial", "eta": 2}},
    {"id": "TFHE630", "n": 630, "q": 2**32, "m": "oo",
     "Xs": {"kind": "Binary"}, "Xe": {"kind": "DiscreteGaussian", "stddev": 2**32 * 2**-15}},
    {"id": "FHE_n4096_q109_ternary", "n": 4096, "q": 2**109, "m": "oo",
     "Xs": {"kind": "Ternary"}, "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}},
    {"id": "FHE_n16384_q438_ternary", "n": 16384, "q": 2**438, "m": "oo",
     "Xs": {"kind": "Ternary"}, "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}},
    {"id": "FHE_n8192_q218_sparse128", "n": 8192, "q": 2**218, "m": "oo",
     "Xs": {"kind": "SparseTernary", "p": 64, "m": 64}, "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}},
]


# --- call / distinct-argument counters ----------------------------------------------------

CALLS = Counter()
DISTINCT = defaultdict(set)


def _key(args, kwds):
    def norm(x):
        try:
            return round(float(x), 6)
        except Exception:
            return repr(x)[:80]
    return tuple(norm(a) for a in args) + tuple((k, norm(v)) for k, v in sorted(kwds.items()))


def instrument(owner, attr, label, is_method=True):
    orig = getattr(owner, attr)
    # unwrap classmethod/staticmethod descriptors
    raw = owner.__dict__.get(attr, orig)
    kind = type(raw)
    func = raw.__func__ if isinstance(raw, (classmethod, staticmethod)) else orig

    def wrapper(*args, **kwds):
        CALLS[label] += 1
        key_args = args[1:] if is_method else args
        # parameters objects hash fine; keep only scalars for the key
        DISTINCT[label].add(_key([a for a in key_args if not hasattr(a, "Xs")], kwds))
        return func(*args, **kwds)

    wrapper.__wrapped__ = func
    if kind is classmethod:
        setattr(owner, attr, classmethod(wrapper))
    elif kind is staticmethod:
        setattr(owner, attr, staticmethod(wrapper))
    else:
        setattr(owner, attr, wrapper)


def install_instrumentation():
    # reduction cost models (cost of BKZ-β in dimension d)
    for cls in (reduction.MATZOV, reduction.ADPS16):
        instrument(cls, "__call__", f"{cls.__name__}.__call__")
    instrument(reduction.GJ21, "short_vectors", "GJ21.short_vectors")
    instrument(reduction.ADPS16, "short_vectors", "ADPS16.short_vectors")
    instrument(reduction.ReductionCost, "_delta", "ReductionCost._delta", is_method=False)
    # NB: do not wrap simulator.GSA -- the estimator dispatches on `simulator is GSA`.
    # attack-level inner cost functions
    instrument(lwe_dual.MATZOV, "cost", "MATZOV.cost")
    instrument(lwe_dual.MATZOV, "Nf", "MATZOV.Nf")
    instrument(lwe_primal.PrimalHybrid, "svp_dimension", "PrimalHybrid.svp_dimension")
    instrument(lwe_primal.PrimalHybrid, "babai_cost", "PrimalHybrid.babai_cost")
    instrument(prob, "drop", "prob.drop", is_method=False)
    instrument(prob, "amplify", "prob.amplify", is_method=False)
    instrument(prob, "babai", "prob.babai", is_method=False)


def bucket(filename):
    if "/estimator/" in filename:
        return "estimator/" + filename.rsplit("/", 1)[1]
    if "/sage/" in filename:
        return "sage/" + filename.split("/sage/", 1)[1].split("/", 1)[0]
    if filename.startswith("~") or filename == "~":
        return "builtins/C"
    if "cysignals" in filename or "cypari" in filename or "gmpy" in filename:
        return "sage-deps"
    return "python/other"


def summarise(prof):
    st = pstats.Stats(prof)
    by_bucket = Counter()
    rows = []
    for (fname, line, func), (cc, nc, tt, ct, callers) in st.stats.items():
        by_bucket[bucket(fname)] += tt
        rows.append((tt, ct, nc, f"{bucket(fname)}:{line}:{func}"))
    total = sum(by_bucket.values()) or 1.0
    rows.sort(reverse=True)
    top_self = [{"func": r[3], "self_s": round(r[0], 4), "cum_s": round(r[1], 4), "calls": r[2]} for r in rows[:20]]
    rows.sort(key=lambda r: -r[1])
    top_cum = [{"func": r[3], "cum_s": round(r[1], 4), "calls": r[2]} for r in rows[:25]]
    return {
        "self_time_by_bucket": {k: round(v, 4) for k, v in by_bucket.most_common()},
        "self_time_by_bucket_pct": {k: round(100 * v / total, 1) for k, v in by_bucket.most_common()},
        "top_self": top_self,
        "top_cum": top_cum,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=600)
    ap.add_argument("--only", nargs="*", default=None, help="parameter-set ids")
    ap.add_argument("--attacks", nargs="*", default=list(ATTACKS))
    args = ap.parse_args()

    (OUT / "prof").mkdir(parents=True, exist_ok=True)
    out_path = OUT / "profile.json"
    results = json.loads(out_path.read_text()) if out_path.exists() else {}
    install_instrumentation()

    for spec in PROFILE_SETS:
        if args.only and spec["id"] not in args.only:
            continue
        params = params_from_spec(spec).normalize()
        for name in args.attacks:
            if results.get(f"{spec['id']}::{name}", {}).get("status") in ("ok", "inf", "timeout"):
                continue  # resume
            CALLS.clear()
            DISTINCT.clear()
            prof = cProfile.Profile()
            t0 = time.perf_counter()
            prof.enable()
            res = run_attack(name, params, args.limit)
            prof.disable()
            wall = time.perf_counter() - t0
            prof_file = OUT / "prof" / f"{spec['id']}__{name}.prof"
            prof.dump_stats(str(prof_file))
            entry = {
                "params": spec,
                "attack": name,
                "status": res["status"],
                "wall_s": round(wall, 3),
                "log2_rop": res.get("cost", {}).get("log2_rop"),
                "error": res.get("error"),
                "redundancy": {
                    k: {"calls": CALLS[k], "distinct": len(DISTINCT[k]),
                        "redundant_pct": round(100 * (1 - len(DISTINCT[k]) / CALLS[k]), 1) if CALLS[k] else 0.0}
                    for k in sorted(CALLS)
                },
                **summarise(prof),
            }
            results[f"{spec['id']}::{name}"] = entry
            out_path.write_text(json.dumps(results, indent=1))
            print(f"{spec['id']:26s} {name:18s} {res['status']:8s} {wall:9.2f}s  "
                  f"log2rop={entry['log2_rop']}", flush=True)


if __name__ == "__main__":
    main()
