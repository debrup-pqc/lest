"""
Reference datasets for the NTRU estimator and SIS large_norm.

  ntru   NTRU.estimate()'s five attacks (usvp, dsd, bdd, bdd_hybrid, bdd_mitm_hybrid; MATZOV, GSA)
         on the NTRU sets in schemes.py and on random instances. Each attack is run on
         params.normalize(), as NTRU.estimate() does. Two sets: development (--seed 30, with the
         schemes) and held-out (--seed 31), the latter not looked at until the port is done.
  sis    SIS large_norm ([C:DucEspPos23]_, as SIS.estimate() calls it: ZGSA shape) under MATZOV and
         ADPS16, on Euclidean instances with length bound > q.

Usage:
  sage -python scripts/gen_ntru_sis.py ntru --seed 30 --sets 120 --schemes --out validation/ntru-dev
  sage -python scripts/gen_ntru_sis.py ntru --seed 31 --sets 80 --out validation/ntru-heldout
  sage -python scripts/gen_ntru_sis.py sis --seed 32 --sets 60 --out validation/sis-large-norm
"""

import argparse
import json
import math
import multiprocessing as mp
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reference" / "lattice-estimator"))
sys.path.insert(0, str(ROOT / "scripts"))

NTRU_ATTACKS = ["usvp", "dsd", "bdd", "bdd_hybrid", "bdd_mitm_hybrid"]


# --- parameter sets ---------------------------------------------------------------------

def dist_spec(rng, n):
    r = rng.random()
    if r < 0.25:
        return {"kind": "UniformMod", "q": 3}
    if r < 0.40:
        return {"kind": "Ternary"}
    if r < 0.60:
        return {"kind": "CenteredBinomial", "eta": rng.randint(1, 4)}
    return {"kind": "DiscreteGaussian", "stddev": round(rng.uniform(0.6, 6.0), 3)}


def ntru_params(count, seed):
    rng = random.Random(seed)
    specs = []
    for i in range(count):
        u = rng.random()
        n = rng.randint(64, 256) if u < 0.4 else rng.randint(257, 768) if u < 0.85 else rng.randint(769, 1100)
        lb = math.log2(n ** 2.484 / math.exp(6))      # conf.ntru_fatigue_lb: overstretched above
        if rng.random() < 0.4:
            log2q = lb + rng.uniform(0.2, 8)
        else:
            log2q = rng.uniform(max(7.0, lb - 8), lb)
        q = 2 ** round(log2q) if rng.random() < 0.4 else int(2 ** log2q) | 1
        r = rng.random()
        if r < 0.55:                                    # equal distributions: dsd applies
            Xs = Xe = dist_spec(rng, n)
        elif r < 0.80:
            Xs, Xe = dist_spec(rng, n), dist_spec(rng, n)
        else:                                           # sparse secret, for the hybrids
            h = rng.randint(8, max(9, n // 8))
            Xs, Xe = {"kind": "SparseTernary", "p": h, "m": h}, dist_spec(rng, n)
        specs.append({"id": f"ntru{seed}-{i:04d}", "n": n, "q": q, "m": n, "Xs": Xs, "Xe": Xe,
                      "ntru_type": rng.choice(["matrix", "circulant", "fixed"])})
    return specs


def scheme_specs():
    from estimator import schemes, nd

    def spec(D):
        if isinstance(D, nd.SparseTernary):
            return {"kind": "SparseTernary", "p": int(D.p), "m": int(D.m)}
        if isinstance(D, nd.Uniform):        # UniformMod(q) is a function returning a Uniform
            return {"kind": "Uniform", "a": int(D.bounds[0]), "b": int(D.bounds[1])}
        if isinstance(D, nd.DiscreteGaussian):
            return {"kind": "DiscreteGaussian", "stddev": float(D.stddev)}
        raise ValueError(D)

    out = []
    for name in dir(schemes):
        P = getattr(schemes, name)
        if type(P).__name__ == "NTRUParameters":
            out.append({"id": name, "n": int(P.n), "q": int(P.q), "m": int(P.m), "Xs": spec(P.Xs),
                        "Xe": spec(P.Xe), "ntru_type": P.ntru_type})
    return out


def sis_params(count, seed):
    rng = random.Random(seed)
    specs = []
    for i in range(count):
        n = rng.choice([rng.randint(32, 256), rng.randint(256, 1024)])
        m = n + rng.randint(n // 4, 3 * n)
        q = rng.choice([2 ** rng.randint(5, 14), rng.randint(17, 20000) | 1])
        nu = round(q * rng.uniform(1.02, 6.0), 3)
        specs.append({"id": f"sisln{seed}-{i:04d}", "n": n, "q": q, "m": m, "length_bound": nu, "norm": "2"})
    return specs


def sis_scheme_specs():
    from estimator import schemes
    from sage.all import oo
    out = []
    for name in dir(schemes):
        P = getattr(schemes, name)
        if type(P).__name__ == "SISParameters" and P.norm != oo:
            out.append({"id": name, "n": int(P.n), "q": int(P.q), "m": int(P.m),
                        "length_bound": float(P.length_bound), "norm": "2"})
    return out


# --- running the reference -------------------------------------------------------------

def make_ntru(spec):
    import common
    from estimator import NTRU
    return NTRU.Parameters(n=spec["n"], q=spec["q"], Xs=common.dist_from_spec(spec["Xs"]),
                           Xe=common.dist_from_spec(spec["Xe"]), m=spec["m"], tag=spec["id"],
                           ntru_type=spec["ntru_type"])


def ntru_attack(name):
    from functools import partial
    from estimator import ntru
    from estimator.reduction import RC
    from estimator.simulator import GSA
    kw = dict(red_cost_model=RC.MATZOV, red_shape_model=GSA)
    return {
        "usvp": partial(ntru.primal_usvp, **kw),
        "dsd": partial(ntru.primal_dsd, **kw),
        "bdd": partial(ntru.primal_bdd, **kw),
        "bdd_hybrid": partial(ntru.primal_hybrid, mitm=False, babai=False, **kw),
        "bdd_mitm_hybrid": partial(ntru.primal_hybrid, mitm=True, babai=True, **kw),
    }[name]


def sis_attack(model):
    from functools import partial
    from estimator.sis_large_norm import large_norm
    from estimator.reduction import RC
    return partial(large_norm, red_cost_model=getattr(RC, model), red_shape_model="zgsa")


def run(task):
    import common
    from estimator import SIS
    from sage.all import alarm, cancel_alarm, oo
    from cysignals.signals import AlarmInterrupt

    kind, spec, what, limit = task
    t0 = time.perf_counter()
    try:
        alarm(limit)
        try:
            if kind == "ntru":
                cost = ntru_attack(what)(make_ntru(spec).normalize())
            else:
                P = SIS.Parameters(n=spec["n"], q=spec["q"], length_bound=spec["length_bound"], m=spec["m"], norm=2,
                                   tag=spec["id"])
                cost = sis_attack(what)(P)
        finally:
            cancel_alarm()
        res = {"status": "inf" if cost["rop"] == oo else "ok", "cost": common.cost_to_json(cost)}
    except AlarmInterrupt:
        res = {"status": "timeout", "limit": limit}
    except Exception as e:
        res = {"status": "error", "error": f"{type(e).__name__}: {e}"[:300]}
    res["seconds"] = time.perf_counter() - t0
    key = "attack" if kind == "ntru" else "model"
    return {"id": spec["id"], key: what, **res}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["ntru", "sis"])
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--sets", type=int, required=True)
    ap.add_argument("--schemes", action="store_true", help="also the sets in schemes.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=600)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.kind == "ntru":
        specs = (scheme_specs() if args.schemes else []) + ntru_params(args.sets, args.seed)
        whats = NTRU_ATTACKS
    else:
        specs = (sis_scheme_specs() if args.schemes else []) + sis_params(args.sets, args.seed)
        whats = ["MATZOV", "ADPS16"]
    with open(out / "params.jsonl", "w") as f:
        for s in specs:
            f.write(json.dumps(s) + "\n")

    path = out / "results.jsonl"
    key = "attack" if args.kind == "ntru" else "model"
    done = {(r["id"], r[key]) for r in map(json.loads, open(path))} if path.exists() else set()
    tasks = [(args.kind, s, w, args.limit) for w in whats for s in specs if (s["id"], w) not in done]
    print(f"{len(tasks)} tasks ({len(done)} done), {args.workers} workers", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=1) as pool, open(path, "a") as f:
        for i, r in enumerate(pool.imap_unordered(run, tasks, chunksize=1), 1):
            f.write(json.dumps(r) + "\n")
            f.flush()
            if i % 50 == 0:
                print(f"  [{i}/{len(tasks)} {(time.time() - t0) / 60:5.1f} min]", flush=True)
    print(f"done in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
