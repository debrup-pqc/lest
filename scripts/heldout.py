"""
Held-out validation set for the C estimator.

The main LWE dataset was used while developing the port, so agreement on it could reflect
tuning. This script draws fresh parameter sets, with a different seed and deliberately different
shapes (dimensions that are not powers of two, composite and power-of-two moduli, other noise
widths, unbalanced sparse secrets, assorted sample counts), and runs the reference on them.
The C code must not be changed in response to what this set shows without saying so.

Usage:
  sage -python scripts/heldout.py [--seed 20261003] [--out validation/lwe-heldout-1]
                                 [--sets 400] [--subset 80] [--workers 8] [--limit 600]
Writes <out>/params.jsonl, results_cheap.jsonl, results_expensive.jsonl (resumable).
Compare with:  python3 tools/check.py --dataset <out>
"""

import argparse
import json
import multiprocessing as mp
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "validation" / "lwe-heldout-1"
SEED = 20261003


def random_modulus(rng, bits):
    kind = rng.random()
    if kind < 0.2:
        return 2 ** int(bits)                       # power of two
    q = rng.getrandbits(int(bits)) | (1 << (int(bits) - 1))
    return q | 1 if kind < 0.8 else q & ~1 | 2      # mostly odd, sometimes even composite


def random_secret(rng, n):
    r = rng.random()
    if r < 0.15:
        return {"kind": "Binary"}
    if r < 0.30:
        return {"kind": "Ternary"}
    if r < 0.45:
        return {"kind": "CenteredBinomial", "eta": rng.randint(1, 6)}
    if r < 0.60:
        return {"kind": "DiscreteGaussian", "stddev": round(rng.uniform(0.9, 8.0), 3)}
    if r < 0.70:
        a = rng.randint(1, 4)
        return {"kind": "Uniform", "a": -a, "b": a + rng.choice([0, 0, 1])}
    h = rng.randint(max(8, n // 40), max(16, n // 4))
    p = rng.randint(h // 3, h)                      # unbalanced, down to sparse binary
    return {"kind": "SparseTernary", "p": p, "m": h - p}


def random_error(rng):
    r = rng.random()
    if r < 0.55:
        return {"kind": "DiscreteGaussian", "stddev": round(rng.uniform(1.0, 10.0), 3)}
    if r < 0.75:
        return {"kind": "CenteredBinomial", "eta": rng.randint(1, 8)}
    if r < 0.90:
        a = rng.randint(1, 6)
        return {"kind": "Uniform", "a": -a, "b": a}
    return {"kind": "TUniform", "b": rng.randint(0, 6)}


def gen_params(count, seed=SEED):
    rng = random.Random(seed)
    specs = []
    for i in range(count):
        if rng.random() < 0.6:
            # FHE-like: larger n, modulus around the 128-bit boundary (log q ~ n / 38)
            n = rng.randint(300, 3000)
            bits = max(12, n / 38 * rng.uniform(0.6, 1.6))
        else:
            # KEM-like: small modulus
            n = rng.randint(200, 1400)
            bits = rng.uniform(10, 24)
        r = rng.random()
        m = "oo" if r < 0.6 else n if r < 0.75 else 2 * n if r < 0.85 else rng.randint(n // 2, 3 * n)
        specs.append({"id": f"held-{i:04d}", "family": "heldout", "n": n, "q": random_modulus(rng, bits),
                      "m": m, "Xs": random_secret(rng, n), "Xe": random_error(rng)})
    return specs


def run(task):
    import common
    from cysignals.signals import AlarmInterrupt

    spec, attack, limit = task
    t0 = time.perf_counter()
    try:
        res = common.run_attack(attack, common.params_from_spec(spec).normalize(), limit)
    except AlarmInterrupt:
        res = {"status": "timeout", "seconds": time.perf_counter() - t0, "limit": limit}
    except Exception as e:  # e.g. normalize() raising
        res = {"status": "error", "seconds": time.perf_counter() - t0, "error": f"{type(e).__name__}: {e}"[:300]}
    return {"id": spec["id"], "attack": attack, **res}


def main():
    import common

    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--sets", type=int, default=400)
    ap.add_argument("--subset", type=int, default=80, help="sets that also get the expensive attacks")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=600)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    specs = gen_params(args.sets, args.seed)
    with open(out / "params.jsonl", "w") as f:
        for s in specs:
            f.write(json.dumps(s) + "\n")

    plan = [("cheap", common.CHEAP, specs, 120), ("expensive", common.EXPENSIVE, specs[: args.subset], args.limit)]
    for tier, attacks, tier_specs, limit in plan:
        path = out / f"results_{tier}.jsonl"
        done = set()
        if path.exists():
            done = {(r["id"], r["attack"]) for r in map(json.loads, open(path))}
        tasks = [(s, a, 120 if a == "arora-gb" else limit) for a in attacks for s in tier_specs
                 if (s["id"], a) not in done]
        print(f"{tier}: {len(tasks)} tasks ({len(done)} done), {args.workers} workers", flush=True)
        t0 = time.time()
        # one task per worker process: an interrupted FLINT call must not poison later tasks
        with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=1) as pool, open(path, "a") as f:
            for i, r in enumerate(pool.imap_unordered(run, tasks, chunksize=1), 1):
                f.write(json.dumps(r) + "\n")
                f.flush()
                if i % 100 == 0:
                    print(f"  [{i}/{len(tasks)} {(time.time() - t0) / 60:5.1f} min]", flush=True)
        print(f"{tier}: done in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
