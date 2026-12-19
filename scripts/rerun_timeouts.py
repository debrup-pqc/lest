"""
Rerun a small sample of the (set, attack) pairs on which the reference timed out in the main dataset build,
with a much longer limit, to get reference values and timings for the large-n primal hybrids.

Usage:  sage -python scripts/rerun_timeouts.py [--limit 3600] [--workers 5]
Writes: validation/lwe/long_reference.jsonl (appends; finished tasks are skipped)
"""

import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
DS = ROOT / "validation" / "lwe"
OUT = ROOT / "validation" / "lwe" / "long_reference.jsonl"

# One or two sets per (attack, n), spread over secret distributions; chosen before running.
SAMPLE = [
    ("bdd_hybrid", "n=8192"), ("bdd_hybrid", "n=8192"),
    ("bdd_hybrid", "n=16384"), ("bdd_hybrid", "n=16384"),
    ("bdd_hybrid", "n=32768"),
    ("bdd_mitm_hybrid", "n<2000"),
    ("bdd_mitm_hybrid", "n=4096"),
    ("bdd_mitm_hybrid", "n=8192"), ("bdd_mitm_hybrid", "n=8192"),
    ("bdd_mitm_hybrid", "n=16384"),
]


def pick_tasks():
    """Deterministic choice: within each (attack, n) group, sets sorted by id, spread evenly."""
    params = {}
    for line in open(DS / "params.jsonl"):
        s = json.loads(line)
        params[s["id"]] = s
    groups = {}
    for line in open(DS / "results_expensive.jsonl"):
        r = json.loads(line)
        if r["status"] != "timeout" or r["attack"] not in ("bdd_hybrid", "bdd_mitm_hybrid"):
            continue
        n = params[r["id"]]["n"]
        key = (r["attack"], "n<2000" if n < 2000 else f"n={n}")
        groups.setdefault(key, []).append(r["id"])
    want = {}
    for key in SAMPLE:
        want[key] = want.get(key, 0) + 1
    tasks = []
    for key, k in want.items():
        ids = sorted(groups[key])
        for j in range(k):
            tasks.append((params[ids[(2 * j + 1) * len(ids) // (2 * k)]], key[0]))
    return tasks


def run(task):
    import common
    from cysignals.signals import AlarmInterrupt

    spec, attack, limit = task
    t0 = time.perf_counter()
    try:
        res = common.run_attack(attack, common.params_from_spec(spec).normalize(), limit)
    except AlarmInterrupt:
        res = {"status": "timeout", "seconds": time.perf_counter() - t0, "limit": limit}
    return {"id": spec["id"], "attack": attack, "n": spec["n"], **res}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=3600)
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()

    done = set()
    if OUT.exists():
        done = {(r["id"], r["attack"]) for r in map(json.loads, open(OUT))}
    tasks = [(s, a, args.limit) for s, a in pick_tasks() if (s["id"], a) not in done]
    print(f"{len(tasks)} tasks, {args.workers} workers, limit {args.limit}s", flush=True)
    for s, a, _ in tasks:
        print(f"  {a:16s} {s['id']:12s} n={s['n']} Xs={s['Xs']['kind']}", flush=True)
    with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=1) as pool, open(OUT, "a") as f:
        for r in pool.imap_unordered(run, tasks, chunksize=1):
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f"{r['attack']:16s} {r['id']:12s} {r['status']:8s} {r['seconds']:8.1f}s", flush=True)


if __name__ == "__main__":
    main()
