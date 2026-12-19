"""
Run the reference estimator over the main LWE parameter sets and store every attack's output.

Each (parameter set, attack) is one task, run in a pool of worker processes with a
wall-clock limit and a memory guard. Results are appended to a JSONL file, so the run can
be interrupted and resumed; tasks already present are skipped.

Usage:
  sage -python build_dataset.py --tier cheap     [--workers 9] [--limit 120]
  sage -python build_dataset.py --tier expensive [--workers 9] [--limit 300] [--subset 600]

Writes: validation/lwe/results_<tier>.jsonl and validation/lwe/metadata_<tier>.json
"""

import argparse
import json
import multiprocessing as mp
import os
import platform
import random
import signal
import subprocess
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "validation" / "lwe"
MEM_LIMIT_GB = 4.0

_worker_state = {}


def _worker_init():
    import common  # noqa: F401  heavy Sage import, once per worker
    import psutil

    _worker_state["memout"] = False
    proc = psutil.Process()

    def watchdog():
        while True:
            time.sleep(0.5)
            if proc.memory_info().rss > MEM_LIMIT_GB * 2**30 and not _worker_state["memout"]:
                _worker_state["memout"] = True
                os.kill(os.getpid(), signal.SIGALRM)  # surfaces as AlarmInterrupt in the task

    threading.Thread(target=watchdog, daemon=True).start()


def _run(task):
    import gc
    from common import AlarmInterrupt, params_from_spec, run_attack

    spec, attack, limit = task
    _worker_state["memout"] = False
    params = params_from_spec(spec).normalize()
    t0 = time.perf_counter()
    try:
        res = run_attack(attack, params, limit)
    except AlarmInterrupt:
        # a second alarm (watchdog + wall clock) landed inside run_attack's own handler
        res = {"status": "timeout", "seconds": time.perf_counter() - t0, "limit": limit}
    if res["status"] == "timeout" and _worker_state["memout"]:
        res["status"] = "memout"
        res["mem_limit_gb"] = MEM_LIMIT_GB
    gc.collect()
    return {"id": spec["id"], "attack": attack, **res}


def stratified_subset(specs, k, seed=7):
    """Pick k sets spread evenly over (family, n-bucket, secret kind); keep all anchors."""
    rng = random.Random(seed)
    anchors = [s for s in specs if s["family"] == "anchor"]
    rest = [s for s in specs if s["family"] != "anchor"]
    strata = {}
    for s in rest:
        nb = s["n"] if s["family"] == "fhe" else (s["n"] // 256 if s["family"] == "pqc" else s["n"] // 200)
        strata.setdefault((s["family"], nb, s["Xs"]["kind"]), []).append(s)
    for v in strata.values():
        rng.shuffle(v)
    picked, i = [], 0
    budget = max(k - len(anchors), 0)
    while len(picked) < budget and any(len(v) > i for v in strata.values()):
        for key in sorted(strata):
            if len(strata[key]) > i and len(picked) < budget:
                picked.append(strata[key][i])
        i += 1
    return anchors + picked


def write_metadata(tier, limit, per_attack):
    ref = OUT.parents[1] / "reference" / "lattice-estimator"
    commit = subprocess.run(["git", "-C", str(ref), "log", "-1", "--format=%H %cI"],
                            capture_output=True, text=True).stdout.strip()
    from sage.all import version
    meta = {
        "reference": "https://github.com/malb/lattice-estimator",
        "reference_commit": commit,
        "sage_version": version(),
        "python": platform.python_version(),
        "machine": f"{platform.machine()} {platform.platform()}",
        "cpu": subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip(),
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "cost_models": {
            "default attacks": "red_cost_model=RC.MATZOV, red_shape_model=GSA (LWE.estimate defaults)",
            "rough_*": "red_cost_model=RC.ADPS16 (Core-SVP), GSA (LWE.estimate.rough)",
        },
        "attacks": "see scripts/common.py:ATTACKS",
        "limits_s": {"default": limit, **per_attack},
        "status_values": {"ok": "finite cost", "inf": "attack not applicable / infinite cost",
                          "error": "estimator raised", "timeout": "exceeded wall-clock limit",
                          "memout": f"exceeded {MEM_LIMIT_GB} GB RSS"},
    }
    (OUT / f"metadata_{tier}.json").write_text(json.dumps(meta, indent=1))


def main():
    import common

    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", choices=["cheap", "expensive"], required=True)
    ap.add_argument("--workers", type=int, default=max(os.cpu_count() - 1, 1))
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--subset", type=int, default=None, help="stratified subset size (expensive tier)")
    ap.add_argument("--attacks", nargs="*", default=None)
    ap.add_argument("--attack-limit", nargs="*", default=[], metavar="ATTACK=SECONDS",
                    help="per-attack override of --limit, e.g. arora-gb=120")
    args = ap.parse_args()

    attacks = args.attacks or (common.CHEAP if args.tier == "cheap" else common.EXPENSIVE)
    limit = args.limit or (120 if args.tier == "cheap" else 300)
    specs = [json.loads(line) for line in open(OUT / "params.jsonl")]
    if args.subset:
        specs = stratified_subset(specs, args.subset)
        (OUT / f"subset_{args.tier}.json").write_text(json.dumps([s["id"] for s in specs]))

    out_path = OUT / f"results_{args.tier}.jsonl"
    done = set()
    if out_path.exists():
        for line in open(out_path):
            r = json.loads(line)
            done.add((r["id"], r["attack"]))
    # cheap attacks first so partial runs are still useful; big-n last within each attack
    per_attack = {k: int(v) for k, v in (x.split("=") for x in args.attack_limit)}
    tasks = [(s, a, per_attack.get(a, limit)) for a in attacks for s in sorted(specs, key=lambda s: s["n"]) if (s["id"], a) not in done]
    write_metadata(args.tier, limit, per_attack)
    print(f"{len(tasks)} tasks ({len(done)} already done), {args.workers} workers, limit {limit}s", flush=True)

    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(args.workers, initializer=_worker_init, maxtasksperchild=50) as pool, open(out_path, "a") as f:
        for i, r in enumerate(pool.imap_unordered(_run, tasks, chunksize=1), 1):
            f.write(json.dumps(r) + "\n")
            f.flush()
            if i % 100 == 0 or r["status"] in ("timeout", "memout"):
                el = time.time() - t0
                print(f"[{i}/{len(tasks)} {el/60:6.1f} min] {r['id']:24s} {r['attack']:18s} "
                      f"{r['status']:7s} {r['seconds']:7.1f}s", flush=True)
    print(f"done in {(time.time()-t0)/60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
