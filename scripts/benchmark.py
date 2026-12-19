"""
Benchmark: the C estimator against the reference, one run at a time on an otherwise idle machine.

Two baselines for the reference:
  orig  the pinned reference as is;
  lazy  the same with the debug-log formatting in util.local_minimum_base.update and
        util.early_abort_range.update guarded (profiling found it costs up to 2.9x). The output
        must be identical; we check it. Speedups should be quoted against this baseline.

Each reference run is a fresh process (no warm caches); its time is measured inside the process
around the attack call, so Sage's start-up is excluded. Attacks under 20 s are repeated 3 times
(best is reported, with all runs kept); slower ones run once. `lest` is run 20 times per
(set, attack), also timed internally.

Usage:  sage -python scripts/benchmark.py [--limit 600]
Writes: benchmarks/time/results.jsonl (resumable), benchmarks/time/meta.json
"""

import argparse
import json
import platform
import statistics
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "benchmarks" / "time"
DS = ROOT / "validation" / "lwe"

SETS = ["anchor-Kyber512", "anchor-Kyber1024", "anchor-TFHE630", "anchor-HESv111024128ternary",
        "anchor-HElib120_4096", "anchor-HESv2_8192_128_ternary", "anchor-HESv2_16384_128_ternary"]
ATTACKS = ["usvp", "bdd", "dual", "rough_usvp", "dual_hybrid", "rough_dual_hybrid",
           "bdd_hybrid", "bdd_mitm_hybrid", "bkw", "arora-gb"]
# attacks whose search loops call the patched update() methods often enough to matter
LAZY = {"bdd_hybrid", "bdd_mitm_hybrid", "dual_hybrid", "rough_dual_hybrid", "bkw"}


def spec_of(set_id):
    return next(s for s in map(json.loads, open(DS / "params.jsonl")) if s["id"] == set_id)


def one(set_id, attack, mode, limit):
    """Child process: run one attack once and print the result."""
    import common

    if mode == "lazy":
        import exp_lazy_logging as lazy
        from estimator import util
        util.local_minimum_base.update = lazy.lazy_min_update
        util.early_abort_range.update = lazy.lazy_lin_update
    params = common.params_from_spec(spec_of(set_id)).normalize()
    res = common.run_attack(attack, params, limit)
    print("RESULT " + json.dumps(res))


def reference(set_id, attack, mode, limit):
    # The in-process alarm cannot interrupt some FLINT and long Sage calls, so the parent also
    # enforces a hard limit. `sage` is a shell wrapper around python, so the child gets its own
    # process group and the whole group is killed; such a run is recorded as a timeout.
    import os
    import signal
    child = subprocess.Popen(["sage", "-python", __file__, "--child", set_id, attack, mode, str(limit)],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                             cwd=ROOT / "scripts", start_new_session=True)
    try:
        stdout, stderr = child.communicate(timeout=limit + 120)
    except subprocess.TimeoutExpired:
        os.killpg(child.pid, signal.SIGKILL)
        child.communicate()
        return {"status": "timeout", "seconds": float(limit + 120), "limit": limit, "hard_kill": True}
    proc = subprocess.CompletedProcess(child.args, child.returncode, stdout, stderr)
    line = next((x for x in proc.stdout.splitlines() if x.startswith("RESULT ")), None)
    if line is None:
        return {"status": "crash", "seconds": None, "stderr": proc.stderr[-500:]}
    return json.loads(line[7:])


def c_runs(set_id, attack, reps=20):
    line = json.dumps(spec_of(set_id)) + "\n"
    runs = []
    for _ in range(reps):
        out = subprocess.run([str(ROOT / "build" / "lest"), "--attacks", attack], input=line,
                             capture_output=True, text=True).stdout
        runs.append(json.loads(out))
    return runs


def same_cost(a, b):
    """Reference cost dict vs lest cost dict: integers equal and log2 values within 1e-6."""
    if a.get("status") != b.get("status"):
        return False
    ca, cb = a.get("cost", {}), b.get("cost", {})
    for k, v in ca.items():
        if k.startswith("log2_") and isinstance(v, float) and v != float("inf"):
            if not isinstance(cb.get(k), (int, float)) or abs(v - cb[k]) > 1e-6:
                return False
        elif k in ("beta", "d", "eta", "zeta", "t", "p", "beta_", "b", "t1", "t2", "dreg") and v != "oo":
            if cb.get(k) != v:
                return False
    return True


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        return one(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]))

    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=600)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    from sage.all import version
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    ref_commit = subprocess.run(["git", "-C", str(ROOT / "reference" / "lattice-estimator"), "rev-parse", "HEAD"],
                                capture_output=True, text=True).stdout.strip()
    meta = {"started_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "machine": platform.platform(), "cpu": subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"],
                                                                   capture_output=True, text=True).stdout.strip(),
            "sage": version(), "lest_commit": commit, "reference_commit": ref_commit,
            "limit_s": args.limit, "protocol": __doc__}
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1))

    path = OUT / "results.jsonl"
    done = set()
    if path.exists():
        done = {(r["set"], r["attack"]) for r in map(json.loads, open(path))}
    for set_id in SETS:
        for attack in ATTACKS:
            if (set_id, attack) in done:
                continue
            row = {"set": set_id, "attack": attack}
            for mode in (["orig", "lazy"] if attack in LAZY else ["orig"]):
                runs = [reference(set_id, attack, mode, args.limit)]
                if runs[0].get("status") in ("ok", "inf") and runs[0]["seconds"] < 20:
                    runs += [reference(set_id, attack, mode, args.limit) for _ in range(2)]
                row[mode] = runs
            c = c_runs(set_id, attack)
            secs = [r["seconds"] for r in c]
            row["c"] = {"status": c[0]["status"], "min_s": min(secs), "median_s": statistics.median(secs),
                        "runs": len(secs), "cost": c[0].get("cost")}
            row["identical_c"] = same_cost(row["orig"][0], c[0])
            if "lazy" in row:
                row["identical_lazy"] = row["lazy"][0].get("cost") == row["orig"][0].get("cost")
            with open(path, "a") as f:
                f.write(json.dumps(row) + "\n")
            o = row["orig"][0]
            print(f"{set_id:32s} {attack:18s} ref {o.get('status')}/{o.get('seconds') or 0:8.2f}s  "
                  f"C {row['c']['median_s']:.4f}s  identical={row['identical_c']}", flush=True)
    meta["finished_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
