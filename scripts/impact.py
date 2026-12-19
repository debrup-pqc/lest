"""
How much do the reference's numerical defects move its estimates?

Runs `lest estimate` in faithful mode (reproduces the reference) and in corrected mode (same
models and searches, defects replaced by accurate computation) on the given datasets and compares
per attack and for the minimum. Arora-GB is left out (it is never the cheapest attack here and
dominates the running time).

Usage:  python3 scripts/impact.py [--lest build/lest] [--jobs 8] DATASET_DIR...
Writes: studies/corrected-vs-faithful/<dataset>.jsonl (both results per set) and summary.json
"""

import argparse
import json
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "studies" / "corrected-vs-faithful"
LEVELS = (80, 112, 128, 192, 256)


def run(lest, lines, corrected, jobs):
    chunks = [lines[i::jobs] for i in range(jobs)]

    def one(chunk):
        cmd = [lest, "estimate", "--json", "--deny", "arora-gb"] + (["--corrected"] if corrected else [])
        out = subprocess.run(cmd, input="".join(chunk), capture_output=True, text=True)
        return [json.loads(x) for x in out.stdout.splitlines()]

    with ThreadPoolExecutor(jobs) as pool:
        return {r["id"]: r for part in pool.map(one, chunks) for r in part}


def rop(entry):
    if entry is None or entry["status"] != "ok":
        return float("inf")
    return entry["cost"]["log2_rop"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("datasets", nargs="+")
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    summary = {}
    for ds in args.datasets:
        name = Path(ds).name
        lines = [l for l in open(Path(ds) / "params.jsonl") if l.strip()]
        f = run(args.lest, lines, False, args.jobs)
        c = run(args.lest, lines, True, args.jobs)
        per_attack = defaultdict(Counter)
        deltas = defaultdict(list)
        status_changes = defaultdict(list)
        min_deltas, crossings, min_attack_changes = [], [], []
        with open(out_dir / f"{name}.jsonl", "w") as out:
            for pid in f:
                fr, cr = f[pid], c.get(pid)
                out.write(json.dumps({"id": pid, "faithful": fr, "corrected": cr}) + "\n")
                if cr is None:
                    continue
                for a, fe in fr["attacks"].items():
                    ce = cr["attacks"].get(a)
                    if fe["status"] != (ce or {}).get("status"):
                        per_attack[a]["status changed"] += 1
                        status_changes[a].append((pid, fe["status"], ce["status"] if ce else None))
                        continue
                    if fe["status"] != "ok":
                        per_attack[a]["same (not ok)"] += 1
                        continue
                    d = rop(ce) - rop(fe)
                    per_attack[a]["unchanged" if abs(d) <= 1e-6 else "changed"] += 1
                    if abs(d) > 1e-6:
                        deltas[a].append(d)
                fm = fr.get("min", {}).get("log2_rop", float("inf"))
                cm = cr.get("min", {}).get("log2_rop", float("inf"))
                if fm != cm:
                    min_deltas.append((cm - fm, pid))
                if (fr.get("min") or {}).get("attack") != (cr.get("min") or {}).get("attack"):
                    min_attack_changes.append(pid)
                for lv in LEVELS:
                    if (fm >= lv) != (cm >= lv):
                        crossings.append({"id": pid, "level": lv, "faithful": fm, "corrected": cm})

        def stats(xs):
            if not xs:
                return None
            xs = sorted(xs)
            return {"count": len(xs), "min": xs[0], "median": xs[len(xs) // 2], "max": xs[-1]}

        summary[name] = {
            "sets": len(f),
            "per_attack": {a: dict(v) for a, v in per_attack.items()},
            "delta_bits_when_changed": {a: stats(v) for a, v in deltas.items()},
            "status_changes": {a: v[:20] for a, v in status_changes.items()},
            "min_security_changed": stats([d for d, _ in min_deltas]),
            "largest_min_changes": sorted(min_deltas, key=lambda x: -abs(x[0] if x[0] == x[0] else 0))[:10],
            "cheapest_attack_changed": len(min_attack_changes),
            "level_crossings": crossings,
        }
        print(json.dumps({name: summary[name]}, indent=1, default=str)[:6000], flush=True)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
