"""
Compare `lest ntru` and `lest sis --attack large_norm` with the NTRU and SIS large_norm reference
datasets (scripts/gen_ntru_sis.py), with the rules of tools/check.py: the same status (and, for errors, the
same exception type), identical integer parameters, log2 costs within --tol. The dense
sublattice attack reports a real block size, compared to 1e-9 relative.

Usage:
  python3 tools/check_ntru_sis.py ntru [--dataset validation/ntru-dev]
  python3 tools/check_ntru_sis.py sis  [--dataset validation/sis-large-norm]
"""

import argparse
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from check import compare, has_reference  # noqa: E402


def run_lest(lest, kind, dataset):
    params = [json.loads(line) for line in open(Path(dataset) / "params.jsonl")]
    got = {}
    if kind == "ntru":
        text = "".join(json.dumps(p) + "\n" for p in params)
        out = subprocess.run([lest, "ntru", "--attacks", "usvp,dsd,bdd,bdd_hybrid,bdd_mitm_hybrid"],
                             input=text, capture_output=True, text=True, check=True).stdout
        for line in out.splitlines():
            r = json.loads(line)
            got[(r["id"], r["attack"])] = r
    else:
        for model in ("MATZOV", "ADPS16"):
            text = "".join(json.dumps({**p, "q": str(p["q"])}) + "\n" for p in params)
            out = subprocess.run([lest, "sis", "--json", "--attack", "large_norm", "--cost-model", model],
                                 input=text, capture_output=True, text=True, check=True).stdout
            for line in out.splitlines():
                r = json.loads(line)
                got[(r["id"], model)] = r
    return got


def compare_row(ref, got, tol):
    if ref["status"] == "error" and got["status"] == "error":
        a, b = ref["error"].split(":")[0], got["error"].split(":")[0]
        return ([] if a == b else [f"error {a} != {b}"]), 0.0, a != b
    rc, gc = ref.get("cost", {}), got.get("cost", {})
    extra = []
    rb, gb = rc.get("beta"), gc.get("beta")
    if isinstance(rb, float) or isinstance(gb, float):
        # real (average) block size: compare as a number
        if rb is None or gb is None or abs(rb - gb) > 1e-9 * max(1.0, abs(rb)):
            extra.append(f"beta {rb} != {gb}")
        ref = {**ref, "cost": {k: v for k, v in rc.items() if k != "beta"}}
        got = {**got, "cost": {k: v for k, v in gc.items() if k != "beta"}}
    problems, worst, hard = compare(ref, got, tol)
    if problems is None:
        return None, 0.0, False
    return problems + extra, worst, hard or bool(extra)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["ntru", "sis"])
    ap.add_argument("--dataset")
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--close", type=float, default=0.05)
    ap.add_argument("--show", type=int, default=10)
    args = ap.parse_args()
    dataset = args.dataset or str(ROOT / "validation" / ("ntru-dev" if args.kind == "ntru" else "sis-large-norm"))
    key = "attack" if args.kind == "ntru" else "model"

    ref = {}
    for line in open(Path(dataset) / "results.jsonl"):
        r = json.loads(line)
        ref[(r["id"], r[key])] = r
    got = run_lest(args.lest, args.kind, dataset)

    stats = defaultdict(lambda: defaultdict(int))
    times = defaultdict(lambda: [0.0, 0.0])
    shown = 0
    for (pid, what), r in sorted(ref.items()):
        g = got.get((pid, what))
        if g is None:
            stats[what]["missing"] += 1
            continue
        problems, worst, hard = compare_row(r, g, args.tol)
        if problems is None:
            stats[what]["no ref"] += 1
            continue
        stats[what]["rows"] += 1
        times[what][0] += r["seconds"]
        times[what][1] += g["seconds"]
        if not problems:
            stats[what]["match"] += 1
        elif not hard and worst < args.close:
            stats[what]["close"] += 1
        else:
            stats[what]["bad"] += 1
            if shown < args.show:
                shown += 1
                print(f"MISMATCH {what} {pid}: " + "; ".join(problems[:4]))
    print(f"{key:18s} {'rows':>5s} {'match':>6s} {'close':>6s} {'bad':>5s} {'no ref':>7s} {'ref s':>9s} {'lest s':>8s}")
    total_bad = 0
    for what, s in stats.items():
        total_bad += s["bad"] + s["missing"]
        print(f"{what:18s} {s['rows']:5d} {s['match']:6d} {s['close']:6d} {s['bad']:5d} {s['no ref']:7d} "
              f"{times[what][0]:9.1f} {times[what][1]:8.3f}")
    return 1 if total_bad else 0


if __name__ == "__main__":
    sys.exit(main())
