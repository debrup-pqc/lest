"""
Check `lest estimate` against what the reference's LWE.estimate() / LWE.estimate.rough() would
report, built from the per-attack reference rows: which attacks are listed and which is the
cheapest. Only sets where every attack involved has a reference value are used.

Usage:  python3 tools/check_estimate.py [--dataset DIR] [--lest build/lest] [--rough]
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from check import has_reference  # noqa: E402

FULL = ["arora-gb", "bkw", "usvp", "bdd", "bdd_hybrid", "bdd_mitm_hybrid", "dual", "dual_hybrid"]
# rough mode name -> per-attack dataset name
ROUGH = {"usvp": "rough_usvp", "dual_hybrid": "rough_dual_hybrid"}


def log2_rop(row):
    v = row.get("cost", {}).get("log2_rop")
    return float("inf") if v in (None, "oo") else v


def expected(rows, rough):
    """(names listed, cheapest name) the reference's estimate would report."""
    names = list(ROUGH) if rough else FULL
    rops = {}
    for name in names:
        r = rows[ROUGH[name] if rough else name]
        if r["status"] == "ok":
            rops[name] = log2_rop(r)
    shown = []
    for name in names:
        if name not in rops:
            continue
        if not rough and name == "bdd_hybrid" and rops.get("bdd", float("inf")) <= rops[name]:
            continue
        if not rough and name == "bdd_mitm_hybrid" and rops.get("bdd_hybrid", float("inf")) <= rops[name]:
            continue
        shown.append(name)
    best = min(rops, key=rops.get) if rops else None
    return shown, best, rops.get(best)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(ROOT / "validation" / "lwe"))
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    ap.add_argument("--rough", action="store_true")
    ap.add_argument("--tol", type=float, default=0.05, help="bits; covers the known dual-hybrid constant")
    args = ap.parse_args()
    ds = Path(args.dataset)

    ref = {}
    for name in ("results_cheap.jsonl", "results_expensive.jsonl"):
        if (ds / name).exists():
            for line in open(ds / name):
                r = json.loads(line)
                ref.setdefault(r["id"], {})[r["attack"]] = r
    needed = list(ROUGH.values()) if args.rough else FULL
    params = [json.loads(line) for line in open(ds / "params.jsonl")]
    if args.rough:
        # rough() adds arora-gb only for bounded noise and m > n^2; we have no reference for that
        # (bounded = anything but a discrete Gaussian; m = "oo" exceeds n^2)
        params = [p for p in params
                  if not ((p["m"] == "oo" or p["m"] > p["n"] ** 2) and p["Xe"]["kind"] != "DiscreteGaussian")]
    usable = [p for p in params
              if all(a in ref.get(p["id"], {}) and has_reference(ref[p["id"]][a]) for a in needed)]

    cmd = [args.lest, "estimate", "--json", "--jobs", "4"] + (["--rough"] if args.rough else [])
    out = subprocess.run(cmd, input="".join(json.dumps(p) + "\n" for p in usable),
                         capture_output=True, text=True)
    got = {r["id"]: r for r in map(json.loads, out.stdout.splitlines())}

    bad = 0
    for p in usable:
        shown, best, best_rop = expected(ref[p["id"]], args.rough)
        g = got.get(p["id"])
        g_shown = [a for a, e in g["attacks"].items() if e["shown"]] if g else None
        g_best = g.get("min", {}).get("attack") if g else None
        g_rop = g.get("min", {}).get("log2_rop") if g else None
        # the cheapest attack must match, unless two attacks tie (within --tol bits)
        same_best = g_best == best or (
            best is not None and g_best is not None
            and abs(log2_rop(ref[p["id"]][ROUGH.get(g_best, g_best) if args.rough else g_best]) - best_rop) <= args.tol)
        ok = g is not None and g_shown == shown and same_best and (
            best is None or abs(g_rop - best_rop) <= args.tol)
        if not ok:
            bad += 1
            if bad <= 10:
                print(f"MISMATCH {p['id']}: want {shown} min={best} {best_rop}; got {g_shown} min={g_best} {g_rop}")
    print(f"{'rough' if args.rough else 'full'} estimate: {len(usable) - bad} of {len(usable)} sets agree "
          f"(listed attacks and the cheapest one)")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
