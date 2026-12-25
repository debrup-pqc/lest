"""
Check `lest sis` against reference SIS estimates (tests/data/sis_ref.jsonl, from tests/gen_sis_ref.py),
with the rules of tools/check.py: the same status, the same exception type for errors, identical
integer parameters, log2 costs within --tol.

That reference file records only rop, beta, eta, zeta and d, so unlike the other datasets there is
nothing here to compare for mem, prob or delta; widening it means regenerating the file, which
needs SageMath (tests/gen_sis_ref.py).

Usage:  python3 tools/check_sis.py [--lest build/lest]
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from check import compare  # noqa: E402

# the cost fields tests/data/sis_ref.jsonl carries, as a cost object for compare()
REF_FIELDS = ("log2_rop", "beta", "eta", "zeta", "d")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    ap.add_argument("--ref", default=str(ROOT / "tests" / "data" / "sis_ref.jsonl"))
    ap.add_argument("--tol", type=float, default=1e-6)
    args = ap.parse_args()
    rows = [json.loads(l) for l in open(args.ref)]
    bad = ok = 0
    ref_s = c_s = 0.0
    for r in rows:
        line = json.dumps({k: r[k] for k in ("id", "n", "q", "m", "length_bound", "norm")}) + "\n"
        out = subprocess.run([args.lest, "sis", "--json", "--cost-model", r["model"]], input=line,
                             capture_output=True, text=True).stdout
        g = json.loads(out)
        gc = g.get("cost", {})
        # the reference row is flat; compare() wants the estimator's shape
        row = {"status": r["status"], "error": r.get("error", ""),
               "cost": {k: r[k] for k in REF_FIELDS if k in r}}
        problems, _, _ = compare(row, g, args.tol)
        same = not problems
        if same:
            ok += 1
            ref_s += r["seconds"]
            c_s += g["seconds"]
        else:
            bad += 1
            print(f"  {'; '.join(problems)}")
            print(f"MISMATCH {r['id']} {r['model']}: ref {r['status']} {r.get('log2_rop')} "
                  f"{ {k: r.get(k) for k in ('beta','eta','zeta','d')} } {r.get('error','')[:60]}; "
                  f"lest {g['status']} {gc.get('log2_rop')} { {k: gc.get(k) for k in ('beta','eta','zeta','d')} } {g.get('error','')[:60]}")
    print(f"SIS lattice attack: {ok} of {len(rows)} identical; reference {ref_s:.1f} s, lest {c_s:.3f} s on those")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
