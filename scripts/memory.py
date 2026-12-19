"""
Peak memory (maximum resident set size) of a whole estimate: the reference in a fresh Sage
process, and lest, measured with /usr/bin/time -l (macOS).

  LWE   LWE.estimate() on the benchmark sets (scripts/benchmark.py) the reference finishes in about
        a minute, and lest also on the large FHE sets.
  NTRU  NTRU.estimate() on NTRUHRSS701 and Falcon512 (circulant).
  SIS   SIS.estimate() on Dilithium2 (l_inf) and on a Euclidean instance with bound > q.

"sage baseline" is a Sage process that only imports the estimator: the reference's fixed cost.

Usage:  python3 scripts/memory.py [--out benchmarks/memory]
"""

import argparse
import json
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DS = ROOT / "validation" / "lwe"
LEST = str(ROOT / "build" / "lest")
REF = str(ROOT / "reference" / "lattice-estimator")

LWE_REF = ["anchor-Kyber512", "anchor-Kyber1024", "anchor-TFHE630", "anchor-HESv111024128ternary"]
LWE_LEST_ONLY = ["anchor-HElib120_4096", "anchor-HESv2_8192_128_ternary", "anchor-HESv2_16384_128_ternary",
                 "anchor-HESv2_32768_128_ternary"]
NTRU = {
    "NTRUHRSS701": {"id": "NTRUHRSS701", "n": 700, "q": 8192, "m": 700, "Xs": {"kind": "Uniform", "a": -1, "b": 1},
                    "Xe": {"kind": "Uniform", "a": -1, "b": 1}, "ntru_type": "matrix"},
    "Falcon512_SKR": {"id": "Falcon512_SKR", "n": 512, "q": 12289, "m": 512,
                      "Xs": {"kind": "DiscreteGaussian", "stddev": 4.0532},
                      "Xe": {"kind": "DiscreteGaussian", "stddev": 4.0532}, "ntru_type": "circulant"},
}
SIS = {
    "Dilithium2_MSIS_WkUnf": {"id": "Dilithium2_MSIS_WkUnf", "n": 1024, "q": "8380417", "m": 2304,
                              "length_bound": 350209.0, "norm": "oo"},
    "large_norm_example": {"id": "large_norm_example", "n": 150, "q": "257", "m": 300, "length_bound": 420.0,
                           "norm": "2"},
}

PRELUDE = f"""
import sys; sys.path.insert(0, {REF!r}); sys.path.insert(0, {str(ROOT / 'scripts')!r})
from sage.all import oo
from estimator import LWE, NTRU, SIS, ND
"""


def peak(cmd, stdin=None, limit=1800):
    t0 = time.time()
    p = subprocess.run(["/usr/bin/time", "-l"] + cmd, input=stdin, capture_output=True, text=True, timeout=limit)
    secs = time.time() - t0
    m = re.search(r"(\d+)\s+maximum resident set size", p.stderr)
    return {"rss_mb": int(m.group(1)) / 2 ** 20 if m else None, "wall_s": secs, "rc": p.returncode}


def sage_script(body):
    f = tempfile.NamedTemporaryFile("w", suffix=".py", delete=False)
    f.write(PRELUDE + body)
    f.close()
    return ["sage", "-python", f.name]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "benchmarks" / "memory"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    params = {json.loads(l)["id"]: json.loads(l) for l in open(DS / "params.jsonl")}
    rows = []

    def record(kind, name, impl, r):
        row = {"kind": kind, "set": name, "impl": impl, **r}
        rows.append(row)
        print(json.dumps(row), flush=True)

    record("baseline", "-", "sage baseline", peak(sage_script("pass\n")))
    for sid in LWE_REF + LWE_LEST_ONLY:
        line = json.dumps(params[sid]) + "\n"
        record("LWE", sid, "lest", peak([LEST, "estimate", "--json"], stdin=line))
        if sid in LWE_REF:
            body = ("import common\n"
                    f"p = common.params_from_spec({params[sid]!r})\n"
                    "LWE.estimate(p, quiet=True)\n")
            record("LWE", sid, "reference", peak(sage_script(body)))
    for name, spec in NTRU.items():
        record("NTRU", name, "lest", peak([LEST, "ntru", "--json"], stdin=json.dumps(spec) + "\n"))
        body = ("import common\n"
                f"s = {spec!r}\n"
                "p = NTRU.Parameters(n=s['n'], q=s['q'], Xs=common.dist_from_spec(s['Xs']),"
                " Xe=common.dist_from_spec(s['Xe']), m=s['m'], ntru_type=s['ntru_type'])\n"
                "NTRU.estimate(p, quiet=True)\n")
        record("NTRU", name, "reference", peak(sage_script(body)))
    for name, spec in SIS.items():
        record("SIS", name, "lest", peak([LEST, "sis", "--json"], stdin=json.dumps(spec) + "\n"))
        body = (f"s = {spec!r}\n"
                "P = SIS.Parameters(n=s['n'], q=int(s['q']), length_bound=s['length_bound'], m=s['m'],"
                " norm=oo if s['norm'] == 'oo' else 2)\n"
                "SIS.estimate(P, quiet=True)\n")
        record("SIS", name, "reference", peak(sage_script(body)))
    with open(out / "results.jsonl", "w") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main()
