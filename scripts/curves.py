"""
Security curves with lest: for each dimension n, secret distribution and security level, the
largest k such that LWE with q = 2^k still meets the level under the full LWE.estimate().

Setup (as in the HE Standard): error DiscreteGaussian(3.19), m = oo, secret ternary or
DiscreteGaussian(3.19), classical levels 128 / 192 / 256 bits, n = 2^10 .. 2^17.

Search: security is decreasing in k, so a binary search over integer k. During the search
Arora-GB and the MITM primal hybrid are skipped: neither is close to the minimum at these sizes,
and both get slow for large n and q (Arora-GB's exact Hilbert series; the MITM hybrid's
O(d) probability products for d ~ 10^5). The two points that decide each answer, k and k + 1,
are then re-run with every attack, and the answer is only accepted if the full estimate agrees.

Usage:  python3 scripts/curves.py [--lest build/lest] [--corrected] [--out studies/he-standard-curves]
Writes: <out>/results.jsonl (every estimate), <out>/table.json
"""

import argparse
import json
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "studies" / "he-standard-curves"

NS = [2 ** i for i in range(10, 18)]
SECRETS = {"ternary": {"kind": "Ternary"}, "gaussian": {"kind": "DiscreteGaussian", "stddev": 3.19}}
LEVELS = [128, 192, 256]
# HE Standard v2 (ePrint 2024/463, Table 5.2) as recorded in the reference's schemes.py
HE_STD_V2_128_TERNARY = {8192: 214, 16384: 430, 32768: 868, 65536: 1747, 131072: 3523}


CORRECTED = False


def run(lest, n, k, secret, deny, log):
    spec = {"id": f"n{n}-k{k}-{secret}", "n": n, "q": str(2 ** k), "m": "oo",
            "Xs": SECRETS[secret], "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}}
    cmd = [lest, "estimate", "--json"] + (["--deny", deny] if deny else []) + (["--corrected"] if CORRECTED else [])
    t0 = time.perf_counter()
    out = subprocess.run(cmd, input=json.dumps(spec) + "\n", capture_output=True, text=True)
    wall = time.perf_counter() - t0
    r = json.loads(out.stdout)
    r.update({"n": n, "k": k, "secret": secret, "deny": deny, "wall_s": wall})
    log.write(json.dumps(r) + "\n")
    log.flush()
    return r


def security(r):
    m = r.get("min")
    return m["log2_rop"] if m else float("inf")


def largest_k(lest, n, secret, level, log):
    """Largest k with security(q = 2^k) >= level, by bisection on [lo, hi)."""
    guess = max(8, round(n * 27 / 1024 * 128 / level))
    lo, hi = max(2, guess // 3), guess * 3          # security(lo) >= level > security(hi)
    while security(run(lest, n, lo, secret, "arora-gb,bdd_mitm_hybrid", log)) < level:
        lo //= 2
    while security(run(lest, n, hi, secret, "arora-gb,bdd_mitm_hybrid", log)) >= level:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if security(run(lest, n, mid, secret, "arora-gb,bdd_mitm_hybrid", log)) >= level:
            lo = mid
        else:
            hi = mid
    full_k = run(lest, n, lo, secret, None, log)
    full_k1 = run(lest, n, lo + 1, secret, None, log)
    confirmed = security(full_k) >= level > security(full_k1)
    return lo, confirmed, full_k, full_k1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    ap.add_argument("--corrected", action="store_true")
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    global CORRECTED
    CORRECTED = args.corrected
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    table = []
    t0 = time.perf_counter()
    with open(out / "results.jsonl", "a") as log:
        for secret in SECRETS:
            for level in LEVELS:
                for n in NS:
                    k, ok, a, b = largest_k(args.lest, n, secret, level, log)
                    row = {"secret": secret, "level": level, "n": n, "max_log2_q": k, "confirmed_with_all_attacks": ok,
                           "security_at_k": security(a), "attack_at_k": (a.get("min") or {}).get("attack"),
                           "security_at_k_plus_1": security(b)}
                    if secret == "ternary" and level == 128 and n in HE_STD_V2_128_TERNARY:
                        row["he_standard_v2"] = HE_STD_V2_128_TERNARY[n]
                    table.append(row)
                    print(json.dumps(row), flush=True)
    elapsed = time.perf_counter() - t0
    (out / "table.json").write_text(json.dumps({"elapsed_s": elapsed, "lest": args.lest, "corrected": CORRECTED,
                                                "rows": table}, indent=1))
    print(f"done in {elapsed:.0f} s", flush=True)


if __name__ == "__main__":
    main()
