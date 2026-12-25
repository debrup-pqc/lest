#!/usr/bin/env python3
"""
--check-invariants reports conditions the reference does not check, and changes nothing else.

tests/test_validate.c pins the logic of le_invariants() on costs built by hand. This checks the
two things only a whole run can show: that the default output is exactly what it was without the
flag, and which rows of the datasets the flag actually speaks up about.

The dense sublattice rows below are not lest's doing. lest reproduces the reference on them (see
check_ntru_sis.py); the reference averages block sizes over the cases where the attack succeeds,
and where it almost never succeeds that average collapses towards zero and the attack looks
cheap. On ntru30-0062 the reported security level is the cheapest attack lest found, and it is
one that fails with probability 0.9998.
"""
import argparse
import json
import os
import pathlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parent.parent

# id -> (flags, how much probability the dense sublattice walk never accounted for)
EXPECTED_DSD = {
    "ntru30-0062": 0.9998,
    "ntru31-0035": 0.6550,
    "ntru31-0054": 0.0113,
}
WARNING = "dense sublattice: the average block size leaves out the failure probability"

# plain dual() never calls Cost.sanity_check(), which would raise here. The reference reports
# the same beta and d as lest does (held-0076: n=520, q=885, binary secret, TUniform(6) noise).
BETA_GT_D = "block size exceeds the lattice dimension (beta > d)"
EXPECTED_BETA_GT_D = {("held-0076", "dual")}


def run(lest, argv, params, jobs=None):
    """One lest run per shard of the input, as check.py does: a whole dataset through one
    process takes long enough to look like a hang."""
    lines = [l + "\n" for l in params.splitlines() if l.strip()]
    jobs = jobs or max(1, os.cpu_count() or 1)
    shards = min(len(lines), 4 * jobs) or 1

    def one(j):
        text = "".join(lines[j::shards])
        out = subprocess.run([lest] + argv, input=text, capture_output=True, text=True, timeout=900)
        if out.returncode != 0:
            raise SystemExit(f"FAILED: {' '.join(argv)} exited {out.returncode}: {out.stderr[:400]}")
        return out.stdout

    with ThreadPoolExecutor(jobs) as pool:
        outs = list(pool.map(one, range(shards)))
    return [json.loads(l) for o in outs for l in o.splitlines() if l.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    args = ap.parse_args()

    problems = []
    ntru = "".join((ROOT / "validation" / d / "params.jsonl").read_text()
                   for d in ("ntru-dev", "ntru-heldout"))
    lwe = (ROOT / "validation" / "lwe-heldout-1" / "params.jsonl").read_text()

    # 1. the default output carries none of it
    for name, argv, params in (("ntru", ["ntru", "--json", "--attacks", "dsd"], ntru),
                               ("estimate", ["--attacks", "usvp,bdd,dual,bkw"], lwe)):
        for row in run(args.lest, argv, params):
            if "warnings" in row or "dsd_unaccounted" in row or "coords_over_n" in row:
                problems.append(f"{name} {row['id']}: reported invariants without the flag")
                break

    # 2. with the flag, exactly the known dense sublattice rows, with the probability they dropped
    got = {}
    for row in run(args.lest, ["ntru", "--json", "--check-invariants", "--attacks", "dsd"], ntru):
        if "warnings" in row:
            got[row["id"]] = (row["warnings"], row.get("dsd_unaccounted"))
    for rid in sorted(set(got) | set(EXPECTED_DSD)):
        if rid not in EXPECTED_DSD:
            problems.append(f"ntru {rid}: warns, but is not a row we know about: {got[rid][0]}")
            continue
        if rid not in got:
            problems.append(f"ntru {rid}: no longer warns about the dense sublattice walk")
            continue
        texts, unaccounted = got[rid]
        if texts != [WARNING]:
            problems.append(f"ntru {rid}: warned about {texts}, expected [{WARNING!r}]")
        if unaccounted is None or abs(unaccounted - EXPECTED_DSD[rid]) > 5e-4:
            problems.append(f"ntru {rid}: dropped {unaccounted}, expected ~{EXPECTED_DSD[rid]}")

    # 3. on the LWE attacks the only thing to report is coded-BKW's split, which the
    #    reference's ntest search overshoots by a coordinate or two by construction: anything
    #    else, or an overshoot big enough to matter, is new and worth looking at
    counts, worst, beta_gt_d = {}, 0, set()
    for row in run(args.lest, ["--check-invariants",
                               "--attacks", "usvp,bdd,dual,dual_hybrid,bkw,arora-gb"], lwe):
        for w in row.get("warnings", []):
            counts[(row["attack"], w)] = counts.get((row["attack"], w), 0) + 1
            if w == BETA_GT_D:
                beta_gt_d.add((row["id"], row["attack"]))
        worst = max(worst, row.get("coords_over_n", 0))
    for (attack, w), k in sorted(counts.items()):
        if w == BETA_GT_D:
            continue                      # checked by row below
        if attack != "bkw" or "coded-BKW splits" not in w:
            problems.append(f"estimate {attack}: {k} row(s) report {w!r}")
    for rid, attack in sorted(beta_gt_d - EXPECTED_BETA_GT_D):
        problems.append(f"estimate {rid} {attack}: a block size over d we did not know about")
    for rid, attack in sorted(EXPECTED_BETA_GT_D - beta_gt_d):
        problems.append(f"estimate {rid} {attack}: no longer reports a block size over d")
    if worst > 20:
        problems.append(f"coded-BKW overshoots its split by {worst} coordinates, not a rounding"
                        " artefact of the ntest search")
    bkw_rows = sum(k for (a, _), k in counts.items() if a == "bkw")

    if problems:
        for p in problems[:20]:
            print("  " + p)
        print(f"FAILED: {len(problems)} problem(s)")
        return 1
    print(f"invariants: default output unchanged; {len(EXPECTED_DSD)} known dense sublattice rows"
          f" reported; {len(EXPECTED_BETA_GT_D)} dual row with a block size over d;"
          f" coded-BKW's split runs past n on {bkw_rows} rows, worst by {worst}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
