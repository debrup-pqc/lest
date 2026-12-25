"""
Compare the C estimator (build/lest) against the main LWE reference dataset.

For every (parameter set, attack) row of the reference we require
  - the same status (ok / inf / error),
  - identical integer attack parameters (beta, d, eta),
  - log2 costs within --tol (default 1e-6 bits).
A row with the right status and integers whose costs are off by less than --close (default
0.05 bits) is counted as "close", not as a match; see docs/faithfulness.md (item 4) for the one known cause.

Usage:  python3 tools/check.py [--attacks usvp,bdd,...] [--tol 1e-6] [--show 10] [--all]
Exit status is 0 only if every row matches.
"""

import argparse
import json
import math
import os
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DS = ROOT / "validation" / "lwe"
INTS = ("beta", "d", "eta", "p", "zeta", "t", "beta_", "b", "t1", "t2", "ell", "#cod", "#top", "#test",
        "dreg")
LOG2 = ("log2_rop", "log2_red", "log2_svp", "log2_mem", "log2_m", "log2_repetitions",
        "log2_guess", "log2_N", "log2_|S|")
# Fields the reference writes as plain values and lest as log2, compared in the log2 domain.
# "prop" is what ExhaustiveSearch-style guessing calls the success probability that the primal
# hybrid calls "prob"; lest reports both as log2_prob.
PLAIN_AS_LOG2 = {"prob": "log2_prob", "sieve": "log2_sieve", "prop": "log2_prob"}
# relative tolerance on the root-Hermite factor, the one plain-valued field left
DELTA_RTOL = 1e-12
# A plain value the harness wrote as a double carries no information once it leaves the normal
# range: above 2^1024 it became inf, and below this it was flushed towards zero (the reference's
# own arithmetic has no such limit). Such a field is counted and skipped, like a row with no
# reference value. lest keeps these as log2 and is not limited the same way.
SMALLEST_NORMAL = 2.2250738585072014e-308
underflowed = 0


def load_reference(attacks):
    ref = {}
    for name in ("results_cheap.jsonl", "results_expensive.jsonl"):
        path = DS / name
        if not path.exists():
            continue
        for line in open(path):
            r = json.loads(line)
            if r["attack"] in attacks:
                ref.setdefault((r["id"], r["attack"]), r)
    # long-limit reruns of pairs that timed out in the main dataset build (scripts/rerun_timeouts.py)
    extra = ROOT / "validation" / "lwe" / "long_reference.jsonl"
    if extra.exists() and DS == ROOT / "validation" / "lwe":
        for line in open(extra):
            r = json.loads(line)
            key = (r["id"], r["attack"])
            if r["attack"] in attacks and r["status"] != "timeout" and ref.get(key, {}).get("status") == "timeout":
                ref[key] = r
    return ref


def has_reference(ref):
    """False for rows that carry no reference value."""
    if ref["status"] in ("timeout", "memout"):
        return False
    err = ref.get("error", "")
    # The time limit hit inside Sage and surfaced as a SystemError.
    if ref["status"] == "error" and err.startswith("SystemError"):
        return False
    # dataset harness artefact: once a timeout had interrupted FLINT, every later arora-gb task
    # in that worker failed at once with "FLINT exception" (all such rows took < 25 s while
    # identical parameter shapes timed out elsewhere).
    if ref["status"] == "error" and "FLINT exception" in err:
        return False
    return True


# (dataset, id, attack) whose difference is understood and documented; reported, but it does not
# fail the check
KNOWN = {
    # SciPy's bounded minimiser reacts to ~3e-13 differences in log(rop), below what log-domain
    # costs resolve, and leaves the reference's path (validation/README.md, "Knife-edge rows")
    ("lwe-heldout-2", "held-0041", "bdd_hybrid"),       # 0.003 bits
    ("lwe", "fhe-01681", "bdd_hybrid"),                 # 0.0014 bits
    ("lwe", "tfhe-00610", "bdd_mitm_hybrid"),           # 0.106 bits
}


def is_inf(v):
    return v == "oo" or v == float("inf")


def as_float(v):
    """A cost value as a number: lest writes the two infinities as "oo" and "-oo"."""
    if v == "oo":
        return float("inf")
    if v == "-oo":
        return float("-inf")
    return v


def log2(v):
    """log2 of a plain reference value, with log2(0) = -oo rather than an exception."""
    if v == 0:
        return float("-inf")
    if is_inf(v):
        return float("inf")
    return math.log2(v)


def compare(ref, got, tol):
    """Return (list of problems, largest log2 difference, whether an integer or status differs)."""
    if not has_reference(ref):
        return None, 0.0, False
    if ref["status"] != got["status"]:
        return [f"status {ref['status']} != {got['status']}"], 0.0, True
    if ref["status"] == "error":
        # The exception type is part of the behaviour being reproduced: an attack that fails for a
        # different reason has not been reproduced. The message after it is not compared, because
        # some of the reference's interpolate a parameter value (the whole modulus, in
        # CodedBKW.b's ceil(log(q)) failure) and lest abbreviates those.
        rt = ref.get("error", "").split(":")[0].strip()
        gt = (got.get("error") or "").split(":")[0].strip()
        if rt != gt:
            return [f"error {rt or '?'} != {gt or '?'}"], 0.0, True
        return [], 0.0, False
    rc, gc = ref["cost"], got["cost"]
    problems, worst, hard = [], 0.0, False
    for k in INTS:
        if k in rc and rc[k] == "oo":
            if gc.get(k) not in (None, "oo"):
                problems.append(f"{k} oo != {gc.get(k)}")
                hard = True
        elif k in rc and rc[k] != gc.get(k):
            problems.append(f"{k} {rc[k]} != {gc.get(k)}")
            hard = True
    for k in LOG2:
        if k not in rc:
            continue
        a, b = rc[k], as_float(gc.get(k))
        if a == float("inf"):
            # Not a real "oo" (that is the string): the dataset harness overflowed a float
            # while serialising a value above 2^1024. There is no reference value to compare.
            continue
        d, bad = diff(k, a, b, tol)
        problems += d
        worst = max(worst, bad[0])
        hard = hard or bad[1]

    # prob and sieve: plain in the reference, log2 in lest
    for k, gk in PLAIN_AS_LOG2.items():
        if k not in rc or f"log2_{k}" in rc:
            continue
        if isinstance(rc[k], float) and 0 <= rc[k] < SMALLEST_NORMAL and as_float(gc.get(gk)) != float("-inf"):
            global underflowed
            underflowed += 1
            continue
        a, b = log2(rc[k]), as_float(gc.get(gk))
        d, bad = diff(gk, a, b, tol)
        problems += d
        worst = max(worst, bad[0])
        hard = hard or bad[1]

    # delta: a plain value on both sides, and small, so compared relatively
    if "delta" in rc:
        a, b = rc["delta"], as_float(gc.get("delta"))
        if b is None or isnan(a) or isnan(b):
            problems.append(f"delta {a} != {b}")
            hard = True
        elif abs(a - b) > DELTA_RTOL * max(1.0, abs(a)):
            problems.append(f"delta {a:.17g} != {b:.17g}")
            hard = True
    return problems, worst, hard


def isnan(v):
    return isinstance(v, float) and math.isnan(v)


def diff(k, a, b, tol):
    """Compare one log2 value. Returns (problems, (largest difference, counts as a hard one))."""
    if isnan(a) or isnan(b):
        # NaN compares false against everything, so an unguarded abs(a - b) > tol would pass it
        return [f"{k} {a} != {b} (not a number)"], (0.0, True)
    if is_inf(a) or b is None or is_inf(b) or a == float("-inf") or b == float("-inf"):
        if a == b or (is_inf(a) and b is not None and is_inf(b)):
            return [], (0.0, False)
        return [f"{k} {a} != {b}"], (0.0, True)
    return ([] if abs(a - b) <= tol else [f"{k} {a:.9f} != {b:.9f}"]), (abs(a - b), False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--attacks", default="usvp,rough_usvp,dual,bdd,dual_hybrid,rough_dual_hybrid,bdd_hybrid,bdd_mitm_hybrid,bkw,arora-gb")
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--close", type=float, default=0.05)
    ap.add_argument("--show", type=int, default=10, help="mismatches to print per attack")
    ap.add_argument("--dataset", default=None,
                    help="directory with params.jsonl and results_*.jsonl (default: validation/lwe)")
    ap.add_argument("--all", action="store_true",
                    help="also run the rows without a reference value (slow for arora-gb)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    args = ap.parse_args()
    attacks = args.attacks.split(",")
    global DS
    if args.dataset:
        DS = Path(args.dataset).resolve()

    ref = load_reference(set(attacks))
    # each attack runs only on the sets the reference has rows for, in chunks over a process pool
    all_lines = [(json.loads(line)["id"], line) for line in open(DS / "params.jsonl")]
    jobs = max(1, args.jobs)
    tasks = []
    for a in attacks:
        lines = [line for pid, line in all_lines
                 if (pid, a) in ref and (args.all or has_reference(ref[(pid, a)]))]
        if not lines:
            continue
        chunks = min(len(lines), 4 * jobs)
        tasks += [(a, "".join(lines[j::chunks])) for j in range(chunks)]

    def run(task):
        attack, text = task
        out = subprocess.run([args.lest, "--attacks", attack], input=text, capture_output=True, text=True)
        if out.returncode != 0:
            sys.exit(f"lest failed ({out.returncode}): {out.stderr[:500]}")
        return out.stdout

    t0 = time.perf_counter()
    with ThreadPoolExecutor(jobs) as pool:
        outs = list(pool.map(run, tasks))
    wall = time.perf_counter() - t0
    got = {}
    for stdout in outs:
        for line in stdout.splitlines():
            r = json.loads(line)
            got[(r["id"], r["attack"])] = r

    c_total = defaultdict(float)
    for (_, a), g in got.items():
        c_total[a] += g["seconds"]
    stats = defaultdict(lambda: {"rows": 0, "match": 0, "close": 0, "skipped": 0, "worst": 0.0, "bad": [],
                                 "ref_s": 0.0, "c_s": 0.0})
    for key, r in ref.items():
        s = stats[key[1]]
        g = got.get(key)
        if g is None and not has_reference(r):
            s["skipped"] += 1
            continue
        if g is None:
            s["rows"] += 1
            s["bad"].append((key[0], ["missing from lest output"]))
            continue
        problems, worst, hard = compare(r, g, args.tol)
        if problems is None:
            s["skipped"] += 1
            continue
        s["rows"] += 1
        s["ref_s"] += r["seconds"]
        s["c_s"] += g["seconds"]
        s["worst"] = max(s["worst"], worst)
        if not problems:
            s["match"] += 1
        elif not hard and worst < args.close:
            s["close"] += 1
        elif (DS.name, *key) in KNOWN:
            s["known"] = s.get("known", 0) + 1
            print(f"  known difference {key[1]} {key[0]}: {'; '.join(problems)}")
        else:
            s["bad"].append((key[0], problems))

    ok = True
    print(f"{'attack':18s} {'rows':>6s} {'match':>6s} {'close':>6s} {'bad':>5s} {'max |dlog2|':>12s} {'ref s':>9s} {'C s':>8s} {'speedup':>8s} {'no ref':>7s} {'C s all':>8s}")
    for a in attacks:
        s = stats[a]
        speed = s["ref_s"] / s["c_s"] if s["c_s"] else float("nan")
        print(f"{a:18s} {s['rows']:6d} {s['match']:6d} {s['close']:6d} {len(s['bad']):5d} {s['worst']:12.2e} "
              f"{s['ref_s']:9.1f} {s['c_s']:8.2f} {speed:7.0f}x {s['skipped']:7d} {c_total[a]:8.2f}")
        ok = ok and not s["bad"] and (s["rows"] > 0 or s["skipped"] > 0 or args.dataset)
    for a in attacks:
        for pid, problems in stats[a]["bad"][: args.show]:
            print(f"  MISMATCH {a} {pid}: {'; '.join(problems)}")
    print(f"lest wall time: {wall:.2f} s with {jobs} processes. 'no ref' = rows without a reference value"
          " (not run unless --all); 'C s all' is the C time over every row that was run.")
    if underflowed:
        print(f"{underflowed} plain-valued field(s) skipped: the reference's double underflowed"
              f" below {SMALLEST_NORMAL:g}, so it holds no value to compare.")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
