"""
Malformed input must be refused, not answered.

Every case here once produced a confident security number, an undefined float-to-integer
conversion, or a heap buffer overflow (the modulus with a sign, caught by AddressSanitizer in
le_pow2_gap). The library-side invariants are in tests/test_validate.c; this drives the command
line and the JSON reader, which is where such input actually arrives.

A case passes if lest exits without a signal and prints no cost: a rejection on stderr, or an
"error" status in --json mode.

Usage:  python3 tools/check_inputs.py [--lest build/lest]
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

GOOD = {"id": "ok", "n": 512, "q": "3329", "m": "oo",
        "Xs": {"kind": "CenteredBinomial", "eta": 3},
        "Xe": {"kind": "CenteredBinomial", "eta": 3}}

GOOD_SIS = {"id": "ok", "n": 512, "q": "3329", "m": 1024, "length_bound": 100, "norm": "2"}


def params(**kw):
    p = dict(GOOD)
    p.update(kw)
    return json.dumps(p)


def sis(**kw):
    p = dict(GOOD_SIS)
    p.update(kw)
    return json.dumps(p)


# (what, subcommand, stdin line)
STDIN_CASES = [
    ("n is NaN", "estimate", params(n=float("nan"))),
    ("n is infinite", "estimate", params(n=float("inf"))),
    ("n = 0", "estimate", params(n=0)),
    ("n < 0", "estimate", params(n=-5)),
    ("n is fractional", "estimate", params(n=512.7)),
    ("n beyond int64", "estimate", params(n=1e30)),
    ("n overflows a double", "estimate", '{"id": "x", "n": 1e999, "q": "3329", "m": "oo", '
     '"Xs": {"kind": "Ternary"}, "Xe": {"kind": "Ternary"}}'),
    ("m is NaN", "estimate", params(m="nan")),
    ("m beyond int64", "estimate", params(m="1e30")),
    ("m = 0", "estimate", params(m="0")),
    ("m < 0", "estimate", params(m="-1")),
    ("m is fractional", "estimate", params(m="512.5")),
    ("q = 0", "estimate", params(q="0")),
    ("q = 1", "estimate", params(q="1")),
    ("q is signed", "estimate", params(q="-3329")),
    # the case AddressSanitizer caught: a sign in front of more than 15 digits
    ("q is signed and long", "estimate",
     params(q="-33291234567890123456789012345678901234567890123456")),
    ("q has a point", "estimate", params(q="33.29")),
    ("q in exponent form", "estimate", params(q="3e9")),
    ("q is empty", "estimate", params(q="")),
    ("q is not a number", "estimate", params(q="oops")),
    ("eta < 0", "estimate", params(Xs={"kind": "CenteredBinomial", "eta": -3})),
    ("eta is fractional", "estimate", params(Xs={"kind": "CenteredBinomial", "eta": 2.5})),
    ("stddev = 0", "estimate", params(Xe={"kind": "DiscreteGaussian", "stddev": 0})),
    ("stddev < 0", "estimate", params(Xe={"kind": "DiscreteGaussian", "stddev": -3.19})),
    ("stddev is NaN", "estimate", params(Xe={"kind": "DiscreteGaussian", "stddev": float("nan")})),
    ("uniform bounds inverted", "estimate", params(Xs={"kind": "Uniform", "a": 5, "b": -5})),
    ("unknown distribution", "estimate", params(Xs={"kind": "Lorem"})),
    ("sparse ternary p + m > n", "estimate",
     params(n=64, Xs={"kind": "SparseTernary", "p": 40, "m": 40})),
    ("sis n = 0", "sis", sis(n=0)),
    ("sis m = 0", "sis", sis(m=0)),
    ("sis m < n", "sis", sis(m=256)),
    ("sis bound = 0", "sis", sis(length_bound=0)),
    ("sis bound < 0", "sis", sis(length_bound=-100)),
    ("sis q is signed", "sis", sis(q="-3329")),
    ("sis unknown norm", "sis", sis(norm="3")),
    ("ntru n = 0", "ntru", params(n=0, m="0")),
    ("ntru q is signed", "ntru", params(q="-2048")),
]

# (what, argv after the subcommand)
ARG_CASES = [
    ("--n 0", "estimate", ["--n", "0"]),
    ("--n -5", "estimate", ["--n", "-5"]),
    ("--n nan", "estimate", ["--n", "nan"]),
    ("--n 512.7", "estimate", ["--n", "512.7"]),
    ("--n 1e30", "estimate", ["--n", "1e30"]),
    ("--q 0", "estimate", ["--q", "0"]),
    ("--q 1", "estimate", ["--q", "1"]),
    ("--q -3329", "estimate", ["--q", "-3329"]),
    ("--m 0", "estimate", ["--m", "0"]),
    ("--m -1", "estimate", ["--m", "-1"]),
    ("--Xs CBD:-3", "estimate", ["--Xs", "CBD:-3"]),
    ("--Xe DiscreteGaussian:-1", "estimate", ["--Xe", "DiscreteGaussian:-1"]),
    ("--cost-model BOGUS", "estimate", ["--cost-model", "BOGUS"]),
]

SIS_ARG_CASES = [
    ("sis --norm 3", ["--norm", "3"]),
    ("sis --cost-model BOGUS", ["--cost-model", "BOGUS"]),
    ("sis --n 0", ["--n", "0"]),
    ("sis --bound 0", ["--bound", "0"]),
    ("sis --bound -100", ["--bound", "-100"]),
    ("sis --q -3329", ["--q", "-3329"]),
]


def answered(out):
    """True if lest reported a cost for the instance (what must not happen here)."""
    for line in out.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith("{"):
            try:
                r = json.loads(line)
            except ValueError:
                continue
            if r.get("status") not in (None, "error"):
                return True
            if "min" in r and r["min"]:
                return True
        elif "rop:" in line or line.startswith("security:"):
            return True
    return False


class TimedOut:
    """Stands in for a run that did not finish: refusing input must be immediate."""
    returncode = -999
    stdout = ""
    stderr = ""


def run(lest, argv, text=None):
    try:
        return subprocess.run([lest, *argv], input=text, capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return TimedOut()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    args = ap.parse_args()
    bad = []

    # the good sets must still be answered, or the check proves nothing
    for what, sub, line in (("lwe", "estimate", json.dumps(GOOD)), ("sis", "sis", json.dumps(GOOD_SIS)),
                            ("ntru", "ntru", json.dumps(GOOD))):
        r = run(args.lest, [sub, "--json"], line + "\n")
        if r.returncode != 0 or not answered(r.stdout):
            bad.append(f"control {what}: a valid set was not answered (rc={r.returncode})")

    for what, sub, line in STDIN_CASES:
        for extra in ([], ["--json"]):
            r = run(args.lest, [sub, *extra], line + "\n")
            tag = f"{sub}{' --json' if extra else ''}: {what}"
            if r.returncode == -999:
                bad.append(f"{tag}: did not finish")
            elif r.returncode < 0:
                bad.append(f"{tag}: killed by signal {-r.returncode}")
            elif answered(r.stdout):
                bad.append(f"{tag}: answered with a cost")

    base = ["--q", "3329", "--m", "512", "--Xs", "CBD:3", "--Xe", "CBD:3"]
    for what, sub, override in ARG_CASES:
        argv = [sub, "--n", "512", *base]
        for i in range(0, len(override), 2):
            flag, value = override[i], override[i + 1]
            if flag in argv:
                argv[argv.index(flag) + 1] = value
            else:
                argv += [flag, value]
        r = run(args.lest, argv)
        if r.returncode == -999:
            bad.append(f"{what}: did not finish")
        elif r.returncode < 0:
            bad.append(f"{what}: killed by signal {-r.returncode}")
        elif answered(r.stdout):
            bad.append(f"{what}: answered with a cost")

    sis_base = ["sis", "--n", "512", "--q", "3329", "--m", "1024", "--bound", "100"]
    for what, override in SIS_ARG_CASES:
        argv = list(sis_base)
        flag, value = override
        if flag in argv:
            argv[argv.index(flag) + 1] = value
        else:
            argv += [flag, value]
        r = run(args.lest, argv)
        if r.returncode == -999:
            bad.append(f"{what}: did not finish")
        elif r.returncode < 0:
            bad.append(f"{what}: killed by signal {-r.returncode}")
        elif answered(r.stdout):
            bad.append(f"{what}: answered with a cost")

    total = 2 * len(STDIN_CASES) + len(ARG_CASES) + len(SIS_ARG_CASES) + 3
    for b in bad:
        print("  ", b)
    print(f"malformed input: {total - len(bad)} of {total} refused cleanly")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
