"""
Tests for the comparator itself (tools/check.py: compare).

A checker that cannot fail proves nothing, so each case here is a reference row paired with a
result that differs from it in one way, and compare() is required to say so. The first two are
the cases an external audit used to show that the comparator passed results it should have
rejected: a cost of NaN, and an attack that failed with a different exception.

Usage:  python3 tools/check_comparator.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from check import compare  # noqa: E402

NAN = float("nan")
INF = float("inf")


def row(status="ok", error="", **cost):
    return {"status": status, "error": error, "cost": dict(cost)}


OK = row(log2_rop=42.0, beta=380, d=1001, delta=1.00615, prob=0.5)

# (what, reference row, lest row, must be reported)
CASES = [
    # the two the audit demonstrated
    ("a NaN cost", OK, row(log2_rop=NAN, beta=380, d=1001, delta=1.00615, log2_prob=-1.0), True),
    ("a different exception",
     row(status="error", error="ValueError: Incorrect bounds"),
     row(status="error", error="MemoryError: out of memory"), True),

    ("identical", OK, row(log2_rop=42.0, beta=380, d=1001, delta=1.00615, log2_prob=-1.0), False),
    ("a cost within tolerance", OK,
     row(log2_rop=42.0 + 1e-9, beta=380, d=1001, delta=1.00615, log2_prob=-1.0), False),
    ("a cost outside tolerance", OK,
     row(log2_rop=42.5, beta=380, d=1001, delta=1.00615, log2_prob=-1.0), True),
    ("a different block size", OK,
     row(log2_rop=42.0, beta=381, d=1001, delta=1.00615, log2_prob=-1.0), True),
    ("a missing block size", OK, row(log2_rop=42.0, d=1001, delta=1.00615, log2_prob=-1.0), True),
    ("a different root-Hermite factor", OK,
     row(log2_rop=42.0, beta=380, d=1001, delta=1.00616, log2_prob=-1.0), True),
    ("a missing root-Hermite factor", OK,
     row(log2_rop=42.0, beta=380, d=1001, log2_prob=-1.0), True),
    ("a NaN root-Hermite factor", OK,
     row(log2_rop=42.0, beta=380, d=1001, delta=NAN, log2_prob=-1.0), True),
    ("a different success probability", OK,
     row(log2_rop=42.0, beta=380, d=1001, delta=1.00615, log2_prob=-2.0), True),
    ("a missing success probability", OK,
     row(log2_rop=42.0, beta=380, d=1001, delta=1.00615), True),
    ("a NaN success probability", OK,
     row(log2_rop=42.0, beta=380, d=1001, delta=1.00615, log2_prob=NAN), True),
    ("prop, the other name for it",
     row(log2_rop=42.0, prop=0.25), row(log2_rop=42.0, log2_prob=-2.0), False),
    ("prop differing", row(log2_rop=42.0, prop=0.25), row(log2_rop=42.0, log2_prob=-3.0), True),
    ("a sieving cost", row(log2_rop=42.0, sieve=1024.0), row(log2_rop=42.0, log2_sieve=10.0), False),
    ("a sieving cost differing",
     row(log2_rop=42.0, sieve=1024.0), row(log2_rop=42.0, log2_sieve=11.0), True),

    # infinities: "oo" and "-oo" are different values and neither matches a finite one
    ("an infinite cost on both sides", row(log2_rop="oo"), row(log2_rop="oo"), False),
    ("infinite against finite", row(log2_rop="oo"), row(log2_rop=42.0), True),
    ("finite against infinite", OK,
     row(log2_rop="oo", beta=380, d=1001, delta=1.00615, log2_prob=-1.0), True),
    ("a probability of zero both sides",
     row(log2_rop=42.0, prob=0.0), row(log2_rop=42.0, log2_prob="-oo"), False),
    # a reference double that underflowed holds no value to compare, so the field is skipped
    ("a probability the reference's double could not hold",
     row(log2_rop=42.0, prob=0.0), row(log2_rop=42.0, log2_prob=-120.0), False),
    ("a probability flushed to the smallest subnormal",
     row(log2_rop=42.0, prop=5e-324), row(log2_rop=42.0, log2_prob=-1074.33), False),
    ("a finite probability against zero",
     row(log2_rop=42.0, prob=1e-36), row(log2_rop=42.0, log2_prob="-oo"), True),
    ("-oo where oo is meant", row(log2_rop="oo"), row(log2_rop="-oo"), True),

    # status
    ("ok against inf", OK, {"status": "inf", "cost": {}}, True),
    ("ok against error", OK, row(status="error", error="ValueError: x"), True),
    ("the same exception type, different message",
     row(status="error", error="ValueError: cannot compute ceil(log(12345)/log(2))"),
     row(status="error", error="ValueError: cannot compute ceil(log(q)/log(2))"), False),
    ("an error against a cost", row(status="error", error="ValueError: x"), OK, True),
]


def main():
    bad = []
    for what, ref, got, must_report in CASES:
        problems, _, _ = compare(ref, got, 1e-6)
        reported = bool(problems)
        if problems is None:
            bad.append(f"{what}: compare() skipped the row")
        elif reported != must_report:
            bad.append(f"{what}: expected {'a problem' if must_report else 'no problem'}, "
                       f"got {problems if problems else 'none'}")
    for b in bad:
        print("  ", b)
    print(f"comparator: {len(CASES) - len(bad)} of {len(CASES)} cases behave as required")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
