"""
Every comparison with the committed reference data, plus the malformed-input check, as
`make check-all` runs them (after the unit tests), for builds without make, e.g. MSVC through
CMake.

Usage:  python3 tools/check_all.py [--lest build/lest]
"""

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHECKS = [
    ["check_comparator.py"],
    ["check.py"],
    ["check.py", "--dataset", "validation/lwe-heldout-1"],
    ["check.py", "--dataset", "validation/lwe-heldout-2"],
    ["check_estimate.py"],
    ["check_sis.py"],
    ["check_ntru_sis.py", "ntru", "--dataset", "validation/ntru-dev"],
    ["check_ntru_sis.py", "ntru", "--dataset", "validation/ntru-heldout"],
    ["check_ntru_sis.py", "sis", "--dataset", "validation/sis-large-norm"],
    ["check_inputs.py"],
    ["check_invariants.py"],
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lest", default=str(ROOT / "build" / "lest"))
    args = ap.parse_args()
    failed = []
    for check in CHECKS:
        print("==", " ".join(check), flush=True)
        argv = [sys.executable, str(ROOT / "tools" / check[0]), *check[1:]]
        if check[0] != "check_comparator.py":      # a unit test of the comparator; it runs no lest
            argv += ["--lest", args.lest]
        r = subprocess.run(argv, cwd=ROOT)
        if r.returncode != 0:
            failed.append(" ".join(check))
    for f in failed:
        print("FAILED:", f)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
