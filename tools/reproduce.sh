#!/bin/sh
# Rebuild lest and every result in the repository that does not need Sage, into $OUT
# (default: reproduce/). Reference values are the committed datasets; regenerating those needs
# SageMath and the scripts in scripts/ (see scripts/README.md).
#
#   sh tools/reproduce.sh [OUT]
#
# Takes about 25 minutes on an Apple M4, most of it the HE Standard curves.
set -e
cd "$(dirname "$0")/.."
OUT=${1:-reproduce}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)

echo "== build and unit tests"
make
make test

echo "== agreement with the reference (LWE, NTRU, SIS)"
status=0
make check-all > "$OUT/check-all.txt" 2>&1 || status=$?
cat "$OUT/check-all.txt"
[ "$status" -eq 0 ] || { echo "check-all failed"; exit "$status"; }

echo "== faithful against corrected"
python3 scripts/impact.py --jobs "$JOBS" --out "$OUT/corrected-vs-faithful" \
    validation/lwe validation/lwe-heldout-1 validation/lwe-heldout-2

echo "== HE Standard security curves"
python3 scripts/curves.py --out "$OUT/he-standard-curves"

echo "done: $OUT"
