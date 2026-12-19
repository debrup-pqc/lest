#!/bin/sh
# Clone malb/lattice-estimator at the commit lest reproduces into reference/lattice-estimator.
# Only needed to regenerate reference data (scripts/, tests/gen_*.py) or run docs/repro/;
# building and checking lest uses the committed data and needs neither Sage nor this checkout.
set -e
cd "$(dirname "$0")/.."
COMMIT=$(sed -n 's/^#define LEST_REFERENCE_COMMIT "\(.*\)"/\1/p' include/lest.h)
if [ ! -d reference/lattice-estimator/.git ]; then
    git clone https://github.com/malb/lattice-estimator reference/lattice-estimator
fi
git -C reference/lattice-estimator fetch --quiet origin
git -C reference/lattice-estimator checkout --quiet "$COMMIT"
echo "reference/lattice-estimator at $COMMIT"
