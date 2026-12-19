"""
Reference degrees of regularity from the reference estimator's gb_cost().

Usage:  sage -python tests/gen_gb_ref.py     (writes tests/data/gb_dreg.tsv)
Columns: n, d1, m1, d2 (0 = no secret equations), dreg (-1 = none below 2n)
"""

import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reference" / "lattice-estimator"))
from estimator.gb import gb_cost  # noqa: E402
from sage.all import oo  # noqa: E402

OUT = Path(__file__).resolve().parent / "data" / "gb_dreg.tsv"


def main():
    rng = random.Random(5)
    rows = []
    for _ in range(400):
        n = rng.choice([8, 16, 40, 64, 100, 128, 200, 256])
        d1 = rng.choice([2, 3, 3, 5, 7, 9, 11, 15, 21, 29, 41])
        m1 = int(rng.choice([1, 2, n // 2, n, 2 * n, n * n, 10 ** rng.randint(1, 30), 2 ** rng.randint(1, 80)])) or 1
        d2 = rng.choice([0, 0, 2, 3, 5, 21])
        D = [(d1, m1)] + ([(d2, n)] if d2 else [])
        dreg = gb_cost(n, D)["dreg"]
        rows.append((n, d1, m1, d2, -1 if dreg == oo else int(dreg)))
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w") as f:
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"{len(rows)} rows, {sum(r[4] < 0 for r in rows)} without a negative coefficient -> {OUT}")


if __name__ == "__main__":
    main()
