"""
Reference values of RR(sqrt(n)) for Python ints n, as the reference evaluates the MITM hybrid's
search-space square root, including the window [2^62, 2^63) where Sage drops a cofactor.

Usage:  sage -python tests/gen_sage_sqrt_ref.py     (writes tests/data/sage_sqrt.tsv)
"""

import random
from pathlib import Path

from sage.all import RR, sqrt, next_prime, binomial

OUT = Path(__file__).resolve().parent / "data" / "sage_sqrt.tsv"


def main():
    rng = random.Random(4)
    ns = set()
    for _ in range(300):
        ns.add(rng.randrange(2 ** 62, 2 ** 63))                        # random in the window
    for _ in range(100):
        small = rng.choice([1, 2, 4, 9, 12, 36, 100, 144, 2 ** 10, 3 ** 6])
        ns.add(int(small * next_prime(rng.randrange(2 ** 62 // small, 2 ** 63 // small - 10 ** 6))))
    for z in range(60, 400, 7):                                       # search-space-like sums
        s = 0
        for hw in range(0, z):
            s += int(binomial(z, hw)) * 2 ** hw
            if 2 ** 62 <= s < 2 ** 63:
                ns.add(s)
            if s >= 2 ** 63:
                break
    for _ in range(100):
        ns.add(rng.randrange(2 ** 50, 2 ** 70))                        # outside the window
    ns |= {2 ** 62, 2 ** 63 - 1, 2 ** 63, (2 ** 31) ** 2, (2 ** 31 + 5) ** 2}
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w") as f:
        for n in sorted(ns):
            if n < 2 ** 64:
                f.write(f"{n}\t{float(RR(sqrt(int(n))).log2())!r}\n")
    print(len(ns), "values ->", OUT)


if __name__ == "__main__":
    main()
