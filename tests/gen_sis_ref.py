"""
Reference SIS lattice-attack estimates (SIS.estimate, lattice attack) for tests/test_sis.py:
the SIS sets in schemes.py plus random l_inf and Euclidean instances shaped like module-SIS
commitments, under the MATZOV and ADPS16 cost models.

Usage:  sage -python tests/gen_sis_ref.py     (writes tests/data/sis_ref.jsonl)
"""

import json
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reference" / "lattice-estimator"))
from estimator import SIS, schemes  # noqa: E402
from estimator.reduction import RC  # noqa: E402
from sage.all import oo, RR  # noqa: E402

OUT = Path(__file__).resolve().parent / "data" / "sis_ref.jsonl"


def instances():
    for name in dir(schemes):
        P = getattr(schemes, name)
        if type(P).__name__ == "SISParameters":
            yield name, P
    rng = random.Random(11)
    for i in range(24):
        d = rng.choice([128, 256, 512])
        k = rng.randint(2, 24)
        n, m = d * k, d * (k + rng.randint(4, 60))
        qb = rng.randint(24, 62)
        q = (1 << qb) - rng.randrange(1, 1 << 16) * 2 - 1
        if i % 3:
            B = rng.randint(2 ** max(4, qb // 3), 2 ** max(5, qb - 4))
            yield f"rand-inf-{i}", SIS.Parameters(n=n, q=q, length_bound=min(B, (q - 3) // 2), m=m, norm=oo)
        else:
            B = float(rng.randint(2 ** max(4, qb // 3), 2 ** max(5, qb - 2)))
            yield f"rand-l2-{i}", SIS.Parameters(n=n, q=q, length_bound=min(B, q - 2), m=m, norm=2)


def main():
    with open(OUT, "w") as f:
        for name, P in instances():
            for model in ("MATZOV", "ADPS16"):
                t0 = time.perf_counter()
                row = {"id": name, "model": model, "n": int(P.n), "q": str(int(P.q)), "m": int(P.m),
                       "length_bound": float(P.length_bound), "norm": "oo" if P.norm == oo else "2"}
                try:
                    r = SIS.estimate(P, red_cost_model=getattr(RC, model), quiet=True, catch_exceptions=False)
                    c = r["lattice"]
                    row["status"] = "inf" if c["rop"] == oo else "ok"
                    row["log2_rop"] = "oo" if c["rop"] == oo else float(RR(c["rop"]).log2())
                    for k in ("beta", "eta", "zeta", "d"):
                        if k in c:
                            row[k] = int(c[k])
                except Exception as e:
                    row["status"] = "error"
                    row["error"] = f"{type(e).__name__}: {e}"[:200]
                row["seconds"] = time.perf_counter() - t0
                f.write(json.dumps(row) + "\n")
                f.flush()
                print(name, model, row.get("status"), row.get("log2_rop"), round(row["seconds"], 1), flush=True)


if __name__ == "__main__":
    main()
