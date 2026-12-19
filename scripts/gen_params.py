"""
Generate the main LWE reference parameter sets (deterministic, seeded).

Families
  fhe    RLWE-style FHE parameters: n = 2^10..2^15, log q spread around the
         HomomorphicEncryption.org 128-bit ternary boundary, Xe = DG(3.19), m = oo.
  pqc    Module-LWE KEM-style parameters: n = 256k, small q, centered-binomial noise, m = n.
  tfhe   LWE for TFHE-like schemes: n = 400..1200, q = 2^32 / 2^64, binary/ternary secrets,
         Gaussian or TUniform noise, m = oo.
  anchor Every LWE parameter set shipped in estimator/schemes.py.

Usage:  sage -python gen_params.py [--n-fhe 2400 --n-pqc 1000 --n-tfhe 1400 --seed 1]
Writes: validation/lwe/params.jsonl
"""

import argparse
import json
import math
import random
from pathlib import Path

import common  # noqa: F401  (sets up sys.path)
from sage.all import next_probable_prime as next_prime, RealField
from estimator import schemes, nd
from estimator.lwe_parameters import LWEParameters

OUT = Path(__file__).resolve().parents[1] / "validation" / "lwe"

# HomomorphicEncryption.org standard, classical 128-bit, ternary secret: max log2 q
HE_STD_128 = {1024: 27, 2048: 54, 4096: 109, 8192: 218, 16384: 438, 32768: 881}


def q_near(logq):
    """The first (probable) prime >= 2^logq (logq may be fractional)."""
    R = RealField(2048)
    return int(next_prime((R(2) ** R(logq)).floor()))


def fhe_point(rng, i):
    n = rng.choice(list(HE_STD_128))
    logq = HE_STD_128[n] * rng.uniform(0.5, 1.5)
    r = rng.random()
    if r < 0.45:
        Xs = {"kind": "Ternary"}
    elif r < 0.60:
        Xs = {"kind": "Binary"}
    elif r < 0.75:
        Xs = {"kind": "DiscreteGaussian", "stddev": 3.19}
    else:
        h = rng.choice([64, 128, 192, 256])
        Xs = {"kind": "SparseTernary", "p": h // 2, "m": h // 2}
    q = q_near(logq)
    return {"id": f"fhe-{i:05d}", "family": "fhe", "n": n, "q": q, "log2q": round(math.log2(q), 6),
            "m": "oo", "Xs": Xs, "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}}


PQC_Q = [3329, 7681, 12289, 40961, 65537, 786433, 8380417, 1024, 2048, 4096, 8192]


def pqc_point(rng, i):
    k = rng.choice([2, 3, 4, 5])
    n = 256 * k
    q = rng.choice(PQC_Q)
    eta1 = rng.choice([1, 2, 3, 4, 5, 6])
    eta2 = rng.choice([eta1, rng.choice([1, 2, 3, 4, 5, 6])])
    return {"id": f"pqc-{i:05d}", "family": "pqc", "n": n, "q": q, "m": n,
            "Xs": {"kind": "CenteredBinomial", "eta": eta1}, "Xe": {"kind": "CenteredBinomial", "eta": eta2}}


def tfhe_point(rng, i):
    n = rng.randrange(400, 1201)
    logq = rng.choice([32, 64])
    Xs = {"kind": rng.choice(["Binary", "Ternary"])}
    if rng.random() < 0.8:
        log_sd = rng.uniform(logq - 28, logq - 8)
        Xe = {"kind": "DiscreteGaussian", "stddev": round(2 ** log_sd, 6)}
    else:
        Xe = {"kind": "TUniform", "b": rng.randrange(logq - 28, logq - 8)}
    return {"id": f"tfhe-{i:05d}", "family": "tfhe", "n": n, "q": 2 ** logq, "m": "oo", "Xs": Xs, "Xe": Xe}


def dist_to_spec(X):
    """Best-effort inverse of common.dist_from_spec for the distributions used in schemes.py."""
    name = type(X).__name__
    if name == "DiscreteGaussian":
        return {"kind": "DiscreteGaussian", "stddev": float(X.stddev)}
    if name == "CenteredBinomial":
        return {"kind": "CenteredBinomial", "eta": int(round(2 * float(X.stddev) ** 2))}
    if name == "SparseTernary":
        return {"kind": "SparseTernary", "p": int(X.p), "m": int(X.m)}
    if name == "TUniform":
        return {"kind": "TUniform", "b": int(X.bounds[1]).bit_length() - 1}
    if name == "Uniform":
        a, b = X.bounds
        return {"kind": "Uniform", "a": int(a), "b": int(b)}
    raise ValueError(f"unsupported distribution {X!r}")


def anchor_points():
    out = []
    for name in sorted(dir(schemes)):
        p = getattr(schemes, name)
        if not isinstance(p, LWEParameters):
            continue
        try:
            spec = {"id": f"anchor-{name}", "family": "anchor", "scheme": name, "n": int(p.n), "q": int(p.q),
                    "m": "oo" if p.m == common.oo else int(p.m), "Xs": dist_to_spec(p.Xs), "Xe": dist_to_spec(p.Xe)}
        except ValueError as e:
            print(f"skip {name}: {e}")
            continue
        # round-trip check: our spec must reproduce the scheme exactly
        rt = common.params_from_spec(spec)
        if (rt.n, rt.q, rt.m, rt.Xs, rt.Xe) != (p.n, p.q, p.m, p.Xs, p.Xe):
            print(f"skip {name}: spec does not round-trip")
            continue
        out.append(spec)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-fhe", type=int, default=2400)
    ap.add_argument("--n-pqc", type=int, default=1000)
    ap.add_argument("--n-tfhe", type=int, default=1400)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    pts = anchor_points()
    pts += [fhe_point(rng, i) for i in range(args.n_fhe)]
    pts += [pqc_point(rng, i) for i in range(args.n_pqc)]
    pts += [tfhe_point(rng, i) for i in range(args.n_tfhe)]

    # every spec must construct valid estimator parameters
    for s in pts:
        common.params_from_spec(s).normalize()

    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "params.jsonl", "w") as f:
        for s in pts:
            f.write(json.dumps(s) + "\n")
    fams = {}
    for s in pts:
        fams[s["family"]] = fams.get(s["family"], 0) + 1
    print(f"wrote {len(pts)} parameter sets: {fams}")


if __name__ == "__main__":
    main()
