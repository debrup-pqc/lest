"""
Python access to lest, the C port of malb/lattice-estimator.

A thin wrapper around the `lest` binary (no compiled extension, no dependencies): each call
starts lest, passes the parameters as a JSON line and returns its JSON output as dicts.
Costs are given as log2 values ("log2_rop", ...), "oo" for infinity.

    import lest
    r = lest.lwe_estimate(n=512, q=3329, Xs=("CenteredBinomial", 3), Xe=("CenteredBinomial", 3), m=512)
    r["min"]                     # {'attack': 'dual_hybrid', 'log2_rop': 139.7...}
    r["attacks"]["usvp"]["cost"]["beta"]

    lest.ntru_estimate(n=700, q=8192, Xs=("UniformMod", 3), Xe=("UniformMod", 3))
    lest.sis_estimate(n=1024, q=8380417, m=2304, length_bound=350209, norm="oo")

Distributions: ("Binary",), ("Ternary",), ("DiscreteGaussian", stddev), ("CenteredBinomial", eta),
("Uniform", a, b), ("UniformMod", q), ("SparseTernary", p, m), ("TUniform", b).

The binary is found from $LEST, then the build directories of this checkout, then PATH.
"""

import json
import os
import shutil
import subprocess
from pathlib import Path

__all__ = ["lwe_estimate", "ntru_estimate", "sis_estimate", "version"]

_KEYS = {
    "DiscreteGaussian": ("stddev",),
    "CenteredBinomial": ("eta",),
    "Uniform": ("a", "b"),
    "UniformMod": ("q",),
    "SparseTernary": ("p", "m"),
    "TUniform": ("b",),
    "Binary": (),
    "Ternary": (),
}


def _binary():
    if os.environ.get("LEST"):
        return os.environ["LEST"]
    root = Path(__file__).resolve().parents[1]
    for local in (root / "build" / "lest", root / "build" / "lest.exe",
                  root / "build-cmake" / "lest", root / "build-cmake" / "Release" / "lest.exe"):
        if local.exists():
            return str(local)
    found = shutil.which("lest")
    if not found:
        raise FileNotFoundError("lest binary not found: build it (make, or CMake), or set $LEST")
    return found


def _dist(d):
    if isinstance(d, str):
        d = (d,)
    kind, args = d[0], d[1:]
    keys = _KEYS[kind]
    if len(args) != len(keys):
        raise ValueError(f"{kind} takes {len(keys)} argument(s)")
    return {"kind": kind, **dict(zip(keys, args))}


def _run(args, spec):
    out = subprocess.run([_binary()] + args, input=json.dumps(spec) + "\n", capture_output=True, text=True)
    if out.returncode != 0 and not out.stdout:
        raise RuntimeError(out.stderr.strip())
    return [json.loads(line) for line in out.stdout.splitlines()]


def _opts(cost_model, corrected, deny, jobs):
    args = ["--json", "--cost-model", cost_model]
    if corrected:
        args.append("--corrected")
    if deny:
        args += ["--deny", ",".join(deny)]
    if jobs > 1:
        args += ["--jobs", str(jobs)]
    return args


def lwe_estimate(n, q, Xs, Xe, m="oo", cost_model="MATZOV", corrected=False, deny=(), jobs=1, rough=False,
                 tag="lwe"):
    """LWE.estimate() (or LWE.estimate.rough()); returns one dict per estimate."""
    spec = {"id": tag, "n": int(n), "q": str(int(q)), "m": m if m == "oo" else int(m), "Xs": _dist(Xs),
            "Xe": _dist(Xe)}
    args = ["estimate"] + _opts(cost_model, corrected, deny, jobs) + (["--rough"] if rough else [])
    return _run(args, spec)[0]


def ntru_estimate(n, q, Xs, Xe, ntru_type="matrix", cost_model="MATZOV", corrected=False, deny=(), jobs=1,
                  tag="ntru"):
    """NTRU.estimate(): usvp, dsd, bdd, bdd_hybrid, bdd_mitm_hybrid."""
    spec = {"id": tag, "n": int(n), "q": str(int(q)), "m": int(n), "Xs": _dist(Xs), "Xe": _dist(Xe),
            "ntru_type": ntru_type}
    return _run(["ntru"] + _opts(cost_model, corrected, deny, jobs), spec)[0]


def sis_estimate(n, q, m, length_bound, norm="2", cost_model="MATZOV", corrected=False, tag="sis"):
    """SIS.estimate(): the lattice attack, and large_norm where it applies; {attack: result}."""
    spec = {"id": tag, "n": int(n), "q": str(int(q)), "m": int(m), "length_bound": float(length_bound),
            "norm": str(norm)}
    args = ["sis", "--json", "--cost-model", cost_model] + (["--corrected"] if corrected else [])
    return {r["attack"]: r for r in _run(args, spec)}


def version():
    return subprocess.run([_binary(), "--version"], capture_output=True, text=True).stdout.strip()
