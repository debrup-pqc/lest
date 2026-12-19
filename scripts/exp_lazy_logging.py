"""
Experiment: how much time is spent formatting debug log messages that are never emitted?

`local_minimum_base.update` / `early_abort_range.update` (estimator/util.py) call
    Logging.log("bins"/"lins", level, f"({x}, {repr(res)})")
on every search step; the f-string (and Cost.__repr__) is evaluated even when the logger
is disabled. We recompile those two methods with the log call guarded by isEnabledFor(),
run original vs. patched each in a fresh process, check outputs are identical, compare time.

Usage:  sage -python exp_lazy_logging.py            (driver; runs each case in a fresh process)
Writes: benchmarks/reference-profile/exp_lazy_logging.json
"""

import inspect
import json
import logging
import textwrap
import time
from pathlib import Path

import common
from common import ATTACKS, params_from_spec, cost_to_json
from estimator import util
from estimator.io import Logging
from profile_attacks import PROFILE_SETS

OUT = Path(__file__).resolve().parents[1] / "benchmarks" / "reference-profile" / "exp_lazy_logging.json"

orig_min_update = util.local_minimum_base.update
orig_lin_update = util.early_abort_range.update


def _without_log_line(func, logger):
    """
    Recompile `func` from its source with the eager `Logging.log(logger, ...)` line guarded by
    an isEnabledFor() check, so the f-string (and Cost.__repr__) is only built when it will be
    emitted. Everything else is byte-for-byte the original code.
    """
    src = textwrap.dedent(inspect.getsource(func))
    old = f'Logging.log("{logger}", self._log_level, f"({{self._last_x}}, {{repr(res)}})")'
    assert src.count(old) == 1, f"unexpected source for {func.__qualname__}"
    new = (f'if _enabled("{logger}", self._log_level): '
           f'Logging.log("{logger}", self._log_level, f"({{self._last_x}}, {{repr(res)}})")')
    src = src.replace(old, new)
    ns = dict(vars(util))
    ns["_enabled"] = _enabled
    exec(compile(src, f"<lazy {func.__qualname__}>", "exec"), ns)
    return ns[func.__name__]


def _enabled(logger, level):
    return logging.getLogger(logger).isEnabledFor(Logging.INFO - 2 * int(level))


lazy_min_update = _without_log_line(orig_min_update, "bins")
lazy_lin_update = _without_log_line(orig_lin_update, "lins")


def timed(name, params):
    t = time.perf_counter()
    c = ATTACKS[name](params)
    return time.perf_counter() - t, cost_to_json(c)


def one(set_id, attack, mode):
    if mode == "lazy":
        util.local_minimum_base.update, util.early_abort_range.update = lazy_min_update, lazy_lin_update
    spec = next(s for s in PROFILE_SETS if s["id"] == set_id)
    dt, c = timed(attack, params_from_spec(spec).normalize())
    print("RESULT " + json.dumps({"seconds": dt, "cost": c}))


def main():
    import subprocess
    import sys

    if len(sys.argv) == 4:
        return one(*sys.argv[1:])
    out = []
    for set_id in ("Kyber512", "Kyber1024", "TFHE630"):
        for a in ("bdd_hybrid", "bdd_mitm_hybrid", "dual_hybrid", "rough_dual_hybrid", "bkw"):
            r = {}
            for mode in ("orig", "lazy"):  # each in a fresh process: no warm @cached_function state
                proc = subprocess.run(["sage", "-python", __file__, set_id, a, mode], capture_output=True, text=True)
                line = next(x for x in proc.stdout.splitlines() if x.startswith("RESULT "))
                r[mode] = json.loads(line[7:])
            t0, t1 = r["orig"]["seconds"], r["lazy"]["seconds"]
            same = r["orig"]["cost"] == r["lazy"]["cost"]
            out.append({"set": set_id, "attack": a, "orig_s": round(t0, 2), "lazy_s": round(t1, 2),
                        "speedup": round(t0 / t1, 2), "identical_output": same})
            print(f"{set_id:10s} {a:18s} {t0:7.2f}s -> {t1:7.2f}s  x{t0/t1:4.2f}  identical={same}", flush=True)
            OUT.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
