# Scripts

Python scripts that produced the data in this repository. Those marked **Sage** run the
reference estimator and need SageMath (tested with 10.7) and its checkout in
`reference/lattice-estimator` (`sh tools/fetch_reference.sh`). The rest only need Python 3 and
a built `lest`.

| script | needs | writes |
|---|---|---|
| `common.py` | Sage | (library: the attack table, JSON helpers, a time-limited runner) |
| `gen_params.py` | Sage | `validation/lwe/params.jsonl` (seeded) |
| `build_dataset.py` | Sage | `validation/lwe/results_{cheap,expensive}.jsonl`, `metadata_*.json` (resumable) |
| `rerun_timeouts.py` | Sage | `validation/lwe/long_reference.jsonl`: a fixed sample of timed-out rows, one-hour limit |
| `heldout.py` | Sage | `validation/lwe-heldout-{1,2}/` |
| `gen_ntru_sis.py` | Sage | `validation/ntru-dev/`, `validation/ntru-heldout/`, `validation/sis-large-norm/` |
| `profile_attacks.py` | Sage | profiles of the reference, per (set, attack) |
| `exp_lazy_logging.py` | Sage | `benchmarks/reference-profile/exp_lazy_logging.json` |
| `benchmark.py` | Sage | `benchmarks/time/` |
| `memory.py` | Sage | `benchmarks/memory/` |
| `impact.py` | lest | `studies/corrected-vs-faithful/` |
| `curves.py` | lest | `studies/he-standard-curves/` |

The unit-test reference values in `tests/data/` come from `tests/gen_*.py` (Sage, SciPy or
mpmath).

## Rebuilding the main LWE dataset

```sh
sh tools/fetch_reference.sh
cd scripts
sage -python gen_params.py
sage -python build_dataset.py --tier cheap --workers 8 --limit 120
sage -python build_dataset.py --tier expensive --workers 9 --limit 300 --subset 500 --attack-limit arora-gb=120
```

`build_dataset.py` is resumable: rerun the same command and it skips finished tasks. The other
reference-side scripts run from the repository root, e.g.

```sh
sage -python scripts/heldout.py --seed 20261004 --out validation/lwe-heldout-2
sage -python scripts/gen_ntru_sis.py ntru --seed 31 --sets 80 --out validation/ntru-heldout
```

Timings of the reference depend on the machine and on how many workers run at once; the
committed data was produced on an Apple M4 with 8–9 workers.
