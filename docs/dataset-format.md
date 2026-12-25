# Dataset format

Every LWE dataset in `validation/` has a `params.jsonl` and the reference's results. `lest --attacks` and `lest estimate` read the same parameter format on stdin.

`params.jsonl`, one object per line:

```json
{"id": "fhe-00012", "family": "fhe", "n": 8192, "q": <int>, "log2q": 201.3, "m": "oo",
 "Xs": {"kind": "Ternary"}, "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}}
```

Distribution kinds: `DiscreteGaussian(stddev)`, `CenteredBinomial(eta)`, `Uniform(a,b)`,
`UniformMod(q)`, `SparseTernary(p,m)` (p entries +1, m entries −1), `TUniform(b)`, `Binary`, `Ternary`.
`scripts/common.py:params_from_spec` rebuilds the exact estimator object. `q` is an integer, or a string of digits when it does not fit in a double.

`results_cheap.jsonl` (the four cheap attacks, every set) and `results_expensive.jsonl` (the
expensive attacks, on the sets listed in `subset_expensive.json`), one object per (set, attack):

```json
{"id": "...", "attack": "usvp", "status": "ok", "seconds": 0.09,
 "cost": {"rop": 6.7e26, "log2_rop": 89.11, "beta": 207, "d": 1001, "delta": 1.00615, ...}}
```

`status` ∈ `ok` | `inf` (attack not applicable) | `error` (estimator raised) | `timeout` | `memout`.
The `cost` keys are exactly the estimator's `Cost` fields; large quantities also get a `log2_*` copy.

Fields without a `log2_*` copy (`delta`, `prob`, `prop`, `sieve`) were written as plain doubles, so
they carry nothing outside the normal range: above 2^1024 they became `Infinity`, and below
2^-1022 they were flushed towards zero (`prop` is 5e-324, the smallest subnormal, on three rows
whose true value is below 2^-1074). The reference's own arithmetic has no such limit, and lest
keeps these as log2. `tools/check.py` skips such a field and says how many it skipped, the way it
skips a row with no reference value.

Attack names and models match `LWE.estimate()` (reduction cost `RC.MATZOV`, shape `GSA`);
`rough_usvp` / `rough_dual_hybrid` match `LWE.estimate.rough()` (Core-SVP, `RC.ADPS16`).

`metadata_*.json` records the reference commit, Sage and Python versions, machine, cost models
and time limits of each run. The NTRU and SIS datasets (`validation/ntru-*`, `validation/sis-large-norm`)
use the same row format, with all attacks in one `results.jsonl`.
