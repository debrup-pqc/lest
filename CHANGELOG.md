# Changelog

## Unreleased

Input validation, memory safety, and a stricter comparison with the reference. No estimate
changes: every comparison with the reference data gives the same answers as 0.4.0, row for row.

### The comparison with the reference

The comparators passed results they should have rejected; an external audit demonstrated two
such cases. `tools/check_comparator.py` (new, part of `make check-all`) is a unit test of
`compare()` itself: 29 cases, each a reference row paired with a result that differs from it in
one way, which the comparator must report. The previous comparator passes 16 of them.

- **A cost of NaN compared equal to anything**, because `abs(a - b) > tol` is false for NaN. Both
  sides are now checked for it.
- **An attack that failed was never compared beyond its status**, so failing with a different
  exception counted as agreement. The exception type is now compared. Two of lest's messages
  were brought in line with the reference's in the process: `CodedBKW` on a secret with non-zero
  mean now reports `μ≠0` as the reference spells it, and amplifying to infinitely many samples
  now reports the reference's `ValueError: Calling ceil() on infinity or NaN` rather than an
  `OverflowError` of its own.
- **`delta`, `prob`, `prop` and `sieve` were not compared at all** — 13,000 field values across
  the datasets, including the root-Hermite factor of every row that has one. They are now
  compared, in the log2 domain where lest keeps them as log2.
- `tools/check_sis.py` reused none of this and compared only `rop` and the integers; it now goes
  through the same `compare()`.
- lest writes `-oo` for a quantity whose value is zero, where it used to write `oo` as if it were
  unbounded, and escapes strings in its JSON output (identifiers come from the input, and the
  reader now decodes JSON escapes so that a string survives the round trip).

### Checking the estimate's own assumptions

`--check-invariants` (new, on all three subcommands) reports conditions that make a reported
cost describe something impossible. It changes nothing: with the flag off, the output is byte
for byte what it was. `Cost.sanity_check()` in the reference raises on beta > d and eta > d, but
only the primal attacks and `DualHybrid.__call__` call it; coded-BKW's `ntop` clamp hides a
split covering more coordinates than the secret has; and the dense sublattice attack averages
block sizes over the runs where it succeeds. See `docs/invariants.md` for what the datasets
report. No estimate is affected, and lest matches the reference on every row concerned: these
are questions the reference does not ask, not places lest differs from it.

### Numerics

- **The MITM primal hybrid produced NaN probabilities** where the reference has ordinary tiny
  ones: `sqrt(r_i / 2) / stddev` underflowed to zero in a double, leaving `0/0`, while Sage
  evaluates the same 53-bit expression over reals with an unbounded exponent. That NaN was then
  read as "this block size is infeasible", which is the right reading of the reference's *other*
  NaN (GSL's beta CDF) but not of this one. It happens 5.9 million times over the main dataset.
  The factor's log2 is now taken directly where x underflows, which is what the reference
  computes. No reported cost changes: a NaN and an astronomically small probability were both
  being rejected, by different routes.
- **`CenteredBinomial(eta)` returned a density of -inf for eta >= 515, then NaN**, and
  **`TUniform(b)` an infinite standard deviation for b >= 512**, because the central binomial
  coefficient and the variance passed through a double where the reference has exact integers —
  for parameters whose true values are perfectly ordinary. Both are now computed through their
  logarithms past the point where the direct form overflows, to within 1.4e-14 of exact; below
  it the original expression is kept, so no distribution in use moves by a bit.
- Documented the one place Arora-GB is not exact end to end: the equation count reaches
  `le_gb_dreg` as a double, and the reference's can exceed 2^53 (near 2^60 in `validation/lwe/`).
  `le_gb_dreg(100, 15, binomial(114, 15) + 1, 0)` returns 16 where exact arithmetic gives 15. No
  dataset row is affected (docs/faithfulness.md, item 8).

### Input validation and memory safety

- **Parameters are validated before they are estimated.** `le_params_validate`,
  `le_ntru_params_validate` and `le_sis_params_validate` are called by every attack entry point,
  by `LWE.estimate()`/`NTRU.estimate()`/`SIS.estimate()`, and by the command line. A degenerate
  instance (n below 1, q below 2, m below 1 or fractional, a NaN or infinite dimension, a
  distribution with no usable standard deviation, a sparse ternary secret with p + m > n) is now
  reported as an error instead of being answered with a cost. `n` and `m` are capped at
  `LE_MAX_N` (2^30), above which the per-instance arrays cannot be sized.
- **Fixed a heap buffer overflow** in `le_pow2_gap`: a modulus string containing anything but
  decimal digits (`"-3329"`, say) was read digit by digit into a buffer sized for digits only.
  `le_modulus_digits_valid` now guards it, `le_params_set_modulus` refuses a bad modulus, and the
  JSON and command-line readers check before calling either.
- **Fixed undefined behaviour** converting a double to an integer: `n` or `m` given as NaN, as an
  infinity, or above the integer range reached a cast in `main.c` and `params.c`. The JSON reader
  now requires a number that is finite, fully consumed and in range (`le_to_index`), so `"n": 1e30`,
  `"n": nan` and `"m": "1e30"` are rejected rather than converted.
- Fixed thread handles being stored at the wrong index in `LWE.estimate()` and `NTRU.estimate()`
  when a `pthread_create` fails: the join loop could wait on an uninitialised handle.
- Allocation failures are no longer dereferenced: coded-BKW's code-length array and the primal
  hybrid's block-size cache are checked, and `local_minimum`'s set of visited points is now a
  fixed array sized from the bisection's own bound, so it allocates nothing at all.
- `lest sis` rejects an unknown `--cost-model` and an unsupported `--norm`, as `estimate` and
  `ntru` already did.
- New `tests/test_validate.c` (`make test`) and `tools/check_inputs.py` (`make check-all`): the
  library invariants, and 96 malformed inputs that must be refused rather than answered.

## 0.4.0

First public release.

- `lest estimate`, `lest ntru`, `lest sis`: ports of `LWE.estimate()` (and `.rough()`),
  `NTRU.estimate()` and `SIS.estimate()` from malb/lattice-estimator `53da598`, in faithful and
  `--corrected` modes, with JSON output and provenance.
- Portable to Windows (MSVC and MinGW-w64): a small platform layer for threads, timing and line
  input; 64-bit integers throughout where values can exceed 2^31.
- Floating-point evaluation made identical across compilers and CPUs: no fused multiply-add
  contraction, with explicit `fma()` only where the reference's own GSL build fuses.
- CMake build alongside the Makefile; CI on Linux, macOS and Windows.
- Validation data for LWE (main set and two held-out sets), NTRU and SIS, with checkers that
  need no SageMath.
