# Changelog

## Unreleased

Input validation and memory safety. No estimate changes: every comparison with the reference
data gives the same answers as 0.4.0, row for row.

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
