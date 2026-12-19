# Changelog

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
