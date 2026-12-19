# Known defects in the reference estimator

Numerical defects in [malb/lattice-estimator](https://github.com/malb/lattice-estimator) found
while porting it, each reproduced against the commit `lest` tracks (`53da598`, 2026-08-19). Faithful
mode reproduces all of them, because its purpose is to give the reference's answers;
`--corrected` replaces items 1–5 with accurate computation and keeps everything else (models,
searches, cost formulas) unchanged. What they change across our datasets is measured in
[`studies/corrected-vs-faithful/`](../studies/corrected-vs-faithful/README.md): for standard
parameter sets the security level moves by less than a third of a bit, with two exceptions
(items 2 and 4).

Each item has a reproduction script in [`repro/`](repro/), which needs SageMath and a checkout of
the reference (`sh tools/fetch_reference.sh`):

```sh
PYTHONPATH=reference/lattice-estimator sage -python docs/repro/<script>.py
```

| # | defect | effect |
|---|---|---|
| 1 | [`prob.amplify` precision](#1-probamplify-works-at-too-low-a-precision) | sample counts and `mem` off by up to ~20% (dual, coded-BKW) |
| 2 | [NaN from GSL's Beta CDF](#2-probbabai-nan-from-gsls-beta-cdf-makes-feasible-block-sizes-infeasible) | `primal_bdd` on the HE Standard n = 2^17 set is infinite; that set's level is overstated across 128 bits |
| 3 | [30-bit constant in `MATZOV.cost`](#3-matzovcost-a-30-bit-constant-lost-to-cancellation) | up to 8e-4 bits per guessed coordinate |
| 4 | [Sage `sqrt` of large ints](#4-sages-sqrt-of-a-python-int-in-262-263-drops-a-cofactor) | MITM hybrid security understated by up to 5 bits on our sets |
| 5 | [`ceil(log(q, 2))` for SEAL moduli](#5-codedbkwb-ceillogq-2-undecidable-for-the-seal-moduli-issue-57) | coded-BKW raises for q within ~2^−350 of a power of two |
| 6 | [eager debug-log formatting](#6-performance-eager-formatting-of-debug-logs) | performance only: 1.1–2.9x on the search attacks, identical output |

## 1. `prob.amplify` works at too low a precision


`amplify(target, p, majority=True)` returns `ceil(2·log(2 − 2·target) / log(1 − 4·eps²))` with
`eps = p/2`, evaluated in `RealField(prec)` with `prec = max(53, 2·ceil(|log2 p|), …)`. When `p`
is small, `4·eps² = p²` is about `2^(−2·|log2 p|)`, so at that precision `1 − p²` keeps only the
one or two leading bits of `p²`. The result is quantised to a few values per binade.
`amplify_sigma` (the distinguisher in `LWE.dual`, and `M` in coded-BKW) goes through this path.

[`repro_amplify.py`](repro/repro_amplify.py) compares `amplify_sigma` with the same formula at 4096 bits:

```
 s = sigma/q  amplify_sigma          exact   ratio
      2.0000   6.433399e+11   6.433425e+11   1.000
      2.5000   7.517092e+17   8.874335e+17   0.847
      2.9321   2.364673e+24   2.254720e+24   1.049
      3.3000   4.959078e+30   4.069569e+30   1.219
      3.7000   1.663991e+38   1.778509e+38   0.936
      4.2000   1.143486e+49   1.068142e+49   1.071
```

Seen in practice in `LWE.dual`: for one TFHE-like set the distinguisher needs 2^80.97 samples
where exact arithmetic gives 2^80.90, which moves `mem` from 2^90.16823 to 2^90.16834; `rop` is
dominated by lattice reduction and barely changes. We have not measured the effect on
coded-BKW's `rop`.

**Fix** (what `--corrected` does, or an equivalent): use `log1p` for the denominator in double precision, which is exact enough
for any `p` (`ceil(2·log(2 − 2·target) / log1p(−p²))`, switching to `−p²` once `p² < 2^−1000`);
or raise the precision to `prec = 4·ceil(|log2 p|) + 53`.

## 2. `prob.babai`: NaN from GSL's Beta CDF makes feasible block sizes infeasible


`prob.babai` computes `1 − T.cum_distribution_function(1 − r/denom)` with
`T = RealDistribution("beta", ((k−1)/2, 1/2))`, i.e. GSL's `gsl_cdf_beta_P`. GSL's continued
fraction gives up after 512 iterations and returns NaN, which happens for large `a`; one NaN
factor makes the product NaN, and `PrimalHybrid.cost` then returns `Cost(rop=oo)` for that block
size. Because `local_minimum` starts at the top of the range, an early NaN can steer the whole
search. [`repro_gsl_nan.py`](repro/repro_gsl_nan.py):

```
Beta(131191.5, 1/2).cdf(0.999150818946324) = 2.1026562247190612e-50
Beta(131191.5, 1/2).cdf(0.999181805357265) = nan
Beta(131191.5, 1/2).cdf(0.999196871940651) = 9.137763822156071e-48
317 eta 332 babai_probability 1.0
318 eta 1 babai_probability NaN
320 eta 1 babai_probability 1.0
primal_bdd:  rop: ≈2^inf, tag: bdd
```

For `schemes.HESv2_131072_128_ternary`, `LWE.primal_bdd` reports infinity although block size
317 on its own costs about 2^127.9. (Separately, `eta 1` for block sizes 318 and 320 looks
suspicious: `svp_dimension_gsa` scans only the last 1754 indices for d > 4096 and falls through
to `return 2`. We have not looked into it further.)

**Fix** (what `--corrected` does, or an equivalent): the factor needed is the upper tail, `1 − I_x(a, 1/2) = I_{1−x}(1/2, a)`,
which converges quickly and is accurate when it is tiny: `scipy.special.betainc(0.5, a, r/denom)`
(or `gsl_cdf_beta_Q`). At minimum, treat a NaN factor as an error rather than as "infeasible".

## 3. `MATZOV.cost`: a 30-bit constant lost to cancellation


With `a = pi**2 * Xs.stddev**2` symbolic, Sage rewrites `exp(−2a)` as `cosh(2a) − sinh(2a)` and
`.n(30)` evaluates the tree in 30-bit arithmetic, where the two terms cancel. [`repro_matzov_const.py`](repro/repro_matzov_const.py):

```
binary     stddev=0.5000  .n(30) = 1.1501985043   true = 1.1501987095   per guessed coordinate: +2.57e-07 bits
CBD eta=1  stddev=0.7071  .n(30) = 1.0014659166   true = 1.0020438241   per guessed coordinate: +8.32e-04 bits
ternary    stddev=0.8165  .n(30) = 1.0000000000   true = 1.0001014454   per guessed coordinate: +1.46e-04 bits
CBD eta=2  stddev=1.0000  .n(30) = 1.0000000000   true = 1.0000002112   per guessed coordinate: +3.05e-07 bits
```

The effect on `T_guess` is the per-coordinate figure times `zeta` (typically 10–60), so at most
a few hundredths of a bit; small, but the value for standard deviations between about 0.65 and
0.75 also depends on the order in which Sage multiplies the factors. The `.n(30)` also drops
the rest of `T_guess` (and `rop`) to 30-bit precision.

**Fix** (what `--corrected` does, or an equivalent): compute it numerically, e.g.
`a = float(pi**2) * float(params.Xs.stddev)**2; tmp_a = math.exp(8*a*math.exp(-2*a)*math.tanh(a))`.

## 4. Sage's `sqrt` of a Python int in [2^62, 2^63) drops a cofactor

The MITM primal hybrid takes `sqrt(search_space)` of a Python integer. Sage evaluates `sqrt` of a
Python int in [2^62, 2^63) through pynac as a C `long`, and pynac's `rational_power_parts()`
simplifies it to c·√d using trial division by the first 2,000 primes but, for C longs only,
drops the cofactor that trial division leaves: `sqrt(6910727434906451760)` becomes `12*sqrt(1195)`,
about 415 instead of 2.6·10^9. Whenever the search space lands in that window, the MITM attack's
guessing cost is underestimated by up to about 31 bits. On held-out set 2, `held-0081` is 2^60.20
in the reference and 2^65.17 with the true square root; the MITM attack is the cheapest one there,
so the reference understates the security level by 5 bits.

`lest` reproduces the pynac behaviour in faithful mode (`tests/test_sage_sqrt.c`: 412 integers,
240 of them affected) and uses the true square root in corrected mode.

**Fix:** `isqrt` or a float square root of the integer, e.g. `sqrt(RR(search_space))`.

## 5. `CodedBKW.b`: `ceil(log(q, 2))` undecidable for the SEAL moduli (issue #57)

The `ValueError: cannot compute ceil(log(q)/log(2)) using 256 bits of precision` comes from
`CodedBKW.b`: `b_max = 3 * ceil(log(params.q, 2))`. The SEAL moduli are products of primes
just below a power of two, e.g. SEAL20_8192 has `q = 2^383 − 2^33 + 1`, so `log2 q` is within
about 2^−350 of an integer and Sage's interval evaluation cannot decide the ceiling in 256
bits. Exact powers of two and other moduli are fine. Since `q` is an integer,
`b_max = 3 * (q - 1).bit_length()` gives the same value exactly (for q ≥ 2) without any
floating point. [`repro_ceil_log.py`](repro/repro_ceil_log.py) shows the failure for `2^383 − 2^33 + 1` and success for
`2^64 − 1` and `2^383`.

(`ceil(log2 q) = (q − 1).bit_length()` for integers q ≥ 2: the smallest k with 2^k ≥ q. Checked
exhaustively for q < 5000, at 2^k − 1, 2^k, 2^k + 1 for k < 400, and on 20,000 random q up to
2^1200.)

## 6. Performance: eager formatting of debug logs


`local_minimum_base.update` and `early_abort_range.update` build
`f"({self._last_x}, {repr(res)})"` on every call even when the logger is off. #198 fixed this
(commit bb810ff, passing `"(%s, %r)", x, res` to `Logging.log`) together with a numpy change to
the primal hybrid; the whole PR was reverted the same day (d038b39), so the logging part went
too. Measured on the current code, guarding the two calls changes no output and gives
(single runs each, fresh process, Apple M4):

| set | attack | before | after | speedup |
|---|---|---:|---:|---:|
| Kyber512 | bdd_mitm_hybrid | 66.1 s | 23.2 s | 2.85x |
| Kyber1024 | bdd_mitm_hybrid | 191.8 s | 73.9 s | 2.60x |
| TFHE630 | bdd_mitm_hybrid | 175.8 s | 60.7 s | 2.90x |
| Kyber512 | dual_hybrid | 12.1 s | 9.8 s | 1.23x |
| TFHE630 | bdd_hybrid | 40.7 s | 31.3 s | 1.30x |

(full table: [`benchmarks/reference-profile/exp_lazy_logging.json`](../benchmarks/reference-profile/exp_lazy_logging.json); BKW does not benefit). Re-applying
bb810ff on its own would recover this.
