# How lest stays faithful to the reference

Costs are kept as log2 values in doubles, so nothing overflows where the reference uses
arbitrary-precision numbers. Matching the reference exactly also meant reproducing its
numerical quirks rather than computing the mathematically cleaner value. Item 4 could only be
reproduced in part:

1. **Search order.** `local_minimum` is ported line by line; the order in which block sizes are
   visited decides which one is reported.
2. **Coarse rounding in `prob.amplify`.** The reference picks a working precision of
   `2·ceil(|log2 p|)` bits, which is only just enough to tell `1 − p²` from 1. For the dual
   attack this quantises the number of samples to a few values (the true value can be off by
   tens of percent) and shows up in `mem`. `src/prob.c` reproduces the rounding.
3. **NaN from GSL's Beta CDF.** The Babai success probability uses GSL's `gsl_cdf_beta_P`, whose
   continued fraction gives up after 512 iterations and returns NaN for large dimensions. The
   reference then treats that block size as infeasible. This is why the reference reports the
   BDD attack on the n = 131072 HE-standard set as infinite although block size 317
   gives 2^127.9 when evaluated on its own. `src/num.c` ports GSL's routine operation for operation
   (`tests/test_beta_cdf.c` checks 7440 points, including 85 NaN cases).

4. **A constant in the dual hybrid that is lost to cancellation.** `MATZOV.cost` computes
   `exp(8a·exp(-2a)·tanh(a)).n(30)` with `a = pi^2·stddev^2` of the secret. Sage rewrites
   `exp(-2a)` as `cosh(2a) - sinh(2a)` and evaluates it in 30-bit arithmetic. For a secret
   standard deviation above about 0.75 (ternary, wider binomials, Gaussians) the two terms round
   to the same number and the constant becomes exactly 1; that case is reproduced exactly, as is
   the binary secret. Between about 0.65 and 0.75 only a few bits survive and the value depends
   on the order in which Sage's symbolic engine multiplies four factors, which we could not pin
   down. `src/matzov.c` follows the same steps in 30-bit arithmetic and agrees with Sage on 336
   of 430 tested standard deviations; for the rest it is off in the last bits. The only
   affected distribution in the dataset is standard deviation sqrt(1/2) (centered binomial with
   eta = 1, and NTRU-HPS-2048-509), where the reference has 1.0014659 and we get 1.0019550 (the
   true value is 1.0020438). This shifts `guess` by up to 0.028 bits; block size and the other
   integers still agree.
5. **Exact ties.** With the Core-SVP model, `rop = red + guess` often equals `red` to the last
   bit, and the dual hybrid's searches continue or stop on such ties. For zeta = 0 the reference
   adds in 53-bit arithmetic (a small `guess` is absorbed); for zeta > 0 the sum is a symbolic
   expression that Sage compares exactly. `le_cost` carries the small term separately
   (`rop_low`) so that both behaviours are reproduced.

6. **The search over the guessing dimension.** The primal hybrids pick zeta with SciPy's
   `minimize_scalar(method="bounded")`, then look at 7 neighbours. `src/primal.c` ports that
   routine statement for statement, so the same zeta values are tried.

7. **Coded-BKW mixes exact and floating-point arithmetic.** Inside the root search for the number
   of test coordinates the reference works with 53-bit reals; everywhere else its arguments are
   integers, the code-length formula stays symbolic and Sage takes the floor of the exact value
   (which is where the reference spends its time). `src/bkw.c` does the same: floating point in
   the root search (ports of SciPy's `brentq` and `fminbound`, driven as Sage's `find_root`
   drives them) and exact integer arithmetic for the code lengths when q is a power of two. It
   also reproduces the cases where the reference fails: `float(sigma/q)` overflowing for
   q >= 2^1024, sample amplification for an error distribution with non-zero mean, and
   `ceil(log(q, 2))` being undecidable in 256 bits for a q extremely close to a power of two
   (the SEAL moduli).

8. **Exact Hilbert series for Arora-GB.** The degree of regularity is the index of the first
   negative coefficient of `(1 - z^d)^m (1 - z^d')^n / (1 - z)^n`. The reference expands the
   series over QQ with FLINT. `src/gb.c` gets the same integers from a short linear recurrence
   (from the logarithmic derivative) with its own big-integer arithmetic, and skips the
   expansion where the answer is forced (no negative term possible, or m larger than the
   coefficient it is subtracted from). `tests/test_gb.c` checks 400 cases against the reference.

   The series is exact; the equation count is not. `le_gb_dreg` takes it as a double, while the
   reference's is an exact integer that can run past 2^53: for an instance with unboundedly many
   samples it is the floor of a 256-bit real, and we have seen counts near 2^60 in
   `validation/lwe/` (`fhe-00738`). The first negative coefficient is the same unless a
   coefficient of the rest of the series falls within one unit in the last place of the count --
   a few hundred, next to numbers of that size -- of it; `le_gb_dreg(100, 15, binomial(114, 15) + 1, 0)`
   is such a case, and returns 16 where the exact count gives 15. No row of any dataset is
   affected, and the agreement of `tests/test_gb.c` is evidence for the shapes that occur, but
   this is the one place where lest's Arora-GB arithmetic is not exact end to end. Fixing it
   means carrying the sample count at the precision the reference computes it with, not just
   the series.

9. **Sage's `sqrt` of a large Python int.** The MITM primal hybrid takes `sqrt` of the search
   space, a Python int. For values in [2^62, 2^63) Sage passes it to pynac as a C `long`, whose
   simplification to c·√d drops the cofactor left after trial division by the first 2000 primes
   (`sqrt(6910727434906451760)` becomes `12*sqrt(1195)`). `src/primal.c` reproduces it
   (`tests/test_sage_sqrt.c`: 412 values, 240 of them affected).
10. **Rounding order in the primal hybrids.** The reference rounds `bkz + svp` at its own scale
   and then multiplies by the repetitions; `le_cost_set_sum` is applied in the same order.

11. **Floating-point evaluation.** lest is compiled without fused multiply-add contraction, as
   Python evaluates each operation separately; this also makes every platform round the same
   way. The one place where the reference's arithmetic is fused is its GSL build (clang, arm64),
   whose Beta CDF continued fraction converges or gives up (NaN) depending on it; `src/num.c`
   writes those operations as explicit `fma()` calls. Without them, all 85 NaN cases of
   `tests/test_beta_cdf.c` are lost.

Items 2, 3, 4 and 9, and the 2048-bit cap in `prob.amplify`, are defects of the reference that
change estimates; [`reference-defects.md`](reference-defects.md) describes them and
[`studies/corrected-vs-faithful/`](../studies/corrected-vs-faithful/README.md) measures what they
change. `--corrected` replaces them with accurate computation.

One issue is in the dataset harness, not the reference: 15 `log2_*` values above 2^1024 in
`validation/lwe/` were written as `Infinity` because of a float overflow during serialisation.
`tools/check.py` skips those fields; `scripts/common.py` is fixed for future runs.
