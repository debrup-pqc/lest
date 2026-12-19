# Benchmarks

lest against the reference, malb/lattice-estimator at `53da598` under SageMath 10.7, on an Apple
M4. Where the reference spends its time, and why a port can be this much faster, is in
[`reference-profile/`](reference-profile/README.md).

Summary: a whole `LWE.estimate()` takes 690–1,000 times less time than the reference with its
debug logging made lazy (the fairest baseline). On the FHE-size sets (n = 4096 to 16384) lest needs
0.5–9 s, while the reference needs more than 12 to 30 minutes. Peak memory is 1.3–7.9 MB against the reference's 300–460 MB.

## Time

`scripts/benchmark.py`; raw rows in [`time/results.jsonl`](time/results.jsonl), environment in [`time/meta.json`](time/meta.json).

- Machine: Apple M4 (4 performance + 6 efficiency cores), macOS 15.7, SageMath 10.7.
- Reference: malb/lattice-estimator 53da598, in two variants: as is, and "lazy" (the two
  debug-log calls in `util.py` guarded, as upstream's reverted commit bb810ff did; output checked
  identical). The lazy variant only differs for the five attacks with heavy search loops; for the
  others the as-is time is used for both.
- lest: version 0.3.0; later changes do not affect timing-relevant code.
- Protocol: one run at a time, each reference run in a fresh Sage process timed around the attack
  call (Sage start-up excluded); attacks under 20 s run 3 times, best kept; slower ones once;
  limit 600 s (a hard kill at 720 s backs it up). lest: 20 runs per (set, attack), median.

### Whole `LWE.estimate()` per parameter set

Sum over the eight attacks of `LWE.estimate()` (`rough_*` excluded).

| set | n | reference | reference, lazy logging | lest | ratio to lazy |
|---|---:|---:|---:|---:|---:|
| Kyber512 | 512 | 27.4 s | 15.7 s | 0.023 s | 690x |
| Kyber1024 | 1024 | 76.1 s | 42.5 s | 0.060 s | 710x |
| TFHE630 | 630 | 54.5 s | 27.7 s | 0.038 s | 720x |
| HE Std v1.1, 1024, ternary | 1024 | 64.3 s | 38.7 s | 0.039 s | 1000x |
| HElib120_4096 | 4096 | > 748 s | > 740 s | 0.51 s | > 1450x |
| HE Std v2, 8192, ternary | 8192 | > 994 s | > 955 s | 2.05 s | > 460x |
| HE Std v2, 16384, ternary | 16384 | > 1811 s | > 1751 s | 8.83 s | > 190x |

For the last three sets the reference did not finish every attack within 600 s (`arora-gb` on all
three, `bdd_mitm_hybrid` at n = 16384); each such attack is counted as 600 s, so those reference
times and ratios are lower bounds. The lest times for those sets include `arora-gb`, which there
runs into its own work budget (about 0.4–8.6 s) and reports an error, so the comparison is not
like for like on that attack. Without `arora-gb` lest needs 0.06 s, 0.12 s and 0.23 s.

### Per attack (ratio to the lazy reference, 7 sets)

| attack | reference time range | lest median range | ratio range |
|---|---|---|---|
| usvp, rough_usvp | 0.03–0.06 s | 3–5 µs | 10,000–19,000x |
| dual | 0.05–0.06 s | ~10 µs | 5,300–6,000x |
| bdd | 0.23–4.8 s | 0.2–3.3 ms | 790–1,450x |
| dual_hybrid, rough_dual_hybrid | 0.7–7.1 s | 0.04–0.5 ms | 13,000–19,000x |
| bdd_hybrid | 4.0–88 s | 7–49 ms | 490–1,800x |
| bdd_mitm_hybrid | 6.2–191 s | 13–64 ms | 470–3,000x |
| bkw | 2.4–456 s | 0.5–40 ms | 3,100–13,000x |
| arora-gb | 0.04–0.3 s where the reference finished | 1.6–4.7 ms | 27–65x |

Every row where the reference finished gives the same result in lest (status, attack
parameters, costs within 1e-6 bits); the 4 rows marked different in `results.jsonl` are the
reference's timeouts.

### Caveats

- Single runs for every reference attack over 20 s. The lazy variant came out slower than the
  as-is one in two such rows (HElib120_4096 `bdd_hybrid`, 15.8 s against 20.5 s; HE Std v2 8192
  `bkw`, 95.5 s against 114.2 s), although it does strictly less work, which puts run-to-run
  variation at up to about 30%. Ratios are quoted to two significant figures for that reason.
- The machine was not idle throughout: short reference reproductions, held-out checks
  (2 processes, seconds each) and, for about 20 minutes, the single-threaded security-curve sweep
  ran alongside; the sweep overlapped the reference runs on the HE Std v2 8192 and 16384 sets. lest timings are medians of 20 and are not affected in a way that
  matters at this scale; some reference timings on those two sets may be slightly high.
- The reference was interrupted twice (a stuck `arora-gb`, and a hard kill that did not reach
  the Python process under the `sage` wrapper) and resumed; the affected rows were re-run.
- The speedup is not uniform: lest's advantage is smallest on `bdd` and the primal hybrids,
  which spend their time in an O(d) product of incomplete-beta values per block size; that is
  also where further optimisation would pay off.

## Memory

`scripts/memory.py`; raw rows in [`memory/results.jsonl`](memory/results.jsonl). Peak resident set size of one whole estimate
(`/usr/bin/time -l`, macOS, Apple M4), the reference in a fresh Sage process
(SageMath 10.7, malb/lattice-estimator 53da598), lest 0.3.0.

| problem | set | reference | lest |
|---|---|---:|---:|
| — | Sage importing the estimator, nothing else | 299 MB | — |
| LWE | Kyber512 | 339 MB | 1.9 MB |
| LWE | Kyber1024 | 420 MB | 2.5 MB |
| LWE | TFHE630 | 398 MB | 2.0 MB |
| LWE | HE Std v1.1, n = 1024, ternary | 450 MB | 1.9 MB |
| LWE | HElib120, n = 4096 | not run | 3.8 MB |
| LWE | HE Std v2, n = 8192, ternary | not run | 5.7 MB |
| LWE | HE Std v2, n = 16384, ternary | not run | 7.9 MB |
| LWE | HE Std v2, n = 32768, ternary | not run | 6.6 MB |
| NTRU | NTRUHRSS701 | 459 MB | 2.1 MB |
| NTRU | Falcon512 (circulant) | 417 MB | 1.8 MB |
| SIS | Dilithium2 MSIS (ℓ∞) | 308 MB | 1.3 MB |
| SIS | large_norm example (n = 150, q = 257, m = 300, ν = 420) | 298 MB | 1.3 MB |

LWE rows are `LWE.estimate()` with all attacks, NTRU rows `NTRU.estimate()`, SIS rows
`SIS.estimate()`. The reference was not run on the sets above n = 1024, where it does not finish
every attack in 600 s (see Time above).

- The reference needs about 300 MB before estimating anything (Sage and the estimator's
  imports); an estimate adds up to 160 MB on these sets.
- lest stays under 8 MB on every set, including n = 2^15: it holds costs as doubles and keeps
  only per-search caches (the largest is the primal hybrid's cost per guessing dimension, O(n)).
  On the large sets most of it is Arora-GB's exact Hilbert-series arithmetic, which runs into its
  work budget there: at n = 16384 the estimate peaks at 7.6 MB, and at 1.2 MB without Arora-GB.

The wall times in `memory/results.jsonl` were taken while eight reference processes ran
alongside and include Sage start-up, so they are not a timing benchmark.
