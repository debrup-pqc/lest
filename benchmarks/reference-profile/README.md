# Where the reference estimator spends its time

Reference: malb/lattice-estimator @ `53da598` (2026-08-19), SageMath 10.7, Python 3.13, Apple M4.
All numbers come from `summary.json` and `exp_lazy_logging.json` in this directory and from the
profiles written by `scripts/profile_attacks.py` (not committed). Dataset timings were taken with 8–9 workers
running at once, so single-process times are somewhat lower; profile timings include cProfile overhead.

## 1. Headline findings

1. **The cheap attacks really are cheap; the hybrid/search attacks dominate.** `usvp`, `dual` and
   `rough_usvp` take ~0.1–0.2 s on every set; `bdd` takes 1–60 s, growing roughly linearly in `n`.
   `bdd_hybrid`, `bdd_mitm_hybrid`, `bkw` and `arora-gb` take minutes and hit the 300 s / 120 s
   limit on 20–50 % of the expensive subset. A full `LWE.estimate()` takes 38 s (Kyber512),
   130 s (Kyber1024), 93 s (TFHE630), and over 40 min for FHE-size sets (n = 4096 / 16384).
2. **A large slice of hybrid time is not computing anything.** `Cost.value_str` (string formatting
   for debug logs that are never emitted) is the #1 self-time function in `bdd_hybrid` and
   `bdd_mitm_hybrid` (e.g. 57 s of 176 s for FHE n=4096 `bdd_hybrid`; 35 s of 66 s for TFHE630
   `bdd_mitm_hybrid`). Guarding the two log calls in `estimator/util.py` with `isEnabledFor()`
   speeds `bdd_mitm_hybrid` up **2.6–2.9×** and the other search attacks 1.1–1.3×, with identical
   output (`exp_lazy_logging.json`).
3. **The remaining hot spots are a few small numerical kernels, called hundreds of thousands of times:**
   - primal hybrids: `simulator.GSA`, `prob.amplify`, `prob.babai`, `svp_gaussian_heuristic_gsa`, Sage `log`/`sqrt`;
   - dual hybrid: `lwe_dual.cost` / `Nf` / `Hf`, `reduction.d4f`, `_delta`, and `copy` of `Cost` objects;
   - BKW: `lwe_bkw.N` → Sage symbolic `floor/ceil` + `log` (1.16 M calls each for FHE n=4096; ~98 % of its time);
   - Arora-GB: power-series arithmetic in `gb.gb_cost` (FLINT polynomial multiply), whose runtime grows
     ~4–5× per doubling of `n` (12.7 s → 98 s → 423 s → 2240 s for n = 512 … 4096) and always returns ∞ there.
   All of these are scalar floating-point formulas that would be cheap in C; their cost here is
   Sage-object overhead.
4. **Many calls are repeated with identical arguments** (counted over all profiled runs):
   `ReductionCost._delta` 92.7 % redundant (47.8 k calls, 3.5 k distinct), `ADPS16.__call__` 73 %,
   `prob.amplify` 79 %, `MATZOV.__call__` 43 %, `PrimalHybrid.babai_cost` 35 %. Memoisation alone
   would remove much of that work.
5. **The expensive attacks matter for the answer.** On the 500-set subset, the minimum over the
   cheap attacks (`usvp`, `bdd`, `dual`) is more than 1 bit above the full minimum on **208 sets**
   (median gap 0.1 bit, p90 9.9 bit, max 110 bit). The winners are `dual_hybrid` (160) and
   `bdd_mitm_hybrid` (43), mostly binary / ternary / sparse-ternary secrets; the 40+ bit gaps are all
   sparse-ternary sets won by `bdd_mitm_hybrid`. A fast implementation cannot skip the hybrids.

## 2. Runtime per attack (reference dataset)

| attack | sets | ok | inf | error | timeout | median s | p90 s | max s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| usvp | 4854 | 4854 | – | – | – | 0.11 | 0.14 | 0.51 |
| rough_usvp | 4854 | 4854 | – | – | – | 0.09 | 0.10 | 0.43 |
| dual | 4854 | 4853 | 1 | – | – | 0.18 | 0.21 | 0.26 |
| bdd | 4854 | 4853 | 1 | – | – | 1.7 | 17.6 | 59 |
| dual_hybrid | 500 | 500 | – | – | – | 9.1 | 23 | 61 |
| rough_dual_hybrid | 500 | 500 | – | – | – | 4.0 | 15 | 47 |
| bdd_hybrid | 500 | 403 | – | – | 97 | 71 | 300 | 940* |
| bdd_mitm_hybrid | 500 | 365 | – | – | 135 | 158 | 300 | 300 |
| bkw | 500 | 335 | 28 | 15 | 122 | 25 | 300 | 3921* |
| arora-gb (120 s limit) | 500 | 16 | 177 | 51 | 256 | 120 | 121 | 139 |

\* The wall-clock alarm cannot interrupt some Sage/FLINT C code, so a few runs overshoot the limit
(18 `bkw` runs, 1 `bdd_hybrid`, and 9 `arora-gb` runs by 5–19 s). No `memout` occurred.

Scaling with `n` (FHE family, median s): `bdd` 1.6 → 3.4 → 4.6 → 9.3 → 16 → 31 for n = 1024 … 32768;
`bdd_hybrid` 50 → 73 → 106 → 179 → timeout → timeout; `bkw` 15 → 36 → 153 → timeout from n = 8192;
`dual_hybrid` stays flat at 5–8 s.

## 3. The reference dataset (`validation/lwe/`)

- `params.jsonl`: 4854 sets — 54 anchors (published schemes: Kyber, NTRU, HE standard, SEAL, TFHE, …),
  2400 FHE-like, 1000 PQC-like, 1400 TFHE-like; seeded and reproducible (`scripts/gen_params.py`).
- `results_cheap.jsonl`: `usvp`, `bdd`, `dual`, `rough_usvp` on all 4854 sets (19 416 rows, complete).
- `results_expensive.jsonl`: the six expensive attacks on a stratified 500-set subset that contains
  every anchor (3000 rows, complete).
- Security (min over default-model attacks computed): median 124.9 bit (FHE), 195.6 (PQC),
  133.6 (TFHE), 123.5 (anchors); range 48–455 bit. `rough_usvp` is 12–200 bit (median 28) below `usvp`.

## 4. Caveats for using the dataset as ground truth

- **Timeouts make some "full estimate" minima incomplete.** 304 of the 500 subset sets have at least
  one timed-out attack (mostly `bdd_mitm_hybrid`, `bdd_hybrid`, `bkw` at large `n`, and `arora-gb`
  almost everywhere). Compare per attack on `status == "ok"` rows, not on the overall minimum.
- **Errors:** the 15 `bkw` errors come from the reference (overflow / `ceil(log(...))` /
  "Amplifying for mu != 0 not implemented"), except one `SystemError` at exactly 300 s, which is
  a timeout. The 51 `arora-gb` errors (`RuntimeError: FLINT exception`) do **not**: they are a
  harness artefact. After a timeout had interrupted FLINT inside a worker, every later
  `arora-gb` task in that worker failed at once (all 51 took under 25 s, most 0.0 s, while sets
  of the same shape timed out in other workers). Treat those rows as having no reference value.
- 10 `arora-gb` rows have `status: "ok"` but `log2_rop` = ∞ (the cost compared unequal to `oo` but
  its log is infinite); treat them as `inf`.
- 15 `log2_*` values (4 in the cheap tier, 11 in the expensive tier) are `Infinity` although the
  true value is finite: the harness overflowed a float when serialising quantities above 2^1024
  (e.g. `mem` of `dual` on `pqc-00092` is 2^1095.2). `scripts/common.py` is fixed, the stored rows
  are not regenerated; `"oo"` (a string) remains the marker for a genuinely infinite cost.
- The expensive tier ran across several resumed sessions (1–2 Oct). Pool workers occasionally died
  (a stray `AlarmInterrupt` in the timeout handler, and once a FLINT `SIGABRT` after an interrupted
  multiply), which stalled the pool. `build_dataset.py` now catches the stray alarm; the last 4 tasks
  (`arora-gb`) were rerun and all timed out normally.

## 5. What this meant for the design of lest

1. Port the scalar kernels first (`GSA`, `amplify`, `babai`, the MATZOV dual-hybrid cost, `d4f`/`_delta`,
   BKW `N`) as plain `double` code with `log2` arithmetic; these cover nearly all non-logging time.
2. Never format debug strings in the search loops; memoise `_delta`, reduction cost calls and `amplify`.
3. The searches (`local_minimum`, `early_abort_range`) are the outer structure of every hybrid; keep their
   exact iteration order so results match the reference to the bit.
4. Arora-GB needs a different method for the power-series coefficient search (or an early "∞" cut-off):
   it is the slowest attack and almost never the cheapest.
5. Validate with: every `ok` row of `results_cheap.jsonl` and `results_expensive.jsonl`, comparing
   `log2_rop` and the chosen parameters (`beta`, `d`, `zeta`, …) per attack.
