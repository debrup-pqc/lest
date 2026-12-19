# Validation against the reference

Every dataset here holds parameter sets and the outputs of the reference,
[malb/lattice-estimator](https://github.com/malb/lattice-estimator) at `53da598`, run unmodified
under SageMath 10.7. `make check-all` (or `python3 tools/check_all.py`) runs `lest` on all of them
and compares, with no Sage needed.

| directory | problem | sets | used during development | checker |
|---|---|---:|---|---|
| [`lwe/`](lwe/) | LWE, all ten attacks | 4,854 (500 for the expensive attacks) | yes | `tools/check.py`, `tools/check_estimate.py` |
| [`lwe-heldout-1/`](lwe-heldout-1/) | LWE, all ten attacks | 400 (80) | no: drawn after development | `tools/check.py --dataset validation/lwe-heldout-1` |
| [`lwe-heldout-2/`](lwe-heldout-2/) | LWE, all ten attacks | 400 (80) | no: drawn after the fixes from held-out 1 | `tools/check.py --dataset validation/lwe-heldout-2` |
| [`ntru-dev/`](ntru-dev/) | NTRU, five attacks | 126 | yes | `tools/check_ntru_sis.py ntru` |
| [`ntru-heldout/`](ntru-heldout/) | NTRU, five attacks | 80 | no | `tools/check_ntru_sis.py ntru --dataset validation/ntru-heldout` |
| [`sis-large-norm/`](sis-large-norm/) | SIS large_norm, MATZOV and ADPS16 | 62 | yes | `tools/check_ntru_sis.py sis` |
| `tests/data/sis_ref.jsonl` | SIS lattice attack, Euclidean and ℓ∞ | 32 | yes | `tools/check_sis.py` |

## What counts as agreement

- **Identical:** the same status (`ok`, `inf`, or `error` with the same exception type), the same
  integer attack parameters (block size, dimensions, guessing dimension, …), and every log2 cost
  within 1e-6 bits.
- **Close:** the same status and integers, a cost off by less than 0.05 bits. All close rows have
  one cause: a 30-bit constant in the reference's dual hybrid whose value depends on Sage's
  symbolic evaluation order ([`docs/faithfulness.md`](../docs/faithfulness.md), item 4). The
  largest is 0.028 bits.
- **Different:** anything else. `tools/check.py` lists three documented knife-edge rows as known
  differences (below); any other difference fails the check.

Rows where the reference has no value (it timed out, or failed for a reason outside the
estimator) are not compared. `tools/check.py --all` runs `lest` on them anyway.

## Main LWE dataset (`lwe/`)

4,854 parameter sets: 54 published schemes (Kyber, NTRU, the HE Standard, SEAL, TFHE, …), 2,400
FHE-like, 1,000 PQC-like and 1,400 TFHE-like, drawn by `scripts/gen_params.py` (seeded). The four
cheap attacks ran on every set; the six expensive ones on a stratified subset of 500 that contains
every published scheme. Reference limits: 120 s per cheap attack, 300 s per expensive one (120 s
for Arora-GB). Format: [`docs/dataset-format.md`](../docs/dataset-format.md).

| attack | rows with a reference value | identical | close | different |
|---|---:|---:|---:|---:|
| `usvp` | 4854 | 4854 | 0 | 0 |
| `rough_usvp` | 4854 | 4854 | 0 | 0 |
| `dual` | 4854 | 4854 | 0 | 0 |
| `bdd` | 4854 | 4854 | 0 | 0 |
| `dual_hybrid` | 500 | 491 | 9 | 0 |
| `rough_dual_hybrid` | 500 | 492 | 8 | 0 |
| `bdd_hybrid` | 408 | 407 | 0 | 1 |
| `bdd_mitm_hybrid` | 370 | 369 | 0 | 1 |
| `bkw` | 377 | 377 | 0 | 0 |
| `arora-gb` | 193 | 193 | 0 | 0 |

21,764 rows: 21,745 identical, 17 close, 2 different. The two differences are knife-edge rows
(below).

The reference timed out on 92 `bdd_hybrid`, 130 `bdd_mitm_hybrid`, 123 `bkw` and 256 `arora-gb`
rows of the subset (mostly n ≥ 2048 for `arora-gb`, n ≥ 8192 for the others); 51 more `arora-gb`
rows failed because of the dataset harness (a FLINT state left behind after a timeout) and carry
no reference value.

**Timed-out primal hybrids.** A fixed sample of 10 timed-out rows, chosen by `scripts/rerun_timeouts.py`
before anything was run (evenly spaced within each attack and n), was rerun on the reference with
a one-hour limit (`lwe/long_reference.jsonl`; `tools/check.py` picks these rows up). All 10
finished and all 10 are identical, covering n = 1146 to 32768. `lest` took 0.035–0.2 s per row, the
reference 105–957 s. The other timed-out rows remain unchecked.

**Whole estimates.** `tools/check_estimate.py` checks what `lest estimate` lists (which attacks
appear, which is cheapest) against the reference on every set where all attacks have a reference
value: 179 of 179 sets agree on `lwe/`, 42 of 42 on the held-out sets, and 480 of 480 and 58 of 58
in `--rough` mode.

## Held-out LWE sets

The main dataset was used while porting, and several fixes came from studying its mismatches, so
agreement on it could reflect tuning. Two further sets were therefore drawn later, each run on the
reference before `lest` saw it, with the code frozen before each draw.

Both come from `scripts/heldout.py` (seeds 20261003 and 20261004) and are deliberately unlike the
main set: dimensions 200–3000 that are not powers of two; moduli random odd, even composite or
powers of two; secrets binary, ternary, centered binomial (η 1–6), Gaussian (σ 0.9–8), uniform
ranges and unbalanced sparse ternary (down to sparse binary); errors Gaussian, centered binomial,
uniform and TUniform; and sample counts ∞, n, 2n or random in [n/2, 3n]. 400 sets each, all ten
attacks on the first 80. Reference limit 600 s (120 s for Arora-GB).

| | held-out 1 | held-out 2 |
|---|---:|---:|
| comparable rows | 2,042 | 2,055 |
| **identical, with the code frozen before the draw** | **2,031 (99.5%)** | **2,049 (99.7%)** |
| close | 4 | 2 |
| different | 7 | 4 |
| identical after the fixes they led to | 2,038 | 2,052 |
| different after the fixes | 0 | 1 |

Every difference had the same status as the reference; all were corner cases in tie-breaking,
overflow or numerical emulation, not in the attack formulas.

**Held-out 1, the 7 differences.**

1. `bdd`, held-0268: two block sizes gave totals two units apart in the last place of a 53-bit
   number, which a log2 value near 2^571 cannot resolve. Fixed by carrying the smaller term of a
   sum separately and using it to break ties.
2. `dual_hybrid` and `rough_dual_hybrid`, held-0071: every configuration is infeasible. Sage cannot
   decide `+Infinity <= +Infinity`, so the reference's search keeps its first point; `lest` kept
   the last. Fixed.
3. `arora-gb`, 4 sets with unbalanced sparse secrets and finite m: a repetition count above
   2^1024 overflowed a double, and the reference's guessing probability turned out to be an exact
   rational whose comparison with 0 decides whether `amplify()` returns infinity. Both modelled.

**Held-out 2, the 4 differences.**

1. `dual_hybrid` and `rough_dual_hybrid`, held-0026: emulating the 30-bit constant needs
   `cosh(2a)`, which overflows a double for a secret standard deviation above about 6. Already
   fixed before the comparison, from the faithful-versus-corrected study.
2. `bdd_mitm_hybrid`, held-0010: a previously unknown behaviour of the reference. Sage's `sqrt` of
   a Python int in [2^62, 2^63) drops a cofactor ([`docs/reference-defects.md`](../docs/reference-defects.md),
   item 4). Now reproduced in faithful mode.
3. `bdd_hybrid`, held-0041: a rounding-order difference (fixed), after which SciPy's bounded
   minimiser still leaves the reference's path at its eighth step: its parabolic-step test reacts
   to differences of about 3e-13 in log(rop), the floor of log-domain arithmetic. The estimates
   differ by 0.003 bits (2^271.726 against 2^271.729). This one remains (see knife-edge rows
   below).

The fixes left the main dataset and the first held-out set unchanged. The figures after the fixes
are no longer held-out evidence; the frozen-code figures are the ones to quote.

## Knife-edge rows

The primal hybrids choose the guessing dimension with SciPy's bounded minimiser, whose
parabolic-step test reacts to differences of about 3e-13 in the objective log(rop). lest keeps
costs as log2 values in doubles, which resolve about that much and no more, so on a few sets the
minimiser leaves the reference's path and settles on a neighbouring block size and guessing
dimension:

| dataset | set | attack | reference | lest | difference |
|---|---|---|---:|---:|---:|
| `lwe-heldout-2` | held-0041 | `bdd_hybrid` | 2^271.729 | 2^271.726 | 0.003 bits |
| `lwe` | fhe-01681 | `bdd_hybrid` | 2^95.831 | 2^95.833 | 0.0014 bits |
| `lwe` | tfhe-00610 | `bdd_mitm_hybrid` | 2^153.395 | 2^153.501 | 0.106 bits |

Which way such a row falls depends on rounding in the last bit, so it also depends on how the
arithmetic is compiled. lest is compiled without fused multiply-add contraction (the reference's
Python arithmetic has none), so every platform rounds the same way. Builds that let the compiler
contract (Clang's default on arm64) happen to match the reference on the two `lwe` rows, by the
same luck that can go the other way.

## NTRU (`ntru-dev/`, `ntru-heldout/`)

`scripts/gen_ntru_sis.py` runs the reference's five NTRU attacks (MATZOV, GSA, the defaults) on
`params.normalize()`, as `NTRU.estimate()` does: the six NTRU sets in the reference's `schemes.py`
plus 120 random sets (development, seed 30), and 80 random sets drawn at the same time but not
compared until the port was finished (held-out, seed 31). Random sets: n 64–1100, q around the
overstretched threshold n^2.484 / e^6 (40% above it), equal distributions in 55% of sets (where
`dsd` applies), sparse ternary secrets in 20%, all three NTRU types. Limit 600 s; nothing timed out.

| attack | development rows | identical | held-out rows | identical |
|---|---:|---:|---:|---:|
| `usvp` | 126 | 126 | 80 | 80 |
| `dsd` | 126 | 126 | 80 | 80 |
| `bdd` | 126 | 126 | 80 | 80 |
| `bdd_hybrid` | 126 | 126 | 80 | 80 |
| `bdd_mitm_hybrid` | 126 | 126 | 80 | 80 |

`dsd`'s real-valued block size must agree within 1e-9 relative. The rows include 75 `dsd` errors
(unequal distributions), 50 infinite `dsd` costs and 8 hybrid errors. One fix came from the
development set; the held-out set agreed on first comparison.

## SIS

- **Lattice attack** (`tests/data/sis_ref.jsonl`, from `tests/gen_sis_ref.py`): Euclidean and ℓ∞
  instances, including the reference's own errors. 64 of 64 rows identical.
- **large_norm** (`sis-large-norm/`, seed 32): the two Euclidean SIS sets in `schemes.py` and 60
  random instances (n 32–1024, m up to 4n, q a power of two or odd up to 20,000, bound q·[1.02, 6]),
  under MATZOV and ADPS16. 124 of 124 rows identical (74 finite costs from 2^11.7 to 2^219, 50
  infinite).

## Regenerating the data

Needs SageMath and the reference checkout (`sh tools/fetch_reference.sh`); see
[`scripts/README.md`](../scripts/README.md).
