# lest

[![ci](../../actions/workflows/ci.yml/badge.svg)](../../actions/workflows/ci.yml)
[![licence: LGPL v3+](https://img.shields.io/badge/licence-LGPL%20v3%2B-blue.svg)](COPYING.LESSER)

**lest** is a standalone C implementation of the LWE, NTRU and SIS attack estimates of the
[lattice estimator](https://github.com/malb/lattice-estimator), built to give *the same answers*
as the reference, hundreds to thousands of times faster, with no SageMath dependency.

- **Faithful.** Every attack is ported from the reference's code, including its search orders and
  numerical quirks. On 21,764 attack runs over 4,854 LWE parameter sets, lest reproduces the
  reference's status, attack parameters and costs to within 10⁻⁶ bits on all but 19 (17 within
  0.03 bits, 2 knife-edge cases). The code agreed on 99.5% and 99.7% of rows of two held-out sets
  drawn after development, and on every row of the NTRU and SIS sets ([validation](validation/README.md)).
- **Fast.** A whole `LWE.estimate()` takes 0.02–0.06 s for Kyber-size parameters instead of
  16–76 s, and seconds for FHE-size sets where the reference needs over 12 minutes
  ([benchmarks](benchmarks/README.md)).
- **Small.** C11, libm and the platform's threads. No Sage, Python or other libraries; under 8 MB of
  memory per estimate.
- **Corrected mode.** `--corrected` keeps the reference's models and searches but replaces the
  numerical defects found while porting with accurate computation
  ([known defects](docs/reference-defects.md)).

lest tracks malb/lattice-estimator at commit
[`53da598`](https://github.com/malb/lattice-estimator/tree/53da5982597709ba0fdf94ea37a84d822310fd84)
(2026-08-19).

## Build

```sh
make                # builds build/lest
make check-all      # unit tests and every comparison with the committed reference data
make install        # PREFIX=/usr/local by default
```

With CMake (any platform, including Windows/MSVC):

```sh
cmake -B build-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build-cmake --config Release
ctest --test-dir build-cmake -C Release                     # unit tests
python3 tools/check_all.py --lest build-cmake/lest          # comparisons (Release/lest.exe on MSVC)
```

Requirements: a C11 compiler (GCC, Clang, MSVC 2019 16.8 or later, MinGW-w64) on a 64-bit
platform; Python 3 only for the checks. CI builds and checks on Linux (GCC and Clang, x86-64 and
arm64), macOS (Clang, arm64) and Windows (MSVC and MinGW-w64 GCC).

## Usage

### LWE

```sh
./build/lest estimate --n 512 --q 3329 --m 512 --Xs CenteredBinomial:3 --Xe CenteredBinomial:3 --id Kyber512
```

```
Kyber512
  bkw                  :: rop: ≈2^178.8, m: ≈2^166.8, mem: ≈2^167.8, b: 14, t1: 0, t2: 16, ℓ: 13, #cod: 448, #top: 0, #test: 64
  usvp                 :: rop: ≈2^143.8, red: ≈2^143.8, δ: 1.003941, β: 406, d: 998
  bdd                  :: rop: ≈2^140.2, red: ≈2^139.1, svp: ≈2^139.3, β: 389, η: 422, d: 1005
  dual                 :: rop: ≈2^149.9, mem: ≈2^97.1, m: 512, β: 424, d: 1024, ↻: 1
* dual_hybrid          :: rop: ≈2^139.7, red: ≈2^139.5, guess: ≈2^135.9, β: 387, p: 5, ζ: 0, t: 50, β': 391, m: 512
  security: 2^139.7 (dual_hybrid)
```

`lest estimate` runs everything `LWE.estimate()` runs and lists what it lists (attacks with a
finite cost; a primal hybrid only if it beats its non-hybrid version), marking the cheapest with
`*`. Options:

| option | meaning |
|---|---|
| `--n`, `--q`, `--m`, `--Xs`, `--Xe`, `--id` | the parameter set; `--q` as digits or `B^k`, `B^k±c`; `--m` defaults to `oo` |
| `--rough` | `LWE.estimate.rough()`: Core-SVP model, uSVP and dual hybrid (and Arora-GB for bounded noise with more than n² samples) |
| `--cost-model MATZOV\|ADPS16` | the reduction cost model (default MATZOV, as the reference) |
| `--corrected` | replace the reference's numerical defects with accurate computation |
| `--json` | one JSON object per parameter set: every attack's status, cost and time, the minimum, and provenance |
| `--deny a,b` | skip attacks |
| `--jobs N` | run the attacks of a set in N threads |

Distributions: `Binary`, `Ternary`, `DiscreteGaussian:s`, `CenteredBinomial:eta`,
`Uniform:a:b`, `UniformMod:q`, `SparseTernary:p:m`, `TUniform:b`.

Without parameter options, lest reads one parameter set per line from stdin, as JSON
([format](docs/dataset-format.md)), which is the fast way to run sweeps:

```sh
./build/lest estimate --json < params.jsonl > results.jsonl
./build/lest --attacks usvp,bdd < params.jsonl      # single attacks, one JSON line per (set, attack)
```

### NTRU and SIS

```sh
./build/lest ntru --n 700 --q 8192 --Xs UniformMod:3 --Xe UniformMod:3 --id NTRUHRSS701
./build/lest sis --n 1024 --q 8380417 --m 2304 --bound 350209 --norm oo --id Dilithium2-MSIS
```

`lest ntru` ports `NTRU.estimate()`: `usvp`, the dense sublattice attack `dsd`, `bdd` and both
primal hybrids, for matrix, circulant and fixed NTRU (`--type`). `lest sis` ports
`SIS.estimate()`: the lattice attack (Euclidean and ℓ∞) and, for Euclidean bounds above q, the
large_norm attack of Ducas, Espitau and Postlethwaite (`--attack` runs one alone). Both take
`--json`, `--cost-model` and `--corrected`; run either with `--help` for all options.

### From Python

[`python/lest.py`](python/lest.py) wraps the binary (no compiled extension, no dependencies):

```python
import lest
r = lest.lwe_estimate(n=512, q=3329, m=512, Xs=("CenteredBinomial", 3), Xe=("CenteredBinomial", 3))
r["min"]                              # {'attack': 'dual_hybrid', 'log2_rop': 139.7...}
lest.ntru_estimate(n=700, q=8192, Xs=("UniformMod", 3), Xe=("UniformMod", 3))
lest.sis_estimate(n=1024, q=8380417, m=2304, length_bound=350209, norm="oo")
```

### Reproducibility

`--json` output carries a `provenance` object (lest version, the reference commit, cost and shape
model, faithful or corrected mode) and, per attack, the `source` the reference cites for it.
`lest --version` prints the version and reference commit.

### Valid parameters

lest reproduces the reference's *numbers*, not its willingness to be fed nonsense: a dimension of
zero or NaN, a modulus below 2, a fractional or negative sample count, or a secret with more
non-zero coordinates than coordinates is rejected with an error rather than answered with a
cost. The checks are in the library, not only the command line
(`le_params_validate`, `le_ntru_params_validate`, `le_sis_params_validate`), so an embedder gets
them too; `n` and `m` are capped at `LE_MAX_N` (2^30). `tools/check_inputs.py`, part of
`make check-all`, keeps this honest.

### Checking the estimate's own assumptions

`--check-invariants` reports conditions that make a reported cost describe something impossible.
It changes nothing: the estimate, and the rest of the output, are byte for byte what they are
without it. Each condition is a question the reference does not ask on the path in question.

`Cost.sanity_check()` in the reference raises on a block size larger than the lattice it runs in
(beta > d, and the same for eta), but only the primal attacks and `DualHybrid.__call__` call it:
plain `dual()`, coded-BKW, Arora-GB and the dense sublattice attack never do. Two more
conditions have no check anywhere. Coded-BKW's `ntop = max(n - #cod - #test - t1 b, 0)` clamps
away a split that covers more coordinates than the secret has, and the dense sublattice attack
averages block sizes over the runs where it succeeds, so where it rarely succeeds that average
collapses towards zero and the attack looks cheap. Both are reported with their size
(`coords_over_n`, `dsd_unaccounted`), because a coordinate or two over is inherent to the
reference's `ntest` search while a hundred is not.

```
$ echo '{"id":"x","n":520,"q":885,"m":"oo","Xs":{"kind":"Binary"},"Xe":{"kind":"TUniform","b":6}}' \
    | ./build/lest --check-invariants --attacks dual
{"id": "x", "attack": "dual", ..., "cost": {..., "beta": 821, "d": 739},
 "warnings": ["block size exceeds the lattice dimension (beta > d)"]}
```

That cost is the reference's own, to the last bit. What the flag adds is that it comes from
running BKZ with block size 821 in a lattice of dimension 739. [`docs/invariants.md`](docs/invariants.md) lists what
the datasets report and what each case means; `tools/check_invariants.py` keeps the list current.

## What is covered

| estimator | attacks | not ported |
|---|---|---|
| `LWE.estimate()`, `LWE.estimate.rough()` | `usvp`, `bdd`, `bdd_hybrid`, `bdd_mitm_hybrid`, `dual`, `dual_hybrid`, coded-`bkw`, `arora-gb` | |
| `NTRU.estimate()` | `usvp`, `dsd`, `bdd`, `bdd_hybrid`, `bdd_mitm_hybrid` | `NTRU.estimate.rough()` (needs ZGSA for every attack) |
| `SIS.estimate()` | `lattice` (ℓ2, ℓ∞), `large_norm` | |

Shape model: GSA (ZGSA inside SIS large_norm). Cost models: MATZOV and ADPS16 (Core-SVP); the
reference's other cost models are not ported.

`arora-gb` needs the signs of power-series coefficients with thousands of bits, which lest computes
exactly; it gives up on a set after about 10 s of that work (status `error`, "WorkLimit"). That
happens on large sets, where the reference does not finish in 120 s either.

## Validation in brief

| attack | rows with a reference value | identical | close | different |
|---|---:|---:|---:|---:|
| `usvp`, `rough_usvp`, `dual`, `bdd` | 4,854 each | 4,854 each | 0 | 0 |
| `dual_hybrid` | 500 | 491 | 9 | 0 |
| `rough_dual_hybrid` | 500 | 492 | 8 | 0 |
| `bdd_hybrid` | 408 | 407 | 0 | 1 |
| `bdd_mitm_hybrid` | 370 | 369 | 0 | 1 |
| `bkw` | 377 | 377 | 0 | 0 |
| `arora-gb` | 193 | 193 | 0 | 0 |

The main LWE dataset. "Identical": same status (including the same errors), same integer attack
parameters, all log2 costs within 10⁻⁶ bits. "Close": the same, with a cost off by less than 0.05
bits (at most 0.028), all from one documented cause. The two differences are knife-edge cases in
SciPy's minimiser (0.0014 and 0.106 bits). The held-out sets, NTRU and SIS are in
[`validation/README.md`](validation/README.md); [`docs/faithfulness.md`](docs/faithfulness.md)
explains what exact agreement took.

## Repository layout

```
include/, src/    the library and the lest command-line tool
tests/            unit tests for the numerical routines, with reference values (tests/data/),
                  and the library's input-validation invariants (test_validate.c)
tools/            checkers comparing lest with the reference, a unit test of the comparator
                  itself (check_comparator.py), the malformed-input check (check_inputs.py),
                  the invariant report (check_invariants.py), reproduce.sh, fetch_reference.sh
validation/       reference datasets: LWE (main and two held-out sets), NTRU, SIS
benchmarks/       time and memory against the reference, and a profile of the reference
studies/          faithful versus corrected estimates; HE Standard security curves
scripts/          the scripts that produced the data (most need SageMath)
docs/             faithfulness notes, known defects of the reference, dataset format,
                  what --check-invariants reports (invariants.md)
python/           Python wrapper
```

`sh tools/reproduce.sh` rebuilds lest and every result that does not need Sage. Regenerating the
reference data needs SageMath and a checkout of the reference (`sh tools/fetch_reference.sh`);
see [`scripts/README.md`](scripts/README.md).

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md). Disagreements with the reference are bugs; please report
them with the parameter set.

## Citing

If you use lest, please cite the lattice estimator it reproduces:

> Martin R. Albrecht, Rachel Player and Sam Scott. *On the concrete hardness of Learning with
> Errors*. Journal of Mathematical Cryptology 9(3):169–203, 2015.
> [doi:10.1515/jmc-2015-0016](https://doi.org/10.1515/jmc-2015-0016)

and lest itself via [`CITATION.cff`](CITATION.cff).

## Licence

lest is a port of the lattice estimator, which is licensed under the LGPL v3 or later, and is
distributed under the same terms: the GNU Lesser General Public License, version 3 or (at your
option) any later version. See [`COPYING.LESSER`](COPYING.LESSER) and [`COPYING`](COPYING).

The estimates themselves come from the models of the lattice estimator and its contributors;
lest reimplements them and adds no new security analysis.
