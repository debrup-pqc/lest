# What `--check-invariants` reports

A cost can be arithmetically correct and still describe something that cannot happen: BKZ with a
block size larger than the lattice it runs in, a secret split into more coordinates than it has.
`lest --check-invariants` reports those conditions. It never changes an estimate, and with the
flag off the output is byte for byte what it was.

Nothing here is a disagreement with the reference. lest reproduces the reference on every row
below, to the last bit; these are questions the reference does not ask on the path in question.
They are worth asking because a reader of the estimate cannot otherwise tell.

`tests/test_validate.c` pins the logic on costs built by hand, and `tools/check_invariants.py`,
part of `make check-all`, pins what the datasets report, so a new case shows up as a failure.

## The conditions

### `beta > d` and `eta > d`

The reference's own check, from `Cost.sanity_check()` in `estimator/cost.py`:

```python
if self.get("beta", 0) > self.get("d", 0):
    raise RuntimeError(f"β = {self['beta']} > d = {self['d']}")
```

Only the primal attacks and `DualHybrid.__call__` call it. Plain `dual()`, coded-BKW, Arora-GB
and the dense sublattice attack never do, so on those paths the condition is simply not looked
at. The dense sublattice attack's block size is an average and not an integer, so it is checked
against `d` as a real number.

### Coded-BKW's coordinate split

`estimator/lwe_bkw.py` divides the n secret coordinates into `t1` plain steps of `b`, `#cod`
coded, `#test` hypothesis-tested and `#top` guessed:

```python
ntop = max(params.n - ncod - ntest - t1 * b, 0)
```

The `max(..., 0)` turns a split that runs past n into one that reports `#top = 0`, and the cost
is then charged for a configuration that does not fit in the secret. `CodedBKW.ntest` searches
for the `ntest` minimising `|ntop|` — it aims at zero and takes the nearest integer on either
side — so landing a coordinate or two over is inherent to the search rather than a sign of
anything wrong. The amount is reported as `coords_over_n` for that reason: a few is the search,
a few hundred would not be.

### The dense sublattice attack's unaccounted probability

`PrimalDSD` walks block sizes upwards, accumulating `average_beta += beta * remaining * P` and
stopping once `remaining`, the probability that no block size so far has found the sublattice,
falls below 0.001. Where it instead runs out of block sizes, the weights sum to `1 - remaining`
rather than 1: the average is conditioned on the attack succeeding, and its failure probability
is left out of the cost entirely. The lower the chance the attack works, the cheaper it looks.
The amount left out is reported as `dsd_unaccounted`.

### What is deliberately not checked

There is no check that a cost stays within `params.m` samples. A `Cost`'s `m` is the oracle
calls the attack makes in total, not a simultaneous demand: coded-BKW amplifies the instance and
retries until its requirement fits (`CodedBKW.__call__` loops on `InsufficientSamplesError`),
and Arora-GB's `m` is its per-run samples times its repetitions. Both exceed `params.m`
legitimately, and an earlier version of this check reported hundreds of rows for it.

## What the datasets report

`tools/check_invariants.py` runs `validation/lwe-heldout-1` (400 sets) through `usvp`, `bdd`,
`dual`, `dual_hybrid`, `bkw` and `arora-gb`, and the 1,030 sets of `validation/ntru-dev` and
`validation/ntru-heldout` through `dsd`:

| condition | rows | where |
|---|---:|---|
| `beta > d` | 1 | `dual` |
| coded-BKW splits past n | 233 | `bkw`, worst by 15 coordinates |
| dense sublattice leaves probability out | 3 | `dsd` |
| `eta > d` | 0 | — |

The coded-BKW rows are the `ntest` search landing a coordinate or two past its target, as above.
The other four are worth reading.

### The dense sublattice rows

| row | reported | beta | `dsd_unaccounted` | next cheapest attack |
|---|---:|---:|---:|---|
| `ntru30-0062` | **2^33.3 (dsd)** | 0.0198 | 0.9998 | 2^48.6 (bdd) |
| `ntru31-0035` | **2^133.1 (dsd)** | 361.9 | 0.655 | 2^241.9 (bdd) |
| `ntru31-0054` | 2^42.5 (bdd) | 71.7 | 0.0113 | — |

On the first two the dense sublattice attack is the cheapest lest finds, so it sets the reported
security level: `ntru30-0062` is reported at 2^33.3 on the strength of an attack whose average
block size is 0.02 and which fails with probability 0.9998, against 2^48.6 for the next attack.
This is the reference's number, not lest's.

### The dual row

`held-0076` in `validation/lwe-heldout-1`: n = 520, q = 885, binary secret, TUniform(6) noise,
unbounded samples. Both lest and the reference report `rop: 2^250.609340926408`, `beta: 821`,
`d: 739`. `Cost.sanity_check()` would raise `RuntimeError: β = 821 > d = 739`, but `dual()` does
not call it.
