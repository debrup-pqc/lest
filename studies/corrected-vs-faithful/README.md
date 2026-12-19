# What the reference's defects change: faithful versus corrected estimates

`scripts/impact.py` runs `lest estimate` (all attacks except Arora-GB, MATZOV cost model) twice on
every parameter set: in faithful mode, which reproduces the reference, and in corrected mode, which
keeps the reference's models and searches but replaces its numerical defects
([`docs/reference-defects.md`](../../docs/reference-defects.md)) with
accurate computation. Datasets: the main LWE set (4,854 sets) and the two held-out sets (400 each), all in `validation/`.

```sh
python3 scripts/impact.py --jobs 9 validation/lwe validation/lwe-heldout-1 validation/lwe-heldout-2
```

Outputs: one `<dataset>.jsonl` per dataset (both runs, per set; about 27 MB in all, not committed) and `summary.json` (committed).

## Security level (the cheapest attack)

| | main | held-out 1 | held-out 2 |
|---|---:|---:|---:|
| sets | 4,854 | 400 | 400 |
| minimum changes by more than 0.01 bit | 17 | 13 | 6 |
| by more than 0.1 bit | 9 | 7 | 2 |
| by more than 1 bit | 0 | 1 | 1 |
| largest change (bits) | −0.31 | +2.84 | +4.97 |
| cheapest attack changes (>0.1 bit) | 1 | 1 | 0 |
| crosses 128, 192 or 256 bits | 2 | 0 | 0 |

For almost every set the defects do not matter for the security level. The exceptions:

- **MITM primal hybrid, Sage `sqrt` defect: the reference *under*estimates security.** held-0081
  (held-out 2) is 2^60.20 faithfully and 2^65.17 corrected, held-0271 (held-out 1) 2^76.32 against
  2^79.16, and held-0254 2^70.42 against 2^71.05 (cheapest attack becomes `bdd_hybrid`). In all
  three the MITM attack is the cheapest one, and a faithful build with only `sqrt` corrected
  reproduces the corrected value exactly, so this defect alone accounts for each one. When the
  search space falls in [2^62, 2^63), the reference's guessing cost is too low by up to about 31
  bits.
- **HE Standard n = 2^17, ternary, 128-bit: the reference *over*estimates security across a
  level.** It is 2^128.09 faithfully (uSVP; `bdd` is infinite because of the GSL NaN) and 2^127.87
  corrected (`bdd`, block size 317). This is the only real level crossing; the other one
  (tfhe-01209, 255.999 → 256.0003) is noise at the boundary.
- **BKW** changes the minimum by up to 0.31 bits on 8 sets of the main dataset (e.g. tfhe-01222) where coded-BKW is
  the cheapest attack (amplify quantisation of the sample count).

## Per attack

| attack | sets changed (main / H1 / H2) | change when changed (bits) | cause |
|---|---|---|---|
| `usvp`, `bdd` | 0 / 0 / 0 (+1 status, main) | — | `bdd` inf → finite on HESv2 2^17: GSL NaN |
| `dual` | 401 / 31 / 38 | −0.58 … +0.36, median −0.2 | `amplify(majority)` precision: sample count m |
| `dual_hybrid` | 1231 / 72 / 88 | 0 … +0.0024 | 30-bit constant cancelling to 1 |
| `bdd_hybrid` | 6 / 0 / 0 | −29.9 … +0.01 | GSL NaN (the −29.9 is HESv2 2^17) |
| `bdd_mitm_hybrid` | 52 / 9 / 4 (incl. status) | −89 … +5 | see below |
| `bkw` | 1966 / 268 / 263 (+20 error → inf, main) | −38 … +31 | amplify precision; `float(σ/q)` for q ≥ 2^1024 |

**MITM hybrid, attributed one fix at a time.** Two further faithful builds, each with only one fix
(only `sqrt`, or only the Babai probability computed as an upper tail in log space), account for
every MITM change larger than 0.1 bit:

| | main | held-out 1 | held-out 2 |
|---|---:|---:|---:|
| MITM changes (>0.1 bit or status) | 33 | 9 | 4 |
| explained by the `sqrt` fix alone | 7 | 4 | 3 |
| explained by the Babai-probability fix alone | 26 | 0 | 0 |
| neither alone (no finite ζ in faithful mode) | 0 | 5 | 1 |

- On the main dataset, mostly ternary/Gaussian FHE sets at large n, the change is the GSL NaN and the
  `1 − cdf` precision in the Babai probability. The four status changes (fhe-01263, -01687, -00365,
  -01456; Gaussian secret, n = 2^15) follow one pattern: the NaN makes ζ = 0 infinite and every ζ > 0 has an infinite search space because
  the secret is unbounded. With no finite ζ, the bisections for the ends of the ζ range cross and
  SciPy's `minimize_scalar` raises "The lower bound exceeds the upper bound", so the reference
  reports an error rather than a cost. In none of these is MITM the cheapest
  attack, so the minimum is unaffected (largest: HESv2 2^16 MITM 135.2 → 128.5, minimum 128.1
  from uSVP either way).
- On the held-out sets (random small-n instances) it is the `sqrt` defect, which explains all
  three security-level changes above.
- In four more (held-out 1: 0249, 0268, 0378; held-out 2: 0219) the success probabilities are
  2^-1300 to 2^-1860, below the double range, so no ζ has a finite cost and the reference raises
  the same error; the corrected costs are 1,800 to 2,300 bits, irrelevant next to the cheapest
  attack. In two (held-out 1: 0222, 0377) the faithful error becomes an infinite cost in corrected
  mode.
- The error was checked against the reference on held-out 1 0222, 0377, 0378 and held-out 2
  0219 (identical). An earlier version of lest reported these rows as infinite: the reference
  had no value for them (outside the expensive subset, or timed out), so the checks did not see
  it, and the NTRU validation found the missing error ([`validation/README.md`](../../validation/README.md)).

## Conclusion

For standard parameter sets the reference's numerical defects shift the security level by less
than a third of a bit, except for one HE Standard entry that it puts 0.22 bits above 128 when the
corrected value is below. The material effect is the Sage `sqrt` defect in the MITM primal hybrid,
which underestimates security, by up to 5 bits on our sets, whenever the guessing search space lands
in [2^62, 2^63). For individual attacks the effects are larger (MITM up to 89 bits, BKW up to 38,
bdd_hybrid 30, and infinities that are not real) and matter to anyone reading per-attack figures.
