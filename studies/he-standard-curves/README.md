# HE Standard security curves

For each dimension n = 2^10 … 2^17, secret distribution and classical security level, the largest
k such that LWE with q = 2^k still meets the level under the full `LWE.estimate()` (default
MATZOV cost model, GSA shape). Setup as in the Homomorphic Encryption Standard: error
DiscreteGaussian(3.19), m = ∞, secret ternary or DiscreteGaussian(3.19).

The search bisects on k with Arora-GB and the MITM primal hybrid left out (neither is close to the
minimum at these sizes, and both are slow for large n and q), then re-runs k and k + 1 with every
attack; every entry below was confirmed that way. The whole table (48 entries, 634 estimates
up to n = 2^17) took 21 minutes single-threaded on an Apple M4.

Largest log2 q:

| n | ternary 128 | ternary 192 | ternary 256 | gaussian 128 | gaussian 192 | gaussian 256 | HE Std v2, ternary 128 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2^10 | 26 | 17 | 13 | 28 | 20 | 15 | – |
| 2^11 | 53 | 36 | 27 | 55 | 38 | 30 | – |
| 2^12 | 106 | 73 | 56 | 108 | 75 | 58 | – |
| 2^13 | 214 | 147 | 114 | 216 | 149 | 116 | 214 |
| 2^14 | 430 | 297 | 230 | 432 | 299 | 232 | 430 |
| 2^15 | 868 | 596 | 462 | 870 | 598 | 464 | 868 |
| 2^16 | 1746 | 1199 | 929 | 1748 | 1200 | 931 | 1747 |
| 2^17 | 3523 | 2411 | 1865 | 3525 | 2413 | 1867 | 3523 |

The last column is the HE Standard v2 value recorded in the reference's `schemes.py`
(ePrint 2024/463, Table 5.2). The recomputed values agree with it except at n = 2^16, where
they are one bit lower (1746 against 1747).

Files: `table.json` (the table, with the security at k and k + 1 and the cheapest attack at k),
`results.jsonl` (every estimate run). Regenerate with

```sh
python3 scripts/curves.py                # faithful; add --corrected for corrected mode
```
