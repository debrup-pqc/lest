# Contributing

Issues and pull requests are welcome. lest has one hard rule: **in faithful mode it must give
the reference's answers**, including the reference's numerical quirks
([`docs/faithfulness.md`](docs/faithfulness.md)). Accurate computation belongs behind
`--corrected`; new attacks or models that the reference does not have belong behind their own
option.

## Before opening a pull request

```sh
make check-all      # unit tests and every comparison with the committed reference data
```

It must report no mismatches (the one known difference, held-out 2 `held-0041`, is reported as
such and does not fail). CI runs the same checks on Linux, macOS and Windows.

## Code

- C11, libm and the platform's threads only (`src/compat.c` wraps the platform-specific parts).
- Integers that can exceed 2^31 are `int64_t`, never `long` (32 bits on Windows).
- No `-ffast-math` and no fused multiply-add contraction: costs must follow IEEE double
  arithmetic step by step. Where the reference itself fuses (its GSL build), the port calls
  `fma()` explicitly.
- When porting a reference function, name the file and function it comes from in a comment, and
  keep its evaluation order.

## Reporting a disagreement with the reference

Please include the parameter set (as a JSON line, see [`docs/dataset-format.md`](docs/dataset-format.md)),
the attack, the reference's output with its commit and Sage version, and lest's `--json` output.
