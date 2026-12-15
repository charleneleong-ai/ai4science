# fork532-an2full

cosmorin's public notebook
[How to Reach Silver: 0.532 Reproduction](https://www.kaggle.com/code/cosmorin/how-to-reach-silver-casmi26-0-532-reproduction)
with one change: the AN2 rank-2 analog insert covers all eligible molecules instead of the top half. Private kernel
`charyeezy/casmi-fork532-an2full`.

The 0.532 notebook is [fork531](../fork531)'s stack plus a `neon17_12arch_fdb` fusion over ranks 2–25 (KEEP1),
whose scorers come from the dataset `cosmorin/casmi26-neon-3neural-scorers` (CC0, no training code). cosmorin's own
submission 59614013 scored 0.532.

## What we changed

| | change |
|---|---|
| [`fork532_an2full.ipynb`](fork532_an2full.ipynb) | cell 37 only, the same decoded one-line edit as fork531-an2full: `round(0.5 * len(_an2_elig))` → `round(1.0 * len(_an2_elig))` |
| [`kernel-metadata.json`](kernel-metadata.json) | our private kernel id; 24 datasets, T4 |

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | AN2 share 0.5 → 1.0 | **0.528** (ref 59827900, scored 15:24 AEDT 14 Dec) |

## Gate, written before the run

`~/casmi-data/gates/gate_fork532.py` is `gate_fork531.py` with the final-file line replaced by a required
`[neon17_cell39]` line (the 0.532 notebook doesn't print `submission.csv ready`). `gate_fork532_an2full.py` adds the
`chosen == eligible > 0` check. The inherited `[overlay]` check was dropped from `gate_fork532.py` before this run
reached its gate, after it had failed fork531 (declared in [fork531](../fork531/README.md#gate)).

## How to read the score

The same change cost 0.003 on fork531 (0.528 vs 0.531), so the expected result is below 0.532. It is a second
measurement of the AN2 share on another base, not a pick candidate unless it beats 0.532.

## Result: DISCARD

The commit run chose 53 of 53 eligible molecules and passed the gate (run after the declared `[overlay]` drop
above). The score, 0.528, is 0.004 below cosmorin's verified 0.532 for the same notebook without the change. We did
not run the unchanged 0.532 notebook ourselves, so the base is cosmorin's score, not ours.

This repeats fork531-an2full's loss (0.531 → 0.528) on a second base, so widening the AN2 insert is closed.
