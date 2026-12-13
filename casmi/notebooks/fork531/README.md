# fork531

A fork of ozertuu's public notebook
[CASMI26 · Public LB 0.531 | Neural Rank-1 Swap on](https://www.kaggle.com/code/ozertuu/casmi26-public-lb-0-531-neural-rank-1-swap-on),
run as the private kernel `charyeezy/casmi-fork531`. The source states **0.531**.

It is [fork517](../fork517)'s V66AG stack with four stages after it:

| stage | what it does |
|---|---|
| e160 six-model isomer fusion (`[e160_0524_strat_k1_6p_h1n1]`) | jnliang's fusion of ICEBERG 0.25, GLACIER 0.25, V10 0.22, V9 0.10, CrossPhys 0.10 and V11 0.08 over same-formula isomers, with yunlong's `TOP_NEIGHBOURS = 12` |
| AN2 analog insert | inside the e160 cell: the analog channel's candidate goes in at rank 2 for the top half of eligible molecules (`round(0.5 * len(_an2_elig))`; eligible is `direct < 0.80` in the scoring rerun, `< 2.0` in the commit run) |
| weak-group rollback (`[strat]`) | restores the pre-overlay snapshot for the weak group |
| c2a neural rank-1 swap | swaps rank 1 for a neural pick on at most 15 molecules |

The assets are 23 public datasets plus the kernel `popwenman/casmi26-scorer-train-v80`.

## What we changed

| | change |
|---|---|
| [`fork531.ipynb`](fork531.ipynb) | none: byte for byte the source (md5 `d2037071…`), smoke commit as published |
| [`kernel-metadata.json`](kernel-metadata.json) | our private kernel id; `id_no` and `keywords` dropped; 23 datasets, T4 |

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | metadata only | **0.531** (submission 59808513, submitted 2026-12-13 23:30 AEDT, scored by 06:52 AEDT 14 Dec; reproduces the source; PROMOTE) |

## Gate

`~/casmi-data/gates/gate_fork531.py` is `gate_fork520.py` with the `[icegl2]` check replaced by required e160,
`[strat]`, `[c2*] commit dry run ok` and `submission.csv ready: 400 rows` lines; it was written before the run and
fails fork520's outputs.

**Post-hoc change, declared.** The run first failed one check, `[overlay] result line missing`: kozykappa's
formula-consensus overlay check, inherited from `gate_fork520.py`. This notebook has no such stage (0 cells mention
`formula_consensus`), so the check could never pass. It was dropped after the failure (the original is kept as
`gate_fork531.py.pre_20261213`); every other check had passed, and the gate then passed. The outputs were submitted
with the chain's submit-and-poll tail.

| stage | evidence from the 12 smoke molecules |
|---|---|
| e160 | applied; 12 scored by V10, V9, CrossPhys and V11, 11 by ICE and GL; 10 lists changed, 1 rank-1 moved; 0 errors |
| AN2 | 26 of 53 eligible chosen; not live in a commit run (0 inserted) |
| `[strat]` | weak group 270 of 400, 0 changed |
| c2a | commit dry run ok, would fire 0 |
| VT overlay | 0 merge failures |
| submission | 400 rows, 12 with 25 candidates |

## How to read the score

0.531 is +0.011 over fork520's 0.520 and +0.014 over fork517 v2's 0.517: it clears G1 (+0.005) and is just inside
the ±0.016 between submissions. It is the new best and pick A; fork509 v1 stays pick B. Its assets have the same
undocumented training code as every public stack (the `vt0`/`vtlp` scorers, the analog LightGBM rankers), so it adds
no compliance hedge.
