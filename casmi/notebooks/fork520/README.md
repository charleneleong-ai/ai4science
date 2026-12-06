# fork520

A fork of kozykappa's public notebook
[CASMI26 LB 0.520 | V66AG + overlay + ICE/GL](https://www.kaggle.com/code/kozykappa/casmi26-lb-0-520-v66ag-overlay-ice-gl),
run as the private kernel `charyeezy/casmi-fork520`. The source states **0.520**.

Its cells are packed (base85 + lzma, sha256-checked); decoded, it is [fork517](../fork517)'s V66AG stack with two
stages after it:

| stage | what it does |
|---|---|
| formula-consensus overlay | where the candidates' molecular formulas agree with the spectrum's neutral mass, promotes the consensus structures; changes a handful of lists |
| ICE/GL tail (`[icegl2]`) | ICEBERG forward spectra and GLACIER scoring over the top candidates, then a rerank. The packages come from the public dataset `dmitriigluzdov/casmi26-attributed-v4g-reproduction-assets` |

## What we changed

| | change |
|---|---|
| [`fork520.ipynb`](fork520.ipynb) | none. `COMMIT_MODE` is already `'smoke'` in the source; the file is byte for byte the source (md5 `14eaa706…`) |
| [`kernel-metadata.json`](kernel-metadata.json) | our private kernel id; `id_no` and `keywords` dropped; 16 datasets |

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | metadata only | **0.520** (submission 59417679, submitted 2026-12-06 12:56 AEDT, scored by 20:55 AEDT; reproduces the source; KEEP) |

## Gate, written before the run

`~/casmi-data/gates/gate_fork520.py` is `gate_fork517_v2.py` plus two required lines: the formula-consensus
overlay's audit dict over 400 rows, and an `[icegl2]` result line. It fails on fork517 v2's outputs (both lines
missing). The run passed it. Evidence from the 12 smoke molecules:

| stage | result |
|---|---|
| formula-consensus overlay | 400 rows, 83 matched structures of 301 unique; 10 lists changed, 1 leader changed |
| ICE/GL | finished in 63.5 s (ICE 12, GL 12); reranked 11 of 400, 0 rank-1 isomer swaps |
| `[icegl2]` | commit dry run ok, self-test ok, 12 molecules |
| submission | 400 rows, 12 with 25 candidates |

## How to read the score

0.520 is +0.003 over fork517's 0.517: under one molecule, below gate G1 (+0.005) and well inside the ±0.016 between
submissions. So it is KEEP, not PROMOTE, and by the verdict rule fork517 v2 stays pick A. It carries the same analog
LightGBM rankers as fork517, so it adds no compliance hedge; fork509 v1 stays pick B either way. The overlay and the
ICE/GL tail are measured only together.
