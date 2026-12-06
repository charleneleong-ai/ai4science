# fork511

A fork of ozertuu's public notebook
[CASMI26 0.511 | From Peaks to Structures](https://www.kaggle.com/code/ozertuu/casmi26-0-511-from-peaks-to-structures),
run as the private kernel `charyeezy/casmi-fork511`. The source title states **0.511**.

It is the same stack as [fork509](../fork509) (0.509) with four differences:

| change | fork509 | fork511 |
|---|---|---|
| virtual tier insertions per molecule (`kmax`) | 10 | 1 |
| virtual tier rerank | two scorers: bgunshui v2 (0.125), ishankarnick x1full (0.375) | the same two plus the notebook's own v80-trained bundle (0.15) |
| NPF natural-product family prior | none | applied (lam 0.35, seven NPClassifier pathways) |
| E180X | 1.1 | 1.0 |

The one edit to [`fork511.ipynb`](fork511.ipynb) is `COMMIT_MODE = 'fast'` → `'smoke'`, so the commit run executes
the pipeline on 12 molecules and leaves something to gate. [`kernel-metadata.json`](kernel-metadata.json) has our
private kernel id, with `id_no` and `keywords` dropped. Its 15 datasets are the same as fork509's.

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | `COMMIT_MODE` smoke only | **0.511** (submission 59106726, 2026-11-30 AEDT; reproduces the source; KEEP) |

## Gate, written before the run

`~/casmi-data/gates/gate_fork511.py` is `gate_fork509.py` with `npf` added to the layers that must print
`"status": "applied"`. It was written before the run, and it fails on fork509's outputs (`[npf] not applied:
missing`). The run passed it. Evidence from the 12 smoke molecules:

| stage | result |
|---|---|
| `[fr3to25]` | 12 lists changed |
| `[aprior]`, `[uniq]` 1.1, `[npx]`, `[e180x]` 1.0 | applied |
| `[npf]` | applied (lam 0.35) |
| `[vt]` | 3 scorers, top-1 changed on 6 of 12 |
| `VT OVERLAY` | `kmax` 1, molecules 12 / 400, merge failures 0, changed 12; first insertion at rank 1 on 3 |

## How to read the score

0.511 is +0.002 over fork509's 0.509, about one molecule. That is inside the ±0.016 between submissions and below
gate G1 (+0.005), so it is a KEEP, not a new best, and fork509 v1 stays final pick A. Four things changed at once,
so no single change is measured here.
