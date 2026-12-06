# fork517

A fork of josepedrosolano's public notebook [CASMI26 V66AG](https://www.kaggle.com/code/josepedrosolano/casmi26-v66ag),
version 1, run as the private kernel `charyeezy/casmi-fork517`. The source states **0.517**, and its author's team
holds 0.518.

V66AG builds on ishankarnick's public 0.512 parent-spectrum stack, which is [fork511](../fork511)'s stack plus
parent-spectrum evidence. Its own additions are in cells 30 and 32 of [`fork517.ipynb`](fork517.ipynb):

| stage | what it does |
|---|---|
| analog channel (`[analog]`) | finds modified-cosine train neighbours of each test spectrum, proposes one- or two-step biotransformation edits of their structures, and ranks the proposals with a LightGBM ranker. In V66AG it runs in `'dump'` mode: it writes `analog_cands.json` and leaves the submission unchanged |
| VT × analog agreement (`[agree]`) | a virtual-tier candidate that the analog channel also proposes gets a score bonus, `0.5 · (1 + clip(pred, −3, 3)/3)`, and the tier's merge is redone. It only touches molecules where the tier acted and that have no direct library match (< 0.80) |
| `[n1c-dl1]`, `[dual-sync]` | a test-set network rerank anchored on library neighbours, and a consensus check on dual-mode masses |

## What we changed

| | change |
|---|---|
| notebook | none. `COMMIT_MODE` is already `'smoke'` in the source. The file is byte for byte V66AG (md5 `c40cc111…`) |
| [`kernel-metadata.json`](kernel-metadata.json) | our private kernel id; `id_no` and `keywords` dropped; the source's blank (`""`) dataset entry removed |
| **dataset added after v1 failed** | [`ozertuu/casmi26-analog-channel`](https://www.kaggle.com/datasets/ozertuu/casmi26-analog-channel) (CC0, 2026-12-02), the public copy of the analog code (`analog_core.py`, `analog_fpnet.py`, `analog_ranker3.txt`). The source reads these files from a private dataset, the blank entry. We can't check that ozertuu's copy is byte-identical to it |

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | metadata only | not submitted: the commit run raised `AssertionError: analog dataset not attached`, then the agreement cell failed on the missing `analog_cands.json` |
| 2 | + `ozertuu/casmi26-analog-channel` (17 datasets) | **0.517** (submission 59302014, 2026-12-03 23:34 AEDT, scored by 2026-12-04 06:51 AEDT; reproduces the source; PROMOTE, final pick A) |

## Gate, revised after the run

`~/casmi-data/gates/gate_fork517.py` was written before v1. It is `gate_fork511.py`, plus a required result line
for each V66AG stage and bans on each stage's skip and failure lines. It rejects fork511's outputs. v2 **failed it** on
three checks that I wrote against lines V66AG never prints:

- **ENSEMBLE line:** the check expected `ENSEMBLE neural = …`, copied from fork511. V66AG prints
  `ENSEMBLE primary neural = …`.
- **Analog line:** the check expected an `[analog] {…}` audit line. That line is printed only when the overlay
  rewrites the submission; with `ANALOG_MODE = 'dump'` the stage prints `[analog] dumped candidates for N molecules`.
- **Support line:** the check expected a `[support] {…}` line, but `SUPPORT_ON = False` in the source.

**`gate_fork517_v2.py` fixes only those three checks, after the run had been seen, so it is not a pre-registered
gate.** It requires the ENSEMBLE line in V66AG's wording, an analog dump line with at least one molecule, and no
support line. v2 passes it, and fork511 v1's outputs still fail it on all five V66AG checks.

Commit-run evidence, on the 12 smoke molecules:

| stage | result |
|---|---|
| `[analog]` | library 1,222,450 spectra / 94,550 structures; fingerprint-net logits for 400 molecules; panel logit check corr 1.0000; candidates dumped for 290 molecules |
| `[vt]` | 12 molecules, 0 failed |
| `[agree]` | `no_overlap` 4; 0 of the 12 smoke lists changed |
| `[n1c-dl1]` | applied, 12 lists changed, top-1 changed 0 |
| `[dual-sync]` | 84 consensus molecules, 0 adjusted |
| submission | 400 rows |

The analog channel changed nothing on the 12 smoke molecules, so its effect is visible only in the scoring rerun.

## How to read the score

0.517 is +0.008 over fork509's 0.509, about one molecule. That clears gate G1 (+0.005) but is inside the ±0.016
between submissions. It is the sum of the parent-spectrum signal, the analog channel and the agreement rule, so we
measure none of them alone; banany338 reports 0.512 for a fork without the analog code.

**Compliance:** the analog LightGBM rankers come without published training code, a risk fork509 doesn't carry. The
picks are therefore fork517 v2 (A) and fork509 v1 (B), so the two picks hedge different risks, as the 2026-11-22 host
ruling allows.
