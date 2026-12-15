# Public notebooks above 0.511 (pulled 2026-12-03)

Pulled with `kaggle kernels pull <ref> -p <dir> -m` into `~/casmi-data/ref/sweep_20261203/<owner>__<slug>/` (outside
the repo), read as JSON with `python3 -I`, never executed. Earlier daily pulls from 11-30 to 12-03 sit in
`~/casmi-data/ref/pub_2026113*` and `pub_202612*`.

**Score labels.**
- *verified*: a submission id on the author's account is stated, or a second account reproduced it with an id.
- *page + team*: the notebook states the score and the author's team holds at least that score on the 12-03
  leaderboard, but no submission id is given.
- *target*: a number in a title or a "Target LB" line with nothing behind it.

## The frontier, oldest to newest

| Notebook | Score | Label | What it adds over its parent |
|---|---|---|---|
| [ishankarnick/casmi26-lb-0-512-parent-spectrum-evidence](https://www.kaggle.com/code/ishankarnick/casmi26-lb-0-512-parent-spectrum-evidence) | 0.512 | verified (alexchilton 59148816) | junlaii 0.511 + parent-spectrum evidence: a virtual-tier candidate gets credit when the query matches its parent's train spectra by modified cosine, shifted or unshifted (`casmi26-vtpid`) |
| [adityaraj0612/casmi26-exp355-0511-icegl-only](https://www.kaggle.com/code/adityaraj0612/casmi26-exp355-0511-icegl-only) | 0.514 | verified (alexchilton 59176352) | ozertuu 0.511 + ICEBERG 2.1 + GLACIER forward-model rerank of same-formula isomers in the top 25, 0.5/0.5 |
| [goodpjw2008/enveda-casmi-parent-spectra-ice-gl-lb-0-513](https://www.kaggle.com/code/goodpjw2008/enveda-casmi-parent-spectra-ice-gl-lb-0-513) | 0.513 | verified (59201315) | 0.512 + the exp355 cell, rank 1 locked (rank 1 free: 0.512, 59195580). Combining the two 0.512/0.514 signals gave one molecule at most |
| dennis6886 V5 | 0.515 | page + team | exp355 + formula-consensus overlay |
| [josepedrosolano/casmi26-v66ag](https://www.kaggle.com/code/josepedrosolano/casmi26-v66ag) V1 (scriptVersionId 376615142) | 0.517 | page + team (team 0.518) | **analog channel**: for each test molecule, train spectra whose precursor differs by one or two biotransformations (OH, methyl, OMe, hexose, pentose, deoxyhexose, glucuronide, C-glycoside, acetyl, malonyl, coumaroyl, caffeoyl, feruloyl, galloyl, prenyl, sulfate, ±H2, ±H2O, CH2) and match by modified cosine ≥ 0.5 on ≥ 4 peaks; the edit is applied at every valid site of the neighbour and the analogs ranked by a LightGBM ranker (fragment fit, neighbour score, FPNet agreement). Then **VT × analog agreement**: a virtual-tier candidate the analog channel also proposes gets 0.5 (1 + clip(pred, −3, 3)/3) and the VT merge is redone, only for molecules without a direct library match (< 0.80). Also NLC, NPF |
| [dennis6886/casmi26-parent-spectrum-reranking](https://www.kaggle.com/code/dennis6886/casmi26-parent-spectrum-reranking) V8 | 0.517 | page + team; banany338 page 0.517 on the same code | V66AG with the analog code and LightGBM weights embedded (lzma/base85, copied from V66AG V1's public Output), so it runs on public inputs only. Latest version adds "retain the final first four, restore earlier retrieval candidates in the tail", offline +0.0058 on 413 held-out molecules; unscored |
| [banany338/casmi26-v66ag-explained-public-inputs-only](https://www.kaggle.com/code/banany338/casmi26-v66ag-explained-public-inputs-only) | 0.517 (v2-3) | page (Kaggle `best_public_score` 0.517) + team | Readable stage-by-stage walkthrough. **"The original v66ag reads its analog code from a private dataset. A plain fork silently skips the analog stage and scores 0.512 (we tested it)."** V6 (ICE/GL λ × 2) and V7 (top 3 analogs inserted at ranks 2/4/6 for molecules without a direct match) pending |
| [mizeroluckygall/casmi26-v66ag-analog-channel](https://www.kaggle.com/code/mizeroluckygall/casmi26-v66ag-analog-channel) | 0.517 | page + team | Another embedded reproduction |
| [panyizhouhahaha/casmi26-verbatim-v66ag-analog-channel](https://www.kaggle.com/code/panyizhouhahaha/casmi26-verbatim-v66ag-analog-channel) | 0.517 | Kaggle `best_public_score` 0.517 | Verbatim reproduction, a second account |
| [ozertuu/casmi26-0-517-from-peaks-to-structures](https://www.kaggle.com/code/ozertuu/casmi26-0-517-from-peaks-to-structures) | "0.517+" | page + team (llmcini 0.520) | V66AG with the analog code attached as a public dataset, [`ozertuu/casmi26-analog-channel`](https://www.kaggle.com/datasets/ozertuu/casmi26-analog-channel) (CC0, created 12-02: `analog_core.py`, `analog_gen.py`, `analog_fpnet.py`, `frag_rescore.py`, `analog_ranker{,3,4}.txt`), plus the hardened exp355 ICE+GL cell |
| [koushikrudra/lb-0-519-casmi-overlay-of-baseline](https://www.kaggle.com/code/koushikrudra/lb-0-519-casmi-overlay-of-baseline) | 0.519 | page + team (0.519) | dennis6886 V8 + ICE/GL **before** the overlay, ranks 2-25 only |
| [kozykappa/casmi26-lb-0-520-v66ag-overlay-ice-gl](https://www.kaggle.com/code/kozykappa/casmi26-lb-0-520-v66ag-overlay-ice-gl) (V5 = scriptVersionId 377264216) | **0.520** | page + team (0.520) + forum post 764460 | dennis6886 V8 + formula-consensus overlay, then ICE+GL (guarded) **after** the overlay on ranks 1-25. A sibling with NLC ([casmi26-lb-0-520-v66ag-nlc-overlay-ice-gl](https://www.kaggle.com/code/kozykappa/casmi26-lb-0-520-v66ag-nlc-overlay-ice-gl)) also 0.520 |
| [josepedrosolano/casmi26-jcag](https://www.kaggle.com/code/josepedrosolano/casmi26-jcag) | none stated | — | V66AG + FORMULA rank-2 hedge + `qwertykeypadapple/casmi26-lotus-candidates` + `ozertuu/quantum-sim-linalg-cache`; **one dataset source is blank (private)** |
| jtheyogi apex 0.523 / 0.524 / 0.525 | target | "Target LB: 0.518 - 0.520+"; team JK #2 at 0.517; the 0.525 notebook is now deleted | |
| mohitnehete2005 "Apex 525+ SOTA V66AG ICEGL V14" | target | draft, no score | |

So the verified public frontier is 0.514 with ids, and 0.517-0.520 by page claims that the authors' team scores
support. The step from 0.514 to 0.520 is the analog channel plus VT agreement (+0.003 to +0.005 over the 0.512
pipeline, one molecule) and overlay + ICE/GL on top (+0.003, under one molecule).

## Forkability

All of dennis6886 V8, kozykappa 0.520, koushikrudra 0.519, banany338, mizeroluckygall and ozertuu 0.517 attach the
same 16 public datasets as our fork511/fork517 (plus `ahmedberatozer/casmi26-iceberg` and `casmi26-glacier` where
ICE/GL runs, and `ozertuu/casmi26-analog-channel` for ozertuu) and the `popwenman/casmi26-scorer-train-v80` kernel.
None lists a blank (private) source. Kaggle CLI metadata shows no dataset versions, so "versioned" is not checked
here; the heliosli failure (fork495h) is the warning. josepedrosolano's own v66ag and jcag list one blank source.

**Our running fork517 is josepedrosolano's v66ag V1 byte for byte, minus the blank (private) dataset.** Its
`_analog_overlay` asserts on `glob('/kaggle/input/**/analog_core.py')`, which none of our 16 attached datasets
contains. The assertion is caught by `except Exception`, which prints `[analog] overlay failed; existing submission
preserved.` and leaves the 0.512-like list in place. `gate_fork517.py` bans that line and requires the `[analog] {`
audit line, so the gate should fail rather than submit. banany338 reports the same plain fork scores 0.512.

## Ablation logs

### alexchilton, "What Moved the Board: 78 Arms" ([0.514](https://www.kaggle.com/code/alexchilton/casmi26-0-514-what-moved-the-board-78-arms))

210 scored submissions, 2026-09-15 to 12-01, every one with its Kaggle id.
- Of 78 one-knob arms on a fixed base, 5 gained more than +0.002, the largest +0.006; 42 fell, the largest −0.047.
- "Our board best moved mostly by running other authors' new public notebooks, not by tuning a known one." The
  climb from 0.488 to 0.514 (12 steps since 11-13) is 11 verbatim copies and one knob (`_AP_KEEP1`).
- Knobs that gained ≥ +0.004: extlib overlay τ 0.85 → 0.80 (+0.006), N-1c λ 0.25 → 0.35 (+0.004), `_AP_KEEP1`
  False (+0.004), CUSTOM w_top/w_mid 0.25/0.75 (+0.004), engine-2 depth 7 (+0.004, then −0.006 on two other bases).
- Everything that gave a retrained or new model more say lost: own FPNet/fe retrains −0.007 to −0.024; neural weight
  0.75 −0.047; learned isomer reranker (`V8` RR/BOTH) −0.020; GLACIER λ 1.5 −0.020; PubChem join −0.035.
- Dropped on the 0.509-0.511 stacks: NPX weight, E180X 1.1, APRIOR intensity/censoring/training size, FORMULA hedge,
  NPF, pool scaling (−0.038 to −0.117), adduct evidence in the tier, tier fill [2, 10], v80 weight 0.30 in the tier.
  All tie or lose.

### goodpjw2008, "Parent Spectra + ICE/GL" (formerly "28 arms", [0.513](https://www.kaggle.com/code/goodpjw2008/enveda-casmi-parent-spectra-ice-gl-lb-0-513))

29 board submissions of 13 ideas on the 0.509-0.512 stacks.
- "Nothing we added on top of the 0.509 / 0.512 stacks moved the public board up." The best of 13 tied.
- "Every rule that let an offline-validated signal change rank 1 lost": APRIOR-G −0.036, MIST same-formula re-rank
  −0.022, SWAP tier −0.011 / −0.015, a third neural scorer −0.012.
- Inserting at ranks 2-4 costs: methane placeholders at ranks 2-3 of weak lists −0.004; one-substituent isomers of
  rank 1 (ISOHEDGE, offline +0.033) −0.004 to −0.006.
- **FRIGID de novo:** fine-tuning MIST on `train.parquet` raised exact rank-1 recovery from 2 to 15 of 120
  held-out molecules, yet 7 board arms stayed at 0.507-0.509.
- The virtual tier's +0.003 rests on ishankarnick's learned prior (`vt_lp`); their own leave-one-out prior (OOF AUC
  0.983, 0.88 correlation) scored 0.506, the same as no tier.
- **Tier-only probes** (ishankarnick, reproduced in the same notebook): submitting only the tier's own candidates,
  dummy elsewhere, scores 0.020 (two scorers), 0.023 (+ parent evidence). About a third of a tier-only gain reaches
  the full pipeline. This is the cleanest public reach measurement: the tier finds roughly three public molecules'
  worth of reciprocal rank on its own.

### banany338: where the score comes from

"Public probes show rank 1 alone is worth about 0.46 of the score and ranks 3-25 only about 0.01, so most misses
are recall (the answer is not in the list), not ordering." The probe design is not stated; treat as participant-
reported. If right, at 0.517 roughly 60 of ~130 public molecules are at rank 1, ~13 contribute from rank 2, and the
remaining ~55 contribute almost nothing.

## Not checked

- Dataset versions pinned by each notebook (the CLI shows none).
- Whether the analog channel's LightGBM rankers (`analog_ranker3.txt`) have published training code. The datasets
  and notebooks ship weights and inference code only; under the 11-22 ruling a team using them must supply it.
- Scoring-rerun runtimes. banany338 gives ~45 min for a T4 ×2 commit run; the rerun is longer.
