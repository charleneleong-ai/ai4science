## Highlights
**Status 2026-12-14 (AEDT):** best **0.531** (neural-swap-fork), from 0.115 at the first submission. It is ozertuu's
public 0.531 notebook run byte for byte as our private kernel
([`fork531`](../../../notebooks/fork531)): the 0.517 V66AG stack below plus jnliang's e160 six-model isomer fusion, an
AN2 rank-2 analog insert on the top half of eligible molecules, a weak-group snapshot rollback and a c2a neural rank-1
swap. It reproduces the source's 0.531; +0.011 over 0.520 clears G1 and is just inside the ±0.016 between submissions:
PROMOTE. One inherited gate check (kozykappa's formula-consensus overlay line, a stage this notebook does not have) was
dropped after the run failed on it: post hoc, declared.

Our own lever on it, the AN2 share, moved the wrong way: inserting the analog candidate for all eligible molecules
instead of the top half scored **0.528** (an2-all), −0.003 against a base that reproduces exactly, DISCARD. A quarter
share scored 0.531 (an2-quarter, a tie, DISCARD), and the all-eligible share on cosmorin's 0.532 notebook scored 0.528
(an2-all-532, −0.004 against cosmorin's verified 0.532, DISCARD): the share curve is 0.25 → 0.531, 0.5 → 0.531,
1.0 → 0.528, so widening is closed and narrowing is flat. No further runs are planned. The SOTA
delta of 2026-12-13 ([report](../../../reports/2026-12-13-casmi-sota-delta.md)) found no public notebook with a
verified score above 0.532; a medal needs 0.533. 47 submissions have been scored.

Before it, **0.517** (analog-agree-fork, 2026-12-04): josepedrosolano's public V66AG notebook run as our private kernel, with the notebook unchanged. V66AG is the 0.509
virtual-NP stack plus three additions:
- ishankarnick's parent-spectrum evidence;
- an analog channel, which edits the structures of each spectrum's modified-cosine train neighbours by one or two
  biotransformation steps and ranks them with a LightGBM ranker;
- a score bonus for virtual-tier candidates that the analog channel also proposes.

Its private analog-code dataset was replaced by ozertuu's public CC0 copy, after kernel version 1 failed without it. It
reproduces the source's 0.517. Its +0.008 over 0.509 clears G1 but is inside the ±0.016 between submissions:
PROMOTE. Its gate was revised after the run (post hoc), because three of its checks named lines V66AG never prints.

On 2026-12-06: kozykappa's public 0.520 notebook, forked unchanged, scored
**0.520**, +0.003, below G1 (KEEP); an analog-channel reach probe scored **0.103**, above its pre-registered 0.02 go
line, so the channel alone finds molecules. Earlier results:
- **0.509 virtual-NP fork:** the previous best (2026-11-26), +0.017 over 0.492.
- **ozertuu's 0.511 notebook:** inside its noise (2026-11-30, KEEP).
- **MIST and DreaMS on ranks 2–25:** both 0.486, discarded.

The leaderboard top is 0.591 (2026-12-13; we rank 2605 of 7,319 at 0.520 before the 0.531 score). **Final picks:
A = fork531 v1 (0.531), B = fork509 v1 (0.509).** Pick B carries no analog rankers. Since 2026-12-07 the host requires
the original training code for every asset (topic 762314), and every public stack has gaps there, so no pick is clean;
fork509 has the fewest.

| | public MRR@25 | submission |
|---|---|---|
| current best (+0.011 over 0.520) | **0.531** | neural-swap-fork |
| AN2 insert on the top quarter of eligible molecules (tie) | 0.531 | an2-quarter |
| AN2 insert on all eligible molecules (−0.003) | 0.528 | an2-all |
| AN2 insert on all eligible molecules, on the 0.532 notebook (−0.004) | 0.528 | an2-all-532 |
| 0.520 notebook (inside the noise of 0.517) | 0.520 | overlay-icegl-fork |
| V66AG fork (+0.008 over 0.509) | 0.517 | analog-agree-fork |
| virtual-NP fork (+0.017 over 0.492) | 0.509 | virtual-np-fork |
| 0.511 notebook (inside the noise of 0.509) | 0.511 | three-scorer-vt-fork |
| network fork (inside the noise of 0.487) | 0.492 | network-fork |
| extlib fork (inside the noise of 0.479) | 0.487 | extlib-fork |
| dedup fork (inside the noise of 0.477) | 0.479 | dedup-fork |
| merged fork | 0.477 | merged-fork |
| data fork | 0.465 | data-fork |
| PubChemLite fork | 0.456 | pubchemlite-fork |
| E006 fork | 0.446 | e006-fork |
| fork of the 0.421 notebook | 0.415 | fork-v1 |
| our own pipeline's best | 0.356 | v19 |
| first submission | 0.115 | v1 |

- **Rebasing on the public notebooks was the biggest gain:** +0.059 for the 0.421 lineage, then +0.031 more for E006
  (engine-2 rank fusion, ChEBI/LipidMaps candidates, PubChem promotion at rel > 150). Its library search over train,
  analog propagation and LightGBM ranker use train matches as evidence, where our pipeline excluded them. Two later public forks added +0.019 (PubChemLite in engine 2, then proxy re-ordering and fold-safe FPNets).
- **A neural re-rank helps only when it cannot move rank 1:** at weight 0.25 for rank 1 and 0.75 below it, plus a
  fragment check on rank 1, it added +0.012 (merged-fork); the same model at a flat 0.50 lost 0.021 (neural-fork).
- **The public lineage still moves the line:** the 0.487 extlib notebook (two neural scorers, mass prior,
  documentation prior, 324,884 external library spectra) reproduced at 0.487 (extlib-fork), +0.008 over 0.479, and
  the 0.492 network notebook (a test-set molecular-network rerank on top) reproduced at 0.492 (network-fork); each
  of those steps is inside the noise. The 0.509 virtual-NP notebook (seven more upstream layers) reproduced at 0.509
  (virtual-np-fork), +0.017, the first rebase outside the noise since merged-fork; the public line rose 0.477 → 0.509
  in twenty-six days.
- **More copies of the same neural scorer hurt:** averaging the public spectrum model with three retrains of it
  (same recipe, new seeds) on ranks 2–25 lost 0.016 (seed-blend, 0.463). The seeds rank like the public model
  (Spearman 0.91–0.93) and two of three validate lower (0.481, 0.487, 0.465 against 0.484).
- **A different scorer family did not help either:** MIST `msg_aug`'s fingerprint cosine, blended 0.5 into ranks
  2–25 of the network fork, scored 0.486 (mist-blend), −0.006. Offline it had added +0.042 on the natural-product
  holdout lists, the same holdout whose verdicts on longer training and seed blends ran opposite to the board.
  DreaMS (the frozen official encoder plus a molecule tower trained on `train.parquet`) in the same slot also scored
  0.486 (dreams-blend), after +0.019 offline.
- **The public notebooks' mass prior moved nothing:** penalising candidates more than 3 ppm from the timsTOF
  mass-error centre on ranks 2–25, plus its rank-1 rule, scored 0.479 on the 0.479 base (mass-prior). The band fits
  the truth (99.3% of 2,138 timsTOF train answers inside it), so it is safe but does not reach enough answers.
- **The 0.479 rebase is not a measured gain:** +0.002 over 0.477 is below G1 (+0.005) and inside the source's own
  run-to-run spread (~0.002); it is kept because it is the current public line, not because it was shown to help.
- **A learned spectrum model was the biggest lever:** FPNet in place of fragment matching, +0.115.
- **Forward models were the second:** ICEBERG then GLACIER, +0.087 from v11 to v15, most of it from
  GLACIER (+0.028) and from weighting both at 1.0 instead of 0.5 (+0.029).
- **Candidate-pool and prior tuning moved the score by under 0.01**, as did removing the copied
  train structures, even though that changed 267 top-1 picks.
- **No local estimate exists.** The first local estimate (0.664) scored 0.115; every number here is
  a leaderboard score. Train has no test-like subset to calibrate one on: 41 isomer pairs in 2.54M
  rows share a spectrum, and 7 split across the fold-safe FPNet's training the way the test's pairs do.

| date | version | what changed | public MRR@25 |
|---|---|---|---|
| 2026-10-07 | v1 | fragment explainability over train | 0.115 |
| 2026-10-08 | v6 | FPNet | 0.250 |
| 2026-10-09 | v12 | + ICEBERG | 0.286 |
| 2026-10-10 | v14 | + GLACIER | 0.320 |
| 2026-10-10 | v15 | forward-model weights 1.0 | 0.349 |
| 2026-10-12 | v19 | + second PubChem pass, skipping candidates similar to the copied structure | 0.356 |
| 2026-10-17 | fork-v1 | the public 0.421 notebook, unchanged, as our kernel | 0.415 |
| 2026-10-17 | e006-fork | the public 0.446 E006 notebook, unchanged, as our kernel | 0.446 |
| 2026-10-20 | pubchemlite-fork | the public 0.456 notebook (+ PubChemLite in engine 2), unchanged | 0.456 |
| 2026-10-24 | data-fork | the public 0.464 notebook (v26: proxy re-ordering, fold-safe FPNets, candidate-aware promotion), unchanged | 0.465 |
| 2026-10-31 | merged-fork | the public 0.477 notebook (leader-safe neural re-rank + fragment check on rank 1), unchanged | 0.477 |
| 2026-11-01 | dedup-fork | the public 0.479 notebook (documentation prior + InChIKey14 dedup on ranks 2–25), unchanged; inside the noise | 0.479 |
| 2026-11-06 | seed-blend | dedup-fork + ranks 2–25 neural score averaged over the public scorer and three seed retrains | 0.463 |
| 2026-11-07 | mass-prior | dedup-fork + timsTOF precursor-mass prior on ranks 2–25 and a mass rank-1 rule (from Gold Apex V22) | 0.479 |
| 2026-11-12 | extlib-fork | the public 0.487 notebook (Gold Apex V22 + 80-epoch scorer ensemble + external spectral libraries), unchanged; inside the noise | 0.487 |
| 2026-11-13 | isomer-rerank | extlib-fork + learned isomer reranker (`RR8_ALPHA = 0.20`); no change, discarded | 0.487 |
| 2026-11-13 | rerank-alpha015 | isomer-rerank with `RR8_ALPHA = 0.15`; no change, discarded | 0.487 |
| 2026-11-18 | network-fork | the public 0.492 notebook (extlib pipeline + test-set network rerank at LAM 0.35), unchanged; inside the noise | 0.492 |
| 2026-11-19 | mist-blend | network-fork + MIST `msg_aug` fingerprint cosine blended 0.5 into ranks 2–25; discarded | 0.486 |
| 2026-11-19 | dreams-blend | network-fork + DreaMS spectrum–tower cosine blended 0.5 into ranks 2–25; discarded | 0.486 |
| 2026-11-26 | virtual-np-fork | the public 0.509 notebook (network pipeline + seven layers, ending in a 47.7M virtual natural-product tier), unchanged; +0.017 | 0.509 |
| 2026-11-30 | three-scorer-vt-fork | the public 0.511 notebook (the 0.509 stack with VT `kmax` 1, a third VT scorer, NPF prior, E180X 1.0), unchanged; inside the noise, kept | 0.511 |
| 2026-12-04 | analog-agree-fork | the public V66AG notebook (parent-spectrum evidence + analog channel + VT × analog agreement), unchanged; public analog-code dataset; +0.008 | 0.517 |
| 2026-12-06 | overlay-icegl-fork | the public 0.520 notebook (V66AG + formula-consensus overlay + ICE/GL), unchanged; +0.003, inside the noise, kept | 0.520 |
| 2026-12-06 | analog-probe | measurement: every list replaced by the analog channel's own top 25 (290 / 400 molecules, dummy elsewhere); above the 0.02 go line | 0.103 |
| 2026-12-14 | neural-swap-fork | the public 0.531 notebook (V66AG + e160 six-model isomer fusion + AN2 analog insert + weak-group rollback + c2a neural rank-1 swap), unchanged; +0.011 | **0.531** |
| 2026-12-14 | an2-all | neural-swap-fork with the AN2 rank-2 analog insert on all eligible molecules (share 0.5 → 1.0); discarded | 0.528 |
| 2026-12-14 | an2-quarter | neural-swap-fork with the AN2 insert on the top quarter of eligible molecules (share 0.5 → 0.25); a tie, discarded | 0.531 |
| 2026-12-14 | an2-all-532 | cosmorin's public 0.532 notebook with the AN2 insert on all eligible molecules (share 0.5 → 1.0); −0.004 against cosmorin's 0.532, discarded | 0.528 |

## Task
[CASMI 2026](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra): rank
up to 25 structures per molecule from its LC-MS/MS spectra (400 molecules, 1213 spectra). Metric:
MRR@25 on the InChIKey connectivity block. Notebook-only, internet off; only the public split is
visible.

## Approach
The current best is ozertuu's public
[CASMI26 · Public LB 0.531 | Neural Rank-1 Swap on](https://www.kaggle.com/code/ozertuu/casmi26-public-lb-0-531-neural-rank-1-swap-on),
[`notebooks/fork531/fork531.ipynb`](../../../notebooks/fork531/fork531.ipynb), byte for byte (23 public datasets plus the
kernel `popwenman/casmi26-scorer-train-v80`). On top of the V66AG stack (the 0.509 stack described below plus
parent-spectrum evidence, an analog channel and a VT × analog agreement bonus) it adds:
- jnliang's e160 six-model isomer fusion over same-formula isomers: ICEBERG 0.25, GLACIER 0.25, V10 0.22, V9 0.10,
  CrossPhys 0.10, V11 0.08, with yunlong's `TOP_NEIGHBOURS = 12`;
- an AN2 rank-2 insert of the analog channel's candidate for the top half of eligible molecules (`direct < 0.80`);
- a weak-group rollback to the pre-overlay snapshot;
- a c2a neural rank-1 swap, capped at 15 molecules.

Before it, the best was a fork of the public notebook
[Enveda CASMI | Virtual NP + E180X 1.1 | LB 0.509](https://www.kaggle.com/code/goodpjw2008/enveda-casmi-virtual-np-e180x-1-1-lb-0-509)
(goodpjw2008; ishankarnick's
[CASMI26 LB 0.509 | 47.7M Virtual Natural Products](https://www.kaggle.com/code/ishankarnick/casmi26-lb-0-509-47-7m-virtual-natural-products)
with E180X 1.1 in place of 1.0),
[`notebooks/fork509/fork509.ipynb`](https://github.com/charleneleong-ai/ai4science/blob/feat/casmi-fork/casmi/notebooks/fork509/fork509.ipynb),
unchanged except `COMMIT_MODE = 'smoke'`. It is the 0.492 network notebook plus seven upstream layers:
- taeyangg4's GNPS external library, FR 3–25 fragment rescorer and P5 tail (an Engine 1 rerun);
- goodpjw2008's APRIOR adduct-pattern prior (LightGBM, ranks 2–25) and UNIQ 1.1 leader checks;
- omerfarukmerey's FR after P5;
- kozykappa's NPX natural-product classifier prior, which may change rank 1;
- E180X 1.1: structures found only in the synthetic `enveda-180` library, and not natural products, go to the end of
  each list;
- ishankarnick's tier of 47.7M virtual natural products (one-step derivatives of the 710k candidate pool), merged with
  margins; rank 1 needs +1.5.

The source's own public ablations run 0.498 (APRIOR + UNIQ) → 0.501 (FR after P5) → 0.505 (NPX) → 0.509 (virtual tier).

Underneath, the 0.492 network notebook
([`fork492`](https://github.com/charleneleong-ai/ai4science/blob/feat/casmi-fork/casmi/notebooks/fork492)) is the
0.487 extlib notebook
([`fork487`](https://github.com/charleneleong-ai/ai4science/blob/feat/casmi-fork/casmi/notebooks/fork487)) plus one
cell, N-1c, run before the external-library overlay. Test spectra are linked when their modified cosine is ≥ 0.6 on
≥ 6 matched peaks. Each of a molecule's top 25 candidates gains w⁴ × Tanimoto to its linked neighbours' top 5. The
new order is z(−log rank) + 0.35 × z(neighbour score). On any exception the submission is left unchanged.
The 0.487 pipeline is popwenman's Gold Apex V22:
- the public spectrum model and an 80-epoch retrain combined as 0.5·z(public) + 0.5·z(retrain);
- romanrozen's timsTOF mass prior;
- a documentation prior on ranks 2–25 with a LOTUS backfill;
- rank-1 promotion from 324,884 external library spectra (Takumu Hata's extlib plus harmonised MassBank).

It all sits on the 0.479/0.477 merged line
([`fork479`](https://github.com/charleneleong-ai/ai4science/blob/feat/casmi-fork/casmi/notebooks/fork479),
[`fork477`](https://github.com/charleneleong-ai/ai4science/blob/feat/casmi-fork/casmi/notebooks/fork477)) and the
pinned 0.465 pipeline
([`fork464`](https://github.com/charleneleong-ai/ai4science/blob/feat/casmi-fork/casmi/notebooks/fork464)):
- library search against train with analog propagation;
- a LightGBM ranker;
- PubChem, PubChemLite, ChEBI and LipidMaps candidates;
- ICEBERG and GLACIER re-scoring;
- a leader-safe neural re-rank and a fragment check on rank 1.

Our own pipeline,
[`kaggle_submission.py`](https://github.com/charleneleong-ai/ai4science/blob/main/casmi/notebooks/kaggle_submission.py)
(best 0.356), is the record of what we built before the forks. Inputs and checkpoints:
[experiment card](https://github.com/charleneleong-ai/ai4science/blob/main/casmi/docs/experiment-card.md);
summary: [report](https://github.com/charleneleong-ai/ai4science/blob/main/casmi/docs/report.pdf).

## Results
Generated by `casmi wandb-sync`.

## Full run log
Generated by `casmi wandb-sync`.

## What we learned
| lever | measured gain |
|---|---|
| the public notebook's library search + ranker in place of our pipeline (v19 → fork-v1) | +0.059 |
| E006 lineage in place of the 0.421 notebook (fork-v1 → e006-fork) | +0.031 |
| PubChemLite in engine 2 + N1A + popularity 0.15 (e006-fork → pubchemlite-fork) | +0.010 |
| proxy re-ordering, fold-safe FPNets, candidate-aware promotion (pubchemlite-fork → data-fork) | +0.009 |
| leader-safe neural re-rank + fragment check on rank 1 (data-fork → merged-fork) | +0.012 |
| documentation prior + leader pin + InChIKey14 dedup on ranks 2–25 (merged-fork → dedup-fork) | +0.002, inside the noise |
| Gold Apex V22 + scorer ensemble + external-library promotion (dedup-fork → extlib-fork) | +0.008, inside the noise |
| test-set molecular-network rerank at LAM 0.35 (extlib-fork → network-fork) | +0.005, inside the noise |
| seven upstream layers ending in a 47.7M virtual natural-product tier (network-fork → virtual-np-fork) | +0.017, the layers' shares not measured by us |
| parent-spectrum evidence + analog channel + VT × analog agreement (virtual-np-fork → analog-agree-fork) | +0.008, inside the noise |
| e160 six-model isomer fusion + AN2 analog insert + weak-group rollback + c2a neural rank-1 swap (overlay-icegl-fork → neural-swap-fork) | +0.011, the stages' shares not measured by us |
| AN2 analog insert on all eligible molecules instead of the top half (neural-swap-fork → an2-all) | −0.003 |
| AN2 analog insert on the top quarter instead of the top half (neural-swap-fork → an2-quarter) | 0.000 |
| AN2 analog insert on all eligible molecules, on the 0.532 notebook (cosmorin's 0.532 → an2-all-532) | −0.004 |
| FPNet in place of fragment explainability | +0.115 |
| popularity shortlist instead of nearest-mass cut | +0.086 |
| GLACIER beside ICEBERG | +0.028 |
| forward-model weights 1.0 instead of 0.5 | +0.029 |
| ICEBERG (on CPU, partial coverage) | +0.024 |
| second PubChem pass with a copied-structure similarity filter (v15 → v19; threshold post hoc) | +0.007 |

**Closed — do not retry:**
- Widening the AN2 rank-2 analog insert to all eligible molecules (an2-all, 0.528 against 0.531; an2-all-532, 0.528
  against 0.532): the lower-confidence half of eligible molecules loses more right answers from rank 2 than it gains,
  on two bases.
- Narrowing the AN2 insert to the top quarter (an2-quarter, 0.531 against 0.531): no change; the share is not a lever
  below the published 0.5.
- Tuning the c2 neural rank-1 swap: 11 public attempts scored the same as or below 0.531 (SOTA delta 2026-12-13).
- Nearest-mass candidate cut: arbitrary among same-formula isomers (0.049).
- Forward-model weights 1.5: no gain over 1.0 (0.346). ICEBERG at 0.5 beside GLACIER 1.0: 0.333 (v21).
- Spectrum-driven second PubChem pass without a filter (v18, 0.353): +0.164 MRR@25 on held-out
  train molecules, +0.004 on the leaderboard. The production FPNet memorised the copied spectra and
  pulled the pass toward the copied structures (median Tanimoto of changed top-1 picks 0.26 → 0.42).
  Skipping candidates with Tanimoto ≥ 0.5 to the copied structure (v19, 894 dropped) took it to 0.356.
- Choosing the second pass with the fold-safe FPNet: it trained on the copied rows of 317 / 400 test
  molecules, so it memorised them too; not submitted.
- GLACIER on `[M+H]+` only: within noise (0.345).
- Surrogate spectra for the forward models: reach 2 / 400 more molecules, below noise; not submitted.
- LightGBM ranker over our own features (FPNet z / rank, popularity, natural-product flags, patents,
  ppm error, isomer count): ties the hand-set score in 5-fold grouped CV on 1,881 held-out train
  molecules (0.296 vs 0.296, Δ +0.001 [−0.007, +0.008]); not submitted.
- PubChem channel over the top 10,000 pass-1 rows instead of 5000 (fork-v2): 0.415, no change.
- Engine-2 weight in the e006 fork's rank fusion 0.8 instead of 0.6 (e006-v3): 0.437, −0.009.
- MIST `msg_aug` fingerprint cosine on ranks 2–25 at weight 0.5 (mist-blend): 0.486 against 0.492. Not retried
  at other weights.
- DreaMS spectrum–tower cosine on ranks 2–25 at weight 0.5 (dreams-blend): 0.486 against 0.492. Neural scorers on
  ranks 2–25 are closed: seed blend, isomer reranker, MIST and DreaMS all lost or did nothing.
- The public 0.451 notebook at its current version 53 (spectra-fork): 0.445. Kaggle serves only the current
  version; upstream's scored version 52 (0.451) is not available to fork.
- A neural spectrum-model re-rank of the final 25 at weight 0.50 (neural-fork): 0.444, −0.022 against the same
  notebook's 0.466 at weight 0.25. The re-rank adds at most +0.001 to the 0.465 base; more weight hurts.
- Analogue propagation across test molecules on ranks 2–25 (analogue-fork, 2026-10-31): 0.477, no change from the
  0.477 base. Anchors with library match ≥ 0.87 boost candidates similar to their leader in molecules at spectral
  cosine ≥ 0.70 (at most 113 / 400 reachable). On labelled natural products such neighbours share structure 46% of
  the time; not enough to move the leaderboard at λ 0.10.
- Seed ensembles of the public spectrum model (seed-blend, 2026-11-06, 0.463 against 0.479): three same-recipe
  retrains on the A100 (16 × 500 steps, about 1 h 26 min each), blended with the public scorer by per-molecule
  z-score at equal weight. The run was healthy (all 400 molecules, 300 with every member scoring). Longer schedules
  had already scored lower in public (40 × 2000 steps: 0.453 against 0.472). Not retried with other weights.
- The timsTOF precursor-mass prior (mass-prior, 2026-11-07, 0.479 against 0.479): romanrozen's layer from popwenman's
  Gold Apex V22 with its constants, alone on our base. Ranks 2–25 lose up to 0.15 when a candidate's exact mass sits
  more than 3 ppm from −1.5 ppm of the neutral precursor mass; an in-band rank 2–3 replaces a leader more than 5 ppm
  off when the best library match is below 0.9. On 2,138 timsTOF train spectra the true structure sits at median
  −1.9 ppm, 99.3% inside the band; on the 12 smoke lists 59 of 288 rank 2–25 candidates fall outside it and the rank-1
  rule moved none. V22's other changes (scorer blend, prior weights, LOTUS backfill) were not tried.
- The virtual-NP fork (virtual-np-fork, 2026-11-26, 0.509 against 0.492): goodpjw2008's public notebook, which scored
  0.509 on its author's account (submission 58838097), forked with one change, `COMMIT_MODE = 'smoke'`
  ([`fork509`](../../../notebooks/fork509), commit [`2db4d87`](https://github.com/charleneleong-ai/ai4science/commit/2db4d87)).
  We had meant to fork the same author's 0.501 notebook, but it had been updated in place to 0.509 and its slug renamed.
  - **Gate, revised after the run:** `gate_fork509.py` failed its first version on two counts. The layers'
    `commit dry run ok` lines are printed only in a `'fast'` commit; in smoke they run for real and print
    `"status": "applied"`, which the revision requires instead. The P5 tail asserts that Engine 1 reran every
    submission molecule, which fails in any smoke commit (12 of 400 are rerun), so the cell keeps its input. The
    revision tolerates only that assertion, and only when the audit shows a 12-molecule commit-mode rerun, 0 errors and
    a passed self-test. Everything else is unchanged, and it still rejects fork492d's outputs. It is post hoc.
  - **Commit-run evidence, on the 12 smoke molecules:** FR 3–25 changed 12 lists; APRIOR applied (lam 0.5), 12 lists
    changed, rank 1 in none; UNIQ 1.1 applied; NPX applied (holdout AUC 0.9999), 10 lists changed; E180X 1.1 applied;
    the virtual tier touched 12 / 400 molecules, 0 merge failures, 12 changed; the external library loaded 322,624
    references, 0 matches.
  - **Result:** submission 58915817 reproduced 0.509, +0.017 over 0.492: clears G1, just outside the ±0.016 noise.
    The seven layers were chosen upstream by public scores, so the selection is not independent of the score, and
    whether the P5 tail ran in the scoring rerun is not visible (a failure would leave its input, so the score would
    be lower, not broken; 0.509 matching the source suggests it ran).
- The 0.531 fork (neural-swap-fork, 2026-12-14, 0.531 against 0.520): ozertuu's public notebook, byte for byte
  ([`fork531`](../../../notebooks/fork531), commit [`c9d9de0`](https://github.com/charleneleong-ai/ai4science/commit/c9d9de0)).
  - **Gate:** written before the run as `gate_fork520.py` with the `[icegl2]` check replaced by e160, `[strat]`, c2
    dry-run and final-file lines. **Post hoc, declared:** the run failed only the inherited formula-consensus
    `[overlay]` check, for a stage this notebook does not have (0 cells mention it); that check was dropped from
    `gate_fork531.py` and `gate_fork532.py` (originals kept as `*.pre_20261213`), and the gate then passed. Smoke run:
    e160 applied (10 lists changed, 1 rank-1 moved, 0 errors), AN2 chose 26 of 53 eligible, `[strat]` 0 changed,
    c2a dry run would fire 0, 400 rows.
  - **Result:** submission 59808513 reproduced 0.531, +0.011 over 0.520 and +0.014 over 0.517: clears G1, just inside
    the noise. PROMOTE; pick A.
- The AN2 share, widened (an2-all, 2026-12-14, 0.528 against 0.531): fork531 with one decoded line changed in the
  packed e160 cell, `round(0.5 * len(_an2_elig))` → `round(1.0 * …)`
  ([`fork531_an2full`](../../../notebooks/fork531_an2full), built with
  [`scripts/an2_share.py`](../../../scripts/an2_share.py)). Nobody had published a test of this share.
  - **Gate, pre-registered:** fork531's gate plus `chosen == eligible > 0` (53 of 53), with the same declared drop.
  - **Result:** submission 59808517 scored 0.528, −0.003. fork520 and fork531 both reproduced their sources exactly,
    so the loss is real on the public split (about one molecule): DISCARD.
- The AN2 share, narrowed (an2-quarter, 2026-12-14, 0.531 against 0.531): the same edit with share 0.25
  ([`fork531_an2q`](../../../notebooks/fork531_an2q)).
  - **Gate, pre-registered:** fork531's gate plus `chosen == round(0.25 * eligible)` (13 of 53); checked before the run
    to fail fork531's outputs (26) and an2-all's (53).
  - **Result:** submission 59827749 scored 0.531, a tie: DISCARD, fork531 stays pick A as the simpler notebook.
- The AN2 share widened on the 0.532 notebook (an2-all-532, 2026-12-14, 0.528 against 0.532): cosmorin's public 0.532
  notebook (fork531's stack plus a `neon17_12arch_fdb` ranks 2–25 fusion) with share 1.0
  ([`fork532_an2full`](../../../notebooks/fork532_an2full)).
  - **Gate, pre-registered:** `gate_fork532.py` (fork531's gate with a required `[neon17_cell39]` line in place of the
    final-file line) plus `chosen == eligible > 0` (53 of 53). The inherited `[overlay]` check was dropped from
    `gate_fork532.py` after it failed fork531 and before this run reached its gate: post hoc, declared.
  - **Result:** submission 59827900 scored 0.528, −0.004 against cosmorin's verified 0.532 (submission 59614013; we
    did not run the unchanged notebook ourselves). It repeats an2-all's loss on a second base: DISCARD.
- The 0.520 fork (overlay-icegl-fork, 2026-12-06, 0.520 against 0.517): kozykappa's public notebook, unchanged
  ([`fork520`](../../../notebooks/fork520), commit [`41cb20a`](https://github.com/charleneleong-ai/ai4science/commit/41cb20a)). It is the V66AG stack plus a
  formula-consensus overlay and an ICE/GL tail (ICEBERG/GLACIER packages from a public reproduction dataset).
  - **Gate, pre-registered:** `gate_fork517_v2.py` plus the overlay's audit line over 400 rows and an `[icegl2]` result
    line; fork517 v2's outputs fail it. Smoke run: the overlay changed 10 lists (1 leader), ICE/GL reranked 11 / 400.
  - **Result:** submission 59417679 reproduced 0.520, +0.003 over 0.517, under one molecule and below G1: KEEP.
    fork517 v2 stays pick A; fork520 carries the same analog rankers, so it adds no compliance hedge.
- The analog reach probe (analog-probe, 2026-12-06, 0.103; a measurement): fork517 with every list replaced by the
  analog channel's own top-25 candidates, or a dummy `C` where it proposes none
  ([`probe_analog`](../../../notebooks/probe_analog), commit [`41be4e2`](https://github.com/charleneleong-ai/ai4science/commit/41be4e2)).
  - **Gate, pre-registered:** fork517 v2's gate on the pre-probe submission, plus the `[probe]` line (290 molecules
    with analogs, 110 dummies, median 23 candidates) and a submission matching it.
  - **Result:** submission 59422009 scored 0.103, against a go line of 0.02 fixed before the run: the channel alone
    carries about 41 rank-1 equivalents over 400. Whether those are molecules fork517 already ranks is not measurable
    from the smoke commit run; the pre-registered insertion test (its top 3 at ranks 2, 4, 6 on fork517) measures it.
- The V66AG fork (analog-agree-fork, 2026-12-04, 0.517 against 0.509): josepedrosolano's public notebook, unchanged
  ([`fork517`](../../../notebooks/fork517), commit
  [`6340051`](https://github.com/charleneleong-ai/ai4science/commit/6340051)). V66AG adds three things:
  - ishankarnick's parent-spectrum evidence;
  - an analog channel, which edits the structures of modified-cosine train neighbours by one or two
    biotransformation steps and ranks the results with a LightGBM ranker;
  - a bonus, `0.5 · (1 + clip(pred, −3, 3)/3)`, for virtual-tier candidates the channel also proposes.
  - **Kernel version 1** failed (`analog dataset not attached`). The source reads the analog code from a private
    dataset, so version 2 attaches ozertuu's public CC0 copy in its place. We can't check that the copy is identical.
  - **Gate, revised after the run:** the pre-registered `gate_fork517.py` failed v2 on three checks written against
    lines V66AG never prints: the ENSEMBLE wording, an analog audit line that `'dump'` mode doesn't print, and a support
    line from a rule that is off. `gate_fork517_v2.py` fixes only those three. It still rejects fork511's outputs.
  - **Evidence:** the analog channel dumped candidates for 290 molecules, and the virtual tier merged on 12 / 400 with
    0 failures. The agreement bonus changed none of the 12 smoke lists.
  - **Result:** submission 59302014 reproduced 0.517, +0.008 over 0.509, about one molecule. That clears G1 but is
    inside the noise, so PROMOTE (final pick A). Three additions at once, none measured alone.
- The 0.511 fork (three-scorer-vt-fork, 2026-11-30, 0.511 against 0.509): ozertuu's public notebook forked with one
  change, `COMMIT_MODE = 'smoke'` ([`fork511`](../../../notebooks/fork511), commit
  [`a0a21ca`](https://github.com/charleneleong-ai/ai4science/commit/a0a21ca)). Against fork509 it changes four things:
  the virtual tier inserts at most one candidate per molecule (`kmax` 10 → 1), its rerank adds a third scorer (the
  notebook's own v80-trained bundle, weight 0.15), an NPF natural-product family prior is applied (lam 0.35), and
  E180X is 1.0 rather than 1.1.
  - **Gate, pre-registered:** `gate_fork511.py` is fork509's gate plus `[npf]` applied; it rejects fork509's own
    outputs. The commit run passed: every layer applied, the virtual tier merged on 12 / 400 molecules with 0 failures.
  - **Result:** submission 59106726 reproduced 0.511, +0.002 over 0.509, about one molecule: inside the noise and
    below G1, so KEEP. Four changes at once, so none is measured on its own.
- The network fork (network-fork, 2026-11-18, 0.492 against 0.487): alex chilton's public notebook, which scored 0.492
  on its author's account (submission 58380172), forked with one change, `COMMIT_MODE = 'smoke'`, because in `'fast'`
  the commit run skips the pipeline and leaves nothing to gate. The gate `gate_fork492.py` ran fork487's gate, then
  required N-1c's own line at LAM 0.35 and no `[n1c] FAILED`. On the 12 smoke molecules: 400 molecules, 391 with
  spectra, 114 with neighbours, 109 edges, 2 lists changed, rank 1 changed in none. Submission 58506761 reproduced
  0.492. The upstream sweep scored 0.487 / 0.487 / 0.488 / 0.492 / 0.484 at LAM 0 / 0.15 / 0.25 / 0.35 / 0.50. So 0.35
  was picked as the best of five, but it has now scored 0.492 on two accounts.
- MIST `msg_aug` on ranks 2–25 (mist-blend, 2026-11-19, 0.486 against 0.492): fork492 plus one cell
  ([`fork492m`](../../../notebooks/fork492m), commit [`2f20d98`](https://github.com/charleneleong-ai/ai4science/commit/2f20d98)).
  - **The cell:** it predicts a 4,096-bit fingerprint from each molecule's positive-mode spectra with coleygroup/MIST
    `48e339b` and the Zenodo 23303289 checkpoint. MIST has no negative ions, so 27 of 400 molecules are skipped. Ranks
    2–25 are reordered by 0.5·z(−log rank) + 0.5·z(cosine), and rank 1 is fixed.
  - **Checks:** under the Kaggle torch 2.10 it reproduced the 2026-11-01 probe's FRIGID-50 Tanimoto (0.385). The gate
    `gate_fork492m.py` saw 11 smoke lists scored and reordered, 0 nulls and rank 1 unchanged.
  - **Reach:** replayed on the 953 natural-product holdout lists, with the shipped scorer's order standing in for the
    pipeline, it reordered 813 lists and moved the true structure in 266, 228 up, for +0.042 offline.
  - **Result:** submission 58539986 scored 0.486, −0.006, inside the noise but lower: discarded. The offline gain was
    reach, not a prediction; that holdout's direction already failed its calibration gate twice.
- DreaMS on ranks 2–25 (dreams-blend, 2026-11-19, 0.486 against 0.492): fork492 plus one cell
  ([`fork492d`](../../../notebooks/fork492d), commit [`e806e94`](https://github.com/charleneleong-ai/ai4science/commit/e806e94)).
  - **The cell:** the frozen DreaMS embedding model (HF roman-bushuiev/DreaMS, MIT) embeds each molecule's
    positive-mode spectra, and a molecule tower embeds each candidate's Morgan fingerprint in the same space. 27 of
    400 molecules have no positive spectra and are skipped. Ranks 2–25 are reordered by 0.5·z(−log rank) +
    0.5·z(cosine), and rank 1 is fixed.
  - **The tower:** [`dreams_tower.py`](../../../scripts/dreams/dreams_tower.py), an MLP trained with symmetric InfoNCE
    on 250,339 `train.parquet` molecules, best validation retrieval MRR 0.571. The host allows official DreaMS
    checkpoints, frozen, with a head trained on competition data (discussion 754610, 5 and 17 Nov).
  - **Reach:** on the 953 natural-product holdout lists it reordered 839 and moved the true structure in 259, 198 up,
    for +0.019 offline (Enveda-180 +0.013, natural products +0.038).
  - **Result:** the gate passed (11 smoke lists, 0 nulls, rank 1 unchanged), and submission 58580239 scored 0.486,
    −0.006: discarded, the same as MIST.
- Heliosli's public "0.495" notebook (fork495h, 2026-11-17, not submitted): the 0.477 merged pipeline plus FRIGID/E1
  de novo candidates, an RR3 isomer reranker, a CV-JOINT ranker and an M5 isomer judgement. It was forked
  byte-identical, and its commit run passed with every stage and overlay done. Kaggle refused the submission
  (`FAILED_PRECONDITION`: "Your Notebook uses non-versioned datasets") on all seven `heliosli/*` datasets. Code
  submissions need versioned datasets, which only the owner can set, and the 0.495 appears only in the title. Two
  fixes came out of the run:
  - `kaggle_chain.sh` now downloads only top-level outputs, 200 per listing page. The notebook's package tree in
    `/kaggle/working` had outlasted the download alarm.
  - This notebook's gate was rewritten after the run, because the first version checked the older 0.477 log's
    wording.
- The extlib fork (extlib-fork, 2026-11-12, 0.487 against 0.479): Hongbin Gu's public notebook, which huichieh ran
  unchanged for 0.487 (submission 58185447), forked with one change, `COMMIT_MODE = 'smoke'`, so the gate sees every
  stage on the 12 visible molecules. The gate `gate_fork487.py` checked the OURS bundle and the ensemble line, the mass
  prior (394 / 400 lists touched), the documentation prior and the extlib stage (324,884 spectra loaded, 0 matches on
  the train-copy smoke molecules). Submission 58272211 reproduced 0.487.
- The isomer reranker (isomer-rerank, 2026-11-13, 0.487 against 0.487): kernel version 2 turns on the notebook's
  learned reranker (`V8 = 'BOTH'`, `RR8_ALPHA = 0.20`), which reorders same-formula isomers on lists whose library
  match is below 0.9. The gate `gate_fork487_v2.py` saw it run on all 400 lists, but the 12 smoke lists are library
  matches, so it reranked none and its reach on the hidden test was not visible. Submission 58292050 scored 0.487, no
  change: discarded. ozertuu's public "[0.500+]" notebook uses these exact settings; its 0.500 is a target, not a score.
  Kernel version 3 (rerank-alpha015, `RR8_ALPHA = 0.15`, submission 58304138) also scored 0.487. Reranker off, 0.20 and
  0.15 all score 0.487, so the weight is not a lever at public-split resolution: closed.
- MIST `msg_aug` encoder for the de novo route (offline, 2026-11-01, no submission): mean fingerprint Tanimoto 0.385 on
  the 50 FRIGID panel molecules against a pre-registered gate of 0.40 (the old `mist_msg.pt`: 0.261). The `noaug`
  control is unusable (0.19 even on its own training spectra), so the source of the gain is not measured. The
  MIST/FRIGID line stays closed.
- An external GNPS + MassSpecGym library ([Zenodo 20042904](https://zenodo.org/records/20042904), offline, 2026-11-01,
  no submission): 3,096 of its 41,210 structures (13,814 spectra) are not already in train, and they match 0 / 400 test
  molecules at cosine ≥ 0.5 within 20 ppm in the same ion mode. Caveat: every visible test spectrum matches train at
  ≥ 0.87, so the visible test looks like train stand-ins, not the hidden test; for novel Enveda-180-like structures
  exact reach is about 0 by construction.
- PubChem promotion at rel > 100 on E006: not run; its public sibling already scored 0.444 against 0.446.
- FRIGID de novo (offline, 2026-10-18, no submission): 0 / 50 exact in the top 10 on Enveda-180 molecules with no
  public spectra, even with the true formula (bar fixed beforehand: 5 / 50). Its MIST encoder's fingerprints reach
  Tanimoto 0.26 to the truth on Enveda spectra (0.63 on MassBank); the decoder is not the bottleneck.
- FRIGID driven by the fold-safe FPNet instead: FPNet's fingerprints are no closer (0.245, own bit space) and use a
  different bit space; retraining a 4096-bit head (est. 10–15 T4 hours) was not justified.
- Excluding the train structure behind a copied spectrum, and similarity filters around it: the copies
  are a property of the visible test (train examples), not the hidden test the leaderboard scores.

## Next
The base is now the 0.531 fork. Both AN2 variants are scored and discarded (0.531 at share 0.25, 0.528 at share 1.0
on the 0.532 notebook), and no further runs are planned: the only known +0.001 is the plain 0.532 notebook, which is
not a medal and carries the most compliance risk (its neon scorers have no training code). A medal needs 0.533 or
more; 1,123 teams share 0.532. The deadline is 2026-12-14 23:59 UTC (15 Dec 10:59 AEDT). The analog insertion test
on fork517 is superseded: the 0.531 notebook already inserts the analog candidate at rank 2. **Final picks** (two, by
2026-12-14 23:59 UTC):
- **pick A: fork531 v1** (0.531, submission 59808513);
- **pick B: fork509 v1** (0.509, submission 58915817), the virtual-NP fork. It carries no analog LightGBM rankers, whose
  training code is unpublished. Since 2026-12-07 the host requires the original training code for every asset
  (topic 762314), and every public stack, this one included, has gaps there, so no pick is clean; fork509 has the
  fewest. fork517 v2 (0.517) drops out.

Both still need ticking on Kaggle's Submissions page; the CLI cannot select them. The extlib
fork's learned isomer reranker scored 0.487 at weights 0.20 and 0.15, so that line is closed. MIST `msg_aug` on
ranks 2–25 scored 0.486 (discarded), and a same-formula holdout has now failed to predict the board twice, so any
further scorer family is judged by one gated submission only. DreaMS in the same slot also scored 0.486, so neural
scorers on ranks 2–25 are closed.
The seed blend (0.463) closed the same-model ensemble route, and the Gold Apex V22 mass prior
alone scored 0.479 (no change). The daily watch of public notebooks runs until the deadline and flags a claim of 0.485
or more. One public notebook puts the public split at about 125 molecules, ±0.016 between submissions by chance
(unverified). The ICEBERG atlas was reviewed on
2026-11-03 and skipped. The one resource left unused by
every public notebook is the [ICEBERG PubChem atlas](https://iceberg-ms.mit.edu/) (predicted spectra for 91.4M PubChem
structures), which the host allowed as a private dataset on 2026-10-28
([discussion 745134](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/745134));
free open pre-built datasets are allowed generally
([753662](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/753662)). Analogue propagation scored 0.477 (no change). No offline panel can rank changes at this
level: sanpier's labelled panel ranks the 0.477 recipe below 0.465, so only the leaderboard measures, at about ±0.010
per comparison. Before the 0.477 fork, the base was the 0.465 data fork. Single settings of the E006 family look tuned (promotion threshold swept upstream,
engine-2 weight 0.8 lost 0.009, forward models already at 1.0, a neural re-rank at weight 0.50 lost 0.021), and the
de novo route failed offline. The public
lineage has gained +0.044 in a week (0.421 → 0.465), so a daily check of new public notebooks, forking any credible
improvement that reproduces, is the cheapest lever left. The leaderboard top is 0.562 (2026-11-25). A fork costs about
2.5–3 GPU hours of the weekly 30 h quota, including the scoring rerun.
