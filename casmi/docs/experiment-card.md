# Experiment card — CASMI 2026 molecule identification

Pattern: [*A generated protein is not a result*](https://rewirebio.io/blog/a-generated-protein-is-not-a-result/),
applied to a retrieve-and-rank campaign. Status as of 2026-12-14 (AEDT): the current best (0.531, +0.011 over 0.520, final pick A) is ozertuu's public 0.531
notebook run byte for byte, [`notebooks/fork531/fork531.ipynb`](../notebooks/fork531/fork531.ipynb); widening its
AN2 analog insert to all eligible molecules scored 0.528 and narrowing it to a quarter 0.531 (both discarded), and the widening on cosmorin's 0.532 notebook scored 0.528 (discarded); the best
before it (0.517, +0.008 over 0.509) is a fork of josepedrosolano's public V66AG notebook, the notebook unchanged and its private analog-code dataset swapped for a public copy, [`notebooks/fork517/fork517.ipynb`](../notebooks/fork517/fork517.ipynb);
the base before it (0.509, +0.017 over 0.492, final pick B) is a fork of goodpjw2008's public 0.509 notebook, unchanged except for a smoke commit run, [`notebooks/fork509/fork509.ipynb`](../notebooks/fork509/fork509.ipynb);
a fork of ozertuu's public 0.511 notebook, [`notebooks/fork511/fork511.ipynb`](../notebooks/fork511/fork511.ipynb), scored 0.511 on 2026-11-30, inside the noise of 0.509 (KEEP, not a pick);
the base before it (0.492, inside the noise of 0.487, final pick B until 2026-12-04) is a fork of alex chilton's public 0.492 notebook, unchanged except for a smoke commit run, [`notebooks/fork492/fork492.ipynb`](../notebooks/fork492/fork492.ipynb);
the base before it (0.487, inside the noise of 0.479) is a fork of Hongbin Gu's public 0.487 notebook, unchanged except for a smoke commit run, [`notebooks/fork487/fork487.ipynb`](../notebooks/fork487/fork487.ipynb);
the base before it (0.479, inside the noise of 0.477) is an unchanged fork of alex chilton's public 0.479 notebook, [`notebooks/fork479/fork479.ipynb`](../notebooks/fork479/fork479.ipynb);
the base before it (0.477) is an unchanged fork of Busya PRIME's public 0.477 notebook, [`notebooks/fork477/merged_fork.ipynb`](../notebooks/fork477/merged_fork.ipynb);
before it (0.465) is an unchanged fork of dmitriigluzdov's public notebook at version 26, [`notebooks/fork464/data_fork.ipynb`](../notebooks/fork464/data_fork.ipynb);
before it (0.456), an unchanged fork of Hongbin Gu's public 0.456 notebook, [`notebooks/fork456/pubchemlite_fork.ipynb`](../notebooks/fork456/pubchemlite_fork.ipynb);
before it (0.446), an unchanged fork of the public E006 notebook,
[`notebooks/fork446/e006_fork.ipynb`](../notebooks/fork446/e006_fork.ipynb); the first fork (0.415) is of the 0.421 notebook,
[`notebooks/fork421/v4n_fork.ipynb`](../notebooks/fork421/v4n_fork.ipynb); our own pipeline (best 0.356) is [`notebooks/kaggle_submission.py`](../notebooks/kaggle_submission.py). History:
[PR #80](https://github.com/charleneleong-ai/ai4science/pull/80); every scored row:
[`verdicts.yaml`](experiments/casmi/verdicts.yaml).

## Target — frozen

| | |
|---|---|
| task | rank up to 25 candidate structures (SMILES) per molecule from its LC-MS/MS spectra |
| metric | MRR@25 on the tautomer-canonical InChIKey connectivity block (first 14 characters) |
| test set | `test.parquet`: 400 molecules, 1213 spectra; answers hidden |
| scored on | the **public** leaderboard split only; the private split is not visible until the competition closes |
| rules | code competition: notebook only, internet off; about 5 submissions a day |

## Current best — virtual-np-fork, public MRR@25 0.509 (PROMOTE; final pick A)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork509` (private), kernel version 1, submission 58915817 (2026-11-26 11:03 AEDT, scored by 17:37 AEDT), commit [`2db4d87`](https://github.com/charleneleong-ai/ai4science/commit/2db4d87); reproduces the source's public 0.509; +0.017 over network-fork, which clears G1 (> +0.005) and is just outside the ±0.016 between submissions, so PROMOTE. It is the sum of seven upstream layers, so no layer's share is measured by us |
| source | [Enveda CASMI \| Virtual NP + E180X 1.1 \| LB 0.509](https://www.kaggle.com/code/goodpjw2008/enveda-casmi-virtual-np-e180x-1-1-lb-0-509) (goodpjw2008; 0.509 on its author's account, submission 58838097), which is ishankarnick's [CASMI26 LB 0.509 \| 47.7M Virtual Natural Products](https://www.kaggle.com/code/ishankarnick/casmi26-lb-0-509-47-7m-virtual-natural-products) with E180X 1.1 in place of 1.0; md5 of the source `b61b13d9dd60a21ff0db8169e990afdd`; one change, `COMMIT_MODE = 'smoke'` (was `'fast'`, which skips the pipeline in the commit run and leaves nothing to gate). We meant to fork goodpjw2008's 0.501 notebook, but its author had updated it in place to this 0.509 version and renamed the slug, so 0.509 was forked. See [`notebooks/fork509/README.md`](../notebooks/fork509/README.md) |
| method | the network-fork pipeline below plus seven upstream layers: taeyangg4's GNPS extlib, FR 3–25 fragment rescorer and P5 Engine 1 rerun tail; goodpjw2008's APRIOR adduct-pattern prior (LightGBM, ranks 2–25) and UNIQ 1.1 leader checks; omerfarukmerey's FR after P5; kozykappa's NPX natural-product classifier prior, which may change rank 1; E180X 1.1, which sends structures found only in `enveda-180` and not natural products to the end of each list; ishankarnick's tier of 47.7M virtual natural products (one-step derivatives of the 710k candidate pool), merged with margins, rank 1 needing +1.5 |
| upstream ablation | the source's own public chain: 0.498 (APRIOR + UNIQ) → 0.501 (FR after P5) → 0.505 (NPX) → 0.509 (virtual tier), each step within about one molecule |
| datasets | 15 plus one kernel source (`popwenman/casmi26-scorer-train-v80`), as listed in [`kernel-metadata.json`](../notebooks/fork509/kernel-metadata.json); `id_no` and `keywords` removed |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:fc720c15545eb096a510e1f085b17fc118387a007599424d953a4f327b71cacf`, NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork509.py` (outside the repo), **revised after the commit run** (see the gates table): `gate_fork477.py` unchanged on the log, every layer `applied`, `VT OVERLAY … merge failures 0`, 400 rows. On the 12 smoke molecules: `[fr3to25]` 12 lists changed; `[aprior]` applied (lam 0.5), 12 lists changed, top-1 changed 0; `[uniq]` 1.1 applied; `[npx]` applied (holdout AUC 0.9999), 10 lists changed; `[e180x]` 1.1 applied; `VT OVERLAY` molecules 12 / 400, merge failures 0, changed 12; `[apex-extlib]` 322,624 references, 0 matches. The revised gate still rejects fork492d's outputs. Outputs: `~/casmi-data/kernel_outputs/fork509_v1` |
| final picks | pick A is this submission (58915817), replacing network-fork. Pick B is network-fork, fork492 v1 (0.492, submission 58506761), which shares none of the seven layers; the dedup fork (fork479 v1, 0.479, 57867559) is dropped as pick B. Both still need ticking on Kaggle's Submissions page; the CLI cannot select them. Deadline 2026-12-14 23:59 UTC (15 December 10:59 AEDT) |

The settings were fixed by the notebook's authors before we ran it; we chose none of them. The layers were chosen
upstream by their public scores, so the selection is not independent of the score.

## Current best — neural-swap-fork, public MRR@25 0.531 (PROMOTE; final pick A)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork531` (private), kernel version 1, submission 59808513 (2026-12-13 23:30 AEDT, scored by 06:52 AEDT 14 Dec), commit [`c9d9de0`](https://github.com/charleneleong-ai/ai4science/commit/c9d9de0); reproduces the source's 0.531 |
| source | [CASMI26 · Public LB 0.531 \| Neural Rank-1 Swap on](https://www.kaggle.com/code/ozertuu/casmi26-public-lb-0-531-neural-rank-1-swap-on) (ozertuu), byte for byte (md5 `d2037071…`), smoke commit as published |
| method | the analog-agree-fork stack plus jnliang's e160 six-model isomer fusion (ICEBERG 0.25, GLACIER 0.25, V10 0.22, V9 0.10, CrossPhys 0.10, V11 0.08; `TOP_NEIGHBOURS = 12`), an AN2 rank-2 analog insert on the top half of eligible molecules, a weak-group snapshot rollback and a c2a neural rank-1 swap (cap 15) |
| datasets | 23 plus the kernel `popwenman/casmi26-scorer-train-v80`; the jnliang datasets are versioned |
| run evidence | gate `~/casmi-data/gates/gate_fork531.py`, written before the run, then **one check dropped after it** (see the gates table). Smoke run: e160 applied, 10 lists changed, 1 rank-1 moved, 0 errors; AN2 26 of 53 eligible chosen (not live in a commit run); `[strat]` weak group 270, 0 changed; c2a dry run would fire 0; VT merge failures 0; 400 rows, 12 with 25 candidates. Outputs: `~/casmi-data/kernel_outputs/fork531_v1` |
| reading | +0.011 over 0.520 and +0.014 over 0.517: clears G1, just inside the ±0.016 noise. The four stages are measured only together. Its assets carry the same undocumented training code as every public stack, so no compliance hedge; fork509 v1 stays pick B |

## Discarded — an2-all, public MRR@25 0.528 (DISCARD)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork531-an2full` (private), kernel version 1, submission 59808517 (2026-12-13 23:30 AEDT, scored by 06:52 AEDT 14 Dec), commit [`c9d9de0`](https://github.com/charleneleong-ai/ai4science/commit/c9d9de0) |
| method | fork531 with one decoded line changed in the packed e160 cell (`_E160_CELL35_Z`, zlib + base64, no checksum): `round(0.5 * len(_an2_elig))` → `round(1.0 * len(_an2_elig))`; [`scripts/an2_share.py`](../scripts/an2_share.py) reproduces the decoded code |
| filter, fixed before the run | `gate_fork531_an2full.py`: fork531's gate plus `an2.eligible > 0` and `chosen == eligible` |
| run evidence | 53 of 53 eligible chosen (fork531: 26); same declared drop of the `[overlay]` check |
| reading | −0.003 against a base that reproduces exactly: a real loss of about one molecule on the public split. Repeated on the 0.532 notebook (an2-all-532 below) |

## Discarded — an2-quarter, public MRR@25 0.531 (DISCARD, a tie)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork531-an2q` (private), kernel version 1, submission 59827749 (pushed 06:55 AEDT 14 Dec, scored by 15:10 AEDT), notebook in commit [`c9d9de0`](https://github.com/charleneleong-ai/ai4science/commit/c9d9de0) |
| method | fork531 with the same decoded edit at share 0.25: `round(0.5 * len(_an2_elig))` → `round(0.25 * len(_an2_elig))`, built by [`scripts/an2_share.py`](../scripts/an2_share.py) |
| filter, fixed before the run | `gate_fork531_an2q.py`: fork531's gate (overlay check already dropped) plus `an2.eligible > 0` and `chosen == round(0.25 * eligible)`; checked before the run to reject fork531's (26) and an2-all's (53) outputs |
| run evidence | 13 of 53 eligible chosen; gate passed |
| reading | 0.531, a tie with fork531: narrowing the share is flat. fork531 stays pick A as the simpler notebook |

## Discarded — an2-all-532, public MRR@25 0.528 (DISCARD)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork532-an2full` (private), kernel version 1, submission 59827900 (commit run from about 23:30 AEDT 13 Dec after waiting for a GPU slot, scored by 15:24 AEDT 14 Dec), notebook in commit [`c9d9de0`](https://github.com/charleneleong-ai/ai4science/commit/c9d9de0) |
| source | cosmorin's public [How to Reach Silver: 0.532 Reproduction](https://www.kaggle.com/code/cosmorin/how-to-reach-silver-casmi26-0-532-reproduction): fork531's stack plus a `neon17_12arch_fdb` ranks 2–25 fusion (KEEP1) whose scorers come from `cosmorin/casmi26-neon-3neural-scorers` (CC0, no training code); cosmorin's submission 59614013 scored 0.532 |
| method | the same decoded edit at share 1.0, in cell 37 |
| filter | `gate_fork532_an2full.py`, written before the run: `gate_fork532.py` (fork531's gate with a required `[neon17_cell39]` line in place of the final-file line) plus `chosen == eligible > 0`. The inherited `[overlay]` check was dropped from `gate_fork532.py` after it failed the fork531 runs and **before** this run reached its gate: post hoc for the gate, declared |
| run evidence | 53 of 53 eligible chosen; gate passed |
| reading | −0.004 against cosmorin's verified 0.532 (we did not run the unchanged 0.532 notebook ourselves, so the base is cosmorin's score). It repeats an2-all's loss on a second base: widening the AN2 insert is closed. AN2 share curve: 0.25 → 0.531, 0.5 → 0.531, 1.0 → 0.528 |

## Kept — overlay-icegl-fork, public MRR@25 0.520 (KEEP, inside the noise of 0.517; not a pick)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork520` (private), kernel version 1, submission 59417679 (2026-12-06 12:56 AEDT, scored by 20:55 AEDT), commit [`41cb20a`](https://github.com/charleneleong-ai/ai4science/commit/41cb20a); reproduces the source's 0.520 |
| source | [CASMI26 LB 0.520 \| V66AG + overlay + ICE/GL](https://www.kaggle.com/code/kozykappa/casmi26-lb-0-520-v66ag-overlay-ice-gl) (kozykappa), byte for byte (md5 `14eaa706…`); cells packed base85 + lzma, decoded and hashed before the run |
| method | the analog-agree-fork stack plus a formula-consensus overlay and an ICE/GL tail (ICEBERG forward spectra + GLACIER scoring, rerank of the top candidates) |
| datasets | 16, including `dmitriigluzdov/casmi26-attributed-v4g-reproduction-assets` for the ICE/GL packages |
| run evidence | gate `~/casmi-data/gates/gate_fork520.py`, **written before the run**: `gate_fork517_v2.py` plus the overlay audit line over 400 rows and an `[icegl2]` result line; fork517 v2's outputs fail it. Smoke run: overlay 10 lists changed (1 leader), 83 matched of 301 unique structures; ICE/GL 63.5 s, reranked 11 / 400, 0 rank-1 isomer swaps; 400 rows |
| reading | +0.003 over 0.517, under one molecule: below G1, inside the noise. Same analog rankers as fork517, so no compliance hedge; fork517 v2 stays pick A, fork509 v1 pick B. Overlay and ICE/GL measured only together |

## Measurement — analog-probe, public MRR@25 0.103 (not a candidate)

| | |
|---|---|
| kernel | `charyeezy/casmi-probe-analog` (private), kernel version 1, submission 59422009 (2026-12-06 15:18 AEDT, scored by 22:12 AEDT), commit [`41be4e2`](https://github.com/charleneleong-ai/ai4science/commit/41be4e2) |
| method | fork517 v2 with each molecule's list replaced by its analog channel's top-25 SMILES, or a dummy `C` where the channel proposes none ([`notebooks/probe_analog`](../notebooks/probe_analog)) |
| filter, fixed before the run | gate `gate_probe_analog.py` (fork517 v2 gate on the pre-probe submission + `[probe]` line with ≥ 200 molecules with analogs + matching dummies, ≤ 25 per list); go line 0.02 |
| run evidence | 290 / 400 molecules with analogs, 110 dummies, median 23 candidates; gate passed |
| reading | 0.103 against the 0.02 go line: the channel alone carries about 41 rank-1 equivalents over 400. Overlap with fork517's lists is **unmeasured** (smoke commit run: 12 full lists); the pre-registered insertion test (top 3 at ranks 2, 4, 6 on fork517) is next |

## Kept — analog-agree-fork, public MRR@25 0.517 (PROMOTE, inside the noise; final pick A)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork517` (private), kernel version 2, submission 59302014 (2026-12-03 23:34 AEDT, scored by 2026-12-04 06:51 AEDT), commit [`6340051`](https://github.com/charleneleong-ai/ai4science/commit/6340051); reproduces the source's 0.517 |
| source | [CASMI26 V66AG](https://www.kaggle.com/code/josepedrosolano/casmi26-v66ag) version 1 (josepedrosolano; 0.517 on its page, team at 0.518) |
| method | the virtual-np-fork stack plus ishankarnick's parent-spectrum evidence; an analog channel (one/two-step biotransformation edits of modified-cosine train neighbours, ranked by a LightGBM ranker, `'dump'` mode); a VT × analog agreement bonus `0.5 · (1 + clip(pred, −3, 3)/3)` on molecules without a direct library match (< 0.80) |
| datasets | 17: the source's public 16, plus [`ozertuu/casmi26-analog-channel`](https://www.kaggle.com/datasets/ozertuu/casmi26-analog-channel) (CC0) in place of the source's private analog-code dataset, **added after kernel version 1 failed** (`analog dataset not attached`); the kernel source `popwenman/casmi26-scorer-train-v80` |
| runtime | image `sha256:fc720c15545eb096a510e1f085b17fc118387a007599424d953a4f327b71cacf`, NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork517.py` was written before the run; v2 failed it on three checks naming lines V66AG never prints. **`gate_fork517_v2.py` was revised after the run** and fixes only those three; it still rejects fork511's outputs. On the smoke run: analog candidates dumped for 290 molecules (panel logit corr 1.0000); virtual tier on 12 / 400 molecules, 0 failed; agreement changed 0 of 12 smoke lists; 400 rows |
| reading | +0.008 over 0.509, about one molecule: clears G1, inside the ±0.016 noise. Three additions at once, none measured alone. The analog rankers ship without training code, a compliance risk pick B (fork509 v1) does not carry |

## Kept — three-scorer-vt-fork, public MRR@25 0.511 (KEEP, inside the noise of 0.509)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork511` (private), kernel version 1, submission 59106726 (2026-11-30 00:58 AEDT, scored by 07:46 AEDT), commit [`a0a21ca`](https://github.com/charleneleong-ai/ai4science/commit/a0a21ca); reproduces the source's 0.511 |
| source | [CASMI26 0.511 \| From Peaks to Structures](https://www.kaggle.com/code/ozertuu/casmi26-0-511-from-peaks-to-structures) (ozertuu; 0.511 in its title) |
| method | the virtual-np-fork stack with four changes: virtual tier `kmax` 10 → 1; a third VT rerank scorer (the notebook's own v80-trained bundle, weight 0.15, beside bgunshui v2 0.125 and ishankarnick x1full 0.375); NPF natural-product family prior (lam 0.35); E180X 1.0 in place of 1.1 |
| datasets | the same 15 as fork509, plus the kernel source `popwenman/casmi26-scorer-train-v80` |
| runtime | image `sha256:9a6bcfda6d03b2cd9aa347ee8c1bae62043328ed0f4afe9bda014e4f8bbf9435`, NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork511.py`, **written before the run**: fork509's gate plus `[npf]` applied (it rejects fork509's outputs). Every layer applied; `VT OVERLAY` `kmax` 1, 12 / 400 molecules, 0 merge failures; 400 rows |
| reading | +0.002 over 0.509, about one molecule: inside the ±0.016 noise and below G1. Four changes at once, none measured alone. Not a final pick |

## Kept — network-fork, public MRR@25 0.492 (PROMOTE, inside the noise; final pick B)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork492` (private), kernel version 1, submission 58506761 (2026-11-18 22:09 AEDT, scored by 03:43 AEDT 19 November), commit [`d1b2393`](https://github.com/charleneleong-ai/ai4science/commit/d1b2393); reproduces the source's public 0.492; +0.005 over extlib-fork, about one molecule of the ~124-molecule public split, inside the ±0.016 between submissions and not strictly above G1 (> +0.005), so PROMOTE as the new base, not a measured gain |
| source | [CASMI26 0.492 \| What Moved the Board: 59 Arms](https://www.kaggle.com/code/alexchilton/casmi26-0-492-what-moved-the-board-59-arms) (alex chilton, version 2, running Rogers Johnson's *casmi26-l4-lam035* unchanged; 0.492 on its author's account, submission 58380172); md5 of the source `30890174c63ee5e202ddbb1eaa8b5323`; one change, `COMMIT_MODE = 'smoke'` (was `'fast'`, which skips the pipeline in the commit run and leaves nothing to gate). See [`notebooks/fork492/README.md`](../notebooks/fork492/README.md) |
| method | the extlib-fork pipeline below plus N-1c, a test-set molecular-network rerank run before the external-library overlay: test spectra linked at modified cosine ≥ 0.6 with ≥ 6 matched peaks; each top-25 candidate gains w⁴ × Tanimoto to its neighbours' top 5; new order z(−log rank) + LAM × z(neighbour score), LAM 0.35; any exception leaves the submission unchanged |
| datasets | 10 plus one kernel source, as listed in [`kernel-metadata.json`](../notebooks/fork492/kernel-metadata.json); `id_no` and `keywords` removed |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:de153e6d303881930c51286216393d56f56b26458d0661350305a1e8144eea01`, NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork492.py` (outside the repo) passed on the commit run: fork487's gate, plus `[n1c] LAM=0.35 TAU=0.6 molecules 400, with spectra 391, with neighbors 114, edges 109, changed lists 2, top1 changed 0, 80s` and no `[n1c] FAILED`; extlib loaded 324,884 spectra, 0 promotions (train-copy smoke molecules). Outputs: `~/casmi-data/kernel_outputs/fork492-v1` |
| upstream sweep | LAM 0 / 0.15 / 0.25 / 0.35 / 0.50 scored 0.487 / 0.487 / 0.488 / 0.492 / 0.484 on its authors' account: 0.35 is the best of five, now reproduced on ours |
| final picks | was pick A from 2026-11-19 (replacing extlib-fork); from 2026-11-26 it is pick B, beside virtual-np-fork (58915817) as pick A, since it shares none of virtual-np-fork's seven layers |

The settings were fixed by the notebook's authors before we ran it; we chose none of them.

## Discarded — dreams-blend, public MRR@25 0.486 (DISCARD)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork492d` (private), kernel version 1, submission 58580239 (2026-11-20 08:31 AEDT, scored by 13:18 AEDT), commit [`e806e94`](https://github.com/charleneleong-ai/ai4science/commit/e806e94); −0.006 against network-fork, inside the noise but lower |
| method | network-fork plus one cell after the APEX overlay: the frozen DreaMS model embeds each positive-mode test spectrum (DreaMS's own preprocessing: top 100 peaks, base-peak relative, precursor first at 1.1), averaged per molecule; a molecule tower embeds each candidate's 4,096-bit Morgan r2 fingerprint in the same space; ranks 2–25 reordered by 0.5·z(−log rank) + 0.5·z(cosine); rank 1 fixed and asserted |
| model | `DreaMS_embedding_model_torchscript.pt` from HF roman-bushuiev/DreaMS (MIT), frozen; tower: MLP 4,096 → 2,048 → 2,048 → 1,024, symmetric InfoNCE, 30 epochs, trained by [`dreams_tower.py`](../scripts/dreams/dreams_tower.py) on the natural-product holdout's train split (250,339 molecules from `train.parquet`), early-stopped on its validation split (957, best retrieval MRR 0.571); both in the private versioned dataset `charyeezy/casmi-dreams-frozen`; the host ruled official DreaMS checkpoints allowed (5 Nov) and confirmed frozen weights plus a head trained on competition data (17 Nov, discussion 754610) |
| checks before submitting | on the natural-product holdout lists ([`dreams_tower.py reach`](../scripts/dreams/dreams_tower.py)) it reordered 839 / 953 and moved the true structure in 259 (198 up, 61 down), +0.019 offline (SE 0.002; Enveda-180 +0.013, natural products +0.038), a reach check only, since that holdout failed its calibration gate |
| run evidence | gate `~/casmi-data/gates/gate_fork492d.py` (outside the repo) passed: fork492's gate, then `[dreams] done: {"molecules": 400, "spectra": 987, "no_positive": 27, "short": 362, "scored": 11, "null": 0, "changed": 11, "top1_changed": 0}` |
| settings | weight 0.5, the ranks 2–25 form and the tower recipe fixed before the run, as for MIST; one change per submission |

## Discarded — mist-blend, public MRR@25 0.486 (DISCARD)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork492m` (private), kernel version 1, submission 58539986 (2026-11-19 15:00 AEDT, scored by 19:59 AEDT), commit [`2f20d98`](https://github.com/charleneleong-ai/ai4science/commit/2f20d98); −0.006 against network-fork, inside the noise but lower |
| method | network-fork plus one cell after the APEX overlay: MIST `msg_aug` predicts a 4,096-bit Morgan fingerprint from each molecule's positive-mode spectra (MIST's own preprocessing; subformulae at 20 ppm against the rank-1 candidate's formula), averaged over spectra; ranks 2–25 reordered by 0.5·z(−log rank) + 0.5·z(cosine); rank 1 fixed and asserted |
| model | coleygroup/MIST `48e339b` with the Zenodo 23303289 checkpoint `mist_msg_aug.ckpt` (md5 `3e92179240e3043733627d720f4b7b86`), MIT, trained on MassSpecGym plus synthetic spectra; packaged in the private dataset `charyeezy/casmi-mist-msg-aug` |
| checks before submitting | under torch 2.10 (the Kaggle image) the cell reproduced the 2026-11-01 probe's FRIGID-50 Tanimoto, 0.385; on the natural-product holdout lists ([`mist_reach.py`](../scripts/holdout/mist_reach.py)) it reordered 813 / 953 and moved the true structure in 266 (228 up, 38 down), +0.042 offline (Enveda-180 +0.022, natural products +0.105), a reach check only, since that holdout failed its calibration gate |
| run evidence | gate `~/casmi-data/gates/gate_fork492m.py` (outside the repo) passed: fork492's gate, then `[mist] done: {"molecules": 400, "no_positive": 27, "short": 362, "scored": 11, "null": 0, "changed": 11, "top1_changed": 0}`; negative control (fork492-v1 outputs) fails it |
| settings | weight 0.5 and the ranks 2–25 form, taken from the 2026-11-14 scorer-options plan before the run; one change per submission |

## Kept — extlib-fork, public MRR@25 0.487 (PROMOTE, inside the noise)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork487` (private), kernel version 1, submission 58272211 (2026-11-12 23:06 AEDT, scored by 03:43 AEDT 13 November), commit [`2dc7d19`](https://github.com/charleneleong-ai/ai4science/commit/2dc7d19); reproduces the source's public 0.487; +0.008 over dedup-fork, one to two molecules of the ~124-molecule public split and inside the ±0.016 between submissions, so PROMOTE as the new base, not a measured gain |
| source | [casmi26-v589-alex0484-extlib](https://www.kaggle.com/code/guhongbin/casmi26-v589-alex0484-extlib) (Hongbin Gu), run unchanged by huichieh for 0.487 (submission 58185447, 2026-11-10); md5 of the source `ec45cc46672d00245bdb6bb0c39712f7`; one change, `COMMIT_MODE = 'smoke'` (was `'fast'`), so the commit run executes every stage on the 12 visible molecules; the scoring rerun is full either way. See [`notebooks/fork487/README.md`](../notebooks/fork487/README.md) |
| method | popwenman's Gold Apex V22, with: the public spectrum model and an 80-epoch retrain (popwenman's public `casmi26-scorer-train-v80` kernel) combined as 0.5·z(public) + 0.5·z(ours); romanrozen's timsTOF mass prior; a documentation prior on ranks 2–25 with a LOTUS backfill; external-library rank-1 promotion (cosine ≥ 0.8, K = 4) against Takumu Hata's extlib (200,724 spectra) plus harmonised MassBank, 324,884 in all |
| datasets | 10 plus one kernel source, as listed in [`kernel-metadata.json`](../notebooks/fork487/kernel-metadata.json); the source's `id_no` and `keywords` removed (a copied `id_no` overrides `id` and makes the push fail with 403) |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7dd9c54116ecd1bcc88817c5469b88387388fade02bfa8bf3fc647d461`, NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork487.py` (outside the repo) passed on the commit run: the fork477 gate, plus `OURS BUNDLE READY`, the ensemble line, mass prior on (394 / 400 lists touched, 447 candidates penalised), documentation prior reordered 12 rows, extlib loaded 324,884 spectra with 0 matches and 0 promotions (the smoke molecules are train copies), no fallback or unexpected `Note: ... exception` line. Outputs: `~/casmi-data/kernel_outputs/fork487-v1` |
| next | kernel version 2 ([`28c5ce3`](https://github.com/charleneleong-ai/ai4science/commit/28c5ce3)), the learned isomer reranker on (`V8 = 'BOTH'`, `RR8_ALPHA = 0.20`), gate `gate_fork487_v2.py`: 0.487 (58292050), no change, discarded; kernel version 3 ([`62b95fb`](https://github.com/charleneleong-ai/ai4science/commit/62b95fb)), `RR8_ALPHA = 0.15`: 0.487 (58304138), no change, discarded; the reranker line is closed |

The settings were fixed by the notebook's authors before we ran it; we chose none of them.

## Kept — dedup-fork, public MRR@25 0.479 (KEEP, inside the noise)

| | |
|---|---|
| kernel | `charyeezy/casmi-fork479` (private), kernel version 1, submission 57867559 (2026-11-01 20:37 AEDT), commit `a719425`; reproduces the source's public 0.479; +0.002 over merged-fork, below G1's +0.005 and inside the source's own run-to-run spread (~0.002), so KEEP: adopted as the base, not a measured gain |
| source | [CASMI26 LB 0.479 \| MIDX Exact Dedup Fill](https://www.kaggle.com/code/alexchilton/casmi26-lb-0-479-midx-exact-dedup-fill) (alex chilton), which runs Baidalin Adilzhan's *casmi26 midx exact dedup fill* unchanged; byte-identical to its version as of 2026-11-01 (md5 `a6871ca326db69f8c4a5caff8d6b7d36`); only [`kernel-metadata.json`](../notebooks/fork479/kernel-metadata.json) differs (our id, private). Vendored in [`notebooks/fork479/README.md`](../notebooks/fork479/README.md) |
| method | the merged-fork pipeline below, then a final layer on ranks 2–25: a documentation prior from `pool_popularity.csv` (PubChem popularity 0.10, spectral-library bonus 0.05 only where the best library match reaches 0.87, natural-product bonus 0.02); the old leader pinned at rank 2 after a fragment-check move; deduplication by the metric's InChIKey14 key, freed slots filled with scored outside candidates. Rank 1 is left to the merged-fork logic |
| datasets | 8, as listed in [`kernel-metadata.json`](../notebooks/fork479/kernel-metadata.json): merged-fork's seven plus `metric/rdkit-2026-3-3-wheel` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7dd9c54116ecd1bcc88817c5469b88387388fade02bfa8bf3fc647d461`, NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork479.py` (outside the repo) passed on the commit run: the merged-fork gate, plus the final layer's log lines: the prior loaded 710,701 pool records and reordered ranks 2–25 in 12 / 12 smoke rows, 0 dedup swaps and 0 outsider fills on the smoke run, no `Note: ... exception` line (no neutral-prior fallback taken). Outputs: `~/casmi-data/kernel_outputs/fork479-v1` |

The settings were fixed by the notebook's authors before we ran it; we chose none of them. The source's own table
shows the same code about 0.002 apart between runs, and two notebooks reported at 0.478 rescored 0.468 and 0.476, so
0.479 is numerically our highest public score but not distinguishable from 0.477.

## Discarded — mass-prior, public MRR@25 0.479 (fork479 kernel version 3)

| | |
|---|---|
| change | romanrozen's timsTOF precursor-mass prior from popwenman's public [Gold Apex V22](https://www.kaggle.com/code/popwenman/casmi26-0482-gold-apex-v22), alone on the v1 notebook, constants unchanged ([`5f8cfb6`](https://github.com/charleneleong-ai/ai4science/commit/5f8cfb6)): ppm = (exact − neutral) / neutral, neutral = median precursor m/z − adduct; ranks 2–25 lose 0.15 · min(1, (\|ppm + 1.5\| − 3) / 5) beyond 3 ppm; an in-band rank 2–3 takes rank 1 from a leader more than 5 ppm off when the best library match is below 0.9. V22's scorer blend, prior weights and LOTUS backfill left out |
| checked before | on 2,138 timsTOF train spectra the true structure sits at median −1.9 ppm, 99.3% within 3 ppm of −1.5, 0.14% beyond 5; on the 12 smoke lists of v1's commit run 59 of 288 rank 2–25 candidates fall outside the band (6 / 12 lists), the rank-1 rule moved none |
| run | submission 58107187 (2026-11-08 10:29 AEDT), scored by 14:52 AEDT; gate `gate_fork479_v3.py` passed (fork479 gate, `MASS PRIOR` on with lists touched, `MASS LEAD` ran, no fallback); rank-1 rule 0 moves on the commit run |
| result | 0.479, no change against 0.479: DISCARD |
| fixed before seeing the score | V22's constants, the gate, the bar (≥ 0.485) |

## Discarded — seed-blend, public MRR@25 0.463 (fork479 kernel version 2)

| | |
|---|---|
| change | on ranks 2–25, the neural score is the mean per-molecule z-score of four scorers: the public v1 spectrum model and three retrains of it; the other neural columns are averaged and a candidate keeps a neural score only where all four scored it ([`b9627b0`](https://github.com/charleneleong-ai/ai4science/commit/b9627b0)) |
| retrains | sanpier's public kit `casmi_spectrum_model_v1` read in full, run unchanged except the shipped `normalized_smiles` alias fix and the seed (20261101–3); 16 × 500 steps holdout then a 16-epoch refit, on the shared A100 (about 1 h 26 min each, 2,430,328 spectra, 273,833 molecules); holdout 0.481 / 0.487 / 0.465 against the public model's 0.484; private dataset `charyeezy/casmi26-seed-scorers` |
| run | submission 58046573 (2026-11-06 16:14 AEDT), scored by 21:03 AEDT; gate passed (all three seeds ran, one `SEED BLEND applied` line, no fallback); 400 molecules, 688 exported rows, 300 with every member scoring; Spearman to the public scorer 0.913 / 0.933 / 0.928 |
| result | 0.463, −0.016 against 0.479, beyond the ±0.010 noise: DISCARD |
| fixed before seeing the score | equal weights, the shipped schedule (longer schedules had scored 0.453 and 0.460 in public), the gate |

## Previous best — merged-fork, public MRR@25 0.477

| | |
|---|---|
| kernel | `charyeezy/casmi-merged-fork` (private), kernel version 1, submission 57822991 (2026-10-31), commit `c467db3`; reproduces the source's public 0.477; +0.012 over data-fork, above the ±0.005 noise (G1: PROMOTE) |
| source | [LB 0.477 · Two 0.472 Fixes, Merged the Right Way](https://www.kaggle.com/code/busyaprime/lb-0-477-two-0-472-fixes-merged-the-right-way) (Akmal Xodarev, Busya PRIME), byte-identical to its current version as of 2026-10-28 (md5 `74efef20daa877c43243024d830ef032`), the version its page reports at public 0.477; only [`kernel-metadata.json`](../notebooks/fork477/kernel-metadata.json) differs (our id, private). Vendored with its version table in [`notebooks/fork477/README.md`](../notebooks/fork477/README.md) |
| method | runs the pinned 0.465 data-fork pipeline once, then stacks two public changes that each showed 0.472: (1) alex chilton's leader-safe neural re-rank, reciprocal-rank fusion of each molecule's final 25 with the spectrum model at weight 0.25 for rank 1 and 0.75 for ranks 2–25; (2) Roman Tamrazov's Spectral Parallax fragment check, which may replace rank 1, its leader moves taken from the 0.50 (V2) order and merged as `[P0, V0]` + the rest of the CUSTOM order. Candidate sets never change |
| datasets | 7, as listed in [`kernel-metadata.json`](../notebooks/fork477/kernel-metadata.json): `sanpier/casmi-spectrum-model-v1`, `sanpier/catalogue-experiment-saner`, `dmitriigluzdov/casmi26-{fold-safe-fpnet, natural-product-knowledge-table, natural-product-panel-benchmark, pubchem-popularity-prior, attributed-v4g-reproduction-assets}` (the same seven as neural-fork) |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:9a6bcfda6d03b2cd9aa347ee8c1bae62043328ed0f4afe9bda014e4f8bbf9435` (the source's own GPU image, newer than the one our other forks pin), NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork477.py` (outside the repo) passed on the commit run: the 0.465 pipeline's checks from its stage logs, both layer reports written, the fragment check not skipped, 400 rows with the 12 smoke molecules full |

The settings were fixed by the notebook's authors before we ran it; we chose none of them. Both stacked
changes were scored on the public leaderboard upstream (0.472 each, 0.477 merged), so 0.477 may be
optimistic on the private split.

**Discarded — analogue-fork, public MRR@25 0.477** (fork477 v3, kernel version 2, submission 57826104, commit `cfabe09`). One cell after the
merge adds analogue propagation across test molecules, allowed by the host on 2026-10-26 (discussion
752297): molecules whose leader has a library match ≥ 0.87 are anchors; for every other molecule whose
spectra reach cosine ≥ 0.70 with an anchor, candidates below rank 1 gain 0.10 × cosine × Tanimoto(candidate,
anchor leader). Rank 1 and the candidate set never change. At most 113 / 400 visible-test molecules have
such a neighbour. Fixed **before** submission. Gate `gate_fork477_v3.py` passed: the stage applied, and no
leader or candidate set changed against `submission_pre_analogue.csv`. It scored 0.477 (2026-10-31),
identical to the base: no measurable effect at λ 0.10, discarded. The hidden rerun's logs are not visible,
so whether few lists moved or the moves did not matter is not established.

## Earlier best — data-fork, public MRR@25 0.465

| | |
|---|---|
| kernel | `charyeezy/casmi-data-fork` (private), kernel version 1, submission 57588653 (2026-10-24); +0.009 over pubchemlite-fork, above the ±0.005 noise (G1: PROMOTE) |
| source | [CASMI 26: The Data Behind Spectra to Structures](https://www.kaggle.com/code/dmitriigluzdov/casmi-26-the-data-behind-spectra-to-structures) (dmitriigluzdov), version 26, byte-identical as of 2026-10-24 (md5 `4edf7f5dbb3bee2aff0cc52f63961388`); only [`kernel-metadata.json`](../notebooks/fork464/kernel-metadata.json) differs (our id, private). Vendored with its version table in [`notebooks/fork464/README.md`](../notebooks/fork464/README.md) |
| lineage | the 0.456 PubChemLite recipe (our pubchemlite-fork) → GLACIER proxies kept where ICEBERG scores exist, joint ICEBERG+GLACIER re-ordering of proxy-covered lists (0.464) → five fold-safe FPNets in the PubChem channel plus a sixth PubChem slot at rank 24 (0.464) → candidate-aware rank-1 PubChem promotion (Saner Turhaner, 0.465 upstream). Kaggle serves only version 26, which was not scored upstream; we reproduced only the endpoint |
| datasets | 5 of the author's datasets attached unchanged, as listed in [`kernel-metadata.json`](../notebooks/fork464/kernel-metadata.json): `dmitriigluzdov/casmi26-{fold-safe-fpnet, natural-product-knowledge-table, natural-product-panel-benchmark, pubchem-popularity-prior, attributed-v4g-reproduction-assets}` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7dd9c54116ecd1bcc88817c5469b88387388fade02bfa8bf3fc647d461` (the same GPU image as the other forks), NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork451.py` (outside the repo) passed on the commit run: output 400 rows; 12 smoke molecules full; ICEBERG and GLACIER scored 11 each |

The settings were fixed by the notebook's authors before we ran it; we chose none of them. Its lineage
was scored on the public leaderboard upstream, so 0.465 may be optimistic on the private split.

## Sixth fork — neural-fork, public MRR@25 0.444 (discarded)

| | |
|---|---|
| kernel | `charyeezy/casmi-neural-fork` (private), kernel version 1, submission 57615727 (2026-10-25); [`notebooks/fork466/neural_fork.ipynb`](../notebooks/fork466/neural_fork.ipynb), vendored in commit `2a2411c`, edited in `9ae5247` |
| source | [PubChem + Neural025 — LB 0.466](https://www.kaggle.com/code/sanpier/pubchem-neural025-lb-0-466) (Saner Turhaner), vendored byte-identical to its current version as of 2026-10-25 (md5 `af68cfeeb06a251186cf043684ca3be2`, before our edit); [`kernel-metadata.json`](../notebooks/fork466/kernel-metadata.json) sets our id, private, and drops an empty dataset entry. Vendored with its version table in [`notebooks/fork466/README.md`](../notebooks/fork466/README.md) |
| method | runs a frozen 0.465 baseline, then re-orders each molecule's final 25 by reciprocal-rank fusion `1/(3 + baseline_rank) + w/(3 + neural_rank)` with a separately trained spectrum model (`sanpier/casmi-spectrum-model-v1`); candidate sets never change. Upstream `w = 0.25` scored 0.466; the current version carries 0.15, not scored upstream |
| change | one: `NEURAL_WEIGHT` 0.50 (cells 1 and 9), fixed **before** submission |
| datasets | 7, as listed in [`kernel-metadata.json`](../notebooks/fork466/kernel-metadata.json): `sanpier/casmi-spectrum-model-v1`, `sanpier/catalogue-experiment-saner`, `dmitriigluzdov/casmi26-{fold-safe-fpnet, natural-product-knowledge-table, natural-product-panel-benchmark, pubchem-popularity-prior, attributed-v4g-reproduction-assets}` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7d…a461` (the same GPU image as the other forks), NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_neural.py` (outside the repo) passed on the commit run: output 400 rows; 12 smoke molecules full; ICEBERG and GLACIER scored 11 each; the neural stage at weight 0.5 re-ordered all 12 smoke molecules and changed top-1 on 2 |
| result | 0.444: −0.022 against `w = 0.25` upstream and −0.021 against data-fork's 0.465, which stays the best; discarded. The neural re-rank adds at most +0.001 to the 0.465 base; more weight hurts |

## Earlier best — pubchemlite-fork, public MRR@25 0.456

| | |
|---|---|
| kernel | `charyeezy/casmi-pubchemlite-fork` (private), kernel version 1, submission 57435777 (2026-10-20); reproduces the source's public 0.456 exactly; +0.010 over e006-fork |
| source | [casmi26-v465-v15-pop015](https://www.kaggle.com/code/guhongbin/casmi26-v465-v15-pop015) (Hongbin Gu), byte-identical as of 2026-10-20 (md5 `9d1ab164357187405aa67fd1335d081d`); only [`kernel-metadata.json`](../notebooks/fork456/kernel-metadata.json) differs (our id, private). Vendored with its lineage table in [`notebooks/fork456/README.md`](../notebooks/fork456/README.md) |
| lineage | the 0.451 base (E006 + `rel > 150` + `rank2` hedge + standardised ChEBI/LIPID MAPS candidates) → PubChemLite structures in engine 2's library (0.455) → N1A: GLACIER proxy scores from other adducts for molecules without an `[M+H]+` spectrum → PubChem popularity weight 0.25 → 0.15 (0.456). Step scores are the author's public ones; we reproduced only the endpoint |
| ranker | as e006-fork: engine 1 `ranker_v4b.pkl` (160 features, 4 boosters); engine 2 rankers fitted in the notebook; none retrained by us |
| datasets | 15 public datasets attached unchanged, as listed in [`kernel-metadata.json`](../notebooks/fork456/kernel-metadata.json), including `franciscoangulo/casmi26-pubchemlite-cc0-candidate-fingerprints` (the PubChemLite candidates), `sergiomalv/casmi-chebi-lmsd-structures`, `prvsiyan/coconut-casmi26-candidates`, `megayak/casmi26-simulated-ranker-rows`, `ahmedberatozer/casmi26-{fpnet-full1, glacier, iceberg, pubchem-tier, v2-pool, v3-models, v4b-models}` and `metric/rdkit-2026-3-3-wheel` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7dd9c54116ecd1bcc88817c5469b88387388fade02bfa8bf3fc647d461` (the same GPU image as the other forks), NVIDIA T4, internet off |
| run evidence | gate passed on the commit run (about 1190 s): ranker 160 features / 4 boosters; errors 0; ICEBERG and GLACIER scored 11 smoke molecules each; output 400 rows |

The settings were fixed by the notebook's authors before we ran it; we chose none of them. The
popularity weight 0.15 was chosen on the public leaderboard upstream, so 0.456 may be optimistic on the
private split.

## Earlier best — e006-fork, public MRR@25 0.446

| | |
|---|---|
| kernel | `charyeezy/casmi-e006-fork` (private), kernel version 2, submission 57298936; reproduces the source's public 0.446 exactly |
| source | [CASMI26 \| E006 + PubChem Promo rel>150 \| LB 0.446](https://www.kaggle.com/code/seyitkaangunes/casmi26-e006-pubchem-promo-rel-150-lb-0-446), byte-identical as of 2026-10-17 (md5 `9829a9667030e7044027f0cd33fd7f5d`); only [`kernel-metadata.json`](../notebooks/fork446/kernel-metadata.json) differs (our id, private, the GPU image) |
| lineage | flexonafft v80 recipe (public 0.436) → E006: engine-2 rank fusion with the `rank2` hedge, ChEBI/LipidMaps candidates, simulated ranker rows (0.442) → PubChem promotion's structure-evidence clause at `rel > 150` instead of 250 (0.446) |
| ranker | engine 1: `ranker_v4b.pkl`, public LightGBM ranker, 160 features, 4 boosters; engine 2: two gradient-boosted rankers fitted in the notebook; none retrained by us |
| datasets | 16 attached unchanged, as listed in [`kernel-metadata.json`](../notebooks/fork446/kernel-metadata.json): `prvsiyan/casmi26-ranker-features`, `prvsiyan/casmi26-fp-models-v2`, `dmitriigluzdov/casmi26-pubchem-popularity-prior`, `megayak/casmi26-simulated-ranker-rows`, `ahmedberatozer/casmi26-{fpnet-full1, glacier, iceberg, pubchem-tier, v2-pool, v3-models, v4b-models}`, `prvsiyan/chebi-lipidmaps-casmi26`, `prvsiyan/coconut-casmi26-candidates`, `hengck23/hengck23-dreams-enveda-casmi26`, `metric/rdkit-2026-3-3-wheel`, `eveliaveldrine/rdkit-wheels` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7dd9c54116ecd1bcc88817c5469b88387388fade02bfa8bf3fc647d461` (the one fork-v1 uses), NVIDIA T4, internet off |
| run evidence | gate `~/casmi-data/gates/gate_fork446.py` (outside the repo) passed on the commit run (1183 s): engine ready; ranker 160 features / 4 boosters; base errors 0; ICEBERG scored 11 / 12 and GLACIER 11 / 11 smoke molecules; engine-2 cell applied on 400 rows; output 400 rows. Hidden-test scoring took about 4 h |
| failed attempt | kernel version 1 kept the source's metadata, which names Kaggle's CPU image (`gcr.io/kaggle-images/python`): the notebook's preflight failed (`nvidia-smi` exit 12, no GPU) and it was not submitted |

The settings were fixed by the notebook's authors before we ran it; we chose none of them. Its
author selected `rel > 150` on the public leaderboard (a sweep on two base pipelines), so 0.446 may be
optimistic on the private split. One setting has been changed since: kernel version 3 (e006-v3)
set the engine-2 weight in the final rank fusion, `ALPHA` in cell 35, to 0.8 instead of 0.6 (a one-byte
change); its gate passed (ranker 160 / 4, errors 0, ICEBERG and GLACIER 11 smoke molecules each) and it
scored 0.437 (submission 57310111), −0.009: discarded. The
[2026-10-17 SOTA sweep](../reports/2026-10-17-casmi-sota-sweep.md) then named the host-approved FRIGID de novo
model as the next lever; it was closed offline (below).

## Third fork — spectra-fork, public MRR@25 0.445 (discarded)

| | |
|---|---|
| kernel | `charyeezy/casmi-spectra-fork` (private), submission 57311145; [`notebooks/fork451/spectra_fork.ipynb`](../notebooks/fork451/spectra_fork.ipynb) |
| source | [CASMI 26: From Spectra to Structures](https://www.kaggle.com/code/dmitriigluzdov/casmi-26-from-spectra-to-structures) (dmitriigluzdov), forked unchanged at its current version 53 (md5 `951a34f88affa3b89d7fdefc166e60f5`). Its own table reports 0.451 at version 52 (E006 + depth-7 engine-2 rankers + standardised ChEBI/LIPID MAPS candidates); Kaggle serves only version 53, which adds ranker seeds |
| datasets | the author's 4, as listed in [`kernel-metadata.json`](../notebooks/fork451/kernel-metadata.json): `dmitriigluzdov/casmi26-{attributed-v4g-reproduction-assets, natural-product-knowledge-table, natural-product-panel-benchmark, pubchem-popularity-prior}` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7d…a461` (GPU), NVIDIA T4, internet off |
| result | 0.445, inside the noise of 0.446 and 0.006 below the reported 0.451; discarded. Whether version 53's seeds or non-reproduction explain the gap is not established |

## Prior best — fork-v1, public MRR@25 0.415

| | |
|---|---|
| kernel | `charyeezy/casmi-v4n-fork` (private), kernel version 1, submission 57288940 |
| source | [CASMI26 \| v4n Fusion + PubChem on public 0.421](https://www.kaggle.com/code/huseyinemreaksoy/casmi26-v4n-fusion-pubchem-on-public-0-421) (public score 0.421), byte-identical as of 2026-10-13; only [`kernel-metadata.json`](../notebooks/fork421/kernel-metadata.json) differs (our id, private) |
| ranker | `ranker_v4b.pkl`: public LightGBM ranker, 160 features, 4 boosters; not retrained |
| datasets | attached unchanged: `prvsiyan/casmi26-fp-models-v2`, `dmitriigluzdov/casmi26-fold-safe-fpnet`, `dmitriigluzdov/casmi26-pubchem-popularity-prior`, `prvsiyan/casmi26-ranker-features`, `megayak/casmi26-simulated-ranker-rows`, `ahmedberatozer/casmi26-{fpnet-full1, glacier, iceberg, pubchem-tier, v2-pool, v3-models, v4b-models}`, `prvsiyan/chebi-lipidmaps-casmi26`, `prvsiyan/coconut-casmi26-candidates`, `metric/rdkit-2026-3-3-wheel` |
| runtime | image `gcr.io/kaggle-private-byod/python@sha256:37c64f7dd9c54116ecd1bcc88817c5469b88387388fade02bfa8bf3fc647d461`, NVIDIA T4, internet off |
| run evidence | commit run 1286 s; ranker loaded; base lists 0 errors; PubChem join injected 600 rows in 12 smoke molecules, 0 failures; GLACIER scored 11 / 12 smoke molecules |

The fork's settings were fixed by its author before we saw any result; we chose none of them after
scoring. Its one change so far, `PC_N1=10000` (fork-v2), was chosen from our recall probe (255 against
236 / 280 held-out answers) before it was submitted, and scored 0.415: no change, discarded.

## Offline experiments — no submission

**MIST `msg_aug` encoder probe, FAIL (2026-11-01).** Run on an A100 80 GB, about 21:30 AEDT; notes:
[`research_notes/2026-11-01-mist-msg-aug/notes.md`](../research_notes/2026-11-01-mist-msg-aug/notes.md).

| | |
|---|---|
| models | `mist_msg_aug.ckpt` and `mist_msg_noaug.ckpt` from [Zenodo 23303289](https://zenodo.org/records/23303289) (md5 `3e921792…` and `80594e4d…`, both matching the record); [coleygroup/MIST](https://github.com/coleygroup/MIST) at `48e339be` |
| sample | the same 50 Enveda-180 FRIGID targets as below, plus the two 40-spectrum check samples; 2 of 130 spectra had no annotated peaks and stay in the denominator |
| gate | mean fingerprint Tanimoto ≥ 0.40 on the 50 FRIGID molecules (4096-bit Morgan r2), **fixed before the run** |
| result | `msg_aug` 0.385 (median 0.336, SE 0.022, 17 / 50 at ≥ 0.4), against 0.261 for the old `mist_msg.pt`: 0.015 short, so FAIL; the MIST/FRIGID line stays closed. Reopening it would be a post-hoc decision |
| control | `noaug` is unusable: 0.19 even on its own training spectra (`aug`: 0.86), saved at step 30,000 against 430,965; how much of the gain is the synthetic data rather than code or training length is not measured |

**External GNPS + MassSpecGym library, reach 0 (2026-11-01).** [Zenodo 20042904](https://zenodo.org/records/20042904)
(CC BY 4.0) holds 41,210 structures; 3,096 of them (13,814 spectra) are not already in `train.parquet`, which holds
221k GNPS, 102k MassBank and 92k MoNA spectra. Those 3,096 match **0 / 400** test molecules at cosine ≥ 0.5 within
20 ppm in the same ion mode, so it was dropped without a submission. Caveat: every visible test spectrum matches train
at ≥ 0.87, so the visible test looks like train stand-ins rather than the hidden test; for novel Enveda-180-like
structures exact reach is about 0 by construction.

The two below ran on 2026-10-18 on an Apple M5 (PyTorch 2.6.0, MPS), outside Kaggle; nothing was submitted.
Full record: `~/casmi-data/frigid/RESULTS.md` (outside the repo).

**FRIGID de novo, NO-GO.**

| | |
|---|---|
| models | FRIGID-base: `mist_msg.pt` encoder (MIST-MSG) + `DLM.ckpt` decoder from the official pretrained checkpoints, config `spec2mol_benchmark_msg.yaml` (FP threshold 0.187, up to 10 formula-matched candidates in 100 attempts); a substitute NGBoost token-length model we trained (the release ships none), with the 50 targets removed |
| sample | 50 Enveda-180 molecules with an `[M+H]+` spectrum and no spectra in any other library, drawn with `numpy.default_rng(0)` from 165,122 eligible; 0 excluded; the most-peaked spectrum of each |
| bar | top-10 exact (InChIKey-14) ≥ 5 / 50 with the **true** formula, **fixed before the run** |
| result | 0 / 50 at top 1, 5 and 10; mean max Tanimoto of the top 10 to the answer 0.230; 50 / 50 spectra returned 10 candidates |
| validity | 3588 / 3819 generations valid (94%, a lower bound: early stopping counts unchecked samples of the last batch as invalid); 35 s per spectrum |
| diagnostics, **post hoc** | MIST predicted-fingerprint Tanimoto 0.26 on the 50 (0.25 on 40 random Enveda-180 spectra) against 0.63 on 40 MassBank spectra; the decoder fed the true fingerprint recovers 49 / 50 at top 1, inflated because its 230M-structure pretraining probably includes these compounds. The encoder is the bottleneck |
| declared deviations | the substitute token model; subformulae assigned at 20 ppm (repo default 15) for timsTOF; MIST-MSG chosen over MIST-CANOPUS before the run; the predicted-formula step skipped once the true-formula bound scored 0 |

**FPNet as FRIGID's encoder, closed.** The fold-safe FPNet (`dmitriigluzdov/casmi26-fold-safe-fpnet`,
`fpnet_fold0.pt`) was checked as a replacement for MIST. Only 10 of the first 50 molecules are held out
of its training, so a new paired sample was drawn: 50 of the 32,993 eligible molecules in its held-out
fold, none overlapping the first 50, with MIST re-run on the same spectra. The gates for running the
FRIGID decode were set in the check's protocol: FRIGID's 4096-bit radius-2 Morgan space and mean
Tanimoto ≥ 0.45. Both failed:

| fingerprint vs truth, n = 50 held out | mean Tanimoto |
|---|---:|
| MIST-MSG, 4096-bit Morgan (FRIGID's space) | 0.268 |
| FPNet, own 10,226-bit space | 0.245 |
| FPNet mapped to 4096-bit Morgan (only 1,464 of 4,096 ECFP4 bits kept) | 0.180 |

FPNet beat MIST on 4 / 50 molecules in the shared space. **Post hoc**, after those numbers: the best
global thresholds (0.254 own space, 0.208 mapped, MIST 0.269), the oracle top-k bits, the trained-on vs
held-out comparison (0.235 vs 0.245), and a 50-way retrieval in which FPNet ranks the truth first for 42 / 50
against MIST's 12 / 50, showing it learned to rank rather than to reconstruct bits. Retraining a
4096-bit head was estimated at 10–15 T4 hours and not run; the decode step was never reached.

## Inputs to our own pipeline

| input | identity | used for |
|---|---|---|
| `train.parquet` (competition) | 275,798 unique structures | candidates; copied-spectrum detection |
| [`casmi26-pubchem-tier`](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-pubchem-tier) | 105,875,489 structures; updated 2026-09-23 | candidates |
| [`casmi26-pubchem-popularity-prior`](https://www.kaggle.com/datasets/dmitriigluzdov/casmi26-pubchem-popularity-prior) | row-aligned with the tier; PubChem Extras 2026-09-27; updated 2026-10-05 | shortlist and prior |
| [`casmi26-v2-pool`](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-v2-pool) | `fp_bits.npy`, 10,226 selected bits; updated 2026-09-21 | FPNet fingerprints |

**Not pinned:** Kaggle attaches each dataset at its latest version. The dates above identify what
the scored runs used; a dataset updated later would change a re-run silently.

## Models and tools — exact

| component | checkpoint / version | source |
|---|---|---|
| FPNet (spectrum → fingerprint) | `fpnet_full1.pt` + `fpnet_0.pt` (FPNet A), logits averaged | [`casmi26-fpnet-full1`](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-fpnet-full1) (2026-09-29), [`casmi26-v4b-models`](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-v4b-models) (2026-09-26) |
| ICEBERG (forward model) | ICEBERG 2.1, MassSpecGym `msg_all`: `ckpt/gen.pt`, `ckpt/inten.pt` | [`casmi26-iceberg`](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-iceberg) (2026-09-26) |
| GLACIER (forward model) | `ckpt/glacier.pt`, MassSpecGym checkpoint | [`casmi26-glacier`](https://www.kaggle.com/datasets/ahmedberatozer/casmi26-glacier) (2026-09-28) |
| spectrum model (neural re-rank, merged-fork) | `sanpier/casmi-spectrum-model-v1`, a separately trained spectrum model; RRF weight 0.25 for rank 1, 0.75 for ranks 2–25 | [`sanpier/casmi-spectrum-model-v1`](https://www.kaggle.com/datasets/sanpier/casmi-spectrum-model-v1), attached at its latest version |
| fragment check (merged-fork) | Spectral Parallax (Roman Tamrazov): untrained, MetFrag-style fragment re-scorer, code inside the notebook; may replace rank 1 | [`notebooks/fork477/merged_fork.ipynb`](../notebooks/fork477/merged_fork.ipynb) |
| RDKit | 2026.3.3 in the notebook; 2025.03.6 inside the forward-model subprocesses (their requirement) | [`metric/rdkit-2026-3-3-wheel`](https://www.kaggle.com/datasets/metric/rdkit-2026-3-3-wheel); ICEBERG's wheels |
| runtime | Python 3.12, image `gcr.io/kaggle-private-byod/python@sha256:37c64f7d…a461`, NVIDIA T4 | [`kernel-metadata.json`](../notebooks/kernel-metadata.json) |

FPNet full1 was **trained on all of train**, including the train rows the test spectra copy (see
below). No model here was trained or fine-tuned by this work; every weight is a public checkpoint, and the
fragment check has none.

## Budget — every attempt in the denominator

- **47 submissions, 47 scored, 0 rejected, plus one refused at submission** (fork495h, below). 19 from our own pipeline, one an identical re-run of v19
  to measure noise (0.353 vs 0.356); every one is in the
  [score table](https://github.com/charleneleong-ai/ai4science/pull/80), including those not kept
  (0.049, 0.254, 0.345, 0.346), plus v18 (0.353, within noise), v19 (0.356, kept), v20 (0.354) and v21 (0.333) in
  [PR #85](https://github.com/charleneleong-ai/ai4science/pull/85). Two from the 0.421 fork: fork-v1
  (0.415, 57288940) and fork-v2 (0.415, 57290631, discarded). Two from the E006 fork: e006-fork
  (0.446, 57298936, kernel version 2) and e006-v3 (0.437, 57310111, kernel version 3, discarded). One
  from the 0.451 notebook: spectra-fork (0.445, 57311145, discarded). One from the 0.456 notebook:
  pubchemlite-fork (0.456, 57435777, kernel version 1, promoted). One from the version-26 notebook:
  data-fork (0.465, 57588653, kernel version 1, promoted). One from the 0.466 neural re-rank notebook:
  neural-fork (0.444, 57615727, kernel version 1, discarded). One from the 0.477 notebook: merged-fork
  (0.477, 57822991, kernel version 1, promoted); its kernel version 2, analogue-fork (0.477, 57826104, discarded).
  Three from the 0.479 notebook: dedup-fork (0.479, 57867559, kernel version 1, kept within the noise), its kernel
  version 2, seed-blend (0.463, 58046573, discarded), and kernel version 3, mass-prior (0.479, 58107187, discarded). One from the 0.487 notebook: extlib-fork (0.487,
  58272211, kernel version 1, promoted) and isomer-rerank (0.487, 58292050, kernel version 2, discarded) and rerank-alpha015 (0.487, 58304138, kernel version 3, discarded). One from the 0.492 notebook: network-fork (0.492,
  58506761, kernel version 1, promoted, final pick B). One from the network fork plus MIST: mist-blend (0.486, 58539986,
  `charyeezy/casmi-fork492m` kernel version 1, discarded). One from the network fork plus DreaMS: dreams-blend (0.486,
  58580239, `charyeezy/casmi-fork492d` kernel version 1, discarded). One from the 0.509 notebook: virtual-np-fork (0.509,
  58915817, kernel version 1, promoted, final pick A). One from the 0.511 notebook: three-scorer-vt-fork (0.511,
  59106726, kernel version 1, kept within the noise). One from the V66AG notebook: analog-agree-fork (0.517,
  59302014, kernel version 2, promoted, pick A until 2026-12-14; kernel version 1 failed its commit run and was not submitted).
  One from the 0.520 notebook: overlay-icegl-fork (0.520, 59417679, kept within the noise). One reach probe:
  analog-probe (0.103, 59422009, a measurement). One from the 0.531 notebook: neural-swap-fork (0.531, 59808513,
  promoted, final pick A), and two variants of it, an2-all (0.528, 59808517, discarded) and an2-quarter (0.531,
  59827749, discarded). One from the 0.532 notebook: an2-all-532 (0.528, 59827900, discarded).
- **One commit run Kaggle refused to accept as a submission:** fork495h, Heliosli's public "0.495" notebook
  unchanged (kernel version 1, 2026-11-17). Its commit run passed, with every base stage and overlay done, but
  `CreateCodeSubmission` returned `FAILED_PRECONDITION`: "Your Notebook uses non-versioned datasets", naming all seven
  `heliosli/*` datasets. Versioning is the owner's setting, so it is not scored and not counted above. Its gate was
  rewritten after the run, because the first version checked the older 0.477 log's wording; the evidence is the same.
  The run's package tree in `/kaggle/working` also outlasted `kaggle_chain.sh`'s download alarm, so the chain now
  fetches top-level files only.
- **Two measurement kernels, not submissions:** the ranker training set (2000 held-out train
  molecules, 3 h 37 min) and the second-pass recall probe (300 molecules, 35 min; v1 replaced before
  it finished because an empty mass window would have crashed it).
- **18 notebook versions of our own pipeline run on Kaggle,** plus 2 of the 0.421 fork, 3 of the E006 fork, 1 of the 0.451 notebook, 1 of the 0.456 notebook, 1 of the version-26 notebook, 1 of the 0.466 neural re-rank notebook, 2 of the 0.477 notebook, 2 of the 0.479 notebook, 3 of the 0.487 notebook, 1 of the 0.492 notebook, 1 of the 0.509 notebook, 1 of the 0.511 notebook, 2 of the V66AG notebook (version 1 failed: analog dataset missing) and 1 of Heliosli's notebook (not submittable); of our own pipeline's, the 3 not submitted were setup or reproducibility runs
  (a missing RDKit wheel, a push-from-repo check). The E006 fork's version 1 ran on the CPU image
  its source's metadata names, failed the notebook's GPU preflight and was not submitted.
- **Three spectrum-model retrains** on the shared A100 (seeds 20261101–3, about 4 h 20 min in all, plus a smoke
  run on 30,000 rows); all three finished and all three were used.
- **Four offline experiments, not submissions:** FRIGID de novo (50 molecules, 3819 generations of
  which 3588 valid, all 50 in the denominator), the FPNet encoder check (50 held-out molecules), the
  MIST `msg_aug` probe (50 FRIGID molecules, 0.385 against the 0.40 gate) and the external-library reach
  check (3,096 new structures, 0 / 400 test molecules reached); see above.
- **One change not run, on a reach check:** PubChem promotion at `rel > 100` on E006. Decided before
  any submission, from public evidence: its public sibling notebook already scored 0.444 against 0.446,
  so its best case sits inside the noise.
- **One run was cut short by budget, not failure:** v12's ICEBERG on CPU scored 269 / 371
  coverable molecules in its 6 h cap after the weekly GPU quota ran out.

## Gates and filters — and when each was fixed

| gate / filter | fixed | how decided |
|---|---|---|
| submit only if the run's log shows the models loaded, scores came back non-null, and the output is 400 × 25 | before v4 | process rule; no submission failed it |
| 5 ppm mass window; top 25 output | before v1 | metric and instrument convention |
| popularity shortlist of 1000 (from 300) | **after** scoring both (0.258 vs 0.261) | public leaderboard |
| drop the train structure behind each copied spectrum | before v11 was scored | analysis of the 0.421 notebook's picks, not of test labels |
| forward-model weights 1.0 (from 0.5; 1.5 tried) | **after** scoring all three | public leaderboard |
| GLACIER on all covered spectra (`[M+H]+`-only tried) | **after** scoring both | public leaderboard |
| second pass skips candidates with Tanimoto ≥ 0.5 to the copied structure | **after** v18 scored | v18's changed top-1 picks drifted toward the copied structures; 0.4 tried after (v20, 0.354) |
| the fork's settings (ranker, similarity 0.7 gate, PubChem channel, forward-model weights) | by its author, before we ran it | not ours; we cannot see what evidence they were tuned on |
| fork `PC_N1=10000` | **before** fork-v2 was submitted | our held-out recall probe |
| the E006 fork's settings (engine-2 fusion weights, `rank2` hedge, promotion at `rel > 150`) | by its authors, before we ran it | not ours; the threshold was swept on the public leaderboard |
| E006 engine-2 fusion weight 0.8 (e006-v3) | **before** it was submitted | one setting per submission; scored 0.437, discarded |
| skip `rel > 100` on E006 | **before** any submission | reach check: its public sibling scored 0.444 against 0.446 |
| the spectra-fork's settings (depth-7 rankers, standardised candidates, version 53's seeds) | by its author, before we ran it | not ours |
| the 0.456 fork's settings (PubChemLite in engine 2, N1A, popularity 0.15) | by its author, before we ran it | not ours; the popularity weight was chosen on the public leaderboard |
| the data fork's settings (proxy re-ordering, fold-safe FPNets, sixth PubChem slot, candidate-aware promotion) | by its authors, before we ran it | not ours; its lineage was scored on the public leaderboard |
| the neural fork's settings (frozen 0.465 baseline, spectrum model, RRF constant 3) | by its author, before we ran it | not ours; its weight 0.25 was scored on the public leaderboard |
| neural re-rank weight 0.50 (neural-fork) | **before** it was submitted | one setting per submission; scored 0.444, discarded |
| the merged fork's settings (re-rank weights 0.25 / 0.75, fragment check, `[P0, V0]` leader merge) | by its authors, before we ran it | not ours; each change was scored on the public leaderboard (0.472 each) |
| the dedup fork's settings (prior weights 0.10 / 0.05 / 0.02, library gate 0.87, leader pin, InChIKey14 dedup) | by its authors, before we ran it | not ours; scored on the public leaderboard upstream (0.479) |
| seed blend: equal weights, shipped schedule, three seeds | **before** the retrains (2026-11-03) | one change per submission; scored 0.463, discarded |
| mass prior: V22's constants (centre −1.5 ppm, free 3, full 8, weight 0.15; rank-1 rule at 5 ppm, library < 0.9) | by its authors; adopted **before** our run (2026-11-08) | one change per submission; band checked on train first; scored 0.479, discarded |
| the extlib fork's settings (scorer ensemble 0.5 / 0.5, mass prior, documentation prior, extlib cosine 0.8, K = 4) | by its authors, before we ran it | not ours; scored on the public leaderboard upstream (0.487) |
| the network fork's settings (cosine 0.6, ≥ 6 peaks, LAM 0.35) | by its authors; LAM chosen upstream as the best of five public scores | not ours; scored 0.492 upstream and reproduced at 0.492 |
| the virtual-NP fork's settings (seven layers, APRIOR lam 0.5, E180X 1.1, virtual tier rank-1 margin +1.5) | by their authors; each layer kept upstream on a public score (0.498 → 0.501 → 0.505 → 0.509) | not ours; scored 0.509 upstream and reproduced at 0.509 |
| fork509 gate: layers' `"status": "applied"` lines in place of `commit dry run ok`; the P5 tail's smoke-only assertion tolerated when its audit shows a 12-molecule commit-mode rerun, 0 errors and a passed self-test | **after** its commit run (2026-11-26) | post hoc: the first version required lines printed only in a `'fast'` commit, and the P5 assertion fails in any smoke commit (12 of 400 molecules rerun); everything else unchanged, and it still rejects fork492d's outputs |
| the 0.511 fork's settings (VT `kmax` 1, third scorer at 0.15, NPF lam 0.35, E180X 1.0) | by its author, before we ran it | not ours; reproduced at 0.511 |
| fork511 gate: fork509's gate plus `[npf]` applied | **before** its commit run (2026-11-29) | pre-registered; rejects fork509's outputs |
| the V66AG fork's settings (analog `'dump'` mode, agreement weight 0.5, min pred −1, direct tau 0.80) | by its author, before we ran it | not ours; reproduced at 0.517 |
| fork517 dataset: `ozertuu/casmi26-analog-channel` in place of the source's private analog-code dataset | **after** kernel version 1 failed (2026-12-03) | needed to run the source at all; the copy's identity with the private original is unchecked |
| fork517 gate v2: V66AG's ENSEMBLE wording; analog dump line in place of the overlay audit; support check dropped | **after** its commit run (2026-12-03) | post hoc: the pre-registered gate named lines V66AG never prints; everything else unchanged, and it still rejects fork511's outputs |
| fork520 gate: fork517 v2's gate plus the overlay audit line and `[icegl2]` | **before** its commit run (2026-12-06) | pre-registered; rejects fork517 v2's outputs |
| fork531 gate: fork520's gate with `[icegl2]` replaced by e160, `[strat]`, c2 dry-run and final-file lines | **before** its commit run (2026-12-13) | pre-registered; rejects fork520's outputs |
| fork531 and fork532 gates: the inherited formula-consensus `[overlay]` check dropped | **after** the fork531 and fork531-an2full commit runs failed on it (2026-12-13) | post hoc: neither the 0.531 nor the 0.532 notebook has that stage (0 cells mention `formula_consensus`); every other check had passed; originals kept as `*.pre_20261213` |
| AN2 share gates (an2full: `chosen == eligible > 0`; an2q: `chosen == round(0.25 * eligible)`) | **before** each commit run (2026-12-13, 2026-12-14) | pre-registered; each rejects the other runs' outputs |
| fork495h gate: base checked on this notebook's own stage lines | **after** its commit run (2026-11-17) | the first gate's needles were the older log's wording; not scored, so no score depends on it |
| isomer reranker for v2: `V8 = 'BOTH'`, `RR8_ALPHA = 0.20` | **before** its run (2026-11-13) | one change per submission; small weight chosen so it can only reorder same-formula isomers; 0.487, no change; v3 lowers it to 0.15 (fixed before its run): 0.487, no change; closed |
| MIST `msg_aug` gate: mean Tanimoto ≥ 0.40 on the 50 FRIGID molecules | **before** the run (2026-11-01) | pre-registered; 0.385 fails it, so no FRIGID decode was run |
| MIST `msg_aug` ranks 2–25 blend: weight 0.5, rank 1 fixed, positive mode only | **before** the run (2026-11-19, from the 2026-11-14 plan) | one change per submission; reach checked first (813 / 953 holdout lists); 0.486, discarded |
| DreaMS ranks 2–25 blend: weight 0.5, rank 1 fixed, positive mode only, tower trained on the holdout's train split | **before** the run (2026-11-19) | one change per submission; reach checked first (839 / 953 holdout lists); 0.486, discarded |
| external-library reach: cosine ≥ 0.5, 20 ppm, same ion mode, structures absent from train | **before** the count | a reach check; 0 / 400, so no submission |
| analogue propagation (fork477 v3: anchor ≥ 0.87, cosine ≥ 0.70, λ 0.10, rank 1 frozen) | **before** it was submitted | its reach (113 / 400) checked first; no offline panel can score it; scored 0.477, no change, discarded |
| FRIGID go bar: top-10 exact ≥ 5 / 50 with the true formula | **before** the run (2026-10-18) | pre-registered; MIST-MSG over CANOPUS also fixed before |
| FRIGID encoder diagnostics (MassBank vs Enveda Tanimoto, oracle fingerprint) | **after** the 0 / 50 result | post hoc; explain the failure, not a statistic |
| FPNet check gates: 4096-bit Morgan space, mean Tanimoto ≥ 0.45 | in the check's protocol, before its results | sample re-drawn after finding only 10 / 50 held out; threshold sweeps, oracle top-k, trained-vs-held-out and 50-way retrieval are post hoc |
| keep the attached GLACIER checkpoint (ms-pred's public MassSpecGym-trained) | 2026-10-17, before any swap | the paper's contrastive fine-tune gives 69.95 against 69.69 MassSpecGym top-1; its NIST gain needs NIST-licensed weights |

Choices marked **after** were selected on the public leaderboard, so our pipeline's 0.356 is an
optimistic estimate of the private score; the forks' 0.415, 0.446, 0.456, 0.465, 0.477 and 0.479 involve none of ours, though the E006 threshold and the 0.456 notebook's popularity weight were tuned on the public split by their authors. Differences under about ±0.005 — the run-to-run noise
of identical runs — were treated as no change.

## What is not measured

- **The private score.** Every number here is public-split.
- **Why fork-v1 scores 0.415 on our account against 0.421 public.** Both our runs agree, so the
  0.006 is not run-to-run noise; the E006 fork reproduced its public 0.446 exactly on the same account
  and day, so it is not a general account or day effect. The cause is not established.
- **Why the 0.451 notebook scores 0.445 for us.** Its 0.451 is for version 52; we could fork only
  version 53, which adds ranker seeds. Seeds or non-reproduction: not established.
- **Whether a de novo route could help with a better encoder.** FRIGID found 0 / 50 with MIST's
  fingerprints; an encoder fine-tuned on Enveda's spectra is untested. The 39–52% of the test outside
  PubChem and COCONUT is the SOTA sweep's estimate, not a measurement on the hidden test.
- **Whether the 0.479 layer helps at all.** +0.002 over 0.477 is inside the source's ~0.002 run-to-run spread; the
  layer's effect on its own (documentation prior, leader pin, dedup) is not measured by us.
- **Why the seed blend lost.** Untested: the seeds agree closely with the public scorer and two of three validate
  lower, so equal weights may just dilute it; other weights, or seeds from a different recipe, were not run.
- **Why MIST lost on the board.** Untested: the negative-mode molecules it skips, the formula taken from rank 1, and
  whether a lower weight would hold were not run. Its offline +0.042 came from a holdout that already ran opposite to
  the board twice.
- **Why DreaMS lost on the board.** Untested: lower weights, negative-mode spectra and fine-tuning the encoder
  were not run. Its offline +0.019 came from the same holdout.
- **Whether the virtual-NP fork's +0.017 holds on the private split.** The seven layers were chosen upstream by
  public-board scores, so the reproduction is not independent of that selection, and no single layer's share is
  measured by us. Whether the P5 tail ran in the hidden scoring rerun is not visible either: the commit run could not
  show it (12 of 400 molecules rerun), and a failure would leave its input, lowering the score rather than breaking
  the submission; the 0.509 matching the source suggests it ran.
- **Whether the network rerank helps on the private split.** +0.005 is about one public molecule, and LAM 0.35 was
  picked upstream as the best of five public scores. It reproduced, but that is the same public split, so the
  selection is not independent of the score. The commit run changed 2 of the 12 smoke lists and no rank 1; its reach
  on the hidden test is not visible.
- **What in the 0.487 notebook earns its +0.008.** We ran it unchanged; the split between the scorer ensemble, the
  external-library promotion and the other layers is not measured, and +0.008 itself is inside the noise. How many
  hidden-test molecules the 324,884 external spectra promote is not visible: the smoke run's molecules are train copies.
- **How many hidden-test answers the mass prior reached.** The commit run scores only the 12 smoke molecules; its
  effect on the public split is a measured zero, but the split between the ranks 2–25 penalty and the rank-1 rule is not.
- **What `msg_aug` would do to ranking.** At Tanimoto 0.26 FRIGID found 0 / 50; whether 0.385 gives any hits, or helps
  as an FPNet replacement or a re-ranking feature, was not run.
- **What in the 0.477 notebook earns its +0.012.** We ran it unchanged; the split between the leader-safe
  re-rank and the fragment check (0.472 each upstream) is unmeasured by us.
- **Whether a larger λ would help analogue propagation.** At λ 0.10 it gave no change (0.477 against 0.477; at most 113 / 400 molecules reachable); a larger λ is untested, and why it changed nothing (few lists moved, or the moves did not matter) is not established.
- **What in the version-26 notebook earns its +0.009.** We ran it unchanged; the split between the proxy
  re-ordering, the fold-safe FPNets, the sixth PubChem slot and the candidate-aware promotion is unmeasured by us.
- **What in the 0.456 notebook earns its +0.010.** We ran it unchanged; the split between PubChemLite,
  N1A and the popularity weight rests on its author's public scores.
- **What in E006 earns its +0.031 over fork-v1.** We ran it unchanged; the split between engine-2
  fusion, ChEBI/LipidMaps candidates, simulated ranker rows, the overlays and the threshold is unmeasured by us.
- **A per-molecule breakdown of the forks' gains.** The hidden test is not visible.
- **Any local estimate.** Train-derived labels were wrong (a local 0.664 scored 0.115), and
  public notebooks cannot supply labels: their downloadable outputs score only ~12 smoke-test
  molecules and fill the rest with a placeholder (`CCO` / `CN`), because full predictions run only
  inside Kaggle's scoring rerun (`IS_RERUN` in the 0.421 notebook). The earlier "three lineages
  agreeing on 12 / 400" reading was those placeholders. A test-like held-out set cannot be cut from train either: only 41 isomer pairs
  in 2.54M train rows share a spectrum (≥ 3 peaks), and 7 have one structure held out of the fold-safe
  FPNet and the other in its training, as test answers and copied structures are. The test's 1189 / 1213
  copied spectra were built deliberately, not by library duplication. A public labelled panel does not
  calibrate either: sanpier's 120-molecule panel ranks the 0.477 recipe below the 0.465 baseline
  (−0.004 ± 0.003), where the leaderboard gave +0.012, so the leaderboard remains the only measurement.
- **Why the data is shaped as it is.** 1189 / 1213 test spectra are bit-identical to a train row,
  covering every molecule, yet that row's structure is the answer for at most ~46 / 400.
- **Candidate recall.** Whether the answer is among the ~1038 candidates per molecule is unknown;
  rank and recall cannot be separated from one MRR.
- **29 / 400 molecules get no forward-model evidence in our pipeline** (no positive `[M+H]+` / `[M+Na]+`
  spectrum); the forks' coverage of the hidden test is unknown.
- **The image and RDKit switch** (v11 → v12) was not measured on its own; v11's output was lost to
  a session restart before it could be compared.
