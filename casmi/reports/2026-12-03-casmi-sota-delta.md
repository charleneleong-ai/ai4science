# CASMI 2026 SOTA delta sweep: 2026-11-14 → 2026-12-03

This is a delta on the [2026-10-30 sweep](2026-10-30-casmi-sota-delta.md) and the
[2026-11-14 scorer options](2026-11-14-scorer-options.md). It covers only what is new since about 11-14, with 11
days left (deadline 2026-12-14 23:59 UTC, 2026-12-15 10:59 Sydney).

Raw notes:
- [`kaggle_discussion.md`](../research_notes/2026-12-03-casmi-sota-delta/kaggle_discussion.md): leaderboard, host
  rulings and methods threads;
- [`notebooks.md`](../research_notes/2026-12-03-casmi-sota-delta/notebooks.md): the public frontier above 0.511
  and the two ablation logs;
- [`methods.md`](../research_notes/2026-12-03-casmi-sota-delta/methods.md): papers, models and checkpoints since
  10-30.

Notebook numbers are participants' public-LB scores. "Verified" means a submission id is stated on the author's
account or a second account reproduced it with an id; "page + team" means the notebook states it and the author's
team holds at least that score. Paper numbers are the authors' own. Our position: best 0.509 (fork509 v1, pick A),
fork511 v1 0.511; one public molecule from absent to rank 1 is about +0.008 and the noise between submissions about
±0.016.

> **Update 2026-12-06 (AEDT), after this sweep was written:**
> - **Item 2 below is superseded.** fork517 version 1 failed exactly as described. Version 2 attached
>   `ozertuu/casmi26-analog-channel` and scored **0.517** (submission 59302014, 2026-12-04), so it is the new best and
>   final pick A. fork509 v1 became pick B, following recommendation 2.
> - **Recommendation 1 is running** as [`fork520`](../notebooks/fork520) (kozykappa's notebook, unchanged).
>   - Its packed upstream cells decode to fork517's V66AG cells exactly.
>   - Its embedded analog files match ozertuu's dataset byte for byte.
>   - So it measures only the formula-consensus overlay plus ICE/GL on top of 0.517.

## What changed

1. **The public frontier moved from 0.511 to 0.520 in four days**, by two signals and one reproduction fix:
   - forward-model isomer splitting, ICEBERG 2.1 + GLACIER on same-formula groups (0.511 → 0.514, verified);
   - José Pedro Solano's **analog channel** plus VT × analog agreement, V66AG (0.512 → 0.517, page + team);
   - a formula-consensus evidence overlay followed by ICE/GL (0.517 → 0.520, kozykappa, page + team).
2. **Our running fork517 cannot reach 0.517 as launched** (superseded: see the update above). V66AG reads `analog_core.py` and its LightGBM rankers
   from a private (blank) dataset that our metadata dropped. The overlay asserts, the exception is swallowed, and
   the list falls back to the 0.512 pipeline; banany338 measured a plain fork at **0.512**. Our
   `gate_fork517.py` bans the failure line and requires the `[analog] {` audit, so it should stop the submission
   rather than let it through. The fix is a public reproduction that embeds the analog code (dennis6886 V8,
   kozykappa, koushikrudra) or attaches [`ozertuu/casmi26-analog-channel`](https://www.kaggle.com/datasets/ozertuu/casmi26-analog-channel)
   (CC0, 12-02).
3. **The host made enumerated structure tables explicitly legal for class 3** (11-28,
   [761952](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761952)):
   transforms applied to an allowed pool, offline or at inference, count as building the retrieval database.
4. **Compliance is unresolved for the whole lineage.** Since 11-22 the standard is "code and permitted data ...
   reproducible within a reasonable delta", with the burden on the team. Four threads naming the lineage's core
   assets (Özer engine-1, prvsiyan FP models, megayak rows, `casmi26-vt0` / `vtlp`) have no answer as of 12-03.
5. **Where the score comes from:** a participant's probes put ~0.46 of 0.517 at rank 1 and ~0.01 at ranks 3-25.
   Misses are recall, not ordering.

## Leaderboard and field

Kaggle CLI leaderboard, 2026-12-03 07:57 UTC, 6,619 teams.

| Line | Score | Gap from our 0.511 |
|---|---|---|
| 1st, pjmathematician (382 submissions) | 0.573 | +0.062, ~8 molecules absent → rank 1 |
| 2nd, Shehab Alshehabi | 0.570 | |
| 6th, istinetz (66 submissions) | 0.547 | |
| **Gold, 22nd** | **0.533** | **+0.022, ~3 molecules** |
| Public frontier: Breaking Bonds (Özer), kozykappa, ozertuu's team | 0.520 | +0.009, ~1 molecule |
| V66AG crowd (259 teams at exactly 0.517) | 0.517 | |
| us, rank 1350 | 0.511 | |

- The top moved from 0.540 (11-14) to 0.573, and the gold line from about 0.52 to 0.533.
- 88 teams are above 0.520, and 211 above 0.517. Among the top 25, no team has a public CASMI notebook or a method
  post.
- The lineage's own authors sit at the frontier, not above it. Ahmed Berat Özer (Breaking Bonds, author of the
  ICEBERG/GLACIER packages and the engine-1 models) is at 0.520.

## Public frontier

| Notebook | Score | Label | What it adds | Forkable? |
|---|---|---|---|---|
| [adityaraj0612 exp355](https://www.kaggle.com/code/adityaraj0612/casmi26-exp355-0511-icegl-only) | 0.514 | verified (alexchilton 59176352) | ICEBERG 2.1 + GLACIER, 0.5/0.5, same-formula groups in the top 25, on ozertuu 0.511 | yes; 16 + 2 public datasets |
| [goodpjw2008 Parent Spectra + ICE/GL](https://www.kaggle.com/code/goodpjw2008/enveda-casmi-parent-spectra-ice-gl-lb-0-513) | 0.513 | verified (59201315) | ishankarnick 0.512 parent-spectrum evidence + exp355 cell, rank 1 locked | yes |
| [josepedrosolano v66ag](https://www.kaggle.com/code/josepedrosolano/casmi26-v66ag) V1 | 0.517 | page + team (0.518) | analog channel (one/two biotransformation edits of modified-cosine train neighbours, LightGBM-ranked) + VT × analog agreement | **no**: one private dataset; a plain fork scores 0.512 |
| [dennis6886 Parent Spectrum Reranking](https://www.kaggle.com/code/dennis6886/casmi26-parent-spectrum-reranking) V8 | 0.517 | page + team; reproduced at 0.517 by banany338 and panyizhouhahaha (Kaggle page scores) | V66AG with the analog code and weights embedded | yes; public inputs only |
| [ozertuu 0.517+](https://www.kaggle.com/code/ozertuu/casmi26-0-517-from-peaks-to-structures) | 0.517+ | page + team (0.520) | V66AG via the public CC0 analog dataset + hardened ICE/GL | yes |
| [koushikrudra 0.519](https://www.kaggle.com/code/koushikrudra/lb-0-519-casmi-overlay-of-baseline) | 0.519 | page + team | dennis6886 V8 + ICE/GL before the overlay, ranks 2-25 | yes |
| [kozykappa 0.520](https://www.kaggle.com/code/kozykappa/casmi26-lb-0-520-v66ag-overlay-ice-gl) | **0.520** | page + team + [764460](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764460) | dennis6886 V8 + formula-consensus overlay, then ICE/GL after it on ranks 1-25; NLC neutral | yes |
| jtheyogi "Apex" 0.523-0.525 | target | "Target LB: 0.518 - 0.520+", team at 0.517; the 0.525 notebook is deleted | | — |

"Forkable" means every `dataset_sources` entry is a named public dataset. Dataset versions are not shown by the CLI,
so they were not checked. All of these share our 16 datasets, so they carry the same compliance risk as fork509.

**What the two ablation logs add** (details in
[`notebooks.md`](../research_notes/2026-12-03-casmi-sota-delta/notebooks.md#ablation-logs)):
- alexchilton, 210 scored submissions:
  - Of 78 one-knob arms, 5 gained more than +0.002 and the best gained +0.006.
  - Every step since 0.488 except one came from copying a newer public notebook.
  - Every change that gave a retrained or new model more say lost, by 0.007 to 0.047.
- goodpjw2008, 13 ideas on the 0.509-0.512 stacks:
  - None moved the board. Every rule letting an offline-validated signal change rank 1 lost, by 0.011 to 0.036.
  - FRIGID de novo, with MIST fine-tuned on train, raised held-out exact rank-1 recovery from 2 to 15 of 120. Yet
    7 board arms stayed at 0.507-0.509.
  - A **tier-only probe** shows the reach of the virtual tier: only its own candidates were submitted, with dummies
    elsewhere. It scored 0.020-0.023, and about a third of that reached the full pipeline.

## Forum and host rulings

| Date | Ruling | Thread | For us |
|---|---|---|---|
| 11-22 | Public weights and tables are usable if the team supplies training code and permitted data, reproducible "within a reasonable delta"; rebuilt tables need not be byte-identical | [756893](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/756893), [748882](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/748882) | The analog LightGBM rankers ship without training code. That makes them a new, specific risk on top of the lineage's |
| 11-22 | One disqualified pick does not disqualify the other | 756893 | Picks can hedge different risks |
| 11-22 | GLMR and JESTR original checkpoints allowed with documented training code and permissible data; MassSpecGym allowed; DreaMS `ssl_model.ckpt` allowed; a PubChem flag that includes NIST MSDC allowed | [750330](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/750330), [744470](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/744470) | |
| 11-23 | Code in public Kaggle datasets is covered by the sharing provision | [761272](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761272) | ICE/GL runners and analog code are usable as code |
| 11-23 / **11-28** | Class 3 must be found by generation, but an offline- or inference-time-enumerated derivative table counts as building the retrieval database and is allowed | [761105](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761105), [761952](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761952) | The VT tier and the analog channel are legal by construction |
| 11-28 | LLMs and LLM-made labels must be provenanced to permitted data | [760387](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/760387) | Asked by istinetz (rank 6) |
| 12-01 | Models trained on competition data, alone or with permitted external data, may be released under MIT | [762928](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762928) | |
| open | Per-asset yes/no for the 0.509 notebook's inputs, including `casmi26-vt0` / `vtlp` ("precomputed tables with no generator"); "up to ~20%" of public score attributed to these assets; re-scoring vs disqualification and medal scope | [762314](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762314), [764288](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764288), [764183](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764183) | Unanswered; may land before the deadline |

**About the leaders**, labelled as in the [11-01 notes](../research_notes/2026-11-01-leaders/notes.md):
- **CONFIRMED:** there are no write-ups.
- **HINTED:** istinetz (6th, 0.547 on 66 submissions) asked whether a fine-tuned ~0.8B Qwen is legal.
- **HINTED:** the top three made 300-380 submissions each.
- **SPECULATION:** the gap from 0.520 to 0.573 is about seven public molecules found that the lineage's lists do not
  contain. Two pieces of evidence point there:
  - the rank-1 share above (~0.46 of 0.517);
  - every reordering lever has been worth under one molecule.

  Nothing public says how they find them.

## Literature and models

There is no new scorer that we could simply attach. The arXiv API rate-limited the sweep again (HTTP 429), so arXiv
coverage rests on keyword search pages. bioRxiv, Hugging Face, Zenodo and GitHub were searched directly; details
are in [`methods.md`](../research_notes/2026-12-03-casmi-sota-delta/methods.md).

| Item | What | Numbers (authors') | Usable in 11 days? |
|---|---|---|---|
| [arXiv 2611.28096](https://arxiv.org/abs/2611.28096) (11-17), MassSpecGym reranking audit | A LambdaRank LightGBM over score features plus 26 "mass-feasibility" features: matched-peak count and fraction, intensity coverage, exclusive support, each also relative to the shortlist mean, at 20 ppm | Feasibility features add +2.5 R@1; the full system goes from R@1 21.0 to 31.1 (MRR 34.5 to 43.8). A training-mean spectrum alone gets R@1 13.75, so much of any reranking gain is candidate prior | Buildable (formula arithmetic, no code released). But it is a reordering lever, and on this board reordering has been worth under one molecule |
| [MS-AGG, arXiv 2611.40614](https://arxiv.org/abs/2611.40614), [HassounLab/MS-AGG](https://github.com/HassounLab/MS-AGG) (MIT, 11-29) | A learned ranker over FLARE, JESTR and ICEBERG 2.1 scores, plus fingerprint and reference-neighbourhood features | MassSpecGym formula hit@1 35.9 → 47.3. ICEBERG contributes most; JESTR adds nothing, consistent with our earlier JESTR loss | Method only; the rankers would need retraining on our data. Same rank-1 risk as before |
| [Zenodo 24285358](https://zenodo.org/records/24285358) (MIT, 11-16) | Official ICEBERG 2.1 and GLACIER MassSpecGym weights (`iceberg_msg_sim_*`, `iceberg_msg_all_*`, `glacier_msg_sim.ckpt`) | — | **Yes, for provenance.** It is a citable source for the ICE/GL models the frontier already uses. Prefer `msg_sim`: `msg_all` used imputed collision energies, possibly from a NIST-trained ICEBERG (unverified). Pin the ms-pred commit: [8dfe2d3](https://github.com/coleygroup/ms-pred/commit/8dfe2d3ec7c6b89ef0fd9358301a91cc753f8ae3) (11-03) makes inference raise an error on undeclared adducts or instruments, such as timsTOF tags |
| UltraMS ([bioRxiv 2026.11.14.766667](https://www.biorxiv.org/content/10.64898/2026.11.14.766667v1), [Dsadd4/UltraMS](https://github.com/Dsadd4/UltraMS), Apache-2.0, HF `dsadd4/UltraMS-Unsupervised`) | A ~200M-parameter spectrum encoder pretrained on 160M GNPS/MassIVE spectra | MassSpecGym fingerprint retrieval top-1 17.1 against DreaMS 13.2 (mass track) | Needs a trained head; no host ruling. Frozen DreaMS plus a head already lost on the board (0.486), so low priority |
| [zhiying-0328/casmi26-scorer-v2](https://github.com/zhiying-0328/casmi26-scorer-v2) (community) | Kit scorer with high-precision mass encoding | Own validation MRR 0.60 → 0.73. **Public LB 0.497 when blended at 0.33 into the 0.512 pipeline (−0.015)** | No. It is one more neural rescorer that lost on the board |

Nothing new appeared for COCONUT/LOTUS releases, FLARE/MIST/DreaMS/FIORA weights, or a CASMI 2026 paper. Two new
Zenodo tables should be avoided: one contains NIST26 InChIKey lists ("Beyond database size"), and the FragHub
molecule database has unclear provenance.

## Ranked recommendations for the last 11 days

Reach is the number of public molecules a change could move to rank 1 (each ≈ +0.008). Expected values are
judgements from the evidence above, not measurements.

| # | Change | Fork or own | Reach (public molecules at rank 1) | Cost | Rule risk |
|---|---|---|---|---|---|
| 1 | **Rebase fork517 on a public-input V66AG and run kozykappa's 0.520 recipe.** Fork [kozykappa 0.520](https://www.kaggle.com/code/kozykappa/casmi26-lb-0-520-v66ag-overlay-ice-gl) V5 unchanged (or dennis6886 V8 for a 0.517 step first). Gate on the `[analog] {` audit line and the VT-agreement line. Do not gate on the ICE/GL `reranked=` count in the commit log, which reads 0/400 by design (pip fails on Python 3.13; the scoring rerun works) | fork | 1-2 over 0.511 (0.520 vs 0.511, page + team) | 1 day: one smoke run, one submission | medium: analog LightGBM rankers have no published training code; the shared lineage risk otherwise |
| 2 | **Re-plan the two final picks for compliance, not just score.** Pick A = the best V66AG fork if it lands ≥ 0.517. Pick B = fork509 v1 (0.509) or fork511, which carry no analog weights, so the two picks hedge different risks (allowed by the 11-22 ruling). Cite Zenodo 24285358 as the provenance of the ICE/GL weights. Re-check when 762314/764288 are answered | own decision | 0 on the public board; protects the private result | none | lowers risk |
| 3 | **Measure the analog channel's own reach, then decide on analog insertion.** One tier-only-style probe: submit only the analog channel's top candidates (dummy elsewhere), as ishankarnick did for the tier. If it scores ≥ 0.02, test banany338's V7 (top 3 analogs at ranks 2/4/6 for molecules without a direct match) as one change. Wait first for banany338's V6/V7 scores, which are pending and free | own (probe), fork (V7) | ≤ 1 at rank 1 (inserts at 2/4/6 earn 0.5/0.25/0.17 of a molecule; rank 1 untouched) | 0.5 day, 2 submissions | low: analog generation is the host's 11-28 example |
| 4 | Order and lock variants of overlay + ICE/GL on the V66AG base (koushikrudra: ICE/GL before the overlay, ranks 2-25, 0.519; kozykappa: after, ranks 1-25, 0.520) | fork | < 1 (both +0.002 to +0.003 over 0.517) | 1 submission each | low |
| 5 | A larger enumerated tier (two-step transforms, or one-step transforms of COCONUT/LOTUS parents not in the pool), now explicitly legal | own | unknown. The one-step tier reaches ~3 molecules alone and ~1 in the pipeline, and its gain depends on ishankarnick's learned prior, which goodpjw2008 could not reproduce | 3-5 days: build, a new learned prior, an attached dataset, rerun time | low on rules; high on schedule |
| — | Not recommended: any neural rescoring of ranks 2-25 (most recently casmi26-scorer-v2, −0.015), MS-AGG-style learned rankers, de novo (FRIGID: 2 → 15/120 offline, board flat), learned rank-1 challengers, LLM fine-tunes | | ≤ 0 on every public test so far | | |

**Reaching gold (0.533) needs about three more molecules at rank 1 beyond 0.520, and no public lever is worth
more than one.** The realistic target is 0.517-0.520 with compliant picks.

## Does this change the plan?

Yes, in two ways. fork517 should be relaunched on a public-input V66AG reproduction, ideally kozykappa's 0.520 recipe
unchanged, because the running copy drops the analog stage and tops out near 0.512. Gold is about three molecules
beyond the best public pipeline with no known public lever, so the remaining effort should go to one reach probe of
the analog channel and to final picks that hedge different compliance risks.

## Not established

- None of the 0.517-0.520 scores carries a submission id; they rest on page claims matched by team scores.
- Whether V66AG's analog LightGBM rankers can be reproduced from published code; none was found.
- The probe behind "rank 1 is ~0.46 of the score" (banany338) is not described.
- Dataset versions pinned by the frontier notebooks, and their scoring-rerun runtimes.
- What any top-25 team does.
