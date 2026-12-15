# CASMI 2026 SOTA delta sweep: 2026-12-03 → 2026-12-13

This is a delta on the [2026-12-03 sweep](2026-12-03-casmi-sota-delta.md). It covers only what changed since then.
It was written on 2026-12-13 at about 19:00 AEDT. The deadline is 2026-12-14 23:59 UTC, which is 2026-12-15 10:59
Sydney time.

The public 0.531 stack (sanpier/ozertuu) and cosmorin's 0.532 are already known, so they are not re-described here.

Raw notes:
- [`kaggle.md`](../research_notes/2026-12-13-casmi-sota-delta/kaggle.md): leaderboard, notebooks, one-knob results,
  host and forum;
- [`methods.md`](../research_notes/2026-12-13-casmi-sota-delta/methods.md): papers and models.

Every score here is a participant's public-LB score. **Verified** means one of two things:
- the score has a submission id; or
- a second account reproduced the same notebook at the same score.

The public board has about 124 molecules. One molecule moving from rank 2 to rank 1 is worth about +0.004.

## What changed

1. **No public notebook or post shows a verified score above 0.532.** Every higher number is either a title or an
   unlinked team score:
   - three titles: guiwuer "kz550/kz535", swx7ppj "541" and haomingyang0629 "0536". The authors' own teams sit at 0.532.
   - the "exp49x super" family (adityaraj0612, hanzalatafzeel23, coder057, shalukumari456). These four teams sit at
     0.534-0.535, but no notebook version is tied to those scores. cosmorin reran exp495 byte for byte and scored
     **0.430**.
2. **0.532 is now the crowd score.** 1,122 teams hold exactly 0.532, at ranks 479-1600, and 478 teams are above it.
   On the public board:
   - the bronze line (rank 732) falls inside that block;
   - a new 0.532 would land near rank 1600, because Kaggle orders tied teams by submission time;
   - bronze needs 0.533 (ranks 404-478), and silver needs 0.534-0.535 (the line is rank 366, score 0.534).

   The private board, about 69% of the test set, decides the final ranks.
3. **The host tightened the reproducibility ruling on 12-07** ([762314](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762314)):
   - there is no per-asset approval;
   - each team must provide "the original training or generation code and permissible data ... including any
     intermediate artifacts";
   - the host may review "any and all submissions ... regardless of prize eligibility".

   The per-asset questions are still unanswered: Özer engine-1, the `vt0`/`vtlp` tables, `analog_ranker3.txt`, and
   whether medals are re-ranked.
4. **Disclosure forum posts are not required.** About 60 "External Data Disclosure" topics appeared on 12-05 to 12-11.
   No host post asks for them, and the 2nd-place team ([765292](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/765292))
   notes that nothing in the rules does. We need not post one.
5. **The top moved again.** The leader went from 0.573 to 0.591 (Aneesh & Yash & Vamshi), and the gold line (rank 24)
   from 0.533 to 0.553. Nothing public says how. Our team is at 0.520 (rank 2605, last scored 12-06), so the fork531
   runs are pending.

## Priority 1: claims above 0.532

| Claim | Author team LB | Verified? | Single change | Inputs |
|---|---|---|---|---|
| cosmorin Iter17, [766558](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/766558) | 0.532 | **yes**: submission 59614013; reproduced by [banany338](https://www.kaggle.com/code/banany338/casmi26-0-532-explained-small-experiments) v7 and [mizeroluckygall](https://www.kaggle.com/code/mizeroluckygall/casmi26-twelve-model-rank-2-25-fusion) | twelve-scorer fusion on ranks 2-25 (details below) | all public, but [`cosmorin/casmi26-neon-3neural-scorers`](https://www.kaggle.com/datasets/cosmorin/casmi26-neon-3neural-scorers) ships 11 checkpoints and the fusion scripts **without training code** |
| exp49x "super" family (exp495 [adityaraj0612](https://www.kaggle.com/code/adityaraj0612/casmi26-exp495-super-dreams-frag-dn), exp497, exp498, exp496) | 0.534-0.535 on four accounts | **no**: no notebook version is tied to a score, and a byte-identical rerun scored 0.430 | three late cells on 0.531 (listed below) | all public datasets (`n10705013/casmi26-align-weights-1011`, `aideesis/casmi26-dn-model-v1`, `sid0sid/casmi26-v15-assets`); provenance of the adapter and DN weights not checked |
| guiwuer kz550apex / kz535, swx7ppj "541", haomingyang0629 "0536" | 0.532 | **no**: title only | the markdown is an older stack (0.509 ensemble, e160 + NB12, 0.524) | public |
| hewulayu's team | 0.539 | no notebook; the mechanism (MASS-TOP8 mass-band reorder) is from 11-23 | — | — |
| abhishekgodara | 0.535 | no notebook; the score comes from a disclosure post | "published-example exclusion" | — |

**cosmorin Iter17 in detail.** The fusion scores the top 25 with eight self-trained scorers (55% weight) and the four
cached jnliang scorers (V10, V9, V7 CrossPhys, V11; 45%). It combines them as `0.75·z + 0.25·RRF_k4` and mixes the
result with each candidate's current position. Three guards apply:
- KEEP1 (rank 1 never moves);
- lists with `lib >= 0.80` are left alone;
- the cell fails closed, so any error keeps the previous file.

**The exp49x "super" cells**, added on top of the 0.531 stack:
- a DreaMS block-cosine reorder that also adds up to 35 DreaMS-window candidates at 10 ppm (`DREAMS_W` 0.7);
- a MetFrag-lite rescorer (`_FR_ALPHA` 0.25, KEEP1, non-weak molecules only);
- de novo DN inserts at rank 2 for weak molecules.

cosmorin also checked two mechanisms on a 300-molecule train holdout:
- MASS-TOP8 (hewulayu's team): +0.0011 (95% CI 0 to +0.0028);
- published-example exclusion (abhishekgodara): +0.000 on ranks 2-25, and +0.0033 (CI 0 to +0.0083) only when it may
  move rank 1.

## Priority 2: one-knob levers on the 0.524-0.532 stacks

All results are public LB, one change against the base shown.

| Lever | Change | Result | Source |
|---|---|---|---|
| Iter17 ranks 2-25 fusion | add the cell and dataset | **+0.001** (0.531 → 0.532), on three accounts | cosmorin, banany338 v7, mizeroluckygall |
| analog `TOP_NEIGHBOURS` | 8 → 12 | +0.001 (0.526 → 0.527); already in 0.531 | alexchilton 59460879 |
| ICE/GL fusion weights | 0.75 / 0.75 | +0.001 (0.522 → 0.523) | panyizhouhahaha, via alexchilton |
| swap cap `C2_CAP` | 15 → 20 | 0.000 | banany338 v1 |
| swap guard `C2_LIB_GUARD` | 0.825 → 0.70 | 0.000 | banany338 v2 |
| swap agreement | 4 of 4 → 3 of 4 | 0.000 | banany338 v3 |
| swap agreement + cap | 3 of 4 and cap 40 | **−0.004** (0.527) | banany338 v6 |
| swap in positive mode | 5 settings | 0.000 to −0.001 | [767339](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/767339) |
| ICE/GL scores inside the ranks 2-25 fusion | add | −0.001 (0.532 → 0.531) | 767339 |
| GLACIER-PosNeg layers, arm-b, DreaMS-GINE arm, swap variants | 8 submissions | 0.000 (all 0.531) | [cosmorin ledger](https://www.kaggle.com/code/cosmorin/casmi26-claimed-vs-reproduced-scores-verified) |
| KEEP1 lock on the fusion on top of STRAT | add | −0.001 (0.524 → 0.523) | alexchilton |

**Not measured publicly:**
- AN2 share (top half of eligible molecules vs all), which is what our `fork531_an2full` tests;
- the STRAT weak-group threshold;
- the six-scorer fusion weights on the 0.531 stack.

So `fork531_an2full` is a genuinely new one-change arm. The only measured loss from loosening a rank-1 knob (cap 40,
−0.004) shows that widening a lever can cost about one molecule.

## Priority 3: papers and models

Two papers appeared after 12-03. Neither can be dropped in within 24 h.

| Item | What | Usable? |
|---|---|---|
| PiFA, [arXiv 2612.14462](https://arxiv.org/abs/2612.14462) (12-09) | contrastive retrieval with a physics-guided peak-fragment alignment that is used only during training; the authors report SOTA on MassSpecGym | no code or weights found; needs training |
| SOUR, [arXiv 2612.12176](https://arxiv.org/abs/2612.12176) (12-07), [coleygroup/SOUR](https://github.com/coleygroup/SOUR) | synthetic-data scaling and test-time adaptation for de novo elucidation; the authors report SOTA identification accuracy | needs training data provenance checked and test-time compute; de novo has not moved this board |

A Hugging Face search found no new MS/MS structure models.

## Top actionable levers, ranked

Expected values are judgements from the evidence above, not measurements.

| # | Lever | Expected public gain | Evidence | Risk |
|---|---|---|---|---|
| 1 | **Add cosmorin's Iter17 ranks 2-25 fusion to fork531.** Attach `casmi26-neon-3neural-scorers` and the `neon17_12arch_fdb` cell, or fork banany338 v7 or mizeroluckygall unchanged | +0.001 (0.531 → 0.532) | strong: three accounts, a submission id, KEEP1 so rank 1 cannot change | compliance: no training code for the 11 checkpoints, against the 12-07 ruling. Keep it out of at least one pick |
| 2 | **Run `fork531_an2full` as one attributable change against fork531,** and keep it only if it scores at least fork531 | unknown; ±1 molecule | none public; the cap-40 loss is the nearest analogue | low compliance risk (no new inputs) |
| 3 | **Leave the swap knobs (`C2_CAP` 15, `C2_LIB_GUARD` 0.825, 4-of-4 agreement) at their defaults.** Do not spend a submission on them, or on the exp49x super cells | 0 | eleven public arms scored 0.000 or worse | the super cells failed a byte-identical rerun (0.430) and add unaudited weights |

## What changed / does it change the plan

There is no new public lever worth more than one molecule, and no verified public score above 0.532.

The plan holds: submit fork531 and the AN2-wide variant. If a submission slot is left, add one Iter17 arm (fork531 +
neon17) for +0.001.

The 12-07 host ruling changes how the picks should be chosen:
- the training code for the Iter17 scorers is missing;
- the lineage's `vt0`/`vtlp` and analog rankers are still unanswered.

So the two final picks should not both carry Iter17. The safer pair is:
- pick A: the best of fork531, `fork531_an2full` or +Iter17 by public score;
- pick B: fork531 without the cosmorin scorers.

Gold (0.553) is about five molecules beyond the public frontier and stays out of reach.

## Not established

- Which code produced the 0.534-0.535 team scores in the exp49x family, or hewulayu's team's 0.539.
- Whether Iter17's +0.001 holds on the private 69%. It is one molecule on the public split.
- The training data provenance of the DreaMS adapter (`n10705013`) and the DN model (`aideesis`).
- Whether the host will re-rank medals after compliance review.
- Our own fork531 and `fork531_an2full` scores, which are pending.
