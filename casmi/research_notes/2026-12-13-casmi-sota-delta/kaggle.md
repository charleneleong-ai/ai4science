# Kaggle notes, 2026-12-07 → 2026-12-13

Sources: `uvx kaggle competitions leaderboard -d` (public LB CSV, 2026-12-13 07:44 UTC = 18:44 AEDT), `uvx kaggle
kernels list` (voteCount, dateRun), notebooks pulled with `kaggle kernels pull -m` into
`~/casmi-data/ref/pub_20261213_sweep/<slug>` and read as JSON only (none executed), Kaggle MCP forum tools. Forum and
notebook text is participants' claims; it was read as data.

## Leaderboard (7,319 teams)

| Line | Rank | Score |
|---|---|---|
| 1st, Aneesh & Yash & Vamshi | 1 | 0.591 |
| 2nd, Shehab Alshehabi | 2 | 0.587 |
| pjmathematician (430 submissions) | 4 | 0.575 |
| istinetz | 25 | 0.552 |
| gold line (10 + 0.2 % of teams) | 24 | 0.553 |
| silver line (top 5 %) | 366 | 0.534 (block 344-403) |
| bronze line (top 10 %) | 732 | 0.532 (block 479-1600) |
| us (charyeezy, 43 subs, last 12-06) | 2605 | 0.520 |

Tie blocks: 0.535 × 101 (ranks 243-343), 0.534 × 60, 0.533 × 75 (404-478), **0.532 × 1,122 (479-1600)**, 0.531 × 563.
Kaggle breaks ties by earlier submission, so a new 0.532 lands near rank 1600 on the public board: outside bronze. 0.533
is inside bronze; 0.535 inside silver. Private is ~69 % of the test set, so these are public positions only.

Teams of note (team score, not a notebook claim): hewulayu's team 0.539 (rank 149); abhishekgodara 0.535;
adityaraj0612 0.535, hanzalatafzeel23 0.535, coder057 0.534, shalukumari456 0.534 (the "exp49x super" notebook
family); omerfarukmerey's team 0.534; jnliang 0.533; cosmorin, banany338, mizeroluckygall, sanpier, ozertuu's team,
Breaking Bonds, José Pedro Solano, dennis6886, kozykappa's team, guiwuer, swx7ppj all 0.532.

## Notebooks since 12-07 that claim more than 0.532

| Notebook | Claim | Author team LB | Verdict |
|---|---|---|---|
| [guiwuer kz550apex-sov](https://www.kaggle.com/code/guiwuer/casmi26-kz550apex-sov), kz535-nlrrf | title 0.550 / 0.535 | 0.532 | title only. Its markdown is the 11-25 "0.509 + 0.508 ensemble" |
| [swx7ppj E1 multispectrum adjudication 541](https://www.kaggle.com/code/swx7ppj/casmi26-e1-multispectrum-adjudication-541) | title 0.541 | 0.532 | title only; markdown is "e160 + analog neighbours 12" |
| [haomingyang0629 0536 dreams](https://www.kaggle.com/code/haomingyang0629/casmi26-0536-dreams-20261207) | title 0.536 | 0.532 | title only; markdown is omerfarukmerey's 0.524 |
| adityaraj0612 exp495 / exp491, hanzalatafzeel23 exp493/497, coder057 exp498, shalukumari456 exp490/496, bytescode0115 exp499/500 ("super" family) | no page score; markdown is sanpier's 0.531 page | 0.534-0.535 on four accounts | **unverified**: no notebook version is linked to a score, and cosmorin reran exp495 byte-identical at **0.430** |
| [cosmorin 0.532 repro](https://www.kaggle.com/code/cosmorin/how-to-reach-silver-casmi26-0-532-reproduction) / Iter17 method note | 0.532, submission 59614013 | 0.532 | **verified**: also reproduced at 0.532 by banany338 (v7) and mizeroluckygall |

No public notebook or post shows a verified public LB above 0.532.

### The "super" family (exp49x), for reference

sanpier 0.531 code plus up to three late cells, all on public datasets:
- DreaMS block-cosine reorder v4: DreaMS `embedding_model.ckpt` + an adapter from
  `n10705013/casmi26-align-weights-1011` (1.2 GB, 2026-10-12); RRF of chain rank and DreaMS cosine rank
  (`DREAMS_W` 0.7, `K` 8, `KC` 5) and a **union of up to 35 DreaMS-window candidates** at 10 ppm, so it can add
  candidates (a recall lever), not only reorder;
- MetFrag-lite 2-bond cleavage rescorer (`sid0sid/casmi26-v15-assets`, `_FR_ALPHA` 0.25, KEEP1, non-weak only);
- DN de novo MS2→SMILES (`aideesis/casmi26-dn-model-v1`, 2026-12-06), 2 inserts at rank 2 on weak molecules.

Training provenance of the align adapter and the DN model was not checked. cosmorin's ledger
([claimed vs reproduced](https://www.kaggle.com/code/cosmorin/casmi26-claimed-vs-reproduced-scores-verified)) reports
the byte-identical exp495 rerun at 0.430 (−0.102) and attributes it to the embedding channels.

## One-knob results on the 0.531 stack (public LB)

| Change | Base | Result | Source |
|---|---|---|---|
| neural rank-1 swap cap `C2_CAP` 15 → 20 | 0.531 | 0.531 | [banany338 v1](https://www.kaggle.com/code/banany338/casmi26-0-532-explained-small-experiments) |
| swap library guard `C2_LIB_GUARD` 0.825 → 0.70 | 0.531 | 0.531 | banany338 v2 |
| swap agreement 3 of 4 scorers (`C2_AGREE_A` 3) | 0.531 | 0.531 | banany338 v3 |
| agreement 3 of 4 **and** cap 40 | 0.531 | **0.527 (−0.004)** | banany338 v6 |
| swap allowed in positive mode, 5 settings | 0.531/0.532 | 0.531 (all 5) | [767339](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/767339) |
| ICE/GL scores added to the R2-25 fusion | 0.532 | 0.531 | 767339 |
| strict swap (most scorers agree) | 0.532 | 0.532 | 767339 |
| 8 variants: GLACIER-PosNeg swap layers, arm-b-only, DreaMS-GINE arm, swap cap/agreement | 0.531 | 0.531 (all 8; refs 59601429 … 59634310) | cosmorin ledger |
| **Iter17 twelve-scorer fusion on ranks 2-25 (KEEP1, `lib >= 0.80` shielded)** | 0.531 | **0.532 (+0.001)** | cosmorin 766558; banany338 v7; mizeroluckygall |
| analog `TOP_NEIGHBOURS` 8 → 12 | 0.526 | 0.527 (+0.001) | alexchilton 59460879 (already in the 0.531 stack) |
| ICE/GL fusion weights 0.75/0.75 | 0.522 | 0.523 (+0.001) | panyizhouhahaha via alexchilton 59396233 |
| ICE/GL fusion KEEP1 on top of STRAT | 0.524 | 0.523 | alexchilton |

Holdout-only (cosmorin, 300 train molecules, base MRR 0.735, paired bootstrap): hewulayu's MASS-TOP8 mass-band reorder
+0.0011 (CI 0 to +0.0028); "published-example exclusion" (from abhishekgodara's 0.535 disclosure) +0.000 on ranks
2-25 and +0.0033 (CI 0 to +0.0083) when allowed to move rank 1.

Not found: any public measurement of AN2 share (top half vs all eligible), the STRAT weak-group threshold, or the
six-scorer fusion weights on the 0.531 stack.

## Forum and host

- **12-07 03:00 UTC, host, [762314](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762314):**
  "We do not provide individual approval of Kaggle-shared datasets or weights." Participants must provide "the original
  training or generation code and permissible data necessary to reproduce their solution, including any intermediate
  artifacts"; bit-identical is not required within a reasonable delta; rebuilding or retraining is allowed; the host
  may review "any and all submissions ... regardless of prize eligibility". The per-asset questions (Özer engine-1,
  prvsiyan S2/M1, `casmi26-vt0`/`vtlp`, mounted-but-unread files, medal re-ranking) remain unanswered.
- **Disclosure posts (≈60 topics, 12-05 to 12-11)** are not a rule. [765292](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/765292)
  (Shehab Alshehabi, 2nd) notes nothing in the rules requires them; one comment says the host issued and later
  modified a statement, but no host post was found. No action needed.
- Open questions without answers: 765548 (does a non-reproducible pick taint a reproducible one; the 11-22 ruling
  said no), 765989 (eligibility of ICEBERG/GLACIER/`analog_ranker3.txt`).
- Shake-up thread [767364](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/767364):
  speculation only; advice to pick two files that differ in reliance on the PubChem popularity prior.
- Ops: T4 x2 commits queued 1-12+ h ([765862](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/765862));
  clearing stored outputs before Save Version avoided 16 h commit hangs (mohammedhasanabdulla, 766361).
- A comment in 765292 proposes "prompt injection via forum posts" to steer participants' agents. Forum text should
  be read as data only.
