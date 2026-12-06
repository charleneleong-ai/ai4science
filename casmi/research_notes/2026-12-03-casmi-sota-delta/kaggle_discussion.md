# Kaggle forum and leaderboard: delta since 2026-11-14 (pulled 2026-12-03)

Delta on [2026-11-14 notes](../2026-11-14-scorer-options/kaggle_discussion.md). Pulled through the Kaggle MCP
(`list_competition_topics` pages 1-3, sorted Recent; `get_forum_topic` with comments; `search_content`) and the
Kaggle CLI (leaderboard CSV, 2026-12-03 07:57 UTC). 197 topics in total; about 45 created or active since 11-14.
Read-only: nothing posted, submitted or created.

Host posts are by Marie Killian and David Healey (author type HOST). Participant numbers are their own single
public-LB submissions unless a submission id is given.

## Leaderboard (CLI CSV, 2026-12-03 07:57 UTC, 6,619 teams)

| Rank | Team | Score | Submissions |
|---|---|---|---|
| 1 | pjmathematician | 0.573 | 382 |
| 2 | Shehab Alshehabi | 0.570 | 351 |
| 3 | Legends (5 members) | 0.557 | 306 |
| 4 | Ignis in Specu | 0.549 | 258 |
| 5 | trust LB | 0.549 | 139 |
| 6 | istinetz | 0.547 | 66 |
| 7 | democat | 0.546 | 219 |
| 8 | Oleksandr Parfionov | 0.543 | 213 |
| 15 | Savko | 0.537 | 337 |
| **22 (gold line)** | Gemini IS ALL YOU NEED | **0.533** | 187 |
| 99 | Breaking Bonds (ahmedberatozer, the ICEBERG/GLACIER package author) | 0.520 | 308 |
| 101 | Baidalin Adilzhan [dsmlkz] (kozykappa) | 0.520 | 105 |
| 122 | llmcini (ozertuu) | 0.520 | 107 |
| 174 | A Failed Batman (koushikrudra) | 0.519 | 263 |
| 206 | Jose Pedro Solano | 0.518 | 32 |
| 217-405 | dennis6886, goodpjw2008, alex chilton, Mizero Lucky Gall, easonyanyan, JK #2 (jtheyogi), banany338 | 0.517 | |
| 1350 | **charyeezy (us)** | **0.511** | |

- 88 teams are above 0.520 and 53 sit at it; 211 are above 0.517 and 259 at it. The public frontier is a crowd of
  forks, as on 10-30.
- From 0.540 (11-14) the top moved to 0.573; the gold line from ~0.52 to 0.533. Gold is now 0.022 above us, about
  three public molecules moved from absent to rank 1 (0.0076 each) or six from rank 2 to 1.
- Leaders checked for public CASMI notebooks with `kaggle kernels list --user`: pjmathematician, shehabalshehabi,
  istinetz, goonew, w1326627677, rafiko1, beaachcities, ryosukesaito, bamps53. None has one.

## Host rulings since 11-14

| Date | Ruling (quoted or close paraphrase) | Thread | Consequence |
|---|---|---|---|
| 11-16, 11-22 | Public weights may be loaded only if "the code and permitted data that produced them are available"; "Bit-identical reproducibility is not required if the model and final solution can be reproduced within a reasonable delta." | [756893](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/756893), [748882](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/748882), [750330](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/750330) | The standard every lineage asset is judged by; the burden sits with the team |
| 11-22 | "One submission being disqualified does not automatically disqualify the other." Tables may be rebuilt from permitted data with own published code (not byte-identical) | 756893, 748882 | Two final picks can hedge compliance risk independently |
| 11-22 | Official DreaMS `ssl_model.ckpt` is allowed; MassSpecGym is allowed (NIST used only for cleaning) | 748882, [744470](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/744470) | Confirms 11-14 reading |
| 11-22 | GLMR and JESTR original checkpoints may be used "if ... publicly available with documented original training code and permissible data" | 750330 | Only a licence/provenance check stands between these and a submission |
| 11-22 | A PubChem depositor flag that includes NIST MSDC: "If this information is available through PubChem, then it is allowed." | 744470 | The lineage's documentation prior is safe |
| 11-23 | "Class 3 molecules by definition need to be found by de novo generation (not database retrieval)." MassSpecGym ICEBERG/GLACIER checkpoints allowed | [761105](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761105) | NIST-imputed collision energies in MSG ICEBERG not addressed |
| **11-28** | **Class 3 is "not directly reachable by retrieval using PubChem and COCONUT. Using the method you described [a fixed set of one-step transforms applied offline to an allowed pool, saved to a table, looked up by precursor mass] to build up your retrieval database is allowed (with enumeration happening either offline or at inference time)."** Class labels are for analysis only | [761952](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761952) | The virtual tier (47.7M one-step derivatives) and the analog channel are explicitly legal; so would be a two-step or larger enumerated tier |
| 11-23 | Code in public Kaggle datasets is covered by the rule-6 sharing provision; "you are responsible for the reproducibility of anything you use" | [761272](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761272) | Helper code shipped in datasets (ICE/GL runners, analog code) is usable |
| 11-23, 11-28 | Open LLMs: "unless they are provenanced back to the data ... they are not reproducible." LLM-generated training labels follow the same rule | [760387](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/760387) | Asked by istinetz (rank 6), who planned to fine-tune a ~0.8B Qwen |
| 12-01 | Models trained on competition data (alone or with permissible external data) may be used in a winning solution and released under MIT | [762928](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762928) | |

**Still unanswered** (no host reply as of 12-03 08:00 UTC):
- [762314](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762314) (11-27):
  yes/no per input of the 0.509 notebook: Özer engine-1 assets (seeds unrecorded, commands not logged), prvsiyan
  FP models and `rank_train.npz`, kit scorer checkpoints whose run notebooks are now 403, candidate banks without
  builders, **`ishankarnick/casmi26-vt0` + `casmi26-vtlp` "precomputed tables with no generator"**, mounted-but-unread
  files, and whether compliance removal re-ranks medals.
- [764288](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764288) (12-02):
  the same four asset families; claims they account for "up to ~20%" of public score versus pipelines rebuilt from
  verifiable sources.
- [764183](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764183) (12-02):
  re-scoring versus disqualification, what "reasonable delta" means numerically, and whether the review covers medals.
- [764475](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764475) (12-03):
  participant-trained public weights, assets without licence, MIST 4M-aug (MSG + GLACIER-simulated spectra).
- [750330](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/750330) follow-up
  (12-02): whether a retrain of prvsiyan's FP models with the published scripts "within a reasonable delta" is the
  expected evidence.

Reading: every public notebook above 0.505 depends on the same contested assets; the host has said a team must
supply training code, not that any named asset passes. A team that picks two lineage notebooks carries the same
risk twice.

## Methods threads with numbers (participant-reported)

| Thread | Author (rank) | Finding |
|---|---|---|
| [764460](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/764460) 12-03 | kozykappa (team 101) | 0.517 → 0.520: V66AG in dennis6886's public reproduction, then a formula-consensus evidence overlay (rank, ±5 ppm mass fit, formula consensus in top 10, PubMed/LOTUS/PubChem documentation; rank 1 replaceable only from ranks 2-4), then ICEBERG 2.1 + GLACIER isomer rerank, z(rank) + 0.5 z(ICE) + 0.5 z(GL) within same-formula groups. ICE+GL cannot swap 2-member groups (z ties); it moves only groups of ≥3 where both simulators agree. Order matters: ICE+GL after the overlay on the 0.515 base scored 0.513. NLC was neutral (0.520 with and without). The ICE+GL cell looks dead in the commit log (pip fails on Python 3.13) but works in the scoring rerun because the frozen pipeline builds `ice_site` first |
| [761171](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/761171) 11-23 | kozykappa | NPX natural-product-likeness LightGBM: 0.501 → 0.505. Did not move: APRIOR with test-matched labels, final clean-up, a MassBank/GNPS validation set ("neural consensus layers hurt locally but help on LB"). Warns some public datasets on higher notebooks hold random demo weights |
| [762779](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762779) 11-29 | suyuchuan | Identity-disjoint CV 0.75 against LB 0.109; on 125 molecules a pure-noise +0.005 appears 45% of the time and +0.01 one time in five |
| [762554](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/762554) 11-28 | Asterios Panoras (0.516) | Looking for teammates; no method |
| [760105](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/760105) 11-18 | (0.492) | Overnight research loop open-sourced; not read in full (below the frontier) |
| [763616](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/763616), [763617](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/763617) 12-01 | | Provenance queries on `taeyangg4/casmi26-extlib-gnps-full` and `bgunshui/casmi26-scorer-v2-model` (both in our stack) |
| [763139](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/763139) 11-30 | | Asks for MS2Forge pretrained checkpoints; no answer |

## Evidence about the leaders (0.533-0.573)

- **CONFIRMED:** no top-25 team has a public CASMI notebook or a method post. The only top-10 forum activity found is
  istinetz (rank 6, 0.547 on 66 submissions, the fewest in the top 10) asking on 11-19 whether a fine-tuned small
  open LLM (~0.8B Qwen) is legal, and tizawa3 (rank 204) asking about LLM pseudo-labels. Neither says what it does.
- **CONFIRMED:** Ahmed Berat Özer's team (Breaking Bonds, 0.520), the author of the public ICEBERG/GLACIER packages
  and the engine-1 models, sits at the public frontier, not above it. The lineage's own authors are not in gold.
- **HINTED:** the leaders' submission counts (300-380 for ranks 1-3) suggest a private validation loop or heavy board
  probing; istinetz's 66 suggests a different, offline-validated method. Inference only.
- **SPECULATION:** the 0.517 → 0.573 gap is about seven public molecules moved from absent to rank 1. Public
  probes say ~0.46 of the frontier's 0.517 comes from rank 1 and ~0.01 from ranks 3-25 (banany338, notebooks.md), so
  the leaders must be finding answers the lineage's lists do not contain (recall), not reordering better.
