# Literature and checkpoint delta, 2026-10-30 → 2026-12-06

A delta on [2026-11-14-scorer-options](../2026-11-14-scorer-options/methods.md) and
[2026-10-30-casmi-sota-delta](../2026-10-30-casmi-sota-delta/methods.md); items those cover are not repeated.
Swept 2026-12-04 to 12-06 with 11 days left (deadline 12-14).

Searched: arXiv full-text search pages, sorted by announcement date ("tandem mass spectra", "MS/MS molecule",
"mass spectrum molecular", "mass spectrometry metabolite", "metabolomics", "spectra molecule retrieval", "natural
products spectra"). The arXiv export API returned HTTP 429 again, so the search pages stood in for it. Also:
the bioRxiv API for every 2026-10-30 → 12-06 posting in bioinformatics, biochemistry, systems biology, plant
biology and microbiology (2,626 postings, keyword-filtered); HF papers, models and datasets; the Zenodo API;
`gh search repos --created >2026-10-30`; and commits on pluskal-lab/MassSpecGym, pluskal-lab/DreaMS,
coleygroup/{ms-pred,MIST,FRIGID}, HassounLab/JESTR1, BAMeScience/fiora, matchms/ms2deepscore and
autonlab/msms-retrieval. All numbers are author-reported. Nothing was downloaded or run; only READMEs, model cards
and abstracts were read.

**Short version:** two items could be used in 11 days, and neither is a new scorer we can simply attach. (1) The
MassSpecGym reranking audit [2611.28096](https://arxiv.org/abs/2611.28096) and MS-AGG
[2611.40614](https://arxiv.org/abs/2611.40614) both find that a learned LambdaRank or MLP aggregator over existing
scores, plus cheap features (mass-feasible peak coverage, predicted-FP and reference-neighbourhood similarity), gives
+7 to +11 hit@1 on MassSpecGym. (2) The official Zenodo record of ICEBERG 2.1 and GLACIER `msg_sim` weights (MIT)
is a cleaner-provenance copy of models already in the lineage. UltraMS, a new GNPS/MassIVE spectrum encoder under
Apache-2.0, beats DreaMS by about 3-4 points top-1 but needs a head trained for it. No new de novo or NP-database
release changes the plan.

## Papers

| Date (v1) | Paper | What | Numbers (author) | Weights / licence | Rule status | 11-day relevance |
|---|---|---|---|---|---|---|
| 2026-11-17 | [2611.28096](https://arxiv.org/abs/2611.28096) Auditing two-stage MS/MS retrieval on MSG v1.5 (Xue, Wu, Zhang) | Stage 1: frozen DreaMS (`embedding_model_massspecgym.ckpt`-style "data-safe" checkpoint) + composite count FP (Morgan2 + atom-pair + RDKit path + MACCS, 6,311 dims), 3-seed contrastive heads. Stage 2: support-gated LightGBM LambdaRank over 10 score + 26 **mass-feasibility** features (matched-peak count/fraction, feasible edges, intensity coverage, exclusive support, m/z-region coverage, each also as a difference from the shortlist mean, 20 ppm) | Official MSG test: Stage 1 R@1 21.01, MRR 34.51 → final **R@1 31.05, MRR 43.79**, R@20 72.62. Score-only tree 27.86 → feasibility tree 30.37 (**+2.5 R@1 from the peak-coverage features**). Spectrum-blind controls: candidate-only 7.87 R@1, training-mean spectrum 13.75 | No code or weights found | MSG-trained only; no NIST mentioned | **Medium-high.** The feasibility features are RDKit/formula arithmetic on our top-25 and drop into an existing LambdaRank or z-blend. The shuffle controls also warn that much of the reranking gain is candidate prior |
| 2026-11-30 | [2611.40614](https://arxiv.org/abs/2611.40614) MS-AGG (Wang, Chen, Hassoun) | Learned aggregator (linear pairwise / MLP / LambdaMART / YetiRank) over FLARE + JESTR + ICEBERG 2.1 scores and 16 derived features: DreaMS-head predicted FPs (Morgan r2/r3, Avalon, atom-pair), query- and candidate-centred reference-library neighbourhoods (MSG train + MSnLib) | MSG formula pools hit@1: best single tool ICEBERG 35.94 → **47.33**; mass pools 46.15 → 54.66; Spectraverse PubChem 18.74 → 41.73. Ablation: scores alone 40.72, features alone 24.91, all 46.98. **ICEBERG is the largest single contributor; JESTR adds −0.05** | Code [HassounLab/MS-AGG](https://github.com/HassounLab/MS-AGG) **MIT** (created 2026-11-29). The paper's code-and-weights ZIP holds FP-mapper weights plus retained FLARE/JESTR/ICEBERG checkpoints; no download link is in the repo docs yet | FLARE, JESTR and ICEBERG `msg_all` are MSG-trained (MSG allowed, 757307); see the ICEBERG `msg_all` CE caveat below | **Medium.** It confirms that a learned ranker over scorers beats fixed z-blends, and that JESTR is worth nothing once other scorers are present, which matches our −0.022 JESTR RRF result. The neighbourhood features (query vs reference-library molecules near each candidate) are cheap to copy |
| 2026-10-31 | [2611.01352](https://arxiv.org/abs/2611.01352) FACET (Che, Xu, Du) | Exhaustive feasible-formula enumeration (automaton over element counts, RDBE/valence) + a small neural head on a pretrained spectrum encoder | NPLIB1 top-1 formula 0.859 (adduct known) vs 0.766 for the best baseline; 0.729 vs 0.660 (adduct unknown); CASMI 2022 recall 1.000 | No code found | NPLIB1 training (CANOPUS; no NIST stated) | Low. Our pools are candidate-SMILES based, so the formula is implied. Useful only for a formula-posterior feature, and there is no code |
| 2026-10-29 | [2610.40264](https://arxiv.org/abs/2610.40264) SI-DQN | RL policy for when to request extra IR/NMR measurements | Simulated multimodal data only | None | n/a | None |
| 2026-11-03 | [bioRxiv 2026.10.28.762558](https://www.biorxiv.org/content/10.64898/2026.10.28.762558v1) DEEPNET-LLM (Melnik, …) | Molecular community networking restricts the search to a query's neighbourhood in the global metabolome; an LLM propagates structure from neighbours | Claims **84.7% top-1** on 900 unreleased standards and 85.9% on a random MSG subset (no stereo) | No code found (`gh search` empty); CC BY-ND preprint | Needs an LLM; whether it runs offline is unknown | None in 11 days. The claim is extraordinary and unaudited. The neighbour-propagation idea resembles our analogue-library route |
| 2026-11-24 | [bioRxiv 2026.11.14.766667](https://www.biorxiv.org/content/10.64898/2026.11.14.766667v1) UltraMS (Li, …, Xia) | ~200M dual-polarity transformer, masked-peak SSL on **160.6M GNPS/MassIVE spectra** (3,062 MassIVE datasets), then RT and ion-mode stages | MSG FP retrieval top-1/5/20: mass track **17.09/33.35/54.89** vs DreaMS 13.24/26.27/45.68; formula track 14.08/29.03/51.68 vs 11.41/23.95/43.40; NPLIB1 32.98 vs 27.93 top-1; MSnLib single-spectrum top-1 27.15 vs 20.25 ([benchmarks README](https://github.com/Dsadd4/UltraMS/blob/main/benchmarks/molecular_identification/README.md)) | Code [Dsadd4/UltraMS](https://github.com/Dsadd4/UltraMS) Apache-2.0; checkpoints on HF (see below) Apache-2.0; preprint CC BY-NC-ND | Pretraining is public repository data (GNPS/MassIVE, no NIST named), the same provenance class as DreaMS; no host ruling names it | **Medium-low.** It is a drop-in replacement for DreaMS embeddings in any FP head or reranker feature, but it needs a head trained on train.parquet on the A100 (hours) and then a T4 pass (~0.8 GB). MassIVE plausibly contains timsTOF runs (not verified) |
| 2026-11-19 | [bioRxiv 2026.11.11.766011](https://www.biorxiv.org/content/10.64898/2026.11.11.766011v1) ANCHor | Fragment-anchor matching for library-unmatched features | Case studies only | Not checked | n/a | None |
| 2026-11-28 | [bioRxiv 2026.11.19.767847](https://www.biorxiv.org/content/10.64898/2026.11.19.767847v1) Casanovo-tims | Peptides, not small molecules: a timsTOF-specific de novo model beats Orbitrap-trained ones 4-8× in coverage at fixed precision | n/a for CASMI | CC BY | n/a | Indirect evidence that **instrument-specific fine-tuning on timsTOF matters**, which supports fine-tuning any Orbitrap/QTOF-trained scorer on train.parquet |

Nothing new on CASMI 2026 itself in primary literature (arXiv, bioRxiv). The 2026-10 audit
[2610.37979](https://arxiv.org/abs/2610.37979) and dIon [2610.06282](https://arxiv.org/abs/2610.06282) were covered
before.

## Checkpoints and data released since 2026-10-30

| Date | Artefact | Contents | Licence | Training data / NIST flag | Use in 11 days |
|---|---|---|---|---|---|
| 2026-11-16 | [Zenodo 24285358](https://zenodo.org/records/24285358) "ms-pred public models, ICEBERG 2.1 release" | `iceberg_msg_all_{gen,inten}.ckpt`, `iceberg_msg_sim_{gen,inten}.ckpt` (~41 MB each), `glacier_msg_sim.ckpt` (182 MB) | MIT | MSG only. `msg_all` uses **imputed collision energies** (FOAM, [2602.07709](https://arxiv.org/html/2602.07709), says the imputation used a NIST'20 ICEBERG, so lineage is unverified); `msg_sim` drops entries with missing CE, the **cleaner provenance** | **Yes, attachable.** A citable Zenodo copy of models already in the lineage. Prefer `msg_sim` for eligibility. Not a new scorer |
| 2026-11-03 | [coleygroup/ms-pred commit 8dfe2d3](https://github.com/coleygroup/ms-pred/commit/8dfe2d3ec7c6b89ef0fd9358301a91cc753f8ae3) | GLACIER MSG Dropbox link replaced; checkpoints now declare supported adducts and instruments (MSG configs: `[M+H]+`, Orbitrap/QTOF), and inference **raises `UntrainedInstrumentError` / `UntrainedAdductError`** for undeclared types | MIT | n/a | **Watch:** a notebook that pulls a newer ms-pred and passes a timsTOF instrument tag or a non-[M+H]+ adduct will crash. Legacy checkpoints only warn. Pin the commit in use |
| 2026-11-20 → 12-02 | HF [dsadd4/UltraMS-Unsupervised](https://huggingface.co/dsadd4/UltraMS-Unsupervised), [UltraMS-MoNA-Contrastive](https://huggingface.co/dsadd4/UltraMS-MoNA-Contrastive), [UltraMS-Search](https://huggingface.co/dsadd4/UltraMS-Search) | ~0.8 GB each; 1024-d (512-d for Search) embeddings | Apache-2.0 | Unsupervised: GNPS/MassIVE. MoNA-Contrastive: MoNA, a mixed-licence aggregate that may include records whose upstream terms forbid redistribution (not verified). Search: UltraAtlas spectrum↔spectrum contrastive | Possible (see UltraMS row above). Use Unsupervised for the cleanest provenance |
| 2026-11-29 | [HassounLab/MS-AGG](https://github.com/HassounLab/MS-AGG) | Aggregator code, configs, retained ranker checkpoints. FP-mapper weights are referenced in [docs/ARTIFACTS.md](https://github.com/HassounLab/MS-AGG/blob/main/docs/ARTIFACTS.md), with no public download link found | MIT | MSG + MSnLib | Code reference for features. The rankers are trained on MSG pools, so retrain on our own validation |
| 2026-11-19 | [ms2deepscore 2.11.1](https://github.com/matchms/ms2deepscore/releases/tag/2.11.1) | Optimiser/evaluator fixes; no new weights (latest model is still Zenodo 13897744 v5) | Apache-2.0 | n/a | None |
| 2026-11-24 | [pluskal-lab/MassSpecGym](https://github.com/pluskal-lab/MassSpecGym) | Only a `setuptools<82` pin; no new data or leaderboard. DreaMS repo unchanged since 2026-06-05; HF `roman-bushuiev/DreaMS` unchanged since 2026-04-15 (already holds `embedding_model_massspecgym.ckpt`) | MIT | n/a | None |
| 2026-12-03 | [Zenodo 24776847](https://zenodo.org/records/24776847) MSnLib MS2 with MS1 windows | MSnLib v8 MS2 with an isotope MS1 window prepended (for SIRIUS-style formula tools) | CC BY 4.0 | Open (MSnLib) | Low. Formula/isotope work only; test data are MS2 only |
| 2026-11-25 | [Zenodo 24535407](https://zenodo.org/records/24535407) FragHub internal molecule DB | 7.95M InChIKeys with SMILES, ClassyFire and **NPClassifier** labels (82% have an NP pathway) | CeCILL-2.1 | **Unverified provenance**: it is the lookup table FragHub uses to annotate spectral libraries, which can include NIST/commercial library entries | Low. Could supply NPClassifier pathway labels for a class prior, but our pools already have such features and provenance is unclear |
| 2026-12-05 | [Zenodo 24780280](https://zenodo.org/records/24780280) "Beyond database size" companion data | ClassyFire tables for spectral DBs (incl. NIST26, METLIN, mzCloud, MSG, NPLIB1, Spectraverse) and structure DBs (LOTUS, COCONUT, PubChemLite, …) | CC BY 4.0 | **Contains NIST26 / commercial-library InChIKey lists**: do not use as candidates or features | None (analysis paper; avoid the NIST-derived tables) |
| 2026-11-30 | HF [mendoanjoe/glacier-massspecgym-noncf-repro](https://huggingface.co/mendoanjoe/glacier-massspecgym-noncf-repro) | Third-party reproduction scripts only, no weights | MIT | n/a | None (not official; host requires official or fully reproducible checkpoints) |

NP structure databases: no new COCONUT data release (the [Steinbeck-Lab/coconut](https://github.com/Steinbeck-Lab/coconut)
v1.2.0 of 10-22 and v1.2.1 of 11-05 are web-app/dependency releases). The latest LOTUS frozen export is still v11
of 2026-04-13 ([Zenodo 19360665](https://zenodo.org/records/19360665)). A COCONUT 13C-NMR shift prediction set
(Zenodo 24872452, 12-05) is irrelevant to MS.

## Community repos (not primary literature; leads only)

- [zhiying-0328/casmi26-scorer-v2](https://github.com/zhiying-0328/casmi26-scorer-v2) (no licence, 12-05): argues the
  public kit scorer quantises fragment m/z to 0.24-0.98 Da and so cannot see mass defect. It replaces that with
  float32 plus a multi-scale sinusoidal m/z encoding (shortest period 0.008 Da) and a peak-pair mass-difference bias.
  Own 2,000-molecule validation (255 decoys each): MRR 0.603 → 0.728, NP subset 0.525 → 0.699. But blending it into
  the public 0.512 pipeline at weight 0.33 scored **0.497 public LB (−0.015)**. Same lesson as before: changing
  the neural score moves rank 1, and the 0.512 gates were tuned on the public LB.
- [zohebwaghu/molecule-id-from-mass-spectra](https://github.com/zohebwaghu/molecule-id-from-mass-spectra): a 3.26M
  pool (train + COCONUT + PubChemLite + 2.39M PubMed-cited PubChem) with LightGBM LambdaRank, LB 0.243. Its
  coverage note is useful: the PubChem slice raised never-seen-structure pool coverage from 20.4% to 24.2% on its
  validation.
- [wangrss/Spec2Formula](https://github.com/wangrss/Spec2Formula): formula ranker; weights private. Not usable.

## Not found / not established

- No new MSG-trained structure scorer checkpoint (fingerprint, contrastive or forward) since 10-30 beyond the
  ICEBERG/GLACIER Zenodo re-release; no new FLARE, JESTR, MIST, DreaMS or FIORA weights.
- No new NIST-free de novo generator with weights (GEMS, MARLIN v2 still have no code).
- No primary-source paper or host write-up on CASMI 2026 solutions.
- 2611.28096: code not found; "data-safe DreaMS checkpoint" is not defined in the excerpt read (assumed to be
  `embedding_model_massspecgym.ckpt`, unverified).
- MS-AGG: the code-and-weights ZIP location is not in the repo docs; whether the paper checked MassSpecGym
  test-fold contamination for its reference neighbourhoods was not read (text truncated).
- UltraMS: timsTOF share of the MassIVE corpus; T4 throughput; whether the host would treat it like DreaMS
  (official checkpoint, Apache-2.0, public data). Probably allowed, but not ruled on.
- ICEBERG `msg_all` CE-imputation lineage (NIST'20 ICEBERG?) is still unverified; `msg_sim` avoids the question.
- DEEPNET-LLM's 84.7% top-1 has no code or independent check.
- The arXiv export API was rate-limited (HTTP 429), so arXiv coverage relies on keyword search pages and may miss
  papers whose abstracts avoid the query terms. bioRxiv coverage is limited to the five categories scanned;
  ChemRxiv was not systematically scanned.
