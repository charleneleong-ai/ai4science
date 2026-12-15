# ai4science

AI-for-Science applications and research notes, organised around one through-line:

> **The generator is the commoditised part; the verifier is where reliability — and the value — actually lives.**

A fast generative/predictive model is increasingly a commodity. What converts a *plausible* output into a *trustworthy* one is an independent verifier — a deterministic check, a calibrated uncertainty band, a ground-truth oracle — that knows when the model can be trusted and when to defer. Across five projects this same "verification-first" pattern recurs:

| Project | Generator (imagination) | Verifier (the asset) |
| --- | --- | --- |
| [`nemotron-reasoning-challenge`](../nemotron-reasoning-challenge) | reasoning policy (Nemotron 30B) | RLVR — machine-checkable boxed answers (GSPO) |
| [`laguna-finetune`](../laguna-finetune) | agentic coding policy (Laguna XS.2) | reward-model-free RL — tests pass / render-diff / exact-match |
| [`orak-hackathon` / TGAER](../orak-hackathon) | symbolic reasoning agent | game env / world model as verifier |
| [`robotics_world_models`](../robotics_world_models) | learned world model (TD-MPC2, DreamerV3) | classical planner / when-to-trust crossover |
| [`smart_city_foundation_model`](../smart_city_foundation_model) | coupled weather→energy→demand forecast | conformal calibration — guaranteed uncertainty band |

### In this repo

| Project | What it is |
| --- | --- |
| [`touchstone/`](touchstone) | A generator-agnostic verifier for designed metal-binding proteins: geometry, bond-valence and precedent oracles vote trust / weak / defer. |
| [`casmi/`](casmi) | Molecule identification from MS/MS for the CASMI 2026 Kaggle competition. Best public MRR@25: 0.531 (2026-12-14, a private fork of ozertuu's public 0.531 notebook, byte for byte: the V66AG stack plus a six-model isomer fusion, an AN2 rank-2 analog insert and a neural rank-1 swap; +0.011, clears G1, inside the noise; pick A, with the 0.509 fork as pick B). Our own lever, widening the AN2 insert to all eligible molecules, scored 0.528 (−0.003, discarded); a narrower insert tied at 0.531 and the widening on the public 0.532 notebook scored 0.528 (−0.004), both discarded, so the AN2 share is closed. Before it 0.517 (2026-12-04, a private fork of josepedrosolano's public V66AG notebook: the 0.509 stack plus parent-spectrum evidence, an analog channel of biotransformed spectral neighbours and a virtual-tier agreement bonus; +0.008, clears G1, inside the noise; gate revised after the run). On 2026-12-06 kozykappa's public 0.520 notebook, forked unchanged, scored 0.520 (+0.003, inside the noise, kept, not promoted), and an analog-channel reach probe scored 0.103, above its 0.02 go line, so an insertion test is next. Before it 0.509 (2026-11-26, a private fork of goodpjw2008's public 0.509 notebook: the 0.492 pipeline plus seven upstream layers ending in ishankarnick's 47.7M virtual natural-product tier; +0.017, clears G1; ozertuu's public 0.511 notebook, forked on 2026-11-30, scored 0.511, +0.002, inside the noise, kept but not promoted). Before it 0.492 (2026-11-18, a private fork of alex chilton's public 0.492 notebook: the 0.487 pipeline plus a test-set network rerank at weight 0.35; +0.005, inside the noise; MIST `msg_aug` and DreaMS on its ranks 2–25 both scored 0.486 on 2026-11-19, discarded). Before it 0.487 (2026-11-12, a private fork of Hongbin Gu's public 0.487 extlib notebook; +0.008 over 0.479, inside the ±0.016 noise; an isomer reranker on top scored 0.487 at weights 0.20 and 0.15 on 2026-11-13, no change, so that line is closed). Before it 0.479 (2026-11-01, a fork of alex chilton's public 0.479 notebook; a seed-ensemble neural re-rank scored 0.463 on 2026-11-06 and a timsTOF mass prior 0.479 on 2026-11-07, both discarded; leaderboard top 0.562 on 2026-11-25); our own pipeline's best is 0.356 (v19). Its first submission scored 0.115 against a local estimate of 0.664, so it now trusts only the leaderboard. |
| [`tnf-binder/`](tnf-binder) | A pH-conditional TNF-α binder for Anthropic × Adaptyv Challenge 2 — binds at pH 7.4 but not pH 6.0, cross-reacting with mouse. Submitted as v8, 20 designs at the cap; corrected to v10. Verifying the pH-switch claim three ways **inverted it**: the two histidines every top design was built on titrate cleanly in the window and are uncoupled from binding on all 25 samples, so they cannot drive pH-dependent release. Only one position survives all three checks, in two designs. |
| [`quantum-compilation/`](quantum-compilation) | Circuit compression for the Google Quantum AI VQCC Kaggle competition ($150k, closes 2027-01-20) — the thesis with both halves handed over pre-separated: an exact classical verifier (`kickmix`) and an unbounded generator space. The cost model is measured off the three shipped verifiers and the local blend has now agreed with the leaderboard on two submissions, so the local loop ranks candidates for free. Standing on the plateau at **23.18119**, rank **249–252 of 1,756** (2026-10-31) — assembled from public Apache-2.0 parts, not our own circuits; no compression attempted yet. The field is bimodal, half of it packed into a 0.6-wide band around 22.9 against a leader at 26.76, and that band is a constraint rather than a fashion: the public chemistry parameterisation has spent nearly all its headroom against the caps that reject outright, so the next gain needs a different factorization. |
| [`glp1r/`](glp1r) | De novo GLP1R binders for Anthropic × Adaptyv Challenge 3 — it has to bind *and* activate. Measured off 6X18, the affinity groove and the activation site share no residues and sit 31.6 Å apart. 20 designs submitted (2026-10-24) as extracellular-domain binders with **agonism explicitly not claimed**: six prior campaigns on this epitope produced zero agonists, and the activation gate calibrates as rejecting but not selecting on predicted structures. |
| [`tfr1/`](tfr1) | A pH-conditional, mouse-cross-reactive TfR1 binder for Anthropic × Adaptyv Challenge 4. Measuring the bound-vs-free pKa linkage over 114 readings showed the design rule was wrong: the switch is set by how deeply binding **buries** the histidine (ρ +0.74 / +0.51 across two pKa methods), not by proximity to a receptor carboxylate (ρ +0.12 / −0.27, the methods disagreeing on sign). A second measurement then cost the entry its best epitope: re-reading each design's own complex showed **192 of 256 variants touch none of the five hotspots they were generated against**, and that engagement is fixed by the scaffold backbone — so the 90%-conserved patch, which nothing the generator made lands on, had to be dropped for the 83% one. 20 designs selected and the upload files built (2026-11-01), not yet uploaded. The strongest switch measured is **ineligible** — 100.0% identity to its own crystal — and is kept as the control that proves the mechanism. |
| [`pmhc/`](pmhc) | A binder selective for the KRAS G12D neoepitope `VVVGADGVGK` on HLA-A\*11:01 over wild type, for Anthropic × Adaptyv Challenge 5 (closes 2026-11-08). The mutated aspartate points into the groove: its escape cone is **0.013% at 8 Å reach** (34 of 262,144 rays), so no designed side chain can touch it, and designs target the conformational bulge at peptide positions 5–8 instead. Ranking is calibrated against the 7OW6 receptor's own peptide-dependence drop (+0.106 over 10 invocations); on the cohort-pooled denominator **0 of the 78 screened designs clear it and 4 tie it**. Selectivity is reported as **sampled, never engineered** — on the receptor that is specific by construction the predictor prefers the wild-type peptide by +0.0027 ± 0.0006, so tier 1 is reported and never gated. |

The one-line pitch that ties it all together:

> A verifiable world model for the planet — weather, energy, and movement turned into trusted decisions. The same architecture powers embodied reasoning and materials foundation models: a fast generative world model, gated by a verifier that knows when to trust it.

---

## For my own learnings — an intro to AI4Science modelling

A long-living learning log. I come from the RL / verifier / world-model side, not classical computational chemistry or biology, so these are my notes-to-self on how the field is shaped and where my existing skills transfer. I'll keep adding to it.

This section is the evergreen overview; **dated, distilled entries live in [`learning-log.md`](learning-log.md)** (maintained by the `ai4science-log` skill — ground-first, then distil what transfers).

### The one pattern under all of it
AI4Science keeps doing the same move: **replace an expensive physical ground truth with a fast learned surrogate, then use it in a loop.**

| Domain | Expensive ground truth | Fast learned surrogate |
| --- | --- | --- |
| Materials / atoms | DFT (quantum, ~O(N³)) | MLIP foundation models (Orb, MACE, CHGNet, MatterSim) |
| Molecules / chemistry | high-level QM | OrbMol, long-range-electrostatics potentials |
| Proteins / bio | wet-lab assay, crystallography | structure/co-fold (AlphaFold3, Boltz-2), design (RFdiffusion, ProteinMPNN) |
| Embodied / robotics | real-world rollout | world models (TD-MPC2, DreamerV3, World-Action Models) |
| Earth / geo | sensor reality | weather FMs (Aurora), time-series FMs (Chronos-2) |

The catch — and my way in: **a surrogate is fast but goes out-of-distribution and is then confidently wrong.** So the field's real bottleneck isn't a bigger generator, it's a *trust layer* — uncertainty quantification, OOD detection, calibration, active learning. That's the verification-first thesis above, and it's domain-agnostic.

### The transferable techniques (what's worth getting fluent in)
- **Foundation-model pretraining** — self-supervised recipes like denoising/diffusion (Orb's atom recipe; same idea as generative models).
- **Fine-tuning / transfer** — LoRA, multihead replay; "initialisation/hparams > method" ([2606.12704](https://hf.co/papers/2606.12704)). LoRA on Nemotron/Laguna/Chronos is directly portable.
- **Uncertainty & OOD** — deep ensembles, Bayesian-by-disagreement ([2510.03046](https://hf.co/papers/2510.03046)), energy-based OOD ([2010.03759](https://hf.co/papers/2010.03759)), conformal calibration (used in the city twin). Caveat: naïve UQ ≠ reliable OOD ([2012.05329](https://hf.co/papers/2012.05329)).
- **Active learning / autoresearch** — spend expensive ground truth only where the surrogate is uncertain. This *is* sample-efficient autoresearch (cf. my `autoresearch.py`).
- **RL with verifiable rewards** — RLVR/GSPO; the reward *is* the verifier (my Nemotron/Laguna work).

### Domain vocab I'm still building (gaps to close)
- The actual physics: DFT, exchange-correlation functionals, potential-energy surfaces, **conservative vs non-conservative forces** and why energy conservation matters for MD stability.
- **Equivariant architectures** (MACE, e3nn, the equivariance/conservatism/sparsity trade-off) — Orb's bet that you can lean away from hard equivariance.
- Hands-on protein design tooling (RFdiffusionAA, ProteinMPNN, co-folding) and metal coordination chemistry.
- Benchmarks as ground for claims: **Matbench Discovery** (crystal stability), and the benchmark-vs-experiment gap ([UniFFBench, 2508.05762](https://hf.co/papers/2508.05762)).

### Reading list (grounded June 2026)
- **Orb** [2410.22570](https://arxiv.org/abs/2410.22570) · **Orb-v3** [2504.06231](https://arxiv.org/abs/2504.06231) — the materials FM I'm centring on.
- **When to Trust Imagination** [2605.06222](https://hf.co/papers/2605.06222) — the verifier thesis, cleanest single instance.
- **World Model for Robot Learning: a survey** [2605.00080](https://hf.co/papers/2605.00080) — the embodied-substrate map.
- **Towards Agentic Intelligence for Materials Science** [2602.00169](https://hf.co/papers/2602.00169) — autoresearch/agent framing.

> Working principle for everything in here: *establish the verifier before trusting the generator.* Same discipline as a baseline before an ML experiment — know what "right" means before you optimise toward it.

---

Grounded against research current as of **June 2026**.
