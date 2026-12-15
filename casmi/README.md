# casmi

Molecule identification from LC-MS/MS for the
[CASMI 2026 Kaggle competition](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra):
up to 25 ranked SMILES per test molecule, scored by MRR@25 on the InChIKey connectivity block.
It is a code competition — a notebook, internet off — so every model and database is attached as a
Kaggle dataset.

**Best: 0.531** (2026-12-14: ozertuu's public "Neural Rank-1 Swap on" notebook run byte for byte as our private
kernel [`casmi-fork531`](notebooks/fork531), submission 59808513). It is the V66AG stack below plus jnliang's e160
six-model isomer fusion (ICEBERG, GLACIER, V10, V9, CrossPhys, V11), an AN2 rank-2 analog insert on the top half of
eligible molecules, a weak-group snapshot rollback and a c2a neural rank-1 swap. It reproduces the source's 0.531;
+0.011 over 0.520 clears G1 and is just inside the ±0.016 between submissions (PROMOTE). One gate check, inherited
from the 0.520 gate for a stage this notebook does not have, was dropped after the run failed on it; that is declared
in the [notebook README](notebooks/fork531/README.md#gate).

**Our own lever, the AN2 share:** widening the analog insert to all eligible molecules
([`fork531-an2full`](notebooks/fork531_an2full), submission 59808517) scored **0.528**, −0.003 against a base that
reproduces exactly, so it is a real loss and DISCARDED. The other direction, a quarter of eligible molecules
([`fork531-an2q`](notebooks/fork531_an2q), submission 59827749), scored **0.531**, a tie (DISCARDED; fork531 is
simpler), and the widening on cosmorin's public 0.532 notebook ([`fork532-an2full`](notebooks/fork532_an2full),
submission 59827900) scored **0.528**, −0.004 against cosmorin's verified 0.532 (DISCARDED). The share curve is
0.25 → 0.531, 0.5 → 0.531, 1.0 → 0.528: widening is closed and narrowing is flat. No further runs are planned; the only
known +0.001 is the plain 0.532 notebook, which is not a medal and carries the most compliance risk under the host's
training-code rule. The SOTA delta of 2026-12-13 is in
[`reports/2026-12-13-casmi-sota-delta.md`](reports/2026-12-13-casmi-sota-delta.md): no public notebook has a verified
score above 0.532, and a medal needs 0.533 or more. 47 submissions scored.

Before it, **0.517** (2026-12-04: josepedrosolano's public V66AG notebook run as our private kernel
[`casmi-fork517`](notebooks/fork517), submission 59302014). The notebook is unchanged. Its private analog-code dataset
is replaced by ozertuu's public CC0 copy, a metadata change made after kernel version 1 failed without it. V66AG is
the 0.509 stack below plus three additions:

- ishankarnick's parent-spectrum evidence (public 0.512);
- an analog channel, which edits the structures of each spectrum's modified-cosine train neighbours by one or two
  biotransformation steps and ranks the results with a LightGBM ranker;
- a bonus for virtual-tier candidates that the analog channel also proposes.

It reproduces the source's 0.517. Its +0.008 over 0.509 is about one molecule: it clears G1 but sits inside the ±0.016
between submissions (PROMOTE). Its gate was revised after the run, because three of its checks named log lines V66AG
never prints. That revision is declared in the [notebook README](notebooks/fork517/README.md#gate-revised-after-the-run).

**Since then (2026-12-06):** kozykappa's public 0.520 notebook, run unchanged as [`casmi-fork520`](notebooks/fork520),
scored **0.520** (submission 59417679). It is fork517 plus a formula-consensus overlay and an ICE/GL tail; +0.003 is
under one molecule and below G1, so it is KEEP and the best stays 0.517. The [analog reach probe](notebooks/probe_analog)
replaced every list with the analog channel's own top-25 candidates (290 of 400 molecules, a dummy elsewhere) and
scored **0.103** (submission 59422009): far above the pre-registered 0.02 go line, so the channel alone finds molecules.
Whether it finds ones fork517 misses is not measured; the next step is the pre-registered insertion test (its top 3 at
ranks 2, 4 and 6 on fork517). 43 submissions scored.

**Final picks** (two, by 2026-12-14 23:59 UTC = 15 Dec 10:59 AEDT): pick A is fork531 v1 (0.531, submission 59808513),
unless an in-flight run beats it. Pick B is fork509 v1 (0.509, submission 58915817). Pick B carries no analog rankers,
whose training code is unpublished. The host now requires the original training code for every asset a solution uses
(topic 762314, 2026-12-07), and every public stack, fork509 included, has gaps there, so no pick is clean; fork509 has
the fewest. Both still need ticking on Kaggle's Submissions page; the CLI cannot select them.

Before it, **0.509** (2026-11-26: goodpjw2008's public 0.509 notebook run as our private kernel
[`casmi-fork509`](notebooks/fork509), unchanged except for a smoke commit run). It is the 0.492 pipeline below plus
seven upstream layers:

- taeyangg4's GNPS external library, fragment rescorer on ranks 3–25 and P5 tail;
- an adduct-pattern prior (APRIOR) and leader checks (UNIQ 1.1), both goodpjw2008's;
- the fragment rescorer re-run after P5, omerfarukmerey's;
- a natural-product classifier prior (NPX), kozykappa's;
- E180X 1.1, which sends structures found only in the synthetic `enveda-180` library to the end of each list;
- ishankarnick's 47.7M virtual natural-product tier.

It reproduces the source's 0.509. Its +0.017 over 0.492 clears gate G1 and is just outside the ±0.016 between
submissions (PROMOTE). That gain is the sum of seven layers, so no one layer's share is measured. Its run gate was
revised after the run, to tolerate one P5-tail assertion that only fails in a smoke commit. That revision is declared
in the [notebook README](notebooks/fork509/README.md#gate-revised-after-the-run).

From 2026-11-26 to 2026-12-04 the picks were fork509 v1 and fork492 v1 (0.492, submission 58506761).

On 2026-11-30 ozertuu's public 0.511 notebook, forked as [`casmi-fork511`](notebooks/fork511), scored **0.511**
(submission 59106726). It is the same stack with the virtual tier limited to one insertion per molecule, a third
rerank scorer, an NPF natural-product family prior and E180X 1.0. Its +0.002 is about one molecule, inside the noise
and below G1, so it is a KEEP.

Before it, **0.492** (2026-11-18: alex chilton's public 0.492 notebook run as our private kernel
[`casmi-fork492`](notebooks/fork492), unchanged except for a smoke commit run). It is the 0.487 pipeline below plus
a test-set molecular-network rerank: test spectra with modified cosine ≥ 0.6 on ≥ 6 matched peaks are linked, and each
list is reordered by z(−log rank) + 0.35 × z(neighbour score). Its +0.005 over 0.487 is about one molecule, inside the
±0.016 between submissions, so it was promoted as the base, not as a measured gain. Until 2026-11-26 the picks were
fork492 v1 and the dedup fork fork479 v1 (0.479, submission 57867559).

Heliosli's public notebook, forked as [`fork495h`](notebooks/fork495h), ran clean but cannot be submitted: Kaggle
refuses code submissions that use non-versioned datasets, and all seven of its own datasets are. Its title's 0.495
is unverified.

Scorer work on top of it is closed for now:
- **Holdout:** a structure-disjoint holdout, rerun on natural products on 2026-11-19, failed its calibration gate
  twice. Longer training and seed blends gain offline but lost on the board.
- **MIST:** `msg_aug` fingerprint cosine on ranks 2–25 ([`fork492m`](notebooks/fork492m)) scored **0.486**
  (2026-11-19, −0.006, discarded), although it moved the true structure up in 228 of 953 holdout lists.
- **DreaMS:** the frozen official embedding model with a molecule tower trained on `train.parquet`, on ranks 2–25
  ([`fork492d`](notebooks/fork492d)), also scored **0.486** (2026-11-19, −0.006, discarded). Offline it had added
  +0.019. That is three neural scorers on ranks 2–25 that gained offline and lost on the board, so that line is
  closed.

Before it, **0.487** (2026-11-12: Hongbin Gu's public 0.487 notebook *casmi26-v589-alex0484-extlib* run as our private
kernel [`casmi-fork487`](notebooks/fork487), unchanged except for a smoke commit run). It is popwenman's Gold Apex V22
with an 80-epoch retrained spectrum model ensembled with the public one, the timsTOF mass prior, a documentation prior
and 324,884 external library spectra for rank-1 promotion. Its +0.008 over 0.479 is one to two molecules, inside the
±0.016 between submissions, so it is the new base (PROMOTE), not a measured gain. Its kernel version 2, the learned
isomer reranker at weight 0.20, also scored 0.487 (no change, discarded), and version 3 at weight 0.15 scored 0.487 too: the reranker's weight is
not a lever at public-split resolution, so that line is closed.

Before it, **0.479** (2026-11-01: alex chilton's public 0.479 notebook run unchanged as our private kernel
[`casmi-fork479`](notebooks/fork479)). It is the 0.477 pipeline plus a documentation prior on ranks 2–25 (PubChem
popularity, spectral-library and natural-product bonuses), the old leader pinned at rank 2 and InChIKey14
deduplication. Its +0.002 over 0.477 is inside run-to-run noise, so it is kept as the base (KEEP), not counted as a
measured gain. A blend of the public neural scorer with three seed retrains of it scored 0.463 (2026-11-06,
discarded), and the public Gold Apex V22 timsTOF mass prior added alone scored 0.479 (2026-11-07, no change). The 0.477 pipeline ([`fork477`](notebooks/fork477), Busya PRIME's public notebook) runs the 0.465
pipeline below, then a leader-safe neural re-rank (spectrum model at weight 0.25 for rank 1 and 0.75 for ranks 2–25)
and a fragment check that may replace rank 1.
The 0.465 pipeline is dmitriigluzdov's public notebook, version 26 ([`fork464`](notebooks/fork464)). It builds on the 0.456 PubChemLite notebook ([`fork456`](notebooks/fork456)):
GLACIER proxies kept where ICEBERG scores exist, joint ICEBERG+GLACIER re-ordering, fold-safe FPNets in the PubChem
channel and a candidate-aware rank-1 PubChem promotion. The E006 lineage before it is
[`fork446`](notebooks/fork446) (0.446). Our own pipeline's best is
0.356 (v19, 2026-10-12). The top of the leaderboard is 0.562 (2026-11-25). The first submission scored 0.115 against a local estimate of 0.664; that estimate was
retracted, and since then only the leaderboard is trusted. The full history, one change per
submission, is in [PR #80](https://github.com/charleneleong-ai/ai4science/pull/80) and the
[spike writeup](docs/2026-10-07-casmi-spike.md).

## Pipeline

```mermaid
flowchart TD
    T["test.parquet<br/>400 molecules, 1213 spectra"] --> W["5 ppm neutral-mass window"]
    W --> P["PubChem tier, 106M structures<br/>top 1000 connectivities by popularity"]
    W --> TR["train structures in the window"]
    TR -->|"minus 1 copied structure per molecule"| C
    P --> C["candidates: median 1038 per molecule"]
    W --> S["second pass: ECFP4-block f·z over the whole window, top 5000"]
    S -->|"894 dropped: Tanimoto ≥ 0.5 to the copied structure"| S2["100 best new connectivities, 396 / 400 molecules"]
    S2 --> C2["candidates: median 1138 per molecule"]
    C --> C2
    C2 --> F["FPNet ensemble f·z + 0.25 × popularity"]
    F --> K["top 60 per molecule"]
    K -->|"371 / 400 molecules with [M+H]+ / [M+Na]+ spectra"| FM["ICEBERG + GLACIER predict spectra"]
    K -->|"29 molecules not covered"| OUT
    FM -->|"z(score) + λ z(ICE) + λ z(GL) per same-formula group"| OUT["submission: 400 × 25"]
```

Everything runs in one self-contained notebook, [`notebooks/kaggle_submission.py`](notebooks/kaggle_submission.py):
[`PubChemTier`](notebooks/kaggle_submission.py#L292-L349) and [`candidates_for`](notebooks/kaggle_submission.py#L485-L501) build the
candidates, [`FPNetScorer`](notebooks/kaggle_submission.py#L380-L439) ranks them, and
[`ForwardRescorer`](notebooks/kaggle_submission.py#L537-L623) re-orders same-formula groups with the forward models. Its
module docstring keeps the score of every version. The attached datasets, image pin and T4 are in
[`notebooks/kernel-metadata.json`](notebooks/kernel-metadata.json).

[`src/casmi`](src/casmi) is the local package the notebook started from: a molecule-disjoint
[`split-eval`](src/casmi/cli.py) harness and the fragment-explainability ranker. Its numbers describe
train's own chemical space and do not transfer to the test set — see the
[harness docstring](src/casmi/harness.py). It also holds the LightGBM ranker study
([`ranker.py`](src/casmi/ranker.py), training set from the
[`ranker_trainset.py`](notebooks/ranker/ranker_trainset.py) kernel): on 1,881 held-out train molecules it
ties the hand-set score (MRR@25 0.296 vs 0.296), so it was not submitted — see the
[design and result](docs/specs/2026-10-11-casmi-ranker-design.md).
The [`recall_probe.py`](notebooks/recall/recall_probe.py) kernel and [`recall.py`](src/casmi/recall.py)
measure what a spectrum-driven second PubChem pass (as in the 0.421 notebook) adds to the popularity
shortlist on held-out train molecules. Scanning the whole window on the ECFP4 block and adding the 100
best of its top 5000 lifts recall from 126 to 236 / 280 and MRR@25 from 0.241 to 0.405 (+0.164, 95% CI
+0.124 to +0.209). Re-scoring the top 10,000 instead (probe v3, whole window kept) reaches 255 / 280, MRR@25
+0.020 over 5000 (95% CI +0.005 to +0.038); the whole window adds 3 more answers and no MRR. On the leaderboard the same pass (v18) scored 0.353, and with candidates similar to the copied
structure skipped ([`SecondPass.too_similar`](notebooks/kaggle_submission.py)) 0.356 (v19, the
pipeline now; its re-run 0.353). The copies exist only in the visible test, which is train examples;
the leaderboard scores a hidden test, so copy-targeted changes cannot move it. For 265 held-out
natural products (probe v4) the popularity shortlist already holds 215 / 247 answers, and the
second pass and COCONUT add at most one.

## Running

```bash
uv run --extra dev --extra ranker pytest -q                   # from casmi/
uv run --extra ranker casmi train-ranker                       # ranker CV on the kept training set
uv run casmi recall-probe                                      # second-pass recall / MRR@25 table
kaggle kernels push -p casmi/notebooks                        # from the repo root; runs on Kaggle
kaggle kernels output charyeezy/casmi-fragments-v1-nolookup -p <dir>
kaggle competitions submit enveda-CASMI26-molecule-id-mass-spectra -f submission.csv \
  -k charyeezy/casmi-fragments-v1-nolookup -v <version> -m "<one change>"
```

The notebook also runs locally against `train.parquet` and `test.parquet` in the working directory;
without the Kaggle datasets it falls back to fragment ranking over train, which reproduces the 0.115
submission byte for byte. [`tests/test_notebook_parity.py`](tests/test_notebook_parity.py) pins the
notebook's vendored logic against the package.

## Artefacts

| artefact | status |
|---|---|
| mermaid pipeline diagram | above, and in [PR #80](https://github.com/charleneleong-ai/ai4science/pull/80) |
| experiment card | [`docs/experiment-card.md`](docs/experiment-card.md) |
| LaTeX report | [`docs/report.pdf`](docs/report.pdf) ([source](docs/report.tex)) |
| W&B project, one run per submission | [report](https://wandb.ai/chaleong/casmi26/reports/CASMI-2026-—-molecule-identification-from-tandem-mass-spectra--VmlldzoxODA5MTIwOQ==) · [`casmi26` runs](https://wandb.ai/chaleong/casmi26) · rebuilt by `uv run --extra tracking casmi wandb-sync` from [`verdicts.yaml`](docs/experiments/casmi/verdicts.yaml) |
| published Claude Artifact | [CASMI 2026 Run Log](https://claude.ai/artifact/EYZSV6V6P6eHRp87TgSuJ9) (private; source [`docs/progress.html`](docs/progress.html)) |

## What is not established

- **No local estimate of the competition score exists.** Train-derived labels were wrong, and
  public notebooks cannot supply labels: their downloadable outputs score only ~12 smoke-test
  molecules and fill the rest with a placeholder (`CCO` / `CN`), because full predictions run only
  inside Kaggle's scoring rerun (`IS_RERUN` in the 0.421 notebook). The earlier "three lineages
  agreeing on 12 / 400" reading was those placeholders. Train cannot supply a test-like held-out set: 41 isomer pairs in 2.54M rows share a
  spectrum, 7 of them split across the fold-safe FPNet's training as the test's pairs are. Each submission is the only measurement, at about five a day.
- **Identical runs differ by about ±0.005**, so smaller differences between versions are noise.
- **1189 / 1213 test spectra are bit-identical to a train row**, covering every molecule, yet the
  train structure attached is almost never the answer. Why the data looks like this is unexplained.
