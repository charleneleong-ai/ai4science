# quantum-compilation

Verifier-in-the-loop circuit compression for the [Google Quantum AI — Verifiable Quantum
Circuit Compilation](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation)
Kaggle competition ($150k, closes 2027-01-20).

Compress three fault-tolerant quantum subroutines — a 1/√x phasing circuit for fusion
plasma models, a Reed–Solomon syndrome decoder for Decoded Quantum Interferometry, and a
FeMoCo Hamiltonian block encoding. No quantum hardware, no training data, no GPU: every
candidate is checked exactly by [kickmix](https://github.com/quantumlib/Qualtran/tree/main/kickmix),
which simulates reversible-classical + diagonal-phase circuits of tens of millions of gates
in seconds. Paper: [arXiv:2610.23832](https://arxiv.org/abs/2610.23832).

This is the `ai4science` thesis with the two halves handed over pre-separated — an exact
verifier that cannot be gamed, and an unbounded generator space. The only question is how
well the search loop around it is built.

## Status — 2026-12-06

**We are at the public frontier, by assembly rather than by compression.** Our own compression
attempt, an invsqrt lookup redesign, is closed (verdict `r7`,
[`docs/invsqrt-diagnosis.md`](docs/invsqrt-diagnosis.md)). The measurement loop is validated twice over — all three official
verifiers run locally, every cost function here reproduces the verifier's own score to 1e-12
from the fields it reports, and the local blend has now predicted the leaderboard on both a
known input (the reference, 1.00000 → 1.00000) and an unseen one (23.1811976 → **23.18119**,
agreeing to every digit either is reported to). The local dev set can therefore be trusted to
rank candidates without spending submissions.

| | |
| --- | --- |
| Best submitted score | **33.63175** — an assembly of public Apache-2.0 parts, not our own circuits (v8, submission `59919617`, local verifier 33.63161) |
| Our rank | **about 1,235–1,237 of 4,900** ([`leaderboard-2026-12-15.json`](docs/experiments/leaderboard-2026-12-15.json), 13:31 UTC) |
| Leader | **36.401** — ×1.082 on score |
| Gold line (rank 16) / rank 100 | **34.506** (×1.026 away) / **33.730** |

**2026-12-15 — submitted v8: leaderboard 33.63175 (+0.00864 over v7b), and lost rank anyway.** v8 is
v7b with maoxin123's 3,220-CCX chemistry part `b324f7ea` (244,114,636, −0.077%); its bundled dqi
part matched ours within 0.001% on matched seeds, so ours stayed (verdicts `p8`, `v8`; provenance in
[`59919617-parts.yaml`](docs/experiments/59919617-parts.yaml)). The board moved further: gold went
from 33.842 to 34.506 in nine days and rank 800 now sits at 33.635, so our rank fell from 806 to
about 1,236. The GF(2¹²) multiply search for `dqi`
([`gf2n_arithmetic.md`](research_notes/2026-12-06-dqi-construction-survey/gf2n_arithmetic.md))
would be worth +0.24 at 39 Toffolis, no longer enough for gold on its own.

**2026-12-06 — submitted v7b: leaderboard 33.62311 (×1.012 over v6, ×1.193 over v4).** The public
parts market moved +19% in two weeks and is now flat: the cheapest Apache-2.0 part per task blends to
33.62318 ([`scripts/parts_frontier.py`](scripts/parts_frontier.py)), and the board's ranks 200–800 sit
within 0.0003 of it. v7b: invsqrt `19ac00a3612d` (Q 36, ratio 34.54), dqi `3bfc0146d522` (80.12),
chemistry `7961b0d6d9ae` (HW-32, 13.74); provenance in
[`59416167-parts.yaml`](docs/experiments/59416167-parts.yaml). On the way, v5 scored 28.23775
(clean dqi draw, submitted 11 days late) and v6 33.22026: its dqi file `dbb2ada3a4da` loses two
shots on the board's draw, matching the two-shot draw in a 24-draw probe (0 / 1 / 2 failures in
14 / 9 / 1 draws), so v7b swapped it. Ranks above about 800 now need circuits nobody has published.

**2026-12-06 — rewrite search (RL / MCTS over local moves) on dqi is closed before it was built**
(verdict `r8-dqi-rewrite-reach`). One streamed pass over v7b's dqi part
([`scripts/dqi_rewrite_reach.py`](scripts/dqi_rewrite_reach.py),
[`rewrite_reach.py`](src/quantum_compilation/rewrite_reach.py), ~40 s) finds 0 cancelling CCX or
CCZ pairs, 0 discarded targets and at most 94 recomputations among 318,962 Toffolis, and all 900
wires dirty at once: a best case of +0.0033 on the blend against the 0.051 one lost board shot
costs ([`3bfc0146d522-reach.json`](docs/experiments/3bfc0146d522-reach.json)). The public part is
locally clean, so the gap to the leader is a different construction, not missed peepholes.

**2026-12-06 — the one new dqi construction worth pricing, ACC1, does not pay on our decoder**
(verdict `r9-dqi-stage-split`; survey [`2026-12-06-dqi-construction-survey.md`](reports/2026-12-06-dqi-construction-survey.md)).
No published decoder beats the public 900-qubit line. A stage split of our part
([`scripts/dqi_stage_split.py`](scripts/dqi_stage_split.py),
[`dqi_stages.py`](src/quantum_compilation/dqi_stages.py)) puts 126,866 Toffolis in the forward
pass, 44,286 in the position scan (4,026 steps of 11) and 147,810 in the reverse pass. The
reverse pass's 20,944 extra Toffolis are all a shared-denominator rewrite could remove; at its
+24 qubits that is +0.17 on the blend at best, below the 0.22 to the gold line
([`3bfc0146d522-split.json`](docs/experiments/3bfc0146d522-split.json)). DQI stays last.

**2026-11-19 — submitted v4: leaderboard 28.18862 (×1.111 over v3).** The public frontier moved
+11% in a week. Cheapest Apache-2.0 file per task from the parts dataset (v136): invsqrt `d0227f3c`
(Q 44, ratio 27.91), dqi `e208d350` (Q 890, 70.79), chemistry `6a094aa9` (11.39). Provenance in
[`58528892-parts.yaml`](docs/experiments/58528892-parts.yaml), verdict `v4-apache-parts-frontier`.
This week's sweep: [`reports/2026-11-19-vqcc-frontier-delta.md`](reports/2026-11-19-vqcc-frontier-delta.md).
The dated paragraphs below are the earlier history.

**2026-11-07 — the newest public notebook already scores 24.94165 here.** Heliosli's
`the-dataset-is-public-now-enjoy` (v20) output re-verifies locally at 24.94165, all three PASS, and beats
our parts on every task: dfthcsos (8, 143, 44) at lambda_eff 46.893, T 14,966, Q 427 (−11.3% cost,
ratio 11.198 vs 9.934); dqi −6.8%; invsqrt −2.9%. The rumoured (9, 143, 40) shape is a raw
intermediate, not a submission. Its chemistry weights descend from a dataset licensed "other", so
reuse is unresolved — see `r5` in [`verdicts.yaml`](docs/experiments/verdicts.yaml).
The same portfolio on an all-Apache-2.0 path, maoxin123's notebook output, is assembled as candidate
v2 at **24.94110** locally (×1.0759 over our 23.18119); superseded before submitting by v3, below — provenance in
[`v2-candidate-parts.yaml`](docs/experiments/v2-candidate-parts.yaml), verdict `r6`.

**2026-11-12 — submitted v3: leaderboard 25.36626, matching the local verifier exactly.** The cheapest Apache-2.0 file per task from the parts dataset: invsqrt `6c6a734d`, dqi `bb4287e7`, chemistry `e0a80288`. Provenance in [`58252192-parts.yaml`](docs/experiments/58252192-parts.yaml), verdict `v3-apache-parts-frontier`.

Read off the competition's own public leaderboard, snapshotted at
[`docs/experiments/leaderboard-2026-10-31.json`](docs/experiments/leaderboard-2026-10-31.json)
(scores only; team names omitted). **The field is bimodal**: half of it is packed into a
0.6-wide band around 22.9, then it falls off a cliff (75th percentile 7.93, 90th 1.06), and
only 9 teams have escaped past 25. The widely-quoted 23.14 "public frontier" is **rank ~374**,
the top edge of the plateau rather than the frontier; the real question is what the 9 teams
above it found.

That score is an assembly of public Apache-2.0 parts, not our own circuits: the parts market
([`manwithacat/vqcc-apache-public-circuits`](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits),
142 circuits, each carrying its author's own verifier report) has a better circuit than the
reference for all three tasks. We fetched the best per-task pick, identified each by hashing
the file we submitted, and scored the assembly locally before spending a submission. Nine
authors are credited per part, with the lineage behind each one, in
[`docs/experiments/57834335-parts.yaml`](docs/experiments/57834335-parts.yaml) — generated by
[`scripts/build_parts_record.py`](scripts/build_parts_record.py).

**The finding that matters more than the score is that the chemistry part has almost no
headroom left.** The accuracy term sits at 99.999084% of the 20 mHa cap and `E_gap` clears its
strict floor by 1.03 × 10⁻⁶ Ha — two of the four rejecting constraints spent to within 0.1% of
their limit — while the widest ANGLE circuit is 126 of 128 qubits (98.4%). The one-norm `Λ`
looked like the exception at 6.1× its floor, but that floor was the `MIN_LAMBDA = 49.0`
rejection rule, which never binds: against the floor the algebra below establishes
([`min_lcu_lambda`](src/quantum_compilation/cost.py) = 281.52) `Λ` sits at **1.065×**, so it has
the *least* room of the four, not the most. So the 0.6-wide band half the field sits in is a
constraint, not a fashion — and tuning this shape is finished.

**What the plateau did, in the shape's own terms.** The part is **R=8, B=143, C=60** — its
author's manifest figure, and the shape of the arrays in the `submission.npz` we submitted —
against the baseline's **R=65, B=60, C=60**, which the shipped verifier declares as
`BASELINE_SHAPE` in `scoreinfra/reference.py`. So the plateau **cut the rank from 65 to 8 and
widened the basis from 60 to 143**: 3,976 → 1,220 LCU vectors for the ANGLE circuits to carry
(the verifier builds [`N + R·B`](src/quantum_compilation/cost.py) of them, which is each npz's
`angle_words` row count), Toffolis 93,237 → 16,266, width 730 → 430. What it spent is ensemble
capacity R·C, down 8.1× from 3,900 to 480 — and that shows as accuracy: the 20 mHa cap the
reference clears at 93.2% is the one this part sits on, at 99.999%. Low rank is what the
plateau found; the accuracy cap is what stops it going lower.

**Refitting the factorization is closed — it cannot pay.** `lambda_eff` is **93.86% a fixed
constant of the reference Hamiltonian**: writing `D = 2Λ − E_gap` out in full cancels the
negative eigenvalue mass and leaves `D = 2P + 2(λ_h2 − ¼ΣW²) − c0` with both leading terms
provably non-negative, so `D ≥ −c0 = 559.132473` of our 595.73. That puts
[`lambda_eff_floor`](src/quantum_compilation/cost.py#L273) at 46.786 against our 48.293 — the
whole factorization search is worth **3.12%**, or **+0.243 blend** against the **+1.82** that
25.0 needs, and the floor is unreachable at that. **DISCARDed before any compute was spent.**
[`vqcc chem`](src/quantum_compilation/cli.py#L462) prints the headroom on every run; the
derivation, its numerical verification and the literature sweep behind it are in
[`reports/2026-11-02-thc-factorization-sota.md`](reports/2026-11-02-thc-factorization-sota.md).

So the chemistry cost is **`T · Q` and essentially nothing else** — the ANGLE loaders' Toffoli
count and the 430-qubit footprint, not the fit.

**Half of `T` costs no accuracy, and the other half cannot be bought.** Driving the verifier's
own `SpinFreeData_V1` at our shape reproduces both recorded totals exactly:

| | Toffolis | share of `T` | bought with |
|---|---|---|---|
| ANGLE circuits | 8,336 | **51.25%** | **nothing — circuits a submission writes** |
| inner state prep | 5,311 | 32.65% | the shape `(R, B, C)` |
| Givens rotations | 2,250 | 13.83% | `brot` |
| outer state prep | 369 | 2.27% | the shape `(R, B, C)` |

and `Q = 430` as 304 shared workspace + 86 persistent state-prep qubits + 40 angle-word
registers (`J = 5` × `brot = 8`). Everything but the ANGLE row is closed-form in the shape and
`brot`, so it is paid for in error budget — and the error budget is spent, both residuals at
99.999% of the 20 mHa cap. The ANGLE Toffolis are the simulated mean of circuits the submitter
writes, so cheaper loaders for the *same* words score better at *identical* accuracy.

[`vqcc shape`](src/quantum_compilation/cli.py#L493) prices it: one Toffoli is **+0.000475
blend**, one qubit **+0.017998** (38× a Toffoli, `Q` being 38× smaller). Reaching 25.0 needs
**20.28% off the chemistry cost** — 3,298 Toffolis, 87 qubits, or any mix. From the free share
alone that is a **39.6% cheaper ANGLE family**.

Every way of buying the *bought* part is closed, all three measured rather than argued.
**`brot` cannot go down**: re-rounding the submitted angles onto the `brot = 7` grid breaches
the cap by **118×** on `error_1`, and since the angles already sit on the cap at `brot = 8`, no
fresh fit at half the grid spacing closes two orders of magnitude. **`brot` cannot go up**: at
`brot = 9` the inner preparation's QROAM jumps to a branch taking the workspace from 304 to 607
qubits, costing **−3.27 blend** despite 1,316 fewer Toffolis. **The shape cannot be re-split**:
at constant `R·B = 1,144` the submitted `(8, 143)` is the best of all 16 integer factor pairs.
So the ANGLE loaders are the only direction left that costs no accuracy — and reading them
closes that one too.

### The loaders are AND/XOR circuits, and the floor leaves room

They are not lookup tables. Each `ANGLE_k` is a GF(2) circuit: a ladder of AND-ancillas,
~33,500 CNOTs fanning their products into the word bits, then `HMR` plus conditioned `CZ`
uncomputing every ancilla. Of circuit 13's 33,540 CNOTs, **27,444 target the selection register
itself**, used in place as a linear scratchpad and restored by the end. Because the verifier's
own `recover_words_from_circuits` charges Toffoli-like gates only, and a conditioned gate only
on the shots whose bit is set, **XOR costs nothing and the AND gates are the whole bill**: a
loader's price is the multiplicative complexity of its word table, not its address count.

Rebuilding the same `angle_words` three ways sizes the construction:

| construction | Toffolis per pass | qubits |
| --- | --- | --- |
| kickmix's own `init_lookup` | 30,690 | 62 |
| starter-kit segment-tree QROM | 18,270 | 61 |
| **the plateau submission** | **4,168** | 126 |

7.4× cheaper than the library primitive and 4.4× cheaper than the starter kit, bought with 65
extra workspace qubits. How much is left is a counting question: a straight-line GF(2) circuit
with `n` inputs, `A` ANDs and `b` outputs realises at most `2**(2An + A² + A + b(n+A+1))` maps
and must hit a specific `b`-bit word on each of 1,220 addresses, so all but a vanishing fraction
of tables need [`A² + A(2n+1+b) + b(n+1) ≥ 1220b`](src/quantum_compilation/cost.py#L533).

**`n` is 51, not 11.** Each circuit runs with its word registers already holding the previous
batch — itself a function of the address — so a floor must grant them as 40 nonlinear inputs.
That puts it at **A ≥ 157** at `b = 40`, against **191 for the address bits alone**. The
submitted circuits never use them: simulated gate by gate from a zeroed register, every one
still adds exactly the right delta, so their 277.9 mean is 1.45× the address-only bound (1.770×
the granted one). Using them is harder than it looks — the reverse pass runs the same circuit
from this batch back to the previous one, so a delta read off the registers must agree from
both.

[`vqcc angle-floor`](src/quantum_compilation/cli.py#L544) sweeps the batch size `J`:

| | J=5 (submitted) | J=11 | J=13 | J=14 | J=15 |
| --- | --- | --- | --- | --- | --- |
| circuits | 15 | 7 | 6 | 6 | — |
| free workspace | 77 | 29 | 13 | 5 | over the 128-qubit cap |
| AND floor / circuit | 157 | 202 | 211 | 215 | — |
| blend at the floor | 25.214 | **25.684** | 25.641 | 25.465 | — |
| **by the calibrated pool model** | 23.181 | 19.942 | 17.496 | 15.331 | — |
| ANDs needed for 25.0 | 168 | 267 | 280 | 265 | — |

The floor rises with `J`; **the construction falls.** Every loader keeps a pool of address
functions in its workspace — the selection bits plus an AND ladder — and writes each output bit
as a sum of products of two pool combinations, about `1220 / (2 × pool)` of them per bit.
[`AngleFamily.pool_model_ands`](src/quantum_compilation/cost.py#L644) prices that, calibrated
once (0.784×) to the measured family. The word registers eat the pool, leaving 13 workspace
qubits at J=13, so **re-batching is no lever**: the best batching is J=4 at +0.024, inside the
model's error, and J=13 is −5.69. An earlier revision of this section held the 1.770× rate
fixed across `J` and read **+1.041 at J=13** off it; the floor ignores width, and that rate is
unreachable once the pool is gone.

So the floor's "25.0 at every J ≥ 5" is a statement about word-reading constructions only.
At J=5, 25.0 needs **168 ANDs per circuit, below the address-only bound of 191** — no
construction of the kind anyone has submitted reaches the band through the loaders. Each 20
ANDs per circuit saved at J=5 is worth about +0.3.

**Progress artifact:** <https://claude.ai/artifact/EzjSoAxvhTvi9pWgdJDEDq> (private; rebuilt by
[`scripts/build_artifact.py`](scripts/build_artifact.py) into
[`docs/artifact/index.html`](docs/artifact/index.html) and republished at each result update).

**W&B report:** [VQCC experiment log](https://forge.coreweave.com/chaleong/vqcc/reports/VQCC-experiment-log--VmlldzoxODMzMjE1Mg==)
(project `chaleong/vqcc`). One run per row of
[`verdicts.yaml`](docs/experiments/verdicts.yaml), with per-task costs and ratios for each
submission, plus a `ledger` run holding the verdict table and progress chart. Re-sync after a
verdict lands with `uv run --extra tracking python scripts/sync_wandb.py`
([`scripts/sync_wandb.py`](scripts/sync_wandb.py)): it updates the runs in place and regenerates
only the report's Results and Full run log sections.

The grounded entry sweep is [`reports/2026-10-31-vqcc-landscape.md`](reports/2026-10-31-vqcc-landscape.md), and
[`reports/2026-11-02-thc-factorization-sota.md`](reports/2026-11-02-thc-factorization-sota.md)
is the chemistry delta sweep — it finds that the symmetry-shift lever the recent
literature leans on hardest is frozen by the verifier, and that the refit it does leave open is
bounded at +0.243 blend, as above;
the plan and the one open decision are in
[`docs/specs/2026-10-31-quantum-compilation-design.md`](docs/specs/2026-10-31-quantum-compilation-design.md);
verdicts are in [`docs/experiments/verdicts.yaml`](docs/experiments/verdicts.yaml).

## The metric

Score is the geometric mean of three cost ratios against a reference submission that scores
exactly 1.0. The reference costs below are **measured**, by running the shipped verifiers
over `sample_submission/` at the default salt:

| Task | Cost | Reference cost | Reference shape |
| --- | --- | --- | --- |
| `invsqrt` | `Q × C`, with `C = Toffolis + T/4` | 2,076,774.23 | Q=260, C=7,987.59 |
| `dqi` | `R(ε₊) × Q² × T`, with `R(ε) = ln2 / −ln(½ + 2√ε)` | 2.4439463583673 × 10¹³ | Q=1,893, T=5,725,108.4, R=1.1913 |
| `dfthcsos` | `λ_eff × T × Q`, with `λ_eff = √(E_gap(2Λ − E_gap))` | 3,355,599,588.32 | Q=730, T=93,237, λ_eff=49.3014 |

[`cost.py`](src/quantum_compilation/cost.py) is transcribed from the **shipped verifiers**,
not the [Evaluation page](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview/evaluation),
which states the formulas but not the constants. Three things it omits, each of which
changes the number:

1. **A rotation costs `0.56·log₂(1/ε) + 5.3` T gates** ([mixed fallback synthesis](https://arxiv.org/abs/2203.10064)),
   where `ε` is a *single circuit-wide* synthesis error — the largest that still fits the
   accuracy budget the simulated error leaves over — not a per-Clifford-level constant. The
   reference's 37 rotations land at `ε = 1.53 × 10⁻¹²`, so they cost 27.3 T each.
2. **`T` is the simulated mean per shot, not the static gate count.** Measurement-based
   uncomputation makes it data-dependent; the static count is only an upper bound. The dqi
   reference executes 5,725,108.4 of a possible 5,725,461.
3. **`ε₊` is a one-sided Clopper–Pearson upper bound** at `δ = 2⁻¹²⁸`, not the observed
   failure fraction. A decoder that fails **0 of 102,400** shots is still bounded at
   8.66 × 10⁻⁴ and pays **R = 1.1913** — a 19% floor nobody can optimise away.

Two consequences worth holding onto:

- **Equal weight.** A 1% cost cut in any task buys the same 0.33% of score.
- **`dqi` pays twice for width.** Its `Q²` term makes a qubit saved worth double.

## Run it

```bash
uv sync --extra dev
uv run pytest            # 132 tests
uv run vqcc --help
```

[`mise.toml`](mise.toml) carries every command below as a named task, so `mise tasks` lists
them and `mise run verify path/to/submission --seed 1` is the `uv run vqcc verify` line. It
needs `mise trust` once, derives `VQCC_VERIFIERS` from `VQCC_DATA` (default
`~/quantum-compilation-data`), and `mise run check-all` is the whole gate CI runs — the ruff
complexity check and the test suite.

`verify` is the one that matters — it is the dev set:

```bash
export VQCC_VERIFIERS=path/to/verifiers      # the extracted competition `verifiers/` tree
uv run vqcc verify path/to/submission/ --seed 1   # the real score, free and unlimited
uv run vqcc check path/to/submission/        # layout + the 128-qubit cap, instant
uv run vqcc chem path/to/dfthcsos/submission.npz  # every chemistry constraint but
                                             #   ANGLE_WIDTH, in 0.66 s, no circuits
uv run vqcc shape docs/experiments/57834335-parts.yaml --blend 23.18119 --sweep-brot
                                             # where T and Q go, and what each is worth
uv run vqcc resources path/to/circuits/      # static gate counts — a triage bound
uv run vqcc blend --invsqrt 100941 --dqi 4.0334e11 --dfthcsos 3.3780e8
uv run vqcc calibration                      # the reference costs in force, and their provenance
uv run vqcc diagram circuit.kmb --flame      # kickmix's own SVG flame chart
```

Regenerating the committed artefacts, after a submission and after any result update:

```bash
uv run --extra tracking python scripts/build_parts_record.py \
    <parts-dir> <rows.jsonl> <submission-root> \
    --submission-ref 57834335 --submitted-at 2026-10-31T09:27:57Z
uv run --extra tracking python scripts/build_artifact.py   # page + progress plot
```

That second command writes both [`docs/artifact/index.html`](docs/artifact/index.html) (then
republish it) and
[`experiments/progress/vqcc/progress.png`](experiments/progress/vqcc/progress.png), the PR's
visual aid, rendered by `autoresearch.render` from the same ledger. Record a new leaderboard
score as `score:`/`submission:` on that experiment's entry in
[`verdicts.yaml`](docs/experiments/verdicts.yaml) and both pick it up — it is the only figure
in either that cannot be derived locally.

**There is no train/dev split in this competition**, so the dev set is the *official verifier
run locally*. The leaderboard runs this same code and rations measurements to five a day;
running it locally is free, so every candidate goes through `verify` and only a winner costs
a submission — on the two readings taken so far, with the agreement reported in Status above.

**Pass `--seed` to compare candidates.** Each verifier derives its simulator seed from the
*candidate's own bytes* — `int(circuit_sha256, 16)`, or `sha256(circuit_sha256 + salt)` when
a salt is given — so two different circuits draw two different seeds whatever the salt is
set to, and a re-run of one circuit is bit-identical. Left alone that puts an unmatched draw
inside every comparison. All three verifiers accept `--seed`, which overrides the hash; the
salt only reproduces the published default derivation. Reference run times on 10 CPU cores:
invsqrt 5.7 min (200,540,928 shots), dqi 2.4 min, dfthcsos 1 min.

**How much that draw is worth is measured** — five seeds on one unchanged submission
([`57834335-seeds.yaml`](docs/experiments/57834335-seeds.yaml)), and the tasks split into
two regimes:

| | across 5 seeds | reading |
| --- | --- | --- |
| `dfthcsos` | **0 ppm** | identical every seed — deterministic |
| `invsqrt` | 0.84 ppm | effectively deterministic |
| `dqi` | **4,589 ppm** | one discrete step: 0 or 1 failed shots |
| blend | 1,527 ppm (0.0354) | carried entirely by `dqi` |

The mechanism is a step, not a distribution: four seeds dropped no shots and returned
identical numbers to every digit, while one dropped exactly one shot in 102,400, lifting the
Clopper–Pearson bound from 8.6606e-4 to 9.1042e-4 and the repetition factor from 1.19126 to
1.19673 — a 0.459% cost penalty. **So a chemistry change can be judged on a single seed with
no noise allowance at all, and a `dqi` gain below 0.035 blend points cannot be confirmed by
one submission** (gate G2). Our 23.18119 was a zero-failure draw; the identical file could
legitimately return 23.1458.

`check` is the cheap pre-filter: it audits the layout the Evaluation page specifies —
`invsqrt`, `dqi`, and a `dfthcsos/` folder of `angle_k_0 … angle_k_<n-1>` with no gaps plus
`submission.npz` — from filenames and the npz index alone, so a structurally broken 905 MB
submission is rejected before anything is parsed. It then checks the one rejection knowable
without simulating: the 128-qubit ANGLE cap.

## Three deliberate refusals

Each exists because a plausible default would silently mis-rank every candidate.

**No cost is computed without the verifier — invsqrt included.** The scored Toffoli count is
a simulated mean and the rotation price depends on the accuracy margin the simulation leaves
over, so neither is knowable from a static reading of a circuit. `resources` reports static
counts and calls them a *bound*; [`verify`](src/quantum_compilation/verify.py) produces
costs. An earlier draft priced invsqrt statically and would have ranked candidates on a
number the leaderboard does not use.

**Every formula is checked against the verifier that owns it.**
[`Verification.model_cost`](src/quantum_compilation/verify.py) re-derives each verifier's own score
from the fields that verifier reported, and `vqcc verify` prints the comparison per task —
agreeing, disagreeing and *not evaluated* as three distinct states, so a model that never ran
cannot read as one that agreed. The three real reference outputs are committed as
[test data](tests/data/) so the check is a permanent regression test, not a one-off. It is a
*validation* of the transcription, not a predictor: the inputs it needs — the per-shot
Toffoli mean, `rotation_eps`, `eps_plus` — are obtainable only by simulating, so it cannot
price a candidate that has not been run.

**A gate checks what it was given, not what it assumed.**
[`dfthcsos_rejections`](src/quantum_compilation/cost.py) takes only the ANGLE circuit widths,
because they are the one hard constraint knowable before the official verifier runs — the
accuracy terms, `E_gap` and `Λ` all come out of a verifier run. Accepting them as optional and
defaulting them to zero would have let the gate invent rejections, so it does not accept them
at all; [`dfthcsos_constraint_margins`](src/quantum_compilation/cost.py) checks all four
against the same constraint table once a report exists.

## What is not established

- **We have not compressed anything ourselves.** The 23.18119 is an assembly of other
  people's published circuits; everything we built is apparatus. No claim here is a claim
  about a circuit we designed.
- **How often `dqi` drops a shot is unmeasured.** Its size is measured — one failed shot,
  worth 0.0354 blend points — but 1 failure across 5 seeds leaves the *frequency* anywhere in
  [0.5%, 71.6%], so the expected penalty on any one submission is not known. Pinning it needs
  the ≥ 48 draws gate G2 asks for.
- **Two leaderboard readings, neither on a circuit we designed.** The loop agreed with the
  leaderboard on the reference and on this assembly. That does not prove it agrees on a
  candidate our own search produces.
- **Whether a loader can read its word registers is unmeasured.** It is the only route the
  counting floor leaves to 25.0 through the loaders, and it must add the same delta whether
  the registers hold the previous batch or this one. The pool model behind the re-batching
  verdict is fitted at one batch size (J=5) and extrapolated; it describes the submitted
  construction, not every construction that fits the width cap.
- **Why 9 teams cleared 25 while half the field sits near 22.7 is unexplained**, and which
  task holds the margin that separates them from the plateau is the most valuable unknown in
  the competition.
- Which task to commit to is **open** — see the design doc. The recommendation is
  `dfthcsos`, on skill fit and on its ratio being the weakest of the three (9.93 against
  invsqrt 20.62 and dqi 60.80). The qualification is that its width is governed by the
  state-prep workspace rather than by the circuits a submission ships — the ANGLE circuits are
  40 of our 126 persistent qubits and none of the 304 temporary ones — so `Q` is effectively
  fixed and `T` is the whole of what is left.

## Attribution

The public circuits are Apache-2.0 and reuse is permitted with attribution; there are live
threads on exactly this ([753660](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/753660),
[753740](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/753740)).
Anything derived here carries its lineage and its author's name:
[`docs/experiments/57834335-parts.yaml`](docs/experiments/57834335-parts.yaml) records, per
part, who published it and the chain of authors behind it — Leo Tang, yoyobar, manwithacat,
Isabe11aM00re, Atakan Aldemir, Ahmed Berat Özer, busyaprime, mrmeows and SomeJoint — and marks
which fields are theirs rather than ours. The landscape numbers above
come from [manwithacat's briefings](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/754174),
a competitor's self-reported data, labelled as third-party wherever quoted. Those briefings
held up well: their implied reference costs came in 0.02%, 0.006% and 0.04% below what the
verifiers measured.
