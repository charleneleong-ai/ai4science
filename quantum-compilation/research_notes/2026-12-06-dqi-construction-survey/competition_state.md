# DQI competition state, 2026-11-19 to 2026-12-06 (VQCC Kaggle)

Scope: public Kaggle discussion and notebooks on the `dqi` task. Sources read through the Kaggle MCP (forum topics and
notebook metadata, read-only, 2026-12-06). No circuit or notebook was downloaded or run. All numbers are labelled:
*author-reported* (the post or notebook author's own claim), *manwithacat re-verified* (manwithacat/RezOps state they ran
the unchanged official verifier locally; still third-party to us), or *ours* (arithmetic in these notes). Most
cross-cutting material comes from manwithacat's daily "RezOps Briefing" posts, which are third-party summaries; where a
primary notebook was readable it is cited directly. Ratio = 24,439,463,583,672.93 / cost (reference dqi cost, from the
Loose Goose notebook's `REF` table, matches our G0 calibration).

## 1. Discussion topics and notebooks about dqi since 2026-11-19: what each claims

### Takeaway
The jump from 70.79 to ~80 was one event: Entangled Team (Tony Li) published its 900-qubit decoder `4b572141` at
2026-11-21 00:25 UTC, after the Milestone cutoff. Everything after that (to 80.12 and the current pick) is sub-0.01%
gate rewrites and classical-selector tweaks on that decoder, plus a lot of work on DQI shot-failure luck. One genuinely
construction-level idea was published (David Pilný's ACC1 shared denominator, 2026-12-01), but on a different decoder
tree and with no built `dqi.kmb`.

### Cited Findings

**The step change (2026-11-20 / 21)**
- 2026-11-20: Team ThemBones published a 31.679 set including a 901-qubit DQI decoder (`2c043a9afc55`, 343,998
  Toffolis a shot) that "trades eleven more qubits for about 22,000 fewer Toffolis a shot", −3.8% against the 890-qubit
  `f56b04c71389` (manwithacat re-verified). Its DQI build chain initially ran on an unpublished source tree; ThemBones
  v2 of the generators dataset (16:02 UTC) added the DQI kit (`dqi/kit/kv_unfused5`, 353 files) and a zero-trace oracle
  — [RezOps 2026-11-20, 760686](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/760686)
  and its 16:35 UTC correction comment.
- 2026-11-21: Tony Li / Entangled Team's `4b5721411adc`, **900 qubits, 48-draw expected cost 3.0580×10¹¹, −8.4%
  against the previous public best** (manwithacat re-verified). Entangled Team published a generators dataset at
  00:25 UTC; Shut up and Calculate and Matt Liston (mliston, own Apache-2.0 DQI compiler, 889 qubits) also published
  after the cutoff. "Entangled Team's 900-qubit decoder is cheapest on every draw": its worst of 48 draws is below the
  best draw of the 890-qubit group (Shut up and Calculate, Leo Tang, Ertuğrul Özer), which sits ~1.5% above on average —
  [RezOps 2026-11-21, 760907](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/760907).
- Tony Li's notebook "Quantum AI 32.85306 Ready" rebuilds all 18 files from "editable gate programs and numerical
  inputs" via `generate.py all`, credits "Team ThemBones for the underlying circuit designs"; the dataset is Apache 2.0,
  v2 note: "Read the DQI parity masks from the editable plain TSV" —
  [notebook](https://www.kaggle.com/code/tonylica/quantum-ai-32-85306-ready),
  [dataset](https://www.kaggle.com/datasets/tonylica/quantum-ai-32-85306-task-generators). No construction write-up is
  in the notebook text.
- The Loose Goose's credit line for this decoder: "Tony Li / Entangled Team: the decoder `4b572141` (900 qubits), on
  Team ThemBones' decoder and on Atakan Aldemir's carry decoder (SomeJoint (Agniv Banerjee), James Day / jday96314)";
  Syed Asad Ali is credited with the original DQI generator line (v12 and later) —
  [Loose Goose notebook](https://www.kaggle.com/code/konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051).

**Rewrites on the 900-qubit decoder (2026-11-23 to 2026-11-30)**
- 2026-11-23, goodpjw2008, "QCC | DQI Zero-Test Cuts | LB 33.17067" v12 → `6f78ecdd6360`: 900 qubits, zero-failure
  cost 3.05034×10¹¹, 316,122.96 mean Toffolis a shot, −0.003% vs `4b572141`. Ten Toffoli-like gates weakened because one
  control is implied by the others on almost every shot: eight CCX→CX at positions 17–24 of a 24-bit zero test that runs
  every shot (failure rate halves per position), plus evgendvorkin's CCZ→CZ at the end of a 17-bit zero test and
  Ertuğrul Özer's deleted CCZ. Stopping rule: rewrite only where the expected cost of wrong shots is below the Toffoli
  saving: **−9.0 Toffolis/shot for ~7×10⁻⁴ expected wrong shots per run** (author-reported). manwithacat found a legal
  input where the deleted CCZ's three controls are all one (wrong phase in 32/64 replays), so the file is not exact;
  and the zero-test rule prices only 2 Toffolis/shot on mliston's 889-qubit decoder (chains ≤23 long, start on a quarter
  of shots) — [RezOps 2026-11-23, 761310](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/761310);
  [notebook](https://www.kaggle.com/code/goodpjw2008/qcc-dqi-zero-test-cuts-lb-33-17067).
- 2026-11-23: Ertuğrul Özer's SOTA Apex v46 DQI is "one static Toffoli below goodpjw2008's" (tie) — 761310.
- 2026-11-25: DQI pick `dbb2ada3a4da`, Atakan Aldemir "QCC: Shared Products and Controlled Refits" v15, zero-failure cost
  3.05030×10¹¹. Ruijie Zhao "Compiler Validation" `bb9223cf385f` (10 fewer static Toffolis, tie on zero-failure cost);
  LogicLab "V58 Submission" `b183c793b6b7` (+0.46% zero-failure cost; three further cuts) —
  [RezOps 2026-11-25, 761837](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/761837).
- 2026-11-29 onward: DQI pick `6f292c66cf0b`, The Loose Goose, "QCC | Best-per-task merge" v4: "a new classical
  selector on Tony Li's decoder `4b572141` with public gate rewrites by goodpjw2008, evgendvorkin and Ertuğrul Özer";
  **zero-failure cost 3.0502×10¹¹, ratio 80.12**, unchanged through 2026-12-05 (manwithacat re-verified). It fails one
  shot at the verifier's default salt (+0.46% default-salt cost) but none in the public board draw —
  [RezOps 2026-11-29, 762917](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/762917);
  [RezOps 2026-12-05, 765274](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/765274).
- The Loose Goose's current notebook (v7, run 2026-12-03, LB 33.40550 in its header) ships `3fb3bafb`: "residuals by an
  additive FFT over GF(2¹²) and six anchors" (after Lin, Chung and Han 2014), **3.07 fewer Toffolis/shot than its earlier
  three-anchor `6f292c66` and ~8.8 fewer than `b183c793`**, "≈305.02e9 at 0 errors"; no rare value errors on the public
  board for this file (author-reported) — [notebook](https://www.kaggle.com/code/konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051).
- Our part `3bfc0146d522` comes from goodpjw2008 "QCC | Shorter Chemistry Loaders" v43 (released 2026-11-30 00:08),
  cost 3.05028×10¹¹ in our run — local `docs/experiments/59416167-parts.yaml`. It sits in the same 0.001% band as
  `6f292c66` and `3fb3bafb`.

**Construction-level and analysis posts**
- 2026-12-01, David Pilný, "ACC1: one shared denominator for a dqi decoder" (Apache 2.0): one 24-qubit register `Z`
  holds the product of all node scales Z_g = Z_{g−1}·D_g, so the reverse projective chain is the exact mirror of the
  forward one and per-node scale replay and normalize/chart blocks vanish. Reverse-only work it removes, on their
  previous decoder (nodes 4–16): replay 23,600 + normalize/chart 18,350 Toffolis/shot. Net: **−31,600 Toffolis/shot for
  +24 qubits (Q 891 → 915), about −3.1% DQI cost**, dated 10 Nov in their own build. Traps: the un-inverse order (else
  Q 939); hidden width (first build came out at Q 936); the reverse pole flag `[h = 0]` is wrong on 21–25% of shots,
  the correct flag is `[w odd and w ≤ 2g − 1]`. Deferred inverse: 387 vs 513 Toffolis per node (kernels only). Built on
  SomeJoint's q26 892-qubit tree and syed3000's C1 node design (17 double nodes, GF(2²⁴) continued fraction). **No
  `dqi.kmb` is built; "a design note with working pieces, not a submission"** (author-reported) —
  [notebook](https://www.kaggle.com/code/davidpiln/acc1-one-shared-denominator-for-a-dqi-decoder);
  [RezOps 2026-12-01, 763915](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/763915).
- The Loose Goose tested ACC1 against `4b572141`: "no ACC1-style scale reconstruction at the boundaries we inspected in
  `4b572141`'s partial-fraction undo, and none of the 17 compared factor constants matched"; ACC1's weight flag matched 0
  of 11 recorded failures (author-reported) — Loose Goose notebook, "What we tried" (26–30 Nov).
- 2026-12-01, Abdullokh Abdukodirov, "VQCC 33.40 anatomy": at 33.40 one DQI qubit is worth +0.025 LB points and 1,000
  DQI Toffolis/shot +0.035; one invsqrt qubit +0.315. Public climb 25.23 → 33.40 split invsqrt 54%, DQI 24%, chemistry
  22% (author-reported) — [763814](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/763814),
  via 763915. The Atlas follow-up retracts its "dead" verdict on holding DQI scales because of ACC1 —
  [763815](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/763815).
- 2026-11-25, Oleg Sher, "Pricing the DQI cutoff": five byte-variants of one set (only a trailing INFO_TAG changed)
  scored 33.21176, 33.21173, 33.16111, 33.11816, 33.11811; one 33.16 copy had passed locally with 0 failures. On the
  889-qubit decoders, `821bf8d1` fails every input of weight ≤17, `c60beda8` ≤16; moving the cutoff 17→18 saves ~0.027%
  DQI cost for +0.029% expected failures (Pr[w=17] ≈ 1.2×10⁻⁶ per test): break-even; cutoff 19 loses. Cutoff-18 idea
  credited to areebbb (author-reported) —
  [761799](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/761799);
  notebook [Quantum Circuits from Zero 2](https://www.kaggle.com/code/sheroleg/quantum-circuits-from-zero-2-the-dqi-decoder).
- 2026-11-23: Leo Tang's generator-built set "VQCC T7421 eligible": DQI 890 qubits, 3.3656×10¹¹ (manwithacat
  re-verified) — 761310.
- 2026-11-29, DQI draw mechanics: shots seeded from SHA-256 of the `.kmb` plus a hidden salt; one extra failed shot
  ≈ +0.46% DQI cost ≈ 0.15% of score ≈ 0.05 LB points. Over 15 public draws LogicLab's `b183c793` averages 0.73 failed
  shots per draw and goodpjw2008's `6f78ecdd` 1.27 (alex chilton, pooling Mukharbek Organokov and AK1FPS;
  author-reported); The Loose Goose report 1 and 2 failures for `6f292c66` on two extra salts — 762917.
- 2026-12-05: chenshiyo's "33.62 or 0" puts one DQI failure at ~0.05 board points (author-reported); Knight Fork's
  validator seeds DQI shots from file bytes rather than the verifier's hash, so its failure count can differ — 765274.

**Negative results on the 900-qubit family (The Loose Goose, 26–30 Nov, author-reported, Loose Goose notebook)**
- Rare value errors: 51/51 tested inputs of weight 1–17 failed, 54/54 of weight 18–35 passed; low-weight range ≈ 0.079
  shots per 102,400. A forced zero divisor in one GF(2²⁴) block caused 8/8 failures; 10 of 11 recorded failures hit
  zero-related paths, one had weight 17. Checking 76 norms with an 11-CCX test would add 1,672 CCX/shot; a local bypass
  was estimated at 5,320–10,640 Toffoli-like gates/shot, against ~1,452 break-even for removing one observed error.
- Width: on `b183c793`, all 60 work wires live in ≥19.2M of 69.8M cuts and all 900 wires live in ≥4.6M cuts; five peak
  cuts have affine rank 901/901, ruling out fixed affine compression there.
- GF arithmetic: multipliers use 15, 42 and 99 CCX over GF(2⁶), GF(2¹²), GF(2²⁴); surveyed algebraic-geometry
  constructions did not beat 42 or 99; in the quadratic model the GF(4) pair atom needs five CCX.
- Rarely-active gates: 406 unconditional Toffolis/shot on `6f292c66` never fired in 4,096 shots but are 12-bit zero
  tests (p ≈ 2⁻¹²); removing them ≈ 25 failed shots per evaluation.
- manwithacat: deleting DQI gates that never fired in ~100k shots fails (43 value errors on one decoder) — 761310.

### Inferences
- (ours) Implied mean Toffolis/shot at R = 1.19126: e208d350 (Q 890, 3.4525×10¹¹) ≈ 365,900; 900-qubit family
  (3.0503×10¹¹) ≈ 316,100. The 70.79 → 80.12 step (×1.132) is therefore ≈ −49.8k Toffolis/shot (−13.6%) bought with
  +10 qubits (+2.3% on Q²). About 98% of it (to ~79.9 on the 48-draw expected cost) arrived with `4b572141` itself; the
  zero-test cuts, CCZ edits and FFT selector added ~0.003–0.01%.
- Every public dqi improvement after 2026-11-21 has been at or below the tie margin manwithacat uses (1e-5), i.e. far
  below one lost shot (0.46%). The public dqi line is effectively frozen at 80.12 for scoring purposes; differences
  between the 900-qubit files are dominated by which shots each hash draws.
- The design lineage is ThemBones (901 q, −22k Toffolis vs 890 q) → Entangled Team (900 q, further cut). Both bought
  Toffolis with ~10 extra qubits, the opposite of the earlier "narrow the width" direction.

### Gaps
- No public write-up of what `4b572141` changed against ThemBones' 901-qubit decoder (stage-by-stage Toffoli deltas).
  manwithacat's dataset has `structure/cards/SHA12.json` with per-stage deltas and parent, but reading it requires
  downloading the dataset, which was out of scope.
- goodpjw2008's v43 notebook text (the source of our `3bfc0146`) was not read, so what distinguishes `3bfc0146` from
  `6f292c66` is not confirmed here.
- Discussion 759760 (the patch-set thread) was not re-read for post-2026-11-19 replies.

## 2. Is anyone publishing a dqi ratio above 80.12, or a construction change?

### Takeaway
No public dqi file above 80.12 (zero-failure) was found as of 2026-12-05. The only construction change published is
ACC1 (−3.1% claimed, +24 qubits), and it is a design note on a different (SomeJoint/syed3000, 891-qubit) tree, not a file,
and The Loose Goose found no matching structure in the 900-qubit decoder.

### Cited Findings
- 2026-12-05: best public DQI still `6f292c66cf0b`, 900 qubits, 3.0502×10¹¹ zero-failure, ratio 80.12, "unchanged";
  seven new files that day were all chemistry/invsqrt ties — [765274](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/765274).
- `3fb3bafb` (Loose Goose, six anchors): 3.07 Toffolis/shot below `6f292c66`, "≈305.02e9 at 0 errors" (author-reported)
  — about −0.001%, i.e. still ratio ≈ 80.12 — [notebook](https://www.kaggle.com/code/konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051).
- ACC1: −31,600 Toffolis/shot, +24 qubits, −3.1% "in their build", no `dqi.kmb` released (author-reported) —
  [notebook](https://www.kaggle.com/code/davidpiln/acc1-one-shared-denominator-for-a-dqi-decoder).
- manwithacat's opinion (2026-12-01): "The next public step looks likely to be in DQI. ACC1 shows that a priced floor
  can fall to a new representation, and at 900 qubits a 3% DQI gain is worth about 1% on the geometric mean" — 763915.

### Inferences
- (ours) If ACC1's mechanism transferred to a 900-qubit decoder at the same absolute numbers: T 316.1k − 31.6k = 284.5k,
  Q 924, cost ≈ 1.19126 × 924² × 284.5k ≈ 2.894×10¹¹, ratio ≈ 84.4 (+5.4% dqi, ≈ +1.8% on the blend). This is an
  upper-bound sketch only: the Loose Goose evidence says `4b572141` does not carry the per-node scale replay ACC1
  removes, so the saving may not exist there at all.
- David Pilný was in the top 10 publicly named by RezOps from 2026-11-25 onward; ACC1 is dated 10 Nov in his own
  build, so it was likely already in his private submissions when published.

### Gaps
- Whether ACC1 applies to the 900-qubit (Tony Li / ThemBones) decoder: one negative check (Loose Goose), no positive one.
- No public notebook reports a full decoder with ACC1 and its verified cost.

## 3. Hints about where the leaders' margin comes from (dqi vs invsqrt vs chemistry)

### Takeaway
No top team has said where its margin lies. The leaders sit ~5% above the public blend (35.36 vs 33.62 on 2026-12-05),
and the hints point weakly at private DQI and chemistry work, not a decisive split.

### Cited Findings
- 2026-12-05: "The new leader's 35.36103 is 5.2% above that public blend ... nothing public explains the gap yet";
  "Whatever the top three have is private, and it is worth about 5%" (manwithacat opinion) — 765274.
- 2026-11-26 exchange between manwithacat and Syed Asad Ali (whose team was leading then): manwithacat wrote "Your
  decoder uses 10 fewer qubits than Entangled's ... yet Entangled still comes out cheaper because it executes fewer
  Toffolis. On our 48 matched draws, Entangled actually had slightly more failures", and that they are checking
  "early termination or unexpected zero pivots". Syed Asad Ali declined to give detail ("We'll leave the decoders to
  speak for themselves on the private board") —
  [761837 comments](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/761837).
- 2026-11-21: Syed Asad Ali took #1 with "another 0.05", found "Under a rock nobody had flipped yet" (no method given)
  — [760907 comments](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/760907).
- 2026-11-23: Entangled Team was first above 34 (34.15280) two days after publishing its 32.85 set — 761310; by
  2026-12-01 two teams above 35 — 763915. The public DQI ceiling did not move over that period (ours, from the frontier
  tables above).
- 2026-12-02, Yorix.um (not a top team) claims an unverified "35.06" and a chemistry projection "< 225M → 34.46+ GM"
  from sweeping shapes (R=7, C=44/42) and (R=8, C=37) — 761837 comments. Unverified; treat as noise.
- Abdukodirov's exchange rate (author-reported, 2026-12-01): 1 invsqrt qubit = +0.315, 1 DQI qubit = +0.025, 1,000 DQI
  Toffolis/shot = +0.035 LB — 763915.

### Inferences
- (ours) Using Abdukodirov's rates, the leaders' ~1.74 LB points over the public blend would need ~50k DQI Toffolis/shot
  alone (another decoder-generation jump, comparable to 890 → 900), or ~5.5 invsqrt qubits, or a mix. A 1.74-point gap
  from DQI alone would mean a private dqi ratio around 80.12 × 1.052³ ≈ 93 — implausible from rewrites, possible only
  from a new decoder. A split across all three tasks is more consistent with the evidence.
- The Syed exchange implies (manwithacat's reading) that Syed's team has (or had on 2026-11-26) an ~890-qubit decoder
  that was more Toffoli-expensive than Entangled's public one; their lead then came from elsewhere or from a later
  private decoder.

### Gaps
- No top-3 team post discloses a per-task split. Leaderboard scores are geometric means only.

## 4. manwithacat/vqcc-apache-public-circuits manifest notes for dqi

### Takeaway
The dataset page (v237, 2026-12-03) documents the manifest columns, including `change_summary`/`notes`, `core_design`,
structure cards with per-stage DQI Toffoli deltas, and `dqi_expected_cost` (48-draw); the per-row dqi notes are inside
`manifest.csv` and are not shown on the page.

### Cited Findings
- Columns: `author`, `notebook_title`, `source_notebook_url`, `release_date`, `also_found_in`, `core_design` (who
  designed the core), `notes` (what the credited notebook changed), `public_since`/`first_known`/`disclosure`
  (`live`/`late`/`republication`), `source_kind`, `generator_ref`, `rebuild`; DQI ranked by `dqi_expected_cost` (48-draw
  mean) else `dqi_zero_failure_cost`. R at 0/1/2 failures = 1.19126 / 1.19673 / 1.20139 —
  [dataset page](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits).
- Structure cards split DQI into canonical stages "extract, synthesis, middle = the Forney quotient, scan, each forward
  or reverse, plus prep", with lineage parent and move type (`edit` ≥0.90 containment, `rework` 0.50–0.90,
  `new-design` below) and per-stage Toffoli deltas; static counts only — dataset page.
- 2026-11-20: the DQI scan stage is "12% of the best file, never changed, argued to be at its floor" (manwithacat) —
  760686.
- Recent version notes (v228–v237, 2026-11-30 to 2026-12-03) record no new DQI pick; changes were invsqrt and chemistry
  picks — dataset page `versions`.
- Our local parts file records a manifest-style `change_summary`/`notes` for the chemistry part only; the dqi entry for
  `3bfc0146` carries author, source notebook v43 and release date, no change note — local
  `docs/experiments/59416167-parts.yaml`.

### Inferences
- Pulling `structure/cards/3bfc0146d522.json` and `.../4b5721411adc.json` (and the ThemBones `2c043a9afc55` card)
  would give the stage-level Toffoli deltas that explain the 901 → 900 → rewrite chain, if a download is authorised.

### Gaps
- Per-row dqi `notes`/`change_summary` text not visible without downloading `manifest.csv` (out of scope).
