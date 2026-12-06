# Measure the decoder before rebuilding DQI

No published construction beats the public 900-qubit decoder outright. On every comparable axis, the public family is already ahead of the literature: its multipliers (42 CCX over GF(2¹²)) undercut the best published 51, its scan stage (~12% of Toffolis) undercuts Gu et al.'s 93k, and its 900 qubits are half of any paper's ~1,840. Only one idea has a ceiling large enough to matter: David Pilný's ACC1 shared denominator. Moved onto the 900-qubit tree with its author's absolute numbers, it would cut dqi cost by 5.1% and add **+0.60 to the blend**. That alone clears the +0.22 gap to gold, but only if the 900-qubit decoder carries at least **16.2k Toffolis of reverse-only work** for ACC1 to remove, the break-even for its +24 qubits. The Loose Goose's spot check found no sign of that work. Every other candidate is worth between 0 and +0.15, often below the 0.051 that one lost shot costs. The 51-CCX multiplier swap, the error-value interpolant, failure-tolerant truncation, zero guards and peepholes are closed or net-negative. So build nothing yet. The first step is one offline measurement with zero submissions: a per-stage and per-kernel Toffoli split of our part `3bfc0146d522`, including how much of the reverse pass is not a mirror of the forward pass. That number decides whether DQI moves up the plan or stays last.

**Conventions.** Cost = R·Q²·T. At Q = 900 and T = 316,113 mean Toffolis per shot (our part, R = 1.19126), one qubit is worth 0.222% of dqi cost, or **~703 Toffolis**. A dqi cost cut *f* multiplies the blend (33.62) by (1−f)^(−1/3). Reaching the gold line (33.84) from dqi alone needs **f = 1.94% (≈6,130 Toffolis or ≈8.7 qubits)**. Reaching the leader (35.36) needs **f = 14.0%**. Numbers are labelled as *author-reported*, *re-verified by manwithacat* (a third party running the official verifier), or *derived* (our arithmetic).

## The public decoder already beats every paper on width, multiplier and scan

The competition's reference decoder scores ratio 1.00 by construction. At (4095, 70, 12) it is 1,893 qubits and 5,725,461 Toffolis per shot ([arXiv:2610.23832v2](https://arxiv.org/html/2610.23832v2)). Khattar et al.'s optimised EEA decoder at the same instance is essentially the same point: 1,885 qubits and 5,717,729 Toffolis, a cost of 2.42×10¹³ (derived), ratio ≈1.01 ([arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)). The only 2026 paper with a large decoder gain at our parameters is Gu, Kemeny, Yelin and Lukin's LLM-discovered Berlekamp–Massey (BM) decoder. It reaches **440k Toffolis at 1,837 qubits**, with 7 wrong signs in 10⁵ tests ([arXiv:2610.22367](https://arxiv.org/html/2610.22367v1)). Its Toffoli count is only 1.4× the public line's, but its width costs it a factor of ~6 in score. No published construction at these parameters gets below ~1,600 qubits. The public line's 900 is ahead of the entire literature found.

| Construction | Q | Toffolis/shot | Cost | Ratio | Basis |
|---|---:|---:|---:|---:|---|
| Competition reference (EEA) | 1,893 | 5,725,461 | 2.44×10¹³ | 1.00 | author-reported T and Q ([2610.23832](https://arxiv.org/html/2610.23832v2)), cost derived |
| Khattar et al. explicit EEA | 1,885 | 5,717,729 | 2.42×10¹³ | 1.01 | author-reported ([2510.10967](https://arxiv.org/html/2510.10967v2)), cost derived |
| Gu et al. BM, LLM-discovered | 1,837 | ~440,000 | ~1.8×10¹² at R ≈ 1.2 | ~13.7 | author-reported ([2610.22367](https://arxiv.org/html/2610.22367v1)), cost derived |
| `e208d350`, 890-qubit public line (Nov 19) | 890 | ~365,900 | 3.4525×10¹¹ | 70.79 | T derived |
| ThemBones `2c043a9afc55` | 901 | 343,998 | ~3.33×10¹¹ | ~73.5 | manwithacat re-verified T ([760686](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/760686)), cost derived |
| Entangled Team `4b5721411adc` | 900 | ~316.1k | 3.0580×10¹¹ (48-draw mean) | ~79.9 | manwithacat re-verified ([760907](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/760907)) |
| Public best `6f292c66` / our `3bfc0146d522` | 900 | 316,113 | 3.0502–3.0503×10¹¹ | **80.12** | manwithacat re-verified ([765274](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/765274)); ours: 318,962 static, of which 51,028 measurement-conditioned |
| ACC1 (Pilný), on an 891-qubit tree | 891 → 915 | −31,600 | −3.1% | — | author-reported, **no `dqi.kmb` built** ([notebook](https://www.kaggle.com/code/davidpiln/acc1-one-shared-denominator-for-a-dqi-decoder)) |

The step from 70.79 to 80.12 happened in a single event, when Tony Li / Entangled Team published `4b572141` on 2026-11-21. It trades about +10 qubits for about −49.8k Toffolis per shot (derived). Everything since then has been sub-0.01% rewrites and classical-selector changes on the same decoder. One example is goodpjw2008's zero-test cuts at −9 Toffolis per shot ([notebook](https://www.kaggle.com/code/goodpjw2008/qcc-dqi-zero-test-cuts-lb-33-17067)). Another is the Loose Goose's six-anchor additive-FFT selector at −3.07 per shot ([notebook](https://www.kaggle.com/code/konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051)). Our own r8 measurement agrees that peepholes are exhausted. Local rewrites reach **+0.0033 blend**: 0 cancelling CCX/CCZ pairs, at most 94 recomputations, and all 900 wires live at once ([`3bfc0146d522-reach.json`](../docs/experiments/3bfc0146d522-reach.json)). The Loose Goose's affine-rank test (901/901 at five peak cuts on `b183c793`) also rules out fixed affine width compression. Gains must come from construction.

## The notes conflict in four places, and the competition evidence wins each time

**The multiplier "floor" is not a floor.** The arithmetic notes treat Google's hand-tuned **51-Toffoli GF(2¹²) multiplier** as the practical floor ([arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)). They explain it as 51 = 3 × 17, one Karatsuba split over 6-term formulas, and rank "swap in the 51-CCX multiplier" first among levers, worth up to −19% of T. The Loose Goose instead reports that the 900-qubit family already uses **15, 42 and 99 CCX** over GF(2⁶), GF(2¹²) and GF(2²⁴). They add that algebraic-geometry constructions they surveyed did not beat 42 or 99, and that in their quadratic model a GF(4) pair atom needs five CCX (author-reported, [Loose Goose](https://www.kaggle.com/code/konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051)). The public kernels sit 18% below the published GF(2¹²) best and far below Karatsuba over 51 for GF(2²⁴) (153, derived). The "51 = 3×17" floor argument fails because 15 < 17 at GF(2⁶): field multiplication exploits reduction mod f, which a polynomial bilinear formula does not (inference). The 51-swap lever is **negative and closed**. A sub-42 kernel remains open, with no evidence that one exists.

| Field | Public 900 family | Best published | Plain van Hoof Karatsuba | Schoolbook |
|---|---:|---:|---:|---:|
| GF(2⁶) | 15 | — | 21 (derived, [1910.02849](https://arxiv.org/abs/1910.02849)) | 36 |
| GF(2¹²) | **42** | 51 PCTOF ([2510.10967](https://arxiv.org/html/2510.10967v2)) | 63 (derived) | 144 |
| GF(2²⁴) | **99** | 153 if Karatsuba over 51 (derived) | 189 (derived) | 576 |

**Gu's phase-folded Forney and the "error-value interpolant" are one idea.** The decoding notes derive P = Ω·(Λ′)⁻¹ mod Λ and flag it as "unverified in the literature". Gu et al. publish it as Ψ = (σ′)⁻¹ mod σ, computed once by a half-degree EEA: 17 fixed blocks at **44,000 Toffolis per direction**. The phase is then applied as Tr(ν·ω(β)·Ψ(β)), so e_j is never built and no per-position inversion is needed ([arXiv:2610.22367](https://arxiv.org/html/2610.22367v1)). The two differ only in where the product ω·Ψ is paid. Gu pays 12 Toffolis per position in the scan, 48k over 4,024 positions (author-reported). The interpolant pays once: about 1.5–2.4k quantum-quantum multiplies for the degree-35 product plus reduction mod Λ, which is **62–101k Toffolis at 42 CCX** (derived). The decoding notes' own estimate of ~4.9k multiplies (~206k) is higher still. **At public multiplier costs the interpolant loses to Gu's form**, and the notes' claimed ~1.2M saving is measured against a naive per-position-division baseline the public line abandoned long ago. Two pieces of evidence suggest the public decoder already sits in this family. manwithacat's structure cards name a "middle = the Forney quotient" stage ([dataset](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits)). And syed3000's C1 design behind ACC1 uses **17 double nodes**, the same count as Gu's 17 half-EEA blocks ([ACC1](https://www.kaggle.com/code/davidpiln/acc1-one-shared-denominator-for-a-dqi-decoder)). Whether `4b572141` matches either is not shown.

**Uncompute is not half of compute.** The decoding notes claim measurement-based uncompute halves the reverse pass, then cite the forum's "uncompute ≈ half of the mean Toffoli count" ([755302](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/755302), author-reported) as support. The forum figure says the opposite: reverse ≈ forward. That is forced, because the key-equation state is built in place over the syndrome register, which must be restored. ACC1 then shows the reverse pass can carry *more* work than the forward pass: per-node scale replay (23,600) and normalize/chart blocks (18,350) on Pilný's tree. That excess is the only reverse-pass target.

**The per-stage split of 316k is unknown.** Two older data points exist, each from a different decoder. The key equation was ~87.6% of Toffolis on the 890-qubit line ([759760](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/759760), author-reported). The scan was "12% of the best file, never changed, argued to be at its floor" on 2026-11-20, before `4b572141` existed ([760686](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/760686)). If the split carries over, the scan is ~38k (~9 per position), already 2.4× below Gu's 93k. The key equation plus quotient is then ~278k against Gu's ~259k + 88k (derived from Gu's totals). No public write-up gives stage deltas for ThemBones → Entangled. The notes contain no source that settles this, so it is the first measurement.

## Every candidate priced against the 703-Toffoli qubit

| # | Candidate | Source of the number | ΔQ | ΔT/shot | dqi cost Δ | Blend Δ | Status |
|---|---|---|---:|---:|---:|---:|---|
| 1 | **ACC1 shared denominator**, full transfer at Pilný's absolute numbers | author-reported −31.6k / +24 on the 891 tree; transfer derived | +24 | −31,600 | −5.13% | **+0.60** | Conditional: needs ≥16.2k reverse-only Toffolis on the 900-qubit tree (break-even). Loose Goose found no ACC1-style scale reconstruction in `4b572141` and 0 of 17 factor constants matched (author-reported) |
| 1′ | ACC1 at break-even | derived | +24 | −16,208 | 0 | 0 | Anything below this loses |
| 2 | Deferred GF(2²⁴) inverse kernel, 387 vs 513 Toffolis per node | author-reported (ACC1, kernels only); 17 nodes × 1–2 directions derived | 0 (unverified) | −2.1k to −4.3k | −0.68 to −1.36% | +0.08 to +0.15 | Conditional on the 900-qubit tree having ~17 inverse nodes at ≥500 Toffolis |
| 3 | Sub-42 GF(2¹²) multiplier, per CCX saved | derived; call count N₁₂ unknown, ≤7,526 | 0 | −N₁₂ | −0.316% per 1k calls | +0.036 per 1k calls | Low prior: AG survey negative (Loose Goose); no published n = 12 count below 51 |
| 4 | Scan trim to Gu's 4,024 positions (71 fewer) | derived, assumes ~9 Toffolis per position | 0 | ~−660 | −0.21% | +0.02 | Why Gu excludes 71 positions is not explained; below one lost shot |
| 5 | Error-value interpolant instead of per-position phase product | derived | 0 | +14k to +53k | worse | negative | Closed: Gu's form is cheaper at 42 CCX |
| 6 | Swap to the published 51-CCX multiplier | Loose Goose (public at 42) | 0 | positive | worse | negative | Closed |
| 7 | Bounded storage / round caps (Gu's one-entry stack, truncation) | [2610.23832](https://arxiv.org/html/2610.23832v2): Pr[wt = 35] ≈ 2.8%; Oleg Sher's cutoff 17→18 break-even, 19 loses ([761799](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/761799)) | — | — | ≈0 | ≈0 | Closed. The low-weight failure trade (weight 1–17 fails) is already in the 900-qubit family |
| 8 | Zero-word guard / rare-value-error bypass | Loose Goose: 5,320–10,640 Toffolis vs ~1,452 break-even; our `dqi-closing-holds` | — | + | worse | negative | Closed |
| 9 | Holding products on spare wires | our `dqi-closing-holds`: reach 18 Toffolis | 0 | −18 | 0.005% | +0.0005 | Closed |
| 10 | Peepholes on `3bfc0146` | our r8 | 0 | ≤ −1k | ≤0.03% | +0.0033 | Closed |
| 11 | New decoder generation (in-place Dialog EEA / fixed-2t Sarwate–Yan EEA, [0906.3778](https://arxiv.org/abs/0906.3778)) | none at Q ≤ 1,600 published | ? | ~−50k needed for leader-scale gains | — | — | Multi-week research; no evidence it fits 60 work wires |

Two benchmarks frame this table. First, a lost board shot costs 0.051 blend. The 900-qubit family averages 0.73–1.27 failed shots per public draw (author-reported, pooled; [762917](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/762917)), so items 4, 9 and 10 sit inside private-board noise. Second, Abdukodirov's exchange rates match ours: +0.025 per DQI qubit and +0.035 per 1,000 DQI Toffolis at 33.40 (author-reported, [763814](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/763814)). He prices one invsqrt qubit at **+0.315**. Only ACC1 at full transfer is worth more than one invsqrt qubit.

## Build order: one measurement gates every construction

**Step 0, now (offline, zero submissions): split `3bfc0146d522` by stage and kernel.** Extend the r8 reach parser (the tool that produced [`3bfc0146d522-reach.json`](../docs/experiments/3bfc0146d522-reach.json)) to fingerprint the 15/42/99-CCX multiplier kernels and the inversion kernels by their CCX count and wire sets. Count the calls per kernel type and per direction. Bucket the 318,962 static Toffolis (51,028 of them measurement-conditioned) into prep, key equation, Forney quotient, scan and closing, forward vs reverse. Then compute the **reverse-only Toffolis**: reverse-pass CCX with no mirrored forward counterpart. Cross-check against manwithacat's `structure/cards/3bfc0146d522.json` and `4b5721411adc.json` if a dataset download is approved ([dataset](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-circuits)). The output sets three gates:

| Gate | Measured quantity | Threshold to build | Builds |
|---|---|---|---|
| G-ACC1 | reverse-only Toffolis | ≥16.2k (break-even); build at ≥25k for margin | ACC1-style shared denominator on the 900-qubit tree (ceiling +0.60) |
| G-INV | inverse-kernel calls × (cost − 387) | ≥2k Toffolis per shot | deferred-inverse kernel swap (+0.08 to +0.15) |
| G-MUL | N₁₂ × 42 / T | ≥50% of T | SAT/rank search for a ≤41-CCX GF(2¹²) field multiplier (+0.036 per CCX per 1k calls) |

**Ranked recommendation.**
1. Step 0. Do it first, because it is cheap and it decides everything else.
2. ACC1, if G-ACC1 passes. It is the only dqi item that crosses gold by itself.
3. The deferred inverse, if G-INV passes. It costs no qubits and stacks with ACC1.
4. A multiplier search, only if G-MUL passes, and time-boxed.

If no gate passes, DQI is done. Expected-cost part selection among 900-qubit files (48-draw `dqi_expected_cost`, failures included) remains the only free dqi move, worth a few hundredths at most.

## Not established

- **Stage and kernel split of the 900-qubit decoder.** Unmeasured, and every gate above depends on it.
- **Whether ACC1's reverse-only work exists in `4b572141`.** One negative spot check (the Loose Goose); no positive one. Pilný's −3.1% is from his own tree, and no `dqi.kmb` with ACC1 has been verified by anyone.
- **Whether the 387-vs-513 inverse saving costs qubits.** ACC1 reports kernels only.
- **A lower bound on GF(2¹²) field-multiplication CCX count.** Not established in the notes, so the headroom below 42 is unknown.
- **Why Gu scans 4,024 rather than 4,095 positions.** Also whether the public scan's ~9 per position is one direction or both.
- **Gu's BM-round Toffoli count, qubit breakdown and multiplier.** Unpublished, so the ~259k "BM + rest" figure is our inference.
- **The leaders' private ~5% (35.36 vs 33.62).** It has no disclosed split ([765274](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/765274)). A dqi-only explanation would need a private ratio near 93, which implies a new decoder generation, not rewrites (derived).

## What changed since the 11-12 and 11-19 sweeps

The public dqi line moved **70.79 → 80.12** (Q 890 → 900, −49.8k Toffolis per shot) in one step, `4b572141`, on 2026-11-21, and has been frozen at the 10⁻⁵ tie margin since. The 11-19 open items (686 closing Toffolis, the zero-word guard, ~7 Toffolis of CZ folding) are all closed by our `dqi-closing-holds` and by the Loose Goose's pricing. New to our sweeps:

- Gu et al. ([2610.22367](https://arxiv.org/html/2610.22367v1)), which the public line already beats.
- The competition paper v2 ([2610.23832](https://arxiv.org/html/2610.23832v2)), whose reference reproduces our ratio-1.00 calibration exactly.
- Khattar et al. v2 ([2510.10967](https://arxiv.org/html/2510.10967v2)) and Yosri–Gavinsky–Maslov ([2511.20618](https://arxiv.org/abs/2511.20618)), neither of which beats the public 42-CCX kernel.
- **ACC1**, the first published construction-level dqi idea since the 900-qubit decoder. manwithacat expects "the next public step ... in DQI" ([763915](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/763915), opinion).

**Does it change the plan?** Partly. "Leave DQI last" still holds for *building*. Most remaining dqi items are worth less than one lost shot or one invsqrt qubit, and the 51-CCX multiplier lever the arithmetic literature pointed to is already beaten by the public kernels. But Step 0 moves to **now**. It costs hours and no submissions, and it is the only way to price ACC1, the single dqi construction whose ceiling (+0.60) is larger than the whole gold gap (+0.22).

## Conclusion

The literature is behind this competition. Papers at these parameters still spend ~1,840 qubits and ≥51-CCX multipliers, while the public decoder runs in 900 qubits on 42-CCX kernels. The useful published ideas (phase-folded Forney, half-degree EEA, projective updates) are most likely already inside it. What remains is not a better algorithm from a paper but redundancy specific to this circuit, mainly reverse-pass work that does not mirror the forward pass. That redundancy is measurable from the file we already hold.

The decision rule is therefore numeric, not a judgment call. If the reverse pass of `3bfc0146` holds ≥16.2k reverse-only Toffolis, ACC1 is worth building and could put dqi alone past gold. If it holds less, DQI is closed and effort belongs to invsqrt, where one qubit (+0.315) is worth more than any other item on this list.
