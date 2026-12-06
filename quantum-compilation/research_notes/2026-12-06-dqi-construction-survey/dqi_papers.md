# Published quantum-circuit constructions for the DQI Reed-Solomon decoding step (survey as of 2026-12-06)

Our reference point: public best circuit Q = 900, T ≈ 316,117 Toffolis/shot, R = 1.19 → S = 1.19 · 900² · 316,117 ≈ 3.05e11.
Verifier instance (all papers below that match it): m = 4095, n = 70, b = 12 (GF(2^12)), r = 2016, ℓ = 35, 840-qubit syndrome register.
All numbers below are author-reported unless marked as my own arithmetic ("inference").

## Q1. What does arXiv:2510.10967 (Khattar et al., "Verifiable Quantum Advantage via Optimized DQI Circuits") construct, and how does it compare to 316k / 900?

### Takeaway
It builds a coherent RS syndrome decoder from a reversible extended Euclidean algorithm (EEA) for the key equation, then Chien search and Forney. The EEA comes in two forms, Synchronized/in-place (Proos–Zalka style) and "Dialog"-based (Bernstein–Yang style). It uses explicit access to the Chien/Forney evaluations, Karatsuba GF(2^b) multipliers, and measurement-based uncomputation (MBU) of the error symbols. At exactly our instance it reports 5,717,729 Toffolis and 1,885 logical qubits per shot. That scores about 80x worse than the public line (Q²T alone is about 64x worse), so it is a baseline, not a source of headline gains.

### Cited Findings
- Authors: Khattar, Shutty, Gidney, Zalcman, Yosri, Maslov, Babbush, Jordan. v1 13 Oct 2025, v2 18 Nov 2026. DOI 10.1103/2cxf-9srg (journal version). 59 pp. — [arXiv abs](https://arxiv.org/abs/2510.10967)
- Main contribution: new reversible EEA circuits for degree-n polynomials with b-bit coefficients that bring the leading-order space down to 2nb qubits (overall 2nb + O(log n)). The authors say the technique also carries over to Shor discrete-log circuits. — [arXiv abs](https://arxiv.org/abs/2510.10967); [HTML](https://arxiv.org/html/2510.10967)
- Decoder pipeline: key equation (EEA, Berlekamp–Massey named as an alternative but not used), then Chien search, then Forney. EEA variants: "Euclid's GCD" (synchronized, in place) and a constant-time "Bernstein–Yang GCD" built on a "Dialog" (a record of quotient decisions). The Dialog grows into qubits freed as the polynomial register shrinks, keeping len(poly) + len(dialog) = 2n. Quotients are stored in place in the shared (u_i, r_i) register, which removes a separate quotient register. — [HTML](https://arxiv.org/html/2510.10967)
- Uncomputation: each error symbol is generated, added into the syndrome register, then measured in the X basis (MBU). The outcome c_i leaves a phase (−1)^(c_i·e_i) that the reversible decoder must cancel later. One b-qubit ancilla is reused across all m constraints. — [HTML](https://arxiv.org/html/2510.10967)
- Leading-order cost (Table 6), explicit-access model: EEA 3n² quantum-quantum (QQ) multiplications and 6n GF inversions; Chien + Forney mn quantum-classical (QC) multiplications (Clifford only) and m inversions. Total 3n² QQ + mn QC + (m+6n) inversions. The implicit model costs 2mn + n² QQ, so explicit access is "substantially cheaper" in this regime. — [HTML](https://arxiv.org/html/2510.10967)
- Arithmetic: Karatsuba QQ multiplier with O(b^log₂3) Toffolis, O(b²) CNOTs and no ancilla. Inversion takes O(log b) QQ multiplications. QC multiplication is Clifford-only. The text mentions 51 "PCTOF" gates for the b = 12 multiplier. — [HTML](https://arxiv.org/html/2510.10967)
- Aggregate counts at (4095, 70, 12): 58,215 GF2Mul calls and 687,564 SynthesizeLR calls. — [HTML](https://arxiv.org/html/2510.10967)
- Table 7, m = 4095, b = 12, r = 2016 (Toffoli / Clifford / logical qubits): n=60: 4,640,644 / 127,334,931 / 1640; **n=70: 5,717,729 / 151,649,309 / 1885**; n=80: 6,922,158 / 178,643,837 / 2125; n=90: 8,265,800 / 208,309,955 / 2366; n=100: 9,745,253 / 240,637,673 / 2606. Smaller b = 10 rows: (1023, 60) 2,764,580 Toffoli / 1364 qubits; (1023, 70) 3,593,114 / 1569. — [HTML](https://arxiv.org/html/2510.10967)
- Expected shots: about 17 for the qubit-optimised n=70 instance and about 1.3 for the gate-optimised n=90 instance, for a >10²³-trial classical hardness target. Physical estimate: about 800k physical qubits at p = 1e-3 and 1 μs cycle. Runtime is stated inconsistently across extractions ("≈ 6 hours" in the abstract-level summary, "≈ 66 hours" in one extraction of the body), so check the PDF before quoting it. — [HTML](https://arxiv.org/html/2510.10967); [Google Research page](https://research.google/pubs/verifiable-quantum-advantage-via-optimized-dqi-circuits/)
- Outlook items are about classical attacks and Shor circuits, not further decoder tricks. — [HTML](https://arxiv.org/html/2510.10967)

### Inferences
- S(2510.10967 at n=70) ≈ 1.19 · 1885² · 5.718e6 ≈ 2.42e13, about 79x the public 3.05e11. The 2nb leading-order space (1680 qubits) is itself well above our Q = 900. The public line must decode almost entirely inside the 840-qubit syndrome register plus about 60 workspace qubits, which no published EEA construction attempts.
- The explicit-access result (Chien/Forney via Clifford-only QC multiplications) is presumably already in the public line. The big remaining lever from this paper is the multiplier: 51-Toffoli hand-tuned versus 63-Toffoli Karatsuba (see Q2).

### Gaps
- No per-stage Toffoli split (EEA forward/reverse, Chien, Forney) was extractable from the HTML. Appendix C ("improved arithmetic circuits for binary extension fields") was not read in full.
- The exact 51-Toffoli GF(2^12) multiplier construction was not confirmed. The page text says "5151 PCTOF", which is almost certainly a rendering of 51.

## Q2. The original DQI paper (arXiv:2408.08292) and resource-estimate follow-ups, including the competition's own paper

### Takeaway
The original DQI paper (Jordan et al., Nature 2025) treats the decoder abstractly: cost O(T_decode + m²), with imperfect decoding analysed through a failure rate ε. Its concrete reversible-circuit costing is deferred to later work. The competition companion paper (arXiv:2610.23832) sets the task and provides a 1,893-qubit / 5,725,461-Toffoli EEA reference. It states that "every part of this baseline can be improved" and points to recovering symbols one at a time, or computing the parity directly.

### Cited Findings
- 2408.08292 (Jordan, Shutty, Wootters, et al.), latest v5 Oct 2025. It reduces optimisation (OPI / max-LINSAT) to decoding. If decoding needs T gates, preparing the DQI state needs O(T + m²) gates. Section 10 handles imperfect decoders by a failure rate ε, with no gate counts. Section 7 says a separate paper does "a concrete resource analysis" with a reversible information-set-decoding circuit (for the max-XORSAT/LDPC setting, not RS). — [arXiv HTML v4](https://arxiv.org/html/2408.08292v4); [Nature 2025](https://www.nature.com/articles/s41586-025-09527-5)
- A secondary search summary claimed the original paper has a Qualtran Berlekamp–Massey cost table (about 1e6 Toffolis for RS_67(66,34) up to about 2.2e9 for RS_2153, and about 1e8 Toffolis / 9e3 qubits for a hard instance). I could not find this in the v4 HTML sections I read, so it is **unverified; do not cite**. — (search snippet only)
- Patamawisut et al., arXiv:2504.18334 (2025): explicit DQI circuit for max-XORSAT with a reversible Gauss–Jordan decoder. Not RS, so not transferable. — [arXiv](https://arxiv.org/abs/2504.18334)
- Competition paper arXiv:2610.23832v2 (Khattar, Rubin, Gidney, Broughton, Low, Babbush; v2 21 Oct 2026) — [HTML](https://arxiv.org/html/2610.23832v2):
  - Task: kickmix circuit with input syndrome s (840 qubits) and classical record c (49,140 bits). It must restore s, clean the workspace and apply (−1)^(c·bin(e(s))), with ℓ = 35.
  - Input distribution: Pr[wt = w] = v_w², with v the principal eigenvector of a tridiagonal matrix. Positions are uniform and distinct; symbols are uniform nonzero. Mean weight ≈ 31.05, Pr[wt = 35] ≈ 2.8%.
  - Reference: 222 synchronized EEA steps; two arrays of n+3 b-bit registers plus five O(log n) pointers; unary iteration over degree pointers; 63-Toffoli Karatsuba multiplier; Itoh–Tsujii inversion at 315 Toffolis with 48 scaffold qubits; MBU of field products with classically controlled CZ fix-ups; Forney applied only at Chien zeros. Chien/Forney costs "351 Toffolis per position" over 4,095 positions, which the extraction flagged as inconsistent with the 315 inversion cost. **Total 1,893 qubits, 5,725,461 Toffolis.** This is slightly above Ref. [20]'s 5.2e6, which used a hand-tuned **51-Toffoli** multiplier.
  - Score: S = R(ε⁺)·Q²·T with R(ε) = ln2 / (−ln(1/2 + 2√ε)). R = 1.02 / 1.06 / 1.21 / 1.94 at ε⁺ = 1e-5 / 1e-4 / 1e-3 / 1e-2. ε⁺ ≥ 1/16 gets no finite score. 0 failures in 102,400 shots gives ε⁺ ≈ 8.7e-4 and R ≈ 1.19.
  - Improvement hints: EEA storage, arithmetic and per-position inversion are all improvable; "symbols can be recovered one at a time, or the parity can be computed directly". No agent-discovered DQI counts are published, only an internal best-run hash.

### Inferences
- S(competition reference) ≈ 1.19 · 1893² · 5.725e6 ≈ 2.44e13, so the public line is about 80x better than the official baseline.
- With 102,400 verifier shots, R cannot go below about 1.19. Anything that cuts T or Q at the cost of ε up to about 1e-4 true rate (R ≈ 1.06 to 1.2 depending on observed failures) is nearly free in score. That makes failure-tolerant shortcuts (bounded stacks, truncated loops for rare high-weight inputs; Pr[wt = 35] is only 2.8%) attractive.

### Gaps
- Per-position Chien/Forney Toffoli cost in the reference: 351 vs 315 is unresolved.
- The companion paper's internal agent-best DQI numbers are not public.

## Q3. 2026 papers or preprints that cut DQI decoder cost

### Takeaway
The only published 2026 construction with a large, quantified decoder gain at our exact parameters is Gu, Kemeny, Yelin & Lukin (arXiv:2610.22367, 15 Oct 2026). It is an LLM-discovered reversible Berlekamp–Massey decoder: 4.4e5 Toffolis and 1,837 qubits, 12x below its EEA baseline, with 7 failures in 1e5 tests. The public line (316k / 900) already beats it by about 6x in score, mostly through qubits. Its specific tricks (projective BM update, discrepancy recovered from the locator, one-entry history stack, Forney folded into a trace phase, 23-Toffoli-per-position Chien scan) are the most relevant published ideas. I found no other 2026 paper with RS-decoder circuit costs.

### Cited Findings
- Gu, Kemeny, Yelin, Lukin (Harvard / QuEra / Anthropic), "Discovering state-of-the-art quantum circuits with large language models", arXiv:2610.22367v1, 15 Oct 2026. Same instance: 4,095 positions, 70 syndromes × 12 bits = 840 qubits, ℓ = 35, failure budget ≤ 1e-3, tested on 1e5 samples. — [HTML](https://arxiv.org/html/2610.22367v1)
  - Baseline rebuilt from the Khattar code: 5.1e6 Toffolis, 1,938 qubits peak. Its forward Euclid plus reversal is 3.8e6 of that. Discovered circuit: **4.4e5 Toffolis, 1,837 qubits, TQ = 8.1e8**, which is 12x lower T, 5.2% lower Q and 12x lower TQ. **7 wrong signs in 100,000** full-circuit tests.
  - Key equation: Berlekamp–Massey replaces the synchronized Euclid solve, running 70 rounds.
  - "Rescaled shared update": the locator matters only up to a nonzero scalar, so both BM branches share one arithmetic path and the displaced template is never stored.
  - "Decoded discrepancy": the previous discrepancy is recomputed from the locator's constant coefficients instead of stored, and the reverse pass recomputes it.
  - Bounded history stack: the "retain" case must store Δ. The circuit allocates only **one** 19-qubit stack entry instead of 35 entries (665 qubits), accepting about 1.0e-4 failure on rare inputs. Full 12-bit per-round history would push Q to 2,677. Remaining BM history is erased by MBU.
  - Evaluator ω is formed **in place over the syndrome register**, saving a 420-qubit register.
  - Ψ = (σ′)⁻¹ mod σ is computed by an EEA on **half-degree operands** (degree 17 instead of 35): a fixed 17 elimination blocks, costing **44,000 Toffolis per direction**.
  - Phase without error values: the mask defines μ_j with ⟨c_j, e_j⟩₂ = Tr(μ_j e_j). The linear part is applied with Z gates, leaving the residual phase Tr(ν·ω(β_j)·Ψ(β_j)), where ν absorbs Forney's constant. The error value e_j is **never materialised** and there is no per-position inversion.
  - Chien-style incremental scan over 4,024 positions: **93,000 Toffolis total**, against 1.3e6 in the baseline. That is 11 Toffolis for the 12-bit zero test plus 12 for the phase product, or 23 per position. Squaring and square roots are CNOT-only in characteristic 2.
  - Cleanup: reverse the half-EEA, then reverse the in-place ω product to restore the syndromes.
- Other 2026 DQI papers found are algorithmic or complexity results with **no decoder circuit costs**:
  - Jo, arXiv:2607.16541 (Jul 2026): exact Sun–Wootters sampling for OPI via complete RS list decoding. — [arXiv](https://arxiv.org/abs/2607.16541)
  - Streaming-DQI advantage, arXiv:2610.01902. — [arXiv](https://arxiv.org/pdf/2610.01902)
  - Provable approximate-optimisation advantage, arXiv:2610.02145. — [arXiv](https://arxiv.org/pdf/2610.02145)
  - Rank-metric DQI, arXiv:2606.04843. — [arXiv](https://arxiv.org/pdf/2606.04843)
  - Kernelized DQI, arXiv:2511.20016. — [arXiv](https://arxiv.org/pdf/2511.20016)
  - Multi-constrained path finding, arXiv:2611.15794. — [arXiv](https://arxiv.org/pdf/2611.15794)

### Inferences
- S(Gu et al.) ≈ R · 1837² · 4.4e5 ≈ R · 1.49e12. With 7/1e5 observed failures, the 1−2⁻¹²⁸ upper bound would sit around 1e-3, giving R ≈ 1.2 and S ≈ 1.8e12, about 6x worse than 3.05e11. On T alone it is only 1.4x worse (440k vs 316k). Its large gap is Q (1837 vs 900).
- Rough split of Gu's 440k (inference): scan 93k + half-EEA 2 × 44k = 88k leaves about 259k for BM forward/reverse, ω and the rest. If the public 316k circuit is BM-based, the scan and half-EEA numbers are useful sanity bars for checking our own stage costs.

### Gaps
- Gu et al. do not publish the BM-round Toffoli count, a full qubit breakdown or their multiplier cost. The last about 50k characters of the SI were not read.
- No 2026 paper found on measurement-based reversible BM over GF(2^b), windowed Chien search or qubit recycling for RS decoding specifically. Absence in search is not proof of absence.

## Q4. Which published ideas are plausibly NOT yet in the public competition circuits?

### Takeaway
The public line already has MBU and in-place GF(2^12) chains, and at Q = 900 it must already compute in place over the syndrome register. The candidates worth auditing against the public circuit are below, ranked by expected payoff. Whether each is already present needs checking against the circuit file; I did not inspect it.

### Cited Findings (ideas and where they come from)
1. **Forney folded into a trace phase.** Apply Tr(ν·ω(β)·Ψ(β)) with Ψ = (σ′)⁻¹ mod σ computed once, and the linear mask part by Z gates. This removes all per-position inversions and never builds e_j. Cost is 12 Toffolis per position for the phase. — [Gu et al.](https://arxiv.org/html/2610.22367v1)
2. **Half-degree EEA for Ψ.** Degree 17 operands, 17 fixed blocks, 44k Toffolis each way, instead of a full-degree inverse. — [Gu et al.](https://arxiv.org/html/2610.22367v1)
3. **23-Toffoli-per-position incremental Chien scan** over 4,024 positions (93k total): an 11-Toffoli zero test plus a 12-Toffoli phase product. — [Gu et al.](https://arxiv.org/html/2610.22367v1)
4. **Projective (rescaled) BM update plus discrepancy recomputed from the locator.** Removes branch-dependent template storage. — [Gu et al.](https://arxiv.org/html/2610.22367v1)
5. **Deliberately bounded storage with an accepted failure rate.** One stack entry at about 1e-4 failure. The scoring makes ε ≲ 1e-4 nearly free, because R is floored at 1.19 at 102,400 shots anyway. — [Gu et al.](https://arxiv.org/html/2610.22367v1); [2610.23832](https://arxiv.org/html/2610.23832v2)
6. **Hand-tuned 51-Toffoli GF(2^12) multiplier** versus 63-Toffoli Karatsuba, about 19% off every QQ multiply. — [2610.23832](https://arxiv.org/html/2610.23832v2); [2510.10967](https://arxiv.org/html/2510.10967)
7. **Dialog / Bernstein–Yang constant-time EEA** whose decision record grows into freed polynomial space (len(poly)+len(dialog)=2n). This is a qubit-reuse pattern that also applies to a BM history. — [2510.10967](https://arxiv.org/html/2510.10967)
8. **Squaring and square roots as CNOT-only** linear maps in characteristic 2 (e.g. Frobenius-based shortcuts in inversion chains or in σ′ evaluation). — [Gu et al.](https://arxiv.org/html/2610.22367v1); [2610.23832](https://arxiv.org/html/2610.23832v2)
9. **Computing the parity directly** instead of recovering symbols, which the competition authors flag as open. — [2610.23832](https://arxiv.org/html/2610.23832v2)

### Inferences
- The public circuit's 316k is already below Gu et al.'s 440k with half the qubits. It likely contains items 1–5 or equivalents; check them against the circuit before building on any of them. For the per-position phase, the "free" tricks are mostly exhausted. Remaining T gains would come from (a) a cheaper multiplier (item 6, if the public line still uses Karatsuba-63), (b) skipping the scan for the 4095 − 4024 = 71 positions Gu excludes (the scan covers 4,024 positions; check why), and (c) trading ε for T on rare high-weight inputs (Pr[wt = 35] ≈ 2.8%, mean weight 31.05), for example by capping BM rounds or stack depth.
- Because Q enters squared, each qubit costs about 2/900 ≈ 0.22% of score, so 1% of score is about 4.5 qubits. By the same rule, 1% of T is about 3,161 Toffolis. Any idea that trades about 700 Toffolis for one qubit is break-even.

### Gaps
- I did not inspect the public 316k / 900 circuit, so "not yet in the public line" is a hypothesis list, not a confirmed diff.
- No published lower bound on Toffolis for this decoder.
- No published construction reports Q below about 1,600 at these parameters. The public line's Q = 900 is ahead of all literature found.
