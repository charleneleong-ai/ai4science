# Low-Toffoli, low-qubit circuits for GF(2^n) arithmetic at n = 12 (survey as of 2026-12-06)

All counts below are **author-reported** unless marked "derived" (my arithmetic from an author-stated formula) or listed under Inferences. Gate metric is stated per item: Toffoli, PCTOF (parity-controlled Toffoli = one Toffoli whose controls/targets are XOR-parities, i.e. 1 Toffoli plus CNOT wrappers), AND (Gidney temporary logical-AND), or T.

Headline for pricing: the Toffoli-minimal GF(2^12) quantum-quantum multiply is **51 Toffoli (PCTOF), 0 ancilla, 3·12 = 36 qubits** including both inputs and the output (Google DQI paper). Ancillas buy depth, not Toffolis, at this size. The real levers are (a) fewer quantum-quantum multiplications per decode, (b) Toffoli-free uncomputation of products by X-basis measurement, and (c) pushing work into classical-constant multiplies, which are CNOT-only.

## 1. GF(2^n) multiplication: best Toffoli counts, in-place vs out-of-place, ancilla

### Takeaway
At n = 12 the best known count is **51 Toffoli with no ancilla**, from the Google DQI paper's modified Karatsuba-like multiplier. The plain van Hoof Karatsuba recursion gives 63 (derived) and schoolbook (Mastrovito-style) gives 144. Every subquadratic construction with no ancilla has the form |a>|b>|c> -> |a>|b>|c + ab mod f> on 3n qubits. Variants that use ancillas (Kepley-Steinwandt, Vandaele) keep the same Toffoli order and only reduce depth.

### Cited Findings
- **The DQI paper's own multiplier at b = 12 is 51 PCTOF gates.** "GF2Mul" for b = 12 uses 51 parity-controlled Toffolis. For b = 10 the "modified Karatsuba circuit uses 39 parity Toffolis". Each PCTOF costs about 1.5d lattice-surgery rounds, so one quantum-quantum multiply is about 77d rounds. The b = 12 multiplier fits in a 3 × (2.5b + 9) = 3 × 39 patch region, ancilla patches included. Source: Khattar, Shutty, Gidney, Zalcman, Yosri, Maslov, Babbush, Jordan, *Verifiable Quantum Advantage via Optimized DQI Circuits* (Appendix / layout section) — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)
- **The same paper states the general method in Section III.3.** It uses Karatsuba, with O(b^log2 3) Toffoli, O(b^2) CNOT and **no ancilla**. Quantum-classical multiplication and squaring are "linear reversible circuits … using only CNOT gates". Inversion needs O(log2 b) quantum-quantum multiplications. — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)
- **van Hoof (2019/2020) is the ancilla-free Karatsuba baseline.** It uses 2n input and n output qubits with no ancilla, O(n^log2 3) Toffoli, and O(n^2) CNOT as a worst-case bound. The output register receives f·g mod m and the inputs are restored. Its Table 5 lists Toffoli counts (schoolbook / Karatsuba): n=2: 4/3, n=4: 16/9, n=8: 64/27, n=16: 256/81, n=127: 16,129/2,185, n=163: 26,569/4,387. The listed n=8 CNOT count is 200 and the n=16 count is 678. **n = 12 is not tabulated.** — [van Hoof, arXiv:1910.02849](https://arxiv.org/abs/1910.02849); table and recursion read from the [ar5iv render](https://ar5iv.arxiv.org/html/1910.02849)
- **van Hoof recursion.** The recursion is T(n) = 2·T(⌈n/2⌉) + T(⌊n/2⌋), with T(1) = 1. It reproduces T(127) = 2185. Derived: T(3) = 7, T(6) = 21, **T(12) = 63 Toffoli**. Schoolbook is n^2 = **144**. — [ar5iv 1910.02849](https://ar5iv.arxiv.org/html/1910.02849)
- **Yosri, Gavinsky and Maslov (Google, arXiv:2511.20618v3, Mar 2026)** give the first **ancilla-free GF(2^m) multiplier with O(m^log2 3) total gates**, CNOT included. Previously CNOT was O(m^2). The gain comes from an O(m) in-place circuit for multiplication by the constant 1 + x^⌈m/2⌉, which was the bottleneck in van Hoof's construction. "The Toffoli count for m = 2^k is precisely 3^k." Their Table I reports, for m = 8, 27 Toffoli with 102 CNOT in the earlier [Jang et al.] construction and 177 CNOT in their own polynomial. For m = 16: 81 Toffoli, 655 → 615 CNOT. For m = 163: 4,387 → 3,605 Toffoli. Their cost objective is 10·Toffoli + CNOT, with no ancilla for multiplication. — [arXiv:2511.20618](https://arxiv.org/abs/2511.20618) (text read from the v3 PDF)
- **Where the Toffoli count drops below 3^k.** Yosri et al. apply Karatsuba-like k-way formulas C = R[(TA)∘(TB)] using (T,R) pairs from Find–Peralta for k ∈ {2..5} and from Çalık–Dworkin–Dykas–Peralta for k ∈ {6,7,8}. They vary k per recursion level, and add a **PCTOF rank-reduction** pass that cuts Toffoli count "as high as 5% but can be as low as 0.2%" for odd m, and has no effect for powers of 2. — [arXiv:2511.20618](https://arxiv.org/abs/2511.20618)
- **Kim, Kim, Kim and Hong (IACR ePrint 2022/1095)** give a CRT-based ancilla-free multiplier with Toffoli O(n^2·log*... ) per the abstract wording; Yosri et al. quote it as O(m·2^log* m). They report 12–24% of the Karatsuba Toffoli count for n = 233–571. Yosri et al. note it has "several parts that contribute the quadratic number CNOT gates". — [ePrint 2022/1095](https://eprint.iacr.org/2022/1095.pdf) (PDF returned 403; claims from the abstract snippet and from [arXiv:2511.20618](https://arxiv.org/abs/2511.20618))
- **Asymptotic comparison (Vandaele 2025, Table 1).**
  - Mastrovito: O(n^2) Toffoli, O(n) qubits, O(n) depth.
  - Kepley–Steinwandt: O(n^log2 3) Toffoli and qubits, O(n) depth.
  - van Hoof / Putranto et al.: O(n^log2 3) Toffoli, O(n) qubits, O(n^log2 3) depth.
  - Vandaele: O(n^log2 3) Toffoli, O(n log n) qubits, O(n) depth. For trinomials, O(n^log2 3) qubits and O(log n) depth.

  All of these are out-of-place: |a>|b>|0> -> |a>|b>|d ⊕ Qe>. — [Vandaele, arXiv:2501.16136](https://arxiv.org/html/2501.16136v1)
- **Toom-3 does not help.** Its Toffoli count is ≈ 2.84·m^log3 5, and it does not beat Karatsuba on Toffolis until m > 6,000. — [arXiv:2511.20618 Appendix A](https://arxiv.org/abs/2511.20618)
- **Mastrovito can reach T-depth 1**, but needs O(m^2) ancilla and O(m^2) gates. Yosri et al. call this impractical. — [arXiv:2511.20618 §X](https://arxiv.org/abs/2511.20618)

### Inferences
- **51 = 3 × 17 and 39 = 3 × 13.** These match one Karatsuba split over the best known Karatsuba-like formulas for 6-term and 5-term binary polynomials (17 and 13 bilinear products, the Find–Peralta / Montgomery-type values). So 51 at n = 12 is almost certainly "Karatsuba on top, 6-term formula below". Beating 51 would need a better 12-term bilinear formula. Treat **51 Toffoli as the practical floor at n = 12**. Versus the 63-Toffoli plain van Hoof recursion, it saves 19% per multiply.
- **These multipliers are multiply-accumulate (c ← c + a·b) for any c, not only c = 0.** The Karatsuba-in-place trick sandwiches the Toffoli layer between an invertible linear map on c and its inverse. A linear sandwich L^-1(L c ⊕ x) = c ⊕ L^-1 x is independent of c's value. This is consistent with Vandaele's |d ⊕ Qe> notation. A fused a·b + c therefore costs nothing beyond the multiply.
- **True in-place quantum-quantum multiplication (a ← a·b with b quantum) has no cheap construction.** Erasing a from |a>|b>|ab> needs a = (ab)·b^-1, which means an inversion or a pre-held b^-1. Cost it as 2 multiplies + 1 inverse, or keep the product out-of-place and erase it by measurement (§4).
- **The Toffoli count of these circuits is input-independent.** Per-shot Toffoli variance therefore comes only from measurement-conditioned fixups.

### Gaps
- No primary source tabulates **n = 12 exactly**, other than the DQI paper's 51-PCTOF statement. CNOT count for that circuit was not found. Appendix C of 2510.10967, the binary-field arithmetic appendix, was not visible in the HTML extraction.
- The Kim et al. CRT construction's exact small-n Toffoli counts could not be read (ePrint returned 403). At n = 12 it is unlikely to beat 51, since its advantage shows at n ≥ 233.
- Cheung–Maslov–Mathew–Pradhan (2008) Mastrovito counts were not re-fetched. Mastrovito is n^2 = 144 Toffoli on 3n qubits, per Vandaele's Table 1 (O(n^2)) and van Hoof's schoolbook column.
- Putranto et al. (Toom-Cook / depth-optimised) and the Sensors 2023 Toffoli-depth paper were not read in full. They optimise depth at the cost of qubits, which is the wrong trade here.

## 2. Squaring and multiplication by constants (CNOT-only linear maps)

### Takeaway
Squaring and multiplication by a classical constant are invertible GF(2)-linear maps on n qubits. They take **0 Toffoli and 0 ancilla, in place**, at ≤ n^2 + O(n) CNOT by LUP/PLU synthesis. At n = 12 that is at most a few hundred CNOTs, and often far fewer with a well-chosen irreducible polynomial.

### Cited Findings
- **Linear maps are CNOT-only.** Quantum-classical multiplication and squaring "can also be implemented using only the CNOT gates". Addition is bitwise XOR with n CNOTs. — [arXiv:2510.10967v2 §III.3](https://arxiv.org/html/2510.10967v2)
- **Banegas et al. use LUP.** They synthesise the squaring batches inside Itoh–Tsujii by LUP decomposition, at m^2 + O(m) CNOT each. Yosri et al. give an O(m log m) in-place squaring circuit, and an O(m) in-place circuit for multiplication by 1 + x^⌈m/2⌉. Both depend on choosing a special irreducible polynomial. — [arXiv:2511.20618 §VI](https://arxiv.org/abs/2511.20618)
- **Gate counts depend on the polynomial.** Example: m = 8 with x^8+x^4+x^3+x+1 gives 102 vs 177 CNOT in different constructions. Yosri et al. searched irreducible polynomials of special patterns for every m up to 10,000. — [arXiv:2511.20618 Table I, §VIII](https://arxiv.org/abs/2511.20618)
- **The DQI paper exploits this.** Syndrome and Chien/Forney steps with classical coefficients are Clifford-only. "Quantum-quantum multiplication requires expensive Toffoli gates", whereas the syndrome update with classical constraint coefficients does not. Its Table 6 (leading order) tracks QQ, QC and GF-inverse counts separately:
  - Explicit-Bézout EEA: 3n^2 QQ / 6n inverses.
  - Implicit ("Dialog") EEA: n^2 QQ / n inverses.
  - Chien + Forney, explicit: mn QC / m inverses.
  - Chien + Forney, implicit: 2mn QQ + mn/2 QC.

  — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)

### Inferences
- **Any step that can be rewritten so one operand is classical drops from 51 Toffoli to 0.** Examples: multiply by known evaluation points or powers of α, or rescale by a fixed constant. This is the single biggest Toffoli lever in an RS decoder.
- **Choose the field polynomial for cheap linear maps.** The verifier presumably does not charge CNOTs, so polynomial choice matters only if the circuit size or depth limits bite. If the 840-qubit syndrome input fixes a basis, a basis change is itself CNOT-only.

### Gaps
- The exact in-place CNOT counts for squaring at m = 12 were not found tabulated.

## 3. Field inversion: Itoh–Tsujii (FLT) vs reversible extended Euclid / GCD

### Takeaway
At small n, FLT/Itoh–Tsujii wins on Toffolis by a wide margin. Inversion is a short multiply chain at m = 12: m − 1 = 11 = 1011b gives **5 multiplications** (derived) and 11 squarings. But each intermediate multiply needs an extra n-qubit register unless it is uncomputed. GCD-style inversion uses fewer qubits but tens of times more Toffolis at crypto sizes. Measured small-m division counts: **m = 8: 243 Toffoli, 4 ancilla registers. m = 16: 891 Toffoli, 6 registers.** Interpolated to m = 12 (inference): division ≈ 9–11 multiplies ≈ **460–560 Toffoli with ~4–5 × 12-qubit ancilla registers**. That is too many registers for a 60-qubit workspace unless registers are recycled.

### Cited Findings
- **Table II of Yosri et al. (FLT division a/b = a·b^-1, then uncompute b^-1).** Each row gives Toffoli / CNOT / ancilla registers (AR) for Banegas et al., then for Yosri et al.

  | m | Banegas et al. | Yosri et al. |
  |---|---|---|
  | 2 | 3 / 11 / 0 | 3 / 7 / 0 |
  | 4 | 45 / 252 / 2 | 45 / 217 / 2 |
  | 8 | 243 / 2,212 / 4 | 243 / 1,791 / 4 |
  | 16 | 1,053 / 10,814 / 6 | 891 / 8,444 / 6 |
  | 32 | 4,131 / — / 8 | 3,645 / — / 8 |
  | 64 | 15,309 / — / 10 | 12,393 / — / 9 |
  | 163 | 83,353 / — / 9 | 68,495 / — / 9 |

  Yosri et al. use **Dimitrov–Järvinen addition chains**, which "can reduce the number of multiplications needed for inversion by up to 22%". Plain Itoh–Tsujii uses ≤ 2·log2(m − 1) multiplications. — [arXiv:2511.20618 Table II, §VII.D](https://arxiv.org/abs/2511.20618)
- **Banegas, Bernstein, van Hoof and Lange (TCHES 2021)** compared FLT against GCD-based inversion and chose FLT on cost. Yosri et al. "chose to focus on the FLT-based approach based on [3, Table 2]". — cited via [arXiv:2511.20618 §II](https://arxiv.org/abs/2511.20618) (the TCHES page was bot-blocked)
- **Taguchi–Takayasu FLT inversion, at n = 571.** The original (CT-RSA 2023) needed 8,566 qubits, against 3,473 for Kim–Hong's GCD inversion. The modified version (ePrint 2024/228) needs 3,998 qubits, 15% more than GCD, but **2.3% of the GCD Toffoli count and 84% of its depth**. — [ePrint 2024/228](https://eprint.iacr.org/2024/228); [IACR news item](https://iacr.org/news/item/22527)
- **The DQI paper avoids field inversions in the inner loop.** Its EEA over polynomials with GF(2^b) coefficients uses ≈ 2nb + O(log n) qubits. Explicit Bézout coefficients cost ≈ 6n^2 QQ multiplies and implicit ("Dialog") ≈ 2n^2. Division as invert-then-multiply costs ≈ 7n^2, direct division ≈ 4n^2 (Tables 4–5). Totals (Table 6): explicit 3n^2 QQ + mn QC + (m + 6n) GF inverses; implicit 2mn + n^2 QQ + mn/2 QC + (m + n) inverses. The paper prefers explicit for this application. — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)

### Inferences
- **Derived Itoh–Tsujii count at m = 12.** 11 = 1011b gives floor(log2 11) + HW(11) − 1 = 3 + 3 − 1 = **5 multiplications**, with the chain 1, 2, 3, 5, 10, 11 (5 is also the optimal addition-chain length for 11).
  - Forward inverse with the 51-Toffoli multiplier: ≈ 5 × 51 = **255 Toffoli**.
  - Full reversible division (compute inverse, multiply, uncompute the intermediates): ≈ 9–11 multiplies ≈ **459–561 Toffoli**. That brackets the 243 Toffoli = 9 × 27 at m = 8 and 891 = 11 × 81 at m = 16 in Table II.
- **Measurement-based uncomputation (§4) can roughly halve this.** Each intermediate x^(2^k − 1) register is a QQ product and can be erased by X-measurement plus a CZ-only phase fixup. Forward-only cost is then ≈ 255 + 51 = **~306 Toffoli per division**. Ancilla stays at ≈ 3–4 × 12 qubits at peak, unless the chain is scheduled to keep only 2 live intermediates.
- **Ancilla cost of FLT inversion at 60 free qubits.** 4 registers × 12 = 48 qubits nearly exhausts the workspace. Each extra 12-qubit register costs ≈ (912/900)^2 − 1 ≈ **2.7%** in R·Q^2·T. Prefer decoder formulations with few inversions, such as the DQI paper's direct-division / "Dialog" EEA, over inverting per step.
- **GCD/binary-GCD inversion is not competitive on Toffolis at n = 12.** Its constant-time loop runs ~2n iterations of controlled n-bit add/shift. This is a qualitative inference from the 2.3% ratio at n = 571; no small-n primary figure was found.

### Gaps
- No primary small-n (n ≤ 16) Toffoli/qubit counts for GCD inversion were found: Roetteler et al. 2017 and Häner et al. 2020 are prime-field, and Banegas Table 2 and Kim–Hong 2023 could not be fetched (TCHES and ePrint blocked). Garn & Kan 2025 ([arXiv:2503.02984](https://arxiv.org/abs/2503.02984), IEEE TQE) give binary-ECDLP counts only for crypto sizes, and their PDF was not read.
- Taguchi–Takayasu's exact Toffoli formula for the modified version was not extracted.

## 4. Fused multiply-accumulate, Toffoli-free uncomputation, and AND vs Toffoli counting

### Takeaway
Uncomputing a GF(2^n) product costs **zero Toffolis**. Measure the product register in the X basis. The leftover phase (−1)^(s·(a·b)) is a bilinear form in quantum a and b with classical s, so it is fixed by **CZ gates only**. This is the field-multiplier generalisation of Gidney's temporary logical-AND. A verifier that charges Toffolis (not T gates) charges nothing for this uncompute. Compute-side cost is unchanged: 51 per product.

### Cited Findings
- **Gidney 2018 temporary logical-AND.** It "uses four T gates to store the logical-AND of two qubits into an ancilla" and "zero T gates to later erase the ancilla". The erase is an X-basis measurement plus a classically controlled CZ. It improves the n-bit adder T-count from 8n + O(1) to 4n + O(1). — [Gidney, arXiv:1709.06648](https://arxiv.org/abs/1709.06648)
- **The DQI paper uses this for syndrome injection.** "Each error symbol is generated in a single b-qubit ancilla, added to the syndrome register, then uncomputed by X-basis measurement. The resulting phase kickback is corrected during reversible decoding." Whether a marked index is selected uses unary iteration at ~m·ℓ gates. — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)
- **AND vs Toffoli metrics differ across papers.** The AES S-box literature reports Toffoli counts, and notes that a Toffoli becomes an AND (4T, measurement-uncomputable) only when the target is a clean ancilla. Example: Chen et al. 2025 report S-box "c1" (|a>|0> -> |a>|S(a)>) at 20 qubits / 43 Toffoli. The in-place variant |a>|0> -> |S(a)>|0> costs 16 qubits / 92 Toffoli, roughly double, which is the price of in-place. — [arXiv:2503.06097](https://arxiv.org/html/2503.06097v1)
- **Toffoli-to-T conversion.** The DQI paper converts each Toffoli to 4 T gates. Its PCTOF gate is one Toffoli on XOR-parities of qubits. — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2); [arXiv:2511.20618 §VII.C](https://arxiv.org/abs/2511.20618)

### Inferences
- **Why the phase fixup is Clifford.** For c = a·b in GF(2^n), each output bit is a bilinear form a^T M_k b. Measuring c in X with outcome s leaves the phase (−1)^(Σ_k s_k a^T M_k b) = (−1)^(a^T (Σ s_k M_k) b). That is a product of CZ(a_i, b_j) over the 1-entries of the classical matrix Σ s_k M_k: **Clifford, 0 Toffoli**. At n = 12 it is at most 144 CZs, and typically 1/2 fire. This holds only while a and b are still present at uncompute time, as in Bennett-style garbage.
- **The fixup works the same when the product was accumulated into a nonzero register** (c ⊕ ab): the extra phase (−1)^(s·c) is a single-qubit Z layer.
- **"Per-shot mean Toffolis" in the Kaggle metric suggests measurement-conditioned branches are averaged.** Fixups that are themselves Toffoli-bearing count at their probability, for example a phase that is cubic because one factor was itself computed. Design fixups to be Clifford (bilinear) so they cost 0.
- **Toffoli vs AND counting.** If the verifier counts Toffoli gates, a Gidney AND counts as 1 Toffoli to compute and 0 to erase. Bennett uncompute (recompute and reverse) counts 2× the Toffolis. Every product that is garbage, rather than needed later, should be erased by measurement. The ~316k figure in the public circuit already uses "measurement-based uncomputation", so check whether it erases **every** intermediate product this way, and whether it uses 51- or 63-Toffoli multipliers.
- **Fused a·b + c is free.** It is the native form of the ancilla-free multipliers (§1). Chains like Horner evaluation, Σ a_i b_i or polynomial-times-scalar can accumulate straight into the target register without temporaries.

### Gaps
- The exact construction of Appendix C.3 (measurement-based uncomputation for GF(2) multiplication) in 2510.10967 was not visible in the extraction. The CZ-fixup argument above is my derivation, not a quote.
- Whether the Kaggle verifier counts PCTOF/multi-target Toffolis as 1 was not checked. It is outside this note's scope; check the competition's gate-set spec.

## 5. Trading ancilla for Toffolis at ~60 free qubits

### Takeaway
At n = 12, **ancillas do not lower the multiplier's Toffoli count**. The ancilla-using variants (Kepley–Steinwandt, Vandaele, Mastrovito T-depth-1) cut depth only. Ancillas pay off only at the algorithm level: holding a reusable value saves recomputing it. With each 12-qubit register costing ≈ 2.7% of R·Q^2·T at Q ≈ 900, a register is worth it only if it saves more than ≈ 2.7% of T (≈ 8.5k Toffolis at T = 316k, ≈ 167 multiplies at 51 each).

### Cited Findings
- **Ancilla-free and ancilla-using multipliers have the same Toffoli order.** Ancilla-free: van Hoof, Yosri et al. With ancilla: Kepley–Steinwandt O(n^log2 3) qubits; Vandaele O(n log n) qubits with linear depth. Both share O(n^log2 3) Toffoli, and in all cases ancillas reduce depth, not Toffoli count. — [Vandaele, arXiv:2501.16136](https://arxiv.org/html/2501.16136v1)
- **Yosri et al. treat large-ancilla constructions as out of scope** "due to the additional cost of ancilla". Their FLT division keeps or reduces the ancilla-register count (e.g., m = 1024: 18 → 14). — [arXiv:2511.20618](https://arxiv.org/abs/2511.20618)
- **The DQI paper's EEA reaches 2nb + O(log2 n) qubits at leading order.** With n·b = 840 that is ≈ 1680 + small, consistent with its 1885 logical qubits at (m, n, b) = (4095, 70, 12), with 5.72 × 10^6 Toffoli per shot. Other rows of Table 7 (b = 12, r = 2016): n = 60: 4.64M Toffoli / 1640 qubits; n = 80: 6.92M / 2125. The b = 10, n = 60 row is 2.76M Toffoli / 1364 qubits. — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)
- **Implicit vs explicit EEA trades multiplications.** Explicit Bézout tracking: ≈ 6n^2 QQ multiplies. Implicit "Dialog": ≈ 2n^2. Both run at ≈ 2nb qubits. Direct division at ≈ 4n^2 multiplies beats invert-then-multiply at ≈ 7n^2. — [arXiv:2510.10967v2](https://arxiv.org/html/2510.10967v2)

### Inferences
- **The 840-qubit syndrome register is exactly n·b with n = 70, b = 12**, the DQI paper's flagship instance. The public 900-qubit / ~316k-Toffoli circuit is therefore far below the paper's 1885 qubits / 5.72M Toffolis, presumably a smaller error count or a different decoder variant. The paper's EEA needs ~2nb qubits, so its structure cannot be copied into a 60-qubit workspace. The relevant redesigns are in-register EEA variants that overwrite the syndrome register.
- **Pricing table for a redesign at Q ≈ 900, T ≈ 316k** (cost ∝ Q^2·T):

  | Primitive | Toffoli | Ancilla qubits | Basis |
  |---|---|---|---|
  | QQ multiply, best known | 51 | 0 (needs 12-qubit zero/accumulator output) | author-reported |
  | QQ multiply, plain Karatsuba | 63 | 0 | derived |
  | QQ multiply, schoolbook | 144 | 0 | derived |
  | Uncompute a product by X-measurement | 0 | 0 (CZ fixup) | derived |
  | Classical-constant multiply, squaring, add | 0 | 0 (CNOT only, in place) | author-reported |
  | Inversion via Itoh–Tsujii, forward | ≈ 255 | ≈ 2–4 × 12 | derived |
  | Full division, Bennett | ≈ 460–560 | ≈ 2–4 × 12 | inferred |
  | Full division, with measurement uncompute | ≈ 300 | ≈ 2–4 × 12 | inferred |
  | 1 extra qubit | — | 1 | ≈ +0.22% cost |
  | 1 extra 12-qubit register | — | 12 | ≈ +2.7% cost ≈ 8.5k Toffolis ≈ 167 multiplies |

- **Highest-value moves, in order:**
  1. Swap any 63-Toffoli (or schoolbook) multiplier for the 51-Toffoli one: up to −19% (or more) T, at zero qubit cost.
  2. Erase every garbage product by measurement, not Bennett reversal: up to −50% on uncompute-heavy sections.
  3. Restructure so operands are classical wherever possible: 51 → 0 per multiply.
  4. Reduce the count of field inversions, which cost ~6 multiplies plus registers each. Prefer direct division or inversion-free (projective / "Dialog") EEA updates.

### Gaps
- The public Kaggle circuit's primitive mix (multiplies vs inversions, 51 vs 63 multiplier) was not inspected here, so the size of each saving cannot be quantified.
- No primary source was found for a GF(2^n) multiplier that uses k < n ancillas to get below the ancilla-free Toffoli count at n ≈ 12. None appears to exist in the literature surveyed (2015–2026).

## 5. Bilinear-complexity bounds at n = 12 (check of 2026-12-06)

The dqi frontier's multiplier uses **42 Toffolis**, below the DQI paper's 51. These bounds ask whether 39 (the gold line, at +0.079 per Toffoli over about 2,240 calls per shot) is excluded.

- **The best published upper bound is 42.** The survey's Table 2 ("Best known bounds on complexities for small fields") gives µ₂(12) ≤ 42, µ₄(6) ≤ 14 and µ₂(6) ≤ 15. — [Ballet et al., arXiv:1906.07456](https://arxiv.org/abs/1906.07456), *Russ. Math. Surveys* 76(1), 2021.
- **The only exact small values are µ₂(4) = 9 and µ₂(6) = 15** (the survey's Table 1). — [arXiv:1906.07456](https://arxiv.org/abs/1906.07456)
- **Recursive Chudnovsky constructions are worse at n = 12.** They give µ(U₂,₁₂) = 51 and µ(U₄,₆) = 14. — [Ballet, Bonnecaze and Pacifico, WCC 2022, Table 2](https://www.wcc2022.uni-rostock.de/storages/uni-rostock/Tagungen/WCC2022/Papers/WCC_2022_paper_65.pdf)
- **Wang's automated lower bounds stop short of this field.** [arXiv:2603.07280](https://arxiv.org/abs/2603.07280) covers polynomial products up to N = 8 over F₂: P6 ≥ 16 (best known 17), P8 ≥ 21 (best known 26). Field multiplication is listed as future work.

Derived (my arithmetic):

- **The three tower routes with proven factors all give 42 or more.**
  - GF(8)⁴: µ₈(4) · µ₂(3) = 7 × 6 = **42**. Both factors are optimal: 2n − 1 when n ≤ q/2 + 1, and µ₂(3) = 6.
  - GF(16)³: 5 × 9 = 45.
  - GF(64)²: 3 × 15 = 45.
- **The open route is GF(4)⁶.** It costs 3 · µ₄(6), and µ₄(6) ∈ [12, 14]. The lower bound holds because µ_q(n) = 2n − 1 only when n ≤ q/2 + 1; the upper bound is the survey's. **µ₄(6) = 13 gives 39**, the gold line, and 12 gives 36.
- **The direct lower bound is weak.** A rank-L bilinear algorithm for F₂¹² induces a binary [L, 12, ≥12] code, since multiplying by a nonzero a is invertible. Griesmer then gives L ≥ 31. A quantum circuit may use quadratic rather than bilinear products, which can only lower that bound.

**Verdict: nothing published rules out 39.** The concrete search target is a rank-13 bilinear algorithm for multiplication in F₄⁶ over F₄: a 6×6×6 tensor over GF(4), small enough for flip-graph or SAT search. The search has not been run.

### Search for µ₄(6) = 13 (launched 2026-12-06, 10:39 UTC)

[`scripts/gf_flipgraph.c`](../../scripts/gf_flipgraph.c) is a flip-graph random walk over GF(2) or GF(4); [`gf_tensor.py`](../../src/quantum_compilation/gf_tensor.py) builds the start schemes and checks results by the field axioms (commutative, associative, no zero divisors), so tower-basis schemes verify without a basis change.

- **Shared factors run out as the rank falls.** From the 36-term schoolbook, the walk stalled at 23–29 terms with only 1–2 flippable pairs left. Splitting a term as soon as no flip is available, under a rank ceiling of best + slack, fixed calibration: GF(2)⁶ reached the proven-optimal 15 on 2 of 2 seeds (2–6 s), and GF(4)⁵ the best-known 11 on 2 of 2 (12 s). Before the change, each managed 1 in 5 seeds per minute.
- **From the 3 × 5 = 15 tower start (GF(4³)², Karatsuba over the walker's own 5-product GF(4³) scheme), it reaches the best-known 14 in under a second** on 5 of 8 runs, and both 14s verify (42 Toffolis, the frontier). Schoolbook starts never got below 23 at this size.
- Running on 16 cores: slack 2, 4 and 8, a fresh seed every 10 minutes, saving only rank 13.

**After 6.9 days (2026-12-13, 07:36 UTC): no 13.** About 990 seeds per core, 16 cores and 10 minutes each (≈15,800 walks, ≈1.8 × 10¹⁴ flips at ~19 M/s/core), every one sitting at 14. Negative evidence only: a random walk not finding rank 13 does not show µ₄(6) = 14, and the walk never leaves the GF(4)-linear schemes.

### Search for 41 over GF(2) (launched 2026-12-13, 07:39 UTC)

A GF(4) scheme is a special case of a GF(2) one. [`Scheme.over_gf2`](../../src/quantum_compilation/gf_tensor.py) splits each GF(4) coordinate into its 1 and ω bits and each term into its three Karatsuba products, so the rank-14 GF(4)⁶ scheme becomes a rank-42 GF(2)¹² scheme (`gf_flipgraph.py binary`), verified as a field multiplication. A walk over GF(2) can reach schemes no GF(4) scheme expands to; 41 would beat the best published µ₂(12) ≤ 42. Eight cores moved from the GF(4) search (5 slack-4 and 3 slack-8 loops kept): slack 2, 2, 2, 4, 4, 4, 8, 8, from seed 2001, saving only rank 41 to `out_gf2/`.
