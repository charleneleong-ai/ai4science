# Reed-Solomon decoding algorithms for a reversible, data-oblivious DQI decoder (t ~ 35, GF(2^12), m = 4095)

Notation: q = 4096, b = 12 bits per field element, m = q - 1 = 4095 positions, 2t = 70 syndromes
(840 qubits), t = 35. "QQ" = quantum x quantum field multiplication (needs Toffolis); "QC" =
quantum x classical-constant multiplication (in GF(2^b) a GF(2)-linear map, so CNOT-only, zero
Toffolis). Cost metric is R * Q^2 * T, so Clifford work is free and qubits are squared.

Scope note: of the ~20 sources tried, three primary sources were read in full text: the DQI paper
(arXiv:2408.08292 §16), Khattar et al. (arXiv:2510.10967 v2) and Sarwate-Yan (arXiv:0906.3778).
The McBits CHES 2013 PDF and ePrint 2015/610 returned HTTP 403, and the Sarwate-Shanbhag 2001 PDF
came back empty, so their operation counts appear below only as recalled or derived values, marked
as such. Every count I derived myself sits under **Inferences**.

## Q0. What does the DQI task actually require the decoder to output?

### Takeaway
DQI does not need the error vector written out. It needs one phase,
(-1)^{sum_j popcount(e_j AND M_j)}, where each e_j is a **full 12-bit GF(2^12) error value**, not
a bit. So the decoder must locate the errors and also capture their values, in some form. Forney,
or something equivalent, cannot be skipped. But the phase is GF(2)-linear in each e_j, which
leaves room to avoid an explicit per-position division.

### Cited Findings
- The dqi contract is a reversible decoder for RS(4095, 4025) over GF(2^12). Its inputs are the syndromes `S0..S69` and a classical record M in `E0..E4094`. It must restore the syndromes and apply the phase (-1)^{sum_j popcount(e_j ∧ M_j)}. It is tested on 102,400 shots, failures are allowed but raise cost via R(eps+), and the cost is R x Q^2 x T — [competition data description (local capture)](../2026-10-31-vqcc-landscape/official-page-data-description.md)
- In optimized DQI, the error pattern is erased early by measurement-based uncomputation, leaving a ±1 sign. The circuit must recover that sign from the syndromes, cancel it, and clean all workspace. A decoder that is not perfect is acceptable — [competition domain context (local capture)](../2026-10-31-vqcc-landscape/official-page-domain-context.md)
- Khattar et al.'s decoder pipeline is: key equation sigma(z)S(z) ≡ Omega(z) mod z^{2l} via EEA, then Chien search, then Forney e_j = -Omega(gamma_j^{-1})/sigma'(gamma_j^{-1}). The decoded e_j are used to fix the phase (-1)^{c_i·e_i} — [Khattar et al., arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)
- The DQI paper's Algorithm 1 outputs the full error-value list e = [e_1..e_N]. Forney costs "O(N log N) multiplications and O(N) divisions" — [Jordan et al., arXiv:2408.08292 §16](https://arxiv.org/abs/2408.08292)

### Inferences
- popcount(e ∧ M) mod 2 is a GF(2)-linear functional of e ∈ GF(2^12). Every such functional is x -> Tr(mu x) for a unique mu ∈ GF(2^12) (trace-form duality). So the phase is (-1)^{Tr(sum_j mu_j e_j)}, with mu_j computed classically from M_j. Once a position's error value is held in a register as some quantum value P, the sign is a CNOT parity over the bits of P selected by the classical M_j, followed by a CZ with the root flag. That is Clifford, with **0 Toffolis per position beyond the root test**.
- The problem therefore reduces to: (i) a root flag per position, and (ii) the error value at flagged positions, obtained without a QQ division at each of the 4095 positions.
- A linear-algebra shortcut fails. sum_k mu(X_k) e_k = sum_i r_i S_i, where r(x) = mu(x) mod Lambda_rev(x) and mu is the degree-<4095 interpolant of j -> mu_j. Reducing a classical degree-4094 polynomial modulo a quantum degree-t polynomial costs about (m - 2t)·t ≈ 4025·35 ≈ 141k QQ multiplications. The same cost arises from extending the syndrome sequence to all 4095 terms (Blahut transform decoding) and applying the inverse DFT, which is classical and free. Both are far worse than Chien plus Forney.
- **Proposed trick (unverified in the literature I found):** compute once the "error-value interpolant" P(x) = Omega(x)·(Lambda'(x))^{-1} mod Lambda(x), of degree < t. A modular inverse of a degree-<t polynomial mod Lambda via a constant-schedule EEA costs about 2t² QQ, and the product plus reduction about 2t² QQ, so ~4t² ≈ 4.9k QQ in total. After that, the Chien sweep evaluates P(x_j) and Lambda(x_j) with QC-only in-place register updates. The per-position work is then just the zero test plus a Clifford parity/CZ. This trades about 4095 per-position inversions (each about 5-6 QQ by Itoh-Tsujii, so roughly 24k QQ) for about 4.9k QQ done once.

### Gaps
- I could not see how the public ~316k-Toffoli circuits compute error values, so I cannot confirm whether they already use something like the interpolant trick above.

## Q1. Key-equation solvers: multiplications, iterations, state, constant-schedule?

### Takeaway
Fixed-schedule, inversionless solvers exist and are standard in hardware: Reed-Shih iBM,
Sarwate-Shanbhag RiBM/riBM, and Sarwate-Yan's modified EEA, which provably uses exactly 2t
iterations and is the same circuit as RiBM. All run 2t = 70 iterations of roughly 4t-6t
multiplications each, about 6t²-12t² ≈ 7k-15k QQ multiplications for t = 35. In a reversible
circuit the binding constraints are the data-dependent swap/mux, which costs b Toffolis per
swapped coefficient, and the garbage each non-invertible update produces. Raw multiplication count
matters less. Half-GCD gives no win at t = 35.

### Cited Findings
- Most EEA decoders run a variable number of iterations (≤ 2t). Berlekamp-Massey decoders "also use exactly 2t iterations". Sarwate-Yan give a modified EEA that "uses a fixed number of iterations" (exactly 2t) with "no degree computation or comparison to a threshold" — [Sarwate & Yan, arXiv:0906.3778](https://arxiv.org/abs/0906.3778)
- One hardware implementation of the Sarwate-Yan modified EEA is the same circuit as RiBM, with polynomials entering in the opposite coefficient order — [Sarwate & Yan, arXiv:0906.3778](https://arxiv.org/abs/0906.3778)
- Algorithm I* has state U, V (length ~2t+1), W, X (locator side), a counter delta and a SWAP bit. The per-iteration update is SWAP = (V_{2t-1} ≠ 0) ∧ (delta < 0); V ← U_{2t}·zV − V_{2t-1}·U; X ← U_{2t}·zX − V_{2t-1}·W; then (U, W, delta) ← (zV, zX, −delta−1) if SWAP, else (U, W, delta−1). With ν ≤ t errors it outputs z^{2t−ν}Λ and z^{2t−ν}Ω up to a scalar, which give the same locations and values — [Sarwate & Yan, arXiv:0906.3778](https://arxiv.org/abs/0906.3778)
- Reformulated BM (riBM/RiBM) and all EEA solvers need the modified syndrome only for errors-and-erasures decoding. That case does not apply here because the task is errors-only — [Sarwate & Yan, arXiv:0906.3778](https://arxiv.org/abs/0906.3778)
- Sarwate & Shanbhag present high-speed VLSI BM architectures and identify the key-equation solver as the throughput bottleneck — [Sarwate & Shanbhag, IEEE TVLSI 9(5) 2001 (bibliographic record via search)](https://scispace.com/pdf/high-speed-architectures-for-reed-solomon-decoders-mzjp55rmuo.pdf)
- The DQI paper's reversible BM (Algorithm 2) uses O(n·l) QQ multiplications. It stores s (n elements), C and B (l elements each), the discrepancy history d (n elements) and v (n bits), for 2(n+l)·⌈log2 q⌉ + n + log2 l qubits. Each iteration does ≤ l+1 QQ multiplications for the discrepancy, 2·(l+1) in-place QQ multiplications for scaling B by r and r^{-1}, controlled add/subtract of ≤ l+1 elements, and **one inversion per iteration** — [Jordan et al., arXiv:2408.08292, Alg. 2](https://arxiv.org/abs/2408.08292)
- Qualtran costs for that reversible BM over prime fields: (n, l, bits) = (64, 32, 8) gives 4.6M Toffolis and 1,912 qubits; (128, 64, 9) gives 21.5M Toffolis and 4,101 qubits — [Jordan et al., arXiv:2408.08292, Table 3](https://arxiv.org/abs/2408.08292)
- Khattar et al.'s reversible EEA, leading order: explicit Bézout coefficients need about 6n² QQ (Thm II.10); implicit "Dialog" access needs about 2n² QQ. Whole decoder, explicit: 3n² QQ + mn QC + (m + 6n) inverses. Implicit: 2mn + n² QQ + mn/2 QC + (m + n) inverses. For binary fields "the explicit access approach is substantially cheaper". The in-place architecture uses 2nb qubits. Here n = 70 = 2t is the OPI dimension — [Khattar et al., arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)
- Khattar et al.'s instance: GF(2^12), m = 4095, n = 70, l ≈ n/2, costing 5.72M Toffolis and 1,885 logical qubits per shot. GF(2^b) QQ multiplication uses Karatsuba at O(b^{log2 3}) Toffolis with no ancilla. An inversion costs O(log2 b) QQ multiplications — [Khattar et al., arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)
- Constant-time HQC implementations moved from BM to a constant-time EEA for the RS key equation, with additive FFT for root finding — [ePrint 2026/739](https://eprint.iacr.org/2026/739); [Chen et al., addfftHQC (TCHES 2026)](https://troll.iis.sinica.edu.tw/by-publ/recent/addfftHQC.pdf)

### Inferences
Multiplication counts below are derived from the cited update rules with t = 35:

| Solver | Iterations | QQ mult / iter | Total QQ (t=35) | Inversions | Field elements held | Constant schedule? |
|---|---|---|---|---|---|---|
| BM with inversion (DQI-paper Alg. 2) | 2t | ~3(t+1) | ~6t² ≈ 7.6k | 2t (≈5-6 QQ each in GF(2^12) by Itoh-Tsujii) → +~0.8k | 2t (s) + 2(t+1) (C,B) + 2t (d history) ≈ 6t | Yes, with controlled ops; the d history is garbage |
| Inversionless BM (Reed-Shih iBM: C ← γC − δ·xB, γ ← δ on length change) | 2t | discrepancy t+1 + update 2(t+1) ≈ 3t | ~6t² ≈ 7.4k | 0 | 2t + 2(t+1) + 2 scalars | Yes |
| RiBM (Sarwate-Shanbhag) | 2t | recalled as 3t+1 PEs × 2 mult = 6t+2 (not re-verified) | ~12t² ≈ 14.8k | 0 | 2·(3t+1) ≈ 6t (δ and θ arrays) | Yes, by design; Ω comes out free |
| Modified EEA (Sarwate-Yan Alg. I*) | exactly 2t | 2·len(V) + 2·len(X) ≈ 2(2t+1) + 2(t+1) ≈ 6t | ~12t² ≈ 14.8k | 0 | U, V, W, X ≈ 2·(2t+1) + 2·(t+1) ≈ 6t | Yes: fixed 2t, no degree compare, outputs Λ and Ω |
| Khattar EEA, explicit | n = 2t | — | 3n² = 12t² ≈ 14.7k (decoder total) | m + 6n | 2nb qubits (2× the syndrome register) | Yes |
| Half-GCD | O(log t) levels | — | O(M(t) log t); no gain at t = 35, constants dominate | needs inversions or pseudo-division | larger | Recursion depth is data-dependent; poor fit |

- **Oblivious overhead the multiplication count hides.** Every solver has a data-dependent branch: BM's "length change" or the EEA SWAP. Reversibly that becomes a controlled swap/mux of whole polynomials, at b Toffolis per swapped b-bit element. For Alg. I* that is (len(U,V) + len(W,X))·b ≈ (2t+1 + t+1)·12 ≈ 1.3k Toffolis per iteration, about 89k over 70 iterations. At roughly 50 Toffolis per GF(2^12) QQ multiplication, that is comparable to 1.8k QQ multiplications. Schemes that **shift a classical pointer instead of swapping** avoid this. Since δ is data-dependent, one would need a fixed-structure formulation, or swap only the pointer bits (log t qubits) and implement multiplexed reads, which costs QROM-like Toffolis.
- **Garbage / reversibility.** The update C ← γC − δ·xB, or V ← U_{2t}zV − V_{2t-1}U, discards the scalars (δ, γ, or the leading coefficients) and the swap bit. Inverting a step needs them. That is 2t·(b+1) ≈ 910 qubits of garbage if they are kept, which is why the DQI-paper BM stores the full d history (2t elements) and Khattar's in-place EEA uses 2nb qubits. With a budget of ~60 ancillas (5 field elements), the only workable route is **in place**: the scalar produced by each step must be written into the coefficient slot that step zeroes. Each EEA step zeroes the leading coefficient of V by construction, which is exactly Khattar's "Dialog" idea. The modified EEA / RiBM is the most natural host because a known coefficient vanishes at every step. BM's discrepancy has no vacated slot to go into.
- Information-theoretic check: weight-≤35 error patterns number about C(4095,35)·4095^35, roughly 2^{290+420} ≈ 2^{710}, fewer than the 2^{840} syndromes. An in-place bijection between the syndromes and (Λ, Ω, scalars) is therefore not ruled out by counting.
- **Uncompute.** With measurement-based uncomputation (MBU), the uncompute half is about half the Toffolis of compute, not equal to it. That matches a forum report that in public DQI decoders the uncompute is "roughly half of the mean Toffoli count" ([local notes](../2026-11-12-vqcc-frontier-delta/notes.md)). Total ≈ 2× forward.
- **Ranking for this task.** Inversionless BM (iBM) has the lowest raw QQ count, about 6t², but the worst garbage profile. The modified EEA / RiBM uses about 2× the QQ but is in-place-friendly and constant-schedule. The DQI-paper BM, with an inversion per iteration and a d-history register, is dominated by both.

### Gaps
- I could not fetch the Sarwate-Shanbhag paper text, so the 3t+1 PE / 6t+2 multiplier figures for RiBM and the ePIBMA PE count are from memory, not verified.
- No primary Toffoli count for GF(2^12) QQ multiplication was retrieved, only the asymptotic O(b^{1.585}). The "≈50 Toffolis" used above is my estimate: Karatsuba 3·M(6), with M(6) ≈ 17. Van Hoof's sub-quadratic GF(2^n) multiplier paper is the likely primary source and was not fetched.
- No reversible-specific analysis of Welch-Berlekamp or Gao's decoder was found. Both take the received word (length m), not syndromes, so they need degree-m polynomials or 4095-element registers. That makes them unsuitable under an 840-qubit syndrome input and a ~60-ancilla budget (inference).

## Q2. Root finding / error location: Chien vs additive FFT vs Berlekamp trace algorithm

### Takeaway
In the Toffoli metric, Chien search is **not** the bottleneck. With Λ held explicitly, each step
multiplies the coefficient registers by classical constants α^k, which is CNOT-only and in place.
The only Toffolis are the per-position zero test, about 11 per position, so roughly 45k for 4095
positions, and that roughly halves with MBU uncompute. An additive FFT (Gao-Mateer, as in
McBits) also uses only QC multiplications, but needs about 4096 field elements (~49k qubits) of
workspace, so it loses badly under Q². The Berlekamp trace algorithm needs gcds with
data-dependent degrees, which is a poor oblivious fit.

### Cited Findings
- In GF(2^b), QC multiplication "can be implemented very efficiently using only Clifford gates (a sequence of CNOTs)", and the explicit-model Chien search "uses only Clifford gates". Each evaluation uses n QC multiplications (explicit) or 2n QQ + n/2 QC (implicit) — [Khattar et al., arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)
- The DQI paper's Algorithm 1 evaluates σ at all N roots of unity with an NTT, at O(N log N) multiplications — [Jordan et al., arXiv:2408.08292](https://arxiv.org/abs/2408.08292)
- McBits' decoder is built on an additive FFT for root computation and a transposed additive FFT for syndrome computation, with a sorting network for constant time. Throughput is 60,493 cycles per decryption at 2^128 security, bitsliced 256-way — [McBits, CHES 2013 (via search snippet; PDF 403)](https://www.iacr.org/archive/ches2013/80860180/80860180.pdf)
- The additive FFT in characteristic 2 goes back to Wang-Zhu 1988 and Cantor 1989, with Gao-Mateer 2010 "much better" — [CHES 2013 McBits slides (search snippet)](https://www.iacr.org/workshops/ches/ches2013/presentations/CHES2013_Session5_2.pdf)
- Gao-Mateer complexity is O(n lg n lg lg n) when d is a power of two. Cantor's is O(n lg^{log2 3} n). Basis conversion costs O(n lg n lg lg n) additions. The Frobenius additive FFT gives further savings — [Li et al., "Frobenius Additive FFT", arXiv:1802.03932](https://arxiv.org/abs/1802.03932)
- HQC constant-time implementations use a (Frobenius) additive FFT for RS root finding — [ePrint 2026/739](https://eprint.iacr.org/2026/739); [arXiv:2610.11107](https://arxiv.org/abs/2610.11107)

### Inferences
- **Chien, in place.** Hold Λ_k in t registers. At step j, set Λ_k ← α^k·Λ_k (QC, CNOT-only). Then the accumulator = XOR of all Λ_k (CNOTs) and the flag = [acc == 0] (an 11-Toffoli AND tree on 12 bits, with MBU uncompute nearly free). The extra workspace is the accumulator plus the AND tree, about 12 + 11 qubits, which fits the ~60-ancilla budget. Toffoli cost ≈ 11·m ≈ 45k (+ uncompute, which is cheap with MBU). Ω and P (the Q0 interpolant) ride along in the same sweep at zero Toffoli cost.
- Λ'(x) in characteristic 2 is the odd-index part of Λ divided by x, so its evaluation is also free from the same registers. Forney's inputs therefore cost nothing; only the division costs.
- **Additive FFT.** All its multiplications are by classical twiddles (QC, free), but it needs O(2^m) field-element outputs live at once, and the cost is quadratic in Q. It is useful only for saving CNOTs, which are free here. **Reject** for this task.
- **Berlekamp trace algorithm / affine (linearized) methods.** These split Λ via gcd(Λ, Tr(βx)) recursively, which needs data-dependent-degree gcds (each an EEA, ~O(t²) QQ) at about log2 q levels. Even a fixed-schedule version would cost about b·O(t²) ≈ 12·t² ≈ 15k+ QQ ≈ 700k+ Toffolis, versus about 45k for Chien. **Reject.**
- **Skipping explicit location** is not possible: the phase needs per-position values (Q0). But location never has to be "output". The flag is used in place for a CZ and then uncomputed.
- **Cheaper zero test.** A 12-input OR costs 11 ANDs. A multi-controlled phase can sometimes fold into the phase gadget (the CZ between flag and parity becomes a controlled phase conditioned on all-zero bits). With MBU-style phase tricks this may cost fewer Toffolis than computing and uncomputing a flag. This is unverified.

### Gaps
- McBits and McBits Revisited (ePrint 2015/610) returned HTTP 403, so no exact additive-FFT multiplication counts for m = 12/13 and t ≈ 40-120 were retrieved.
- No source analyses Chien search under a Toffoli-only cost model besides Khattar's "Clifford only" statement.

## Q3. Constant-time decoders from post-quantum crypto

### Takeaway
Post-quantum crypto has built the exact data-oblivious toolkit: constant-time BM/EEA with exactly
2t iterations, additive-FFT root finding, and sorting networks. Its cost model, bitsliced CPU
instructions, counts every XOR. Ours counts only ANDs and squares the workspace. So the
transferable pieces are the **fixed-2t-iteration key-equation solvers**, while additive FFT and
sorting networks do not transfer. Binary Goppa (McEliece) needs no error values. RS in HQC does,
and HQC moved to a constant-time EEA.

### Cited Findings
- McBits: additive FFT root finding, transposed additive FFT syndromes, sorting network against cache timing, 60,493 cycles per decryption — [McBits, CHES 2013](https://www.iacr.org/archive/ches2013/80860180/80860180.pdf)
- HQC on Cortex-M4 replaces BM with a constant-time EEA-based RS decoder and uses a Frobenius additive FFT plus CRT — [ePrint 2026/739](https://eprint.iacr.org/2026/739); [addfftHQCm4](https://troll.iis.sinica.edu.tw/by-publ/recent/addfftHQCm4.pdf)
- TCHES 2026 "Accelerating HQC with Additive FFT" adds time-constant RS/RM encode and decode (code at ChunTaoPengim/HQC_with_addFFT_tches2026) — [addfftHQC](https://troll.iis.sinica.edu.tw/by-publ/recent/addfftHQC.pdf)
- An x86 HQC decoder (GFNI) still uses a BM update for the locator and notes that prior work uses additive-FFT root finding — [arXiv:2610.11107](https://arxiv.org/abs/2610.11107)

### Inferences
- The HQC move from BM to EEA is weak independent evidence that a constant-schedule EEA is the more natural oblivious form. It agrees with Sarwate-Yan's fixed-2t modified EEA.
- In binary Goppa decoding (McBits), error values are trivially 1, so there is no Forney. That is why McBits' pipeline has no division stage, and those operation counts understate an RS decoder.

### Gaps
- The full texts of the HQC papers were not opened. Per-step cycle or multiplication breakdowns for their constant-time EEA are not recorded here.

## Q4. Forney / error values: needed? And which pipeline could beat BM + Chien?

### Takeaway
Error values are needed (12-bit e_j enter the phase), but **per-position division is not**. Two
changes are the realistic levers. First, an in-place, fixed-2t modified EEA or RiBM-style solver
that writes each step's scalar into the vacated top coefficient, keeping ancillas small. Second,
replacing 4095 Forney divisions with one error-value interpolant P = Ω·(Λ')^{-1} mod Λ, so the
Chien sweep is entirely Clifford except the zero tests. Chien itself is already cheap in Toffolis.

### Cited Findings
- Forney requires evaluating Ω and σ' plus a division per position. Khattar's explicit pipeline counts m + 6n inverses, about 4095 + 420 — [Khattar et al., arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)
- The DQI paper's Algorithm 1 Forney step uses O(N) divisions — [Jordan et al., arXiv:2408.08292](https://arxiv.org/abs/2408.08292)
- An inversion in GF(2^b) costs O(log2 b) QQ multiplications — [Khattar et al., arXiv:2510.10967](https://arxiv.org/html/2510.10967v2)
- Public dqi decoders' mean Toffolis per shot are around 398k-400k for one public author (Yoyobar). Uncompute is "roughly half" of the mean (forum, author-reported) — [local notes](../2026-11-12-vqcc-frontier-delta/notes.md)

### Inferences
Rough budget for one candidate pipeline, assuming ~50 Toffolis per QQ (my estimate, see Gaps):

| Stage | QQ multiplications | Toffolis (forward) |
|---|---|---|
| Key equation, iBM (6t²) / mod-EEA (12t²) | 7.4k / 14.8k | 370k / 740k |
| Controlled swaps, mod-EEA | — | ~89k |
| Error-value interpolant P = Ω·Λ'^{-1} mod Λ (~4t²) | ~4.9k | ~245k |
| Chien sweep (Λ, P in place, QC only) + zero tests | 0 | ~45k |
| Per-position phase (parity + CZ) | 0 | 0 |
| Forney per position instead of P (≈6 QQ × 4095) | ~24.6k | ~1.2M |

- The naive forward totals (≥ 650k) exceed the public ~316k-400k mean. So either the public circuits use a much cheaper multiplier, fewer multiplications per iteration (exploiting zero/known coefficients: Λ grows from degree 0, so the average active length in iteration i is about min(i, t), which halves the BM count to about 3t²), or truncated decoding with failures priced into R. Applying the "active length" trimming to every stage is a free ~2× that a fixed-schedule circuit can still exploit, because the trimming depends only on i, not on data.
- Pipelines that could beat BM + Chien + Forney: (1) an in-place fixed-schedule EEA/RiBM with active-length trimming (smaller Q, about half the QQ); (2) Chien with an interpolant instead of Forney (removes about 4095 inversions); (3) a fused sweep where Λ, Ω/P and the parity all update in the same CNOT-only step. Additive FFT, the Berlekamp trace algorithm, half-GCD, Gao and Welch-Berlekamp are not expected to help at t = 35 under R·Q²·T.
- Truncating to t' < 35 (shots average ~31 errors) trades QQ (∝ t'²) against failure rate through R(eps+). The tail of the error-weight distribution sets that trade-off, and it should be swept empirically.

### Gaps
- No primary source gives the "error-value interpolant mod Λ" trick for reversible or constant-time decoding. It is my derivation and should be checked numerically before relying on it.
- The breakdown of the public ~316k Toffolis per stage is unknown. Inspecting the public `.kmx` circuits would settle which stages dominate.
- Exact Toffoli counts for in-place GF(2^12) QQ multiplication (Van Hoof 2019 style, or Khattar's Karatsuba) were not retrieved.
