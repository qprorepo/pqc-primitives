# Word -> LaTeX (MDPI Encyclopedia, entry type): change log and author checks

## A. Needs your decision (scientific / data issues found in the source)
1. **Fig. 2(a)-(c), Fig. 3(b)-(c) and the F(k) numbers use a wrong sequence.**
   7^x mod 15 for x=12..15 is 1,7,4,13 (period 4). The manuscript shows 13,14,11,3 there.
   Reproduced: this is an int32-overflow artefact (7^12 > 2^31). The printed FFT values
   (F(0)=116, F(8)=38, ...) come from that wrong list; the correct FFT has F(0)=100 and peaks only at k=0,4,8,12.
   Kept as in the manuscript (marked `% CHECK` in main.tex); figures/numbers should be regenerated.
2. **Grover P(N) values (Fig. 1c: 0.9291 ... 0.9980)** are not reproducible from the stated formula
   sin^2((2k+1)theta/2). The standard sin^2((2k+1)theta) gives e.g. P(16)=0.9613. Kept; please re-check.
3. **Sec. 6.2.3:** "Q_physical = 2d^2-1 = 241" vs earlier 2(d^2-1) = 240 (d=11). Kept as written.
4. **Table 3 vs text:** SPHINCS+ has Q_A = 9.1e6 (largest), yet the text said LWE has the "highest" Q_A; wording softened to "high".
   Table 3 also lists a "signature size" for Kyber (a KEM) and McEliece (no signature), SPHINCS+ public key 1.0 KB, and
   SPHINCS+ signature 41 KB vs 8080 bytes in Fig. 5(e). McEliece (3488,2720): t = 64 (= (n-k)/m), not floor((n-k)/2) as in Table 2.
5. **Table 1** complexities (N^2.5, N^3, N^3.5 ...) and Pollard-rho entry have no derivation/citation.
6. **References to verify:** [32] (rock mechanics book) and [33]-[35] do not support the multivariate-crypto claim they are cited for;
   [41] (DSS is FIPS 186, not SP 800-32); [7] vs [20] duplicate title; [12]=[65] and [16]=[54] duplicates; many entries lack DOIs/pages/all authors ("et al.").
7. **Outdated status:** the text says NIST "is working on" standardization / Round 3 finalists. NIST has since published FIPS 203/204/205
   and selected HQC; the entry should be updated before submission.
8. Section 6 contains original simulations; Encyclopedia "Entry" is meant for review-type content. Option: switch to `article` (see top of main.tex).

## B. Corrections made (textbook-certain; please confirm)
- Eq. Grover: |psi0> = 1/sqrt(N) sum (was 1/N); oracle I - 2|w><w| (Algorithm 2 had |w> only);
  k ~ pi/(4 theta0) - 1/2 (was pi/4 theta0 - 1/2); complexity O(sqrt(N/M) n) (was O(N/M n));
  the incorrect derivation (old Eqs. 28-31, cos theta1 = cos theta0) replaced by DO|psi0> = sin(3theta0)|w> + cos(3theta0)|w_perp>.
- Sec. 6: P_Grover = sin^2((2j+1)theta), theta = arcsin(1/sqrt(N)) (was sin^2 2((2j+1)theta), arcsin(1/N)); Fig. 2(d) caption arcsin(1/sqrt 8); Fig. 3(a) 0.251 -> 0.25.
- "Shore's" -> Shor's; "qubits ... superposition of states, unlike classical bits" sentence fixed; resources scale polynomially in bit length of N (not N).
- HQC = Hamming Quasi-Cyclic (was "high-performance code"); GNFS, quantum counting and quantum bit commitment sentences corrected.
- Shor code logical |0_L> (not |psi>); Algorithm 1 step (iv) sign made consistent with QFT-dagger; step (v) garbled sentence rewritten; (ii) reduction step rewritten.
- McEliece decryption: decode to mS, then m=(mS)S^-1. Niederreiter rewritten (message = weight-t error vector; s^T = H' e^T; decrypt via S^-1, decode, P^-1).
  Goppa decoding: standard key equation sigma(x)S(x) = omega(x) mod g(x) (extended Euclid) replaced the garbled gcd statement.
  MPKC decryption variable names fixed (solve Q(x)=y, w=S^-1(x)); SVP_gamma / CVP_gamma given in standard form.
- Removed meaningless "C = D*K" equation and a duplicated state-set equation; duplicated order equation replaced by a cross-reference.
- Structure: the lattice material that appeared again inside the hash-based section was moved into Sec. 5.1.
- References: McEliece 1978 record repaired; [54] year/ID (2023/411) and [64] (NIST SP 800-208) fixed from the given URLs.

## C. Formatting / additions by me
- MDPI class (`encyclopedia,entry`), Definition written from your abstract (entry type has no abstract), title "...for the Post-Quantum Era".
- Back matter (author contributions, funding, data availability, acknowledgments, COI, entry link) are **placeholders to confirm**.
- Figures: each figure rebuilt as one 300-dpi composite with panel labels (a)-(j); Fig. 4 panel names taken from the plot titles.
- Abbreviation/symbol table moved to the back-matter `\abbreviations` block. Equations renumbered automatically.
- `Definitions/` is the Dec-2024 MDPI class from a public mirror: replace with the newest official template files before submitting.


---
# Revision pass (scientific correction layer, all changes in red)

**How to read it.** Every new or corrected item is red (`\rev{}`, `redblock`, `{\color{red}...}` in equations and algorithm floats). Remove the red layer by redefining `\rev` and `redblock` in the preamble.

## Corrected scientific errors (examples)
- BB84 equations were meaningless; rewritten (states, QBER, key rate 1-2h(Q), GLLP, finite-key bound).
- Grover cost is O(sqrt N) *queries*, not "time"; success probability is sin^2((2k+1)theta), not sin^2((2k+1)theta/2). All Figure 1/3 numbers recomputed.
- Shor: period-finding analysis (Fejer kernel, continued fractions, success >= 4/(pi^2 r) * phi(r)/r) added; Fig 2 peaks are k = 4, 8, 12 (not 3, 7, 11); y(12..15) = 1, 7, 4, 13.
- Lattice: SVP/LWE/q-ary equations fixed; NTRU h = p f_q g; core-SVP 0.292 beta (classical) / 0.265 beta (quantum); ML-KEM and ML-DSA formulas and sizes.
- Hash-based: collision "probability" equation, WOTS (w-1 chain), WOTS+ checksum, XMSS is *stateful*, SPHINCS+ is stateless; Lamport signature formula (it revealed hashes instead of secrets).
- Code-based: Goppa t = (n-k)/m (not (n-k)/2), Patterson decoding, Prange / Lee-Brickell ISD; the permutation matrix in the example had an all-zero row.
- Multivariate: HFE central map, UOV, degree of regularity and F4/F5 cost; Rainbow break noted.
- Results: Tables 1-5 contained unsupported numbers (e.g. O(N^2.5), "2^0.46 n", 4096 qubits for McEliece, energy E = (h/dt) N, cooling efficiency 0.7) and were replaced by sourced values or removed. Margolus-Levitin bound, Carnot cooling cost, Mosca inequality, hybrid KEM combiner and a depth-limited Grover bound were added.
- Figures 1, 2, 3, 5 regenerated where the plotted data was wrong (Grover curve, DFT of 7^x mod 15, coded BER below uncoded, MQ cost via degree of regularity, signature sizes). Originals are in `Figures_original/`.

## New algorithms (professional algpseudocode, red)
Alg. 1 Shor, 2 Grover, 3 BB84, 4 ML-KEM (K-PKE + FO), 5 Fiat-Shamir with aborts (ML-DSA), 6 WOTS+, 7 XMSS, 8 Niederreiter/McEliece KEM, 9 Prange / Lee-Brickell ISD, 10 UOV, 11 hybrid KEM. Circuits drawn with quantikz (QFT, Grover).

## Things the author MUST verify
1. **New references r87-r147** were written from memory. Check volume, pages and DOIs before submission.
2. NIST status: FIPS 203/204/205 are final (Aug 2024); FN-DSA (FIPS 206) and HQC were stated as "still being finalized at the time of writing". Confirm on the NIST site.
3. Resource-estimate numbers (Gidney-Ekera 2021, Gidney 2025, Roetteler 2017, Grassl 2016, Beauregard 2003) are quoted from those papers; check them.
4. Table 3 sizes (ML-KEM-768, ML-DSA-44, SLH-DSA-128s, Classic McEliece 348864) come from the FIPS / specification documents.
5. Compile note: the build in this session used a tiny stand-in for `soul.sty` (missing in the container only). Your real TeX installation has the real package; the stand-in is **not** part of the delivery.
6. Panel (a) of Fig. 5 is an illustrative scaling plot, not measured data.

---
# Second revision pass: added circuit-level and algorithmic complexity (all new text in red, same \rev{}/redblock convention)

## New quantum circuits (quantikz), all newly added, none existed before
1. **Figure (QPE circuit, Section 4.1 Shor):** gate-level quantum phase estimation / order-finding circuit, 4 control qubits, each gating a controlled modular multiplication $U_{a^{2^j}}$, followed by QFT$_{16}^\dagger$. Makes Algorithm 1's abstract `QuantumOrder` subroutine concrete.
2. **Figure (Shor $[[9,1,3]]$ code encoder, Section 3 "Quantum Computing Principles"):** full 9-qubit encoding circuit (2 outer CNOTs + 3 Hadamards + 6 inner CNOTs), tied explicitly to the stabilizer generators of Eq. (shorstab).
3. **Figure (quantum counting circuit, Section 4.2 Grover):** phase estimation of the Grover iterate $G$ itself (controlled $G, G^2, G^4$ + QFT$_8^\dagger$), realizing Eq. (counting) as an actual circuit rather than just a formula.
4. **Figure (BB84 single-round circuit, Section 4.3):** Alice's $X^{a_i}\to H^{b_i}$ state preparation through the channel to Bob's $H^{b_i'}\to$ measurement.

## New algorithm
- **Algorithm 2 (new):** circuit-level compilation of the controlled modular-multiplication box used inside the Shor order-finding ladder (Beauregard-style QFT-adder construction: `CMultModN` / `CCModAdd`), explicitly tracing the gate count to $O(n_N^3)$ Toffolis, consistent with the Gidney–Ekerå resource formula already in the text (Eq. shorres). All subsequent algorithm numbers shifted by one (old Algorithm 2 "Grover's quantum search" is now Algorithm 3, etc. — check all `\ref{alg:...}` resolve correctly, confirmed by a clean two-pass pdflatex compile with zero undefined references).

## Prose changes (textbook/chapter-style phrasing removed)
Four section-opening sentences that read as pedagogical chapter introductions ("This section surveys...", "This section explores...", "This section presents...") were rewritten as research-synthesis statements that name the specific equations, figures, and tables the section develops, consistent with an Encyclopedia-entry / research-article register rather than a textbook chapter.

## Verification performed in this pass
- Two-pass `pdflatex` compile: 0 errors, 0 undefined references, 65 pages.
- Every new figure individually rendered to PNG and visually inspected for correct gate placement, legible labels, and no overlapping/clipped text (two quantikz syntax bugs found and fixed in this process: an `\lstick[3]` row-span mismatch in the counting-circuit bundle wire, and overlapping `\rstick`/gate labels in an earlier BB84 draft).
- No existing (black) text, equations, or algorithms were altered — all additions are new red content inserted at clearly marked points.

---
# Third revision pass: complex gate-level quantum circuits (all new text/figures in red)

New file `main_with_new_circuits.tex` (= main_with_new_figures.tex + `\input{circuits/...}` at four places, new bib items r148-r156). Compile: `pdflatex main_with_new_circuits.tex` twice (needs quantikz, already used).
Every circuit is generated from ONE gate list (`sim_code/qc.py`) that is simulated, counted and typeset, so figure = verified circuit. Rebuild: `cd sim_code && python3 build_circuits.py && cd .. && python3 sim_code/splice.py`. Results: `circuits/verification_report.json`; Table `tab:nc_circuits`.

| Figure | Circuit | Verified by |
|---|---|---|
| nc_adder | Cuccaro 4-bit adder (10 qubits), Toffoli in Clifford+T | all 512 inputs; unitary = CCX |
| nc_shor15 | compiled Shor order finding N=15, a=7 (8 qubits) | P(y)=1/4 for y=0,4,8,12 |
| nc_beau | Beauregard doubly-controlled modular adder in Fourier basis | 1800 cases, boxes and primitive gates |
| nc_mult | controlled in-place modular multiplier (11 qubits) | 30 cases |
| nc_dlp | Shor discrete log in Z_17^*, g=3, s=11 (13 qubits) | 16 outcomes, v=11u mod 16 |
| nc_gkey | Grover key search, 2-round GF(16)-inversion SPN (16 qubits, 472 gates) | P(k*)=0.9613 = theory |
| nc_gmq | Grover on a 5-variable quadratic F2 system (10 qubits, 357 gates) | P=0.99918 = theory |
| nc_steane | Steane [[7,1,3]] encoder + Steane-type EC (21 qubits) | stim: all 21 single errors located |
| nc_surface | rotated d=3 surface code syndrome round (17 qubits) | stim: deterministic detectors, circuit distance 3 |
| nc_chsh | E91 CHSH round (+Eve), 3-party GHZ/Mermin | S=2.828, Eve S=1.414, Mermin=4 |

## Author must verify
1. New references r148-r156 were written from memory: check volumes, pages, DOIs.
2. Claims tied to literature (not to simulation): "few thousand qubits, ~2^64 iterations" for AES-128 Grover [r147]; "O(n^3 log n) Toffoli for ECDLP"; hook-error ordering [r155].
3. Toy instances (4-bit cipher, 5-variable MQ, Z_17^*) show structure and scaling only; they are not security statements.
4. `soul.sty` stand-in used only for local compile is NOT included.
