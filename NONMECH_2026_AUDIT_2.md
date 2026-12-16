# Independent adversarial audit 2 — reopening literature scans and expert review package

**Date:** 16 December 2026  
**Files audited:** `REOPENING_INPUTS_A_B_LITERATURE.md`, `REOPENING_INPUTS_C_D_LITERATURE.md`, `EXTERNAL_EXPERT_REVIEW_PACKAGE.md`, `RESEARCH_LOG.md` §223/226/227.  
**Method:** workspace cross-check against the underlying reports/audits, plus primary-source spot checks on 16 Dec 2026 where accessible (arXiv, IACR ePrint, publisher/DOI pages, GitHub/Hexagon/ECCC pages). No existing file modified; **only this file created**. No new mechanism experiment or ECDLP claim.

---

## 0. Verdict

- **Input A conclusion “no credible concrete lead now” survives, but `REOPENING_INPUTS_A_B_LITERATURE.md` contains one material factual error that must be fixed.** §1.4, its source table, and the conclusion table wrongly state that canonical lifts have no polylog evaluation and cost at least `p^{1/2}`. Robert (2022, ePrint 2022/1704) gives a polylog-in-`p` canonical-lift algorithm via higher-dimensional isogenies. The correct obstruction is structural (canonical lift is curve-level, not a canonical scalar-sensitive lift of `F_p` points), not complexity.
- **Input B conclusion stands.** Reformulation and empirical numbers match the workspace; citation/characterization fixes only.
- **Input C verdict NOT MET stands.** Main 2026 3SUM/kSUM/polynomial-system claims and the cost mapping check out; several full-text-only theorem constants were not independently re-derived.
- **Input D verdict NOT MET stands.** ePrint 2026/3187/3020/3145 abstracts, OpenAI/Anthropic Lean scope notes, Kaarelson v2 README, Dias–Lima/Majdoddin/Bulgaru/Mazor–Pass abstracts match. Minor overstatement (“verified” ETH refutations) and one directional wording issue.
- **Expert review package stands, subject to corrections below.** Objective/exclusion wording, status labels, feedback template and length/structure are appropriate; no confidential, invented, or hidden-algorithm/`O(n^{1/3})` content found.

---

## 1. Verified against workspace / primary sources

### Internal numbers and claims
- `CENTRAL_EXTENSION_CHORD_AUDIT.md`: E23 `r=1` certificate support `443`, coefficient rank `462/465`, `K33` 66 independent cubics not spanning `1`; lookup ranks `305→306`, `505→506`, `645→646`, `1065→1066`; E11/E17 rank-1 survivors are valid cocycles but length-`p` lookup objects. Package §2.3 matches.
- `IMPLICIT_LIST_RECOVERY_FIX_AUDIT.md` / `IMPLICIT_LIST_RECOVERY_OPTION.md`: 77 rows `K_rest>0`, 67 `hitdim>0`, 10 rows `D_tr<n−1` with `hitdim=0`, four equality rows rank `n−2`; T101 `d=2,M=45,D_eff=108`; T211 `d=8,M=35,D_eff=234`; ratio `7.66×` (`E17_11 d=4, 10/1.305`). Package §2.4 matches.
- `COCYCLE_RANK_VERIFY.md`: counts `2,9,625,117649`, `40,353,607` triples, composite counterexample, wrap-difference clarification. Package §2.5 matches.
- `SAMPLE_COMPLEXITY_VERIFY.md`: 137,223 matrices / 5,647,087 tests; adaptive `12/12` counterexample; conditional caveats. Package §2.6 matches.
- `COORDINATE_RECURRENCE_LOWER_BOUND.md` / audit: `R(d+1)` bound, `d≥ceil((L−R)/(R+1))`, Abel sharpenings, BM values `27,57,253,500,500,500`. Package §2.7 matches the core theorem.
- Fixed-`m=6` accounting and exponents `3/5,4/7,5/9,6/11` match `OPEN_PROBLEM_AND_PAUSE.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`, `RESEARCH_FRONTIER_STATUS_20261215.md`. Package §2.1 matches except noted typos.
- Package length: 315 lines, 5,825 words, 5 sections + cover note + template. Log §223’s “315 lines, ~5.8k words” is accurate; “about 10 pages” is reasonable (~10–12 pages depending typography). No confidential or invented content found.

### Input A external checks
- Mascot arXiv:1808.03939 = “Hensel-lifting torsion points on Jacobians and Galois representations” (2018; v3 2019), Makdisi’s algorithms. Confirmed.
- Panny–Robert–Sferlazza DOI `10.1007/s40993-026-00820-4` = “Hensel-lifting black-box algorithms and fast trace computation for elliptic-curve endomorphisms”, *Research in Number Theory* 13(1), online 8 Dec 2026; ePrint 2026/137 (received Jan 2026). Its n-torsion lifting example is Remark 2.12(2) in the published/ANTS version (Remark 2.13(2) in ePrint 2026/137). Confirmed.
- Silverman SAC 2008/LNCS 5381 pp. 82–102 is “Lifting and Elliptic Curve Discrete Logarithms”; four local/global × torsion/nontorsion scenarios confirmed.
- Huang–Kueh–Tan ANTS 2000 pp. 377–384: necessary lifting/height conditions; meeting them implies constructing curves over `Q` of arbitrarily large rank. Confirmed.
- Cheng–Huang, *Algorithmica* 46 (2006) 59–68 is a conditional reduction from ECDLP to partial lifting under rank conjectures (not an unconditional obstruction proof). Citation confirmed; characterization needs adjustment.
- Maiga–Robert–Sow *DCC* 93 (2025) 5231–5255: `\tilde O(p^2 n m)`, `\tilde O(p n m)`, `\tilde O(p^{1/2} n m)` with rational `p`-torsion point (their `n` = extension degree). Confirmed — but it is not the best known canonical-lift complexity (see §2.A.1).
- Bianchi–Kaya–Müller arXiv:2402.00169 / *Res. Number Theory* 11 (2025) Paper 31: Coleman–Gross heights on hyperelliptic curves over number fields, Vologodsky integrals/p-adic sigma/Hodge splitting. Confirmed.
- Gadiyar–Padma: 2005 arXiv:math/0512459 exact abstract “efficient algorithm for calculating a p-adic height could have cryptanalytic applications”; 2018 *CMJ* 68(4) 1115–1124 is the safe-prime `F_p^*` DLP/logarithmic-derivative paper. Confirmed.
- Cremona et al *Math. Comp.* 84 (2015) 895–922: practical for `n=3` over `Q`, implemented in Magma, étale-algebra methods. Confirmed; “class groups of number fields” wording needs care.
- Smart/Satoh–Araki/Semaev anomalous-curve facts, Deuring/class-group homomorphism argument, Weil-pairing triviality, `H^1(F_p,E)=0`, xedni references: mathematically sound; no error found.
- `PADIC_LIFT_SMART_TOY.md` and `DEURING_ENDOMORPHISM_CLASSGROUP_TOY.md` support the stated obstruction summaries.

### Input B external checks
- Bodur–Hernando–Martínez-Moro–Ruano arXiv:2505.10068v2: monomial-Cartesian/`J`-affine Schur product = Minkowski sum of exponent sets. Confirmed.
- Couvreur–Tanısalı–Zémor arXiv:2612.22790 (14–15 Dec 2026): inverse classification under `dim C^2 = 2 dim C`; two regimes exactly as summarized (puncture to RS if `C^2` not MDS and `d_min(C^2) ≤ n−2k−1`; elliptic AG code or codim-1 RS subcode if `C^2` MDS). Confirmed.
- Brakensiek–Chen–Putterman–Zhang arXiv:2607.19576 (SODA 2027 full version): tight generalized Singleton bound and AEL-framework barrier. Confirmed.
- Couvreur–Márquez-Corbella–Pellikaan arXiv:1409.8220: Schur-product/`t`-closure distinguisher for AG subcodes. Confirmed.
- Kuninets–Malygina arXiv:2508.04340 / DOI `10.1007/s12095-026-00923-w`: explicit Riemann–Roch bases and elliptic-code constructions. Confirmed.
- Wang–Liu–Luo–Zhai arXiv:2509.04247: non-RS MDS elliptic codes distinguished by Schur-product rank. Confirmed.
- Chiantini–Migliore arXiv:1403.1409 / *J. Algebra* 431 (2015): almost-maximal Hilbert growth forces geometry. Confirmed.
- Chen–Meka COLT 2020 PMLR 125:1161–1227 is “Learning Polynomials in Few Relevant Dimensions”; basic regression `Θ(n^d)`, Gaussian low-rank algorithm. Confirmed.
- Workspace internal: `IMPLICIT_LIST_RECOVERY_OPTION.md` supports the 46-feature dictionary, `d∈{2,3,4,8}`, fixtures `n=11,13,31,107,227`.

### Input C external checks
- Alman–Vassilevska Williams arXiv:2610.06783 (5 Oct 2026): titles/exponents/refutation of 3SUM and APSP hypotheses and sparse lopsided triangle product theorem confirmed.
- Chan–Itakura–Ma–Yu arXiv:2610.42012 (30 Oct 2026; v2 14 Nov 2026): odd-constant-`k` `k`-SUM refutation, randomized `O(n^{⌈k/2⌉−ε_k})`, simpler 3SUM. Confirmed.
- Carmel arXiv:2612.10907 (7 Dec 2026): 3SUM `O(n^{1.921})`, no `k≥4` claim. Confirmed.
- Lampis arXiv:2510.08185v3 (25 Oct 2026, SODA 2026): `k`-SUM hardness ⇒ Primal-Treewidth-SETH. Confirmed.
- Dinur–Golovnev arXiv:2512.04258v2 (v1 Dec 2025; v2 Apr 2026): `TS=n^{2.5}` for 3SUM-Indexing, range `n^{3/2}<<S<<n^{7/4}`, `k`SUM generalization. Abstract confirmed; exact theorem-number/preprocessing details not independently re-derived.
- Dinur–Keller–Klein JACM 2024 / arXiv:2111.00486: conditional optimality for `k=3,4,5` and limited range for `k>5`. Confirmed.
- Kane–Lovett–Moran JACM 2019 / arXiv:1705.01720: `O(kn log²n)` comparison queries (2k-sparse). Confirmed, but C_D calls them “arbitrary-sparse” (see corrections).
- Dell–Haak–Kallmayer–Wennmann arXiv:2410.20162 (SODA 2025): Theorem 1.1 exponent bound and table `0.695/0.696/0.698/0.813`, SETH lower bound Theorem 1.2. Confirmed.
- Suo–Liu–Chen–Wang ePrint 2026/3150: peak F4 column counts `O*((3√3/2)^m)`, MS `2^{m+o(m)}`, matrix `O*(2^{ωm})`, UOV-Ip `2^{128.96}` field / `2^{136.05}` gate. Confirmed.
- Kouba–Neiger–Safey El Din arXiv:2603.16378 (17 Mar 2026): grevlex F4 with tracer, Moreno–Socías, exponential-factor improvement. Confirmed.
- Barbero et al. arXiv:2603.05054 (5 Mar 2026): `ResultantSolver` for specific GMV competition system. Confirmed.
- Di Muzio–Semaev arXiv:2611.32456 / ePrint 2026/3007 (24 Nov 2026): solving-degree degree-of-regularity and pair-count refinements. Abstract confirmed; the numerical Theorem 1/2 formulas were not independently re-derived.
- Miao–Xie arXiv:2609.35190v2: sharp finite-field Szemerédi–Trotter and sum-product bound; Lewko independent note. Confirmed.
- Corrigan-Gibbs–Henzinger–Wu ePrint 2026/384: abstract `Ω(min(√q,1/δ))`; abstract mentions elliptic-curve points; body lacks formal ordinary prime-field EC-point application per workspace §224–225 (see corrections).

### Input D external checks
- ePrint 2026/3187 (Akshima et al., received 3 Dec, approved 9 Dec 2026): `2^{O(b/(log b)^{1/4})}`, BTN + OpenAI Theorem D.1, arbitrary cofactor/hyperelliptic, “crossover … far beyond P-256/P-521/Ed25519.” Confirmed abstract.
- ePrint 2026/3020 (Liu–Zhang–Ren, received 24 Nov, rev 3 Dec 2026): deterministic `2^{O(b/√log log b)}` time, space `2^{O(b/(log b)^{1/4})}`, conditional on OpenAI, “all theorems/lemmas … Lean verification on prove2.me.” Confirmed abstract.
- ePrint 2026/3145 (Saroha, received 1 Dec, approved 4 Dec 2026): title/abstract numbers `2^{20}≤p<2^{2^{2^{524279}}}`, `2^{16}|G|^4`, `ε=2^{-17}`, `ρ≥2^{17}`, `ρ≥2^{85}`, `ε=1/128`, `log2 log2 b>504`, `≈2.5×10^4`, `≳2^{87}`, `65,534` bits / `7.75√|G|`, Weil/Tate extension. Confirmed abstract.
- Kaarelson v2 README: `log2 log2 p≥6.292×10^7` (`4.372×10^7` free schedule), “about a billion times earlier than version 1; … far from any real key size”; formalized vs unformalized claims list. Confirmed.
- OpenAI Lean scope note (`lean/docs/378.md`): Lean proves weaker `n(log log n)^2/√log n` bound, not Theorem 1.1 sharper bound; Appendix D not in Lean scope. Confirmed. OpenAI preprint Theorem 1.1 statement/rational-interpolation weaker exponent confirmed.
- Anthropic README: exact quote “The result is purely asymptotic and says nothing about solving formulas in practice.”; Lean written by AI models; `MainResults.lean` bound with one constant `C`; ETH false theorem. Confirmed. Hexagon 2610.00577v1 reference confirmed by secondary bibliography.
- Dias–Lima arXiv:2611.00517v1: `10^{32}`, `10^{126}`, `10^{3517}` for `C=2,3,10`; `log2(n+m)>10^9`; `log2 n>5×10^{11}`; clause-product barriers. Confirmed abstract.
- Majdoddin arXiv:2610.41622: `2^{420}` vs `2^{33858}`; `2^{8.6×10^9}` vs `2^{2.2×10^{12}}`; `2^{1016}` vs `2^{68364}`; `~2^{6000}` grid lower bound; `(log2 K)^{-3}`; `N^{23/6}`/`N^{3.93}` vs `N^4`. Confirmed abstract.
- Bulgaru Hexagon 2612.01335v2: threshold `log2 n=27,240`, tree exponent `0.99n` with separate entry cost, conditional packet hypotheses, provenance “mix of human-written and AI-generated”, 12 Python verifiers / 3 zero-sorry Lean modules / 85 theorems. Confirmed page.
- Mazor–Pass ECCC TR26-347 (25 Nov 2026, publication 27 Nov 2026): elementary self-contained ETH refutation via 3-bounded-occurrence `#3SAT` and sparsification. Confirmed abstract.
- Bernstein–Lange ePrint 2012/458 / INDOCRYPT 2012: online `l^{1/3}`, table `l^{1/3}`, precomputation `l^{2/3}` (group order `l`). Confirmed.

---

## 2. Corrections required

### A. Material — fix before citing/circulating

1. **Canonical lift complexity error in `REOPENING_INPUTS_A_B_LITERATURE.md` §1.4, source table, §3.**
   - Wrong: “no polylog canonical-lift evaluation is known”; “canonical lift is therefore not a public bounded-complexity object for cryptographic `p`”; “canonical-lift cost at least `p^{1/2}`” / “cost grows with `p` beyond `n^{1/3+o(1)}`” in §3 table.
   - Fact: **Robert, “Some applications of higher dimensional isogenies to elliptic curves (overview of results)”, ePrint 2022/1704** (Dec 2022) gives the canonical lift of ordinary `E/F_{p^n}` to precision `m` in `\tilde O(n m log^{O(1)} p)` (point counting `\tilde O(n^2 log^{O(1)} p)`), i.e. polynomial in `log p`; `KR24`/Panny–Robert–Sferlazza also cite this line. Maiga–Robert–Sow 2025 is only the modular-equation/medium-characteristic route, not the best known complexity.
   - Required repair: delete the complexity claim as an obstruction; cite Robert 2022 (and optionally the `p^{1/2}` MRS comparison only within that route). Replace with the correct statement: the canonical lift is public/polylog-computable **as a curve-level deformation**, but gives no canonical lift of individual `F_p` points carrying scalar information; torsion `n`-lifts still land in finite torsion killed by additive logs/heights. The “no credible Input A lead” verdict still follows, on structural grounds.
   - Also correct the Panny–Robert–Sferlazza citation: add title, ePrint 2026/137, online 8 Dec 2026; state Remark 2.12 in the published version (2.13 in ePrint); label the single-point torsion-lift `polylog(p,n,m)` cost as an inference from Prop. 2.11/Remark 2.12 example rather than a benchmarked theorem. “Quasiquadratic” in the paper refers to typical-situation trace computation, not a precision theorem for torsion lifts.

2. **`EXTERNAL_EXPERT_REVIEW_PACKAGE.md` §2.1 notation error:** “generic 3+3 MITM costs `B³ = B^{3/2}` per target” should read **`B³ = N^{3/2}`** (since `N=B²`). `B^{3/2}` is wrong.

3. **Package §2.1 conditional barrier wording:** “6SUM requires `Ω(B^{3−o(1)})` with `o(B³)` preprocessing” should be **with `O(N)=O(B²)` (or `o(B²)`) preprocessing**, matching `OPEN_PROBLEM_AND_PAUSE.md` and `SUM_INDEXING_TRADEOFFS_TOY.md`. It is conditional, not unconditional.

4. **Package §2.7 / Input E question 3 sparse-recurrence scope:** “does not cover … sparse/non-consecutive … recurrences” is contradicted by `SPARSE_RECURRENCE_BOUND_OPTION.md` and its audit: fixed-lag linear recurrences with gaps/sparse supports **are** covered (zero bound `#zeros ≤ 2|J|`; distinct residues only). Remove sparse/non-consecutive from the open list; remaining genuinely open includes variable/polynomial-in-index coefficients, nonlinear EDS/Somos, overlapping multi-pole translates, and order `≥n`/pole-crossing recurrences. Also adjust Input E Q3 accordingly.

5. **Ring-homomorphism wording (`A_B` §0; package Input B Q2):** `Z → F_n` **is** a ring homomorphism. What fails is a compatible ring homomorphism `F_p → F_n` on coordinate representatives: reducing integer lifts of `F_p` elements mod `n` does not respect `F_p` addition/multiplication. Reword both places as “the mod-`n` reduction on integer lifts does not define a ring homomorphism `F_p → F_n`.”

6. **SGGM elliptic-curve-point claim (package §2.8, §5.2 ref. 3):** ePrint 2026/384 abstract says it proves bounds for algorithms exploiting “small integers, smooth polynomials, and elliptic-curve points”, but workspace §224–225’s body check found **no formal ordinary prime-field EC-point `(L,star),δ` theorem**; §5.3 lists special-case ECDLP as not yet modeled. Qualify: “abstract advertises elliptic-curve points; verified body/applications explicitly formalize integers/small integers/smooth polynomials; special-case ECDLP is listed as not yet modeled.” Also define `S` in the preprocessing bound `\tilde O(ST²/q+δT)` (Theorem B.1 form, with `T=Ω(min{1/δ,√(q/S)})` in its proof regime).

### B. Minor factual / citation / scope corrections

7. **Cheng–Huang (A_B §1.2 and source table):** they do not prove the lifting obstruction; they give a random-polynomial-time reduction from ECDLP to three partial-lifting problems assuming expected-rank conjectures, and show partial lifting is hard if ECDLP has no subexponential attack. Attribute the height/rank obstruction and large-rank implication to Huang–Kueh–Tan; label Cheng–Huang [conditional reduction].
8. **Streck citation (A_B §2.2 item 6 and source table):** actual paper is **Eskenazis–Ivanisvili–Streck**, “Low-degree learning and the metric entropy of polynomials”, arXiv:2203.09659 (v4 2024; updated version of Discrete Analysis 2023:17). Not single-author “Streck 2024.” The `Ω((1−√ε)2^d log n)` query lower bound is accurate.
9. **Pawlina–Tohăneanu (A_B source table):** actual title “Geometry of the Minimum Distance” (arXiv:2310.00102, v2 2024); it proves minimum-distance lower bounds via initial degree/socle degree. It is not a “survey” and does not give “the exact Hilbert-function interpretation of evaluation-code dimension” as its theorem; replace description.
10. **Kuninets–Malygina (A_B source table):** paper constructs explicit Riemann–Roch bases and elliptic code families; it does not directly address “Schur products.” Remove/rephrase that claim.
11. **Chen–Meka title (A_B source table):** actual title “Learning Polynomials in Few Relevant Dimensions”; the Gaussian/low-rank qualification should be stated (not a general regression lower bound).
12. **Reed–Solomon product dimension (A_B §2.2 item 1):** `A_{d1}*A_{d2}=A_{d1+d2}` with dimension `d1+d2+1` only below saturation (`d1+d2 ≤ n−2`); otherwise dimension saturates at `n−1`. Add qualification.
13. **Coleman functions (A_B §1.5):** “choosing the canonical torsion lift makes them vanish/trivial by §1.3” is overbroad. Height pairings/homomorphic additive invariants vanish on prime-to-`p` torsion; general non-homomorphic Coleman functions/`p`-adic sigma functions are not all forced to vanish on every torsion point. Keep the valid point: they are locally analytic, lift-dependent, and not functions of mod-`p` coordinates; algorithms are for global points.
14. **Formal logarithm domain (A_B §1.3):** `log_F` is defined on the kernel of reduction `E_1`, while `s(P)` need not lie in `E_1`. The vanishing argument should be stated via the finite torsion group mapping to torsion-free additive groups / log of torsion in `E_1`, not `log_F(s(P))`. Conclusion unchanged.
15. **Cremona et al (A_B §1.6):** over `Q` the practical algorithm uses étale algebras/degree-3 fields; class groups/units of higher-degree number fields are obstacles to extension, not ingredients of the `Q` implementation. Rephrase.
16. **Package §2.3 coboundary:** add `f(O)=0` normalization. **Package §2.7:** add Abel small exception (`n=3,d=0,L=2`) or state `n>3`; note disjoint pole-support translates are an extra hypothesis for multi-pole `φ` (automatic only for a single pole with `d<n`), not automatic for all `d<n`.
17. **C_D Input D bottom line:** “2026 produced verified asymptotic ETH/counting refutations” overstates the verified status: Lean covers OpenAI’s weaker bound and Anthropic’s statement, not OpenAI Appendix D; no human referee/peer review or examiner verdict. Say “reported/claimed asymptotic refutations (partly Lean-formalized; Appendix D unformalized; no examiner/peer-review verdict).”
18. **C_D Input D line 123 wording:** “certified running time is at least `2^n`” is directional/ambiguous — the certified *upper bound on running time* remains `≥2^n` (so no certified improvement over brute force) unless the threshold is crossed. Reword to “certified running-time bound stays above `2^n`.”
19. **C_D Input C line 93 descriptor:** Kane–Lovett–Moran use **2k-sparse comparison queries** (`O(kn log²n)`), not “arbitrary-sparse”; in general unrestricted linear-decision-tree models Ezra–Sharir give `O(n² log² n)` depth for fixed `k`. Correct the phrase.
20. **C_D line 50 attribution:** Chan et al. abstract says the 3SUM breakthrough was found by “Anthropic, as reported by Alman and Vassilevska Williams”; verify whether the primary wording is “Claude” before keeping that specific attribution.
21. **C_D Input C items not independently re-derived in this audit:** Di Muzio–Semaev Theorem 1/2 specific constants and “no elliptic” PDF-text claim; Chan et al. full-text “does not seem to generalize” quote; preprocessed-3SUM citations (`2602.11363`, `2608.22355`, `2610.21961`), Tomar `2611.00388`, Kong–Tamo theorem details, and the exact Dias–Lima/Vandebroek internal constants beyond the abstracts. They are plausible and presented with source/date caveats, but should stay labelled source-checked, not independently proved.
22. **Date/version caveats:** Panny et al. published online 8 Dec 2026 (just before the scan) and ePrint/published remark numbers differ; OpenAI/Anthropic examiner-status statements are date-stamped 14–16 Dec 2026 snapshots (independent kernel/reading checks exist but no official examiner verdict; see `ethdiscussion.blog`/external audit pages). Keep those caveats; do not upgrade “no official verdict” to “no verification whatsoever.”

---

## 3. Hidden algorithm / `O(n^{1/3})` / impossibility check

No hidden algorithm, practical ECDLP claim, or `O(n^{1/3})` construction was found in any of the four files. All `O(n^{1/3+o(1)})` mentions are the stated open objective or explicit non-claims. The scans and package consistently distinguish effective/model/fixture-scoped exhaustion from impossibility; no overclaim of a general impossibility theorem or practical break was found.

---

## 4. Do conclusions and package stand?

- **Input A:** verdict “no credible concrete Input A lead now” **stands after correction**; the canonical-lift paragraph, source-table row, and §3 negative-boundary row **do not stand as written** and must be revised (Robert 2022 omission).
- **Input B:** verdict **stands**; fixes are citation/characterization/qualification level.
- **Input C:** verdict **NOT MET stands**; cost arithmetic and principal 2026 results verified; minor wording fixes.
- **Input D:** verdict **NOT MET stands**; crossover numbers and status verified; wording fixes only.
- **Expert package:** **stands and is appropriate to send** after the six material fixes (items 1–6) and minor edits; it accurately states the open/unachieved status, exclusions, and non-impossibility scope. Its only material numerical/notational error is `B³=B^{3/2}` (`N^{3/2}` intended); its main scope inconsistencies are the sparse-recurrence statement and the SGGM EC-points nuance.

---

**Exact file path:** `NONMECH_2026_AUDIT_2.md` (only file created; no existing files modified).
