# C10 audit: quadratic exponent reduction (C10-E15) and column planning (C10-E18)

**Scope.** Independent audit of `C10_QUADRATIC_EXPONENT_OPTION.md` / `c10_quadratic_exponent_toy.py` / `c10_quadratic_exponent_output.txt` (RESEARCH_LOG Sec. 327) and `C10_COLUMN_PLANNING_OPTION.md` / `c10_column_planning_toy.py` / `c10_column_planning_output.txt` (Sec. 324), checked against Zhang's official TeX in `zhang_tex/` (`nets.tex`, `search.tex`, `tate.tex`, `lifting.tex`, `arithmetic.tex`, `shells.tex`, `cost.tex`), `CODEX9_INTERPOLATION_OPTION.md`, `CODEX9_INTERP_COST_AUDIT.md`, and `CODEX_NEXT_IDEAS_10.md` Ideas 15/18. No existing file was modified.

**Rerun result.**
- `python c10_quadratic_exponent_toy.py`: **1933 assertions passed, 0 failed**; output identical to saved output except timing/runtime. Grid counts and interpolation summary match.
- `python c10_column_planning_toy.py`: **144/144** exact net checks, 0 failures; output identical to saved output except `Runtime:`.
- Both scripts are deterministic and standard-library only.

---

## 1. C10-E15 quadratic exponent reduction

### Verified
- **Identity/algebra.** \(Q_{a,J}(z)=\sum_{i\le k}(z_i-a_i)^2-J\) expands exactly as quoted in (1.6)-(1.7); pointwise zero on the shifted sphere and non-generic constant/linear/binomial coefficient updates (1.9) have the correct signs. Checked over shifted spheres including negative \(a_i\).
- **Scope restrictions.** The exact equality is the outer scalar sphere \(\sum x_j^2=J\) (`search.tex` (4.2)). Low-level shell constraints are inequalities \(R_j\le H_{h_j}\) with weights cleared by \(D_{\rm w}\) (`shells.tex` Lemma 6.1), the top constraint is the inequality ball \(\sum z_y^2\le V_*\) (`shells.tex` §6.4), parity substitution is a bijection, and signed differences cancel off support only with shared data. The note's restrictions (whole exact domain, both sides of a signed difference, no support-only/off-sphere/ball substitution) are correct and the negative controls demonstrate them (off-sphere 2/3 mismatches; asymmetric support-only 2/3 wrong; ball interior 3 points changed and 2/3 low-coefficient mismatch).
- **\(D_v,T\) prefactors.** \(A_j,B_{ij}\), \(D_v=(3\sum v_j^2-(\sum v_j)^2)/2\), \(D_v=\frac12v^{\mathsf T}(3I-J_s)v\), and \(T_{bv}-T_v=(b^2-1)\binom v2+\frac{b(b-1)}2v\) are correct. Rank 1/2 definiteness, rank-3 radical line, rank-4 indefinite control, \(D_v=1\) sets for ranks 1/2, and rank-3 count 24 in \([-2,2]^3\) match the checker and TeX `tate.tex` (5.6)-(5.7) / `nets.tex` (3.1).
- **Families/grid.** 45 optimized rows; 29 beat \(\lambda=0\) split; 24 beat \(B_{\rm C9}=\min(\text{split}_0,\text{whole shift})\); 13 ties; 8 losses; 28 max-bit-growth; 162 family candidates; 9,375 grid polynomials (1 zero); 6,204 strict split improvements; 2,210/1,224/5,940 vs \(B_{\rm C9}\); 5,460 bit-growth; 134 no non-zero integer breakpoint; 27,194 grid candidates, 27,372 total including 162 family + 16 interpolation candidates. All match saved output.
- **Interpolation.** IZ1-IZ4 over \(\mathbb Z/289\) and \(\mathrm{GR}(27,5)\), 5 reduced + 2 whole-pair baselines, 5 late-division recoveries, 36 low-coefficient checks, \(D'=1,2\) cases (\(34=17\cdot2\), \(18=9\cdot2\)), and the exact negative controls match output. Late division and common-series shift undo are implemented correctly.
- **Ball compatibility.** Ball rank full for \(k=2,3,J=2\), exceptional 1D kernel \(x_1x_2\) for \(k=2,J=1\), and the two interior representations of scalar 17 are correct. The general statement for \(J\ge2\) is valid (the ball contains \(0,\pm e_i,e_i+e_j\)).
- **Cost/claim.** All observed savings/penalties are in hidden \(D_*=2^{O(\sqrt n)}\) factors; the displayed \(Y\)-powers, \(d/2\), and leading \(\sqrt{12}\) are unchanged; no \(O(n^{1/3})\)-time or practical-ECDLP claim is made.

### Corrections / flags (E15)
1. **Rank-3 \(D_v=1\) wording error (line 157).** “only the basis vectors have \(W_v=1\)” is false. `nets.tex` gives \(W_{e_i}=W_{e_i+e_j}=1\); in rank 3 the six vectors \(e_i,e_i+e_j\) (all nonzero \(0/1\) vectors except \((1,1,1)\)) have \(W_v=1\) (the checker itself tests \(W_{e_1+e_2}=1\) in rank 3). The infinite diagonal-translate point is still valid: e.g. \(v=(-1,-1,0)\) has \(D_v=1\) but \(T_{-1}=1\), and full \(W_v=-1\neq1\). Rephrase as: only the six \(e_i,e_i+e_j\) have trivial \(W_v\); diagonal translates with negative/\(|v_j|\ge2\) have nontrivial prefactors (and \(W_{-v}=-W_v\)).
2. **Line 165 verification claim slightly overstated.** (1.10)-(1.11) are checked for ranks 1-4 (D_v for rank 4; C/W matrices up to rank 3); the symbolic identity (1.12) is not separately asserted in the script (only C-exponent constant evaluations for \(b=3,5\)). This is not a mathematical error, just an overstatement of test coverage.
3. **Line 337 coefficient-update precision.** For a shifted sphere, linear \(q_i=1-2a_i\) need not be in \(\{\pm1,2\}\); \(|\lambda|\le\max|c_i|\) still holds because every nonzero integer \(q_j\) has \(|q_j|\ge1\). The constant-coefficient growth and bit-length bound should include \(\|a\|^2+J\), not only \(J\), for arbitrary translations. No effect in the checked small shifts.
4. **Line 113 wording.** “changed off-sphere box points for every sampled family” refers to the 3 samples in Sec. 1c, not all 45 family rows; harmless but imprecise.
5. **Minor script tautology.** In IZ4 the `vAo`/`vBo` comparison constructs identical `sideA_off = sideB_off` lists, so that particular equality check is tautological; the mathematical cancellation is independently supported by the pointwise exponent equality and the asymmetric support-only failure. Not a result error.

No fatal algebra or implementation bug was found in E15.

---

## 2. C10-E18 joint column planning

### Verified
- **Section 4/3 extraction.** Canonical columns \(B^l e_1\), \(Y^s e_2\) for rank 2, convolution coefficients without carries, mandatory first columns, greedy shifts \(c_j\in\{0,\dots,2j-1\}\), first-column absorption \(-\sum c_jw_j\), exclusion budgets \(2j-1\) / \(s^2-1\) candidate and exclusion totals, change-of-net formulas \(\mathcal J_T\), and the index-norm recipe match `search.tex` §4.3 and `nets.tex`. Old-vector reconstruction succeeds in all plans.
- **Exact net checks.** Confluent determinant \(W_v\) in `W_det_fp`, EDS recurrence in `eds_W_list`, \(J_T\), and Ward/normalization checks are implemented consistently with `nets.tex` (3.1)-(3.3). Output checks/counts match: rank-2 baseline/winner/loser 23/12/17 checks (old evaluations 46/14/31, bases 10/3/6); rank-1 F13 22/16/11/7 (max old index 258/57/256/2); F101 order stress 29/7 (max index 172,278); total **144/144**, 0 failures. Fixture tables (curves, chains, canonical columns, plans, H_W/H_C/e0/K/N/W/JT numbers as printed) match the saved output.
- **Collision/compression statistics.** Structured \(r=41761\) and \(r=313\): 3 negation pairs, 3 shifted columns; 24 random primes: 0 collisions, 0 shifts; 12 random curves: 53 columns, 0 equal/3 negation pairs, 2 shifts, 1 failure at \(r=3\le2s-1\); rank-2 random-target averages 1.34/2.77, 0.25/0.39, 0.09/0.11 with 0 failures; digit-class averages 3.22/3.67 vs 6.67/7.67. All match output. The no-discrete-log claim for column planning is sound (integer lattice identities and point equality only; \(M=r\) is known in the toy, and Q-in-<P> is only a fixture artifact).
- **Cost envelope.** All column choices affect only \(2^s,K,N,W\), normalization/positivity slots and quadratic heights inside \(D_*=2^{O(\sqrt n)}\); displayed \(Y\)-powers, \(d/2\), leading \(\sqrt{12}\) are unchanged. No \(O(n^{1/3})\) or ECDLP claim.

### Major correction: false annihilator factor removals
The note's “exact no-log identity” (lines 13, 87-88; also stopping rule line 184 and script `cflag` logic) claims
\[
W_{Mv+e}=W_e=1,\qquad W_{Mv+2e}=W_{2e}=Z_1\quad(A_j+A_{j+1}=M)
\]
for odd annihilator \(M\) of the base points and general index vector \(v\). **Both identities are false.** The annihilator gives \(R_{Mv}=O\), but \(W_v\) is not a function of the point \(R_v\) only; it depends on the lattice vector.

Concrete counterexample from the script's own rank-1 fixture \(E/\mathbb F_{13}:y^2=x^3+x+1,\ P=(4,2),\ r=M=9\): the EDS values are
\[
W_1=1,\quad W_2=4,\quad W_9=0,\quad W_{10}=3,\quad W_{11}=10,\quad W_{19}=9.
\]
Thus for \(v=1\): \(W_{Mv+e}=W_{10}=3\ne1\), and \(W_{Mv+2e}=W_{11}=10\ne W_2=Z_1=4\). (The valid net facts are only \(W_0=0,\ W_{e}=1,\ W_{-v}=-W_v,\ W_{2e}=Z\), and \(W_v=0\iff R_v=O\).)

**Implementation impact.** `build_factors` marks both `h == 0` and `h == t` (\(A_h=M\)) as `const_flag='one'` and marks \(A_j+A_{j+1}=M\) as `'Z1'`; `factor_filter_effective` drops both. Only the `h == 0` endpoint (\(A_0=0\Rightarrow 0\cdot v+e=e\), genuinely \(W_e=1\)) may be dropped. The `h == t` endpoint \(W_{Mv+e}\) is a genuine variable factor and must remain. No fixture happens to have \(A_j+A_{j+1}=M\), so the false Z1 rule did not alter the printed numbers, but it is still an incorrect identity.

**Numerical consequences.** Correcting the filter to remove only `h == 0` \(W_e\) factors:
- Per-term effective \(h_0\) is \([5,3,3]\), **not** \([3,1,3]\), so \(\max h_0\) stays **5**, not 3 (term \(j=0\) has no \(h=0\) factor and retains its \(h=t\) factor). Therefore the note's “\(h_0=2t-1=5\) to max 3” and “saving 2.15–2.48 bits” are wrong.
- Raw→valid baseline log2 proxy drops are only **0.80–1.27 bits** (not 2.15–2.48): F13 order \(104.140\to103.336\) (0.804); F101 order \(133.170\to132.267\) (0.903); F13 search \(99.775\to98.896\) (0.879); F101 search \(124.621\to123.467\) (1.154); F1009 order \(127.618\to126.348\) (1.270); F1009 search \(138.980\to137.786\) (1.194).
- All “EFF” baseline/best/control \(e_0,K,N_{\rm nom}\), log2 proxies, deltas, saving factors, and some \(H_J/H_W\) values in Tables 2.2–2.4 are affected. Representative corrected values (valid `h=0`-only filter; raw baseline numbers themselves are unaffected):

| Fixture | Valid base \(h_0\) terms, \(e_0,K\) | Best valid plan, \(\Delta\) (old EFF \(\Delta\)) | Worst/losing control valid \(\Delta\) (old \(\Delta\)) |
|---|---|---|---|
| F13 order | \([5,3,3]\), \(e_0=5246\), \(K=10{,}745{,}856\) | `e1[0,1,2]` \(s=3\), \(-3.762\) (\(-4.040\)); \(e_0=6566,K=7{,}565{,}184\) | `e1[0,3]` \(s=2\), \(+11.129\) (\(+10.548\)); \(e_0=275{,}894,K=141{,}258{,}240,H_J=23{,}255\) |
| F101 order stress | \([5,3,3]\), \(e_0=383{,}750\), \(K=1{,}228{,}003{,}200\) | full \(s=5\), \(0\) (\(0\)) | `e1[0]` \(s=1\), \(+89.298\) (\(+90.672\)); \(e_0=198{,}336{,}869{,}133{,}237,K=25{,}387{,}119{,}249{,}054{,}464\) |
| F13 search | \([5,3,3]\), \(e_0=2430\), \(K=4{,}978{,}688\) | `e1[0]+e2[0]` \(s=2\), \(-4.425\) (\(-5.576\)); \(e_0=8630,K=4{,}419{,}072\) | `e1[0]+e2[0,1]` \(s=3\), \(+1.104\) (\(+0.063\)); \(e_0=7070,K=8{,}145{,}792\) |
| F101 search | \([5,3,3]\), \(e_0=83{,}520\), \(K=267{,}267{,}200\) | full \(s=5\), \(0\) (\(0\)) | `e1[0]+e2[0,1]` \(s=3\), \(+41.879\) (\(+42.890\)); \(e_0=585{,}091{,}712,K=674{,}025{,}653{,}376\) |
| F1009 order | \([5,3,3]\), \(e_0=137{,}616\), \(K=440{,}374{,}400\) | `e1[0,1,2,3]` \(s=4\), \(-2.859\) (\(-3.218\)); \(e_0=172{,}416,K=353{,}110{,}016\) | valid worst `e1[0]` \(s=1\), \(+58.225\) (old chosen `e1[0,4]` was \(+57.972\); valid `e1[0,4]` is \(+57.463\) with \(e_0=45{,}663{,}215{,}843,K=23{,}379{,}566{,}512{,}128,H_J=8{,}607{,}664{,}505\)) |
| F1009 search | \([5,3,3]\), \(e_0=186{,}374\), \(K=1{,}526{,}784{,}000\) | `e1[0,1,2,3]+e2[0,1]` \(s=6\), \(-3.460\) (\(-4.096\)); \(e_0=294{,}374,K=1{,}356{,}480{,}000\) | `e1[0]+e2[0,1,2]` \(s=4\), \(+69.111\) (\(+67.702\)); \(e_0=326{,}316{,}554{,}406,K=668{,}296{,}303{,}425{,}536\) |

  The qualitative winner/loser counts (2/5, 0/15, 2/1, 0/7, 1/14, 3/60) and the identity of best plans remain the same, and the proxy wins/losses keep their signs except corrections of magnitude; but the claimed bit savings, control values, `best proxy saving factor` (e.g. F13 search is ~21.5x, not ~47.7x) and several \(H_J\) values must be corrected. The note's \(H_J\) table values for baselines/best plans happen to be unchanged, but losing-control `H_J` for F13 order `e1[0,3]` and F1009 order `e1[0,4]` are wrong (as above).

### Other corrections / wording / implementation flags (E18)
1. **C-identity overclaim.** The 144 checks verify the **W-side** normalization axioms and Ward relations for \(\widetilde W_u=W_{Tu}/\mathcal J_T(u)\) (plus reconstruction of old vectors). They do **not** explicitly test \(C_{b,Tv}=\mathcal J_T(v)^{b^2-1}\widetilde C_{b,v}\) or implement division polynomials/quotient nets. The C identity is true by `search.tex` (4.5)/`nets.tex`, but saying the 144 finite-field checks verify both equations (Sec. 0 item 3) overstates what was tested.
2. **“Distinct ordinates” (line 39).** The admissibility condition is distinct **x-coordinates** (points distinct up to sign) and \(Z_j=2y_j+L(x_j)\ne0\) (`nets.tex` §3.1), not distinct ordinates (y-coordinates). The greedy x-collision check matches the correct condition.
3. **Middle-index geometry (line 167).** “the middle \(A_j+A_{j+1}\) lies strictly between consecutive endpoints” is false for \(j\ge1\) (since \(A_j>0\), \(A_j+A_{j+1}>A_{j+1}\)). Symbolic old-index forms still do not coincide because the middle index has \(+2e\) while endpoint indices have \(+e\) (different affine constants/eps), and the checked fixtures have no accidental multiplier collision. Fix the justification.
4. **`a_paper?` placeholder / loose \(a+gd\) values (line 100, Table 2.1).** The script prints the literal string `a_paper?` in every scenario header and does not compute `a_paper`. The parenthetical “loose \(a+gd\)” counts in Table 2.1 (9,10,9,10,11,11) are not produced by the script and are not reproducible from `search.tex` (4.1) using the stated toy parameters (e.g. applying the paper rule with \(n=\lceil\log_2 p\rceil\) gives different values); either remove them or define/compute them explicitly.
5. **“d has trailing zero base-Y places” (line 111).** Should refer to \(M=r\) having leading (high-place) zero base-\(Y\) digits / shorter actual digit length than the bound \(d\), not “d has trailing zero places”.
6. **Random rank-2 shift wording (line 16).** “need zero shifts on average 0.75 and 0.91 columns respectively” is garbled. Output averages are **0.25** and **0.09 shifted columns** (of 5 and 8 canonical columns); equivalently zero-shift trials are roughly 75%/91%. State the actual averages or trial fractions.
7. **“only boundary columns can win” (lines 15, 126, 178).** Slightly overbroad: on F13 order the winning plan `e1[0,2]` drops the interior column `e1[1]` together with boundary `e1[3]` and wins under both old and valid metrics (valid \(\Delta\approx-1.65\)). The exhaustive search shows boundary-dominated/support-adaptive tips, not an absolute boundary-only law.
8. **`W_nom` proxy definition.** `W_nom=3s(s+1)` is a declared proxy and ignores factor-dependent \(\theta/U\) bases beyond the column-dependent \(s(s+1)\) slots; the note does declare nominal proxies in Sec. 2.4/caveats, which is adequate, but the verdict/tables present proxy deltas without repeating that the baseline/filter values depend on this proxy and on the corrected \(h_0\) filter.
9. **Output formatting minor.** Script output line for random primes has `columns shifted total=0/,` (stray slash); no effect on numbers. Also `build_plan` failed-plan bookkeeping is untested here because all plans in fixtures are admissible.

---

## 3. Bottom line

- **C10-E15:** script/output verified (1933 assertions), algebra, scope restrictions, \(D_v/T\) formulas, interpolation/late-division tests, grid and family statistics, ball incompatibility, and hidden-\(D_*\)-only conclusion are sound. Only wording/minor overstatements (rank-3 \(W_v=1\) set, test-coverage wording, shifted-q coefficient-growth precision) need correction; no damaging implementation bug.
- **C10-E18:** Section 4 extraction, 144/144 exact W-side net checks, collision statistics, change-of-net implementation, and hidden-factor-only conclusion are sound. However the claimed annihilator identities \(W_{Mv+e}=W_e\) and \(W_{Mv+2e}=Z_{2e}\) are false (explicit \(W_{10}=3,W_{11}=10\) counterexample), so the script wrongly drops \(h=t\) endpoint factors; the effective \(h_0:5\to3\) and all 2.15–2.48-bit raw→effective savings are invalid. Correcting to genuine \(h=0\) \(W_e=1\) removal leaves \(h_0=5\), saves only ~0.80–1.27 bits, and changes all EFF/proxy numbers (though winner/loser signs and plan choices largely survive). The 144 checks do not directly verify the C identity. No \(O(n^{1/3})\) or ECDLP claim is made in either document.
