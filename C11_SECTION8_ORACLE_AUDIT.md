# C11_SECTION8_ORACLE_AUDIT.md

**Audit date:** 16 December 2026  
**Audited artifacts:** `C11_SECTION8_ORACLE.md`, `c11_section8_oracle.py`, `c11_section8_oracle_output.txt`, and `RESEARCH_LOG.md` Sec. 364.  
**Reference sources:** `zhang_tex/{tate,lifting,shells,arithmetic,windows,gaussian,cost}.tex`; existing C9-1/C10-6 fixtures and audits (`CODEX9_INTERPOLATION_OPTION.md`, `C10_BRANCH_SHELL_OPTION.md`, `C10_BRANCH_THETA_AUDIT.md`).

## Verdict

**PASS on the substantive oracle, all five reconciliations, and all negative controls.** All numerical/count claims checked independently and matched, except for small interval-arithmetic ordering differences (same order/margin) and several **non-fatal note/output wording errors and rigor caveats** listed in Section 7. The fixture satisfies every explicit requirement of the C11-04 "smallest falsifiable experiment", but it is a **reduced, decoupled Section-8-style arithmetic oracle**, not a literal node produced by the paper's Tate degeneration / elliptic net / branch multiplier. The note mostly discloses these reductions; the phrase "genuine §8 node" should retain the "reduced/decoupled" qualification (and two additional simplifications, §5 below, should be added to the disclosure).

---

## 1. Reproduction (independent rerun)

- Reran `python -u c11_section8_oracle.py` from `workspace`: **exit code 0**.
- Saved transcript and rerun transcript agree on **every numeric/assertion line**; the only differences are the 7 wall-clock timing lines (saved total 27.454 s; rerun 31.747 s on this machine/load). Peak traced memory line is identical: **1.155 MiB** peak / 1.153 MiB current.
- Rerun tail: **`assertions passed=541, failed=0`**, `five-way reconciliation in R (mod 27): True`.
- Five outputs all **`(0, 9, 0)`** in `R = GR(27,3)` (`= 9X`, nonzero nonunit):
  - `(1)` brute-force separated sum `(0,9,0)`;
  - `(2)` integer `Z(X)` reduction / 18-node interpolation + undo + late `/9`: node value `(0,9,0)`, and `H_can mod 3 = [(1,0,0),(0,0,0)]` (`= 1` in `F_3[t]/(t^2)`);
  - `(3)` 9-prime discrete-log CRT `(0,9,0)`;
  - `(4)` exact cyclotomic Fourier `(0,9,0)`;
  - `(5)` certified numerical damping + rounding `(0,9,0)`.
- Saved run records Python 3.13 / mpmath 1.3.0, matching this environment (`3.13.14`, `mpmath 1.3.0`).

---

## 2. Independent stage-by-stage verification

I reimplemented the ring, shell/cone fixture, integer polynomial `Z(X)`, interpolation/undo/division, auxiliary-prime CRT, shell cyclotomic reduction, negative controls, and a separate interval/plain-mpmath damping evaluation without importing the oracle script. Results:

| Stage | Independent result |
|---|---|
| Ring `R` | `f mod 3 = X^3+2X^2+1` has no root in `F_3` (`f(0)=1,f(1)=1,f(2)=2`) hence irreducible cubic; `R=(Z/27)[X]/(f~)=GR(27,3)`, 26 nonzero residues. Hensel inverse formula `b(1+x+x^2)`, `x=1-ab`, verified on samples (`X^{-1}=[0,25,26]`). |
| Shell identity | Real `A=2,B=5,h=1` counts: row `r=0: (1,0,0,0,0)`, `r=1..4: (0,1,1,0,1)`. `c=(1,0,1/3,0,2/3)` gives `sum c_j a_j(r)=1`; `3c=(3,0,1,0,2)` gives sum `3` for each label. `J=0:1,J=1:4,J=2:4,J=4:4` (13 tuples; 9 nonzero-weight; per-level cleared total `3*1+0*4+1*4+2*4=15`; two-level `225=9*25`). `D_w=3*3=9=3^2` -> `e=2,M_0=3^3=27`. |
| Cone domain | 60 points; `chi=+1` on 18 (`nu>=0,k>=0`), `chi=-1` on 12 (`nu<0,k<0`); off-support 30 (18 with `indA=indB=1`, 12 with both 0). Domain `P in [-6,4]`, `E in [-1,6]`; support `P in [-2,4]`, `E in [0,6]`, `E*=6`. 10 support points have `P<0` (e.g. `(-1,-1,-1)`: `P=-1,E=2`); 8 off-support points have `E=-1` (4 with `indA=indB=1`, 4 with both 0). Shifts `s_P=7,s_E=2`, `N'=1+6+11=18`, `W=21`, `D_Z=42`. |
| Brute-force separated sum | Full 18-node evaluation independently reproduced: `T1=(0,9,0)` at `lambda*=X`; tuple stats exactly `10140/4860/2430`; two-sided full-domain sum with same lift also `(0,9,0)`. Node stats: exactly 1 zero node (`lambda=(2,0,0)`), **17 nonzero nonunits**, **0 units**; exactly 1 nonunit `U(lambda)` (`(2,0,0)`, `U=(3,6,0)`, `U^3=0`, `U^7=0`). At `lambda*`, `U=[1,1,3]`, a unit. |
| Direct `H_can` | `H_can mod t^2 = [(19,0,0),(0,12,0)]`; `9H_can = [(9,0,0),(0,0,0)]`; `H_can mod 3 = [(1,0,0),(0,0,0)]`. |
| `Z(X)` | Independent polynomial product: **degree 33** (`< D_Z=42`), max `|coeff| = 4,865,525,206,425` (43 bits, `log2=42.14573`), `||Z||_1 = 36,646,882,029,900`. Certified bound `225*30*5^11*1^8*51^2 = 857,263,183,593,750` (50 bits, `log2=49.60673`) valid (`l1 <= U_Z`). `Z mod (27,f~)=(0,9,0)`. |
| Interpolation + undo + late `/9` | Newton interpolation over `R` at the 18 nodes (distinct residues -> unit differences): degree **16** `<18`; low coefficients `[(9,0,0),(9,0,0)]` equal direct shifted polynomial; `U_sh=[(1,0,0),(7,21,0)]`, `U_sh^{-1}=[(1,0,0),(20,6,0)]`; undone `[(9,0,0),(0,0,0)]`; coordinates divisible by 9; `/9` then `mod 3` gives `[(1,0,0),(0,0,0)]`; divide-first-then-undo mod 3 agrees. |
| Auxiliary primes / CRT | Threshold `42+5+2=49`; primes `[53,59,61,67,71,73,79,83,89]`; first 8 product `434,329,083,441,619 <= 2U_Z`, 9-prime product `38,655,288,426,304,091` (56 bits, `log2=55.10152`) `> 2U_Z=1,714,526,367,187,500` (51 bits). Primitive roots `[2,2,2,2,7,5,3,2,3]` with trials `[1,1,1,1,6,4,2,1,2]` verified; power/log table lengths `626/635` total `1261`. Exactly `43` X-points per prime (`387` total), skipped roots `[3,4,1,3,2,1,1,2,3]`, check points `[46,47,44,46,45,44,44,45,46]`. For every prime, direct values at all 43 points equal independent `Z(x) mod ell`; degree-42 interpolation equals `Z mod ell`; extra check point matches. Signed CRT recovers all `Z` coefficients exactly (max coefficient and all bounds checked); reduced result `(0,9,0)`. |
| Exact shell Fourier | Independent cyclic convolution gives the same shell `sum_b A_b(z)G_b(z)` polynomial: raw constant `1330`, reduction modulo `Phi_80=x^32-x^24+x^16-x^8+1` gives constant **1200=80*15**, all nonconstant terms 0. |
| Cyclic Fourier | Counts confirmed exactly: `80*80*sum(ell-1)=80*80*626=4,006,400` Cartesian frequency tuples; root-collapse loop count `sum(N^2) + 43*30*sum(N) = 44,660 + 807,540 = 852,200`. Outer evaluation reproduces the same direct values/polynomials and CRT `T4=(0,9,0)` (see independence caveat in §7). |
| Damping parameters | `h=2,m=4,L'=80`; `B_*=60*(1+ceil(sqrt(10)))^4=60*625=37,500`, `ceil log2=16`; `P_0=20` for `ell=53,59,61` and `22` for `ell=67..89`; `P_f=60/64`; `R=2` box has 25 points with norm counts `0:1,1:4,2:4,4:4,5:8,8:4`. Formulas match `arithmetic.tex` §§8.2. |
| Damping numerics | Independent interval evaluation (different summation order, high-precision mpf endpoints): truncated exact `T=15` (plain `mp` real part `15.0`, imaginary `~1e-52..1e-57`), tail bounds identical to saved output (`3.29329e-81` for `P_f=60`, `1.14848e-86` for `P_f=64`), zero rounded mismatches at all 387 X-points, global max error bound `6.09e-45` vs saved `6.10894e-45` (same margin `<1/4`; difference is interval-rounding/summation-order only). |
| Charged failed `dps=25` | Independent reproduction at `ell=53,P_f=60,R=2,dps=25`: `|T-15|_upper+tail ~2.827e42` (saved `2.83193e42`), error bound `~1.183e87` (saved `1.1869344e87`), certainly `>1/4`. Saved output records one charged failure; no retry loop exists in the code. |

---

## 3. Fixture fidelity vs Zhang TeX and C9/C10 fixtures

- **Genuine pieces:** `R=GR(27,3)` with `f~` a monic lift of an irreducible cubic and `M_0=p^{e+1}` matches `lifting.tex`; inverse formula matches; `chi(nu,k)=1_{nu>=0}-1_{k<0}` is exactly `tate.tex` eq. (cone); `E=T_l+T_{\nu+1}+\nu k` matches `tate.tex`/`shells.tex`; shell table `a_j(r)` uses the real `A=2,B=5,h=1` one-coordinate definition and the rational weights really solve `sum c_j a_j(r)=1`; negative support `P` and off-support `E=-1` cancellation are real; all explicit bullet requirements of C11-04 are met (two shell levels, denominator divisible by 3, modulus 27, cone difference, both signs, negative separated exponent, nonzero-nonunit node values).
- **Shell cutoff wording:** `H_1=floor((4B)^2/12)=33` is the paper cutoff. The fixture's `m=4` vector is a valid sparse solution (extending `c` by zeros to `j<=33` still satisfies Lemma 6.1's identity). However, the note's phrase "exact enumeration gives only shells j=0,1,2,4" (line 46) is true only **within `J<=4`**; higher shells exist in `Z^2` (e.g. `J=5` has 8 pairs). Output wording "shell range tuples J<=4" is correct.
- **Denominator 3 is chosen, not forced:** on this shell system (`r!=0` rows are identical `(0,1,1,0,1)`), integral solutions exist, e.g. `c=(1,1,0,0,0)` or `(1,0,1,0,0)` (and already at cutoff 1). This matches C10-6's finding that Example 6.2's `1/3` is a theta-normalization artifact and integral alternatives exist at the paper cutoff. The fixture is therefore a **deliberately chosen rational lift** to exercise characteristic-three division, not an intrinsic denominator obstruction. The note calls it a "reconstructed reduced shell fixture"; that is honest, but "genuine shell-table levels ... preserves the characteristic-three denominator" should not be read as claiming the shell system forces denominator 3.
- **C9 fixture comparison:** `C11_SECTION8_ORACLE.md` line 37 says this "matches the C9 fixture (B3-1/B3-2) in characteristic three". C9 B3-1/B3-2 used `F_{3^5}` (`m=5`) and the Example 6.2 cleared vector `(3,-45,1)`; C11 uses `F_{3^3}` and a different `h=1` vector. Only the characteristic-three lifting/late-division pattern matches. The note immediately qualifies the smaller cubic extension and elsewhere says it is not Example 6.2's vector, so this is a wording looseness, not a false provenance claim.
- **Additional simplifications beyond the note's explicit list:** (i) `P(z)=nu*k+l-1` is a synthetic integer-valued quadratic exponent, not a product of actual Tate unit bases (`tate.tex`/`lifting.tex`); (ii) the theta sign `(-1)^{l+nu}` in `tate.tex` eq. (cone) is omitted; (iii) the local node term uses only `U(lambda)^{P+s_P}` and performs the `U_sh` undo after interpolation, whereas `lifting.tex` eq. (positives)/`cost.tex` eq. (localterm) evaluates both `U(lambda)^{P+J_0}` and `U'(lambda)^{J_0}` at the node; (iv) shell variables are decoupled from the outer exponents and summed over all 13 table-range tuples per level (all 5 residue labels), giving the `5*5=25` rational factor. The note discloses the main shell/outer decoupling, finite outer box, reconstructed shell vector, factorized Fourier/damping, and absence of Tate/net/branch construction; items (i)-(iii) should be added to that disclosure.
- **Assessment of "genuine §8 node":** The oracle genuinely exercises the exact arithmetic boundaries of Section 8/7 on a real ring, real shell identity, real signed cone, lifting/interpolation/CRT/Fourier/damping. It does **not** test shell-label/residue coupling, actual Tate unit bases, theta signs, branch polynomial `W_epsilon(S)`, top-ball/scalar-sphere tables, or unrestricted Gaussian recursion. With the note's "Section-8-style / reduced fixture" qualification, the claim is sound; interpret the task-board/RESEARCH_LOG shorthand "genuine §8 node" accordingly.

---

## 4. Negative controls (independently verified)

| Control | Independent outcome |
|---|---|
| Early division (i): divide raw coefficients by 9 then mod 3 without undo | `[(1,0,0),(1,0,0)]` vs correct `[(1,0,0),(0,0,0)]`; **1/2** coefficients wrong. |
| Early division (ii): Example 7.1 `3+t^2` in `(Z/9)[t]` | Low coeff `3` divisible by 3; value at `t=1` is `4 != 0 mod 3`; early node division undefined. |
| Early division (iii): nonunit node `lambda=-1` lift `(2,0,0)` | `U(-1)=(3,6,0)` nonzero nonunit, `U^3=0`, `U_sh=U^7=0`; `R.inv` raises; no node-value inverse of `U_sh` exists. |
| Lift ambiguity (i): `Z/9`, lifts `1` vs `4`, residue `2` | `1+2=3` vs `4+2=6`; after `/3 mod 3`: `1` vs `2`. |
| Independent lifts (ii) in actual fixture (`U_B=U_A+3t` on shell class `J=2`, weight 4; other weight 11) | Same-lift off-support residual 0/18; **weighted** inconsistent residual nonzero on **12/18** (unweighted difference nonzero on all 18, but 6 vanish after the weight factor 60 mod 27); node value `(0,9,0) -> (9,0,18)`; interpolation/undo/divide mismatch **1/2**. |
| Wrong cone sign `chi -> -chi` | Node value `(0,18,0)`; recovered `[(2,0,0),(0,0,0)]`; mismatch **1/2**. |
| Omitted radial tail `R=1` (`ell=53,P_f=60`) | Box 9 points; exact truncated `T=7`, `|T-15|_upper+tail = 32.0`, max error bound **`593,216 > 1/4`**, rounded residues mismatch **42/43** X-points. |
| Malformed undo-at-node (`U'(lambda)^s` before interpolation, then series inverse) | Interpolated degree 17; recovered `[(1,2,2),(1,0,0)]`; mismatch **2/2**. |

All match the note/output. Minor comment typo in script line 1567 says `U(-1)^6=0`; code/output/note correctly use `U_sh=U^7=0`.

---

## 5. Counts, memory, cost limits, non-overclaims

- Counts verified: `10140` table-range tuples, `4860` nonzero-weight, `2430` cone-support nonzero; `18` nodes (`26` available, degree `16`); `9` primes, `387` X-points, `626/635/1261` primitive-root tables; `4,006,400` Cartesian Fourier tuples (reported, factorized), `852,200` root-collapse steps; damping `R=2`, `25` box points/level, `P_f=60/64`, `dps=120`, one charged failed `dps=25` attempt; global damping error `6.11e-45 < 1/4`.
- Memory: `tracemalloc` peak **1.155 MiB** (current 1.153 MiB), reproduced. Process RSS is not printed; the script's Windows RSS block returned nothing on this runner, consistent with the note's "process RSS not available".
- Assignment's "separate exhaustive reference from fast evaluator" is explicitly done in Sec. 4.2 and output: unfactorized full auxiliary evaluation would be `9*43*4860=1,880,820` tuple evaluations (or `9*43*2430=940,410` cone-support) versus the factorized `9*43*30=11,610` outer lookups; damping uses `9*80*6=4,320` frequency/norm terms vs Cartesian product. The factorization is explicitly labeled toy-specific.
- No `O(n^(1/3))`, practical-ECDLP, subexhaustive, speedup, or leading-constant claim found; note and output explicitly disclaim all of them. Failed precision level is charged/recorded.
- Cost/runtime limits satisfied: deterministic script, saved 27.45 s, rerun 31.75 s (well under any stated 2/5 min practical limit).

---

## 6. Findings to correct or clarify (all non-fatal to results)

### Math/wording errors in the note
1. **Line 125 equality is wrong (implementation is correct).** It claims the local node term `225 chi U(lambda)^{P+s_P} lambda^{E+s_E} (lambda^{-1})^{s_E}` equals `225 chi U(lambda)^{P} lambda^{E}`. It actually equals `225 chi U(lambda)^{P+s_P} lambda^{E}`; the missing common factor is `U(lambda)^{s_P}`. The code correctly uses the shifted exponent and corrects it by the post-interpolation `U_sh^{-1}` undo (`U_sh=D_w H_can` relation), and all numbers verified; fix the sentence.
2. **Zero node value at `lambda=-1` reasoning (lines 138-139, 349) is incomplete.** `U(-1)^3=0` together with "all support exponents after shift are `>=1`" does not imply every term vanishes: exponents `1` or `2` would be nonzero. The actual reason is that on support `P>=-2`, so `P+s_P>=5>=3`; all `U`-powers at that node vanish (and `U_sh=U^7=0`). Conclusion correct; fix the reason.
3. **Negative-`E` attribution (lines 26, 101).** Of the 8 off-support points with `E=-1`, only the 4 with `indA=indB=1` lie on both expanded sides and cancel as side-pairs; the 4 with `indA=indB=0` lie on neither side. The sentence "negative separated exponent is genuinely present on the expanded sides" is true for the 4 side-pair points, not all 8; clarify.
4. **Root-collapse count attribution (line 237).** `852,200` is the total of the full inversion-identity loops (`44,660 = sum N^2`) plus the evaluation loops (`807,540 = 43*30*sum N`), not solely the "full inversion identity" steps. Output line 106 states the total correctly.
5. **Stale "four requested negative controls" (line 28)** vs the 8 rows / 7 control categories actually listed in Sec. 3.
6. **"Matches C9 fixture" (line 37)** only refers to the characteristic-three lifting/late-division pattern; C9 B3-1/B3-2 used a degree-5 extension and Example 6.2 weights. Clarify wording.
7. **Output/script primitive-root explanation (output line 89; script line 1033).** Printed text says "sum of lengths `2*(ell-1)` over primes", which would be `1252`, while actual reported total `1261 = 626 power (ell-1) + 635 log (ell)`; the note table is correct. Fix print string.
8. **"exact enumeration gives only shells j=0,1,2,4" (line 46)** should specify "within `J<=4`"; higher shells exist.

### Rigor / test-design caveats in the script
9. **`iv_upper` loses certified directed rounding (script lines 1339-1341).** `mp.mpf(x.b)` converts an `ivmpf` upper endpoint into a plain `mpf` at default `mp.mp.dps=15` (round-to-nearest), and subsequent plain-`mpf` arithmetic (`delta_abs`, `err_bound`, `max_err`) is 15-digit. Thus printed "upper" error bounds are not formally directed upper enclosures at full precision. The margins are enormous (`6e-45 vs 1/4`, `1.19e87 vs 1/4`, `593216 vs 1/4`) and the interval enclosures/rounding checks themselves are sound, so no verdict changes; for strict certification, keep endpoints in `mp.iv` or raise `mp.mp.dps` and round upward explicitly.
10. **`vals_damped.append(target % ell)` (script line 1495)** makes `check(vals_damped == rec["vals"])` tautological; the real validation is the per-point `ok_round` / `ROUND_MISMATCH_TOTAL==0` check (which passed with zero mismatches and `err_bound<1/4`). Appending `rounded % ell` would make the equality check meaningful.
11. **Outer "exact Fourier" is largely tautological (script lines 1246-1277).** `root_sum = N if d==0 else 0` hardcodes cyclotomic orthogonality and recovers `f_values[ex]` directly via the same `pow_table`/exponents as method (3); no cyclotomic polynomial arithmetic is done for `zeta_N` outer terms. The shell part is a genuine exact `Phi_80` cyclotomic computation. This is mathematically exact and disclosed as factorized, but output (4) is less independent of (3) than "five independent outputs" may suggest. Also `MAX_FOURIER_REM_NONZERO` is never updated and its check is vacuous (shell remainder check is real).
12. **Local node term omits the paper's `U'(lambda)^{J_0}` factor** (`lifting.tex` eq. positives / `cost.tex` localterm): only `U(lambda)^{P+s_P}` is evaluated at nodes; `U'` is applied as post-interpolation series undo (`C9`-style). Valid algebraically and disclosed as "C9-style series undo", but it does not exercise node-level separate `U'` evaluation/nonunit behavior; add to Sec. 5 surrogates.
13. **Scalar weight 225 in `Z(X)` is not reduced to `[0,27)`.** `arithmetic.tex` §8.1 says to use the same representatives for scalar integer weights modulo `M_0`; `225 mod 27 = 9`. Using unreduced `225` is still a valid integer lift and its height bound accounts for it, but it inflates `Z` and `U_Z` by a factor 25 relative to that representative convention. Harmless/transparent; optional cleanup.

### Bottom line
No math or implementation error changes any reported output, count, negative control, or the five-way reconciliation. The one substantive-looking note equation (item 1) and the zero-node explanation (item 2) should be corrected; the certification endpoint precision (item 9) and independence/test-design caveats (items 10-12) should be acknowledged; and the "genuine §8 node" shorthand should be read together with the explicit surrogate list plus items (i)-(iii) in §3.
