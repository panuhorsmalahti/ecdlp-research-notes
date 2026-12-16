# C11_HEIGHT_ACCOUNTING_AUDIT.md

**Scope.** Independent audit of `C11_HEIGHT_ACCOUNTING_OPTION.md`, `c11_height_accounting_toy.py`, and `c11_height_accounting_output.txt` (RESEARCH_LOG Sec. 382), checked against `C11_SECTION8_ORACLE.md` / `c11_section8_oracle.py` / its output, Zhang's official TeX in `temp/opencode/zhang_tex\` (`arithmetic.tex`, `lifting.tex`, `search.tex`, `cost.tex`, `shells.tex`), and `CODEX9_INTERPOLATION_OPTION.md`. Only this audit file was created; no existing file was modified.

## Verdict

**Core height accounting, polynomial reconstruction, prime/CRT counts, scheme validation, and stopping-rule conclusion: PASS.** All key numbers in Tasks 1–2 reproduce independently. **Ellipsoidal-control numerics: FAIL as reported** — the script's `jacobi_eig` uses the wrong `atan2` sign, so the two-expensive-base ellipsoid values in the script output, OPTION table/summary, and RESEARCH_LOG Sec. 382 are wrong; the qualitative domination conclusion survives with corrected (even larger) values, but the affected numbers and the "save log2 51" label must be corrected. Overall: **PASS WITH REQUIRED CORRECTIONS** (no change to the STOP decision or to the toy-only/no-ECDLP-claim framing).

---

## 1. Rerun and reproducibility

- Reran `python -u c11_height_accounting_toy.py`: **356 passed, 0 failed**; output 231 lines; peak tracemalloc 147.831 KiB (matches). Runtime on this host: **2.8097 s** (second timing run 2.7958 s) vs saved 2.1467 s; acceptable machine variance, well under limits.
- Diff against `c11_height_accounting_output.txt`: exactly 26 differing lines, all wall-clock timings or timing-derived summaries. Every deterministic count, polynomial statistic, bound, prime list, skipped-root list, CRT result, and assertion line is identical.
- Wall-clock timings are **not deterministic** (saved vs rerun: S1 0.0828→0.1401 s, S3e 0.0276→0.0456 s, saved aux gap 0.0552→0.0945 s, unfolded 2430-term loop 0.1742→0.1922 s, ellipsoid 3.18→4.75 ms, total 2.1467→2.8097 s). The output caption "deterministic runtime" and OPTION "deterministic total runtime" should be read as deterministic **counts**, not deterministic timings.

---

## 2. Task 1 — fixture, norms, bounds, polynomials (independently reproduced)

### 2.1 Fixture and exponent/degree accounting

Recomputed from definitions, independent of the script:
- Ring `R=(Z/27Z)[X]/(X^3+2X^2+1)`, `p=3,e=2,m=3,M0=27`, cleared shell table `a=(3,0,1,0,2)`, one-level shell sum 15, two-level scalar 225. Outer box 60 points, support 30 (`+18/-12`), off-support 30; `P∈[-6,4]`, `E∈[-1,6]`, support `P∈[-2,4]`, support `E∈[0,6]`; `s_P=7`, `s_E=2`, `E*=6`; off-support `E=-1`: 8; support `P<0`: 10.
- Bases at `λ*=X`: `U=[1,1,3]` (`||U||1=5`), `λ=[0,1,0]` (`||λ||1=1`), `λ^{-1}=[0,25,26]` (`||·||1=51`), centered inverse `[0,-2,-1]` (`||·||1=3`). All exact.
- Support exponent maxima: `e_U=P+7` max **11** at `(1,-2,-2)` (support min `e_U=5`); `e_L=E+2` max **8** at `(-1,-2,-2)` and `(-1,2,1)`; `e_linv=2` constant; `W=11+8+2=21`; actual max total exponent sum on domain is 20≤21. Positive budget support-only `max(e_U+E)=16`; individual degrees `Dmax_oracle/centered=max(2e_U+(E+2)+4)=33`, `Dmax_support=max(2e_U+E)=27`; uniform `D_Z=(m-1)W=42` (oracle/centered) and `2·16=32` (support). All match.

### 2.2 Bounds and actual heights

Independently rebuilt all three integer polynomials and verified:
- `Z_oracle`: deg 33, max coeff `4,865,525,206,425` (`log2=42.1457`, 43 b), `||Z||1=36,646,882,029,900` (`log2=45.0588`), 4 zero low coefficients (`X^0..X^3`).
- `Z_centered`: deg 33, max `17,101,374,075` (`log2=33.9934`), `||Z||1=126,811,278,900` (`log2=36.8839`).
- `Z_support`: deg 27, max `1,923,630,525` (`log2=30.8412`), `||Z||1=14,090,746,500` (`log2=33.7140`), no zero coefficients.
- All three reduce mod `(27,f~)` to `(0,9,0)`. `Z_oracle−Z_centered` is coefficientwise divisible by 27. `Z_oracle−Z_support` is **not** coefficientwise divisible by 27 but reduces to zero mod `(27,f~)` (λ·λ^{-1} relation). Direct ring sums: full signed domain, support shifted, and support-only all give `(0,9,0)`. `H_can=[(19,0,0),(0,12,0)]`, `9·H_can=[(9,0,0),(0,0,0)] mod 27`, late `/9 mod 3` gives `[(1,0,0),(0,0,0)]`.
- Bounds recomputed exactly from formulas:

| Bound | Value | log2 | Matches |
|---|---:|---:|---|
| `U_pub=5^7·27^2·81^21` | 681872153756852533272765428084119323440738203125 | 158.9001 | yes (159 b; outer-only s=3 variant 149.6124) |
| `U_or=225·30·5^11·1^8·51^2` | 857263183593750 | 49.6067 | yes |
| `U_or_sum=225·51^2·Σ5^eU` | 40479281718750 | 45.2022 | yes |
| `U_cent=225·30·5^11·3^2` | 2966308593750 | 41.4318 | yes |
| `U_cent_sum=225·9·Σ5^eU` | 140066718750 | 37.0273 | yes |
| `U_supp=225·30·5^11` | 329589843750 | 38.2619 | yes |
| `U_supp_sum=225·Σ5^eU` | 15562968750 | 33.8574 | yes |

- Validity: `U_or`, `U_or_sum` bound `Z_oracle`; `U_cent`, `U_cent_sum` bound `Z_centered`; `U_supp`, `U_supp_sum` bound `Z_support` (all ≥ max coeff and ≥ L1 norm). Centered bounds are indeed invalid for un-rewritten `Z_oracle` (`U_cent_sum` and `U_cent` < `Z_oracle` max and L1). Submultiplicativity/triangle-inequality derivation is correct and is a valid refinement of arithmetic.tex (8.1).

Minor prose issue: OPTION §1.3 writes the oracle shift as `λ^{E+s_E}λ^{-E}`; the actual identity/script is `λ^{E+s_E}(λ^{-1})^{s_E}=λ^E`. The parenthetical "(min e_U=5)" for why `Z_oracle` has four zero low coefficients is true but not the mechanism (the `λ^{E+2}(λ^{-1})^2` factor forces degree ≥4); neither affects any computation.

---

## 3. Task 2 — auxiliary primes, CRT, rewrites (independently reproduced)

Independent prime/threshold/product/count recomputation matches all schemes; key ones:

| Scheme | D, sumdeg, threshold | Primes | Product log2 / margin over `2U` | X-pts | Outer terms | Table entries (pow+log) | CRT reg bits |
|---|---|---|---|---|---|---:|---:|---:|
| S0 published uniform | 42, 5, `ell>49` | 24, `[53..167]` | 160.0997 / +0.1996 | 1032 | 30,960 | 5148 (2562+2586) | 7237 |
| S1 oracle individual D42 | 42, 5, `ell>49` | 9, `[53..89]` | 55.1015 / +4.4948 | 387 | 11,610 | 1261 (626+635) | 2498 |
| S3e support term-sum D27 | 27, 3, `ell>32` | 7, `[37..61]` | 39.0892 / +4.2318 | 196 | 5,880 | 675 (334+341) | 1171 |

- S1 product `38,655,288,426,304,091` and counts 9 primes / 387 X-points / 11,610 terms / 1261 entries exactly reproduce C11-04 output. S3e product `584,803,025,179 > 2·U_supp_sum=31,125,937,500`; threshold `ell>32` ensures ≥D+1 nonroots (sumdeg 3, ell=37 gives ≥34≥28).
- Independently recomputed all intermediate schemes too (S1D/S1e/S2/S2D/S2e/S3D/S3u, failed-candidate/post-hoc lists): prime lists, products, log2s, X-points, outer terms, table entries and CRT bits all match. CRT bit formula matches cost.tex §4 `O((D_Z+1)(log2(2U_Z)+log2(ell_max)+1))`, evaluated without the asymptotic O-constant.
- Percentages: 24→7 primes = **−70.833%**; 1032→196 X-points and 30,960→5,880 outer terms = **−81.008%** each; vs S1: 9→7 primes = −22.2%, 387→196 X-points and 11,610→5,880 terms = **−49.354%**. All stated 70.8/81.0/49.4 figures correct.
- Consistency of bases/bounds/evaluators: S0/S1/S1D/S1e use oracle bases and evaluate `Z_oracle` under `U_or`/`U_or_sum`/`U_pub`; S2/S2D/S2e use centered inverse and evaluate `Z_centered` under centered bounds; S3D/S3e use support-only bases `(U,λ)` and evaluate `Z_support` under support bounds. Each polynomial reduces to `(0,9,0)`. Independent end-to-end S3e run from scratch (7 primes, 28 points each, primitive logs, interpolation, signed CRT) recovered `Z_support` coefficientwise and reduced to `(0,9,0)`.
- Failed-candidate control independently reproduced: centered 7-prime product `1,058,967,640,189` (log2 39.9458) with oracle evaluator and D=33 yields **12/34 coefficient mismatches** (indices 19–30), and product `< 2·max|coeff(Z_oracle)|`. Post-hoc support max gives 6 primes `[37,41,43,47,53,59]`, 168 X-points; correctly excluded as non-a-priori. Rewrite/evaluator synchronization requirement is real and correctly flagged.
- **Scope caveat (not a numerical error):** `U_pub` is the arithmetic.tex (8.1) formula instantiated on the *reduced toy fixture* with the toy shifts `s_P=7,s_E=2` giving `W=21`, `C=2,s=7,h=2`, collapsed shell scalar 225; it is not the paper's full shifted-pair `J_0=C^2+1` local term or full Tate/net system. "Published uniform bound" is a valid toy instantiation and comparison baseline, not an end-to-end paper-pipeline benchmark.

---

## 4. Task 3 — joint/ellipsoid analysis and controls

### 4.1 Actual bases and repeated/simultaneous controls (verified)

Independent numpy eigensolver/secular-equation solve (plus scipy SLSQP spot checks) reproduces the actual-bases results:
- Actual bases at `λ*`: individual objective `11w_U+8w_L+2w_λinv = 36.8861` bits; exact joint max over 30 support points equals 36.8861 (same point `(1,-2,-2)`); support-split Löwner ellipsoid max equals 36.8861; full-box ellipsoid 38.9997. Adding `log2(30·225)=12.7203` gives **49.6067 bits**, zero joint savings. Reason is exact: `w_L=log2 1=0` and `λ^{-1}` exponent is constant 2, so only varying `e_U` matters.
- Simultaneous-small-bases control: ind=exact=ell_supp=42.9758, ell_full=46.5322, saving 0. Correct.
- Repeated-U split (`e1=νk−l+4`, `e2=2l+2`, both ≥0 on support, `e1+e2=eU`): max e1=9, max e2=4, sum 13 vs merged max 11; individual 30.1851, joint/merged/ell_supp 25.5412, ell_full 27.6548, saving **4.6439 bits = 2 log2 5 = log2 25**. Correct; this is an overcount from artificially splitting one shared base, not a genuine gain between distinct bases (paper shares lifts).

### 4.2 Two-expensive controls: exact maxima right, ellipsoid values wrong

Exact joint maxima/savings verified:
- Weight `w_V=log2 3` on `e_L`: individual 38.2209, exact joint 36.6359, saving **1.5850 = log2 3**; argmax remains `(1,-2,-2)` (`e_U=11,e_L=7`).
- Weight `w_V=log2 51` on `e_L`: individual 70.9206, exact joint 66.2768, saving **4.6439 = log2 25 = 2 log2 5**, *not* `log2 51` (=5.6724). The argmax shifts to `(-1,-2,-2)` (`e_U=9,e_L=8`), giving up 2 units of `5` to gain 1 unit of `51`. OPTION §0 item 3 and RESEARCH_LOG Sec. 382 ("save log2 3 / log2 51 exact joint max") mislabel this saving; table entries showing 4.6439 are numerically right.

**Script bug (confirmed):** `jacobi_eig` (script lines 617–646) sets `phi = 0.5*atan2(2*apq, aqq-app)`, the wrong rotation sign for its update convention. For test `[[2,1,0],[1,2,1],[0,1,2]]` it returns eigenvalues `[0.826,2.00004,3.1739]` vs true `[0.586,2,3.414]` and `V^T B V` is not diagonal. With `w_V=0` the l-coordinate decouples and the remaining 2×2 block has equal diagonals, so the bug happens not to affect actual/repeated/simultaneous values; with `w_V>0` it corrupts all trust-region results.

Reported vs true Löwner-ellipsoid maxima (objective bits; exact support points max over boxes A/B, full box):

| Control | Reported ell_supp | True ell_supp | Reported ell_full | True ell_full |
|---|---:|---:|---:|---:|
| two-expensive `w_V=log2 3` | 39.5975 | **40.1333** | 39.5460 | **46.5508** |
| two-expensive `w_V=log2 51` | 79.5006 | **80.4714** | 86.9674 | **96.8510** |

The reported values are not even certified values of the objective at the script's own returned witnesses: e.g. for `w_V=log2 3`, support-B reported 39.5975 while actual `F(z)=40.0259` and true ellipsoid max 40.1333; full-box reported 39.5460 while `F(z)=41.3723` and true max 46.5508. Similarly `w_V=log2 51` support-A witness gives `F(z)=79.8478 > reported 79.3941`. The script assertions only check `ell_supp >= exact_val` and boundary constraint; they do not check `F(z) <= reported_val` or eigen-residual, so the defect escaped.
- **Qualitative consequence unchanged:** both true support-split ellipsoid maxima still exceed individual maxima: `40.13 > 38.22 > 36.64` and `80.47 > 70.92 > 66.28` bits. Ellipsoid relaxation remains dominated, so the STOP decision for expensive joint/ellipsoidal optimisation is still valid. Correct the table/summary/output/log numbers and the false phrase "valid upper bound 39.5975" in OPTION §2.3.
- Required fix: negate the angle argument (`atan2(-2*apq, aqq-app)` or equivalent) and add assertions comparing returned `z`'s objective and `||V^T B V - diag(lam)||`, then regenerate output and downstream notes.

### 4.3 Cost/timing claims and scope/overclaim check

- Qualitative cost conclusion robust across saved and rerun runs: cheap folded overhead (norm+domain+folded term-sum) 0.00082–0.00095 s is far below S1→S3e auxiliary saving 0.0552–0.0945 s; naive 2430-term unfolded enumeration 0.1742–0.1922 s exceeds the saving in both; ellipsoid ~3.2–4.8 ms per 3-box call for 0 bits on actual bases. However timings are single-run Python wall-clock, not deterministic; the 0.00082 s "cheap overhead" also excludes integer-Z build/rewrite setup (~4–10 ms per variant in saved run, still below the 55 ms saving). Present as indicative toy measurements, not a cost theorem.
- Overclaim/scope check: the note is generally disciplined (explicit TOY labels, reduced-fixture gaps, no `O(n^{1/3})`, practical-ECDLP, subexhaustive, or leading-constant claim). Asymptotic `D_*` statements match cost.tex/search.tex and CODEX9: individual accounting only changes `D_Z`, `log U_Z`, prime count, X-points, CRT bits inside `D_*`-level hidden factors; leading clock `D_*(Y^10+Y^6 n^{d/2})` and leading `L`-constant `sqrt(12)` unchanged. Savings depend explicitly on fixture-specific facts (monomial `λ*=X`, `s=7` shift, centered inverse, support-only removal of `λ^{-1}`, shell factorization 225); the stage decomposition S0→S1→S1D→S2D→S3D→S3e is appropriate, and the rewrite-consistency warning is essential and verified by the 12/34 control. Keep "published uniform bound" explicitly labeled as the toy-instantiated (8.1) bound with reduced shifted-pair budget W=21, not the full Zhang calibrated pipeline.

---

## 5. Corrections required before citing as final

1. Fix `jacobi_eig` sign in `c11_height_accounting_toy.py`, rerun (expect same 356/356 plus stronger ellipsoid assertions), regenerate `c11_height_accounting_output.txt`.
2. Update OPTION §0 item 3, table §2.3, §2.3 narrative, and RESEARCH_LOG Sec. 382 with corrected ellipsoid values (`40.1333/46.5508` and `80.4714/96.8510`) and correct second saving label to `log2 25` (`2 log2 5`), not `log2 51`.
3. Optional text fixes: `λ^{E+s_E}λ^{-E}` → `λ^{E+s_E}(λ^{-1})^{s_E}`; "deterministic runtime" → deterministic counts / machine-dependent timings; clarify `U_pub` as toy instantiation with W=21.

**Bottom line:** the height/CRT accounting core (Tasks 1–2) and the actual-fixture zero-saving + repeated-base + failed-candidate results are independently confirmed; the stopping rule stands. The two-expensive-base ellipsoid numbers in the script/output/OPTION/log are numerically incorrect due to the Jacobi bug and must be regenerated, though the domination verdict itself is unchanged. No `O(n^(1/3))`/ECDLP/asymptotic-leading claim was found in the audited deliverables.
