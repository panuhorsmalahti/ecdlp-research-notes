# Independent adversarial audit — `INTERVAL_PRODUCT_FAST_OPTION.md`

Audited: `INTERVAL_PRODUCT_FAST_OPTION.md`, `interval_product_fast_toy.py`, `interval_product_fast_output.txt`.
Method: full read; re-ran the toy; symbolic checks in sympy 1.14.0; independent numerical/support checks; cross-checked every table/value in the note against the captured output. Existing files were not modified.

## Bottom line

**The note and toy are substantively sound.** The five identities check out symbolically/numerically, the re-run reproduces the captured output exactly except the timing line, and every numeric table/statistic requested for verification matches. The central obstruction and the `M^2` preprocessing red flag are correct **within the stated materialized-nested-resultant model**, and the note is appropriately careful that this is not a universal lower bound and that no `O(n^(1/3))` ECDLP algorithm is claimed.

No fatal mathematical or computational error was found. There are minor documentation/accounting issues (two wrong section references, an unreproducible density example plus an inaccurate `>~98%` bound, loose `|J| ~ sqrt(L/2)` wording, heuristic memory/op counters, and a multiplicity wording point in the counting argument). None changes the bottom line or the complexity separation.

## Verified

### Re-run and output consistency

- `python interval_product_fast_toy.py` completed in ~0.20 s (`< 1 s`) and matched `interval_product_fast_output.txt` line-for-line except script-reported runtime (`0.19 s` captured vs `0.20 s` re-run). The toy is deterministic.
- Six fixtures verified: T101, T211, T1009, T2003, T4001, plus deterministic GEN10 (`p=1013, a=95, b=550, n=1031, G=(1,82)`, seed 20261215, attempts 10).
- `35` total M-cases; GEN10 has M=2..8 (`7` cases); T101 supports M<=4, T211 M<=5, T1009/T2003/T4001 all M=2..8 (`3+4+7+7+7+7=35`).
- Summary stats match: `35/35` exact target+control passes; `192` biquadratic checks (`32/32` per fixture × 6); translation `3/3`; product-tree `3/3`; S4 formula `50/50`; T1 interpolation off-grid `2/2` for each M=2..8.
- Output row/column ordering and all T1009 table values match the note.

### Identities

- **Biquadratic S3/F_i:** sympy confirms `F0(U-x(P+Q))(U-x(P-Q)) = S3(X,Y,U)` with the stated `F0=(X-Y)^2`, `F1=-2[(X+Y)(XY+a)+2b]`, `F2=(XY-a)^2-4b(X+Y)`; also confirmed S3 is symmetric in X, Y, U. `q_of_alpha` is the correct combination `F0(Z,x) alpha^2 + F1 alpha + F2`. Toy `192/192`.
- **Single-translation norm (1):** `Res_Z(h_I,q)/Res_Z(h_I,F0)` gives `prod_i (alpha-x(iG+T))(alpha-x(iG-T))` after cancellation of `prod_i (x_i-x_T)^2`; toy `3/3` on T1009. Nondegeneracy/finite-point conditions are stated.
- **Product-tree multiplicativity:** `F_{I1⊔I2}=F_{I1}F_{I2}` (and same for `h`) is exact; toy pointwise `3/3`.
- **Two-level BDFLS (2):** `Res_Z(h_I,E_J) = Delta_{I,J} h_{I+J}(alpha) h_{I-J}(alpha)` follows from `E_J(x_i)=F0(x_i,x_j)(alpha-x(i+j)G)(alpha-x(i-j)G)`; the code's index-system construction/assertions cover S minus `I` centers and a tail of length `<2b+1`, with `K_rem=K+tail`. Exact at all 4 targets/M for all 35 cases.
- **Three-level nested resultant (3):** `Res_Z(h_A,E_BC)/Delta_{A,BC}` is the double-sign product `prod_{a,b,c}(alpha-x(A_a+(B_b+C_c)))(alpha-x(A_a-(B_b+C_c)))`, with `Delta=Res(h_A,R_BC)^2 = prod F0`; exact against the direct signed product at all 4 targets/M. Controls pass in every case: plus root in S → direct 0; extraneous minus root `s_minus=M^2+M-1=A_0-(B_0+C_0)` → direct and two-level nonzero, three-level signed product 0; generic targets nonzero and distinct from direct.
- **S4 homogeneous quadratic resultant:** formula equals sympy's generic quadratic resultant and the 4×4 Sylvester determinant identically; toy `50/50` on nondegenerate scalars. Independent check on T1009: `S4 = (xa-xb)^4 (xc-u1)^2 (xc-u2)^2 · prod_{four sign classes}(alpha-x(±A±B±C))` passed `20/20` (`u1=x(A+B), u2=x(A-B)`). The S4 tower is therefore a valid four-sign-class nested construction.
- **T1:** bidegree ≤(4M,4M) from degree-4-per-variable S4; independent sympy computation on T1009 for M=2,3 gave `81` and `169` nonzero terms, deg V=deg W = `8`, `12`. Output terms `81,169,289,439,625,841,1089` for grid `(4M+1)^2`; recomputed slope `1.8767 → 1.88`; degree V/W = `4M`; off-grid interpolation `2/2` each M.

### Dimensions, tables, costs, red flag

- Verified sizes: `x_bc` table `M^2` (all distinct asserted); `R_BC` degree `M^2`; `D_BC` degree `2M^2`; `E_BC(alpha,Z)` degree `2M^2` (`2M^2+1` coefficients; generic density measured; `129/129` at T1009 M=8; `R_BC 65/65`); symbolic `E_BC(X,Z)` bidegree `(2M^2,2M^2)` → `(2M^2+1)^2 = Theta(M^4)` slots; `T1` `(4M,4M)` → `(4M+1)^2 = Theta(M^2)` slots; next tower stage degree `4M^2` in V.
- **T1009 M=8:** two-level `deg hI=deg DJ=deg EJ=22`, target ops `1773` (`620+1097+56`), preproc `2303` (`708+498+1097`), mem `45`; three-level `deg EBC=128`, target ops `20243` (`17790+2453`), preproc `6281` (`118+4926+1237`), mem `256` (`64+max(128,192)`), `ecAddsPre=64`, peak `E_BC=192`, peak `R_BC=128`. Every row of the note's T1009 table (M=2..8) matches the output, including the `604` target-op row at M=3.
- **Schoolbook slopes caveat:** all quoted T1009 slopes match output (`direct 3.00; 2lvl target 3.11; 3lvl target 3.56; 3lvl pre 3.21; 2lvl peak 1.63; peakE 2.00; mem 2.00; T1 1.88; degree proxies 1.36/2.18`). The stated asymptotics are right: two-level schoolbook target `O(b^2)=O(L)` (at M=8, `1773 > 1024` direct mults, so no practical speedup at toy size); three-level schoolbook evaluation dominated by the product tree `O(M^4)=O(L^(4/3))` plus Euclidean resultant `O(M^3)`, with fast-model `O~(M^2)=O~(L^(2/3))`; two-level fast model `O~(sqrt L)`. The note correctly warns finite-toy slopes do not establish large-size constants.
- **Counting obstruction:** in the materialized `J×K` intermediate model, each triple contributes at most 2 linear factors in `alpha` (or 4 with a second sign layer), so a degree-`L` product needs `|I||J||K| >= L/2` (or `L/4`). Then `t=max(|I|,|J||K|)` satisfies `t^2 >= |I||J||K|`, giving `t >= sqrt(L/2)` (or `sqrt(L/4)`). Balanced `M×M×M`: `|J||K|=M^2=L^(2/3) > sqrt(L/2)` for M≥2, strictly worse than two-level `Theta(sqrt L)`; optimum `t=Theta(sqrt L)` recovers square-root complexity. The note explicitly labels this model-specific, not an unconditional lower bound.
- **Red flag:** CODEX_NEXT_IDEAS Direction 1 explicitly disqualifies an `M^2` pairwise-translate table (lines 220, 799–801). At `L=n`, `M=n^(1/3)`, the three-level setup's `M^2=n^(2/3)` table/`R_BC` (and `E_BC` per-target degree `2M^2`) violates the `O~(M)`/no-`M^2`-table requirement and exceeds `sqrt n`. The toy charges this in `ecAddsPre`/`preproc_ops`/memory; it is not hidden/free. The note never claims an `O(n^(1/3))` or sub-rho algorithm (Sec. 0, Sec. 5; output footer confirms).

## Errors / corrections (minor, non-fatal)

1. **Wrong cross-references in the note.**
   - Line 40–41 says the counting obstruction is in “Section 3”; it is actually in **Section 2 (Cost accounting, lines 271–292)**. Section 3 is Toy results.
   - Line 253 says schoolbook costs are “reported separately in Section 4”; they are actually in **Section 3 (Toy results / Measured scaling caveats, lines 365–387)**. Section 4 is Relation to existing workspace notes.
   - Line 63’s reference to Section 5 is correct.

2. **Density example and `>~98%` claim (lines 342–345) are not supported by the captured output.**
   - `32/33` does not appear anywhere in `interval_product_fast_output.txt`; likely a typo for `33/33` or from an unrecorded run.
   - The only non-full coefficient row is T211 M=3 `E_BC`: **`18/19` (94.74%)**, which contradicts “always `>~98%` of the generic full count.” The only other non-full count is T1 at M=5: `439/441` (99.55%). All `R_BC` rows are full.
   - Suggested correction: cite `18/19` (T211 M=3) and `439/441` (T1 M=5); say coefficients are generically full with isolated drops, minimum `18/19` at M=3, and `>=99.5%` in larger tested rows.

3. **`|J|=b ~ sqrt(L/2)` wording (note lines 148–149 and output summary line 217).**
   - The actual scan minimizes `max(K, 2b, Krem)`; T1009 M=8 selects `b=11, K=22, 2b=22, tail=6, Krem=28`, whereas `sqrt(L/2)=16` and `sqrt(L)/2≈11.3`. Selected `b` is closer to `sqrt(L)/2` (or balances `2b` with `K`), not `sqrt(L/2)`. Only `b=Theta(sqrt L)` and `deg E_J=2b=Theta(sqrt L)` are supported; the table itself is exact. (Choosing `b≈sqrt(L/2)` still gives `O(sqrt L)`, so the big-O claim stands; fix the summary wording.)

4. **Fast-model work wording (line 239).**
   - “building it from the `M^2` quadratics takes `Theta(M^2)` fast-model work” should be `Theta~(M^2)`/`O~(M^2)`; fast multiplication/product tree has polylog factors. The `Theta(M^2)` coefficient/output/live-storage statements are exact.

5. **`mem` and `ops` are accounting proxies, not exact totals (code lines 829–878; note lines 336–340).**
   - `two_memory = max(peak_hI, peak_DJ, peak_E, K, b, Krem)` and `three_memory = len(xBC) + max(peak_RBC, peak_E)`; e.g. T1009 M=8 `256 = 64+192`. These omit some simultaneously live objects (e.g. `hA`, full point coordinates/y’s, working temporaries), so “peak live field elements” should be qualified as a coarse proxy. The quoted numbers do match the code’s definition.
   - The schoolbook op counter excludes EC additions/inversions (disclosed) and also does not count `q_of_alpha` coefficient construction; it is an implementation-specific proxy, not total field arithmetic. It is adequate for the relative/identity checks and does not affect the asymptotic conclusions.

6. **Counting wording should be by factor multiplicity, not “distinct x-values of S” (lines 275–280).**
   - If the interval crosses `n/2`, x-coordinates repeat (`x(P)=x(-P)`), so distinct roots of `F_S` are fewer than `L`, while the polynomial has degree `L` with multiplicity. Replace “at most Theta(1) distinct x-values of S per triple” with “at most 2 (resp. 4) linear factors in `alpha` per triple, counting multiplicity, so matching the degree-`L` product requires `2|I||J||K|>=L` (resp. `4|I||J||K|>=L`).” The inequality and all conclusions are unchanged and now rigorous even in the duplicate-x edge case.
   - Also, the edge note (lines 304–305) mentions only T1009 M=8 crossing `n/2`; other tested cases also cross it (e.g. T101 M=4 `S=[21,84], n/2=53.5`; T211 M=5 `S=[31,155], n/2=113.5`; GEN10 M=8 `S=[73,584], n/2=515.5`). All exact multiset checks pass, so this is a documentation omission only.

7. **Minor wording/table clarifications (optional).**
   - S4 test “50/50 on nondegenerate random points” (line 228–229) actually draws random **field scalars** `(xa,xb,xc,alpha)`, not curve points; the formula itself was verified symbolically as the homogeneous resultant.
   - Table line 213 says `x_bc` table is “`M^2` points / `M^2` field elements”; the toy stores only x-coordinates (`M^2` elements), so full points would be `2M^2` elements. Not material to the red-flag argument.
   - “Proved/exact” degree statements for `R_BC`/`E_BC`/`T1` are generic/non-vanishing-leading-coefficient statements confirmed at toy scale; special targets with `alpha=x_bc` or special curves can drop degree. Section 5 already classifies density/distinctness as empirical, which is the right scope.

## Summary

- **Pass on all requested mathematical checks:** S3/F_i, translation norm, product-tree, two-level BDFLS, three-level resultant/double-sign, S4 formula/tower, degree/dimension claims (including `E_BC` degree `2M^2`, `T1` dense `(4M+1)^2`), counting bound `t >= sqrt(L/2)` / `sqrt(L/4)` and balanced-worse conclusion, `M^2 = n^(2/3)` preprocessing red flag, and absence of any `O(n^(1/3))` claim.
- **Pass on toy reproduction and statistics:** output matches byte-for-byte except runtime; all counts (`6` curves incl. GEN10 M=2..8, `35/35`, `192`, `3/3`, `3/3`, `50/50`, `2/2` per M, T1 terms/slope `1.88`, T1009 M=8 row values) verified.
- **Corrections needed in the note:** two wrong section references; density example `32/33` and `>~98%` claim; loose `|J|~sqrt(L/2)` wording; `Theta(M^2)` fast-model work → `Theta~(M^2)`; label memory/ops as proxies; state counting by multiplicity. These are documentation/accounting refinements, not defects in the identities or in the square-root-vs-`M^2` obstruction.
- **Scope:** finite exact toys only (`p<=4001`, `M<=8`, `L<=512`), whereas Direction 1 requested M up to 32; generic density/distinctness and measured slopes are empirical at small M. The note states this limitation clearly; the obstruction is a conditional/model-specific counting result, not a proof against non-resultant methods, consistent with the note’s own framing.
