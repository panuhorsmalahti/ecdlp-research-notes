# Independent adversarial audit — `CENTRAL_EXTENSION_CHORD_OPTION.md`

**Audit date:** 16 Dec 2026
**Files audited:** `CENTRAL_EXTENSION_CHORD_OPTION.md`, `central_extension_chord_toy.py`, `central_extension_chord_output.txt`, `RESEARCH_LOG.md` Sec. 215.
**No existing file was modified.** This audit file is the only new workspace file.

## Verdict in one paragraph

**The exact algebra, the reproduced diagnostics, and the negative/stopped verdict all stand.** A direct rerun of `python central_extension_chord_toy.py` exited 0 in 49.72 s (recorded 50.84 s) and reproduced all 110 output lines exactly except the runtime line. Independent recomputation confirmed the key ranks, the E23 K22 dual certificate (with one denominator typo: **465**, not 466, degree-<=2 monomials), the K33 claim, and all geometry/tangency/line-uniqueness checks. The E11/E17 rank-1 survivors are genuine normalized symmetric cocycles that recover `k`, but they are exactly `c_carry` reconstructed by unrestricted lookup tables of length `Theta(p)` (plus a length-`n` point table on E11), fitted using exact scalar labels/exhaustive orbit tables. That is the circular table-lookup object rejected by the pre-registered cost/stopping rule. E23 `r=1` is exactly infeasible by a valid certificate; `r=2,3` are correctly left unresolved and marked inconclusive. No `O(n^(1/3))`, sub-rho, or ECDLP claim is present or supported. Several minor wording/reproducibility errors are listed below; none changes the verdict.

---

## 1. Exact central-extension theory (verified)

All five fixtures have prime `n in {13, 11, 31, 107, 227}` (and prime `p`), odd, with `E(F_p) = <G>` of prime order `n`. Hence every nonidentity point has exact order `n`, `F_n = Z/nZ` is a field, and division by nonzero `Lambda_c(G)` is legitimate.

- **Symmetric normalized 2-cocycle and star law.** For `(P,u)*(R,v)=(P+R,u+v+c(P,R))`: `(O,0)` is the identity because `c(P,O)=c(O,P)=0`; commutativity is exactly symmetry; associativity is exactly `c(P,R)+c(P+R,S)=c(R,S)+c(P,R+S)`; `(-P,-u-c(P,-P))` is the inverse. Thus `A_c = H star F_n` is a finite abelian group and a central extension of `H = E(F_p)` by `{O} x F_n ~= Z/nZ` (kernel exponent `n`). Correct.
- **`Lambda_c` is a homomorphism.** Unrolling gives `[n]_star(P,0) = (O, sum_{m=1}^{n-1} c(mP,P)) = (O, Lambda_c(P))`. Since `A_c` is abelian, `[n]` is a homomorphism:
  `[n]((P,0)*(R,0)) = (O, n c(P,R) + Lambda_c(P+R)) = (O, Lambda_c(P+R))`
  and also
  `[n](P,0)*[n](R,0) = (O,Lambda_c(P))*(O,Lambda_c(R)) = (O, Lambda_c(P)+Lambda_c(R))`.
  Using `n c(P,R)=0` in `F_n` and `c(O,O)=0`, this gives `Lambda_c(P+R)=Lambda_c(P)+Lambda_c(R)`. Signs are consistent.
- **Extraction.** For `Q=[k]G`, `Lambda_c(Q)=k Lambda_c(G) mod n`, so for `Lambda_c(G)!=0` (a unit because `n` is prime), `k=Lambda_c(Q) Lambda_c(G)^{-1} mod n`. Correct sign and exact `O(log n)` star operations. `Lambda_c(G)!=0` is equivalent here to a nonsplit/cyclic `Z/n^2` extension; coboundaries have `Lambda=0`.
- **Coboundary.** `c_f(P,R)=f(P)+f(R)-f(P+R)` with `f(O)=0` is symmetric, normalized, satisfies the cocycle identity, and `Lambda_{c_f}(P)=sum_{m=1}^{n-1}[f(mP)+f(P)-f((m+1)P)] = f(P)-f(nP)+(n-1)f(P)= n f(P)=0`. Correct; the isomorphism `(P,u)->(P,u+f(P))` to the split product checks.
- **Carry cocycle.** `c_carry(P_i,P_j)=floor((i+j)/n)` is symmetric, normalized, and its cocycle defect telescopes to `floor((i+j+k)/n)`, so it vanishes on all `n^3` triples. The binary check in the script passed all fixtures (`violations=0`). `Lambda_carry(P_i)=sum_{m=1}^{n-1} floor(((mi mod n)+i)/n) = i mod n`, verified for every `i`, with `Lambda_carry(G)=1`; the extension is the nonsplit cyclic `0 -> Z/n -> Z/n^2 -> Z/n -> 0` (under `(i,u)->i+n u mod n^2`). Extraction recovers `k=37` on T101 and `k=73` on T211; small fixtures use the arbitrary diagnostic target `k=4`.
- **Chord sign conventions.** For a triple `i+j+k=w n` (`w in {1,2}`), `c_carry(i,j)=floor((i+j)/n)=w-1` for all three pair choices. The reconstruction `c(i,j)=u_i+u_j+u_k+L(m,h)-1` matches `w-1`; vertical pairs `i+j=n` get `1=c_carry(i,j)`, identity pairs get 0. Equation `(C) w=u_i+u_j+u_k+L(m,h)` is consistent with this. No sign error found.

---

## 2. Re-run and numerical reproduction

Command run directly from `workspace`: `python central_extension_chord_toy.py` (output captured to a temp file outside the workspace). Exit code 0; runtime `49.72 s` versus recorded `50.84 s`. All 110 lines matched the recorded `central_extension_chord_output.txt` except the runtime line.

Verified numbers (all match the note and output):

| Item | Result |
|---|---|
| Triple counts | E11 28, E17 20, E23 160, T101 1908, T211 8588 |
| Repeated/tangent | 12, 10, 30, 106, 226 |
| Distinct | 16, 10, 130, 1802, 8362 |
| Vertical nonidentity | 0 on all five |
| Unique lines / collisions | `T / 0` on all five |
| 16-feature constraint rank | 16/16 on all five; with carry rank 16, kernel 1; carry not in 16-feature span (eval rank 16->17) |
| Lookup ranks, 2-proj | E11 26->26, E17 20->20, E23 73->74, T101 305->306, T211 645->646 |
| Lookup ranks, 4-proj | E11 28->28, E17 20->20, E23 117->118, T101 505->506, T211 1065->1066 |
| E11/E17 survivor cocycle check | symmetry 0, normalization 0, all-`n^3` cocycle violations 0, mismatch vs `c_carry` 0, `Lambda(G)=1`, `k=4->4` |
| E23 K22 certificate | 510 K22s; coefficient rank **462/465** (not 466); constant `1` in span; support 443; exact identity verified |
| E23 r=0 | rank `[A_u]` 29 -> `[A_u|w]` 30, infeasible exact |
| E11 r=0 / E17 r=0 | 11->12 / 9->10, infeasible exact |
| Controls | generator `[2]G` and coordinate scaling ranks preserved; planted rank-1/2/3 witnesses verified on all 160 E23 rows; altered random RHS diagnostic reported; z3 `r=2,3` returns `unknown(timeout)` and is marked inconclusive |

Independent recomputation (separate temp scripts, not using the toy's linear-algebra helpers) confirmed:

- Geometry: repeated-point tangent slopes, all three points on each line, `w-1=c_carry` on all pair choices, `unique_lines=T`, `vertical=0`; `rank(A_u)=n-2` on **all five** fixtures (including T101 rank 105 and T211 rank 225, where the toy does not actually compute it).
- E23 independent build: `160` triples, `23x23` slope/intercept keys, **465** degree-`<=2` monomials in 29 variables (`1+29+C(30,2)=465`), `510` K22 minors, rank `462`, `1` in the row span, a verified certificate with support `443`.
- K33 independent build: `66` K33 subgraphs, `66` cubic minors linearly independent (`rank 66` in the 4960-dimensional degree-`<=3` monomial space), constant `1` **not** in their span. The claim is true, but see correction 2: the toy script only prints it, it does not compute it.
- E11/E17 independent lookup ranks, including the augmented-rank behavior: E11 2-proj `(rank 26; original aug 26, perm aug 27, random aug 27)`, E11 4-proj `(28; 28,28,28)`, E17 both `(20; 20,20,20)`.

---

## 3. Feasibility / minimum-rank formulation and certificate

- **Rank-<=r partial completion:** `a_m.b_h = w_t-u_i-u_j-u_k` on specified `(m,h)` entries is equivalent to completing the partially specified slope/intercept matrix to rank `<=r` over `F_n`; unspecified entries are then determined by the bilinear form. Exact for a field and `n` prime.
- **r=0:** `rank([A_u|w])=rank(A_u)` is the exact RREF test; E11 (11->12), E17 (9->10), E23 (29->30) are infeasible under all verified independent ranks.
- **E11 r=1:** the explicit potential `u_1=0`, `u_2..u_12=[3,4,8,2,0,4,0,5,0,8,11]` plus `factor_rank1` gives factor tables verified on all 28 rows; `check_full_binary_cocycle` then checks symmetry, normalization, all `13^3` cocycle identities, equality with `c_carry`, and extraction. Minimum rank is exactly 1; `r=2,3` feasible by monotonicity.
- **E17 r=1:** bipartite graph has 9 components and cyclomatic number `20-14-15+9=0` (forest). All `z=w` entries are `1` or `2` mod 11, hence nonzero, so forest propagation from a nonzero root is constructive and the script verifies all 20 rows plus the full `11^3` cocycle check. Minimum rank exactly 1.
- **E23 r=1 certificate:** gauge `u_1=0` uses `z_t` invariant under `u_i->u_i+alpha i` because `i+j+k=0 mod n` on triples. For every fully specified K22, rank `<=1` forces its 2x2 minor `z_11 z_22 - z_12 z_21=0`. The script solves `M^T y=e_0` over `F_31` and verifies `sum_i y_i minor_i = 1` as a polynomial identity in `F_31[u_2,...,u_30]` (support 443). Evaluating at any `u` would give `0=1`; exact infeasibility of `r<=1` follows. This is a valid dual obstruction proof.
- **Controls:** planted rank-1 potentials/factors make all K22 minors vanish at the planted point and correctly return "1 in span = False"; planted rank-2/3 tables verify the planted RHS on all 160 rows (diagnostic only, not the original RHS; correctly marked). Altered random RHS is marked as non-cocycle/diagnostic. z3 `r=2,3` timeout is marked inconclusive, not a proof.
- **E23 r=2,3:** correctly left undecided; exact knowledge is `min rank >= 2`. The note does not claim infeasibility.

---

## 4. Cost, labels, lookup tables, and stopping rule

- **Exact vs partial labels:** the toy uses exact full scalar/orbit labels `P_i=[i]G` for all points and all triples; the RHS `w(i,j,k)` is built from these labels, and the survivors' factor tables are fitted to that scalar-labelled RHS. No partial-label variant is attempted or claimed. The positive control's target `k` on T101/T211 is obtained from a full orbit-table lookup (`point_log`), so it validates the extraction theorem but is not an ECDLP algorithm; the note says exhaustive orbit tables are diagnostic only and makes no ECDLP claim.
- **E17 nuance:** with `u=0`, evaluation of the rank-1 survivor needs only publicly computable line slope/intercept `(m,h)` and two tables `a_m,b_h` of length at most `p`; it does **not** need a point-potential table at evaluation time. Nevertheless, the tables have `Theta(p)~Theta(n)` entries, were constructed from scalar-labelled triples/exhaustive orbit data, and storing/constructing them costs `Theta(n)`, far above `B^{1+o(1)}=n^{1/3+o(1)}`. E11 additionally needs a length-`n` point-potential table. So the rejection is correctly on **construction/storage cost and circular label dependence**, not on associativity.
- **No hidden compact evaluator:** the note explicitly rejects lookup tables, states no compact arithmetic formula was found, and makes no `O(n^(1/3))`, sub-rho, or practical ECDLP claim. The cost criterion `C_build + O(log n)(C_c+poly(log n))`, with `C_build+C_c <= B^{1+o(1)}`, is the Codex criterion (`poly(log n)` vs `poly(b)` is equivalent up to constants since `b=Theta(log p)=Theta(log n)`). The lookup tables fail it by a polynomial factor, not merely by a log factor.
- **Stopping rule:** pre-registered conditions (2) unrestricted lookup functions, (4) exhaustive scalar labels/recovery, and (5) no structural formula are genuinely triggered by E11/E17 and the E23 r=1 obstruction. Conditions (1) (rapidly growing rank) and (3) (reconstruction fails associativity) are explicitly not met; the note honestly reports that. The stop verdict does not rely on overclaiming E23 `r=2,3`.

**Conclusion on verdict:** the negative/stopped verdict **stands**. The exact extraction theorem is real and correctly verified, but the only reconstructed cocycles are `c_carry` encoded by unrestricted `Theta(p)` lookup tables constructed from scalar labels, hence not a cheap publicly constructible nontrivial central extension. `E23_31` has an exact `r=1` obstruction; `r=2,3` remain open and are correctly marked inconclusive.

---

## 5. Corrections needed (all minor; none changes the verdict)

1. **Monomial count typo 466 -> 465.** There are `1 + 29 + C(30,2) = 465` monomials of degree `<=2` in 29 variables `u_2..u_30`, not 466. Correct:
   - `CENTRAL_EXTENSION_CHORD_OPTION.md` Sec. 0 item 3 (`462/466`), Sec. 3 table (`462/466`), Sec. 3 detail (`466 monomials`);
   - `central_extension_chord_toy.py` line 950 (`/466` in the print string);
   - `central_extension_chord_output.txt` line 69 (`462/466`).
   Use `rank 462/465` / `465 monomials`. The independent certificate rank (462), span membership, and support (443) are unchanged.
2. **K33 claim is hard-coded, not computed by the script.** `central_extension_chord_toy.py` lines 1013-1016 print "K33 cubics (66 in 29 vars) ... rank 66, e0 span False" without building any K33 matrix. Independent audit confirms the statement is true, but for reproducibility either add the K33 computation to the script or label it as a development/audit check in the note/output. Same status for the `rank(A_u)=n-2` claim on T101/T211: true (verified 105/225 independently) but not computed by the toy.
3. **E11 2-proj row-full gloss is inaccurate.** `CENTRAL_EXTENSION_CHORD_OPTION.md` Sec. 2.2 says "On E11/E17 the tiny systems are row-full at some ranks, so arbitrary RHS is also consistent." The table itself shows E11 2-proj has rank 26 < 28 rows, with original RHS consistent (aug 26) but permuted/random RHS inconsistent (aug 27). Only E11 4-proj and both E17 systems are row-full. Reword to state this exception explicitly (the table is correct).
4. **"A forest is always completable" is false with zero entries.** Sec. 2.3's general claim fails, e.g. a path with nonzero-zero-nonzero specified entries has no rank-1 factorization. E17 is still valid because all its specified `w in {1,2}` are nonzero, so the forest construction succeeds and is explicitly verified. Qualify the statement to "a forest with all specified entries nonzero (or consistent zero pattern)".
5. **T211 coboundary output prints an unchecked zero.** In `positive_negative_controls`, the full `n^3` coboundary loop is guarded by `if n <= 107`, so T211 (`n=227`) skips it, yet the output prints `coboundary c_f violations=0`. The note's Sec. 4 correctly says "all triples on n<=107", and the coboundary identity is proven algebraically, but the script/output should print `skipped/not checked` for T211 rather than implying an all-triple check.
6. **Minor overstatement on hypothetical E23 r=2,3.** Sec. 5 says "any hypothetical r=2,3 completion would still be a length-p table object, not a compact evaluator." That is true only inside the unrestricted-factor/table ansatz; the rank formulation itself does not rule out a compact arithmetic formula for factors. The note elsewhere correctly leaves r=2,3 undecided; reword to "would be represented as length-p tables in this ansatz, with no compact formula found" and keep the explicit undecided caveat.
7. **Diagnostic cost wording.** Sec. 5's "E23 certificate construction cost ... to O(n^2) diagnostic work" is not established: the observed K22/certificate solve alone uses a 465 x 510 exact elimination plus K22 enumeration, and no `O(n^2)` bound is proven. This only strengthens the cost rejection; state it as measured diagnostic work rather than a derived `O(n^2)` bound.
8. **Minor output-text artifact.** E17's rejection message includes the parenthetical "(E11 also length-n u table)" from a shared print path; harmless, but confusing on the E17 line since E17 uses `u=0`. The note's Sec. 3 correctly explains the E17/E11 distinction.

## Final file path

`CENTRAL_EXTENSION_CHORD_AUDIT.md`
