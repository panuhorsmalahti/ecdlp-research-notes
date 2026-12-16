# Audit: `INTERVAL_PRODUCT_NONMATERIALIZED_OPTION.md`

## Bottom line

The note's **negative conclusion is broadly supported as a survey/model-specific obstruction**: no `O~(M)` non-materialised interval-product evaluator is constructed, the natural three-level templates have `Theta(M^2)=Theta(L^{2/3})` materialised objects, and the note explicitly makes **no `O(n^{1/3})` ECDLP/algorithm claim**. The toy re-runs exactly (`0.19 s` wall including Python startup/redirect; `0.028 s` internal; reference output matches after decoding UTF-16).

The note is **not error-free**. Two statements are genuine math errors, not mere wording:

1. **`Res_Z(h_A,E_BC)` is not equivalent to the four-sign `S4` product.** `E_BC` built from `x(B_b+C_c)` encodes only the two classes `A +/- (B+C)`; it misses the mixed signs `A+B-C`, `A-B+C`.
2. **The scalar product-tree “translation of the target” recursion is false.** `F_{[0,2K)}(alpha)` is not `F_{[0,K)}(alpha) * F_{[0,K)}(x(Q-KG))`. Translation gives the two-branch norm over `I+T` **and** `I-T`, not a halving recurrence for one interval.

There are also overclaims around “no rational degree-`M` isogeny”, the theta/Kummer obstruction, a degenerate `S4` product identity, and the strength of the toy zero-set test. Correcting these leaves the main `M^2` accounting conclusion intact, but the proof/evidence wording needs the corrections below.

---

## Re-run and mechanically verified

- **Re-run:** `python interval_product_nonmat_toy.py` succeeds; reference `interval_product_nonmat_output.txt` is UTF-16 LE BOM/CRLF text (plain-text readers may report it as binary). Decoded rerun output is **identical, character for character**.
- **Fixtures/cardinality:** T101 `(p,n)=(101,107)`, T211 `(211,227)`, T1009 `(1009,1013)`; all `p,n` prime, `nG=O`, and Hasse plus the prime-order point implies `#E(F_p)=n` (the code itself does not explicitly assert the Hasse step). Traces `t=-5,-15,-3` and `p≡t-1 (mod n)` are correct. `ord_n(p)=53,226,23`; the note's `k=23..3916` range is external to this toy but consistent for these three.
- **`S_3`/`S_4` algebra:** `S_3` symmetry/factorisation and the fixed-degree resultant `S_4=Res_U(S_3(X,Y,U),S_3(Z,W,U))` are correct. SymPy independently gives `S_4` degrees `(4,4,4,4,4,3)` in `(X,Y,Z,W,a,b)` and `540` monomials, matching the note.
- **EDS:** `x(kG)-x(iG)=-W_{k+i}W_{k-i}/(W_k^2W_i^2)` is the standard division-polynomial identity (with `W_{-m}=-W_m`). Counts match: T101 `11236=106^2`; T211 `8588=113*76` sampled pairs; product rewrite `24/24` on both. `W_m=0 <=> n|m` passed for `1<=m<2n`. Distinct values `58/106`, `138/226`; `W_k=W_{n-k}` pairs `0/53`, `5/113`. Quasi-period `W_{m+n}=A q^m W_m` checked for T101 (`q=49`, order 50) and T211 (`q=178`, order 21); “typical `Theta(np)`” is heuristic.
- **Theta multiplication identity:** the classical identity `prod_{k=0}^{M-1} theta_1(z+k/M|tau)=C theta_1(Mz|M tau)` is correct; shifts forming an `M`-torsion subgroup and the block-difference argument that **no subgroup of order `M` (rational or not) can contain a block difference `G`** for `1<M<n` prime `n` is correct. The error is only the stronger/looser isogeny wording below.
- **Translation invariant degree:** `deg(pi-1)=n` with kernel `E(F_p)=<G>`, so a rational function invariant under full translation by `G` factors through the degree-`n` isogeny and has degree `>=n`. This needs the hypothesis “invariant for all points over the algebraic closure”, not merely on `E(F_p)`.
- **Three-level toy numbers:** pair table sizes `4,9,16`; `deg R_BC=4,9,16`; `deg E_BC=8,18,32`; all `nz=deg+1` on T1009; T101 `M=2` gives `E_BC nz=8/9` with degree 8; T211 full. `S4` flattening ranks `2,3,4` at `M=2,3,4` and `5` at `M=6` (216 entries) reproduced. Rank `<=5` is valid because rows are evaluations of the five monomials in `X` of degrees `0..4` after fixing `(Y_b,Z_c,alpha)`.
- **Counting obstruction:** inside the materialised-nested-resultant model, if each triple has at most `c` sign images (`c=2` for the double-sign `E_BC`, `c=4` for `S4`), coverage of `L` interval values gives `|I||J||K| >= L/c`, hence `max(|I|,|J||K|) >= sqrt(L/c)` (`sqrt(L/2)` or `sqrt(L/4)`). This is a conditional model bound, not an unconditional circuit lower bound.
- **Weil toy count:** `6/6` per fixture reproduces, but only the algebraic identity `h_I(Q)^2=h_I(Q)^2` is computed (see corrections).
- **No `O(n^{1/3})` claim:** none found in the note, script footer, or output; the verdict/table explicitly mark the required `O~(M)` target as not achieved.

---

## Errors and corrections

### 1. `E_BC` is not the four-sign `S4` resultant (major)

- **Where:** note line 249 (`T(alpha)=prod S4 ... or the equivalent E_BC resultant Res_Z(h_A,E_BC)`), line 297, item 1 of “what would refute” line 443, and line 447; line 84 also conflates the prior double-sign `E_BC` with the four-sign product.
- **Fact:** with `x_bc=x(B_b+C_c)` and `E_BC(alpha,Z)=prod_{b,c} q(alpha,Z;x_bc)` as in `INTERVAL_PRODUCT_FAST_OPTION.md` and the toy,
  `Res_Z(h_A,E_BC)=Delta * prod_{a,b,c}(alpha-x(A_a+B_b+C_c))(alpha-x(A_a-B_b-C_c))`,
  which is only the **two** classes `A +/- (B+C)`. The four-sign product obtained from `S_4(X_a,Y_b,Z_c,alpha)` has roots `x(+/-A +/-B +/-C)` modulo overall sign, including the mixed classes `A+B-C` and `A-B+C`.
- **Independent verification (exact over all orbit targets):**

  | fixture | `M` | `S4` signed x-values | `E_BC` double-sign roots | missed by `E_BC` |
  |---|---:|---:|---:|---:|
  | T101 | 2 | 14 | 11 | 3 |
  | T101 | 3 | 39 | 31 | 8 |
  | T211 | 2 | 14 | 11 | 3 |
  | T211 | 3 | 39 | 31 | 8 |
  | T1009 | 2 | 14 | 11 | 3 |
  | T1009 | 3 | 39 | 31 | 8 |
  | T1009 | 4 | 84 | 69 | 15 |

  For T101 `M=2`, at `alpha=x(3G)=0`, `S4`-product is zero but `Res_Z(h_A,E_BC)=84 != 0 (mod 101)`. The pattern is `|double|=M^3+M+1`, `|signed|=M^3+M^2+M`, missed `=M^2-1` in these rows. Along the orbit this gives 6 orbit-target mismatches at T101 `M=2` and 16 at `M=3`.
- **Correction:** distinguish `T_4(alpha)=prod S_4` (four sign classes) from `T_2(alpha)=Res_Z(h_A,E_BC)` (two sign classes). `T_2` is **not** an interval-product zero test; it is only a double-sign test. To cover `T_4` via pair sums, one must include **both** `x(B_b+C_c)` and `x(B_b-C_c)` branches (with the `B=C`/infinity case handled separately), still `Theta(M^2)` work/degree. The “what would refute” items must ask for `T_4`, or for a compact evaluator of both branches, not `E_BC` alone.
- **Effect on verdict:** the `M^2` barrier remains for both `T_2` and `T_4`; this is a correctness/equivalence error, not a rescue of an `O~(M)` algorithm.

### 2. False translation/product-tree recursion (major)

- **Where:** section 2.6, lines 312–315: `F_{[0,2K)}(alpha)=F_{[0,K)}(alpha) F_{[0,K)}(alpha')`, `alpha'=x(Q-[K]G)`, and the claimed `T(2K)=2T(K)+O(log n)`.
- **Fact:** `F_I(x(Q-T))` has zeros when `Q-T=+/-iG`, i.e. `Q=T+/-iG`, so it sees the two translated sets `T+I` and `T-I`, not the single interval `T+I`. It is also a rational function of `alpha=x(Q)` with poles at `x(T)`, not a degree-`|I|` polynomial. The interval `[0,2K)` even contains `i=0`, where `x(0G)=infinity`.
- **Counterexample (T1009, `K=2`, `k=7`):** for interval `[1,5)` split into `[1,3)` and `[3,5)`, `F_{[1,5)}(x(7G))=353`, while `F_{[1,3)}(x(7G))*F_{[1,3)}(x(5G))=209 (mod 1009))`. They are unequal.
- **Correct statement:** the exact single-translation identity is the previous note's norm identity
  `prod_{i in I}(alpha-x(iG+T))(alpha-x(iG-T)) = Res_Z(h_I(Z),q(alpha,Z;x(T)))/Delta_{I,T}`,
  which produces **two** translated intervals `I+T` and `I-T` (degree doubling), not a single half-interval. A product tree partitions factors without halving their number, so `Theta(L)` scalar leaves remain. The conclusion is right, but must not rely on the displayed false identity.

### 3. “No rational degree-`M` isogeny” is false and inconsistent with the note itself

- **Where:** summary table line 380 (`no rational degree-M isogeny`), loophole/falsification lines 453–455 (`impossible ... for F_p-rational kernels`), and open-list line 433 (`non-F_p-rational isogenies were not analysed`).
- **Fact:** prime order `n=#E(F_p)` does **not** rule out an `F_p`-rational isogeny of degree `M` with **non-rational** kernel points (a Galois-stable subgroup scheme of order `M`). The correct obstruction, which the note proves at lines 125–131, is that **no subgroup/coset of order `M` (rational or not) can contain `G` or a block difference `G`** when `1<M<n` and `n` is prime; hence no degree-`M` isogeny kernel can be the block. An unrelated rational isogeny does not norm the block. This is also exactly what lines 127–129 say (`There may exist unrelated F_p-rational degree-M isogenies ...`).
- **Also:** a single order-`M` subgroup norm needs only `M` kernel points and a degree-`M` isogeny; the `M^2` full `E[M]` grid is required only if one insists on `[M]`/all `M`-torsion, not by an order-`M` norm itself. The table row should not suggest that order-`M` theta collapse intrinsically needs an `M^2` grid.
- **Correction:** replace “no rational degree-`M` isogeny” with “no degree-`M` isogeny/coset whose kernel contains a nonzero block difference (in particular `G`); unrelated rational `M`-isogenies, even with non-rational kernel, do not norm a block of `G`-translates.” In the open list, non-rational isogenies **with unrelated kernels** and non-coset mechanisms remain outside the proof; kernels containing `G` are already excluded by the order argument. Also write `[M]G != O` / complex uniformization instead of “period lattice of `E(F_p)`”.

### 4. `S4` product identity is only generic; one grid triple degenerates every `M`

- **Where:** lines 67–68 (“four roots in `alpha` are the four x-values of `+/-A +/-B +/-C`”) and the “exact signed product identity” lines 74–80.
- **Fact:** as a polynomial in `alpha=W`, generic `S_4(X,Y,Z,alpha)` has degree 4 and leading coefficient `S_3(X,Y,Z)^2`, with roots `x(+/-A +/-B +/-C)` (four x-values modulo overall sign). In the natural grid, the triple
  `a=M-1, b=M-2, c=0` gives `A_a=[M]G`, `B_b=[M(M-1)]G`, `C_0=[M^2]G`, so `A+B=C`, hence `S_3(X_a,Y_b,Z_c)=0`. The corresponding `S_4` factor drops from degree 4 to degree 3; one sign root is at `O`/infinity. This happens systematically for every `M>=2` (exactly one triple in tested rows for `M=2,3,4,6`): sum of degrees `4M^3-1` (`31,107,255,863`), not `4M^3`. For `M=2` also `A=B=2G` in this triple.
- **Consequence:** the displayed product over four **finite** roots times a target-independent “known leading/denominator factor” is not an identity at this triple; it needs homogeneous/projective factors (root at infinity), or the degenerate triple must be separated. The zero set for finite `alpha` is still correct; only the exact-factorisation/degree wording is wrong.
- **Typo at lines 67–68:** with `W=alpha` fixed, the four roots in **`Z`** are `x(+/-A +/-B +/-alpha)`; equivalently, fixing `Z=x(C)`, the four roots in `alpha` are `x(+/-A +/-B +/-C)`. The sentence as written has `alpha` fixed and varying simultaneously.
- **Degree caveat:** `deg E_BC=2M^2` is generic in `alpha` (requires `R_BC(alpha)!=0`); at `alpha=x_bc` the leading coefficient vanishes and the degree drops. State the nonvanishing-leading-coefficient hypothesis wherever “degree `2M^2` / `M^2`” is called proved.

### 5. Toy “signed-sum zero-set 8/8” is much weaker evidence than stated

- **Where:** lines 82–86, 91, 423 (“signed-sum zero-set `8/8`”).
- **Fact:** in the toy, `signed_x` is exactly `{x(kG): 1<=k<=M^3+M^2+M}` in every reported row (sizes `14,39,84` for `M=2,3,4`). All `8` entries in `test_targets` lie in `signed_x`; for `M=2,3` they contain only **6 distinct** x-values (duplicates from `plus_x` and `signed_x[:4]`), for `M=4` 8 distinct. `extra` is empty because all `k=1..11` are already in `signed_x`. Thus the toy tests **zero cases only**, with no nonzero/false-positive controls, and it does not test `E_BC` at all.
- **Independent check:** exhaustive orbit checks confirm the `S4` product zero set does match `signed_x` (T101 `M=2,3`: all `k=1..n-1`, 0 mismatches; T1009 `M=4`: `k=1..129`, 0 mismatches with 84 zeros/45 nonzeros; T1009 `M=6`: `k=1..19` and `255..274`, 0 mismatches with 23 zeros/16 nonzeros). So the mathematical `S4` zero-set claim survives, but the toy's `8/8` should be reported as “8 root-target entries (6 distinct for `M<=3`), no nonzero control”, not as a full zero-set equivalence verification.
- **Other finite tests:** the no-stabiliser test is mathematically guaranteed for a prime-order cyclic group (any nonzero shift generates the whole group); the `[M]P!=O` samples only test four nonzero multiples, not all of `E(F_p)[M]` — the conclusion still follows from `#E(F_p)=n` prime. T101 `M=2` `E_BC` “8/9” is a nonzero-coefficient drop, not a degree drop.

### 6. Weil reciprocity needs normalization; toy checks only a square identity

- **Where:** lines 205–211, 382, 423 (`Weil 6/6`).
- **Issue:** `f_Q=x-x(Q)` and `h_I=prod(x-x(iG))` both have poles at `O`; `h_I(div f_Q)` literally evaluates `h_I` at `O` and is not finite as written. One needs normalized Miller functions or the regularized/tame-symbol form (matching leading terms at `O`). With that normalization the identity is indeed a tautological zero-divisor identity. The toy computes `prod_i (x(iG)-x(Q))^2` and compares it to `h_I(Q)^2`; both sides are the same product, and no Miller function or pairing is evaluated. Calling this “Weil reciprocity `6/6`” is misleading; call it “algebraic square identity check”.
- **No shortcut claim:** the conclusion that reciprocity at `Q` reintroduces the original evaluation is reasonable, but depends on the same model caveats; `f_{n,G}` gives values only at known divisor supports and does not evaluate at unknown `Q`.

### 7. Minor EDS/elliptic-net wording and counts

- **EDS window count:** for `I={1,...,L}`, the numerator has `2L` distinct indices `k-L..k-1` and `k+1..k+L`, plus `W_k` in the denominator (`2L+1` distinct EDS values). `2L-1` occurs only when `0 in I`/the two index ranges overlap at `k`. The note's “`2L-1` terms around `k` plus `W_k^{2L}`” (lines 172, 189, 381) is not uniform; correct to `2L` (or `2L-1` if `k` is in the window), total `O(L)`.
- **“No telescoping identity” / determinant-Hankel `Omega(L)` / “no linear recurrence” / birthday collisions:** these are heuristic/empirical absence claims, not proved. The EDS identity is exact; the conclusion that it is secret-index/tautological is an obstruction statement, not a lower bound. The `W_k!=W_{n-k}` certificate correctly shows `W_k` is not an x-only function where it holds (0/53 failures on T101, 5/113 coincidences on T211 still leaves many).
- **Elliptic nets:** the sigma/net normalisation, zero relation, and two-dimensional Ward recurrence are standard/correct; the claim that no multiplicative/telescoping/determinant compression exists and the `Omega(L)` size assertion are not proved in the note. Keep as open/heuristic.
- **Low-rank `3SUM` analogy:** rank `<=5` for the `S4` flattening and rank 5 at `M=6` are verified. For the linear kernel `alpha-X-Y-Z`, the note's flattening bound `<=4` is a valid loose upper bound, but the sharp facts are: each single-mode flattening has rank `<=3` (row lies in `span{1,Y,Z}`), a two-vs-one grouping has rank `<=2`, and CP rank is `<=4`. The analogy to 3SUM is evidence, not an implication or lower bound (as the note partly acknowledges).

---

## Proved vs empirical vs open; cost/model caveats

**Proved / exact (after the corrections above).** `S_3`/`S_4` algebra and generic degree/zero-set relations; EDS identity and product rewrite (with `W_k,W_i !=0`, `i,k not 0 mod n`); theta product identity and block-coset order argument; `E(F_p)[M]=0` for `gcd(M,n)=1` from prime order `n`; trace identity; `deg(pi-1)=n` and degree-`>=n` invariant-function bound (full-translation hypothesis); generic degrees `deg R_BC=M^2`, `deg E_BC=2M^2` with nonvanishing-leading hypothesis; counting bound `max(|I|,|J||K|)>=sqrt(L/c)` only inside the materialised nested-resultant model.

**Empirical / finite-toy.** All rerun counts; symmetry/resultant checks; EDS counts; rank values; pair-resultant degrees/densities; `W_k` collision counts; stabiliser and torsion samples. Extend the caveat: the toy's `8/8` target test is root-only and partly duplicated (above), and no large-scale constants or slopes are established here.

**Open / unproved / model-dependent.**
- No unconditional lower bound against arbitrary non-resultant circuits; the note says so and this audit agrees. The “`S4` triple norm has no `O~(M)` circuit” is open, not proved.
- `Omega(M^2)` mixed-volume/Chow/dense-elimination cost and determinant arguments are standard-model assertions, not derived here; likewise `Omega(L)` for EDS/net product compression. Label as model-specific/heuristic.
- Theta/Kummer obstruction is conditional on translate-product/norm collapse (or a block being a coset of a degree-`M` isogeny kernel). Unrelated rational `M`-isogenies (with non-rational kernels) may exist; special CM/non-coset mechanisms are not excluded.
- **Streaming/nested norms:** with fast polynomial arithmetic, the note's `O~(M^2)` time is plausible: for each of `M` slices, the inner `M^2` factors need a **structured two-level BDFLS** evaluator (`O~(M)` per slice); a plain product tree on `M^2` scalar factors is `O~(M^2)` per slice, not `O~(M)`. For `S4`, two pair branches `x(B+C)`, `x(B-C)` are needed (with the `O`/infinity case separately). Space `O~(M)` is credible under streaming; the toy does not implement this. The ring-lift argument also assumes invertibility in `F_p[Z]/h_A` and typically uses `O(M^2)` base-field space, which should be stated.
- **Cost table:** direct `O(L)`, two-level `O~(L^{1/2})`, materialised three-level `O~(M^2)` with `Theta(M^2)` space, block split `O~(M^2)`/`O~(M^{5/2})`, and full two-level `O~(M^{3/2})` are consistent as fast-model degree/space counts. They do not establish an `O~(M)` target and do not rule out a different circuit. “No rational degree-`M` isogeny” in the table is the specific false entry (correct as above). No `O(n^{1/3})` claim was found.

## Summary

A useful negative/model-obstruction survey with exact toy support and no cube-root claim, but **not ready to cite as-is**: correct the `E_BC`/`S4` non-equivalence, the false product-tree translation identity, the rational-isogeny overclaim, the degenerate `S4` factor/degree statement, and the toy `8/8` description. After those corrections, the supported conclusion is narrower and still valid: the examined materialised/nested/theta/EDS/Weil mechanisms do not yield an `O~(M)` non-materialised evaluator; the `M^2` intermediate barrier and the algebraic-circuit question remain open/model-specific.
