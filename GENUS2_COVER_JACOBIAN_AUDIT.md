# Independent adversarial audit: genus-2 cover/Jacobian toy

Scope: `genus2_cover_jacobian_toy.py`, `genus2_cover_jacobian_output.txt`,
`GENUS2_COVER_JACOBIAN_TOY.md`. Read-only audit; all three fixtures were
recomputed exactly (3.3 s total), plus 300 random `pdivmod`/`pxgcd` checks and
direct point-count checks. No existing files were modified.

## Bottom line

**Sound as a negative toy experiment; no false positive DLP claim and no
exponent error in the stated cost model.** All output rows reproduce exactly
(attempts/splits/hits/verified/rank/solved/`alpha=17`), the pullback and
kernel formulas are mathematically correct, and the conclusion (this route is
`p^{4/3}`/`p^{3/2}`, worse than Pollard rho `p^{1/2}`, with generic `Jac(C)`
rho `p`) is supported. Two real code/bookkeeping defects were found (latent
broken exact-doubling branch in Cantor `add`; affine-vs-total point counts and
a dropped factor 2), but neither changes any reported exponent or accepted
relation.

## Verified items

- **Curve/map:** `f(W)=g(W^2)` with `g(T)=(x1+T)^3+a(x1+T)+b` is monic
  degree 6; fixture assertion `gcd(f,f')=1` passes, so `C` is smooth genus 2
  (two rational points at infinity, since leading coefficient is a square).
  `phi(W,Y)=(x1+W^2,Y)` has degree 2; ramification is at `W=0`, i.e. the two
  points `(0,±y1)` above `±G`; `phi^*(O_E)=infty_+ + infty_-`.
- **Pullback:** `u=W^2-(x-x1), v=y` is valid over `F_p` even for nonsquare
  `x-x1` (`v^2 = y^2 = g(x-x1) ≡ f(W) mod u`). It represents
  `phi^*Q - phi^*O`. By norm-of-pullback, `phi_* phi^*=[2]`; if
  `phi^*Q=0` then `2Q=0`, and `E(F_p)` has odd prime order `n`, so `Q=0`.
  Hence `Q -> D_Q` is an injective homomorphism on `E(F_p)`.
- **E' quotient and kernel:** the involution `(W,Y)->(-W,-Y)` has invariants
  `U=W^2`, `Z=WY`, giving `E': Z^2=U g(U)` (smooth genus 1 quartic; `W=0`
  gives rational point `(0,0)`; leading coefficient 1 gives two rational
  points at infinity). For `Q'=(W_Q,Z_Q)`, `W_Q≠0`, put
  `c=Z_Q/W_Q`. Then `u=W_var^2-W_Q`, `v=c W_var` satisfies
  `v^2 ≡ c^2 W_Q = Z_Q^2/W_Q = g(W_Q) mod u`. Over a closure its two points
  are `P_+=(w,cw)`, `P_-=(-w,-cw)` with `w^2=W_Q`; then
  `phi(P_+)=(x1+W_Q,cw)` and `phi(P_-)=(x1+W_Q,-cw)=-phi(P_+)`, so
  `phi_*(D')=O_E`. **Yes, the E' pullback really is in `ker phi_*`.**
  (Even when `W_Q` is nonsquare, the divisor class is Galois-invariant and
  the same geometric computation proves `phi_*D'=0`.)
- **Cantor/reduction:** for the exercised coprime case `deg u1=deg u2=2`,
  the CRT step builds `u=u1u2` (degree 4) with `v≡v_i mod u_i`; reduction
  `u'=(f-v^2)/u`, `v'=-v mod u'` yields degree `≤2` and `u' | f-v'^2`.
  `pxgcd`/`pdivmod` passed 300 randomized checks. Only the `d=1` path is
  exercised; repeated-root `u`, degree-3/unreduced outputs and identity cases
  are skipped/retried in relation generation.
- **Relation signs/halving:** `inv2=(n+1)//2` satisfies `2·inv2≡1 mod n`, so
  `2*Rhalf=Target`. `D=DR+DK` has `phi_*D=Target`. On a two-root split,
  `E1+E2=Target=(u+v·alpha)G`, hence `e1+e2 = u+v·alpha`; the code stores
  `e1+e2 - v·alpha = u`, i.e. `+1,+1,-v` with rhs `u`. Correct. (Including
  `i1=i2` gives coefficient 2, handled mod `n`.) `u,v` are sampled nonzero;
  the only degenerate case `Target=O` is handled consistently.
- **Linear algebra/output:** `reduce_row` is ordinary dense incremental
  Gaussian elimination; `solve_basis` back-substitutes on the pivot columns
  correctly (with all `B+1` pivots, unique solution). Recomputed exact rows:
  T101 B=3: 13116/7090/9/9, rank 4/4, solved, alpha 17;
  T101 B=5: 1169/613/7/7, rank 6/6, solved, alpha 17;
  T211 B=5: 13105/6775/8/8, rank 6/6, solved, alpha 17; `bad=0`,
  `hom=20/20` each. Recovered outputs match the `.txt` byte-for-byte in
  content.
- **Counting checks:** T101 `|C|` affine 114 = 2·56 nonram images + 2 ramified
  points; plus 2 infinity points total 116. T211 affine 222 = 2·110 + 2;
  total 224. Image maps have 58/112 total images including `±G`, and 56/110
  after exclusion as printed. `E'` nonzero-`W` affine counts 108/206 verified
  directly; fixture points lie on `E`, `nG=O`, and `Q=17G` holds.
- **Cost exponents:** conditional on the heuristic split/hit model,
  `N_img~p/2`, attempts/relation `~2(N_img/B)^2`, `B` rows
  `~2N_img^2/B`. Sparse `O(B^2)` balance: `B^2 ~ N^2/B` gives
  `B~N^{2/3}~p^{2/3}`, total `p^{4/3}=n^{4/3}`. Dense `O(B^3)` balance:
  `B^3 ~ N^2/B` gives `B~N^{1/2}~p^{1/2}`, total `p^{3/2}=n^{3/2}`.
  Code's incremental elimination is indeed `O(B^2)` per row over `B` rows =
  `O(B^3)` (solving `O(B^2)`). Generic `Jac(C)` order `~p^2` gives rho
  `~p≈n`; `E` rho `~p^{1/2}~n^{1/2}`. With `n≈p`, the exponent comparison is
  right; both are far above `n^{1/2}` and the `n^{1/3}` target. The doc's
  scope statement (no sub-rho/`n^{1/3}` claim, no cryptographic-scale claim)
  is consistent.

## Errors / corrections (none change the verdict)

1. **Cantor exact-doubling bug (real code defect, latent in these runs).**
   In `Genus2.add`, when `u1==u2` and `v1≡v2 mod u1` (identical divisors),
   the branch tests `v1-v2≡0` and returns `self.identity()`. This silently
   computes `D+D = 0` instead of doubling. The comment says "if v1==-v2"
   but the test is `v1==v2`. Confirmed directly: `J.add(D_Q,D_Q)` returns
   `([1],[0])` and `add_retry` also returns identity. For `v1≠v2` it raises
   "doubling not implemented"; `add_retry`'s `for tries` loop never retries
   (it returns `None` on the first `RuntimeError`). In the reported fixtures
   this branch is not hit by accepted relations: the `20/20` hom tests would
   have lost counts if `D1==D2`; in relation generation `DR` has constant `v`
   while `DK` has linear `v`, and equality would require `Z_Q=0` (a rational
   2-torsion point on odd-prime-order `E`, impossible) or `DR=0`. Any
   spurious identity result is length-1 and skipped by the `len(u)==3`
   check. Still, the toy is not a general Cantor implementation (also true of
   non-coprime `u1≠u2` and degree-1/3 outputs, which are skipped; the doc's
   limitations section mostly says this, but should mention the silent
   doubling error explicitly).
2. **Point-count labels are affine/nonbranch, not group orders.**
   Printed `|C(F_p)|=114/222` counts affine points only (total projective
   including two infinities: 116/224). Printed `|E'(F_p) affine|=108/206`
   excludes the affine point `(0,0)` at `W=0`, so affine total is 109/207;
   the smooth projective quartic has two more rational points at infinity,
   total `|E'(F_p)|=111/209`. The doc's line `|E'|=206` is therefore not the
   full group order; call it `|E'_{aff, W≠0}|`. The image counts 56/110 are
   correctly "nonramified, excluding `±G`"; total images including `±G` are
   58/112. These are bookkeeping/wording fixes, not algorithmic errors.
3. **Dropped factor 2 in cost prose.** The `.py` module docstring and output
   line say attempts/relation `~(N_img/B)^2`, whereas the markdown correctly
   says `~2(N_img/B)^2` (unconditional split probability `1/2` times
   `(B/N_img)^2`). Asymptotic exponents are unchanged. Also `p=n` in the
   output is shorthand for `n≈p` (actual fixtures have `n=107, p=101` and
   `n=227, p=211`), not an exact equality.
4. **Verification bookkeeping is partly redundant.** `verified` is
   incremented only inside a second identical `ec_add(E1,E2)==Target` test
   after the first test already filtered `checks_bad`; hence `bad=0` and
   `verified==hits` by construction. The `ec_add` test itself is genuine
   (mismatches would be skipped and counted), and the final check
   `alpha_rec==17 and [alpha_rec]G==Q` is independent and real. So the
   end-to-end claim stands, but `verified` is not a second independent check.
   Minor: `pdeg([0])=0` makes the `<0` branch in `is_valid` dead; harmless
   because the explicit all-zero remainder check follows.

## Proved vs heuristic

**Proved / directly verified:** smoothness of fixtures; genus-2 double cover
structure and branch points; pullback class, `phi_*phi^*=[2]`, injectivity on
odd `E(F_p)`; E' quotient formula, validity and `phi_*D'=0` for the kernel
class; Cantor/reduction formulas on the coprime degree-2 path and randomized
polynomial arithmetic; halving `R=(n+1)/2 Target`; relation sign/rhs; dense
elimination/back-substitution; all tabulated toy counts, ranks, splits, hits,
and `alpha=17` recovery (exact reproduction); arithmetic of the cost balances
given the split/hit probabilities.

**Heuristic / not established by the toy:** `N_img~p/2` (random-curve
equidistribution of the condition `x(Q)-x1` is a square; fixtures give
56/110 vs `n≈107/227` and p/2); probability `~1/2` that reduced `u` splits
and approximate uniformity/independence of the two E-images among the `N_img`
nonramified images; independence across attempts; that sampling `Q'` from
E' pullbacks randomizes the target coset well (the code samples only the
`W_Q≠0` nonbranch affine subset, not all of `E'(F_p)`); `O(B^2)` sparse LA
is only an optimistic stated target, not implemented; suppressed
`p^{o(1)}` per-attempt scalar-multiplication/inversion factors; and no lower
bound or claim about other algorithms—only this route's cost. Sample hits
are small (9, 7, 8), so the statistical agreement is only qualitative.
