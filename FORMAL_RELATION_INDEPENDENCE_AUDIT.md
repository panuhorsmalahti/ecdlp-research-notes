# Audit of `FORMAL_RELATION_INDEPENDENCE.md`

Independent read-only audit of `FORMAL_RELATION_INDEPENDENCE.md`,
`FORMAL_RELATION_INDEPENDENCE_check.py`, and
`FORMAL_RELATION_INDEPENDENCE_output.txt` (plus independent SymPy and
small-instance checks). Date: 2026-12-15.

## Bottom line

**Sound core, but not error-free.** The filtration theorem, the quotient
definitions, the permutation/translation/Frobenius/resultant identities, the
dense-size counts, and all five toy outputs are correct under their stated
rank/generic hypotheses. The negative conclusion (these constructions do not
create an independent informative relation direction) is supported. The note
is also appropriately scoped: it claims **no ECDLP algorithm**.

The audit found **no fatal mathematical error**, but did find:

1. missing edge-case hypotheses (`a=0`, `a=1`, `r!=2`, `phi_X` surjectivity);
2. one false wording about finite root-sharing for `S4` (projective/infinity
   root omitted);
3. an incorrect/inconsistent degree bound `min(n, 2^{m-1}B^m)` for the batched
   eliminant;
4. a Model X overclaim that conditional 6SUM/3SUM-Indexing barriers rule out
   *any* `o(B^4)` total with `P>=B^2` (a `j=3` full-table early-stop scheme at
   `b=1/5` already gives `n^{3/5}=o(n^{2/3})` at `P=B^3`);
5. overclaims about symmetrization's effect on solver size/degree and the
   Model D/Model S `M`-vs-`N` specializations;
6. several minor wording/notation issues.

## 1. Re-run and toy checks (verified)

Re-ran `python FORMAL_RELATION_INDEPENDENCE_check.py` from
`workspace`. Return code 0, runtime about 0.21 s in a Python
subprocess (0.79 s including PowerShell start-up; well under 1 s). The
captured stdout is **identical** to the stored output file after decoding the
stored file (it is UTF-16 LE with BOM; stdout is UTF-8). All checks passed.

| Check | Claim in `.md` / prompt | Observed output | Verdict |
|---|---|---|---|
| [1] filtration | `n=101, alpha=37, a=3, depth-2 closure, s=9`; `dim W=6, dim K=7, dim R=8`; 6 construction rows rank 6; `W<=K<=R`; 18 signed triples: 6 alias, 0 gauge-only, 12 informative; all 12 recover `alpha=37` | Exactly `s=9`, dims `(6,7,8)`, 6 rows rank 6, `18 = 6 alias + 0 gauge_extra + 12 informative`, 12 alpha recoveries | Verified |
| [2] permutation | `B=5, m=3, p=101`: 60 ordered vs 10 unordered, rank 5 vs 5, orbit/invariant dim 10 | `60 -> rank 5`, `10 -> rank 5`, `orbits/invariant dim=10` | Verified |
| [3] wedge/resultant | `8/8` deterministic tuples | `resultant == Q` at 8/8 | Verified (identity; see wording caveat below) |
| [4] Frobenius | `T101, B=2, N=4`: 4 distinct `F_p` roots, `(Y^j)^p=Y^j mod R2` for `j=0..3` | `N=4`, `roots=4`, basis `j=0..3` passed | Verified |
| [5] dense counts | `(4N+1)^2` vs `C(2N+2,2)`, ratios `6.42..7.69` | `N=4: 289/45=6.422`; `N=9: 1369/190=7.205`; `N=16: 4225/561=7.531`; `N=25: 10201/1326=7.693` | Verified |

The check is stdlib-only, deterministic (seeded), and modifies nothing.

## 2. Mathematics verified

### 2.1 Filtration theorem (Theorem 1) and quotient definitions

Under `n` prime, `T:F_n^X->F_n^a` surjective, `rank M=r`, labels consistent
with the true logs (`lambda=a+alpha b`), and `X` containing a nonzero point:

- `W=ker T`, `dim W=s-a`.
- `K=ker L=ker(MT)`; since `T` is surjective, `K=T^{-1}(ker M)`, so
  `K/W ~= ker M`, `dim K=s-r`, and `dim K/W=a-r`.
- `K<=R_X` because `c in K => c.a=c.b=0 => c.(a+alpha b)=0`.
- For `r=2`, `L` is surjective onto `F_n^2`; `L(R_X)` is the line
  `A+alpha B=0`, hence 1-dimensional, and `dim R_X=s-1`, `dim K=s-2`,
  `dim K/W=a-2`. Every `c in R_X\K` has label `(A,B)` with `B!=0` and
  `alpha=-A/B`; every `c in K` has `L(c)=0`.
- `nu_W(S)=dim((span S+W)/W)=rank(S)-dim(span S cap W)` and
  `nu_K(S)=dim((span S+K)/K)<=1` are well-defined for `r=2`; `nu_K(S)=0` iff
  every row lies in `K`, `nu_W(S)=0` iff every row lies in `W`. The claimed
  ranks and the check [1] assertions hold.

Independent small edge-case check over `F_101`:

- `a=2, r=2`: `s=5`, `dim W=dim K=3`, `dim R=4`; `K=W`, `R/K` 1-dim.
- `a=1`: necessarily `r<=1` (`M:F_n->F_n^2`); for the nondegenerate `r=1`
  case, `s=2`, `dim W=dim K=dim R=1`, so `W=K=R_X`, `R_X/K=0`. No informative
  row exists. `dim K=s-r=s-1`, not `s-2`.
- `a=0`: `T=0`, `M=0`, `r=0`, `W=K=F_n^s`; if `R_X` is a hyperplane
  (`dim s-1`) then `K` is **not** contained in `R_X`. Formula `dim K=s-2`
  fails. Degenerate, outside the intended theorem, but not explicitly
  excluded in the opening bullet.

General nondegenerate formula: `dim(R_X/K)=r-1`; thus the informative quotient
has dimension 0 for `r=1` and 1 for `r=2`. `r=0` is degenerate (all labels
zero, all points `O`, `dim R_X=s`, not `s-1`).

### 2.2 Additive closure, permutation, translation, endomorphism

- **Closed pair rows span `W`:** verified by dimension count and induction on
  a construction tree: `s-a` independent rows `e_z-e_x-e_y`, each in `ker T`,
  equal `dim W`. Check [1] verifies the depth-2 instance (6 rows, rank 6).
- **Label-consistency limitation:** a label-consistent verified row lies in
  `ker L=K`; it can lie in `K\W` when `ker M != 0`, but is still non-informative
  (`B=0`). A label-inconsistent verified row has `L(c)!=(0,0)` and therefore
  `B!=0`, recovering `alpha`. Correct.
- **Permutation theorem (Theorem 2):** `pi(i_1,...,i_m)=sum e_{i_k}` is
  constant on `H`-orbits, so duplicate ordered rows add zero rank. For `S_m`
  and squarefree tuples, orbits have size `m!`, and ordered rows repeat the
  `C(B,m)` unordered incidence rows. Check [2] confirms `60=6!*10`, rank
  `5=5`. The invariant-ring/exponent claim (Newton identities, Reynolds
  decomposition when `p` does not divide `m!`) is standard and correct.
- **Translations:** translation edges `e_{P+H}-e_P-e_H` with
  `t_{P+H}=t_P+t_H` lie in `W`; homogeneous rows (`sum c_x=0`) are invariant
  under a uniform shift of all columns; replacing `Q` by `Q+[h]G` relabels
  `(u,v)->(u-vh,v)` (verified sign convention) and preserves `B` and
  `alpha=-A/B` status (recovering `alpha+h`). Correct, with the homogeneity
  caveat noted below.
- **Endomorphism:** applying an invertible known endomorphism uniformly is a
  linear isomorphism of relation modules and preserves quotient dimensions.
  GLV reduces by a constant orbit factor (3 for `j=0`), not an exponent.

### 2.3 Semaev identities, norms, Frobenius

Independently checked with SymPy:

- `S3(X,Y,Z)` (with `v(X,Y)=(A,B,C)` as defined) is symmetric in `X,Y,Z` and
  `v(X,Y)=v(Y,X)`.
- `Res_U(S3(a,b,U),S3(c,T,U)) = (AC'-CA')^2 - (AB'-BA')(BC'-CB')
  = Q(v(a,b) wedge v(c,T))` is an exact polynomial identity; the code's 4x4
  Sylvester determinant also matches symbolically. `S4` has degree 4 in each
  of `X,Y,c,T` (bidegree `(4,4)` in the relevant pairs).
- `H_T=prod_c S4(.,.,c,T)=P_T o v`; `P_T` is homogeneous of degree `2N` in
  three variables; ambient monomial dimension `C(2N+2,2)=2N^2+3N+1`;
  `(4N+1)^2` box count; asymptotic ratio 8 (finite ratios above). Verified.
- `S4` zero-set vs signed four-point relation is correct on valid curve
  x-coordinates (with the infinity-root wording caveat in section 3).
- GCD/root-intersection reformulation: `R_T` and `R_C` share a root iff
  `Q` is a signed sum of three pair-sums, i.e. six factor-base terms. Correct.
- **Frobenius/norm (Theorem 4):** for split squarefree `R2`, `A` is a product
  of copies of `F_p`, Frobenius is the identity, `u^{p-1}` is the nonzero
  coordinate indicator, and `Norm_{A (x) A}(H_T)=prod H_T(a,b)` vanishes iff
  a coordinate does. Repeated roots: Frobenius is not the identity mod
  `(Y-c)^e`; passing to `A_red` with `M<=N` distinct roots preserves the zero
  predicate with `M^2` coordinates. Correct.
- Check [4] independently confirms `S={85,73}` are valid x-coordinates on
  T101 (`f(85)=16`, `f(73)=36`, both squares mod 101), `R2` has 4 distinct
  `F_101` roots, and Frobenius fixes `1,Y,Y^2,Y^3 mod R2`.

### 2.4 Representation sizes, Model D/S/X

- `R2=prod_{i<=j} S3(s_i,s_j,Y)` has degree exactly
  `B + 2*C(B,2)=B^2=N` for distinct valid x-coordinates (diagonal factors are
  linear with nonzero `Y`-coefficient since `B=-4f(s_i)!=0` on odd prime-order
  curves; off-diagonal leading coefficients `(s_i-s_j)^2!=0`). Correct.
- `H_T` bidegree `<= (4N,4N)`, box `(4N+1)^2`; `F_T` resultant degree
  `<= N*4N=4N^2`; `P_T` ambient dimension `C(2N+2,2)`. Correct upper bounds.
- **Non-reachable CRT coordinates:** for a non-reachable target `T` (in the
  signed 6-sum x-orbit sense), no `(a,b) in C_dist^2` has `H_T(a,b)=0`,
  because any zero factor `S4(a,b,c,T)=0` gives a signed four-point relation
  and hence a 6-term decomposition. Thus all `M^2` reduced CRT coordinates
  are nonzero (all `N^2` when `M=N`). This is a theorem in the stated generic
  squarefree model, not merely a heuristic (subject to the infinity-root
  degenerate case, which for non-reachable `T` cannot occur: it requires
  `c=T in C_dist`, making `T` reachable). Independent T101 check: for several
  non-reachable `T` all 16 grid values of `H_T` were nonzero.
- **Circuits caveat:** `H_T` is a product of `N` constant-size factors and
  `P_T` is a product of `N` rank-2 quadratics (each splits into two linear
  factors over `F_{p^2}`), giving `O(N)`-size arithmetic circuits and `O(N)`
  evaluation at one point. The `Omega(N^2)` claim is only for dense
  coefficient/CRT output in Model D; it is not a circuit-size or general
  algorithmic lower bound. The note states this correctly and prominently.
- **Model D:** output-size lower bounds `Omega(N^2)` for dense `A( x )A`
  vectors, bivariate box, univariate norm, or `P_T` table; at `B=n^{1/6}`,
  `N^2=B^4=n^{2/3}` per target, and `B*B^4=B^5=n^{5/6}` for `B` targets plus
  `O(N)` preprocessing. Correct in the dense model.
- **Model S:** for independent uniform sampling of `q` grid points (with
  replacement), failure probability `(1-Z_T/M^2)^q >= 1-qZ_T/M^2`, hence
  constant success requires `q=Omega(M^2/Z_T)`; under the random-group
  heuristic `Z_T=Theta(1)` and `M≈N`, this is `Omega(N^2)`. Correct as a
  model-dependent lemma plus heuristic.
- **Model X:** the linear-space 6SUM implication
  `P=O(B^2) => Q=Omega(B^{3-o(1)})` per target and total
  `Omega(B^{4-o(1)})=n^{2/3-o(1)}` for `B` targets is a valid conditional
  consequence of the stated 6SUM conjecture. The `2M`-query 3SUM-Indexing
  reduction `S4=0 <=> exists U` gives per-target conditional cost
  `Omega(M^{2-o(1)})=Omega(N^{2-o(1)})=Omega(B^{4-o(1)})` under the
  linear-space 2SUM/3SUM-Indexing conjecture.
- **`C=V+V` lemma:** `C+C subset 4V`; number of distinct pair sums of `C` is
  at most `C(B+3,4)≈B^4/24`, versus `≈C(|C|,2)=B^4/8` unordered pairs;
  asymptotic upper-bound ratio `1/3`. Correct constant-factor statement,
  not an exponent gain.

## 3. Errors, edge cases, and overclaims

Ordered roughly by importance.

### E1. Missing hypotheses / edge cases in filtration statement

The opening bullet and Theorem 1 should explicitly state `a>=2`,
`T` surjective, `rank M=2`, a nonzero point in `X` (i.e. `phi_X` surjective,
equivalently `lambda != 0`), and `n` prime.

- `a=0`: `r=0`, `W=K=F_n^s` is not contained in the hyperplane `R_X`; all
  dimension formulas fail. Degenerate.
- `a=1`: `r=2` is impossible. For nondegenerate `r=1`, `W=K=R_X` and
  `R_X/K=0`; there is no informative direction. The formula `dim K=s-2` and
  `a-2` must not be applied.
- `r=1, a>=2`: `dim K=s-1=dim R_X`, so `K=R_X`, `dim(R_X/K)=0`,
  `dim K/W=a-1`; no informative rows.
- `r=0`: degenerate (all seed labels zero, all points `O`, `dim R_X=s`).
- `a=2, r=2`: `W=K`, `dim K/W=0=a-2`, `R_X/K` 1-dim; works.
- General nondegenerate formula is `dim(R_X/K)=r-1`, `dim K/W=a-r`; the
  `1`-dimensional informative quotient is specific to `r=2`.
- The theorem also needs `phi_X` surjective for `dim R_X=s-1`; for `r=2` this
  follows automatically from `L` being onto `F_n^2` and `lambda=(1,alpha)L`.

### E2. Finite-root wording for `S4` is false in a degenerate case

`S4(a,b,c,T)=Res_U(S3(a,b,U),S3(c,T,U))` vanishes iff the two degree-<=2
polynomials share a **projective** root (including infinity), not always a
finite root `U in \bar F_p`. If `a=b` and `c=T`, both leading coefficients
`(a-b)^2` and `(c-T)^2` vanish; the resultant is `0` at infinity even when
the two linear polynomials have no common finite root. Concrete T101 example:
`a=59,b=6,p=101`, `a=b=85`, `c=T=73`: `S3(85,85,U)` and `S3(73,73,U)` are
linear with roots `24` and `74`, yet `S4(85,85,73,73)=0`.

The zero-predicate equivalence with a signed four-point relation still holds
in x-orbit terms (the degenerate case is a trivial cancellation, and a
reachable target with `T in C_dist` has larger `Z_T`). For non-reachable `T`,
`c != T` automatically, so the proof of all-nonzero CRT coordinates is
unaffected. But §2.4's "iff the two quadratics share a root `U` over
`\bar F_p`" and "root-sharing" should say "homogenized/projective common
root, or exclude `a=b and c=T`".

Also check [3]'s description: the eight evaluations are deterministic random
**field x-values**, not eight points of T101 (and the script tests the
polynomial identity, not curve membership). The output text says "random
tuples", which is accurate; the `.md` says "points of T101", which is not.

### E3. Batched-eliminant degree bound is wrong/inconsistent

The note says `g(T)` has degree at most `min(n, 2^{m-1}B^m)` and then calls
`32n` the upper bound at `m=6, B=n^{1/6}`. A polynomial product over `B^m`
tuples of degree-`2^{m-1}` factors has degree at most `2^{m-1}B^m`; it is
**not** capped by `n`. `min(n,32n)=n`, contradicting the stated upper bound
`32n`. Since `T in F_p`, a reduced polynomial function can be bounded by
`p-1` (via `T^p-T`), not by `n` (and `n` generally differs from `p`).

Correction: unconditional polynomial degree `<= 2^{m-1}B^m` (at `m=6`,
`<=32n`); reduced-function degree `<= p-1`; "generic degree `Theta(n)`" is a
non-degenerate/random-family heuristic. The dense-model `Omega(n)` output
consequence remains valid for the dense univariate eliminant.

### E4. Model X "any `o(B^4)` total" and conditional-barrier wording is overbroad

The linear-space 6SUM implication and the 2SUM-query 3SUM-Indexing derivation
are valid, but these sentences are not:

> "Any `o(B^4)` total with `P >= B^2` would need `P=o(B^4)` and
> `Q=o(B^3)=o(N^{3/2})`; the conditional barriers above rule out the natural
> regimes."

A counterexample is already in the repository accounting cited just before:
the `j=3` full-table early-stop scheme at `b=1/5` has
`B=n^{1/5}`, `P=B^3=n^{3/5}`, expected
`Q=n/B^3=B^2=n^{2/5}`, and `A=B` targets, so
`P+A Q=O(n^{3/5})=o(n^{2/3})=o(B_0^4)` for cube-root `B_0=n^{1/6}`
(and `o(B^4)` for its own `B`). It does not contradict linear-space 6SUM or
3SUM-Indexing because its preprocessing/space is `B^3 >> B^2`; it is simply
still worse than rho (`n^{1/2}`) and far from cube-root (`n^{1/3}`).

Correction: restrict the conditional `Omega(B^{4-o(1)})` total and the
`o(B^4)` impossibility to `P=O(B^2)` (linear-space) or to the
2SUM-membership-query 3SUM-Indexing route with `O(M^{1+o(1)})` space. With
larger tables, total work below `n^{2/3}` is achievable (e.g. `n^{3/5}`), just
not sub-rho or cube-root. Likewise the preceding claim that the known
FN/DG tradeoffs "do not beat `P+BQ=o(B^4)`" mixes fixed-`B` and optimized-`b`
normalizations; the robust claims are the exponent comparisons `>rho=1/2`
and `>1/3`.

Likewise §5 item 1 ("Any such algorithm would refute the linear-space
3SUM-Indexing/6SUM consequences") is too broad. A **per-target**
`o(N^2)=o(B^4)` algorithm with `O(N)` preprocessing does not refute the
linear-space 6SUM bound `Omega(B^{3-o(1)})` per target, nor the total
`Omega(B^{4-o(1)})` over `B` targets (it only gives total `o(B^5)`). What
refutes the linear-space 6SUM barrier is `o(B^3)` per target, or
`o(B^4)` total across `B` targets; the `O(B)=O(N^{1/2})` per-target route
would also do so. The 3SUM-Indexing consequence applies to the
2SUM-membership-query route, not automatically to arbitrary grid-zero
algorithms.

### E5. `M` vs `N` specialization in Model S and Model D

- Model S proves `q=Omega(M^2/Z_T)`; `=Omega(N^2/Z_T)` requires
  `M=Theta(N)`. With repeated roots `M<=N` can be smaller. State the `M^2`
  form and specialize to `N^2` under the generic squarefree `M=N` assumption.
  Also `Z_T=O(1)` is not universal for every reachable target: if
  `T in C_dist`, `Z_T>=2M-1`. The heuristic applies to random/typical
  reachable targets; the note mostly says this, but clarify in the lemma
  corollary.
- Model D similarly says `Omega(M^2)=Omega(N^2)`; the same caveat applies
  (with `M=N` generically). The "all `N^2` coordinates nonzero" theorem is
  for reduced squarefree CRT coordinates; the table's "generic dense support
  heuristic for most coefficients nonzero" concerns the monomial support of
  the bivariate/ternary polynomial, not the CRT coordinates. These two
  statuses should be separated in the table; the current single row can be
  read as making the all-nonzero coordinate claim heuristic.
- `P_T` dense lower bound is an ambient-table/output-size statement in
  Model D (the homogeneous ternary space has `C(2N+2,2)` slots), not a proof
  that most of its coefficients are nonzero.

### E6. Symmetrization solver-size overclaim

Corollary 2a says symmetrization "changes solver degree/size by at most the
constant `m!` factor on distinct-x solutions". Only the **row-span / solution
orbit count** statement is proved; the `m!` factor bounds distinct-x orbit
multiplicity. The rewritten symmetric polynomial system can have different
degree/term structure (the note itself reports remainder degree `B-m+1` and
observed dense term growth ~cubic in `B` for `m=3`, worst-case `O(B^m)` in
the repo audit), so solver work/size is not bounded by `m!`. In §5 item 5,
"dense remainder degree are proved limitations on any exponent gain" is also
too strong: the cubic-in-`B` term growth is empirical for small `m=3,B<=5`
and the large-`B` scaling is untested; only the constant orbit factor and
distinct-x-only scope are proved. Also clarify that "roughly cubic" refers to
fixed `m=3` (generally `O(B^m)` dense terms).

### E7. Minor wording/notation issues

- **Translation lemma:** "Translation of the entire factor base/target does
  not change relation coefficients or `B`" is true for homogeneous rows
  (`sum c_x=0`), as the preceding sentence says. Nonhomogeneous rows shift by
  `(sum c_x)H` and need not remain relations after a uniform shift; say
  "homogeneous relation rows" explicitly here too.
- **`N` collision:** §3 and the `C=V+V` lemma both use `N`: earlier
  `N=B^2` counts multiplicity/degree, while in the `C=V+V` lemma
  `|C|≈B^2/2=:N`. Use a different symbol for the distinct sumset size.
- **Additive-closure seed count:** `a=s^{1/3}≈n^{1/9}` assumes depth-3
  closure; for depth `d`, `a≈s^{1/d}` (e.g. `a≈s^{1/2}` at depth 2). State
  `d=3` or the general expression. The threshold `s≈n^{1/3}`, table
  `s^2≈n^{2/3}` is unaffected.
- **`nu` equivalence wording in §1.3:** "every output row lies in `W` (or,
  for alpha-purposes, in `K`), equivalently `nu_K(S)=0`" conflates the two.
  Precisely: `nu_W(S)=0 <=> span S subset W`; `nu_K(S)=0 <=> span S subset K`.
- **`r` reuse:** `r` is seed-label rank in §1 and GLV orbit count in §2.3;
  harmless but rename one. "Scalar endomorphism `[k]` (CM/GLV)" should say
  invertible/nonzero `[k]`, and GLV is a non-scalar CM endomorphism.
- **Heuristic caveat on novelty:** the random-group threshold
  `s≈n^{1/3}`, expected non-formal collisions `s^3/n`, seed count
  `a≈n^{1/9}`, and cost `n^{2/3}` are correctly labeled heuristic in
  §2.1/table. The toy T20 `147/147` alias count and five-fixture
  `alias_dim=s-6` match `APS_ADDITIVE_CLOSURE_L3_TOY.md` and do not validate
  the asymptotic heuristic.
- **Model S vs toy:** the `1..67` toy zero-pair counts are finite-size dense
  behavior (as the note says in parentheses); the repository's own
  adversarial review notes they contradict the asymptotic sparse heuristic,
  so "matches ... and measured" should not suggest validation.

## 4. Proved vs heuristic vs conditional (audit classification)

**Proved (unconditional, under stated hypotheses):**

- Filtration `W<=K<=R_X`, dimensions and quotient isomorphism `K/W~=ker M`;
  quotient ranks `nu_W`, `nu_K`; `alpha=-A/B` for rows outside `K`
  (with `a>=2, r=2, n` prime, `T` surjective, `lambda!=0`).
- Tree-closure pair rows span `W`; label-consistency classification.
- Permutation invariance of row rank and orbit count reduction; symmetric
  invariant-ring coordinate description (with `p` not dividing `m!` for
  Reynolds).
- Translation edges in `W`, homogeneous-shift invariance, target-shift label
  transformation and `B`-status preservation; invertible uniform
  endomorphism isomorphism.
- Exact Semaev identities `S4=Q(v wedge v)=Res`, `S3` symmetry, bidegrees;
  `P_T=...`, `H_T=P_T o v`; GCD/root-set equivalence (with projective-root
  caveat).
- Frobenius=identity and norm product formula on split squarefree `R2`;
  `A_red` reduction for repeated roots.
- Degree `deg R2=N`, bidegrees `(4N,4N)`, dense box `(4N+1)^2`, univariate
  degree bound `4N^2`, ternary ambient dimension `C(2N+2,2)`; non-reachable
  all-nonzero reduced CRT coordinates (generic squarefree; `M^2` general).
- `O(N)`-size arithmetic circuits for `H_T`,`P_T` (this is an upper bound,
  not a lower bound); `O(1)` zero certificate for reachable targets.
- Model D output-size lower bounds `Omega(N^2)` (dense representation);
  Model S sampling lemma `Omega(M^2/Z_T)`.
- `C=V+V` 4-multiset support bound (`C+C subset 4V`), constant factor `~1/3`
  upper-bound ratio.

**Heuristic / empirical / accounting (not proved):**

- Random-group closure threshold `s≈n^{1/3}`, seed count `a=s^{1/3}≈n^{1/9}`
  (depth 3), cost/table `n^{2/3}`; T20/toy agreement.
- Random-set witness sparsity `Z_T=Theta(1)`, hence typical `Omega(N^2)`
  random-sampling queries; Poisson-like model; asymptotic `Theta(1/N^2)`
  zero-pair density.
- Generic degree `Theta(N^2)` / dense coefficient support for `H_T`, `F_T`,
  and `P_T`; toy slope `3.876≈4`; `1..67` toy zero counts.
- Fixed-`m=6` full-table exponents `3/5,4/7,5/9,6/11` and early-stop
  `n^{3/5}` at `b=1/5`; these are expected-scanned-entry/occupancy
  accounting from the repository, not worst-case theorems. Best fixed-`m=6`
  exponent `6/11>rho=1/2` is an accounting statement.
- Dense remainder terms ~cubic in `B` (m=3 toy) and symmetric F4 win being
  representation/ordering/repeat effect; large-`B` scaling untested.
- "Generic" dense support and "generically the rest nonzero" for reachable
  targets (structured targets such as `T in C_dist` can have `Z_T>=2M-1`).

**Conditional (standard conjectures):**

- Linear-space 6SUM per-target `Q=Omega(B^{3-o(1)})` at `P=O(B^2)` and total
  `Omega(B^{4-o(1)})=n^{2/3-o(1)}` over `B` targets.
- Linear-space 3SUM-Indexing/2SUM membership query `Omega(M^{1-o(1)})`,
  giving the specific `2M`-query route `Omega(M^{2-o(1)})=Omega(N^{2-o(1)})`
  per target. These do not rule out larger-space full-table routes; e.g. the
  `j=3,b=1/5` scheme gives `n^{3/5}` total, still worse than rho.

**Not claimed / scope:** no ECDLP algorithm is claimed; the note explicitly
states the dense/circuit distinction, the conditional status of Model X, the
heuristic status of Model S's `Z_T` sparsity, and that the real open problem
is a sub-`N^2` structured grid-zero decision algorithm (or a compact
certificate), not the existence of an `O(N)` circuit.

## 5. Summary

- **Verified:** all computational toy claims and output reproduction; the
  filtration theorem under `a>=2, r=2, T` surjective, nonzero points,
  `n` prime; the quotient-rank definitions and informative quotient of
  dimension 1; the permutation/closure/translation/Frobenius/Semaev
  identities; the dense `Theta(N^2)` size bounds, non-reachable nonzero CRT
  coordinates, the `O(N)` circuit caveat, the sampling lemma, the
  linear-space 6SUM/3SUM-Indexing implications, and the `C=V+V` constant
  factor.
- **Must fix for precision:** state edge-case hypotheses (`a>=2`, `r=2`,
  `phi_X` surjective; give `r=1`/`r=0` behavior); fix `min(n,...)` eliminant
  degree; qualify finite vs projective `S4` root-sharing; restrict the
  `o(B^4)`/conditional-barrier claim to `P=O(B^2)` or the 2SUM-query route
  and correct the per-target vs total quantifiers in §5 item 1; write `Omega(M^2)`
  with `M=Theta(N)` specialization; separate all-nonzero CRT coordinates
  from generic monomial support; remove the "at most `m!` solver
  degree/size" and "proved exponent limitation" claims for symmetrization.
- **Overall:** the note's core negative thesis is mathematically supported and
  honestly labeled in most places; the errors are localized overclaims,
  missing edge assumptions, and one wrong bound/infinity-root wording, not a
  failure of the filtration theorem or the representation-size accounting.
