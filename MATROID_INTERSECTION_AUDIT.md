# Independent adversarial audit — MATROID_INTERSECTION (Codex5 Priority 2)

**Audited files:** `MATROID_INTERSECTION_OPTION.md`,
`matroid_intersection_toy.py`,
`matroid_intersection_output.txt`,
and `RESEARCH_LOG.md` Sec. 170. Only this audit file was
created in the workspace; existing files were not modified.

**Bottom line:** the negative / stopped verdict **stands** for the tested public
fixed-low-degree matroid models, and the main empirical/barrier data are
correct. However, the deliverable is **not clean as written**: the
`matroid_intersection` routine has a real exchange-graph orientation bug (a
counterexample exists even in the self-test parameter regime), so the "exact
matroid-intersection implementation" claim and the 40/40 self-test are
insufficient and the script should be patched and rerun. The main family/barrier
results are computed by exhaustive determinants, not by that routine, so they
are unaffected. There are also minor documentation corrections (nonempty-exception
list, a cost-table naming overstatement, Sec. 170 auxiliary wording, and a
runtime non-reproduction). No `O(n^(1/3))` or ECDLP claim is made or supported
by anything below.

---

## 1. Formalization and divisor barrier

### Verified

- **`M_bit`.** Partition matroid with blocks `{e_{i,0},e_{i,1}}`, rank `b`;
  bases select one element per pair and encode `s(B)=sum eps_i 2^i`. Direct-sum
  with a free matroid on `a` auxiliary elements gives rank `rho=b+a`, ground
  size `N=2b+a`; a common basis must contain all `a` auxiliaries plus one bit
  per pair, and `s(B)` is unchanged. Correct.
- **Public `M_Q`.** Linear matroid from columns of `A(Q)`. For a common basis
  `B` of size `rho`, independence in `M_Q` is equivalent to some `rho x rho`
  minor of the selected columns being nonzero. Tested matrices use `r=rho= b`
  (no aux) or `r=rho=b+a` (aux), so the determinant is square and
  `determinant_for_selection` is exact for the tested instances. For general
  `r>=rho`, the theorem's row-minor argument is valid without needing a
  rank-truncation representability assumption (the text's truncation sentence
  is unnecessary and is not exercised by the code).
- **The public condition is respected.** `make_coeff_matrices` seeds its RNG
  only from public data (`SEED_TAG`, tag, fixture curve/order/`G`, field,
  shape, degree, rank cap, `gen_mult`); no `k`, target index, or orbit table
  enters the seed. `make_natural_coeff_matrices` uses public small multiples of
  `G`, not the target log. Planted controls use `k` explicitly and are clearly
  labelled as cheating diagnostic controls. Generator-change runs reseed from
  public `G'` and transplant runs reuse original-`G` coefficients; no
  target-specific selection was found.
- **Barrier theorem.** Under a single rational family `A(Q)` on `E/F_p`,
  entries rational and regular at the `M` distinct targets `T`, and per-entry
  pole degree `<=d`, every `rho x rho` determinant is a nonzero-or-zero
  rational function with pole degree `<=rho d`. If exact recovery holds at
  every target in `T` (in particular, no common base encodes a wrong scalar),
  a fixed candidate `C` can be independent at at most one target, so a nonzero
  determinant vanishes at `>=M-1` points of `T`; `deg(zeros)=deg(poles)` gives
  `rho d >= M-1`. Cancellation cannot increase the pole bound. Correct.
- **Exact `M=n-1` vs `n` correction.** Affine targets `k=1..n-1` exclude the
  pole point `O`: `M=n-1`, hence `rho d >= n-2` (not `n-1`). Projective targets
  including `O` at `k=0`: `M=n`, hence `rho d >= n-1`. The code uses
  `M_targets-1` exactly; e.g. `T17` affine linear is allowed at equality
  `15>=15`, while `T17` projective linear is ruled out `15<16`. Correct.
- **Projective entries.** Homogeneous degree-`D` forms restrict to sections of
  `O_E(D)` of degree `3D`; a nonzero determinant is a section of
  `O_E(rho D)` of degree `3 rho D`, with no poles and at most `3 rho D` zeros.
  This is the right justification for `P(D)` including `O`; it should be kept
  distinct from the rational-function-regular-at-`O` formulation, because the
  affine rational function `F/Z^D` has a pole at `O`.
- **Fields `F_l`, `l != p`.** Coordinate reduction does not define a rational
  function on `E/F_p`; the divisor theorem is correctly not applied
  (`barrier=N/na`). For affine linear families, identical `(1,x mod l,y mod l)`
  vectors force identical matrices and determinants at colliding targets, so
  `exact_correct <= distinct_eval_vectors` is sound.
- **Function-space dimension `3D`.** Analytically, total-degree `<=D`
  polynomials on a smooth elliptic curve reduce modulo `y^2=x^3+ax+b` to
  `A(x)+yB(x)` with pole order `<=3D`, spanning `L(3D O)`, whose dimension is
  `3D` for `D>=1` (`D=0` gives 1, handled separately in the cost code).
  Numerically all four fixtures reproduce monomial counts
  `3,6,10,15,21,28 -> dim 3,6,9,12,15,18` for `D=1..6`. Correct.
- **Function-level `L(mO)` sharpness diagnostic.** Output `min_m=11,17,23`,
  `null_dim=2` on `T11/T17/T23` is correct for the `k=1` missing target. The
  minimal pole degree is indeed `n`, not `n-2`: for odd prime `n`,
  `sum_{k=1}^{n-1}P_k=O`, so there is a principal divisor
  `sum_{k=1}^{n-1}P_k-(n-1)O` and a unique (up to scalar) function in
  `L((n-1)O)` vanishing at all nonzero orbit points. A function vanishing at
  `n-2` of them and nonzero at the remaining `P_t` would require (for degree
  `<=n-1`) an extra zero `Q` with `sum_{i!=t}P_i+Q=O`, i.e. `Q=P_t`, forcing
  it to vanish at `P_t` too; `L((n-2)O)` has no such function. At `m=n` the
  kernel of the `n-2` constraints has dimension 2 and evaluation at `P_t` is
  nonzero. Same group-sum argument works for any missing nonzero `P_t`, not
  only `k=1`. This is *stronger* than the generic bound `m>=n-2`, so the heading
  "sharpness" should be read as "threshold diagnostic", not tightness at
  `n-2`; the document explicitly notes the orbit identity, so no substantive
  error.

### Clarifications/corrections needed in the formalization

1. **"Unique common basis" versus "no wrong scalar" and masks `s>=n`.**
   Since `b=ceil(log2 n)`, bit masks include `s in [n,2^b-1]`, whose encoded
   scalar is `s mod n` (e.g. `T17`, `T101`). The theorem only needs "every
   common base at `Q_j` encodes the correct scalar modulo `n`", not literal
   uniqueness; a second base encoding the same correct scalar is harmless for
   the zero-count argument. The proof phrase "the one target whose scalar
   equals `s(C)`" should say "`s(C) mod n`". The code's `exact_correct` is
   stronger (unique base and mask `==k`), which is fine.
2. **Affine entries defined arbitrarily at `O`.** If affine polynomials have a
   pole at `O`, assigning a finite value at `O` does not make them a regular
   rational family; the `M=n` bound applies only to a genuinely regular family
   / section model (e.g. projective homogeneous forms). The document's
   parenthetical mostly says this, but it is worth keeping explicit.

---

## 2. Re-run, output, and empirical claims

A byte-identical temp copy of `matroid_intersection_toy.py`
(SHA-256 `1AA5303782C39D479045FA0CDD7BD7DEC55208B667C4EF1DD9E620A53F65CB74`)
was run with Python 3.13.14 in the approved temp area. Exit code 0. All 348
output lines match `matroid_intersection_output.txt` **except**
`elapsed_seconds`.

- **Runtime discrepancy:** observed wall `50.897 s`, internal
  `elapsed_seconds=50.161`, versus documented external `23.342 s` / internal
  `23.181`. Output determinism is verified; the ~23 s runtime was **not**
  reproduced on this machine (still under 2 minutes, likely machine/load
  dependent). Do not state 23.3 s as a reproduced benchmark; state ~50 s here
  or report both.
- **Fixtures independently verified:** primes `p,n`, nonsingular
  `4a^3+27b^2 !=0 mod p`, `G` on curve, `#E(F_p)=n`, order `n` with `nG=O`,
  Hasse; all four fixtures (`T11(11,1,5,11,(0,4),b=4)`,
  `T17(17,1,3,17,(2,8),b=5)`, `T23(23,5,3,23,(0,7),b=5)`,
  `T101(101,59,6,107,(78,4),b=7)`) pass.
- **Exact counts verified:** 56 main public family runs (40 `F_p` + 16
  small-field), 174 sweep runs (T11/T17/T23 `6x8=48` each, T101 `6x5=30`),
  24 generator-rebuilt runs + 12 transplant runs, 158 planted targets, 48
  fixed random matrices (`12` per fixture), 120 target-subset trials, 100
  label-permutation trials (4 `lin_p` + `T11 lin_F2`, 20 each), 40 self-test
  trials. All assertions in the committed run passed.
- **Barrier outcomes:** table rows and `RULES_OUT/allowed` logic match
  `rho*d < M-1`; in all 40 `F_p` rows `exact=0`, `unique=0`,
  `singleton_selections=0`, and `max_zeros <= rho*d`. `T101` barrier-allowed
  `poly5_p_Amin` (`rho*d=105=M-1`) and `proj6_p_Pmin` (`126>=106`) are exact 0,
  unique 0, singleton 0 in the main draw and all 5 sweep draws each (6 draws
  per family); `maxzero` main `3/105` and `3/126`. Barrier-allowed `T11/T17/T23`
  higher-degree/auxiliary runs likewise exact 0. This is an empirical zero over
  random/public coefficient draws for allowed degrees, not a proof that every
  coefficient tensor in an allowed regime fails.
- **`T11 lin_F2` artifact verified exactly:** 10 nonzero targets, 4 distinct
  evaluation vectors, 8 colliding pairs, max class 3; classes are
  `{1,7,8}`, `{3,4,10}`, `{5,9}`, `{2,6}`. Targets `k=3,4,10` each have the
  single common base mask `10` (unique targets = 3); only at `k=10` does
  mask `10` equal expected bits `10` (exact correct = 1). Mask `10` is nonzero
  at all three points of its collision class, so `singleton_selections=0`;
  this is a pure collision artifact, not recovery.
- **Controls verified:** planted positive control: 158/158 targets have exactly
  one common base equal to bits of `k`; sample independence queries
  `160/280/280/672` and max exchange arcs `14/21/21/40` match. Fixed random
  matrices: counts `T11 12-16 avg14.33`, `T17 27-32 avg29.83`,
  `T23 29-32 avg30.33`, `T101 125-128 avg126.92`, no unique matrices, max
  exact 0. Subset controls: `m=2` singleton selection counts `29/37/31/25`
  (correct `3/4/1/0`), `m=3` `4/3/3/0`, `m=5` all 0; target-level unique/exact
  hits 0. Label permutations: `lin_p` all avg/max 0; `T11 lin_F2` avg 0.45,
  max 1, original 1. Generator changes: all 24 exact 0/unique 0 and 12
  transplants exact 0. All match output.

### Correction needed (nonempty exception list)

Document Sec. 4.2 says every `F_p` target was nonempty except `rank1_poly2` on
`T11` and `T23`. In fact **eight** `F_p` rows have `nonempty < M`:

| fixture/tag | M | nonempty |
|---|---:|---:|
| T11 `rank1_poly2` | 10 | 8 |
| T11 `rank1_proj2` | 11 | 8 |
| T11 `rank2_proj2` | 11 | 10 |
| T17 `rank1_proj2` | 17 | 16 |
| T17 `rank2_proj2` | 17 | 16 |
| T23 `rank1_poly2` | 22 | 20 |
| T23 `rank1_proj2` | 23 | 20 |
| T23 `rank2_proj2` | 23 | 22 |

All still have `exact=0`, `unique=0`, `singleton_selections=0`; the negative
conclusion is unchanged, but the sentence should list all eight or say
"except some bounded-rank affine/projective rows (see table)".

---

## 3. Exact linear algebra, matroid intersection, and cheating checks

### Verified

- `rank_cols` and `det_square` are correct modular Gaussian elimination with
  prime-field inverses and determinant sign handling. Independent cross-check
  on 107 target/matrix instances (T11/T17/T23 linear, auxiliary, rank-1
  polynomial, projective, plus T11 `lin_F2`) found determinant nonzero iff rank
  equals `rho` and matroid-intersection maximum size matched brute force after
  applying the fix below (`mismatches=0`).
- Exhaustive `(1<<b)` determinant enumeration and `selected_indices` encoding
  are exact at `b<=7`; auxiliary columns are always included. All main family
  counts (`exact`, `unique`, `nonempty`, `singleton_selections`, `max_zeros`,
  barrier outcomes, small-field collision counts) are independent of the
  buggy matroid-intersection routine.
- No target-specific cheating found in public generators or controls; seed key
  and natural construction are public-data-only.

### Substantive bug in `matroid_intersection` (must fix)

The exchange-graph arcs are oriented inconsistently with the chosen
source/sink sets. The code uses:

- source `S0`: addable in `M1`; sink `T0`: addable in `M2`;
- arc `y(out) -> x(in)` when `I-x+y` is independent in **`M1`**;
- arc `x(in) -> y(out)` when `I-x+y` is independent in **`M2`**.

With `M1` sources and `M2` sinks, the standard augmenting-path graph needs the
**opposite** arc association: `y -> x` for `M2` and `x -> y` for `M1` (or,
equivalently, keep the arcs and start from `T0` and end at `S0`). As written,
augmentation can produce a set that is independent in one matroid but not the
other.

Concrete counterexample (same parameter regime as the self-test: `b=3`, aux 0,
`p=5`, `r=3`, `N=6`):

```
A = [[3,4,1,2,3,1],
     [2,2,2,0,1,1],
     [2,1,0,0,0,3]]   over F_5
```

The current routine returns `(1,2,4)`, which is `M_bit`-independent but
`M_Q`-dependent; valid common bases of size 3 exist (e.g. `(0,3,5)` and
`(0,3,4)`). Independent stress over 200 mixed random partition×linear
instances found 7 failures; 500 trials matching the self-test distribution
(seed 1) found 1 failure; 500 with aux found 9; 200 over `F_2` found 19.
The committed `mi_selftest(40)` with seed `1234567` indeed reports 40/40
mismatches 0, so that claim is reproducible but the test is underpowered and
does not catch the bug.

**Impact assessment:** both corrected orientations pass 1000/1000 independent
stress trials and the counterexample. Replaying the ledger's exact planted
controls (158) and fixed random controls (48) with the *buggy* code shows all
158 planted outputs are valid and correct and all 48 fixed-random outputs are
valid size `b` (so the specific reported control outcomes and counts stand),
but the implementation cannot be cited as an exact general matroid-intersection
algorithm. **Required correction:** swap the two oracle conditions in the
exchange-graph construction (or swap source/sink roles), add the counterexample
and broader randomized/aux/`F_2` tests to `mi_selftest`, rerun and regenerate
`matroid_intersection_output.txt` (the planted query/arc sample may remain the
same, but must be re-verified). The negative/stopped verdict does not depend on
this fix because all public-family/barrier/sweep results use exact determinant
enumeration.

### Field/group mismatch

Small-field `F_l` runs (`l=2,3,5,7`, `l!=p`) correctly compute orbit points in
`E(F_p)` and reduce coordinates mod `l` only for evaluation, mark
`barrier=N/na`, and count feature collisions. No invalid application of the
`E/F_p` divisor theorem was found. The `T11 lin_F2` unique bases are explained
by collision classes and not treated as recovery.

---

## 4. Cost accounting, scope, and caveats

### Verified

- `T = C_representation + O(rho N^2 I)` is a valid conservative bound per
  target. (The actual dense basic loop builds `O(N rho)` pairs per augmentation
  round and at most `rho` rounds, so `O(N rho^2 I)` oracle queries is tighter;
  `O(rho N^2 I)` still upper-bounds it since `rho<=N`.)
- Dense independence oracle `I=O(rho^3)` (rank of at most `rho` columns in
  `F^rho`), hence `O(N^2 rho^4)` field operations. With `N=2b`, `rho=b(+a)`,
  this is `O(b^6)=n^{o(1)}` for fixed aux, well below `B=n^{1/3}` asymptotically.
  Small-size raw counts (`16384, 62500, 62500, 470596`) are correctly noted as
  toy constants, not asymptotic obstructions.
- Memory `O(C_rep + rho N + N^2)` (matrix `rho N`, dense/worst-case exchange
  storage `O(N^2)`, coefficient storage) is valid.
- For fixed low-degree families `C_rep=O(rho N)=O(b^2)` and solve is
  `O(b^6)`, so any successful fixed-low-degree public family would give
  `n^{o(1)}` total time. The divisor barrier rules this out once
  `rho d < M-1`, forcing `d_min=ceil((M-1)/rho)~n/b` for a dense
  Riemann-Roch representation. Then `C_rep_min=rho*N*d_min=Theta(N n)=
  Theta(n log n)` coefficients, exceeding `B=n^{1/3}` by `n^{2/3+o(1)}`.
  Monomial total-degree parameterization is larger still (`~D^2/2` monomials
  vs dimension `3D`). Correct asymptotically.
- The `T101` barrier-allowed dense families already have `C_rep` of order
  `10^3` at `n=107` versus `B=4.747` and fail empirically (main + 5 sweep
  draws each).

### Minor correction/clarification on cost-table labels

The `C_rep_minimal` column is the minimal dense coefficient count **within the
tested degree-`D` polynomial/projective subspace** `L(3D_min O)` with
`D_min=ceil((M-1)/(3 rho))`, i.e. `rho*N*(3D_min)`. It is not always the
absolute Riemann-Roch minimum over arbitrary `L(d O)` with
`d_min=ceil((M-1)/rho)`. Finite differences: `T17 P` 300 vs 200, `T23 A/P`
300 vs 250, `T101 P` 1764 vs 1568 (the asymptotic `Theta(n log n)` conclusion
is unchanged). Relabel as model-specific or state the full-RR lower bound
alongside it.

### Scope / no overgeneralization

- Negative result covers the **tested fixed low-degree public families** and,
  via the divisor theorem, all single public rational families below the
  `rho d < M-1` threshold on regular full-orbit targets. It does **not** prove
  that every public construction fails: the barrier is a pole/degree
  obstruction, not a circuit-size lower bound.
- Succinct high-degree arithmetic-circuit / Boolean-coordinate / finite-state
  families are explicitly untested and not ruled out by the divisor bound;
  dense high-degree representations are too large (`Omega(n log n)`).
- Empirical zeros in barrier-allowed low-degree regimes (`T11/T17/T23` higher
  degree, `T101` `D=5/6`) are finite deterministic public draws, not an
  exhaustive search over all coefficient tensors.
- No `O(n^(1/3+o(1)))` algorithm, subpower solver, or ECDLP claim is made, and
  none should be inferred from the conditional cost remark.

---

## 5. Required corrections and verdict

1. **Fix `matroid_intersection`** exchange-graph arc orientation (or swap
   source/sink roles), add the `F_5,b=3` counterexample plus broader stress
   tests, rerun, and regenerate the output/runtime record. Do not describe the
   current routine as an exact general matroid-intersection implementation.
2. **Correct Sec. 4.2 nonempty exception sentence** to include all eight
   bounded-rank rows (or defer to the table).
3. **Clarify cost table** `C_rep_minimal` as degree-`D`-model-specific, or add
   the absolute `L(d_min O)` bound; update runtime record to note observed
   ~50 s on the audit machine if reproducibility of ~23 s is claimed.
4. **Minor textual fixes:** state the barrier conclusion in terms of scalar
   matching modulo `n` (and `s(C) mod n`), note that arbitrary finite values at
   `O` do not make affine pole-bearing entries regular, and in
   `RESEARCH_LOG.md` Sec. 170 replace "allows T11 linear,T17 affine
   linear,T23/T101 higher degree/auxiliary" with the precise statement:
   `T23` auxiliary linear is ruled out (`6*3=18<21`); auxiliary linear is
   allowed only for `T11/T17` (`15>=9`, `18>=15`); `T101` auxiliary was not
   tested and `D=1` would fail (`8*3=24<105`); `T23` degree-2 linear-model
   cases are allowed but still empirically fail. Also "target/label
   permutations no unique" in Sec. 170 is imprecise for `T11 lin_F2`
   (`unique_targets=3`, collision artifact; label-permutation exact max 1),
   though the document states this correctly.
5. **Optional wording:** call the `L(mO)` function diagnostic "threshold
   diagnostic" rather than "sharpness" at `n-2`, since the actual minimum is
   `n`, not `n-2`.

**Verdict:** **negative/stopped verdict stands** for the tested public
fixed-low-degree matroid-intersection route after the above fixes; the buggy
matroid-intersection helper does not invalidate the exact determinant-based
main results or the barrier proof, but it must be corrected before the script
is treated as a validated implementation. The high-degree succinct-circuit
caveat remains open, and **no `O(n^(1/3))` or ECDLP claim is supported**.

**Audit file:** `MATROID_INTERSECTION_AUDIT.md`
