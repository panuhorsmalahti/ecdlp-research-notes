# Independent adversarial audit: large-prime hypergraph option

**Files audited:** `LARGE_PRIME_HYPERGRAPHS_OPTION.md`,
`large_prime_hypergraphs_option_toy.py`,
`large_prime_hypergraphs_option_output.txt`.

**Method:** read-only review; reran the toy; independent Python checks of
occupancy roots, 2-core thresholds, graph surplus asymptotics, modular-rank
experiments, and algebraic re-derivation of the oracle/MITM and extension-field
exponents. Only this new audit file was created.

## Bottom line

**Conditional pass with corrections required.** The main negative conclusion
survives: at `beta = 1/6`, under the stated smooth index-calculus accounting
(`k >= 1`, `B^2` LA floor, no decomposition oracle), multi-LP recycling gives
`n^{7/12}` (`ell=1`) or `Theta(n)` (`ell>=2`) unconditionally, and with a
hypothetical oracle can only tie `n^{1/3}` at `r=4,5,6` with budgets
`delta <= 0, 1/12, 1/6`. The oracle exponents, random-sum exponents,
`ell>=3` `n^{2lambda}` obstruction, and extension-field single/double-LP
formulas check out algebraically under their models.

However the note contains **one substantive accounting/toy error**, **one wrong
random-hypergraph threshold with associated numbers**, and several smaller
inaccuracies that should be corrected before citing it:

1. **Informative-rank off-by-one / toy matrix mismatch.** For the actual
   all-positive relation model (`sum` of `k` smooth points on the RHS, fixed
   `k`, `ell`), `w = rank([A|C]) - rank(A)` is bounded by `min(d, B)`, not
   `min(d, B+1)`; generically `w = min(d, B)`, and `d >= B` already determines
   `alpha` (gauge-fixed `B/B`, as in the earlier recycling toy). The condition
   `d >= B+1` is sufficient but not necessary/iff. The toy's `54/54` pass uses
   `B+2` smooth/aux columns (`smooth + u + v`) and compares to `B+1`; one
   structural dependency (same identity) makes that equality partly forced.
   With the note's actual `B+1`-column matrix (`smooth + Q`) on the same
   fixture, `w = 10`, not `11`.
2. **Wrong 2-core threshold for `ell >= 3`.** The claim
   `(ell-1)c = 1`, i.e. `c = 1/[ell(ell-1)]`, is false for `ell >= 3`. The
   correct random-hypergraph 2-core threshold is
   `c_core(ell) = min_{x>0} x / [ell (1-e^{-x})^{ell-1}]`, with minimizer
   `e^x - 1 = (ell-1)x`: `c_core(3) = 0.8185`, `c_core(4) = 0.7723`,
   `c_core(5) = 0.7018`, `c_core(6) = 0.6371` (not `1/6, 1/12, 1/20, 1/30`).
   The qualitative warning "2-core threshold is not the elimination threshold"
   remains true, but the numeric gap is much smaller than claimed for
   `ell=3..6`.
3. **Table typo for `ell=2`:** "cycles are `O(1)` for fixed `c<1`" must be
   "`c<1/2`" (mean degree `2c<1`); for `1/2 < c < 1` the giant already has
   linear surplus. The rest of the `ell=2` paragraph/output is consistent.
4. **Unsigned vs signed incidence.** The note writes `A[e,j] = 1 ... up to
   sign` and states `rank(A)=V-components` for a connected `ell=2` graph.
   That rank formula is for signed/oriented incidence. The toy and actual
   all-positive relations use unsigned 0/1 incidence over odd characteristic,
   where a connected non-bipartite graph has rank `V` (odd cycles are
   independent); the difference is `O(1)` in the supercritical giant, so
   thresholds are unaffected, but the stated identity does not describe the
   toy's matrix literally.
5. **Minor:** output header says "12 trials/point" while code/note use `10`;
   `N0` direct-row counting is ambiguous/double-counted if `N` already includes
   direct rows; `N >= B+1+rank(A)` omits `-N0` when `N` counts only auxiliary
   rows (and becomes `B+rank(A)` in the fixed-positive gauge model);
   "no sub-`n^{1/3}`" is conditional and must exclude the `k=0` free-oracle
   case (`n^{1/ell}`, e.g. `n^{1/4}` for `ell=4`, explicitly noted in
   Section 6 but easy to over-read in the verdict).

## Verified (recomputed / independently checked)

- **Linear algebra identities:** `d=N-rank(A)`, `w=rank([A|C])-rank(A)` is the
  dimension of the image of `y -> y^T C` on `ker(A^T)`, hence `w <= d` and
  `w <= number of C columns`. Generic random `C` saturates the relevant bound
  subject to the row-sum constraint below. Peeling/balanced-support obstruction
  is correct: a vertex of degree 1 in `supp(y)` forces its relation
  coefficient to zero. `N = d + rank(A)` and `rank(A) <= V` are exact.
- **`ell=1` occupancy:** `d = N - P(1-e^{-N/P}) = P(c-1+e^{-c})` exact;
  `c<1` expansion gives `N^2/(2P)`; root equation and asymptotics
  `sqrt(2BP)` (`P>>B`) / `Theta(B+P)` (`P=O(B)`) are correct. Toy values:
  `sqrt(2*8*160)=50.596`, exact occupancy root `53.41`, output `52` median.
- **`ell=2` threshold:** giant/cycle onset at mean degree `2N/P=1`, i.e.
  `c=N/P=1/2`, is correct. Re-derived surplus in the giant:
  `d/P = rho[(lambda(1+s)/2)-1]`, `lambda=2c`, `s=e^{-lambda(1-s)}`,
  `rho=1-s`; for `lambda=1+eps`, `d/P ~ (2/3) eps^3` (checked numerically),
  giving `N = P/2 + O(P^{2/3} B^{1/3})` when `P>>B`, and `N=Theta(B+P)` at
  finite `B/P`. Note the table's `c<1` typo above; output sweep and
  paragraphs at lines 79-83 already use the correct `c~1/2` statement.
- **`ell>=3` left-nullity:** solved `c=1-e^{-ell c}`: `c3=0.940480`,
  `c4=0.980173`, `c5=0.993023`; `c3*160=150.48`, `c4*160=156.83`, matching
  the note/output. The excess-row picture
  `d ~ N - P(1-e^{-ell N/P})` above transition fits the sweep quantitatively
  (e.g. `P=120`, `ell=3`, `c=1.25`: formula `32.9` vs output `32.8`; `c=1.5`:
  `61.2` vs `61.4`). This is heuristic/empirical, not proved in the note, but
  numerically supported. The warning not to use the 2-core threshold is valid;
  only the claimed 2-core formula/number is wrong (see correction 2).
- **Toy rerun:** full `python large_prime_hypergraphs_option_toy.py` ran in
  `3.99s`-`4.89s` internal (`~5.5s` wall), output identical to the captured
  file except runtime lines. Threshold medians reproduced exactly:
  `N* = 52, 124, 158, 165` for `ell=1,2,3,4` (`P=160,B=8`). Independent-seed
  check (20 trials at `N`, `P(d>=8)`): `8/20, 10/20, 11/20, 8/20`, with
  `N+-2` crossing as expected; medians are robust.
- **`54/54` rank identity:** reruns exactly as printed (`w=[11,...,11]` in all
  54 cells). Interpretation is corrected below; the arithmetic fact is real.
- **Random-sum recycling exponents:** collection cost `Theta(N n/P)` is
  correct for the stated one-candidate-per-trial model. `ell=1`, `P~n`:
  `sqrt(2Bn)=n^{(1+beta)/2}=n^{7/12}` at `beta=1/6`, memory `n^{7/12}`, LA
  `n^{1/3}`; restricted `P` gives
  `N n/P ~ n^{1+beta/2}/P^{1/2}` minimized at `P=n`. `ell>=2`:
  `N=Theta(P+B)`, so `N n/P = Theta(n)` if `P>>B` and `>=n` if `P=O(B)`;
  always `Theta(n)` or worse. Prescribed-`Q`-tuple occupancy
  `N~sqrt(2BQ)`, trials `n sqrt(B/Q)` minimized at `Q=n` giving `sqrt(Bn)` is
  correct.
- **Oracle model:** `mu=B^k P^ell/n`, `T=N/max(1,mu)` and
  `tau_pure=max(beta,1+beta-r beta)`, `tau_free=max(beta,(1-(r-2)beta)/2)`
  (`r<=6`) / `beta` (`r>=6`) are correct for `ell=1,2` after optimizing
  `P` at `mu=1`; `P=n^{(1-k beta)/ell}` examples for `r=4,5,6` are right.
  At `beta=1/6`: values `r=2..6`: `tau_free=1/2,5/12,1/3,1/4,1/6`; delta
  budgets `-1/6,-1/12,0,1/12,1/6`; equivalences
  `r>=4+12delta` (multi-LP) and `r>=5+6delta` (pure) hold on
  `0<=delta<=1/6`. `B^2=n^{2beta}=n^{1/3}` is consistent as the
  Wiedemann/Gaussian accounting floor. MITM numbers (`n^{2/3}` optimized beta;
  fixed `beta=1/6` pair-table `m=3`: `n^{5/6}`; `m=5` 3-sum table `n^{1/2}`
  memory, `n^{1/3}` query, `n^{1/3}` targets, `n^{2/3}` total) are arithmetically
  consistent with the stated table constructions.
- **`ell>=3` auxiliary LA obstruction:** `k=1,ell=3,r=4` saturation gives
  `P=n^{5/18}`, `n^{2lambda}=n^{5/9}`; `k=1,ell=4,r=5` gives `lambda=5/24`,
  `n^{5/12}`. With `P<=B`, `r>=6` via `k=1,ell=r-1`, `P=B^{5/(r-1)}<=B`,
  `mu>=1`, `n^{2lambda}<=n^{1/3}`: correct in the Wiedemann
  `O(E P)=O(N P ell)` accounting. Note this is an algorithmic upper bound
  / absence-of-known-faster-method argument, not a proved lower bound.
- **Extension-field single/double LP:** re-derived under the model
  (`n=q^d`, full `F` size `~q`, `d` summands, probability
  `~(B/q)^{d-ell}`):
  - single (`ell=1`): `N~sqrt(BP)=q^{(alpha+1)/2}`, attempts
    `q^{(alpha+1)/2+(d-1)(1-alpha)}`, balance `2alpha` gives
    `alpha=(2d-1)/(2d+1)`, exponent `2alpha=2-2/(d+1/2)=(4d-2)/(2d+1)`;
    values `d=3..6: 10/7,14/9,18/11,22/13` (and `beta=11/78` at `d=6`) match.
  - double (`ell=2`): `N~q`, attempts `q^{1+(d-2)(1-alpha)}`, balance
    `2alpha` gives `alpha=(d-1)/d=1-1/d`, exponent `2-2/d`; values
    `d=3..6: 4/3,3/2,8/5,5/3` (`d=6: B=q^{5/6}=n^{5/36}`, `P=q=n^{1/6}`,
    total `n^{5/18}`) match.
  - triple ignoring LP elimination: `alpha=(d-ell+1)/(d-ell+2)`, exponent
    `2-2/(d-ell+2)`; `d=6,ell=3` gives `q^{8/5}`; table values
    `d=4..8: 4/3,3/2,8/5,5/3,12/7` match. `d=3,ell=3` is correctly flagged
    degenerate (`k=0`, no small factor-base summand).
  The formulas are heuristic index-calculus accounting (as the note mostly
  states), not rigorous algorithms; the triple column is explicitly an
  optimistic upper bound ignoring `q^2` LP elimination.
- **`k=0` caveat:** single left-null vector with `y^T v != 0` solves `alpha`
  directly, no `B^2` LA; free `ell`-sum oracle gives `P=n^{1/ell}`,
  `N=Theta(P)`, `n^{1/ell}` (`ell=2: n^{1/2}`, `ell=3: n^{1/3}`,
  `ell=4: n^{1/4}`); generic MITM `ell=3`: table `n^{2/3}`, query
  `n^{1/3}`, `n^{1/3}` targets -> `n^{2/3}`; `ell=4`: table `n^{1/2}`,
  query `n^{1/2}`, `n^{1/4}` targets -> `n^{3/4}`. Correct.

## Errors / corrections in detail

### E1. Informative rank, `B` vs `B+1`, and the toy control (substantive)

The note defines `C` as `N x (B+1)` (columns `P_1..P_B` and `Q`; `G`
homogeneous), and claims generic `w=min(d,B+1)`, hence `d>=B+1`
(`N>=B+1+rank(A)` for `N0=0`). For the actual relation model used everywhere
in the note and toy (all-positive `k`-summand decompositions, uniform `k` and
`ell`), this is off by one:

- Every row of `A` has exactly `ell` ones, so `A 1_P = ell 1_N`.
- Every row of the smooth block `C_s` (counting repeated summands) has
  coefficients summing to `k`, so `C_s 1_B = k 1_N`.
- Hence `C_s 1_B = (k/ell) A 1_P` lies in `col(A)`. For every
  `y in ker(A^T)`, `y^T C_s 1_B = 0`: every pure smooth equation produced by
  cancelling LP variables has smooth coefficients summing to zero.

Therefore `w <= min(d,B)` and generically `w=min(d,B)`. The pure equations
involve only `B-1` log differences `x_i-x_B` plus `alpha` (Q coefficient), a
`B`-dimensional space; `B` independent pure equations determine `alpha`.
So with no direct smooth rows, **`d>=B` (equivalently
`N_aux>=B+rank(A)`) suffices generically**; `d>=B+1` is conservative, not
"iff". This is exactly the additive-gauge fix already used in
`RECYCLING_HYPERGRAPH_TOY.md` (`sum of x-coefficients = 0`, rank `B/B`).

If direct smooth rows `N0>=1` are kept separate from the auxiliary count
`N=N_aux`, they are not annihilated by the sum-zero constraint and can fix the
absolute gauge; then the full `B+1` unknowns need `N0+w>=B+1` with
`w=min(d,B)`, i.e. up to `d>=B+1-N0`. If `N` totals all rows including direct
rows, `d=N-rank(A)` already includes `N0` zero rows and `N0+w>=B+1` double
counts them. State the convention explicitly:
`N_aux >= B+rank(A) - N0` in this gauge model (up to direct-row rank), not
`N >= B+1+rank(A)` unless `N0=0` and the extra `+1` is retained.

**Toy issue:** the note says `C` has `B+1` columns, but
`section_informative` builds `C` with `B` smooth columns plus both `u` and `v`
(`B+2` columns) and calls `rank_mixed(..., ncols_C=B+2)`. The identity above
is a forced column relation in `[A|C]` (with `u,v` included), capping the rank
increase at `(B+2)-1=B+1`. That is why all 54 cells show `11=min(d,B+1)`. On
the same fixture, dropping the extra `u` column (the note's actual
`smooth+Q` shape) gives `w=10=B`; random signed smooth coefficients with `v`
give `w=11`. In larger checks with all-positive `actual C_s+v`, `w` saturates
at `B` (e.g. `B=6` trials give `w=6` once `d>=6+`), never `B+1`.

**Fix (either):** (a) keep the all-positive model and correct to
`w<=min(d,B)`, generic `w=min(d,B)`, `d>=B` (`N_aux>=B+rank(A)`) for
`N0=0`; change the test to the actual `B+1`-column matrix and expect `B`, or
(b) declare arbitrary signed smooth coefficients (no fixed row sum), retain
`w=min(d,B+1)`, `d>=B+1`, and fix the toy to use random signed smooth rows
and omit the dummy `u` column. Asymptotically the `+1` does not change any
threshold or exponent, and the Section 2/toy target `d>=B` is actually the
operative condition for the all-positive constructions.

### E2. Random `ell`-uniform hypergraph 2-core threshold (mathematical error)

The note states (Section 2) for `ell>=3`: "the standard branching-process
2-core threshold is `(ell-1)*c = 1`, i.e. `c=1/[ell(ell-1)]`." Both forms are
wrong and are inconsistent with each other (except accidentally at `ell=2`,
where `1/[2*1]=1/2` matches the graph giant threshold). The correct peeling
message equation for an `ell`-uniform random hypergraph with edge density
`c=N/P` is

```
g = (1 - exp(-ell*c*g))^(ell-1),
```

and the nonempty 2-core threshold is the smallest `c` for which a nonzero
fixed point exists:

```
c_core(ell) = min_{x>0} x / [ ell * (1-e^{-x})^(ell-1) ],
minimizer x solving e^x - 1 = (ell-1) x.
```

Numerical values:

| `ell` | note's `1/[ell(ell-1)]` | correct `c_core(ell)` | `c_ell` (occupancy) |
|---:|---:|---:|---:|
| 2 | 0.5000 | 0.5000 (limit `x->0`) | 0.7968 |
| 3 | 0.1667 | **0.8185** | 0.9405 |
| 4 | 0.0833 | **0.7723** | 0.9802 |
| 5 | 0.0500 | **0.7018** | 0.9930 |
| 6 | 0.0333 | **0.6371** | 0.9975 |

The qualitative point ("a 2-core can exist before macroscopic left nullity;
do not use the 2-core threshold") survives, and `c_core<c_ell` for these
`ell`, but the gap is much narrower (`0.82` vs `0.94` at `ell=3`, not
`0.17` vs `0.94`), and the note's numerical comparison is wrong. Also
"incidence matrix typically has full column rank on used vertices" in that
paragraph is dimensionally wrong when the core has fewer edges than vertices;
the intended statement is **no left nullity / rows independent (full row rank
on the core)**, with linear nullity requiring the occupancy/excess regime
near `c_ell`.

### E3. `ell=2` table typo

Section 2 table row `ell=2`: "cycles are `O(1)` for fixed `c<1`; giant cycle
surplus is linear only once `c=2N/P>1`." With `c=N/P`, the subcritical regime
is `c<1/2` (`2c<1`), not `c<1`. For `1/2<c<1` the giant already exists and
its surplus is linear: `d/P ~ (2/3)(2c-1)^3` near threshold (positive linear
for larger `c`); the sweep at `c=0.75` already shows `d=3.2/3.5`. The later
clarification (lines 79-83) and output reading use the correct `c~1/2`, so
this is a table-text typo, not a structural error.

### E4. Unsigned vs signed incidence (scope/clarity)

`A` is introduced as `A[e,j]=1 if L_j in e, up to sign`, and the note uses
`rank(A)=V-components` for connected `ell=2` graphs. That is true for signed
(or oriented) incidence over a field of odd characteristic, and over any
field for oriented graphs. The toy's `rank_mod`/`random_hyperedges` build
**unsigned all-ones** rows, and actual all-positive relations also give
unsigned `A` over `F_n` (`n` odd). Over odd characteristic an unsigned
connected graph has rank `V-b`, where `b` is the number of bipartite
components; odd cycles are independent rather than dependencies. Thus the
toy's `ell=2` nullity is `N-V+b`, differing from cycle rank by the number of
non-bipartite components (`O(1)` in the supercritical giant), and the exact
graph rank formula in the note is not literally the toy's matrix. Thresholds
and scaling are unchanged; either use random signs in the toy / specify a
signed incidence model, or state the unsigned bipartite-component formula.

### E5. Minor bookkeeping items

- **Output header:** section [2] prints "12 trials/point" (hardcoded), while
  the code calls `trials=10`; the note correctly says 10. Captured output and
  rerun agree, including this mislabel.
- **`N` convention / `N0`:** see E1. The verdict's
  "equivalently `N >= B+1+rank(A)`" holds only for `N0=0` and, in the actual
  all-positive model, should be `N>=B+rank(A)`. With separate `N0`, use
  `N_aux >= B+1-N0+rank(A)` (signed model) or the gauge-adjusted version.
- **"No sub-`n^{1/3}`":** true for `k>=1` smooth index calculus under the
  stated `B^2` LA accounting and oracle model. It is not a global lower bound:
  Section 6's `k=0` free `ell`-sum oracle gives `n^{1/ell}` (sub-`n^{1/3}`
  for `ell>=4`), and `B^2` is an algorithmic accounting floor
  (Wiedemann/sparse Gaussian), not an information-theoretic theorem. The
  verdict should carry the `k>=1` / non-oracle scope explicitly.
- **Memory accounting:** the summary table's prime-field rows list dense LA
  memory `n^{1/3}`, while the extension-field row lists `~q` rows/vertices for
  a dense smooth LA of size `B^2=q^{5/3}`; clarify that `~q` assumes sparse
  Wiedemann storage (or add the dense-LA memory).

## Proved vs heuristic / conditional

**Rigorous / algebraic (within the finite-field model):**
- `d=N-rank(A)`, `w=rank([A|C])-rank(A)=dim(image C^T on ker A^T) <= d`,
  `N=d+rank(A)`, `rank(A)<=V`.
- Peeling obstruction (degree-1 vertex in support forces zero coefficient);
  minimal dependencies are balanced cores/trades.
- `ell=1` occupancy formula `d=N-P(1-e^{-N/P})` and its root/small-`c`
  expansion (deterministic rank = number of occupied columns).
- Fixed-positive row-sum identity `C_s 1_B=(k/ell)A 1_P`, corrected `w<=B`
  and gauge-fixed sufficiency of `B` equations for `alpha` (E1).
- Oracle exponent algebra, `tau_free`/`tau_pure` values, `delta` budgets,
  and random-sum cost formula, conditional on the sampling/acceptance model.
- `k=0` linear-algebra reduction to one left-null vector and its MITM counts.
- Corrected 2-core threshold formula for random hypergraphs (standard
  branching-process derivation).
- Finite modular-rank numbers in the toy (over `F_1000003`); note this is
  modular rank, not literally rank over `Q`, though the large odd prime makes
  torsion/genuine drops negligible in these small random tests.

**Heuristic / conditional / not proved here:**
- `ell>=3` random-hypergraph transition `c_ell` and `d~N-P(1-e^{-ell N/P})`;
  small-trade o(P) claim; `ell=2` critical-window constant and finite-`P`
  correction constant. These are plausible random-matrix/random-graph
  asymptotics, checked only empirically by the toy.
- Uniformity/randomness of relations, independence of smooth coefficient rows,
  and existence/density `mu=B^k P^ell/n` of decompositions.
- `B^2` LA floor as a cost convention; Wiedemann `n^{2lambda}` obstruction is
  a known-algorithm upper bound, not a lower bound (no proof no faster
  hypergraph-trade elimination exists).
- Extension-field single/double/triple LP exponents: heuristic index-calculus
  accounting under the stated smoothness-probability model; the "matches
  Thériault/genus `d` table" comparison and `Semaev/Weil-restriction constant
  probability 1/d!` are literature/heuristic inputs, not established in the
  note. Triple column is explicitly optimistic and still loses to `q^2`.
- "Structured pair pools cannot beat `n^{(1+beta)/2}`", "multi-LP tables do
  not improve MITM exponents", and the final "no sub-`n^{1/3}`" verdict are
  conditional on the model/accounting and on `k>=1` (see E5); not
  unconditional algebraic lower bounds.

## Summary

| Item | Verdict |
|---|---|
| `d`, `w<=d`, `N=d+rank(A)` | correct; row-sum gauge reduces generic `w` to `min(d,B)` (E1) |
| Generic `d>=B+1`, `N>=B+1+rank(A)` | sufficient but not iff in actual model; correct to `d>=B` / `N>=B+rank(A)` (or fix signed model/toy) |
| Toy `P=160,B=8` thresholds `52,124,158,165` | reproduced exactly; independent-seed crossing confirmed |
| Toy `54/54` rank identity | reproduced, but matrix has `B+2` columns incl. dummy `u`; actual `C` gives `w=B` (E1) |
| `ell=1` occupancy `sqrt(2BP)`, `Theta(B+P)` | verified |
| `ell=2` graph threshold `P/2`, `Theta(P+B)`, surplus `eps^3` | verified; fix table typo `c<1/2` (E3); signed vs unsigned caveat (E4) |
| `ell>=3` `c_ell` roots `~0.94,0.98,0.99` | verified numerically/heuristically; 2-core threshold claim wrong (E2) |
| Random-sum `n^{7/12}` / `Theta(n)` | verified under model |
| Oracle `tau_free`/`tau_pure`, `r=4,5,6` budgets | verified algebraically; conditional on oracle |
| `ell>=3` `n^{2lambda}` examples `n^{5/9}`, `n^{5/12}` | verified under Wiedemann accounting; algorithmic, not lower bound |
| Extension single/double/triple LP formulas | verified algebraically under heuristic model; `d=3,ell=3` degenerate correctly flagged |
| `k=0` caveat / no sub-`n^{1/3}` | `k=0` analysis correct; scope `k>=1` must be explicit (`k=0` free oracle gives `n^{1/ell}`) |

**Recommendation:** publishable as a conditional negative/structural note
after fixing E1 (either correction to the `B`-gauge accounting and toy C, or
the signed-coefficient model and toy), replacing the 2-core paragraph/numbers
with the correct `c_core(ell)` formula and values, fixing the `c<1/2` table
typo, and adding the `k>=1`/accounting scope to the final "no sub-`n^{1/3}`"
claim. None of these changes alter the main exponents or the bottom-line
"no index-calculus sub-`n^{1/3}` / no practical multi-LP gain at `beta=1/6`"
conclusion.
