# Adversarial audit: function-field divisor sieving on genus-1 `E/F_p`

Audited files:
- `FUNCTION_FIELD_SIEVING_OPTION.md`
- `function_field_sieving_option_toy.py`
- `function_field_sieving_option_output.txt`

Method: line-by-line algebra/divisor/cost check; independent curve checks
(primality, discriminant, point count `#E(F_p)`, trace/Hasse bound, `G` on
curve); independent rerun of the toy (stdout compared modulo timing columns;
instrumented copy in temp used only to inspect unprinted counters);
cross-check of the numerical table and controls. Existing workspace files
were not modified.

## Bottom line

**PASS on the core divisor/line-pencil mathematics, the toy reproducibility,
and the negative verdict within the stated heuristic model — with several
corrections/clarifications.** The exactness lemma is proved and correct, the
norm identity is correct under the exact-pole-order hypothesis, the pairing
obstruction is correct, and all 12 toy runs reproduce. The `Theta(n)` and
`p^{2(d-1)/d}` totals are heuristic (up to a logarithmic row-count factor),
not a theorem and not a lower bound. Three wording/theory errors should be
fixed: the bare `L(D_aux)` claim in §1.2, “constant field remains `F_p`”
under base extension in §5, and the `O(log w)` cost claim for a general
degree-`w` principal divisor in §1.1. The §6 random-tuple probability wording
and the finite-toy “13 zero rows among accepted rows” wording also need fixes.
No ECDLP solver or `O(n^{1/3})` claim is made; the document explicitly
disclaims both.

## Verified

### 1. Divisor, norm, line-pencil, and pairing math

- `L(wO) = {a(x)+b(x)y : deg a <= floor(w/2), deg b <= floor((w-3)/2)}`
  has dimension `w` for `w >= 3`; poles at `O` have `ord_O(x)=-2`,
  `ord_O(y)=-3`. Riemann–Roch on genus 1 gives `l(D)=deg D` for
  `deg D >= 1`.
- For `V=L(wO - sum_{j=1}^k [P_j])`, `dim V = w-k = d` (distinct `P_j`,
  `d >= 2`). For a nondegenerate pencil `f_t=u+tv` in `P(V)`, each free
  signed FB point gives at most one finite mark `t=-u(P)/v(P)` (or no mark
  when `v(P)=0, u(P)!=0`; base points `u(P)=v(P)=0` are rejected).
- **Exactness lemma is correct.** If `d` distinct free signed points share a
  finite bin `t`, then `f_t` has `k+d=w` distinct zeros (prescribed plus
  marked). A nonzero function in `L(wO)` with pole order `<=w` cannot have
  `w` distinct zeros unless its pole order is exactly `w` and its zero
  divisor is exactly those points. Hence the zero divisor is principal, its
  geometric sum is `O`, and the row is a genuine relation. No false
  positives; more than `d` marks at one finite `t` is impossible.
- Signed-orbit rows are correct: a zero at `-P_i` contributes `-1 mod n` to
  column `i`; rank `B_x-1` with rows orthogonal to the true log vector
  `lambda` gives a 1-D nullspace spanned by `lambda`, and normalizing
  `lambda_G=1` recovers `alpha=lambda_Q mod n`. Inverse-pair rows
  `{P,-P,Q,-Q}` cancel columnwise to the zero row (formal identities) and
  must be filtered.
- **Norm/resultant identity is correct:** for `f=a(x)+b(x)y` on
  `y^2=F(x)=x^3+ax+b`, `N_f(x)=a(x)^2-F(x)b(x)^2` is the quadratic norm;
  the zeros of `f` project to the roots of `N_f` with the stated
  multiplicity. For exact pole order `w`, `deg N_f=w` deterministically:
  odd `w` leading term `-b_top^2 x^w`, even `w` leading term
  `a_top^2 x^w` (not merely “generically”). If `b(x_0)!=0`, the unique zero
  over `x_0` is `(x_0,-a(x_0)/b(x_0))`; if `a(x_0)=b(x_0)=0`, both points
  over unramified `x_0` are zeros. Toy factor base excludes `y=0` branch
  x-values, so the signed count `2B_x` is exact.
- **Pairing/character obstruction is correct.** `n | p-1` implies
  `t == 2 (mod n)`; for `n > 2 sqrt(p)+2`, `|t-2| < n` forces `t=2`, hence
  `n=p-1` even, impossible for prime `n` when `p>3` and `n>2`. Thus
  `gcd(n,p-1)=1` for the large prime-order curves in scope, `mu_n` is
  trivial in `F_p^*`, `E[n]` is not fully rational over `F_p` (only the
  cyclic subgroup `E(F_p)` is), and rational Weil/Tate/Miller characters
  are trivial. Nonzero `f(T) in F_p^*` cannot encode additive relations in
  `E(F_p)`; Weil reciprocity only reproves principal-divisor identities.

### 2. Cost claims and FFS contrast

- `M_smooth ~ N_free^d/(d! n)`, `|P(V)| ~ p^{d-1}`, random line has
  `p+1` functions, hence
  `h(d,k) ~ (p+1)/p^{d-1} * N_free^d/(d! n) ~ N_free^d/(d! n p^{d-2})`.
  The `(p+1)/p` factor is a constant and the formula matches the `p` finite
  `t`-values actually marked (the `t=infinity` function is skipped).
- `L_rel ~ 1/h = d! n p^{d-2}/N_free^d`;
  `C_rel = N_free * L_rel = d! n p^{d-2}/N_free^{d-1}` (times `O(w)` per
  mark evaluation); `C_coll ~ B_x C_rel ~ const * n p^{d-2}/B_x^{d-2}`.
  Memory `O(wB_x)` factor-base/evaluation data and `O(B_x w)` relation
  matrix are right.
- Optimization is algebraically correct under the model: sparse LA
  `~B_x^2 w`, collection `~p^{d-1}/B_x^{d-2}`; balance
  `B_x^d ~ p^{d-1}` gives `B_x ~ p^{(d-1)/d}` and
  `T ~ p^{2(d-1)/d}`: `d=3: 4/3`, `d=4: 3/2`, `d=5: 8/5`, `d=6: 5/3`,
  tending to `2`. All exceed rho `p^{1/2}`.
- For `d=2,k=1,w=3`: `C_rel ~ 2n/N_free ~ n/B_x`, collecting `~B_x` rows
  costs `~n`; with `B_x=O(sqrt(n))` LA `~B_x^2 w ~ n`, total `~n`. A
  single-target query costs `Q ~ n/B_x`; at `B_x=n^{1/2}` this is `n^{1/2}`
  and at `B_x=n^{1/6}` it is `n^{5/6}`. For `d>=3`, `Q ~ (n/B_x)^{d-1}`,
  at balance `n^{(d-1)/d}`. The table’s collection/query/total entries and
  the `d>=3` exponents are consistent.
- FFS contrast is structurally right: over `F_{q^k}`, the field of
  constants is small `F_q`, degree-`<=d` primes number `~q^d/d << q^k`,
  and smoothness is degree-ratio driven; over `F_p` with `k=1`, degree-1
  places already number `~p=n` and degree-`>=2` places number `~p^d/d > n`,
  so there is no degree-based small-base-field factor base. Class group
  `Pic^0(E)(F_p) ~= E(F_p)` has order `~p`.
- Higher-dimensional families: a `P^j` family has `~p^j` functions; marking
  zero hyperplanes costs `~B_x p^{j-1}`, smooth functions
  `~p^j (B_x/p)^w`, giving the same marking-cost-per-relation
  `~p^{w-1}/B_x^{w-1}` for every `j`; only `j=1` keeps per-line storage
  small. This counting argument is correct (still heuristic).

### 3. Toy claims and independent rerun

- Curves verified independently: `p` and `n` prime, nonzero discriminant,
  `#E(F_p)=n` by direct point count, traces `t=-5` (`T101`), `-15` (`T211`),
  `-3` (`T1009`), `|t|<=2 sqrt(p)`, `G` on curve, `Q=17G`.
- Rerun: 10.96 s wall (script internal 9.66 s vs reported 8.58 s; normal
  machine variance). **All non-timing output lines match exactly.**
- 12 configs; candidate bins `1212`; accepted rows `1199`; rejected zero
  rows `13` (`3+3+7` in the `w=4` generic runs); no other rejections
  (`geom_fail=log_fail=fzero_fail=0`). Instrumented temp run: `overfull=0`
  in every run; base-point resamples only small counts
  (`0,0,0,6,0,0,1,7,0,0,2,3`), consistent with degenerate-line rejection.
- Every run has rank `B_x-1`, a 1-D nullspace equal to the true log line,
  `alpha=17`, and `[17]G=Q`; all verification flags true.
- Observed hits/line track Eq. (1) across `d=2..5` (finite-count noise
  largest for rare `d=5` runs).
- **Direct random control:** `N` chosen for ~5 hits; observed 5,5,5,5,4,4
  hits; ratios `87.9–231.1` vs p=101,211, matching the `~p` sharing gain.
  (`line_marks/hit` uses candidate bins including zero rows, which is the
  right comparison to direct smooth-function counting.)
- **Random-ball control:** all 12 rows give `0` coincidental true zeros.
  Candidate rates are of the same occupancy order; lower at p=101, nearly
  equal at p=1009, as reported. Occupancy collisions alone don’t give
  relation rows without algebraically enforced zeros.
- **Even-pencil control:** counts and zero rows reproduce exactly:
  `T101 4276/4276`, `T211 8534/8534`, `T1009 2510/2510`,
  `nonzero_rows=0`; all are inverse-pair identities.
- **Norm/resultant check:** output reproduces `t=48`, roots
  `[10,44,78]`, norm coefficients `[84,5,92,85]`, norm values `[0,0,0]`.
  Independent consistency check: leading `-b_0^2=85 mod 101` is nonzero, and
  coefficients/roots satisfy Vieta (`sum roots=31`, `product=81 mod 101`).
- Toy wording error: the 13 zero rows are among **1212 candidate bins**, not
  “among ~1200 accepted rows” (1199 accepted rows exclude them). Also
  “13 zero rows ... are inverse-pair `{P,-P,Q,-Q}`” is right for `w=4`.

## Errors and corrections

1. **Divisor theory (§1.2, lines 98–99) — substantive wording error.**
   “For general controlled pole divisor `D_aux` ... `f in L(D_aux)` has zero
   divisor `Z` with `sum Z = sum D_aux`” is false without an exact-pole
   condition: `f in L(D_aux)` only gives `div(f)=Z-P` with `0 <= P <= D_aux`,
   so `sum Z = sum P`, which equals `sum D_aux` iff `P=D_aux`. Correct
   statement: if `div(f)=Z-D_aux` (exact pole divisor), or if `f` has
   `deg D_aux` zeros, then `sum Z=sum D_aux=R`. The line-sieve exactness
   lemma and target variant are still valid because hitting `w` distinct
   zeros forces exact pole degree `w` and hence `P=D_aux`; only the bare
   `L(D_aux)` sentence needs the fix.

2. **Base extension constant field (§5, lines 410–413) — substantive error.**
   If one base-changes `E/F_p` to `E/F_{p^k}`, the function field is
   `F_{p^k}(E)` and its constant field is `F_{p^k}`, **not** `F_p` (the
   prime-field points are a sparse subgroup of `E(F_{p^k})`). If instead one
   keeps `F_p(E)` and uses its closed points of degree `k` over `F_p`, the
   constant field is `F_p`, but that is not the same as working over
   `F_{p^k}`. The negative conclusion is unchanged (in fact stronger: the
   base field is at least as large), but the sentence must be corrected.

3. **Miller cost overclaim (§1.1, lines 80–82) — minor/moderate.**
   `f_{m,P}` has construction/evaluation cost `O(log m)` point and field
   operations, but a general degree-`w` principal divisor supported on `w`
   arbitrary rational points costs `O(w)` point/field operations (a product
   tree has `O(log w)` depth but `O(w)` total work). The correct claim is:
   Miller functions avoid `w` independent exponentiations and cost
   `O(log w)` for power/multiple divisors, `O(w)` for a general explicit
   divisor. §4.2 correctly uses `O(w)` for verification.

4. **Sparse random hypergraph rank/row count (§4.2–4.3, lines 289–291) —
   cost-accounting correction.**
   “`~B_x` rows (a sparse random hypergraph may need a small multiple of
   `B_x`)” is true in finite toy size ranges, but asymptotically a uniform
   random `w`-sparse matrix/hypergraph with `m~B_x` rows has isolated
   vertices/components (rank deficiency linear in `B_x`); reaching rank
   `B_x-1` needs `m ~ (B_x/w) log B_x` rows, or explicitly connected
   supports/cleanup rows. Thus the heuristic totals should read
   `tildeTheta(n)` and `tildeTheta(p^{2(d-1)/d})` (log factors), not plain
   `Theta`, unless connectivity is designed in. The polynomial exponents,
   comparison with rho, and negative verdict are unchanged.

5. **Semaev tuple probability wording (§6, lines 429–432, 456) — wording /
   comparison error.**
   “A random `m`-tuple of factor-base points sums to a target with
   probability `~B^m/n`” conflates expectation with probability: the
   *expected number* of factor-base `m`-tuples summing to a target is
   `~B^m/n`, while the probability for a uniformly random factor-base
   `m`-tuple is `~1/n` (for `m=6`, `B=n^{1/6}`, the expected count is `~1`).
   The downstream `A_total ~ n/B^{m-1}` is the expectation calculation and
   is right. Likewise “the occupancy probability per random function is the
   same order as Semaev’s random `m`-tuple probability” is not literally
   true: FFS smooth fraction is `~(B/p)^w/w!`, while Semaev per-tuple hit
   probability is `~1/n` (or per-target expected count `~B^m/n`). What is
   true is that both are governed by the same random-sum heuristic and the
   sieve gains no extra density over random divisor splitting; the table’s
   exponents are unaffected.

6. **`d=2` “necessarily `k>=1`” (§4.3, lines 326–327) — minor exception.**
   `w=2, k=0, d=2` is a legitimate pencil in `L(2O)=span{1,x}`, but every
   zero divisor is an inverse pair `{P,-P}` and every row is a formal zero
   row. Say “for informative rows (or `w>=3`), `k>=1`.” Also `w=2` should
   be excluded explicitly from the unprescribed `d=2` family.

7. **Minor items.**
   - §2.1 (line 148–149): “at least `B_x+#aux` rows” is off by one for a
     unique projective solution; `B_x+#aux-1` independent rows suffice.
   - §1.3 (lines 107–112): exact pole order makes the leading coefficient
     of `N_f` nonzero deterministically (not merely “generically”); at a
     branch point `y=0` with `a(x_0)=b(x_0)=0` there is one point, not “both
     signs” (toy excludes branch points).
   - §4.1 finite marking: `v(P)=0` skips the `t=infinity` function; at most
     one function per line (a vanishing fraction `1/(p+1)`) is unmarked. It
     is absorbed in constants; the exactness statement is for finite bins.
   - §7.2 direct control cost unit: one line mark evaluates two linear
     forms `u(P),v(P)`, while one direct mark evaluates one `f(P)`, so
     literal field-operation ratio is `~p/2` (still `Theta(p)`); the stated
     ratios use the one-mark convention consistently.
   - §7.1/doc line 364: “13 zero rows among ~1200 accepted rows” should be
     “13 zero rows rejected among 1212 candidate bins (1199 accepted).”

## Proved vs heuristic

**Proved (algebraic/geometric):**
- Abel/Jacobian criterion over `F_p` (including Hilbert 90 rationality);
  Riemann–Roch `l(D)=deg D` for `deg D>=1` on genus 1; basis and dimension
  of `L(wO)`; pole orders `2,3`.
- Miller identities `div(l_{P,Q}/v_{P+Q})` and `div(f_{m,P})`.
- Norm identity `N_f=a^2-Fb^2`, zero-set/multiplicity correspondence, and
  `deg N_f=w` for exact pole order `w`.
- Exactness/no-false-positive lemma for finite bin hits in the `L(wO)`
  pencil; impossibility of `>d` marks; inverse-pair rows are zero rows;
  rank `B_x-1` + orthogonality recovers the log line and `alpha`.
- Pairing obstruction `gcd(n,p-1)=1` for `n>2 sqrt(p)+2` (large prime-order
  curves), trivial `mu_n` in `F_p^*`, no rational nontrivial character.
- Corrected cost algebra: Eq. (1)–(2) and optimization exponents *given*
  the uniformity/independence/connectivity assumptions; direct-vs-line
  sharing ratio `~p` in the heuristic.

**Heuristic (not theorems):**
- Uniform-sum count `M_smooth ~ N_free^d/(d! n)` and expected hits/line
  Eq. (1); independence of lines/bin hits; constant-factor occupancy
  corrections.
- `C_coll`, `C_rel`, `L_rel`, `Q(d,k)`, the `Theta(n)`/`p^{2(d-1)/d}`
  totals (up to log factors as above), and sparse LA
  `O(B_x^2 w)` (Wiedemann/Lanczos with random preconditioning).
- Random sparse hypergraph rank yielding `~B_x` rows; finite-field random
  behavior of the toy controls.
- “Best”/negative verdict for the analyzed line-pencil/divisor-sieve family
  only; no lower bound against arbitrary algorithms, higher-dimensional
  families, non-pencil methods, or sub-`B^3` 6SUM/bounded-decomposition
  oracles. Embedding degree `ord_n(p)` being generically huge is a generic
  heuristic/standard expectation, not a theorem for every curve.

**No overclaim found on ECDLP/`O(n^{1/3})`:** the document explicitly labels
the cost analysis heuristic, states no `O(n^{1/3})` ECDLP algorithm is
obtained, and lists what would refute the negative verdict. The toy only
recovers `alpha` for `n<=1013` from its own generated relations; it is not
an ECDLP solver at cryptographic scale.

## Summary scorecard

| Area | Result |
|---|---|
| Divisor/Jacobian/RR, line-pencil exactness | Correct |
| Norm/resultant and signed x-orbit rows | Correct; minor `L(D_aux)` statement fix |
| Pairing/character obstruction | Correct |
| Cost exponents (`Theta(n)`, `p^{2(d-1)/d}`) | Correct under heuristic model; add `log B_x` row factor / tildeTheta caveat |
| Toy 12 configs, 1199 accepted rows, 13 zero rows, ranks/nullspaces/alpha=17, 0 failures | Reproduced exactly (timing varies) |
| Controls (direct ~p, random-ball 0, even pencils all zero, norm PASS) | Reproduced exactly |
| ECDLP/`O(n^{1/3})` overclaim | None |
| Required fixes | `L(D_aux)` exact-pole hypothesis; extension constant field; Miller `O(log w)` wording; hypergraph log factor; §6 probability wording; minor wording/off-by-one items above |
