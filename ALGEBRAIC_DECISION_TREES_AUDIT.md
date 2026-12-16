# Audit: ALGEBRAIC_DECISION_TREES_OPTION.md

Audited: `ALGEBRAIC_DECISION_TREES_OPTION.md`, `ALGEBRAIC_DECISION_TREES_check.py`,
`ALGEBRAIC_DECISION_TREES_output.txt`. Read-only; one new file (this audit).

## Bottom line

The central negative conclusion survives: **in the stated query/space models and under
the stated occupancy/preprocessing assumptions, adaptivity does not reduce the
`B^m`-scale dense obstruction to a sub-`B^3` decomposition mechanism, and no ECDLP
algorithm is claimed or implied.** Conditional and heuristic statements are mostly
labelled. However, the note has several exact-constant errors, one real
realizability gap in the M1 proof, and a few accounting/overclaim slips. None changes
the asymptotic `Theta(B^m)` headline or the conditional exponents, but the affected
sentences should not stand as written.

## Verified

- **M2 (main positive theorem).** The all-nonzero-path proof is correct: with
  `U = union {T in D : Q_i(T)=0}`, `|U| <= sum_i deg Q_i`; rejecting forces
  `R_S subseteq U`, accepting forces `D\R_S subseteq U`, hence
  `sum_i D_i >= K_eff = min(K, |D|-K)`. Uniform degree `<=D` gives deterministic
  `h >= ceil(K_eff/D)`. The Yao mixture argument correctly gives randomized
  `h >= (1-2 delta) K_eff/D`. The block-cover tree (blocks of the smaller side,
  degree-`D` product polynomials, zero accepts/rejects by side) achieves
  `ceil(K_eff/D)`. `|D|=(n-1)/2=Theta(p)` is correct.
- **M1, abstract Boolean grid-predicate version.** For arbitrary grid labels with
  the promise "0 or 1 zero", deterministic depth is exactly `G`; randomized
  two-sided error `delta` gives `>= (1-2 delta)G` (not `(1-delta)G`, see below);
  `<=s` zeros gives `Omega((1-2 delta)G/s)`; full-value returns do not help in the
  *unrestricted function* class. Scan/coordinate search is tight.
- **Rank proposition.** `E_{S,m}=V_S^{tensor m}` up to ordering; `V_S` invertible
  for distinct `S` (`B<p` automatic), so rank `B^m`; reduced representation of
  individual degrees `<B` is unique.
- **M3, free-oracle model.** Decision is 1 query (`A_i=S`). Witness search has
  deterministic lower bound `ceil(log_2 G)` (ordered witness) and randomized
  `>= log_2((1-delta)G)` by leaf counting/Yao. Self-reduction uses `1+m ceil(log_2 B)`
  queries (the initial full-box query is redundant under an existence promise).
  Enumerating a queried box's grid points costs `Omega(G)` point checks in the
  worst case (an unreachable target forces a cover of the grid). The "free oracle is
  the missing mechanism" caveat is correct.
- **M4, abstract membership-oracle theorem.** The adversary changing one unqueried
  point to `P' = P union {T-c*}` is valid for an *abstract* oracle `P`; it gives
  deterministic `>=M` (`m=6`, `C` size `M`) and `>=B` (`m=5`). Constant must be
  corrected for two-sided error (below); the structured-realizability limitation
  is explicitly acknowledged.
- **Conditional arithmetic.** With `M=Theta(B^2)`: `m=5`: `B * M^{1-o}=B^{3-o}`;
  `m=6`: `M * M^{1-o}=M^{2-o}=B^{4-o}`; at `B=n^{1/6}` these are `n^{1/2-o}` and
  `n^{2/3-o}`. 6SUM barrier `B^{3-o}=n^{1/2-o}`. `S_idx=O(M)=O(B^2)` fits
  `P_b <= B^{2+o}`; any `T_total <= B^{2+o}` indeed bounds build time/space by
  `B^{2+o}`. MITM `j`-sum cost `B^j + n/B^{j-1}` balances at `B=n^{1/(2j-1)}`,
  exponents `3/5, 4/7, 5/9, 6/11`; best `6/11 > 1/2`. Full-table `C+C` accounting
  (`B^4` preproc, `M` queries/target) is right.
- **No ECDLP algorithm claim / labels.** Explicit disclaimers (lines 6, 594-621);
  U/C/R status codes and "conditional" wording are present for the main rows.
  The check is tiny exact arithmetic only, not an ECDLP pipeline.

## Errors, gaps, and corrections

1. **M1 and M4 randomized constants (two-sided error).** The proofs assume the
   deterministic all-zero/no-witness path always outputs the honest answer. For a
   general bounded-error (two-sided) tree it may err there with probability `<=delta`.
   Yao on the all-zero/single-witness mixture gives
   `q >= (1-2 delta)G` (M1) and `q >= (1-2 delta)M` or `(1-2 delta)B` (M4);
   `(1 delta)` versions hold only for one-sided error. M1 item 3 is likewise
   `Omega((1-2 delta)G/s)`. M2 already uses the correct `1-2 delta`; make M1/M4
   consistent. Asymptotic `Theta`/`Omega` statements are unaffected.

2. **M1 realizability gap for actual `F_T` (most substantive).** The displayed
   adversary changes a single grid coordinate to `1`; that Boolean predicate is
   generally **not** `x -> 1[F_{T'}(x)=0]` for any `T'`, so it does not prove the
   lower bound for the realizable family `{F_T : T in D}`. M4 explicitly flags the
   analogous realizability caveat for `P' = P union {T-c*}`; M1 does not. For real
   targets, each point query `x` is a zero test in `T` of degree `<=2^{m-1}`
   (`S_{m+1}(x_1,...,x_m,T)`), so the valid counting/Yao adversary gives
   `h >= K_{<=s}/2^{m-1}` (det.) and `(1-2 delta)` times that (rand.), or simply
   apply Theorem 2 at `D=2^{m-1}` giving `h >= K_eff/2^{m-1}`. Thus `Theta(B^m)`
   survives for fixed `m` (constant `1/2^{m-1}`, not `G` exactly) **only with
   occupancy `K_eff=Theta(B^m)`**, not unconditionally or with the exact constant
   `G`. Relatedly: (i) the "exactly one zero" promise is largely degenerate for
   actual `m=5` targets (a generic distinct-coordinate tuple contributes `m!=120`
   ordered grid zeros; `z_T=1` is only diagonal/repeated-coordinate); the meaningful
   sparse class is `s>=m!` (still `O_m(1)`), as item 3 hints; (ii) "returning full
   `F_T(x)` does not help" is proved only for the abstract function class, not for
   realizable `T`; (iii) the theorem needs an unreachable target to exist (trivial
   accept if `R_S=D`). Fix: state M1 first as a Boolean-oracle theorem, then add the
   realizable-family version with `K_{<=s}/2^{m-1}` and occupancy.

3. **`K_eff=Theta(B^m)` is heuristic, not unconditional.** Only
   `K_eff <= K <= 2^{m-1}B^m = O_m(B^m)` is unconditional. `K=Omega(B^m)` needs
   occupancy (or another lower bound on distinct sums), and for `m=6` both `K` and
   `|D|-K` need occupancy since `32B^6 > |D|`; for `m=5` the complement is
   automatically `Theta(B^6)` because `16B^5=o(n)`, leaving only `K=Omega(B^5)`
   heuristic. Also the displayed occupancy constant is off by factor 2: balls land
   in `|D|~(n/2)` bins, not `n`. With `lambda=2^{m-1}B^m/(m! n)`, the per-target
   parameter is `2 lambda`; at `m=6`, `K/D` is `1-e^{-2(32/720)}=0.0850...`, not
   `1-e^{-0.0444}=0.0434...` (for `m=5` `lambda=Theta(B^{-1})`, so only the constant
   changes). Exponents are unaffected.

4. **Early-stop exponent at fixed `B=n^{1/6}` (repeated in §4.2 and §5.1 table).**
   At fixed `B=n^{1/6}`, `j=3`: `B^3+n/B^2 = n^{1/2}+n^{2/3} = n^{2/3}`, so
   early-stop is `n^{2/3}`, **not** `n^{3/5}`. The `n^{3/5}` is obtained only after
   re-optimizing `B=n^{1/5}` (as the workspace's `SUM_INDEXING_TRADEOFFS_TOY.md`
   says). Full-scan at fixed `B=n^{1/6}` is also `n^{2/3}`; the listed optimized
   exponents `3/5,4/7,5/9,6/11` and best `6/11` are correct.

5. **M3 exact `ceil(log_2 G)` claim.** Under product boxes `A_1 x ... x A_m`, the
   lower bound `ceil(log_2 G)` is valid, but coordinate binary search uses
   `m ceil(log_2 B)` queries, which can exceed `ceil(log_2 G)` (the check itself
   prints `6 > 5` for `(3,3)` and `(5,2)`). Exact `ceil(log_2 G)` holds for the
   unrestricted-subset variant (`A subseteq X_grid`, line 73); for product boxes it
   is only a lower bound/Theta statement. For a single unordered orbit the bound is
   `log_2(G/m!)+O(1)` (additive `O_m(1)`; the text's `up to log_2(m!)` handles
   deterministic but the randomized lower bound also needs that subtraction). The
   "subsets may also be arbitrary ... results are the same" sentence is true only
   at the Theta/decision level.

6. **M4 missing hypotheses / model wording.** The adversary fixes an unreachable
   `T in D`; the theorem is false without one (if `C+C+C` covers `D`, constant
   accept uses 0 queries). Existence is unconditional for `m=5` at cube-root
   (`|A+C+C|<=B^5 << |D|`) but is occupancy-heuristic for `m=6`. Also "other
   computation free" must explicitly exclude free evaluation of `C+C` from the
   known list `C` (otherwise the oracle is bypassed); the theorem is for an
   arbitrary hidden `P`, as the qualification later says. The additive formulation
   suppresses `±`/x-orbit symmetrization (use `A` symmetric or `±A`; only constants
   change). Randomized proof should spell out the `1-2 delta` Yao step.

7. **Special-list scope of conditional barriers.** The conditional exponents are
   labelled, and §4.1 nicely distinguishes arbitrary-list 3SUM from the special list
   `C=A+A`. But the 6SUM/5SUM inequalities and the `M4 + indexing` row still apply
   the worst-case arbitrary-list conjectures to structured instances (EC factor-base
   x-orbit lists and `C=A+A`). A worst-case conjecture does not automatically lower
   bound a special family; one needs the conjecture in a special-list/random-instance
   form (or a reduction), or a separate assumption. State this once for 6SUM/5SUM
   and for the indexing DS on `C=A+A`; it does not affect the "conditional" label
   but tightens what is assumed.

8. **Minor wording/accounting slips.**
   - M2 rational queries: `A(T)/B(T)=0` equals `A(T)=0` only where `B(T)!=0`;
     zero tests must define/exclude poles.
   - `D` is used both for the target domain `{valid x}` and for the degree bound;
     rename one (e.g. `Dom`, `Delta`).
   - M2(4) "any exact path pays `Omega(K_eff)`": only the all-nonzero/worst-case
     path does; a short accepting path can stop after one low-degree query. Reword to
     worst-case path (the proof indeed lower-bounds the all-nonzero path).
   - Ordered-comparison variant: `Omega(log K_eff)` is false for every `R_S`
     (a clustered/prefix smaller side needs 1 threshold query); correct lower bound
     is `Omega(log(a+1))`, `a<=K_eff` alternations, with `log K_eff` only worst-case
     over `R_S`.
   - §4.2 "fails by `~B^3`": total dense cost `B^7` vs budget `B^2` is excess
     `B^5`, not `B^3`; polynomial degree work `K_eff` is `B^5/B^6` per target,
     excess `B^4`/`B^5` over per-target acceptance budget `B^{1+o}` (or `B^5`
     total over `B`/`B^2` attempts), not uniformly `B^3`. Conclusion unchanged.

## Check script / output

- Rerun with Python 3: `ALL CHECKS PASSED`; wall time ~0.34 s including subprocess
  startup here (the script's own `~1 s` note is conservative; task's `~0.2 s` scale
  is consistent). Output matches the stored UTF-16LE `ALGEBRAIC_DECISION_TREES_output.txt`
  exactly after newline normalization.
- Toy `T101` (`p=101, a=59, b=6, n=107, m=2, B=4`): `G=16`, `|D|=53`, `K=13`,
  `K_eff=13`; zero counts over reachable targets `{1,2,3,4}`; block depths for
  `D=1,2,3,4,8,16` are `13,7,5,4,2,1`; each constructed block polynomial's root set
  inside `D` is exactly its block. These match the note.
- Rank check: `27x27` tensor Vandermonde over `F_101` has rank `27`; matches.
- Box check: `(4,2): lb=4, coord<=4`; `(3,3): lb=5, coord<=6`;
  `(5,2): lb=5, coord<=6`; `2^lb>=G` all true. Note the two `6>5` entries
  illustrate the product-box rounding caveat in item 5.
- Pair-sum toy: `|A|=4`, `M=|C|=10`, `|C+C|=35` over `Z_1000003`; unreachable `T`
  has `10/10` of `T-c` absent from `C+C`; this matches the valid adversary for
  abstract `P`. However the claimed "flipping one unqueried membership answer makes a
  target reachable" is **not what the code verifies**: it only asserts a separately
  constructed `T'=c*+y0` (`y0 in C+C`) is already reachable; it never builds
  `P'=P union {T-c*}` or checks the flipped transcript. The proof step is trivial
  and valid; the §6 sentence overstates the check's coverage. The check also does
  not test M1/M4 randomized bounds or the M2 lower bound itself; the printed
  `2^depth*D >= K_eff` is not a lower-bound verification (it is also true at
  smaller depth in several rows).

## Proved vs conditional vs heuristic

| Item | Status after audit |
|---|---|
| M2 det. `sum deg >= K_eff`, `h>=ceil(K_eff/D)`, block-cover tightness | Proved in query model (exact) |
| M2 randomized `h >= (1-2delta)K_eff/D` | Proved in query model |
| M2 total degree work `Omega(K_eff)` worst-case path | Proved only under explicit per-query degree-cost hypothesis; compact generation not excluded (as stated) |
| M1 abstract Boolean grid predicate | Proved: det. `G`; rand. `(1-2delta)G`; `s`-zero `(1-2delta)G/s` |
| M1 actual algebraic family | Displayed proof gap; realizable bound `K_{<=s}/2^{m-1}` (or Thm 2 at `D=2^{m-1}`), so `Theta(B^m)` only with occupancy `K=Theta(B^m)` |
| `K_eff=Theta(B^m)` | Not unconditional: only `O_m(B^m)`; `Omega` + nonempty complement heuristic (occupancy constants corrected by factor 2) |
| M3 decision/search/self-reduction | Proved in free-oracle model; exact `ceil(log_2 G)` needs arbitrary-subset queries or additive `O(m)` for product boxes; implementation charge valid |
| M4 abstract oracle query count | Proved det. `M`/`B`; rand. `(1-2delta)M`/`(1-2delta)B`; needs unreachable target and hidden `P` model |
| M4 + linear-space 3SUM-indexing `B^{3-o}` / `B^{4-o}` | Conditional on linear-space 3SUM-indexing conjecture applied to the special list `C=A+A`; arithmetic correct |
| 6SUM `B^{3-o}` (`m=6`) / 5SUM `B^{3-o}` (`m=5`) | Conditional on the relevant kSUM conjecture for the structured EC factor-base family; arithmetic correct |
| MITM exponents `3/5,4/7,5/9,6/11`; fixed-`B=n^{1/6}` | Proved accounting; fix fixed-`B` early-stop from `n^{3/5}` to `n^{2/3}` |
| Preprocessing/space `<=B^{2+o}` (`=O(M)`) | Correct accounting; excludes `B^3` tables/full `C+C` (`B^4`) from cube-root budget |
| No ECDLP algorithm / conditional labels | Confirmed; tighten special-list assumption wording and M1/M4 constants |

**Final verdict:** Accept the note's qualitative/no-go conclusion and its M2 core, but
require corrections for items 1-8 above. The defensible headline is:
`Theta(B^m)` query/space obstructions in the stated models (with M1 proven for
realizable targets via the degree-`2^{m-1}` test/occupancy route, not by the
coordinate-flip proof), conditional `B^{3-o}`/`B^{4-o}` bounds on the special lists,
and no `o(B^3)`/sub-cube-root ECDLP claim.
