# Adversarial audit — symmetrized Semaev bounded-decomposition toy

Audited: `symmetrized_semaev_toy.py`, `symmetrized_semaev_output.txt`,
`SYMMETRIZED_SEMAEV_TOY.md` (read-only; no full F4 rerun). Checks used tiny
SymPy 1.14 tests, pure-Python remainder spot checks, and output/table comparison.

## Bottom line

**Core math, code, exactness rows, controls, and refreshed table are sound.**
The toy supports only a finite-size constant-factor improvement for distinct-x
decompositions; it does not change the asymptotic objective. One remaining
mathematical overclaim and two wording caveats should be corrected (below).
Repository objective status is unchanged: **no practical non-Bernstein
`n^(1/3)` prime-field ECDLP algorithm; objective unmet/blocked.**

## Verified items

- **Semaev polynomials.** `F3expr` is the standard `S3`; `S4` is correctly
  formed as `Res_U(S3(x1,x2,U), S3(x3,T,U))`. Building over Z and reducing
  coefficients mod `p` afterwards is equivalent to building mod `p`. (`m=4`
  branch in `semaev_expr` exists but is unexercised; see caveats.)
- **Symmetrization.** `sp.symmetrize(..., formal=True)` maps formal variables
  in elementary-sum order (`s1=x1+x2`, `s2=x1*x2`, ...), with zero remainder;
  the `s_i -> e_i` substitution is correct. Independent spot checks gave
  `S3`: 9 -> 6 terms and `S4`: 125 -> 35 terms (34 after a mod-101 coefficient
  vanishes for some `T`, matching the note).
- **Remainder encoding.** `g(Z)=Z^m-e1 Z^(m-1)+...+(-1)^m e_m` has the correct
  low-to-high coefficients and signs; the monic long division loop is correct
  and bounded. `L_S(Z) mod g(Z)=0` iff `g | L_S`; since `L_S=prod_{s in S}(Z-s)`
  is squarefree for distinct `S`, any monic degree-`m` divisor has distinct
  roots forming an `m`-subset of `S`. The `m` remainder coefficients therefore
  cut out exactly the distinct-x subset encodings.
- **Witness and brute checks.** Witness elementary sums are computed correctly;
  reachable-target construction produces a genuine signed sum with distinct
  subset, and output shows `sym=True, rem=True` on every row. Brute enumeration
  uses distinct combinations only and matches sym F4 `qdim`:
  `m=2`: `[1,1,2]`; `m=3`: `[1,2,2]`.
- **Direct baseline and controls.** Direct `qdim` counts ordered tuples including
  repeats: `[2,2,4]` for `m=2` and `[6,13,12]` for `m=3` (`13=6*2+1` at
  `m=3,B=4`, consistent with two distinct subsets plus one ordered all-equal
  repeated solution). Controls behave exactly as claimed: `T=5` is
  repeated-only (sym unit/`qdim=None`, direct non-unit/`qdim=1`); `T=0` is
  unreachable even with repetitions (both unit/`qdim=None`).
- **Refreshed table consistency.** Discrete counts match the output file
  exactly. The `m=3,B=5` row is `20/82/35, ~0.011 s`, `qdim=2` versus
  `116/666/290, 4.268 s`, `qdim=12`; reductions are `290/35 ~= 8.3x`,
  `666/82 ~= 8.1x`, `4.268/0.011 ~= 388x` (note's `~380x` is fine). Minor
  sub-millisecond differences in fast rows are covered by the added timing-drift
  sentence.
- **Degree and growth facts.** Remainder max total degree is `B-m+1`
  (checked at `B=3,5,8,12,16,20, m=3`: `1,3,6,10,14,18`), additive `-m+1`,
  not `B/m`. Original `L_S(x_i)` has at most `B+1` terms in one variable.
  Remainder term counts are large and grow rapidly: output confirms `[5,7,7]`
  at `B=5`; spot samples confirm roughly the note's `17-24` at `B=8` and
  `54-72` at `B=12` (as sample/upper counts — see caveats).
- **Scope caveats present.** Distinct-x-only scope, repeated-only exclusion,
  constant `m!` for fixed `m`, no `m=4` build, no full DLP/LA pipeline, and no
  `n^(1/3)`/sub-rho claim are all explicitly stated.

## Errors / corrections

1. **Scaling claim is wrong (lines 97-98).** “roughly quadratic in `B` for
   `m=3`; denses in `m-1` variables for general `m`” should be corrected.
   There are `m=3` variables `e1,e2,e3`, and the weighted support is cumulative
   over all weights up to `B`, so the natural worst-case support is
   `Theta(B^m)` (`Theta(B^3)` for `m=3`), not quadratic. Spot checks:
   max terms/equation `B=8: 24`, `B=12: 72`, `B=16: 159`, `B=20: 295`, which
   track `~B^3` (`(20/12)^3 ~= 4.6`, observed `295/72 ~= 4.1`) rather than
   quadratic (`(20/12)^2 ~= 2.8`). Replace with: “support grows roughly
   cubically in `B` for `m=3`, and up to `O(B^m)` in general; dense in the `m`
   `e`-variables.” This strengthens, not weakens, the negative asymptotic
   caveat.
2. **Term-count ranges are sample-dependent, not universal.** In 10 random
   `S` samples (`p=101, m=3`) the per-equation ranges were `B=5: [4-5,7,7]`,
   `B=8: [14-17, 20-24, 19-23]`, `B=12: [47-54, 63-72, 59-67]`. The note's
   `5-7`, `17-24`, `54-72` are best read as observed/upper ranges, not hard
   bounds. Say “sample/upper counts” rather than implying exact ranges.
3. **“At most `m!`” needs its domain stated.** It holds for the distinct-x
   solution set (ordered distinct tuples -> unordered subsets). Against the
   direct baseline, which also includes repeated-x tuples, the total `qdim`
   reduction can exceed `m!`: at `m=3,B=4`, direct/sym `qdim = 13/2 = 6.5`.
   The text partially says this, but “reduces the solution count by at most
   `m!`” should explicitly say “for the distinct-x solution set”; extra
   reduction comes from excluding repeated-x solutions.
4. **Comparison is not solution-set matched (caveat, not arithmetic error).**
   Sym F4 solves unordered distinct subsets; direct F4 solves ordered tuples
   including repetitions. Thus the quoted `8x`/`380x` gains combine
   representation/degree effects with (i) at most `m!` ordering removal and
   (ii) exclusion of repeated-x tuples. The text acknowledges the counts, but
   the table headline should repeat that this is not a pure representation-only
   speedup; no matched distinct-only direct baseline is run.

## Proved / exact vs heuristic / empirical

**Proved or exact (within the toy encoding):**
- `S3`/`S4` identities, formal symmetrization with zero remainder, and mapping
  `s_i -> e_i`.
- `L_S mod g = 0` iff `g | L_S`; squarefree `L_S` makes this exactly the
  distinct `m`-subsets of `S`; `m` remainder coefficients suffice.
- Remainder degree bound `<= B-m+1`; exact division signs and mod-`p` reduction.
- For fixed `m`, ordering reduction on distinct solutions is `<= m!` (constant
  in `B`); remainder support worst-case grows as `O(B^m)`, not polynomially
  smaller; no exponent improvement follows.
- Toy exactness rows, witness checks, repeated-only and unreachable controls,
  and the refreshed small-`B` F4 metrics as captured (full suite not rerun here).

**Heuristic / empirical / unverified:**
- `O(m^2/B)` repeated-x fraction for random factor bases (combinatorial
  heuristic, not proved for solution sets).
- Claim that large-`B` scaling “may favor the direct sparse system”: plausible
  from dense remainder growth, but untested here.
- `8x`/`380x` speedups are single deterministic toy instances (`m<=3, B<=5`);
  no matched-baseline timing, no scaling sweep beyond term counts.
- `m=4` `S5` term counts (~5,193; literature `5,36,940,...`) were not
  independently verified or assembled; the `m=4` code path is unverified.
- No relation collection, linear algebra, full DLP pipeline, or cryptographic
  scale estimate is provided — as the note itself states.

**Minor code notes (non-blocking):** `sinfo['rem_zero']` is computed but never
asserted/printed; add `assert sinfo['rem_zero']` for defense. `semaev_expr`
advertises an `m=4` branch that the toy never exercises.

## Objective status

Unchanged. This is a positive finite-size algebraic representation refinement
for distinct-x bounded decomposition on a toy curve, not a new prime-field
ECDLP algorithm. The practical non-Bernstein `O(n^(1/3))` objective remains
unmet, consistent with `PRACTICAL_ALGORITHM_STATUS.md` and
`OPEN_PROBLEM_AND_PAUSE.md`.
