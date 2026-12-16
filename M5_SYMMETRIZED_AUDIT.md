# Independent adversarial audit — `M5_SYMMETRIZED_OPTION.md`

**Verdict: PASS WITH CORRECTIONS (no blocking error found).** The symmetrization
statement, support/simplex count, Macaulay/Froberg arithmetic, q=3/q=5 orbit
solver results, and the degree-drop reproduction in the prior evaluator all
reproduce. Two substantive corrections are needed: the degree/support-law proof
sketch in §2 is not valid as written (the theorem itself is true; a correct
proof is below), and the timing table in the note does not match its own
`m5_symmetrized_output.txt` snapshot. Several benchmark/obstruction statements
should be labelled heuristic/empirical rather than proved. Prior
`M5_EXT6_TOY`/`M5_EXT6_AUDIT` aggregate conclusions survive, but their q=3
digit-stage row (40.45) is superseded by 40.73 under the exact evaluator.

## Rerun scope

Read-only audit; no existing file was modified. Reran `m5_symmetrized_toy.py`
end-to-end (18.49 s wall here; deterministic output matches the delivered
output); ran independent scripts for quotient/reconstruction, degree-drop
reproduction, prior-old vs fixed-degree walks at q=3/q=5, MITM relation-key
comparison per attempt, and the prior reduced-system targets. Combined audit
runtime was well under 90 s. Single-run timings vary with machine/load.

## Verified

### Symmetrization, support/degree, quotient/repeated-x semantics
- `S_6` is symmetric in `x_1..x_5`; the map `(x_1..x_5) -> (e_1..e_5)` is
  well-defined over any characteristic.
- The stated ordinary-degree bound `sum a_i <= 16` in the e-basis is **true**
  (but see correction to the proof sketch). For `m=5`: simplex monomials
  `C(21,5) = 20,349`; direct per-variable box `17^5 = 1,419,857`; ratio
  `69.775x`; six components `122,094` vs `8,519,142` coefficients.
- Exact SymPy analog check reproduces: m=2 `9 x-terms -> 6 e-terms`, total
  e-degree 2 = `C(4,2)`, remainder 0; m=3 `125 x-terms -> 35 e-terms`, total
  e-degree 4 = `C(7,3)`, remainder 0.
- Quotient/reconstruction independently checked over F_q by building
  `g_e(Z)=Z^5-e1 Z^4+e2 Z^3-e3 Z^2+e4 Z-e5` and fully factoring over F_q:
  q=3: 21 multisets = 21 distinct e-tuples; 21 repeated, 0 squarefree split
  (`C(3,5)=0`); orbit sizes sum to 243. q=5: 126 multisets = 126 distinct
  e-tuples; 125 repeated, 1 squarefree split (`C(5,5)=1`); orbit sums to 3125.
  Every ordered tuple maps into the same e-set. Thus the splitting filter is
  an exact multiset criterion, and `g | (Z^q-Z)` corresponds only to squarefree
  distinct-x subsets, confirming the repeated-x discussion.

### Macaulay/Froberg arithmetic
- sym m=5: initial homogeneous D=16 columns `hom(5,16)=4,845`; dense initial
  6-row entries `<=122,094`; generic Froberg D_reg=46, `hom(5,46)=230,300`
  columns, `6*hom(5,30)=278,256` rows at D=46, peak Hilbert `30,210` at D=33.
- direct m=5: D=80 columns `hom(5,80)=1,929,501`, dense 6-row entries
  `11,577,006`; generic Froberg D_reg=238, columns `139,389,580`.
- Ratios reproduce: support `69.8x`, initial columns `398.25x`, solve columns
  `605.25x` vs direct; `25.41x` vs chain D=8; `8958.4x` vs sym-m6 top+1.
- sym m=6: support `2,760,681`, initial D=32 `435,897`, complete-intersection
  top D=186, D=187 columns `2,063,130,048`; direct m=6 support `33^6`, initial
  D=192 `2,349,279,569`. Chain counts `14,950 / 5,852,925 / 548,354,040` and
  `40,920 / 38,608,020` all verified. All are generic-form estimates, not
  measured F4 runs.

### q=3/q=5 end-to-end solver and controls
- Rerun matches the delivered output on all deterministic counts:
  q=3 attempts/relations/rel-attempts/fail `11/8/4/7`; q=5 `75/9/6/69`;
  ordered algebraic solutions `135/280`; ordered witnesses `320/280`;
  spurious and verification failures `0/0`; `alpha=735/34` verified.
- Evaluation reductions are exact: q=3 `2673/231 = 11.57x`; q=5
  `234375/9450 = 24.80x`.
- Independent per-attempt key check: sym relation-key sets equal MITM key sets
  on every attempt at q=3 and q=5 (global 8 and 9 keys); sym also equals direct
  per the script's assertions and implied by matching expanded counts/keys.
- Corrected stage averages reproduce: q=3 `82.73, 40.73, 25.09, 13.18, 12.27,
  12.27` (of 243); q=5 `605.05, 125.33, 29.16, 7.68, 4.13, 3.73` (of 3125).
- Controls reproduce: S6 permutation invariance `30/30` each q; reachable
  5-sums `6/6`; wrong-xR nonzero `5/6` q=3 and `6/6` q=5; seven per-target
  controls each q with equal ordered-zero sets, stage vectors, and relation-key
  sets, total ordered zeros `136` (q=3) and `310` (q=5). Component-zero probe
  counts and exact all-functional means `8.98/29.19` reproduce.

### Degree-drop evaluator bug and prior-toy impact
- `m5_ext6_toy.pres` trims trailing zero coefficients via `ptrim`, so it
  returns the resultant of actual lower-degree specializations, not the
  formal-degree-(4,4) resultant specialization. `s6_value` and
  `vals_for_target` call it directly; prior `validate_resultant` cannot catch
  this because its reference `sylvester_det` also trims degrees.
- Reproduced exactly at q=3, `x_R=146`: no `Fcache` triple drops degree; only
  ordered pair `(x_4,x_5)=(2,2)` gives a z-degree-3 quartic (length 4). Old
  `pres` differs from fixed-degree on **27/243** ordered tuples, is
  non-symmetric on **104/243**; fixed-degree Sylvester has **0/243**
  non-symmetric and agrees with a pure 8x8 padded-Sylvester evaluation on all
  243 tuples. Example: old `(0,0,0,2,2)=8` vs fixed `704`; old
  `(0,0,2,0,2)=704` vs sorted `(0,0,0,2,2)=8`, while fixed gives `704` for
  both. Six-argument permutation check on 30 random q=3 tuples also gave
  `120/120` invariance for the fixed evaluator.
- Only one walk target (attempt index 5, `x_R=146`) is affected at q=3; at that
  target old vs fixed stage is `[75,47,15,0,0,0]` vs `[75,50,15,0,0,0]`, with
  both having 0 algebraic solutions. Hence aggregate walk stages change only
  in stage 1: sums `[910,445,276,145,135,135]` -> `[910,448,276,145,135,135]`,
  i.e. `d0=d1=0` average `40.45 -> 40.73`; all other q=3 stage counts unchanged.
- q=5 walk targets and q=5 reduced-system target have no degree drops; q=5
  all counts/stages unchanged. Old and new q=3/q=5 attempts, relations,
  relation-attempts, ordered solutions, witnesses, spurious counts, and DLP
  alpha are identical; MITM is unaffected. Prior reduced-system targets
  (q=3 `x_R=552`, q=5 `x_R=3073`) have zero old/new value differences, identical
  terms and 45/120 solutions, so prior F4/qdim=45 conclusions are unaffected.
- **Impact on prior notes:** `M5_EXT6_TOY.md` line 143 and
  `M5_EXT6_AUDIT.md` lines 65-67 report/endorse q=3 digit-stage average 40.45;
  that row is an artifact of the old trimmed-resultant evaluator and should be
  corrected to 40.73 (with a note that the aggregate relation/alpha/MITM
  claims and q=3 F4 check remain valid). The prior "exact S6 validation"
  statement should be scoped to generic full-degree tuples because its 30/30
  resultant-vs-Sylvester test used degree-trimming references.

## Errors / corrections

1. **Proof sketch of the degree/support law is invalid as written (§2, lines
   45-53).** The claimed coefficient formula `coeff[t^k] = sum_{|a|=k} c_a
   prod_{j=2}^m e_{j-1}^{a_j}` omits terms where `|a|>k` factors partly
   contribute `e_j(rest)` instead of `t` (counterexample: m=2, `P=e_1^2`,
   k=1 has coefficient `2r != 0` but no `|a|=1` term); the subsequent
   "some c_a with |a|=k nonzero iff t^k coefficient nonzero" is therefore
   circular. The theorem is nevertheless true. Clean proof: symmetric
   polynomials with deg_{x_i} <= D are spanned by monomial symmetric
   functions `m_lambda` with `lambda_1 <= D`, a space of dimension
   `C(m+D,m)`. The e-monomials with `sum a_i <= D` have dimension
   `C(m+D,m)` and each is a product of `<=D` elementary symmetric polynomials,
   each of degree 1 in every variable, so they lie in that space; equality of
   dimensions gives the bound. Replace the sketch.
2. **Timing table in the note does not match its output snapshot.**
   `M5_SYMMETRIZED_OPTION.md` lines 220-223 list sym/direct ms per attempt
   `1.22/16.27` (q=3), `7.64/140.61` (q=5), Fcache `1.40/8.61 ms`, MITM
   `1.11/1.13`, totals `.02/.19/.03` and `.84/10.69/.22`; the delivered
   `m5_symmetrized_output.txt` has `1.12/14.91`, `9.26/143.85`, `1.31/11.58`,
   `.55/1.14`, `.02/.17/.01`, `.91/10.97/.23`. Our rerun gave e.g. q=5
   `15.49/166.43` and total `18.49 s`. Deterministic evaluation reductions
   `11.6x/24.8x` are exact; per-attempt wall-clock speedups (`~13x`/`~15.5x`
   in the output, `~18x` in the note) are snapshot-dependent and should be
   labelled illustrative (the note line 232 "~18x faster" is not stable).
3. **"Early rejection saves at most q/(q-1) ... (1.5x/1.25x)" wording
   (lines 171-175).** The expected number of scalar-component evaluations per
   non-solution candidate is `1+1/q+...=q/(q-1)` (`~1.5` at q=3, `~1.25` at
   q=5), i.e. an overhead relative to one component, or a ~4-4.8x saving
   relative to checking all six components; it is not a 1.5x/1.25x speedup
   over full checking. The conclusion "constant factor at best, and a full
   resultant evaluation is cheaper than evaluating a 20,349-term component"
   stands.
4. **No-sparse-linear-combination and "worst-case Macaulay" wording.**
   `component_linear_combo_probe` tests one reachable target per q and
   measures zero densities of coordinates and random combinations, plus an
   exact mean over all functionals computed from zero/nonzero counts; it does
   not test support sparsity of all linear combinations. Say "no sparse
   combination was found in these probes" rather than an unqualified
   no-sparse claim. Likewise `~230,300` columns is a generic-form Froberg
   estimate, not a proven worst-case bound for the structured S_6 system.
5. **"Representation-count obstruction" is heuristic, not a dichotomy
   (lines 323-332).** Generic-group MITM 3+2 is a non-enumerative route that
   neither algebraically solves the descended system nor supplies the stated
   certificate (it costs q^3 precompute + q^2/attempt, total q^4 > q^3 BSGS).
   The `>=q^5/120 entries` statement applies only to an explicit full value
   table, not to arbitrary compressed representations. Qualify this paragraph
   as an obstruction to the obvious enumerative/algebraic routes; the
   conclusion that no practical solver beating BSGS was built is unaffected.
6. **Minor script/docstring mismatch:** `m5_symmetrized_toy.py` lines 20-22
   say relation-key sets are compared against MITM; the code asserts
   sym==direct keys and compares only counts/alpha with MITM. The independent
   per-attempt check here confirms sym==MITM keys anyway, so this is harmless
   but the docstring/code should match.

## Proved vs computed vs heuristic

- **Proved / exact math:** S_6 symmetry; elementary-symmetric invariant ring
  and e-degree/ordinary-degree simplex bound (with corrected proof); support,
  Macaulay and Froberg arithmetic counts (conditional on the Froberg formula);
  bijection between e-tuples and multisets and the split/repeated-x criterion;
  formal-degree resultant specialization behavior; all finite-field toy counts
  under the fixed evaluator (deterministic).
- **Formal conditional asymptotics:** truth orbit solver `Theta(q^5/120)` evals
  per attempt and `Theta(q^7/120)` total under the heuristic `attempts~q^2`;
  MITM `q^3` precompute/memory + `q^2` scans/attempt = `q^4` total (assuming
  `q^2` attempts); full 5-sum table `q^5`; BSGS `q^3`. Generic fixed-degree
  elimination has q-independent generic complexity only under the standard
  fixed-degree/generic-regularity assumption and with catastrophic constants
  (~2.3e5 generic columns, ~1e16 dense F_q ops per attempt); it is not a
  practical algorithm, and no cheap algebraic rejection certificate was built.
- **Heuristic / empirical:** yield `p_5` and attempt-count scaling; repeated-x
  fraction `O(1/q)`; Frobenius/conjugate coefficient density and absence of
  sparse linear combinations; early-rejection constant; the representation
  obstruction wording; the claim that no other non-enumerative method exists.
- **Scope:** no prime-field ECDLP claim, no practical `O(n^{1/3})` claim, and
  no new asymptotic algorithm are claimed by the note; the formal
  `n^{1/3+o(1)}` statement is correctly scoped to the extension-field family
  and an unachieved fixed-degree solver.

## Summary

The symmetrized representation is sound and the reported 20,349-monomial
simplex, 69.8x support reduction, Macaulay/Froberg arithmetic, exact q=3/q=5
orbit-vs-direct-vs-MITM results, and evaluator degree-drop discovery all
reproduce independently. Correct the invalid proof sketch, reconcile the timing
table with the output snapshot, soften the empirical "no sparse combination"
and "obstruction" wording, and attach a correction note to the prior
`M5_EXT6_TOY`/`M5_EXT6_AUDIT` q=3 stage row (40.45 -> 40.73) while preserving
its unchanged aggregate counts, alpha, MITM, and q=3 F4 conclusions. No
practical solver, cheap rejection certificate, or prime-field implication is
presented.
