# Independent audit: sparse permutation surgery (Priority 10, restricted track)

**Audit file (new only):** `SPARSE_PERMUTATION_SURGERY_AUDIT.md`

**Audited artifacts (unchanged):**

- `SPARSE_PERMUTATION_SURGERY_OPTION.md`
- `sparse_permutation_surgery_toy.py`
- `sparse_permutation_surgery_output.txt`
- `RESEARCH_LOG.md` §144

## Disposition

**Audit PASS with minor documentation/code-label corrections; the negative/stopped verdict stands.**
The exact recovery lemma is sound, the reported measurements and controls are reproducible,
and the stopping rule is correctly triggered for the tested encodings. No `O(n^(1/3))` or
practical ECDLP claim is made or supported. Corrections below are local labeling/precision
issues and do not change any negative conclusion.

## 1. Formalization and segment-graph recovery: verified

- Definition `phi : E(F_p) -> X`, `T = phi o T_G o phi^{-1}`, and
  `E_x = {x in X : T(x) != S(x)}` is consistent. Since `T` and `S` are permutations agreeing
  on `X \ E_x`, their images of `X \ E_x` coincide, hence `T(E_x) = S(E_x)` and
  `x -> T(x)` is a bijection from `E_x` onto the segment-start set `S(E_x)`.
- Cutting edges leaving exceptions partitions each `S`-cycle into `m` weighted segments
  (`m` exceptions on that cycle), each with start `S(x)`, end the next exception in
  `S`-orbit order, and length `dist_S(x, next_exception)` (or `L` for a one-exception cycle).
  Segment lengths sum to the cycle length, and the induced `nextseg` map is a permutation
  whose cycles are exactly the `T`-orbits. Code asserts targets distinct and
  `T(E_x) = S(E_x)`; the `length`/`jump` assertion in `SegmentSolver` is correct.
- Exact successor/predecessor recovery is correct:
  `succ_T(x) = T(x)` on `E_x`, else `S(x)`; `pred_T(y) = S^{-1}(y)` unless `S^{-1}(y) in E_x`,
  in which case it is the unique exception `e` with `T(e)=y`. Distance recovery sums segment
  lengths and offsets exactly, including the same-segment wrap case; the final scalar check
  `[k]G = Q` correctly reduces DLP to
  `k = dist_T(phi(O), phi(Q)) mod n`.
- The parity argument is correct: if two single `n`-cycles differ at exactly two points,
  then `T o S^{-1}` is a transposition (odd), contradicting
  `sign(T)=sign(S)=(-1)^(n-1)`. Independently enumerated all `C(107,2)=5671` successor
  transpositions on T101: **0** are single 107-cycles, matching the script.
- Product-of-cycles controls are valid realizations of `r=2` and `r=4`: splicing one exception
  per `S`-cycle by an `r`-cycle on cycles yields one `n`-cycle and exactly `r` disagreements;
  all 30 planted rows pass `r_meas=r_plant`, single-cycle, and solver checks.

## 2. Measurements, controls, counts, and rerun: verified

- Fixtures T101/T211/T1009 independently checked by naive point count over `F_p`:
  `#E = 107, 227, 1013` (all match), discriminants nonzero, generators have full order `n`,
  and `k_fix = 37, 73, 701` for the listed `Q_fix`.
- Natural-order table (7 orderings x 3 fixtures, `S=+1`):
  `r/n` min `0.990654...`, max `1.00000`, mean `0.997167...`; per-fixture means
  `0.99466, 0.99811, 0.99873`; `r` ranges `[106,107]`, `[225,227]`, `[1011,1013]`.
  Independent recomputation of the full `lex_affine_xy` row reproduces `r(S=+1)` and
  `r(S=-1)` for all three fixtures.
- All reported `S=-1`, affine, `2G`, `5G` ranges and ambient-table entries match the captured
  output. Ambient matches are `0/n` except T1009 `amb_Fp2_coord_neg` with `2/n`
  (`r/n = 0.99803`); all 15 ambient rows satisfy `r/n >= 0.998`.
- Negative-control theory is correct (`n-1` for uniform random permutation vs fixed `S` or
  n-cycle vs random permutation; `n - n/(n-1)` for n-cycle vs fixed/independent n-cycle),
  and the 50-trial means/sds in the option match the output.
- Positive controls: 30 rows (`2 trials x 5 specs x 3 fixtures`), all PASS;
  `9n` all-vertex checks per row (3 calls x 3n succ/pred/dist checks at `m=1,2,5`) gives
  `10 * 9 * (107+227+1013) = 121,230`, verified exactly. 7 target positions per fixture,
  target predecessor/successor, generator-shift `2G`/`5G` target checks, and
  `|E_m| <= m r` all verified. The detailed T211 sample `x0=187` matches the output.
- All basic/major claims in `RESEARCH_LOG.md` §144 agree with the artifacts; it correctly
  records the audit as pending at log-writing time.

**Rerun:** `python sparse_permutation_surgery_toy.py` was run directly from the workspace
(no existing file modified). The 246-line output is deterministic and byte-for-byte identical
to `sparse_permutation_surgery_output.txt` except for the runtime line. On this audit host
the internal runtime was `1.649 s` then `1.014 s` (external first run `3.057 s`), versus the
option's recorded `0.432 s` internal / `0.555 s` external; this is host/load-dependent
timing, not an output or algorithm discrepancy.

## 3. Cost accounting, memory, and status: verified with precision notes

- The stated cost
  `T_total = C_phi + C_S + C_exceptions + O~(r C_jump) + O~(log r) + O(log n)`
  and requirement `r <= n^(1/3+o(1))` for polylog preprocessing/query costs are consistent
  with the segment-graph method. The auxiliary-order multiplicative DLP for affine
  `S(i)=alpha*i` is explicitly charged in the option (§2.1, §4, caveat 5), and the natural
  linear `r` already fails the budget independently of that cost.
- Diagnostic-only full orbit/point tables and full-scan disagreement counts are clearly
  marked in the script docstring, output banner, option preamble, and caveats; planted
  random-conjugacy `phi` is explicitly labeled a control, not an admissible `C_phi`.
  Restricted/special-curve track quarantine and the absence of any `O(n^(1/3))`/ECDLP claim
  are explicit and consistent.

## 4. Corrections / clarifications needed (non-verdict-changing)

1. **`aff_-1` formula mismatch (doc vs code).** `sparse_permutation_surgery_toy.py:721`
   uses `S_neg = [(n - 1 - i) % n]` with comment `# -i mod n`, which is actually
   `S(i) = -i - 1 mod n` (`alpha=-1, beta=-1`), not `S(i) = -i mod n`. The option labels
   this column/table as affine `alpha=-1` without the beta shift. The measured table values
   are for `-i-1` (independently confirmed: e.g. `lex_affine_xy` gives 106/225/1007 under
   `-i-1` versus 107/227/1012 under true `-i`). Both are linear and still trigger the
   stopping rule; correct either the code or the prose to specify `-i-1 mod n`. The
   `S(i)=alpha*i` description for the primitive-root column is exact.
2. **T101 verdict range omitted the 104 case.** The opening verdict gives
   `r in [105,107]` for T101 while listing `S=-1` and both affine `alpha` values; T101
   `bitrev_morton_xy` has `r(aff_prim)=104`. Use `[104,107]` for all four dynamics (or state
   `[105,107]` applies only to `S=+1/-1`). The detailed §3.1 and summary tables correctly
   report `104-107`. Similarly, the stopping-rule phrase `r/n in [0.9907,1.0000]` applies
   to the `S=+1` rows; across all affine/generator variants the minimum is
   `104/107 = 0.9720` (still `Theta(n)`).
3. **Memory `O(r)` needs the untouched-cycle hypothesis.** `SegmentSolver` stores one
   segment per untouched `S`-cycle as well as exception segments, so in general its storage
   is `O(r + u)` for `u` untouched `S`-cycles. In the intended DLP setting `T` is a single
   `n`-cycle, which forces `u=0` when `r>0` and `u=1` when `r=0`; hence `O(r)` holds there,
   but the option should state that qualification. The implemented `locate` is an `O(r)`
   linear scan, not `O(log r)`; the option already acknowledges this as a toy choice, and
   sorted starts/prefix sums would achieve `O(log r)` but are not implemented.
4. **Minor cosmetic/wording items.** No BSGS/DLP routine is executed in the script; the
   `O(sqrt n)` auxiliary-order DLP is an analytical charge (the "toy BSGS" wording should
   not be read as measured runtime). Filtering `E_m` by evaluating `T^m` on each candidate
   is `O(m^2 r)` naively (`O(mr)` frontier construction), harmless for toy `m=2,5`.
   `power_with_exceptions` materializes `S^m` and `T^m` over all `n` points as a diagnostic.
   The script's final self-reported "Output lines: 247" is one more than the actual 246
   lines (off-by-one in the print expression).

## 5. Final verdict

**Negative / stopped verdict: STANDS** for the tested natural/ambient encodings on the
restricted track (`r/n >= 0.99065` for `S=+1`, `r/n >= 0.9720` across all tested natural
dynamics, `r/n >= 0.998` for ambient; all `Theta(n)` and far above `n^(1/3+o(1))`), with
inaccessible exception endpoints and planted-only small-`r` constructions. The segment-graph
recovery theorem and controls validate the mechanism given an explicit exception list, not
an admissible `C_phi`/`C_exceptions`. No `O(n^(1/3))` algorithm or ECDLP claim is made.
