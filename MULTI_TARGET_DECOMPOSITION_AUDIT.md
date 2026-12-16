# Independent adversarial audit: multi-target bounded decomposition

Audited files (read-only): `MULTI_TARGET_DECOMPOSITION_OPTION.md` (430 lines),
`multi_target_decomposition_toy.py` (320 lines), `multi_target_decomposition_output.txt`.
Checks performed: read all three; reran the toy under Python 3.13; compared output;
re-derived every exponent formula and minimizer; independent exact `Fraction` grid
checks for the envelope, `q_on`, and `P*T` optimization; checked toy controls for
tautologies; inspected output encoding. No existing file was modified.

## Bottom line

The note's main mathematical conclusions are **correct within its stated generic
shared-table / generic-group model**. In particular:

- Pooling target relations changes `K(B+1)` successes to `B+K` and shares one
  `tilde-O(B^2)` solve. **(proved in the linear-algebra model)**
- Best full single-target table exponents are `E_5=5/9` (`m=5,j=5`) and
  `E_6=6/11` (`m=6,j=6`). **(proved by algebra)**
- `E_all(kappa)=max(E_m,(1+kappa)/2)`, `E_avg=E_all-kappa`, and
  `q_on=min((j-1)/(2j-1),(1-kappa)/2)` are all correct and exactly minimize the
  stated cost model. **(proved by algebra; independently grid-checked)**
- Total work is never below `n^{(1+kappa)/2} >= n^{1/2}`; at `K=n^{1/3}` total is
  `n^{2/3}` and per-target average/online is `n^{1/3}`. `P*T>=n` excludes a free
  preprocessing shortcut; `T=n^{1/3}` forces total `>=n^{2/3}` for every `K`. **(proved
  in the generic tradeoff model)**
- No single-target total `O(n^{1/3})` claim is made; the note explicitly denies one.
- The toy reruns successfully, matches the stored output exactly after decoding, and
  reproduces 40/40 on the genuine rank/recovery checks.

However, the audit found **no fatal formula errors but several real rigor/wording
overclaims**, chiefly: three of the six reported 40/40 toy "controls" are vacuous
row/column-count tautologies; the toy's §7 summary overstates what it verifies about
`P*T` and generic floors (those lines are printed formulas, not tested); the
"rho wins exactly when `j beta < (1+kappa)/2`" claim is imprecise; and the §5
`B^4=n^{2/3}` sentence needs a fixed-`B=n^{1/6}` qualifier. Details below.

## Verified

| Item | Result |
|---|---|
| Rank/success count | `B+K` unknowns `(lambda_1..lambda_B, alpha_1..alpha_K)`; rows `sum c_i lambda_i - alpha_j = u`. `B+K` generic anchored rows allow eliminating `K` anchors, leaving `B` equations for `B` logs, then `O(mK)` back-substitution. Naive independent solving is `K(B+1)`. Correct. |
| Savings factor | `(K(B+1))/(B+K) ~ B` for `K >> B`; toy table 12 vs 36, 32 vs 272, 272 vs 4352, 4160 vs 266240 all arithmetically correct. |
| `A_all` | `(B+K)/p_m(B) = n^{max(beta,kappa)+a_m(beta)}`, `a_m=max(0,1-m beta)`. At `beta=1/6`: `m=5` sparse `(B+K)n^{1/6}`; `m=6` saturated `B+K`. Correct. |
| Single-target table | Per-success scan `W_j=n/B^j` in both sparse/saturated ranges (capped at 1 at full saturation); `T_1 ~ B^j + B n/B^j + B^2`; balance `j beta=1-(j-1)beta` gives `beta=1/(2j-1)`, `E_j=j/(2j-1)`. Table values `2/3,3/5,4/7,5/9,6/11` all correct; `E_j` strictly decreases, so best is `j=m`. |
| All-target cost | `f_j=max(j beta, 1+max(beta,kappa)-j beta, 2 beta)`. Exact minimizer verified in both regions: `beta*=1/(2j-1)`, `E_j` for `kappa<=1/(2j-1)`; `beta*=(1+kappa)/(2j)`, `(1+kappa)/2` for `kappa>=1/(2j-1)`. Hence `E_all^{(j)}=max(E_j,(1+kappa)/2)`, and `min_j` is attained at `j=m`. `2 beta` never exceeds the minimum (`<=` with equality only at `j=2`, where it ties, not strictly below). |
| `E_avg`, `q_on` | `E_avg=E_all-kappa=max(E_j-kappa,(1-kappa)/2)`; `q_on=W_j(beta*)` equals `(j-1)/(2j-1)` in the fixed-table branch and `(1-kappa)/2` in the generic branch, equal to `min(...)`. Both verified on `kappa` grid, `j=2..6`. |
| Envelope table | Every entry in the Markdown table matches the formulas (including `kappa=1/3: 2/3/1/3/1/3` and `kappa=1: 1/0/0`); output additionally shows `kappa=1/11` and `kappa=1/9` rows consistently. Thresholds `1/9`, `1/11` correct. |
| Lower bounds / floors | All-`K` generic collision count `q^2/n tilde-> K` gives `sqrt(Kn)=n^{(1+kappa)/2}`; table version `S+Kn/S` minimized at `S=sqrt(Kn)` gives `2sqrt(Kn)`. Any-one-of-`K`: advancing any target has hit probability `S/n`, so `S+n/S -> 2sqrt(n)` independent of `K`; single specified target `sqrt(n)`. Algebra correct (conditional on generic model). |
| `P*T>=n` tradeoff | Minimizing `max(pi,kappa+tau)` subject to `pi+tau>=1` gives `pi=(1+kappa)/2, tau=(1-kappa)/2`, total `2sqrt(Kn)`. With `tau=1/3`: total exponent `max(2/3,kappa+1/3)`. With `tau<=1/3`: minimum `max(2/3,(1+kappa)/2)` (`2/3` for `kappa<=1/3`, `(1+kappa)/2` for `kappa>=1/3`). All independently re-checked exactly. |
| Rho premerge | Cross-target collisions give `alpha_i-alpha_j=v-u`; `K-1` spanning-tree edges plus one decomposed anchor determine all targets. Birthday occupancy: total steps `T`, expected cross-target collisions `(K-1)T^2/(2Kn)`; connectivity needs `T^2/(Kn) ~ log K`, i.e. `tilde-O(sqrt(Kn))`. Correct as tilde statement. |
| Distinctions | All-target total floor `>= n^{(1+kappa)/2} >= n^{1/2}`; at `kappa=1/3`, `E_avg=1/3` and `q_on=1/3` but total `2/3`; for `K<n^{1/3}`, `(1-kappa)/2>1/3`; for `K>n^{1/3}`, total `>n^{2/3}`. Single-target table exponent `E_j` stays `>1/2`. No conflation of single-target total with multi-target average in the main text. |
| Scope/caveats | `0<=kappa<=1`, `K<=n`, duplicates deduplicated; table/advice charged; Bernstein-Lange and concealed preprocessing excluded; generic-model bounds explicitly labeled non-unconditional; open average-case multi-target assumption acknowledged. |
| Toy rerun | Python 3.13, deterministic output; rerun matched stored text exactly after decoding (UTF-16LE file vs console output differ only in encoding; newline-normalized text identical). Runtime ~0.72-0.8 s when stdout is discarded, ~1.2-1.6 s with capture/load: passes `<2 s`, though "well under 1 s" is not robust. Output `40/40` on all reported checks reproduced. |

## Errors, overclaims, and corrections

### 1. Toy rank controls include vacuous 40/40 checks (material toy-rigor issue)

- `rank_controls()` line 126 checks `rank_mod(rows[:-1]) <= B+K-1`. Any `B+K-1`
  rows in `B+K` columns have rank at most `B+K-1`; **this control cannot fail**.
  Its 40/40 is pure dimension counting, not evidence about relation sufficiency.
- Line 141-143 (`ordinary-only`) checks rank `<= B`; rows have `B` nonzero columns
  and `K` all-zero columns, so rank `<= B` is **automatic**. It is a structural
  sanity check, not a numerical test.
- Line 135-138 removes *all* rows for target `K-1` (`targets=list(range(K-1))`),
  giving an identically zero `alpha_{K-1}` column. The Markdown calls this
  "omitting one target anchor" (line 111); it actually tests **omitting an entire
  target**, not removing one designated anchor row while retaining other rows for
  that target. Any single row of a target can serve as its anchor after elimination.
- Full-rank and solve checks (lines 125-133, 159-162) are genuine finite-field
  checks, but the construction forces each target to appear via `targets`; a truly
  random `B+K` target sample can omit a target (coupon-collector event), which is
  why `B+K+o(1)`/log overhead is needed. The doc's `+o(1)` caveat covers this, but
  the toy does not exercise it.

**Correction:** label the first/third/ordinary-only checks as structural
zero-column or row-count controls, not empirical confirmation; describe the
missing-anchor test as "one target absent"; optionally add a seed where random
`B+K` rows miss a target and show the extra attempts needed.

### 2. §7 overstates what the toy verifies (material summary overclaim)

- `multi_target_decomposition_toy.py` lines 284-291 compute
  `tot = max(2/3,(1+k)/2)` and print it; **there is no minimization over `tau` and
  no assertion/check**. Lines 308-313 (all-`K`, any-one, single-target floors) are
  pure `print` strings. Yet Markdown lines 393-396 say the toy checks "minimum total
  with online `q<=1/3` equal to ...; generic all-K, any-one, and single-target
  floors." What exists is formula printout, not verification.
- `opt_exponent` (lines 191-204) evaluates `f_table` at four candidate `beta`
  values and compares to the closed-form target; that is consistency checking, not
  a proof of global minimality. The `i/120` grid (line 233) is a finite spot check
  on `beta in (0,1]`; it is useful but cannot establish the analytic claim.
- The analytic claims themselves are **independently correct** (see Verified), so
  this is a reporting/rigor issue, not a math error.

**Correction:** describe those as "printed evaluations of the proved closed-form
tradeoff" and either add an explicit exact check for the `tau` minimization and
floors or downgrade the §7 wording.

### 3. "Rho wins exactly when `j beta < (1+kappa)/2`" is imprecise (material scope wording)

At fixed `B` (exponent `beta`), compare full total exponents:
`D = max(j beta, 1+max(beta,kappa)-j beta)` (dedicated shared table; `B^2` omitted
as dominated) versus `R = max(j beta, 1-(j-1)beta, (1+kappa)/2)` for rho premerge
with the same-`B` single-target anchor (for `K>1`; `K=1` needs no collision walk).

- If `kappa > beta` (`K>B`) and `j beta < (1+kappa)/2`, then
  `D = kappa+1-j beta > (1+kappa)/2`, while `R=(1+kappa)/2 < D`: rho **strictly
  wins**.
- If `kappa > beta` and `j beta >= (1+kappa)/2`, the table term `j beta` dominates
  both: `R=D=j beta` (tie).
- If `kappa <= beta` (`K<=B`), the anchor scan exponent equals the dedicated scan
  exponent `1-(j-1)beta`, so `R>=D`; in fact `R=D` (tie), even when
  `j beta < (1+kappa)/2` (example `j=6, beta=0.05, kappa=0.02`: `j beta=0.3<0.51`,
  both totals are `0.75`).

Thus strict rho advantage requires **both `K>B` and `j beta<(1+kappa)/2`**; otherwise
premerge ties dedicated work at the same `B`. The optimized envelope
`max(E_j,(1+kappa)/2)` is unaffected and correct. **Correction:** qualify line 210-212
as "strictly beats dedicated work at fixed `B` in the regime `K>B`; for `K<=B` or
table-dominated `B` it ties." Also note the rho protocol's full total includes the
anchor single-target cost, not only the `sqrt(Kn)` walk.

### 4. "Rho keeps advice/table at `n^{E_j}`" needs a storage caveat (moderate)

The *decomposition table* indeed stays at `n^{E_j}`, while total exponent is
`max(E_j,(1+kappa)/2)`. But the collision walk itself takes `tilde-Theta(sqrt(Kn))`
group steps and, with distinguished-point storage, typically `tilde-Theta(sqrt(Kn))`
memory — larger than `n^{E_j}` once `kappa>1/(2j-1)` (e.g. at `kappa=1/3,m=6`, table
`n^{6/11}` vs walk/storage `n^{2/3}`). If "advice" means all stored state, it does
not remain `n^{E_j}`; only the reusable decomposition table does. Under the note's
own rule that memory is charged as work, this does not change the total exponent, so
the conclusion is safe; the wording at lines 206-208 and 239-240 should explicitly
say "decomposition table size," not total advice/storage.

### 5. §5 `B^4=n^{2/3}` sentence is ambiguous and needs a fixed-`B` qualifier (moderate)

Lines 326-329 say: "a matching `tilde-Omega(B^4)=Omega(n^{2/3})` total lower bound
for `B` targets needs an average-case multi-target hardness assumption, which is not
proved." Read without a fixed factor-base qualifier, this conflicts with the note's
own optimized envelope: at `K=B=n^{1/6}` (`kappa=1/6`), `E_all=max(6/11,7/12)=7/12`,
achieved with `beta*=7/72` and table `n^{7/12} < n^{2/3}=B^4`. Even the generic floor
there is `sqrt(Kn)=n^{7/12}`, not `n^{2/3}`. The `B^4` bound is only the fixed
`B=n^{1/6}, K=B` (fixed-`beta=1/6`) per-target 6SUM contribution `K*B^3`; it is not
the optimized multi-target floor and is not proved. Likewise "the early-stop table
optimum `n^{6/11}` is an upper bound" is a **single-target** upper bound; at
`kappa=1/6` the all-target shared-table upper bound is `n^{7/12}` (worse than
`6/11` because total includes more targets).

**Correction:** write "at fixed `B=n^{1/6}` with `K=B` targets, the fixed-`beta`
6SUM-style contribution is `K B^3=B^4=n^{2/3}`; an `Omega(B^4)` lower bound at that
fixed `B` would need average-case multi-target hardness and is not proved; allowing
`B` to optimize gives `n^{7/12}` at `kappa=1/6`." Also label the symbolic-eliminant
claim (lines 335-341) as heuristic where it assumes generic density/Theta(n) and
that multipoint evaluation must materialize dense coefficients; only the degree
upper bound `2^{m-1}B^m=32n` is stated unconditionally.

### 6. Minor notation, wording, and encoding issues

- **Overloaded `E_1` (line 26 vs lines 27, 142-145):** `E_j=j/(2j-1)` makes
  `E_1=1`, but the verdict uses `E_1` for the single-target optimum
  `min_{j<=m} E_j=E_m`. Write `E_single=E_m` or `E_{K=1}`. Also line 28
  `E_all(kappa)=max(E_j,(1+kappa)/2)` should say `j=m` (or `min_j`, which equals
  `j=m`); otherwise `j` is unbound.
- **Line 94-95 wording:** "Sharing never decreases `A_all` ... below the
  single-target `B+1` count" is garbled. Correct statement: sharing reduces
  `A_all` relative to `K(B+1)/p` by factor `(B+K)/(K(B+1))` (up to `~1/B` for
  `K>>B`), but `A_all` remains `>=(B+1)/p` (single-target count), with equality at
  `K=1`.
- **Line 140 "dominated for `j>=2`":** `2 beta* = E_all` at `j=2`, so it is equal
  order there, not strictly smaller; the `T_all` formula already retains `B^2`, so
  no result changes. Say "no larger than `E_all`, and strictly smaller for `j>=3`."
- **Line 149-152 fixed-`beta` checks:** arithmetic verified; note `m=6,j=3` total
  `max(2/3,kappa+1/2)` and `m=5,j=5` total `max(5/6,kappa+1/6)` are correct, as are
  all output rows.
- **Line 101-103 `K=1` edge case:** "tilde-Theta(sqrt(Kn)) group steps for `K`
  targets" is vacuous for `K=1` (no target-target collisions; anchor decomposition
  supplies the cost). The envelope is still correct because `sqrt(n)` is absorbed
  by `E_j>=1/2`; state `K>=2` for the collision count.
- **Line 227 "where both already use generic branch" at `kappa=1/9`:** `m=5` is
  exactly at its threshold `1/9` (both branches coincide), not strictly past it;
  `m=6` is past `1/11`. Values are right.
- **Lines 349-354:** "For one target the total is at least `n^{2/3}`" holds in the
  preceding `T=n^{1/3}` context (and for BL setup); with online time free, the
  generic single-target floor is `2sqrt(n)` (exponent `1/2`), as §5 correctly
  states. Clarify the conditional to avoid contradiction.
- **Output file encoding:** `multi_target_decomposition_output.txt` is UTF-16 LE
  with BOM (`ff fe`), not ASCII/UTF-8; the file-read tool rejects it as binary.
  Content is valid and matches rerun stdout after decoding. Consider regenerating
  as UTF-8 with explicit encoding for portability.
- **Runtime claim:** docstring says "runtime well under 1 s"; measured ~0.72-0.8 s
  (stdout discarded) but up to ~1.2-1.6 s with capture/load. Still `<2 s`; soften
  "well under 1 s" to "about 1 s".

## Proved vs conditional vs heuristic

**Proved in the stated model / algebra**
- Rank counting `B+K` vs `K(B+1)`, anchor elimination, `tilde-O(B^2)` shared LA.
- Single-target table exponents `E_j=j/(2j-1)` and best full tables `5/9`, `6/11`.
- Exact all-target minimization `E_all=max(E_j,(1+kappa)/2)`, `E_avg`, `q_on`;
  pointwise `T_all(K,B)>=T_1(B)` at fixed `B` and `min_B T_all>=E_j`.
- Fixed-`beta=1/6` exponents; `P*T>=n` optimization algebra; `2sqrt(n)` any-one
  shared-table argument (given table hit rate `S/n`); birthday scaling of
  cross-target collisions (up to `polylog`).
- Toy finite-field rank/recovery 40/40 (for the tested seeds, with forced target
  coverage).

**Conditional on generic-group / random-encoding / literature assumptions**
- All-`K` generic lower bound `tilde-Omega(sqrt(Kn))` via `q^2/n` collision counting
  (generic-group/random-function model; not unconditional for EC groups).
- Generic preprocessing tradeoff `P*T>=n` (strictly, generic-model result for table
  size `S`, hence for `P>=S`; not unconditional for algebraic algorithms).
- 6SUM and 3SUM-Indexing barriers; repository kSUM-Indexing exponent claims (cited,
  not re-derived here; they are worst-case/single-target conditional statements).

**Heuristic / unproved (appropriately caveated in places, but should be explicit)**
- An average-case multi-target lower bound matching `B^4` at fixed `B=n^{1/6}`;
  the note explicitly says it is not proved.
- Genericity/density `Theta(n)` of the shared eliminant, `Theta(B^4)` dense
  representation, and `Omega(n)` cost to "multipoint-evaluate" it (representation-
  dependent; only the degree upper bound `32n` is claimed unconditional).
- "Random-support occupancy" full rank with exactly `B+K` rows and random target
  coverage (toy uses forced anchors; actual random collection needs `o(1)`/log
  overhead, which the note allows).
- Claims that no non-Bernstein practical algorithm achieves single-target total
  `n^{1/3}` are model-relative/scope exclusions, not unconditional impossibility
  for all non-generic algorithms; the note generally states this caveat correctly.

## Summary of findings

1. **Main formulas and conclusions: accepted.** No error found in `E_j`, `E_all`,
   `E_avg`, `q_on`, the `5/9`/`6/11` best tables, `sqrt(Kn)` scaling, `P*T>=n`
   tradeoff, `n^{2/3}` total at `K=n^{1/3}`, or the single-target vs all-target
   distinctions. The requested "no single-target total `n^{1/3}`" property holds.
2. **Toy core: reproduces and passes `<2 s`; output matches.** Genuine checks:
   pooled `B+K` full rank/recovery 40/40 and ordinary-plus-anchors full rank 40/40;
   exact exponent table arithmetic; grid/candidate spot checks.
3. **Toy rigor: needs edits.** `B+K-1` deficiency, ordinary-only deficiency, and
   missing-target deficiency are tautological zero-row/zero-column/dimension facts,
   not informative 40/40 experiments; §7 claims more `P*T`/generic-floor
   verification than the code performs.
4. **Text corrections recommended (none reverses the thesis):** qualify "rho wins
   exactly when"; clarify decomposition-table size vs total walk/storage; add the
   fixed-`B=n^{1/6}` qualifier to the `B^4` sentence and note the optimized
   `n^{7/12}` envelope at `kappa=1/6`; disambiguate `E_1`/`E_j`; soften the `<1 s`
   runtime claim; regenerate output as UTF-8 if portability matters.
