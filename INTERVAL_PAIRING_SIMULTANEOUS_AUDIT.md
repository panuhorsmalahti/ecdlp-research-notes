# Independent audit: simultaneous involution/translation interval-pairing follow-up

**Files audited:** `INTERVAL_PAIRING_SIMULTANEOUS_OPTION.md`,
`interval_pairing_simultaneous_toy.py`,
`interval_pairing_simultaneous_output.txt`, `RESEARCH_LOG.md` Sec. 159
(lines 4744-4768), plus the noted corrections in
`INTERVAL_PAIRING_AUDIT.md`. No existing file was modified.

**Method.** Read all deliverables; checked proofs and definitions by hand;
reran the script directly and from a temporary copy outside the repository;
parsed and compared all 57 Markdown table rows against the captured output;
independently re-enumerated all 120/5040 orderings for `n=5,7`; checked the
planted `r+2` cycle and its split/BFS counts; spot-checked sentinels, fold
keys, and shifted/folded identities in code versus text.

---

## Bottom line

- **Math core verified:** `r=1+|B|`, minimal affine-pair interpretation,
  composition bound `r(g o f) <= r(f)+r(g)-1`, fold identities, joint
  `R3/R4` definitions, endpoint-qualified deletion sizes, and the planted
  `<= 2 r_sig` bound are correct.
- **All numeric artifacts/replays verified:** all 57 option-table rows match
  the captured output; reruns are deterministic apart from timing/header
  lines; every control/range claimed in the option document reproduces.
- **The missing control family is closed for the stated scope:** twelve
  public involution-aware fold/combined orderings were added and measured
  jointly. This closes the audit gap; it is still a finite test of twelve
  constructed public orderings, not a classification of all simultaneous
  orderings (the option's caveat says this).
- **Negative/stopped verdict stands for all tested public/admissible
  orderings** and all three fixtures/shifts. No `O(n^(1/3))` or ECDLP claim
  is present.
- **Two corrections are needed** (neither changes counts or the verdict):
  1. the script/output narrative claim `R3 = r_other` and
     `T&IG = r_other - 1` is **false for all 12 `I_0`-folded rows**;
  2. the option's `sim_both_lexmin_x` key formula is **inaccurate for the
     `{O,G}` pair** (sentinel `(1,0)` is used, so `O,G` sort last, not first).
  Plus two minor wording corrections on shifted folded rows and the
  `0.9533` shift bound's scope.

---

## 1. Mathematics and definitions

### Verified

- **Runs/breakpoints/pairs (option Sec. 1.1, script `metrics`).**
  `B(pi)={i in [0,n-2]: |pi(i+1)-pi(i)| != 1}`, `r=1+|B|=n-A`. Consecutive
  `+1,-1` adjacencies would force `pi(i+2)=pi(i)`, contradicting injectivity,
  so adjacency edges form monotone runs and minimal affine-pair count is `r`.
  The script's assertions (`r==n-A`, `len(runs)==r`, breakpoint/run-boundary
  equality) are sound. Singleton-orientation convention is consistent.
- **Composition bound (Sec. 1.1).** `T_G=I_G o I_0` and
  `T_G^{-1}=I_0 o I_G`. If `i` is a `g o f` breakpoint outside `B(f)`, then
  `{f(i),f(i+1)}` is an adjacent value pair crossing a breakpoint of `g`;
  injectivity makes each such adjacent pair occur at most once, giving
  `|B(g o f)| <= |B(f)|+|B(g)|`, i.e. `r(g o f)<=r(f)+r(g)-1`. Script asserts
  it for shift `G` and `dG` on every row/control. Correct.
- **Fold identities (Sec. 1.2).** If `r(I_G)=1`, then `pi_{I_G}` is the full
  reversal `R(i)=n-1-i` (identity is impossible by cycle type), so
  `pi_T=R o pi_0`; differences change only sign, hence `r(T)=r(I_0)` and
  `B(T)=B(I_0)`. If `r(I_0)=1`, `pi_G=pi_T o R`, giving `r(I_G)=r(T)` and
  `B(I_G)={n-2-i: i in B(T)}`. Correct; asserted for all folded rows.
- **Joint `R3/R4` (Sec. 1.3).** `R3=1+|B(T) u B(I_0) u B(I_G)|`,
  `R4=1+|union including B(I_Q)|`, `ovlp=sum_r-4-(R4-1)`.
  Scalar control `(2,2,2,2)`, `B(T)={n-2}`, `B(I_0)={0}`, `B(I_G)={1}`,
  `B(I_Q)={k}` gives `R3=4`, `R4=5` (`k=37,73,701` distinct from
  `0,1,n-2`), `ovlp=0`. Verified.
- **Endpoint qualification (Sec. 1.4).** Deleting `O->G` and
  `Q->Q+G` from the cycle `0->1->...->n-1->0` gives component containing
  `Q=[k]G` of size `k` and the other of size `n-k` for all `1<=k<=n-1`.
  The `2<=k<=n-2` interior-edge sentence is correctly restricted; `k=1`
  gives singleton `{G}` with deleted entering edge `O->G`, and `k=n-1` gives
  singleton `{O}` with deleted entering edge `Q->O`. Output has 18 exact BFS
  rows (`scalar` and `lex_affine_xy` x `k=1,k_fix,n-1` x 3 fixtures), all
  PASS.
- **Sharp `r+2` control.** Independently checked `n=15` cycle
  `[7,0,1,8,9,14,13,12,11,10,6,5,4,3,2]` is a single cycle with `r=5`
  (runs `[0]`, `[1,2]`, `[3,4]`, `[5,9]`, `[10,14]`), cuts at `6` and `8`
  are both strictly inside `[5,9]`, splitting gives `5 -> 7 = r+2` pairs,
  forward distance `6->...->8` is `k=3`, BFS sizes are `3` and `12`. PASS.
- **Planted simultaneous controls (Sec. 3.6).** Bound
  `r(sigma^{-1} M sigma) <= r(sigma^{-1})+r(M)+r(sigma)-1 <= 2 r_sig`
  because `r(M)=2` and the inverse of an `s`-block affine permutation also
  has an `s`-block affine representation (`r(sigma^{-1})<=s`). All eight
  targets `{2,3,4,5,6,8,12,16}` reproduce attempts/runs/R3/R4; all rows
  satisfy `<=2 r_sig` and `R3/R4` grow linearly-ish in `r_sig` (for
  fixed four maps `R4=O(r_sig)` follows from piece counts).
- **Alternate `(y,x)` slope tie-break (Sec. 3.4).** Verified: for finite
  `x!=0`, `-P=(x,-y)` has slope `p-s` and negated `y`; slope blocks are
  paired with equal size and reversed internal order, so the nonvertical
  prefix reverses. Vertical block `x=0` (`V=0` or `2`) is self-reversed; `O`
  is a fixed last singleton. If `V=0`, `r(I_0)=2`; if `V=2`, the prefix and
  vertical block remain separated by a breakpoint, giving `r(I_0)=3`.
  Measured `T101/T211/T1009: r(I_0)=3/2/3` (`V=2/0/2`), while
  `r(T_G)=106/221/1008`, `r(I_G)=106/221/1008`, `r(I_Q)=102/224/1012`,
  `R3=R4=n`. Single-involution compression only, not simultaneous.

### Corrections / overclaims in math/proof text

1. **False `R3 = r_other` / full-shared-breakpoint narrative for
   `I_0`-folded rows.** The script/output "Folded identities" summary
   (`interval_pairing_simultaneous_toy.py` lines 1383-1388; output lines
   461-466) says folded orders have `T&I0 or T&IG printed = r_other-1` and
   `R3=r_other`. This is true only when **`I_G` is folded** (`B(I_G)=empty`,
   `B(T)=B(I_0)`); it is false for every one of the 12 **`I_0`-folded**
   rows, where `B(I_0)=empty` but `B(I_G)` is the *reflected* set of `B(T)`,
   not the same set. Examples:
   - `T101 sim_fold_neg_by_IGxmin`: `rT=rIG=88`, `T&IG=70` (not `87`),
     `R3=105` (not `88`);
   - `T101 sim_fold_neg_by_IGxsum`: `r_other=97`, `R3=107`;
   - `T101 sim_fold_neg_x`: `r_other=103`, `R3=107`, `T&IG=98`;
   - `T1009 sim_fold_neg_by_IGxmin`: `r_other=905`, `R3=1013`.
   The option's softer sentence (line 157) "if breakpoints are fully shared
   (folded rows), `R3` can equal..." should scope "folded rows" to the
   `I_G`-folded case (or say "if the surviving breakpoint sets coincide").
   The table numbers themselves are correct; this is a narrative error only,
   and it makes the measured joint complexity *more* linear, not less.
2. **Option combined-order key formula wrong for `{O,G}` (Sec. 2.2,
   lines 252-253).** It states `h_G = min(pt_lex(P), pt_lex(G-P))` for
   `sim_both_lexmin_x`. In code, `pair_key_IG` returns sentinel `(1,0)` for
   any pair containing `O`, so the `{O,G}` pair sorts **after** all finite
   pairs (tie by `pt_lex(P)`, i.e. `O` then `G`), whereas the literal
   minimum `(-1,-1)` would sort it first. The sentinel is also not stated
   for `sim_both_xsum_x`, nor for `sim_fold_neg_by_IGxmin/xsum` when the
   canonical neg representative is `G` (the pair `{G,-G}` then has
   `G-P=O` and receives `(1,0)`; e.g. T101/T1009). The statement that all
   sentinel/combined tie-breaks are documented (Sec. 4 item 4) is therefore
   overstated. Correct the key definitions to say all `pair_key_IG` uses
   return `(1,0)` sentinel for the pair containing `O`.
3. **Minor wording nit (Sec. 1.1, lines 80-84).** "Union ... with fixed-point
   loops ... is an alternating Hamiltonian path" is loose: with loops the
   two fixed-point endpoints gain loops; the path itself has endpoints `O`
   and `F_G`, with the loops merely marking fixed points. Also the path
   order is not literally `O,T_G(O),T_G^2(O),...`; it alternates the two
   involutions and encodes the same scalar orbit. No consequence for the
   measurements.

---

## 2. Script, output, and rerun

### Reproducibility

- Captured file: `interval_pairing_simultaneous_output.txt` is **510 lines,
  40,810 bytes, ASCII/UTF-8 without BOM** (first bytes `61,61,61`).
- Reran directly (`python interval_pairing_simultaneous_toy.py`) and from a
  temp copy with a different cwd/argv; each run produced 510 lines.
  Normalizing only the `Actual argv/cwd` line, the 63 timing-table rows, and
  the final runtime line gives **zero differences** from the captured output.
  Raw diff was exactly 65 lines (1 header + 63 timings + 1 runtime).
- Captured runtime footer `0.872 s`; reruns gave internal `0.919 s` (temp
  copy) and `0.848 s` (direct), external wall about `1.14-1.18 s` in this
  environment. Well under 2 minutes; deterministic content confirmed.

### Verified counts and controls

- **Tables:** all 21 natural rows and 36 involution-aware rows (57 total)
  match the option document's Markdown tables exactly (0 mismatches).
- **Ranges:** natural: `rT/n [0.9813,1.0000]`, `rI0/n [0.2843,0.9408]`,
  `rIG/n [0.9626,1.0000]`, `rIQ/n [0.9626,1.0000]`, `R3/n [0.9990,1.0000]`,
  `R4/n=1.0000`. Involution-aware: `rT/n [0.8037,1.0000]`,
  `rIQ/n [0.9207,1.0000]`, `R3/n [0.8037,1.0000]`, `R4/n [0.9824,1.0000]`;
  folded rows all satisfy `r(other involution)=r(T_G)` and `slack=0`.
- **Scalar control:** `r=(2,2,2,2)`, `R3=4`, `R4=5`, `sum_r=8`, `ovlp=0`,
  `slack=1`; T_G pairs `[0,n-2]->[1,n-1]`, `[n-1]->[0]` on all fixtures.
- **Random controls (40 trials/type/fixture):** all means/sds/ranges in the
  option table match output; `E[r]=n-2+2/n` formula correct; dihedral `R4=n`
  in every trial. Natural max `|z_T|=1.68`, `|z_IG|=1.43` correct.
- **Exhaustive `n=5,7`:** independently re-enumerated all 120/5040
  orderings. Reproduced min `max(rI0,rIG,rT)=2`, minimizers 20 (all 20
  affine) and 42 (all 42 affine); min `rI0+rIG` all=3, non-affine=4;
  non-affine examples `(0,2,3,4,1)` and `(0,2,3,4,5,6,1)` with `(3,1,3)`;
  also confirmed `(1,3,3)` is attainable non-affinely at both sizes.
- **Alt-slope sibling:** T101/T211/T1009 rows
  `rT=106/221/1008`, `rI0=3/2/3`, `rIG=106/221/1008`,
  `rIQ=102/224/1012`, `R3=R4=107/227/1013`. Correct.
- **Shifts `2G/5G`:** all 63 rows parsed; scalar stays `r=2`; folded-`I_0`
  rows keep `r(I_0)=1` and `r(T_{dG})=r(I_{dG})` for all shifts. Natural
  rows min `r(T)/n` over `G,2G,5G` is `102/107=0.9533` (T101
  `lex_affine_yx`/`lex_projective_zyx` at 5G), matching the option's bound
  for the **seven natural rows**. Across all non-scalar tested rows, minimum
  shifted `r(T_{dG})/n` is still linear: `91/107=0.8505` (T101
  `sim_fold_neg_by_IGxmin` at 2G); T211 same ordering at 2G is
  `211/227=0.9295`.
- **Planted controls:** all eight rows and `bound2s` checks reproduce; doc
  table row-for-row matches output.
- **`r+2` control** verified above.

### Corrections needed in option text (minor)

4. **Sec. 3.5, lines 450-452:** "folded `I_G` rows no longer have
   `r(T_{dG})=r(I_{dG})` for `d != 1`" is false if read universally.
   Coincidental equalities occur, e.g. T101 `sim_fold_IG_xsum` at 2G
   (`104=104`), T101 `sim_fold_IG_slope` at 2G (`103=103`), T211
   `sim_fold_IG_slope` at 2G and 5G (`223=223`, `227=227`), T211
   `sim_fold_IG_ysum` at 2G (`225=225`), T211 `sim_fold_IG_xsum` at 5G
   (`222=222`), T1009 `sim_fold_IG_xmin` at 5G (`1013=1013`), T1009
   `sim_fold_IG_xprod` at 2G (`1012=1012`). Reword to "need not have /
   not guaranteed for `d != 1` (the reflected-breakpoint identity holds
   only for the generator used to fold)".
5. **Sec. 3.5, line 446:** `>=0.9533` is true for the seven baseline
   `natural/public` rows, but not for the twelve `sim_*` public rows (e.g.
   `0.8505` at T101 `sim_fold_neg_by_IGxmin`, 2G). Clarify the scope to
   "the seven baseline natural rows"; the conclusion "no shift creates
   sublinear structure" remains true.

---

## 3. Diagnostics, stopping rule, and closure of the missing family

- **Diagnostic-only status:** sorted tables/arrays, scalar orbit ordering,
  and planted/scalar controls are explicitly labelled inadmissible in the
  option, script docstring/output, and log. Full metric tables are marked
  diagnostic only; no sublinear rank/select claim is made.
- **Stopping rule:** criteria 1-3 are correctly tied to observed near-`n`
  runs/random-control scaling, absence of supplied sub-budget/polylog
  rank/select, and full sorted-table/`Theta(n)` orbit data. Criterion 4 is
  correctly **not** triggered: weighted/component-labelled AHT is cited as a
  downstream oracle (not executed), consistent with the prior audit. The old
  "fail all four criteria" wording is not used.
- **No overclaim:** `O(n^(1/3))` appears only as a necessary-condition
  budget/comparison and in disclaimers; ECDLP appears only in disclaimers.
  `r=Theta(n)` is repeatedly qualified as observed finite-toy scaling, not
  an asymptotic theorem. Caveats explicitly admit no proof over all public
  or symbolic orderings.
- **Missing control family:** yes, the audit's missing family
  (`P->-P` and `P->G-P` simultaneous involution orderings) is now addressed
  by 12 public involution-aware orderings (4 `I_0`-folded, 6 `I_G`-folded,
  2 combined), measured with joint `R3/R4`, composition slack, shifts,
  random/planted/scalar controls, and `n=5,7` exhaustive diagnostics. Scope
  caveat: these 12 are a constructed family, not all conceivable simultaneous
  orderings; the two `sim_both_*` keys use the `I_G`-pair key plus `pt_lex`,
  so they are not a symmetric blend of independent `I_0`/`I_G` pair keys.
  The option's stated scope ("all tested public orderings") is accurate.
- **Negative/stopped verdict:** stands for all tested public/admissible
  orderings and all three fixtures/shifts: no tested public ordering has
  sublinear `r(T_G)` (min `86/107=0.8037n`), sublinear joint `R3` (min
  `0.8037n`) or `R4` (min `0.9824n`); folded and alt-slope compressions
  affect only a single involution; scalar/planted `r=2` controls are
  inadmissible because they require orbit/scalar-label data.

**Audit file:** `INTERVAL_PAIRING_SIMULTANEOUS_AUDIT.md`
