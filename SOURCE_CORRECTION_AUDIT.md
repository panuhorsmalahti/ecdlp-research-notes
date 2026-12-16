# Source correction consistency audit

**Scope:** read-only review of existing notes in `workspace`; only this file was created. Static consistency check against the S5/S4², Coppersmith, Semaev direct-vs-chain, M5 `40.45`, hidden-shift, and frontier corrections. No scripts were rerun. Runtime < 30 s.

## Bottom line

**Partially consistent; the full correction is not yet cleanly landed.** The headline S5 corrections, Coppersmith correction, Semaev tail note, M5 `40.45` annotations, and the hidden-shift line 65 fix are present and substantively correct. **The frontier does not meet the requested "title/body through §92, no pending contradictions" condition**, and `TROPICAL_SEMAEV_OPTION.md` still contains stale S5-derived `d4 = 24`, dense-Bézout, and Macaulay numbers downstream of its patched S5 row. These do not change the negative research verdict, but they are material internal contradictions for a reader relying on the current text.

## Verified

- **`TROPICAL_SEMAEV_OPTION.md` headline S5 data corrected.** Lines 51 and 54 give true fixed-`T` S5 as the full `[0,8]^4` box, `9^4 = 6561` over `Z` (including `(8,8,8,8)`), `T=0` exception `5961`, and mod-101 counts `T55 6488, T40 6457, T65 6477, T32 6513, T6 6472`. The old `5157/5193` figures are explicitly identified as the `S4(x1..x4)^2` resultant-variable bug. Lines 140, 161, 203 and the appended correction (231–248) repeat the correction and mark the old direct-m4 F4 probe `5157/5163/13.85 s` INVALID.
- **`COPPERSMITH_SEMAEV_BOX_TOY.md` S5 statement patched.** Lines 127–128 correct the earlier assumption: nonzero-`T` S5 is the full box with `6561` terms over `Z` and top monomial `(8,8,8,8)`, with `T=0` having `5961`; S6/S7 remain uncomputed. No stale "not full box / degree 24 / no top monomial" claim remains there. `COPPERSMITH_SEMAEV_BOX_AUDIT.md:123–130` agrees.
- **`SEMAEV_DIRECT_VS_CHAIN_TOY.md` superseding note present.** Lines 76–78 explicitly say the m=4 `5193/5157`, degree-24 numbers above came from `S4(x1..x4)^2`, not true S5; true fixed-`T` S5 is the full `9^4=6561` box (`T=0: 5961`), degree `0..32`; m=2/m=3 conclusions are unaffected.
- **M5 `40.45` corrected/pre-fix marked.** `M5_EXT6_TOY.md:143` reads `40.45 (pre-fix; corrected 40.73)` and lines 291–295 explain the evaluator bug, sum `445 -> 448`, and unchanged aggregate counts. `M5_EXT6_AUDIT.md:66` likewise marks `40.45(pre-fix; corrected 40.73)`. No unqualified `40.45` remains in either file.
- **`HIDDEN_SHIFT_DECIMATION_OPTION.md:65` patched.** It now says sequential small-`g` sampling uses an addition chain, random-access sampling incurs scalar-multiplication overhead, and no cube-root shortcut follows. It no longer calls hidden shift "strictly worse" in that paragraph; the header line 5 also says "not strictly worse in every model".
- **Frontier content partially present.** §83 tropical geometry is at line 239; §91 and §92 are at lines 336–356; the `y`-recurrence bound is correct at line 270 (`ceil((L-3)/4)` normally, `ceil((L-2)/4)` with Abel sharpening); model-scope qualifiers are present at lines 363–368; the unmet-objective/no-candidate/no-crypto-estimate statements remain intact (lines 3–9, 161, 315–316, 330–333).

## Remaining issues

### 1. Frontier title, snapshot, and source-status text still contradict §91/§92 (material)

`RESEARCH_FRONTIER_STATUS_20261215.md` still carries the pre-§92 header/status:

- Line 1: title says `consolidated through §90`; line 12 says `updated through RESEARCH_LOG.md §90`; line 165 heading says `Consolidated update §61–90`; line 309 says snapshot `updated through §90`.
- Lines 313–314 still say the Wagner and polynomial-coefficient recurrence studies `are in progress/pending audit at time of writing`, even though both are written up in the same file at lines 336–356 and have option notes/log entries (`WAGNER_GENERALIZED_BIRTHDAY_OPTION.md`, `POLY_RECURRENCE_BOUND_OPTION.md`). Their independent audits are genuinely absent, so "unaudited" is accurate, but "in progress" is stale; lines 339 and 347 mark them `(?91, audit pending)` / `(?92, audit pending)`.
- Lines 310–311 still say `M5_EXT6_TOY still quotes old pre-fix q3 stage 40.45`; that is no longer true (the toy marks it pre-fix and gives corrected `40.73`).
- The §91/§92 addendum heading and several labels use literal `?` instead of `§` (`Added after ?90 (?91?92)`, `?83`, `?85`, `?91`, `?92`), an encoding/formatting defect.
- `RESEARCH_LOG.md:2996–2997` claims the frontier was brought through §92 and "frontier now consistent through§92"; the current frontier file contradicts that completion claim.

This is the largest remaining inconsistency: a reader stopping before the addendum still sees coverage only through §90 and stale `40.45`/in-progress claims.

### 2. `TROPICAL_SEMAEV_OPTION.md` still has stale S5-derived constants in its body (material)

The appended correction (lines 242–247) says `d4 24->32`, BKK savings `3,3,5 -> 3,4,5`, direct dense drop-L m4 `256/864/2048`, and direct-m4 Macaulay `6545/7770/47905` hom / `58905/73815/814385` affine. Those edits were not propagated to the body:

- Line 89 still states `d_4=24` and BKK savings `3,3,5`.
- Lines 100–110 table still gives dense Bézout direct drop-L m4 as `192/648/1536` (`24 B^3`) instead of `256/864/2048` (`32 B^3`).
- Lines 127–134 table still lists `direct m=4, n=4, d=24` with `D=24/26/48`, hom `2925/3654/20825`, affine `20475/27405/270725`; these are the old degree-24 values, not the corrected degree-32 values.

The S5 support/count row itself is fixed, so this is a downstream numeric inconsistency rather than a recurrence of the old S5 claim. Also minor: line 3 still calls the old toy runtime "dominated by the `S5` resultant", although that old m=4 computation was the buggy `S4^2` resultant; and the audit endorsement at lines 214–218 still says "Verified ... S4/S5 terms" while the linked `TROPICAL_SEMAEV_AUDIT.md:25–26,35,111` still states the old S5 `5157/degree 6..24/not full box` result with no superseding note.

### 3. Hidden-shift body retains audit-identified stale statements (non-exponent, but contradictory)

Although line 65 and the header are patched, `HIDDEN_SHIFT_DECIMATION_OPTION.md` still contains errors identified in `HIDDEN_SHIFT_AUDIT.md`:

- Lines 45, 48, and 152 state `deg(psi_g) = g^2 ~ n^2` / "degree-`n^2` rational map"; `HIDDEN_SHIFT_AUDIT.md` E2 corrects this to `deg(psi_g)=g^2`, which can be tiny (`4` for `g=2`). Line 48's "no small explicit formula" is also false for small `g`.
- The decimation paragraph (lines 123–129) still uses the old `d * sqrt(N/d)`/offset analysis without the `L=N/2` period restriction or table reuse identified in audit E4.
- Line 143 states `total >= 2 sqrt(M n)` for `M <= L`, conflicting with the document's own `sqrt(2 M n)` (`HIDDEN_SHIFT_AUDIT.md` E5(ii)); line 195 lists GNFS factoring under "Proved/derived" although it is heuristic (E5(vi)).

These do not overturn the `Theta(sqrt n)` negative verdict, but the note is not fully reconciled with its audit.

### 4. Residual stale references elsewhere (secondary)

- `EXT6_HYBRID_DESCENT_OPTION.md:359` still reports the q=3 direct-m=5 digit survivors as `82.73,40.45,25.09,...` with no pre-fix/corrected annotation; the direct M5 evaluator value is `40.73`.
- `EXT3_AND_REPRESENTATION_AUDIT.md:259–261` still records m=4 `f5` as `5193` symbolic / `5157` mod p, degree 24, `maxcols5163`, `13.852 s` without a superseding S4² note (it is historical, but an audit file should not present it as true S5).
- `SEMAEV_DIRECT_VS_CHAIN_TOY.md` body (lines 41–55, 69–71) still reads as if the old m=4 probe were valid (`~23x slower`, `5163` vs `179`); the tail note explicitly supersedes it, so this is qualified but not inline-marked. `COPPERSMITH_SEMAEV_BOX_TOY.md:130–133` also has a truncated/orphaned paragraph start (`conservative dense box-degree proxy...`), cosmetic only.

## Summary

| Check | Result |
|---|---|
| `TROPICAL_SEMAEV_OPTION.md` S5 row/counts, T=0, mod-101 list, S4² note, invalid F4 probe | Pass for headline S5 text; **fail internally** on stale `d4=24`, dense-Bézout, and Macaulay degree-24 rows and stale linked audit endorsement |
| `COPPERSMITH_SEMAEV_BOX_TOY.md` S5 statement | Pass (minor orphaned paragraph) |
| `SEMAEV_DIRECT_VS_CHAIN_TOY.md` superseding S5 note | Pass (note present; old body unmarked) |
| `M5_EXT6_TOY.md` / `M5_EXT6_AUDIT.md` `40.45` | Pass; residual unqualified `40.45` in `EXT6_HYBRID_DESCENT_OPTION.md:359` |
| `HIDDEN_SHIFT_DECIMATION_OPTION.md:65` "strictly worse" | Pass for line 65/header; residual E2/E4/E5 stale text in body |
| `RESEARCH_FRONTIER_STATUS_20261215.md` through §92, pending contradictions, §83/§91/§92, y bound, qualifiers | **Fail on title/snapshot/source-status and pending/in-progress text**; §83/§91/§92 content, y bound, and model qualifiers are present |

**Overall:** no new mathematical contradiction to the repository's negative conclusion (no practical prime-field `O(n^{1/3+o(1)})` algorithm, no practical candidate, no cryptographic-scale estimate), but the source-correction pass is **incomplete**. Highest-priority textual fixes: update frontier title/snapshot/source-level lines 1, 12, 165, 309–314 to §92 and remove the stale `M5_EXT6_TOY`/in-progress claims; propagate `d4=32`, dense-Bézout, and Macaulay corrections into `TROPICAL_SEMAEV_OPTION.md` lines 89, 100–110, 127–134; add a superseding note to `TROPICAL_SEMAEV_AUDIT.md` and optionally inline-mark old rows in `SEMAEV_DIRECT_VS_CHAIN_TOY.md`.
