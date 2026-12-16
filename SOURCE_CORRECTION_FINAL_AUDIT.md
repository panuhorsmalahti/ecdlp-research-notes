# Source-correction final audit

**Scope:** read-only static verification of existing notes in `workspace`; only this file was created. No scripts were rerun. Runtime < 20 s.

## Bottom line

**The stale-source corrections are largely landed, but three residual internal contradictions remain.** All requested body-level numeric corrections to `TROPICAL_SEMAEV_OPTION.md`, the Coppersmith S5 correction, the Semaev direct-vs-chain superseding note, the M5/ext6 `40.73` annotations, the EXT3 S5 superseding note, and the main hidden-shift `psi_g` / `sqrt(gL)` / `sqrt(2Mn)` fixes are present. Residual material contradictions are: frontier `?` placeholders plus `audit pending` labels that contradict its own source-level note and the now-existing audit files; an unpatched old decimation paragraph in `HIDDEN_SHIFT_DECIMATION_OPTION.md`; and a stale S5 endorsement of `TROPICAL_SEMAEV_AUDIT.md`. None affects the negative research verdict.

## Verified

- **Frontier title/body/snapshot updated through §92.** `RESEARCH_FRONTIER_STATUS_20261215.md` line 1 says consolidated through §92; line 12 updated through `RESEARCH_LOG.md` §92; line 165 `Consolidated update §61-92`; line 309 snapshot updated through §92; §91 and §92 sections are present; lines 309-312 record the superseding M5/HIDDEN/EXT6/EXT3/S5 corrections; line 285 gives 40.45->40.73. No remaining unqualified 40.45 claim or in-progress statement.
- **`TROPICAL_SEMAEV_OPTION.md` body numbers corrected.** Line 89 has `d_4=32` and savings factors `3,4,5`; dense-Bézout rows 106-107 give 864 and 2048; Macaulay row 133 gives `direct m=4, n=4, d=32 (corrected)` with hom `6545/7770/47905` and affine `58905/73815/814385`. Old values occur only in history/correction notes (lines 54, 140, 203, 231-248).
- **`COPPERSMITH_SEMAEV_BOX_TOY.md` S5 correction present.** Line 128 replaces the earlier "not full box" assumption with fixed nonzero-T S5 = full `[0,8]^4` box, 6561 terms over Z, T=0 5961, including `(8,8,8,8)`.
- **`SEMAEV_DIRECT_VS_CHAIN_TOY.md` superseding note present.** Lines 76-78 state the old m=4 5193/5157 degree-24 figures were `S4(x1..x4)^2`, not true S5, and true fixed-T S5 is the full 6561 box, degree 0..32.
- **`HIDDEN_SHIFT_DECIMATION_OPTION.md` main body corrections present.** Line 45 gives `deg(psi_g)=g^2` (degree-4 for g=2); line 48 says small-g `psi_g` is an explicit low-degree map; line 5/65 no longer call hidden shift strictly worse; line 125 gives decimation cost `sqrt(gL)` not `d sqrt(L/d)`; lines 139/143 give multi-target total `sqrt(2Mn)` for `x`; line 195 labels GNFS heuristic.
- **`EXT6_HYBRID_DESCENT_OPTION.md` 40.45 annotated.** Line 359 reads `40.45 (pre-fix; corrected 40.73)`.
- **`M5_EXT6_TOY.md` / `M5_EXT6_AUDIT.md` corrected.** Line 143 of the toy marks `40.45 (pre-fix; corrected 40.73)` with a superseding-correction section at lines 291-295; audit line 66 likewise.
- **`EXT3_AND_REPRESENTATION_AUDIT.md` superseding S5 note present.** Lines 547-551 state the m=4 figures were from the S4² bug and old F4 probe is invalid for true S5.

## Remaining material contradictions

1. **Frontier literal `?` and stale `audit pending` labels.** `RESEARCH_FRONTIER_STATUS_20261215.md` still has literal `?` at line 239 (`corrected ?88`) and line 338 (`Added after ?90`). More substantively, §91 and §92 entries still say `audit pending` (lines 341, 349), while the Source-level corrections section says the independent audits "are recorded separately" (lines 314-316); `POLY_RECURRENCE_BOUND_AUDIT.md` and `WAGNER_GENERALIZED_BIRTHDAY_AUDIT.md` both exist as completed-looking audits (note the Wagner audit records reporting defects for the option note). The pending labels are stale.
2. **Hidden-shift decimation paragraph still carries the old formula.** After the corrected sentence at line 125 (`sqrt(gL)`), line 129 still says wrong `s` is not a shift, one must try all `d` offsets at cost `sqrt(N/d)` each, worst case `d sqrt(N/d)=sqrt(dN)`, and quotes the old average `((d+1)/2) sqrt(N/d)`. This contradicts line 125 and `HIDDEN_SHIFT_AUDIT.md` E4 (`g=gcd(L,d)` offset classes; wrong `s` with same `s mod g` still valid; table reuse). Also line 143's corrected `sqrt(2Mn)` is followed by "`>= 2 sqrt(n)` for every `M >= 1`", false at M=1 where line 141 correctly gives `sqrt(2n)`. These are internal contradictions, not exponent changes.
3. **Tropical audit endorsement still stale.** `TROPICAL_SEMAEV_OPTION.md` lines 214-218 say the audit verified the S4/S5 terms, but the linked `TROPICAL_SEMAEV_AUDIT.md` (lines 25, 35, 111, summary tail) still asserts S5 = 5157 terms, degree 6..24, not a full box, with no superseding S5 note. The option body is correct; its audit endorsement is not. (Minor related wording: line 3 still calls the old runtime "dominated by the `S5` resultant", which was the buggy S4² computation.)

## Summary

| Check | Result |
|---|---|
| Frontier through §92, no pending/in-progress contradictions, literal `?` replaced, 40.45 | Title/body/snapshot/40.73 pass; **fail residual**: literal `?` lines 239/338 and `audit pending` lines 341/349 vs audits present |
| `TROPICAL_SEMAEV_OPTION.md` d4/savings/dense rows/Macaulay | **Pass** body; residual stale audit endorsement/linked audit |
| `COPPERSMITH_SEMAEV_BOX_TOY.md` S5 correction | **Pass** |
| `SEMAEV_DIRECT_VS_CHAIN_TOY.md` superseding note | **Pass** |
| `HIDDEN_SHIFT_DECIMATION_OPTION.md` psi_g/decimation/multi-target/strictly-worse | psi_g, `sqrt(gL)` sentence, `sqrt(2Mn)`, not-strictly-worse **pass**; residual old decimation paragraph line 129 and M=1 bound slip line 143 |
| `EXT6_HYBRID_DESCENT_OPTION.md` 40.45 note | **Pass** |
| `M5_EXT6_TOY.md` / `M5_EXT6_AUDIT.md` 40.73 | **Pass** |
| `EXT3_AND_REPRESENTATION_AUDIT.md` superseding S5 note | **Pass** |

**Overall:** corrections substantively landed; no new mathematical contradiction to the negative conclusion (no practical prime-field `O(n^{1/3+o(1)})` algorithm/candidate/crypto estimate). Remaining work is textual reconciliation at the three points above.
