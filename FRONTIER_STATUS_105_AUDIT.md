# Frontier status audit (through §105) — 15 Dec 2026

Read-only audit of `RESEARCH_FRONTIER_STATUS_20261215.md` (title, snapshot, and the
new §103–105 section) against `RESEARCH_LOG.md` §103–105,
`INTERVAL_PRODUCT_NONMATERIALIZED_AUDIT.md`, `CHAR_P_M2_SECTION_AUDIT.md`, and
`EXTFIELD_IMAGE_HYPERSURFACE_OPTION.md`. Only this file was created.

## Bottom line

**Substantively consistent and the negative verdict stands, but one real
status error and several stale-based/minor issues remain.** Title, snapshot,
and log coverage all reach §105, and §103–105 summaries match the log/options.
However the frontier labels §105 **"audited"** while `RESEARCH_LOG.md` §105 still
says the independent audit is pending and **no `EXTFIELD_IMAGE_*_AUDIT.md` exists**.
The old §94–102 prose also still says Direction 6 / image-hypersurface and the
nonmaterialized follow-up are "running/active", contradicting the completed
§103–105 section. No candidate, no independently reviewed algorithm, and no
cryptographic-scale estimate are claimed anywhere; the verdict is negative.

## Verified

- **Coverage/title/snapshot:** title says "through §105"; snapshot note says
  updated through `RESEARCH_LOG.md` §105; log runs §103–105 (lines 3352–3467)
  and ends "Updated frontier through §105". Snapshot's "earlier version stopped
  around §60" is consistent.
- **§103 nonmaterialized interval products:** no `O~(M)` evaluator; theta/Kummer
  collapse only for `M`-torsion/order-`M`-subgroup translation impossible for
  prime `n>M`; EDS identity leaves unknown `W_k`; Weil reciprocity tautological
  (normalized; toy is square-identity only); ternary resultants/theta grids still
  `M^2`; product trees `Theta(L)`. Audit corrections accurately reflected:
  `E_BC` misses mixed signs (e.g. 14 vs 11 roots; T101 M2 alpha0 counterexample),
  false product-tree translation identity (T1009 K2 k7: 353 vs 209), `S4`
  root-at-infinity degeneration (one grid triple, degree `4M^3-1`), rational
  degree-`M` isogeny claim corrected, negative/model-specific, `S4` triple-norm
  algebraic-circuit question open. Matches audit/log.
- **§104 char-p `m=2`:** no sublinear-`p` Cartier transition or `o(B^2)`
  compression; dense box `Theta(p^2B^2)`; sequential BM `O~(pB^2)` linear in
  `p`; partial fractions curve poles degree `Theta(p)` with `T=0` exception (and
  audit's empirical/upper-bound caveats); diagonal/BDS/creative telescoping
  `O~(sqrt p) >= B^3` at `p~B^6`; `m=2` resultant decides in `O~(B)`
  independent of `p`; no `O(n^(1/3))`. Order-level content matches log/audit.
- **§105 extfield image hypersurface:** family-specific; same equation as
  symmetrized Semaev elimination (symmetrization already yields `H_x`); generic
  multidegree `delta=2^{d(d-2)}` per coordinate (`8/256/2^24` for `d=3/4/6`);
  divisor class `2^{d(d-2)+1} Theta`; genus `1+3(d-1)2^{d-2}` (`13/37/241`);
  very non-normal `D` with huge Euler-characteristic defect (4030 d3,
  `~-6.87e10` d4, `-2^150` d6); rational split non-split fraction constant
  (12/59 = 20.3% for `q=5,d=3`; heuristic `~1/m!`); no cheaper rejection or
  solving, no prime-field consequence. Matches option/log.
- **Final verdict / no candidate / no crypto estimate:** lines 3–9, 317–318,
  429–433, 456–458 all say no practical non-Bernstein prime-field ECDLP
  `O(n^(1/3+o(1)))` algorithm, no independently reviewed candidate, no
  cryptographic-scale resource estimate; family-specific tracks explicitly
  separate. Consistent with log tail.

## Remaining issues (none reverses the verdict)

1. **Material status error — §105 marked "audited" without an audit:** line 450
   says `Extension-field image hypersurface (§105, audited)`. Log line 3431
   says "Independent audit pending", the final log tail (line 3467) has no
   appended §105 audit note (unlike §103/§104), and no
   `EXTFIELD_IMAGE_HYPERSURFACE_AUDIT.md` (or similar) exists. Change to
   "audit pending" until an audit file/log entry exists.
2. **Stale pending/active contradictions:** lines 423–424 still say Codex
   Direction 6 "subagent running"; line 433 says "q6 image hypersurface and
   nonmaterialized interval-product follow-up remain active". Both are completed
   as §103/§105 (though §105 audit pending) and should be updated to refer to
   the §103–105 section.
3. **Stale snapshot line:** line 309 says "`RESEARCH_FRONTIER_STATUS` snapshot
   updated through §102" inside a file now titled through §105. Update to §105
   (or qualify as an earlier snapshot).
4. **§104 wording qualifications (minor overstatements vs audit):**
   - "sequential BM `O~(pB^2)`" is valid only for the proper fraction
     `G_T=N_0/H_T` via the at-most-four-term `alpha`-split, not for the toy's
     direct `Num/H` trace (which has an `~p^2` transient). State the proper-`G_T`
     route.
   - "curve poles degree `Theta(p)` (`T=0` exception)" should note the
     denominator degree `2(n+1)` is an unreduced upper bound/empirical equality
     for `T!=0`, fails at `T=0` (numerator degree `2n`), and the curve
     contribution is `Theta(p+B)`. Also the `p`-linear conclusion survives.
   - "no `o(B^2)` state" should be phrased as no obtained compression of the
     ambient invariant numerator space (`D=(B+2)^2` for `0 notin A`);
     reachable dimension is not proved equal to `D`.
   - Partial-fraction grid formula omits `0 in A` and singular/collision
     hypotheses; creative-telescoping/BSGS is a generic theoretical bound
     (leading-coefficient invertibility/interpolation caveats). Order-level
     conclusions unaffected.
5. **§103 minor qualification:** "theta/Kummer collapses only for M-torsion
   translation" is slightly loose per audit: the exact obstruction is that no
   degree-`M` subgroup/coset can contain the block difference `G`; unrelated
   `F_p`-rational degree-`M` isogenies with non-rational kernels may exist and
   do not norm the block. An order-`M` subgroup norm needs `M` points; the `M^2`
   grid is only for `[M]`/full `E[M]`.
6. **Encoding cosmetic (still present):** the added sections use `?` where
   `§`, `≥`, `√`, `Θ`, `κ`, `→`, `Δ`, `±` were lost (e.g. line 436
   "`?102 (?103?105)`", line 401 "`?(M?)=?(L^{2/3})`", line 435 "`M? preproc`").
   Headings like "Added after ?92 (?93)" and "§91§92" also remain garbled. Meaning
   is recoverable from the log, but repair before citing.
7. **Fixed since prior audit:** §93 line 375 now correctly says "audited" (the
   prior stale §93 pending item is resolved); §102 now notes the 4 isolated
   `M-1` boundary drops; §101 wording still says "`m>=2` state `Theta(B^m)`"/dense
   transition without the earlier ambient-upper-bound/per-target qualifiers
   (minor carry-over).

## Summary

| Area | Status |
|---|---|
| Title/snapshot/coverage through §105 | OK |
| §103 nonmaterialized interval products + audit corrections | OK (minor theta/isogeny qualification) |
| §104 char-p m=2 | OK in substance (minor proper-fraction/curve-degree/state qualifications) |
| §105 extfield image results | Content OK (family-specific, negative) |
| §105 audit status | **Stale/incorrect: labeled audited, but audit pending/no audit file** |
| Stale "running/active" / "through §102" text | Needs update |
| §93 pending item / §102 boundary note | Fixed |
| Encoding of appended sections | Cosmetic mojibake remains |
| Overall negative verdict / no candidate / no crypto estimate | OK |
