# Frontier status audit (through §108) — 15 Dec 2026

Read-only audit of `RESEARCH_FRONTIER_STATUS_20261215.md` against
`RESEARCH_LOG.md` §108, `EXTFIELD_IMAGE_NORMALIZATION_OPTION.md`,
`extfield_norm_output.txt`, `CHAR_P_M2_DENOMINATOR_AUDIT.md`, and the
§107 audit. Only this file was created.

## Bottom line

**Consistent with the negative verdict, and the §108 summary is accurate and
correctly marked "audit pending."** The previous §107 audit-label error is
resolved: `CHAR_P_M2_DENOMINATOR_AUDIT.md` exists and its audit note is appended
in the log. Two stale status lines remain (one still calls completed §103/§105
follow-ups "active"), plus cosmetic encoding corruption and a minor omitted
audit-correction note. No candidate, no reviewed practical prime-field
algorithm, and no cryptographic-scale estimate are claimed.

## Verified

- **Title/snapshot through §108:** title (line 1) and snapshot note (line 12)
  both reach §108; the log ends at §108 with "Updated frontier through §108".
- **§108 summary (lines 480–487):** matches log §108 and
  `EXTFIELD_IMAGE_NORMALIZATION_OPTION.md`: family-specific; normalization of
  `Sym^2(C)` contracting only `Delta_-~C/(+-)`; `p_g=6` at d3;
  `g(Delta_-)=6/17/113` for d3/4/6; `Delta_-^2=1-g=-12/-36`; `chi(O_Dnu)=72`,
  normalization difference `4024`, and `4030=4024+6`; degree/class/`H_x`
  unchanged; no simpler rational-split test; d4 bounded estimate with local
  `p_g=17` is conditional with global twist/torsion open; negative conclusion
  survives. The unqualified `chi=72`/`diff=4024` are clearly in the d3 context.
- **Extfield normalization audit status:** line 483 says "audit pending", matching
  log §108 "Independent audit pending"; no `EXTFIELD_IMAGE_NORMALIZATION_AUDIT.md`
  exists. Correct, not stale. Genuinely open mathematical items (d4 global twist,
  d6 geometry, etc.) are not stale status markers.
- **§107 audit label:** line 470 "audited" is now supported by
  `CHAR_P_M2_DENOMINATOR_AUDIT.md` and the appended log audit note (classification
  for `p>=5`, `n in {p-2,2p-2}` confirmed, rerun 4.51s).
- **Other prior stale labels fixed:** lines 423–424 no longer say Direction 6 is
  pending; line 450 marks §105 audited with corrections and the log appends the
  audit note.
- **Overall verdict/no candidate/no crypto estimate:** lines 3–9, 161, 317–318,
  332–335, 429–431, 456–458, 476–477 consistently state no practical
  non-Bernstein prime-field ECDLP algorithm with expected total
  `O(n^(1/3+o(1)))` time, no independently reviewed candidate, and no
  cryptographic-scale resource estimate; family-specific tracks are separated.
  Consistent with the log.

## Remaining issues (none reverses the verdict)

1. **Stale "remain active" line (material status contradiction):** line 433
   still says "q6 image hypersurface and nonmaterialized interval-product
   follow-up remain active." Both are completed: §105 and §103, respectively, and
   the log has no active follow-up after §108. Remove or rewrite the clause.
2. **Stale snapshot line:** line 309 says "`RESEARCH_FRONTIER_STATUS` snapshot
   updated through §107" inside a file titled/updated through §108. Change to
   §108 (or qualify as the §107 snapshot).
3. **§107 audit corrections not recorded (minor):** the appended audit note and
   `CHAR_P_M2_DENOMINATOR_AUDIT.md` record edge-case corrections (e.g.
   `n=-1 mod p`, `f(T)=0` rows giving `h_n=0`, grid-collision formula, `Q_A`
   norms, p7 collision count). Line 470 only says "audited" without noting these
   corrections; adding a short clause would make the audit status explicit.
   The headline classification remains confirmed for its stated domain.
4. **Encoding cosmetic (still present):** headings/symbols for §103–§108 still
   render as `?`/replacement characters (e.g. "Added after ?107 (?108)", "(?108",
   and corrupted `Delta_-`, `chi`, `§` in the new section).

## Summary

| Area | Status |
|---|---|
| Title/snapshot/coverage through §108 | OK (line 309 still says §107) |
| §108 normalization geometry summary | OK, matches log/option |
| §108 audit status | OK: pending (log pending, no audit file) |
| §107 audit label | OK now supported by audit file + appended log note |
| §105 audit label / Direction 6 wording | OK |
| Stale "remain active" line 433 | **Needs removal/update** |
| §107 audit corrections noted | Minor omission |
| Overall negative verdict / no candidate / no crypto estimate | OK |
