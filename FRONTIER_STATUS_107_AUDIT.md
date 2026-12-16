# Frontier status audit (through §107) — 15 Dec 2026

Read-only audit of `RESEARCH_FRONTIER_STATUS_20261215.md` against
`RESEARCH_LOG.md` §105–107, `INTERVAL_PRODUCT_FOURSIGN_AUDIT.md`,
`EXTFIELD_IMAGE_HYPERSURFACE_AUDIT.md`, `FRONTIER_STATUS_105_AUDIT.md`, and the
§107 proof/output files. Only this file was created.

## Bottom line

**Substantively consistent with the negative verdict intact, but the §107 audit
label is premature and two stale prose lines remain.** §106 summary matches its
completed audit; §105 is correctly marked audited (audit file and appended log
note exist), though an older line still calls it pending. §107 is labeled
**"audited"** while `RESEARCH_LOG.md` §107 says "Independent audit pending", no
`CHAR_P_M2_DENOMINATOR_AUDIT.md` exists, and no §107 audit entry is appended in
the log. No candidate, no reviewed practical prime-field algorithm, and no
cryptographic-scale estimate are claimed anywhere.

## Verified

- **Title/snapshot through §107:** title (line 1) and snapshot note (line 12)
  both reach §107; log ends at §107 with "Updated frontier through §107".
- **§106 four-sign summary (lines 463–469):** matches log §106 and
  `INTERVAL_PRODUCT_FOURSIGN_AUDIT.md`: both-branch `F_BC4`, `P_BC` degree
  `2M^2-1`, `O~(M)` space / `2M` resultants / `O~(M^2)` target time (no
  `O~(M)`), old one-branch recursion false (`353 vs 209 mod 1009`), two-branch
  norm constant-factor only, counts `14/39/84` vs `11/31/69`, controls/zero-set
  checks reproduced, model-conditional/minor-correction caveat present. "Audited"
  is justified by the appended log audit note (top-of-section "pending" is the
  historical pre-audit header).
- **§107 technical summary (lines 470–474):** matches log §107 and
  `CHAR_P_M2_DENOMINATOR_PROOF.md`: `f(T)!=0` degree `2(n+1)` at `1/T`,
  simple `f(T)=0` degree `n+2`, double root degree `2`, `T=0` cases `2n` / `n`
  / zero, no sublinear-`p` reduction on smooth curves, `7992` checks `0`
  mismatches, partial-fraction route `O~(p+B)` linear in `p`. The "audited" tag
  is the only unsupported claim.
- **§105 extfield image audit label (line 450):** "audited with corrections" is
  now supported: `EXTFIELD_IMAGE_HYPERSURFACE_AUDIT.md` exists and
  `RESEARCH_LOG.md` appends its audit note (after §107, lines ~3536+). §105
  content (family-specific, same equation as symmetrized elimination, degrees
  `delta=2^{d(d-2)}`, huge non-normality/Euler defects, constant non-split
  fraction `12/59` q5 d3, no cheaper rejection/solving) is accurate.
- **§105 audit prior items:** §105 audit-format corrections are acknowledged
  collectively; title/snapshot/coverage and overall verdict items from
  `FRONTIER_STATUS_105_AUDIT.md` are addressed except the stale lines below.
- **Overall verdict / no candidate / no crypto estimate:** lines 3–9, 332–335,
  456–458, 476–477 consistently state no practical non-Bernstein prime-field
  ECDLP algorithm with `O(n^{1/3+o(1)})` expected total time, no independently
  reviewed candidate, no cryptographic-scale resource estimate; family-specific
  tracks separated. Consistent with log tail.

## Remaining issues (none reverses the verdict)

1. **Material status error — §107 marked "audited" without an audit:** line 470
   says `Char-p m=2 denominator exact classification (§107, audited)`, but log
   §107 says "Independent audit pending", no `CHAR_P_M2_DENOMINATOR_AUDIT.md`
   (or equivalent) exists, and the log tail appends only the §106 audit and
   §105 audit note, not a §107 audit. Change to "audit pending" (the proof's
   reference to "the audit" is the §104 audit correction, not an audit of §107).
2. **Stale §105 "audit pending" / active prose:**
   - lines 423–424 still say Codex Direction 6 "completed §105, audit pending",
     contradicting line 450 "audited with corrections" and the appended log
     audit note;
   - line 433 still says "q6 image hypersurface and nonmaterialized
     interval-product follow-up remain active", though both are completed
     (§105, §103).
3. **Stale snapshot line:** line 309 says "`RESEARCH_FRONTIER_STATUS` snapshot
   updated through §105" inside a file now titled through §107; update to §107
   (or qualify as earlier snapshot), as the prior audit flagged for §102→§105.
4. **§105 summary omits specific audit corrections (minor):** line 450 says
   "audited with corrections" but the bullet does not record the corrections
   (Sym^m(C) is not the normalization; diagonal `2C` generically smooth;
   anti-diagonal contracted curve is the singularity; `§6` target count `Bx`
   not `Bx/m!`; dense-`H_x` cost is not a circuit lower bound; some invariants
   hard-coded). Adding one clause would make the correction status explicit.
5. **Encoding cosmetic (still present, including new section):** lines 461,
   463, 470–474 render `§`/symbols as `?` (e.g. "Added after ?105
   (?106?107)", "(?106, audited)", "(?107, audited)").

## Summary

| Area | Status |
|---|---|
| Title/snapshot/coverage through §107 | OK (snapshot line 309 stale §105) |
| §106 four-sign summary + audit label | OK, matches log/audit |
| §107 denominator classification content | OK in substance (family/scope caveats fine) |
| §107 audit label | **Incorrect: labeled audited, but audit pending/no audit file** |
| §105 extfield image audit label | OK: audit file + appended log note exist |
| Stale "audit pending"/"remain active" lines 423, 433 | Needs update |
| §105 specific audit corrections recorded | Minor omission (collective phrase only) |
| Overall negative verdict / no candidate / no crypto estimate | OK |
