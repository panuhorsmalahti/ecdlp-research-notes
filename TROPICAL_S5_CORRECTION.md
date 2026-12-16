# Tropical/Semaev S5 correction (`5157/5193` were `S4^2`, not `S5`)

**Scope:** read-only correction of `TROPICAL_SEMAEV_OPTION.md` claims that used
the old `tropical_semaev_toy.py` S5 data. Existing files were not modified.
New evidence files: `tropical_s5_correction.py` and
`tropical_s5_correction_output.txt` (script runtime ~31 s including the old-bug
reproduction).

## Bottom line

- **Bug verified exactly.** `tropical_semaev_toy.py:192-193` builds
  `S4_4var = Res_U(F3(X1,X2,U), F3(X3,X4,U))` (result has no `U`), then calls
  `Res_U(S4_4var, F3(X4,55,U))`. SymPy returns exactly `S4_4var^2`; the
  resulting support is **5193 symbolic / 5157 mod 101**, total degree 6..24,
  per-variable 0..8, and is independent of the substituted target (`T=55` and
  `T=17` give the same polynomial). Thus `5157/5193` are the support of
  `S4(x1,x2,x3,x4)^2`, not S5. The old `(8,8,0,0)`-absent etc. statements were
  properties of that square.
- **True S5 is denser and has full box support.** Correct construction
  `S5 = Res_V(Res_U(S3(x1,x2,U), S3(x3,V,U)), S3(x4,T,V))` at fixed numeric
  `T` has **exactly all 6561 monomials of `[0,8]^4`** over `Z` (density 1,
  total degree **0..32**, per-variable min/max **0/8**, widths **8**, all 16
  box corners present; full-box normalized volume `4!*8^4 = 98304`).
- **Mod-101 counts vary with T by sparse cancellations only:**
  `T=55`: **6488** terms (73 holes); `T=40`: **6457** (104 holes);
  `T=65`: **6477** (84 holes); `T=32`: **6513** (48 holes); `T=6`: **6472**
  (89 holes). All still have total degree 0..32, per-var 0..8, widths 8, and
  all 16 box corners present mod 101. The `T=65/32/6` counts reproduce the
  published `s5_symmetrized_output.txt` counts `6477/6513/6472` exactly.
- **Impact on `TROPICAL_SEMAEV_OPTION.md`:** the S5 support row, the claim that
  `5157` agrees with S5, the direct-m=4 sparse-F4 support/maxcols/time numbers
  (inherited from the same bug in `semaev_direct_m4_probe.py`), the direct
  dense Bézout degree `d_4=24` (must be **32**, saving factor **4** not 3),
  the direct-m=4 Macaulay row, and the S5 term-count mention in homotopy cost
  all need correction. **BKK mixed-volume bounds are unchanged** (`8B^3` for
  m=4 relies only on coordinate width 8, still true). **No exponent changes**:
  negative verdict, no practical solver, no `O(n^{1/3})` claim, and
  prime-field vs `F_{q^6}` separation remain sound (direct-m=4 dense constants
  are slightly worse, strengthening the negative comparison).

## Evidence

Script `tropical_s5_correction.py` output (key lines from
`tropical_s5_correction_output.txt`):

- Old bug: `S4_4var` 439 terms, total 3..12, per-var max 4; buggy resultant
  call equals `S4_4var^2` exactly (`True`); symbolic `5193` (total 6..24,
  per-var 0..8, widths 8); mod 101 `5157`; independent of `T=55` vs `T=17`.
  Buggy resultant call itself took ~6–8 s (this dominated the old toy's 10.9 s
  runtime, not a true S5 construction).
- Correct `S4(V)=Res_U(S3(x1,x2,U),S3(x3,V,U))`:
  ~1.0–1.3 s, 439 terms split by `V`-degree as `[88,96,107,88,60]`.
- True fixed-`T` S5 computed by exact integer evaluation on the `9^4` grid
  `x_i=0..8` (degree ≤8 per variable) plus exact tensor Lagrange
  interpolation: grid evaluation ~0.3 s and total per `T` ~0.4–0.5 s after
  `S4(V)` coefficients. Three extra-point checks `(9,10,11,12)`, `(1,2,3,4)`,
  `(0,5,2,7)` at `T=40` match independent nested numeric resultants over `Z`
  (`match=True`).
- Exact `T=40` degree histogram is exactly the full-box counts
  `sum_{d=0}^{32} #monomials of degree d in [0,8]^4`:
  `1,4,10,20,35,56,84,120,165,216,270,324,375,420,456,480,489,480,...`
  symmetric about 16, ending `...,10,4,1`; no missing monomials.
- At `T=55`, all selected points `(8,8,0,0),(8,8,8,0),(8,0,0,0),(6,0,0,0),
  (8,8,8,8),(0,0,0,0)` are present both exactly and mod 101 (old `(8,8,0,0)`
  absent was only for `S4^2`).

| T | exact terms (over Z) | mod 101 terms | mod-101 holes in `[0,8]^4` | missing mod-101 corners | note |
|---:|---:|---:|---:|---|---|
| 40 | 6561 | 6457 | 104 | none | primary correction target |
| 55 | 6561 | 6488 | 73 | none | old TROPICAL table target |
| 65 | 6561 | 6477 | 84 | none | matches `s5_symmetrized` trial 1 |
| 32 | 6561 | 6513 | 48 | none | matches trial 2 |
| 6 | 6561 | 6472 | 89 | none | matches trial 3 |

All rows: total degree 0..32, per-var min/max 0/8, coordinate widths 8.

**Runtime note on `T=40`:** the standard SymPy nested resultant
`s5_expr(...,40,59,6)` is *not* a ~<1 s build: in a separate check the `S4`
stage took ~1.0 s and the `Res_V` stage did not finish within 30 s (killed),
consistent with `S5_SYMMETRIZATION_AUDIT.md`. The ~0.5 s build is achieved by
the exact grid-evaluation/interpolation method above (plus ~1 s for `S4(V)`),
not by calling SymPy `resultant` on `Res_V`.

## Required corrections to `TROPICAL_SEMAEV_OPTION.md`

Line references are to the current file.

1. **Line 3 (runtime description).** Old toy runtime 10.9 s is still the old
   script's runtime, but it was dominated by the buggy resultant expansion
   `S4^2` (~6–8 s), not by building true S5.
2. **Line 51 table row `S5(x1..x4,55)`.** Replace `5157 terms; total degree
   6..24; ... not full box-truncated` with: **6488 terms mod 101** at `T=55`
   (**6561 exact all-box monomials**); total degree **0..32**; per-variable
   **0/8**; widths **8**; full `[0,8]^4` lattice `9^4=6561`, mod-101 holes
   **73**; **full box Newton polytope** (16 vertices, 8 facets, normalized
   volume `98304`); `(8,8,0,0)`, `(8,8,8,8)`, etc. are all present. The old
   `6105`/`6231`/`1074`/`84.5%` truncated-box counts are `S4^2` data and
   should be removed.
3. **Line 54.** Remove agreement with `5157/5193` (those are old bugs).
   Replace with true counts above; and note the existing sparse-F4 probe
   `support 5157, maxcols 5163` is also `S4(x1..x4)^2`, not S5, so that probe
   is invalid for direct m=4.
4. **Line 87 (BKK direct drop-L).** Width **8** verified for true S5; hence
   `MV = 8 B^3` (m=4) and `2^{m-1}B^{m-1}` formulas and all mixed-volume
   tables/asymptotic bounds are **unchanged** (nondegeneracy caveat remains).
5. **Line 89 (dense Bézout).** `d_4` is **32**, not 24. Use
   `d_3=12, d_4=32, d_5=80`; BKK savings factor is **3, 4, 5** (not 3,3,5).
6. **Lines 105–107 (tiny-parameter table, m=4 rows).** Update the
   `dense Bézout direct drop-L` column only:
   `m=4,B=2: 256` (was 192); `B=3: 864` (was 648); `B=4: 2048` (was 1536).
   All other columns in the table are unchanged (BKK direct drop-L `64/216/512`,
   direct best `16/81/256`, chain values, MITM).
7. **Line 133 (dense Macaulay table, `direct m=4, n=4`).** True `d_4=32`;
   corrected row `D=32/34/64`: hom columns **6545 / 7770 / 47905**; affine
   columns **58905 / 73815 / 814385** (old `D=24/26/48` row
   `2925/3654/20825` hom, `20475/27405/270725` aff was from `S4^2`).
8. **Line 140 (measured sparse F4 direct m=4 B=2).** `support 5157,
   maxcols 5163, 13.85 s` is `S4^2`-based from `semaev_direct_m4_probe.py`
   lines 20–21 (same missing-`U` bug; probe independent of T). True S5 support
   is 6561 full box; true-S5 direct F4 was not measured here. Keep chain
   `179/0.609 s`; qualitative "direct much worse than chain" still holds and is
   stronger, but do not cite 5157/5163/13.85 s as true-S5 measurements.
9. **Line 161 (polyhedral homotopy cost).** `direct S5 has 5157 terms` ->
   **6561 exact terms** (full box; 6488 mod 101 at T=55, 6457 at T=40).
   This increases stated evaluation cost constant, not exponent.
10. **Line 203 (cost/scale summary table).** `support dense 5157` -> **6561
    exact (6488 mod 101 at T=55; 6457 at T=40)**; mark F4
    `maxcols 5163, 13.85 s` as invalid/unmeasured for true S5; BKK
    `16 (grid) / 64 (drop-L)` unchanged.
11. **Lines 214–229 (TROPICAL audit note).** The prior audit's S5
    verification/data (`lines 25, 35, 42, 111` of
    `TROPICAL_SEMAEV_AUDIT.md`, including `5157`, degree 6..24 and `d_4=24`)
    are superseded by this correction. Its unrelated corrections E1–E5
    (generic chain initial support `T!=0`, `(q-1)^5`, field-equation
    rationality, boundary caveats, wording) remain valid.
12. **Unaffected:** `S4` data (439 symbolic, 125 mod 101 at T=55, 88 at T=0),
    `S3` polytope/support, S6 box row (not constructed; upper bound unchanged),
    chain initial-support table (using existing E1 correction), all BKK
    formulas/tables, n-exponent table, F_{q^6}/ext6 data (with E2/E3 fixes).

## Cross-file propagation (not modified)

The same buggy direct-m=4 construction appears in
`semaev_direct_m4_probe.py:20-21` (`f4expr = Res_U(F3(X1,X2,U),F3(X3,X4,U))`
then `Res_U(f4expr, F(x4,T,U))`), and its `5193/5157/5163/13.85 s` figures
propagated into `SEMAEV_DIRECT_VS_CHAIN_TOY.md` and
`EXT3_AND_REPRESENTATION_AUDIT.md` and other notes (`SYMMETRIZED_SEMAEV_TOY.md`,
`RESEARCH_LOG.md`). Those are `S4(x1..x4)^2` data, not S5; the true counts
above also reconcile the `S5_SYMMETRIZATION_TOY.md` trials and its audit.

## Conclusion (no exponent change / no solver claim)

True S5 at fixed `T` is the **full `[0,8]^4` box** (6561 terms, degree 0..32),
not a 5157-term truncated subset. Consequently direct m=4 is even denser than
the old note stated, the dense-Bézout/BKK constant saving is `4` rather than
`3`, and the old direct-m=4 F4 cost numbers cannot be attributed to S5. What
does **not** change: all BKK mixed-volume leading counts (especially m=4
`8B^3`), all `B`/`n` exponents, the negative no-practical-solver verdict, and
the absence of any `O(n^{1/3})` or solver claim. Prime-field and `F_{q^6}`
conclusions remain separate.

## Audit note (`TROPICAL_S5_CORRECTION_AUDIT.md`)

Correction substantively correct/evidence-backed: old 5193/5157 bug verified as
S4(x1..x4)^2; true fixed-T S5 full [0,8]^4 box 6561 exact terms at T=40/55/65/
32/6, mod101 counts/holes reproduced, independent integer extra-point checks
confirm 9^4 interpolation; dependent corrections (d4=32, savings3/4/5, dense
rows, Macaulay numbers, invalid S4^2 F4 probe, homotopy 6561, unchanged BKK/
exponents/no-solver) right. Rerun matches non-timing output (22.3s wall vs
31.05s internal). Minor flags:
- "all fixed numeric T" overstatement: T=0 has 5961 exact /5861 mod101, not
  6561; corrections unaffected.
- TROPICAL_SEMAEV_OPTION:203 "F4 70 rows" also from invalid S4^2 probe; marked.
- Cross-file propagation missed COPPERSMITH_SEMAEV_BOX_TOY.md:128-131 and
  COPPERSMITH_SEMAEV_BOX_AUDIT.md:126 (still claimed S5 not full box/no top
  monomial); patched both docs.
- tropical_s5_correction.py line336 reuses global D=40320; no effect on recorded
  output but post-run exact_s5_terms calls silently scaled.
