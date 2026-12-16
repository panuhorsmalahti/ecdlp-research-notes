# Independent audit: `TROPICAL_S5_CORRECTION.md`

**Scope:** read-only audit of `TROPICAL_S5_CORRECTION.md`,
`tropical_s5_correction.py`, `tropical_s5_correction_output.txt`, and the S5
correction note appended to `TROPICAL_SEMAEV_OPTION.md` (lines 231-248).
No existing file was modified. Only this audit file was created.

## Bottom line

The correction is **substantively correct and evidence-backed**. The old
`5193/5157` data are exactly the support of `S4(x1..x4)^2` from a wrong
resultant variable; true fixed-`T` `S5` is the full `[0,8]^4` box (6561 terms
over `Z` at all five tested `T`), and the dependent corrections to `d_4`, BKK
savings, tiny-parameter dense Bezout rows, Macaulay columns, homotopy term
count and F4-probe invalidation are arithmetically right. BKK mixed volumes,
exponents, negative verdict, and absence of any solver/`O(n^{1/3})` claim are
unchanged.

No material error was found in the five-`T` support/mod-101 table, the grid
interpolation exactness, or the corrected arithmetic. Four minor issues are
flagged below (an over-general "all fixed numeric T" wording at `T=0`, an
unmarked invalid `F4 70 rows` figure, incomplete cross-file propagation into
the Coppersmith notes, and a latent global-`D` shadowing in the script).

## Verified

1. **Old bug exactly reproduced and explained.**
   - `tropical_semaev_toy.py:192-193` builds
     `S4_4var = Res_U(F3(X1,X2,U), F3(X3,X4,U))` (free symbols
     `{X1,X2,X3,X4}`, no `U`), then calls
     `Res_U(S4_4var, F3(X4,55,U))`. Since `F3(X4,55,U)` is quadratic in `U`,
     the resultant is `S4_4var^2`, independent of `T`.
   - Recomputed support of `S4_4var^2`: **5193** terms over `Z`, **5157**
     mod 101; total degree **6..24**, per-variable **0..8**, widths **8**;
     matches old `tropical_semaev_output.txt:8-12` and the corrected note.
     Script verifies `S4_4var^2` equality (`True`) and `T=55` vs `T=17`
     independence (`True`).

2. **True fixed-`T` S5 support verified.**
   - Correct construction:
     `S5 = Res_V(Res_U(S3(x1,x2,U), S3(x3,V,U)), S3(x4,T,V))`.
   - Stored output and an audit rerun agree: at `T=40,55,65,32,6`,
     `S4(V)` has 439 terms split `[88,96,107,88,60]`; true `S5` has exactly
     **6561 = 9^4** monomials over `Z` (all of `[0,8]^4`, 0 missing), total
     degree **0..32**, per-variable **0..8**, widths **8**, all **16** box
     corners present. Full-box normalized volume `4!*8^4 = 98304`.
   - Mod-101 counts and holes verified exactly:
     `T=55`: **6488** (73 holes); `T=40`: **6457** (104); `T=65`: **6477**
     (84); `T=32`: **6513** (48); `T=6`: **6472** (89). All still have
     degree 0..32, per-var 0..8, width 8, and all 16 corners mod 101.
   - `T=65/32/6` counts match `s5_symmetrized_output.txt` lines 6, 14, 22
     (`6477/6513/6472`) exactly.
   - `T=40` degree histogram is the full-box `[0,8]^4` degree distribution
     (symmetric about 16, ends `1,4,10,...,10,4,1`).

3. **Fast 9^4 grid-evaluation/interpolation is exact and equivalent to nested
   symbolic resultants.**
   - `S5` has degree ≤8 in each of `x1..x4` (resultant degree 2 in `S4`
     coefficients, degree 4 in `S3` coefficients; each variable degree ≤4 in
     `S4` and ≤2 in `F3`), so 9 nodes `0..8` determine it uniquely. Lagrange
     weights are scaled by `8! = 40320` and divided exactly by `40320^4`;
     all coefficients are exact Python integers.
   - Independent audit check (fresh symbolic `S4`, fresh nested SymPy
     resultants, full integer comparison) at **14 points** across all five
     `T`: `(1,2,3,4)`, `(9,10,11,12)` for every `T`, plus
     `(9,0,0,0),(0,9,0,0),(0,0,9,0),(0,0,0,9)` at `T=40`. All full-integer
     evaluations matched the recovered polynomial (`exact_match=True`).
     Thus extrapolation beyond each axis and outside the grid is validated,
     not just the script's three `T=40` checks.
   - Slow-`Res_V` caveat is credible: `s5_symmetrized_toy.py` builds at
     `T=65/32/6` took `652/616/698 s`; a direct SymPy resultant over `GF(101)`
     also did not finish in 30 s in this audit.

4. **Dependent tropical corrections checked.**
   - `d_4 = 32` (total degree of `S5` in `x1..x4`, confirmed by max total
     degree 32). With `d_3=12,d_5=80`, BKK savings are **3, 4, 5** (was
     3,3,5) since drop-`L` BKK widths are `4,8,16`.
   - Tiny-parameter dense Bezout direct drop-`L` for `m=4`:
     `32*2^3=256`, `32*3^3=864`, `32*4^3=2048` (was 192/648/1536). All other
     column entries remain correct and unchanged.
   - Direct `m=4` Macaulay row at `D=32/34/64`: hom
     `C(D+3,3)=6545/7770/47905`; affine `C(D+4,4)=58905/73815/814385`.
     Old `D=24/26/48` values (`2925/3654/20825`, `20475/27405/270725`) are
     for `d=24`; arithmetic of the replacement row is correct.
   - `semaev_direct_m4_probe.py:20-21` has the same bug
     (`f4expr` independent of `U`, then
     `Res_U(f4expr, F(x4s,T,U)) = f4expr^2`); its output
     (`5193` symbolic deg 24, `5157` mod p, `rows=70, maxcols=5163,
     13.85 s`, `qdim=8, basis=13`) is therefore `S4^2`-based, not true `S5`.
     True-S5 direct F4 is unmeasured; calling the old 5157/5163/13.85 s
     measurements invalid is correct.
   - Homotopy term-count update `5157 -> 6561` (6488 mod 101 at `T=55`,
     6457 at `T=40`) is correct. BKK `B^m`, `8B^3` (`m=4`), `2^{m-1}B^{m-1}`
     and all exponent tables are unchanged because true `S5` width is still 8
     (now with full box).
   - No solver, practical-solver, or `O(n^{1/3})` claim introduced; negative
     verdict and prime-field vs `F_{q^6}` separation remain explicit.

5. **Rerun.** `tropical_s5_correction.py` rerun in 22.3 s wall (19.25 s
   internal; stored output 31.05 s internal; normal timing variation). All
   non-timing lines matched the stored output, including every support count,
   hole count, corner check, match flag, and Macaulay number.

## Errors / corrections / caveats

1. **Over-general fixed-`T` wording in the bottom line (minor).**
   `TROPICAL_S5_CORRECTION.md:20-21` says correct fixed-`T` S5 "has exactly
   all 6561 monomials ... over Z" without restricting `T`. At **`T=0`**, true
   S5 has **5961** exact terms (600 holes; mod 101: **5861** terms). The top
   corner `(8,8,8,8)` is still present, and degree range remains 0..32, so
   the structural corrections are unaffected, but the claim should be
   qualified to the five tested nonzero `T` values (and generic nonzero `T`),
   not all numeric `T`. The appended `TROPICAL_SEMAEV_OPTION.md` note is
   already properly qualified ("at T=40,55,65,32,6").

2. **`F4 70 rows` in the summary row is also from the invalid `S4^2` probe
   (minor omission).**
   `TROPICAL_SEMAEV_OPTION.md:203` has `F4 70 rows, maxcols 5163, 13.85 s`.
   Correction item 10 only says to mark `maxcols 5163, 13.85 s` invalid.
   The probe output shows `rows=70` (and `qdim=8`, `basis=13`) came from the
   same buggy `f5 = S4^2` run, so `70 rows` must also be marked invalid /
   unmeasured for true S5, not retained as a true-S5 F4 measurement.

3. **Cross-file propagation list omits the Coppersmith notes.**
   `TROPICAL_S5_CORRECTION.md:143-149` lists several propagation targets and
   "other notes", but not:
   - `COPPERSMITH_SEMAEV_BOX_TOY.md:128-131`: claims "actual `S5`/`S6`/`S7`
     supports are *not* full boxes (`S5` has ~5193 of `9^4=6561` terms and
     total degree 24<32, so it has no componentwise top monomial
     `(8,8,8,8)`)" and uses that to justify the dense-box proxy for `m>=4`.
   - `COPPERSMITH_SEMAEV_BOX_AUDIT.md:126` repeats the "not full boxes / no
     componentwise top" point.
   The quoted `S5` statement is now false (true `S5` is the full box, has
   `(8,8,8,8)`, total degree 32). Whether this changes the Coppersmith `m=4`
   proxy conclusion needs separate check, but the stale claim should at least
   be listed for correction. (Not modified here.)

4. **Latent global shadowing in `tropical_s5_correction.py` (no effect on
   recorded output).**
   The script's Lagrange scaling constant is global `D = 40320` (line 114),
   but line 336 reuses `D` in `for D in (32, 34, 64)`. This runs after all
   `exact_s5_terms` calls, so `tropical_s5_correction_output.txt` is
   unaffected. However, importing/running the script and then calling
   `exact_s5_terms` again silently rescales coefficients by
   `(40320/64)^4 = 630^4` (mod-101 support/hole counts happen to remain
   identical because `630 ≠ 0 mod 101`; integer evaluations are wrong).
   Fix by renaming the Macaulay-loop variable and/or adding a `__main__`
   guard. This is a robustness issue only, not an error in the reported data.

5. **Minor wording (non-material).** `TROPICAL_S5_CORRECTION.md:55` says total
   per `T` is `~0.4–0.5 s`; `T=40` total was `0.308 s` in the stored run
   (others `0.357–0.503 s`). Of the script's three "extra-point" checks at
   `T=40`, two (`(1,2,3,4)` and `(0,5,2,7)`) are grid nodes and so do not
   test extrapolation; only `(9,10,11,12)` does. The audit's 14 full-integer
   extra-point checks across all five `T` cover this gap, so the exactness
   conclusion stands.

## Summary

**Pass with minor corrections.** Old `S4^2` bug (5193/5157, deg 6..24, width
8, `T`-independent) is verified; true fixed-`T` S5 is the full `[0,8]^4` box
with 6561 exact monomials at `T=40,55,65,32,6`, and the mod-101 counts/holes
(6488/6457/6477/6513/6472) reproduce exactly, matching `s5_symmetrized` at
`T=65/32/6`. The 9^4 integer interpolation equals independent nested
resultants at all checked points. All dependent tropical arithmetic
(`d_4=32`, factors 3/4/5, 256/864/2048, Macaulay 6545/7770/47905 and
58905/73815/814385) is correct; F4 5157/5163/13.85 s is correctly identified
as `S4^2` (also mark `70 rows` invalid); BKK/exponents/no-solver status are
unchanged. Fix the `T=0`/all-`T` overstatement, mark the F4 row count invalid,
add the Coppersmith notes to propagation, and rename the script's reused `D`.
