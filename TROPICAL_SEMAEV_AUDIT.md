# Audit: `TROPICAL_SEMAEV_OPTION.md`, `tropical_semaev_toy.py`, `tropical_semaev_output.txt`

**Bottom line.** The central negative verdict is sound: the Newton-polytope/BKK analysis gives only constant-factor savings and no exponent improvement over dense elimination, no practical homotopy/solver is implemented, and the note makes no positive `O(n^{1/3})` claim and keeps the mixed-extension (`F_{q^6}`) discussion separate from the prime-field one. However, the audit found **one exact support-counting error** (the generic chain initial support is miscomputed as the `T=0` specialization) and **one mixed-volume-vs-BKK error/overclaim** in the `F_{q^6}` reduced-system paragraph (toric mixed volume is `(q-1)^5`, not `q^5`; and rationality does not fail when all field equations are retained). There are also several smaller wording/caveat issues. None changes the `O(mB)` initial-support order, the BKK/Macaulay leading exponents, the `n^{5/6}` extension bound, or the negative verdict.

**Method.** Existing files read-only; exact checks in separate Python/SymPy scripts; toy rerun once. Rerun output was identical to `tropical_semaev_output.txt` except the runtime line: **12.35 s internal** (15.3 s wall, including startup) on this machine versus the recorded **10.90 s**; still well under 45 s.

---

## Verified

### 1. Exact `f3` Newton polytope

Independently recomputed from the expanded `f3(A,B,C)` and from the listed facet inequalities:

- Support: **13 monomials**, exactly the list in the note.
- Hull: **7 vertices** `(0,0,0),(0,0,1),(0,1,0),(0,2,2),(1,0,0),(2,0,2),(2,2,0)`, **7 facets** exactly as listed; every support point satisfies all inequalities and every facet has at least 3 affinely independent vertices.
- Normalized volume: **28** (`3! Vol = 28`, Euclidean volume `14/3`), checked by exact facet-triangulation determinant sum.
- Lattice points in the hull: **14**; the only lattice point in the hull not in the support is **`(1,1,1)`**, strictly interior.
- Coordinate widths are all 2; `f3` is quadratic in each variable.

### 2. `S4`, `S5`, `S6` support/polytope data

- `S4(x1,x2,x3,T)` symbolic: **439 terms**, per-variable max degree 4, total degree max **12**.
- `S4(x1,x2,x3,55) mod 101`: **125 terms = all of `[0,4]^3`**, density 1; hull is the full box: 8 vertices, 6 facets, normalized volume `6·4^3 = 384`, 125 lattice points. At `T=0 mod 101` it drops to **88 terms** (confirmed).
- `S5(x1..x4,55) mod 101`: **5157 terms**, total degree range **6..24**, per-variable range 0..8, coordinate widths **8**; 5157 points inside `[0,8]^4 ∩ {Σ≤24}` (which has 6231 points), 1074 missing; support density `5157/6105 = 84.5%` inside `6≤Σ≤24`.
- `(8,8,0,0)` is absent, while `(8,8,8,0)`, `(8,0,0,0)`, `(6,0,0,0)` are present; 7 of the 15 box-truncated vertices are absent. So `S5` is not the full truncated box; no 4D hull volume is computed.
- `S6`: correctly not constructed/computed here; `17^5 = 1,419,857`; width-16 statement is explicitly flagged as expected, not hull-verified.

### 3. Square-subsystem mixed-volume bounds and tables

All arithmetic in the bound tables was rechecked and matches the formulas:

- Direct: drop `S_{m+1}` gives grid `B^m` (for `0∉S`); drop one `L_S` gives `MV = B^{m-1}·width_{x_j}(P) = 4B^2, 8B^3, 16B^4` for `m=3,4,5` (`=2^{m-1}B^{m-1}`), exact for `m=3,4` at the tested target and expected for `m=5`. Best bound `min(B^m, 2^{m-1}B^{m-1})`.
- Chain: drop `L`: `2^{m-1}B^{m-1}`; drop one chain equation: `2^{m-2}B^m`; for `B≥2`, `min = 2^{m-1}B^{m-1}` (tie at `B=2`). Sequential-quadratic derivations are correct for both `j=m` and interior `j`.
- Dense Bézout: direct drop-`L` `d_m B^{m-1}` with `d_3=12,d_4=24,d_5=80`; ratios to BKK `12/4=3`, `24/8=3`, `80/16=5`. Chain drop-`L` `4^{m-1}B^{m-1}` (ratio `2^{m-1}`); drop-`E` `4^{m-2}B^m` (ratio `2^{m-2}`). All values in the tiny-parameter table match.
- At `B=n^{1/6}`: tight bounds are `4B^2=4n^{1/3}` (`m=3`), `8B^3=8n^{1/2}` (`m=4`), `16B^4=16n^{2/3}` (`m=5`), `32B^5=32n^{5/6}` (`m=6`). Consistent with the negative comparison to MITM and target `n^{1/3}`.
- Every Macaulay column count in the table was recomputed from `hom(n,D)=C(n+D-1,D)` and `aff(n,D)=C(n+D,D)` and matches (including `C(84,4)=1,929,501`, `C(85,5)=32,801,517`, and the ext6 values `14,950`, `5,852,925`, `548,354,040`, `38,608,020`).

### 4. `F_p` tropicalization, lifting, homotopy, extension field

- Trivial valuation over `F_p`: correct that all nonzero coefficients have valuation 0, so coefficient-value/Frobenius/root-location information is lost; one must lift to `Q_p`/Puiseux/unramified `W(F_p)` etc. (terminology nuance below under minor issues). Degeneracy warning for the lifted specialized family is well taken (e.g. the `C^2` face of `f3` is `(A-B)^2C^2`).
- Polyhedral homotopy statements are correctly labeled as analysis only: no homotopy/p-adic solver is implemented, no timing claim is made, and finite-field root/nonexistence certification is a real obstruction. Path-count `M` and `Ω(M)`/`Ω(Mn)` cost statements are algorithmic arguments, not measured experiments.
- `F_{q^6}` M5/ext6 data quoted from `M5_EXT6_TOY.md` match the source note: 23 scalar variables/24 degree-≤4 equations, max 481 terms/component, sum 5101, union 1827; q=3 reduced support sum 800 (range 96–177), max degree 10; q=5 sum 15,373 (range 2524–2604), max degree 20; F4 q=3 15.06 s vs truth 0.007 s (qdim 45, maxcols 1101); q=5 timeout >23 s, maxcols 13,308 vs truth 0.144 s. Truth-table/grid entries `3^5=243`, `5^5=3125`, `7^5=16807` are correct.
- The **23-variable chain mixed volume/facet enumeration is indeed not computed** in the toy or the note; the note honestly says so. `4^{23}≈7.04×10^{13}` and the Macaulay counts are right. Absence of an exact 23D MV computation means no exact BKK claim can be made for that chain.
- Sparse-F4 numbers quoted in the note (`318/179/0.553 s`, `996/590/9.0 s`, `B=4` timeout/901 cols, `m=5 B=2` `908/667/18.9 s`, `m=5 B=3` timeout/1205 cols, direct `m=4 B=2` `70 rows/5163 cols/13.85 s` vs chain `0.609 s`) agree with `F4_CHAIN_SCALING_TOY.md` and `SEMAEV_DIRECT_VS_CHAIN_TOY.md` (these are sourced measurements, not rerun here).
- **No positive `O(n^{1/3})` claim** appears; the note explicitly disclaims one. Prime-field and family-specific `F_{q^6}` (subfield `F_q`, Frobenius coordinate components) arguments are kept separate, with an explicit no-prime-field-transfer warning.

---

## Errors and corrections

### E1. Chain initial support: generic last equation has 9 terms, not 5 (the script uses the `T=0` specialization)

The note says `f3(s_{m-2},x_m,T)` with fixed `T` has **5 terms**. Setting one variable to a generic nonzero constant `T` in `f3` retains the `T^2` and `T` terms; the projection onto `(s,x)` is the **full `3×3` grid, 9 monomials**:
`{(i,j): 0≤i,j≤2}`. The 5-term set `{(2,2),(1,1),(1,0),(0,1),(0,0)}` is exactly `f3(s,x,0) = (sx-a)^2 - 4b(s+x)`, i.e. **`C=0` / `T=0`**. `tropical_semaev_toy.py` hardcodes that 5-term set as `f3_2_last`, so the script, output, and table are computing the special `T=0` chain, not the claimed "generic prime-field coefficients" chain.

Consequences for generic `T≠0` (with `0∉S`, `B≥2`, generic coefficients; verified symbolically and against `T=55,31 mod 101`):

- Sum of terms over all equations: `m(B+1) + 13(m-2) + 9 = mB + 14m - 17` (printed/claimed values use `mB + 14m - 21`).
- Initial union: `mB + 10m - 14`, **not** `mB + 10m - 17`.
  Derivation of the union: `m-1` `f3` equations have union `13(m-2)+9-2(m-2)=11m-13` (adjacent equations share `{1,s_j}`); the `L_S` additions are `(m-1)(B-1)+(B-2)` because `x_m^2` is present in the last `f3` when `T≠0` (via `T^2 x_m^2`), whereas at `T=0` it is absent and the additions are `m(B-1)`, yielding the old formula `mB+10m-17`.
- Concrete check at `T=55 mod 101`, `m=3,B=2`, `L_S=(x-1)(x-2)`: term counts `[13,9,3,3,3]`, sum **31**, union **22**; script/output gives `27,19` (which is exactly the `T=0` count `[13,5,3,3,3]`).

Corrected generic (`T≠0`) rows (old `T=0` values in parentheses):

| m | B | sum terms | union |
|---:|---:|---:|---:|
| 3 | 2 | 31 (27) | 22 (19) |
| 3 | 3 | 34 (30) | 25 (22) |
| 3 | 4 | 37 (33) | 28 (25) |
| 4 | 2 | 47 (43) | 34 (31) |
| 4 | 3 | 51 (47) | 38 (35) |
| 4 | 4 | 55 (51) | 42 (39) |
| 5 | 2 | 63 (59) | 46 (43) |
| 5 | 3 | 68 (64) | 51 (48) |
| 5 | 4 | 73 (69) | 56 (53) |

The script's `B=5` rows are likewise low by 4 (sum) / 3 (union). **Impact:** still `O(mB)`, so the qualitative sparse-initial-support claim and all BKK/Macaulay/asymptotic bounds are unchanged. **Fix:** either label the output as `T=0` or change `f3_2_last` to all 9 monomials and update the formula/table.

### E2. `F_{q^6}` reduced direct system: toric mixed volume is `(q-1)^5`, not `q^5`

The note says the field equations `x_i^q-x_i=0` have "mixed volume alone ... `q^5`". Their support is `{e_i, q e_i}`, so the Newton polytope is the segment `[1,q]` of lattice length **`q-1`**, not `q`. With the note's normalized mixed-volume convention, five coordinate segments have normalized mixed volume

`MV = (q-1)^5` (`=32, 1024, 7776` at `q=3,5,7`), **not** `q^5` (`243, 3125, 16807`).

`q^5` is the affine root count/grid size of `x_i^q-x_i` (including the `x_i=0` boundary coordinate points); the torus count is `(q-1)^5`. The truth table indeed has `q^5` entries, and `Θ(q^5)=Θ((q-1)^5)=Θ(n^{5/6})`, so every complexity conclusion and the asymptotic `n^{5/6}` claim are unchanged. **Fix lines 179 and 207 (and any "MV=q^5" wording):** say "affine grid/root count `q^5`; toric mixed volume `(q-1)^5`; boundary `x_i=0` contributes the other `q^5-(q-1)^5` points."

### E3. Overclaim: retaining all field equations forces `F_q`-rationality of algebraic-closure roots

In the same bullet, the note says tighter BKK/homotopy counts "would still count algebraic-closure roots rather than rational `F_q^5` points." That is too broad. For any subsystem that includes all five field equations `x_i^q-x_i=0`, every algebraic-closure solution satisfies `x_i^q=x_i`, hence has `x_i∈F_q`; since `X^q-X` is separable and splits over `F_q`, the roots are genuinely `F_q`-rational in the `x` variables (the torus ones in `(F_q^*)^5`). The non-rationality caveat only applies when field equations are dropped (`x_i` free over the closure), or to the 23-variable chain where auxiliary `s_i` are not constrained to `F_q`; and toric BKK still ignores `x_i=0` boundary points. The valid reason for not pursuing tighter sparse polytopes here is that the trivial bound is already `Θ(q^5)`, plus nondegeneracy/certification costs — not automatic failure of rationality when field equations are present.

### E4. Boundary/torus caveat is a heuristic, not a proved lower-order statement

Line 82's "roots with `x_i=0` or `s_i=0` need separate charts and only give lower-order boundary terms" is not established by BKK (BKK controls only torus `(K^*)^n` solutions for nondegenerate systems). Boundary points can be numerous or positive-dimensional at special parameters (`0∈S`, `T=0`, repeated `x`/`s`), and the note itself notes `0∈S` changes the grid from `B^m` to `(B-1)^m` in the torus. Also "exact BKK bounds" should be understood as exact mixed-volume upper bounds; equality to the number of isolated torus roots requires nondegeneracy, which the note correctly says cannot be assumed for the specialized family (line 149). **Fix:** state explicitly that the tables are mixed-volume bounds for the generic/nondegenerate toric case, and boundary charts are not bounded by them without extra hypotheses.

### E5. Smaller / wording corrections

- **Precomputation dependence (line 147):** mixed-cell data also depend on whether `T=0`, not only `(m,B,0∈S)`: at `T=0`, `f3(s,x,T)` drops from 9 terms/full `[0,2]^2` Newton square to 5 terms with a smaller polytope, so the last chain polytope changes. For `T≠0` it is full `[0,2]^2`.
- **Path-count shorthand:** line 121 says "tight BKK path count is `B^{m-1}`", dropping the `2^{m-1}` factor (should be `2^{m-1}B^{m-1}` at large `B`). Line 11 says track "all `2^{m-1}B^{m-1}` paths" without noting that at small `B` the tighter direct system is the `B^m` grid (as the table itself shows; `m=4,B=2`: grid 16 vs drop-L 64). The summary table also uses `MITM 2B^3` for `m=6`, whereas §2 defines MITM as `B^{ceil(m/2)}=B^3`; the factor 2 is harmless but inconsistent.
- **Fixture ambiguity (line 189):** "direct `m=3,B=4` has 13 ordered solutions vs 2 distinct subsets" matches the symmetrized-toy fixture (`SYMMETRIZED_SEMAEV_TOY.md`), while the direct-vs-chain toy row with `S=[65,31,20,0]` has direct `qdim=16` (chain 19). Both exhibit repeated-`x` branches, so the qualitative point stands; cite the fixture to avoid confusion.
- **`F_p` trivial valuation wording:** literally the tropical *prevariety* over trivial valuation is not just the origin; it is the coefficient-independent Newton subdivision skeleton, and the valuation image of all `F_p`-points is `{0}`. The substantive claim — that trivial valuation loses all finite-field coefficient/root information — is correct; phrase it as "valuation image collapses to 0; prevariety depends only on supports."
- **Sparse resultant (line 157):** the product formula and degree `2^{m-1}B^m` in `T` are correct for monic `L_S` (up to sign/convention), and `m=4: 8B^4=8n^{2/3}`, `m=5: 16B^5=16n^{5/6}` are right. But (i) after reducing mod `T^p-T`, degree is at most `p-1` (in the usual `p≈n` regime this still leaves `B^m`-scale size for `m=4,5,6`, so the conclusion survives, but it is not literally always degree `2^{m-1}B^m`); (ii) "eliminating chain variables keeps the same zero set with `s`-branch multiplicities" has usual resultant-degeneracy caveats when leading coefficients vanish (repeated `x`, `s` branches); (iii) "constructing it is at least as expensive as the `B^m` grid in the worst case" is a heuristic, not a proved lower bound on all sparse/tropical evaluation methods.
- **Output formatting:** toy lines 58–60 repeat the same `q=3/q=5` F4 column text for every `q`; cosmetic only.

---

## Proved / exact vs heuristic

**Proved or exactly computed (in this audit / toy):**
- All `f3` polytope facts (support, facets, vertices, normalized volume 28, 14 lattice points, hole `(1,1,1)`).
- `S4` 439 symbolic, 125 full-box/density-1/normvol 384 fixed at `T=55`, 88 at `T=0`; `S5` 5157 terms, degree 6..24, width 8, missing `(8,8,0,0)` and other box vertices, lattice counts.
- Generic chain support formulas (after E1 correction) `sum=mB+14m-17`, `union=mB+10m-14` for `T≠0,0∉S,B≥2`; `T=0` versions `mB+14m-21`, `mB+10m-17`.
- Mixed-volume formulas for the listed square subsystems (as generic toric mixed volumes/upper bounds), dense Bézout ratios, Macaulay column counts, asymptotic `B`/`n` exponents, and the arithmetic in all bound tables.
- Truth-table `q^5` counts and the quoted ext6/F4 measurements (sourced; not all rerun here), plus the fact the 23-var chain MV was not computed.
- No `O(n^{1/3})` claim; prime/extension separation.

**Heuristic / conditional / not proved:**
- Equality of mixed-volume bounds with actual isolated root counts for the specialized Semaev/chain coefficients (nondegeneracy not proved; repeated/singular branches possible).
- "Boundary roots only lower-order" without separate chart analysis.
- Actual homotopy cost/per-target constants, `Ω(M)` root-extraction lower bound, "typical" `F_p` solution counts, and certification/nonexistence costs.
- Sparse-resultant construction-cost lower bound and chain-resultant zero-set preservation at degeneracies.
- "Almost all algebraic-closure roots non-rational" for unconstrained systems (reasonable, not a theorem as stated); exact 23D mixed volume of the descended chain is unknown.
- No homotopy timing claim (correctly not made).

---

## Summary

The audit confirms the note's negative conclusion and all headline polytope/Macaulay/asymptotic numbers, with two substantive fixes needed before citing it as exact: **(1)** the chain initial-support table/formula is the `T=0` specialization; generic `T≠0` has 9 terms in the last `f3`, union `mB+10m-14`, sum `mB+14m-17` (still `O(mB)`); **(2)** in the reduced `F_{q^6}` system the field equations have toric mixed volume `(q-1)^5`, while `q^5` is the affine grid/truth-table count, and retaining all field equations makes algebraic-closure `x`-roots `F_q`-rational. Neither correction affects the exponent conclusions (`q^5=Θ((q-1)^5)=n^{5/6}`, prime-field bounds unchanged), and the no-practical-solver / no-`O(n^{1/3})` / family-specific-separation statements remain valid.


## SUPERSEDING S5 CORRECTION

This audit's S5 figures (5157 terms, degree 6..24, missing box vertices) were from the old tropical script's S4(x1..x4)^2 resultant-variable bug. True fixed-T S5 is the full 9^4=6561 box over Z (T=0 5961; mod101 T55 6488,T40 6457,T65 6477,T32 6513,T6 6472). See TROPICAL_S5_CORRECTION.md and its audit; negative BKK/no-solver conclusion unchanged.
