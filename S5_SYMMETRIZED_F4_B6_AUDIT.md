# S5 Symmetrized F4 B=6 Audit (independent)

Audited: `S5_SYMMETRIZED_F4_B6_OPTION.md`, `s5_sym_f4_b6_toy.py`,
`s5_sym_f4_b6_output.txt` (15 Dec 2026). Read-only audit; created only this
file. Full script rerun (`4.31 s`, exit 0) plus targeted independent checks;
the full direct F4 solve was not attempted (only its first-step stats were
reconstructed/reproduced).

## Bottom line

All substantive claims reproduce: the fixed-`T=40` build, B=4/5/6 remainder
terms/degrees, brute distinct counts, sym F4 `qdim`/basis/rows/maxcols and
timings, all four controls, the three B=6 brute solutions, witness/remainder
checks, and the direct first-step shape. Scope is appropriately limited to a
finite-size single-curve, fixed-`T` toy with no solver, asymptotic, or
`O(n^(1/3))` claim. One **minor wording correction**: the remainder equations
(and especially the B=6 degree-3 ones) are **sparse**, not dense, in the
degree-`<=B-3` e-monomial space (`5-8` terms out of `35` monomials for B=6).

## Verified

- **T101 / build:** `E:y^2=x^3+59x+6` over `F_101`; `G=(78,4)` is on the curve,
  `107*G=O`, and `k*G != O` for `1<=k<107`. Witness signed sum of
  `[10,40,62,63]` with signs `[+1,+1,-1,-1]` is `(40,98)`, x=40; witness
  elementary values independently recomputed as `e=(74,52,72,31)`. B=6 added
  `x=2` is indeed the smallest positive curve x not in B5 (`x=1` is not a curve
  x; `x=2` is).
- **Fixed-T build reproduction:** `S4` has 439 terms (by `V^k`:
  `[88,96,107,88,60]`); exact `T=40` S5 has **6561** terms (full `9^4` box),
  mod-101 has **6457** terms (104 holes), total degree **32**, per-variable
  max `[8,8,8,8]`; `S5~` has **490** terms, max ordinary e-degree **8**, max
  weighted e-degree **32**. Grid checks extra/permuted x tuples pass. Build
  time `1.890 s` in the saved output, `2.007 s` on rerun (timing-only).
- **Remainders (independent recomputation via `remainder_equations`):**
  B=4 `[2,2,2,2]` maxdeg `[1,1,1,1]`; B=5 `[3,4,4,4]` maxdeg `[2,2,2,2]`;
  B=6 `[5,7,8,7]` maxdeg `[3,3,3,3]`. Support fractions
  `0.40, 0.25, 0.19` (8/20, 15/60, 27/140) are correct. Witness and all three
  B=6 brute e-values independently evaluate to 0 on every remainder equation.
- **Brute distinct counts / B=6 details:** B=4 `1` (`(10,40,62,63)`), B=5 `2`
  (`(10,40,44,63)`, `(10,40,62,63)`), B=6 `3` out of `C(6,4)=15`
  (`(2,10,62,63)`, `(10,40,44,63)`, `(10,40,62,63)`), exactly as reported.
  B=6 e-values are `(36,73,84,47)`, `(56,38,4,22)`, `(74,52,72,31)`; all pass
  `S5~` and all remainders in the rerun.
- **Sym F4 (rerun exact match of counts; times within noise):**
  - B=4: `qdim=1`, basis 5, rows 2, maxcols 490, maxrowterms 490, maxstepdeg
    8, maxLMdeg 1, std `[(0,0,0,0)]`, saved/rerun time `0.146/0.110 s`.
  - B=5: `qdim=2`, basis 14, rows 66, maxcols 490, maxrowterms 490, maxstepdeg
    8, maxLMdeg 2, std `[(0,0,0,0),(0,0,0,1)]`, `0.117/0.119 s`.
  - B=6: `qdim=3`, basis 33, rows 188, maxcols 490, maxrowterms 490, maxstepdeg
    8, maxLMdeg 2, std `[(0,0,0,0),(0,0,0,1),(0,0,1,0)]`, `0.157/0.164 s`.
    The eight-step profile matches the saved output exactly:
    `[(4,6,12,31,6,11),(4,14,28,46,10,21),(4,25,50,57,0,21),
    (8,1,2,490,1,22),(3,4,8,35,4,26),(3,16,32,34,7,33),
    (2,8,16,15,0,33),(3,20,40,28,0,33)]`. All returned basis polynomials
    vanish at the brute e-values (`True`).
- **Controls (all assertions passed on rerun):** B=5 repeated-only
  `[15,39,65,79,10]` and unreachable `[62,40,0,5,94]` each `unit=True`,
  basis 15, rows 50, maxcols 490, no timeout; B=6 repeated-only
  `[15,39,65,79,10,17]` and unreachable `[62,40,0,5,94,8]` each `unit=True`,
  basis 35, rows 132, maxcols 490, no timeout. `dist_reach=False` for all four;
  `multiset_reach` True only for the repeated-only controls, with witness
  `((15,15,39,10),(+1,+1,+1,-1))`; brute distinct counts all 0. Control
  remainder terms independently reproduced: `[3,4,4,4]`, `[2,4,4,4]`,
  `[5,7,7,7]`, `[4,7,8,7]`.
- **Direct x-system first step (stats reproduced for B=4/5/6):** initial LMs
  `(8,8,8,8)` plus four pure `B`-powers; initial terms `[6457,5,5,5,5]`,
  `[6457,6,6,6,6]`, `[6457,7,7,7,7]`; first step degree **32**, **4 pairs**,
  **8 rows** (4 dense shifted S5 rows, 4 sparse `L_S` rows), **6457 columns**,
  max row terms 6457. The note/output explicitly mark the full direct solve as
  not rerun; the prior `37.760 s` B=4 degree-32 step is cited as prior evidence,
  not re-timed here.

## Errors / corrections

1. **Minor wording only:** `S5_SYMMETRIZED_F4_B6_OPTION.md` line 9 says "four
   dense degree-3 remainder equations", and lines 56-59 say each remainder
   equation "stays dense in the degree-`<=B-3` e-monomials but sparse relative
   to that space". The equations lie in the degree-`<=B-3` space but are not
   dense there: B=6 has 5-8 terms out of 35 monomials (19% aggregate support
   fraction, as the note itself reports). Suggested wording: "four degree-3
   remainder equations" and "lies within the degree-`<=B-3` e-monomials; its
   support is sparse relative to that space". This wording does not affect any
   count, result, or conclusion.
2. **Timing/expectation nuance (not an error):** the rerun wall time is
   `4.31 s` vs `4.17 s`, with individual F4 timings varying slightly
   (`0.110/0.119/0.164 s` vs `0.146/0.117/0.157 s`); all counts are identical.
   The statement that a full direct B=5/B=6 run "would likewise exceed"
   budget is a reasonable extrapolation from the identical `8 x 6457` first
   step, not a measured timeout; the note/output otherwise label it as not
   rerun/expected.

No errors found in the build, interpolation, remainder encoding, brute counts,
B=6 solutions, witness arithmetic, F4 accounting, control results, or scope
caveats.

## Summary

Independent rerun and targeted recomputation confirm the B=6 option note and
output. B=6 sym F4 gives `qdim=3` (basis 33, rows 188, maxcols 490, ~0.16 s),
matching the 3 brute distinct 4-subsets; B=4/5 reproduce, all controls return
`unit=True`, and direct first-step stats match for B=4/5/6. Fix only the
"dense" wording for the sparse remainder equations. The note stays within its
declared finite-size single-curve, fixed-`T=40` scope; no solver, asymptotic,
or `O(n^(1/3))` overclaim was found.
