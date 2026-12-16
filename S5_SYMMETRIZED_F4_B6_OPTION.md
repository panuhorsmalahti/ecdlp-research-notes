# Symmetrized m=4 (S5) F4 finite-size robustness: B=4,5,6 on T101

**Files (new only):** `s5_sym_f4_b6_toy.py`, `s5_sym_f4_b6_output.txt`,
this note. No existing files were modified. Script wall time: **4.17 s**
(well under the 60 s limit; B=6 completed, no timeout).

**Verdict:** Extending the fixed-`T=40` symmetrized S5 system on T101 to
**B=6** succeeds in the sparse F4 toy: `S5~(e1..e4)=0` plus the four dense
degree-3 remainder equations `[Z^j](L_S mod g)=0` gives **`qdim=3` in 0.157 s**
(`basis=33`, `rows=188`, `maxcols=490`), exactly matching brute distinct
4-subsets (3 solutions out of `C(6,4)=15`). Witness/remainder checks pass, all
brute solutions satisfy the sym system, and all returned F4 basis polynomials
vanish at the brute e-values. B=4/5 reproduce the prior results. Both B=5 and
B=6 repeated-only and unreachable controls return `unit=True`. Direct x-system
first-step stats are identical in shape for B=4/5/6 (degree 32, 4 pairs,
8 rows = 4 dense shifted S5 rows + 4 sparse `L_S` rows, 6457 columns); the full
direct solve is **not** rerun in this budget and remains obstructed at its
first degree-32 step.

This is a **finite-size constant-factor representation/F4 robustness check
only** on one prime-field toy curve, one target, one nested factor-base chain.
No solver, relation-collection, asymptotic, or `O(n^(1/3))` claim.

## Setup

Same construction and instance as `S5_SYMMETRIZED_F4_OPTION.md`:

- **T101:** `E: y^2 = x^3 + 59x + 6` over `F_101` (`p=101`, `n=107`, `G=(78,4)`).
- **Target T=40.** Witness x-values `[10,40,62,63]` with signs `[+1,+1,-1,-1]`
  sum to a point with x-coordinate 40; `direct S5(witness)=0 mod 101`.
  Witness elementary values `e=(74,52,72,31)`.
- **Factor bases (nested):**
  - B=4: `S=[10,40,62,63]`
  - B=5: `S4 + [44]`
  - B=6: `S5 + [2]` (`x=2` is a curve x-coordinate not in B=5; as noted in the
    script comment, it is the smallest positive curve x not in B=5, chosen
    deterministically).
- **Fast build (fixed T=40):** S4 symbolically (439 terms), exact S5 on the
  `9^4` integer grid via quartic/quadratic Sylvester resultants + tensor
  Lagrange interpolation, then `S5~` over `F_101` on the 495 e-monomials of
  total degree `<=8`. Reproduced: **1.890 s** total build; exact T=40 S5 has
  **6561** terms (full box), mod 101 has **6457** terms (104 holes), total
  degree **32**, per-variable max `[8,8,8,8]`; `S5~` has **490** terms, max
  ordinary e-degree **8**, max weighted e-degree **32**; extra/permuted
  x-tuple checks pass.

## Main measurements (T101, T=40, exact F4 accounting)

| B | factor base S | rem terms / maxdeg | brute `C(B,4)` / sols | sym F4 qdim / basis / rows / maxcols / maxrowterms | maxstepdeg / maxLMdeg | sym F4 time |
|---:|---|---|---|---|---|---:|
| 4 | `[10,40,62,63]` | `[2,2,2,2]` / 1 | `1` / 1 | `1 / 5 / 2 / 490 / 490` | 8 / 1 | 0.146 s |
| 5 | `...+[44]` | `[3,4,4,4]` / 2 | `5` / 2 | `2 / 14 / 66 / 490 / 490` | 8 / 2 | 0.117 s |
| 6 | `...[2]` | `[5,7,8,7]` / 3 | `15` / 3 | `3 / 33 / 188 / 490 / 490` | 8 / 2 | 0.157 s |

Remainder build times: 0.007 s (B=4), 0.014 s (B=5), 0.013 s (B=6). Brute
times: 0.007 s, 0.042 s, 0.086 s. Each remainder equation stays dense in the
degree-`<=B-3` e-monomials but sparse relative to that space; summed terms
`8, 15, 27` versus `4*C(d+4,4) = 20, 60, 140` for `d=B-3=1,2,3` (fractions
`0.40, 0.25, 0.19`).

### B=6 details

- Brute distinct 4-subset solutions (3): `(2,10,62,63)`, `(10,40,44,63)`,
  `(10,40,62,63)`. All three satisfy `S5~(e)=0` and all four remainder
  equations; witness `e=(74,52,72,31)` also passes all five.
- F4 steps `(d, pairs, rows, cols, new, basis)`:
  `[(4,6,12,31,6,11), (4,14,28,46,10,21), (4,25,50,57,0,21),
  (8,1,2,490,1,22), (3,4,8,35,4,26), (3,16,32,34,7,33),
  (2,8,16,15,0,33), (3,20,40,28,0,33)]`.
- `std_profile=[1,2,0]`, standard monomials `[(0,0,0,0), (0,0,0,1),
  (0,0,1,0)]` (qdim 3).
- All returned F4 basis polynomials vanish at the three brute e-values.

### Scaling observations B=4 -> 5 -> 6

- `qdim` equals the brute distinct-subset count for all three (1, 2, 3).
- `basis` (5, 14, 33), `rows` (2, 66, 188), and remainder degree (1, 2, 3)
  grow with B, while `maxcols` stays **490** and `maxrowterms` stays **490**
  because the dense degree-8 `S5~` equation fills the 495-monomial degree-`<=8`
  e-space and dominates every run. Sym F4 wall times are all ~0.1-0.16 s
  (same order; not a scaling law).
- Direct first-step stats for B=4/5/6:
  - LMs `(8,8,8,8)` for S5 and four pure `(B,0,0,0)`, etc. for `L_S`.
  - Initial term counts `[6457, B+1, B+1, B+1, B+1]` = `[6457,5,...]`,
    `[6457,6,...]`, `[6457,7,...]`.
  - First step degree **32** for all three, 4 pairs, **8 rows** (4 dense
    shifted `S5` multiples + 4 sparse `L_S` multiples), **6457 columns**,
    max row terms **6457**.
- Full direct F4 attempt: **not rerun** here (previous note measured the B=4
  first degree-32 Gaussian step at **37.760 s**, exceeding its 5 s limit
  because `f4_solve` checks limits only between degree steps). Since B=5 and
  B=6 have the same `8 x 6457` first-step shape, a full direct run would
  likewise exceed this follow-up's ~45 s budget. This is the same direct-side
  obstruction, not a completed direct comparison at B=6.

## Controls (same T=40 symmetrized `S5~`, distinct-x `g | L_S` encoding)

| control | S | dist reach | multiset reach | brute distinct | sym F4 |
|---|---|---:|---:|---:|---|
| B=5 repeated-only | `[15,39,65,79,10]` | False | True | 0 | `unit=True`, basis 15, rows 50, maxcols 490, 0.110 s |
| B=5 unreachable | `[62,40,0,5,94]` | False | False | 0 | `unit=True`, basis 15, rows 50, maxcols 490, 0.108 s |
| B=6 repeated-only | `[15,39,65,79,10,17]` | False | True | 0 | `unit=True`, basis 35, rows 132, maxcols 490, 0.147 s |
| B=6 unreachable | `[62,40,0,5,94,8]` | False | False | 0 | `unit=True`, basis 35, rows 132, maxcols 490, 0.134 s |

The B=6 controls append `17` (repeated-only) or `8` (unreachable), chosen
from curve x-values while preserving `dist_reach=False` and the respective
`multiset_reach` status. Repeated-only witnesses remain
`((15,15,39,10),(+1,+1,+1,-1))`; both controls have zero brute distinct
solutions and return `unit=True` with no timeout. Remainder terms:
`[3,4,4,4]`, `[2,4,4,4]`, `[5,7,7,7]`, `[4,7,8,7]` respectively.

## Scope and limitations

- Single prime-field toy curve T101, fixed target T=40, distinct-x branch only;
  B=4/5/6 with nested factor bases (B=6 contains the B=5 and B=4 bases, so its
  solution set contains the earlier ones), not a random sample across factor
  bases. Only three B values; no exponent or general-B claim is supported.
- Repeated-x relations remain excluded by `g | L_S` (confirmed by controls).
- The direct x-system comparison is only first-step stats/timing obstruction;
  the direct F4 solve was not completed.
- **No** practical solver, relation-collection, linear-algebra speedup,
  asymptotic, or prime-field `O(n^(1/3))` algorithm is claimed.

## Audit note (`S5_SYMMETRIZED_F4_B6_AUDIT.md`)

Rerun 4.31s; counts/structure match. Verified T101 T40 build S4 439, exact S5
6561/mod101 6457/deg32/per-var[8,8,8,8], S5~490 terms e-deg8 weighted32; B4/5/6
remainders [2,2,2,2]/[3,4,4,4]/[5,7,8,7] maxdeg1/2/3; brute1/2/3 and B6
solutions (2,10,62,63),(10,40,44,63),(10,40,62,63); witness e=(74,52,72,31)
and all solutions pass; F4 qdim1/2/3 basis5/14/33 rows2/66/188 maxcols490;
controls unit=True; direct first step deg32 4pairs8rows (4dense/4sparse)
6457 cols. Independent checks signed sum(40,98), x=2 smallest positive curve x
not in B5, remainder terms/witness evals, B6 brute e-values confirmed.
Minor wording: remainder equations are sparse relative to degree<=B-3
e-monomial space (B6 5-8 terms of35), not dense; use "four degree-3 remainder
equations/lies within space sparse". No result/scope change.
