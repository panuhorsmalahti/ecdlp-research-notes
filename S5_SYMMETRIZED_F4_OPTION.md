# Symmetrized m=4 (S5) F4 finite-size toy on T101

**Files:** `s5_symmetrized_f4_toy.py`, `s5_symmetrized_f4_output.txt`, this note.
No existing files were modified. Script wall time: **41.0 s** (including a
37.8 s direct-x F4 timeout attempt).

**Verdict:** On the prime-field toy T101 at fixed reachable target **T=40**, the
symmetrized S5 system `S5~(e1..e4,T)=0` plus the four distinct-subset
remainder equations `[Z^j](L_S mod g)=0` (4 variables, 5 equations) is solved
by the existing sparse F4 toy (`f4_chain_scaling_toy.f4_solve`) for **B=4** and
**B=5**: `qdim=1` and `qdim=2` in ~0.12 s, exactly matching brute distinct
4-subsets; witness/remainder checks pass. The direct x-system
`S5(x1..x4,T)=0` plus `L_S(x_i)=0` is **not completed** by the toy: its first
degree-32 F4 step alone has 8 dense rows x 6457 columns and took 37.76 s
before the timeout flag tripped (time limit is checked between degree steps,
not inside the elimination). B=4 direct is therefore an exact timeout
obstruction, not a solved comparison. Random repeated-only and unreachable
controls both return `unit=True`, consistent with the distinct-x `g | L_S`
encoding.

This is a **finite-size constant-factor representation/F4 check only**. No
solver/asymptotic claim; no `O(n^{1/3})` or sub-rho claim.

## Scope and curve family

Single prime-field toy curve **T101**:
`E: y^2 = x^3 + 59x + 6` over `F_101` (`p=101`, `n=107`, `G=(78,4)`).
Fixed target `T=40`; factor bases B=4 (`S=[10,40,62,63]`) and B=5
(`S=[10,40,62,63,44]`). The witness x-values `[10,40,62,63]` with signs
`[+1,+1,-1,-1]` sum to a curve point with x-coordinate 40
(`direct S5(witness)=0 mod 101`). Scope is distinct-x 4-subsets only; repeated
x-values are excluded by `g | L_S` (illustrated by a control below).

## Fast fixed-T build (chosen T and method)

At fixed `T=40`, S5 was built without the minutes-long SymPy `Res_V` /
`sp.symmetrize` route:

1. Build `S4(x1,x2,x3,V)=Res_U(S3(x1,x2,U),S3(x3,V,U))` symbolically:
   **0.709 s**, 439 terms.
2. Evaluate exact S5 at `T=40` on the `9^4` grid `x_i=0..8` (degree <= 8 per
   variable) using the quartic/quadratic Sylvester resultant, then exact tensor
   Lagrange interpolation: **0.172 s eval + 0.032 s interp = 0.204 s**.
   Exact support is the full `9^4=6561` box; mod 101 support is **6457**
   terms (104 holes), total degree 0..32, per-variable degree 0..8.
3. Recover `S5~(e1..e4)` directly over `F_101` on the 495 monomials of total
   degree <= 8 in 4 variables (all have weighted degree <= 32 for `wt(e_i)=i`):
   evaluate direct S5 at 495 deterministic x-tuples and solve the modular
   Vandermonde system (numpy int64 elimination): **0.576 s matrix + 0.404 s
   solve**. Result: **490 terms mod 101**, max ordinary e-degree **8**,
   max weighted e-degree **32** (matches the 487-491 term range in
   `s5_symmetrized_output.txt`). Verified against direct S5 at 20 extra
   x-tuples and 5 reversed/permuted tuples: all match.

Total fixed-T build: **1.89 s**. This documents the target choice: T=40 is
reachable on T101 and is cheap by the grid method, unlike the ~615-698 s
SymPy `Res_V` builds reported earlier. No claim that arbitrary T builds this
fast via `s5_expr`.

## Measurements (T101, T=40, exact F4 accounting)

| run | B | eqs / vars | sym terms / degree | sym F4 basis / rows / maxcols / maxrowterms | maxstepdeg | maxLMdeg | qdim | time |
|---|---:|---|---:|---|---:|---:|---:|---:|
| sym B=4 | 4 | 5 / 4 | 490 / 8; rem `[2,2,2,2]` deg 1 | 5 / 2 / 490 / 490 | 8 | 1 | 1 | 0.121 s |
| sym B=5 | 5 | 5 / 4 | 490 / 8; rem `[3,4,4,4]` deg 2 | 14 / 66 / 490 / 490 | 8 | 2 | 2 | 0.118 s |
| control repeated-only | 5 | 5 / 4 | same S5~ | 15 / 50 / 490 / 490 | 8 | 1 | `None` (unit=True) | 0.124 s |
| control unreachable | 5 | 5 / 4 | same S5~ | 15 / 50 / 490 / 490 | 8 | 1 | `None` (unit=True) | 0.119 s |
| direct B=4 (full attempt) | 4 | 5 / 4 | dir S5 6457 terms / deg 32; `L_S` deg 4 | 6 / 8 / 6457 / 6457 | 32 | 12 | `None` (**timeout**) | 37.760 s |

Remainder construction: 0.006-0.008 s. Brute distinct-subset checks:
0.006 s (B=4) and 0.032 s (B=5). Sym F4 steps:

- B=4: `[(d=8, pairs=1, rows=2, cols=490, new=0, basis=5)]`;
  standard monomials `[(0,0,0,0)]`, `std_profile=[1]`.
- B=5: `[(3,6,12,19,6,11), (3,14,28,28,0,11), (8,1,2,490,1,12),
  (2,4,8,15,2,14), (2,8,16,14,0,14)]`;
  standard monomials `[(0,0,0,0), (0,0,0,1)]` (dimension 2).

### Exactness checks

- B=4: brute distinct 4-subset solutions = 1 (`(10,40,62,63)`); sym
  `qdim=1`. Witness elementary values `e=(74,52,72,31) mod 101` satisfy
  `S5~(e)=0` and all four remainder equations; every brute solution satisfies
  the sym system. Direct `S5(witness)=0 mod 101` and signed sum has x=40.
- B=5: brute distinct 4-subset solutions = 2 (`(10,40,44,63)`,
  `(10,40,62,63)`); sym `qdim=2`. Both solution e-tuples and the witness
  satisfy `S5~=0` and all remainders.
- Controls (same T=40 symmetrized S5~): `S=[15,39,65,79,10]` has `T=40`
  reachable only by a repeated-x multiset witness `((15,15,39,10), signs
  (+1,+1,+1,-1))` and no distinct subset (`dist_reach=False`,
  `multiset_reach=True`, brute=0); sym F4 returns `unit=True`.
  `S=[62,40,0,5,94]` is unreachable even with repeated x-values
  (`dist_reach=False`, `multiset_reach=False`, brute=0); sym F4 returns
  `unit=True`.

## Direct x-system obstruction and monomial/Macaulay stats

For direct m=4 (4 variables, 5 equations), mod-101 S5 has 6457 nonzero terms
inside the full `[0,8]^4` box (6561 exact at T=40; 104 mod-101 holes), total
degree **32**, per-variable max degrees `[8,8,8,8]`; `L_S(x_i)` has degree B
and B+1 terms. Initial grevlex LMs are `(8,8,8,8)` for S5 and
`(B,0,0,0), (0,B,0,0), (0,0,B,0), (0,0,0,B)` for the four `L_S`.

- First F4 degree step is **d=32**: 4 critical pairs (S5 with each `L_S`;
  `L_S`-`L_S` pairs are coprime and dropped), **8 rows**, **6457 columns**,
  max row terms **6457**. For B=5 the same first-step stats hold: 4 pairs,
  8 rows, 6457 cols, max row terms 6457.
- Full B=4 attempt with `time_limit=5 s`: the single degree-32 Gaussian
  elimination step took **37.760 s**, added only 1 basis element (basis 5 -> 6,
  new LM degree 12), then returned `timeout=True, qdim=None`. Full B=5 direct
  was not run to keep total runtime <60 s; its first degree-32 step is the
  same 8 x 6457 shape (initial terms `[6457,6,6,6,6]`).
- Macaulay reference counts: in 4 variables, sym degree-8 homogeneous/affine
  monomials are `C(11,3)=165` / `C(12,4)=495` (S5~ uses 490 of 495 and its
  dense first step already has `maxcols=490` despite 2/66 rows). Direct
  degree-32 homogeneous/affine counts are `C(35,3)=6545` / `C(36,4)=58905`;
  the F4 first-step matrix is 8 x 6457 because the support sits in `[0,8]^4`.
  Dense Bezout degree products: sym `8*(B-3)^4` = 8 (B=4), 128 (B=5); direct
  `32*B^4` = 8192 (B=4), 20000 (B=5).

## Finite-size findings and limitations

- On this toy instance, symmetrization replaces a 4-variable system whose
  first F4 elimination step has 6457 columns / dense degree-32 S5 with a
  4-variable degree-<=8 dense equation (490 terms) plus low-degree remainder
  equations (degree 1 for B=4, 2 for B=5). Sym F4 then completes in ~0.12 s
  with quotient dimension equal to the distinct-subset count.
- This is a finite-size **constant-factor** representation/toy-F4 effect:
  `maxcols` is still 490 (dense in the 495 e-monomials), remainder support
  grows with B, and the comparison is not completed on the direct side because
  the toy sparse F4 cannot reduce the direct degree-32 first step in budget.
  No exponent in B/p/n is established, and no practical solver, relation
  collection, linear algebra, or prime-field `O(n^{1/3})` algorithm is claimed.
- Only the distinct-x branch is handled; repeated-x relations require
  multiplicity partitions and are excluded (confirmed by the repeated-only
  control). The curve family is the single T101 prime-field toy at one fixed
  target T=40; no production-scale or general-family claim.

## Audit note (`S5_SYMMETRIZED_F4_AUDIT.md`)

Targeted audit pass; build/algebra/witness/F4 counts/qdim/controls/scope sound.
Minor wording correction: direct first step has 8 rows spanning 6457 columns,
but only 4 rows dense (shifted S5 multiples); other 4 sparse L_S multiples.
Verified (no full 41s rerun): fixed T40 exact6561/mod101 6457, degree32,
per-var[8,8,8,8]; S5~490 terms e-degree8 weighted32, independent 495-point
interpolation identical, 60 fresh tuples+perms match direct; witness signed
sum (40,98), e=(74,52,72,31), B4/B5 remainders/brute/sym pass; F4 B4 qdim1
basis5 rows2 maxcols490; B5 qdim2 basis14 rows66 maxcols490; controls
unit=True; direct first step stats confirmed, timeout only between degree
steps. No solver/asymptotic/O(n^(1/3)) overclaim.
