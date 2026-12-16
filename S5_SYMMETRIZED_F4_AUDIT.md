# S5 Symmetrized F4 Audit (independent)

Audited: `S5_SYMMETRIZED_F4_OPTION.md`, `s5_symmetrized_f4_toy.py`,
`s5_symmetrized_f4_output.txt` (15 Dec 2026). Read-only audit; targeted/sample
checks only (no full 41 s rerun and no 37.76 s direct-step rerun). One new file
created: this audit. Cross-checked against the known fixed-`T` support counts
(`T=40`: exact full box `6561`, mod-101 `6457`) and the reported `490`-term
symmetrization.

## Bottom line

The core construction, algebra, witness arithmetic, F4 accounting, control
claims, and scope statements are sound. One **minor wording correction** is
needed: the direct first step has **8 rows spanning 6457 columns**, but only
**4 of the 8 rows are dense** (the four shifted multiples of `S5`); the other
four rows are sparse multiples of `L_S`. No material algebraic, count, or
scope error was found. The direct B=4 run was not re-timed here, but its
reported first-step structure and timeout mechanism are verified from the code
and recomputed stats.

## Verified

- **Fixed-T build:** Prefix execution (S4 + grid + e-interpolation, ~1.6–1.9 s)
  reproduced the output. `S4` has 439 terms; exact `T=40` S5 has **6561**
  nonzero integer terms (full `9^4` box), mod 101 has **6457** terms (104
  holes), max total degree **32**, per-variable max `[8,8,8,8]`. This exactly
  matches the known `S5` fixed-`T` support (`T=40`: 6561 exact / 6457 mod 101).
- **Grid evaluation / symmetry:** Independent SymPy numeric nested resultants
  at 8 sample x-tuples (random, witness, and permuted tuples) matched
  `eval_s5_mod` and `S5~(e(x))` exactly. All 24 permutations matched on 5
  random tuples.
- **e-interpolation:** The 495x495 system (`total e-degree <= 8`) has full
  rank 495. `sym_dict` has **490** terms, max ordinary e-degree **8**, max
  weighted degree **32** (`wt(e_i)=i`). An independent interpolation from a
  disjoint set of 495 x-tuples gave the **identical** 490-term polynomial; 60
  fresh random x-tuples matched direct S5. The ordinary degree bound 8 is
  consistent with per-x-variable degree <= 8 because every `e_i` is
  multilinear.
- **Witness / remainders:** Signed point sum of `[10,40,62,63]` with signs
  `[+1,+1,-1,-1]` is `(40,98)` on T101, so signed-sum x = 40. Witness
  elementary values are exactly `e=(74,52,72,31)`. B=4 remainders have terms
  `[2,2,2,2]`, max degree 1; B=5 has `[3,4,4,4]`, max degree 2. Witness and
  all brute distinct-subset solutions satisfy `S5~=0` and all four remainders:
  B=4 brute = 1 (`(10,40,62,63)`), B=5 brute = 2 (`(10,40,44,63)`,
  `(10,40,62,63)`). Every returned F4 basis polynomial vanishes at the brute
  e-values.
- **Sym F4 re-runs (exact match):** B=4: `qdim=1`, basis 5, rows 2, maxcols
  490, maxrowterms 490, `std=[(0,0,0,0)]`, step `(8,1,2,490,0,5)`, ~0.07–0.12 s.
  B=5: `qdim=2`, basis 14, rows 66, maxcols 490, maxrowterms 490,
  `std=[(0,0,0,0),(0,0,0,1)]`, identical five-step profile, ~0.10–0.12 s.
  Controls: repeated-only and unreachable both `unit=True`, basis 15, rows 50,
  maxcols 490, no timeout. Reachability independently confirmed: repeated-only
  `dist=False, multiset=True` with witness `((15,15,39,10),(+1,+1,+1,-1))`;
  unreachable `dist=False, multiset=False`.
- **Direct first-step stats:** Reconstructed for B=4 and B=5: initial LMs
  `(8,8,8,8)` and four pure `B`-powers; 4 pairs, **8 rows**, **6457 columns**,
  max row terms 6457; B=4 initial terms `[6457,5,5,5,5]`, B=5
  `[6457,6,6,6,6]`. `f4_solve` checks its time limit only at the top of the
  degree-step loop, before the elimination block, matching the reported
  timeout behavior after one 37.760 s step (`steps=[(32,4,8,6457,1,6)]`,
  basis 6, `timeout=True`, `qdim=None`).
- **Counts / scope:** Macaulay counts `C(11,3)=165`, `C(12,4)=495`,
  `C(35,3)=6545`, `C(36,4)=58905` and Bezout products `8*(B-3)^4 = 8,128` and
  `32*B^4 = 8192,20000` are arithmetically correct. The MD explicitly limits
  claims to finite-size constant-factor representation/F4 on one prime-field
  curve T101, fixed T=40, B=4–5, distinct-x branch; no solver, asymptotic,
  relation-collection, or `O(n^{1/3})` claim appears.

## Errors / corrections

1. **Minor wording (only issue found):** Change "8 dense rows" to "8 rows
   (4 dense shifted multiples of `S5`, 4 sparse multiples of `L_S`) spanning
   6457 columns, max row terms 6457." Affects `S5_SYMMETRIZED_F4_OPTION.md`
   lines 14 and 124 and the script print at lines 461–462 / output line 23.
   The reported `rows=8`, `cols=6457`, `maxrowterms=6457` are themselves
   correct. This does not affect any conclusion.

No errors found in the grid/Lagrange construction, Sylvester layout, e-basis
dimension, modular interpolation, witness/remainder equations, F4 stats, or
scope caveats.

## Summary

Targeted audit passes. The fixed-`T=40` build, 490-term symmetrized S5~,
witness/remainder checks, B=4/B=5 sym F4 results, controls, and direct
first-step accounting reproduce exactly and agree with the prior fixed-`T`
support and symmetrization findings. Repair only the "8 dense rows" wording.
The direct B=4 37.760 s full-step timing was not independently re-run (its
first-step matrix, timeout logic, and reported post-step state are verified);
the audit's own checks took ~4 s. No hidden solver/asymptotic/O(n^(1/3))
overclaim was found.
