# Reduced-arity `m=d-1` Semaev index calculus for `d=2..6`

**Files:** `EXT345_REDUCED_ARITY_OPTION.md` (this note),
`ext345_reduced_arity_toy.py`, `ext345_reduced_arity_output.txt` (script wall
time ~2.9–3.2 s; deterministic counts reproduced). **No existing repository
files were modified.** This is a **family-specific extension-field track**
study: it needs the proper subfield `F_q ⊂ F_{q^d}`, a factor base defined by
`x∈F_q`, and Frobenius-stable x-orbits. It makes **no prime-field ECDLP claim**
and no practical `O(n^{1/3})` attack claim on P-256/secp256k1/Curve25519.

---

## 1. Question and verdict

For generic `E: y² = x³ + Ax + B` over `F_{q^d}` with prime order
`n ≈ q^d` and factor base `x(P)∈F_q` (`B_x` x-orbits, `|F|=2B_x ≈ q`), a
relation `R=P_1+…+P_m` is the Semaev equation
`S_{m+1}(x_1,…,x_m,x_R)=0` in `F_{q^d}`, i.e. **`d` scalar `F_q` equations in
`m` scalar unknowns**. The reduced arity is **`m=d-1`** (overdetermined by
one), the Joux–Vitse suggestion also noted in Gorla–Massierer Remark 3.3.

**Verdict.**
1. `m=d-1` is exact and works end-to-end for `d=3,4,5` at `q=3,5`: all 14
   end-to-end toy DLP runs (12 for d=3,4,5 with `m=d-1` and `m=d`, plus 2
   `d=6,m=5` reference runs) recover and verify `α`, with 0 spurious solutions
   and 0 verification failures. The `d=6,m=5` reference reproduces the prior
   `M5_EXT6_TOY` / `M5_SYMMETRIZED` counts exactly.
2. **Yield/attempt cost:** `p ≈ (2B_x)^{d-1}/((d-1)! q^d)`. For full toy
   factor base `B_x=q` this is `p_{d-1}=2^{d-1}/((d-1)! q)`, so attempts for
   `q+1` relations are `≈((d-1)!/2^{d-1}) q²` (constants 1, 1.5, 1.5, 3.75
   for d=3,4,5,6). Whole-FB plain relation collection is `q²` for every
   `m=d-1`, and sparse Wiedemann LA is `q²`; hence plain total is `q²=n^{2/d}`
   for fixed `d` (conditional on a `q^{o(1)}` per-attempt solver). The
   double-large-prime balance gives `q^{2-2/d}` for balanced `m=d`, but for
   `m=d-1` the smooth-base/pool boundary is saturated at `B≈q` and the
   heuristic LP exponent is still `q²` (no `q^{2-2/d}` gain). So `m=d-1`
   trades a `1/q` yield factor for a smaller polynomial system and smaller
   per-attempt constants, not a better exponent than balanced `m=d` LP.
3. **Comparison with `m=d/2`/smaller arities:** `m<d-1` lowers the equation
   degree further but makes plain attempts `q^{d-m+1}` (`q³` or `q⁴` at
   d=5/6), and gives no competitive LP balance; `m=d-1` is the best
   reduced-arity plain choice. Balanced `m=d` has constant yield and `O(q)`
   attempts, but degree/representation doubles (at d=6: degree 16→32,
   symmetrized support 20,349→2,760,681, generic Froberg columns
   230,300→2.06×10⁹).
4. **Practical crossover:** lower `d=3,4,5` have much smaller systems/constants
   than `d=6` at the same `q` (symmetrized support 6/35/495/20,349; generic
   Froberg max columns 3/36/1,330/230,300; toy per-attempt solver 0.029/0.110/
   2.212/12.638 ms at q=5 for d=3/4/5/6 reduced). Thus there is a real
   finite-size constant advantage for lower `d`. But at the same group size
   `n=q^d`, the plain exponent `n^{2/d}` is best for `d=6` (`n^{1/3}`), then
   d=5 (`n^{2/5}`), d=4 (`n^{1/2}`), d=3 (`n^{2/3}`). `d=5,m=4` is the most
   promising lower-degree practical candidate: smallest same-n exponent penalty
   vs d=6 (`n^{1/15}`), 41× smaller sym support, 173× smaller Froberg estimate,
   and 5.7× faster per attempt at q=5; a finite-n window exists if the
   per-attempt constant ratio beats `n^{1/15}`. No practical fast solver was
   obtained, and BSGS beats every toy variant by orders of magnitude.
5. **Obstruction:** the implemented exact solvers enumerate the
   `S_{d-1}`-quotient tuple space `C(q+d-2,d-1) ≈ q^{d-1}/(d-1)!` per attempt
   (total `≈q^{d+1}/(d-1)!` over `q²` attempts), or use degree-`2^{d-2}`
   lower-degree resultant evaluation; `q=3,5` together take ~3 s, but this
   enumeration scaling is worse than BSGS. A practical `q^{o(1)}`-per-attempt
   elimination solver for the descended/symmetrized system was not built; d=5
   is the natural place to try next (generic Macaulay estimate ~1,330 columns,
   far below d=6's 230,300, but dense ~1330³ field ops/attempt is already
   enormous).

---

## 2. Standard literature vs original toy content

**Standard / literature ingredients (not new here):**
- Gaudry–Diem extension-field index calculus over `E(F_{q^d})`, factor base
  `x∈F_q`, Semaev summation polynomials, Weil descent, plain heuristic
  `q²=n^{2/d}` and double-large-prime heuristic `q^{2-2/d}=n^{(2-2/d)/d}`
  (Gaudry 2009; Diem 2011; Gaudry–Thomé–Thériault–Diem 2007; Joux–Vitse).
- Reduced arity `m=d-1` overdetermined decomposition (Joux–Vitse,
  EUROCRYPT 2012 / ePrint 2011/020; Gorla–Massierer 2014 Remark 3.3).
- Symmetrized summation polynomials in elementary symmetric variables
  `e_1..e_m` (Faugère–Huot–Joux–Renault–Vitse, EUROCRYPT 2014 /
  ePrint 2014/806): `S_{m+1}` is symmetric in the `m` summand x-coordinates,
  total e-degree `≤2^{m-1}`, support in the simplex
  `C(2^{m-1}+m,m)` instead of the box `(2^{m-1}+1)^m`.
- Generic F4/Groebner/resultant solving, sparse Wiedemann LA, BSGS baseline,
  double-large-prime variation (the double-LP algorithm itself was **not**
  implemented; only exponents are reported).

**Original to this toy only (implementation/measurement level):**
- Exact fixed-degree evaluators for `S_3,S_4,S_5,S_6` (Sylvester determinant
  with formal degrees 2/4/4/4, valid at repeated `x`, avoiding the trimmed
  resultant degree-drop issue identified in prior M5 work) and exact
  `S_m`-orbit solvers streaming multiset representatives of `x_i∈F_q`.
- Fixed generic prime-order curves for `(q,d)=(3,3),(3,4),(3,5),(5,3),(5,4),
  (5,5)` with `A,B` outside proper subfields, all `x∈F_q` valid (`B_x=q`),
  plus the fixed d=6 M5 curves.
- Same-curve/same-walk controlled `m=d-1` vs `m=d` runs at q=3,5, ordered-vs-
  orbit zero-set/stage validation, exact DLP verification and BSGS controls.
- Exact exponent/representation/Macaulay/Froberg and tuple/MITM cost tables
  across d=2..6 and `m=d-1`, `m=d`, `m=⌊d/2⌋`/`⌈d/2⌉`, `m=2`.
- No new asymptotic algorithm, no new fast solver, no new rejection
  certificate, and no prime-field transfer are claimed.

---

## 3. Exact cost/yield model and exponent tables

Let `B_x≈q/2` (`|F|≈q`) generally; toy curves have `B_x=q` (`|F|=2q`).
With `p_m≈(2B_x)^m/(m! q^d)` and `B_x+1` relations needed:

| d | m=d-1 | yield `p` (`B_x=q/2`, `|F|=q`) | attempts (`B_x=q/2`) | yield/attempts (`B_x=q`) | D=2^{m-1} | sym support | Froberg Dreg / maxcols |
|---:|---:|---|---|---|---:|---:|---|
| 2 | 1 | degenerate | — | degenerate | 1 | 2 | 1 / 1 |
| 3 | 2 | `q^{-1}/2` | `1 q²` | `p=2/(q)`, `att≈1 q²` | 2 | 6 | 2 / 3 |
| 4 | 3 | `q^{-1}/6` | `3 q²` | `p=2/(3q)`, `att≈1.5 q²` | 4 | 35 | 7 / 36 |
| 5 | 4 | `q^{-1}/24` | `12 q²` | `p=1/(3q)`, `att≈1.5 q²` | 8 | 495 | 18 / 1,330 |
| 6 | 5 | `q^{-1}/120` | `60 q²` | `p=4/(15q)`, `att≈3.75 q²` | 16 | 20,349 | 46 / 230,300 |

`d=2,m=1`: `S_2(x_1,x_R)=x_1-x_R`; a generic `x_R∈F_{q²}\F_q` has no
solution, and the naive `q^{-1}` yield counts only targets already in the
factor base (trivial 1-term relation). No d=2 DLP toy is therefore meaningful.
All constants above are heuristic random-sum/occupancy estimates; toy success
rates at q=3,5 are noisy because `B_x=q` is tiny.

**Heuristic exponents (in `q`; BSGS is `q^{d/2}`):**

| d | m | role | plain whole FB | plain subset-opt | LP balance | sym support | Froberg maxcols |
|---:|---:|---|---:|---:|---:|---:|---:|
| 3 | 2 | d-1 | 2 | 2 | 2 | 6 | 3 |
| 3 | 3 | balanced | 2 | 1.5 | `4/3` | 35 | 66 |
| 4 | 2 | d/2 | 3 | 3 | 3 | 6 | 3 |
| 4 | 3 | d-1 | 2 | 2 | 2 | 35 | 36 |
| 4 | 4 | balanced | 2 | 1.6 | `3/2` | 495 | 4,960 |
| 5 | 2 | floor d/2 | 4 | 4 | 4 | 6 | 3 |
| 5 | 3 | ceil d/2 | 3 | 3 | 3 | 35 | 28 |
| 5 | 4 | d-1 | 2 | 2 | 2 | 495 | 1,330 |
| 5 | 5 | balanced | 2 | `5/3` | `8/5` | 20,349 | 1,581,580 |
| 6 | 2 | low | 5 | 5 | 5 | 6 | 3 |
| 6 | 3 | half d/2 | 4 | 4 | 4 | 35 | 28 |
| 6 | 5 | d-1 | 2 | 2 | 2 | 20,349 | 230,300 |
| 6 | 6 | balanced | 2 | `12/7` | `5/3` | 2,760,681 | 2,063,130,048 |

Formulas used (all heuristic, conditional on a `q^{o(1)}` per-attempt solver
for the plain exponents): whole-FB plain `max(d-m+1,2)`; optimized subset-B
plain `max(d-a(m-1),2a)` with `a=min(1,d/(m+1))`, giving `2d/(d+1)` for
balanced `m=d`; double-LP balance `2(d-1)/m` capped at the plain/smooth-base
boundary (so `2-2/d` for balanced `m=d`, and `2` for `m=d-1`). For `m<d-1`,
the LP smooth base saturates at `B≈q` and the plain `q^{d-m+1}` dominates.
The LP column is the standard double-large-prime balance; single-LP balanced
exponents are slightly worse (`q^{2-2/(d+1/2)}`), and the reduced-arity LP
values are a boundary extrapolation, not a claimed improved attack.

**Same group-size `n=q^d` exponents (so smaller is better):**

| d | reduced m=d-1 plain/LP | balanced m=d plain whole | balanced m=d subset-opt plain | balanced m=d LP | BSGS |
|---:|---:|---:|---:|---:|---:|
| 3 | `n^{2/3}=0.6667` | `0.6667` | `0.5` | `n^{4/9}=0.4444` | `0.5` |
| 4 | `n^{1/2}=0.5` | `0.5` | `0.4` | `n^{3/8}=0.375` | `0.5` |
| 5 | `n^{2/5}=0.4` | `0.4` | `1/3` | `n^{8/25}=0.32` | `0.5` |
| 6 | `n^{1/3}=0.3333` | `0.3333` | `2/7≈0.2857` | `n^{5/18}=0.2778` | `0.5` |

So reduced `m=d-1` at d=3 is worse than BSGS even ideally, ties BSGS at d=4,
and is conditionally below BSGS at d=5/6 (`n^{0.4}`, `n^{1/3}`), but the
balanced double-LP `m=d` exponent is strictly better at every d. Smaller d
wins only on constants and finite-size crossovers, not asymptotically.

**Representation sizes (symmetrized vs direct; `D=2^{m-1}`):**

| d,m | D | direct box `(D+1)^m` / component | direct initial D columns | sym simplex `C(D+m,m)` / component | sym initial cols | sym Froberg Dreg / maxcols |
|---|---:|---:|---:|---:|---:|---:|
| 3,2 | 2 | 9 | 5 | 6 | 3 | 2 / 3 |
| 4,3 | 4 | 125 | 91 | 35 | 15 | 7 / 36 |
| 5,4 | 8 | 6,561 | 6,545 | 495 | 165 | 18 / 1,330 |
| 6,5 | 16 | 1,419,857 | 1,929,501 | 20,349 | 4,845 | 46 / 230,300 |
| 5,5 (bal) | 16 | 1,419,857 | 1,929,501 | 20,349 | 4,845 | 76 / 1,581,580 |
| 6,6 (bal) | 32 | 1,291,467,969 | 2,349,279,569 | 2,760,681 | 435,897 | 187 / 2,063,130,048 |

Symmetrization reduction for `m=d-1`: support factor 1.5×, 3.57×, 13.25×,
69.78× for d=3,4,5,6; initial columns factor 1.7×, 6.1×, 39.7×, 398.2×.
Generic Froberg estimates are size estimates, not measured F4 runs.

**Tuple-space / generic baselines for `m=d-1` (total over `q²` attempts):**
- Exact S_m-orbit enumeration: `C(q+d-2,d-1)≈q^{d-1}/(d-1)!` per attempt,
  total `≈q^{d+1}/(d-1)!`; ordered space `q^{d-1}` is `(d-1)!` larger.
  In group size n: exponents `4/3, 5/4, 6/5, 7/6` for d=3..6 (d=6 best).
- MITM split: table `q^{⌈(d-1)/2⌉}`, per-target `q^{⌊(d-1)/2⌋}`, total
  `q^{2+⌊(d-1)/2⌋}` (`q³,q³,q⁴,q⁴` for d=3..6), memory correspondingly.
- BSGS: `q^{d/2}` (`n^{1/2}`), below all exact enumeration/MITM baselines.
  None of the implemented index-calculus toy solvers beats BSGS.

---

## 4. Toy implementation, curves, and validation

`ext345_reduced_arity_toy.py` imports field/curve/point helpers from
`ext6_index_calculus_toy.py` and adds exact fixed-degree Semaev evaluators:
`S_3` quadratic, `S_4` explicit resultant quartic, `S_5=Res_z(S_4,S_3)`
(formal degrees 4 and 2), `S_6=Res_z(S_4,S_4)` (formal degrees 4 and 4).
The Sylvester determinant is padded to the formal degree, so repeated `x`
values do not trigger degree-drop specialization bugs. The orbit solver
streams `combinations_with_replacement(range(q),m)` (all multisets, including
repeated x), checks all scalar components of the `F_{q^d}` value for zero,
recovers signed point-sum witnesses, verifies them by exact point addition,
deduplicates relation keys, runs dense Gaussian elimination mod n, and solves
one target `Q=αG` as the extra α column (no separate individual-log descent).
The random walk uses known `(u,v)` coefficients so relation rows are linear in
the factor-base logs and α. The generic baseline BSGS runs on the same curve
and target.

**Fixed curves** (search tries/times are recorded constants from the offline
search, not rerun by this script; script wall time ~3 s excludes them):

| q | d | modpoly | A | B | n (prime) | B_x, |F| | recorded search |
|---:|---:|---|---:|---:|---:|---|---|
| 3 | 3 | [1,1,2,1] | 24 | 8 | 37 | 3, 6 | 37 tries, 0.001 s |
| 3 | 4 | [1,1,0,2,1] | 19 | 19 | 73 | 3, 6 | 143 tries, 0.016 s |
| 3 | 5 | [2,1,1,0,0,1] | 90 | 89 | 271 | 3, 6 | 4 tries, 0.002 s |
| 5 | 3 | [2,1,3,1] | 52 | 8 | 127 | 5, 10 | 313 tries, 0.077 s |
| 5 | 4 | [4,1,3,3,1] | 8 | 620 | 653 | 5, 10 | 778 tries, 1.644 s |
| 5 | 5 | [3,2,2,3,0,1] | 2816 | 1672 | 3109 | 5, 10 | 477 tries, 5.609 s |
| 3 | 6 | [1,0,2,2,0,1,1] | 250 | 669 | 757 | 3, 6 | fixed M5 curve, 0.084 s |
| 5 | 6 | [3,4,1,3,1,1,1] | 7903 | 12750 | 15619 | 5, 10 | fixed M5 curve, 23.043 s |

All `A,B` are checked not to lie in any maximal proper subfield; all `x∈F_q`
are valid factor-base x-values (no hidden factor-base filter). `F_{q^d}`
uses the prior toy's log/exp tables — `O(q^d)` memory, non-scalable, disclosed.

**Validation controls (all pass):**
- S_m permutation invariance 16/16 for every `(q,d,m)` tested.
- Reachable m-sums give zero (except tiny-sample skips), wrong `x_R` gives
  nonzero except genuine accidental algebraic zeros: q=3,d=4,m=3 7/8 and
  q=3,d=6,m=5 7/8 (all other tested rows 8/8; q=3 d=3 m=2 6/6).
- Ordered brute-force `q^m` enumeration vs orbit zero sets and component
  stage counts match on every target (3/3 targets for q=3, 2/2 for q=5;
  d=6 m=5 2/2). Orbit sizes sum to `q^m`.
- d=6,m=5 reference matches prior M5: q=3 `(attempts,relations,rel_attempts,
  ordered_sols,α)=(11,8,4,135,735)`; q=5 `(75,9,6,280,34)`, exact match.
- Every end-to-end run: `solved=True`, `verified=[α]G=Q and α=α_true=True`,
  `spurious=0`, `verif_fail=0`, `bsgs_ok=True`. Relation counts and α in the
  text below are deterministic for fixed seeds; millisecond timings vary.

---

## 5. End-to-end measurements at q=3,5

All runs use deterministic per-`(q,d)` seeds; `m=d-1` and `m=d` share the
same curve, target, and walk for each `(q,d)`. `att` is attempts; `rel_att`
attempts producing a relation; `sols/wit` ordered x-tuple solutions and
ordered signed witnesses; `ms/att` solver time; `LA` dense Gaussian mod n;
`BSGS` is on the same target `Q` (same single-target joint solve).

| q,d | m | role | n | cols (B_x+1) | att (rel/fail) | rel | sols / wit | ms/att | LA ms (mat,rank) | total s | α | BSGS adds, ms |
|---:|---:|---|---:|---:|---|---:|---|---:|---|---:|---:|---|
| 3,3 | 2 | d-1 | 37 | 4 | 10 (3/7) | 4 | 6 / 6 | 0.016 | 0.07 (4×4,4) | 0.000 | 23 | 10, 0.05 |
| 3,3 | 3 | bal | 37 | 4 | 3 (3/0) | 7 | 20 / 28 | 0.085 | 0.03 (7×4,4) | 0.000 | 23 | 10, 0.04 |
| 3,4 | 3 | d-1 | 73 | 4 | 11 (5/6) | 7 | 19 / 27 | 0.045 | 0.03 (7×4,4) | 0.001 | 3 | 9, 0.05 |
| 3,4 | 4 | bal | 73 | 4 | 4 (4/0) | 8 | 51 / 94 | 0.530 | 0.04 (8×4,4) | 0.002 | 3 | 9, 0.04 |
| 3,5 | 4 | d-1 | 271 | 4 | 28 (7/21) | 17 | 99 / 213 | 0.440 | 0.16 (17×4,4) | 0.013 | 63 | 20, 0.11 |
| 3,5 | 5 | bal | 271 | 4 | 10 (5/5) | 12 | 151 / 465 | 1.577 | 0.11 (12×4,4) | 0.016 | 63 | 20, 0.10 |
| 3,6 | 5 | d-1 | 757 | 4 | 11 (4/7) | 8 | 135 / 320 | 1.683 | 0.08 (8×4,4) | 0.019 | 735 | 54, 0.28 |
| 5,3 | 2 | d-1 | 127 | 6 | 16 (4/12) | 8 | 15 / 15 | 0.029 | 0.05 (8×6,6) | 0.001 | 74 | 18, 0.07 |
| 5,3 | 3 | bal | 127 | 6 | 8 (4/4) | 9 | 42 / 42 | 0.117 | 0.04 (9×6,6) | 0.001 | 74 | 18, 0.07 |
| 5,4 | 3 | d-1 | 653 | 6 | 63 (10/53) | 11 | 54 / 54 | 0.110 | 0.17 (11×6,6) | 0.008 | 598 | 49, 0.20 |
| 5,4 | 4 | bal | 653 | 6 | 21 (7/14) | 10 | 136 / 136 | 2.075 | 0.18 (10×6,6) | 0.044 | 598 | 49, 0.20 |
| 5,5 | 4 | d-1 | 3109 | 6 | 50 (8/42) | 16 | 119 / 198 | 2.212 | 0.29 (16×6,6) | 0.112 | 3048 | 110, 0.60 |
| 5,5 | 5 | bal | 3109 | 6 | 21 (5/16) | 6 | 235 / 235 | 9.823 | 0.06 (6×6,6) | 0.207 | 3048 | 110, 0.62 |
| 5,6 | 5 | d-1 | 15619 | 6 | 75 (6/69) | 9 | 280 / 280 | 12.638 | 0.13 (9×6,6) | 0.950 | 34 | 125, 1.00 |

Per-attempt orbit counts for reduced rows: d=3 `C(4,2)=6` (q=3) / `C(6,2)=15`
(q=5); d=4 `C(5,3)=10` / `C(7,3)=35`; d=5 `C(6,4)=15` / `C(8,4)=70`; d=6
`C(7,5)=21` / `C(9,5)=126`. Total orbit evaluations are `attempts × orbits`;
e.g. q=5,d=5,m=4: 50×70=3,500 vs ordered q^4=625/attempt (31,250 total);
q=5,d=6,m=5: 75×126=9,450 vs ordered 3125/attempt (234,375 total).
Average component-stage survivors per attempt match exact ordered counts and
reproduce the prior M5 d=6 rows (`q=3: 82.73,40.73,25.09,13.18,12.27,12.27`;
`q=5: 605.05,125.33,29.16,7.68,4.13,3.73` ordered; 21/126 orbits). Early
rejection is at most a constant factor `q/(q-1)`.

**Reduced vs balanced on the same curve/walk (output §5):** the balanced
solver has 2×–4× fewer relation attempts (e.g. q=5,d=5: 21 vs 50; q=5,d=4:
21 vs 63; q=5,d=3: 8 vs 16) because its yield is constant rather than
`O(1/q)`. But each reduced attempt evaluates fewer orbits and a much smaller
resultant/system: at q=5, per-attempt speedup of reduced over balanced is
4.04× (d=3), 18.84× (d=4), 4.44× (d=5); total toy time of balanced is 1.7×
(d=3), 5.8× (d=4), 1.85× (d=5) slower than reduced in these fixed walks
(small-sample attempt counts vary). At d=6 the balanced m=6 case was not
implemented per attempt (prior system/Macaulay obstruction); only m=5 ref is
shown. This confirms reduced arity trades lower per-attempt algebra for a
`1/q` yield penalty.

**BSGS caveat:** all toy BSGS baselines are 0.04–1.00 ms while toy
index-calculus runs are 0.001–0.95 s (e.g. q=5,d=4 reduced 8 ms vs BSGS
0.20 ms; q=5,d=5 reduced 112 ms vs BSGS 0.60 ms); BSGS is always far faster.
At q=5,d=6 the fixed seed gives `α=34`, so the BSGS hit is unusually cheap
(125 adds); typical α would still be milliseconds, not comparable to 0.95 s.
No toy speedup claim is made.

**Curve-search/preprocessing accounting:** the q=5,d=5 offline curve search
took 477 prime-curve trials ~5.61 s (recorded), q=5,d=6 fixed M5 search
~23.04 s; these are excluded from the ~3 s script wall time but would
dominate toy end-to-end preprocessing at q=5. Field log/exp tables use
`O(q^d)` memory (non-scalable toy representation); LA matrices are tiny
(`≤17×4` q=3, `≤16×6` q=5); dense Gaussian is `O(B_x³)` toy-only; scalable
relations would use sparse Wiedemann `O(q²)` time, `O(q)` memory.

---

## 6. Practical constraints, d=3/4/5 vs d=6, and obstructions

- **Degree/yield frontier:** for `m=d-1`, per-variable degree is
  `2^{d-2}` (`d=3..6: 2,4,8,16`; total degree `4,12,32,80`), one less
  power of two than balanced `m=d`. Descended direct systems have `m` vars,
  `d` equations; chain systems add auxiliary variables (prior d=6 chain:
  23 vars/24 quartic eqs, Macaulay D8 5.85M columns). Symmetrization cuts
  supports from boxes to simplices and is essential already at d=5/6.
- **Where smaller d wins:** at fixed q the d=3/4/5 systems are tiny/medium
  compared with d=6: e.g. d=5,m=4 sym support 495 vs d=6,m=5 20,349 (41×),
  Froberg maxcols 1,330 vs 230,300 (173×), degree 8 vs 16, orbit space q^4 vs
  q^5, and measured per-attempt cost at q=5 is 2.212 ms vs 12.638 ms (5.71×).
  d=4 is another 20× faster per attempt; d=3 another 3.8×. Thus for moderate
  field sizes where the solver constant dominates, d=3/4/5 can be much
  cheaper per relation than d=6.
- **Where d=6 wins:** at the same group size n, q_d=n^{1/d}; the reduced
  plain/LA cost is `S_d(q_d)·q_d²`, so the ratio of d=5 to d=6 is
  `(S_5/S_6)·n^{1/15}` (ignoring attempt-constant factor `0.4`). If the
  per-attempt constant ratio is `< n^{-1/15}`, d=5 beats d=6 at that n; for
  measured toy ratio `S_5/S_6≈0.18` (q=5) this crossover is astronomically
  large (`n ≈ 10^{14}–10^{17}` depending on attempt constants), while at
  q=3 the ratio is `0.26`. d=4 vs d=6 has penalty `n^{1/6}`, d=3 `n^{1/3}`;
  their huge constant advantages yield finite windows but d=5 is the closest
  asymptotic competitor of the three. Balanced m=d LP gives d=6 `n^{5/18}`
  vs d=5 `n^{8/25}` (and d=4/3 even larger), so if double-LP is available,
  d=6 is asymptotically preferred there too.
- **What is not achieved:** no specialized sparse F4/F5/resultant solver for
  the descended or symmetrized reduced-arity system was implemented/tested
  here; no `q^{o(1)}` per-attempt cost was measured; exact orbit truth-table
  enumeration is `Θ(q^{d-1}/(d-1)!)` per attempt and total `q^{d+1}/(d-1)!`,
  MITM is `q^{2+⌊(d-1)/2⌋}`, both above BSGS `q^{d/2}`. The d=6 prior F4
  attempt already timed out at q=5; d=5's smaller 1,330-column generic
  estimate is the natural first target for a future elimination-template
  experiment, but dense `1330³≈2.35×10⁹` field ops per attempt is not a
  practical solver at larger q. No new early-rejection certificate or
  double-large-prime implementation is claimed.

**Bottom line:** reduced arity `m=d-1` is a valid, smaller-system
overdetermined variant across d=3..6, exact in all q=3/5 toys with verified
DLPs, and gives a clear practical constant advantage for d=3/4/5 (especially
d=5,m=4) over d=6,m=5. It does not improve the asymptotic exponent over
balanced m=d with double large primes (`q²=n^{2/d}` plain/LA vs
`q^{2-2/d}` balanced LP), and the exact solvers remain enumeration-limited
and far slower than BSGS at the toy sizes. Family-specific to `F_{q^d}` with
subfield factor base; nothing transfers to prime-field ECDLP.

---

## 7. Files and reproducibility

- `ext345_reduced_arity_toy.py`: self-contained toy driver (imports only
  `ext6_index_calculus_toy.py`); deterministic count fixtures; ~3 s wall.
- `ext345_reduced_arity_output.txt`: captured stdout of the driver (UTF-8),
  including cost tables, curve/validation rows, all 14 end-to-end runs,
  d=6 reference match, reduced-vs-balanced comparisons, and crossover notes.
- `EXT345_REDUCED_ARITY_OPTION.md`: this note.
- No other files modified; no prime-field ECDLP or practical attack claim.

## Audit note (`EXT345_REDUCED_ARITY_AUDIT.md`)

Core computational/mathematical claims verify at toy scale: all 8 fixture
curves/prime orders/factor bases/exact solvers, 14/14 verified DLPs
(spurious0, verif_fail0), d6 M5 reference counts; exponent/support/Froberg
tables correct apart from doc errors. Rerun 2.87s direct/3.45s subprocess vs
captured 2.90s; deterministic counts match, timings vary 9-22% some rows.
Corrections:
- Joux-Vitse reduced-arity citation wrong: EUROCRYPT2012/ePrint2011/020 is
  F_{p^6} cover/decomposition; reduced arity is J.Cryptol2013/ePrint2010/157.
- ePrint2014/806 is Galbraith-Gebregiyorgis, not Faugere et al.; remove/fix.
- MD Bx=q yield/attempt constants wrong for d3,4 (and p d4,5): correct p
  2/q,4/(3q),2/(3q),4/(15q), attempts 0.5,0.75,1.5,3.75 q^2.
- Validation summary omits 4/4,7/7 rows; output "streaming O(1) memory"
  overstates implementation (orbit_sizes dict,caches,field tables).
- Timings single-run indicative; minor wording nits.
