# Tropical / Newton-polytope option for sparse Semaev bounded decomposition

**Files:** `tropical_semaev_toy.py`, `tropical_semaev_output.txt`, this note. Existing files were not modified. Toy runtime: **10.9 s** (dominated by the then-assumed S5 resultant (later corrected: true fixed-T S5 is full 9^4=6561 box) over T101; all polytope/hull work is exact integer arithmetic).

**Question:** can mixed-volume / Newton-polytope / tropical elimination, sparse resultants, or polyhedral homotopy solve the `m=3,4,5,6` bounded-decomposition Semaev systems cheaper than dense/generic Gröbner/F4, over `F_p` or the family-specific `F_{q^6}` descended setting?

**Verdict (negative for exponent, no practical solver):**

- Sparse Newton polytopes give real **constant-factor** savings over dense Bézout/Macaulay bounds (e.g. `f3` has only 13 terms in a 7-vertex/7-facet 3-polytope of normalized volume 28, not a full degree-4 simplex; chain square-subsystem mixed volumes improve dense Bézout by `2^{m-1}`/`2^{m-2}`).
- They do **not** change the exponent in `B`: the tight square-subsystem BKK bound is `2^{m-1} B^{m-1}` for both the chain and expanded Semaev system at large `B` (or `B^m` for direct systems at small `B`). At the cube-root parameters `B=n^{1/6}` this is `8 n^{1/2}` (`m=4`), `16 n^{2/3}` (`m=5`), `32 n^{5/6}` (`m=6`), already worse than generic MITM (`~B^{ceil(m/2)}`) and far above `n^{1/3}`.
- Polyhedral homotopy would have to track all `2^{m-1}B^{m-1}` complex/`p`-adic paths to find at most `B^m` grid candidates (usually zero or a few `F_p` solutions), then certify rational roots. Over `F_p` there is no cheap rational-root extraction or nonexistence certificate from the tropical count. Over `F_{q^6}` the best trivial square bound on the reduced descended system is the truth-table/grid `q^5`, already `n^{5/6}` for `m=5,d=6`, and `F4` already fails at `q=5`.
- No practical non-Bernstein `O(n^{1/3})` algorithm is claimed or obtained. Prime-field and extension-field conclusions are kept separate below.

---

## 1. Systems and Newton polytopes

For `E: y^2=x^3+a x+b`, the S3 relation is

```text
f3(A,B,C) = (A-B)^2 C^2 - 2((A+B)(AB+a)+2b) C + (AB-a)^2 - 4b(A+B).
```

**Prime-field S3 chain (fixed target `T`, factor-base `S`, `|S|=B`):**

```text
f3(x1,x2,s1), f3(s1,x3,s2), ..., f3(s_{m-3},x_{m-1},s_{m-2}), f3(s_{m-2},x_m,T)
plus L_S(x_i)=0, i=1..m,  L_S(X)=prod_{s in S}(X-s).
```

Variables: `2m-2` (`x1..xm`, `s1..s_{m-2}`); equations: `2m-1` (overdetermined by 1). Expanded direct form: `S_{m+1}(x1..xm,T)=0` plus `L_S(x_i)=0`, `m` variables, `m+1` equations.

### Exact `f3` polytope (computed, generic `a,b`)

Support has **13** monomials:
`(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,2,2),(1,0,0),(1,0,1),(1,1,0),(1,1,2),(1,2,1),(2,0,2),(2,1,1),(2,2,0)` in `(A,B,C)`.

- Newton polytope: **7 vertices, 7 facets**; normalized volume `3! Vol = 28` (Euclidean volume `14/3`); 14 lattice points in the hull, the only missing support point being the interior point `(1,1,1)`.
- Facets (`N·p <= d`): `(-1,-1,2)<=2`, `(-1,0,0)<=0`, `(-1,2,-1)<=2`, `(0,-1,0)<=0`, `(0,0,-1)<=0`, `(1,1,1)<=4`, `(2,-1,-1)<=2`.
- Coordinate widths are all 2 (`0..2`); `f3` is quadratic in each variable. The last chain equation `f3(s_{m-2},x_m,T)` has `T` fixed, so it has **5** terms in two variables (coordinate widths 2).

### Direct expanded Semaev polynomials (raw nested resultants, T101 `a=59,b=6,p=101`)

All computed at the nonzero target value `T=55` (the zero value `T=101≡0 mod 101` gives coefficient cancellations: `S4` drops from 125 to 88 terms).

| polynomial | support stats | Newton polytope stats |
|---|---|---|
| `S3` (m=2) | 13 terms | above: 7 vertices/facets, normalized volume 28 |
| `S4(x1,x2,x3,T)` symbolic | 439 terms in 4 variables, degree ≤4 each, total ≤12 | — |
| `S4(x1,x2,x3,55)` mod 101 (m=3 direct) | **125 terms = every monomial of the 5×5×5 box**, density 1 | full box `[0,4]^3`: 8 vertices, 6 facets, normalized volume `6·4^3=384`, 125 lattice points |
| `S5(x1..x4,55)` mod 101 (m=4 direct, CORRECTED) | **6488 mod-101 terms** (73 holes in full box; over Z exactly **6561=9^4** terms at T=55; T=0 exception 5961) | full box `[0,8]^4`: all 16 corners including `(8,8,8,8)`, 6561 monomials, density 1 over Z at T=40,55,65,32,6; mod-101 counts depend on T (T55 6488,T40 6457,T65 6477,T32 6513,T6 6472) |
| `S6(x1..x5,T)` (m=5 direct) | not constructed; known degree ≤16 per variable, total ≤80 | contained in box `[0,16]^5`; dense support upper bound `17^5=1,419,857`; expected coordinate width 16 (not independently hull-verified) |

The earlier `S5` support count 5157 (symbolic 5193) was actually the support of `S4(x1..x4)^2` from the old tropical resultant-variable bug, not S5; see TROPICAL_S5_CORRECTION.md. True fixed-T S5 is the full 9^4=6561 box over Z (mod101 T55 6488). The `S4` full-box result for direct m=3 remains valid; the old direct m=4 F4 probe (70 rows/5163 cols/13.85s) is invalid for true S5.

### Chain initial monomial support (computed, generic prime-field coefficients)

For `m≥3`, the first `m-2` chain equations have 13 terms each, the last has 5, and each `L_S(x_i)` has `B+1` terms (if `0∉S`; if `0∈S` the constant term of that `L_S` vanishes). Exact initial union size is

```text
union = m*B + 10*m - 17     (generic coefficients, 0 not in S).
```

| m | B | vars | eqs | sum terms (all eqs) | union monomials |
|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 4 | 5 | 27 | 19 |
| 3 | 3 | 4 | 5 | 30 | 22 |
| 3 | 4 | 4 | 5 | 33 | 25 |
| 4 | 2 | 6 | 7 | 43 | 31 |
| 4 | 3 | 6 | 7 | 47 | 35 |
| 4 | 4 | 6 | 7 | 51 | 39 |
| 5 | 2 | 8 | 9 | 59 | 43 |
| 5 | 3 | 8 | 9 | 64 | 48 |
| 5 | 4 | 8 | 9 | 69 | 53 |

So the initial sparse support is genuinely tiny (`O(mB)` monomials), but F4 fills in multiples/S-polynomials rapidly (measured below). The existing `m=4 B=2` chain F4 already uses 318 rows / max 179 columns; `m=5 B=2` 908 rows / 667 columns.

---

## 2. Exact mixed-volume (BKK) bounds vs dense Bézout/Macaulay

A square subsystem is obtained by dropping one of the `n+1` equations. Any common zero of the full overdetermined system is a zero of every square subsystem. All counts below are in the torus `(K*)^n`; roots with `x_i=0` or `s_i=0` need separate charts and only give lower-order boundary terms. Values are normalized mixed volumes (`MV(cube^n)=n!Vol`).

### Direct expanded system

- Drop the Semaev equation `S_{m+1}=0`: only `L_S(x_i)=0` remain; `MV = B^m` (the grid).
- Drop one factor-base equation `L_S(x_j)=0`: mixed volume with `m-1` coordinate segments of length `B` equals `B^{m-1}` times the width of the Newton polytope in coordinate `x_j`. For `m=3` the width is 4 (verified full box); for `m=4` width 8 (verified support min/max 0/8); for `m=5` expected width 16 from the known degree `2^{m-1}`. Thus `MV = 2^{m-1} B^{m-1}` (exact for m=3,4, expected exact for m=5).
- Best square-subsystem BKK bound: `min(B^m, 2^{m-1}B^{m-1})`. At `B=2,3,4` this is `B^m` for `m=4,5` (and for `m=3,B=2,3`); asymptotically for large `B` it is `2^{m-1}B^{m-1}`.
- Dense Bézout after dropping one `L`: `d_m B^{m-1}` with `d_3=12, d_4=32, d_5=80`, i.e. BKK saves a factor `3,4,5` respectively. Dropping the Semaev equation gives exactly `B^m` in both bounds.

### S3 chain

- Drop one `L_S(x_j)=0`: for fixed generic values of the other `m-1` `x` variables, the chain equations determine `m-1` variables successively by quadratics (the `m-2` intermediate `s`'s and the free `x_j`), giving `2^{m-1}` solutions per `(m-1)`-tuple; hence `MV = 2^{m-1} B^{m-1}`. (For `j=m`: `s1..s_{m-2}` quadratics, then the last equation is quadratic in `x_m`.)
- Drop a chain equation (`E_j`): all `x_i` are fixed to `B^m` choices and the remaining `m-2` chain equations are quadratic in the `m-2` `s` variables; `MV = 2^{m-2} B^m`.
- Best square-subsystem BKK bound for `B≥2` is `2^{m-1}B^{m-1}` (equal to `2^{m-2}B^m` at `B=2`).
- Dense Bézout for the same square subsystems: dropping `L` gives `4^{m-1}B^{m-1}` (BKK saves `2^{m-1}`); dropping a chain equation gives `4^{m-2}B^m` (BKK saves `2^{m-2}`).

### Table of exact bounds for tiny parameters

| m | B | direct grid `B^m` | direct drop-L | direct best | chain drop-L | chain drop-E | chain best | dense Bézout direct drop-L | dense chain drop-L | dense chain drop-E | MITM ref `B^{ceil(m/2)}` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 8 | 16 | **8** | 16 | 16 | **16** | 48 | 64 | 32 | 4 |
| 3 | 3 | 27 | 36 | **27** | 36 | 54 | **36** | 108 | 144 | 108 | 9 |
| 3 | 4 | 64 | 64 | **64** | 64 | 128 | **64** | 192 | 256 | 256 | 16 |
| 4 | 2 | 16 | 64 | **16** | 64 | 64 | **64** | 256 | 512 | 256 | 4 |
| 4 | 3 | 81 | 216 | **81** | 216 | 324 | **216** | 864 | 1728 | 1296 | 9 |
| 4 | 4 | 256 | 512 | **256** | 512 | 1024 | **512** | 2048 | 4096 | 4096 | 16 |
| 5 | 2 | 32 | 256 | **32** | 256 | 256 | **256** | 1280 | 4096 | 2048 | 8 |
| 5 | 3 | 243 | 1296 | **243** | 1296 | 1944 | **1296** | 6480 | 20736 | 15552 | 27 |
| 5 | 4 | 1024 | 4096 | **1024** | 4096 | 8192 | **4096** | 20480 | 65536 | 65536 | 64 |

At `B=n^{1/6}` (large-`B` branch):

| m | direct/chain tight BKK | MITM `~B^{ceil(m/2)}` | target |
|---:|---:|---:|---:|
| 3 | `4 B^2 = 4 n^{1/3}` | `B^2=n^{1/3}` | `n^{1/3}` (same exponent, no gain) |
| 4 | `8 B^3 = 8 n^{1/2}` | `B^2=n^{1/3}` | beat `n^{1/3}` |
| 5 | `16 B^4 = 16 n^{2/3}` | `B^3=n^{1/2}` | beat `n^{1/3}` |
| 6 | `32 B^5 = 32 n^{5/6}` | `2B^3=2n^{1/2}` | beat `n^{1/3}` |

The tight BKK path count is `B^{m-1}`; MITM is `B^{ceil(m/2)}`, so for `m≥4` **mixed-volume homotopy is worse than MITM by a positive power of `B`** and never approaches the `B^{2+o(1)}` relation-collection budget.

### Dense homogeneous / affine Macaulay columns (computed)

`hom(n,D)=C(n+D-1,D)` homogeneous degree-`D` columns in `n` variables; `aff(n,D)=C(n+D,D)` affine degree-`≤D` monomials.

| system | D | hom columns | affine columns |
|---|---:|---:|---:|
| chain m=3, n=4 | 4 / 8 / 12 | 35 / 165 / 455 | 70 / 495 / 1820 |
| chain m=4, n=6 | 4 / 8 / 12 | 126 / 1287 / 6188 | 210 / 3003 / 18564 |
| chain m=5, n=8 | 4 / 8 / 12 | 330 / 6435 / 50388 | 495 / 12870 / 125970 |
| direct m=3, n=3, d=12 | 12 / 14 / 24 | 91 / 120 / 325 | 455 / 680 / 2925 |
| direct m=4, n=4, d=32 (corrected) | 32 / 34 / 64 | 6545 / 7770 / 47905 | 58905 / 73815 / 814385 |
| direct m=5, n=5, d=80 | 80 / 82 / 160 | 1,929,501 / 2,123,555 / 29,051,001 | 32,801,517 / 36,949,857 / 958,683,033 |

Measured sparse F4 for comparison (from `F4_CHAIN_SCALING_TOY.md` / `SEMAEV_DIRECT_VS_CHAIN_TOY.md`):

- prime chain `m=4`: `B=2` 318 rows / 179 maxcols / 0.553 s complete; `B=3` 996 / 590 / 9.0 s; `B=4` timeout at 20 s with 901 maxcols.
- prime chain `m=5`: `B=2` 908 / 667 / 18.9 s complete; `B=3` timeout with 1205 maxcols.
- direct `m=3`: 125 support columns; `B=2/3/4` maxcols 125; direct `m=4,B=2`: old probe 5157/5163/13.85s INVALID (S4^2 bug); true S5 full box 6561 over Z (mod101 T55 6488); chain 0.609s toy.
- `maxcols` is accumulated over the degrees actually visited by sparse F4, not a single homogeneous degree; compare at D=4/D=8: `m=4,B=2` maxcols 179 vs dense 126/1287; `m=5,B=2` maxcols 667 vs dense 330/6435. Thus sparse elimination uses far fewer columns than the dense degree-8 Macaulay matrix, but still grows rapidly with `B` and `m`. The mixed-volume bound does not give an algorithm that attains it without path tracking/certification.

---

## 3. Tropical prevariety, regular subdivisions, sparse resultant, homotopy

**Tropical prevariety / regular subdivision.** For fixed Newton polytopes `Δ_i`, each weight vector induces a regular subdivision; mixed cells (Minkowski-sum cells of full dimension) count the BKK mixed volume, and polyhedral homotopy uses one start solution per mixed cell. The mixed-cell count for the drop-`L` chain square subsystem is exactly `2^{m-1}B^{m-1}`; the segment `L` polytopes subdivide uniformly into `B` unit pieces. The combinatorial mixed-cell data depend only on `m,B` (and whether `0∈S` shifts a segment), so they can be precomputed once for a family of targets. **Precomputation does not reduce the per-target path count**; it only saves preprocessing constants, and batching `K=B` targets multiplies the work by `B` (`~2^{m-1}B^m` paths total) versus a one-time MITM table.

**Tropical prevariety over `F_p`.** The natural valuation on `F_p` is trivial (`v(c)=0` for all `c≠0`), so tropicalization collapses to the origin and carries no finite-field root information. One must lift coefficients to a valued field (`Q_p`, Puiseux, or `W(F_p)[[t]]`). The lifted coefficients are not generic: the `f3` equations share one curve `(a,b)` and `T`, and `L_S` splits completely over `F_p` with specified roots. Consequently face systems can be degenerate/repeated (e.g. the `C^2`-leading face of `f3` is `(A-B)^2C^2`, singular along `A=B`; repeated-`x` and sign branches occur in the actual systems), and Bernstein nondegeneracy cannot be assumed for the specialized target. Even where nondegenerate, BKK counts roots over the algebraic closure of the lift, not `F_p`-rational roots.

**Sparse resultant.** For the direct square/overdetermined system, because `L_S` is monic with roots `S`,

```text
Res_x(S_{m+1}(x1..xm,T), L_S(x1),...,L_S(xm)) = prod_{(x1..xm) in S^m} S_{m+1}(x1..xm,T),
```

so its degree in `T` (before reducing modulo `T^p-T`) is `2^{m-1} B^m`: at `m=4` `8B^4=8n^{2/3}`, at `m=5` `16B^5=16n^{5/6}` when `B=n^{1/6}`. Eliminating the auxiliary chain variables `s_i,x_i` keeps the same zero set in `T` (with `s`-branch multiplicities), so its target degree has the same `B^m` growth. Sparse resultant / mixed-fiber-polytope algorithms must represent or evaluate this elimination object; its size scales with `B^m`, not `B^{o(1)}`, and constructing it is at least as expensive as the existing `B^m` grid evaluation in the worst case. Computing the resultant only at one `T` via tropical/Chow methods does not avoid the mixed-cell/geometric complexity.

**Polyhedral / Newton-polytope homotopy.** Track the `M = MV` paths of a square subsystem by coefficient homotopy. At the end, filter paths satisfying the dropped equation and lying in `F_p` (and lift to valid sign witnesses). Costs:

- at least `M` tracked paths; memory `O(M n)` field elements if paths are stored, time `O(M)` Newton/predictor steps times polynomial-evaluation cost (true direct S5 full 9^4=6561 over Z/mod101 counts; `S6` dense box `17^5`; chain equations are 13-term sparse);
- over `F_p`, numerical complex homotopy is unavailable; `p`-adic lifting needs enough precision to distinguish roots mod `p` and to certify them, and multiple/repeated roots require deflation/perturbation. This is not implemented here and no finite-field homotopy solver exists in the workspace.
- the number of actual `F_p` solutions is at most `B^m` (ordered x-tuples), and for a random reachable target is typically a tiny multiple of `1`, far below `M`; for an unreachable target the path tracking produces zero desired roots after paying for all `M` paths.

At tiny `B`, path counts (`M=16..512`) are small in absolute terms, so a carefully implemented family-specific homotopy could in principle have modest constants at `m=4,B=2..3`; however it would still have to beat measured sparse F4 (`0.55–9 s`) and certify finite-field roots, and the asymptotic path count is `B^{m-1}` (worse than MITM). No homotopy timing claim is made because it was not implemented.

---

## 4. Extension-field descended system (`m=5, d=6`, family-specific)

For `E/F_{q^6}` with factor base `x_i∈F_q`, writing `S_6(x1..x5,x_R)` in an `F_q` basis gives 6 scalar equations in 5 scalar variables (overdetermined by 1). Existing measured support/Macaulay data (`M5_EXT6_TOY.md`; not recomputed here):

- unreduced components: degree ≤16 per variable, total ≤80; dense upper bound `17^5=1,419,857` monomials per component, 6 components; degree-80 homogeneous Macaulay columns `C(84,4)=1,929,501`; affine `C(85,5)=32,801,517`;
- chain: 23 scalar variables, 24 degree-≤4 scalar equations, max 481 terms/component, sum 5101, union 1827 monomials; homogeneous Macaulay columns D=4: 14,950; D=8: 5,852,925; D=12: 548,354,040; balanced m=6 chain (30 vars) D=8: 38,608,020;
- reduced on `F_q^5` modulo `x_i^q-x_i`: 11 equations in 5 variables; q=3 component support 96–177 terms (sum 800), max total degree 10; q=5 support 2524–2604 per component (sum 15,373), max total degree 20. Sparse F4 q=3 solved in 15.06 s (qdim 45, maxcols 1101) vs truth table 0.007 s; q=5 timed out (>23 s, maxcols 13,308) vs truth table 0.144 s.

Newton-polytope assessment:

- The reduced direct system has 6 component equations with Newton polytopes inside the cube `[0,q-1]^5` (or reduced supports), plus 5 field equations `x_i^q-x_i` whose mixed volume alone is `q^5`. Dropping the 6 components leaves the exact grid `q^5` (243 at q=3, 3125 at q=5, 16,807 at q=7), which is already the truth-table cost and is far below the dense `q`-Macaulay/Bezout bounds. Tighter mixed volumes using the sparse component supports instead of all field equations were not computed; any such BKK/homotopy count would still count algebraic-closure roots rather than rational `F_q^5` points, and the trivial field-equation bound `q^5` is already `n^{5/6}` at `d=6,m=5`, worse than MITM `q^3=n^{1/2}` and far above `q^2=n^{1/3}`.
- The 23-variable/24-equation descended chain has sparse Newton supports (481 max terms out of degree-4 polynomials in active variables), but exact 23-dimensional mixed volumes/facet enumeration are not feasible in this toy and were not computed. A naive total-degree Bézout bound is `4^{23}≈7.0×10^13`, and Macaulay D=8 already has 5.85M columns; the sparse supports do not remove the overdetermined field-extension structure. Treating it as a generic sparse system over `F_q` loses the crucial fact that the 6 components are Frobenius-conjugate coordinate components of one `F_{q^6}` equation, and BKK counts algebraic-closure roots of a 23-variable system, almost all non-rational over `F_q`.
- Characteristic-`p`/Frobenius: `x_i^q-x_i` is separable (`derivative = -1`), so there is no purely inseparable field-equation defect, but `F_q`-rational root certification still requires solving over `F_q`; the extension-field problem is family-specific (requires the subfield `F_q⊂F_{q^6}`) and gives **no prime-field transfer**.

---

## 5. Nondegeneracy, finite fields, and root certification

1. **BKK is a geometric count, not an `F_p` root count.** A zero-dimensional system with mixed volume `M` over an algebraically closed field may have few or no `F_p` points; extracting `F_p` roots from a quotient algebra/resultant costs at least `Ω(M)` field operations in general, and proving nonexistence for a target requires an inconsistency certificate (the existing dense `Θ(B^m)`/Macaulay obstruction). Tracking all `M` complex/p-adic roots only to discard almost all of them is wasteful.
2. **Characteristic-`p` coefficient degeneration is real in this family.** At `T=101≡0 mod 101`, the computed `S4` support fell from 125 to 88 terms; `T` can be 0, and a factor base may contain `0` (toy row `S=[65,31,20,0]`), shifting the segment `L_S` from `[0,B]` to `[1,B]` and changing torus/boundary counts. Prime characteristic can also make coefficients vanish or lower degrees; BKK genericity/nondegeneracy statements over `Q` do not automatically hold after reduction mod `p`.
3. **Singular/special solutions.** Reachable targets produce multiple sign branches and repeated-`x` tuples (e.g. chain F4 `qdim` exceeds distinct-x counts; direct `m=3,B=4` has 13 ordered solutions vs 2 distinct subsets). Homotopy nondegeneracy/transversality and simple-root certification fail at such solutions without deflation; symmetrization removes ordered multiplicity only for distinct-`x` subsets and has dense remainder equations.
4. **What can be certified cheaply.** Any tuple found by a candidate solver can be verified directly in `F_p` (or `F_{q^6}`) by evaluating `f3`/`S_{m+1}` and checking the elliptic-curve signed sum; a found root is certifiable. A *nonexistence* result for an unreachable target is not certified by an empty/positive tropical count or by a failed homotopy path; it needs an exact algebraic certificate over `F_p`.

---

## 6. Concrete cost/scale summary

| regime | tightest listed Newton/BKK count | measured/known competing cost | verdict |
|---|---:|---|---|
| prime chain m=4, B=2 | 64 (square drop-L/E) | F4 complete 318×179, 0.553 s | BKK paths 64, but each over complex/p-adic; no solver implemented |
| prime chain m=4, B=3 | 216 | F4 complete 996×590, 9.0 s | B^3 scaling; MITM 9 |
| prime chain m=4, B=4 | 512 | F4 timeout, 901 cols partial | paths ~512; MITM 16 |
| prime chain m=5, B=2 | 256 | F4 complete 908×667, 18.9 s | paths 256; MITM 8 |
| prime chain m=5, B=3 | 1296 | F4 timeout, 1205 cols partial | paths 1296; MITM 27 |
| prime direct m=4, B=2 | 16 (grid) / 64 (drop-L) | INVALID (earlier F4 70 rows/maxcols 5163/13.85 s was from S4^2 bug, not S5) | grid 16; true S5 full box 9^4 over Z (T=55 mod101 6488) |
| prime direct m=4, large B | 8 B^3 = 8 n^{1/2} | MITM B^2=n^{1/3} | BKK worse than MITM |
| prime direct m=5, large B | 16 B^4 = 16 n^{2/3} | MITM B^3=n^{1/2} | worse |
| prime chain/direct m=6, large B | 32 B^5 = 32 n^{5/6} | MITM 2B^3=2n^{1/2} | worse |
| F_{q^6} m=5 reduced direct | q^5 (field equations) | q=5 truth 0.144 s; F4 >23 s / 13308 cols | q^5=n^{5/6}; no q^{o(1)} |
| F_{q^6} m=5 chain (23 vars) | exact 23D MV not computed | D=8 Macaulay 5.85M cols; F4 fails q=5 | no practical route |

**Family-specific vs prime-field:** the `F_{q^6}` descended/chain calculations rely on the subfield `F_q` factor base and Frobenius structure; they are a separate family-specific test and do not imply any prime-field improvement. The prime-field chain/direct analysis is uniform in `p` only through the exponents; coefficient/rationality/certification issues remain.

**Final assessment:** Newton polytopes and tropical counts are useful for explaining why these systems are smaller than dense Bézout/Macaulay predicts (constant factors and initial support `O(mB)`), but they do not provide a cheaper elimination/homotopy algorithm than sparse F4 at tiny `B`, do not certify `F_p` solutions, and do not improve the exponent. No `O(n^{1/3})` claim is made; the practical non-Bernstein prime-field objective remains unmet. To refute this negative conclusion one would need an exact `F_p` solver for this family with per-target cost `B^{o(1)}` (or strictly below MITM `B^{ceil(m/2)}`) that uses the Newton-polytope structure without tracking `Ω(2^{m-1}B^{m-1})` paths and certifies both roots and nonexistence.

## Audit note (`TROPICAL_SEMAEV_AUDIT.md`)

Verified f3 polytope/data, S4 terms, Macaulay/BKK tables, B=n^{1/6}; S5 data here are pre-correction: TROPICAL_S5_CORRECTION.md shows true fixed-T S5 is full 9^4=6561 box (T=0 5961), old 5157/5193 was S4^2
counts, ext6 data, 23-var chain not computed; toy rerun byte-identical except
12.35s internal vs 10.90s. Major corrections:
- Generic f3(s,x,T) for T!=0 has 9 terms, not 5; script's 5-term set is T=0
  specialization (C=0). Generic formulas: sum mB+14m-17, union mB+10m-14
  (note's mB+10m-17 and table values are T=0 counts). Still O(mB), no
  asymptotic effect.
- F_{q^6} mixed volume: x_i^q-x_i Newton segment [1,q] length q-1, so toric
  normalized mixed volume is (q-1)^5 not q^5. q^5 is affine grid/truth-table
  root count including zero coordinates. When all field equations retained,
  algebraic-closure x-roots automatically in F_q, so note's rationality
  objection overbroad.
- Negative exponent/no-practical-solver conclusion, no-O(n^(1/3)) claim, and
  prime-field vs F_{q^6} separation remain sound.

## S5 correction (`TROPICAL_S5_CORRECTION.md`)

Confirmed old tropical_semaev_toy bug: Res_U(S4_4var,F3(X4,55,U)) with S4_4var
independent of U returns exactly S4_4var^2, giving 5193 symbolic /5157 mod101
terms (deg6..24, per-var0..8, independent of T). Correct fixed-T S5 =
Res_V(Res_U(S3,S3),S3) has fully dense box support: exactly 6561=9^4 monomials
over Z at T=40,55,65,32,6; degree0..32, per-var0..8,width8, all16 corners.
Mod101 counts: T55 6488(73 holes), T40 6457(104), T65 6477, T32 6513, T6 6472
(last three match s5 output); all deg0..32 widths8 corners present. SymPy
s5_expr T40 not <1s (Res_V>30s); quick ~0.5s is exact 9^4 grid-evaluation/
interpolation.
Corrections to this note's earlier S5-dependent claims: replace S5 support/
degree row; remove 5157/5193 agreement; d4 24->32; BKK savings factor
3,3,5->3,4,5; direct dense drop-L m4 256/864/2048; Macaulay direct-m4
6545/7770/47905 hom, 58905/73815/814385 affine; direct-m4 F4 5163/13.85s is
S4^2-based (propagated bug) invalid for true S5; homotopy term count
5157->6561. BKK mixed volumes/exponents unchanged (8 B^3 m4 via width8);
negative verdict/no O(n^(1/3)) unchanged; direct-m4 constants slightly worse.
