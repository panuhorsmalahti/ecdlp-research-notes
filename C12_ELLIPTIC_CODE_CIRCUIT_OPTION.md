# C12-05 — Locating six-point circuits by shortening an elliptic evaluation code

**Date:** 16 Dec 2026  
**Files (new only; no existing file modified):**

- `C12_ELLIPTIC_CODE_CIRCUIT_OPTION.md` (this note)
- `c12_elliptic_code_circuit_toy.py`
- `c12_elliptic_code_circuit_output.txt`

**Reproduction (from `workspace`):**

```text
python c12_elliptic_code_circuit_toy.py > c12_elliptic_code_circuit_output.txt
```

Recorded run: Python 3.13.14 (Windows, pure standard library, no numpy), **total internal runtime 33.428 s**, exit code 0, **8451 assertions passed**. The script uses fixed seeds (`20261216` and derived seeds); all algebraic/combinatorial outputs are deterministic. Only wall-clock measurements vary between runs. **No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim is made.** All fields/systems are tiny exact diagnostics.

---

## 0. Bottom line

1. **The shortened code story is exact.** For a short-Weierstrass or toric ordinary prime-field curve over a prime field, with a basis of `L(6O)` evaluated at `3b` distinct points:
   - six distinct columns are dependent **iff** the six points sum to `O`, and all subsets of at most five distinct columns are independent;
   - shortening on any two columns `{i,j}` gives a 4-dimensional code `ev(L(6O - P_i - P_j))` (for distinct `P_i,P_j`), i.e. a degree-4 elliptic normal curve in `P^3`, cut out by exactly **two quadrics** (the Veronese `10 x (n-2)` matrix has rank 8, kernel dimension 2) for `n-2 >= 9`;
   - the two quadrics have squarefree quartic pencil discriminant (`105/105`, `276/276`, `105/105`, `276/276` shortenings for W5, W8, T5, T8), so the projected degree-4 curve is a smooth complete intersection of two quadrics.
2. **The quadrics expose four-column circuits via a secant pencil-parameter hash + rank test.**
   - For a secant line through shortened columns `a,b`, its unique pencil quadric parameter is `lambda_ab = [-Q_1(v_a+v_b) : Q_2(v_a+v_b)] in P^1`.
   - Opposite sides of a coplanar 4-set share the same parameter; for a true 4-column circuit the **three** pairings of its 4 columns each match and produce the same candidate 4-set (verified: every recovered 4-circuit gives 3 raw pair-pair candidates).
   - Equal parameters can also come from skew secants on the same smooth quadric (same ruling); the `4 x 4` rank test eliminates them. This is not cosmetic: W5 generic rejected `55/55` candidates with rank 4, W5 overlap-two rejected `55/85`, and the E2 stress fixture rejected `1050/1575`. In the four main planted fixtures every candidate happened to be a true circuit (`0` rejected).
3. **Aggregate all-shortening results are exact and complete (no planted-pair shortcut).**

   | fixture | `n` | `r` | zero-sum 6-sets | shortenings | quadrics `(rank 8, kdim 2)` | smooth pencils | pair keys | candidate 4-sets | rank tests | hits | `fp/fn` | unshorten fail | recovered |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | W5 | 15 | 13159 | 1 | 105 | 105/105 | 105/105 | 8190 | 15 | 15 | 15 | 0/0 | 0/15 | 1/1 exact |
   | W8 | 24 | 240047 | 1 | 276 | 276/276 | 276/276 | 63756 | 15 | 15 | 15 | 0/0 | 0/15 | 1/1 exact |
   | T5 | 15 | 12071 | 1 | 105 | 105/105 | 105/105 | 8190 | 15 | 15 | 15 | 0/0 | 0/15 | 1/1 exact |
   | T8 | 24 | 117731 | 2 | 276 | 276/276 | 276/276 | 63756 | 30 | 30 | 30 | 0/0 | 0/30 | 2/2 exact |

   All hits have shortened `4 x 4` rank 3 and original `6 x 6` rank 5. Every zero-sum 6-set is exposed by exactly **15** shortening pairs (all `C(6,2)` pairs inside the six-set), and the other shortenings expose none.
4. **Controls.** Equal-size random `4 x (n-2)` matrices have **Veronese kernel dimension 0** on all shortenings (no two-quadric pencil). Exact `C(n-2,4)` scans find scattered dependent 4-subsets (`5` for W5, `10` for W8) requiring `75,075` / `2,018,940` rank tests, with planted variants finding every planted 4-circuit (`105/105`, `276/276`) plus accidental ones. Generic zero-free elliptic fixtures give **0 hits** (W5 `55` candidate rank tests all rejected; W8/T8 zero candidate 4-sets). Toric/Weierstrass models, projective point at infinity, duplicate points, basis degeneracies, negation pairs, two-torsion points, an unrelated curve (E2, `j` distinct, 35 zero-sum sets, 525 hits recovered exactly), and a cross-model failure control are all reported below.
5. **Cost verdict: STOP at this ceiling.**
   - Setup (shortened columns + quadrics) already costs `Theta(b^3)` (`C(n,2)(n-2) = 1365` for `b=5`, `6072` for `b=8`, exactly `3 * C(n,3)`), even with quadrics shared from the full degree-6 curve.
   - The quadrics pair-key detector costs `C(n,2) * C(n-2,2) = Theta(b^4)` pair keys (`8190` for `b=5`, `63756` for `b=8`), which is `18.0x` / `31.5x` the direct 3-subset enumeration count `C(n,3) = 455 / 2024`, and `1.50x` / `1.68x` the direct pair-sum 3SUM iteration count `C(C(n,2),2) = 5460 / 37950`.
   - Direct 3-subset enumeration (0.4 ms / 1.5 ms on these fixtures) is a `Theta(b^3)` algorithm and beats both shortening and pair-sum 3SUM at toy scale; even a hypothetical `O(n)` scan per shortening would cost `Theta(b^3)`, not `N = b^2`.
   - Shared quadrics (9-degree-6 quadrics once, per-pair polar solve) do reduce the quadrics term from `Theta(b^3)` to `Theta(b^2)` asymptotically and reproduce the same 2-dimensional quadrics on `276/276` W8 and `276/276` T8 shortenings, but the shortened-column evaluations remain `Theta(b^3)` and the pair-key detector remains `Theta(b^4)`. No sharing/aggregate test was found that beats direct enumeration or approaches `N^{1+o(1)} = b^{2+o(1)} = r^{1/3+o(1)}`.
   - One-target budget `N^{1+o(1)} = b^{2+o(1)}`: **not reached and no route to it found.** This is a second exact route to one labeled relation at best, not an ECDLP improvement.

---

## 1. Mathematical setup

Let `E` be an elliptic curve over `F_p` with origin `O`, and let `r` be the prime order of the working subgroup, `b = ceil(r^{1/6})`, `n = 3b`, `N = b^2`. Write `L(dO)` for rational functions on `E` with only a pole at `O` of order at most `d`. By Riemann–Roch, `dim L(6O) = 6`.

### 1.1 Bases of `L(6O)`

- **Short Weierstrass** `E: y^2 = x^3 + a x + b`, `O = infinity`:
  ```
  B_W = (1, x, y, x^2, x y, x^3)
  ```
  with pole orders `(0, 2, 3, 4, 5, 6)` at `O`. Alternative basis `(1, x, y, x^2, x y, y^2)` differs by the invertible transition `y^2 = x^3 + a x + b` (rank 6; verified on W5, W8).
- **Toric cubic model** in `(G_m)^2`:
  ```
  x + y + 1/(x y) = c,   homogenised  F = X^2 Y + X Y^2 + Z^3 - c X Y Z = 0 in P^2
  ```
  smooth for `c^3 != 27 mod p`, genus 1, with three rational flexes at infinity `P_X=[1:0:0]`, `P_Y=[0:1:0]`, `O=[1:-1:0]` (origin). Affine chart `Z=1`, `x=X/Z`, `y=Y/Z`, `u=xy`. Using
  ```
  div(u) = P_X + P_Y - 2O,   div(x) = 2P_Y - P_X - O,
  ```
  the six functions
  ```
  B_T = (1, u, u^2, u^3, x u, x u^2)
  ```
  are regular away from `O` and have pole orders `(0, 2, 4, 6, 3, 5)` at `O`; they are independent modulo the cubic relation and span the 6-dimensional space `L(6O)`. They also span the 10-dimensional space of degree-6 homogeneous forms vanishing to order at least 6 at `P_X` and `P_Y` (10 monomials in `x,y`; rank 6 on 12 points, verified).
  The toric model has **forced rational 3-torsion** (`P_X,P_Y` are flexes, so `3|#E(F_p)`); our toric fixtures therefore have `#E = 3r` with prime `r` and points are drawn from the prime-order subgroup `<G>` of order `r`. Consequently `p ≈ 3r` in the toric fixtures (recorded explicitly); exponents are unchanged.

### 1.2 Six-column dependence equals divisor sum zero

Let `P_1,...,P_n` be distinct points and let `v(P) = (f_1(P),...,f_6(P))` be the column of a basis `f_1,...,f_6` of `L(6O)`. For a 6-subset `S={P_{i_1},...,P_{i_6}}`:

- The six columns are dependent iff there is a nonzero `f in L(6O)` vanishing at all six points.
- Such an `f` has divisor `P_{i_1}+...+P_{i_6} - 6O` (degree 0; no other poles/zeros), i.e. `sum P_i ~ 6O`.
- Abel–Jacobi on `E` gives `sum P_i ~ 6O` **iff** `P_{i_1}+...+P_{i_6}=O` in the group law.
- For any `k <= 5` distinct columns, `dim L(6O - sum_{i in S} P_i) = 6-k` (degree `6-k >= 1`), so the evaluation map has rank `k`: all subsets of at most 5 columns are independent and six is the minimal circuit size.

At `O` itself, affine functions have poles and cannot be evaluated numerically. Homogenising the complete linear system `|6O|` gives the projective column `(0,0,0,0,0,1)` for Weierstrass and `(0,0,0,-1,0,0)` for the toric basis; with this column the same equivalence holds for six projective points including `O` (verified exhaustively on W5+O and T5+O, including shortenings whose removed pair contains `O`). The naive affine formula is undefined at `O`, and the code uses the projective column only in this control.

### 1.3 Shortening on two columns and the degree-four curve

Fix distinct columns `i,j` and let `K_{ij}` be a `4 x 6` basis of coefficient vectors orthogonal to `v(P_i), v(P_j)` (kernel of the `2 x 6` matrix with those two columns as rows). The shortened code
```
C_{ij} = { c in C : c_i = c_j = 0 } with coordinates i,j deleted
       = ev_{others}(L(6O - P_i - P_j)),   dim = 4
```
is generated by `G_{ij} = K_{ij} G_rest`, a `4 x (n-2)` matrix of rank 4 (verified `gen_rank_hist={4: all}` in every main fixture). Geometrically, `|6O - P_i - P_j|` is a degree-4 line bundle on `E`; it is very ample and embeds `E` as a degree-4 elliptic normal curve `C_{ij} subset P^3`, cut out by exactly **two independent quadrics**. For `m = n-2 >= 9` sample points, the Veronese matrix of all 10 quadratic monomials in 4 coordinates has rank 8 and kernel dimension 2; the two kernel vectors are the quadrics `Q_1, Q_2`. The pencil discriminant `det(A_1 + t A_2)` is a squarefree quartic for every shortening of W5/W8/T5/T8, confirming a smooth complete intersection of two quadrics.

In the shortened code, four remaining columns `{a,b,c,d}` are dependent iff there exists a nonzero `f in L(6O - P_i - P_j)` vanishing at those four points, i.e. iff
```
P_i + P_j + P_a + P_b + P_c + P_d = O.
```
Thus each zero-sum 6-set yields exactly `C(6,2) = 15` shortening pairs `{i,j}` whose shortened code has the complementary 4-set as a 4-column circuit.

### 1.4 Quadrics + rank test: the pair-key lemma

For a shortened code with columns `v_1,...,v_m in F_p^4` on `C = Q_1 ∩ Q_2`, and any pair `{a,b}`:

- Both quadrics vanish at `v_a` and `v_b`; on the line `L_{ab} = P(v_a,v_b)`, each restriction `Q_s|_{L_{ab}}` is a binary quadratic with those two roots, so the two restrictions are proportional. Equivalently, there is a unique pencil member `Q_1 + lambda Q_2` containing `L_{ab}`.
- Evaluating at the third line point `w = v_a + v_b` gives `Q_s(w) = 2 B_s(v_a,v_b)` where `B_s` is the polar form; not both `Q_1(w), Q_2(w)` can vanish (otherwise both quadrics would contain `L_{ab} subset C`, impossible). Define
  ```
  lambda_ab = [-Q_1(w) : Q_2(w)] in P^1  (represented as -Q_1(w)/Q_2(w), or infinity if Q_2(w)=0).
  ```
- **Soundness/completeness.** Suppose four distinct columns `v_a,v_b,v_c,v_d` are coplanar (hyperplane `H`). Opposite sides `L_{ab}` and `L_{cd}` meet at a point `X in H`. If their pencil parameters differed, `X` would lie in the base locus `Q_{lambda_ab} ∩ Q_{lambda_cd} = C`; but `H ∩ C` is exactly the degree-4 divisor of those four points, and no three sample columns are collinear (three columns in the shortened code are always independent because `l(6O-P_i-P_j-D_3)=1`, so rank `4-1=3`). Hence `X notin C`, so `lambda_ab = lambda_cd`. The same holds for the other two pairings `(ac,bd)` and `(ad,bc)`. Conversely, equal parameters mean the two secant lines lie on the same pencil quadric; the `4 x 4` rank test accepts exactly when the lines intersect (opposite rulings / singular pencil member) rather than being skew (same ruling), so accepted candidates are exactly dependent 4-subsets.
- **Algorithm per shortening:** hash all `C(m,2)` pairs by `lambda_ab`; for each bucket with at least two pairs, form candidate 4-sets from disjoint pairs; run the exact `4 x 4` rank test on each unique candidate; unshorten each accepted 4-set by adding back the removed pair `{i,j}` and verify the original `6 x 6` rank is 5 and the group sum is `O`.
- **Aggregate across shortenings:** scan all `C(n,2)` pairs `(i,j)`, collect the union of unshortened 6-sets, verify against exhaustive ground truth. No knowledge of the planted pair is used.

---

## 2. Curves and bases (verified in script)

All curves are ordinary over prime fields (`t = p+1-#E != 0`, `|t| <= 2 sqrt(p)`), `r` is prime, and `b = ceil(r^(1/6))` is checked for every row.

| name | model | field | curve | `#E` | `r` | trace `t` | `b` | `j` | generator `G` |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| W2 | Weierstrass | `F_23` | `y^2=x^3+x+4` | 29 | 29 | -5 | 2 | 11 | `(0,2)` |
| W3 | Weierstrass | `F_401` | `y^2=x^3+3x+8` | 421 | 421 | -19 | 3 | 196 | `(0,106)` |
| W4 | Weierstrass | `F_2503` | `y^2=x^3+2x+5` | 2521 | 2521 | -17 | 4 | 850 | `(1,2160)` |
| W5 | Weierstrass | `F_13001` | `y^2=x^3+x+3` | 13159 | 13159 | -157 | 5 | 11871 | `(1,6373)` |
| W8 | Weierstrass | `F_240007` | `y^2=x^3+x+8` | 240047 | 240047 | -39 | 8 | 215068 | `(0,172338)` |
| T3 | toric | `F_227` | `X^2Y+XY^2+Z^3-16XYZ=0` | 249=3·83 | 83 | -21 | 3 | — | `(1,127,182)` |
| T4 | toric | `F_2207` | `X^2Y+XY^2+Z^3-14XYZ=0` | 2217=3·739 | 739 | -9 | 4 | — | `(1,1377,353)` |
| T5 | toric | `F_36011` | `X^2Y+XY^2+Z^3-12XYZ=0` | 36213=3·12071 | 12071 | -201 | 5 | — | `(1,1438,23623)` |
| T8 | toric | `F_352907` | `X^2Y+XY^2+Z^3-26XYZ=0` | 353193=3·117731 | 117731 | -285 | 8 | — | `(1,39380,173294)` |

Verified: `p,r` prime; nonsingular model; point count equals `#E`; `t != 0` ordinary; Hasse bound; `rG=O` (and `G != O`); group-law associativity/commutativity/inverse checks on powers of `G`; toric flexes `3 P_X = 3 P_Y = O` and `P_X + P_Y = O`. For W5/W8 `L(6O)` standard basis and alternative basis `(1,x,y,x^2,xy,y^2)` both have rank 6 and span the same 6-dimensional space; for T5/T8 the toric basis spans the 10-monomial regular space (rank 6). Toric special values: `B_T(P_X)=(1,0,0,0,-1,0)`, `B_T(P_Y)=(1,0,0,0,0,0)`, `B_T(O)=(0,0,0,-1,0,0)`.

---

## 3. Exact equivalence on exhaustive subsets

Ground truth for a fixture with labels `k_1,...,k_n in Z_r` (points `P_i = k_i G` in the order-`r` subgroup) is `sum_{i in S} k_i ≡ 0 (mod r)`. For each of the `C(n,6)` 6-subsets the script computes the exact `6 x 6` rank (division-free elimination) and compares `rank < 6` with the label sum. All entries below have **0 mismatches**.

| fixture | `n` | `C(n,6)` | zero-sum = `rank<6` | mismatches | small-subset independence `k=1..5` (total / bad) | time (s) |
|---|---:|---:|---:|---:|---|---:|
| W2 (b=2) | 6 | 1 | 1 | 0 | k≤4: 6,15,20,15 / 0 | 0.000 |
| W3 (b=3) | 9 | 84 | 1 | 0 | 9,36,84,126,126 / 0 | 0.001 |
| W4 (b=4) | 12 | 924 | 1 | 0 | 12,66,220,495,792 / 0 | 0.011 |
| W5 (b=5) | 15 | 5005 | 1 | 0 | 15,105,455,1365,3003 / 0 | 0.061 |
| W8 (b=8) | 24 | 134596 | 1 | 0 | 24,276,2024,10626,42504 / 0 | 1.616 |
| T3 (b=3) | 9 | 84 | 1 | 0 | 9,36,84,126,126 / 0 | 0.001 |
| T4 (b=4) | 12 | 924 | 1 | 0 | 12,66,220,495,792 / 0 | 0.012 |
| T5 (b=5) | 15 | 5005 | 1 | 0 | 15,105,455,1365,3003 / 0 | 0.058 |
| T8 (b=8) | 24 | 134596 | 2 | 0 | 24,276,2024,10626,42504 / 0 | 1.871 |

Notes: W5 planted zero sum `(0,2,4,11,12,13)`, W8 `(3,4,5,17,18,22)`, T5 `(2,3,5,6,13,14)`, T8 has two zero sums `(2,6,12,15,17,20)` and `(3,4,5,17,18,22)` (one accidental; `C(24,6)/r = 1.143`). Expected zero-sum counts `C(3b,6)/r`: W5 `0.380`, W8 `0.561`, T5 `0.415`, T8 `1.143`. Smaller controls `b=2,3` also show the quadrics limitation: for `b=2` (`m=n-2=4`) the `10 x 4` Veronese matrix has rank at most 4 (kernel dimension at least 6), and for `b=3` (`m=7`) rank at most 7 (kernel dimension at least 3), so too few sample columns cannot single out the curve's two quadrics; the full-pencil shortening test is first feasible at `b=4` (`m=10 >= 9`). The script does not run the pair-key detector on `b=2,3` for this reason; their exhaustive equivalence and small-subset independence checks are still exact (table above).

### 3.1 Point at infinity / projective-column control

`n=15` projective points including `O` (label 0) and a planted six-set containing `O`:

- **W5+O** (`O` at position 8): exhaustive 5005 subsets, zero-sum=1, `rank<6`=1, mismatches=0; all 105 shortenings dim 4, Veronese kdim 2 (`105/105`), pair keys 8190, hits 15, truth 15, `fp=fn=0`, recovered exact; the 5 hit shortenings involving `O` are `(0,8),(2,8),(6,8),(8,10),(8,11)`.
- **T5+O** (`O` at position 13): same counts; hit shortenings involving `O`: `(1,13),(2,13),(9,13),(10,13),(13,14)`.
- For the general Weierstrass curve `E: y^2 = x^3 - x` over `F_17` (`#E=16`, `t=2` ordinary, full rational 2-torsion), 12 distinct projective points including `O` and all three 2-torsion points (`y=0` columns): exhaustive 6-subsets 924, zero-sum=56, `rank<6`=56, mismatches=0. `rank(O,T1,T2,T3)=4` in the original 6-dim code (independent 4-set, as required); the six-set `(0,1,2,3,4,5)=O+T1+T2+T3+P+(-P)` sums to `O` and has rank 5.

---

## 4. All-shortening aggregate experiment (b=5,8; Weierstrass and toric)

For every one of the `C(n,2)` pairs `(i,j)`, the script constructs `K_{ij}`, shortened columns, quadrics, checks the quartic pencil discriminant, hashes all pair secants, rank-tests unique candidate 4-sets, unshortens every accepted hit and checks `rank 6x6 = 5` and group sum zero.

| quantity | W5 | W8 | T5 | T8 |
|---|---:|---:|---:|---:|
| `n=3b`, `r`, `p` | 15, 13159, 13001 | 24, 240047, 240007 | 15, 12071, 36011 | 24, 117731, 352907 |
| shortenings `C(n,2)` | 105 | 276 | 105 | 276 |
| shortened dim / generator rank | 4:105 / 4:105 | 4:276 / 4:276 | 4:105 / 4:105 | 4:276 / 4:276 |
| Veronese kernel dim (rank 10−kdim) | kdim 2 (rank 8):105 | 2 (8):276 | 2 (8):105 | 2 (8):276 |
| smooth squarefree quartic pencils | 105/105 | 276/276 | 105/105 | 276/276 |
| total pair keys `C(n,2)C(n-2,2)` | 8190 | 63756 | 8190 | 63756 |
| pair-key buckets with `>=2` pairs | 51 | 45 | 45 | 102 |
| unique candidate 4-sets | 15 | 15 | 15 | 30 |
| raw pair-pair candidates (`3` per accepted hit) | 45 | 45 | 45 | 90 |
| candidate rank tests | 15 | 15 | 15 | 30 |
| candidate `4x4` rank histogram | `{3:15}` | `{3:15}` | `{3:15}` | `{3:30}` |
| accepted hits / rejected candidates | 15 / 0 | 15 / 0 | 15 / 0 | 30 / 0 |
| hit `4x4` rank / original `6x6` rank | 3 / 5 (15) | 3 / 5 (15) | 3 / 5 (15) | 3 / 5 (30) |
| ground-truth shortened hits | 15 | 15 | 15 | 30 |
| `fp / fn` | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| unshortening checks / failures | 15 / 0 | 15 / 0 | 15 / 0 | 30 / 0 |
| shortenings with hits | 15 | 15 | 15 | 30 |
| hit distribution (hits per shortening) | `{1:15}` | `{1:15}` | `{1:15}` | `{1:30}` |
| recovered zero-sum 6-sets (exact truth) | 1 / 1 | 1 / 1 | 1 / 1 | 2 / 2 |
| anomalies | 0 | 0 | 0 | 0 |

For **W5** the 15 hit shortenings are exactly the 15 pairs inside `(0,2,4,11,12,13)`: `(0,2),(0,4),(0,11),(0,12),(0,13),(2,4),(2,11),(2,12),(2,13),(4,11),(4,12),(4,13),(11,12),(11,13),(12,13)`; each exposes the complementary 4-set, and unshortening recovers `(0,2,4,11,12,13)` 15 times. For **T8** both zero-sum 6-sets are recovered, each by its 15 shortening pairs (`30` hit shortenings, `30` hits). This is the demanded aggregate test across shortenings; the planted pair is not privileged.

### 4.1 Additional aggregate fixtures (W5, `r=13159`, `n=15`)

| fixture | zero-sum 6-sets | shortenings | pair keys | buckets≥2 | unique candidates | rank tests | candidate ranks | hits | rejected | shortenings with hits | hit distribution | recovered exact |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---|
| two disjoint planted 6-sets | 2 | 105 | 8190 | 114 | 30 | 30 | `{3:30}` | 30 | 0 | 30 | `{1:30}` | 2/2 |
| two planted 6-sets sharing pair `(0,12)` | 2 | 105 | 8190 | 145 | 85 | 85 | `{3:30,4:55}` | 30 | 55 | 29 | `{1:28,2:1}` | 2/2 |
| negation pair `P,-P` in planted 6-set | 1 | 105 | 8190 | 51 | 15 | 15 | `{3:15}` | 15 | 0 | 15 | `{1:15}` | 1/1 |
| generic zero-free W5 | 0 | 105 | 8190 | 67 | 55 | 55 | `{4:55}` | 0 | 55 | 0 | `{}` | 0/0 |
| generic zero-free W8 | 0 | 276 | 63756 | 6 | 0 | 0 | `{}` | 0 | 0 | 0 | `{}` | 0/0 |
| generic zero-free T8 | 0 | 276 | 63756 | 12 | 0 | 0 | `{}` | 0 | 0 | 0 | `{}` | 0/0 |

- **Overlap fixture:** shared pair labels `(1065,4540)` at positions `(0,12)`; the two zero-sum sets are `(0,1,3,7,12,13)` and `(0,4,8,10,12,14)`. Shortening `(0,12)` exposes **both** 4-circuits in one shortening (2 hits), and 55 skew candidates in the same shortening are rejected by rank 4.
- **Generic W5** exhaustive check: all 5005 six-subsets have rank 6 (`zero=dep=mism=0`); **generic W8**: all 134596 six-subsets have rank 6; **generic T8**: label enumeration finds zero zero-sum 6-sets and 2000 randomly sampled 6-subsets all have rank 6. The zero hits despite nonempty pair-key buckets show both the absence of relations and that accepted hits are not a hash-collision artifact.
- **Negation-pair fixture:** `P` and `-P` at positions `0,9` (labels `6844,6315`); columns are distinct: `column(P)=[1,3721,4986,12777,479,11561]`, `column(-P)=[1,3721,8015,12777,12522,11561]` (even coordinates equal, `y/xy` opposite). The six-set `(0,1,3,5,9,11)` sums to `O`; all 15 shortenings recover it. No 2-column dependence occurs despite `P+(-P)=O`.

### 4.2 Unrelated curve E2 (same prime field `F_13001`, different curve/j)

`E2: y^2 = x^3 + 2x - 3` over `F_13001` has `j=2754 != j(W5)=11871`. Fifteen distinct affine points were sampled from small `x` (one rational 2-torsion point plus seven sign-pairs); exhaustive truth is computed by actual `E2` group sums (not labels). This structured fixture has **35** zero-sum 6-sets (choose 3 of the 7 sign-pairs) and is a strong multi-hit stress case:

- exhaustive 6-subsets 5005, zero-sum=35, `rank<6`=35, mismatches=0 (0.105 s);
- all 105 shortenings: dim 4, `gen_rank=4`, Veronese kdim 2 (105/105);
- pair keys 8190, buckets≥2 1331, unique candidates 1575, raw pair-pair candidates 2675;
- rank tests 1575: `4x4` rank 3 for 525 (accepted), rank 4 for 1050 (rejected);
- hits 525 = 35 × 15, truth 525, `fp=fn=0`, hit `4x4` rank 3 / `6x6` rank 5 all 525, unshorten 525/0 fail;
- shortenings with hits 91 = `C(14,2)` (pairs among the 14 non-2-torsion points), hit distribution `{5:84, 15:7}` (sign-pair shortenings expose 15 relations each; cross-pair shortenings expose 5 each), recovered 35/35 exact.

**Cross-model failure control.** Evaluating the toric T5 basis `(1,u,u^2,u^3,xu,xu^2)` (`u=xy`) at W5's 15 affine points gives a rank-6 matrix (`6 x 15`) but these functions are not a basis of `L(6O)` for W5. Exhaustive 6-subset check: W5 has 1 zero-sum 6-set, but its cross-code rank is 6 (`rank<6=0`), so `mismatches=1`; all 105 shortenings have Veronese kernel dimension **1** (rank 9, not a two-quadric pencil), detector hits 0. Thus both the curve law and the `L(6O)` linear system matter; the result is not an artifact of six monomial coordinates.

---

## 5. Equal-size random matrix controls

For every shortening pair `(i,j)` (same count as the elliptic run), generate a fresh uniform random `4 x (n-2)` matrix over `F_p` (fixed seed). Count Veronese kernel dimension and exact dependent 4-subsets by scanning all `C(n-2,4)` subsets.

| control | field `p` | shortenings × 4-subsets | Veronese kernel dims | dep 4-subsets | distribution | expected total | rank tests | time (s) |
|---|---:|---|---|---:|---|---:|---:|---:|
| W5 random, unplanted | 13001 | 105 × 715 | `{0:105}` | 5 | `{0:101,1:3,2:1}` | 5.775 | 75,075 | 0.334 |
| W8 random, unplanted | 240007 | 276 × 7315 | `{0:276}` | 10 | `{0:266,1:10}` | 8.412 | 2,018,940 | 10.059 |
| W5 random, one planted 4-circuit each | 13001 | 105 × 715 | `{0:105}` | 109 = 105 planted + 4 accidental | `{1:101,2:4}` | accidental 5.767 | 75,075 | 0.293 |
| W8 random, one planted 4-circuit each | 240007 | 276 × 7315 | `{0:276}` | 289 = 276 planted + 13 accidental | `{1:263,2:13}` | accidental 8.411 | 2,018,940 | 10.593 |

- Planted dependent 4-circuits are found `105/105` (W5) and `276/276` (W8) by the exhaustive rank scan; accidental counts are consistent with the exact dependence probability `1 - prod_{t=0}^3 (1 - p^{t-4})` (fixed-seed sample; W8 planted accidental 13 vs mean 8.41 is a ~1.6 sd draw).
- **Key contrast:** random matrices have **no 2-dimensional quadric pencil** (`kdim=0` on every shortening), so the quadrics/pair-key detector is inapplicable and locating their dependent 4-subsets requires `C(n-2,4)` rank tests per shortening, `C(n,2)C(n-2,4) = 75,075` / `2,018,940` total (`Theta(b^6)` = `O(r)`), versus `15` / `30` candidate rank tests in the elliptic code (`Theta(b^4)` pair keys + tiny candidate tests). The elliptic curve structure buys a detector for 4-circuits, not a sub-`b^3` relation collector.

---

## 6. Degeneracy, collision, basis, infinity and model controls

All on W5 (`p=13001`, `r=13159`, `n=15`) unless stated.

| control | result |
|---|---|
| **Alternative basis** `(1,x,y,x^2,xy,y^2)` (replace `x^3` via `y^2=x^3+ax+b`) | exhaustive 5005: zero=1, dep=1, mismatches=0; all-shortenings hits=15, recovered exact, same hit sets as standard basis |
| **Random `GL_6(F_p)` row-mix** of generator | exhaustive mismatches=0; all-shortenings hits=15, truth 15, `fp=fn=0`, candidate 4-sets 15, same hit sets as standard |
| **Incomplete basis** (drop `x^3`, 5 rows) | 5005 subsets all have rank `<6` (`rank<6=5005`); zero-sum=1; mismatches=5004 → six-column equivalence fails as expected without full `L(6O)` |
| **Non-`L(6O)` function** (replace `x^3` by `x^4`, pole order 8) | exhaustive 5005: zero-sum=1, `rank<6=0`, mismatches=1; directed: zero-sum & dependent=0, zero-sum & independent=1, nonzero-sum & dependent=0 |
| **Duplicate point** (positions 0,1 identical) | columns equal=True; 715 subsets contain both duplicates, all 715 have rank `<6`; exhaustive mismatches=715 (equivalence requires distinct points). Shortening duplicate pair `(0,1)`: removed-column rank=1 (not 2), shortened dim=5 (not 4), Veronese kernel dim=5 (quadrics of a degree-5 curve in `P^4`, not 2). Shortening distinct pair `(2,3)` still retains two identical columns: `kdim=2`, but exact `4x4` scan over `C(13,4)=715` finds 55 dependent 4-sets, all 55 containing both duplicates, with group-sum truth 0 (55 spurious); pair-key method is undefined on the duplicate secant `w=2v` because both quadrics vanish there |
| **2-torsion / infinity** `E: y^2=x^3-x` over `F_17` (`#E=16`, `t=2`, full rational 2-torsion) | 12 projective points incl. `O` and all three 2-torsion `y=0` columns: exhaustive 924, zero-sum=56, `rank<6`=56, mismatches=0; `rank(O,T1,T2,T3)=4` independent in original code; six-set `O+T1+T2+T3+P+(-P)` has rank 5 and sums `O` |
| **Unrelated curve E2** `y^2=x^3+2x-3` over `F_13001`, `j=2754 != 11871` | 35 zero-sum 6-sets, exhaustive mismatches=0, all 105 shortenings kdim=2; 1575 candidates → 525 hits (rank 3), 1050 rejected (rank 4), recovered 35/35 exact, `fp=fn=0` (see §4.2) |
| **Cross-model** toric T5 basis at W5 points (not `L(6O)` for W5) | `rank G=6`; exhaustive mismatches=1 (W5 zero-sum 6-set has cross-code rank 6); all 105 shortenings Veronese kdim=1 (rank 9, no two-quadric pencil); hits 0 |

The last row also corrects a subtle trap: evaluating the standard short-Weierstrass basis `(1,x,y,x^2,xy,x^3)` at points of a *different* short-Weierstrass curve produces the same row space as that curve's own `L(6O)` code (because `y^2=x^3+a_2x+b_2` merely changes the row basis), so it is **not** an unrelated-code test; the toric cross-model basis and E2's own code are the valid controls.

---

## 7. Cost accounting and ceiling

### 7.1 Measured stage times (recorded run; seconds)

Core all-shortening runs (smoothness check included; each stage includes Python overhead; timings vary between runs):

| fixture | shorten cols | quadrics | smooth | pair keys | rank tests | unshorten | total |
|---|---:|---:|---:|---:|---:|---:|---:|
| W5 | 0.0075 | 0.0120 | 0.0175 | 0.0422 | 0.0005 | 0.0008 | 0.0805 |
| W8 | 0.0330 | 0.0610 | 0.0444 | 0.3457 | 0.0011 | 0.0010 | 0.4863 |
| T5 | 0.0069 | 0.0123 | 0.0160 | 0.0405 | 0.0004 | 0.0008 | 0.0770 |
| T8 | 0.0336 | 0.0652 | 0.0455 | 0.3533 | 0.0014 | 0.0020 | 0.5011 |

Breakdown of the 33.428 s total: random-matrix controls ≈ 21.3 s (dominated by the two W8 exact `C(22,4)` scans of 2,018,940 rank tests each, ~10.1 + 10.6 s), exhaustive 6-subset diagnostics (W8/T8/generic W8) ≈ 5.2 s, deterministic fixture generation/E2 sums ≈ 1 s, all-shortening main runs ≈ 1.15 s, all controls/baselines/shared-quadrics checks the remainder. The deterministic mathematical outputs do not depend on timings.

### 7.2 Exact combinatorial counts

`n=3b`, `N=b^2`, `r ≈ b^6` (toric `p ≈ 3r`; Weierstrass `p ≈ r`). Fields in the toys are 5–19 bits (`p=23..352907`, `T3` at 227, `W2` at 23); all arithmetic is exact `F_p` arithmetic, reported in field operations / element counts, with wall times as measured on these small fields.

| `b` | `n` | `b^2=N` | `b^3` | `b^4` | `b^6` | `C(n,2)` | `C(n,3)` | `C(n,6)` | setup triples `C(n,2)(n-2)` | pair keys `C(n,2)C(n-2,2)` | random brute ranks `C(n,2)C(n-2,4)` | direct pair-sum iters `C(C(n,2),2)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 15 | 25 | 125 | 625 | 15625 | 105 | 455 | 5005 | 1365 | 8190 | 75075 | 5460 |
| 8 | 24 | 64 | 512 | 4096 | 262144 | 276 | 2024 | 134596 | 6072 | 63756 | 2018940 | 37950 |

Expected number of zero-sum 6-sets in one `3b`-point trial: `mu = C(3b,6)/r ≈ (3b)^6/(720 r) = 1.0125 b^6/r`; for `r ≈ b^6`, `mu ≈ 1.01`, one-trial success probability `1 - exp(-mu) ≈ 0.64` (W5 `mu=0.380`, W8 `0.561`, T5 `0.415`, T8 `1.143`). A retry loop for a relation charges `~1/(1-e^{-mu})` trials, a constant factor, not a new exponent.

**Per-relocation cost model (field operations, no free preprocessing):**

1. **Public setup / bases:** choose parameters and prime-order subgroup (offline search here; in-script verification includes point counts, primality, Hasse, group axioms, basis evaluation on `3b` points). Basis matrix `G` is `6 x n`; evaluate basis on `3b` points: `O(n)` field ops + `3b` scalar multiplications to form `P_i=k_iG` (not free; charged in a full implementation). In the toy, generator construction/point evaluation is ~0.001–0.03 s.
2. **Shortening construction per pair `(i,j)`:** kernel `K_{ij}` of the `2 x 6` row system is `O(1)`; evaluating `K_{ij}G_rest` is `4*6*(n-2)=24(n-2)` mults; across all `C(n,2)` pairs `~12 n^3 = O(b^3)` (`C(n,2)(n-2) = 3 C(n,3)` = `1365` / `6072` column-pair evaluations at `b=5,8`, each 4×6).
3. **Direct quadrics per pair:** build Veronese `10 x (n-2)` (`10(n-2)` mults) and solve `m x 10` for kernel dim 2 (`O(10^2 m)` ops) ⇒ `O(n)` per pair, `O(b^3)` total (`2` quadrics per shortening, `105/276` shortenings × 2 = `210/552` quadrics).
4. **Quadrics pair-key detector per pair:** `C(n-2,2)` pair keys, each one projective `P^1` hash (2 quadratic evaluations and one inversion). Across all pairs `C(n,2)C(n-2,2) = Theta(n^4) = Theta(b^4)` (`8190` / `63756`; exact ratio to direct triples `18.0x` / `31.5x`; ratio to direct pair-sum 3SUM iterations `1.50x` / `1.68x`).
5. **Candidate rank tests:** unique candidate 4-sets only; `15` / `30` in main fixtures, `55` in W5 generic (all rejected), `85` in overlap (30 accepted, 55 rejected), `1575` in E2 (525 accepted, 1050 rejected). Worst-case hash-collision growth if many pairs shared a parameter is bounded by buckets, but for these curves parameters distribute over `P^1(F_p)` and measured candidates are tiny (`O(hits + b^4/p)` heuristic). Exact dependency verification of hits is the `4 x 4` rank test plus unshortening checks (`6 x 6` rank, group sum).
6. **Unshortening:** per hit, map shortened indices to original, add removed pair, check `rank=5` and group sum `O`; `15` / `30` main checks, `525` E2, all pass; `O(1)` per hit.
7. **Memory / live storage:** processing one shortening at a time keeps peak live storage at `O(n)` columns + `O(n)` Veronese + `O(n^2)` pair-key buckets (`C(n-2,2) <= 231` pair entries at `b=8`) + candidate map; no `O(b^4)` all-pair-key storage is used. If one stored all pair keys across all shortenings it would be `O(b^4)` entries (not done). Direct 3-subset table is `O(C(n,3)) = O(b^3)` entries (`455` / `2024` triples in toy); direct pair-sum 3SUM stores `O(b^2)` pairs (`105` / `276`); random brute force uses `O(b^2)` columns per shortening and `O(C(n-2,4))` rank scans per shortening, `O(b^6)` total work. Peak live bits scale as (element count) × `log2(p)` bits; toy fields are ≤19 bits; for 256-bit `p` multiply field-op counts by `M(p)` bit ops and element counts by `p` bits. No memory traffic profiling, no big-integer bit-operation counts, and no implementation beyond Python big-int arithmetic are claimed.
8. **Rejected samples / validation:** every fixture samples distinct nonzero labels in `Z_r` (or distinct projective points in controls), checks point count/primality/ordinary/Hasse/group laws, checks `rG=O`, and rejects duplicate/zero labels during generation; no logarithm labels, auxiliary power tables or distinguished points are used. The target/descent phase is not implemented (the direction asks only for a circuit locator / one labeled relation); a full ECDLP relation would still need target descent and linear algebra, charged separately and not claimed.

### 7.3 Sharing and aggregate-test attempt

- **Basis sharing:** `K_{ij}` from `{v_i,v_j}` is already `O(1)` per pair; cannot avoid `C(n,2)` such kernels, `O(b^2)` total.
- **Quadrics sharing (tested, works):** the full degree-6 curve in `P^5` has `21` quadratic monomials and `I_C(2)` dimension `9` (kernel of `21 x n` Veronese matrix; built once in `0.0006 s`). For each pair `{i,j}`, the quadrics of the projected degree-4 curve are the pullbacks in `I_C(2)` whose symmetric `6 x 6` matrices annihilate `v_i` and `v_j` (12 linear conditions on 9 coefficients; kernel dimension 2), then pulled back through `K_{ij}` (`B = R^T A R` using a right inverse `R` of `K_{ij}`). This reproduces the direct two-quadric span on **276/276** W8 and **276/276** T8 shortenings (`bad=kk_bad=0`), asymptotically reducing quadrics construction from `O(n)` per pair (`O(b^3)` total) to `O(1)` per pair (`O(b^2)` total). At toy scale the extra linear algebra constants make it slower in Python (`W8 direct shorten+quadrics 0.0905 s vs shared 0.1772 s`; `T8 0.0927 s vs 0.1766 s`), and even with this sharing the shortened-column evaluations remain `Theta(b^3)` and the pair-key detector remains `Theta(b^4)`. It does not change the leading cost.
- **Can a linear scan per shortening beat `b^3`?** No: even a hypothetical `O(n)` post-quadrics scan across `C(n,2)` shortenings costs `C(n,2)*(n-2) = 3 C(n,3) = Theta(b^3)` (`1365/6072`), the same order as direct 3-subset enumeration (`455/2024`) with a 3× larger constant; it would still be `r^{1/2+o(1)}`, not `N = b^2 = r^{1/3+o(1)}`. Our natural quadrics detector is `O(n^2)` per shortening (`Theta(b^4)`), worse.
- **Can sharing/aggregate reach near-linear `N^{1+o(1)} = b^{2+o(1)}`?** Only by avoiding scanning all `(shortening, column)` or `(shortening, pair-of-columns)` pairs, e.g. an `O(1)`-per-pair global invariant deciding whether `{i,j}` lies in some zero-sum six-set. No such invariant or sharing was found; the quadrics pencil depends on `(i,j)`, the `lambda` keys require `C(n-2,2)` secant pairs per shortening, and generic/no-solution fixtures show pair-key buckets alone are not rare but only rank-3 hits after unshortening are genuine. **Stop here absent sharing (per direction 05 stopping rule).**

### 7.4 Direct baselines on the same fixtures

| baseline | W5 (`n=15`, `r=13159`) | W8 (`n=24`, `r=240047`) | complexity |
|---|---|---|---|
| direct 3-subset hashing | 455 triples stored/looked up, 26 raw matches, 1 six-set recovered, 0.0004 s | 2024 triples stored/looked up, 21 raw matches, 1 six-set recovered, 0.0015 s | time `Theta(C(n,3)) = Theta(b^3)`, memory `Theta(b^3)` |
| direct pair-sum 3SUM | 105 pairs stored, 5460 pair-pair iterations, 57 raw matches, 1 recovered, 0.0013 s | 276 pairs stored, 37950 iterations, 45 raw matches, 1 recovered, 0.0092 s | time `Theta(C(C(n,2),2)) = Theta(b^4)`, memory `Theta(b^2)` |
| direct 6-subset scan | 5005 iterations, 1 recovered, 0.0033 s | 134596 iterations, 1 recovered, 0.0892 s | time `Theta(C(n,6)) = Theta(b^6) = O(r)` |
| elliptic shortened all-shortenings detector | 105 shortenings, 8190 pair keys, 15 candidate rank tests, 15 hits, total core 0.0805 s (smooth incl.; 0.0630 s without smooth) | 276 shortenings, 63756 pair keys, 15 candidate rank tests, 15 hits, total core 0.4863 s (0.4419 s without smooth) | setup `Theta(b^3)`, pair keys `Theta(b^4)`, candidate test tail; memory `Theta(b^2)` per shortening |
| BSGS / Pollard rho reference (not implemented as relation collector) | `r^{1/2} ≈ 115` group ops; `b^3=125` | `r^{1/2} ≈ 490` group ops; `b^3=512` | `Theta(r^{1/2}) = Theta(b^3)`; rho memory `O(1)`, BSGS `O(r^{1/2})` |

The all-shortening quadrics detector is **not** faster than direct 3-subset enumeration at either `b=5` or `b=8` (it does 18–31× more hash/pair objects and already more setup evaluations than direct triples); it is comparable in exponent to direct pair-sum 3SUM (`Theta(b^4)`) and is asymptotically worse than direct triples (`Theta(b^3)`) and rho (`Theta(b^3)`). Random-matrix brute scanning is `Theta(b^6)`, worse.

### 7.5 Exact toy vs asymptotic (explicit separation)

- **Exact toy statements (proved by exhaustive computation inside the script):** all rank statements, the equivalence on `C(n,6)` subsets for the listed fixtures, the quadrics kernel dimension 2 and smoothness `105/105`, `276/276`, `105/105`, `276/276`, the pair-key soundness/completeness on these fixtures (`fp=fn=0`), unshortening rank 5 and group sums zero for all hits, response of all controls, and the combinatorial counts in §7.2. These are finite exact facts over tiny fields, not asymptotic theorems.
- **Asymptotic interpretation (not proved beyond the elementary counting here):** for `n=3b`, `b=ceil(r^{1/6})`, the number of shortenings is `C(3b,2)=Theta(b^2)`, setup is `Theta(b^3)` field ops, the quadrics pair-key test is `Theta(b^4)` pair keys (assuming candidate rank tests stay small; even worst-case rank tests are bounded by buckets), and the memory per shortening is `O(b^2)`. Direct 3-subset hashing is `Theta(b^3)` expected time / `Theta(b^3)` memory; direct pair-sum 3SUM is `Theta(b^4)` / `Theta(b^2)`; direct 6-subset enumeration is `Theta(b^6)` = `O(r)`. None reaches `N^{1+o(1)} = b^{2+o(1)} = r^{1/3+o(1)}`. Shared quadrics reduce only the quadrics subterm to `O(b^2)`.
- **No practical/ECDLP claim:** `b` here is a toy parameter (5, 8; `n=15,24`; fields ≤ 19 bits). No polynomial-time, sub-rho, `O(n^{1/3})`, or practical 256-bit claim is made or supported. One target relation collection success probability is a constant factor (`~1-e^{-1.01}` for `r≈b^6`); no target descent or full DLP algorithm is implemented.

---

## 8. Verdict and stopping rule

**Verdict: hypothesis verified mathematically and experimentally, but negative for the one-target budget / leading exponent.**

- Shortening an elliptic evaluation code at two columns does expose an exceptional four-column circuit through the two quadrics of the projected degree-4 curve: the quadrics exist (`kdim=2`, Veronese rank 8, smooth quartic pencil on every tested shortening of W5/W8/T5/T8), the secant pencil-parameter hash from the quadrics plus a `4x4` rank test locates every complementary 4-circuit, and aggregate scanning of all `C(n,2)` shortenings recovers every zero-sum six-set across all main/planted/multi-relation/O-inclusive/unrelated-curve fixtures with `fp=fn=0` and no unshortening failures. Generic zero-free fixtures produce zero hits (with candidates rejected by rank 4 where present); equal-size random matrices have no quadric pencil and require exhaustive `C(n-2,4)` rank tests (`Theta(b^6)`).
- The cost does not beat direct enumeration: setup is already `Theta(b^3)` (`C(n,2)(n-2) = 3 C(n,3)`, 1365/6072), the quadrics pair-key detector is `Theta(b^4)` (8190/63756 pair keys, 18×/31.5× direct triples), and direct 3-subset enumeration is `Theta(b^3)` (455/2024 triples, 0.4 ms/1.5 ms) while rho is `Theta(b^3)` (`r^{1/2}`). Shared quadrics reduce only a slack term; no sharing or aggregate test was found to reach `N^{1+o(1)} = b^{2+o(1)} = r^{1/3+o(1)}`.
- Duplicate points break the equivalence (715/5005 mismatches; shortened dim 5/kdim 5; 55 spurious dependent 4-subsets at `(2,3)`), incomplete/non-`L(6O)` bases break it (5004 and 1 mismatches), point-at-infinity works only with the projective column (exhaustive 5005, mismatches 0) and 2-torsion `y=0` points still satisfy the exact equivalence (924 subsets, 56 zero sums, mismatches 0), and unrelated curves work with their own `L(6O)` (E2, 35 zero-sum sets, 525 hits) but cross-model toric functions on W5 fail (1 mismatch, kdim 1, 0 hits).
- **Stopping rule triggered:** stop at the `Theta(b^3)` setup / `Theta(b^4)` pair-key ceiling; no near-linear or aggregate sharing route was found. The ceiling is at most a second exact route to one labeled relation (`O(b^3)` if a linear-scan shortening detector existed, `O(b^4)` for the concrete quadrics pair-key detector), not a sub-rho or `N^{1+o(1)}` improvement.
