# Structured algebraic factor-base scan (toy prime-field curves)

**Files:** `structured_factor_base_scan_toy.py` (self-contained scanner),
`structured_factor_base_scan_output.txt` (captured stdout).
**Runtime of the captured run:** 250 s wall on a loaded Windows host (SymPy
child-process startup dominated; GB timeout is enforced after worker READY).
**Scope:** tiny prime-order fixtures only (`n = #E(F_p)`, cofactor 1):
T101 (p=101,a=59,b=6,n=107,alpha=37), T211 (p=211,n=227,alpha=73), T1009
(p=1009,n=1013,alpha=701), and j=0 curves J0_67 (p=67,b=7,n=79),
J0_103 (p=103,b=5,n=97), J0_109 (p=109,b=11,n=127), all with alpha=37 for
the j=0 fixtures. These are toy measurements; none of this is a practical
subexponential or cube-root attack.

---

## 1. What was scanned

For each family and fixed factor-base size B in {2,3,4,5} (x-orbit = {P,-P}, so
B x-values = 2B group elements) we constructed S, recorded the natural
defining polynomial degree / number of nonzero terms and whether it is exact
over F_p (its F_p roots are exactly the B chosen on-curve roots), and the
number of terms of the exact vanishing polynomial L_S(z)=prod(z-x).

Families / controls:

| label | exact construction | mechanism / non-generic property |
|---|---|---|
| `mult_subgroup` | H = unique subgroup of F_p^* of order k (k | p-1, k >= B), S = B on-curve roots of x^k-1 | natural polynomial x^k-1 is 2-term degree k; ~k/2 roots lie on E, rest on twist/off-curve; selecting B on-curve roots gives a degree-B factor L_S (not sparse); no relation to E addition |
| `mobius_subgroup` | M(H), M(x)=(ax+b)/(cx+d), S = B on-curve values in M(H) | natural poly (b-dx)^k-(cx-a)^k degree k; Mobius is a birational map of P^1 not preserving E group law; roots still split curve/twist; generic L_S dense |
| `dickson_fiber` | fibre D_n(x,c)=d, D_n(u+c/u,c)=u^n+(c/u)^n; n<=max(4B+8,24), c in {1,2,3} | parity-sparse poly degree n (~n/2+1 terms); generic fibre has few F_p roots and ~half on curve; for B rational on-curve roots need n~2B or more, and the exact L_S of chosen B roots loses sparsity (only small-n all-on-curve fibres are exact and sparse at toy B) |
| `chebyshev_fiber` | fibre T_n(x)=d; T_n(cos theta)=cos(n theta)=D_n(2x,1)/2 | same mechanism as Dickson (c=1 up to x-scaling); parity-sparse degree-n poly; critical values have repeated roots; still needs quadratic-character on-curve filter |
| `division_poly_torsion` | on-curve F_p roots of psi_3, psi_4/y=g, psi_5 (degrees 4, 6, 12) | x-coordinates of k-torsion points; on prime-order E(F_p) with gcd(k,n)=1 there is no rational k-torsion; F_p roots (if any) are twist/extension artefacts; no rational roots found on any fixture |
| `lattes_pullback` | preimages under x([k]P), k=2 (deg 4) [k=3 deg 9 available], of s target x-orbits | [k] is a bijection on prime-order E(F_p), so s target x-orbits pull back to exactly s on-curve x-orbits; natural polynomial product has degree k^2 s (4B for k=2), with extension/twist factors; worse degree than generic L_S |
| `rational_fiber` | catalog of 9 low-degree maps R=P/Q (degrees 2,3), target subsets T, S = on-curve F_p roots of R(x) in T | degree-d fibre has <=d roots; total defining degree |T|d >= B; any R unrelated to E addition gives generic split curve/twist and dense exact L_S; no decomposition gain |
| `cm_glv_j0` | j=0 (a=0, p=1 mod 3): cosets x^3=c (c a cube residue) with c+b a nonzero square | non-generic: y^2=x^3+b=c+b is constant on a coset, so all 3 roots of x^3-c lie on E or all 3 on the twist. Exact defining poly x^3-c (degree 3 = B, 2 terms!) for B=3; union of r cosets is a polynomial in x^3 of degree 3r with r+1 terms (density ~1/3, only r=1 is 2-term). Aut phi(x,y)=(zeta x,y)=[lambda] with lambda^2+lambda+1=0 mod n (GLV); folds 3 x-orbits to 1 log unknown (constant factor). |
| `torus_projection` | T_2 norm-1 subgroup U of order r | p+1, projection a=(u+u^-1)/2 | exactly the critical Chebyshev fibre T_r(a)=1 (squarefree degree ~r/2, repeated roots in T_r-1); on-curve filter again splits curve/twist; reduces to Chebyshev family |
| `random_factor_base` | B random x-orbits | control: dense L_S degree B, generic sumset |
| `random_encoding_control` | random PGL2(F_p) image of the sparsest exact structured record (all B images required on E) | control: tests whether any gain is invariant under a random birational x-encoding; behaves like a random factor base |

Every fixture has cofactor 1 and prime order n, so every on-curve x is a
factor-base x-orbit; signed m-sums allow repeated summands and both signs.

### Construction highlights (T101 B=3 unless stated)

- `dickson_fiber`: D_3(x,2)=0, natural deg 3, terms 2, 3/3 roots on E, exact,
  L_S terms 2 (coincides with x^3-c at this toy size).
- `chebyshev_fiber`: T_3(x)=93, deg 3, 3 terms, 3/3 on E, exact, L_S terms 3.
- `mult_subgroup`: H order 10, x^10-1, deg 10, 2 terms, 5/10 on E, not exact,
  L_S (3 selected roots) terms 4. On T101 B=5 it picks the same k=10 group
  (5/10 on E) and L_S terms 6.
- `mobius_subgroup`: |H|=4 or 5, natural deg 4/5, 4/5 terms, exact at B=4,5.
- `lattes_pullback`: k=2, natural deg 12 (=4B), terms 13, but only 3 F_p roots
  (all on E) -> exact over F_p yet degree 4B with extension roots.
- `torus_projection`: r=17 (17 | p+1=102), T_17(x)-1 deg 17, 10 terms, 9 F_p
  roots, 3 on E, not exact; B=4,5 use r=34 deg 34, 18 terms, 10/18 on E.
- `cm_glv_j0` on J0_67/J0_103/J0_109, B=3: nat deg 3, nat terms 2, exact=True,
  L_S terms 2, lambda=23/61/107 respectively; on T101 unavailable (a != 0).
- `division_poly_torsion`: psi_3/psi_4-y/psi_5 have 0 F_p roots on all
  fixtures (0 on E), so no factor base exists.

---

## 2. Measured results

### 2.1 Exact signed m-sum coverage on T1009 (n=1013, |X|=506)

Coverage = fraction of the 506 x-orbits of E(F_p) reached by signed m-sums of
the B factor-base x-orbits. Random control = mean over 5 seeds. Ratios in
parentheses. Full table is in Section 2 of the output.

| family | m3 B2 | m3 B3 | m3 B4 | m3 B5 | m4 B2 | m4 B3 |
|---|---:|---:|---:|---:|---:|---:|
| random mean | 0.016 | 0.043 | 0.095 | 0.164 | 0.024 | 0.081 |
| mult_subgroup | 1.00 | 1.00 | 0.97 | 1.03 | 1.00 | 1.02 |
| mobius_subgroup | 1.00 | 1.00 | 0.97 | 0.94 | 1.00 | 1.02 |
| dickson_fiber | 1.00 | 1.00 | 1.01 | 1.02 | 1.00 | 1.02 |
| chebyshev_fiber | 1.00 | 1.00 | 1.01 | 1.02 | 1.00 | 0.92 |
| lattes_pullback | 1.00 | 1.00 | 1.01 | 1.06 | 1.00 | 1.02 |
| rational_fiber | 1.00 | 0.82 | 0.93 | 1.02 | 1.00 | 0.73 |
| torus_projection | 1.00 | 0.95 | 1.01 | 1.08 | 1.00 | 0.90 |
| random_factor_base | 1.00 | 1.00 | 1.01 | 1.05 | 1.00 | 1.02 |
| random_encoding_control | 1.00 | 1.00 | 1.01 | 1.08 | 1.00 | 1.02 |

(ratios to random mean; raw m3 B3 reachable x-orbit counts: random 22;
structured 18-22 out of 506; B5: 78-90 vs 87.)

No structured family increases decomposition probability beyond random; some
(rational fibres, mobius at B5) are slightly worse. j=0 CM coset B=3 coverage
vs random on the same curve: J0_67 m3 0.462 vs 0.446 (1.03), m4 0.769 vs
0.662 (1.16, near saturation of the tiny n=79 group); J0_109 m3 0.286 vs
0.260 (1.10), m4 0.476 vs 0.422 (1.13); J0_103 m3 0.375 vs 0.392 (0.96),
m4 0.625 vs 0.596 (1.05). This is small-n saturation / noise, not a
systematic additive-energy gain.

### 2.2 S3-chain lex Groebner elimination (fixed reachable target)

Chain equations S3(x1,x2,s1), S3(s1,x3,s2), ..., S3(...,xm,T) plus exact
L_S(x_i)=0; variables x1..xm,s1..s_{m-2}; SymPy lex GB over GF(p); timeout
8 s after worker READY (run 2: all T101 and J0_67 jobs completed; no TO).
Times are GB-only seconds; `elim_deg` = degree of univariate last-variable
eliminant in the lex basis; `terms` = total terms in the basis.

Selected T101 rows (B=3, m=3 and m=4):

| family | m3 gb_t | m3 polys/elimdeg/terms | m4 gb_t | m4 polys/elimdeg/terms |
|---|---:|---|---:|---|
| mult_subgroup | 0.047 | 4 / 3 / 20 | 2.817 | 10 / 6 / 203 |
| mobius_subgroup | 0.029 | 5 / 5 / 38 | 1.960 | 10 / 6 / 182 |
| dickson_fiber | 0.027 | 7 / 3 / 22 | 4.179 | 16 / 6 / 348 |
| chebyshev_fiber | 0.049 | 5 / 2 / 17 | 3.192 | 14 / 6 / 326 |
| lattes_pullback | 0.031 | 5 / 5 / 38 | 2.290 | 10 / 5 / 140 |
| rational_fiber | 0.041 | 5 / 5 / 38 | 2.831 | 10 / 6 / 203 |
| torus_projection | 0.056 | 4 / 3 / 20 | 2.101 | 10 / 6 / 203 |
| random_factor_base | 0.032 | 5 / 5 / 38 | 2.761 | 10 / 6 / 201 |
| random_encoding_control | 0.051 | 4 / 3 / 20 | 4.042 | 10 / 6 / 200 |

T101 B=2: m=3 times 0.006-0.035 s (elimdeg 1-3, terms 8-22), m=4 times
0.077-0.150 s (elimdeg 2-4, terms 25-84); again random control is in the
middle of the pack.

J0_67 (B=3): m=3 times 0.016-0.093 s (cm_glv_j0 0.027 s, elimdeg 4, terms
28); m=4: cm_glv_j0 2.459 s (10 polys, elimdeg 6, terms 187), dickson 3.553 s,
random 5.847 s (21 polys, elimdeg 6, terms 543), random encoding 3.025 s.
J0_103/J0_109 (B=3,m=3): cm 0.046/0.074 s (elimdeg 4, terms 28) vs random
0.032/0.044 s (terms 38/17). CM sometimes has ~1/3 fewer basis terms (the
sparse x^3-c polynomial) but the same eliminant degree regime (4-6), and the
timing ordering is not stable (single-target SymPy noise).

**Raw natural equation vs exact L_S** (T101, B=3, m=3, timeout 10 s):

| family | natural deg | F_p roots | on-E roots | exact L_S GB | natural-eq GB |
|---|---:|---:|---:|---:|---:|
| torus_projection | 17 | 9 | 3 | 0.056 s | TIMEOUT >10 s |
| lattes_pullback | 12 | 3 | 3 | 0.031 s | TIMEOUT >10 s |
| mult_subgroup | 10 | 10 | 3 | 0.047 s | 6.095 s |

This is the central negative mechanism: keeping the low-degree/sparse natural
equation imports off-curve (twist/extension) roots and dramatically enlarges
the elimination problem; filtering to the exact on-curve L_S destroys the
sparsity and leaves the ordinary degree-B polynomial.

### 2.3 Direct-table DLP recovery (relation rank / alpha recovery)

B=3, m=3; signed-sum hash table on the factor base; random targets R=uG+vQ;
Gaussian elimination mod n on B+1 unknowns (3 orbit logs + alpha).

- T1009 (n=1013): all 9 constructed families solved=True, rank 4/4, attempts
  41-117 (random 59; exact coverage 0.036-0.043).
- T211 (n=227): all 9 solved, rank 4/4, attempts 12-38.
- j=0 fixtures CM coset: full 4/4 relation system solved on all three curves
  (attempts 8, 21, 12 on J0_67, J0_109, J0_103); GLV-folded system with only
  r+1 = 2 unknowns (1 coset log + alpha) solved in 2 rows rank 2/2 on all
  three, confirming the constant-factor unknown reduction by the CM
  eigenvalue lambda.

### 2.4 Scoring table (B=3, m=3; T1009 coverage; T101 GB m3)

GB_rel = GB m3 time / coverage fraction (proxy s per accepted relation,
ignoring defining-poly cost and target generation); direct_rel = table build
T_m/(B+1) + 1/coverage with T_m = sum_{j=1..3}(2B)^j = 258 group additions
(amortized group-add proxy per independent relation for direct MITM table).
Full table in output Section 5; representative rows:

| family | nat deg/terms (T101) | exact | L_S terms | cov m3 T1009 | ratio rand | GB m3 s | GB_rel | direct_rel | DLP |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| mult_subgroup | 10/2 | False | 4 | 0.043 | 1.00 | 0.047 | 1.08 | 87.5 | Y |
| mobius_subgroup | 4/4 | False | 3 | 0.043 | 1.00 | 0.029 | 0.67 | 87.5 | Y |
| dickson_fiber | 3/2 | True | 2 | 0.043 | 1.00 | 0.027 | 0.63 | 87.5 | Y |
| chebyshev_fiber | 3/3 | True | 3 | 0.043 | 1.00 | 0.049 | 1.12 | 87.5 | Y |
| lattes_pullback | 12/13 | True | 4 | 0.043 | 1.00 | 0.031 | 0.70 | 87.5 | Y |
| rational_fiber | 3/3 | True | 3 | 0.036 | 0.82 | 0.041 | 1.16 | 92.6 | Y |
| torus_projection | 17/10 | False | 4 | 0.042 | 0.95 | 0.056 | 1.35 | 88.6 | Y |
| random_factor_base | 3/4 | True | 4 | 0.043 | 1.00 | 0.032 | 0.75 | 87.5 | Y |
| random_encoding_control | 3/4 | True | 4 | 0.043 | 1.00 | 0.051 | 1.18 | 87.5 | Y |

CM-GLV on J0_67 (B=3,m=3): nat deg 3 / 2 terms, exact, L_S 2 terms, coverage
0.462, GB 0.027 s, GB_rel 0.059; GLV-folded solved 2/2.

GB_rel differences are single-target SymPy noise (and defining-polynomial
construction cost is tiny for every family: O(B^2) coefficient ops, or O(k)
evaluation for a sparse natural polynomial); no family changes the
construction cost exponent. The asymptotic cost is governed by (2B)^m table
work / elimination degree and the success probability (2B)^m/n, both generic.

---

## 3. Symbolic analysis across infinite families

Let B = n^beta factor-base x-orbits (2B signed group points), m summands,
per-target bounded-decomposition cost D = n^delta. For any x-set S of size B
with random-like additive energy (all scanned families), the number of signed
m-sums is at most (2B)^m and collisions are generic, so the decomposition
probability for a uniform target is

  p_succ = Theta(min(1, (2B)^m / n))

(measured: p_succ ~ (2B)^m/n within constants; ratios to random 0.82-1.08).
One needs ~B independent relations; each accepted relation needs ~1/p_succ
targets, so relation collection costs

  W_rel = B * n / (2B)^m * D = Theta(n^{1 - (m-1)beta + delta}),

and dense linear algebra costs W_LA = B^2 = n^{2 beta}. Total exponent:

  E = max(1 - (m-1) beta + delta, 2 beta).

- Ideal oracle delta = 0: balance gives beta = 1/(m+1), E = 2/(m+1):
  m=4 -> n^{2/5}=n^{0.4}; m=5, B=n^{1/6} -> n^{1/3}; m=6 -> n^{2/7}.
  (With the fixed-beta convention beta=1/m, m=6 gives n^{1/3} when delta <= 1/6;
  m=5, beta=1/6 reaches n^{1/3} only for delta=o(1).)
- If the bounded-decomposition solver only has cost polynomial in B, say
  D = B^c = n^{c beta} (c=1 for linear-in-B elimination): balance gives
  beta = 1/(m+1-c), E = 2/(m+1-c). For c=1: E = 2/m, so m=4 -> n^{1/2},
  m=5 -> n^{2/5}, m=6 -> n^{1/3}; sparse defining polynomials (constant-factor
  help in c) do not reach delta=o(1) for m=4/5. To beat rho with m=4 one needs
  optimized delta < 0.25 (D<2^64 at 256 bits; fixed beta=1/5: delta<0.10),
  with m=5 optimized delta < 0.30 (D<2^76.8; fixed beta=1/6: delta<1/6).
- Why the scanned structures do not give delta=o(1):
  - Defining polynomial degree does not change the Bezout/solution count.
    The S3 chain with m univariate degree-B constraints has generically
    ~2^{m-1} B^m solutions (ordered signed m-sums modulo sign) and the lex
    eliminant degree equals the reachable signed-sum count. Sparse L_S may
    reduce per-polynomial arithmetic by a constant, not the degree growth.
    Measured GB time grows steeply with B (T101 m=4: ~0.1 s at B=2 to ~2-4 s
    at B=3; degree/terms explode), and keeping a sparse natural polynomial of
    degree k with off-curve roots makes GB much worse (torus, Lattes timeouts).
  - Every family except the CM coset has only a cheap **membership test** (or
    a sparse equation over the algebraic closure) before the quadratic-
    character/on-curve filter. That filter is not low-degree over F_p; the
    exact on-curve set S has dense degree-B L_S (except CM x^3-c_j), and its
    x-values are Zariski-generic with respect to the elliptic addition law.
  - Chebyshev T_n(x)=D_n(2x,1)/2 and torus projection a=(u+u^-1)/2 of the
    norm-1 T_2 subgroup both reduce to Dickson/Chebyshev critical fibres; the
    T_2 torus is not related to E addition on generic prime-order curves.
  - Division polynomials psi_k have degree ~k^2/2 but on prime-order curves
    gcd(k,n)=1 leaves no rational k-torsion; Lattes maps are bijections so a
    pullback of s target x-orbits has only s on-curve points and degree k^2 s.
  - CM j=0 is the only genuinely non-generic exact family: y^2=x^3+b is
    constant on x^3=c, so a whole <zeta>-coset is on E (if c+b is a square)
    with exact L_S=x^3-c for r=1, or prod_j (x^3-c_j) for r cosets. For
    B=3r this polynomial has degree B and r+1 = B/3+1 terms (only degrees
    divisible by 3; asymptotic density 1/3, not sublinear sparsity; only the
    fixed B=3 case is 2-term). GLV phi=[lambda] with lambda^2+lambda+1=0 mod n
    identifies the 3 x-orbits in each coset as multiples of one point, so
    relations need only r+1 unknowns instead of B+1; LA drops by 9, rows by 3,
    total relation work gets a 1/3 constant. It does not reduce the number of
    signed m-sums or eliminant degree for a fixed target (scaling all summands
    by phi changes the target), and it does not change beta, delta or E.
    Thus the infinite family j=0, p=1 mod 3, S=union of r cosets survives only
    as a constant-factor improvement (at r=1, ~1/3 fewer basis terms and
    1/3 unknowns), not as an exponent/cube-root mechanism.

---

## 4. Explicit negative results

1. **No decomposition/sumset gain.** Across B=2..5, m=3,4 on T1009 all
   structured families have coverage within 0.82-1.08 of random; none is
   consistently above 1.0. CM cosets on j=0 are within small-n noise
   (0.96-1.16 ratio; saturation at n=79).
2. **No elimination-degree oracle.** S3-chain lex GB times are 0.006-0.056 s
   for m=3 B<=3, ~2-4 s for m=4 B=3, with elim_deg 5-6 and 10-21 basis polys;
   structured families are interleaved with (not better than) random. CM has
   fewer terms in some rows but the same eliminant degree and no stable time
   win (J0_109 cm slower than random).
3. **Sparse natural polynomials do not survive exact on-curve selection.**
   Torus T_17(x)-1 deg 17/9 F_p roots/3 on E: exact L_S m3 0.056 s vs raw
   natural equation TIMEOUT >10 s. Lattes deg 12: 0.031 s vs TIMEOUT >10 s.
   Subgroup x^10-1 (10 F_p roots, 3 on E): 0.047 s vs 6.095 s raw.
4. **Division-polynomial fibres are empty on prime-order curves.** psi_3
   (deg 4), psi_4/y (deg 6), psi_5 (deg 12): 0 F_p roots, 0 on E on all
   fixtures; no factor base of size B>=2.
5. **Lattes / [k]-compatible pulls are worse than random.** Because [k] is a
   bijection on E(F_p), B targets give exactly B on-curve points but natural
   degree 4B (or 9B for k=3) with extension/twist roots.
6. **Rational-map fibres are generic or worse.** Degree-d map has <=d roots
   per fibre; exact degree >=B; rational family had the lowest coverage at
   T1009 B=3 (0.036, ratio 0.82; m4 B=3 ratio 0.73) and dense L_S.
7. **Random-encoding control behaves like random.** No family's apparent
   constants survive/benefit from changing coordinates; no hidden coordinate
   artefact.
8. **CM/GLV is constant-factor only.** Exact sparse x^3-c at B=3 and GLV
   folding r+1 unknowns vs 3r+1 solved on all three j=0 fixtures; asymptotically
   L_S has B/3+1 terms and elimination/decomposition exponents are unchanged.
9. **DLP recovery succeeds everywhere but carries no advantage.** All 9
   families solve on T1009 and T211 with rank 4/4; direct table cost per
   independent relation is 87.5-92.6 group additions, identical for random
   and structured (dominated by (2B)^m table work).

---

## 5. Next steps

- Do not pursue coordinate sets defined only by a rational map on the x-line
  (subgroups, Mobius, Dickson/Chebyshev, rational fibres, torus projections):
  they give cheap membership, not cheap bounded decomposition, and the exact
  on-curve L_S is generic degree B. The only surviving exact sparse structure
  is the j=0 CM x^3-c family, and its symbolic analysis gives constant factors
  only; a useful follow-up would be to check whether CM/GLV folding plus
  sparse polynomial arithmetic improves larger-B F4/msolve timings by more
  than the constant factor, not whether it changes exponents.
- Test factor-base constructions tied to the **elliptic group law** rather
  than F_p^* or rational maps: e.g., images/preimages under low-degree
  isogenies/endomorphisms on curves where the kernel is rational and large
  enough (composite-order curves or isogenous subgroups), or composite-order
  smooth-order curves where division polynomials have rational roots. On
  prime-order curves the endomorphism ring gives only GLV constants.
- Candidate test protocol for any future family: exact signed-m-sum coverage
  vs random at fixed B on several n, lex/msolve elimination degree and basis
  density, raw-vs-exact defining polynomial penalty, DLP rank, and the oracle
  thresholds delta<0.10 (m=4, beta=1/5) / delta<1/6 (m=5, beta=1/6) or
  optimized delta<0.25 / 0.30 to beat Pollard rho; nothing in this scan
  reaches even delta=beta, let alone delta=o(1).
