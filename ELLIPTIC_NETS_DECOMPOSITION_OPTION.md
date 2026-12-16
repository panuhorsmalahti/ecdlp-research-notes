# Elliptic nets / Ward nets for bounded point decomposition (Idea 3)

Code: `elliptic_nets_decomposition_toy.py` · output: `elliptic_nets_decomposition_output.txt`
Date: 16 Dec 2026 · deterministic toy, total runtime ~47.5 s (<2 min).

**Verdict.** On the full point cover `E^k` (coordinates `(x_i,y_i)` with
`y_i^2=x_i^3+ax_i+b`), the all-ones elliptic-net numerator is indeed much
smaller than the x-only Semaev polynomial: for three summands (`f4`) it is a
24-term degree-4 determinant with 24 indexed terms / a 23-gate factored
arithmetic circuit, versus 439 terms / 1185 CSE gates for generic `S4`.  But it
is **not** a lower-degree or sparser x-only decomposition relation.  It is a
rational factor on the `2^(r-1)`-fold sign cover `E^r -> (P^1)^r`; its sign
norm is exactly the Semaev polynomial up to a power of the Vandermonde:
`Norm(N3) = V3^2 S3`, `Norm(N4) = V4^4 S4` (Vandermonde nonzero on distinct
x).  Clearing the net denominator without saturation adds spurious diagonal
components; saturating adds a variable and loses to direct Semaev in sparse
F4.  On T101 the direct net system is already equivalent-or-worse: at k=3,
B=3 it has 60 basis elements / 722 max columns / 5.9 s versus Semaev's
25 / 125 / 0.06 s, and at k=3, B=4 it times out while Semaev finishes in
0.6 s.  Stopping rule triggered.  No `O(n^(1/3))` or ECDLP claim.

Here `f3=S3(x1,x2,T)` handles k=2 summands; `f4=S4(x1,x2,x3,T)` handles k=3
summands (r=3 and r=4 points in the linear relation including the target).

---

## 1. Formalization: Ward/Stange elliptic nets

Let `A = Z^r` and let `R` be an integral domain (here `R=F_p`, p odd).  Stange's
rank-r elliptic net (generalising Ward's rank-1 elliptic divisibility
sequence) is a map `W: Z^r -> R` with

```
W(0) = 0,
W(p+q+s) W(p-q) W(r+s) W(r)
 + W(q+r+s) W(q-r) W(p+s) W(p)
 + W(r+p+s) W(r-p) W(q+s) W(q) = 0          for all p,q,r,s in Z^r.
```

It follows that `W(-v) = -W(v)` (oddness).  A net is **normalised** if
`W(e_i)=1` and `W(e_i+e_j)=1` for `i != j`.  For rank 1 the 4-term relation
reduces to Ward's equation

```
W(m+n) W(m-n) = W(m+1)W(m-1)W(n)^2 - W(n+1)W(n-1)W(m)^2,
```

and for a point `P` on `E: y^2=x^3+ax+b`, `W(n)=psi_n(P)` with `W(1)=1`,
`W(2)=2y`, `W(3)=3x^4+6ax^2+12bx-a^2`, `W(4)=4y(x^6+5ax^4+20bx^3-5a^2x^2-4abx-8b^2-a^3)`.
If a coordinate of the index is zero, the restriction is a subnet of lower
rank: `W(a_1,...,a_{r-1},0)` is the rank-`(r-1)` net on
`P_1,...,P_{r-1}`.  This is the `W(a_1,...,a_r,0)` specialization used to seed
the rank-3 boxes from rank-1/2 subnets and to derive lower-rank recurrences.

### Curve-net correspondence (Stange 2011, Thm. 4.6 / Cor. 5.2)

For `E: y^2=x^3+ax+b` over `F_p` and a tuple of **appropriate** points
`P=(P_1,...,P_r)` in `E(F_p)^r` (meaning `P_i != O`, `[2]P_i != O`,
`P_i != +-P_j` for `i != j`), there are unique rational functions
`Psi_v in F_p(E^r)` (`v in Z^r`) such that

* `v -> Psi_v` satisfies the elliptic-net recurrence;
* `Psi_{e_i} = Psi_{e_i+e_j} = 1` (normalised);
* `Div(Psi_v) = D_{C,v}`, where

```
D_{C,v} = ([v_1] x ... x [v_r])^* s^*(O)
          - sum_{i<j} v_i v_j (p_i x p_j)^* s^*(O)
          - sum_i (2 v_i^2 - sum_j v_i v_j) p_i^*(O),
```

with `s:E^r->E` the sum map and `p_i` the projections.  On appropriate tuples,
`W_{E,P}(v) := Psi_v(P)` satisfies

```
W_{E,P}(v) = 0   <=>   [v_1]P_1 + ... + [v_r]P_r = O.
```

**Important caveat.**  `Psi_v` is a *rational* function.  For rank 3/4 and
all-ones index its numerator vanishes on inappropriate diagonal/pole loci
(e.g. `P_i=P_j` or `P_i=-P_j`); the equivalence above holds on the appropriate
open chart, not for a blindly cleared numerator without saturation.

### Rank 2 and rank 3 initial/net polynomials (Stange Prop. 3.8, short Weierstrass)

Rank 2 (`P=(x1,y1), Q=(x2,y2)`, `s=(y2-y1)/(x2-x1)`):

```
W(1,0)=W(0,1)=W(1,1)=1,      W(1,-1)=x2-x1,  W(-1,1)=x1-x2,
W(2,1)=2x1+x2-s^2,           W(1,2)=x1+2x2-s^2,
W(2,-1)=(y1+y2)^2-(2x1+x2)(x1-x2)^2,
W(2,0)=2y1,                  W(0,2)=2y2.
```

Rank 3 (`P_1,P_2,P_3`; `N(A,B,C)=y_A(x_B-x_C)+y_B(x_C-x_A)+y_C(x_A-x_B)`,
`V3=(x1-x2)(x1-x3)(x2-x3)`):

```
Psi_(1,1,1)   = N(P1,P2,P3) / V3,
Psi_(1,1,-1)  = -N(P1,P2,-P3) / (x1-x2),
Psi_(1,-1,1)  = -N(P1,-P2,P3) / (x3-x1),
Psi_(-1,1,1)  = -N(-P1,P2,P3) / (x2-x3),
```

plus rank-2 boundary values on vectors with a zero coordinate.

### Rank 4 all-ones net polynomial

Using the rank-4 recurrence with
`p=(0,0,0,1)`, `q=(0,0,1,0)`, `r=(-1,0,0,0)`, `s=(1,1,0,0)` gives the exact
recurrence identity (checked symbolically in the script):

```
Psi_(1,1,1,1)(P1,P2,P3,P4)
  = (Psi_(1,1,1)(P1,P2,P4) - Psi_(1,1,1)(P1,P2,P3)) / (x3 - x4)
  = - det[[1, x_i, x_i^2, y_i]]_{i=1..4} / V4,
V4 = prod_{1<=i<j<=4} (x_i - x_j).
```

Define the all-ones **net numerators**

```
N3 = det[[1, x_i, y_i]]            (6 terms, total degree 2),
N4 = det[[1, x_i, x_i^2, y_i]]     (24 terms, total degree 4),
```

so `Psi_(1^r) = N_r / V_r` (up to the overall sign shown above).  Both `N3` and
`N4` are linear in each `y_i`.  The rank-4 determinant also has a compact
cofactor circuit: `N4 = sum_i (+- y_i) * prod_{j<k, j,k!=i}(x_j-x_k)`.

Exact checks in the toy:

* `N4` derived from the rank-4 recurrence: symbolic simplify difference = 0
  (up to the minus sign; script prints `True`).
* permutation/recurrence consistency of `Psi_(1,1,1,1)`: 19/19 random 4-tuples
  over F_101 agree across 4 different coordinate/triple orderings.
* relation tuples `P1+P2+P3+P4=O`: 57/57 give zero; 57/57 mismatched
  non-relation tuples give nonzero.

---

## 2. Algebraic equivalence to Semaev f3/f4 (not a new x-only relation)

Let `f3 = S3(x1,x2,T)` and `f4 = S4(x1,x2,x3,T)` over F_p (or Z with curve
constants), with `S4 = Res_U(F3(x1,x2,U), F3(x3,T,U))` and

```
F3(A,B,C) = (A-B)^2 C^2 - 2((A+B)(AB+a)+2b)C + (AB-a)^2 - 4b(A+B).
```

`S_r=0` says some sign combination of the r points (with prescribed
x-coordinates) sums to `O`.  The all-ones net numerator `N_r` is one factor of
`S_r` after adjoining the y-coordinates; its product over sign classes (sign
changes of the `y_i`) is a polynomial in x only and equals:

```
rank 3 (4 sign classes):  prod_{s2,s3=+-1} N3(y1,s2y2,s3y3) = V3^2 * S3
rank 4 (8 sign classes):  prod_{s2,s3,s4=+-1} N4(y1,s2y2,s3y3,s4y4) = V4^4 * S4.
```

The rank-3 identity is verified **exactly symbolically** over Z with a=59,b=6
(expanded difference = 0).  The rank-4 identity is verified numerically over
F_101 on 8/8 random nonzero trials (11 attempts) by the script.  In rational
net terms, `Norm(Psi_(1^r)) = S_r / V_r^{2^{r-2}}`: since `V_r != 0` for
distinct x, the zero loci agree on the appropriate chart.

Consequences:

* The net entry on the full y-cover is a **factor** of Semaev, not a
  coordinate transform producing a different x-only polynomial: eliminating
  the `y_i` signs by the norm restores `S_r` exactly, with only a Vandermonde
  factor.
* There is no lower degree/sparsity in x-only variables; the apparent saving
  is paid by introducing `k` extra `y_i` variables and `k` curve equations
  `y_i^2=x_i^3+ax_i+b`, and by the open-chart/saturation issue below.
* For decomposition of target `Q` into k summands, use the net rank `r=k+1`
  with points `P_1,...,P_k,-Q` and index `(1,...,1)` (equivalently basis
  `P_1,...,P_k,Q` with index `(1,...,1,-1)`), so `N_r(P_1,...,P_k,-Q)=0` is
  the sum relation `P_1+...+P_k=Q` on appropriate points, while `S_r=0` is its
  sign-norm collapse.

---

## 3. Degrees, term counts, DAG sharing (toy T101)

Measured on `E/F_101: y^2=x^3+59x+6`; `terms` = expanded monomials mod p,
`cse_ops` = SymPy basic CSE operation count, `dag_gates` = hash-consed binary
add/mul gate count of the expanded expression, `factored` = explicit shared
differences (same polynomial).

### Generic symbolic target (Tx,Ty)

| expression | vars | terms | total deg | deg each | tree ops | CSE ops | DAG gates |
|---|---|---:|---:|---|---:|---:|---:|
| `f3=S3(x1,x2,T)` | 3 | 13 | 4 | 2,2,2 | 42 | 33 | 36 |
| `N3(x1,y1,x2,y2;Tx,Ty)` | 6 | 6 | 2 | all 1 | 11 | 11 | 14 |
| `N3 factored` | 6 | 6 | 2 | all 1 | 11 | 9 | 12 |
| `f4=S4(x1,x2,x3,T)` | 4 | 439 | 12 | 4,4,4,4 | 2858 | 1185 | 1850 |
| `N4(x1,y1,..,x3,y3;Tx,Ty)` | 8 | 24 | 4 | 2,1,2,1,2,1,2,1 | 95 | 73 | 87 |
| `N4 factored cofactors` | 8 | 24 | 4 | 2,1,2,1,2,1,2,1 | 95 | 23 | 25 |
| `f3 factored F3` | 3 | 13 | 4 | 2,2,2 | 42 | 19 | 21 |

### Target-fixed (public target `Q=(x_Q,y_Q)` substituted mod 101)

For `T=(53,45)` and `T=(32,76)` (the solver targets; identical counts):

| expression | vars | terms | total deg | deg each | tree ops | CSE ops | DAG gates |
|---|---|---:|---:|---|---:|---:|---:|
| `f3=S3(x1,x2,x_Q)` | 2 | 9 | 4 | 2,2 | 25 | 21 | - |
| `N3(x1,y1,x2,y2;-Q)` | 4 | 6 | 2 | 1,1,1,1 | 11 | 11 | 12 |
| `f4=S4(x1,x2,x3,x_Q)` | 3 | 125 | 12 | 4,4,4 | 648 | 331 | - |
| `N4(x1,y1,..,x3,y3;-Q)` | 6 | 24 | 4 | 2,1,2,1,2,1 | 89 | 65 | 77 |

So on the cover the net determinant is dramatically smaller (N4 24 terms /
25-gate factored circuit vs f4 125 terms / 331 CSE ops target-fixed; 24 vs 439
generic), confirming the partial positive at the representation level.  But
to use it in x-coordinates one must multiply the `2^{r-1}` conjugates
(4 for r=3, 8 for r=4), multiply by `V_r^{2^{r-2}}`, and add the `k` curve
constraints; the norm is Semaev itself.  In F4 the cover system is worse.

---

## 4. Exact tiny net verification (T101)

Curve sanity: `#E(F_101)=107` (including O), 107 prime, `G=(78,4)` on curve,
`[107]G=O`; all 106 affine points satisfy the curve equation.

* **Rank 1**, `W(n)=psi_n(G)`, `|n|<=110`:
  * 625 Ward identities checked, 0 failures; oddness 0 failures.
  * zeros at `n in {-107,0,107}`, matching `[n]G=O` on `[-110,110]` with
    0 group-comparison failures; `W(107)=0`.
* **Rank 2**, basis `P=G, Q=3G` (so `3P-Q=O`), filled box `[-4,4]^2` (81
  entries via the recurrence from Stange initial values):
  * 2141 recurrence identities checked, 0 failures.
  * zeros in box exactly `{(3,-1),(-3,1)}`, matching group sum `iP+jQ=O` on
    all 80 nonzero grid points, 0 additivity failures.
  * initial formulas verified: `W(1,1)=1`, `W(1,-1)=x_Q-x_P`, and
    `W(2,-1)=0` for `Q=2P` from the closed formula.
* **Rank 3**, basis `P=3G, Q=11G, R=29G`, boundary from Stange Prop. 3.8,
  rank-1/2 subnet seeds, filled box `[-2,2]^3` (125 entries):
  * 2785 4-term recurrence identities checked, 0 failures.
  * no zeros in this box; additivity `W(v)=0 <=> v1P+v2Q+v3R=O` 0 failures.
  * relation triples `P1+P2-P3'=O`: `W(1,1,-1)=0` on 118/118 appropriate
    random triples.
  * boundary additivity on 4082 tests (random appropriate triples, all 26
    indices in `{-1,0,1}^3`), 0 failures.

This validates the net recurrence, oddness, subnet/specialization
(`W(a,0)=lower-rank`), curve equations and zero/additivity law on the toy.

---

## 5. Bounded-decomposition solver comparison (sparse F4 proxy)

Systems compared over F_101 with factor base `S` of curve x-values
(`L_S(x)=prod_{s in S}(x-s)`).

* **Net system** (k summands): variables `(x_i,y_i)_{i=1..k}` (2k vars);
  equations `N_{k+1}(P_1,...,P_k,-Q)=0`, `y_i^2=x_i^3+ax_i+b`,
  `L_S(x_i)=0` (1+2k equations).  `N_r` is the cleared net numerator.
* **Saturated net system** (k=2): add variable `t` and
  `t * prod_i(x_i-x_Q) * prod_{i<j}(x_i-x_j) - 1 = 0` to remove
  inappropriate diagonal/pole components.
* **Semaev direct**: variables `x_1..x_k` (k vars); equations
  `f_{k+1}(x_1,...,x_k,x_Q)=0`, `L_S(x_i)=0` (k+1 equations).

Sparse F4 (`f4_chain_scaling_toy.f4_solve`) results (qdim = quotient
dimension at termination; wall in seconds):

| case | system | qdim | basis | rows | maxcols | wall |
|---|---|---:|---:|---:|---:|---:|
| k=2, B=2, `S=[83,84]`, `Q=(89,87)` | net numerator (4 vars) | 6 | 12 | 42 | 34 | 0.009 |
|  | net saturated (5 vars) | 2 | 19 | 82 | 44 | 0.010 |
|  | Semaev direct (2 vars) | 2 | 5 | 12 | 9 | 0.001 |
| k=2, B=3, `S=[99,76,17]`, `Q=(53,45)` | net numerator (4 vars) | 8 | 21 | 82 | 58 | 0.028 |
|  | net saturated (5 vars) | 2 | 32 | 132 | 66 | 0.039 |
|  | Semaev direct (2 vars) | 2 | 9 | 28 | 14 | 0.002 |
| **negative control** k=2 B=3, `S=[70,99,16]`, unreachable `Q=(0,39)` | net numerator | 6 | 24 | 94 | 56 | 0.024 |
|  | net saturated | unit=True | 27 | 92 | 76 | 0.020 |
|  | Semaev direct | unit=True | 10 | 32 | 13 | 0.002 |
| k=3, B=3, `S=[45,40,6]`, `Q=(20,46)` | net numerator (6 vars) | 102 | 60 | 348 | 722 | 5.899 |
|  | Semaev direct (3 vars) | 6 | 25 | 132 | 125 | 0.058 |
| k=3, B=4, `S=[71,84,81,44]`, `Q=(71,18)` | net numerator (6 vars) | timeout | 66 | 374 | 1380 | 35.535 |
|  | Semaev direct (3 vars) | 25 | 43 | 240 | 177 | 0.581 |

(F4's timeout check is between batches; the k=3 B=4 net run had limit 8 s but
one degree batch took ~35.5 s wall and timed out.  This is a proxy solver, not
a production Groebner engine; timings are small-toy diagnostics.)

### Positive / negative controls and exact equivalence observations

* **Positive witnesses:** every positive case has a true ordered signed
  solution using the selected witness x-set; script checks `True` for all.
  The direct Semaev qdim equals the brute count of ordered x-tuples with
  `S_r=0` (signs collapsed): 2, 2, 6, 25 for k=2 B=2, k=2 B=3, k=3 B=3,
  k=3 B=4 respectively (brute x-only counts).
* **Brute net-numerator counts vs F4 qdim:**
  * k=2 B=2: true signed solutions 2, spurious diagonal extras 4, sum 6 =
    net qdim 6.
  * k=2 B=3: true 2, extras 6, sum 8 = net qdim 8.
  * k=3 B=3: true 6, extras 96, sum 102 = net qdim 102.
  * k=3 B=4: true 36, extras 290 (sum 326; F4 timed out before completion).
  * saturated k=2: qdim 2 = true signed count (B=2 and B=3).
  Thus the unsaturated net numerator has false-positive diagonal/pole
  solutions on the inappropriate boundary; the net zero law requires the
  appropriate open chart (or saturation).  This is also why a naive
  "net numerator = 0" system can never be inconsistent: at the unreachable
  negative-control target, Semaev is `unit=True` (no solutions), saturated
  net is `unit=True`, but the cleared numerator still has qdim 6 (the 6
  diagonal `P1=P2` solutions) — a concrete negative control.
* **Solution-set mismatch caveat:** the net system counts ordered **signed**
  point tuples; Semaev direct counts ordered **x-tuples** (sign patterns
  collapsed).  They agree here for k=2 and k=3 B=3 but not k=3 B=4
  (36 signed vs 25 x-tuples), so F4 comparisons are representation/size
  proxies, not strictly solution-set matched.
* **Saturation cost:** already at k=2 the saturated net system adds a
  variable/equation and is slower and larger than direct Semaev
  (B=3: basis 32 vs 9, rows 132 vs 28, maxcols 66 vs 14, 0.039 s vs 0.002 s);
  k=3 saturation was not run after this and the k=3 net blow-up.

### Result

Net entries on the y-cover are algebraically equivalent to Semaev via the
sign norm, with no x-only degree or sparsity gain.  As decomposition systems
they require extra variables/curve equations and saturation to avoid
spurious diagonal components, and in the sparse F4 proxy they are uniformly
larger/slower; at k=3, B=4 the net numerator times out while Semaev direct
finishes in 0.58 s.  The stopping rule ("equivalent or worse than
Semaev/exhausted sparse systems") is triggered at k=3, B=4.

---

## 6. Cost accounting and limitations

* **Construction/evaluation:** `N3`/`N4` determinant or factored cofactor
  circuits cost O(r^3) or ~25 gates for r=4 (vs 331 CSE ops for target-fixed
  `f4`), and evaluating a net entry at a known point tuple is cheap (or via
  Ward/Miller double-add recurrence in O(log ||v||) group/field ops for
  fixed numeric points).  But decomposition unknowns are symbolic; the
  solver must handle all `2k` coordinates, `k` curve equations, and `k`
  factor-base equations (plus saturation), which F4 accounting shows is
  worse.  Brute enumeration with a net determinant costs O(B^k 2^k) net
  evaluations, no better than group-addition enumeration O(B^k) and neither
  is a sub-exponential decomposition algorithm.
* **Norm recovery:** to get an x-only relation one must form the product
  over `2^{r-1}` conjugates (4 evaluations for r=3, 8 for r=4), multiply by
  the Vandermonde power, and deal with `V_r=0` diagonals; this reconstructs
  Semaev.
* **No large-B / asymptotic data:** toy only (T101, B<=4, k<=3), one curve,
  one sparse F4 implementation; timings include solver quirks (e.g., batch
  timeout granularity) and are not asymptotic evidence.
* **Scope:** this is a bounded-decomposition local polynomial/solver study,
  not relation collection, linear algebra, or a full DLP pipeline.  No
  `O(n^(1/3))`, sub-rho, or ECDLP claim is made.  Any follow-on would need
  genuinely new coordinate-aware lower bounds or a different representation
  outside the Semaev/norm equivalence tested here.

**Recommendation:** do not pursue elliptic nets/Ward nets further as a
lower-degree/sparsity replacement for Semaev f3/f4 in ordinary prime-field
bounded decomposition.  Their only compact object is the sign-cover factor
`N_r`; the x-only norm is Semaev, and the cover system is worse in the
smallest exact F4 proxy.  Stop this Idea-3 line as equivalent-or-worse.

## Audit note (`ELLIPTIC_NETS_DECOMPOSITION_AUDIT.md`, negative/stopping stands tested representation)

Rerun124 non-timing lines identical40.3-40.5s vs47.5; recurrence/rank-4/N3,N4
sound; independent checks; norms prod4sign N3=V3^2 S3 symbolic, prod8sign N4=V4^4 S4
8/8+334/334; term/degree/CSE/DAG tables match; F4 qdim/unit/timeout match;
unreachable Q(0,39)0 true/6 diagonal extras/saturated-Semaev unitTrue; k3B4 timeout
qdimNone. Corrections:
- E^r->(P1)^r degree2^r not2^(r-1); displayed norms sign-class/target-fixed
  products (full field norm square). Norm recovery multiply/divide ambiguous:
  divide for products of N_r, multiply for products Psi.
- "23-gate" N4 factored circuit wrong:23 is CSE ops/DAG nodes,25 DAG gates;
  target-fixed factored cofactor28 gates/22 CSE ops not25. Script term counts over
  integers coincide mod101 counts.
- Only T=(53,45) actual solver target; (32,76) only target-shape check.
- N3=det vs script N3_gen=-det sign inconsistency.
- k3B4 highly degenerate xQ71 in S:19/25 Semaev x-zeros contain xQ,13/25 repeat x,
  only6 generic;36 signed solutions->25 x tuples multiplicities15:1,9:2,1:3;
  witness uses-Q;290 extras include pole components P_i=-Q. All k2 saturation tests
  xQ notin S, (x_i-xQ) saturation untested; k3 saturation not run.
- Runtime~40-48s not fixed47.5; discrete deterministic not wall.
No O(n^(1/3))/ECDLP claim.
