# Practical engineering audit of Zhang's L[1/2, sqrt(12)] ECDLP preprint

Date: 16 Dec 2026.
Scope: engineering/decoupling assessment only; no new ECDLP algorithm or
`O(n^(1/3))` claim.

Sources read: `RESEARCH_LOG.md` Sec. 281–282;
`temp/opencode/ec_dlog_sqrt12_full.txt` (full
37-page extracted text, including §2 archived-proof specification/guide and
Appendix A); `PRACTICAL_ALGORITHM_STATUS.md`;
`EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`;
`RESEARCH_FRONTIER_STATUS_20261215.md`; `FRESH_20_RESULTS_SUMMARY.md`;
`ELLIPTIC_NETS_DECOMPOSITION_OPTION.md`; `STRUCTURED_NORM_ALGORITHMS.md`;
`SPLIT_ALGEBRA_NORM_M6_TOY.md`; `BATCHED_RELATION_DISCOVERY_TOY.md`.

Notation warning. Zhang writes `n = 3 + ceil(log2 q)` for the **input bit
length**, and `X_n = sqrt(n log2 n)`. Throughout this file `b` is that bit
length (so b=256, 384, 521 mean 256/384/521-bit fields, group size N ~ 2^b).
Thus Pollard rho is `2^(b/2)`, the cube-root target is `2^(b/3)`, and a
claimed time `2^E` is compared on its bit exponent `E`. `log2` costs below
are exponents (bits of work/memory), not raw counts.

---

## 0. Bottom line

1. **L[1/2] is asymptotically better than n^(1/3), but only far beyond
   cryptographic sizes.** The paper's leading bit exponent is
   `sqrt(12) * sqrt(b log2 b)`. At b=256/384/521 this is
   **156.8 / 198.9 / 237.5 bits**, versus rho **128 / 192 / 260.5** and
   cube-root **85.3 / 128 / 173.7**. Leading alone loses to rho at 256 and
   384, loses to n^(1/3) at all three sizes by ~64–71 bits, and only crosses
   n^(1/3) around b ~ 1090 bits (rho crossover ~420 bits).
2. **The exact integer parameter rule (4.1) is worse than the asymptotic
   leading term at these sizes** (all give g=1 and coarse ceilings):
   exact `max(Y^10, Y^6 b^(d/2))` = **176 / 218.7 / 261.3 bits** at
   256/384/521, before the suppressed `D*` factor. At b=521 this is already
   slightly above rho (260.5); at 256/384 it is 48/27 bits above rho.
3. **The hidden `D* = 2^{O(sqrt b)}` factor is not small at b=256–521.**
   Unfolding only five explicitly listed worst-case counts (slope partitions,
   branch choices, sphere centers, digit recovery, and the K^4 truncation
   factor) gives an implied multiplier of about
   `2^272 / 2^307 / 2^340` at b=256/384/521, i.e. an implied constant
   C≈15–17 in `2^(C sqrt b)`, because asymptotically harmless `sqrt(b)`
   terms are comparable to `X_b` here. The paper's own explicit lower bounds
   on the truncation degree K already imply K ~ 2^57 at b=256 (even the
   absolute floor s=1 gives K ~ 2^42), i.e. exabyte-scale arrays for K
   coefficients at 256-bit field elements.
4. **No subroutine decouples into a practical tool for our bottlenecks**
   (m=6 decomposition check, 6SUM/3SUM, norm zero-divisor tests, linear
   algebra, relation search). Short-rank elliptic nets/EDS were already
   tested and are worse than Semaev on x-coordinates; the Gaussian interval
   sum evaluator is an analytic integer-lattice primitive with no mapping to
   finite-field decomposition/6SUM; interpolation-before-division is p-adic
   bookkeeping. Recommended disposition: **close the full L[1/2]
   implementation route and any "replace theta by n^(1/3)-scale routines"
   engineering track**; at most run a tiny exact correctness toy
   (Examples 3.3, 6.2, 7.1) for paper review, not for speed.
5. **No credible short-term path from this paper to practical O(n^(1/3)) or
   to beating rho/BSGS at 128/256/384/521.** Replacing theta/frequencies by
   n^(1/3)-scale methods would require a new primitive: an exact/polylog
   evaluator (or whole-query batching) of a net-weight sum over an
   exponential digit sphere, with dimension-dependent factors collapsed.
   That primitive is not supplied by this paper or by any of our exhausted
   routes.

---

## 1. Parameters and exponent reality check

### 1.1 Parameter rule (4.1)

For bit length b: `a=ceil(sqrt b)`, `L=ceil(log2 b)`,
`d=ceil(sqrt(12b/L))`, `g=ceil(a/d)`, `e=ceil(b/(2a))`,
`A_rad=2^e`, `B=A_rad^2+1`, `Y=B^g`. Digits: `k0 <= a`,
`x in Z^{k0}`, `||x||_2 = J <= J* = a(B-1)^2/4`.

| b | a | d | g | A_rad=2^e | B≈ | log2 Y | J*≈ | k0≤ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 (toy) | 4 | 7 | 1 | 2^2 | 17 | 4.09 | 256 | 4 |
| 32 (toy) | 6 | 9 | 1 | 2^3 | 65 | 6.02 | 6144 | 6 |
| 64 (toy) | 8 | 12 | 1 | 2^4 | 257 | 8.01 | 1.31e5 | 8 |
| 128 | 12 | 15 | 1 | 2^6 | 4097 | 12.00 | 5.03e7 (2^25.6) | 12 |
| 256 | 16 | 20 | 1 | 2^8 | 65537 | 16.00 | 1.72e10 (2^34.0) | 16 |
| 384 | 20 | 23 | 1 | 2^10 | 1048577 | 20.00 | 5.50e12 (2^42.3) | 20 |
| 521 | 23 | 26 | 1 | 2^12 | 16777217 | 24.00 | 1.62e15 (2^50.5) | 23 |

At every practical size in the table g=1, so `Y=B≈2^{ceil(b/(2a))*2}`,
which is larger than the asymptotic `2^{X_b/sqrt(12)}` because d>a and the
ceilings are coarse. This is why exact finite-size exponents exceed the
leading formula by 19–24 bits.

### 1.2 Leading and exact-integer bit exponents

`X_b=sqrt(b log2 b)`; leading `=sqrt(12)X_b`;
`Y^10` exponent `=10 log2 Y`; local node/query term
`=6 log2 Y + (d/2) log2 b` (the paper's `Y^6 b^(d/2)`).

| b | X_b | leading `sqrt12 X_b` | rho b/2 | cube b/3 | exact `Y^10` | exact `Y^6 b^(d/2)` | exact max | exact − rho | leading − cube |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 8.00 | 27.7 | 8.0 | 5.3 | 40.9 | 38.5 | 40.9 | +32.9 | +22.4 |
| 32 | 12.65 | 43.8 | 16.0 | 10.7 | 60.2 | 58.6 | 60.2 | +44.2 | +33.2 |
| 64 | 19.60 | 67.9 | 32.0 | 21.3 | 80.1 | 84.0 | 84.0 | +52.0 | +46.6 |
| 128 | 29.93 | 103.7 | 64.0 | 42.7 | 120.0 | 124.5 | 124.5 | +60.5 | +61.0 |
| 256 | 45.25 | 156.8 | 128.0 | 85.3 | 160.0 | 176.0 | 176.0 | +48.0 | +71.4 |
| 384 | 57.42 | 198.9 | 192.0 | 128.0 | 200.0 | 218.7 | 218.7 | +26.7 | +70.9 |
| 521 | 68.57 | 237.5 | 260.5 | 173.7 | 240.0 | 261.3 | 261.3 | +0.8 | +63.8 |

All entries suppress the paper's `D*`. Even the "exact max" column is only
the paper's `T/D*`; it is not an upper bound on real work, it is a lower
estimate of the paper's own arithmetic before hidden factors.

### 1.3 Growth needed to beat n^(1/3) (and rho) at these sizes

To make a bound of the form `c X_b` beat `b/3` at a given b requires
`c < (1/3)sqrt(b/log2 b)`: at b=256/384/521 the threshold constants are
**1.886 / 2.229 / 2.533**, versus the paper's 3.464. At b=256 leading
already exceeds the entire cube-root budget by 71 bits, so there is negative
room for `D*`; at b=521 leading still exceeds b/3 by 64 bits. Moreover the
threshold grows with b, so **no fixed constant c gives O(n^(1/3))
asymptotically**: a different functional form (exponent 1/3 rather than
`sqrt(b log b)`), or a new mechanism, is needed. To beat rho with leading
formula, threshold c is `(b/2)/X_b` = 2.14 / 2.83 / 3.34 / 3.80 at
128/256/384/521; only 521 clears it, and the exact integer rule does not
(261.3 > 260.5) before D*.

---

## 2. Subroutine-by-subroutine engineering breakdown

The table below summarizes finite-size costs at b=256 (a=16, d=20, g=1,
B=Y=65537, log2Y≈16); b=128 is roughly 12 bits smaller in `log2Y` and
b=384/521 roughly 4/8 bits larger (`log2Y`=20/24). "Model" entries use the
paper's explicit lower-bound formulas with optimistic choices
`s≈a+gd=36`, `H_W=Y`, `H_C=1`, actual chain digit squares sum `<=dY^2`;
they are order-of-magnitude audits, not proofs of lower bounds for every
input, and dropping assumptions only enlarges the hidden factors.

### 2.1 Elliptic-net `W_v` and determinant (Lemma 3.1, (3.2))

- **Object.** `R_j=(x_j,y_j)`, `R_v=sum [v_j]R_j`; ring
  `A=Z[a_i,x_j,y_j]/(y_j^2+L(x_j)y_j-N(x_j))`; `E_j=Z_j^2`,
  `D=prod E_j prod_{i<j}(x_i-x_j)`. Lemma 3.1:
  `D^{H^2} W_v in A`, weighted degree `O(s^2 H^2)` for `||v||_1<=H`
  (s = rank/number of points). Confluent determinant of size
  `u=sum |v_i|`; base case rank 1 is division polynomials, rank 2 has
  explicit small formulas (`W(1,-1)=x2-x1`, `W(2,1)=2x1+x2-slope^2`, ...),
  all-ones rank 3/4 numerators `N3` (6 terms) / `N4` (24 terms) divide by
  Vandermonde `V_r` and norm to `V3^2 S3`, `V4^4 S4`.
- **Toy.** For b=16, B=17, Y=17, small-index nets are easy; rank-1 EDS and
  rank-3/4 nets were already tested in probe #3 (`ELLIPTIC_NETS...`):
  net numerator is a sign-cover factor, x-only norm is Semaev, and F4 on
  nets is equal-or-worse than Semaev (B=3: 722 max cols/5.9 s vs 125/0.06 s;
  B=4 timeout vs 0.6 s). On known points `W_v=0` is just group-law addition,
  cheaper by EC operations.
- **Crypto scale.** At b=256, query ordinary-net index norm is bounded by
  `H_W <= Y D*`, with `Y=65537=2^16`; `D^{H^2}` and weighted degree
  `O(s^2 H^2)` give exponents `H^2≈2^32`, `s^2H^2≈2^{42}` before any
  `D*`. These polynomials are never materialized: the paper evaluates them
  as truncated theta series after degeneration. Preprocessing of rank≤2
  fixed large indices uses `(3.4)`/memoization polynomial bit time, but does
  not apply to rank s≈36 in a query.
- **Hidden `D*`:** `H_W` and `H_C` enter the clearing exponent
  `e0=h0 H_W^2+(H_C+2)^2 sum b_nu^2` (below); `H_W<=Y D*` and
  `H_C<=D*` appear squared, so their `D*` powers are hidden in the same
  symbol. Toy/benchmark value: small rank only; no x-only decomposition
  gain (already closed).

### 2.2 Regularized quotient `C_{b,v}` ((3.5)–(3.8))

- **Object.** `X_v=x_1 W_v^2-W_{v+e}W_{v-e}`;
  `C_{b,v}=sum_{j=0}^{l_b} c_j X_v^j (W_v^2)^{l_b-j}` with
  `l_b=(b^2-1)/2`, `psi_b(x)=sum c_j x^j`. No division by `W_v` or by `b`.
  Identities: `W_{bv}=W_v C_{b,v}`, `C_{bc,v}=C_{b,cv}C_{c,v}`; at
  `W_v=0`, `C_{b,v}=b X_v^{l_b}` (nonzero for odd order/prime-to-p indices
  as used). Degree bound (3.8):
  `D^{(H+2)^2 b^2} C_{b,v} in A`, weighted degree
  `<=30 s^2 (H+2)^2 b^2`.
- **Toy.** `b=3,5` quotients are small division-polynomial expressions; in
  Example 3.3 (E/F13 order 9) one explicitly sees a factor `p1` vanishing at
  intermediate index while the telescoping combination remains valid.
- **Crypto scale.** For b=256 chain base-Y digit sizes are up to `Y≈2^16`,
  hence `l_b≈b^2/2≈2^31` and weighted degree constants `s^2 b^2 Y^2`
  ~ `2^{?}` before D*; cannot form `C` as polynomial. Theta formula (5.7)
  expresses `C_{b,v}` via `H_b=Theta(Z^b,t)/Theta(Z,t)` and `Lambda(t)`
  with unit factors; no variable-argument zero testing. Hidden factors:
  `(H+2)^2 b^2` carries `b^2=Y^2` and index norm squared; `C` is the main
  reason the chain-clearing exponent `e0` contains `sum b_nu^2` ~ `dY^2`.

### 2.3 Telescoping `Omega` (Prop. 3.2, (3.9))

- **Object.** For odd `M` prime to p annihilating points, chain
  `0=A_0<...<A_t=M` with odd differences `b_j=A_{j+1}-A_j`,
  `Omega(v)=sum_{j<t} C_{b_j,v} W_{(A_{j+1}+A_j)v+2e}
  prod_{h!=j,j+1} W_{2A_h v+e}`. Regular identity
  `Omega(v)=C_{M,v} W_{Mv+2e} prod_{h=1}^{t-1} W_{2A_h v+e}` even when
  partial products vanish; under annihilation, `Omega(v) != 0 iff R_v=O`.
  Base-Y expansion of M splits even digits as `c=(c-1)+1`, giving at most
  `2d` steps; each term has at most `4d-1` ordinary nets and `d` small
  quotients (using (4.3) `C_{cY^h,v}=C_{c,Y^h v} prod_{j<h} C_{Y,Y^j v}`).
- **Toy.** Example 3.3 gives the exact table on `y^2=x^3+x+1` over F13,
  point order 9, endpoints `0,1,4,9`; at i=8 intermediate `p1=0` yet the
  identity works; at i=0 and 9 represented point is same but weights differ.
  This is the ideal unit test for the zero-handling logic.
- **Crypto scale.** t≤2d=40 terms at b=256; products up to `4d-1=79` nets
  and `d=20` quotients. Cost is dominated by the product's clearing
  exponent `e0` and theta evaluation, not by the outer sum. Hidden
  `D*`: number of chain summands/terms is swallowed into `D*` in §10
  ("chain summands" in Lemma 10.1). Also isolation relies on the balanced
  digit sphere being unique shortest (gap ≥2), so cancellations on other
  spheres are allowed; exact equality/boundary conventions in slopes matter
  for implementation.

### 2.4 Sphere query and balanced digit search (§4.2–4.3)

- **Object.** Digit vector `x in Z^{k0}`, `val(x)=sum_{j<k0} B^j x_j`,
  `||x||_2=J`, centers `C`; weights use `v=i=C+val(x)` (order) or
  `v=(i,-1)` (search for `Q=[i]P`, after checking `O, ±P`). Lemma 4.1:
  within `|i-C|<=(B^{k0}-1)/2`, the balanced expansion is the unique
  shortest representation and every other has squared norm larger by ≥2.
- **Counts.** `J*=a(B-1)^2/4`; balanced digits have `|x_j|<=(B-1)/2`.
  Order search tries `1<=k0<a`, `4a<=A<=8aB+1`, `C=A B^{k0}`,
  `0<=J<=J*`; logarithm search fixes k0 and tries centers
  `C=A B^{k0}` for `0<=A<=ceil(r/B^{k0})` and same J range. Digit recovery
  tries all `|x_{k0-1}|<=sqrt J` and costs at most
  `a(2 floor(sqrt J*)+1)` further queries.
- **Concrete b=256.** `J*≈1.72e10 (2^34)`; naive worst-case order spheres
  `(a-1)(8aB-4a+2)(floor J*+1)≈2^{60.9}`; recovery multiplier
  `a(2 floor sqrt J*+1)≈2^{22.0}`. At b=384: spheres `2^{73.9}`, recovery
  `2^{26.5}`; at b=521: `2^{86.5}`, `2^{30.8}`. Toy b=16: `J*=256`,
  spheres ~`2^{18.6}`, recovery `2^{7.0}`; b=32 ~`2^{26.5}` and `2^{9.9}`.
  Preprocessing: direct test multiples up to `8aB`; `O(a+gd)=O(sqrt b)`
  columns at b=256 ~36; shifts `0..2j-1` avoid `O/±` previous points
  (`O(a^2)` exclusions, trivial); `r>8aB` holds for crypto sizes. Memory
  small (small vectors/columns), but not the bottleneck.
- **Hidden `D*`:** all centers, `J` values, digit-recovery queries, chain
  summands and "small-order scan" are folded into one `D*` in "at most
  `D*` queries including recovery" (line 479) / Lemma 10.1. Their product
  is what makes the implied `D*` coefficient ~10–17 at b=256–521; see §3.
  **Do not run the literal sphere enumeration at toy crypto sizes**: at
  b=16 even the outer count is ~2^19 and a single query bound ~2^40 ops;
  unit tests should test examples like 3.3, not full search.

### 2.5 Common degeneration and Tate/theta truncation (§5)

- **Object.** Deform all points with parameter S to nodal `y^2+xy=x^3`
  (`a_1(S)=1+(a_1-1)S`, `a_i=a_i S`, etc.): `Theta(Z,t)=sum_l (-1)^l
  t^{l(l-1)/2} Z^l`, `Lambda=prod_{a>=1}(1-t^a)^3`,
  `H_b=Theta(Z^b,t)/Theta(Z,t)`. Choose `u_j`, set
  `xi_j=u_j/(1-u_j)^2`, `eta_j=u_j^2/(1-u_j)^3`. Tate integral formulas
  (5.4)–(5.5) with `A_4=-5S^3`, `A_6=-(5S^3+7S^5)/12`, solve the
  coordinate-change Jacobian unimodular at `(1,0,0,0,0),(S,t=0)`, obtain
  `t(S)=-S+O(S^2)`. Formulas (5.6)–(5.7) express `W_v,C_{b,v}` using
  theta/`H_b`. Each branch combination `epsilon in {±}^s` gives 2^s
  branches (same branch per column); `2^s<=D*` choices. Truncate to degree
  `K>=max(4Y^2,128s^2(e0+1))` with `e0=h0 H_W^2+(H_C+2)^2 sum b_nu^2`;
  `deg G<=K`.
- **Degrees/constants at b=256.** With our optimistic model
  `s=36`, `H_W=Y`, `H_C=1`, `h0<=4d-1=79`, `sum b_nu^2<=dY^2`,
  `e0≈13dY^2≈2^{38.0}`, so `K≈128 s^2 e0≈2^{57.4}`. At b=384/521:
  `e0≈2^{48.2}/2^{56.4}`, `K≈2^{66.1}/2^{74.6}`. Even the absolute floor
  `s=1,H_W=0,H_C=1,sum b_nu^2=Y^2` gives `K>=128*9*Y^2≈2^{42.2}` at 256
  (`2^{50.2}` at 384, `2^{58.2}` at 521). Since K+1 coefficients are
  stored and each coefficient in `R=Z/M0Z[t0]/(f~)` needs at least
  `m log2 p` bits (for prime field ≥b bits), storing one truncated series
  array costs at least `K*b` bits: model log2 memory ≈
  **65.4 / 74.7 / 83.7 bits**, i.e. exabytes at 256, zettabytes at 384,
  yottabytes at 521; floor model still ~2^50/2^59/2^67 bits.
- **Time.** Truncated multiplication/inversion through degree K is
  `O(K^2)` coefficient ops; powers via repeated squaring; Horner
  composition `O(K^3)`; lemma bounds long part by
  `D*(K^4+NK+N^3+K+N)`. With K model, `K^4` log2 = **229.4 / 264.3 /
  298.5** per group; `O(1+sqrt K)` theta triangular indices (sqrt K≈2^{28.7}
  at 256) and 2^s branches are further concrete counts. The paper bounds
  `K<=Y^2 D*` and `K^4<=D* Y^8` by absorbing D*-powers; at b=256 our
  K/Y^2≈2^{25.4}, so `K^4/Y^8≈2^{101.4}` must be supplied by the implied
  D* constant (104.3 at 384, 106.5 at 521). These are from the paper's
  explicit lower-bound formulas, not worst-case padding.
- **Toy note.** The theta formulas are formal power series; toy verification
  at rank 1/2 with small `b=3,5` and truncation K=O(10–30) is feasible as a
  correctness test (compare `W_v,C_{b,v}` against direct net/determinant),
  but says nothing about full-query scale.

### 2.6 Rational identity, interval constraints, Gaussian sums (§6, §8–9, App. A)

- **Lemma 6.1 weights.** `A>=2` even, `B=A^2+1`, `N0=4B`,
  `H_h=floor(h N0^2/12)`; rational weights `c_0..c_{H_h}` with
  `sum_j c_j a_j(z)=1` on residues `z in (Z/B)^h`. Construction uses
  theta modular forms / Weil representation; explicit deterministic
  construction in proof enumerates one-coordinate polynomials
  `V_b` in `Q[X]/(X^{H_h+1})`, retains at most `H_h+2` vectors, solves
  exact elimination with minor determinant bound. Example 6.2: A=2, h=2,
  B=5, `H_h=66`; `c0=1, c2=-15, c66=1/3` works (zero label
  `(a0,a2,a66)=(1,0,0)`, others `(0,1,48)`); cleared weights `3,-45,1`
  illustrate char 3. At b=256, B=65537, `N0≈2.6e5`,
  `H_h≈(4/3)h B^2`: even h=1 gives `H_h≈2^{32.2}` weights, h≈20 gives
  `≈2^{36.6}`; at 384/521 multiply by `2^8/2^{16}`. Thus low-level weight
  tables have `~h B^2` entries (paper: lengths `<=B^2 b^{O(1)}` each,
  `h<=2g+2`), each potentially with huge cleared denominator; the explicit
  determinant bit length of weights/common denominator is hidden inside
  D*/`M0` (practical implementation would need weights directly mod p or
  p-adic valuation without materializing giant rational denominators).
- **Signed cone/ball/slopes (§6.2–6.3).** Telescoping indicators
  `H_0,H_lambda,H_infty` with `lambda_j=B^{2j}/(4K)`; at most
  `(2g+4)^d` slope/sign choices, each choice `d` affine interval
  constraints; one common top ball `sum_y z_y^2<=V*`; parity substitution
  for odd L bijective; Lemma 6.3 says integer-weighted expansion agrees
  mod `t^{K+1}` with `D_w` times chosen contribution. At b=256
  `(2g+4)^d=6^{20}≈2^{51.7}`; at 384/521 `6^{23}≈2^{59.5}`,
  `6^{26}≈2^{67.2}`—a major hidden multiplier.
- **Damped congruences/Theorem 9.1.** After clearing denominators, use
  modulus `M0=p^{e+1}`, ring R; apply damping (8.3) with precision `P_f`,
  Fourier periods `L'_i`, weights `W_f`, frequencies `N_f=prod L'_i`.
  Prop 8.1 bounds number of calls per scalar node, including auxiliary
  primes and interpolation, by `D* Y^4`. Each call is an unrestricted-type
  sum (8.4) in `s=O(sqrt b)` variables with `d'<=d` affine intervals:
  `sum_{z in Z^s} e^{-pi G(z)} e(Q(z)) prod 1_[a_i,a_i+L_i)(p_i(z))`.
  Theorem 9.1 cost per call:
  `2^{O(s+d log log(b+4))}(1+log2(2L)+log2(b+2))^d b^{O(1)}` bit ops
  and `2^{O(s+d log log(b+4))} b^{O(1)}` working bits; Appendix A
  unrestricted Gaussian with rational phase costs `2^{O(s)}` times
  polynomial in data length/precision/negative minimum, deterministic via
  closest-vector/Voronoi/LLL lists and one recursive child per doubling
  level.
- **b=256 estimates.** `s` model 36, d=20; `log2 log2(b+4)≈3.05`, so
  exponent `O(s+d log log b)` is ~60–100 bits (paper bounds this by
  `D* n^{d/2}`: `n^{d/2}` exponent 80 bits, plus D*). Interval lengths
  have `log2 L=O(X_b)` (up to ~45–60 bits at 256), so the factor
  `(1+log2 2L+...)^d` contributes on the order of `60^{20}≈2^{118}`
  before the `b^{O(1)}`; together the per-frequency cost is ≥~2^{80–100}
  in the paper's optimistic accounting (`D* n^{d/2}`, exact `n^{d/2}=2^80`
  at 256, `2^{98.7}` at 384, `2^{116.7}` at 521). Frequencies per node:
  `N_f <= D* (B^2 n^{O(1)})^{2g} <= D* Y^4` (`2^{64}` at 256, `2^{80}`
  at 384, `2^{96}` at 521, times D*). Thus per node the paper's
  bound `D* Y^4 n^{d/2}` is ~`2^{144}` at 256 (`2^{178.7}` at 384,
  `2^{212.7}` at 521) before the node count and D* from other factors.
- **Toy.** Lemma 6.1 Example 6.2 (66-degree ring) is a few-line exact
  rational/modular check; the unrestricted Gaussian routine at s=1,2,3,
  d=1,2 and small intervals can be compared with brute force, but s=36,
  d=20, interval lengths 2^45 is completely out of reach.

### 2.7 Interpolation, auxiliary primes, CRT, p-adic recovery (§7–8, Lemma 10)

- **Interpolation before division.** Clear rational weights to integers
  with common denominator `D_w`; write `M0=p^{e+1}` (`e=v_p(D_w)`),
  lift units to `R=(Z/M0Z)[t0]/(f~)`, use interpolation nodes
  `lambda in k^*` count `N=1+E*+3K r0 J0 <= Y^2 D*` (our model N≈6K:
  log2 ~59.9/68.7/77.2 at 256/384/521). Truncated `U^{P}U'^{J0}` trick
  (7.3) gives degree `<N`; Lagrange interpolation in R[t] recovers
  `Hhat`; keep coefficients 0..K, reduce coordinates mod M0, divide by
  `p^e` as integers and multiply by `(D' mod p)^{-1}`. Example 7.1
  (p=3, modulus 9/27, weights 3,-45,1) shows division must occur after
  interpolation/shared lifts; two different lifts of the same unit can
  change mod-4 answer. Naive Lagrange O(N^3) ring ops: model log2
  **179.8 / 206.0 / 231.6** per group; `K^4` term ~229/264/299 per group.
- **Integer reconstruction/auxiliary CRT (§8.1).** At a fixed scalar node
  and auxiliary prime, represent remaining bases as integer polynomials
  of degree `<m` in X over Z in `[0,M0)`. Sum of products `Z` has
  `deg Z<=D_Z=(m-1)W`, `||Z||_1<=U_Z=(2C+1)^s M0^h (mM0)^W`, where W is
  total exponent (at most `3J0` times number of pairs; W≤D*). Choose odd
  auxiliary primes `l>D_Z+sum deg V_j+2`, skip primes killing an entire
  `V_j`, and take primes until product exceeds `2U_Z`. Trial division up
  to `J=16T^2` (with T summing prime threshold, b0, bit length of 2U_Z,
  and 4) is claimed enough via `pi(J)>=2T`. At each prime, enumerate
  powers of a primitive root `rho` of F_l, get interpolation/CRT residues
  of (8.1), approximate the analytic sum to enough absolute error to round
  (error <1/4), then CRT back to Z and reduce mod M0.
- **Concrete b=256/384/521.** For prime field m=1, `D_Z=0` and deg V_j=0
  (auxiliary degree polynomial is constant), so the prime threshold is
  O(1); this is the most favorable case. But W is still huge: scalar
  digits satisfy `|x_j|<=sqrt J*` so `C>=sqrt J*≈2^{17}/2^{21}/2^{25}`,
  `J0=C^2+1≈2^{34}/2^{42.3}/2^{50.5}`, `W>=3J0` (number of pairs≥1),
  and `log2 M0>=log2 p≈b`. Hence the **bit length of `U_Z`** satisfies
  `log2 U_Z >= W log2 M0 ≈`
  **1.3e13 bits (2^{43.6}) / 6.3e15 bits (2^{52.5}) / 2.5e18 bits
  (2^{61.1})** at 256/384/521 (1.6 TB / ~0.8 PB / ~300 PB just for one
  integer coefficient of Z; actual W includes more pairs and may be far
  larger). A CRT modulus `>2U_Z` therefore needs at least that many bits
  of prime product: even with tiny primes, on the order of `2^{43–61}`
  auxiliary primes, each requiring an analytic sum call (paper absorbs
  this into `D*Y^4` calls, but the concrete count is enormous and
  `D*Y^4` headroom is `2^{64}/2^{80}/2^{96}`). Deterministic trial
  division to `J=16T^2` with `T≈log2 U_Z≈2^{43–61}` is itself physically
  impossible; a larger-prime tradeoff would be needed. CRT registers of
  `L` bits require D* multiplier at least `L/Y^2` just for space.
  For extension fields m>1, `D_Z=(m-1)W` and `sum deg V_j` become huge,
  and auxiliary primes must exceed that threshold, making the bounds far
  worse.
- **Toy.** Example 7.1 and Lemma 6.1 weights are exact and tiny; a
  single-prime CRT toy (rep-unit integers, modulus 9/27) is easy; full
  auxiliary-prime CRT/interpolation at s=1 toy is still manageable only
  for tiny primes/degrees. No crypto relevance to the reconstruction cost
  beyond confirming logic.

### 2.8 Tape schedule and outer cost (§10, Lemma 10.4)

- **Object.** Single two-sided tape; origin marker; left side local
  work/arguments, right side stored arrays/saved control; records of ≤D*
  bits; head scans cost charged; local node calls copy arguments left and
  return one R element across marker; Lemma 10.4 gives transition bound
  `(1+R0)^{O(1)}[(G+N0+1)(1+S+S0)+N0(L0+1)(1+S0)]`. Applied to
  Lemmas 10.1/10.3: `G<=D*Y^8`, `N0<=D*Y^2`,
  `L0<=D*Y^4 n^{d/2}`, giving
  `T <= D*(Y^10 + Y^6 n^{d/2})`. At b=256, `Y^10` log=160, local
  `Y^6 n^{d/2}` log=176; at 384 200 vs 218.7; at 521 240 vs 261.3.
- **Engineering reading.** Single-tape engineering is irrelevant for a
  parallel/RAM implementation (it only adds scan-factor bookkeeping), but
  its counting confirms the two dominant exported terms: outer array
  access `Y^8 * Y^2 =Y^10` and node evaluations `Y^2 * (Y^4 n^{d/2})`.
  The real practical blockers are not the tape factor but the explicit
  outer counts and K/CRT/table sizes hidden in D*, summarized next.

### 2.9 Subroutine cost summary (b=256 unless noted)

| Subroutine | Key degree/count at b=256 | Memory/preprocessing | Hidden D*/constant | Paper log2 scale |
|---|---|---|---|---|
| `W_v` determinant | `H_W<=Y D*≈2^{16}`, `D^{H^2}`, wt deg `O(s^2H^2)` | not materialized; theta formal | `H_W^2`→`e0`, `H_C^2` | inside local `Y` terms |
| `C_{b,v}` quotient | `l_b≈b^2/2≈2^{31}`, wt deg `D^{(H+2)^2b^2}` | theta/`H_b` only | `b^2≈Y^2`, `H^2` | inside `Y^0..Y^?` |
| `Omega` telescoping | `<=2d=40` chain terms; ≤79 nets, ≤20 quotients | small outer | chain summands count | D* |
| Sphere search | `J*≈2^{34}`, order spheres `2^{60.9}`, recovery `2^{22.0}` | `O(a+gd)≈36` columns; trivial shifts | `a^3B^3`, recovery | D* multiplier `2^{61}` |
| Tate/theta | `K` model `2^{57.4}` (floor `2^{42.2}`); `sqrt K≈2^{28.7}` | `K*b≈2^{65.4}` bits model; `K^4` per group `2^{229}` | `K^4/Y^8≈2^{101}` | replaces `Y^?` local |
| Slopes/signs | `(2g+4)^d=6^{20}` choices | counters only | slope partition count | D* multiplier `2^{51.7}` |
| Branch choices | `2^s`, s≈36 (s=a gives 2^{16}) | branch multiplier | 2^s | D* multiplier `2^{16–36}` |
| Rational weights/Gauss | `H_h≈(4/3)hB^2≈2^{32–39}`; `N_f<=D*Y^4≈2^{64}`; per freq optimistic `2^{~80–100}` | tables ≥`2^{32–39}` entries; huge denominators | `h`, freq, intervals | `Y^4 n^{d/2}`→`2^{144}`/node |
| Interp/CRT | `N≈2^{59.9}`, `N^3≈2^{180}`; `U_Z` bitlength ≥`2^{43.6}` bits; ≥`2^{43}` primes | CRT register ≥1.6 TB (256), ≥0.8 PB (384), ≥300 PB (521) | auxiliary primes+trial div | outer `Y^8 D*` |
| Tape | single head; `G<=D*Y^8`, `N0<=D*Y^2` | space claim `D*Y^2` bits vs real K arrays | D* multiplier | `2^{160},2^{176}` |

---

## 3. Explicit hidden-`D*` audit at b=256/384/521

The paper's D* is a single symbol for any `2^{O(sqrt b)}` factor; products
and fixed powers of D* are declared to have the same form. That is valid
asymptotically because `sqrt(b log b)` dominates `sqrt b`, but at
b=256–521 the two scales are comparable (`sqrt b`=16–23 bits vs
`X_b`=45–69 bits), so every hidden `sqrt b` multiplier matters. The table
unfolds only explicitly listed worst-case counts from the paper (with the
same optimistic s≈a+gd model above):

| Hidden multiplier (bits of log2) | b=256 | b=384 | b=521 | Source |
|---|---:|---:|---:|---|
| Integer ceiling penalty: exact max − leading | 19.2 | 19.8 | 23.8 | table §1.2 |
| Slope/sign choices `(2g+4)^d` | 51.7 | 59.5 | 67.2 | §6.3 |
| Branch choices `2^s` (s≈a+gd; parentheses s=a) | 36 (16) | 43 (20) | 49 (23) | §5.1 |
| Order sphere centers `(a-1)(8aB-4a+2)(floor J*+1)` | 60.9 | 73.9 | 86.5 | §4.2 |
| Digit recovery queries `a(2 floor sqrt J*+1)` | 22.0 | 26.5 | 30.8 | §4.2 |
| `K` model log2 (`K/Y^2` ratio) | 57.4 (25.4) | 66.1 (26.1) | 74.6 (26.6) | §5.2, (5.2) |
| `K` model floor `s=1,H_W=0` | 42.2 | 50.2 | 58.2 | optimistic floor |
| `K^4/Y^8` excess over outer term | 101.4 | 104.3 | 106.5 | Lemma 10.1 |
| `N≈6K` / `N^3` | 59.9 / 179.8 | 68.7 / 206.0 | 77.2 / 231.6 | (7.4) |
| `K` coefficient array memory `log2 Kb` bits | 65.4 | 74.7 | 83.7 | ≥b bits/coeff |
| `log2 U_Z` (bit length of coefficient bound) | 43.6 | 52.5 | 61.1 | §8.1 |
| Unfolded five-factor D* sum (slopes+branches mid+spheres+recovery+K^4/Y^8) | **272.0** | **307.1** | **340.0** | C≈17.0/15.7/14.9 in `2^{C sqrt b}` |
| Same, branch low `s=a` | 252.0 | 284.1 | 314.0 | C≈15.8/14.5/13.8 |
| Total projected outer work `spheres+branches+slopes+recovery+K^4` (ignoring other D*) | **400.0** | **467.1** | **532.0** | log2 operations |

Reading:

- Even **one** factor already breaks practicality: slope partitions alone
  are `6^20≈3.7e15` groups at b=256 (if all worst-case choices are
  realized or counted); sphere centers are `2^{61}`; K alone has ~2^{57}
  coefficients, so storing one series is exabytes. One does not need to
  trust the product estimate to reject the implementation.
- The paper's own formulas give `K >= 128 s^2(e0+1)` and
  `K <= Y^2 D*`. With our model K/Y^2≈2^{25–27}, so the single D* in the
  final bound must be at least ~2^{25–27} just to reconcile K<=Y^2 D*;
  adding `K^4/Y^8` makes it ≥2^{101–107}; adding the query/group counts
  makes the implied C≈15–17. These are consequences of the paper's
  printed bounds, not extra assumptions about implementation.
- Could clever engineering remove some factors (fast interpolation, avoid
  enumerating every J, pruning empty slope regions, sharing nodes across
  branches, batching queries)? Possibly each by polynomial/fixed factors,
  but **not** the K/truncation/CRT storage lower bounds and not the
  exponential-in-dimension Gaussian cost without a new mathematical
  algorithm. No such optimization appears in the paper.

---

## 4. Standalone subroutine candidates for our bottlenecks

Our open bottlenecks remain the practical m=6 decomposition check
(sub-`B^3` 6SUM oracle, structured zero-divisor test in `A⊗A` at
`O(N^{1/2+o})`), 3SUM/6SUM indexing, norm tests, linear algebra, and
relation search (see frontier/exhaustion docs). Assessed candidates:

| Candidate | Smallest implementable benchmark | Honest expected gain for our bottlenecks | Disposition |
|---|---|---|---|
| Elliptic-net zero test / short rank nets (`W_v`, rank 1/2 identities, all-ones N3/N4) | Exact net recurrence and `N3,N4` vs Semaev on F101; rank-2 `W(1,1,1)=N3/V3`; rank-1 EDS identities. **Already done** in probe #3/EDS §63, output worse/equal to Semaev in F4; known-point zero test is O(1) EC additions. | None. Norm of net numerator is Semaev (`Norm N3=V3^2S3`, `Norm N4=V4^4S4`); decomposition needs x-only polynomial, so no degree/sparsity gain; saturation adds variable/cost. | Closed (already negative). |
| Regularized quotient `C_{b,v}` / telescoping `Omega` | Example 3.3 on E/F13 order 9 (endpoints 0,1,4,9): compute rank-1 `C_b,v`, `Omega(i)` table, check intermediate zero `p1(i=8)` and identity at i=0,9; compare to naive division weights. | None for decomposition/6SUM/LA; it is a zero-safe weight indicator for one linear relation, useful only inside the full query. Could serve as sanity check of paper Prop 3.2. | Optional tiny audit only. |
| Gaussian interval sum evaluator (Theorem 9.1 / App. A) | s=1,2,3 rational positive-definite Gaussians, d=1,2 small half-open intervals, rational quadratic phase; compare damped/Fourier/endpoint extrapolation vs brute force on small boxes; verify absolute error. Medium effort. | None known. It evaluates analytic exponential sums over integer lattices; no reduction from finite-field point decomposition / 6SUM / norm zero tests / relation search is supplied. It does not replace any exhausted primitive; without the full net+degeneration chain it cannot count elliptic relations. | Not recommended for ECDLP bottlenecks. |
| Rational-weight construction / interpolation before division (Lemma 6.1, Example 6.2, Example 7.1) | Exact rational elimination for A=2,h=2,B=5,H=66 to recover `c0=1,c2=-15,c66=1/3`; check cleared weights `3,-45,1` mod 3 and late-division example mod 9/27. Very small. | None for speed; verifies p-adic-safe reconstruction and shared lifts, only relevant to full algorithm. | Optional correctness toy / close. |
| Rank-1/2 net identities / EDS | Already covered by EDS/Somos §63 and probe #3; no new benchmark needed. | None; previous audits show generic BM complexity, no scalar extraction. | Closed. |
| Point counting/Pohlig-Hellman subroutines | Standard Schoof/SEA; existing libraries. | None for bottleneck; only order setup overhead. | Not a bottleneck. |

**Smallest implementable benchmark (if any):** a ~100-line exact-arithmetic
Python script implementing (i) Example 3.3 (F13, order 9, `W_n` via
division polynomials, regularized `C_b`, `Omega` table), (ii) Example 6.2
weights and cleared-weight evaluation in `Z/9Z`/`Z/27Z`, (iii) Example 7.1
late-division check. It tests paper bookkeeping/correctness, **not** ECDLP
performance; expected gain for our practical bottlenecks is zero. No
Gaussian interval evaluator benchmark is justified unless a human review
of the paper's correctness is funded; even then it cannot help m=6/6SUM.

---

## 5. Can theta sums / huge frequencies be replaced by n^(1/3)-scale methods?

### 5.1 Where the query cost sits

A sphere query sums a product of net weights over all digit vectors on a
sphere:
`sum_{||x||^2=J} prod W_v(x) prod C_b,w(x) prod Q_rho(x)^{c_rho}`.
Direct enumeration is impossible: number of points on a sphere is roughly
`B^{k0-1} ~ 2^{b(1-1/a)} ~ 2^{b}`. Generic meet-in-the-middle over the
`k0≈sqrt b` digits splits the grid in half (`~2^{b/2}`), i.e. **rho-scale**
`2^{b/2}`, not n^(1/3); no structural shortcut for this digit/knapsack
relation is known (the sphere norm is a quadratic restriction on the
digits, and the target relation is linear in the digit columns). The
paper's only subexponential method is the global analytic route: deform
the curve to a nodal curve, expand all weights as Tate theta series,
convert signed inequalities to cleared rational weights + quadratic
digit ball + slope decomposition, and evaluate each separated sum by
damped Fourier/Gaussian interval summation in `s=O(sqrt b)` variables.
The token cost is per query/group: `Y^4` frequencies × `n^{d/2}`
interval-sum factor (times hidden D*), i.e. paper-optimistic
`2^{176}/2^{219}/2^{261}` at 256/384/521 for the local node term, before
the query multipliers.

### 5.2 Cost of replacing it by an n^(1/3)-scale routine

At b=256/384/521 the total cube-root operation budget is
`2^{85.3}/2^{128}/2^{173.7}`. Even if we only paid the worst-case order
sphere count (`2^{60.9}/2^{73.9}/2^{86.5}`; recovery adds
`2^{22}/2^{26.5}/2^{30.8}` and slope/branch groups multiply further), the
average per-query budget to finish within n^(1/3) would be only
**`2^{24.4} / 2^{54.1} / 2^{87.2}` operations** (and less after slope,
branch, and recovery counts). Current optimistic paper per-query scale is
`2^{176}/2^{219}/2^{261}`, a gap of **~152 / 165 / 174 bits**. Even a
magic `O(1)`-time per-frequency Gaussian evaluator would not suffice
because `N_f<=D*Y^4` frequencies per node and `D*Y^2` nodes remain
(`2^{128}` at 256 before D*); one needs collapsing the entire query sum,
not merely accelerating its inner Gaussian routine.

What new algorithmic primitive would be required? One of:

1. An exact (or deterministic polylog/poly-bit) evaluator of the
   weighted sphere sum over net weights without enumerating the digit
   lattice, with dimension-dependent factors removed—e.g., an algebraic
   identity compressing the `k0≈sqrt b` digit variables and `s=O(sqrt b)`
   theta/Gaussian coordinates into a constant/`O(log b)`-dimensional
   quadratic Gauss sum, or a recurrence/transfer matrix of size
   polylog(b) for the whole product.
2. A way to batch/aggregate all sphere centers and squared lengths (and all
   slope/branch partitions) into one evaluation, rather than one analytic
   sum per `(C,J,group)`; the paper freezes one center, one J, one branch,
   one slope choice at a time.
3. Or an entirely different non-generic prime-field mechanism that avoids
   the digit-sphere sum. This is exactly the previously identified missing
   object (sub-`B^3` 6SUM/decomposition oracle, structured zero-divisor
   test, new coordinate/group-law relation mechanism).

Comparison with exhausted routes: the digit-sphere sum is not the same as
our m=6 factor-base 6SUM, but it shares the barrier—direct MITM gives
`2^{b/2}`; prime-order generic group structure has no known additive
character/FFT shortcut (FFT over Z/n is full-support/Θ(n)); our 3SUM/
6SUM-indexing barriers, rational-map/energy/spectral/probe negatives, and
counting-engine constant audits supply no exact summation primitive of the
required kind. Replacing theta/Gaussian sums by our existing algebraic,
norm, 3SUM, or counting tools lands at rho or worse, not n^(1/3).
Conversely, the paper's Gaussian interval evaluator cannot be transplanted
to finite-field decomposition because the finite-field relation indicator
is encoded only after the full net degeneration/theta identity; there is no
standalone finite-field zero-test from Lemma 6.1/Theorem 9.1.

---

## 6. Constructivity / hidden-cost audit and concrete questions

### 6.1 Schoof, blocks, Pohlig-Hellman, CRT: are there nonconstructive or hidden steps?

- **Point counting (§4.1).** Schoof is cited in polynomial bit time; the
  paper sketches explicit `l`-torsion étale algebra
  `k[x,y]/(psi_l(x), y^2+L(x)y-N(x))` of dimension `l^2-1`, Frobenius
  test `pi^2 R+[q]R=[j]pi R`, linear algebra over product fields, small
  primes whose product exceeds `4 sqrt q`, Hasse bound. This is
  constructive in principle (no GRH/nonconstructive assumption), but
  polynomial bit time has large constants (dimension `l^2`, polynomial
  arithmetic in extension fields); practical implementations use SEA.
  Need `#E` exactly and remove exact powers of 2 and p. It does **not**
  require factoring `#E`: the "blocks" are `2^a`, `p^b`, and the remaining
  odd `M` prime to p, with multipliers `N_E/N_j` coprime; CRT combines
  orders/solutions. (If a reader interpreted "block" as full prime-power
  factorization, that would be an extra cost; the text's `N_j` and
  `gcd=1` construction indicate 2-power/p-power/M only.)
- **2-power and p-power blocks.** Pohlig-Hellman digit recovery for
  `l=2` and `p`: O(block exponent) iterations with `l=2` direct compare;
  for p>3, use Semaev differential of `f_R` with divisor `p[R]-p[O]`,
  Miller chain O(log p) field ops, divide two nonzero differential
  coordinates, test prime-field digit, verify point equation. For prime
  field target p>3, ordinary/supersingular p-block edge cases and
  noncyclic group handling should be checked; this is polynomial overhead
  relative to the main solver, not a hidden `D*` factor. For extension
  fields `k != F_p`, the differential ratio lives in k; checking that it
  lies in the prime field and recovering the digit needs care (audit
  question below).
- **CRT/Pohlig-Hellman do not hide a nonconstructive factorization.**
  What they hide practically is (i) Schoof/SEA setup cost and (ii) the
  enormous §8.1 auxiliary-prime CRT modulus for the scalar/node
  reconstruction: `U_Z` has ≥`2^{43.6}` bits at b=256, so modulus
  `>2U_Z` needs ≥`2^{43}` bits of prime product and `≥2^{43}/log2 l`
  auxiliary primes, each requiring an analytic sum call and exact
  interpolation. This is deterministic and finite but practically
  astronomical; the paper absorbs it into `D*Y^4` call count and `D*`
  arithmetic work. For extension fields `m>1`, the prime threshold
  `D_Z+sum deg V_j+2` itself is huge, making auxiliary primes even more
  expensive.
- **Rounding/precision.** All approximations are explicit dyadic grids,
  Taylor series, exact rational interpolation weights, absolute error
  budgets `2^{-P0}`/`2^{-P}`; final sum is rounded then reduced mod l.
  No real-number oracle is assumed (pi via Machin/arctan, sqrt via scaled
  integer sqrt, exact comparisons for ceilings). Precision requests are
  polynomial in b, not in the lifted modulus M0 (important and plausible),
  but the accumulated bit-length/error constants should be independently
  checked (many `2^{+O(s)}`, `2^{P}`, `W_f`, `B*` factors).
- **Nonconstructive/manuscript-risk items.** Theorem 1.1 (Lean) is a
  different algorithm with unspecified constant c; Theorem 1.2 explicit
  proof is primarily AI-generated and, as of the preprint, "no part ...
  checked and understood by a human"; only two supplementary Lean
  calculations (tape confinement, clock arithmetic) are formalized, taking
  cost/confinement as hypotheses. Bounded-input fallbacks ("handled by
  enumeration") are existential/asymptotic for the theorem, not a
  practical shortcut. Treat all finite-size constants as unverified.

### 6.2 Concrete audit questions for paper correctness/practicality

Correctness/proof bookkeeping:

1. **D* arithmetic.** Confirm that "fixed products and fixed powers of
   D*" are used only asymptotically and identify the largest implied
   constant C needed across all occurrences; at b=256–521 the printed
   bounds require C≈15–17 (or larger) merely to cover slopes, branches,
   sphere counts, K^4/Y^8 and K storage. Is there any step that uses
   `D*` as an actual finite factor in a uniform bound without an
   asymptotic "eventually" qualifier?
2. **K/e0/s bounds.** Verify `K>=max(4Y^2,128s^2(e0+1))`, `K<=Y^2 D*`,
   `N=1+E*+3Kr0J0<=Y^2 D*`, and `D*(K^4+NK+N^3+...)<=D*Y^8` with the
   same fixed C; check what `s` in `s^2` is (rank/number of columns vs
   variables), the exact definition of `H_W,H_C`, and whether actual
   `H_W,H_C` bounds can be smaller by polynomial factors. Confirm the
   algorithm really allocates/stores K+1 coefficients of R at each group.
3. **Lemma 6.1 weights.** Check the theta modular-form vanishing proof
   (Γ_1(N_0), 12th power, valence formula), the construction of c_j,
   bit length/common denominator bounds (explicit minor determinant size
   vs `D*`), and Example 6.2's `c0=1,c2=-15,c66=1/3` on all residues and
   in characteristic 3. Verify `H_h=floor(h N_0^2/12)` and the
   multiplication-by-D_w/p-adic clearing logic.
4. **Regularized nets/Omega.** Check Lemma 3.1 determinant degree and
   denominators in every characteristic, (3.6)-(3.8) at zeros including
   when p divides odd `b` or chain differences `b_j`, and Prop 3.2's
   telescoping identity when partial products vanish and at v=0 (uses
   `sum b_j=M`; M prime to p). Verify Example 3.3 table and the claim
   `C_{b,v}=b X_v^{l_b}` at W_v=0.
5. **Degeneration/Tate formulas (§5).** Verify the five coordinate-change
   equations and Jacobian, existence/uniqueness of `t(S)=-S+O(S^2)`,
   integrality `12 | a^3(5+7a^2)`, branch series `Y_i^{±}(S)`, formulas
   (5.6)-(5.7), and char 2/3 specializations. Check branch count `2^s`,
   same branch per column, and `2^s<=D*` use.
6. **Signed cone/slopes/3-index identity.** Re-derive (5.8), pairing (5.9),
   Fresnel/indicator decomposition (6.3), slope intervals
   `B^{2j}/(4K)`, equality side conventions, parity substitution for odd L
   and `nu=0` involution; verify no double counting at boundaries and
   Lemma 6.3's equality through degree K over arbitrary coefficient rings.
7. **Lemma 7.1/7.3 interpolation-before-division.** Check shared lifts of
   units, dependence of `N` nodes on `q-1` (`2^{o(b)}<q-1` only
   eventually; bounded-q fallback), nonunit/zero node cases, degree `<N`
   and K truncation, exact coordinatewise division by `p^e` after
   interpolation (representatives mod M0), and final substitution
   `t(S)`/branch sum. Verify Example 7.1 mod 9/27 semantics.
8. **§8.1 integer reconstruction.** Re-derive `D_Z=(m-1)W`,
   `U_Z=(2C+1)^s M0^h (mM0)^W`, the auxiliary prime condition
   `l>D_Z+sum deg V_j+2`, skipped-prime bound `b0`, the trial-division
   bound `J=16T^2` with T definition, the number of interpolation points
   `D_Z+1` vs avoiding all roots, and the exact interpretation of (8.1)
   (exponent/index `f_{P(z)}` notation; sign contribution `(l-1)sigma/2`
   for odd l including char 2). Check whether l=p or primes dividing
   denominators/leading coefficients can occur and are handled.
9. **Damping/Fourier/dyadic bounds (§8.2).** Verify (8.3) exact inside
   constraints, extra mass `<2^{-P0-5}` outside, period choices `L'_i`,
   `N_f` product bound, weight bound `W_f`, complex error accumulation,
   and rounding thresholds (abs error <1/4 to round integer sum mod l).
   Check h=0 and zero-dimensional cases.
10. **Theorem 9.1/Appendix A.** Verify endpoint smoothing/extrapolation
    error, half-integer frequency identity (9.4)-(9.6), removing
    reciprocals interpolation in t, analyticity disks, dimension count
    `s+m+2m l`; and in Appendix A check Voronoi closest-vector lists,
    parity/2V descent, LLL bit bounds, doubling accuracy induction,
    quadratic-phase single-child recursion, depth stopping rule
    `k=4H0`, and complex rounding. Confirm the algorithm is deterministic
    and no hidden nonconstructive closest-vector/LLL assumption is used.
11. **Tape/record model (§10).** Check Lemma 10.4 transition count and
    that the outer argument records (Lemma 10.2) really fit in D* bits
    and determine the node value without array access; confirm the
    accounting of K coefficients vs the claimed `D*Y^2` bits.
12. **Input/output/uniformity.** Check least nonnegative log, absence
    certificate, `ord(P)` variant, CRT of noncyclic point groups, handling
    of `P=O/Q=O`, trivial blocks, p=2/3, extension fields, bounded-size
    fallback, and that the machine is fixed independent of input/clock.

Practicality/hidden-cost questions:

13. **Explicit constants.** What are numerical upper bounds for
    `D*`, `K`, `N`, `s`, `H_W`, `H_C`, `h_j`, `N_f`, `H_h` at b=128/256/
    384/521? (Our lower/model estimates already give K~2^57 at 256 and
    U_Z bit length ≥2^{43.6}; do the paper's actual definitions exceed
    these?)
14. **Weight-table construction and denominators.** Can Lemma 6.1 weights
    be computed modulo p/p^e directly instead of materializing
    determinant-size rational denominators? What are actual bit lengths of
    `c_j`, `D_w`, `M0` at b=256, and how are `h` levels organized?
15. **Frequency/auxiliary-prime counts.** What are actual `N_f` and number
    of auxiliary primes at b=256 (our bounds: `N_f<=2^{64}D*`, primes
    `≥2^{43}/log l`), and can the 6^20 slope groups / 2^s branches be
    pruned or shared without invalidating the proof? Is the
    `16T^2` trial-division prime search meant as an explicit algorithm or
    only an existence bound?
16. **Extension-field p-torsion digit.** For `k=F_{p^m}`, m>1, is the
    differential ratio of two rational p-torsion points guaranteed to lie
    in the prime subfield when the digit is valid, and how is the digit
    recovered/verified if not? Does the Schoof algebra/small-char argument
    handle all mixed characteristics with the stated bit bound?
17. **Text/exponent ambiguities.** Confirm in the PDF the intended
    exponent notation in `2^d` sign choices, `(2g+4)^d` slope choices,
    `2^s` branches, and the line "`M<2n`" (likely `M<2^n`), plus all
    `O(1)` constants omitted from \(D^{*}\) bounds. Our engineering table
    assumes exponential counts consistent with `d log(2g+4)=O(sqrt b)`.
18. **Verification provenance.** Since Theorem 1.1 is a separate Lean
    algorithm/constant and Theorem 1.2 is human-unreviewed, an independent
    human proof review of §§3–10/Appendix A is mandatory before treating
    any constant as certified; finite toy checks (Examples 3.3/6.2/7.1)
    do not verify asymptotic inequalities.

---

## 7. Stop/verdict

- **Credible short-term path to practical O(n^(1/3)) from this paper?**
  **No.** Asymptotic L[1/2] beats n^(1/3) eventually, but at 128/256/384/
  521 bits the leading term alone is worse than rho at 128/256/384 and
  worse than n^(1/3) by 61–71 bits at all three requested sizes; exact
  integer parameters are worse still (176/218.7/261.3 bits); hidden D*
  multipliers unfolded from the paper's own counts add hundreds of bits;
  K/CRT/weight-table storage is exabyte-scale or worse at 256 bits even
  before hidden factors. Replacing theta/frequency sums by n^(1/3)-scale
  methods would require a new exact digit-sphere sum/batching primitive
  that the paper does not provide and our exhausted routes do not contain.
- **What to pursue or close?**
  - **Close** full implementation/engineering of Zhang L[1/2,sqrt12] and
    any "replace theta sums by existing n^(1/3) tools" track. Do not invest
    in the Gaussian interval evaluator or lattice Gaussian routine as an
    ECDLP bottleneck tool; no mapping to m=6/6SUM/norm/LA/relation search
    exists.
  - **Optional one-shot correctness toy (paper audit only, no speed
    claim):** implement exact Example 3.3 (F13 order 9 `Omega` table),
    Lemma 6.1 Example 6.2 weights (`c0=1,c2=-15,c66=1/3`, cleared weights
    3,-45,1 mod 3) and Example 7.1 late division mod 9/27. Expected gain
    for our bottlenecks: zero; it only sanity-checks regularized quotient,
    rational weights, and interpolation-before-division. If no human proof
    review is planned, close this too.
  - **Reopen** the L[1/2] engineering track only if new mathematics gives
    a constant/`O(log b)`-dimensional exact evaluator for the net-weight
    digit-sphere sum, a whole-query batching identity, or a human-verified
    finite-size constant reduction that removes the K/CRT/D* blowups. No
    `O(n^(1/3))`/ECDLP claim is made.

File created: `PAPER_PRACTICAL_ENGINEERING.md` (only new file; no existing
files modified).
