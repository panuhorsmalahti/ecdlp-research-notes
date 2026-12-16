# Multiplicative discrete logs of coordinates x, y in F_p* as ECDLP invariants: exact toy study

Diagnostic code: `field_dlog_coords_toy.py` · deterministic output:
`field_dlog_coords_output.txt` (seed `20261216`, `B=99` permutation controls
per curve, `B_unit=39` generator-change controls per unit, internal runtime
`44.13 s` on the saved run, under the 2-minute budget). Existing workspace
files were read only; this note and the two `field_dlog_coords_*` artifacts are
the only created files.

**Status / verdict.** This is Idea 8 of `FRESH_20_RESEARCH_IDEAS_20261216.md`
(Sec. 234). On five prime-order curves with `n~p` and smooth/factorable `p-1`
(`p=1009, 3001, 10093, 30013, 50021`; `n=1013, 3067, 10069, 29717, 49663`),
exact Pohlig-Hellman dlogs (cross-checked against a full log table on every
orbit coordinate) give pairs `(a_k,b_k)=(log_g x([k]G), log_g y([k]G)) mod
m=p-1`. No affine, quadratic or cubic polynomial relation in `k` with `a_k,b_k`
exists modulo any prime `q | m`: all rank tests are full rank for every curve,
and all `5049/5049` permutation-control rank tests per null type are full.
Half-domain Pearson correlations and `d_a=(a-k)`, `d_b=(b-k)` difference
collision statistics stay inside permutation-control noise (max `|z|` `2.80`
block, `2.95` independent over 90 scalar-relation statistics). Bits/sign
features show no excess correlation with scalar bits. Planted linear and
planted symmetric-quadratic controls fire, and generator changes `g'=g^u`
only rescale labels by a unit mod `m`, leaving exact conclusions invariant.

The only exact identities found are structural and `k`-free: point negation
`a_{n-k}=a_k`, `b_{n-k}=b_k+m/2 (mod m)`, and the geometric line-cubic cap
that each `a_k-b_k` bucket has size `<=3` (line through the origin). The pair
`(a_k,b_k)` distinguishes every orbit point (distinct pairs `n-1`), but only
because it is a bijective recoding of `(x,y)`; extracting `k` from `(a,b)`
without an orbit lookup table of size `n-1` has no public formula here and
would be interpolation, not an attack. **The stopping rule fires: stop this
idea for this round. No `O(n^(1/3))` or ECDLP claim is made.**

## 1. Formalization

### 1.1 Coordinate log map, signs and carries

Let `p` be an odd prime, `E/F_p: y^2=x^3+a x+b` nonsingular, with
`E(F_p)=<G>` of prime order `n~p`, `n!=p` (ordinary, non-anomalous). Let
`m=p-1`, let `g` be a primitive root of `F_p*`, and let

```
ell_g : F_p^* -> Z/mZ,      g^{ell_g(u)} = u.
```

(Throughout, `(a_k,b_k)` take values in the additive cyclic group `Z/mZ`;
"in `F_{p-1}`" in the idea title must be read as residues mod `p-1`, since
`Z/(p-1)Z` is not a field for `p>3`.) For `k in {1,...,n-1}` and
`P_k=[k]G=(x_k,y_k)`, define

```
b_k = ell_g(y_k) in Z/mZ                       (always defined),
a_k = ell_g(x_k) in Z/mZ   if x_k != 0,
a_k = marker X0            if x_k = 0.
```

`y_k != 0` because `y=0` would give a nontrivial affine 2-torsion point, so
`2 | n`, contradicting odd prime `n`. `x=0` occurs at most once in the pair
`{P,-P}` (two scalars `k,n-k`), giving `|D|=n-1` or `n-3`, where
`D={k in 1..n-1: x_k != 0}`. Signs/carries are:

* **Negation sign.** `x(-P)=x(P)` and `y(-P)=-y(P)`. Since `-1=g^{m/2}`,
  exactly `a_{n-k}=a_k` and `b_{n-k}=b_k+m/2 (mod m)` (with the `X0` marker
  symmetric). The integer lift in `[0,m-1]` also has a "high-half" sign bit
  (`a_k>=m/2`), which depends on the choice of `g`; it is tested below.
* **Field-addition carry.** For `u,v in F_p*` with `u+v != 0` define

  ```
  kappa(u,v) = ell_g(u+v) - ell_g(u) - ell_g(v)  (mod m).
  ```

  Writing `u=g^alpha, v=g^beta`, `u+v=g^alpha(1+g^{beta-alpha})`, so
  `kappa = ell_g(1+g^{beta-alpha}) mod m = psi(beta-alpha)`, a fixed but
  nonlinear function of the log difference (undefined at `beta-alpha=m/2`,
  where `1+g^{beta-alpha}=0`). Multiplication and division become
  addition/subtraction in `Z/mZ`, and `ell_g(-u)=ell_g(u)+m/2`, but field
  addition carries the nonlinear defect `psi`. The chord-tangent group law
  `lambda=(y_Q-y_P)/(x_Q-x_P)`, `x_{P+Q}=lambda^2-x_P-x_Q`,
  `y_{P+Q}=lambda(x_P-x_{P+Q})-y_P` becomes, schematically and away from
  finitely many degenerate cases where a summed argument is zero,

  ```
  ell(y_Q-y_P) = b_Q+b_P+m/2 + kappa(y_Q,-y_P)
  ell(x_Q-x_P) = a_Q+a_P+m/2 + kappa(x_Q,-x_P)
  a(P+Q) = 2(ell(y_Q-y_P)-ell(x_Q-x_P)) + a_P+a_Q+m/2
           + kappa(x_P,x_Q) + kappa(lambda^2,-(x_P+x_Q))   (mod m),
  ```

  with a similar expression for `b(P+Q)` containing further `kappa` terms.
  These carries are the arithmetic shadow of the `F_p` versus `Z/m`
  mismatch and prevent the coordinate logs from being a homomorphism.

* **No homomorphism; relation to MOV.** `E(F_p) ~= Z/nZ`. Any group
  homomorphism `E(F_p) -> F_p*` has image order dividing `gcd(n,p-1)`. On all
  five toys `gcd(n,p-1)=1` (verified), and more generally for these
  prime-order curves `n > p+1-2 sqrt(p) > (p-1)/2` with `n` odd prime, so
  `n` cannot divide the even number `p-1 < 2n`; hence `Hom(E(F_p),F_p*)=0`.
  (If `n | p-1` held, the embedding degree would be `1`, an MOV pairing case,
  and a pairing could give a genuine homomorphism; that regime is excluded
  here.) Consistently, an affine relation `a_k == c k + d (mod m)` would make
  `x([k]G)=g^d (g^c)^k` a geometric progression in `F_p*`, and a joint affine
  relation is excluded by the rank tests.

### 1.2 What the pair `(a_k,b_k)` does and does not expose

`(x,y) -> (ell_g(x),ell_g(y))` is a bijection on points with `x!=0`; at
`x=0` the marker plus `ell_g(y)` still recodes `y=g^b` exactly. Since
`k -> [k]G` is injective on `{1,...,n-1}` for prime `n`, the pair
`(a_k,b_k)` (with marker) uniquely determines `k` on the orbit; the script
verifies `n-1` distinct pairs and that the lookup table recovers every `k`.
This is a *recoding of coordinates*, not an extractor: building the lookup
table requires enumerating the whole orbit (`n-1` group additions, `O(n)`
memory/time), exactly the exhaustive diagnostic excluded as solver
preprocessing. Any function on `n` points can be interpolated by a degree
`<= n-1` polynomial after choosing coordinates on a field; toy interpolation
of labels would therefore be tautological. The real question is whether a
low-complexity public formula or statistical bias exists; Sections 2-4 test
this.

### 1.3 k-free geometric constraint on `a_k-b_k`

Let `d_ab(k)=(a_k-b_k) mod m = ell_g(x_k/y_k)`. Fixing `d_ab(k)=c` fixes
`x_k/y_k=t=g^c in F_p*`, i.e. selects the line `y=x/t` through the origin.
Substituting into `y^2=x^3+a x+b` gives the cubic
`x^3 - t^{-2} x^2 + a x + b = 0`, with at most three roots in `F_p`, hence
at most three points of `E(F_p)` in any `a-b` bucket (for `b!=0`, as in all
five toys, the origin is not on the curve). This is a deterministic
`k`-free constraint from the plane cubic; it does not involve scalar `k`.
The script verifies full-domain `a-b` max bucket `=3` on all five curves.
Consequently an independent shuffle of `a` and `b` labels breaks this
geometric pairing and has larger `a-b` max buckets (`~4.0..5.6`); the block
permutation preserves the `a-b` multiset, so the `k`-dependent test is
`r(k,a-b)` and collision statistics of `a-k`, `b-k`.

### 1.4 Known or plausible algebraic/statistical relations to `k`

* **Exact `+-` symmetry** (`a[n-k]=a[k]`, `b[n-k]=b[k]+m/2`) is known and
  verified; on the full domain it forces `Cov(k,a_k)=0` exactly (pair
  averages are `n/2`), so `r(k,a)=0` on `D` is structural, not evidence.
  Testing therefore uses the half-domain `H=D cap [1,(n-1)/2]` and
  symmetry-preserving block permutations.
* **Quadratic-character / trace-function view.** `a_k mod 2` is the Legendre
  symbol of `x_k` (`g^a` is a square iff `a` is even), and `b_k mod 2` is the
  Legendre symbol of `y_k`. Character sums over `E(F_p)` of rational functions
  such as `x,y` satisfy Weil-type square-root cancellation (`O(sqrt(p))`
  bounds from divisor degrees), so at most `O(1/sqrt(p))` bias is expected;
  similarly additive characters in `k` against multiplicative characters of
  coordinates are trace-function sums expected to have square-root
  cancellation (Deligne/Weil). No linear or low-degree algebraic formula is
  known. The toys test exponent parity and high-half sign bits against scalar
  bits `0,1,2`.
* **Curve equation is tautological in logs.** `y^2=x^3+a x+b` becomes
  `2 b_k = ell_g(g^{3a_k}+a g^{a_k}+b)`, whose right side involves nonlinear
  field-addition carries `kappa`; it is not a low-degree relation among
  `a_k,b_k,k`.
* **No public extraction formula.** The literature has field-index-calculus
  and pairing attacks when the embedding degree is small; for ordinary
  prime-order `n~p`, `gcd(n,p-1)=1`, there is no homomorphism and no known
  efficient map from coordinate field logs to `k`.

### 1.5 Field-DLP cost (Pohlig-Hellman / BSGS / NFS)

Write `m=p-1=prod_i q_i^{e_i}`, `q_max=max q_i`.

* **Full table:** `O(p)` time and `O(p)` memory; exact, used as ground truth
  in the toys (`1008..50020` entries).
* **Pohlig-Hellman + BSGS:** precompute one BSGS baby table per prime `q_i`
  for `gamma_i=g^{m/q_i}` of order `q_i`: `s_i=ceil(sqrt(q_i))` entries, total
  memory `O(sum_i sqrt(q_i))`. Per target coordinate, each of the `e_i` base-`q_i`
  digits costs one modular exponentiation (or a few powers) and one BSGS
  giant-step search of at most `s_i` multiplications, so
  `O(sum_i e_i sqrt(q_i))` multiplications plus `O(sum_i e_i)` exponentiations
  per field dlog after shared tables. Replacing BSGS by Pollard rho per digit
  gives `O(sqrt(q_i))` time and `O(1)` memory per digit (randomized).
* **Generic BSGS directly in `F_p*`:** `O(sqrt(p))` memory and time per
  coordinate. If `p-1` has a large prime factor `q_max~p`, Pohlig-Hellman
  alone is no better than BSGS up to constants (and still needs `sqrt(q_max)`
  work); if `p-1` is smooth with small `q_max`, field DLP is cheap per target
  after small tables.
* **Crypto-scale `p`:** field DLP in `F_p*` is heuristically subexponential
  via index calculus/NFS, `L_p[1/3,(64/9)^{1/3}]` with
  `(64/9)^{1/3}~1.923` in the usual `exp((c+o(1))(ln p)^{1/3}(ln ln p)^{2/3})`
  form, with comparable large precomputation/memory. At a 256-bit prime
  (`ln p~177.4`, `(ln p)^{1/3}~5.62`, `(ln ln p)^{2/3}~2.99`) this is
  heuristically about `2^47..2^50` field operations ignoring constants and
  memory — asymptotically much below generic `sqrt(p)~2^128`, but still far
  from cheap routine computation at cryptographic size, and it yields only
  one field log per coordinate. Each ECDLP target needs two field dlogs
  `(ell_g(x_Q),ell_g(y_Q))` (one if `x_Q=0`, plus the marker), and even
  granting those logs does not produce `k` without a relation. Direct ECDLP
  by generic Pollard rho is `O(sqrt(n))~2^128` time and `O(1)` memory for
  256-bit `n`. Thus field DLP can be subexponential but is not a cheap
  crypto-scale preprocessing step here, and the extraction barrier remains.

## 2. Toy curves, exactness and cost measurements

Five deterministic prime-order curves with `n~p`, `p-1` factorable and
`q_max<=61`:

| lbl | p | n | a | b | G | n-p | m=p-1 | x=0 scalars | \|D\| | \|H\| | g |
|---|---:|---:|---:|---:|---|---:|---|---:|---:|---:|---:|
| C1 | 1009 | 1013 | 1 | 14 | (0,584) | +4 | 2^4·3^2·7 | [1,1012] | 1010 | 505 | 11 |
| C2 | 3001 | 3067 | 1 | 31 | (0,1562) | +66 | 2^3·3·5^3 | [1,3066] | 3064 | 1532 | 14 |
| C3 | 10093 | 10069 | 1 | 38 | (1,4934) | -24 | 2^2·3·29^2 | [] | 10068 | 5034 | 2 |
| C4 | 30013 | 29717 | 1 | 28 | (0,15473) | -296 | 2^2·3·41·61 | [1,29716] | 29714 | 14857 | 2 |
| C5 | 50021 | 49663 | 1 | 29 | (0,5815) | -358 | 2^2·5·41·61 | [1,49662] | 49660 | 24830 | 2 |

All checks passed at runtime: `p,n` prime; curve nonsingular; `G` on curve;
`#E(F_p)=n` exact by the character sum; Hasse `|n-p| <= 2 sqrt(p)` (RHS
`63.53, 109.56, 200.93, 346.49, 447.31`); `[n]G=O`; all `n-1` affine
multiples distinct, on curve, and closure verified; `g` has order `m`;
`gcd(n,p-1)=1`; `g^a=x` and `g^b=y` exact.

Dlogs were computed two independent ways: (i) full table `log_table[u]` by
iterating `g^j` (`O(p)`), and (ii) Pohlig-Hellman + BSGS (`FieldDLogPH`). Both
agree exactly on every tested coordinate: `|D|` x-coordinates plus `n-1`
y-coordinates, i.e. `2022, 6130, 20136, 59430, 99322` checks respectively,
all exact. PH cost on the toys (tables shared across all target dlogs):

| lbl | q_max | PH baby entries sum sqrt(q) | digit solves / dlog | PH avg giant steps / dlog | generic BSGS ceil sqrt(m) | PH speedup | checks PH=table | per-target field dlogs: 2x avg giant + digit exps |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| C1 | 7 | 7 | 7 | 8.389 | 32 | 3.81x | 2022/2022 | 16.78 + 14 |
| C2 | 5 | 7 | 7 | 8.527 | 55 | 6.45x | 6130/6130 | 17.05 + 14 |
| C3 | 29 | 10 | 5 | 9.168 | 101 | 11.02x | 20136/20136 | 18.34 + 10 |
| C4 | 61 | 19 | 5 | 11.108 | 174 | 15.66x | 59430/59430 | 22.22 + 10 |
| C5 | 61 | 20 | 5 | 11.160 | 224 | 20.07x | 99322/99322 | 22.32 + 10 |

The smooth `p-1` makes the toy field dlogs cheap; this is deliberately
generous to the invariant, yet no scalar relation appears. The full-table
alternative costs `m=1008..50020` entries; the PH baby tables cost only
`7..20` entries. Per ECDLP target, obtaining `(a,b)` costs two PH field dlogs
(about `16.8..22.3` BSGS giant steps plus `10..14` digit exponentiations),
whereas generic BSGS in `F_p*` would cost `32..224` steps/entries per
coordinate. The orbit/pair lookup table costs `n-1` entries (Section 1.2).

## 3. Tests implemented and exact algebraic results

### 3.1 Rank tests for linear/polynomial relations

For each prime `q | m`, rows on `D` are reduced over `F_q`; the tested column
sets are

```
lin : [1, k, a_k, b_k]                     (4 columns)
quad: [1, k, k^2, a_k, b_k]                (5 columns)
cub : [1, k, k^2, k^3, a_k, b_k]           (6 columns)
```

with `k` reduced mod `q`. The maximum possible rank is
`full_rank(q,d)=min(d+1,q)+2`: for `q=2`, `k^2=k` and `k^3=k` as functions
(so full ranks are `4,4,4` for lin/quad/cub); for `q=3`, `k^3=k` (full
`4,5,5`); for `q>=5` full `4,5,6`. A nonzero `r x r` minor mod `q` is a
unit mod `q^e` for every `e`, so full rank mod `q` proves independence over
`Z/q^e Z`; if all `q | m` are full, there is no nonzero relation of the tested
form modulo `m`. The incremental RREF stops as soon as full rank is reached
(typically after 4-6 rows, as recorded in the output).

**Observed true labels:** for every curve and every `q | m`, ranks are
exactly full (`lin=4`, `quad=full_rank(q,quad)`, `cub=full_rank(q,cub)`):

| curve | q values | lin ranks | quad ranks | cub ranks |
|---|---|---|---|---:|
| C1 | 2,3,7 | 4,4,4 | 4,5,5 | 4,5,6 |
| C2 | 2,3,5 | 4,4,4 | 4,5,5 | 4,5,6 |
| C3 | 2,3,29 | 4,4,4 | 4,5,5 | 4,5,6 |
| C4 | 2,3,41,61 | 4 all | 4,5,5,5 | 4,5,6,6 |
| C5 | 2,5,41,61 | 4 all | 4,5,5,5 | 4,5,6,6 |

Hence **no nonzero affine, quadratic or cubic polynomial relation in `k`
with `a_k,b_k` exists modulo `m`** on any toy. Rank controls on `B=99`
independent and `B=99` symmetry-preserving block permutations are full rank in
every trial: `891/891` per null type on C1-C3 (`3 q * 3 kinds * 99`) and
`1188/1188` per null type on C4-C5 (`4*3*99`), total `5049/5049` for each null
type.

### 3.2 Half-domain Pearson and difference statistics

The half-domain `H=D cap [1,(n-1)/2]` has one representative per `+-` pair.
Statistics on `H` (`h=|H|`):

```
r_a  = corr(k, a_k)          r_b  = corr(k, b_k)
r_da = corr(k, (a_k-k) mod m)     r_db = corr(k, (b_k-k) mod m)
r_de = corr(k, (a_k-b_k) mod m)
d_a=(a-k) mod m, d_b=(b-k) mod m, d_ab=(a-b) mod m
C = sum_v count_v^2, max bucket, reported as C/h and max.
```

Controls per curve (`B=99` each, separate deterministic streams):
* **block permutation:** randomly permutes the `h` `+-` pairs, preserving
  `a[n-k]=a[k]`, `b[n-k]=b[k]+m/2`, the exact marginals, the pair pairing for
  `a-b`, and the `+-` relation to `k`;
* **independent full permutation:** shuffles `a` labels over `D` and `b`
  labels over `D` independently, then reads the half positions (destroys the
  symmetry and curve pairing; a requested label-permutation null).

Observed correlations and maximum `|z|` over scalar-relation statistics
(`r_a,r_b,r_da,r_db,r_de` and `C/max` for `d_a,d_b`):

| curve | r_a | r_b | r_da | r_db | r_de | max abs z block | max abs z indep |
|---|---:|---:|---:|---:|---:|---:|---:|
| C1 | +0.05906 | -0.01384 | -0.07670 | -0.04742 | -0.03561 | 1.85 | 1.16 |
| C2 | +0.01626 | -0.02360 | -0.00036 | -0.01676 | -0.02164 | 2.45 | 2.55 |
| C3 | -0.00212 | -0.00007 | -0.01006 | -0.00973 | +0.00309 | 1.62 | 1.80 |
| C4 | +0.00458 | -0.00756 | -0.00385 | +0.00383 | -0.00606 | 2.80 | 2.95 |
| C5 | +0.00996 | +0.00018 | +0.00225 | -0.00115 | +0.01235 | 2.00 | 1.92 |

The observed correlations are at the `1/sqrt(h)` scale (`1/sqrt(h)=0.0445,
0.0256, 0.0141, 0.0082, 0.0063` for C1..C5). Across 5 curves x 9 statistics
x 2 controls = 90 z-scores, the largest are `+2.80` (C4 `d_a` max bucket `7`
vs block ctrl mean `5.34`, sd `0.59`) and `+2.95` (same vs independent ctrl
mean `5.32`, sd `0.57`); C2 `d_b` max `6` has z `+2.45/+2.55`; these are
ordinary multiple-testing fluctuations with `B=99`. No statistic shows
consistent excess across curves.

Difference-collision summary (`C/h` observed; controls have `C/h~1.495-1.510`
and max-bucket means `4.0..5.6`):

| curve | d_a obs C/h, max | d_b obs C/h, max | d_ab obs C/h, max | d_ab full-domain max / C/|D| |
|---|---|---|---|---|
| C1 | 1.5149, 4 | 1.5109, 5 | 1.4950, 3 | 3 / 1.9624 |
| C2 | 1.5418, 4 | 1.4909, 6 | 1.5013, 3 | 3 / 2.0313 |
| C3 | 1.4736, 5 | 1.5018, 5 | 1.5010, 3 | 3 / 1.9837 |
| C4 | 1.4838, 7 | 1.5083, 5 | 1.4856, 3 | 3 / 1.9791 |
| C5 | 1.4927, 5 | 1.4996, 5 | 1.5024, 3 | 3 / 1.9966 |

**`d_ab` geometric cap.** Full-domain `a-b` max bucket is exactly `3` on all
five curves, as proved in Section 1.3. The block permutation leaves the
`a-b` multiset invariant (so `C_de/max_de` are identical to observed; `C_de z`
for generator-change block controls is `0.00`). The independent shuffle
breaks the curve pairing and yields larger `a-b` max buckets (`mean 4.00,
4.44, 5.01, 5.41, 5.57`, giving `max_de` z `-1.43,-2.51,-3.46,-4.51,-4.34`);
this is the deterministic line-cubic cap, not a scalar-relation signal. The
`k`-dependent statistic `r_de` stays within noise on all curves (`z` range
`-0.77..+2.00` block), as shown in the table.

### 3.3 Bits, signs and carries

On `H`, features `chi_x = a_k & 1` (quadratic character of `x`), `chi_y =
b_k & 1` (quadratic character of `y`), `sign_a = [a_k >= m/2]`, `sign_b =
[b_k >= m/2]` were correlated with scalar bits `k_j` for `j=0,1,2`; control
shuffles feature values over `H` (`B=99`). Max `|corr|` per feature:

| curve | chi_x | chi_y | sign_a | sign_b | observed balance range | control 95% ranges |
|---|---:|---:|---:|---:|---|---|
| C1 | 0.07325 | 0.03361 | 0.04154 | 0.06935 | 0.4713..0.5327 | 0.093..0.113 |
| C2 | 0.04571 | 0.05878 | 0.06398 | 0.03917 | 0.4837..0.5124 | 0.0588..0.0640 |
| C3 | 0.01073 | 0.00954 | 0.00874 | 0.02066 | 0.5022..0.5097 | 0.0314..0.0366 |
| C4 | 0.00787 | 0.00599 | 0.01716 | 0.01030 | 0.4959..0.5035 | 0.0173..0.0220 |
| C5 | 0.01047 | 0.00789 | 0.00781 | 0.00862 | 0.4994..0.5037 | 0.0125..0.0162 |

All balances are near `0.5`; the largest feature z is C2 `sign_a` `+2.14`
(observed `0.06398` vs control 95% `0.05876`), consistent with scanning 20
feature-curve rows; C4 `sign_a` `0.01716` vs control 95% `0.01730`. No
consistent bit/sign/carry correlation with scalar bits appears.

## 4. Controls

### 4.1 Planted linear and planted symmetric-quadratic maps

On the same `D` labels, plant `a_k=(k+3) mod m`, `b_k=(k+7) mod m` (linear
relation exists). Exact rank tests drop on every curve and every `q`:
`lin` rank `=2` (`<4`) on all `q`; `quad` rank `2..3` (`<` full `4/5`);
`cub` rank `2..4` (`<` full `4/5/6`). Half-domain Pearson `r(k,a)=r(k,b)=
+1.00000` (no wrap on `H`), and `d_a,d_b,d_ab` each have a single bucket of
size `h` (`C/h=h`: `505, 1532, 5034, 14857, 24830`) versus the null
`C/h~1.5, max~4-6`. Both the exact rank detector and correlation/difference
detectors fire.

Planted symmetric quadratic `a_k=5 k(n-k)+9 mod m` (respects
`a[n-k]=a[k]`, `b` left true) is deficient in the quadratic/cubic tests on
every curve and every `q`: `quad` rank `3..4` (full `4/5`), `cub` rank
`3..5` (full `4/5/6`), while `lin` ranks are `3..4` (deficient on some `q`,
including `q=2` where `k(n-k)` vanishes on `F_2`). Its raw `r(k,a)` is near
zero (`-0.03878, -0.01630, -0.00973, -0.00971, -0.00168`) because
`k(n-k)` wraps mod `m`; this demonstrates that rank tests detect modular
polynomial relations that raw real-lift correlation would miss.

### 4.2 Generator changes `g' = g^u`

For each curve, three units `u>1` mod `m` were tested:
C1 `u=5,11,13` (`u^{-1}=605,275,853`); C2 `u=7,11,13` (`2143,1091,2077`);
C3 `u=5,7,11` (`4037,5767,1835`); C4 `u=5,7,11` (`12005,8575,21827`);
C5 `u=3,7,9` (`33347,28583,27789`). Under `g'=g^u`, labels satisfy
`a'_k=u^{-1}a_k mod m`, `b'_k=u^{-1}b_k mod m`. Verified for all `D` (exact
`pow(g',a',p)=x`, `pow(g',b',p)=y`), symmetries remain exact (`u^{-1}` odd so
`m/2` shift unchanged), injectivity remains, and all ranks remain full for
every `q` (unit scaling of columns preserves rank). Planted-linear detection
under `g'` also holds (`a'=(u^{-1}(k+3)) mod m`, rank lin `=2<4` every `q`).

Raw real-lift statistics (Pearson with integer lifts, difference buckets) are
not invariant under modular unit rescaling because the lift map is
discontinuous, so they are re-tested against block permutation controls with
`B_unit=39`: across all 15 unit-curve cases, max `|z|` per curve is
`1.66, 1.71, 3.12, 1.75, 1.40` (max over 120 checks overall `3.12`, C3 `u=5`
`C_db` with max obs `6`; `C_de z=0.00` always since `a-b` multiset is only
unit-scaled). No unit produces a systematic relation; exact
rank/injectivity/symmetry conclusions are generator-independent.

## 5. Cost accounting, stopping rule and limitations

* **Toy diagnostic cost (excluded as solver preprocessing).** Per curve:
  `n-1` group additions for the orbit (`n=1013..49663`); `O(p)` log table
  (`m=1008..50020` entries); PH verification of all orbit coordinates
  (`2022..99322` checks, total giant steps up to `1,108,430` on C5 with
  `11.16` average per field dlog); half-domain statistics with `B=99` block
  and `B=99` independent permutations plus bit/sign and planted controls. Curve runtimes
  `0.41, 1.27, 4.42, 13.41, 24.57 s`; total internal runtime `44.13 s`.
  Orbit/pair lookup table is `n-1` entries. All of this traverses the full
  scalar orbit and is not a candidate solver.
* **Per target cost model.** On smooth `p-1`: PH preprocessing baby tables
  `sum sqrt(q_i)` entries (`7..20` here; per factor `ceil(sqrt q)` values
  given in output), then 2 field dlogs per target, each `sum e_i` digit solves
  (10-14 exponentiations total) and average `2*8.39..2*11.16 = 16.8..22.3`
  giant steps; memory tiny. Generic BSGS in `F_p*` instead costs
  `ceil(sqrt m)` entries/steps (`32..224` here). At crypto `p` with nonsmooth
  `p-1`, PH alone costs `sqrt(q_max)` per coordinate (if `q_max~p`, `~2^128`
  memory/time for BSGS or `~2^128` time with Pollard rho), while NFS/index
  calculus is subexponential (heuristic `~2^47-2^50` field ops at 256-bit `p`
  ignoring constants/memory) but still not cheap preprocessing and yields only
  `(a,b)`. Without a public formula from `(a,b)` to `k`, the only exact
  extraction is the `n-1` orbit lookup table (`O(n)` preprocessing/memory),
  i.e. exhaustive orbit enumeration.
* **Stopping rule.** No public formula relating `(log_g x, log_g y)` to `k`
  was found or is known here; toy relations are only structural (`+-`
  symmetry, ratio-bucket cap) or tautological curve identity/carries. All
  exact rank tests are full rank, controls are null, and planted controls
  fire; raw correlation with `k` on the full domain is structurally zero for
  `a` and small for `b`. Toy polynomial fitting on all `n` points is merely
  interpolation (degree `<=n-1`) and would require the forbidden orbit table.
  **Stop: no `O(n^(1/3))`/ECDLP claim, no solver advantage.**
* **Limitations.** Toys use small smooth `p-1`, so field DLP is deliberately
  cheap; this tests the extraction barrier, not crypto-scale field-DLP
  feasibility. Rank tests cover exact affine/quadratic/cubic polynomial
  relations in `k` jointly with `a,b` modulo `q` (not arbitrary high-degree or
  non-polynomial functions), and statistical tests are finite-sample (`B=99`,
  `B_unit=39`) evidence, not a proof of nonexistence. The NFS complexity is
  heuristic with omitted constants. The negative finite evidence is sufficient
  for the stated stopping rule; no further scaling is justified.

## Audit note (`FIELD_DLOG_COORDS_AUDIT.md`, negative verdict stands)

Rerun380 non-runtime lines exact (wall33.42s vs44.13); all5 curves/full log vs PH
checks2022/6130/20136/59430/99322 exact,x0 sets,|D|,|H|,symmetries,distinct pairs
n-1,a-b cubic cap max3. Rank tests full every curve/q|m; control counts891x3+
1188x2=5049/5049 per null; planted controls fire; generator rescaling/invariance;
correlations z max2.80 block/2.95 independent over90 stats; feature max2.14,
d_ab explained by cap; no hidden label use. Corrections:
1. Unit-minor proof overstates prime-power independence for redundant quad/cub
   columns at q2,3: pure-k kernel relations mod q^e exist (8k(k+1) mod16,3(k^3-k)
   mod9). Independent kernels modulo every prime-power have zero coefficients on
   a,b; qualify wording.
2. "PH avg giant steps" actually BSGS probes incl initial lookup(8.389..11.160);
   actual giant mults1.389,1.527,4.168,6.108,6.160; each digit uses2 modpows not1
   (20..28 digit modpows two coords vs printed10..14); Big-O/cheap conclusion
   unchanged.
3. Generator-change max over120 excludes max_da/db/de; omitted max|z|2.96<3.12.
4. C4 feature-control95% upper bound.0216 not.0220.
5. Sign bits not retested under generator changes; scope.
6. "No low-complexity public relation exists" -> was not found/tested for finite/
   low-degree evidence. No O(n^(1/3))/ECDLP claim.
