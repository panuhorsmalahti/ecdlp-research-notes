# Orbit-pole logarithmic-derivative collision energy: derivation, exact small-fixture checks and stopping verdict

Diagnostic code: `orbit_pole_collision_toy.py` · output:
`orbit_pole_collision_output.txt` (runtime 3.44 s, seed `20261215`).
Existing workspace files were read only; this note and the two
`orbit_pole_collision*` artifacts are the only created files.

**Status / verdict.** This is a Direction-1 diagnostic note (Codex
`CODEX_NEXT_IDEAS_2.md` priority 1), not an algorithm or candidate.  On the
six ordinary prime-field fixtures `T101,T211,T1009,T2003,T3001,T4001`
(`n=107..3917`, including one `n<p` curve `T4001`) the orbit-pole residual
collision statistic is
`C/n ~ 0.92–1.02`, `C/(nD) ~ 0.067–0.198` at target `D≈n^{1/3}`, and every
cell lies inside the distribution of **random distinct rational pole pairs
of the same degree** (`99` controls/cell; orbit/control-mean `C` ratios
`0.95–1.07`, max-bucket ratios `0.86–1.23`, all `p_C ≥ 0.22`).  On sweeps in
`D` up to `29` the normalized energy decays like `~1/D` at the random-control
rate.  **The stated stopping rule is therefore triggered: this orbit-pole
family shows no collision-energy gain over random pole pairs and is
abandoned.**  No `n^{1/3}` or ECDLP claim is made.

## 1. Function, pole divisor and degree

Let `E/F_p` be a nonsingular short Weierstrass curve over a prime field,
`G∈E(F_p)` of prime order `n` with `n≠p`, and `P_k=[k]G` for
`k∈Z/n`.  For `M≥2`, put `m=floor(M/2)` and

```
H(X) = prod_{j=1}^{m} (X - x([j]G)),      f(P) = y(P) H'(x(P))/H(x(P)).
```

For `m < n/2` (all diagnostics satisfy this by a wide margin), the `x_j`
are distinct and `y_j≠0`, because `[j]G` has odd order `n` and
`x([j]G)=x([k]G)` iff `j≡±k mod n`.  Then:

* at `Q_j=[j]G` and `-Q_j=[-j]G`, `H(x)` vanishes simply and
  `y(P)H'(x(P))` equals `±y_j H'(x_j)≠0`; hence `f` has paired **simple
  finite poles** at `±[j]G` with numerator residues `±y_j` (in the local
  coordinate `x-x_j`);
* at `O`, with local parameter `t=-x/y`, `x∼t^{-2}`, `y∼-t^{-3}` and
  `H'/H∼m/x`, so `f(P)∼-m/t`: `O` is also a simple pole;
* `x(-P)=x(P)`, `y(-P)=-y(P)`, so `f(-P)=-f(P)` is odd.

Thus the total pole degree is

```
D = deg(f)_infty = 2m + 1 = 2 floor(M/2) + 1,
```

i.e. `D=M` for odd `M` and `D=M+1` for even `M`; there are `2m`
paired finite poles plus the simple pole at `O`.  The finite domain of `f`
on the orbit is

```
Omega = { k in Z/n : P_k not in {O, +/-[1]G,...,+/-[m]G} },
N = |Omega| = n - 1 - 2m.
```

## 2. Residual collision statistic and exact root-count identity

For `c∈F_p`, let `tilde(c)∈{0,...,p-1}` be the canonical integer lift.
Define the residual map on `Omega`

```
R(P_k) = [k - tilde(f(P_k))] G  in E(F_p).
```

Two points collide iff `R(P_k)=R(P_l)`.  The ordered collision count and
bucket decomposition are

```
C = #{(k,l) in Omega^2 : k != l, R(P_k)=R(P_l)}
  = sum_b b(b-1) = sum_h z_h,
```

where `b` runs over residual-class bucket sizes and, for `h=1,...,n-1`,

```
z_h = #{ k in Z/n : k, k+h mod n in Omega, R(P_k)=R(P_{k+h mod n}) }.
```

The ordered pairs partition uniquely by the group lag `h=(l-k) mod n`.
Since `n≠p`, the canonical lift is **not** additive and `R(-P)` is not
generally `-R(P)`; keeping the integer lift explicit avoids a `p`-shift
error in the root equations.

Write `F_k=tilde(f(P_k))` and `Delta_k=F_{k+h}-F_k∈[-(p-1),p-1]`.  Then

```
R(P_k)=R(P_{k+h})  <=>  F_{k+h}-F_k == h (mod n)
                    <=>  Delta_k in C(h),
C(h) = { c in [-(p-1), p-1] : c == h (mod n) },   h=1,...,n-1.
```

`|C(h)| = floor(2(p-1)/n)+1` at most (2 typically; 3 is possible when
`p>n`, e.g. `E17_11` and `T4001`).  For each `(h,c)` define the rational
function

```
G_{h,c}(P) = f(P+[h]G) - f(P) - c,     c interpreted in F_p.
```

Here `c≠0` (because `c≡h mod n` and `h∈{1,...,n-1}`), and `G_{h,c}` is not
identically zero: if `f(P+[h]G)=f(P)+c` identically, iterating the
translation by `[h]G` (order `n`) gives `n c=0` in `F_p`, impossible since
`p` is prime, `p≠n`, and `c≠0` in `F_p`.  Its pole divisor is bounded by
the sum of the pole divisors of `f(P+[h]G)` and `f(P)`, so
`deg(G_{h,c})_infty ≤ 2D`; on genus 1 a nonzero rational function has
zero divisor of the same degree, hence at most `2D` distinct zeros.

Define exact collision branch counts and rational-root counts

```
Z_{h,c} = #{ k in Z/n : k, k+h mod n in Omega, F_{k+h}-F_k = c },
R_{h,c} = #{ k in Z/n : k, k+h mod n in Omega, G_{h,c}(P_k)=0 }
        = #{ k : (f(P_{k+h})-f(P_k)) mod p = c mod p }.
```

Then the **root-count identity** is

```
C = sum_h z_h = sum_{h=1}^{n-1} sum_{c in C(h)} Z_{h,c}
  = sum_b b(b-1),        0 <= Z_{h,c} <= R_{h,c} <= 2D.
```

The gap `R_{h,c}-Z_{h,c}` consists of *lift-spurious* rational roots:
`f(P_{k+h})-f(P_k)≡c (mod p)` but the integer canonical difference is
`c±p`, so the residual does not collide modulo `n`.  Such roots exist
because `n≠p`; in the anomalous `p=n` case they vanish.  Summing the
bound over all branches gives the proved algebraic ceiling

```
C <= 2D * N_branch,   N_branch = #{c in [-(p-1),p-1] : n does not divide c}
                               = 2(p-1) - 2 floor((p-1)/n)
                               = O(p) = O(n)  (Hasse, prime-order E/F_p),
```

so at `D=O(n^{1/3})`, `C=O(Dn)=O(n^{4/3})` and `C/(nD)=O(1)` is the
*worst-case zero-count ceiling*, not a lower bound.  A random-like
residual map instead has `E[C]≈N(N-1)/n≈n`, i.e. `C/n≈1`,
`C/(nD)≈1/D`.  Reaching Codex's target `n^{4/3-o(1)}` ordered collisions
would require a constant fraction of all `2D` roots of a positive fraction
of the `~2n` branch functions to be rational collisions simultaneously.

## 3. Construction and evaluation cost accounting

The generator/function construction is already quasi-linear in `M`:

* `x([j]G)` for `j=1..m`: `m` successive group additions (only `m`
  multiples of `G`; O(m) group ops, each O(log p) field ops or O(1)
  projective ops), no enumeration of the full `n`-point orbit;
* `H` from `m` linear factors via a product tree: `O(Mul(m) log m)=O~(m)`
  field ops (the toy uses schoolbook polynomial products at tiny `m`;
  measured `poly_mul_ops=4,10,20,36,47,47` for the six targets), storing
  `m+1` coefficients;
* `H,H'` at one target by Horner: `2m` modular multiplications, one
  inversion, then `R(P)` needs one scalar multiplication `[f(P)]G` costing
  `O(log n)` group operations;
* on `T` targets in a batch, fast multipoint evaluation of `H` and `H'`
  through product/remainder trees costs `O~(m+T)=O~(M+T)` field ops plus
  one inversion per target (or one batched inversion) and `T` scalar
  multiplications `O(T log n)` group ops.

Memory is `O(m)=O(M)` coefficients plus O(1) per target.  There is **no
hidden preprocessing and no `M^2` table**: only the first `m` multiples
of `G` and the degree-`m` polynomial are built.  The toy script does
additionally enumerate all `n` multiples and evaluates `f` on the whole
domain to compute exhaustive known-label histograms; that is diagnostic
(`O(Nm)` field ops, reported in the cost table), not part of the proposed
setup/evaluation budget and not an algorithm.

## 4. Measurements

### 4.1 Fixtures and target collision energy

All six fixtures were validated inside the script: `p,n` prime,
nonsingular curve, `G` on curve, `nG=O`, direct point count `#E(F_p)=n`,
and Hasse bound.  `n>p` for `T101,T211,T1009,T2003,T3001` and `n<p` for
`T4001`.  Target `M=floor(n^{1/3})`, `m=floor(M/2)`, `D=2m+1`.
`C` is the exact ordered collision count over all `N=n-1-2m` domain
points; `maxb` is the largest residual bucket; `C/(N(N-1)/n)` is the
random-residual expectation ratio.  Controls are 99 uniform random
distinct rational pole pairs `U⊂{1,...,(n-1)/2}` (same `m`, same degree,
same exact evaluation).

| fixture | p | n | M | m | D | N | C | C/n | C/(nD) | C/(N(N-1)/n) | maxb | control mean C/n | control mean C/(nD) | control mean maxb | p_C | p_maxb |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 101 | 107 | 4 | 2 | 5 | 102 | 106 | 0.991 | 0.1981 | 1.101 | 4 | 0.924 | 0.1848 | 3.87 | 0.280 | 0.670 |
| T211 | 211 | 227 | 6 | 3 | 7 | 220 | 208 | 0.916 | 0.1309 | 0.980 | 4 | 0.939 | 0.1341 | 4.42 | 0.590 | 0.940 |
| T1009 | 1009 | 1013 | 10 | 5 | 11 | 1002 | 932 | 0.920 | 0.0836 | 0.941 | 5 | 0.967 | 0.0879 | 4.97 | 0.810 | 0.750 |
| T2003 | 2003 | 2039 | 12 | 6 | 13 | 2026 | 1964 | 0.963 | 0.0741 | 0.976 | 6 | 0.988 | 0.0760 | 5.53 | 0.740 | 0.460 |
| T3001 | 3001 | 3019 | 14 | 7 | 15 | 3004 | 3070 | 1.017 | 0.0678 | 1.027 | 7 | 0.990 | 0.0660 | 5.69 | 0.220 | 0.160 |
| T4001 | 4001 | 3917 | 15 | 7 | 15 | 3902 | 3940 | 1.006 | 0.0671 | 1.014 | 5 | 1.000 | 0.0667 | 5.79 | 0.480 | 1.000 |

Orbit/control-mean `C` ratios are `1.072,0.976,0.951,0.975,1.028,1.006`;
orbit/control-mean max-bucket ratios are
`1.034,0.904,1.006,1.086,1.231,0.864`.  No cell exceeds the random-pole
controls.

### 4.2 Growth/sweep in `D`

On `T1009` and `T4001`, `M∈{2,4,6,8,10,12,16,20,24,28}` (49 controls per
cell) gives `C/n` flat near 1 and `C/(nD)` decaying as `~1/D`:

| fixture | D | C | C/n | C/(nD) | maxb | control mean C/n | control mean C/(nD) |
|---|---:|---:|---:|---:|---:|---:|---:|
| T1009 | 3 | 1104 | 1.090 | 0.3633 | 5 | 1.013 | 0.3378 |
| T1009 | 11 | 932 | 0.920 | 0.0836 | 5 | 0.977 | 0.0889 |
| T1009 | 29 | 926 | 0.914 | 0.0315 | 5 | 0.926 | 0.0319 |
| T4001 | 3 | 3916 | 1.000 | 0.3332 | 5 | 1.006 | 0.3353 |
| T4001 | 9 | 3848 | 0.982 | 0.1092 | 6 | 0.991 | 0.1101 |
| T4001 | 17 | 3592 | 0.917 | 0.0539 | 5 | 0.987 | 0.0581 |
| T4001 | 29 | 3928 | 1.003 | 0.0346 | 5 | 0.990 | 0.0341 |

The complete sweep is in `orbit_pole_collision_output.txt`.  The decay
rate tracks the control to within a few percent; there is no sign of a
departure from the random-control rate.

### 4.3 Complete histograms and root-count identity verification

Complete bucket, lag and branch histograms were enumerated exhaustively
on five small fixtures (including `E17_11` with `p>n`, where `|C(h)|=3`
occurs, and `T101/T211` with `p<n`).  `R` is the rational zero count of
`G_{h,c}` on the orbit; `Z` is the exact collision-lift count;
`spurious=R-Z` counts lift-spurious roots.  All assertions pass:
`C_bucket = sum_h z_h = sum_(h,c) Z_(h,c) = sum_b b(b-1)` and
`Z<=R<=2D` for every branch.

| fixture | p | n | m | D | N | C | N_branch | maxZ | maxR | sumR | spurious |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E11_13 | 11 | 13 | 1 | 3 | 10 | 4 | 20 | 2 | 2 | 6 | 2 |
| E17_11 | 17 | 11 | 1 | 3 | 8 | 6 | 30 | 2 | 2 | 14 | 8 |
| E23_31 | 23 | 31 | 1 | 3 | 28 | 40 | 44 | 4 | 4 | 54 | 14 |
| T101 | 101 | 107 | 2 | 5 | 102 | 106 | 200 | 4 | 6 | 194 | 88 |
| T211 | 211 | 227 | 3 | 7 | 220 | 208 | 420 | 4 | 4 | 374 | 166 |

Example complete histograms (all are printed in the output):
`T101` bucket sizes `{1:41, 2:14, 3:7, 4:3}`, lag collision counts
`{0:60, 1:4, 2:34, 3:2, 4:4, 6:2}`, `Z`-branch histogram
`{0:146, 1:10, 2:40, 4:4}`, `R`-branch histogram
`{0:122, 1:2, 2:60, 4:12, 6:4}`.  `T211`: bucket sizes
`{1:86, 2:38, 3:14, 4:4}`, lag `{0:134, 2:80, 4:12}`, `R`-branch
`{0:260, 2:132, 3:2, 4:26}`.  `E17_11` prints `N_branch=30`
(nonzero multiples of `n` in `[-(p-1),p-1]` removed) and passes the same
identity with three branch constants.

### 4.4 Planted toys

* **Planted rational pole-pair toys.**  On `E11_13` with planted
  non-consecutive pole pairs `U={1,4}` (`m=2,D=5,N=8`) and on `E17_11`
  with `U={1,3}` (`m=2,D=5,N=6`), the script verifies `H(x_u)=0`,
  `H'(x_u)≠0` and `f(-P)=-f(P)` and runs the complete histogram/root-count
  check.  Both pass: `E11_13` gives `C=4`, bucket sizes `{1:4,2:2}`;
  `E17_11` gives `C=0` with `maxR=2`, `spurious=4`, all assertions
  passing.
* **Planted synthetic collision-class tables (detector positive
  controls, not rational functions).**  With synthetic `p=101,n=13`,
  planting residuals with bucket sizes `[4,4,5]` gives exactly `C=44`
  (`4*3+4*3+5*4`), bucket histogram `{4:2,5:1}`, and the same lag/branch
  identity; planting all residuals `0` (`F_k=k`) gives `C=156=13*12`,
  bucket `{13:1}`.  This confirms the bucket/lag/branch counting and
  detector sensitivity in a collision-rich regime, while not claiming a
  rational-function construction.

### 4.5 Setup and evaluation cost observations

Measured diagnostic microbenchmarks at target `M=floor(n^{1/3})` (script
`orbit_pole_collision_output.txt`; `setup_us` times only the polynomial
product tree, `x_j` being supplied from the validation cache; actual
setup also needs `m` group additions; `diag_eval_ms` is the exhaustive
`N`-point diagnostic evaluation on `N/2` half-orbit points, not a
proposed-budget evaluation):

| fixture | m | D | H coeffs | poly mul ops | Horner mult/eval | diag half evals | setup_us | diag eval ms | 99 controls s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 2 | 5 | 3 | 4 | 6 | 51 | 7.0 | 0.034 | 0.00 |
| T211 | 3 | 7 | 4 | 10 | 8 | 110 | 5.7 | 0.066 | 0.02 |
| T1009 | 5 | 11 | 6 | 20 | 12 | 501 | 11.0 | 0.498 | 0.09 |
| T2003 | 6 | 13 | 7 | 36 | 14 | 1013 | 12.6 | 0.962 | 0.18 |
| T3001 | 7 | 15 | 8 | 47 | 16 | 1502 | 13.6 | 1.465 | 0.23 |
| T4001 | 7 | 15 | 8 | 47 | 16 | 1951 | 15.5 | 3.378 | 0.45 |

The generator construction is `O~(M)` field ops and `O(M)` memory with
no full-orbit or `M^2` table; the diagnostic itself is `O(Nm)` and uses
all labels only to measure the statistic.

## 5. Proved vs empirical vs open; stopping verdict

**Proved (under smooth `E/F_p`, prime-order `G`, `n≠p`, `m<n/2`, `f` as
above).**
1. `f` has simple paired poles at `±[j]G`, a simple pole at `O`, is odd,
   and has total pole degree `D=2floor(M/2)+1`.
2. The residual collision statistic satisfies
   `C=sum_b b(b-1)=sum_h z_h=sum_{h,c} Z_{h,c}` with branch constants
   `c∈C(h)={c∈[-(p-1),p-1]:c≡h mod n}` and lift-spurious gap
   `R_{h,c}-Z_{h,c}≥0`.
3. Every branch function `G_{h,c}` is nonzero and has pole degree `≤2D`,
   hence `0≤Z_{h,c}≤R_{h,c}≤2D`, `C≤2D(2(p-1)-2floor((p-1)/n))=O(Dn)`
   on prime-order curves (Hasse), and `C/(nD)=O(1)` is only an algebraic
   ceiling.
4. Construction `O~(M)` field ops + `O(M)` group ops/memory; batch
   evaluation `O~(M+T)` field ops plus `T` scalar multiplications; no
   hidden `M^2` preprocessing/table.

**Empirical (finite exact diagnostics, all known-label).**
1. On six fixtures `n=107..3917`, at target `D≈n^{1/3}`, `C/n≈1` and
   `C/(nD)≈1/D`; orbit collision counts and largest buckets are
   indistinguishable from random distinct rational pole-pair controls
   (`p_C=0.22..0.81`, orbit/control `C` ratios `0.95..1.07`).
2. `D`-sweeps on `T1009` and `T4001` (`D=3..29`) show `C/(nD)` decaying as
   `~1/D` exactly at the control rate.
3. Complete bucket/lag/branch histograms and the root-count identity
   pass with all bounded-root assertions on `E11_13,E17_11,E23_31,T101,
   T211`, on planted rational pole pairs, and on planted synthetic
   collision-table positive controls.

**Open / not proved.**  Whether any *other* explicit rational function or
algebraic identity can make a positive fraction of branch roots land on
collisions (saturating `C=Θ(Dn)=Θ(n^{4/3})` at `D=n^{1/3}`), or whether
any sharpened obstruction forbids it.  The present orbit-pole family does
not do so on any tested curve; its collision energy is random-scale.

**Stopping rule.**  The normalized collision energy `C/(nD)` continues to
decay at the random-control rate `~1/D` rather than staying near a
positive constant, and the raw `C/n` is flat near the random-map value
`1` with no excess over random pole-pair controls.  **Abandon the
orbit-pole logarithmic-derivative family.**  No `n^{1/3}`, cube-root, or
ECDLP claim is made; all measurements are diagnostic and use known
labels.

## 6. Files and reproducibility

* `orbit_pole_collision_toy.py` — self-contained diagnostic script
  (`python orbit_pole_collision_toy.py`).
* `orbit_pole_collision_output.txt` — captured output, runtime 3.44 s,
  deterministic seed `20261215`.
* `ORBIT_POLE_COLLISION_ENERGY_OPTION.md` — this note.

Existing workspace files were not modified.

## Audit note (`ORBIT_POLE_COLLISION_ENERGY_AUDIT.md`)

Pass with minor corrections; deterministic outputs reproduced on rerun4.01-4.06s
vs3.44s; pole/degree derivation, root-count identity, Z<=R<=2D, ceiling
C<=2D N_branch=O(Dn), cost, fixtures, controls, sweeps, histograms, planted
tests, stopping verdict check. Corrections:
- "No cell exceeds random-pole controls" inaccurate against control means
  (orbit C up to1.072x, maxb up to1.231x); say no statistically significant
  excess.
- Statistical power limited:99/49 controls six curves n<=3917 p_maxb min.16
  T3001; non-detection not asymptotic impossibility proof.
- Minor notation |C(h)|<=... not equality; all multiples n incl0 removed branch
  count; Horner cost 2m vs table2m+2; runtime slightly optimistic.
- O(M) memory applies proposed setup/eval; toy diagnostic holds O(n) arrays
  disclosed. No O(n^(1/3))/ECDLP overclaim.
