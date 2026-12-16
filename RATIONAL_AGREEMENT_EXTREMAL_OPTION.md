# Rational agreement extremal option: exact small-curve search, reflection controls and higher-difference obstructions

Code: `rational_agreement_extremal_toy.py` · output:
`rational_agreement_extremal_output.txt` (exact arithmetic; total runtime 36.6 s on
this machine).  Existing workspace files were not modified.

**Status / verdict.** This is a Direction-2 follow-up diagnostic note, not an
algorithm or candidate.  On five ordinary prime-field curves
(`p=11,13,17,19,23`, `n=13,19,23,23,31`) the **exact exhaustive** maxima of
`K=|A_f|` over `L(D[O])`, and exact maxima over **all** degree-`<=2` rational
functions and (for `p=11,13,17`) **all** degree-`<=3` rational functions in
`Rat_D` over `F_p`, match the random-label union-bound threshold to within a
constant of 0–2 and lie inside random-label permutation/equivariant null
distributions.  No construction or family achieves `K` materially above the
random/permutation scale, and no near-extremal agreement was found.  The
inversion counterexample `F(P)=f(P)+f(-P)-n == 0` is classified and reproduced;
it does not beat the random baseline once the correct equivariant null is
used.  Multiple differences / mixed differences / additive energy give only
**weaker** exponents (`O(D^{1/4} n^{3/4})=O(n^{5/6})` for `r=2`); no
power-saving improvement over `K <= 2 sqrt(Dn)+O(1)` is proved here.  The main
sharpness/constructibility question remains **open**; no `O(n^{1/3})` or ECDLP
claim is made.

## 1. Setting and exact search domains

Let `E/F_p` be short Weierstrass `y^2=x^3+ax+b`, `G in E(F_p)` of prime order
`n != p`, `P_k=[k]G`, `ell(k)=k mod p`, and
`A_f={k in Z/n : f(P_k)=ell(k) finite}`, `K=|A_f|`.  The proved divisor bound
from `SPARSE_RATIONAL_AGREEMENT_OPTION.md` is used throughout:
under `p!=n`, nonconstant `f` of pole degree `D<2n`,
`|A_f cap (A_f-h)| <= 4D` for `h!=0`, hence `K(K-1) <= 4D(n-1)` and
`K <= 2 sqrt(Dn)+O(1)`; at `D=n^{1/3}`, `K=O(n^{2/3})`.

Exact search spaces used:

* **`L(D[O])`** (`dim=D`): basis `1,x,y,x^2,xy,...` with pole orders `2i`
  and `2i+3` at `O`.  For each fixture and `D=2..5` with `p^D <= 7*10^6`
  **all `p^D` coefficient vectors** were enumerated (`E11_13` through
  `D=5`; `E23_31` through `D=5`).  On nonzero points `k=1..n-1` (where
  nonconstant `L(D[O])` functions are finite); `k=0` is a pole and never an
  agreement.
* **Full `Rat_2`**: every rational map of degree `<=2` over `F_p` is
  `f(P)=(a x(P-Q)+b)/(c x(P-Q)+d)` with `Q in E(F_p)` (since `n` is odd,
  `2` is invertible on `E(F_p)` and `Q` runs over all `n` Pic^2 classes) and
  projective `(a,b,c,d)` with `ad-bc!=0`, plus constants.  Exhausted
  projectively over all `n` classes and all `n` points `k=0..n-1`, including
  `k=0` via homogeneous coordinates on `P^1`.
* **Full `Rat_3`** (for `p=11,13,17`): all ratios `A/B` with
  `A,B in L((D-1)O+S)` for every `S in E(F_p)`, `D=3`, i.e. all `n p^5`-scale
  projective pairs.  `L(2O+S)=span{1,x,h_S}` with
  `h_S=(y+y_S)/(x-x_S)` (simple pole at `S` and `O`).  Candidates were
  evaluated exactly as rational functions at all `n` points including `O`,
  `S`, and any common zeros of `A,B` (local power-series cancellation), so
  no `0/0` basepoint false positives remain.  The linear list-decoding count
  excludes `S` (where the value is branch-dependent); all candidates within
  the rigorous error bound of the class maximum were exact-evaluated.

Each fixture was validated: `p,n` prime, nonsingular curve,
`#E(F_p)=n` by direct point count, and generator order `n`.

### Fixtures

| name | `p` | `a` | `b` | `n` | `G` |
|---|---:|---:|---:|---:|---|
| E11_13 | 11 | 1 | 6 | 13 | (2,4) |
| E13_19 | 13 | 0 | 2 | 19 | (1,4) |
| E17_23 | 17 | 3 | 5 | 23 | (1,3) |
| E19_23 | 19 | 2 | 9 | 23 | (0,3) |
| E23_31 | 23 | 19 | 9 | 31 | (0,20) |

`E23_31` is the exact audit counterexample fixture from
`SPARSE_RATIONAL_AGREEMENT_AUDIT.md`; `E13_19` has `j=0` (`p=1 mod 3`).

## 2. Proved statements added here

### 2.1 Inversion / reflection identities (classification)

For any rational `f in F_p(E)` (or over the closure taking rational values on
`A_f`), put `F(P)=f(P)+f(-P)-n` with `n` interpreted in `F_p`.  Then

```
F == 0  <=>  f = g + c,   c = n/2 mod p,   g(-P) = -g(P)  (g odd).
```

Proof: if `F==0`, set `c=n/2 mod p` (2 invertible as `p` is odd) and
`g=f-c`; then `g(P)+g(-P)=0`.  Converse immediate since `2c-n=0` in `F_p`.
In this case, for any nonzero `k in A_f`,
`g((n-k)G)=-g(kG)=c-k`, so `f((n-k)G)=2c-k=n-k mod p`; hence
`A_f = -A_f` automatically and `K` is even (n odd).  Thus the earlier
inversion argument cannot bound `|A_f cap (-A_f)|` by `2D` when `F==0`: the
difference/sum function is identically zero and the zero count is void.
The same identically-zero caveat applies to every reflection
`P -> [t]G-P` and to each wrap/non-wrap branch (whose label sums are `t` or
`t+n mod p`, as corrected in the audit).

The odd subspace of `L(D[O])` is spanned by `y x^i` with pole order
`2i+3 <= D`, so has dimension `floor((D-1)/2)` (plus the fixed constant `c`).
Agreement is determined on only `(n-1)/2` pairs, and the divisor bound is
unchanged.  With the correctly equivariant random-label null (permuting the
complementary label pairs, including optional orientation flips), its
random-label union-bound scale is still `Theta(D log p/log D)` (factor-2
in dimension and factor-2 in `K` only change constants), not
`Theta(n^{2/3})`.  **No exponent improvement.**

### 2.2 Multiple differences and additive energy (weaker exponents)

For `h1,h2 in Z/n`, let `M_{h1,h2}(P)` be the mixed second difference
`f(P+h1G+h2G)-f(P+h1G)-f(P+h2G)+f(P)`.  Its pole degree is `<=4D`.  On a
parallelogram `k,k+h1,k+h2,k+h1+h2 in A_f` (indices mod `n`), the alternating
sum of the labels `ell` is `n*d mod p` where
`d = floor((k+h1)/n)+floor((k+h2)/n)-floor((k+h1+h2)/n) in {-1,0,1}`
(exact finite check; three branches).  Hence one of `M - n, M, M+n` vanishes
at `kG`.

Under the target regime `D<n/2` (so `2D<n`), none of `M, M±n` is identically
zero for `h1,h2` both nonzero: otherwise a first difference `g_h` is constant
or invariant under a nonzero translation of order `n`, forcing either
`g_h=0` (ruled out by `D<2n`) or a nonempty pole divisor of degree `<=2D`
which is a union of `n`-orbits, impossible for `2D<n`.  Each branch has at
most `4D` zeros, so each parallelogram pair with `h1,h2` both nonzero
contributes at most `12D` agreement cubes.  The pairs with `h1=0` or
`h2=0` have `M==0` identically and are not zero-counted; their cube counts
total at most `2K^2` (subtracting the overlap `h1=h2=0`).  Summing the
nonzero-pair cube counts and adding back the degenerate terms identifies
the sum of all cube counts with the additive energy
`E(A)=#{(a,b,c,d) in A^4 : a+b=c+d}`:

```
E(A) <= 2 K^2 + 12 D (n-1)^2.
```

Cauchy-Schwarz gives `E(A) >= K^4/n`; combining yields
`K^4 <= 2 n K^2 + 12 D n^3 + O(1)`, hence

```
K = O((D^{1/4}+1) n^{3/4})   [D<n/2].
```

At `D=n^{1/3}` this is `O(n^{5/6})`, **worse** than the pairwise
`O(n^{2/3})`.  The apparent parallelogram improvement is illusory because the
second-difference degree is `4D`, not `D`.

More generally the order-`r` mixed difference has pole degree `<=2^r D`,
finitely many branch constants (Gowers box count), and iterated
Cauchy-Schwarz gives, under `2^{r-1}D<n`,

```
K = O_r( (D+1)^{1/2^r} n^{1-1/2^r} ),
```

whose exponent at `D=n^{1/3}` is `1 - 2/(3*2^r)` (`2/3, 5/6, 11/12,...` for
`r=1,2,3,...`), again worse for every `r>=2`.  Equivalently, the pairwise
energy bound
`E(A)=K^2+sum_{h!=0}r(h)^2 <= (4D+1)K^2` combined with `E(A)>=K^4/n`
already recovers the optimal pairwise `K<=sqrt((4D+1)n)`; the direct
parallelogram energy upper bound is much weaker.  No Apollonian/energy or
higher-order-difference refinement beyond the two-point divisor bound was
found.

### 2.3 Abel saturation obstruction (near-boundary rigidity)

Let `f` be `F_p`-rational of pole degree `D` with pole divisor `P` of sum
`s in E(F_p) ~= Z/n` (Abel sum; for `L(D[O])`, `s=0`).  For `h!=0`, assume
no pole cancellation between `P` and `P-hG` (so `g_h` has pole degree
exactly `2D`), and suppose `g_h(P)=f(P+hG)-f(P)-h` has its full possible
`2D` zeros exactly at rational agreement points
`B_h^+ = {k in A: k+h<n, k+h in A}`.  Then
`div(g_h)=sum_{k in B_h^+}(kG) - P - (P-hG)` is principal, so Abel's
theorem gives the necessary congruence

```
sum_{k in B_h^+} k == 2s - D h  (mod n).
```

The wrap branch gives the same congruence with `g_{h-n}` and `B_h^-`.
Consequently, exact equality `K(K-1)=4D(n-1)` in the pairwise proof forces
`r(h)=4D` for every nonzero `h`, i.e. `A_f` must be an `(n,K,4D)` cyclic
difference set and satisfy all these Abel congruences (with `2D` saturation
on both branches for every `h`).  Classical difference-set parameter
arithmetic (e.g. Bruck-Ryser-Chowla / multiplier conditions) obstructs many
exact parameter tuples, but no power-saving bound for *near*-extremal `A_f`
follows from this; it only gives boundary rigidity/necessary congruences.

## 3. Exact experimental results

### 3.1 Exact exhaustive `L(D[O])`

Table columns: exact true max `K`, random-label union-bound threshold
`k_UB` (smallest `k` with `p^D P(Bin(n-1,1/p)>=k) < 1`), exact
permutation-null `p`-value (labels shuffled preserving repeats; 80/50/25/12
trials for `D=2..5`; `D=5,p=23` permutation control not run due runtime).
Every exact permutation-null `max` is in the output; all `p`-values are
0.21–1.00.

| curve | `D=2` max / UB / p | `D=3` max / UB / p | `D=4` max / UB / p | `D=5` max / UB / p |
|---|---|---|---|---|
| E11_13 | 5 / 5 / .210 | 5 / 6 / 1.000 | 7 / 7 / .423 | 8 / 8 / .385 |
| E13_19 | 6 / 6 / .407 | 6 / 7 / 1.000 | 7 / 8 / 1.000 | 9 / 9 / .615 |
| E17_23 | 6 / 6 / .358 | 7 / 7 / .627 | 7 / 9 / 1.000 | 9 / 10 / .846 |
| E19_23 | 6 / 6 / .284 | 6 / 7 / 1.000 | 7 / 9 / 1.000 | 9 / 10 / .769 |
| E23_31 | 6 / 6 / .605 | 8 / 8 / .373 | 8 / 9 / 1.000 | 10 / 11 / not run |

The arrangement/list-decoding decoder (enumerating all invertible `D`-row
subsets) was asserted to reproduce every exhaustive true maximum exactly.
At fixed `D`, observed maxima vary little across curves and never exceed the
random union-bound threshold; e.g. at `D=3` (`n^{1/3}~2.7–3.1`) all exact
maxima are 5–8 while the divisor bounds `2 sqrt(Dn)+O(1)` are 12–19.

Representative exact best functions and divisor/energy checks (Section 5 of
output):

| curve / cell | best coeffs / form | `K` | max `r(h)` | bound `4D` | saturated branches |
|---|---|---:|---:|---:|---:|
| E11_13 `L(3)` | `(4,4,0)` (actual degree 2) | 5 | 3 | 12 | 0 |
| E13_19 `L(5)` | `(7,2,11,12,6)` | 9 | 5 | 20 | 0 |
| E17_23 `L(5)` | `(0,7,8,6,7)` | 9 | 5 | 20 | 0 |
| E23_31 `L(3)` | `(4,0,1)` = `y+4` | 8 | 4 | 12 | 0 |
| E23_31 `L(5)` | `(1,3,21,2,12)` | 10 | 5 | 20 | 0 |

All satisfy `max r(h) <= 4D`, `K^4/n <= E(A) <= (4D+1)K^2`, and
`sum_h r(h)=K(K-1)`; no shift saturates `r(h)=4D` or `2D` in these cells
(energy e.g. E13_19 `L(5)`: `E=385` vs `K^4/n=345.3` and upper 1701).
The individual difference-function bound can be attained on larger fixtures
(as recorded in the earlier note), but near-extremal agreement would require
*simultaneous* saturation of almost all `h`, which is absent.

### 3.2 Exact full `Rat_2` and `Rat_3`

`Rat_2` includes all degree `<=2` functions over `F_p` and point `k=0`.
`M~n p^3`; permutation null uses the same exact full search on 30–40 random
label permutations (preserving repeats, including `0`).

| curve | exact max `K` | UB threshold | perm-null mean / q95 / max | p |
|---|---:|---:|---|---:|
| E11_13 | 6 | 7 | 6.35 / 7 / 8 | 1.000 |
| E13_19 | 7 | 9 | 7.78 / 8 / 9 | 1.000 |
| E17_23 | 8 | 9 | 8.10 / 9 / 9 | .951 |
| E19_23 | 7 | 9 | 7.90 / 9 / 9 | 1.000 |
| E23_31 | 7 | 10 | 8.93 / 10 / 10 | 1.000 |

Full `Rat_3` (`M~n p^5`, exact rational evaluation including `O`, class
point `S`, and basepoint cancellation):

| curve | `p` | exact max `K` | set `A` | UB threshold | permutation control |
|---|---:|---:|---|---:|---|
| E11_13 | 11 | 8 | `[0,4,6,7,8,9,10,11]` | 9 | 12/12 null maxima = 8, `p=1.000` |
| E13_19 | 13 | 9 | `[0,5,7,9,11,12,14,16,18]` | 11 | not run (union baseline) |
| E17_23 | 17 | 9 | `[2,3,4,5,6,12,16,20,21]` | 11 | not run (union baseline) |

These exact `Rat_3` maxima are again just below/at the random-label
union-bound threshold (`M*P(Bin>=9)` etc. is of order a few–tens on these
tiny fields); the `E13_19` `K=9` is not anomalous (`p=13,n=19`,
`D=3`, where tiny-`n` random threshold already reaches 9–11, while the
divisor bound is ~15).  No exact full-`Rat_D` search over `F_p` exceeds
random.

### 3.3 Inversion identity and equivariant controls

The audit counterexample is reproduced exactly: on `E23_31`
(`p=23,n=31`), `f=y+4` (`L(3)`, coeffs `(4,0,1)`) has
`A={1,9,13,15,16,18,22,30}`, `K=8`, `-A=A`, and
`|A cap (-A)|=8 > 2D=6`; `F=f(P)+f(-P)-31 = (y+4)+(-y+4)-31 = -23 = 0 mod 23`
identically.  Exhaustive search also shows the odd+`c_0` subspace ties the
general `L(D)` maximum at `E11_13 L(5)` (`K=8`, coeffs `(1,0,0,10,6)`),
`E23_31 L(3)` (`K=8`, `y+4`) and `E23_31 L(4)` (`K=8`, `y+4`).

Using the equivariant null (500 trials for `D=3`, 300 for `D=5`; random
pair-label permutation with independent orientation flips):

| curve | `D=3` odd+`c0` max / equiv p | `D=5` odd+`c0` max / equiv p |
|---|---|---|
| E11_13 | 4 / .735 | 8 / .103 |
| E13_19 | 4 / .950 | 6 / 1.000 |
| E17_23 | 6 / .329 | 6 / 1.000 |
| E19_23 | 4 / .956 | 6 / 1.000 |
| E23_31 | 8 / .080 | 8 / .890 |

The two smallest nominal `p`-values (`E23_31 D=3`, `.080`; `E11_13 D=5`,
`.103`) are among ten symmetric cells and are not evidence of systematic
excess; both have null maxima 10 (larger than the true `K=8`).  The important
point is that symmetry doubles agreement relative to one constraint per pair,
so an ordinary permutation control applied to a symmetric family is the
wrong null; the equivariant control accounts for it and leaves no excess.

## 4. Verdict, proved vs empirical vs open, and candidate gate

**Proved here (unconditional under stated hypotheses).**

1. `F(P)=f(P)+f(-P)-n == 0` iff `f=g+c` with `c=n/2 mod p` and `g` odd;
   then `A_f=-A_f`, so the `<=2D` symmetric-pair bound is invalid in that
   case.  Reflection sums use branch constants `t` or `t+n mod p`; the same
   nonvanishing check is required for every reflection branch.
2. Mixed second-difference/parallelogram count gives
   `E(A) <= 2K^2+12D(n-1)^2` under `D<n/2`, hence
   `K=O(D^{1/4} n^{3/4})=O(n^{5/6})` at `D=n^{1/3}` (weaker than pairwise);
   general `r`-th differences give `K=O_r((D+1)^{1/2^r} n^{1-1/2^r})`,
   also weaker for `r>=2`.  Pairwise energy upper bound recovers the same
   `K=O(sqrt(Dn))` as the divisor proof; no sharper energy/Apollonian
   exponent follows in these forms.
3. Abel saturation congruences `sum_{B_h^+}k == 2s-Dh (mod n)` and their
   wrap analogues are necessary at full zero degree; exact equality in the
   pairwise bound forces a cyclic difference set and all these congruences.
   No power-saving bound for near-extremal sets follows.
4. Inversion-symmetric (and more generally reflection-symmetric) families
   have at most half-dimensional parameter spaces and do not change the
   random-label exponent.

**Empirical (five small ordinary curves, exact searches).**

* Exhaustive `L(D[O])` (`D=2..5`) and exact full `Rat_2` (`p=11..23`) and
  full `Rat_3` (`p=11,13,17`, including `O` and exact basepoint/class-point
  evaluation) show observed maxima equal to, or 1–2 below, random-label
  union-bound thresholds, with permutation/equivariant `p`-values scattered
  in `[0.08,1.00]`; no cell shows material excess over random labels after
  accounting for the number of tests and symmetry dimension.
* At the small target `D~n^{1/3}` (`D=3`), exact `L(3)` maxima are 5–8,
  full `Rat_2` maxima 6–8, full `Rat_3` maxima 8–9, far below the divisor
  bounds 12–19 and the `n^{2/3}` scale (7–10 here) at any near-saturation
  level; larger `D=5` values (8–10) are at the random union-bound threshold
  for `p^5` / `n p^5` functions.
* The audit inversion counterexample is confirmed (`K=8>2D` symmetric
  intersection on `p=23`), but its equivariant `p`-value is ~0.08 and it is
  not above general/equivariant random maxima.

**Open.**  Whether any ordinary prime-field `(E,G)` admits nonconstant `f`
of degree `D=n^{1/3}` with `K` near `sqrt(Dn)` (or materially above the
random-label scale `Theta(D log p/log D)`); and whether a global
algebraic-geometric argument (beyond pairwise differences, energies,
higher-order translation compatibility and Abel saturation) can prove a
power saving `K <= (Dn)^{1/2-delta}`.

**Candidate gate / cost accounting.**  No candidate was found; all searches
are known-label diagnostics (exhaustive over `p^D` or `n p^{2D-1}`
functions) and fail the cost conditions.  Any future candidate would need
independent verification (curve/order validation, exact pointwise agreement
on `A_f`, direct `g_h`/`g_{h-n}` zero checks, non-equivariant and equivariant
permutation controls) and must satisfy
`C_build <= n^{1/3+o(1)}`, `C_eval = n^{o(1)}`, and **no hidden labeled
preprocessing** (no learning/storing an `O(n^{2/3})` table of labelled
points).  No `O(n^{1/3})` or ECDLP algorithm is claimed here.

## 5. Files and reproducibility

* `rational_agreement_extremal_toy.py` — exact diagnostic script.
* `rational_agreement_extremal_output.txt` — captured output (runtime
  `36.6s`, seed `20261215`).
* This note.  Existing files (`SPARSE_RATIONAL_AGREEMENT_*`,
  `CODEX_NEXT_IDEAS.md`, etc.) were read only and left unchanged.

## Audit note (`RATIONAL_AGREEMENT_EXTREMAL_AUDIT.md`)

Pass as diagnostic; full rerun37.10s vs36.64s all140 lines identical after timing;
verified20 L(D) maxima, five Rat_2 max6,7,8,7,7, fixture/reflection/floor
branches, E23_31 f=y+4 counterexample, Rat_3 best functions, inversion/energy/
Abel/equivariant/no O(n^(1/3)). Corrections:
1. Opening "within0-2" overclaims: E23_31 Rat_2 is7 vs UB10 (difference3);
   "inside null distributions" should exclude Rat_3 E13_19,E17_23 where no
   permutation control run (only E11_13).
2. §2.2 energy proof needs explicit nonconstant f; constant f M=0; M=+-n
   impossible outright by iterating translation.
3. §2.3 state no-pole-cancellation hypothesis and exact equality forces
   single-point pole divisor D*Q.
4. §1 k=0 never agreement for nonconstant L(D[O]); zero constant agrees at O
   but trivial/excluded by search convention.
5. Rat_3 excludes S because basis h_S has pole there, not branch-dependent;
   value at S well-defined/resolved by code.
6. Minor numeric ranges n^{1/3}2.35-3.14, n^{2/3}5.5-9.9, p-value wording.
