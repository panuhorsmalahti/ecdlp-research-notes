# Split-fiber / low-degree rational-map factor bases on prime-order curves

**Status.** Diagnostic / option note (15 Dec 2026). No existing workspace files
were modified. Companion exact toy: `split_fiber_fb_toy.py`, captured output
`split_fiber_fb_output.txt` (pure stdlib, <1 s runtime; exact arithmetic on
T101, T211, T1009). No `O(n^{1/3})` or ECDLP algorithm is claimed; the note
separates **proved** statements from **heuristic/empirical** and **open** ones.

**Verdict.** Factor bases built from split fibers/preimages of low-degree
rational maps `f:E -> P^1` do expose a real algebraic phenomenon not present
in random sets: `f=x^D` with `D | p-1` has split P^1 fibers of full rational
x-fiber size `D` and typical on-curve size `~D/2` x-orbits, and non-even
degree-3 maps (`f=y`, lines) give split fibers of 3 rational points carrying a
**free homogeneous sum-zero relation** (`B/3` independent relations). Both
are, however, negative for the ECDLP programme:

1. **No coverage/energy advantage.** On T101/T211/T1009 at matched `B`, the
   literal signed `m`-sum x-orbit coverage of `x^D` fiber bases is within noise
   of random bases (ratios `0.88-1.07` for `m=3,4`, depending on sampled
   fibers; no systematic excess over random/interval controls). Cubic `y`-fiber
   bases have **lower** coverage (ratios `0.70-0.87` for `m=4`) because their
   built-in relations create collisions.
2. **Fiber relations are gauge, not information.** Every split fiber of
   `f in L(dO)` yields a divisor identity `sum P_i = O` among factor-base
   points. For even maps `f in F_p(x)` (including `x^D`, Chebyshev) this is
   only the trivial `P+(-P)=O` sign pairing and gives no relation among
   x-orbit logs. For non-even `f` of degree `3` it gives one homogeneous row
   per triple (`r <= B/3` for disjoint fibers, at most `2B/3` for `j=0` GLV).
   Such rows lie in the label-gauge space `K` (zero coefficient on `G,Q`, zero
   informative rank) and only reduce unknowns/LA by a constant factor
   (`<=1/3` rows, `<=4/9` LA work); they do not determine `alpha`.
3. **Sparse natural equation does not become an exact sparse factor base.**
   A single partial `x^D` fiber has natural polynomial `x^D-s` (2 terms,
   degree `D`), but the on-curve subset has exact polynomial `L_S` of degree
   `B` (typically dense, `B+1` terms; toy examples 4-5 terms for `B=3,4`).
   The sparsity comes from `D-B` off-curve/twist roots; the earlier structured
   scan measured that retaining them in raw equations makes Groebner
   elimination slower/timeouts, while filtering to exact `L_S` restores dense
   degree `B`. Only a *fully E-split* fiber has sparse exact `L_S=x^D-s`; for
   `D~n^{1/6}` such fibers have heuristic density `~2^{-D}` and finding one
   costs hidden exponential work (except CM `j=0,D=3` / `j=1728`, which give
   constant-factor GLV folding only).
4. **Availability and fiber-size limits.** `x^D` rational fibers have size
   controlled by `g=gcd(D,p-1) <= D`; medium-sized split fibers exist only if
   `p-1` (or `p+1` for Chebyshev/torus) has a suitable divisor. On a safe prime
   `p-1=2q` no medium `D` gives more than `O(1)` x-roots; only `D=q` gives
   huge `~p/4`-orbit fibers (LA `n^2`). Isogeny/Lattes quotient fibers have
   **at most one** `F_p`-rational point on prime-order `E(F_p)` for degree
   `d<n` (kernel has no rational point), since `phi:E(F_p)->E'(F_p)` is a
   bijection. Automorphism quotients have rational fiber size `<=6` (ordinary
   prime-field curves) and reduce to CM/GLV constant factors.
5. **Full cost.** With `B=n^beta`, arity `m`, coverage
   `p_succ=min(1,Theta((2B)^m/n))`, oracle cost `n^delta`, the exponent remains
   `E=max(beta+delta+max(0,1-m beta), 2 beta)`, with at most constant-factor
   improvements from cubic-fiber relations. `B=n^{1/3}` has dense LA
   `B^2=n^{2/3}` even with a free oracle (worse than rho `n^{1/2}`);
   `B=n^{1/6}` still needs the missing sub-`B^3` 6SUM decomposition oracle
   (`Q=O(B)` per target for `m=6` with `O(B^2)` preprocessing). No split-fiber
   identity supplies it; generic `3+3`/`2+3` MITM remains `n^{2/3}`/`n^{5/6}`.

---

## 1. Definitions and proved fiber facts

Let `E/F_p` be ordinary short Weierstrass with `#E(F_p)=n` prime (`n asymp p`,
`p>3`), `G` generator, `Q=[alpha]G`. A nonzero nonconstant
`f in F_p(E)` of degree `d=deg(f)=sum_Q ord_Q^-(f)` maps `E -> P^1`; for
`t in P^1(F_p)` let

```
F_t = { P in E(F_p) : f(P)=t, P finite },
r_f(t) = |F_t|.
```

For separable `f` of degree `d`, `r_f(t) <= d` (counted with multiplicity
`<=d`; distinct rational points `<=d`). A factor base formed from target set
`T subset P^1(F_p)` is `S_T = union_t x(F_t)` (x-orbits), of size
`B <= sum_{t in T} r_f(t)`, and `B = (1/2) sum r_f(t)` when `f in F_p(x)`
(even in `y`; every rational fiber point pairs with `-P`, except rational
2-torsion which is absent since `n` is odd prime).

**Proved — `f=x^D`, `D | p-1`.** All `(p-1)/D` nonzero D-th powers
`t=s` have exactly `D` rational x-roots. Each root `x` contributes an
x-orbit on `E` iff `x^3+ax+b` is a nonzero square (then `(x,+-y) in E(F_p)`);
let `mu_D` be the D-th roots of unity in `F_p`. The total number of on-curve
x-roots over all nonzero D-th-power fibers equals the number of on-curve
x-values with `x != 0`, namely `(n-1)/2 - I_0` where `I_0 in {0,1}` indicates
whether the `x=0` fiber(s) is/are on `E`. Hence the mean on-curve fiber size is
exactly

```
mean_x(fibre) = [ D/(p-1) ] * [ (n-1)/2 - I_0 ] = (D/2)(1 + O(1/sqrt(p))),
```

using Hasse `n=p+1+O(sqrt p)`; the geometric upper bound is `D` x-orbits
(`2D` points). This is why powers on `P^1` give large rational fibers on `E`:
the monomial map `x -> x^D` has cyclic splitting over `F_p` of density
`1/D` (not `1/D!`), and the curve equation only halves the count via the
quadratic character.

**Heuristic / empirical (not proved here).** The on-curve counts across the
`(p-1)/D` fibers behave like `Binomial(D,1/2)` (mean `D/2`, sd `sqrt(D)/2`,
full E-split probability `~2^{-D}`). Toy measurements match this:
T1009: `D=28` mean 14.03, sd 2.39, max 18/28, full-split 0/36; `D=36` mean
18.04, sd 2.23, max 22/36, full 0/28; `D=48` mean 24.05, sd 3.81, max 31/48,
full 0/21; `D=56` mean 28.06, sd 3.36, max 35/56, full 0/18. T101 `D=20`
mean 10.4, max 13/20, full 0/5; T211 `D=14` mean 7.53, max 10/14, full 0/15.
(Full-split small fibers occur at toy `D=3,4,6`: T1009 `D=6` has 7/168 full
and T101 `D=5` 2/20 full; expected `~(p-1)/D * 2^{-D}`. At `D~n^{1/6}`,
`(p/D)2^{-D}` is super-polynomially small.) No independence theorem for
`chi(x^3+ax+b)` on `mu_D`-cosets is proved here; character-sum bounds are not
claimed.

**Proved — availability.** For general `D`, the number of rational roots of
`x^D=s` is either `0` or `g=gcd(D,p-1) <= D`, so a fiber has at most `g`
rational x-roots (at most `g` x-orbits). Over the `(p-1)/g` image fibers, the
mean number of on-curve x-orbits is
`[g/(p-1)]*((n-1)/2 - I_0) ~ g/2`. Thus to obtain fiber size `~B`, one needs
a divisor `D` (or `g`) of `p-1` comparable to `B`; `D` itself can be replaced
by `g`. For a
safe prime `p=2q+1` (e.g. toy `p=107, q=53`), every `D<q` has
`gcd(D,p-1) in {1,2}`, so every `x^D` fiber has at most `2` rational x-roots
(`O(1)` x-orbits); `D=q` gives two fibers of size `(p-1)/2` x-roots
(`~p/4` on-curve x-orbits, `B~n/4`, LA `n^2`). Chebyshev/Dickson/torus maps
have the same arithmetic dependence with `gcd(D,p-1)` or `gcd(D,p+1)` and the
same quadratic on-curve filter; the earlier structured scan found no coverage
or elimination gain and raw sparse equations timed out.

**Proved — isogeny/Lattes fibers are size <=1 on prime-order `E`.** Let
`phi:E->E'` be a nonzero `F_p`-isogeny of degree `d<n`. Since `E(F_p)` has
prime order `n`, `ker(phi) cap E(F_p)` has order dividing `gcd(d,n)=1`, so is
trivial. Thus `phi` is injective on `E(F_p)`; as `#E(F_p)=#E'(F_p)=n`, it is
a bijection. Every rational point of `E'(F_p)` has a unique rational preimage.
Hence Lattes maps `x' o phi` (or `x([k])`) have at most one rational x-orbit in
each rational target fiber regardless of geometric degree `d`; needing `B`
targets makes natural polynomial degree `~2d` per target (`k^2` for `[k]`
on x), strictly worse than random. Precomposing any map with an isogeny just
permutes `E(F_p)` and destroys coordinate sparsity; no split-fiber gain.

**Proved — automorphism quotients are tiny.** On ordinary `E/F_p` (`j != 0,
1728`), `Aut(E)={+-1}`. CM `j=0` has `mu_3` orbits in x (`|Aut_x|=3`) and
`j=1728` has `mu_2` in x; rational quotient fibers have size at most `6`
(points) or `3` x-orbits, and endomorphism logs are known scalar multiples
(`[lambda]P`, GLV). This is the constant-factor CM/GLV family already scanned
(`x^3-c` exact sparse, 3 orbits -> 1 unknown; no exponent change).

**Proved — fiber relation / divisor identity.** Let `f in L(dO)` (only pole at
`O`, e.g. `f = y - m x - c`, or `y`). For a split fiber with distinct rational
points `P_1,...,P_d` (multiplicity 1), the principal divisor
`(f-t) = (P_1)+...+(P_d) - d(O)` gives

```
P_1 + ... + P_d = O  in E(F_p).
```

- If `f in F_p(x)` (even in `y`: `x^D`, Chebyshev, any `R(x)`), the fiber is
  negation-stable and splits as `{P_i,-P_i}` pairs; the identity is trivial
  and yields **no** relation among distinct x-orbit logs.
- If `f` is non-even (e.g. `f=y`, or line `y-mx`), a generic split fiber lies
  in `d` distinct x-orbits (no `+-` pair), and augmentation with signs of
  canonical orbit reps gives a homogeneous relation
  `sum eps_i lambda_i = 0 mod n`. For `k` disjoint split fibers of a fixed
  degree-`d` map, these rows are supported on disjoint variable sets, so have
  rank `r=k= B/d` (`B=kd`); `d=3` is best (`r=B/3`), `d=2` is trivial.
- For `j=0` CM `f=y`, the 3 points are `{P,[lambda]P,[lambda^2]P}` with
  `lambda` known mod `n`; additionally `lambda_{[lambda]P}=lambda*lambda_P`
  gives rank `2` per triple (3 orbits -> 1 unknown), a constant GLV fold.

## 2. Relation algebra / formal identities

In the labeled-construction framework of `FORMAL_RELATION_INDEPENDENCE.md`
(audit-corrected: `a>=2`, `r=2` generic), let `lambda_i=log_G P_i`. A fiber
relation row has the form `(c,0,0)` on unknowns `(lambda_1..lambda_B, alpha)`
with no `Q`-coefficient; it lies in the gauge/label-dependence space `K`, not
in the informative quotient `R/K`. Equivalently for relation collection:

- with homogeneous rows `H` of rank `r`, the unknowns drop from `B+1` to
  `B+1-r`; target rows `sum c_i lambda_i - v alpha = u` needed drop from
  `B+1` (or `B+1` with redundancy) to `~B+1-r`; dense LA drops by
  `((B-r)/B)^2 <= (2/3)^2=4/9`; relation attempts drop by a constant
  `(B+1-r)/(B+1)`. **No exponent changes.** For `x^D` fibers `r=0`; for
  cubic `y` fibers `r=B/3` (generic non-CM), `r=2B/3` (CM `j=0` GLV).
- These rows cannot determine `alpha` by themselves (zero `alpha`/`Q`
  column). Dynamic/target-specific fiber insertion does not fix this: the
  split fiber containing `Q` gives `Q + P_1 + ... + P_{d-1}=O` with fresh
  points `P_i`; each fresh point adds an independent unknown and the rank
  condition `rank([A|b])>rank(A)` fails as in
  `DYNAMIC_FACTOR_BASES_OPTION.md`.
- Additive energy/triple collisions rise sharply for cubic fibers because
  each triple gives `sum eps_i P_i=O`; in the symmetric point set `S={+-P_i}`
  each independent triple contributes 12 ordered zero-sum triples. Toy `T3`
  ratios vs random: cubic `y` fibers `6.9-51x` (e.g. T1009 B=3 36x, B=6
  37x), while pair-sum energy `E` is nearly unchanged (`0.93-1.12x` random,
  because `T3` collisions are a small fraction of pair sums). These are
  structured collisions, not extra target decompositions: actual signed
  `m`-sum coverage is **lower** for cubic fibers.

## 3. Toy measurements (exact, diagnostic; known labels/logs used)

Fixtures verified by direct point count and generator order:
`T101 (p=101,a=59,b=6,n=107,G=(78,4),alpha=37)`,
`T211 (p=211,a=166,b=158,n=227,G=(155,121),alpha=73)`,
`T1009 (p=1009,a=1,b=14,n=1013,G=(0,425),alpha=701)`.
Coverage = fraction of the `(n-1)/2` finite x-orbits reached by exact signed
`m`-sums with repetition; `E=sum_s r(s)^2` over the symmetric `2B` point set;
`T3=#ordered zero-sum triples` in that set. Random controls: 36 seeds (T1009)
or 24 seeds (T101/T211); `interval_0` = first `B` on-curve x-values in
increasing x. `x^D` rows are means over up to 8 single fibers of exact size
`B`; `x^D partial` restricts to fibers with off-curve roots (`D>B`); cubic
`y` rows use `k=B/3` split fibers (8 deterministic combinations). Small-n
saturation and single-interval sampling mean these are diagnostics, not
p-values; no multiple-comparison inference.

Representative table (full table in `split_fiber_fb_output.txt`):

| fixture | B | family | cov m3 | cov m4 | ratio m3/m4 | E/Ernd | T3/T3rnd |
|---|---:|---|---:|---:|---:|---:|---:|
| T1009 | 3 | random | 0.043 | 0.081 | 1.000 / 1.000 | 1.00 | 1.00 |
| T1009 | 3 | interval_0 | 0.043 | 0.083 | 1.010 / 1.028 | 1.00 | 0.00 |
| T1009 | 3 | x^D fiber | 0.043 | 0.080 | 0.999 / 0.991 | 1.00 | 2.25 |
| T1009 | 3 | x^D partial | 0.043 | 0.083 | 1.010 / 1.028 | 1.00 | 0.00 |
| T1009 | 3 | cubic y fiber | 0.035 | 0.057 | 0.804 / 0.701 | 1.00 | 36.00 |
| T1009 | 4 | random | 0.091 | 0.198 | 1.000 / 1.000 | 1.00 | 1.00 |
| T1009 | 4 | interval_0 | 0.095 | 0.209 | 1.042 / 1.059 | 0.99 | 0.00 |
| T1009 | 4 | x^D fiber | 0.089 | 0.195 | 0.977 / 0.986 | 1.02 | 1.50 |
| T1009 | 4 | x^D partial | 0.092 | 0.200 | 1.012 / 1.013 | 1.00 | 0.00 |
| T1009 | 6 | random | 0.257 | 0.605 | 1.000 / 1.000 | 1.00 | 1.00 |
| T1009 | 6 | x^D fiber | 0.263 | 0.632 | 1.023 / 1.045 | 1.00 | 0.00 |
| T1009 | 6 | x^D partial | 0.250 | 0.590 | 0.974 / 0.975 | 1.00 | 3.38 |
| T1009 | 6 | cubic y fiber | 0.215 | 0.445 | 0.836 / 0.736 | 1.01 | 37.12 |
| T101 | 3 | random | 0.373 | 0.605 | 1.000 / 1.000 | 1.00 | 1.00 |
| T101 | 3 | interval_0 | 0.377 | 0.660 | 1.013 / 1.092 | 0.98 | 3.43 |
| T101 | 3 | x^D fiber | 0.377 | 0.613 | 1.013 / 1.014 | 0.98 | 0.43 |
| T101 | 3 | cubic y fiber | 0.325 | 0.507 | 0.873 / 0.839 | 0.99 | 6.86 |
| T101 | 4 | random | 0.670 | 0.932 | 1.000 / 1.000 | 1.00 | 1.00 |
| T101 | 4 | x^D fiber | 0.592 | 0.868 | 0.884 / 0.932 | 1.09 | 6.00 |
| T211 | 3 | random | 0.180 | 0.312 | 1.000 / 1.000 | 1.00 | 1.00 |
| T211 | 3 | x^D fiber | 0.175 | 0.300 | 0.971 / 0.960 | 1.01 | 3.00 |
| T211 | 3 | x^D partial | 0.192 | 0.337 | 1.070 / 1.080 | 0.97 | 3.00 |
| T211 | 3 | cubic y fiber | 0.147 | 0.232 | 0.818 / 0.744 | 1.01 | 51.00 |
| T211 | 4 | random | 0.374 | 0.665 | 1.000 / 1.000 | 1.00 | 1.00 |
| T211 | 4 | x^D fiber | 0.334 | 0.587 | 0.893 / 0.884 | 1.05 | 1.80 |

`x^D` fiber bases are indistinguishable from random (occasionally a little
above/below; no consistent gain over random or interval); partial fibers
(off-curve roots filtered) behave identically to full-split ones at the same
`B`. Cubic `y` fibers lose ~15-30% coverage because of their built-in
collisions. Coverage is always bounded by the trivial cap
`min(1,(2B)^m/n)`; fiber structure does not raise that cap.

**End-to-end toy DLP (B=3, m=3 signed x-orbits)** uses the direct signed
3-sum table; `random`, `interval_0`, `x^D fiber`, and `cubic y fiber` all
recover and verify `alpha` on T101/T211/T1009:
- cubic relation solves with `with_hom` target rows = 3 and rank 4 (full),
  `no_hom` needs 4 target rows; e.g. T101 rank 4/4, alpha=37 verified;
  T211 rank 4/4, alpha=73 verified; T1009 rank 4/4, alpha=701 verified;
- attempts are noisy/small-n: T101 cubic with_hom 7 vs no_hom 8 (random 7);
  T211 cubic with_hom 18 vs no_hom 44 (random 39); T1009 cubic with_hom 85
  vs no_hom 122 (random 88). The fixed rank/row saving is exact; attempt
  changes are not a coverage gain (coverage is lower for cubic).
- homogeneous relation verified against true logs in all three cubic cases
  (`[1,1,-1]`, `[1,1,-1]`, `[1,1,1]` respectively for canonical reps).

**Natural polynomial vs exact `L_S` examples** (Section 4 of output):
- partial single fiber T101 B=3: `D=4`, `x^4-s` 2 terms/deg 4, 1 off-curve
  root, exact `L_S` deg 3 with 4 terms; T211 B=4 `D=5` 1 off-curve,
  `L_S` deg 4 with 5 terms; T1009 B=4 `D=6` 2 off-curve, `L_S` deg 4 with 5
  terms.
- full-split small toy fibers (D=3/4) have `L_S=x^D-s` 2 terms, but this is a
  small-D finite-size gift (`full-split selected 8/8` in some toy rows because
  `D=B` divides `p-1` and `2^{-B}` is not tiny at `B=3,4`); at `D~n^{1/6}`
  full splitting is heuristically absent and selecting one costs `~2^D`.
- cubic `y` single fibers: `Q(g(x))` has `2` terms in `g=x^3+ax+b`, degree
  3, expanded cubic 3-4 terms; two fibers (B=6) have `3` terms in `g` but
  expanded degree-6 polynomial has 6 terms (dense). No low-degree exact sparse
  `L_S` survives for generic `B=3k` except `k=1`.

## 4. Full cost accounting

Let `B=n^beta` x-orbits, arity `m`, per-target decomposition oracle cost
`D_solve=n^delta`, sign-symmetric factor base. For random-like sets (the
empirical status of all tested split-fiber sets),
`p_succ=min(1,Theta((2B)^m/n))`. With `r<=B/3` homogeneous fiber rows
(`r=0` for `x^D`), relation attempts are
`A=Theta((B-r+1)/p_succ)`, relation work `A*D_solve`, dense LA
`Theta((B-r)^2)`, memory `O(B^2)` (pair table/sums) or `O(B^3)` (3+3/2+3
MITM table), preprocessing construction `O(B log p)` field ops for `x^D`
(sample D-th powers, test D roots on E; need `mu_D`) or `O(B)` expected for
cubic split fibers (split probability ~1/6; root/cubic test O(1) each).
`T` is tiny (`O(B/D)` for a single `x^D` fiber or `B/3` cubic heights); no
hidden `p`-size orbit table is needed for random sampling. Total exponent:

```
E = max( beta + delta + max(0, 1 - m*beta),  2*beta ),
```

with constant factors from `r` and `2^m` only.

- **`B=n^{1/3}`, any fixed `m`:** LA term `2*beta=2/3` dominates. Even a free
  oracle (`delta=0`) and `m=3/4` saturated coverage give total `n^{2/3}` (with
  cubic relations LA `(2/3)^2 B^2=4/9 n^{2/3}`), worse than Pollard rho
  `n^{1/2}`. So `B~n^{1/3}` cannot be an `n^{1/3}` route by LA alone.
- **`B=n^{1/6}`, `m=5`:** `p_succ~32 n^{-1/6}`; attempts `~B^2=n^{1/3}`;
  cube-root total requires `delta=0` even with `r=B/3`; realistic 2+3 MITM
  has table `B^2`, per-target `B^3` (`delta=1/2`) -> `n^{5/6}` (or table
  `B^3`, per-target `B^2` -> `n^{2/3}`), worse than rho.
- **`B=n^{1/6}`, `m=6`:** `p_succ~64` (constant); attempts `~B` (`~2B/3`
  cubic); cube-root total with `O(B^2)` preprocessing needs per-target query
  `Q=O(B)=n^{1/6}` (`delta=1/6`, LA `n^{1/3}`). Generic 3+3 MITM has table
  `B^3=n^{1/2}`, per-target `B^3`, giving `B^4=n^{2/3}` (the current frontier
  obstruction); a free oracle would reach `n^{1/3}` with LA `B^2`, but no such
  oracle exists. `m=4` at `beta=1/6` has attempts `~B*n^{1/3}=n^{1/2}`, so
  even `delta=0` passes `n^{1/2}`.
- **Memory/time tradeoff:** dense LA `B^2` at `B=n^{1/6}` is `n^{1/3}` (fits
  the target budget); MITM tables `B^3=n^{1/2}` exceed it. Split-fiber
  defining equations do not compress the `(2B)^m` solution count or provide a
  small witness table; using natural sparse `x^D-s` in a chain solver imports
  twist roots and earlier raw-GB measurements were slower/timeouts, while
  exact `L_S` is dense degree `B`.

**Large-image / coverage tradeoff.** Enlarging the target image `T` raises
`B` and hence the cap `min(1,(2B)^m/n)`, but also LA `B^2` and construction.
At `T=all` split `x^D` fibers, `S` becomes essentially all of `E(F_p)`
(`B~n/2`): coverage is trivially 1, but preprocessing/storage is `O(n)` and
LA `O(n^2)` (`O(n^{3/2})` even sparse), vastly worse than rho; it also gives
no shortcut to `alpha` (the target point itself is already in the factor
base, with unknown log). There is no intermediate image size where the
constant-factor coverage gain outweighs the LA/preprocessing scaling.

**Hidden full-orbit tables / selection.** Choosing `T` after inspecting all
fibers needs enumerating x or all target values: `O(p)=O(n)` work/table,
already disallowed. Sampling random split fibers costs `O(B)`, no hidden
table, and yields typical size `~D/2`. To select a fiber with on-curve
fraction `1/2+alpha` costs heuristic `~exp(2 alpha^2 D)` sampled fibers; for
`D~n^{1/6}` and constant `alpha` this is super-polynomial, and even the
best-of-`M` gain is only `O(sqrt(D log M))` on a `D/2` mean (relative
`O(sqrt(log M/D))`), which cannot change the exponent; a full E-split fiber
costs `~2^D`. Only CM automorphism quotients (`j=0,D=3`, `j=1728,D<=4`) give
guaranteed split fractions at `O(1)` sampling cost, and those are constant
factor GLV folds. Cubic line fibers have constant split density `~1/6`, so
`O(B)` sampling is enough; no hidden table there either.

## 5. Proved vs empirical vs open

**Proved.**
- Fiber size `<=d` (separable degree `d`); for `x^D` with `D|p-1`, exact mean
  on-curve fiber size `D/(p-1)*((n-1)/2-I_0)` and geometric max `D` x-orbits;
  rational root count `<=gcd(D,p-1)` generally.
- Isogeny/Lattes quotient fibers on prime-order `E(F_p)` have at most one
  rational point for `d<n`; automorphism quotient fibers have size `<=6`
  points (ordinary prime field); no medium split-fiber mechanism from group
  homomorphisms or translations.
- Split-fiber divisor identity `sum P_i = O` for non-even `f in L(dO)`; trivial
  for even `f in F_p(x)`; `k` disjoint degree-`d` fibers give rank `k=B/d` (max
  `B/3` for `d=3`) homogeneous gauge rows in `K`, zero informative rank;
  unknowns reduced by constant fraction only; `j=0` GLV gives rank `2B/3`
  constant fold.
- Exact on-curve `L_S` for a partial `x^D` fiber has degree `B` and is dense
  in toy examples; `x^D-s` degree `D` sparsity comes from `D-B` off-curve
  roots; cubic `Q(g(x))` expansions are dense at degree `B=3k`.
- Coverage cap `min(1,(2B)^m/n)`; `B=n^{1/3}` dense LA `B^2=n^{2/3}` lower
  bound independent of fiber structure; cost exponent formula under
  random-like coverage; all homogeneous fiber rows are gauge (formal).
- Natural exhaustive selection costs `O(p)` (enumerating x or all fibers);
  the costs `~exp(2 alpha^2 D)` for an `alpha`-boosted on-curve fraction and
  `~2^D` for a full E-split fiber are large-deviation/binomial heuristics, not
  unconditional lower bounds. Any algorithm that actually builds an
  `Omega(n)`-size table must count that `Omega(n)` work/space.

**Empirical/heuristic (toy only, `p<=1009`, `B<=6`).**
- Binomial-like on-curve counts across `x^D` fibers; full-split fibers rare
  for `D>=6` at p=1009 and absent for `D>=8`; cubic line split density
  `~1/6` (9/50, 21/105, 82/504 = 0.18, 0.20, 0.163).
- Exact toy coverage/energy/T3: `x^D` bases match random/interval controls
  within sample noise; cubic `y` bases have lower coverage (m4 ratios
  0.70-0.84) and much higher `T3` ratios (7-51x) with pair energy ~1x;
  end-to-end DLP verification all fixtures, cubic homogeneous rows reduce
  target rows 4 -> 3 and full rank holds; attempts noisy/small.
- Raw sparse natural equations are worse in Groebner elimination (earlier
  `STRUCTURED_FACTOR_BASE_SCAN_TOY.md`: `x^10-1` 6.095 s vs exact `L_S`
  0.047 s; torus/Lattes timeouts); split-fiber `x^D` is the same mechanism
  (monomial `P^1` power) and not re-benchmarked with SymPy here. The negative
  polynomial/elimination verdict is inherited from that scan plus the degree
  argument here.

**Open / what would refute.**
- Existence of a fully E-split `x^D` fiber (or other non-cyclic high-split
  map) at `D~n^{1/6}` on an ordinary prime-field curve; heuristic density
  `~2^{-D}` says no without exponential search, but no unconditional
  nonexistence proof is given. Even if found, it only makes exact `L_S`
  sparse (2 terms) and does not by itself beat the `B^m` solution-count /
  6SUM barriers.
- Whether the sparse exact `L_S=x^D-s` of a full-split fiber, or the `mu_D`
  root labels, support a sub-`B^3` 6SUM query with `O(B^2)` preprocessing on
  generic `E` (would break the linear-space 6SUM/3SUM-indexing obstruction);
  on non-CM curves `x -> zeta x` is not an E-automorphism, so no group-law
  compatibility is known.
- Whether non-even fiber relations can be combined across overlapping/different
  functions to obtain rank super-constant fraction (beyond `B/3`) or any
  informative (`Q`-coefficient) row. Any such construction would have to
  produce a verified row with `nu_K=1` (or new relation outside gauge) after
  quotienting formal identities, not merely more zero-sum triples.
- Conditional black-box barriers (`6SUM Omega(B^{3-o(1)})` with `o(B^3)`
  preprocessing, 3SUM-indexing) remain conditional; average-case multi-target
  lower bounds are not proved.

**Bottom line.** Split fibers of `f=x^D` and cubic line maps are genuine
algebraic factor-base constructions with large rational fibers and/or exact
divisor identities, but after counting preprocessing, hidden selection,
coverage/collisions, gauge-only relations, dense exact `L_S`, LA/memory and
per-target oracle cost they do not improve the exponent over random/interval
factor bases, cannot reach `n^{1/3}` from `B=n^{1/3}` (LA `n^{2/3}`), and do
not supply the missing per-target decomposition oracle at `B=n^{1/6}`. No
`O(n^{1/3})` claim is made.

## Audit note (`SPLIT_FIBER_FACTOR_BASE_AUDIT.md`)

Negative verdict/proofs/cost hold; rerun170/170 lines exact runtime0.09s; no
O(n^(1/3)) claim/missing B=n^{1/6},m=6 oracle correctly identified.
Corrections:
- Exact coverage cap (2B)^m/((n-1)/2) not (2B)^m/n (factor2 in Theta).
- "Split x^D fibers" ambiguity: all rational D-th-power targets B~n/2; fully
  E-split targets only B~p 2^{-D}.
- Cubic Q(g(x)) product zero x^{3k-1} coeff -> at most3k of3k+1 terms not full
  B+1 density.
- exp(2alpha^2D) only small-alpha approximation to KL rate.
- Theta(B^2) LA model not proved LB; finite-B reduction >4/9.
- Toy DLP artifact: T101 cubic first hit at attempt2 r=0 (R=O) trivial-alpha
  row; dlp_toy accepts full-rank solutions without independent point
  verification.
- Toy tables deterministic non-uniform fibers/unmatched D between x^D fiber and
  x^D partial.
