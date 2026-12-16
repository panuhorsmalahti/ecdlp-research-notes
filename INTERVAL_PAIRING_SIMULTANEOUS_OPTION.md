# Simultaneous involution/translation interval-pairing toy study (Priority 3 follow-up)

**Verdict:** **negative for simultaneous sublinear compression on all tested
public orderings**, closing the audit-identified missing control family for
Priority 3. On `T101`, `T211`, `T1009` we measured maximal monotone-run /
minimal affine-pair counts for the dihedral generators

```text
T_G(P)=P+G,   I_0(P)=-P,   I_G(P)=G-P,   (optionally) I_Q(P)=Q-P
```

under the same seven natural/public orderings as `interval_pairing_toy.py`
(`lex_affine_xy`, `lex_affine_yx`, `lex_projective_xyz`,
`lex_projective_zyx`, `morton_xy`, `slope_external_offcurve`,
`recursive_affine_lines`) plus **twelve public involution-aware folded/combined
orderings** built from `I_0` and `I_G`.

No tested public ordering gives sublinear `r(T_G)`, and no tested ordering
gives sublinear joint interval-pairing complexity:

- natural/public rows: `r(T_G)/n in [0.9813, 1.0000]`,
  `r(I_G)/n in [0.9626, 1.0000]`, `R3/n in [0.9990, 1.0000]`,
  `R4/n = 1.0000`;
- involution-aware public rows (which explicitly fold one involution to
  `r=1`): `r(T_G)/n in [0.8037, 1.0000]`, `r(I_Q)/n in [0.9207, 1.0000]`,
  `R3/n in [0.8037, 1.0000]`, `R4/n in [0.9824, 1.0000]`; every folded row
  has `r(other involution) = r(T_G)` and the surviving `r(T_G)` is still
  `>= 0.8037 n` (linear).

Two genuine but **non-simultaneous** public compressions were found and are
reported explicitly:

1. A public fold construction makes either involution exactly the full
   reversal `i -> n-1-i`, hence `r=1` (one affine pair), but the other
   involution and `T_G` then share identical/reflected breakpoints and stay
   linear (`>= 0.8037 n`).
2. The natural slope-ordering sibling with finite equal-slope ties broken by
   `(y,x)` instead of `(x,y)` makes `I_0` have exactly `r=2` (if the curve has
   no affine point with `x=0`) or `r=3` (if it has two), on all three fixtures,
   while `T_G`, `I_G`, `I_Q` and joint refinement stay near `n`. This is a
   single-involution compression, not a simultaneous one, and does not reverse
   the negative simultaneous verdict.

The scalar-orbit ordering (inadmissible: public `Theta(n)` orbit enumeration
and table, which already gives the DLP lookup) has `(r_T,r_0,r_G,r_Q)=(2,2,2,2)`
and joint `R4=5`. Planted simultaneous interval-exchange controls (conjugation
by an `s`-block affine permutation) have all four run counts `<= 2s` and joint
refinement `O(s)`, validating the simultaneous measurement. Small-n exhaustive
search (`n=5,7`) shows constant simultaneous complexity `(<=2,<=2,<=2)` is
achieved only by affine/scalar orderings (20/20 and 42/42 minimizers).

No `O(n^(1/3))` or ECDLP claim is made. Observed near-`n` scaling on three
finite toy sizes is not an asymptotic proof. The stopping rule criteria 1-3
are triggered; criterion 4 (no method for the marked component weight) is
**not** triggered, because weighted AHT supplies it. All full point tables are
diagnostic only.

Artifacts:

- `interval_pairing_simultaneous_toy.py` — deterministic executable script.
- `interval_pairing_simultaneous_output.txt` — captured ASCII/UTF-8 (no BOM)
  output, 510 lines, including full tables, controls, timings and argv.
- `INTERVAL_PAIRING_SIMULTANEOUS_OPTION.md` — this analysis.

---

## 1. Why simultaneous monotone structure matters

### 1.1 Dihedral structure and the composition bound

Identify finite points with residues via `[j]G`, `j in Z/n`, where `n` is prime.
Then

```text
T_G: j -> j+1,    I_0: j -> -j,    I_G: j -> 1-j,    I_Q: j -> k-j.
```

The involutions satisfy `T_G = I_G o I_0` and `T_G^{-1} = I_0 o I_G`; together
with `I_0` they generate the dihedral group `D_n = <T_G, I_0>` of order `2n`
acting transitively on `E(F_p)`. The union of the two involution matchings
(with fixed-point loops at `O` for `I_0` and at `F_G=G/2` for `I_G`) is an
alternating Hamiltonian path whose traversal applies powers of
`T_G = I_G o I_0`; it is the scalar-orbit path up to reindexing, hence not a
public ordering without orbit enumeration (which is inadmissible).

For a permutation `pi` of positions, define breakpoints
`B(pi) = { i in [0,n-2] : |pi(i+1)-pi(i)| != 1 }` and
`r(pi) = 1 + |B(pi)| = n - A`, where `A = #{i : |pi(i+1)-pi(i)| = 1}`.
As in the original study, `r` equals the minimal number of affine
interval pairs with slope `+/-1`; singletons are orientation 0, and a fixed
point of an involution may lie inside an orientation `-1` run or be a singleton.

**Composition lemma.** For permutations `f,g` of `[0,n-1]` with maximal-run
counts `r_f,r_g`,

```text
r(g o f) <= r_f + r_g - 1.
```

Proof: at a breakpoint `i` of `g o f`, either `i in B(f)` (at most `r_f-1`
positions), or `i notin B(f)`, in which case `f(i),f(i+1)` are adjacent and
the edge joins two positions separated by a breakpoint of `g`; since `f` is
injective, at most `|B(g)| = r_g-1` such `i` occur. Summing gives
`|B(g o f)| <= |B(f)|+|B(g)|`. ∎

Consequences for this family:

- `r(T_G) <= r(I_0) + r(I_G) - 1`. If an ordering gave sublinear run counts for
  both involutions `I_0` and `I_G`, then `T_G` and every fixed-length dihedral
  word would automatically have a succinct interval-pairing representation
  (and the generated pseudogroup could be fed to AHT). Thus simultaneous
  compression of both involutions is a **sufficient, stronger** route to a
  succinct translation pairing.
- Contrapositively, observing `r(T_G) ~ n` forces
  `r(I_0)+r(I_G) >= r(T_G)+1 ~ n`: at least one involution must be linear.
  Both can be linear, or one can be folded to `O(1)` while the other absorbs
  the linear complexity (as measured below).

### 1.2 Folded identities

If `r(I_G)=1`, the induced position permutation of `I_G` is either identity or
the full reversal `R(i)=n-1-i`; nontriviality forces `R`. Since
`T_G = I_G o I_0`, `pi_T = R o pi_0`, so differences change only sign:

```text
r(T_G) = r(I_0)   and   B(T_G) = B(I_0).
```

If instead `r(I_0)=1`, then `I_G = T_G o I_0` gives `pi_G = pi_T o R`, so
`r(I_G)=r(T_G)` but breakpoint sets are reflected:

```text
B(I_G) = { n-2-i : i in B(T_G) }.
```

These identities are asserted for every folded row in the script. They explain
why folding one involution perfectly creates complete shared breakpoints for
that involution and translation, yet still leaves a linear `r` on the other
side.

### 1.3 Joint piecewise-affine / interval-pairing complexity

For maps `M in {T_G, I_G, I_0, I_Q}` under one ordering, let `B_M` be their
breakpoint sets. Define:

- `R3 = 1 + |B(T_G) u B(I_0) u B(I_G)|`, the number of common-refinement
  intervals on which the three dihedral generators are simultaneously affine
  (slope `+/-1`; length-1 cells are singleton intervals);
- `R4 = 1 + |B(T_G) u B(I_0) u B(I_G) u B(I_Q)|` (adds the target
  involution `I_Q`);
- `sum_r = r(T_G)+r(I_0)+r(I_G)+r(I_Q)`, total individual minimal pairs;
- shared-breakpoint counts `|B_a ∩ B_b|` and overlap excess
  `sum_M (r_M-1) - |union B_M| = sum_r - 4 - (R4-1)`.

`R3=4, R4=5` for the scalar control even though each map has `r=2`: common
refinement is not `max_M r_M`; breakpoints must actually coincide. Conversely,
if breakpoints are fully shared (folded rows), `R3` can equal the surviving
linear `r`, but never becomes sublinear in the tests.

### 1.4 DLP reduction and endpoint qualification (audit correction)

Deleting directed edges `O -> G` and `Q -> Q+G` from the `T_G` `n`-cycle leaves
two path components; the component containing `Q` has `k` vertices for
`Q=[k]G`, `1 <= k <= n-1`. The audit-required endpoint qualification is:

- for `2 <= k <= n-2`, the paths are
  `P_Q: G -> 2G -> ... -> Q` (size `k`) and
  `P_O: (k+1)G -> ... -> (n-1)G -> O` (size `n-k`), with the edge entering
  `Q` from `(k-1)G` and the edge entering `O` from `(n-1)G` both remaining;
- at `k=1`, `P_Q` is the singleton `{G}={Q}` and the edge entering `Q` is the
  deleted edge `O -> G` itself;
- at `k=n-1`, `P_O` is the singleton `{O}` and the edge entering `O` is the
  deleted edge `Q -> O`.

The component-size conclusion holds in all cases (`k` and `n-k`). The script
re-validates exact BFS sizes for `k in {1, k_fix, n-1}` on the scalar control
and `lex_affine_xy` for all three fixtures (all PASS). A separate planted
single-cycle control (`n=15`, `r=5`, both cut source vertices strictly interior
to non-singleton runs) exercises the sharp split bound: `pairs_before=5` to
`pairs_after=7=r+2`, with BFS sizes matching `k=3` and `12`.

Downstream, AHT (Agol-Hass-Thurston, arXiv:math/0205057) is a cited oracle not
implemented here; its weighted/component-label variant supplies the marked
component weight, so Priority 3 stopping criterion 4 is **not** triggered.

---

## 2. Toy experiment

### 2.1 Fixtures and checks

Same fixtures as the original study; verified in script: `p,n` prime, nonzero
discriminant, direct Legendre point count `#E(F_p)=n`, orbit injectivity and
`nG=O`, fixture `Q=[k]G`.

| fixture | `p` | `a` | `b` | `n` | `G` | fixture `Q` | `k` | `n^(1/3)` |
|---|---:|---:|---:|---:|---|---|---:|---:|
| T101 | 101 | 59 | 6 | 107 | (78, 4) | (28, 28) | 37 | 4.747 |
| T211 | 211 | 166 | 158 | 227 | (155, 121) | (79, 79) | 73 | 6.100 |
| T1009 | 1009 | 1 | 14 | 1013 | (0, 425) | (779, 357) | 701 | 10.043 |

External off-curve point `R0=(0,0)` for all three; recursive-line depths
`ceil(log2 n)=7,8,10`; primary slope finite tie classes with size `>=2`:
`20, 40, 162`. All sorted point tables/ranks are materialized **diagnostic
only** and are not admissible public index structures.

### 2.2 Ordering definitions and explicit tie-breaks

Baseline (identical to `interval_pairing_toy.py`):

- `lex_affine_xy`: `O -> (1,0,0)` last; finite `(x,y) -> (0,x,y)`.
- `lex_affine_yx`: `O -> (1,0,0)` last; finite `-> (0,y,x)`.
- `lex_projective_xyz`: finite homogeneous `(x,y,1)`, `O -> (0,1,0)`; plain
  lexicographic tuple (so `O` is not last).
- `lex_projective_zyx`: finite key `(1,y,x)`, `O -> (0,1,0)` (`O` first).
- `morton_xy`: `B=(p-1).bit_length()`, MSB-first interleave of `x` then `y`
  bits; key `(0,interleave)`, `O -> (1,0)` last.
- `slope_external_offcurve`: `R0=(0,0)` finite `x!=0` key
  `(0,0,s,x,y)` with `s=(y-v)/(x-u) mod p`; vertical `x=0` key
  `(0,1,0,y,x)`; `O -> (1,0,0,0,0)` last. **Finite equal-slope ties are broken
  by `(x,y)`; vertical ties by `(y,x)`.**
- `recursive_affine_lines`: `depth=ceil(log2 n)` lines
  `y - m_j x - c_j=0 mod p` with
  `m_j=(1000003+9176j+37j^2) mod p`,
  `c_j=(2000003+7919j+101j^3) mod p` (if both 0 set `c=1`); bit 0 iff residue
  `<= (p-1)//2`; key `(0,code,x,y)`; `O -> (1,0,0,0)` last; ties within a cell
  by `(x,y)`.
- `slope_external_offcurve_yx_tie` (diagnostic sibling): same keys except
  finite equal-slope ties use `(y,x)` (vertical still `(y,x)`, `O` last). The
  primary slope ordering remains the `(x,y)`-tie version above.

Public involution-aware orderings (12; keys use only point coordinates and the
group law, no DLP; only the diagnostic materialization uses scalar labels):

- Internal canonical point order `pt_lex(P)=(-1,-1)` for `O`, else `(x,y)`.
- Fold construction for involution `I_R(P)=R-P` with unique fixed point
  `F_R=[(n+1)/2 * R]G`: choose one canonical representative per 2-element orbit
  `{P,I_R(P)}` by `pt_lex` minimum; sort pairs by `(pair key,
  pt_lex(rep))`; output
  `P_1,...,P_m, F_R, I_R(P_m),...,I_R(P_1)`. Induced `I_R` is exactly
  `i -> n-1-i` (`r=1`).
- `sim_fold_neg_x`, `sim_fold_neg_y2`: fold `I_0`; pair key `x` or `y^2 mod p`.
- `sim_fold_neg_by_IGxmin`, `sim_fold_neg_by_IGxsum`: fold `I_0`; neg-pair
  order key is `min(x(P),x(G-P))` or `(x(P)+x(G-P)) mod p` evaluated at the
  canonical neg representative.
- `sim_fold_IG_xmin`, `_xmax`, `_xsum`, `_xprod`, `_slope`, `_ysum`: fold
  `I_G`; symmetric pair key on `{P,G-P}`:
  `min/max(x1,x2)`, `(x1+x2) mod p`, `(x1 x2) mod p`,
  `(y1-y2)/(x1-x2) mod p` (chord slope; well-defined since `G!=O`),
  `(y1+y2) mod p`; the unique pair containing `O` (`{O,G}`) uses sentinel
  `(1,0)` sorted after finite pairs; ties by `pt_lex(rep)`.
- `sim_both_xsum_x`, `sim_both_lexmin_x`: direct combined-key orders sorted by
  `(h_G(P), pt_lex(P))` with `h_G` = `xsum` or `min(pt_lex(P),pt_lex(G-P))`.

Generator-shift controls fix the ordering and evaluate `T_{dG}` and
`I_{dG}(P)=dG-P` for `d=2,5`, plus `I_0` and fixture `I_Q`.

### 2.3 Random, planted, and exhaustive controls

- `SEED=20261215`; 40 trials per type per fixture with independent seeded
  streams: uniform random permutation; uniform random `n`-cycle; uniform
  random involution with one fixed point; **random-order dihedral control**
  (conjugate the fixed `Z/n` dihedral action by a uniform random ordering and
  measure `r(T_G),r(I_0),r(I_G),r(I_Q),R4`).
- Planted simultaneous interval exchange: seeded random `r_target`-block
  affine permutation `sigma` (slope `+/-1`, arbitrary block order), retried
  until measured `r(sigma)=r_target`; conjugate dihedral action
  `pi_M = sigma^{-1} o M o sigma` on `n=107`, `q=37`, targets
  `2,3,4,5,6,8,12,16`. `pi_T` is always a single `n`-cycle; composition gives
  `r(pi_M) <= 2 r(sigma)` (checked). Ordering is arbitrary/inadmissible.
- Abstract exhaustive search over all orderings of `Z/n` for `n=5,7`.
- Reversal control: reversing an ordering preserves all run counts
  (conjugation by full reversal preserves adjacency), checked on four orders.
- Exact endpoint BFS and `r+2` split-bound controls described in Section 1.4.

### 2.4 Random control means (40 trials)

| fixture | random perm `r` | random `n`-cycle `r` | random 1-fp involution `r` | dihedral `r(T_G)` | dihedral `r(I_0)` | dihedral `r(I_G)` | dihedral `r(I_Q)` | dihedral `R4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 104.950 +/-1.284 | 105.600 +/-1.300 | 103.550 +/-2.664 | 105.425 +/-1.138 | 104.400 +/-1.947 | 103.875 +/-2.182 | 103.375 +/-2.266 | 107.000 +/-0 |
| T211 | 224.925 +/-1.523 | 225.350 +/-1.014 | 223.475 +/-1.923 | 225.200 +/-1.308 | 224.275 +/-2.540 | 224.325 +/-2.328 | 223.950 +/-2.397 | 227.000 +/-0 |
| T1009 | 1011.350 +/-0.823 | 1010.850 +/-1.526 | 1010.050 +/-2.061 | 1010.925 +/-1.253 | 1010.200 +/-1.900 | 1010.575 +/-1.829 | 1009.750 +/-2.477 | 1013.000 +/-0 |

`E[r]=n-2+2/n` for random permutations (`105.019, 225.009, 1011.002`). Natural
`r(T_G)` and `r(I_G)` lie within a few random-order-dihedral sd (`max |z_T| =
1.68`, `max |z_IG| = 1.43` for natural rows). `r(I_0)` in natural primary
orderings is strongly below the random-involution baseline because
`x(P)=x(-P)` pairs adjacent under x/lex/Morton/slope orderings, but it is still
linear (`0.2843n` to `0.9408n`). Random-order dihedral `R4=n` in all trials
(union of four near-complete breakpoint sets).

---

## 3. Full diagnostic tables (shift `G`)

Columns: run/pair counts `rT,rI0,rIG,rIQ`; joint refinements `R3,R4`;
`sum_r=rT+rI0+rIG+rIQ`; shared breakpoints `T&I0`, `T&IG`; composition slack
`rI0+rIG-1-rT`; z-scores vs random-order dihedral control. Full 17-column
output (with `R4/n`, `ovlp`, `0&G`, `zI0`) is in the captured `.txt`.

### 3.1 T101 (`n=107`)

Natural/public:

| ordering | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | T&I0 | T&IG | slack | zT | zIG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lex_affine_xy | 107 | 54 | 105 | 107 | 107 | 107 | 373 | 53 | 104 | 51 | 1.38 | 0.52 |
| lex_affine_yx | 107 | 34 | 106 | 106 | 107 | 107 | 353 | 33 | 105 | 32 | 1.38 | 0.97 |
| lex_projective_xyz | 107 | 54 | 105 | 107 | 107 | 107 | 373 | 53 | 104 | 51 | 1.38 | 0.52 |
| lex_projective_zyx | 107 | 34 | 106 | 106 | 107 | 107 | 353 | 33 | 105 | 32 | 1.38 | 0.97 |
| morton_xy | 105 | 63 | 103 | 106 | 107 | 107 | 377 | 61 | 100 | 60 | -0.37 | -0.40 |
| slope_external_offcurve | 106 | 36 | 104 | 103 | 107 | 107 | 349 | 35 | 102 | 33 | 0.51 | 0.06 |
| recursive_affine_lines | 105 | 98 | 107 | 105 | 107 | 107 | 415 | 95 | 104 | 99 | -0.37 | 1.43 |

Simultaneous involution public orderings:

| ordering | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | T&I0 | T&IG | slack | zT | zIG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| sim_fold_neg_x | 103 | 1 | 103 | 107 | 107 | 107 | 314 | 0 | 98 | 0 | -2.13 | -0.40 |
| sim_fold_neg_y2 | 106 | 1 | 106 | 105 | 107 | 107 | 318 | 0 | 104 | 0 | 0.51 | 0.97 |
| sim_fold_neg_by_IGxmin | 88 | 1 | 88 | 99 | 105 | 107 | 276 | 0 | 70 | 0 | -15.32 | -7.28 |
| sim_fold_neg_by_IGxsum | 97 | 1 | 97 | 101 | 107 | 107 | 296 | 0 | 86 | 0 | -7.41 | -3.15 |
| sim_fold_IG_xmin | 90 | 90 | 1 | 107 | 90 | 107 | 288 | 89 | 0 | 0 | -13.56 | -47.16 |
| sim_fold_IG_xmax | 86 | 86 | 1 | 105 | 86 | 107 | 278 | 85 | 0 | 0 | -17.07 | -47.16 |
| sim_fold_IG_xsum | 104 | 104 | 1 | 106 | 104 | 107 | 315 | 103 | 0 | 0 | -1.25 | -47.16 |
| sim_fold_IG_xprod | 96 | 96 | 1 | 102 | 96 | 107 | 295 | 95 | 0 | 0 | -8.28 | -47.16 |
| sim_fold_IG_slope | 103 | 103 | 1 | 104 | 103 | 107 | 311 | 102 | 0 | 0 | -2.13 | -47.16 |
| sim_fold_IG_ysum | 104 | 104 | 1 | 107 | 104 | 107 | 316 | 103 | 0 | 0 | -1.25 | -47.16 |
| sim_both_xsum_x | 107 | 105 | 45 | 99 | 107 | 107 | 356 | 104 | 44 | 42 | 1.38 | -26.99 |
| sim_both_lexmin_x | 105 | 104 | 54 | 99 | 107 | 107 | 362 | 102 | 51 | 52 | -0.37 | -22.86 |

Alt slope tie sibling: `slope_external_offcurve_yx_tie`: `rT=106, rI0=3,
rIG=106, rIQ=102, R3=107, R4=107`; `V=2` (`x=0` points), so `I_0` has three
runs: nonvertical reversal, vertical reversal, singleton `O`.

Scalar positive control: `rT=rI0=rIG=rIQ=2`, `R3=4, R4=5`, `sum_r=8`,
`slack=1`; T_G pairs `[0,105]->[1,106](+); [106,106]->[0,0](+)`.

### 3.2 T211 (`n=227`)

Natural/public:

| ordering | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | T&I0 | T&IG | slack | zT | zIG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lex_affine_xy | 226 | 114 | 227 | 221 | 227 | 227 | 788 | 112 | 225 | 114 | 0.61 | 1.15 |
| lex_affine_yx | 224 | 70 | 224 | 224 | 227 | 227 | 742 | 69 | 220 | 69 | -0.92 | -0.14 |
| lex_projective_xyz | 226 | 114 | 227 | 221 | 227 | 227 | 788 | 112 | 225 | 114 | 0.61 | 1.15 |
| lex_projective_zyx | 224 | 70 | 224 | 224 | 227 | 227 | 742 | 69 | 220 | 69 | -0.92 | -0.14 |
| morton_xy | 227 | 139 | 227 | 222 | 227 | 227 | 815 | 138 | 226 | 138 | 1.38 | 1.15 |
| slope_external_offcurve | 223 | 72 | 223 | 224 | 227 | 227 | 742 | 70 | 218 | 71 | -1.68 | -0.57 |
| recursive_affine_lines | 225 | 204 | 226 | 226 | 227 | 227 | 881 | 201 | 223 | 204 | -0.15 | 0.72 |

Simultaneous involution public orderings:

| ordering | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | T&I0 | T&IG | slack | zT | zIG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| sim_fold_neg_x | 225 | 1 | 225 | 225 | 227 | 227 | 676 | 0 | 222 | 0 | -0.15 | 0.29 |
| sim_fold_neg_y2 | 226 | 1 | 226 | 226 | 227 | 227 | 679 | 0 | 224 | 0 | 0.61 | 0.72 |
| sim_fold_neg_by_IGxmin | 201 | 1 | 201 | 223 | 227 | 227 | 626 | 0 | 174 | 0 | -18.51 | -10.02 |
| sim_fold_neg_by_IGxsum | 199 | 1 | 199 | 226 | 227 | 227 | 625 | 0 | 170 | 0 | -20.04 | -10.88 |
| sim_fold_IG_xmin | 187 | 187 | 1 | 217 | 187 | 223 | 592 | 186 | 0 | 0 | -29.21 | -95.93 |
| sim_fold_IG_xmax | 183 | 183 | 1 | 225 | 183 | 226 | 592 | 182 | 0 | 0 | -32.27 | -95.93 |
| sim_fold_IG_xsum | 221 | 221 | 1 | 226 | 221 | 227 | 669 | 220 | 0 | 0 | -3.21 | -95.93 |
| sim_fold_IG_xprod | 224 | 224 | 1 | 225 | 224 | 227 | 674 | 223 | 0 | 0 | -0.92 | -95.93 |
| sim_fold_IG_slope | 223 | 223 | 1 | 223 | 223 | 227 | 670 | 222 | 0 | 0 | -1.68 | -95.93 |
| sim_fold_IG_ysum | 225 | 225 | 1 | 226 | 225 | 227 | 677 | 224 | 0 | 0 | -0.15 | -95.93 |
| sim_both_xsum_x | 226 | 227 | 95 | 227 | 227 | 227 | 775 | 225 | 93 | 95 | 0.61 | -55.55 |
| sim_both_lexmin_x | 227 | 227 | 114 | 209 | 227 | 227 | 777 | 226 | 113 | 113 | 1.38 | -47.39 |

Alt slope sibling: `slope_external_offcurve_yx_tie`: `rT=221, rI0=2,
rIG=221, rIQ=224, R3=227, R4=227`; `V=0`, so `I_0` has two runs (full reversal
of `[0,n-2]`, singleton `O`).

Scalar control: `rT=rI0=rIG=rIQ=2`, `R3=4, R4=5`; T_G pairs analogous.

### 3.3 T1009 (`n=1013`)

Natural/public:

| ordering | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | T&I0 | T&IG | slack | zT | zIG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lex_affine_xy | 1011 | 507 | 1011 | 1011 | 1012 | 1013 | 3540 | 505 | 1009 | 506 | 0.06 | 0.23 |
| lex_affine_yx | 1010 | 291 | 1010 | 1011 | 1013 | 1013 | 3322 | 289 | 1006 | 290 | -0.74 | -0.31 |
| lex_projective_xyz | 1011 | 507 | 1010 | 1011 | 1012 | 1013 | 3539 | 505 | 1008 | 505 | 0.06 | -0.31 |
| lex_projective_zyx | 1010 | 291 | 1010 | 1011 | 1013 | 1013 | 3322 | 289 | 1006 | 290 | -0.74 | -0.31 |
| morton_xy | 1010 | 697 | 1009 | 1011 | 1013 | 1013 | 3727 | 693 | 1005 | 695 | -0.74 | -0.86 |
| slope_external_offcurve | 1011 | 288 | 1011 | 1012 | 1013 | 1013 | 3322 | 286 | 1008 | 287 | 0.06 | 0.23 |
| recursive_affine_lines | 1013 | 953 | 1010 | 1009 | 1013 | 1013 | 3985 | 952 | 1009 | 949 | 1.66 | -0.31 |

Simultaneous involution public orderings:

| ordering | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | T&I0 | T&IG | slack | zT | zIG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| sim_fold_neg_x | 1011 | 1 | 1011 | 1013 | 1013 | 1013 | 3036 | 0 | 1008 | 0 | 0.06 | 0.23 |
| sim_fold_neg_y2 | 1010 | 1 | 1010 | 1011 | 1013 | 1013 | 3032 | 0 | 1006 | 0 | -0.74 | -0.31 |
| sim_fold_neg_by_IGxmin | 905 | 1 | 905 | 993 | 1013 | 1013 | 2804 | 0 | 796 | 0 | -84.55 | -57.73 |
| sim_fold_neg_by_IGxsum | 886 | 1 | 886 | 1010 | 1013 | 1013 | 2783 | 0 | 758 | 0 | -99.72 | -68.12 |
| sim_fold_IG_xmin | 846 | 846 | 1 | 1011 | 846 | 1013 | 2704 | 845 | 0 | 0 | -131.65 | -552.05 |
| sim_fold_IG_xmax | 846 | 846 | 1 | 1009 | 846 | 1012 | 2702 | 845 | 0 | 0 | -131.65 | -552.05 |
| sim_fold_IG_xsum | 1011 | 1011 | 1 | 1006 | 1011 | 1013 | 3029 | 1010 | 0 | 0 | 0.06 | -552.05 |
| sim_fold_IG_xprod | 1012 | 1012 | 1 | 1009 | 1012 | 1013 | 3034 | 1011 | 0 | 0 | 0.86 | -552.05 |
| sim_fold_IG_slope | 1012 | 1012 | 1 | 1010 | 1012 | 1013 | 3035 | 1011 | 0 | 0 | 0.86 | -552.05 |
| sim_fold_IG_ysum | 1006 | 1006 | 1 | 1012 | 1006 | 1013 | 3025 | 1005 | 0 | 0 | -3.93 | -552.05 |
| sim_both_xsum_x | 1012 | 1011 | 420 | 1009 | 1013 | 1013 | 3452 | 1010 | 418 | 418 | 0.86 | -322.94 |
| sim_both_lexmin_x | 1013 | 1013 | 507 | 993 | 1013 | 1013 | 3526 | 1012 | 506 | 506 | 1.66 | -275.36 |

Alt slope sibling: `slope_external_offcurve_yx_tie`: `rT=1008, rI0=3,
rIG=1008, rIQ=1012, R3=1013, R4=1013`; `V=2`, three runs as above.

Scalar control: `rT=rI0=rIG=rIQ=2`, `R3=4, R4=5`.

### 3.4 Natural slope tie-break structure / surprise

For `slope_external_offcurve_yx_tie`, finite points are ordered by
`(s=y/x mod p, y, x)` (with `s` numeric representative in `{1,...,p-1}`),
vertical `x=0` points follow sorted by `(y,x)`, and `O` is last. Because
`R0=(0,0)` has `v=0`:

- `-P=(x,-y)` has slope `-s = p-s` and `y'=p-y`. For odd prime order `n`,
  `s=0` (`y=0`) has no affine point (no rational 2-torsion). Lines
  `y=sx` and `y=-sx` have the same point count (line equation depends on
  `s^2`), and the `y`-values on line `-s` are the negatives of those on `s`.
  Therefore slope blocks are mapped in reverse block order and each block's
  `y` order is reversed: the entire nonvertical prefix maps as a single full
  reversal.
- The vertical block `x=0` (size `V`, with `V=0` or `2`) maps to itself with
  `y -> -y`, a reversal of that block.
- `O` is a fixed singleton at the last position.

Hence `r(I_0)=2` if `V=0` and `r(I_0)=3` if `V>0`; measured `V=2` for
T101/T1009 (`r=3`) and `V=0` for T211 (`r=2`). This is why the primary
`(x,y)` tie-break (which does not reverse the block's internal order) gives
`r(I_0)=36/72/288` while the `(y,x)` tie gives `3/2/3`, and why `r(T_G)`
changes slightly (`T211 223->221`, `T1009 1011->1008`, matching the audit's
sensitivity values). It does **not** create simultaneous compression:
`r(T_G), r(I_G), r(I_Q)` stay near `n` and `R3=R4=n` on all three fixtures.
It does show that a public natural ordering can make one involution `O(1)`
without folding or orbit enumeration, so any claim about involution run counts
must specify tie-breaks.

### 3.5 Generator-shift controls (`2G`, `5G`)

Full shift tables are in the output file. Summary: across all 21 tested
orderings (including scalar and alt-slope) on all three fixtures, `T_{2G}` and
`T_{5G}` never become low-run for any non-scalar ordering; natural/public rows
give `r(T_{dG})/n >= 0.9533` for `d in {1,2,5}` (not unchanged: e.g., T101
`lex_affine_yx` has `102/107` at `5G`; T211 Morton `2G` is `220/227=0.969`,
reproducing the audit's `-3.9 sd` sample fluctuation; still linear). Folded
`I_0` rows keep `r(I_0)=1` and `r(T_{dG})=r(I_{dG})` for every shift because
the folded involution `I_0` does not depend on `G`; folded `I_G` rows no
longer have `r(T_{dG})=r(I_{dG})` for `d != 1`, since the ordering was folded
only for `G` (e.g., T101 `sim_fold_IG_xmin`: `rT(G)=90`, `rT(2G)=103`,
`rT(5G)=107`, `rI(2G)=90`, `rI(5G)=98`). Scalar control remains `r=2` for all
shifts. No shift creates sublinear simultaneous structure.

### 3.6 Planted simultaneous interval-exchange controls (`n=107`)

`sigma` retried to exact `r(sigma)=r_target`; columns `r_sig`, run counts,
`R3,R4`, `sum_r`, bound `2*r_sig`:

| r_target | attempts | r_sig | rT | rI0 | rIG | rIQ | R3 | R4 | sum_r | bound 2*r_sig |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 2 | 2 | 2 | 2 | 2 | 4 | 5 | 8 | 4 |
| 3 | 2 | 3 | 6 | 6 | 6 | 6 | 12 | 15 | 24 | 6 |
| 4 | 1 | 4 | 8 | 8 | 8 | 6 | 16 | 18 | 30 | 8 |
| 5 | 1 | 5 | 8 | 10 | 10 | 10 | 18 | 23 | 38 | 10 |
| 6 | 1 | 6 | 11 | 10 | 12 | 12 | 20 | 26 | 45 | 12 |
| 8 | 2 | 8 | 16 | 16 | 16 | 16 | 32 | 37 | 64 | 16 |
| 12 | 1 | 12 | 23 | 22 | 23 | 22 | 42 | 49 | 90 | 24 |
| 16 | 3 | 16 | 31 | 28 | 30 | 30 | 54 | 64 | 119 | 32 |

All four maps satisfy `r <= 2*r_sig`; `R3,R4` grow roughly linearly with
`r_sig`. This validates the simultaneous run/joint measurement and shows that
genuinely low simultaneous complexity is achievable by an arbitrary (scalar
label-dependent, inadmissible) ordering, in contrast to all tested public ones.
At `r_target=2`, the planted control coincides in run counts with the scalar
ordering (`r=(2,2,2,2), R3=4, R4=5` for the first trial).

### 3.7 Abstract exhaustive search `n=5,7` (diagnostic only)

- `n=5`: minimum over all `120` orderings of `max(rI0,rIG,rT)` is `2`; `20`
  minimizers, `20` affine (`a_i=(u i+v) mod n`); minimum `rI0+rIG` all = `3`,
  non-affine = `4`; example non-affine `(0,2,3,4,1)` gives
  `(rI0,rIG,rT)=(3,1,3)`.
- `n=7`: minimum max = `2`; `42` minimizers, `42` affine; min `rI0+rIG` all =
  `3`, non-affine = `4`; example `(0,2,3,4,5,6,1)` gives `(3,1,3)`.

Within these tiny groups, simultaneous constant complexity `(2,2,2)` occurs
only for affine/scalar orderings; non-affine folded orderings can achieve
`(3,1,3)` or `(1,3,3)`. This is a finite diagnostic, not a theorem for general
`n`.

---

## 4. Cost accounting, stopping rule, and audit corrections

Let `q_rank` be the per-query cost of rank/select for the chosen ordering,
`C_order` the cost to specify the ordering and build rank/select structures
(once per curve/ordering if reusable), and `C_runs` the cost to discover the
`r` pairs. For a target `Q`:

```text
T = C_order + C_runs + O(q_rank) + P(s', b) + O~(1) + O(log n) verify,
M = M_order + O(r b) + M_AHT(s', b),
```

where `b=ceil(log2 n)`, `s' <= r_T + 2` is the post-deletion pair count, and
`P(s',b) <= P(r_T+2,b)` is the cited weighted-AHT oracle. If
`P(r,b)=O~(r^c)`, then `r_T <= n^{1/(3c)+o(1)}` is necessary; with `c>=1`
this requires `r_T <= n^{1/3+o(1)}`. The four special ranks
(`O,Q,G,Q+G`) cost `4 q_rank`, not `O(1)` unless rank/select is available.

**Application to the toys:** for all tested public orderings, observed
`r_T >= 0.8037 n` (T101 86/107; T211 183/227; T1009 846/1013), far above
`n^{1/3}` (`4.75, 6.10, 10.04`). `R3,R4` are also linear (`>=0.8037n` and
`>=0.9824n`). In addition no admissible exact polylog rank/select was supplied
for these orderings; the script's sorted tables are `Theta(n)` diagnostics.
Folded orderings' keys are `O(1)` group/field operations per point plus a full
diagnostic `O(n log n)` sort; scalar orbit control is inadmissible because
public `Theta(n)` orbit enumeration/table already gives `rank(Q)=k` (a DLP
lookup). Letting `b=ceil(log2 n)`, the target budget `n^{1/3+o(1)}` fails at
the `Omega(r)` input-reading step alone for the observed `r`.

**Stopping rule:** criteria 1-3 of Priority 3 trigger (observed near-`n`
runs/random-control scaling; no admissible sublinear/polylog rank/select;
pairing description from a natural ordering would require full sorted table/
`O(n)` orbit data). Criterion 4 is **not** triggered (weighted AHT supplies
the marked component weight). The earlier wording "fail all four criteria" is
not used. No `O(n^(1/3))` or ECDLP claim is made.

**Audit corrections explicitly addressed:**

1. **Endpoint qualification `k=1,n-1`:** stated and proved in Section 1.4
   (singleton paths at endpoints; remaining-edge sentence restricted to
   `2<=k<=n-2`); exact BFS checks include `k=1,n-1` for all fixtures.
2. **Missing involution family:** full simultaneous family now tested,
   including the seven baseline natural/public orderings and twelve public
   involution-aware orderings, with composition/joint diagnostics and controls.
3. **Sort timing:** script prints correctly labelled `diag_build_sort_ms`
   (key evaluation + sort of full point list) and `measure_all_shifts_ms`
   separately per fixture/order; no column is mislabeled as `sort_ms`.
4. **Tie-breaks documented:** slope finite ties `(x,y)`, vertical `(y,x)`,
   `O` last; recursive line formulas/depth/bits/`O` last; Morton width/MSB;
   projective `O` keys; all fold representative/pair-key/sentinel/combined
   tie-breaks. Alternate slope `(y,x)` sensitivity shown separately.
5. **Criterion 4 / overclaim:** explicitly not triggered; weighted AHT cited;
   no "fail all four"; `r=Theta(n)` is described as observed near-`n` finite
   scaling, not a proof. Shifted `r` values are reported, not called unchanged.
   Scalar control wording corrected to public `Theta(n)` orbit enumeration/table
   (no secret scalar). `r+2` split bound exercised by a planted control.
6. **Full tables diagnostic only:** all point tables/ranks in the script are
   explicitly inadmissible diagnostics; no sublinear rank/select claim.
7. **Encoding/output:** captured via `cmd /c python
   interval_pairing_simultaneous_toy.py > interval_pairing_simultaneous_output.txt`
   producing ASCII/UTF-8 without BOM; header records actual `sys.argv`, cwd,
   Python/platform, and script footer records runtime.

**Caveats.** Finite-toy diagnostic on three small prime-field curves and the
listed orderings; not a proof that no public ordering (or succinct symbolic
pairing description) exists. `r=Theta(n)` is observed scaling, not an
asymptotic theorem. Tie-breaks matter (the alt-slope I0 effect shows this) and
were fixed and documented. The planted and scalar controls are intentionally
inadmissible (they use scalar labels/orbit); they validate measurement and
reduction only. AHT is not executed; BFS uses small-`n` expansion. No
`O(n^(1/3))`/ECDLP claim; stopping rule criteria 1-3 triggered.

---

## 5. Reproducibility

From `workspace`:

```text
cmd /c python interval_pairing_simultaneous_toy.py > interval_pairing_simultaneous_output.txt
```

Deterministic script with `SEED=20261215`, fixtures/orderings/controls as
above; all assertions passed. Captured output: 510 lines, 40,810 bytes, ASCII
(no BOM), produced via `cmd.exe`; internal runtime footer `0.872 s`, external
wall-clock about `1.04 s` (well under 2 minutes). Output header records
`Actual argv: ['interval_pairing_simultaneous_toy.py']; cwd: workspace`,
Python `3.13.14`, platform Windows-11-10.0.26300-SP0. Only timing columns and
performance metadata vary on rerun; counts/controls are deterministic.

## Audit note (`INTERVAL_PAIRING_SIMULTANEOUS_AUDIT.md`, negative/stopped stands)

Verified math: r=1+|B|=n-A, minimal affine-pair count, composition lemma, fold
identities (B(T)=B(I0) when IG folded; reflected B(IG) when I0 folded), endpoint
k=1,n-1 deletion, planted<=2r_sig, joint R3/R4/overlap formulas, scalar control
(2,2,2,2),R3=4,R4=5, alt-(y,x) single-involution compression. All57 option
rows match output; reruns510 lines zero normalized content differences (runtimes
.848/.919s internal vs ~1.14-1.18s external); independently re-enumerated n5/7
20/20 and42/42 affine minimizers, min-pair3 vs non-affine4, (3,1,3)/(1,3,3);
r+2 cycle5->7, BFS3/12, shifts/planted/40 random controls/scalar verified.
Corrections:
1. Script/output narrative falsely says folded rows have T&IG=r_other-1 and
   R3=r_other; only IG-folded rows. All12 I0-folded rows violate (T101
   sim_fold_neg_by_IGxmin r_other88,T&IG70,R3 105; neg_by_IGxsum r_other97,
   R3 107). Option line157 scope fully shared accordingly.
2. Option Sec2.2 documents sim_both_lexmin_x as min(pt_lex(P),pt_lex(G-P)),
   but code uses pair_key_IG sentinel(1,0) for {O,G}, sorting O,G last not first;
   sentinel also undocumented for sim_both_xsum_x and {G,-G} in neg-fold
   by_IG* when canonical neg rep is G (T101/T1009).
3. Minor: folded IG rows no longer have r(T_dG)=r(I_dG) for d!=1 not universal
   (coincidental equalities e.g. T211 sim_fold_IG_slope both shifts); >=.9533
   applies only7 natural rows; sim rows reach91/107=.8505 at2G, still linear.
Scope: missing control addressed by12 public involution-aware orderings+joint/
controls, finite constructed family not classification; verdict stands for all
tested admissible orderings (min r(T_G)/n=.8037,R3/n=.8037,R4/n=.9824); scalar/
planted inadmissible; stopping1-3 triggered,4 not. No O(n^(1/3))/ECDLP claim.
