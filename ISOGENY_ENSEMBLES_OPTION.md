# Isogenous curve ensembles option — can an isogenous model have unusually favorable decomposition/Semaev complexity?

**Artifacts:** `ISOGENY_ENSEMBLES_TOY.py`, `ISOGENY_ENSEMBLES_OUTPUT.txt` (clean run ~35.6 s; no existing files modified). Exact tiny toys only; no cryptographic-scale claim.

## Bottom line

**No non-constant exponent improvement is obtained by searching the F_p-isogeny ensemble.** An F_p-isogeny ensemble has the same trace `t`, same prime group order `n`, same Frobenius characteristic polynomial, same embedding degree `k = ord_n(p)`, same endomorphism *algebra* `End^0(E)=Q(pi)`, and (for prime `n`) a group isomorphism on `E(F_p)[n]`. What can change across models is only the `j`-invariant/Weierstrass coefficients, the position in the endomorphism-order volcano (same CM field), the rational small-degree isogeny graph, the subset `X_E ⊂ F_p` of x-coordinates of rational points, and coordinate-dependent sparsity of Semaev polynomials.

Concretely:

* Generic models in one ordinary prime-order class all have `S_3` support 13 and exact `S_4` support 435–439 with total degree 12 (occasional mod-`p` coefficient cancellations remove a few terms); special `j=0` has `S_3`/`S_4` support 9/191 with the **same** total degree 12. This is at most a small constant-factor sparsity gain, not an elimination-degree/solution-count gain, and `j=0` is reachable by isogeny only when `Q(sqrt(t^2-4p))=Q(sqrt(-3))` (CM class).
* An F_p-isogeny `phi: E -> E'` (degree `ell`, `ell != n`) is a group isomorphism on prime-order `E(F_p)` and a bijection of x-orbit sets `X_E -> X_{E'}`. For any factor base `S'` on `E'`, pulling back `S = phi^{-1}(S')` gives an **exact bijection of signed `m`-sum representations** `Q' = ±P'_1 ± ... ± P'_m` ↔ `Q = ±P_1 ± ... ± P_m`. Thus transported decomposition/coverage/elimination structure is isogeny-invariant; only a *new non-transported* factor base chosen on the new model could differ, and statistically it is generic.
* The full F_p-isomorphism class has size `H = sum_{f'|f} h(f'^2 D_K) = O(sqrt(p) log p) = n^{1/2+o(1)}` (typical; upper bound). Enumerating it costs at least `Omega(H) = n^{1/2+o(1)}` model inspections/objects, already worse than Pollard rho and far above `n^{1/3}`. Best-of-`H` extreme-value fluctuations in decomposition probability are only `O(sqrt(log H / mu)) = n^{o(1)}` relative, not an exponent gain. Any positive-density or exceptional model advantage would have to be a structural algebraic family (anomalous/MOV/CM/GLV), which are trace/order/CM-field invariants or known constant-factor special families, not something found by generic ensemble search.
* **No sub-rho / `n^{1/3}` claim:** nothing here gives a faster ECDLP algorithm; the verdict is negative for model search and identifies only constant-factor/special-family effects and exact obstructions.

## 1. Invariants and model-dependent quantities

Assume `p>3`, ordinary `E: y^2=x^3+ax+b` over `F_p`, `#E(F_p)=n` prime, `n != p`, trace `t=p+1-n`, discriminant `D=t^2-4p=f^2 D_K` (`D_K` fundamental), and `p != 1 mod n` (embedding degree `k=ord_n(p)>1`).

### Preserved by F_p-isogeny (same trace/order class)

| quantity | reason |
|---|---|
| `n = #E(F_p)`, trace `t`, `D=t^2-4p` | F_p-isogeny preserves zeta/Frobenius char. polynomial `X^2 - tX + p` (Tate); equivalently same `#E(F_p)` for ordinary curves over `F_p` |
| embedding degree `k = ord_n(p)` | `n` and `p` unchanged; so MOV pairing extension degree is model-invariant |
| group structure / prime-to-`p` DLP instance | for prime `n`, `phi` of degree `ell != n` has kernel of order `ell` coprime to `n`, so `phi: E(F_p) -> E'(F_p)` is an isomorphism of cyclic groups of order `n`; DLP is transported isomorphically (`phi(Q)=[k]phi(G)` iff `Q=[k]G`) |
| endomorphism algebra `End^0(E) = Q(pi)` | isogeny preserves `End^0`; imaginary quadratic field `K=Q(sqrt(D))` fixed. CM special field `Q(sqrt(-3))`, `Q(sqrt(-4))` or any fixed small `D_K` is a **class/field invariant**, not something a generic class can acquire |
| generic `End(E)` when `D` fundamental | `Z[pi] ⊆ End(E) ⊆ O_K` and `D` fundamental forces `End(E)=O_K=Z[pi]` for **all** curves in the class |
| anomalous (`n=p`, i.e. `t=1`) / small-embedding (`k` small) | trace/order properties; the whole isogeny class is anomalous / has the same `k`; known Smart/MOV attacks then apply uniformly to every model, not to one searched model |
| rational `N`-torsion for `N | n` | `E(F_p)` has prime order `n`; no rational `2,3,...`-torsion for `N != n`. In particular no rational 2-torsion / rational 2-isogeny |

### Can change across models in one class

* **Model/coefficients**: `j`, short Weierstrass `(a,b)`; within a fixed `j` and trace, an F_p-isomorphism is `(x,y) -> (u^2 x, u^3 y)` with `(a,b)->(a u^4, b u^6)`, which is an affine scaling of x-coordinates. General Weierstrass/Montgomery/Edwards/theta models are F_p-isomorphisms (or birational coordinate changes) and preserve group/decomposition complexity up to coordinate overhead; existing toys found no exponent gain from alternative representations.
* **Endomorphism order / volcano stratum**: if `f>1`, `End(E)` may be any order `Z + f' O_K`, `f' | f`; the class splits into strata, `Cl(O)` acts simply transitively on curves with `End(E)=O`. All orders lie in the same field `K`, and the class size counts strata: `H = sum_{f'|f} h(f'^2 D_K)`. `H = sum_{f'|f} h(f'^2 D_K) <= sigma(f) h(D_K) = n^{1/2+o(1)}` (the naive bound `H <= f h(D_K)` is false; e.g. p=103,t=-5,n=109,D=-387=-43*3^2 gives H=5>3). (For `J0_67`, `D=-147=-3*7^2`, `f=7`: `h(D_K=-3)=1` for the `j=0` maximal-order curve plus `h(D=-147)=2` conductor-7 curves, total **3** F_p-isomorphism classes; the earlier Deuring note listed `h(D)=2` for the suborder stratum, not the total class size.)
* **Rational `ell`-isogenies**: for prime `ell` (`2 <= ell < n`), for `ell` not dividing conductor f (and ordinary `ell != p`), an F_p-rational `ell`-isogeny exists iff `X^2 - tX + p` has a root mod `ell`: at most 2 split, 1 ramified, 0 inert. When `ell | f`, rational `ell`-isogeny counts can be `ell+1` rather than <=2 (e.g. J0_67: j=0 has 8 rational 7-isogeny kernels, `psi_7` factors into eight cubics; j=10,19 have 1 each). For `ell=2`, `n` odd makes the quadratic irreducible/no rational 2-torsion. For `ell=n`, `pi-1` has norm `n` and kernel `E(F_p)`, so the `n`-isogeny is an endomorphism (`E/<G> ≅ E`); it does not create a new model. Availability depends only on `(p,t,ell)` at the maximal-order stratum (and vertical conductor primes for volcano depth), not on arbitrary model choice.
* **x-coordinate set `X_E = {x ∈ F_p : chi(x^3+ax+b)=1}`** of size `(n-1)/2` (for odd prime `n`): the subset of `F_p` changes with `(a,b)`; small-x intervals/subgroups overlap differently. A factor base `S ⊂ X_E` of size `B` can be chosen model-dependently.
* **Coordinate sparsity/cancellations of Semaev polynomials**: `S_3` coefficients depend on `a,b`; special `a=0` (`j=0`) or `b=0` (`j=1728`) reduces monomial support; for fixed small `p` finite-field coefficient cancellations can also remove a few `S_4` terms. Degree/Newton-polygon total degree and number of solutions are unchanged.

## 2. Bounds, availability, transport cost, and accounting

### Class size and availability

For ordinary `E/F_p` with `D=f^2 D_K`, the F_p-isomorphism classes in the isogeny class correspond to `(order O with Z[pi] ⊆ O ⊆ O_K, Cl(O)-orbit)`, hence

```
H = sum_{f' | f} h(f'^2 D_K) <= sigma(f) h(D_K) = n^{1/2+o(1)} (the bound via sigma(f), not f*h(D_K)).
```

In the toy fixtures: `T101` `H=3`, `T211` `H=5`, `T1009` `H=9`, matching `h(D)=3,5,9`; `J0_67` `H=1+2=3` (`j=0,10,19`), matching the volcanic stratum sum. Each model can be enumerated by j-search in `O(p^2)` field ops in toy, or via an isogeny BFS/modular-polynomial graph (still `Omega(H)` objects to list all `H` vertices). Random sampling of class curves via short random walks costs `O(1)` small isogeny steps per sample (`O(polylog p)` field ops per step path), not `O(H)`, but to find a model of density `delta` costs `O(1/delta)` samples.

### Explicit isogeny transport cost

A degree-`ell` isogeny (`ell` odd prime) has kernel polynomial of degree `(ell-1)/2` over `F_p` (or for `ell=2`, rational 2-torsion, absent here). Vélu evaluation on one point costs `O(ell)` field operations (naively `O(ell)` inversions, batchable; `O(ell)` multiplications; toy `ell=5` uses 2 inversions + O(ell) mults per point). For a precomputed path `E=E_0 -> E_1 -> ... -> E_d=E'` with degrees `ell_i`, pushing `G` and target `Q` (and optionally a factor base of `B` x-orbits) costs `O(sum_i ell_i)` field ops per point step-by-step, or `O(prod ell_i)` via the composed rational map. For BFS paths using small split primes, path length is `O(log H)` with small `ell_i` in practice/standard isogeny-graph diameter heuristics (e.g. toy degree 5 connects `T101`'s three curves at distance 1); this is polylog field-op overhead. In the worst case an arbitrary accessible model may need a higher-degree path, but transport cost never lowers the algebraic decomposition exponent. Precomputing the whole isogeny tree over all `H` models already costs `Omega(H)` kernel polynomials/vertices (`n^{1/2+o(1)}`), exceeding `n^{1/3}` and rho.

### Precomputation vs per-target accounting

Let `K <= H` be the number of models inspected/searched, `C_score` the per-model inspection cost (e.g. S3/S4 support/computation or a cheap factor-base score), `C_tree` precomputed transport data, `B=n^beta` factor-base size, `m` decomposition arity.

```
T_total = K * C_score + C_tree + M * ( C_transport + T_relations_per_target + T_LA )
```

* Model choice is target-independent (`phi` maps any `Q` to the equivalent `Q'` on `E'`), so preprocessing is performed once and amortized over `M` targets if desired.
* Full ensemble scan `K=H` has `K*C_score >= H = n^{1/2+o(1)}` even before any relation work; it cannot be inside an `n^{1/3}` or sub-rho total-time budget, and `C_tree` is also `>= H` if the whole class is stored.
* Per-target transport is at most polylog factors for small-prime paths, or `O(deg phi)` otherwise; it never changes the relation/decomposition exponent.
* Best-of-`K` statistical search: if a signed-`m` sumset has expected size `mu=(2B)^m/n`, fluctuations have relative standard deviation `~1/sqrt(mu)` (random-oracle/occupancy model). The maximum over `K` independent models is at most `mu + O(sqrt(mu log K))`, a relative improvement `O(sqrt(log K / mu))`. Since `log K = O(log n) = n^{o(1)}`, this is at most an `n^{o(1)}`/polylog multiplicative factor, not an exponent change; and scanning all `H` models to get `log H = O(log n)` is prohibitively expensive (`H=n^{1/2+o(1)}`). No generic per-model property has been found whose gain over average is `n^{Omega(1)}`.

## 3. Transverse consistency of Semaev complexity under isomorphism/isogeny

* **F_p-isomorphism** `(x,y) -> (u^2 x, u^3 y)`: sends `(a,b) -> (a u^4, b u^6)` (toy code uses this sign), maps `X_E` bijectively by `x -> u^2 x`, and maps signed `m`-sums bijectively. `S_3` monomial support is preserved (13 terms generically); `S_4` support/degree is unchanged except accidental coefficients; elimination complexity/coverage are identical. Toy check `u=3` on `E(59,6)` gave `(32,31)`, same `j`, same `#E`, coverage count 20→20, and exact x-set image equality.
* **F_p-isogeny `phi`** (degree `ell != n`): on prime-order `E(F_p)`, `phi` is injective/bijective onto `E'(F_p)`; `phi(-P)=-phi(P)`, and `phi_x(x(P))` depends only on `x(P)` (Vélu X-formula is rational in `x`). Hence `phi_x` induces a bijection `X_E -> X_{E'}` and, for any `S' ⊂ X_{E'}` of size `B`, a bijection between signed `m`-sum decompositions of a target `Q'` using `S'` and those of `phi^{-1}(Q')` using `S=phi^{-1}(S')`. In particular exact coverage, number of representations, relation rank, and solution count are **identical**; any generic Semaev solver on `E'` (with `S'`) transports to one on `E` (with `S`) with the same elimination structure up to the birational/elliptic coordinate overhead, and conversely. If `ell=n`, the kernel is `E(F_p)` and the map is `[pi-1]` to `E` itself; no new model.
* **Toy verification** (`T101`, `E:y^2=x^3+59x+6`, `p=101,n=107`): exact Vélu `ell=5` isogenies (kernel polys `x^2+30x+16`, `x^2+91x+37`) map to `j=17` and `j=33` models in the 3-element class, verified on all 107 points (`oncurve`, bijective images, homomorphism on 20 random pairs), `phi(Q)=[53]phi(G)` true, and `B=3,m=3` x-coverage sets match exactly under transport (`E` count 20, `E'` count 20, `transported_set_equality=True`; `S=[0,2,5] -> [8,9,59]` and `[24,44,71]`). Thus model search for a "better Semaev system" on a transported factor base is a tautology; only a genuinely different non-transported `S'` remains.

## 4. Exact toy results (`ISOGENY_ENSEMBLES_OUTPUT.txt`)

Fixtures and exact class enumeration (`#E=n` checked by Legendre sum):

| fixture | p | t | n | class size | j-values | strata note |
|---|---:|---:|---:|---:|---|---|
| T101 | 101 | -5 | 107 | 3 | 17, 33, 36 | fundamental `D=-379`, `h=3` |
| T211 | 211 | -15 | 227 | 5 | 18, 98, 102, 123, 153 | fundamental `D=-619`, `h=5` |
| T1009 | 1009 | -3 | 1013 | 9 | 47,131,152,302,497,572,767,840,928 | fundamental `D=-4027`, `h=9` |
| J0_67 | 67 | -11 | 79 | 3 | 0, 10, 19 | `D_K=-3,f=7`: `j=0` maximal order `O_K`, plus `h(-147)=2` conductor-7 curves |

**Semaev measures** (exact sympy `S3` support and `S4 = Res_z(S3(x1,x2,z), S3(z,x3,x4))` over `GF(p)`):

* Every generic model in `T101`, `T211`, `T1009` and the two non-`j=0` curves of `J0_67` has `S3_terms=13`, `S4_totaldeg=12`. Most have `S4_terms=439`; a few have 435 (`j=102` in T211; `j=302` in T1009) or 391 (one random T101 control), i.e. sporadic mod-`p` coefficient cancellations of a few terms, no support-degree change.
* `J0_67` `j=0` curve (`a=0`): `S3_terms=9`, `S4_terms=191`, `S4_totaldeg=12` still 12. Same-formula pre-check for `b=0` (`j=1728`) gives `S3=10`, `S4=225`, total degree 12. These are constant-factor polynomial-support reductions only (≈2.3× fewer terms for `S4`), not lower Bezout/elimination degree or fewer solutions (`S4` total degree 12 in both cases; per-variable degree pattern unchanged).
* `j=0` occurs in the `J0_67` class only because `D_K=-3`; generic `D` classes contain no `j=0`/`j=1728` or extra automorphism models (a curve with `j=0` has CM by `Q(sqrt(-3))`; F_p-isogeny preserves `End^0`).

**Small-x and random-subset signed-sum coverage** (`B=2,m=3`; `B=3,m=3`; `B=2,m=4`; fractions denominator `(n-1)/2`):

* On `T1009` all nine class models have identical small-x counts `[8]*9` (`m=3,B=2`), `[22]*9` (`m=3,B=3`), `[12]*9` (`m=4,B=2`), matching random-subset means 8.0/21.8/11.9 and random-curve control fractions.
* On `T101`, `T211`, `J0_67` class counts vary only within the random-subset ranges (e.g. `T101 B=3,m=3`: class counts `[19,22,22]`, random-subset mean 18.7 range `[14,22]`; `J0_67 B=3,m=3`: class counts `[17,20,14]`—the `j=0` model has 20, not an outlier, random mean 19.2 range `[14,22]`). Random curve controls have comparable fractions (e.g. `T211 B=3,m=3`: class fracs `[0.168,0.195]`, controls `[0.174,0.214]`).
* **Search over all sliding small-x intervals across every class model** vs the same number `N` of random `B`-subsets pooled over the class: T101 `B=2,m=3` best window 8 vs random max 8; T101 `B=3,m=3` best 22 vs max 22; T211 `B=2` best 8 vs max 8; T211 `B=3` best 22 vs max 22; T1009 `B=2` across 4545 windows best 8 vs max 8; J0_67 `B=2` best 8 vs max 8, `B=3` best 22 vs max 22. The best structured/ensemble model is statistically indistinguishable from a random subset/control; no stable unusual model was found.

## 5. What can and cannot be gained

* **No generic model gain**: class preservation plus transverse consistency imply that for any fixed transported factor base, decomposition coverage/elimination is identical across all models; a non-transported native factor base behaves like a random factor base (toy and `STRUCTURED_FACTOR_BASE_SCAN_TOY.md` evidence). Searching `K` models adds only a best-of-`K` fluctuation of relative size `n^{o(1)}` and costs `K` inspections; full class `H=n^{1/2+o(1)}` is already super-rho/super-cuberoot.
* **Constant-factor/special-family gains only**:
  * `j=0` (`CM by Z[zeta_3]`, e.g. secp256k1 class) or `j=1728`: `S3/S4` term counts 13→9/10 and 439→191/225 (~2.3×), plus GLV orbit folding factor 3 (or 2) from the known-scalar endomorphism; no exponent change. Reaching `j=0` by search requires `D_K=-3` (analogously `-4` for `j=1728`); generic classes cannot reach it.
  * Anomalous (`n=p`, `t=1`) Smart attack, small embedding degree MOV, supersingular special families: preserved by F_p-isogeny; if a trace lies in such a family every model has it, and if not no isogenous model can acquire it.
  * Rational torsion/2-isogenies: absent for prime odd `n`; rational odd `ell`-isogenies have degree `ell` and exist only when `X^2-tX+p` splits mod `ell` (≤2), independent of generic model; they transport equivalent DLP instances, not a shortcut.
  * Accidental mod-`p` coefficient cancellations can make isolated models look sparser by a bounded number of terms (`S4` 439→391 in one p=101 control); this is a finite-field constant-factor effect, no degree/eliminant reduction.
* **Scope/assumptions**: ordinary `E/F_p`, `p>3`, prime order `n`, `n != p`, `k>1`; no composite-order torsion, non-prime-field, or pairing/MOV special family is claimed. No proof of a lower bound on all non-homomorphic uses of isogeny/isogeny-class data is asserted; the statement is that no generic model search yields an exponent gain on current exact evidence. Statistical occupancy/extreme-value statements are heuristic; toy findings are finite exact verifications; path-diameter/transport polylog statements are heuristic/standard-graph assumptions. No sub-rho or `n^{1/3}` algorithm follows.

## Audit note (`ISOGENY_ENSEMBLES_AUDIT.md`)

Negative verdict sound; toy rerun 38.40s normalized output matches line-for-line.
Verified class numbers/traces/j-invariants, Semaev supports (13/439/12,
9/191/12,10/225/12), per-variable degree pattern (4,4,4,4), Velu 5-isogeny
transport/bijection/coverage, toy neutrality, scope. Corrections applied to md:
1. Conductor-prime isogeny counts: when ell|f, rational ell-isogeny counts can
   be ell+1 not <=2 split/1 ramified; J0_67 j=0 has 8 rational 7-isogeny
   kernels (psi_7 eight cubics), j=10,19 have1 each.
2. False class-size inequality H<=f h(D_K) fails (p103,t-5,n109,D=-387=-43*3^2
   gives H=5>3); correct weaker H<=sigma(f)h(D_K)=n^{1/2+o}.
3. Isomorphism sign fixed: (x,y)->(u^2x,u^3y) sends (a,b)->(a u^4,b u^6);
   toy code correct.
