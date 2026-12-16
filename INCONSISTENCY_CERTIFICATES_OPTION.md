# Can absence of a bounded Semaev decomposition be certified more cheaply than finding one?

**Status:** research note / negative option analysis (15 Dec 2026). No existing
workspace files modified. Companion toy: `inconsistency_certs_toy.py`, output
`inconsistency_certs_output.txt` (brute-force tiny-grid toy, runtime ~10 s).

**Verdict.** No asymptotically cheap rejection certificate is obtained. For a
fixed factor base `S` of `B` x-coordinates and target `T`, unreachability is
exactly the statement that `F_T = S_{m+1}(x_1,...,x_m,T)` is a **unit** in the
split grid algebra `A_S = F_p[x_1,...,x_m]/(g_S(x_1),...,g_S(x_m))`
(`g_S(X)=prod_{s in S}(X-s)`, `dim A_S = B^m`). A Nullstellensatz/Macaulay
unit certificate always exists, and its **minimal total degree is only linear
in `B`** (`Delta_T + deg(U_T)`, bounded below by `max(B,Delta_T)` and above by
`Delta_T+m(B-1)`), which at first looks affordable. The obstruction is
**density/dimension, not degree**: the canonical inverse `U_T` is typically the
full-support element of `A_S` (up to `B^m` coefficients), the minimal-degree
certificate space has `Theta(B^m)` monomials, and Macaulay/quotient linear
algebra is at least `Omega(B^m)` in representation size. At `B=n^{1/6}` this is
`B^5=n^{5/6}` for `m=5` and `B^6=n` for `m=6`, far worse than the `B^3=n^{1/2}`
generic MITM baseline and vastly above the rejection budget `B^{o(1)}` needed
for `m=5`. Sparse certificates, randomized one-sided tests, and batched
certificates do not evade this in any known way. Independently, a cheap
fixed-`S` rejection test would not by itself solve ECDLP because recovery for
the rare successful targets must also drop from `B^3` to `B^{1+o(1)}`.

---

## 1. Setup and exact budget accounting

Let `E/F_p` have prime order `n` (`p` prime, `p asymp n`, cofactor 1), and let
`S = {s_1,...,s_B}` be B distinct x-coordinates of actual points `±P_i` of E.
For fixed arity `m`, a target x-coordinate `T = x(R)` is decomposed iff

```
exists x_i in S :  S_{m+1}(x_1,...,x_m,T) = 0 mod p.
```

Let `F_T(x_1,...,x_m) := S_{m+1}(x_1,...,x_m,T) mod p`. Its per-variable
degree is `d_m = 2^{m-1}` (`m=5:16`, `m=6:32`) and its total degree `Delta_T`
is a constant depending only on `m` (i.e. `O_m(1)` in `B`; e.g. `S_3:4`,
`S_4:12`, `S_5:24` in workspace checks). For generic curves and a random factor
base, the set of reachable x-coordinates has size at most
`min(n, c_m B^m)` with `c_m = Theta(2^m)` (ordered m-tuples `B^m`, sign classes
`2^{m-1}`, factor 2 for `±`); hence the per-target success probability is the
standard occupancy heuristic

```
p_succ = min(1, c_m B^m / n)       (c_m a fixed constant; collisions ignored).
```

Set `B = n^{1/6}` and `n = B^6` (constants/polylog suppressed). Then:

* **m=5:** `p_succ = c B^5 / n = c/B = Theta(B^{-1})`. To obtain `B`
  independent relations (enough to solve the `B` factor-base logs plus the
  target scalar; rank `B+1` with one extra relation, absorbed by `O(B)`
  constants) one needs
  ```
  N_req = Theta(B / p_succ) = Theta(B^2) candidate targets,
  N_succ = Theta(B),   N_unsucc = Theta(B^2).
  ```
  With preprocessing/table/relation linear algebra `T_0 = B^{2+o(1)}`
  (`B^2` pair table, sparse LA `~B^2`), total work is
  ```
  T = B^{2+o(1)} + N_unsucc C_rej + N_succ C_rec
    = B^{2+o(1)} + B^2 C_rej + B C_rec.
  ```
  Requiring `T <= B^{2+o(1)} = n^{1/3+o(1)}` forces **both**
  ```
  C_rej <= B^{o(1)}      (amortized rejection per unsuccessful target)
  C_rec <= B^{1+o(1)}    (recovery per successful target).
  ```
  These are the numbers quoted in the task; note the asymptotic gap of `B`
  between allowed rejection and allowed recovery.

* **m=6:** `B^6/n = 1`, so `p_succ = Theta(1)` (saturation; expected number of
  representations is a positive constant, in fact `~2^6` ordered signed tuples
  before collisions, so a constant fraction is reachable). Only
  `N_req = Theta(B)` candidates are needed for `B` successes, with
  `N_unsucc = O(B)` (or negligible if `p_succ` is very close to 1):
  ```
  T = B^{2+o(1)} + O(B)(C_rej + C_rec)  =>  C_rej, C_rec <= B^{1+o(1)}.
  ```
  Thus for `m=6` the rejection requirement is *not* `B^{o(1)}`; both rejection
  and recovery have budget `B^{1+o(1)} = n^{1/6+o(1)}`. Still far below current
  `B^3 = n^{1/2}` methods. (If one redundantly processed `B^2` candidates for
  `m=6`, stopping after `B` successes is always better; no reason to test all.)

* **General m at `B=n^{1/6}`:** for `m<6`, `N_req ~ B^{7-m}`, so the rejection
  term fits `B^2` only if `C_rej <= B^{m-5+o(1)}`; recovery always needs
  `C_rec <= B^{1+o(1)}`. In particular `m=4` needs `C_rej <= B^{-1+o(1)}`
  even with a free recovery oracle; `N_req = B^3 > B^2` rejection calls alone
  exceed the budget. This matches the prior frontier statement that `m=4`
  cannot reach `n^{1/3}` even with a free oracle.

**Current exact baselines (important for comparison).**

* Brute grid evaluation of `F_T` on `S^m`: `B^m` (`m=5: B^5=n^{5/6}`,
  `m=6: B^6=n`).
* Generic group-law MITM: `m=5` split `2+3`, precompute pair-sum table `~B^2`
  (fits `B^2` preprocessing), enumerate `B^3` triples per target to decide
  reachability and recover; `m=6` split `3+3`, table `B^3` (already exceeds
  `B^2` preprocessing budget) and `B^3` per target. Cost `O(B^3)=n^{1/2}` per
  target. With `B` successes this is `B^4=n^{2/3}` for recovery; with `B^2`
  rejection calls (`m=5`) it is `B^5=n^{5/6}`. So MITM is currently *better*
  than the natural certificate-space cost `B^m` for `m>=5`; certificate methods
  only help if certificates are far sparser than `B^3`/`B^m`.
* Product-tree/resultant elimination of one variable (`Product_{s in S}
  F(...,s)`): `O~(B^{m-1})` per target (`m=3:B^2`, `m=5:B^4=n^{2/3}`,
  `m=6:B^5=n^{5/6}`), again not competitive with MITM at `m=5/6`.
* Workspace structured split-norm `m=6` method: `Theta(B^4)` per target
  (`SPLIT_ALGEBRA_NORM_M6_TOY.md`); structured symmetrization is additive
  degree/support only (`SYMMETRIZED_SEMAEV_AUDIT.md`).

**Rejection vs recovery are logically separate.** A fast certificate for
"no decomposition with this fixed `S`" does not by itself return a
decomposition when one exists. A *decision oracle for arbitrary subsets*
`S'_1 x ... x S'_m` would self-reduce to a decomposition by binary search on
each `x_i` (`O(m log B)` oracle calls), but a fixed-`S` unit certificate does
not provide that oracle: changing `S'` changes `g_{S'}` and the quotient
algebra. Moreover, an arbitrary-subset `B^{o(1)}` decision oracle for
`F_T(x)=0` on `S'^m` would contradict accepted kSUM-type conditional barriers
(decision/search for `5SUM`/`6SUM`-like relations on `B`-sized sets is
conjectured to need `B^{ceil(m/2)-o(1)}=B^{3-o(1)}`). Even granting a *free*
rejection test, MITM recovery `B^3` gives total `B^4=n^{2/3}` for `B`
successes, worse than rho `n^{1/2}`. **Both** a cheap rejection mechanism and a
sub-`B^3` recovery mechanism would be needed.

---

## 2. Exact unit/Nullstellensatz certificate formulation

Let

```
g_S(X) = prod_{s in S} (X - s) in F_p[X],   deg g_S = B,
I_S    = (g_S(x_1),...,g_S(x_m))  in R = F_p[x_1,...,x_m],
A_S    = R/I_S  ~=  prod_{s in S^m} F_p  (evaluation isomorphism),
dim_{F_p} A_S = G := B^m.
```

Because `S subset F_p` and `g_S` is squarefree, `I_S` is the vanishing ideal of
the grid `S^m`. The following are equivalent for a target `T`:

1. no decomposition (`F_T(s) != 0` for all `s in S^m`);
2. `F_T` is a **unit** in `A_S`;
3. `1 in (F_T, g_S(x_1),...,g_S(x_m))` in `R`, i.e. there exist
   `A_T, V_{T,1},...,V_{T,m} in R` with
   ```
   1 = A_T F_T + sum_{i=1}^m V_{T,i} g_S(x_i).          (N)
   ```

If a decomposition exists, `F_T` is a zero divisor in `A_S` (zero at that grid
coordinate) and no identity `(N)` exists at any degree. The quotient dimension
behaves exactly as a rank-deficiency indicator:

```
dim_{F_p} A_S / (F_T) = #{ s in S^m : F_T(s) = 0 } in {0, 1, 2, ...};
```

zero for exactly the unreachable targets, and the number of grid
decompositions (typically `O(1)` for a successful target at large `B`) for
reachable targets.

### 2.1 Minimal certificate degree (exact)

Define `Delta_T = total degree of F_T` after substituting `T` (for fixed `m`
this is `O_m(1)`; independent of `B`), and let `U_T in A_S` be the unique unit
inverse of `F_T` when unreachable, represented in the standard monomial basis
`{x_1^{e_1}...x_m^{e_m} : 0 <= e_i < B}`. Measure the degree of a certificate
`(N)` as `D = max_i { deg(A_T F_T), deg(V_{T,i} g_S(x_i)) }` (total degrees).

**Theorem (exact minimal degree).** If `T` is unreachable, then

```
D_min(T) = Delta_T + deg_total(U_T),
max(B, Delta_T) <= D_min(T) <= Delta_T + m(B-1).
```

*Proof.* If `D < D_T` then `A_T=0` (since any nonzero `A_T F_T` has degree
`deg A_T + Delta_T >= Delta_T`), so `(N)` writes 1 as a combination of the
`g_S(x_i)`, impossible because `I_S` is proper (all `g_S(x_i)` vanish on the
nonempty grid). If `D < B`, no `V_{T,i} g_S(x_i)` term can occur, leaving
`A_T F_T = 1`, impossible for nonconstant `F_T` in a polynomial domain. Hence
`D >= max(B, Delta_T)`.

For the exact value: reducing `(N)` modulo `I_S` gives `A_T F_T = 1` in
`A_S`, so `A_T mod I_S = U_T`. Reduction modulo `g_S(x_i)` (monic degree `B`)
never increases total degree (it replaces `x_i^B` by lower-total-degree terms),
so `deg U_T <= deg A_T` and `D >= deg(A_T F_T) = deg A_T + Delta_T >=
deg U_T + Delta_T`. Conversely take `A_T = U_T` and divide
`U_T F_T - 1 in I_S` by the `g_S(x_i)`: every quotient multiple `V_{T,i} g_S(x_i)`
has total degree at most `deg(U_T F_T) = deg_total(U_T)+Delta_T`, giving
`(N)` with `D = deg U_T + Delta_T`. Since `U_T` has individual degrees
`<= B-1`, `deg U_T <= m(B-1)`. QED.

Two consequences:

* **Degree alone is cheap:** `D_min = O_m(B)` (`~n^{1/6}`), apparently inside an
  `n^{1/3}` budget. This is why low-degree certificates are an attractive
  *option*.
* **Coefficient count is not:** a total-degree-`D` polynomial in `m` variables
  has up to `C(D+m,m)` monomials. At `D = Theta(B)` this is
  `Theta(B^m)` (`m=5: n^{5/6}`, `m=6: n`) — the whole grid dimension. In the
  toy, generic unreachable targets have `deg U_T = m(B-1)` (saturating the
  upper bound) and full support `B^m`; see Section 4.

Thus the naive "low-degree certificate" route does not reduce the asymptotic
information needed: any linear-algebra search for `(N)` at degree `D~B` has
`Theta(B^m)` columns/unknowns.

### 2.2 Macaulay matrix / quotient-ring unit certificate

At total degree `D`, the Macaulay matrix of `{F_T, g_S(x_1),...,g_S(x_m)}`
has columns indexed by monomials of total degree `<=D` (`C(D+m,m)` columns)
and rows indexed by `x^alpha F_T` (`|alpha| <= D-Delta_T`) and
`x^beta g_S(x_i)` (`|beta| <= D-B`). By `(N)`, `1` lies in its row space iff
`T` is unreachable and the unit certificate has degree `<=D`.

* For `D < max(B, Delta_T)`, the `g_S` rows are absent (if `D<B`) and no unit
  relation can hold; **no low-degree Macaulay rank/consistency invariant below
  degree `B` can distinguish reachable from unreachable targets** (only
  multiples of `F_T` are present, whose rank depends on `F_T` alone, not on
  whether it vanishes on the grid).
* At `D ~ B`, the matrix has `Theta(B^m)` columns and even more rows. Computing
  rank/consistency directly costs at least `Omega(B^m)` storage/work
  (Gaussian elimination `~(B^m)^omega`; sparse/black-box rank still requires
  `Omega(B^m)` dimension/matrix-vector work because the `g_S` multiples are
  dense). For `m=5` that is `B^5=n^{5/6}`, for `m=6` `B^6=n`, per target;
  the `m=5` rejection budget is `B^{o(1)}`, so there is a `B^5` gap.
* The quotient-ring view makes the same point: to test the unit condition one
  can compute `N_{A_S/F_p}(F_T) = prod_{s in S^m} F_T(s)` (nonzero iff
  unreachable) or `U_T`; the norm is a product of `B^m` (generally arbitrary
  looking) field values. Eliminating one variable at a time by product
  trees/resultants gives `O~(B^{m-1})`, not sub-`B^m/ B`: for `m=5` `B^4`,
  `m=6` `B^5` (worse than MITM `B^3`). No tensor-network/structured fast
  norm/inversion algorithm in `<= B^{1+o(1)}` or `B^{o(1)}` is known; the
  algebra has dimension `B^m` and `F_T` has constant per-variable degree.

---

## 3. Other candidate mechanisms and obstructions

### 3.1 Sparse Nullstellensatz certificates

Could a non-canonical `(N)` be much sparser than `U_T`? Evaluating `(N)` at
every grid point gives `A_T(s) = 1/F_T(s)` for all `s in S^m`. Hence the
multiplier `A_T` is a polynomial interpolating the pointwise reciprocal on
`B^m` nodes. For generic `F_T`/generic `S` this function is not sparse: a
`s`-term polynomial has only `s` coefficients to match `B^m` constraints; the
evaluation matrix of monomials on `S^m` has rank `min(s,B^m)` for generic `S`
and a generic reciprocal vector needs `s=Omega(B^m)` terms (the standard
monomial-basis representative `U_T` has all `B^m` coefficients nonzero in
generic cases; the toy shows 100% full support on `T1009` and 7/8-12/12 on
`T101`, with rare small-field cancellations). Sparse high-degree representatives
`A_T + sum W_i g_S(x_i)` do not help a search: reducing a sparse high-degree
monomial modulo `g_S(x_i)` can expand into `B` terms per variable (dense
normal form), and finding a sparse support is a combinatorial search over
monomial subsets, not a linear system of size `B^{o(1)}`. There is no sparse
Nullstellensatz theorem giving `s <= B^{1+o(1)}` or `s <= B^{o(1)}` for these
Semaev systems; current methods would need an explicit sparse-support
construction or a proof that `U_T`'s Fourier/Lagrange support is tiny for
unreachable targets (the opposite of observed generic behavior).

Structured `S` caveat: for an interval `S={0,...,B-1}` (or short interval
intersected with `x(E)`), `g_S` is a dense falling factorial (up to `B+1`
terms), not sparse. For arbitrary `|S|=B`, `g_S` is generically dense. Only a
multiplicative-subgroup factor base (`B | p-1`, special curve/field family, and
incompatible with `0 in S`) makes `g_S(X)=X^B-c` 2-sparse; even then `A_S`
still has dimension `B^m`, `U_T` still interpolates the full reciprocal table,
and no `B^{o(1)}`/`B^{1+o(1)}` unit test on `mu_B^m` is known. Sparse
generators alone do not shrink the split coordinate algebra or the typical
support. Also note if `S` contains field elements not x-coordinates of
`E(F_p)` points, `F_T=0` can be a spurious `F_{p^2}`-point relation; defining
`S` from actual points avoids this and is assumed throughout.

### 3.2 Restricted-domain PIT / randomized one-sided rejection

Three different questions must not be conflated:

1. **Polynomial identity** `F_T == 0` in `F_p[x]`: false for every nondegenerate
   target (F_T has nonzero terms), so ordinary randomized PIT (Schwartz-Zippel
   at a random field point) returns "nonzero" for both reachable and
   unreachable targets and cannot reject.
2. **Grid vanishing** `F_T(s)=0 for all s in S^m` (i.e. `F_T in I_S`): this is
   testing a zero element of `A_S`, done by reducing modulo `g_S(x_i)` /
   interpolating `B^m` coefficients. Our unreachable targets are the opposite
   (unit, no zeros) and reachable targets vanish at only a few grid points, so
   grid-vanishing tests do not decide our question either.
3. **Unit/nonvanishing on `S^m`**: the complement of zero-divisor in `A_S`.
   Random evaluation at a uniformly sampled grid point returns a nonzero value
   for every unreachable target (probability 1), and for a reachable target
   with `s_T` grid zeros returns zero with probability only
   `s_T / B^m`. At large `B`, `s_T = O(1)` typically (toy: max zero fraction
   `0.50,0.26,0.25,0.156` at tiny `B=2,3,4`; for large `B` with `p >>`, a
   successful target has typically `O(1)` ordered solutions out of `B^m`,
   upper bounded by `Delta_T B^{m-1}` via Schwartz-Zippel). If a test rejects
   when all `q` sampled values are nonzero, it rejects unreachable targets with
   probability 1 (good) but falsely rejects a reachable target with probability
   `(1-s_T/B^m)^q ~ 1` unless `q = Omega(B^m/s_T)`; thus one-sided soundness
   needs `q = Omega(B^m)` samples, defeating the budget. Any black-box
   randomized unit test in a product of `G=B^m` fields faces the same
   information-theoretic obstruction: a unit and a function with a single zero
   coordinate agree on all but one of `G` coordinates, so `Omega(G)` queries
   are needed to distinguish them. Randomization over algebraic certificates
   still has to solve a `Theta(B^m)`-dimensional (or sparse-support search)
   problem.

### 3.3 Batched certificates across targets

Suppose `N` distinct targets `T_1,...,T_N` and `M_N(T)=prod_j(T-T_j)`. A single
certificate that **all** are unreachable would live in
`A_S[T]/(M_N(T)) ~= prod_j A_S` and has the form

```
1 = A(T,x) F_T(x) + sum_i B_i(T,x) g_S(x_i)  mod (M_N(T), g_S(x_i)).
```

By CRT, reducing modulo `T-T_j` gives the `N` individual unit certificates
`A(T_j,x)=U_{T_j}` (when all are unreachable). In the standard x-monomial basis,
coefficients of `A(T,x)` are polynomials in `T` of degree `<N`, i.e. `N*B^m`
coefficients for arbitrary targets; there is no compression unless the
individual inverses share a low-dimensional parametric structure (unknown and
not expected for random targets). Worse, in our accounting the batch of `N=B^2`
candidates for `m=5` contains `Theta(B)` reachable targets, so **no simultaneous
unit certificate for the whole batch exists at all**; isolating the unreachable
subset requires CRT idempotents `E_j(T)` and still `N` independent certificates.
The target-symbolic eliminant `g(T)=prod_{reachable x T'}(T-T')` has degree
`Theta(min(n, c_m B^m))` (`m=5: n^{5/6}`, `m=6: n`), impossible to store in
`B^2` work; this matches the negative batched Groebner/eliminant experiments
in `BATCHED_RELATION_DISCOVERY_TOY.md` (batch time superlinear in `N`, symbolic
eliminant degree `Theta(n)`).

### 3.4 Relation to existing workspace negatives

* **Symmetrized Semaev:** replacing `x_i` by elementary symmetric variables
  `e_1..e_m` and encoding distinct subsets by `L_S mod g` exactifies a reduced
  solution set, but `S~_{m+1}` in `e` variables is still evaluated on a
  `B`-sized set of `m`-subsets / remainder equations of degree `B-m+1` with
  support up to `O(B^m)`; unit certificates in the symmetric coordinate ring
  have the same grid dimension `~B^m` in the worst case (`m=3` remainder
  support grows cubically; audit capped asymptotic gains at constant/additive).
* **Coppersmith box (§51):** finds bounded roots of `F_T` in a small interval
  `S` if `X < p^{2/(m(m+1)2^{m-1})}` (`p^{1/6},p^{1/24},p^{1/80},p^{1/240},
  p^{1/672}` for `m=2..6`) versus needed `p^{1/(m+1)}`; determinant-only limit
  far below the factor-base box and dimension blow-up at `m>=4`. It is a
  *finding* tool, not a rejection certificate, and interval structure does not
  reduce grid/certificate dimension.
* **Structured/coset/interval factor bases (§49, §52):** small-integer
  coefficients of `L_S` or known differences do not change the quotient
  dimension; interval/coset tests floor at rho `n^{1/2}`.
* **Generic lower bounds:** 6SUM `Omega(B^{3-o(1)})` and 3SUM-indexing barriers
  in the workspace indicate that an `O(B^{1+o(1)})`/`B^{o(1)}` exact zero/unit
  test for an arbitrary low-degree relation on a `B`-point grid would itself be
  a breakthrough, not a free consequence of certificates.

---

## 4. Small falsifiable toy

Code: `inconsistency_certs_toy.py`; raw output:
`inconsistency_certs_output.txt`. **Brute-force/stand-in labels:** tiny prime
fields `p=101` and `p=1009`, `m=2` (`S_3`) and `m=3` (`S_4`) only, `B=2..5`;
truth is determined by exhaustive enumeration of `S^m` and independently
verified against the set of x-coordinates of all signed sums of `m` factor-base
points; the inverse `U_T` is computed by exact tensor Vandermonde interpolation
and checked by `U_T(s) F_T(s)=1` at every grid node; all arithmetic is exact
mod `p`. This is not `m=5/6`, not a DLP/LA/preprocessing solver, and no
asymptotic constant claim is made.

**What is measured.**

* Reachability/truth matching: all `(fixture,m,B,S)` cases had **0 mismatches**
  over every `T in F_p`.
* For unavailable targets (`#zeros=0`): support size, total degree `deg(U_T)`,
  and certificate degree `D_min = Delta_T + deg(U_T)`; direct normal-form
  linear-algebra check that multiplier degree `deg(U_T)-1` is inconsistent and
  `deg(U_T)` is consistent (on representative cases).
* For reachable targets: number of grid zeros (equals quotient dimension
  `dim A_S/(F_T)`), and its fraction of the grid.

**Representative results** (`full_support` = sampled unreachable targets with
all `B^m` coefficients of `U_T` nonzero; `maxdeg_sat` = sampled with
`deg U_T = m(B-1)`; `D_min` = minimal certificate total degree):

| curve | m | B | grid `B^m` | succ/unsucc | unreachable sampled | full_support | maxdeg_sat | `D_min` | max zero fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 2 | 2 | 4 | 4/97 | 12 | 12/12 | 12/12 | 6 | 0.500 |
| T101 | 2 | 4 | 16 | 14/87 | 12 | 11/12 | 12/12 | 10 | 0.250 |
| T101 | 2 | 5 | 25 | 23/78 | 12 | 11/12 | 12/12 | 12 | 0.160 |
| T1009 | 2 | 5 | 25 | 23/986 | 8 | 8/8 | 8/8 | 12 | 0.160 |
| T101 | 3 | 2 | 8 | 8/93 | 12 | 12/12 | 12/12 | 15 | 0.500 |
| T101 | 3 | 3 | 27 | 18/83 | 12 | 12/12 | 12/12 | 18 | 0.259 |
| T101 | 3 | 4 | 64 | 32/69 | 8 | 7/8 | 8/8 | 21 | 0.250 |
| T1009 | 3 | 2 | 8 | 8/1001 | 12 | 12/12 | 12/12 | 15 | 0.500 |
| T1009 | 3 | 3 | 27 | 22/987 | 8 | 8/8 | 8/8 | 18 | 0.259 |
| T1009 | 3 | 4 | 64 | 48/961 | 8 | 8/8 | 8/8 | 21 | 0.156 |

* `Delta_T=4` for `m=2` (`S_3`) and `12` for `m=3` (`S_4`); in every sampled
  unreachable target `deg U_T` saturated `m(B-1)` (`2,4,6,8` for `m=2`,
  `B=2..5`; `3,6,9` for `m=3`, `B=2..4`), so `D_min = Delta_T + m(B-1)`
  (`6,8,10,12` and `15,18,21`). Full support `B^m` held in all `T1009`
  samples and all but rare small-`p=101` coefficient cancellations (`7/8`,
  `11/12`); the dense `~B^m` behavior is already visible at `B=4`.
* Representative normal-form linear checks:
  `T101,m=2,B=5,T=1`: multiplier degree 7 inconsistent, degree 8 consistent
  (certificate degrees 11 vs 12); `T101,m=3,B=3,T=0`: multiplier degree 5
  inconsistent, degree 6 consistent (certificate degrees 17 vs 18). This
  verifies the exact `D_min` theorem and shows no certificate exists one
  degree lower.
* Reachable targets have very few grid zeros (e.g. `1..16` out of `64` at
  `B=4`; `1..7` out of `27` at `B=3`), so random grid evaluation cannot
  reliably find a zero or reject a near-unit; and the zero count equals the
  quotient dimension `dim A_S/(F_T)`, while unreachable targets have dimension
  0 (unit).

**Hypotheses tested / falsified at toy scale.**

1. "Unreachable targets admit a sparse/short unit certificate with support
   `<< B^m`." Falsified for the canonical inverse on generic sampled targets:
   support is full/`~B^m` and degree saturates `m(B-1)`; the certificate's
   coefficient vector is `Theta(B^m)`.
2. "There is a low-degree Macaulay rank invariant (below degree `B`) that
   rejects unreachable targets cheaply." Algebraically false: `g_S` rows only
   appear at degree `>=B`; the exact `D_min` is `Delta_T + m(B-1)` in samples
   and direct linear checks fail at `D_min-1`.
3. "Random sampling can separate reachable from unreachable targets at cost
   `<< B^m`." Consistent with the obstruction: reachable zero fractions are
   small (and would be `O(1/B^m)` for large `B`/`p`), while units have zero
   zeros; one-sided rejection needs `Omega(B^m)` samples.

---

## 5. Assumptions, curve families, exact obstacles, what would refute

**Assumptions/curve families.** Prime field `F_p`, prime-order `E(F_p)` of
order `n` prime with `p asymp n`, cofactor 1, generic ordinary curve (not
anomalous `n=p`, no small embedding degree, no special small-CM/endomorphism
structure); factor base `S` of `B` distinct x-coordinates of actual `F_p`
points, either random/arbitrary `|S|=B` or a short interval
`S subset {0,...,B-1}` of on-curve x-values; target `R=uG+vQ` random in the
group; occupancy probabilities as in Section 1 (heuristic, constants ignored;
collisions only make `p_succ` smaller/constants); all preprocessing, memory,
and linear algebra counted. Special structured `S` (multiplicative subgroup
requiring `B | p-1`) is outside the generic prime-field setup and still faces
the `B^m` grid-dimension obstruction.

**Exact obstacles.**

1. **Dense unit certificate / `B^m` coefficient space.** Minimal certificate
   degree is only `O_m(B)`, but the canonical inverse occupies `Theta(B^m)`
   coefficients; generic targets have full support and maximal total degree.
   Required budgets are `C_rej <= B^{o(1)}` for `m=5` (and `C_rec <= B^{1+o(1)}`
   for `m=5/6`), whereas the natural certificate object has size
   `B^5=n^{5/6}` (`m=5`) or `B^6=n` (`m=6`), and even MITM needs `B^3`.
2. **Macaulay/quotient dimension.** No certificate or distinguishing invariant
   exists below degree `B`; at degree `B` matrix dimension is `Theta(B^m)`.
   Sparse/black-box rank cannot evade `Omega(B^m)` for dense `g_S` multiples;
   no structured fast inverse/norm in `<=B^{1+o(1)}` or `B^{o(1)}` is known.
3. **Sparse Nullstellensatz has no sub-`B^m` support theorem here.** The
   reciprocal function on `S^m` is generically dense; sparse high-degree
   representatives expand under reduction; finding any sparse certificate is a
   combinatorial interpolation/search problem. Interval `S` gives dense
   `g_S`; only special multiplicative-subgroup `S` is sparse in `g_S`, without
   shrinking `A_S`/`U_T` typical support.
4. **Randomized one-sided rejection is information-theoretically blocked** by
   the `G=B^m` product-of-fields coordinate structure: unit vs single-zero
   functions differ at one coordinate; random grid sampling sees no zero for a
   unit and misses sparse zeros of reachable targets unless it makes
   `Omega(B^m/s_T)=Omega(B^m)` queries.
5. **Batching gives no compression.** CRT decomposes a batch certificate into
   `N` independent certificates (coefficient size `N*B^m`); a mixed batch has
   reachable targets, so no all-target unit certificate exists; the symbolic
   eliminant has degree `Theta(n)`/`Theta(B^m)`, matching prior negative batch
   experiments.
6. **Rejection does not imply recovery.** Fixed-`S` unit certificate is not a
   decision oracle for arbitrary subsets; self-reduction would require such an
   oracle (and `5SUM`/`6SUM`-type conditional barriers rule out `B^{o(1)}`
   arbitrary-subset decisions). With free rejection but MITM recovery the
   total for `B` relations is `B^4=n^{2/3}` (worse than rho), so a sub-`B^3`
   recovery mechanism is also needed.

**What evidence would refute this negative verdict (and would be a
breakthrough).**

* A family of unreachable targets/factor bases (valid for generic prime-order
  prime-field curves, or a useful non-negligible family) with a unit
  certificate (or Macaulay/quotient certificate) having a **description/**
  **support of size `<= B^{1+o(1)}`** (or `<= B^{o(1)}` for `m=5` rejection)
  that can be found/verified without enumerating `S^m` or solving a `Theta(B^m)`
  system — e.g. a proven sparse Nullstellensatz construction exploiting Semaev
  or interval structure.
* A structured algorithm deciding whether `F_T` is a unit in `A_S` in time
  `B^{o(1)}` (`m=5`) or `B^{1+o(1)}` (`m=5/6`), or a sub-`B^3`/sub-`B^m`
  Macaulay rank/unit test (including a structured fast norm/inverse in
  `A_S` or split pair-sum algebra).
* A randomized one-sided (coRP) rejection test with `o(B^m)` samples/queries
  that beats the sparse-zero/unit indistinguishability obstruction, or a
  batched certificate compressing `Theta(B^2)` targets below `B^m` total
  coefficients.
* A self-reduction from fixed-`S` rejection certificates to arbitrary subsets
  in `B^{o(1)}` per query (or a direct `B^{1+o(1)}` recovery decomposition
  algorithm for the rare successes, under any assumption), together with the
  rejection side, yielding total `n^{1/3+o(1)}`.
* Conversely, larger-`B` toy/experimental data showing canonical inverse
  support or minimal certificate support/degree scaling strictly below
  `Theta(B^m)` (not just small-field coefficient cancellations), or a lower
  bound proof that generic sparse certificates require `Omega(B^{m-o(1)})`
  terms, would confirm and strengthen the obstruction.

**Bottom line:** absence of a bounded Semaev decomposition can be phrased and
certified exactly as a unit/Nullstellensatz certificate, and its *degree* is
low (`O(B)`), but current methods see only dense `Theta(B^m)` certificates and
at least `Omega(B^m)` representation/dimension cost (or `B^3` MITM, or
`B^{m-1}` elimination), missing the required `B^{o(1)}` rejection and
`B^{1+o(1)}` recovery budgets by powers of `B`. No `O(n^{1/3})` algorithm is
claimed; the frontier status is unchanged.

## Audit qualifications (from `INCONSISTENCY_CERTS_AUDIT.md`)

The independent audit reproduced the toy and confirmed the accounting,
unit equivalence, `D_min` theorem, and negative verdict, but records these
scope corrections:

1. **“No distinguishing invariant below degree `B`”** is proved only for
   *unit certificates / Macaulay quotient representations*, not for all
   possible quotient-ring structured invariants.
2. **`Omega(B^m)`** is a lower bound on dense representation/Macaulay matrix
   size and linear-algebra work, not on universal decision complexity:
   elimination-style tests can use `O~(B^{m-1})` storage/work. Neither bound
   reaches the required `C_rej<=B^{o(1)}`.
3. **Sparse Nullstellensatz** support bounds/full-support typicality and
   batched “no compression” statements are heuristic/evidence-based, not
   unconditional theorems.
4. The black-box **`Omega(B^m)` sampling bound** does not rule out structured
   algebraic tests, and the phrase “one-sided soundness” should be read as
   the stated false-positive/sampling requirement, not a formal one-sided
   test definition.
5. The §1 phrase **`sub-B^3 recovery`** should be read as
   `C_rec<=B^{1+o(1)}` (or at least `<B^2` to beat rho), matching the exact
   budget derivation.
6. **“Density not degree”** is interpretive, supported only by tiny-grid
   evidence; the degree theorem itself is exact.
7. Large-prime variants are outside the fixed-`S` scope of the theorem and
   remain unaddressed; they do not revive the fixed-`S` certificate bound.

Bottom line unchanged: no cheap asymptotic rejection certificate; no
`O(n^{1/3})` algorithm is claimed or implied.
