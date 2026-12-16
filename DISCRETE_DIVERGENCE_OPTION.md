# Discrete divergence certificates — smallest falsifiable toy study (Priority 1)

**Scope and status.** Exact algebra and a deterministic, full-orbit toy diagnostic for
Priority 1 of `CODEX_NEXT_IDEAS_4.md` (discrete divergence certificates on prime-order
ordinary prime-field ECDLP). This is **diagnostic only**, uses full orbit arrays to
evaluate functions on all `n` points, and is **not** an ECDLP solver. **No
`O(n^(1/3))` or other sub-rho algorithm is claimed.** New files only:
`DISCRETE_DIVERGENCE_OPTION.md`, `discrete_divergence_toy.py`,
`discrete_divergence_output.txt`; no existing file was modified.

**Reproduction.** From `workspace`:

```text
python discrete_divergence_toy.py > discrete_divergence_output.txt
```

Run with Python 3.13.14 on Windows, deterministic seed `20261215`, exit code 0.
The recorded run took **39.09 s** (the same script took 31.08 s on an earlier run;
runtime varies by machine load; all numeric results are deterministic). The exact
fixture table, commands, counts, ranks, controls and verdict are in
`discrete_divergence_output.txt`.

---

## 1. Exact algebra

Let `E/F_p` have prime order `n` (all fixtures have odd prime `n`), let `G` be a
generator, `Q=[k]G`, `0 ≤ k < n`. Write the group additively (identity `O`), and
identify `E(F_p) ≅ Z/nZ` via `[m]G ↔ m`. Functions are `u,v : E(F_p) → F_n`;
coefficients and all sums are in `F_n = Z/nZ`. For `A ∈ E(F_p)` define

```text
(D_A f)(P) = f(P - A) - f(P).
```

### 1.1 Recovery identity

**Proposition.** If `D_G u = D_Q v`, then

```text
U := sum_P u(P) ≡ k · sum_P v(P) =: k V   (mod n).
```

Consequently, if `V ≠ 0`, then `k = U V^{-1} mod n`.

**Proof 1 (stated in Priority 1; summation by bijection).** Let `ℓ(P) ∈ Z/nZ`
be the mathematical discrete logarithm `P=[ℓ(P)]G` (`ℓ(O)=0`, `ℓ(G)=1`,
`ℓ(Q)=k`). Since `A=G` or `Q` is a nonzero point and `n` is prime, `A` generates
the group, so `P ↦ P-A` permutes `E(F_p)`, with `ℓ(P-A)=ℓ(P)-ℓ(A)`. Then

```text
sum_P ℓ(P) (D_A u)(P)
  = sum_P ℓ(P) u(P-A) - sum_P ℓ(P) u(P)
  = sum_R (ℓ(R+A)-ℓ(R)) u(R)
  = ℓ(A) sum_R u(R).
```

Applying this to `D_G u = D_Q v`, with `ℓ(G)=1` and `ℓ(Q)=k`, gives
`1·U = k·V`. ∎

**Proof 2 (direct, without naming `ℓ`).** Both sides are identities in the group
algebra; the same telescope around the `G`-cycle and `Q`-cycle gives the result.
The script checks `U = k V` exactly on a basis of the full kernel for every toy
target and every dictionary kernel (column `identity_ok=True` throughout).

The scalar `k` disappears from the certificate equation itself; it is recovered
only by dividing the two masses. **This is necessary and sufficient**: any
`(u,v)` satisfying `D_G u = D_Q v` with `V ≠ 0` is an exact certificate for `k`.

### 1.2 Ranks, exceptional cases, and kernel/gauge structure

Let `D_A : F_n^n → F_n^n` be the linear map `f ↦ D_A f`; identify functions
with coefficient vectors in `F_n^n`.

* **`A ≠ O`.** Since `n` is prime and `A ≠ O`, the translation `P ↦ P-A` is a
  single `n`-cycle on `E(F_p)`. Hence `ker D_A = ⟨1⟩` (constant functions, dim 1),
  `rank D_A = n-1`. Every `D_A f` has `sum_P (D_A f)(P)=0`, so
  `im D_A ⊆ Z := {w : sum_P w(P)=0}`; both spaces have dimension `n-1`, hence
  `im D_A = Z`.
* **Exceptional `A = O`.** `D_O = 0`, `rank D_O = 0`, `im D_O = {0}`. In
  particular `D_G` has rank `n-1` (because `G ≠ O`), while `D_Q` has rank `n-1`
  for `Q ≠ O` and rank `0` for the exceptional target `Q=O` (`k=0`).
* **Commutation.** `T_A f(P)=f(P-A)` commutes for different `A`, so
  `D_G D_Q = D_Q D_G`.
* **Rank and nullity of `A = [D_G | -D_Q]`.** The map
  `(u,v) ↦ D_G u - D_Q v` has image `im D_G = Z` of dimension `n-1` for **every**
  `Q` (including `Q=O`, since the `D_Q` block adds only elements of `Z` and
  `D_G` alone already has rank `n-1`). Therefore, for `n` prime and `G≠O`,

  ```text
  rank [D_G | -D_Q] = n-1,      dim ker [D_G | -D_Q] = 2n-(n-1) = n+1.
  ```

* **Gauge/common-potential family.** Define

  ```text
  K0 = { (D_Q h, D_G h) : h : E(F_p) → F_n }.
  ```

  Translations commute, so `K0` is contained in the kernel. The map
  `h ↦ (D_Q h, D_G h)` has kernel `{constants}` (dim 1) for every `Q` (including
  `Q=O`, where `D_Q=0` and `D_G h=0 ⇔ h constant`), so `dim K0 = n-1` and
  `dim(ker / K0) = 2`.

* **Exact kernel parametrization.** Let `1` be the all-ones function and let
  `u_k = 1_{ {O,G,...,[k-1]G} }` be the length-`k` path indicator (empty for
  `k=0`), and `δ_O` the point mass at `O`. Directly,

  ```text
  D_G u_k = D_Q δ_O   ( = δ_Q - δ_O ).
  ```

  For `Q ≠ O` every kernel element has the unique-up-to-`h→h+const` form

  ```text
  (u,v) = ( D_Q h + a·1 + c·u_k ,  D_G h + c·δ_O ),
          h ∈ F_n^n, a,c ∈ F_n,   h modulo constants.
  ```

  **Proof of converse.** Given `(u,v)` in the kernel, put `c = sum v`. Then
  `v - c δ_O` has sum `0`, hence lies in `Z = im D_G`, say `v - c δ_O = D_G h`.
  Now `D_G(u - D_Q h - c u_k) = D_Q(v - D_G h - c δ_O) = 0`, so
  `u - D_Q h - c u_k = a·1` for some `a`. ∎

  The parameter count is `(n-1)+1+1=n+1`. Masses are `U = c k` (since
  `sum a·1 = a n = 0` in `F_n`) and `V = c`. The gauge `K0` is `a=c=0`; the
  zero-mass kernel (`c=0`) is `K0 ⊕ ⟨(1,0)⟩` (dimension `n`; the constant-`u`
  vector `(1,0)` is not in `K0` because `(1,0)=(D_Q h,D_G h)` would give
  `D_G h=0 ⇒ h` constant `⇒ D_Q h=0`). Thus the `V`-mass functional has rank 1
  on the kernel, the quotient `ker(V)/K0` has dimension 1 (represented by
  `(1,0)`, zero mass), and the quotient `ker/K0` has dimension 2: one
  zero-mass direction and one **informative path direction** (e.g.
  `(u_k,δ_O)`, masses `U=k,V=1`). This corrects any temptation to place both
  quotient directions at zero mass: constants `1` have mass `n=0` in `F_n`, so
  `(1,0)` and `(0,1)` are dependent modulo `K0` — indeed for
  `h([m]G)=-k^{-1}m` one has `(D_Q h,D_G h)=(1,k^{-1}·1) ∈ K0`.

* **Exceptional `Q=O` (`k=0`).** `D_Q=0`, `rank D_Q=0`, `u=a·1` and `v` arbitrary;
  the same parametrization with `u_k=0` covers it (`v=D_G h+cδ_O`). The kernel
  still has dimension `n+1`, `rank[D_G|-D_Q]=n-1`, `dim K0=n-1`,
  `dim(ker/K0)=2`, `V=c`, `U=0`, so `k=U/V=0` when `V≠0`. The exception is only
  the rank of the `D_Q` block. `Q=O` is a trivial known target, not an attack.
* **`n` prime and additive notation assumptions.** Primality is used so that any
  nonzero `A` generates the whole group (single cycle, rank `n-1`). For composite
  `n` or `Q` in a proper subgroup, `ker D_Q` is larger (functions constant on
  `Q`-cosets), ranks drop, and the dimension formula changes; not studied here.
  All fixtures have odd prime `n`, so `2` is invertible modulo `n`
  (`inv2=(n+1)/2`).

### 1.3 Dimension verification at small toys

`discrete_divergence_toy.py` builds the full `n×n` matrices `D_G,D_Q` on
`E11_13` (`n=13`), `E17_11` (`n=11`) and `T101` (`n=107`), plus `Q=O`, and
verifies all assertions. Excerpts (`k` primary = `floor(0.381 n)`):

| fixture | n | k | rank D_G | rank D_Q | rank D_O | rank A | nullity | gauge | quotient | info_dim | ker(V) | ker(V)/gauge | k_rec |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E11_13 | 13 | 4 | 12 | 12 | 0 | 12 | 14 | 12 | 2 | 1 | 13 | 1 | 4 |
| E17_11 | 11 | 4 | 10 | 10 | 0 | 10 | 12 | 10 | 2 | 1 | 11 | 1 | 4 |
| T101 | 107 | 40 | 106 | 106 | 0 | 106 | 108 | 106 | 2 | 1 | 107 | 1 | 40 |
| E11_13 | 13 | 0 (`Q=O`) | 12 | 0 | 0 | 12 | 14 | 12 | 2 | 1 | 13 | 1 | 0 |
| E17_11 | 11 | 0 (`Q=O`) | 10 | 0 | 0 | 10 | 12 | 10 | 2 | 1 | 11 | 1 | 0 |
| T101 | 107 | 0 (`Q=O`) | 106 | 0 | 0 | 106 | 108 | 106 | 2 | 1 | 107 | 1 | 0 |

For all rows `identity_ok=True` (`U=kV` on every nullspace basis vector) and
`path_ok=True` (the explicit path `u_k,δ_O` satisfies `D_G u_k = D_Q δ_O` and
`U/V=k`). The predicted dimensions `rank D_A=n-1`, `nullity=n+1`, `gauge=n-1`,
`quotient=2`, `ker(V)=n`, `ker(V)/gauge=1` hold exactly in every non-exceptional
row and in the `Q=O` rows (with `rank D_Q=0`).

**Translation-invariant dictionary structural check.** Over `F_n` with `n` prime,
`T_G` has minimal polynomial `(t-1)^n`; every `T_G`-invariant subspace of
dimension `m` is an ideal `(T_G-I)^r` with `r=n-m`. For `r≥1` it lies in the
zero-sum subspace `Z`, so **all masses are identically zero**, no informative
kernel can exist, the kernel of `[D_G|-D_Q]` on `F×F` has dimension `m+1`, and
the gauge intersection `K0∩(F×F)` has dimension `m` (extra zero-mass direction
`(1,0)`). Verified for `F=Z` (all zero-sum functions, `m=n-1`):

| fixture | n | dim F=m | rank A | nullity | gauge | extra | inc_v |
|---|---:|---:|---:|---:|---:|---:|---:|
| E11_13 | 13 | 12 | 11 | 13 | 12 | 1 | 0 |
| T101 | 107 | 106 | 105 | 107 | 106 | 1 | 0 |

---

## 2. Toy design and tested families

All computations are exact over `F_n` using integer modular arithmetic. The
script builds the full point orbit `pts[m]=[m]G` for each fixture (`n` distinct
points, `O` at index 0), which is the **diagnostic-only** part. Every tested
function is nonetheless defined from public point coordinates/group law and
`G,Q`; the full orbit index is used only to evaluate arrays and solve the toy
system. Fixture parameters verified by direct point count `#E(F_p)`:

| fixture | p | a | b | n=#E | G | primary k=floor(.381n) | secondary k=floor(.271n) |
|---|---:|---:|---:|---:|---|---:|---:|
| E11_13 | 11 | 1 | 6 | 13 | (2,4) | 4 | — |
| E17_11 | 17 | 2 | 6 | 11 | (1,3) | 4 | — |
| T101 | 101 | 59 | 6 | 107 | (78,4) | 40 | 28 |
| T211 | 211 | 166 | 158 | 227 | (155,121) | 86 | 61 |
| T1009 | 1009 | 1 | 14 | 1013 | (0,425) | 385 | 274 |
| T2003 | 2003 | 896 | 1219 | 2039 | (1,46) | 776 | 552 |
| T3001 | 3001 | 1159 | 1467 | 3019 | (1,714) | 1150 | 818 |
| T4001 | 4001 | 2763 | 1486 | 3917 | (3,1329) | 1492 | 1061 |

`n` prime, `G` on the curve, `[n]G=O`, `#E=n` and distinct orbit length all
checked for every row.

### 2.1 Tested families

For a dictionary `F=(f_1,...,f_M)`, form the `n × 2M` matrix over `F_n`

```text
A = [ D_G F | -D_Q F ],      m_v = (0,...,0, sum f_1,...,sum f_M).
```

The **decisive rank test** is `rank([A; m_v]) > rank(A)`; equivalently some
kernel coefficient vector `(α,β)` has nonzero `V = Σ β_j sum f_j`. The script
also reports `rank([A;m_u])`, checks `U=kV` on every nullspace basis vector,
computes the restricted gauge dimension `g = dim(K0 ∩ (F×F))` by solving
`D_Q h = u` for a basis of `F∩Z` and testing `D_G h ∈ F`, and reports
`extra_nullity = nullity - g`. An informative certificate is explicitly
reconstructed (`u=Apply F α`, `v=Apply F β`), checked for `D_G u = D_Q v` and
`U=kV`, and `k_rec=U/V` is compared with the fixture target.

* **BASELINE_MASK** (reproduction of Codex diagnostic): for
  `M=ceil(n^(1/3))`, `f_j(P)=1{(y(P)+j x(P)) mod p ≤ floor(p/2)}` for affine
  `P`, `f_j(O)=1`, `0≤j<M`.
* **INV1** (involution-oriented signed partitions): for centers
  `R ∈ {O,G,Q,G+Q,G-Q}` and the tie-free coordinate ordering `lex_xy`, define
  `a_{R,c}(P)=+1` if `c(P)<c(R-P)`, `-1` if `c(P)>c(R-P)`, `0` if
  `P=R-P`, plus one `δ_{F_R}` correction per fixed point with known mass 1.
  Since `I_R(P)=R-P` pairs all non-fixed points and has the unique fixed point
  `F_R=[inv2]R` (`inv2=(n+1)/2`), `sum a_{R,c}=0` and `sum δ_{F_R}=1`; exactly
  `M=10` functions (`5` comparisons + `5` distinct corrections).
* **INV2**: same centers and corrections, with four tie-free orderings
  `lex_xy`, `lex_yx`, `lin1_xy` (key `((y+x) mod p, x)`), `lin2_xy`
  (`((y+2x) mod p, x)`); `M=24` after deduplication of one duplicate function.
* **INV_T** (multiple translated involutions):
  `a_{R,c}(P-A)` for `R∈{O,G,Q,G+Q,G-Q}`, `c=lex_xy`, `A∈{O,G,Q}`, mass 0,
  plus `δ` at every distinct fixed point `F_R+A` (involution center in `P`
  is `R+2A`) with mass 1; `M=29`.
* **COUPLED_CMP** (target-coupled comparisons using translates): for pairs
  `(A,B)` in `{(G,Q),(G,G+Q),(G,G-Q),(Q,G+Q),(Q,G-Q),(O,G),(O,Q)}` and
  orderings `lex_xy,lin1_xy`, let
  `s(P)=sign(c(P-A)-c(P-B))` and
  `f(P)=s(P)-s(A+B-P)`. Then `f(I_{A+B}(P))=-f(P)` and the unique fixed point
  `(A+B)/2` contributes 0, so `sum f=0`; add `δ` at each midpoint (mass 1).
  `M=20`.
* **COORD_PART** (signed coordinate partitions with computed corrections):
  for `L_j(P)=(y+jx) mod p`, `j∈{1,2,3}`, thresholds
  `t∈{p//3,p//2}`, define `s_{j,t}(P)=+1` if `L_j(P)≤t`, `-1` otherwise for
  affine `P`, and `s_{j,t}(O)=+1`. The `O` assignment is the explicit
  exceptional correction, and boundary points `L=t` are included in the `≤`
  side. The mass is computed publicly from the curve equation,
  `2 N_aff - (n-1) + 1 (mod n)`, where `N_aff` counts affine curve points
  with `L_j≤t` in `O(p)` field operations without any discrete log; it is
  asserted equal to the orbit sum for every slab. Include translations
  `s(P-A)`, `A∈{O,G,Q}` (mass unchanged), and `δ_exc` at `O,G,Q` (mass 1).
  `M=21`. Example T101 public counts `(j,t,N_aff,#L=t,known_mass)`:
  `(1,33,35,1,72),(1,50,55,0,5),(2,33,34,0,70),(2,50,52,1,106),
  (3,33,35,1,72),(3,50,53,0,1)`. All known-mass checks passed
  (`mass_bad=0`, e.g. T101 `INV2`: 24 checked, `INV_T`: 29, `COUPLED_CMP`: 20,
  `COORD_PART`: 21, `ALL`: 76).
* **ALL**: deduplicated union of INV2, INV_T, COUPLED_CMP, COORD_PART;
  18 duplicates skipped, `M=76`.

### 2.2 Results: baseline and coupled families

**BASELINE_MASK** reproduces the Codex negative diagnostic exactly: **12/12
full column rank** over six fixtures × two targets:

| fixture | n | M | cols=2M | rank (both k) | nullity | inc_v |
|---|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 5 | 10 | 10 | 0 | 0 |
| T211 | 227 | 7 | 14 | 14 | 0 | 0 |
| T1009 | 1013 | 11 | 22 | 22 | 0 | 0 |
| T2003 | 2039 | 13 | 26 | 26 | 0 | 0 |
| T3001 | 3019 | 15 | 30 | 30 | 0 | 0 |
| T4001 | 3917 | 16 | 32 | 32 | 0 | 0 |

**Coupled families** (primary target `k=floor(0.381n)`; tables list
`rank(A)/nullity/gauge/extra/inc_v`, all `identity_ok=True`, `mass_bad=0`):

| family | M | cols | T101 n=107 | T211 n=227 | T1009 n=1013 | T2003 n=2039 | informative? |
|---|---:|---:|---|---|---|---|---|
| INV1 | 10 | 20 | 20/0/0/0/0 | 20/0/0/0/0 | 20/0/0/0/0 | 20/0/0/0/0 | none |
| INV2 | 24 | 48 | 48/0/0/0/0 | 48/0/0/0/0 | 48/0/0/0/0 | 48/0/0/0/0 | none |
| INV_T | 29 | 58 | 48/10/10/0/0 | 48/10/10/0/0 | 48/10/10/0/0 | 48/10/10/0/0 | none (all gauge) |
| COUPLED_CMP | 20 | 40 | 40/0/0/0/0 | 40/0/0/0/0 | 40/0/0/0/0 | 40/0/0/0/0 | none |
| COORD_PART | 21 | 42 | 35/7/7/0/0 | 35/7/7/0/0 | 35/7/7/0/0 | 35/7/7/0/0 | none (all gauge) |
| ALL | 76 | 152 | **106/46/39/7/1** | 126/26/21/5/0 | 126/26/21/5/0 | 126/26/21/5/0 | **T101 only** |

Secondary target (`k2`: T101 28, T211 61, T1009 274): INV2 rank 48/nullity 0;
INV_T rank 47/nullity 11 (T101) or 48/nullity 10 (T211,T1009), always
gauge=nullity, extra=0, `inc_v=0`; COUPLED_CMP rank 40/nullity 0; COORD_PART
rank 35/nullity 7, gauge 7; all `inc_v=0`. No compact family had a nonzero-mass
kernel on any fixture/target. **Kernel nonempty ≠ informative kernel**:
INV_T and COORD_PART have nontrivial kernels (10 and 7 zero-mass gauge
dimensions) while the rank test stays at 0.

**Critical honest finite-size finding: T101 ALL.** On T101 alone, the union
dictionary `M=76`, `cols=152` gives `rank(A)=106=n-1`, `nullity=46`,
`gauge=39`, `extra_nullity=7`, `rank([A;m_v])=107 > 106`, and a genuine exact
informative certificate with `U=4`, `V=75`, `U/V=40=k`, `|supp u|=106`,
`|supp v|=105`, `nnz_coeffs=106`, `cert_ok=True`. This is **not** a compact
certificate; it is forced by linear dimension:

* All columns of `A` lie in the zero-sum subspace `Z` of dimension `n-1`, so
  `rank(A) ≤ n-1` and `nullity ≥ 2M-(n-1)`. For T101 `M=76 > n/2`, so
  `2M-(n-1)=46`; the observed rank hits the row bound `n-1`.
* **Prefix sweep** of ALL on T101 (fixed order):
  `M=20: rank40 null0`; `M=40: rank73 null7 gauge7 extra0 inc0`;
  `M=53: rank90 null16 gauge13 extra3 inc0`;
  `M=54: rank90 null18 gauge14 extra4 inc0`;
  `M=60: rank100 null20 gauge15 extra5 inc0`;
  `M=65: rank106 null24 gauge17 extra7 inc_v=1 k_rec=40`;
  `M=70`/`M=76`: rank106, `inc_v=1`, `k_rec=40`. Informative appears only after
  rank saturates at `n-1=106`, at linear dictionary size `M≥65` (0.61n).
* **Generic random-mask threshold control** (full orbit, 3 deterministic trials):
  on T101, `M=53` (`2M=106=n-1`): 0/3 informative, rank 106, nullity 0;
  `M=54` (`2M=108`): **3/3 informative**, rank 106, nullity 2, all `k_rec=40`.
  On T211, `M=113` (`2M=226=n-1`): 0/3, rank 226, nullity 0; `M=114`
  (`2M=228`): **3/3 informative**, rank 226, nullity 2, all `k_rec=86`.
  Thus generic random Boolean masks already recover `k` with full orbit arrays
  once `2M>n-1`; the mechanism succeeds unchanged under generic random encoding.
* On the larger fixtures with the same `M=76<n/2` (T211, T1009, T2003), ALL has
  `rank=126`, nullity 26 = gauge 21 + extra 5, and `inc_v=0`; no informative
  vector appears.

This is dense linear algebra on an explicit orbit array with linear dictionary
dimension: it triggers stopping rules 2 (essentially full-dimensional
dictionary), 3 (explicit orbit traversal required), and 5 (generic random
encoding succeeds identically), not an algorithmic improvement.

---

## 3. Controls

Unless noted, controls use primary targets on T101, T211, T1009; all exact
checks passed (`identity_ok=True`).

| control | setup | observed result |
|---|---|---|
| random point encoding (masks) | `M=ceil(n^(1/3))` random Boolean masks, density 1/2 | T101 M5 rank10/null0; T211 M7 rank14/null0; T1009 M11 rank22/null0; inc_v=0 |
| random orderings | 4 independent random tie-free orderings replacing coordinate orderings in INV2-style family, `M=25` | rank50/null0, gauge0, inc_v=0 on all three fixtures |
| negation-compatible random encoding | 4 random total orderings respecting pairs `{P,-P}` and `O` smallest; same involution family, `M=25` | rank50/null0, gauge0, inc_v=0 on all three fixtures |
| generator change | `G'=[7]G`, same `k`, `Q'=[k]G'`; BASELINE + INV2 + INV_T + COUPLED_CMP + COORD_PART | rank/nullity/gauge profiles identical to primary table (e.g. T101 INV_T 48/10/10, COORD_PART 35/7/7), all `inc_v=0`, no recovery |
| random target | same `G`, deterministic random `k'` (T101 25, T211 22, T1009 753) | identical profiles, all `inc_v=0`, no recovery |
| planted common-potential | base INV1 (`M=10`, rank20,null0) plus random `h`, add `u=D_Q h`, `v=D_G h` (both zero mass) | M12 cols24 rank23 **nullity1 gauge1 extra0 rankAv23 inc_v=0** on all three: kernel grows by exactly the planted gauge vector, informative remains zero |
| planted informative path | base INV1 plus `u_k=1_{0..k-1}` (mass `k`), `v=δ_O` (mass 1) | M11 cols22 rank21 **nullity1 gauge0 extra1 rankAv22 inc_v=1**, `k_rec` = true 40/86/385; recovered `U=k,V=1`, `|supp u|=k`, `|supp v|=1`, `nnz_coeffs=2`, `cert_ok=True` |
| planted informative variants | scaled shifted path: `v=c·δ_A`, `u=c·1_{A..A+Q}` | T101 A=97 c=82 U=70 V=82 ratio 40=true; T211 A=193 c=163 U=171 V=163 ratio 86=true; `D_G u=D_Q v` checked |

The planted common-potential and planted path controls cleanly distinguish
“some kernel vector found” (nullity>0, info=0, gauge increments) from an
informative kernel (nullity>0, `rank([A;m_v])>rank(A)`, ratio recovers `k`).
The negative families and random/negation-compatible controls show no
coordinate-specific informative structure at sub-linear dictionary size.

---

## 4. Cost accounting and classification

Following the common accounting standard (Priority 1 / §3 of
`CODEX_NEXT_IDEAS_4.md`), with `d=M` independent function descriptions, `B=n^{1/3}`:

```text
T_total = C_family + C_mass
          + ( C_generation + C_solve + C_decode + C_verify ) / s,
```

where `s` is the success probability per independent attempt.

* **Matrix construction is `Ω(n d)`.** Evaluating each of `d` functions on all
  `n` points and applying `D_G`/`D_Q` costs at least `n d` field operations; the
  explicit matrix `A` has `n` rows and `2d` columns, so storing it costs
  `Θ(n d)` field elements (`n` points and orbit arrays also cost `Θ(n)` group/
  field storage). Even computing the masses `sum f_i` naively costs `Ω(n d)`.
  For a deployable `O(n^{1/3+o(1)})` mechanism, `C_family` and `C_mass` must be
  computable **symbolically/publicly without visiting the whole orbit** (for
  example, our involution/coupled masses are known 0/1 analytically, and the
  coordinate-slab masses are `O(p)` public character counts; the latter is
  still linear in `p` and would need a sublinear point-count method at scale).
* **Dense elimination limit `d ≤ n^{1/9+o(1)}`.** Dense cubic elimination on
  `d` unknowns costs `d^3`; requiring `d^3 ≤ n^{1/3+o(1)}` gives
  `d ≤ n^{1/9+o(1)}` (Codex common-accounting table). In the explicit
  `n×2d` formulation the cost is even worse: classical dense rank/elimination
  costs `O(n d^2)` field operations (with fast matrix multiplication
  `O(n d^{ω-1})`; `ω≈2.37..3`), and `Ω(n d)` matrix generation already
  exceeds `n^{1/3}` for **any** `d≥1`, because `n > n^{1/3}`. Streaming rows
  reduces memory to `O(d^2)` field elements (plus combinations) but not the
  `O(n d^2)` time. Thus the explicit orbit-matrix approach is **diagnostic
  only**, regardless of `d`.
* **Symbolic compact certificate requirement.** To be deployable, one needs
  (i) `d` function descriptions and masses in `O(polylog)` or at most
  `n^{1/3+o(1)}` cost, (ii) the `n` equations of `D_G u = D_Q v` generated or
  certified symbolically/compactly (random sampling alone cannot certify exact
  equality everywhere when violations may be rare; algebraic/symbolic identity
  or a complete generating set for the constraints is needed), and (iii) a
  `d`-unknown solve within `d≤n^{1/9+o(1)}` for dense elimination (or a
  faster structured solve). None of the tested families supplies (i)–(iii).
* **Attempts `s` and verification.** Deterministic families have `s=1` and no
  retry savings. Random dictionaries at threshold `M≈n/2` have `s≈1` but
  `M` linear, so `C_equations` is `Ω(n^2)` and the full method costs
  `Ω(n^3)` dense (worse than rho). Any random family with small `M` and success
  probability `s` must charge `C_generation/s`; final scalar verification
  `[k_rec]G=Q` costs `O(log n)` group operations (a few `O(log^3 p)` bit
  operations) and can reject false candidates cheaply, but does not fix a false
  certificate. Decoding `k_rec=U V^{-1} mod n` costs `O(d)` field operations
  plus one modular inverse. Toy verification additionally checks full array
  equality `D_G u = D_Q v` at `O(n d)` cost.
* **Memory.** Full orbit arrays/functions: `O(n)` points plus `O(n d)` field
  elements; matrix `A`: `O(n d)`; our elimination basis keeps `O(n d)` entries
  (plus `O(d^2)` coefficient combinations). Streaming avoids `O(n d)` matrix
  storage at `O(d^2)` memory but retains `O(n d^2)` time.
* **Preprocessing.** In this toy, orderings/keys (`O(n log n)` sorting) and
  public coordinate counts (`O(p)` per slab) are built per curve/target; no
  precomputed reusable table bypasses the orbit traversal. Generator/target
  controls rebuild the dictionary and confirm no hidden reusable preprocessing
  advantage.

**Classification of components.**

| component | classification |
|---|---|
| exact modular arithmetic, full `D_G,D_Q` dimension checks, kernel/gauge/rank tests, certificate ratio checks | **executable exact toy** (`discrete_divergence_toy.py`) |
| full orbit arrays `pts[m]=[m]G`, explicit `n×2M` matrix, dense elimination | **diagnostic-only** (requires known full orbit/labels) |
| planted controls (`h`, planted path, shifted scaled path) | **oracle/brute-force** (use known `k` or constructed `h`) |
| threshold random-mask controls and ALL prefix sweep | **diagnostic/brute-force** full-orbit dense linear algebra |
| symbolic compact certificate + sublinear mass/symbolic equations | **not implemented**; required for any real speedup |
| final scalar verification `[k_rec]G=Q` | cheap exact verification (not a solver) |

---

## 5. Stopping rules and verdict

Per-family stopping rule (Priority 1 §Stopping rule):

| family | observed across fixtures/targets | rule triggered | disposition |
|---|---|---|---|
| BASELINE_MASK | 12/12 full column rank; kernel empty | 1 (kernel empty) | **STOP** |
| INV1, INV2, COUPLED_CMP | full column rank, nullity 0, inc_v 0 | 1 (kernel empty) | **STOP** |
| INV_T | nullity 10 = gauge 10, extra 0, inc_v 0 | 1 (all kernel vectors zero mass) | **STOP** |
| COORD_PART | nullity 7 = gauge 7, extra 0, inc_v 0; public mass formula verified | 1 (all kernel vectors zero mass) | **STOP** |
| ALL | informative only on T101 at `M=76=0.71n`, `rank=n-1` saturated; generic random masks succeed at `M=54`; prefix needs `M≥65`; vector support `~n` | 2 (full-dimensional dictionary), 3 (explicit orbit traversal), 5 (generic random encoding succeeds unchanged); no compact representative (4 open/negative) | **STOP as compact certificate candidate** |

**Overall verdict (negative, honestly reported).** The exact identity
`D_G u = D_Q v ⇒ U=kV` is valid and all dimension/gauge counts
(`rank A=n-1`, nullity `n+1`, gauge `n-1`, quotient 2, one zero-mass class and
one informative class) are verified exactly. The simple Codex mask baseline is
reproduced (12/12 full rank). The genuinely coupled involution-oriented,
multiple-translated-involution, target-coupled-comparison and signed
coordinate-partition families (with known/analytically computed masses and
fixed-point/exceptions corrections) produce **no informative kernel** at
`M≤29` on T101, T211, T1009 and T2003; their nonzero kernels (INV_T and
COORD_PART) are entirely gauge (zero mass). Random, negation-compatible,
generator-change, random-target and planted controls behave as expected, and
planted controls confirm the diagnostic detects informative vectors when one is
present. Among the coupled family dictionaries, the only non-planted informative
vector found is the T101 `ALL` union at linear dictionary dimension `M=76>n/2`,
where linear algebra forces nullity; the generic random-mask threshold controls
likewise produce informative vectors at `M=(n-1)/2+1` (`M=54` on T101, `M=114`
on T211), and both are full-orbit dense linear-algebra artifacts at linear
dictionary dimension, not compact certificates (stopping rules 2, 3, 5).

**No `O(n^(1/3))` or ECDLP solver claim is made.** The small-scale results do
not prove universal impossibility for all conceivable succinct coupled
families; they do show that the natural symmetry/coordinate families proposed
in Priority 1 fail at sublinear dictionary size, and that apparent success at
`2M>n-1` is explained by generic linear dimension with explicit orbit
construction. Any future candidate must supply a compact symbolic certificate
whose construction, masses, equations, solve and verification fit the
`n^{1/3+o(1)}` total budget; nothing in this study does.

### Files delivered (new only)

* `DISCRETE_DIVERGENCE_OPTION.md` (this file)
* `discrete_divergence_toy.py` (exact deterministic toy; assertions all pass)
* `discrete_divergence_output.txt` (run output: command, runtime, fixture
  table, algebra counts, baseline, coupled families, controls, threshold
  control, verdict)

## Audit note (`DISCRETE_DIVERGENCE_AUDIT.md`, PASS with minor corrections)

Negative compact-certificate verdict stands. Temp-copy rerun exit0,236 lines,
51.18s vs recorded39.09s; all numeric/rank/control/verdict lines identical.
Independently verified8 fixtures prime/order/#E=n/[n]G=O, T101 coordinate counts,
small full-space ranks, sign conventions/identity/ranks/nullity/gauge/quotient,
Q=O exception/path certificate/kernel parametrization; baseline12/12 full rank;
coupled counts/ranks; T101 ALL U4/V75/k40 supports106/105; random-mask threshold
0/3 vs3/3; controls; diagnostic-only classification; cost Omega(nd), dense
elimination O(nd^2), d<=n^(1/9+o(1)). Corrections (docs/log, not numerics):
1. Prefix "needs M>=65" only sampled; M55-64,66-69 untested.
2. Dimension forces nullity not nonzero mass; threshold only3/3 trials, soften
   "once 2M>n-1" universal wording.
3. Translation-invariant nullity=m+1/extra1 requires 1<=m<=n-1; fails m=0.
4. Planted path M11 due delta_O already exists as delta_fix[0] in INV1; document dedup.
5. Align stopping-rule labels: ALL rules2/3/5; baseline rule1; do not imply rule4 established.
6. Controls show no observed profile advantage, not proof against all preprocessing;
   clarify necessary/sufficient wording.
