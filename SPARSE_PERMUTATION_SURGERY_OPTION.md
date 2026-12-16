# Sparse surgery on explicitly solvable permutation dynamics (Priority 10, restricted/special-curve track)

**Verdict:** **negative / stopped for the tested natural encodings; no
`O(n^(1/3))` claim.** On the three ordinary prime-order prime-field toys
`T101`, `T211`, `T1009`, every tested natural coordinate rank encoding
(affine/projective lexicographic, Morton/interleaved-bit, bit-reversed Morton,
bit-reversed `x`) into `X = Z/n` has successor disagreement
`r = #{P : phi(P+G) != S(phi(P))}` in `[105, 107]`, `[224, 227]`, `[1007, 1013]`
respectively (for `S(i) = i+1` and `i-1`, and for affine `S(i) = alpha*i` with
`alpha = -1` and primitive root). That is linear in `n`, at the random-cycle
baseline `r ~ n(1-1/n)`, and `22x-101x` above `n^(1/3)` on these fixtures.
Ambient coordinate-compression encodings (`Z/(p^2+1)`, `F_p^2`) with explicit
affine/translation dynamics have `r/n >= 0.998` (almost all points are
exceptions). Only deliberately planted surgery controls achieve small `r`; they
validate the segment-graph recovery mechanism *given* an explicit exception
list, not an admissible construction. The stopping rule (linear disagreement,
inaccessible exception endpoints, hidden conjugacy/indexing) is triggered.

**Scope:** this is deliberately quarantined on the **restricted/special-curve
track** (Priority 10 of `CODEX_NEXT_IDEAS_4.md`). It makes no claim about a
practical prime-field ECDLP algorithm and does not promote anything to the
ordinary track. Full orbit/point tables and full-scan disagreement counts in the
script are **diagnostic only** and explicitly inadmissible as the construction.

Artifacts (new files only; no existing workspace file modified):

- `sparse_permutation_surgery_toy.py` — deterministic executable script.
- `sparse_permutation_surgery_output.txt` — captured output (command, runtime,
  fixtures, all measurements, controls).
- `SPARSE_PERMUTATION_SURGERY_OPTION.md` — this analysis.

Reproduce from `workspace`:

```text
python sparse_permutation_surgery_toy.py > sparse_permutation_surgery_output.txt
```

Measured wall time: script-internal `0.432 s` (`0.555 s` external PowerShell
wall clock including pipeline; Python 3.13.14, Windows 11, seed `20261215`).

---

## 1. Formalization

Let `E/F_p` be an ordinary elliptic curve with prime group order
`n = #E(F_p)`, generator `G`, identity `O`, and translation
`T_G(P) = P + G`, which is a single `n`-cycle on `E(F_p)`.

### 1.1 Encoding, comparison permutation, exceptions

A candidate consists of:

- a finite set `X` with `|X| = n`;
- an **efficiently computable injective** map `phi : E(F_p) -> X` (hence a
  bijection), with computable rank/select or at least computable `phi` and
  `phi^{-1}` on queried points;
- an **explicitly solvable** permutation `S : X -> X` supporting efficient
  `succ_S`, `pred_S`, orbit/cycle indexing, `jump_S(x,t) = S^t(x)`, and
  within-orbit distance queries (jointly cost `C_S` per operation).

Define the induced permutation `T = phi o T_G o phi^{-1}` on `X`; `T` is an
`n`-cycle. The **exception set** (disagreement set) is

```text
E_x = { x in X : T(x) != S(x) },      r = |E_x|,
      = { phi(P) : phi(P+G) != S(phi(P)) }.
```

So `T(x) = S(x)` for every `x not in E_x`, and `T(x) != S(x)` for every
`x in E_x`. The desired condition is **exact successor agreement** on `X \ E_x`
with `r` small and **compactly described** exceptions, not merely approximate
distances.

### 1.2 What "compactly described" and "cheap" must mean

A deployable candidate needs:

1. **`C_phi` cheap**: `phi` and its rank/select have a closed-form/arithmetic
   description evaluated per point in polylog time. Materializing a sorted
   `n`-point table or orbit is not admissible.
2. **`C_S` cheap**: `S`'s successor, predecessor, jump, and orbit-distance
   operations are explicit arithmetic/cycle formulas (or an auxiliary DLP whose
   full cost is charged; favorable auxiliary orders make the result
   restricted-family).
3. **`C_exceptions` cheap**: the set `E_x` and its target values `T(x)` are
   obtainable by an arithmetic/coordinate/class description or an explicit
   compact list built in time `o(n)` (e.g. enumerating `r` arithmetic
   classes). **Discovering `E_x` by examining/sorting all `n` points costs
   `Theta(n)` and disqualifies the construction even if `r` happens to be
   small.** Likewise, if finding the exceptions requires following the orbit or
   solving the DLP, the work is hidden conjugacy/indexing and is circular.

### 1.3 Tautological conjugacy and the rank-rotation clarification

For **any** bijection `phi : E(F_p) -> Z/n`, the permutation `T` is an
`n`-cycle and is conjugate to the rotation `S(i) = i+1 mod n`. The conjugating
bijection is `phi` itself. In particular `r = 0` iff `phi` is the scalar orbit
ordering `phi([j]G) = j + c mod n` for a constant `c` (or a reversal/shift
compatible with `i-1`), because `T(x) = x+1` for all `x` means
`phi(P+G) = phi(P)+1`. Constructing that particular `phi` requires enumerating
the orbit/solving the DLP.

Therefore:

- `S(i) = i+1` on `Z/n` is **not** "scalar multiplication in disguise" and is
  **not** a solution by itself. It is an explicitly solvable rotation on
  *addresses*; `phi` is a public coordinate rank. Whether `r` is small is
  exactly the falsifiable question.
- For a natural public coordinate encoding `phi_ord`, `r` is the number of
  points where the coordinate ordering fails to be the secret orbit ordering in
  successor direction; `r ~ n` is the generic case.
- Note also that `S(i) = i+1` on `Z/n` is a different measurement from the
  interval-pairing monotone-run count of Priority 3 / §140 (`r_run = n - A`
  counts adjacencies of the inverse permutation with `|pi(i+1)-pi(i)|=1`). Both
  are linear on natural orderings, but the quantities are not identical; here
  we always measure exact successor disagreement `r`.

### 1.4 Exact recovery of orbit distance from `r` exceptions (given `E_x`)

**Lemma (segment graph).** Let `S` be known explicitly, and suppose `T` agrees
with `S` outside a known list `E_x = {x_1,...,x_r}` with targets `T(x_i)`.
Since both `T` and `S` are permutations and `T = S` on `X \ E_x`, their images
of `X \ E_x` coincide, so `T(E_x) = S(E_x)`. For each `S`-cycle, cut the
directed edges leaving its exception points. This partitions `X` into at most
`r` (plus untouched `S`-cycles) directed **segments**, each following `S` and
ending at an exception `e`. The successor of the segment end is
`T(e) = S(x)` for a unique exception `x`, i.e. the start of a segment.
Consequently `T` induces a permutation `nextseg` on the segments; each segment
has a known length (`S`-distance from its start to its end, computed in
`O(C_S)`), and the cycles of `nextseg` are exactly the `T`-orbits.

- **Ordered exceptions / segment build:** group the `r` exceptions by `S`-cycle
  and sort by `S`-orbit position; `O(r log r)` comparisons/`C_S` operations,
  memory `O(r)` (plus storing the exception list).
- **Orbit distance:** given `u,v in X`, locate their segments and offsets
  (`O(log r)` with sorted segment starts, or `O(r)` linear scan for toy `r`),
  sum segment lengths along `nextseg` until the target segment is reached
  (`O(r C_jump)` worst case, or `O(log r)` after prefix sums on the segment
  cycle), and add the offset. This returns the exact `t` with `T^t(u)=v`.
- **Predecessor/successor:** `succ_T(x) = T(x)` for `x in E_x`, else
  `S(x)`. `pred_T(y) = S^{-1}(y)` unless `S^{-1}(y) in E_x`, in which case it
  is the unique exception `e` with `T(e)=y`; `O(1)` dictionary lookup (or
  `O(log r)` search).
- **DLP reduction:** with `phi(O)` and `phi(Q)` known, `k` satisfies
  `T^k(phi(O)) = phi(Q) = phi([k]G)`, so

  ```text
  k = dist_T(phi(O), phi(Q)) mod n.
  ```

  One final scalar-multiplication check `[k]G = Q` costs `O(log n)` group
  operations.

The lemma is purely combinatorial and exact; it needs no full orbit table once
`E_x` and the targets `T(x)` are known. It assumes `E_x` is given/constructed
compactly; the cost of doing that honestly is the crux, and every natural
encoding below fails it because `|E_x| = Theta(n)` and computing it requires the
full orbit/coordinate scan.

### 1.5 Distinction from approximate metric localization (already negative, §135)

The multiscale coordinate-metric study (§135,
`MULTISCALE_COORDINATE_METRIC_OPTION.md`) tested whether coordinate metrics
locate `Q` approximately in scalar distance; it found no signal beyond
random-label/encoding controls. Sparse surgery is a different, strictly
combinatorial requirement: **exact** successor identity `T(x)=S(x)` on
`n-r` points, with exact endpoints of the `r` failures. An "almost correct"
metric or even agreement on most *distances* is insufficient: a single wrong
edge changes orbit-distance answers beyond it, and the segment-graph recovery
uses the exact segment lengths and exact exceptional endpoints. Conversely,
small `r` with exact endpoints gives exact orbit distances, not approximate
localization. The negative metric-localization result neither implies nor is
implied by this toy's negative result; both point in the same negative
direction empirically.

---

## 2. Encodings and comparison dynamics tested

Fixtures (same as workspace toy suite; all verified in script by full orbit
enumeration `[j]G`, `0 <= j < n`, distinct with `[n]G=O`; `n` and `p` prime;
nonsingular curve discriminant):

| fixture | `p` | `a` | `b` | `n = #E(F_p)` | `G` | fixture `Q` | `k` with `Q=[k]G` | `n^(1/3)` |
|---|---:|---:|---:|---:|---|---|---:|---:|
| T101 | 101 | 59 | 6 | 107 | (78, 4) | (28, 28) | 37 | 4.7475 |
| T211 | 211 | 166 | 158 | 227 | (155, 121) | (79, 79) | 73 | 6.1002 |
| T1009 | 1009 | 1 | 14 | 1013 | (0, 425) | (779, 357) | 701 | 10.0431 |

In all three `n > p` (`n-p = 6, 16, 4`), so `X` of size `n` cannot be a subset
of `F_p`; an ambient field-arithmetic dynamics must live in a larger ambient
space.

### 2.1 Natural coordinate ranks into `X = Z/n`

`phi(P)` = rank of `P` under a public key ordering (`phi` is a bijection
`E(F_p) -> {0,...,n-1}`), with `S(i)=i+1 mod n`, `S(i)=i-1 mod n`, and affine
`S(i)=alpha*i mod n` for `alpha=-1` (order 2) and `alpha` = smallest primitive
root mod `n` (order `n-1`: `2, 2, 3` for T101/T211/T1009). Orderings tested:

1. `lex_affine_xy`: affine `(x,y)` lexicographic, `O` last.
2. `lex_affine_yx`: affine `(y,x)` lexicographic, `O` last.
3. `lex_projective_xyz`: projective homogeneous `(x:y:1)` lexicographic,
   `O=(0:1:0)` (projective coordinate compression).
4. `lex_projective_zyx`: projective `(Z:Y:X)=(1:y:x)` lexicographic,
   `O=(0:1:0)`.
5. `morton_xy`: interleaved binary digits of `x,y` (MSB-first Morton), `O` last.
6. `bitrev_morton_xy`: bit-reversal of the `2B`-bit Morton integer, `O` last.
7. `bitrev_x_y`: `(B`-bit bit-reversal of `x`, `y)` lexicographic, `O` last.

(`B = ceil(log2 p) = 7, 8, 10`.) These are all public coordinate/bit encodings;
building the sorted rank table is an inadmissible diagnostic `Theta(n log n)`
operation. Note `n` is prime in all three fixtures, so **no nontrivial
CRT/product/mixed-radix decomposition of `Z/n` exists**; product dynamics is
tested only via explicit product-of-cycles controls (§3).

Affine `S(i)=alpha*i` (`alpha != 1`) has a fixed point at `0` and cycles of
length `ord_n(alpha)`. Its explicit orbit distance requires solving a DLP in
the subgroup `<alpha>` of `(Z/n)^*` of order `ord_n(alpha)`; for
`alpha=-1` this is trivial (order 2), for primitive root `alpha` it is a
generic auxiliary DLP of order `n-1` (toy BSGS `O(sqrt n)`, charged). This is a
restricted/auxiliary-order feature, and `r` is still linear.

### 2.2 Ambient coordinate compression and affine/translation dynamics

Because `n > p`, we tested injective embeddings into ambient spaces with
explicitly solvable permutations that need not preserve the curve subset:

- `Z/M`, `M = p^2 + 1`, `phi_amb(P) = x*p + y` for finite `(x,y)` and
  `phi_amb(O) = p^2` (all values `< M`, injective). `S` variants:
  - `amb_ZM_add1`: `S(z) = z+1 mod M` (rotation; explicit distance);
  - `amb_ZM_addp`: `S(z) = z+p mod M` (translation, `gcd(p,M)=1`; explicit
    distance via `p^{-1} mod M`);
  - `amb_ZM_neg1`: `S(z) = 1-z mod M` (involution/affine `alpha=-1`).
- `F_p^2` plus a sentinel for `O`, `phi_amb(x,y)=(x,y)`:
  - `amb_Fp2_shift_x`: `S(x,y)=(x+1 mod p, y)`, sentinel fixed (explicit
    cycle length `p`);
  - `amb_Fp2_coord_neg`: `S(x,y)=(-x mod p,-y mod p)`, sentinel fixed
    (coordinatewise affine involution; not curve negation).

Here `S` is an explicit permutation of the ambient domain but generally does
not map the curve subset into itself, so most points are automatically
exceptions; this tests the prompt's affine `x/y`-modular-arithmetic dynamics on
an ambient coordinate domain and illustrates why ambient affine maps cannot
manufacture sparse exact agreement without preserving the curve subset.

### 2.3 Negative controls

For each fixture, 50 seeded trials each (`SEED=20261215`):

- uniform random permutation `T` vs fixed rotation `S(i)=i+1`:
  `E[r] = n-1 = n(1-1/n)`;
- uniform random `n`-cycle `T` vs fixed rotation `S(i)=i+1` and vs
  `S(i)=i-1`: `E[r] = n - n/(n-1)` (cycle-conditioning term);
- uniform random `n`-cycle `T` vs uniform random permutation `S`:
  `E[r] = n-1`;
- independent uniform random `n`-cycles `T,S`: `E[r] = n - n/(n-1)`.

### 2.4 Positive controls (planted surgery)

- **Rotation `S(i)=i+1` (single `n`-cycle):** choose `r` distinct exceptions
  `x_0,...,x_{r-1}` in `S`-orbit order. Cut `S` at these points into `r` paths
  `Q_k` from `S(x_k)` to `x_{k+1}`. Reconnect by the path permutation
  `sigma(k)=k-1 mod r`, a single `r`-cycle which differs from the original
  cyclic order `k -> k+1` at every `k` for `r >= 3`. Then `T` is a single
  `n`-cycle differing from `S` at exactly the `r` points. Planted for
  `r = 3, 4, 8`.
  - `r = 2` is **impossible** between two `n`-cycles on the same domain: if
    `T,S` agree outside `{x_1,x_2}`, then `T o S^{-1}` is a transposition
    (odd), whereas `sign(T)=sign(S)` for two `n`-cycles. Direct check on T101:
    all `C(107,2)=5671` successor transpositions of `S=+1` yield `0` single
    `n`-cycles.
- **Product `S` (2 or 4 disjoint explicit cycles):** splice the `S`-cycles at
  `r = 2` or `r = 4` known exceptions, redirecting successors by a single
  `r`-cycle on cycles. This realizes the requested `r=2` splice (product
  comparison dynamics) and validates `r=4` on product dynamics too.
- **Random conjugacy encoding:** choose random `x_0 in X` and set
  `phi([j]G) = T^j(x_0)` for the planted `n`-cycle `T`; this is a bijection
  (`T^n = id`). Two encoding seeds per planted `T` tested. This `phi` is a
  **planted control encoding**, built from the planted cycle, not a cheap
  coordinate encoding; it tests recovery of target labels/distances given the
  planted cycle and explicit exception list.
- **Recovery verification:** `SegmentSolver` built only from explicit `S` and
  the exception list `{x: T(x)}`. For every vertex `v in X`, the script checks
  `solver.succ_T(v)=T(v)`, `solver.pred_T(v)=T^{-1}(v)`, and
  `solver.dist_T(phi(O), v) = position of v in the full `T`-orbit` (all `n`
  vertices). For target positions `k in {1,2,3, floor(0.271n), floor(0.381n),
  k_fix, n-1}` (7 targets per fixture), it checks recovered `k`,
  `pred_T(phi(k))=phi(k-1)`, `succ_T(phi(k-1))=phi(k)`.
- **Generator change `G' = mG` (`m=2,5`):** `T_{mG}=T^m`; compare with
  explicit `S^m`. If `T=S` outside `E_x`, then `T^m=S^m` outside
  `E_{x,m} subset union_{0<=j<m} T^{-j}(E_x)`, constructible from `E_x` and
  `T^{-1}` in `O(mr)` without scanning `n` points, and `|E_{x,m}| <= m r`.
  The script builds `S_m=power_perm(S,m)`, `E_m` by this union, filters actual
  disagreements, checks `T^m=S^m` outside `E_m` over all points, verifies the
  full segment solver for `T^m` on all vertices, and checks targets
  `Q'=[j]G'` via `dist_{T^m}(phi(O), phi([j]G')) = j` for the same target `j`
  set. (The sparse exception list is generator-specific; using `mG` requires
  `S^m` and `E_m`, which this construction supplies with `|E_m|<=m r`.)

---

## 3. Measurements

### 3.1 Natural coordinate ranks `X=Z/n`

`r` for shift `G` (`S(i)=i+1`) by ordering; full detailed table with all
columns (`S=-1`, affine, generator shifts) is in
`sparse_permutation_surgery_output.txt` §[1].

| ordering | T101 `r` (`n=107`) | T211 `r` (`n=227`) | T1009 `r` (`n=1013`) |
|---|---:|---:|---:|
| `lex_affine_xy` | 106 | 227 | 1011 |
| `lex_affine_yx` | 107 | 227 | 1013 |
| `lex_projective_xyz` | 106 | 227 | 1011 |
| `lex_projective_zyx` | 107 | 227 | 1013 |
| `morton_xy` | 107 | 225 | 1011 |
| `bitrev_morton_xy` | 106 | 226 | 1012 |
| `bitrev_x_y` | 106 | 227 | 1011 |

Across all `3 x 7 = 21` natural fixture-ordering rows at `G`:
`r/n in [0.99065, 1.00000]`, mean `r/n = 0.99717` (per fixture means
`0.99466, 0.99811, 0.99873`); `r` in `[106,107]`, `[225,227]`,
`[1011,1013]`.

Ranges over the 7 orderings for the other comparison dynamics (shift `G`):

| fixture | `S=-1` | `S=aff_-1` | `S=aff_prim` | `S=+1`, generator `2G` | `S=+1`, generator `5G` |
|---|---|---|---|---|---|
| T101 | 105-107 | 106-107 | 104-107 | 104-107 | 105-107 |
| T211 | 226-227 | 224-227 | 226-227 | 225-227 | 224-227 |
| T1009 | 1011-1013 | 1007-1013 | 1009-1013 | 1010-1013 | 1010-1013 |

All are linear `~n`; generator changes `2G`, `5G` do not create low-`r`
structure. (Per-fixture means: T101 `S=-1` mean 106, `aff_-1` 106,
`aff_prim` 106; T211 226,226,226; T1009 1013,1011,1011; all `r/n ~ 0.99+`.)

### 3.2 Ambient coordinate compression (`Z/(p^2+1)`, `F_p^2`)

| S variant | T101 matches / `r` | T211 | T1009 |
|---|---:|---:|---:|
| `amb_ZM_add1` | 0 / 107 | 0 / 227 | 0 / 1013 |
| `amb_ZM_addp` | 0 / 107 | 0 / 227 | 0 / 1013 |
| `amb_ZM_neg1` | 0 / 107 | 0 / 227 | 0 / 1013 |
| `amb_Fp2_shift_x` | 0 / 107 | 0 / 227 | 0 / 1013 |
| `amb_Fp2_coord_neg` | 0 / 107 | 0 / 227 | 2 / 1011 |

`r/n = 1.00000` except T1009 `amb_Fp2_coord_neg` with `r/n = 0.99803`.
Ambient affine/translation maps essentially never preserve the curve subset;
no sparse agreement.

### 3.3 Negative random controls (50 trials each; mean ± sd)

| control | T101 (`n=107`) | T211 (`n=227`) | T1009 (`n=1013`) |
|---|---:|---:|---:|
| `randperm` vs `rot+` (theory `n-1`) | 106.000 ± 1.095 | 225.860 ± 0.959 | 1012.060 ± 1.008 |
| `randncycle` vs `rot+` (theory `n - n/(n-1)`) | 105.920 ± 0.935 | 225.920 ± 1.111 | 1012.180 ± 0.865 |
| `randncycle` vs `rot-` (theory `n - n/(n-1)`) | 106.020 ± 0.948 | 226.120 ± 0.930 | 1012.040 ± 1.183 |
| `randncycle` vs `randperm` (theory `n-1`) | 106.260 ± 0.716 | 226.000 ± 0.872 | 1011.960 ± 1.058 |
| `randncycle` vs `randncycle` (theory `n - n/(n-1)`) | 106.080 ± 0.977 | 225.880 ± 1.227 | 1012.040 ± 0.958 |

Natural rank encodings and affine variants are indistinguishable from these
random-cycle/random-`S` baselines: `r ~ n(1 - 1/n)`.

### 3.4 Positive controls (planted surgery; 2 planting trials x 5 specs x 3 fixtures = 30 rows)

All rows PASS: `r_meas = r_plant`; planted `T` is a single `n`-cycle; full
solver verification on all `n` vertices (`3n` succ/pred/dist checks per call,
three calls per row for `m=1,2,5`) passes for every row; all 7 target positions
pass; all generator-change `2G` and `5G` targets pass. Aggregate: **30 planted
rows, 121,230 explicit solver checks**, all PASS.

Representative rows (full table in output §[4]):

| control | `r` | T101 `r(2G)`,`r(5G)` | T211 `r(2G)`,`r(5G)` | T1009 `r(2G)`,`r(5G)` |
|---|---:|---|---|---|
| `rotation_surgery_r3` | 3 | 6, 15 | 5-6, 11-15 | 6, 15 |
| `rotation_surgery_r4` | 4 | 8, 20 | 8, 19-20 | 8, 20 |
| `rotation_surgery_r8` | 8 | 16, 30-35 | 16, 35-37 | 16, 40 |
| `two_cycle_surgery_r2` | 2 | 4, 10 | 4, 10 | 4, 10 |
| `four_cycle_surgery_r4` | 4 | 8, 20 | 8, 20 | 8, 20 |

All `r(2G) <= 2 r` and `r(5G) <= 5 r` as proved; actual values smaller from
coincidental agreements. Detailed sample (T211, `rotation_surgery_r4` trial 0,
random conjugacy `x_0=187`): recovered `(k, dist)` list is
`[(1,1),(2,2),(3,3),(61,61),(73,73),(86,86),(226,226)]` — exact.

The `r=2` n-cycle impossibility check reports 0 of 5671 successor transpositions
of `S=+1` on T101 being single `n`-cycles, so `r=2` is realized via the
`two_cycle_surgery_r2` product control instead.

### 3.5 Budget comparison `r <= n^(1/3+o(1))`

| fixture | `n` | `n^(1/3)` | natural `S=+1` `r` range | `r / n^(1/3)` |
|---|---:|---:|---|---:|
| T101 | 107 | 4.747 | 106-107 | 22.3x - 22.5x |
| T211 | 227 | 6.100 | 225-227 | 36.9x - 37.2x |
| T1009 | 1013 | 10.043 | 1011-1013 | 100.7x - 100.9x |

Planted positive `r = 2,3,4,8`: `r = 8` is within T1009's cube-root budget
(`10.04`) but above T101 (`4.75`) and T211 (`6.10`); these are small-`r`
mechanism-validation controls, not a parameter claim. Natural encodings are
hundreds of percent above budget and worsen with size.

---

## 4. Cost accounting and stopping rule

For an admissible encoding `phi`, explicit `S`, and compact/cheap exception
construction, preprocessing and per-target query cost are:

```text
T_total = C_phi + C_S + C_exceptions
          + O~(r * C_jump)                      (segment graph build/query)
          + O~(log r)                           (locate / ordered exceptions)
          + O(log n)                            (final [k]G = Q verification),
M       = O(r) + description size of (phi, S)   (segment/exception tables),
```

with `C_jump` the cost of `S^t` (for rotation `S(i)=i+1` on `Z/n`, `O(1)`).
For `C_phi + C_S + C_exceptions` quasilinear/polylog and `O~(r C_jump)` per
query, meeting `T_total <= n^(1/3+o(1))` requires

```text
r <= n^(1/3 + o(1)),
```

and construction of `phi`, `S`, and exceptions must itself be within budget.
If segment queries are made `O(r)` per query without precomputation, the same
bound `r <= n^(1/3+o(1))` (up to log factors) applies; precomputing the segment
cycle/prefix arrays costs `O(r)` memory/time, allowed.

**Application to the toys:**

- **Natural coordinate ranks:** `r = Theta(n)` (`r/n >= 0.99065`), so even the
  unavoidable `Omega(r)` segment work is `Omega(n)`, far above `n^(1/3+o(1))`.
  In addition `C_phi` would require a materialized sorted point table
  (`Theta(n log n)` diagnostic; no sublinear rank/select formula supplied), and
  `C_exceptions` would require scanning all `n` points (`Theta(n)`), which is
  explicitly disqualified. `r=0` occurs only for the orbit-ordering conjugacy,
  which is hidden indexing/DLP work.
- **Natural affine `S(i)=alpha*i`:** same linear `r`; explicit orbit distance
  additionally costs an auxiliary DLP in `<alpha> subset (Z/n)^*` of order
  `ord_n(alpha)` (for primitive root, generic `O(sqrt n)` BSGS unless
  `n-1` has suitable auxiliary smoothness — a restricted-order feature, charged
  in full and never assumed free).
- **Ambient `Z/(p^2+1)`, `F_p^2` affine/translation:** `C_phi` and explicit `S`
  are cheap/closed-form, but `S` does not preserve the curve subset, so
  `r/n = 0.998 - 1.000`; construction of the complement exception set would
  itself require the `n`-point scan, and `r = Theta(n)`.
- **Product/CRT shortcut:** none in these fixtures because `n` is prime, so
  `Z/n` has no nontrivial CRT/product decomposition; ambient `F_p^2` is already
  tested above and fails.
- **Planted positive controls:** `C_phi = Theta(n)` orbit/conjugacy
  construction is a diagnostic/control only; exceptions are given explicitly
  by planting. They show the segment-graph recovery is exact and cheap
  (`O(r)` memory, `O~(r C_jump)` queries, all-vertex verification) **given**
  exceptions, but supply no admissible `C_phi` or `C_exceptions`.

**Stopping rule (Priority 10 / requirement 4) triggered:**

1. **Linear disagreement** `r = Theta(n)` on all tested natural/ambient
   encodings (`r/n in [0.9907, 1.0000]`), matching random-cycle/random-`S`
   controls `~n(1-1/n)`; no small-`r` natural encoding found.
2. **Inaccessible exception endpoints:** computing the natural `r` exceptions
   needs full orbit sorting/scanning (`Theta(n)`), which disqualifies even a
   hypothetical small-`r` instance; no independent arithmetic/coordinate
   description of endpoints is available.
3. **Hidden conjugacy/indexing:** the only `r=0` (and small-`r`) constructions
   in this study are deliberate planted splices/conjugacies whose encoding
   table uses the planted orbit.

**No `O(n^(1/3))` claim.** This is a finite-toy negative diagnostic plus formal
recovery lemma and positive/negative controls. It does not prove that no
exotic encoding/comparison pair with small `r` and cheap construction exists;
it falsifies the concrete natural encoding families tested and triggers the
Priority 10 stopping rule for them.

---

## 5. Caveats and limitations

1. **Finite toys only:** `n = 107, 227, 1013`; no cryptographic-scale test and
   no asymptotic proof beyond the finite measurements plus exact combinatorial
   lemmas. The random-control agreement is exact in expectation
   (`n-1`, `n-n/(n-1)`), not an asymptotic lower bound for all encodings.
2. **Finite natural encoding list:** 7 coordinate/projective/bit orderings +
   5 ambient dynamics variants + rank affine `alpha in {-1, primitive root}`;
   other orderings or arithmetic dynamics are not exhaustively ruled out.
   Priority 3's interval-pairing study also tested slope/recursive-line
   orderings with the same linear-run verdict, so the families are
   complementary rather than exhaustive.
3. **Ambient embedding interpretation:** `S` on `Z/(p^2+1)` or `F_p^2` is a
   permutation of the ambient space, not a permutation preserving `X=phi(E)`.
   We count `P in E(F_p)` with `phi(P+G) != S(phi(P))`; with injective `phi`
   this is the natural exact-disagreement count. The immediate failure is
   structural: `S(phi(P))` almost never lands in `phi(E)`. For these fixtures
   `n > p`, so an `F_p`-subset encoding of size `n` is impossible; larger
   ambient spaces are required for coordinatewise field arithmetic.
4. **Rank/select and tables:** every sorted point/orbit table in
   `sparse_permutation_surgery_toy.py` is built in memory for diagnostics and
   positive controls only. No claim of admissible `C_phi`/rank-select is made.
   The planted random-conjugacy `phi` explicitly uses the planted `T` orbit
   (`phi([j]G)=T^j(x_0)`), so it is a control, not a candidate encoding.
5. **Affine auxiliary DLP:** for `S(i)=alpha*i`, orbit distance is a
   multiplicative DLP in `(Z/n)^*`; for primitive root `alpha` this is a
   generic auxiliary-order `O(sqrt n)` cost (toy BSGS), and for special
   composite `n-1` with smooth subgroups it would be a restricted-order feature.
   It is charged and does not rescue the linear `r`.
6. **`r=2` n-cycle detail:** a single `n`-cycle cannot differ from another
   single `n`-cycle at exactly 2 points (parity), so the requested `r=2`
   positive control is realized with the explicitly solvable product of two
   cycles; `r=3,4,8` are realized directly on the rotation `n`-cycle. This is
   stated and checked in output (0/5671 single-cycle successor transpositions).
7. **Exactness vs metrics:** as emphasized in §1.5, this study is about exact
   successor agreement and exact segment-graph recovery; it is not a metric
   localization test, and the negative §135 metric study is separate evidence.
8. **Audit status:** results are deterministic and self-checking in script but
   have not been independently audited at the time of writing; no `O(n^(1/3))`
   claim is made.

---

## 6. Summary table of outcome

| question | result |
|---|---|
| exact recovery from `r` known exceptions | proved (segment graph) and validated: 30 planted rows, 121,230 all-vertex succ/pred/dist checks, target positions and generator changes `2G,5G` all PASS |
| natural coordinate ranks into `Z/n`, `S=+1/-1` | `r/n in [0.99065, 1.00000]` over 21 rows, mean `0.99717`; linear, matches random-cycle `~n(1-1/n)` |
| affine `S(i)=alpha*i` on ranks | linear `r` (T101 104-107, T211 224-227, T1009 1007-1013); auxiliary-order distance charged |
| bit-reversal / Morton / projective compression | all linear `r ~ n`; no bit-level sparsity |
| ambient affine/translation dynamics | matches 0 (one case 2) of `n`; `r/n >= 0.998` |
| CRT/product shortcut | unavailable: `n` prime; product controls only planted |
| generator changes `2G,5G` | natural `r` stays linear; planted `E_m` size `<= m r`, recovery PASS |
| budget `r <= n^(1/3)` | natural `r` is `22x-101x` above `n^(1/3)`; stopping rule triggered |
| restricted/special-curve status | quarantined restricted track; **no `O(n^(1/3))` claim** |

## Audit note (`SPARSE_PERMUTATION_SURGERY_AUDIT.md`, PASS with minor corrections)

Negative/stopped restricted-track verdict stands. Independently verified segment-
graph recovery lemma,T(E_x)=S(E_x),weighted permutation,succ/pred/dist,parity
impossibility r=2 between two single n-cycles (0/5671 swaps), product-of-cycles
r2/4; fixtures n107/227/1013,k37/73/701; natural S=+1 r/n [.99065,1.00000]
mean.99717; ambient tables; 30 planted rows/121230 all-vertex checks/targets/
2G/5G/|E_m|<=m r. Rerun deterministic identical except runtime (host variation
1.649s/1.014s vs recorded.432s). Cost/aux-DLP/diagnostic-only/restricted-track
verified. Corrections:
1. aff_-1 code is S(i)=-i-1 mod n not -i mod n; both linear, table values match -i-1.
2. Opening T101 range [105,107] should include104 with aff_prim; r/n>=.9907
   wording only S=+1 rows; global affine min.9720.
3. Memory O(r) needs O(r+u) noting untouched S-cycles (u=0 for r>0 when T is
   n-cycle); locate() linear scan toy.
4. Minor: auxiliary DLP/toy BSGS analytically charged not executed; output says
   247 lines vs actual246. Sec.144 consistent with aff_-1 labeling caveat.
