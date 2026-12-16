# Zero-minor / guess-and-determine ECDLP option (Mahalanobis 2026)

Source: A. Mahalanobis, *A Guess and Determine Attack on the Elliptic Curve
Discrete Logarithm Problem*, arXiv:2607.09814v2 (6 Aug 2026), building on
Abdullah–Mahalanobis–Mallick (GCC 2021, arXiv:2005.05039),
Mahalanobis–Mallick–Abdullah (INDOCRYPT 2018, arXiv:1703.07544), and
Abdullah–Mahalanobis (Experimental Mathematics 2025, arXiv:2310.04132).

Files created (no existing files changed):

- `ZERO_MINOR_ATTACK_OPTION.md` (this note)
- `zero_minor_attack_toy.py` (exact stdlib toy, ~6 s)
- `zero_minor_attack_output.txt` (toy output)

## Verdict

**No breakthrough; reject as a practical ECDLP attack.** The deterministic
linear-algebra core is real: an ECDLP instance can be encoded into a zero
maximal minor of an `l x 2l` kernel matrix, and the recursive-halving /
signature-matrix / duplicate-kernel routine correctly detects such a minor on
the smallest nontrivial toy. However:

1. The encoding does **not** find a zero minor cheaply. With the paper's
   one-shot parameters the cost is at least `~p` and usually `p * 2^{O(log p /
   log log p)}`; with retries at small defect `d ~ 4` it is only `Theta(p/log p)`
   field operations (optimistic proxy), still about `2^{126}`–`2^{128}` times
   worse than Pollard rho at 256 bits.
2. The paper's probability accounting is **inconsistent and overcounts**.
   Eq. (4)/Table 3 use `C(m,d) C(m+d,d)`, Table 2 uses
   `C(m,d) C(m+d,d-1)`, while the number of **distinct** candidate point sets
   is only `D(m,d) = sum_{s=0}^d C(m,s)^2`. The ratio is
   `C(m-s,d-s)` per candidate (already `~10^2` at 100-bit Table-2 scale and
   `~10^5`–`10^6` at 256-bit scale). Recomputing with `D/p` raises the required
   defect and the measured total work.
3. The paper itself concludes (Section 1.1, Tables 1–2) that the attack is
   currently no better than exhaustive search. Our independent accounting
   agrees in substance: time `p^{1-o(1)}` or `p^{1+o(1)}`, versus rho/BSGS
   `p^{1/2}`. There is **no** `O(n^{1/3})` mechanism here and no security risk
   to standard prime-field curves.
4. The paper's Section-5 "Pollard rho on penultimate intersections" (Table 1)
   is an unproved heuristic aside, not a working `sqrt(p)` algorithm, and is
   not used or validated by the paper's main algorithm.

Labels below: `p` = prime group order, `q` = field size (prime or prime power),
`l = 3n'`, `m = l' = l/2`. The paper often writes `p` for both group order and
field size; that conflation hides a `1/q` versus `1/p` distinction and, if
taken literally for a prime field (`q=p`, `#E=p`), gives an anomalous curve
vulnerable to Smart's attack.

## 1. Exact reconstruction

### 1.1 Curve and evaluation matrix

- `E/F_q` elliptic curve, prime-order group/subgroup `E(F_q)=<P>` of order `p`
  (usually one takes a prime-order subgroup of `E(F_q)`), `Q = [m]P`.
- Choose even `n' >= 2` (so `l=3n'` is even), and `2l` distinct points
  `P_i = [n_i]P` (`i=1..l`) and `Q_j = [-n_j]Q` (`j=1..l`) for random
  distinct nonzero scalars `n_i,n_j mod p`. Rows of `M` are ordered
  `P_1,...,P_l,Q_1,...,Q_l`.
- `M` is the `2l x C(n'+2,2)` matrix evaluating all degree-`n'` homogeneous
  monomials in `(x,y,z)` at the `2l` points (affine `z=1`).

**Rank lemma (proved, elementary).** The space of plane forms of degree `n'`
restricted to `E` has dimension

```
C(n'+2,2) - C(n'-1,2) = 3n' = l
```

because multiples of the cubic `E` form the kernel. If a degree-`n'` form
vanishes at more than `3n'` distinct points of `E`, it vanishes on `E`
(Bezout), hence is zero in this `l`-dimensional space. Since `2l=6n' > 3n'`,
evaluation at any `2l` distinct points has rank exactly `l`, independent of
"general position." Thus `K = left-kernel(M)` has dimension `l` and is
`l x 2l` over `F_q`. No genericity assumption is needed here.

### 1.2 Anti-diagonal form and zero-minor/DLP equivalence

Row-reducing `K` so its last `l` columns become an anti-diagonal identity `J`
gives `K = [A | J]`; the first `l` columns are the "dense part" `A`. Reversing
the last `l` columns (a column permutation) gives the equivalent standard form
used in the toy:

```
K = [ A | I_l ],   A is l x l over F_q.
```

- **Dense zero entry.** Row `i` of `K=[A|I_l]` is a relation vector supported
  on columns `j` with `A_ij != 0` plus sparse column `l+i`. If `A_ij=0`, that
  row has `l` zeros (assuming no further cancellation), so the corresponding
  `l` points sum to `O`; solving
  `sum_{support} n_i - m * sum_{support} n_j = 0 mod p` recovers `m`. In the
  anti-diagonal layout the sparse coordinate is `l+(l-i+1)`.
- **Zero maximal minor.** For a set `S` of `l` columns of `K`, `det K[:,S]=0`
  iff there is a nonzero row-space vector of `K` supported on `T=[2l]\S`,
  `|T|=l`. Row-space of `K` is the left kernel of `M`; such a vector is a
  dependence among the `l` evaluation rows `M[T]`, equivalently there is a
  nonzero degree-`n'` form (modulo multiples of `E`) through the `l` points
  indexed by `T`. By Bezout/Riemann–Roch on `E`:

```
det K[:,S] = 0   <=>   sum_{c in T} Point_c = O,   T = [2l] \ S,  |T|=l.
```

  If `T` contains `k_P` P-points and `k_Q` Q-points (`k_P+k_Q=l`), then

```
sum_{i in T_P} n_i  -  m * sum_{j in T_Q} n_j  = 0 mod p.
```

  It yields `m` iff `sum_{j in T_Q} n_j != 0 mod p` and both kinds occur.
  The unweighted point sum is the right recovery formula; the kernel vector
  coefficients are not used for `m`.

**Toy check:** on the inspected `n'=2` instance all `C(12,6)=924` subsets `S`
were tested by exact determinant: `50` zero minors, **0 mismatches** with the
point-sum criterion, `46` informative recoveries all yielding the true `m=7`,
and `4` zero minors with `sum_{T_Q} n_j=0 mod p` (uninformative, see below).

### 1.3 Recursive halving ("finding a mate")

Work with `K=[A|I_l]`, `l=2m`, `m=l'`.

1. Choose a random `a subset [l]`, `|a|=m` (a subset of the P/dense columns).
2. Form the `l x m` tall matrix `K[:,a]`, transpose to
   `B = K[:,a]^T` (`m x l`).
3. If the last `m` columns `B[:,m:l]` are invertible (`U = B[:,m:l]^{-1}`),
   row-reduce:
   `U B = [ C | I_m ]`, where `C` is `m x m` over `F_q`. Then `K1=[C|I_m]`.
   (In the paper's anti-diagonal language the identity is `J`; indices and
   sparse columns are merely permuted.)
4. **Equivalence (proved):** a zero `m x m` minor of `K0[:,a]` (rows `R`,
   columns `a`) extends to a zero `l x l` minor of `K0` on columns
   `S0 = a union { l+s : s in [l]\R }`. In `K1=[C|I_m]`, zero maximal minors
   are in bijection with **all** zero minors of `C` (any size including
   `det C=0`), by the same support-complement argument. Thus the first guess
   `a` "matches" exactly when `C` has some zero minor.

Degenerate cases (not handled in the paper's pseudocode, handled in the toy):
if `rank(B)<m` or `B[:,m:l]` is singular, then `a` already forces a zero
minor; the toy recovers it as a reduction shortcut (5.5% of toy `a`-tests).

### 1.4 Determine step, defect, signatures, duplicate search

Given `K1=[C|I_m]` and defect `d` (`2 <= d <= m`):

1. Guess `b subset [m]`, `|b|=m-d`, and set `M = C[:,b]` (`m x (m-d)`).
2. `T = left-kernel(M) = {u in F_q^m : u^T M = 0}`, a `d x m` basis matrix
   (dimension `d` when `M` has full column rank; if not, `b` gives a zero
   minor immediately).
3. Every column `c` of `K1` outside `b` defines a hyperplane
   `H_c = {u : u^T c=0}`. For a non-sparse column `c_j = C[:,j]`, define its
   signature

```
s_j = T c_j in F_q^d,   normalized so its first nonzero entry is 1.
```

   This is exactly the RREF "last row" signature of Theorem 3 up to a scalar:
   for `u = beta T in T`, `u in H_c` iff `beta . s_j = 0`. Sparse columns are
   `e_s` (standard identity) or `e_{m-s+1}` (anti-diagonal), so their
   signatures are free: `s_{e_s} = T e_s` = column `s` of `T` (a row of
   `T^T`). The paper's RREF-per-hyperplane is unnecessary; `T C` gives all
   dense signatures in one matrix product. The toy asserts equality with the
   paper's RREF construction.
4. Build the **signature matrix** `Sigma`, rows for all columns of `K1` not
   in `b` (`m-d` remaining dense columns and `m` sparse columns), so
   `Sigma` is `(m+d) x d`. There are `Dset = m+d` guessable columns
   `Delta = [2m]\(b)`, corresponding to `[2m]` in anti-diagonal indexing.
5. **Zero-minor equivalence (proved):** for `Gamma subset Delta`, `|Gamma|=d`,
   `det Sigma[Gamma] = 0` iff `M` plus the columns indexed by `Gamma` are
   dependent, i.e. iff `K1` has a zero `m x m` minor on columns
   `b union Gamma`. Via `K1=[C|I_m]` that gives a zero minor of `C` of size
   `k = m - |Gamma cap sparse|` in `[m-d, m]`, and hence a zero maximal minor
   of the original `K0` (with dense part `a`).
6. **Penultimate duplicate search:** for each `(d-1)`-subset `x` of `Delta`,
   compute the 1-dimensional right kernel of the `(d-1) x d` submatrix
   `Sigma[x]`, normalize its generator, and hash it. A duplicate between
   `x` and `x'` gives a zero `d x d` minor on `Gamma = x union x'` (or any
   `d` rows from that union, which all lie in the same hyperplane `v^perp`).
   There are `C(m+d,d-1)` submatrices per `b` and `C(m,d)` choices of `b`.
   **Fixes to the paper's pseudocode:**
   - Algorithm 2 rejects duplicates whose union has size `>d`; that is wrong.
     Any `d` rows from the union still give a zero minor. (In generic data
     such collisions are lower order, but they are valid.)
   - If a `(d-1)`-subset has rank `< d-1` (including a zero signature row),
     its rows are dependent and adding any extra row already gives a zero
     `d x d` minor. The "kernel is one-dimensional" assumption is not needed
     as a precondition; handle this case as immediate success.
   - Algorithm 1 line 19 appears to stack `T^T` a second time on top of a
     signature matrix that already contains the `m` sparse signatures. The
     intended matrix is `(m+d) x d`, not `(2m+d) x d`.
7. **Post-processing:** let `Rbig = b union Gamma` (an `m`-subset of
   `[2m]`, interpreted as column indices of `B` / rows of `K0`). Then

```
S0 = a union { l+s : s in [l]\Rbig }   (l columns of K0)
T0 = [2l]\S0 = ([l]\a) union { l+s : s in Rbig }.
```

   `det K0[:,S0]=0` and `m = (sum_{i in [l]\a} n_i) * (sum_{s in Rbig} n_s)^{-1}
   mod p`, provided the denominator is nonzero. The toy checks
   `det K0[:,S0]=0` and recovers `m` for every reported success.

### 1.5 What the hyperplane-arrangement language adds

Little algorithmically. Hyperplanes are left kernels of columns, "central
subarrangement of size `l`" is column dependence, "signature" is projection
`T c_j`, and "duplicate penultimate intersections" is a hash collision in the
projective space of `d`-dim signature kernels. The intersection poset is a
reformulation of Gaussian elimination / matroid dependence, not an additional
complexity reduction.

## 2. Probability and parameter claims: corrections

### 2.1 Counting distinct candidates

Fix `a`. A zero maximal minor of `K0` with dense part `a` has support
`T0 = ([l]\a) union {l+s : s in Rbig}` where `Rbig` is an `m`-subset of
`[2m]`. In the signature algorithm's parameterization, `Rbig` is covered iff
it has at most `d` indices in the "high" half `{m,...,2m-1}` (the sparse
columns chosen by `Gamma`), equivalently at least `m-d` indices in the low
half. If `s` is the number of high indices, the number of such `Rbig` is

```
C(m,s) * C(m,m-s) = C(m,s)^2,   s=0..d.
```

Hence the number of **distinct** candidate supports tested for fixed `a` is

```
D(m,d) = sum_{s=0}^{min(d,m)} C(m,s)^2.
```

Every covered candidate is a distinct set of `2m=l` points, so (for random
`n_i,n_j mod p`) its sum is uniform mod `p` and its expected contribution is
`~1/p`. Therefore

```
E[# covered zero minors for fixed a] = D(m,d)/p,
P(success for fixed a) <= D(m,d)/p                 (Markov, rigorous),
P(success for fixed a) ~ 1 - exp(-D(m,d)/p)        (Poisson heuristic).
```

The paper's Eq. (4) counts candidates with multiplicity:

```
A(m,d) = C(m,d) C(m+d,d)  = sum_s C(m,s)^2 C(m-s,d-s),
B(m,d) = C(m,d) C(m+d,d-1).
```

For `s` high indices, a given `Rbig` contains `C(m-s,m-d)=C(m-s,d-s)`
choices of `b`, so `A` (and `B`) counts the same zero minor many times. The
inflation is already `A/D = 108.2` at `(m,d)=(60,17)` (100-bit Table 2), and
`A/D ~ 1.8e5`–`9e5` at `(m,d)=(154,44)` / `(384,25)` (256-bit scale). Using
`A/p` or `B/p` as a probability is therefore invalid. The paper is also
internally inconsistent:

- Eq. (4) and Table 3 use `1 - (1-q)^{C(m,d)C(m+d,d)}` with `q ~ 1/p`.
- Table 2's probabilities match `1 - exp(-C(m,d)C(m+d,d-1)/p)` exactly
  (e.g. `p=2^{100}, m=60, d=17`: `B/p=4.1759`, `1-e^{-4.1759}=0.98464`,
  Table 2's value), and Table 2 uses `C(m,d)C(m+d,d-1)` in the cost column.
- Table 3's thresholds are consistent with `m=1.5 floor(log2 p)` and the
  `A/p` formula with the search floor `d>=15` (checked on rows 150–500);
  Table 2's `m` values fit `m ~ 0.6 log2 p`
  (`m=60,66,72,78` near `log2 p=100,105,115,125`), not `n' ~ log2 p` as the
  text says. The text's `n' = O(log p)` and Table 2's effective `n' ~ 0.4
  log p` are different scalings.

Also, determinant-zero probabilities for the signature matrix are over
`F_q`, not `F_p`; for standard prime-field curves `q/p = 1+O(p^{-1/2})`, but
the toy deliberately uses `q=13, p=19` to separate the two. `1/p` enters the
unweighted point-sum equation; `1/q` enters linear dependence of signatures.

### 2.2 Other failure modes ignored by the paper

- **Uninformative zero minors.** `sum_{T_Q} n_j = 0 mod p` makes the
  Bezout relation `0 = m*0`; it does not recover `m`. In the toy `479/9194`
  (5.2%) of detected zero minors are uninformative (`~1/p` conditional).
  For large `p` this is negligible per hit, but it contradicts the literal
  claim that every zero minor solves the DLP.
- **Zero/rank-deficient signatures and reduction shortcuts.** See Section
  1.3–1.4. These must be handled or the claimed `1D` kernel step can fail.
- **Dense `A` zero entries dominate tiny tests.** With `l^2/p ~ 1.9`, 579/600
  toy instances had at least one zero entry in `A` (avg 1.98), each solving
  the DLP before the signature step. Only 21/600 were clean. This is why
  small-parameter tests are easily misleading.
- **Non-Poisson correlations.** At `p=19, m=3, d=2`, mean covered zero minors
  per `a` is `0.9968 ~ 19/19`, but the empirical success frequency is
  `0.7526` (red-ok `a`), not `1-e^{-1}=0.6321` and not the pair formula
  `1-e^{-30/19}=0.7938`. Clean (no dense zero entry) red-ok rate is
  `0.6617`, closer to Poisson. The first moment `D/p` is robust; the
  exponential/Poisson conversion is only a large-parameter heuristic.

### 2.3 The Section-5 Pollard-rho aside (Table 1)

The paper suggests a random walk on penultimate intersections with
`sqrt(C(2l,l-1))` steps, and chooses reduced `l` so
`log2 C(2l,l-1) ~ log2 p + 2`. This is not a validated algorithm: the subset
count `C(2l,l-1)` is not the number of distinct `(l-1)`-hyperplane
intersections (those range over projective points in `P^{l-1}`, of which
there are `~p^{l-1}`), revisiting a subset gives no new zero minor, and no
transition/collision rule is defined that provably produces a zero minor.
Table 1 is not used in the main algorithm or in our cost model. Treat it as
unproved.

## 3. Cost accounting

Let `m=l'=l/2` and `d` be the defect. All costs below are per ECDLP target;
preprocessing depends only on public parameters but is counted.

### 3.1 Per-object costs (word/field-operation model)

- **Preprocessing `M` and `K0`:** `Dmon = C(n'+2,2) ~ n'^2/2`; `M` has
  `2l * Dmon ~ 3 n'^3` field elements. Gaussian elimination to get `K0` costs
  `O(l^2 Dmon) = O(n'^4)` field operations and `O(l Dmon) = O(n'^3)` memory
  (or less if streamed). `2l` point scalar multiplications cost
  `O(l log p)` group operations. For 256-bit `n'=256` this is `~5.1e7` field
  elements (`~1.6 GB` at 32 B/entry) and `~2.0e10` field ops just for `M`/`K`;
  for the Table-2 scale `n'~102` it is `~3.3e6` entries (`~105 MB`) and
  `~5e8` field ops. Polynomial, but not negligible.
- **Per reduction (`a`):** `B=K0[:,a]^T`; inversion of an `m x m` block and
  multiply: `O(m^3)` field ops.
- **Per `b` (there are `C(m,d)`):**
  - left kernel `T` of `m x (m-d)` matrix: `O(m^2(m-d))` field ops;
  - dense signatures `T C_rem`: `O(m d^2)` (versus `O(m^3)` per RREF in the
    paper's implementation);
  - enumerate `C(m+d,d-1)` `(d-1) x d` kernels: with naive elimination
    `O(d^3)` each, `O(d^2)` with Gray-code/rank-one updates; plus `O(d)`
    normalize/hash/insert and hash-table storage.
- **Per successful/failed `a`:** all `b` are tried (early exit on collision);
  worst-case full table `C(m+d,d-1)` per `b`. One hash table is live at a
  time, so peak memory is `O(C(m+d,d-1) * (d log q + log C(m+d,d-1)))` bits
  if full vectors are stored, or `O(C(m+d,d-1) log q)` with hashes only.
- **Across `a`:** if a fixed `(m,d)` gives success probability `P_a`, one can
  either choose `d` so `P_a >= 0.9` (paper/Tables 2–3), or use small `d` and
  retry fresh `a` about `1/P_a` times (reusing `K0`).

### 3.2 Corrected one-shot parameters (`P_a >= 0.9`, using `D(m,d)/p`)

`log2 C(m,d)` = number of `b` guesses; `log2 C(m+d,d-1)` = table entries per
`b`; "kernel checks" is their product (not full field ops). `m=0.6L` is the
Table-2-like scale, `m=1.5L` the text's `n'=log2 p` scale.

| `L=log2 p` | `m` | `d` | `log2 D` | `log2 C(m,d)` | `log2 C(m+d,d-1)` | total kernel checks | total / `p` | total / rho |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 60 | 19 | 102.04 | 50.86 | 57.93 | 2^108.79 | 2^8.79 | 2^58.79 |
| 100 | 150 | 11 | 107.46 | 53.72 | 51.11 | 2^104.83 | 2^4.83 | 2^54.83 |
| 128 | 77 | 24 | 131.45 | 65.57 | 74.77 | 2^140.34 | 2^12.34 | 2^76.34 |
| 128 | 192 | 13 | 130.95 | 65.47 | 62.84 | 2^128.31 | 2^0.31 | 2^64.31 |
| 192 | 115 | 34 | 194.49 | 97.11 | 109.99 | 2^207.10 | 2^15.10 | 2^111.10 |
| 192 | 288 | 19 | 195.20 | 97.60 | 95.48 | 2^193.07 | 2^1.07 | 2^97.07 |
| 256 | 154 | 44 | 258.45 | 129.10 | 145.62 | 2^274.72 | 2^18.72 | 2^146.72 |
| 256 | 384 | 25 | 259.59 | 129.79 | 128.19 | 2^257.98 | 2^1.98 | 2^129.98 |

For comparison, Pollard rho needs `~sqrt(p)` group operations and `O(1)`
memory; BSGS needs `~sqrt(p)` time and `~sqrt(p)` memory. At `L=256`,
`sqrt(p)=2^128`. Every corrected row is vastly worse. The paper's own
Table-2-like `p=2^{100},m=60,d=17` has `A/p~15`, `B/p~4.18`, but corrected
`D/p=0.138`, so its true success probability is only `~0.129`, not `0.9846`;
the corrected `d=19` row costs `2^{108.79}` kernel checks (about `2^{2.06}`
higher than the paper's advertised `2^{102.06}`). At 256 bits and `m=154`,
the Eq.-(4)/Table-3 `A` formula would choose `d=39` (claimed `P=0.992`) and
the Table-2 `B` formula `d=40` (claimed `P~1`); the corrected values are
`D/p=2.6e-4` and `2.2e-3`, respectively, so the true success probabilities
are `~0.00026` and `~0.0022`, not `0.9`; `d=44` is needed.

**Asymptotics of the one-shot regime.** For fixed `d`, `D(m,d)=Theta(m^{2d})`
and total work is `(log p)^{O(d)}` polynomial in `log p`, but `P_a=O((log
p)^{2d}/p)`, so repeating costs `p/(log p)^{O(d)}`. Optimizing `d` so `D~p`
gives `d ~ log p / (2 log log p)` and total kernel checks

```
~ (d/m) * p * exp(d^2/m)  =  p^{1+o(1)}   (indeed > p by a subexponential factor),
```

because `C(m+d,d)/C(m,d) ~ exp(d^2/m)`. So the corrected one-shot optimum is
not literally "no better than exhaustive"; it is slightly worse than `p` for
the larger `m`, and `Theta(p * poly(log p))` at best. Memory in the one-shot
regime is at least `C(m+d,d-1)` entries. At `L=256, m=154, d=44`, that is
`2^{145.62}` entries (worse than a BSGS table of `2^{128}` entries; `~2^{151}`
bytes even with 32-byte hashes, `~2^{156}` bytes with full 44-element
vectors). At `m=384,d=25`, it is `2^{128.19}` entries (`~2^{133}` bytes
hash-only, `~2^{138}` bytes with 25-element vectors), comparable to BSGS
memory but with time `~4p`.

### 3.3 Retry-optimized small defect (what the paper's tables omit)

If one does **not** force `P_a >= 0.9` but repeats random `a` for small fixed
`d`, the expected work is `cost(a-trial)/P_a`. Counting field operations
(proxy: `C(m,d)[2 m^2(m-d) + m d^2 + C(m+d,d-1)d^2] / P_a`), the optimum at
cryptographic sizes is near **d=4** (not `d ~ log p/loglog p`), with expected
total field operations `~p * 2^{-[0.3,1.7]}` — an `O(p/log p)`-type gain over
exhaustive search, but still `2^{126}`–`2^{128}` worse than rho:

| `L` | `m` | best `d` (proxy) | expected total field ops | total / `p` | total / rho |
|---:|---:|---:|---:|---:|---:|
| 100 | 60 | 4 | 2^101.13 | 2^1.13 | 2^51.13 |
| 100 | 150 | 4 | 2^99.67 | 2^-0.33 | 2^49.67 |
| 128 | 77 | 4 | 2^128.72 | 2^0.72 | 2^64.72 |
| 128 | 192 | 4 | 2^127.29 | 2^-0.71 | 2^63.29 |
| 192 | 115 | 4 | 2^192.08 | 2^0.08 | 2^96.08 |
| 192 | 288 | 4 | 2^190.68 | 2^-1.32 | 2^94.68 |
| 256 | 154 | 4 | 2^255.63 | 2^-0.37 | 2^127.63 |
| 256 | 384 | 4 | 2^254.26 | 2^-1.74 | 2^126.26 |

At `d=4` and `m=384`, one `a` succeeds with probability `~2^{-196.5}`, so
about `2^{196.5}` fresh `a` trials are needed; each trial has
`C(384,4)~8.9e8` choices of `b`. Per-`b` tables have only `C(m+4,3)~10^7`
entries (much less memory than one-shot), but the time is hopeless. Whether
one calls this "no better than exhaustive search" is semantics; it gives no
subexponential advantage and no route toward `sqrt(p)`.

### 3.4 Full cost summary (per target, including preprocessing)

```
C_pre  = O(l^2 Dmon) field ops + O(l log p) group ops,  Dmon=C(n'+2,2), l=3n'
C_red  = O(m^3) per a
C_b    = O(m^2(m-d) + m d^2 + C(m+d,d-1) d^2) field ops per b (optimistic)
C_trial= C(m,d) * C_b  per a-trial
E[C]   = C_pre + (1/P_a) * [C_red + C_trial]   (plus hash/storage I/O)
P_a    = D(m,d)/p  (heuristic Poisson; D/p is an upper bound on P_a)
Memory = O(m^2) for K/state + O(C(m+d,d-1) d log q) bits for the largest table
```

(More accurately `M` storage `O(l Dmon)` if stored explicitly; hash table may
be avoided if `d` is small and one accepts retry cost.) Even ignoring `C_pre`,
hash constants, and Gray-code overhead, every route is `p^{1+/-o(1)}`.

## 4. Toy: exact smallest nontrivial instance

`zero_minor_attack_toy.py` (stdlib only, exact integers, ~5.5 s) uses:

- `E: y^2 = x^3 + 2` over `F_13`; `#E(F_13)=19` (prime), `P=(1,4)`,
  `Q=[7]P=(9,4)`.
- `n'=2` (smallest even degree; `n'=1` gives odd `l`), `l=3n'=6`, `m=l'=3`,
  `2l=12` distinct points out of the 18 non-identity points. Field `F_13`,
  group order `p=19` (deliberately `q != p`, and not anomalous).
- Degree-2 monomials: `6`, so `M` is `12 x 6`, `rank=6`, `K` is `6 x 12`.
  The script resamples until all 12 points are distinct and the last six
  columns of `K` are invertible (so the anti-diagonal/identity reduction
  exists).

What was checked exactly:

1. **Construction.** `rank(M)=6`, `K M=0`, `K=[A|I_6]`, anti-diagonal
   version verified, and all `924` maximal minors matched
   `sum_{support} point = O` with **0 mismatches**. On the inspected clean
   instance: `50` zero minors, dense-part sizes
   `{2:12, 3:26, 4:11, 5:1}`, supports `(#P,#Q)`:
   `{(1,5):1, (2,4):11, (3,3):26, (4,2):12}`, `46` informative DLP
   recoveries all giving `m=7`, `4` uninformative (`sum_Q=0`).
2. **Reduction + signature + duplicates.** On all `20` choices of `a` for the
   inspected instance and `24,000` random `a`-tests (`600` instances x `20`
   `a` x `d=2,3`), the algorithm's success is equivalent to
   `(reduction shortcut) OR (a covered sum-zero Rbig exists)`: **0
   mismatches**. Every success certificate was checked to be a genuine zero
   maximal minor and, when informative, recovered `m=7`. Signature formula
   `s_j=T c_j` was asserted equal to the paper's RREF signature.
3. **Difficulty statistics.**
   - `579/600` instances had a zero entry in dense `A` (avg `1.98`), each
     solved trivially; only `21/600` were clean. Among the first `25`
     instances, all-minor checks had `0` mismatches, `1152` informative
     recoveries, `0` failures, `69` uninformative.
   - `d=2`: `12,000` `a`-tests; zero-minor successes `9194 (0.7662)`,
     informative DLP successes `8715 (0.7262)`, uninformative `479`,
     reduction shortcuts `656 (5.47%)`. Among `11,344` red-ok `a`'s,
     signature-route success `8538 (0.7526)`, exactly the covered-sum-zero
     count; clean red-ok `266/402 = 0.6617`.
   - `d=3` has the same red-ok success (`0.7526`) and the same overall
     `0.7662`; the extra candidate (`Rbig={3,4,5}`) is exactly the
     `block_singular` case, already caught as a reduction shortcut.
   - Mean number of sum-zero `Rbig` per `a`: `1.0514` vs `C(6,3)/19=1.0526`;
     covered count `0.9968` (d=2) vs distinct `D=19` -> `1.000`; `d=3`:
     `1.0514` vs `D=20` -> `1.0526`. **It matches the distinct count, not the
     pair count `30`.** At this tiny prime, empirical `0.7526` lies between
     the Poisson-distinct `0.6321` and pair-count `0.7938` predictions
     because sum-zero events are correlated; clean red-ok `0.6617` is closer.
4. **Worked duplicate.** `a=(0,2,4)`, `b=(0,)`,
   `C=[[3,5,8],[0,11,5],[1,8,1]]`, `M=[[3,0,1]]`,
   `T=[[0,1,0],[4,0,1]]`; signature rows (dense 1, dense 2, sparse 3,4,5) are
   `[1,12],[1,4],[0,1],[1,0],[0,1]`; rows `(2,)` and `(4,)` have the same
   kernel `(1,0)`, giving `Rbig=(0,3,5)`, zero minor columns
   `S=(0,2,4,7,8,10)`, `det=0`, recovered `m=7`.
5. **Runtime:** `~5.5 s`, well under the 60 s limit.

The toy is too small to estimate cryptographic probability constants (and
`p=19` makes many zero minors, dense zeros, and additive coincidences), but it
is decisive for the structural claims: the linear algebra works as claimed
once the defects above are fixed; the distinct-candidate count is the right
one; and every successful run really recovers the DLP.

## 5. Proved vs heuristic / paper claims

**Proved / verified (elementary linear algebra + Bezout/Riemann–Roch):**

- `rank M = l` for any `2l>3n'` distinct points; `dim left-kernel = l`.
- Zero maximal minors of `K` correspond to supports of size `l` whose point
  sum is `O`; informative supports recover `m`.
- `K=[A|I_l]`; zero maximal minors of `K0[:,a]` / `K1=[C|I_m]` reduce to zero
  minors of `C`.
- Signature projection `T c_j`, zero `d x d` signature minors, and duplicate
  penultimate kernels are equivalent to zero `m x m` minors of `K1` in the
  stated covered range; toy verifies this exhaustively on thousands of tests.
- DLP recovery and post-processing mapping are deterministic once a genuine
  informative zero minor is found.

**Heuristic / not proved by the paper:**

- Probability of finding a zero minor after trying all `b` for a random `a`.
  The paper uses an independent-Bernoulli model with an overcounted exponent;
  the correct first moment is `D(m,d)/p`, and converting it to
  `1-exp(-D/p)` is a Poisson heuristic (Markov gives only an upper bound
  `P_a <= D/p`). No second-moment/lower-bound proof is given.
- Uniform randomness of signature matrices over `F_q`; the paper's Eq. (2)–(3)
  partition probability does not establish independence of the conditional
  subset sums.
- The "any zero minor has exactly `l` zeros" assertion and the claim that
  every zero minor is informative (`sum_Q != 0`); our toy exhibits
  uninformative zero minors, and zero/rank-deficient signatures and reduction
  rank-drops are not treated in the pseudocode.
- The Section-5 Pollard-rho variant/Table 1 and the "comparable to Pollard
  rho" statement.
- The implementation claims in Section 7: SageMath/FLINT + multiprocessing
  "proof of concept" with no data, no timings, no parameter list, no public
  code. Earlier experiments (arXiv:2310.04132) were over binary fields
  `F_{2^m}` (`m~25..50`), not prime fields; they do not establish the 2026
  prime-field tables.
- Prime-field scope: the algorithm is curve- and field-independent so it
  applies to ordinary prime-field curves with prime-order subgroup; it
  exploits no special curve family. If one literally takes `q=p` and
  `#E(F_p)=p`, the curve is anomalous (`trace=1`) and Smart's attack already
  solves ECDLP in polynomial time, so such curves are not a meaningful test.
  Standard curves (`#E(F_q)=p` with `p~q`, `p != q`) are the relevant family;
  the `1/q` vs `1/p` distinction is asymptotically a constant factor.

## 6. Bottom line

- **Verdict:** mathematically valid reduction and a correct (after fixes)
  zero-minor finder, but **not a competitive ECDLP attack**: `p^{1-o(1)}` to
  `p^{1+o(1)}` time versus `p^{1/2}` for rho/BSGS; memory at best `O(m)` for
  retry `d~4`, or `~sqrt(p)`–larger entries for one-shot constant success.
- **No O(n^(1/3))** or subexponential speedup, and no claim of practical
  security impact; the paper's own conclusion says no security risk at this
  time. Any stronger claim would require independent review and a corrected
  probability/cost proof, not present here.
- **Recommended disposition:** negative/closed as an attack candidate; keep
  the exact toy as a regression test for the linear-algebra identity, and do
  not invest in scaling Sage/FLINT implementations of this algorithm.
