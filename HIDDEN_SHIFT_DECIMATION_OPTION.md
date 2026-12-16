# Hidden-shift / decimation in the multiplicative scalar index

**Code:** `hidden_shift_decimation_toy.py` · **Output:** `hidden_shift_output.txt`

**Verdict:** negative for the objective. The construction is an exact reformulation of prime-order ECDLP as a hidden shift on the cyclic group `Z_(n-1)`, not a relaxation. Classical collision/BSGS/Pollard algorithms take `Theta(sqrt(n))` oracle samples (best constant for `x`: `sqrt((n-1)/2)` up to `O(sqrt(log n))` trial noise), FFT takes `Theta(n)` samples and `Theta(n log n)` field ops, and subgroup/folding/decimation cannot beat `sqrt(n)`. Factoring `n-1` and finding a primitive root are `n^(o(1))` heuristically (feasible for 256-bit `n`), so they are not the barrier. Random-access oracle samples cost a full scalar multiplication (`~1.5 log2 n` EC additions), but consecutive samples use `A_(j+1)=psi_g(A_j)`, an addition chain for `g` (constant-comparable to an ordinary group step when `g` is small); sequential hidden-shift birthday can therefore be constant-comparable to BSGS/rho, not strictly worse in every model. The exponent remains `1/2`. No practical non-Bernstein total `O(n^(1/3+o(1)))` algorithm follows.

---

## 1. Exact reduction and what is being assumed

Let `E/F_p` be an ordinary prime-field curve with prime order `n = #E(F_p)` (odd, `n ~ p`), generator `G`, and target `Q = [k]G` with `k in F_n^*` (full point `Q`, including `y`, is public). Let `N = n-1`, choose a primitive root `g` of `F_n^*`, and write

```
k = g^e mod n,      e in Z_N.
```

For a function `f : E(F_p)\{O} -> S` define

```
A_j = f([g^j]G),       j in Z_N,
T_j = f([g^j]Q) = f([g^j k]G) = f([g^(j+e)]G) = A_(j+e mod N).
```

Thus `e` is the cyclic hidden shift between the public sequence `A` and the target sequence `T`. The group `Z_N` is only a reparametrization of the nonzero scalar multiples of `G`; it is not a quotient or subgroup of `E(F_p)` (which has prime order `n`).

### Choice of `f`

- `f(P) = x(P)`: on an odd prime-order curve no nonzero point has `y=0`, and `x(P)=x(R)` iff `R = +-P`. Hence `A` has period

  ```
  L = N/2 = (n-1)/2,
  A_(j+L) = x([g^(j+L)]G) = x([-g^j]G) = A_j,
  ```

  and `A_0,...,A_(L-1)` are `L` distinct values. The shift is recoverable only modulo `L`, i.e. `k` up to sign; `y(Q)` (or one comparison with `[g^e]G`) fixes the sign. This halves the effective search space, a constant factor only.
- `f(P) = y(P)`: fibers are points on a horizontal line, size `0,1,2,3` (including tangencies; T101 and T1009 actually contain size-2 fibers); in the toys its collision probability is almost the same as `x` (`P_y/P_x = 0.98..1.06`), but includes false matches of distinct points with equal `y`, so it must be filtered and gives no improvement.
- `f(P) = P` (full point): injective on the `N` nonzero multiples; collision probability `1/N`, birthday `sqrt(N)`; no sign loss. It is strictly the exponent-index version of BSGS/rho.
- Any other `f` either has small constant fibers (only constant-factor changes), is lossy (more collisions and false candidates, requiring extra confirmations), or directly leaks scalar information (would already solve ECDLP). No rational multiplicative character/homomorphism `E(F_p) -> F_p^*` exists here (`gcd(n,p-1)=1`; see `MILLER_CHARACTER_EMBEDDING_TOY.md`).

### Rational-map structure does not reduce the degree

For `f=x`, multiplication by `g` on `E` induces a Lattès rational map `psi_g` on the `x`-line with

```
A_(j+1) = psi_g(A_j),    deg(psi_g) = g^2 (for g=2 this is a degree-4 rational map).
```

The two sequences are orbits `A_j = psi_g^j(A_0)`, `T_j = psi_g^j(A_e)` of a degree-`g^2` rational map. For small g (e.g. g=2) `psi_g` is an explicit low-degree map; for large g no small formula is generally used; evaluating it is exactly the `O(log g)` group scalar multiplication `[g]`. Low-degree interpolation, linear recurrences, or "short orbit formula" are not available from this description. (The separate `LINEAR_RECURRENCE_SCALAR_SEQ_TOY.md` already found random-like linear complexity for scalar-indexed coordinates.)

---

## 2. Cost of factoring `n-1` and finding `g`

The reduction needs a primitive root `g`, and certifying one normally needs the prime divisors of `N=n-1`.

- **Factoring cost:** general factoring (GNFS heuristic) has complexity

  ```
  L_N[1/3, (64/9)^(1/3)] = exp( (64/9)^(1/3) (ln N)^(1/3) (ln ln N)^(2/3) (1+o(1)) ) = N^(o(1)) = n^(o(1)).
  ```

  This is subexponential in `log n`, hence absorbed by `O(n^(1/3+o(1)))` and negligible versus `sqrt(n)`. It is not known to be polynomial in `log n` unconditionally, but for 256-bit deployed orders `n` (and hence 256-bit `N=n-1`), factoring a 256-bit composite is computationally feasible with modest resources (GNFS records are far beyond 256 bits), so it is **not** a cryptographic barrier at the target size.
- **Primitive-root search:** after factoring `N = prod q_i^(a_i)`, only distinct prime divisors `q_i` are needed. A random candidate `g` is tested by `g^(N/q_i) mod n != 1` for all `i`; expected `O((phi(N)/N)^-1) = O(log log N)` trials (Las Vegas), each `O(omega(N) log N)` modular multiplications. `g` and its powers `g^j mod n` are public; `g^j mod n` advances with one modular multiplication.
- **No primitive root => no full hidden shift:** a non-generator `h` of order `d<N` only covers the subgroup `<h>`; not every `k in F_n^*` is a power of `h`, so the reduction fails or covers only a fraction. Cheon's `n-1` auxiliary-input algorithm is **not** enabled by factoring `n-1`: it additionally needs `H=[k^d]G` (or equivalent), which is not publicly computable from `G,Q`.
- **Cost of one oracle sample:** obtaining `A_j` or `T_j` requires `[a]G` or `[a]Q` for arbitrary-looking `a`, i.e. a full scalar multiplication: `Theta(log n)` group additions by the basic binary method (`~1.5 log2 n` on average), or `n^(o(1))` with windowing/extra precomputation. Ordinary BSGS/rho in the group updates a running point by **one** group addition per step. This `n^(o(1))` per-sample overhead does not change the exponent `1/2`. For sequential samples with small g, `A_(j+1)=psi_g(A_j)` uses an addition chain (constant-comparable to ordinary BSGS/rho); random-access sampling incurs scalar-multiplication overhead. It cannot create a cube-root shortcut.

---

## 3. Classical algorithms on the hidden shift

Let `L=N/2` for `f=x` (the period quotient). Collision probability between a uniform stored `A` value and a uniform queried `T` value is `1/L = 2/N`; for injective `f` it is `1/N`.

### 3.1 Birthday / collision table

Store `S` distinct `A` samples in a hash table (fiber value -> index `j`), then stream `T` queries; each query hits the table with probability `S/L`. Expected `T` queries until a hit: `L/S`. Total oracle samples:

```
S + L/S,    minimized at S = sqrt(L) = sqrt((n-1)/2),
            total = 2 sqrt(L) = sqrt(2(n-1)) = 1.414 sqrt(n)  (+O(1) ceilings).
```

For `x`, every hit yields `e mod L = (j_table - j_query) mod L`; `k = +-g^(e mod L)` and `y(Q)` fixes the sign. Memory is `S = Theta(sqrt(n))` table entries, `O(S log n)` bits. With a memoryless/Floyd/Pollard claw walk or distinguished points, time remains `O(sqrt(N))` oracle samples, memory can be reduced to `O(1)` or a tunable smaller amount, and no preprocessing is needed.

### 3.2 Hidden-shift BSGS (deterministic interval)

Let `m = ceil(sqrt(L))`. Store `A_0,...,A_(m-1)` (`m` table samples; `S=m`). Since every `e' = e mod L` has `e' = i*m + r` with `0 <= r < m`, `i < ceil(L/m) <= m`, query `T_( -i*m mod L)` for `i=0,1,...`. When `i=floor(e'/m)`, `T_(-i*m) = A_(e'-i*m) = A_r` hits table position `r`, giving `e' = r + i*m mod L`.

- table/preprocessing: `m = Theta(sqrt(n))` samples and memory;
- queries: worst case `m`, average `m/2` over uniform `e'`; actual toy average `m + m/2 = 1.0607 sqrt(n)` total samples;
- every sample again costs one scalar multiplication (`~log n` EC additions).

This is the same `sqrt(n)` exponent as ordinary BSGS; the `x` sign quotient saves a `sqrt(2)` constant in sample count, but the per-sample scalar multiplication costs a `log n` factor in group additions. Ordinary BSGS in the group itself uses `~sqrt(n)` table entries and `~1.5 sqrt(n)` group additions total (one addition per step), so hidden-shift BSGS is not an improvement in group work.

### 3.3 FFT / convolution

For full sequences of length `N` (or `L` for `x`), with `omega` a primitive `N`-th root of unity,

```
T_j = A_(j+e)  =>  T_hat(m) = omega^(-m e) A_hat(m).
```

So if the **entire** sequences are known, a DFT gives the shift (from ratios of nonzero Fourier coefficients, followed by a discrete log in the `N`-th roots of unity, which is easy if `N` is smooth). But obtaining `T_0,...,T_(N-1)` requires `N = Theta(n)` oracle samples and `N` memory; the transform itself costs `Theta(N log N)` field operations, and exact Fourier transforms over finite fields may require a suitable extension containing the roots. Precomputing `A_hat` once still leaves `N` target samples per target, unless one already stores a full `value -> index` codebook of size `L` (which gives `O(1)` online lookup at `Theta(n)` preprocessing/memory). Either way:

```
FFT/full-sequence:  preproc + memory Theta(n), per-target queries Theta(n), total Theta(n log n) or worse
full codebook:      preproc + memory Theta(n), per-target 1 sample, total Theta(n)
```

Both are worse than `sqrt(n)`. No sparsity of `A_hat` is known; `A` is simply a multiplicative permutation (by `j -> g^j`) of all nonzero `x`-coordinates of the group, so generic sparse-Fourier tricks do not apply.

### 3.4 Subgroup / smooth-order decomposition, folding, and decimation

The index group `Z_N` is cyclic and may be smooth, but `E(F_p)` is still prime order `n`; there is no Pohlig-Hellman subgroup inside `E`. Two natural attempts also fail quantitatively:

**Folding.** For `d | N`, define `B_r(A) = sum_(t=0)^(N/d-1) A_(r+td)` (in any ring, e.g. `F_p`). If `e = qd + s`, then `B_r(T) = B_(r+s)(A)`, so folded arrays have hidden shift `e mod d` in `Z_d`. But computing one folded entry `B_r` costs `N/d` oracle samples. Solving hidden shift on `Z_d` costs `Omega(sqrt(d))` folded queries/entries per side, so the original-sample cost is

```
(N/d) * sqrt(d) = N / sqrt(d) >= sqrt(N)     for d <= N,
```

with equality only at `d=N` (the original full problem); for small factors it is worse. Computing all folded entries costs all `N` samples.

**Decimation.** For `d | N`, write `e = qd + s`, `0 <= s < d`, and set `A^(d)_j = A_(dj)` (period `N/d`). For correct residue `s`, decimated target is a shift of `A^(d)` by `q = e div d` on `Z_(N/d)`; wrong `s` samples another coset. Effective offsets are `g = gcd(L,d)` and candidate cost is `sqrt(g L)` (not `d sqrt(L/d)`); table reuse only changes constants. Asymptotic no-gain conclusion survives (`sqrt(gL) >= sqrt(L)`).

```
T^(s)_j := T_(dj - s) = A_(dj - s + e) = A_(d(j+q)) = A^(d)_(j+q).
```

For the correct residue `s = e mod d`, the decimated target is a hidden shift of `A^(d)` by `q=e div d` on `Z_(N/d)`; wrong `s` samples another coset. Effective offset count is `g=gcd(L,d)` and cost is `sqrt(gL)>=sqrt(L)` (not the old `d sqrt(N/d)` expression); smoothness of N only helps factoring n-1.

### 3.5 Preprocessing / multiple targets

Suppose a table of `S` `A`-samples is built once (memory `S`, preprocessing `S` oracle samples), and `M` targets `Q_i=[k_i]G` (independent shifts `e_i`) are attacked. For `x`, each target needs expected `L/S` target queries. Total samples:

```
S + M L/S.
```

Ignoring caps, the optimum is `S = sqrt(M L)` with total `2 sqrt(M L) = sqrt(2 M n)`. If `M >= L`, a full codebook `S=L` gives total `L + M` (one query per target). Consequences:

- Single target (`M=1`): minimum total `2 sqrt(L) = sqrt(2n)`, not `n^(1/3)`.
- Per-target online query `T` fixed: need table `S = L/T` (so `S*T = Theta(n)`); total `S+T` is minimized at `sqrt(n)`. To get online `T = n^(1/3)` one needs `S = Theta(n^(2/3))` preprocessing and memory, total `Theta(n^(2/3))` — the generic preprocessing tradeoff, excluded by total time and far worse than `sqrt(n)` memory.
- Multiple targets cannot make total work cube-root: total `>= sqrt(2 M n)` for `x` (or `2 sqrt(M N)` injective; `M<=L`), which is `>= sqrt(2n)` at M=1 and grows with M. E.g. M=n^(2/3) gives per-target online n^(1/6) but total n^(5/6).

This matches the generic advice/table tradeoff `S*T = Omega(n)` and is not special to Bernstein–Lange.

---

## 4. Lower bounds and caveats

- **Random-function oracle model (rigorous).** For a uniform random `f` on `N` inputs with a hidden shift `e`, a classical algorithm making `q_A` queries to `A` at index set `J` and `q_T` queries to `T` at index set `K` can distinguish at most the shifts in `J-K = {j-k mod N}`. If `J-K` misses a shift `e`, the queried `f`-inputs are all distinct under `e`, and the transcript has the same distribution as for `e`; hence constant success requires `q_A q_T = Omega(N)`, in particular `q = Omega(sqrt(N))`. With `S` table queries and `T` online queries the same union bound gives `S*T = Omega(N)` per target (or total `Omega(sqrt(MN))` for `M` independent shifts). For `f=x`, the state space is `L=N/2` and `sqrt(N)` is replaced by `sqrt(L)`.
- **Not unconditional for the specific `x` sequence.** `f=x` is algebraic, not a random oracle, so the random-function bound does not formally prove that no exotic coordinate-based algorithm beats `sqrt(n)`. That is the same open non-generic ECDLP problem: a sub-`sqrt(n)` hidden-shift algorithm for `A_j=x([g^j]G)` would translate (each oracle sample is just a scalar multiplication + coordinate read, `O(log n)` group ops) into a sub-`sqrt(n)` ECDLP algorithm using curve coordinates. No such algorithm is known; the only structural relation is the degree-`g^2` Lattès map above, which is the original hard DLP.
- **Generic-group lower bounds.** Nechaev/Shoup give `Omega(sqrt(n))` generic group operations for one-shot DLP; hidden-shift BSGS/rho matches `Theta(sqrt(n))` group-operation exponent (with a log-factor penalty in hidden-shift queries). The generic preprocessing tradeoff is `P*T = Omega(n)`, reproduced above. The `x`-coordinate identifies `+-P` and gives a legitimate constant `sqrt(2)` sample reduction, but no exponent change.
- **`n-1` factoring/primitive root caveats:** fully factoring `N` is required in the standard construction; it is heuristic `n^(o(1))` and practical for 256-bit `n`, so not a barrier; without a certified generator reduction is incomplete. A primitive root may be precomputed per curve once; the `g^j mod n` sequence costs one modular multiplication per sample.
- **FFT/subgroup caveats:** the random-oracle query bound assumes only black-box sequence queries; FFT uses the whole sequence, which costs `N` queries anyway and is consistent with `Omega(sqrt(N))`; subgroup folding/decimation also does not circumvent the query bound because `E(F_p)` has no smooth subspaces.

---

## 5. Toy experiment (six prime-order prime-field curves)

`hidden_shift_decimation_toy.py` uses the existing prime-order fixtures

| fixture | p | n | N=n-1 |
|---|---:|---:|---|
| T101 | 101 | 107 | 106 = 2·53 |
| T211 | 211 | 227 | 226 = 2·113 |
| T1009 | 1009 | 1013 | 1012 = 2²·11·23 |
| T2003 | 2003 | 2039 | 2038 = 2·1019 |
| T3001 | 3001 | 3019 | 3018 = 2·3·503 |
| T4001 | 4001 | 3917 | 3916 = 2²·11·89 |

All six were verified prime `p,n`, `#E(F_p)=n`, `G` on the curve, and `[n]G=O`. For each fixture the script factors `n-1` (toy `sympy.factorint`), finds a primitive root `g`, picks a target `k`, verifies the hidden-shift identity `T_j=A_(j+e)` for **all** `N` indices (plus direct scalar-multiplication spot checks), and verifies the `x` period `L=N/2` with `L` distinct values. Every x-collision candidate `k_cand = +-g^(j_table-j_query)` was checked against `k`; `y(Q)` resolves the sign.

Measured results (full output in `hidden_shift_output.txt`; runtime ~0.1 s):

| fixture | n | m=ceil√L | BSGS table+avg queries /√n | birthday mean T queries (theory L/m) | birthday table+mean /√n | x collision prob (=2/N) | y/x collision ratio | avg EC adds per sample |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 8 | 1.144 | 6.47 (6.62) | 1.399 | 0.018868 | 1.028 | 9.30 |
| T211 | 227 | 11 | 1.105 | 10.33 (10.27) | 1.416 | 0.008850 | 1.058 | 10.56 |
| T1009 | 1013 | 23 | 1.084 | 22.34 (22.00) | 1.425 | 0.001976 | 0.990 | 14.44 |
| T2003 | 2039 | 32 | 1.072 | 31.08 (31.84) | 1.397 | 0.000981 | 1.009 | 15.54 |
| T3001 | 3019 | 39 | 1.071 | 39.08 (38.69) | 1.421 | 0.000663 | 0.987 | 15.74 |
| T4001 | 3917 | 45 | 1.075 | 39.96 (43.51) | 1.358 | 0.000511 | 0.981 | 16.97 |

- `T1009` (`N=1012`, 23-smooth) and `T4001` (`N=3916`, largest prime factor 89) show the same `sqrt(n)` scaling as the others: smooth `n-1` gives no gain.
- Log-log slopes (ordinary least squares on `ln n`): birthday mean target queries `0.513` (theory `0.500`), birthday table+mean queries `0.496` (theory `0.500`), hidden-shift BSGS table+avg queries `0.484` (theory `0.500`; finite `ceil` effects). Measured slopes are consistent with `1/2`.
- `m=ceil(sqrt(L))` table samples; BSGS average query count `(1/L) sum_e' (floor(e'/m)+1)`. Birthday trials: 300 per fixture, table of `S=m` random `A` indices, random target shift and random `T` indices; all collisions recovered the correct `e mod L`.
- Per-sample scalar multiplication cost: measured average EC additions `9.30..16.97` for bit lengths `7..12` (basic double-and-add), versus `1` EC addition per ordinary BSGS/rho step. At 256 bits this is roughly `~1.5*256` EC additions per hidden-shift sample with basic binary multiplication (fixed-base windowing can reduce the constant, at the cost of extra precomputed tables, but remains `n^(o(1))` per sample and cannot make it one addition).

---

## 6. Scope and honest conclusion

- **Curves:** ordinary nonsingular prime-field curves of prime order `n ~ p`, odd `n`, full target point `Q`; six small fixtures only. No special small-embedding-degree, anomalous, or auxiliary-input curves are assumed.
- **Proved/derived:** exact hidden-shift identity; `x` period `N/2` and sign ambiguity; collision probabilities; birthday/BSGS/FFT/folding/decimation/preprocessing cost formulas; random-function query lower bounds; `n^(o(1))` factoring/primitive-root cost (GNFS heuristic) and per-sample scalar-multiplication overhead.
- **Measured:** identity for all indices on six fixtures; `sqrt(n)` slopes `0.48..0.51`; collision probabilities; per-sample EC addition counts. Toy scale does not prove asymptotic lower bounds for the algebraic `x` sequence, only consistency with the oracle analysis.
- **Unresolved/open:** a sub-`sqrt(n)` algorithm exploiting the specific Lattès sequence `x([g^j]G)` would be a new non-generic ECDLP algorithm; nothing in this reformulation supplies one. Any total cube-root algorithm would need a genuinely new algebraic mechanism outside the exhausted routes.

**Final verdict:** hidden-shift/decimation in the multiplicative scalar index is an exact restatement of ECDLP, not a faster algorithm. All classical routes remain at `Omega(sqrt(n))` (with best `x` constant `sqrt((n-1)/2)` and a per-sample scalar-multiplication penalty); total cube-root time is not obtained.
