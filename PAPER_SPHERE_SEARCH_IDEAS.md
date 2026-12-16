# Zhang preprint §4 sphere/search ideas: extraction and assessment for the practical prime-field `O(n^(1/3+o(1)))` goal

**Source:** Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time* (16 Dec 2026 preprint), extracted full text `temp/opencode/ec_dlog_sqrt12_full.txt`, §1.2, §4.1–§4.3 (with §3.2–3.3 and §5–§10 used for cost checks); `RESEARCH_LOG.md` §281 and workspace status files for the practical goal.

**Status of this note:** idea extraction only. **No `O(n^(1/3))` or ECDLP breakthrough is claimed.** Practical non-Bernstein ordinary prime-field `O(n^(1/3+o(1)))` ECDLP remains open/unachieved. The preprint itself is primarily AI-generated, explicitly awaits human review, has no end-to-end verification of its explicit constant, and states that neither time bound predicts a practical crossover.

**Files:** this note creates only `PAPER_SPHERE_SEARCH_IDEAS.md`; no existing file was modified.

---

## 0. Notation trap (read this first)

The paper's `n` is **not** the group order. It sets

```
n_paper = 3 + ceil(log2 q)          (bit length of the field size)
X_n     = sqrt(n_paper * log2 n_paper)
```

and its `[i]P = Q` has `i < #E(k) < 2^{n_paper}`. In this note, let

```
b = ceil(log2 n) ~ n_paper          (bit length; a 256-bit curve has b = 256)
n = |E(F_p)| ~ p ~ 2^b              (workspace group order)
```

Thus everywhere the paper writes `a ~ sqrt(n)`, it means **`a ~ sqrt(b) = sqrt(log2 q)`**, not `sqrt(group order)`. Likewise `d ~ sqrt(12 b / log2 b)` and `g = ceil(a/d)` are `log`-scale quantities. The paper's total time is `L_q[1/2, sqrt(12)] = 2^{(sqrt(12)+o(1)) sqrt(b log2 b)} = n^{o(1)}` asymptotically, much better than `n^{1/3}` in exponent, but with huge concrete constants and hidden `2^{O(sqrt b)}` factors; see the tables below.

---

## 1. What §1.2 and §4 actually construct

### 1.1 Primary-component removal (§4.1): polynomial, not a speed mechanism

- Point count `N_E = #E(k)` by Schoof (or the cited prime-field point-counting theorem): **polynomial bit time in b** (deterministic).
- Strip exact powers of `2` and `p` from `N_E`; for each nontrivial pairwise-coprime block `N_j`, project `P,Q` by `N_E/N_j` and solve separately; combine logs by CRT modulo `ord(P)`. All polynomial.
- `ℓ = 2` block: standard Pohlig–Hellman base-2 digit recovery. `ℓ = p` block: in short form, the logarithmic differential `df_R/f_R = c(R)ω` (Semaev) with `c(O)=0` is additive; computed by recording the linear coefficient in Miller's addition chain in `O(log p)` field ops per digit. Polynomial.
- **No odd small-prime factor removal is performed** beyond separating blocks; the remaining odd prime-to-`p` divisor `M` (essentially `r = ord(P)` on a prime-order ordinary curve, with `r > 8aB`) is handed whole to the sphere search. On a generic prime-order curve in a prime field (`p ∤ #E`), the two removed components are trivial, so §4.1 does **not** reduce the hard instance at all.

### 1.2 Digit-vector parameters (§4.2, equation (4.1))

Exact integer definitions:

```
a      = ceil(sqrt(b))
d      = ceil(sqrt(12 b / ceil(log2 b)))
g      = ceil(a/d)
A_rad  = 2^{ceil(b/(2a))}
B      = A_rad^2 + 1                 (odd)
Y      = B^g
J*     = a (B - 1)^2 / 4
```

Consequences used by the paper: `log2 B = b/a + O(1) = Theta(sqrt b)`, `g d >= a`, `g d <= a + d`, `B^a > 2^b > q`, and `log2 Y = b/d + O(sqrt b)`. In `L`-notation:

```
B = 2^{Theta(sqrt b)} = exp(Theta(sqrt(log q)))
log2 Y = (1/sqrt(12) + o(1)) X_n,      i.e. Y = L_q[1/2, 1/sqrt(12)]
a = Theta(sqrt b),  d = Theta(sqrt(b/log b)),  g = Theta(sqrt(log b)),  gd = O(sqrt b)
```

At deployed sizes the integer ceilings matter a lot (`g = 1` through b = 512, so `Y = B`); see Table 1.

### 1.3 Balanced digits and Isolation Lemma 4.1

Represent a scalar `i` in the interval around a center `C` by a digit vector `x in Z^{k0}` (`0 <= k0 <= a`):

```
val(x) = sum_{j=0}^{k0-1} B^j x_j,         i = C + val(x),
||x||_2^2 = J,      J <= J* = a (B-1)^2 / 4.
```

A representation is **balanced** when `|x_j| <= (B-1)/2` for all `j`. Since `B` is odd, the balanced digits are integers, and if `|i-C| <= (B^{k0}-1)/2` the balanced digit vector exists.

**Lemma 4.1 (Isolation; exact deterministic, not a probabilistic isolation lemma).** If `|i-C| <= (B^{k0}-1)/2`, then among *all* vectors `x in Z^{k0}` representing `i-C` (with unrestricted squared norm), the balanced expansion is the unique shortest one; every other representation has squared norm larger by at least 2.

Proof mechanism (carry argument): for two representations `x, y` of the same integer, let `u = x-y`. Successive reduction mod `B` gives integers `t_0 = t_{k0} = 0` with `u_j = B t_{j+1} - t_j`, and with `Delta_j = t_{j+1}-t_j` one obtains

```
sum_j u_j^2 = (B-1)^2 sum_j t_{j+1}^2 + B sum_j Delta_j^2,
sum_j |u_j| <= (B-1) sum_j |t_{j+1}| + sum_j |Delta_j|.
```

With `|x_j| <= (B-1)/2`,

```
||x+u||^2 - ||x||^2 = sum_j (u_j^2 + 2 x_j u_j)
                    >= sum_j (u_j^2 - (B-1)|u_j|) >= sum_j |Delta_j|.
```

A nonzero carry sequence starts and ends at zero, so `sum_j Delta_j = 0` with some nonzero `Delta_j`, hence `sum_j |Delta_j| >= 2`. Done.

**Important scope:** uniqueness is for representations of the **same integer** `i-C`, not for different integers congruent mod `r` or for factor-base tuples. The sphere `||x||^2 = J` in general contains many vectors representing other scalars; §4.2 excludes them by choosing center intervals of width `< r`.

### 1.4 Sphere query and weight support (§3.3, §4.2, §4.3)

The rank-2 elliptic net weight `Omega(v)` of (3.9) is built from a chain `0=A_0<...<A_t=M` with odd differences `b_j=A_{j+1}-A_j`, regularized quotients `C_{b,v}`, and ordinary nets; Proposition 3.2 gives the regular identity `Omega(v) = C_{M,v} W_{Mv+2e} prod_{h=1}^{t-1} W_{2A_h v+e}` and, when `M` annihilates `P,Q`, `Omega(v) != 0` **iff** the represented point `R_v = O`.

- Order query: `v = (i)` on `P`; `Omega(v) != 0` iff `[i]P = O` (for odd `i`-type multiples; combined with chain handling).
- Search/log query: `v = (i, -1)` on `P,Q`; `Omega(v) != 0` iff `[i]P = Q`. `Q=O, ±P` are tested first.
- Each sphere query is a sum of `D*` expressions of the form (4.6):

```
sum_{||x||_2^2 = J}  prod_{mu=1}^{h0} W_{v_mu(x)}  prod_{nu=1}^{h1} C_{b_nu, w_nu(x)}  prod_rho Q_rho(x)^{c_rho}
```

with indices integral affine functions of `x`, `h0 <= 4d-1`, `h1 <= d`, `b_nu <= Y` positive odd, `c_rho in k^×`, `Q_rho` integer-valued of degree at most 2, and index norm bounds `H_W <= Y D*`, `H_C <= D*` on the sphere (here `D* = 2^{O(sqrt b)}` denotes unspecified `2^{O(sqrt b)}` factors; see §2.6).

`Omega(C+val(x))` is nonzero on **all** `s` such that `[s]P=Q` (or `[s]P=O`), not only on the sought representative. Isolation therefore has two ingredients:

1. **Center/interval isolation:** choose `k0,C` so the set of represented integers `C+val(x)` over the relevant ball has width `< r` (and stays in a range containing at most one solution). Then only one scalar can have nonzero weight.
2. **Radius isolation:** on the sphere with `J = ||x_bal||^2`, Lemma 4.1 says the balanced vector is the unique representation of that scalar, so exactly one term of the sum can be nonzero; no cancellation. (The paper notes there may be cancellation on non-decisive spheres.)

**Order (§4.2).** Test positive multiples up to `8aB` directly (solving the whole component by enumeration if a return occurs). Otherwise scan

```
1 <= k0 < a,   4a <= A <= 8aB + 1,   C = A B^{k0},   0 <= J <= J*.
```

Take the least witness extracted from all nonzero sums. Existence: pick the largest `k0` with `8aB^{k0} <= r`; since `B^{k0}` is odd, `A = round(r/B^{k0})` gives `|r-C| <= (B^{k0}-1)/2`, and at that center the shortest sphere of `r-C` has the unique balanced vector, hence a nonzero sum. As written the algorithm scans all `(k0,A,J)` triples; only multiples of `r` contribute to nonzero sums, and verification/scalar checks identify the least.

*Literal-reading caveat:* the printed sentence "this entire family of spheres lies in `(0,2r)`" is too strong for the full range `A <= 8aB+1`, `k0` up to `a-1` (centers reach `~8aB·B^{a-1}`, far above `2r` when `k0` is near `a-1`). Correctness needs only the chosen `k0` (where `8aB^{k0} <= r` makes every center's ball interval width `< r`, so each center has at most one contributing multiple of `r`), existence of the nonzero sphere at `A ~ r/B^{k0}`, and selection of the least positive verified witness. A formal write-up should restrict `A` per `k0` or state the minimum-with-verification argument.

**Logarithm / search (§4.2).** Keep that `k0`. Scan centers `C = A B^{k0}` for `0 <= A <= ceil(r/B^{k0})` and `0 <= J <= J*`. Each center's represented interval has width `<= sqrt(a)(B^{k0}-1) < r` (using `8aB^{k0} <= r`). Every solution in `[0,r)` has a nearby center with a balanced representation; its shortest sphere has exactly one nonzero term. Thus all sums vanish in the no-solution case, and any extracted witness is reduced mod `r` and verified (reject if `[i]P != Q`).

**Prefix extraction.** A nonzero sphere sum splits disjointly by the top digit `v = x_{k0-1}`:

```
sum_{||x||^2=J} f(C+val(x)) = sum_{|v| <= sqrt(J)} sum_{||x'||^2 = J-v^2} f((C+vB^{k0-1}) + val(x')).
```

If the left side is nonzero, some slice is nonzero. For each `v` with `|v| <= sqrt(J)`, query the lower-dimensional sphere `(C+vB^{k0-1}, k0-1, J-v^2)`; fix a `v` with nonzero subsum, set `J <- J-v^2`, `C <- C+vB^{k0-1}`, `k0 <- k0-1`, and repeat to dimension zero. Cost: at most `a(2 sqrt(J*)+1)` full-sphere queries per extracted witness. On a non-decisive sphere `|v|` may exceed `(B-1)/2`; isolation is only needed on the decisive sphere to guarantee a single nonzero term. The digits recovered give the candidate scalar; verify directly. Note that each slice query is a new sphere sum with a shifted center/scalar, not merely a relabeling of one evaluation.

**Query count hidden in "`D*` queries."** The paper summarizes "there are at most `D*` queries including recovery." As printed, the scans are concretely:

```
# order-stage sphere queries  <= (a-1) * (8aB - 4a + 2) * (J* + 1)
# log-stage sphere queries    <= (8aB + 1) * (J* + 1)     (since r/B^{k0} < 8aB)
# prefix recovery queries     <= a * (2 floor(sqrt(J*)) + 1)   per extracted witness
```

Numerical values are in Table 1. At `b = 256`: order scan about `2^60.9`, log scan about `2^57.0`, recovery about `2^22.0` sphere queries. Thus "`D*`" is not a small constant; it absorbs at least a `B^3`-scale factor (order scan `~ a^3 B^3`) before the cost of evaluating one query. Since total node calls are bounded by `D* Y^2` and each query needs at least one node call, the printed scan alone forces `D* >= 2^29` at `b = 256` (and `D* >= 2^38.5` at `b = 512`) if the total bound is to hold.

### 1.5 Large multiples with short coefficients (§4.3)

This section is an algebraic degree-control device; it is independent of the theta evaluation in the sense that it is a change-of-variables identity for nets, but it exists specifically to make the later theta/truncation degrees `L[1/2]`-small rather than `2^{2b}`.

1. **Short chain for `M`.** Write `M` in base `Y = B^g`; split each nonzero even digit `c` as `(c-1)+1`. The resulting positive odd digits times place values give the telescoping chain of (3.9) with at most `2d` steps, and each term has at most `4d-1` ordinary nets and at most `d` small quotients, because

```
C_{c Y^h, v} = C_{c, Y^h v} * prod_{j<h} C_{Y, Y^j v}.        (4.3)
```

A factor with `c=1` costs nothing.

2. **Short columns (`s = O(a+gd) = O(sqrt b)`).** Use integer columns `B^j e_1` (and, if needed, `Y^j e_2`) in the original rank-2 index lattice. For ordinary indices, multiply the base-`Y` coefficients of the fixed endpoint by the base-`B` coefficients of the unknown integer, keeping the **convolution without carries**. Endpoint coefficients are `O(Y)`, each input/center digit is at most `D*`, and fixed centers after extraction have `O(a)` base-`B` digits (`|value| <= (10aB+2)B^a`); hence `O(a+gd)` columns suffice. Quotient indices need only a shift by `Y^j`. The old index `i` (a `b`-bit integer, potentially degree `~i^2 = 2^{2b}`) is replaced by a vector of `s = O(sqrt b)` coordinates of height `H_W <= Y D*` (ordinary) or `H_C <= D*` (quotients).

3. **Avoiding degenerate columns.** Keep first column `e_1`; shift each later column by a small multiple of `e_1` to avoid `O` and all previous points and their negatives, subtracting the same multiple from the first coefficient. At column `j` there are O(j) exclusions; shifts `0,...,2j-1` give distinct points once `r > 2j-1` (eventually true since `r > 8aB`, `j = O(a)`). In the odd block every nonidentity point automatically has `Z_j != 0`. Shifts are fixed preprocessing choices; they change the transformed net but not the represented point equation.

4. **Change of variables.** For column matrix `T` with columns `t_j`, Stange's net transformation gives

```
W_{Tv}  = J(v) * \tilde W_v  (new net on columns t_j),        (4.4)
C_{b,Tv} = J(v)^{b^2-1} * \tilde C_{b,v},                     (4.5)
J(v) = prod_j W_{t_j}^{A_j(v)} * prod_{i<j} W_{t_i+t_j}^{v_i v_j},   A_j(v)=2v_j^2-v_j sum_i v_i.
```

`J(e_1)=1` and `J(v+e_1)J(v-e_1)=J(v)^2` (from (3.5)), so `X_v` and `W_v^2` acquire the same factor and the regular quotients transform compatibly; all fixed bases are nonzero and the identity extends across zeros by regularity.

5. **Precomputation for fixed large endpoints.** For a fixed rank-`<=2` net evaluate a large fixed index `v` by choosing `b` to be its residue vector mod 2 (or `2e_1` if all entries even), so `W_b = 1` or `Z_1`; set `u=(v+b)/2`, `w=(v-b)/2` and use the doubling identity `W_v W_b = W_{u+e}W_{u-e}W_{2w} - W_{w+e}W_{w-e}W_{2u}`. At depth `j` all indices stay within max-norm distance 4 of `v/2^j`, so memoization keeps a bounded number per level; precomputation is **polynomial bit time in b**. This is the only serious "preprocessing"; no large orbit/table precomputation is used.

6. **Resulting degree bounds.** Each summand of (4.6) has, after clearing denominators,

```
e0 = h0 H_W^2 + (H_C+2)^2 sum_{nu=1}^{h1} b_nu^2,
weighted degree of cleared G <= 60 s^2 e0,       deg G <= K <= Y^2 D*,
K >= max(4Y^2, 128 s^2 (e0+1)),
number of interpolation nodes N = 1 + E* + 3 K r0 J0 <= Y^2 D*,
```

where `s = O(a+gd) = O(sqrt b)` is the rank/number of columns. Underlying single-factor degrees: Lemma 3.1 gives `D^{H^2} W_v in A` of weighted degree `O(s^2 H^2)`; (3.8) gives `D^{(H+2)^2 b^2} C_{b,v} in A` of weighted degree `<= 30 s^2 (H+2)^2 b^2`. In terms of practical scale, `K >= 4Y^2` means even a single truncated-series array has at least `~1.7e10` coefficients at `b=256` and `~1.1e15` at `b=512`.

### 1.6 What §4 does *not* contain

- No factor base, no point decomposition, no index calculus, no linear algebra over factor-base logs. The unknown is the scalar `i` itself; `Omega(i,-1)` directly tests `[i]P=Q`.
- No theta-series/Gaussian-sum evaluation: that is §5–§9 and Appendix A. §4 only defines a witness function, isolates a unique shortest digit vector, and produces sphere queries that it hands to that evaluator.
- No generic square-root birthday step (Pollard/BSGS) and no MITM/6SUM table. The query enumeration is deterministic and exhaustive over parameter triples, not collision-based.

---

## 2. Cost classification and concrete numbers

### 2.1 Polynomial vs generic enumeration/sqrt vs L[1/2]

| Component | Nature / cost | Notes |
|---|---|---|
| §4.1 Schoof point count; remove 2- and p-primary blocks; CRT | **Polynomial in b** bit ops | No odd small factors removed; prime-order ordinary curve leaves the full odd `M ~ r`. |
| §4.3 net column setup, rank-2 doubling precomp, fixed shifts | **Polynomial bit time in b** (paper states this) | Produces `s = O(sqrt b)` columns; later causes `2^s` branch/dimension overhead. |
| Balanced expansion / Isolation Lemma 4.1 | **Polynomial integer arithmetic** (`O(k0)` check, tiny exhaustive proof) | Exact deterministic unique-shortest-representation statement; no probabilistic isolation. |
| Center/radius/k0 enumeration for order/log | **Exponential in `sqrt b`**, concrete `~B^3 polylog = 2^{57}..2^{61}` queries at `b=256`; no birthday/sqrt gain | Hidden inside `D*`; asymptotic `n^{o(1)}` only because `B = exp(Theta(sqrt b))`. |
| Prefix extraction | `a(2 sqrt(J*)+1) ~ O(a^{3/2} B)` full-sphere queries per witness (`2^{22}` at `b=256`) | Works for any exact sphere-slice oracle; requires new center/radius query per slice. |
| Sphere sum evaluated by naive enumeration | **Generic exhaustive enumeration**: a shell at Zhang parameters contains `n^{1-o(1)}` lattice points; ball contains `~B^a ≈ n` points | For m=6 six-dim digit sphere, shell occupancy `Omega(B^4)` by pigeonhole; total scan `B^6=n`. Worse than Pollard/BSGS/MITM. |
| Actual sphere sum evaluation (§5–§9, App. A) | **`L[1/2, sqrt(12)]`**: total `T <= D*(Y^10 + Y^6 b^{d/2})` bit transitions (single tape) | Theta degeneration to nodal curve, rational common weights Lemma 6.1, slope splitting, late denominator division/interpolation, auxiliary CRT, damped Gaussian/lattice sums in `s=O(sqrt b)` dims. **This is the entire source of subexhaustive speed.** |
| `D*` accounting | `2^{O(sqrt b)}` unspecified; covers `B^3`-scale query counts, `2^s` branch choices, `(2g+4)^d` slope partitions, Gaussian dimension `2^{O(s)}`, rational denominator/bit lengths, auxiliary primes | At `b=256`, query counts force `D* >= 2^29` relative to `Y^2`; `2^s` alone is `>= 2^36` for `s ~ 36`. |
| Model | Single-tape bit transitions, not field ops | Ignoring tape traversal, outer record-op count is `D* Y^8` and node work `D* Y^6 b^{d/2}`; `Y^10` in (10.5) comes from multiplying outer ops by live-array size `<= D* Y^2` bits. |

### 2.2 Where the `L[1/2, sqrt(12)]` comes from (why §4 alone is not enough)

- Truncated series degree `K` and node count `N` are `Theta(Y^2 D*)` (at least `4Y^2`). Outer series arithmetic (convolution/Horner/interpolation) costs `D*(K^4 + NK + N^3) <= D* Y^8` record ops. Node-local evaluation: at most `D* Y^2` node calls total (including all search queries), each node has at most `D* Y^4` interval-sum/frequency tuples, each tuple costs `D* b^{d/2}` ops (Theorem 9.1: `2^{O(s + d loglog b)} (1+X_n)^d poly(b)`), giving total local `D* Y^6 b^{d/2}`.
- Single-tape simulation multiplies outer record ops by live storage `<= D* Y^2` bits, yielding `T <= D*(Y^10 + Y^6 b^{d/2})`.
- Optimizing `d = alpha sqrt(b/log2 b)`: normalized logarithmic bound `max{10/alpha, 6/alpha + alpha/2}` is minimized at `alpha = sqrt(12)`, giving `sqrt(12)` from the second term (`6/alpha + alpha/2 = sqrt(12)`); at `alpha=sqrt(12)`, `10/alpha = 2.887 < 3.464 = sqrt(12)`. So the leading constant is set by node-local evaluation `Y^6 b^{d/2}`, not by the tape `Y^10`.
- `D* = 2^{O(sqrt b)}` contributes `o(sqrt(b log b))` in the normalized exponent, but its hidden constant in `O(sqrt b)` is not explicit in the paper and can dominate finite-size cost. The paper's own table shows this is an asymptotic single-tape result, not a practical routine.

### 2.3 Table 1: paper parameters and concrete costs at deployed bit sizes

All exponents are base-2 logarithms (`log2`) of the exact integer quantities from (4.1)/(4.2)/(5.2)/(7.4); `Y^6 b^{d/2}` is the node-local term without the hidden `D*`; `rho` is generic Pollard `2^{b/2}`; `target` is workspace cube-root `n^{1/3}=2^{b/3}`.

| `b` | `a,d,g` | `B` (log2) | `Y` (log2) | `J*` (log2) | order scan queries (log2) | log scan queries (log2) | recovery queries (log2) | `K_min=4Y^2` (log2) | `Y^10` (log2) | `Y^6 b^{d/2}` (log2) | rho (log2) | `n^{1/3}` (log2) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8, 12, 1 | 8.01 | 8.01 | 17.00 | 33.81 | 31.01 | 12.50 | 18.01 | 80.06 | 84.03 | 32 | 21.33 |
| 128 | 12, 15, 1 | 12.00 | 12.00 | 25.58 | 47.63 | 44.17 | 17.38 | 26.00 | 120.00 | 124.50 | 64 | 42.67 |
| 256 | 16, 20, 1 | 16.00 | 16.00 | 34.00 | 60.91 | 57.00 | 22.00 | 34.00 | 160.00 | 176.00 | 128 | 85.33 |
| 512 | 23, 27, 1 | 24.00 | 24.00 | 50.52 | 86.51 | 82.05 | 30.79 | 50.00 | 240.00 | 265.50 | 256 | 170.67 |

Notes:
- At `b=256`, `a=16`, `B=65537`, `J*=2^34=17,179,869,184`; the order scan is `(15)*(8*16*65537-64+2)*(2^34) ≈ 2.16e18 = 2^60.9` sphere queries, and log scan `≈ 2^57.0`. Prefix recovery is `16*(2*131072+1) ≈ 4.19e6 = 2^22.0` queries.
- Even dropping `D*` entirely, `Y^6 b^{d/2} = 2^176` at `b=256` (and `2^160` for `Y^10`) is far above Pollard rho `2^128` and the cube-root target `2^85.3` (the `2^86` scale often quoted for P-256). With the query-count-forced `D* >= 2^29`, the paper's total bound is `>= 2^205` at `b=256`.
- At `b=512`, the node-local term is `2^265.5 > rho 2^256` even before `D*`; at `b=1024` the raw asymptotic formula eventually drops below `b/2`, but the hidden `D*` constant and the array length `K >= 4Y^2 = 2^66` coefficients remain incompatible with practice. The paper explicitly disclaims a practical crossover.
- `K >= 4Y^2` is a concrete memory/array lower bound: `>= 2^34` coefficients at `b=256`, `>= 2^50` at `b=512` (and `D*`/rational-weight tables can store up to `D*`-bit entries). Live arrays are bounded by `D* Y^2` bits.

---

## 3. Assessment for practical ordinary prime-field algorithms

### 3.1 Core structural mismatch

Zhang's spherical search operates on the **scalar-digit space of multiples of a fixed point `P`**: `x in Z^{k0}` encodes `i = C + sum B^j x_j`, and `Omega(i,-1)` is a rational function on `E^2` whose nonvanishing is equivalent to `[i]P=Q`. The fast evaluator works because the summand is a theta/elliptic-net function of a single *scalar-multiple index*; degenerating all points together to a nodal curve turns the sphere sum into Gaussian sums over a lattice of dimension `s=O(sqrt b)`.

A prime-field index-calculus / bounded-decomposition algorithm instead has a factor base of points selected by **field coordinates** (e.g. small `x`), whose scalar logs are pseudorandom and unknown. There is no scalar digit vector encoding the 6-tuple of factor-base indices, no `Omega`-type weight that is cheap to evaluate in closed form over the coordinate box, and no nodal degeneration summing over arbitrary factor-base points. The theta magic is not a generic summation primitive that can be plugged into an arbitrary weight: it relies on `W_v`, `C_{b,v}` theta expansions for multiples of fixed columns (5.6)–(5.7), and the digit-weight rational identity Lemma 6.1; the `2^s` branch choices and `s`-column theta data are specific to that net.

Consequently the spherical isolation machinery can be imported only as **combinatorial oracle-self-reduction lemmas** (balanced uniqueness, center/radius isolation, prefix fixing, short-column net encoding), not as the speed engine that would make factor-base queries sub-MITM. The speed engine (§5–§9) does not transfer to arbitrary factor-base coordinate sums.

### 3.2 Can it replace Pollard rho / BSGS?

**No, not in any practical sense, and not without building the theta evaluator.**

- Naively, a sphere-sum query is answered by enumerating the lattice points on `||x||^2=J`. At Zhang's parameters the shell has `~R^{a-2}` points with `R=sqrt(J*) ~ sqrt(a) B/2`, which is `B^{a-2}·2^{O(sqrt b log b)} = n^{1-o(1)}` points (the whole ball holds `~B^a ≈ n` digit vectors). One query costs `n^{1-o(1)}`, and scanning centers/radii visits all `n` scalars (up to `n^{o(1)}` duplication), i.e. generic exhaustive search, **worse than Pollard rho/BSGS `n^{1/2}`**. There is no birthday collision; sphere parameters partition the scalar interval deterministically rather than hashing into a birthday set.
- With the full theta/Gaussian evaluator, the asymptotic exponent `2^{O(sqrt(b log b))}` eventually beats `2^{b/2}`, so it is a genuine subexponential (indeed `n^{o(1)}`) algorithm, but the concrete cost at deployed sizes is far above rho (Table 1: `2^176` node-local and `Y^10=2^160` at `b=256` vs rho `2^128`, even before hidden `D*` and `D* >= 2^29`). The `K >= 4Y^2` series arrays, `2^s` branches, and high-precision rational/Gaussian arithmetic rule out replacement of rho/BSGS at practical curve sizes.

### 3.3 Can it accelerate m=6 bounded decomposition (`B=n^{1/6}`, target per-target `O(B)`)?

Workspace baseline at `b`-bit `n`, `beta=1/6`: `B = n^{1/6}=2^{b/6}`; preprocessing/space `U=O(B^2)=n^{1/3}`; cube-root total requires per-target query `Q=O(B)=n^{1/6}`; generic 3+3 MITM costs build `B^3` table and `B^3=n^{1/2}` time per target, total `B*B^3=B^4=n^{2/3}` for `B` relations. At `b=256`: `B=2^42.7`, `U=2^85.3`, per-target goal `2^42.7`, MITM per target `2^128`, total `B^4=2^170.7`.

**Direct answer: no sub-MITM/sub-`B^4` import.** Three separate obstructions:

1. **No witness weight / no reason to sphere-partition.** For an arbitrary factor base `C` of size `B`, the decomposition predicate is `P_{x_1}+...+P_{x_6}=Q` on the index box `x in [B]^6`. There is no analogue of `Omega(i,-1)` that is nonzero exactly on witnesses and whose sphere sums have a closed form; the exact delta weight leaves the full hard 6SUM. Splitting the six indices into a quadratic shell `sum x_i^2=J` does not decouple the group equation: you can key 3+3 MITM tables by `(partial_sum, partial_norm)`, but that adds a key, never removes table entries (still `B^3` entries), so MITM gets no faster and the target query stays `B^3`.

2. **Pigeonhole shell barrier.** On the `m=6` index box `[-(B-1)/2,(B-1)/2]^6` (or `[0,B-1]^6`), any integer-valued quadratic form `Q(x)` with coefficients polynomial in `B` has only `O(B^2)` distinct values (its range is an integer interval of length `O(B^2)`). Hence at most `O(B^2)` nonempty spherical shells partition `B^6` tuples, and some shell has

```
>= B^6 / (O(B^2)) = Omega(B^4)  tuples.
```

For the standard norm the image has `<= 6B^2/4+1 = O(B^2)` values too. At `B=n^{1/6}=2^{42.7}`, a shell has `Omega(B^4)=2^{170.7}` tuples; even an **omniscient** oracle that names the decisive shell and enumerates it pays `B^4` per target, which is `B=2^{42.7}` times the per-target MITM cost `B^3=2^128`, and scanning all shells for one fixed target touches all `B^6=n=2^256` tuples. If instead one uses Zhang's `a`-dimensional digit encoding with base `B=n^{1/6}` (so `B^a >= n` requires `a >= 6`), shells near the typical radius have `>= n/(aB^2) = n^{1-o(1)}` points, even worse. Total decisive-shell enumeration for `B` targets is `B^5=n^{5/6}=2^{213.3}`, above total MITM `B^4=2^{170.7}` and cube-root total `B^2=2^{85.3}`.

3. **Prefix extraction needs an oracle and does not create one.** Grant an abstract exact sphere-slice oracle `O(C,J)` returning whether the witness sum on a sphere is nonzero. For a fixed target decomposition there is a single center (the target `Q` enters the weight), but `J` ranges over `O(B^2)` values, so locating a nonzero shell already costs `O(B^2)` oracle calls; prefix extraction costs at most `6(2 sqrt(J*)+1)=O(B)` further full-sphere calls (or `O(6 log B)` slab calls if the oracle accepts coordinate-slab restrictions and can be binary-searched). Total `O(B^2)` oracle calls per target (with binary-search/slab improvements only if the oracle supports them). To meet the per-target `Q=O(B)` goal with `O(B^2)` full-sphere calls, each call would need cost `O(1/B)` (impossible); even an `O(1)`-per-call magic oracle gives `O(B^2)=n^{1/3}` per target and `O(B^3)=n^{1/2}` total for `B` relations, only matching rho, not cube root. Matching MITM `B^3` per target only requires call cost `O(B)`, but constructing any exact shell-sum oracle with sub-shell-size cost is the missing 6SUM breakthrough itself. Moreover, balanced uniqueness/center-radius isolation **does not apply to tuples**: many factor-base tuples can sum to `Q`, and the index tuple is not the base-`B` expansion of a single scalar; there is no unique shortest representation to isolate a single witness in a shell. So prefix extraction cannot be used for witness isolation in the factor-base setting in the way §4.2 uses it for the scalar-log setting.
   - What if one ignores factor bases and directly applies Zhang's scalar sphere search to solve `[i]P=Q`? That is Zhang's actual algorithm; it needs the full theta evaluator (§5–§9), has the costs in Table 1, and does not produce bounded-decomposition relations in a coordinate factor base.

**Hidden exponential/degree factors that make this concrete:** the lift to `s=O(a+gd)=O(sqrt b)` columns (36 at `b=256`) replaces a huge index by short coordinates, but costs `2^s` branch choices in §5.1 (`2^36 ≈ 6.9e10` at `b=256` before other `D*` factors), slope partitions `(2g+4)^d`, Gaussian dimension `s+O(d loglog b)` with `2^{O(s)}` time/space in Theorem A.1, rational denominators/weights of bit length up to `D*`, and `K,N = Theta(Y^2 D*)` series arrays. In a hypothetical factor-base import, the short-coordinate lift would similarly need `s` columns to encode six factor-base indices or scalar digits and still pays `2^s` or shell `B^4`; no hidden `D*` cancellation occurs.

### 3.4 6SUM/3SUM indexing and linear algebra?

- **6SUM:** The shell pigeonhole above is a direct obstruction for any quadratic partitioning of the six indices: max shell `Omega(B^4)`. It cannot improve the ACL-style `B^4` total / `B^3` per-target MITM baseline; even a single decisive shell is already `B^4` per target, and the target `O(B)` is `B^3` below that. A quadratic sphere constraint couples all six coordinates; splitting `Q(x)=Q_L(x_L)+Q_R(x_R)` preserves 3+3 separability only by enlarging each 3-sum key with a partial norm, which does not shrink the `B^3` table or query count.
- **3SUM indexing:** No reduction of 3SUM-indexing pair barriers; the sphere equation is an extra independent quadratic constraint, not a pair-separating relation. The balanced digit lemma is about one scalar's redundant representations, not about list triples.
- **Linear algebra:** Workspace latent-space/LA cost at `m=6, B=n^{1/6}` is already `O(B^2)=n^{1/3}` and is not the bottleneck; sphere ideas do not reduce sparse/dense LA or the number of relations needed. Balanced uniqueness does not choose a unique nullspace vector in factor-base log space (relations have many colliding representations; logs live in `F_r`).

### 3.5 Direct extraction from coordinate functions?

- For one candidate scalar `i`, evaluating `Omega(i,-1)` costs `O(log i)` group/field ops by net recursions, i.e. comparable to scalar multiplication; its nonzero locus is tautologically `[i]P=Q`. Setting `Omega=0` and solving algebraically for `i` from coordinates of `P,Q` is equivalent to the DLP; the rational degree in coordinates is enormous (cleared `W_v` degree `O(s^2 H^2)`, cleared `C_{b,v}` degree `<=30 s^2(H+2)^2 b^2`; after column lift `H_W <= Y D*` and interpoland degree `<= K = Theta(Y^2 D*)`).
- For a factor base of `B` arbitrary coordinate points, constructing a rank-6 net `W_{(1,...,1,-1)}` vanishing iff `P_1+...+P_6=Q` is possible pointwise (evaluating it at one tuple costs polynomial ops in small indices 1), but summing its support over tuples requires handling a different point tuple per candidate; theta deformation needs fixed columns with scalar-multiple indices, and the `s`-column expansion has `2^s` branches with `s` growing with the factor base, not shrinking the sum. Prior workspace probes on coordinate functions, elliptic nets/Ward nets for decomposition (`§259`, `ELLIPTIC_NETS_DECOMPOSITION`), Fourier hidden shift, and factor-base coordinate structure were negative/worse; this section does not reverse them.

### 3.6 Overlap with prior exhaustive routes

| Prior route | Overlap with Zhang §4 sphere ideas? | Verdict / exact relation |
|---|---|---|
| Pollard rho / BSGS | Only both are deterministic or probabilistic discrete-log searches; no collision/giant-step structure in §4. | Naive sphere enumeration is `n^{1-o(1)}` per shell and `n` overall, **worse than `sqrt n`**. Full theta algorithm is `L[1/2]` asymptotically but concrete `2^176+` at `b=256`, far above rho `2^128`; no replacement. |
| Wagner/kSUM generalized birthday | No tree of partial collisions; sphere norm is one global quadratic constraint. | Doesn't break 6SUM `Omega(B^3)` query / `B^4` total barriers; shell max `Omega(B^4)`; no sub-MITM list algorithm. |
| Hidden shift / Fourier sparse kSUM | Zhang's query sum is target/shift-dependent; theta degeneration is a coordinate-aware analytic identity specific to nets, not a generic group Fourier transform. | Prior hidden-shift/Fourier audits found no sub-rho; §4 offers no new sparse-Fourier transform over `F_p`; theta evaluator requires net-multiple structure not present for factor-base tuples. |
| Multi-target decomposition | Sphere weights `Omega(i,-1)` depend nonlinearly on target `Q`; center `C`/recovery depends on the target scalar (log stage); order stage is target-independent only for order. | No target-independent logical/linear table to amortize; per-target sphere scans are repeated. Workspace multi-target exponents (`6/11` etc.) and `B^4` total baseline unchanged; no batching gain. |
| 3SUM-indexing / ACL / 6SUM lower-bound program | Sphere partition is another exhaustive partition of the same `B^6` tuple space with `O(B^2)` cells. | Consistent with, not an escape from, `Omega(B^4)` / `Omega(B^3)`-per-target barriers; actually weaker than MITM without a magic evaluator. |
| Elliptic nets/Ward nets decomposition (§259), coordinate-function/Fourier hidden-shift probes | Uses elliptic nets, but rank-2/column-lift nets on scalar multiples of fixed points with theta evaluation, not rank-`m` x-only Semaev/Ward decomposition systems. | Does not revive the closed elliptic-net decomposition route; no new bounded-decomposition solver at practical scale. |

---

## 4. Concrete nontrivial sub-ideas independent of theta-sum evaluation

These are the pieces of §4 that remain meaningful when §5–§9 are stripped away. They are exact and reusable as lemmas/templates, but none supplies the missing practical sub-MITM oracle.

### 4.1 Balanced expansion uniqueness (exact scalar disambiguation)

For odd `B`, `k0>=1`, and any integer `N` with `|N| <= (B^{k0}-1)/2`, the balanced digit vector (`|x_j| <= (B-1)/2`, `N=sum B^j x_j`) is the unique minimizer of `||x||_2^2` among **all** integer representations `x in Z^{k0}` of `N`, and every other representation has norm at least `||x_bal||^2 + 2`. Proof is the elementary carry identity in §1.3. It is deterministic (no random weights), works in every characteristic (integer identity), and gives a canonical shortest witness for redundant signed-digit encodings.

Use/limits: good for disambiguating scalar candidates in digit/lattice reductions where an exact integer (not just a residue) is known in a bounded interval; ensures a sphere contains one representation per represented integer in the balanced range, avoiding accidental cancellation. It does **not** give uniqueness among factor-base tuples, among field elements mod `r` outside the interval, or among solutions of algebraic systems.

### 4.2 Center/radius isolation for witness extraction

With `B` odd and `|s-C| <= (B^{k0}-1)/2`, nearest-multiple rounding works with radius `(B^{k0}-1)/2`. Choosing `k0` with `8aB^{k0}<=r` makes each center's digit-ball scalar interval width `<r`; at `A=round(r/B^{k0})`, `r` lies inside and its unique balanced sphere yields a single nonzero term. For logarithms, scanning `A` over `[0,ceil(r/B^{k0})]` gives a deterministic covering of `[0,r)`: every solution has a nearby center and a single nonzero term on its shortest sphere; absence is certified by all sums vanishing. This is a deterministic "every solution is uniquely isolated on its shortest sphere, with explicit centers/radii" scheme. It is reusable **if** one already has a fast exact sphere-sum oracle and a scalar digit representation; it cannot manufacture the oracle and fails for factor-base tuples where many witnesses share the target.

### 4.3 Prefix digit fixing / sphere self-reduction

A nonzero sphere sum decomposes into slices over `v=x_{k0-1}` that are spheres in dimension `k0-1` with shifted center `C+vB^{k0-1}` and reduced norm `J-v^2`. Hence one nonzero aggregate recovers all digits in at most `a(2 floor(sqrt J*)+1)` full-sphere oracle queries without rerunning the center/radius search per bit. If the oracle supports coordinate-slab restrictions (sum over `L <= x_{k0-1} < R` intersected with a sphere) and is closed under taking sub-sums, binary search on the top digit recovers it in `ceil(log2(2 floor(sqrt J*)+1))` calls, reducing recovery to `O(a log B)` slab queries; the paper does not state or use this variant, so it is a proposed refinement only. For Zhang's parameters, `a(2sqrt J*+1) = 2^22` at `b=256` vs `~288` for the slab-binary variant; both are negligible compared with the `2^57–2^61` order/log scans, so this would not change the asymptotics. In the m=6 factor-base setting, prefix extraction still costs `O(B)` full-sphere calls after the `O(B^2)` shell search per target, and needs the missing exact oracle.

### 4.4 Large multiples with short coefficients (§4.3)

The most genuinely nontrivial algebraic idea in §4. It replaces a huge scalar index `i` (`b` bits, rational degree `~i^2 = 2^{2b}`) by `s=O(a+gd)=O(sqrt b)` short coordinates in a higher-rank column-lifted net, using:

- base-`Y` chain of `M` with even digits split `(c-1)+1`, positive odd differences, `<=2d` steps;
- regular-quotient factorization `C_{cY^h,v}=C_{c,Y^hv} prod_{j<h} C_{Y,Y^jv}` (4.3); a `c=1` factor is free;
- columns `B^j e1` (and `Y^j e2` if needed) with carry-free base-`B` convolution of endpoint coefficients and unknown digits, yielding short index coordinates (heights `H_W<=Y D*`, `H_C<=D*`);
- fixed column shifts by small multiples of `e1` avoiding `O` and previous `+-` points, with distinctness once `r>2j-1`;
- Stange's column change-of-variables `W_{Tv}=J(v)\tilde W_v`, `C_{b,Tv}=J(v)^{b^2-1}\tilde C_{b,v}` with `J(v)=prod_j W_{t_j}^{A_j(v)} prod_{i<j} W_{t_i+t_j}^{v_i v_j}`;
- rank-`<=2` doubling recursion with memoization for fixed large endpoints in polynomial bit time.

This factor is why the later interpolation/truncation degree is `K = Theta(Y^2 D*)` (`L[1/2]`-scale) rather than `2^{2b}`. But the price is explicit: rank `s=O(sqrt b)` columns and `2^s <= D*` branch choices/theta dimension. Independent of theta evaluation it is a valid **net-degree compression identity** (auditable at toy size), useful as a template if one ever manipulates division-polynomial/Ward-net expressions over a scalar interval inside a `poly(b)`-degree algebraic representation; it does not by itself solve ECDLP or bounded decomposition.

### 4.5 Smallest falsifiable experiment / theorem

**Primary "sphere-shell census + prefix-call accounting" test (m=6, independent of theta).** Test the only plausible import claim: that partitioning the `m=6` index box into quadratic-norm spheres plus prefix extraction can beat the `3+3` MITM query/space baseline `B^3` per target or reach `O(B)` calls per target.

- **Inputs:** `B in {5,7,9}` (odd), index box `X={-(B-1)/2,...,(B-1)/2}^6` (`|X|=B^6 = 15,625; 117,649; 531,441`). Quadratic forms: `Q_0(x)=sum x_i^2`; controls `Q_L(x)=sum x_i` (range `O(B)`), random diagonal `Q_w(x)=sum w_i x_i^2` with small positive integer `w_i`, and one cross-term form `Q_0+x_1 x_2`. For each, compute `|Im Q|`, shell-size histogram, max/min shell, verify `max shell >= B^6 / |Im Q| = Omega(B^4)`; verify `|Im Q| = O(B^2)`.
- **Group/toy check:** Work in additive `F_p` with a prime `p` near `B^6` (or the toy cyclic group directly), factor-base list `F={0,...,B-1}` (additive analogue; optionally a toy elliptic curve with `#E >= B^6` and `B` known points). Plant a known 6-tuple for a target `T` and also test random targets. Compare exact operation counts of (i) `3+3` MITM: build `C(B+2,3)` 3-sums, scan 3-sums for `T - s`, and (ii) sphere scan: scan all shells `J` and enumerate tuples in each shell to find/verify witnesses; count tuples visited and shell/oracle calls. Record whether all-shell scan visits `B^6` tuples per target vs MITM `~2B^3`; for a witness-free target, verify absence requires all shells.
- **Prefix accounting:** Using an abstract exact sphere-slice oracle that charges 1 call (and separately records shell enumeration cost), verify full-sphere prefix extraction recovers all 6 digits in at most `6(2 floor(sqrt(J*))+1)` calls (`J*=6(B-1)^2/4`), and the slab-binary variant in at most `6 ceil(log2(2 floor(sqrt(J*))+1))` calls. Also verify the scan count `O(B^2)` shells from one fixed center.
- **Lemma 4.1/center check (sub-second):** For odd `B in {3,5,7}`, `k0 in {2,3,4}`, enumerate all representations `x in Z^{k0}` of integers `|N| <= (B^{k0}-1)/2` in a box `|x_j| <= B` (and a random sample of larger digits if needed); verify the balanced vector is the unique minimum of `||x||^2` and every other representation has norm `>= ||x_bal||^2+2`. Check `A=round(N/B^{k0})` gives `|N-A B^{k0}| <= (B^{k0}-1)/2`, and on the decisive sphere exactly one term has nonzero witness weight. Controls: even `B` (balanced digits not integer / nearest-center bound can fail at half-integer), center shifted by one (strictly larger distance, possibly second representative or none), non-shortest sphere (other reps of same integer appear; witness sum can count multiple terms).
- **Full cost:** Pure exact integer/Python; `B=9` shell histograms and toy `3+3`/sphere scans are `~5.3e5` tuples per form, a few million simple additions total, `<1 minute` on a laptop, memory `O(B^2)` histogram + `O(B^3)` MITM dictionary (for `B=9`, `C(11,3)=165` values with repetition? For ordered triples `B^3=729` entries; tiny). `B=5,7,9` + controls + `Z/p` toy checks well under `~10 minutes`; no curve elliptic arithmetic required beyond one optional small-curve control.
- **Stopping/reject rule:** Reject the negative import verdict and escalate to a construction only if some tested quadratic form (with coefficients polynomial in `B`) gives all nonempty shells `O(B)` or smaller **and** a witness-free target can be decided with total tuple work `o(B^3)` (or per-target shell search plus prefix extraction uses `O(B)` total operations with exact verification). Otherwise stop: record shell histogram, MITM-vs-sphere exact counts, and prefix call counts; the primary experiment confirms the pigeonhole/oracle barrier and the practical sphere import is closed. Separately, if the Lemma 4.1 exhaustive check ever finds a norm tie or gap `<2` for odd `B`, stop and re-audit the carry proof before using any §4 lemma.

**Optional secondary test (degree compression, §4.3).** On a tiny symbolic curve/formal ring with rank `s=2` or `3`, implement `W_v` and regular `C_{b,v}` for indices up to ~100; verify (4.4)–(4.5) at random `v` and at zeros, compare cleared weighted degrees and index heights for the column-lifted construction (`B^j e1` columns, carry-free convolution, shifted columns) against the naive single huge-index bound. Controls: omit column shifts (should hit `O`/excluded points), use naive unreduced index heights (degree grows quadratically in `i`), set `c=1` quotient factor (should cost nothing). Cost: seconds–minutes in exact rational/SymPy arithmetic; stopping: any regularity/identity failure off the excluded locus or height/degree exceeding the claimed `O(s^2 H^2)`, `<=30s^2(H+2)^2b^2` bounds triggers re-audit. This test is not needed to settle the practical import, which is already blocked by §3.3.

---

## 5. Summary / verdict, exact costs, files

- **Strongest reusable sub-ideas (theta-independent):** (1) Lemma 4.1 balanced-digit unique-shortest-representation with norm gap `>=2` (exact scalar disambiguation over `Z`, deterministic); (2) center/radius isolation: `k0` with `8aB^{k0}<=r`, nearest center `A=round(r/B^{k0})`, interval width `<r`, unique balanced sphere gives a single nonzero term (deterministic existence/absence certificate); (3) sphere-prefix self-reduction: at most `a(2 sqrt(J*)+1)` full-sphere queries per extracted witness (or `O(a log B)` slab queries if an oracle supports coordinate-slab restrictions); (4) §4.3 short-column large-multiple encoding: carry-free base-`B` convolution of base-`Y` chain endpoints, `O(a+gd)=O(sqrt b)` columns, quotient factorization `C_{cY^h,v}=C_{c,Y^hv}prod_{j<h}C_{Y,Y^jv}`, Stange change-of-variables `(4.4)-(4.5)`, rank-2 memoized doubling; it compresses net degrees from `~2^{2b}` to `Theta(Y^2 D*)` at the cost of `s=O(sqrt b)` columns and `2^s` branches.
- **Negative import verdict for practical ordinary prime-field `O(n^(1/3+o(1)))`:** The speed of the preprint is entirely in the theta/Gaussian evaluation (§5–§9 + App. A), not in §4. There is no factor-base/index-calculus decomposition in the paper; its spheres are in scalar-multiple digit space and its witness `Omega(i,-1)` directly tests `[i]P=Q`. §4 alone gives **no** replacement for Pollard rho/BSGS (naive shell enumeration is `n^{1-o(1)}` per shell, total `n`, worse than `sqrt n`), **no** acceleration of `m=6` bounded decomposition (any quadratic shell partition of `[B]^6` has `O(B^2)` shells, max shell `Omega(B^4)` tuples; a decisive shell alone costs `B^4` per target vs MITM `B^3` and target `O(B)`), **no** 6SUM/3SUM/LA improvement, **no** direct coordinate-function extraction, and **no** batch/multi-target amortization. Prefix extraction is only an oracle self-reduction: `O(B^2)` sphere calls for shell search plus `O(B)` recovery calls per target; it cannot manufacture the oracle, and balanced uniqueness does not isolate a unique factor-base tuple.
- **Exact costs to remember:** paper's `n` is `b=log2 q`; `a=ceil(sqrt b)`, `d=ceil(sqrt(12b/ceil(log2 b)))`, `g=ceil(a/d)`, `A_rad=2^{ceil(b/(2a))}`, `B=A_rad^2+1`, `Y=B^g`, `J*=a(B-1)^2/4`. At `b=256` (`n≈2^256`): `a=16, d=20, g=1, B=65537=2^16, Y=2^16, J*=2^34`. Order scan `<=2^60.9` sphere queries, log scan `<=2^57.0`, recovery `<=2^22.0`; `K_min=4Y^2=2^34` series coefficients; `N<=D*Y^2`; `Y^10=2^160`; node-local `Y^6 b^{d/2}=2^176`; paper total `T<=D*(Y^10+Y^6 b^{d/2})` with query counts forcing `D*>=2^29` relative to `Y^2` (so printed bound `>=2^205` at `b=256`). Compare rho `2^128`, cube-root target `2^85.3`. At `b=512`: `a=23,d=27,g=1,B=2^24+1,Y^10=2^240`, node-local `2^265.5`, rho `2^256`.
- **Workspace m=6 scale `b=256`:** `B=n^{1/6}=2^42.7`; preprocessing/space `B^2=n^{1/3}=2^85.3`; per-target cube-root goal `O(B)=2^42.7`; generic 3+3 MITM per target `B^3=n^{1/2}=2^128` and total `B^4=n^{2/3}=2^170.7` for `B` relations; sphere max shell `Omega(B^4)=2^170.7` per target (total `B^5=2^213.3`), so generic sphere scans are far worse, and an exact sphere oracle meeting `O(B)` per target is exactly the missing breakthrough.
- **Prior-route overlap:** no clash or revival; compatible with existing negative/obstructed results for Pollard, Wagner/kSUM, hidden shift/Fourier sparse kSUM, multi-target, 3SUM-indexing/ACL, and elliptic-net decomposition probes.
- **Smallest next experiment (proposed, not run):** shell census + exact MITM-vs-sphere tuple counts + prefix oracle-call accounting for `m=6`, `B∈{5,7,9}` (plus sub-second Lemma 4.1 exhaustive check and tiny-curve witness check); controls linear/random-diagonal/cross-term `Q` and witness-free targets; total `<~10 min`, `O(B^3)` memory; falsifiable stop/escalate rule as in §4.5.
- **Files:** created `PAPER_SPHERE_SEARCH_IDEAS.md` only; source files read only (`RESEARCH_LOG.md` §281, `temp/opencode/ec_dlog_sqrt12_full.txt`, workspace status docs). **No `O(n^(1/3))`/ECDLP claim; practical prime-field objective remains open/unachieved.**
