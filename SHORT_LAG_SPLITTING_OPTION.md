# Short-lag rational splitting: improved sqrt(2) agreement bound, saturation question, and finite diagnostics

Diagnostic code: `short_lag_splitting_toy.py` · output:
`short_lag_splitting_output.txt` (exact arithmetic; runtime ~0.6 s). Existing
workspace files were not modified.

**Status.** This is a thematic follow-up to Codex priority 5
(`CODEX_NEXT_IDEAS_2.md`) and to the sparse-rational-agreement notes/audits.
The improved bound

```
K <= sqrt(2 D n) + O((D n)^{1/4} + 1)
```

is **proved** below under the stated hypotheses, by a short-lag ordinary-integer
difference argument. It improves only the leading constant (from `2` to
`sqrt(2)` in `K <= 2 sqrt(Dn) + O(1)`) and does **not** improve the `n^(2/3)`
exponent. Simultaneous saturation is **not proved impossible**; Abel
congruences are necessary at each saturated lag, and exact small-curve searches
find no saturated agreement lag. A conditional power-saving mean-root-count
hypothesis would imply `K = O(n^(2/3-delta/6) + n^(1/3))`; no such hypothesis is
proved, generic monodromy does not settle the diagonal scalar/point coupling,
and the finite tests are only diagnostics. No `O(n^(1/3))` or ECDLP algorithm
claim is made.

## 1. Setting

Let `E/F_p` be a nonsingular short Weierstrass curve (`p>3`) over a prime field,
and let `G in E(F_p)` have prime order `n`.  Put `P_k = [k]G` for
`k in Z/n`, `ell(k) = k mod p in F_p`, and let `f in \bar F_p(E)` be a
nonconstant rational function of total pole degree

```
D = deg(f)_infty = sum_Q ord_Q^-(f).
```

The agreement set and its size are

```
A_f = { k in Z/n : f(P_k) is finite and f(P_k) = ell(k) },
K   = |A_f|.
```

All points in `A_f` are rational, but `f` itself need not be defined over
`F_p`.  Constants are excluded from the main theorem and handled separately:
a constant `f=c` agrees only on indices `k = c mod p`, so `K <= ceil(n/p)`;
since `n | #E(F_p)` and Hasse gives `#E(F_p) < 2p` for `p >= 7` (actually
`p+1+2 sqrt(p) < 2p`), constants have `K <= 2` and cannot be near-extremal.

For an integer shift `h in {1,...,n-1}` define the **ordinary non-wrapped**
agreement-pair count

```
r(h) = #{ k in {0,...,n-1-h} : k in A_f and k+h in A_f }.
```

This is the number of pairs in `A_f` whose ordinary integer difference is
exactly `h` (no reduction modulo `n`, hence no wraparound branch).

## 2. Proved short-lag theorem

**Theorem 1 (ordinary-difference short-lag bound).** In the setting above,
assume that either

* (non-anomalous prime order) `p != n` and `D < 2n`, or
* (anomalous `n = p`) `D < n`.

Let `H` be an integer with `2 <= H <= n`. Then for every `1 <= h <= H-1`,

```
r(h) <= 2D,
```

and

```
K^2 H^2 / (n+H-1)
    <= K H + 2 sum_{h=1}^{H-1} (H-h) r(h)
    <= K H + 2 D H (H-1).                                      (2.1)
```

Consequently, with

```
H = ceil( n^{3/4} D^{-1/4} )
```

(which satisfies `2 <= H <= n` for `n >= 2`, `D >= 2`, `D < 2n`; finite small
exceptions are absorbed by the `+1`), one has

```
K <= sqrt(2 D n) + O( (D n)^{1/4} + 1 ).                       (2.2)
```

At the target scale `D = n^{1/3}`, this is

```
K <= sqrt(2) n^{2/3} + O(n^{1/3}).                              (2.3)
```

### 2.1 Nonvanishing, translation, branches and constants

For `1 <= h <= H-1 <= n-1`, put `T = [h]G != O` (order `n`) and

```
g_h(P) = f(P + [h]G) - f(P) - h,      h interpreted in F_p.
```

We need `g_h` not identically zero.

* **Why only one branch appears.**  If `k, k+h in A_f` with ordinary integers
  `0 <= k < k+h <= n-1`, then the scalar labels are `ell(k) = k mod p` and
  `ell(k+h) = (k+h) mod p`; there is no scalar wraparound, and
  `g_h(P_k) = (k+h) - k - h = 0` in `F_p` (even when `n > p`, as on T101 where
  `n=107, p=101`).  Pairs with scalar wraparound `k+h >= n` are simply not
  counted in `r(h)`; the support of the additive convolution below is
  `{0,...,n+H-2}`, which accounts for them.  This is why the bound is `2D`
  rather than the earlier `4D`, which used both `g_h` and the wrap function
  `g_{h-n} = g_h + n` for cyclic differences.

* **Case `p != n`, `h mod p != 0`.**  If `g_h == 0`, then
  `f(P+T) = f(P) + c` with `c = h mod p != 0`.  Iterating the translation `n`
  times and using `[n]T = O` gives `f(P) = f(P) + n c`, i.e. `n c = 0` in
  `F_p`.  This is impossible because `p` is prime, `p` does not divide `n`
  (both prime and unequal), and `c != 0`.

* **Case `p != n`, `h mod p = 0`.**  Then `g_h == 0` says `f` is invariant
  under translation by the nonzero `n`-torsion point `T`.  Since `p` does not
  divide `n`, `E -> E/<T>` is a separable degree-`n` isogeny and `f` descends
  to a rational function `g` on the elliptic curve `E/<T>`:
  `f = g o pi`, so `D = deg(f)_infty = n deg(g)`.  A nonconstant rational
  function on an elliptic curve has degree at least `2` (no degree-1 map from
  genus 1 to `P^1`), hence `D >= 2n`, contradicting `D < 2n`.  This also covers
  the zero constant case and shows why the degree hypothesis is necessary: at
  `D >= 2n` a nonconstant pullback through `E/<T>` gives translation invariance
  and `g_h == 0`.

* **Case anomalous `n = p`.**  Here `1 <= h <= n-1 = p-1`, so `h mod p != 0`
  and `c = h != 0`.  The iteration `n c = p c = 0` in `F_p` is vacuous, but if
  `g_h == 0` then `f(P+T) - f(P) = c` has no poles, so the pole divisor of
  `f(P+T)` equals that of `f(P)`.  It is therefore invariant under the
  translation action of the order-`p` subgroup `<T>`, so its degree `D` is a
  multiple of `p = n`.  This contradicts `D < n`.  (Stronger `D >= 2n` also
  holds for a nonconstant invariant function via the quotient, but `D < n` is
  the clean hypothesis used in the earlier note.)  In the anomalous case
  `g_{h-n} = g_h`, but our ordinary-difference argument already needs only
  `g_h`.

* **Zero divisor bound.**  If `g_h` is nonzero, its pole divisor is bounded by
  the sum of the pole divisor `(f)_infty` (from `f(P)`) and its translate by
  `-hG` (from `f(P+hG)`), so

  ```
  deg(g_h)_infty <= 2D.
  ```

  On genus 1 every principal divisor has degree zero, so the zero divisor of
  `g_h` has the same total degree as its pole divisor, at most `2D`; the number
  of distinct zeros is at most the total multiplicity.  At every point `P_k`
  counted by `r(h)`, both `f(P_k)` and `f(P_{k+h})` are finite and equal the
  labels, so `g_h(P_k)=0`; thus `r(h) <= 2D`.  Pole cancellation between the two
  translates can only reduce the pole degree, so `2D` remains an upper bound.

### 2.2 Additive convolution identity and the inequality

Let `A = A_f subset {0,...,n-1}` with `|A| = K`, and `B = {0,...,H-1}`.
For `s in {0,...,n+H-2}` (there are `n+H-1` possible integer sums) let

```
c_s = # { (a,t) in A x B : a+t = s }.
```

Then

```
sum_s c_s = K H.
```

For the second moment, pairs `(a,t),(a',t')` with `a+t = a'+t'` split into
those with `a=a'` (then `t=t'`, contributing `KH`) and those with `a > a'`.
Writing `h = a - a' in {1,...,H-1}`, we need `t' - t = h`, which has `H-h`
solutions `(t,t')` in `{0,...,H-1}^2`; for fixed `h` there are `r(h)` ordered
choices `(a',a)` of elements of `A` at ordinary difference `h`.  Including the
symmetric case `a < a'` gives the exact identity

```
sum_s c_s^2
  = K H + 2 sum_{h=1}^{H-1} (H-h) r(h).                       (2.4)
```

Cauchy-Schwarz over the `n+H-1` sum values gives

```
(K H)^2 / (n+H-1) <= sum_s c_s^2.
```

Combining with `r(h) <= 2D` and
`sum_{h=1}^{H-1}(H-h) = H(H-1)/2` yields (2.1):

```
2 sum_{h=1}^{H-1} (H-h) r(h)
    <= 2 * (2D) * H(H-1)/2 = 2 D H(H-1).
```

### 2.3 Solving the quadratic and optimizing `H`

Put `N = n+H-1`, `alpha = N/H = (n+H-1)/H`, and
`beta = 2D alpha (H-1) = 2D N(H-1)/H`.  Dividing (2.1) by `H^2` and
multiplying by `N` gives the quadratic inequality

```
K^2 <= alpha K + beta,
K   <= ( alpha + sqrt(alpha^2 + 4 beta) ) / 2.                 (2.5)
```

Now take `H = ceil(L)` with `L = n^{3/4} D^{-1/4}`, and set
`M = (D n)^{1/4} = n/L`.  Since `H >= L`, `n/H <= M`, so
`alpha <= M + 1`.  Also

```
alpha (H-1) = N(H-1)/H = n(H-1)/H + (H-1)^2/H <= n + H,
```

so `beta <= 2D(n+H) <= 2D(n+L+1)`.  Therefore

```
sqrt(alpha^2 + 4 beta)
   <= (M+1) + 2 sqrt(2D(n+L+1)).
```

Using `sqrt(1+u) <= 1+u/2` for `u>=0`,

```
sqrt(2D(n+L+1))
   <= sqrt(2Dn) + ((L+1)/2) sqrt(2D/n)
   = sqrt(2Dn) + O(M+1),
```

where the last step uses `L sqrt(D/n) = n^{1/4} D^{1/4} = M` and
`D < 2n` (so `sqrt(D/n) = O(1)`).  Substituting into (2.5) gives (2.2).

The choice of `H` balances the two error terms: `alpha ~ n/H` while the
`H`-dependent part of `sqrt(beta) - sqrt(2Dn)` is
`O(sqrt(2Dn) * H/n) = O(H sqrt(D/n))`; equating `n/H` and `H sqrt(D/n)`
gives `H ~ n^{3/4} D^{-1/4}`.  The leading constant `sqrt(2)` is independent
of the choice `H = o(n)`; choosing `H` near `n` would worsen it back to `2`.

**What is proved.**  (2.1)-(2.3) are unconditional under the stated smooth,
prime-order, nonconstant, nonvanishing-degree hypotheses (`p!=n, D<2n` or
`n=p, D<n`).  No probability, heuristic, distribution of labels, or monodromy
assumption is used.  The theorem is a constant-factor improvement over
`K <= 2 sqrt(Dn)+O(1)` and leaves the exponent `2/3` at `D=n^{1/3}` unchanged.

## 3. Simultaneous saturation and Abel rigidity

Equality discussion is useful for the rejection question, but **no proof that
simultaneous saturation is impossible was found**.

* **Per-lag saturation.**  Suppose for some `h in {1,...,n-1}` one has
  `r(h) = 2D`.  The `r(h)` agreement points are distinct zeros of `g_h`; since
  the zero divisor of `g_h` has degree at most `2D`, these must be *all* its
  zeros, each simple, and `deg(g_h)_infty = 2D` (no pole cancellation).  Let
  `s_f in Z/n` be the Abel sum of the pole divisor of `f` (for prime-order
  `E(F_p)=<G>`, `sum_Q ord_Q^-(f) Q = [s_f]G`), valid at saturation since the
  zero divisor is rational and hence so is the pole divisor.  The pole divisor
  of `g_h` is the sum of `(f)_infty` and its `-hG` translate, with sum
  `[2 s_f - D h]G`.  Abel's theorem gives the necessary congruence

  ```
  sum_{k in B_h} k == 2 s_f - D h   (mod n),
  B_h = { k : k, k+h in A_f }.                                   (3.1)
  ```

  For `f in L(D[O])` the pole divisor is `D[O]`, so `s_f = 0` and the
  congruence is `sum_{B_h} k == -D h (mod n)`.

* **Near-extremal equality.**  If `K` is close to the leading constant
  `sqrt(2Dn)` (with `H = H*`), then the Cauchy-Schwarz/upper-bound terms in
  (2.1) are of the same order and force the weighted short-lag average of
  `r(h)` to be close to `2D`:

  ```
  2 sum_{h=1}^{H-1}(H-h) r(h) = (1-o(1)) 2D H(H-1).
  ```

  Since each `r(h) <= 2D`, this requires `r(h)` to be at/near `2D` for most
  `h < H`.  Exact saturation of all short lags would impose `H-1` simultaneous
  Abel congruences (3.1), in addition to the difference-set-like requirement
  that `A_f` has nearly maximal short differences.  This is strong rigidity,
  but we have no proof that the congruences are inconsistent.

* **Why not a cyclic difference set alone.**  A cyclic `(n,K,lambda)` difference
  set with `lambda = 2D` has `K(K-1)=2D(n-1)` and `r_mod(h)=2D` for all
  nonzero `h mod n`, matching the leading constant.  However its **ordinary**
  difference counts obey `r_ord(h)+r_ord(n-h)=2D`, so they average `D`, not
  `2D`, over all positive lags; orientation/phase matters.  Existence of
  suitable difference sets or rational-function realizations at the target
  parameters is open and not supplied by this argument.

* **Finite saturation search.**  In the exact small-curve exhaustive search
  (Section 5), over all nonconstant functions in the tested `L(D[O])` spaces
  and all `1 <= h <= n-1`, no lag attained `r(h)=2D` (`sat events=0` on all
  four curves; max `r(h)` was `4` on E11_13 and `3` on the other three, never
  equal to `2D_actual`), and the maximum short-lag weight ratio
  `2 sum(H-h)r(h) / (2D H(H-1))` was `0.45`.  Thus there were no saturation
  cases in which to exercise (3.1); the empirical evidence is absence of
  saturation, not a proof of impossibility.

## 4. Conditional power-saving mean-root-count implication

Let `g_h(P) = f(P+[h]G)-f(P)-h` as above and let

```
z(h) = # { k in Z/n : g_h(P_k) = 0 }
```

be the total number of `F_p`-rational zeros of `g_h` among the rational points
`[k]G` (including zeros not arising from agreement pairs).  For each `h` we
have `r(h) <= z(h) <= 2D` under the nonvanishing hypotheses of Theorem 1
(the upper bound assumes `g_h != 0`; `z(h)` counts distinct rational zeros).

**Proposition 2 (conditional).**  Assume the hypotheses of Theorem 1 and
`D = n^{1/3}` (or general `D`).  Suppose for all short lags `1 <= h <= H-1`
(with `H` chosen below, or averaged over dyadic blocks covering them) that

```
(1/(H-1)) sum_{h=1}^{H-1} z(h) <= C D^{1-delta}                 (4.1)
```

for some constants `C>0` and `0 < delta <= 1` independent of `n,D`.  Since
`r(h)<=z(h)`, the same bound holds for the `r(h)`.  Then

```
sum_{h=1}^{H-1} (H-h) r(h) <= H sum_{h=1}^{H-1} r(h)
                              <= C H^2 D^{1-delta}.
```

Inserting this into (2.1) with `H = ceil(n^{3/4}D^{-1/4})` and using
`N = n+H-1 <= n+L+1`, `N/H <= (Dn)^{1/4}+1`, gives

```
K^2 <= ((N/H) K + 2 C N D^{1-delta}),
K   = O( sqrt(n D^{1-delta}) + (D n)^{1/4} + 1 ).              (4.2)
```

At `D = n^{1/3}`,

```
K = O( n^{1/2} n^{(1-delta)/6} + n^{1/3} )
  = O( n^{2/3 - delta/6} + n^{1/3} ).                           (4.3)
```

Dyadic lag blocks give the same conclusion: if the mean of `z(h)` (or `r(h)`)
is `<= C D^{1-delta}` on each block of a partition of `{1,...,H-1}` of total
weight `<= H`, then grouping the weighted sum by blocks yields the same
`O(H^2 D^{1-delta})` bound.  A finite union of exceptional lags contributes at
most `O(D * #exceptions * H)`; to preserve a power saving one needs
`#exceptions = o(H D^{-delta})`, or the excess absorbed into the same error
budget.

**What this would and would not give.**  Even with `delta = 1` (average root
count `O(1)`), (4.3) gives only `K = O(n^{1/2})`, not `O(n^{1/3})`.  For any
`delta in (0,1]`, the resulting exponent is `2/3 - delta/6 >= 1/2`.  Thus a
power-saving mean-root theorem would be a genuine improvement over
`K <= sqrt(2Dn) + o(n^{2/3})` (and would rule out near-extremal `n^{2/3}`
agreement at `D=n^{1/3}`), but it still does **not** by itself reach the
cube-root agreement scale or yield an ECDLP algorithm.  It is a rejection
theorem, not a construction.

**Why proving (4.1) is open.**  For a fixed translation point `Q=[h]G`, the
map `P -> f(P+Q)-f(P)` takes approximately `n` values in `F_p`; averaging over
an **independent** constant `c in F_p` gives `(1/p) sum_c #{P: f(P+Q)-f(P)=c}
= #finite P / p = n/p + O(1)`, about `1` by Hasse.  The off-diagonal
uniform-`c` control in the tests is exactly this quantity.  But `g_h` evaluates
the diagonal `(Q, c) = ([h]G, h mod p)`: the constant `h` and the translation
point `[h]G` are tied by the scalar `h`.  The graph `h -> ([h]G, h mod p)` is
not an algebraic curve of bounded degree in a continuous translation parameter
`Q`; generic monodromy/Galois statements for `Q` or for independent `c` do not
control this diagonal.  Proving (4.1) for all `f`—or even for a specific
near-extremal `f`—would require a genuinely global short-interval
character-sum/equidistribution or algebraic-geometry input on the scalar
labels, and would be false/obstructed precisely if a near-extremal agreement
function existed (since then `z(h) >= r(h)` would have short-lag average
`Omega(D)`).  No such proof is known here; (4.1) is an **open hypothesis**, not
a consequence of the divisor bound, random-family experiments, or generic
monodromy.

## 5. Finite diagnostics (`short_lag_splitting_toy.py`, ~0.6 s)

All fixturing uses known labels and is purely diagnostic.  Curves used:

```
E11_13: p=11,  a=1,   b=6,   n=13,  G=(2,4)
E13_19: p=13,  a=0,   b=2,   n=19,  G=(1,4)
E17_23: p=17,  a=3,   b=5,   n=23,  G=(1,3)
E23_31: p=23,  a=19,  b=9,   n=31,  G=(0,20)
T101:   p=101, a=59,  b=6,   n=107, G=(78,4)
T211:   p=211, a=166, b=158, n=227, G=(155,121)
T1009:  p=1009,a=1,   b=14,  n=1013,G=(0,425)
```

Each fixture was checked for primality of `p,n`, nonsingularity, `G` on curve,
`#E(F_p)=n` by direct point count, and exact order `n` of `G`.

### 5.1 Identity, quadratic bound, and exhaustive small curves

* **Convolution identity (2.4):** checked exhaustively on all subsets of
  `Z/7` and `Z/11` for `H=2..5` and on 300 random subsets for
  `n in {13,19,23,31,101,107,211,227}`; `8924` checks, `0` mismatches.
* **Quadratic formula (2.5) and error term:** checked on 36 `(n,D)` pairs
  through `n=10007`; `(K_quad - sqrt(2Dn))/((Dn)^{1/4}+1) <= 1.143`, with the
  proof giving an explicit `O(1)` constant.
* **Exhaustive `L(D[O])` tests:** all nonconstant functions in nested spaces:
  E11_13 `D<=4` (14641 coefficient vectors incl. repetition across spaces),
  E13_19 `D<=3`, E17_23 `D<=3`, E23_31 `D<=3`; total `36,218` nonconstant
  coefficient instances; for every `k=0..n-1` and every `1<=h<=n-1`:
  * `r(h) <= 2 D_actual` with `0` violations;
  * exact short-lag inequality (2.1) at `H=ceil(n^{3/4}D^{-1/4})` with `0`
    failures;
  * no `r(h)=2D_actual` saturation events (`0` on all four curves; maximum
    short-lag weight ratio `0.45`);
  * exhaustive maxima of `K` reproduce the earlier table:
    E11_13 `D=2,3,4: 5,5,7`; E13_19 `D=2,3: 6,6`;
    E17_23 `D=2,3: 6,7`; E23_31 `D=2,3: 6,8`;
  * constant functions `f=c`: max agreement on these four curves is `2`,
    matching `ceil(n/p)=2`.

### 5.2 Short-lag root counts on candidate families

On T101, T211 and T1009 we assembled exact candidate functions (`39`, `39`,
and `22` functions respectively; lags `h=1..63`, i.e. `Hcap=min(n,64)`):

* random `f in L(D[O])` for `D in {2,3,4,5,6,8,10}` (2 samples per `D`,
  1 on T1009);
* agreement-rich interpolation functions in `L(D[O])` solving the `D`
  anchor-value equations at `D` random non-pole points with distinct labels
  (so `K >= D`);
* power maps `a x^d+b` (`a=1,b=0`, `d=1..4`, `D=2d`);
* orbit-pole logarithmic derivatives `f(P)=y(P) H'(x)/H(x)` with
  `H(X)=prod_{j=1}^m (X-x([j]G))`, `m=1..4` (`D=2m+1`), the primary family
  proposed in `CODEX_NEXT_IDEAS_2.md`;
* on T101/T211, previously found agreement-rich functions (e.g. T101
  `44x+61`, `17x+20y+9`, Mobius `(21x+42)/(x+14)`; T211
  `31x+22y+40`, `52x^4+57`, Mobius `(30x+154)/(x+109)`; known `K` values
  verified: `7,8,9,10,8,10`).

For every tested function and lag we counted all `F_p`-rational zeros
`z(h)=#{k: g_h(P_k)=0}` and ordinary agreement pairs `r(h)`, and verified
exactly `z(h)<=2D`, `r(h)<=z(h)`, and the exact inequality (2.1) at
`Htest=min(H*,Hcap)` (`0` failures).  The uniform-`c` control is
`(1/H) sum_h (#finite k with k,h finite)/p` for each function.

| Fixture | funcs / lags | mean `z(h)` | uniform-`c` control | ratio | max `z` | max `r` | `sat r=2D` | ineq fail |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 39 / 2457 | 1.140 | 1.030 | 1.107 | 6 | 3 | 0 | 0 |
| T211 | 39 / 2457 | 1.115 | 1.062 | 1.050 | 8 | 2 | 0 | 0 |
| T1009 | 22 / 1386 | 1.030 | 1.000 | 1.030 | 8 | 2 | 0 | 0 |

Dyadic lag blocks (mean `z(h)` / mean `r(h)` / max `z(h)`):

* T101: `[1] 1.13/0.18/4`, `[2,3] 1.23/0.19/4`, `[4,7] 1.15/0.16/6`,
  `[8,15] 1.12/0.17/6`, `[16,31] 1.14/0.16/6`, `[32,63] 1.14/0.11/6`.
* T211: `[1] 1.03/0.15/4`, `[2,3] 1.15/0.08/4`, `[4,7] 1.14/0.12/4`,
  `[8,15] 1.20/0.10/8`, `[16,31] 1.17/0.08/6`, `[32,63] 1.06/0.08/6`.
* T1009: `[1] 0.86/0.00/3`, `[2,3] 0.96/0.00/4`, `[4,7] 1.09/0.02/6`,
  `[8,15] 1.08/0.01/6`, `[16,31] 0.99/0.01/8`, `[32,63] 1.04/0.02/6`.

No dyadic block shows growth with lag scale, and the diagonal `z(h)` is at the
same scale as the independent-constant control.  By family (mean `z` / max
`z` / max `r`):

* random `L(D)`: T101 `1.035/6/1`, T211 `1.062/5/1`, T1009 `0.952/5/1`;
  per-`D` means stay `0.89-1.21` for `D=2..10`.
* interpolation `L(D)` (agreement-rich, `K` up to `11-12`):
  T101 `1.269/6/3`, T211 `1.179/5/2`, T1009 `1.036/5/2`; per-`D` mean rises
  only mildly (T101 `D=10`: `1.67`; T211 `D=10`: `1.39`; T1009 `D=10`:
  `1.16`), still far below `2D=20`.
* power `a x^d+b`: means `1.03-1.09`, max `z=4-5`.
* orbit-pole `yH'/H`: means `1.03` (T101), `1.00` (T211), `1.14` (T1009);
  max `z=6-8`, max `r=0` on all tested lags.
* known best / Mobius on T101/T211: mean `z` `1.29-1.52`, max `z` `6`,
  max `r` `2-3`, no saturation.

**Interpretation and caveats.**  On these small known-label candidate families,
the average total rational root count `z(h)` of `g_h` over short lags is
`O(1)` (about `1`, matching the independent-constant/monodromy control), far
below the worst-case `2D`; no lag saturates `r(h)=2D`, and the short-lag
inequality is tight nowhere near saturation.  This is consistent with a
power-saving average (indeed `O(1)`) for generic functions, but it is **not a
proof**:
1. the curves are tiny (`n <= 1013`, `D <= 10`), so there is no asymptotic
   scaling test of `D`;
2. the families are few, known-label, and mostly generic; an unknown
   near-extremal `f` would by construction have large `r(h)` and hence large
   `z(h)` on short lags;
3. the diagonal `h -> ([h]G,h mod p)` coupling is not controlled by the
   uniform-`c` monodromy heuristic; the ratio `mean_z/control` of `1.03-1.24`
   is a finite-sample diagnostic, not a theorem;
4. witness functions were not constructed label-free, and no target-dependent
   cost accounting is met.

## 6. Cost accounting, stopping rule, and verdict

**Cost of short-lag root-count testing/use.**  For a polynomial/rational
representation of `f` of degree `D` on `E`, forming `g_h` for one lag `h` and
counting its rational zeros can be done in randomized polynomial time
`soft-O(D)` field operations (form the numerator/denominator or univariate
eliminant in `x` of degree `O(D)` and factor/root-find over `F_p`); doing this
for all `H` short lags costs `soft-O(H D)`.  Streaming one lag at a time uses
`O(D)` coefficient workspace; sampling `t` lags costs `soft-O(t D)` field ops
with `O(D)` space.  In contrast, a direct point scan after precomputing
`f(P_k)` for all `n` rational points costs `O(n)` per lag or `O(H n)` for all
lags.  At the target `D=n^{1/3}`, `H*=n^{2/3}`, so `H* D = n`: even the
`soft-O(H D)` algebraic root-count test over all short lags is `soft-O(n)`,
not `n^{1/3+o(1)}`.  It is therefore a theoretical/rejection diagnostic, not a
sub-cube-root preprocessing step; any algorithmic use would still require a
label-free `n^{1/3+o(1)}` construction/evaluation of `f` and the inversion
procedure, neither supplied here.

**Stopping rule.**  Treat the short-lag route as closed for exponent
improvement unless one can:
* prove an average short-lag root-count bound with a genuine power saving
  `delta>0` (e.g. `mean z(h) <= C D^{1-delta}`), with error/exceptional-lag
  contributions below the `H D` scale; if the error term exceeds `H D` or the
  only gain is a constant (including the `sqrt(2)` constant proved here),
  stop; and
* additionally rule out simultaneous saturation (or prove the required global
  diagonal average) rather than merely observing it absent on small curves.

**Proved.**
1. Under `p!=n, D<2n` (or anomalous `n=p, D<n`), nonconstant `f`:
   `r(h)<=2D` for every `1<=h<=n-1`, and (2.1) holds for every `2<=H<=n`.
2. With `H=ceil(n^{3/4}D^{-1/4})`, `K<=sqrt(2Dn)+O((Dn)^{1/4}+1)`, hence
   `K<=sqrt(2)n^{2/3}+O(n^{1/3})` at `D=n^{1/3}`.  Constants have `K<=2`.
3. Under the additional conditional hypothesis (4.1),
   `K=O(n^{2/3-delta/6}+n^{1/3})` at `D=n^{1/3}`.
4. At a saturated lag `r(h)=2D`, the Abel congruence (3.1) is necessary.

**Empirical (small curves / restricted candidate families only).**
Convolution identity exact on `8924` checks; exhaustive `L(D[O])` on four
curves (`36,218` nonconstant instances) has no inequality failure, no
`r(h)<=2D` violation, and no saturated lag; on T101/T211/T1009 short-lag
`z(h)` averages `~1` (independent-`c` control `~1`), all dyadic blocks flat,
per-`D` means at most `~1.7` for interpolation functions versus `2D<=20`, and
no saturation or inequality failure.

**Open.**
1. Whether simultaneous short-lag saturation (`r(h)` near `2D` for most
   `h<H` with `K` near `sqrt(2Dn)`) is impossible for rational functions;
   only necessary Abel congruences and small-curve absence are known.
2. Whether a power-saving average root-count bound `mean z(h)=O(D^{1-delta})`
   holds for all candidate/near-extremal `f` over short lags; generic
   monodromy/uniform-`c` averaging does not control the diagonal
   `h -> ([h]G,h mod p)`.
3. Whether any ordinary prime-field `(E,G)` admits near-extremal agreement at
   all, and whether a label-free `n^{1/3+o(1)}` construction/evaluation exists
   even if it does.

**Verdict.**  The improved short-lag bound is rigorous and correctly handles
ordinary differences, wraparound omission, constants, nonconstant translation,
nonvanishing, and the anomalous case; it improves only the constant `2 -> sqrt(2)`
and confirms the `n^{2/3}` barrier.  It does not prove `O(n^{1/3})`, does not
prove simultaneous saturation impossible, and the diagonal mean-root-count
route remains open despite encouraging random-family diagnostics.  The
priority-5 route is a theorem-driven rejection framework, not a candidate
algorithm.

## Audit note (`SHORT_LAG_SPLITTING_AUDIT.md`)

Main theorem/conditional power-saving calculation sound; diagnostics reproduce
0.64s all substantive identical; no fatal math error/O(n^(1/3)) claim.
Corrections:
- 1.143 only max over36 tested pairs not uniform error constant; normalized
  excess tends to (1+sqrt2)/2~1.2071; displayed proof gives C=2.
- Sentence leading constant independent of any H=o(n) too broad; also needs
  H>>sqrt(n/D).
- Candidate prose ranges slightly wrong: known_best/Mobius mean z1.11-1.52 max r2;
  overall diagnostic/control ratios1.03-1.11 per-family.95-1.43.
- Minor constants at p5, zero-constant remark, ambiguous stopping-rule error
  scale, vacuous assertion in code. Abel congruence proved but zero empirical
  saturation checks (no saturated lag occurred).
