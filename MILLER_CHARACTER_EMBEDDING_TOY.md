# Miller-function character test and embedding-degree obstruction toy

Code: `miller_character_toy.py` · output: `miller_character_output.txt`

## Question tested

Can a rational function with divisor `n[G]-n[O]` (Miller function
`f_{n,G}`), or the Weil/Tate pairing, give a multiplicative character
`E(F_p)=<G> → F_p^*` (or a small-extension multiplicative group) and hence
an MOV-style reduction of the DLP on a prime-order prime-field curve?

## Executed checks (six prime-order prime-field fixtures)

All six fixtures have `p,n` prime, `#E(F_p)=n`, `G` on `E`, `[n]G=O`
(verified by direct point counting and group arithmetic).

### 1. Rational character obstruction and embedding degree

For `E(F_p)=Z/n` cyclic of prime order `n`, let `k=ord_n(p)` be the
embedding degree (smallest `k` with `n | p^k-1`).

| fixture | p | n | factors of n−1 | `k=ord_n(p)` | `log2(p^k)` | rho `log2 sqrt(n)` | `gcd(n,p−1)` | order-n elt in F_p^*? |
|---|---:|---:|---|---:|---:|---:|---:|:--:|
| T101 | 101 | 107 | 2·53 | 53 | 352.9 | 3.4 | 1 | no |
| T211 | 211 | 227 | 2·113 | 226 | 1745.0 | 3.9 | 1 | no |
| T1009 | 1009 | 1013 | 2²·11·23 | 23 | 229.5 | 5.0 | 1 | no |
| T2003 | 2003 | 2039 | 2·1019 | 2038 | 22352.7 | 5.5 | 1 | no |
| T3001 | 3001 | 3019 | 2·3·503 | 1509 | 17430.8 | 5.8 | 1 | no |
| T4001 | 4001 | 3917 | 2²·11·89 | 3916 | 46859.4 | 6.0 | 1 | no |

- `gcd(n,p-1)=1` in all fixtures: the only group homomorphism
  `Z/n → F_p^*` is trivial (the target has no element of order `n`), so no
  rational multiplicative character exists.
- `E(F_p)` is a single cyclic subgroup, hence the Weil pairing restricted to
  `E(F_p)×E(F_p)` is trivial (alternating on a cyclic group: `e_n(aG,bG)=
  e_n(G,G)^{ab}=1`).
- Under `gcd(n,p-1)=1`, the Frobenius characteristic polynomial
  `x²-tx+p` has roots `1` and `p` distinct mod `n`, so `E[n]` becomes fully
  rational over `F_{p^k}` with `k=ord_n(p)` and `μ_n⊂F_{p^k}`; this is the
  minimal field for the **Weil** pairing to be nontrivial (nondegeneracy
  needs two independent `n`-torsion points).  The Tate pairing can be
  nontrivial without full rational `n`-torsion in general, so the
  full-torsion statement is Weil-specific and uses `gcd(n,p-1)=1`.
- The measured embedding degrees are `23–3916`; `p^k` has hundreds to tens
  of thousands of bits.  Comparing `log2(p^k)` with `log2 sqrt(n)` is an
  illustrative proxy: field DLP is subexponential in `log(p^k)`, not
  `sqrt(p^k)`, but the gap here is overwhelming.  `k` divides `n-1`; the
  statement that `k` is typically large/`≈n` for random curves is a
  heuristic, not a theorem (T1009 already has `k=23=(n-1)/44`).  MOV/FR is a
  small-embedding-degree special-curve attack, not a generic prime-field
  mechanism.

### 2. Miller function values `f_{n,G}(kG)`

For T101/T211/T1009 we computed `f_{n,G}(Q)∈F_p^*` by binary Miller
evaluation for all `Q=kG`, skipping **evaluation** `k` where an intermediate
Miller line hits a zero or vanishing denominator.  These skips are
uncancelled intermediate `0`/pole/`0/0` factors, **not** all poles/zeros of
`f_{n,G}`: the true `f` has a zero of order `n` at `k=1` and finite nonzero
values for every `k=2..n-1` (audit tracer).  If `f(kG)=c·χ(k)` for a
multiplicative character `χ:Z/n→F_p^*` and constant `c`, then
`f(k1G)f(k2G)/f((k1+k2)G)` would be the single constant `c` for every valid
triple.  We sampled valid triples and compared distinct-ratio counts with a
uniform random `F_p^*` control (seed `20261215+p`):

| fixture | evaluated k / (n−1) | evaluation-skipped k | distinct f values | ratio distinct (f) | ratio distinct (random) | value-order distinct counts (f / random) |
|---|---:|---:|---:|---:|---:|---:|
| T101 | 88 / 106 | 18 | 63 | 57 / 88 | 60 / 88 | 8 / 9 |
| T211 | 206 / 226 | 20 | 134 | 132 / 206 | 133 / 206 | 13 / 16 |
| T1009 | 982 / 1012 | 30 | 634 | 448 / 600 | 434 / 600 | 28 / 28 |

The ratios spread over ~p values like random `F_p^*` controls (not a single
constant), and the distinct-value/order distributions are random-like.  An
independent audit resolved the removable cancellations and evaluated the
full nonzero domain `k=2..n-1` (105/225/1011 values), finding full-domain
stats distinct `f` = `65/139/650` and distinct ratios = `70/105`, `131/225`,
`471/600`, still random-like.  Thus the rational Miller values do not form a
multiplicative character times a constant.  Note the ratio test itself is
normalization-independent (`λc` replaces `c`), and `f(G)=0` already violates
a nonzero character identity at `k=1`; the sample compares only the
evaluated subset.

## Accounting / scope

- **Executed costs:** fixture point counts `O(p log p)` field operations
  (toy-only); `factorint(n-1)` and embedding-order computation toy-only
  (factoring `n-1` at cryptographic scale is itself nontrivial and not part
  of a claimed polynomial attack); Miller values for all `k=1..n-1` use
  `O(n log n)` field operations and `O(n)` memory (toy structural test only).
  A single Miller evaluation costs `O(log n)` field operations, but is not a
  homomorphism/character.
- **No solver claimed:** no relation collection, linear algebra, reusable
  solver preprocessing table, or per-target DLP algorithm is derived.  (The
  script's own `O(n)` value dictionary is experiment/statistics storage, not
  a DLP preprocessing table.)  This is a finite character/embedding-degree
  obstruction test; the independent audit reproduced the script output in
  ~2.4s and verified the full-domain cancellation resolution.
- **Curve families:** six ordinary prime-field prime-order curves; no
  small-embedding-degree special curves are constructed (MOV/FR on such
  curves is a known special-case attack, not the target).  No preprocessing
  reuse, multi-target amortization, or unproved assumptions are used.
- **Limitations:** only rational Miller values and `F_p^*` characters are
  tested; non-rational pairings over extension fields and non-homomorphic
  uses of Miller functions are not ruled out.  The sample ratio counts are
  finite samples (600/206/88 triples) and only compare with uniform random
  controls; the theoretical `gcd(n,p-1)=1` obstruction is exact.

**Verdict:** negative obstruction: no rational order-`n` character/pairing
reduction exists for prime-order prime-field curves (proved via
`gcd(n,p-1)=1` and cyclic Weil pairing), and on the tested curves Miller
function values are nonconstant/random-like rather than a multiplicative
encoding of `k` (empirical evidence, not a theorem for all curves).
No sub-rho or `n^{1/3}` algorithm follows; the practical non-Bernstein
prime-field ECDLP objective remains open.
