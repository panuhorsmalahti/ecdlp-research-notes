# C10 — Binary auxiliary degree by divisibility instead of `d = 2n`

**Date:** 16 Dec 2026  
**Files (new only; no existing file modified):**

- `C10_BINARY_DEGREE_OPTION.md` (this note)
- `c10_binary_degree_toy.py`
- `c10_binary_degree_output.txt`

**Reproduction (from `workspace`):**

```text
python c10_binary_degree_toy.py > c10_binary_degree_output.txt
```

Recorded run on Python 3.13.14 (Windows): **internal runtime 0.112 s**, exit code 0.  
The script is deterministic for all mathematical content; only the final runtime line varies.  
**No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim is made.**  
**Conditional on the correctness of the preprint (v1.3, 14 Dec 2026, primarily AI-generated and awaiting
human peer review; see `BINARY_DLOG_PAPER_IDEAS.md` §1.4).** The short-parameter and two-graph variants used
below are part of the preprint's hand-proof sections, not the Lean-checked polynomial-time core.

**Sources read.**  
`CODEX_NEXT_IDEAS_10.md` Idea 7 (lines 739–816); `BINARY_DLOG_PAPER_IDEAS.md`; `RESEARCH_LOG.md` Sec. 293 and
Sec. 299; official paper sources in  
`temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\`:
`main.tex`, `overview.tex`, `interpolation.tex`, `parameters.tex`, `circles.tex`, `secants.tex`, `solution.tex`,
`cost.tex`, `adaptive.tex`, `projector.tex`, `randomized.tex`, `shortparams.tex`, `shortgraph.tex`.

---

## 0. Bottom line

1. **`d = 2n` is not forced by the incidence, norm-valuation, or primitive-lift arguments.** The paper itself
   already states in `build/shortparams.tex:229-240` and `build/shortgraph.tex:329-338` that one may take any
   even `6 <= d <= 2n` with `n | j d` (where `s = 2^j`), and both sections give the same sufficient checks:
   `F subset J`, `q^{d/2} = s^d === 1 mod L`, and `(s^d-1)/L === S_0 (j d/n) mod L` a unit.
2. **For favourable composite `n`, smaller `d` works and `e`, `s`, `q` can all shrink simultaneously.**
   On the requested targets `n = 48, 96, 192, 384, 768`, the best candidates found are:

   | `n` | paper main baseline (`d=2n`) | main-thm best | shortparams `h=1` best | shortgraph best | `q_base/q_SG` |
   |---:|---|---|---|---|---:|
   | 48 | `d=96,e=12,s=4096,q=2^24` | `d=6,e=8,s=256,q=2^16` | `d=6,e=8,s=256,q=2^16` | `d=8,e=6,s=64,q=2^12` | **4096** |
   | 96 | `d=192,e=13,s=8192,q=2^26` | `d=8,e=12,s=4096,q=2^24` | `d=12,e=8,s=256,q=2^16` | `d=16,e=6,s=64,q=2^12` | **16384** |
   | 192 | `d=384,e=14,s=16384,q=2^28` | `d=16,e=12,s=4096,q=2^24` | `d=24,e=8,s=256,q=2^16` | `d=24,e=8,s=256,q=2^16` | **4096** |
   | 384 | `d=768,e=15,s=32768,q=2^30` | `d=32,e=12,s=4096,q=2^24` | `d=32,e=12,s=4096,q=2^24` | `d=48,e=8,s=256,q=2^16` | **16384** |
   | 768 | `d=1536,e=16,s=65536,q=2^32` | `d=64,e=12,s=4096,q=2^24` | `d=64,e=12,s=4096,q=2^24` | `d=96,e=8,s=256,q=2^16` | **65536** |

   `e` does **not** grow in these examples; it shrinks. For `n=48`, under the main `thm:two` threshold alone,
   `d=6,e=8,s=256,q=2^16` works versus baseline `d=96,e=12,q=2^24`.
3. **But choosing a very small `d` blindly can force `e` to explode and worsen `q`.** The exact criterion is
   not `n | e d` alone but: for fixed `e`, `m_e = n/gcd(n,e)` must divide `d`, and an even multiple of `m_e`
   in `[6, d_max(e)]` must exist, where `d_max(e)` comes from the interpolation margin (`s/32` main,
   about `s/8` shortparams `h=1`, about `s/2` shortgraph). E.g. for `n=768`, `d=6` forces `e` to be a
   multiple of `128`, so `q=2^256`, vastly worse than the optimum `d=96,e=8,q=2^16`.
4. **Uniform scope is restricted.** For odd prime `n` and every cost-relevant `e < n`, `gcd(n,e)=1`, so
   `n | e d` forces `n | d`; evenness forces `2n | d`, and `d <= 2n` forces **`d = 2n`**. The only small
   exception found is `n=5` (where `e=5=n` permits `d=6` and still beats the baseline `q`). Composite/even
   `n` can share a divisor with `e`; all even `n = 4..120` had `d < 2n` and (for SP/SG) smaller `q` than the
   main baseline. This is a **restricted composite-`n` constant/polylog improvement**, not a uniform
   asymptotic exponent gain.
5. **No new exponent appears.** For any improving candidate, lowering `d` can reduce `e` by at most
   `O(log log n)` relative to the baseline `e_0 = log_2 n + O(1)` (under SG, `n/gcd(n,e) <= d < s/2` gives
   `n <= e 2^{e-1}`), so `q` drops by at most a polylog factor and remains `q = n^{2+o(1)}`; matrix orders
   drop by polylog factors `q^2`, `q^3`, not by a power of `n`. The existing `n^{14+o(1)}` bit time,
   `n^{9.6617636348...+o(1)}` adaptive time (Theorem 15.1), and `O~(n^{8.486})` space (Corollary 21.1)
   keep the same exponents conditionally; only constants/polylogs change.
6. **No factorization of `2^n-1` or `L` is used.** Candidate selection uses only `n`, `e`, divisors/gcd with
   `n`, and the known interpolation thresholds. `L = M/S_0` is deterministic trial division through `2q`.
   For every candidate satisfying `n | e d` and `d <= 2n`, the first-order valuation is automatic:
   `k = e d/n <= 2e < 2q <` every prime factor of `L`, hence `gcd(k,L)=1`. Exact `L`-relaxation scans for
   all five targets and all smaller `e` found **no** candidate with `n` not dividing `e d` that passed
   `L | s^d-1` plus valuation.

---

## 1. Exact parameter definitions and every condition involving `d`, `2d`, `4d`

Notation: `n` is the target field degree (`F = F_{2^n}`, input bit length `Thetas(n)`); `d` is the auxiliary
extension degree (`J = F_{q^d}`); `e = log_2 s`; `q = s^2 = 2^{2e}`; `L` is the unfactored cofactor after
small-prime removal. (This is the paper's `n`, not an ECDLP group order.)

### 1.1 Base definitions (`build/parameters.tex`)

- `parameters.tex:13-27`, `eq:params`:
  ```
  d = 2n,   s = 2^{ceil(log2(32 d))},   q = s^2,
  k = F_q,  k_i = F_{q^i},  J = F_{q^d},
  M = 2^n - 1,  N = q^d - 1 = s^{2d} - 1.
  ```
  Thus `q = O(n^2)`, `F` embeds in `J`, `M | N`. `M = S_0 L` where `S_0` is the product of full prime
  powers of `M` at primes `<= 2q`, found by trial division; `gcd(S_0,L)=1`; `L` is not factored; if `L=1`
  skip to small-prime calculation.
- `parameters.tex:29-37`: `R=Z/L`, `Rhat=Z/L^2`, `u=s mod L`; `u^2=q` and `u^d=1` in `R`. The numbers
  `q`, `q-1`, `q+1`, `2d` and all elliptic-curve point counts over `k` are units in both `R` and `Rhat`:
  every prime of `L` exceeds `2q`, and each point count lies in `(0, 2q)` by Hasse.
- `parameters.tex:39-55`, `lem:extra`: there is a lift `uhat in Rhat^x` of `u` with `uhat^d=1`;
  `q - uhat^2` is `L` times a unit in `Rhat`, and `q - uhat^{-2}` is a unit. Proof:
  `(s^d-1)/L === S_0 log_2 q (mod L)` is a unit (using `s^d=(2^n)^{log_2 q}`), and
  `uhat = s - (s^d-1)/(d s^{d-1})`; denominator uses `2d` invertible.

### 1.2 Embedding, `s^d === 1 mod L`, and first-order valuation

- `u^d=1 in R` (`parameters.tex:33`) is `L | s^d - 1 = 2^{e d} - 1`.
- `F` embeds in `J` and `M | N = 2^{2 e d}-1` (`parameters.tex:22`; `cost.tex:39-41` says the input
  polynomial splits over `J` since `n | d log_2 q = 2 e d`).
- `lem:extra` needs not merely divisibility but exact first-order valuation:
  `(s^d-1)/L` is a unit modulo `L`, i.e. `s^d != 1 mod p^2` for every `p | L`.
- In the paper's `d=2n` setting, `log_2 q = 2e`, and both `n | 2ed` and `L | s^d-1` hold automatically.
- The sufficient condition used by the paper's own generalized-degree passages
  (`shortparams.tex:229-240`, `shortgraph.tex:329-338`) is
  **`n | e d`** (plus `d <= 2n` and even). Then:
  - `s^d = (2^n)^{e d/n}`, so `s^d === 1 mod M`, hence mod `L`;
  - `(s^d-1)/L === S_0 (e d/n) (mod L)`, and since `1 <= e d/n <= 2e < 2q <` every prime of `L`,
    it is a unit; this is automatic, not an extra L-dependent check;
  - `M | N` because `n | e d` implies `n | 2 e d`; `F subset J`;
  - `q^{d/2} = s^d === 1 mod L` (requires `d` even).
- If one relaxes `n | e d` to the exact condition `L | 2^{ed}-1` plus valuation, this is deterministically
  testable without factoring `L` (knowing `L = M/S_0`): compute `pow(2,e d,L)`, and check
  `gcd(((2^{ed}-1)//L) mod L, L)=1` (or use `pow(2,e d,L^2)`). Our script tested this for all targets and
  all smaller `e`: **no L-dependent passes**; it remains a nonuniform/special-factor possibility only.

### 1.3 Parity and degree conditions (`d` even, `d > 4`, `2Q != O`, `2R_* != O`)

- `parameters.tex:184-206`: `|T|=|T_1|=2(q+1)-m === 2 (mod 4)`; `T_0=2T_1` has odd order;
  `T_1 = T_0 sqcup (Z+T_0)`; and `eq:odd-image`:
  `phi(T)=T_0`, `phi U in T_0 \ {O}` if `U in T`, `x(U) in Omega_C`.
  Proof at lines 201-203 uses **`d` even**: `H` is rational and `d` even, so `T cap H` consists of
  `O` and the point of order two on `E`; the image has index two in `T_1` and equals `2T_1`.
  If `d` is odd, `H` has odd order, `T cap H={O}`, and `|phi(T)|=|T|=|T_1| != |T_0|`; `phi(T)=T_0`
  fails (negative control E3).
- `parameters.tex:89-99`, `eq:lang`: choose `P` with `pi P = P+Q`; orbit length `d`, `P in E(J)`,
  `alpha=x(P)` degree `d` over `k`. If `pi^i P = -P`, then `2P=-i Q in E(k)`, forcing `2Q=O`, impossible.
  Hence `2Q != O` is needed (i.e. `d > 2`; for even `d`, `d >= 4`; in fact `d >= 6` below).
- `circles.tex:50` and `secants.tex:30-33`: `2R_* != O` (since `R_*` generates `G/K` of order `d`,
  `d | ord R_*` by `parameters.tex:141-145`; for `d >= 3`, `2R_* != O`). It ensures the two degree-two
  pencils have distinct involutions / the special pairs are distinct.
- `circles.tex:170-174` and `circles.tex:220`: `d > 4` so evaluations at `P` are finite/nonzero and
  `ord R_* >= d > 4`. With even `d`, the smallest admissible is **`d = 6`** (paper's own
  `shortparams.tex:230`, `shortgraph.tex:330` state "even `6 <= d <= 2n`").
- `shortparams.tex:252-255`: the absolute-table recovery uses `(d/2)Q` being the nonzero point of order two
  and `alpha^{q^{d/2}}=C/alpha`, so **`d` even** and `q^{d/2} === 1 mod L` are required; `shortgraph.tex:353`
  likewise uses `q^{d/2}`.
- `parameters.tex:145-150`: `iota: G -> Z/dZ`; `j(U)=iota(U-sigma U)` values mod `d`; `circles.tex:86-101`
  uses `u^{-j(t)}` and `d_{-a}=d_a`.

### 1.4 Interpolation margin and degree inequalities

- **Main theorem** `interpolation.tex:15-26` (`thm:two`): `d >= 2`, **`s >= 32 d`**, `beta in J` degree `d`
  over `k`; table `R(z)=lambda(1+beta z)^x` on `Omega_c`, `0<=x<N`; recovers `x` in `O(q^3)` field ops
  using two linear systems over `J`; ratios `(1+beta z)/(1+beta z_0)` generate `J^x`.
  The paper comments at lines 28-33 that later it uses `d=2n` and `s` of order `n`.
- `lem:interpolate` `interpolation.tex:40-50`: for `d>=2`, `s>=32 d`, `W,G in J[T]` nonzero,
  `deg W, deg G <= 2 d s`, `W(t)=G(t^s)` on `Omega_c`, one has `[ord_xi W]_s <= 4d+4` at every nonzero
  `xi`. Proof uses `l=2d+2` (line 68), exponents up to `2ds+s/2` (line 73), degrees
  `q-s+2d+1` (line 75), interval `[q/8+2ds+2,q/2-1]`, and `q/8-2ds >= q/16 > s` (line 90), giving the
  margin constants. Lines 146-152: `|Omega_c| > 2 d s`.
- First system `interpolation.tex:167-180`, `eq:two-system`: `D(z^s)=R(z)A(z)`, `D(0)=1`,
  `deg D, deg A <= d s`; particular solution `D=prod g_i^{a_i+1}`, `A=lambda^{-1} prod f_i^{s-b_i}`;
  digits `x=sum_{i<d}x_i q^i`, `x_i=s a_i+b_i`, `0<=a_i,b_i<s`.
- Multiplicity bounds `interpolation.tex:189-208`: `e_0=4d+4`, `[nu_i-a_i]_s <= e_0`,
  `[mu_i+b_i+1]_s <= e_0`; `W=D prod g_i^{s-a_i}`, `G=lambda A prod f_i^{b_i+1}` have degree `<=2ds`;
  `z -> z^s` interchanges `Omega_c` and `Omega_{c^s}`.
- Second interpolation / digit reconstruction `interpolation.tex:212-258`: shift
  `H=sum_{i<d}(s u_i+v_i)q^i`, `u_i=[s/2-nu_i]_s`, `v_i=[s/2+mu_i+1]_s`; `x'=[x+H]_N`; base-`s`
  addition modulo `N=s^{2d}-1` has `d` digits and carry 0/1; centered digits satisfy
  `s/2-e_0 <= a'_i <= s/2+1`, `s/2 <= b'_i <= s/2+e_0+1` (lines 224-227) — these lie inside `[0,s)`
  because `s>=32d > 2e_0+2=8d+10`. Second system minimizing `deg D`: orders of `W` at `g_i` roots
  `>=s-a'_i>e_0`, of `G` at `f_i` roots `>=b'_i+1>e_0`; lemma gives `>=s`; then `F_1^s|W`, `F^s|G`;
  dividing gives new pairs with orders `s-1>e_0` unless orders `>=s+1`; hence canonical `D,A` are forced;
  read `a'_i,b'_i` by repeated division, reconstruct `x'-H mod N`.
- System sizes `interpolation.tex:273-277`: each of the two systems has at most `q` rows and
  `2 d s + 2` columns; all fits in `O(q^3)` operations over `J`; exponents have `O(d log q)` bits.
  `interpolation.tex:286-304` (`cor:shortadvice`) even takes `d=n` in the advice-bound corollary.
- **Shortparams variant** `shortparams.tex:9-19` (`prop:shortparams`): for any fixed positive integer `h`,
  the recovery/generation conclusions of `thm:two` hold for powers of two
  **`s >= (4+4/h)d + 8`**; at most `h` first interpolations and `ceil(h/2)` second interpolations;
  total cost `O(h^2 q^3)` `J`-operations. Lines 21-28: for `d=2n`, `h=1,2,4` give thresholds
  `16n+8, 12n+8, 10n+8`; `h=1` still needs only two systems; `h=ceil(log_2 n)` gives `(8+o(1))n` with
  `O((log n)^2)` systems. (In our tables `SP1` is `h=1`, threshold `s >= 8d+8`.)
- **Shortgraph variant** `shortgraph.tex:9-21` (`prop:sg`): keep same `d>=2, s, q, J, N`; for integer
  `r>=2` suppose `g=s-2d>0` and **`g^2 >= 5 r s`**; then ratios generate `J^x`; recovery uses
  `O((s/r)^4)` systems of `O(q)` rows/columns over `J`, in `O((s/r)^4 q^3)` field operations.
  `eq:sg-search` lines 23-33 for `d=2n`: `g=s-4n >= s/log_2 s`, `g^2 >= 10 s`,
  `r=floor(g^2/(5s))`. In proof lines 37-46: `b=d+r`, `g>=5r`, `2b<s-1`, `g>=10`. Application lines
  316-338 scans `s=2^j` upwards using least even `d>=6` with `n | j d` and tests `eq:sg-search` with
  `g=s-2d`; this is exactly the generalized-degree search audited here. Lines 356-358 note
  `s/r <= 10(log_2 s)^2` under `eq:sg-search`, so the number of systems is polylogarithmic.
- **Folding/adaptive caveat:** `shortparams.tex:270-272` and `shortgraph.tex:363-366` explicitly retain
  `d=2n` when starting the `sec:fold` binary-degree rounding; `adaptive.tex:26` says Theorem 15.1 retains
  the original parameters `eq:params`. Thus applying the smaller-`d` parameter choice to those variants
  requires rechecking their rounding/schedule hypotheses beyond the base circle system.

### 1.5 Auxiliary curve, quotient, twist counts, `4d` and `2d` uses

- `parameters.tex:59-63`, `eq:curve-count`:
  **`m = 4d (floor(q/(4d)) + 1)`**, so `q < m <= q+4d`, `4 | m`, `d | m`, and
  `(q+1-m)^2 < q` since `s >= 32 d` (indeed `|q+1-m| < 4d <= s/8`).
  The condition `4 | m` ensures the twist has exactly one factor of two in its point count;
  `q+1-m` is odd so an ordinary curve exists by Waterhouse; cyclic rational point group by Voloch
  (`parameters.tex:64-73`).
- `parameters.tex:70-85`, `eq:ordinary`: `E: y^2+xy=x^3+A x^2+B`, `B!=0`, `#E(k)=m`, `Q in E(k)`
  with `ord Q=d`; `Q` is `m/d` times a generator (lines 81-82). `m/d` integer needs `d|m`.
- `parameters.tex:89-99`: `P` with `pi P=P+Q`; `2Q!=O` ensures `alpha=x(P)` has degree `d`.
- `parameters.tex:101-113`: quadratic twist `E^tw(k)=ker(1+pi)`; its nonzero finite horizontal
  coordinates are exactly `Omega_C`.
- `parameters.tex:130-150`: quotient isogeny `phi:E->E_1=E/H` is separable unramified of **degree `d`
  even**; `R_*=phi P`, `G=E_1(k)`, `K=phi E(k)`; `G/K` order `d`; `R_*` generates it; `d | ord R_*`;
  `iota: G -> Z/dZ` tabulated by cosets.
- `parameters.tex:161-180`: `X=E_1^tw`, `sigma=-pi_1`, `T_1=X(k)`, `Gamma=X(k_2)`,
  `j(U)=iota(U-sigma U)`; `|Gamma|=|G||T_1|`, `(1+sigma)Gamma=T_1`, `(1-sigma)Gamma=G`;
  `sigma R_*=-R_*`; since `2R_*!=O`, `R_* notin T_1`.
- `parameters.tex:184-206`: twist counts `|T|=|T_1|=2(q+1)-m === 2 (mod 4)`, `T_0=2T_1` odd order,
  `T_1=T_0 sqcup (Z+T_0)`, `phi(T)=T_0`.
- **Shortgraph curve variant** `shortgraph.tex:316-325`: replace `eq:curve-count` by
  **`m = 2d (floor(q/(2d)) + 1)`**. For even `d`, `4 | m`, `d | m`, `q < m <= q+2d`; with `s > 2d`,
  `|q+1-m| < s`; `m-d>q-d>6d`; twist order `2 mod 4`; same circle/comparison construction.
- `circles.tex:104-111`: plane sections indexed by `r in T_0\{O}`, `D,E' in D`; `4r != O` holds
  automatically because `T_0` has odd order.
- `circles.tex:139-142`: number of **columns** at most `q^2+1+|T_1|`; number of **rows** at most
  `|Gamma|+(|T_0|-1)(q+1)^2+|T_1|`, including symmetry equations; each row has at most `q+5`
  nonzero entries. With `|T_1|=2(q+1)-m=Thetas(q)`, `|T_0|=|T_1|/2=Thetas(q)`,
  `|G|=m=Thetas(q)`, `|Gamma|=|G||T_1|=Thetas(q^2)`, so `c_cols=O(q^2)` and `a_rows=O(q^3)`.
- `circles.tex:191`: `deg nu = m/d = |K|`, uses `d|m`.

### 1.6 Incidence, norm valuation, primitive lifts, pivots, and norm-back

- `secants.tex:10-18` (`prop:comparison`): any two solutions satisfy
  `d_a d'_{a'} = d_{a'} d'_a mod L` for `a,a' in T_0\{O}`.
- `secants.tex:131-159`: three identities over `Rhat=Z/L^2`:
  `M_r^T W Psi=0`, Gram symmetry, and
  `Psi^T W Psi = (2m/rho)(q-z_*)(q-z_*^{-1})`, which is `L` times a unit by `lem:extra`.
  Explicitly with `a=s^d-1`, `a^2=0` in `Rhat`, `q-z_*=2 q a/d` (uses `d` a unit in `Rhat`), and
  reducing `q-z_*^{-1}` to `(q^2-1)/q mod L` gives
  `Psi^T W Psi = 4m(q-1)/d (s^d-1)` in `Rhat` (lines 156-158). This needs
  `d` invertible/`m/d` integral, `q-1` unit, and exact first-order valuation `s^d-1=L*unit`; **it does
  not require `n | d` or `d | n`**, only the curve condition `d | m` and units.
- `secants.tex:414-440` (`sec:projection`): true projection `d^*` has entries generating the unit ideal
  of `R`; comparison + Bezout gives every solution projection is a multiple of `d^*`; the projected
  solution module is **free cyclic of rank one over `R`**, with no coordinate assumed a unit.
- **Primitive lift** `parameters.tex:39-55` (`lem:extra`) as above needs `2d` invertible (`d` unit) and
  `q-q^{-1}` unit; gives `uhat^d=1`, `q-uhat^2=L*unit`, `q-uhat^{-2}` unit.
- **Composite-ring pivots / primitive generator** `solution.tex:5-50`: maintain `c x c` matrix `B`
  whose image is the solution module; row update uses determinant-1 column operations and
  `B U diag(L/gcd(r,L),1,...,1)`; generator selection scans projected entries `b` with
  `m'=gcd(m,b^{ceil log2 L})` and CRT; works without factoring `L` and without any unit coordinate.
  `adaptive.tex:62-66, 94-103, 113-119` uses unit-pivot selection/splitting at changed moduli; again
  `d` enters only through `L`, unit factors, and the table identity.
- **Norm-back / large component** `solution.tex:63-103`, `eq:power-table`:
  ```
  w^{S_0 b_z}
    = Norm_{J/F}((alpha+z)/(alpha+z_0))^{S_0 x_w}
    = ((alpha+z)/(alpha+z_0))^{(N/L) x_w}
    = (1+beta z_0)^{-(N/L)x_w} (1+beta z)^{(N/L)x_w}.
  ```
  Uses `N/M` integer (`M|N`, i.e. `n | 2ed`), `N/L` integer (`L|M|N`), exact division by `N/L`,
  recovery of `(N/L)x_w in [0,N)` by `thm:two` with `beta=alpha^{-1}` of degree `d`.
  Then `x_g X === x_h mod L`, `r=gcd(x_g,L)`, `e_L=L/r`; small prime powers `p^a || S_0` by digit
  lifting (`solution.tex:105-131`). For absolute tables, `shortparams.tex:243-264` additionally needs
  `d` even for `(d/2)Q` and `q^{d/2}=s^d === 1 mod L`.
- **Small-prime/randomized auxiliary inequalities** `shortparams.tex:238-240`, `shortgraph.tex:337-338`:
  in the search, `s>2d`, `e=log_2 s >=4`, `q>=256`, `q>2ds>=8n` / `q>8n` (used in
  `randomized.tex:121,278` bucket probability). These hold for all listed candidates; our script checks
  `q>2ds`, `q>=256`, `q>8n`.

### 1.7 Matrix dimensions and cost formulas (`cost.tex`, `adaptive.tex`, `projector.tex`)

- `cost.tex:130-134`: `a=O(q^3)` rows, `c=O(q^2)` columns, at most `p=q+5` nonzero entries per row;
  entries are `n`-bit residues modulo `L`.
- `cost.tex:187-192`, `eq:time`:
  ```
  O~((a/b+1)c^2 n + a p c n^2 + a b c n + c^3 n^2 + a c n^3) = O~(n^14)
  ```
  with batch `b=n` (chosen around line 167). For `a~q^3`, `c~q^2`, `p~q`, literal `q`-orders are
  `q^7` vs `q^6 n^2` (and `q^5 n^3` etc.).
- `cost.tex:197-200`: two interpolations cost `O(q^3)` operations on `O(d log q)`-bit field elements,
  charged `O~(n^3)` per operation giving `O~(n^9)` time. Space `O(c^2 n)=O~(n^9)` bits,
  field systems `O(q^2 d log q)` bits (`cost.tex:212-215`).
- `main.tex:137-145` Theorem 1.1: deterministic `O~(n^14)` bit time, `O~(n^9)` space.
- `adaptive.tex:10-22` Theorem 15.1: deterministic `n^{10-alpha+o(1)}` bit time,
  `10-alpha=9.6617636348...`, `O~(n^9)` working bits; line 26 retains original parameters `eq:params`;
  line 29 uses `c` of order `q^2=Theta(n^4)`.
- `projector.tex:9-12` Corollary 21.1: deterministic time of Theorem 15.1 with `O~(n^{8.486})` bits.

---

## 2. Divisibility criterion and exact enumeration

Fix `n`, `e` (`s=2^e`, `q=s^2`) and an interpolation regime with allowed maximum `d_max(e)`:

```
m_e := n / gcd(n, e).
n | e d        <=>   m_e | d.
d must further be even, d >= 6, d <= 2n, d <= d_max(e),
```

with `d_max(e)` given by:

- **M** (`thm:two`): `d <= s/32 = 2^{e-5}`.
- **SP1** (`shortparams h=1`): `s >= 8d+8` gives `d <= (s-8)/8`.
  (General `h`: `d <= h(s-8)/(4(h+1))`.)
- **SG** (`prop:sg`): `d < s/2`, and more precisely `g=s-2d` must satisfy
  `g e >= s`, `g^2 >= 10s`, `r=floor(g^2/(5s)) >=2`, plus the equivalent lemma checks
  `g>=5r`, `2(d+r)<s-1`, `s<=10 e^2 r`, `g>=10`, `q>7d`. Thus `d_max(e)` is
  approximately `(s - ceil(sqrt(10s)))/2`, exact by testing.

So for each `e` one takes the smallest even multiple of `m_e` that is at least `6`, call it
`L_even(m_e)`; feasibility at `e` holds iff `L_even(m_e) <= d_max(e)` (with `L_even(m_e) <= 2n` if
enforcing the paper's search range). The smallest feasible `e` gives the minimal `q`; among candidate
`d` at that `e`, smaller `d` lowers `J`-degree and interpolation column count `2ds+2`.

### 2.1 Exhaustive enumeration for targets (all even `d` in `[6,2n]`)

The script enumerates **all** even `d in [6,2n]` for each target and each regime, computes the minimal
feasible `e` multiple of `m_e`, verifies every symbolic condition above, and selects minimal `(2e,d)`.
Counts of valid `d` equal `n-2` in all target/regime cases (`46,94,190,382,766` for `n=48..768`), since
for every even `d` some sufficiently large `e` multiple of `m_e` passes the threshold; the meaningful
object is the smallest feasible `e`/`q`.

**Key target facts (see output Section A for the complete per-`d` top lists and `d_at_min_e`):**

- `n=48`:
  - M: `valid_d=46`, best `e=8,d=6,s=256,q=2^16`; all `d` with `e=8` at minimum: `[6]`.
    (`q` better than baseline for 4 `d` values.)
  - SP1: best `e=8,d=6` (`d=6,12,18,24,30` all have `e=8`); q factor 256.
  - SG: best `e=6,d=8,s=64,q=2^12`; `d=8,16` both achieve e=6 (`d_at_min_e=[8,16]`);
    q factor 4096. For `d=8`: `g=48, r=7`; for `d=16`: `g=32, r=3`.
- `n=96`:
  - M: best `e=12,d=8,s=4096,q=2^24`; `d_at_min_e` has many multiples of 8; q factor 4 vs baseline.
  - SP1: best `e=8,d=12,s=256,q=2^16`; `d=12,24` at min e; q factor 1024.
  - SG: best `e=6,d=16,s=64,q=2^12`; q factor 16384; `g=32,r=3`.
- `n=192`:
  - M: best `e=12,d=16,s=4096,q=2^24`; q factor 16.
  - SP1 and SG: both best `e=8,d=24,s=256,q=2^16`; SG q factor 4096, SP1 factor 4096;
    SG `g=208,r=33`; at min e `d=24,48,72,96` (all pass except those filtered by exact `g`).
- `n=384`:
  - M and SP1: best `e=12,d=32,s=4096,q=2^24`; factor 64.
  - SG: best `e=8,d=48,s=256,q=2^16`; factor 16384; `g=160,r=20`.
- `n=768`:
  - M and SP1: best `e=12,d=64,s=4096,q=2^24`; factor 256.
  - SG: best `e=8,d=96,s=256,q=2^16`; factor 65536; `g=64,r=3`;
    at min e `d_at_min_e=[96]`.

**Smaller `d` is real, not just a one-unit change:** in every row the optimal `d` is far below `2n`
(e.g. `8` vs `96`, `16` vs `192`, `24` vs `384`, `48` vs `768`, `96` vs `1536`). In the main regime
`s>=32d` still holds because `e` also drops by the right amount (`e=8` for `n=48`, `e=12` for
`n=96..768`); the SG regime drops to `e=6` or `8` and `s=64` or `256`.

### 2.2 Other even/composite `n`

Scanning all even `n=4..120` (`59` values) in output Section C:

- Main regime: `q` improved over the main baseline for `58/59` values (only `n=4` ties `e=8`, though
  `d=6` still reduces `d`); `d<2n` for all `59/59`; max `log_2(q_base/q)=8` at
  `n=48,64,72,90,108` (within this range).
- SP1: `q` improved for all `59/59`; `d<2n` all; max `log_2(q_base/q)=12` at `n=36,70,84,98`.
- SG: `q` improved for all `59/59`; `d<2n` all; max `log_2(q_base/q)=14` at `n=72,84,96,108`.
- SG minimal `e` distribution: `e=5` for `n=6,10,30`; `e=6` for 19 values including
  `n=12,18,36,48,60,72,96`; `e=7` for 11 values; etc.
- Examples outside the requested target list:
  - `n=30`: SG `e=5,d=6,s=32,q=2^10` (very small field `q=1024`);
  - `n=36`: SG `e=6,d=6,s=64,q=2^12`;
  - `n=60`: SG `e=6,d=10,s=64,q=2^12`;
  - `n=120`: SG `e=8,d=30,s=256,q=2^16` (no `e<=6` because `m_6=120/gcd(120,6)=20` and
    `d=...` fails SG margin; `e=8` with `m_8=120/gcd(120,8)=30`).

This is a **restricted family**: it relies on `n` sharing a divisor with a small `e` (equivalently a
small even multiple of `n/gcd(n,e)` fitting below `d_max(e)`). Since `gcd(n,e)` only depends on the
factorization of the small input integer `n` (not on factoring `2^n-1`), it is fully constructive.

### 2.3 Odd primes and the exact obstruction

Output Section D scans odd primes `5..97`:

- Main regime: optimal `d=2n` for **23/23** primes.
- SG regime: optimal `d=2n` for **22/23**, exception only `n=5` (`e=5,d=6` because `e=n=5` makes
  `n | ed` trivial for every `d`; `s=32,q=2^10` beats main baseline `q=2^18`; for larger primes the
  `e>=n` branch has `q>=2^{2n} >> n^2 2^{O(1)}` baseline and is not selected).
- Example `n=101`: base main `e=13,d=202`; M best `e=13,d=202`; SG best `e=9,d=202`.

Exact obstruction for odd prime `n` and `e<n`: `gcd(n,e)=1`, so `n|e d` implies `n|d`; even `d`
implies `2n|d`; the paper's search bound `d<=2n` implies `d=2n`. The baseline `e_0=ceil(log_2(64n))`
is `<n` for every prime `n>=11` (and n=7 also has e=7 option but not min q; n=5 is the tiny exception).
Thus the improvement is **not uniform over all `n`**, and `d=2n` remains the exact forced degree for
odd prime fields in the cost-relevant regime.

### 2.4 Exact `L` checks and L-relaxation

Output Section A performs exact deterministic trial division through `2q` (no supplied factorization) for
every target SG candidate (all have `q<=65536`), and for any M/SP1 candidate with `q<=65536`:

- `n=48` SG (`e=6,q=4096`): `L=1` (all prime factors of `2^48-1` are at most 673, removed since
  `2q=8192`). Same for `n=48` M/SP1 (`q=65536`): `L=1`. The hard circle/incidence system is skipped
  (`parameters.tex:26-27`), so `n=48` is smooth and formal dimension comparisons are not exercised in
  practice; still all parameter inequalities pass.
- `n=96` SG (`e=6,q=4096`): `L=65537*22253377` (41 bits), exact checks pass:
  `L | s^d-1`, valuation unit `gcd((s^d-1)/L,L)=1`, `q^{d/2}===1 mod L`, `k=1`, `M|N`,
  no prime `<=2q` divides `L`, all units (`q,q-1,q+1,2d,m,T,T_0,d`) coprime to `L`.
  For SP1 (`e=8,d=12,q=65536`): `L=22253377` (25 bits), all checks pass.
- `n=192` SG/SP1 (`q=65536`): `L` is 112 bits; all checks pass (`k=1`; `S_0*k mod L` identity matches
  `(s^d-1)/L mod L`; `q^{d/2}=1`; units).
- `n=384` SG (`q=65536`): `L` is 294 bits; all checks pass.
- `n=768` SG (`q=65536`): `L` is 678 bits; all checks pass.
- M/SP1 candidates with `q=2^24` for `n>=96` skipped exact `L` construction (`2q>131072` limit), but
  their parameter checks are symbolic and all pass; the uniform bound `k<=2e<2q` already proves the
  valuation unit for any `L` with prime factors `>2q`.

Output Section B tests relaxing `n | e d` to exact `L | s^d-1` + first-order valuation for every target
`n`, every `e` below the best SG `e`, and every even `d in [6,2n]` satisfying an interpolation threshold
and `n | 2ed` (embedded check), using the exact `L` for that `q`:
**NONE** pass for any target. The per-`e` lines show the `L` bit lengths (e.g. `n=96`, `e=5`,
`L_bits=41`; `n=192`, `e=6,7`, `L_bits=128`; etc.) and empty passing lists.

---

## 3. Cost accounting

### 3.1 Parameter and matrix dimensions for best candidates

From `circles.tex:139-142`:
`cols_bound = q^2+1+|T_1|`, `rows_bound = |Gamma|+(|T_0|-1)(q+1)^2+|T_1|`, `row_weight=q+5`.
Since `|T_1|=2(q+1)-m`, `|T_0|=|T_1|/2`, `|G|=m`, `|Gamma|=m|T_1|`, these are exact integer bounds in
the script. For the SG-best targets:

| `n` | best SG `(d,e,s,q)` | curve `m, trace, T, T0` | `cols_bound` | `rows_bound` | `p_row` | `J` degree `2ed` | `2ds+2` | `(s/r)^4` |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 48 | `(8,6,64,4096)` | `4112,-15,4082,2041` | `16,781,299` (~`2^24`) | `34,259,023,626` (~`2^35`) | 4101 | 96 | 1026 | `6.988e3` |
| 96 | `(16,6,64,4096)` | `4128,-31,4066,2033` | `16,781,283` | `34,124,739,602` | 4101 | 192 | 2050 | `2.071e5` |
| 192 | `(24,8,256,65536)` | `65568,-31,65506,32753` | `4,295,032,803` (~`2^32`) | `140,677,356,944,402` (~`2^47`) | 65541 | 384 | 12290 | `3.622e3` |
| 384 | `(48,8,256,65536)` | `65568,-31,65506,32753` | `4,295,032,803` | `140,677,356,944,402` | 65541 | 768 | 24578 | `2.684e4` |
| 768 | `(96,8,256,65536)` | `65664,-127,65410,32705` | `4,295,032,707` | `140,471,192,207,426` (~`2^47`) | 65541 | 1536 | 49154 | `5.302e7` |

Compare with paper-main baseline dimensions (output Section A): e.g. `n=768` baseline
`cols=18,446,744,078,004,516,867 (~2^64)`, `rows=39,614,062,404,559,716,684,545,393,666 (~2^95)`;
SG best reduces `cols` by `~2^32` and `rows` by `~2^48`, matching `q` reduction `2^16` and
`q^2/q^3` scalings.

### 3.2 Tradeoff: `e/s` growth vs `q/d` reduction

- For a feasible candidate, `e` is bounded below by the interpolation margin and by `m_e <= d_max(e)`.
  If one tries `d` much smaller than `n` without sharing enough factors with `n`, `m_e = n/gcd(n,e)`
  becomes large and forces `e` to be a large multiple of `m_e`.
  Example `n=768`, SG `d=6`: `m_e=768/gcd(768,e)` must divide `e d=6e`; `n|6e` requires `e` multiple
  `128`; smallest SG-valid is `e=128` (since `s=2^e` must satisfy `s>2d` etc.), giving `q=2^256` vs
  best `q=2^16` (a factor `2^240` worse). So **unconditional decrease of `d` is not a win**; the
  correct optimization is over `(e,d)` with `m_e|d` and `d<=d_max(e)`.
- For all target optima `e` does not grow; it decreases relative to the baseline (`12->8`, `13->12/8/6`,
  `14->12/8`, `15->12/8`, `16->12/8`).
- Asymptotic cap on the saving: under SG, `d <= s/2` and `d` is an even multiple of `m_e>=n/e`, so
  `n/e <= 2^{e-1}`, i.e. `e >= log_2 n - log_2 log_2 n + O(1)`. The main baseline has
  `e_0=log_2 n+6+O(1)`. Hence `e_0 - e_opt <= O(log log n)`, and `q_base/q_opt <= 2^{O(log log n)}
  = O((log n)^2)` (with a constant depending on the chosen threshold variant). Thus even in the best
  composite family, `q` is only reduced by a polylog factor relative to the uniformly scaled baseline,
  and `cols~q^2`, `rows~q^3` by polylog powers `4` and `6`.
- For fixed `n` in our finite table, constants are large (factors up to `2^16` in `q`), but that is a
  constant-factor/level effect, not a new exponent.

### 3.3 Interpolation systems and field arithmetic

- Interpolation system sizes (`interpolation.tex:273-277`): `q` rows and `2 d s+2` columns over `J`;
  `J` has degree `d log_2 q = 2 e d` over `F_2`. In the target optima `2ed = 2n` (`k=ed/n=1`), so
  `J = F_{2^{2n}}` (a quadratic extension of the target field) versus baseline `J` degree
  `4 e_0 n = O(n log n)` (`n=768`: baseline `J` degree `4*16*768=49,152` bits; SG `J` degree `1536` bits,
  factor 32 smaller). `2ds+2` also drops from `201,326,594` to `49,154` for `n=768`.
- **Important cost multiplier for SG:** `prop:sg` uses `O((s/r)^4)` systems (each `O(q^3)` field ops),
  not two systems. The script prints exact `(s/r)^4`:
  - `n=48`: SG factor `6988`; `q^3*(s/r)^4` vs SP1 two systems: `4096^3*6988 = 4.80e14` vs
    `2*65536^3 = 5.63e14` (comparable; circle dims still much smaller for SG).
  - `n=96`: SG factor `2.07e5`, `q^3*factor=1.42e16` vs SP1 two systems `5.63e14` (SG interpolation
    stage ~25x more field operations, though circle dims `cols` lower by `256x` and `rows` by `4096x`).
  - `n=192,384`: SG `q=65536` same as SP1, but factor `3622` or `2.684e4`; SP1 has factor 1 (two
    systems), so SP1 is strictly cheaper in interpolation for equal q.
  - `n=768`: SG `q=2^16` factor `5.30e7`; `q^3*factor≈1.49e22` vs SP1 `q=2^24` two systems
    `~9.4e21`, so SG interpolation stage is slightly worse despite much smaller circle matrix.
  One can often increase `s` to reduce `(s/r)^4` (for `s >> d`, `r ~ s/5` and `(s/r)^4 ~ 625`), at
  cost in q; the reported minimal-`e` SG candidates optimize circle dimensions, not necessarily total
  bit time. For the main/SP1 candidates `interp_factor=1` (two systems), so their q/`J`-degree gains
  translate directly to the interpolation stage.
- `cost.tex:187-192` bit-time terms with `a=q^3`, `c=q^2`, `p=q`:
  `~ q^7` and `~q^6 n^2` dominate (plus `q^6 n` etc.); reducing `q` by a factor `K` reduces these by
  roughly `K^7`/`K^6` in the model (subject to exact row/column constants and the interpolation factor
  above). In asymptotics `q=n^{2+o(1)}` for all feasible candidates that beat baseline (because
  `e=O(log n)`), so `n^{14+o(1)}` / `n^{9.6618+o(1)}` / `n^{8.486+o(1)}` exponents are unchanged.
- `n=48` has `L=1`: no circle linear system/solution matrix is needed in the actual algorithm
  (`parameters.tex:26-27`); all-pairs matrix-dimension comparison there is formal. For `n=96,192,384,768`
  `L>1` and exact L checks pass; the hard system is genuinely invoked.

---

## 4. Negative controls (exact condition failures; output Section E)

| # | Condition targeted | Exact instance | What fails / exact evidence |
|---|---|---|---|
| E1 | `L | s^d-1` (divisibility) | `n=96,e=6,d=8,s=64,q=4096` | `n|2ed` holds (`96|96`) and all SG inequalities pass, but `n` does not divide `ed=48`; exact `L=65537*22253377`, `2^{48} mod L = L-1 !=1`, so `L` does not divide `s^d-1`. Same `(e,d)` at `n=48` works because there `L=1`. |
| E2 | First-order valuation mod `L^2` | `n=96,e=6,d=16*65537=1048592,q=4096` (`L` from `2q=8192`) | `k=ed/n=65537`, so `L|s^d-1` but `gcd((s^d-1)/L,L)=65537 !=1`. Here `d>2n` and `k=65537>2q`, deliberately breaking `k<=2e<2q`; shows why valid candidates with `n|ed,d<=2n` are automatically protected. |
| E3 | Parity (`d` even) | `n=18,e=6,d=9,s=64,q=4096` | only `d_even` fails (all SG/curve/divisibility checks pass); `H=<Q>` has odd order and `T cap H={O}` (size 1), so `|phi(T)|=|T|=4090 != |T_0|=2045`; `eq:odd-image` fails. |
| E4 | Curve/twist count / Hasse | `n=10,e=4,d=10,s=16,q=256` (main `m=4d(...)`) | `m=280`, trace `q+1-m=-23`, `trace^2=529 >= q=256`; Hasse inequality fails; also `s<32d`/`s<4d` margins fail. |
| E5 | `2Q != O` (and `d>4`) | `n=6,e=6,d=2,s=64,q=4096` | `Q` of order 2 gives `2Q=O`; `d<=4` also violates evaluation degree and `2R_*!=O` is not excluded. |
| E6 | Interpolation inequality only | `n=48,e=7,d=48,s=128,q=16384` (SG) | `n|ed`, `d` even, `s>2d`, Hasse/curve/twist checks all pass, but `g=s-2d=32`, `g^2=1024 < 10s=1280`, `r=floor(1024/640)=1<2`; SG `prop:sg` fails (and main/SP thresholds fail). |
| E7 | Odd-prime obstruction | `n=101` | baseline/M `e=13,d=202`; SG `e=9,d=202`; for odd prime `n` and `e<n`, `n|ed` + `d` even + `d<=2n` forces `d=2n`. |

Additional details: `E3` shows odd `d` can accidentally have `4|m` and `d|m` in a specific instance, so
the parity requirement is not redundant with twist congruences; `E4` shows the `s>=4d` Hasse protection
is separate from the main `s>=32d` margin; `E6` isolates the exact SG `g^2>=10s` inequality.

---

## 5. Factorization assumptions, `L` dependence, and stopping rule

- **No supplied factorization:** the algorithm computes `M=2^n-1`, trial-divides primes `<=2q` to get
  `S_0` and `L=M/S_0`, and never needs the factorization of `L` (`parameters.tex:23-27`). The degree
  optimization only uses `n`, `e`, and `gcd(n,e)`; it depends on the factorization of the small integer
  `n` (available deterministically in polynomial time, e.g. trial division up to `sqrt n`), **not** on
  factors of `2^n-1` or `L`.
- **Uniform sufficient search:** for each `e` from small upward (bounded by baseline `d=2n`,
  `e_0=ceil log_2(64n)` which always passes and terminates), scan even `d<=2n` divisible by
  `n/gcd(n,e)`; check `d_max(e)` and `d>=6`; choose minimal `e` (or minimal q) among passing candidates.
  The search has only `O(n log n)` candidate pairs and is polynomial; it never fails because `d=2n`
  at the baseline is a fallback. This is constructible/deterministic without any factor oracle.
- **L-dependent relaxation:** the exact condition `L|s^d-1` plus valuation can also be tested
  deterministically from `L` (without factoring `L`) via `pow(2,e d,L)` and
  `gcd(((2^{ed}-1)//L) mod L,L)`. For all target `n` and all `e` below the best SG `e`, our script
  tested all even `d` satisfying an interpolation threshold and `n|2ed`; **none passed**. Thus we found
  no instance where a special factor of `2^n-1`/`L` allows `n` not to divide `ed` while satisfying the
  parameter checks. (Any such future instance would still be deterministic/constructible, but would
  not give a uniform theorem over all `L`.)
- **Stopping rule:** the hypothesis that incidence/norm valuation forces `d` to be a multiple of `n` is
  **false**; the exact obstruction is only:
  1. `n | e d` (embedding `n | 2ed` and `s^d === 1 mod L` plus valuation; uniform sufficient),
  2. even `d >= 6` and `d > 4`, `2Q!=O`, `2R_*!=O`, `d|m`, `4|m`, Hasse/Waterbury conditions,
  3. existence of an even multiple of `m_e=n/gcd(n,e)` in `[6,d_max(e)]` (and `d<=2n`).
  For odd prime `n` with cost-relevant `e<n`, this forces `d=2n`; for favourable composite `n`, smaller
  `d` and smaller `q` work, but only by a polylog factor asymptotically and with a large constant in
  small examples. No new polynomial exponent, no `n^{1/3}`/ECDLP claim; the result is **conditional on
  paper correctness** and restricted to the stated composite-divisibility families.

---

## 6. File/output index

- `C10_BINARY_DEGREE_OPTION.md`: this analysis and verdict.
- `c10_binary_degree_toy.py`: deterministic exact enumeration, all condition checks, exact `L`
  construction/checks, L-relaxation tests, negative controls, cost summary.
- `c10_binary_degree_output.txt`: recorded deterministic output (runtime 0.112 s; only runtime line
  varies).
