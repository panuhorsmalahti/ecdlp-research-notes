# Three-result synthesis: Zhang/Astra DLP program and cross-paper research levers

Date: 16 Dec 2026. Scope: synthesis of the three likely Zhang/Astra preprints and the first post of the X thread, with hill-climb ideas for the project's ordinary prime-field ECDLP goal. This is a research-triage document, not an algorithm claim. **No `O(n^(1/3))`/ECDLP claim is made.** Only this file was created; no existing file was modified.

Notation used below: `b = log2 q` is the field/group bit length (for a prime field, roughly the bit length of `p`); `X_b = sqrt(b log2 b)`; `d` is a digit-block count; `Y` is the effective digit/table base in the ECDLP paper; `D* = 2^{O(sqrt b)}` denotes the hidden factor in the ECDLP paper; `n_p = 3 + ceil(log2 q) ~ b`. For the binary paper, `n` is the extension degree and input bit length. Labels **A/B/C** are:

- **A** = *Elliptic Curve Discrete Logarithms in L[1/2] Time* (Hexagon `2612.02490v1`, 37 pp.; repo tag `ec-dlog-sqrt12-v1` / `ec-dlog-lean-v1`).
- **B** = *Deterministic discrete logarithms in finite fields via lattice Gaussian sums* (Hexagon `2612.01628v2`, 28 pp.; repo `dlog-v2.4`, Dec 16).
- **C** = *A deterministic polynomial-time algorithm for discrete logarithms in finite fields of characteristic two* (Hexagon `2612.02475v1`, 117 pp.; repo release `binary-dlog-v1.3`; resubmission of withdrawn `2612.02048v1`).

---

## 0. Bottom line

1. **Likely correspondence.** Result 1 of the X first post is A. Results 2 and 3 are **inferred** (not read from the first post) to be B and C respectively, based on `RESEARCH_LOG.md` Sec.287, the task board, the Hexagon records, and the paper abstracts.
2. **Three results are three different algorithms, not one unified attack.**
   - A is a direct, curve-aware ECDLP algorithm: exact-support elliptic-net weights over balanced digit spheres, evaluated by a common Tate/theta deformation and Gaussian-lattice sums.
   - B is a direct finite-field `F_q^*` algorithm: prefix counts lifted to characteristic `q`, short polynomial multipliers, digit-box Fourier inversion, shared lattice enumeration, and cube-face moment integration in polynomial space.
   - C is a binary-field `F_{2^n}^*` algorithm: common-unit ratio tables, elliptic isogeny/Frobenius presentation, trace-conditioned interpolation, plane sections of an elliptic quartic, 2x2 minor/incidence rigidity, and adaptive pivots over `Z/L`.
3. **Shared core.** A and B share the analytic Gaussian/Poisson/interval-sum evaluator and interpolation/deformation bookkeeping. C shares elliptic curves, interpolation/digit decoding, and linear algebra over composite rings conceptually, but **not** the net weights or lattice Gaussian sums. C's common-unit/incidence/adaptive-pivot mechanisms are unique to C.
4. **No practical change at 256 bits.** A's leading asymptotic term at 256 bits is about 156.8 bits; its exact printed parameter rule gives about 172–176 bits before `D*`, and explicit worst-case counts in the paper unfold `D*` to a multiplier far above that. This is far above Pollard rho (~2^128) and the cube-root target (~2^85.3). B has a better `L[1/2, 2sqrt6]` constant but is for `F_q^*`, not prime-order ECDLP. C is polynomial-time only for `F_{2^n}^*`, with huge explicit constants, and does not apply to `E(F_{2^n})` in general.
5. **Genuine new ECDLP consequence is only special-family.** B plus MOV/FR pairings gives subexponential `L[1/2]` for curves with small/polynomial-bounded embedding degree; C plus pairings gives polynomial-time ECDLP for **binary** curves with polynomial embedding degree (e.g. supersingular binary curves). This does not touch generic prime-field curves or generic prime-degree binary curves.
6. **Highest-value hill-climb levers** are: (R1) attack A's `Y^2` interpolation-node factor or `Y^4` frequency factor, the only direct route to lowering `sqrt12` toward `sqrt8` or `2`; (R2) port B's deferred scalar/face-moment/streaming-CRT machinery into A for space and constants; (R3) proof-carrying exact cost optimization; (R4) bounded transfer test for C's common-unit/incidence/adaptive-pivot machinery; (R5) special-family pairing corollary; (R6) binary-field ECDLP direct-transfer/descent obstruction; (R7) independent Lean/specification and experiment audit of C/B.
7. **Ordinary prime-field practical non-Bernstein `O(n^(1/3+o(1)))` ECDLP remains open and unachieved.** These papers do not meet the effective-exhaustion reopening gates for the fixed-arity decomposition bottlenecks.

---

## 1. Reconstructing the three results

### 1.1 X thread: only the first post is used

Fetched first post (16 Dec 2026), `https://x.com/kaiyizhangcs/status/2133092287462924691`:

> "Hi all! Before my GPT account was banned, I worked with Astra 6.3 on the discrete logarithm problem (DLP). Together, we obtained three new results. 1. The first L[1/2, 3.464] algorithm for ECDLP, to my knowledge."

The post is marked as the start of a multi-post thread. **This synthesis uses only that first post.** It does not claim any wording from later posts. It confirms: three results; Result 1 is an `L[1/2, 3.464]` ECDLP result; `3.464 ≈ sqrt(12)`. The attribution of Results 2 and 3 to B and C below is marked **inferred**.

### 1.2 Result A: ECDLP in `L[1/2, sqrt12]` via elliptic nets and Gaussian sums

**Source/abstract.** Hexagon `2612.02490v1`, Kaiyi Zhang, 37 pp., 15/16 Dec 2026. Claims deterministic classical DLP on arbitrary elliptic curves over finite fields `F_q` in worst-case bit time `L_q[1/2, sqrt12] = exp((sqrt12 + o(1)) sqrt(ln q ln ln q))`. Uses elliptic nets to construct a weight nonzero precisely when `[x]P = Q`; represents candidates as digit vectors; sums over spheres to isolate solutions and recover digits; evaluates the sums through a connection between elliptic nets, theta functions, and Gaussian sums over lattices. Claims Theorem 1.1 cites an independent Lean 4 existence proof for a **different** algorithm with unspecified `c > 0`; Theorem 1.2 gives the explicit `sqrt12` mathematical proof, described by the paper as awaiting human review with no end-to-end formal verification.

**Mechanism (as extracted in `PAPER_OVERALL_EXTRACTION_IDEAS.md`, `PAPER_NET_WEIGHT_IDEAS.md`, `PAPER_SPHERE_SEARCH_IDEAS.md`, `PAPER_THETA_GAUSSIAN_IDEAS.md`, `PAPER_PRACTICAL_ENGINEERING.md`).**

1. **Exact-support net weight.** For columns `R_j`, a rank-`s` elliptic net `W_v` satisfies `W_v = 0` iff `R_v := sum_j [v_j]R_j = O` on the admissible chart. To avoid division at zeros, A defines the regularized multiplication quotient `C_{b,v}` (using division polynomials) and a telescoping weight `Omega(v) = C_{M,v} W_{Mv+2e} prod_h W_{2A_h v+e}` for an odd annihilator `M`; then `Omega(v) != 0` iff `R_v = O`. For ECDLP, columns encode `P,Q`; order search uses columns on `P`.
2. **Digit spheres and isolation.** Write scalar `i` in radix `B` with `d` balanced digits; `a = ceil(sqrt n_p)`, `d = ceil(sqrt(12 n_p / ceil(log2 n_p)))`, `g = ceil(a/d)`, `A_rad = 2^{ceil(n_p/(2a))}`, `B = A_rad^2 + 1`, `Y = B^g`. On a sphere `||x||_2^2 = J <= J* = a(B-1)^2/4`, the balanced expansion is the unique shortest representation (Lemma 4.1). Centers and radii isolate `ord(P)` and the target log; a nonzero decisive sphere has exactly one contributing candidate; fixing digits one at a time self-reduces to a witness.
3. **Small-rank column expansion.** `M` is expanded in base `Y` with `d` digits; each quotient factor splits. The huge index `i` is replaced by `s = O(a + gd) = O(sqrt n_p)` short integer columns (carry-free base-`B` convolution of base-`Y` endpoints), with net/quotient degrees compressed from `~2^{2n_p}` to `Theta(Y^2 D*)`. Price: `s = O(sqrt n_p)` and `2^s` branch choices inside `D*`.
4. **Theta/Tate evaluator.** A common nodal degeneration sends all points to a nodal cubic with a common Tate parameter `t`; elliptic nets and regularized quotients become products of Jacobi theta factors with triangular-number exponents. A rational common-weight identity (Lemma 6.1) for modulus `B = A^2+1` collapses `h` simultaneous base-`B` residue constraints into one squared-norm shell with `H_h = floor(h(4B)^2/12) = Theta(hB^2)` weight entries. A slope/sign/cone split gives nonnegative radix exponents and at most `d` interval restrictions.
5. **Late division and scalar node sums.** Rational weights have a common denominator `D_w = p^e D'`; interpolation is done over `R = (Z/p^{e+1}Z)[t0]/(lift of f)` with shared unit lifts, then low coefficients are divided by `p^e` only at the end. Each separated node sum reduces to an exact integer polynomial evaluation, converted by damped congruences/finite Fourier inversion to a sum of Gaussian-damped quadratic phases over `Z^s` with at most `d` affine interval indicators. The joint interval evaluator and Appendix A lattice-Gaussian routine evaluate these in `2^{O(s + d log log b)} (log L)^d b^{O(1)}` time and space (up to the paper's `D*` bookkeeping).
6. **Cost.** With `D* = 2^{O(sqrt n_p)}` and `n_p = 3 + ceil(log2 q)`:

   ```
   T_A <= D* ( Y^10 + Y^6 * n_p^{d/2} ),      space_A = D* Y^2 bits.
   ```

   For `d ~ alpha sqrt(n_p / log2 n_p)`, `log2 Y / X ~ 1/alpha`, and the leading coefficient in units of `X_b = sqrt(n_p log2 n_p)` is

   ```
   max{ 10/alpha,  6/alpha + alpha/2 },
   ```

   minimized at `alpha = sqrt12`, giving `max{2.887, 3.464} = sqrt12`. The local node term `Y^6 n_p^{d/2}` dominates; the single-tape array/scans term `Y^10` is subdominant asymptotically.

**Cost reality at 256 bits.** Leading term `sqrt12 * sqrt(256*8) ≈ 156.8` bits. The exact printed rule gives `Y ≈ 65537`, `Y^10 ≈ 2^{160}`, `Y^6 n_p^{d/2} ≈ 2^{172–176}` depending on whether one uses `b=256` or the paper's `n_p=259` convention; before `D*`. The paper's explicit lower bound on truncation degree already gives `K` on the order of `2^{42}`–`2^{57}` at 256 bits (`PAPER_PRACTICAL_ENGINEERING.md`), and unfolding five printed worst-case counts gives a crude `D*` multiplier around `2^{272}` (optimistic model, not a proved lower bound), i.e. total operations `> 2^{400}` under that bookkeeping. Even the external EVTRAPPER review's conditional direct-batch floor exceeds `2^{160}` nodes with denominator work `> 2^{128}` before the fallback; its arithmetic was audited as correct, though its claim that this refutes the asymptotic theorem was rejected (`REVIEW_SECP256K1_COST_AUDIT.md`).

### 1.3 Result B: finite-field `F_q^*` DLP in `L[1/2, 2sqrt6]` with polynomial space

**Source/abstract.** Hexagon `2612.01628v2` (repo `dlog-v2.4`, Dec 16). For `q = p^m`, deterministic classical DLP in `F_q^*` with `L_q[1/2, 2sqrt6]` bit operations and `(log q)^{O(1)}` working bits in the worst case. No smoothness tests or smoothness estimates; unconditional; given a polynomial-basis field and nonzero `g,h`, returns least `x >= 0` with `g^x=h` or `⊥`; no factorization of `q-1` required; uniform in characteristic and extension degree. Companion Lean development proves correctness and a weighted operation bound for uniform and adaptive degree rules; bit-time and peak-space bounds are proved by hand.

**Mechanism (README, short proof, `CONTINUOUS_PREFIX.md`, `MOMENTS.md`, Lean README).**

1. **Prefix counts without smoothness/factorization.** `H(U) = #{0 <= i < U : g^i = h}`; bisection recovers least `x` from `1 + ceil(log2 q)` prefix counts. In `R = (Z/qZ)[Y]/(F)` with monic lift `F` of the field polynomial and multiplicative section `û = V^q`, Lemma 2.1 gives an exact integer count in characteristic `q`:

   ```
   sum_{0<=i<U} sum_{0<=j<M} (ĝ^i ĥ^{-1})^j = -H(U) * 1_R,   M=q-1.
   ```

2. **Digit bases and one scalar evaluation per auxiliary prime.** Write `i,j` in radix `B = 2^{ceil(n/d)}` with `d` digits; form only `s = d^2+d` bases `U_ab = ĝ^{B^{a+b}}`, `V_b = (ĥ^{-1})^{B^b}` in `R` by repeated squaring. The polynomial `Z(Y)` has degree `K = (m-1)E`, `E=d^2B^2+dB`. Each digit prefix is a union of at most `d^2` boxes of dimension `D=2d`. For each auxiliary prime `r`, evaluate `Z` at one usable root `t_r` of `F_ν = F - νq` mod `r`; use blocks, LLL to obtain a short multiplier `U_W`, and signed CRT with `O(1)` margin to reconstruct the exact count `H(U)` modulo `q`. Store only one block and accumulators; no full product/modulus or full polynomial expansion.
3. **Box sums by Fourier/lattice Gaussian.** Modulo `r`, discrete logs turn each box contribution into a bilinear exponential sum `S = sum_{(x,y) in box} exp(2πi(x^T A0 y + v^T y))`; Fourier inversion over `F_r^*` leaves one bilinear sum per box/frequency. Each interval indicator is expanded by Gaussian convolution at dyadic scales (continuous decomposition). Poisson summation in `y` gives a rank-`D` lattice independent of the moving centers; a second Poisson on a sublattice plus HKZ reduction turns the dense prefix into a dual tree. A single enumeration ball of radius `64 sqrt(lambda)` (with the paper's `lambda = n + ceil(log2 r) + D ceil(log2 mu)`, `mu = 128(b+1)`, and local `b = n + ceil(log2 r)`) covers a whole family of moving centers.
4. **Cube-face moments in polynomial space.** At each lattice point the integral over a cube of a quadratic exponential is computed by integration by parts / Taylor expansion. A naive table of all faces is exponential; splitting each path at its halfway face and recomputing sequentially costs `2^{O(a)}` matrix operations for dimension gap `a`. The deferred scalar version computes unscaled divided moments modulo a sufficiently large power of two, clears denominators via `S^j j! lcm(1,...,2N+1)^s`, and applies the rational scalar by binary splitting at the end. This avoids the huge dyadic approximation to `π` in the face modulus and is the source of the "deferred scalar evaluation" experiments.
5. **Cost.** Let `X = sqrt(n log2 n)` (here `n = ceil log2 q`), `d ~ c sqrt(n/log2 n)`, `R0 = (E+1)(n+1)^10`, `log2 R0 = 2n/d + O(log2 n)`. Then

   ```
   T_B <= poly(n) * ( R0^3 + R0^2 * 2^{O(d)} * X^{3d} ),
   space_B = poly(n) bits.
   ```

   Leading coefficient in units of `X`:

   ```
   max{ 6/c,  4/c + 3c/2 },
   ```

   minimized at `c = sqrt(8/3)`, giving `2sqrt6 ≈ 4.899`. The `R0^3` scan/CRT overhead is strictly below `2sqrt6`; the bilinear sum term dominates.

**Experiments/Lean scope.** Lean proves correctness for polynomial-basis fields, weighted operation bound, and individual storage bounds (Lean 4.33.1; `DLog.DiscreteLog.main`, `MomentTransform`). Full bit-time/space bound on sequential tapes is by hand. Small-field solver runs: `F_4` ~8.4 s, `F_7` ~1.9–3.5 s, `F_8` ~377.6 s, `F_9` ~157 s; long-axis tests length 257 / `2^31-1`, 32 coupled 4D cells, 9,215-degree full cell; two-layer face scheduling reduced peak RSS from ~4.1 GiB to ~364 MiB in one Python sample. No full default long-axis discrete-log solve was timed.

### 1.4 Result C: binary-field `F_{2^n}^*` DLP in polynomial time

**Source/abstract.** Hexagon `2612.02475v1`, 117 pp., repo release `binary-dlog-v1.3` (resubmission of `2612.02048v1` withdrawn "For security reasons"; content unchanged). Deterministic polynomial-time algorithm for `g^x=h` in `F_{2^n}^*` including preprocessing: `O~(n^14)` time and `O~(n^9)` space. No supplied generator, order, advice, or factorization. Lean 4 proves correctness and polynomial running time; explicit bit bounds derived separately. After removing small prime powers from `2^n-1`, works modulo the remaining cofactor `L`. Uses a cyclic isogeny of elliptic curves and plane sections of an elliptic quartic to build a linear system; weighted incidence shows the system determines logarithms of selected ratios of linear factors up to a common unit. Two rounds of polynomial interpolation recover logs of `g,h` up to the same unit, which cancels in a linear congruence for `x`.

**Mechanism (README, `short-proof.md`, TeX `overview.tex`, `adaptive.tex`, reference README/tests README).**

1. **Common-unit formulation.** The task is weaker than full logarithm table: recover `x_g = κ log_γ g`, `x_h = κ log_γ h mod L` for the same unknown unit `κ`. Then `x_g X = x_h mod L` is equivalent to the target equation on the large component even when `x_g` is a nonunit (`r = gcd(x_g,L)`, check `r | x_h`). Small prime powers `S0` are handled separately by digits; `L` does not need factorization.
2. **Ambient field vs auxiliary elliptic presentation.** Basic parameters: `d = 2n`, `s` a power of two at least `32d`, `q = s^2`, `J = F_{q^d}`, `β` of degree `d` over `F_q`. Choose an ordinary elliptic curve `E` over `k = F_q` with a point `P` of degree `d` whose `q`-power Frobenius acts by `πP = P + Q` for an order-`d` point `Q`. Set `α = x(P)` (degree `d`), `β = 1/α`. The target field `F = F_{2^n}` embeds into `J`; the selected linear factors are `α + x(U)` for `πU = -U`, and ratios are `(α+z)/(α+z0)`.
3. **Two-round interpolation decoder.** Values `λ(1+βz)^x` on the trace-conditioned subset of `F_q^*` satisfy `D(z^s) = λ(1+βz)^x A(z)`, linear in small polynomials `D,A`. The first interpolation bounds the two halves of every base-`q` digit of `x`; a simultaneous shift places digits in range where the second interpolation reads them exactly. Uniqueness also proves the selected ratios generate `J^*`. Both `x` and unknown common multiplier `λ` are allowed.
4. **Table construction via plane sections/incidence.** Plane sections of an elliptic quartic give a homogeneous linear system over `Z/LZ` whose true solution is given by the genuine logarithms (existence without knowing them). To show an arbitrary solution yields the same projected log vector up to a unit: pair lifts at precision `L^2`; all `2x2` minors of two scalar projections vanish; error products divisible by `L` disappear; the crucial norm is `L` times a unit; cancellation gives comparison mod `L`. The true projected vector is primitive by generation; Bézout combination makes the projected solution module a single free line. A primitive generator is computed over the unfactored composite ring `Z/L`.
5. **Adaptive pivots and faster bounds.** Sections 14–21 change how rows/relations are applied and selected. A failed multiplicative comparison locates a violated row among at most three grids; the algorithm reuses the inverse of a growing pivot matrix, handles nonunit pivots and precision changes in the composite ring, and splits moduli. Refined deterministic time `n^{10-α+o(1)}` with `10-α = 9.6617636348...` (`n^{9.6618+o(1)}`) and space `O~(n^8.486)` are hand-proved; the basic mathematical theorem gives `O~(n^14)` time and `O~(n^9)` space.
6. **Return.** Compose the conceptual logarithm on `J` with norm `J -> F` and `log_γ` on `F`; from table `b_z`, `w^{S0 b_z} = ((α+z)/(α+z0))^{(N/L)x_w}` where `N=|J|-1`. Decoding and dividing by `N/L` recovers `x_w mod L`; combine with small-prime components by CRT to get order/least solution or nonmembership.

**Lean/experiments scope.** Lean proves existence of one finite deterministic single-tape machine with a polynomial bound on transitions for every input (including malformed rejection); a separate priced proof fixes `k = 2^{2^{1139}}` in `(N+2)^k` for that machine, an astronomically weak numerical bound. The multitape `O~(n^14)`/`O~(n^9)` and refined `n^{9.6618}`/`O~(n^8.486)` bounds are mathematical arguments, not fully formalized. Reference Python tests cover small/reduced parameters: `n=21` (q=128,d=3,L=7^2·337), `n=40,56,64,128,256`; at `n=31` the reduced standard construction already reports 8,796,090,932,078 columns, so full construction is skipped. Paired `n=128/256` grid experiments use matrices around 8,676×8,301 / 8,760×8,361 and took ~160 s / ~1.77 GiB for the paired experiment, not a general runtime bound.

### 1.5 Side-by-side comparison

| Feature | A: ECDLP `L[1/2,sqrt12]` | B: `F_q^*` `L[1/2,2sqrt6]` | C: `F_{2^n}^*` polynomial |
|---|---|---|---|
| Group | `E(F_q)` (arbitrary finite field) | `F_q^*` | `F_{2^n}^*` |
| Time claim | `L_q[1/2,sqrt12]`, deterministic worst-case | `L_q[1/2,2sqrt6]`, deterministic worst-case | `O~(n^14)` basic; `n^{9.6618+o(1)}` refined |
| Space | `D*Y^2` bits, `D*=2^{O(sqrt b)}` | `poly(log q)` bits | `O~(n^9)` basic; `O~(n^8.486)` refined |
| Core support object | Elliptic-net / regularized quotient telescoping weight `Omega(v)` | Prefix count of `g^i=h` via lifted geometric sum in characteristic `q` | Common-unit ratio logs of linear factors in `J=F_{q^d}` |
| Curve role | Target curve; nets on its points | None (pure finite-field arithmetic) | Auxiliary ordinary curve + Frobenius translation + quotient by `Q` |
| Analytic/algebraic engine | Tate/theta deformation, rational shell weights, interval Gaussian sums | Digit-box Fourier, shared lattice enumeration, cube-face moments | Trace interpolation, plane sections of elliptic quartic, 2x2 minors mod `L^2`, composite-ring elimination |
| Needs factorization/order? | No order supplied; point counting + 2/p-primary blocks; residual odd block | No factorization of `q-1` | No factorization/order/generator |
| Lean scope | Thm 1.1 existential for **different** algorithm; Thm 1.2 explicit `sqrt12` not end-to-end formalized | Correctness + weighted operation bound + finite storage; bit time/space by hand | Polynomial single-tape existence (huge priced exponent); explicit `n^14/n^9` hand-derived |
| Experiments | Seven small checks; no full implementation | Tiny fields q=4..9; q≤23 benchmarks; long 1D/2D sums; no full default long-axis solve | Reduced n=21..256 reference checks; full n=31 table ~8.8e12 columns not run |
| Provenance | Primarily AI-generated; no human review | Primarily AI-generated; no human review | Primarily AI-generated; no human review |

### 1.6 Likely program relationships (inferred where marked)

- **C was likely the initial elliptic/algebraic breakthrough** (inferred from the papers and Sec.287, not from the first X post): use an auxiliary elliptic curve and Frobenius translation to manufacture a linear-factor ratio table; interpolation decodes logs up to a common unit; incidence rigidity certifies the table; adaptive pivots reduce elimination cost. This only works in characteristic two because the trace-conditioned interpolation and `(1+βz)^x` / `z^s` structure exploit `F_{2^n}`/small even-characteristic fields.
- **B is the general finite-field `F_q^*` branch:** drop the curve/ratio table entirely; count exponent prefixes directly via a lifted geometric sum, then evaluate digit-box bilinear sums by Gaussian/lattice methods in polynomial space. Likely relationship to C: the common-unit/table idea is not needed when direct multiplicative characters are available; B trades table construction for an `L[1/2,2sqrt6]` analytic sum.
- **A adapts B-style Gaussian counting to the elliptic group:** `E(F_q)` has no multiplicative geometric sum `sum_j (g^i/h)^j` with a linear exponent on the point group. A replaces the character indicator with the exact-support elliptic-net weight `Omega`, then pays for a Tate/theta formal deformation, interpolation nodes, and scalar conversion to Gaussian sums. This is why A retains the same analytic style as B but has a larger constant (`sqrt12` vs `2sqrt6`) and `D*Y^2` space rather than poly-space.
- **No claim of direct derivation** from the first post: the sentence about the key innovation behind result #3 inspiring #1 and #2 is **not** in the first post as read; any stronger lineage statement needs the full thread or author confirmation.

---

## 2. Shared techniques and cross-pollination

### 2.1 Technique matrix

| Technique | A | B | C | Shared/cross-paper note |
|---|:---:|:---:|:---:|---|
| Elliptic nets / exact-support weights / regularized quotients | **Core** | No | No | A-only; C uses elliptic curves but for ratio tables, not nets. Per-candidate net zero-test is already Semaev/sign-cover equivalent (Idea 3). |
| Interpolation / digit / prefix decoding | Digit spheres, prefix/digit self-reduction, polynomial interpolation in deformation parameter | Prefix count + bisection, radix digit boxes, CRT rounding | Two-round polynomial interpolation with unknown multiplier, base-`q` digits, small-prime CRT | Both A and B isolate a scalar by digits/prefixes; C decodes digits of the log up to a unit. Different algebraic objects (`t`-polynomial vs exponent prefix vs function values). |
| Lattice Gaussian sums / Poisson / face moments | Common Tate/theta deformation → quadratic phases; joint interval evaluator; Appendix A lattice Gaussian | Continuous Gaussian interval decomposition; two Poisson transforms; one enumeration tree; cube-face moments; deferred scalar | No | Strongest direct overlap: A and B share Gaussian/Fourier/CRT architecture. B has explicit face recursion and polynomial-space streaming; A has deformation/interpolation overhead. |
| Common-unit `κ` / ratio generation | No | No | **Core**: unknown `κ` cancels in `x_g X = x_h mod L`; ratio table of linear factors | Unique to C. Group-generic at the level of congruence cancellation, but table construction is characteristic-two/elliptic-presentation specific. |
| Incidence / minors / linear system over `Z/L` | Net determinants, rational weight linear algebra | Linear algebra over `Q[X]/...` for shell weights, CRT | **Core**: plane sections, 2x2 minors, precision `L^2`, primitive free line, composite-ring elimination | Only C builds a logarithmic relation matrix over unfactored composite `Z/L`; A's determinants are net identities, not incidence rows. |
| Adaptive pivots / unit splits | No (fixed sphere/center schedule) | No (precomputed prime/block schedule) | **Core**: growing pivot matrix, keep inverse, at most three grids to locate failed row, nonunit splits, precision changes | Reusable only as linear-algebra/certification machinery; not a source of ratio tables. |
| Ring lifting / denominator avoidance | Lift to `Z/p^{e+1}`, interpolate before dividing by `p^e` | Lift to `R=(Z/qZ)[Y]/(F)`, section `û=V^q`; exact count mod `q`; signed CRT | Work in `Z/L` with lifts mod `L^2`; common-unit table over composite ring | All three exploit ring lifting, but for different purposes; suggests a general "lift before dividing" toolkit, limited asymptotically. |

### 2.2 Can B's Gaussian/polynomial-space methods reduce A's ECDLP space or constant?

**Space.** B's polynomial-space package consists of: (i) streaming one block/prime/box at a time; (ii) LLL short multiplier and signed CRT without forming the full modulus/product; (iii) deferred scalar evaluation via unscaled moments and binary splitting; (iv) cube-face recursion without storing all faces; (v) two-layer order scheduling. Porting these can plausibly reduce A's local evaluator workspace and the numerical/precision constants in A's Section 8–9 and Appendix A. It is **not** by itself a route to `poly(b)` total space for A: A's space `D*Y^2` is dominated by dense formal theta/interpolant arrays of length `K ~ Y^2 D*` (and interpolation nodes `N ~ Y^2 D*`), not just the Gaussian leaf tables. Streaming those arrays would require online/transposed power-series or block-Wiedemann-type algorithms that neither paper provides. This is a bounded constant/space hill-climb (R2), not a leading-exponent breakthrough.

**Constant.** B's smaller leading constant `2sqrt6` comes from its **prefix-count formulation**: `R0 ~ B^2`, total `R0^2 X^{3d}` (roughly `B^4` frequency/box work) versus A's `Y^6 n_p^{d/2}` (`Y^2` interpolation nodes × `Y^4` frequency/period calls × interval work). The per-frequency interval work in B is actually larger (`X^{3d}` vs A's approximately `b^{d/2}`), but B has fewer frequency rounds. B's evaluator alone, inserted into A, keeps A's `Y^2` node factor and `Y^4` period product, so it does not change A's leading `max{10/α,6/α+α/2}` unless it eliminates one of those factors or removes the `log b` penalty in the interval evaluation. B's direct lifted sum cannot simply replace A's net-weight sum: `E(F_q)` has no multiplicative character orthogonality/geometric series with linear exponent in the scalar; A's net/theta construction is precisely the extra structure needed to manufacture a quadratic-phase representation. This is the main structural gap between `sqrt12` and `2sqrt6`.

**What would actually move A's leading constant.** If the `Y^2` node factor were eliminated or reduced to `Y^0` (direct/transposed evaluation), local exponent becomes `Y^4 n_p^{d/2}` → leading `sqrt8 ≈ 2.828` (if node factor removed; each power of `Y` cut from the `Y^6` product lowers the leading constant). If the combined node×frequency factor is reduced from `Y^6` to `Y^2` (two powers of `Y` saved), the leading constant becomes `2`. If the interval factor lost its `(log b)^d` / `b^{d/2}` scaling and became `2^{O(d)}` (a replacement for Theorem 9.1, not supplied by B), then `d` could grow toward `a ~ sqrt b`, making leading terms `exp(O(sqrt b)) = L[1/2, o(1)]` with proper constants—but that is much more speculative and not achieved by either paper. At 256 bits even `sqrt8` leaves the structural bound array-dominated near `2^160` before `D*`, still far above rho; both the node/frequency reduction and array/`D*` compression would be needed for practical relevance.

### 2.3 Can C's common-unit/incidence/adaptive-pivot machinery transfer to ECDLP or binary-field ECDLP?

**To prime-field ECDLP.**
- The common-unit congruence is group-generic: in any cyclic group, if one can obtain `b_z = κ log_γ B_z` for enough known elements `B_z` (same unit `κ`), the unit cancels in a linear congruence for `x`. The hard part is not the congruence; it is **constructing** the table `b_z` and proving it is the true log table up to a unit. C constructs it from linear factors `(α+z)/(α+z0)` on an auxiliary ordinary binary curve with a `q`-power Frobenius translating a point by an order-`d` point, then uses trace-conditioned interpolation and plane-section incidence.
- For an ordinary prime-field curve `E/F_p`, Frobenius fixes every rational point, so there is no rational translation `πP = P + Q` with `Q` a nonzero rational order-`d` point analogous to C. One could look for `P` over an extension with `πP-P = Q` and degree `d ~ 2b`, but constructing the required `α=x(P)`, trace-conditioned values, and linear-factor ratio table over `F_{p^d}` is a different and unproved project; prime-field polynomial interpolation lacks the characteristic-two `z^s`/trace structure used for the two-round decoder. The 2x2-minor incidence proof relies on a precision-`L^2` pairing specific to the plane-section system; generic elliptic-curve addition/relation rows do not supply this norm.
- Adaptive pivots and composite-ring elimination are generic linear-algebra tools. They could at best reduce constants/lower-order costs in an index-calculus relation matrix; they do not provide the missing table generator or decomposition oracle. For prime-order ECDLP, dense linear algebra on `B = n^{1/6}` unknowns already costs `B^3 = n^{1/2}` (or requires sparse/Wiedemann-style `B^2 = n^{1/3}` solvers), so adaptive pivot updates alone cannot create `n^(1/3)`.
- Bounded falsifiable test (R4): demand an explicit target-dependent row generator whose projected solution module is one-dimensional with nonzero base projection; test against projected-rank identity `dim = 2 - rank A + rank A_rest` and coverage controls. Absent a generator, close the transfer as negative. This overlaps Z07/Z08/Z17/Z22/Z23/Z24 and Codex9 Section B; the bounded test is designed to avoid another broad incidence survey.

**To binary-field ECDLP `E(F_{2^n})`.**
- C solves DLP in the **ambient multiplicative group** `F_{2^n}^*` (and its extension `J^*`), not in `E(F_{2^n})`. The target point group is generally not isomorphic to `F_{2^n}^*`; C's auxiliary curve and its linear factors live in `J^*`, and no efficient homomorphism from a generic `E(F_{2^n})` into `J^*` is known. Thus C does **not** directly solve generic binary-field ECDLP.
- The genuine transfer is through pairings: if `E(F_{2^n})` has a prime-order subgroup `r` with small/polynomial embedding degree `k` such that `r | 2^{nk}-1`, then MOV/FR/Tate pairing maps `E[r]` into `F_{2^{nk}}^*`. C then solves the resulting finite-field DLP in polynomial time in `nk`. For supersingular binary curves, `k` is tiny (e.g. `E: y^2+y=x^3` over `F_{2^n}`, `n` odd, has `#E=2^n+1`, so odd-order subgroup embeds in `F_{2^{2n}}^*`, `k=2`); for pairing-friendly binary curves with `k = poly(n)`, C gives polynomial-time ECDLP. For ordinary binary curves with large embedding degree (the generic cryptographic case), no such reduction is known.
- B similarly converts any small-embedding-degree curve over any `F_q` into a finite-field `L[1/2]` DLP, not polynomial time. See R5 for the corollary and caveats.
- Could C combine with Weil descent on composite `n` to attack generic binary ECDLP? Not directly: Weil descent maps to a Jacobian over a subfield, not to `F_{2^{nk}}^*`; any further pairing/cover step needs small embedding degree again. R6 tests whether there is any explicit reduction beyond pairings; absent one, treat generic binary ECDLP as unaffected.

**Purely finite-field consequence.** If C's polynomial-time theorem is correct, it breaks all asymptotic DLP-based constructions in `F_{2^n}^*` (binary-field Diffie-Hellman, etc.) in polynomial time, and B weakens all `F_q^*` DLP in `L[1/2,2sqrt6]`. At deployed sizes the constants are still enormous (`n^14` at `n=256` is `~2^112` field operations before constants/space; `n=31` reference table is already `~8.8e12` columns), so there is no practical cryptanalytic consequence at standard parameters.

### 2.4 Can A's elliptic-net weights accelerate B or C, or produce `n^(1/3)`?

**B.** No plausible acceleration. B already has a direct count of `g^i=h` using the multiplicative group, with lower leading constant and polynomial space. Adding elliptic nets would introduce an auxiliary curve, rank-`s` determinants/regularized quotients, theta deformation, and `D*` overhead; it would replace a cheap character indicator by a strictly more expensive algebraic weight. A's nets are what one needs when the group does **not** have a linear multiplicative character sum; imposing them on `F_q^*` is pure overhead.

**C.** No direct acceleration. C needs logarithmic ratios of field elements built from linear factors; it obtains them via plane-section incidence and interpolation, not via point-sum zero tests. Elliptic nets test whether a sum of curve points is `O`; using them to verify point relations in C's auxiliary curve would be at best a slower alternative to direct elliptic-curve addition or plane-section algebra. They do not replace the 2x2-minor rigidity argument, the common-unit table, or adaptive elimination.

**Producing `n^(1/3)` for ordinary prime-field ECDLP.** No. The net zero law `W_v=0 <=> sum [v_j]R_j=O` is the classical Stange net property; on the point cover its all-ones numerator is the sign-cover determinant whose norm restores the Semaev polynomial (Idea 3 audit: `Norm(N3)=V3^2 S3`, `Norm(N4)=V4^4 S4`, saturated net systems equal/worse than direct Semaev in sparse F4). For a single candidate six-sum tuple, a rank-7 net determinant is `O(1)`-sized, but it does not locate the tuple: relation search still faces `B^3 = n^{1/2}` MITM/6SUM or worse; aggregating a net weight over an arbitrary factor base would require dimension/rank `Omega(B)` or full Fourier support `Omega(n)`, losing `n^(1/3)`. A's theta/Gaussian aggregation works only for scalar multiples of a fixed small set of columns (dimension `O(sqrt b)`), not arbitrary factor-base membership. The existing `PAPER_NET_WEIGHT_IDEAS.md` and `PAPER_THETA_GAUSSIAN_IDEAS.md` give the detailed negative overlap.

### 2.5 Special-family pairing corollary (positive but narrow)

Let `E/F_q` have a prime-order subgroup of order `r`, and let `k` be an embedding degree with `r | q^k-1` and an efficiently computable pairing/distortion map giving `E[r] -> F_{q^k}^*`.

- **Using B:** `F_{q^k}^*` DLP costs `L_{q^k}[1/2, 2sqrt6] = exp((2sqrt6+o(1)) sqrt(k log q · log(k log q)))`. For constant `k`, this is `L_q[1/2, 2sqrt6 sqrt(k)]` and hence asymptotically subexponential for all such small-embedding-degree curves, over any finite field (including pairing-friendly prime-field curves).
- **Using C when `q=2^n`:** `F_{2^{nk}}^*` DLP is polynomial in `nk`; if `k = poly(n)`, total ECDLP information-theoretically reduces to polynomial-time operations once the pairing and point count are known. Supersingular binary curves (e.g. `k=2` family above) and pairing-friendly binary curves are the main targets. This is polynomial-time **for those special curves**, not generic binary ECDLP.
- **Not affected:** generic prime-field curves (`P-256`, `secp256k1`, `Curve25519`, etc.) and prime-degree ordinary binary curves with large embedding degree; for these the pairing route is unavailable and the generic `sqrt r` barrier is untouched. Whether `C`'s constants are practical at 256-bit binary fields is a separate issue: `(2n)^14` is already huge, so this is an asymptotic corollary, not a practical break.

---

## 3. Ranked concrete research / hill-climb ideas

Summary ranking (payoff = potential to improve A/B/C or project goal; risk = chance of negative result):

| Rank | Idea | Payoff | Risk | Overlap with existing tracks |
|---:|---|---|---|---|
| 1 | R1: Remove/reduce A's `Y^2` node or `Y^4` frequency factor | Highest: `sqrt12 -> sqrt8` or `2` if successful | Very high | Z05/Z19/B02, Z03/Z04/Z09 partially, Codex9 A |
| 2 | R2: Port B's polynomial-space/deferred-moment/LLL-block/streaming machinery into A | Medium: space/constants, not leading constant | Medium-high | Z03/Z04/Z09/Z18, Codex9, B03 |
| 3 | R3: Proof-carrying exact parameter/ceiling/exponent optimization | Medium at finite sizes; paper hill-climb | Low-medium | Z05, Codex9 A.1/A.2, B02/B03 |
| 4 | R4: Bounded common-unit/incidence/adaptive-pivot transfer test | Low for prime ECDLP; possible negative theorem | Low (bounded toy) | Z07/Z08/Z17/Z22/Z23/Z24, Codex9 B |
| 5 | R5: Special-family ECDLP corollary via B/C + pairings | Positive for special curves; no generic impact | Low technically, high scope discipline | New; relates to B/C, Z07/Z09 |
| 6 | R6: Binary ECDLP direct-transfer/descent obstruction test | Clarifies C's non-impact on generic binary ECDLP | Medium | Z08, R5 adjacent |
| 7 | R7: Independent Lean/spec and experiment audit of B/C (and A's `sqrt12`) | High evidentiary value; no algorithm speedup | Low | Z06/Z07/Z09/Z13, B03, R01/R02 |

### R1. Node/frequency-factor compression in A (the only direct `sqrt12` lever)

**Hypothesis.** A's dominant local term is

```
Y^2 (interpolation nodes) × Y^4 (frequency/period tuples per node) × n_p^{d/2} (joint interval evaluation).
```

At least one of the `Y^2` node factor or `Y^4` tuple factor can be reduced without changing the net/theta identity, e.g.:

- **R1a (transposed/direct scalar evaluation):** push the Lagrange interpolation weight for the single needed scalar (the evaluation at `S=1` after substituting `t(S)`) inside the sum over digit vectors, or compute the required linear functional of the degree-`N` node polynomial directly, avoiding `N ~ Y^2` independent node evaluations. A B-style "one scalar evaluation per auxiliary prime" analogue for A's net-sum nodes. If `Y^2` nodes are eliminated, local cost becomes `Y^4 n_p^{d/2}` and the leading coefficient of `X_b` becomes `2sqrt2 ≈ 2.828` (at `alpha=sqrt8`), assuming `Y^10` remains subdominant.
- **R1b (period/product reduction):** reduce the period product `Y^4` of the low Lemma 6.1 tables or deduplicate frequency tuples across nodes. Current `Y^6 = Y^2` (nodes) `× Y^4` (tuples). Reducing frequency `Y^4 -> Y^2` gives combined `Y^4`, same `2sqrt2`; reducing nodes to `Y^0` also gives `Y^4`. Saving two powers of `Y` in total (combined factor `Y^2`, e.g. nodes `Y^0` and tuples `Y^2` with polynomial extra work) gives leading `2.0`.
- **R1c (stronger, not supplied by B):** replace the `(log L)^d` interval evaluation factor by `2^{O(d)}`; then at fixed structural `d` the leading constant could drop toward `L[1/2,o(1)]` as `d` approaches `sqrt b`. This is the real asymptotic dream behind `PAPER_OVERALL_EXTRACTION_IDEAS` Lead L1, but it requires a new interval-sum theorem, not a port from B.

**Why plausible.** A's Section 7 introduces `N` nodes because rational weights have a common denominator and the text constructs a degree-`<N` polynomial in `t`; only its low `K` coefficients (or one subsequent functional) are needed. Transposed multipoint evaluation usually reduces time by `N` only when the linear functional is known and evaluation points can be pushed into the oracle. B achieves `R0^2` total frequency work without an extra interpolation-node factor. The high-level structure of A and B is similar enough that a transposed/direct variant is worth a finite test.

**Smallest falsifiable test/theorem.**

1. Build a tiny exact formal instance of A's Section 7: small radix `B=5`, `d=2`, truncation degree `K` and node count `N` in the hundreds, rational weights/denominators with characteristic `p=3` or `5`, and a quadratic-phase node oracle that returns exact values at `lambda`. Implement standard `N`-node Lagrange interpolation, then test:
   - (a) pushing the Lagrange functional for `S=1` inside the node sum and using orthogonality/character sums to collapse the `lambda`-sum;
   - (b) B-style block/CRT direct evaluation of the integer sum modulo auxiliary primes without node interpolation.
   Count independent node/oracle calls, field/ring operations, and exactness versus direct expansion.
2. Prove either a reduction theorem (e.g. the Lagrange functional is supported on `o(N)` aggregate Gaussian calls with explicit weights) or a lower-bound/counterexample: an explicit family of node polynomials/rational weights where any linear functional recovering the target coefficient from independent black-box node evaluations needs `Omega(N)` calls, or where pushing the sum produces dense non-factorable phases/support. A toy counterexample to exactness under early division or to a proposed sparse weight scheme is an immediate falsification.
3. If a candidate reduction works, derive the new cost formula `T_A' <= D*[Y^10 + Y^4 n_p^{d/2}]` (or better), re-optimize `d`, and re-check the exact rule at 256/384/521/1024/2048 bits, including `K`, `D*`, memory and precision.

**Full cost accounting.**

- Current A: `T_A <= D*(Y^10 + Y^6 n_p^{d/2})`, space `D*Y^2` bits; preprocessing includes Lemma 6.1 weights of length `H_h = Theta(hB^2)` and dense theta/interpolant arrays `K ~ Y^2 D*`; per node `D*Y^4` frequency calls, each `D*n_p^{d/2}` interval work; hidden `D*` contains `2^{O(sqrt b)}` branch/slope/center counts and precision factors.
- If R1a/R1b succeeds at `alpha=sqrt8`: `T_A' <= D*[Y^10 + Y^4 n_p^{d/2}]`, leading `sqrt8 X_b`; at 256 bits (using `d≈16`, `Y≈2^16`, `log2 n_p≈8`) the structural local term becomes about `4*16 + 16*(8/2) = 128` bits, while the array term `Y^10 ≈ 2^160` then dominates; even before `D*`, this is still above rho `2^128` and far above `2^85.3`. If the combined factor is reduced to `Y^2`, the local term is about `2*16 + 64 = 96` bits, still array-dominated at `2^160`. Practical 256-bit gain requires also cutting array/`D*` constants.
- Test cost: small Python/FLINT/Sage toy `<= 10^4` node calls, seconds–minutes; symbolic proof check optional Lean. No large parameter sweep until a proof/toy reduction passes.
- **Stopping rule:** stop negative if toy/proof shows the target functional cannot be evaluated with fewer than `Theta(N)` independent node calls, or if pushing the node sum leaves a dense `Omega(N)`/`Omega(Y^4)` phase family; stop claiming practical 256-bit relevance if the post-reduction structural bound (before `D*`) still exceeds `2^128` at 256 bits; do not extrapolate `sqrt8` as a practical attack.

**Overlap.** Directly extends `PAPER_OVERALL_EXTRACTION_IDEAS` L1, `PAPER_THETA_GAUSSIAN_IDEAS` T6–T9, task board Z05/Z19/B02, and Codex9 A.1–A.3. It is **not** a rerun of the closed arbitrary-factor-base Fourier/6SUM probes because it works inside A's structured scalar-digit representation, not arbitrary factor-base membership.

### R2. Port B's polynomial-space/deferred-moment/streaming machinery into A

**Hypothesis.** A's Gaussian/CRT/interpolation pipeline can be re-engineered using B's polynomial-space techniques—deferred scalar evaluation via unscaled moments and binary splitting, cube-face moment recursion, shared lattice enumeration, LLL-block short multipliers, and streamed block CRT—to reduce A's local workspace, peak memory, precision blow-up, and constant factors (possibly lowering `D*`/polynomial prefactors). Expected: `T_A` leading constant unchanged (`sqrt12` remains), but measurable constants and space improve; local face memory can become polynomial in `b` while `K`-length theta/interpolant arrays still force `D*Y^2` total unless online power-series methods are added.

**Why plausible.** Both A and B evaluate sums of the form `sum_z e^{-π||...||^2} e(Q(z)) prod_i 1_{I_i}(p_i(z))` to exact integer precision via auxiliary primes/CRT and Gaussian damping. B's experiments demonstrate exact face-moment recurrences and a ~11× peak-memory reduction in a 9,215-degree cell; B states `(log q)^{O(1)}` working bits. A's Appendix A lattice Gaussian routine already uses `2^{O(s)}` space; B's method may lower the constant or avoid storing intermediate face tables, and B's block-LLL CRT is directly aligned with A's Section 8 integer reconstruction and Section 7 late division.

**Smallest falsifiable test/theorem.**

1. Implement a small standalone A-style quadratic-phase interval sum (dimensions `d=1,2,3`, interval lengths `2^8..2^16`, precision 32/64 bits) with (i) A's dyadic-scale/Laplace evaluator and (ii) B's continuous Gaussian convolution + Poisson + cube-face moment recurrence with deferred scalar; compare exact rounded values, operation counts, precision bits, peak memory.
2. Port B's block-LLL/short-multiplier reconstruction to a synthetic A-style integer count modulo `q` (q=4..23 prefix counts), with rational weights denominators divisible by `p=3,5`; verify exactness and compare modulus bit lengths/rescans to A's Section 8 method.
3. Prove transfer lemmas for the reusable parts: face-moment recurrence for A's quadratic phase; denominator/clearing bound for A's rational weights; streamed CRT for A's auxiliary primes. Identify what cannot transfer (dense `K~Y^2` theta arrays, interpolation node values, net/theta deformation).
4. Derive a revised cost: `T_A <= D*[Y^10 + lambda Y^6 n_p^{d/2}]` with explicit `lambda`/memory improvements; report whether `D*` constant floor changes.

**Full cost accounting.** Current A: `T_A <= D*(Y^10+Y^6 n_p^{d/2})`, space `D*Y^2` bits; tables `H_h=Theta(hB^2)` entries; nodes `N~Y^2D*`, frequencies `Y^4` per node, interval work `n_p^{d/2}` per tuple. B's alternative costs `T_B <= poly(n)(R0^3+R0^2 2^{O(d)}X^{3d})`, space `poly(n)`. Port target: local-face workspace `poly(b,D,log L)` plus stored `K`-arrays; total time same leading `sqrt12` unless combined with R1; `D*` hidden constants must be reported explicitly. Toy costs: small Python/FLINT run minutes; no large Lean formalization unless transfer theorem is positive. If a full A implementation is attempted, charge all `K`-array operations `K^4`, `NK`, `N^3` and memory, not just local Gaussian calls.

**Stopping rule.** Stop negative for leading-constant improvement if the port only changes constants; stop the port itself if it cannot preserve A's late-division/rational-weight correctness, if exact toy values disagree, or if precision/operation counts exceed A's current evaluator by more than a small constant; do not revive full engineering of A (`PAPER_PRACTICAL_ENGINEERING` recommends closing full implementation absent new mathematics).

**Overlap.** Z03/Z04/Z09 (Theta/Gaussian evaluator, polynomial-space Gaussian DLP) and Z18 (short multiplier/lift), Codex9, B03. Complements R1; B's evaluator does not by itself eliminate A's node/frequency factors.

### R3. Proof-carrying exact cost optimization (ceiling cliff, one-polynomial-per-pair, per-exponent pricing)

**Hypothesis.** The printed exact bound for A can be lowered at cryptographic/finite sizes, and the cost model can be made cleaner, by a combination of:

1. optimizing integer parameters `(a,d,g,e,B,Y,A_rad)` under the paper's constraints instead of rounding each parameter independently;
2. removing the radix rounding cliff (the `ceil(b/(2a))` / `A_rad` ceiling can add ~20 bits at 256 bits relative to the continuous leading term);
3. using Codex9's "remove one polynomial per shifted pair" and pricing each exponent term separately rather than using coarse `D*` bookkeeping;
4. optimizing the single-tape/array schedule (`Y^10` vs local `Y^6 n_p^{d/2}`) rather than only the leading asymptotic `alpha=sqrt12`.

Expected: the exact bound at 256 bits improves from ~176 bits toward the leading ~157–160 bit scale; at 521 bits it may cross below rho in the printed table; leading asymptotic `sqrt12` remains unchanged. This is intended to reconcile/audit the claimed 16k-bit hill-climb chart (Papers01–07) once located.

**Why plausible.** `PAPER_PRACTICAL_ENGINEERING` documents a 19.2-bit ceiling penalty at 256 bits and a 23.8-bit penalty at 521 bits; the exact rule uses `a=ceil(sqrt b)`, `d=ceil(sqrt(12b/log b))`, `g=ceil(a/d)`, and an even ceiling on `A_rad`. Codex9 A.1 notes an algebraic saving of one polynomial per shifted pair and A.2 notes the radix cliff. The paper's own formula optimizes only the displayed leading bound, not exact integer ceilings or per-exponent constants.

**Smallest falsifiable test/theorem.**

1. Exhaustively search all integer parameters satisfying the paper's inequalities for `b in {128,256,384,521,1024,2048,4096,16384}` (plus 256-bit secp256k1 convention `n_p=259`); compute exact `log2` bound for `Y^10` and `Y^6 n_p^{d/2}` and all explicitly listed `D*` contributors (`2^s`, `(2g+4)^d`, sphere centers, digit recovery, `K^4/Y^8`, `N^3`). Produce a table current vs optimized.
2. Formalize any changed step (e.g. one-polynomial-per-pair, alternative parameter schedule) as a short theorem/inequality checked by exact rational arithmetic or Lean; test small `B,d` exact polynomial degrees/nets to ensure the identity still holds.
3. Check whether the optimized 256/384/521-bit bounds beat rho (`b/2`) or our cube-root target (`b/3`), and compare the exact schedule's predicted cost curve to the chart `2^32042 -> ... -> 2^5473` at 16,384 bits if Papers01–07 become available.
4. Report an explicit lower bound on `D*` from the paper's printed counts (e.g. `K`/`N` floors) alongside the optimized leading numbers, so the table is not mistaken for a practical estimate.

**Full cost accounting.** Search cost trivial (polynomial in number of integer grid points; seconds in Python). Proof/Lean check small. Current exact baseline: A leading `156.8/198.9/237.5` bits, exact printed `176/218.7/261.3` bits at `b=256/384/521` before `D*`, vs rho `128/192/260.5`, cube-root `85.3/128/173.7`; explicit `D*` unfolding at 256 bits is `2^{272}` in one optimistic model, total `>2^{400}`. Optimized schedule must report both "structural upper bound excluding `D*`" and "with explicit `D*` floor"; any `Y^10`/local change must keep all setup, table construction, precision, memory, verification and fallback rho costs charged. No practical attack claim unless total charged bits `< b/3` or `< rho`; neither is expected at 256 bits.

**Stopping rule.** Stop and record a negative if optimization yields `< 1` bit improvement at 256/384/521 bits, or if every improvement requires an unproved analytic bound. Stop practical-relevance claims if even the optimized structural bound (before `D*`) at 256 bits remains `> 128` bits. If the 16k chart is found and is heuristic/only re-estimation, close it as non-proof.

**Overlap.** Z05, Z06, B02/B03, Codex9 A.1/A.2/A.3, R01/R02. It is paper hill-climb, not a new ECDLP mechanism.

### R4. Bounded common-unit / incidence / adaptive-pivot transfer test

**Hypothesis.** At least one of C's algebraic mechanisms transfers to prime-field ECDLP or composite-modulus relation collection:

- **R4a (common-unit/table):** there is an explicit target-dependent row generator producing homogeneous equations over `Z/L` whose projected solution module on the base/target coordinates is a free line of rank 1 with primitive nonzero base projection, analogous to C's ratio-log table.
- **R4b (incidence/minors):** 2x2-minor vanishing/precision-`L^2` pairing can certify point-decomposition solution spaces or construct a compact relation certificate without full Gröbner/elimination.
- **R4c (adaptive pivots):** reusing growing pivot inverses and splitting at nonunit pivots reduces total bit cost or memory of composite-modulus relation linear algebra.
- **R4d (prime-field analog of cyclic isogeny/Frobenius translation):** an ordinary prime-field curve can supply a degree-`d ~ 2b` point `P` with `πP-P=Q` and an explicit ratio-log table; this is the most aggressive sub-hypothesis and likely false in the needed form.

**Why plausible.** Common-unit cancellation is group-generic once a table exists; R4a's linear-algebra condition is precisely how C proves its table is usable. Adaptive pivot maintenance is a general composite-ring optimization; R4c could matter if index-calculus relation matrices have nonunit pivots mod unfactored orders. R4d is motivated by C's use of Frobenius; testing it prevents hand-waving "transfer the binary trick" claims.

**Smallest falsifiable test/theorem.**

1. **Projected-rank criterion (from Codex9 Section B):** for a relation matrix `A` over a field and selected coordinates `P,Q`, the kernel projection dimension is `2 - rank A + rank A_rest` (subtract kernel with both coordinates zero). Demand dimension 1 and nonzero base projection. Construct toy matrices from:
   - planted true log vectors/planted labels (positive control);
   - progression base `P_i=[i]G` (coverage collapses because only `O(F)` distinct six-sums);
   - random/factor-base columns and candidate row families (Frobenius orbit functions, `α=x(P)`-style linear factors, Miller functions, trace functions, plane-section rows).
2. **Explicit row generator requirement:** for any positive rank test, produce rows using only public `E/F_p` data in polynomial/target-query time and state exact coverage/probability. A rank computation from planted true logs or a full `L[1/2]` Zhang solve followed by decomposition is circular and rejected.
3. **R4c toy:** on small composite moduli `L=pq` or `p^e`, compare bit operations/peak memory of adaptive pivot inverse updates vs recomputing elimination on random sparse/dense matrices with deliberate nonunit pivots; extend to relation-matrix sizes up to ~10^3 over small moduli. Demand a growing asymptotic gain, not constants.
4. **R4d:** on toy prime-field curves, search/construct `E/F_p`, extension degree `d`, point `P` with `πP-P=Q` of order `d`; measure field degree, trace-conditioned interpolation failure, and table-generation cost. If no such construction yields a ratio table with linear-size rows, stop.

**Full cost accounting.** Toy stage: matrices `<= 1000`, primes `<= 32` bits, seconds–minutes; positive control exact. For any claimed ECDLP transfer: charge curve search, point counting, extension-field arithmetic in `F_{p^d}` (degree `d ~ 2b`), row generation count, table size, interpolation/decoding, elimination (dense vs sparse/Wiedemann), verification, and memory. C's own table costs `O~(n^14)` time/`O~(n^9)` space in the binary ambient field; any prime analog cannot be cheaper without a new theorem. For index calculus, baseline relation LA over `B=n^{1/6}` unknowns: sparse `O(B^2)=n^{1/3}` desired; dense `B^3=n^{1/2}` already loses; adaptive pivots alone only alter constants. If only a projected-rank toy passes with no row generator, cost is bounded and negative.

**Stopping rule.** Stop negative if no explicit target-dependent row generator exists, if projected dimension/coverage/primitivity fails on controls, if adaptive pivots show no asymptotic gain, or if R4d requires superpolynomial extension degree/table cost. Do not launch another broad incidence survey (matches Codex9 Section B and `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA`). Record any obstruction theorem/toy counterexample.

**Overlap.** Z07/Z08/Z17/Z22/Z23/Z24; Codex9 Section B; `PAPER_PRACTICAL_ENGINEERING` says C's table method does not transfer to prime fields without new structure. R4 is the bounded falsification, not a duplicate of prior generic incidence experiments.

### R5. Special-family ECDLP corollary via B/C + pairings

**Hypothesis/theorem.** For an elliptic curve `E/F_q` and prime-order subgroup `r`, if there is an efficiently computable pairing/distortion map embedding `E[r]` into `F_{q^k}^*` (embedding degree `k`), then:

- B gives a deterministic `L_{q^k}[1/2,2sqrt6]` ECDLP algorithm (plus point counting/pairing);
- C, when `q=2^n`, gives deterministic polynomial-time ECDLP in `nk` if `k = poly(n)` (or constant), because `F_{2^{nk}}^*` DLP is polynomial in `nk`.

In particular, B gives `L_q[1/2, 2sqrt6 sqrt(k) + o(1)]` for constant `k`; C yields polynomial-time ECDLP for supersingular binary curves and pairing-friendly binary curves with polynomial embedding degree. **No generic curve is covered.**

**Why plausible.** This is the standard MOV/FR/Tate pairing reduction combined with the new finite-field DLP theorems. The binary paper's own proof uses the multiplicative group `J^* = F_{q^d}^*`; the target ECDLP `E(F_q)` can be mapped into a multiplicative extension exactly when its embedding degree is small. The explicit family `E: y^2+y=x^3` over `F_{2^n}`, `n` odd, has `#E(F_{2^n}) = 2^n+1` and embedding degree 2 for its odd-order subgroup, giving a concrete test case.

**Smallest falsifiable test/theorem.**

1. Write the precise reduction theorem with all hypotheses: `r` prime/known order, `r | q^k-1`, nondegenerate pairing, distortion map (for supersingular), handling `r | q-1` exceptional/embedding degree 1, and point-counting cost. Check characteristic-2 and small-`r` edge cases.
2. Toy experiment: for `E: y^2+y=x^3` over `F_{2^n}` with odd `n = 5,7,9,11` and for a small pairing-friendly ordinary binary curve, compute `#E`, embedding degree `k`, implement the pairing map into `F_{2^{nk}}^*`, and solve `Q=xP` both directly by rho/BSGS and via the ambient-field DLP reference solver; verify equality and scaling with `n,k`.
3. Check the constants honestly: at `n=256`, `(nk)^14` for `k=2` is `~2^{126}` field operations before constants; this is asymptotic polynomial, not practical. For B over prime fields, constant `k` multiplies the `L[1/2]` exponent by `sqrt(k)` and remains galactic.

**Full cost accounting.** Point counting in `poly(n)` for fixed characteristic (Schoof/SEA; or supplied order if allowed), pairing computation `poly(n,k)` (Miller loop + exponentiation), finite-field DLP:
- C: `O~((nk)^14)` time, `O~((nk)^9)` space basic; refined `(nk)^{9.6618+o(1)}` time/`O~((nk)^{8.486})` space; total deterministic polynomial in `n` iff `k = poly(n)`;
- B: `L_{2^{nk}}[1/2,2sqrt6]`; for constant `k`, exponent `(2sqrt6 sqrt k + o(1)) sqrt(n log n)`, space `poly(nk)`.
All setup, pairings, linear algebra, verification and failure to embed charged. No hidden oracle.

**Stopping rule.** Restrict claims to explicit small/polynomial embedding degree with known pairing/distortion map. Stop if no efficient pairing/distortion map, if `k` is large/superpolynomial, or if curve is ordinary with large embedding degree. Never state that this breaks generic binary/prime-field ECDLP or deployed 256-bit curves.

**Overlap.** New corollary; touches Z07/Z09 and result B/C scopes, not in the exhausted generic index-calculus routes. It is a special-family track, allowed separately by `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA`.

### R6. Binary-field ECDLP direct-transfer / descent obstruction test

**Hypothesis.** Either C's ambient-field polynomial-time DLP plus Weil descent/cover ideas yields an attack on generic `E(F_{2^n})` for composite `n` (or low-degree factors), or—more likely—one can prove an obstruction: C's polynomial-time table is for `F_{2^{nk}}^*`, not `E(F_{2^n})`, and without small embedding degree there is no efficient map from the target curve group to C's auxiliary group.

**Why plausible.** Characteristic-two curves have special Frobenius/Weil-descent structure; index calculus over binary extension fields has a history of cover attacks and subexponential algorithms for composite degrees. Conversely, the binary paper's auxiliary curve is chosen over a small field `F_q` (`q=s^2`, `s=poly(n)`) with a Frobenius translation; a generic target `E/F_{2^n}` is not isogenous to such a small-field model, and C's logs are of linear factors in `J^*`, not points on `E`. Testing the boundary prevents overclaiming a "binary-field ECDLP breakthrough" from C.

**Smallest falsifiable test/theorem.**

1. For small composite `n=6,8,9,10,12` and prime `n` controls, choose binary curves with prime-order subgroups (ordinary and supersingular) and known orders; attempt to instantiate C's ingredients on the target curve/conjugate/Weil restriction: find `α=x(P)` with `πP=P+Q` for `Q` of order `d`, and a linear-factor ratio table that embeds into the target subgroup. Check whether the resulting row system has projected rank/coverage or collapses to a pairing/small-embedding-degree path.
2. Prove an obstruction for generic target curves: if C's table yields a homomorphism from `E(F_{2^n})` to `F_{2^{m}}^*`, then the target has small embedding degree / `r | 2^m-1`; otherwise no such map exists. Check whether Weil descent to a Jacobian over a subfield reduces the problem to C only when the Jacobian has a pairing-friendly/multiplicative factor; exhibit a toy counterexample with large embedding degree where no reduction exists.
3. Audit any proposed cover attack's genus/growth: cover degree, genus, factor-base size, relation search and linear algebra must all be charged; solving an ambient-field DLP on a random extension is not evidence for ECDLP.

**Full cost accounting.** Toy curves `n<=12`: seconds–minutes, exact enumeration/rho/BSGS verification. A claimed composite-`n` attack must charge Weil restriction/Jacobian construction, genus `g`, point counting, relation search complexity in `n`, finite-field DLP calls on `F_{2^{nk}}^*` (via C or B), linear algebra, memory; if `k` grows exponentially or genus grows exponentially, no gain. C's basic `O~((nk)^14)` time/`O~((nk)^9)` space must be included whenever invoked. Baseline generic binary ECDLP rho `~2^{n/2}`.

**Stopping rule.** Stop if every explicit reduction from `E(F_{2^n})` ECDLP to C's table either requires small/polynomial embedding degree (covered by R5) or fails at toy size; do not launch an open-ended Weil-descent/cover search without a concrete reduction. Record negative obstruction/theorem.

**Overlap.** Z08 (binary transfer theorem/toy), Z07/Z17, R4/R5. Distinct from prior generic prime-field exhaustion; bounded binary-field scope.

### R7. Independent Lean/specification and experiment audit of B/C (and A's `sqrt12`)

**Hypothesis.** The published claims have materially different verification scopes that could hide specification/cost gaps. Independent audit can confirm what is actually proved, find defects, and establish a trustworthy basis for R5/R6 and any citation.

**Why plausible.** C's Lean proves polynomial-time single-tape existence with an explicit priced exponent `k=2^{2^{1139}}` in `(N+2)^k`, an astronomically weak bound; its `O~(n^14)`/`O~(n^9)` and refined `n^{9.6618}`/`O~(n^8.486)` bounds are hand-derived and not fully formalized. Its reference tests use reduced parameters; at `n=31` full table is ~8.8e12 columns. B's Lean proves correctness and weighted operation/storage bounds, but sequential tape bit-time/space is by hand; experiments are small fields/long 1D sums. A's explicit `sqrt12` proof is not end-to-end Lean; its Lean theorem is for a different algorithm with unspecified constant. All are primarily AI-generated and without human review. Auditing is low-risk, high-value evidence.

**Smallest falsifiable test/theorem.**

1. Pin repository commits/tags and hashes (`dlog-v2.4`, `binary-dlog-v1.3`, `ec-dlog-sqrt12-v1`, `ec-dlog-lean-v1`); inspect `DLog.DiscreteLog.main`, `MomentTransform`, `BinaryPT.PublicStatement`/`Solve`, priced proof, and A's supplement files. Rebuild via provided proof-export/check scripts (Nanoda/con-leche/leanchecker) where available rather than only trusting README claims; record axioms and statements.
2. Verify the exact statement-to-paper bridge: does the binary Lean specification assume a power-basis field, nonzero `g,h`, proper input encoding, and deterministic single-tape? Does the proof cover all preprocessing and malformed inputs? Does the explicit `n^14` theorem follow from a formalized or hand lemma? Check `O~`/space claims separately from existence.
3. Replay reference checks: binary `check_published`, `reference --extended`, tests README small cases; dlog `check-results`/`check-lean` if feasible; inspect saved logs and confirm they do not claim full large-`n` runtime. Compare actual operation counts/time to stated exponents.
4. Produce a verification-scope table and a list of any gaps/errata. For any defect, construct a minimal counterexample or statement mismatch before public criticism (protocol from `REVIEW_ZHANG_VS_SECP256K1_AUDIT`/TeX extraction audits).

**Full cost accounting.** Expected cost: download/build Lean exports, checks and tests; hours of compute and GBs of disk if building Mathlib, or minutes–tens of minutes for proof exports/Nanoda; no algorithmic resource claim. Report exact commands, commit hashes, pass/fail counts, axiom inventories, test logs, and any work not reproduced. Do not treat experiment timings as proofs of asymptotic bounds.

**Stopping rule.** Stop once each main theorem's statement, proof scope, and experiment scope are confirmed or a concrete defect is found. Do not rebuild the entire Mathlib stack if proof-export checks suffice; do not use audit delays to justify new algorithm claims.

**Overlap.** Z06/Z07/Z09/B03/Z13, R01/R02; complements all other ideas.

### Explicitly not ranked / closed or duplicate routes

- **Elliptic-net/regularized quotient decomposition as a new `6SUM`/Semaev relation:** already closed/negative in `PAPER_NET_WEIGHT_IDEAS.md` and `FRESH_20` Idea 3; per-candidate rank-7 net is constant-size, but locating candidate tuples retains `B^3` MITM/6SUM. Do not revive absent a new aggregation theorem.
- **Lemma 6.1 shell weights / damped norm-shell Fourier compiler as a compact arbitrary-factor-base `6SUM` primitive:** already analyzed in `PAPER_THETA_GAUSSIAN_IDEAS.md` (L3/T3/T6); prime-order arbitrary subset indicators have full Fourier support `Omega(n)`, and the modulus `A^2+1` does not match a prime group order. Only run a tiny algebra check if auditing paper correctness, not as an ECDLP hill-climb.
- **Full engineering of A's `L[1/2]` solver or replacing theta sums by existing `n^(1/3)` routines:** `PAPER_PRACTICAL_ENGINEERING.md` recommends closing; no mapping to `m=6`/6SUM/norm/LA/relation search; `D*`/`K`/table costs are exabyte-scale at 256 bits. Reopen only with a new evaluator/batching theorem.
- **C's common-unit/adaptive-pivot machinery as a generic ECDLP solver without a row generator:** rejected by R4 stopping rule; no broad incidence survey.
- **Practical 256-bit ECC threat:** none of A/B/C changes it; see Section 5.

---

## 4. Immediate tasks (including Papers01–07, X audit, repo/Lean/experiment comparison)

| Task | Current status | Concrete next action | Exit condition |
|---|---|---|---|
| **Z12: locate/audit Papers01–07 from 16k chart** | **Blocked.** `research_tasks/BACKLOG.md` records an image "Shrinking the ECDLP Algorithm": Papers01–03 `2^20879`, Papers04–06 `2^14152`, Round12a `2^10960`, Paper07a No Mod Forms `2^7772`, Paper07b Physical Ball `2^5473`, vs rho `2^8192` at 16,384-bit curve. No image/URL/PDF in workspace; web searches for exact labels/powers returned no source. | Need user to supply image, thread URL/screenshot, author/repo, or paper links. Once obtained, enumerate Papers01–07, extract claimed cost model and stack components (Outer Curve Search, Modular & Polynomial Grid, Smooth Window Filter, Recursive Box Splitter, Lattice Gaussian Sum), check proof vs heuristic, compare to A's `Y^10`/`Y^6 n_p^{d/2}` and R3 exact-rule optimization. | Deliver `PAPER_HILLCLIMB_PAPERS_AUDIT.md`; close as unreachable/heuristic if no source or only re-estimation without proof. |
| **Audit X thread** | **First post only archived** at `https://x.com/kaiyizhangcs/status/2133092287462924691`: three results, Result 1 `L[1/2,3.464]` ECDLP. Result 2/3 correspondences to B/C are inferred from Sec.287/task board/Hexagon pages, not from X text. | Capture full thread via logged-in session/API or user-provided screenshots; record all post IDs, exact claims for #2/#3, links, priority/attribution/AI statements; verify that #1 is A and #2/#3 are B/C; update "inferred" markers if confirmed. Do not cite missing posts. | Thread audit note with exact captured text/IDs; correspondence table updated. |
| **Inspect `dlog-v2.4` / `dlog` repo** | Preliminary done: inspected tag `dlog-v2.4` README, `CONTINUOUS_PREFIX.md`, `MOMENTS.md`, `short-proof.md`, `lean/dlog/README.md`, `benchmarks/README.md`, GitHub tree/contents; repo main README lists five projects (ec-dlog-sqrt12, ec-dlog-lean, ec-dlog, binary-dlog v1.3, dlog v2.4). | Pin commit SHA/tag for `dlog-v2.4`; run/inspect `make RESULT=dlog check-results`, `check-lean` or proof-export checks if feasible; verify `DiscreteLog.main` / `MomentTransform` statement and storage bounds; compare paper v2.4 vs tag contents; record exact commit and test logs. | Audit note: commit pin, checked theorems, test results, any mismatch. |
| **Compare Lean/experiments across A/B/C** | Preliminary comparison table in Sec.1.5. Key facts: A explicit `sqrt12` Lean only supplementary/hypothetical, Thm 1.1 different algorithm unspecified `c`; B Lean correctness+weighted bound+storage, bit time/space hand, tiny-field + long-axis experiments; C Lean polynomial single-tape with huge priced exponent, explicit `n^14/n^9` and refined bounds hand-derived, reference tests reduced `n<=256` (n=31 full table ~8.8e12 cols). | Verify binary-dlog public Lean spec/proof exports and priced exponent; replay reference small checks; compare with B's Lean claims; inspect A's `ec-dlog-sqrt12` supplement vs `ec-dlog-lean` spec. Build a unified scope table and flag any statement that overstates formal verification. | Deliver audit table with exact declaration names, axioms, test pass counts, and unverified gaps. |
| **Reconcile with pending Zhang mining subagents** | At read time, task board Z01–Z10 active/pending; available reports: `PAPER_NET_WEIGHT_IDEAS.md`, `PAPER_SPHERE_SEARCH_IDEAS.md`, `PAPER_THETA_GAUSSIAN_IDEAS.md`, `PAPER_OVERALL_EXTRACTION_IDEAS.md`, `PAPER_PRACTICAL_ENGINEERING.md`; BINARY/HEXAGON/HILLCLIMB reports not yet present. | When Z05–Z09/Z11 return, merge any new cost reductions/toy results into R1–R4 rankings; reject duplicate proposals using Sec.3 overlap notes and `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`. | Updated synthesis/backlog without duplicate campaigns. |

---

## 5. Honest assessment: practical 256-bit ECDLP and our `n^(1/3)` goal

- **Asymptotic vs finite-size.** A's `L[1/2,sqrt12]` and B's `L[1/2,2sqrt6]` are genuine subexponential upper bounds for their stated problems if the proofs survive human review, and `L[1/2]` eventually beats both Pollard rho and `q^{1/3}`. But the `o(1)` and hidden `D*` are enormous at deployed sizes. At 256 bits, A's leading term is ~156.8 bits, exact printed rule ~172–176 bits before `D*`; explicit worst-case count unfolding gives a `D*` multiplier around `2^{272}` and total `>2^{400}` under one optimistic model. B's leading term for `F_p^*` at 256 bits is `2sqrt6 * sqrt(256*8) ≈ 221.7` bits, also far above rho and with large constants. C's `n^14` at `n=256` is `~2^{112}` field ops with `n^9=2^{72}` space before constants; reference code already hits ~8.8e12 columns at `n=31`. **None changes the practical security of 256-bit ECDLP or `F_p^*` DLP.**
- **Cryptographic relevance of A/B/C.** A is a direct general-curve algorithm with no practical crossover claimed; B is a finite-field algorithm; C is for binary-field multiplicative groups and is not an ECDLP algorithm for `E(F_{2^n})` in general. C+B do imply special-family pairing attacks (R5), so they weaken special curves with small embedding degree asymptotically; standard prime-field curves (`P-256`, `secp256k1`, `Curve25519`) and generic prime-degree binary curves remain outside these reductions.
- **Effect on our `n^(1/3)` goal.** None of the papers supplies a sub-`B^3` bounded-decomposition/6SUM/3SUM-indexing oracle or a factor-base membership compression for ordinary prime-field ECDLP. A's sphere/Gaussian aggregation is for one scalar in `O(sqrt b)` digits, not six factor-base choices; using nets/theta for arbitrary factor bases forces dimension/rank `Omega(B)` or full Fourier support `Omega(n)`. C's ratio table is not a decomposition oracle and does not transfer without a new row generator. The ordinary prime-field practical non-Bernstein `O(n^{1/3+o(1)})` ECDLP goal remains **open and unachieved**; the effective-exhaustion status for existing toolkits stands. No `O(n^(1/3))`/ECDLP claim is made.
- **What would justify reopening/changing course.** A concrete R1 reduction (fewer than `Theta(N)` node calls or `Y^4 -> Y^2` frequency compression with proof), a genuine new interval evaluator with `2^{O(d)}` cost, a verified transfer row generator for C's common-unit/incidence machinery, or an explicit new decomposition primitive beating `B^3`. Absent these, focus on R3/R5/R7 and bounded audits rather than another broad mechanism sweep.

---

## 6. Sources read

- Local: `RESEARCH_LOG.md` Sec.281–287; `RESEARCH_TASK_BOARD.md`; `research_tasks/ACTIVE.md`, `BACKLOG.md`; `FRESH_20_RESULTS_SUMMARY.md`; `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`; `PAPER_OVERALL_EXTRACTION_IDEAS.md`; `PAPER_THETA_GAUSSIAN_IDEAS.md`; `PAPER_NET_WEIGHT_IDEAS.md`; `PAPER_SPHERE_SEARCH_IDEAS.md`; `PAPER_PRACTICAL_ENGINEERING.md`; `CODEX_NEXT_IDEAS_9.md`; `REVIEW_SECP256K1_COST_AUDIT.md`; `REVIEW_ZHANG_VS_SECP256K1_AUDIT.md` (and `review_secp256k1_cost_audit`/`review_zhang...` summaries).
- X first post: `https://x.com/kaiyizhangcs/status/2133092287462924691` (only first post used; thread continuation not used).
- A: `https://hexagonmath.org/2612.02490v1`; GitHub tag `ec-dlog-sqrt12-v1` README and `proof-guide.md`.
- B: `https://hexagonmath.org/2612.01628v2`; GitHub `dlog-v2.4` README, `short-proof.md`, `MOMENTS.md`, `CONTINUOUS_PREFIX.md`, `lean/dlog/README.md`, `experiments/dlog/benchmarks/README.md`.
- C: `https://hexagonmath.org/2612.02475v1`; GitHub release `binary-dlog-v1.3` README, `short-proof.md`, TeX `build/overview.tex`, `build/adaptive.tex`, `experiments/binary-dlog/reference/README.md`, `experiments/binary-dlog/tests/README.md`.
- GitHub API/tree inspected for `kzoacn/math` tags/trees (`dlog-v2.4`, `binary-dlog-v1.3`, `ec-dlog-sqrt12-v1`); no Lean toolchain build was run for this synthesis.
