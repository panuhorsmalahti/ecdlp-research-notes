# p-adic torsion-section digit correlations: exact toy study

**Idea 20 (Input A-adjacent, exploratory).** Date: 16 Dec 2026.  
**Code:** `padic_torsion_digits_toy.py` · **Output:** `padic_torsion_digits_output.txt` · **Only these files created; no existing file modified.**

## 0. Verdict

- **Negative for simple p-adic torsion-digit scalar extraction.** On four small ordinary prime-order curves with precision `m = 2, 3`, the unique Hensel-lifted `n`-torsion section `s(P)` is verified to be a group homomorphism `s(kG) = [k]s(G) mod p^m` and to satisfy `[n]s(G) = O`. Its coordinate digits (`x(s(P)), y(s(P)), t=-x/y`) are nonlinear functions of the public point `P` only.
- **No linear/low-degree scalar extractor found:** 100 non-vacuous exact affine-linear and low-degree polynomial fit tests over `F_n` (45 single-feature + 55 multi-feature, plus `k` as target) gave **0 exact fits**; 100 corresponding `F_p` diagnostics also gave **0 fits**. Four tests with `D_eff >= n` were skipped as vacuous.
- **No significant digit-scalar correlation:** seeded permutation controls (`Nperm = 2000`) give family-wise max-`|r|` p-values `0.665, 0.199, 0.745, 0.360` across the four fixtures. One nominal single-feature `p = 0.025` (`T1`, fixture C2) does not survive family-wise correction.
- **Cocycle obstruction verified:** every single-digit function `d` has defect `delta_d(i,j)=d(i+j)-d(i)-d(j) mod n` that is a split coboundary (`Lambda = sum_i delta_d(i,1) = 0`), non-linear, with rank `n-2`; none is a nonsplit additive cocycle (`Lambda != 0`).
- **Controls pass:** planted constructive (non-torsion) lift map with digit `X1 = k` is detected exactly (`k = X1`, `r = 1.0000`, permutation `p = 1/2001`); all 8 generator-change fit suites are invariant; 78 changed-curve-lift torsion lifts exist and are homomorphic, alter the high digits, and still give 0 exact fits.
- **Stop:** only torsion/log-killed, function-of-`P` data and no public scalar extractor; stopping rule triggered. **No `O(n^(1/3))`, sub-rho, or practical ECDLP algorithm is claimed.**

---

## 1. Formal setup: Hensel lift of the `n`-torsion section

Let `E/F_p: y^2 = x^3 + a x + b`, `p > 3`, be ordinary with good reduction, `n = #E(F_p)` prime, `n != p`, and `E(F_p) = <G>`. Fix any lift of the curve to `Z_p` (in the toys, the same integer coefficients `a,b` modulo `p^m`); good reduction is preserved.

### 1.1 Existence, uniqueness, homomorphism

Because `p` does not divide `n`, multiplication `[n]` is étale on `E`, the `n`-torsion group scheme is finite étale over `Z_p`, and reduction gives
```
E(Q_p)[n]  ~=  E(F_p)[n] = E(F_p).
```
Equivalently, every `P in E(F_p)` has a unique `n`-torsion lift `s(P) in E(Q_p)` reducing to `P`; reduction is a group isomorphism, so `s` is a group homomorphism and `s(kG) = [k]s(G)`. The kernel of reduction `E_1(Q_p)` is a pro-`p` group and has no nonzero prime-to-`p` torsion, so `E_1 intersected E[n] = {O}`.

### 1.2 Explicit Hensel/Newton lift used in the toys

For odd prime `n`, the odd division polynomial `psi_n(x)` is a polynomial in `x` alone with simple roots at the `x`-coordinates of nonzero `n`-torsion points (since `p > 3` and `p` does not divide `n`, `E[n]` is étale). Thus `x(P)` is a simple root of `psi_n` modulo `p`. Starting from any lift `x_0` of `x(P)` modulo `p^m` (even `x(P) + p*alpha`), Newton iteration
```
x_{t+1} = x_t - psi_n(x_t) / psi_n'(x_t)   (mod p^m)
```
converges to the unique root `x(s(P))` modulo `p^m` (precision doubles per step; the derivative is a unit mod `p`). Then `y(s(P))` is the unique Hensel lift of `y(P)` for `y^2 = x^3 + a x + b mod p^m`, since `2y(P)` is a unit mod `p` (`n` odd means no rational 2-torsion). In the implementation, `psi_n(x)` and `psi_n'(x)` are evaluated exactly via the division-polynomial recurrence in a dual-number algebra over `Z/p^m`, using `y^2 = (x+eps)^3 + a(x+eps) + b`.

This gives the lift `s(P) mod p^m` for all `P` without knowing any scalar `k`; `s(O)=O`. The public literature lift of this same section is polylogarithmic per fixed precision (Mascot 2018/2019; Panny–Robert–Sferlazza 2026; see `REOPENING_INPUTS_A_B_LITERATURE.md` Sec. 1.3). The toy's `psi_n` recurrence is `O(n)` ring operations per Newton step, sufficient for the small fixtures and honest as a toy implementation cost; the public asymptotic lift cost is charged separately in Sec. 5.

**Lift dependence.** `s(P)` depends on the chosen `Z_p` lift of the curve `E`, not only on `E/F_p` and `P`. The changed-lift control in Sec. 4.4 makes this explicit: all high p-adic digits change when `(a,b)` is replaced by `(a+p,b+2p) mod p^m`, while both sections remain homomorphisms and show no extractor. The canonical lift is not needed to define a section for a fixed curve lift; Robert (2022, ePrint 2022/1704) makes canonical lifts polylog-computable (`O~(n m log^{O(1)} p)`), and the audit-corrected Input A obstruction is **curve-level versus point-level**, not canonical-lift cost (see Sec. 6).

### 1.3 Digits and public direct calculation

For `P = kG`, write base-`p` digits (least significant first)
```
x(s(P)) = x_0 + x_1 p + ... + x_{m-1} p^{m-1}  (mod p^m),
y(s(P)) = y_0 + y_1 p + ...,
t(s(P)) = -x(s(P))/y(s(P)) mod p^m = t_0 + t_1 p + ...
```
with each digit in `{0,...,p-1}`. `x_0, y_0, t_0` are the mod-`p` point coordinates (`t_0 = t(P)`); the **new p-adic digits** are positions `j >= 1`.

- The digit vector `D(P)` is a deterministic function of `P` alone: `s(P)` is determined by `P` and the fixed curve lift. For `Q`, one computes `s(Q)` and all digits directly from the public `(x(Q),y(Q))` in polylog time (fixed precision), with **no `k` needed**.
- For `P = kG`, `D(kG) = f(k)` is a nonlinear function on the cyclic group `Z/n` (coordinates of the finite subgroup `E[n](Z/p^m)`). Knowing `D(Q)` is not the same as knowing `k`: any scalar extractor must invert `k -> D(kG)`, which is group DLP in `E(Q_p)[n] ~= E(F_p)` unless a special arithmetic formula exists.

---

## 2. Why homomorphic torsion data cannot give `k`; cocycle question

### 2.1 Torsion logs and additive characters vanish

Let `T = s(P) in E(Q_p)[n]`, `[n]T = O`. Since `n` is invertible in `Z_p` (indeed `Z_p^x`), any group homomorphism `phi: E(Q_p)[n] -> (Z_p,+)` (or to `(F_p,+`), or any `Q_p`-additive group) satisfies
```
n * phi(T) = phi([n]T) = phi(O) = 0  ==>  phi(T) = 0.
```
For the formal group `E_1`, `log_F: E_1 -> p Z_p` is a homomorphism (for our `p >= 11`, `m <= 3`, the formal group law and logarithm reduce to `F(X,Y) = X+Y` and `log_F(t) = t mod p^m` on `E_1` because all nonlinear terms have degree `>= 4`); `E_1` has no nonzero prime-to-`p` torsion, so the formal log vanishes on torsion and `E_1 intersected E[n] = {O}`. Likewise canonical/Néron–Tate `p`-adic heights and the Weil pairing vanish/are trivial on prime-to-`p` torsion of a cyclic subgroup. Thus **no homomorphic additive digit, log, height, or pairing character of `s(P)` can reveal `k`**.

Digits themselves are not additive characters: base-`p` digit extraction is nonlinear because of carries. The question is whether some computable linear or low-degree/cocycle function of the digits `(D(Q), D(G))` yields `k mod n` anyway. The toy tests this directly.

### 2.2 Single-point digit functions give only split cocycles

For any function `d: Z/n -> F_n` with `d(0)=0` (for example any linear combination of digits of `s(kG)`, reduced mod `n`), define
```
delta_d(i,j) = d(i+j) - d(i) - d(j) mod n.
```
This is automatically a coboundary (split normalized 2-cocycle). Its extension parameter telescopes:
```
Lambda_d = sum_{i=0}^{n-1} delta_d(i,1)
         = sum_i (d(i+1)-d(i)-d(1)) = -n d(1) = 0  in F_n.
```
By `COCYCLE_RANK_VERIFY.md`, for prime `n` a normalized cocycle is nonsplit iff `Lambda != 0`; split coboundaries have defect rank `<= n-2` (and nonsplit cocycles have point-pair rank `n-1`). The integer carry cocycle `kappa(i,j)=floor((i+j)/n)` has `Lambda = 1` but requires the scalar labels `i,j` to evaluate. Evaluating `kappa(kG,lG)` from public points is circular (it needs the DLP labels). A compact publicly evaluable nonsplit cocycle from digit coordinates would be exactly the Input A-type bridge; none is constructed or observed here.

---

## 3. Exact toy design

### 3.1 Fixtures

All curves are `y^2 = x^3 + a x + b` over `F_p` with prime order `n != p`, good reduction, and `n` near `p`; `G` is the deterministic first nonzero point in sorted point enumeration (any nonzero point generates since `n` is prime).

| Fixture | `p` | `a` | `b` | `n = #E(F_p)` | `m` | modulus `p^m` | `G` | `4a^3+27b^2 mod p` |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| C1 | 11 | 1 | 6 | 13 | 2 | 121 | (2,4) | 8 |
| C2 | 17 | 3 | 5 | 23 | 3 | 4913 | (1,3) | 1 |
| C3 | 19 | 2 | 10 | 17 | 3 | 6859 | (3,9) | 15 |
| C4 | 31 | 1 | 23 | 29 | 3 | 29791 | (1,5) | 27 |

All arithmetic over `F_p` and `Z/p^m` is exact Python integer arithmetic. No third-party packages are used. The script is deterministic; only the seeded permutation controls use `random.Random(20261216 + p)`.

### 3.2 Checks and tests performed

1. **Torsion section:** for every `k = 0..n-1`, `s(kG)` on the lifted curve modulo `p^m`, reducing to `kG`, `psi_n(x(s(kG))) = 0 mod p^m`, `s(kG) = [k]s(G)` via torsion-subgroup affine arithmetic, and an independent Jacobian `[n]s(G) = O mod p^m`; Hensel uniqueness from all `p` starting `x`-lifts `x(P)+p*alpha`; precision nesting `m=2` lift equals `m=3` lift mod `p^2`.
2. **Digit features:** all digits `X_j,Y_j,T_j` (`j=0..m-1`), high digits `j>=1`, and lifted-coordinate residues mod `n`. Row `k=0` (`O`) is all zeros.
3. **Exact fit tests over `F_n`:** target vector `(0,1,...,n-1) in F_n^n`; single-feature affine fits (degree 1 in one variable, `D_eff=2`) and multi-feature monomial fits of degree `D` with `D_eff = C(r+D,D) < n` (non-vacuous), i.e. more equations than monomials; consistency checked by rank over `F_n`. Family list: linear/quadratic/cubic in high digits, all digits, residues, each coordinate's high digits, first-three high digits, and high-digit degree 2 when non-vacuous. Skipped if `D_eff >= n`.
4. **`F_p` diagnostic (not an `F_n` extractor):** same tests with target `k mod p`, features mod `p`, mod `p`.
5. **Correlations:** Pearson `r` of each digit column against integer `k = 1..n-1`; family-wise max-`|r|` permutation p-value (`Nperm=2000`, seeded) and per-feature p-values; null q95/q99 reported.
6. **Cocycle diagnostics:** for each digit column `d` (reduced mod `n`, `d(0)=0`), matrix `delta_d(i,j)` for all `i,j in Z/n`: count nonzero entries, `Lambda = sum_i delta_d(i,1)`, and rank over `F_n`.
7. **Controls:**
   - *Permutation / random labels:* built into correlation null; exact fit consistency against random target is also the null for the exact tests (a random target lies in a non-vacuous column space with probability `n^{-(n-rankA)}`).
   - *Planted constructive lift map:* on C3 (`p=19 > n=17`), define an arbitrary Hensel lift of each `P_k`: `x_plant(P_k) = x(P_k) + p*k` (so `X1` digit equals `k` because `k<17<p`), solve `y` from the curve mod `p^m`; this is an on-curve lift reducing to `P_k` but not the torsion section. Run the same extractor suite.
   - *Generator changes:* `G' = [g]G` for `g=2,3`; reorder feature rows by `P_{k'} = k'G' = (gk' mod n)G` and rescale target labels accordingly; compare full fit-suite signature.
   - *Changed curve lift:* `(a',b') = (a+p, b+2p) mod p^m` (same reduction mod `p`); lift all torsion points again, verify torsion/homomorphism, compare digits and fit suite.

---

## 4. Results

All numbers below are from `padic_torsion_digits_output.txt`.

### 4.1 Torsion section checks (all fixtures: PASS)

For C1–C4:
- all lifts on curve, reduce to `kG`, and satisfy `psi_n(x)=0 mod p^m`: **True**;
- `s(kG) = [k]s(G) mod p^m` for all `k = 0..n-1`: **True**;
- torsion-subgroup affine `[n]s(G)=O` and independent Jacobian `[n]s(G)=O`: **True, True**;
- Hensel uniqueness from all `p` starting lifts `x(P)+p*alpha`: **True** (`p = 11,17,19,31`);
- precision nesting for `m=3`: `m=2` lift equals `m=3` lift mod `p^2` for all `k`: **True**;
- `gcd(n,p)=1` in every fixture (`n mod p = 2, 6, 17, 29`), so `n` is a unit mod `p^m`; torsion formal logs vanish as in Sec. 2.1.

### 4.2 Digit sequences and symmetry

Full digit sequences are in the output file. Example (C1, `p=11, n=13, m=2`, `k=0..12`):
```
X0 = [0, 2, 5, 8, 10, 3, 7, 7, 3, 10, 8, 5, 2]
X1 = [0, 5, 8, 3, 9, 6, 3, 3, 6, 9, 3, 8, 5]
Y1 = [0, 4, 9, 1, 0, 7, 9, 1, 3, 10, 9, 1, 6]
T1 = [0, 7, 5, 7, 7, 3, 0, 10, 7, 3, 3, 5, 3]
```
Example (C3, `p=19, n=17, m=3`):
```
X0 = [0, 3, 18, 4, 9, 8, 17, 10, 7, 7, 10, 17, 8, 9, 4, 18, 3]
X1 = [0, 0, 17, 17, 0, 13, 15, 2, 7, 7, 2, 15, 13, 0, 17, 17, 0]
X2 = [0, 2, 1, 9, 18, 12, 1, 12, 7, 7, 12, 1, 12, 18, 9, 1, 2]
```
Every `X_j` sequence is symmetric under `k -> n-k` because `s(-P) = -s(P)` and `x(-s(P)) = x(s(P))`; hence `x` digits are even functions on `Z/n` and have Pearson `r = 0.0000` with `k` (observed in all fixtures). `y` and `t` digits are not symmetric in that way, but show no low-degree linear pattern.

### 4.3 Exact linear / low-degree fits over `F_n`

| Fixture | `n` | non-vacuous executed | vacuous skipped | exact fits (`F_n`) | full-rank tests | rank-deficient non-vacuous tests |
|---|---:|---:|---:|---:|---:|---|
| C1 | 13 | 22 | 1 | **0** | 22/22 | none |
| C2 | 23 | 26 | 1 | **0** | 25/26 | `high[first3]:deg3` (rankA 19 < D_eff 20) |
| C3 | 17 | 25 | 2 | **0** | 24/25 | `high[X]:deg3` (rankA 8 < D_eff 10) |
| C4 | 29 | 27 | 0 | **0** | 26/27 | `high:deg2` (rankA 27 < D_eff 28) |
| **Total** | | **100** | **4** | **0** | **97/100** | 3 higher-degree tests |

- Single-feature affine fits: **0 of 45** across fixtures (0/9 in C1; 0/12 in each of C2–C4).
- Multi-feature tests: **0 of 55** non-vacuous tests; e.g. C4 `high:linear` has `D_eff=7, rankA=7, rankAug=8` (no fit); `high[first3]:deg3` has `D_eff=20, rankA=20, rankAug=21`; `high:deg2` has `D_eff=28, rankA=27, rankAug=28` (no fit even though one rank deficiency).
- All non-vacuous tests have `D_eff < n`, so a fit would have been an overdetermined exact arithmetic relation yielding `k`; none exists in the tested families. Rank deficiency in three high-degree tests reflects algebraic relations among monomials of digit features (not involving the target), and the augmented rank still exceeds `rankA` (inconsistent).
- `F_p` diagnostic (target `k mod p`): **0 fits in 100 executed tests**.
- Consequently the linear-extractor formula `k = a_0 + sum_j a_j digit_j mod n` has no solution in any tested digit family, including all high digits and lifted residues.

### 4.4 Correlations and permutation null (`Nperm = 2000`)

| Fixture | observed max `|r|` | feature | max-stat permutation `p` | null max-`|r|` q95 / q99 | min single-feature `p` |
|---|---:|---|---:|---|---|
| C1 | 0.4140 | `T0` | 0.6647 | 0.7245 / 0.8235 | 0.1809 (`T0`) |
| C2 | 0.4782 | `T1` | 0.1989 | 0.5740 / 0.6725 | 0.0245 (`T1`) |
| C3 | 0.3913 | `T0` | 0.7451 | 0.6628 / 0.7502 | 0.1359 (`T0`) |
| C4 | 0.3823 | `T0` | 0.3598 | 0.5165 / 0.5973 | 0.0565 (`Y1`) |

No family-wise permutation p-value is below `0.05`; the single uncorrected `p=0.0245` in C2 (one of 9 features in that fixture, and 39 digit columns overall) is consistent with multiple testing and does not correspond to an exact linear/polynomial fit. `X` digits have `r=0` identically due to `x(-P)=x(P)`.

### 4.5 Cocycle defects of single-digit functions

| Fixture | columns | nonzero defect entries (of `n^2`) | `Lambda` values | defect ranks | nonsplit derived cocycles |
|---|---:|---|---|---|---:|
| C1 | 6 | 123..144 of 169 | `{0}` | 11..11 (`n-2=11`) | 0 |
| C2 | 9 | 444..478 of 529 | `{0}` | 21..21 (`n-2=21`) | 0 |
| C3 | 9 | 194..250 of 289 | `{0}` | 15..15 (`n-2=15`) | 0 |
| C4 | 9 | 724..778 of 841 | `{0}` | 27..27 (`n-2=27`) | 0 |

Every tested digit function is non-linear (`delta_d != 0` on many pairs), every defect is a split coboundary with `Lambda=0` and rank `<= n-2`, and none is a nonsplit additive cocycle. This matches the general single-point-function telescope identity in Sec. 2.2; a nonsplit cocycle (`Lambda != 0`, e.g. carry `Lambda=1`) is not produced by these digits.

### 4.6 Controls

- **Planted constructive lift map (C3: `p=19, n=17, m=3`):** `x_plant(P_k)=x(P_k)+p*k`, `y` solved on curve mod `6859`.
  - on curve mod `p^3` and reduces to `P_k`: **True**;
  - `[n]plant(G) != O` (via `psi_n` and via independent Jacobian): **True**; `plant(2G) != 2 plant(G)` (not a homomorphism): **True**;
  - single feature `X1` affine fit to `k mod 17`: **consistent**, solution `[const, slope] = [0, 1]` (expected `[0,1]`);
  - full `F_n` fit suite detects exact fits `single[X1]`, `high:linear`, `all:linear`, `high[X]:deg1`, `high[X]:deg2`, `high[X]:deg3`, `high[first3]:deg2`; Pearson `r(X1,k)=1.0000`, permutation max-stat `p=0.000500` (`1/2001`).
  - Interpretation: if a lift map had a digit linearly encoding `k`, the pipeline would find it. The torsion condition (`[n]s=O`) fixes the lift uniquely and removes this arbitrary freedom; the true torsion section shows no such digit.
- **Generator changes:** `G'=[2]G` and `G'=[3]G` on every fixture: full fit-suite signature invariant in **8/8** cases (rows permute and labels rescale `k' = k g^{-1} mod n`; the section `s(P)` is intrinsic to `P` and the curve lift, not to the choice of generator).
- **Changed curve lift:** `(a',b')=(a+p,b+2p) mod p^m`, same reduction mod `p`.
  - all **78** alternative torsion lifts (`n-1` per fixture) exist; homomorphism **4/4**, Jacobian `[n]s'(G)=O` **4/4**;
  - lifted points changed: `12/12`, `22/22`, `16/16`, `28/28`; all high-digit columns changed (`3/6` columns for m=2, `6/9` for m=3; the `X0,Y0,T0` columns stay equal as they are mod-`p` coordinates) — digits are lift-dependent;
  - exact fits in alternative lift: **0**; no extractor appears either.
- **Direct `s(Q)` calculation vs needing `k`:** the script builds every `s(P)` directly from public `P` (no `k`). The known labels `k` are used only offline to (`i`) verify `s(kG)=[k]s(G)` and (`ii`) form the target vector for extractor fitting over the full orbit. Online target lifting `Q -> s(Q) -> digits` costs one public lift and never uses `k`; the absence of a fitted relation means no public scalar extraction from those digits, and inverting `k -> D(kG)` is group DLP.

---

## 5. Cost accounting, runtime, memory

| Operation | Cost in this toy | Public/general accounting |
|---|---|---|
| Torsion lift `s(P) mod p^m` | `psi_n` dual-number recurrence: `O(n)` ring ops per Newton step (`O(log2 m)` steps; loop `m+2`), `O(n)` per point; `O(m)` residues memory; `O(n)` total for all `n` orbit points offline | Polylogarithmic per point for fixed precision via `[n]`-Newton / formal group / implicit Hensel (Mascot 2019; Panny–Robert–Sferlazza 2026), memory polynomial in `m`; canonical lift (if desired, curve-level) polylog via Robert 2022 |
| Digit extraction `(x,y,t)` digits | `O(m)` base-`p` digit divisions + one `y^{-1} mod p^m` for `t=-x/y` per point | `O(m)` per point |
| Online target evaluation if relation were known | evaluate fitted polynomial in `O(D_eff)` field ops + one public lift | polylog in `n,p,m`; no relation exists |
| Offline extractor search in toys | all `n` lifts `O(n^2)` ring ops (psi toy) + `O(n D_eff^2)` field ops per polynomial fit test; 100 non-vacuous fits; permutations `O(Nperm * n * F)` (~0.18 s total) | testing a fitted relation requires orbit table `O(n)` lifts/rows or a theorem; memory `O(n F)` field elements for table |
| Measured stored table memory | `~124,097 bytes` total (Python `sys.getsizeof` of lifts/features incl. object overhead) | per lift `O(m)` residues; per fixture table `O(n m)` |
| Measured timing (latest run) | in-process total `0.563767 s`: lift `0.037249 s`, fit `0.051279 s`, corr `0.183653 s`, cocycle `0.030531 s`, gen `0.051069 s`, altlift `0.064137 s`; wall including process start `0.733704 s` | deterministic results; timings vary slightly per run; well under 2 minutes |

**Precision:** `m=2` (C1) and `m=3` (C2–C4) are sufficient to see two/three p-adic digit levels; the `m=2` lifts equal the `m=3` lifts modulo `p^2`, verifying Hensel nesting. Higher precision does not change the structural obstruction: for every `m`, `s(kG)=[k]s(G)` has no additive character because `n` is a unit mod `p`, and any single-point digit function yields only a split cocycle; the toy found no linear/cocycle shortcut at `m=2,3`.

---

## 6. Relation to literature / audit-corrected Input A and stopping rule

- **Efficient public lift:** Mascot (2018/2019, arXiv:1808.03939) and Panny–Robert–Sferlazza (2026, DOI 10.1007/s40993-026-00820-4) supply polylogarithmic implicit/Hensel lifting of `n`-torsion data; this confirms `s(P) mod p^m` is publicly computable from `P` at low cost per fixed precision, not a hidden-object oracle. The toy realizes the elementary elliptic-curve special case explicitly.
- **Robert 2022 / audit correction:** Robert (2022, ePrint 2022/1704) gives polylog canonical lifts (`O~(n m log^{O(1)} p)`); as corrected in `REOPENING_INPUTS_A_B_LITERATURE.md` (Audit correction note; `NONMECH_2026_AUDIT_2.md`), the earlier claim that canonical lifts have a `p^{1/2}` cost barrier was wrong. The Input A obstruction is **curve-level versus point-level**: the canonical lift concerns the curve/`p`-divisible structure, not a publicly evaluable scalar-sensitive invariant of an `F_p` point. Our fixed simple lift already yields a valid torsion section; changing the curve lift changes digits without yielding `k`.
- **Input A conclusion (audit-corrected, corroborated):** torsion-lift coordinates are nonlinear functions of `P`; formal/p-adic logs, additive characters, canonical heights, and the Weil pairing vanish/trivialize on prime-to-`p` torsion of the cyclic subgroup. No published theorem constructs a compact nontrivial `F_n`-valued cocycle or bounded-complexity scalar extractor from these digits; doing so would be a new arithmetic bridge. The toy finds none in exact linear/low-degree/cocycle tests and confirms why: a single-point digit cocycle is always split (`Lambda=0`), whereas carry-type nonsplit cocycles require scalar labels (circular).
- **Stopping rule:** Tests produced only function-of-`P`, torsion/log-killed, lift-dependent digit data with no public scalar extractor; all controls behaved as expected (including detection of a planted linear digit); therefore this exploratory probe stops here. No `O(n^(1/3))`, sub-rho, or practical ECDLP claim is made.

---

## 7. Files

- `PADIC_TORSION_DIGITS_OPTION.md` (this report)
- `padic_torsion_digits_toy.py` (deterministic exact toy; Python stdlib only)
- `padic_torsion_digits_output.txt` (full output; latest run; ends with `OVERALL: ALL STRUCTURAL CHECKS PASSED; EXTRACTOR SEARCH NEGATIVE; STOP.`)

Reproduction from `workspace`:
```text
cmd /c "python padic_torsion_digits_toy.py > padic_torsion_digits_output.txt"
```

## Audit note (`PADIC_TORSION_DIGITS_AUDIT.md`, negative/stopped stands exploratory scope)

Rerun306 lines match except timing (0.775s vs0.564); independent Hensel/division
polynomial exhaustive unique root all non-O points four fixtures, unit derivatives,
on-curve/reduction/t checks, Jacobian [n]s(kG)=O and s(kG)=[k]s(G) all k, precision
nesting incl C1 m3; direct lift never uses k (k only offline orbit/verification/
planted control); 100 non-vacuous Fn tests45 single+55 multi/4 vacuous/0 fits,
97/100 full rank3 stated deficient, Fp0/100; cocycle ranges/Lambda0/rank n-2;
correlations/controls planted X1=k r1 p1/2001, generator8/8,78 changed lifts
0 fits. Corrections:
1. Sec4.4 "39 digit columns overall" wrong: total33 (6+9+9+9;42 planted,45 residue);
   "family-wise" p-values per-fixture only.
2. Script docstring "no heuristic/unproved assumption" too strong; output line293
   "no homomorphic Fn-valued digit/cocycle exists" false as stated (abstract
   homomorphisms to Fn exist; n-unit vanishing only char0/Fp additive targets);
   reword additive character claims.
3. Cocycle "obstruction verified" tautological for any single-point d(0)=0:
   delta_d automatically split Lambda0/rank<=n-2; only nonzero defects/rank n-2
   empirical.
4. Line39 "all high p-adic digits change" false literally: individual entries
   coincide (unchanged4/36,4/132,12/96,8/168); every point and every high-digit
   column changes. Crossref Sec4.4->4.6.
5. Sec5 cost/memory: O(n) total for all n orbit points should O(n^2) ring ops; toy
   workspace O(n) ring elements not O(m);124097 bytes repeated-reference deep_size
   sum (dedup57318) not footprint; planted corr timing omitted.
6. Precision wording: uniqueness loop only at G (audit all P); nesting only C2-C4
   (audit C1 too); "formal-log check" only gcd(n,p)=1; log_F defined E1 not s(P)
   outside E1; heights quadratic not homomorphisms.
7. Line102 fit-family "linear/quadratic/cubic high digits" imprecise (no all-high
   cubic; C1 high:deg2 deduped); qualify no public scalar extractor to tested
   families; all-zero O row forces zero constant term (excluding O still0 fits;
   C4 high:deg2 vacuous). No O(n^(1/3))/ECDLP claim.
