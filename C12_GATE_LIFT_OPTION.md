# C12-14: Compiling a genuine paired CM gate into a lifted sphere computation (tiny interoperability instance)

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 14.  
**Baseline:** `C:\dev\ecdlp-cm-matrix-gate-sqrt6\NOTE.md`, `verify_cm_matrix_gate.py`, `audit_independent.py`, `redteam.py`; `C12_ODD_GENERATOR_OPTION.md`; `C11_SECTION8_ORACLE.md` / `C11_SECTION8_ORACLE_AUDIT.md`; Zhang TeX `nets.tex`, `search.tex`, `lifting.tex`, `arithmetic.tex`.  
**Deliverables (only these three files were created; no existing file was modified):**
- `C12_GATE_LIFT_OPTION.md` (this note)
- `c12_gate_lift_toy.py` (deterministic standard-library script)
- `c12_gate_lift_output.txt` (saved run: **421/421 assertions passed, 0 failed**, **16.5 s**, Python 3.13.14, tracemalloc peak **458,428 bytes = 0.437 MiB**)

---

## 0. Bottom line

| Item | Result |
|---|---|
| Fixtures | Two small ordinary curves with squarefree odd subgroup of prime order `r=13`: j=1728 `E: y^2=x^3+2x` over `F_29` (`#E=26=2*13`), and j=0 `E: y^2=x^3+2` over `F_19` (`#E=13`). |
| Paired columns / slice | Rank-4 paired columns `R=(P,phi(P),Q,phi(Q))`, `Q=2P`, scalar search index `v(x)=(x,0,-1,0)` (`R_v=[x]P-Q`), ball `x in [-6,6]` (13 points = complete residue system mod 13), solution `x=2`. |
| Endpoint / chain | j=1728: `pi=2-5i`, `T=pi-1=1*I-5*J`, `Y=3`; steps `(I,+1), (J,-1), (J,-1), (J,-3)`. j=0: `pi=2-3 zeta`, `T=1*I-3*J`, `Y=3`; steps `(I,+1), (J,-3)`. Both have negative odd J increments and a nontrivial `C_3` quotient (`place=1`). |
| Direct gate vs compiled | Direct gate `Omega_CM(x)` over all 13 `x`: nonzero only at `x=2`, values `7` (j=1728) and `15` (j=0). Old-column compiled term list matches direct **term-by-term** (`52/52`, `26/26`) and summed `13/13`. After unimodular column change `R'=(P,phi(P),Q,P+phi(Q))`, new-column term list matches old/direct **term-by-term** (`52/52`, `26/26`) and summed `13/13`. |
| Lifting / reconstruction | Lifted ring `Z/p^3 Z` (`e=2`, `D_w=p^2`, `M_0=p^3`: 24389 / 6859), synthetic two-level cleared rational shell table (`9` products, none individually divisible by `p`, sum `p^2`), `t`-exponent `E(x)=x+6`, 13 unit nodes `lambda=1..13` (all nonzero nonunits in the ring), exact interpolation, coefficientwise divisibility by `p^2` (`13/13`), late division/reduction mod `p`: recovers the **complete 13-value direct gate vector 13/13**; `H_can(1)=sum_B Omega=7` / `15`. Extra check node `lambda=14` matches. |
| Controls | All required controls included and fail/behave as expected: zero intermediate factor (`p_h=0` events at j=1728 `(-4,3),(1,1),(4,2)`, j=0 `(1,1)`), wrong i/phi action (wrong conjugate phi in changed columns mismatches `1/13`, `42/52` terms for j=1728 and `12/13`, `24/26` for j=0), broken external `M_J` (omitting `M_J`: `7/13` and `12/13` gate mismatches; shifting `M_J.beta` exponent: `10/13`, `12/13`), wrong `c/kappa` normalization (`C_3 -> C_3/3`: `10/13`, `12/13` gate mismatches), nonunit node/lift (`13/13` nonzero nonunit nodes; inconsistent lift on one redundant shell copy leaves coefficient `e=8` not divisible by `p^2`). |
| Verdict | **Verified interoperability on a tiny instance** between the genuine rank-4 paired CM matrix gate (Ward telescope, negative J steps, `C_3`, `M_J`, column change) and a reduced exact lifted-ring sphere-style sum/interpolation/late-division reconstruction. **No main-path mismatch.** This is a tiny exact fixture, not Zhang's §8 Tate/theta evaluator; surrogate stages are labelled below. No new covariance, leading-constant, `O(n^{1/3})`, or practical-ECDLP claim is made. |

---

## 1. Genuine curve/CM/gate fixtures

Both fixtures satisfy: `p>3` prime, ordinary CM family (`p=1 mod 4` for j=1728, `p=1 mod 3` for j=0), differential orientation `A+B beta=0 mod p`, `dT=(A-1)+B beta=-1`, `T=pi-1` kills every paired column, `P` has odd prime order `r=13`, `Q=2P`, and the paired columns have distinct `x` and nonzero `y` both before and after the column change. Fixed `M_J` bases and column-change bases are all nonzero.

| Data | j=1728 (`j1728_p29`) | j=0 (`j0_p19`) |
|---|---|---|
| Field / curve | `F_29`, `E: y^2=x^3+2x` | `F_19`, `E: y^2=x^3+2` |
| `#E(F_p)`, odd squarefree block | `26=2*13`, `r=13` prime | `13`, `r=13` prime |
| `phi` / `beta` | `phi(x,y)=(-x, i y)`, `i=12`, `12^2=-1 mod 29` | `phi(x,y)=(beta x,y)`, `beta=7`, `beta^2+beta+1=0 mod 19` |
| Frobenius `pi` | `2 - 5 phi` (trace `t=4`, norm `2^2+5^2=29`) | `2 - 3 phi` (trace `t=7`, norm `4+6+9=19`) |
| Endpoint `T=pi-1` | `1*I - 5*J` | `1*I - 3*J` |
| `Y` / chain steps `(type,d,place)` | `Y=3`: `[(I,1,0),(J,-1,0),(J,-1,0),(J,-1,1)]`; actual increments `+1,-1,-1,-3` | `Y=3`: `[(I,1,0),(J,-1,1)]`; actual increments `+1,-3` |
| Prefixes `(u_h,w_h)` | `(0,0),(1,0),(1,-1),(1,-2),(1,-5)` | `(0,0),(1,0),(1,-3)` |
| Old paired columns `(P,phi(P),Q,phi(Q))` | `[(22,22),(7,3),(20,23),(9,15)]` | `[(4,3),(9,3),(18,18),(12,18)]` |
| Column change `T_cols` | `[(1,0,0,0),(0,1,0,0),(0,0,1,0),(1,0,0,1)]` (`det=1`) | same |
| New columns `(P,phi(P),Q,P+phi(Q))` | `[(22,22),(7,3),(20,23),(23,2)]` | `[(4,3),(9,3),(18,18),(8,18)]` |
| Change bases `W_{t_j}`; `W_{t_i+t_j}` | `[1,1,1,1]`; pairs `(01,02,03,12,13,23)=(1,1,28,1,27,14)` | `[1,1,1,1]`; pairs `(1,1,15,1,3,17)` |
| Fixed `M_J` bases `W_{J e_i}`; `W_{J e_i+J e_j}` | `[1,28,1,28]`; pairs `(15,1,13,13,28,11)` | `[1,18,1,18]`; pairs `(18,1,17,17,10,18)` |
| Direct gate solution / ball sum | `x=2`: `Omega=7`; all other 12 `x` give `0`; sum `7` | `x=2`: `Omega=15`; all other 12 `x` give `0`; sum `15` |

The script checks the rank-4 covariance `W_{Jv}=M_J(v)W_v` on a small vector set, verifies annihilation of all columns, verifies the `C_b` composition identity, and verifies every fixed base is nonzero. The endpoint chains arise from the published base-`Y` digit split (each even base-`Y` digit `c` split into `(c-1)+1`); for j=1728 the two `J,-1` place-0 steps and the `J,-3` place-1 step are all negative odd J increments, and the place-1 step contributes the nontrivial scalar quotient `C_3`. The j=0 chain has one negative odd J step `-3` at place 1 with `C_3`.

---

## 2. Complete affine-index term list

For `v(x)=v_0+x d_0=(x,0,-1,0)`, with prefix `T_h=(u_h,w_h)` and `Jv(x)=(0,x,0,-1)` (true for both j=1728 and j=0), the basic affine indices are
\[
T_h v(x)+e_1=(1+u_h x,\; w_h x,\; -u_h,\; -w_h),\qquad
T_h v(x)+2e_1=(2+u_h x,\; w_h x,\; -u_h,\; -w_h).
\]
Hence every Ward-telescope term is a product of ordinary nets at affine indices, scalar quotients `C_{b,affine(x)}`, and external fixed-base monomials with integer-valued quadratic exponents in `x`. The telescope used is the regularized generalized matrix gate
\[
\Omega_{\rm CM}(v)=\sum_{h=0}^{t-1}\Gamma_h(v)\,
C_{|d_h|,v}\,W_{(T_{h+1}+T_h)v+2e_1}
\prod_{\substack{0\le j\le t\\ j\ne h,h+1}} W_{T_jv+e_1}^{\,2},
\]
with `Gamma_h=1` for scalar steps and `M_J(d_h v)` for J-steps. For the `J` step at actual increment `a=d_h Y^{place}`,
\[
M_J(w)=\Big(\prod_{i} W_{J e_i}^{A_i(w)}\prod_{i<j}W_{J e_i+J e_j}^{w_iw_j}\Big)\beta^{1-D(w)},
\quad w=a\,v(x),
\]
with `A_i(w)=2w_i^2-w_i sum_k w_k` and `D(w)=sum_i A_i(w)+sum_{i<j} w_iw_j`; all exponents are quadratic polynomials in `x`. The quotient is factored by Zhang's composition identity:
\[
C_{|a|Y^{place},v}=C_{|d|,Y^{place}v}\prod_{\ell=0}^{place-1}C_{Y,Y^\ell v};
\]
in both fixtures the only nontrivial factor is `C_3` at `v(x)`. `C_3` is kept as a normal-form scalar quotient factor (not re-expanded into its degree-4 division-polynomial monomials).

After the unimodular column change `T_cols` (`R'_{j}=R_{t_j}`), every old affine index `a(x)` is written `a(x)=T_cols theta(x)` with `theta(x)=T_cols^{-1}a(x)` affine integral. Zhang's change-of-variables formulas give
\[
W_{a(x)}=\mathcal J(\theta(x))\,\widetilde W_{\theta(x)},\qquad
C_{b,a(x)}=\mathcal J(\theta(x))^{b^2-1}\,\widetilde C_{b,\theta(x)},
\]
\[
\mathcal J(\theta)=\prod_{k=1}^{4}W_{t_k}^{A_k(\theta)}
\prod_{k<l}W_{t_k+t_l}^{\theta_k\theta_l}.
\]
All `\mathcal J` factors and the old `M_J` factor are combined into external monomial bases `c^{Q(x)}` with quadratic integer exponents in `x`. The complete generated term list is printed verbatim in `c12_gate_lift_output.txt` under `TERM LIST` for both curves: every term shows its step data, all old and new ordinary-net affine indices and multiplicities, old and new quotient factors, and **every** external monomial label, base value and quadratic exponent (trivial bases of value 1 are retained so the list is complete).

Summary of the affine-index terms (bases/exponents complete in the output):

| Curve | Term | Step `(type, actual, sign)` | New ordinary-net affine indices `(multiplicity)` | New quotient factors |
|---|---|---|---|---|
| j=1728 | `h=0` | `I,+1,+1` | `(2+x,0,-1,0)^1; (x,-x,-1,1)^2; (-1+x,-2x,-1,2)^2; (-4+x,-5x,-1,5)^2` | none |
| j=1728 | `h=1` | `J,-1,-1` | `(1+2x,-x,-2,1)^1; (1,0,0,0)^2; (-1+x,-2x,-1,2)^2; (-4+x,-5x,-1,5)^2` | none |
| j=1728 | `h=2` | `J,-1,-1` | `(-1+2x,-3x,-2,3)^1; (1,0,0,0)^2; (1+x,0,-1,0)^2; (-4+x,-5x,-1,5)^2` | none |
| j=1728 | `h=3` | `J,-3,-1` | `(-5+2x,-7x,-2,7)^1; (1,0,0,0)^2; (1+x,0,-1,0)^2; (x,-x,-1,1)^2` | `(3,(x,0,-1,0))` |
| j=0 | `h=0` | `I,+1,+1` | `(2+x,0,-1,0)^1; (-2+x,-3x,-1,3)^2` | none |
| j=0 | `h=1` | `J,-3,-1` | `(-1+2x,-3x,-2,3)^1; (1,0,0,0)^2` | `(3,(x,0,-1,0))` |

Term counts: Ward terms `4` (j=1728) / `2` (j=0); old/new ordinary-net factors `16/16` and `4/4`; nontrivial quotient factors `1` each; external monomial entries max `21` per term (`10` from column change alone; J terms add `11` `M_J` entries: `4+6+1` bases); total external entries `73` / `31`; max absolute quadratic exponent coefficient `120` / `36`; max absolute evaluated exponent over the ball `2736` / `864`.

---

## 3. Lifted sphere-style reconstruction and comparison

Stages are sequential; any main assertion failure would print the first mismatch and exit. No mismatch occurred.

1. **Direct gate (enumerated reference).** Direct evaluation of `\Omega_{\rm CM}(v(x))` using the confluent determinant `W_v` and raw division-polynomial `C_{b,v}` on the old paired columns gives `Omega(x)!=0 iff R_v=O` at all `13/13` `x`, with unique solution `x=2` and values `7` / `15`.
2. **Old-column compiled term list (field).** Evaluating the affine term list in `F_p` matches the direct gate **term-by-term** (`52/52` j=1728, `26/26` j=0), including all `C_b` composition identities (`52/52`, `26/26`), and summed `13/13`. Individual intermediate `p_h=0` events are handled with no division (see controls).
3. **Column change (field).** Evaluating the same term list with the new columns `R'` and the combined change-of-variables external monomials matches the old term values **term-by-term** (`52/52`, `26/26`) and summed `13/13`.
4. **Lifted ring stage.** Ring `R_lift = Z/M_0 Z`, `M_0=p^3` (`24389` j=1728, `6859` j=0), corresponding to `e=2`, `D_w=p^2`, `D'=1` from the two-level cleared shell fixture below. Each nonconstant compiled factor (new net value, new `C_3` value, each external fixed base) is lifted canonically from `F_p` to `R_lift`, and term products are formed in `R_lift`. Each lifted term reduces mod `p` to its field value (`52/52`, `26/26`), and `F_lift(x) mod p = Omega_direct(x)` `13/13`. At the 12 non-solutions, `F_lift(x)` is a nonzero multiple of `p` (nonunit); values are printed in the output (e.g. j=1728 `F_lift(-6)=17719`, `F_lift(2)=181 mod 24389`; j=0 `F_lift(2)=34 mod 6859`).
5. **Cleared shell table fixture (surrogate).** Two independent levels, each with 3 tuples of cleared weights `a=(1,(p-1)/2,(p-1)/2)` obtained from rational weights `c=(1/p,(p-1)/(2p),(p-1)/(2p))`; per-level sum `a = p`, two-level sum `p^2=D_w`. The `9` products per outer `x` are all nonzero mod `p` and **none is individually divisible by `p`** (`0/9`), yet their sum is `p^2`; verified for all `13/13` `x`.
6. **Node evaluation / interpolation / late division.** With `E(x)=x+6 in [0,12]` and
   \[
   \widehat H(t)=\sum_{x\in[-6,6]}\sum_{i,j=0}^{2}a_i a_j F_{\rm lift}(x)\,t^{E(x)}\in R_{\rm lift}[t],
   \]
   the 13 interpolation nodes are `lambda=1..13` (distinct nonzero mod `p`; all `78/78` node differences are units). All `13/13` interpolation node values are nonzero nonunits in `R_lift` (divisible by `p^2`; e.g. `lambda=1` gives `5887` / `5415`; failure of ring inversion is checked), and shell products were explicitly enumerated for every node (`117` products per node; **`1638`** shell-product evaluations including the extra check node `lambda=14`). Extra check `lambda=14` matches the interpolated polynomial. The interpolated power-basis coefficients are
   - j=1728: `[0,0,0,0,0,0,0,0,5887,0,0,0,0]` mod `24389`,
   - j=0: `[0,0,0,0,0,0,0,0,5415,0,0,0,0]` mod `6859`.
   Every coefficient (`13/13`) is divisible by `p^2`; integer late division by `p^2` and reduction mod `p` gives `[0,...,0,7,0,...,0]` and `[0,...,0,15,0,...,0]`, matching the direct gate vector **13/13** and the direct ball sum (`H_can(1)=7` / `15`). Actual interpolated degree is `8`; the synthetic truncation/degree bound recorded is `K=12` (`13` coefficients). No Fourier/damping stage was instantiated, so the actual frequency-tuple count is **`N_f=0`** (direct exact shell sum; recorded surrogate).

---

## 4. Controls

All controls were run per curve. The main-path assertions stop at the first mismatch (none occurred); each deliberate control reports its mismatch count and asserts that the broken variant fails (or records the documented invariance/isomorphism cases explicitly).

| Control | What was done | Measured outcome (per curve) |
|---|---|---|
| Zero intermediate factor | Fixture has `p_h=W_{T_h v+e_1}^2=0` at non-solution `x`; direct and compiled gates both pass through the zero without inverting it. Also neutralized `p_h -> 1` in the direct gate. | j=1728 events `(x,h)=(-4,3),(1,1),(4,2)`; zero noninvertible; neutralizing changes gate at `2/13` `x`. j=0 event `(1,1)`; zero noninvertible; `p_1=0`; for `t=2` the sole intermediate `p_1` is excluded from both telescoping terms, so neutralization changes `0/13` (recorded explicitly). |
| Wrong i / phi action | (a) replace `beta` by `-beta` only in the `M_J` external monomial; (b) use conjugate `phi_wrong` in the changed columns `(P,phi_wrong(P),Q,P+phi_wrong(Q))` while keeping the correct term list/external bases; (c) a fully consistent conjugate-phi fixture with conjugate oriented Frobenius endpoint `T_wrong`. | (a) `0/13` gate, `0/52`/`0/26` term mismatches: invisible on this scalar slice because `D_w` is always odd, so `1-D_w` is even. (b) j=1728 wrong columns `[(22,22),(7,26),(20,23),(20,6)]` hit an opposite-pair `x`-collision (inadmissible) and give **`1/13` gate, `42/52` term mismatches**; j=0 wrong columns `[(4,3),(6,3),(18,18),(8,1)]` give **`12/13` gate, `24/26` term mismatches** — fails as required. (c) consistent conjugate fixture is an isomorphic relabeling (`0/8` annihilation failures, `0/13` support failures, `0/16` wrong-T column failures), recorded as non-failing. |
| Deliberately broken external monomial `M_J` | (i) omit all `MJ.*` external entries (`M_J -> 1`); (ii) add `+1` to the constant term of the `MJ.beta` exponent (multiply `M_J` by `beta`). | (i) j=1728 **`7/13` gate, `18/52` term** mismatches; j=0 **`12/13` gate, `12/26` term**. (ii) j=1728 **`10/13` gate, `32/52` term**; j=0 **`12/13` gate, `12/26` term**. |
| Wrong `c/kappa` normalization | Replace raw `C_3` (from `psi_3` with leading coefficient `kappa=3`) by the monic normalization `C_3/3` without the compensating `kappa` front, i.e. omit the `kappa=3` normalization. | j=1728 **`10/13` gate, `10/52` term** mismatches; j=0 **`12/13` gate, `12/26` term** mismatches. |
| Nonunit node / lift | All node values are nonzero nonunits in `R_lift` and are never inverted; node differences are units. Lift controls: add `p` consistently to `F_lift(2)` on all shell copies (equivalent to changing the lift by `p`); versus change one redundant shell copy's lift by `+p` only. | Consistent shift changes `\widehat H` by `p^2*p=p^3=0 mod M_0` (invisible). Inconsistent lift on one redundant shell copy leaves `1/13` interpolated coefficients not divisible by `p^2` (index `e=8`, the `x=2` coefficient), so reconstruction would stop there. Node value inversion fails (`gcd` with `M_0` is `p^2`). |

Additional note: the `9` cleared shell products are not individually divisible by `p` (`0/9`), so clearing the common `p^2` denominator cannot be done termwise; the exact `9`-tuple sum is divisible by `p^2`, as required for late coefficientwise division.

---

## 5. Counts, calls, bytes, time, largest intermediates

| Quantity | j=1728 (`p=29`) | j=0 (`p=19`) |
|---|---:|---:|
| Radius-1D ball / `x` values (`N_nodes` separate) | `[-6,6]`, 13 values | `[-6,6]`, 13 values |
| Interpolation nodes / extra check node | 13 (`lambda=1..13`) + 1 (`14`) | 13 + 1 |
| `K` (t-degree bound, 13 coefficients) / actual degree | `12` / `8` | `12` / `8` |
| `N_f` (actual Fourier frequency tuples) | `0` (no Fourier/damping stage; surrogate) | `0` (no Fourier/damping stage; surrogate) |
| Shell-table tuples per outer `x` / shell products per node | `9` / `117` | `9` / `117` |
| Shell product node evaluations (13+1 nodes) | `1638` | `1638` |
| Term-node operations (13 interpolation nodes) | `6084` | `3042` |
| Ward terms / old-new ordinary-net factors | `4` / `16,16` | `2` / `4,4` |
| Nontrivial quotient factors total (`C_3`) | `1` | `1` |
| External monomial entries per term (max) / total | `21` / `73` | `21` / `31` |
| `W` calls / hits / misses, old net | `398 / 283 / 115` | `190 / 126 / 64` |
| `W` calls / hits / misses, new net | `455 / 360 / 95` | `143 / 100 / 43` |
| `C` calls / hits / misses, old / new net | `52/39/13` ; `26/13/13` | `52/39/13` ; `26/13/13` |
| Max `||index||_1` old / new | `65 / 68` | `37 / 36` |
| Max `||index||_inf` old / new | `42 / 42` | `18 / 18` |
| Max abs quadratic exponent coefficient / evaluated exponent | `120 / 2736` | `36 / 864` |
| Ring modulus `M_0=p^3` / `D_w=p^2` | `24389 / 841` | `6859 / 361` |
| Max raw interpolation product (arbitrary int) | `551,984,463` | `39,143,952` |
| Max lifted `F_lift` representative | `22,736` mod `24389` | `6,783` mod `6859` |
| Wall time (curve stage incl. controls) | `~13.4 s` | `~4.3 s` |
| Total runtime saved | `16.5 s` (assertions 421/0) | (same run) |
| Peak tracemalloc memory | `458,428 bytes = 0.437 MiB` | (global peak) |

Charged enumerated stages: direct gate `13` x-values; old/new compiled field term evaluations `13*(4 or 2)` each; lifted term evaluations `13*(4 or 2)`; shell-table node sum `14*13*9=1638` shell products; interpolation `13` nodes + `1` extra check; controls add additional direct/field evaluations (including the wrong-i fixture's `W` computations). These are tiny-fixture measurements only and are **not** Zhang asymptotic costs: no auxiliary-prime CRT calls, no Fourier/damping windows, no Gaussian sums, no outer sphere families, and no target descent are instantiated.

---

## 6. What is genuine, what is surrogate, and what remains to Zhang §8

### Genuine algebraic/arithmetic pieces actually exercised

- Real ordinary j=1728 and j=0 curves over small prime fields with squarefree odd prime subgroup, explicit CM endomorphism `phi`, differential orientation `A+B beta=0`, `dT=-1`, and `T=pi-1` annihilation of paired columns.
- Rank-4 paired columns `(P,phi(P),Q,phi(Q))`, scalar search slice `v(x)=(x,0,-1,0)`, direct confluent-determinant net `W_v` and regularized quotient `C_{b,v}` from `nets.tex`.
- Ward-telescope generalized matrix gate with base-`Y` chain, **negative odd J increments**, nontrivial scalar quotient `C_3` via the composition identity, and external rank-4 `M_J` monomial (fixed `W_{J e_i}`, `W_{J e_i+J e_j}`, `beta`) with quadratic exponents.
- Unimodular **column change** with Zhang's `\mathcal J` and `C_{b,Tv}=\mathcal J^{b^2-1}\tilde C_{b,v}` formulas, tested term-by-term.
- Exact cleared rational shell weights with characteristic denominator `p^2`, shared lifts, interpolation at unit nodes, exact integer coefficientwise late division by `p^2`, and reduction mod `p`, including nonunit node values, zero intermediate factors, and nonunit lifted values.

### Explicitly surrogate / reduced stages

1. **1-D ball instead of Zhang's multidimensional digit sphere.** `x in [-6,6]` is 13 enumerated integers (chosen because `r=13`, so it is a complete residue system). No multi-digit carry/sphere geometry, centers, or isolation lemma instance is built; the outer sum is enumerated.
2. **Synthetic separated polynomial in `t`.** Assigning `E(x)=x+6` and forming `\widehat H(t)=\sum_x(\text{shell void})(\text{compiled value})t^{E(x)}` is a reduced C11-04-style encoding of the 13 gate values. It is not obtained from an actual branch/parity substitution `S(t)` and does not exercise `W_\epsilon(S)`, slope/reflection differences, or a top-ball table.
3. **Reconstructed shell fixture.** The two-level cleared table `a=(1,(p-1)/2,(p-1)/2)` with rational weights `c=(1/p,(p-1)/(2p),(p-1)/(2p))` is a deliberately chosen reduced rational solution satisfying per-level sum `p` and two-level sum `p^2`; it is not the real Lemma 6.1 shell system/counts for these curves or secp256k1, and integral alternatives may also exist in the toy. Its role is to exercise a genuine `p^e` denominator, redundant shell copies, shared lifts, and late division.
4. **Direct exact shell sum; `N_f=0`.** No finite Fourier inversion, damping Gaussian, interval arithmetic, frequency tuple product, or auxiliary-prime/CRT evaluation is instantiated. The exact tiny ring sum replaces the paper's §8 arithmetic evaluator.
5. **Canonical scalar lifts of net/quotient/base values.** Every field net value, quotient value and external base is computed by enumerated `W` calls in `F_p` and then lifted canonically to `Z/p^3 Z`; no elliptic curve over `R_lift` is constructed, no lifted points/Tate units are built, and `C_3` stays a normal-form quotient factor (not expanded into its five division-polynomial monomials).
6. **Control caveats.** The wrong-`i` control (b) for j=1728 makes the wrong new columns inadmissible (opposite pair); it still exhibits mismatch, but part of the failure is inadmissibility. Control (a) (`beta -> -beta` in `M_J` only) is invisible on this scalar slice because `1-D_w` is even; it is recorded rather than claimed as a failure. The fully consistent conjugate-`phi` fixture is isomorphic and also does not fail; the required wrong i/phi failure is demonstrated by the inconsistent column-change action (b). For j=0 the sole intermediate `p_1=0` is excluded from both telescoping terms (`t=2`), so neutralizing it is invisible; the zero factor is still present and noninvertible, and j=1728 has zero factors that do affect terms.

### Not established / remaining to true Zhang §8 Tate/theta evaluator

The script does **not** implement the Tate degeneration/theta unit construction, elliptic-net branch polynomial `W_\epsilon(S)`, actual separated-sum tables, parity substitution, top ball, windows, finite Fourier/damping Gaussian evaluation, auxiliary-prime CRT, order stage, search over sphere families, target extraction/descent, or any secp256k1-sized computation. It establishes **tiny-instance interoperability of the paired CM gate's affine normal form, column change, `C_3`/`M_J` external monomials, and a reduced lifted-ring interpolation/late-division reconstruction** (with the genuine exact algebra listed above). It does not verify Zhang's Theorem 1.2 framework or the full §8 Tate/theta evaluator.

**Non-claims:** no new covariance formula, no new leading constant, no `O(n^{1/3})` algorithm, no practical ECDLP speedup, no generic-curve improvement, no machine-checked proof. Conditional on Zhang's framework, the published `sqrt(6)` statement is unchanged; this note adds no new asymptotic or practical claim.

---

## 7. Reproducibility

From `workspace`:

```text
python -u c12_gate_lift_toy.py > c12_gate_lift_output.txt
```

Standard library only, deterministic (no randomness), saved run **16.5 s**, **421 assertions passed, 0 failed**. The script stops at the first main-path mismatch via `check(...)`; controls are separately evaluated and their expected mismatch behaviour is asserted/recorded. Saved output includes the complete term lists, all intermediate values, columns, bases, node/shell counts, controls, memory, and timing. Only the three listed deliverable files were created.
