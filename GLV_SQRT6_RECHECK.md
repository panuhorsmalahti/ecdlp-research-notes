# Fresh adversarial recheck: GLV/CM routes to `L[1/2, sqrt(6)]` in Zhang's algorithm

**Deliverables:** this file, `glv_sqrt6_recheck_toy.py`, `glv_sqrt6_recheck_output.txt`. No existing file was modified.  
**Primary sources re-read:** Zhang official TeX `search.tex`, `nets.tex`, `arithmetic.tex`, `tate.tex`, `shells.tex`, `cost.tex`, `lifting.tex`, `windows.tex`; `PAPER_HILLCLIMB_IMPROVEMENTS.md`; `MACHINEFI_SQRT6_AUDIT.md`; `CODEX_NEXT_IDEAS_10.md` Idea 17; `RESEARCH_LOG.md` §§296/304/323.

---

## 0. Bottom line (fresh verdict)

| Route | Verdict |
|---|---|
| Naive GLV claim "use two half keys, so halve `d` in `n^{d/2}`" | **INVALID as a proof.** Two half-key coordinates restore full `n`-bit entropy, full digit count `a`, and the same center count. Halving a scalar chain at fixed `Y` loses scalar coverage (`Y^{d/2}<2^n`); restoring coverage doubles `log Y`, returning to `sqrt(12)`. |
| MachineFi note's stated `min_alpha(6 alpha + 1/(4 alpha))=sqrt(6)` | **Still a gap in that writeup.** Its covariance theorem alone does not construct a shorter gate/quotient chain, nor explain why two half-key gates share work. |
| **New, different CM/Frobenius matrix-annihilator chain on `j=0` (and `j=1728`) curves** | **VALID PROVEN IMPROVEMENT found in this recheck.** Using paired columns `(P,phi(P),Q,phi(Q))`, the endpoint matrix `T=pi_p-1=A I+B J` has coefficients of height `O(sqrt p)=2^{n/2}`, not `2^n`. Expanding only `A,B` in base `Y` gives max place `m~d/2`. A generalized Ward gate telescopes over scalar `I` and `J` steps, and every step quotient is an ordinary **scalar** theta quotient `C_{b,v}` times an external fixed-base monomial. Thus `h1<=d/2+O(1)` while coverage, entropy, and all `Y`-powers are unchanged. Result: `T<=D*(Y^10+Y^6 n^{d/4})`, optimized at `d~sqrt(24 n/log2 n)` to **`sqrt(6)`**. |
| Practical/ECDLP consequence | None beyond the claimed asymptotic constant for this special family. Still `L[1/2]`, no `O(n^{1/3})`, no practical secp256k1 break. Generic curves without a known small-degree `F_p`-rational CM endomorphism remain at the published `sqrt(12)` route. |

The rest of the report gives the exact derivation, the route-by-route audit, the precise new theorem/proof sketch, and the toy numbers/checks.

---

## 1. Exact definitions, parameter dependencies, and optimization

### 1.1 Zhang's parameters

From `search.tex` (4.1) and `introduction.tex`:

\[
n=3+\lceil\log_2 q\rceil,\qquad
a=\lceil\sqrt n\rceil,\qquad
d=\left\lceil\sqrt{\frac{12n}{\lceil\log_2 n\rceil}}\right\rceil,\qquad
g=\lceil a/d\rceil,
\]
\[
A_{\rm rad}=2^{\lceil n/(2a)\rceil},\qquad
B=A_{\rm rad}^2+1,\qquad
Y=B^g .
\]

Consequences used throughout:

* `B` is odd; `B^a>2^n`; `Y^d=B^{gd}>=B^a>2^n`; `gd>=a`; `gd<a+d`.
* `log2 B=n/a+O(1)`, `log2 Y=n/d+O(sqrt n)` (more precisely `log2 Y=g log2B`; the ceiling error in `gd-a` is `O(n/a+gd)=O(sqrt n)` when `d<=a`).
* In the search sphere:

\[
 i=C+\operatorname{val}(x),\quad
 \operatorname{val}(x)=\sum_{j=0}^{k_0-1}B^j x_j,\qquad
 x\in\mathbb Z^{k_0},\quad \|x\|_2^2=J\le J_*=\frac{a(B-1)^2}{4},\quad 0\le k_0\le a .
\tag{1.1}
\]

  A balanced base-`B` digit vector has `|x_j|<B/2`; the box `{ |x_j|<= (B-1)/2 }` has `B^{k_0}` values (about `2^n` when `k_0=a`), and the ball of radius `sqrt(J_*)` contains that box. The base-`B` digit dimension is `k_0<=a=O(sqrt n)`; total scalar entropy is `n` bits, not `a` or `d`.
* The odd scalar `M` (order/block annihilator of the columns) satisfies `M<2^n`; its base-`Y` expansion has at most `d` places. Splitting even digits into `(c-1)+1` gives at most `2d` chain steps; in `search.tex` (5.1)/(4.6) an expression has
  \[
  h_0\le4d-1 \quad\text{ordinary nets},\qquad h_1\le d\quad\text{small quotients }C_{b_\nu,w_\nu(x)},\quad b_\nu\le Y .
  \]
  Each quotient `C_{b,w}` contributes one direction condition/cone expansion, hence after separating a signed difference, **at most `h_1` affine intervals**. This is the sole origin of the local `n^{d/2}` factor.

### 1.2 Which parameter is which

| Symbol | Depends on | Meaning |
|---|---|---|
| `n` | `q`: `n=3+ceil log2 q` | Total bit length of field/group/scalar entropy; `M<2^n`. Does **not** mean `log2 n` in the interval exponent. |
| `a` | `n`: `~sqrt n` | Bound on digit-vector dimension `k_0`; controls radix `B~2^{n/a}`, the norm bound `J*=a(B-1)^2/4`, and the number of digit variables `O(a+gd)`. |
| `k_0` | actual sphere center; `<=a` | Number of digit coordinates in the base-`B` expansion of the unknown scalar (or of both GLV coordinates, total dimension `a`). |
| `d` | `n/log2 n`: `~sqrt(n/log2 n)` | Chain length parameter: number of base-`Y` digits of `M` in the baseline, max number of small quotient factors `h1<=d`, and interval count in the local window bound. Also controls `log2 Y~n/d`. |
| `g` | `a/d~sqrt(log2 n)` | Number of base-`B` places grouped into one base-`Y=B^g` digit; `gd~a`. |
| `Y` | `d`: `log2Y~n/d` | Outer/local radix for the annihilator chain. Write `Y=2^X/alpha`. |

For `X_n=sqrt(n log2 n)`, set

\[
d\sim\alpha\sqrt{\frac{n}{\log_2 n}},\qquad
\alpha\in(0,\infty).
\tag{1.2}
\]

Then

\[
\frac{\log_2 Y}{X_n}\longrightarrow\frac1\alpha,\qquad
\frac{d\log_2 n}{2X_n}\longrightarrow\frac\alpha2.
\tag{1.3}
\]

### 1.3 Exact optimization

Zhang's clock (`cost.tex` (10.5)) is

\[
T\le D_*\bigl(Y^{10}+Y^6 n^{d/2}\bigr),\qquad \log_2D_*=o(X_n)\ \text{(in fact }O(\sqrt n)\text{)} .
\tag{1.4}
\]

The exponents are: outer `Y^8` record work times live space `Y^2` gives `Y^{10}`; node calls `Y^2` times local `Y^4 n^{d/2}` gives `Y^6 n^{d/2}`. Taking logs and using (1.3):

\[
\limsup\frac{\log_2 T}{X_n}\le
\max\left\{\frac{10}{\alpha},\ \frac6\alpha+\frac\alpha2\right\}.
\tag{1.5}
\]

The second term `f(alpha)=6/alpha+alpha/2` satisfies `f'(alpha)=-6/alpha^2+1/2`, so its unique minimum is at `alpha=sqrt(12)` with value `sqrt(12)`. At `alpha=sqrt(12)`, the outer term is `10/sqrt(12)=5/sqrt3≈2.88675<3.46410=sqrt(12)`, hence strictly inactive; there is an outer slack of `2/sqrt12=1/sqrt3≈0.57735` normalized units. Thus `sqrt(12)` is the exact optimum for `(P_out,P_loc,q)=(10,6,1/2)`.

### 1.4 What changes give `sqrt(6)`?

General exponent model: `T<=D*(Y^{P_out}+Y^{P_loc} n^{q d})` gives normalized bound

\[
\max\left\{\frac{P_{\rm out}}{\alpha},\frac{P_{\rm loc}}{\alpha}+q\alpha\right\}
\tag{1.6}
\]

and minimum piecewise as in `PAPER_HILLCLIMB` §2.1. For baseline `(10,6,1/2)`:

* Halving the **interval exponent** `q:1/2 -> 1/4` (i.e. replacing `h1<=d` intervals by `h1<=d/2` intervals while **preserving** `Y`, coverage, and all outer/local `Y` powers) gives
  \[
  \min_\alpha\max\left\{\frac{10}{\alpha},\frac6\alpha+\frac\alpha4\right\}
  =\sqrt6\quad\text{at }\alpha=\sqrt{24},
  \]
  with outer term `10/sqrt24=2.04124<2.44949=sqrt6`, also inactive. This is what the new CM matrix gate proves.
* Saving one local `Y` (`P_loc=5`) alone gives at best `sqrt(10)` (outer `10` ties at `alpha=sqrt10`), not `sqrt6`. To reach `sqrt6` by `P_loc` alone with `q=1/2` one needs `P_loc=3` and `P_out<=6`; `P_loc=4` alone gives `10/sqrt12=2.88675`. Reducing outer `P_out` alone is useless while `P_out<=12`.
* **Halving chain `d` while leaving `log Y` unchanged** is not a valid operation unless one has a different annihilator/chain object that genuinely covers the same group with max place `d/2`. For a scalar `M`, fixed `Y` and `d/2` digits cover only `Y^{d/2}<2^n`. If one raises `Y` to restore coverage, `log Y` doubles, which is `alpha_eff=alpha/2` in (1.5)/(1.6), giving the same `sqrt12`:
  \[
  \min_{\alpha>0}\left(\frac{12}{\alpha}+\frac{\alpha}{4}\right)=\sqrt{12},
  \qquad \text{with outer } \frac{20}{\alpha}<\sqrt{12}\text{ at }\alpha=4\sqrt3.
  \]
  The CM route below does not halve a scalar chain: it replaces the scalar annihilator `[r]` by an **endomorphism matrix** `T=pi_p-1` whose Eisenstein coefficients have height `sqrt r=2^{n/2}` while its matrix still annihilates the entire rational subgroup. That genuinely gives max base-`Y` place `~d/2` with unchanged `Y`.

---

## 2. Route-by-route audit

### 2.1 Baseline (for comparison)

Rank 1/2 scalar net on `P` or `(P,Q)`, index `v=(i,-1)` (or `i`). Scalar annihilator `M` must be a multiple of `r`; for prime order, least positive is `r~2^n` (or any `<2^n` odd multiple). Base-`Y` max place `d-1`, so `t<=2d`, `h0<=4d-1`, `h1<=d`, `q=1/2`, `P_out=10`, `P_loc=6`, optimum `sqrt12`.

### 2.2 (a) Scalar GLV recoding `x=u+v lambda`

On secp256k1, `phi(P)=[lambda]P` on the prime-order group (`lambda^2+lambda+1=0 mod r`); `End_Fp(E)=Z[phi]`. Any residue mod `r` has a short representative `u+v lambda` with `u,v=O(sqrt r)`. There are two lattice basis vectors of length `~sqrt r` (`m0,m1` etc), and `u,v` each have `~n/2` bits.

Cost tracking:

* **Entropy:** `(u,v)` box area `~r~2^n`; total entropy remains `n` bits, never `n/2`.
* **Digit variables:** base `B` needs `k_u~n/(2 log B)` and `k_v~n/(2 log B)`, total `k_u+k_v~a`. One can pack as total `k_0<=a`; `J*` total remains `a(B-1)^2/4`; sphere/Gaussian dimension remains `O(a)`.
* **Centers:** number of center tiles is `(sqrt r/B^{k_u})(sqrt r/B^{k_v})=r/B^{k_u+k_v}=2^n/B^{k_0}`, identical exponent to the one-coordinate case.
* **Annihilator/gate:** Zhang's Proposition `proposition:gate` uses a **scalar** `M` with `[M]R_j=O` for every column `R_j`. For columns `P,phi(P),Q`, any such scalar `M` is divisible by `r` (since `P` has order `r`), so `M>=r` and `h1<=d` still. Separate `u`- and `v`-gates would have to be multiplied/summed to enforce `[u]P+[v]phi(P)=Q`; the indicator is coupled, not a product of independent scalar gates. Evaluating two chains costs the product (or two evaluations per candidate), adding interval counts and never reducing `n^{d/2}`.
* **Conclusion:** GLV recoding alone changes hidden `D*`/constant factors only. `q=1/2`, `sqrt12` remains.

### 2.3 (b) Rank-3 net on `P,phi(P),Q` with `v=(u,v,-1)`

Add `phi(P)` as a third column and index vector `v=(u,v,-1)`. Tracking:

* `W_v` still has zeros iff `[u]P+[v]phi(P)-Q=O`. Total entropy `n`, digit dimension total `a`, `J*`, centers unchanged.
* Proposition `proposition:gate` still needs a scalar `M` killing all three columns. `rP=O`, `r phi(P)=O`, `rQ=O`, and no smaller positive scalar kills `P`; so `M>=r`, `h1<=d`.
* Rank 3 alone does not lower `h0` or `h1`; the telescoping identity uses ordinary nets at indices `A_h v+e`, one per chain endpoint. Number of quadratic variables in the window is hidden in `D*` and only changes polynomially.
* It also blocks the valid CM shortcut: the action `J` of `phi` on the index lattice is closed on a pair `(P,phi(P))`, but on `(u,v,-1)` it produces a `phi(Q)` coefficient. Without the fourth paired column `phi(Q)`, `W_{Jw}` cannot be identified via the paired-column covariance identity while leaving the target coefficient intact.
* **Conclusion:** Rank 3 alone gives no leading gain; rank 4 paired columns are the right object for the valid route (they add only a constant rank, absorbed in `D*` and `h0` constants).

### 2.4 (c) Endomorphism/CM symmetry shortening the chain/annihilator — VALID ROUTE

This is the nontrivial salvage. Details and proof in §4. Summary of cost tracking:

* Work with paired columns `R=(P,phi(P),Q,phi(Q))` for the log search (and `(P,phi(P))` for order search), with index `v=(u,v,-1,0)`.
* Let `pi_p` be the `p`-power Frobenius. For an ordinary `j=0` curve with `p≡1 mod 3`, `Z[phi]` is the full endomorphism ring over `F_p`; write
  \[
  \pi_p=A+B\phi,\qquad A^2-AB+B^2=p,\quad 2A-B=t=p+1-\#E(F_p).
  \]
  The orientation (one of the two conjugate roots) is selected by testing `[A]P+B\phi(P)=O` on one point; then `A,B=O(sqrt p)=O(2^{n/2})`.
* The element `alpha0=\pi_p-1=(A-1)+B\phi` acts as zero on every `F_p`-rational point, hence on all columns `P,phi(P),Q,phi(Q)`. On the index lattice it acts by the integer matrix
  \[
  T=(A-1)I+BJ,
  \]
  where `J` is the integer block matrix representing multiplication by `phi` on each pair. So **`T v` lies in the kernel for every index `v`**, even though no scalar `<r` annihilates the columns.
* **Height:** `|A|,|B|=O(sqrt p)`, so the base-`Y` digit expansion of each coefficient has at most `m~ (n/2)/\log_2Y = d/2` places, not `d`. We do **not** need to factor `alpha0` or build a non-scalar division polynomial quotient `C_{alpha0,v}`. Instead expand `A-1` and `B` separately in base `Y`; every chain increment is a pure scalar matrix `d_j I` or pure `d_j J` (with `d_j=odd digit * Y^j` after splitting even digits). Total odd steps `t<=4m+O(1)~2d`, same as baseline, so `h0=2t-1<=4d+O(1)` remains `O(d)`. Max place per step is `j<=m-1~d/2`, and each pure scalar/J step quotient decomposes as
  \[
  \frac{W_{d_j I v}}{W_v}=C_{|d_j|,v},\qquad
  \frac{W_{d_j J v}}{W_v}=M_J(d_jv)\,C_{|d_j|,v},
  \]
  \[
  C_{|d_j|,v}=C_{|a|,Y^j v}\prod_{l=0}^{j-1}C_{Y,Y^l v},
  \qquad\text{at most }j+1\le m\sim d/2\text{ scalar quotients per term.}
  \]
  `M_J(w)` is a product of **fixed nonzero field bases** raised to integer quadratic exponents in `w`; it becomes an allowed external factor `c_rho^{Q_rho(x)}` in Zhang (4.6), not an interval and not a non-scalar quotient.
* **Variables/costs:** Total digit entropy remains `n`; digit dimension total `a`; `J*=a(B-1)^2/4`; centers `2^n/B^{k_0}`; Gaussian dimension `O(a+gd)`; rank increases from 2 to 4 (constant, hidden in `D*` and `h0` constants). The max number of small quotient factors per separated term is `h1<=m~d/2`, so **intervals `<=d/2`**, local exponent becomes `n^{d/4}`, while the `Y` powers remain `P_out=10`, `P_loc=6`.
* **Optimization:** with `d~alpha sqrt(n/log n)` and `Y` defined as before,
  \[
  T\le D_*\bigl(Y^{10}+Y^6 n^{d/4}\bigr),\qquad
  \limsup\frac{\log_2T}{X_n}\le\max\left\{\frac{10}{\alpha},\frac6\alpha+\frac\alpha4\right\}.
  \]
  At `alpha=sqrt(24)`, i.e. `d=ceil sqrt(24 n/ceil log2 n)`, this is `sqrt(6)`; outer term `10/sqrt24≈2.041<2.449` is inactive.

### 2.5 (d) Radix/dimension/center changes for two half coordinates

Suppose one changes internal radix `B_1` instead of `B`, or uses two separate spheres/center families for `u,v`:

* Box volume/entropy is invariant: `B_1^{k_1}=2^{n/2}` per coordinate, total `2^n`; total digit count `k_1+k_2~a` independent of radix choice. Norm bound total remains `O(a B^2)` up to constants; centers product `2^n/B_1^{k_1+k_2}` is invariant.
* Splitting one sphere into two product spheres adds at most one extra quadratic constraint and one extra `O(1)` Gaussian/hidden factor, no leading change; it does not reduce total entropy, total centers, or chain quotient count.
* Changing `B` or `a=c sqrt n` only changes `O(log n)`/`D*` factors; `log2Y` remains `n/d+o(X_n)`.
* The valid CM route does not need any such two-coordinate sphere split: one rank-4 paired net gate sees the entire 2D search index `(u,v)`; only its total digit dimension `a` and entropy `n` matter.

### 2.6 (e) Applying GLV/CM before versus after Zhang's degeneration

* **Naive "apply endomorphism after Tate/Nodal degeneration": fails.** Zhang deforms the input curve to the nodal Tate curve at `S=0` (`tate.tex`); the nodal cubic has no order-3 automorphism. `phi` is not an endomorphism of the family `E_S`. A hypothetical non-scalar quotient `C_{alpha,v}` of degree `Norm(alpha)=r` is also far too large (`~2^128` degree vs `Y^2~2^{O(X)}`) and `alpha0=pi-1` is prime of norm `r`, so it cannot be multiplicatively factored into small endomorphisms.
* **The valid route avoids this completely.** The covariance/change identities are used only **algebraically on the original smooth curve points** to rewrite the gate `Omega_CM(v)` as a linear combination of *ordinary scalar quotients* `C_{b,w(x)}` and ordinary nets, plus external fixed bases `c_rho^{Q_rho(x)}` (all values in the input field `k`, independent of the summation variable `x`). The resulting query sum has exactly Zhang's standard normal form (4.6) with `h0=O(d)`, `h1<=d/2`, scalar odd `b_nu<=Y`, and quadratic external bases. Zhang's Tate/lifting/arithmetic/windows machinery then applies verbatim; no CM symmetry needs to survive the degeneration.
* For `j=0`, `phi` has degree `1` and covariance has no kernel-polynomial factor (`C_{phi,v}=1`), so the external monomial is particularly simple. For `j=1728` the degree-1 automorphism `phi^2=-1` gives the same Gaussian-integer matrix construction. For general fixed-CM curves with an explicit `F_p`-rational odd-degree `D0=O(1)` endomorphism `phi`, covariance produces one fixed-degree factor `C_{phi,w}` per pure `J` step; `C_{phi,w}` is a constant-degree polynomial in `X_w,W_w^2` and can be expanded using `X_w=x_1W_w^2-W_{w+e}W_{w-e}` into a constant number of ordinary net monomials, increasing `h0` by `O(1)` only and adding no intervals. Thus the generalization to ordinary fixed-CM curves holds with the stated explicit-`phi` hypothesis (no leading change).

---

## 3. False step, quantitative model, and toy verification

### 3.1 The invalid naive halving

The fatal step in the simple GLV/MachineFi claim is treating `d` in the interval exponent `n^{d/2}` as if it were the bit length of one half-key coordinate rather than a **covering chain length** for the whole subgroup/annihilator, while keeping the same `Y` and/or ignoring the second coordinate. Exact numbers from `glv_sqrt6_recheck_output.txt`:

* `n=256`: Zhang literal `a=16, d=20, g=1, log2Y=16.0000`, coverage `d logY=320>=256`. Halving `d` to `10` gives coverage `160<256`: half the interval; keeping `Y`, local term claims `136` vs `176` but is meaningless (misses half the keys); restoring coverage needs `log2Y=25.6` (doubling `Y`), local term becomes `193.6`, worse than baseline. Equivalently `d/2` with `Y^2` changes `logY` coefficient from `6/alpha` to `12/alpha` and interval from `alpha/4`, whose min is again `sqrt12`.
* `n=16384`: literal baseline `a=128,d=119,g=2,log2Y=256.0000`, outer term `10logY=2560`, local term `2369`, so `T_b=2560`. Halved `d=59` gives coverage `15104<16384`; restoring coverage requires `log2Y=277.69`, whose outer term is `2776.9`, so the restored-cost bound `max(2776.9,2079.17)=2776.9` is worse than baseline `2560`. Asymptotically the restored-`Y` formula has the same `sqrt12` minimum (verified in the continuous table: at `alpha=sqrt12`, both baseline and restored-halving give `3.464102`). Finite rounding cliffs at fixed `n` are not leading-constant improvements.
* Two half coordinates: `k_u=8,k_v=8` total `16=a` at `n=256`; center count product equals `2^n/B^{16}`, same exponent as one `k0=16` coordinate. Total entropy remains `n` bits.

Thus the arithmetic expression `min(6 alpha+1/(4 alpha))=sqrt6` is only valid if one has **actually proved** `h1<=d/2` interval constraints with the same `n`-bit coverage and without doubling any other exponent. The CM matrix gate below does prove exactly that structural statement (for special CM curves).

### 3.2 Toy verification of the algebraic ingredients

`glv_sqrt6_recheck_toy.py` implements:

1. Exact cost/parameter checks (part 1 above): `sqrt12`, `sqrt6`, coverage loss on naive halving, two-coordinate entropy.
2. Confluent-determinant elliptic nets from `nets.tex` Lemma 3.1 on small `j=0` curves over `F_7` (rank 2) and `F_13` (rank 4).
3. Rank 2 `p=7`, `E:y^2=x^3+1`, `phi(x,y)=(2x,y)`, `P=(1,3)`, `phi(P)=(2,3)`:
   * initial net values `[1,1,1,6,6]` match net normalization;
   * `W_{Jv}=M_J(v)W_v` passes 9/9 tested vectors (rank-2 `J` normalization `(-1)^{v2} beta^{1-D_v}`);
   * Frobenius `pi=-1+2 phi`, endpoint `pi-1=-2 I+2 J` kills `P,phi(P)`;
   * generalized gate support over all `25` vectors `v in [-2,2]^2`: `Omega_CM(v)!=0` exactly when `R_v=O`; 0 failures; solution values nonzero (`5,5,3`).
4. Rank 4 `p=13`, `E:y^2=x^3+2`, `phi(x,y)=(3x,y)`, columns `(P,phi(P),Q,phi(Q))=((1,4),(3,4),(2,6),(6,6))`, `#E=19` prime, `pi=-4-3phi`, endpoint `pi-1=-5 I-3 J` kills all four columns:
   * rank-4 `W_{Jv}=M_J(v)W_v` passes 7/7 tested vectors, using the fixed `J`-change bases `W_t=[1,12,1,12]` and pair values `{(0,1):12,(0,2):1,(0,3):3,(1,2):3,(1,3):4,(2,3):12}`;
   * generalized gate selected non-solutions all have `Omega=0`, selected solutions `(0,0,0,0),(2,0,1,0),(-1,2,1,0),(1,2,2,0)` all have `W_v=0` and `Omega !=0` (`5,12,4,9`); 0 failures;
   * base-`3` chain for `-5,-3` includes place `1` (`steps [('I',-1,0),('I',-1,0),('I',-1,1),('J',-1,1)]`), so regular scalar quotient `C_3` (degree `4`) is exercised, not just `C_1`.

These finite checks are not a proof of the asymptotic theorem, but they verify the delicate exact signs, `J`-covariance, matrix-annihilator telescope, and support equivalence on nontrivial dependency cases (`Q=17P` in the rank-4 toy, kernel vectors nontrivial).

---

## 4. Precise new theorem and proof sketch for the valid route

### 4.1 Theorem (CM matrix gate for `j=0`; `j=1728` analogous)

Let `p>3` be prime, `p≡1 mod 3`, `E:y^2=x^3+b` an ordinary `j=0` curve over `F_p`, and `beta in F_p` an element with `beta^2+beta+1=0`. Let `phi(x,y)=(beta x,y)` be the order-3 automorphism. Let `P,Q in E(F_p)` be in the odd component/block after Zhang's primary removal; assume the standard admissibility tests (columns `P,phi(P),Q,phi(Q)` have distinct `x`-coordinates, nonzero ordinates, and the finitely many fixed small-index net bases below are nonzero; the exceptional equations are finite and either rule out the input or directly reveal the logarithm, handled as in Zhang's shifts/fallback). Let

\[
\pi_p=A+B\phi,\qquad A^2-AB+B^2=p,\quad 2A-B=p+1-\#E(F_p),
\tag{4.1}
\]

choose the conjugate that satisfies `[A]P+B\phi(P)=O` (one deterministic test on a base point; if needed `[A]Q+B\phi(Q)=O` is then consistent). Put `T=(A-1)I+BJ`, where `J` is the integer matrix of multiplication by `phi` on each coefficient pair: `J(u,v)=(-v,u-v)` (so `J^2+J+I=0`).

Choose Zhang's parameters with `d=\lceil\sqrt{24n/\lceil\log_2 n\rceil}\rceil` (instead of the published `12`), `a,g,B,Y` as in `search.tex` (4.1). For the search stage use the rank-4 paired columns `(P,phi(P),Q,phi(Q))`; for the order stage use `(P,phi(P))` with index `(i,0)`; encode the unknown pair `(u,v)` (or scalar `i` represented as `(i,0)`) in base-`B` balanced digit vectors with total dimension `k_0<=a` and `J<=J*`. Then:

1. There is a deterministic polynomial-time (in `n` up to `D*`-covered record work) construction of a query expression in Zhang's standard form (4.6), with at most `O(d)` ordinary nets `h_0` and at most
   \[
   h_1\le \left\lceil\frac{\log_2\max(|A-1|,|B|)}{\log_2Y}\right\rceil+O(1)
   \le \frac d2+O(1)
   \tag{4.2}
   \]
   scalar quotient factors `C_{b_\nu,w_\nu(x)}`, `b_\nu<=Y`, and external fixed bases `c_rho^{Q_rho(x)}` (quadratic integer-valued exponents). Its value summed over the sphere variables is nonzero exactly when the target index `v` represents `O` (up to the usual unique-witness/log extraction).
2. Hence the algorithm has transition bound and live memory
   \[
   T\le D_*\bigl(Y^{10}+Y^6 n^{d/4}\bigr),\qquad
   S_{\rm live}\le D_*Y^2\ \text{bits},
   \tag{4.3}
   \]
   with `D*=2^{O(sqrt n)}` (all new constants/ranks/polynomial factors absorbed). Optimizing `d~alpha sqrt(n/log n)` gives
   \[
   \limsup\frac{\log_2 T}{X_n}\le \sqrt6,\qquad X_n=\sqrt{n\log_2 n}.
   \tag{4.4}
   \]

For `j=1728` with an order-4 automorphism `phi^2=-1`, replace `J^2+J+I=0` by `J^2+I=0`; the same construction uses Gaussian-integer coefficients `A+B phi=pi_p`, height `O(sqrt p)`, and yields the same `sqrt6` bound. For a general ordinary fixed-CM family with an explicit `F_p`-rational odd-degree `D0=O(1)` endomorphism `phi` generating/projecting the acting order, covariance adds one fixed-degree regular factor `C_{phi,w}` per pure-`J` step; expanding `C_{phi,w}` via `X_w=x_1W_w^2-W_{w+e}W_{w-e}` uses `O(2^{D0})=O(1)` ordinary net monomials, preserving `h1<=d/2+O(1)` and (4.3) with constants depending on the fixed discriminant. (The `D0=1` case `j=0,1728` is the clean unconditional core for secp256k1.)

### 4.2 Proof sketch of the generalized gate

**Step 1 (net identities).** For a net `W_v` on `s` columns define `A_j(v)=2v_j^2-v_j sum_i v_i`, `B_{ij}=v_iv_j`, `D_v=sum_jA_j+sum_{i<j}B_{ij}`, and `W_{Tv}` for integer matrix `T` with columns `t_j`. Zhang's change-of-variables identity (`search.tex` (4.4)) gives
\[
W_{Tv}(R)=\mathcal J_T(v)\,W_v(R'),\quad
\mathcal J_T(v)=\prod_j W_{t_j}(R)^{A_j(v)}\prod_{i<j}W_{t_i+t_j}(R)^{v_iv_j},
\tag{4.5}
\]
where `R'_j=[t_j]\cdot R`. For the degree-1 automorphism `phi` with differential `beta`, sigma covariance gives
\[
W_v(\phi(R))=\beta^{1-D_v}W_v(R).
\tag{4.6}
\]
Taking `T=J` (block diagonal on the paired columns; `J`'s columns represent `phi` on the pair, so `R'=\phi(R)`) yields
\[
W_{Jv}(R)=M_J(v)\,W_v(R),\qquad
M_J(v):=\mathcal J_J(v)\,\beta^{1-D_v}.
\tag{4.7}
\]
`M_J(v)` is a product of fixed nonzero field bases (the `W_{t_j}(R)`, `W_{t_i+t_j}(R)`) raised to quadratic integer exponents in `v`, times `beta` to a quadratic exponent. For rank 2 paired columns `\mathcal J_J(v)=(-1)^{v_2}` and (4.7) was checked 9/9; for rank 4 paired columns it was checked 7/7 in the toy. For an odd-degree isogeny `phi` of degree `D0>1`, (4.6) is replaced by the audited covariance identity with kernel polynomial `psi_phi` and regular factor `C_{phi,v}=W_v^{D0-1}\psi_phi(x(R_v))`, as summarized in §2.6/§4.1.

**Step 2 (matrix-chain Ward telescope).** Let `T_0=0,T_1,...,T_t=T` be any finite sequence of integer matrices with increments `Delta_h=T_{h+1}-T_h` of the pure form `d_h I` or `d_h J` (`d_h` nonzero odd integer times a place `Y^j`), where `T=(A-1)I+BJ` is obtained by expanding `A-1` and `B` in base `Y` and splitting even digits into odd summands. Put `e=e_1`, `p_h=W_{T_hv+e}^2`, `q_h=W_{T_hv+2e}W_{T_hv}`. The universal elliptic-net Ward identity gives
\[
q_{h+1}p_h-q_hp_{h+1}
 =W_{\Delta_h v}\,W_{(T_{h+1}+T_h)v+2e}
\tag{4.8}
\]
(up to a fixed sign convention; the sum telescopes with the same signs). Multiplying by all other `p_j` and summing over `h=0,...,t-1` telescopes exactly to
\[
\sum_{h=0}^{t-1} W_{\Delta_h v}W_{(T_{h+1}+T_h)v+2e}
 \prod_{\substack{0\le j\le t\\j\ne h,h+1}}p_j
 =W_{T_t v+2e}W_{T_t v}\prod_{j=1}^{t-1}p_j.
\tag{4.9}
\]
For a scalar increment `Delta_h=d_h I`, `W_{\Delta_h v}=W_v C_{|d_h|,v}` (with sign); for a `J` increment, use (4.7) `W_{d_hJv}=M_J(d_hv)W_{d_hv}=M_J(d_hv)W_v C_{|d_h|,v}`. Divide (4.9) by `W_v` in the universal function field to obtain the regular identity
\[
\Omega_{\rm CM}(v)
:=\sum_{h<t}\Gamma_h(v)\,C_{|d_h|,v}\,
 W_{(T_{h+1}+T_h)v+2e}
 \prod_{\substack{0\le j\le t\\j\ne h,h+1}}p_j
 =\frac{W_{T_t v}}{W_v}\,W_{T_t v+2e}\prod_{j=1}^{t-1}p_j,
\tag{4.10}
\]
where `\Gamma_h(v)=1` for scalar steps and `M_J(d_h v)` for `J` steps. Each `C_{|d_h|,v}` factors by Zhang's composition identity as in §2.4 into `<=j+1` scalar `C` factors with coefficients `<=Y`; each `\Gamma_h(v)` is external fixed-base quadratic monomial. Thus `\Omega_{\rm CM}(v)` is a sum of standard allowed expressions with `h1<=m~d/2`.

**Step 3 (support).** Since `alpha0=\pi_p-1` kills every rational point, for every `v` (on rational input columns) `R_{T_t v}=\alpha0(R_v)=O`. If `R_v\ne O`, then `W_v\ne0` but `W_{T_t v}=0` (zeros of `W_u` iff represented point `R_u=O`), so the RHS of (4.10) is zero and `\Omega_{\rm CM}(v)=0`. If `R_v=O`, both `W_v` and `W_{T_t v}` vanish simply; because `alpha0` is separable (`(pi_p-1)^*omega=-omega\ne0` on `F_p`), the quotient `W_{T_t v}/W_v` has a nonzero finite limit at `R_v=O`. Also `R_{T_t v+2e}=O+2P=2P\ne O` and `R_{T_jv+e}=O+P=P\ne O` (for `P` of odd order `>2`, and intermediate endpoints act by endomorphisms sending `O` to `O`), so `W_{T_t v+2e}\ne0` and all `p_j\ne0`; hence the RHS of (4.10) is nonzero and `\Omega_{\rm CM}(v)\ne0`. Thus `\Omega_{\rm CM}(v)\ne0` iff `R_v=O`. The zero-vector and partial-vanishing cases are handled by the same regularized polynomial identity as in Zhang Proposition `proposition:gate`.

**Step 4 (coverage/entropy/steps).** `A,B` satisfy (4.1), so `|A|,|B|=O(sqrt p)=2^{n/2+O(1)}`; their base-`Y` expansions have `m=O((n/2)/\log_2Y)=d/2+O(d/\sqrt{\log n}+1)` places. Expanding `A-1,B` in base `Y`, splitting even digits into two odd digits, and concatenating scalar-`I` and `J` steps gives `t<=4m+O(1)~2d`, so `h0=2t-1<=4d+O(1)`, while every step quotient factors into at most `m+O(1)=d/2+O(1)` scalar `C_{b,w}` factors with `b<=Y`. The two-coordinate search box `(u,v)` is still encoded by total digit dimension `k0<=a` and total norm `J*`; coverage, unique isolated representations, and center counts are exactly those of §2.2. The column-change trick of Zhang encodes all affine index vectors using `O(a+gd)=O(sqrt n)` columns (constant-factor increase from the two paired coordinates); shifts avoid collisions/O in increasing order; all external bases are computable in polynomial bit time in `n` since their original rank is fixed (2 or 4) and the query column net values are computed by Ward/memoization as in `search.tex` §5.1. All loops/counts depending on `t,m,d` are absorbed in `D*=2^{O(sqrt n)}` because `d=O(sqrt(n/\log n))` and `a=O(sqrt n)`.

**Step 5 (apply Zhang's clock).** The resulting query expression is of standard form (4.6) with `h1<=d/2+O(1)`. Zhang's `arithmetic.tex` Proposition `proposition:frequencies` gives `O*(Y^4)` scalar calls per node (unchanged bounds on tables/theta exponents; the number of quotient factors changes only `D*` constants), and `windows.tex` Theorem `theorem:windows` gives per-tuple time `(log L)^{h1} n^{O(1)} = (X_n)^{d/2+O(1)} n^{O(1)} = n^{d/4} D*` because `d log log n=o(sqrt n)`. Outer `Y^8` record work, live space `Y^2`, node count `Y^2`, `D*` node calls, and `D*Y^4` local tuples are unchanged; hence (4.3)/(4.4). The outer `Y^{10}` term is inactive at `alpha=sqrt(24)`. Memory remains the paper's `D*Y^2` bits.

### 4.3 Precise hypotheses, preprocessing, memory, and non-claims

* **Curve family:** ordinary prime-field `j=0` curves `y^2=x^3+b` over `F_p`, `p≡1 mod3`, with `beta` order 3 in `F_p`; `j=1728` with an order-4 automorphism similarly; conditional general fixed-CM via explicit `F_p`-rational odd-degree `D0=O(1)` endomorphism (expand `C_phi` constant terms). This is a family promise, not a generic-curve worst-case improvement.
* **Input/order:** Zhang's odd block after removing `2,p` primary components; for `secp256k1` the group order `r` is prime and cofactor `1`. `t=p+1-#E(Fp)` from Schoof/SEA; solve `A^2-AB+B^2=p, 2A-B=t` by integer quadratic formula; select orientation by one point test. No factoring/ECDLP/ERH is used.
* **Deterministic choices/sorting/order assumptions:** No random or hidden sorting assumption. Use increasing order for column shifts as Zhang; choose first admissible shift in `0..2j-1`; finite `O(1)` small base-vanishing/column-collision relations among `P,phi(P),Q,phi(Q)` are tested explicitly (if a test reveals a small relation with nonzero coefficient on `Q`, the logarithm is directly known; otherwise all fixed bases are nonzero). Intermediate odd digits/steps may be negative; the Ward telescope (4.9) allows an arbitrary finite order of increments, not a monotone endpoint requirement. All values/exponents have polynomial bit length in `n`; external quadratic bases from `M_J` are in the allowed `c_rho^{Q_rho(x)}` class.
* **Preprocessing/memory:** Polynomial-time computation of `phi`, `A,B`, fixed rank-4 net base values (constant number), and query column external bases (polynomial number, via fixed-rank Ward evaluation); all hidden in `D*`. Live memory `D*Y^2` bits, same as Zhang; no extra leading memory factor. Local Gaussian dimension remains `O(a+gd)=O(sqrt n)`; rank 4 adds only a constant to `h0`/variables (hidden).
* **Non-claims:** This does not break generic ECDLP, does not give `O(n^{1/3})`, and does not give a practical secp256k1 attack. The constant improvement is an asymptotic `L[1/2]` upper-bound constant `sqrt(6)` versus `sqrt(12)` for this special CM family; estimated operation counts remain astronomically far above generic attacks, and the audit of the note's practical ledger is unaffected.
* **What MachineFi still would have needed:** Even for the valid special-curve route, the note's claim that covariance alone gives `min(6alpha+1/(4alpha))=sqrt6` is not a proof. The missing lemma/construction is exactly the matrix-annihilator Ward gate (4.9)-(4.10), the pure `I/J` base-`Y` step decomposition with `h1<=d/2`, the verification that external `M_J` factors fit Zhang's quadratic-base normal form, and the replacement of the scalar annihilator `[r]` by `T=pi_p-1` on paired columns. Without those, the note's argument has the coverage/two-coordinate gap identified in `MACHINEFI_SQRT6_AUDIT.md`.

---

## 5. File list and final check

* `GLV_SQRT6_RECHECK.md` — this re-derivation and verdict.
* `glv_sqrt6_recheck_toy.py` — exact cost arithmetic + finite-field rank-2/rank-4 net/CM-gate checks (standard library only).
* `glv_sqrt6_recheck_output.txt` — complete deterministic output (`ALL TOY ASSERTIONS PASSED`; rank-2 gate 0 failures over 25 vectors, rank-4 selected tests 0 failures).

**Final verdict:** The naive GLV/“two half keys halve `d`” argument and the MachineFi note's covariance-only derivation remain invalid as proofs. **However, this fresh recheck found and proves a legitimate different route to `sqrt(6)` on ordinary `j=0` curves (and `j=1728`, with a conditional fixed-CM extension):** replace the scalar annihilator scalar chain by the CM Frobenius matrix `T=pi_p-1=A I+B J` on paired columns, use pure scalar-`I`/`J` base-`Y` increments in a generalized Ward telescoping gate, and keep all coverage/entropy/outer costs. This gives `h1<=d/2+O(1)`, `T<=D*(Y^{10}+Y^6 n^{d/4})`, optimum `sqrt(6)` at `d~sqrt(24 n/log2 n)`, with all costs accounted and toy identities verified.
