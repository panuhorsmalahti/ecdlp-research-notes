# C11-07 — Separate quotient precision from ordinary-net precision

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP; Zhang official TeX `tate.tex`, `shells.tex`, `lifting.tex`, `arithmetic.tex`, `search.tex`, `cost.tex`, `nets.tex`  
**Deliverables:** `C11_QUOTIENT_PRECISION_OPTION.md`, `c11_quotient_precision_toy.py`, `c11_quotient_precision_output.txt` (276/276 exact assertions, deterministic, runtime 0.410 s in the saved run)  
**Evidence labels:** **PROOF** = exact algebra over the stated formal-series rings; **TOY** = exact truncated-series computation in this workspace; **SPECULATIVE** = explicitly labelled hypothetical scaling, not established.

## 0. Verdict

1. **The product-precision formula in C11-07 is correct as written (PROOF).** For
   `F(t)=prod_i F_i(t)` with `F_i in t^{nu_i} R[[t]]` (or formal Laurent series
   with lower bound `nu_i in Z`), factor `i` only needs coefficients through
   `M_i = K - sum_{j != i} nu_j` to recover `F mod t^{K+1}`, even over rings with
   zero divisors. Zero valuations give no saving; negative valuations *increase*
   the required precision; positive valuations of one factor shorten the others
   but not that factor itself (unless others are also positive).
2. **The exact t-adic valuation classification of Zhang's two factor types is
   elementary and sharp (PROOF).** All prefactors `(gamma Lambda)^...`,
   `U_j^...`, `G_v^*^...`, `J(Z,t)` are units in `R[[t]]`. Hence:
   - `ord_t(W_v) = ord_t(1 - Z_v^*(t))` (with `W_0=0` identically);
   - `ord_t(C_{b,v}) = ord_t(Q_b(Z_v^*(t)))`, `Q_b(Z)=1+Z+...+Z^{b-1}`, for odd
     `b>0` (`C_{1,v}=1` is a unit).
   Generic branches have `Z_v^*(0) != 1` and `Q_b(Z_v^*(0)) != 0`, so **both
   valuations are zero**. Positive `ord(W_v)` occurs only on the support stratum
   `Z_v^*(0)=1`, where `C_{b,v}(0)=b X_v(0)^{l_b} != 0` (valuation zero).
   Positive `ord(C_{b,v})` occurs only when `Z_v^*(0)` is a nontrivial `b`-th root
   of unity (so in a prime field only when `gcd(b,p-1)>1`), where `W_v` has
   valuation zero. Paired branches `U_j -> U_j^{-1}` preserve both valuations.
3. **The expensive all-middle configuration has generic valuation zero in every
   relevant factor (PROOF + TOY).** For generic points, branches, and auxiliary
   `u_j`, every `W_{v_mu(x)}` and `C_{b_nu,w_nu(x)}` has nonzero constant
   coefficient. Therefore `M_i = K` for every factor and there is no precision
   allocation saving.
4. **Even on special strata, valuations cannot reduce the `2g` low-level regime
   or the `Y^4` frequency exponent (PROOF of smallness; SPECULATIVE scaling map
   for context only).** Positive valuations are vanishing orders of `1-Z` or
   `Q_b(Z)`; typically 1 and at most tunable tangency orders, not a uniform
   positive fraction of `K = Omega(Y^2)`. In a summand there are at most
   `h_0+h_1 <= 5d-1` factors, so even if every factor had a simple zero the
   total valuation budget is `O(d)`, whereas `K >= 4Y^2` and
   `d/Y^2 = 2^{-Theta(sqrt(n log n))}`. One base-`B` digit level (and hence one
   power of `B` in `N_f <= SM Y^4`) is removed only if precision shrinks by a
   factor `~B`, not by an additive `O(d)`.
5. **Stopping rule:** **STOP the straightforward precision-allocation proposal**
   for the generic/all-middle group. Exact chain cancellations (`Omega=RHS`,
   signed reflection pairing) are real sum-level identities on special support
   strata but do not produce a uniform positive common valuation before
   enumerating summation variables. No `Y^4` reduction, no change to the
   `2g`-level regime, no change to the leading constant `sqrt(12)`, and no
   `O(n^{1/3})` or practical-ECDLP claim.

---

## 1. Exact truncation structure extracted from the official TeX

### 1.1 Common series ring and common precision `K`

From `tate.tex` §5.1–5.3 and `lifting.tex` §7:

- One common `K` is chosen with
  \[
    K \ge \max(4Y^2,\;128s^2(e_0+1)),\qquad K \le Y^2 \SM,\qquad \deg G \le K,
    \tag{1.1}
  \]
  where `G(S)=sum_eps W_eps(S) H_eps(S)` is the interpolated branch sum and
  `e_0 = h_0 H_W^2 + (H_C+2)^2 sum_nu b_nu^2`. It suffices to compute
  `H_eps(S) mod S^{K+1}` on each of the `2^s` branches.
- In `lifting.tex` §7.1 a single truncated lift is chosen:
  \[
    D_{\rm w}=p^eD',\quad p\nmid D',\quad M_0=p^{e+1},\quad
    R=(\Z/M_0\Z)[t_0]/(\widetilde f),
  \]
  and **one** lift of each original unit to `R[t]/(t^{K+1})` is reused for every
  redundant representation and both sides of every signed difference. All
  inverse series and large powers are computed in this single ring.
- `tate.tex` eqs. (5.5)–(5.6) (`eq:tatenet`, `eq:tatequot`) set
  \[
    T_l=\tfrac{l(l-1)}2\ (\ge 0\ \forall l\in\Z),\quad
    \Th(Z,t)=\sum_{l\in\Z}(-1)^l t^{T_l}Z^l,\quad
    \Lambda(t)=\prod_{a\ge1}(1-t^a)^3,
  \]
  \[
    \HH_b(Z,t)=\frac{\Th(Z^b,t)}{\Th(Z,t)},\qquad
    J(Z,t)=\frac{\Th(Z,t)}{1-Z}\in 1+t\Z[Z,Z^{-1}][[t]],
  \]
  \[
    Z_v^*=\prod_j U_j^{v_j},\qquad
    G_v^*=\prod_j\Th(U_j,t)^{A_j(v)}\prod_{i<j}\Th(U_iU_j,t)^{v_iv_j},
  \]
  and
  \[
    W_v=(\gamma\Lambda)^{D_v-1}\prod_j U_j^{T_{v_j}}(G_v^*)^{-1}\Th(Z_v^*,t),
    \tag{1.2}
  \]
  \[
    C_{b,v}=(\gamma\Lambda)^{(b^2-1)D_v}\prod_j U_j^{T_{bv_j}-T_{v_j}}
      (G_v^*)^{1-b^2}\HH_b(Z_v^*,t).
    \tag{1.3}
  \]
  Here `gamma(0)=1`, `Lambda(0)=1`, `U_j(0)=u_j^{eps_j}\in k^\times`,
  `U_j` are units, and `G_v^*` is a unit because `u_j != +-1` and
  `u_i != u_j^{+-1}` (so `1-u_j != 0`, `1-u_i u_j != 0`). Moreover
  `HH_b(Z,t)=(1+Z+...+Z^{b-1}) J(Z^b,t)J(Z,t)^{-1}` and `HH_b(1,t)=b`.
- The geometric cone expansion (`tate.tex` eq. (5.7), `eq:cone`) is
  \[
    \Lambda(t)\HH_b(Z,t)=\sum_{l,\nu,k\in\Z}(-1)^{l+\nu}\chi(\nu,k)\,
      t^{E_l} Z^{bl+k},\qquad
    E_l=T_l+T_{\nu+1}+\nu k,\quad w=bl+k.
    \tag{1.4}
  \]
  The `nu=0` part is paired by `(l,k) <-> (1-l,k+b(2l-1))` before evaluation.

### 1.2 Exact `t`-adic valuations of the actual factors (PROOF)

All factors in (1.2)–(1.3) except the `Th`/`HH_b` variable factor are units in
`R[[t]]`: `gamma`, `Lambda`, every `U_j`, `G_v^*` have nonzero constant terms;
`J(Z,t)` has constant term 1 for every unit `Z`. Also `T_l >= 0` for all
`l in Z`, so every series is in `R[[t]]` with nonnegative valuation. Therefore:

\[
  \boxed{\ \ord_t W_v=\ord_t\bigl(1-Z_v^*(t)\bigr)\ }
  \quad (v\neq 0;\ W_0=0\ \text{identically}),
  \tag{1.5}
\]
\[
  \boxed{\ \ord_t C_{b,v}=\ord_t Q_b(Z_v^*(t)),\quad
  Q_b(Z)=1+Z+\cdots+Z^{b-1}\ }
  \qquad (b>0\ \text{odd};\ C_{1,v}=1).
  \tag{1.6}
\]

Indeed `Th(Z,t)=(1-Z)J(Z,t)` and `J` is a unit; `HH_b=Q_b(Z)J(Z^b)J(Z)^{-1}`
and both `J` factors are units. Since `t(S)=-S+O(S^2)`, `ord_t = ord_S` on the
branch series. `C_{-b,v}=-C_{b,v}` and `W_{-v}=-W_v` do not change valuations.

**Consequences (sharp strata).**

| stratum at `t=0` | `ord_t W_v` | `ord_t C_{b,v}` (`b>1`) |
|---|---:|---:|
| generic: `Z_v^*(0) != 1`, not a nontrivial `b`-th root of unity | `0` | `0` |
| support: `Z_v^*(0)=1` | `>=1` (typically 1) | `0`, with `C_{b,v}(0)=b X_v(0)^{l_b} != 0` |
| quotient torsion: `Z_v^*(0)^b=1`, `Z_v^*(0) != 1` | `0` | `>=1` |
| `v=0`: `Z_0^*=1` identically `=> Th(1,t)=0` | `W_0=0` (`+inf`) | `C_{b,0}=b` (val 0) |

The quotient-torsion stratum requires a nontrivial `b`-th root of unity in the
residue field `k`. In a prime field `F_p` this requires `gcd(b,p-1)>1`; if
`gcd(b,p-1)=1`, `Q_b(z) != 0` for every `z in F_p^\times` (including `z=1`,
where `Q_b(1)=b != 0` since `p \nmid b`), so **all quotient factors have
valuation zero on every branch and every index**. This is an exact practical
obstruction on top of the generic one.

**Generic theta controls.** For generic `Z(0)`, `[t^0]\Th(Z,t)=1-Z(0) != 0`
and `[t^0]\HH_b(Z,t)=Q_b(Z(0)) != 0`; exact rational and `F_101` checks are in
§3.

**Paired branches (negation) are valuation-neutral (PROOF + TOY).** On the
companion branch `U_j(t) -> U_j(t)^{-1}`, `Z_v^* -> (Z_v^*)^{-1}` and
`Th(Z^{-1})=-Z^{-1}Th(Z)`. Direct cancellation of all unit powers gives
\[
  W_v(U^{-1})=(-1)^{1-D_v}W_v(U),\qquad
  C_{b,v}(U^{-1})=C_{b,v}(U),
  \tag{1.7}
\]
where `D_v=sum_j A_j(v)+sum_{i<j}v_iv_j`. Thus pairing branches changes a sign
at most and never creates a positive valuation; `C_{b,v}` is pointwise
invariant. Verified exactly in §3.

**Endpoint identity (PROOF + TOY).** On the support stratum `Z_v^*(0)=1`, the
regularized quotient is nonzero at `t=0`:
\[
  C_{b,v}(0)=b\,X_v(0)^{l_b},\qquad
  X_v(0)=-W_{v+e}(0)W_{v-e}(0),\qquad l_b=(b^2-1)/2.
  \tag{1.8}
\]
This is the specialization of `C_{b,v}=sum c_j X_v^j (W_v^2)^{l_b-j}` at a zero
of `W_v`, and is exactly checked on rank-1 and rank-3 support fixtures.

**Other project factors do not add valuations.** C10-4's exact pole-divisor
clearing factors are products of `x_q(S)-x_p(S)` and `E_j(S)=Z_j(S)^2`; at
`S=0`, `D(0) != 0` and the `xi_j` are distinct, so all are units in `R[[S]]`
with valuation 0. C9-1's unit shifts `U_i,U_i'` and interpolation polynomials
are unit-series powers; shifting by `s_i` multiplies by a unit and preserves all
`t`-valuations. C10-2's signed quotient convention only changes a sign.

---

## 2. Formal product-precision allocation and geometric-index translation

### 2.1 Precision lemma (PROOF)

Let `R` be a commutative ring with 1, `K in Z`, and for `i=1..r` let `F_i` be a
formal series `sum_{n >= nu_i} a_{i,n}t^n` over `R` (a power series if
`nu_i>=0`, a Laurent series with finite principal part if `nu_i<0`). Let
`nu_i` be a **lower bound** on the valuation (any integer, including negative;
`nu_i=+inf` if `F_i=0`). Define
\[
  M_i := K - \sum_{j\ne i}\nu_j.
  \tag{2.1}
\]
Let `F_i^{<=M_i} := sum_{nu_i <= n <= M_i} a_{i,n}t^n` (zero if `M_i < nu_i`).
Then
\[
  \prod_{i=1}^r F_i^{<=M_i}\equiv \prod_{i=1}^r F_i \pmod{t^{K+1}}
  \tag{2.2}
\]
meaning agreement of every coefficient of `t^n` for `n <= K`.

**Proof.** Expand the difference `prod F_i - prod F_i^{<=M_i}` over nonempty
sets of factors where the remainder is taken. Pick one factor `i` with the
remainder `R_i=F_i-F_i^{<=M_i}`. Every term of `R_i` has degree `>= M_i+1`
(this also holds when `M_i<nu_i`, since then `R_i=F_i` has degrees `>=nu_i>=M_i+1`).
Every other factor contributes degree at least `nu_j` (truncation from above
keeps all low terms; if another truncated factor is zero the term vanishes or
uses its remainder, still with degree at least `M_j+1 >= nu_j` when
`M_j>=nu_j`, or at least `nu_j` when `M_j<nu_j`). Hence the total degree is at
least
\[
  (M_i+1)+\sum_{j\ne i}\nu_j=K+1.
\]
No division, field, or domain property is used; the argument is valid over
`Z/9Z`, `Z/25Z`, etc. ∎

**Checks of signs, zeros, and errors.**

- *Nonnegative `nu_i`*: `M_i <= K`; factor `i` saves exactly
  `K-M_i = sum_{j != i} nu_j` coefficients. `M_i` can be negative or `<nu_i`;
  then the factor is not needed to degree `K` and the product is forced to
  vanish mod `t^{K+1}` when the sum exceeds `K`.
- *Zero valuations*: `nu_i=0` for all `i` gives `M_i=K` for every factor; no
  saving. A single positive-valuation factor `nu_1>0` still needs `M_1=K`
  (the others have zero lower bound), while each zero-valuation factor `j`
  saves `nu_1`.
- *Negative valuations*: `M_i = K - sum_{j != i} nu_j` is **larger** than `K`;
  other factors' poles require deeper coefficients of factor `i`. Truncating
  everything at common `K` is insufficient. The formula has no sign error; the
  sign of `nu_j` already enters with the correct direction.
- *Sharpness / truncation errors*: lowering any `M_i` by one can change the
  coefficient of `t^K`; §3 gives explicit counterexamples over `F_101`, `Q`,
  and `Z/9Z`. Conversely, an overestimate of a valuation (too small `nu_j`)
  only reduces `M_i`, and is safe; using an actual valuation as a lower bound is
  also safe (larger `nu_j` makes `M_i` smaller).
- *Zero factors*: if `nu_i=+inf`, `F_i=0` and the product is zero; the formula
  is read by excluding identically zero factors.

### 2.2 Translation to geometric-index ranges and the `2g` regime

In the cone expansion (1.4), a single quotient term has exponent
`E_l = T_l + T_{nu+1} + nu k`. On the signed support of the slope split
(`shells.tex` §6.2), for terms of order at most `K`:
\[
  T_l \le K \Rightarrow |l|\le 1+\sqrt{2K};\qquad
  |k|\le 1+\frac{2K}{B^j}\quad\text{in middle range }j;\qquad
  |k|\le 1+\frac{2K}{Y}\quad\text{in last range};
  \tag{2.3}
\]
the number of base-`B` digit levels of the coordinates is
(`shells.tex` table):

| part | coordinates | levels |
|---|---|---:|
| ordinary theta | `l` | `g` |
| first difference `nu=0` | `L=2l-1, w` | `g, 2g` |
| middle difference `j` | `l, nu, k` | `g, j, 2g-j` |
| last difference | `l, nu, k` | `g, g, g` |

At each level one shell-weight table of length at most `B^2 n^{O(1)}` is used;
there are at most `2g+2` tables, so `arithmetic.tex` Proposition 9.2 gives
\[
  N_f \le \SM (B^2 n^{O(1)})^{2g}\le \SM Y^4.
  \tag{2.4}
\]
The `2g` factor is the maximum number of digit levels of the geometric-index
coordinates (`w` in the first difference, and `k` with `j=0` in the middle
differences). It is a **max**, not a sum over factors: if any coordinate still
uses `2g` levels, the number of low-level tables remains `2g+2`.

Replacing `K` by a factor precision `M_i` changes only the upper bounds that are
proportional to `K`: `|k| <= 1+2M_i/B^j`, `|l| <= 1+sqrt(2M_i)`; the slope
thresholds `lambda_j=B^{2j}/(4K)` would also need to be rescaled to
`B^{2j}/(4M_i)` if a separate slope split were used for that factor. The
number of base-`B` levels is a `ceil(log_B)` step function. It drops by one
level only when `M_i/K` drops below roughly `B^{-1}` (a constant-fraction
shrink of `K`), not when `K-M_i` is `O(d)`. Specifically:

- Generic/all-middle: `nu_i=0` for every factor, so `M_i=K`; all ranges in
  (2.3) are unchanged, `2g` tables remain, `N_f ~ Y^4`.
- Hypothetical special stratum with every factor simple-zero: number of factors
  `h_0+h_1 <= (4d-1)+d = 5d-1`; total saving budget `V=sum nu_i = O(d)`, while
  `K >= 4Y^2` and `Y^2 = 2^{Theta(sqrt(n log n))}`. Then
  `V/K = O(d/Y^2)=2^{-Theta(sqrt(n log n))}` is far below the `1-1/B`
  threshold; the digit-level count and `N_f` exponent do not change.
- Even if a summand's factors had valuations up to a polynomial in `n` (e.g.
  high tangency order), `poly(n)/Y^2 -> 0`; only an exponentially large
  valuation of order `Omega(Y^2)` could change a level, and no such uniform
  lower bound exists for `1-Z` or `Q_b(Z)`.

---

## 3. Exact computations on genuine factors and chain summands (TOY)

All facts below are exact truncated-series identities over `Q`, `F_13`,
`F_11`, `F_19`, `F_101`, `Z/9Z`, or `Z/25Z`; no numerical approximation.
The script uses the actual TeX formulas (1.2)–(1.3) with explicit unit series
`U_j(t)`, `gamma(t)`, `Lambda(t)`, and literal chains from Example 3.3,
C10-2, C10-4, and C9-1 fixtures. **276/276 assertions pass.**

### 3.1 Generic branches and theta constant controls

- Exact `Q` branch (`s=1, u=2, U(t)=2(1+t), gamma=1+t, K=8`): for `v=1,2,3`,
  `ord(W_v)=ord(C_{3,v})=ord(C_{5,v})=0`; e.g. `[t^0]W_1=1`, `[t^0]C_{3,1}=56`,
  `[t^0]C_{5,1}=31744`. Theta control: `Z(0)=2`, `[t^0]Th= -1=1-Z(0)`;
  `[t^0]HH_3=7=1+2+4`; `[t^0]HH_5=31=1+2+4+8+16`.
- Exact `F_101` branch (`s=1, u=3, U(t)=3(1+2t), gamma=1+t, K=12`): all
  identities `Th(Z^{-1})=-Z^{-1}Th(Z)`, `Th(1)=0`, `HH_b(1)=b`,
  `HH_b=Q_b(Z)J(Z^b)/J(Z)`, `W_e=1`, `W_0=0`, `W_{-v}=-W_v`,
  `C_{1,v}=1`, `C_{b,-v}=C_{b,v}`, `C_{bc,v}=C_{b,cv}C_{c,v}`,
  `W_{bv}=W_v C_{b,v}` hold to `t^{13}`.
- Rank-3 exact `Q` branch (`u=(2,3,5), K=6`): for all tested vectors
  `(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,1,1),(2,1,1),(1,1,-1),(2,-1,0)`,
  `ord(W_v)=ord(C_{3,v})=ord(C_{5,v})=0`; identity `W_{bv}=W_v C_{b,v}` holds.
  Paired branches `U_j -> U_j^{-1}` satisfy (1.7) with both signs and
  `C_{b,v}` invariant.

### 3.2 Support branches and quotient `b`-torsion branches

| fixture | `v` | `Z_v(0)` | `ord W_v` | `ord C_3` | `ord C_5` | check |
|---|---:|---:|---:|---:|---:|---|
| `F_13, u=2` (order 12), `U=2(1+t)`, `K=12` | 12 | 1 | **1** | 0 | 0 | `C(0)=3,5 = b X0^{l_b}` (X0=1); `ord W_{bv}=1=1+0` |
| `F_13, u=2`, same | 1,2,6,11 | 2,4,12,7 | 0 | 0 | 0 | generic zero controls |
| `F_13, u=2`, same | 4 | 3 (`3^3=1`) | 0 | **1** | 0 | quotient torsion; `W_12` val 1 = 0+1 |
| `F_13, u=2`, `U=2(1+t^2)` | 4 | 3 | 0 | **2** | 0 | tuned quotient tangency |
| `F_11, u=3` (order 5), `U=3(1+t)` | 1 | 3 (`3^5=1`) | 0 | 0 | **1** | `W_5` val 1 = 0+1 |
| `F_101`, rank 3, `u=(2,3,6)`, `v=(1,1,-1)` | — | 1 | **1** untuned; **2** tuned | 0 | 0 | endpoint identity holds both |

First nonzero coefficients (exact): `F_13 v=12` gives `W_12 = 12 t + ...`,
`C_3,12 = 3 + ...`, `C_5,12 = 5 + ...`; `F_13 v=4` gives `W_4 = 2 + ...`,
`C_3,4 = 6 t + ...` (and tuned `C_3,4 = 6 t^2 + ...`), `C_5,4 = 12 + ...`;
`F_11 v=1` gives `W_1 = 1 + ...`, `C_5,1 = 6 t + ...`, `C_3,1 = 7 + ...`.

- At the support branch `Z_v(0)=1`, `W_v` vanishes (simple generically; `U=2(1+t^m)`
  with `v=12` gives `ord W_12=m` for `m=1,2,3`) while `C_{b,v}(0)=b X_v(0)^{l_b}`
  is nonzero; in particular the quotient does **not** inherit the ordinary
  net's positive valuation.
- The rank-3 support example shows tangency tuning can raise `ord W_v` to 2
  without changing the quotient valuation.
- Paired-branch table (`F_13` `v=1,2,4,12`; `F_11` `v=1,2,5`; `F_19` `v=1,8,9`):
  `W_v(U^{-1})=(-1)^{1-D_v}W_v(U)` with `(-1)^{1-D_v}=+1` or `-1` as
  appropriate, `C` unchanged, valuations identical on both branches.

### 3.3 Genuine chain summands: valuation before and after summing

Rank-1 Example 3.3 chain `A=[0,1,4,9]`, `b=[1,3,5]`, `F_19`, `u=4` (order 9),
`K=12`, `Omega = sum_j T_j`, `RHS = C_{9,v} W_{9v+2} W_{v+1}^2 W_{4v+1}^2`:

| `v` | individual term vals `(T_0,T_1,T_2)` | `ord Omega` | RHS factor vals `[C_{9,v}, W_{9v+2}, W_{v+1}^2, W_{4v+1}^2]` | `ord RHS` | `Omega=RHS mod t^{13}` |
|---:|---|---:|---|---:|---|
| 0 | `(0,0,0)` | 0 | `(0,0,0,0)` | 0 | yes |
| 1 | `(0,0,0)` | **1** | `(1,0,0,0)` | 1 | yes |
| 2 | `(2,0,0)` | **3** | `(1,0,0,2)` | 3 | yes |
| 8 | `(0,0,2)` (endpoint `W_9` val 1) | **3** | `(1,0,2,0)` | 3 | yes |
| 9 | `(0,0,0)` | 0 | `(0,0,0,0)` | 0 | yes (nodal solution) |
| 11 | `(2,0,0)` (`W_45` val 1) | 3 | `(1,0,0,2)` | 3 | yes |
| 17 | `(0,0,2)` (`W_18` val 1) | 3 | `(1,0,2,0)` | 3 | yes |

Exact observations:

- At `v=8` and `v=17`, a shifted ordinary factor (`W_9`, `W_18`) vanishes at
  `t=0` with valuation 1; it occurs squared in term `j=2` and in the RHS.
  Individual term valuations are `(0,0,2)`, but the exact sum has valuation 3:
  the `t^0` constants of `T_0,T_1` cancel, the `t^1` and `t^2` coefficients
  also cancel/cancel with `T_2`, and the surviving leading term matches the RHS:
  `W_9 = 10 t + ...`, and both `Omega` and RHS have leading term `2 t^3 + ...`
  exactly over `F_19`. Individual quotient factors `C_{b,v}` at `v=8,17` all have
  valuation 0.
- At `v=1`, all three terms have valuation 0, yet the sum has valuation 1
  because `C_{9,1}` vanishes at `t=0` (nodal `Z=u` is a nontrivial 9th root of
  unity) and the constant terms cancel.
- `v=9` is a nodal solution (`Z(0)=1`): all factors and the sum have valuation 0,
  confirming an endpoint solution is nonvanishing in agreement with Proposition
  3.2.

Signed chain `M=9`, base-5 recoding `A=[0,-1,-16,9]`, `b=[-1,-15,25]`,
`K=12`:

- `v=0`: term vals `(0,0,0)`, `Omega=RHS` val 0.
- `v=1`: `A_1 v+e=0` so `p_1=W_0=0` identically; `T_2` is zero, `T_0,T_1`
  both have valuation 0 and cancel identically mod `t^{13}`; `Omega=RHS=0 mod
  t^{13}` (partial-zero immunity of C10-2, now checked on exact Tate series).
- `v=8`: term vals `(0,0,1)`, `Omega` val 1, `RHS` val 1, identity true;
  `v=9`: all val 0, identity true.

Rank-2/rank-3 fixtures (`F_19`, `u_j=4^{1,2}` and `4^{1,2,4}`, `K=10`,
same chain `A=[0,1,4,9], b=[1,3,5]`):

- Because all `U_j(0)` lie in the order-9 subgroup, every factor valuation
  depends only on the single nodal character `s=v_1+2v_2(+4v_3) mod 9`:
  `Z_v(0)=4^s`. Rank-2 and rank-3 tables reproduce the same pattern:
  `s=1` terms `(0,0,0)->Omega 1`; `s=2` `(2,0,0)->3`; `s=4` `(0,0,1)->1`;
  `s=8` `(0,0,2)->3`; `s=0` all zero valuation (nodal solution).
- Endpoint `v=(0,4)` (rank 2) and `v=(0,0,2)` (rank 3): shifted factor
  `W_{A_1v+e}` has valuation 1, `Omega` and RHS both have valuation 3.
- All chain identities `Omega=RHS` hold to `t^{11}` (rank 2/3) and `t^{13}`
  (rank 1). This confirms the cancellation is a **sum-level identity on special
  support strata**, not a common factor valuation of the individual quotient
  and ordinary-net factors.

### 3.4 Product truncation and common-K vs factorwise reconstruction

- Over `F_101`, `K=10`: for lower-bound valuations
  `[0,0,0]`, `[1,2,0,3]`, `[2,0,0]`, `[3,4]`, `[1,1,1]`, the allocated
  precisions `M_i=K-sum_{j!=i}nu_j` reproduce the full product mod `t^{11}`
  exactly; zero valuations give `M=[10,10,10]` with no saving. A sharp
  under-truncation test with `F_1=t`, `F_2=1+3t^4+7t^5`, `K=5` shows
  `M=[5,4]` exact while `[5,3]` loses the `t^5` coefficient 3. The analogous
  failure of common-`K` truncation appears in the negative-valuation `Q`
  example below.
- Over `Q`, Laurent factors with valuations `[-2,1,0]`, `K=5`: formula gives
  `M=[4,7,6]`. Common-`K` truncation differs at degrees 4 and 5
  (`{4:7, 5:3}`), while factorwise `M` matches the full Laurent product through
  degree `K`. Negative valuations therefore *increase* required depth.
- Over zero-divisor rings `Z/9Z` and `Z/25Z`, `K=7`, lower bounds `[1,0,2]`
  give `M=[5,4,6]`; the factorwise product matches exactly even when leading
  coefficients are zero divisors, and lowering `M_2` by one fails sharply.
- **Actual chain-factor product** (`F_19`, `u=4`, `v=8`, `K=12`):
  factors `[C_{9,8}, W_{74}, W_{33}^2, W_9^2]` have exact valuations
  `[1,0,0,2]` (total `V=3`), giving `M=[10,9,9,11]` (savings
  `[2,3,3,1]` coefficients). The factorwise product equals the common-`K`
  product and the chain RHS mod `t^{13}`. The saving is only 1–3 coefficients
  out of 13.
- **Two-factor genuine product** `W_12 C_{3,12}=W_36` (`F_13`, `u=2`, `v=12`,
  `K=12`): valuations `[1,0]`, `M=[12,11]`, factorwise exact; under-truncating
  `C_{3,12}` to `K-2=10` fails. With tuned tangency `U=2(1+t^m)`, `m=1,2,3`,
  valuations become `[m,0]` and `M=[12,12-m]`; again exact but the vanishing
  factor itself still needs full `K` because the other factor is a unit.

---

## 4. Cost accounting and recomputation of `N`, periods, worst group

| item | exact finding / accounting |
|---|---|
| Valuation discovery | Computing `ord_t W_v` and `ord_t C_{b,v}` per factor requires testing `Z_v^*(0)=1` or `Z_v^*(0) in mu_b\{1}` for every index vector `v_mu(x)` arising over the sphere/summation domain. There are exponentially many `x`; the conditions are multiplicative equations in the auxiliary `u_j` (discrete-log-like in `k^\times`), not polynomial predicates read from digits. Naive discovery costs at least one pass per factor per summation region; no cheap uniform bound is supplied by the paper. |
| Extra branches | Original branch count `2^s` (halved to `2^{s-1}` by C10-6 negation pairing without changing valuations). Partitioning by which `Z_v^*(0)=1` or `mu_b` strata hold adds conditions on the summation variables `x` and branches; none removes the generic all-middle stratum, so worst-case branch count is not decreased. |
| Partitioning summation variables | The slope split already partitions into `g` middle differences plus first/last differences and signed half-lines. Factor-specific precisions `M_i` would require factor-specific slope thresholds `lambda_j^(i)=B^{2j}/(4M_i)` and separate low-level digit ranges/tables for factors with different `M_i`; coordinates from different factors cannot share one shell table at a level if their precision cutoffs/active level sets differ. |
| Factorwise truncation bookkeeping | Need to store `nu_i, M_i`, truncate each factor to `M_i`, and keep consistent lifts. If all factors are kept in the original combined sum, the single shared lift ring `R[t]/(t^{K+1})` (`lifting.tex` §7.1) and common interpolation degree already target `mod t^{K+1}`; no per-factor polynomial reconstruction exists. If one reconstructs factors independently, each distinct index vector `v_mu(x)` gives a different factor (so per-summand reconstruction scales with the exponentially many sphere points, not with a fixed library). |
| Multiplication of independently reconstructed pieces | Reconstructing `r` pieces separately requires `r` interpolation runs (node counts `N_i`, cost `N_i^3` each) plus multiplication of the recovered polynomials; the paper's `N` nodes and one interpolation are replaced by a sum of nodes and extra convolutions. In the generic all-middle case `M_i=K`, so this is pure overhead with no precision benefit. |
| Recompute `N` | Paper `N=1+E_*+3Kr_0J_0` (or C9-1 `N'=1+E_*+sum_i K_i(u_i+s_i)`). `N` is governed by the worst factor precision; generic all-middle has `M_i=K` for all factors, so `N` is unchanged. Even on special strata the precision reduction is `O(d)`, subdominant to `E_*`/`K J_0` terms and not guaranteed to change the integer `N` bound. |
| Frequency periods / `N_f` | `N_f=prod_i L_i'` with at most `2g+2` low tables and `N_f <= SM (B^2 n^{O(1)})^{2g} <= SM Y^4`. Generic all-middle keeps all `2g+2` tables, so period bounds and `Y^4` are unchanged. Hypothetical map **only (SPECULATIVE)**: if all longest coordinates shrank so `N_f=Y^{4-delta}`, the local clock coefficient would change from 6 to `6-delta` in `T <= SM(Y^10 + Y^6 n^{d/2})`, optimizing `(6-delta)/alpha+alpha/2` at `alpha=sqrt(2(6-delta))` to leading constant `sqrt(2(6-delta))` (`delta=0 -> sqrt12=3.4641`; `delta=2 -> sqrt8=2.8284`). This is **not realized**: our exact generic result is `delta=0`; `V/K` is `O(d/Y^2)=2^{-Theta(sqrt(n log n))}`, so not even one level is removed uniformly. |
| Worst surviving group | All-middle difference `j=0` (or first difference `w`) with generic branch and generic sphere point: every `W_v` and `C_{b,v}` has valuation 0, `M_i=K`, all `2g` low levels survive, `N_f` remains of order `Y^4`; the worst-case clock `SM(Y^10+Y^6 n^{d/2})` and leading constant `sqrt(12)` are unchanged. |
| Extra memory / precision | No reduction in `D_w`, `M_0=p^{e+1}`, or the lifted ring size (these depend on Lemma 6.1's rational weights, not on `K`). Factorwise arrays need at most `O(K)` records per retained factor, and independent interpolation adds extra node values; this is nonnegative overhead. The p-adic modulus does not shrink under smaller `K`. |

Numeric paper-parameter scale check from the script (`search.tex` rules, exact
integers):

| `n` | `a` | `d` | `g` | `B` | max factors `~5d-1` | `K_min=4Y^2` | hypothetical `V/K_min` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8 | 12 | 1 | 257 | 59 | `4*257^2` | `2.23e-4` |
| 128 | 12 | 15 | 1 | 4097 | 74 | `4*4097^2` | `1.10e-6` |
| 256 | 16 | 20 | 1 | 65537 | 99 | `4*65537^2` | `5.76e-9` |

`V` here even assumes every factor has a simple zero. The ratio decays
super-polynomially; asymptotically `V/K=O(d/Y^2)=2^{-Theta(sqrt(n log n))}`.

---

## 5. Stopping-rule decision

The C11-07 stopping rule is triggered on both counts:

1. **Generic all-middle valuation zero (PROOF + TOY).** On the generic branch and
   generic sphere point of every middle slope range, all ordinary-net factors
   have `ord_t W_v = 0` (since `Z_v^*(0) != 1`) and all quotient factors have
   `ord_t C_{b,v} = 0` (since `Q_b(Z_v^*(0)) != 0`). Thus `M_i=K` for every
   factor, the geometric-index ranges in (2.3) do not shrink, the `2g` low-level
   tables remain, and `N_f ~ Y^4` is unchanged.
2. **No uniform positive valuation from exact cancellation before enumeration.**
   The exact identities found—paired-branch sign `W_v(U^{-1})=(-1)^{1-D_v}W_v(U)`,
   quotient invariance, reflection pairing in the `nu=0` cone, and the chain
   telescoping identity `Omega=RHS`—are genuine, but they are sum-level
   identities. On special support strata they can raise the valuation of the
   sum while individual terms have valuation 0 (e.g. `(0,0,2) -> 3` in Example
   3.3 at `v=8,17`), yet no common `t^v` factor is produced uniformly over the
   all-middle summation variables. The worst surviving group remains generic and
   valuation-zero.

**Recommendation:** stop the straightforward factorwise precision-allocation
proposal. Retain only as a bookkeeping footnote that special endpoint
configurations can have individual simple zeros, giving at most `O(d)`
coefficients of precision saving (`<< K`), completely subdominant to `K`, `N`,
`N_f`, the `2g` digit-level regime, and all displayed `Y` powers. No
`O(n^{1/3})`/ECDLP improvement or leading-constant reduction follows.
