# C10-2 Signed odd-step recoding of the annihilator chain

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP, Zhang L[1/2] paper Sec. 3.3 and 4.3; Codex10 Idea 2  
**Deliverables:** `C10_SIGNED_CHAIN_OPTION.md`, `c10_signed_chain_toy.py`, `c10_signed_chain_output.txt` (script runtime ~10.4 s deterministic)  
**Scope:** exact symbolic proof, exhaustive/random recoding enumeration, exact rank-1 and rank-3 finite-field checks, and cost accounting. No O(n^(1/3)) or practical ECDLP claim is made.

## 0. Verdict

1. **The signed extension of Proposition 3.2 is valid.** For any finite integer chain `0=A_0, A_1, ..., A_t=M` whose differences `b_j=A_{j+1}-A_j` are nonzero odd integers (positive **or negative**), define the signed quotient `C_{b,v}:=sgn(b) C_{|b|,v}`. Then `W_{bv}=W_v C_{b,v}`, `C_{bc,v}=C_{b,cv}C_{c,v}`, `C_{b,v}=b X_v^{(b^2-1)/2}` at `W_v=0`, and Proposition 3.2 holds verbatim, including through partial-product zeros. Under the annihilation hypothesis and `p\nmid M`, `Omega(v) != 0` iff `R_v=O`. No monotonicity, positivity, or intermediate-endpoint-avoiding-O hypothesis is needed.
2. **The factor reduction is true for steps and ordinary nets, but not for quotient factors.**
   - Original unsigned split: `t <= 2d` (sharper `t <= 2d-1` by parity), `h0 = 2t-1 <= 4d-1` (sharper `4d-3`), `h1 <= d`.
   - Signed recoding: `t <= d+1` (`t` odd; `t <= d` if `d` odd), `h0 = 2t-1 <= 2d+1` (`<= 2d-1` if `d` odd), **`h1 <= d` unchanged**.
   - The reason `h1` does not worsen at the top carry is that the final digit at place `d` is always `+1`, so its quotient factor is `C_{1,Y^d v}=1`; only the `d` radix quotients `C_{Y,Y^j v}` (`j<d`) remain. No new `Y`-shift column level is needed.
3. **Downstream cost: modest hidden factors only, with partial offset.** Branch count `2^s`, columns `s=O(a+gd)`, column exclusions `s^2-1`, change-of-basis normalization `J(v)`, and the `Y` powers (`Y^10`, `Y^6`, `Y^2`, `Y^4`, `Y^8`) are unchanged. The interval exponent `d'<=h1<=d` is unchanged. The worst-case bound for `e0/K` drops only by `(2d+1+9d)/(4d-1+9d) ~ 0.85` because the quotient-square term `9 d Y^2` dominates `4d Y^2`.
4. **Enumeration caveat (important).** Although signed steps are never larger than unsigned steps in all 789,444 exhaustive odd inputs and 12,000 random larger-`d` inputs, the maximum quotient count `h1_max` is **never smaller** in the exhaustive rows (often larger), and with actual quotient lists the clearing proxy `e0` is **worse for signed recoding on many inputs** (average ratio ~0.95-0.99 at `d=8,12`, >1 for several `d=2..4` rows). The `h0` saving is partly canceled by increased quotient sums/max quotient levels.
5. **Stopping decision:** The signed recoding does **not** require extra branches or normalization and is an exact algebraic simplification, but it does not change the leading constant `sqrt(12)`, any `Y` power, or the interval exponent. Stop it as a leading-constant / practical-crossover lever; retain it only as a modest hidden-factor recoding option. No O(n^(1/3))/ECDLP improvement follows.

---

## 1. Exact formulas and factor-count derivation

### 1.1 Source formula (correcting a PDF-extraction artifact)

The authoritative TeX source has

\[
\Omega(v)=\sum_{j<t} C_{b_j,v}\,
W_{(A_{j+1}+A_j)v+2e}
\prod_{\substack{0\le h\le t\\ h\ne j,j+1}} W_{A_h v+e}^{\,2},
\]

and the Proposition 3.2 identity

\[
\Omega(v)=C_{M,v}\,W_{Mv+2e}\prod_{h=1}^{t-1} W_{A_h v+e}^{\,2}.
\]

The squared factors `W_{A_hv+e}^2` are essential. The extracted full-text line rendered them as `W_{2A_hv+e}`, which would give only `t` ordinary factors instead of `2t-1`. With the square, each `Omega` summand has exactly

\[
1 + 2(t-1) = 2t-1 \quad\text{ordinary net factors } (=h_0),
\]

which yields the paper's `h0 <= 4d-1` when `t <= 2d`. The toy script reproduces the paper's Example 3.3 table only with the squared formula and reproduces the exact probe totals (Sec. 2).

### 1.2 Signed regularized quotient

Let `e=e_1` and let `C_{b,v}` for positive odd `b` be the regularized quotient (3.5). For arbitrary nonzero odd `b in Z`, define

\[
C_{b,v}:=\operatorname{sgn}(b)\,C_{|b|,v}.
\]

Then:

1. `C_{-b,v}=-C_{b,v}`.
2. `C_{b,-v}=C_{b,v}` (evenness in `v`) and `X_{-v}=X_v`; for positive `|b|` this follows from `W_{-u}=-W_u` and `W_{-u}^2=W_u^2`.
3. **`W_{bv}=W_v C_{b,v}` for all nonzero odd `b`.** For `b<0`,
   `W_{bv}=-W_{|b|v}=-W_v C_{|b|,v}=W_v(-C_{|b|,v})=W_v C_{b,v}`.
4. **Composition `C_{bc,v}=C_{b,cv}C_{c,v}` for all nonzero odd `b,c`.** Using `C_{b,cv}=sgn(b)C_{|b|,|c|v}` and the positive composition law gives
   `C_{bc,v}=sgn(bc)C_{|bc|,v}=sgn(b)sgn(c)C_{|b|,|c|v}C_{|c|,v}=C_{b,cv}C_{c,v}`.
5. **Zero-value formula:** if `W_v=0`, then for `l_b=(b^2-1)/2`,
   \[
   C_{b,v}=b\,X_v^{l_b}.
   \]
   This is consistent with `C_{b,0}=b` because `X_0=1`.
6. Useful special cases: `C_{1,v}=1`, `C_{-1,v}=-1`, `C_{b,0}=b`.

### 1.3 Signed Proposition 3.2

**Proposition (signed chain).** Let `M` be an odd integer prime to `p` annihilating all base points, so `R_{Mv}=O` for every index vector `v`. Let `A_0=0,A_1,...,A_t=M` be any finite sequence of integers with

\[
b_j:=A_{j+1}-A_j \quad\text{odd and nonzero (positive or negative) for }0\le j<t.
\]

Define `Omega(v)` by the displayed formula with the signed `C_{b_j,v}`. Then

\[
\Omega(v)=C_{M,v}W_{Mv+2e}\prod_{h=1}^{t-1}W_{A_h v+e}^2
\]

as a regular identity, even where individual factors vanish, and under the annihilation hypothesis `Omega(v) != 0` iff `R_v=O`.

**Proof.** Put `p_j=W_{A_jv+e}^2`, `q_j=W_{A_jv+2e}W_{A_jv}`. Ward's identity (3.4) with triple `(A_{j+1}v+e,A_jv+e,e)` gives, using only `W_{-u}=-W_u` (no sign restriction on `b_j`),

\[
q_{j+1}p_j-q_jp_{j+1}=W_{b_jv}W_{(A_{j+1}+A_j)v+2e}.
\]

Multiply by `prod_{h != j,j+1} p_h` and sum over `j`; the sum telescopes because the first terms are `q_{j+1} prod_{h != j+1}p_h` and the second terms are `-q_j prod_{h != j}p_h`. Since `q_0=W_{2e}W_0=0` and `p_0=W_e^2=1`,

\[
\sum_j W_{b_jv}W_{(A_{j+1}+A_j)v+2e}\prod_{h\ne j,j+1}p_h
= W_{Mv+2e}W_{Mv}\prod_{h=1}^{t-1}p_h.
\]

By property 3, `W_{b_jv}=W_v C_{b_j,v}` and `W_{Mv}=W_v C_{M,v}` for every signed odd `b_j` and positive odd `M`. Cancel `W_v` in the universal fraction field for `v != 0`; regularity extends through the zero locus. At `v=0`, both sides equal `M W_{2e}` because `C_{b_j,0}=b_j`, `C_{M,0}=M`, all squared factors equal `W_e^2=1`, and `sum_j b_j=A_t-A_0=M`. This also shows no division by a `p_j` or by `b_j` occurs, so zeros of partial products are harmless.

For support: if `R_v != O`, Lemma 3.1 gives `W_v != 0`; since `W_{Mv}=0`, `W_{Mv}=W_v C_{M,v}` forces `C_{M,v}=0`, hence `Omega(v)=0`. If `R_v=O`, then `W_v=0` and `C_{M,v}=M X_v^{l_M}` with `l_M=(M^2-1)/2`. Here `X_v=-W_{v+e}W_{v-e} != 0` because `R_{v±e}=±R_1 != O` and `W_{u} != 0` whenever `R_u != O` by Lemma 3.1; `M != 0 mod p`, so `C_{M,v} != 0`. Also `W_{Mv+2e}=W_{2e}=Z_1 != 0` (admissible base point / odd-order block), and each `W_{A_hv+e}^2 != 0` because `R_{A_hv+e}=A_h R_v+R_e=R_1 != O` regardless of the sign or magnitude of `A_h`. Hence `Omega(v) != 0`. ∎

**Endpoint/zero remarks.** Intermediate endpoint factors are never divided by, so `R_{A_j e_1}` may equal `O` (i.e. `[A_j]P=O`) without breaking the identity or support. This includes negative endpoints and repeated/folded chains; for our ordering endpoints are distinct (see Sec. 1.5). The only O/nonidentity exclusions in the paper are for the **new base columns** `t_j` of the change-of-basis net `T`, not for the integer endpoints `A_j`; those column counts are unchanged (Sec. 4).

### 1.4 Unsigned split: exact counts

Write the base-`Y` expansion `M=\sum_{h=0}^{d-1} c_hY^h` (`0<=c_h<Y`, `M<Y^d`; here `Y` is the paper's radix, called `B` in the toy enumeration). For each nonzero even digit `c_h`, split `c_h=(c_h-1)+1`. Every resulting coefficient is odd in `[1,Y-2]` (since `Y` is odd, the largest odd residue is `Y-2`). Each step is `b=cY^h` (positive odd).

* **Step bound:** `t = (# odd nonzero digits) + 2(# even nonzero digits)`. Modulo 2, `M = sum c_hY^h = sum c_h = (# odd nonzero digits) (mod 2)`, so `# odd nonzero digits` is odd. Hence `t` is odd and `t <= 2(d-1)+1 = 2d-1` (the paper's `t<=2d` is valid but not sharp by parity).
* **Ordinary nets:** every summand has `h_0=2t-1 <= 4d-3` (`<= 4d-1` as stated in the paper).
* **Small quotients:** for a step `cY^h`,
  \[
  C_{cY^h,v}=C_{c,Y^hv}\prod_{j<h}C_{Y,Y^jv}.
  \]
  Since `C_{1,u}=1`, this has `q=h+[c>1]` factors (`C_c` plus `h` copies of `C_Y`). With `h<=d-1`, `q<=d`. All quotient parameters are positive odd `<=Y` (`c<=Y-2`, or `Y` itself for `C_Y`). The maximum quotient-shift exponent is `j<=d-1`.
* **Endpoints:** ordering by increasing `h` (and placing the two pieces of a split digit consecutively) gives `0=A_0<A_1<...<A_t=M`, all `A_j in [0,M] subset [0,Y^d)`, distinct, positive odd differences summing to `M`.
* One term at place `h` with coefficient `c` has quotient-square parameter sum `sum_nu b_nu^2 = hY^2 + (c^2 if c>1 else 0)`.

### 1.5 Signed recoding: exact counts and endpoints

Given `M` odd and odd radix `Y`, iterate `m_0=M`:

\[
r_h=m_h\bmod Y,\quad
c_h=\begin{cases}0,&r_h=0,\\ r_h,&r_h\text{ odd},\\ r_h-Y,&r_h>0\text{ even},\end{cases}
\qquad m_{h+1}=\frac{m_h-c_h}{Y}.
\]

**Digit properties.** `c_h=0` or odd nonzero; `|c_h|<=Y-2`; `m_{h+1} = floor(m_h/Y)+1_{r_h>0 even} >= 0`, so the process terminates. If `M<Y^d`, induction gives `m_h <= Y^{d-h}` (equality only when `Y` divides all previous residual), hence `m_d in {0,1}` and at most `d+1` nonzero digits, supported in places `0,...,d`. The top digit, if nonzero, is `c_d=1` (positive odd). The unique expansion is `M=\sum_{h=0}^{d} c_hY^h`.

**Steps.** Take one step `b=c_hY^h` for each nonzero digit. Each `b` is odd nonzero (may be negative), and `sum b=M`. Order by increasing `h`; endpoints are partial sums. Because the coefficients have `|c_h|<=Y-2<Y`, no nonempty subset of nonzero digit steps sums to zero (reduce mod `Y`, induct); hence endpoints are distinct for any ordering. For increasing-`h` order:

* Before the last step, partial sums over places `<d` satisfy
  `|sum_{l<d} c_lY^l| <= (Y-2)(Y^d-1)/(Y-1) < Y^d`.
* If there is no top carry, every partial sum is the partial sum of places `<d`, hence `<Y^d` in absolute value; the final one is `M<Y^d`.
* If there is top carry `c_d=1`, the last step is `+Y^d` and `A_{t-1}=M-Y^d in (-Y^d,0)`, with `|A_{t-1}|=Y^d-M<Y^d`; all earlier partial sums are lower-place partial sums `<Y^d`; `A_t=M<Y^d`.
Thus all `|A_j|<Y^d` and no extra base-`Y` digit is needed for any endpoint.

**Step count:** `t=#{h<=d: c_h != 0} <= d+1`. Since every nonzero `c_h` is odd and `M` is odd, `t = sum c_h = M = 1 (mod 2)`. Therefore `t` is odd; if `d` is odd then `d+1` is even so `t<=d`; if `d` is even, `t<=d+1`. The bound `t<=d+1` is attained (e.g. `Y=5,d=4,M=157`: signed digits `[-3,-3,-3,-3,1]`, `t=5=d+1`; also `Y=5,d=2,M=7`: `[-3,-3,1]`, `t=3`).

**Ordinary nets:** every summand has

\[
h_0=2t-1\le 2d+1 \quad(\le 2d-1\text{ if }d\text{ is odd}),
\]

because the one non-squared `W_{(A_{j+1}+A_j)v+2e}` plus `t-1` squares `W_{A_hv+e}^2` gives `1+2(t-1)=2t-1` factors.

**Quotients:** for a signed digit `c_h` at place `h`, using the signed composition law,

\[
C_{c_hY^h,v}=\operatorname{sgn}(c_h)\,C_{|c_h|,Y^hv}\prod_{j<h}C_{Y,Y^jv},
\]

where if `|c_h|=1` the `C_{|c_h|}` factor is the constant `+1` or `-1`. Pulling the constant sign into the external coefficient `c_rho` leaves

\[
q_h = h + \mathbf 1_{|c_h|>1} \quad\text{small quotient factors per summand }j(h).
\]

For `h<=d-1`, `q_h<=h+1<=d`. For the top carry `h=d`, necessarily `c_d=1`, so `q_d=d` (the `C_{1,Y^d v}` factor is trivial, leaving only the `d` radix quotients `C_{Y,Y^jv}`, `j=0,...,d-1`). Hence **`h_1<=d` always**, exactly the original bound. All nonconstant quotient parameters are positive odd `<=Y` (`|c_h|<=Y-2`, or `Y` for `C_Y`). The maximum shift exponent is still `j<=d-1`: a nontrivial `C_{|c_h|,Y^hv}` has `h<=d-1`, and the top-carry radix factors use only `C_{Y,Y^jv}` with `j=0,...,d-1`, whose maximum shift is `j=d-1`. No `Y^d` quotient-index shift column is required. One term at place `h` has quotient-square sum `hY^2 + (c_h^2 if |c_h|>1 else 0)`; in particular a top-carry term has exactly `dY^2`.

**Zero/identity/oddness checks:** all `b_j=c_hY^h` are odd nonzero; `sum b_j=M`; no zero-digit step is emitted; step parity `t` is odd; `|c_h|<=Y-2`; no endpoint needs to avoid `O` modulo the order for Prop. 3.2; if one counts distinct endpoints, the modulo-`Y` uniqueness argument above gives them for any order, and increasing-`h` order keeps all `|A_j|<Y^d`.

### 1.6 Claimed reduction: proved/refuted

| Quantity | Original unsigned split | Signed recoding | Verdict |
|---|---:|---:|---|
| Steps `t` | `<=2d` (sharp `<=2d-1`, odd) | `<=d+1` (odd; `<=d` if `d` odd) | **Proved** |
| Ordinary nets `h0=2t-1` | `<=4d-1` (sharp `<=4d-3`) | `<=2d+1` (`<=2d-1` if `d` odd) | **Proved**, roughly half |
| Small quotients `h1` | `<=d` | `<=d` | **Not reduced** (bound unchanged; pointwise often worse) |
| Max digit coefficient | `<=Y-2` | `<=Y-2` | Unchanged |
| Quotient shift level | `<=d-1` | `<=d-1` | Unchanged; top carry needs no extra column level |
| Endpoints | `0<=A_j<=M<Y^d` | distinct, `|A_j|<Y^d` in increasing-`h` order | No extra digit/column |
| Parity of steps | `t` odd | `t` odd | Consistent with `M` odd, `Y` odd |

The table in `CODEX_NEXT_IDEAS_10.md` ("Net factors: at most 4d-1 -> potentially substantially fewer") is therefore supported for ordinary net factors (`4d-1 -> 2d+1`, roughly a factor 2), but **not** for quotient factor count, which remains `d` in the worst case. The signed top carry adds one chain summand and can give the maximum `d` quotient factors even on inputs whose unsigned term had fewer; see Sec. 2/4.

---

## 2. Exhaustive and random recoding enumeration

Script `c10_signed_chain_toy.py` enumerates **all odd** `1<=M<B^d` for `B in {5,9,17}`, `d in {2,3,4,5}` (789,444 inputs total), verifying exact oddness, sum reconstruction, step/h0/h1 bounds, distinct endpoints, `|A_j|<B^d`, quotient-shift `<=d-1`, and top-carry `c_d=1`. It also samples 2,000 deterministic random odd `M` per `(B,d)` at `d=8,12`.

### 2.1 Exhaustive table

`tU/tS`: average steps; `h1U/h1S`: average over inputs of the per-chain maximum quotient count; `qmore`: number of inputs with `h1S>h1U` (`q_eq` is the rest; **`q_less=0` in every row**); `e0 ratio`: average of `e0proxy_S/e0proxy_U` with `e0proxy=h0+9*max_term(sum b_nu^2)/B^2` (actual quotient parameters, `H_W=B`, `H_C=1`); `max h0 U/S`; `max h1 U/S`; max digit coefficient equaled `B-2` in both schedules for every row.

| B | d | #odd M | avg tU | avg tS | tS/tU | signed>orig | avg h0U | avg h0S | avg h1U | avg h1S | qmore | top-carry frac | e0 ratio S/U | max h0 U/S | max h1 U/S |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 12 | 2.333 | 2.333 | 1.000 | 0 | 3.667 | 3.667 | 1.333 | 1.667 | 4 | 0.667 | 1.385 | 5/5 | 2/2 |
| 5 | 3 | 62 | 3.581 | 2.806 | 0.784 | 0 | 6.161 | 4.613 | 2.274 | 2.597 | 20 | 0.387 | 1.104 | 9/5 | 3/3 |
| 5 | 4 | 312 | 4.795 | 3.769 | 0.786 | 0 | 8.590 | 6.538 | 3.256 | 3.641 | 120 | 0.564 | 1.087 | 13/9 | 4/4 |
| 5 | 5 | 1,562 | 5.999 | 4.462 | 0.744 | 0 | 10.997 | 7.925 | 4.252 | 4.615 | 568 | 0.461 | 1.033 | 17/9 | 5/5 |
| 9 | 2 | 40 | 2.600 | 2.600 | 1.000 | 0 | 4.200 | 4.200 | 1.650 | 1.850 | 8 | 0.800 | 1.367 | 5/5 | 2/2 |
| 9 | 3 | 364 | 3.989 | 2.934 | 0.736 | 0 | 6.978 | 4.868 | 2.629 | 2.783 | 56 | 0.264 | 1.017 | 9/5 | 3/3 |
| 9 | 4 | 3,280 | 5.332 | 4.239 | 0.795 | 0 | 9.663 | 7.478 | 3.626 | 3.835 | 688 | 0.683 | 1.072 | 13/9 | 4/4 |
| 9 | 5 | 29,524 | 6.666 | 4.802 | 0.720 | 0 | 12.333 | 8.604 | 4.625 | 4.795 | 5,008 | 0.358 | 0.988 | 17/9 | 5/5 |
| 17 | 2 | 144 | 2.778 | 2.778 | 1.000 | 0 | 4.556 | 4.556 | 1.819 | 1.931 | 16 | 0.889 | 1.360 | 5/5 | 2/2 |
| 17 | 3 | 2,456 | 4.231 | 2.981 | 0.704 | 0 | 7.463 | 4.961 | 2.813 | 2.885 | 176 | 0.156 | 0.962 | 9/5 | 3/3 |
| 17 | 4 | 41,760 | 5.647 | 4.568 | 0.809 | 0 | 10.294 | 8.136 | 3.813 | 3.925 | 4,704 | 0.803 | 1.078 | 13/9 | 4/4 |
| 17 | 5 | 709,928 | 7.059 | 4.939 | 0.700 | 0 | 13.118 | 8.877 | 4.813 | 4.890 | 54,688 | 0.233 | 0.955 | 17/9 | 5/5 |

**Paper probe reproduction (exact):**
- `(B,d)=(5,4)`: got `(inputs=312, original steps=1496, signed steps=1176, signed>original=0)`, matches the Idea 2 table.
- `(B,d)=(17,4)`: got `(41760, 235808, 190752, 0)`, matches exactly.

**Representative inputs** (from output):
- `B=5,d=3,M=37`: unsigned digits `[2,2,1]`, steps `5` (`1,1,5,5,25` after splitting), `h0=9,h1=2,e0proxy=27`; signed digits `[-3,3,1]`, steps `3` (`-3,15,25`), `h0=5,h1=2,e0proxy=23`. Here signed is strictly better.
- `B=5,d=2,M=7`: unsigned digits `[2,1]`, steps `3` (`1,1,5`, `h0=5,h1=1,e0proxy=14`); signed digits `[-3,-3,1]`, steps `3` (`-3,-15,25`, `h0=5,h1=2,e0proxy=23`). Steps equal, but signed has one more quotient factor and is worse in the `e0` proxy. (This is the `M=9` signed-recoding digit pattern minus the carry difference; for `M=9` unsigned has `h1=1` and signed `h1=2` as well.)
- `B=5,d=4,M=157`: unsigned digits `[2,1,1,1]`, `t=5,h0=9,h1=3,e0proxy=36`; signed digits `[-3,-3,-3,-3,1]`, `t=5=d+1,h0=9,h1=4,e0proxy=45`. Shows both that `t=d+1` is attained (even `d`) and that the top-carry term increases quotient count/clearing proxy.

**Random larger-`d` sample (2,000 each, seed 20261216):** `avg tS/tU = 0.717,0.721,0.727` at `d=8` for `B=5,9,17`; `0.702,0.696,0.702` at `d=12`; signed-more count=0; `qmore=748,394,213` at `d=8` and `757,370,198` at `d=12`; top-carry fraction `0.506,0.564,0.685` at `d=8` and `0.484,0.534,0.607` at `d=12`; average `e0proxy` ratio `0.9953,0.9829,0.9830` at `d=8` and `0.9711,0.9577,0.9563` at `d=12`. Thus the typical step ratio is `~0.70` (toward `~2/3` for large `B`), not `0.5`, and quotient increases eat most of the `e0` saving.

---

## 3. Exact field verifications (rank 1 and rank 3)

### 3.1 Rank-1 test: Example 3.3

Curve `E/F_13: y^2=x^3+x+1`, `P=(4,2)` of order 9, `M=9`, `Z=2y=4`. The rank-1 net `W_n=psi_n(P)` is built from the paper's division-polynomial recurrences (no `sympy` dependency). Checks: 400/400 Ward triples pass, `W_n=0 <=> 9|n` for `n in [-60,60]`, oddness passes, and the signed quotient identities (`C_{bc,v}=C_{b,cv}C_{c,v}`, `W_{bv}=W_vC_{b,v}`, `C_{b,-v}=C_{b,v}`, `C_{b,0}=b`, `C_1=1,C_{-1}=-1`) pass on `v in [-18,18]`.

**Original chain** `A=[0,1,4,9]`, `b=[1,3,5]`. The three term values and `Omega` match Example 3.3 exactly:

| i | term b=1 | term b=3 | term b=5 | Omega(i) | RHS |
|---:|---:|---:|---:|---:|---:|
| 0 | 4 | 12 | 7 | 10 | 10 |
| 1 | 12 | 9 | 5 | 0 | 0 |
| 8 | 9 | 4 | 0 | 0 | 0 |
| 9 | 12 | 10 | 8 | 4 | 4 |

At `i=8`, `p_1=W_{A_1*8+1}=W_9=0` (partial product zero) yet the identity holds. Over `v in [-18,26]`, identity failures 0, support failures 0; weights at solution vectors: `v=-18:4, -9:12, 0:10, 9:4, 18:12` (weights depend on the represented vector, not just the point).

**Signed base-5 recoding of M=9 (d=2):** digits `[-1,-3,1]`; steps ordered by increasing place: `(-1)*5^0=-1`, `(-3)*5^1=-15`, `1*5^2=25`; endpoints `A=[0,-1,-16,9]`; `t=3`, `h0=5`, `h1max=2`, quotient count sum `4`.
- Quotients: `C_{-1,v}=-1` (sign only, 0 factors); `C_{-15,v}=C_{-3,5v}C_{5,v}=-C_{3,5v}C_{5,v}` (2 factors); `C_{25,v}=C_{1,25v}C_{5,5v}C_{5,v}=C_{5,5v}C_{5,v}` (2 factors, top carry `c_d=1` has only `d=2` factors, no extra level).
- Factorization identities hold on `v in [-18,18]` with 0 failures.
- Signed `Omega=RHS`: 0 failures on `v in [-18,26]`; support failures 0; weights at solutions `v=-18:12, -9:4, 0:10, 9:12, 18:4` (nonzero iff `9|v`, and different values at `v=0` vs `v=9`, while original gave `10` vs `4`).
- Partial-zero immunity at `v=1`: signed `A_1=-1` gives index `A_1*1+e=0`, so `p_1=W_0^2=0`; yet `Omega=RHS=0` and support is still correct.
- **Negative controls:** (a) non-annihilator `M'=3` with chain `[0,3]`, step `[3]`: `Omega!=0` at 18 non-solution `v in [0,26]` (e.g. `v=1:7, 2:12, 4:10`) even though `Omega=RHS`; confirms annihilation is required. (b) wrong signed convention `C_{-b}:=+C_b` on the signed chain: identity failures 35, support failures 30; the minus sign is essential. (c) even step `[0,2,9]` steps `(2,7)` is outside the odd quotient family `C_b`; oddness is structural.

### 3.2 Rank-3 test via confluent determinant (3.2)

Same curve `E/F_13`, base points `R_1=P=(4,2)`, `R_2=2P=(8,1)`, `R_3=4P=(11,2)` in the order-9 subgroup; distinct `x=[4,8,11]`, `Z=[4,2,4]`, all killed by `M=9`. We implemented the confluent determinant formula (3.2) for arbitrary signed index vectors and validated it:
- rank-1 axis `W_{(n,0,0)}=W_n(rank1)` for `n in [-8,8]`: 0 failures;
- known boundary rank-2/rank-3 values (`(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,-1,0),(2,-1,0),(-2,1,0)`): 0 failures;
- box `[-2,2]^3` (125 vectors): `W_v=0 <=> v_1+2v_2+4v_3=0 mod 9` (i.e. `R_v=O`) 0 failures; oddness 0 failures.

Then Proposition 3.2 was tested on 7 vectors for:
- original chain `A=[0,1,4,9]`, `b=[1,3,5]`;
- signed negative-step chain `A=[0,-1,4,9]`, `b=[-1,5,5]` (sum 9, odd, non-monotone endpoints, negative step `-1`).

| v | R_v=O? | Omega_orig | RHS_orig | match | Omega_sgn | RHS_sgn | match | support OK? | partial-zero h (orig/sgn) |
|---|---:|:---:|---:|---:|:---:|---:|---:|:---:|:---:|:---:|
| (0,0,0) | yes | 10 | 10 | yes | 10 | 10 | yes | yes | none/none |
| (1,0,0) | no | 0 | 0 | yes | 0 | 0 | yes | yes | none/`[1]` |
| (1,1,0) | no | 0 | 0 | yes | 0 | 0 | yes | yes | none/none |
| (1,1,1) | no | 0 | 0 | yes | 0 | 0 | yes | yes | none/none |
| (2,-1,0) | yes | 9 | 9 | yes | 3 | 3 | yes | yes | none/none |
| (1,0,2) | yes | 10 | 10 | yes | 10 | 10 | yes | yes | none/none |
| (-1,1,1) | no | 0 | 0 | yes | 0 | 0 | yes | yes | none/none |

Summary: identity failures 0, support failures 0 on all 7 vectors. At `v=(1,0,0)`, the signed endpoint `A_1=-1` makes index `A_1v+e=(0,0,0)`, so `p_1=W_0^2=0`; identity and support still hold. **Caveat:** the rank-3 signed chain uses short negative steps `(-1,5,5)` to keep determinant sizes small; the full base-5 carry chain `(-1,-15,25)` was checked exactly in rank 1, and its quotient factorization is the algebraic identity already verified there.

---

## 4. Full cost accounting

### 4.1 Where h0, h1 enter the paper's bounds

The relevant bounds from Zhang Sec. 4.3, 5, 8, 9, 10 are:

\[
e_0=h_0H_W^2+(H_C+2)^2\sum_{\nu=1}^{h_1}b_\nu^2,\qquad
K\ge\max\{4Y^2,\,128s^2(e_0+1)\},\qquad K\le Y^2D^*,
\]
\[
N_f\le D^*Y^4,\qquad
\text{node cost}\le D^*Y^4n^{d'/2}\ (d'\le d),\qquad
T\le D^*\bigl(Y^{10}+Y^6n^{d/2}\bigr),
\]

where `D^*=2^{O(sqrt n)}`, `H_W<=Y D^*`, `H_C<=D^*`, `b_nu<=Y`, `s=O(a+gd)` is the number of column/base points, branches are `2^s`, column `j` has at most `2j-1` exclusions (total at most `s^2-1`), and `d'<=h_1<=d` is the number of intervals per separated term. Also `log_2 Y = n/d+O(sqrt n)` with `d~alpha sqrt(n/log_2 n)`.

Effects of signed recoding:

| Quantity | Effect |
|---|---|
| Chain terms `t` | worst `2d -> d+1` (factor ~1/2); empirical average ratio ~0.70-0.80 |
| Ordinary factors `h0` | worst `4d-1 -> 2d+1` (factor ~1/2); empirical avg ratio ~0.67-0.79 |
| Quotients `h1` | worst `d -> d` **unchanged**; exhaustive `h1_max` never decreased, average slightly increased |
| `e0` proxy | worst bound ratio `(2d+1+9d)/(4d-1+9d) ~ 0.85`; actual quotient lists often >1 pointwise, avg ~0.95-0.99 at `d=8,12` |
| `K` | worst proxy `K_S/K_U ~ e0_S/e0_U ~ 0.85` (same factor); no `Y`-power change; still `D^*Y^2` bound |
| Branch count `2^s` | unchanged (`s=O(a+gd)` same) |
| Columns/exclusions | unchanged; same `O(a+gd)` columns and `s^2-1` exclusion budget; top carry uses only `Y^j` shifts `j<=d-1` |
| Normalization | change-of-basis `J(v)`, `C_{b,Tv}=J(v)^{b^2-1}\tilde C_{b,v}` structurally unchanged; endpoint coefficient digits remain `O(Y)` with `|A_j|<Y^d`, so no new column level |
| Negative-step signs | each `C_{c_h,v}` contributes a single constant `sgn(c_h)`; absorbed in existing external coefficient `c_rho in k^x`; no new `Q_rho`, branch, or character sum |
| Node/frequency/`Y` powers | `N_f<=D^*Y^4`, nodes `D^*Y^2`, outer `D^*Y^8`, `Y^10`, `Y^6` all unchanged |

### 4.2 Numerical proxy at illustrative bit sizes

Using the paper's parameter rule `a=ceil(sqrt n)`, `d=ceil(sqrt(12n/ceil(log2 n)))`, `g=ceil(a/d)`, `B=2^{2ceil(n/(2a))}+1`, `Y=B^g`, `s_proxy=a+gd`, `T1log=10log2Y`, `T2log=6log2Y+(d/2)log2n`, `Xn=sqrt(n log2 n)`:

| n | a | d | g | log2Y | s | T1log | T2log | T1/Xn | T2/Xn | h0 U/S | log2 e0 U/S (worst proxy) | ratio | log2 K U/S |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 12 | 15 | 1 | 12.000 | 27 | 120.00 | 124.50 | 4.009 | 4.159 | 59/31 | 31.60/31.38 | 0.856 | 48.11/47.89 |
| 256 | 16 | 20 | 1 | 16.000 | 36 | 160.00 | 176.00 | 3.536 | 3.889 | 79/41 | 40.02/39.79 | 0.853 | 57.36/57.13 |
| 384 | 20 | 23 | 1 | 20.000 | 43 | 200.00 | 218.73 | 3.483 | 3.809 | 91/47 | 48.22/47.99 | 0.852 | 66.07/65.84 |
| 521 | 23 | 26 | 1 | 24.000 | 49 | 240.00 | 261.33 | 3.500 | 3.811 | 103/53 | 56.40/56.16 | 0.852 | 74.63/74.39 |

The finite-size `T2/Xn` approaches the asymptotic `sqrt(12)` from above as `n` grows; chain recoding does not change either `T1` or `T2`. At `n=256`, the proxy reproduces the practical model `K~2^57.4`; under `(H_W=Y,H_C=1,sum b^2=dY^2)` direct computation gives `e0~2^40.02`, whereas the practical engineering note quoted `e0~2^38.0` (an apparent 2-bit arithmetic slip while its `K` value matches). Even the signed worst-case `K` proxy saves only ~0.23 bits (`57.36 -> 57.13`) at `n=256`, and with actual digit/quotient statistics the saving is smaller (often negative pointwise for small `d`).

### 4.3 Stopping rule check

- Extra branches? **No** (`2^s` unchanged).
- Extra normalization or column level from the top carry? **No**: `c_d=1` has `C_1=1`, the quotient factors use only `Y^j` for `j<=d-1`, and increasing-place endpoints satisfy `|A_j|<Y^d`. (If an arbitrary non-increasing step order were used, endpoints could be `<2Y^d`; even that is avoidable by ordering, so it is charged as zero here.)
- Does signed recoding dominate? **No**: `h1_max` never decreases in the exhaustive range, `e0` proxy is often pointwise worse, and the h0 saving is partially offset by the unchanged/larger quotient-square term `9 sum b_nu^2`.
- Does it improve the leading constant or any `Y` power? **No**. `T <= D^*(Y^10+Y^6n^{d/2})` and the leading `sqrt(12)` remain unchanged. It does not halve the interval exponent `d/2` (the `2.449490` sensitivity row requires halving `h1/interval` exponent, which is not achieved).

**Conclusion:** stop the idea as a leading-constant or practical-ECDLP lever. Keep the signed chain extension as a correct algebraic simplification with a modest, input-dependent hidden-factor saving (chain summands ~0.5 worst/~0.7 typical, ordinary net factors ~0.5 worst; partial offset in `e0/K` because quotient counts are unchanged and often rise pointwise). No O(n^(1/3)) or practical ECDLP claim is made.

---

## 5. Reproducibility

Run:

```text
python c10_signed_chain_toy.py > c10_signed_chain_output.txt
```

Deterministic fixed seed `20261216`; pure standard-library Python; 789,444 exhaustive inputs + 12,000 random samples + exact F13 rank-1/rank-3 checks; runtime ~10.4 s (well below 120 s). Saved output matches all numbers quoted above.
