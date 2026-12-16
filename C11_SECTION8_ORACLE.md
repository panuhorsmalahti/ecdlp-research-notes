# C11_SECTION8_ORACLE.md

**Assignment:** C11-04 — one genuine small end-to-end exact oracle for a complete Section-8-style node.  
**Date:** 16 December 2026.  
**Deliverables (only these three files were created; no existing file was modified):**
- `C11_SECTION8_ORACLE.md` (this note)
- `c11_section8_oracle.py` (deterministic script; standard library + `mpmath` interval arithmetic)
- `c11_section8_oracle_output.txt` (saved run: **541/541 assertions passed, 0 failed, 27.45 s**, Python 3.13, `mpmath 1.3.0`)

**Bottom line.** The fixture is
\[
R=(\mathbb Z/27\mathbb Z)[X]/(X^3+2X^2+1)\simeq \mathrm{GR}(27,3),
\]
with two genuine shell-table levels from Lemma 6.1 (`A=2,B=5,h=1`, exact cutoff `m=4`), rational shell weights `c=(1,0,1/3,0,2/3)` (cleared table `a=3c=(3,0,1,0,2)`), hence `D_w=3^2=9`, `e=2`, `M_0=3^{e+1}=27`; and the genuine signed cone difference
\[
\chi(\nu,k)=\mathbf 1_{\nu\ge0}-\mathbf 1_{k<0}.
\]
At the interpolation node `lambda* = X = (0,1,0) in R`, all five independent evaluations return the **same** ring element
\[
T^{(1)}=T^{(2)}=T^{(3)}=T^{(4)}=T^{(5)}=(0,9,0)=9X\pmod{27}.
\]
This is a **nonzero nonunit** in `R` (`9X != 0`, divisible by `3`). After the C9-style series undo and late division by `9`, the low coefficients of `H_can(t) = 25 * sum_{support} chi * U(t)^{P(z)} * t^{E(z)} mod t^2` are
\[
H_{\rm can}(t)\bmod 3 = (1,0) = 1\in (\mathbb F_3)[t]/(t^2)
\]
(i.e. coefficient tuples `[(1,0,0),(0,0,0)]` in `R mod 3`), and the interpolated/undone/divided result agrees. All required phenomena are present: two shell levels, characteristic-three denominator, modulus 27, genuine cone difference, both slope signs (`+1` at `k>=0`, `-1` at `k<0`), negative separated exponents (`P` negative on 10 support points and `E=-1` at 8 off-support points, including four cancelling side-pairs), and 17 of 18 interpolation node values are nonzero nonunits (one zero node value at `lambda=-1`, where `U(-1)=3+6X` is itself nonzero nonunit).

All four requested negative controls fail as expected; details are in Section 3. The script stops after this first complete reproducible comparison. **No `O(n^{1/3})`, practical-ECDLP, subexhaustive, or leading-constant claim is made.**

---

## 1. Fixture construction and provenance of every piece

### 1.1 Ring and lift

- `R = (Z/27Z)[X]/(f~)`, `p=3`, `e=2`, `m=3`, `M_0=3^{e+1}=27`.  
- `f~ = X^3 + 2X^2 + 1` with lower coefficients `[1,0,2]` (a monic lift of `f = X^3+2X^2+1 mod 3`; irreducible over `F_3`, so `R` is the unramified cubic extension `GR(27,3)` and its residue field is `F_{27}` with `26` nonzero residues).  
- Ring elements are coefficient triples in `[0,27)^3`; inverse uses the paper's Hensel formula `b(1+x+x^2)` after inverse mod 3 (`lifting.tex` §7.1). This matches the C9 fixture (`CODEX9_INTERPOLATION_OPTION.md` B3-1/B3-2) in characteristic three but uses a smaller cubic extension so that `N'=18 <= 26` nodes suffice.

### 1.2 Two shell levels with denominator 3 (real Lemma 6.1 fixture)

Source: `zhang_tex/shells.tex` Lemma 6.1 and Example 6.2; the C9/C10 shell checks. We use the **real shell identity** for `A=2`, `B=A^2+1=5`, `h=1`, with the one-coordinate count
\[
a_j(r)=\#\{(v,w)\in\mathbb Z^2:\ v^2+w^2=j,\ v+2w\equiv r\pmod 5\}.
\]
The paper's general cutoff is `H_1=floor((4B)^2/12)=33`; we use the smaller exact cutoff `m=4`, because the exact enumeration gives only shells `j=0,1,2,4`:
\[
\begin{array}{c|ccccc}
r & a_0(r)&a_1(r)&a_2(r)&a_3(r)&a_4(r)\\ \hline
0 & 1&0&0&0&0\\
1,2,3,4 & 0&1&1&0&1
\end{array}
\]
The rational vector
\[
c=(c_0,c_1,c_2,c_3,c_4)=\left(1,0,\frac13,0,\frac23\right)
\]
satisfies
\[
\sum_{j=0}^{4}c_j a_j(r)=1\quad\text{for every }r\in\mathbb Z/5\mathbb Z,
\]
verified by the script. Clearing the positive denominator `3` gives table weights
\[
a=D\,c=3c=(3,0,1,0,2),
\]
with cleared sum `3` on every label. This is a **reconstructed reduced shell fixture** (not Example 6.2's `h=2,H=66` vector `(1,-15,1/3)`), and it preserves the required characteristic-three denominator and two-level structure without simplifying them away: one level has `D_i=3`; two levels have `D_w=3*3=9=3^2`, so `e=2` and `M_0=p^{e+1}=27`.

Each level has shell variables `(v_i,w_i) in Z^2` with index `J_i=v_i^2+w_i^2 <= 4`. Counts: `J=0:1`, `J=1:4`, `J=2:4`, `J=4:4` (`13` table-range tuples per level; `9` tuples with nonzero table weight `J in {0,2,4}`). The total cleared weight over all shell tuples of one level is
\[
1\cdot3+4\cdot0+4\cdot1+4\cdot2=15,\qquad 15\cdot 15=225=9\cdot25,
\]
so the two-level rational shell factor is `5*5=25`, and the cleared two-level factor is `9*25=225`. In the separated sum the two levels are independent shell blocks `(z_1,z_2)`; the full table-range tuple count is `60*13*13=10140`, nonzero-weight tuples `60*9*9=4860`, cone-support nonzero tuples `30*81=2430`.

### 1.3 Outer cone variables and signed difference

Source: `zhang_tex/tate.tex` eq. (cone) and `shells.tex` §6.2 slope splitting; C9 B3-2 toy domain. Variables
\[
l\in[-1,1],\qquad \nu\in[-2,2],\qquad k\in[-2,1]
\]
(`3*5*4=60` domain points). Define
\[
E(z)=T_l+T_{\nu+1}+\nu k,\quad T_n=\frac{n(n-1)}2,
\]
\[
P(z)=\nu k+l-1.
\]
(The `-1` in `P` does not change the shifted exponent on support: its strict shift is `s_P=7`, so `P+s_P = nu*k+l+6`; it makes `s_P=7 mod 3 != 0`, so the series edge undo is nontrivial modulo 3 and the divide-before-undo control is meaningful.)

The signed cone difference is expanded as two sides:
\[
\chi(\nu,k)=\mathbf 1_{\nu\ge0}-\mathbf 1_{k<0}.
\]
Counts over the 60-point box:
- support `chi=+1`: `nu>=0,k>=0` (both slope signs present via `k>=0`) — **18** points;
- support `chi=-1`: `nu<0,k<0` (the `k<0` slope sign) — **12** points;
- off support with both indicators `1` (`nu>=0,k<0`, cancellation side pair) — **18** points;
- off support with both indicators `0` (`nu<0,k>=0`) — **12** points.

Bounds over the full domain:
- `P in [-6,4]`, strict positive shift `s_P=1-(-6)=7`, `u_P=4`, `u_P+s_P=11`; on support `P` is negative at 10 points (e.g. `(l,nu,k)=(-1,-1,-1)` has `P=-1`, `E=2`).
- `E in [-1,6]`; on support `E in [0,6]`, so `E*=6`. Negative `E=-1` occurs at **8 off-support points**, split into 4 cancelling side-pairs with `ind_A=ind_B=1` (e.g. `(0,1,-2)` and `(0,2,-2)`, both indicators `1`, `chi=0`) and 4 points with both indicators `0` (e.g. `(0,-2,1)`, `(0,-1,1)`). Thus the negative separated exponent is genuinely present on the expanded sides and cancels only between the two sides at the node, never as a negative power of the formal variable `t`.

### 1.4 Unit base, positive shifted local term, node count, target

Source: `lifting.tex` eqs. (ibasis)/(positives), `cost.tex` eq. (localterm), C9 B3-1/B3-2. Take the truncated series ring modulo `t^2` (`K=1`) with unit base
\[
U(t)=1+a t,\qquad a=1+3X\in R,\qquad U'(t)=1-a t\pmod{t^2}.
\]
Since `U(0)=1`, `U` is a unit series and `U U'=1 mod t^2`. On support `E>=0`, keep the explicit monomial `t^E`. The new shifted separated sum is
\[
P_{\rm new}(t)=225\sum_{z\in\text{support}}\chi(z)\,U(t)^{P(z)+s_P}t^{E(z)}
\pmod{27},\qquad \deg_t P_{\rm new}< N'.
\]
Node count from the improved shift (C9-1):
\[
N'=1+E_*+K(u_P+s_P)=1+6+1\cdot 11=18.
\]
There are `26` nonzero residues in `F_{27}`; the first `18` distinct nonzero lifts form the interpolation node set.

At a scalar node `lambda in R`, the local positive-exponent term used in the separated sum is
\[
225\,\chi(z)\, U(\lambda)^{P(z)+s_P}\,\lambda^{E(z)+s_E}\,(\lambda^{-1})^{s_E},
\quad s_E=2,
\]
which equals `225 chi U(lambda)^{P(z)} lambda^{E(z)}` for `E>=-1` on the full domain because `lambda` is a unit and exponents are strictly positive (`P+s_P in [1,11]`, `E+s_E in [1,8]`, `s_E=2`). The local positive-exponent budget is
\[
W=(u_P+s_P)+(E_{\max}+s_E)+s_E=11+8+2=21,\qquad D_Z=(m-1)W=2\cdot21=42.
\]
We choose `lambda* = X = (0,1,0) in R` (one of the 18 nodes). Base representative polynomials over `Z` at `lambda*`:
\[
U(\lambda^*)=[1,1,3],\qquad \lambda^*=[0,1,0],\qquad (\lambda^*)^{-1}=[0,25,26].
\]
The target node value is `T = P_new(lambda*)`; the script finds all five outputs equal to `(0,9,0)`.

### 1.5 Node statistics and direct canonical series

Of the 18 interpolation nodes:
- `U(lambda)` is nonunit at **1** node: `lambda=-1=(2,0,0)`, where `U(-1)=(3,6,0)=3+6X` is a **nonzero nonunit**, `U(-1)^3=0`, and `U_sh(-1)=U(-1)^7=0` (no inverse at that node);
- separated-sum values: **1** zero node (`lambda=-1`), **17** nonzero nonunits, **0** units. In particular `lambda*` has value `(0,9,0)`, and `U(lambda*)` is a unit `[1,1,3]`.

Direct canonical series (`25 = 5*5` rational shell factor):
\[
H_{\rm can}(t)=25\sum_{z\in\text{support}}\chi(z) U(t)^{P(z)}t^{E(z)}\pmod{t^2},
\]
computed with signed unit-series powers (negative `P=-1` on support handled by series inverse) gives
\[
H_{\rm can}(t)=[(19,0,0),(0,12,0)]\quad(\text{coeffs of }t^0,t^1),
\]
\[
D_w H_{\rm can}=9H_{\rm can}=[(9,0,0),(0,0,0)]\pmod{27},\qquad
H_{\rm can}\bmod 3=[(1,0,0),(0,0,0)].
\]

---

## 2. Five independent outputs and reconciliation

All five are evaluated on the same fixture and the same node `lambda* = X`; `(2)` also performs the full t-interpolation/late division pipeline.

### (1) Brute-force separated sum in the lifted ring `R`

The script enumerates all `60*13*13=10140` table-range tuples (including zero table weights), checks `4860` nonzero-weight tuples, and sums the `2430` cone-support nonzero-weight tuples with exact `R` arithmetic and positive exponents. It also checks that the factorized outer sum equals a direct full-tuple loop at `lambda*`.

- `T1 = (0,9,0)`, nonzero nonunit; full brute-force loop time `0.079 s`.
- Fails as a reference for nothing; this is the exhaustive ring reference.

### (2) Integer polynomial `Z(X)` reconstruction + interpolation with late `p^e` division

Represent each base at `lambda*` by its integer polynomial in `[0,27)[X]` of degree `<3` and form the **ordinary integer polynomial product** (no reduction mod 27 or `f~` until after summing)
\[
Z(X)=225\sum_{z\in\text{support}}\chi(z)\,
U(\lambda^*)^{P+s_P}\,
(\lambda^*)^{E+s_E}\,
((\lambda^*)^{-1})^{s_E}\in\mathbb Z[X].
\]
Measured:
- exact `Z(X)`: actual degree **33** (certified bound `D_Z=42`), `max |coeff| = 4,865,525,206,425` (**43 bits**, `log2=42.1457`);
- certified coefficient bound from l1 norms (`||U||_1=5`, `||lambda||_1=1`, `||lambda_inv||_1=51`):
  `U_Z_cert = 225*30*5^11*1^8*51^2 = 857,263,183,593,750` (**50 bits**, `log2=49.6067`);
- reducing `Z(X)` mod `(27,f~)` gives `T2 = (0,9,0)`, equal to `T1`.

C9-style interpolation over `R`: interpolate the 18 node values (Newton over `R`, unit node differences because residues are distinct), obtaining a polynomial of actual degree **16 `< N'=18`** (time `0.037 s`). Its low coefficients:
- raw before undo: `[(9,0,0),(9,0,0)]`;
- multiply by `U_sh^{-1} = (U'(t))^7 = (1-a t)^7 mod t^2`: `[(9,0,0),(0,0,0)] = 9 H_can`;
- all coordinates divisible by `9`; divide coordinates by `9` and reduce mod `3`: `[(1,0,0),(0,0,0)] = H_can mod 3`.
- Alternative order (divide raw low coefficients by `9 mod 3`, then multiply by `U_sh^{-1} mod 3`) agrees.

### (3) Auxiliary-prime discrete-log evaluation and CRT

Threshold from `arithmetic.tex` §8.1: odd prime `ell > D_Z + sum_j deg V_j + 2 = 42+5+2=49`. Bases are `U(lambda*)`, `lambda*`, `(lambda*)^{-1}` (degrees `2,1,2`, sum `5`). Take consecutive primes `ell>49` until product `>2 U_Z_cert`; the first complete reconstruction uses **9 primes**:
\[
53,59,61,67,71,73,79,83,89,
\]
with product `38,655,288,426,304,091` (**56 bits**, `log2=55.1015`) `> 2 U_Z = 1,714,526,367,187,500` (51 bits). No prime was skipped for killing a whole base representative.

At each prime:
- find a primitive root `rho` of `F_ell^*`, build the full power table `rho^j` and log table. Primitive roots tested: `2,2,2,2,7,5,3,2,3` with trial counts `1,1,1,1,6,4,2,1,2`; power/log table lengths: `ell-1 / ell` each; total power-table entries `626`, log-table entries `635` (sum `1261`).
- choose `D_Z+1=43` distinct field elements `x_s` avoiding roots of the three base polynomials (skipped root counts per prime: `3,4,1,3,2,1,1,2,3`), plus one extra check point.
- at each `x_s`, map nonzero base values to exponents `e_U, e_lambda, e_lambda_inv`; combine all powers into a single cyclic exponent
  \[
  A(z)=\big((P+s_P)e_U+(E+s_E)e_\lambda+s_E e_{\lambda^{-1}}\big)\bmod(\ell-1),
  \]
  and evaluate the exact residue
  \[
  Z_\ell(x_s)\equiv 225\sum_{z\in\text{support}}\chi(z)\rho^{A(z)}\pmod\ell
  \]
  using the power table and the exact shell weight sum `225=15*15` (30 outer support terms per point; `43*9=387` X-point evaluations total, time `0.995 s`). Interpolate the degree-42 polynomial in `X` mod `ell`, verify at the extra check point, and verify all 43 coefficients against `Z_ref mod ell`.
- Signed CRT across the 9 primes recovers every coefficient exactly; maximum reconstructed coefficient equals `Z_ref`'s `4,865,525,206,425`, all within `U_Z_cert`; reducing mod `(27,f~)` gives `T3=(0,9,0)`.

### (4) Exact finite Fourier reconstruction (cyclotomic rings, no floats)

Two exact Fourier pieces:

1. **Shell table factor (full cyclotomic convolution).** For period `L=8h(m+1)=80` and `zeta=zeta_80`, expand each level's table function on the shell box (`J<=4`) by finite Fourier inversion:
   \[
   \sum_{J} a_{J}\mathbf 1_{J\le4}
   =\frac1{80}\sum_{b=0}^{79}
   \Bigl[\sum_{j=0}^4 a_j\zeta^{-bj}\Bigr]
   \Bigl[\sum_{J=0}^4 \mathrm{cnt}_J\zeta^{bJ}\Bigr],
   \quad (\mathrm{cnt}_0,\ldots,\mathrm{cnt}_4)=(1,4,4,0,4).
   \]
   The script computes `sum_b A_b(z) G_b(z)` in `Z[z]/(z^80-1)` by exact cyclic convolution and reduces modulo `Phi_80(z)` (built exactly over `Z`). Remainder: constant **1200 = 80*15**, all nonconstant coefficients **0**; hence each shell level's exact Fourier factor is `15`, product `225`.
2. **Cyclic phase / outer factor (exact root-of-unity collapse).** At each prime `ell`, `N=ell-1`, set `f(a)=` least nonnegative representative of `rho^a mod ell` in `[0,ell)`. Expand
   \[
   f(a)=\sum_{c=0}^{N-1}\widehat f_c\zeta_N^{ca},\qquad
   \widehat f_c=\frac1N\sum_{u=0}^{N-1} f(u)\zeta_N^{-cu}.
   \]
   For an outer term with exponent `A`, the inverse DFT is
   \[
   \frac1N\sum_{u=0}^{N-1}f(u)\sum_{c=0}^{N-1}\zeta_N^{c(A-u)}.
   \]
   The inner root sum is collapsed exactly by cyclotomic orthogonality,
   \[
   \sum_{c=0}^{N-1}\zeta_N^{cd}
   =\begin{cases}N,&N\mid d,\\0,&N\nmid d,\end{cases}
   \]
   (geometric series `(1-zeta_N^{dN})/(1-zeta_N^d)=0`); no floating point is used. The script verifies the full inversion identity for all `A mod N` at every prime (`852,200` exact root-collapse steps), evaluates every outer support term, and multiplies by the exact shell factors `15^2=225`.

Interpolated values and degree-42 polynomials mod `ell` agree identically with method (3) at all 9 primes and all 43 X points; CRT gives `T4=(0,9,0)`. Total time for this section: `24.56 s` (the exact shell `Phi_80` slice and the root-collapse loops dominate).

Fourier tuple count: `80` table frequencies per level, `N=ell-1` cyclic frequencies per prime, hence `80*80*(ell-1)` Cartesian frequency tuples per prime and **4,006,400** total across the 9 primes. As noted in Section 5, the computation is factorized because in this toy the unit exponents depend only on `(l,nu,k)`, not on shell coordinates; the Cartesian product is reported as the paper's frequency count, not iterated.

### (5) Certified numerical damping with direct finite Gaussian enumeration

Parameters from `arithmetic.tex` §8.2:
- `h=2` tables, `m=4`, `L'=8h(m+1)=80`;
- effective mass bound `B_* = 60*(1+ceil(sqrt(10)))^4 = 60*625 = 37,500` (`ceil(log2 B_*)=16`), where `60` is the finite outer box cardinality and `(1+ceil(sqrt 10))^4` is the two-block Gaussian mass bound for `V/2` (inverse row sum `U=10`, `s=4` shell variables);
- `P_0 = 8 + 2 ceil(log2 ell)`;
- `P_f = P_0 + ceil(log2 B_*) + h ceil(log2 A_*) + 12` with `A_*=ell`; actual values `P_f=60` for `ell=53,59,61` and `P_f=64` for `ell=67,71,73,79,83,89`.

For one shell level the script evaluates the damped Fourier factor in interval arithmetic (`mpmath.iv`, complex intervals):
\[
T=\sum_{b=0}^{79} C_b G_b,
\]
\[
C_b=\frac1{80}\sum_{j=0}^4 a_j e^{\pi P_f j/5}e(-bj/80),
\]
\[
G_b=\sum_{(v,w)\in[-R,R]^2}
e^{-\pi P_f(v^2+w^2)/5}e\bigl(b(v^2+w^2)/80\bigr).
\]
- **Direct finite Gaussian enumeration:** radius `R=2`, all `(2R+1)^2=25` shell integer pairs per level per frequency `b` (norm counts in box: `J=0:1, 1:4, 2:4, 4:4, 5:8, 8:4`), `80` frequencies `b=0..79`; shell block factors are identical for the two levels and squared (`15^2` exact value).
- **Explicit tail bound:** outside the square `[-R,R]^2`, with `a=pi P_f/5`,
  \[
  S_{\rm tail}=\sum_{n\ge R+1}e^{-a n^2}
  \le \frac{e^{-a(R+1)^2}}{1-e^{-a(2R+3)}},\qquad
  \sum_{n\in\mathbb Z}e^{-a n^2}\le 1+\frac{2e^{-a}}{1-e^{-3a}},
  \]
  \[
  \Delta_{\rm tail}\le 6e^{4\pi P_f/5}\cdot 4 S_{\rm tail}\Bigl(1+\frac{2e^{-a}}{1-e^{-3a}}\Bigr).
  \]
  This also bounds all leakage of the damped table identity outside `J<=m`; for `R=2`, `Delta_tail = 3.29329e-81` (`P_f=60`) or `1.14848e-86` (`P_f=64`).
- **Certified interval computation:** with `dps=120`, the maximum `|T-15|_upper + tail` is `3.34e-49`, global max error bound on `T^2*H` vs `225H` is **`6.11e-45 < 1/4`**; every prime and all `387` X-point values round uniquely and match the exact direct target. (A charged failed precision attempt at `dps=25` for `ell=53` gave error bound `1.19e87 > 1/4`, recorded in the output.)
- The outer block is a finite box (`60` points) with exact cyclic-phase sum `H`; the numerical damping is certified on the two infinite `Z^2` shell blocks. Multiplying `T^2*H` and rounding recovers `225H`, then interpolating/CRT gives `T5=(0,9,0)`. High-precision damping time `1.037 s`.

### Reconciliation table

| Output | Method | Value in `R` at `lambda*=X` | Equals `T1`? |
|---|---|---:|---|
| (1) | exhaustive lifted-ring separated sum (2430 cone-support nonzero tuples) | `(0,9,0)` | reference |
| (2) | exact integer `Z(X)` reduction; 18-node interpolation + undo + late `/9` | `(0,9,0)`; `H_can mod 3=[(1,0,0),(0,0,0)]` | yes |
| (3) | 9 prime powers/logs, 387 X-point evaluations, cyclic phase, signed CRT | `(0,9,0)` | yes |
| (4) | exact `Phi_80` shell Fourier + exact root-collapse inverse DFT | `(0,9,0)` | yes |
| (5) | certified interval damping, `R=2`, `dps=120`, rounded `225H` | `(0,9,0)` | yes |

All five reconcile **modulo 27** in `R`; outputs (2) and the direct series also reconcile **after late division by 9** modulo 3.

---

## 3. Negative controls

| Control | What was changed / attempted | Measured outcome (expected failure confirmed) |
|---|---|---|
| Early division (i): divide-before-undo | Divide the cleared low coefficients by `9`, reduce mod 3, and omit the series edge undo | recovered `[(1,0,0),(1,0,0)]` vs correct `H_can mod 3=[(1,0,0),(0,0,0)]`; **1/2** low coefficients wrong |
| Early division (ii): Example 7.1 node-value division | In `(Z/9)[t]`, `K=1`, polynomial `3+t^2`: low coefficient `3` is divisible by 3, but node value at `t=1` is `4 != 0 mod 3` | dividing node values early is nonintegral/undefined; confirms node values cannot be divided before interpolation |
| Early division (iii): nonunit node `lambda=-1` | At `lambda=-1=(2,0,0)`, `U(-1)=(3,6,0)` is nonzero nonunit; `U(-1)^3=0`; `U_sh(-1)=U(-1)^7=0` | node-value inverse of `U_sh(-1)` does not exist; the nonunit-node obstruction is explicit |
| Independent / inconsistent lifts (i) | `Z/9` lift ambiguity: residue 1 lift `1` vs `4`, with residue 2 lift `2`: sums `1+2=3` vs `4+2=6`; divide by 3 mod 3 | `1` vs `2`; different after division (p=3 analogue of Example 7.1) |
| Independent / inconsistent lifts (ii) | In the actual fixture, use independent lift `U_B(t)=U_A(t)+3t` (same residue mod 3) on the redundant shell class `J_1=2` (weight 4), keeping `U_A` on the other shell classes (weight 11) | same-lift residual on the 18 cancelling off-support points: `0/18` nonzero; inconsistent weighted residual nonzero on `12/18`; node value changes from `(0,9,0)` to `(9,0,18)`; recovered mod-3 low coefficients mismatch **1/2** |
| Wrong cone sign | Replace `chi = 1_{nu>=0} - 1_{k<0}` by `-chi` | node value `(0,9,0)` becomes `(0,18,0)`; recovered mod-3 low coefficients mismatch **1/2** |
| Omitted radial/tail term | Certified damping with truncation radius `R=1` instead of `R=2` (box has 9 points, omits `J=4` shell points and beyond) | `|T_R1-15|_upper+tail = 32.0`, max error bound **`593,216 > 1/4`**; rounded residues mismatch on **42/43** X points at `ell=53` |
| Extra: malformed undo-at-node | Multiply node values by `U'(lambda)^s` before interpolation, then undo only via series inverse | recovered mod-3 low coefficients mismatch **2/2** |

---

## 4. Counts, heights, precision, memory, runtime (exhaustive reference vs toy evaluator)

### 4.1 Measured quantities

| Quantity | Measured value |
|---|---|
| Ring / modulus | `R=GR(27,3)`, `p=3`, `e=2`, `M_0=27`, `f~=X^3+2X^2+1` |
| Shell levels | 2; `h=1`; cutoff `m=4`; rational `c=(1,0,1/3,0,2/3)`; cleared `a=(3,0,1,0,2)`; `D_w=9` |
| Shell tuples per level | `13` table-range (`J=0,1,2,4`), `9` nonzero-weight (`J=0,2,4`), total table weight `15`; two-level scalar `225` |
| Outer domain / cone support | `60` domain points; `30` support (`18` with `chi=+1`, `12` with `chi=-1`); `18` off-support cancel, `12` off-support zero |
| Average node tuple counts | full table-range `10140`; nonzero weight `4860`; cone-support nonzero `2430` |
| Exhaustive node brute-force time | `0.079 s` for the full 10,140-tuple enumeration at `lambda*` |
| Interpolation nodes | `18` used (`N'=18`), `26` nonzero residues available; actual interpolated degree `16` |
| Node value statistics | `1` zero (`lambda=-1`), `17` nonzero nonunit, `0` units; `1` nonunit `U(lambda)` (`U(-1)=3+6X`); `lambda*` value `(0,9,0)` |
| Integer `Z(X)` | degree `33` (bound `42`); max coefficient `4,865,525,206,425` (`43 bits`, `log2=42.1457`); certified `U_Z=857,263,183,593,750` (`50 bits`, `log2=49.6067`) |
| Auxiliary primes | `9`: `[53,59,61,67,71,73,79,83,89]`; CRT modulus `38,655,288,426,304,091` (`56 bits`, `log2=55.1015`); all `>49` |
| Primitive-root tables | power tables `626` entries total; log tables `635` entries; total `1261`; primitive roots `[2,2,2,2,7,5,3,2,3]`; trial counts `[1,1,1,1,6,4,2,1,2]` |
| X-interpolation points | `43` per prime (`D_Z+1`), `387` total evaluations across primes; skipped root points per prime `[3,4,1,3,2,1,1,2,3]`; one extra check point per prime |
| Direct auxiliary evaluation time | `0.995 s` (9 primes, 387 X points, 30 outer support terms each) |
| Fourier frequencies / tuples | shell `80` frequencies per level; cyclic `N=ell-1` per prime; Cartesian `80*80*(ell-1)` per prime, total `4,006,400` over 9 primes; `852,200` exact root-collapse steps; shell exact `Phi_80` remainder constant `1200=80*15` and zero nonconstant terms |
| Fourier reconstruction time | `24.56 s` |
| Gaussian damping | `R=2`, `25` shell box points per level per `b`, `80` frequencies; effective `B_*=37,500` (`ceil log2=16`); `P_0=20` (`ell=53..61`) / `22` (`ell=67..89`); `P_f=60` / `64`; interval precision `dps=120`; charged failed precision attempt `dps=25` (`1` level; error bound `1.19e87 > 1/4`) |
| Certified damping error | radial tail bound `3.29329e-81` (`ell=53..61`) / `1.14848e-86` (`ell=67..89`); max `|T-15|_upper+tail` `3.34e-49`; global max rounded error bound `6.11e-45 < 1/4`; `0` mismatches |
| High-precision damping time | `1.037 s` |
| Peak memory | tracemalloc Python peak `1.155 MiB` (current `1.153 MiB`); process RSS not available on this runner |
| Assertions / runtime | **541 passed, 0 failed**; deterministic total **27.45 s** (under 5 min and well under 2 min in practice) |

### 4.2 Exhaustive reference cost vs claimed fast evaluator

Kept explicitly separate, as required:
- **Exhaustive reference (no factorization):** full table-range separated sum has `10140` tuples, `4860` nonzero-weight tuples, `2430` cone-support nonzero tuples; the direct ring reference loops `2430` terms per node, and interpolation uses `18` nodes. A full unfactorized auxiliary-prime evaluation at a scalar point would loop `30*81=2430` (or `4860` including zero support) shell/outer tuples per point, and `9` primes times `43` X points would be `9*43*4860 = 1,880,820` tuple evaluations. The direct canonical series uses signed powers for the negative support exponents.
- **Fast toy evaluator used for outputs (3)-(5):** because the unit exponents `P(z),E(z)` depend only on the outer variables `(l,nu,k)`, the shell sums factor exactly by the real shell identity: `sum_{shell tuples} a_{1,J1} a_{2,J2} = 15*15=225`. Hence the auxiliary-prime direct evaluator uses only `9*43*30 = 11,610` outer support-term lookups (not `1.88M` tuples), and the damped numerical evaluator uses `9*80*6 = 4,320` frequency/norm terms (rather than the Cartesian frequency product). The exact Fourier evaluator uses `4,006,400` Cartesian tuples only as the reported paper-style count and computes the factorized `Phi_80` shell slice plus `852,200` root-collapse steps.
- **Important:** this factorization is a **toy-specific surrogate reduction** (it relies on `P,E` being independent of shell coordinates). It is not a general subexhaustive evaluator, and no speedup or asymptotic claim is drawn from these finite counts.

### 4.3 Failed precision charge

One failed numerical precision level was deliberately attempted and charged: `dps=25` at `ell=53`, `P_f=60`, `R=2` gave `|T-15|_upper+tail = 2.83e42` and rounded error bound `1.19e87`, failing `<1/4`. Raising to `dps=120` gave interval error bound `6.11e-45 < 1/4` and zero round mismatches. This is recorded in the saved output; no hidden precision retries occurred.

---

## 5. Surrogate reductions, remaining gaps, and stopping rule

No mismatch remains between the five outputs on this instance; the remaining gap is representativeness, not reconciliation. The script and note explicitly label the surrogates:

1. **Shell/outer decoupling.** The unit exponents and cone indicators depend on `(l,nu,k)` only; shell variables appear only through the two exact shell tables. This makes shell sums factor to `15^2` and makes every cleared node value divisible by `9` (`225=9*25`). It preserves the required characteristic-three denominator, two-level structure, table periods, negative exponents and cone difference, but it is a reduction from a fully coupled §8 local term. Consequently the early-node-division obstruction is demonstrated both by the ring-level divide-before-undo failure and by the explicit Example 7.1 polynomial and nonunit `lambda=-1` inverse failure, rather than by a nondivisible node value at `lambda=-1` (the latter node value is zero because `U(-1)^3=0` while all support exponents after shift are `>=1`).
2. **Reconstructed shell vector and cutoff.** The two levels use the real `A=2,B=5,h=1` shell system at computed cutoff `m=4` with a rational solution having denominator `3`; this is smaller than Lemma 6.1's paper cutoff `H_1=33` and Example 6.2's `h=2,H=66` vector. It is not claimed to be the paper's full multidimensional shell system or its exact `D_w` for secp256k1; it is a genuine exact reduced fixture with denominator `3` per level and `D_w=9`.
3. **Finite outer box and damping scope.** The outer variables are confined by explicit affine intervals `(l,nu,k)`; this finite box supplies the outer mass factor `60` in `B_*`. The damped table Gaussian is positive definite only on the two shell blocks; no top-ball table `G0` or scalar-sphere table is instantiated. The outer frequency sum is therefore evaluated exactly as a finite sum, and the numerical interval certification covers the shell Gaussian enumeration, its explicit radial tail, and the table leakage bound.
4. **Factorized Fourier/damped evaluation.** The paper's Cartesian frequency product `N_f=80*80*(ell-1)` is reported (`4,006,400` total), but the computation factors because `P(z),E(z)` are independent of shell coordinates. General §8/§10 couplings would not factorize this way.
5. **Not implemented at scale.** No elliptic curve/elliptic net/Tate degeneration, branch polynomial `W_epsilon(S)`, Section 9 lattice-Gaussian recursion, or unrestricted fast Gaussian algorithm is implemented; only the complete small §8-style node arithmetic on an explicitly enumerated finite fixture is exact. No comparison with an asymptotic fast evaluator is made.
6. **Stopping rule.** The assignment says to stop enlargement after the first complete reproducible comparison. We stop here at the first complete 5-way reconciliation (all 541 assertions pass) and make no claim about `O(n^{1/3})`, practical ECDLP, new leading constants, or the full paper.

---

## 6. Reproducibility

Run from `workspace` in a standard shell with UTF-8 output:

```text
python -u c11_section8_oracle.py > c11_section8_oracle_output.txt
```

The script is deterministic (no randomness, fixed primes/nodes/domain), uses only the Python standard library plus `mpmath` interval arithmetic, and prints the complete transcript saved in `c11_section8_oracle_output.txt`. Recorded run: **541/541 assertions passed, 0 failed, 27.45 s**, peak tracemalloc Python memory **1.155 MiB**. The saved output was normalized to UTF-8 after capture; rerunning reproduces the same numeric transcript.
