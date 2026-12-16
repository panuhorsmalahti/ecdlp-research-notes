# C11_COUPLING_PHASE_OPTION.md

**Deliverables.** `C11_COUPLING_PHASE_OPTION.md` (this note),
`c11_coupling_phase_toy.py`, `c11_coupling_phase_output.txt`.
No existing workspace file was modified. The deterministic script runs in
**3.4 s** on this machine (Python 3.13, `mpmath`; all rank/SNF/algebra exact
rational/integer, finite-sum reconstruction checks at 60 dps). All calculations
are small exact §8/§9 algebra or toy fixtures; no `O(n^(1/3))`, practical ECDLP,
or new asymptotic claim is made.

---

## 0. Verdict

| Question | Exact/toy result | Stopping-rule status |
|---|---|---|
| Do genuine §8 digit-substituted phases have small cross-block Hessian rank? | **Not uniformly.** Example 6.2 / F1 digit phases have rank 1–2 across digit levels; the genuine last-difference quotient family with shared sphere digits has `factors|sphere` rank **1, 2, 3** for `t=1,2,3` factors, and by digit level rank **3, 6, 9** (`level0|top`), growing with factors/levels. F2 first-difference is a genuine phase-low-rank case (`l-side|w-side` rank 0), but its interval and table frequency tuples still couple the sides. | Stop for genuine families. |
| Is the finite-character interface cheap? | Exact number of interface slots is `|im(C mod M)| = prod_i M/gcd(d_i,M) <= M^r` (Smith invariants `d_i`), split by CRT prime powers as `prod_p p^{sum_i max(0,e_p-v_p(d_i))}`. For `M=12`, `t=1,2,3` generic gives **12, 72, 864** slots (naive `M^t`: **12, 144, 1728**; SNF factors can reduce exact `|im|`). By contrast the artificial decoupled control has **r=0, iface=1**, and the shared-column low-rank control has **r=1, iface=4**. | Stop: for genuine families `r` grows with the number of quotient factors `t` (and with levels); using the paper's own scaling (`d ~ sqrt(12 n/log2 n)`, `M=ell-1` with bit length `Omega(sqrt n)` from lifting/CRT bounds), `log2 M^r` restores/exceeds the saved interval-scale `log2 N_G ~ d log2 X_n`. Toy `n=256` illustration: `~840` bits vs `~110` bits. Even if `|im|` is smaller than `M^r`, it grows as a power of `M`. |
| Does phase decoupling reduce interval/dimension cost? | **No genuine family gives a cheap full-sum split.** Low phase-rank cases leave (i) shared shell/slope table weights and frequency tuple count `N_f` (Example 6.2 `N_f=4*1608^3` at `H=66`, or `1,492,992` at minimal `H=2`; F2 `N_f=331,776`), (ii) interval affine forms coupling digit levels/sides (`k=w-3l` in F2), and (iii) continuous Gaussian cross terms. | Stop. |
| What about real Gaussian cross terms? | Genuine shell Gaussian is diagonal across redundant digit levels/coordinates (Example 6.2 ranks 0; F2 has rank 1 from the odd-`L` parity substitution). After interval smoothing, A3 asymmetric leaf has exact cross entry `-3/16` (rank 1, positive definite `[[67/8,-3/16],[-3/16,67/8]]`); a synthetic dense interval control `s=4,d=6` has full `2x2` block rank **2**. `exp(-pi a xy)` on `{0..4}^2` has numerical rank **5/5** and is not periodic. | Stop: continuous Gaussian cross terms need separate exact/certified treatment (rational completed square/Schur or certified intervals as in codex9 / Appendix A), not finite-character `M^r` enumeration. |

**Bottom line.** Exact finite-character decoupling is a valid algebraic identity
and was verified pointwise and on genuine finite sums, but for genuine §8
families the coupling either has growing interface rank/cost (`M^r` with
`r` growing with quotient factors/levels and genuine `M=ell-1` growing with
`n`), or the zero/small phase rank is accompanied by nonlinear table weights,
shared frequency tuples, interval coupling, or continuous Gaussian terms that
stay coupled. Artificial decoupled/low-rank controls pass exactly because they
remove precisely these couplings.

---

## 1. Formal setting: quadratic phase, cross-block rank, finite-character identity

### 1.1 Phase denominator on the integer lattice

Let `e(t) = exp(2 pi i t)`. A rational quadratic phase `e(Q(z))` on `z in Z^s`
is written uniquely in the integer-valued basis
\[
Q(z)=c_0+\sum_i \ell_i z_i+\sum_i b_i\binom{z_i}{2}
     +\sum_{i<j} c_{ij} z_i z_j .
\]
Let `M` be the least common multiple of the denominators of these integral-basis
coefficients (the phase denominator / exponent). Then `q = M Q` is
integer-valued, `e(Q)=e(q/M)`, and its Hessian is the integer symmetric matrix
\[
H(q)_{ii}=b_i,\qquad H(q)_{ij}=c_{ij}\ (i<j).
\]
(The script computes `M`, `q`, `H(q)` exactly; for `Q=P/ell-1` this also detects
any further cancellation if all numerator coefficients share a factor with `M`.)

### 1.2 Decomposition and minimal cross-block rank

For a partition of the variables into blocks `z=(z_1,...,z_t)`, split the
Hessian into diagonal blocks and off-diagonal blocks `H_{ab}`. A block-separable
bilinear decomposition is
\[
Q(z)=\sum_{i=1}^t Q_i(z_i)+\sum_{j=1}^r A_j(z)B_j(z),
\]
with each `A_j` depending on one block and `B_j` on another block (or, for a
bipartition `A|B`, `A_j=A_j(z_A)`, `B_j=B_j(z_B)`).

* **Bipartition `A|B`.** The cross part is `z_A^T C z_B` with
  `C=H_{AB}(Q) in Q^{|A|x|B|}`. Since each product `A_j(z_A)B_j(z_B)` adds a
  rank-1 matrix to `C`, the minimal block-separable product count is exactly
  \[
  r_{\rm sep}=\operatorname{rank}_{\mathbb Q}(C).
  \]
  (Lower bound: rank subadditivity. Upper bound: rank factorization
  `C=sum_{j=1}^r u_j v_j^T`.)
* **Mixed-block algebraic product count.** If `A_j,B_j` are allowed to depend on
  *both* blocks, one product produces cross block
  `a_A b_B^T + b_A a_B^T`, of rank at most 2, so the algebraic product count can
  be `ceil(r/2)` (e.g. `C=I_2` with one product
  `(x_1+y_2)(x_2+y_1)`). This does **not** reduce exact character cost: one
  mixed product spans both blocks and requires two interface characters
  (cost `M^2`), versus two block-separated rank-1 products also costing `M^2`.
  We therefore report `r = rank_Q(C)` and the exact interface image size.
* **Multiway partitions.** We report every pairwise rank `rank_Q(H_{ab})`, their
  sum `r_sep` (minimum pairwise block-separable product count), and combined
  bipartition ranks such as `factors|sphere` or `level0|top`.

### 1.3 Exact finite-character decoupling and prime-power CRT

For an integer cross-block matrix `C_q = H_{AB}(q)` and modulus `M`, the cross
phase is `e(z_A^T C_q z_B / M)`. The exact separable expansion is
\[
e\!\left(\frac{z_A^T C_q z_B}{M}\right)
 =\sum_{v\in\operatorname{im}(C_q\bmod M)}
   e\!\left(\frac{v^T z_A}{M}\right)
   \mathbf 1_{\{C_q z_B\equiv v\ (\mathrm{mod}\ M)\}} .
\tag{1}
\]
For each `z_B` exactly one image vector `v = C_q z_B mod M` contributes, giving
the original phase. Thus the interface enumeration size is
\[
R(M,C_q)=|\operatorname{im}(C_q\bmod M)|
        =\prod_{i=1}^{r}\frac{M}{\gcd(d_i,M)},
\tag{2}
\]
where `d_i` are the nonzero Smith normal form invariants of `C_q`; if
`C_q=0`, `R=1`. Equation (2) equals the rank of the character matrix
`(e(x^T C_q y/M))_{x,y}` (distinct characters are indexed by the image).
Writing `M=prod_p p^{e_p}` and `v_p(d_i)` for the p-adic valuation,
\[
R(M,C_q)=\prod_{p\mid M} p^{c_p},\qquad
c_p=\sum_{i=1}^r \max(0,e_p-v_p(d_i)).
\tag{3}
\]
Hence `R <= M^r`, with equality when all `d_i` are coprime to `M`; common
factors in `C_q` reduce the exact cost (reported per prime power). By CRT, the
phase splits as `e(q/M)=prod_p e(c_p q/p^{e_p})` with
`c_p=(M/p^{e_p})^{-1} mod p^{e_p}`; the interface slots also split as a product
of per-prime-power image sets, and reconstruction over prime-power slots equals
the direct full-modulus reconstruction (verified below).

### 1.4 Charged material cost

For each bipartition we charge:

1. **Interface enumeration:** `R(M,C_q) <= M^r` slots.
2. **CRT factorization/combining:** trial division to factor `M`; measured in
   script (toy values), and not hidden in the asymptotic ledger.
3. **Interface phases:** linear character `e(v^T z_A/M)` per slot (or per-prime
   product); residue indicator `C_q z_B = v mod M` on the other component
   (equivalently `M` Fourier terms if converted to pure characters, costing
   `M^2` in the naive one-product case; Eq. (1) uses indicator slots and charges
   `R` component evaluations).
4. **Repeated component calls:** one component sum per slot for each side (2R
   calls unless component sums depend only on a subset of slots and are cached;
   in general the character `v` touches all rows, so no generic cache across
   slots). Reconstruction costs `O(R)` multiply-adds.
5. **Memory:** `O(R)` stored slot values if materialized; streaming `O(s^2)`
   workspace per slot; plus component evaluation workspace.
6. **Continuous Gaussian terms:** separate exact rational completed-square /
   Schur complement or certified interval treatment; finite-character expansion
   does not apply (Section 4).

---

## 2. Genuine §8 phases after digit substitution

The exact phase polynomials below are assembled with the paper's formulas from
`arithmetic.tex`, `tate.tex`, `shells.tex`, `windows.tex`, and the genuine toy
families already used in `c10_gaussian_involution_toy.py` (F1/F2) and
`codex9_interval_pruning.py` (A2/A3). Rational functions such as
`T_a=a(a-1)/2` are evaluated exactly. Rank/SNF claims do not depend on
floating point.

### 2.1 Example 6.2 shell fixture and digit phase

* Verified Example 6.2 (`A=2,B=5,h=2,H=66`): counts match the paper on all 25
  labels; `c=(1,-15,1/3)` gives identity 1 on all 25 labels; minimal
  `c=(1,1)` also gives identity.
* Genuine `m`-level digit phase with two active shell coordinates
  `y_c = sum_{j<m} 5^j (v_{c,j}+2 w_{c,j}) + 5^m z_c`, `Q=P/4` (`ell=5`,
  `P=T_{y_1}+T_{y_2}`), `B=5`, `A_rad=2`:
  * `m=1` (`6` vars): by digit level `level0(4)|top(2)` cross rank **2**,
    SNF `[5,5]`, naive `M^2=16`, exact `|im|=16` (`p=2^2`: `v=[0,0]`).
    By coordinate/quotient factor `coord1|coord2` rank **0**, iface **1**.
  * `m=2` (`10` vars): by level `level0|level1`, `level0|top`, `level1|top`
    each rank **2** with SNF `[5,5]`, `[25,25]`, `[125,125]`; all invertible
    mod 4; exact iface **16** per pair, sum of pairwise ranks `r_sep=6`.
    By coordinate factor rank **0**, iface **1**.
  * Gaussian shell part `G=P_f sum_j J_j/(H+1)`, `H=66`, `P_f=2`: diagonal in
    redundant digits (`M=67`), all cross ranks by level and by coordinate are
    **0**.
  * Shared shell table periods: with `h_tables=3` and `m_low=m_top=H=66`,
    `L_j'=8*h_tables*(m_j+1)` gives `L0'=L1'=Ltop'=1608`, so frequency tuples
    `N_f=4*1608^3=16,630,990,848`; using minimal `H=2` gives
    `N_f=4*72^3=1,492,992`. Thus zero phase rank across coordinates does not
    make the outer table weights factor by coordinate.
  * Finite box reconstruction `{0,1}^10`, level0 vs rest: direct `1024` terms,
    `M=4`, rank 2, SNF `[5,5]`, exact iface **16** (naive 16), component calls
    **32**, max error `8.03e-59`; per-prime image `{4:16}` product 16, CRT
    max error `8.03e-59`.

### 2.2 F1 and F2 genuine digit families from `c10_gaussian_involution_toy.py`

**F1 ordinary theta** (`s=3`, `A=2,B=5,g=1`, variables `v,w,z`,
`l=v+2w+5z`, `E=T_l+2l`, `Q=E/4`, `ell=5`):

* `level0(v,w)|top(z)`: cross rank **1**, SNF `[5]`, naive `M^1=4`, exact
  iface **4** (`p=2^2`, `v=[0]`, `c_p=2`).
* Gaussian `G=(2/2)J0+(2/3)J1` cross rank **0**; table periods
  `L0'=32,L1'=48`, `N_f=4*32*48=6144`.

**F2 first-difference quotient** (`s=8`, `A=2,B=5`, variables
`[u,wL,zL,vw0,ww0,vw1,ww1,zw]` with odd-`L` parity substitution
`vL=1+2u-zL`, `l=1+u+wL+2zL`, `w=vw0+2ww0+5(vw1+2ww1+5zw)`, `k=w-3l`,
`E=T_l+2l`, `Q=E/4`):

* By digit level (`level0={u,wL,vw0,ww0}`, `level1={vw1,ww1}`, `top={zL,zw}`):
  `level0|top` cross rank **1**, SNF `[2]`, naive `M=4`, exact iface **2**
  (`p=2^2`, `v=[1]`, `c_p=1`); `level0|level1` and `level1|top` rank **0**,
  iface **1**; sum `r_sep=1`.
* By `l-side={u,wL,zL}` vs `w-side={vw0,ww0,vw1,ww1,zw}`: phase rank **0**,
  iface **1**.
* Gaussian `G=(2/3)J0+J1+2J2`: cross rank by level has `level0|top = 1`
  (from `vL=1+2u-zL` squared), other level pairs 0; by `l/w` rank 0.
* But `N_f=4*72*48*24=331,776` shared frequency tuples, and the slope interval
  form `k=w-3l` couples the l-side and w-side. Thus the phase rank-0 split is
  not a full-sum/interval decoupling (this is a genuine counterexample to
  using phase cross-rank alone).

### 2.3 Last-difference quotient family with shared sphere digits

Genuine one-level last-difference quotient phase with `t` quotient factors
sharing `k0=3` sphere digits `x_0,x_1,x_2` (`vars=9t+3`, `B=5,A_rad=2`,
quotient bases `b=3,5,7`, columns `v_j(x)` affine in `x`). The integer phase
copied from Zhang/c10 C-exponents is
\[
P_\mu = \underbrace{T_l+T_{\nu+1}+\nu k}_{\text{cone}}
  + \log(\gamma\Lambda)\,(b_\mu^2-1)D_{v(x)}
  + \sum_j \log U_j\Big(T_{b_\mu v_j}-T_{v_j}+(b_\mu l+k)v_j\Big),
\]
with actual deterministic discrete logs mod `M_nom=12` (prime `ell=13`,
primitive root 2; logs `[1,5,7,11]` for selected unit residues), and
`Q=sum_mu P_mu / 12`. Linear sign terms do not affect the Hessian. Missing
pair-theta unit factors depend only on the sphere block and can only add to the
sphere-sphere block, not reduce off-diagonal factor|sphere ranks. Results:

| `t` factors, `M=12=2^2*3` | `factors|sphere` rank / SNF / naive `M^r` / exact iface | `level0|top` rank / SNF / exact iface | `level0|sphere` rank / exact iface | pairwise factor_i|factor_j |
|---:|---|---|---|---|---|
| 1 | **1** / `[1]` / 12 / **12** (p2:4, p3:3) | **3** / `[5,5,5]` / **1728** | 1 / 12 | — |
| 2 | **2** / `[1,2]` / 144 / **72** (p2:8, p3:9) | **6** / `[5,5,5,5,5,5]` / **2,985,984** | 2 / 72 | each factor|sphere rank 1; factor_i|factor_j rank 0 |
| 3 | **3** / `[1,1,16846]` / 1728 / **864** (p2:32, p3:27) | **9** / nine 5s / **5,159,780,352** | 3 / 864 | each factor|sphere rank 1 iface 12; factor_i|factor_j rank 0 |

Also at `t=3` the `top_z|sphere` block has rank 3, SNF `[5,5,84230]`, exact
iface 864; `sum pairwise ranks r_sep`: 5, 10, 15 for `t=1,2,3`.

**Controls:**

* `decoupled` (`U`-logs zero): `factors|sphere` rank **0**, iface **1**; by
  level `level0|top` still rank 9 (the intra-factor cone phase), but sphere
  coupling is gone. This is an artificial phase control, not a genuine group.
* shared-column low-rank (`U`-logs [1] for all columns, same column affine
  form across factors, logs generic): `factors|sphere` rank **1**, SNF `[3]`,
  naive `12`, exact iface **4** (`p=2^2: v=[0]`, `p=3: v=[1]`);
  `level0|top` still rank 9. Interface is cheap only because coupling vectors
  were made collinear, removing genuine independent columns.

**Finite-sum reconstruction on the genuine quotient phase** (`t=1,k0=2,cols=2`,
11 vars, box `{0,1}^11`, deterministic rational weights): direct `2048` terms
vs interface reconstruction gives max error `1.44e-58` (60 dps); `M=12`,
cross rank 1, SNF `[1]`, exact iface **12**, full image 12, component calls
**24**; CRT prime-power reconstruction per-prime image sizes `{4:4, 3:3}`
(product 12) max error `1.44e-58`.

---

## 3. Genuine §9 interval-scale systems, window phases and Gaussian coupling

### 3.1 Short-box/window phase `eq. (9.9)` for codex9 A2/A3

Using `windows.tex` `eq. (9.9)`,
\[
Q_{\rm tot}=Q(z)+\sum_i\frac{(2j_i+1)X_i(z)}{2D}
            +\sum_i\frac{(2j_i+1)k_i}{2P'},
\]
with `X_i=x_i=(p_i(z)-e_i)/sigma`, coarse leaves, and small exact paper
parameters `P=4,b=2`; `R=P+b+20d+32`, `D=8R`, `J=DR`,
`B_2=2^b(8J)^d`, `l_1=8(P+ceil(log2 B_2)+32)`, `A_1=64J+4l_1`, `P'=A_1`.

**A2** (`s=1,d=2`, codex9 A2: `G=z^2/10,Q=z^2/20,p=(z,2z)`):
`R=78,D=624,J=48672,l1=608,P'=3,117,440`.
Phase denominator `M=243,160,320=2^8*3*5*13*4871`.
Blocks `z|j|k`:

| block | rank_Q | SNF | naive `M^r` | exact iface `|im|` |
|---|---:|---|---:|---:|
| `z|j` (1x2) | **1** | `[97420]` | 243,160,320 | **2,496** (`64*3*13`, p2/p3/p13; p5,p4871 cancel) |
| `z|k` | 0 | — | 1 | 1 |
| `j|k` (2x2) | **2** | `[78,78]` | `5.91269412225024e16` | **9,718,432,153,600** |

Gaussian leaf `G_leaf=G+eps sum x_i^2` depends only on `z`; cross ranks by
`z|j|k` are all 0.

**A3** (`s=2,d=4`, codex9 A3: `G=4(z1^2+z2^2)`,
`p=(z1,z2,z1+z2,z1-z2)`):
`R=118,D=944,J=111392,l1=944,P'=7,132,864`.
Phase denominator `M=57,062,912=2^9*59*1889`.
Blocks `z|j|k`:

| block | rank_Q | SNF | naive `M^r` | exact iface `|im|` |
|---|---:|---|---:|---:|
| `z|j` (2x4) | **2** | `[7556,7556]` | `3.256175925919744e15` | **57,032,704** |
| `z|k` | 0 | — | 1 | 1 |
| `j|k` (4x4) | **4** | `[8,8,8,8]` | `1.0602681660539302e31` | **2.588545327280103e27** |

Here `r_sep=6`; even exact SNF image sizes are enormous versus any saved
interval product.

### 3.2 Continuous Gaussian cross terms (separate treatment)

* A3 leaf Gaussian with asymmetric scales (p4 at half scale): exact Hessian
  on `z` is `[[67/8,-3/16],[-3/16,67/8]]`, determinant `17947/256 > 0`,
  positive definite; `z1|z2` cross rank **1**, entry `-3/16`. With all coarse
  equal scales, the `z1-z2` entry cancels to 0 (rank 0), yet the four interval
  indicators still couple `z1,z2`; phase/Gaussian Hessian rank alone misses
  interval coupling.
* Synthetic dense interval system (`s=4,d=6`, generic mixing intervals):
  blocks `(z1,z2)|(z3,z4)` cross Hessian rank **2** (full); artificial
  block-local decoupled interval control rank **0**.
* Kernel `exp(-pi a x y)` on `{0..4}^2` has full numerical rank **5/5** for
  `a=1/10` and `a=1` (smallest singular values `6.0e-4`, `3.0e-9`); the
  continuous kernel `e^{-pi a xy}=sum_n (-pi a xy)^n/n!` has infinite rank and
  is not periodic. **No exact finite modulus `M` character expansion exists.**
  Real Gaussian cross terms require exact rational completed-square/Schur
  elimination or certified interval arithmetic (codex9 A1 and Appendix A
  Gaussian evaluator), not the `M^r` interface of Eq. (1).

---

## 4. Exact finite-character identity and reconstruction checks

Part A/B of the script verifies:

1. **Pointwise identity (1)/CRT atom.** For `M=12`, `C=[1],[2],[6],diag(2,3)`
   and `M=4`, `C=[[1,1],[1,1]]`, `M=3`, `C=I2`, full residue-grid checks match
   to `~1e-49`; `|im|` equals SNF formula `prod M/gcd(d_i,M)`; CRT atom
   `e(q/M)=prod_p e(c_p q/p^e)` verified for all `q mod M` (`~4e-51`).
   Examples: `M=12,C=diag(2,3)` gives SNF `[1,6]`, naive 144, exact
   `|im|=24=8*3`; `M=12,C=[2]` gives iface 6 (`p=2:2, p=3:3`), not 12.
2. **Artificial finite-sum reconstruction controls** (`block A=(x1,x2)`,
   `block B=(y1,y2)`, ranges `0..2`, rational weights): fully decoupled `C=0,
   M=12` → rank0, iface1, residual `4.3e-50`; rank1 `C=[[1,0],[0,0]],M=12` →
   iface12, residual 0; `C=[[2,0],[0,0]],M=12` → iface6, residual `3.2e-50`;
   rank2 `I2,M=12` → iface144, residual `2.1e-50`; `I2,M=3` → iface9,
   residual `4.3e-50`; rank1 `[[1,1],[1,1]],M=4` → iface4, residual `1.6e-50`.
3. **Genuine finite-sum reconstructions** (Section 2.1/2.3): max residuals
   `8.0e-59` and `1.44e-58`, including CRT prime-power reconstruction.

---

## 5. Cost accounting summary and stopping-rule check

* **Exact interface costs:** reported per case as SNF, naive `M^r`, exact
  `|im(C mod M)|`, and per-prime-power `p^{c_p}` with valuations and `rank_Fp`.
  For genuine quotient `t=1,2,3` at `M=12`: `|im|=12, 72, 864` (vs naive
  `12, 144, 1728`); by level `level0|top` interface = `1728, 2,985,984,
  5,159,780,352`. A2/A3 window exact interfaces are in the millions-to-`1e27`.
* **Factorization/CRT charge:** measured toy trial divisions: `M=12`
  (4 bits) 1 division; A2 `M=243,160,320` (28 bits) 35 divisions; A3
  `M=57,062,912` (26 bits) 30 divisions; F2 `N_f=331,776` (19 bits) 2
  divisions; all `<1e-5 s`. In the asymptotic ledger factoring `M=ell-1` or
  periods is charged up front; it is subdominant in the toy but not hidden.
* **Repeated component calls, interface phases, reconstruction, memory:**
  genuine reconstructions used 24 or 32 component calls for 12/16 slots,
  `O(R)` multiply-adds, `O(R)` values if stored; direct box terms were
  2048/1024. For large interface values `R ~ 10^9-10^27` these costs are
  prohibitive; streaming workspace is `O(s^2)` per slot but enumeration itself
  is `R` calls. Mixed-block products do not evade this (`M^2` characters per
  product; Section 1.2).
* **Scaling illustration (paper's own rules, not a new theorem):** at
  `n=256`: `a=16,d=20,g=1,B=65537,X_n=45.255`; saved interval-scale factor
  `log2 N_G ~ d log2 X_n ~ 110` bits; from `C>=B` giving `J0>=B^2`,
  `W>=3J0`, and CRT product exceeding `U_Z`, `log2 M=log2(ell-1)` is
  `~2 sqrt n + log2 n + O(1) ~ 42` bits (illustrative). If the cross rank
  grows like the number `t~d` of quotient factors (observed `t=1,2,3` rank
  1,2,3; structurally one rank-1 shared-sphere coupling per factor), then
  `log2 M^r ~ 840` bits, restoring/exceeding the saved ~110 bits. If `r` were
  bounded constant (only artificial low-rank controls), `log2 M^r` would be
  subdominant for small `r`; genuine families do not show bounded `r` with
  independent quotient factors and shared sphere digits.

**Stopping rules triggered:**

1. **`M^r` restores the saved scale product** for genuine families with `r`
   growing with quotient factors/levels and genuine `M=ell-1` of bit length
   `Omega(sqrt n)`; even the toy exact `|im|` values grow as powers of `M`
   (`12 -> 72 -> 864`).
2. **Real Gaussian remains coupled** for interval leaves (`-3/16` entry in A3;
   full rank 2 in synthetic `2x2` dense blocks; kernel rank 5/5), and cannot
   be handled by finite-character decoupling.
3. **Low-rank genuine phases do not give a cheap full sum:** Example 6.2 and
   F2 by coordinate/l/w have phase rank 0, but shared shell/slope table
   frequencies (`N_f`) and interval forms survive; artificial decoupled
   controls remove exactly those couplings.
4. **Exact/toy vs asymptotic separation:** the exact algebra, SNF ranks,
   interface identities and finite-sum residuals are proved/verified only on
   the small listed systems; the `n=256` bit counts are an illustration of
   the paper's parameter formulas and observed `t=1,2,3` ranks, not a new
   asymptotic theorem. **No `O(n^(1/3))` or practical ECDLP claim is made.**

---

## 6. Reproducibility

```
python c11_coupling_phase_toy.py > c11_coupling_phase_output.txt
```

Script runtime ~3.4 s, deterministic; output includes all SNF lists, prime-power
valuations/ranks, interface counts, reconstruction residuals and runtime.
