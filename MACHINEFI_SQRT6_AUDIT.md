# Adversarial mathematical audit of the MachineFi `L[1/2, sqrt(6)]` note

**Source audited:** Raullen Chai and Xinxin Fan (MachineFi Labs), *Elliptic Curve Discrete Logarithms in `L[1/2, sqrt(6)]` Time — and Why Bitcoin Is Still 100% Safe*, 16 Dec 2026. Local PDF/README/verifier: `machinefi_secp256k1_lhalf.pdf`, `machinefi_secp256k1_lhalf.txt`, `machinefi_README.md`, `machinefi_run_quick_verify.py` (in the approved temp directory).  
**Comparison sources:** Zhang official TeX (`nets.tex`, `search.tex`, `shells.tex`, `arithmetic.tex`, `cost.tex`, plus `gaussian.tex`, `tate.tex`, `windows.tex`, `formal.tex`), `CODEX_NEXT_IDEAS_10.md` Idea 17, `PAPER_HILLCLIMB_IMPROVEMENTS.md`, `RESEARCH_LOG.md` §§296/301/304.  
**Deliverables:** this file, `machinefi_sqrt6_check.py`, `machinefi_sqrt6_output.txt`. No existing files or temp sources were modified.

---

## 0. Bottom line and verdict ranks

| Item | Verdict | Reason in one line |
|---|---|---|
| **Theorem 1 — net covariance identity** | **PROVEN** (under stated generic/separable hypotheses; m=0 included) | Derivable from the Weierstrass-sigma isogeny identity; checked numerically in rank 1 for j=0, j=1728 and degree-3 j=8000. |
| **Theorem 1 — secp256k1 numerical identities** | **MOSTLY TRUE, one exact correction** | Norm, point annihilation and `lambda_1(L_GLV)≈2^127.866` are correct, but the claimed endomorphism equality `pi_p-1=m0+m1*phi` is false by a unit factor; the correct relation is `pi_p-1=phi^2(m0+m1*phi)` (equivalently `m0+m1*phi=phi(pi_p-1)`). |
| **Theorem 1 — claimed `L[1/2,sqrt(6)]` reduction** | **REFUTED AS A PROOF / CONDITIONAL GAP** | Covariance does not halve Zhang's scalar annihilator chain; GLV has two half-size coordinates whose total entropy and digit count are unchanged; no endomorphism gate/quotient chain or Tate-degeneration survival is proved. |
| **Theorem 2(i) — `3B` Eisenstein shells** | **LATTICE ALGEBRA PROVEN; `24×` valence bound UNPROVED / likely false** | `det G=3B^2`, exact odd level `3B` and order-6 symmetry hold; naive hex Sturm bound is `(3/4)hB^2`, and the claimed `(1/18)hB^2` needs an unexplained factor `27/2` beyond the `4B->3B` gain (even a `6×` symmetry factor gives only `hB^2/8`). |
| **Theorem 2(ii) — coset collapse / `O*(6^{2s})` solver** | **COSET ALGEBRA CORRECT; SOLVER CLAIM CONDITIONAL GAP** | Phase/coset-collapse algebra checks out and the mod-3 uniqueness inequality is valid, but construction of the edge list `A(Lambda)`, an affine seed global minimizer, and the full solver/`J_0=2` cost are asserted/uncharged, not proved. |
| **Theorem 2(iii) — `r=64` configuration** | **ARITHMETIC MOSTLY CORRECT; INCOMPATIBLE / NOT INSTANTIATED** | `B`, `diam_2D=2^86.223`, `r_64=64`, `P_eps=1.32e9` reproduce, but `B^{gd}=B^3≈2^127.83` covers only a half-key and violates Zhang's `Y^d>2^n` / `gd>=a` validity; rank 64 is an unverified dimension ansatz; shell tables are not instantiated. |
| **Theorem 3 — Seesaw Barrier** | **NOT A THEOREM OVER ALL VALID PARAMETERS; HEURISTIC ANSATZ LOWER BOUND** | The numbers `2^570.6997` and `2^234.7793` are exact minima of the displayed ansatz (independently re-minimized), but the product is a heuristic cost model, the domain is restricted, and the stated minimizers use an auxiliary `r_min` (`46`, `131`), not the realized ranks (`64`, `179`). |
| **Practical ledger `2^1489.6` / `2^202.9` / baseline `2^7971.2`** | **INTERNALLY CONSISTENT ARITHMETIC; HEURISTIC ENGINEERING ESTIMATE ONLY** | Every displayed log follows from the verifier's explicit formulas, but those formulas embed unproved Theorems 1/2, arbitrary constants and uncharged tasks; `2^7971.2` is asserted, not derived from Zhang's paper (`D_*` has unspecified constants). |

**No practical or asymptotic ECDLP break is established by this note.** Its own claimed `2^1490`-operation runtime is vastly above Pollard rho anyway. There is no justified `O(n^{1/3})` or practical secp256k1 attack claim here, and none is endorsed by this audit.

---

## 1. Theorem 1: bounded-CM `L[1/2, sqrt(6)]`

### 1.1 The covariance formula is correct

Let `phi:E->E'` be a separable endomorphism of odd degree `2m+1` (in the note `E'=E`), with `phi^* omega = alpha omega`, `alpha != 0`, and monic kernel polynomial `psi_phi(x)=prod_{T in ker phi/{O}} (x-x(T))` of degree `m` (`m=(deg phi-1)/2`). With Stange/Zhang normalization

\[
W_v(R_1,\ldots,R_s)=\frac{\sigma(v\cdot z)}
 {\prod_j \sigma(z_j)^{A_j(v)}\prod_{i<j}\sigma(z_i+z_j)^{B_{ij}(v)}},
\quad
A_j(v)=2v_j^2-v_j\sum_i v_i,\quad B_{ij}(v)=v_iv_j,\quad
D_v=\sum_j A_j(v)+\sum_{i<j}B_{ij}(v),
\]

the claimed identity is

\[
W_v(\phi(R))=\alpha^{1-D_v}
 \Bigl(\prod_j\psi(x(R_j))^{-A_j(v)}
       \prod_{i<j}\psi(x(R_i+R_j))^{-v_iv_j}\Bigr)
 C_{\phi,v}(R)W_v(R),
\quad C_{\phi,v}=W_v(R)^{2m}\psi(x([v\cdot R])).
\]

**Derivation.** Normalize `omega=dz`, `omega'=dz'` so that `phi` corresponds to `z'=alpha z`. Compare zeros/parity of the entire functions: `sigma'(alpha z)` and `sigma(z) prod_{i=1}^m sigma(z+T_i)sigma(z-T_i)` have the same simple zeros at `alpha^{-1}Lambda'`, hence their ratio is `C exp(c z^2)`; comparing leading terms at `z=0` gives `C=alpha`. Using the sigma addition identity
`sigma(z+T_i)sigma(z-T_i)=sigma(z)^2 sigma(T_i)^2 (x(T_i)-x(z))` and `prod_i(x(T_i)-x(z))=(-1)^m psi(x(z))` gives

\[
\sigma'(\alpha z)=\alpha\,e^{cz^2}\sigma(z)^{2m+1}\psi(x(z)).
\tag{1.1}
\]

Substituting (1.1) into numerator and denominator of `W_v(phi(R))` gives:

* `alpha` power `1-(sum A_j + sum B_{ij})=1-D_v`;
* exponential factors `e^{c(v\cdot z)^2}` cancel by the Stange quadratic identity `(v\cdot z)^2=\sum A_j z_j^2+\sum_{i<j}B_{ij}(z_i+z_j)^2`;
* `sigma` numerator/denominator gives `W_v(R)^{2m+1}=W_v(R)\,W_v(R)^{2m}`;
* `psi(x([v\cdot R]))` supplies the remaining factor `C_{\phi,v}`, while the `psi(x(R_j))`, `psi(x(R_i+R_j))` terms give exactly the displayed negative powers.

This matches exponents and signs exactly. At `m=0` (`deg phi=1`, `psi=1`), `C_{\phi,v}=1` and the formula is `W_v(phi(R))=alpha^{1-D_v}W_v(R)`, covering the automorphisms of j=0 (`alpha=beta`) and j=1728 (`alpha=i`). The identity is a rational-function identity on the generic locus and extends regularly; the zero cases on the right are regularized by the `X_v` formulas as in Zhang `nets.tex`. Our independent rank-1 finite-field checks for j=0, j=1728, and the degree-3 non-automorphism j=8000 (`alpha=10`, `psi=x-x_K`, `m=1`) pass for `v=3,5,7`; the packaged verifier's rank-2 checks on the same tiny curves also pass. So the covariance lemma itself is not the problem.

**Caveats.** For general characteristic `p` one needs the separable/etale hypotheses ensuring `alpha != 0` and the stated kernel polynomial; for fixed `m=O(1)` the identity is formal. The note's phrase "odd-degree generator phi" needs `Z[phi]` to be the full acting CM order (or a bounded conductor correction); if `Z[phi]` is a proper suborder of index `c>1`, an arbitrary `pi_p-1` need not lie in `Z[phi]`, and coefficients become `O(c sqrt(p))` after multiplying by `c`. For secp256k1 (`Delta=-3`, maximal order `Z[omega]`) this issue is absent.

### 1.2 secp256k1 numbers and the unit-factor error

Verified exactly:

* `p=2^256-2^32-977`, `r=0xFFFF...4141` prime, `t=p+1-r` (128 bits).
* `4p-t^2=3s^2`, `s=303414439467246543595250775667605759171 = -m0`.
* `m0=-0xe4437ed6010e88286f547fa90abfe4c3`, `m1=0x3086d221a7d46bcde86c90e49284eb15`,
  `m0^2-m0m1+m1^2=r`; `m0` has 128 bits, `m1` 126 bits.
* With `beta=beta_a^2` (`beta_a=0x7AE9...01EE`) and `lambda=lam_a^2` (`lam_a=0x5363...BD72`), `phi(x,y)=(beta x,y)` satisfies `phi(G)=[lambda]G` on the actual generator `G`, `(m0+m1*lambda) mod r=0`, and `[m0]G+[m1]phi(G)=O`.
* The lattice `L_GLV={(x0,x1):x0+x1*lambda=0 mod r}` is Gauss-reduced by `(m0,m1),(-m1,m0-m1)`; `lambda_1(L_GLV)=sqrt(m0^2+m1^2)≈2^127.866443`. (Independent of the unit error below because unit multiplication is unimodular in `End`.)

**Correction: the stated endomorphism equality is false.** In `Z[phi]` with `phi^2+phi+1=0`, an element `a+b phi` has trace `2a-b` (as a 2x2 endomorphism on the elliptic curve). The announced `m0+m1 phi` therefore has

\[
\operatorname{Tr}(m_0+m_1\phi)=2m_0-m_1
 =-6.7133185\ldots\times 10^{38},
\]

whereas `Tr(pi_p-1)=t-2=+4.3242039...×10^{38}`. They cannot be equal. The exact identity is

\[
\boxed{\ \pi_p-1=\phi^2(m_0+m_1\phi)=(m_1-m_0)+(-m_0)\phi\ }
\tag{1.2}
\]

(equivalently `m0+m1*phi = phi(pi_p-1)`). Indeed `(m1-m0,-m0)` has trace `t-2`, norm `r`, and `1+(m1-m0,-m0)` has trace `t` and norm `p`. Differentially, `pi_p^*omega=0` while `(m0+m1*phi)^*omega=(m0+m1*beta)omega=-beta*omega` modulo `p` (checked numerically), consistent with multiplication of `pi_p-1` by the automorphism `phi` of differential eigenvalue `beta`. Because `phi` is a unit, `m0+m1*phi` generates the same ideal/kernel as `pi_p-1`, so the point annihilation `[m0]G+[m1]phi(G)=O` and the GLV lattice remain valid. But statements that extraction returns literally `pi_p-1=m0+m1 phi` are wrong as endomorphism statements; the note's extraction algorithm must return the corrected pair `(m1-m0,-m0)` and then multiply by `phi` if it wants the announced `(m0,m1)`.

**Deterministic extraction from trace/p.** For this CM order no finite-etale `ell`-torsion algebra is needed:

1. Compute `t=p+1-#E(F_p)` by Schoof/SEA (Zhang `search.tex` already does this).
2. Solve `4p-t^2=3s^2` by integer square root: `s^2=(4p-t^2)/3`.
3. In the basis `{1,phi}`, the two roots of the characteristic polynomial for `pi_p-1` are
   `((t+-s-2)/2, +-s)` (one is `(m1,m0)`, the other its conjugate).
4. Select the actual Frobenius root by the tangent/differential condition `(a_0+a_1 beta) ≡ -1 (mod p)` (since `(pi_p-1)^*omega=-omega` and `phi^*omega=beta omega`), or equivalently test the two candidates on one point `G`: `[a0]G+[a1]phi(G)=O`. Both are deterministic polynomial-bit-time tests.
5. Multiply by the fixed unit (`phi` or `phi^2`) to obtain the note's `(m0,m1)` orientation.

No integer factoring and no ERH are used. For general fixed `|Delta|=O(1)` the same finite-candidate logic works once `phi` and the acting order are given; the note's claim that "unique-root linear Velu elimination" extracts general `(alpha,psi_phi)` is only illustrated on low degree examples and is not proved in general, but this is irrelevant to the secp256k1 `m=0` case. The phrase "Schoof's finite etale ell-torsion algebra selects pi_p-1" is also unnecessary overkill: Schoof gives `t`; the CM norm equation plus the differential/point orientation selects the conjugate.

### 1.3 The claimed `sqrt(6)` reduction fails

Zhang's cost (`PAPER_HILLCLIMB_IMPROVEMENTS.md` §§1.1–1.3, from `search.tex`, `shells.tex`, `arithmetic.tex`, `cost.tex`) is

\[
T\le D_*\bigl(Y^{10}+Y^6 n^{d/2}\bigr),\qquad
\log_2Y\asymp n/d,\qquad
d\sim\alpha\sqrt{n/\log_2 n},
\]

where `d` is the number of base-`Y` digits of the odd scalar annihilator `M<2^n` (the order/block annihilator of the columns), and equivalently the worst-case number `h_1<=d` of small quotient factors and interval constraints. For `X_n=sqrt(n log_2 n)`,

\[
\frac{\log_2 T}{X_n}\le \max\{10/\alpha,\;6/\alpha+\alpha/2\}.
\]

The second term has exact minimum `sqrt(12)` at `alpha=sqrt(12)`; outer `Y^10` is slack (`10/sqrt(12)<sqrt(12)`). No choice of `a=c sqrt(n)`, radix rounding, ceiling `g`, or scalar representation changes this unless it changes the number of quotient/interval factors or the interval exponent.

Writing `alpha=log_2Y/X_n`, baseline local cost is `6 alpha+1/(2 alpha)` (`min sqrt(12)` at `alpha=1/sqrt(12)`). The note's expression

\[
\min_\alpha\left(6\alpha+\frac{1}{4\alpha}\right)=\sqrt{6}
\quad\text{at }\alpha^*=1/\sqrt{24}
\]

is exactly what results from halving the chain-length coefficient `d -> d/2` in the interval term `Y^6 n^{d/2}` while leaving everything else unchanged. That replacement is unjustified:

1. **Two GLV coordinates restore full entropy and full digit count.**  
   Solving `[x]P=Q` with `x=u+v lambda` uses two half-size coordinates `|u|,|v|=O(sqrt(r))`, each of `n/2` bits. With base `B` (or `Y`), each coordinate needs `(n/2)/log_2B` digits; summing both gives `n/log_2B=a`, the same total number of digit variables/columns as the one-coordinate 256-bit search. The pair map `(u,v) -> u+v lambda mod r` covers a region of area `~r=2^n`; the number of `2D` center tiles is still `~r/B^{2k_0}` (this is precisely the ledger's `N_cent`), not reduced by 2. In a single wave sum over pairs the digit vector dimension/constraints are total `O(a)`; extra sphere/tiling constraints add hidden `D_*` and potentially branch factors, never halve the `n^{d/2}` exponent.
2. **Two half-height gates cannot be factored.**  
   The support condition is `[u]P+[v]phi(P)=Q`. This couples `u` and `v`; there is no identity in Stange nets or the note expressing this indicator/sum as a product or sum of two independent scalar gate sums in `u` and `v`. Evaluating `v` separately for each `u` would multiply work by the number of `u`'s. The covariance formula applies to nets on the images of all points under one isogeny (`W_v(phi(R_1),...,phi(R_s))` in terms of `W_v(R)`), not to a mixed tuple `(P,phi(P),Q)` with a noninteger/Eisenstein index; the cross factors `sigma(phi(P)+Q)` do not cancel. Calling this "combining two half-height elliptic-net gates" is an assertion, not a construction.
3. **Zhang's gate chain is a scalar annihilator chain, not a coordinate-height chain.**  
   In Proposition `gate` (`nets.tex`; Proposition 3.2 in paper), `M` is a scalar integer annihilating every column: `[M]R_j=O`. If `P` has prime order `r≈2^n` (secp256k1), the least positive scalar annihilator of `P` is `r` itself; any scalar multiple has `>=n` bits, so its base-`Y` digit count is `d≈n/log_2Y`, not `d/2`. Replacing `i` by `(u,v)` does not change this `M`, so `h_1<=d` quotient factors and the `d` interval constraints remain `d`, not `d/2`.
4. **The 128-bit CM coefficients do not make a 128-bit scalar annihilator.**  
   `m_0,m_1` are coefficients of the endomorphism `alpha=phi(pi_p-1)` of norm/degree `Norm(alpha)=r≈2^256`, not of a scalar `[M]` of size `2^128`. Although the complex modulus `|alpha|=sqrt(r)≈2^128`, the endomorphism has kernel of size `r` and kernel polynomial of degree `(r-1)/2≈2^255`, not `Y^2`. Moreover `(pi_p-1)` is a prime element in `O_K` of norm `r` (since `r` is prime and `#E(F_p)=r`), so it cannot factor into smaller-degree endomorphisms for a multiplicative `C_{bc,v}` chain. An additive base-`Y` expansion of an Eisenstein integer is not compatible with Zhang's regularized `C_{b,v}` quotient/composition chain, which is built from scalar multiplication `[b]` and the exact identity `C_{bc,v}=C_{b,cv}C_{c,v}`. No endomorphism version `C_{alpha,v}`, Ward identity, or gate proposition is stated or proved in the note.
5. **Fixed-CM symmetry is not carried through Zhang's degeneration.**  
   The covariance identity lives on the smooth curve/generic fiber. Zhang's evaluator deforms the curve to the nodal/Tate curve at `S=0` (`tate.tex`) and computes via theta/quotient expansions, `S=0` dummy ordinates, lifting modulo `p^e`, auxiliary CRT, shell tables and interval sums. The note gives no proof that a CM covariance factor `C_{phi,v}=W_v^{2m}psi(x([v.R]))` (or a hypothetical endomorphism gate) survives this degeneration, stays polynomial-bounded in the same `Y`-degree, or avoids extra branches/frequencies/period factors. For `m>0` the extra factor `W_v^{2m}` raises algebraic degrees; for `m=0` it is just a scalar `alpha^{1-D_v}` and supplies no gate reduction at all. Thus the "bypass by applying symmetry first" is not an algorithm.
6. **Hidden branch/period factors are simply not counted.**  
   If one did add a second coordinate or `phi`-columns, branch choices `2^s`, sign choices `2^{d'}`, shell denominators/frequencies, and the enlarged column count all enter multiplicatively; at best they are hidden in `D_*` only if the added dimension stays `O(sqrt(n))`, but none of this accounting appears in the note, and the `n^{d/2}` exponent is unchanged in the central single-gate case.

**Comparison with `PAPER_HILLCLIMB_IMPROVEMENTS.md`.** In the hill-climb model, `sqrt(6)` arises in two legitimate *conditional* ways: (a) halving the interval exponent `q:1/2->1/4` (replacing `n^{d/2}` by `n^{d/4}`, with `alpha*=sqrt(24)`), requiring a substantial new joint box-smoothing theorem; or (b) combined frequency `Y^4->Y` and outer reduction `P_out<=6`, also speculative. `PAPER_HILLCLIMB` §3.1 notes that a special-curve promise only helps at leading order if it removes a whole cost factor; merely changing scalar arithmetic/GLV decomposition affects hidden `D_*` at most. The MachineFi note claims a variant of (a) with a factor-2 smaller chain without proving the analytic or algebraic factor disappears. `CODEX_NEXT_IDEAS_10.md` Idea 17 gives a different conditional sensitivity statement (`c=sqrt(6)` "not a prediction"); `RESEARCH_LOG.md` §§296/301/304 keep `sqrt(12)` as the only established exponent and confirm ball aggregation/signed chains only give hidden-factor savings. Nothing in those sources supports MachineFi's GLV halving.

**Exact curve family/assumptions.** Theorem 1 is stated for ordinary prime-field curves over varying `F_p` with fixed CM discriminant `|Delta|=O(1)`, an odd-degree separable `phi in End_{F_p}(E)` of degree `2m+1=O(1)` with monic kernel polynomial, and (implicitly) `phi` generating the acting order. Under those assumptions the covariance identity is a valid algebraic lemma. The claimed polynomial-time extraction and `L[1/2,sqrt(6)]` algorithm are not established; for secp256k1 only the `m=0` automorphism case is actually specified, and its covariance is a trivial scalar rescaling. **Verdict: covariance sublemma proven; stated endomorphism equality corrected by a unit; `L[1/2,sqrt(6)]` reduction refuted/conditional gap.**

---

## 2. Theorem 2: Eisenstein `3B` shells, `O*(6^{2s})` solver, rank-64 ledger

### 2.1 Hexagonal shells: lattice algebra correct, `24×` valence bound unproved

Let `omega^2+omega+1=0`, `Q(v,w)=v^2-vw+w^2=Norm(v+w omega)`, `B=A^2+A+1` (`A!=1 mod 3`). Then `B` is odd and `gcd(B,6)=1` (because `B mod 3` is `0` iff `A=1 mod 3`). The zero-residue sublattice
`L={ (v,w): v+A w ≡0 mod B } = (A-omega)` in `Z[omega]` has basis `(B,0),(-A,1)`. For the doubled even Gram matrix of `2Q`,

\[
G=\begin{pmatrix}2B^2&-B(2A+1)\\ -B(2A+1)&2B\end{pmatrix},\quad
\det G=3B^2,\quad
(3B)G^{-1}=\begin{pmatrix}2&2A+1\\2A+1&2B\end{pmatrix}=:H .
\]

`H` is integral with even diagonal, so `Q_L(x)=<x,x>/2` takes values in `(1/(3B))Z` on `L^∨`; the gcd of the entries of `H` is `1`, so `N_0=3B` is the minimal integral level and is odd. Multiplication by `omega` in the basis `(B,0),(-A,1)` has matrix `[[A,-1],[B,-(A+1)]]` of order 3 (order 6 with `-I`); on residue classes mod `B`, `A^2+A+1≡0`, so `A^3≡1`, `(-A)^3≡-1`, and `{+-1,+-A,+-A^2}` (with `A+1≡-A^2 mod B`) is cyclic of order 6. All of this was checked for `A=2,3,5,6,2592225`.

However the claimed valence/Sturm bound is not proved and is arithmetically suspect:

* Zhang's square construction has `N_0=4B` and bound `H_h=floor(h N_0^2/12)=floor((4/3)hB^2)` (`shells.tex` Lemma `shells`).
* Replacing `N_0=4B` by `N_0=3B` in the same argument gives `floor(h N_0^2/12)=floor((3/4)hB^2)`: only a factor `16/9≈1.78` below the square bound, not `24`.
* The claimed `floor((1/18)hB^2)` is `24×` below square and `13.5=27/2×` below the naive hex bound. An order-6 automorphism can at most enlarge a scalar multiplier/invariance subgroup by a factor 6 (if it did so at all), giving `hB^2/8`, still `2.25×` larger than `hB^2/18`. No derivation in the note or TeX justifies the missing `27/2`; the order-6 symmetry commutes with the Weil representation of the level-`3B` module and does not by itself shrink `[SL_2(Z):Gamma_1(3B)]` by `13.5`.
* The packaged verifier's `[3/5]` check does **not** test any valence bound: it checks `det G=3B^2` and `3B G^{-1}` integral for `A=2,3,5,6`, then verifies the trivial `B=7,h=1` weights `c_0=c_1=1` on norms `0,1` (support `H=1`, whereas the claimed bound would allow `floor(49/18)=2`; either way this is far below the issue). Its printed "24x valence drop" is unsupported text.

Thus the safe proven bound from the hex level alone is `(3/4)hB^2` (before any new symmetry theorem); the `(1/18)hB^2` bound used in the `2^1489.6` ledger is an unproved surrogate and likely false.

### 2.2 Coset collapse and mod-3 Dijkstra

**Coset collapse is algebraically correct.** Let `A` be the parent positive matrix, `C` symmetric quadratic part, `Q(z)=z^T C z+q_1^Tz+q_0`, `a_epsilon=(a-epsilon)/2`, `b_epsilon=4C epsilon+2q_1`, `c_epsilon=epsilon^TCepsilon+q_1^T epsilon`. In the product `A_epsilon \overline{A_eta}`, setting `u=x+y,v=x-y` and averaging the parity condition gives `f=(b_epsilon-b_eta+rho)/2`, `g=(b_epsilon+b_eta-rho)/2`, `a'=a-(epsilon+eta)/2`, `b'=(eta-epsilon)/2`. Poisson summation in `v` yields the `2s`-rank lattice sum with matrices `B=2A`, `F=[[I,0],[-4C,I]]`, `c=(-a',-g)`, `xi=(f,-b')`. With `h=epsilon & eta`, `sigma=epsilon xor eta`, `delta=epsilon-eta`:

\[
c=c_0+F(\sigma/2,\rho/2)+F(h,0),\qquad c_0=(-a,-2q_1)^T,
\]

and after shifting `u -> u+h` the phase is `(rho/2).u' + (sigma/2).k` modulo one, with constant factor

\[
(-1)^{\rho\cdot h} i^{\rho\cdot\delta}
=(-1)^{\rho^T(\epsilon\wedge\eta)}\,i^{\rho^T(\epsilon-\eta)} .
\]

So the stated collapse formula (with `W(sigma,rho)` the corresponding base linear-phase sum at the half-translate `c_0+F(sigma/2,rho/2)`) is correct; our fraction check confirms the coset decomposition for random small data. This is a clean algebraic reorganization, not a new analytic bound.

**Mod-3 uniqueness is valid.** For `y=2x in 2\overline{V(Lambda)}` and `u in Lambda\{0}`, `|<y,u>|<=||u||^2`, hence
`||y-3u||^2=||y||^2-6<y,u>+9||u||^2 >= ||y||^2+3||u||^2 > ||y||^2`. Therefore each tied half-translate minimizer `y=2x` is the strictly unique shortest vector in its `mod 3 Lambda` coset. The tie-uniqueness argument behind Zhang's shell count is sound.

**What is missing in the solver claim.**

* **Construction of `A(Lambda)` is uncharged.** `A(Lambda)` requires one shortest vector in each of the `2^{2s}-1` nonzero classes of `Lambda/2Lambda` (and negatives). `|A(Lambda)|<2^{2s+1}` is only a size bound, not an algorithm. Computing these vectors is itself a closest-vector/Voronoi preprocessing problem (LLL/prefix enumeration or brute force as in the bundled verifier's `best_par` over a grid). The note's `O*(3^{2s}2^{2s})` time charges only Dijkstra relaxations given `A(Lambda)`; it does not charge constructing `A` or the LLL reduction.
* **The affine `h=c` case needs a seed global minimizer.** The verifier's `dijkstra_mod3(two_h, seeds)` for `h=0` starts from `z=0` (which is the known leader of coset 0), but for `h=c_0` it obtains `z_one` by brute-forcing a finite grid `[-3,3]^4` and seeds only cosets already achieving the global minimum (`machinefi_run_quick_verify.py` lines 530–534). In general `2c+Lambda` is a nontrivial affine coset; to run a mod-3 Dijkstra that recovers all its tied minimizers one must first know a shortest vector (or all seed coset leaders) in that affine coset—a closest-vector query to `c`. That is exactly part of the original linear-phase problem and is not charged in the theorem. Zhang's prefix-LLL routine provides a deterministic closest-vector query in `2^{O(r)}`, but the note does not cite/charge it or prove its constant fits `6^{2s}`.
* **The claim that Dijkstra recovers *all* tied minimizers across `2·2^{2s}` half-translates is asserted, not proved.** The Dijkstra implementation uses actual norm as node key with non-additive edge relaxation; it worked on the verifier's D4 toy and on our small random rank-2 tests from the origin, and Voronoi descent gives monotone paths once a seed and `A(Lambda)` are available, so the idea is plausible. But no complete proof (including tie handling, affine seeds, and all `h in {0,c}`) appears in the note, and the packaged test is a single `D_4` grid plus a numerical `s=2` Gaussian sum over truncated boxes.
* **Rank and constant arithmetic.** The Poisson lattice has rank `r=2s`; there are `3^r=3^{2s}` cosets and `<2^{r+1}=2^{2s+1}` edges. Hence time `O*(3^{2s}2^{2s})=O*(6^{2s})=O*(2^{5.169925s})` and space `O*(3^{2s})=O*(2^{3.169925s})`. Those log constants (`2 log_2 6=5.169925`, `2 log_2 3=3.169925`) are correct *for the Dijkstra preprocessing subproblem* in the Gaussian dimension `s`. The note's separate phrase "`J_0=2` cuts `Z_tau` doubling to `O*(2^{5s})`" is incompatible in constant with `6^{2s}=2^{5.1699s}` (a `2^{0.1699s}` gap is exponential, not `O*`), and the full quadratic-phase Gaussian solver still has recursion depth/`J_0`/precision factors not proved in the note. Zhang's theorem already allowed an unspecified `2^{O(s)}`; MachineFi's theorem sharpens the constant only conditionally.

### 2.3 Rank-64 configuration: numbers and incompatibilities

The displayed configuration reproduces exactly:

* `A=2,592,225` (`A≡0 mod 3`, valid odd level), `B=A^2+A+1=6,719,633,042,851`, `log_2B=42.611520`; `B^3=2^127.834559` is just above `max(|m0|,|m1|)=2^127.834557`.
* `k_0=2`, `a_2D=2k_0=4`, `J_*=(B-1)^2`, `diam_2D^2=4J_*(B^4-1)/(B^2-1)`, `diam_2D=2^86.223`, well below `lambda_1(L_GLV)=2^127.866443`.
* `h_1=3`, `h_0=11=4d_GLV-1`, `g=1`; the ledger's dimension ansatz `r_64=a_2D+h_1(6g+3)+h_0(2g+1)=4+27+33=64` (Gaussian dimension `s=64`, Poisson lattice rank 128; Dijkstra has `3^{128}` cosets, time log `5.169925*64=330.875`, space log `2*log_2 3*64=202.875`).
* `P_epsilon=16*1024*Lam0=1,322,221,568` (`≈1.32×10^9`), `l_0=82,638,848`; exact.

**Incompatibility with Zhang's parameter/validity conditions.**

* Zhang's `search.tex` requires `B^a>2^n`, `Y^d=B^{gd}>=B^a>2^n` for the remaining 256-bit block order `M<2^n` (and `g=ceil(a/d)`, `gd>=a`). Here `B^{gd}=B^3=2^{127.8346}` is far below `2^256`; even `B^6=2^255.669<2^256`, so a single 256-bit chain needs `ceil(256/42.6115)=7` base-`Y` digits, not 3. With `log_2A≈21.306≈n/(2a)` one gets `a≈6`, yet `gd=3<a`. Thus the configuration is only meaningful for one 128-bit half-key coordinate (the very unproved Theorem-1 reduction), and even then omits the second coordinate.
* The rank `r=64` formula is not derived from Zhang's actual variable count (`shells.tex` Lemma `finite`: `O(a+gd)` variables with unspecified constant); it is an ad hoc ledger ansatz. A change of one variable shifts Loop 6 by `5.17` bits, so the concrete `2^1490` figure is not robust.
* The shell/hexagonal model is **not instantiated** at `B≈6.7×10^{12}`: no weight tables `c_j`, common-denominator bounds, shell construction algorithm, or verified replacement for Zhang's `H_h=(4/3)hB^2` are provided. The `1/18` bound is unproved (Section 2.1), and the actual `N_f`/`K`/precision constants depend on it. It is an upper-bound surrogate, not a demonstrated instantiation of Zhang's algorithm. The packaged verifier only checks `det G/3B` for small `A` and a trivial `B=7,h=1` shell identity.

**Verdict Theorem 2: lattice algebra proven; coset-collapse algebra proven; mod-3 uniqueness valid; `24×` valence drop unproved/implausible; Dijkstra seed/edge construction and full solver cost conditional gaps; rank-64 parameters arithmetic okay but violate Zhang's rounding/validity and are not instantiated.**

---

## 3. Theorem 3: Seesaw Barrier, domain, and practical ledger

### 3.1 Re-minimization of the ansatz

The displayed bare product is

\[
N_{\rm cent}(B,k_0)\cdot 4B^{2g}\cdot
 \max(1,B^2/36)^{2g}\cdot 2^{\kappa r},
\qquad r\ge 2k_0+d_{\rm GLV}(6g+3)+(2d_{\rm GLV}-1)(2g+1),
\]

with `N_cent(B,k_0)=ceil(r_secp/B^{2k_0})` in the verifier's `eval_bare` (the concrete ledger uses the 2D lattice spans `(span0/B^{k_0})(span1/B^{k_0})`, numerically similar). Domain in README A.3: `d_GLV>=1, g>=1, B=A^2+A+1>=7, k_0>=1`, `B^{g d_GLV}>max(|m0|,|m1|)`, `diam_2D(B,k_0)<lambda_1(L_GLV)`.

We reimplemented the minimization independently (extended to `d<=80`, `g<=30`, `k_0<=46`, exact `A_min/A_max` endpoints):

* `kappa=2 log_2 6=5.169925001442`: minimum `570.699739...` bits at `(d,g,A,B,k_0)=(3,1,2592225,6719633042851,2)` with `r_min=46`.
* `kappa=1.0`: minimum `234.779306...` bits at `(d,g,A,B,k_0)=(8,1,510,260611,7)` with `r_min=131`.
* The minima occur at the `A_min` boundary (`d=3,g=1,k0=2`: `B^{3}>max(|m0|,|m1|)` just) and the `A_max` boundary (`d=8,g=1,k0=7`: `diam_2D≈2^127.84<lambda_1`), so endpoint sampling is appropriate; extended search found no lower value in the ansatz. `d>=26` gives `r_min>=389`; `g>=2` forces `log_2B>=64` and huge `B^{6g}`; `k_0>=45` is incompatible with `diam_2D` for `B>=7`. Thus the numbers `2^570.70` and `2^234.78` are the correct minima of the stated ansatz.

**Important correction — "attained at" uses an auxiliary rank, not the realized one.** The `r_min` formula uses `(2d_GLV-1)` ordinary nets, whereas Zhang's unsigned chain/ledger uses `h_0=4d_GLV-1` (and `h_1=d_GLV`). Thus:

| config | `h_0=2d-1` (ansatz lower-bound point) | `h_0=4d-1` (actual ledger formula) |
|---|---:|---:|
| `(d,g,A,k0)=(3,1,2592225,2)` | `r=46`, bits `570.700` (`κ=5.17`), `378.883` (`κ=1`) | `r=64`, bits `663.758` (`κ=5.17`), `396.883` (`κ=1`) |
| `(d,g,A,k0)=(8,1,510,7)` | `r=131`, bits `781.039` (`κ=5.17`), `234.779` (`κ=1`) | `r=179`, bits `1029.196` (`κ=5.17`), `282.779` (`κ=1`) |

So `2^570.70` and `2^234.78` are minima of a *relaxation* using an "ultra-generous" smaller `h_0`, not values attained by the actual `r=64` configuration (whose bare product is `2^663.76`) or the actual `h_0` dream config (`2^282.78`). Using a smaller lower-bound rank is conservative for a lower-bound proof, but the README/Theorem wording "attained at `(3,1,2592225,2)`" is misleading: no realized instance at that tuple has `r=46`.

### 3.2 Is this a lower bound over all valid Zhang parameters?

No, not as a formal mathematical theorem over all valid parameters/algorithms:

1. **Restricted ansatz and curve family.** It only covers hex `B=A^2+A+1`, secp256k1 fixed GLV constants, and the specific displayed product. It omits Zhang's original square-shell family `B=A^2+1`, non-GLV/general curves, other shell-bound families, and algorithmic improvements (ball aggregation, signed odd-step chains, fast outer series, anisotropic regions, etc.). Those might only increase the floor within the same heuristic factors, but the universal claim is not proved. Also `A!=1 mod 3` is omitted from Theorem 3's stated domain (the two minimizers happen to have `A≡0 mod3`, so the numerical minima are still valid hex parameters).
2. **The factors are heuristic, not proven lower bounds.** `N_cent(B,k_0)` comes from the note's own 2D tiling ansatz; `4B^{2g}` and `(B^2/36)^{2g}` come from its shell/frequency bookkeeping; `2^{\kappa r}` uses its `O*(6^{2s})` solver. Zhang's paper proves an *upper* bound on sufficient shell weights `H_h≈(4/3)hB^2`; it proves no lower bound of the form `B^2/36`. The actual minimal shell supports can be much smaller (C10-3 Sec.303 small-grid data even suggested `H_min~c_hB^2` without proving a uniform lower bound; the packaged note's own verifier uses a magic `/36`). A different implementation can reduce `h_0`, `h_1`, `N_cent`, precision or interval counts without violating Zhang's theorem. Thus Theorem 3 is at best a lower bound for the note's restricted cost ansatz—not an unconditional "Interpolation–Voronoi Seesaw" over all valid strategies.
3. **The `κ=1.0` dream oracle bound** `2^234.78` is merely the same heuristic outer product `N_cent*4B^{2g}*shell` with `2^r` replacing `2^{κr}`; it still assumes the outer factors/ansatz. Its comparison `>2^{108}×` slower than Pollard `2^{126.5}` is arithmetic (`234.78-126.5=108.28`) but conditional on the ansatz. The `κ=5.17` floor `2^570.70` is similarly an ansatz floor.

### 3.3 Practical ledger arithmetic and what is unsupported

The verifier's formulas reproduce exactly (independent script): `r_64=64`; `log2_cent=86.012`; `log2_N_nodes=212.419`; `log2_crt=226.625`; `log2_Nf=362.781`; Loop 5 `branch+NG+hg=270.853`; Loop 6 `κ*64=330.875`; total `1489.5661` bits; space `2 log_2(3)*64=202.8752` bits; `P_eps=1,322,221,568`; `l_0=82,638,848`. Rounding matches Table 2 (`86.0+212.4+226.6+362.8+270.9+330.9=1489.6`). So there is no arithmetic slip inside the displayed ledger formulas.

But this is **not** a rigorous bit-operation count or lower bound:

* It depends on the unproved Theorem 1 (sqrt-6 halving and one-coordinate accounting) and the unproved/implausible `1/18` hex valence bound (Loop 4's `N_f` uses `m_vals` with `(1/18)hB^2`).
* It depends on an unproved rank `64` dimension formula and on an asserted `O*(6^{2s})` solver whose edge-list/seed preprocessing is uncharged.
* It inserts many arbitrary constants (`750`, `1.05`, `1.25506`, `128`, `2^7`, `36`, `32`, `1024`, `16`, `20`, `12`, `8`, `4`), none derived as a certified implementation or Lean-checked cost; the note's own `+70–80` FFT bits would make it `~2^{1565}` physical bit operations.
* Memory `2^{202.875}` bits is just `3^{128}` abstract coset entries at one bit each (plus ignored vector/pointer/precision/edge/seed storage), not a physical memory estimate.
* Baseline `~2^{7971.2}` is asserted as `1489.6+6481.6`, not derived in the note or verifier; Zhang's paper only proves `T<=2^{O(sqrt n)}(...)` with unspecified `D_*` constants (`cost.tex`), and no concrete 256-bit `2^{7971}` count is in Zhang's published TeX. Thus the "-6481.6 bits" saving and the ranking against `2^7971` are heuristic comparisons of two unverified ledgers.

**Verdict Theorem 3:** the displayed ansatz minimization (`2^570.70`, `2^234.78`) is numerically correct, but the claim that it is a lower bound over *all* valid Zhang parameters/algorithms is not established; the factor product and domain are heuristic/restricted, and the ledger is an internally consistent engineering heuristic, not formal mathematics. No practical ECDLP consequence follows.

---

## 4. Packaged verifier: what it does and does not prove

`machinefi_run_quick_verify.py` was read first and run offline (`python ...`, CPU only, NumPy, no network). It exits 0 and prints all 5 checks passed. Its actual content:

1. **`verify_1_secp256k1_glv_and_isolation`** — genuinely checks on live secp256k1: point on curve, `[r]G=O`, `m0^2-m0m1+m1^2=r`, `[m0]G+[m1]phi(G)=O`, `lambda_1≈2^127.87`, and `diam_2D≈2^86.22<lambda_1`. It does **not** check `pi_p-1=m0+m1 phi` as an endomorphism (the unit-factor error), only the point annihilation/norm which remain true.
2. **`verify_2_universal_cm_and_dummy_node_critique`** — finite-field rank-2 net covariance checks on j=0 (`F_103`), j=1728 (`F_101`), and degree-3 j=8000 (`F_83`), plus a toy demonstration that arbitrary `S=0` dummy coordinates aren't a homomorphism. This is genuine evidence for the covariance identity in tiny cases, not a proof in general; the dummy-node check is only a numerical non-homomorphism example.
3. **`verify_3_eisenstein_shells`** — checks `det G=3B^2` and `(3B)G^{-1}` integral for `A=2,3,5,6`, and the trivial `B=7,h=1` shell weights `c=[1,1]` on norms 0/1. It does **not** check or prove the "24× valence drop"; that phrase is only in the print message.
4. **`verify_4_gaussian_solver_517s`** — checks mod-3 Dijkstra against brute force on a single `D_4` lattice with a brute-forced seed/grid, and checks a numerical `s=2` recursive Gaussian sum against a truncated direct double sum (`err=2.9e-15`). It does not prove general rank/all-ties seed/edge construction, coset-collapse phases in general, or the full `O*(6^{2s})` solver cost; `verify_4`'s `D_4` seed is obtained by finite grid brute force, not an algorithm.
5. **`verify_5_concrete_audit_and_seesaw_barrier`** — recomputes the note's own ledger formulas and runs a restricted parameter search (`d<=25,g<=7,k0<=45`, sampled `A`). It confirms internal consistency of the arithmetic and finds the same ansatz minima, but is circular with respect to the theorem/ansatz assumptions and does not prove the lower bound or baseline. Our independent extended search confirms the numerical minima of that ansatz, with the `r_min` vs `h0=4d-1` correction above.

No network or privileged operations were used; the verifier is safe but not an independent proof of the claims.

---

## 5. Independent checks in this package

`machinefi_sqrt6_check.py` (standard library only, offline) performs 74 assertions; `machinefi_sqrt6_output.txt` records the complete output. Highlights:

* **A:** exact secp256k1 trace/norm identity; unit-factor correction `pi_p-1=phi^2(m0+m1 phi)`; differential check `m0+m1 beta ≡ -beta mod p`; corrected deterministic extraction `(m1-m0,-m0)`; Gauss-reduced `lambda_1=2^127.866443`; optimization arithmetic `sqrt(6)` vs `sqrt(12)` and two-coordinate entropy check.
* **B:** rank-1 net covariance for `m=0` (j=0, j=1728) and `m=1` degree-3 j=8000 for `v=3,5,7`, confirming exponents/signs/`C_{phi,v}`.
* **C:** hex lattice determinant/level/minimality/order-6 checks at `A=2,3,5,6,2592225`; explicit `24×` vs `13.5×` valence discrepancy; trivial B=7 weights; exact rank-64 parameters; explicit Zhang validity failure (`B^3<2^256`, 7 digits needed, `gd<a`); coset-collapse phase/coset fraction identities; random rank-2 mod-3 Dijkstra matches brute force (with seed/edge caveat).
* **D:** independent re-minimization of the Theorem-3 ansatz reproduces `570.699739` and `234.779306` at the stated `(d,g,A,B,k0)`, and exposes `r=46/64` and `r=131/179` mismatches between `h0=2d-1` and `h0=4d-1`.
* **E:** recomputes all ledger components: `86.012, 212.419, 226.625, 362.781, 270.853, 330.875`, total `1489.5661`, space `202.8752`, `P_eps=1,322,221,568`, `l0=82,638,848`.

---

## 6. Final ranked verdicts

1. **Theorem 1:** Covariance identity **proven** (m=0 and odd separable isogenies; rank-1 finite checks pass). secp256k1 numerical identities **verified with correction**: `pi_p-1 != m0+m1 phi`; correct is `pi_p-1=phi^2(m0+m1 phi)`; extraction is deterministic from trace plus differential/point sign, no factoring. Claimed asymptotic `L[1/2,sqrt(6)]` reduction **refuted as stated / conditional gap**: it silently halves a one-coordinate scalar/annihilator chain while GLV has two coordinates of total full entropy; Zhang's gate chain is not halved; no endomorphism gate or Tate/theta survival proof exists. The formal covariance lemma does not by itself improve ECDLP complexity.
2. **Theorem 2:** Part (i) lattice algebra **proven**, but `24×` valence bound `(1/18)hB^2` **unproved/likely false** (hex level alone gives `(3/4)hB^2`). Part (ii) coset-collapse and uniqueness inequality **valid**, but `O*(6^{2s})` solver/`J_0=2` claim is a **conditional gap** because edge list `A(Lambda)`, affine seeds, and full cost are not proved/charged. Part (iii) parameters reproduce arithmetically, but violate Zhang's `Y^d>2^n`/`gd>=a` for a 256-bit chain, rely on an ad hoc `r=64` dimension ansatz, and do not instantiate the hex shells. Overall **conditional gap / partially verified**.
3. **Theorem 3:** The numbers `2^570.70` (`κ=5.17`) and `2^234.78` (`κ=1`) are the correct minima of the displayed heuristic ansatz (with auxiliary `r_min=46` and `131`, not the actual `r=64`/`179`). As a statement over *all* valid Zhang parameters/algorithms it is **not proved; refuted as a universal theorem**; it is a heuristic ansatz floor on a restricted secp256k1 GLV/hex model. The `2^1490`/`2^203`-bit/`2^7971` ledger is internally consistent arithmetic but an unsupported engineering estimate depending on unproved Theorems 1/2, arbitrary constants and uncharged tasks.

**No asymptotic or practical ECDLP break is established; no `O(n^{1/3})` claim is justified; Bitcoin/secp256k1 practical security is unaffected.**
