# C11_BALL_RADIAL_OPTION.md

**C11-01 (CODEX_NEXT_IDEAS_11.md, lines 223–327): can C10-E15 exact-sphere quadratic exponent reduction be combined with C10-1 ball aggregation by moving radius-dependent factors into the existing scalar-ball weight table?**

Date: 16 December 2026. Scope: exact local algebra, exact finite interpolation tests over a field and over a characteristic-3 local ring, and full hidden-factor cost accounting. No existing project file was modified.

Deliverables:
- `C11_BALL_RADIAL_OPTION.md` (this note)
- `c11_ball_radial_toy.py` (deterministic exact checker, standard library only, reuses `codex9_interpolation_check.py` helpers)
- `c11_ball_radial_output.txt` (saved run: **244 assertions passed, 0 failed; 165 low-coefficient equality checks, 52 negative-control low-coefficient mismatches, 15 negative controls; 2.406 s** total)

**Evidence labels.** **PROOF** = algebra over the paper's §7/§8 setup stated here, conditional on its standing hypotheses (common lifts, distinct unit node differences, prime characteristic, unit series constants, and the paper's exact evaluator). **TOY** = exact finite computation in this workspace (small domains, F_101 field, GR(27,5), literal Z/27 truncated-ring direct sums). Toys are falsification/confirmation only; they do not implement the full theta/Gaussian/CRT Zhang evaluator.

---

## 0. Bottom line

1. **The radial factor is exact and can be merged into the radius table (PROOF).** In the truncated unit-series ring \(R[t]/(t^{K+1})\), for \(R(z)=\sum_i z_i^2\), reduced integer multipliers \(a_b\), and \(P_b'(z)=P_b(z)-a_b(R(z)-J)\),
   \[
   \prod_b U_b^{P_b(z)}
   =\prod_b U_b^{P_b'(z)}\cdot\prod_b U_b^{a_b(R(z)-J)} .
   \]
   Hence with \(j=R(z)\) and scalar weights \(w_j\),
   \[
   \sum_{z:\,R(z)\le J} w_{R(z)}\prod_b U_b^{P_b(z)}
   =\sum_{z:\,R(z)\le J} T_{R(z)}(t)\prod_b U_b^{P_b'(z)}\pmod{t^{K+1}},
   \qquad
   T_j(t):=w_j\prod_b U_b(t)^{a_b(j-J)} .
   \]
   This is an equality **before interpolation**, with cleared denominator \(D_{\rm w}\) multiplying \(w_j\), one common lift per base, and all bases combined into one table entry. It holds on the entire ball even though \(Q_J=R-J\ne0\) in the interior.

2. **The factor cannot be deleted, and negative node powers cannot be used (PROOF + TOY).** Setting \(T_j=w_j\) (the C10-E15 exponent deletion) changes every interior summand with \(j<J\) by the nonunit/nontrivial factor \(U^{a(j-J)}\); it fails in all fixtures (2/3 low coefficients wrong on the field/ring negative controls). The radial negative powers must be formed as **truncated unit-series inverses** inside \(R[t]/(t^{K+1})\), because \(U_b(0)\in R^\times\), and the resulting degree-\(\le K\) polynomials \(T_j(t)\) must be evaluated at interpolation nodes by Horner/addition/multiplication. Never compute \(U_b(\lambda)^{a_b(j-J)}\) at a node: \(U_b(\lambda)\) may be a nonzero nonunit or zero (allowed in Zhang §7.3); moreover even at a unit node \(U_b(\lambda)^{-1}\ne [U_b^{-1}]_K(\lambda)\) generally (16/16 and 26/26 unit nodes in the GR(27,5) toys). A common positivity shift, folded into \(T_j(t)\) or undone once after interpolation, gives strictly positive node exponents without node inversion.

3. **The radial table is ring-valued and costs real hidden factors (PROOF accounting + TOY).** It adds one truncated-series pair of degree \(\le K\) to the interpoland: \(N_{\rm rad}\le 1+E_*+K(W_{\rm red}+1)\). In §8 it replaces scalar integer table entries by degree-\(<m\) ring elements, adding one base-like factor: \(D_Z\le (m-1)(W_{\rm red}+1)\) and a factor \(mM_0\) in the \(U_Z\) bound relative to a scalar table, increasing auxiliary-prime/CRT/height bounds. A materialized table has \((J+1)(K+1)\) ring coefficients; successive series multiplication costs \(O(J)\) series multiplications, while a naive per-frequency scan of \(J\) entries costs a factor \(\sim J\) and **erases C10-1's radius-query saving** unless a compressed geometric Fourier sum (only for constant/geometric scalar weights) is implemented and charged.

4. **The combination is conditionally useful only where E15 saves more than the table overhead, and never changes the leading constant.** On the toy ball fixtures, the radial table still wins strongly: F1/F3 \(W_{\rm eff}=8\) vs C10-1/C9-1 \(W=19\) (\(N:17\) vs \(39\)), F4 two-base \(W_{\rm eff}=13\) vs \(24\) (\(N:27\) vs \(49\)); cost-increase fixture F2 has \(W_{\rm eff}=15>5\) and is rejected; published E15 rows show \(W_{\rm red}+1=22=W_{\rm C9}\) (embedded C9 \(J=4\), all degree saving restored) and \(16+1=17>9\) (rank-3 pure \(W_v\), loses to whole-pair baseline). **Verdict:** the identity is a valid compatibility theorem, but it is not a universal improvement and should be retained only as a conditional hidden-factor optimization with fallback \(\lambda=0\) (plain C10-1) when \(W_{\rm red}+1\ge W_{\rm C9}\), or when the ring-valued interface/compressed table evaluation cannot be implemented and charged. All changes remain inside \(D_*=2^{O(\sqrt n)}\); the leading constant \(\sqrt{12}\) is unchanged and no \(O(n^{1/3})\) or ECDLP claim is made.

---

## 1. Formal identity and proof (PROOF)

### 1.1 Setup, common lifts, denominator clearing

Fix one group (one sum of the form (4.6), one branch, one choice of differences), its ring
\[
R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f),\qquad M_0=p^{e+1},\qquad D_{\rm w}=p^eD',\quad p\nmid D',
\]
with residue field \(k\cong\mathbb F_{p^m}\) and truncation \(K\ge0\). Let \(R[t]/(t^{K+1})\) denote truncated series. Fix a **single lift** \(V_b\in R[t]/(t^{K+1})\) of each original unit base \(b\in\{1,\dots,B\}\) (or of each absorbed base \([V_b^c]_K\)); all satisfy \(V_b(0)\in R^\times\). Let \(z\) collect all digit/variable coordinates, with full domain \(\mathcal D\) fixed by the displayed quadratic constraints, and let
\[
R(z)=\sum_{i=0}^{k_0-1}z_i^2,\qquad j=R(z),\qquad Q_J(z)=R(z)-J.
\]
For the scalar sphere/ball variables \(z\) are the \(k_0\) outer digits; other variables are summed in the same group and do not enter \(R\). Let \(P_b(z)\in\mathbb Z\) be the integer-valued unit exponents (quadratic in the integral basis \(1,z_i,\binom{z_i}{2},z_iz_j\), with any explicit \(t^{E}\) factor kept separate). Fix integers \(a_b\in\mathbb Z\) and define the reduced integer-valued quadratics
\[
P_b'(z):=P_b(z)-a_b Q_J(z)=P_b(z)-a_bR(z)+a_bJ .
\tag{1.1}
\]
For unshifted coordinates \(Q_J\) has integral-basis coefficients \(q=(-J;\,1,\dots,1;\,2,\dots,2;\,0)\), so \(P_b'\) is integral in the same basis (the shifted form (1.6)–(1.9) of C10-E15 applies verbatim if coordinates are translated).

Let \(w_j\in\mathbb Z\) be the scalar ball/shell weight (cleared by \(D_{\rm w}\); for the unweighted C10-1 ball \(w_j=D_{\rm w}\) for \(0\le j\le J\) and zero otherwise). In \(R[t]/(t^{K+1})\), every \(V_b\) is a unit, so integer powers add:
\[
V_b(t)^{P_b(z)}=V_b(t)^{P_b'(z)}\,V_b(t)^{a_b(j-J)}
\quad\text{in }R[t]/(t^{K+1}).
\tag{1.2}
\]
For several bases multiply (1.2) and combine the radius-only factors:
\[
T_j(t):=w_j\prod_{b=1}^{B}V_b(t)^{a_b(j-J)}\in R[t]/(t^{K+1}),
\qquad 0\le j\le J .
\tag{1.3}
\]
Negative exponents in (1.3) are defined by the unit-series inverse in the truncated ring:
\(V_b^{-1}\equiv V_b'=[V_b^{-1}]_K\pmod{t^{K+1}}\) since \(V_b(0)\in R^\times\); this introduces no new denominator and uses only the chosen lift. Then pointwise for every \(z\in\mathcal D\) with \(j=R(z)\le J\),
\[
w_j\prod_b V_b^{P_b(z)}
=T_j(t)\prod_b V_b^{P_b'(z)}
\quad\text{in }R[t]/(t^{K+1}).
\tag{1.4}
\]
Summing (1.4) over the full ball \(\mathcal D_{\rm ball}=\{z\in\mathcal D:R(z)\le J\}\) gives the exact pre-interpolation identity
\[
\boxed{\;
\sum_{z\in\mathcal D_{\rm ball}}w_{R(z)}\prod_b V_b^{P_b(z)}
=
\sum_{z\in\mathcal D_{\rm ball}}T_{R(z)}(t)\prod_b V_b^{P_b'(z)}
\pmod{t^{K+1}} .
\;}
\tag{1.5}
\]
Because \(D_{\rm w}\) multiplies the weights \(w_j\) and is scalar, (1.5) is already the cleared identity; equivalently
\(D_{\rm w}S_{\rm old}=\sum_z D_{\rm w}w_j\prod V_b^{P_b}\) and each table entry is \(D_{\rm w}\) times the corresponding uncleared unit product. Equality holds in \(R[t]/(t^{K+1})\) before any node evaluation, interpolation or division.

**Common lifts and signed differences.** All redundant digit representations, both sides of every signed difference, and the table (1.3) must use the same lifts \(V_b\). Different lifts of the same unit can differ by \(p\)-multiples and alter the result after late division in general (lifting.tex Example 1.2 / Example 7.1); using one lift guarantees (1.2) in \(R[t]/(t^{K+1})\). For a signed difference, expand both sides with the same \(P_b'\), the same \(a_b\), the same table entries \(T_j\), and the same positive shifts; off-support points then cancel at every node exactly as in C9-1. Support-only equalities, side-dependent \(a_b\) or independent lifts are not allowed.

### 1.2 Avoiding illegal inversion at nonunit nodes; positivity shifts

Two different operations must not be confused:

1. **Series inverse in \(R[t]/(t^{K+1})\)** (legal): \(V_b(0)\in R^\times\), so \(V_b^{-1}\bmod t^{K+1}\) and \(T_j(t)\bmod t^{K+1}\) exist for every \(j\) and have degree \(\le K\). This is how (1.3) is built, including negative radial exponents.
2. **Evaluation at a node \(\lambda\in R\)** (where \(V_b(\lambda)\) need not be a unit): evaluation \(R[t]\to R\) does **not** respect truncation mod \(t^{K+1}\) because \(\lambda^{K+1}\ne0\) in general. Thus \(V_b(\lambda)^{-1}\ne [V_b^{-1}]_K(\lambda)\) even at unit nodes (toy F3: mismatch 16/16 unit nodes; F4: 26/26 for both bases), and at a nonunit/zero node \(V_b(\lambda)^{-1}\) does not exist at all. Computing a radial table entry at the node as \(w_jV_b(\lambda)^{a_b(j-J)}\) is therefore both illegal for \(a_b>0,j<J\) at nonunit nodes and mathematically wrong even at units. Instead evaluate the already-truncated polynomial \(T_j(t)\) at \(\lambda\) by Horner:
   \[
   T_j(\lambda)=\sum_{c=0}^{K} [t^c]T_j\cdot\lambda^c\in R,
   \]
   which uses only ring multiplication/addition, and use only strictly positive powers \(V_b(\lambda)^{P_b'(z)+s}\) of the base series at nodes.

**Strict positivity.** For each active shifted pair (basis-split \(B_{b,q}(z)\) with shift \(s_{b,q}=\max(0,1-l_{b,q})\), or whole-pair \(P_b'\) with common shift \(s_b=\max(0,1-l_b)\), signed variant \(s_b=1-l_b\) if desired), choose the bound \(l_{b,q},u_{b,q}\) on the **entire ball domain** \(\mathcal D_{\rm ball}\) (not only on the exact sphere; the ball can have a larger coordinate range — see F1/F3 where coordinate range grows from \(\pm2\) on the sphere to \(\pm3\) on the ball). Then \(1\le B_{b,q}(z)+s_{b,q}\le u_{b,q}+s_{b,q}\) (resp. \(1\le P_b'(z)+s_b\le u_b+s_b\)) everywhere. The corresponding common factor is folded into the table or undone once after interpolation:
\[
V_b^{P_b+s_b}=V_b^{s_b}V_b^{P_b},\qquad
V_b^{P_b(z)}=V_b^{s_b}\cdot V_b^{-s_b}V_b^{P_b'(z)}V_b^{a_b(R-J)} .
\tag{1.6}
\]
Define the shifted radial table
\[
T_j^{(s)}(t):=w_j\prod_b V_b(t)^{a_b(j-J)-s_b}\in R[t]/(t^{K+1}),
\qquad
H_{\rm rad}(t):=\sum_{z\in\mathcal D_{\rm ball}}T_{R(z)}^{(s)}(t)\prod_b V_b(t)^{P_b'(z)+s_b}
\tag{1.7}
\]
(for basis-split pairs, replace each base by its absorbed pair series \([V_b^c]_K\) and its shift \(s_{b,q}\), equivalently multiplying \(T_j\) by the inverse series \(U_{\rm sh}^{-1}\)). Then (1.5) still holds mod \(t^{K+1}\) with \(T_j^{(s)}\), because (1.6) just adds and subtracts the same \(s_b\) in the exponent. Two equivalent implementations:
- **fold**: keep \(V_b^{-s_b}\) inside \(T_j^{(s)}\) (toy option 5) — no post-interpolation undo;
- **undo**: use \(T_j(t)=w_j\prod V_b^{a(j-J)}\) in \(H_{\rm rad}\), then multiply the \(K+1\) low coefficients by the unit series \(\prod_b V_b^{-s_b}\bmod t^{K+1}\) (or basis-pair \(U_{\rm sh}^{-1}\)).
Both give exactly the same low coefficients (toy checks fold vs unfold equality in all fixtures). All node exponents are \(\ge1\), so zero/nonunit base values at nodes are harmless; no node inverse is ever evaluated. In particular, at \(\lambda\) with \(V_b(\lambda)=0\) the term is simply zero, with no \(0^0\) or negative-power ambiguity.

### 1.3 Interpolation, degree bound, and late division

Let every active shifted pair have series \(U_{b,q}\in R[t]/(t^{K+1})\) of degree \(K_{b,q}\le K\) and positive max exponent \(W_{b,q}=u_{b,q}+s_{b,q}\ge1\); let \(W_{\rm red}:=\sum_{b,q}W_{b,q}\) over all active pairs of all bases (including explicit \(t^E\) basis pairs if expanded as in C9-1). Since every table entry \(T_j^{(s)}(t)\) has degree \(\le K\) (truncated to \(K+1\) coefficients), the ordinary polynomial
\[
H_{\rm rad}(t)=t^{E}\sum_{z\in\mathcal D_{\rm ball}}T_{R(z)}^{(s)}(t)\prod_{(b,q)}U_{b,q}(t)^{B_{b,q}(z)+s_{b,q}}
\tag{1.8}
\]
has \(t\)-degree strictly less than
\[
\boxed{\;N_{\rm rad}=1+E_*+\sum_{(b,q)}K_{b,q}(u_{b,q}+s_{b,q})+K
      \;\le\;1+E_*+K(W_{\rm red}+1). \;}
\tag{1.9}
\]
The extra \(+K\) (one series-length) is the price of a ring-valued radial table entry. For a whole-pair representation per base, \(W_{\rm red}=\sum_b (u_b+s_b)\) and the same \(+1\) table pair appears; if the table happens to be scalar (all \(a_b=0\) or the table entries collapse to scalars), the \(+K\) term is absent, recovering the C9-1/C10-1 degree. At nodes \(\lambda=\lambda_1,\dots,\lambda_N\in R\) lifting distinct nonzero residues of \(k\), all node differences are units; the ordinary polynomial (1.8) is evaluated as
\[
H_{\rm rad}(\lambda)=\lambda^{E_{\rm node}}\sum_{z\in\mathcal D_{\rm ball}}T_{R(z)}^{(s)}(\lambda)\prod_{(b,q)}U_{b,q}(\lambda)^{B_{b,q}(z)+s_{b,q}},
\tag{1.10}
\]
using only positive powers and Horner table evaluation. Ordinary Newton/Lagrange interpolation over \(R\) recovers \(H_{\rm rad}\) (degree \(<N_{\rm rad}\)) and hence its low coefficients \(c_0,\dots,c_K\), which by (1.5) equal
\[
(c_0,\dots,c_K)\equiv D_{\rm w}H_{\rm can}\pmod{t^{K+1}}
\]
after the common positivity undo if used. The §7.3 late-division pipeline is unchanged: represent each coordinate of \(c_0,\dots,c_K\) in \([0,M_0)\), divide by \(p^e\) (all coordinates are divisible by \(p^e\) because equality holds in \(R[t]/t^{K+1}\)), reduce mod \(p\), and multiply by \((D'\bmod p)^{-1}\). No inverse of \(p\) is used in \(R\), and changing representatives by \(M_0=p^{e+1}\) changes the quotient by \(p\). The toys verify both \(D'=1\) and \(D'=2\) over GR(27,5) (D_w=9 and 18) with full low-coefficient equality and mod-3 recovery.

### 1.4 Why setting the radial factor to 1 is invalid; relation to C10-E15

On the exact boundary \(R(z)=J\), \(a_b(j-J)=0\) and \(T_J=w_J\). On any interior point \(j<J\) with \(w_j\ne0\) and \(a_b\ne0\), \(V_b^{a_b(j-J)}\) is generally not \(1\) in \(R[t]/(t^{K+1})\) (toy F1/F3 show table entries at \(j=9,11\) differ). Setting \(T_j=w_j\) computes
\[
\sum_{R(z)\le J} w_j\prod_b V_b^{P_b'(z)}
\quad\text{instead of}\quad
\sum_{R(z)\le J} w_j\prod_b V_b^{P_b'(z)}\prod_b V_b^{a_b(j-J)},
\]
which differs on every contributing interior point by the unit factor \(\prod_b V_b^{a_b(j-J)}\ne1\); the discrepancy is generally nonzero in the low coefficients (toy F1/F2/F3/F4/F5: 2/3 wrong; wrong sign \(V^{-a(j-J)}\) also 2/3 wrong). Thus C10-E15's ballot impossibility theorem ("no nonzero quadratic polynomial vanishes on the whole ball \(J\ge2\), so exponent-only reduction cannot be used on an inequality") remains true. The radial table does **not** produce a quadratic identity vanishing on the ball; it preserves the exact missing factor as a radius-dependent ring-valued weight and pays degree/interface for it. The two representations of scalar 17 in the \(B=5,k=3,J=12\) ball, \((2,-2,1)\) of norm 9 and \((-3,-1,1)\) of norm 11, are both interior and illustrate the two distinct radial factors \(V^{-3}\) and \(V^{-1}\) in F1/F3. For a genuine characteristic-3 ring fixture with denominator clearing, we also display both a \(D_{\rm w}=9\) and \(D_{\rm w}=18=9\cdot2\) run.

---

## 2. Exact finite verification (`c11_ball_radial_toy.py`, TOY)

All arithmetic is exact over the stated rings/series; no floating point is used in interpolation or recovery. \(K=2\), \(E_*=0\), \(B=5\), all balls centered at 0 in digit space with \(\operatorname{val}(x)=x_0+5x_1+25x_2\) when \(k=3\) (so scalar 17 has the two promised representations). The five requested evaluations are implemented as: (1) direct signed-series sum over the full ball (and direct radial-series sum); (2) C9-1 baseline (basis-split and whole-pair, scalar weights); (3) invalid radial deletion \(T_j=w_j\); (4) proposed radial table with basis-split reduced exponents, truncated-series entries evaluated by Horner, common \(U_{\rm sh}\) undone after interpolation; (5) proposed whole-pair table with common positivity shift \(s_b=\max(0,1-l_b)\) folded into \(T_j^{(s)}\), and its equivalent post-interpolation-undo version.

### 2.1 Fixtures and exact results

| fixture | ring, domain, base(s), reduction | C10-1/C9-1 baseline | E15 reduced + radial table |
|---|---|---|---|
| **F1** | \(\mathbb F_{101}\), ball \(k=3,J=12\) (179 pts), \(U=1+2t+5t^2\), \(P=R+2z_1-12\), \(a=1\Rightarrow P'=2z_1\) | split \(W=43,N=87\); whole \(W=19,N=39\); best \(W_{\rm C9}=19,N=39\) | split \(W'=7\to W_{\rm eff}=8,N=17\); whole \(W'=13\to W_{\rm eff}=14,N=29\); optimizer candidates \(\{0,1,3\}\) chooses \(\lambda=1\) |
| **F2** | \(\mathbb F_{101}\), ball \(k=2,J=5\) (21 pts), \(U=1+2t+5t^2\), \(P=z_1\), forced \(a=1\Rightarrow P'=5-z_2-2\binom{z_1}{2}-2\binom{z_2}{2}\) | split=whole \(W=5,N=11\) | split \(W'=14\to W_{\rm eff}=15,N=31\); whole \(W'=8\to W_{\rm eff}=9,N=19\); optimizer W_eff: \(\lambda=0:6\) vs \(\lambda=1:15\), chooses \(0\) and rejects reduction |
| **F3** | GR(27,5): \(p=3,e=2,m=5,M_0=27\), 242 nonzero nodes; same 179-pt ball, \(U_0=1+t+3Xt^2\), same \(P,a=1\); \(D_{\rm w}=9\) and \(18=9\cdot2\) | same \(W=19,N=39\) (split 43/87) | same \(W_{\rm eff}=8,N=17\) / whole \(14,29\); all low coeffs \(=D_{\rm w}S_{\rm ref}\); divisible by 9; recovered mod 3 for both \(D'=1,2\) |
| **F4** | GR(27,5), ball \(k=2,J=5\) (21 pts), two bases \(V=1+t,\ W=1+t+3Xt^2\); \(a_V=1,a_W=2\); \(P_V=R+2z_1\to P_V'=5+2z_1\), \(P_W=2R+z_1z_2\to P_W'=10+z_1z_2\); radius weights \(w_j=j+1\); \(D_{\rm w}=9,18\) | split \(W=41,N=83\); whole \(W=24,N=49\); best \(W_{\rm C9}=24,N=49\) | split \(W'=12\to W_{\rm eff}=13,N=27\); whole pub \(W'=21\to W_{\rm eff}=22,N=45\) (signed shift would give \(14\to15,31\)); one combined table multiplies both bases; recoveries pass |
| **F5** | literal \(\mathbb Z/27=\mathrm{Ring}(3,2,1)\), \(K=2\), same 179-pt ball/direct sum, \(U=1+t+3t^2\) | — | direct truncated-ring identity matches 3/3; radial \(W_{\rm eff}=8\) needs \(N=17>2\) nonzero nodes (residue field \(\mathbb F_3\) has only 2); `nodes_for` rejects; deletion/wrong-sign direct mismatch 2/3 |

Notes on the table:
- **F1/F3 scalar 17:** \((2,-2,1)\) norm 9 and \((-3,-1,1)\) norm 11 both lie inside \(J=12\); direct \(P\) values are \(1\) and \(-7\), reduced \(P'=2z_1\) values are \(4\) and \(-6\); the table entries at radii 9 and 11 are distinct truncated series. Both reps are interior, not on the boundary.
- **F3/F4 nonunit nodes and zero nodes:** GR(27,5) has 242 nonzero nodes. In F3 the radial construction uses 17 nodes; \(U_0\) is a unit series with 1/17 node values nonunit (nonzero nonunit), 0 zero; on the remaining 16/16 unit nodes `R.inv(U0(lam))` differs from the truncated-series inverse evaluation; negative power at the nonunit node raises `ZeroDivisionError`. F4 uses 27 nodes; each base has 1/27 nonunit node value, and 26/26 unit nodes show the node-inverse vs series-inverse mismatch; negative power raises. A separate zero-node control \(1-t\) at \(\lambda=1\) gives value 0; `R.pow(0,-1)` raises, while Horner evaluation of \([1+t+t^2]\) at 1 is a legal ring element. F1/F2 field runs also contain zero/nonunit nodes (F1 1/17 nonunit zero node; F2 2/31).
- **D_w clearing/recovery:** F3/F4 with \(D_{\rm w}=9\) and \(18=9\cdot2\): low radial and whole-shift coefficients equal \(D_{\rm w}S_{\rm ref}\bmod27\), every coordinate divisible by 9, and late division followed by multiplication by \(2^{-1}=2\bmod3\) recovers \(S_{\rm ref}\bmod3\) for both \(D'=1\) and \(D'=2\). In F3, dividing the pre-undo low coefficient by 9 before undoing \(U_{\rm sh}\) recovers only 1/3 coefficients correctly (2/3 wrong), although the pre-undo low is coordinatewise divisible by 9 because it is 9 times a ring series. (This is the analogue of the C9-1 early-division failure.)
- **Pointwise geometric progression control (F1):** using the untruncated pointwise recurrence \(T_{j+1}(\lambda)=T_j(\lambda)V(\lambda)^{a}\) instead of Horner evaluation of the truncated table polynomials fails: at node 0, 11/12 used radii differ, and interpolation gives 3/3 wrong low coefficients. Successive **series** recurrence \(R_{j+1}=R_jS\bmod t^{K+1}\) is valid and agrees with naive per-entry powers on all 13 radii (F1).
- **Characteristic-3 / Z/27:** F3/F4 are characteristic-3 exact tests with \(M_0=27\), genuine \(p^e\) clearing (\(p^e=9\)) and denominator division. F5 shows that over the literal ring \(\mathbb Z/27\mathbb Z\) the residue field \(\mathbb F_3\) has only two nonzero elements, so no radial-table interpolation with \(K\ge1\) and \(N\ge3\) can be instantiated; the residue extension GR(27,5) with 242 nonzero nodes is required (already the C10-E15/C9-1 toy convention). Direct truncated-series identity still holds over literal \(\mathbb Z/27\).

### 2.2 Negative controls and counts

- **Invalid radial deletion** \(T_j=w_j\): uncleared direct and interpolated low coefficients wrong in 2/3 checks on F1/F2/F3/F4 (and 2/3 direct in F5); rejected in every fixture. On the cleared GR(27,5) runs the discrepancy happens to be divisible by \(p=3\) and is annihilated modulo \(p^{e+1}=27\) by \(D_{\rm w}=9\) or 18 (cleared mismatch 0/3); the checker therefore explicitly runs and rejects the uncleared (D_w=1) ring controls and reports both (see output).
- **Wrong radial sign** \(T_j=w_j\prod V_b^{-a_b(j-J)}\): 2/3 wrong low coefficients in all fixtures (uncleared controls; cleared ring mismatch likewise p-masked); rejected.
- **Missing one base's radial factor** in the two-base F4 fixture (setting \(a_W=0\) only in the table): uncleared direct mismatch 2/3; rejected (cleared mismatch 1/3).
- **Nonunit inversion / node-vs-series inverse:** negative power at nonunit node raises (F3, F4); 16/16 and 26/26 unit-node inverses differ from truncated-series inverse evaluations; zero-node \(1-t\) raises at \(\lambda=1\). All valid radial constructions avoid any node inversion and still match direct evaluation (including at zero/nonunit node values).
- **Pointwise geometric shortcut:** F1 11/12 radii differ at node 0 and 3/3 low coefficients wrong; rejected. (Only series-level geometric progression is valid.)
- **Divide-before-undo:** F3 2/3 wrong mod-3 coefficients; rejected.
- **Off-ball / C10-E15 checks:** C10-E15 already proved no quadratic identity vanishes on the ball \(J\ge2\) (full rank 6/6, 10/10); the toy fixtures show the radial table must be present at every interior representation, and on the exact sphere the factor is 1 as expected.

Summary counters from the saved run (`c11_ball_radial_output.txt`): assertions passed 244, failed 0; low-coefficient equality checks 165; negative-control low-coefficient mismatches 52; negative controls executed 15; table construction time 0.041 s; interpolation time 2.318 s; elapsed 2.406 s.

---

## 3. Cost accounting (PROOF formulas + TOY ledger)

### 3.1 Radius table construction, storage, node evaluation

Let the scalar radius run over \(0\le j\le J\) (or the table's \(m_i=J_*\) entries in §8). With \(B\) bases,
\[
T_j(t)=w_j\prod_{b=1}^{B}V_b(t)^{a_b(j-J)}\pmod{t^{K+1}},\qquad j=0,\dots,J.
\]
- **Storage if materialized:** \((J+1)(K+1)\) ring coefficients; each ring element has \(m\) coordinates in \(\mathbb Z/M_0\mathbb Z\), so \((J+1)(K+1)m\log_2 M_0\) bits (plus scalar weights if not folded). This is \(K+1\) times the scalar table's \((J+1)\log_2 M_0\) bits (and \(m\) times the scalar coordinate count). At \(n_{\rm paper}=259\) (\(a=17,B=65537,J_*=18\,253\,611\,008\)), \(J_*+1=18\,253\,611\,009\) (\(\log_2=34.087463\)); at \(K=2\), \((J_*+1)(K+1)=54\,760\,833\,027\) coefficient slots per materialized table. All these sizes are within the paper's \(D_*\)-scale storage allowance asymptotically, but they are charged and must not be treated as free scalar lookups.
- **Naive construction:** for each \(j\) and each base, a signed power of a truncated unit series via repeated squaring \(O(\log(2+|a_b(j-J)|)\,M_R(K))\) ring operations, where \(M_R(K)=O(K^2)\) coefficient operations for naive convolution, plus \(B-1\) multiplications; total \(O(J\,B\log(aJ)\,K^2)\) naive coefficient operations.
- **Successive series recurrence (valid):** precompute
  \[
  R_0(t)=\prod_b V_b(t)^{-a_bJ},\qquad S(t)=\prod_b V_b(t)^{a_b}\pmod{t^{K+1}},
  \]
  then \(R_{j+1}(t)=R_j(t)S(t)\bmod t^{K+1}\). One truncated series multiplication per radius gives all \(J+1\) entries in \(O(\log(aJ)\,B+J)\) series multiplications \(=O(JK^2+(\log(aJ))B K^2)\) coefficient operations, with \(O(JK)\) storage. The toy verifies equality of this recurrence with the naive construction on every radius (F1 13/13; table build 0.041 s).
- **Pointwise geometric progression is not a valid substitute for node evaluation.** Forming \(T_j(\lambda)\) by \(\lambda\)-pointwise recurrence \(T_{j+1}(\lambda)=T_j(\lambda)\prod_b V_b(\lambda)^{a_b}\) evaluates the untruncated series/rational function, not the truncated polynomial \(T_j(t)\in R[t]/t^{K+1}\); it fails F1 (11/12 radii differ at node 0; 3/3 low coefficients wrong). It also requires negative node powers at nonunit/zero nodes, which are illegal. A valid pointwise shortcut exists only if one keeps the full series (not a finite-degree interpoland), which §7 does not do.
- **Node-local table evaluation:** with the table materialized as series coefficients, evaluating \(T_j(\lambda)\) for every radius \(j\) used in the sum costs \(O(\#\text{radii}\cdot K)\) ring multiplications per node (Horner), after which powers are cached. Toy total Horner operations: F1/F3 408 over 17 nodes (24/node for 12 radii, K=2), F2 310 over 31 nodes (10/node), F4 270 over 27 nodes (10/node); whole-shift variants 696, 190, 450 respectively. If all \(J+1\) radii are needed, this is \(O(JK)\) per node. This work must be charged in the node-local row (it is small in toys, but \(J_*\) is \(\sim2^{34}\) at 256 bits).
- **Per-frequency §8 table sum:** in arithmetic.tex the table enters as \(\sum_{j=0}^{m_i}a_{i,j}e^{\pi P_fj/(m_i+1)}e(-b_ij/L_i')\). For a ring-valued table \(T_j\), this sum is an \(R\)-valued truncated series/ring element per frequency. If the scalar weights \(w_j\) are constant (or geometric) and one works in \(R[t]/(t^{K+1})\), the sum \(\sum_{j=0}^J w_jR_j(t)\zeta^j\bmod t^{K+1}\) can be computed by geometric binary powering in the series ring in \(O(\log J)\) series multiplications, then evaluated at the node by Horner \(O(K)\). If \(w_j\) is an arbitrary scalar shell-weight sequence, no geometric shortcut exists; a per-frequency scan is \(O(J)\) entries (or \(O(JK)\) series coefficient work), which multiplies the ball query cost by \(\sim J\) and **cancels C10-1's \(J_*\)-factor radius-query saving** relative to the original sphere scan. This is an explicit stopping condition unless a charged compressed formula is supplied. Even in the geometric case, the Fourier coefficient is now ring-valued (\(m\) coordinates) rather than a scalar integer.

### 3.2 Ring-valued table versus the §8 scalar integer-weight interface

In `arithmetic.tex` (8.1)/(8.2), scalar table entries \(a_{i,j}\in\mathbb Z/M_0\mathbb Z\) are reduced modulo an auxiliary prime and act as scalar integer weights in the local node sum. The reconstruction bounds are
\[
\deg Z\le D_Z=(m-1)W,\qquad
\|Z\|_1\le U_Z=(2C+1)^sM_0^h(mM_0)^W ,
\]
where \(W\) is the total positive-max unit exponent budget including \(t^E\) pairs. Ring-valued radial table entries \(T_j(\lambda)\in R\) are polynomials of degree \(<m\) over \(\mathbb Z/M_0\mathbb Z\), not scalar integers. They cannot be substituted into the scalar integer lookup without changing the interface. If each summand has one extra degree-\(<m\), coefficient-norm-\(\le mM_0\) factor (treating the radial table as one extra base-like factor of exponent 1), then
\[
D_Z^{\rm ring}\le (m-1)(W_{\rm red}+1),\qquad
U_Z^{\rm ring}\le (2C+1)^s M_0^{h-1}(mM_0)^{W_{\rm red}+1}
\tag{3.1}
\]
relative to a baseline with one scalar table and \(W_{\rm C9}\) (for the full table version with \(h\) tables, the ring-valued scalar-ball entry replaces one \(M_0\) factor by \(mM_0\); equivalently \(W\mapsto W_{\rm red}+1\)). Consequences:
- **Polynomial reconstruction degree** \(D_Z\) gains an extra \(m-1\); in toy GR(27,5) \(m=5\): F3 \(D_Z:76\to32\) (ratio 0.421), F4 \(96\to52\) (0.542); in the prime-field toy F1 \(m=1\) so \(D_Z=0\) both, but \(W\) still controls \(N\), auxiliary threshold/skip bounds and the \((mM_0)^W\) height factor.
- **CRT height** in `cost.tex`: \(O((D_Z+1)(\log_2(2U_Z)+\log_2\ell_{\max}+1))\), which is quadratic in \(W\) (algebraic order; audit correction to C9-1). It grows with both \(D_Z\) and \(\log_2U_Z\); the ring table multiplies one factor by \(mM_0\) relative to a scalar table entry (absorbed in \(W_{\rm red}+1\)) while the E15 reduction may shrink \(W\). In F3 the net degree/CRT proxy improves only because \(W_{\rm red}+1=8<19\); when \(W_{\rm red}+1\ge W_{\rm C9}\) it is not an improvement.
- **Auxiliary primes and evaluations:** the prime threshold \(\ell>D_Z+\sum_j\deg V_j+2\) (plus the skipped-prime bound \(b_0\)) increases because \(D_Z\) gains \(m-1\) and the table factor contributes its degree-\(<m\) polynomial to the product; the CRT product target \(>2U_Z\) grows by the factor above, requiring more/larger auxiliary primes and additional interpolation points \(D_Z+1\) per prime. In addition, at every auxiliary prime the ring-valued table has \(m\) coordinate weights instead of one scalar, increasing that table's per-prime storage/scan work by up to \(m\) (or by one extra factor in the product degree). All these are \(D_*\)-hidden polynomial/exponential-in-\(\sqrt n\) factors but must be charged when comparing to C10-1.
- **Frequencies and storage:** no new quadratic constraint, no new table number \(h\), no new period \(L_i'\), and no new frequency count \(N_f\); the scalar ball table remains one table with the same \(m_i,L_i'\). What changes is per-frequency coefficient arithmetic (ring-valued/truncated-series geometric sum), table storage \((J+1)(K+1)m\log_2M_0\) bits instead of \((J+1)\log_2M_0\), and per-node Horner \(O(\#\text{radii}\cdot K)\). If one cannot implement the compressed geometric Fourier sum, the naive \(J\)-loop per frequency/tuple is an uncharged extra radius loop and must be rejected.

### 3.3 Recalculation against C9-1, C10-1, and E15 individually

Let \(W_{\rm C9}=\min(W_{\rm split,0},W_{\rm whole,signed})\) be the C9-1 optimized positive-max/degree bound on the full ball with unreduced \(P\); \(W_{\rm red}\) the corresponding reduced bound on the full ball (basis-split or whole-pair, with common shifts); and \(W_{\rm eff}=W_{\rm red}+1\) the radial-table interpoland pair count (and §8 extra-base count).

| scheme | valid on ball? | interpoland \(N\) | \(W\)/height budget | table/interface | query multiplicity |
|---|---|---|---|---|---|
| **C9-1 alone** | exact sphere only | \(1+E_*+K W_{\rm C9}\) | \(W_{\rm C9}\), scalar; \(D_Z=(m-1)W_{\rm C9}\) | scalar table point mass | radius scan \(J_*+1\) per center |
| **C10-1 alone** | ball yes | \(1+E_*+K W_{\rm C9}\) | \(W_{\rm C9}\), scalar; \(D_Z=(m-1)W_{\rm C9}\) | scalar ball prefix, geometric \(O(1)\) per freq (unverified §8 dyadic/CRT gap per C10-1 audit) | 1 ball query (+extraction) |
| **E15 alone** | exact sphere only (invalid on ball interior) | \(1+E_*+K W_{\rm red}\) | \(W_{\rm red}\), scalar; \(D_Z=(m-1)W_{\rm red}\) | scalar point mass, no ring table | exact sphere only; cannot use ball saving |
| **proposed E15+C10-1 radial** | ball yes | \(\le1+E_*+K(W_{\rm red}+1)\) | \(W_{\rm red}+1\) base-like/ring; \(D_Z\le(m-1)(W_{\rm red}+1)\), \(U_Z\) gains \(mM_0\) factor; compressed freq sum needed | ring-valued truncated-series table; storage \((J+1)(K+1)m\log M_0\); per-node \(O(\#\text{radii}\cdot K)\); no new period/\(N_f\) | 1 ball query (+extraction) if compressed table evaluated without \(J\)-loop |

**Toy ledger:**

| fixture | C10-1/C9-1 \(W_{\rm C9},N,D_Z\) | radial \(W_{\rm eff},N,D_Z\) | ratio \(N\) | ratio \(D_Z\) |
|---|---:|---:|---:|---:|
| F1 field (m=1) | 19, 39, 0 | 8, 17, 0 | 0.436 | — (no extension degree) |
| F3 GR(27,5) (m=5) | 19, 39, 76 | 8, 17, 32 | 0.436 | 0.421 |
| F4 GR(27,5) two-base | 24, 49, 96 | 13, 27, 52 | 0.551 | 0.542 |

**Selected C10-E15 published family rows (arithmetic re-check; table adds +1):**

| family (K=2) | \(W_{\rm split,0}\) | \(W_{\rm red}\) | \(B_{\rm C9}\) | \(W_{\rm eff}=W_{\rm red}+1\) | outcome |
|---|---:|---:|---:|---:|---|
| R2 pure \(C_{3,v}\) gamma | 23 | 6 | 23 | 7 | beats C10-1/C9-1 hidden \(W\) |
| R3 pure \(C_{3,v}\) gamma | 42 | 16 | 42 | 17 | beats C10-1/C9-1 hidden \(W\) |
| R2 pure \(W_v\) gamma | 24 | 6 | 5 | 7 | loses to whole-pair \(B_{\rm C9}=5\) |
| R3 pure \(W_v\) gamma | 43 | 16 | 9 | 17 | loses to whole-pair \(B_{\rm C9}=9\) |
| R3 embedded C9 \(J=4\) | 22 | 21 | 22 | 22 | **table restores all eliminated \(W\)**; reject/fallback \(\lambda=0\) |
| R3 pure \(W_v\) \(U_1\) | 4 | 4 | 4 | 5 | loses (table overhead on no reduction) |
| F2 forced linear reduction | 5 | 14 (split) / 8 (whole) | 5 | 15 / 9 | total cost increases; optimizer rejects and keeps \(\lambda=0\) |

**256-bit accounting:** \(n_{\rm paper}=259\), \(a=17,A_{\rm rad}=256,B=65537,J_*=18\,253\,611\,008,J_*+1=18\,253\,611\,009\) (\(\log_2=34.087463\)), \(R=135\,105,L=5\). The radial table has \((J_*+1)(K+1)\) ring coefficients (ratio \(K+1\) over scalar entries); per-frequency scanning costs \(\sim J_*\) times C10-1's scalar prefix and would restore the radius-scan query factor, so only the compressed geometric-binomial sum with \(O(\log J)\) series multiplications per frequency (for constant/geometric \(w_j\)) keeps the C10-1 saving up to a \(\log J\)/ring-interface overhead; arbitrary weights fail compression. All table sizes/costs are subexponential \(D_*\)-level factors:

\[
\log_2 J_*=O(\sqrt n)=o(X_n),\quad
\log_2 N,\log_2 W,\log_2 D_Z,\log_2 U_Z,\log_2(\text{table slots})
\text{ are }o(X_n),
\]
and the paper's two displayed rows \(Y^{10}\) and \(Y^6 n^{d/2}\) are unchanged; optimizing yields the same \(\max\{10/\alpha,6/\alpha+\alpha/2\}=\sqrt{12}\). No fixed-schedule numerical floor is improved in a practical sense, and no finite-size 256-bit claim follows.

### 3.4 Stopping rule / verdict

Reject the radial-table optimization (fallback \(a_b=0\), plain C10-1) immediately if any of the following holds:
1. **Any low-coefficient mismatch** against the direct/reference sum, at any cleared/uncleared ring or field level, or any inconsistent lift across representations/signed-difference sides. (Toy all-pass constructions have 0 mismatches; deletion/wrong-sign/missing-factor/pointwise-geometric/divide-before-undo controls fail as required.)
2. **Any illegal node inversion or nonpositive node exponent** (including trying to compute \(U(\lambda)^{a(j-J)}\) at a nonunit/zero node, or node inverse instead of truncated series inverse); use basis-pair/common shifts and series-level inversion only.
3. **The table restores all eliminated degree/height:** if \(W_{\rm red}+1\ge W_{\rm C9}\) (or the relevant \(D_Z/U_Z/\)CRT bound does not decrease), the extra \(+1\) series pair and ring-table overhead cancel the gain (toy F2; embedded C9 \(J=4\) \(W_{\rm red}+1=22=W_{\rm C9}\); rank-3 pure \(W_v\) \(17>9\)); stop/fallback.
4. **Uncharged extra radius query loop:** a per-frequency or per-node scan of \(J\) table entries/series costing \(\sim J\) (or an uncompressed table construction/storage left out of the ledger) erases C10-1's radius-query saving; either implement and charge a geometric/closed-form compressed table sum or reject.
5. **Scalar interface cannot be generalized:** if §8's exact integer reconstruction/dyadic-CRT scheme cannot accept ring-valued table entries (extra degree \(m-1\), \((mM_0)\) norm factor, extra \(m\)-coordinate table scans/auxiliary work, larger CRT/auxiliary-prime bounds), stop; do not claim the scalar interface unchanged.
6. **No dominating improvement / leading-constant goal:** all benefits are hidden \(D_*\)-level constant factors in the \(N,W,D_Z,U_Z\), table-query-precomputation rows; if the goal is a leading \(L\)-constant gain or ECDLP improvement, reject. No \(O(n^{1/3})\) or practical ECDLP claim is made anywhere.
7. **Node-count/ring feasibility:** the required \(N_{\rm rad}\) nodes must exist as distinct nonzero residues in \(k\); literal \(\mathbb Z/27\) has only 2 nonzero residues and cannot instantiate the radial table with \(K\ge1\) (F5); use a residue extension such as GR(27,5) or fallback.

**Final verdict:** C10-E15 reduction is **compatible in principle** with C10-1 ball aggregation via the exact radius-table identity (PROOF) and all finite toy fixtures pass (TOY, 244 assertions, 165 low-coefficient equalities, 15 negative controls). However the compatibility is **conditional and not universally useful**: the table is ring-valued, adds one truncated-series degree/W unit, breaks the scalar integer-weight interface at known \(m\)-coordinate/degree/height cost, and requires compressed geometric table evaluation to avoid an uncharged \(J\) loop. It improves the hidden \(W,D_Z\)/CRT factors only when \(W_{\rm red}+1<W_{\rm C9}\) (e.g., strong C3 gamma families and F1/F3/F4), and is rejected/fallback for weak reductions, whole-pair-dominated families, and cases where the table restores all eliminated degree/height. No leading-constant change, no practical ECDLP improvement, and no \(O(n^{1/3})\) claim.

---

## 4. Caveats and limits

- **Toy scope only:** exact tests use small domains (21–179 points), \(K=2\), \(E_*=0\), synthetic bases over F_101 and GR(27,5), and direct truncated-series sums; the checker does not implement Zhang's theta/Gaussian/nets/Sections 8–10 evaluator, auxiliary primes, dyadic precision, or interval sums.
- **Ring-valued interface bounds are upper bounds:** the exact \(D_Z,U_Z\), CRT height and auxiliary-prime estimates in §3 use the paper's bounds with one extra degree-\(<m\) factor; actual implementation may use a different circuit for the table (e.g., incorporating \(T_j(\lambda)\) as a coefficient in the Gaussian sum) whose cost must be re-derived, not assumed smaller. The scalar-table baseline comparison still uses \(W_{\rm C9}\); the ring-valued extra factor is charged as \(W_{\rm red}+1\).
- **Compressed table sum assumptions:** the \(O(\log J)\) per-frequency geometric formula is valid only for constant/geometric scalar weights and in the truncated series ring; the exact §8 dyadic/CRT/denominator-nonvanishing implementation of the prefix/geometric table sum remains unverified (same open implementation caveat as C10-1 §3.4). Arbitrary shell-weight tables lack the closed form.
- **P-adic masking in the char-3 ring toys:** with \(D_{\rm w}=p^e=9\) or 18 modulo 27, the deletion/wrong-sign discrepancy in the symmetric GR(27,5) fixture is divisible by 3 and is killed mod 27; the checker therefore documents unscaled (D_w=1) negative controls in the same ring and reports both cleared and uncleared mismatches. This is a property of the chosen fixture/precision, not a failure of the identity or of the valid constructions (which match exactly at both precisions).
- **Literal Z/27 obstruction:** F5 confirms the identity directly in \(\mathbb Z/27[t]/t^3\), but interpolation over \(\mathbb Z/27\mathbb Z\) itself is impossible for \(N\ge3\) because its residue field has only two nonzero elements; GR(27,5) is used for the genuine \(p^e\) interpolation/recovery fixtures.
- **Signed whole-pair shifts:** the checker uses the published nonnegative shift \(s_b=\max(0,1-l_b)\) for option 5; the stronger C9-1 signed shift \(s_b=1-l_b\) (allowed when \(l_b\ge2\), undone by a unit series power) can reduce \(W_{\rm eff}\) further in some multi-base cases (e.g., F4 whole-pair \(W_{\rm eff}\) 22→15), but does not change the verdict (still above F4 basis-split 13 and still conditional). Exact basis bounds depend on the full ball domain, not only the exact sphere.
- **No formal verification**; local algebra plus exact finite checks. No claim about the rest of Zhang's proof, no full-paper parameter optimization, no ECDLP or \(O(n^{1/3})\) claim.

---

### File list
- `C11_BALL_RADIAL_OPTION.md`
- `c11_ball_radial_toy.py`
- `c11_ball_radial_output.txt`
