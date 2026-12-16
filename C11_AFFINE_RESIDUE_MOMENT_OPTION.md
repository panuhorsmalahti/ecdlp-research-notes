# C11-05 — Encode affine extraction moments through auxiliary-prime residue tables

**Date:** 16 December 2026  
**Task:** C11-05 in `CODEX_NEXT_IDEAS_11.md` (lines ~556–624).  
**Sources checked:** `C10_BALL_AGGREGATION_OPTION.md`, `C10_BALL_TOPDIGIT_AUDIT.md`, `C10_FINITE_MOMENT_FOURIER_OPTION.md`, `CODEX10_MOMENT_AUDIT.md`, and Zhang's official TeX `lifting.tex`, `arithmetic.tex`, `search.tex`, `cost.tex`, `windows.tex`.  
**Deliverables:** this note, `c11_affine_residue_moment_toy.py`, `c11_affine_residue_moment_output.txt`. No existing file was modified.

**Bottom line.** At an auxiliary prime \(\ell\), an integer affine amplitude \(L(z)\) has an exact finite Fourier expansion
\[
 [L(z)]_\ell=\sum_{a=0}^{\ell-1}\widehat w_a\,e\!\left(\frac{aL(z)}{\ell}\right)
 \qquad\text{in }\mathbb Z[\zeta_\ell]\subset\mathbb C ,
\]
with explicit coefficients below. Inserting this into Zhang's auxiliary-prime count sum expresses the affine-weighted local sum as a linear combination of at most \(\ell\) ordinary count sums (or \(\ell-1\) for centered representatives, or \(\ell-1\) *new* sums if the ordinary count sum is already available) whose phase has only an added **linear** term \(aL(z)/\ell\): the Gaussian quadratic part, periods, tables, constraints, dimension, and latent-variable structure are unchanged. No differentiated recurrence or derivative of the Gaussian phase is needed. The local result is congruent modulo \(\ell\) to the affine-weighted sum; running all auxiliary primes and CRT reconstructs the integer moment modulo the required modulus, and the eventual scalar division \(G/F\bmod p\) is performed only after reconstruction and only when \(F\not\equiv0\pmod p\). If \(F=0\) (or is a nonunit in the lifted ring), no inverse is assumed; fallback is prefix/sphere extraction.

The exact modular identity is verified by **2,153 exact assertions** in 1.26 s (saved run), including exact arithmetic in \(\mathbb Z[\zeta_\ell]\), all requested controls, CRT reconstruction, and the C10-1 \(p=1009\) ball with scalar \(517\). **Actual integration into Zhang's Section 5–8 numerical/CRT evaluator is not proved or measured here**; the statement about the evaluator is conditional/structural.

**Cost/stopping verdict in one paragraph.** Each auxiliary prime adds a phase-factor up to \(\ell\) (equivalently \(\ell-1\) new ordinary count calls beyond a precomputed unweighted count), multiplies the outer absolute coefficient mass by \(\sum_a|\widehat w_a|=\Theta(\ell\log\ell)\) (about \(\log_2\ell+\log_2\log\ell\) extra fractional bits), raises the local integer width by \(\log_2\ell\) bits, and raises the required CRT product by \(\log_2\max|L|\) bits (\(\le b\) for the scalar moment; about one extra prime if primes are large). Asymptotically \(\ell\le O(D_*)\) (the paper's auxiliary primes are chosen beyond a threshold bounded by \(D_*\), and the bit length of \(U_Z\) is at most \(D_*\)), so multiplying by \(\ell\) changes \(D_*\) at most to \(D_*^{O(1)}\): \(\log_2\) overhead is still \(o(X)\), and the leading constant \(\sqrt{12}\) is unchanged. **At finite 256-bit size, however, the paper's own height bound \(U_Z\) is enormous:** \(U_Z=(2C+1)^sM_0^h(mM_0)^W\) with \(C\ge R=135\,105\), \(W\ge3(R^2+1)\), \(M_0\ge p>2^{255}\) gives \(\log_2(2U_Z)\ge1.396\times10^{13}\) bits. Any prime schedule whose product exceeds \(2U_Z\) needs an auxiliary prime \(>3.17\times10^{11}\) (elementary bound) and typically at the \(10^{13}\) scale, exceeding the prefix schedule \(k_0(2R+1)\le4\,323\,376\approx2^{22.04}\) by \(>7.3\times10^4\) and even the full radius scan \(J_*+1\approx1.825\times10^{10}\) by \(>17\times\). In the toy itself the \(p=1009\) fixtures have phase ratio \(R_{\rm total}=14.3\)–\(21.8\), exceeding the actual 12-query prefix extraction (only the large-constant fixture exceeds the crude 21-query bound; the tiny \(p=3\) fixture with three primes has \(8.6<12\)). Thus the **finite-improvement stopping rule triggers under the paper's worst-case CRT bound**: keep the exact modular identity and the asymptotic \(D_*\) evaluator statement, but do not claim a finite extraction win over prefix recovery without a much smaller actual CRT height/auxiliary-prime bound. Compare also the C10-5 continuous augmented recurrence, which has \(O(1)\) row overhead and no \(\ell\) phase factor but is unimplemented/unproved; separate per-digit moments are worse by a factor \(\sim k\). No \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim is made.

---

## 1. Where the auxiliary-prime residue table sits

Fix one scalar node/group of Zhang's construction as in `arithmetic.tex` §"Integer reconstruction" and `lifting.tex`.

- \(\ell\) is an odd auxiliary prime with primitive root \(\rho\in\mathbb F_\ell^\times\); write \(\kappa=\ell-1\).
- The power table is \(f_j=[\rho^j]_\ell\), \(j\in\mathbb Z/\kappa\mathbb Z\), initially with the least-nonnegative representative \([\cdot]_\ell\in\{0,\ldots,\ell-1\}\).
- At the node, cleared weight tables \(a_{i,j}\) (entries in \([0,\ell)\)) and quadratic forms \(J_i(z)\), integer affine intervals \(p_\nu(z)\), and a sign factor absorbed into an integer-valued quadratic \(P(z)\) yield the ordinary count sum of `arithmetic.tex` (eq. `eq:integer`):
\[
 I_\ell=\sum_{z\in\mathbb Z^s}
   f_{P(z)\bmod\kappa}\prod_\nu \mathbf 1_{I_\nu}(p_\nu(z))
   \prod_{i=1}^h a_{i,J_i(z)}\mathbf 1_{J_i(z)\le m_i}\;\in\mathbb Z ,
\]
whose residue modulo \(\ell\) is what the node/CRT pipeline consumes. The paper expands \(f\) by finite Fourier inversion of period \(\kappa\):
\[
 f_u=\frac1\kappa\sum_{t=0}^{\kappa-1}F_t e(tu/\kappa),
 \qquad F_t=\sum_{u=0}^{\kappa-1}f_u e(-tu/\kappa),
\]
giving ordinary count sums with quadratic phase \(Q(z)+tP(z)/\kappa\).
- Let \(L(z)\) be the integer affine amplitude needed for the scalar ball moment, e.g. \(L(z)=C+\operatorname{val}(x)=C+\sum_{j=0}^{k_0-1}B^jx_j\) after the scalar digits \(x_j\) are written as affine functions of the summation variables \(z\) (in the separated sum at a node). On the finite support, \(|L(z)|\le A_L\) for an explicit integer \(A_L\) (at most the interval width, \(<p\) in the log phase; \(B/2\) for a single digit).
- Define the local affine-weighted modular sum
\[
 I_\ell^{(L)}=\sum_{z\in\mathbb Z^s}
   [L(z)]_\ell\,
   f_{P(z)\bmod\kappa}\prod_\nu \mathbf 1_{I_\nu}(p_\nu(z))
   \prod_{i=1}^h a_{i,J_i(z)}\mathbf 1_{J_i(z)\le m_i}\;\in\mathbb Z .
\]
Because \([L(z)]_\ell\equiv L(z)\pmod\ell\), this satisfies
\[
 I_\ell^{(L)}\equiv \sum_z L(z)\,f_{P(z)\bmod\kappa}\prod_\nu\mathbf 1_{I_\nu}(p_\nu(z))
 \prod_{i=1}^h a_{i,J_i(z)}\mathbf 1_{J_i(z)\le m_i}\pmod\ell .
\tag{1}
\]
The right side is the weighted sum in \(\mathbb Z\); its reduction modulo \(\ell\) is independent of which integer representative of each residue is chosen in the left side.

---

## 2. Exact finite Fourier lemma and coefficients

Let \(e(x)=\exp(2\pi i x)\) and \(\zeta_\ell=e(1/\ell)\).

**Lemma 1 (amplitude expansion).** *For any section \(s:\mathbb Z/\ell\mathbb Z\to\mathbb Z\) with \(s(r)\equiv r\pmod\ell\), define
\[
 \widehat w_a=\frac1\ell\sum_{v=0}^{\ell-1}s(v)e(-av/\ell)\in\mathbb Z[\zeta_\ell]\otimes\tfrac1\ell\mathbb Z ,
 \qquad a=0,\ldots,\ell-1.
\]
Then for every integer \(L\),
\[
 s(L\bmod\ell)=\sum_{a=0}^{\ell-1}\widehat w_a\,e(aL/\ell)
 \quad\text{in }\mathbb Z[\zeta_\ell]\otimes\tfrac1\ell\mathbb Z .
\tag{2}
\]
In particular, for the least-nonnegative representative \(s(v)=g(v)=v\in\{0,\ldots,\ell-1\}\),
\[
 [L]_\ell^{\rm nn}=\sum_{a=0}^{\ell-1}\widehat g_a\,e(aL/\ell).
\tag{3}
\]
*
*Proof.* For fixed \(r\in\mathbb Z/\ell\mathbb Z\), the right side of (2) is
\[
 \frac1\ell\sum_{a=0}^{\ell-1}\sum_{v=0}^{\ell-1}s(v)e(a(r-v)/\ell)
 =\sum_{v=0}^{\ell-1}s(v)\mathbf 1_{r=v\bmod\ell}=s(r),
\]
by orthogonality \(\sum_{a=0}^{\ell-1}e(a(r-v)/\ell)=\ell\mathbf 1_{r\equiv v\pmod\ell}\). \(\square\)

### 2.1 Explicit coefficients and representative conventions

1. **Least-nonnegative representative** \(g(v)=v\), \(0\le v\le\ell-1\):
\[
 \boxed{\ \widehat g_0=\frac{\ell-1}{2},\qquad
 \widehat g_a=\frac{1}{e(-a/\ell)-1}
 =-\frac12+\frac{i}{2}\cot\!\left(\frac{\pi a}{\ell}\right)
 \quad(1\le a\le\ell-1).\ }
\tag{4}
\]
Indeed \(\sum_{v=0}^{\ell-1}vz^v=\ell z^\ell/(z-1)=\ell/(z-1)\) for \(z=e(-a/\ell)\ne1\).
2. **Centered (signed) representative** \(c(v)\in\{-(\ell-1)/2,\ldots,(\ell-1)/2\}\):
\[
 \boxed{\ \widehat c_0=0,\qquad
 \widehat c_a=\frac{i(-1)^a}{2\sin(\pi a/\ell)}
 \quad(1\le a\le\ell-1).\ }
\tag{5}
\]
Equivalently, with \(\zeta=\zeta_\ell\), \(z=\zeta^{-a}\), and \(m=(\ell-1)/2\),
\[
 \ell\widehat c_a=\zeta^{-a(m+1)}\,\ell\widehat g_a,
\]
because \(c(v)=g(v)-\ell\,\mathbf 1_{v\ge m+1}\) and the tail's DFT moves the numerator by \(z^{m+1}\).
3. **General signed/threshold representative.** For any threshold \(\lambda\in\{1,\ldots,\ell-1\}\), \(s_\lambda(v)=g(v)-\ell\,\mathbf1_{g(v)\ge\lambda}\) is another integer section. Its transform is
\[
 \widehat s_{\lambda,0}=\frac{\lambda-(\ell+1)}2,\qquad
 \widehat s_{\lambda,a}=\widehat g_a-\sum_{v=\lambda}^{\ell-1}e(-av/\ell)\quad(a\ne0).
\tag{6}
\]
Changing the representative changes \(s(L\bmod\ell)\) only by a multiple of \(\ell\), so the reconstructed sum changes only by a multiple of \(\ell\); all conventions are equivalent for the residue modulo \(\ell\). The centered convention is the special case \(\lambda=(\ell+1)/2\) with \(\widehat c_0=0\).
4. **Conjugation and pairing.** Since \(s\) is real on residues, \(\widehat w_{\ell-a}=\overline{\widehat w_a}\); pairs \(a\leftrightarrow\ell-a\) may be combined as \(2\operatorname{Re}(\widehat w_a S_a)\) if real arithmetic is preferred. For \(1\le a\le\ell-1\),
\[
 |\widehat w_a|=|\widehat g_a|=|\widehat c_a|=\frac{1}{2\sin(\pi a/\ell)}\le\frac{\ell}{4a}\quad(a\le\tfrac{\ell-1}{2}),
\tag{7}
\]
so, using symmetry,
\[
 \sum_{a=0}^{\ell-1}|\widehat g_a|\le\frac{\ell-1}{2}+\frac{\ell}{2}\Bigl(1+\log\frac{\ell-1}{2}\Bigr)
 =O(\ell\log\ell),
\tag{8}
\]
\[
 \sum_{a=0}^{\ell-1}|\widehat c_a|=\frac{\ell}{2}H_{(\ell-1)/2}
 \le\frac{\ell}{2}\Bigl(1+\log\frac{\ell-1}{2}\Bigr)
 =O(\ell\log\ell),
\tag{9}
\]
where \(H_n=\sum_{j=1}^nj^{-1}\). Centered coefficients have the same magnitudes as nonnegative ones for \(a\ne0\); centering removes the \(a=0\) term (\(\approx\ell/2\) mass) and all coefficients are purely imaginary.

### 2.2 Constant and linear phases

Write \(L(z)=L_0+\lambda^{\mathsf T}z\) (integer \(L_0\), integer vector \(\lambda\)). Then
\[
 e\!\left(\frac{aL(z)}{\ell}\right)
 =e\!\left(\frac{aL_0}{\ell}\right)\,e\!\left(\frac{a\lambda^{\mathsf T}z}{\ell}\right).
\tag{10}
\]
The first factor is a **constant phase**; the second is a **linear phase** in \(z\). Thus:

- \(a=0\) gives \(e(0)=1\): the ordinary unweighted count sum, multiplied by \(\widehat g_0=(\ell-1)/2\) (or absent under centered representatives, \(\widehat c_0=0\)).
- If \(L(z)\equiv c\) is constant, every shifted phase is the same constant \(e(ac/\ell)\); the Fourier sum collapses to the scalar \([c]_\ell\) times the single ordinary count sum (one can avoid evaluating \(\ell\) phases in this trivial case).
- If \(L\) varies affinely, only the **constant and linear coefficients of \(Q\)** change; the quadratic part, the positive-definite Gaussian \(G\), the lattice/interval data, and all periods are untouched.

---

## 3. Insertion into the ordinary count sums and CRT reconstruction

Substitute (3) into \(I_\ell^{(L)}\) and expand \(f\) in its existing period-\(\kappa\) Fourier series. With the same \(P,F_t\) as in `arithmetic.tex`,
\[
 I_\ell^{(L)}
 =\sum_{a=0}^{\ell-1}\widehat w_a\,
   \frac1\kappa\sum_{t=0}^{\kappa-1}F_t\,
   \sum_{z\in\mathbb Z^s}
     e\!\left(\frac{tP(z)}\kappa+\frac{aL(z)}{\ell}\right)
     \prod_\nu\mathbf 1_{I_\nu}(p_\nu(z))
     \prod_{i=1}^h a_{i,J_i(z)}\mathbf 1_{J_i(z)\le m_i}.
\tag{11}
\]
The inner \(z\)-sum for each pair \((t,a)\) is an **ordinary count sum** of exactly the form in `arithmetic.tex` / `windows.tex`: it has a rational quadratic phase \(Q(z)=tP(z)/\kappa+aL(z)/\ell\) with the same quadratic part as the unweighted term, the same Gaussian damping \(G=G_0+P_fV\), the same intervals and table congruences, the same dimension \(s\), and the same periods. In `windows.tex` Theorem `theorem:windows` allows arbitrary rational quadratic \(Q\) (and `arithmetic.tex` divides its frequencies into the existing window sums); the added linear coefficient has polynomial bit length because \(|a|<\ell\), \(|L_0|,\|\lambda\|\le\operatorname{poly}(n)\), and \(\ell\le D_*\) in the paper's schedule.

**No differentiated recurrence.** We never differentiate the Gaussian phase or a source term, and never introduce a new moment row. The only primitive used is the same ordinary count evaluator called at up to \(\ell\) constant/linear phase shifts. This is the precise sense in which the residue-table encoding is a "direct fallback using an already supported phase operation" (conditional on the actual Section 8 implementation accepting the extra rational linear term and outer coefficients).

**Local congruence and CRT.**
\[
 I_\ell^{(L)} = \sum_{z\in\text{supp}} [L(z)]_\ell\,W_\ell(z)
 \equiv \sum_{z\in\text{supp}} L(z)\,W_\ell(z)\pmod\ell ,
\tag{12}
\]
where \(W_\ell(z)=f_{P(z)\bmod\kappa}\prod_\nu\mathbf1_{I_\nu}\prod_i a_{i,J_i(z)}\mathbf1_{J_i(z)\le m_i}\). At the global level, the moment is another separated sum with a linear amplitude. In `arithmetic.tex`, before reduction modulo \(M_0=p^{e+1}\) and \(\widetilde f\), the sum is represented by an integer polynomial \(Z^{(L)}\) with
\[
 \deg Z^{(L)}\le D_Z,\qquad
 \|Z^{(L)}\|_1\le U_Z^{(L)}\le A_L\,U_Z ,
 \qquad
 U_Z=(2C+1)^sM_0^h(mM_0)^W .
\tag{13}
\]
Take odd auxiliary primes \(\ell_1,\ldots,\ell_r\) as in `arithmetic.tex` with product \(P_{\rm aux}>2U_Z^{(L)}\), and reduce each local weighted sum \(I_{\ell_j}^{(L)}\) modulo \(\ell_j\). Signed CRT reconstructs the integer coefficients of \(Z^{(L)}\) exactly; reducing modulo \(M_0\) and then modulo \(\widetilde f\) (and the late division by \(p^eD'\) of `lifting.tex`) gives the weighted node value in \(k\). Summing the ball gives
\[
 F=\sum_{\text{ball}}\Omega(v),\qquad
 G=\sum_{\text{ball}}L(x)\,\Omega(v)\pmod p,
\]
and, only if \(F\not\equiv0\pmod p\) and the represented-scalar interval width is \(<p\),
\[
 i_0\equiv G/F\pmod p
\tag{14}
\]
(with \(G\) the moment of \(L=C+\operatorname{val}\), or shift by the known center constant if one uses \(L=\operatorname{val}\)). **No inversion of \(F\) or of any multiplicity occurs at the auxiliary-prime stage**: every \(I_\ell^{(L)}\) is a polynomial expression in the tables and \(f\), and cancellation modulo \(\ell\) is harmless. If the original ball sum \(F\) vanishes modulo \(p\), the formula \(G/F\) is not invoked; fallback is specified in §6.

---

## 4. Exact toy diagnostics (`c11_affine_residue_moment_toy.py` / `_output.txt`)

All numbers below are in the deterministic saved output; runtime **1.26 s** and **2,153 exact assertions** passed. The script is stdlib-only and implements:
- minimal rank-one elliptic nets (`PrimeNet`/`omega_prime`) validating the C10-1 \(p=1009\) curve and the small \(p=3\) control curve;
- exact digit-ball DP and prefix-slice query count;
- exact cyclotomic arithmetic in \(\mathbb Z[\zeta_\ell]\) (vectors modulo \(1+X+\cdots+X^{\ell-1}\)) for the scaled DFT coefficients \(W_a=\ell\widehat w_a\);
- direct modular sums vs Fourier-shifted sums at all 29 auxiliary primes \(\ell\in\{5,7,11,\ldots,127\}\) (plus selected small primes up to 37 for all-residue checks and 10 primes for the 179-vector/table fixtures);
- CRT reconstruction with the minimal prime prefix exceeding \(2|G|\) and with all 29 primes;
- cost ledgers and deployed lower bounds.

### 4.1 Coefficient checks

For \(\ell\in\{3,5,7,11,13,17,19,23,29,31,37\}\), exact checks in \(\mathbb Z[\zeta_\ell]\) verify:
- \(W_0^g=\ell(\ell-1)/2\), \(W_0^c=0\);
- \(W_a^g(\zeta_\ell^{-a}-1)=\ell\) for every \(a\ne0\);
- \(W_a^c=\zeta_\ell^{-a((\ell-1)/2+1)}W_a^g\);
- pointwise reconstruction \(\sum_a\widehat w_a\zeta_\ell^{ar}=g(r)\) (and centered \(c(r)\)) for every residue \(r\), **390** pointwise checks total;
- the closed-form trigonometric expressions agree with the direct complex DFT to max error \(1.1\times10^{-13}\).

Mass table (floating display of exact magnitudes; upper bounds (8)–(9) checked for all 29 primes):

| \(\ell\) | phases nn | phases cent | \(\sum|\widehat g_a|\) | \(\sum|\widehat c_a|\) | \(\log_2\sum|\widehat g_a|\) | \(\lceil\log_2\text{mass}\rceil\) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5 | 4 | 4.7528 | 2.7528 | 2.249 | 3 |
| 13 | 13 | 12 | 17.1304 | 11.1304 | 4.099 | 5 |
| 37 | 37 | 36 | 62.0059 | 44.0059 | 5.954 | 6 |
| 101 | 101 | 100 | 202.4115 | 152.4115 | 7.661 | 8 |
| 127 | 127 | 126 | 263.9064 | 200.9064 | 8.044 | 9 |

### 4.2 Ball data reproduced from C10-1

\(E:y^2=x^3+x+1/\mathbb F_{1009}\), \(P=(0,1)\), order \(r=517\), chain \([0,1,4,517]\):
\[
 \Omega(517)=396,\qquad \Omega(1034)=935,\qquad
 \Omega(v)=0\text{ on sampled non-solutions}.
\]
Single-solution ball \(B=5,k=3,J=12,C=500,i_0=517,t_0=17\): representations \((2,-2,1)\) norm 9 and \((-3,-1,1)\) norm 11; \(m=2\), \(F=792\), integer \(G=2\cdot517\cdot396=409\,464\equiv819\pmod{1009}\), ratio \(819\cdot792^{-1}=517\pmod{1009}\). Prefix-ball extraction uses **12** queries (crude bound \(k(2\lfloor\sqrt J\rfloor+1)=21\)). Multiplicity-3 ball \(J=16\): 3 representations, \(F=179\), integer \(G=614\,196\), ratio \(517\). Two-solution ball \(B=5,k=4,J=16,C=625\): 3 reps of \(517\) (weight 396) and 1 rep of \(1034\) (weight 935); \(F=105\), integer \(G=1\,580\,986\), ratio \(316\notin\{517,1034\}\). No-solution center \(C=475,k=2,J=12\): \(F=G=0\).

Small-characteristic actual curve control: \(E:y^2=x^3+2x+1/\mathbb F_3\), \(P=(0,1)\), verified order \(r_3=7\) (odd, prime to 3), chain \([0,7]\), \(\Omega(7)=1\), non-solutions zero. Ball \(B=5,k=2,J=29\), center \(C=2\), \(t=5\): representations \((0,1)\) norm 1, \((5,0)\) norm 25, \((-5,2)\) norm 29, all giving scalar \(7\); \(m=3\), \(F=3\cdot1\equiv0\pmod3\), \(G=3\cdot7\cdot1\equiv0\pmod3\); sphere \(J=1\) has \(m=1\) and sum \(1\ne0\).

### 4.3 Direct vs Fourier-shifted at every auxiliary prime

For every fixture and every prime in `AUX_PRIMES`, both conventions (least-nonnegative and centered) satisfy exact equality in \(\mathbb Z[\zeta_\ell]\):
\[
 \sum_{\text{items}} \operatorname{rep}(L\bmod\ell)\,(W\bmod\ell)
 \;\equiv\;
 \sum_{a=0}^{\ell-1}\widehat w_a
 \sum_{\text{items}}(W\bmod\ell)\,e(aL/\ell)
 \pmod\ell,
\tag{15}
\]
and the unreduced-integer version has the same exact identity. In addition, a Zhang-style fixture uses \(\ell\in\{5,7,11,13,17,19,23,29,31,37\}\), primitive root \(\rho\), table \(f_j=[\rho^j]_\ell\) of length \(\ell-1\), a quadratic \(P(x)=x_0+2x_1^2-x_0x_1+3x_2\), a table weight \(a_{J(x)}=(J^2+3J+1)\bmod\ell\), and all 179 ball vectors; direct \(=\) Fourier at all 10 primes. A varied affine amplitude \(500+\operatorname{val}(x)\) on all 179 vectors passes 10/10 primes as well. All fixture-prime pairs (213 non-table + 10 table) pass.

Specific checks requested:
- **large constant**: \(L=10^6+500+\operatorname{val}(x)=1\,000\,517\); every prime matches; CRT recovers \(G=792\,409\,464\), ratio \(395\cdot792^{-1}=598\equiv1\,000\,517\pmod{1009}\);
- **negative scalar representative**: \(L=-(500+\operatorname{val}(x))=-517\); every prime matches and CRT recovers signed \(-409\,464\); ratio is \(-517\equiv492\pmod{1009}\), and negating recovers \(517\);
- **two representatives of the same scalar**: the two digit vectors of \(517\) give identical itemwise Fourier values at all primes; representative shifts \(L\mapsto L+k\ell\) (\(k=1,-2,3\)) give identical direct values; the centered and nonnegative conventions agree modulo \(\ell\);
- **vanishing multiplicity modulo \(p\)**: \(p=3,m=3\), local identity holds at all primes, CRT recovers integer moment \(21\), reduction mod 3 gives \(F=G=0\); no inversion;
- **multiple-solution ball**: local identity holds; CRT recovers \(G=1\,580\,986\); ratio \(316\) is not a solution; moment denominator \(F=105\ne0\) is invertible but the one-solution hypothesis fails;
- **zero/nonunit denominator controls**: no-solution ball all residues zero; \(p=3\) vanishing multiplicity; synthetic two-item cancellation \(396+613=1009\equiv0\pmod{1009}\) with integer moment \(838\,574\not\equiv0\pmod{1009}\)—the local identity and CRT still reconstruct \(G\), but division is forbidden and fallback is required;
- **CRT**: signed CRT recovers exactly every integer moment from the minimal prefix product \(>2|G|\) and from all 29 primes.

CRT numbers from the output:

| fixture | integer \(G\) | minimal primes | product | CRT | \(G\bmod p\) | \(F\bmod p\) | ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| single-517 | 409,464 | 6 (5..19) | 1,616,615 | 409,464 | 819 | 792 | 517 |
| large-const | 792,409,464 | 9 (5..31) | 33,426,748,355 | 792,409,464 | 395 | 792 | 598 |
| negative-517 | \(-409,464\) | 6 (5..19) | 1,616,615 | \(-409,464\) | 190 | 792 | 492 |
| mult-3 | 614,196 | 6 (5..19) | 1,616,615 | 614,196 | 724 | 179 | 517 |
| two-solutions | 1,580,986 | 7 (5..23) | 37,182,145 | 1,580,986 | 892 | 105 | 316 |
| p3-mult-3 | 21 | 3 (5,7,11) | 385 | 21 | 0 mod 3 | 0 mod 3 | NO-INV |
| cancelled-denom | 838,574 | 7 (5..23) | 37,182,145 | 838,574 | 95 | 0 | NO-INV |

---

## 5. Cost accounting

Let \(T_{\rm ball}\) be one unweighted ball query cost in the same evaluator, and let \(\ell_1,\ldots,\ell_r\) be the auxiliary primes used for one node/query.

### 5.1 Phases, coefficients, and frequency/table counts

- **Phases per auxiliary prime.** Expanding (11) requires, for each of the \(\ell-1\) existing \(f\)-frequencies \(t\), up to \(\ell\) amplitude frequencies \(a=0,\ldots,\ell-1\) (least-nonnegative), or \(\ell-1\) (centered; \(a=0\) drops). Nonnegative \(a=0\) is a scalar multiple \(\widehat g_0=(\ell-1)/2\) of the unweighted count sum already needed for \(F\); thus relative to a precomputed unweighted count it adds \(\ell-1\) new phase sums, exactly as centered does (centered has no \(a=0\) term). Seen as a full weighted moment query, the multiplier per prime is \(\ell\) (nonnegative) or \(\ell-1\) (centered).
- **Total relative overhead.** If per-prime baseline cost is proportional to \((\ell-1)\) \(f\)-frequencies (as in `arithmetic.tex`, which sums over \(t\bmod\kappa\)), the ratio of weighted-moment work to unweighted-ball work is
\[
 R_{\rm total}=\frac{\sum_j \ell_j(\ell_j-1)}{\sum_j(\ell_j-1)}
 \quad\text{(nonnegative/discrete total)},\qquad
 R_{\rm cent}=\frac{\sum_j(\ell_j-1)^2}{\sum_j(\ell_j-1)}
 \quad\text{(centered total or incremental nonnegative)}.
\tag{16}
\]
For uniform \(\ell\) these are \(\ell\) and \(\ell-1\). Conjugate pairing \(a\leftrightarrow\ell-a\) (and \(t\leftrightarrow\kappa-t\) already used in the reference) reduces both numerator and denominator by about \(1/2\), leaving the ratio unchanged. Using only positive amplitude frequencies adds no new frequency family beyond the outer \(a\)-sum; if one instead materializes the amplitude as an extra congruence table \(L(z)\bmod\ell\), one adds a table (length \(\ell\), cleared entry \(j\)) and a period \(L'_*=8(h+1)\ell\), multiplying \(N_f\) by \(\Theta(h\ell)\), the same \(\ell\)-scale cost with one extra stored table.
- **Construction of the amplitude transform.** The closed forms (4)–(5) compute all \(\ell\) coefficients in \(O(\ell)\) ring/trig operations; direct table DFT costs \(O(\ell^2)\), FFT \(O(\ell\log\ell)\). They depend only on \(\ell\) and the representative convention, so they are computed **once per auxiliary prime** and shared across all nodes/queries (amortized; the paper's `arithmetic.tex` already charges the \(f\)-transform similarly). The \(a=0\) coefficient is explicit.
- **Absolute coefficient mass and precision.** The baseline \(f\)-expansion's total absolute outer weight is at most \(\ell^2\) (paper: \(\le\ell^2/2\) from \(\sum|\widehat f|\le\ell(\ell-1)/2\); `arithmetic.tex` uses \(\ell^2\)). The amplitude layer multiplies the outer absolute weight by
\[
 M_\ell=\sum_{a=0}^{\ell-1}|\widehat w_a|=O(\ell\log\ell)
\]
(equations (8)–(9)), and the local integer bound by \(\ell\) (since \(0\le[L]_\ell\le\ell\) or \(|c|\le\ell/2\)). Therefore:
  - each inner shifted sum needs roughly \(\lceil\log_2 M_\ell\rceil=\log_2\ell+O(\log\log\ell)\) extra fractional bits to keep the same absolute error (e.g. \(9\) bits at \(\ell=127\), \(\approx10\) at \(\ell\approx200\), \(\approx17\) at \(\ell\approx65537\) if that small);
  - local accumulator/integer width grows by \(\log_2\ell\) bits;
  - outer coefficient \(\widehat w_a\) approximation (analogous to the paper's \(f\)-transform precision line in `arithmetic.tex`) is charged \(O(\log\ell)\) bits and \(O(\ell)\) coefficients.
- **CRT height.** The weighted polynomial bound (13) gains at most \(\log_2 A_L\) bits; hence the required product and number of auxiliary primes grow by at most \(\lceil\log_2 A_L/\log_2\ell\rceil\) primes (for the scalar moment \(A_L\lesssim p\), this is \(\lesssim b/\log_2\ell\) extra primes—at most one if \(\ell>2^b\), but at small \(\ell\) several). Per-prime local summands only grow by factor \(\ell\), independent of \(A_L\).
- **Window/Gaussian work.** No new dimension, lattice, constraint, table length (if outer loop), or damping parameter is introduced; per shifted phase the window/Gaussian routine is the same class as the baseline, with one extra rational linear coefficient in \(Q\). All block/per-frequency costs from `cost.tex` (e.g. \(D_*Y^4\) interval sums per node) acquire the factor \(\ell\) per auxiliary prime in the worst case.

### 5.2 Comparison with prefix recovery, per-digit moments, and C10-5 recurrence

1. **Against \(O(kB)\) prefix-ball recovery.** At 256-bit parameters (\(n_{\rm paper}=259\)): \(B=65537\), \(R=\lfloor\sqrt{J_*}\rfloor=135\,105\), \(k_0\le16\), so the prefix-ball bound is
\[
 Q_{\rm pref}=k_0(2R+1)\le16\cdot270\,211=4\,323\,376\approx2^{22.04}\approx66B
\]
(\(2R+1\approx4B\); the exact expression is \(O(kB\sqrt a)\) since \(R\approx(\sqrt a/2)B\), with \(\sqrt a\approx4.12\) and \(k\le16\)). Original radius scan at one center is \(J_*+1=18\,253\,611\,009\approx2^{34.09}\). In the toy, actual prefix extraction is 12 ball queries (crude bound 21).
   The Fourier moment query costs \(R_{\rm total}\cdot T_{\rm ball}\) (plus constant-factor precision/CRT overhead), so it beats prefix extraction in query units only if \(R_{\rm total}<Q_{\rm pref}\), i.e. average auxiliary prime \(\lesssim!\ Q_{\rm pref}\sim2^{22}\) at deployed parameters (for the toy, \(R_{\rm total}\) must be below 12 actual/21 crude).
   Toy results:

   | fixture | min primes | \(R_{\rm total}\) | \(R_{\rm cent}\) | vs actual 12 | vs crude 21 |
   |---|---:|---:|---:|---|---|
   | single-517 | 6 | 14.273 | 13.273 | EXCEEDS | WIN |
   | large-const | 9 | 21.849 | 20.849 | EXCEEDS | EXCEEDS |
   | negative-517 | 6 | 14.273 | 13.273 | EXCEEDS | WIN |
   | mult-3 | 6 | 14.273 | 13.273 | EXCEEDS | WIN |
   | two-solutions | 7 | 16.455 | 15.455 | EXCEEDS | WIN |
   | p3-mult-3 | 3 | 8.600 | 7.600 | WIN | WIN |
   | cancelled-denom | 7 | 16.455 | 15.455 | EXCEEDS | WIN |

   Thus even at toy scale all \(p=1009\) ball fixtures (which need 6–9 primes just to reconstruct the integer moment) exceed the actual 12-query prefix extraction; only the tiny \(p=3\) fixture stays below. Threshold-sized primes \(\ell\sim100\) give \(R_{\rm total}\gtrsim100\gg12/21\). This is a finite-size warning, not an asymptotic one.
2. **Against separate per-digit moments.** One affine amplitude costs \(\ell-1\) new phases per prime (times one moment). Computing \(k\) separate digit moments \(x_j\) (each bounded by \(B/2\)) costs \(k(\ell-1)\) new phases per prime—a factor \(k\sim16\) more phase work (and if done with residue amplitudes, \(k\) amplitude transforms/tables). The only saving is in the CRT height: \(\log_2 A_L\) drops from \(\sim b\) (\(\le256\) bits) to \(\log_2(B/2)\approx15\) bits, a \(\approx240\)-bit CRT-product saving per moment, which is much smaller than the factor-\(k\) phase overhead (and at \(\ell\) large, 240 bits is at most one extra auxiliary prime). One affine moment dominates separate per-digit moments unless phases are free and CRT height is the only bottleneck. Reconstructing \(i_0\) from one moment \(G/F\) also avoids digit-by-digit combination.
3. **Against the alternative C10-5 continuous augmented recurrence.** `CODEX10_MOMENT_AUDIT.md` §4.1 sketches a scalar weighted-moment row \(J_j(F)=\int_{[0,1]^{s'}}\ell(x)p_F^j/j!\,dx\) carried alongside the unweighted row \(I_j\): it costs \(O(1)\) extra scalar rows per face/order, the same \(3^{s'}\) face traversal, denominators \(\ell+1+2j\) (same magnitude), final denominator \(U=\operatorname{lcm}(1,\ldots,2N+2)\) instead of \(\operatorname{lcm}(1,\ldots,2N+1)\) (ratio at most 2, \(+1\) modulus bit), and error bounds gaining only \(n\) bits. It has **no \(\ell\)-phase multiplier and no amplitude Fourier layer**. However, it belongs to the continuous Hexagon Gaussian face recurrence, has no code/Lean/formal error-denominator proof yet (C10-5F was queued, no `C10_WEIGHTED_MOMENT_PROTOTYPE.md` in the workspace), and does not directly exist in Zhang's EC theta/Section 8 evaluator. For Zhang's EC arithmetic, the residue-table Fourier method is an exact modular fallback using ordinary count sums, but pays the \(\ell\) factor; the augmented recurrence would be the cheaper structural route if it were implemented/proved in the relevant evaluator.
4. **Asymptotic absorption in \(D_*\).** The paper chooses auxiliary primes above \(D_Z+\sum\deg V_j+2\), with both \(D_Z\) and the bit length of \(U_Z\) at most \(D_*\); by Bertrand, the auxiliary primes needed can be taken \(\le O(D_*)\) (consecutive primes up to \(O(\log_2 U_Z)\le O(D_*)\) after the threshold; if the threshold itself is large, one prime \(\le2D_*\) may suffice). Hence \(\ell\le O(D_*)\) and the extra phase multiplier \(\ell\) per prime changes \(D_*\) into \(D_*^{O(1)}\); its \(\log_2\) is still \(o(X_n)\), so the leading \(\sqrt{12}\)-exponent is unchanged. This is the "retain the evaluator theorem if the overhead stays in \(D_*\)" branch. It does **not** say the finite constant is favorable.
5. **Finite 256-bit lower bound that triggers the stopping rule.** Using the paper's own \(U_Z\) formula for the ordinary prime field \(m=1\):
\[
 U_Z=(2C+1)^sM_0^hM_0^W,\qquad
 C\ge R=135\,105,\qquad
 J_0=C^2+1,\qquad
 W\ge3J_0\quad(r_0\ge1),\qquad
 s\ge1,\ h\ge0,\ M_0\ge p>2^{255}.
\]
Then
\[
 J_0\ge R^2+1=18\,253\,361\,026,\quad
 W\ge54\,760\,083\,078,
\]
\[
 \log_2(2U_Z)\ge1+\log_2(2R+1)+W\cdot255
 =1.396382\times10^{13}\ \text{bits}.
\]
A product of distinct primes all \(\le X\) is at most \(X^X\), so it carries at most \(X\log_2X\) bits. If \(X\le B/44\) with \(B=\log_2(2U_Z)\), then since \(X<2^{39}\), \(\log_2X<39<44\), so \(X\log_2X<B\): contradiction. Therefore any admissible auxiliary-prime schedule contains a prime
\[
 \ell>B/44=3.174\times10^{11},
\]
elementary lower bound; an ascending-prime schedule reaching product \(2^B\) has scale \(X\sim B\ln2=9.679\times10^{12}\) and weighted phase ratio \(\sim2X/3\). Compare:
\[
 Q_{\rm pref}=4.323\times10^6,\qquad J_*+1=1.825\times10^{10}.
\]
\(X_{\rm elem}/Q_{\rm pref}=7.34\times10^4\) and \(X_{\rm elem}/(J_*+1)=17.39\). Under the paper's own worst-case height, the phase overhead exceeds both the prefix schedule and the radius scan, so the **stopping rule fires for a finite improvement**. Caveat: \(U_Z\) is a proof upper bound; a real implementation with a much smaller actual polynomial height (or a special prime-field/constant-amplitude shortcut yielding average \(\ell\lesssim Q_{\rm pref}\), e.g. \(\le4.3\times10^6\)) could still see a finite win, but that is not established by the paper's bounds and is not measured here.

---

## 6. Stopping rule, fallback, and status separation

### 6.1 Stopping rule

- **Finite improvement:** stop the Fourier moment encoding as a finite extraction-speedup if measured or rigorously bounded phase overhead \(R_{\rm total}\) exceeds the alternative prefix schedule \(Q_{\rm pref}\) (or sphere/radius schedule). Under the paper's worst-case \(U_Z\) bound at 256 bits this happens: auxiliary primes \(>3.17\times10^{11}\) (or \(\sim10^{13}\) ascending) vs prefix \(4.32\times10^6\); already in the toy, all \(p=1009\) fixtures have \(R_{\rm total}\ge14.3>12\) actual prefix queries (only the large-constant fixture exceeds the crude 21 bound).
- **Asymptotic evaluator theorem:** if only leading \(D_*\)-absorption is asserted, the \(\ell\le O(D_*)\) factor changes \(D_*\) to \(D_*^{O(1)}\) and preserves the \(\sqrt{12}\) leading constant conditionally on the exact evaluator. No practical-ECDLP, \(O(n^{1/3})\), or leading-constant reduction is claimed.
- **Cheaper alternatives to test first:** C10-5 continuous augmented recurrence (O(1) rows, no \(\ell\) factor; unimplemented/unproved) or simply prefix-ball extraction (already implemented, no weighted evaluator).

### 6.2 Fallback when the moment denominator vanishes or is unusable

No inverse of the moment denominator is ever assumed when the original sum vanishes. Cases:

1. **\(F\equiv0\pmod p\) in the log phase (and \(p\nmid m_{\max}\)).** Then the ball contains no solution integer (since a solution would give \(F=m\Omega(i_0)\ne0\)); reject the center. No division; proceed to next center.
2. **\(p\mid m\) (small characteristic; e.g., actual \(\mathbb F_3\) toy \(m=3\)).** Then \(F=3\Omega=0\) even though a solution lies in the ball. Moment extraction fails; fallback to exact-sphere isolation or prefix-ball slices (sphere \(J=1\) has \(m=1\) and sum \(1\ne0\)). Condition \(p>m_{\max}\) avoids this in large characteristic; the toy verifies the failure and the fallback witness.
3. **Multiple-solution ball or cancellation.** A ball can contain several solution integers (order phase high-\(k_0\)/large-\(A\) balls; toy \(C=625\) has \(r\) and \(2r\)): \(F\) may be nonzero but \(G/F\) is a weight-weighted average (toy 316) and not a solution; if weights cancel, \(F=0\) while \(G\ne0\) (synthetic \(396+613=1009\)). Use prefix-ball extraction (choose a nonzero slice; slice sums add to the parent, so at least one slice is nonzero, and on that path the moment denominator is nonzero mod \(p\) when \(p>m_{\max}\)), or exact-sphere reconstruction and the least-witness rule for order recovery. Do not invert \(F=0\) and do not infer nonmembership from \(F=0\) when multiple solutions are possible.
4. **Nonunit in the lifted ring.** In \(R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f)\), a scalar divisible by \(p\) is a nonunit even if nonzero modulo \(M_0\). The valid quotient is taken only after late division in \(k=\mathbb F_{p^m}\); if its residue is zero in \(k\), do not invert—use cases 1–3. In a prime field every nonzero \(F\in k\) is a unit; in small characteristic the zero residue occurs.
5. **Ambiguous moment residue.** If the interval width containing \(i_0\) is \(\ge p\) (e.g., extension field with small \(p\)), \(G/F\) determines only \(i_0\bmod p\); fallback to prefix-ball extraction or supply extra digit/modulus information. In the toy \(p=1009\), the width \(<p\), so \(517\) is uniquely recovered.
6. **If \(F\ne0\) and one-solution isolation plus width-\(<p\) hold**, use \(G/F\) after CRT/reduction; no denominator inversion appears anywhere in the auxiliary-prime local computation.

### 6.3 Exact modular identity vs actual evaluator integration

| Claim | Status |
|---|---|
| Finite Fourier expansion (2)–(5) of \([L]_\ell\) in \(\mathbb Z[\zeta_\ell]\) | **Proved and exact-checked** (390 all-residue checks + trig cross-checks) |
| Insertion yields at most \(\ell\) ordinary count phase shifts; phase remains rational quadratic; no differentiated recurrence | **Proved algebraically**; checked on toy fixtures and Zhang-style residue table |
| Local congruence mod \(\ell\) and CRT reconstruction of integer moment from residues | **Proved and exact-checked** (CRT table; signed negative and zero controls) |
| Toy controls: large constant, negative representative, two reps, vanishing multiplicity \(p=3\), multiple-solution ball, zero/nonunit denominator, 179-vector and Zhang table fixtures | **Passed** (2,153 assertions, 1.26 s saved) |
| Actual Section 5–8 numerical/CRT evaluator accepts the added complex \(\widehat w_a\), linear phase shift, precision increase and extra auxiliary primes with claimed cost | **Unproved / unimplemented**; structural compatibility only (`Q` may be rational quadratic in `windows.tex`, `f`-transform precision pattern exists in `arithmetic.tex`), no weighted evaluator code/Lean/formal error bound |
| Every auxiliary prime \(\ell\le O(D_*)\); overhead stays \(D_*^{O(1)}\) preserving leading \(\sqrt{12}\) conditionally | **Asymptotically yes** (conditional evaluator theorem retained) |
| Finite extraction improvement over prefix schedule at 256-bit under paper \(U_Z\) height | **Stopping rule triggers**: auxiliary prime lower bound \(>3.17\times10^{11}\) vs \(Q_{\rm pref}=4.32\times10^6\) and radius \(1.83\times10^{10}\); toy p=1009 also exceeds actual 12-query prefix |
| More efficient alternative | C10-5 continuous augmented recurrence \(O(1)\) rows, no \(\ell\) factor, but unimplemented/unproved |
| Leading constant \(\sqrt{12}\), no \(O(n^{1/3})\)/practical ECDLP claim | **Unchanged / not claimed** |

---

## 7. Files delivered

- `C11_AFFINE_RESIDUE_MOMENT_OPTION.md` — this report.
- `c11_affine_residue_moment_toy.py` — deterministic stdlib-only exact toy (saved run 1.26 s; output deterministic except runtime).
- `c11_affine_residue_moment_output.txt` — saved output with all 2,153 assertion count, CRT table, cost ledger, and deployed bounds.

No existing file was modified.
