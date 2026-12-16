# C11-22 — Hankel / displacement structure survival in the Hexagon finite-field DLP evaluator

**Scope.** Exact downstream survival test for the Hankel digit-phase matrix
identified in C10-E10 (`C10_FINITE_STRUCTURE_OPTION.md`, Part I).  Sources used:
Hexagon v2.4 `reduction.tex`, `lattice.tex`, `fourier.tex`, `windows.tex`,
`integration.tex`, `reconstruction.tex`, `cost.tex` (and `search.tex` for the
digits), plus the reference experiments in
`kzoacn-binary-v1.3/experiments/dlog/` (`theta_lattice.py`,
`gaussian_boxes.py`, `modular_faces.py`, `audit_continuous.py`,
`digit_arithmetic.py`, `extension.py`).

**Deliverables.**
- `C11_HANKEL_DISPLACEMENT_OPTION.md`
- `c11_hankel_displacement_toy.py`
- `c11_hankel_displacement_output.txt`

**Environment.** Deterministic Python 3.13 stdlib only (exact `Fraction`
arithmetic, fixed seeds).  Saved runtime **0.146 s**; all numbers below are
from `c11_hankel_displacement_output.txt`.  No existing workspace file was
modified.

**Bottom line.** The Hankel phase matrix survives S0 (integer log matrix) and
S1 (frequency scaling/reduction mod 1) with displacement rank 0 or 2 for every
tested field, digit count, and frequency.  It is destroyed at the very next
stage: the nonuniform Gaussian window widths and the assembly of the lattice
basis \(F_0\) in `lattice.tex` eq. (eq:theta).  For nonuniform widths the
\(A\)-carrying off-diagonal block \(-A S_y\) already has full displacement
rank \(d\), and even with artificially uniform widths the full \(2d\times2d\)
basis and its Gram matrix have displacement rank \(\Theta(d)\).  Every later
stage (LLL/HKZ, split, dualisation, projection, cross coupling, integration
quadratic \(q_0\), face restrictions, moment edge matrices, reconstruction
multiplier/multiplication matrix) has dense ordinary rank and displacement
rank growing linearly with dimension, with growing rational heights.  No
materially contributing stage retains a structured fast Hankel matvec; the
stopping rule triggers at \(F_0\).  Only preprocessing/storage deduplication
of the \(2d-1\) base parameters survives.  There is **no** \(O(n^{1/3})\),
ECDLP, or leading-exponent claim.

---

## 1. Formalisation and Hexagon source map

For a matrix \(A\in\mathbb Q^{m\times n}\) (or over a field) with lower shift
\(Z_m\) (`(Z_m)_{i,j}=1` iff \(i=j+1\)):

\[
\Delta(A)=Z_m A-A Z_n^{\mathsf T},\qquad
\Delta^{\uparrow}(A)=Z_m^{\mathsf T}A-A Z_n .
\tag{1.1}
\]

For a Hankel matrix \(A_{ij}=u_{i+j}\), only the first row and first column
of \(\Delta(A)\) are nonzero, so \(\operatorname{rank}\Delta(A)\le 2\).
The upper-shift control is also recorded.  We report exact ordinary rank
\(r(A)\) over \(\mathbb Q\), exact displacement ranks
\(\operatorname{rank}\Delta(A)\) and \(\operatorname{rank}\Delta^{\uparrow}(A)\),
Hankel-equation failures \(A_{i+1,j}=A_{i,j+1}\), and coefficient growth:
max numerator/denominator bits (`bits`), LCM-of-denominators bits
(`lcmDenBits`), and total dense entry bits (`denseBits`).  For integration
matrices over \(\mathbb Q(i)\) ranks are over \(\mathbb Q(i)\).

| Stage | Hexagon source | Matrix object and transformation | Effect on Hankel / displacement structure |
| --- | --- | --- | --- |
| S0 | `search.tex` (eq:bases), `fourier.tex` lines 3–12 | \(\alpha_{ij}=u_{i+j}\), \(u_k=\log_w U_k(t_r)\), \(0\le i,j<d\), \(U_k=[\widehat g^{B^k}]_R\), \(\kappa=r-1\) | Exact Hankel, rank-2 displacement, full dense rank generically |
| S1 | `fourier.tex` lines 47–48 | Frequency \(t\): \(A^{(t)}_{ij}=[t\alpha_{ij}]_\kappa/\kappa\), \(v^{(t)}_i=[t\beta_i]_\kappa/\kappa\); digit-phase \(P(x,y)=x^{\mathsf T}Ay+v^{\mathsf T}y\) | Entrywise map on the single sequence \(u_k\): still exact Hankel, displacement rank 0 or 2 for every \(t\) |
| S2a | `search.tex` prefix boxes, `windows.tex` centres | Digit-box shifts \(x=x_0+u,\ y=y_0+v\), centres \(a,b'\), lattice coset shift \(c\) and frequency \(\xi\) | Matrix \(A\) unchanged; only linear/constant phase terms change |
| S2b | `windows.tex` eqs (scales), (correction); `lattice.tex` eqs (gaussianbox), (theta) | Independent widths \(s_{x,i},s_{y,j}\) collected in \(S_x,S_y\); Poisson in \(y\) gives \(F_0=\begin{pmatrix}S_x^{-1}&0\\-S_yA^{\mathsf T}&S_y\end{pmatrix}\) (column convention); reference row convention \(F_0^{\rm row}=\begin{pmatrix}S_x^{-1}&-AS_y\\0&S_y\end{pmatrix}\) | **First loss.** Off-block \(-AS_y\) is non-Hankel for nonuniform \(S_y\) (full displacement rank \(d\)); full \(F_0\) has \(\Theta(d)\) displacement rank even for uniform widths |
| S3 | `reduction.tex`; `theta_lattice.py` `orthogonalize` | Gram \(G=F_0F_0^{\mathsf T}\) (row convention) \(=\begin{pmatrix}S_x^{-2}+AS_y^2A^{\mathsf T}&-AS_y^2\\-S_y^2A^{\mathsf T}&S_y^2\end{pmatrix}\) | Dense, symmetric, full ordinary rank; full/linear displacement rank \(\Theta(d)\); rational heights grow |
| S4 | `reduction.tex` Proposition `prop:hkz`, `lattice.tex` Lemma `lem:split`; `theta_lattice.py` `_lll`, `hkz`, `split_lattice` | Integral unimodular basis change \(E\) (\(B=EF_0\)), HKZ recursive suffix projections, primal/dual prefix alternation | \(E\), reduced basis \(B\), top-right block: dense rational/integer objects; displacement rank grows linearly; no \(2d-1\) parameterisation |
| S5 | `lattice.tex` eqs (partial), (lengths), Lemma `lem:split`; `reduction.tex` lines 190–203; `theta_lattice.py` `reverse_dual`, `geometry`, `transformed_points` | Split \(0\le k\le D\) (\(D=2d\)); prefix \(C\), reversed dual \(C^\vee J=C(C^{\mathsf T}C)^{-1}J\), projected suffix \(P^\perp S\); enumeration cross \(z_{\rm dual}^{\mathsf T}C_{\rm cross}z_{\rm suffix}\) with \(C_{\rm cross}=\langle C^\vee J,S\rangle\) | Prefix inverse Gram, dual, projection, cross and symmetric coupling Hessian all dense/linear displacement rank; cross block can be scalene or Hankel-scrambled depending on split, but full coupling Hessian is dense |
| S6 | `windows.tex` cells; `integration.tex` eqs (integral), (phase), Lemma `lem:moments`, eqs (face1), (face2); `audit_continuous.py` `polynomial`, `modular_faces.py` | Rectangle parameterisation \(x\mapsto\) affine; quadratic \(q_0(x)=-\|X_0-P^\perp\alpha_0\|^2-\|Y_0+P\beta_0\|^2-\sum_{\rm fine}(t_i+u_i)^2/3+2i\delta\phi\); face restrictions of the cube; moment recurrence \((l+2j)I_j=\mathbf1^{\mathsf T}I_{j,+}+z^{\mathsf T}(I_{j,+}-I_{j,-})+(2c-z^{\mathsf T}b)I_{j-1}\) | Quadratic real/imag homogeneous blocks and every face restriction have linearly growing displacement rank; moment edge transfer matrices are dense lower-triangular with displacement rank equal to matrix size; translations affect only linear/constant row/col 0 |
| S7 | `reduction.tex` lines 190–203; `fourier.tex` eq (inverse); `reconstruction.tex` eqs (multlattice), (growth), (center), (scalar), (answer) | Inverse transforms \(E^{-1}, J(E^{-1})^{\mathsf T}\); Fourier scalar inversion \(\kappa^{-1}\sum_t F_tS_t\); reconstruction lattice \(W,WY,\dots,WY^{m-2},C_W\), LLL multiplier \(U_W\), multiplication operator mod \(F_\nu\), explicit CRT accumulation | Inverse transforms dense; DFT has full \(Z\)-displacement rank (and is never applied as a dense matvec); multiplication-by-\(U_W\) has full rank/displacement rank \(m\); all are polynomial bookkeeping outside dominant work |

### 1.1 Exact shift convention and controls

The toy uses \(Z\) with ones on the first subdiagonal.  For a rectangular
\(m\times n\) matrix, \((\Delta(A))_{ij}=A_{i-1,j}-A_{i,j-1}\) (out-of-range
terms zero), so a Hankel matrix has nonzeros only in row 0 and column 0.
Controls at each size:

| Control | Size | Ordinary rank | dispL | dispU | Hankel failures | max bits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| exact random Hankel | 3×3 | 3 | 2 | 2 | 0/4 | 20 |
| random dense | 3×3 | 3 | 3 | 3 | 4/4 | 20 |
| exact random Hankel | 6×6 | 6 | 2 | 2 | 0/25 | 20 |
| random dense | 6×6 | 6 | 6 | 6 | 25/25 | 20 |

The exact Hankel controls confirm that displacement rank 2 coexists with full
dense rank \(n\); random dense controls confirm full displacement rank \(n\).

---

## 2. Genuine small Hexagon instances and all-frequency scan

Fields and relations (same as C10): \(\mathbb F_7\) (\(p=7,m=1,F=Y\)),
\(\mathbb F_{16}\) (\(p=2,m=4,F=Y^4-Y-1\)),
\(\mathbb F_{25}\) (\(p=5,m=2,F=Y^2-3\)); Teichmüller lift
\(\widehat u=V^q\) in \(R=(\mathbb Z/q\mathbb Z)[Y]/(F)\), auxiliary prime
\(r\ne p\), root \(t_r\) of \(F\) mod \(r\), primitive root \(w\), and
\(\alpha_{ij}=u_{i+j}=\log_w(U_{i+j}(t_r))\).

| Field, \(d\) | \(B\) | aux \(r\), \(t_r\), \(w\) | \(\kappa\) | \(u_k\) logs | all-frequency dense-rank hist | all-frequency dispL hist | dispU hist | Hankel failures |
| --- | ---: | --- | ---: | --- | --- | --- | --- | ---: |
| F7, d=2 | 4 | 5, 0, 2 | 4 | [3,2,2] | {0:1, 1:1, 2:2} | {0:1, 2:3} | {0:2, 2:2} | 0 |
| F7, d=3 | 2 | 5, 0, 2 | 4 | [3,1,2,1,2] | {0:1, 3:3} | {0:1, 2:3} | {0:1, 2:3} | 0 |
| F16, d=2 | 4 | 7, 3, 3 | 6 | [4,2,4] | {0:2, 2:4} | {0:2, 2:4} | {0:2, 2:4} | 0 |
| F16, d=3 | 4 | 7, 3, 3 | 6 | [4,2,4,2,4] | {0:2, 2:4} | {0:2, 2:4} | {0:2, 2:4} | 0 |
| F25, d=2 | 8 | 11, 5, 2 | 10 | [6,2,1] | {0:1, 1:1, 2:8} | {0:2, 2:8} | {0:1, 2:9} | 0 |
| F25, d=3 | 4 | 11, 5, 2 | 10 | [6,4,1,1,1] | {0:1, 3:9} | {0:2, 2:8} | {0:1, 2:9} | 0 |

Frequencies \(t=0,\dots,\kappa-1\) scan \(A^{(t)}=[t\alpha]_\kappa/\kappa\).
`t=0` gives the zero matrix; some nonzero frequencies can have accidental
rank drop or even displacement rank 0 (e.g. \(t=5\) in F25), but **never exceed
2** and never violate a Hankel equation.  F16 has genuine power collisions
(\(B=4\), \(B^2\equiv1\pmod{15}\)); its \(d=3\) dense rank drops to 2 while
displacement rank remains 2.

Main detailed pipeline instance: **F25, \(d=3\), \(B=4\), \(g=(1,1)\),
\(h=(0,2)\), \(r=11\), \(t_r=5\), \(\kappa=10\)**:

\[
\alpha=\begin{pmatrix}6&4&1\\4&1&1\\1&1&1\end{pmatrix},\qquad
A^{(1)}=\begin{pmatrix}3/5&2/5&1/10\\2/5&1/10&1/10\\1/10&1/10&1/10\end{pmatrix},
\]
\[
\beta=(8,1,0),\quad v^{(1)}=(4/5,1/10,0),\quad
s_x=s_y=(1,\;1/2,\;1/4).
\]

The reference row-convention lattice basis is

\[
F_0=\begin{pmatrix}
1&0&0&-3/5&-1/5&-1/40\\
0&2&0&-2/5&-1/20&-1/40\\
0&0&4&-1/10&-1/20&-1/40\\
0&0&0&1&0&0\\
0&0&0&0&1/2&0\\
0&0&0&0&0&1/4
\end{pmatrix},
\]

and the Gram matrix is

\[
G=F_0F_0^{\mathsf T}=\frac1{1600}
\begin{pmatrix}
2241&401&113&-960&-160&-10\\
401&6661&69&-640&-40&-10\\
113&69&25621&-160&-40&-10\\
-960&-640&-160&1600&0&0\\
-160&-40&-40&0&400&0\\
-10&-10&-10&0&0&100
\end{pmatrix}.
\]

---

## 3. Exact stage rank / displacement table (F25, d=3)

All entries exact over \(\mathbb Q\).  `bits` is max entry numerator/denominator
bit length; `lcmDen` is bit length of the LCM of denominators; `denseBits` is
the sum of entry bit lengths.

| Stage / object | dim | rank | dispL | dispU | Hankel fail | bits | lcmDen | denseBits |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| S0 \(\alpha\) (integer log matrix) | 3×3 | 3 | 2 | 2 | 0/4 | 3 | 1 | 15 |
| S1 \(A^{(1)}\) rational Hankel | 3×3 | 3 | 2 | 2 | 0/4 | 4 | 4 | 33 |
| S2 off-block \(-AS_y\), **nonuniform** widths | 3×3 | 3 | **3** | 3 | 4/4 | 6 | 6 | 41 |
| S2 off-block \(-AS_y\), uniform-width control | 3×3 | 3 | 2 | 2 | 0/4 | 4 | 4 | 33 |
| S2 full \(F_0\), **nonuniform** | 6×6 | 6 | **6** | 6 | 15/25 | 6 | 6 | 74 |
| S2 full \(F_0\), uniform-width control | 6×6 | 6 | **6** | 6 | 11/25 | 4 | 4 | 60 |
| S3 Gram \(G=F_0F_0^{\mathsf T}\), nonuniform | 6×6 | 6 | **6** | 6 | 20/25 | 15 | 11 | 221 |
| S3 Gram, uniform control | 6×6 | 6 | 6 | 6 | 12/25 | 8 | 7 | 136 |
| S4 LLL transform \(E\) (unimodular) | 6×6 | 6 | 3 | 4 | 7/25 | 1 | 1 | 36 |
| S4 LLL-reduced basis \(B=EF_0\) | 6×6 | 6 | 5 | 6 | 14/25 | 6 | 6 | 74 |
| S4 reduced top-right block | 3×3 | 3 | 2 | 2 | 2/4 | 3 | 3 | 12 |
| S5 split/HKZ basis (`k=2`) | 6×6 | 6 | 5 | 6 | 14/25 | 6 | 6 | 74 |
| S5 actual reversed-dual prefix (`k=2`) | 2×6 | 2 | 2 | 2 | 1/5 | 3 | 1 | 15 |
| S5 actual projected suffix (`4` rows) | 4×6 | 4 | 4 | 4 | 9/15 | 4 | 4 | 34 |
| S5 actual cross \(C=\langle{\rm dual},{\rm suffix}\rangle\) | 2×4 | 2 | 2 | 2 | 1/3 | 4 | 4 | 25 |
| S5 prefix Gram inverse \(G_C^{-1}\) (`k=3`) | 3×3 | 3 | 2 | 2 | 2/4 | 5 | 1 | 15 |
| S5 reversed-dual prefix (`k=3`) | 3×6 | 3 | 2 | 3 | 3/10 | 3 | 1 | 21 |
| S5 projected suffix (`k=3`) | 3×6 | 3 | 3 | 2 | 3/10 | 3 | 1 | 21 |
| S5 explicit cross \(C=\langle{\rm dual},{\rm suffix}\rangle\) | 3×3 | 3 | 2 | 2 | 0/4 | 4 | 4 | 33 |
| S5 symmetric coupling Hessian \(H_{\rm phase}\) | 6×6 | 6 | 4 | 4 | 8/25 | 5 | 5 | 96 |
| S5 inverse transform \(E^{-1}\) | 6×6 | 6 | 4 | 3 | 6/25 | 1 | 1 | 36 |
| S5 dual-round \(J(E^{-1})^{\mathsf T}\) | 6×6 | 6 | 4 | 4 | 5/25 | 1 | 1 | 36 |

Key observations:

1. **S0/S1 are the only genuinely Hankel stages.**  Ordinary rank can be full
   while displacement rank is 2.
2. **Translation tests pass exactly.**  Shifting a digit box by
   \(\ell_o=(1,2,1)\), \(h_i=(2,1,3)\) changes only the linear and constant
   phase: 64/64 exact comparisons.  Window-center translation changes only
   row/column 0 of the integration homogeneous matrices; the free-free
   quadratic block is unchanged.
3. **Nonuniform windows destroy the A-carrying block immediately.**
   \(-AS_y\) has Hankel failures 4/4 and displacement rank 3/3 already at
   \(d=3\).  Uniform widths keep that single block at displacement rank 2, but
   the full basis \(F_0\) still has displacement rank 6/6 because the diagonal
   width blocks are not Hankel under the \(Z\)-shift.
4. **Gram and reduction are dense.**  Gram heights jump from max 6 bits /
   LCM 6 bits to 15 / 11 bits, dense bits 74 → 221.  Exact LLL on \(F_0\)
   records 13 events (12 swaps, 1 nonzero size reduction; first event swap
   `(3,2)`, first size reduction row 1 ← row 1 − row 0); \(E,B\) have linearly
   growing displacement rank; the top-right block of \(B\) fails 2/4 Hankel
   equations.  The actual `split_lattice` returns \(k=2\) (the first two
   pure-\(y\) width rows are shortest here), with a nonzero 2×4 cross block.
   In this diagonal-prefix split the 3×3 explicit cross block happens to be
   Hankel-like (disp 2), showing that literal scaled Hankel rows can persist
   inside a block; the symmetric full coupling Hessian is still rank 6,
   displacement rank 4/6, and no structured matvec is used.
5. **Coefficient growth is real but not the obstruction.**  Even at \(d=3\)
   Gram/Gram-inverse heights grow from 3–4 bits to 11–15 bits with LCM
   denominators; exact rational LLL/HKZ/projection operates on these dense
   objects.

---

## 4. Integration quadratic \(q_0\), faces and moment edge matrices

Toy instance F25, \(d=2\), \(B=8\), \(r=11\), \(t_r=5\), \(\kappa=10\),
\(g=(1,1)\), \(s_x=s_y=(1,1/2)\), split \(k=1\), centers \((4,4,4,4)\),
\(v=(4/5,0)\); first retained lattice point \(z=(-1,4,4,-4)\) in radius² 1
(3 points in the toy ball).  Matrices follow `integration.tex` and the
reference `audit_continuous.polynomial`, generalised to \(d=2\) axes and
verified exactly against the direct definition of \(q_0\) at 8 rational
points (all PASS).

| Object | dim | complex rank | dispL | dispU | real rank | imag rank | max bits |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all-coarse \(q_0\), homogeneous real+imag | 5×5 | 5 | 4 | 4 | 4 | 2 | 3 |
| one-fine-axis \(q_0\) (extra variable, CUTOFF=3) | 6×6 | 6 | 6 | 6 | 5 | 4 | 4 |
| mixed-prefix geometry `Geometry(F0,k=1)` \(q_0\) | 5×5 | 5 | 4 | 4 | 4 | 4 | 14 |
| moment edge transfer \(L\), size 4 | 4×4 | 4 | 4 | 4 | — | — | 4 |
| moment edge transfer \(L\), size 8 | 8×8 | 8 | 8 | 8 | — | — | 5 |

Notes:

- The actual split geometry has a pure-\(y\) prefix, so the all-coarse \(q_0\)
  imaginary cross between \(x\)- and \(y\)-axes vanishes; its imaginary part
  is still rank 2 and dispL 4/5 from linear terms.  The explicit mixed-prefix
  geometry (`Geometry(F0, k=1)`, first \(x\)-row mixes \(x,y\)) activates a
  nonzero \(x\)–\(y\) quadratic imaginary cross: imaginary part rank 4,
  dispL 4, dispU 4, and coefficient bits grow to 14.
- One fine axis adds one extra integration variable (the \(u\) in
  \((t+u)^2/3\)): dimension 5 → 6 and full displacement rank 6/6.
- **All 81 faces** of the 4-cube were restricted exactly (free variables
  kept, fixed coordinates 0/1 folded into row/column 0):

  | free dim | faces | (complex rank, dispL, dispU) counts |
  | ---: | ---: | --- |
  | 4 | 1 | (5,4,4): 1 |
  | 3 | 8 | (4,4,2): 2; (4,4,4): 6 |
  | 2 | 24 | (3,2,2): 24 |
  | 1 | 32 | (2,2,0): 8; (2,2,2): 24 |
  | 0 | 16 | (1,0,0): 16 |

  Displacement rank grows with face dimension (up to full), not bounded by a
  constant.  The regular-face moment recurrence gives lower-triangular dense
  transfer matrices \(L\) (`y_j=(x_j+factor*y_{j-1})/(l+2j)`) with full rank
  and full displacement rank at sizes 4 and 8; formally the moment degree is
  \(N=2^{20}\lambda\) and the recursion visits \(3^{s'}\) faces per leaf.

---

## 5. Reconstruction, multiplication, Fourier inversion

`reconstruction.tex`: local block with primes \(r\mid W\), CRT root
\(T_W\), divided difference \(C_W(Y)=(F_\nu(Y)-F_\nu(T_W))/(Y-T_W)\bmod W\),
lattice basis \(W,WY,\dots,WY^{m-2},C_W\), LLL multiplier \(U_W\), and
multiplication-by-\(U_W\) mod \(F_\nu\).  Exact toy blocks:

| Field | \(m\) | block primes / roots | \(W\) | \(C_W\) (low→high) | LLL events | \(U_W\) | annihilates \((Y-t_r)\) mod \((F,r)\) | \(M_U\) rank | \(M_U\) dispL/dispU | max bits \(W,C_W,U_W,M_U\) |
| --- | ---: | --- | ---: | --- | ---: | --- | --- | ---: | --- | --- |
| F25 | 2 | (11,5),(13,4) | 143 | (82,1) | 7 | (2,7) | True | 2/2 | 2/2 | 8,7,3,5 |
| F16 | 4 | (7,3),(11,3) | 77 | (26,9,3,1) | 6 | (26,9,3,1) | True | 4/4 | 4/4 | 7,5,5,5 |

The divided-difference identity checked exactly mod \(W\) (`True` both).
Second independent blocks give product \(U_W U_{W'}\) coefficient max bits 9
(F25) and 11 (F16), illustrating growth across blocks.  The multiplication
matrix \(M_U\) is dense/full displacement rank in both cases (the \(m=4\)
matrix is near-Toeplitz-looking but dispL=dispU=4).  Reconstruction remains
polynomial bookkeeping: LLL once per block, multiplication mod \(F_\nu\) per
rescan, scalar CRT accumulation.

**Fourier inversion control.**  For \(r=11,\kappa=10,w=2\), the explicit
\(10\times10\) DFT matrix \(D_{tu}=w^{tu}\bmod r\) has rank 10 mod \(r\),
`dispL=10`, `dispU=10`.  Hexagon does not materialise or multiply by this
matrix; `fourier.tex` computes the negative transform by successive
multiplications by \(w\) and accumulates the scalar
\(\kappa^{-1}\sum_t F_tS_t\).  The DFT has its own FFT structure, not
\(Z\)-displacement structure, and is not on the critical path as a matvec.

---

## 6. Cost accounting and cautious extrapolation

### 6.1 Structured vs dense matvec (exact mod 998244353 NTT control)

A Hankel matvec is one polynomial convolution.  The toy verifies NTT
convolution (`998244353`, root 3) against dense \(d^2\) multiplication for
\(d=2,\dots,128\).  Saved-run timings are machine-dependent but consistently
dense-favoured in the Hexagon range:

| \(d\) | dense mults \(d^2\) | NTT size | butterflies (3 NTTs) | dense μs | Hankel+NTT μs | speedup |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 4 | 12 | 0.90 | 12.69 | 0.07× |
| 4 | 16 | 8 | 36 | 2.09 | 38.05 | 0.06× |
| 8 | 64 | 16 | 96 | 5.79 | 72.20 | 0.08× |
| 16 | 256 | 32 | 240 | 17.84 | 142.26 | 0.13× |
| 32 | 1024 | 64 | 576 | 62.57 | 294.20 | 0.21× |
| 64 | 4096 | 128 | 1344 | 226.69 | 717.58 | 0.32× |
| 128 | 16384 | 256 | 3072 | 896.44 | 1566.68 | 0.57× |

Caveats: this uses one NTT prime.  Hexagon phase entries are rationals with
denominator \(\kappa=r-1\) (possibly composite) or integer log entries; exact
convolution needs enough CRT primes/sign recovery to clear the coefficient
bound, plus conversion to/from the \(2d-1\) sequence.  At official Hexagon
digits, \(d\) is tiny:

| \(n=\log_2q\) | \(d\) | \(B\) | dense \(A\) cells \(d^2\) | Hankel params \(2d-1\) | \(F_0\)/Gram cells \(4d^2\) | NTT len | dense mults | 3-NTT+pointwise mults |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 5 | 128 | 25 | 9 | 100 | 16 | 25 | 112 |
| 64 | 6 | 2048 | 36 | 11 | 144 | 16 | 36 | 112 |
| 128 | 7 | 524288 | 49 | 13 | 196 | 16 | 49 | 112 |
| 256 | 10 | 67108864 | 100 | 19 | 400 | 32 | 100 | 272 |
| 512 | 13 | 1099511627776 | 169 | 25 | 676 | 32 | 169 | 272 |
| 1024 | 17 | 2305843009213693952 | 289 | 33 | 1156 | 64 | 289 | 640 |

For \(d\le17\), dense \(d^2\le289\) already wins on operation count and
Python cost; asymptotically \(O(d\log d)\) only helps at much larger \(d\),
which Hexagon never reaches because \(d=O(\sqrt{n/\log n})\).

### 6.2 Tracked costs

- **Structured representation conversion:** \(\alpha\) is specified by
  \(2d-1\) logs plus boundary vectors; materialising dense \(A\) costs
  \(O(d^2)\) writes and \(d^2\) memory.  S1 frequency scaling is \(O(d)\) on
  the sequence vs \(O(d^2)\) on cells.
- **Displacement generators/rank computation:** For exact Hankel,
  \(\Delta(A)\) needs only two boundary generators (first row/column).
  Computing \(\Delta\) and its exact rank costs \(O(mn\min(m,n))\)
  rational operations in this toy, already more than the \(d^2\) storage it
  might save at large \(d\) unless fast structured rank algorithms are added.
  Once \(F_0\) is formed, the full \((2d)^2\) rational matrix exists anyway.
- **Preprocessing:** once per geometry (frequency + width tuple), Gram costs
  \(O(D^3)=O(d^3)\) until-now dense dot products; exact LLL/HKZ/split/dual
  solve cost \(O(D^3)\) per event/solve plus polynomial-bit integer growth;
  there are at most \(2^{4\lambda}\) window groups per bilinear sum
  (`windows.tex` eq groups), and \(R_0^2\) prime/frequency/box combinations
  per count (`cost.tex`).
- **Repeated applications/memory:** the evaluator never applies \(A\) as a
  repeated matvec per enumeration point or face.  It assembles \(F_0\) once
  per geometry, reduces it densely, precomputes a fixed cross matrix, then at
  every retained point evaluates a quadratic form; every leaf runs all
  \(3^{s'}\) faces with dense transfer matrices of size \(N+s'-\dim+1\)
  (\(N=2^{20}\lambda\) formally).  Memory is already \(\Theta(d^2)\)
  rational entries for \(F_0,G\); structured \(A\) saves only a constant
  factor in preprocessing memory, not the downstream working set.
- **Verification:** exact scalar output verification (rounding/Fourier
  precision/CRT) is unchanged; our toy verification (direct \(q_0\) checks,
  dual/annihilation checks, phase identities) adds no structured-matvec
  savings.
- **Dominant bound:** `cost.tex` gives
  \(T\le \mathrm{poly}(n)\bigl(R_0^3+R_0^2\,2^{O(d)}X^{3d}\bigr)\).
  All exponential-in-\(d\) work is lattice reduction, node enumeration and
  face moment integration on dense full-displacement matrices.  A Hankel
  \(O(d\log d)\) matvec would be subleading even if it were free, and is not
  used in the evaluator.

**Extrapolation boundary.**  The only extrapolation is negative: nonuniform
diagonal width scaling generically gives full displacement rank \(d\) for
\(-AS_y\) and \(2d\) for \(F_0/G\), and dense rational bases stay dense under
LLL/HKZ/dual/projection; the toy sizes \(d=2,3\) exhibit the structural
obstruction that grows with \(d\).  No claim is made that every conceivable
split or weighted variant has a proved lower bound \(2d\); the exact toy
measurements plus the generic diagonal-scaling argument suffice for the
stopping rule.  No \(O(n^{1/3})\), ECDLP, or leading-exponent improvement is
claimed.

---

## 7. Verdict and stopping rule

| Question | Answer |
| --- | --- |
| Does initial Hankel structure survive S0/S1? | Yes: exact Hankel, disp rank 0 or 2 for every tested field/digit/frequency; dense rank may be full |
| Do shifts/translations destroy it? | No: \(A\) unchanged; only linear/constant phase changes (verified 64/64 for digit-box shifts; center translations only row/col 0 of \(q_0\)) |
| First stage where displacement rank becomes \(\Theta(d)\)? | **S2b: window widths / lattice basis \(F_0\)** (nonuniform \(-AS_y\) already full disp rank \(d\); full \(F_0\) disp rank \(2d\) even when widths uniform) |
| Do Gram, LLL/HKZ/split, dualisation, projection, integration, faces, reconstruction recover structure? | No: dense ordinary rank and displacement rank growing linearly with dimension, with growing coefficient heights; only isolated scaled-Hankel blocks (e.g. diagonal-prefix cross) remain, consumed by dense assembly |
| Is there a materially contributing stage with repeated structured fast matvec? | No; \(A\) is not repeatedly multiplied by vectors; dominant work is lattice reduction/enumeration/\(3^{s'}\)-face moment integration on dense objects |
| Stopping rule | **Triggered at \(F_0\), before dominant lattice/face operations**.  Stop the structured-evaluator claim. |
| What survives? | Preprocessing/storage dedup: \(d^2\to2d-1\) logarithms/log lookups for \(U_{a+b}\), and avoid flattening `Lift.u`/`bases()` into \(d^2\) cells; polynomial bookkeeping only, leading exponent \(2\sqrt6 X\) unchanged |

---

## 8. Files

- `C11_HANKEL_DISPLACEMENT_OPTION.md` — this report.
- `c11_hankel_displacement_toy.py` — deterministic stdlib toy (exact rational linear algebra, genuine F7/F16/F25 instances, LLL/HKZ/split/dual/projection, integration \(q_0\)/faces/edge matrices, reconstruction lattice, NTT-vs-dense benchmark).
- `c11_hankel_displacement_output.txt` — saved output (318 lines), including runtime `0.146 s`.
