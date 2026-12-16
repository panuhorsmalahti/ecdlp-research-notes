# Priority 9 / reopening B — Basis-independent cubic-phase obstruction: exact theorem and finite verification

**Files:** `CUBIC_PHASE_BASIS_OPTION.md`, `cubic_phase_basis_toy.py`,
`cubic_phase_basis_output.txt`
**Command:** `python cubic_phase_basis_toy.py` (Python 3.13.14, standard library
only, deterministic)
**Observed runtime:** 9.486 s (whole script, including exhaustive subspace
enumeration and contraction-rank distributions)
**Verdict:** The basis-independent invariant
\[
r_*=N-\max\{\dim U:T_f|_{U\times U\times U}=0\}
\]
is the exact minimum codimension of a subspace on which the cubic component
vanishes after any invertible linear change of phase variables and
conditioning on the complementary coordinates. For the truncated \(w\)-bit
multiplier AND-constraint component with independent multipliers and
\(w=1,2,3,4\), exact computation gives
\[
r_*=w\qquad\text{(monomial cover }r=w\text{ as well)},
\]
so \(r_*>w/3\) in every tested width; the full \(w\times w\) rectangle control
gives \(r_*=w\) exactly for \(w=1,2,3\). Hence the basis-independent lower
bound for the unavoidable AND component of a standard width-\(w\) multiplier
is at least \(w\), strictly stronger than the monomial-cover audit caveat and
enough to trigger the stopping rule at \(w>b/3\). The general relation is only
\(r_*\le r\): an explicit strict gap \(r_*=1<r=2\) is verified on the
elementary symmetric cubic \(e_3\) in four variables. No \(O(n^{1/3})\) or
ECDLP claim is made; scope is the cubic-phase/quadratic-Gauss-sum
representation model with retained AND constraints and independent
multipliers, not arbitrary elliptic circuits or nonlinear encodings.

---

## 1. Cubic phase, third derivative, and the invariant \(r_*\)

### 1.1 Cubic Boolean phases and alternating trilinear forms

Let \(V=\mathbb F_2^N\) and let \(f:V\to\mathbb F_2\) be a Boolean function of
algebraic degree \(\le 3\), represented by its unique multilinear ANF
\[
f(x)=c+\sum_i \ell_i x_i+\sum_{i<j}q_{ij}x_ix_j+
\sum_{i<j<k}t_{ijk}x_ix_jx_k .
\]
For \(a\in V\) let \((\Delta_a f)(x)=f(x+a)+f(x)\). Define the third additive
derivative
\[
T_f(a,b,c)=\Delta_a\Delta_b\Delta_c f .
\]
Because \(\deg f\le 3\), the right-hand side is constant in \(x\); for a cubic
monomial \(x_ix_jx_k\),
\[
\Delta_a\Delta_b\Delta_c(x_ix_jx_k)
=\det\begin{pmatrix}
a_i&a_j&a_k\\ b_i&b_j&b_k\\ c_i&c_j&c_k
\end{pmatrix}\pmod 2,
\]
summed over the cubic monomials with coefficients \(t_{ijk}\). Thus
\(T_f:V^3\to\mathbb F_2\) is **trilinear** over \(\mathbb F_2\) and
**alternating**:
\[
T_f(a,a,c)=T_f(a,b,b)=T_f(a,b,c)+T_f(b,a,c)=0 .
\]
(The last two identities follow from \(\Delta_a^2=0\) as an operator over
\(\mathbb F_2\), and trilinearity in each argument holds because the third
derivative of a degree-\(\le3\) polynomial is its polarized cubic part.)
Equivalently \(T_f\) is an element of \(\Lambda^3 V^*\).

In any basis \(u_1,\ldots,u_N\) of \(V\), writing \(x=\sum_i y_i u_i\), the
coefficient of the cubic monomial \(y_i y_j y_k\) in \(f\) is exactly
\(T_f(u_i,u_j,u_k)\): applying the third derivative with respect to the
coordinate basis vectors isolates that coefficient. Consequently
\[
\boxed{\ f|_{U}\text{ has degree }\le2
\quad\Longleftrightarrow\quad
T_f|_{U\times U\times U}=0\ }
\tag{1}
\]
for every linear subspace \(U\le V\). Call such \(U\) **totally isotropic**
for \(T_f\).

### 1.2 Exact linear-change/conditioning characterization (Theorem 1)

**Theorem 1.** Let \(f:V\to\mathbb F_2\) have degree \(\le3\) and let
\[
r_*(f)=N-\max\{\dim U:U\le V,\ T_f|_{U^3}=0\}.
\]
Then \(r_*(f)\) is the minimum codimension of an affine subspace \(x_0+U\)
such that the restricted phase \(y\mapsto f(x_0+y)\) (\(y\in U\)) has zero
cubic component. Equivalently, it is the minimum number of coordinates that
must be conditioned on, after an arbitrary invertible linear change of the
\(N\) phase variables, so that the remaining phase is a Boolean quadratic
polynomial.

**Proof.**

*(i) Linear change and conditioning give an isotropic subspace.*
Let \(A\in\mathrm{GL}_N(\mathbb F_2)\) and suppose the phase \(f(Ay)\) has
cubic component zero after fixing \(k\) coordinates of \(y\), say
\(y_{d+1},\ldots,y_N=b\) with \(d=N-k\). The free coordinates span
\(U=A\,\mathrm{span}\{e_1,\ldots,e_d\}\), an affine slice
\(x_0+A y'\) with \(y'\in\mathbb F_2^d\). The third derivative of
\(y'\mapsto f(x_0+A(y',0))\) is \(T_f(A\cdot,A\cdot,A\cdot)|_{\mathbb F_2^d}\).
Translation \(x_0\) does not change the third derivative, and vanishing of
the cubic ANF by (1) is equivalent to
\(T_f|_U=0\). Hence \(r_*(f)\le k\).

*(ii) An isotropic subspace gives a linear change/conditioning.*
Let \(U\le V\) with \(T_f|_U=0\) and \(d=\dim U\). Choose a basis of \(U\)
and extend it to a basis of \(V\); let \(A\in\mathrm{GL}_N(\mathbb F_2)\)
have these basis vectors as columns. In the \(y\)-coordinates,
\(x=Ay\), equation (1) says the cubic part of \(f(Ay)\) has no monomial
supported entirely in \(\{1,\ldots,d\}\). Therefore every cubic monomial
contains at least one coordinate among \(\{d+1,\ldots,N\}\). Condition on the
values \(y_{d+1},\ldots,y_N=b\) (any fixed \(b\)); all remaining monomials have
degree \(\le2\) in the free variables \(y_1,\ldots,y_d\). Hence
\(r_*(f)\le N-d\). Combining with (i) and maximizing \(d\) proves the
theorem. \(\square\)

The same argument covers affine translations \(x\mapsto x+x_0\) (which do not
change \(T_f\)) and arbitrary invertible affine changes of phase variables.

**Corollary (basis independence).** Under \(x=Ay\),
\[
T_{f\circ A}(u,v,w)=T_f(Au,Av,Aw),
\tag{2}
\]
and \(r_*(f\circ A)=r_*(f)\). Thus \(r_*\) is coordinate-free. The multiset of
contraction ranks defined in Sec. 2 is also invariant under
\(\mathrm{GL}_N(\mathbb F_2)\).

### 1.3 Relation to the monomial vertex cover \(r\), and a strict gap

In a fixed coordinate basis, let \(H\) be the 3-uniform hypergraph whose
hyperedges are the supports \(\{i,j,k\}\) of nonzero cubic ANF monomials
\(x_ix_jx_k\), and let
\[
r=\tau(H)=\min\{|S|:S\cap e\neq\emptyset\ \forall e\in H\}
\]
be its minimum vertex cover. Assigning the coordinates in \(S\) (to any
values) kills every cubic monomial, leaving a quadratic phase. If
\(U_S=\mathrm{span}\{e_i:i\notin S\}\), then \(|S|=N-\dim U_S\) and
\(T_f|_{U_S^3}=0\): every cubic monomial contains an index in \(S\), so its
restriction to \(U_S\) vanishes. Therefore
\[
\boxed{\ r_*(f)\le r\ }
\tag{3}
\]
for every coordinate basis. Conditioning on coordinates is a special case of
conditioning on a coordinate subspace; \(r_*\) additionally allows arbitrary
invertible linear changes that mix coordinates before conditioning, so
\(r_*\) can be strictly smaller than every monomial vertex cover.

**Explicit strict gap.** Let \(N=4\) and
\[
f(x)=\sum_{0\le i<j<k<4}x_ix_jx_k
=x_0x_1x_2+x_0x_1x_3+x_0x_2x_3+x_1x_2x_3=e_3(x).
\]
The hypergraph is \(K_4^3\), whose minimum vertex cover is \(r=2\) (any two
vertices meet all four triples, while one vertex misses the triple on the
other three). Take
\[
U=\mathrm{span}\{e_0,e_1,e_2+e_3\},\qquad \dim U=3.
\]
The cubic coefficients in this basis are \(T_f(e_0,e_1,e_2+e_3)=1+1=0\);
all other triples of basis vectors repeat a vector or have a zero vector, so
they vanish by alternation. Hence \(U\) is totally isotropic and
\[
r_*(e_3)=4-3=1<r=2.
\]
The script verifies this by exhaustive subspace enumeration: the isotropic
subspaces of \(\mathbb F_2^4\) have dimension counts
\([1,15,35,7,0]\), so max isotropic dimension is \(3\) and \(r_*=1\).
The hyperplane \(x_2=x_3\) (basis above) is a genuine linear mixing not
available to monomial variable hitting. Thus the monomial-cover obstruction
is not automatically basis-independent; the correct invariant is \(r_*\).

### 1.4 Why restricted coordinates admit a quadratic sum

Once an isotropic \(U\) of codimension \(k\) is chosen and a basis
\(x=Ay\) is fixed, the exact partition sum factorizes by conditioning on the
\(k\) complement coordinates:
\[
\sum_{x\in V}(-1)^{f(x)}
=\sum_{b\in\mathbb F_2^k}\ \sum_{y'\in\mathbb F_2^{\,N-k}}
(-1)^{f(A(y',b))}.
\tag{4}
\]
For each \(b\), the inner phase \(Q_b(y')=f(A(y',b))\) has degree \(\le2\).
Hence each inner sum is an exact quadratic Gauss sum computable in polynomial
time over \(\mathbb F_2\) by the quadratic-form elimination/Gauss-sum engine
of `QUADRATIC_PHASE_OPTION.md` (polar alternating matrix, kernel vanishing
test, symplectic basis, value \(0\) or \(\pm2^{N-k-\rho/2}\)). With
multipliers \(\lambda\) included in the phase, exact counts are obtained by
summing these Gauss sums over the \(2^k\) branches, as in the quadratic-phase
toy. The exponent of the branching factor is \(k\); minimizing \(k\) over
all invertible linear changes and conditionings is precisely \(r_*\).

---

## 2. Contraction maps, ranks, and rigorous lower bounds over \(\mathbb F_2\)

### 2.1 Alternating versus symmetric bilinear forms over \(\mathbb F_2\)

For \(a\in V\) define \(B_a:V\times V\to\mathbb F_2\) by
\[
B_a(b,c)=T_f(a,b,c).
\]
Because \(T_f\) is alternating, \(B_a\) is an **alternating bilinear form**:
it is symmetric over \(\mathbb F_2\), and has zero diagonal
\[
B_a(v,v)=T_f(a,v,v)=0\qquad\forall v\in V.
\tag{5}
\]
This is strictly stronger than being symmetric. Over \(\mathbb F_2\), a
symmetric bilinear form need not be alternating (e.g. the identity form has
\(B(v,v)\neq0\)), can have odd rank, and does not admit the symplectic
normal-form rank/isotropic bounds. For an alternating form \(B\) on an
\(N\)-dimensional \(\mathbb F_2\)-space:
- \(\operatorname{rank}B=2r\) is even;
- \(V/\operatorname{rad}B\) is a nondegenerate symplectic space of dimension
  \(2r\);
- every subspace \(U\) with \(B|_U=0\) satisfies
  \[
  \dim U\le \dim\operatorname{rad}B+\frac{\operatorname{rank}B}{2}
  =N-\frac{\operatorname{rank}B}{2}.
  \tag{6}
  \]
Here \(\operatorname{rad}B=\{v:B(v,w)=0\ \forall w\}\), and a maximal
isotropic subspace has dimension exactly \(N-\operatorname{rank}B/2\)
(radical plus a Lagrangian subspace of the symplectic quotient).

**Important correction to a tempting false step.** If \(T_f|_U=0\) and
\(a\in U\), then \(U\) is totally isotropic for \(B_a\), i.e.
\(U\subseteq U^{\perp_{B_a}}\), but it is **not** generally true that
\(U\subseteq\operatorname{rad}B_a\). For example, on \(N=3\) with
\(T=e_1^*\wedge e_2^*\wedge e_3^*\) and \(U=\mathrm{span}\{e_1,e_2\}\),
\(B_{e_1}\) has radical \(\mathrm{span}\{e_1\}\) and rank \(2\), while
\(U\) is isotropic for \(B_{e_1}\) and is not contained in
\(\mathrm{rad}B_{e_1}\). The correct consequence is (6):
\[
\dim U\le N-\tfrac12\operatorname{rank}B_a
\qquad\text{for every }a\in U,\ a\neq0.
\tag{7}
\]

### 2.2 The contraction-rank counting lower bound (Theorem 2)

Let \(T\ne0\) be an alternating trilinear form on \(V=\mathbb F_2^N\), and
for \(t=0,1,\ldots,N\) define
\[
L_t=\{a\in V\setminus\{0\}:\operatorname{rank}B_a\le 2t\},
\qquad
\ell_t=|L_t|.
\]
**Theorem 2.** If \(U\le V\) is totally isotropic and
\(\operatorname{codim}U=t=N-\dim U\), then
\[
2^{\,N-t}-1=2^{\dim U}-1\le \ell_t.
\tag{8}
\]
Consequently, if for some \(t\)
\[
\ell_t<2^{\,N-t}-1,
\tag{9}
\]
then no totally isotropic subspace of codimension \(\le t\) exists, and
\[
r_*(T)\ge t+1.
\tag{10}
\]
The failure condition is downward closed: if (9) holds for \(t\), it holds
for every \(t'\le t\), since \(L_{t'}\subseteq L_t\) and
\(2^{N-t'}-1\ge2^{N-t}-1\).

**Proof.** If \(U\) is isotropic of dimension \(d=N-t\), then every nonzero
\(a\in U\) satisfies \(U\subseteq U^{\perp_{B_a}}\), so by (6)
\(d\le N-\operatorname{rank}(B_a)/2\), i.e.
\(\operatorname{rank}(B_a)\le2(N-d)=2t\). Thus
\(U\setminus\{0\}\subseteq L_t\). Since \(|U\setminus\{0\}|=2^d-1\), (8)
follows; (9) is its contrapositive. For downward closure: if \(t'\le t\),
then \(L_{t'}\subseteq L_t\) and \(2^{N-t'}-1\ge2^{N-t}-1\), so
\(\ell_{t'}<2^{N-t'}-1\). \(\square\)

Every \(B_a\) is alternating, so only even ranks occur; all rank
distributions below satisfy this. The bound uses only the individual
contraction ranks; it is necessary but not sufficient in general (see the
random \(N=7\) control where \(r_*=3\) but the rank bound gives only \(2\)).
For tiny \(N\le7\) exact exhaustive subspace enumeration is also performed.

**Basis invariance of the certificate.** If \(T'(u,v,w)=T(Au,Av,Aw)\) with
\(A\in\mathrm{GL}_N(\mathbb F_2)\), then
\[
B'_u(v,w)=T(Au,Av,Aw)=B_{Au}(Av,Aw),
\]
so \(\operatorname{rank}B'_u=\operatorname{rank}B_{Au}\). Since
\(u\mapsto Au\) permutes \(V\setminus\{0\}\), the multiset
\(\{\operatorname{rank}B_u:u\ne0\}\), hence every \(\ell_t\) and the lower
bound (10), is invariant under all invertible linear changes. Thus the bound
is genuinely basis-independent and applies to arbitrary linear
preprocessing/conditioning allowed in Theorem 1.

### 2.3 Exact maximal isotropic dimension for tiny \(N\)

For \(N\le7\) the script enumerates **every** subspace of \(\mathbb F_2^N\)
exactly via its unique reduced row-echelon (RREF) basis:
- choose pivot positions \(P\subseteq\{0,\ldots,N-1\}\);
- each pivot row has its pivot bit set, zero in other pivot columns, and
  arbitrary bits only in nonpivot columns below its pivot;
- this gives each subspace once. The number of subspaces of
  \(\mathbb F_2^N\) is \(\sum_{d=0}^N\binom{N}{d}_2\): \(29212\) for
  \(N=7\) (dimension counts \([1,127,2667,11811,11811,2667,127,1]\)).
For a basis \(u_1,\ldots,u_d\) of \(U\), total isotropy requires
\[
T(u_i,u_j,u_k)=0\qquad\text{for all }1\le i<j<k\le d
\tag{11}
\]
because triples with repeated vectors vanish automatically by alternation.
The script counts isotropic subspaces by dimension and records a maximizing
basis. This is exponential in \(N\) (diagnostic only; infeasible at
cryptographic \(N\)) but is exact and fast for \(N\le7\). The script also
verifies the finite-difference definition of \(T_f\), alternation,
trilinearity, and invariance of exact \(r_*\) under random invertible
linear maps.

---

## 3. Unavoidable multiplier AND components, \(w\le4\)

### 3.1 The component cubic phase

Consider a single \(w\)-bit truncated multiplier's AND constraints
\[
p_{ij}=a_i b_j,\qquad 0\le i,j<w,\ i+j<w,
\]
with independent \(\mathbb F_2\) multiplier variables
\(\lambda_{ij}\) (one fresh multiplier per AND constraint, as in the
quadratic-phase representation). Its phase variables are
\[
V_w=\underbrace{\langle a_0,\ldots,a_{w-1}\rangle}_{A}
\oplus\underbrace{\langle b_0,\ldots,b_{w-1}\rangle}_{B}
\oplus\underbrace{\langle \lambda_{ij}:i+j<w\rangle}_{L},
\]
so
\[
N_w=2w+\frac{w(w+1)}2,\qquad
f_w(a,b,\lambda)=\sum_{i+j<w}\lambda_{ij}a_i b_j,
\qquad
T_{f_w}=\sum_{i+j<w}\lambda_{ij}^*\wedge a_i^*\wedge b_j^*.
\tag{12}
\]
Here \(N_w=3,7,12,18\) for \(w=1,2,3,4\), with \(1,3,6,10\) cubic terms.
The \(w\)-bit full rectangle control has all \(w^2\) terms
\(\lambda_{ij}a_i b_j\), \(N=2w+w^2\) (\(N=3,8,15\) for \(w=1,2,3\)).

### 3.2 Monomial vertex cover for the component

The hypergraph \(H_w\) has hyperedges
\(e_{ij}=\{\lambda_{ij},a_i,b_j\}\) for \(i+j<w\). Taking
\(S=\{a_0,\ldots,a_{w-1}\}\) hits every edge, so \(r\le w\). Conversely,
the \(w\) anti-diagonal edges
\[
e_{i,w-1-i}=\{\lambda_{i,w-1-i},\,a_i,\,b_{w-1-i}\},
\qquad i=0,\ldots,w-1,
\]
are pairwise vertex-disjoint (distinct \(a_i\), distinct \(b_{w-1-i}\),
distinct \(\lambda\)'s), so any hitting set needs at least \(w\) vertices.
Hence
\[
\boxed{\ r(H_w)=w\ }.
\tag{13}
\]
The script constructs the \(w\) anti-diagonal edges, verifies they are in
the phase hypergraph and have \(3w\) distinct vertices, and finds
\(\tau(H_w)=w\) by brute force for \(w\le4\). For the full rectangle, the
diagonal edges \(e_{i,i}\) similarly give \(r=w\).

### 3.3 Upper bound \(r_*\le w\)

Let
\[
U_A=\{(a,b,\lambda)\in V_w: a=0\}
=\mathrm{span}\{b_j,\lambda_{ij}\},
\qquad \dim U_A=N_w-w.
\]
Every cubic monomial \(\lambda_{ij}a_ib_j\) contains a factor \(a_i\), so
\(T_{f_w}|_{U_A^3}=0\) and
\[
r_*(f_w)\le N_w-(N_w-w)=w.
\tag{14}
\]
Equivalently, in the original coordinates, assigning all \(a_i=0\) (a
coordinate subspace) already kills every cubic term. The script verifies
this explicit basis is isotropic.

### 3.4 Exact contraction-rank lower bound \(r_*\ge w\)

For each \(w\le4\) the script enumerates all \(2^{N_w}-1\) nonzero vectors
\(v\), computes the rank of the alternating matrix
\(B_v(u,w)=T_{f_w}(v,u,w)\) over \(\mathbb F_2\), and obtains the exact rank
multiset. Theorem 2 at \(t=w-1\) requires checking
\[
\ell_{w-1}:=
\left|\{v\ne0:\operatorname{rank}B_v\le2(w-1)\}\right|
\stackrel{?}{<}2^{\,N_w-w+1}-1.
\tag{15}
\]
The exact counts are:

| \(w\) | \(N_w\) | terms | rank distribution \(\{\text{rank}:\text{count}\}\) | \(t=w-1\) | \(\ell_{w-1}\) | \(2^{N_w-w+1}-1\) | lower bound | \(w/3\) |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 1 | 3 | 1 | \(2:7\) | 0 | 0 | 7 | 1 | 0.333 |
| 2 | 7 | 3 | \(2:13,\ 4:82,\ 6:32\) | 1 | 13 | 63 | 2 | 0.667 |
| 3 | 12 | 6 | \(2:33,\ 4:278,\ 6:1736,\ 8:1024,\ 10:1024\) | 2 | 311 | 1023 | 3 | 1.000 |
| 4 | 18 | 10 | \(2:81,\ 4:1574,\ 6:11080,\ 8:69184,\ 10:49152,\ 12:65536,\ 14:65536\) | 3 | 12735 | 32767 | 4 | 1.333 |

In every row \(\ell_{w-1}<2^{N_w-w+1}-1\), so (9) holds at \(t=w-1\);
downward closure rules out all \(t\le w-1\), giving \(r_*\ge w\).
Combining with the upper bound (14):
\[
\boxed{\ r_*(f_w)=w\quad\text{for }w=1,2,3,4\ }.
\tag{16}
\]
For \(w=1,2\) exhaustive subspace search independently agrees:
\(w=1\) (\(N=3\)) max isotropic dimension \(2\), \(r_*=1\);
\(w=2\) (\(N=7\)) max isotropic dimension \(5\), \(r_*=2\), with isotropic
subspace dimension counts \([1,127,2667,6051,1011,13,0,0]\) and
\(29212\) total subspaces. For \(w=3,4\), exhaustive subspace enumeration is
infeasible, but the matching lower and upper bounds prove the exact value.

The **full rectangle control** gives the same exact result for \(w\le3\):

| \(w\) | \(N\) | terms | rank distribution | \(\ell_{w-1}\) | \(2^{N-w+1}-1\) | cover \(r\) | exact \(r_*\) |
|---:|---:|---:|---|---:|---:|---:|---:|
| 1 | 3 | 1 | \(2:7\) | 0 | 7 | 1 | 1 |
| 2 | 8 | 4 | \(2:9,\ 4:102,\ 6:144\) | 9 | 127 | 2 | 2 |
| 3 | 15 | 9 | \(2:49,\ 4:294,\ 6:7336,\ 10:25088\) | 343 | 8191 | 3 | 3 |

Here \(r_*=w=r\) as well, with \(r_*>w/3\) in every row.

### 3.5 From the component to the full circuit: restriction monotonicity

The bound for the AND component transfers rigorously to any larger cubic
phase containing those monomials. Let \(T_{\rm full}\) be the cubic form of
the full standard multiplier phase on \(V_{\rm full}\) (including carry
majority constraints and multipliers), and let \(W\le V_{\rm full}\) be the
span of the operand bits and the independent AND multipliers. Let
\(T_{\rm AND}=T_{\rm full}|_{W\times W\times W}\); it contains all terms
\(\lambda_{ij}a_ib_j\) and may contain additional cubic terms involving
variables of \(W\). If \(U\le V_{\rm full}\) is totally isotropic for
\(T_{\rm full}\), then \(U\cap W\) is totally isotropic for
\(T_{\rm AND}\), hence also for the sub-sum \(T_{f_w}\). Since
\[
\dim(U\cap W)\ge\dim U-(N_{\rm full}-\dim W),
\]
we have \(\dim U\le N_{\rm full}-w\), i.e.
\[
\boxed{\ r_*(f_{\rm full})\ge r_*(f_w)=w\ }
\tag{17}
\]
whenever the \(w\)-bit AND component with independent multipliers is retained
as a sub-sum. Adding cubic terms cannot create new isotropic subspaces, only
destroy them. For the standard truncated multiplier phase at \(w=2,3,4\),
the monomial covers measured in `QUADRATIC_PHASE_OPTION.md` are
\(r=3,6,10\ge w\); the basis-independent lower bound \(r_*\ge w\) is
therefore consistent and already exceeds the target threshold. In the
elliptic application, a standard embedded \(w\)-bit field multiplier with
operand width \(w\approx b=\lceil\log_2 n\rceil\) (and retained independent
AND constraints) gives \(r_*\ge w\approx b>b/3\). This is a conditional
component bound, not a lower bound for arbitrary elliptic arithmetic
circuits (see Sec. 5–6).

---

## 4. Positive/generic controls and invariance checks

The script performs three groups of checks (all exact, deterministic):

1. **Finite-difference sanity (768 checks).** Random cubic ANFs on \(N=3,4,5,6\)
   (8 forms each) with random \(x,a,b,c\): verifies
   \(\Delta_a\Delta_b\Delta_c f(x)=T_f(a,b,c)\), alternation
   \(T(a,a,c)=T(a,b,b)=0\), and \(\mathbb F_2\)-linearity in an argument.

2. **Exhaustive tiny-\(N\) subspace search (\(N\le7\)):**

| name | \(N\) | terms | max iso dim | \(r_*\) | rank lb | monomial cover \(r\) | note |
|---|---:|---:|---:|---:|---:|---:|---|
| `zero5` | 5 | 0 | 5 | 0 | 0 | 0 | \(T=0\) positive control |
| `decomp5` | 5 | 1 | 4 | 1 | 1 | 1 | decomposable \(a\wedge b\wedge c\) |
| `K4_3` | 4 | 4 | 3 | 1 | 1 | 2 | \(e_3\) on 4 vars: \(r_*<r\) strict gap |
| `two_decomp6` | 6 | 2 | 4 | 2 | 2 | 2 | \(abc+def\) |
| `trunc1_and` | 3 | 1 | 2 | 1 | 1 | 1 | \(w=1\) AND component |
| `trunc2_and` | 7 | 3 | 5 | 2 | 2 | 2 | \(w=2\) AND component |
| `decomp7` | 7 | 1 | 6 | 1 | 1 | 1 | decomposable on \(N=7\) |
| `rand5_0` | 5 | 3 | 4 | 1 | 1 | 1 | random seed 1005 rep 0 |
| `rand5_1` | 5 | 5 | 4 | 1 | 1 | 2 | random seed 1005 rep 1 |
| `rand5_2` | 5 | 5 | 4 | 1 | 1 | 2 | random seed 1005 rep 2 |
| `rand6_0` | 6 | 12 | 4 | 2 | 2 | 3 | random seed 1006 rep 0 |
| `rand6_1` | 6 | 6 | 4 | 2 | 2 | 2 | random seed 1006 rep 1 |
| `rand6_2` | 6 | 11 | 4 | 2 | 2 | 2 | random seed 1006 rep 2 |
| `rand7_0` | 7 | 14 | 4 | 3 | 2 | 3 | random seed 1007 rep 0; lb strict |
| `rand7_1` | 7 | 22 | 5 | 2 | 2 | 4 | random seed 1007 rep 1 |
| `rand7_2` | 7 | 22 | 5 | 2 | 2 | 4 | random seed 1007 rep 2 |

Positive controls behave as expected: \(T=0\) has the whole space isotropic
(\(r_*=0\)); a decomposable \(a\wedge b\wedge c\) on \(N=5\) (or \(N=7\)) has
a large radical plus a Lagrangian in the 3-space, giving max isotropic
dimension \(N-1\) and \(r_*=1\). Random density-\(0.5\) forms are generic
negative controls with no planted large isotropic structure: exact \(r_*\)
is \(1,2,2\text{--}3\) for \(N=5,6,7\) respectively, and the contraction bound
is always valid; for `rand7_0` it is strict (\(r_*=3\), lb \(=2\)), showing
the rank-count bound alone is not always tight. All exhaustive results obey
\(\text{lb}\le r_*\le r\). For `K4_3`, the isotropic hyperplane example basis
is \(\{e_0,e_1,e_2+e_3\}\) (\(\{1,2,12\}\) in bitmask form), as checked.

3. **Basis independence (6 checks).** On `K4_3` (\(N=4\)) and `rand6_0`
   (\(N=6\)), three random invertible linear maps \(A\in\mathrm{GL}_N(\mathbb F_2)\)
   are applied via (2). In every case the contraction-rank multiset and exact
   \(r_*\) from exhaustive search are unchanged.

---

## 5. Assumptions, cost accounting, and stopping rule

### 5.1 Model assumptions

1. **Phase representation.** The phase is a degree-\(\le3\) Boolean
   polynomial in \(N\) phase variables consisting of circuit/wire variables
   and independent constraint-multiplier variables. The AND constraints
   \(p=ab\) are retained with one fresh multiplier per constraint, producing
   the cubic phase terms \(\lambda ab\) (from \(\lambda(p+ab)\)); no constraint
   is pre-combined or eliminated before multipliers are introduced. Linear
   changes of all phase variables (including mixing multipliers among
   themselves or with wire variables) are fully covered by \(r_*\).
2. **Allowed transformations.** Arbitrary invertible linear changes of the
   \(N\) phase variables over \(\mathbb F_2\), arbitrary affine translations,
   and conditioning on complement coordinates (or, equivalently, exact sums
   split by branching over the complement values). Nonlinear substitutions
   that replace variables by products, or alternative arithmetic encodings
   that do not contain the verified multiplier AND subform, are **not**
   covered by (16)–(17).
3. **Exact counting.** The downstream evaluator is the exact quadratic-phase
   Gauss-sum engine: after conditioning on \(k\) complement coordinates, the
   remaining phase is quadratic and its exact signed sum is computed in
   polynomial time; the full count branches over all \(2^k\) complement
   assignments.

### 5.2 Cost accounting

Let \(k\) be the codimension of a constructed isotropic subspace \(U\)
(\(k\ge r_*\)). For dense data and \(N=\operatorname{poly}(b)\):

- **Basis change/extension.** Extending a basis of \(U\) to a basis of \(V\)
  and inverting the change-of-basis matrix costs \(O(N^3)\) bit operations
  over \(\mathbb F_2\). Transforming a dense cubic form/tensor under
  \(A\in\mathrm{GL}_N(\mathbb F_2)\) costs polynomial time, e.g. \(O(N^4)\)
  bit operations for the three contractions of a dense alternating
  3-tensor (sparse phases are typically much cheaper). The basis change
  itself is polynomial and negligible compared with branching.
- **Conditioning / branching.** Splitting the sum over the \(2^k\)
  complement assignments costs \(2^k\) branches. Each branch evaluates one
  quadratic Gauss sum in \(O(N^3)\) bit operations by dense \(\mathbb F_2\)
  elimination (the toy's on-the-fly symplectic orthogonalization is
  \(O(N^4)\) worst case as noted in the quadratic audit; standard dense
  linear algebra achieves \(O(N^3)\)). Thus one exact count costs
  \[
  T_{\rm count}=C_{\rm basis}(N)+O(2^k N^3)\ \text{bit ops}
  \]
  up to polynomial factors, and \(b\) adaptive scalar-prefix counts cost
  \(b\) times this.
- **Search/optimization cost (not included above).** Finding a near-maximal
  isotropic subspace in general is a subspace-search problem; exhaustive
  RREF enumeration is exponential in \(N\) and only feasible for tiny
  \(N\le7\). The contraction-rank lower-bound certificate in this toy is
  computed by enumerating all \(2^N-1\) vectors (cost \(O(2^N N^3)\)), which
  is also diagnostic only and **not** deployable at cryptographic \(N\).
  A deployable positive method would need an efficient construction of an
  isotropic \(U\); the present work supplies no such construction and no
  positive algorithmic claim.
- **Memory.** Polynomial in \(N\) per branch; a dense cubic ANF or tensor
  has \(O(N^3)\) coefficients (with \(N\)-bit masks potentially \(O(N^4)\)
  bits, as in the quadratic-phase audit).

With \(N=\operatorname{poly}(b)\), the target
\[
T_{\rm total}\le 2^{b/3+o(b)}
\]
requires \(k\le b/3+o(b)\) together with polynomial basis construction. If
the **basis-independent** lower bound satisfies \(r_*>b/3\), then every
linear change and conditioning in this model leaves at least
\(r_*\) complement coordinates to branch, so exact counting costs at least
\(2^{r_*}>2^{b/3}\), and the route fails the target.

### 5.3 Stopping rule and its application here

**Stopping rule.** For a proved basis-independent lower bound
\(r_*^{\rm lb}\) on the cubic phase of an unavoidable component (valid over
all invertible linear changes and affine conditioning in the stated model),
if
\[
r_*^{\rm lb}>\frac b3+o(b),
\]
then branch-and-Gauss-sum elimination on that component cannot meet
\(2^{b/3+o(b)}\); close the basis-change/conditioning cubic-phase route for
that encoding/component. Equivalently, for a \(w\)-bit multiplier component
with \(w\approx b\), \(r_*^{\rm lb}=w\) already exceeds \(w/3\) and (for
large \(b\)) \(b/3\).

**Applied to the verified components.** Tables in Sec. 3.4 give exact
\(r_*=w\) for the truncated AND component at \(w=1,2,3,4\) (and full
rectangle \(w=1,2,3\)), with \(r_*>w/3\) in every case:
\[
w=1:\ 1>0.333,\quad
w=2:\ 2>0.667,\quad
w=3:\ 3>1,\quad
w=4:\ 4>1.333.
\]
By restriction monotonicity (17), any full standard multiplier phase that
retains this AND component has \(r_*\ge w\). For a standard width-\(w\)
multiplier with \(w\approx b=\lceil\log_2 n\rceil\), this exceeds \(b/3\);
the stopping rule triggers for that standard multiplier subcircuit. The
monomial cover \(r=w\) gives the same numerical lower bound in the original
basis, but \(r_*\) is the coordinate-free strengthening: it rules out every
invertible linear change/conditioning of the phase variables, not only
coordinate hitting sets.

---

## 6. Caveats and scope

1. **Finite verification, not an all-\(w\) theorem.** Exact \(r_*=w\) is
   proved here for \(w\le4\) (truncated) and \(w\le3\) (full rectangle) by
   matching lower/upper bounds, and verified exhaustively for \(w\le2\).
   No asymptotic family proof for arbitrary \(w\) is claimed; the
   contraction-rank counting bound can in principle be evaluated/derived for
   larger \(w\), but brute-force enumeration of all \(2^{N_w}-1\) contractions
   is exponential in \(N_w\sim w^2/2\). The stopping-rule application to
   production width \(w\approx b\) assumes the same component structure and a
   proof/certificate at that width; it is not an empirical extrapolation
   from \(w\le4\).
2. **Full circuit only lower-bounded.** \(r_*\) of the entire standard
   multiplier phase (including carry constraints and all wires) is not
   computed exactly; only \(r_*\ge w\) via the AND component and
   \(r_*\ge w\) vs monomial cover \(r=3,6,10\) at \(w=2,3,4\). Other
   arithmetic representations, Karatsuba/Toom/NTT/carry-save encodings,
   modular reduction/correction circuits, shared/dependent multipliers,
   nonlinear variable substitutions, or elimination of AND constraints
   before lifting are not covered by the component theorem.
3. **Quantifier over linear changes is real.** \(r_*\) allows all
   \(\mathrm{GL}_N(\mathbb F_2)\) changes and affine translations, and the
   contraction-rank bound is invariant under them. It does not allow
   nonlinear coordinate changes or changing the arithmetic circuit
   architecture; those remain separate research questions. The strict gap
   \(r_*(e_3)=1<r=2\) shows why coordinate-basis vertex-cover arguments
   alone are insufficient and why the invariant formulation matters.
4. **Random controls.** The generic random forms have no planted large
   isotropic subspace, but at tiny \(N\) universal dimension effects limit
   how large \(r_*\) can be (\(N=5\) random forms have \(r_*=1\)); they are
   controls for the exact algorithms and the validity of the rank bound,
   not a hardness proof. The rank-count bound is not tight in general
   (`rand7_0`: \(r_*=3\), lb \(=2\)).
5. **No complexity/DLP claim.** The downstream exact sum computes counts /
   prefix-restricted inverse predicates as in `QUADRATIC_PHASE_OPTION.md`;
   no fixed-target count is equated with recovering \(k\), and no
   \(O(n^{1/3})\) or ECDLP algorithm is claimed. This artifact is a
   negative/obstruction theorem and exact finite verification for reopening
   B of the Priority 9 quadratic-phase audit.

---

## 7. Reproduction and files

Run deterministically (standard library only, Python 3.13.14):
```text
python cubic_phase_basis_toy.py
```
The saved output `cubic_phase_basis_output.txt` records the command,
Python version, all checks/tables, and the internal runtime
(`total runtime: 9.486 s`; wall time is comparable). The script exits 0 and
performs all assertions; deterministic seeds are fixed in the source
(finite-difference seed `20261216`; generic form seeds `1005`, `1006`, `1007`;
basis-change seed `777`).

Deliverables:
- `CUBIC_PHASE_BASIS_OPTION.md` (this document)
- `cubic_phase_basis_toy.py`
- `cubic_phase_basis_output.txt`

No existing workspace files were modified.

## Audit note (`CUBIC_PHASE_BASIS_AUDIT.md`, core theorem/negative stands with corrections)

Verified T_f alternating trilinear, cubic restriction iff T_f|U^3=0, r* min
conditioning codimension under invertible linear changes/basis invariant/r*<=r;
contraction bound correct (alternating even rank, U subset U^{perp_Ba} not rad
B_a, rank<=2t, count2^{N-t}-1<=ell_t); independent finite results r*(e3)=1<2,
controls, trunc2_and29212 subspaces/isotropic counts [1,127,2667,6051,1011,13,0,0]
max dim5 r*=2 max contraction rank4=2t, random controls, truncated w1..4 and
full rectangle w1..3 distributions/LB r*=w. Corrections:
1. Sec3.5 general sub-sum/restriction claim false as stated: extra cubic terms
   inside W can break implication (counterexample T_fw=e123 extra e124,
   U=span{e1,e2,e3+e4}); adding cubic terms can create new isotropic subspaces.
   Repair: require exact restriction T_full|W^3=T_fw; holds for standard
   truncated majority multiplier (only cubic edges on operand bits+AND
   multipliers are operand-AND terms), so standard-circuit r*>=w holds.
   RESEARCH_LOG Sec168 same qualification.
2. Stopping at production width conditional: exact r*=w proved only w<=4
   truncated/w<=3 full; Sec5.3 must require proof/certificate at w~b.
3. Strict-gap wording: r*(e3)=1 below original-basis cover r=2 but not adapted
   basis cover1=r*; correct r*=min_bases r_basis.
4. Runtime saved output8.722s, doc claimed9.486s, temp rerun8.527s/8.892s wall;
   minor wording/accounting. No O(n^(1/3))/ECDLP claim.
