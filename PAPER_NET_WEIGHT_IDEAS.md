# Zhang §3 elliptic-net weights and telescoping: extraction and assessment

Date: 16 Dec 2026
Source: Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time* (16 Dec 2026 preprint), §1.2 and §3; extracted text `ec_dlog_sqrt12_full.txt`. Context: `RESEARCH_LOG.md` Sec. 281, the fixed-\(m=6\), \(B=n^{1/6}\) index-calculus framework, and the exhausted-route records (especially Idea 3, `ELLIPTIC_NETS_DECOMPOSITION_OPTION.md` / `_AUDIT.md`).

**Scope and bottom line.** This note extracts the algebraic content of §3 and asks only whether any of it helps a *practical ordinary prime-field* algorithm with the project's \(O(n^{1/3+o(1)})\) target.

- §3 supplies correct-looking and useful *algebraic bookkeeping*: a regularized multiplication quotient \(C_{b,v}\), and a telescoping weight \(\Omega(v)\) whose support is exactly the relation locus \(R_v=O\), even when intermediate net entries vanish.
- It does **not** give practical membership extraction, bounded point-decomposition search, factor-base or 3SUM/6SUM acceleration, or a cube-root combination with fixed \(m=6\), \(B=n^{1/6}\).
- The reason is not a flaw in the identities. The identities act on *fixed-column* vectors \(v\). They do not supply a way to evaluate a sum over the orbit of candidate vectors or over arbitrary factor-base tuples in less than orbit size. Zhang's own aggregation step is the separate theta/Gaussian machinery of §§5–9, whose cost is large and whose applicability depends on the integer-lattice structure of the scalar digit vector, not on arbitrary factor-base choices.
- The only genuinely reusable primitives are technical: division-free regularization at zeros, and a support-exact weight stable under partial-product zeros. Both are worth retaining as algebraic tools; neither changes the algorithmic obstruction.
- **No \(O(n^{1/3})\) or ECDLP claim is made here.** Zhang's preprint itself is AI-generated, awaits human review, and explicitly predicts no practical crossover.

---

## 1. Precise extraction from §3

### 1.1 Notation and scaling convention

Let \(E\) be a Weierstrass curve over a field \(k\), with affine points \(R_1,\dots,R_s=(x_j,y_j)\). Write
\[
L(x)=a_1x+a_3,\qquad N(x)=x^3+a_2x^2+a_4x+a_6,
\]
so the curve is \(y^2+L(x)y=N(x)\). On the open chart used in §3:

- the \(x_j\) are pairwise distinct;
- \(Z_j:=2y_j+L(x_j)\ne 0\), equivalently \([2]R_j\ne O\);
- the points are admissible (no coincidences or opposites; the hypotheses listed around (3.1)–(3.2)).

For a vector \(v=(v_1,\dots,v_s)\in\mathbb Z^s\), write
\[
R_v:=\sum_{j=1}^s [v_j]R_j,\qquad \|v\|_1=\sum_j|v_j|.
\]
The letter \(n\) is overloaded in the literature. Throughout this note:

- our \(n\approx p\approx |E(\mathbb F_p)|\) is the group/field size of the project's \(O(n^{1/3+o(1)})\) target;
- Zhang's preprint uses \(n\) for the **input/field bit length**, i.e. our \(b=\lceil\log_2 n\rceil\). Thus Zhang's \(a\asymp\sqrt n\) is \(\asymp\sqrt b\), not \(\sqrt n\) in our notation.

This distinction matters when translating Zhang's parameters to \(B=n^{1/6}\).

### 1.2 The rank-\(s\) net \(W_v\) and the zero criterion

For \(v\in\mathbb Z^s\), define
\[
A_j(v)=2v_j^2-v_j\sum_i v_i,\qquad B_{ij}(v)=v_iv_j,\qquad
D_v=\sum_j A_j(v)+\sum_{i<j}B_{ij}(v).
\]
Using a complex uniformisation with local parameter \(z_j\) at \(R_j\), \(\sigma(z)=z+O(z^5)\), \(x=\wp(z)+\text{const}\) and \(2y+L(x)=-\wp'(z)\), §3 fixes the normalization
\[
W_v=\frac{\sigma(\sum_j v_jz_j)}
{\prod_j\sigma(z_j)^{A_j(v)}\prod_{i<j}\sigma(z_i+z_j)^{B_{ij}(v)}}. \tag{3.1}
\]
This is Stange's rank-\(s\) elliptic net. Its normalized boundary values are
\[
W_0=0,\qquad W_{-v}=-W_v,\qquad
W_{e_i}=W_{e_i+e_j}=1\ (i\ne j),\qquad W_{2e_i}=Z_i.
\]
The algebraic definition is made universal over
\[
A=\mathbb Z[a_1,a_2,a_3,a_4,a_6,x_1,\dots,x_s,y_1,\dots,y_s]/
(y_j^2+L(x_j)y_j-N(x_j)),
\]
which is free over the base ring in the squarefree monomials in the \(y_j\). Weights are \(1\) for base indeterminates and \(2\) for each \(y_j\); reducing \(y_j^2\) never increases weighted degree. Lemma 3.1 proves that the characteristic-zero sigma quotient has the corresponding regular specialization in every characteristic.

The key algebraic fact is:

> **Zero criterion (Lemma 3.1, last sentence).** On the stated open set of a smooth specialization,
> \[
> W_v=0\quad\Longleftrightarrow\quad R_v=O.
> \]

The proof uses the confluent determinant formula (3.2): for \(m_i=|v_i|\), \(\epsilon_i=\operatorname{sgn}(v_i)\), \(h_i=\binom{m_i}{2}\), \(u=\sum_i m_i\), take the first \(u\) functions \(f_j\) in pole order at \(O\) and form the confluent matrix of their expansions at \(\epsilon_iR_i\). Then \(W_v\) is a nonzero scalar times the determinant of that matrix, divided by powers of \(Z_i\) and \(x_j-x_i\). Singularity of the matrix is equivalent to a nonzero function in \(L(u[O])\) vanishing with the prescribed multiplicities, i.e. to \(\sum_i[m_i]\epsilon_iR_i=O\). The determinant formula also shows that \(W_v\) is a rational function, not a polynomial, and that its value depends on the whole vector \(v\), not only on the point \(R_v\).

**Pointwise cost of one \(W_v\), before any denominator clearing.** Formula (3.2) uses a confluent matrix of size \(u=\|v\|_1\), built from ordinate power series up to orders \(m_i\). On the open chart \(Z_i\ne0\), \(x_j\ne x_i\), \(E_i=Z_i^2\ne0\), it evaluates \(W_v\in k\) by determinant and series recurrence using \(\operatorname{poly}(s,\|v\|_1,\log p)\) field operations (roughly polynomial in the matrix size \(u\) and the series truncation orders, with no \(D^{H^2}\) expansion). This is an important distinction from the symbolic degree bound below.

### 1.3 Denominator clearing: Lemma 3.1, degree and bit cost

Put
\[
E_j:=Z_j^2=L(x_j)^2+4N(x_j)\in A,\qquad
D:=\prod_{j=1}^s E_j\prod_{1\le i<j\le s}(x_j-x_i)\in A.
\]
Note that \(D\) depends on all columns and vanishes on diagonals, \(2\)-torsion, and \(x_i=x_j\).

> **Lemma 3.1 (quantitative form).** If \(\|v\|_1\le H\) for an integer \(H\ge1\), then
> \[
> D^{H^2}W_v\in A,
> \]
> and its weighted degree is \(O(s^2H^2)\). The proof's explicit bookkeeping gives combined weighted degree at most \(24s^2H^2\).

The denominator-clearing exponent is \(H^2\), **not** linear in \(H\). The proof shows \(E_i^{2h}Z_i^{m_i}\) etc. clear the series denominators; the total exponent of \(D\) can be taken uniformly as \(H^2\). Since \(D\) itself has weighted degree \(O(s^2)\), the content of the lemma is that multiplication by \(D^{H^2}\) clears the rational net without exceeding the same \(O(s^2H^2)\) weighted-degree scale. The bound is sufficient, not claimed minimal.

**What Lemma 3.1 does and does not say.**

1. It is an *existence/regularity and degree* statement for a polynomial representative of \(D^{H^2}W_v\) in the free \(A\)-basis. It permits later proof steps to treat expressions as polynomials and to bound a truncation degree \(K\).
2. It is **not** a sparsity or arithmetic-circuit-size statement. If \(G\) is the weighted-degree bound, a dense expansion has a number of base monomials growing like
   \[
   \binom{5+s+G}{G}\,2^s
   \]
   (at most \(2^s\) squarefree \(y\)-basis terms), before coefficient heights are even counted. At \(G=\Theta(n^{1/3})\) this is exponential in \(n^{1/3}\log n\), far beyond any polynomial-space target. Integer coefficient growth in determinant/recurrence expansions is likewise not controlled by the degree bound alone.
3. It is **not** needed to evaluate a single \(W_v\) at a point on the open chart; (3.2) already gives a rational evaluation with denominators nonzero. The identity matters when one wants a globally regular polynomial expression, or when comparing zero/pole behavior symbolically.
4. After reduction modulo \(p\), any *evaluated* field element has \(O(\log p)\) bits. The blow-up is in the symbolic formula length/degree and in the number of evaluations or interpolation series, not in the bit length of one final residue.

**Concrete degrees at digit-base scales.** Suppose vectors have \(a\) base-\(B\) digits with balanced digits \(|x_j|\le(B-1)/2\). Then \(H=\|v\|_1\le a(B-1)/2\), and the rank is \(s\approx a\) (plus \(O(1)\) target/radix columns). The following table uses the coarse bound \(24s^2H^2\) from the proof; taking \(s=a\) and \(H\approx aB/2\) gives \(24s^2H^2=6a^4B^2\). The last column is the bound, not a measured circuit size.

| digit base \(B\) | \(a\approx\log_B n\) | \(H\approx aB/2\) | clearing exponent \(H^2\) | rank \(s\approx a\) | degree bound \(24s^2H^2\) | at \(n\approx2^{256}\) |
|---|---:|---:|---:|---:|---:|---:|
| \(n^{1/6}\) | 6 | \(3n^{1/6}\) | \(9n^{1/3}\) | 6 | \(7776\,n^{1/3}\) | \(2^{98.3}\) |
| \(n^{1/3}\) | 3 | \(1.5n^{1/3}\) | \(2.25n^{2/3}\) | 3 | \(486\,n^{2/3}\) | \(2^{179.6}\) |
| \(n^{1/2}\) | 2 | \(n^{1/2}\) | \(n\) | 2 | \(96\,n\) | \(2^{262.6}\) |
| \(n\) | 1 | \(n/2\) | \(n^2/4\) | 1 | \(6n^2\) | \(2^{514.6}\) |

At the toy scale \(n\approx107\) (\(p=101\)) with digit base \(B=3\), \(a=5\) and \(H\le5\), the bound already gives \(s=5\), \(H^2=25\), degree \(\le24\cdot25\cdot25=15{,}000\). At \(n=2^{32}\) with \(B\approx41\), \(a=6\), \(H\approx120\), \(H^2=14{,}400\), the degree bound is about \(1.24\times10^7\). At \(n\approx2^{256}\), \(B=n^{1/6}\approx2^{42.67}\).

The \(B=n^{1/6}\) row is the warning for our target: a *single* cleared digit-net weight can already have proof-degree bound of order \(n^{1/3}\) with constant \(7776\), i.e. above the entire \(2^{85.3}\) bit-work budget at 256 bits. This is a degree bound, not a lower bound, and a clever pointwise evaluation avoids expanding it; but it shows why dense algebraic manipulation of these weights is hopeless and why §3 alone gives no practical compression.

**Sparse-relation contrast.** If instead one represents a single candidate six-sum relation by seven columns \(R_1,\dots,R_6,-Q\) and the vector \(v=(1,\dots,1)\), then \(s=7\), \(H=7\), clearing exponent \(H^2=49\), and the coarse degree bound is \(24\cdot49\cdot49=57{,}624\), a constant independent of \(n\) and \(B\). If all \(B\) factor-base columns are written as columns and \(v\) has six nonzero entries, the global bound with \(s=B,H=6\) is \(D^{36B^2}\) and degree \(24\cdot36B^2=864n^{1/3}\), but deleting zero coordinates reduces the net to the rank-6 active subnet with constant exponent \(36\) and degree \(24\cdot36\cdot36=31{,}104\). This is exactly the net/Semaev sign-cover object already audited in Idea 3: tiny per candidate, but one must still decide *which* candidate tuple to test.

### 1.4 The regularized multiplication quotient \(C_{b,v}\)

For odd \(b>0\), write the division polynomial as
\[
\psi_b(x)=\sum_{j=0}^{l_b}c_jx^j,\qquad l_b=\frac{b^2-1}{2},\qquad c_{l_b}=b
\]
over \(\mathbb Z\) before reduction, so each \(c_j\) has base-coefficient degree at most \(b^2-1\). Fix \(e=e_1\) and set
\[
X_v:=x_1W_{2v}-W_{v+e}W_{v-e},
\qquad
C_{b,v}:=\sum_{j=0}^{l_b}c_jX_v^j(W_{2v})^{l_b-j}. \tag{3.5}
\]
Thus \(C_{b,v}\) is the homogeneous degree-\(l_b\) evaluation of \(\psi_b\) at the pair \((X_v,W_{2v})\), with no division.

**Algebraic properties.** The addition identity for the net (Stange's Lemma 4.2) gives, wherever \(R_u,R_v\ne O\) are affine,
\[
W_{u+v}W_{u-v}=(x(R_v)-x(R_u))W_{2u}W_{2v}, \tag{3.3}
\]
and the regular cyclic identity
\[
\sum_{\rm cyc}W_{u+v}W_{u-v}W_{2w}=0. \tag{3.4}
\]
From these and the division-polynomial identity:
\[
W_{bv}=W_v\,C_{b,v},\qquad C_{bc,v}=C_{b,cv}C_{c,v}, \tag{3.6}
\]
\[
W_v=0\quad\Longrightarrow\quad C_{b,v}=b\,X_v^{l_b}. \tag{3.7}
\]
Indeed, when \(W_v\ne0\), the addition identity gives \(X_v=W_{2v}x(R_v)\), so
\(C_{b,v}=W_{2v}^{l_b}\psi_b(x(R_v))\) and \(W_{bv}=W_vC_{b,v}\). At \(W_v=0\), one has \(X_v=-W_{v+e}W_{v-e}\ne0\) by Lemma 3.1, and only the leading term \(j=l_b\) survives in (3.5), giving (3.7). Also \(X_0=1\). The extension of the quotient through the zero set is unique by cancellation in the universal fraction field: for \(v\ne0\), cancel \(W_v\) in \(W_{bv}=W_vC_{b,v}\), and at \(v=0\) use \(C_{b,0}=b\). No inverse of \(b\) is taken; if \(p\mid b\), the polynomial identity and the formula (3.7) still make sense (the leading term becomes zero in \(k\)), which is essential because the telescoping proof only needs the total multiplier \(M\not\equiv0\pmod p\).

**Denominator/degree bound.** Applying Lemma 3.1 to \(v,v\pm e,X_v\), and using the homogeneous degree \(l_b\), §3 states
\[
D^{(H+2)^2b^2}C_{b,v}\in A,
\qquad
\operatorname{wt\,deg}\!\left(D^{(H+2)^2b^2}C_{b,v}\right)
\le 30s^2(H+2)^2b^2. \tag{3.8}
\]
Compared with \(W_v\), the quotient introduces an extra \(b^2\) in both the clearing exponent and the degree bound (and \(H\mapsto H+2\) because of \(v\pm e\)). At chain sizes \(b\approx B\) and \(H\approx B\), this is roughly a \(B^4\) factor overall, e.g. order \(n^{2/3}\) at \(B=n^{1/6}\) if both are \(\asymp B\). Naively evaluating \(C_{b,v}\) from (3.5) uses \(O(b^2)\) multiplications in the field (degree \(l_b\approx b^2/2\)); evaluating the symbolic cleared object is vastly more expensive.

**Assessment of \(C_{b,v}\) as a primitive.** It is a genuine, characteristic-free, division-free regularization: it computes the multiplicative quotient \(W_{bv}/W_v\) through zeros of \(W_v\), avoids dividing by \(W_v\), by net denominators, or by \(b\), and satisfies an exact composition law. Useful places are cancellation-free identities, exceptional-fiber handling, and polynomial formulations that must remain regular where both numerator and denominator vanish. It is **not** a faster way to compute a known division-polynomial multiple or to test a relation: if \(v\) and the columns are known, direct group arithmetic tests \(R_v=O\) without forming \(W_v\) or \(C_{b,v}\); if \(b\) is large, \(C\) carries quadratic size in \(b\). It does not reduce the dimension/number of candidate tuples in decomposition.

### 1.5 Telescoping \(\Omega(v)\) and Proposition 3.2

Let \(M\) be an odd integer, prime to \(p\), annihilating every column point \(R_j\) (i.e. \([M]R_j=O\) for all \(j\)). Choose a chain
\[
0=A_0<A_1<\cdots<A_t=M
\]
of integers with positive odd differences \(b_j=A_{j+1}-A_j\). Put \(e=e_1\). Define
\[
\Omega(v):=\sum_{j=0}^{t-1} C_{b_j,v}\,
W_{(A_{j+1}+A_j)v+2e}
\prod_{\substack{0\le h\le t\\h\ne j,j+1}}W_{2A_hv+e}. \tag{3.9}
\]
Then §3 proves the regular identity
\[
\Omega(v)=C_{M,v}\,W_{Mv+2e}\prod_{h=1}^{t-1}W_{2A_hv+e}, \tag{3.10}
\]
without assuming the partial products are nonzero.

**Why it telescopes.** Write \(p_j=W_{2A_jv+e}\) and \(q_j=W_{A_jv+2e}W_{A_jv}\). Using (3.4) on \((A_{j+1}v+e,A_jv+e,e)\) gives
\[
q_{j+1}p_j-q_jp_{j+1}=W_{b_jv}\,W_{(A_{j+1}+A_j)v+2e}.
\]
Multiplying by \(\prod_{h\ne j,j+1}p_h\) and summing over \(j=0,\dots,t-1\) telescopes to
\(q_t\prod_{h\ne t}p_h-q_0\prod_{h\ne0}p_h\). Here \(q_0=0\) because \(W_0=0\), \(p_0=W_e=1\), and \(q_t=W_{Mv+2e}W_{Mv}=W_{Mv+2e}W_vC_{M,v}\). Substituting \(W_{b_jv}=W_vC_{b_j,v}\) and cancelling the common factor \(W_v\) in the universal fraction field yields (3.10). At \(v=0\) one uses \(\sum_jb_j=M\). No division by any \(p_h\), \(p_j\), or \(W_v\) is performed. Even if some intermediate \(p_h=0\), both sides are polynomial/rational expressions and the equality persists; an approach that divided partial products by \(p_h\) would fail at exactly these points.

**Exact support under the annihilation hypothesis.** Assume the open-chart admissibility hypotheses and that \(M\) annihilates all columns. Then:
\[
\boxed{\ \Omega(v)\ne0\quad\Longleftrightarrow\quad R_v=O.\ }
\]
Proof sketch from (3.10):

- If \(R_v=O\), then \(W_v=0\), so (3.7) gives \(C_{M,v}=M X_v^{l_M}\). Since \(M\not\equiv0\pmod p\) and \(X_v\ne0\), this is nonzero. Also \(R_{Mv+2e}=[M]R_v+2R_1=2R_1\ne O\), so \(W_{Mv+2e}\ne0\) by Lemma 3.1. Likewise \(R_{2A_hv+e}=[A_hM]R_v+R_1=R_1\ne O\), so every interior \(W_{2A_hv+e}\ne0\). Hence the right side of (3.10), and therefore \(\Omega(v)\), is nonzero. (At \(v=0\), \(\Omega(0)=MZ_1\ne0\).)
- If \(R_v\ne O\), then \(W_v\ne0\) while \(R_{Mv}=[M]R_v=O\), so \(W_{Mv}=0\). From \(W_{Mv}=W_vC_{M,v}\), one gets \(C_{M,v}=0\). The right side of (3.10) is therefore \(0\), so \(\Omega(v)=0\).

The weight is a **support indicator up to a nonzero value**, not a uniform \(1\)-indicator: \(\Omega(v)\) can take different nonzero values at different vectors representing the same group element (the preprint's Example 3.3 explicitly notes this). Consequently, summing \(\Omega(v)\) over several solutions can cancel; isolation of one solution per sphere is what makes a nonzero sum a witness in §4.

**Evaluation complexity of \(\Omega\).** This is much larger than for one \(W_v\). Formula (3.9) has \(t\) terms, each with \(O(t)\) net factors and one regularized quotient. Clearing denominators via Lemma 3.1 and (3.8) involves net indices as large as \((A_{j+1}+A_j)v+2e\), with norm \(O(MH)\), producing factors \(D^{O(M^2H^2)}\), plus quotient factors with \((H+2)^2b_j^2\). When \(M\asymp n\) (the odd primary order of a prime-order curve), any dense cleared representative has degree at least quadratic in \(M\), utterly infeasible. Even pointwise, the chain formula evaluates at large indices \(A_jv\) and may be more expensive than directly testing \(R_v=O\) by group arithmetic. In Zhang's application, \(M\) is large but the chain radix \(Y\) is chosen so that there are \(d\) short digits; the actual sum is not evaluated by listing \(\Omega(v)\) for every \(v\), but by the analytic theta method of §§5–9.

---

## 2. Assessment for the practical \(O(n^{1/3+o(1)})\) goal

### 2.1 Single-weight identities versus orbit aggregation

The decisive distinction is:

- **Fixed columns and one vector \(v\):** \(W_v=0\) is equivalent to the group relation \(R_v=O\); \(C_{b,v}\) gives a regular quotient; \(\Omega(v)\) gives a nonzero witness precisely on the relation. Pointwise evaluation can be done algebraically or by group arithmetic.
- **Search over many candidate vectors or many candidate point tuples:** one must sum, compare, or isolate witnesses over a huge candidate set. The identities of §3 do not reduce that set. Every term of \(\Omega\) still refers to the same vector \(v\); there is no orthogonal/separable kernel that lets one sum over candidate choices cheaply.

In Zhang's §4.2, the candidate set is a *sphere of integer digit vectors* representing a scalar \(i\) in a fixed base \(B\). The scalar is encoded in a vector \(v\) relative to columns that are multiples of \(P\) (plus radix multiples), so \(W_v=0\) tests \(iP=Q\). The sum of \(\Omega(v)\) over a sphere has a special algebraic structure because \(v\) enters linearly in the columns' integer exponents and quadratically through theta norms. Sections 5–9 exploit exactly this: one common degeneration to a nodal curve over the input field, Tate theta expansions with quadratic exponents, rational common weights for redundant digits, late division modulo a prime power, auxiliary-prime reconstruction, damped congruences, and lattice Gaussian summation over affine intervals.

That evaluator is **already a specialized theta/Gaussian/lattice-sum engine**, not a consequence of §3. The preprint's cost estimate is (with \(b=\log_2 n\) in our notation; Zhang's \(n=b\))
\[
T\le D^*\bigl(Y^{10}+Y^6 b^{d/2}\bigr),
\]
where \(a\asymp\sqrt b\), \(d\asymp\sqrt{12b/\log_2 b}\), \(g=\lceil a/d\rceil\), \(B\asymp2^{b/a}\), \(Y=B^g\asymp2^{b/d}\), and \(D^*=2^{O(\sqrt b)}\) absorbs side factors under those parameter choices. Optimizing gives the claimed exponent \(\sqrt{12}\sqrt{b\log_2 b}\). At \(b=256\), Zhang's rule gives \(a=16,d=20,g=1,B=Y=65537\), \(Y^2\approx2^{32}\), and the bound exponent is already about \(\sqrt{12}\sqrt{256\cdot8}\approx156.8\) bits **before** the \(D^*\) overhead; coefficient arrays of length \(K\ge4Y^2\) and \(D^*Y^2\) node calls are far beyond practical storage/time. In other words, evaluating the sphere sum is not a small post-processing step on top of §3; it is a heavy analytic algorithm with its own cost, and §3 alone gives none of it.

### 2.2 (a) Practical membership/extraction?

**Negative for the project's target.**

- For a single known vector \(v\), membership \(R_v=O\) is already an \(O(\log\|v\|_\infty)\) group scalar-multiplication test. The net criterion \(W_v=0\) and the weight \(\Omega(v)\ne0\) are algebraic reformulations of the same group relation, not a faster decision procedure. Evaluating \(W_v\) via (3.2) costs at least a confluent determinant of size \(\|v\|_1\); evaluating \(\Omega(v)\) costs more.
- For extraction in Zhang's sphere method, §3 supplies only the summand weights. The actual extraction/isolation relies on §4's balanced-digit shortest-vector lemma and a search over many centers \(C=AB^{k_0}\), squared lengths \(J\), then prefix fixing. The number of sphere queries is polynomial in \(B\) (and is absorbed into \(D^*\) in Zhang's \(L[1/2]\) parameter regime because \(B\asymp2^{\sqrt b}\)), but it is not a constant-size practical membership test. At the naive digit base \(B=n^{1/6}\), setting \(a=6\) gives \(Y=B\), \(Y^{10}=n^{5/3}\) and \(Y^6b^3=n b^3\) in the same bound; at 256 bits that is roughly \(2^{427}\), far worse than rho and nowhere near cube-root.
- For bounded point decomposition, membership of a candidate six-tuple is again direct group addition. The index-calculus problem is not *verifying* a candidate relation but *finding* one among \(B^6=n\) tuples (or \(B^3=n^{1/2}\) MITM states). A nonzero weight does not provide a witness location.

The one subtlety is that \(\Omega\) is nonzero rather than zero on relations; one could enforce relation existence algebraically by adding a variable \(u\) and equation \(u\Omega(v)=1\). This is a regularized membership certificate, but it does not shorten extraction: the equation has degree at least quadratic in the annihilator \(M\) and the vector norm, and in a bounded-decomposition system the columns are variable points for which a common small annihilator \(M\) is unavailable. It is therefore not a useful replacement for direct verification.

### 2.3 (b) Bounded point decomposition / relation search?

**Negative.** Consider the fixed \(m=6\) relation problem: find six factor-base points (up to signs) summing to a target \(R\), i.e.
\(P_1+\cdots+P_6=R\). Taking columns \(R_1,\dots,R_6,-R\) and \(v=(1,\dots,1)\) gives rank \(s=7\), \(H=7\), and \(W_v=0\iff P_1+\cdots+P_6=R\) on the admissible open chart.

What can be said about this object?

1. **Per candidate it is small.** The confluent determinant has rank 7; its cleared degree bound is constant (\(57{,}624\) by the coarse bound, actual determinant far smaller). On the full coordinate cover, the all-ones net numerator is a compact determinant. This matches Idea 3's positive observation for ranks 3 and 4.
2. **It is not a new x-only or lower-degree decomposition equation.** On the sign cover \(E^r\to(\mathbb P^1)^r\), the net numerator is a factor whose sign-class norm restores the Semaev polynomial up to a Vandermonde power. Idea 3 verified
   \[
   \prod_{\text{sign classes}}N_3=V_3^2S_3,\qquad
   \prod_{\text{sign classes}}N_4=V_4^4S_4,
   \]
   and the same divisor/norm mechanism extends to \(r=7\). Eliminating the \(y_i\) signs costs the \(2^{r-1}=64\) conjugates and restores \(S_7\); keeping the \(y_i\) costs six extra variables and curve equations. The saturated net system was already equal-or-worse than direct Semaev in sparse F4 at \(k=3\) (rank 4); rank 7 cannot beat the Semaev relation by a new degree/sparsity mechanism. It is untested numerically at \(r=7\), but the algebraic reduction to the already-exhausted sign-cover/Semaev object, not a new degree bound, is the relevant obstruction.
3. **Telescoping \(\Omega\) does not turn a candidate test into a decomposition algorithm.** To use \(\Omega(v)\) with \(v=(1,\dots,1)\) on variable columns would require \(M\) annihilating all column points \(P_1,\dots,P_6,-R\). For a prime-order curve \(M\asymp n\), making the chain length \(\Theta(\log n)\) and the cleared degrees at least quadratic in \(M\). If one restricted columns to a small torsion subgroup \(E[M]\) to keep \(M\) small, that subgroup has only \(\Theta(M^2)\) points, cannot contain a large arbitrary factor-base subset plus a generic target \(Q+[j]P\), and does not model the full group. Thus \(\Omega\) is unusable as the defining relation equation for variable factor-base points.
4. **Aggregating \(\Omega\) over the \(B^6\) choices has no available structure.** If the six summands range over an arbitrary factor base \(S\) of \(B\) points, their \(x\)-coordinates form an unstructured discrete subset of \(\mathbb F_p\). The theta expansion of §§5–9 requires the summation variables to be integer lattice coordinates (digits or angles) with quadratic norms and affine interval constraints; “each column is one of the elements of \(S\)” is a non-quadratic combinatorial constraint, so no Gaussian sum compresses the \(B^6\)-element orbit. If instead one chooses columns along a scalar progression \(P,[B]P,\dots\), one is back to Zhang's direct scalar search, not six independent factor-base summands, and the degree table above shows the cost at \(B=n^{1/6}\) is \(n^{1/3}\) per algebraically cleared digit weight, with the aggregation cost still much larger.

**Size accounting for \(m=6, B=n^{1/6}\):**

- Number of ordered six-tuples: \(B^6=n\); quotient by signs/permutations and distinctness is a constant factor for fixed \(m=6\), still \(\Theta(n)\).
- Expected number of true decompositions per random target: \(\Theta(B^6/n)=\Theta(1)\) (the critical regime; \(m=5\) would be rare, which is why \(m=6\) is used).
- Generic 6SUM/MITM: store/sort or hash 3-sums, \(B^3=n^{1/2}\) states/probes; known full-table/early-stop exponent baselines for fixed \(m=6\) are above rho, with no cube-root gain.
- Target cube-root budget: total relations \(\Theta(B)\) and total work \(O(B^2)=O(n^{1/3})\), so per-target work must be \(O(B^{1+o(1)})=O(n^{1/6+o(1)})\), far below \(B^3\).
- Single candidate net weight: rank 7, \(H=7\), degree bound 57,624 (constant). Thus the net is no obstacle per tuple; the obstacle is *locating the tuple*. §3 does not reduce the \(\Theta(n)\) candidate pool or the \(B^3\) MITM barrier.

### 2.4 (c) Factor-base or 3SUM/6SUM acceleration?

**No acceleration found; structural reasons.**

- \(\Omega(v)\) and \(W_v\) are nonlinear rational/product expressions in all columns. Products such as \(W_{(A_{j+1}+A_j)v+2e}\prod_h W_{2A_hv+e}\) couple all coordinates and quotient powers; they do not factor as \(f_1(v_1)\cdots f_6(v_6)\) or as a convolution kernel \(K(\sum P_i)\). Exact zero-sum counting via FFT/convolution needs a function of the sum alone; \(W_v\) is a function of the index and all point coordinates, and its theta representation is multiplicative in column parameters, not a sparse additive character on \(E(\mathbb F_p)\).
- Choosing a progression factor base degenerates the decomposition to an integer interval equation and does not cover arbitrary target logs; choosing an unstructured factor base destroys the only lattice structure that makes Zhang's theta/Gaussian aggregation work. This is the same dichotomy already recorded in the interval/factor-base and 3SUM/6SUM probes.
- The annihilator \(M\) in Proposition 3.2 is just the odd primary order of the subgroup after removing \(2\) and \(p\) powers. It is the standard Pohlig–Hellman/order setup, not a new small-torsion projection. The torsion-map/Frobenius-torsion probes found no useful extraction from torsion division data; §3 does not change that.
- Zero-support weights are a global algebraic certifier, not a data-structure accelerator. A 3SUM/3SUM-Indexing/6SUM speedup would require a new way to batch the nonlinear weight over candidate pairs/triples (or a new convolution representation), which §3 does not provide. Known blockers—linear-space 3SUM-Indexing, sub-\(B^3\) single-target 6SUM, split-algebra norm requiring \(B^4\) pairs, shared eliminant degree \(\Theta(n)\)—remain intact.

### 2.5 (d) Cube-root algorithm combined with fixed \(m=6\), \(B=n^{1/6}\)?

**No viable combination; negative verdict.**

There are two distinct ways one might try to combine §3 with the framework, and both fail for different reasons:

1. **Use \(W_v\) or \(\Omega(v)\) as the relation oracle in the fixed \(m=6\) index calculus.** This gives a rank-7 (or active-rank-6) net on each candidate factor-base tuple. It replaces group-sum verification with an equivalent algebraic zero/nonzero test, but does not find candidates faster than enumerating \(B^6\) or performing \(B^3\) MITM. Factor-base size remains \(B=n^{1/6}\), relation count \(B\), linear algebra \(B^2=n^{1/3}\); relation search remains at least generic 6SUM cost, not \(B^{1+o(1)}\) per target. There is no new small-rank *net for point relations* beyond the sign-cover factor of Semaev already tested. The fixed \(m=6\) bottleneck (structured unit test / 3SUM-Indexing-like pair-sum test / sub-\(B^3\) 6SUM) is untouched.

2. **Use Zhang's own scalar sphere method with digit base tuned to \(B=n^{1/6}\).** This is not the \(m=6\) factor-base framework; it directly searches for the scalar \(i\) with \([i]P=Q\). In Zhang's notation, choosing digit base \(B=2^{b/a}=n^{1/6}\) forces \(a=6\). The chain radix \(Y\ge B\) then has at most \(d\le6\) base-\(Y\) digits if \(Y=B^g\), so \(g=1,d=6,Y=B\), giving
   \[
   Y^{10}=B^{10}=n^{5/3},\qquad
   Y^6b^{d/2}=n\,b^3
   \]
   in the §10 bound (at 256 bits, \(2^{426.7}\) and \(2^{280}\) respectively before \(D^*\)). Even decoupling the chain radix from the digit base only recovers Zhang's \(L[1/2]\) trade-off: optimizing the chain radix at \(b=256\) gives roughly \(2^{157}\) operations before \(D^*\), above rho's \(2^{128}\) and astronomically above any practical target. The polynomial-in-\(B\) query count and \(2^{\text{columns}}\) branch count are also not practical. Thus the scalar net/sphere method is not a practical cube-root route at \(B=n^{1/6}\).

3. **Use \(C_{b,v}\) to regularize a quotient in a polynomial-system decomposition.** As noted, \(\Omega\) would need a common small annihilator \(M\) for variable columns; no such \(M\) exists for arbitrary factor-base points. Adding \(u\Omega(v)=1\) creates a high-degree equation and a saturation-like variable, exactly the cost that made Idea 3's saturated systems worse. There is no degree drop or component reduction relative to Semaev/net equations.

No parameter choice in §3 plus the fixed \(m=6\) framework yields per-target \(B^{1+o(1)}\) work, and no claim of an \(O(n^{1/3})\) ECDLP algorithm is made.

---

## 3. Genuinely reusable primitives and the smallest falsifiable tests

### 3.1 What is genuinely new or reusable

Three pieces survive as mathematical primitives, with qualifications:

1. **Division-free regularized quotient \(C_{b,v}\).** The homogenized expression (3.5) extends \(W_{bv}/W_v\) through zeros of \(W_v\), satisfies \(W_{bv}=W_vC_{b,v}\) and \(C_{bc,v}=C_{b,cv}C_{c,v}\), and evaluates at a zero to \(bX_v^{l_b}\) without dividing by \(W_v\) or \(b\). This is a clean characteristic-independent algebraic regularization. It may be useful in cancellation-free formulas, net recurrences near torsion, or algebraic systems that must stay regular on exceptional loci. It is not an algorithmic accelerator for finding relations.

2. **Telescoping weight \(\Omega(v)\) with exact support and partial-product-zero immunity.** Formula (3.9)–(3.10) packages a long multiplier chain into a regular expression nonzero precisely on \(R_v=O\) (given \(M\) annihilates all columns), even when intermediate \(W_{2A_hv+e}\) vanish. The trick of multiplying difference identities by all *other* \(p_h\) and telescoping without dividing by \(p_h\) is reusable as an algebraic identity and as a source of support-exact weights in finite-field sums. Its limitations are equally clear: the weight is nonzero-valued rather than normalized to \(1\); values can depend on the vector; cancellations are possible when several solutions lie in one sum; and a common annihilator \(M\) is required.

3. **Regular zero-support witness without division.** Because \(\Omega(v)\ne0\) is the relation condition, it gives an algebraic “nonzero witness” on the solution locus rather than an equation that vanishes there. This is a potentially useful formal device for counting or certifying solutions in characteristic \(p\), especially in small characteristics where division by \(2\) or by factors of \(M\) is dangerous. It does not give a sublinear zero test or a lower-degree decomposition equation, and it does not replace group arithmetic for a known \(v\).

What is **not** new: the relation \(R_v=O\iff W_v=0\) itself, the division polynomials/EDS, the sign-cover norm collapse to Semaev, Pohlig–Hellman primary decomposition via the annihilator \(M\), and the general rational-identity/denominator-clearing pattern already seen in the rational-residual and related probes. None of these yields a new point-decomposition oracle.

### 3.2 Smallest falsifiable algebraic toy (low cost, likely passes)

**Purpose.** Verify that the precise regularized identities—not just the zero criterion—hold in small characteristic and at zeros of intermediate products, and that the support claim has no hidden exception.

**Fixture.** Use one of:

- the preprint's tiny rank-1 example \(E/\mathbb F_{13}:y^2=x^3+x+1\), \(P=(4,2)\) of order \(9\) (endpoints \(0,1,4,9\)); or
- a rank-2/3 toy over \(\mathbb F_{101}\) with known curve order \(107\) (e.g. reuse the T101 fixture data from `elliptic_nets_decomposition_toy.py` but do not modify it).

**Checks.**

1. Generate \(W_v\) by Stange's recurrence and/or the confluent formula (3.2) over a box of vectors \(v\).
2. Compute \(X_v\), \(C_{b,v}\) from (3.5) for several odd \(b\) (including a \(b\equiv0\pmod p\) control on a larger prime or a multiple of \(p\)), and check \(W_{bv}=W_vC_{b,v}\), composition, and \(C_{b,v}=bX_v^{l_b}\) whenever \(W_v=0\).
3. Let \(M\) be an odd multiple of the common point orders, choose a chain \(0=A_0<\cdots<A_t=M\), and verify (3.10) and \(\Omega(v)\ne0\iff R_v=O\) across the box. Include at least one vector for which an intermediate \(W_{2A_hv+e}=0\) and one with \(R_v=O\); check the non-solutions are zero and solution values are nonzero and may vary.
4. **Controls:** (a) replace \(M\) by a non-annihilating integer: support must fail; (b) reorder/change the chain: identity and support must persist; (c) test a vector outside the open chart (repeated \(x\), \(Z_i=0\)) to document where the clean equivalence is not asserted; (d) run over a prime dividing one \(b_j\) to verify the sum-at-\(v=0\)/leading-term handling.

**Cost/stopping.** A rank-1/2 box with \(O(10^3)\) entries is milliseconds to seconds in Python; rank-3 T101 box is modest (the existing net toy already did thousands of recurrence checks in seconds). Stop if any identity fails (it would invalidate use of \(C\) or \(\Omega\) in that characteristic); if all pass, record only as algebraic validation—this toy is **not** an algorithmic speedup test and does not support any ECDLP claim.

### 3.3 Smallest falsifiable algorithmic toy (the meaningful negative test)

**Hypothesis to falsify.** “A batched net/\(\Omega\)-weight method can find or extract an \(m=6\) bounded factor-base decomposition in \(o(B^3)\) field operations per target (with at most \(B^{2+o(1)}\)-size preprocessing), or can evaluate a sum over candidate columns in less than full-orbit/MITM work.”

**Fixture and parameters.** Use a small prime-order curve over \(\mathbb F_p\) with \(p\approx10^2\)–\(10^3\) and a factor base \(S\) of size \(B=3,4,5\) (six summands; \(B^6=729\)–\(15{,}625\), 3+3 MITM \(B^3=27\)–\(125\)). Include planted targets with exactly one verified 6-sum, targets with zero, and targets with multiple decompositions (to expose \(\Omega\)-sum cancellation). Use the same T101/T211/T1009 toy curves as existing fixtures.

**Measurements (all deterministic counts, not wall clock alone).**

1. Exact number of ordered/unordered 6-tuples satisfying the relation (brute force), with witness replay.
2. Cost of direct group-sum enumeration versus rank-7 net determinant \(W_v\) evaluation versus \(\Omega(v)\) evaluation, counting field multiplications/additions and inversions. Predicted: per-candidate net/\(\Omega\) cost is at least direct group arithmetic, and shared preprocessing of net boundary values does not reduce the number of candidate tuples below MITM work.
3. Baseline 3+3 MITM: table construction \(B^3\), per-target probes \(B^3\), witness extraction; compare against any proposed “sphere sum” or “prefix weight” computation. Check whether any proposed batch/sphere routine actually returns the nonzero witness on the planted target and zero on the no-relation target (a strict control: a sum over a sphere containing two solutions may cancel and must be flagged).
4. For the scalar-digit variant, compute exact degree/clearing exponents for \(B=3\) and a toy finite field at which the net can be evaluated, and verify the observed algebraic degree growth matches \(24s^2H^2\)/at least quadratic \(H^2\) blocks; this tests the size model behind the tables above.

**Cost/stopping.** An optimized Python brute-force + MITM on these sizes should run in under a minute and a few MB; cap at e.g. 60 s and fixed deterministic seeds. **Stop negative** if no method beats the MITM/group-sum operation-count baseline by a factor growing with \(B\), or if the only “summed” method requires enumerating \(\Theta(B^6)\) or \(\Theta(B^3)\) candidates; **stop positive only** if a genuinely new batched/sphere evaluation is exhibited that (i) is not already Zhang's theta/Gaussian algorithm, (ii) uses only the arbitrary factor-base set (no scalar progression), and (iii) returns a verified witness with operation count \(o(B^3)\) in this toy and an explicit scalable cost formula. Given the analysis above, the expected outcome is negative; the toy is proposed mainly to close the “maybe batched weights help” question cheaply.

**Smallest theorem/claim worth recording.** A conditional/exact obstruction statement rather than a new algorithm: *On the admissible open chart, for arbitrary factor-base columns, \(\Omega(v)\) is supported exactly on relations, but its cleared degree/denominator exponents grow at least as \(s^2H^2\) and \(s^2H^2b^2\) for \(W_v,C_{b,v}\); for six-summand candidates the per-tuple object is the rank-7 sign-cover factor whose norm is Semaev \(S_7\), so any \(\Omega\)-based algebraic solver inherits the saturated-net/Semaev complexity already measured as worse. Fast aggregation requires lattice structure in the column/index family, which arbitrary factor-base columns lack.* Proving a formal query lower bound from this would be a substantial new result; it is not claimed here.

---

## 4. Overlap with exhausted routes

| Prior route | Relation to Zhang §3 | Consequence |
|---|---|---|
| **Idea 3: elliptic nets/Ward nets for decomposition** (`ELLIPTIC_NETS_DECOMPOSITION_OPTION.md`, `_AUDIT.md`, Fresh-20 #3) | §3's \(W_v\) is the same Stange net. Its all-ones numerator on the point cover is the sign-cover determinant; sign-class norm restores Semaev up to Vandermonde. Idea 3 already verified ranks 3–4 and tested saturated/unsaturated net systems vs direct Semaev in sparse F4, finding equal-or-worse and timeout cases. Rank-7 \(m=6\) inherits the norm/Semaev equivalence structurally; no new x-only relation. | Exhausted as a lower-degree/sparsity decomposition route. \(C_{b,v}\) does not repair saturation without adding high-degree or extra variables. |
| **Semaev / bounded decomposition / 3SUM-6SUM barriers** | With columns \(P_1,\dots,P_6,-Q\) and \(v=(1,\dots,1)\), \(W_v=0\) is exactly the Semaev-type relation on the sign cover; \(\Omega(v)\ne0\) is its regular complement. | No improvement to \(S_7\), F4 size, pair-sum norm \(B^4\), or the missing structured unit/6SUM test; fixed \(m=6,B=n^{1/6}\) target remains blocked at generic \(B^3\)/exponent \(>1/2\). |
| **Torsion maps / primary decomposition / Frobenius torsion factors** | \(M\) in Proposition 3.2 is the odd primary annihilator of the columns; it is the standard Pohlig–Hellman/order-stage subgroup decomposition. The theta method uses large multiples \([A_j]\) of the columns, not extra small torsion structure. | No new torsion projection or extraction: \(M\)-annihilation is already known, and small-torsion restriction would reduce the available subgroup to \(E[M]\) with too few points. No overlap with the failed torsion-digit / Frobenius-factor routes that gives hope. |
| **Rational residual / rational identities and denominator clearing** (`RESIDUAL_COLLISION_SEARCH_OPTION.md`, etc.) | \(C_{b,v}\) and \(\Omega(v)\) are rational identities regularized by clearing/cancelling net denominators; they avoid division at zeros but do not construct a new low-complexity rational map \(f(P)\) or a low-collision residual. The theta degeneration is a global analytic identity, not a per-point residual map. | No new residual collision-energy gain; the algebraic tricks do not translate into a cheaper sampling/inversion function. |
| **Zhang §§4–9 evaluator** | §3 supplies the weights; §4 isolates a unique solution by balanced digits/spheres; §§5–9 (Tate theta, rational weights, p-adic interpolation, Gaussian sums) do the actual aggregation. | The evaluator is heavy and special-purpose; at 256 bits its own bound is already \(>2^{128}\) before hidden factors, and its applicability requires integer digit-lattice structure. It is not a practical ordinary prime-field cube-root engine or a drop-in relation oracle for \(m=6\). |

---

## 5. Final verdict

**Strongest usable ideas:** only two technical algebraic primitives survive:

1. the division-free regularized quotient \(C_{b,v}\), which extends \(W_{bv}/W_v\) across zeros and satisfies an exact composition law; and
2. the telescoping weight \(\Omega(v)\), which gives a regular support-exact nonzero witness on \(R_v=O\) and is robust to vanishing intermediate products.

They are valid algebraic constructions worth citing/using in cancellation-free net formulas and exact finite-field identities. **They do not yield** practical membership/extraction, bounded point decomposition/relation search, factor-base or 3SUM/6SUM acceleration, or a cube-root combination with the fixed \(m=6\), \(B=n^{1/6}\) framework. The per-candidate net is small (a sign-cover factor of Semaev); the obstruction is the \(\Theta(B^6)\) pool / \(B^3\) MITM / missing structured aggregation, which §3 leaves untouched. At \(B=n^{1/6}\), a scalar-digit net can already have proof-degree bound \(\Theta(n^{1/3})\); at 256 bits its constant is \(7776n^{1/3}\approx2^{98.3}\). Zhang's actual aggregation is the separate theta/Gaussian machinery, not a cheap net-evaluation shortcut, and remains far from practical.

**Status:** negative for the project's practical \(O(n^{1/3+o(1)})\) objective; algebraic identities confirmed conceptually, no algorithmic claim. **No \(O(n^{1/3})\) or ECDLP claim is made.**
