# Degree-branching frontier for the adaptive-coordinate lower bound

**Idea 15 (FRESH_20_RESEARCH_IDEAS_20261216) — analysis of the verified Codex8 Sec. 2 bound.**

**Files delivered:** `DEGREE_BRANCHING_FRONTIER_OPTION.md` (this analysis),
`degree_branching_frontier_toy.py`, `degree_branching_frontier_output.txt`.
No existing workspace file was modified.  The deterministic stdlib-only script
ran in **0.061 s** (script timer; far below 2 min), all assertions passed, and
its full output is saved.  No `O(n^(1/3))` or ECDLP claim is made.

---

## 0. Verdict and headline formulas

Restating the verified proposition of `ADAPTIVE_COMPARISON_BOUND_VERIFY.md`
(which formalizes and proves Codex8 Sec. 2), for uniform target scalar
\(k\in\mathbb Z_n\), \(P=P_k=[k]G\):

\[
\boxed{\;
P_{\mathrm{success}}\le
\frac{M}{n}+\frac{LD}{n}+
\frac{L(2\sqrt p+1)DB^{h+r}\sqrt M}{n},\qquad
L=2^h,\quad B=4+2\ln p,\quad D<p,
\;}
\tag{1}
\]

with \(p=n^{1+o(1)}\), natural logarithm, \(h\) tree depth, \(r\) maximum
number of canonical-lift output terms, \(M\le n\) maximum fixed residual
candidate-set size, and \(D\) the maximum root-to-leaf path sum of
\(\deg_\infty\) of all comparison and output-lifted rational functions.
Define

\[
K:=LDB^{h+r}=n^{s+o(1)},\qquad
K_{\rm full}:=(2\sqrt p+1)K=n^{s+1/2+o(1)},\qquad
M=n^{c+o(1)},\quad c\in[0,1].
\tag{2}
\]

Then the three terms of (1) have exponents

\[
e_M=c-1,\qquad
e_D=\log_n(LD)-1\le s-1,\qquad
e_K=s+\tfrac c2-\tfrac12+o(1).
\tag{3}
\]

**Dominance.**  For all \(c\in[0,1]\) and \(s\ge0\),
\[
e_K-e_M=s+\tfrac{1-c}{2}\ge0,\qquad
e_K-e_D=(s-\log_n LD)+\tfrac12+\tfrac c2>0.
\]
The first difference vanishes only at \((c,s)=(1,0)\) (and even there the
KS constant \(2\sqrt p+1\) makes the main term larger than \(M/n\)).  Hence
the **main KS term dominates** on the entire non-vacuous domain, and

\[
\boxed{\;
P_{\mathrm{success}}\le n^{-\delta_{\rm bg}(c,s)+o(1)},\qquad
\delta_{\rm bg}(c,s):=\frac12-s-\frac c2,\qquad
P_{\mathrm{success}}\le n^{-\delta}\ \text{ for any }\delta<\delta_{\rm bg}.
\;}
\tag{4}
\]

(At \(\delta=\delta_{\rm bg}\) the bound is \(n^{-\delta+o(1)}\); for
\(\delta>0\) this still tends to \(0\), and implies \(P\le n^{-\delta'}\) for
every \(\delta'<\delta\).  If \(\delta_{\rm bg}\le0\) the bound is \(n^{o(1)}\)
or larger and is capped at 1, so it gives no exclusion.)

**Frontier formulas (all verified symbolically on a \(13\times13\) rational
grid in the script):**

* **Target \(P_{\rm success}\le n^{-\delta}\)** (\(\delta>0\)):
  \[
  c+2s\le 1-2\delta
  \quad\Longleftrightarrow\quad
  s\le \frac{1-c}{2}-\delta
  \quad\Longleftrightarrow\quad
  K\le n^{1/2-c/2-\delta+o(1)},\quad
  K_{\rm full}\le n^{1-c/2-\delta+o(1)}.
  \tag{5}
  \]
* **Constant success excluded** (some fixed \(\delta>0\); e.g.
  \(P_{\rm success}\ge\Omega(1)\) along a sequence):
  \[
  \delta_{\rm bg}(c,s)>0
  \quad\Longleftrightarrow\quad
  c+2s<1
  \quad\Longleftrightarrow\quad
  K<n^{(1-c)/2-o(1)}.
  \tag{6}
  \]
  The boundary \(c+2s=1\) only gives \(P\le n^{o(1)}\) (capped at 1), not
  exclusion.
* **Optimum over \(M\) / balance point.**  The RHS of (1) is strictly
  increasing in \(M\):
  \[
  \frac{\partial}{\partial M}\left(\frac{M+K_{\rm full}\sqrt M}{n}\right)
  =\frac1n+\frac{K_{\rm full}}{2n\sqrt M}>0.
  \]
  Thus the best bound over \(M\in[1,n]\) is at **\(M=1\)**:
  \(\delta_{\max}(s)=\tfrac12-s\) (non-vacuous iff \(s<\tfrac12\)).
  Balancing the two terms \(M/n=K_{\rm full}\sqrt M/n\) gives
  \[
  \boxed{\;M_{\rm bal}=K_{\rm full}^2=(2\sqrt p+1)^2K^2=n^{1+2s+o(1)},\qquad
  P_{\rm bal}\approx\frac{2K_{\rm full}^2}{n}=\Theta(n^{2s+o(1)}).\;}
  \tag{7}
  \]
  In \(c\)-coordinates \(c_{\rm bal}=1+2s\ge1\); for \(c<1\) the main term
  strictly dominates and \(M/n\) never catches it.  So the crossover lies at
  or beyond the trivial edge \(M\asymp n\); if one defines
  \(K=K_{\rm full}\) (absorbing \(2\sqrt p+1\)), this is the familiar
  \(M_{\rm bal}=K^2,\ P_{\rm bal}\approx K^2/n\), but here the hidden
  \(\sqrt p=n^{1/2+o(1)}\) puts \(K_{\rm full}=n^{1/2+s+o(1)}\).
* **Max allowed \(M\) for given \(K\) and target error \(\epsilon=n^{-\delta}\)**:
  \[
  M\le \epsilon n,\quad
  K_{\rm full}\sqrt M\le \epsilon n,\quad
  LD\le \epsilon n,
  \]
  hence the exact condition is
  \[
  M\le \min\!\left(\epsilon n,\left(\frac{\epsilon n}{K_{\rm full}}\right)^2\right),
  \qquad LD\le\epsilon n.
  \tag{8}
  \]
  Under \(p=n^{1+o(1)}\), \(K=n^{s+o(1)}\), the KS constraint is the binding
  one and the \(LD\) constraint is automatic:
  \[
  \boxed{\;M_{\max}(s,\delta)=n^{1-2s-2\delta+o(1)}\quad(c_{\max}=1-2s-2\delta),
  \;}
  \tag{9}
  \]
  nonempty iff \(\delta\le\tfrac12-s\) (at equality \(M_{\max}=\Theta(1)\)).
  Conversely, for given \(K\) and \(M\), the maximum guaranteed success
  exponent is \(\delta_{\rm bg}=\tfrac12-s-\tfrac c2\).
* **Threshold \(K\) for desired \(\delta\)**: equations (5).  For constant
  success, \(K\le n^{(1-c)/2-\eta}\) for some fixed \(\eta>0\) (i.e.
  \(s<\tfrac12-\tfrac c2\)) suffices.

---

## 1. Parameter regimes, cube-root exclusion, and non-vacuous region

### 1.1 Exact characterization of \(K=LDB^{h+r}=n^{o(1)}\)

Since \(p=n^{1+o(1)}\), \(\log p=(1+o(1))\log n\), so

\[
\ln B=\ln(4+2\ln p)=\ln\ln n+\ln 2+o(1),\qquad
\frac{\ln B}{\ln\ln n}\to1.
\tag{10}
\]

Therefore
\[
s=\log_n K=\frac{h\ln2+\ln D+(h+r)\ln B}{\ln n}.
\tag{11}
\]
All terms are nonnegative, so \(K=n^{o(1)}\) iff each is \(o(\ln n)\):
\[
\boxed{\;
K=LDB^{h+r}=n^{o(1)}
\iff
D=n^{o(1)}\ \text{ and }\ h+r=o\!\left(\frac{\ln n}{\ln\ln n}\right).
\;}
\tag{12}
\]
(The condition on \(h\) alone is implied by \(h+r\); \(h=o(\ln n/\ln\ln n)\)
and \(r=o(\ln n/\ln\ln n)\) separately are sufficient, and their sum condition
is necessary.)  Then with \(M\le n^{c+o(1)}\):
\[
\boxed{\;
P_{\rm success}\le n^{-(1-c)/2+o(1)}\qquad(0\le c<1),\quad
\begin{array}{c|ccccc}
c & 0 & 1/3 & 1/2 & 2/3 & 1-\epsilon\\ \hline
\text{exponent} & 1/2 & 1/3 & 1/4 & 1/6 & \epsilon/2
\end{array}
\;}
\tag{13}
\]
and \(LD/n\le n^{-1+o(1)}\), smaller than \(n^{-(1-c)/2}\) for \(c\le1\).
Thus for \(c=2/3\) this is exactly Codex8's \(n^{-1/6+o(1)}\); for
\(M\le n^{1/3}\) it is \(n^{-1/3+o(1)}\); for \(c=1\) (\(M=n\)) it is
trivial.

**Cube-root remark.**  Within the formalized model, (13) excludes constant
success for any hypothetical algorithm with \(K=n^{o(1)}\) and \(M\le
n^{2/3+o(1)}\) (in particular \(M\le n^{1/3+o(1)}\) with sub-log-log
branch/lift complexity and \(D=n^{o(1)}\), or even \(M\) up to \(n^{2/3}\)).
This is **not** a statement about general cube-root ECDLP algorithms: a
procedure using \(\Theta(n^{1/3})\) leaves has \(h\approx\tfrac13\log_2 n\),
so \(B^h=n^{\Theta(1)}\) and \(K\) is not \(n^{o(1)}\); coordinate-dependent
candidate generation is outside the model.  No ECDLP/`O(n^(1/3))` claim is
made.

### 1.2 General \(K=n^{s+o(1)}\) frontier

With \(s\in[0,1/2]\), (4) gives \(\delta_{\rm bg}=\tfrac12-s-\tfrac c2\).
Tables 1–4 below (from the exact script scan) give the boundary, excluded
regions, candidate-size regimes, and balance point.

**Table 1. Boundary \(s_*(c,\delta)=\frac{1-c-2\delta}{2}\)** (max \(s\) for
target exponent \(\delta\); "none" if negative).  Constant success uses
\(s<\frac{1-c}{2}\) strictly.

| \(c\) | \(s_{\rm const}=(1-c)/2\) | \(s_*(\delta=1/6)\) | \(s_*(\delta=1/12)\) | \(s_*(\delta=1/24)\) | \(\delta_{\rm bg}\) at \(s=0\) |
|---:|---:|---:|---:|---:|---:|
| 0 | 1/2 | 1/3 | 5/12 | 11/24 | 1/2 |
| 1/12 | 11/24 | 7/24 | 3/8 | 5/12 | 11/24 |
| 1/6 | 5/12 | 1/4 | 1/3 | 3/8 | 5/12 |
| 1/4 | 3/8 | 5/24 | 7/24 | 1/3 | 3/8 |
| 1/3 | 1/3 | 1/6 | 1/4 | 7/24 | 1/3 |
| 1/2 | 1/4 | 1/12 | 1/6 | 5/24 | 1/4 |
| 2/3 | 1/6 | 0 (o(1)) | 1/12 | 1/8 | 1/6 |
| 3/4 | 1/8 | none | 1/24 | 1/12 | 1/8 |
| 5/6 | 1/12 | none | 0 (o(1)) | 1/24 | 1/12 |
| 11/12 | 1/24 | none | none | 0 (o(1)) | 1/24 |
| 1 | 0 | none | none | none | 0 |

**Table 2. Excluded \(c\)-region for each \(s\)**: constant success
\(c<1-2s\); target \(\delta\): \(c\le1-2s-2\delta\) (equality is
\(n^{-\delta+o(1)}\)).

| \(s\) | constant success | \(\delta=1/6\) | \(\delta=1/12\) | \(\delta=1/24\) |
|---:|---|---|---|---|
| 0 | \(c<1\) | \(c\le2/3\) | \(c\le5/6\) | \(c\le11/12\) |
| 1/24 | \(c<11/12\) | \(c\le7/12\) | \(c\le3/4\) | \(c\le5/6\) |
| 1/12 | \(c<5/6\) | \(c\le1/2\) | \(c\le2/3\) | \(c\le3/4\) |
| 1/6 | \(c<2/3\) | \(c\le1/3\) | \(c\le1/2\) | \(c\le7/12\) |
| 1/4 | \(c<1/2\) | \(c\le1/6\) | \(c\le1/3\) | \(c\le5/12\) |
| 1/3 | \(c<1/3\) | \(c=0\) only | \(c\le1/6\) | \(c\le1/4\) |
| 5/12 | \(c<1/6\) | none | \(c=0\) only | \(c\le1/12\) |
| 1/2 | \(c=0\) only | none | none | none |

**Table 3. Candidate-size regimes** \(M=n^c\).

| \(c\) | candidate \(M\) | max \(s\) constant | \(\delta_{\rm bg}(s=0)\) | max \(s\), \(\delta=1/6\) | max \(s\), \(\delta=1/12\) |
|---:|---|---:|---:|---:|---:|
| 0 | 1 | 1/2 | 1/2 | 1/3 | 5/12 |
| 1/3 | \(n^{1/3}\) | 1/3 | 1/3 | 1/6 | 1/4 |
| 1/2 | \(n^{1/2}\) | 1/4 | 1/4 | 1/12 | 1/6 |
| 2/3 | \(n^{2/3}\) | 1/6 | 1/6 | 0 (o(1)) | 1/12 |
| 3/4 | \(n^{3/4}\) | 1/8 | 1/8 | none | 1/24 |
| 5/6 | \(n^{5/6}\) (\(\epsilon=1/6\)) | 1/12 | 1/12 | none | 0 (o(1)) |
| 11/12 | \(n^{1-1/12}\) | 1/24 | 1/24 | none | none |
| 99/100 | \(n^{1-1/100}\) | 1/200 | 1/200 | none | none |
| 1 | \(n\) (trivial) | 0 | 0 | none | none |

**Table 4. Balance/optimum data** \(c_{\rm bal}=1+2s\),
\(P_{\rm bal}\) exponent \(2s\), \(\delta_{\max}(s)=1/2-s\) at \(M=1\),
\(c_{\max}(s,\delta=1/6)=1-2s-1/3\).

| \(s\) | \(c_{\rm bal}\) | \(P_{\rm bal}\) exp | \(\delta_{\max}\) | \(c_{\max}(\delta=1/6)\) | \(c_{\max}(\delta=1/12)\) |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 1/2 | 2/3 | 5/6 |
| 1/24 | 13/12 | 1/12 | 11/24 | 7/12 | 3/4 |
| 1/12 | 7/6 | 1/6 | 5/12 | 1/2 | 2/3 |
| 1/6 | 4/3 | 1/3 | 1/3 | 1/3 | 1/2 |
| 1/4 | 3/2 | 1/2 | 1/4 | 1/6 | 1/3 |
| 1/3 | 5/3 | 2/3 | 1/6 | 0 only | 1/6 |
| 5/12 | 11/6 | 5/6 | 1/12 | none | 0 only |
| 1/2 | 2 | 1 | 0 | none | none |

### 1.3 Answers to the specific regime questions

* **\(M\) up to \(n^{1/2}\) (\(c=1/2\))**: non-vacuous exclusions exist iff
  \(s<1/4\) (constant success; for target \(\delta\), \(s\le1/12-\delta\) at
  \(\delta\to0\)).  At \(s=0\) the exponent is \(1/4\); at \(s=1/12\) it is
  \(1/6\).
* **\(M\) up to \(n^{2/3}\) (\(c=2/3\))**: non-vacuous constant-success
  exclusions exist iff \(s<1/6\); exponent \(1/6-s\).  Codex8's case \(s=o(1)\)
  gives \(n^{-1/6+o(1)}\); at \(s=1/6\) the boundary is \(O(n^{o(1)})\).
* **\(M\) up to \(n^{1-\epsilon}\) (\(c=1-\epsilon\))**: non-vacuous
  constant-success exclusions exist for **every fixed \(\epsilon>0\)** iff
  \(s<\epsilon/2\); exponent \(\epsilon/2-s\).  So as \(M\to n^{1-o(1)}\)
  the guaranteed exponent shrinks to \(o(1)\), but is still positive for
  sufficiently small \(s>0\).  To get a fixed \(n^{-1/6}\) one needs
  \(\epsilon\ge1/3\) (i.e. \(M\le n^{2/3+o(1)}\)); for
  \(\epsilon<1/3\), even \(s=0\) gives only \(\epsilon/2<1/6\).
* **\(h+r=\alpha\ln n/\ln\ln n\) (for fixed \(\alpha>0\))** with
  \(D=n^{d+o(1)}\) and \(h=O(h+r)\): from (10)–(11),
  \[
  s=\alpha+d+O(\alpha/\ln\ln n)+o(1)\longrightarrow \alpha+d.
  \tag{14}
  \]
  Excluded region: \(c+2(\alpha+d)<1-2\delta\); threshold
  \[
  \alpha_*=\frac{1-c}{2}-\delta-d.
  \tag{15}
  \]
  For constant success: \(\alpha+d<(1-c)/2\).  Thus at \(c=2/3\),
  \(\alpha+d<1/6\); at \(c=1/2\), \(\alpha+d<1/4\); at \(M=1\),
  \(\alpha+d<1/2\).  In particular non-vacuous exclusions **do** exist for
  \(h+r\) of order \(\log n/\log\log n\) with a sufficiently small constant,
  and disappear once \(\alpha+d\ge(1-c)/2\).
* **\(h+r=\Theta(\ln n)\) (linear)**:
  \[
  s=d+\beta\ln B+O(\beta)=d+\beta\ln\ln n+O(\beta)\longrightarrow\infty
  \tag{16}
  \]
  (and if \(h=t\) the \(2^h\) factor adds only \(O(\beta)\) to \(s\), whereas
  \(B^h\) adds \(\beta\ln B=\Theta(\ln\ln n)\)).  Hence for every fixed
  \(c\in[0,1]\), eventually \(c+2s>1\) and even \(M=1\) is not excluded; the
  bound is vacuous.  More generally any
  \(h+r=\omega(\ln n/\ln\ln n)\) gives \(s\to\infty\) and eventually no
  exclusion at any fixed \(c\).
* **Constant \(h+r=O(1)\)** and \(D=n^{o(1)}\): \(s=O(\ln\ln n/\ln n)=o(1)\),
  so (13) applies; e.g. \(h+r=1\) is already asymptotically \(n^{o(1)}\) but
  finite-\(n\) constants are noticeable (see Sec. 2).

---

## 2. Constants, natural logs, \(p=n\) relation, off-by-factor audit

### 2.1 \(B=4+2\ln p\) and Fourier \(\ell^1\) norms

For every prime \(p\), with natural logarithms,
\[
2+\ln p<3+2\ln p<B=4+2\ln p.
\]
The interval/complement lemma gives \(\le2+\ln p\); the canonical-lift factor
gives \(\le3+2\ln p\) for \(p\ne n\) and \(1\) exactly for \(p=n\).  Both are
strictly below \(B\), so \(B^{h+r}\) is safe; no \((2p+1)^{h+r}\) factor
occurs.  Finite checks in the script (all intervals/complements for
\(p\le23\), all lifts \(a=1,\dots,n-1\) for small coprime pairs) gave maximum
observed \(\ell^1\) **2.214640** (interval, \(p=23\)) and **2.956318** (lift,
\(p=23,n=31\)); for \(p=n=11\) the lift norm is exactly \(1.000000\).
Asymptotically
\[
\ln B=\ln(4+2\ln p)=\ln\ln p+\ln2+o(1)=\ln\ln n+\ln2+o(1),
\tag{17}
\]
so \(\ln B/\ln\ln n\to1\).  The extra \(\ln2/\ln\ln n\) is positive
(finite-\(n\) correction); e.g. at \(n=10^{12}\),
\(\ln B/\ln\ln n=1.2299\), and at \(n=10^{48}\) it is \(1.1511\).

**Natural-log vs base nuance.**  The proof uses natural logs inside
\(B=4+2\ln p\); changing the log base inside \(B\) changes \(B\) by a constant
factor and leaves the leading ratio \(\ln B/\ln\ln n\to1\), so the boundary
\(s=\alpha+c/2\) is unchanged asymptotically.  The base does matter in
finite-\(n\) tables and if one mistakenly mixes \(B=4+2\log_2 p\) with
\(\ln n/\ln\ln n\); the script uses natural logs throughout in (11).
Table 5 shows both the finite-n correction and the split between \(2^h\)
(\(L\)) and \(B^{h+r}\).

**Table 5** (from script; \(D=1,p=n\), \(t=\lfloor\frac{\ln n}{6\ln\ln n}\rfloor\),
\(s_h=[t\ln2+t\ln B]/\ln n\) for \(h=t,r=0\), versus \(s_r=t\ln B/\ln n\)
for \(h=0,r=t\); \(t_{\max}\) is the exact threshold for \(c=2/3,\delta=0\)
with \(h=t,r=0\)):

| \(n\) | \(\ln n\) | \(\ln n/\ln\ln n\) | \(\ln B/\ln\ln n\) | \(t(\alpha=1/6)\) | \(s_h(t)\) | \(s_r(t)\) | \(t_{\max}(c=2/3)\) | asymptotic \(\lfloor\ln n/(6\ln\ln n)\rfloor\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(10^6\) | 13.82 | 5.2615 | 1.3155 | 0 | 0 | 0 | 0 | 0 |
| \(10^{12}\) | 27.63 | 8.3253 | 1.2299 | 1 | 0.1728 | 0.1477 | 0 | 1 |
| \(10^{18}\) | 41.45 | 11.1284 | 1.1988 | 1 | 0.1244 | 0.1077 | 1 | 1 |
| \(10^{24}\) | 55.26 | 13.7739 | 1.1816 | 2 | 0.1967 | 0.1716 | 1 | 2 |
| \(10^{36}\) | 82.89 | 18.7645 | 1.1623 | 3 | 0.2109 | 0.1858 | 2 | 3 |
| \(10^{48}\) | 110.52 | 23.4896 | 1.1511 | 3 | 0.1658 | 0.1470 | 3 | 3 |

Takeaways: at \(n=10^{12}\), \(h=1,r=0\) has \(s_h=0.1728>1/6\) because of
the \(L=2\) term, while \(h=0,r=1\) has \(s_r=0.1477<1/6\); the floor in
\(t\) also causes crossing at finite \(n\) (e.g. \(n=10^{24}\)).  At
\(n=10^{48}\), \(s\to\alpha=1/6\) from above.  Using sharper
\(B'=3+2\ln n\) changes \(s(t=1)\) only from 0.1728 to 0.1722; using the
\(p=n\) interval-only \(B''=2+\ln n\) gives 0.1477 and \(t_{\max}=1\) at
\(n=10^{12}\).  Asymptotic boundaries are unaffected.

### 2.2 Linear \(h+r\) (Table 6 excerpt)

With \(D=1,p=n,t=\lceil\beta\ln n\rceil\), \(h=t,r=0\):
at \(n=10^6,10^{12},10^{24},10^{48}\), \(s(t=0.1\ln n)\) is
\(0.6004,0.5185,0.5900,0.6633\) (already \(2s>1\), vacuous even at \(M=1\)),
and \(s(t=1.0\ln n)\) is \(4.20,4.84,5.51,6.14\to\infty\).  The slow growth
is exactly \(\beta(\ln\ln n+\ln2+O(1))\); any fixed linear coefficient
eventually makes \(s>1/2\).

### 2.3 The \(LD/n\), \(M/n\), \(\sqrt M\), \(p=n\) and \(+\mathbf1\) factors

* **\(LD/n\)**: uses \(D=\max_\ell\sum_{v\in{\rm path}}\deg_\infty f_v+
  \sum_j\deg_\infty f_{\ell,j}\) directly, not \(B^{h+r}\); bad-input count
  \(\le LD\); exponent \(=e_D=\log_n(LD)-1\le s-1\).  Script's exact grid
  confirms \(e_D<e_K\) at every point.  In the toy depth-1 tree \(h=1,D=2\),
  \(LD/n=4/13=0.307692\), matching one pole input out of 13 (bound is loose
  by factor \(L\), as expected).
* **\(M/n\), not \(LM/n\)**: zero-frequency terms coalesce over the leaf
  partition; single-leaf fixed \(C=\{0,1,2\}\) on \(E_{11,13}\) gives
  actual \(P=3/13\) and RHS \(=3/13\) with \(h=D=r=0,M=3\).  Tiny curves make
  the main term \(>1\) (depth-1 tree RHS \(=29.677\)), so finite toy checks
  are formula/identity checks, not tightness tests.
* **\(\sqrt M\) and \(L\)**: main term is linear in \(L\), quadratic-root in
  \(M\), and \((2\sqrt p+1)\) not \((2\sqrt p)\).  The \(+1\) comes from the
  pole-exception bound \(D\); it is negligible asymptotically but matters in
  small tests.
* **\(p\) vs \(n\)**: for prime-order \(E(\mathbb F_p)\) with \(\#E=n\),
  Hasse gives \(|p-n|\le2\sqrt n+1\), hence \(p=n^{1+o(1)}\) (fixtures:
  \(p/n=0.8462,0.6842,0.7391,0.8261,0.7419\); \(|p-n|\le6\le2\sqrt n+1\)).
  For a proper prime-order subgroup, \(p=n^{1+o(1)}\) need not hold; then the
  main exponent retains \(\log_n\sqrt p\): \(e_K=s+\frac12\log_n p+\frac c2-1\).
  For \(p=n\) the lift Fourier norm improves to 1 but \(B=4+2\ln p\) remains
  valid.
* **Exact formula check at large \(n\)**: at \(n=p=10^{60}\),
  \(B=280.3102\), the script evaluates the exact terms for illustrative
  parameters \((h,r,c)\).  For example \((h,r,c)=(1,1,2/3)\):
  \(s=0.0866,\ \delta_{\rm bg}=0.0801\), exact main term
  \(=3.143\times10^{-5}\), while \(2n^{-\delta_{\rm bg}}=3.143\times10^{-5}\)
  (ratio 1.00000); \(M/n=10^{-20}\), \(LD/n=2\times10^{-60}\).  For
  \(h=0,r=2,c=2/3\): \(\delta_{\rm bg}=0.0851\), main
  \(=1.571\times10^{-5}\), ratio to \(2n^{-\delta}=1.00000\).  Row
  \(c=0.99\) has \(\delta_{\rm bg}=-0.0766\) and RHS capped at 1 (vacuous).
  This confirms no missing factor in \(L(2\sqrt p+1)DB^{h+r}\sqrt M/n\):
  the exact main term is \((2+1/\sqrt n)n^{-\delta_{\rm bg}}\).

---

## 3. Candidate algorithms vs the bound (why no violation)

The script actually ran deterministic BSGS and Pollard-rho on all five toy
prime-order fixtures; both recovered \(k=7\) (e.g. \(E_{11,13}\): BSGS
\(m=4\), 4 baby + 2 giant additions; rho 9 steps; \(E_{23,31}\): \(m=6\),
rho 6 steps).  Cost is \(O(\sqrt n)\) group ops.  Embeddings into (1):

| fixture | embedding | \(h\) | \(D\) | \(M\) | RHS or status | actual \(P\) |
|---|---|---:|---:|---:|---:|---:|
| \(E_{11,13}\) | trivial enum, fixed \(C=\mathbb Z_{13}\) | 0 | 0 | 13 | 1 | 1 |
| \(E_{11,13}\) | BSGS naive single leaf \(M=m=4\) | 0 | 0 | 4 | **invalid**: RHS \(=4/13<1\) | 1 |
| \(E_{11,13}\) | BSGS tree \(L\ge m,\ D=1,\ M=m\) | 2 | 1 | 4 | 364 (\(>1\)) | 1 |
| \(E_{11,13}\) | full-depth \(L\ge n,\ D=1,\ M=1\) | 4 | 1 | 1 | \(5.62\times10^4\) | 1 |
| \(E_{23,31}\) | trivial enum | 0 | 0 | 31 | 1 | 1 |
| \(E_{23,31}\) | BSGS naive single leaf \(M=m=6\) | 0 | 0 | 6 | **invalid**: RHS \(=6/31<1\) | 1 |
| \(E_{23,31}\) | BSGS tree \(L\ge m,\ D=1,\ M=m\) | 3 | 1 | 6 | 7255 | 1 |
| \(E_{23,31}\) | full-depth \(L\ge n,\ D=1,\ M=1\) | 5 | 1 | 1 | \(1.25\times10^6\) | 1 |

**Explanation.**

* **Trivial enumeration** is a legal one-leaf model instance with fixed
  \(C=\mathbb Z_n\), \(M=n\), \(h=r=D=0\): RHS \(=M/n=1\), equality.
* **BSGS** succeeds with probability 1 while doing \(O(\sqrt n)\) work, but
  its candidate set is generated by a **coordinate-dependent table lookup**
  (baby steps / giant-step equality), not by a fixed \(C_\ell\) plus an affine
  combination of \(\le r\) canonical lifts, and its branch tests are table
  lookups/group operations rather than interval comparisons of canonical
  representatives of bounded-pole-degree rational functions.  If one ignores
  this and plugs \(h=D=r=0,M=\sqrt n\) into (1), one gets RHS \(\approx
  1/\sqrt n<1\): that is exactly the **invalid** row, showing where the model
  hypothesis is violated, not a counterexample to the theorem.  Any
  model-valid embedding must either use \(M=n\) (vacuous RHS \(=1\)), or a
  tree with \(L\approx\sqrt n\) leaves (\(h\approx\tfrac12\log_2 n\)), where
  \(B^h=(\log n)^{\Theta(\log n)}\) makes the RHS huge (row 3), or
  \(L\approx n\) leaves (\(h\approx\log_2 n\)), where \(LD/n\ge1\) already
  makes RHS \(\ge1\) (row 4).
* **Pollard rho** is randomized and uses a coordinate-dependent walk/state;
  conditioning on coin strings (as in the audit) does not turn a walk into a
  fixed-depth interval-comparison tree with fixed residual leaf sets.  Its
  natural model-valid representation has the same full-depth/table-lookup
  obstruction and RHS \(\ge1\)/huge.  It is not a violation.
* A **toy counterexample to unrestricted nonlinear extension** illustrates
  the boundary sharply: on \(E_{11,13}\), let \(\Phi(P)\) be the exhaustive
  discrete-log lookup table.  One leaf, \(h=D=r=0,M=1\), gives success 1 for
  all 13 targets (\(P=1\)), while (1) would give \(M/n=1/13\).  This is not a
  model instance because \(C_\ell\) is not fixed and \(\Phi\) is arbitrary;
  it shows any extension to arbitrary nonlinear/coordinate-dependent
  candidate generation is false without restricting and charging
  description/evaluation cost.

Thus BSGS, Pollard rho, and trivial enumeration do not violate (1); the
apparent \(1/\sqrt n\) violation is precisely a model mismatch.

---

## 4. Exactly what new theorems are needed for extensions

### 4.1 Nonlinear / coordinate-dependent leaf candidate generation (Idea 16)

In the verified proof, a leaf's good-input set \(A_\ell^0\) has residual
\[
R_\ell(k)=k-c_{\ell,0}-\sum_{j=1}^{r_\ell}c_{\ell,j}
\widetilde{f_{\ell,j}(P_k)}\pmod n,
\]
and success is \(R_\ell(k)\in C_\ell\) with \(C_\ell\) fixed.  The key
structure is that each lifted term yields a unit-modulus factor
\(e_n(\xi c_{\ell,j}\widetilde f)\) whose additive Fourier expansion on
\(\mathbb F_p\) has \(\ell^1\) norm \(\le B\); multiplying the \(h+r\)
factors gives \(\ell^1\le B^{h+r}\), reduces the sum to a linear combination
of additive characters \(e_p(g_{\boldsymbol\alpha}(P_k))\) with
\(\deg_\infty(g_{\boldsymbol\alpha})\le D\), and then Kohel–Shparlinski
applies to \(g_{\boldsymbol\alpha}\ne\) const (using \(D<p\) for
nondegeneracy).

If one allows a general coordinate-dependent residual map
\(\Phi_\ell(P)\) (nonlinear in lifts, table lookup, adaptive within-leaf
choice) or a coordinate-dependent set \(C_\ell(P)\) of size \(\le M\), this
factorization disappears.  **A sufficient new theorem would be a uniform
nonlinear leaf exponential-sum / energy bound:** for every allowed leaf
generator \((\Phi_\ell,C_\ell)\) in a restricted class \(\mathcal F\) and
every leaf good set \(A_\ell^0\), \(\xi\ne0\),
\[
\left|\sum_{k\in A_\ell^0}
e_n\!\bigl(\xi(k-\Phi_\ell(P_k))\bigr)\right|\le C_{\mathcal F}
\tag{18}
\]
(with the fixed-\(C_\ell\) Fourier/Parseval step unchanged), where
\(C_{\mathcal F}=o(n/(L\sqrt M))\) in the target regime, plus—if
\(C_\ell(P)\) may depend on \(P\)—a joint bound on the candidate-set Fourier
weights
\[
W_\ell(\xi;P)=\sum_{a\in C_\ell(P)}e_n(-\xi a)
\]
and the resulting double sum, with the same \(o(n/(L\sqrt M))\) quality.
Equivalently, an **additive-energy/collision theorem** for the residual
distribution \(k-\Phi_\ell(P_k)\bmod n\) over the allowed class \(\mathcal F\)
(e.g. a nonlinear/multiplicative-energy statement related to the ratio-energy
conjecture) would suffice.

Two quantitative obstructions explain why this is genuinely new:

1. **Unrestricted \(\Phi\) is false** (toy lookup table above: \(M=1\),
   success 1, RHS \(=1/n\)).  One must restrict \(\mathcal F\) (e.g. rational
   functions of \(x,y\) of bounded pole degree, polynomial in canonical lifts
   of degree \(q\), arithmetic circuits of size \(S\), or a bounded number of
   centers) and **charge description/evaluation time** \(S\) in the model.
2. **Arbitrary unit-modulus phase has no subpolynomial Fourier \(\ell^1\)
   bound**: for any \(\phi:\mathbb F_p\to\{|z|=1\}\), Parseval gives
   \(\|\hat\phi\|_1\le\sqrt p\,\|\hat\phi\|_2=\sqrt p\).  Thus a single
   arbitrary nonlinear lift factor could cost \(p^{1/2}\), shifting \(s\) by
   \(1/2\) and making even \(M=1\) vacuous.  A new theorem must exploit
   structure of \(\mathcal F\) to retain \(n^{o(1)}\) (or better) loss per
   nonlinear factor; this is exactly what the affine-lift model buys.

### 4.2 Growing pole degree \(D\) and deep trees (large \(h\) or \(r\))

The current prefactor \(K=LDB^{h+r}=2^hD(\log p)^{h+r}\) has two failure
modes:

* **Deep trees / many lifts**: \(B^{h+r}\) grows exponentially in \(h+r\).
  At \(h+r=\alpha\ln n/\ln\ln n\) it contributes \(n^{\alpha+o(1)}\); at
  \(h+r=\Theta(\ln n)\) it is \(n^{\Theta(\ln\ln n)}\), superpolynomial.  The
  \(L=2^h\) factor contributes \(2^h\) separately.  To extend the frontier to
  \(h+r=\omega(\ln n/\ln\ln n)\) (up to \(h\le c\log n\)) one needs a new
  **adaptive decision-tree Fourier/discrepancy theorem** that bounds the
  leaf sums (or their aggregate) without paying a multiplicative
  \((\log p)\)-norm loss at every level.  A sufficient target estimate is, for
  every depth-\(h\) tree of path pole degree \(\le D\) and every \(\xi\ne0\),
  \[
  |T_\ell(\xi)|\le C_{\rm tree}(n,p,h,D),\qquad
  L\,C_{\rm tree}\sqrt M/n\longrightarrow0
  \tag{19}
  \]
  in the intended parameter range (for example
  \(C_{\rm tree}\le n^{o(1)}\sqrt p\) for \(h\le c\log n/\log\log n\),
  \(D\le n^{o(1)}\); or more generally a bound whose exponent depends on
  \(h,D,M\) weakly enough that \(L+C_{\rm tree}\) losses do not make the RHS
  \(\ge1\)).  The present proof only gives
  \(C_{\rm tree}=(2\sqrt p+1)DB^{h+r}\); eliminating its \(B^{h+r}\) (and
  ideally removing the linear \(D\)) is the concrete missing theorem.
* **Growing \(D\)**: Kohel–Shparlinski contributes the linear factor \(2D\sqrt p\)
  and requires non-degeneracy \(D<p\).  If \(D=n^{d+o(1)}\), \(d>0\), the
  exponent shifts by \(d\); non-vacuous exclusion requires
  \(d<(1-c)/2\) (e.g. at \(c=2/3\), \(d<1/6\); at \(M=1\), \(d<1/2\)).
  For \(D\ge p\) the identity \(g=h^p-h\) can make \(g\) degenerate, so the
  proof's non-degeneracy step fails.  A needed **high-degree character-sum
  theorem** would bound \(\sum_{P\in H}\omega(P)\psi(g(P))\) with loss
  \(n^{o(1)}\sqrt p\) (or at most \(o(n/(L\sqrt M))\) after summing) for
  rational functions \(g\) of pole degree up to \(n^{d}\) arising from
  allowed comparisons/outputs, or else a reduction/compression theorem
  showing high-degree tests can be replaced by low-degree ones without
  losing coverage.  This cannot hold for completely unrestricted \(D\): on a
  genus-1 curve, \(\dim L(D)=\deg D\), so once \(D\) is of order \(n\) there
  are enough parameters to prescribe values of a rational function at all
  \(n\) points of \(H\) (interpolation/Riemann–Roch), making an interval test
  able to select arbitrary subsets of \(H\).  Thus any extension must restrict
  \(D\) below the interpolation threshold and/or charge the description and
  evaluation complexity of the rational functions.

### 4.3 Combined frontier theorem and non-claims

A natural combined target theorem would state: for algorithms in an extended
model with parameters \((h,r,D,M)\) and a restricted generator class
\(\mathcal F\) of size/complexity \(S\),
\[
P_{\rm success}\le
\frac{M}{n}+\frac{LD}{n}+
\frac{L\,C_{\rm tree}(p,h,D,\mathcal F,S)\sqrt M}{n},
\]
with \(C_{\rm tree}=n^{o(1)}\sqrt p\) (or explicit tradeoff) over a range
including \(h\) up to \(\Theta(\log n)\), \(D\) growing polynomially below
the interpolation threshold, and nonlinear/coordinate-dependent leaf
generators from \(\mathcal F\) with description cost charged.  Neither (18)
nor (19) is proved here.  In particular, this document proves only
elementary exponent algebra and finite regression checks for the already
verified bound (1); it does **not** prove any new lower bound for general
algorithms, any `O(n^(1/3))` algorithm, or any ECDLP result.

---

## 5. Reproducibility, results, stopping rule

* Command: `python degree_branching_frontier_toy.py` (output redirected to
  `degree_branching_frontier_output.txt`).  Deterministic, stdlib only,
  runtime **0.061 s** in the saved run (script timer printed at end; well
  under 2 min).
* All exact Fraction assertions passed: (i) \(e_K\ge e_M,e_K>e_D\) on
  \(c\in\{0,1/12,\dots,1\}\), \(s\in\{0,1/24,\dots,1/2\}\);
  (ii) equivalence of \(c+2s<1\), \(c+2s\le1-2\delta\), and threshold
  formulas; (iii) balance-point identity \(c_{\rm bal}=1+2s\), \(P_{\rm bal}\)
  exponent \(2s\); (iv) \(B>3+2\ln p>2+\ln p\) for all tested primes;
  (v) finite Fourier \(\ell^1\) bounds; (vi) toy-curve formula identities;
  (vii) model-valid candidate-algorithm embeddings have RHS \(\ge1\), while
  the invalid BSGS and lookup-table rows are flagged.
* **Stopping rule.**  Idea 15 is exhausted at the level of the verified
  bound: the frontier is the two-line region \(c+2s\lessgtr1-2\delta\), with
  exact finite-\(n\) corrections from (11), and all candidate algorithms are
  outside the model when they would beat it.  Further progress requires one
  of the genuinely new theorems in Sec. 4 (nonlinear leaf Fourier/energy
  bound, adaptive-tree loss removal, or high-degree character-sum theorem);
  without such a theorem no algorithmic exclusion beyond the stated
  sub-log-log/sub-\(n^{2/3}\) model range follows.  No `O(n^(1/3))`/ECDLP
  claim is made.

## Audit note (`DEGREE_BRANCHING_FRONTIER_AUDIT.md`, core frontier stands with corrections)

Rerun~0.109s vs.061 all assertions pass/output match except runtime. Core exponent
algebra/dominance/regime tables/balance/thresholds/depth formulas/finite-n/BSGS/
rho/lookup conclusions stand. Corrections:
- Strict-target/Mmax equality: at delta=1/2-s, Mmax=n^{o(1)} not Theta(1); Eq8
  not exact RHS<=eps condition; P<=n^-delta needs strict c+2s<1-2delta.
- Hidden D>=1/K>=1; D0 breaks s=log_n K/equiv12.
- c=1/2 claim s<=1/12-delta false: should1/4-delta (1/12 only delta=1/6).
- B^h=n^{Theta(1)} in cube-root remark false: n^{Theta(lnln n)}.
- Fixture claim |p-n|<=6 false: max8 E23_31.
- Table5 n=10^48 floor0.1658<1/6 not approaching from above; strict boundary
  c=0 only O(n^{o(1)}).
- BSGS tree/full-depth embeddings are parameter substitutions not actual model-
  valid embeddings; BSGS/rho outside model conclusion still correct.
- Theorem scope h up to Theta(logn) needs constant restriction at M1; P-dependent
  C_l joint bound scale/energy-vs-uniform wording tighten.
- Minor (c,s)=(1,0) main term not universally larger than M/n if p/n->0
  subpolynomially. No O(n^(1/3))/ECDLP claim.
