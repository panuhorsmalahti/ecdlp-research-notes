# Idea 19: Ramification, critical values, monodromy and low-degree resolvents of the multiplication-by-\(k\) Lattès map \(x([k]P)\)

**Date:** 16 Dec 2026. **Status:** exact/theoretical study plus deterministic small-\(k\) toy verification.
**Files:** this note, `mult_map_ramification_toy.py`, `mult_map_ramification_output.txt`.
**No claim:** this is not an ECDLP algorithm and no \(O(n^{1/3})\) claim is made. The toy is a diagnostic/falsification experiment.

---

## 0. Executive summary / verdict

Let \(E/\mathbb F_p:\ y^2=x^3+ax+b\) (\(p>3\)) and \(\varphi_k(x)=x([k]P)\) for \(P=(x,y)\in E\), with \(p\nmid k\) (separable case).

1. **Exact map and degree.** With division polynomials \(\psi_m\),
   \[
   \varphi_k(x)=x-\frac{\psi_{k-1}(x)\psi_{k+1}(x)}{\psi_k(x)^2}
   =\frac{A_k(x)}{B_k(x)},
   \]
   where \(A_k\) is monic of degree \(k^2\), \(B_k\) has degree \(k^2-1\) and leading coefficient \(k^2\), \(\gcd(A_k,B_k)=1\). Thus \(\deg\varphi_k=k^2\). The map depends on the **integer lift** \(k\), while \((G,Q=[k]G)\) only determines \(k\bmod n\).

2. **Ramification and branch values are \(k\)-independent.** For \(p\nmid 2k\), all finite critical points of \(\varphi_k\) have local degree \(2\), and the set of branch values is
   \[
   \{e_1,e_2,e_3\}\quad(k=2),\qquad
   \{e_1,e_2,e_3,\infty\}\quad(k\ge 3),
   \]
   where \(e_i\) are the three roots of \(x^3+ax+b\), i.e. the finite \(2\)-torsion \(x\)-coordinates. The postcritical set is contained in \(\{e_1,e_2,e_3,\infty\}\): for odd \(k\), \(\varphi_k(e_i)=e_i\) and \(\varphi_k(\infty)=\infty\); for even \(k\), \(\varphi_k(e_i)=\infty\) and \(\varphi_k(\infty)=\infty\). Critical points are \(2k\)-division points whose image is \(2\)-torsion; poles are \(k\)-torsion. For a nonzero \(Q\) in an odd prime subgroup, \(x(Q)\notin\{e_i,\infty\}\), so the target orbit never meets the critical/postcritical set. **Critical orbit values reveal nothing about \(k\).**

3. **Monodromy is a uniform affine/dihedral family, not \(S_{k^2}\).** Over \(\overline{\mathbb F}_p(t)\), the Galois closure of \(\varphi_k(x)-t\) is \(\overline{\mathbb F}_p(E)/\overline{\mathbb F}_p(t)\) with group
   \[
   G_k=E[k]\rtimes\{\pm1\}\quad\text{(order }2k^2\text{)}
   \]
   for \(k\ge3\), and \(V_4\) (order \(4=k^2\)) for \(k=2\). As a permutation group on the \(k^2\) roots it is the generalized dihedral group \((\mathbb Z/k)^2\rtimes C_2\) (translations \(S\mapsto S+T\) and inversion \(S\mapsto -T-S\)). The structural type (rank-2 abelian normal subgroup, inversion quotient) is independent of \(k\); only the group order \(2k^2\) grows with \(k\). It is tiny compared with \(S_{k^2}\).

4. **Specialized factorization over \(\mathbb F_p\) does not leak \(k\) beyond trying \(k\).** Let \(Q\in E(\mathbb F_p)\) have odd prime order \(n>2\) and \(\gcd(j,n)=1\). Choose the unique \(P_0\in\langle Q\rangle\) with \([j]P_0=Q\). Then
   \[
   \{x:\varphi_j(x)=x(Q)\}=\{x(P_0+T):T\in E[j]\},
   \]
   and Frobenius fixes \(P_0\) and acts by \(T\mapsto\pi(T)\) on \(E[j]\). Hence the **factor-degree pattern of \(\varphi_j(x)-x(Q)\) equals the orbit-size multiset of Frobenius \(\pi\) on \(E[j]\)** (with \(\{0\}\) giving one linear root \(x(P_0)\)). In particular it is **independent of \(Q\)** (and of the scalar that produced \(Q\)); only the value of the linear root changes:
   \[
   x(P_0)=x\bigl([j^{-1}\bmod n]\,Q\bigr).
   \]
   For the true \(k\) this linear root is \(x(G)\); for a trial \(j\) one has \(x(P_0)=x(G)\iff [j]G=\pm Q\iff j\equiv\pm k\pmod n\). Checking that is a scalar-multiplication check, not a new attack. For every wrong trial \(j\) the polynomial still has a legitimate factor pattern and a linear root; factorization patterns cannot reject wrong \(j\).

5. **Division/dynatomic polynomials and resolvents.**
   - \(\psi_j\) (division polynomial) and dynatomic polynomials depend only on \((E,j)\), not on \(Q\); their degrees are \(\Theta(j^2)\) and \(\Theta(j^{2d})\), and constructing them for an unknown \(k\sim n\) is impossible.
   - Low-degree resolvents correspond to block systems/subgroups of \(E[k]\). The minimal nontrivial resolvent degree is the smallest prime divisor \(\ell(k)\) of \(k\) (with \(\ell(k)+1\) such block systems). For prime \(k\) this degree is \(k\), with no constant-degree resolvent independent of \(k\). For \(k=2\) the cubic resolvent / quadratic subfields are controlled solely by the public splitting of the \(2\)-division polynomial; for even \(k\) there are degree-\(2\) block systems, but constructing them needs \(\varphi_k\) (degree \(k^2\)) or equivalent data.
   - No constant-degree resolvent gives information about a large prime scalar \(k\sim n\).

6. **Cost/stopping rule.** Building \(\varphi_k\) has degree \(k^2\) and requires \(\Theta(k^2)\) field elements just to write down (naive division-polynomial recursion \(O(k^4)\) field ops; fast multiplication \(\widetilde O(k^2)\)). Factoring \(\varphi_k(x)-x(Q)\) has degree \(D=k^2\) and costs \(\Omega(D)=\Omega(k^2)\) plus standard \(\widetilde O(k^2\log p)\) field ops and \(\Theta(k^2)\) memory. For \(n\sim 2^{256}\) and \(k\sim n\), \(D\sim 2^{512}\): impossible in memory/time. Even with an oracle giving the pattern, the sum of degrees is \(k^2\), so degree alone identifies \(k\); but the single pair \((G,Q)\) does not provide the polynomial. Trying candidates \(j=2,\dots,K\) via polynomials costs \(\sum j^2\sim K^3\) field ops and is far worse than scalar multiplication \(O(K\log n)\); exhaustive candidates via scalar multiplication is \(O(n\log n)\), worse than BSGS/rho \(O(\sqrt n)\). **Stopping rule:** any method requiring the degree-\(k^2\) polynomial/factorization (or a degree-\(\sim k\) resolvent) for an unknown large \(k\) is stopped/excluded. Small-\(k\) toys only verify the structural claims.

7. **Toy verification.** Deterministic run of `mult_map_ramification_toy.py` on three curves (`p=43,23,29`, \(k=2,\dots,7\), \(n=11,29,19\)) in **1.796 s**: degrees/formula checks on \(E(\mathbb F_p)\) and \(E(\mathbb F_{p^2})\), critical counts/branch values, abstract monodromy groups/cycle types, factorization patterns and their independence of \(Q\) (72 factorizations + scalar controls), permuted-curve isomorphism control, special branch-value target, and \(k=2\) cubic resolvent. All checks pass; see `mult_map_ramification_output.txt`.

---

## 1. Formal setup: division polynomials and the degree-\(k^2\) Lattès map

Let \(E/\mathbb F_p:\ y^2=f(x)=x^3+ax+b\), \(p>3\), and \(P=(x,y)\in E\). The division polynomials (Silverman, *Arithmetic of Elliptic Curves*, Ex. 3.7) are \(\psi_0=0,\psi_1=1,\psi_2=2y,\psi_3=3x^4+6ax^2+12bx-a^2,\psi_4=4y(x^6+5ax^4+20bx^3-5a^2x^2-4abx-8b^2-a^3)\), with standard recurrences
\[
\psi_{2m+1}=\psi_{m+2}\psi_m^3-\psi_{m-1}\psi_{m+1}^3,\qquad
\psi_{2m}=\frac{\psi_m}{2y}\left(\psi_{m+2}\psi_{m-1}^2-\psi_{m-2}\psi_{m+1}^2\right).
\]
They satisfy
\[
x([k]P)=x-\frac{\psi_{k-1}(x)\psi_{k+1}(x)}{\psi_k(x)^2}
=\frac{A_k(x)}{B_k(x)},\qquad
A_k=x\psi_k^2-\psi_{k-1}\psi_{k+1},\quad B_k=\psi_k^2 .
\]
For odd \(k\), \(\psi_k\in\mathbb F_p[x]\); for even \(k\), \(\psi_k=yP_k(x)\) with \(P_k\in\mathbb F_p[x]\), and \(y^2=f(x)\) clears all \(y\)'s in \(A_k,B_k\).

**Proposition 1 (shape and degree).** Assume \(p\nmid k\). Then after reduction mod \(p\):
- \(A_k\) is monic of degree \(k^2\);
- \(B_k\) has degree \(k^2-1\) and leading coefficient \(k^2\);
- \(\gcd(A_k,B_k)=1\);
- \(\deg\varphi_k=k^2\), with a simple pole at \(x=\infty\) and finite poles exactly the \(x\)-coordinates of nonzero \(k\)-torsion points.

*Proof sketch.* Standard leading-term induction from the recurrences gives \(\deg\psi_k=(k^2-1)/2\) (odd \(k\)) and \(\deg P_k=(k^2-4)/2\) (even \(k\)), with leading coefficients compatible with \(A_k\) monic and \(B_k=k^2x^{k^2-1}+\cdots\). Coprimality follows because \(\psi_k\) has simple roots at nonzero \(k\)-torsion \(x\)-values (genus-one/division-polynomial theory) and \(A_k\) does not vanish there; more directly \(A_k' \) etc. or the known elliptic-curve identity gives \(\deg\varphi_k=k^2\). The pole divisor of \(\varphi_k\) consists of the finite roots of \(B_k=\psi_k^2\) plus \(\infty\) (order \(\deg A-\deg B=1\)), total degree \(k^2\). \(\square\)

More precisely, for \(p\nmid k\):
- **odd \(k\ge3\):** \(B_k=\psi_k^2\) has \((k^2-1)/2\) distinct double roots (the \(x\)-values of \(E[k]\setminus\{O\}/\pm\), none \(2\)-torsion).
- **\(k=2\):** \(B_2=4f\) has the three simple roots \(e_1,e_2,e_3\).
- **even \(k\ge4\):** \(B_k=4fP_k^2\): three simple roots at \(e_1,e_2,e_3\) and \((k^2-4)/2\) double roots from \(P_k=0\) (the remaining \(k\)-torsion \(x\)-values).

**Toy verification (Section 2 of output).** For \(k=1,\dots,7\) on all three curves, `deg A = k^2`, `deg B = k^2-1`, `lc(A)=1`, `lc(B)=k^2 mod p`, `gcd=1`, and \(\varphi_k(x(P))=x([k]P)\) holds at every affine point in \(E(\mathbb F_p)\) and at 8 deterministic points over \(\mathbb F_{p^2}\) (with poles handled as \(B(x)=0,A(x)\ne0\)). Example: `E_A`, \(k=7\): \(\deg A=49\), \(\deg B=48\), `lc(B)=49 mod 43=6`.

---

## 2. Ramification, critical points and critical values

For \(x:E\to\mathbb P^1\), \(e_x(Q)=2\) exactly for \(Q\in E[2]=\{O,T_1,T_2,T_3\}\), otherwise \(1\). The isogeny \([k]\) is unramified when \(p\nmid k\). From \(x\circ[k]=\varphi_k\circ x\),
\[
e_{\varphi_k}(x(P))=\frac{e_x([k]P)}{e_x(P)}.
\]
This gives a complete classification (assuming \(p\nmid 2k\)).

**Theorem 2 (critical points and branch values).**
1. **\(x=\infty\) (\(P=O\)) is unramified:** \(e_{\varphi_k}(\infty)=e_x(O)/e_x(O)=1\).
2. **Finite non-pole critical points:** \(x(P)\) with \([k]P\in\{T_1,T_2,T_3\}\) and \(P\notin E[2]\). Then \(e_x([k]P)=2,e_x(P)=1\), so \(e_{\varphi_k}(x(P))=2\). For odd \(k\), the \(2\)-torsion points \(P=T_i\) themselves lie in the fiber over \(T_i\), but have \(e_x(P)=2\), so \(e_{\varphi_k}(e_i)=1\) (unramified). For even \(k\), \([k]P=O\) for \(P\in E[2]\), so \(E[2]\) is in the pole fibers, not here. Counts:
   - odd \(k\): \(3(k^2-1)/2\) such \(x\)-values (for each \(T_i\), \(k^2\) points in \([k]^{-1}T_i\), one is \(T_i\), the other \(k^2-1\) pair as \(P,-P\));
   - even \(k\ge4\): \(3k^2/2\) (each \([k]^{-1}T_i\) has \(k^2\) non-\(2\)-torsion points, paired as \(\pm\));
   - \(k=2\): \(3\cdot 4/2=6\), two over each \(e_i\).
3. **Critical poles over \(\infty\):** \(x(P)\) with \(P\in E[k]\setminus\{O\}\), \(P\notin E[2]\): then \([k]P=O\), \(e_x([k]P)=2,e_x(P)=1\), local degree \(2\) over \(\infty\). Counts:
   - odd \(k\ge3\): \((k^2-1)/2\);
   - even \(k\ge4\): \((k^2-4)/2\);
   - \(k=2\): \(0\) (the poles \(e_i,\infty\) are simple).
4. **Critical values / branch values:**
   \[
   \mathrm{Branch}(\varphi_k)=
   \begin{cases}
   \{e_1,e_2,e_3\}, & k=2,\\
   \{e_1,e_2,e_3,\infty\}, & k\ge3.
   \end{cases}
   \]
   Every finite critical point maps to some \(e_i\); critical poles (existing iff \(k\ge3\)) map to \(\infty\).
5. **Total ramification.** All critical points have index \(e=2\). The finite critical-point polynomial is
   \[
   C_k(x)=A_k'(x)B_k(x)-A_k(x)B_k'(x),
   \]
   squarefree for \(p\nmid 2k\), of degree \(2k^2-2\) (finite critical points counted with \(e-1\); multiple poles are included as simple roots of \(C_k\)). Since \(\infty\) is unramified, \(\sum(e-1)=2k^2-2=2\deg\varphi_k-2\), matching Riemann–Hurwitz.

**Summary table (finite critical points):**

| \(k\) | non-pole crit. pts | critical poles | branch values | fiber over each \(e_i\) |
|---|---:|---:|---|---|
| \(2\) | \(6\) | \(0\) | \(\{e_1,e_2,e_3\}\) | \(2\) ramified (index 2) |
| odd \(k\ge3\) | \(3(k^2-1)/2\) | \((k^2-1)/2\) | \(\{e_1,e_2,e_3,\infty\}\) | \(1\) unramified \(T_i\) + \((k^2-1)/2\) ramified |
| even \(k\ge4\) | \(3k^2/2\) | \((k^2-4)/2\) | \(\{e_1,e_2,e_3,\infty\}\) | \(k^2/2\) ramified |

Over \(\infty\): odd \(k\ge3\) has \(\infty\) unramified plus \((k^2-1)/2\) ramified critical poles; even \(k\ge4\) has \(4\) unramified points (\(\infty,e_1,e_2,e_3\)) plus \((k^2-4)/2\) ramified critical poles; \(k=2\) has \(4\) unramified points (\(\infty,e_1,e_2,e_3\)) and no ramification over \(\infty\).

**Critical orbits (postcritical set).** For \(T_i\in E[2]\setminus\{O\}\):
- odd \(k\): \([k]T_i=T_i\), so \(\varphi_k(e_i)=e_i\) (fixed, unramified);
- even \(k\): \([k]T_i=O\), so \(\varphi_k(e_i)=\infty\) (simple pole for \(k=2\) or \(e_i\) a simple pole point for \(k\ge4\); unramified);
- always \(\varphi_k(\infty)=\infty\).

Every critical point of \(\varphi_k\) maps to one of \(e_1,e_2,e_3,\infty\) in one step, and those are fixed or map to \(\infty\). Hence the postcritical set is contained in
\[
\mathcal P=\{e_1,e_2,e_3,\infty\},
\]
independent of \(k\) (and equal to \(\{e_1,e_2,e_3\}\) for \(k=2\) if one restricts to critical orbits starting at critical points; for \(k\ge3\), \(\infty\) is also a critical value). The Lattès map is postcritically finite with \(k\)-independent postcritical set.

**Consequence for a single \((G,Q)\).** If \(n=\operatorname{ord}(G)\) is odd prime \(>2\) and \(0\ne k\bmod n\), then \(Q=[k]G\ne O\) has odd order \(n\), so \(x(Q)\notin\{e_1,e_2,e_3,\infty\}\). Similarly \(x(G),x([k^m]G)\) never meet \(\mathcal P\); the forward orbit of \(x(G)\) under \(\varphi_k\) is \(\{x([k^m]G)\}\subseteq x(\langle G\rangle)\setminus\{\infty\}\). Thus critical/postcritical orbit values are **disjoint** from the target/base orbit and cannot leak scalar bits. If instead \(Q\) were a \(2\)-torsion point (not in an odd prime subgroup, \(2Q=O\)), then \(x(Q)\) is a branch value and \(\varphi_j(x)-x(Q)\) becomes non-squarefree: in the toy on \(E_A\), \(T=(0,0)\), \(\varphi_2(x)-0=(x^2+1)^2/(4x(x^2-1))\) with squarefree failure \((x^2+1)^2\) (factor degrees with multiplicity `[(2,2)]`, \(\deg\gcd(F,F')=2\)).

**Toy verification (Section 3 of output).** For all three curves and \(k=2,\dots,7\):
- \(\deg C_k=2k^2-2\) and \(C_k\) is squarefree with all roots simple (all local degrees \(2\));
- critical-point counts (critical poles vs non-pole) match the table exactly (e.g. \(k=7\): \(24\) critical poles over \(\infty\), \(72\) non-pole, total \(96=2\cdot49-2\));
- evaluating \(\varphi_k\) at every irreducible factor of \(C_k\) (via resultants/modular arithmetic) lands in a root of \(x^3+ax+b\), and every irreducible factor of the \(2\)-division polynomial is hit (so all three branch values \(e_i\) occur);
- \(\infty\) is a critical value exactly for \(k\ge3\) (false for \(k=2\));
- \(2\)-torsion dynamics: \(A_k-xB_k\equiv0\pmod{x^3+ax+b}\) for odd \(k\) (fixed), and \(B_k\equiv0\pmod{x^3+ax+b}\) for even \(k\) (poles to \(\infty\)).

Examples of factorized critical-point polynomials (full data in output):
`E_A`: \(k=2\): `[2^3]`; \(k=3\): `[2^8]`; \(k=4\): `[2^3,4^6]`; \(k=5\): `[4^12]`; \(k=6\): `[2^11,4^12]`; \(k=7\): `[2^48]`.
`E_B`: \(k=2\): `[6]`; \(k=3\): `[4,12]`; \(k=7\): `[12^8]`.
`E_C`: \(k=2\): `[2^3]`; \(k=3\): `[4^4]`; \(k=7\): `[3^16,6^8]`.
Note on `E_A`: critical points need not be \(\mathbb F_p\)-rational even though branch values \(e_i\in\mathbb F_p\); the factor degrees above reflect division-point fields, not leaked scalar data.

---

## 3. Monodromy / Galois group of \(\varphi_k(x)-x(Q)\)

### 3.1 Geometric monodromy over \(\overline{\mathbb F}_p(t)\)

Let \(t=\varphi_k(x(P))\). Since \(p\nmid 2k\), the extension \(\overline{\mathbb F}_p(E)/\overline{\mathbb F}_p(t)\) is Galois: its automorphisms are the translations \(\tau_T:P\mapsto P+T\) with \(T\in E[k]\) (\(k^2\) of them) and inversion \(\iota:P\mapsto -P\) (order 2), giving
\[
G_k=E[k]\rtimes\{\pm1\},\qquad |G_k|=2k^2\quad(k\ge3;\ \text{for }k=2,\ \iota\text{ acts trivially on }E[2]).
\]
The fixed field of \(\{\pm1\}\) is \(\overline{\mathbb F}_p(x(P))\), of degree \(k^2\) over \(\overline{\mathbb F}_p(t)\). The geometric Galois group of the polynomial \(\varphi_k(x)-t\) is the permutation image of \(G_k\) on the cosets of \(H=\{\pm1\}\) (the \(k^2\) roots). Its kernel is the core of \(H\) in \(G_k\):
- **\(k=2\):** \(E[2]\cong(\mathbb Z/2)^2\), inversion acts trivially on \(E[2]\), so \(H\) is central/normal in \(G_2\); the permutation image is \(G_2/H\cong V_4\), order \(4=k^2\), acting regularly on the \(4\) roots. In fact \(\varphi_2(x)-t\) is a Galois quartic with group \(V_4\) over \(\overline{\mathbb F}_p(t)\).
- **\(k\ge3\):** the conjugates of \(\iota\) are the reflections \(\tau_{2T}\circ\iota\) (\(T\in E[k]\)), and for some \(T\), \(2T\ne0\); the intersection is \(\{1\}\), so the action is faithful and the permutation group has order \(2k^2\).

Abstractly this is the generalized dihedral group of the rank-2 \(\mathbb Z/k\)-module \(E[k]\cong(\mathbb Z/k)^2\):
\[
(\mathbb Z/k)^2\rtimes C_2,\qquad C_2\text{ acts by }S\mapsto -S,
\]
with affine action on the \(k^2\) roots identified with \(E[k]\): \((A,+):S\mapsto S+A\), \((A,-):S\mapsto A-S\). In particular the monodromy is **solvable, affine, and structurally the same family for every \(k\)**; the order \(2k^2\) grows with \(k\) but is tiny versus \(S_{k^2}\).

### 3.2 Branch cycles

Loops around branch values act as reflections \(S\mapsto C-S\) on \(E[k]\). There are three finite branch cycles over \(e_1,e_2,e_3\) and one over \(\infty\) (for \(k=2\), \(\infty\) is unramified). Their product is the identity, and they generate the full monodromy group. Cycle types on the \(k^2\) roots:

| \(k\) | 3 finite branch cycles | \(\infty\) branch cycle | RH sum |
|---|---|---|---:|
| \(2\) | each \(2^2\) (fixed-point-free involution = nonzero \(2\)-torsion translation) | identity \(1^4\) | \(3\cdot2=6=2k^2-2\) |
| odd \(k\ge3\) | each \(1^1\,2^{(k^2-1)/2}\) | \(1^1\,2^{(k^2-1)/2}\) | \(4\cdot(k^2-1)=2k^2-2\) |
| even \(k\ge4\) | each \(2^{k^2/2}\) (fixed-point-free reflection) | \(1^4\,2^{(k^2-4)/2}\) (4 fixed points: \(\infty,e_1,e_2,e_3\)) | \(3(k^2/2)+(k^2-4)=2k^2-2\) |

Toy Section 4 explicitly constructs these permutations on \((\mathbb Z/k)^2\) for \(k=2,\dots,7\), checks transitivity, group order \(4\) (\(k=2\)) or \(2k^2\) (\(k\ge3\)), branch-cycle product \(=1\), cycle types in the table, and cycle-deficit sum \(2k^2-2\).

### 3.3 Arithmetic monodromy and specialization at \(t=x(Q)\)

Over \(\mathbb F_p(t)\), Frobenius \(\pi=\mathrm{Frob}_p\) acts on \(E[k]\) via the mod-\(k\) Galois representation; the arithmetic monodromy group sits in \(E[k]\rtimes(\{\pm1\}\times\langle\pi\rangle)\) with geometric normal subgroup \(E[k]\rtimes\{\pm1\}\).

Now specialize at \(Q\in E(\mathbb F_p)\) of odd prime order \(n>2\), and let \(j\) be a positive integer with \(\gcd(j,n)=1\). There is a unique \(P_0\in\langle Q\rangle\subset E(\mathbb F_p)\) with \([j]P_0=Q\). The \(x\)-values in the fiber are
\[
x(P_0+T),\qquad T\in E[j],
\]
all distinct: \(x(P_0+T)=x(P_0+T')\) with \(T\ne T'\) would imply \(T+T'=-2P_0\), hence \(-2P_0\in E[j]\), so \(2Q=[j](-2P_0)=O\), impossible for odd \(n>2\). Frobenius fixes \(P_0\) (rational) and sends \(T\mapsto\pi(T)\), so
\[
\mathrm{Frob}_p^d\bigl(x(P_0+T)\bigr)=x(P_0+\pi^d T).
\]
By distinctness this equals \(x(P_0+T)\) iff \(\pi^dT=T\). Therefore:

**Theorem 3 (factorization pattern).** Under \(p\nmid j\), \(\gcd(j,n)=1\), \(Q\) of odd order \(n>2\):
- the irreducible factors of \(\varphi_j(x)-x(Q)\in\mathbb F_p[x]\) correspond bijectively to the orbits of \(\pi\) on \(E[j]\);
- the multiset of factor degrees equals the multiset of \(\pi\)-orbit sizes on \(E[j]\cong(\mathbb Z/j)^2\);
- in particular it is **independent of the choice of \(Q\)** (only the value of the unique factor corresponding to orbit \(\{0\}\), namely \(x(P_0)=x([j^{-1}\bmod n]Q)\), depends on \(Q\));
- the arithmetic Galois group over \(\mathbb F_p\) is cyclic of order equal to the least common multiple of these orbit sizes (the order of the Frobenius permutation on \(E[j]\)).

For the true relation \(Q=[k]G\) (\(1\le k<n\), \(\gcd(k,n)=1\)), \(P_0=G\) and the linear root is \(x(G)\). For a wrong candidate \(j\), its linear root is \(x([j^{-1}]Q)\), which equals \(x(G)\) iff \([j]G=\pm Q\), i.e. \(j\equiv\pm k\pmod n\) (the sign ambiguity is inherent in \(x\)-coordinates). Checking linear-root equality is exactly a scalar-multiplication comparison, no better than trying \(j\) via group law. **All other roots/pattern data are identical for \(Q\) and for any random target in \(\langle G\rangle\)**; no factorization-pattern statistic distinguishes the true \(j=k\) from a wrong \(j\).

**Nuance for composite \(j\).** For prime \(j=2,3,5,7\) (and \(j=2\) via the splitting type of \(x^3+ax+b\)), the \(\pi\)-action can be predicted from the characteristic polynomial \(X^2-tX+p\pmod j\) when separable (companion matrix \([[0,-p],[1,t]]\pmod j\)), or from the \(2\)-division factor pattern for \(j=2\). For \(j=4,6\), the module \(E[j]\) need not be cyclic as a \(\mathbb Z[\pi]\)-module when the characteristic polynomial is inseparable mod \(2\); e.g. for `E_A` on \(E[2]\), \(\pi=1\) (full rational \(2\)-torsion) while the companion matrix of \((X-1)^2\bmod2\) is a transposition. The toy computes actual patterns for \(j=4,6\) directly and verifies their \(Q\)-independence, while flagging that companion-matrix prediction is skipped/not valid in the non-separable composite cases. This is a representation-theoretic subtlety of the curve/modulus, not a leak of scalar \(k\).

### 3.4 Toy results (Section 5 of output)

Curves:
- `E_A`: \(y^2=x^3-x/\mathbb F_{43}\), \(\#E=44=4\cdot11\), \(n=11\), full rational \(2\)-torsion \(e_i\in\{0,1,42\}\), \(G=(24,30)\). Note \(j=1728\), \(p\equiv3\bmod4\): supersingular/CM control.
- `E_B`: \(y^2=x^3+x+4/\mathbb F_{23}\), \(\#E=29\) prime, \(n=29\), \(x^3+x+4\) irreducible, \(G=(0,2)\).
- `E_C`: \(y^2=x^3+x+6/\mathbb F_{29}\), \(\#E=38=2\cdot19\), \(n=19\), one rational \(2\)-torsion root \(16\), \(G=(23,25)\).

Base factorization patterns of \(\varphi_j(x)-x(Q_0)\) with \(Q_0=[3]G\) (same for all \(Q\in\langle G\rangle\), all sums \(=j^2\)):

| \(j\) | `E_A` (full \(E[2]\)) | `E_B` (irreducible \(2\)-torsion) | `E_C` (partial \(2\)-torsion) |
|---:|---|---|---|
| 2 | `[1^4]` | `[1,3]` | `[1^2,2]` |
| 3 | `[1,4^2]` | `[1,8]` | `[1,8]` |
| 4 | `[1^4,2^6]` | `[1,3,6^2]` | `[1^2,2,4^3]` |
| 5 | `[1,8^3]` | `[1,8^3]` | `[1,12^2]` |
| 6 | `[1^4,4^8]` | `[1,3,8,24]` | `[1^2,2,8^4]` |
| 7 | `[1,4^12]` | `[1,24^2]` | `[1,3^16]` |

The exact output is authoritative; see `mult_map_ramification_output.txt`.

Checks performed:
1. **True target \(Q=[k]G\), \(k=2,\dots,7\):** factor pattern equals base pattern for every \(k\); polynomial squarefree; linear root \(x([k^{-1}]Q)=x(G)\) is present; number of \(\mathbb F_p\)-rational roots equals number of degree-1 factors.
2. **Random-target controls:** for each curve and each \(k\), two random targets \(Q_{\rm rand}=[r]G\) with \(r\not\equiv\pm k\bmod n\): same factor-degree pattern, no root at \(x(G)\), and the linear root \(x([k^{-1}]Q_{\rm rand})\) is present. Total 72 factorizations in Section 5; all pass.
3. **Wrong-candidate scan \(j=2,\dots,7\):** every \(j\) has its linear root \(x([j^{-1}]Q)\); \(x(G)\) appears exactly for \(j\equiv\pm k\pmod n\). Because `E_A` has \(n=11,k=4\leftrightarrow j=7\) and \(k=5\leftrightarrow j=6\) are negatives mod \(11\), these pairs both contain \(x(G)\); on `E_B` (\(n=29\)) and `E_C` (\(n=19\)) only \(j=k\) does. Thus the only scalar-discriminating event is exactly the tautological \(\pm\) scalar relation.
4. **Permuted-curve/isomorphism control:** for \(u=2\), change \(x'=u^2x,y'=u^3y\), giving \(E': y'^2=x'^3+(au^4)x'+bu^6\), transformed \(G',Q'\). For \(k=2,5\) on all three curves, patterns on \(E'\) equal patterns on \(E\), and \(x'(G')\) is the linear root. So patterns are coordinate/isomorphism invariants, not an artifact of chosen coefficients.
5. **Special \(2\)-torsion target control:** on `E_A`, target \(T=(0,0)\) (order \(2\), branch value \(x=0\), not in the odd prime subgroup) gives non-squarefree \(\varphi_2(x)-x(T)\) with factor degrees/multiplicities `[(2,2)]` and nonconstant gcd with derivative, as expected. Such special targets are excluded because \(2Q=O\notin\) odd prime subgroup.

---

## 4. Division polynomials, dynatomic polynomials, and critical orbits

- **Division polynomials.** \(\psi_j(x)\) (or its polynomial factor \(P_j\) for even \(j\)) has roots the \(x\)-coordinates of \(E[j]\setminus\{O\}\) modulo \(\pm\), degree \(\Theta(j^2)\) (odd \(j\): \((j^2-1)/2\); even \(j\): \((j^2-4)/2\) for \(P_j\), plus \(2\)-torsion factors). Its factorization over \(\mathbb F_p\) depends only on \((E,j)\) via Frobenius orbits on \(E[j]\setminus\{0\}/\pm\); it is independent of \(Q\) and the scalar. Computing it for an unknown \(k\sim n\) requires degree \(\Theta(k^2)\) and \(\Omega(k^2)\) work; factoring it costs at least \(\Omega(k^2)\), while yielding no information about the discrete log \(k\) from \((G,Q)\).
- **Dynatomic polynomials.** Periodic \(x\)-points of exact period \(d\) under \(\varphi_k\) satisfy \(\varphi_k^d(x)=x\) with lower periods removed; equivalently \([k^d]P=\pm P\), i.e. \(P\in E[k^d-1]\cup E[k^d+1]\) (with exclusions). The dynatomic polynomial \(\Phi_{k,d}\) has degree \(\Theta(k^{2d})\), coefficients depending on \(k\), and constructing it requires \(\varphi_k\) (degree \(k^2\)) and degree-\(k^{2d}\) iteration. Factorization of \(\Phi_{k,d}\) over \(\mathbb F_p\) is public \((E,k,d)\)-data, not a function of \(Q\).
- **Critical orbit values.** As shown in §2, all critical/postcritical values lie in \(\{e_1,e_2,e_3,\infty\}\), independent of \(k\) (only the parity dynamics \(e_i\mapsto e_i\) vs \(e_i\mapsto\infty\) and presence of \(\infty\) for \(k\ge3\) changes). Since odd prime subgroup points never map to \(2\)-torsion or \(O\), the target orbit is disjoint from this set. Hence this idea 13/19-adjacent surface gives no scalar information.
- **Periodic orbit of \(G\)?** On \(E(\mathbb F_p)\), \(\varphi_k\) acts as multiplication by \(k\) on the \(x\)-line of the subgroup: \(x(G)\mapsto x(Q)=x([k]G)\mapsto x([k^2]G)\mapsto\cdots\). Its period is the multiplicative order of \(k\) up to sign modulo \(n\), which is itself a scalar-dependent quantity; knowing a short period would mean \(k^m\equiv\pm1\bmod n\) for some small \(m\), a special scalar condition (not a generic ECDLP attack and not extractable from the single pair without knowing/iterating \(k\)). In any case, the polynomial/orbit computation still requires knowing or guessing \(k\); no uniform low-degree relation emerges.

---

## 5. Low-degree resolvents

### 5.1 Block/subgroup theory

The geometric monodromy \(G_k=E[k]\rtimes\{\pm1\}\) (or \(V_4\) for \(k=2\)) acts on the \(k^2\) roots identified with \(E[k]\) by translations and inversion. Blocks containing \(0\) correspond to subgroups \(L\le E[k]\) (all subgroups are stable under \(-S\)). The intermediate field fixed by \(L\rtimes H\) has degree
\[
\frac{[G_k:H]}{|L|}=\frac{k^2}{|L|}
\]
over the base \(\overline{\mathbb F}_p(t)\), and the corresponding resolvent polynomial has that degree (number of blocks). Subgroups \(L\) of index \(d=[E[k]:L]\) give resolvent degree \(d\).

The proper subgroups of \(E[k]\cong(\mathbb Z/k)^2\) of largest possible order (equivalently, of **smallest nontrivial index**) have index equal to the **smallest prime divisor \(\ell(k)\) of \(k\)**; there are \(\ell(k)+1\) such subgroups (the kernels of nonzero homomorphisms \(E[k]\to\mathbb Z/\ell(k)\)). (For composite \(k\) with several prime factors there are also maximal-by-inclusion subgroups of larger prime index, e.g. index \(3\) for \(k=6\), giving higher-degree resolvents, but they do not affect the minimum.) Thus:

**Proposition 4.** For \(k\ge2\), the minimal degree of a nontrivial resolvent/block system of \(\varphi_k(x)-t\) inside \(\overline{\mathbb F}_p(x(P))/\overline{\mathbb F}_p(t)\) is \(\ell(k)\), the smallest prime divisor of \(k\), and there are \(\ell(k)+1\) such block systems. For prime \(k\) this minimal degree is \(k\).

| \(k\) | factorization | \(\ell(k)\) | min resolvent degree | # minimal block systems |
|---:|---|---:|---:|---:|
| 2 | \(2\) | 2 | 2 | 3 |
| 3 | \(3\) | 3 | 3 | 4 |
| 4 | \(2^2\) | 2 | 2 | 3 |
| 5 | \(5\) | 5 | 5 | 6 |
| 6 | \(2\cdot3\) | 2 | 2 | 3 |
| 7 | \(7\) | 7 | 7 | 8 |

Consequences:
- For **prime \(k\sim n\)**, the smallest nontrivial resolvent has degree \(k\sim n\) (there are \(k+1\) of them). Constructing or factoring a degree-\(k\) resolvent for unknown \(k\) is as impossible as the degree-\(k^2\) polynomial; there is no constant-degree resolvent carrying \(k\).
- For **composite \(k\) with a small factor \(\ell\)** (e.g. even \(k\), 2-power \(k\), or \(3\mid k\)), there are degree-\(\ell\) resolvents. They detect/encode divisibility of \(k\) by \(\ell\), but:
  1. constructing them still requires \(\varphi_k\) or equivalent block-invariant information of degree \(\Theta(k^2)\) (the block containing \(x(G)\) would require summing over a coset of a subgroup \(L\) of order \(k^2/\ell\), i.e. \(k^2/\ell\) roots / \(L\)-torsion data);
  2. they depend on the unknown integer \(k\) (or its prime factors), so from \((G,Q)\) one would still have to try candidates \(k\) to build them;
  3. even knowing that \(k\) is even/divisible by \(\ell\) leaves \(\sim n/\ell\) candidates in \(\mathbb Z/n\), no ECDLP speedup beyond factor-of-\(\ell\) exhaustive filtering.
- **\(k=2\) special case.** \(\varphi_2(x)-t\) is a \(V_4\)-Galois quartic. Its three quadratic subfields/block systems are conjugates under the action on \(E[2]\), and its cubic resolvent (for \(F(x)=\varphi_2(x)-x(Q)=x^4+c_3x^3+c_2x^2+c_1x+c_0\), monic)
  \[
  R(y)=y^3-c_2y^2+(c_1c_3-4c_0)y+(4c_2c_0-c_1^2-c_3^2c_0)
  \]
  factors over \(\mathbb F_p\) according to the Frobenius permutation on the three nonzero \(2\)-torsion points (equivalently the factorization of \(x^3+ax+b\)):
  - full rational \(2\)-torsion (`E_A`): `f` `[1^3]`, quartic `[1^4]`, resolvent `[1^3]`;
  - irreducible \(2\)-division cubic (`E_B`): `f` `[3]`, quartic `[1,3]`, resolvent `[3]`;
  - partial rational \(2\)-torsion (`E_C`): `f` `[1,2]`, quartic `[1^2,2]`, resolvent `[1,2]`.
  All are determined by the **public curve** \(E\), independent of \(Q\) and of the scalar.
- **Public quadratic extension.** \(k(E)^{E[k]}/k(t)=k(t)(y([k]P))=k(t)(\sqrt{f(t)})\) is the quadratic resolvent from the index-2 quotient \(\{\pm1\}\); it is just \(y(Q)=\sqrt{f(x(Q))}\), already in the public point \(Q\) and independent of \(k\). It cannot leak \(k\).

---

## 6. Cost accounting, attack assessment, stopping rule, nuances

### 6.1 Costs

Let \(n=\#\langle G\rangle\) prime \(\sim p\sim 2^b\), \(Q=[k]G\) with \(0<k<n\).

| operation | cost | notes |
|---|---|---|
| write \(\varphi_k=A_k/B_k\) | \(\Theta(k^2)\) field elements storage; naive division-poly recursion \(O(k^4)\) field ops; fast poly mult \(\widetilde O(k^2)\) | \(A_k\) has \(k^2+1\), \(B_k\) has \(k^2\) coefficients |
| factor \(F=\varphi_k(x)-x(Q)\) over \(\mathbb F_p\) | at least \(\Omega(k^2)\); standard randomized Cantor–Zassenhaus \(\widetilde O(k^2\log p)\) field ops, \(\Theta(k^2)\) memory; deterministic comparable | degree \(D=k^2\); \(Q\)-independent pattern except linear root value |
| test a candidate \(j\) via scalar multiplication | \(O(\log j)\) group ops (\(\approx O(\log j)\) field ops with fast scalar mult) | \(jG\stackrel{?}=\pm Q\); no polynomial needed |
| exhaustive small candidates \(j\le K\) via group law | \(O(K\log n)\) group ops | just trivial small-scalar search; helpful only if \(k\) is known small |
| exhaustive candidates via Lattès polynomial | \(\sum_{j=2}^{n-1} O(j^2)\sim O(n^3)\) field ops plus factoring \(O(n^3\log p)\) | vastly worse than \(O(\sqrt n)\) group-op BSGS/rho |
| full scalar exhaustive via group law | \(O(n\log n)\) group ops | still worse than \(O(\sqrt n)\) |

For \(b=256\) (\(n\sim2^{256}\)) and \(k\sim n\): \(\deg\varphi_k=k^2\sim2^{512}\). Storing just \(A_k,B_k\) needs \(\sim2^{512}\) field elements \(\approx2^{520}\) bits (\(\sim10^{156}\) bytes), and factoring degree \(2^{512}\) is impossible. Polynomial construction is already infeasible at tiny fraction of \(k\sim n\).

### 6.2 Does any of the studied data leak \(k\) "beyond trying \(k\)"?

No:
- **Critical values/critical orbits:** independent of \(k\) (fixed \(\{e_i\}\) and \(\infty\)), disjoint from odd prime subgroup; no leak.
- **Degree of \(\varphi_k\):** equals \(k^2\) and would reveal \(k\) if one could obtain the polynomial; but obtaining it costs \(\Omega(k^2)\), and the single \((G,Q)\) does not contain it. Moreover \(k\) is only defined mod \(n\) by \((G,Q)\); every lift \(k+mn\) yields a different degree \((k+mn)^2\) with the same \(Q\) on \(E(\mathbb F_p)\).
- **Factor-degree pattern:** for every trial \(j\), the pattern is automatically the Frobenius orbit pattern on \(E[j]\) (curve/modulus data), independent of \(Q\); no wrong trial \(j\) is inconsistent with the observed pair. The only \(Q\)-dependent root is the linear one \(x([j^{-1}]Q)\), and comparing it with \(x(G)\) is exactly checking \(jG=\pm Q\) by scalar multiplication.
- **Division/dynatomic/dynatomic-like data:** functions of \((E,j)\) alone, not \(Q\); degrees \(\Theta(j^2)\) or \(\Theta(j^{2d})\), infeasible for \(j\sim n\).
- **Resolvents:** minimal degree is \(\ell(k)\) (smallest prime factor of \(k\)); for prime \(k\sim n\) it is \(k\), no constant-degree resolvent; composite small factors only give divisibility/small-factor filtering after building the degree-\(k^2\) map, and do not identify \(k\bmod n\).

Thus the only "algorithm" visible from this surface is trivial small-\(k\) exhaustive search (try \(j=1,2,\dots\) with scalar multiplication), already subsumed by exhaustive search/BSGS; there is no polynomial-method or resolvent-method attack and no \(O(n^{1/3})\)/ECDLP claim.

### 6.3 Stopping rule

**Stop/exclude** the method as an ECDLP route if it requires constructing or factoring \(\varphi_k=A_k/B_k\) (degree \(k^2\)) or a resolvent of degree comparable to \(k\) for an unknown \(k\sim n\), or if its only discriminating test reduces to checking \(x([j^{-1}]Q)=x(G)\iff j\equiv\pm k\bmod n\) (scalar checks). The toy study stops at small \(k\le7\) where exact factorization is cheap; it provides no path to large \(k\).

### 6.4 Special-family and structural nuances

1. **Characteristic \(p\mid k\).** Our separable theory assumes \(p\nmid k\) (and \(p>3\)). If \(p\mid k\), the isogeny \([k]\) is inseparable; \(E[k]\) is not étale, \(\deg\varphi_k=k^2\) as a morphism still holds but the polynomial formulas lose leading coefficient \(k^2\equiv0\bmod p\), ramification is wild/different, and the division-polynomial/monodromy description changes (inseparable Lattès map). All toys have \(p>7>k\), so this case is excluded from the exact checks.
2. **\(2\)-power \(k=2^a\).** Since \([2^a]=[2]^a\), \(\varphi_{2^a}=\varphi_2^{\circ a}\) is an iterate of a degree-4 map; degree \(4^a=k^2\). The cover is imprimitive with quadratic/block systems at every stage (even \(k\) has \(\ell=2\) and degree-2 resolvents), and the \(2\)-adic representation can be non-cyclic as a \(\mathbb Z[\pi]\)-module (as seen for \(k=4,6\) on `E_A`). Cost is still exponential in \(a\) for the polynomial (\(4^a\)) versus \(a\) doublings for scalar multiplication; no gain.
3. **\(k=2\) versus \(k\ge3\) parity.** \(k=2\) is special: \(\infty\) is not a branch value, all poles are simple, and the Galois group collapses from \(E[2]\rtimes\{\pm1\}\) (order 8) to its \(V_4\) quotient of order 4 because inversion acts trivially on \(E[2]\). For even \(k\ge4\), inversion acts nontrivially on \(E[k]\); \(\infty\) is a critical value; finite \(2\)-torsion \(e_i\) are simple poles (not critical points) mapping to \(\infty\), whereas for odd \(k\) \(e_i\) are fixed unramified points.
4. **CM / special curves (\(j=0,1728\), supersingular).** The geometric monodromy over the algebraic closure is still \(E[k]\rtimes\{\pm1\}\), and branch values are still the \(2\)-torsion \(x\)-values (+\(\infty\) for \(k\ge3\)); in particular `E_A` (\(y^2=x^3-x\), \(j=1728\), \(p=43\equiv3\bmod4\), supersingular with trace \(0\)) behaves exactly as the general formulas predict. CM/supersingularity changes the arithmetic Frobenius matrix \(\pi\) on \(E[k]\) (hence factor-degree patterns for a given curve and modulus), but the pattern remains public \((E,j)\)-data; it does not create a low-degree resolvent or a \(Q\)-dependent scalar leak. Curves with extra automorphisms/rational isogenies could produce extra rational torsion/linear factors (as `E_A` does for \(j=2,4,6\)), but all are accounted for by \(|E[j](\mathbb F_p)|\) and are independent of \(Q\).
5. **Cofactor / non-prime group order / non-odd targets.** Our theorems assume \(Q\in\langle G\rangle\) with \(n\) odd prime and candidate \(j\) coprime to \(n\). For a curve with cofactor (as toy `E_A` \(h=4\), `E_C` \(h=2\)) the same \(Q\)-independence holds for \(Q\in\) the prime subgroup and all \(j=2,\dots,7\) since \(\gcd(j,n)=1\). If \(\gcd(j,N)\ne1\) or \(Q\) is outside the prime subgroup, the rational preimage \(P_0\) may fail to exist; Frobenius acts affinely \(T\mapsto\pi(T)+A\) on the \(E[j]\)-torsor (Kummer class \(A=P_0^\sigma-P_0\)), and pattern can depend on the coset; if \(2Q=O\), roots collide and the polynomial becomes non-squarefree (branch-value target, toy control). Neither provides a sublinear ECDLP attack.
6. **Sign ambiguity.** \(x(Q)=x(-Q)\); for trial \(j\), \(x(G)\) is a root iff \(jG=\pm Q\), i.e. \(j\equiv\pm k\bmod n\). If the full point \(Q\) is known, \(jG=Q\) pins \(j\equiv k\); the x-map alone cannot distinguish \(k\) from \(n-k\). This \(\pm\) ambiguity is inherent to the Lattès \(x\)-map and visible in `E_A` (\(n=11\): \(k=4\) and \(7\), \(k=5\) and \(6\)).

---

## 7. Toy implementation summary and runtime

**Script:** `mult_map_ramification_toy.py`. **Output:** `mult_map_ramification_output.txt` (ASCII, generated by `cmd /c "python mult_map_ramification_toy.py > mult_map_ramification_output.txt"`).
**Determinism:** fixed `random.Random(20261216)`; sympy 1.14.0 factorization over \(\mathbb F_p\); Python 3.13.14.
**Runtime:** total **1.796 s** (well under 2 min; output records the runtime of the run).

**What the script computes exactly:**
1. Three curves `E_A` (p=43,a=-1,b=0,N=44,n=11,h=4,full rational 2-torsion), `E_B` (p=23,a=1,b=4,N=29,n=29,h=1,irreducible 2-division), `E_C` (p=29,a=1,b=6,N=38,n=19,h=2,partial 2-torsion); generators found deterministically; point counts verified by enumeration.
2. Division polynomials and \(\varphi_k=A_k/B_k\) for \(k=1,\dots,7\); degree/leading-coefficient/gcd checks and point-formula verification on all \(E(\mathbb F_p)\) points and 8 deterministic \(\mathbb F_{p^2}\) points per curve (using Tonelli–Shanks in \(\mathbb F_{p^2}\)).
3. Critical polynomial \(C_k=A_k'B_k-A_kB_k'\): degree \(2k^2-2\), squarefree, factor degrees, critical values all 2-torsion \(x\)-values, hit all irreducible factors of \(f\), presence/absence of \(\infty\) as branch value, critical pole/nonpole counts versus formulas, 2-torsion dynamics (\(\varphi_k(e_i)=e_i\) for odd \(k\), poles for even \(k\)).
4. Abstract permutation monodromy on \(E[k]=(\mathbb Z/k)^2\) for \(k=2,\dots,7\): group orders, transitivity, branch reflection cycle types, product identity, Riemann–Hurwitz sum.
5. Specialized patterns for \(j=2,\dots,7\) on all three curves; comparison with prime-\(j\) Frobenius-orbit predictions; true/random/wrong-candidate controls; permuted-curve isomorphism control; special \(2\)-torsion target control; 72 factorizations in Section 5.
6. Cubic resolvent for \(k=2\) matching \(2\)-division polynomial factorization; minimal-resolvent-degree table for \(k=2,\dots,7\).
7. Cost/stopping-rule/nuance summary lines.

**Conclusion:** For the multiplication-by-\(k\) Lattès map, ramification, critical values, monodromy structure, division/dynatomic factorization, and low-degree resolvents are either \(k\)-independent public curve data or depend on \(k\) only through degree-\(\Theta(k^2)\) objects that are infeasible for \(k\sim n\); specialized factorization patterns depend on curve and trial \(k\) but not on the target \(Q\), and the only target-dependent check is the tautological \(\pm\) scalar-multiplication relation. The route is falsified as a generic non-generic ECDLP speedup; no \(O(n^{1/3})\) or practical ECDLP claim is made.

## Audit note (`MULT_MAP_RAMIFICATION_AUDIT.md`, negative/stop verdict stands)

Replay280 lines identical mod runtime1.29-1.39s vs1.796; counts verified; degrees/
shape/coprime/pole/ramification/branch values/PCF/critical orbits/RH2k^2-2;
monodromy E[k]⋊±1 order2k^2 k>=3,V4 permutation k2; specialized factor pattern
Frobenius on E[j] Q-independent; x(G) root iff j=±k; resolvent smallest prime/block
systems/cubic public; cost/stop/k vs k+mn/sign/no claim. Corrections:
1. RH arithmetic typos note lines182-183: odd4*(k^2-1)/2=2k^2-2; even3(k^2/2)+
   (k^2-4)/2=2k^2-2; script/output values correct.
2. k2 postcritical set still {e_i,infinity}(e_i->infinity); only critical VALUES
   omit infinity.
3. "Only linear root changes with Q"/"only Q-dependent root" inaccurate: factor-
   degree pattern Q-independent but other root values x(P0+T) also move; E_A j2
   four rational linear roots all depend Q.
4. k2 closure group E[2]⋊±1~E[2]xC2 order8; V4 is permutation image on roots.
5. Summary critical-point characterization misses P not in E[2] (odd-k T_i
   unramified); exact finite critical set x(E[2k]\\E[2]); disjointness needs
   0!=k mod n else Q->O orbit hits infinity.
6. p|k caveat not merely zero lc; p=k=5 deg B5=20,lc4,C5=0; qualitative stands.
7. Minor72 counter undercounts Sec5 total calls; sequential division-poly loop
   O(k^5) naive/O~(k^3) fast vs binary O(k^4)/O~(k^2); storage2k^2+1~2^513
   field elems factor2; one E_B Fp2 point rational. No O(n^(1/3))/ECDLP claim.
