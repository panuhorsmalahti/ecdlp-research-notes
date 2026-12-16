# C12_DETECTOR_DEGREE_OPTION.md

**Assignment:** C12-08 (`CODEX_NEXT_IDEAS_12.md` lines 97-112, rules lines 1-20) — bound the degree/representation of any universal six-term detector/certificate at the original \(3b\) inputs on \(E^{3b}\).
**Date:** 16 December 2026.
**Deliverables (only these three files created; no existing file modified):**
- `C12_DETECTOR_DEGREE_OPTION.md` (this note)
- `c12_detector_degree_toy.py` (deterministic standard-library Python script)
- `c12_detector_degree_output.txt` (saved run; elapsed **7.138 s**; all assertions passed; seed 20261216)

**Scope and non-claims.** This is a lower-bound/rejection note for low-degree polynomial/rational compression of universal detectors at the original \(3b\) inputs, *before pair formation*. No `O(n^(1/3))` algorithm, no near-linear detector, no practical-ECDLP claim, and no generic leading-constant improvement is asserted. The note deliberately stops before inferring arithmetic-circuit time from algebraic degree: powering is cheap, and finite-field functions such as \(x^p-x\) vanish on all \(\mathbb F_p\)-points with modest degree. The actual subquadratic detector problem remains **[UNRESOLVED]**.

**Evidence labels.** `[PROVED]` analytic proof; `[EXACT]` exact integer/rational enumeration or exact linear algebra; `[TOY]` finite-field measurement; `[UNRESOLVED]` open dependency; `[STOPPED]` excluded inference.

---

## 1. Verdict in brief

1. **Divisor geometry is clean, in every characteristic.** Let three labeled disjoint lists have size \(b\), with coordinates grouped in blocks \(X=(x_1,\ldots,x_b)\), \(Y=(y_1,\ldots,y_b)\), \(Z=(z_1,\ldots,z_b)\) on an elliptic curve \(E/k\). For a support \(e=(e_1,e_2,e_3)\in C([b],2)^3\), set
   \[
   D_e=\Big\{\sum_{i\in e_1}x_i+\sum_{j\in e_2}y_j+\sum_{k\in e_3}z_k=O\Big\}\subset E^{3b},\qquad
   \mathcal H=\bigcup_e D_e .
   \]
   There are \(S=C(b,2)^3\) supports. Each \(D_e\) is a reduced irreducible smooth divisor isomorphic to \(E^{3b-1}\) (kernel of a split sum homomorphism), and the \(D_e\) are distinct. For every \(e\ne e'\), choose a coordinate in \(S_e\setminus S_{e'}\) and one in \(S_{e'}\setminus S_e\); the two sum-map rows have the identity \(2\times2\) minor there, so \(D_e\cap D_{e'}\) is smooth irreducible of codimension 2 (surjective split map \(E^{3b}\to E^2\)). This is verified combinatorially for all unordered support pairs at \(b=2,3,4\) (0, 351, 23220 pairs; `[EXACT]`).
2. **Exact generic completion count.** Fix the moving coordinate \(v=x_1\) and fix the other \(3b-1\) inputs to \(u\). Supports containing \(v\) number
   \[
   N_1=(b-1)\binom b2^2 = \frac{b^2(b-1)^3}{4}=\frac{2S}{b},
   \]
   giving \(N_1=1,18,108\) for \(b=2,3,4\). Each such support determines the unique completion \(x_1=-T_e(u)\). For generic \(u\) outside a proper closed exceptional set, these \(N_1\) values are pairwise distinct, avoid \(O\) and the fixed inputs, and are the only slice intersections with \(\mathcal H\):
   \[
   \#\big(E\times\{u\}\cap\mathcal H\big)=N_1=(b-1)\binom b2^2 .
   \]
   Over generic \(k\) the remainder vectors \(T_e\) are distinct formal linear forms (distinct 5-subsets of the \(3b-1\) fixed coordinates), so equality \(T_e=T_{e'}\) is a proper nonzero linear condition. This remains true in every characteristic including \(2,3\): the difference vector is nonzero on the symmetric difference of the 5-subsets (`[PROVED/EXACT]`).
3. **Exceptional sets, symmetries, negation, zero coefficients.** The generic slice excludes:
   - **base hit**: a support not containing \(v\) already sums to \(O\) on \(u\) (\(S_{\rm not}=C(b-1,2)C(b,2)^2\) conditions: \(0,9,108\) for \(b=2,3,4\)); then the entire slice lies in \(\mathcal H\), and every vanishing certificate restricts to the zero function identically;
   - **completion collisions** \(T_e=T_{e'}\) (raw \(\binom{N_1}{2}=0,153,5778\); distinct odd-character hyperplanes up to sign \(=0,73,1263\));
   - **completion at infinity** \(T_e=0\) (\(N_1=1,18,108\));
   - **completion=fixed collision** \(T_e+x_q=0\) (raw \(N_1(3b-1)=5,144,1188\); distinct odd-character \(5,111,792\));
   - poles/zero-components of the proposed certificate that depend only on \(u\), and special cancellations of the leading pole term.
   The closed forms verified at \(b=2,3,4\) are: odd characteristic collision forms \((P_0P_1^2-1)/2\) with \(P_0=1+(b-1)(b-2)\), \(P_1=1+b(b-1)+\binom b2\binom{b-2}2\) (and \(P_1=1\) at \(b=2\)), giving \(0,73,1263\); leading count \(\sim b^{10}/32\sim N_1^2/2\). In characteristic \(2\) signs collapse and weight-4 pair differences identify with 4-subsets, giving \(Q_0Q_1^2-1\) with \(Q_0=1+\binom{b-1}2\), \(Q_1=1+\binom b2+\binom b4\) (and \(Q_1=1\) at \(b=2\)), i.e. \(0,31,255\). The coefficient \(2\) in \(T_e+x_q=0\) vanishes mod 2 when \(q\in A_e\), but four other coefficients remain 1, so no form becomes zero; eqfix counts drop \(5,111,792\to5,66,432\) mod 2. Signed supports use unordered pairs (no \(2^3\) swap overcount), colors are labeled, and negation global maps \(\mathcal H\) to itself; at a fixed generic base, sign-pair conditions \(T_e+T_{e'}=0\) are separate proper hyperplanes (in char 2 the diagonal \(2T_e=0\) is identically zero, leaving only non-generic self-negation). No support coefficient is zero (all six are 1); formal collision coefficients are \(\pm1\), completion=fixed coefficients are \(1\) or \(2\). A **negation-invariant** detector also vanishes at the negatives of completions and gets a doubled distinct-zero count in odd characteristic (`[PROVED/EXACT]`).
4. **Pole bound and degree corollaries `[PROVED]`.** Let \(F\) be a nonzero rational function on \(E^{3b}\) vanishing on \(\mathcal H\) (geometrically, over \(\bar k\)), and restrict to a generic moving-coordinate slice with \(D=N_1\) distinct affine completions. If the restriction \(f(t)=F(t,u)\) is not identically zero, then
   \[
   \deg\operatorname{div}_\infty(f)=\deg\operatorname{div}_0(f)\ \ge\ D=N_1 .
   \]
   Equivalently the pole divisor of \(F\) has intersection degree at least \(N_1\) with a generic coordinate line. Coordinate consequences when \(F=P/Q\) is a rational expression in affine Weierstrass pairs \((x_v,y_v)\) around the moving point (using pole orders 2 for \(x_v\), 3 for \(y_v\)):
   - affine polynomial (\(Q=1\)) of degree \(d_v\) in \((x_v,y_v)\): \(d_v\ge\lceil N_1/3\rceil\), i.e. \(1,6,36\) for \(b=2,3,4\);
   - polynomial in \(x_v\) only of degree \(e_v\): \(e_v\ge\lceil N_1/2\rceil\), i.e. \(1,9,54\);
   - rational \(P/Q\) with moving-variable coordinate degrees \(d_{P},d_Q\): \(d_P+d_Q\ge\lceil N_1/3\rceil\);
   - multihomogeneous block degrees \(w_1,\dots,w_{3b}\): every \(w_i\ge\lceil N_1/3\rceil\) and total block degree \(\sum w_i\ge 3b\lceil N_1/3\rceil\) (\(6,54,432\)); ordinary total degree satisfies \(d\ge\lceil N_1/3\rceil\).
   Asymptotically \(N_1\sim \frac14 r^{5/6}\), \(\lceil N_1/3\rceil\sim\frac1{12}r^{5/6}\), \(\lceil N_1/2\rceil\sim\frac18 r^{5/6}\).
5. **Exact finite-field Riemann-Roch confirmation `[EXACT]`.** On the ordinary curve \(y^2=x^3+3x+5/\mathbb F_{1709}\) (prime order \(r=1783\)) with actual coordinates of generic completions:
   - \(b=3,D=18\): evaluation of \(L(mO)\) has ranks \(17/17\) at \(m=17\) (kernel 0), \(18/18\) at \(m=18\) (kernel 0; sum completions \(293\ne0\)), \(18/19\) at \(m=19\) (kernel 1; explicit nonzero function verified to vanish at all 18 points);
   - \(b=4,D=108\): ranks \(107/107\) at \(m=107\) (kernel 0), \(108/108\) at \(m=108\) (kernel 0; sum \(1064\ne0\)), \(108/109\) at \(m=109\) (kernel 1; explicit witness verified on all 108 points).
   The \(x\)-only test has full column rank at degree \(\lfloor(D-1)/2\rfloor\) (9/9, 54/54); products over distinct \(x\)-values have degrees 18 and 102 and vanish at all completions. Random affine lines vanish at at most 3 completions by Bézout (observed maxima 2 and 1), so degree-1 candidates fail. General theory predicts kernel 1 at \(m=D\) iff \(\sum P_i=O\), else 0, and kernel 1 at \(m=D+1\); the exact rank assertions match.
6. **Small prime fields: counts collapse, but the geometric degree bound survives `[EXACT/TOY]`.** Exact additive enumeration over all \(p^{3b-1}\) fixed tuples, exact actual-curve \(b=2\) enumeration, and tiny/prime-order curve sampling show:
   - distinct completions \(D(u)\le |E(\mathbb F_p)|\) and (additively) \(D(u)\le p\); characteristic dividing \(N_1\) (2 or 3 dividing 18, 108) does not merge symbolic generic completions over \(\mathbb F_p(u)\), and linear sum forms stay separable; only finite-point collisions/base-hits multiply;
   - **p=2,b=4**: all \(2048/2048\) fixed tuples already have a base hit, so every \(\mathbb F_2\)-slice lies in \(\mathcal H\) and every universal certificate restricts to 0; **p=3,b=4**: \(176931/177147=99.878\%\) base-hit, max distinct 3, only 216 non-hit tuples; **p=3,b=3**: max 3, 94.239% base-hit; **p=5,b=3**: avg distinct 4.734, 84.512% base-hit;
   - random additive slices at \(b=4\): `allD_nonhit` \(=0\) at \(p\le211\), \(0.049\) at 509, \(0.229\) at 1009, \(0.764\) at 5003, \(0.8715\) at 10007, \(0.9835\) at 100003 (full tables in output); base-hit rates track \(1-e^{-S_{\rm not}/p}\);
   - random ordinary prime-order curve slices at \(b=4\): `allD_nonhit` \(=0.4428\) at \(r=1783\), \(0.8411\) at \(r=8087\), \(0.9444\) at \(r=26111\); completion-at-\(O\) and completion=fixed rates are visible and charged;
   - **existence via union bound `[PROVED]`**: each exception is a nonzero homomorphism fiber of probability \(1/|G|\). Raw counts \(S_{\rm not}+N_1+\binom{N_1}{2}+N_1(3b-1)\) are \(6,324,7182\) for \(b=2,3,4\); distinct odd-character counts are \(6,211,2271\). Thus at \(r=8087>7182\) (and \(>2271\)) a fully generic fixed tuple with 108 distinct completions exists on \(E(\mathbb F_{8087})\), even though random slices collide often;
   - **target-scale warning**: at \(b\sim r^{1/6}\), distinct collision forms \(\sim N_1^2/2\sim r^{5/3}/32\gg r\). The union bound fails and a random \(\mathbb F_p\)-base has collision probability \(\to1\) (expected collision count \(\sim r^{2/3}/32\); base-hit probability \(\approx1-e^{-1/8}\approx11.7\%\)). Finding a generic \(\mathbb F_p\)-slice by random sampling would cost \(\exp(\Theta(r^{2/3}))\)-scale trials. The degree theorem is not affected because it uses the generic base over the function field \(\mathbb F_p(u)\)/algebraic closure, not a random \(\mathbb F_p\)-point.
7. **Repeated/degenerate inputs and identically-vanishing controls `[EXACT/TOY]`.** Identical-per-color gives 1 distinct completion; copy-colors gives at most ~\(b\)-scale/finite symmetry classes (e.g. 34 vs 108 at \(b=4,p=100003\)); duplicate-within gives ~9; restricted small subgroup/torsion collapses to subgroup size (p=5 2-torsion slice has 4 distinct completions and is base-hit); all-zero gives 1 distinct completion and base-hit; forced-base-hit can leave 108 distinct completions yet makes the full incidence product **identically zero on the slice**. Slice products \(Q_{\rm contain}(z)=\prod_{S\ni v}(z+T_S)\) have degree \(N_1\): at generic \(p=10007,b=4\) they are squarefree with 108 distinct roots; at char 3 a non-hit slice has \(D=2\), \(Q_{\rm contain}=z^{54}(z-2)^{54}\), derivative identically zero (multiplicity divisible by 3, distinct-root bound still uses \(D=2\)); at char 2 the non-hit \(b=3\) example has mults 9/9 and nonzero derivative. Small-field zero functions: \(z^p-z\) (degree \(p\)) and curve function \(x^p-x\) (degree \(p\), pole order \(2p\)) vanish at every affine \(\mathbb F_p\)-point; on tiny curves \(N_E-1\le2p\) by Hasse, so root count sees \(D\le N_E-1\), never \(N_1\).
8. **Candidate functions, product certificate, representation.** A single support factor, a product over fewer than \(N_1\) completion factors, or any nonzero affine degree-1 line (≤3 zeros) fails universal vanishing on generic slices. The product over all \(N_1\) contain-\(v\) factors vanishes at all completions and is tight on the slice (degree \(N_1\) additive; for \(x\)-coordinates degree \(\#\)distinct \(x\)-values between \(\lceil D/2\rceil\) and \(D\)). Globally the explicit rational **incidence/product certificate**
   \[
   H=\prod_{e\in\mathrm{supports}}\frac{1}{x(s_e)},\qquad s_e=\sum_{i\in e_1}x_i+\sum_{j\in e_2}y_j+\sum_{k\in e_3}z_k ,
   \]
   is nonzero, has zero set **exactly** \(\mathcal H\) over any field (because \(1/x\) vanishes on \(E\) only at \(O\), order 2), and generic coordinate-line pole degree \(2N_1\) (each of the \(N_1\) factors containing \(v\) contributes degree 2; factors not containing \(v\) are nonzero constants). This is factor 2 above the exact pole lower bound \(N_1\) and is achieved by \(S=C(b,2)^3\sim r/8\) explicit factors; as an expanded rational polynomial its dense representation is enormous. No single factor/product-over-subfamily works.
9. **Cost and ceiling.** Per-variable degree lower bounds are \(\Omega(r^{5/6})\), total block multidegree \(\Omega(r)\), support count \(S\sim r/8\), factored storage \(\Theta(S\log b)=\Theta(r\log r)\) bits (indices/support references; far above the one-target \(N^{1+o(1)}=r^{1/3+o(1)}\) data scale), and dense polynomial evaluation is worse. Naive evaluation of \(H\) or hit detection costs \(\sim S\) factor checks (\(\sim r\)) or pair formation \(3M\) additions plus \(M^2\sim r^{2/3}/4\) hash probes, both above Pollard rho \(r^{1/2}\) and far above the budget \(N^{1+o(1)}\). **Ceiling:** reject any proposed universal detector/compression whose nonzero restriction to a generic slice (or whose per-variable coordinate degree/block multidegree) has pole degree \(<N_1\), affine polynomial degree \(<\lceil N_1/3\rceil\), \(x\)-degree \(<\lceil N_1/2\rceil\), or rational degree sum \(<\lceil N_1/3\rceil\). This is only a rejection rule for low-degree algebraic compression at original inputs; it does not bound circuit time (powering/Frobenius is cheap), does not cover functions of pair sums/auxiliary variables, and does not produce an algorithm for the budget.

---

## 2. Formal setting and exact support / divisor incidence

### 2.1 Lists, supports, sum-zero divisors

Let \(k\) be a field, \(E/k\) a smooth elliptic curve with identity \(O\) (in experiments \(k=\mathbb F_p\) ordinary prime-field curves). The input space is \(E^{3b}\) with coordinate blocks \(X,Y,Z\) of size \(b\), where coordinates are independent lists (we do not assume the \(3b\) points are distinct). Let
\[
\mathcal P=\binom{[b]}2,\quad M=|\mathcal P|=\binom b2,\quad S=M^3,\quad
\mathcal E=\mathcal P^3 .
\]
For \(e=(e_1,e_2,e_3)\in\mathcal E\), define \(S_e=\{x_i:i\in e_1\}\cup\{y_j:j\in e_2\}\cup\{z_k:k\in e_3\}\) (six distinct coordinate variables across the three labeled blocks) and \(s_e:E^{3b}\to E\), \(s_e(P)=\sum_{i\in e_1}x_i+\sum_{j\in e_2}y_j+\sum_{k\in e_3}z_k\). Let \(D_e=s_e^{-1}(O)\), \(\mathcal H=\bigcup_{e\in\mathcal E}D_e\).

**Proposition 2.1 (divisor structure, all characteristics) `[PROVED]`.**
1. Each \(s_e\) is a surjective homomorphism of abelian varieties because one coordinate appears with coefficient 1; its kernel is isomorphic to \(E^{3b-1}\), smooth and connected. The fiber \(D_e=s_e^{-1}(O)\cong\ker s_e\cong E^{3b-1}\) is a reduced irreducible smooth divisor of codimension 1 with multidegree 1 in each of its six involved coordinate blocks and 0 elsewhere.
2. The \(S\) divisors \(D_e\) are pairwise distinct. For \(e\ne e'\), choosing \(a\in S_e\setminus S_{e'}\) and \(b'\in S_{e'}\setminus S_e\), the \(2\times2\) minor of the two sum-map rows on columns \((a,b')\) is the identity, so \((s_e,s_{e'}):E^{3b}\to E^2\) is a split surjective homomorphism with connected kernel \(E^{3b-2}\). Hence \(D_e\cap D_{e'}\) is smooth irreducible codimension 2; no component containment occurs. This proof has no characteristic hypothesis (the differentials of coordinate sums are nonzero invariant differentials with coefficient 1).
3. The scheme-theoretic union has the components \(D_e\) once each generically; \(\mathcal H\) is its set of \(k\)-points/closed points. Over any extension, a point of \(\mathcal H\) is precisely a mixed six-term zero-sum hit support.

**Symmetries and algebraic bookkeeping.** Each support uses unordered pairs within each color, so swapping the two entries of a pair does not create a new support: ordered pairs would overcount each divisor \(2^3=8\) times. Colors are labeled; since coordinate blocks are distinct variables, swapping colors is a different divisor unless the input tuple is specialized (where lists may coincide — a nongeneric repeated-input control). Global negation \([-1]^{3b}\) maps \(D_e\) to itself (sum of negatives is minus the sum), hence \(\mathcal H\) is negation-invariant; on a slice, if \(x_1=-T_e(u)\) is a completion, then for the negated base \(-u\) the completion is \(-x_1=T_e(u)\), while for the *same* base \(u\), \(-x_1\) lies in a completion iff \(T_e(u)+T_{e'}(u)=0\) for some \(e,e'\), a proper sign-pair condition for generic \(u\). Thus generic completions need not be sign-closed; if a detector is required to be even/negation-invariant, vanishing at \(x_1\) forces vanishing at \(-x_1\), doubling the generic zero count in odd characteristic (and adding a spurious zero at each non-2-torsion pair). Support equations have all six coefficients equal to 1, never zero; formal difference equations have coefficients in \(\{-1,0,1\}\), completion=fix equations in \(\{0,1,2\}\). Zero coefficients arise only through (i) characteristic reduction \(2=0\) (handled below) or (ii) the zero polynomial/cancelled product control, not through a vanishing support coefficient.

### 2.2 Exact completion count on a generic slice

Fix the moving coordinate \(v=x_1\) (all coordinates are symmetric). Write a support \(e\ni v\) as \(e=\{v\}\cup A_e\) with \(A_e\) a 5-subset of the remaining \(3b-1\) coordinates. For fixed other inputs \(u=(x_2,\ldots,x_b,y_1,\ldots,z_b)\), define
\[
T_e(u)=\sum_{a\in A_e}u_a,\qquad c_e(u)=-T_e(u).
\]
The support equation on the slice \(x_1=t\) is \(t+T_e(u)=O\), so the unique completion is \(t=c_e(u)\), always a point of \(E\) (possibly \(O\)). The number of supports containing \(v\) is
\[
N_1=|\{e\ni v\}|=(b-1)\cdot \binom b2\cdot\binom b2=(b-1)\binom b2^2 .
\]
Equivalently, choosing a mate in the \(v\)-block (\(b-1\) choices), a pair from block 2 (\(M\)), and a pair from block 3 (\(M\)). Supports not containing \(v\) number
\[
S_{\rm not}=\binom{b-1}{2}\binom b2^2,\qquad S=N_1+S_{\rm not}.
\]
Useful exact identities:
\[
N_1=\frac{2S}{b},\qquad S_{\rm not}=\frac{b-2}{2}N_1,\qquad
N_1=\frac{b^2(b-1)^3}{4},\qquad S=\frac{b^3(b-1)^3}{8}.
\]

**Proposition 2.2 (generic slice count) `[PROVED]`.**
Let \(k\) be algebraically closed (or work over the function field \(k(u_c:c\ne v)\)). For generic \(u\),
1. all \(N_1\) linear forms \(T_e(u)\) (\(e\ni v\)) are distinct and nonzero, so the completions \(c_e(u)\) are \(N_1\) distinct points of \(E\setminus\{O\}\), none equal to a fixed input coordinate;
2. no support not containing \(v\) sums to \(O\) on \(u\), i.e. the slice is not contained in any \(D_{e'}\) with \(v\notin e'\);
3. the slice meets \(\mathcal H\) in exactly those \(N_1\) points (with multiplicity 1), so \(\#(E\times\{u\}\cap\mathcal H)=N_1\).

*Proof.* Two distinct supports \(e,e'\ni v\) give distinct 5-subsets \(A_e\ne A_{e'}\) (supports are sets of six distinct weighted coordinates; removing \(v\) leaves a 5-subset). Hence \(T_e-T_{e'}\) is a nonzero linear form in the algebraically independent \(u_c\); \(T_e\ne T_{e'}\) generically and \(T_e\ne0\) generically. Each condition \(T_e=0\), \(T_e=T_{e'}\), \(T_e+u_q=0\) (completion=fixed) is a proper hyperplane-type condition. For \(e'\not\ni v\), \(s_{e'}(u)=0\) is also a nonzero linear form; finitely many proper closed conditions have nonempty Zariski-open complement. On the complement, supports containing \(v\) contribute exactly \(c_e\), supports not containing \(v\) contribute none because their equation is independent of \(t\), and distinctness/avoidance gives multiplicity 1. \(\square\)

**Exact counts and formal exceptional hyperplanes.** Exact support enumeration (`[EXACT]`) gives:

| \(b\) | \(3b\) | \(M\) | \(S=M^3\) | \(N_1=(b-1)M^2\) | \(S_{\rm not}\) | unordered support pairs | collision forms \(T_e=T_{e'}\): Z-distinct / odd / F2 | eqfix forms \(T_e+x_q=0\): Z / odd / F2 | raw exception total | distinct odd-char exception total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 1 | 1 | 1 | 0 | 0 | 0 / 0 / 0 | 5 / 5 / 5 | 6 | 6 |
| 3 | 9 | 3 | 27 | 18 | 9 | 351 | 73 / 73 / 31 | 111 / 111 / 66 | 324 | 211 |
| 4 | 12 | 6 | 216 | 108 | 108 | 23220 | 1263 / 1263 / 255 | 792 / 792 / 432 | 7182 | 2271 |

Here "raw exception total" \(=S_{\rm not}+N_1+\binom{N_1}{2}+N_1(3b-1)\); "distinct odd-char total" replaces collision pairs and eqfix instances by their distinct projective hyperplanes in odd characteristic (`collision + S_not + N1 + eqfix` = \(0+0+1+5=6\), \(73+9+18+111=211\), \(1263+108+108+792=2271\)). Note that at \(b=3,4\) some pair-collision forms coincide: the distinct odd-character count is \((P_0P_1^2-1)/2\) and its leading term is \(b^{10}/32\), the same order and constant as \(\binom{N_1}{2}\sim b^{10}/32\), so asymptotically the coincidence only changes lower-order terms. In char 2, signs collapse and weight-4 symmetric differences identify with 4-subsets, giving \(Q_0Q_1^2-1\) distinct collision forms.

**Completion-at-\(O\)** forms \(T_e=0\) are \(N_1\) distinct remainder incidence vectors in every characteristic. **Sign-pair** forms \(T_e+T_{e'}=0\): over \(\mathbb Z\) there are \(108\) distinct at \(b=3\), \(2166\) at \(b=4\); over \(\mathbb F_2\) the diagonal \(i=j\) gives \(2T_e=0\) **identically** (each element is its own negative in an exponent-2 group; \(18\) and \(108\) zero forms), and the nonzero sign forms coincide with the collision forms (\(31\) and \(255\)). This is a genuine characteristic effect on exceptional equations, not a failure of the generic count \(N_1\): the generic completions over \(\mathbb F_p(u)\) are still distinct linear forms.

**Finite-field generic existence via union bound `[PROVED]`.** Suppose \(G=E(\mathbb F_p)\) is a finite abelian group. Each exceptional condition above (base hit, completion at \(O\), completion collision, completion=fixed) is the zero fiber of a nonzero group homomorphism \(G^{3b-1}\to G\) with coefficients in \(\{-1,0,1,2\}\); after choosing a coordinate with nonzero coefficient that is \(\pm1\) (or any coefficient nonzero in \(\mathbb F_p\), noting the coefficient-2 cases still have four coefficients 1), the homomorphism is surjective, so each condition has probability \(1/|G|\). The union bound gives:
\[
\Pr[\text{some exception}]\le \frac{N_{\rm exc}}{|G|},\qquad
N_{\rm exc}=S_{\rm not}+N_1+\binom{N_1}{2}+N_1(3b-1)=6,324,7182\ \ (b=2,3,4),
\]
and the sharper distinct odd-character count \(N_{\rm exc}^{\rm dist}=6,211,2271\). Therefore if \(|G|>N_{\rm exc}\) (or \(>N_{\rm exc}^{\rm dist}\) for odd \(p\) once each listed distinct hyperplane count is used; overlap between categories can only reduce the union), a generic fixed tuple exists in \(G^{3b-1}\). In particular at \(b=4\), \(r=8087>7182>2271\), so on the prime-order curve \(E(\mathbb F_{8009})\) of order 8087 there provably exists a fixed tuple with 108 distinct completions, no base hit, no completion at \(O\), and no completion=fixed collision. At target \(b\sim r^{1/6}\) the raw and distinct collision counts both grow as \(r^{5/3}/32\gg r\): the union bound is useless, and random \(\mathbb F_p\)-bases almost surely hit many collision hyperplanes (see Section 4). This does not weaken the algebraic degree theorem, which is proved over the function field/generic base.

---

## 3. The pole/divisor lower bound and degree consequences

### 3.1 Main theorem

Let \(F\in k(E^{3b})\) be a nonzero rational function on \(E^{3b}\) vanishing on \(\mathcal H\) (geometrically: \(F\) vanishes at every closed point of every \(D_e\) over \(\bar k\)). Let \(u\) be a generic fixed base for the other \(3b-1\) coordinates, and let \(f_u(t)=F(t,u)\in k(E)\) be the restriction to the coordinate line \(E\times\{u\}\) (where \(u\) is taken generically so no denominator/pole component contains the line and no zero component independent of \(t\) contains it; over \(K=k(u)\), \(f_u\) is a nonzero element of \(K(E)\)). Denote by \(D_u\) the number of distinct affine completions \(c_e(u)\) on this line. For generic \(u\), \(D_u=N_1\) by Proposition 2.2. Over a concrete finite-field slice \(u\in E(\mathbb F_p)^{3b-1}\), let \(D_u\) be the actual number of distinct completion points; the bound applies with this \(D_u\) provided \(f_u\) is not identically zero.

**Theorem 3.1 (pole/divisor bound) `[PROVED]`.**
If \(f_u\not\equiv0\), then
\[
\deg\operatorname{div}_\infty(f_u)=\deg\operatorname{div}_0(f_u)\ \ge\ D_u.
\]
In particular, for generic \(u\) over \(\bar k\) or the function field \(K=k(u)\),
\[
D_u=N_1=(b-1)\binom b2^2,\qquad
\operatorname{pole\_deg}_v(F)\ :=\ \deg\big(\operatorname{div}_\infty(f_u)\big)\ \ge\ N_1 .
\]
Equivalently, the polar divisor of \(F\) has intersection degree at least \(N_1\) with a generic coordinate line \(E\times\{u\}\); if \(F=P/Q\) with polynomials \(P,Q\), then the moving-variable polar/denominator complexity must be at least \(N_1\).

*Proof.* Every nonzero rational function on the smooth projective curve \(E\) has a principal divisor of degree 0, so the number of zeros counted with multiplicity equals the number of poles counted with multiplicity. Since \(f_u\) vanishes at each of the \(D_u\) distinct completion points, its zero divisor has degree at least \(D_u\); therefore its polar divisor has degree at least \(D_u\). For generic \(u\), \(D_u=N_1\) by Proposition 2.2. Restriction of the polar divisor \(P_F\) to a generic coordinate line is exactly the polar divisor of \(f_u\) (by generic transversality/avoidance of components depending only on base coordinates and cancellation loci). \(\square\)

*Exceptional cases.* (i) If \(u\) lies in some \(D_{e'}\) with \(v\notin e'\) (**base hit**), the whole line lies in \(\mathcal H\), and every \(F\) vanishing on \(\mathcal H\) has \(f_u\equiv0\); the zero count gives no lower bound (control in experiments). (ii) If \(F\) has a factor \(g(u)\) depending only on fixed coordinates, then at zeros of \(g\) the restriction is identically zero; generic \(u\) avoids such components. (iii) If \(f_u\) is identically zero because the chosen numerator/denominator expression is unreduced, cancel first; for a nonzero rational \(F\) the generic restriction is nonzero. (iv) If a completion is \(O\), then \(t=O\) is a zero of \(f_u\) in the projective curve; the divisor count still includes it. But for a polynomial in affine coordinates (Q=1) a nonzero function cannot vanish at \(O\) (it would have no pole and be constant zero), so a nonzero affine polynomial certificate automatically fails on a slice whose completion is \(O\); generic slices avoid \(T_e=0\). (v) Over small finite fields, \(D_u\) may be strictly smaller than \(N_1\), and \(f_u\) may vanish on all affine \(\mathbb F_p\)-points via Frobenius functions; then only \(D_u\) is enforced pointwise, while the geometric function-field bound still enforces \(N_1\) if \(F\) vanishes geometrically on \(\mathcal H\).

### 3.2 Coordinate degree consequences

Work locally in the moving variable \(v\), with affine Weierstrass coordinates \((x_v,y_v)\). On \(E\), \(x_v\) has a double pole at \(O\) and no other poles; \(y_v\) has a triple pole at \(O\) and no other poles. For a monomial \(x_v^a y_v^b\) define pole weight \(w=2a+3b\); for a polynomial \(R\) in \((x_v,y_v)\) (coefficients depending on the other coordinates/polynomial rational coefficients) let \(W_v(R)\) be the maximum weight \(2a+3b\) over its monomials, with \(W_v=0\) for constants. Then \(W_v(R)\le 3 d_v(R)\) where \(d_v(R)\) is the total degree in \((x_v,y_v)\).

**Proposition 3.2 (degree corollaries) `[PROVED]`.**
Let \(F=P/Q\) be a nonzero rational function on \(E^{3b}\) (as a rational expression in affine Weierstrass coordinate pairs), vanishing on \(\mathcal H\). Let \(d_v(P),d_v(Q)\) be the total degrees in \((x_v,y_v)\), and \(d(P),d(Q)\) the ambient total degrees. On a generic slice with \(D_u=N_1\):
1. \(W_v(P)+W_v(Q)\ge N_1\). Indeed \(P,Q\) as functions of \(x_v,y_v\) for fixed generic other coefficients have poles only at \(O_v\), with orders at most \(W_v(P),W_v(Q)\); the zeros of \(Q\) on \(E\) number at most \(W_v(Q)\), giving affine poles of \(P/Q\) at most \(W_v(Q)\) (after cancellation), and the pole at \(O_v\) is at most \(W_v(P)\); so total pole degree \(\le W_v(P)+W_v(Q)\). Hence
   \[
   d_v(P)+d_v(Q)\ \ge\ \left\lceil\frac{N_1}{3}\right\rceil .
   \]
2. If \(F\) is an affine polynomial (\(Q=1\)) of degree \(d_v\) in \((x_v,y_v)\), then
   \[
   d_v\ \ge\ \left\lceil\frac{N_1}{3}\right\rceil .
   \]
3. If \(F\) depends on the moving point only through \(x_v\) (polynomial in \(x_v\), coefficients in other variables), then \(W_v=2d_v\), so
   \[
   d_v\ \ge\ \left\lceil\frac{N_1}{2}\right\rceil ,
   \]
   and for a rational function of \(x_v\), \(d_P+d_Q\ge\lceil N_1/2\rceil\).
4. If \(F\) is multihomogeneous of block multidegrees \((w_1,\dots,w_{3b})\) in the \(3b\) point blocks (e.g. an expanded product/section before mixing variables), then each generic coordinate slice sees degree \(w_i\) in that block, so \(w_i\ge\lceil N_1/3\rceil\) for every \(i\) (using projective coordinates of the cubic embedding of degree 3; equivalently each block line bundle degree = \(3w_i\ge N_1\)), hence
   \[
   \sum_{i=1}^{3b}w_i\ \ge\ 3b\left\lceil\frac{N_1}{3}\right\rceil .
   \]
   For an ordinary (not multihomogeneous) polynomial of total degree \(d\), restricting to one variable gives only \(d\ge d_v\ge\lceil N_1/3\rceil\); a multihomogeneous decomposition can raise the total-degree requirement to the sum bound.
5. For generic \(P,Q\), the weights \(W_v\) are the actual pole orders (the leading coefficient in the moving variable is nonzero in the function field of the other variables), so these are sharp up to the integer ceilings and the factor between weight and ordinary degree; explicit tightness on slices is demonstrated in Section 5.

**Explicit product/incidence certificate and exact zero set `[PROVED]`.** For each support \(e\), let \(s_e:E^{3b}\to E\) be its six-term sum, and let \(h_e=1/x\circ s_e\), where \(x:E\to\mathbb P^1\) is the \(x\)-coordinate (degree 2). On \(E\), \(1/x\) has zero divisor \(2(O)\) and pole divisor (the degree-2 fiber \(x=0\)) with no other zeros; hence \(h_e\) vanishes exactly on \(D_e\) (order 2 along \(D_e\)) and has poles along the two fibers \(s_e^{-1}(\{x=0\})\). Define
\[
H=\prod_{e\in\mathcal E}h_e=\prod_{e\in\mathcal E}\frac{1}{x(s_e)}\in k(E^{3b}) .
\]
Then \(H\) is nonzero, its zero **set** is exactly \(\bigcup_e D_e=\mathcal H\) (no extra zero components, unlike functions with simple zero at O and a second zero fiber), and its polar divisor along a generic coordinate line has degree \(2N_1\) (each support containing \(v\) contributes the degree-2 polar divisor of a translate of \(1/x\); supports not containing \(v\) contribute nonzero constants; generic base avoids coincidences of zeros/poles). Thus it meets the absolute lower bound \(N_1\) up to the exact constant 2 forced by using \(1/x\) (any nonconstant map \(E\to\mathbb P^1\) with only zero at \(O\) has degree at least 2; a section of the full divisor \(\sum D_e\) is not a single principal function without a polar divisor). In the additive-linear model the analogous incidence polynomial is \(\prod_{e}(z_v+T_e(u))\cdot C_0(u)\), where \(C_0=\prod_{e:v\notin e}T_e(u)\); if any base support hits, \(C_0=0\) and the restriction is identically zero.

---

## 4. Finite-field / characteristic experiments and controls

All finite experiments are implemented deterministically in `c12_detector_degree_toy.py` (standard library only, saved output in `c12_detector_degree_output.txt`, elapsed 7.138 s). The tables below summarize the saved run; the output file contains complete tables and per-mode data.

### 4.1 Exact additive \(\mathbb F_p\) enumeration and random transition (`[EXACT]`, `[TOY]`)

Exact enumeration over all \(p^{3b-1}\) fixed tuples in the additive cyclic group \(\mathbb F_p\) (a formal-group/additive model of sum-zero constraints):

| \(p\) | \(b\) | \(N_1\) | tuples | avg distinct | max distinct | base-hit | allD nonhit | affine-generic | comp at O |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | 32 | 1.0000 | 1 | 0 | 32 | 16 | 16 |
| 2 | 3 | 18 | 256 | 1.9688 | 2 | 248 | 0 | 0 | 252 |
| 2 | 4 | 108 | 2048 | 1.9961 | 2 | **2048** | 0 | 0 | 2044 |
| 3 | 2 | 1 | 243 | 1.0000 | 1 | 0 | 243 | 162 | 81 |
| 3 | 3 | 18 | 6561 | 2.9342 | 3 | 6183 | 0 | 0 | 6417 |
| 3 | 4 | 108 | 177147 | 2.9963 | 3 | **176931** | 0 | 0 | 176931 |
| 5 | 2 | 1 | 3125 | 1.0000 | 1 | 0 | 3125 | 2500 | 625 |
| 5 | 3 | 18 | 390625 | 4.7338 | 5 | 330125 | 0 | 0 | 369825 |
| 7 | 2 | 1 | 16807 | 1.0000 | 1 | 0 | 16807 | 14406 | 2401 |

Key exact facts: \(b=2,N_1=1\) always has one completion, with \(O\)-completion exactly \(1/p\) of tuples; \(p=2,b=4\) every slice is base-hit and the full product is identically zero; \(p=3,b=3\) 94.239% base-hit, \(p=3,b=4\) 99.878% base-hit with only 216 non-hit tuples; \(p=5,b=3\) 84.512% base-hit and average distinct 4.734. Max distinct is capped by \(p\) even when \(p\mid N_1\) (2,3); no inseparable collapse occurs in the linear forms. Random sampling shows the transition as \(p\) grows past the exception scale; selected \(b=4\) rows:

| \(p\) | trials | avg distinct | max | allD nonhit | affine-gen | base-hit | comp at O |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1000 | 4.988 | 5 | 0 | 0 | .9980 | .9990 |
| 23 | 1000 | 22.511 | 23 | 0 | 0 | .9850 | .9830 |
| 101 | 1000 | 66.482 | 90 | 0 | 0 | .6690 | .6740 |
| 211 | 1000 | 84.816 | 107 | 0 | 0 | .3790 | .4080 |
| 509 | 1000 | 97.545 | 108 | .0490 | .0370 | .1800 | .2020 |
| 1009 | 1000 | 102.429 | 108 | .2290 | .2080 | .0920 | .1000 |
| 5003 | 2000 | 106.867 | 108 | .7640 | .7480 | .0180 | .0175 |
| 10007 | 2000 | 107.489 | 108 | .8715 | .8605 | .0125 | .0125 |
| 100003 | 2000 | 107.919 | 108 | .9835 | .9820 | .0020 | .0015 |

For \(b=3\), allD nonhit reaches .3925 at \(p=101\), .9225 at 1009, .9940 at 10007, .9973 at 100003. The values fit \(1-\exp(-(\text{number of distinct collision forms})/p-\text{base}/p-\cdots)\): at \(b=4,p=10007\), distinct collision forms 1263 give \(\approx1-e^{-0.126}\approx0.88\) no-collision, matching .8715; this is less than the raw birthday estimate \(\binom{108}{2}/10007=.577\) because several pair collisions occur on the same formal hyperplane at this small \(b\), but asymptotically distinct forms \(\sim b^{10}/32\sim\binom{N_1}{2}\). Base-hit and completion-at-\(O\) rates match exact expectation. At target \(b\sim r^{1/6}\), distinct collision forms \(\sim N_1^2/2\sim r^{5/3}/32\gg r\), so a random \(\mathbb F_p\)-slice is almost surely exceptional; the geometric theorem is over generic \(u\) in the function field, not over random \(\mathbb F_p\)-points.

### 4.2 Repeated/degenerate inputs and identically-vanishing slices

Modes tested in additive and prime-order curve groups: `random`; `identical_per_color` (one value per list); `copy_colors` (all three lists share the same entries); `dup_within` (entries repeated inside each list); `small_subgroup` (values in \(\{0,\pm1\}\), or torsion subgroup on curves); `forced_base_hit` (adjust a coordinate so a support not containing \(v\) sums to \(O\)); `all_zero`.

Representative results (`F_100003,b=4,N1=108`, 800 trials; and prime-order curve `p=26003,r=26111,b=4` 1000 trials) are:

| mode | additive avgD / maxD | additive base-hit | curve avgD / maxD | curve base-hit | curve comp at O | curve sign-pairs avg |
|---|---:|---:|---:|---:|---:|---:|
| random | 107.964 / 108 | .0013 | 107.754 / 108 | .0040 | .0030 | .197 |
| identical_per_color | 1.000 / 1 | 0 | 1.000 / 1 | .0010 | 0 | 0 |
| copy_colors | 33.994 / 34 | 0 | 33.997 / 34 | .0010 | .0010 | .009 |
| dup_within | 9.000 / 9 | 0 | 9.000 / 9 | 0 | 0 | .001 |
| small_subgroup | 6.644 / 11 | .9125 | 6.605 / 11 | .9300 | .9480 | 1.910 |
| forced_base_hit | 107.935 / 108 | 1.000 | 107.826 / 108 | 1.000 | .0040 | .208 |
| all_zero | 1.000 / 1 | 1.000 | 1.000 / 1 | 1.000 | 1.000 | 0 |

Repeated inputs crush completion diversity, create many completion=fixed/negation collisions, or force base hits. `forced_base_hit` is especially important: even with 108 distinct completions, the slice is entirely in \(\mathcal H\), so the full incidence product has base-support constant \(C_0=0\) and restricts to the zero polynomial identically; the zero count yields no degree information. The same happens on every \(\mathbb F_2\)-slice at \(b=4\) (`[EXACT]` 2048/2048). At `small_subgroup` on the \(p=5\) curve (2-torsion subgroup of size 4), a \(b=4\) slice has only 4 distinct completions and is base-hit; torsion confinement caps diversity by subgroup size.

### 4.3 Actual elliptic curves: tiny torsion/exhaustive and prime-order curves

Tiny ordinary curves with full real group-law tables (`[EXACT]` structure from element orders):

| \(p\) | curve | \(N_E\) | trace | exponent | cyclic? | notes |
|---:|---|---:|---:|---:|---|---|
| 5 | \(y^2=x^3+4x\) | 8 | -2 | 4 | no | full 2-torsion, \(E(\mathbb F_5)\cong\mathbb Z/2\times\mathbb Z/4\) |
| 7 | \(y^2=x^3+x+1\) | 5 | 3 | 5 | yes | prime order 5 |
| 11 | \(y^2=x^3+x+1\) | 14 | -2 | 14 | yes | |
| 13 | \(y^2=x^3+x+1\) | 18 | -4 | 18 | yes | |
| 17 | \(y^2=x^3+x+2\) | 24 | -6 | 24 | yes | |
| 19 | \(y^2=x^3+x+1\) | 21 | -1 | 21 | yes | |
| ... | ... | ... | ... | ... | ... | up to \(p=97\); \(p=67\) also noncyclic (order 56, exponent 28) |

**Exact \(b=2\) actual-curve enumeration** over all \(N_E^5\) fixed-other tuples: on \(p=5,N_E=8\), 32768 tuples, completion at \(O\) in 4096 \(=1/8\), completion=fixed collision in 15964; on \(p=7,N_E=5\), 3125 tuples, completion at \(O\) in 625 \(=1/5\), collision with a fixed point in 2101; every tuple's \(T+c=O\) verified in the real group table (`sum_ok=True`). Random \(b=3,4\) slices on these tiny curves (`allD_nh` always 0 since \(N_E\lesssim N_1\)) show avg distinct growing from ~7 to ~65 (b=4, p=97) and \(O\)-completion rates ~1/\(N_E\)-scale; base-hit rates decline from ~.99 at p=5 to ~.68 at p=97 for \(b=4\), and for \(b=3\) from .67 to .077; max distinct equals \(\min(N_1,N_E)\)-scale. At \(p=19,b=3\) one slice in 300 reaches 18 distinct despite \(N_E=21\); at \(p=67,b=4\) max distinct is 56 (capped by \(N_E=56\) and its noncyclic structure). On p=5, \(x^p-x\) vanishes at all 7 affine points with pole order \(2p=10\ge7\); on p=7, 4 affine points with pole order \(14\ge4\); the zero-on-all-affine-points control obeys the Hasse/pole bound \(N_E-1\le2p\).

**Prime-order ordinary curves verified by Legendre point counting and generator order** (`[EXACT]`): \(y^2=x^3+3x+5/\mathbb F_{1709}\) (\(r=1783\), trace \(-73\)), \(y^2=x^3+7x+9/\mathbb F_{8009}\) (\(r=8087\), trace \(-77\)), \(y^2=x^3+9x+4/\mathbb F_{26003}\) (\(r=26111\), trace \(-107\)); discriminants nonzero, orders prime, a point \(P\) with \(rP=O\) verified. Actual six-point EC sums on each curve confirmed the scalar index model (4 random support completions per curve checked to sum to \(O\)). Random scalar slices (which equal actual group law on prime-order groups) give at \(b=4\): `allD_nh` .4428/.8411/.9444 and `aff_gen` .4139/.8289/.9417 for \(r=1783/8087/26111\); `base_hit` .0600/.0122/.0061, `compO` .0600/.0133/.0033, `eqfix` .3533/.0950/.0322. At \(b=3\), `allD_nh` .9500/.9908/.9950; at \(b=2\), always 1 distinct completion, base-hit 0, `compO` 0 in the sampled trials (expected \(1/r\)). These match the distinct-hyperplane/finite-field exception accounting; e.g., at \(b=4,r=8087\) collision-free probability is about \(e^{-1263/8087}\approx0.855\) times base/no-\(O\)/no-eqfix adjustments, observed .841. The union-bound guarantee at \(r=8087>7182\) (or \(>2271\)) ensures at least one truly generic fixed tuple exists despite random collision rate.

### 4.4 Slice polynomials, characteristic-divisibility, Frobenius and candidate tests

- **Generic additive product:** \(p=10007,b=4\): base-hit false, \(D=108\), \(Q_{\rm contain}(z)=\prod_{S\ni v}(z+T_S)\) has degree 108, 108 distinct roots each multiplicity 1, derivative nonzero, base-support product \(C_0=7935\ne0\); full incidence product is \(C_0Q_{\rm contain}\ne0\) as a function on the slice and vanishes exactly at the 108 completions.
- **Characteristic 3 dividing \(N_1=108\):** found a non-base-hit slice with \(D=2\), \(Q_{\rm contain}\) degree 108 with root multiplicities \(\{0:54,2:54\}\), derivative **identically zero**; \(C_0=1\ne0\), so full product is a nonzero polynomial in \(z^3\) with only 2 distinct roots in \(\mathbb F_3\). This shows multiplicities can be divisible by the characteristic (derivative test alone is misleading), but the distinct-root lower bound uses \(D=2\le3=p\) and remains valid.
- **Characteristic 2:** \(p=2,b=3\) non-hit example has \(D=2\), degree 18 with multiplicities \(\{0:9,1:9\}\), derivative nonzero; at \(b=4\) there is no non-hit slice at all (2048/2048 base-hit), so full product is identically zero on every \(\mathbb F_2\)-slice.
- **Zero-on-all-points controls:** \(z^p-z\) vanishes at all \(p\) elements of every \(\mathbb F_p\) with degree \(p\); on \(E(\mathbb F_p)\), \(x^p-x\) vanishes at all \(N_E-1\) affine points with \(x\)-degree \(p\) and pole order \(2p\), and \(N_E-1\le2p\) by Hasse on the tiny curves checked. Thus if \(N_1\ge p\) a degree \(p\) polynomial can vanish at all completions without contradicting anything, because only \(D_u\le p\) distinct points exist; and a zero/identically-zero-on-slice function is a trivial control.
- **Candidate low-degree failures/vanishings:** additive generic slice \(D=108<p=10007\): a single linear factor \(z-c_0\) misses 107/108 completions; the product over 107 of 108 completion factors has degree 107 and misses 1 completion; the full product over all 108 has degree 108 and vanishes at all, and no nonzero polynomial of degree \(<108\) can vanish at all 108 points over \(\mathbb F_{10007}\). On the actual curve slices, Riemann-Roch ranks (Section 4.5) show no function with pole order \(\le D-1\) vanishes at all \(D\), and no \(x\)-polynomial of degree \(\le\lfloor(D-1)/2\rfloor\) does; random affine lines have at most 3 zeros (observed max 2 and 1), so degree 1 fails for \(D>3\).

### 4.5 Exact Riemann-Roch rank verification on actual completion points (`[EXACT]`)

On \(E:y^2=x^3+3x+5/\mathbb F_{1709}\), \(r=1783\), actual completion coordinates were obtained from a multiple table of \(P\). For \(L(mO)\), basis functions are \(1\), then for each pole order \(q=2,\dots,m\): \(x^{q/2}\) if \(q\) even, \(x^{(q-3)/2}y\) if \(q\) odd; \(\dim L(mO)=m\) for \(m\ge1\). Evaluation matrices at the \(D\) distinct affine completion points gave:

| slice | \(D=N_1\) | sum completions mod \(r\) | rank/cols at \(m=D-1\) (kernel) | at \(m=D\) | at \(m=D+1\) | distinct \(x\)-values \(n_x\) | rank/cols at \(x\)-degree \(\lfloor(D-1)/2\rfloor\) | line max zeros |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(b=3\) | 18 | 293 | 17/17 (0) | 18/18 (0) | 18/19 (1) | 18 | 9/9 at degree 8 | 2 |
| \(b=4\) | 108 | 1064 | 107/107 (0) | 108/108 (0) | 108/109 (1) | 102 | 54/54 at degree 53 | 1 |

At \(m=D+1\) a kernel vector was explicitly computed and its function verified to vanish at all \(D\) points. These exact ranks confirm: no nonzero rational function with pole only at \(O\) of order \(<D\) vanishes on the completions, no such function of order \(D\) exists when \(\sum P_i\ne O\) (Riemann-Roch), and a nonzero function of pole degree \(D+1\) at \(O\) does exist; the \(x\)-only degree lower bound \(\lceil D/2\rceil\) and the failure of linear candidates are confirmed. The exact pole bound \(D\) is therefore not an artifact of a coarse monomial weight; it is the actual Riemann-Roch dimension count over the finite field for these slices.

---

## 5. Cost accounting, representation size, and the stopping ceiling

### 5.1 Exceptional-set and genericity charges

At a generic slice the certificate must vanish at \(N_1=(b-1)\binom b2^2\) points. The exceptional conditions on the fixed tuple \(u\) are:

| condition | count (generic raw) | count odd-char distinct (b=2,3,4) | notes |
|---|---:|---|---|
| base hit (support not containing \(v\)) | \(S_{\rm not}=\binom{b-1}2\binom b2^2\sim r/8\) | same (0,9,108) | forces slice \(\subset\mathcal H\), restriction identically 0 |
| completion collisions \(T_e=T_{e'}\) | \(\binom{N_1}2\sim N_1^2/2\) | 0,73,1263 | distinct form count \(\sim b^{10}/32\sim N_1^2/2\); char2 0,31,255 |
| completion at \(O\) | \(N_1\) | 1,18,108 | affine polynomial cannot vanish at \(O\); rational can |
| completion=fixed input | \(N_1(3b-1)\) | 5,111,792 | coefficient 2 mod 2 drops count to 5,66,432 but forms stay nonzero |
| certificate zero/pole component depending on \(u\) | depends on representation | — | generic \(u\) avoids; multiplicity may blow up bits |
| sign-pair / negation conditions \(T_e+T_{e'}=0\) | \(\binom{N_1+1}2\) | 1,108,2166 over Z | relevant if detector even/negation-symmetric; diagonal 0 mod2 |

Raw exception total \(6,324,7182\) at \(b=2,3,4\); distinct odd-character total \(6,211,2271\). Over a finite group \(G=E(\mathbb F_p)\), each condition has probability \(1/|G|\); hence existence of a generic fixed tuple is guaranteed whenever \(|G|>N_{\rm exc}\) (e.g. \(r=8087>7182\) at \(b=4\)). Over the actual target \(b\sim r^{1/6}\), the number of distinct collision conditions is \(\sim r^{5/3}/32\gg r\): the union bound is vacuous, a random base has \(\sim r^{2/3}/32\) expected collisions and base-hit rate \(\approx1-e^{-1/8}\approx11.7\%\), so random sampling cannot instantiate a generic \(\mathbb F_p\)-slice (expected trials exponential in \(r^{2/3}\)). The geometric lower bound is obtained over the generic point of the base / function field \(\mathbb F_p(u)\), not from a random \(\mathbb F_p\)-point.

### 5.2 Per-variable degrees and representation size

Exact values (`[PROVED]` lower bounds):

| \(b\) | \(S\) | \(N_1\) | pole degree \(\ge\) | affine poly degree \(\ge\lceil N_1/3\rceil\) | \(x\)-only degree \(\ge\lceil N_1/2\rceil\) | multihomogeneous block sum \(\ge3b\lceil N_1/3\rceil\) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 | 1 | 6 |
| 3 | 27 | 18 | 18 | 6 | 9 | 54 |
| 4 | 216 | 108 | 108 | 36 | 54 | 432 |

Asymptotics: \(M\sim b^2/2\), \(S=M^3\sim b^6/8\sim r/8\), \(N_1\sim b^5/4\sim \frac14r^{5/6}=2S/b\), \(S_{\rm not}\sim S\sim r/8\), pole \(\ge\frac14r^{5/6}\), affine polynomial degree \(\ge\frac1{12}r^{5/6}\), \(x\)-degree \(\ge\frac18r^{5/6}\), rational degree sum \(\ge\frac1{12}r^{5/6}\), multihomogeneous block sum \(\ge\frac14r\). Exact integer projections at \(b=\lceil r^{1/6}\rceil\) from the script:

| \(r\) | \(\log_2 r\) | \(b\) | \(\log_2 N=b^2\) | \(\log_2 S\) | \(\log_2 N_1\) | \(\log_2\lceil N_1/3\rceil\) |
|---|---:|---:|---:|---:|---:|---:|
| \(2^{61}-1\) | 61.00 | 1150 | 20.33 | 58.00 | 48.83 | 47.25 |
| \(2^{127}-1\) | 127.00 | 2353974 | 42.33 | 124.00 | 103.83 | 102.25 |
| \(2^{255}-19\) | 255.00 | 6219777023951 | 85.00 | 252.00 | 210.50 | 208.92 |

**Dense representation.** A polynomial in \(6b\) affine coordinates with per-variable pair degree \(d\sim N_1/3\) has a dense monomial box of scale \((d+1)^{3b}\) (or at least that many coefficients in an expanded multihomogeneous form before relation reduction), overwhelmingly larger than \(N=b^2\) and even than \(r\). Even storing exponent vectors requires \(\Omega(3b)\) exponents; coefficients are \(\Theta(\log p)\)-bit field elements. A dense evaluation costs at least the number of nonzero coefficients / arithmetic circuit size; for generic dense polynomials that far exceeds the one-target budget \(N^{1+o(1)}=r^{1/3+o(1)}\).

**Factored exact product.** The explicit certificate \(H=\prod_{e\in\mathcal E}1/x(s_e)\) stores \(S=C(b,2)^3\sim r/8\) support labels (each six indices, \(O(\log b)\) bits per factor; total \(\Theta(S\log b)=\Theta(r\log r)\) bits of indices/metadata), plus addition-chain evaluation per factor; its zero set is exactly \(\mathcal H\) and its generic pole degree is \(2N_1\) (factor 2 above the pole lower bound). Evaluating \(H\) naively requires \(\Theta(S)\) factors; even checking whether some factor zero is the original six-sum existence problem. Pair formation gives \(3M=\Theta(N)\) pair points and \(M^2=\Theta(r^{2/3})\) hash probes/additions for a direct 3SUM detector, already above Pollard rho \(r^{1/2}\) and far above \(N^{1+o(1)}=r^{1/3+o(1)}\). Thus the explicit product/incidence certificate proves that the degree lower bound is of the right order and that an exact algebraic detector exists at original inputs, but it is not a near-linear detector.

**Evaluation controls and charges.** Sublinear evaluation claims must charge: construction of all \(S\) factors or all \(3M\) pair sums; support-index storage; field inversion/normalization costs (projective or batch inversion); exceptional-set handling if random slices are used; possible collisions/torsion and point-at-infinity handling; coefficient bit lengths; and rejection/restart costs, including the catastrophic expected number of random trials to find a generic \(\mathbb F_p\)-slice at target scale. No free precomputation, distinguished-point tables, or scalar labels are assumed.

### 5.3 Ceiling: rejection rule for low-degree compression

**Ceiling / stop rule `[PROVED]`.** Let a proposed universal detector/certificate on original inputs be represented by a nonzero rational function \(F=P/Q\) on \(E^{3b}\) (or its restriction to the affine coordinate ring) that vanishes on all mixed six-sum hits, and suppose its restriction to a generic moving-coordinate slice is not identically zero. Then:

- **Reject** if its generic polar/restriction pole degree is \(<N_1=(b-1)\binom b2^2\) (i.e. if its moving-variable polar divisor has degree below \(N_1\));
- **Reject** if an affine polynomial numerator/denominator has \(d_v(P)+d_v(Q)<\lceil N_1/3\rceil\), or an affine polynomial has \(d_v<\lceil N_1/3\rceil\);
- **Reject** if it is \(x_v\)-only of degree \(<\lceil N_1/2\rceil\) (or rational \(x_v\)-degree sum \(<\lceil N_1/2\rceil\));
- **Reject** a multihomogeneous block certificate with any block degree \(<\lceil N_1/3\rceil\) or total block degree \(<3b\lceil N_1/3\rceil\);
- **Do not accept** a slice that is base-hit (restriction identically zero), a zero function, or a finite-field zero-on-all-points function (\(z^p-z\), \(x^p-x\)) as evidence of detector power; such controls satisfy vanishing at completions with no discrimination and see only \(D_u\le|E(\mathbb F_p)|\) distinct points;
- **Do not infer** circuit time or an algorithmic lower bound from the degree bound. Powering/Frobenius computes high-degree functions in \(\operatorname{poly}(\log p)\) time; a small arithmetic circuit for a high-degree function, a pair-formation algorithm, or a non-polynomial detector is not excluded. The bound applies to algebraic compression at the original \(3b\) inputs before pair formation, not to functions of auxiliary pair sums or to circuits.

The remaining open problem is unchanged: find a detector near-linear in pair-list size \(M=N/2\) (cost \(N^{1+o(1)}=r^{1/3+o(1)}\)) with nonvanishing accepted-subset density, or prove one cannot exist. No `O(n^(1/3))` or practical-ECDLP claim is made here.

---

## 6. Evidence separation and file map

| Item | Status |
|---|---|
| \(D_e\) reduced irreducible distinct divisors; \(D_e\cap D_{e'}\) smooth codim2 via identity minor; all characteristics | `[PROVED]` + `[EXACT]` pair checks b=2,3,4 |
| Generic completion count \(N_1=(b-1)\binom b2^2\) = 1,18,108; identities \(2S/b\), \(S_{\rm not}=(b-2)N_1/2\) | `[PROVED]` + `[EXACT]` formal incidence checks |
| Exceptional hyperplanes, collision/eqfix counts, char 2 sign collapse and coefficient-2 behavior, closed forms | `[EXACT]` symbolic sets; `[PROVED]` nonzero forms |
| Pole bound \(\ge N_1\); polynomial degree \(\ge\lceil N_1/3\rceil\); \(x\)-only \(\ge\lceil N_1/2\rceil\); rational and multihomogeneous corollaries; exact product \(H\) zero set/pole \(2N_1\) | `[PROVED]` |
| Exact Riemann-Roch ranks on actual curve slices b=3,D=18 and b=4,D=108; x-degree rank; line bound | `[EXACT]` |
| Exact additive \(\mathbb F_p\) enumeration (p=2,3 b=2,3,4; p=5 b=2,3; p=7 b=2); exact actual-curve b=2 enumeration on p=5,7 | `[EXACT]` |
| Random/repeated/degenerate slice behavior; tiny and prime-order curve tables; mode comparisons; generic union-bound existence | `[TOY]` measurements + `[PROVED]` union bound |
| Characteristic multiplicity example (char 3 derivative zero, distinct D=2), char 2 non-hit b=3 and all-base-hit b=4; Frobenius/zero-on-all-points controls; candidate failures | `[EXACT]` / `[TOY]` finite controls |
| Asymptotic projection numbers, cost ledger, representation-size discussion, rejection ceiling | `[EXACT]` integer arithmetic with floating logs for audit; no algorithm claim |
| Near-linear \(M\)-cost detector, one-target budget algorithm, `O(n^(1/3))`/practical ECDLP, circuit-time lower bound from degree | **Not claimed / [UNRESOLVED] / [STOPPED]** |

**Files only created:** `C12_DETECTOR_DEGREE_OPTION.md`, `c12_detector_degree_toy.py`, `c12_detector_degree_output.txt`. No existing file was modified.
