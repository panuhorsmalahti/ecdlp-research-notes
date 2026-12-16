# Audit of EVTRAPPER "secp256k1 vs Zhang": counting, cost, Lean, and time conversions

16 Dec 2026

Sources audited:
- `temp/opencode/secp256k1vsZhang.txt` (review, 9 pp.)
- `temp/opencode/ec_dlog_sqrt12_full.txt` (Zhang preprint, 37 pp.)
- `RESEARCH_LOG.md` Sec. 283.
- Public repo `https://github.com/kzoacn/math` at `main`: `paper.pdf` SHA-256 matched the published `SHA256SUMS.txt` (`fc682a2f...`), as did `build/shells.tex` (`4631306b...`) and `build/gaussian.tex` (`246cdfb3...`). I fetched and inspected `lean/ec-dlog-sqrt12/{README.md,RateSqrtTwelve.lean}`, `lean/ec-dlog-lean/certified/ECSolve/{Specification.lean,Verification.lean,PrimaryInput.lean}`, `proof-guide.md`, and the TeX for Sections 2, 6, and Appendix A.4. No Lean toolchain run was performed here; the independent 63-proof companion archive is not in the repo/temp files and its pass count was not reproducible from what was supplied.

Bottom line: the review's secp256k1 parameter, count, and time-conversion arithmetic is essentially correct, subject to explicitly stated paper-level assumptions. Its Lean-scope description is correct and matches Zhang's own disclosures. Its conclusion is overbroad: a fixed-prime cost floor does not refute an asymptotic \(L[1/2]\) theorem, Theorem 1.1 is a different formally verified algorithm, and several of the "structural breaks" used in the conclusion are contradicted by the official TeX source.

---

## 1. Parameter instantiation and radix checks

For secp256k1, \(p=2^{256}-2^{32}-977\), \(n=3+\lceil\log_2 p\rceil=259\), \(r=\#E(\mathbb F_p)\) as in SEC 2.

| Quantity | Review / paper (4.1) | Exact check |
|---|---:|---|
| \(n\) | 259 | \(\lceil\log_2 p\rceil=256\), so \(3+256=259\) |
| \(a=\lceil\sqrt n\rceil\) | 17 | \(\sqrt{259}=16.0935\ldots\), ceiling 17 |
| \(d=\left\lceil\sqrt{12n/\lceil\log_2 n\rceil}\right\rceil\) | 19 | \(\lceil\log_2 259\rceil=9\), \(\sqrt{3108/9}=18.583\ldots\), ceiling 19 |
| \(g=\lceil a/d\rceil\) | 1 | \(\lceil17/19\rceil=1\) |
| \(A_{\rm rad}=2^{\lceil n/(2a)\rceil}\) | 256 | \(\lceil259/34\rceil=8\), \(2^8=256\) |
| \(B=A_{\rm rad}^2+1\) | 65,537 | \(256^2+1=65,537\) |
| \(Y=B^g\) | 65,537 | \(g=1\) |

Inequalities:
- \(B=65,537\) is odd.
- \(\log_2 B=16.0000220136\ldots\), so \(B^{17}=2^{272.000374\ldots}>2^{259}\).
- \(Y^{19}=B^{19}\ge B^{17}\) (trivial since \(Y=B\), \(d>a\)).
- \(gd=19\le a+d=36\).

Group-order division:
- \(\lfloor r/B^{15}\rfloor=65,521\) and remainder \(R=3.2356543756\ldots\times10^{69}\) satisfies \(0<R<B^{15}\).
- \(8aB^{15}=136B^{15}\le r<136B^{16}=8aB^{16}\) is true (\(136B^{15}\) has 248 bits, \(r\) has 256).
- Hence the order-search digit count is \(k_0=15<a=17\), and the initial logarithm query uses centers \(AB^{15}\) with \(0\le A\le\lceil r/B^{15}\rceil=65,522\), i.e. 65,523 centers, and vectors \(x\in\mathbb Z^{15}\) with
  \[
  u\equiv AB^{15}+\sum_{i=0}^{14}B^ix_i\pmod r,\qquad
  \sum_{i=0}^{14}x_i^2=J\le 17\cdot 32{,}768^2=a(B-1)^2/4 .
  \]

**Verdict: stands.** All parameter values and inequalities are exact.

---

## 2. Counting argument: \(V\), \(K_0\), \(N_{\min}\), hidden factor

### 2.1 Exceptional keys

With \(L=16{,}384\), the count of \(x\in\mathbb Z^{15}\) with \(\|x\|_1<L\) is
\[
V=\sum_{i=0}^{15}\binom{15}{i}2^i\binom{L-1}{i}
 =41{,}214{,}593{,}102{,}641{,}837{,}616{,}519{,}630{,}870{,}540{,}906{,}880{,}690{,}081{,}126{,}183{,}600{,}127
\]
(\(\log_2V=184.7492\ldots\)). Including 65,523 centers plus the three preliminary tests, the exceptional-scalar count is at most
\[
T_0=65{,}523V+3=2.70050378\ldots\times10^{60}.
\]
The extracted review text prints `255(65,523V+3) < r-1`; this is a PDF-extraction loss of superscript: the intended inequality is \(2^{55}(65{,}523V+3)<r-1\). With \(2^{55}\) it is true:
\[
2^{55}T_0/(r-1)=0.8402638\ldots<1,
\qquad
T_0/(r-1)=2^{-55.2511\ldots}<2^{-55}.
\]
Thus the exception fraction is \(<2^{-55}=1/36{,}028{,}797{,}018{,}963{,}968\), i.e. less than one key in 36 quadrillion (actually about one in 42.9 quadrillion). The counting argument itself is correct: choosing nonzero positions/signs/magnitudes or equivalently compositions in \(\{1,\ldots,L-1\}\) counts all vectors with \(\|x\|_1<L\), and each (center, vector) gives at most one residue mod \(r\).

### 2.2 \(K_0\) and \(C\)

- \(b=65{,}521\) is odd. In the base-\(B\) expansion \(r=bB^{15}+R\), \(\S4.3\) retains step \(bB^{15}\); the preceding endpoint \(D\) satisfies \(0\le D\le R<B^{15}\), so the endpoint sum \(F=bB^{15}+2D\) has position-15 digit \(b\) or \(b+1\).
- For a nonexceptional key, a successful initial sphere has \(\|x\|_1\ge L\). Replacing \(x_i\) by \(|x_i|\) preserves \(J\). The no-carry convolution contributes at least \(b|x_i|\) in the separate columns \(15+i\) for \(i=0,\ldots,14\), so the ordinary-net index norm bound satisfies
  \[
  H_W\ge bL=65{,}521\cdot16{,}384=1{,}073{,}496{,}064.
  \]
  With \(s\ge15\) columns, \(h_0\ge1\), and \(e_0\ge h_0H_W^2\), (5.2) gives
  \[
  K\ge K_0=128\cdot15^2\bigl((bL)^2+1\bigr)
   =33{,}188{,}941{,}423{,}396{,}572{,}393{,}600.
  \]
  This exact integer checks out.
- In the middle difference at \(j=0\), set \(z=\lfloor K/(2B^2)\rfloor\), \(k=B^2z\), \(\nu=1\), \(\ell=0\). Then \(H_{\lambda_0}=1\), \(H_{\lambda_1}=0\), exponent \(1+k\le K\), and the top-ball coordinate for \(k\) can equal \(z\). Because \(\S7.2\) bounds every coordinate on the full quadratic domain before cancellation/weights, any chosen \(C\) must satisfy
  \[
  C\ge\left\lfloor\frac{K_0}{2B^2}\right\rfloor
   =3{,}863{,}583{,}388{,}792.
  \]

### 2.3 \(N_{\min}\) and \(D_N\)

The review takes \(r_0\ge1\) shifted pair from the coupling of \(x_0\) with the lowest \(v\)-digit of the quotient \(k\) in (6.4), and \(E^*\ge0\). Then (7.4) gives
\[
N=1+E^*+3Kr_0(C^2+1)
 \ge N_{\min}=1+3K_0(3{,}863{,}583{,}388{,}792^2+1)
 =1{,}486{,}261{,}526{,}278{,}731{,}405{,}713{,}413{,}215{,}640{,}797{,}588{,}622{,}448{,}112{,}001.
\]
Checks:
\[
\log_2 N_{\min}=160.02423655\ldots,\qquad N_{\min}>2^{160}\quad\text{(by about }1.7\%\text{)}.
\]
Since \(Y^2=65{,}537^2=4{,}295{,}098{,}369\),
\[
D_N\ge \frac{N_{\min}}{Y^2}=3.460366675\ldots\times10^{38}
 =2^{128.0241925\ldots}>2^{128},\qquad >3.45\times10^{38}.
\]
The margin above \(2^{128}\) is thin (0.024 bits), so the exact integers matter; rounding \(N_{\min}\) down to \(2^{160}\) would not suffice because \(2^{160}/Y^2=2^{127.999956\ldots}<2^{128}\).

### Scope and unproved/interpretive steps

The arithmetic is exact **conditional on** the review's listed assumptions and on Zhang's paper-level (not Lean-checked) Sections 3–10 derivation:
- nonnegative base digits and separate columns in \(\S4.3\);
- the bounds (5.2), \(\S6.3\), (7.3)–(7.4);
- counting every scheduled node in \(\S10.1\), including nodes whose local sum is zero;
- reading \(C\) as a bound over the full quadratic domain (as \(\S7.2\) states);
- the \(r_0\ge1\) shifted-pair/coupling argument, and the assertion that the relevant group is among those scheduled by a successful query;
- it is one group/one direct query, not the whole ECDLP solver; it does not prove the fallback is compulsory, and it excludes \(<2^{-55}\) of keys.

The review generally states these caveats (Theorem 1 "PASS for the conditional count"; \(\S4.1\) "link to solver OPEN"; "gives no success probability"). The count is a handwritten audit, not a Lean theorem about Zhang's full machine. The specific "middle-slope break" does not invalidate the \(N_{\min}\) witness: \(\nu=1\) at \(j=0\) lies inside both the broken and corrected ranges, as the review notes.

**Verdict: arithmetic and conditional lower bound stand; scope is explicitly conditional and not an end-to-end machine proof.**

---

## 3. Pollard rho, time conversions, and cost claims

### Pollard rho with negation

With \(r=\texttt{FFFFFFFF...D0364141}\) (256-bit prime, \(2^{255}<r<2^{256}\)):
\[
\sqrt r=3.402823669\ldots\times10^{38},\qquad
0.886\sqrt r=3.014901771\ldots\times10^{38}=2^{127.825379\ldots}.
\]
At \(10^{24}\) operations/s and \(31{,}557{,}600\) s/year:
\[
\frac{3.014901771\times10^{38}}{10^{24}\cdot31{,}557{,}600}
 =9{,}553{,}647.21\ \text{years},
\]
i.e. about 9.55 million years; the review/Lean interval 9,553,647 to 9,553,648 years is consistent. (The factor 0.886 is the assumed SafeCurves rho-with-negation convention; the audit only verifies conversion from that premise.)

### Direct batch

The review's direct-batch figure uses both \(N_{\min}\) and the coarser \(2^{160}\) threshold:
\[
\frac{2^{160}}{10^{24}\cdot31{,}557{,}600}=4.6312192\times10^{16}\ \text{years}
\quad(46.31\ \text{quadrillion}),
\]
\[
\frac{N_{\min}}{10^{24}\cdot31{,}557{,}600}=4.7096786\times10^{16}\ \text{years}
\quad(47.10\ \text{quadrillion}).
\]
So ">46 quadrillion years" is correct. Note \(2^{160}/10^{24}=1.4615\times10^{24}\) **seconds**, not \(1.4\times10^9\) years; dividing by the seconds/year gives the \(4.63\times10^{16}\) years above.

### Cost expression and fallback

\[
Y^{10}+Y^6 n^{d/2}
 =65{,}537^{10}+65{,}537^6\cdot259^{19/2}
 =6.68901266\ldots\times10^{51}
 =2^{172.16013\ldots}.
\]
Review's "about \(2^{172.16}\)" is correct. The prefactor \(D^*\) in (10.5) is an unspecified \(2^{O(\sqrt n)}\) upper-bound factor and need not equal \(D_N\); an upper bound \(T\le D^*\cdot(\cdot)\) does not by itself establish a lower bound on \(T\). The review's direct-batch lower bound comes from the actual scheduled-node lower bound \(N\ge N_{\min}\), not from (10.5); that is the right direction.

Fallback cost: \(2^{255}<r<2^{256}\), so the full first-return cycle has between \(2^{255}\) and \(2^{256}\) successive additions; search for a uniform target averages about \(r/2\approx2^{255}\) and is worst-case \(<2^{256}\). "\(\approx2^{256}\)" is a valid order-of-magnitude/full-return statement (Lean records the \(2^{255}\)–\(2^{256}\) range), not a strict claim that every fallback takes \(r\) additions.

### Full-loop claim

Using \(Z=3{,}863{,}583{,}388{,}792\), \(b^*=2^{55}Z^2\), and
\[
A=324(17{,}895{,}698+1)(5{,}726{,}797{,}825+1)^2(Z^2+1),
\]
one gets \(\log_2(b^*A)=319.5154\ldots\) and therefore
\[
\log_2(N_{\min}\cdot b^*A)=479.5397\ldots>444.
\]
At \(10^{24}\) ops/s this is \(>10^{112.8}\) years, so "past \(2^{444}\) operations, or over \(10^{102}\) years" is true (and very conservative by ~35 bits). Two caveats:
1. It is conditional on the full-loop hypothesis ("visits every frequency tuple at cost at least one operation") and the static helper bounds in Theorem 3; the paper/Lean link remains OPEN as the review itself states.
2. The weakened displayed inequality \(L_0\ge b^*A>2^{140}P\) alone would give only \(\log_2(N_{\min}2^{140}P)=440.18\), not \(>2^{444}\); the \(2^{444}\) conclusion uses the stronger \(b^*A\) bound. Also, \(L_0\) counts short-record operations, not point additions.

### Apples-to-oranges caveat

The review compares scheduled polynomial evaluations with curve-point additions. This is not an operation-for-operation runtime comparison, and the review explicitly acknowledges it ("Each method counts a different operation"; "A point addition and a formula evaluation can take different times"; figures "illustrate the workload"). Moreover it charges 1 evaluation per operation at the same fictitious \(10^{24}\)/s rate as 1 point addition, which is generous to Zhang; if evaluations cost more, the gap is larger. It is a scale argument, not a theorem that Zhang's full solver is exactly 4.6e16 years or slower than rho by a precise factor. The batch lower bound is for one group of one query, not the complete direct ECDLP solver, so the full cost is at least this much and typically much more.

**Verdict: all stated time conversions and numerical comparisons are arithmetically correct (with the raw-text `255` read as \(2^{55}\)); the comparison is properly disclosed as illustrative, not like-for-like, and the full-loop figure is conditional.**

---

## 4. Lean, repo, asymptotic scope, and the review's conclusion

### What Lean actually contains

This part of the review **stands** and matches Zhang's own documentation:
- Zhang's `lean/ec-dlog-sqrt12` README says the numerical constant in Theorem 1.2 is a mathematical claim; `LocalTape`, `RateSqrtTwelve`, `AgainstV1` verify conditional implications, and "the checked implications do not establish `SearchAt (Real.sqrt 12)` or `OrderAndSearchAt (Real.sqrt 12)`."
- Zhang's preprint \(\S10\) "Scope of verification" says the explicit constant has no end-to-end formal verification, and \(\S2.2\) says the archived proof is for a different construction/algorithm with an unspecified constant.
- Theorem 1.1's `Verification.lean` proves `elliptic_discrete_logarithm : ∃ c, 0<c ∧ SearchAt c` and `order_and_logarithm` for a different algorithm; it does not prove the \(\sqrt{12}\) constant.
- The review's own "63 audit proofs" are from its independent companion package, not Zhang's repo (Zhang's repo records 17 named standalone declarations, 101+73+2 declarations, etc.). That exact count could not be independently rerun here; its scope summary is consistent with the official files.

### Specification.lean is public, not omitted/unseen

The review's claim that `Specification.lean` is omitted and the spec cannot be audited is **incorrect/overbroad**. Zhang's PDF \(\S2.1\) hyperlinks `Specification.lean` in the versioned archive; the repo README links `lean/ec-dlog-lean/certified/ECSolve/Specification.lean`; the file is present and contains concrete definitions of input/output encoding, `correct`, `correctPair`, `halts`, `rate`, `SearchAt`, and `OrderAndSearchAt`. `PrimaryInput.lean` carries `Fact p.Prime`, monic modulus, \(\Delta\ne0\), and P,Q. The sqrt12 checker checks the SHA-256 of the specification source. It is accurate only to say the file is not embedded in the 9-page preprint/review PDF, not that it is unavailable or unauditable.

### Fixed-prime test

The review's "one-prime test"/fixed-size theorem is mathematically correct: any finite \(T(p)\) can be absorbed by choosing a larger constant \(C\) in the schedule inequalities, and changing \(t(p)\) at one prime does not affect the eventual limit or eventually valid bound as \(q\to\infty\). The paper itself acknowledges bounded sizes/fallback. So the fixed-\(p\) floor does **not** refute an asymptotic \(T(q)\le \exp((\sqrt{12}+o(1))X_{\log q})\) statement. At \(n=259\), \(D_N>2^{128.024}\) only forces \(\log_2 D^* \ge 128.024\) at this size; since \(D^*=2^{C\sqrt n}\) has \(\log_2 D^*=C\sqrt n=o(X_n)\) relative to \(X_n=\sqrt{n\log_2 n}\), this is fully compatible with the asymptotic theorem.

### Paper already disclaims practical crossover/thresholds

Zhang explicitly states: "Neither time bound predicts a practical crossover" (p. 1); README "All time estimates are asymptotic"; \(\S4.2\)/\(\S4.3\) bounded input sizes handled by repeated addition/enumeration; \(\S10.5\) bounded sizes/fallback; no numerical value for \(D^*\) or the Theorem 1.1 constant. Thus the review's "three omissions" (no complete Lean for Thm 1.2, no numerical hidden costs, no starting field size) are real limitations for practical interpretation, but they are disclosed by the paper and do not by themselves invalidate the asymptotic assertions.

### Review's two "direct mathematical breaks" are contradicted by the official TeX

The conclusion that there is "no working algorithm" rests on two alleged breaks. Checking the hash-matching official TeX source:
- `build/shells.tex` (SHA-256 `4631306b...`, matching `SHA256SUMS.txt`) states in the middle range
  \[
  |\nu|\le B^{j+1}/2,\qquad |k|\le 1+2K/B^j.
  \]
  It does **not** state \(B^{j+1/2}\). The extracted PDF text `Bj+1/2` lost the superscript boundary; the review misread it as \(B^{(j+1/2)}\), producing the spurious "drops summands by factor \(\frac12\sqrt B>128\)" claim.
- `build/gaussian.tex` (SHA-256 `246cdfb3...`, matching `SHA256SUMS.txt`) explicitly defines
  \[
  G_{\epsilon\eta}=A_\epsilon\overline{A_\eta}
  \]
  and divides by \(\overline{\widehat A_*}\). The complex conjugations are present; PDF extraction drops overlines, which appears to have caused the review's "omits conjugation" claim.

Therefore, on the supplied/official version, the two structural breaks invoked to declare both theorems invalid do not stand, and the conclusion "no working algorithm and no auditable proof" is unsupported. This audit does not certify Zhang's AI-generated proof—human review is still pending and other gaps could exist—but the review's cited breaks are not valid evidence.

### Denominator blowup claim

The calculation \(H_1=\lfloor(4B)^2/12\rfloor=5{,}726{,}797{,}825\) is right, and a \(5.7\times10^9\)-dimension rational system is a devastating practical obstruction; determinant/denominator bit lengths growing like \(\Theta(gh^2B^2\log B)\) are plausible. But calling it an asymptotic "FAIL" overstates: as a function of \(\sqrt n\), such a bit length is \(2^{\Theta(\sqrt n)}=2^{O(\sqrt n)}\), exactly the scale Zhang absorbs into \(D^*\); the integer \(D_{\rm w},M_0,U_Z\) themselves have doubly exponential magnitude, while their bit lengths are exponential in \(\sqrt n\), and paper bounds bit lengths by powers of \(D^*\). It hurts constants/practicality enormously (and reinforces that secp256k1 is hopeless) but does not by itself refute the asymptotic leading constant.

### Overall verdict on the review's conclusion

- "Theorem 1.2 is only a mathematical argument with conditional Lean supplements; no end-to-end formal verification; no practical crossover given" — **stands** (already stated by Zhang).
- "A fixed-prime counting floor does not refute the asymptotic rate" — **stands** (review says this in its conclusion).
- "Theorem 1.1 and Theorem 1.2 are not valid for elliptic curves, including secp256k1; both are unaffected" — **overbroad/incorrect as stated**. A finite-size lower bound on one curve does not invalidate an asymptotic uniform theorem; Theorem 1.1 is a separate formally verified algorithm; the two cited direct breaks are contradicted by the official TeX; and the paper itself already disclaims practical crossover. What the count does establish is that the hidden \(D^*\) is huge at secp256k1 size and the construction has no practical effect there.

---

## 5. Implications for the practical \(O(n^{1/3})\) goal

1. **Practical relevance:** essentially none for 256-bit prime-field ECC. Even granting every paper/review assumption, one scheduled group already needs \(>2^{160}\) nodes (with hidden call multiplier \(D_N>2^{128.024}\)) and \(>46\) quadrillion years at \(10^{24}\) "ops/s"; the parameters force \(B=65{,}537\), \(a=17\), \(d=19\), and first-level weight tables of dimension \(5.7\times10^9\). Pollard rho needs \(\approx2^{127.83}\) point additions. Zhang's \(L[1/2]\) paper explicitly predicts no practical crossover and supplies no threshold.
2. **Asymptotic distinction:** even if the asymptotic theorem were fully repaired, \(L_q[1/2,\sqrt{12}]\) is an asymptotic subexponential statement, not a practical algorithm, not a lower bound for ECDLP, and not an \(O(n^{1/3})\) construction. The fixed-prime floor and this paper give no \(O(n^{1/3})\) or practical ECDLP claim.
3. **Potentially reusable components (speculative, none currently practical):**
   - regularized elliptic-net quotient/telescoping support weight (Prop. 3.2) as an algebraic zero/support indicator;
   - balanced base-\(B\) sphere isolation and digit recovery (Lemma 4.1);
   - late division/lifting in \(({\mathbb Z}/p^{e+1}{\mathbb Z})[t]/(f)\) to handle denominators divisible by \(p\) (Section 7);
   - exact integer reconstruction from auxiliary-prime CRT and quadratic-phase Fourier/Gaussian sums (Section 8/9/Appendix A), though the \(2^{O(s)}\) dimension factor with \(s=O(\sqrt n)\) and giant weight systems block practical use.
   These remain candidates for toy/small-component audits; nothing found here yields a practical or asymptotic \(O(n^{1/3})\) ECDLP algorithm.
