# Audit of the “secp256k1 vs Zhang” Review: Mathematical and Omission Claims

Audit file: `REVIEW_ZHANG_VS_SECP256K1_AUDIT.md`

Sources checked: the review text (`secp256k1vsZhang.txt`), Zhang's paper PDF and its official TeX source `hexagon-source.zip` from `ec-dlog-sqrt12-v1` (SHA-256 hashes match the repository `SHA256SUMS.txt`: `b9769c5d...` for the source ZIP and `fc682a2f...` for `paper.pdf`), and the public `kzoacn/math` repository at `main` and tag `ec-dlog-lean-v1`.

## Verdict summary

| Review claim | Audit verdict | Severity / fatality |
| --- | --- | --- |
| §6.2 middle-slope bound drops valid summands (`B^{j+1/2}` vs `B^{j+1}/2`) | **Refuted.** The paper prints `|\nu|\le B^{j+1}/2`, which is exactly the correct bound. The review misread a flattened PDF-text superscript. | None; no paper error. Fatal to this review ground only. |
| Appendix A.4 recursive Gram recovery omits complex conjugation | **Refuted.** The official TeX has `G_{\epsilon\eta}=A_\epsilon\overline{A_\eta}` and divides by `\overline{\widehat A_*}`. `*` is a child index, not conjugation. Plain-text extraction dropped the overlines. | None; no paper error. Fatal to this review ground only. |
| Lemma 6.1 / §7 doubly exponential denominator blow-up | **Partly verified numerically; “FAIL”/contradiction refuted.** `H_1=5,726,797,825` is exact, and a single full-size linear system is practically hopeless. But bit lengths are single-exponential in `\sqrt n`, within `D_*=2^{O(\sqrt n)}`; values are doubly exponential as explicitly allowed by `D_*`. | Real practical blow-up, **non-fatal** asymptotically and consistent with the paper’s own no-crossover caveat. |
| `Specification.lean` omitted; Theorem 1.1 unauditable | **Refuted as availability/scope claim.** The file exists publicly at `main` and tag `ec-dlog-lean-v1`, and the PDF itself hyperlinks it on p. 3. The narrower Lean-scope distinction (full Lean covers a different Theorem 1.1 algorithm; Theorem 1.2 has only conditional supplementary checks) is accurate and acknowledged by the paper. | Omission claim false/stale; no fatal paper defect from omission. |

## 1. Section 6.2 middle-slope bound

Let `T_l=l(l-1)/2`, `\lambda_j=B^{2j}/(4K)` for `j=0,\dots,g`, and `r=|\nu|/|k+1/2|=2|\nu|/|2k+1|`.

In the middle difference `H_{\lambda_j}-H_{\lambda_{j+1}}` for `j\in\{0,\dots,g-1\}`:

- If `k\ge 0`, the coefficient is `+1` on `\lambda_j(2k+1)\le 2\nu<\lambda_{j+1}(2k+1)`. Thus `\nu\ge 1` and `r\in[\lambda_j,\lambda_{j+1})`.
- If `k\le -1`, then `2k+1<0` and the coefficient is `-1` on `\lambda_{j+1}(2k+1)\le 2\nu<\lambda_j(2k+1)`. Dividing by the negative number flips the inequalities: `\nu\le -1` and `r\in(\lambda_j,\lambda_{j+1}]`.
- In both branches `\nu(k+1/2)>0`, and the paper’s closed inequalities `\lambda_j\le r\le\lambda_{j+1}` are valid.

On the support, with `E_l=T_l+T_{\nu+1}+\nu k`,
\[
T_{\nu+1}+\nu k=\frac{\nu^2}{2}+\nu\left(k+\frac12\right)
=\frac{\nu^2}{2}+|\nu|\left|k+\frac12\right|.
\]
Since `T_l\ge0` for every integer `l`, truncation at order `K` gives
\[
E_l=T_l+\frac{\nu^2}{2}+|\nu|\left|k+\frac12\right|\le K
\quad\Longrightarrow\quad
|\nu|\left|k+\frac12\right|\le K.
\]
Therefore
\[
|\nu|^2
=\left(\frac{|\nu|}{|k+1/2|}\right)\left(|\nu|\left|k+\frac12\right|\right)
\le \lambda_{j+1}K
=\frac{B^{2j+2}}{4},
\qquad
|\nu|\le \frac{B^{j+1}}{2}.
\]
Symmetrically,
\[
\left|k+\frac12\right|^2
=\frac{|\nu||k+1/2|}{|\nu|/|k+1/2|}
\le \frac{K}{\lambda_j}
=\frac{4K^2}{B^{2j}},
\]
so `|k+1/2|\le 2K/B^j` and `|k|\le 1+2K/B^j`, matching the paper.

**Paper vs review.** The official TeX (`build/shells.tex`, lines 101–104) explicitly states
`|\nu|\le B^{j+1}/2` and `|k|\le 1+2K/B^j`. The plain-text extraction flattened `B^{j+1}/2` to `Bj+1/2`; the review interpreted that as `B^{j+1/2}` and then “corrected” it to `(1/2)B^{j+1}`, which is the paper’s actual bound. Hence no valid summands are dropped from §6.3: the top-ball radius `V_*` is built from the paper’s correct `B^{j+1}/2` range. There is no repair or cost change needed. Even under the review’s hypothetical reading, replacing `B^{j+1/2}` by `B^{j+1}/2` for `j\le g-1` changes the bound by at most `\sqrt B/2` and remains `\le Y/2`, inside the `D_*`/`Y` allowances; so it would at worst be a non-fatal typo, not a structural break. As printed, it is simply correct.

## 2. Appendix A.4 complex conjugation

The official TeX (`build/gaussian.tex`, lines 100–114) states
\[
G_{\epsilon\eta}=A_\epsilon\overline{A_\eta},
\qquad
\left|\frac{\widehat G_{\epsilon *}}{\overline{\widehat A_*}}-A_\epsilon\right|\le\tau,
\qquad
\text{“divide by }\overline{\widehat A_*}\text{.”}
\]
Here `*` is a subscript index chosen as the child with largest approximate real diagonal entry, not a conjugation operator. The complex conjugate is the overline, and it is present on both `A_\eta` and `\widehat A_*`. Plain-text extraction drops overline rules, which is why `A_\epsilon\overline{A_\eta}` and `\overline{\widehat A_*}` appeared as `A_\epsilon A_\eta` and `\widehat A_*` in the extracted text.

The conjugation is mathematically required and correctly placed: the child sums `A_\epsilon` are complex because the rational quadratic phase contributes `e(Q)` factors (roots of unity), even though `Q` is rational. Their product `A_\epsilon\overline{A_\eta}` conjugates the phase and produces the difference `c'=c_\epsilon-c_\eta` used in the Poisson-summation computation of the Gram entry. Thus the recursive recovery divides by the correct conjugate; no phase error `e^{-2i\arg A_*}` occurs. The review’s phase-error algebra would be right only if the overline were genuinely absent, but it is not absent in the paper. A real/rational phase does not avoid complex sums; one could split real and imaginary parts instead, but the paper’s complex-conjugate formula is correct as written. No typo or fatality.

## 3. Lemma 6.1 and Section 7 denominators

**Verified arithmetic.** With `N_0=4B`,
\[
H_h=\left\lfloor\frac{hN_0^2}{12}\right\rfloor
=\left\lfloor\frac{4hB^2}{3}\right\rfloor.
\]
For secp256k1 parameters `n=259`, `a=\lceil\sqrt{259}\rceil=17`, `d=19`, `g=1`, `A_{\rm rad}=2^{\lceil259/(2\cdot17)\rceil}=256`, `B=256^2+1=65537`, we have `B^2=4,295,098,369` and
\[
H_1=\left\lfloor\frac{4B^2}{3}\right\rfloor
=5,726,797,825,
\]
matching the review. `H_1+2=5,726,797,827` is the worst-case ambient dimension.

**Linear system and bit length.** The proof of Lemma 6.1 works in `\mathbb Q[X]/(X^{H_h+1})\oplus\mathbb Q`, whose dimension is `H_h+2`, retains at most `H_h+2` vectors, and solves the functional system on those retained vectors. Thus the final matrix has size **at most** `H_h+2` (not necessarily exactly `H_h+2` in every instance). Retained polynomial coefficients are bounded by `(1+2\sqrt{H_h})^{2h}`, so taking a determinant of a pivot minor gives a common denominator whose bit length is
\[
O\!\left((H_h+2)\bigl(h\log(H_h+1)+\log(H_h+2)\bigr)\right)
=O(h^2B^2\log B)
\]
per level; over the `O(g)` digit levels of a term this is `O(g\,h_{\max}^2B^2\log B)` (the review’s `\Theta(gh^2B^2\log B)` is an upper-bound scale, not a proved lower bound on the minimal denominator).

**Concrete scale.** For `h=1`, `\log_2(1+2\sqrt{H_1})\approx 17.2`, the determinant bound is already on the order of `3.8\times10^{11}` bits (tens of GB) for a single level; the matrix has about `3.3\times10^{19}` entries and naive exact elimination costs about `1.9\times10^{29}` operations. Actual grouped levels can have `h_j\ge2`, making `H_{h_j}` larger. This is indeed practically hopeless at secp256k1 scale, independently consistent with the paper’s own statement that its bound predicts no practical crossover and with its `Y^{10}+Y^6n^{d/2}` cost.

**Asymptotics and `D_*`.** With `a=\Theta(\sqrt n)`, `A_{\rm rad}=2^{\lceil n/(2a)\rceil}` and `\log_2 B=n/a+O(1)=\Theta(\sqrt n)`. Hence
\[
B^2\log B=2^{O(\sqrt n)}.
\]
Since `g=O(\sqrt{\log n})` and `h=O(\mathrm{poly}(n))` (in the actual grouping `h\le O(d)` at the leading scale), the bit length of `D_{\rm w}` is
\[
\log_2 D_{\rm w}=2^{O(\sqrt n)}=D_*
\]
in the paper’s notation. The **values** `D_{\rm w}`, `M_0=p^{e+1}`, and `U_Z` are doubly exponential in `\sqrt n` (`2^{2^{\Theta(\sqrt n)}}`), but the paper’s `D_*=2^{O(\sqrt n)}` is a bound on **bit lengths/operation counts**, not on the numerical values of those integers. Section 7 explicitly only claims `\log_2 M_0,\log_2 U_Z\le D_*` bits (and ring arithmetic costs a fixed power of `D_*`, still `2^{O(\sqrt n)}` in `O`-notation). Since `\log_2 D_*=O(\sqrt n)=o(\sqrt{n\log n})`, such factors do not change the leading constant `\sqrt{12}`. Thus the review’s step from “values are doubly exponential” to “contradicts `D_*` / FAIL” is invalid; the practical-blow-up observation is real but non-fatal to the stated asymptotic analysis. No correction to the paper is required here beyond noting that “polynomial bit length” in Lemma 6.1 means polynomial in `(B,h)`, i.e. `2^{O(\sqrt n)}` bits.

## 4. `Specification.lean`, archived Theorem 1.1, and Theorem 1.2 Lean scope

**File availability — review claim false/stale.** Raw fetches return HTTP 200, 4011 bytes, for
`https://raw.githubusercontent.com/kzoacn/math/main/lean/ec-dlog-lean/certified/ECSolve/Specification.lean`
and for the same path at tag `ec-dlog-lean-v1`. The preprint directory README links it as `../../lean/ec-dlog-lean/certified/ECSolve/Specification.lean`, and `paper.pdf` page 3 contains a live hyperlink to that tagged GitHub URL from `\formalurl{Specification}{Specification.lean}`. Its 98 lines define the input/output word encodings, `halts`, `rate`, `SearchAt`, `OrderAndSearchAt`, `correct`, and `correctPair`; the input promises (primality, irreducibility, nonsingularity, incidence) are documented in the module header. Therefore the specification is public and auditable; “unseen specification” is inaccurate. Literally, the `.lean` source is not printed inside the PDF, but it is not omitted from the public preprint materials.

**Lean scope — distinction verified.** The archived `ECSolve/Verification.lean` proves, among others,
`elliptic_discrete_logarithm : ∃ c : ℝ, 0 < c ∧ SearchAt c`,
`order_and_logarithm : ∃ c : ℝ, 0 < c ∧ OrderAndSearchAt c`,
`single_tape`, and `all_finite_fields`. This is the full formalization for the **archived Theorem 1.1 algorithm**, which the paper explicitly says uses a different search procedure and lattice routine from the sphere construction in Sections 3–10. For Theorem 1.2, the paper itself states that the explicit constant has no end-to-end formal verification; the supplementary Lean modules `LocalTape.lean` and `RateSqrtTwelve.lean` start from hypotheses (confined tape run / scan inequality and stage cost bounds), and `AgainstV1.lean` only checks the clock and halting interfaces. `proof-guide.md` confirms this. Thus the review’s statement that Theorem 1.2 has only conditional Lean checks while the full Lean proof covers the different Theorem 1.1 algorithm is accurate and already acknowledged by the paper; its only error is the availability/omission claim for `Specification.lean`.

## Bottom line

Of the four grounds audited, the two alleged direct mathematical breaks (Section 6.2 and Appendix A.4) are **false positives caused by plain-text extraction dropping superscript/overline formatting and misreading `*` as a conjugation symbol**. The Lemma 6.1/Section 7 denominator issue is a **real practical-cost warning** but **not an asymptotic contradiction** and does not invalidate the paper’s `D_*` budget. The `Specification.lean` omission is **factually wrong/stale**; the Lean-scope distinction is correct and disclosed by the paper. This audit refutes these specific review criticisms; it does not certify the paper’s theorem or its other numerical/Lean claims, which remain for human review. No `O(n^{1/3})`/ECDLP improvement is claimed.
