# Binary-field polynomial-time DLP preprint (Zhang v1.3): source verification, mechanism, and transfer assessment

**Date:** 16 Dec 2026.
**Task scope:** read `RESEARCH_LOG.md` Sec. 281–285, inspect `kzoacn/math` tag `binary-dlog-v1.3` (the requested “branch” is actually the git tag `refs/tags/binary-dlog-v1.3`, commit `168dc1e3b353c9ebf66f97795c73689e6b26868b`; the only remote head is `main`), and read the workspace frontier/exhaustion documents for overlap.
**Deliverable:** this file only; no existing workspace files modified.
**Claim discipline:** this note makes no ordinary prime-field `O(n^(1/3))` ECDLP claim.

**Bottom line.** The preprint claims a deterministic polynomial-time algorithm for multiplicative DLP in `F_{2^n}^*` (not ECDLP), with a strong Lean-checked *existence* core for a polynomial-time single-tape machine, but unreviewed hand proofs for the sharp multitape exponents and only small/reduced experiments. Its mechanism is deeply characteristic-2 and multiplicative-group specific: a half-size additive-trace subset, two interpolations that read base-`q`/base-`s` digits through root multiplicities, an auxiliary ordinary curve over the *small* field `k = F_{s^2}` (`q = s^2`, `s ~ n`), plane sections of an elliptic quartic producing a homogeneous system over an unfactored composite `Z/L`, and a weighted-incidence / precision-`L^2` rank argument showing the scalar projection is a free line. None of these directly attacks the fixed `m=6` / 6SUM / bounded-decomposition bottleneck for ordinary prime-field ECDLP. The one concrete positive consequence is on the binary/extension track: combined with MOV/Frey–Rück (and a distortion map for supersingular curves), it implies deterministic polynomial-time ECDLP for binary-field curves with polynomial embedding degree, conditional on the preprint and asymptotically only. All six listed transferable-looking ideas are neutral-to-negative for the practical ordinary prime-field goal.

---

## 1. What is claimed, and what is actually verified

### 1.1 Problem and claimed theorem

Input: `n >= 1`, a monic irreducible `f in F_2[T]` of degree `n`, and nonzero `g,h in F = F_2[T]/(f)` in the power basis (`Theta(n)` input bits). The algorithm must return the exact order `e = ord(g)` and either the least nonnegative `x` with `g^x = h`, or a nonmembership witness `g^e = 1 != h^e` (with `e` minimal). It handles a non-primitive base and needs no supplied generator, order, advice, or factorization (`build/main.tex`, Theorem 1.1 “proposed main result”; `README.md`; `short-proof.md`).

Claimed bounds (deterministic classical multitape Turing machine, fixed number of tapes):
- Basic all-inclusive bound: `\tilde O(n^{14})` bit time including all preprocessing and `\tilde O(n^9)` working bits, where `n` is the field degree (= input bit length), and `\tilde O` suppresses fixed powers of `log(2+n)` (`build/cost.tex`, Section 7).
- Refinements: deterministic time `n^{max(10,4\omega_0+1)+o(1)}`; adaptive Theorem 15.1 (`build/adaptive.tex`) gives `n^{9.6617636348...+o(1)}` time (fixed rational ratios suffice for `n^{9.6618+o(1)}`), Corollary 21.1 (`build/projector.tex`) gives `\tilde O(n^{8.486})` working bits; Las Vegas expected time `n^{max(9,4\omega_0)+o(1)}` with `\tilde O(n^8)` space. The adaptive improvement uses `\omega_0 = 9/4` and fast matrix multiplication.
- The paper explicitly says it makes “no claim of practical efficiency at large input sizes” (`build/main.tex`).

The method first removes small prime-power factors from `M = 2^n - 1`: `M = S_0 L`, where `S_0` contains all full prime powers supported on primes `<= 2q` (found by trial division), and `L` is left unfactored. Work is modulo `L`; small-prime components are recovered by digit/Pohlig–Hellman-style lifting.

### 1.2 Lean proof scope

Verified in Lean 4.33.1 (`lean/binary-dlog/`):
- `BinaryDLP.polynomial_time : BinaryDLP.PolynomialTime` (`formal/BinaryPT/Solve.lean`), against `formal/BinaryPT/PublicStatement.lean` (definition at line 57). It proves *existence* of one finite deterministic single-tape Mathlib `TM0` machine with fixed alphabet/state/step polynomial: `exists a s' k' M, forall w, exists j <= (|w|+2)^{k'}, ...`, halting with a correct output on every input word, including rejection of malformed encodings. Validity, input/output encoding, and the output conditions (least `x`, exact order, nonmembership witness) are part of the public specification; no intermediate field, table, or promise is in the statement.
- A separate `priced/` Lean proof fixes the numerical single-tape exponent `k' = 2^{2^{1139}}` in `(N+2)^{k'}` (and `(3n+3)^{k'}` on legal degree-`n` inputs). The kernel checks program depth `H <= 23911` and `r + 200 + 4*23911 + 5 <= 2^{1139}`. The README itself says this huge bound “has little practical value.”
- Proof exports were checked by Nanoda 0.4.17, `con-ron`/`con-leche`, Lean 4.36.0 + paranoid, and matching-revision `lean4lean`; the only axioms are `propext`, `Classical.choice`, `Quot.sound`. A separate 101-line `Init`-only bit-level specification (`bare/BitDLPStatement.lean`) with equivalence proof yields `BitDLP.polynomial_time`; an abstract-field corollary is also Lean-checked.

Not fully formalized:
- The sharper bound `\tilde O(n^{14})` / `\tilde O(n^9)` is derived by a separate mathematical argument, not the Lean theorem.
- The multitape `n^{9.6618+o(1)}` time and `\tilde O(n^{8.486})` space bounds have separate hand proofs (`budget.tex`, `projector.tex`). Only selected ingredients and arithmetic inequalities have Lean proofs in seven supplementary `extra/` modules (diagonal shift, singular-grid pairings, two-precision test, image after a batch, inverse correction, polynomial-basis change, total rank loss, fixed-ratio arithmetic, window/annihilator/two-extraction pieces). `checks.tex` states these checks “do not cover the derivation of all operation counts, the complete multitape implementation or the running times of compiled programs.” The main Lean polynomial-time theorem is independent of the `n^{9.66}` refinement.

### 1.3 Experiments are limited

`experiments/binary-dlog/README.md` and `tests/README.md` confirm:
- Reference solver in integer-encoded binary polynomials plus 17 fixed-answer certificates at degrees `n = 40, 56, 64, 80, 88, 96, 128, 160, 200, 256`; some of these only verify final answers independently, not the solver. All 5,214 nonzero input pairs in degrees 1–6 are checked for the opaque-label conversion.
- Small end-to-end examples use *reduced* parameters: `q=128, d=3, L=16513=7^2*337` (`q=128` is not a square, the isogeny has degree 3, small primes remain in `L`, and a low-digit shift center was selected for the instance); `q=256, d=5, L=61681`; paired interpolation degrees 128/256 with auxiliary `q=256` (about 8,760 x 8,361 matrices, checks of 65,537 rows and 10 test elements, not a full sufficient-parameter solve).
- The interpolation lemma is tested standalone at `d=2,4,8`, `q=16384/65536`, table sizes 8,165–32,736, with exponents generated and withheld from the decoder; “These tests do not compute the logarithm table by circle equations.” There are 11 standard-library adaptive tests (plus a 12th singular-grid test needing NumPy/python-flint) on synthetic/reduced systems.
- The tests “exercise intermediate identities, small instances, and reduced parameter sets. They do not establish the general time bound or practical performance at large degrees.” There is no end-to-end run at the general sufficient parameters; runtimes cannot be used to infer the bit-time exponent.

### 1.4 Provenance and review caveats

- Author Kaiyi Zhang (Tsinghua University); version 1.3, 16 Dec 2026, 117 pages. `history.md` says v1.1–v1.3 changed only title/abstract/affiliation/citation/reference types; mathematical results, Lean proofs, and experiments are unchanged from v1.
- Provenance statement (README, `checks.tex`, `main.tex`): the author set the research objective; **OpenAI Codex contributed substantially** to algorithm design, derivations, formalization, programs, checks, and writing; **the text is primarily AI-generated**; as of this version **no part has been both checked and understood by a human**; the manuscript awaits external peer review, and independent examination of the specifications and mathematical arguments is “particularly important.”
- Credibility assessment: the single-tape polynomial-time existence theorem has unusually strong machine-checked support (modulo Lean/Mathlib/spec trust and human checking of the statement), but the sharp `\tilde O(n^{14})` / adaptive `n^{9.66}` bounds, all geometric/rank hand proofs, and the claimed practical scope have no independent human audit. The paper’s own disclaimers on practicality should be taken literally.

---

## 2. The mathematical mechanism

### 2.1 Parameters, embeddings, and the target/cofactor setup

For `n >= 4` the basic parameters (`build/parameters.tex`, `short-proof.md` §2) are:
\[
d=2n,\qquad s=2^{\lceil\log_2(32d)\rceil},\qquad q=s^2,\qquad
k=\F_q,\quad k_2=\F_{q^2},\quad J=\F_{q^d},
\]
\[
M=2^n-1,\qquad N=q^d-1,\qquad M=S_0L,\qquad R=\Z/L\Z,\quad \widehat R=\Z/L^2\Z.
\]
Thus `q=Theta(n^2)` asymptotically (with a large constant since `s >= 64n`), `F=F_{2^n}` embeds in `J`, `M | N` (because `s^d` is a power of 2 whose exponent is a multiple of `n`), and `L` is coprime to `2q` and unfactored. `q-1,q+1,2d` and all curve point counts are units mod `L` because prime factors of `L` exceed `2q` and Hasse counts lie in `(0,2q)`.

Put `u=s mod L`; then `u^2=q` and `u^d=1` in `R`. Since `(s^d-1)/L = S_0 \log_2 q (mod L)` is a unit, `u` lifts to `\hat u \in \widehat R^\times` with `\hat u^d=1` and
\[
q-\hat u^2 = L\cdot(\text{unit})\quad\text{in }\widehat R,\qquad q-\hat u^{-2}\in\widehat R^\times.
\]
(The earlier `shortparams.tex` can reduce `s` to roughly `8n` at the cost of more interpolation systems; `q` stays `Theta(n^2)`.)

Two tasks are separated:
1. **Decode a common power**: given values `\lambda(1+\beta z)^x` on a large trace-conditioned subset of `k^\times`, recover `x` even though `\lambda` is unknown.
2. **Build the table**: construct logarithms of linear factors `(1+\beta z)/(1+\beta z_0)` up to one common unit without knowing any individual logarithm.

### 2.2 Two interpolations and digit decoding (`build/interpolation.tex`)

For `c \in k^\times` and `\eta \in \F_2`, define the trace subset
\[
\Omega_c=\{z\in k^\times:\ \eta+\Tr_{k/\F_2}(z+c/z)=1\}.
\]
An Artin–Schreier quadratic twist count gives `|\Omega_c| > 2ds` (roughly half of `k^\times`). Let `\beta \in J` have degree `d` over `k`.

**Theorem 2.1 (selected linear factors).** Given `s,d,\beta,c,\eta` and a table `R(z)=\lambda(1+\beta z)^x` for `z\in\Omega_c`, `0\le x<N`, `\lambda\in J^\times` (unknown allowed), one recovers `x` in `O(q^3)` operations in `J` using two linear systems over `J`. Moreover, for fixed `z_0`, the ratios `(1+\beta z)/(1+\beta z_0)` generate `J^\times`.

Mechanism:
- Write `x = \sum_{i<d} x_i q^i`, `x_i = s a_i + b_i`, `0 <= a_i,b_i < s`. With `\beta_i=\beta^{q^i}`, `f_i(Y)=1+\beta_iY`, `g_i(T)=1+\beta_i^s T`, `F=\prod f_i`, `F_1=\prod g_i`, the first system is
  \[
  D(z^s)=R(z)A(z)\quad(z\in\Omega_c),\qquad D(0)=1,\qquad \deg D,\deg A\le ds.
  \]
  It is linear in coefficients of `D,A` over `J` (about `q` rows and `2ds+2` columns) and has the particular solution `D=\prod g_i^{a_i+1}`, `A=\lambda^{-1}\prod f_i^{s-b_i}`.
- **Multiplicity lemma.** If `W,G\in J[T]`, `\deg W,\deg G <= 2ds`, `W != 0`, and `W(t)=G(t^s)` on `\Omega_c`, then at every nonzero algebraic `\xi`, `[\ord_\xi W]_s <= 4d+4`. The proof writes the indicator of `\Omega_c` on `k^\times` as `U(T)+V(T^s)` modulo `T^{q-1}-1`, using the characteristic-2 trace (`U` collects half the Frobenius conjugates, `V(T^s)` the other half), separates residues mod `s` because `s >= 32d`, and uses a local Artin–Schreier equation `U^2+U=f^s+f` with the simple-pole parity argument.
- Applying the lemma to `W=D\prod g_i^{s-a_i}` and `G=\lambda A\prod f_i^{b_i+1}` bounds the root multiplicities `\nu_i=\ord_{\beta_i^{-s}}D` and `\mu_i=\ord_{\beta_i^{-1}}A` modulo `s` to within `e_0=4d+4` of the true digits: `[\nu_i-a_i]_s <= e_0`, `[\mu_i+b_i+1]_s <= e_0`. This determines the two halves of each base-`q` digit to short intervals of length `O(d) << s`.
- **Second interpolation (exact digit read).** Apply the known single shift `H=\sum (s u_i+v_i)q^i` centered near `s/2` (`u_i=[s/2-\nu_i]_s`, `v_i=[s/2+\mu_i+1]_s`) to the table; this replaces `x` by `x'=[x+H]_N` and centers every digit half near `s/2` with slack `e_0`, including all 0/1 carries. Re-run the system minimizing `\deg D` (or `\deg A`); the lemma forces canonical divisibility at every root (`\ge s`), then `\ge s+1`, so the canonical `D,A` is forced, digits `a'_i,b'_i` are read exactly, and `x'-H` recovers `x`. Uniqueness also proves generation of `J^\times` by the ratios (otherwise a proper-order table would be constant and admit exponent 0 with a different multiplier).

Cost: two systems with at most `q` rows and `2ds+2` columns, formed and solved in `O(q^3)` `J`-operations; `J` has bit size `O(d log q)=O(n log n)`.

### 2.3 Auxiliary ordinary elliptic curve and Frobenius point table (`build/parameters.tex`, `build/circles.tex`)

- Choose the next multiple of `4d` above `q`, `m=4d(\lfloor q/4d\rfloor+1)`, so `q < m <= q+4d` and `(q+1-m)^2 < q`. Waterhouse/Voloch give an ordinary curve
  \[
  E:\ y^2+xy=x^3+Ax^2+B,\quad B\ne0,\quad \#E(k)=m,
  \]
  with cyclic `E(k)`; pick `Q\in E(k)` of order `d`. This is found/exists by polynomial-time enumeration or CM construction; no unproved hypothesis.
- Let `\pi` be `q`-power Frobenius. Since `\pi-1` is separable and surjective on geometric points, choose `P` with `\pi P=P+Q` (Lang). Then `P\in E(J)`, its orbit has length `d`, and `\alpha=x(P)` has degree `d` over `k` (if `x(\pi^iP)=x(P)`, then `\pi^iP=\pm P`; `\pi^iP=-P` would force `2P=-iQ\in E(k)` and `2Q=O`, impossible). Set `\beta=1/\alpha`.
- The quadratic twist `E^{\rm tw}` (Frobenius `-\pi`) has `T=E^{\rm tw}(k)=\ker(1+\pi)`; its nonzero finite horizontal coordinates are exactly `\Omega_C` for `C=\sqrt B`, `\eta=\Tr_{k/\F_2}A`. Thus curve points index the trace subset.
- Take the quotient isogeny `\varphi:E\to E_1=E/\langle Q\rangle` (separable unramified degree `d`, defined over `k` since `\langle Q\rangle` is rational). Let `H=\langle Q\rangle`, `K=\varphi E(k)`, `G=E_1(k)`, `R_*=\varphi P`, and `X=E_1^{\rm tw}`, `\sigma=-\pi_1`, `T_1=X(k)`, `\Gamma=X(k_2)`, `j(U)=\iota(U-\sigma U)\in\Z/d` with `\iota:G\to\Z/d` tabulated by cosets. Then `|T|=|T_1|=2(q+1)-m\equiv2\pmod4`; `T_0=2T_1` is the odd-order subgroup, `T_1=T_0\sqcup(Z+T_0)`, `\varphi(T)=T_0`, and `x(U)\in\Omega_C` maps to `\varphi U\in T_0\setminus\{O\}`.
- The true table values are realized by an additive weight `w_E` on `E(k_4)` (and then `w` on `E_1(k_4)`): from a surjective logarithm `\Lambda:J^\times\to R` (which kills `k^\times` because `q-1` is a unit mod `L`), define `w_E(\pi U)=w_E(U)`, `w_E(U+Q)=q^{-1}w_E(U)`, and for functions `f` supported on `E(k_4)`, `\Lambda(f(P))=\sum_U \ord_U(f) w_E(U)`. This gives the desired identity
  \[
  2u^{-1}\big(d_{\varphi U_0}-d_O\big)=\Lambda(\alpha+x(U_0))
  \]
  for the true solution vector `d`, hence differences give `\Lambda((\alpha+z)/(\alpha+z_0))`.

### 2.4 Plane sections of an elliptic quartic and the linear system over `Z/L` (`build/circles.tex`)

- The two degree-two pencils with fiber sums `b+R_*` and `b-R_*` (`b=Z`, the nonzero order-2 point) embed `X` as a smooth `(2,2)` quartic `\jmath(X)\subset \Q=\P^1\times\P^1\subset\P^3`; `\Q(k)` is identified with pairs `(x,x^q)`. Boundary points are `z_t=f_+(t)`, `t\in T_1`; the rest are interior. Pencil values `\D=\{v(t)=[t]+[b-t]\text{ rational over }k\}` have size `\rho=q+1`.
- Variables: `d_a` for `a\in T_1` with symmetry `d_{-a}=d_a` (using the parity split), and `p_b(x)` for `x\in\P^1(k_2)` (`O(q^2)` variables). Equations are homogeneous over `R`:
  - **Fiber rows** for `t\in\Gamma`: `p_b(f_+(t))=\theta_b(t)+\theta_b(b+R_*-t)`, `\theta_b(t)=u^{-j(t)}d_{b-t-\sigma t}`; on the boundary `p_b(z_t)=(1+q^{-1})d_{b-2t}`.
  - **Circle/plane-section rows**: for `r\in T_0\setminus\{O\}` and `D,E'\in\D`, the translated divisor `C'=\tau_{-r}D+\tau_rE'` has degree 4, sum `2b`, distinct part sums `b-2r,b+2r` (`4r\ne O`), and is cut out by a unique plane `H_r(D,E')` on the quartic. Substituting `X_2=X_1^q` yields a degree-`q+1` Frobenius form `eX^{q+1}+\lambda X+\bar\lambda X^q+f` whose roots form a “circle” in `\P^1(k_2)` (q+1 distinct roots, or one root of multiplicity q+1 exactly for a tangent/rank-one plane; norm/trace cases handle infinity). Impose `\sum_x n_x p_b(x)=\sum_{t\in C'}\theta_b(t)`.
- There are `c=O(q^2)` columns, `a=O(q^3)` rows, and at most `q+5` nonzero entries per row. Existence of a genuine solution is proved from the true logarithm `\Lambda` via the divisor/weight identities (a principal-divisor relation on `E_1` becomes a linear relation among weights), not by knowing any logarithm. The matrix itself is built only from small-field arithmetic.

### 2.5 Weighted incidence, precision `L^2`, and the free projected line (`build/secants.tex`)

The hard point is that the homogeneous system has many nuisance `p_b` directions and is taken modulo an unfactored composite `L`; one must prove every solution’s scalar projection is a scalar multiple of the true one.

- The weighted incidence comparison (Proposition 5.1) states: for any two solutions `(d,p_b)` and `(d',p'_b)` satisfying the equations and scalar symmetries,
  \[
  d_a d'_{a'}=d_{a'}d'_a\pmod L\qquad(a,a'\in T_0\setminus\{O\}).
  \]
  Hence all `2\times2` minors of the scalar projection vanish.
- Proof structure: on the grid `\D^2`, define incidence matrices `M_r` between grid cells and points/circles; interior columns are graphs of projectivities of the pencil (via `2\times2` matrices `F_r(x)`), boundary columns use rational modifications `(I+J')/\rho - IJ'`, and tangent rows have a single 1. Weight special/tangent pairs `S=\{(v(t),v(t-R_*)):t\in\mathcal N\}` by `W_{D,E'}=1+q` for the `q` extra tangency contributions; define `h_0(D)=\sum_{t\in\mathcal N,v(t)=D}\chi(t)`, `\Psi(D,E')=(h_0(D)+h_0(E'))/W_{D,E'}`, `\chi(t)=\hat u^{-j(t)}`, `z_*=\hat u^2`.
- Three identities hold over `\hat R=\Z/L^2`:
  1. `M_r^{\mathsf T}W\Psi=0` (row/column sums);
  2. `\Psi^{\mathsf T}W\Psi = \frac{2m}{\rho}(q-z_*)(q-z_*^{-1}) \equiv L\cdot(\text{unit}) \pmod{L^2}` — using `q-\hat u^2=L\cdot\text{unit}`, `q-\hat u^{-2}` a unit, and exact identity `=\frac{4m(q-1)}{d}(s^d-1)`;
  3. `M_r^{\mathsf T}W M_{r'}=M_{r'}^{\mathsf T}W M_r` for `r'\ne\pm r` (Gram symmetry), proved by counting eigenlines of `F_r(x)^{-1}F_{r'}(y)` via the characteristic-2 equation `Y^2+Y=\det F\det G'/(B')^2`, the polarization `B_0(F,G)=\det(F+G)-\det F-\det G`, and matching coincident projectivities with tangent planes at the special pairs.
- Any solution satisfies `M_r p_b=d_{2r}\Psi\pmod L`. Lift two solutions arbitrarily to `\hat R`; their errors are multiples of `L`, so the weighted pairing of the two error equations vanishes (`L^2=0`). Mixed terms vanish by (1); subtracting the swapped `(r,r')` pairing kills the `p_b,p'_b` terms by (3), leaving `(d_a d'_{a'}-d_{a'}d'_a)` times `\Psi^{\mathsf T}W\Psi`. Since `\Psi^{\mathsf T}W\Psi=L\cdot\text{unit}` and the annihilator of `L` in `\Z/L^2` is exactly `L\Z/L^2`, the minor vanishes mod `L`.
- The true scalar projection `d^*` is primitive: its differences determine `\Lambda((\alpha+z)/(\alpha+z_0))`, the ratios generate `J^\times`, and `\Lambda` is onto, so the entries generate the unit ideal of `R`. A Bézout combination gives `d'_{a'}=(\sum c_a d'_a)d^*_{a'}` for every solution; combinations of solutions remain solutions. Therefore the projected solution module is **free cyclic of rank one**, generated by the unit multiples of `d^*`. This argument assumes nothing about the dimension of the auxiliary kernel and does not need any single scalar coordinate to be a unit. The same argument works modulo any divisor `D|L` (pair errors mod `D` with the true vector mod `L`), enabling composite-ring splits.

### 2.6 Solving over the composite ring, norm back to `F`, and small primes (`build/solution.tex`, `build/cost.tex`)

- The homogeneous system is solved directly over `\Z/L` without factoring `L`: maintain a `c\times c` matrix `B` whose image is the current solution module; for each row apply determinant-1 extended-gcd column operations to reduce the row action to `(r,0,...)`, then scale the first column by `L/\gcd(r,L)`. Redundant columns are allowed. To extract a primitive generator of the scalar projection, scan projected entries `b` with running `m=L`, update `m'=\gcd(m,b^{\lceil\log_2 L\rceil})` mod `m`, save the column on the unit component `m/m'`, and combine saved vectors by CRT; eventually `m=1` because the true projection is primitive. No coordinate is assumed to be a unit on all prime-power components.
- Set `b_z=2u^{-1}(d_{\varphi U_z}-d_{\varphi U_{z_0}})\pmod L`; then `b_z=\kappa\Lambda((\alpha+z)/(\alpha+z_0))` for a common unit `\kappa\in R^\times`.
- Return to `F`: choose the conceptual logarithm `\Lambda=\log_\gamma\circ\N_{J/F}\pmod L`. For each `w=g,h`, let `x_w=\kappa\log_\gamma w\pmod L`. Using `\Lambda` on the table ratios gives the identity
  \[
  w^{S_0b_z}
  =\N_{J/F}\!\left(\frac{\alpha+z}{\alpha+z_0}\right)^{S_0x_w}
  =\left(\frac{\alpha+z}{\alpha+z_0}\right)^{(N/L)x_w}
  =(1+\beta z_0)^{-(N/L)x_w}(1+\beta z)^{(N/L)x_w}.
  \]
  The left side is computable from `g,h` and the table `b_z`; Theorem 2.1 with `\beta=1/\alpha` recovers the integer `(N/L)x_w\in[0,N)`, exact division by `N/L` gives `x_w`, and the common unit `\kappa` cancels in `x_g X\equiv x_h\pmod L`.
- Handle a nonunit base by `r=\gcd(x_g,L)`: the large component has period `e_L=L/r`, is solvable iff `r|x_h`, and then `X` is obtained by dividing and inverting `x_g/r` modulo `e_L`. For each `p^a||S_0`, project `g,h` to the `p`-component via raising to `M/p^a`, compute the order and logarithm by digit lifting; combine all periods/solutions by CRT. This returns the exact order `e_g` and the least logarithm, or a verified nonmembership witness.

### 2.7 Faster adaptive version and hidden costs (`build/adaptive.tex`, `build/budget.tex`, `build/projector.tex`)

The adaptive improvement keeps the same parameter sizes but avoids eliminating all rows at once:
- Keep the reduced system `C_0p_b=0`, `M_rp_b=d_{2r}\Psi` (with transfer matrix `C_0=(q^3+1)I-qA\equiv I\pmod2` from `fast.tex`, odd small determinant bound `O(q^2)` in log).
- Given a candidate scalar vector/table at modulus `D|L`, form `V_z=G_z^{M/D}` and test `V_w^{\beta_z}=V_z^{\beta_w}` for all `z` in the order-`D` subgroup. Success certifies the candidate is the true table up to a common unit. If the test fails at `z`, comparison with the true vector forces a nonzero residual in at least one of the three grids indexed by `z,w,z_0`; thus at most three grids locate a violated row. This is the “witness” local test.
- Select batches of `p` rows/columns using rank tests on `\pi Z`, recursively separate columns with a prescribed unit-pivot family, maintain a compact inverse/projector with Schur-complement updates and a cache (`Eq. (15.x)` style formulas), freeze the small test cells common to all grids via the dual matrix `D_1\equiv I\pmod2` (`dual.tex`), and handle nonunit pivots at composite moduli by splitting `D` into coprime factors (keeping the one large child and restarting the others). Fast rectangular matrix multiplication (exponent `9/4` all-fields bound) and block/Krylov methods reduce time to `n^{9.6617636348+o(1)}`; panel/condensation/projector two-extraction refinements reduce working space to `\tilde O(n^{8.486})` bits.
- **Hidden costs / scale.** All `\tilde O`/`n^{o(1)}` hide fixed powers of `log n`, conservative constants, and thresholds. Basic parameters: `c=O(q^2)=\Theta(n^4)` columns, `a=O(q^3)=\Theta(n^6)` rows, row weight `p=q+5=\Theta(n^2)`, `n`-bit residues; basic time formula `\tilde O((a/b+1)c^2 n + apc n^2 + abcn + c^3n^2 + acn^3)=\tilde O(n^{14})`; space `O(c^2n)=\tilde O(n^9)` bits. At field degree `n=256` (same field bit-size as P-256's `F_p`), basic parameters give `d=512`, `s>=16384=2^{14}`, `q=2^{28}`, roughly `c\approx2^{56}` columns and `a\approx2^{84}` rows of 256-bit residues; even the short-parameter variant (`s\approx8n=2048`, `q\approx2^{22}`, `c\approx2^{44}`, `a\approx2^{66}`) is astronomically beyond practical memory/time, and the conservative leading bit cost is far larger than `2^{128}`. This is a theoretical polynomial-time result, not an attack on deployed binary fields at large sizes. Preparation includes field/J construction, root finding/splitting, curve search, quotient construction, enumerating `T,T_1,G,\Gamma`, and table/row preparation (`O(q^4)`–`O(q^6 n^2)` bit-time pieces), all dominated by the polynomial bound.

---

## 3. Transfer assessment for ECDLP

### 3.0 Our bottleneck and the coordinate mismatch

For ordinary prime-field ECDLP `E/F_p` with prime order `n~p` (256-bit curves: `n\approx2^{256}`, `n^{1/3}\approx2^{85.33}`), the current fixed-`m=6` index-calculus bottleneck is:
- Factor base size `B=n^\beta`; fixed `m=6` decomposition of a target point into a 6-sum (with signs) is a 6SUM / pair-sum membership problem over lists of size `B`. At the cube-root-compatible parameter `\beta=1/6`, `B=n^{1/6}\approx2^{42.67}`. Generic 3+3 MITM needs `B^3` table/query per target, `B^4=n^{2/3}\approx2^{170.67}` total; the full 6-sum-table/early-stop optimum over `\beta` for fixed `m=6` is `n^{6/11}\approx2^{139.64}`, still worse than Pollard rho `n^{1/2}=2^{128}` (and 5+1 `5/9`, 4+2 `4/7`, 3+3 `3/5` are worse). Reaching `n^{1/3}=B^2` at `\beta=1/6` would require per-target `O(B)` work after `O(N)` preprocessing, contradicting conditional 6SUM / linear-space 3SUM-indexing barriers; adaptivity in the bounded query models does not lower the worst-case per-target query count (`ALGEBRAIC_DECISION_TREES_OPTION.md`, `BATCHED_WEDGE_QUERY_TOY.md`).
- Sparse linear algebra over `\F_n` on width `B=n^{1/6}` costs `O(B^2)=n^{1/3}` with Wiedemann (dense `O(B^3)=n^{1/2}`), so **linear algebra is already at the target; relation generation/decomposition is the binding bottleneck.**
- Coordinate mismatch: scalar `k\in\Z/n` lives in the exponent/group, coordinates live in `\F_p`. Reducing mod `n` is not a ring homomorphism from `\F_p`, and ordinary prime-order curves have no rational small torsion, no useful small-degree endomorphism/pairing, and embedding degree generically exponential in `\log p`; `Hom(E(\F_p),\F_p^\times)=0` when `\gcd(n,p-1)=1`. Also `p=2^N` is exponential in the input bit length `N=\log p`, so there is no small-characteristic auxiliary subfield analogous to `k=\F_{s^2}` with `s~n` in the binary paper. (In ECDLP notation, the paper’s `n` is the input bit length `N`, while our `n` is the group order `2^N`; keep the two scales distinct.)

The binary algorithm operates on multiplicative groups of fields, where an unknown exponent is an actual field power `(1+\beta z)^x`; it never solves an additive elliptic-curve DLP. Its elliptic curve is an auxiliary device to generate linear relations among multiplicative logarithms of field elements via principal divisors. That is the structural reason none of its ingredients directly weakens 6SUM for `E(\F_p)`.

### 3.1 Common-unit ambiguity `\kappa` (solve `x_gX=x_h\bmod L` without individual logs)

**What it does.** The homogeneous system determines the logarithm table only up to a unit multiple; a common `\kappa` cancels in the linear congruence for the target, avoids needing a normalized generator/anchor log, and handles nonunit bases via `\gcd(x_g,L)`.

**Ordinary prime-field ECDLP.** The group `E(\F_p)` has known prime order `n` and `G\ne O` generates it; the discrete log is already unique mod `n`, and any common unit `\kappa\in(\Z/n)^\times` cancels automatically in `X=x_h/x_g\bmod n`. If one had a hypothetical linear system returning `b_i=\kappa\log_G(P_i)\bmod n`, the relation vector `\sum c_iP_i=Q` would indeed be independent of `\kappa` — but constructing that system without already knowing point relations/decompositions is exactly the missing step. Scaling all log labels by `\kappa` is an automorphism of the prime-order group, so this trick is invisible to generic/query lower bounds; it neither creates relation rows nor reduces the `B^4`/`n^{6/11}` decomposition cost. At `n^{1/3}` scale, normalization bookkeeping is at most `O(B)` or one linear-algebra factor, negligible versus the decomposition oracle; saving one anchor log cannot help. For prime-order curves with known prime `n`, there is no cofactor/CRT component to save.

**Binary/extension tracks.** Useful where field group order `M=S_0L` has an unfactored large cofactor and the homogeneous system lives over composite `\Z/L`; would also be conceptually relevant to composite-order curves/extension groups if a similar log-table system existed, not to ordinary prime-field.

### 3.2 Trace subset / interpolation digit decoding

**What it does.** In characteristic 2, `k=\F_{s^2}`, `s=2^e`, the additive trace to `\F_2` is a two-valued, `O(log s)`-term polynomial; the half-size subset `\Omega_c` has a sparse indicator `U(T)+V(T^s)`, and the Frobenius involution `z\mapsto z^s` turns `D(z^s)=R(z)A(z)` into local Artin–Schreier multiplicity bounds mod `s`. Two interpolations decode all base-`q`/base-`s` digits of the exponent `x` with unknown multiplier `\lambda`, using only `O(d)` slack per digit.

**Why it does not port to ordinary prime-field ECDLP.**
- There is no table of powers `R(z)=\lambda(1+\beta z)^x` to interpolate for a scalar `k` acting as `[k]` on `E(\F_p)`; that table itself encodes the DLP target group `J^\times` and a chosen element `1+\beta z` whose powers give `x`. Coordinates of `[k]P` do not equal powers of a base function to the `k`-th power (except via pairings/torsion, requiring embedding degree).
- In prime characteristic `p`, `F_p` has no proper subfield; Frobenius on `F_p` is the identity, there is no involution `z\mapsto z^s` with fixed field of half the degree, and `p` is not a square `s^2` as an integer (`sqrt(p)` is not a power of the characteristic giving a quadratic subfield). The trace `Tr_{F_q/F_p}` has `p` values, not 2; any nontrivial subset indicator has degree `p-1` and mixed `z,z^s` terms (see E1), while the single-trace-value fiber has density `1/p` too small to supply the `>2ds` points needed. For fixed odd characteristic extension fields one can restore `q=s^2` with `s=p^e`, but the trace-indicator separation lemma still breaks and needs a new mechanism; moreover `F_{p^m}^\times` DLP in fixed odd characteristic is a separate field-DLP problem (already quasi-polynomial), and even a polynomial-time analogue would only help pairing-friendly extension curves, not prime-field ECDLP.
- Cost/scaling: `q=O(N^2)` (`N`=field degree/bit length), `d=2N`, table size `~q/2=O(N^2)`, two eliminations `O(q^3)=O(N^6)` field operations in `J` of bit size `O(N log N)`, `\tilde O(N^9)` bit time for decoding alone; at `N=256`, `q\approx2^{28}` (or `2^{22}` short-params), thousands-to-millions of columns even before algebra. No samples exist in ECDLP to feed it.

### 3.3 Elliptic quartic section linear system

**What it does.** Uses an auxiliary ordinary curve over the *small* field `k=\F_q` (`q=s^2=O(N^2)`, `s~N`), with a rational order-`d` point `Q` (`d=2N`), Frobenius translate `\pi P=P+Q`, quotient by `\langle Q\rangle`, and an elliptic quartic on `\P^1\times\P^1`. Plane sections cut “circles” of degree `q+1`, yielding `O(q^3)` linear equations whose solution is a table of multiplicative logarithms in `J^\times`, because evaluating `\Lambda` on principal-divisor identities turns every divisor relation into a linear relation among weights.

**Why it cannot transfer to ordinary prime-field ECDLP.**
- It constructs a logarithm table in the *multiplicative group* `J^\times` of an extension field. For ECDLP the target is the *additive* group `E(\F_p)`; there is no computable group homomorphism `E(\F_p)\to J^\times` without a pairing/torsion embedding, and for ordinary prime-order curves the embedding degree is generically exponential. The auxiliary curve `E` itself is not the target curve, and even if one chose an auxiliary curve over `\F_p` its rational point group does not map to the target subgroup.
- The construction critically uses the auxiliary field `k=\F_{s^2}` of size `O(N^2)` (possible in char 2 because the characteristic is the constant 2). For `\F_p`, characteristic `p=2^N` is already exponential in the input bit length, so no field of size polynomial in `N` of characteristic `p` exists; an auxiliary curve over `\F_p` has `~p` points, not `~N^2`, destroying the degree/order architecture. A curve over `\F_p` also cannot have a rational point `Q` of small order `d=2N` when its prime-order group is `n~p`.
- For **binary-field curves** this system can matter indirectly only through pairing: if `E/\F_{2^m}` has small embedding degree, its `n`-torsion embeds in `\F_{2^{mk}}^\times`, where the preprint applies. For general binary curves with large embedding degree it does not solve `E(\F_{2^m})` DLP either. For prime-field extension curves with small embedding degree (pairing-friendly `\F_{p^k}`), the field DLP is in odd characteristic and is not solved by this preprint.
- Scale at crypto size: `c=O(q^2)=O(N^4)` columns, `a=O(q^3)=O(N^6)` rows, row weight `O(q)=O(N^2)`; at `N=256`, roughly `c\approx2^{56}`/`2^{44}`, `a\approx2^{84}`/`2^{66}` (basic/short-params), i.e. far beyond both practical resources and the factor-base width `B=n^{1/6}=2^{42.67}` of our `m=6` pipeline. It is a polynomial-in-`N` construction, not a cube-root-in-group-order construction, and has no additive-ECDlp target.

### 3.4 `2\times2` minors / primitive-vector incidence

**What it does.** Weighted incidence identities enforce that every pair of solutions has proportional scalar projections modulo composite `L`; primitivity (unit ideal) upgrades “all minors vanish” to “projected solution module is free rank one.” Precision `L^2` lets errors divisible by `L` annihilate each other and leaves `L\cdot\text{unit}`, canceling `L` exactly. It tolerates arbitrary nuisance kernel directions and nonunit pivots.

**Why it cannot overcome our bottleneck.**
- Over prime order `n`, the modulus is a field: there are no zero divisors, nonunit pivots, or CRT components; any nonzero projection of a solution space is already a line up to scalar once rank is known. Standard Gaussian elimination/Wiedemann suffices; if the true log vector is in the solution space and the projection is nonzero, a scalar multiple is found without weighted tangency counts or `L^2` lifting. The difficult work in binary DLP is proving the matrix has the true vector as a solution and no other scalar direction; in prime-field ECDLP the analogous difficulty is generating the rows/relations at all (point decompositions), not rank certification.
- The proof is tied to characteristic 2 geometry (`Y^2+Y=\det F\det G'/(B')^2` eigenline counts, `B_0(B,B)=0`, rank-one tangent planes, Artin–Schreier trace pairs, `q=\hat u^2` with `q=s^2` and `L|s^d-1`) and to the small auxiliary field `k=\F_{s^2}`. Those structural identities have no known analogue on `E(\F_p)` with a prime-order group.
- At `n^{1/3}` scale, rank certification on `B=n^{1/6}` variables costs at most `O(B^2)=n^{1/3}` sparse ring operations, already inside budget; spending `q^3=O(N^6)` grid rows/tangency analysis would be absurd and still supplies no decomposition rows.

### 3.5 Composite-ring linear algebra over unfactored `Z/L`

**What it does.** Solves a homogeneous linear system over `\Z/L` without factoring `L`: determinant-1 pair operations with extended gcds, scaling by `L/\gcd`, splitting nonunit pivots into coprime moduli, selecting a primitive generator across prime-power components via gcd-with-powering, CRT assembly, rational-lift/odd-determinant tricks in the randomized version, plus digit lifting to recover discarded prime powers.

**Why it is largely irrelevant to ordinary prime-field ECDLP.**
- `n=\#E(\F_p)` is prime and known (point counting is polynomial-time in `\log p`), so linear algebra is over `\F_n`; no unimodular composite elimination, nonunit splitting, prime-power component selection, or `L^2` precision is needed. If an extension curve has composite order/cofactor, one can compute/count and factor or project to prime-order components by standard methods; the composite-ring machinery is a robustness/toolkit idea, not a relation-generation or exponent improvement.
- Cost at `n^{1/3}`: width `B=n^{1/6}` sparse Wiedemann is `O(B^2)=n^{1/3}` field ops; composite-ring gcd/powering/splitting has comparable or worse bit complexity and cannot move the decomposition bottleneck. It could be useful only in a separate special track with a large unfactored cofactor and an existing homogeneous log-table system (e.g. extension-field multiplicative logs), not for standard prime-order curves.

### 3.6 Adaptive relations, candidate power tests, pivots, boxes/grids, cached inverses

**What it does.** Uses the target group itself to validate a candidate table (`V_w^{\beta_z}=V_z^{\beta_w}`), localizes a failing table to at most three compact grids, selects only violated rows/needed columns in batches, maintains a growing projector via Schur complements/cache, and freezes small test-cell boxes common to all grids. This avoids scanning all `O(q^3)` rows and enables the `n^{9.66}` time / `n^{8.486}` space hand bounds.

**Why it cannot transfer to prime-field ECDLP.**
- The additive analogue of the table test is valid: for known points `V_z=[\ell_z]G` and candidate coefficients `\beta_z\bmod n`, checking `[\beta_z]V_w=[\beta_w]V_z` (scalar multiplications) verifies that a candidate log table is proportional to the true logs in `O(B\log n)` group operations. But **it is verification only**: it neither produces a valid candidate table nor generates a relation for an unknown target. It also has a `B`-sized test cost per candidate, and the target relation `Q=\sum c_iP_i` still requires an actual bounded decomposition.
- The binary selector works because its compact grid rows are cheaply describable and are *proved* to contain the true table as a solution (via the auxiliary curve/divisor-weight construction and incidence rank theorem). No public compact family of guaranteed-consistent linear equations for factor-base logs of an ordinary prime-order curve is known without performing the decompositions. Adaptive query models already show that point/pair-sum membership queries cannot beat `Theta(B^2)` per target or the 6SUM/3SUM-indexing linear-space barriers at `m=6`; best fixed-`m=6` generic table exponent stays `n^{6/11}>n^{1/2}`. Adaptive verification can at best shave row-scan/linear-algebra overhead, which is already `n^{1/3}` at width `B=n^{1/6}`, so it cannot beat the 6SUM bottleneck.
- Scale: at `B=n^{1/6}\approx2^{42.67}`, each full-width test vector costs `B` multiplications or more; even `O(B)` tests would cost `n^{1/3}` before any useful relation is found, and the paper's grid boxes have size `q^2=O(N^4)` columns / `q^3=O(N^6)` potential rows, not `B`-sized. Fast matrix multiplication exponent `9/4`, Krylov blocks, and space panels are theoretical tools whose constants are impractical at field degree 256.

### 3.7 Quick transfer ranking table

| Idea | Ordinary prime-field ECDLP (our goal) | Binary / extension / special tracks | Verdict for goal |
|---|---|---|---|
| Common-unit `\kappa` | Neutral; prime order/known `n` makes scalar ambiguity trivial; no relation generation | Useful for field groups with unfactored `M=S_0L` cofactor | No help |
| Trace/interpolation digit decode | Blocked: char-2 trace/subfield `s^2=q`/Frobenius involution; no power table for `[k]P`; prime `p` large; `q^3=N^6` even if samples existed | Char-2 only; odd-char trace subset loses `U+V(T^s)` separation; fixed-odd-char extension fields need new mechanism | No help |
| Elliptic quartic section system | Builds multiplicative log tables, not additive ECDLP; auxiliary small field `q=O(N^2)` impossible in char `p`; dimensions `O(N^4)`–`O(N^6)` | Positive only via MOV on low-embedding-degree binary curves (conditional, asymptotic) | Indirect binary-track corollary |
| `2\times2` minors / primitivity / `L^2` | Field `F_n` makes rank/projection trivial; no nuisance-kernel/composite obstruction to solve; cannot generate decomposition rows | Key formal rank certificate for the paper's composite-ring table | No help |
| Composite-ring elimination | `n` prime/known; standard field elimination; overhead useless | Useful toolkit for unfactored cofactor log systems | No help (special-track toolkit only) |
| Adaptive selectors / power tests / pivots & boxes | Verification-only; can't create compact guaranteed-true rows; query barriers leave `m=6` at `n^{6/11}>rho`; `n^{1/3}` already needed for linear algebra only | Genuine algorithmic idea when a guaranteed compact grid family exists | No help |

**Transferable positive takeaway.** The only direct consequence for ECDLP-like problems is binary-field/special-track: the preprint, if correct, makes multiplicative DLP in `\F_{2^N}^\times` deterministic polynomial time in `N`, which combined with MOV/Frey–Rück (and a distortion map for supersingular curves) makes ECDLP polynomial-time on binary-field curves with polynomial embedding degree `k`; it also gives a polynomial-time attack on binary-field multiplicative DLP itself. It does not change ordinary prime-field ECDLP or the fixed-`m=6` decomposition frontier.

---

## 4. Smallest falsifiable experiments / theorems

No concrete positive lead for ordinary prime-field `O(n^{1/3})` ECDLP was found. The following three/four small checks isolate the only real corollary and the main obstruction points; all are cheap or formal.

### E1 (exact algebra + tiny symbolic check): odd-characteristic trace-subset separation fails

**Claim to test.** For odd prime `p` and `q=p^{2e}`, `s=p^e`, let `A(z)=\sum_{i<e}z^{p^i}` so `\Tr_{\F_q/\F_p}(z)=A(z)+A(z^s)`. For any function `h:\F_p\to\F_p`, the expression `h(A(z)+A(z^s))` is free of mixed monomials involving both `z` and `z^s` only if `h` is affine (degree `<=1`). Any nonempty proper subset of `\F_p` has indicator degree `p-1>=2` (write it as `\sum_{a\in S}(1-(T-a)^{p-1})`; the leading coefficient is `-|S|\ne0\bmod p`), so for odd `p` its indicator necessarily has mixed terms. In the simplified model `h(z+z^s)` this follows immediately by expanding `h(z+w)`; for `A(z)+A(z^s)`, any nonlinear `h` produces products of `z`-monomials and `z^s`-monomials (e.g. the cross term `A(z)A(z^s)` for `p=3`).
**Smallest check.** Symbolically expand `h(A(z)+A(z^s))` in characteristic `3` and `5` for `e=1,2` and all nonempty proper trace subsets `S\subseteq\F_p`; verify nonzero mixed coefficients. Optionally run a tiny interpolation experiment over `\F_3` with `q=9` or `81` (`d=2`/small) solving for `W,G` with `W(t)=G(t^s)` on trace-selected `\Omega` and measure `max [ord_\xi W]_s` versus the char-2 bound `4d+4`.
**Falsification/outcome.** Finding a non-affine subset indicator with the char-2 pure `U(z)+V(z^s)` sparsity, or an odd-char trace-selected subset and degree bound still giving `e_0=O(d)` with `|\Omega|>2ds`, would be a genuine lead for fixed-odd-characteristic extension-field DLP. Expected: the exact char-2 lemma proof does not port; fixed `p=3` would need a new mixed-term argument, and growing prime `p` is strongly obstructed.
**Cost/scope.** Symbolic <1 s; rules out the direct interpolation transfer, not all possible odd-char mechanisms and not ordinary prime-field ECDLP by itself.

### E2 (conditional corollary + tiny pairing check): low-embedding-degree binary curves reduce to field DLP

**Theorem (conditional on preprint Theorem 1.1).** Let `E/\F_{2^m}` be an elliptic curve, `n` a prime dividing `\#E(\F_{2^m})`, and `k` an embedding degree with `n | 2^{mk}-1` and `E[n]\subseteq E(\F_{2^{mk}})` (and a distortion map available in the supersingular case). Then ECDLP in the order-`n` subgroup reduces in polynomial time to DLP in `\F_{2^{mk}}^\times`: choose a nondegenerate Weil/Tate pairing `e_n` and `R` with `\zeta=e_n(P,R)` of order `n`; for `Q=[x]P`, `e_n(Q,R)=\zeta^x`; solve the field DLP for `x` via the preprint algorithm in `\F_{2^{mk}}^\times`. If `k=poly(m)`, ECDLP in that subgroup is deterministic polynomial time in `m` (subject to peer review of the preprint; constants are galactic and no practical claim is made).
**Smallest check.** Enumerate small binary curves `E/\F_{2^m}` (`m=5,7,9`, e.g. supersingular `y^2+y=x^3` and pairing-friendly small examples), compute `n` and `k` (verify `k` bounded, e.g. `<=4` for tested supersingular cases), implement toy Tate/Weil pairing over `\F_{2^{mk}}`, and verify for several `P` and `Q=[x]P` that the reduced pairing has order `n` and “recovers” `x` by small BSGS. Also verify the field can be presented in a power basis of degree `mk`, matching the paper's input specification.
**Falsification/outcome.** Degenerate pairings for all choices, or `k` not polynomial for the claimed family; toy failure would refute the pairing reduction (not the preprint). Expected: straightforward positive algebraic check; scope is binary-field/special tracks only, asymptotic, no ordinary prime-field claim.

### E3 (negative accounting + toy selector test): adaptive power-test selectors cannot replace bounded decompositions

**Claim to test.** For a prime-order toy curve (`T101`/`T211`, factor base `B=3/4`, or synthetic `m=6` sumset instances), any transfer of the paper’s common-unit/adaptive machinery must be a verification layer on top of relation rows; if the only source of rows is actual bounded decompositions, the additive analogue test `[\beta_z]V_w=[\beta_w]V_z` cannot reduce the number of true decomposition evaluations below the rank needed to solve for the target log. At width `B`, a candidate full table test costs `\Omega(B)` group multiplications, and the query-model bounds leave the fixed-`m=6` relation-generation exponent unchanged.
**Smallest experiment.** Use a toy prime-order curve with a small factor base and exhaustive 3+3 MITM to obtain true relations. Run (a) standard batch: collect `B` verified relations, solve `B\times B` over `\F_n`, recover `k`; (b) adaptive layer: maintain candidate partial tables, apply the additive proportional-log test and witness localization, and count MITM decomposition calls, row evaluations, and group multiplications. Check that `(b)` never succeeds with strictly fewer independent true decomposition calls than `(a)` requires (otherwise a hidden label leak exists, since candidate vectors alone carry no target information).
**Falsification/outcome.** A toy instance where the selector recovers `k` with fewer true decomposition evaluations, or a public compact row family whose candidate-vector test accepts before `B` relations, would be a new lead. Expected: honest negative; it confirms that the missing object is a new relation-generating oracle, not selector/bookkeeping engineering.

### E4 (optional exact small check): characteristic-2 dependence of the weighted quartic/incidence rank lemma

**Claim to test.** The weighted-incidence proof uses characteristic-2 eigenline counts (`Y^2+Y=t`), polarization/tangent rank-one behavior, trace circles, and the exact norm factor `q-\hat u^2=L\cdot(\text{unit})` from `q=s^2`, `L|s^d-1`, together with extra `L^2` precision. Attempt the smallest odd-characteristic analogue on `k=\F_q` with `q=s^2`, `s` an odd prime power (e.g. `q=9,25`), an auxiliary elliptic curve with a rational point `Q` of order `d`, the twist/quotient and two-pencil quartic grid, and solve for the smallest weighting `W` on special/tangent pairs making `M_r^{\mathsf T}W\Psi=0`, `\Psi^{\mathsf T}W\Psi = L\cdot(\text{unit})\pmod{L^2}`, and Gram symmetry hold.
**Falsification/outcome.** Finding an odd-char weighting and norm identity with all three properties and a primitive free projected line on a nontrivial toy would indicate the rank machinery (not necessarily the trace interpolation) has an odd-char analogue, worth checking on fixed-odd-char extension fields. Expected: some geometric symmetries survive, but the characteristic-2 eigenline/tangent/polarization identities and the char-2 trace table construction fail or require different weights; no ordinary prime-field ECDLP instantiation exists because characteristic `p` is exponential in `\log p` and `E(\F_p)` has prime order. Cost: exact small rational/`\bmod L^2` algebra, seconds; lowest priority.

---

## 5. Sources verified and workspace overlap

**Paper repository (`kzoacn/math`, tag `binary-dlog-v1.3`, commit `168dc1e3...`):**
- `README.md`, `history.md`, `CONTENTS.md`;
- preprint directory `preprints/A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026/`: `README.md`, `short-proof.md`, `build/main.tex`, `overview.tex`, `interpolation.tex`, `parameters.tex`, `circles.tex`, `secants.tex`, `solution.tex`, `cost.tex`, `fast.tex`, `randomized.tex`, `mixed.tex`, `adaptive.tex`, `budget.tex`, `projector.tex`, `dual.tex`, `shortparams.tex`, `checks.tex`;
- `lean/binary-dlog/README.md`, `formal/BinaryPT/PublicStatement.lean`;
- `experiments/binary-dlog/README.md`, `tests/README.md`;
- release URL `https://github.com/kzoacn/math/releases/tag/binary-dlog-v1.3`; branch/tag URL `https://github.com/kzoacn/math/tree/binary-dlog-v1.3`.

**Workspace frontier/exhaustion docs read for overlap:**
- `RESEARCH_LOG.md` Sec. 281–285 (new Zhang L[1/2] ECDLP paper, hill-climb track, external review, binary-field preprint launch, ninth Codex advisory);
- `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`, `CURRENT_BLOCKER_AND_REQUEST.md`, `PRACTICAL_ALGORITHM_STATUS.md`, `FRONTIER_STATUS_REAUDIT2.md` (effective exhaustion, five reopening inputs, fixed `m=6` bottleneck);
- `FRESH_20_RESEARCH_IDEAS_20261216.md`, `FRESH_20_RESULTS_SUMMARY.md` (field-DLP-of-coordinates negative, orbit energies, etc.);
- `FIELD_DLOG_COORDS_AUDIT.md` (no low-complexity coordinate-log relation; `Hom(E(\F_p),\F_p^\times)=0`), `GALACTIC_M6_CUBEROOT.md` (m=6 wrapper and galactic counting-engine oracle), `BATCHED_WEDGE_QUERY_TOY.md` and `ALGEBRAIC_DECISION_TREES_OPTION.md` (fixed `m=6` exponents `n^{6/11}`, `n^{3/5}`, `n^{2/3}`, 6SUM/3SUM-indexing barriers, adaptivity does not lower query counts).

**Final ranking for our ordinary prime-field ECDLP goal.** (1) E2 binary low-embedding-degree corollary — only real positive, binary/extension track, asymptotic/conditional, not our goal. (2) E1 odd-characteristic trace-indicator obstruction — cheap theorem that closes the direct interpolation/unstructured transfer to fixed odd char; supports negative for field-DLP transfer. (3) E3 adaptive selector accounting — confirms no gain over `m=6` decomposition bottleneck. (4) E4 quartic/incidence char-2 check — conceptual hygiene, lowest priority. **No item in this preprint overcomes the fixed `m=6`/6SUM/decomposition bottleneck or supplies a practical ordinary prime-field `O(n^{1/3})` ECDLP algorithm.**
