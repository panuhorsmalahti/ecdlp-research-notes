# C10 — Binary trace interpolation options: erasure tolerance (Idea 13) and structured polynomial-module decoding (Idea 16)

**Date:** 16 Dec 2026  
**Files (new only; no existing file modified):**

- `C10_BINARY_INTERP_OPTION.md` (this note)
- `c10_binary_interp_toy.py`
- `c10_binary_interp_output.txt`

**Reproduction (from `workspace`):**

```text
python c10_binary_interp_toy.py > c10_binary_interp_output.txt
```

Recorded run on Python 3.13 (Windows, pure stdlib, no numpy): **internal runtime 0.530 s**, exit code 0. All mathematical content is deterministic; only the printed elapsed/runtime values vary (seeded RNG `20261216`). **No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim is made.** All fields/systems are tiny exact diagnostics.

**Sources read.**

- `CODEX_NEXT_IDEAS_10.md`: preamble/cost model §3 (lines 82–126), Idea 13 (lines 1172–1244), Idea 16 (lines 1377–1453).
- `BINARY_DLOG_PAPER_IDEAS.md`; `BINARY_DLOG_TRANSFER_THEOREM.md`.
- Official preprint sources in  
  `temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\`:  
  `main.tex`, `overview.tex`, `interpolation.tex`, `parameters.tex`, `solution.tex`, `cost.tex`, `fast.tex`, `adaptive.tex`, `online.tex`, `folding.tex`, `paired.tex`, `shortgraph.tex`.
- Claim discipline from `BINARY_DLOG_PAPER_IDEAS.md` §1.4 is retained: the preprint is primarily AI-generated and awaits human review; the sharp `\tilde O(n^{14})` / adaptive `n^{9.6618+o(1)}` bounds and geometric/rank hand proofs are not independently human-audited. Only the existential polynomial-time core is Lean-checked.

---

## 0. Bottom line

1. **Idea 13 (erasure-tolerant trace interpolation): survives mathematically for a small erasure budget, but gives no leading improvement.**
   - Exact trace-subset identity: `U(T)+V(T^s)` is the indicator of `\Omega_c` on `k^\times`; `T(U+V(T^s))W \equiv U T G(T^s)+T V(T^s)G(T^s) \pmod{T^{q-1}-1}` (`interpolation.tex:52-64`). Separation gives `TW=UA_1+B_1` (`l=2d+2`), and the local Artin–Schreier step gives `[\ord_\xi W]_s \le 2l = 4d+4`.
   - Erasure locator `L_E(T)=\prod_{e\in E}(T-e)^s=\prod(T^s-e^s)` raises `\deg W` by `s|E|`; the companion `\prod(Y-e^s)` raises `\deg G` by `|E|`. Root orders at `\beta_i^{-s},\beta_i^{-1}` do not move because those roots are not in `k`.
   - For `|\Omega|=e`, the proof stays intact exactly while `q/8-(2ds+se)>s`, i.e.
     \[
       e<\frac{s}{8}-2d-1=:e_{\rm crit},\qquad e_{\max}=e_{\rm crit}-1=\frac{s}{8}-2d-2.
     \]
     At `e=e_{\rm crit}` the support separation is exactly `s`, so the strict `>s` separation used by the projection operator fails. This is a **proof boundary**, not a constructed counterexample to the multiplicity inequality itself. At minimal admissible `s\ge32d`, `e_{\max}=2d-2`, `e_{\rm crit}=2d-1`; e.g. `d=2,s=64` has `e_{\max}=2` (so one erasure is safe, `|E|=2` is safe, `|E|=3` is the boundary).
   - For `e\le e_{\max}` the multiplicity bound `e_0=4d+4`, the two-round shift/centering, the column dimensions `2ds+2`, and the field `J` are **unchanged**. Operation cost is reduced only by omitting `e` rows (`O(e/q)=O(1/n)` row fraction asymptotically at minimal `s`, with large hidden constant); no extra samples are required. A single erasure does **not** trigger the stopping rule. However, because decoding is already subordinate to the paper’s incidence-system time, this is a robustness/exceptional-row result, not a leading cost improvement.
   - If `e\ge e_{\rm crit}` is required at fixed `d`, one must increase `s` to a larger power of two satisfying `s/8-2d-e>1` (and `s\ge32d`). Then `q=s^2` grows by `(s'/s)^2`, table `|\Omega|` grows likewise, `ds` columns grow by `s'/s`, and `[J:\F_2]=d\log_2 q=2d\log_2 s` gains `2d\log_2(s'/s)` bits.
2. **Idea 16 (structured polynomial-module digit interpolation): the fast matvec/transpose and module equivalence are real and verified, but fast matvec alone is not a deterministic solver and decoding is already subordinate.**
   - `D(T^s)-R_\Omega(T)A(T)\equiv0\pmod{P_\Omega(T)}` is exact because `\Omega` consists of distinct roots and `P_\Omega=\prod_{z\in\Omega}(T-z)`. The dense matrix `A_dec` has `r=|\Omega|` rows and `(d_D+1)+(d_A+1)` columns; its blocks are multipoint evaluations of `T^{sj}` and `-R_\Omega T^j` modulo `P_\Omega`.
   - Forward multiplication: multipoint evaluation of `U(T^s)\bmod P_\Omega` and `R_\Omega(T)V(T)\bmod P_\Omega` at `\Omega`. Transpose: moments `\sum_i y_i z_i^{sj}` and `-\sum_i y_iR(z_i)z_i^j`, computed by interpolation plus the generating series `N_{\rm rev}(x)/P_{\rm rev}(x)` (Newton series inversion), i.e. transposed multipoint evaluation. Product trees, interpolation, modular composition by `T^s`, and Newton inversion are implemented in pure Python with Karatsuba multiplication; replacing schoolbook/Karatsuba by FFT/NTT gives the stated quasi-linear `M(r)` layout.
   - Toy exact checks (`J=\F_{2^{16}}, k=\F_{2^8}, d=2, s=16, q=256, |\Omega|=112`, dense `A_dec` is `112\times66`): homogeneous rank `64/66`; forward fast matvec matches dense on **6/6** random tests (`6*112=672` row equations) and residual interpolation back to `F=U(T^s)+R_\Omega V \bmod P_\Omega` matches on **6/6**; transpose matches dense on **6/6** (`396` output-coordinate equalities total) and adjoint identity `<y,A_{\rm dec}x>=<A_{\rm dec}^Ty,x>` passes **6/6**; canonical normalized pair is annihilated by both dense and fast; normalized first solve rank `64/65` (nullity 1), second min-degree solve rank `64/65`, minimum `\deg D=17`, digits read by root multiplicity recover `x=31415`; normalized min-degree pair equals the canonical shifted pair exactly.
   - The structured solver question: a fast matvec/transpose gives a black-box oracle, not a deterministic solver. Krylov/block-Wiedemann/Berlekamp–Massey solves need random projections/preconditioners, expected-time/probabilistic ranks, and do not automatically enforce the affine normalization `D(0)=1`, handle rank-deficient nullspaces, or select the minimum-degree solution among the affine family. The paper’s adaptive algorithm instead uses deterministic unit-pivot elimination, column tests and update formulas over `\Z/L` (`adaptive.tex:43-147,225-265`, `solution.tex:3-50`).
   - Cost comparison: the circle/incidence system has `c=O(q^2)=\Theta(n^4)` columns, `a=O(q^3)=\Theta(n^6)` rows, row weight `p=q+5=\Theta(n^2)`, and `n`-bit residues; its basic time is `\tilde O(n^{14})`, adaptive time `n^{9.6617636348+o(1)}`, space `\tilde O(n^{8.486})`. The two digit interpolations cost `O(q^3)` `J`-operations per target, charged as `\tilde O(n^9)` bits (`cost.tex:197-210`), already below the adaptive incidence cost. Even a successful randomized structured decoder would only improve a subordinate term (and similar polynomial-matrix/approximant-basis costs already appear in `online.tex:202-250,315-328` and `folding.tex:705-736`).
   - **Stopping rule triggered as a global exponent direction:** decoding is already asymptotically subordinate and no deterministic/practical fast solver follows from the matvec. Keep the structured fast matvec/transpose as an independent valid decoder implementation note; do not claim a global exponent gain.

---

## 1. Idea 13 — exact trace-subset interpolation and erasure accounting

### 1.1 The official lemma and proof ingredients

From `build/interpolation.tex` (`thm:two` lines 15–26; `lem:interpolate` lines 40–50; proof 51–144):

- Parameters: `s` a power of two, `q=s^2`, `k=\F_q`, `J=\F_{q^d}`, `N=q^d-1`, `d\ge2`, `s\ge32d`.
- Trace subset:
  \[
    \Omega_c=\{z\in k^\times:\ \eta+\Tr_{k/\F_2}(z+c/z)=1\},\qquad c\in k^\times,\ \eta\in\F_2.
  \]
  It satisfies `|\Omega_c|>2ds` by the quadratic twist/Hasse count (`interpolation.tex:146-152`; in fact `|\Omega_c|=\Theta(q)`).
- Indicator. For `b=1,2,4,\dots,s/2` define
  \[
     U(T)=\eta+\sum_b(T^b+c^bT^{-b}),\qquad V(T)=\sum_b(T^b+c^{sb}T^{-b}).
  \]
  Then `U(T)+V(T^s)` is the indicator of `\Omega_c` on `k^\times`, and for `W,G\in J[T]` with `W(t)=G(t^s)` on `\Omega_c`:
  \[
    T\big(U(T)+V(T^s)\big)W(T)\equiv U(T)\,TG(T^s)+T\,V(T^s)G(T^s)\pmod{T^{q-1}-1}.
  \tag{13.1}
  \]
- Separation. Put `l=2d+2`. Replace monomials `T^{js+1}`, `j=hs+i` (`0\le i<s`), by `T^{is+h+1}`; the difference is `h(q-1)`. Because `\deg W,\deg G\le2ds` and `-s/2\le j\le2ds+s/2`, one has `-1\le h\le2d`; the resulting `A,B` have residues in `[0,l)` and degree `\le q-s+2d+1`. Let `\mathcal P=\operatorname{pr}_{[0,l)}`, `\mathcal Q=T^{-s/4}\operatorname{pr}_{[s/4,s/4+l)}`, `\mathcal D(Z)=(1-\mathcal P)(Z-U\mathcal Q(Z))`. Then `\ker\mathcal D=\{UA+B:A,B\in\mathcal A_l\}`, `\mathcal D` moves exponents within `[-3s/4,s/4]`, and support separation `q/8-2ds\ge q/16>s` forces
  \[
     TW=UA_1+B_1,\qquad A_1,B_1\in\mathcal A_l.
  \tag{13.2}
  \]
- Local Artin–Schreier step. Write `A_1,B_1=\sum_{i<l}T^iP_i(T^s)`. At a nonzero `\xi`, let `m` be the minimum order at `\xi^s` among nonzero `P_i`; divide by `(T^s-\xi^s)^m=(T-\xi)^{sm}`. Modulo `(T-\xi)^s`:
  \[
    \frac{TW}{(T-\xi)^{sm}}\equiv U(T)P(T)+Q(T),\qquad \deg P,\deg Q<l,
  \]
  with `P,Q` not both zero. With `f=T+c/T`, the identity `U^2+U=f^s+f` and multiplication by `T((U+1)P+Q)` yields the nonzero polynomial
  \[
    T\big(Q^2+PQ+(f(\xi)^s+f)P^2\big)
  \]
  of degree `\le2l` and order `\le2l<s` at `\xi`; the simple-pole parity argument rules out vanishing. Hence
  \[
    0\le\ord_\xi W-sm\le2l=4d+4,\qquad [\ord_\xi W]_s\le e_0:=4d+4.
  \tag{13.3}
  \]
- First interpolation (`interpolation.tex:167-180`): solve `D(z^s)=R(z)A(z)` on `\Omega_c`, `D(0)=1`, `\deg D,\deg A\le ds`; particular solution for `x=\sum_{i<d}x_iq^i`, `x_i=sa_i+b_i` is `D=\prod g_i^{a_i+1}`, `A=\lambda^{-1}\prod f_i^{s-b_i}`, with `\beta_i=\beta^{q^i}`, `f_i(Y)=1+\beta_iY`, `g_i(T)=1+\beta_i^sT`. Put
  `W=D\prod g_i^{s-a_i}`, `G=\lambda A\prod f_i^{b_i+1}`; they have degree `\le2ds` and satisfy `W(z^s)=G(z)` on `\Omega_c` (`interpolation.tex:194-208`). Applying (13.3) in both directions gives `[\nu_i-a_i]_s\le e_0`, `[\mu_i+b_i+1]_s\le e_0` where `\nu_i=\ord_{\beta_i^{-s}}D`, `\mu_i=\ord_{\beta_i^{-1}}A` (`eq:short-estimates`).
- Second interpolation (`interpolation.tex:210-258`): choose the known shift
  `H=\sum_{i<d}(su_i+v_i)q^i` with `u_i=[s/2-\nu_i]_s`, `v_i=[s/2+\mu_i+1]_s`; replace `R` by `R(1+\beta z)^H` (so `x\mapsto x'=[x+H]_N`). Digits satisfy `s/2-e_0\le a'_i\le s/2+1`, `s/2\le b'_i\le s/2+e_0+1`. Re-solve minimizing `\deg D` (columns ordered `A` first then `D` in increasing degree, `interpolation.tex:260-271`). The orders of `W` at roots of `g_i` and of `G` at roots of `f_i` are at least `s-a_i>e_0` and `b_i+1>e_0`; (13.3) forces them to be divisible by `s`, then by `s+1` by considering the two divided pairs `(W/F_1,G/F^s)`, `(W/F_1^s,G/F)`. Thus the canonical particular pair divides `D,A`; minimizing `\deg D` with `D(0)=1` forces equality, the digits are read by multiplicities, `x=x'-H\bmod N`, and the ratios generate `J^\times`.

### 1.2 Exact erasure-locator derivation

Let `E\subset k^\times` be the erased sample set, `|E|=e`; the known identity is `W(t)=G(t^s)` only for `t\in\Omega_c\setminus E`.

1. **Extend to all of `\Omega_c`.** In characteristic two, `(T-e)^s=T^s-e^s=T^s+e^s`. Set
   \[
     \widetilde W(T)=\prod_{e\in E}(T-e)^s\,W(T)=\prod_{e\in E}(T^s+e^s)\,W(T),
     \qquad
     \widetilde G(Y)=\prod_{e\in E}(Y-e^s)\,G(Y).
   \]
   For `t\in\Omega_c\setminus E`, `\widetilde W(t)=\prod(t^s+e^s)W(t)=\prod(t^s+e^s)G(t^s)=\widetilde G(t^s)`; for `t=e\in E`, both sides are zero because `(e^s+e^s)=0` and `(e^s-e^s)=0`. Thus `\widetilde W(t)=\widetilde G(t^s)` on **all** of `\Omega_c`.
2. **Degrees.** `\deg\widetilde W\le2ds+se`, `\deg\widetilde G\le2ds+e`. This is exactly the degree growth in Idea 13: the ordinary-variable side grows by `s|E|`, the `G` side by `|E|`.
3. **Root orders are unchanged at the decoder roots.** Every `e\in E\subset k`; the roots `\beta_i^{-s}` of `g_i` and `\beta_i^{-1}` of `f_i` are **not** in `k` (since `\beta` has degree `d\ge2` over `k`). Hence the locator factors are nonzero at all these roots, so `\ord_{\beta_i^{-s}}\widetilde W=\nu_i` and `\ord_{\beta_i^{-1}}\widetilde G=\mu_i`.
4. **Decoder-variable version.** The actual table identity is `W_{\rm dec}(z^s)=G_{\rm dec}(z)` (`interpolation.tex:201-205`). Reletter `t=z^s`; on `k`, `t^s=z^{s^2}=z`, so `W_{\rm dec}(t)=G_{\rm dec}(t^s)`. Missing `z=e` means missing `t=e^s`, hence the locator on the `W_{\rm dec}` side is `\prod(T-e^s)^s=\prod(T^s+e^{s^2})=\prod(T^s+e)` because `e^{s^2}=e^q=e` on `k`; on the `G_{\rm dec}` side it is `\prod(Y-e)`. The toy implements and verifies exactly these factors. Actual `\deg W_{\rm dec}` is unchanged by `D,A` degree bounds; the locator only grows the auxiliary proof polynomial.

### 1.3 Generalized multiplicity bound and critical erasure threshold

Apply the proof of `lem:interpolate` to `\widetilde W,\widetilde G` with bounds
\[
  M_W=2ds+se,\qquad M_G=2ds+e.
\]
Track every place the degree bounds enter:

- In (13.1), `j` in `TG(T^s)` and `TV(T^s)G(T^s)` ranges up to `M_G` and `M_G+s/2`. Thus
  \[
    h_{\max}=\left\lfloor\frac{M_G+s/2}{s}\right\rfloor
            =\left\lfloor 2d+\frac{e+s/2}{s}\right\rfloor.
  \]
  For `e<s/2` (true at the threshold below), `h_{\max}=2d`, so `l=2d+2` and the residue set `\mathcal A_l` are **unchanged**. If `e\ge s/2`, `l` would grow, changing `e_0=2l` (and eventually `2l<s` could fail); here separation fails much earlier.
- The short-indicator separation replaces `2ds` by `M_W`. The interval of agreement of `Z=UA+B` with `Z_0=T^{q/4+1}\widetilde W` becomes
  \[
    I_E=\big[q/8+M_W+2,\ q/2-1\big],
  \]
  and the support of `Z_0` is contained in `[q/4+1,\ q/4+1+M_W]`. One needs `Z_0` inside `I_E` (implied by the next inequality), the upper-side distance `q/4-1-M_W>s` (also implied), and the lower-side support separation
  \[
    \frac q8-M_W>s.
  \]
  Since `q=s^2`,
  \[
    \frac{s^2}{8}-2ds-se>s
    \iff
    e<\frac{s}{8}-2d-1=:e_{\rm crit}.
  \tag{13.4}
  \]
- When (13.4) holds, `\mathcal D(Z_0)=0` still follows from support separation because `\mathcal D` moves exponents by less than `s`, giving `TW=UA_1+B_1` and the same local Artin–Schreier estimate:
  \[
    [\ord_\xi \widetilde W]_s\le 4d+4 \quad\text{for every nonzero }\xi.
  \tag{13.5}
  \]
  In particular `[\ord_{\beta_i^{-s}}\widetilde W]_s=[\nu_i]_s`, so the first-round estimates and the second-round exact divisibility argument keep `e_0=4d+4`.
- At `e=e_{\rm crit}=s/8-2d-1`, the distance `q/8-M_W` equals `s` exactly. Since `\mathcal D`'s exponent displacement range `[-3s/4,s/4]` has total width `s`, the supports of `\mathcal D(Z_0)` and `\mathcal D(Z-Z_0)` can meet at the boundary; the strict separation `>s` fails. The proof no longer establishes (13.5). This is the **exact critical erasure threshold** in the paper’s locator proof. We do not construct a violation of (13.5) itself at `e_{\rm crit}`; the statement marks where the proof fails, not a proved counterexample.
- At minimal admissible `s\ge32d` (with `s` a power of two, often `s=32d`), `e_{\max}=e_{\rm crit}-1=s/8-2d-2`; when `s=32d` this is `2d-2` and `e_{\rm crit}=2d-1`. The script checks these exact inequalities for six `(d,s)` rows:

| `d` | `s` | `q=s^2` | `l=2d+2` | `2l<s` | `e_max` | `e_crit` | `sep(e_max)=q/8-M_W` | `sep(e_crit)` |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| 2 | 64 | 4096 | 6 | yes | 2 | 3 | 128 (`>s=64`) | 64 (`=s`, fail) |
| 4 | 128 | 16384 | 10 | yes | 6 | 7 | 256 | 128 |
| 6 | 256 | 65536 | 14 | yes | 18 | 19 | 512 | 256 |
| 8 | 256 | 65536 | 18 | yes | 14 | 15 | 512 | 256 |
| 256 | 8192 | 67108864 | 514 | yes | 510 | 511 | 16384 | 8192 |
| 512 | 16384 | 268435456 | 1026 | yes | 1022 | 1023 | 32768 | 16384 |

  (For `d=6`, the least power of two `\ge32d=192` is `s=256`, so the threshold is larger than `2d-2`; the formula uses the actual `s`.)

- **Field-degree growth if more erasures must be tolerated.** At fixed `d`, to keep the same locator proof for `e\ge e_{\rm crit}`, choose the next power of two `s'` with `s'\ge32d` and `s'/8-2d-e>1`, i.e. `s'>8(2d+e+1)`. Then:
  - `q'=(s')^2` grows by `(s'/s)^2`; the table `|\Omega_c|=\Theta(q')` grows by the same factor;
  - interpolation columns `2ds'+2` grow by `s'/s`;
  - `[J:\F_2]=d\log_2 q'=2d\log_2 s'` increases by `2d\log_2(s'/s)` binary bits, and `J`-arithmetic bit costs grow accordingly.
  - For example, `d=2,s=64` tolerating `e=3` would require `s'=128` (`q` `4096\to16384`, table `\times4`, columns `\times2`, `[J:\F_2]` `24\to28` bits under these parameters).

### 1.4 Two-round decoder with erasures; toy exact checks

For `e\le e_{\max}`, the algorithm itself is unchanged apart from dropping the `e` rows indexed by `E`: solve the same normalized system `D(z^s)=R(z)A(z)` on `\Omega\setminus E` with `\deg D,\deg A\le ds`, `D(0)=1`, extract `\nu_i,\mu_i`, form the same shift `H`, re-solve minimizing `\deg D` on the same available rows, read digits and recover `x'-H\bmod N`. The proof extends because for any solution on the available rows, `(W,G)` and its locator-extended pair satisfy (13.5), the centered digits stay in the same intervals, and the min-degree solution is forced canonical. The second-round determination of `A` needs `|\Omega|-e>ds`, which holds with huge margin: `|\Omega|>2ds`, `e_{\max}<ds` at `s\ge32d`.

**Toy setup (`c10_binary_interp_toy.py` Part 2).** `J=\F_{2^{16}}` (primitive `x^{16}+x^{12}+x^3+x+1`), `k=\F_{2^8}` as the subfield `\{z:z^{256}=z\}`, `d=2`, `s=16`, `q=256`, `ds=32`, `N=q^d-1=65535`, `\Omega_c` with `c=1,\eta=0` gives `|\Omega|=112`, columns `2ds+1=65`, `e_0=12`, planted `x=40000`, `\lambda=39770`. `\beta=2` has degree 2 over `k`; `\beta_i^{-s}=[37419,16029]` and `\beta_i^{-1}=[34821,14426]` are not in `k`. **Caveat:** `s=16<32d=64`, so the paper’s theorem margin fails; this is a tiny exact algebraic diagnostic, not a verification of the theorem-parameter proof. (The analytic threshold table above is exact for the theorem regime.)

Exact results (all rows from one deterministic run):

| control | `|E|` | available rows | cols | first rank | second rank | consistent 1/2 | residuals `(\nu-a,\mu+b+1 \bmod 16)` | `\deg D` round 2 | recovered `x` | extended identity all `\Omega` |
|---|---:|---:|---:|---:|---:|:---:|---|---:|---:|:---:|
| E0 | 0 | 112 | 65 | 62/65 | 64/65 | yes/yes | `[(0,1),(1,1)]` | 18 | 40000 | yes |
| E1_a (index 0) | 1 | 111 | 65 | 62/65 | 64/65 | yes/yes | `[(0,1),(1,1)]` | 18 | 40000 | yes |
| E1_b (index 37) | 1 | 111 | 65 | 62/65 | 64/65 | yes/yes | `[(0,1),(1,1)]` | 18 | 40000 | yes |
| E2 (indices 0,56) | 2 | 110 | 65 | 62/65 | 64/65 | yes/yes | `[(0,1),(1,1)]` | 18 | 40000 | yes |
| E5_many (5 indices) | 5 | 107 | 65 | 62/65 | 64/65 | yes/yes | `[(0,1),(1,1)]` | 18 | 40000 | yes |
| C1 one corrupted value | n/a | 112 | 65 | 63/65 | 65/65 | yes/yes | same digits | 19 | 40000 | (rank/degree changed) |

- All erasure sets have `e_0=12` residues `<=e_0`, `H=60745`, min-degree `deg D=18`, and exact recovery `x_{\rm rec}=40000`; extended locator identity `W_{\rm new}(z^s)=G_{\rm new}(z)` holds at all 112 points including erased ones. In this small instance the deleted rows were redundant for the solution set (ranks unchanged `62/65`, `64/65`), so even `E5_many` works; that is consistent with the row-count slack and is not a theorem-regime confirmation.
- Locator degree growth verified: base `W` deg 33, `G` deg 18; after `|E|` factors, actual `deg W_new=33+16|E|` (33,49,49,65,113) and `deg G_new=18+|E|` (18,19,19,20,23), satisfying `<=2ds+s|E|=64+16|E|` and `<=2ds+|E|=64+|E|`.
- Error control: keeping all rows and corrupting one sample (`R(0)\mapsto R(0)+1`) stays consistent but raises rank `62\to63` (first) and `64\to65` (second), changes `deg D` `18\to19`, and still happens to decode `x=40000` because root orders/digits survive at this tiny size. This is **not** an error-correction or table-integrity result; erasures (row deletion, ranks unchanged) differ from value errors (rank/degree change).

### 1.5 Idea 13 cost accounting, comparison, stopping rule

Use paper parameters `d=2n`, `s` the least power of two `\ge32d=64n`, `q=s^2=\Theta(n^2)`, `J=\F_{q^d}` with bit size `O(d\log q)=O(n\log n)` bits. For `e\le e_{\max}=s/8-2d-2\le O(d)`: 

| item | without erasures | with `e\le e_{\max}` erasures | charge / effect |
|---|---|---|---|
| erasure locator | none | `L_E(T)=\prod(T-e)^s`; optional, proof-only | `e` binomial factors in `T^s`; coefficients `e+1`; forming/tests `O(e^2)` or `O(eM(e))` ops, not needed to run decoder |
| auxiliary degree `W` | `\le2ds` | `\le2ds+se` | proof degree only; `e_0=4d+4` unchanged while (13.4) holds |
| auxiliary degree `G` | `\le2ds` | `\le2ds+e` | `h_{\max}=2d` for `e<s/2`; `l=2d+2` unchanged |
| system rows | `q` (full `\Omega`) | `|\Omega|-e` | no extra samples; smaller `e` rows; `|\Omega|-e>ds` |
| system columns | `2ds+2` | unchanged `2ds+2` | normalized `2ds+1`; unknown degrees unchanged |
| field/extension | `k=\F_q, J=\F_{q^d}` | unchanged for `e\le e_{\max}` | at `e\ge e_{\rm crit}` enlarge `s`, q/table ×`(s'/s)^2`, `ds` ×`s'/s`, `[J:\F_2]` +`2d\log_2(s'/s)` bits |
| root-order extraction | `2d` roots of degree `\le ds` | same | locator nonzero at `\beta_i^{-s},\beta_i^{-1}` (not in `k`) |
| adaptive termination | can omit row checks | may omit/skip any `e\le e_{\max}` rows and stop once enough rows remain | removes `O(eC^2)` elimination J-ops (`C=2ds+2`); relative row fraction `e/|\Omega|=O(d/q)=O(1/n)` at minimal `s`; no power-comparison or rank-pivot saving beyond omitted rows |
| tower / verification | group tests etc. | same | candidate test still checks supplied coordinates; if missing coordinates are simply absent, only present rows can be checked |

- **Concrete saving.** Dense elimination with `R` rows and `C` columns costs `O(RC^2)` field ops. Omitting `e_{\max}\le2d` rows saves `O(e_{\max}C^2)` `J`-ops. As a fraction of `O(|\Omega|C^2)`, this is `O(d/q)=O(1/n)` at minimal `s` (with hidden constant about `1/1024` once `q=1024d^2` is resolved). Under the paper’s conservative `\tilde O(n^3)` bits per `J`-op charge (`cost.tex:197-199`), the `\tilde O(n^9)` decoding term can drop by that `1/n` factor, but it remains a **subordinate term**: the adaptive total is `n^{9.6617636348+o(1)}`, the basic total `\tilde O(n^{14})`, and the incidence system dimensions/rank work are unchanged. At `n=256`, `e_{\max}=1022` out of `q=2^28` rows (about `3.8\times10^{-6}` fraction).
- **No leading improvement.** Erasure tolerance may simplify exceptional-coordinate handling and allow adaptive stopping with at most `e_{\max}` omitted rows; it does not create a new rank certificate, reduce `c=O(q^2)`, `a=O(q^3)`, or `p=q+5`, and does not touch the `n^{9.66}` incidence exponent.
- **Stopping-rule check for Idea 13.** Single erasure does **not** break the decisive multiplicity inequality (`e_{\max}\ge2` for `d\ge2` at `s\ge32d`, e.g. `d=2,s=64` has `e_{\max}=2`); so the pure stop condition is not triggered. The engineering/global-cost case is nevertheless weak: only `O(d)` exceptional rows / subleading factor, no asymptotic exponent change. Recommendation: record the erasure-tolerant lemma/threshold as a correctness robustness result; do not prioritize as a cost improvement.

---

## 2. Idea 16 — structured polynomial-module digit interpolation

### 2.1 Exact equivalence and matrix `A_dec`

The paper’s first interpolation system (`interpolation.tex:167-180`) is
\[
  D(z^s)=R(z)A(z)\quad(z\in\Omega),\qquad D(0)=1,\qquad \deg D,\deg A\le ds.
\]
For any nonempty finite `\Omega\subset\bar J` with distinct elements, set
\[
  P_\Omega(T)=\prod_{z\in\Omega}(T-z)\in J[T].
\]
Let `R_\Omega(T)` be the unique interpolating polynomial of degree `<|\Omega|` with `R_\Omega(z)=R(z)` for all `z\in\Omega` (values in `J`). Then for arbitrary `D,A\in J[T]`:
\[
  D(z^s)=R(z)A(z)\ \forall z\in\Omega
  \iff P_\Omega(T)\mid\big(D(T^s)-R_\Omega(T)A(T)\big),
  \tag{16.1}
\]
because the difference vanishes at every distinct root of `P_\Omega`. There is no degree bound hidden in the equivalence; the bound `\deg D,\deg A\le ds` restricts the unknown coefficients. With `D`-degree `d_D` and `A`-degree `d_A`, the dense matrix on samples indexed `i` is
\[
  A_{\rm dec}=\Big[\big(z_i^{sj}\big)_{\,0\le j\le d_D}
   \ \Big|\ 
   -\operatorname{diag}(R(z_i))\big(z_i^{j}\big)_{\,0\le j\le d_A}\Big].
  \tag{16.2}
\]
In characteristic two `-` equals `+`; the toy builds both signs identically and records the formula as written. Rows: `r=|\Omega|`; columns: `C=(d_D+1)+(d_A+1)`. The first block columns are the evaluation vectors of `T^{sj}\bmod P_\Omega`; the second block columns are those of `-R_\Omega(T)T^j\bmod P_\Omega`.

### 2.2 Fast multiplication by `A_dec` and `A_dec^T`

**Forward.** Given `x=(U_0,\dots,U_{d_D},V_0,\dots,V_{d_A})`, form `U(T)=\sum U_jT^j`, `V(T)=\sum V_jT^j`. Then
\[
  A_{\rm dec}x=\operatorname{ev}_\Omega\!\Big(
    \big(U(T^s)-R_\Omega(T)V(T)\big)\bmod P_\Omega(T)\Big),
  \tag{16.3}
\]
where `\operatorname{ev}_\Omega` is multipoint evaluation. Implementation:
1. Build `P_\Omega` by a balanced product tree over the points in their chosen sample order (`O(M(r)\log r)` field ops).
2. Build `R_\Omega` by fast interpolation: evaluate `P_\Omega'` at `\Omega`, form Lagrange weights `R(z_i)/P_\Omega'(z_i)` (batch inversion in production; toy uses field inversions), combine subtree polynomials (`O(M(r)\log r)` `J`-ops). The paper’s online/folding sections use exactly these product/remainder/interpolation-tree primitives over `k` and `J` (`online.tex:315-328,353-366`; `folding.tex:705-736`).
3. Compute `h(T)=T^s\bmod P_\Omega` by `\log_2 s` modular squarings (`T^{2^e}`).
4. Compose `U(T^s)\bmod P_\Omega`. The toy uses Horner modular composition `U(h(T))\bmod P_\Omega` with a precomputed reciprocal of `\operatorname{rev}(P_\Omega)` (`RemCtx`), plus `R_\Omega V\bmod P_\Omega` by multiplication and fast remainders. **Cost caveat:** generic Horner modular composition costs `O(d_D\,M(r))` polynomial ops; if `d_D=\Theta(r)` this can be as large as the dense matvec order `rC`. Faster valid options are: (i) exploit `s=2^e` and substitute `U(T^s)` sparsely (degree `\le d_D s=O(d r)` at paper parameters `r=\Theta(s^2)`), then reduce once by `P_\Omega` with fast division, cost `O(M(d r))`; or (ii) evaluate the low-degree `U` directly at the points `z_i^s` using a second product tree, and `V` at `z_i`, cost `O(M(r)\log r)` `J`-ops, then multiply pointwise by `R(z_i)`. The latter is the cheapest structured forward matvec and is exact because `z\mapsto z^s` is injective on `\Omega`; no remainder of the high-degree composition is needed if one only wants the sample values. Clearly charge modular composition honestly: only the sparse/fast-evaluation variants give a genuine speedup over dense `O(rC)`.
5. Multipoint-evaluate the reduced difference at `\Omega` (`O(M(r)\log r)`).

**Transpose.** For `y\in J^r`,
\[
  (A_{\rm dec}^Ty)=
  \Big[\Big(\sum_i y_i(z_i^s)^j\Big)_{j=0}^{d_D}
   \ \Big|\ 
   \Big(-\sum_i y_iR(z_i)z_i^j\Big)_{j=0}^{d_A}\Big].
  \tag{16.4}
\]
Both blocks are transposed Vandermonde moments `m_k=\sum_i w_i x_i^k`. The transposed multipoint-evaluation identity is
\[
  \sum_{k\ge0}m_kT^{-k-1}=\frac{N(T)}{P(T)},\qquad
  N(T)=\sum_i w_i\frac{P(T)}{T-x_i},
\]
so with `P_{\rm rev}(x)=x^rP(1/x)` (constant term 1) and `N_{\rm rev}(x)=x^{r-1}N(1/x)`,
\[
  \sum_{k\ge0}m_kx^k=\frac{N_{\rm rev}(x)}{P_{\rm rev}(x)}\pmod{x^{d+1}},
  \tag{16.5}
\]
which is computed by combining the tree numerators `N(T)` (`O(M(r)\log r)`), Newton inversion of `P_{\rm rev}` in characteristic two (`A(AB^2)=1\bmod x^{2h}`; toy uses `g\leftarrow g(fg)`), and one truncated multiplication. Cost `O(M(r)\log r+M(d))` field ops for moments up to degree `d`; the toy verifies the resulting transpose column-by-column against dense `A_dec^T` and checks the adjoint pairing.

### 2.3 Toy verification, ranks, recovery, root multiplicity extraction

**Instance.** Same field/parameters as Part 2 (`J=\F_{2^{16}}`, `k=\F_{2^8}`, `d=2,s=16,q=256,|\Omega|=112,ds=32`), fresh planted exponent `x=31415`, `\lambda=J^{\rm exp}[4321]`, digits `[(11,7),(7,10)]`. Note `s=16<32d` again: the exact linear algebra identity (16.1)–(16.5) is parameter-independent, so this validates the structured module/matvec implementation, while the two-round theorem recovery at theorem parameters is **not** asserted by this toy.

**Exact outputs (deterministic run):**

- `P_\Omega` monic degree `112`; `R_\Omega` interpolation matches all `112` samples; tree+interpolation time included.
- `h=T^s\bmod P_\Omega` computed with `4=\log_2 16` modular squarings; verified both `h=T^s\bmod P_\Omega` and `h(z)=z^s` at all 112 points; `\deg h=16`.
- Dense `A_dec` is `112\times66`, `7392` entries. Homogeneous rank `64/66`, nullity `2` (genuine rank deficiency: `A_dec` has two-dimensional kernel from the two target degrees `ds=32`; normalized affine system has nullity 1).
- **Forward tests:** `6/6` deterministic random vectors in `J^{66}` match dense `A_dec x` on all `6*112=672` row equations. For each test, the polynomial residual `F=U(T^s)+R_\Omega V\bmod P_\Omega` evaluates to `A_dec x` at `\Omega` and `6/6` interpolations of the `y` vector recover `F` exactly (`F` is the unique degree `<r` representative modulo `P_\Omega`). The canonical normalized pair (`\deg D=20,\deg A=15`, `D(0)=1`) is annihilated by both dense and fast matvec.
- **Transpose tests:** `6/6` random `y\in J^{112}` match dense `A_dec^Ty` (66 output coordinates per test, `6*66=396` coordinate equalities), and the adjoint identity `\langle y,A_{\rm dec}x\rangle=\langle A_{\rm dec}^Ty,x\rangle` passes `6/6` independent random pairs.
- **Normalized minimum-degree solution and root multiplicity extraction:** first normalized solve (`D(0)=1` moved to RHS, columns ordered `A_0..A_{32},D_1..D_{32}`) is consistent, rank `64/65`, nullity `1`; root orders give `\nu=[12,8]`, `\mu=[9,6]`, residues `(\nu-a,\mu+b+1\bmod16)=[(1,1),(1,1)]\le e_0=12`; shift `H=4034`; second min-degree solve rank `64/65`, minimum `\deg D=17`; root orders `\nu_2=[8,9]`, `\mu_2=[7,6]` yield digits `[(7,9),(8,10)]`, `x_{\rm rec}=31415=x`; the normalized min-degree pair equals the canonical shifted pair coefficient-for-coefficient, and root multiplicity formulas match (`\nu_2=a'_i+1`, `\mu_2=s-b'_i`).

### 2.4 Does fast matvec give a deterministic solver?

No established deterministic fast solver follows from a fast matvec/transpose:

1. **Black-box linear algebra is randomized.** Krylov, Wiedemann/block-Wiedemann, and Lanczos solvers use random projection/start vectors and Berlekamp–Massey; success is probabilistic (or Las Vegas with verification and random taps), requires preconditioning for rank-deficient/singular matrices, and needs `O(C)` (`C\sim` number of unknowns/block width) matvec applications plus `O(C^2)` scalar field operations for minimal polynomials. The toy already has nullity 2 homogeneous and nullity 1 affine, so singular/invariant-factor handling is not optional.
2. **Normalization and min-degree selection are affine/optimization constraints, not linear solves.** `D(0)=1` selects an affine slice; the second interpolation needs the least-degree `D` in the solution family (paper’s column-order prefix-basis argument, `interpolation.tex:260-271`). A random black-box solution gives neither normalized `D(0)=1` nor the canonical min-degree pair; recovering the whole nullspace and then optimizing degree/column support negates the matvec-only advantage, and random row/grid selection is not automatically consistent.
3. **The paper’s fast adaptive linear algebra is deterministic and structured, not generic Wiedemann.** `adaptive.tex:43-72` tests candidate columns in the target group; `74-147` selects batches of rows with unit-pivot elimination and recursive column procedure, maintaining `U,R,Z`; `148-224` handles arithmetic/restarts; `225-265` updates the growing inverse with Schur complements/cache. `solution.tex:3-50` gives deterministic composite-ring column elimination and primitive generator selection. Those algorithms exploit the actual incidence rows and unit-pivot tests; they do not need a randomized black-box solver.
4. Therefore the structured `A_dec` work is best classified as a **valid faster matvec/transpose and structured-decoder template**, contingent on a deterministic solver for minimum-degree affine selection. It does not supply a deterministic replacement for the paper’s adaptive incidence solver.

### 2.5 Idea 16 full cost accounting and comparison with incidence costs

Let `n` be the binary field degree of `F=F_{2^n}` in the paper; `d=2n`, `s` least power of two `\ge32d=64n`, `q=s^2=\Theta(n^2)`, `J=\F_{q^d}`, `r=|\Omega|=\Theta(q)=\Theta(n^2)`, `\delta=ds`, `C=2\delta+2=\Theta(q)=\Theta(n^2)` but with a small ratio: at `s=32d`, `\delta=2d\cdot32d=64d^2=q/16` (since `q=1024d^2`), so `C\approx q/8`; `r\approx q/2`; `\delta\approx r/8` asymptotically with the actual `s` factor. Polynomial multiplication in `J[T]` has cost `M(r)` `J`-ops; field multiplication in `J` costs `\tilde O(n^2)` bits (schoolbook) and inversion by powering `\tilde O(n^3)` bits; `J` has `d\log_2q=\Theta(n\log n)` binary bits (`O(15\,000)` bits already at `n=256`).

| task | cost / dimension | notes / caveat |
|---|---|---|
| Build `P_\Omega` via product tree | `O(M(r)\log r)` `k`-ops; store tree `O(r\log r)` `k`-elements (`O(r)` if levels streamed) | `P_\Omega\in k[T]` since `\Omega\subset k`; deterministic sample ordering needed; sorting/index map `O(r\log r)` |
| Interpolate `R_\Omega` | `O(M(r)\log r)` `J`-ops + `O(r)` scalar mults + batch inversion (one `J` inv) | weights `R(z_i)/P'(z_i)`; derivative eval `O(M(r)\log r)` `k`-ops; values live in `J` |
| Compute `T^s\bmod P_\Omega` | `O(M(r)\log s)` `k`-ops (`\log_2s` modular squarings) | precompute once per `\Omega`/`s` |
| Forward matvec structured | generic Horner mod-composition `O(\delta\,M(r))`; sparse `U(T^s)` + fast reduction `O(M(\delta s))`; direct evaluation at `z_i^s` and `z_i` `O(M(r)\log r)` `J`-ops | honest charge: naive Horner can match dense `O(rC)` order; only fast composition or evaluation shortcut gives real speedup. Transpose moments `O(M(r)\log r+M(\delta))` |
| Dense matvec / dense elimination | matvec `O(rC)=\Theta(q\,\delta)` `J`-ops; elimination `O(RC^2)` with `R\sim q` rows, i.e. `O(q^3)` conservatively (`cost.tex:197-199`, actual constant `\sim1/256` at `s=32d`) | `q^3` dominates the decoding budget; Krylov needs `O(C)` matvecs plus `O(C^2)` BM scalar ops, potentially `O(Cr)` structured vs `O(rC^2)` dense elimination, but is randomized and min-degree-unsolved |
| Normalization `D(0)=1` | move `D_0` column to RHS / impose one affine constraint; one extra coordinate check | homogeneous `A_dec` has scaling symmetry; toy homogeneous rank `64/66`, normalized `64/65`; if `D_0` is a zero divisor/zero on a component, extra care as in paper |
| Rank deficiency / nullspace / min-degree | rank elimination or black-box invariant factors; column ordering `A` then increasing `D`; prefix-basis test | rank deficiency observed in toy; black-box solutions need nullspace + affine projection; not free from matvec |
| Root multiplicity extraction | after canonical `D,A`: repeated division at `2d` roots `\beta_i^{-s},\beta_i^{-1}`; naive `O(d\,(ds)^2)` `J`-ops worst case, faster by derivative/Hasse/subproduct trees | required for digits; independent of matvec cost, must be charged |
| Extension arithmetic & field representation | toy `J=\F_{2^{16}}` with exp/log table; paper needs `k,J` construction, embeddings, `J` bit size `O(d\log q)=O(n\log n)`; each `J` mul `\tilde O(n^2)` bits, inv `\tilde O(n^3)` | toy table lookup is not representative; no log table at paper sizes; `P_\Omega`/`R_\Omega` have `O(q)` coefficients |
| Sample ordering & `P_\Omega` storage | deterministic ordering of `\Omega` (e.g. field polynomial order) and index lookup; `R_\Omega` and trees depend on chosen indexing but `P_\Omega`/solution do not | if erasures included, ordering must map known `z` to row; table check costs per supplied coordinate |
| Comparison to dominant incidence cost | circle/column system `c=O(q^2)=O(n^4)`, rows `a=O(q^3)=O(n^6)`, row weight `p=q+5=O(n^2)`, residues mod `L` `n` bits; basic `\tilde O(n^{14})`, adaptive `n^{9.6618+o(1)}`, space `\tilde O(n^{8.486})` | decoding is already `\tilde O(q^3)=\tilde O(n^9)` bits basic (`cost.tex:197-210`); structured improvement changes no incidence dimension or rank test, and similar polynomial-matrix/approximant costs already exist in `folding.tex:705-736` (`\tilde O(s^4)` field ops, `s^3` storage) |

**Paper’s existing polynomial-matrix/algebra context.** `online.tex:175-250` already reduces a related digit system to a polynomial matrix `\mathcal P(U)v=0\bmod U^{4s}` with `s` rows and `O(s)` columns, degree `\le s+3`, and a shifted approximant basis at precision `4s`, with quasi-linear multiplication/remainder over `k` and `J` (`online.tex:313-328`) and product/remainder/interpolation trees (`353-366`); `folding.tex:705-736` and `mixed.tex:378` state `\tilde O(s^4)` field operations and `\tilde O(s^3)` storage for that polynomial-matrix step. Thus the structured module view in Idea 16 is compatible with and partly already exploited by the paper’s space/online/folding sections; a standalone `A_dec` fast matvec does not by itself give a new leading exponent.

### 2.6 Idea 16 stopping rule and verdict

- **Fast matvec is not a deterministic solver.** Only matvec/transpose, module equivalence, interpolation/min-degree and root extraction are verified. Krylov/block-Wiedemann randomness, rank deficiency, affine normalization and minimum-degree selection prevent claiming a deterministic fast solver.
- **Decoding is already subordinate.** The two interpolations are `\tilde O(n^9)` bits in the conservative bound, while the adaptive total is `n^{9.6617636348+o(1)}` and basic total `\tilde O(n^{14})`; the dominant costs are the incidence system (`c=O(q^2), a=O(q^3)`, `p=q+5`) and its adaptive/defensive rank machinery. Even a randomized structured decoder would only improve a subleading term.
- **Stopping rule triggered as a global exponent direction.** Keep the valid structured matvec/transpose + module equivalence as an independent decoder engineering result. Do not pursue as a leading global-cost improvement; do not claim a deterministic fast solver or ECDLP improvement.

---

## 3. Combined caveats, overclaim checklist, and final verdicts

1. **No `O(n^{1/3})` / ECDLP claim.** The paper is multiplicative DLP in `\F_{2^n}^\times`; its `n` is the input binary degree, not the workspace prime-order group order. None of the toys touches an elliptic curve DLP or a prime-field target; all field systems are tiny exact diagnostics.
2. **Paper provenance.** Preprint v1.3 is primarily AI-generated and awaits human review; the Lean core is existential polynomial-time, while sharp `\tilde O(n^{14})`/`\tilde O(n^9)` and adaptive `n^{9.6618+o(1)}` bounds use hand proofs (`BINARY_DLOG_PAPER_IDEAS.md` §1.4). The threshold derivation and toy experiments here do not audit those hand proofs independently.
3. **Idea 13 threshold scope.** `e_{\max}=s/8-2d-2` and `e_{\rm crit}=s/8-2d-1` are exact for the paper’s locator/proof arrangement under `s\ge32d,d\ge2` and `e<s/2`. At `e=e_{\rm crit}` the strict support-separation `q/8-M_W>s` fails; we did **not** construct a concrete table violating the multiplicity bound itself at `e_{\rm crit}`. Enlarging `s` (hence `q`, table, columns, `[J:\F_2]`) restores the inequality for larger `e`; keeping `s` fixed beyond `e_{\rm crit}` loses the proof guarantee, not necessarily the decoder on every instance.
4. **Toy parameter caveat.** Both Part 2 and Part 3 use `d=2,s=16,q=256` over `J=\F_{2^{16}}`, which violates the theorem hypothesis `s\ge32d=64` (and `s/2=8<e_0=12`). They validate algebraic identities, matrix ranks, fast matvec/transpose, locator factoring, min-degree/root-order mechanics, and planted recovery on a small instance; they are **not** a counterexample or proof of the general theorem. The analytic table Part 1 covers admissible `s\ge32d` values.
5. **Erasure vs error.** Dropping rows (erasures) preserves consistency and in the toy leaves ranks unchanged; corrupting a value (error) is not rejected, raises ranks and changes `deg D`, and happens to decode here only because root digits survive. No error-correction or integrity-check claim is made from the single `C1` control.
6. **Structured toy implementation caveat.** Pure Python uses exp/log tables for `\F_{2^{16}}` and Karatsuba multiplication (`n^{1.585}`), not FFT/NTT quasi-linear multiplication; the product-tree/interpolation/Newton formulas are implemented in the quasi-linear `M(r)\log r` pattern, and fast matvec code uses Horner modular composition for verification. The paper-scale costs require quasi-linear polynomial arithmetic and fast division/modular composition as stated; naive Horner modular composition is not a speedup by itself.
7. **Rank/field findings for toy.** Part 2: `|\Omega|=112`, `2ds=64`, columns `65`; first ranks `62/65`, second `64/65`; all 5 erasure sets (`|E|=0,1,1,2,5`) recovered `x=40000` and passed locator identity; `C1` corrupted rank `63/65`, second `65/65`, `degD=19`, recovered true with rank/degree changed. Part 3: `A_dec` `112\times66`, homogeneous rank `64/66` nullity 2; forward `6/6` (672 row equations), module interpolation `6/6`, transpose `6/6` (396 coordinate equalities), adjoint `6/6`, normalized first rank `64/65`, second min-degree rank `64/65`, min `deg D=17`, canonical pair match yes, root extraction yes, `x_rec=31415`.
8. **Final verdicts.**
   - **Idea 13:** valid erasure-tolerant multiplicity lemma for `e\le e_{\max}=s/8-2d-2` (in particular `|E|=1,2` at `d=2,s=64`), exact single-erasure non-break; no field/dimension growth in budget; only `O(d)`-row / subleading decoding saving. **Keep as robustness/correctness refinement; not a leading cost improvement.**
   - **Idea 16:** exact module equivalence, dense-equality fast matvec/transpose, normalized min-degree recovery and root multiplicity extraction verified; fast matvec alone is **not** a deterministic solver, and decoding is already subordinate to the incidence system. **Stopping rule triggered as a global exponent direction; keep valid structured decoder note only.**

---

## 4. File list (new only)

- `C10_BINARY_INTERP_OPTION.md`
- `c10_binary_interp_toy.py`
- `c10_binary_interp_output.txt`

No existing workspace file was modified.
