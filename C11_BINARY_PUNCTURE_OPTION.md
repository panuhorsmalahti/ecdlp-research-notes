# C11 — Adversarial puncturing threshold of the binary trace-interpolation equations

**Date:** 16 Dec 2026  
**Files (new only; no existing file modified):**

- `C11_BINARY_PUNCTURE_OPTION.md` (this note)
- `c11_binary_puncture_toy.py`
- `c11_binary_puncture_output.txt`

**Reproduction (from `workspace`):**

```text
python c11_binary_puncture_toy.py > c11_binary_puncture_output.txt
```

Recorded run on Python 3.13.14 (Windows, pure stdlib, no numpy): **internal runtime 34.034 s**, exit code 0. All mathematical content is deterministic (seeded RNGs `20261216`, `11`, `77`, `99`, `7`, `123`); only elapsed/runtime values vary between runs. **No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim is made.** All finite fields/matrices are tiny exact diagnostics.

**Sources read.**

- `CODEX_NEXT_IDEAS_11.md` C11-25 (lines 1702–1753).
- `C10_BINARY_INTERP_OPTION.md`, `c10_binary_interp_toy.py`, `c10_binary_interp_output.txt`; `C10_BINARY_DEGREE_OPTION.md`, `C10_BINARY_DEGREE_AUDIT.md`; `BINARY_DLOG_PAPER_IDEAS.md` (§1.2–1.4, §2.1–2.2, §2.6–2.7).
- Official binary-field preprint v1.3 sources in  
  `temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\`:  
  `parameters.tex` (`eq:params` lines 13–27; curve-count condition 59–63), `interpolation.tex` (`thm:two` 15–26; `lem:interpolate` 40–50 with proof 51–144; first/second systems 167–180, 210–271; column-order min-degree 260–271; cost 273–284), `shortparams.tex` (`prop:shortparams` 9–19; proof 117–213; smaller-parameter passage 215–240), `adaptive.tex` (`thm:adaptive` 10–26 retaining `eq:params`; candidate/witness tests 43–72; batch row selection 74–147; inverse/cache update 225–265), `overview.tex` (14–26, 78–101), `main.tex`.  
  The provenance caveat of `BINARY_DLOG_PAPER_IDEAS.md` §1.4 is retained: v1.3 is primarily AI-generated and awaits human review; only the existential polynomial-time core is Lean-checked, while sharp cost bounds and hand proofs are not independently human-audited here.

---

## 0. Bottom line

1. **Exact general criterion (formalized in §1).** For `I = Ω \ E`, let `M_I` be the `|I| × C` matrix (`C = 2ds+1`) of the normalized difference map
   \[
     \Phi_I: V\to J^I,\qquad (D,A)\mapsto \big(D(z^s)+R(z)A(z)\big)_{z\in I},\qquad
     V=\{\deg D,\deg A\le ds,\ D(0)=0\}.
   \]
   Let `r = rank M_Ω`, `h = n-r` (`n=|Ω|`), and let `H` (`h×n`) be a basis of `ker M_Ω^T`. Then
   \[
     r-\operatorname{rank}M_{\Omega\setminus E}=|E|-\operatorname{rank}(H_E),
   \]
   where `H_E` is the submatrix of columns indexed by `E`. Thus **`E` is destructive (new kernel / rank drop) iff the `H`-columns on `E` are linearly dependent**. The minimum destructive puncture size is exactly the minimum distance `d_min` of the induced evaluation code `C_code = im M_Ω`, equivalently the girth of the column matroid of `H`. The Singleton/row-shortage bound is `d_min ≤ h+1`; every `|E|>h` is automatically destructive. Coefficient ambiguity is ranked separately from exponent-recovery ambiguity (§1.2); a rank drop is necessary for exponent ambiguity but not sufficient.

2. **Exact exhaustive small toy (`J=F_{2^{12}}, k=F_{2^6}, d=2, s=8, q=64, |Ω|=36, C=33`; both theorem margins fail).**
   - `x=755, λ=1`: `rank=33/33`, `κ_Ω=0`, `h=3`. Exact destructive counts: `|E|=1: 0/36`, `|E|=2: 0/630`, `|E|=3: 0/7140`, `|E|=4: 58905/58905` (every 4-subset, since `h=3`); **`d_min=4` exactly**.
   - `x=1195, λ=1`: `rank=33/33`, `κ_Ω=0`, `h=3`. Exact destructive counts: `0/36`, `0/630`, **`5/7140` triples** `(0,9,28),(4,16,22),(14,15,19),(14,29,34),(18,25,29)`, all 58905 four-subsets; **`d_min=3` exactly**. The triple `(0,9,28)` has an explicit kernel difference with `deg A=16`, `deg D=16`, residual support exactly `{0,9,28}` of weight 3.
   - At the exact low-weight differences the two-round min-degree decoder **still recovers the planted exponent** (`x=755` on any 4-set; `x=1195` on `(0,9,28)`): the new kernel vector has `deg D=16`, larger than the canonical `D`-degree (`9` first round, `8` second), so min-degree selection keeps the true pair. Exponent change under the decoder appears later: for `x=755`, 20/20 random `e=10` punctures recover, while 20/20 random `e=11` fail (example `x_rec=1690` vs `755`, `rank=25`, nullity 8), even though the ratio subgroup on the remaining 25 points still has full order `4095` (table-level exponent remains unique).
   - `x=1234, λ=1`: baseline `rank=32/33`, `κ_Ω=1` (kernel degree pair `(degA,degD)=(12,14)`), so coefficient uniqueness already fails at `E=∅`; `|E|=1,2,3` all non-destructive, `h=4` gives `d_min∈{4,5}` (not settled).

3. **C10-E13/E16 toy (`J=F_{2^{16}}, k=F_{2^8}, d=2, s=16, q=256, |Ω|=112, C=65`; `s<32d` and `s<8d+8`).**
   - E16 `x=31415, λ=exp[4321]`: baseline `rank=64/65`, `κ_Ω=1` (kernel degree pair `(31,21)`), `h=48`; baseline decode recovers `31415`, `second_rank=64`, `degD2=17`, residues `[(1,1),(1,1)]`, `H=4034`.
   - E13 `x=40000, λ=exp[1234]`: baseline `rank=62/65`, `κ_Ω=3` (kernel degree pairs `(5,30),(20,15),(21,31)`), `h=50`; baseline decode recovers `40000`, `second_rank=64`, `degD2=18`, residues `[(0,1),(1,1)]`, `H=60745`.
   - Exact destructive singles/pairs: **0/112 and 0/6216** for both planted tables.
   - **All 510 absolute trace hyperplanes** `{z∈Ω: Tr_{k/F2}(a z)=b}` (sizes 48–64) are destructive for both. The four size-48 hyperplanes (`a∈{26,27,324,325}, b=0`) are all `s`-closed and genuinely algebraic: E16 rank drop 1, explicit difference weight **48** (`degA=31,degD=28`); E13 rank drop 2, explicit difference weight **47** (`degA=28,degD=23`, support size 47 inside the 48-set). Sizes ≥49 are partly/fully row-shortage destructive (`h=48` or `50`).
   - **F2-Frobenius-orbit-closed sets:** 14 orbits of size 8; no single orbit destructive (`0/14`). All `6475` F2-orbit-closed unions of size ≤48 tested: for E16 exactly **4** destructive, all size 48, drop 1, weight 48; for E13 exactly **1**, orbit-index combo `(0,3,4,5,12,13)`, size 48, drop 1, weight 48. Thus within the F2-orbit-closed family the minimum destructive size is exactly 48 for both planted tables.
   - `s`-involution pairs `{z,z^s}`: 56 pairs, no fixed points in `Ω`; all 56 single pairs safe, and random unions of `k` pairs (`k=1,2,4,8,12,16,20,24`; 20 trials each) are `0/20` destructive at every size up to 48. Yet the four size-48 trace hyperplanes are `s`-closed and destructive: **random orbit-union sampling misses the structured `s`-closed puncture**.
   - Relative trace fibers (`271` distinct sets, sizes 4–12), multiplicative cosets (`254` nonempty coset intersections, sizes 1–48), and `1000` random codim-2 absolute-trace intersections (sizes 18–38) are all **0 destructive**.
   - Random punctures: for E16 (`h=48`) `0/100` destructive at every tested `e≤48` (`1,2,3,5,10,20,30,40,47,48`), then `100/100` destructive from `e=49` (drop 1) onward; for E13 (`h=50`) `0/100` up to `e=50`, then `100/100` from `e=51`. This saturation is the row-shortage guarantee `|E|>h`, not an algebraic distance phenomenon.
   - At the destructive low-weight structured sets (`trace48`, `F2union48`) the two-round decoder **still recovers the planted `x`** (`x_rec=31415/40000`; rank drops and nullity grows). Exponent changes occur at larger structured sets: E13 trace hyperplane `a=7401,b=1` of size 62 gives `x_rec=4790≠40000` (`rank=50`, nullity 15, `degD2=17`); its F2-union of first 8 orbits (size 64) also gives `x_rec=4790` (`rank=48`, nullity 17, `degD2=15`). E16 F2-union of first 10 orbits (size 80) gives `x_rec=30326≠31415` (`rank=32`, nullity 33, `degD2=0`). In all these cases the ratio subgroup on the remaining `S` still has **full order `65535=N`**, so the table values still identify the exponent uniquely; the failure is min-degree/coefficient selection, not table-level non-identifiability.

4. **Budget verdict / stopping rule.**
   - C10-E13's main-lemma claimed budget at the smallest main row `d=2, s=64` is `e_max=2` (`e_crit=3`). That finite-field instance (`q=4096, J=F_{2^{24}}, |Ω|≈2048, C=258`) was **not** run; no theorem-parameter low-weight difference was constructed, so **the claimed `e_max=2` is not refuted**.
   - The toy parameters `s=8,16` violate `s≥32d` (and shortparams `s≥8d+8`); their `e_max` formula values are negative (`-5, -4`). Their exact/explicit thresholds (`d_min=3/4` at `s=8`; upper bounds `47/48` at `s=16`) must **not** be extrapolated to theorem parameters.
   - **Stopping rule applied to the objects actually tested:** a uniform erasure budget for the `s=8` toy stops at the first explicit weight-3/4 difference; for the `s=16` toys it stops at the explicit weight-47/48 differences (and at `47` for E13 if a weight-47 support is used). No uniform toy budget beyond those sizes is claimed. The theorem-regime `e_max=2` budget is not stopped because no valid theorem-parameter counterexample was produced; its proof boundary `e_crit=3` is unchanged.

---

## 1. Formal setup: map, induced code, and destructive punctures

### 1.1 Interpolation map and evaluation code

Let `k=F_q`, `q=s^2`, `J=F_{q^d}`, `N=q^d-1`, `Ω⊂k^\times`, and fix nonzero sample values `R:Ω→J^\times` (for planted tables `R(z)=λ(1+β z)^x`). Put
\[
  V=\{(D,A)\in J[T]^2:\ \deg D,\deg A\le ds,\ D(0)=0\},\qquad C=2ds+1.
\]
The columns of the normalized system are `A_0,…,A_{ds},D_1,…,D_{ds}` (in characteristic two the equation is `D(z^s)+R(z)A(z)=0`). For `I⊆Ω` (in our applications `I=Ω\E`), define the linear interpolation/difference map and its matrix
\[
  \Phi_I:V\longrightarrow J^I,\quad (D,A)\longmapsto \big(D(z^s)+R(z)A(z)\big)_{z\in I},
  \qquad
  M_I=\Big[\,R(z_i)z_i^j\ (0\le j\le ds)\ \Big|\ z_i^{sj}\ (1\le j\le ds)\,\Big]_{i\in I}.
\]
The normalized affine system on `I` is `D(z^s)+R(z)A(z)=0` for `z∈I` with `D(0)=1`, `deg D,deg A≤ds`; explicitly `M_I x = 1` with `x=(A_0,\dots,A_{ds},D_1,\dots,D_{ds})` (over characteristic two, `+` equals `-`). If `(D_*,A_*)` is one normalized solution on `Ω` (e.g. the planted canonical pair), then `(D_*,A_*)` restricts to a solution on every `I⊆Ω`, and **every** normalized solution on `I` is
\[
  (D,A)=(D_*,A_*)+v,\qquad v\in \ker M_I .
\]
Hence `ker M_I` is exactly the space of differences of admissible normalized solutions on `I`; the affine solution dimension is `C-rank M_I`.

Define the **induced evaluation code**
\[
  \mathcal C =\operatorname{im} M_\Omega
   =\big\{ \big(D(z^s)+R(z)A(z)\big)_{z\in\Omega}:\ (D,A)\in V\big\}\subseteq J^\Omega .
\]
It has length `n=|Ω|` and dimension `r=rank M_Ω`. Its nonzero words are the evaluations on `Ω` of nonzero differences of normalized coefficient solutions; the support of a nonzero difference `v` is `supp(M_Ω v)`, the set of points where two normalized solutions disagree. Note that the baseline kernel `K_Ω=ker M_Ω` (dimension `κ_Ω=C-r`) is the space of differences that vanish on all of `Ω`; these produce the zero codeword, so `dim C = C-κ_Ω=r`.

### 1.2 Dual parity check, rank identity, and exact threshold

Let `H` be an `h×n` matrix (`h=n-r`) whose rows are a basis of the dual code `C^⊥=ker M_Ω^T`; then `c∈C ⇔ Hc=0`. For `E⊆Ω`, let `H_E` be the `h×|E|` submatrix of columns indexed by `E`.

**Proposition (rank identity).**
\[
  \boxed{\ r-\operatorname{rank}M_{\Omega\setminus E}=|E|-\operatorname{rank}(H_E)\ }
\]
Consequently:
- `E` is **kernel-destructive** (`P_kernel(E)`) iff `rank(H_E)<|E|`, i.e. the `H`-columns on `E` are linearly dependent; the rank drop / nullity growth is `|E|-rank(H_E)`.
- The **minimum destructive puncture size** is
  \[
    d_{\min}(C)=\min\{\operatorname{wt}(c):0\ne c\in\mathcal C\}
     =\min\{|E|:\operatorname{rank}M_{\Omega\setminus E}<r\}
     =\min\{|E|:H_E\text{ has dependent columns}\}.
  \]
- Every `|E|<d_min` is safe (uniqueness relative to baseline); any support of a minimum-weight codeword is destructive.
- Since `H` has `h` rows, any `h+1` columns are dependent, so `d_min≤h+1`; every `|E|≥h+1` is automatically destructive by row shortage (`|E|-rank(H_E)≥|E|-h`). This is the Singleton bound for `C` and explains the sudden `100%` random destruction at `e=h+1` in the toys.

*Proof.* A codeword `c∈C` supported in `E` is determined by its restriction `c_E∈ker H_E`; conversely every `c_E∈ker H_E`, extended by zeros, lies in `C` because `Hc=0`. Thus the dimension of codewords of `C` supported in `E` is `|E|-rank(H_E)`. This is exactly the dimension of the kernel of the restriction map `C→J^{Ω\setminus E}`, i.e. `r-rank M_{\Omega\setminus E}`. ∎

### 1.3 Coefficient ambiguity versus exponent ambiguity

We separate three notions; the script reports all applicable ones.

- **`P_kernel(E)` / new coefficient ambiguity:** `rank M_{Ω\setminus E}<rank M_Ω` (equivalently `ker M_{Ω\setminus E}⊋ker M_Ω`). This is the exact threshold governed by `d_min` above.
- **`P_coeff(E)` / coefficient uniqueness fails:** `ker M_{Ω\setminus E}≠0` (normalized system has more than one solution). If baseline `κ_Ω=C-r=0`, this is equivalent to `P_kernel(E)`. If baseline `κ_Ω>0` (both `s=16` toys and the `s=8` `x=1234` control), coefficient uniqueness already fails at `E=∅`; we then report baseline nullity `κ_Ω` and its growth `κ_{Ω\setminus E}=κ_Ω+|E|-rank(H_E)`.
- **`P_exp(E)` / exponent-recovery ambiguity:** tested in two distinct senses:
  1. **Decoder exponent change (a):** the paper's two-round min-degree decoder (`interpolation.tex:167-271`) applied to the surviving rows returns `x_rec≠x_*`, becomes inconsistent, or produces out-of-range digits.
  2. **Table-level exponent ambiguity (b):** there exist `x'≠x_* mod N` and `λ'∈J^\times` with `λ'(1+βz)^{x'}=R(z)` for all `z∈I`. This is equivalent to the subgroup of `J^\times` generated by `{(1+βz)/(1+βz_0):z∈I\setminus\{z_0\}}` having order `<N`; if the order is `N`, the table values on `I` determine the exponent uniquely modulo `N` regardless of coefficient ambiguity.

**Relation.** For fixed `R`, table-level exponent ambiguity (b) implies `P_kernel`: if `rank M_I=C`, then `ker M_I=0` and the normalized coefficient pair on `I` is unique; both canonical pairs `(D_*,A_*)` for `x` and `x'` are normalized solutions of degree `≤ds` on `I` (canonical degrees `∑(a_i+1)≤ds`, `∑(s-b_i)≤ds`), hence equal, and their root orders at `β_i^{-s},β_i^{-1}` force equal digits and equal `x mod N`. Decoder failure (a) likewise cannot occur while `rank M_I=C` if the canonical extraction is applied to the unique (true) pair. Conversely **`P_kernel` does not imply `P_exp`**: the toys exhibit destructive punctures where the extra kernel vector has larger `D`-degree than the canonical pair, so the min-degree decoder still selects the true pair and recovers `x_*`. Conversely, exponent changes in the toys occur at larger punctures where the ratio subgroup still has full order `N` — so they are min-degree/coefficient-selection failures, not table-level non-identifiability.

---

## 2. Parameter sets and the erasure threshold in the theorem regime

### 2.1 Source parameter facts

- **Main parameters** (`parameters.tex:15-21`, `eq:params`): for `n≥4`, `d=2n`, `s=2^{ceil(log2(32d))}`, `q=s^2`, `k=F_q`, `J=F_{q^d}`, `M=2^n-1`, `N=q^d-1`. The curve condition `q<m≤q+4d` uses `s≥32d` (`parameters.tex:59-63`).
- **Interpolation theorem** (`interpolation.tex:15-26,40-50`): `d≥2`, `s≥32d`, `s` a power of two, `q=s^2`, `J=F_{q^d}`; `|Ω_c|>2ds`; `e_0=4d+4` root-order bound. The first system (`eq:two-system`, lines 167-171) is exactly `D(z^s)=R(z)A(z)` on `Ω_c`, `D(0)=1`, `deg D,deg A≤ds`. The second system minimizes `deg D` with columns ordered `A` first then `D` in increasing degree (`interpolation.tex:260-271`).
- **Short-parameter variant** (`shortparams.tex:9-19`, `prop:shortparams`): for positive integer `h`, powers of two `s≥(4+4/h)d+8` suffice, with at most `h` first and `ceil(h/2)` second interpolations and root-order constant `e_sp=s/2-2`. The smaller-degree passage (`shortparams.tex:229-240`) allows any even `6≤d≤2n` with `n | j d` (`s=2^j`). The C10-E13 erasure formula `e_max=s/8-2d-2` was derived under the **main** lemma `s≥32d`; it is not derived for the shortparams lemma.
- **Adaptive version** (`adaptive.tex:10-41,43-72,74-147,225-265`): keeps the original `eq:params`; its unit tests `V_w^{β_z}=V_z^{β_w}` and row-batch selection operate on the incidence system over `Z/L` (`C_0p_b=0, M_rp_b=d_{2r}Ψ`), not on the trace-interpolation sample set `Ω_c`. It therefore does not provide an alternative puncturing budget for the equations studied here; the two trace interpolations remain `O(q^3)` `J`-operations (`interpolation.tex:273-277`, `cost.tex:197-210`), subordinate to the dominant incidence system.

### 2.2 Exact analytic threshold table (C10-E13 formula, main regime)

From `C10_BINARY_INTERP_OPTION.md` §1.3: after multiplying by the erasure locator `L_E(T)=∏_{e∈E}(T-e)^s`, `deg W≤2ds+se`, `deg G≤2ds+e`; support separation requires `q/8-(2ds+se)>s`, i.e. `e<e_crit=s/8-2d-1`; thus
\[
  e_{\max}=e_{\rm crit}-1=\frac{s}{8}-2d-2,\qquad e_{\rm crit}=\frac{s}{8}-2d-1 .
\]
At `e=e_crit`, separation equals `s` exactly and the strict `>s` step fails (a proof boundary, not a constructed violation). The script recomputes the table:

| `d` | `s` | regime | main `s≥32d` | SP h=1 `s≥8d+8` | `q=s^2` | `ds` | homogeneous cols `2ds+2` | `[J:F_2]=d log2 q` | `e_max` | `e_crit` | `sep(e_max)` | `sep(e_crit)` |
|---:|---:|---|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 32 | SP-h1 only | no | yes | 1024 | 64 | 130 | 20 | n/a | n/a | n/a | n/a |
| 2 | 64 | main+SP | yes | yes | 4096 | 128 | 258 | 24 | **2** | **3** | 128 | 64 |
| 4 | 128 | main+SP | yes | yes | 16384 | 512 | 1026 | 56 | 6 | 7 | 256 | 128 |
| 6 | 256 | main+SP | yes | yes | 65536 | 1536 | 3074 | 96 | 18 | 19 | 512 | 256 |
| 8 | 128 | SP-h1 only | no | yes | 16384 | 1024 | 2050 | 112 | n/a | n/a | n/a | n/a |
| 8 | 256 | paper `n=4` main | yes | yes | 65536 | 2048 | 4098 | 128 | 14 | 15 | 512 | 256 |

Here `sep(e)=q/8-(2ds+se)`. For main-valid rows the script asserts `sep(e_max)>s`, `sep(e_crit)=s`, `2l<s` (`l=2d+2`), and `h_max≤2d` at `e_max`.

**Smallest sets and finite-field feasibility.**
- Paper global smallest `n=4`: `d=8, s=256, q=65536, J=F_{2^{128}}` — far beyond toy matrices.
- Smallest main-local interpolation row `d=2`: `s=64, q=4096, k=F_{4096}, J=F_{2^{24}}`, `|Ω|>2ds=256` (actually `≈q/2≈2048`), columns `2ds+2=258`. A dense `~2048×258` matrix over `F_{2^{24}}` plus parity check was **not** run in pure stdlib here; the table is analytic.
- Smallest shortparams h=1 local row `d=2`: `s=32, q=1024, J=F_{2^{20}}`, `|Ω|>ds=64` (`≈512`), normalized columns `129`; also not run.
- Smallest feasible overdetermined trace fields used for exact finite-field experiments:
  - `s=8, d=2, q=64, k=F_{64}, J=F_{2^{12}}`: `|Ω|=36 > 2ds=32`, `C=33`, `e_0=12`. (`s=4, q=16, J=F_{2^8}` gives `|Ω|=8 < C=17`, underdetermined.)
  - `s=16, d=2, q=256, k=F_{256}, J=F_{2^{16}}`: C10-E13/E16 toy, `|Ω|=112`, `2ds=64`, `C=65`, `e_0=12`.
  Both violate `s≥32d` (`8<64`, `16<64`) and `s≥8d+8` (`8<24`, `16<24`); they are exact algebraic diagnostics, not theorem-parameter confirmations and not counterexamples to theorem-regime bounds.

---

## 3. Exact exhaustive toy: `s=8`, `J=F_{2^{12}}`, `|Ω|=36`, `C=33`

**Instance.** `J=F_{2^{12}}` with primitive polynomial `x^12+x^6+x^4+x+1` (`0x1053`), `k=F_{64}` subfield, `c=1, η=0`, `β=2` of degree 2 over `k`, `root_D=[3780,2186]`, `root_A=[2089,2760]` none in `k`. `Ω` has 36 elements; `ds=16`; `C=33`; `N=4095`; baseline field/Ω setup 0.002 s.

### 3.1 Baseline ranks and exact destructive counts

| planted | `λ` | digits `(a_i,b_i)` | `rank M_Ω` | `κ_Ω=C-r` | `h=n-r` | exact destructive `|E|=1,2,3` | `|E|=4` | exact `d_min` |
|---|---:|---|---:|---:|---:|---|---|---:|
| `x=755` | 1 | `[(6,3),(1,3)]` | 33/33 | 0 | 3 | `0/36, 0/630, 0/7140` | all 58905/58905 | **4** |
| `x=1195` | 1 | `[(5,3),(2,2)]` | 33/33 | 0 | 3 | `0/36, 0/630, 5/7140` | all 58905/58905 | **3** |
| `x=1234` | 1 | — | 32/33 | 1 | 4 | `0/36, 0/630, 0/7140` | not enumerated | `∈{4,5}` (not settled) |

- For `h=3`, any 4 columns of `H` are linearly dependent, so every 4-subset is destructive; all 4-subsets count 58905. For `x=1234` (`h=4`), no 1/2/3-subset is destructive; `d_min∈{4,5}` was not settled; baseline kernel has degree pair `(degA,degD)=(12,14)` and the baseline decoder recovers `1234` (`second_rank=31`, `degD2=8`).
- Rank identity `r-rank M_S=|E|-rank(H_E)` was verified against direct matrix ranks on four sample sets including `E=[]`, singletons, and a 4-set.

### 3.2 Explicit low-weight differences and planted recovery

- **`x=1195`, triple `E=(0,9,28)` (one of five):** `ker M_{Ω\E}` has dimension 1; the explicit difference has `deg A=16`, `deg D=16`, residual `M_Ω v` supported **exactly** on `{0,9,28}` with weight 3 (`rows_S` equations zero verified). First solve on `S` has `rank=32/33`, nullity 1; second solve has `rank=31`, `degD2=8`; **decoder still recovers `x=1195`**. The ratio subgroup order is `4095/4095` both on full `Ω` and on `S=Ω\E`, so table-level exponent is unique mod `4095`.
- **`x=755`, `E=[0,1,2,3]` (any 4-set):** explicit difference `deg A=16`, `deg D=16`, residual weight 4 with support `{0,1,2,3}`, `ker_dim_S=1`, `rank_drop=1`. Decoder on `E`: `rank=32/33`, nullity 1, `second_rank=31`, `degD2=8`, **recovers `x=755`**. Again the extra kernel vector has `D`-degree 16 > canonical `D`-degree (true `D` degree 9 first round, 8 second), so the min-degree solution stays canonical.

### 3.3 Exponent-change control (decoder, not table-level)

For `x=755` (20 deterministic random trials each from seed `11`): `e=10` random punctures recovered `20/20`; `e=11` failed `20/20`. Recorded example:
`E11=[11,6,28,19,9,2,17,25,22,20,1]` → `rank=25`, nullity 8, `x_rec=1690≠755`, `degD2=8`; the remaining 25 points still generate the full ratio subgroup `4095/4095`. Thus the exponent change is a min-degree/affine-selection failure under heavy rank drop, not table-level non-identifiability. The coefficient threshold is `d_min=4` (or 3 for `x=1195`), much smaller than this empirical decoder-change size.

### 3.4 Structured punctures at `s=8`

- `s`-orbits (`z→z^s`, 18 pairs, no fixed points): `0/18` destructive (all pairs smaller than `d_min`).
- Absolute trace hyperplanes `Tr_{k/F2}(a z)=b`: `126` sets (`a∈k^\times`, `b∈F_2`), sizes 14–22, **126/126 destructive** for both full-rank planted tables simply because every size (`≥14`) is `≥ d_min` (4 or 3) and `h=3`.
- For `x=1234`, the same 126 trace sets sizes 14–22 are all destructive trivially by row shortage (`|E|>h=4`, drop `=|E|-4` observed).

---

## 4. C10-E13/E16 toy: `s=16`, `J=F_{2^{16}}`, `|Ω|=112`, `C=65`

**Instance.** `J=F_{2^{16}}` (`x^16+x^12+x^3+x+1` = `0x1100B`), `k=F_{256}` subfield, `c=1,η=0`, `β=2` degree 2, `root_D=[37419,16029]`, `root_A=[34821,14426]` none in `k`. `|Ω|=112`, `ds=32`, `C=65`, `N=65535`; setup 0.026 s.

### 4.1 Baseline kernels and exact counts

| instance | `x` | `λ` | digits | `rank` | `κ_Ω` | `h` | kernel degree pairs `(degA,degD)` | baseline decode |
|---|---:|---|---|---:|---:|---:|---|---|
| E16 | 31415 | `exp[4321]` | `[(11,7),(7,10)]` | 64/65 | 1 | 48 | `[(31,21)]` | rec `31415`, first rank 64/null 1, second rank 64, `degD2=17`, residues `[(1,1),(1,1)]`, `H=4034` |
| E13 | 40000 | `exp[1234]` | `[(4,0),(9,12)]` | 62/65 | 3 | 50 | `[(5,30),(20,15),(21,31)]` | rec `40000`, first rank 62/null 3, second rank 64, `degD2=18`, residues `[(0,1),(1,1)]`, `H=60745` |

Both have baseline intrinsic coefficient ambiguity (`κ_Ω=1,3`), yet the planted two-round decoder succeeds (`E=0`). Exact destructive singles: `0/112`; exact destructive pairs: `0/6216` for both planted tables. Rank identity verified on six sets including `e=48,49`.

### 4.2 Absolute trace hyperplanes (all 510 sets)

Size histogram (same for both planted tables):
`{48:4, 49:16, 50:36, 51:24, 52:34, 53:40, 54:36, 55:48, 56:34, 57:48, 58:36, 59:40, 60:34, 61:24, 62:36, 63:16, 64:4}`. All **510/510** are destructive for both.

- **E16 (`h=48`):** size 48 drop 1; size 49 drop 1; size 50 drop 2; …; size 64 drop 16 (i.e. `drop=e-48` for `e≥49`, and genuine drop 1 at `e=48`). The four size-48 sets are `(a,b)=(26,0),(27,0),(324,0),(325,0)`; each is `s`-closed and has explicit difference weight **48** (`degA=31,degD=28`; e.g. support begins `[4,5,7,8,13,14,15,16,24,25,26,28,...]`).
- **E13 (`h=50`):** sizes 48–52 drop 2; size 53 drop 3; …; size 64 drop 14. The same four size-48 sets are `s`-closed; each has a 2-dimensional supported-codeword space with exact minimum weight **47** (`degA=28,degD=23`; support size 47 inside the 48-set, beginning `[5,7,8,13,14,15,16,24,25,26,28,29,...]`). Exact minimization over the 2-dimensional residual subspace tried all 47 cancellation ratios; minimum is 47.

Thus `d_min ≤ 48` for E16 and `d_min ≤ 47` for E13; these are explicit upper bounds/counterexamples, not proofs of exact global `d_min` for the `s=16` toys (generic codewords of weight 41–46 were not searched exhaustively).

### 4.3 Frobenius orbits, `s`-pairs, and other structured families

- **F2-Frobenius orbits (`z→z^2`):** 14 orbits, all size 8; `0/14` single orbits destructive. **All 6475 F2-orbit-closed unions of size ≤48** (`∑_{k=1}^6 C(14,k)`) were tested: E16 has **4** destructive, all size 48, drop 1, weight 48, orbit-index combinations `(1,2,9,10,11,13)`, `(1,3,7,8,11,13)`, `(2,3,6,7,8,10)`, `(2,4,5,7,10,11)`; E13 has **1**, `(0,3,4,5,12,13)`, size 48, drop 1, weight 48. No smaller F2-orbit-closed union is destructive; any union of size >48 is row-shortage destructive. Hence the minimum destructive size **within the F2-orbit-closed family is exactly 48** for both E16 and E13.
- **`s`-involution pairs (`z→z^s`, `s=16`):** 56 pairs, no fixed points in `Ω` (`z∈F_{16}^\times` has absolute trace zero because `[F_{256}:F_{16}]=2`); all 56 single pairs safe. Random unions of `k` pairs gave `(size, destructive/20)`: `(2,0),(4,0),(8,0),(16,0),(24,0),(32,0),(40,0),(48,0)`; random sampling at size 48 missed the four size-48 trace hyperplanes, which are all `s`-closed and destructive. Thus **structured orbit-closed punctures beat random structured sampling** at the same size.
- **Relative trace fibers** `{z∈Ω: Tr_{k/F_s}(a z)=b}`: 271 distinct sets, sizes `{4:24,5:40,6:56,7:48,8:29,9:40,10:32,12:2}`, **0 destructive** for both.
- **Multiplicative subgroup cosets of `k^\times`:** 254 nonempty coset intersections (all subgroup indices dividing 255, excluding the whole `Ω` trivial index 1), sizes `{1:112,2:96,4:8,6:16,8:10,12:4,16:1,24:4,32:2,48:1}`, **0 destructive** for both.
- **Random codim-2 absolute-trace intersections:** 1000 sampled (seed 7), sizes 18–38, **0 destructive** for both.

### 4.4 Random punctures

`(e, destructive, trials, max_drop)` with fixed seed 123:

- **E16 (`h=48`):** `(1,0,100,0)`, `(2,0,100,0)`, `(3,0,100,0)`, `(5,0,100,0)`, `(10,0,100,0)`, `(20,0,100,0)`, `(30,0,100,0)`, `(40,0,100,0)`, `(47,0,100,0)`, `(48,0,100,0)`, then `(49,100,100,1)`, `(50,100,100,2)`, `(51,100,100,3)`, `(56,30,30,8)`, `(64,30,30,16)`.
- **E13 (`h=50`):** `0/100` at every tested `e≤50` (`1,2,3,5,10,20,30,40,47,48,49,50`), then `(51,100,100,1)`, `(56,30,30,6)`, `(64,30,30,14)`.

Random punctures are non-destructive up to the row-shortage threshold `h`, and saturate at `100%` for `e=h+1` because `|E|>h` forces `drop≥|E|-h≥1`; this is not a statement that random punctures approach `d_min`. Structured size-48 punctures are destructive while random size-48 subsets are `0/100`.

### 4.5 Recovery controls, coefficient vs exponent ambiguity, and table-level order

| control (E16 `x=31415` unless noted) | `|E|` | recovered | `x_rec` | rank after | nullity | second rank | `degD2` | ratio subgroup order |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| E0 | 0 | true | 31415 | 64 | 1 | 64 | 17 | 65535/65535 |
| pair `[0,1]` | 2 | true | 31415 | 64 | 1 | 64 | 17 | 65535/65535 |
| F2 orbit 0 | 8 | true | 31415 | 64 | 1 | 64 | 17 | 65535/65535 |
| trace48 `(a=26,b=0)` | 48 | true | 31415 | 63 | 2 | 63 | 17 | 65535/65535 |
| F2-union48 `(1,2,9,10,11,13)` | 48 | true | 31415 | 63 | 2 | 64 | 17 | 65535/65535 |
| random48 | 48 | true | 31415 | 64 | 1 | 64 | 17 | 65535/65535 |
| F2-union80 (first 10 orbits) | 80 | **false** | **30326** | 32 | 33 | 32 | 0 | 65535/65535 |
| E13 E0 | 0 | true | 40000 | 62 | 3 | 64 | 18 | 65535/65535 |
| E13 pair / F2 orbit 0 | 2 / 8 | true | 40000 | 62 | 3 | 64 | 18 | 65535/65535 |
| E13 trace48 `(a=26,b=0)` | 48 | true | 40000 | 60 | 5 | 63 | 18 | 65535/65535 |
| E13 F2-union48 `(0,3,4,5,12,13)` | 48 | true | 40000 | 61 | 4 | 64 | 18 | 65535/65535 |
| E13 random48 | 48 | true | 40000 | 62 | 3 | 64 | 18 | 65535/65535 |
| E13 trace62 `(a=7401,b=1)` | 62 | **false** | **4790** | 50 | 15 | 50 | 17 | 65535/65535 |
| E13 F2-union64 (first 8 orbits) | 64 | **false** | **4790** | 48 | 17 | 48 | 15 | 65535/65535 |

**Key distinction.** At the explicit low-weight kernel differences (`trace48`, `F2-union48`, and the `s=8` triples/4-sets) the decoder still recovers the planted exponent; rank drops and nullity grows, but the true min-degree pair is selected. At larger structured punctures (`s=8` e=11 random; E13 trace62/F2-union64; E16 F2-union80) the decoder returns a wrong exponent (`1690`, `4790`, `30326`, respectively), yet the ratio subgroup on the surviving samples still has full order `N=4095` or `65535` — the table values still identify the exponent mod `N`, so the failure is coefficient/min-degree selection and not table-level exponent ambiguity. The script prints the explicit `E` index lists for the recorded `s=8` e=11 example and defining trace/orbit data for the `s=16` structured exponent-change examples.

---

## 5. Cost accounting

### 5.1 General charge model (toy and paper scale kept separate)

For an instance with `n=|Ω|`, `C=2ds+1`, `r=rank M_Ω`, `h=n-r`:

| task | exact toy charge / general scaling | notes |
|---|---|---|
| build `M_I` | `|I|·C` `J`-entries; `O(nC)` `J`-ops | each entry is `R(z)z^j` or `z^{sj}` via incremental powers; no product tree needed at toy sizes |
| rank / kernel of `M_I` | dense elimination `O(|I|·C^2)` `J`-ops; full dual `H` via RREF of `M_Ω^T`: `O(C^2 n)` field ops, storage `O(nh)` | toy uses exact exp/log tables for `J`; no `F_{2^24}` field built |
| puncture test via `H` | rank of `h×|E|` submatrix: `O(h|E|^2)` `J`-ops; direct test `O((n-|E|)C^2)` is much larger | script tracks `rank_cols_calls`, `rank_cols_sets`, and `h e^2` charge |
| exhaustive puncture enumeration | `∑_{k≤K} C(n,k)·O(h k^2)` field ops | exponential; done only at `s=8` for all 1/2/3-subsets; `d_min` exact there; no asymptotic extrapolation |
| structured families | trace hyperplanes `2(q-1)` candidates (`126` at `s=8`, `510` at `s=16`); F2-orbit-closed unions `∑_{k=1}^6 C(14,k)=6475` at `s=16`; relative fibers, cosets, random trials as listed | each tested set charged one `rank_cols` (or decoder) call |
| structured decoder setup | `H` build + list of sets + exact Gaussian solvers | no fast structured matvec used here; all dense exact |
| recovery attempt | two normalized systems per attempt, each `O(|S|C^2)` `J`-ops (first + shifted second), root-order extraction repeated division `O(d·(ds)^2)` worst case | 61 decoder calls, 122 linear solves in this run |
| final verification | rank identity on sampled sets, `M_S v=0` and residual support checks, planted recovery/subgroup checks | 47 assertion/check increments; all passed |

### 5.2 Measured run counters (`c11_binary_puncture_output.txt`)

- interpolation maps built: **158 calls**, **409,186 matrix entries** assembled;
- full matrix ranks: **21 calls**, **95,899 cells**;
- parity-`H` puncture rank tests: **57,378 calls**, `∑ h e^2` charge **1,538,332,591** field-op units (dominated by the exhaustive `F2`-orbit-union sweep and the `s=8` subset loops);
- exact nullspace/RREF calls: **23 calls**, **90,097 cells**;
- decoder solves: **122 linear solves** (**257,062 cells**), **61 decoder calls**, **514,124** row-equation charges;
- final verification checks: **47**;
- measured internal runtime: **34.034 s** (pure Python 3.13.14, Windows; setup times `0.002 s` for `F_{2^{12}}`, `0.026 s` for `F_{2^{16}}`; only runtime varies).

### 5.3 Relation to paper-scale costs (no extrapolation)

At paper main parameters `d=2n`, `s=Θ(n)`, `q=s^2=Θ(n^2)`, `ds=Θ(n^2)`, `|Ω|=Θ(q)=Θ(n^2)`, `C=2ds+1=Θ(n^2)`. The paper's two trace-interpolation systems cost `O(q^3)` `J`-operations (`interpolation.tex:273-277`, `cost.tex:197-210`), already subordinate to the incidence system (`c=O(q^2)=Θ(n^4)` columns, `a=O(q^3)=Θ(n^6)` rows, row weight `p=q+5`, basic `\tilde O(n^{14})` bit time, adaptive `n^{9.6617636348+o(1)}` bit time, `\widetilde O(n^{8.486})` space). Dense toy matrix construction/elimination `O(nC^2)` here mirrors the `O(q^3)` decoding term only on `n=36,112`; the exhaustive puncture searches at `s=8` and the `F2`-orbit-closed union sweep at `s=16` are **finite diagnostics**, not a complexity claim, not a distance lower bound at paper scale, and not an algorithmic improvement. `adaptive.tex` keeps `eq:params` and optimizes the incidence system; it does not change the trace-interpolation puncture threshold or the dominant exponents.

---

## 6. Stopping rule, caveats, final verdicts, and files

### 6.1 Stopping rule and claimed budget comparison

- The C11-25 stopping rule is: *a single valid low-weight difference may defeat a claimed uniform erasure budget; stop that budget immediately upon constructing one.*
- **Constructed low-weight differences:** `s=8, x=1195` weight **3** (also weight 4 for `x=755`); `s=16, x=40000` weight **47** (inside a size-48 trace hyperplane); `s=16, x=31415` weight **48**. These are exact, verified residuals of differences in `V` (zero on the complementary rows). Therefore any uniform erasure budget `e≥3` at `s=8, x=1195` (respectively `e≥4` at `x=755`), or `e≥47/48` at the `s=16` toys, is **defeated by an explicit adversarial puncture** for that toy instance; the toy budget stops there.
- **Claimed C10-E13 theorem budget:** at the smallest main-valid row `d=2,s=64`, `e_max=2`, `e_crit=3` (separation `128>64` at `e=2`; equality `64=64` at `e=3`). No `s=64,F_{2^{24}}` finite-field matrix/counterexample was constructed here. The toy low-weight differences occur at `s=8,16` which violate `s≥32d`; they do **not** defeat `e_max=2` at `s=64`, and the stopping rule is **not** triggered against the theorem budget. The analytic threshold table (main-valid rows) is unchanged.
- At the explicit destructive low-weight sets, coefficient uniqueness/rank drops but the two-round decoder still recovers `x_*`; exponent changes occur only at larger structured/heavy punctures and even there the table-level ratio subgroup is full `N`. Thus the "first valid low-weight difference" stops **coefficient-uniqueness** budgets clearly, but **not** an exponent-recovery claim at the same weight in these toys.

### 6.2 Caveats

1. **No theorem-parameter finite-field run.** The smallest main-local instance (`d=2,s=64,q=4096,J=F_{2^{24}}`, `|Ω|≈2048`, `C=258`) and smallest shortparams instance (`d=2,s=32,q=1024,J=F_{2^{20}}`, `|Ω|≈512`, `C=129`) were **not** built as dense matrices. The analytic table is exact, but no finite-field puncture threshold at theorem parameters is measured. The `s=8` and `s=16` toys both violate `s≥32d` and `s≥8d+8`; their root-order constant `e0=12` is not in the theorem regime (`s/2=4,8`), and the two-round proof is not guaranteed there—the decoder is tested only as an exact algebraic diagnostic.
2. **Exact `d_min` scope.** `d_min=3`/`4` is exact for the `s=8` `x=1195`/`x=755` full-rank cases (exhaustive all 1/2/3-subsets and `h=3` forces all 4-subsets). For the `s=16` toys, only explicit upper bounds (`47` E13, `48` E16), exact singles/pairs, exact structured families (all trace hyperplanes, all F2-orbit-closed unions ≤48, relative fibers, cosets), and deterministic random trials are established; the exact global `d_min` of the [112,62] / [112,64] evaluation codes over `F_{2^{16}}` is **not** determined, and generic weight 41–46 codewords were not searched. `x=1234` at `s=8` has `d_min∈{4,5}` (not settled).
3. **Baseline ambiguity.** Both `s=16` planted tables have `κ_Ω>0` (`1` and `3`), and `s=8 x=1234` has `κ_Ω=1`; normalized coefficient uniqueness already fails at `E=0`. All rank-drop counts above are relative to the baseline kernel; "coefficient uniqueness fails absolutely" is already true at `E=0` in those cases and is reported as `κ_Ω`.
4. **Random versus structured.** Random sampling is deterministic seeded trials only. Random punctures saturate at `e>h` by row shortage (`49` for E16, `51` for E13); at `e=48` random subsets are `0/100` destructive while structured trace-hyperplane/s-closed and F2-orbit-closed size-48 sets are destructive. Conversely random unions of 24 `s`-pairs missed the four `s`-closed trace48 sets (`0/20`). This confirms qualitatively that random erasure experiments can miss structured destructive punctures, but the counts are finite toy counts.
5. **Table-level vs decoder-level.** Full subgroup order `N` was computed using exact `J` discrete logs for the listed surviving sets (including all exponent-change examples); table-level exponent ambiguity was not observed in any tested puncture with surviving `S` large. Smaller `S` (not the focus of the destructive low-weight tests) could have smaller subgroup order and is not exhaustively classified here.
6. **No error-correction/value-error claim.** Only row deletions/erasures are treated; corrupted values are not analyzed here (C10-E13 noted a single value error changes ranks/degrees without rejection).
7. **Preprint provenance and claim discipline.** The binary-field DLP preprint is primarily AI-generated and awaits human review; Lean checks cover only the existential polynomial-time core; sharp cost bounds and geometric/rank hand proofs (including `thm:two`, `lem:interpolate`, `prop:shortparams`, adaptive bounds) are not independently human-audited. All fields/systems here are tiny exact diagnostics. **No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim is made.**

### 6.3 Final verdicts

- **Formal criterion:** valid and exact — destructive punctures are exactly supports of nonzero codewords in the induced evaluation code `C_code=im M_Ω`; `E` destructive iff `H_E` columns dependent; `r-rank M_{Ω\E}=|E|-rank(H_E)`; `d_min≤h+1`; coefficient ambiguity and exponent ambiguity are distinct.
- **`s=8` toy:** exact threshold `d_min=4` (`x=755`) / `3` (`x=1195`); explicit weight-3 difference; structured trace hyperplanes (126/126) destructive, `s`-pairs (0/18) safe; baseline `x=1234` nullity 1. Low-weight coefficient ambiguity at `d_min` does not change recovered exponent; heavy puncture (`e=11` random) changes decoder output while table ratio subgroup remains full.
- **`s=16` C10 toy:** baseline ranks/nullities `64/65, κ=1` (E16) and `62/65, κ=3` (E13); exact singles/pairs destructive `0/112, 0/6216`; all 510 trace hyperplanes destructive; explicit weight **48** (E16) and **47** (E13) differences in size-48 `s`-closed trace hyperplanes; F2-orbit-closed destructive unions first appear at size **48** (4 for E16, 1 for E13); `s`-pairs, relative trace fibers, multiplicative cosets, codim-2 trace intersections safe; random punctures safe through `e=48/50` then saturate at row-shortage `e=49/51`. Decoder recovers `x` on destructive low-weight sets; exponent changes at trace62/F2-union64 (E13) and F2-union80 (E16), with full ratio subgroup `N`.
- **C10-E13 claimed `e_max=2` (`d=2,s=64`):** not refuted, not finite-field tested; toy thresholds cannot be extrapolated. Stopping rule triggered only for the toy budgets at the explicit low weights (3/4 and 47/48), not for the theorem budget.
- **Recommendation:** retain the exact rank-identity/code-girth formulation as the right object for any future adversarial-puncture theorem; do not generalize exhaustive small-field puncture counts into an asymptotic or theorem-parameter guarantee, and do not claim a decoder/puncture improvement from these toys.

### 6.4 File list (new only)

- `C11_BINARY_PUNCTURE_OPTION.md`
- `c11_binary_puncture_toy.py`
- `c11_binary_puncture_output.txt`

No existing workspace file was modified.
