# C12-24 — Binary-field: harmless decoder ambiguity and the ratio-preserving subspace

**Date:** 17 Dec 2026  
**Files (new only; no existing file modified):**

- `C12_HARMLESS_DECODER_AMBIGUITY_OPTION.md` (this note)
- `c12_harmless_decoder_ambiguity_toy.py`
- `c12_harmless_decoder_ambiguity_output.txt`

**Reproduction (from `workspace`):**

```text
python c12_harmless_decoder_ambiguity_toy.py > c12_harmless_decoder_ambiguity_output.txt
```

Recorded run on Python 3.13.14 (Windows, pure stdlib, no numpy): **internal runtime 1.529 s**, exit code 0. All mathematical content is deterministic (no RNG is used); only elapsed/runtime differs between runs.

**Scope and claim discipline.** This is the **C12-24 binary-field secondary-track check only**. Unlike C12-23, it **permits coefficient ambiguity**: the question is whether coefficient ambiguity of the recovered rational interpolant is harmless, not whether columns are projectively distinct or two erasures are safe. No ordinary prime-field claim, no `O(n^(1/3))`, no sub-rho, no practical-ECDLP, and no generic-curve claim is made. All finite fields/matrices are tiny exact diagnostics; the `s=8` and `s=16` fixtures **violate** the preprint theorem margins `s >= 32 d` and `s >= 8d+8`. Labels are kept explicit throughout: **(PROVEN)** exact algebraic statement, **(TOY)** measured exact tiny fixture, **(STOP)** stopping verdict. No theorem-parameter **CONJECTURE** is asserted.

**Sources read.**

- `CODEX_NEXT_IDEAS_12.md` Idea 24 (lines 293-307) and the task-board entry.
- `C11_BINARY_PUNCTURE_OPTION.md`, `c11_binary_puncture_toy.py`, `c11_binary_puncture_output.txt` (especially destructive weight-47/48 and exponent-change controls).
- `C11_COMPONENT_VERIFY_OPTION.md` (claim discipline/component-verification context only; no component theorem is used here).
- `C10_BINARY_INTERP_OPTION.md`; official v1.3 preprint `build/interpolation.tex` (`thm:two` lines 15-26, `lem:interpolate` 40-144, two interpolations 167-283), with the retained provenance caveat that the preprint is primarily AI-generated and awaits human review.

---

## 0. Bottom line and stopping verdict

1. **(PROVEN) Exact linear subspace.** For a normalized solution `p=(D,A)` (`D(0)=1`, `deg D, deg A <= ds`) of
   \[
     D(z^s)=R(z)A(z)\quad(z\in I=\Omega\setminus E),
   \]
   define the recovered rational function
   \[
     \mathcal R_p(z)=\frac{D(z^s)}{A(z)}\in J(z),\qquad A(z)\ne0.
   \]
   In the task notation `A/B`, the numerator and denominator are `A = D(z^s)` and `B = A(z)`; perturbations `dA = dD(z^s)`, `dB = dA(z)`. The perturbed normalized pair `p+v`, `v=(dD,dA)\in V` (`D(0)=0`, `dim V=2ds+1=C`), has the same recovered ratio in `J(z)` **iff**
   \[
     C_p(v)(z):=A(z)\,\Delta D(z^s)-D(z^s)\,\Delta A(z)=0\quad\text{in }J[z]
   \]
   (in characteristic two `-` equals `+`). This is exactly `B\Delta A - A\Delta B=0` in the function field `J(z)`; "wherever defined" means equality after cancelling common factors, with common zeros treated as exceptional zeros. For fixed `p`, `K_{\rm ratio}(p):=\ker\Lambda_p` is a `J`-linear subspace of `V` of dimension `C-rank(\Lambda_p)`, where `deg C_p(v) <= ds^2+ds` (`544` at `d=2,s=16`; `272` at `d=2,s=8`). If `p'` has the same ratio as `p`, then `K_{\rm ratio}(p')=K_{\rm ratio}(p)`. Equivalently, with `g=\gcd(D(z^s),A)`, `N=D(z^s)/g`, `M=A/g`, every same-ratio normalized pair is `D'(z^s)=N H`, `A'=M H` for one `H\in J[z]` satisfying `N H\in J[z^s]`, degree bounds, and `H(0)=1/N(0)`.

2. **(PROVEN) Root-order shift; `H` is not fixed by the ratio.** If `p,p'` have the same ratio, then at `xi=beta_i^{-1}` (equivalently at `beta_i^{-s}`) equality of ratio orders gives
   \[
     s(\nu_i'-\nu_i)=\mu_i'-\mu_i,\qquad \nu_i'=\nu_i+k_i,\quad \mu_i'=\mu_i+s k_i,
   \]
   where `nu_i=ord_{beta_i^{-s}}D`, `mu_i=ord_{beta_i^{-1}}A`. Thus the ratio root multiplicity `x_i=s*nu_i-mu_i` is invariant, but the split `(nu_i,mu_i)` may move by `(k_i,s k_i)` through a common factor vanishing at `beta_i^{-1}`. The first-round wrap `u_i=[s/2-nu_i]_s`, `v_i=[s/2+mu_i+1]_s`, `H=\sum (s u_i+v_i)q^i` is **not** determined by the ratio: `v_i` is invariant under `mu_i -> mu_i+s k_i` but `u_i` changes mod `s`, so `H` can shift by integer multiples of `s q^i` (with wrap). Common zeros of numerator and denominator are **exceptional zeros**: pointwise the ratio is `0/0`, the cross product is `0=0`, while the polynomial cross product still vanishes identically. This affects sample-point checks and root multiplicities at decoder roots.

3. **(TOY) Punctured kernels are NOT contained in the ratio-preserving subspace.** Exact `s=16` replays (all `|E|=48`, `d=2,s=16,|Omega|=112,C=65,N=65535`; theorem margins fail):
   - **E16 `x=31415` trace48 `(a=26,b=0)`:** explicit difference weight **48** (`degA=31,degD=28`), cross has `320` nonzero coefficients (`maxdeg 463`), so the difference is **outside** `K_ratio`. Raw kernel dim **2**: exactly **1** ratio-preserving basis direction (the baseline common-factor direction) and 1 outside. Shifted round-2 kernel dim **2**: 1 ratio-preserving, 1 outside. `K_ratio` dim=1, kernel/`K_ratio` intersection dim=1. Decoder still recovers `x=31415` (`rank1=63,nullity1=2,rank2=63,degD2=17`).
   - **E16 `x=31415` F2union48 `(1,2,9,10,11,13)`:** explicit difference weight **48** (`degA=32,degD=32`), cross `528` nonzero (`maxdeg 527`), outside. Raw kernel dim **2** (1 ratio-preserving), shifted kernel dim **1** (1 ratio-preserving). Decoder recovers `x=31415` (`rank1=63,rank2=64,degD2=17`).
   - **E13 `x=40000` trace48 `(a=26,b=0)`:** explicit difference weight **47** (`degA=28,degD=23`), cross `144` nonzero vs raw min-degree base (`152` vs canonical; `maxdeg 372/388`), outside. Raw kernel dim **5** (only 1 ratio-preserving), shifted kernel dim **2** (1 ratio-preserving, 1 outside). `K_ratio` dim=1, intersection dim=1. Decoder still recovers `x=40000` (`rank1=60,nullity1=5,rank2=63,degD2=18`).
   - **E13 `x=40000` F2union48 `(0,3,4,5,12,13)`:** explicit difference weight **48** (`degA=20,degD=29`), cross `168` nonzero vs raw min-degree base (`252` vs canonical), outside. Raw kernel dim **4** (1 ratio-preserving), shifted kernel dim **1** (1 ratio-preserving). Decoder recovers `x=40000` (`rank1=61,rank2=64,degD2=18`).
   
   Thus the new destructive weight-47/48 kernel directions are **not** ratio-preserving; in every case only the single 1D baseline common-factor direction lies in `K_ratio`. The decoder succeeds because its min-degree round-1/round-2 pair stays at lower `D` degree than the destructive directions (and ratio-preserving ambiguity raises degree).

4. **(TOY) Changed-exponent replay exposes nonlinear selection.** E13 trace62 `(a=7401,b=1)`, `|E|=62`: `rank1=50`, `nullity1=15`, raw kernel dim 15 with only **1** ratio-preserving direction (`K_ratio` dim 1, intersection dim 1), `H=60745`; selected shifted pair has `degD2=17`, `degA2=32`, shifted kernel dim 15 with **0** ratio-preserving directions (`K_ratio` dim **0**, intersection **0**). Its numerator/denominator are coprime (`gcd_deg=0`), leaving **32 uncancelled poles**; `nu2=mu2=[0,0]`, out-of-range digits (`ap=[-1,-1]`, `bp=[16,16]`), `inrange=False`, `xprime=0`, and the decoder returns `recovered=False` with recorded numerical `xrec=4790 != 40000`. The canonical shifted pair for `x'=(x+H) mod N=35210`, digits `[(8,10),(8,9)]`, has `degD=18,degA=13`; min-degree selected a spurious `degD=17` solution outside the ratio preserving family. The table ratio subgroup on the surviving 50 points still has full order `65535/65535`, so table-level exponent remains unique; failure is coefficient/min-degree selection, not table non-identifiability. Controls: E16 F2union80 (`|E|=80`) returns `xrec=30326` with `K_ratio` dim 0/0, poles 31, subgroup full; s=8 `x=755` E11 returns `xrec=1690` with `K_ratio` dim 0/0, poles 16, subgroup full; s=8 `x=1195` triple `[0,9,28]` weight 3 still recovers `1195` (shifted `K_ratio` dim 1, intersection 1).

5. **(TOY) Exceptional zeros/common factors change `H` but remained harmless in the tested fixtures.** On E16 canonical `(D_c,A_c)` (`x=31415`, `degD=20,degA=15`), the common-factor family
   \[
     D'(T)=D_c(T)(1+cT),\qquad A'(z)=A_c(z)(1+c z^s)
   \]
   has `D'(0)=1`, `degD'=21`, `degA'=31`, satisfies the normalized equations on all `Omega`, and has cross product identically zero. Its exceptional root `z_{\rm root}` satisfies `z_{\rm root}^s=c^{-1}`, where `D'(z_{\rm root}^s)=A'(z_{\rm root})=0` (gcd degree 31, reduced denominator degree **0**: no true poles, all denominator zeros cancel). Cases: `c=1` (`z_root=1` not in `Omega`) leaves `nu=[12,8],mu=[9,6],H=4034`; `c=beta_0^s=4107` (root at decoder root `beta_0^{-1}=34821=root_A[0]`, `z_root^s=37419=root_D[0]`) gives `nu=[13,8],mu=[25,6],H=4018`; `c=beta_1^s=6951` (root at `beta_1^{-1}=14426`) gives `nu=[12,9],mu=[9,22],H=65474`; `c=z_0^{-s}=47849` for `z_0=Omega[0]=197\in Omega` has pointwise `0/0` at a sample point, `H=4034` unchanged. Feeding each perturbed `H` into round 2 still recovers `x=31415` in both baseline and trace48 (`rank2` 64/63 or 63/62; `degD2` drops from 17 to 16 for decoder-root common factors). E13 canonical vs min-degree representation gives `H=60729` vs `60745`, and both recover `x=40000` in the toy. Thus ratio-preserving representations can change `H` and shifted pairs; the actual decoder's round-1 min-degree rule selects a specific representative, so the output is not a function of the ratio alone.

6. **(STOP) Stopping verdict.** The actual decoder **does depend on additional nonlinear/discrete choices** beyond the linear subspace `B\Delta A-A\Delta B=0`:
   - **(i) Min-degree selection** (column-order degree minimization) picks among affine solutions; e.g. E13 baseline picks `degD1=14` vs canonical `15`, trace62 shifted picks `degD2=17` vs canonical shifted `18`.
   - **(ii) Root-multiplicity extraction** at `beta_i^{-1}, beta_i^{-s}` with wrap mod `s`; common factors/exceptional zeros shift `(nu_i,mu_i)` by `(k,s k)` and change `H` (4034 vs 4018/65474; 60729 vs 60745).
   - **(iii) Second-round min-degree selection + in-range digit rule**; trace62 shifted `K_ratio` is 0-dimensional yet selecting a lower-degree non-ratio solution changes the exponent output (`xrec=4790`, flagged out-of-range).
   - **(iv) Final `H` powering and `x'-H mod N` subtraction**.
   
   The linear ratio-preserving subspace is strictly smaller than the punctured kernel (new weight-47/48 directions are outside it), so it cannot be a sufficient decoder-stability criterion. **Stop the pure linear-subspace characterization**; retain the proven cross-product and root-order lemmas and the exact toy observations only. No theorem-parameter or asymptotic extension is claimed.

---

## 1. Formal setup: recovered ratio, cross-product map, and root orders

### 1.1 Normalized interpolation and recovered ratio

Let `k=F_q`, `q=s^2`, `J=F_{q^d}`, `N=q^d-1`, `Omega⊂k^x`, and let `R:Omega->J^x` be the planted table `R(z)=\lambda(1+\beta z)^x`. For a puncture `E⊂Omega`, put `I=Omega\E` and
\[
V=\{(D,A)\in J[T]^2:\deg D,\deg A\le ds,\ D(0)=0\},\qquad C=2ds+1.
\]
The normalized system on `I` is `M_I x=1` with columns `A_0,\dots,A_{ds},D_1,\dots,D_{ds}`; all normalized solutions are `p_0+\ker M_I` for any normalized solution `p_0=(D_0,A_0)`. The decoder's first interpolation returns `p_1=(D_1,A_1)` by column-order pivoting (columns `A` first then `D` increasing, free variables zero), which minimizes `deg D` in the tested implementation. It reads `nu_i=ord_{beta_i^{-s}}D_1`, `mu_i=ord_{beta_i^{-1}}A_1`, computes `u_i=[s/2-nu_i]_s`, `v_i=[s/2+mu_i+1]_s`, `H=\sum (s u_i+v_i)q^i`, replaces `R` by `R_2(z)=R(z)(1+\beta z)^H` (final powering), and repeats the min-degree solve on `R_2`. The canonical planted pair for `x=\sum (s a_i+b_i)q^i` is
\[
D_{\rm can}=\prod_i g_i^{a_i+1},\qquad A_{\rm can}=\lambda^{-1}\prod_i f_i^{s-b_i},
\]
with `f_i(Y)=1+\beta_iY`, `g_i(T)=1+\beta_i^sT`, `beta_i=\beta^{q^i}`. In `d=2` it satisfies `D_{\rm can}(z^s)/A_{\rm can}(z)=\lambda\prod_i f_i^{x_i}` (with `x_i=s a_i+b_i`), a genuine polynomial rational representative after cancellation; in the theorem regime the two-round min-degree decoder is proved to recover the canonical pair.

For any normalized solution `p=(D,A)` with `A != 0`, the recovered rational function is `\mathcal R_p(z)=D(z^s)/A(z)` in `J(z)`. In the task's `A/B` notation set numerator `\mathcal A=D(z^s)`, denominator `\mathcal B=A(z)`, so perturbations `\Delta\mathcal A=\Delta D(z^s)`, `\Delta\mathcal B=\Delta A(z)`. The perturbed pair `p+v` has the same ratio iff
\[
\mathcal B\,\Delta\mathcal A-\mathcal A\,\Delta\mathcal B
 =A(z)\Delta D(z^s)-D(z^s)\Delta A(z)=0\quad\text{in }J(z).
\]
clearing the nonzero denominator gives the polynomial identity `C_p(v)=0` in `J[z]`.

### 1.2 Lemma 1 (PROVEN): linear ratio-preserving subspace

Define `\Lambda_p:V\to J[z]`, `v\mapsto A(z)\Delta D(z^s)-D(z^s)\Delta A(z)`. It is `J`-linear in `v`, and `\deg C_p(v)\le ds^2+ds`: `\deg(A\Delta D(z^s))\le ds+s\,ds=ds^2+ds`, same for `\Delta A D(z^s)`. Hence `K_{\rm ratio}(p)=\ker\Lambda_p` is a linear subspace of `V` of dimension `C-rank(\Lambda_p)`. If `p'` has the same ratio, then in `J(z)` its numerator/denominator are nonzero rational multiples `h(z)` of those of `p`, so `\Lambda_{p'}=h\Lambda_p` and `\ker\Lambda_{p'}=\ker\Lambda_p`; the subspace depends only on the ratio.

**Gcd form.** Write `\widetilde D(z)=D(z^s)`, `g=\gcd(\widetilde D,A)` (monic in `J[z]`), `N=\widetilde D/g`, `M=A/g`, so `\gcd(N,M)=1`. A pair `(D',A')` has the same ratio iff `M\widetilde D'=N A'`. By unique factorization, `N\mid\widetilde D'` and `M\mid A'`, and there is `H\in J[z]` with `\widetilde D'=N H`, `A'=M H`. Normalization requires `D'(0)=1`, i.e. `N(0)H(0)=1`; also `N H\in J[z^s]` and degree bounds `\deg_z(NH)\le ds^2` (so `\deg_T D'\le ds`) and `\deg(MH)\le ds`. This characterizes all same-ratio coefficient solutions, including exceptional common factors.

### 1.3 Lemma 2 (PROVEN): root orders and `H` non-invariance

At every nonzero `xi` where numerator or denominator has a zero, `ord_xi(\mathcal R_p)=ord_xi(D(z^s))-ord_xi(A)`. In particular at `xi=\beta_i^{-1}` (where `xi^s=\beta_i^{-s}`), `ord_xi(D(z^s))=s\,\nu_i` and `ord_xi(A)=\mu_i`, so the ratio equality forces
\[
s(\nu_i'-\nu_i)=\mu_i'-\mu_i.
\]
Thus `x_i=s\nu_i-\mu_i` is invariant, but `(\nu_i,\mu_i)` may shift by `(k_i,s k_i)`. The decoder's first-round digit `H` uses `u_i=[s/2-\nu_i]_s` and `v_i=[s/2+\mu_i+1]_s`. A shift `\mu_i\mapsto\mu_i+s k_i` leaves `v_i` unchanged, while `\nu_i\mapsto\nu_i+k_i` changes `u_i` by `-k_i\bmod s`; hence `H` changes by an integer multiple of `s q^i` (with base-`q` wrap, e.g. `4034\to4018` and `4034\to65474` in the E16 tests). Common zeros of numerator and denominator are **exceptional zeros**: at such a point `0/0` is not a function value, though the polynomial cross product vanishes and the rational function has a removable value after cancellation. This is the precise sense in which "wherever defined" matters.

---

## 2. Exact toy fixtures and baseline ambiguity

The script reproduces the C11 trace fixtures exactly:

- **`s=8` toy:** `J=F_{2^{12}}` (`0x1053`), `k=F_{64}`, `d=2`, `q=64`, `|Omega|=36`, `ds=16`, `C=33`, `N=4095`; `beta=2`, `root_D=[3780,2186]`, `root_A=[2089,2760]`, `e0=12`.
- **`s=16` toy:** `J=F_{2^{16}}` (`0x1100B`), `k=F_{256}`, `d=2`, `q=256`, `|Omega|=112`, `ds=32`, `C=65`, `N=65535`; `beta=2`, `root_D=[37419,16029]`, `root_A=[34821,14426]`, `e0=12`.

Both violate `s>=32d` and `s>=8d+8`; all results below are exact `TOY` diagnostics.

| planted | baseline `rank` | `kappa` | baseline `D_1,A_1` deg | baseline `H` | baseline raw kernel dim / ratio-pres | kernel/`K_ratio` inter | decoder |
|---|---:|---:|---|---:|---|---:|---|
| E16 `x=31415, lambda=exp[4321]`, digits `[(11,7),(7,10)]` | 64/65 | 1 | `(20,15)` = canonical | 4034 | 1 / 1 | 1 | `x=31415` |
| E13 `x=40000, lambda=exp[1234]`, digits `[(4,0),(9,12)]` | 62/65 | 3 | `(14,4)` (canonical `(15,20)`) | 60745 | 3 / 1 | 1 | `x=40000` |

**E16 baseline:** the unique kernel vector is ratio-preserving (`(degD,degA)=(21,31)`, cross 0), `K_ratio` dim=1, intersection=1; both `D_1,A_1` equal the canonical pair exactly; decoder recovers `x=31415`. The baseline coefficient ambiguity is entirely harmless ratio-preserving common-factor ambiguity (raising `deg D` from 20 to 21, `deg A` from 15 to 31).

**E13 baseline:** `K_ratio` dim=1, intersection=1; of the 3 raw kernel directions only one is ratio-preserving `(degD,degA)=(15,20)` (the difference between canonical and the min-degree raw pair), while `(30,5)` and `(31,21)` are outside (`cross nnz=32`, `maxdeg 484/500`). Canonical and min-degree `H` differ (`60729` vs `60745`), but both round-2 runs recover `x=40000`. Thus baseline intrinsic coefficient ambiguity splits into one ratio-preserving representation direction plus two non-ratio directions; the decoder's min-degree choice selects the `(14,4)` representative and succeeds.

In every successfully decoded raw/shifted base pair of these `s=16` tests, `\gcd(D(z^s),A)` has degree equal to `deg A` and the reduced denominator has degree 0 (`gcd_deg` 15/13 for E16, 4/13 for E13): the recovered ratio is a polynomial after cancellation, with no true poles.

---

## 3. Destructive weight-47/48 replays

Output Section 2 replays all four structured destructive examples from C11. In each row, `raw basis` and `shifted basis` count `(kernel dim, ratio-preserving count)`; the explicit weight-47/48 difference cross column reports whether it lies in `K_ratio`.

| fixture / puncture | explicit diff | raw kernel dim / ratio-pres | shifted kernel dim / ratio-pres | `K_ratio` dim raw/shifted | intersection dim raw/shifted | poles shifted (`gcd, reduced den`) | decoder |
|---|---|---|---:|---:|---:|---:|---|
| E16 `trace48 (a=26,b=0)` `x=31415` | weight **48**, `degA=31,degD=28`, cross `nnz=320,maxdeg=463` (outside) | 2 / 1 | 2 / 1 | 1 / 1 | 1 / 1 | 13, 0 | `x=31415`, `rank1=63,nullity1=2,rank2=63,degD2=17` |
| E16 `F2union48 (1,2,9,10,11,13)` | weight **48**, `degA=32,degD=32`, cross `nnz=528,maxdeg=527` (outside) | 2 / 1 | 1 / 1 | 1 / 1 | 1 / 1 | 13, 0 | `x=31415`, `rank1=63,nullity1=2,rank2=64,degD2=17` |
| E13 `trace48 (a=26,b=0)` `x=40000` | weight **47**, `degA=28,degD=23`, cross `nnz=144` vs raw (`152` vs canonical), outside | 5 / 1 | 2 / 1 | 1 / 1 | 1 / 1 | 13, 0 | `x=40000`, `rank1=60,nullity1=5,rank2=63,degD2=18` |
| E13 `F2union48 (0,3,4,5,12,13)` | weight **48**, `degA=20,degD=29`, cross `nnz=168` vs raw (`252` vs canonical), outside | 4 / 1 | 1 / 1 | 1 / 1 | 1 / 1 | 13, 0 | `x=40000`, `rank1=61,nullity1=4,rank2=64,degD2=18` |

Key observations (TOY):

- The explicit minimum-weight differences (weight 47 at E13 trace48, weights 48 at the other three) are **not** in `K_ratio`; their cross products are nonzero polynomials of degrees 372-527.
- The raw punctured kernels have dimensions 2, 2, 5, 4 respectively, but **only one basis direction** in each lies in `K_ratio`; that direction is the baseline ratio-preserving common-factor perturbation. The new kernel dimensions (weight-47/48 directions) all lie outside `K_ratio`.
- Shifted round-2 kernels also have exactly one ratio-preserving direction (common-factor perturbation), with all new directions outside. In E16 F2union48 and E13 F2union48 the shifted kernel is 1-dimensional and purely ratio-preserving.
- The selected min-degree round-2 pairs remain `degD2=17/18`, smaller than the ratio-preserving common-factor direction (`degD 18/19` for E16/E13) and much smaller than the destructive directions (`degD 25/26` or higher). Hence min-degree selection ignores the destructive outside-subspace directions and the decoder recovers the planted exponent in all four cases.

---

## 4. Changed-exponent replay and controls

**E13 trace62 `(a=7401,b=1)`, `|E|=62` (output Section 3).** Raw round 1: `rank1=50, nullity1=15, degD1=14, degA1=4`, kernel dim 15 with exactly 1 ratio-preserving direction (`(degD,degA)=(15,20)`), `H=60745`, `K_ratio` dim 1, intersection 1, poles 0 (`gcd_deg=4`, reduced denominator 0). Shifted round 2: `rank2=50, nullity2=15, degD2=17, degA2=32`, kernel dim 15 with **0** ratio-preserving directions, `K_ratio` dim **0**, intersection **0**, `gcd_deg=0`, **reduced denominator degree 32 (32 uncancelled poles)**. Root multiplicities are `nu2=mu2=[0,0]`, so `ap=[-1,-1]`, `bp=[16,16]`, `inrange=False`, `xprime=0`; the decoder records `recovered=False` and numerical `xrec=4790` (`(0-60745) mod 65535`). The canonical shifted exponent is `x'=(x+H) mod N=35210` with digits `[(8,10),(8,9)]`, canonical shifted pair `degD=18,degA=13`. The min-degree solve selected a spurious `degD=17` solution with denominator not dividing numerator (15D shifted kernel all outside `K_ratio`; no same-ratio perturbation in `V`). Table ratio subgroup order on the 50 surviving points is still full `65535/65535`, so table values still identify `x mod N`; failure is coefficient/min-degree selection.

**Additional controls (TOY):**

| case | `|E|` | `rank1, nullity1` | raw `K_ratio` dim / inter | shifted `D2,A2` deg | shifted `K_ratio` dim / inter | poles | decoder |
|---|---:|---|---:|---|---:|---:|---|
| E16 F2union80 | 80 | 32, 33 | 0 / 0 | 0, 31 | 0 / 0 | 31 | `recovered=False`, `xrec=30326`, subgroup `65535/65535` |
| s=8 `x=755` E11 `[11,6,28,19,9,2,17,25,22,20,1]` | 11 | 25, 8 | 0 / 0 | 8, 16 | 0 / 0 | 16 | `recovered=False`, `xrec=1690`, subgroup `4095/4095` |
| s=8 `x=1195` triple `[0,9,28]` | 3 | 32, 1 | 0 / 0 | 8, 5 | 1 / 1 | — | weight 3, `recovered=True`, `xrec=1195` |

Both changed-exponent controls have `K_ratio` dimension 0 in raw and shifted bases, so none of their kernel directions is ratio-preserving; their failures are non-ratio, out-of-range/min-degree failures, not ratio-preserving ambiguity. The safe `s=8` triple has a ratio-preserving shifted direction but still recovers the planted exponent.

---

## 5. Exceptional zeros, normalization, common factors, and `H` tests

### 5.1 Explicit common-factor family (TOY, E16 canonical)

Let `h_c(T)=1+cT` with `c\in J`, so `h_c(0)=1` and `h_c(z^s)=1+c z^s=(1+c^{1/s}z)^s` because `J` is perfect and `s=16` is a power of two. Define
\[
D'(T)=D_c(T)h_c(T),\qquad A'(z)=A_c(z)h_c(z^s).
\]
Then `D'(0)=1` (normalization preserved), `degD'=21\le32`, `degA'=31\le32`, and `D'(z^s)/A'(z)=D_c(z^s)/A_c(z)` after cancellation of `h_c(z^s)`. The normalized system on all `Omega` is satisfied (`solution_on_Omega=True`, checked directly against `M_Omega x'=1`), and `C_{p_c}(v)=0` identically. The exceptional root `z_root` satisfies `z_root^s=c^{-1}`; at it both `D'(z_root^s)=0` and `A'(z_root)=0` (gcd degree 31, reduced denominator degree 0, no true poles).

| `c` choice | `z_root` | `z_root` in `k`/`Omega`? | `nu` | `mu` | `H` | round-2 with this `H` (baseline / trace48) |
|---:|---|---|---|---:|---:|---|
| `1` (generic) | `1` | yes / no | `[12,8]` | `[9,6]` | 4034 | recovers `31415` (`rank2=64/63`, `degD2=17`) |
| `beta_0^s=4107` (decoder root `beta_0^{-1}`) | `34821` | no / no | `[13,8]` | `[25,6]` | **4018** | recovers `31415` (`rank2=63/62`, `degD2=16`) |
| `beta_1^s=6951` (decoder root `beta_1^{-1}`) | `14426` | no / no | `[12,9]` | `[9,22]` | **65474** | recovers `31415` (`rank2=63/62`, `degD2=16`) |
| `z_0^{-s}=47849` (`z_0=Omega[0]=197`) | `197` | yes / **yes** | `[12,8]` | `[9,6]` | 4034 | recovers `31415` (`rank2=64/63`, `degD2=17`) |

At `z_root=197 in Omega`, the normalized interpolation equation still holds (`0=0` in the unnormalized form; normalized RHS gives 1), but the rational value `R(z_0)` is not visible from the `0/0` pointwise ratio; the cross product is identically zero, and `H`/decoder output are unchanged because the exceptional zero is not at a decoder extraction root. At `z_root=beta_i^{-1}` the common factor shifts `(nu_i,mu_i)` by `(1,16)` and changes `H` (`4034 -> 4018` or `65474`), yet the toy round-2 decoder still recovers `x=31415` for both shifted roots and both baseline/trace48 sets. These confirm that the decoder's extraction pipeline uses root multiplicities and wrap `mod s`, not merely pointwise ratio values, and that `H` depends on the chosen representation; they do not yield a theorem-parameter guarantee.

### 5.2 Representation dependence, normalization, poles

- **Normalization:** all `D` pairs satisfy `D(0)=1` (`normalization_checks=37`, assertions passed); the perturbed family explicitly preserves `D'(0)=1` because `h_c(0)=1`. Without `h_c(0)=1` the pair would fail normalization and the ratio representation would be scaled differently; the decoder fixes scaling via `D(0)=1`. We did not encounter a normalized solution with `A=0` in any tested fixture; `A=0` would make `\mathcal R_p` undefined and is outside Lemma 1's hypothesis.
- **Poles:** for canonical/min-degree successful pairs, `\gcd(D(z^s),A)` has degree equal to `deg A` and the reduced denominator has degree 0 (ratio is polynomial after cancellation). For the failing trace62 shifted pair, `\gcd` is constant and the reduced denominator has degree 32 (32 true poles); for E16 F2union80 and s=8 E11 failed pairs the pole counts are 31 and 16. Thus successful decoder pairs cancel all denominator factors at exceptional zeros; failure is associated with uncancelled poles/root multiplicities zero.
- **E13 canonical vs min-degree representation:** both have the same recovered ratio (cross of their difference is identically zero, kernel direction `(degD,degA)=(15,20)`), `H=60729` vs `60745`, and both recover `x=40000` in the toy. The actual decoder's deterministic round-1 min-degree solve returns `60745`; the ratio condition alone cannot choose between them.

---

## 6. Cost accounting

All counters below are exact measurements from `c12_harmless_decoder_ambiguity_output.txt` (toy diagnostics; no asymptotic extrapolation). Paper-scale formulas are shown separately to charge the same objects on the actual trace-interpolation system; no theorem-parameter finite-field run was made.

### 6.1 Measured run counters

| object | measured charge |
|---|---|
| **kernel bases / linear systems** | normalized-system builds **40**, entries **185,245**; kernel RREF calls **30**, cells **124,925**; kernel basis vectors **144**; decoder linear solves **31**, cells **144,488**, row equations **144,488**; decoder calls **11** |
| **cross-products** | cross maps built **22**, matrix cells **656,790**, nonzero entries **13,811**; cross rank calls **22**, cells **656,790**; intersection rank calls **22**, cells **748,238**; vector cross evaluations **157**; polynomial multiplications **493**, nonzero coefficient products **42,949** |
| **poles / gcd** | polynomial gcd calls **26**, Euclid steps **92**, input degree sum **6,350**; division calls **118**, division steps **3,633** |
| **normalization** | **37** explicit `D(0)=1` assertions, all passed |
| **final powering** | second-round rows powered **1,548**, H bit-length total **21,398**, modeled generic J-multiplications **32,097**; root-order calls **148**, synthetic divisions **1,089** |
| **table subgroup checks** | **3** checks, **107** field elements, **104** gcds (toy exact log-table diagnostic only) |
| **explicit differences** | independence rank calls **4**, minimum-weight scans **49** |
| **field ops recorded** | multiplications **478,175**, inversions **630**, `pow` lookups **78,205** (toy exp/log table; not generic exponentiation) |
| **verification checks** | **151** assertions passed |

### 6.2 General charge formulas (no extrapolated claim)

For a toy/theorem instance with `|I|` surviving rows, `C=2ds+1`, `V` dimension `C`:

- **Kernel bases.** Building `M_I` costs `|I|C` `J`-entries; dense RREF/nullspace costs `O(|I| C^2)` `J`-ops and stores `O(C\cdot nullity)` `J` entries per basis (plus `O(|I|C)` matrix). Here measured builds/entries/RREF cells are in the table.
- **Cross-products.** The map `\Lambda_p` has `(ds^2+ds+1)\times C` entries (`545\times65` at `d=2,s=16`); building/rank costs `O((ds^2+ds)C^2)` `J`-ops per base pair. A single vector evaluation `A(z)\Delta D(z^s)-D(z^s)\Delta A(z)` multiplies degree `ds` by degree `ds^2`, charging `O(ds\cdot ds^2)=O(d s^3)` `J`-ops; checking `b` kernel basis vectors costs the product. Intersection with `\ker M_I` adds the rows of `M_I` to the true `\Lambda_p` matrix and one rank, measured separately.
- **Poles / gcd.** Euclidean gcd of `\deg D(z^s)\le ds^2` and `\deg A\le ds` costs `O(ds^2\cdot ds)=O(d^2 s^3)` `J`-ops worst case, plus one exact division to get the reduced denominator; counted as gcd calls/Euclid steps/division steps and reduced denominator degrees (0 for successful pairs, 32/31/16 for failing pairs).
- **Normalization.** `D(0)=1` check is `O(1)`; affine system RHS normalization is already part of `M_I x=1`. Common-factor construction `h_c(0)=1` and `H(0)=1/N(0)` are `O(1)` coefficient checks; counted separately (37 checks).
- **Final powering.** The second-round shift `R_2(z)=R(z)(1+\beta z)^H` for `|I|` surviving rows uses `|I|` exponentiations with `0\le H<N=q^d-1`; generic binary exponentiation charges `\approx 1.5\log_2 N` `J`-multiplications per row (`O(|I|\log N)`), while the toy `GF(2^m)` uses `O(1)` exp/log lookups (`final_power_rows=1,548`, `bits=21,398`, modeled `J`-muls `32,097`). Root multiplicity extraction uses repeated polynomial division `O(d(ds)^2)` worst case (148 calls, 1,089 synthetic divisions); final `x'=\sum(s a_i+b_i)q^i` and `(x'-H)\bmod N` cost `O(d)`. Table-level subgroup order checks use the toy log table only as a diagnostic and are not an algorithm cost; no hidden preprocessing or log labels are assumed for the decoder itself.
- **Relationship to C11/paper scale.** These are costs of the linear ratio test and decoder replay on `n=36,112`; the cross-map rank `O((ds^2+ds)C^2)` and gcd are diagnostic analysis costs, not an algorithmic improvement. In the preprint, the two trace interpolations cost `O(q^3)` `J`-ops (`interpolation.tex:273-277`), subordinate to the incidence system; nothing here changes that or supplies a practical/theorem-parameter speedup.

---

## 7. Caveats, stopping rule, and final verdicts

### 7.1 Stopping rule applied

The C12-24 instruction says: *stop if the actual decoder depends on additional nonlinear choices.* The answer is **yes** in the exact decoder tested:

1. **Min-degree selection is a nonlinear/discrete degree comparison** among affine solutions. E13 baseline raw min-degree selects `degD1=14` vs canonical `15` and shifts `H` (`60745` vs `60729`); E13 trace62 shifted selects `degD2=17` vs canonical shifted `18` and returns `xrec=4790` (out-of-range, `recovered=False`) even though the table ratio subgroup is full `N`. A linear ratio criterion alone cannot encode which representative is selected.
2. **Root-multiplicity extraction with wrap mod `s` is representation-dependent.** Ratio-preserving common factors shift `(\nu_i,\mu_i)` by `(k_i,s k_i)`, preserving `x_i=s\nu_i-\mu_i` but changing `u_i` mod `s` and thus `H` (`4034 -> 4018` or `65474` in E16). Exceptional zeros at sample points make pointwise ratio verification `0/0` even though the polynomial cross product is zero.
3. **Second-round min-degree selection and in-range digit acceptance** are additional nonlinear filters; the failing `s=16` trace62 shifted `K_ratio` is 0-dimensional (no same-ratio perturbation exists in `V`), yet the decoder selects a different-ratio coefficient pair with lower `D` degree and 32 uncancelled poles.
4. **Final powering/subtraction** `R_2=R(1+\beta z)^H`, `x=(x'-H)\bmod N` depends on the selected `H` and on `inrange`/multiplicity values; it is not determined by the recovered rational function alone.

Therefore **STOP** the proposal to characterize harmless decoder ambiguity by the linear subspace `B\Delta A-A\Delta B=0` alone. The linear subspace is necessary for same-ratio perturbation but not sufficient for the punctured kernel (new weight-47/48 directions lie outside it) and does not determine the actual decoder output. What survives is the exact cross-product lemma, the root-order shift lemma, the gcd characterization, and the exact `TOY` table of destructive/changed-exponent replays.

### 7.2 Caveats

1. **Toy parameters only.** `s=8` and `s=16` violate the preprint margins (`s>=32d`, `s>=8d+8`); no dense theorem-parameter matrix (`d=2,s=64,J=F_{2^{24}}` or larger) was built. All numeric claims are exact finite-field diagnostics on `n=36,112`, not theorem-parameter confirmations or counterexamples to the paper's theorem.
2. **One interpretation of recovered ratio.** We take `\mathcal R_p=D(z^s)/A(z)` in `J(z)`, the natural rational function interpolated by a coefficient solution (the prompt's `A/B` corresponds to numerator `D(z^s)`, denominator `A(z)`); the sign/ratio convention does not change `B\Delta A-A\Delta B=0` or `K_ratio`. Other possible ratio notions (e.g. ratios of table values in the DLP reduction) are not used here; the same linear cross-product criterion applies to any numerator/denominator pair.
3. **Baseline ambiguity is real.** E13 has `kappa=3` (one ratio-preserving + two non-ratio directions), E16 has `kappa=1` (ratio-preserving). The toy decoder recovers the planted exponent despite this baseline ambiguity at `E=0` and at the destructive weight-47/48 punctures; this does not prove decoder stability at theorem parameters.
4. **Exceptional `A=0` and tie-breaking.** All encountered normalized solutions have `A != 0`; `A=0` is outside Lemma 1 and would need separate handling. Among min-degree solutions, the tested implementation has a deterministic column-order tie-break; different tie-breaking or free-variable conventions could select different representatives of the same ratio and hence different `H` (demonstrated by the common-factor family), further supporting the stop verdict.
5. **No error-correction, prime-field, or practical claim.** Only erasures (row deletions) are modeled here; no corrupted values, ordinary prime-field ECDLP, `O(n^(1/3))`, sub-rho, practical ECDLP, or generic-curve claim follows. The binary preprint provenance caveat (primarily AI-generated, awaits human review; only existential polynomial-time core Lean-checked) is retained.

### 7.3 Final verdicts

- **PROVEN:** ratio preservation is exactly `C_p(v)=A(z)\Delta D(z^s)-D(z^s)\Delta A(z)=0` in `J[z]`, a linear subspace `K_ratio(p)=\ker\Lambda_p` of dimension `C-rank\Lambda_p`, degree bound `ds^2+ds`, depending only on the ratio; same ratio implies `s\Delta\nu_i=\Delta\mu_i` and invariant `x_i=s\nu_i-\mu_i`, while `(\nu_i,\mu_i)` may shift by `(k_i,s k_i)` and `H` is not fixed. Common factors create exceptional zeros where pointwise ratio is `0/0`.
- **TOY:** all destructive weight-47/48 explicit differences (E13 trace48 weight 47; E16 trace48, E16 F2union48, E13 F2union48 weight 48) lie **outside** `K_ratio`; raw punctured kernels have one ratio-preserving baseline direction plus new outside directions; shifted kernels likewise. The min-degree decoder still recovers `x` in all four weight-47/48 cases (`31415/40000`). Changed-exponent E13 trace62 (`xrec=4790`, `recovered=False`), E16 F2union80 (`30326`), and s=8 E11 (`1690`) all have `K_ratio` dim 0 in relevant bases and full table subgroup `N`; failure is min-degree/out-of-range coefficient selection, not table exponent ambiguity. Common-factor perturbations with decoder-root or sample exceptional zeros preserve the ratio/polynomial cross identity, change `H` (`4018/65474` vs `4034`) or leave it, and still recover `x=31415` in baseline/trace48 toy tests; E13 canonical-vs-min-degree `H` (`60729/60745`) both recover `40000`.
- **STOP:** the actual decoder depends on additional nonlinear choices (min-degree selection, root multiplicity/wrap, in-range check, final `H` powering/subtraction); the pure linear ratio-preserving subspace is strictly smaller than the punctured kernel and does not determine decoder output. Stop the pure linear characterization; retain only the proven lemmas and exact toy diagnostics. No theorem-parameter extension or practical/ECDLP claim.

### 7.4 File list (new only)

- `C12_HARMLESS_DECODER_AMBIGUITY_OPTION.md`
- `c12_harmless_decoder_ambiguity_toy.py`
- `c12_harmless_decoder_ambiguity_output.txt`

No existing workspace file was modified.
