# Normalization and local geometric genus of the reduced-arity image divisor

**Files:** `EXTFIELD_IMAGE_NORMALIZATION_OPTION.md` (this note),
`extfield_norm_toy.py`, `extfield_norm_output.txt` (runtime 0.00 s, deterministic).
**No existing repository files were modified.** This is a family-specific
extension-field follow-up to `EXTFIELD_IMAGE_HYPERSURFACE_OPTION.md` and
`EXTFIELD_IMAGE_HYPERSURFACE_AUDIT.md`: `E/F_{q^d}`, proper subfield `F_q`,
generic `A,B` outside proper subfields, prime order `n≈q^d`, factor base
`x∈F_q`. **No generic prime-field ECDLP claim and no practical `O(n^{1/3})`
claim.**

---

## 1. Verdict

1. **The audit is right and can be made exact at d=3,m=2.** `Sym^2(C)` is
   not the normalization of `D`. The normalization is the finite
   normalization `D^ν -> D`, and `Sym^2(C) -> D^ν` is birational and contracts
   only the anti-diagonal `Δ_-={P+(-P)}` to one normal surface singularity
   `O`. This contraction has **local geometric genus `p_g=6`** (proved below).
   Consequently
   `χ(O_{D^ν}) = χ(O_{Sym^2(C)}) + p_g = 66 + 6 = 72`,
   and the true normalization Euler difference is
   `χ(O_D)-χ(O_{D^ν}) = 4096-72 = 4024`, not `4030`.
   The old difference splits as **`4030 = 4024 + 6`**: `4024` is the
   non-normal double-locus/conductor contribution and `6` is the contraction's
   local geometric genus.
2. **Degree/class of D are unchanged.** `[D]=16Θ` at d=3 (and `512Θ` at d=4);
   `H_x` still has multidegree `(8,8,8)`, total degree `15`, 484 terms at d=3
   and `δ=256` per coordinate at d=4. `D^ν` is not a divisor in `A`, so it has
   no divisor class in `A`; it is the normal birational model obtained from
   `Sym^2(C)` by contracting `Δ_-`.
3. **No simpler equation and no cheaper rational-split test.** The
   normalization is not a lower-degree hypersurface parameterization: `C` has
   genus `13` (`37` at d=4), so `Sym^2(C)` is not rational and has no simple
   equation; the symmetrized conics `F_i(e;X_i)=0` already describe the small
   x-incidence model. Recovering an effective degree-2 divisor on `C` from a
   target `R∈D(F_q)` is still equivalent to solving the symmetrized system
   (or the resultant `H_x`), and deciding whether it splits into two
   `F_q`-points of `C` is still a degree-2 polynomial split plus square-in-`K`
   check. Generic accepted targets still have the `~1/2` split probability;
   the exact q=5 `12/59` non-split geometric points are unaffected.
4. **The negative conclusion survives unchanged** (and is strengthened).
   The normalization correction is only `+6` at d=3, versus the `4024`
   non-normal contribution; it gives no rejection, solving, or exponent gain.
5. **d=4,m=3 bounded analysis (partly conditional).** The positive-dimensional
   fibers are the curves `Δ_-(T)={P,-P,T}≅C/(±)` of genus `17` over every
   `T∈C`; an exceptional surface `E≅Δ_-×C` is contracted to `C⊂A`. The
   generic transverse singularity is again the surface contraction of `Δ_-`
   (`Δ_-^2=1-g=-36`, local `p_g=17`), so `R^1 f_*O` has generic rank `17`
   along `C` (genus `37`). If this sheaf is locally trivial/degree 0, its
   Euler contribution is `17(1-37)=-612`, giving conditional
   `χ(O_{D^ν})=-7140-612=-7752` and normalization difference
   `-68,719,468,984` instead of `-68,719,469,596`. The global twist and
   special-fiber torsion are **not computed**, so exact d=4 `χ(O_{D^ν})` is
   stated as conditional/open.

---

## 2. d=3,m=2: true normalization and local geometric genus (proved)

### 2.1 Exceptional curve `Δ_-`

Let `ι:C→C` be the global elliptic negation `P↦-P` (flipping all `y_i` signs).
On the affine model, a fixed point would require `y_0=...=y_{d-1}=0`, impossible
because the cubics `f_i` are pairwise coprime. At infinity there are `2^{d-1}`
branches; global sign flip lies in the common inertia group, so all `2^{d-1}`
infinity branches are fixed points of `ι`. Thus `ι` has
`r=2^{d-1}` geometric fixed points (`4` for d=3).

The anti-diagonal in `Sym^2(C)` is `Δ_-={ {P,ι(P)} }`, and
`C -> Δ_-` is the quotient map of degree 2 by `ι`. Riemann–Hurwitz:

```
2g-2 = 2(2g(Δ_-)-2) + r
g(Δ_-) = (g+1-2^{d-2})/2 = (2g+2-r)/4.
```

For d=3, `g=13`, `r=4`: **`g(Δ_-)=6`**; for d=4, `g=37,r=8`:
`g(Δ_-)=17`; for d=6: `113`.

The self-intersection of `Δ_-` in `Sym^2(C)` is computed via the quotient
`q:C×C→Sym^2(C)`. Since `q^*Δ_- = Γ_ι` (graph of `ι`, unramified over generic
points) and `q_*Γ_ι=2Δ_-`, with `Γ_ι^2=2-2g` (graph of an automorphism has the
diagonal's normal bundle `T_C` up to automorphism),

```
(q^*Δ_-)^2 = 2 Δ_-^2  =>  2-2g = 2Δ_-^2  =>  Δ_-^2 = 1-g.
```

For d=3, **`Δ_-^2=-12`**. Adjunction is a consistency check:
`q^*K_{Sym^2 C}=p_1^*K_C+p_2^*K_C-Δ_diag`, so
`K_{Sym^2 C}·Δ_- = (4g-4-r)/2 = 22`, and
`2g(Δ_-)-2=10=Δ_-^2+K·Δ_-=-12+22`.

### 2.2 Only `Δ_-` is contracted; `D^ν` is the contraction

The map `Φ:Sym^2(C)→A` is birational onto `D` (previous degree-1 argument).
If a fiber over `R∈A` contains a curve with generic point `{P,Q}`, then
`Q=R-P` and `Q∈C` for a 1-parameter family of `P∈C`; hence `R-C=C`, i.e.
translation by `R` stabilizes `C`. Since `C` generates `A` (the `d` forms
`dx/y_i` are independent) and is not a translate of itself for generic `E`,
its translation stabilizer is trivial; hence only `R=O` has a positive-dimensional
fiber, namely `Δ_-={P,-P}`. Therefore `Sym^2(C)→D` factors through the
contraction of `Δ_-` and is an isomorphism away from `Δ_-`. The contraction
exists as a normal projective surface `D^ν` because `Δ_-^2=-12<0` (Grauert/Artin;
equiv. the Stein factor of `Sym^2(C)→D`). The normalization morphism
`D^ν→D` is finite; `Sym^2(C)→D^ν` is birational with only exceptional curve
`Δ_-`, and `D^ν` is smooth away from the image point `O`.

### 2.3 Local geometric genus `p_g=6`

Let `f:Sym^2(C)→D^ν` be the contraction and `E=Δ_-`. Since `f_*O=O_{D^ν}`
and `R^i f_*O=0` for `i≥2`, Leray gives

```
χ(O_{Sym^2 C}) = χ(O_{D^ν}) - dim(R^1 f_*O)_O,
χ(O_{D^ν}) = 66 + p_g.
```

Compute `p_g` via formal functions. For `I=O(-E)`, the filtration of
`O_{nE}=O/I^n` has graded pieces
`I^j/I^{j+1} ≅ O_E(-jE)` of degree `-j E^2 = j(g-1)`. For d=3, `g-1=12` and
`2g(E)-2=10`; for all `j≥1`, `deg=j·12>10`, so `H^1(O_E(-jE))=0` (and
`H^2=0` for curves). Inductively `H^1(O_{nE}) ≅ H^1(O_E)` has dimension
`g(E)=6` for every `n≥1`. Hence the formal completion of `(R^1 f_*O)_O` has
dimension 6:

```
p_g = h^1(O_{Δ_-}) = g(Δ_-) = 6   (d=3).
```

This is the genus of a smooth negative-self-intersection exceptional curve;
the singularity is non-rational. (The same argument gives `p_g=17` for the
d=4 transverse contraction, since `2g(Δ_-)-2=32<36=g-1`.)

### 2.4 Euler characteristic correction

```
χ(O_{D^ν}) = 66 + 6 = 72,
χ(O_D) - χ(O_{D^ν}) = 4096 - 72 = 4024,
χ(O_D) - χ(O_{Sym^2 C}) = 4030 = 4024 + 6.
```

So the true normalization difference is `4024`, decomposed into the
non-normal double-locus/conductor contribution `4024` and the local
geometric genus `6` of the contraction singularity. (The quotient
`ν_*O_{D^ν}/O_D` is supported on the double locus; the `4024` is its Euler
characteristic, not a claim that all non-normality is at `O`.)

---

## 3. Equation and rational-split comparison

- **No lower-degree intrinsic equation.** The hypersurface `D` is the pullback
  of `H_x` under `x:A→(P^1)^d`; its class `[D]=2δΘ` and `H_x` multidegree
  `δ=2^{d(d-2)}` are unchanged by normalization (`d=3: 16Θ, (8,8,8), 484 terms;
  d=4: 512Θ, δ=256`). `D^ν` is not naturally a hypersurface in `A` (it has no
  divisor class in `A`). It is a normal birational model of `D` with function
  field `F_q(Sym^2 C)`. Since `C` has genus `13` and `Sym^2 C` is a surface of
  general type (not rational), there is no rational parameterization or small
  explicit equation replacing `H_x`. The small symmetrized system
  `F_i(e;X_i)=0` already expresses the same x-incidence `V`; eliminating to
  `H_x` is the same resultant operation whether or not one first contracts
  `Δ_-`. Normalization therefore does not beat symmetrized Semaev.
- **The rational-split test is unchanged.** For generic `R∈D(F_q)` outside the
  non-normal locus, the unique preimage in `Sym^2(C)` is an `F_q`-rational
  effective degree-2 divisor on `C`. Its image under `x:C→P^1` is
  `(z-x_1)(z-x_2)=z^2-e_1z+e_2` with `e_1,e_2∈F_q`; it is a rational split
  factor-base pair iff the quadratic splits over `F_q` into `x_1,x_2∈F_q`
  and both `f(x_j)` are squares in `K` (giving two points in `C(F_q)`).
  Otherwise it is a conjugate degree-2 point of `C`, contributing no rational
  split preimage. On special singular/double points the normalization fiber
  can have several branches exchanged by Frobenius, explaining the four
  extra non-`rat_e` geometric points at q=5,d=3; this is empirical/consistent
  with the normalization picture, not an additional rejection test.
- **Recovering the witness is not easier.** `H_x=0` still gives no `e`-witness;
  solving the three conics/symmetrized Semaev system remains the work. Split
  filtering after acceptance is a degree-2 test, not a cheaper geometric test,
  and the `~1/2` non-split rate among accepted targets is unchanged. Hence the
  negative cost verdict and all scope boundaries of the original note survive.

---

## 4. d=4,m=3: bounded structural analysis (conditional exact Euler)

For d=4,m=3, `g=37`, `r=8`, `g(Δ_-)=17`, `Δ_-^2=1-g=-36`,
`K·Δ_-=68`, and local `p_g=h^1(O_{Δ_-})=17`.

`Sym^3(C)` is a smooth 3-fold with `χ(O)=-binom(36,3)=-7140`; it maps
birationally onto `D` (`[D]=512Θ`) and is not the normalization: for every
`T∈C`, the curve

```
Δ_-(T) = { P + (-P) + T : P∈C } ≅ C/(±)   (genus 17)
```

is contracted to `T∈A`. Thus the exceptional locus is a surface
`E = Δ_- × C` (over generic `T`), mapped to the curve `C⊂D` with fiber
`Δ_-`; there is no positive-dimensional fiber elsewhere generically (other
solutions for fixed `T` are isolated; the fiber over `O` is the `T=O` fiber
`{P,-P,O}`). The generic transverse slice is the same surface contraction of
`Δ_-`, with local `p_g=17`; `R^1 f_*O` has generic rank 17 along `C`
(genus 37). If this sheaf is locally trivial of degree 0 (local-product
assumption), then its Euler contribution is

```
χ(R^1 f_*O) = 17(1-37) = -612,
χ(O_{D^ν}) = -7140 - 612 = -7752   (conditional),
χ(O_D) - χ(O_{D^ν}) = -68,719,468,984   (vs -68,719,469,596 for Sym^3 C).
```

The `-612` has negative sign because the correction is supported on a
positive-genus curve; for a normal 3-fold singularity the local correction is
not a positive `p_g` scalar. **Open/conditional:** the global degree/twist of
`R^1 f_*O` and torsion at special fibers (`{O,O,O}`, collisions `T=±P`) are
not computed here, so `-7752` is a conditional local-product estimate, not a
proved global `χ(O_{D^ν})`. Even with the `-612` correction the resulting
difference remains `~ -6.87×10^{10}`; no equation or split-test simplification
arises (`δ=256`, `[D]=512Θ`, `C` genus 37).

---

## 5. Proved / empirical / open

| Item | Status |
|---|---|
| `Δ_-≅C/(±)`, fixed points `r=2^{d-1}` at infinity, `g(Δ_-)=6,17,113` | **Proved** (pairwise-coprime cubics, Riemann–Hurwitz) |
| `Δ_-^2=1-g` (`-12,-36,-240`), adjunction `K·Δ_-` | **Proved** via `q^*Δ_-=Γ_ι`; script asserts d=3,4,6 |
| Only `Δ_-` contracted; `D^ν` = contraction of `Δ_-`; `D^ν` finite normalization of `D`, smooth away `O` | **Proved** for generic `E` (`Stab(C)=0`) |
| Local `p_g=6` at d=3 via formal functions; `χ(O_{D^ν})=72`; normalization diff `4024`, `4030=4024+6` | **Proved**; script arithmetic asserts |
| `D` class `16Θ` d=3 / `512Θ` d=4, `H_x` degrees/support unchanged | **Proved/verified** in prior note/audit; restated |
| No smaller equation/rational-split test; negative verdict survives | **Proved structural negative / cost assessment**, no new faster method |
| Non-split geometric points (q=5: `12/59`, 4 non-`rat_e` extra) | **Empirical exact toy** from prior script; consistent with normalization fibers, not newly recomputed |
| d=4 exceptional surface `E=Δ_-×C→C`, transverse local `p_g=17`, rank 17 | **Proved structurally** (generic) |
| d=4 global `χ(O_{D^ν})=-7752`, normalization diff `-68,719,468,984` | **Conditional/open** (assumes trivial/degree-0 `R^1 f_*O`; twist/torsion uncomputed) |
| d=6 full normalization/contraction along higher-dimensional families | **Open** (not attempted) |

**Scope boundary.** Everything here is **family-specific to `E(F_{q^d})` with
proper subfield `F_q`, generic `A,B` outside proper subfields, prime-order
`n≈q^d`, factor base `x∈F_q`**. It has **no consequence for generic prime-field
`E(F_p)`** and claims **no practical `O(n^{1/3})` algorithm**. Exact toy tests
here are arithmetic/geometric invariant checks, not new finite-field
enumeration; the only finite-field fractions quoted are from the prior note.

---

## 6. Script

`extfield_norm_toy.py` (deterministic, 0.00 s, output
`extfield_norm_output.txt`) asserts:
- `g=13,37,241`, `r=4,8,32`, `g(Δ_-)=6,17,113`;
- `Δ_-^2=1-g`, adjunction identity, and `g-1>2g(Δ_-)-2` (formal-function
  vanishing condition) for d=3,4,6;
- d=3: `χ(D)=4096`, `χ(Sym^2 C)=66`, `p_g=6`, `χ(D^ν)=72`,
  `χ(D)-χ(D^ν)=4024`, `4030=4024+6`;
- d=4: `χ(D)=-512^4`, `χ(Sym^3 C)=-binom(36,3)`, local `p_g=17`, and prints
  the conditional `-612`/`-7752` estimate explicitly labeled conditional.

## Audit note (`EXTFIELD_IMAGE_NORMALIZATION_AUDIT.md`)

Accept with minor caveat/wording corrections. d=3,m=2 geometry/arithmetic correct
(r=4,g(Delta_-)=6,Delta_-^2=-12,K.Delta_-=22,p_g=6,chi(O_Dnu)=72,diff4024,
4030=4024+6); d=4 conditional arithmetic correct (-612,-7752,-68,719,468,984)
properly conditional/open. Corrections:
- d4 "locally trivial/degree0" -> locally free of degree0; global twist
  deg(R1f_*O) and special-fiber torsion uncomputed -> -7752 conditional.
- "No simple equation" overclaim if literal: non-rationality rules out rational
  parametrization not all simple equations/circuits; d4 uses Sym^3(C) not
  Sym^2(C).
- ~1/2 split probability heuristic generic FB, not q5 toy rate (47/59 split;
  12/59 non-split).
- "Four extra non-rat_e geometric points" ambiguous: exact 12=8 boundary+4
  non-factor-base; Frobenius-branch explanation empirical.
- Toy output matches rerun after UTF-16LE decode, all assertions pass,
  runtime0.00s. No prime-field/O(n^(1/3)) claim.
