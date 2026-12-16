# Adversarial audit: `EXTFIELD_IMAGE_HYPERSURFACE_OPTION.md`

**Audited:** `EXTFIELD_IMAGE_HYPERSURFACE_OPTION.md`, `extfield_image_toy.py`,
`extfield_image_output.txt`. **Read-only on existing files**; only this audit note
was created.

## Bottom line

**The quantitative core and the negative verdict hold up.** The curve
genus/branch/x-degree formulas, the image divisor class/degree/birationality,
the computed `χ(O_D)` values, the exact d=3/q=3,5 and partial d=4/q=3 counts,
the `H_x` statistics, and the cost/scope conclusion are verified. The script is
deterministic and reproducible: rerun wall time **21.36 s** (<60 s), output
identical to `extfield_image_output.txt` (modulo the elapsed-time line).

**However, the note contains one substantive geometric misstatement and two
mathematical/singularity errors, plus a cost-paragraph factor error.** These do
not rescue or overturn the negative algorithmic conclusion, but the audit note
should be corrected before citing it as-is.

## Verified

1. **Factor-base curve `C`.**
   - For pairwise-coprime squarefree cubics `f_i=x^3+A_i x+B_i`, the fiber
     product `y_i²=f_i(x)` is geometrically irreducible because no nonempty
     proper subproduct is a square.
   - Branch points: `3d` finite roots + `∞`; inertia `2` gives
     `2g-2=-2·2^d+(3d+1)2^{d-1}`, hence
     `g=1+3(d-1)2^{d-2}`, `deg x=2^d`, branch `3d+1`.
     Values: d=3 `(g,deg,branch)=(13,8,10)`; d=4 `(37,16,13)`;
     d=6 `(241,64,19)`. Correct.
   - Infinity branches `2^{d-1}` (4/8/32); for odd prime d only the constant
     relative-sign branch is Frobenius-fixed, giving one rational infinity `O`
     and `|C(F_q)|=|F_aff|+1` (7 at q=3, 3; 11 at q=5, 3). Correct.
   - Script independently rerun: `pair_coprime=True`, `norm_squarefree=True` on
     all three toy curves (d=3 q=3,5; d=4 q=3). The script's gcd/squarefree
     logic is sound. (Infinity rational-point counts are not computed by the
     script; they follow from the Riemann–Hurwitz/sign argument.)

2. **Image divisor `D`, degree, class, birationality.**
   - Incidence `V` is a complete intersection of `d` divisors of class
     `D H_e + D H_{X_i}` in `P^m_e × (P¹)^d`, `m=d-1`. Its pushforward to
     `(P¹)^d` has class coefficient `D^d` in each factor, consistent with the
     resultant multidegree `δ=D^d`, `D=2^{m-1}=2^{d-2}`, hence
     `δ=2^{d(d-2)}`: `8, 256, 2^24`.
   - Pullback: `x_i^*O_{P¹}(1)=O_{E_i}(2O_i)`, so
     `[D]=2δ Σ pr_i^*[O_i]=2δΘ`: `16Θ, 512Θ, 2^25Θ`. Correct.
   - Generic degrees: `Sym^m(C)→V` has degree `2^d` (sign choices per factor
     modulo the global sign kernel), `D→(P¹)^d` has degree `2^d`, and
     `V→H_x` is generically birational, giving `Sym^m(C)→D` generic degree **1**.
     Correct under the stated generic/unique-common-root assumptions.
   - Ordered-vs-symmetric multiplicity `m!=2,6,120`, hence direct ordered degree
     per coordinate `16, 1536, 120·2^24=2,013,265,920`: consistent with the
     finite-map degree argument. Note: this ordered-resultant square/power check
     is only printed by the script, not actually computed there.

3. **Euler characteristics (`χ(O_D)` arithmetic values).**
   - `χ(O_D)=(-1)^{d+1}(2δ)^d`, since `Θ^d=d!`: d=3 `16³=4096`;
     d=4 `-512⁴=-68,719,476,736`; d=6 `-2¹⁵⁰`. Correct, and matches output.
   - `χ(O_{Sym^m C})=(-1)^m binom(g-1,m)`: `66`, `-binom(36,3)=-7140`,
     `-binom(240,5)=-6,363,048,048`. Correct.
   - Listed arithmetic differences `4030`, `-68,719,469,596`, and
     `-2^150+6,363,048,048` are correct **as `χ(O_D)-χ(O_{Sym^m C})`**.
   - d=3 incidence numbers: `χ(O_Hx)=1-χ(O(-8,-8,-8))=1-(-7)^3=344`;
     Koszul for `V⊂P²×(P¹)^3` gives
     `χ(O_V)=1+3·binom(-2,2)+binom(-4,2)=1+9+10=20`. Both verified
     independently, although the script only prints them as hard-coded strings.

4. **Equation comparison / support.**
   - Script rerun gives Dixon matrix `(5,5)`, true factor `484` terms,
     multidegree `(8,8,8)`, total degree `15`, three degree-1 extraneous
     factors; matches note/output.
   - d=3 symmetrized conics `F_i(e;X_i)=0` have e-degree 2, X-degree 2;
     total degree 15 for `H_x`. In e-variables the elimination condition is
     `H_x`, not a different smaller intrinsic object. Correct.
   - d=4 symbolic symmetrized `S_4`: `118` `(e,X)` monomials and `27/27`
     validation reproduced. Independent extra check at seven target `X` values
     (including non-`F_3` field elements) gave `189/189` agreement between the
     symmetrized evaluator and `ext345.f4_poly_z` on split triples. Correct.
   - d=4 `δ=256` vs ordered `~6·256=1536`; d=6 `δ=2^24` vs the small
     degree-4/16 symmetrized system. Correct as a degree/support comparison.

5. **Exact toy frequencies and asymptotic split heuristic.**
   - Rerun and set-level introspection reproduce: d=3 q=3 `geom=23`,
     `rat_aff=17`, `allowO=23`, `rat_e=19`; d=3 q=5 `geom=59`,
     `rat_aff=37`, `allowO=47`, `rat_e=47`, `geom\allowO=12`,
     `geom\rat_aff=22` (10 factor-base +12 non-factor-base),
     `geom\rat_e=12` (8 factor-base boundary +4 non-factor-base). The note's
     interpretations of these sets are consistent.
   - d=4 q=3 partial: `allpts=73`, `rat_aff=44`, `allowO=45`, `rat_e=59`,
     `rat_aff⊆rat_e`, `rat_e\rat_aff=15`, `candidate_geom_lower=59` is a valid
     lower bound for `D(F_q)`; fractions `44/59=0.746`, `45/59=0.763`. Correct.
   - Asymptotic split heuristic `~1/m!` for `B_x~q/2` is consistent with
     `#split sums ~ |F|^m/m! ~ q^m/m!` versus `#D(F_q)~q^{d-1}=q^m`; the note
     correctly qualifies small full-factor-base toys `B_x=q` as non-asymptotic.
   - Cost model: `p_split≈1/(m!q)`, attempts `N_att≈(m!/2)q²` for
     `B_x≈q/2` (m=2,3,5: `1q², 3q², 60q²`), `N_geom≈(m!/2)q` accepted targets
     of which `~B_x` are split (see correction 3), linear algebra `~q²`.
     We found **no exponent gain / no claimed practical `O(n^{1/3})`** and the
     script/note keep the extension-field and prime-field scope boundary.

## Errors / corrections required

1. **Substantive: `Sym^m(C)` is not the normalization of `D`, so the `4030` /
   `-6.87e10` / `-2^150` figures are not literal normalization differences.**
   - For all `m≥2`, the curve
     `P ↦ P+(-P)+(m-2)O` (with `O∈C`) lies in `Sym^m(C)` and is contracted to
     `O∈A`, so `Sym^m(C)→D` has a positive-dimensional fiber and is **not
     finite**. The normalization morphism must be finite; the true normalization
     is the Stein factor `Z=Spec_D f_*O_{Sym^m(C)}`, i.e. `Sym^m(C)` with this
     curve contracted to a normal surface singularity at `O`.
   - Consequently `χ(O_{Sym^m(C)})` is the Euler characteristic of a smooth
     birational model, not automatically of `D^ν`. Leray gives
     `χ(O_{D^ν})=χ(O_{Sym^m(C)})+p_g` with local geometric genus `p_g>0`
     (the exceptional curve has positive genus, so the singularity is
     non-rational). The table's **numerical** `χ(O_D)` and
     `χ(O_{Sym^m C})` entries and differences are arithmetically correct, and
     `D` is still non-normal (already from the double curve), but the
     "normalization = Sym^m(C)" sentence and the exact normalization-difference
     labels should be changed to "χ vs smooth birational model" and/or corrected
     by `p_g`.
   - Also, the exceptional curve `Δ_-` in `Sym^m(C)` is the image of
     `P↦{P,-P}`, hence is isomorphic to the quotient `C/(P∼-P)`, **not** to `C`
     (the map `C→Δ_-` is 2-to-1). For generic `C`, the involution is fixed at
     the `2^{d-1}` infinity branches, so `g(Δ_-)=(g+1-2^{d-2})/2`
     (`6, 17, 113` for d=3,4,6), not `g=(13,37,241)`. The phrase
     `Δ_-≅C` should be corrected to "parameterized 2-to-1 by `C`, image
     `C/(±)`".

2. **Singular-locus error: the diagonal image `2C` is not generically singular
   from differential rank drop.**
   - The ordered addition map `C×C→A` has rank 1 on the diagonal, but the map
     **`Sym²(C)→A`** need not. In local symmetric coordinates
     `s=t1+t2`, `p=t1t2`, the second derivative gives a nonzero curvature term:
     for d=3, with `e=(e1,e2)` and `X_i(e)` the conic branch, implicit
     differentiation gives rows `-(F_{i,e1},F_{i,e2})/F_{i,X}`; symbolic and
     sample rational-parameter checks give rank **2** (all three 2×2 minors
     nonzero generically). Since `x:A→(P¹)^3` is étale at generic `2P`, the
     map `Sym²(C)→D` is generically immersive at diagonal points and, absent
     another decomposition of generic `2P` (dimension count gives none),
     `2C` is generically **smooth** on `D`, not a singular curve.
   - The note's parenthetical "differential rank <2 (ramification of the
     symmetric quotient)" is therefore incorrect for `Sym²(C)→A`; the genuine
     contracted/rank-drop curve is the anti-diagonal `{P,-P}` over `O`.
     Remaining singular loci (origin `O`, double curve, special branch/ramification
     intersections) are plausible and consistent with non-normality, but the
     `2C` bullet should be removed or restricted to special points where the
     rank minor vanishes or a second decomposition occurs.
   - Minor same theme: `V→H_x` is likewise not finite at `(∞,∞,∞)` (fiber is
     the discriminant conic in `e`-space), so `V` should not automatically be
     called the normalization of `H_x` without checking/contracting that fiber
     (its Euler `χ(V)=20` versus `χ(H_x)=344` remains correct as computed).

3. **Cost-paragraph factor slip.** In §6:
   "`N_geom≈(m!/2)q` accepted targets, of which only `~B_x/m!` are actually
   split" is inconsistent. With `B_x≈q/2`, `N_geom≈m! B_x`; the split fraction
   among accepted targets is `1/m!`, so the number split is **`~B_x`** (not
   `B_x/m!`). The following "constant `m!`-factor of false positives" is then
   correct (`N_geom/B_x≈m!`). (Equivalently `N_split=N_geom/m!≈B_x`.)

4. **Minor wording / overclaim notes.**
   - Verdict/§6 say plain attempts `~m!q²`, while §6 uses `(m!/2)q²` for
     `B_x≈q/2`; asymptotic wording is fine but use one convention consistently.
   - "Constructing/evaluating `H_x` costs at least its enormous degree/support"
     is not a proved lower bound on arbitrary arithmetic circuits; it is a
     statement about dense/resultant representation costs. §8 correctly lists a
     compact circuit as a possible refutation, so soften the wording accordingly.
   - Several printed checks (`χ(V)=20`, `χ(H)=344`, ordered-resultant powers,
     infinity point counts) are hard-coded/argued rather than computed by
     `extfield_image_toy.py`; label them as analytic checks if the script alone
     is cited as certification.

## Summary

| Item | Audit result |
|---|---|
| Script reproducibility `<60 s` | **Verified**: 21.36 s rerun, deterministic output match |
| Curve genus/branch/degree/coprimality/squarefree | **Verified** (`g=13,37,241`; branches `10,13,19`; checks pass) |
| Divisor class `2^{d(d-2)+1}Θ`, degree, birationality | **Verified** under generic assumptions |
| `χ(O_D)` arithmetic values / `χ(Sym^m C)` numbers | **Verified numerically**; **normalization interpretation needs correction** |
| `H_x` d=3 `(8,8,8)`, deg 15, 484 terms; d=4 118 terms/validation | **Verified** (independent 189/189 validation) |
| d=3/d=4 exact counts and split fractions | **Verified** by rerun and set introspection |
| Asymptotic heuristic, `m!q²` scaling, no exponent/`q^{o(1)}`/prime-field claim | **Verified**; cost typo `B_x/m!→B_x` |
| Singularity list | **Correction needed**: generic `2C` smooth/immersive; `Δ_-` is quotient `C/±`, not `C` |
| Overall negative verdict | **Stands**; corrections do not change degree/non-normality/cost conclusion |

**Audit conclusion:** Accept the computational and cost/scope conclusions;
require the §3 normalization/`χ` correction and singularity corrections (plus
the §6 `B_x` typo) before treating the note as mathematically clean.
