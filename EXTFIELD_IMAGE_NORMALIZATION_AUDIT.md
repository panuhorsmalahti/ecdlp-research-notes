# Independent Audit: `EXTFIELD_IMAGE_NORMALIZATION_OPTION.md`

**Audited files:** `EXTFIELD_IMAGE_NORMALIZATION_OPTION.md`, `extfield_norm_toy.py`, `extfield_norm_output.txt` (read-only; only this audit file was created). Runtime of the toy: `0.00 s`.

## Bottom line

**Accept with minor wording/caveat corrections.** The core d=3,m=2 algebra and geometry are correct, including the correction of the normalization difference from `4030` to `4024`, the `4030=4024+6` decomposition, and the d=4 conditional arithmetic (`-612`, `-7752`, `-68,719,468,984`). No algebra or numerical error was found in the main claims. The d=4 global Euler value is correctly labeled conditional/open; its global-twist and special-fiber caveats must remain attached to `-7752`. The remaining issues are overclaim wording ("no simple equation", "`~1/2`" as proved), minor notation ("locally trivial/degree 0"), and one ambiguous "four extra" count. The note makes no generic prime-field claim and no practical `O(n^{1/3})` claim.

## Verified

| Item | Independent check |
|---|---|
| Involution `ι=P↦-P` | Affine fixed points require all `y_i=0`, impossible for pairwise-coprime `f_i`; all `2^{d-1}` branches over `∞` are fixed by the common inertia sign flip. Thus `r=2^{d-1}=4,8,32` for `d=3,4,6`. Correct. |
| `Δ_-=C/ι` genus | Riemann–Hurwitz `2g-2=2(2g'-2)+r` gives `g'=(g+1-2^{d-2})/2=(2g+2-r)/4`: `(d,g,g')=(3,13,6),(4,37,17),(6,241,113)`. Correct. |
| `Δ_-^2` and adjunction | `q^*Δ_-=Γ_ι`, `q_*Γ_ι=2Δ_-`, `Γ_ι^2=2-2g` give `Δ_-^2=1-g=-12,-36,-240`. `K·Δ_-=(4g-4-r)/2=22,68,464`; `2g'-2=10,32,224=Δ_-^2+K·Δ_-`. Correct. |
| Local `p_g` via formal functions | `I^j/I^{j+1}=O_E(-jE)` has degree `j(g-1)`, which exceeds `2g(E)-2` for every `j≥1` (`12>10`, `36>32`, `240>224`), so `H^1(O_{nE})≅H^1(O_E)` of dimension `g'`; `p_g=6` at d=3 and transverse `p_g=17` at d=4. Correct. |
| d=3 Euler characteristics | `χ(O_{Sym^2 C})=binom(12,2)=66`, `χ(O_{D^ν})=66+6=72`, `χ(O_D)=16^3=4096`, `χ(O_D)-χ(O_{D^ν})=4096-72=4024`, and `4096-66=4030=4024+6`. Correct. |
| d=4 conditional estimate | `χ(O_{Sym^3 C})=-binom(36,3)=-7140`. If `R^1f_*O` is locally free of rank `17` and degree `0` on `C` (`g=37`), `χ(R^1f_*O)=17(1-37)=-612`; then `χ(O_{D^ν})=-7140-612=-7752` and `χ(O_D)-χ(O_{D^ν})=-512^4+7752=-68,719,468,984` versus `-512^4+7140=-68,719,469,596`. Arithmetic correct; explicitly conditional. |
| Class/degree/H_x unchanged | `[D]=16Θ` at d=3 and `512Θ` at d=4; `H_x` `(8,8,8)`, total degree `15`, 484 terms at d=3 and `δ=256` per coordinate at d=4, carried unchanged from the previously audited note. Correctly notes `D^ν` is not a divisor in `A` and has no class in `A`. |
| Split-test conclusion | Quadratic split over `F_q` plus square-in-`K` check for both `f(x_j)` is the right test; normalization does not remove the solve or the split filter. The negative cost verdict stands. |
| Toy assertions/output | Script rerun passes all assertions and prints the stated values. Decoded `extfield_norm_output.txt` (UTF-16LE BOM/CRLF) matches the rerun output exactly (normalized CRLF comparison `True`). Conditional d=4 lines are labeled conditional. |

## Errors / corrections / caveats

1. **d=4 global-twist wording and caveat.** "Locally trivial/degree 0" should read "locally free of degree 0" (local freeness plus degree 0 suffices; actual local triviality `O_C^{17}` is stronger). More importantly, for any locally free sheaf on `C`, `χ(R^1f_*O)=17(1-37)+deg(R^1f_*O)=-612+deg`; a nonzero global twist changes `-612` and hence `-7752`. Non-locally-free behavior/torsion at `{O,O,O}` and collisions `T=±P` adds further corrections. The note does state the global twist and special-fiber torsion are uncomputed and labels `-7752` conditional/open in the verdict, §4, table, and script; keep that qualification everywhere and do not cite `-7752` as a proved value.
2. **"No simple equation" is an overclaim if read literally.** Non-rationality/general type of `Sym^2(C)` rules out a rational parameterization, not all "simple" implicit equations or compact arithmetic circuits; the degree/resultant cost argument is a representation-cost assessment. Soften "has no simple equation" to "no rational parameterization or known small explicit equation". Also for d=4 the relevant normalization model is `Sym^3(C)`, not `Sym^2(C)`.
3. **`~1/2` split probability is heuristic.** It is the asymptotic random-quadratic model for generic factor base `B_x~q/2`, not a proved theorem and not the q=5 toy rate (`47/59` split allowing `O`, `12/59` non-split, because the toy uses full `B_x=q`). The note says "Generic" but should label `~1/2` explicitly as heuristic, especially in the table row marked "Proved structural negative / cost assessment".
4. **"Four extra non-`rat_e` geometric points" is ambiguous.** Prior exact data give `geom\rat_e=12` at q=5,d=3, consisting of 8 boundary/factor-base plus 4 non-factor-base points. State "4 non-boundary points among the 12" rather than "four extra non-`rat_e` points". The explanation by Frobenius-exchanged branches on special singular/double points is explicitly empirical/consistent, not a new proof or rejection test; keep it so qualified.
5. **d=4 exceptional surface.** `E=Δ_-×C` is best read as the generic parameter surface (fiber `Δ_-` over generic `T`); scheme structure at collision/special fibers `T=±P` and `{O,O,O}` is deferred in the note's open caveats. That is acceptable for the conditional estimate but should not be read as a proved global product description of all special fibers.
6. **Minor reproducibility/scope notes.** `extfield_norm_output.txt` is UTF-16LE with BOM/CRLF (content matches, but naive binary/UTF-8 diffs fail); the printed `Elapsed` line can vary at the rounding boundary; script has a harmless `ECDlP` typo. Results implicitly assume odd characteristic (`y_i^2=f_i` cubic Weierstrass model) and generic `A,B` outside proper subfields.

## Summary

| Area | Result |
|---|---|
| d=3,m=2 fixed points, `g(Δ_-)`, `Δ_-^2`, adjunction, `p_g=6` | **Verified correct** |
| `χ(O_{D^ν})=72`, normalization difference `4024`, `4030=4024+6` | **Verified correct** |
| `[D]`, `H_x` multidegree/degree/term count unchanged; `D^ν` not a divisor in `A` | **Verified** (carried from prior audited note) |
| No cheaper split test; negative cost verdict | **Verified structurally**; `~1/2` is heuristic only |
| d=4 `-612`, `-7752`, `-68,719,468,984` | **Arithmetic verified; conditional/open** (global twist + special-fiber torsion uncomputed) |
| Toy assertions and output match | **Verified** (exact decoded match; 0.00 s) |
| Prime-field or `O(n^{1/3})` claim | **None made**; scope boundary correctly stated |

**Audit conclusion:** The mathematical core and arithmetic are sound and the negative conclusion is unchanged. Apply only the wording/caveat fixes above; the d=4 `-7752` value must remain explicitly conditional.
