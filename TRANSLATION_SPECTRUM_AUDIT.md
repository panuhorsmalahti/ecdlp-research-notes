# Independent audit: `TRANSLATION_SPECTRUM_OPTION.md` (+ toy script/output, RESEARCH_LOG §257)

Audited files: `TRANSLATION_SPECTRUM_OPTION.md`, `translation_spectrum_toy.py`,
`translation_spectrum_output.txt`, `RESEARCH_LOG.md` §257 (lines 6512–6533).
Method: line-by-line proof/code check; independently enumerated fixtures;
recomputed factor degrees, CRT idempotents and their Hamming weights for all
factors; recomputed orbit Krylov dimensions, collision tables, T101 pair, and
planted controls; decoded the UTF-16 output and compared two direct reruns in
temp; checked the principal-parts differential expansion symbolically. Existing
workspace files were not modified.

**Verdict: the negative/diagnostic stopping verdict stands, and no
ECDLP/`O(n^(1/3))` claim is made. The module/spectral claims, numerical tables,
and asserted toy outputs are correct, except for one genuine coefficient error
in the `D=3` residue relation (does not change the module invariants), plus
several trace/cost/wording corrections below.**

## Verified independently

- **Fixtures and field decomposition.** Primality, discriminants, point counts,
  `G` on curve, and orders all check. `E17`: `p=17`, `#E=18`,
  `ord_18(17)=2`, factors `1x2, 2x8`. Prime-order fixtures:
  `E41` `p=41,n=53,f=52` (`1,52`);
  `S127` `p=107,n=127,f=3` (`1,3x42`);
  `T101` `p=101,n=107,f=53` (`1,53x2`);
  `T211` `p=211,n=227,f=226` (`1,226`).
  In each prime fixture `n∤(p-1)`, only eigenvalue `1` is in `F_p`, and the
  minimal nonconstant `F_p`-invariant block has dimension `f=ord_n(p)`.
- **`Fun(S)` and `V_D`.** `T_G` is an `n`-cycle; `Fun(S)` is regular,
  `char=min=X^n-1`, `rank(T_G-I)=n-1`, fixed dim `1`. Translates
  `T_G^i b_r` have distinct highest pole order `r` at `-iG`, so
  `dim V_D=1+n(D-1)`, `V_D ≅ trivial ⊕ regular^(D-1)`,
  `rank=(n-1)(D-1)`, fixed dim `D`, and minpoly is `X-1` for `D=1`,
  `X^n-1` for `D>=2`. All `V_D` output rows match.
- **`W_D` module structure and `W_1`.** Riemann-Roch gives `dim W_D=nD`.
  Principal parts give `W_D` as a semisimple `F_p[C_n]`-module with
  `W_D ≅ regular^D`, `rank(T_G-I)=(n-1)D`, fixed dim `D`, each eigenvalue
  multiplicity `D`; `codim(W_D,V_D)=n-1` and `W_D/V_D` is the augmentation
  module (`minpoly Phi_n`). The `W_1` basis
  `{1,1/(x-a),y/(x-a)}` and its listed principal parts are correct on odd-order
  fixtures (`1/(x-a)`: `±1/(2y_P)`; `y/(x-a)`: `1/2,1/2,-1`). The reconstructed
  nonconstant `T_G` matrix has `rank(M-I)=n-1`, cyclic generic vector, generic
  minpoly `Phi_n`, `trace(M)=-1 mod p`; all four prime fixtures pass the
  `F_{p^2}` constant-component check.
- **Orbit span of `x` and BM.** As rational functions, `span{T_G^i x}` has
  dimension `n` (distinct double poles). The placeholder value vector has exact
  Krylov dimension `n` on all four prime fixtures; `y` and centred `x` have
  dimension `n-1` and minpoly `Phi_n`. Distinct finite `x`-values are
  `(n-1)/2` (`x(-P)=x(P)` sign loss); `T101`'s `f=53=(n-1)/2` is indeed only a
  coincidence. All BM values and random-control means match the table; divisor
  lower bounds match the cited `x>=ceil((L-1)/3)`, `y>=ceil((L-2)/4)` sharpened
  prime bounds (and unsharpened composite bounds for `E17`).
- **Projectors, weights, collisions.** CRT idempotents are idempotent and have
  the stated weights for **every** factor: `E17` all 9 nontrivial factors `18`;
  `E41` `53`; `S127` **all 42** nontrivial factors `124`; `T101` both `107`;
  `T211` `227`; trivial projector weight `n`. Dense-weight evaluation therefore
  costs `w=Theta(n)` translate evaluations (e.g. `124/127` on `S127`), worse
  than BSGS `O(sqrt n)`. Collision counts for the factors selected by the script
  reproduce exactly: `E17` `2/18`, max bucket `9`, all `18` colliding;
  `E41` `26/53`, max `3`; `S127` `77/127`, max `4`, `87` colliding;
  `T101` `54/107`, max `4`, `87` colliding; `T211` `114/227`, max `2`.
  `T101` pair of both block projections gives `107/107` distinct pairs,
  max bucket `1`. Planted `E17` periods `1,2,3,6,9,18` give exact Krylov dims
  and minpolys `X^d-1` with stated factor degrees.
- **`T_Q` for nonzero targets.** For prime `n` and `Q=kG`, `1<=k<=n-1`,
  `T_Q=T_G^k` is again a single `n`-cycle on `S`; `rank(T_Q-I)` and fixed
  dimensions on `Fun(S)`, `V_D`, `W_D` are as stated (`n-1`, `(n-1)(D-1)`,
  `(n-1)D`; `1,D,D`), with `T_Q` and `T_G` having the same characteristic and
  minimal polynomials **on each fixed module**. Thus the spectrum/ranks/fixed
  spaces do not encode `k`. Nonconstant `T_G`-invariant rational functions in
  `W_D` have poles at every rational point (for `D=2`, `c_{P,1}=0,c_{P,2}=1`);
  any invariant rational function finite on all of `S` is constant on the
  single orbit `S`, so cannot carry `Q=kG`.

## Corrections and qualifications

1. **Principal-parts coefficient error (`phi(t)` and `D=3` relation).**
   The document (lines 109–115) and script comments/printing (lines 545, 551,
   872) use `phi(t)=1+2a t^2+...` and impose
   `sum_P(c_{P,1}+2a c_{P,3})=0`. For `t=-x/y` on `y^2=x^3+ax+b`,
   `x=t^{-2}-a t^2-b t^4-...`, `y=-t^{-3}+a t+b t^3+...`, so actually
   ```
   dx/(2y) = (1 + 2a t^4 + 3b t^6 + 6a^2 t^8 + ...) dt .
   ```
   Hence `alpha_1=alpha_2=alpha_3=0`, `alpha_4=2a`: for `D<=3` the residue
   relation is simply `sum_P c_{P,1}=0`; `2a c_{P,3}` does not occur (the first
   `a`-term pairs with `c_{P,5}` only when `D>=5`). The toy's `D=3` matrix with
   `L[2]=2a` imposes a different invariant codimension-one hyperplane. Because
   `p∤n` and the module is semisimple, both hyperplanes are isomorphic as
   `F_p[T_G]`-modules (`trivial^2 ⊕ augmentation^3`); therefore the reported
   `D=3` ranks, fixed dimensions, and generic minimal polynomials remain
   correct. To make the toy the literal `W_3` principal-parts model, set
   `L[2]=0` for `D<=3` and fix the displayed relation. Also the code comment
   “relation per point” (line 544) is wrong: the implemented relation and the
   document correctly use the global sum over all `P`.
2. **`T_Q` bullet has `D=1` and trace exceptions.** On `V_1` the minpoly is
   `X-1` and the eigenvalue set is `{1}` (not `mu_n`); `minpoly=X^n-1` on
   `V_D` requires `D>=2`. Eigenvalue multiplicities are not the same across
   spaces: `Fun(S)` each `1`, `V_D` has `1` multiplicity `D` and other `mu_n`
   elements multiplicity `D-1`, `W_D` each `D`. The bullet “same trace of every
   power (`0` unless `n|m`)” is true on `Fun(S)` (`0` or `n`) and `W_D`
   (`0` or `nD`), but **false on `V_D`**: `T_Q^m=T_G^{km}` has trace `1` for
   `n∤m` (from the trivial summand) and `1+(D-1)n` for `n|m`. Also “every `Q`”
   in the script/log shorthand must be “every nonzero `Q=kG`”; `Q=O` gives the
   identity operator, with different spectrum on nonconstant blocks.
3. **T101 pair cost overcount (and placeholder scope).**
   The document (lines 337–340) and script (lines 1059–1060) say using both
   `53`-dim projections costs `~2n=214` translate evaluations. Both
   `e_{g1}(T_G)x(Q)` and `e_{g2}(T_G)x(Q)` are linear combinations of the
   **same** translate values `x(Q+iG)`, so `n=107` translate evaluations plus
   two `O(n)` field-op convolutions suffice (indeed
   `e_{g1}+e_{g2}+e_triv=1`). It is still `O(n) >> O(sqrt n)` BSGS, so the
   verdict is unchanged. Also clarify that `u_k=e_g(T_G)x` is computed on the
   placeholder-`0` value vector in `Fun(S)`: as a rational function,
   `e_g(T_G)x` has poles wherever `e_i!=0` (`n` rational points for the fully
   dense blocks of `E41/T101/T211`, `124/127` points for `S127`), so the
   collision table is a formal placeholder-vector statistic, not a finite
   scalar evaluation of the rational projection at a generic rational target.
   Collision statistics for a pole-free rational observable need not coincide.
4. **S127 collision statistic is factor-dependent.**
   The script picks `nontriv[0]` (first factor after sorting only by degree, so
   SymPy ordering) and does not identify which cubic factor is used. Across all
   `42` cubic factors on `S127`, distinct values range `70–80`,
   max bucket `3–6`, colliding positions `82–97`; the reported `77/127`,
   max `4`, `87` is the selected factor. Noninjectivity is robust for all
   factors, but the table should say the factor is arbitrary/dependent or give
   the range/average. For `T101`, both `53`-dim factors give the same `54/107`;
   `E17` explicitly uses `X+1`. Note also `54/107` and `77/127` are
   distinct-value ratios, not collision counts (the log shorthand should say so).
5. **Projector-table wording.**
   The column “projector weights (all factors)” (line 308) is misleading for
   `S127`: `124` is for the `42` nontrivial-character factors; the trivial
   `X-1` projector has weight `127`, as the text/output separately state. Also
   “nonconstant irreducible factor” (line 302) should be “nontrivial-character
   factor `g!=X-1`” (every irreducible factor is nonconstant). The bottom-line
   phrase “only small invariant spaces found are planted periodic functions”
   (line 14) conflicts with the genuine `3`-dimensional invariant block on
   `S127`; clarify “only small-period/coordinate-containing spaces” — the
   `f=3` block exists but does not contain `x` and has no proper-period vector.
6. **BM and E17 explanatory wording.**
   `d=ceil(L/2)` (line 183) is too exact: the toy's own table has `E41 L=52,
   x d=27` vs `ceil(52/2)=26`, and `T101 L=106, y d=54` vs `53`; write
   `d≈L/2` with `O(1)` random fluctuation. On `E17`, “some DFT coefficients
   vanish by even-order symmetry (`x` degree 16)” (line 282) is not a valid
   cause: even symmetry alone forces no vanishing block. For placeholder `0`,
   the excluded block is the quadratic `Phi_6=X^2-X+1` (fixture/placeholder
   specific); placeholder `1` excludes a different quadratic (also degree `16`);
   placeholder `2` has full dimension `18`. The odd `y` symmetry does force
   zeros at `j=0,n/2`, explaining its exclusion of both linear factors.
7. **Runtime/determinism and RESEARCH_LOG §257.**
   Stored output says `4.233 s`. Two direct temp reruns gave internal times
   `3.671 s` and `3.305 s` (wall `4.180 s`, `3.772 s`; third exit code `0`).
   After decoding UTF-16 and normalizing only the timing line, all `216` lines
   are identical to the stored output in both runs: computational output is
   deterministic, but the reported runtime is not. Reword “deterministic,
   4.233 s” to “stored run 4.233 s; ~3.3–4.2 s here.” RESEARCH_LOG §257
   accurately records the negative result; add the same minor caveats
   (`V_D` minpoly `D>=2`, nonzero `Q`, distinct-value ratios, S127 factor
   dependence) so the log does not overstate shorthand.

## Stopping verdict

The stopping rule is justified: the only small rational invariant block
(`S127`, `f=3`) has a dense projector (`124/127` translates), single scalar
projections are noninjective on the tested placeholders, the pair projection
is just the full `O(n)` orbit re-encoded (and costs `n`, not `2n`, translates),
nonconstant invariants cannot be evaluated at rational targets, and all
`T_Q` spectra/ranks/fixed spaces are `k`-independent. No shortcut beats BSGS,
no `k` extraction or `O(n^(1/3))`/ECDLP claim is made, and the negative verdict
stands.

Created file: `TRANSLATION_SPECTRUM_AUDIT.md`.
