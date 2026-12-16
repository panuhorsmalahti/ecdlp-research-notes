# Independent audit — `ISOGENY_ENSEMBLES_OPTION.md`

Audited against `ISOGENY_ENSEMBLES_TOY.py` and `ISOGENY_ENSEMBLES_OUTPUT.txt`. Existing files were not modified; independent checks were run from temporary scripts outside the repository.

## Bottom line

**The central negative verdict is sound:** F_p-isogeny cannot change trace/order/Frobenius polynomial/embedding degree/`End^0`, and for prime `n` it gives group and signed-sum transport bijections. Nothing in the artifacts yields a sub-rho or `n^{1/3}` gain, and the document explicitly disclaims one. The toy is reproducible: a clean rerun took **38.40 s** (<60 s), and after removing timing fields its output matched `ISOGENY_ENSEMBLES_OUTPUT.txt` line-for-line.

There are **three substantive technical errors** that should be corrected (none reverses the bottom line):

1. The rational-`ell`-isogeny count “at most 2 split / 1 ramified / 0 inert” is wrong when `ell` divides the conductor `f` of `Z[pi]`: then `ell+1` rational isogenies can exist (not ≤2). Verified exactly in `J0_67`: the `j=0` curve has **8** rational 7-isogeny kernels, while each conductor-7 curve has **1**.
2. The pointwise inequality `H <= f h(D_K)` (used to derive `H = O(sqrt(p) log p)`) is false. Counterexample even with prime-order `n`: `p=103, t=-5, n=109, D=-387=-43*3^2`, where `h(-43)=1, h(-387)=4`, so `H=1+4=5 > f h(D_K)=3`. The weaker `n^{1/2+o(1)}` upper bound still follows by replacing `f` with `sigma(f)` (or a sharper Hurwitz/Kronecker class-number bound).
3. The isomorphism direction in the prose is sign-reversed in two places (lines 34 and 71): under `(x,y)->(u^2 x,u^3 y)`, `(a,b)->(a u^4,b u^6)`, not `(a u^{-4},b u^{-6})`. The toy code uses the correct `a u^4,b u^6`.

A few statements are stronger than what is proved: `H = n^{1/2+o(1)}` is an upper bound/typical order (individual classes can be small), the best-of-`K` occupancy calculation and random-walk/path-diameter costs are heuristic, and the “no better model” conclusion is finite exact evidence plus structural invariants, not a lower bound on every conceivable non-transported algorithm.

## Verified independently / by rerun

### Invariants and class data

- Trace, prime order `n`, Frobenius polynomial, `k=ord_n(p)`, `End^0=Q(pi)` and (for prime `n`) group/DLP isomorphism under an F_p-isogeny follow from standard theory and the hypothesis `ell != n` (or `p ∤ n`); the document states the correct caveats for `ell=n` (endomorphism `pi-1`, same model). No arithmetic or logical error found.
- Class sizes and strata formula `H = sum_{f'|f} h(f'^2 D_K)` checked against reduced-form class numbers: `h(-379)=3`, `h(-619)=5`, `h(-4027)=9`, `h(-147)=2`, `h(-3)=1`; toy class sizes `3, 5, 9, 3` are correct.
- Fixture traces/j-invariants verified directly (`T101` j=17,33,36 trace -5; `T211` j=18,98,102,123,153 trace -15; `T1009`; `J0_67` j=0,10,19 trace -11). For `J0_67`, all six sextic-twist cosets at `j=0` have distinct traces, and only one has trace `-11`, so the enumeration does not miss extra `j=0` classes.
- `T101` model `E(59,6)` has `j=36`, `#E=107`, and is F_p-isomorphic to the enumerated class representative `(2,80)` (e.g. `u=27`: `(2,80)->(59,6)`).

### Semaev supports and degree

Independent SymPy computations reproduced:

| curve | `S3` terms | `S4` terms | total degree | per-variable degrees |
|---|---:|---:|---:|---|
| `T101` j=17 generic | 13 | 439 | 12 | (4,4,4,4) |
| `J0_67` j=0 (`a=0`) | 9 | 191 | 12 | (4,4,4,4) |
| `j=1728` (`b=0`, tested over `F_101`) | 10 | 225 | 12 | (4,4,4,4) |

`S3` also vanished on 20 random collinear point triples on `T101`. The rerun confirms the occasional class-model `S4_terms=435` (`T211` j=102, `T1009` j=302) and the `391`-term non-class `T101` control. Thus the reported support sparsity is real, degree is unchanged, and `j=0` requires `D_K=-3` (`End^0=Q(sqrt(-3))`). Note the `435–439` range applies to the tested class models; the generic non-class control at `391` shows accidental cancellations can remove more terms (still no degree change).

### Transport and toy neutrality

- The rerun reproduces the explicit Vélu degree-5 isogenies from `T101`: kernel quadratic `(30,16)` to `(8,63)`/`j=17` and `(91,37)` to `(18,63)`/`j=33`; all 106 affine images lie on the target and are distinct (hence bijective with infinity), 20-pair homomorphism checks pass, `phi(Q)=[53]phi(G)` holds, and transported `B=3,m=3` x-coverage sets agree exactly (`20 -> 20`, `S0=[0,2,5] -> [8,9,59]` and `[24,44,71]`). These are exact checks of the transport claim, including the `ell != n` group-isomorphism argument.
- The isomorphism check output is consistent with the **correct** map `a'=a u^4,b'=b u^6` (`(59,6)->(32,31)` for `u=3`, coverage `20->20`).
- The signed-sum coverage tables reproduce: `T1009` has identical class counts `[8]*9`, `[22]*9`, `[12]*9`; `T101/T211/J0_67` class values lie inside the random-subset ranges; best sliding-window counts equal the random-subset maxima (`8` for `B=2,m=3`, `22` for `B=3,m=3`). Class sizes are small and the random controls are only two curves per fixture, so this is evidence of neutrality, not a theorem; the prose mostly labels the statistical parts as finite/heuristic.
- The document does claim only constant-factor/special-family effects and explicitly says no sub-rho or `n^{1/3}` algorithm follows (lines 14, 106). No hidden better model appeared in the exhaustive toy class tests.

## Errors / corrections needed

1. **Rational `ell`-isogeny counts (lines 36, 104).** Existence iff `X^2-tX+p` has a root mod `ell` is correct (for ordinary `E/F_p`, `ell != p`). The count needs the conductor case:
   - `ell ∤ f`: 2 if `(D_K/ell)=1`, 0 if `= -1`, 1 if `ell | D_K`;
   - `ell | f` (so `pi` is scalar mod `ell` on `E[ell]` at the relevant strata): up to `ell+1` rational `ell`-isogenies, depending on stratum.
   
   Exact check: `psi_7` for `j=0` (`y^2=x^3+7`, `F_67`) factors into eight degree-3 factors (8 rational 7-isogeny kernels); for `j=10` and `j=19` it factors as one degree-3 factor times a degree-21 factor (1 rational 7-isogeny each). Thus the rational isogeny graph/count is not just “at most 2” and depends on volcano position. The blanket “only when ... (≤2)” in section 5 is likewise incomplete; it does not affect the negative conclusion.
2. **Class-size bound derivation (lines 47, 65).** Replace `H <= f h(D_K)` with a valid bound such as `H <= h(D_K) * sum_{d|f} sigma(d) = n^{1/2+o(1)}` (or cite a sharper Kronecker/Hurwitz class-number bound if claiming `O(sqrt(p) log p)` exactly). The text should say `H <= n^{1/2+o(1)}` and that `H` is typically of that order, not always equal; a full class scan costs `H` (small if the class is small), and the “already worse than rho/`n^{1/3}`” statement is a worst-case/typical statement, not a universal lower bound for every `p`.
3. **Isomorphism sign (lines 34, 71).** State `(x,y)->(u^2 x,u^3 y)` maps `E(a,b)` to `E(a u^4,b u^6)`; equivalently the inverse map scales coefficients by `u^{-4},u^{-6}`. The parenthetical “opposite direction” in line 71 is confusing and should be fixed.
4. **Minor warnings.** The `O(sqrt(log H / mu))` best-of-`K` extreme-value claim assumes independence/occupancy heuristics; random-walk sampling “O(1) small isogeny steps per sample” should be qualified by mixing/diameter assumptions (even `O(log H)` steps remain polylog and do not change the verdict). “Full F_p-isomorphism class has size `H`” should read “full F_p-isogeny class has `H` F_p-isomorphism classes.” Also `H=n^{1/2+o(1)}` in line 13 should be marked upper-bound/typical, not equality for every class.

## Proved vs heuristic

- **Exact/proved (given standard elliptic-curve theory):** preservation of `t`, `n`, Frobenius polynomial, `k`, `End^0`, and group/DLP isomorphism for `ell != n`; bijection of signed-sum decompositions under transported factor bases; class stratification formula; `j=0` only in `D_K=-3` classes; all toy enumeration, Semaev support/degree computations, coverage tables, isomorphism/Vélu checks, and the 7-isogeny factor counts.
- **Heuristic / evidence only:** typical size `H=n^{1/2+o(1)}` and worst-case comparison to rho/`n^{1/3}`; best-of-`K` occupancy fluctuation; path length/diameter `O(log H)` with small primes and polylog transport; random-subset/control neutrality (tiny toy samples); “no non-homomorphic use of the ensemble helps” and absence of any lower bound on all possible algorithms (the document itself acknowledges the last scope limitation in line 106).

## Summary

The main mathematical obstruction is confirmed and the toy output is fully reproducible, exact, and consistent with its stated scope. Correct the three technical points above (conductor-prime isogeny counts, false `H <= f h(D_K)` inequality and over-strong equality wording, and the isomorphism scaling direction). With those corrections, the conclusion stands: model/isogeny-ensemble search gives at most constant-factor sparsity/special-family effects, not an exponent, sub-rho, or `n^{1/3}` improvement.
