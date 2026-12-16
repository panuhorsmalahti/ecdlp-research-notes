# Adversarial audit: `SPARSE_RATIONAL_AGREEMENT_OPTION.md`

Audited files: `SPARSE_RATIONAL_AGREEMENT_OPTION.md`,
`sparse_rational_agreement_toy.py`, `sparse_rational_agreement_output.txt`.
Existing files were left unchanged; this is the only created workspace file.

## Bottom line

The main **divisor bound is correct and rigorous under its stated hypotheses**:
`|A_f ∩ (A_f - h)| <= 4D` for every nonzero `h` (and `<= 2D` in the
anomalous `n=p` case when `D<n`), hence `K(K-1) <= 4D(n-1)`,
`K <= 2 sqrt(Dn) + O(1)`, and `K = O(n^{2/3})` at `D=n^{1/3}`. The constants,
wraparound split, nonvanishing argument, anomalous factor-2 improvement and
`n>p`/repeated-label handling all check out. The toy output is reproducible
(rerun 18.9 s; identical excluding elapsed-time lines) and supports the stated
negative diagnostic conclusion.

There are, however, **one false auxiliary theorem and several secondary
errors/overstatements** in the sharpening/baseline sections (details below).
None refutes the main divisor bound or creates an ECDLP/near-extremal-agreement
claim; the note remains diagnostic/open, not a candidate algorithm.

## Verified

### Divisor bound (proved)

- `g_h(P)=f(P+[h]G)-f(P)-h` and `g_{h-n}=g_h+n` have pole degree `<=2D`;
  on agreement pairs without integer wraparound `g_h(kG)=0`, with wrap
  `g_{h-n}(kG)=0`. Since `p != n` gives `n != 0` in `F_p`, the two functions
  differ by a nonzero constant (disjoint zero sets) and both are nonzero if one
  is; zero count gives `r(h)<=2D+2D=4D`.
- Nonvanishing: if `g_h == 0` with constant `c=h mod p`, then
  `f(P+[h]G)=f(P)+c`.
  - `p != n`, `c != 0`: iterating `n` times gives `n c=0` in `F_p`,
    impossible since `p` is prime and `p ∤ n`.
  - `c = 0` (including `h ≡ 0 mod p`): `f` is invariant under translation by
    the nonzero `n`-torsion point `T=[h]G`; the separable quotient isogeny
    `E -> E/<T>` has degree `n` and no degree-1 map from genus 1 to `P^1`, so
    `D=n deg(g) >= 2n`; ruled out by `D<2n`. Same argument applies to
    `g_{h-n}` (its constant is `h-n`), including `h-n ≡ 0 mod p`.
  - Anomalous `n=p`: for any `c`, `f(P+[h]G)=f(P)+c` makes the pole divisor
    invariant under the free translation action of the order-`p` subgroup, so
    `p=n | D`; ruled out by `D<n`. In this case `g_{h-n}=g_h` identically,
    giving one zero count `r(h)<=2D` and `K(K-1)<=2D(n-1)`.
- Principal divisor degree 0 on genus 1 gives `<=2D` distinct zeros; the
  pole-sum bound is valid even with cancellation. Summing over the unique
  nonzero difference of each ordered pair gives
  `K(K-1)<=4D(n-1)` and `K <= (1+sqrt(1+16D(n-1)))/2 = 2 sqrt(Dn)+O(1)`.
- Constants: `K<=ceil(n/p)` and `n<2p` for `p>=7` (`p+1+2sqrt(p)<2p` for
  `p>=7`), so `K<=2`; labels repeat `n mod p = 6` times on T101 and `16` times
  on T211 on `Z/n` (on the experimental `N=n-1` points: 101/211 distinct
  values, max multiplicity 2, matching output).
- Minor hypothesis wording: the text suddenly writes `#E(F_p)=n` in the
  constant-function discussion, though the theorem only assumes `G` has prime
  order `n`. This is harmless: `n | #E(F_p)` and Hasse give
  `n <= #E(F_p) < 2p` for `p>=7`. Adding `n | #E(F_p)` explicitly would fix
  the wording.

### Sharpening / baselines (verified parts)

- Autocorrelation energy identity: `E(A)=sum_h r(h)^2`,
  `sum_{h!=0} r(h)=K(K-1)`, `E <= K^2+4D K(K-1) <= (4D+1)K^2`; Cauchy-
  Schwarz gives `E >= K^4/n`, recovering `K^2 <= (4D+1)n` and the same
  `2 sqrt(Dn)+O(1)` bound (but see correction 2 below for a typo in the
  printed intermediate inequality). The conclusion that the pairwise argument
  is tight on average and no second-moment exponent improvement follows is
  correct.
- Higher differences: for `r>=2`, `Δ_h^r f` has pole degree `<=2^r D` (indeed
  `<= (r+1)D <= 2^r D`), vanishing on non-wrapped `(r+1)`-APs; summing zero
  counts over `h` gives `O(n D 2^r)` for those APs. Expected random count and
  ratio `(1/2)(n/D)^{(r-1)/2}` are correct. Behrend/Rankin yields fixed-`r`
  `(r+1)`-AP-free subsets of `Z/n` of size `n^{1-o(1)} >> n^{2/3}`, so pure
  AP-counting cannot exclude `K=n^{2/3}`. (Caveats below.)
- Inversion/Frobenius: the Frobenius trace `m^{-1} sum_j f^{sigma^j}` for
  `p ∤ m` is `F_p`-rational, has pole degree `<=mD`, and agrees on `A_f`, so
  it worsens rather than improves the bound; the `p | m` degeneracy caveat is
  right. The inversion *conclusion* "no exponent improvement" survives, but
  the displayed `2D` claim is false as stated (correction 1).
- Riemann-Roch: `dim L(D[O])=D` with one monomial of each pole order `2..D`;
  ratios `A/B` with `A,B in L(D[O])` form `P^{2D-1}`, and `2D-1` generic
  constraints leave a nonzero kernel with `B != 0` generically, giving
  `K>=2D-1` by interpolation; full `Rat_D` has dimension `2D` over the
  algebraic closure (Pic^D dimension 1 plus fiber `P^{2D-1}`) and asymptotically
  `n * p^{2D-1}` `F_p`-functions for `D>=2` (basepoint-free open condition
  changes only a `1+O(1/p)` factor). These counts are correct.
- Random-label baseline: fixed-function mean `n/p = 1+O(1/sqrt(p))` by Hasse,
  approximately `Binomial(n,1/p) ~ Poisson(1)`; union bound over
  `~ n p^{2D-1}` functions solves `K(log K - 1) ~ 2D log p`, giving
  `Theta(D log p/log D)` and, at `p~n`, `D=n^{1/3}`, leading constant about
  `6D = Theta(n^{1/3})`, far below `2n^{2/3}`. Small-fixture thresholds
  `20` (T101 `D=5`) and `29` (T211 `D=7`) match the script and doc. (This is a
  union-bound *estimate*, not a theorem about the fixed cyclic label.)
- Cost accounting `T = C_build + O_tilde((n/K) C_eval)`: with `K~n^{2/3}`,
  `n/K~n^{1/3}`; dense degree-`D=n^{1/3}` evaluation at each target costs
  `n^{1/3}`, so naive total is `n^{1/3}*n^{1/3}=n^{2/3}`. The stated escape
  requirements (fast batched multipoint evaluation plus a label-free
  `n^{1/3+o(1)}` construction) are reasonable. The "needs about `K` labels"
  sentence is not rigorous (correction 5).

### Toy experiments T101/T211 (verified)

- Fixtures: T101 `(p,a,b,n,G)=(101,59,6,107,(78,4))`, T211
  `(211,166,158,227,(155,121))`; both nonsingular, `#E(F_p)=n` prime,
  `ord(G)=n` checked by the script. Curve nonsingularity is not explicitly
  asserted in the script, but holds for both fixtures.
- Rerun: `sparse_rational_agreement_toy.py` completed in **18.9 s**
  (output/doc ~22 s), and its output matched
  `sparse_rational_agreement_output.txt` **line-for-line except elapsed-time
  values**; all internal assertions passed.
- Direct difference checks (`check_difference_bound`) use the correct
  nonwrap/wrap split, assert `zplus,zminus<=2D` and `r(h)<=4D`, and the table
  entries match output: T101 `D=2,K=7,r=3,zeros 4/4`; T101 `L(3),K=8,r=2,
  zeros 4/4`; T101 Möbius `D=2,K=9,r=3,zeros 4/4`; T211 `x^4` `D=8,K=8,
  r=2,zeros 4/4`; T211 `L(3),K=10,r=2,zeros 6/6`; T211 Möbius `D=2,K=10,
  r=2,zeros 4/4`. Attainment of `2D` on affine points is genuine (the loop
  excludes points with target `O`, so the counts are lower bounds on the full
  divisor zero count; equality `=2D` certifies the full bound is attained).
- Exhaustive-family maxima, permutation means/quantiles/maxima and p-values
  match output: T101 `a x^d+b` per-`d` maxima `7,6,6,7,6`, family-wise null
  `7.51/9/9, p=0.990`; T211 `7,7,7,8,8,8,7`, null `8.30/9/10, p=0.970`;
  `L(3[O])` T101 `8` vs null `8.84`, `p=1.000`; T211 `10` vs `10.00`,
  `p=0.808`; Möbius T101 `9` vs `8.79,p=0.654`; T211 `10` vs `9.96,p=0.846`.
- Sampling: 600 functions per `D` per family; true means `1.00–1.21`, matching
  `Bin(N,1/p)` means `1.0495` (T101) and `1.0711` (T211). D=5 histograms match
  output and binomial expected counts (`203,240,101,45,7,3,1,0` vs
  `209,222,116,40,10,2,0,0` on T101 `L(D[O])`, etc.). Null means `5.10–5.57`,
  max `6–9`, true p-values `0.097–1.000`; the one nominal `p≈0.10` is T211
  `L(3)`, among 28 tests, with true max 7 below null max 8.
- Interpolation: L means `D+~1` (T101 D5 `5.96/9`, D8 `8.84/11`; etc.),
  ratio means `2D-1+~1` (T101 D5 `9.78/13`, D8 `15.68/19`; T211 D5
  `10.02/13`, D8 `15.85/18`), matching output. Target maxima 13 and 17,
  bounds 46 and 80, `n^{2/3}=22.5/37.2`, and moduli thresholds 20/29 all
  match.
- Minor numerical wording in §4.3 (correction 6): true sample maxima are
  `4–7` (not `5–7`) because T211 ratio at `D=2,7` is 4; null means reach
  `5.57` (not `5.5`); "true maxima lie inside permutation ranges" is false
  for T211 ratio `D=8` (true 18 below null range 19–20, as the parenthetical
  itself shows), and T211 `L(D[O])` `D=4` is above its null range 7–9
  (`p=0.14`). The overall "no systematic excess" conclusion is unaffected.
- Caveats in the note are accurate: these are known-label diagnostics, the
  exhaustive search covers only restricted families, 13/17 are interpolation
  slice maxima (not exhaustive over full `Rat_D`), and no target-dependent
  cost accounting is met.

## Errors / corrections

1. **§3.4 inversion claim is false as stated.** The zero count on
   `F(P)=f(P)+f(-P)-n` assumes `F` is a nonzero rational function; `F` can be
   identically zero. Explicit counterexample within all main hypotheses:
   `p=23`, `E: y^2=x^3+19x+9` (`4a^3+27b^2 ≡ 22 !=0`), `#E(F_23)=31` prime,
   `G=(0,20)`, `n=31 != p`, `D=3 < 2n`. Take `f(P)=y+4 in L(3[O])`
   (`c=n/2 mod p = 4`). Then
   `F(P)=(y+4)+(-y+4)-31 = -23 = 0` identically in `F_23`. The agreement set
   on `k=1..30` is `A={1,9,13,15,16,18,22,30}` (`K=8`), and `-A=A`;
   `|A ∩ (-A)|=8 > 2D=6` (4 pairs `> D=3`). The main divisor bound still
   holds (`K=8 <= (1+sqrt(1+16*3*30))/2 ≈ 19.48`). Correction: require the
   relevant difference/sum function to be nonzero; if `F≡0`, then
   `f(P)+f(-P)=n`, so `A_f` is automatically inversion-symmetric and the
   general divisor bound (not `2D`) is all that follows. The same
   identically-zero caveat applies to each reflection branch.
2. **§3.4 reflection constant sign.** For reflection `P -> [t]G-P` and
   `k in A_f`, `[t]G-P_k` labels are `t-k` if `k<=t`, but `t-k+n` if `k>t`.
   The sum of labels is therefore `t` or **`t+n mod p`**, not `t` or `t-n`.
   (At `t=0` this gives `n`, consistent with the earlier `f(P)+f(-P)-n=0`.)
3. **§3.1 energy algebra typo.** From `E <= (4D+1)K^2` and `E >= K^4/n` one
   gets `K^2 <= (4D+1)n`, equivalently `K^2/n <= 4D+1`, not
   `K^2 <= 4D + O(DK^2/n)` as printed. The printed inequality is dimensionally
   false at `K~sqrt(Dn)`.
4. **§3.1 random-set maximum heuristic.** For `n` random shifts with mean
   `~4D`, the typical maximum of Poisson/Binomial fluctuations is
   `4D + O(sqrt(D log n))`, not `4D log n` (the latter is only a crude
   upper-bound scale). The qualitative rigidity point (near-extremal sets must
   have all `r(h)` within a tiny slack of `4D`) remains valid.
5. **§3.2 parallelogram statement is wrong as written.** Directly zero-counting
   `Δ_{h1}Δ_{h2}f` for all `(h1,h2) in Z/n^2` gives additive energy
   `E(A) <= 4D n^2 + O(K^2)`, hence `K <= O(D^{1/4} n^{3/4})` (at
   `D=n^{1/3}`, `O(n^{5/6})`), a **worse exponent** than `n^{2/3}`, not "the
   same exponent with worse constants". Also the `O(nD2^r)` higher-difference
   count is explicitly only for non-wrapped APs; wrapped APs need the finite
   set of branch constants (still `O_r(nD)` for fixed `r`, but this should be
   stated), and identically-zero `Δ_h^r f` degeneracy needs
   `2^{r-1}D < 2n` (or constant lower differences handled as in §2), not just
   `D<2n`. The conclusion "no exponent improvement" is unaffected.
6. **§3.3 wording.** A zero divisor of `g_h` attaining degree `2D` is not
   "equal to its pole divisor"; it has the same degree and is linearly
   equivalent to it, so Abel gives equality of sums in `E`. Also `g_h` and
   `g_{h-n}` are constant shifts (`g_{h-n}=g_h+n`), not translates.
7. **§3.6 hidden-preprocessing claim is imprecise.** A function in `L(D[O])`
   has `D` parameters and a general element of `Rat_D` has `2D` parameters,
   so once agreement points/pole class are known, `O(D)` (or `O(2D)`)
   point-value labels generically suffice to interpolate—not `K=n^{2/3}`.
   Labels on known multiples `kG` are computable without DLP. What is
   expensive is *finding/selecting* a function with `K` unknown agreement
   points (or evaluating a dense function at `n/K` targets); the sentence
   asserting a `Theta(K)` label lower bound is not proved and should be
   softened.
8. **Minor §1/§4 wording.** The constant-bound paragraph assumes
   `#E(F_p)=n` without stating it (fixed by `n | #E(F_p)` plus Hasse);
   §4.3 ranges `5–7` and `5.1–5.5` should be `4–7` and `5.10–5.57`;
   "inside the permutation ranges" should be "inside or below" (one cell
   above, p=0.14). These do not affect any conclusion.

## Proved vs empirical vs open

- **Proved (unconditional under the stated smooth, `p != n` & `D<2n`, or
  anomalous `n=p` & `D<n`, prime-order, nonconstant hypotheses):**
  `|A_f ∩ (A_f-h)| <= 4D` (2D anomalous), `K(K-1)<=4D(n-1)`,
  `K<=2 sqrt(Dn)+O(1)` and `K=O(n^{2/3})` at `D=n^{1/3}`; constant-function
  bound `K<=2`; `dim L(D[O])=D` and the linear-constraint interpolation
  counts; Frobenius trace degree bound.
- **Heuristic / estimate (not proved):** random-label Poisson/Binomial
  baseline, union-bound threshold `K_rand(D)` (leading `~6D`), the
  no-second-moment/sharpening discussion, and the cost/preprocessing
  accounting.
- **Empirical only:** all T101/T211 exhaustive restricted-family, sampling,
  interpolation, permutation-control, histogram and direct-zero-check data
  (known labels, small fixtures, restricted/sampled functions). The zero
  counts are exact for the tested functions, not a search over all `Rat_D`.
- **Open:** sharpness/existence of functions with agreement materially above
  `Theta(D)` (especially near `sqrt(Dn)`), power-saving upper bounds, and
  efficient label-free construction/evaluation. No breakthrough or ECDLP
  claim is made, and none is supported by this note.

## Summary

The note's central mathematical claim—the elementary divisor bound at the
`D=n^{1/3}`, `K=O(n^{2/3})` scale—is sound, including wraparound, constants,
`n>p`, nonconstant increments, and the anomalous factor-2 case. The toy
diagnostics are reproducible and their reported numbers and permutation
controls match, with only minor range/wording slips. Corrections are needed
for the false inversion `2D` claim (concrete counterexample found), the
reflection constant sign, an energy inequality typo, the parallelogram
exponent statement, and the `Theta(K)`-labels preprocessing claim. These are
repairable auxiliary issues and do not alter the bottom line: the note is a
correct diagnostic/open-problem analysis, not an algorithm or breakthrough.
