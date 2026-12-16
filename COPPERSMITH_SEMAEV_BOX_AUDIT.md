# Independent adversarial audit: Coppersmith/Semaev box toy

Audited read-only:

- `coppersmith_semaev_box_toy.py`
- `coppersmith_semaev_box_output.txt`
- `COPPERSMITH_SEMAEV_BOX_TOY.md`

Checks were bounded inline Python/SymPy runs (validation LLL ~1–3 s; T1009 M=2,3
~2.6 s; exact determinant/point-count checks <2 s). No existing file was
modified. The output file is UTF-16LE; decoded text matches the doc tables.

## Verdict

**PASS with minor wording/robustness caveats.** No fatal mathematical or code
error was found. The lattice construction, triangularity, modular vanishing,
Howgrave-Graham threshold, validation recovery, T1009 fixtures/results, and
determinant-bound formulas all check out. Remaining issues are small
overstatements/imprecisions and one latent input-validation bug, listed below.
The objective is unchanged: this is a lattice component test only, with no
`n^{1/3}` or sub-rho algorithm.

## 1. Lattice construction — verified

For `M>=1`, `D_j=(M+1)d_j-1`, `mu_j in [0,D_j]`,
`i(mu)=min_j floor(mu_j/d_j)`:

- `floor(mu_j/d_j) <= floor(((M+1)d_j-1)/d_j) = M`, so `0 <= i <= M`.
- `alpha = mu - i(mu)beta >= 0` componentwise because
  `i <= floor(mu_j/d_j)` for every `j`.
- Every monomial of `x^alpha f^i` lies in the box: since `f` has componentwise
  degree `<= beta`, exponents satisfy `alpha + i*e <= alpha + i*beta = mu`.
- The coefficient of `x^mu` in `x^alpha f^i` is `c_beta^i`, nonzero when the
  leading coefficient `c_beta != 0 mod p` (for `S3`, `c_(2,2)=1`). Thus the
  basis is triangular with diagonal entries `p^(M-i) X^(sum mu)`, and the
  code's `beta in f` check enforces the nonzero-top requirement for this toy.
- Each row polynomial is divisible by `p^(M-i) * f(x)^i`, so at any root
  `f(x0) = 0 mod p` it vanishes `mod p^M`.
- Column scaling `X^(sum mu)` and the Howgrave-Graham test are correct: if the
  scaled reduced vector has norm `< p^M/sqrt(N)`, the unscaled integer
  polynomial `g` has
  `|g(x0)| <= sum |c_e| X^(sum e) <= sqrt(N)||v|| < p^M`, and `p^M | g(x0)`
  because `g` is an integer combination of rows; hence `g(x0)=0` over `Z`
  for `|x_i|<=X`.
- Exact check on the validation lattice (`p=1e9+7`, `M=2`, `X=4`, `N=36`):
  triangular top coefficient `p^(M-i)` on every row, all 36 rows vanish
  `mod p^2` at `(1,2)`, `Ep/N=13/9=1.4444`, `EX/N=5`, and the computed
  `36x36` determinant equals `p^Ep X^EX` exactly.

## 2. Validation instance (`p=1,000,000,007`) — verified

- Curve `y^2=x^3+192800x+999822335` (`b = -177672 mod p`; doc value is now
  correct) is smooth (`disc != 0 mod p`).
- `P=(1,123)`, `Q=(2,456)` lie on it; `P+Q` has `x=110886`, so `T=110886`.
- `S3(1,2,T)=0 mod p`; top coefficient `c_(2,2)=1`; polynomial is symmetric
  in `x1,x2`.
- Reproduced output: `N=36`, threshold `1.667e17`, min reduced norm
  `2.887e15`, 34/36 rows below threshold, all 34 vanish at the planted root,
  shortest polynomial degree 10 with 36 terms. Doc matches.
- Recovery: first two short-polynomial resultant has degree 50 in `x1`;
  `ground_roots` gives `x1 in {1,2}`. Code checks gcd in `x2`, integer and
  `|coord|<=X`, and `f(r) == 0 mod p`. It returns `(2,1)`, the symmetric
  swap. Independent check: `f_Z(1,2)=f_Z(2,1)=3p`, and the first four reduced
  polynomials vanish exactly over `Z` at both `(1,2)` and `(2,1)`, so the
  symmetric recovery is genuine.
- The doc correctly labels this as a smooth-curve/Semaev-box test and **not** a
  prime-order DLP instance (group order not checked). No overstatement remains
  here.

## 3. T1009 finite-`M` instance — verified

- Independent point count: `#E(F_1009)=1013`, which is prime; curve
  `y^2=x^3+x+14` is smooth. Thus "prime-order" / `n=1013` is genuine.
- `P=(1,4)`, `Q=(2,348)` on curve, `x(P+Q)=280=T`, and `(1,2)` is an
  `S3 mod p` root.
- Reproduced table values:
  - `M=2`: `N=36`, threshold `1.697e5`, min norm `7.813e5`, 0 short rows.
  - `M=3`: `N=64`, threshold `1.284e8`, min norm `5.980e8`, 0 short rows.
  Doc matches; `try_recover=False` and doc make no root-recovered claim
  ("actual root is not certified"), which is accurate. The planted root is
  small only in the absolute sense; finite-`M` LLL did not certify it.

## 4. Determinant / LLL-bound formula — verified

Diagonal entries give
`det = p^Ep X^EX`, `Ep=sum_mu (M-i(mu))`, `EX=sum_mu sum(mu)`.
`det^(1/N) < p^M` is exactly
`X^(EX/N) p^(Ep/N) < p^M`, equivalently `log_p X < (M - Ep/N)/(EX/N)`.

Asymptotic box averages (`m` variables, `d=2^(m-1)`, side `L=(M+1)d`):

- Each `floor(mu_j/d)` is uniform on `{0,...,M}`, and
  `i(mu)=min_j floor(mu_j/d)` has
  `E[i]=sum_{r=1}^M r^m/(M+1)^m ~ M/(m+1)`.
- `Ep/N = M - E[i]`; `EX/N = m((M+1)d-1)/2 ~ m d M/2`.
- Therefore
  `log_p X -> [M/(m+1)]/[m d M/2] = 2/(m(m+1)d) = 2/(m(m+1)2^(m-1))
  = 1/(2^(m-2)m(m+1))`.
  The printed exponents `1/6, 1/24, 1/80, 1/240, 1/672` match exactly.

Exact finite-`M` rows (enumerated for `m=2,3,4 M=1`, `m=2,3 M=2,3`) match the
output and doc: dimensions `((M+1)d)^m`; `Ep/N, EX/N, exp` values are correct
(e.g. m=2 M=2: `N=36, Ep/N=13/9, EX/N=5, exp=1/9`; m=3 M=1: `N=512,
Ep/N=0.875, EX/N=10.5, exp=1/84`; m=4 M=1: `N=65536, Ep/N=0.9375, EX/N=30,
exp=0.0625/30=1/480`). Comparison `beta=1/(m+1)` is explicitly the
**free-oracle** re-optimised factor-base exponent; the plain non-oracle
requirement is even larger (`~1/m`), so the comparison is generous to the
lattice, not unfair.

Caveat already mostly disclosed: the condition is **determinant-only**. A real
LLL guarantee needs an exponential-in-`N` approximation factor and the
Howgrave-Graham `sqrt(N)` margin, so `det^(1/N) < p^M` is not sufficient for a
vector below `p^M/sqrt(N)`. The doc states LLL factor is ignored and labels the
table "determinant-only", so this is acceptable, but should not be cited as an
actual LLL feasibility theorem.

## 5. Accounting / scope — verified, with minor caveats

- Code performs only EC addition, `S3` construction, triangular lattice build,
  SymPy LLL, short-vector decoding/check, and resultant/gcd/`ground_roots`
  recovery. There is no relation collection, linear algebra over `F_n`, or full
  DLP implementation.
- S4 (`m=3, d=4`) dense box: dimension `512` at `M=1`, `1728` at `M=2`,
  `4096` at `M=3`; full LLL was **not** run. S5 (`m=4`) dense-box proxy
  dimensions `65536` at `M=1` and `331776` at `M=2` were not run. The doc
  notes actual `S5+` supports were assumed not full boxes; correction:
  `S5` (m=4) at fixed nonzero T is actually the full box (6561=9^4 over Z,
  includes top monomial), except T=0 has 5961; S6/S7 remain uncomputed; `m>=4`
  rows are dense-box proxies only. The revised docstring
  is consistent with the current validation instance; no stale `1000003` typo
  remains.
- No `n^{1/3}`, `n^{1/(m+1)}`, or sub-rho claim is made; objective remains
  explicitly unmet.

### Minor issues to note (none invalidate results)

1. **"large M is needed" is unsupported/misleading for T1009** (script
   docstring; doc section heading/flow). At `X=2`, the determinant-only bound
   is already satisfied at `M=2,3` (`p^(1/9)≈2.16`, `p^(1/8)≈2.37`) and even
   asymptotically `p^(1/6)≈3.17 > 2`. The T1009 miss is caused by the omitted
   LLL approximation factor / `sqrt(N)` threshold margin at tiny `N`
   (`det^(1/N)` is only ~2–4× below `p^M/sqrt(N)`), not by `X` exceeding the
   determinant bound. Increasing `M` enlarges `N` and the omitted exponential
   LLL factor; this experiment does not show that a larger feasible-`M` run
   would succeed. Main doc text ("actual root is not certified... larger M
   increases dimension") is defensible, but the "large M is needed" phrasing
   should be softened to "determinant bound is only asymptotic/optimistic and
   finite-M LLL did not certify the root".
2. **Limitations wording "S4/S5/S6/S7 ... dimension >512 at M=1"** is imprecise:
   S4 has exactly `512` at `M=1` (`>512` at `M=2`, `1728`); S5 has `65536` at
   `M=1`. Elsewhere the doc states the correct values; fix only the parenthetical
   if desired.
3. **Section heading "Determinant/LLL-bound scaling"**: the displayed bound is
   determinant-only (LLL factor and `sqrt(N)` ignored), as the body discloses;
   keep calling it "determinant-only bound" to avoid a reader treating it as a
   proven LLL norm bound.
4. **Latent code robustness bug in `point_for_x`**: if a supplied `y_hint` does
   not satisfy the curve, or no hint is passed for large `p`, it falls back to
   `for y in range(p)` — up to `10^9` iterations at the validation prime. All
   current large-`p` calls pass valid hints, so results are unaffected; a
   bounded check/error for large `p` would be safer.
