# Adversarial audit — p-adic torsion-section digits (Idea 20 / Sec. 237)

**Audited:** `PADIC_TORSION_DIGITS_OPTION.md`, `padic_torsion_digits_toy.py`,
`padic_torsion_digits_output.txt`, `RESEARCH_LOG.md` Sec. 237 (16 Dec 2026).
This audit file is the only file created; existing files were not modified.
The toy was re-run directly to a temporary file and independently re-checked
with separate arithmetic, division-polynomial, Jacobian, fit, cocycle and
correlation code.

## Bottom line

**Sound negative result within its stated exploratory scope; the
negative/stopped verdict stands. No fatal math or implementation error was
found.** The Hensel/torsion construction, precision nesting, fit counts,
permutation controls, planted control, generator invariance, changed-lift
control, and the absence of any `O(n^(1/3))`/sub-rho/ECDLP claim all verify.
Independent exhaustive checks confirmed \(\psi_n(x(s(P)))=0\),
\([n]s(kG)=O\), and \(s(kG)=[k]s(G)\bmod p^m\) on all four fixtures. Several
documentation/precision corrections are required (one wrong count, one false
"all high digits change" statement, cost/memory misstatements, and
overbroad character/homomorphism wording), but none changes the verdict.

## Verified

- **Rerun and output reproduction.** Script exits 0; all 306 output lines
  match the captured output except the six timing lines. This machine reports
  in-process `0.775183 s` (captured `0.563767 s`) and wall `1.20 s` through
  PowerShell redirection; timings are machine/load dependent. Deterministic
  fields, including `124097` table bytes, match exactly.
- **Fixtures, curves and points.** Independent point counts and group checks
  give C1 `(p,a,b,n,m)=(11,1,6,13,2)`, C2 `(17,3,5,23,3)`, C3
  `(19,2,10,17,3)`, C4 `(31,1,23,29,3)`; discriminants `8,1,15,27` are
  nonzero mod `p`; traces `-1,-5,3,3` are nonzero (ordinary); `G` is the first
  point in sorted `(x,y)` order and has order `n` in each case. Code
  validation (prime `p,n`, discriminant, `len(pts)`, `[n]G=O`, point checks)
  is adequate; `pts` stores one representative per `±` pair, which is harmless
  for order/point checks.
- **Division polynomial and Hensel lift.** Independently computed
  \(\psi_n(x)\bmod p^m\) (standard recurrence in a polynomial pair ring) has
  degree `84,264,144,420 = (n^2-1)/2`, and exhaustive search over every
  \(x=x(P)+p\alpha\bmod p^m\) found **exactly one root** for every non-O
  point in every fixture, with unit derivative mod `p`; this root equals the
  printed `x(s(P))` in all 78 nonzero cases. Independent `y` Newton lifting,
  on-curve checks, reduction checks, and `t=-x/y mod p^m` checks all pass for
  every printed digit row (row `k=0` is the declared all-zero `O` row).
- **Torsion and homomorphism.** Independent Jacobian scalar multiplication
  confirms `[n]s(kG)=O mod p^m` for every `k=1..n-1`, and
  `[k]s(G)=s(kG) mod p^m` for all `k` (k=0 is `O=O`), on all four curves.
  Precision nesting holds: C2–C4 `m=3` lifts equal the unique `m=2` lifts mod
  `p^2`; an independent `m=3` lift for C1 also matches its printed `m=2` lift
  mod `p^2`.
- **No `k` in the lift/direct-Q path.** `lift_torsion(P,p,m,a,b,n)` depends
  only on public point coordinates and public curve parameters; it has no `k`
  parameter and `build_features`/`t` use only lifted coordinates. The orbit
  construction, target vectors, verification loops and the planted control
  use `k` offline/for testing; features of a row are not computed from `k`.
  The planted control intentionally uses `k` to plant `X1=k`.
- **Exact fit suite.** An independent reimplementation from the printed digits
  reproduces **100 non-vacuous tests (45 single + 55 multi, 4 vacuous
  skipped), 0 exact `F_n` fits, 0/100 `F_p` diagnostic fits**, and `97/100`
  full-rank tests. The three rank-deficient non-vacuous tests are
  `high[first3]:deg3` on C2 (`rankA=19,D_eff=20,rankAug=20`),
  `high[X]:deg3` on C3 (`8,10,9`), and `high:deg2` on C4 (`27,28,28`); all
  have `rankAug>rankA`, hence no fit. (C1's `high:deg2` is deduplicated into
  `high[first3]:deg2`, which explains 13 multi-feature tests on C1.)
- **Cocycle diagnostics.** Independent recomputation from the printed columns
  gives the reported nonzero-defect ranges (`123..144`, `444..478`,
  `194..250`, `724..778`), `Lambda=0` everywhere, rank exactly `n-2` for all
  33 digit columns, and 0 nonsplit derived cocycles. The cocycle-rank theorem
  citation is consistent with `COCYCLE_RANK_VERIFY.md`, and the carry cocycle
  does have `Lambda=1`.
- **Correlations and controls.** Independent Pearson recomputation matches
  all reported `r` values, including exact `r=0` for every `X_j`; rerun
  reproduces all permuted max-stat p-values/q-values. Planted control verifies
  independently: `X1=k` for all `k`, planted lift is on-curve/reduces
  correctly, is non-torsion by independent `[n]` Jacobian (and nonzero
  \(\psi_n\)), is non-homomorphic, has exact fits list
  `['single[X1]','high:linear','all:linear','high[X]:deg1','high[X]:deg2',
  'high[X]:deg3','high[first3]:deg2']`, `r=1.0000`, and permutation
  `p=1/2001`. Generator-change invariance is 8/8. Independent lifting of the
  changed curves `(a+p,b+2p)` reproduces all 78 lifts, all changed points
  (`12/12,22/22,16/16,28/28`), all high-digit column changes
  (`3/6,6/9,6/9,6/9`), homomorphism/Jacobian torsion 4/4, and 0 exact fits.
- **Formal mathematics.** Over \(\mathbb Z_p\), `p∤n` makes `E[n]` finite
  étale, reduction `E(Q_p)[n] -> E(F_p)[n]=E(F_p)` is an isomorphism, and
  `E_1` has no prime-to-`p` torsion. The formal logarithm for short
  Weierstrass actually begins `log_F(t)=t+(2a/5)t^5+(3b/7)t^7+...` (first
  nonlinearity degree 5, so the report's weaker `degree >= 4` bound is
  sufficient for `m<=3`). No `O(n^(1/3))`, sub-rho, or practical ECDLP claim
  appears anywhere; Sec. 237 faithfully summarizes the report and output.

## Corrections needed / overclaims

1. **Wrong total column count (§4.4, line 170).** "39 digit columns overall"
   is wrong: there are **33** digit columns across the four fixtures
   (`6+9+9+9`; 42 including the planted control, 45 if the 12 residue columns
   are also counted). The nominal `C2 T1` p-value is `49/2001 ≈ 0.0245`; the
   C2 within-fixture max-stat p-value is `398/2001 ≈ 0.1989`, and a simple
   Bonferroni over 33 columns gives `≈0.81`. It plainly does not survive
   correction; fix the count and state that "family-wise" is **within-fixture
   across digit columns**, not across the four fixtures, the 200 exact-fit
   diagnostics, or all tested families.
2. **"No heuristic or unproved assumption" (script docstring line 35) is an
   overclaim.** Arithmetic/lifting is exact, but the permutation correlations
   are finite-sample randomization controls under a label-exchangeability
   heuristic on deterministic orbit points, and the stopping verdict is an
   exploratory inference from four tiny curves, not a theorem. Also script
   output line 293 ("no homomorphic `F_n`-valued digit/cocycle exists") is
   **false as stated**: `E(Q_p)[n] ≅ Z/n` does have nonzero homomorphisms to
   `F_n` (e.g. `k mod n`), and nonsplit `F_n`-valued cocycles exist with
   scalar labels. What is true is that the tested coordinate-defined digit
   functions are not homomorphisms and no compact publicly evaluable
   nonsplit cocycle/extractor is constructed. The report's "additive
   character" wording (lines 64, 211) needs the same qualification: the
   `n`-unit argument rules out homomorphisms into `(Z_p,+)`, `(F_p,+)`, or
   `Q_p`-vector spaces (characteristic 0/`p`), **not** into `F_n` or roots of
   unity. Reword to "no tested/publicly evaluable coordinate homomorphism or
   additive character into characteristic-0/`F_p` targets."
3. **Cocycle "obstruction verified" framing (Verdict item 4, §4.5).** For
   *any* single-point `d(0)=0`, `delta_d` is automatically a split coboundary
   with `Lambda=0`; moreover row 0 zero and zero column sums automatically
   give `rank ≤ n-2`, so "0 nonsplit derived cocycles" is tautological, not
   independent evidence about the torsion section. The observed rank exactly
   `n-2` and nonzero defects are empirical (nonlinearity/rank), but a split
   defect is not an obstruction. Reword "Cocycle obstruction verified" to
   "cocycle defect identity checked; digits are nonlinear and split as
   expected" and retain §2.2's honest telescope explanation.
4. **"All high p-adic digits change" (line 39) is false literally.** Every
   lifted point changes and every high-digit **column** differs somewhere
   (line 194's statement is correct), but individual high-digit entries do
   coincide between the two curve lifts: unchanged high-digit entries are
   `4/36` (C1), `4/132` (C2), `12/96` (C3), `8/168` (C4) (e.g. C3 `k=5,Y2=0`
   in both). Change line 39 to "the high-digit tables change; all lifted
   points and all high-digit columns differ (individual entries can
   coincide)." Also line 39 cites the changed-lift control in **Sec. 4.4**;
   it is in **Sec. 4.6**.
5. **Cost / memory table errors (§5, lines 204–209).**
   - Line 204 says "`O(n)` total for all `n` orbit points offline"; this
     should be **`O(n^2)` ring ops total** (`n` lifts × `O(n)` per lift),
     consistent with the next row and the script's own cost text.
   - `eval_psi_n_dual` stores a `psi` array of length `n+1` of 4-residue
     ring elements, so the toy's **workspace** is `O(n)` ring elements, not
     `O(m)`; `O(m)` positions is only the stored digit/residue result per
     point.
   - `124,097 bytes` is a repeated-reference `deep_size` sum: `feat["lifts"]`
     re-references the lift tuples already counted via `lifts`, and shared
     small-int/digit objects are counted once per reference. Deduplicating by
     object id gives `57,318 bytes` reachable total (still not RSS). Report it
     as a deterministic `sys.getsizeof` reference sum, not memory footprint.
   - The planted correlation is not timed into `timings["corr"]`, so "~0.18 s
     total" excludes it. The `0.733704 s` wall figure is not in the output and
     varies with launcher/load (audit wall `1.20 s`); the report should rely on
     the in-process figure with its variability caveat.
6. **Precision / formal-log wording.** The script's Hensel-uniqueness loop
   checks only `G` (`pts_k[1]`), not all `P` as lines 100/124 suggest; this
   audit's exhaustive root search confirms uniqueness for all `P` anyway.
   Nesting is run only for C2–C4 (`m=3`); C1 has no `m=3` lift in the script
   (independently confirmed here). Clarify line 211 accordingly. The printed
   "formal-log check" is only a restatement of `gcd(n,p)=1`, not a numerical
   log. Also `log_F` is defined on `E_1` (kernel of reduction), whereas
   `s(P)∉E_1` for `P≠O`: the direct `n`-unit homomorphism argument covers
   `s(P)`; heights are quadratic (not homomorphisms) and the local Néron
   height of `s(P)∈E_0` vanishes, while the Weil pairing on the cyclic
   `E(Q_p)[n]` is trivial because it is alternating. Fix this exposition so
   it does not imply `log_F(s(P))` is evaluated.
7. **Fit-suite / scope wording.** Line 102's "linear/quadratic/cubic in high
   digits" is imprecise: the suite has `high:linear`, `high:deg2` (deduped on
   C1), per-coordinate high degrees 1–3, first-three high degrees 2–3,
   `all:linear`, and `res:linear`; there is no all-high cubic design (it would
   be vacuous). "plus `k` as target" (line 9) should read "with `k` as
   target." The statement that absence of a fitted relation means "no public
   scalar extraction" (line 196) and "for every `m` ... no additive character"
   (line 211) must be restricted to the tested families/precision and the
   characteristic-0/`F_p` targets above. Note the all-zero `O` row imposes
   zero constant term in fits; independent reruns excluding `O` still give 0
   fits (C4 `high:deg2` becomes vacuous with 28 rows/28 monomials).

## Statistical / scope caveats

Four fixed curves with `n=13..29` (only 12–28 non-O rows) and polynomial
degree at most 3 give low statistical power; Pearson `r` detects only linear
association (`X` digits are exactly `r=0` by `x(-P)=x(P)` symmetry, not
independence), and the permutation p-values are per-fixture randomization
controls, not evidence over a distribution of curves. Exact fit tests cover
only the listed finite feature families; zero fits is an empirical negative
for simple extractors, not an impossibility theorem for arbitrary
high-degree/non-polynomial functions on larger curves or higher precision.
The abstract obstruction is correct for characteristic-0/`F_p` additive
invariants, but the appropriate conclusion is the stated stopping rule:
no cheap tested scalar extractor was found, and no ECDLP improvement is
claimed. These caveats should accompany any circulation of the negative
result.

## Audit verdict

**Pass with corrections.** The verified math/implementation supports the
negative result for simple p-adic torsion-digit extraction and the stopping
verdict; corrections 1–7 are wording/accounting/scope fixes and do not affect
the zero-fit/zero-correlation/control outcomes or create any
`O(n^(1/3))`/sub-rho/ECDLP claim.

**File:** `PADIC_TORSION_DIGITS_AUDIT.md`
