# Mixed-characteristic Euclidean-word scalar-representation diagnostic

Code: `euclidean_word_repr_toy.py` · deterministic output:
`euclidean_word_repr_output.txt` (seed constants `20261215`; runtime about
`12 s`, well under the `60 s` cap). Existing workspace files were read only;
new files are this note, the script, and its output. This is a diagnostic
following Priority 2 of `CODEX_NEXT_IDEAS_3.md`, not an algorithm or ECDLP
candidate.

**Verdict (negative stopping).** On the six existing prime-order fixtures
`T101,T211,T1009,T2003,T3001,T4001`, all six pre-registered Euclidean-word
feature families `A`–`F` and their full fixed dictionary `UNION` fail exact
consistency over `F_n`: **42/42 family/fixture cases are inconsistent**
(`rank([A|k]) = rank(A)+1`), and **0/6 UNION cases are consistent**. First
contradictory samples occur at random-rank scale (roughly the feature rank
plus one), held-out exact-match accuracy averages `0.004719` (max `0.037736`,
chance `1/n`), and random-permutation, negation-compatible,
doubling-cycle-preserving and generator-change controls match the actual
behaviour. Positive synthetic controls deliberately placed in the feature
span all pass with held-out accuracy `1.000000`. No compact inverse
representation, no bounded-state additive identity in the tested families,
and no `O(n^{1/3})` or ECDLP claim is made.

## 1. Pre-registered setup

For each curve point `P != O` with canonical integers `xhat,yhat in
{0,...,p-1}`, take the Euclidean quotient word of `(p,c)` (`p/c`), with the
explicit convention `c=0` -> empty word, zero statistics, indicator `1`.
Words give exact `GL2(Z)` identities `prod_i A(a_i) = [[p,*],[c,*]]`,
`A(a)=[[a,1],[1,0]]` (verified for all nonzero `c` by the earlier sanity
check; features use products mod `n`).

Features are evaluated modulo `n`; each family has `r = 2*m+1` features
(x-block, y-block, constant `1`). Fixed before looking at the results:

| Family | `r` | Per-coordinate statistics (for x and y) |
|---|---:|---|
| `A` quotient additive | 19 | length `ell`, `sum a_i`, alternating sum `sum (-1)^{i-1}a_i`, odd-quotient count, `sum a_i^2`, `max a_i`, first/last quotient, zero indicator |
| `B` length/runs | 29 | `ell`, number of equal-quotient runs, max/1/2/3 run counts, `sum runlen^2`, descents, ascents, equal adjacent pairs, counts of `a_i=1,2,>=3`, `ell mod 2` |
| `C` adjacent residues | 37 | counts of `a_i mod 2` (2), `mod 3` (3), adjacent pairs `mod 2` (4), adjacent pairs `mod 3` (9); fixed finite-window/state counts |
| `D` GL2(Z) products | 41 | all 4 entries of full product, prefix-2 product, sums of entries over all length-2 and length-3 contiguous subword products, sum over all prefix products |
| `E` Dedekind/modular/order stats | 21 | exact `12 p s(c,p) mod n`, inverse Dedekind `12 p s(c^{-1},p) mod n`, sum and sum of squares of nonzero Euclidean remainders, odd/even remainder counts, count `>p/2`, median remainder, Jacobi/Legendre symbol, zero indicator |
| `F` finite-state accumulator | 21 | fixed 8-state transitions `s <- (3s + a_i) mod 8`: visit counts of states `0..7`, final state, zero indicator |
| `UNION` | 163 | constant plus all nonconstant features of `A`–`F` (fixed full dictionary) |

No feature subset, coefficient, window or parameter was selected from data.
The `UNION` fit is the rigid full dictionary; on every fixture its rank is
`< n-1` (including `T101`, `rankA=87<n-1=106`), so its exact inconsistency
already rules out every subset/linear combination of these 163 features.

## 2. Fixtures and arithmetic validation

All six fixtures from the existing `linear_recurrence_scalar_seq_toy.py`
were revalidated: `p,n` prime, discriminant nonzero, `G` on curve, exact
point count `#E(F_p)=n`, `[n]G=O`, and repeated-addition orbit
`[1]G,...,[n-1]G` has `n-1` distinct nonzero points.

| Fixture | `p` | `a` | `b` | `n` | `G` |
|---|---:|---:|---:|---:|---|
| T101 | 101 | 59 | 6 | 107 | (78,4) |
| T211 | 211 | 166 | 158 | 227 | (155,121) |
| T1009 | 1009 | 1 | 14 | 1013 | (0,425) |
| T2003 | 2003 | 896 | 1219 | 2039 | (1,46) |
| T3001 | 3001 | 1159 | 1467 | 3019 | (1,714) |
| T4001 | 4001 | 2763 | 1486 | 3917 | (3,1329) |

Full-orbit enumeration and all feature extraction are diagnostic/toy only;
no preprocessing shortcut or label-free construction is claimed. The
script computes exact incremental Gaussian elimination over `F_n` and full
feature-matrix ranks (`rankA_full`), so all rank/inconsistency statements are
exact finite computations.

## 3. Positive synthetic controls

Targets were constructed as `y(P)=c*^T Phi(P) mod n` inside the
pre-registered feature space and passed through the identical full-orbit,
train/test and held-out routines:

| Control | Fixture | Family | `r` | Full consistent | Full rank | Train consistent | Held-out exact accuracy |
|---|---|---|---:|---|---:|---|---:|
| P1 dense-A | T101 | A | 19 | True | 18 | True | 1.000000 |
| P2 sparse-UNION (3 named features) | T211 | UNION | 163 | True | 113 | True | 1.000000 |
| P3 dense y-direction UNION | T1009 | UNION | 163 | True | 116 | True | 1.000000 |

All three pass (suite verdict `PASS`); the diagnostic detects exact additive
representations and generalizes when the target genuinely lies in the
feature span.

## 4. Actual-label measurements

Main run: exact consistency in natural scalar order `k=1..n-1`; train/test
is a fixed deterministic 50/50 shuffle (`seed 20261215 + p`). `rankA_full`
is the exact rank of the full feature matrix over `F_n`; `rankAug_full` is
`rankA_full+1` exactly when inconsistent. First contradiction is 1-based;
`indep_rows` is the rank accumulated before the contradiction sample.

| Fixture | Fam | `r` | `rankA` | `rankAug` | consistent | first contra | indep rows | train rank | held-out acc |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|
| T101 | A | 19 | 18 | 19 | False | 19 | 18 | 17 | 0.018868 |
| T101 | B | 29 | 21 | 22 | False | 20 | 19 | 19 | 0.018868 |
| T101 | C | 37 | 32 | 33 | False | 33 | 32 | 31 | 0.000000 |
| T101 | D | 41 | 31 | 32 | False | 31 | 30 | 29 | 0.037736 |
| T101 | E | 21 | 18 | 19 | False | 19 | 18 | 17 | 0.000000 |
| T101 | F | 21 | 20 | 21 | False | 21 | 20 | 19 | 0.000000 |
| T101 | UNION | 163 | 87 | 88 | False | 59 | 58 | 48 | 0.018868 |
| T211 | A | 19 | 17 | 18 | False | 18 | 17 | 17 | 0.000000 |
| T211 | B | 29 | 21 | 22 | False | 18 | 17 | 18 | 0.000000 |
| T211 | C | 37 | 31 | 32 | False | 32 | 31 | 31 | 0.035398 |
| T211 | D | 41 | 31 | 32 | False | 30 | 29 | 30 | 0.000000 |
| T211 | E | 21 | 17 | 18 | False | 18 | 17 | 17 | 0.008850 |
| T211 | F | 21 | 19 | 20 | False | 20 | 19 | 19 | 0.026549 |
| T211 | UNION | 163 | 113 | 114 | False | 114 | 113 | 62 | 0.017699 |
| T1009 | A | 19 | 18 | 19 | False | 19 | 18 | 17 | 0.000000 |
| T1009 | B | 29 | 24 | 25 | False | 22 | 21 | 19 | 0.003953 |
| T1009 | C | 37 | 32 | 33 | False | 33 | 32 | 31 | 0.000000 |
| T1009 | D | 41 | 32 | 33 | False | 31 | 30 | 29 | 0.000000 |
| T1009 | E | 21 | 18 | 19 | False | 19 | 18 | 17 | 0.000000 |
| T1009 | F | 21 | 20 | 21 | False | 21 | 20 | 19 | 0.000000 |
| T1009 | UNION | 163 | 116 | 117 | False | 115 | 114 | 113 | 0.001976 |
| T2003 | A | 19 | 17 | 18 | False | 18 | 17 | 17 | 0.000981 |
| T2003 | B | 29 | 23 | 24 | False | 19 | 18 | 20 | 0.000000 |
| T2003 | C | 37 | 31 | 32 | False | 32 | 31 | 31 | 0.000000 |
| T2003 | D | 41 | 31 | 32 | False | 31 | 30 | 29 | 0.000981 |
| T2003 | E | 21 | 17 | 18 | False | 18 | 17 | 17 | 0.001963 |
| T2003 | F | 21 | 19 | 20 | False | 20 | 19 | 19 | 0.000000 |
| T2003 | UNION | 163 | 115 | 116 | False | 115 | 114 | 112 | 0.000000 |
| T3001 | A | 19 | 17 | 18 | False | 18 | 17 | 17 | 0.000000 |
| T3001 | B | 29 | 23 | 24 | False | 21 | 20 | 21 | 0.000000 |
| T3001 | C | 37 | 31 | 32 | False | 31 | 30 | 31 | 0.001325 |
| T3001 | D | 41 | 30 | 31 | False | 31 | 30 | 29 | 0.000000 |
| T3001 | E | 21 | 17 | 18 | False | 18 | 17 | 17 | 0.001325 |
| T3001 | F | 21 | 19 | 20 | False | 20 | 19 | 19 | 0.000000 |
| T3001 | UNION | 163 | 114 | 115 | False | 115 | 114 | 112 | 0.001325 |
| T4001 | A | 19 | 17 | 18 | False | 18 | 17 | 17 | 0.000000 |
| T4001 | B | 29 | 23 | 24 | False | 20 | 19 | 18 | 0.001021 |
| T4001 | C | 37 | 31 | 32 | False | 32 | 31 | 31 | 0.000000 |
| T4001 | D | 41 | 29 | 30 | False | 30 | 29 | 29 | 0.000000 |
| T4001 | E | 21 | 17 | 18 | False | 18 | 17 | 17 | 0.000511 |
| T4001 | F | 21 | 19 | 20 | False | 20 | 19 | 19 | 0.000000 |
| T4001 | UNION | 163 | 113 | 114 | False | 114 | 113 | 111 | 0.000000 |

Summary:

* **42/42 family/fixture cases inconsistent**, including `UNION` on all six
  fixtures (`0/6` consistent); rank augmented exceeds rank feature by one in
  every case.
* Structural feature dependencies are real (e.g. `A` rank `17–18` for `r=19`,
  `C` rank `31–32` for `r=37`, `UNION` rank `87–116` for `r=163`), but in
  every case a handful of independent samples already produces a full-rank
  contradiction. Contradiction never waits for a high-dimensional feature
  space or for rare features.
* `T101` has `N=106 < r_UNION=163`, but `rankA_full=87<N`, so the full-orbit
  contradiction remains a valid certificate for the whole union span; held-out
  accuracy on the fixed train/test split is chance.
* Held-out exact-match accuracy across all actual cases: mean `0.004719`,
  max `0.037736` (the latter is `2/53` on tiny T101, a normal binomial tail),
  versus chance `1/n` (`0.00935` to `0.000255`); no reproducible out-of-sample
  compression.

## 5. Controls

Controls keep point features and the train/test point split fixed and replace
the target labels (details and all rows in output). On `T101,T211,T1009`:

* `RAND`: independent uniform random permutation of `{1,...,n-1}`.
* `NEG`: random relabeling preserving negation pairing `k <-> n-k`
  (`P <-> -P`).
* `CYC`: random relabeling commuting with doubling `k -> 2k mod n`
  (constructed by permuting doubling cycles of equal length and rotating each
  cycle; asserted `phi(2k)=2phi(k)` and bijectivity).
* `GEN`: generator change `G'=[g]G`, `g in {2,7}`, points `[j]G'` with labels
  `j` (so the sampled scalar-index point set changes).

For every family and control fixture, actual first-contradiction sample and
independent-row count equal the random/negation/cycle control values except
for occasional ±1 shifts in `GEN` caused by the different point ordering
(e.g. T101 A actual `19/18` vs GEN mean `18.0/17.0`; T1009 B actual
`22/21` vs GEN `19.5/18.5`). Held-out accuracies of actual and all controls
remain at chance scale (e.g. T1009 family A actual `0.000000`, RAND
`0.001318`, NEG `0.000000`, CYC `0.002635`, GEN `0.001976`; T211 UNION actual
`0.017699`, RAND/NEG `0.005900`, CYC `0.017699`, GEN `0.000000`). Note that
for a fixed point set, scaling all targets by `g^{-1} mod n` preserves linear
consistency mathematically; the `GEN` test changes the generator-indexed
training sample order and still shows no advantage.

## 6. Cost accounting, dictionary search, and stopping rule

* **Feature evaluation / sample construction:** each Euclidean word has
  `O(log p)` quotients; evaluating all `r` statistics costs `O(r + log p)`
  arithmetic per point (Dedekind reciprocity is `O(log p)` exact rational
  steps). With `S` labeled samples, feature construction is `O(S r log p)`
  (and `O(Sr)` storage for the matrix).
* **Dense fitting/elimination over `F_n`:** `O(S r^2 + r^3)` field operations,
  `O(S r)` storage. With `S = Theta(r)` this is `O(r^3)`; within the
  cube-root target budget `r <= n^{1/9+o(1)}`. With fast linear algebra
  exponent `omega = 2.371`, the threshold improves to
  `r <= n^{1/(3 omega)+o(1)} = n^{0.1406...+o(1)}`. On these toy fixtures
  `n^{1/9}` is `1.68–2.51` and `n^{1/(3 omega)}` is `1.93–3.20`, while even
  the smallest tested family has `r=19` and fails exact consistency at
  sample `18–19`; asymptotic fixed-`r` families are only inside the threshold
  for sufficiently large `n`, but the stopping test already rejects them.
* **Dictionary search:** if a representation uses an unknown support of size
  `s` among `R` dictionary features, exhaustive support discovery costs
  `C(R,s)` independent fits (`O(S r^2+r^3)` each), and sparse-recovery or
  feature-selection work must be charged explicitly. Here testing the full
  pre-registered `UNION` space was rigid; its exact inconsistency rules out
  every subset/linear combination of its `R=163` features on every fixture,
  so no support search is needed for the negative certificate. A positive
  claim would need a compact label-free construction and an executable
  recovery test, neither of which exists.
* **Bounded-state exact identities:** family `F` tests additive statistics of
  a fixed 8-state quotient-residue accumulator, and family `C` tests
  fixed-window mod-2/mod-3 transition counts; both are inconsistent. This
  does not rule out arbitrary unknown bounded-state transducers or unlisted
  arithmetic statistics, which remain outside the tested family.

**Stopping verdict.** The pre-registered stopping rule (“full-rank
inconsistency / rank growth matching randomized labels”) is met on all six
fixtures for all six families and the full union dictionary. Close these
Euclidean-word additive/modular-symbol finite-state families as negative
structural diagnostics. No `O(n^{1/3})` algorithm, no speedup over generic
ECDLP methods, and no practical prime-field ECDLP claim follows.

## 7. Files and reproducibility

* `euclidean_word_repr_toy.py` — self-contained diagnostic script
  (`python euclidean_word_repr_toy.py`; deterministic seeds; ~12 s wall,
  well under 60 s).
* `euclidean_word_repr_output.txt` — captured complete output (all family
  definitions, fixture validation, positive controls, main table, controls,
  cost thresholds, verdict; only timing numbers vary across runs).
* `EUCLIDEAN_WORD_REPRESENTATION_OPTION.md` — this note.

Existing workspace files were not modified.
