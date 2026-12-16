# Independent adversarial audit: ext3 balanced-arity toy and recent representation tests

Auditor: independent subagent. Scope: read-only audit of workspace files plus bounded
checks run from temp scripts outside the workspace (no existing files modified; this is
the only file created). Environment: Python 3.13.14, sympy/numpy available, no git.

## Bottom line

1. **ext3 core math/implementation is sound on its tested toy instances, and the
   q=3/5/7 end-to-end DLPs reproduce.** I independently reimplemented `F_{q^3}`
   arithmetic/EC law and confirmed the captured curve orders (37, 139, 349),
   `[n]G=O`, factor-base x-values, and alphas (7, 118, 89). Counts of attempts, rows,
   ranks, `qdim` ranges, and `[alpha]G=Q` reproduce. Brute force over `F_q^3` on all 13
   completed non-unit solves at q=3,5,7 confirmed the solver's `quotient_dim` equals the
   exact number of `F_q` solutions in every case.
2. **But the "specialized F4" positive result is much weaker than the note implies:**
   - Quotient-algebra solution extraction is **incomplete by construction and in fact
     missed most solutions** on several completed systems (e.g. q=7: 19 solutions,
     1 extracted, 18 missed, 10 of the missed ones in the factor base). `qdim > q`
     makes separation by a single `F_q`-linear form impossible by pigeonhole.
   - The printed "total solve time" **excludes solution extraction and sign filtering**
     (and curve search/target generation), contrary to `EXT3_BALANCED_SOLVER_TOY.md:60-62`.
     Measured extraction alone: 0.010 s (q=3), 0.689 s (q=5), 1.404 s (q=7); wall time
     exceeds printed solve total accordingly (q=7 wall 88.4 s vs printed 87.0 s in this run).
   - **A trivial direct enumeration baseline was not run or mentioned.** With factor-base
     x-values `Bf=2,4,4,6` for q=3,5,7,11, checking all factor-base triples/signs is
     `8*Bf^3 = 64, 512, 512, 1728` EC additions respectively (or evaluate `f4(x1,x2,x3,xR)`
     on `Bf^3 = 8,64,64,216` triples). q=11's "not completed (>180 s)" is therefore a
     **solver artifact**, not evidence of intrinsic family cost. The observed steep
     scaling is dominated by feeding degree-`q` Frobenius polynomials to an unoptimized
     sparse F4 solver, not a demonstrated Gaudry–Diem `q^{2-2/d}` implementation.
   - q=11 was externally killed after the header (`ext3_balanced_solver_output.txt` has
     only header); there is no internal global budget and no per-attempt stats. Reportingit as "not completed in budget" is literally honest but lacks this context.
3. Other artifacts are mostly internally consistent with their outputs. Concrete
   corrections: Semaev m=5/m=6 dense-support bounds are off by one arity
   (`9^5/17^6` should be `17^5/33^6`); special-families "sum-table keys = n for both
   curves" is false (J0_109 keys=117 < n=127; J0_67 keys=78=n-1) and its arity degree
   `2^{m-2}` should be `2^{m-1}` per variable; sum-indexing doc quotes timing speedups
   that do not match the committed output; theta m=3 ">180 s" is an external kill (the
   solver's 20 s limit is not checked inside a batch); several overstatements noted below.
4. **Overall objective status is unchanged: no practical non-Bernstein
   `O(n^{1/3})` prime-field algorithm, no independent review of one, and no
   cryptographic-scale estimate.** None of the audited notes establishes otherwise; all
   are tiny toys or negative representation/literature tests. The ext3 result is a
   verified tiny extension-field toy, **not** a prime-field/sub-rho result.

---

## 1. ext3 balanced solver (`ext3_balanced_solver_toy.py` / output / MD)

### Verified items

- **`F_{q^3}` arithmetic** (`ext3_balanced_solver_toy.py:30-190`): irreducible cubics
  `(1,2,0)`, `(1,1,0)`, `(1,1,0)`, `(1,4,0)` have no roots in `F_q`; slow multiply
  reduction modulo `x^3+c2 x^2+c1 x+c0` is correct; primitive-element log/antilog table
  and Tonelli–Shanks sqrt are standard. Independent reimplementation of `F_{q^3}`
  multiplication/EC law agreed on all captured fixtures: orders `n=37,139,349`,
  on-curve `G`, `[n]G=O`, and `fb` x-values `[0,1]`, `[0,2,3,4]`, `[1,2,5,6]`.
- **Curve order search** (`:228-286`): brute sum over all `Q=q^3` x-values with quadratic
  character is correct; captured curves q=3: `A=(1,0,1), B=(1,2,2)`, q=5:
  `A=(3,1,0), B=(3,4,4)`, q=7: `A=(4,3,2), B=(1,5,5)`. Note no explicit discriminant
  non-singularity check in `find_curve`; prime order `n>2q` makes singular cases
  negligible in practice.
- **Factor base**: `x in F_q`, `y=sqrt(x^3+Ax+B)` in `F_{q^3}`, retaining one sign per
  x-value; Bf = 2,4,4 (q=3,5,7) and 6 (q=11) as printed.
- **f4 resultant expansion** (`:339-381`): `f3` coefficients `c0,c1,c2` match the Semaev
  cubic in `f4_chain_scaling_toy.py`; the quadratic-resultant identity
  `Q=(a2 b0-a0 b2)^2-(a2 b1-a1 b2)(a1 b0-a0 b1)` is correct; splitting `f4` into three
  components in the `F_q` basis `1,t,t^2` is valid since the basis is independent.
- **Frobenius equations** (`:584-592`): `x_i^q - x_i = 0`, encoded as
  `{x_i^q:1, x_i:(q-1)%q}`; correct over `F_q`. They correctly restrict support to
  `F_q^3` solutions.
- **Sparse F4 + quotient algebra**: on every completed non-unit solve at q=3,5,7 (13
  systems), brute force over `F_q^3` gave exactly `quotient_dim` solutions (q=3: dims
  7,3,4 vs 7,3,4; q=5: 6,16,3,16,13 vs 6,16,3,16,13; q=7: 3,3,19,3,3 vs 3,3,19,3,3).
  Multiplication matrices via full reduction `nf_full` (`:447-468`) never raised
  "non-standard monomial", and every extracted tuple satisfied all equations and is a
  subset of the brute-force solution set. Thus the returned leading monomials/standard
  monomials are consistent with a genuine zero-dimensional quotient on these instances.
- **Sign filtering and relation rows** (`:600-631`): checks all 8 sign patterns by actual
  point addition, accepts `S=R` or `S=-R`, accumulates x-orbit log coefficients
  (`+= sg mod n`) and moves `-sigma*v` onto the `alpha` column with RHS `sigma*u`;
  correct for `R=uG+vQ`, `Q=[alpha]G`. `f4_rank_solve` mod prime `n` is correct.
- **Independent verification** (`:647-650`): `alpha_rec == alpha` and `[alpha_rec]G=Q`
  uses the same arithmetic/EC code but is a direct check; my independent reimplementation
  produced the same Qpt arithmetic and confirmed `[n]G=O` and alpha values.
- **Reproducibility** (same seed `20261215`, current code):
  - q=3: attempts=4, rows=3, rank=3/3, qdim 3/7 avg4.7, alpha recovered=7. Wall
    ~0.15-0.23 s (timing varies), recorded 0.169 s.
  - q=5: attempts=5, rows=5, rank=5/5, qdim 3/16 avg10.8, alpha=118. Printed solve
    11.03-11.15 s vs recorded 10.953 s; wall including extraction ~11.7 s.
  - q=7: attempts=20, rows=5, rank=5/5, qdim 3/19 avg6.2, alpha=89. Printed solve
    87.0 s vs recorded 83.280 s; extraction 1.404 s; wall 88.4 s. Counts and qdims
    reproduce; only timings drift ~5%.
  - q=11: header reproduced previously only as far as curve `n=1279`, `fb x-values=6`;
    relation loop not completed (externally killed).

### Errors / corrections and required qualifications

1. **Solution extraction is incomplete and misses F_q solutions** (`:471-534`).
   - It tries at most 12 random forms, but stops after 4 trials whenever any solution
     was found (`:529-533`), and skips every eigenvalue with nullspace dim != 1
     (`:502-503`), i.e. every collision among solutions sharing the same linear-form
     value. `w` components are restricted to `1..q-1` (`:493`).
   - Measured misses: q=3 solve #0 qdim=7 extracted 3 (missing
     `(0,1,0),(1,0,0),(1,2,2),(2,1,2)`); q=3 solve #1 qdim=3 extracted 1; q=5 qdim=16
     extracted 3 (13 missed), qdim=16 extracted 1 (15 missed), qdim=13 extracted 1
     (12 missed); q=7 qdim=19 extracted 1 (18 missed, 10 factor-base solutions).
   - Structural reason: a single `F_q`-valued linear form cannot separate `d>q` distinct
     solutions (pigeonhole; q=3/5/7 all have cases `d>q`). Thus even unlimited random
     trials with this one-form/nullity-1 eigenvector method cannot extract all solutions
     in one pass. The toy still solved because every completed system happened to yield
     at least one extracted factor-base solution in these seeds, but attempts/relation
     yield are artificially worsened and there is no guarantee at larger q.
   - Multiple/zero eigenvalues: `lambda=0` is included in `range(q)`, singular
     `ML-lambda I` is handled by determinant/nullspace; repeated eigenvalues with
     geometric multiplicity >1 are skipped as stated. For non-reduced quotient rings the
     nullity-1 argument is only valid if the quotient is supported at distinct points
     with the eigenvector lifting the point value; not proven in code.
2. **Timing/accounting claim is wrong** (`EXT3_BALANCED_SOLVER_TOY.md:60-62`): "solution
   extraction and sign filtering counted in solve time". In code `dt` is computed right
   after `f4_solve` at `:594`, while `extract_solutions` (`:600`) and sign filtering
   (`:603-631`) happen afterwards and are never added to `solve_total`. Measured
   extraction alone adds 0.010 s / 0.689 s / 1.404 s for q=3/5/7; target scalar
   multiplications and curve/FB setup are also excluded. Matrix memory is only reported
   as per-batch row/column counts, not peak memory; no success-probability or expected
   attempt analysis is given (attempts 4,5,20 are single-run outcomes).
3. **"Frobenius-degree bottleneck" / scaling interpretation is confounded**
   (`EXT3_BALANCED_SOLVER_TOY.md:53-59`, `RESEARCH_LOG.md` §44). Adding `x_i^q-x_i`
   introduces dense degree-`q` leading terms; the F4 solver's cost growth from q=3 to 7
   is a Groebner-basis cost, not a lower bound for the family-specific relation problem.
   A finite-grid/ factor-base triple enumeration is trivial at these sizes (at q=11,
   `Bf^3=216` triples, `8*Bf^3=1728` additions; at q=7 only 64 triples), and was not
   benchmarked. The q=11 noncompletion (>180 s external kill, only header printed) is
   therefore not evidence that the underlying decomposition/relation search is hard; it
   only shows this particular F4 encoding is slow. Three tiny points `n=37,139,349`
   cannot confirm or refute Gaudry–Diem `q^{2-2/d}` scaling; no cryptographic-scale
   estimate exists. Generalizing "not constant-field-op" to "family-specific q-dependent
   cost" is at best a statement about this solver.
4. **q=11 honesty**: the note states "not completed (>180 s total)" and does not claim a
   solved q=11 result, so it is not falsely reported as success. However the script has
   no total-time check (`main` simply loops q=3,5,7,11, `:687-690`); the stop was an
   external kill. The output contains no attempt count, no F4 stats, and no evidence of
   how far q=11 progressed. This should be reported as "externally killed after
   constructing curve/factor base; no solve or timeout statistics", alongside the trivial
   enumeration baseline above.
5. **Verdict wording**: "concrete positive family-specific toy advance" is defensible only
   as "a tiny end-to-end extension-field toy DLP using an off-the-shelf F4 solver plus
   Frobenius equations"; it is not evidence of an efficient representation, because the
   solver's own extraction is incomplete, direct enumeration beats it by orders of
   magnitude at q>=5, and the problem size is `n<=349`. It does not transfer to prime
   fields (proper subfield `F_q ⊂ F_{q^3}` and coordinate restriction are essential).

---

## 2. Other representation / tradeoff artifacts

### Theta incidence (`theta_incidence_toy.py`, `theta_incidence_m2_toy.py`, outputs, MD)

Verified:
- `p=41, lambda=3`: theta equations have **48** projective points, smooth (Jacobian
  rank 2 at all points), chart `X2=1` has 48 points, 24 distinct `X1` values, 16 values
  with >=2 points (independently checked).
- m=2 output matches `THETA_INCIDENCE_TOY.md:39-40`: reachable T=(11,1,1,27) truth True
  qdim 2 unit False rows 412 maxcols 239 basis 59 time 0.998 s; nonreach
  T=(38,38,1,8) truth False unit True rows 242 maxcols 236 basis 58 time 0.605 s.
  Variables 6 coords + z =7; equations 2*3+1 det+1 distinct=8 (MD line 32-35's "(4+2)"
  is just a confusing way to count per-point curve+L_S equations).
- m=3 construction line matches output: 12 vars, 13 eqs, max terms 24, B=2
  `S=[32,38]`; truth coplanarity is enumerated over distinct triples, matching the
  Rabinowitsch distinctness constraints.

Corrections/caveats:
- **m=3 timeout is an external kill, not a solver-reported timeout.** `theta_incidence_toy.py:240`
  calls `f4_solve(..., time_limit=20.0)`, but `f4_solve` checks its limit only at the
  top of the pair-queue loop; a single huge batch can run past 180 s. Committed output
  ends after the construction line; no F4 stats returned. Saying ">180 s" is supported
  only as a hard-kill lower bound, and the `time_limit=20` is not actually a per-batch
  guard. (Same solver issue underlies long ext3 batches.)
- The script loops `B in [2,3]` (`:194-245`), so B=3 was never reached for m=3; the MD
  reports only m=3 B=2 timeout, which is consistent. Do not describe the m=3 comparison
  as a completed timing measurement.
- **Interpretation caveat:** the relation tested is coplanarity of four points on the
  degree-4 theta embedding. That is a genuine projective-incidence relation, but the
  notes do not verify that this determinant condition corresponds to a specific theta
  group-addition law/origin on `E_lambda`. So "theta-model bounded decomposition" is
  honestly described as a projective-incidence encoding in the text, but it is not a
  verified DLP/group-law transfer; the negative F4 result is about this incidence
  encoding only.
- Comparison "trivial Weierstrass m=2 chain <0.01 s" (`:63-66`) is not measured in
  these scripts/outputs; only an m=3 Weierstrass number (0.013 s) is from another
  script. Mark as unbenchmarked baseline/rough comparison.

### Projective Edwards quadratic circuit (`projective_edwards_circuit_toy.py`, output, MD)

Verified:
- Complete Edwards projective addition formula (`:89-117`; MD lines 9-11) is correct:
  with `A=Z1Z2, B=A^2, C=X1X2, D=Y1Y2, E=dCD, F=B-E, G=B+E`,
  `X3=A F((X1+Y1)(X2+Y2)-C-D)`, `Y3=A G(D-C)`, `Z3=F G`, dividing by `F G` gives
  `(X1Y2+Y1X2)/(Z1Z2 + d C D/Z1Z2... )` and `(Y1Y2-X1X2)/(...)`, i.e. the complete
  Edwards formulas. `d` nonsquare (p=101,d=27 order 92=4*23; verified).
- Variable/equation counts are exact: `nvars = 2m + (m-2)*15 + 11`
  (`:34-37`); m=2: 15 vars/16 eqs; m=3: 32 vars/33 eqs; output matches. m=2 B=2
  14 equations of degree <=2; m=3 B=2 30, B=3 27 (note: `quadratic_eqs` counts
  **degree <=2 including linear aux definitions** such as `L=D-C`, so "quadratic" is
  loose; not a correctness problem).
- Output table matches MD lines 31-36: m=2 reachable Ty=1 qdim4/unit False rows378
  maxcols124 basis66 0.269 s; nonreach Ty=70 unit True rows322 maxcols189 basis65
  0.194 s; m=3 B=2/3 hard-killed in child after 30 s (truth reachable computed
  combinatorially). Truth uses `reachable_y_set` over `(2B)^m` signed sums; x-signs
  covered by `±x` for each y; target y condition matches `y(-P)=y(P)`.

Corrections/caveats:
- "~20x slower than trivial Weierstrass m=2 chain" (MD `:51-53`) is not backed by a
  Weierstrass m=2 measurement in this script/output (m=3 reference 0.013 s is from
  another script); label as rough/unmeasured baseline.
- m=3 timeout is external hard child kill after 30 s; valid as a toy lower bound, no
  partial F4 statistics exist. The "quadratic" label should say "degree <=2" (includes
  linear equations).

### Edwards chain (`edwards_chain_toy.py`, output, MD)

Verified:
- Fixtures verified independently: p=101,d=27 full order 92=4*23; p=149,d=11 full
  order 172=4*43; both prime-order subgroup orders 23/43. `pick_subgroup` returns
  `[4]P` with order n for these group structures.
- System size: m=3 has 8 variables (`x_i,y_i` for 3 points plus one intermediate state
  `(X2,Y2)` = `2m+2(m-2)=8`) and 9 equations (3 curve quartics + 3 `L_S(y_i)` +
  2 cleared-denominator addition equations for `P1+P2` + 1 final Y equation with
  `oy=T_y`); max 4 terms/eq, terms degree up to 5 (`oy*px*cx*py*cy`). Addition
  equations (`:157-170`) are algebraically correct cleared-denominator forms:
  `x3(1+d x1x2y1y2)-(x1y2+y1x2)=0`, `y3(1-d x1x2y1y2)-(y1y2-x1x2)=0`.
  Final condition `Y_m=T_y mod p` is correct because `y(-P)=y(P)`.
- Outputs match MD table lines 34-38: p101 B2 reachable y=10 qdim20 basis108 rows776
  maxcols331 1.264 s; nonreach y=76 unit True 0.421 s; B3 reachable y=1 qdim6 basis293
  rows2180 maxcols695 13.162 s; p149 B2 reachable qdim20 0.962 s, nonreach unit True
  0.371 s. Every unit flag matches exhaustive reachable-y truth.

Corrections/caveats:
- Output's "reachable_y_set size=12 of 11 subgroup y-values" for B=3 is a labeling
  artifact: `ys` excludes the identity y=1 (built from k=1..n-1), while the reach set
  includes y=1 (sums can reach identity). So 12 includes identity vs 11 non-identity
  values; truth/unit comparisons are still correct, but the printed denominator is
  misleading. Mention explicitly.
- Timing ratio "~48x/~136x" uses timings from different scripts/runs (0.276/0.097 s
  from Semaev script vs 13.162 s here); ratios are order-of-magnitude only.
- "p increase weak effect (1.26->0.96s)" is timing noise at 1 s scale, single sample;
  okay as toy observation but not a scaling law.

### Direct vs chain Semaev (`semaev_direct_vs_chain_toy.py`, `semaev_direct_m4_probe.py`, outputs, MD)

Verified:
- m=3 direct resultant construction `Res_U(f3(x1,x2,U), f3(U,x3,T))` is correct
  (symmetric Semaev `f4`); output `f4_terms=125`, total degree 12 matches MD.
  Matrix stats match output/MD: B2 direct qdim4 basis8 rows30 maxcols125 0.018 s vs
  chain qdim5 basis16 rows64 maxcols40 0.013 s; B3 direct 0.097 vs chain 0.276 s;
  B4 direct 0.738 vs chain 2.804 s; nonreach control both unit True. (B2 direct is
  slightly slower than chain; the "faster" advantage starts at B=3.)
- m=4 f5: `f5=Res_U(f4(X1,X2,X3,U), f3(X4,T,U))`; symbolic 5193 terms, total degree 24,
  mod p 5157 terms; direct F4 qdim8 basis13 rows70 maxcols5163 maxLMdeg2 13.852 s vs
  chain qdim16 basis42 rows318 maxcols179 maxLMdeg3 0.609 s (~22.8x). Output matches MD.

Corrections:
- **Dense support bounds for m=5/m=6 are wrong** (`SEMAEV_DIRECT_VS_CHAIN_TOY.md:55-58`,
  repeated in `RESEARCH_LOG.md` §40): degree per variable for `f_{m+1}` is `2^{m-1}`
  (m=3 ->4, m=4 ->8, m=5 ->16, m=6 ->32; consistent with MD line 13 and probe m=4
  degree 8). With m variables the coordinate-count upper bound is `(degree+1)^m`:
  m=5 -> `17^5 = 1,419,857` (not `9^5=59,049`); m=6 -> `33^6 = 1,291,467,969`
  (not `17^6≈2.4e7`). The written bounds used one arity level too few; the conclusion
  (infeasible dense support) is only strengthened.
- The earlier `RESEARCH_LOG.md` §40 sentence "~1.5-3.8x faster at m=3 B=3-4" does not
  match numbers: direct is slower at B=2 (0.72x), ~2.8x faster at B=3, ~3.8x at B=4;
  either say "~2.8–3.8x at B=3–4" or note B=2 regression.
- m=4 build time ~16.5 s is not printed in the committed output (reported from run);
  treat as historical, not reproducible from output alone.

### DG modular sub-function obstruction (`dg_modular_subfunction_toy.py`, output, MD)

Verified:
- Positive integer control reproduces: V=[12,4,16,9], C=[8,13,16,18,20,21,24,25,28,32]
  N=10, q=101, p=17, raw table 1010 entries, inverse keys 30, 50/50 recovered pairs.
- Part B EC match rates match output exactly: q=5 .1870/.2095, q=7 .1390/.1405,
  q=11 .0880/.0915, q=13 .0725/.0760 vs 1/q .2/.1429/.0909/.0769. 2000 trials each;
  these are at random level. Group theory statement is correct: for prime `n=107` and
  `q<n`, any homomorphism `Z/n -> Z/q` is trivial (image of 1 has order dividing
  gcd(n,q)=1). Same for any prime-order cyclic group.
- Conclusion that coordinate reduction mod q cannot act as an additive homomorphic
  filter and would reject ~1-1/q of true decompositions is supported for the tested
  maps; full-cost references match `SUM_INDEXING_TRADEOFFS_TOY.md`.

Caveats:
- Part B's x-test compares `x(R) mod q` with the **signed** sum of integer x-coordinates
  `sum eps_i x(P_i) mod q` (`:143-146`), whereas `x(-P)=x(P)`; this is one candidate
  filter, not the only conceivable map. It does not matter for demonstrating
  non-additivity/random match rates, but the tested map should be described precisely.
- "closes that avenue" (`MD:75-78`) overstates: the toy rules out the integer
  modular-reduction/homomorphism transfer and tests coordinate mod q; it is not a formal
  impossibility proof for all non-homomorphic filters or other structure.
- The proof of no homomorphism uses prime group order and q<n; for composite/other
  groups the statement would need qualification, though all tested groups are prime
  order.

### Sum-indexing tradeoffs (`sum_indexing_tradeoffs_toy.py`, output, MD)

Verified:
- Part A empirical table matches output exactly for B=4,5,6,8,10,12 including N, pairs,
  distinct keys, ratios 0.636→0.443 and random control; 4-multiset bound
  `C(B+3,4)≈B^4/24` vs ~B^4/8 pairs giving ratio 1/3 is correct as a collision-free
  heuristic; slopes remain N^2.
- Part B exponent arithmetic was independently recomputed and matches all reported rows:
  attempts `A=n^{max(b,1-5b)}`, total `max(P_time, A+Q)`. Checked:
  - no-table 3SUM on C: `max(2b, A+4b)` -> 5/6 at b=1/6 (0.8333), space 1/3.
  - trivial pair table: `max(4b, A+2b)` -> 4/7 at b=1/7, space 4/7.
  - full j-sum table on S + scan (6-j)-sums: `max(jb, A+(6-j)b)`, j=3 gives 2/3 at
    b=1/6 (b=1/5 invalid saturated), j=4 4/7 b=1/7, j=5 5/9 b=1/9, j=6 6/11 b=1/11;
    space jb. Saturation correction in MD lines 68-74 is right.
  - offline batched wedge: `max(4b, A+2b)` -> 4/7 b=1/7, memory `A*2b=4/7`.
  - FN k=4 on C: `max(6b, A+2bδ)`, δ=0 -> 6/11 at b=1/11, space 6/11.
  - DG k=4: δ>=.75 gives best δ=.75, `max(6b,A+1.5b)` -> 12/19=0.6316 at b=2/19,
    space 11/19=0.5789. (For the k=4 label, list size N=B^2, triple-sum query on C.)
  - FN k=3 via <=2N pair queries: `max(4b, A+2b(1+δ))`, δ=0 -> 4/7 b=1/7, space 4/7.
  - DG k=3 δ=.75: at b=1/6 saturated branch gives 0.75, space 3.5/6=0.5833.
  No row is sub-rho or sub-`6/11` for fixed m=6; conclusion that granted Fiat–Naor/DG
  indexing tradeoffs do not beat 4/7 or 6/11 (and none reaches cube root) is consistent
  with the stated model and preproc-time assumptions.
- Literature spot-check: arXiv:2512.04258 v2 abstract confirms `T S = n^{2.5}` improved
  tradeoff and range `n^{3/2} << S << n^{7/4}` for 3SUM-Indexing. The detailed
  `kSUM` space formulas and preprocessing time `O~(N^{k-1})` are taken from the note's
  paper reading; I did not independently verify the full PDF, only the abstract and
  internal arithmetic. The accounting should retain that assumption explicitly.

Corrections/caveats:
- **MD timing speedups do not match committed output** (`SUM_INDEXING_TRADEOFFS_TOY.md:44-45`
  says 6.2x/12.0x/23.4x; `sum_indexing_tradeoffs_output.txt` shows **3.9x/12.5x/23.1x**
  for B=4/6/8). Pair-table query times print as 0.000 ms (below timer resolution), so
  these ratios are noise-dominated microbenchmarks; quote the output or rerun with
  larger query counts, and do not treat 6.2x as reproduced.
- `opt_over_b` scans 200k b-grid points; piecewise-linear optima are found accurately
  enough to 4 decimals, but exact breakpoints (1/11, 1/7, etc.) are analytic; grid
  precision is fine for exponent table.
- `C=V+V` distinct table keys ~1/3 is empirical + collision-free heuristic for random V;
  worst-case additive structure could vary; MD appropriately calls it observed toy ratio.

### Special curve families (`special_families_toy.py`, output, MD)

Verified:
- Independently checked fixture orders: J0_67 `#E=79`, J0_109 `#E=127`, twist
  `#E=107`, `#E^d=97`; lambda values in output satisfy
  `lambda^2+lambda+1=0 mod n` (55^2+55+1=3081=39*79; 19^2+19+1=381=3*127) and code
  asserts `phi(G)=[lambda]G`. Edwards fixture orders also checked above.
- Output matches tables: J0_67 keys=78, coeff-vectors=519, folded 3 targets rank3 vs
  unfolded 7 targets rank7, alpha recovered/verified; J0_109 keys=117, coeff-vectors
  519, same 3 vs 7 targets; ratio 2.33. Twist x-set sizes 53/48 overlap25; coverage
  E 8/53=.151, twist 8/48=.167 for B2; 17/53=.321, 14/48=.292 for B3. Higher-arity
  coverage numbers match output for T101/T211 B=2,3 m=1..8.

Corrections/caveats:
- **"sum-table keys = n for both curves" is wrong** (`SPECIAL_FAMILIES_TOY.md:15-16`):
  J0_67 has 78 keys (n=79, identity excluded from affine map; all 78 non-identity
  points covered), while J0_109 has **117 keys < 126 affine points/n=127** (~93%
  coverage), not `n`. The DLP rank results still hold on the found targets, but the
  "dense/full coverage" claim should say 78/78 and 117/126 affine points.
- **Higher-arity degree statement is wrong** (`SPECIAL_FAMILIES_TOY.md:75-76`):
  "degree grows as `2^{m-2}` per variable" should be `2^{m-1}` per variable for
  `f_{m+1}` (consistent with m=3 degree 4, m=4 degree 8 above).
- Twist coverage "statistically indistinguishable" (`MD:54`) is based on one random
  factor base per B (no repeated sampling/variance); say "single-sample toy comparison
  showed no gain", not a statistical claim. Isogeny argument is a reasonable transfer
  argument, not separately benchmarked (MD admits this).
- GLV folding conclusion (constant-factor reduction only; applies to j=0/j=1728 CM
  curves; no exponent change) is correct. Factor-base closure under phi and known
  `lambda^j` orbit logs are exact in the toy; the toy sum table is dense so the
  2.33 ratio equals `7/3` by construction, as the caveat notes.

---

## 3. `f4_chain_scaling_toy.py` patch (`basis_by_lm`, `std_monomials`, `use_chain`)

- **API/behavior:** `f4_solve` still defaults `use_chain=True` (`:248`); chain criterion
  code unchanged in structure (`:312-327`); extra returned keys `basis_by_lm` and
  `std_monomials` (`:428-436`) are additive and do not alter prior summary fields.
  `std_monomials` is `None` when unit or timeout, populated when zero-dimensional
  (`:397-423`). `ext3` depends on these keys and on `normal_form`/`monomial` helpers;
  all worked.
- **Regression check:** current code reproduces the documented small benchmark:
  T101 m=4 B=2 `S=[85,73], T=55` gives `unit=False qdim=16 basis=42 rows=318
  max_cols=179 maxLMdeg=3 time 0.669 s` (output: 0.553 s); SymPy validation seed
  `S=[47,57], T=30` gives qdim=16 (output/SymPy qdim 16). Output summary row matches
  qdim/basis/rows/maxcols exactly; only timing differs by machine load. I did not rerun
  the full multi-minute benchmark table.
- **Non-reduced basis risk:** `normal_form` (`:224-245`) reduces only the currently
  largest monomial and stops as soon as that top monomial is irreducible, leaving
  reducible lower terms in basis polynomials. This is a partial (top-)reduction, not
  full interreduction. For completed runs it still behaved as a Groebner basis on every
  test I could brute-force: all 13 completed ext3 systems matched exact `F_q` solution
  counts (`qdim = #distinct solutions`), and T101/SymPy qdims match. `nf_full` in ext3
  performs full reduction over the basis and never raised a non-standard-monomial
  error, so quotient multiplication matrices are correct on these instances. Caveat
  remains: if the pair/chain completion is interrupted or buggy, standard monomials from
  non-GB leading terms would silently be wrong; there is no self-check (e.g. verifying
  all S-polys reduce to zero or comparing qdim).
- **Timeout risk (more important than patch):** `f4_solve` checks `time_limit` only at
  the top of the `while pairs` loop (`:301-304`), not inside a batch's sparse Gaussian
  elimination, candidate `normal_form`, or `add_pair` loops. A single large batch can
  run far past 20 s (theta m=3 >180 s kill; ext3 long batches). Any benchmark claiming
  "20 s timeout" is a soft upper bound; q=11 noncompletion could be one oversized batch.
- Exposing `basis_by_lm` keeps all basis polynomials including ones whose LM may become
  divisible by a later new LM; `nf_full` handles that (it picks any LM dividing the
  monomial and reduces until none) and std_monomials uses the full LM list, so no
  observed correctness issue; it is just non-minimal/non-reduced storage.

---

## 4. New mechanism / overlooked implications?

- **Ext3 Frobenius constraints:** The observation that the unconstrained component ideal
  is positive-dimensional and that `x_i^q-x_i` makes it zero-dimensional is correct for
  this encoding, but it bakes in a `q^3`-point finite search domain. For the toy
  parameters, direct enumeration of factor-base triples/signs (`Bf^3*8`) avoids F4
  entirely and would solve q=11 instantly; no new algorithmic mechanism is demonstrated.
  A genuinely useful follow-up would be a solver that exploits `x_i in F_q` via
  finite-field evaluation/interpolation or direct factor-base search, not degree-`q`
  Groebner equations; but even then the expert-level asymptotic relation is the known
  Gaudry–Diem extension-field index calculus, which is outside the prime-field objective
  and not claimed here.
- **Extraction improvement (not a new mechanism):** complete solution recovery would
  need either (a) triangular/lex basis and univariate factorization (all roots in `F_q`),
  (b) iterative eigenspace splitting with extension-field or coordinate linear forms so
  eigenspaces shrink, or (c) direct enumeration over `F_q^3`/factor-base triples for these
  tiny `q`. Current random-`F_q`-form separator cannot recover all solutions when
  `qdim>q`.
- **No overlooked positive implication** from theta/projective/circuit/direct/Edwards
  representations: all exact encodings agree with truth, but higher variable count
  (Edwards/theta) or dense support (direct Semaev m>=4) worsens F4 matrix growth; these
  are negative representation tests, not new algorithms. The only genuinely positive
  verified items are: direct expanded `f4` has a small constant-factor elimination
  advantage over the 4-variable S3 chain at m=3 B=3-4 (reverses at m=4), and GLV orbit
  folding on CM j=0 curves gives a real constant-factor (~3x) reduction in toy
  unknowns/relations (special curves only, no exponent change).
- **What exact evidence would be needed for any stronger claim:** for ext3-family:
  complete solution extraction or exact enumeration, reported end-to-end wall time
  including extraction/setup/sign filtering, repeated seeds/expected attempts, and
  scaling over q (or d) compared with both direct factor-base enumeration and known
  Gaudry–Diem `q^{2-2/d}` costs, with memory accounting; for the overall objective:
  an actual prime-field algorithm with proven/measured `o(n^{1/2})` (ideally `n^{1/3}`)
  total cost including preprocessing/memory/LA, independent implementation and
  independent cryptographic-scale review. None exists in the audited artifacts.

---

## 5. Verified vs heuristic/proved summary

**Proved / independently verified within toy scope:**
- ext3 `F_{q^3}` arithmetic/irreducibility, curve orders 37/139/349/1279 header,
  `[n]G=O`, factor-base x-values, alphas 7/118/89 (independent reimplementation);
  q=3/5/7 attempt/row/rank/qdim/alpha outputs reproducible; relation rows and
  `[alpha]G=Q` checks correct; quotient dimensions equal brute-force solution counts on
  all 13 completed systems; Frobenius equations correct; f4 resultants and component
  split correct.
- f4 small benchmark qdim16/basis42/rows318/maxcols179 and SymPy seed qdim16 match
  current patched code.
- theta 48 points smooth/chart 48/24 X1 values; m=2 unit/qdim/row/maxcol/basis/time and
  truth match output.
- projective Edwards circuit formula, 15/16 and 32/33 sizes, quadratic counts, m=2
  truth/unit and stats match output.
- Edwards curve orders 92/172, 8 vars/9 eqs, cleared-denominator equations, unit/truth
  outcomes and table stats match output.
- Semaev direct/chain m=3 and m=4 statistics match outputs; resultant constructions
  correct.
- DG positive control 50/50, EC match rates match output, homomorphism obstruction and
  prime cyclic group statement correct.
- Sum-indexing Part A table and Part B exponent arithmetic match code/output; the
  saturation correction and non-sub-rho conclusions follow from the model.
- Special families fixture orders 79/127/107/97, x-set sizes 53/48/25, coverage table
  matches; GLV rank/target outputs match.
- Global objective: no practical non-Bernstein `O(n^{1/3})` prime-field algorithm, no
  cryptographic-scale estimate, no independent review of such an algorithm.

**False / overstated / heuristic requiring correction:**
- ext3 extraction recovers **all** F_q solutions: FALSE (examples above; `qdim>q`
  pigeonhole + early stop + nullity-1 skip). It recovers only a subset; probabilistic.
- ext3 "solution extraction and sign filtering counted in solve time": FALSE (code lines
  594-631; measured extraction overhead 0.010/0.689/1.404 s).
- ext3 "Frobenius-degree bottleneck"/observed scaling as evidence of family cost: only
  toy F4-solver evidence, confounded by missing direct enumeration; q=11 external kill
  not a measured solver timeout; tiny 3-point scaling cannot support/refute Gaudry–Diem
  `q^{2-2/d}`.
- ext3 "positive family-specific toy advance": valid only as a tiny end-to-end toy DLP;
  no efficient representation/algorithmic advance proven.
- Semaev m=5/m=6 dense bounds `9^5/17^6`: wrong; should be `17^5/33^6`; log's
  "1.5-3.8x faster" range wrong (B=2 is slower; B=3-4 ~2.8-3.8x).
- Special families "sum-table keys = n for both": false (78/79 and 117/127); arity degree
  `2^{m-2}` wrong (`2^{m-1}`); twist "statistically indistinguishable" unsupported by
  one sample.
- Sum-indexing MD speedups 6.2x/12.0x/23.4x do not match committed output
  3.9x/12.5x/23.1x and are timer-resolution-limited.
- Theta m=3 `>180 s`: external kill lower bound only (internal 20 s limit not checked
  within batch); theta relation tested as coplanarity, not verified as theta group law;
  "~100x slower than trivial Weierstrass m=2" baseline not measured in these scripts.
- Projective Edwards "~20x slower than trivial m=2 chain" baseline not in output;
  "quadratic equations" count includes linear aux equations.
- Edwards output "12 of 11 subgroup y-values": includes identity in numerator only;
  misleading label, truth still correct.
- DG "closes that avenue": only rules out homomorphic/coordinate-reduction transfer
  tested; not a universal impossibility for non-homomorphic filters.
- Sum-indexing kSUM formulas/preprocessing time are recorded from the paper's Sec 3.2/6;
  abstract spot-check supports `TS=n^{2.5}` and range, but full preprocessing-time claim
  was not independently verified in this audit.

## Reproduction commands / temp artifacts

All temp scripts live under
`temp/opencode/audit_checks\` (nothing in workspace was
modified except adding this note):
- `audit_ext3_q35.py`: wrappers around ext3 + independent `F_{q^3}`/EC arithmetic;
  reproduced q=3 and q=5 full runs, brute-forced all `F_q^3` solutions for each
  completed solve, and timed extraction.
- `save_state.py` + `audit_ext3_q7.py`: saved RNG state after q=3/5, reproduced q=7
  from the same state (attempts 20, rows 5, qdim 3..19 avg6.2, alpha 89), brute-forced
  343 solutions per completed system, timed extraction (1.404 s), independently verified
  order 349, `[n]G=O`, alpha 89.
- `f4_small.py`: reproduced T101 m=4 B=2 `S=[85,73], T=55` qdim16 basis42 rows318
  maxcols179 and SymPy validation seed `S=[47,57], T=30` qdim16.
- `quick_fixtures.py`: independently verified curve/Edwards/theta fixture orders/counts.

Key numeric reproduction deltas only: timings drift with load (e.g. q=7 solve 86.998 s
vs recorded 83.280 s; q=5 11.03-11.15 s vs 10.953 s; q=3 0.15-0.22 s vs 0.169 s);
all discrete outputs (counts, ranks, qdims, alphas, unit flags) reproduced exactly.

## Erratum (post-audit correction: 3+3 early-stop scan)

The sum-indexing row checked in lines 314-316, `full j-sum table + scan
(6-j)-sums: j=3 gives 2/3 at b=1/6 (b=1/5 invalid saturated)`, assumed a
full `B^3` table scan per target.  That overcounts: with early stop on a
shuffled triple-sum table, expected scanned entries per relation is
`n/|T3| ~ 6n/B^3` (failed targets that exhaust the table included), so
total work is `max(B^j, n/B^{j-1})`.  For j=3 this balances at `b=1/5`
giving `n^{3/5}`, not `n^{2/3}`; the `n^{2/3}` value is the fixed
`b=1/6` or full-scan-per-target cost.  j=4,5,6 rows (`4/7,5/9,6/11`) were
already correct; the best fixed-`m=6` exponent remains `6/11` (still
`> 1/2`, no sub-rho/cube-root change).  Verified end-to-end in
`saturated_mitm36_toy.py` / `SATURATED_MITM36_CORRECTION.md` (12/12 runs
solved, full rank/logs/alpha, all witnesses verified).  See also
`SATURATED_MITM36_AUDIT.md`.


## Superseding S5 correction

The m=4 "f5" figures above (5193 symbolic/5157 mod101, degree24, F4 70 rows/5163 cols/13.85s) came from the old tropical resultant-variable bug computing S4(x1..x4)^2, not true S5. True fixed-T S5 is full [0,8]^4 box 6561 over Z (T=0 5961); old m=4 F4 probe invalid. m=2/3 audits unaffected. See TROPICAL_S5_CORRECTION.md.
