# Fresh 20 research probes: consolidated results

Date: 16 Dec 2026. Companion to `FRESH_20_RESEARCH_IDEAS_20261216.md`. All 20
probes were implemented/analyzed and independently audited (with fixes where
audits found substantive errors). All are negative, obstructed, constant-factor,
or restricted-scope; none gives a practical ordinary prime-field
`O(n^(1/3+o(1)))` algorithm. No `O(n^(1/3))`/ECDLP claim is made.

| # | Probe | Verdict / key result | Deliverables |
|---:|---|---|---|
| 1 | Lattes halving/x-only inverse dynamics | Unique rational preimage quartic; fibers `{k,n-k}` at depth 1; halving-MITM 4.48-7.21x worse than x-only BSGS; free halving still `Theta(sqrt n)` | `LATTES_HALVING_OPTION.md`, `LATTES_HALVING_AUDIT.md` |
| 2 | Frobenius-orbit division-polynomial factors | 83 factors/598 maps; all branch identities pass; no small-factor structure, no replicated excess after Bonferroni; factorization `O~(D^2 log p)` super-sqrt at D~n^(1/3) | `FROBENIUS_TORSION_FACTORS_OPTION.md`, `_AUDIT.md` |
| 3 | Elliptic nets/Ward nets | Net numerators are sign-cover factors; `Norm(N3)=V3^2 S3`, `Norm(N4)=V4^4 S4`; saturation adds cost; tested systems worse/equal vs Semaev | `ELLIPTIC_NETS_DECOMPOSITION_OPTION.md`, `_AUDIT.md` |
| 4 | Hessian cubic model | Every Fp Hessian has rational 3-torsion (prime-order curves need extensions/isogeny, extra F7^4/F7^6 classes); H3 20 terms/deg5 vs Weierstrass 13/4; no degree gain | `HESSIAN_MODEL_DECOMPOSITION_OPTION.md`, `_AUDIT.md` |
| 5 | AG-code/list recovery of x-orbit | No nondegenerate low-degree model; only trivial dim-2 `x`; thresholds corrected to 7/55/115; lists/model costs bad | `AG_CODE_ORBIT_OPTION.md`, `_AUDIT.md` |
| 6 | Nullstellensatz/polynomial orbit certificates | Exact thresholds `D_min=n`, `d_min=ceil(n/3)` linear; dense delta has ~n terms; sparse searches negative tiny; Miller function wrong zero pattern | `NULLSTELLENSATZ_ORBIT_OPTION.md`, `_AUDIT.md` |
| 7 | Translation-operator spectrum | T_G modules regular/trivial; literal T_G-span of x is n not n/2; spectral projectors dense (~n evals); T_Q spectrum independent of Q | `TRANSLATION_SPECTRUM_OPTION.md`, `_AUDIT.md` |
| 8 | Field multiplicative DLP of coordinates | 100? Actually 5 smooth-p curves: all exact rank tests full; correlations within permutation noise; only ± and geometric cap; `O(n)` table still needed | `FIELD_DLOG_COORDS_OPTION.md`, `_AUDIT.md` |
| 9 | E x E correspondence divisors | Graph class/formulas exact; low-degree divisors fit all targets rank 1 (label-blind); rational intersections k-blind; corrected containment criterion `(a-m^2)(b-1)>=m^2`; min `h0=4m^2` at `(2m^2,2)`; `Theta(m^2)` barrier | `CORRESPONDENCE_DIVISORS_OPTION.md`, `_FIX_NOTE.md`, `_AUDIT.md`, `_FIX_AUDIT.md` |
| 10 | Formal-group jets | `t=-x/y` degree-3 global map with collisions; truncated formal `F` matches rational law only formally, fails at finite points; orbit BM generic; no low-degree k relation; F7 log fails at deg7 | `FORMAL_JET_ORBIT_OPTION.md`, `_AUDIT.md` |
| 11 | Additive energy/sum-product of x-orbit | 13 fixtures up to p=32803: `|X±X|=p`, doubling 1.72-2.04, `E+/E_rand` mean .9995, controls null; planted AP detected; no additive structure | `ORBIT_SUMPRODUCT_OPTION.md`, `_AUDIT.md` |
| 12 | Multiplicative energy of coordinate orbit | 8 curves/24 rows: full support, doubling q/m, `E_*q/m^4` mean 1.002645 slope .9993; symmetries μ2/μ3 explain controls; planted detected; no low doubling | `COORD_MULT_ENERGY_OPTION.md`, `_AUDIT.md` |
| 13 | Lattes periodic/critical dynamics | phi permutation of P1(Fp); postcritical only infinity (rational fixed); cycle ID coset kH yields only log2(C_E) bits; cycle-table cost > rho; dynatomic checks pass | `LATTES_PERIODIC_OPTION.md`, `_FIX_NOTE.md`, `_AUDIT.md`, `_FIX_AUDIT.md` |
| 14 | Nonabelian S3/A4 covers | Explicit S3 cover genus8/Prym7, branch(2,2,3,3), decomposition E x E' x B^2; gcd(n,#Prym)=1 blocks transfer; split 1/6; costs n^16/9/n^12/5/rho n^4/n^3.5; A4 worse | `NONABELIAN_COVERS_OPTION.md`, `_AUDIT.md` |
| 15 | Degree-branching frontier | `delta_bg=1/2-s-c/2`; constant-success exclusion `c+2s<1`; regime tables; balance at/above trivial edge; needed nonlinear/deep-tree/growing-D theorems | `DEGREE_BRANCHING_FRONTIER_OPTION.md`, `_AUDIT.md` |
| 16 | Extending adaptive bound beyond linear | Failure points: nonlinear lifts (chirp l1>B at p503), coordinate-dependent sets, J sets, growing D; explicit lookup/interpolation counterexamples; only weak partial extensions; gap remains | `ADAPTIVE_BOUND_EXTENSIONS_OPTION.md`, `_AUDIT.md` |
| 17 | Bounded-depth circuit lower bounds | Restricted rational Fp circuits: degree `D0>=(n-1)/6`, formula size/`Omega(n)`, depth `b-O(1)`, size-depth `s^d>=(n-1)/6`; Boolean LSB fooling set, Model S DNF n-1; `F2` average bound; toy exact | `BOUNDED_DEPTH_CIRCUIT_OPTION.md`, `_AUDIT.md` |
| 18 | Query complexity with advice | SGGM advice: `S T^2=Omega~(n)` sparse; table entries vs bits `Theta(n^(1/3)log n)`; generic total `P+T=Omega(n^(1/3+o(1)))`, no uniform n^2/3 LB; Model F degree zero-tests `DT=Omega(N)`; table bits encoding caveat | `QUERY_COMPLEXITY_ADVICE_OPTION.md`, `_AUDIT.md` |
| 19 | Multiplication-map ramification/monodromy | `deg A_k=k^2,B_k=k^2-1`; branch values k-independent; monodromy `E[k]⋊{±1}`; factor pattern Frobenius on E[j], Q-independent; linear root iff j=±k; resolvent min degree smallest prime divisor; cost `Theta(k^2)` | `MULT_MAP_RAMIFICATION_OPTION.md`, `_AUDIT.md` |
| 20 | p-adic torsion-section digits | Four curves; digits nonlinear; 100 exact Fn fit tests 0 fits, Fp 0/100; single-digit cocycle defects split Lambda=0 rank n-2; no correlations; planted control detected; torsion log/height obstructions | `PADIC_TORSION_DIGITS_OPTION.md`, `_AUDIT.md` |

## Cross-cutting conclusions

- No probe produced a practical or asymptotic ordinary prime-field improvement;
  none changes the effective-exhaustion status from Codex7/8.
- Restricted lower-bound progress: Ideas 15-18 sharpen what coordinate-aware
  decision trees/arithmetic circuits/query models can and cannot do, but genuine
  `F_p` arithmetic and coordinate-dependent candidate generation remain outside
  the proved bounds.
- Exact structural findings worth retaining as negative theorems/obstructions:
  - Frobenius factors and whole torsion maps both random-scale; individual factors
    not special.
  - Elliptic nets recover Semaev via sign-cover norms; no degree gain.
  - Nullstellensatz degree threshold linear `ceil(n/3)`; dense delta has ~n terms.
  - Correspondence containment corrected criterion and `4m^2` minimum class.
  - Multiplicative/additive orbit energies random-scale; only geometric/CM
    symmetries (`±`, `μ3` on j=0) appear.
  - Formal-group jets and p-adic torsion digits give no scalar extraction;
    infinity is the only rational postcritical point of the Lattes map.

Status: ordinary prime-field practical non-Bernstein `O(n^(1/3+o(1)))` ECDLP
remains open and unachieved; no independent positive algorithmic claim exists.
