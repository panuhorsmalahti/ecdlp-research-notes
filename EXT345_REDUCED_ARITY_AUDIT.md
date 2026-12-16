# EXT345 Reduced-Arity Audit

**Scope.** Independent read-only audit of `EXT345_REDUCED_ARITY_OPTION.md`,
`ext345_reduced_arity_toy.py`, `ext345_reduced_arity_output.txt` (plus read-only
inspection of the imported `ext6_index_calculus_toy.py` and prior M5 outputs).
Audit ran the toy twice (captured output: 2.90 s; rerun: 2.87 s direct / 3.45 s
subprocess), and used inline Python checks only. No existing file was modified;
this is the only created file.

## Bottom line

The core computational and mathematical claims are **verified** at the toy
sizes, with **no fatal solver or DLP error**: all 8 fixtures check out, all 14
end-to-end DLPs recover and verify `alpha` with `spurious=0` and `verif_fail=0`,
the `d=6,m=5` reference counts match prior M5, and the exponent/representation
tables are arithmetically correct **except for a few documentation errors listed
below**. The qualitative conclusions (reduced arity exact and smaller-system,
but `1/q` yield loss and no exponent gain over balanced `m=d` with double-LP;
plain/LA `q²=n^{2/d}`; BSGS still much faster in toys; family-specific only)
hold.

The audit did find: **two citation errors**, **wrong yield/attempt constants for
`d=3,4` (and two yield values) in the Markdown table/verdict**, one inaccurate
validation summary, one memory-accounting overstatement in the captured output,
and **single-run timing values that vary noticeably on rerun**. These are
fixable documentation issues, not solver failures.

## Verified

- **Fixtures (all 8 curves).** Modpoly monic and irreducible over `F_q`;
  discriminant nonzero; exhaustive `count_points` equals the stated `n`, and
  `n` is prime: `(q,d,n)=(3,3,37),(3,4,73),(3,5,271),(5,3,127),(5,4,653),
  (5,5,3109),(3,6,757),(5,6,15619)`. Every `x in F_q` has nonzero square RHS,
  so `B_x=q`, `|F|=2q` with no hidden filter. `A,B` are **individually** outside
  every proper subfield (stronger than the code's joint check) and are
  nonsingular. Offline search tries/times are disclosed constants, not rerun.
- **End-to-end DLPs.** 14/14 runs (`12` for `d=3,4,5` at `q=3,5` with `m=d-1`
  and `m=d`, plus `2` `d=6,m=5` references) have `solved=True`,
  `verified=True` (`[alpha]G=Q` and `alpha==alpha_true`), `bsgs_ok=True`,
  `spurious=0`, `verif_fail=0`; assertions exit 0. Deterministic counts/alpha
  lines are identical on rerun; `d=6,m=5` reproduces `(11,8,4,135,735)` at
  `q=3` and `(75,9,6,280,34)` at `q=5`, matching `m5_ext6_output.txt` /
  `m5_symmetrized_output.txt` and prior M5 notes.
- **Exact Semaev/orbit solvers.** `S_3` formula and fixed-degree padded
  resultant construction match the intended `S_3,S_4=Res(S_3,S_3),
  S_5=Res_z(S_4,S_3), S_6=Res_z(S_4,S_4)` definitions. Independent check across
  all 14 `(q,d,m)` solver configurations and 42 curve targets (random multiples
  plus constructed repeated-`x` targets): zero-set of `S_m(tuple,x_R)` matched
  existence of an independently enumerated signed point-sum witness on every
  orbit (`0` mismatches; `34` zero orbits), including repeated-`x` cases.
  `S_3` point-sum zeros: `103/103`. Permutation invariance, ordered-vs-orbit
  zero/stage checks, reachable-zero checks, and all output validation controls
  pass as printed.
- **Cost/yield math (code and output).** At `B_x=q/2`, `p=1/((d-1)!q)` and
  attempts `((d-1)!/2)q²` are correct: `p=q^-1/2,q^-1/6,q^-1/24,q^-1/120`;
  attempts `1,3,12,60 q²`. In the script's section 3, `p_heur` at `B_x=q` is
  correctly computed as `(2q)^m/(m!q^d)`: `2/q, 4/(3q), 2/(3q), 4/(15q)`.
  The corrected `B_x=q` attempts for `q+1` relations are
  `((d-1)!/2^{d-1})q²` with constants `0.5, 0.75, 1.5, 3.75`.
- **Exponent tables.** All entries checked: `q`-exponent plain whole
  `max(d-m+1,2)`; subset-optimized `max(d-a(m-1),2a)` giving `2d/(d+1)` for
  balanced `m=d`; double-LP balance `2(d-1)/m` (=`2-2/d` for `m=d`, capped at
  `2` for saturated `m=d-1`); same-`n` exponents `2/d` reduced, `2(d-1)/d²`
  balanced LP, `2/(d+1)` balanced subset, `0.5` BSGS—all as tabulated.
  Reduced `m=d-1` plain/LP exponents `q²=n^{2/d}` (`2/3,1/2,2/5,1/3` for
  `d=3..6`); `d=5` penalty vs `d=6` is `n^{1/15}`; `d=3` is worse than BSGS,
  `d=4` ties; `d=6` best asymptotically.
- **Representation/Macaulay numbers.** Symplex capacities
  `C(D+m,m)` = `6,35,495,20,349` (`D=2^{m-1}`) and balanced `d=5,m=5`
  `20,349`; `d=6,m=6` `2,760,681`; direct boxes `9,125,6561,1,419,857`,
  `1,291,467,969`; initial columns `5,91,6545,1,929,501`, `2,349,279,569`;
  sym initial columns `3,15,165,4,845`, `435,897`. Generic Froberg
  `(Dreg,maxcols)` verified independently: `(2,3),(7,36),(18,1330),(46,230300)`,
  balanced `(10,66),(29,4960),(76,1,581,580),(187,2,063,130,048)`. Reduction
  factors `1.5×,3.57×,13.25×,69.78×` support and
  `1.7×,6.1×,39.7×,398.2×` initial columns verified. These are combinatorial
  simplex/box bounds and generic-form Froberg estimates, not measured actual
  sparse supports/F4 runs (correctly labeled as estimates).
- **Crossover arithmetic.** `20349/495=41.1×`; `230300/1330=173.2×`;
  captured `q=5` speedup `12.638/2.212=5.71×`. With `S5/S6=0.175`, ignoring
  attempts gives crossing `~2.3e11`; including captured `q=5` attempt ratio
  `(75/50)^-1` gives `~9.9e13`; including asymptotic attempt constant `0.4`
  gives `~2.1e17`—so the quoted `~10^14–10^17` window is consistent and
  illustrative/heuristic. At `q=3`, `S5/S6≈0.26` but measured attempt ratio is
  `11/28`, giving only `~4.5e2` crossing with frozen toy constants.
- **Controls/accounting claims.** Field log/exp/digit tables are `O(q^d)`
  memory (disclosed); dense Gaussian matrices are tiny (`<=17×4` at `q=3`,
  `<=16×6` at `q=5`); LP/double-large-prime not implemented; no explicit
  individual-log descent; BSGS on same target; family-specific/no prime-field
  claim repeated and respected.

## Errors and corrections

1. **Wrong Joux–Vitse citation (MD lines 20, 77; script lines 14–15; output
   lines 5–6).** EUROCRYPT 2012 / ePrint 2011/020 is *Cover and Decomposition
   Index Calculus on Elliptic Curves made Practical* (`F_{p^6}`), not the
   reduced-arity `m=d-1` `(d-1)!q²` result. The reduced-arity/n-1 result is
   Joux–Vitse, *Elliptic Curve Discrete Logarithm Problem over Small Degree
   Extension Fields. Application to the static Diffie–Hellman problem on
   `E(F_{q^5})`*, J. Cryptol. 26 (2013) 119–143, ePrint **2010/157** (it states
   `O((n-1)! q²)` attempts and `2^{n-2}` systems). Replace the citation; the
   mathematical attribution itself is right.
2. **Wrong ePrint number for symmetrized summation polynomials (MD line 80–81;
   script line 17–18; output line 7–8).** The authors/title/EUROCRYPT 2014
   reference is correct, but ePrint **2014/806** is Galbraith–Gebregiyorgis,
   *Summation polynomial algorithms for elliptic curves in characteristic two*.
   Remove `ePrint 2014/806` (or cite the EUROCRYPT 2014/LNCS 8441 paper/DOI),
   not that ePrint.
3. **Yield/attempt constants wrong in MD table (lines 113–115) and verdict
   (line 30).** Correct for `B_x=q`: `p=2/(q),4/(3q),2/(3q),4/(15q)` and
   attempts `0.5,0.75,1.5,3.75 q²` for `d=3,4,5,6`. MD currently lists
   `d=3 att≈1 q²` (should `0.5`), `d=4 p=2/(3q), att≈1.5 q²` (should
   `4/(3q),0.75`), `d=5 p=1/(3q)` (should `2/(3q)`; its `1.5 q²` is right);
   verdict constants `1,1.5,1.5,3.75` should be `0.5,0.75,1.5,3.75` (the
   formula on the same line is correct). Script/output `p_heur` and
   `B_x=q/2` table values are already correct; exponent conclusions unchanged.
4. **Validation summary overstates denominators (MD line 229–231).** Output
   also has `q=3,d=4,m=4: 4/4` and `q=3,d=5,m=4: 7/7` for reachable/wrong-xR
   (not `8/8`); the two `7/8` wrong-xR rows are disclosed, but "all other tested
   rows 8/8" should mention these `4/4` and `7/7` rows (skips for `S=O`). Not a
   solver failure; output itself is accurate.
5. **Memory accounting in output line 65 (also script print line 675) says exact
   orbit enumeration streams in `O(1)` memory.** The **implemented** solver is
   not `O(1)` memory: `SemaevSolver.__init__` precomputes an `orbit_sizes` dict
   over all `C(q+m-1,m)` orbits, plus a static base cache
   (`C(q+2,3)` triples for `m>=3`, `C(q+1,2)` pairs for `m=2`), plus
   `target_cache` (`O(q)` for `m=4`, `O(q²)` for `m=5`) and `O(q^d)` field
   tables; solution/relation lists are per-attempt. The enumeration *could* be
   streamed in `O(1)` working memory (and orbit size computed on the fly), but
   the code as written is not. Correct the output wording or disclose actual
   toy memory (`O(q^d)+O(C(q+m-1,m))+O(q^3)`), consistent with §5's memory
   disclosure only covering field tables/LA.
6. **Single-run timings quoted as if fixed; rerun varies.** Captured vs rerun
   `q=5` reduced `ms/att`: `0.029/0.110/2.212/12.638` vs
   `0.029/0.126/2.694/13.756` (`d=3/4/5/6`; ~9–22% on d4–d6). Consequently
   `d5/d6` per-attempt speedup `5.71×→5.11×`, `d4` balanced/reduced speedup
   `18.84×→17.58×`, and total-time ratios shift (e.g. `q=5,d=5` balanced/reduced
   `1.85×→1.62×`, `q=5,d=4` `5.80×→5.40×`). All directional conclusions hold;
   §4 does say "millisecond timings vary", but §1/§5 quotes should be marked
   as captured-run values/indicative ranges. Rerun wall was `3.45 s` vs the
   captured `2.90 s` (direct `2.87 s`), consistent with ~3 s timing noise rather
   than a hard 2.9–3.2 s bound.
7. **Minor wording/description nits.** (a) MD line 43 "degree/representation
   doubles": degree doubles `16→32`, but symmetrized support grows `~136×` and
   Froberg columns `~8957×`; the parenthetical numbers are right—say degree
   doubles, support/Froberg grow much faster. (b) MD lines 89–90 formal degrees
   shorthand `2/4/4/4` is imprecise; the implemented resultants are
   `S_5=Res(S_4^{deg4},S_3^{deg2})` and `S_6=Res(S_4,S_4)` (plus quadratic
   `S_3`/quartic `S_4`), as the next sentence states. (c) MD line 291 says toy
   IC runs `0.001–0.95 s`, but output displays `0.000s` for `q=3,d=3` rows
   (rounding). (d) "BSGS beats every variant by orders of magnitude" is
   stronger than small `q=3` rows (`~8–20×` at `q=3,d=3/4`), though BSGS is
   faster in all 14 rows and ~40–950× on the larger `q=5` rows; "consistently
   faster, roughly 1–3 orders" is safer.

## Proved vs empirical

- **Exact/algebraic (given definitions):** Semaev identities, fixed-degree
  Sylvester/resultant formulas, orbit-size identity, simplex/box/Froberg
  combinatorial counts, exponent-table algebra, and `n` prime / field /
  factor-base checks for the listed fixed curves (verified exhaustively by
  `count_points` and irreducibility).
- **Empirical finite-size verification only:** 14 end-to-end DLP runs, zero
  spurious/verif-fail checks, validation controls, independent 42-target
  evaluator-vs-witness test, timing ratios, memory/toy matrix dimensions, and
  exact match with prior M5 counts. "Exact solver" is exact in construction but
  its implementation is tested here only at `q=3,5`; no universal proof for
  larger `q`/arbitrary tuples was produced. Offline curve search statistics are
  recorded constants, not rerun.
- **Heuristic / conditional / literature:** yield `(2B_x)^m/(m!q^d)` and
  `(d-1)!q²` attempt estimates, plain `q²` exponent conditional on an
  unbuilt `q^{o(1)}` per-attempt elimination solver, double-LP `q^{2-2/d}`
  exponent (literature heuristic, not implemented), subset/Froberg estimates,
  sparse Wiedemann `O(q²)` time / `O(q)` memory (not implemented), and the
  `d=5` vs `d=6` finite-`n` crossover `~10^14–10^17` (extrapolation from noisy
  toy per-attempt constants; no practical solver obtained). BSGS and toy
  timings are empirical measurements only.
- **No overclaim found on:** prime-field transfer, practical `O(n^{1/3})`
  attack, or asymptotic gain of `m=d-1` over balanced double-LP. The note
  consistently labels these as family-specific, heuristic, and non-competitive
  at toy sizes.

## Summary

**Accept with corrections.** The implementation and numerical fixtures are
sound and reproducible at toy scale; all required curves, prime orders, factor
bases, exact solvers, 14 DLP verifications, d=6 M5 reference counts, exponent
formulas, support/Froberg counts, and qualitative cost conclusions check out.
Correct the citation errors (Joux–Vitse ePrint/year; Faugère et al. ePrint),
the MD yield/attempt constants for `d=3,4` and `p` values for `d=4,5`, the
validation summary denominators, the O(1)-memory claim in the output, and
label timing numbers as single-run/indicative. The scientific bottom line—
reduced arity `m=d-1` is exact and smaller-system but pays a `1/q` yield penalty
and does not beat balanced `m=d` with double-LP asymptotically, while no
practical solver or prime-field claim is made—remains supported.
