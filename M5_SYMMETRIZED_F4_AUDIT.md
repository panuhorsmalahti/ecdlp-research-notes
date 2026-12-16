# Audit of `M5_SYMMETRIZED_F4_OPTION.md`

**Bottom line: PASS WITH CORRECTIONS** (no numerical or technical blocker). Independent recomputation confirms the computational claims, including a full q=3 F4 rerun of both systems with identical stats/steps, all q=3/q=5 splitting-field counts and validation, non-split and remainder controls, q=5 first-step shapes, and the Fröberg/Macaulay arithmetic. The negative practical conclusion is supported. Required fixes are attribution of the symmetrized summation polynomials, two inaccurate wording choices, and one stale timing figure. Scope disclaimers (family-specific extension-field toy, no prime-field ECDLP / $O(n^{1/3})$ / practical-solver claim) are present and respected.

**Method.** Existing files read-only; audit scripts kept outside the repository. Full q=3 sym and direct F4 recomputed independently in parallel; q=5 exact evaluation, reduced polynomials, controls and first F4 step recomputed; q=5 full F4 / 544.9 s auxiliary probe not rerun (budget), but its first completed step was reproduced with `time_limit=1`. Audit compute time ~43 s.

## Verified

- **Split-field S6~ evaluation, q=3 and q=5.** All $q^5$ tuples evaluated. Factor-degree profile counts match the note and the exact combinatorial counts:
  - q=3: `1^5:21, 1^3 2:30, 1^2 3:48, 1 2^2:18, 1 4:54, 2 3:24, 5:48` (total 243; split 21 / non-split 222).
  - q=5: `1^5:126, 1^3 2:350, 1^2 3:600, 1 2^2:275, 1 4:750, 2 3:400, 5:624` (total 3125; split 126 / non-split 2999).
- **Validation.** Split-e values vs exact S5-orbit S6: **21/21** (mismatches 0) at q=3, **126/126** (0) at q=5. Reduced-polynomial interpolation vs all scalar values: **0/243 mismatches** at q=3. For non-split sample values (one per profile, including `(1,4)` and `(5)`), values are invariant under root permutations and quartic/quintic results lie in $K$.
- **Zeros and witnesses.** q=3 (`x_R=552`): 3 e-zeros, all split; 3 zero orbits, expanded ordered count **45**, equal to direct ordered truth zeros; 3 distinct signed relations; signed witness point-sum check `True`. Orbit solver 1.30 ms (captured 1.23 ms). q=5 (`x_R=8513`, sum of x=0..4): 1 split e-zero (orbit `[0,1,2,3,4]`), expanded **120** = direct x-truth zeros; orbit solver 3.15 ms (captured 3.34 ms).
- **Reduced polynomials.** q=3 sym terms `[159,153,173,167,168,167]` = 987, maxdeg 10; direct terms `[161,177,148,112,96,106]` = 800, maxdeg 10. q=5 sym terms `[2457,2433,2438,2487,2421,2475]` = **14,711**, maxdeg **16**; direct terms `[2404,2402,2505,2389,2474,2608]` = **14,782**, maxdeg **20**.
- **Non-split control (`x_R=327`, q=3).** Exactly 2 e-zeros, both non-split: `e=(0,1,2,1,1)` with degrees `[1,1,3]`, and `e=(1,1,1,0,2)` with `[1,4]`.
- **Remainder controls.** Squarefree `g | (Z^3-Z)`: 2 constant nonzero equations (degrees 0), 0 solutions; q=5 gives 5 linear equations with unique solution `e=(0,0,0,4,0)` (the one distinct 5-subset). Multiplicity-correct `g | (Z^q-Z)^5`: q=3 5 equations, terms `[35,56,64,62,41]`, maxdeg **11**, solution set exactly the 21 split e-values; q=5 5 equations, terms `[55,81,91,83,57]`, maxdeg **21**, solution set exactly the 126 split e-values.
- **F4 q=3 (full independent rerun).** Every structural number, each step tuple, and standard profile matched the capture:

  | run | qdim | basis | rows | maxcols | maxrow | maxstep | maxLM | captured time | rerun time |
  |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
  | sym e-system | 3 | 245 | 1818 | 974 | 345 | 10 | 2 | 40.28 s | 35.86 s |
  | direct x-system | 45 | 113 | 660 | 1101 | 410 | 10 | 4 | 10.36 s | 9.02 s |

  Sym steps summed to 1818 rows; std profile `[1,2,0]` (dim 3); direct qdim 45 matches ordered zeros. Rerun timings are within load variance of the quoted range (direct rerun 9.02 s is marginally below the note's 9.8-11.0 s range; immaterial). qdim values are exact point counts because $e_i^q-e_i$ makes the algebra reduced.
- **q=5 F4 obstruction.** Sym eval 2.65 s (captured 2.78 s). First-step shapes reproduced exactly: sym initial terms `[2457,2448,2459,2442,2421,2472,2,2,2,2,2]`, degree **17**, pairs **24**, rows **48**, cols **6021**, maxrow **2472**; direct degree **18**, pairs **10**, rows **20**, cols **5969**, maxrow **2659**. Running `f4_solve(time_limit=1)` confirmed first step completes and returns `timeout=True` after it with basis 35, rows 48, maxcols 6021, maxrow 2472, step `(17,24,48,6021,24,35)`; this verifies the between-step timeout behavior and the auxiliary probe's first step. The second probe step (111 pairs, 222 rows, cols 10025, new 75, basis 110, maxrowterms 4794, maxdeg 18, total 544.9 s) was not rerun; its totals are internally consistent (11+24+75=110 basis; 48+222=270 rows) and its first-step time (5.12 s) is consistent with our 3.9 s. Prior direct q=5 timeout stats (23.9 s, basis 29, rows 36, maxcols 13308, maxLMdeg 17) match `m5_ext6_output.txt` line 42.
- **Representations / Fröberg 230,300.** $\binom{21}{5}=20{,}349$; $6\times=122{,}094$; D=16 cols $\binom{20}{4}=4{,}845$; direct $17^5=1{,}419{,}857$ and $\binom{84}{4}=1{,}929{,}501$; chain $\binom{26}{4}=14{,}950$, $\binom{30}{8}=5{,}852{,}925$. Generic 6 degree-16 forms in 5 vars: Hilbert function peaks at 30,210 (D=33), is 2,056 at D=45 and negative at D=46, giving $D_{\rm reg}=46$ with degree-46 columns $\binom{50}{4}=230{,}300$ and rows $6\binom{34}{4}=278{,}256$ — all confirmed. (230,300 is the final homogeneous Macaulay matrix width, not the quotient dimension; the note's "columns" wording is accurate.)
- **Negative practical conclusion.** Supported: q=3 F4 is ~4x slower than direct reduced-x despite qdim 45→3; q=5 exact reduced encoding costs $\Theta(q^5)$ and first-step matrices are huge; exact truth/orbit/MITM baselines are milliseconds. q=5 full F4 remains uncompleted in budget as stated. All disclaimers about finite-size, family-specific results and no prime-field/$O(n^{1/3})$/$q^{o(1)}$ solver claim are present in note, script and output.

## Errors and corrections

1. **Wrong attribution (substantive, non-blocking).** Note lines 39-43 and 186 (also script header/output line 4) call the symmetrized summation polynomials in elementary symmetric variables "Joux–Vitse". They are **Faugère–Huot–Joux–Renault–Vitse**, *Symmetrized summation polynomials: using small order torsion points to speed up elliptic curve index calculus* (EUROCRYPT 2014). Reduced arity $m=d-1$ is Joux–Vitse (J. Cryptol. 26 (2013) 119-143; ePrint 2010/157), and generic F4/F5 is Faugère's. This repeats a correction already recorded in `EXT345_REDUCED_ARITY_AUDIT.md` and `EXT6_HYBRID_DESCENT_AUDIT.md`.
2. **"Frobenius" should be "Fröberg".** Note lines 23 and 88 say "generic Frobenius estimate (~230,300 columns / degree of regularity 46)". This is the generic **Fröberg/Hilbert-series** estimate (as in `M5_SYMMETRIZED_OPTION.md`), not a Frobenius (field automorphism) estimate. The number is correct; fix the name. ("Frobenius structure" at line 215 is fine.)
3. **Wrong degree bound in the obstruction summary.** Line 201 says the reduced-on-$\mathbb F_q^5$ polynomials are "degree-$\le 2q$-ish". A reduced function has degree $<q$ in each of 5 variables, so total degree is at most $5(q-1)$; measured max total degrees are 10 at q=3 and 16 at q=5 (not ~2q = 6 or 10). Replace with "degree $\le 5(q-1)$ (observed max 10 at q=3, 16 at q=5)".
4. **Understated speed ratio in the verdict.** Lines 16-18 say F4 is "hundreds to thousands of times slower" than the 1.2 ms orbit solver / ~1 ms MITM. Against the 1.2 ms orbit truth, 40.28 s is ~33,000x and 10.36 s is ~8,600x (or ~40,000x / ~10,000x against 1 ms). Say "thousands to tens of thousands of times slower". The negative conclusion is unchanged.
5. **Stale q=5 reduced-polys timing.** Line 73 says 0.039 s, while the captured output (`m5_symmetrized_f4_output.txt`) reports 0.0424 s. Update to the captured value or mark as run-to-run timing.
6. **Clarification (not an error).** When quoting "~230,300 columns" alongside "degree of regularity 46", keep explicit that this is the degree-46 homogeneous Macaulay **column count** $\binom{50}{4}$; the generic Hilbert function is 2,056 at D=45 and 0 at D=46, so 230,300 is not a generic quotient dimension.

## Summary

| Area | Audit result |
|---|---|
| Splitting-field S6~ eval, profiles, validation | PASS (exact counts, 21/21, 126/126, 0/243, permutation-invariant samples) |
| Zeros, ordered identity, witness, non-split control | PASS (3 e-zeros/45 ordered; 1/120; witness True; x_R=327 profiles exact) |
| Remainder controls | PASS (squarefree 0 / 1 solutions; power-5 degrees 11/21 select 21/126) |
| F4 q=3 table and steps | PASS (full independent rerun matches every stat/step; timings vary with load) |
| q=5 eval/reduced/first step/aux timeout | PASS (first step and timeout semantics rerun; 544.9 s second step not rerun, internally consistent) |
| Representation/Fröberg 230,300 arithmetic | PASS (peak 30,210@D33, D_reg 46, 230,300 cols, 278,256 rows) |
| Negative practical conclusion and scope | PASS (supported; no prime-field/O(n^{1/3}) overclaim) |
| Attribution / wording | CORRECTIONS REQUIRED (items 1-5 above; none affects results) |
