# Audit: ELLIPTIC_NETS_DECOMPOSITION_OPTION.md

Audited: `ELLIPTIC_NETS_DECOMPOSITION_OPTION.md`,
`elliptic_nets_decomposition_toy.py`,
`elliptic_nets_decomposition_output.txt`, and `RESEARCH_LOG.md` Sec. 259.
Read-only audit; only this audit file was created.

## Bottom line

The central negative/stopping verdict **stands**: the compact all-ones elliptic-net
numerator is a factor on the sign cover of the point coordinates, its sign-class norm
restores Semaev up to a Vandermonde power, the cleared numerator has spurious
diagonal/pole solutions, and the tested saturated/unsaturated cover systems are not
better than direct Semaev in the sparse-F4 proxy. No `O(n^(1/3))`, sub-rho, or ECDLP
claim is made. Several wording/metric/scope corrections are needed, and the `k=3,
B=4` timeout case is substantially more degenerate than the note says; none of these
reverses the negative or stop decision for the tested representation.

## Verified

- **Net recurrence and initial data.** Stange's rank-`r` recurrence is correctly
  stated; setting `s=0, r=1` with oddness gives the displayed Ward equation. The
  rank-1 division-polynomial initialization, rank-2 boundary formulas, and rank-3
  `N(P1,P2,P3)/V3` and signed boundary formulas match the implementation.
  Independently: `W(2,-1)=0` for all 106 affine `P` with `Q=2P`; 15 random rank-2
  boxes and 6 random rank-3 boxes filled with zero recurrence/zero-law failures; an
  independent 12,324 boundary additivity checks (466 relation triples) had 0 failures.
- **`N3`/`N4` and norms.** The rank-4 recurrence derivation and sign are correct
  (`psi_(1^4) = -det[1,x,x^2,y]/V4`); `N4` has 24 expanded terms and total degree 4.
  Independent symbolic check confirms `prod_{4 sign classes} N3 = V3^2 S3` exactly
  over Z with `a=59,b=6` (for either sign of `N3`). Independent finite-field checks
  confirm `prod_{8 sign classes} N4 = V4^4 S4` in 334/334 distinct-x trials across
  `F_101` (190, including 21 with `S4=0`) and `F_103/F_107/F_211` (144).
- **Term/degree/circuit counts.** All table rows in Sec. 3 match the script output:
  generic `S3` 13 terms/degree 4/CSE 33 and `S4` 439/12/CSE 1185;
  `N3` 6/2 and `N4` 24/4; target-fixed rows likewise match for both displayed targets.
  The integer and mod-101 term counts for these expressions coincide.
- **Re-runs and determinism.** Direct rerun: exit 0, script time 40.335 s (wrapper
  40.988 s); temp-copy rerun with same workspace import: exit 0, script time 39.810 s
  (wrapper 40.497 s); stored output: 47.497 s. All 124 lines agree in every
  non-timing field across stored/direct/temp; only `solver_t`, `wall`, and
  `Total runtime` differ. Fixtures, targets, brute counts, bases, matrices, `unit`,
  `timeout`, and `qdim` are deterministic; wall times are not.
- **F4 sizes and controls.** All stored sizes/timings/unit/timeout flags match the
  option table and Sec. 259. Every completed positive/negative qdim equals the
  corresponding brute count: `k=2` B=2 net 6, saturated 2, Semaev 2; B=3 8/2/2;
  `k=3` B=3 net 102, Semaev 6; `k=3` B=4 Semaev 25. The unreachable control
  `Q=(0,39)` is on the curve and has 0 true solutions, 6 numerator extras all of
  type `P1=P2`; saturated net and Semaev both return `unit=True`, while unsaturated
  net has `qdim=6`. At `k=3,B=4` net alone has `timeout=True, qdim=None` (basis 66,
  rows 374, maxcols 1380); the batch check overran the 8 s limit (~35.5 s stored,
  ~31.7/31.0 s on reruns and still marked timed out). All other F4 runs have
  `timeout=False`.

## Corrections and caveats

1. **Cover degree / norm wording.** `E^r -> (P^1)^r` has degree `2^r`, not `2^(r-1)`.
   The script's product over `2^(r-1)` sign classes fixes one sign (equivalently
   quotients by global sign, or is the full norm on the target-fixed slice
   `E^(r-1) -> (P^1)^(r-1)`). On full `E^r` the full field norm of `N_r` is
   `V_r^(2^(r-1)) * S_r^2`; the displayed `Norm(N3)=V3^2 S3`,
   `Norm(N4)=V4^4 S4` are correct as sign-class/target-fixed products. Likewise
   `Norm(Psi_(1^r))=S_r/V_r^(2^(r-2))` holds for that half-norm/target-fixed norm.
   In the norm-recovery prose, clarify whether the Vandermonde operation acts on
   the product of `N_r` (must **divide** by `V_r^(2^(r-2))`) or on the product of
   `Psi` (multiply by it); "multiply by the Vandermonde power" is ambiguous.
2. **Gate-count wording and mixed tables.** The generic `N4` factored cofactor has
   `cse_ops=23`, `dag_nodes=23`, and `dag_gates=25` (9 add + 16 mul). Calling it a
   "23-gate" circuit is wrong; 23 is CSE ops/DAG nodes, while gates are 25. For the
   target-fixed targets the factored cofactor has 24 terms / 28 DAG gates / 22 CSE
   ops, whereas the table's `N4` row is the expanded determinant (77 gates). The
   sentence citing "25-gate factored circuit" against target-fixed `f4` mixes a
   generic count with the target-fixed `f4` count. Also script `terms` are computed
   over integers (without `modulus=101`), though the resulting counts happen to
   equal the mod-101 counts; and the output label "symbolic over `Z[a,b]` with
   `a=59,b=6`" is inaccurate: `a,b` are fixed, the variables are symbolic.
3. **Target and sign-label slips.** Only `T=(53,45)` is an actual solver target in
   Sec. 5; `T=(32,76)` is an extra on-curve target used for the shape/count check,
   not a "solver target." Doc line 123 defines `N3=det[[1,x_i,y_i]]`, while script
   `N3_gen` is `N=y1(x2-x3)+... = -det`; harmless for norms (four sign factors) but
   the definition should be made consistent. The permutation test permutes only the
   first three entries and always fixes the fourth point (ratio invariance holds),
   and `wpts` in the witness check is unused; witness signs are not retained/replayed,
   although brute enumeration confirms a true tuple with the witness x-set.
4. **`k=3,B=4` degeneracy and saturation scope.** `S=[71,84,81,44]` contains the
   target x-coordinate `x_Q=71`, so this is not a clean generic comparison:
   - The 25 Semaev x-zeros are 6 generic distinct-x tuples avoiding `x_Q`, 6
     distinct-x tuples containing `x_Q`, 12 tuples with two distinct x-values, and
     1 tuple with all `x=71`; thus 19/25 contain `x_Q` and 13/25 have repeated x.
   - The 36 signed true tuples project to those same 25 x-tuples with multiplicities
     15:1, 9:2, and 1:3; 30/36 contain `x_Q`, 6 have an identical point pair, and
     only 6 are generic distinct-x non-`x_Q` tuples. The witness x-set `[44,71,81]`
     contains `x_Q`; its true tuples use `-Q=(71,83)` as one summand.
   - The 290 extras are not all simply diagonal: 170 contain an identical-point pair,
     157 contain `-Q`, and 66 are all-distinct-point-x pole extras containing `-Q`
     (duplicating the `-Q` row in `N4(P1,P2,P3,-Q)`).
   The note's mismatch caveat is directionally right but understates this; "36
   signed vs 25 x-tuples" is caused by target-in-factor-base/repeated-x degeneracy
   and multiple signed lifts, not merely routine sign-pattern collapsing.
   Also, all tested `k=2` saturated cases have `x_Q notin S`, so the
   `(x_i-x_Q)` saturation factors are redundant there; only the `x1-x2` factor is
   exercised. `k=3` saturation was not run (especially relevant since `x_Q in S` at
   B=4). "Uniformly worse" should remain scoped to the tested cases/proxy.
5. **Runtime wording.** "~47.5 s" is the stored run only; reruns were ~39.8-40.3 s.
   Say ~40-48 s and "deterministic in discrete output, not wall-clock timings."
   Sec. 259's `5.9 s`, `.06 s`, `35.5 s`, `.58 s` match the stored output but vary
   on rerun (e.g. 4.83/4.83, .053/.053, 31.7/31.0, .33/.33 s).
6. **Minor output wording.** The rank-3 symbolic-norm output line says "symbolic
   over Z[a,b]" despite fixing `a,b`; the doc line 363/option prose "Semaev finishes
   in 0.6 s" is just rounding of stored 0.581 s. The option's explicit scope
   disclaimer ("not relation collection/linear algebra/full DLP; no asymptotic
   claim") is appropriate.

## Verdict on the negative/stopping claim

**Yes, the negative/stopping verdict stands** for the stated object and proxy:
the net polynomial is not an independent lower-degree/sparser x-only relation; the
sign norm is Semaev up to Vandermonde; clearing denominators creates false
diagonal/pole solutions and saturation costs extra variables/equations; the tested
sparse-F4 runs are equal-or-worse than direct Semaev and the `k=3,B=4` net run times
out while direct Semaev completes. The degenerate B=4 instance and untested `k=3`
saturation limit the strength of "uniformly worse" as a universal statement, but
do not support continuing this line as a lower-degree/sparsity replacement.
No `O(n^(1/3))` or ECDLP claim is made anywhere in the audited files or Sec. 259.
