# S5 Symmetrization Audit (independent)

Audited: `s5_symmetrized_toy.py`, `s5_symmetrized_output.txt`,
`S5_SYMMETRIZATION_TOY.md` (15 Dec 2026). Read-only audit; targeted checks only
(no ~600 s rebuild). One new file created: this audit.

## Bottom line

The core algebra, witness, remainder, and scope claims are sound. However, the
MD's explanation of the old `~5,193` term count is factually wrong: `5193` (and
`5157` mod 101) is exactly the support of `S4(x1..x4)^2`, produced by an old
resultant-variable bug — not a "different target/support count" affected by
accidental cancellations. Also, the MD's `T=40` "~0.5 s ad hoc build" side-note
is not reproducible with the supplied function (`s5_expr(..., 40, 59, 6)` did
not finish in 20 s; the `S4` stage alone takes ~0.7–0.9 s). Minor wording issue:
the elementary-symmetric total degree is 8, while its weighted degree is 32,
not 8.

## Verified

- **RNG / trials / witnesses / e-values:** Re-ran the deterministic RNG path
  (`seed=20261215`, `B=5`) without the heavy symbolic build. All three `S`, `T`,
  witness x-lists, and exact integer e-values reproduce the output exactly.
  All witnesses lie on T101 and are reachable (some sign combination sums to
  the stated target x-coordinate).
- **S5 construction:** `s5_expr` is the standard recursive Semaev construction
  `S5=Res_V(Res_U(S3(x1,x2,U),S3(x3,V,U)),S3(x4,T,V))`, with the correct
  symmetric `F3` formula. `S4=Res_U(...)` builds quickly here in ~0.74–0.93 s,
  439 symbolic terms, total degree 12, per-variable max 4, degree 4 in `V`.
- **S4 symmetry / SymPy mapping:** `sp.symmetrize(S4, x1,x2,x3,V, formal=True)`
  returns remainder 0 (43 sym terms, max ordinary e-degree 4). The mapping is
  ascending elementary symmetrics `[(s1, e1_poly), ..., (s4, e4_poly)]`, so
  `mm[0] -> e_i` in the script is correct (confirmed on a tiny example too).
- **Witness / remainder checks:** For all three trials `remainder_equations(S,4,101)`
  returns four nonzero remainder dicts, terms `[3,4,4,4]`, max total degree 2,
  and every value at `e(witness)` is 0 mod 101. Independent numeric resultants
  give direct `S5(witness) = 0 mod 101` for all three trials.
- **Fixed-T symmetry:** Structurally, S4 is formally symmetric in its four
  arguments, and classical Semaev recursion gives symmetry of S5 in
  `x1..x4`. Empirically, numeric `S5(x1,x2,x3,x4,T=65)` over Z was identical
  under all 24 permutations of `x1..x4` for three random integer tuples
  (e.g. `(15,2,11,13)`). No asymmetry found.
- **Count / degree plausibility:** Direct counts `6472–6513` lie just below the
  full `[0,8]^4` box size `9^4 = 6561`, matching per-variable degree max 8 and
  total degree 32. Sym counts `487–491` lie just below the full degree-≤8
  monomial count `C(8+4,4) = 495` (nearly dense in e), and max ordinary
  e-degree 8 matches the S4 analogue (4). Total x-degree 32 and SymPy
  `rem_zero=True` are consistent with output.
- **Table / output consistency:** All MD table numbers match the output file
  exactly (`build=615.747–697.742 s`, `sym=3.693–9.237 s`, counts, degrees,
  `rem_zero=True`, checks all zero). `elem_values` returns exact unreduced
  integers (as printed); `eval_poly_dict` reduces mod p internally, so zero
  checks are valid.
- **Scope honesty:** Script, output, and MD all explicitly disclaim solver,
  cheap rejection, asymptotic improvement, and prime-field `O(n^(1/3))`.
  No such overclaim found.

## Errors / corrections

1. **Old `5193` caveat is wrong (material accounting error).** The MD says
   the `~5,193` figure "was a different target/support count; fixed-T support
   depends on accidental coefficient cancellations." In fact:
   - `S4(x1,x2,x3,x4)` (439 symbolic terms) squared has symbolic support
     **5193**, max total degree 24, per-variable max 8, min total degree 6.
   - Reducing that square mod 101 gives **5157** terms.
   These match the old `5193` / `5157` figures exactly. The old
   `tropical_semaev_toy.py:192-193` builds `S4_4var` and then calls
   `resultant(S4_4var, F3(X4,55,U), U)` where `S4_4var` does not contain `U`;
   SymPy returns `S4_4var^2`, independent of `55`. The old S5 support /
   degree-range claims are therefore `S4^2`, not S5. Correction: state that the
   old figure was from a buggy/non-S5 construction; the new true S5 fixed-T
   counts (~6,477, total degree 32) are not comparable to 5193.
2. **`T=40 ~0.5 s` side-note is unreproducible.** Direct test of
   `s5_expr(x1,x2,x3,x4,40,59,6)` did not finish within 20 s (killed).
   The `S4` step alone takes ~0.74–0.93 s and is independent of `T`; the slow
   step is `Res_V`. Thus the claim that symbolic resultant runtime is
   "strongly target/coefficient sensitive" is not supported by the evidence
   given. Keep the measured 615–698 s build times; remove or qualify the
   `T=40`/0.5 s sentence unless a different computation is specified.
3. **Weighted-degree wording.** "total degree 32 in x's collapses to total
   degree 8 in elementary symmetric variables (weighted degree)" conflates two
   degrees. The **ordinary** total degree in `e1..e4` is 8; the **weighted**
   degree (`wt(e_i)=i`) is 32 (≤32), matching the x-degree 32. Reword as
   "max ordinary e-degree 8, weighted degree 32."

No errors found in the S5 formula, formal mapping, e-value/witness arithmetic,
remainder polynomial division, or zero checks.

## Proved vs empirical

- **Exact/proved here:** S4 symmetry (`rem=0`, 43 terms); SymPy mapping order
  and `s_i -> e_i` substitution; exact e-values and remainder values; old
  `5193 =` exact support of `S4^2`; `5157 =` mod-101 support of `S4^2`;
  witness reachability on T101; direct numeric `S5(witness)=0`.
- **Empirical/sampled only:** fixed-T S5 permutation symmetry (3 integer
  tuples × all 24 permutations); `T=40` timeout (>20 s); full reported S5
  direct/sym term counts, total degrees, and `rem_zero=True` were **not**
  independently recomputed (full builds ~600+ s each); they are plausible and
  internally consistent with the output, theory, and box/dense-count bounds.
- **Not fully reproduced:** the ~600 s `Res_V` symbolic runs and the SymPy
  `symmetrize` of full S5 (`rem_zero=True` is reported output, not rerun here).

## Summary

Core S5 assembly, witness, remainder, symmetrization-mapping, count-plausibility,
and scope claims pass this targeted audit. Two corrections are needed in
`S5_SYMMETRIZATION_TOY.md`: (i) replace the incorrect 5193 "different
target/cancellation" caveat with the fact that old 5193/5157 is `S4^2` from a
buggy old resultant construction, and (ii) drop/qualify the unreproducible
`T=40` ~0.5 s runtime note. Reword the weighted-degree sentence. No solver or
`O(n^(1/3))` overclaim was found.
