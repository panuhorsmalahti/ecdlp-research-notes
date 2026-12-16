# Independent audit: `INTERVAL_PRODUCT_FOURSIGN_OPTION.md`

**Audited files:** `INTERVAL_PRODUCT_FOURSIGN_OPTION.md`,
`interval_product_foursign_toy.py`, `interval_product_foursign_output.txt`.
Read-only audit; this is the only file created. No `O(n^{1/3})` ECDLP or
algorithm claim is present.

## Bottom line

**Sound core result with only minor editorial/scope corrections.** The
four-sign resultant/norm identities, the degenerate pair treatment, the
compressed streaming evaluator accounting (`O~(M)` space, `O~(M^2)` time, no
`O~(M)` evaluator), the two-branch translation norm, the old-recursion
counterexample, and all quoted toy numbers reproduce exactly. No substantive
algebraic error or false numerical/empirical claim was found. The only
corrections are: a misstated `u=0` sample detail, missing nondegeneracy
hypotheses on Eq. (9), and the need to read `Theta~(M^2)`/"proved barrier" as
an evaluator/model-specific upper-bound statement, not an unconditional lower
bound.

## Verified

- **Re-run / output comparison.** `python interval_product_foursign_toy.py`
  exits `0` in ~0.52 s internal (~0.67 s wall including startup; note quotes
  0.62 s). Normalising only the final `Runtime ... s.` line, the re-run output
  is **byte-for-byte identical** to `interval_product_foursign_output.txt`
  (stored internal runtime 0.615 s). Fixtures are valid: `p,n` prime, `G` on
  curve, `[n]G=O`, nonzero discriminants.
- **`S3`/`S4` algebra.** SymPy confirms `S3` is symmetric in all three
  x-arguments and its homogeneous binary-quadratic form is homogeneous degree
  2. Direct checks confirm `S4` has degree 4 in the varying argument with
  leading coefficient `S3(X,Y,Z)^2` (e.g. `43=43`, `85=85`, `909=909` on the
  three fixtures), and drops to degree 3 at the triple
  `(a,b,c)=(M-1,M-2,0)` (`S3=0`, degree 3 verified for all three).
- **Identities (4)-(6).**
  - `T_4 = Res_Z(h_A,F_BC4)` holds by monicity of `h_A` and symmetry of `S4`;
    direct/fast values agree at all controls and full-orbit targets.
  - `F_BC4 = C_nondeg * S4(Z,Y_*,Y_*,alpha) * E+ * E-` was independently
    checked as an exact degree-`4M^2` polynomial identity in `Z` at three
    targets per fixture (beyond the script's one), with
    `C_nondeg=prod F_0(Y_b,Z_c)^2`; exact match in all cases.
  - The unique degenerate pair is `(b,c)=(M-1,0)` with `B_{M-1}=C_0=[M^2]G`;
    `pair_minus` has exactly one infinity (`M=2,3,4`). The degenerate
    `S4(Z,Y_*,Y_*,alpha)` has degree 4 in `Z` and a verified double root
    `Z=alpha` (value and first derivative 0, second derivative nonzero:
    `54`, `39`, `474`).
  - `P_BC(U)` affine degree is exactly `2M^2-1 = 7,17,31` (not `2M^2`), and
    `Res_Z(h_C,prod_b S3(Y_b,u,Z))=P_BC(u)` checks 3/3 in every case.
    `F_BC4(alpha,X_a)=F_0(X_a,alpha)*Res_U(S3(X_a,alpha,U),P_BC)` checks
    `4/4,6/6,8/8`, and identity (6) independently checks as a full exact
    polynomial in `Z` of degree `4M^2` for all three fixtures.
- **Compressed evaluator, identities (7)-(8).** Code inspection confirms no
  pair table, `P_BC`, `E+`, `E-`, or `F_BC4` is stored in `T4_compressed`:
  setup/streaming data are `h_C` (degree `M`) and `O(M)` progressions
  (`O~(M)` space), and each target makes `2M` results
  `P_BC(u)=Res_Z(h_C,E_B(u,Z))` of degrees `(M,2M)` (`2M=4,6,8`), i.e.
  `O~(M)` each and `O~(M^2)` total in the fast model. Using leading
  coefficient `F_0` and `D+1=2M^2` gives exactly the script's
  `F_0^{2M^2} P_BC(u+)P_BC(u-)` formula. No `O~(M)`-time claim is supported;
  materialised `F_BC4` has degree `16,36,64=4M^2` and `Theta(M^2)`
  coefficients. Conclusion "space saved, `M^2` time barrier retained, worse
  than BDFLS `O~(M^{3/2})`" is correct as an algorithm/model statement.
- **Counts and controls.** From the re-run and an independent orbit recount:
  four-sign x-values `14/39/84`, `E_BC` double-sign `11/31/69`, missed
  `3/8/15`, orbit targets in `four\double` `6/16/30`, zero orbit entries
  `28/78/168 = 2|Z_4|`. At `alpha=x(3G)` (`0,0,162`): in four-set, not
  double-set, `T4_direct=T4_fast=T4_compressed=0`, while `Res_Z(h_A,E_BC)`
  is `84`, `91`, `798` (nonzero). Generic controls `72/59/898` with
  `ResEBC=69/28/492`; plus-root controls all zero/nonzero as stated.
  Full-orbit zero-set mismatches: `0/0/0` for `T4` vs four-set, `0/0/0` for
  `E_BC` vs double-set, `0/0/0` compressed-vs-fast on `106/106/1012` targets.
- **Translation norm and old recursion.** Independent tests of Eq. (9) on 41
  extra `(fixture,I,T,alpha)` combinations (excluding degenerate hits) gave
  `0` mismatches; the algebra also follows from symmetry of `S3` and monic
  `h_I`. Counterexample reproduces exactly: `353` vs `209` mod `1009` for
  `K=2, k=7, [1,5)`. Symmetric-interval checks reproduce `N=746` and
  `(alpha-x(3G))*N=F_[1,5]=689`. "Not a halving recursion; costs `O~(K)`"
  and the BDFLS comparison are correct.
- **Proved vs empirical / scope.** Section 5 generally labels the identities
  as exact and the finite counts/patterns/degrees as empirical; that is
  appropriate. No `O(n^{1/3})` claim or cryptographic-scale claim is made.

## Errors / corrections (all minor)

1. **`u=0` sample claim (factual nit).** Line ~219 says the `P_BC(u)` checks
   are "3/3 sample evaluations (including `u=0`)". The sampled points are
   `x(3G), x(5G), x(11G)`. `x(3G)=0` on both T101 cases, so `u=0` is included
   there; on T1009 the samples are `162, 793, 693`, all nonzero. Correct to
   "T101 samples include `u=0`; T1009 samples are nonzero".
2. **Eq. (9) missing nondegeneracy hypothesis.** "For a nonzero-index set
   `I`, translation `T=[t]G`" is not sufficient for a literal finite-product
   identity: one also needs `T notin +/-I` (so no `iG±T=O`) and
   `x(T) != x(iG)` for `i in I` (so the denominator resultant is nonzero).
   Under those conditions Eq. (9) is exact; without them both sides can
   become `0/0`/undefined.
3. **`Theta~(M^2)` / "proved barrier" wording (overclaim risk).** For the
   specified streaming resultant evaluator, `O~(M)` per `P_BC` times `2M`
   evaluations proves the **upper bound** `O~(M^2)`, and the materialised
   object has `Theta(M^2)` coefficients. No lower bound is proved against
   arbitrary streaming algorithms or arithmetic circuits; the counting
   obstruction covers only the materialised nested-resultant model. The Open
   section says this, but the Verdict/`Theorem`-style `Theta~(M^2)` phrasing
   should explicitly say "cost of this evaluator / model-conditional" rather
   than an unconditional time barrier.
4. **Degenerate-factor wording (imprecision, algebra correct).**
   `S4(Z,Y_*,Y_*,alpha)=Res(S3~(Z,Y_*),S3~(Y_*,alpha))` does not literally
   contain the degenerate form `S3~(Y_*,Y_*)`; the verified double root
   `Z=alpha` corresponds to the cancelled `B-C=O` branch / homogeneous
   infinity-root contribution via Eq. (6). No change to the identity or
   degree claims is needed.

## Summary

All requested numerical and algebraic checks pass: four-sign identity and
factorisation, `C_nondeg`/degenerate pair, `P_BC` degree `2M^2-1` and
resultant identity, `O~(M)` space / `O~(M^2)` time compressed evaluator (no
`O~(M)`), two-branch translation norm (with added nondegeneracy hypothesis),
`353 != 209` counterexample, symmetric interval `746/689`, orbit counts
`14/39/84` vs `11/31/69` (missed `3/8/15`, orbit mismatch `6/16/30`), controls
`84/91/798`, zero-set equivalence `0/0/0` over `106/106/1012` targets,
`E_BC` double-sign equality, and compressed-vs-fast `0` mismatches. The note
and toy support a correct negative/model-specific result; only the minor
edits above are recommended before citing.
