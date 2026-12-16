# Independent adversarial audit: `EXT6_HYBRID_DESCENT_OPTION.md`

Audited files (read-only): `EXT6_HYBRID_DESCENT_OPTION.md`,
`ext6_hybrid_descent_option_toy.py`, `ext6_hybrid_descent_option_output.txt`.
Re-ran `python ext6_hybrid_descent_option_toy.py`: wall **29.56 s** (recorded 29.49 s);
all deterministic counts/ranks/verification flags reproduced exactly; timings vary with load
(see below). No existing files modified; only this audit was created.

## Bottom line

The core mathematical/cost-model claims are **sound**: H1/H2 equations, unknowns, degrees,
factor-base sizes, yields, plain and double-large-prime exponents; direct m=5/6 and subset-FB
exponents; T6 and relative T6/2 exponents; GM/JV literature formulas and the main negative
conclusion (no intermediate-field or trace/norm/two-stage win over direct m=5/6 ideal, and no
prime-field claim). The toy data and verification claims are **reproducible and correct**.
There are, however, several real errors/overclaims to correct: (i) a substantive
**coverability misstatement** about GHS/Joux–Vitse curves; (ii) a **solver-cost overclaim**
(q^{o(1)}-style) for the implemented GCD toy solvers; (iii) **trace/Frobenius claims applied
to the generic toy curves**, where E is not defined over the subfield; plus attribution,
terminology and formula-typo issues. The bottom-line verdict survives all corrections.

## Verified

- **Equations/unknowns/degrees.** Semaev S_m degree per variable `2^{m-2}`, total
  `(m-1)2^{m-2}`: m=2 -> 2,4; m=3 -> 4,12; m=5 -> 16,80; m=6 -> 32,192. H1 (r=2,m=3):
  6 scalar unknowns, 6 scalar F_q equations (3 F_{q^2}-equations), deg<=4 per K2-variable,
  total deg<=12. H2 (r=3,m=2): 6 scalar unknowns/equations (2 F_{q^3}-equations, bidegree
  (2,2)), deg<=2 per scalar variable, total deg<=4. Table 1 entries match.
- **Yields/factor-base/attempts.** `B_x~q^r/2`, `|F_r|=2B_x~q^r`;
  `p~|F|^m/(m!q^6)=q^{mr-6}/m!`. H1 1/6, H2 1/2, direct m=6 1/720, direct m=5
  1/(120q), direct m=2 1/(2q^4), T6 1/120. Attempts `(m!/2)q^{6-(m-1)r}`: H1 3q^2,
  H2 q^3, m=5 60q^2, m=6 360q, m=2 q^5; all table entries correct.
- **Exponents (all heuristic, conditional on S=q^{o(1)}).** H1 plain q^4 (LA q^4; relation
  collection q^2*S), LP `(q^2)^{2-2/3}=q^{8/3}`, memory q^2. H2 plain q^6 (LA q^6), LP
  `(q^3)^{2-2/2}=q^3` = generic BSGS for N=q^6, memory q^3. Direct m=6: plain q^2, LP
  `q^{2-2/6}=q^{5/3}`; direct m=5: plain q^2, and the note is right to withhold q^{5/3}
  because the 1/q yield penalty breaks the balanced GPV LP exponent without a separate
  rebalancing. Subset-FB minimization `B^2+N/B^{m-1}` gives `B~q^{6/(m+1)}`: m=6 q^{12/7},
  m=5 constrained q^2, H1 q^3, H2 q^4, m=2 constrained q^5; q^{12/7}>q^{5/3} and H1/H2
  subset q^3/q^4 still lose. Sparse Wiedemann accounting (time B_x^2=q^{2r}, memory B_x=q^r)
  is consistent with table/verdict; dense Gaussian is toy-only (B_x<=70).
- **T6 / relative T6.** GM system for n=6: 11 equations (6 Weil-descended Semaev + 5
  factor-base) in 10 unknowns, each degree <= `(n-1)2^{n-2}=80`; factor base curve size ~q;
  yield 1/5!=1/120, attempts ~120q, plain q^2; double-large-prime formula
  `(((2n-2)(n-1)2^{n-2}+1 choose 2n-2)^omega (n-1)! q^{2-2/(n-1)})` matches GM Thm 4.2
  and extrapolates to q^{8/5} (1.6 vs 5/3, gain q^{-1/15}); T6 only exponent below direct
  q^{5/3} (q^{12/7}=1.714>5/3). Caveats (E/F_q, composite n, prime-n theorems/exceptions)
  are correctly flagged. Relative T6/2 over F_{q^2} (GM with Q=q^2,n'=3): 5 eqs, 4 unknowns,
  degree<=4, FB size q^2, plain q^4, LP = Q = q^2 (=BSGS for group q^4), no gain; T6/3
  (n'=2) has dimension 1 over F_{q^3} and GM does not apply. Correct.
- **Norms / two-stage / mixed partitions.** Norms are multiplicative, not additive, and
  trace/norm conditions on x are non-homomorphic (e.g. `Tr_{6/2}(x) in F_q` gives dimension 5
  over F_q, B~q^5, LA q^{10}); correct. Two-stage descent leaves the stage-2 6-equation
  degree-16/32 direct system, same ~1/q yield for m=5, k=O(1) sub-targets; mixed partitions
  have union FB >=q^2 and LA >=q^4; conclusions correct.
- **Literature.** JV ePrint 2011/020 (EUROCRYPT 2012) Table 1 verified: decompositions on
  `E((F_{p^2})^3)` O(p^{8/3}), memory O(p^2); `Decomp on Jac_H(F_{p^2}), g=3` and
  `Jac_H(F_{p^3}), g=2` O(p^{5/3}), memory O(p); 6 vars/6 eqs and 12 vars/12 eqs quadratic
  systems (JV also mentions 8/10 and 16/18 variants); base F_{p^3} explicitly gives no
  advantage; direct decomposition on E(F_{p^6}) with base F_p is "completely out of reach"
  in practice due to hidden constants. GM arXiv:1405.1059 formulas, Prop. 2.3, Prop. 2.7,
  Theorem 4.2, and relative-tower use verified against the source.
- **Toy run.** q=3: A=250,B=669,n=757; Bx direct 3, K2 7, K3 15. q=5: A=7903,B=12750,
  n=15619; Bx 5,12,70. Subfields/coords checks 25/25 each; H2 validation 8/8 and 3/3;
  H1 validation 8/8 and 2/2; Semaev sum checks H2 8/8, H1 5/5 both q. Component scans exact:
  q3 H2 31 / 31; q3 H1 110/46, 43/0, 31/0; q5 H2 138/120, 0/2; q5 H1 572/725, 18/18, 0/0.
  End-to-end deterministic values reproduced exactly: q3 m2 att166 rel5; H1 att13 rel19
  sols82 nonfb6 wit96; H2 att47 rel36 sols68; q5 m2 att3095 rel7; H1 att127 rel15 sols75;
  H2 att234 rel151 sols299; ranks 4/8/16/6/13/71; solved=True, verified=True (alpha=alpha_true
  and [alpha]G=Q), spurious=0, verif_fail=0 for every run. Stages averages match recorded
  output (H1 q5 625/398.69/24.17/0.59; H2 q5 125/1.27; etc.). q3/q5 BSGS adds 54/125 verified.
  Direct m=5 rows match `m5_ext6_output.txt` (att 11/75, rel 8/9, solver 12.19/134.24 ms/att,
  total 0.15/10.21 s, q5 curve search 23.04 s). Recorded timings match the output file:
  q5 H2 4.458 ms/att, 1.184 s, LA 117.7 ms; H1 189.651 ms/att, 24.096 s; rerun 180.40 ms/att,
  22.92 s and 5.807 ms/att, 1.550 s (BSGS 52.96 ms under load), i.e. H1 timing reproducible
  within ~5%, H2 same order with machine-load noise; deterministic claims exact. Arithmetic
  checks: 134.24/4.458=30.1x, 10.21/1.184=8.6x, 1.184s/1.08ms~1096x; correct.

## Errors / corrections

1. **GHS/JV coverability characterization (substantive, lines 72–76, 193–199, 428–434).**
   The note says GHS+decomposition requires "E defined over an intermediate subfield" /
   "a curve defined over an intermediate subfield", and argues prime-order E(F_{q^6}) with
   A,B outside proper subfields cannot be of this form. This is wrong for Joux–Vitse. JV
   requires the **cover curve H** to be defined over F_{q^2} or F_{q^3}; E itself is a curve
   over F_{q^6} whose coefficients A,B need not lie in any proper subfield. JV's vulnerable
   genus-3 form (their eq. (3): y^2=h(x)(x-theta)(x-theta^q), q=p^2) is an E/F_{p^6} curve
   generally outside F_{p^2}; such curves are a special locus (Theta(q^2) of q^3 curves;
   ~1/p^2 fraction directly vulnerable; genus-2 Scholten form over F_{p^3} for large
   fractions of curves, plus isogeny walks). The parenthetical "E(F_{q^2}) would be a proper
   subgroup so prime n~q^6 is impossible if E is defined over F_{q^2} or F_{q^3}" is true
   but irrelevant: it only rules out E defined over a subfield, not GHS-coverability.
   Correct statement: GHS+decomposition applies to special coverable curve families (or
   isogeny walks) over F_{q^6}, not to a generic curve; generic A,B outside subfields are
   not coverable with high probability, but for a different reason than being outside
   subfields. Also the literal JV row "Decompositions on E((F_{p^2})^3)" assumes E/F_{q^2};
   H1 is a generic-E Weil-restriction variant with the same equations/cost, not literally
   the JV base-change instance (line 42 attribution should be phrased as "same
   equation/cost model as").
2. **Implemented solver cost overstated as q^{o(1)}-style (lines 157–162, 405–408, 454–458;
   Table 1 line 147).** In the toy code, H2 calls the GCD solver for every x1 in K3: q^3
   slices per attempt (27 at q=3, 125 at q=5). H1 calls `f4_poly_z` for every (x1,x2) in
   K2^2: q^4 pairs per attempt (81/625). These are **q^3 and q^4 per-attempt work**, not
   q^{o(1)}. With the implemented solvers H1's plain total is `q^2 attempts * q^4 =
   q^6` (pair scans dominate), not the Table 1 q^4; H2's is q^6 either way. Table 1's q^4
   for H1 is a legitimate *conditional* LA-only model under an unimplemented
   target-specialized elimination/root-finder with S=q^{o(1)}; the note's claims that the
   exact GCD solvers are "q^{o(1)}-style" and "already achieve small per-attempt polynomial
   work" (lines 406–407, 454–458) are false/misleading. The note's own admission that H1
   does 625 `f4_poly_z` calls/attempt (line 384) contradicts the q^{o(1)} wording. A true
   constant-size elimination/FGLM/factorization solver over K would be needed for the
   conditional H1 q^4 exponent; not implemented.
3. **Trace-zero/Frobenius discussion applied to non-subfield toy curves (lines 248–274).**
   For the toy curves A=250,B=669 and A=7903,B=12750, `A^{q^i}!=A` and `B^{q^i}!=B` for
   i=1,2,3: E is not defined over F_q, F_{q^2} or F_{q^3}. Therefore E(F_{q^2}), E(F_{q^3})
   as subfield subgroups and the group traces `Tr_{6/2}`, `Tr_{6/3}` are not defined on
   E(F_{q^6}) (Frobenius q^2/q^3 does not preserve E), so the sentence "For the existing toy
   curves n is prime ... with gcd(n,#E(F_{q^2}))=..." is not meaningful for these curves.
   The abstract argument is valid only when E is defined over the relevant subfield (E/F_q
   or E/F_{q^2}): for an n-torsion point with n coprime to the subfield order, Tr(P)=O. Note
   that E/F_q with prime #E(F_{q^6})~q^6 is impossible anyway (subfield orders divide it),
   though a prime n-subgroup of E/F_q with n outside those orders can exist. Similarly the
   Frobenius-orbit paragraph (lines 266–274) presupposes E defined over the base subfield:
   for generic toy curves, factor-base points x in F_q (or F_{q^2},F_{q^3}) are not
   Frobenius-stable (their y-coordinates lie in F_{q^6}, not F_{q^2}); `{±P}` is only the
   sign/x-orbit, not a Frobenius orbit. Conditional on E/F_q, the conclusion "Galois orbits
   save only constant factors (for fixed r), generic-target equations not invariant" is
   correct.
4. **H1 "quartics" terminology (lines 29–30, 147, 186; script docstring lines 11–12).**
   The three F_{q^2}-equations of H1 have degree 4 *in each variable* and total degree 12
   (over F_{q^2} and over F_q), not total degree 4; calling them "3 quartics over F_{q^2}"
   conflicts with the correctly stated total degree 12. H2's "2 biquadratics" (bidegree
   (2,2), total 4) is accurate. Say "3 degree-4-per-variable (total degree 12) equations".
5. **Attribution (lines 77–78, 91–92).** "Joux–Vitse 2014 symmetrized summation
   polynomials" is actually **Faugère–Huot–Joux–Renault–Vitse**, "Symmetrized summation
   polynomials: using small order torsion points to speed up elliptic curve index calculus"
   (EUROCRYPT 2014; ePrint 2014/806). Reduced arity m=d-1 is Joux–Vitse 2012 (also noted
   in GM Remark 3.3); generic F4/F5 is Faugère's. Correct the author list. The rest of the
   standard-literature attribution is accurate.
6. **Two-stage yield formula typo (lines 282–283).** Writes yield
   `~(q^r)^m/(m! q^6)` for `x_i in F_q`; since the stage-2 factor base is F_q it should be
   `q^m/(m! q^6)` (=~1/(120q) for m=5). As written with r=2 it exceeds 1. The conclusion
   that restricting target x to a subfield does not reduce the 6 scalar equations or their
   degree 16/32 (and leaves the direct solver bottleneck) is correct.
7. **T6 characteristic-3 wording (lines 227–229).** Finite-field extensions in char 3 are
   separable (`F_{q^6}/F_q` is separable); the real issue is that the trace isogeny
   `Tr=1+phi+...+phi^5` has differential `[6]=0` in char 3 (3|6), so it is inseparable as
   an isogeny, and GM's prime-n hypotheses/explicit char-not-2,3 formulas fail. Also GM
   Prop. 2.7 is stated for all odd prime n (with subset relation; exact equalities/exceptions
   spelled out for n=3,5), not only n=3,5. The rest of the T6 caveat list is right.
8. **Minor wording (line 190).** "valid sub-generic (H1) or generic-level (H2) attacks"
   is true only for the LP exponents (H1 LP q^{8/3}<q^3; H2 LP q^3=BSGS); plain H1 q^4 and
   plain H2 q^6 are both worse than BSGS q^3. Qualify explicitly.
9. **Minor constant/convention note (line 220).** T6 "attempts ~120q" uses `|F|~q` and
   needs ~q/2-or-q relations, whereas other rows use `B_x~q/2`; this shifts only a constant
   factor (plain q^2 unchanged), not an error. Likewise T6 `~q^5` points holds up to a
   bounded factor when 2 or 3 divides #E(F_q) (Tr image can be smaller than E(F_q)).

## Proved vs heuristic / scope

- **Exact/proved:** toy finite-field computations (factor bases, subfield coordinate
  checks, GCD solver vs full enumeration, signed point-sum relation checks, verified DLPs,
  spurious=0), Semaev polynomial degree/resultant identities for toy equations, weights/
  unknown/equation counts, GM/JV stated formulas as literature citations, field-norm
  non-additivity, trace vanishing *conditional on subfield-defined E with coprime orders*.
- **Heuristic/unproved:** all asymptotic exponents (q^2, q^{5/3}, q^4, q^6, q^{8/3}, q^{12/7},
  q^3, q^8/5), yield probabilities `|F|^m/(m!N)`, sparse-LA time/memory, S=q^{o(1)}
  per-attempt solver assumption (not achieved by the toy solvers), double-large-prime
  rebalancing, T6 extrapolation to composite n=6, relative-tower applicability/extrapolation.
- **Scope:** family-specific extension-field track only. No prime-field P-256/secp256k1/
  Curve25519 claim and no prime-field O(n^{1/3}) claim appears; plain q^2=n^{1/3} is only
  for the N=q^6 extension family and is correctly scoped. No existing file was modified;
  only this audit file was added.
