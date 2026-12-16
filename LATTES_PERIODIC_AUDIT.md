# Independent adversarial audit: `LATTES_PERIODIC_OPTION.md`

**Audit file:** `LATTES_PERIODIC_AUDIT.md`
**Audited:** `LATTES_PERIODIC_OPTION.md`, `lattes_periodic_toy.py`,
`lattes_periodic_output.txt`, `RESEARCH_LOG.md` Sec. 249.
**Status:** negative/stopping verdict is substantively supported, and no
positive `O(n^(1/3))`/ECDLP claim is present. However the write-up/output has
one concrete arithmetic error, one literal rational-postcritical contradiction,
a coset-size wording error, an optimistic phase-BSGS cost model, and some
hardcoded/indirect implementation checks. Details below. No existing file was
modified.

## 1. Dynamics claims verified

- **Lattes formula and critical sextic.** For
  `N=x^4-2ax^2-8bx+a^2`, `D=4(x^3+ax+b)`, symbolic differentiation gives
  `N'D-ND' = 4*C6` with exactly the stated monic sextic
  `C6=x^6+5ax^4+20bx^3-5a^2x^2-4abx-a^3-8b^2`. Nonsingularity of
  `y^2=x^3+ax+b` (`p>3`) gives `gcd(C6,D)=1`; the six x-critical points are
  `x(E[4]\E[2])` (12 points paired by +/-), simple, each with local degree 2.
- **Critical and postcritical sets, with the F_p distinction.**
  - Over `\bar F_p`: 6 x-critical points `x(E[4]\E[2])`; 3 critical values
    `x(E[2]\{O}) = roots(x^3+ax+b)`; postcritical set
    `P_phi = {infty} u roots(cubic) = x(E[2])` (4 points). `phi^{-1}(infty)`
    is `{infty}` plus the 3 critical values; `phi^{-1}` of each critical value
    is the two corresponding critical points, each double; `infty` is fixed
    and unramified with local multiplier 4.
  - Over `F_p` for odd prime-order `n=#E(F_p)`: `E[2](F_p)={O}`, so the cubic
    is irreducible and the 3 critical values lie in `F_{p^3}` (one Frobenius
    orbit). `C6` has no finite `F_p` root; the fixture factorizations are
    `[3,3]` (roots in `F_{p^3}`) or `[6]` (roots in `F_{p^6}`), never `F_p`.
    Thus there are **no rational finite critical points, no rational critical
    values, and no rational finite postcritical points**. The only rational
    postcritical point is `infty` itself, which **is** in `P^1(F_p)` and is
    postcritical/fixed. See correction C2.
- **Permutation / all rational points periodic.** Both `n` and
  `n'=2(p+1)-n` are odd, so doubling is bijective on `E(F_p)` and the twist
  subgroup; `phi` fixes `infty` and permutes both finite sectors. Exact script
  checks verify `phi(x([k]G))=x([2k]G)` for every `k`, full cycle decomposition
  of all `p+1` points, `X_E` cycles `= {infty} + C_E cycles of length L_E`,
  and twist cycles matching the recorded counts. Every rational point is
  periodic, the basin of `infty` is `{infty}`, and target period is constantly
  `L_E` with distance-to-cycle 0 and no finite target hit of `infty`.
- **Inverse quartic splitting `1+3`.** For every finite rational target
  `x0=x(Q)`, uniqueness of the rational preimage follows from `phi` being a
  permutation of `P^1(F_p)`; no rational critical point makes it simple; the
  residual cubic over `F_p` has no rational root, hence is irreducible
  (`1+3`). At `x0=infty`, the preimages are `{infty}` plus the irreducible
  cubic, also `1+3` projectively. Over `F_{p^3}`, all four x-preimages are
  rational (`E[2]` is rational there). Script verification of this is
  indirect (permutation + no rational critical point + cubic irreducibility);
  it does not explicitly factor each inverse quartic, but the implication is
  mathematically valid.
- **Cycles, cosets, power-residue label.** `H=<+/-2>` has order
  `2L_E=(n-1)/C_E`; `x(G)` has cycle length `L_E`; the `X_E^fin` points split
  into `C_E=(n-1)/(2L_E)` cycles of length `L_E`. Scalar blocks are exactly
  the cosets `kH` of size `2L_E`. Since `F_n^*` is cyclic, `H` is the unique
  subgroup of order `(n-1)/C_E`, hence equals the kernel of
  `k -> k^((n-1)/C_E) mod n`; its fibers are exactly the cosets and its image
  has size `C_E`. The script's exact set-equality and partition checks are
  valid. For uniform `k in F_n^*`, `MI(k; cycleID)=log2(C_E)` exactly; this
  is the entropy of a multiplicative quotient label, not extra additive-bit
  recovery (see wording notes).
- **QR when `n=1 mod 8`.** The quadratic character is trivial on `H=<+/-2>`
  iff both `-1` and `2` are squares mod `n`, i.e. `n=1 mod 8`. At T16001
  (`n=16193=1 mod 8`, `C_E=4`) `QR` is a nontrivial character on the
  quotient and `MI=1.0000` bit exactly; at T1009 (`n=1013=5 mod 8`) `QR(2)=-1`
  balances every coset exactly (`MI=0.0000`); T8009 (`n=3 mod 4`) correctly
  omits QR as not sign-invariant. `H=<2>` in the note is harmless shorthand
  only when `-1 in <2>`; the general definition is `H=<+/-2>`.

## 2. Dynatomic, cost, and statistical claims verified

- **Dynatomic polynomials.** Degrees `nu(m)=sum_{d|m} mu(m/d)4^d` are
  `4,12,60,240` for `m=1..4`; divisions `Phi_1=F_1`,
  `Phi_2=F_2/F_1`, `Phi_3=F_3/F_1`, `Phi_4=F_4/F_2` are exact. Rerun confirms
  all eight fixture factorization tables in the option/output are identical,
  all factors squarefree, degrees sum correctly, and linear-root counts match
  actual rational exact-period points: all zero except T3001 (`1,2,0,4`,
  from twist `3*5*199` torsion) and T8009 (`0,0,3,0`, from twist 7-torsion).
  Exact-period counts `12` (`x(E[5]\{O})`), `60=24+36`
  (`x(E[7])` + exact-order-9 points), `240=144+96` (`x(E[17])` + exact-order-15
  points) are correct, as is `4^m` finite fixed points of `phi^m`.
- **Costs verified.** Phase succeeds on fraction
  `L_E/N_pairs = |H|/(n-1)=1/C_E`; for `C_E=1`, `L_E=(n-1)/2` and
  `2 sqrt(L_E) ~ sqrt(2n)` (same `sqrt(n)` scale as x-only BSGS/rho; rho's
  `1.253 sqrt(n)` constant is better). Cycle-table formula
  `C_E*1.5*log2(n)+L_E` and all table entries/ratios reproduce exactly;
  `cycTab/rho` ranges from `4.868` (T101) to `25.190` (T4001), i.e.
  `4.87..25.19`. AM-GM lower bound `sqrt(2(n-1) log2 n)` to
  `sqrt(3(n-1) log2 n)` is correct for the stated scalar-multiplication cost
  model. The script only evaluates formulas; it does not implement/time the
  cycle-table, BSGS, or rho methods (clearly labeled as operation-scale
  diagnostic).
- **Controls/statistics verified.** Rerun reproduces every MI, control
  mean/sd, `z`, and `p_emp` exactly. Planted and `powcoset` controls attain
  `log2(C_E)` exactly (`3.4594, 1.5850, 2.0000`); random same-structure
  control means match finite-sample MI bias (e.g. T1009 QR control mean
  `0.0145` with real exact balance `0.0000`). Additive-feature rows stay
  within the random-partition tail in all three `C_E>1` fixtures; ranges
  quoted in the option table match output. `p_emp` is an upper-tail empirical
  p-value with floor `1/(R+1)` (`0.005` for `R=200`, `0.010` for `R=100`).
  These are finite-sample tests, not proofs of exact independence of cycle ID
  from additive residues; the note should not be read as claiming strict
  information-theoretic zero MI for additive features.

## 3. Rerun / determinism

- Command run in the workspace with output redirected outside it:
  `python -B lattes_periodic_toy.py` -> temp file
  `temp/lattes_periodic_rerun1.txt`
  (exit 0; internal `TOTAL RUNTIME: 45.579 s`, wall `47.28 s`).
- **Output content identical:** all `335` lines match the saved output
  exactly after normalizing the 8 `fixture runtime:` lines and the
  `TOTAL RUNTIME:` line. Fixed seed `20261216`, controls, MI values,
  factorizations, cycle counts, and text are fully deterministic.
- **Runtime not deterministic:** saved `36.850 s` vs rerun `45.579 s`
  internal (wall `47.28 s`) on this machine — normal wall-clock variation, not
  a content discrepancy. The phrase "deterministic wall time" (option line
  305) is inaccurate; runtime is wall-clock and varies by machine/load.
- No workspace file was modified by the rerun; `-B` avoided bytecode writes.

## 4. Required corrections and issues

**C1 (concrete arithmetic error, must fix).**
`#x(E[2^a]) = (4^a+4)/2` gives, for `a=1..4`,
`4, 10, 34, 130`, **not** `4, 10, 34, 136` (Burnside:
`(4^a+4)/2`; `a=4`: `(256+4)/2=130`). Exact levels are
`L_0=1, L_1=3, L_2=6, L_3=24, L_4=96`, summing to `130`.
Where wrong: `LATTES_PERIODIC_OPTION.md` line 110 (`..., 34, 136`);
`lattes_periodic_toy.py` line 596 (hardcoded string); and every per-fixture
line of `lattes_periodic_output.txt` containing `(4^a+4)/2 ... 4,10,34,136`
(lines 23, 56, 89, 132, 165, 198, 231, 273). The script prints this text
unconditionally without computing/asserting the tree counts; the formula in
the note is correct, only the listed value/list and script string are wrong.

**C2 (literal contradiction about rational postcritical points).**
The postcritical set contains `infty`, and `infty in P^1(F_p)` is rational.
Therefore statements that "no rational point meets the ... postcritical set
in `F_p`" (option lines 69-70), "no critical/postcritical point in `F_p`"
(output lines 17, 50, 83, 126, 159, 192, 225, 267; also reading of results
line 332-333), "critical values/postcritical points are non-rational"
(option lines 197-198), and the same wording in script lines 21-22, 577, 751
and `RESEARCH_LOG.md` line 6411-6412 are false if read literally. Correct
scope: **no finite/affine rational critical point, critical value, or
postcritical point; `infty` is the rational fixed postcritical point
(unramified, multiplier 4)**. The option line 10 wording ("...or finite
postcritical point is rational") is the correct one.

**C3 (coset size wording).** Option lines 155-157 say the coset `kH in
F_n^*/H` is "of size `C_E`". The coset has size
`|H| = 2L_E = (n-1)/C_E` (containing `L_E` x-pairs); the quotient/label set
`F_n^*/H` has size `C_E` (so the cycle label takes `C_E` values and has
entropy `log2(C_E)`). Option line 131 states the correct coset size
`2L_E`; line 156 needs the same fix. `RESEARCH_LOG` "kH mod H=<+/-2>" is
acceptable shorthand but can say `kH in F_n^*/H`.

**C4 (phase-BSGS cost model is optimistic, though verdict unaffected).**
`phasePhi=2 sqrt(L_E)` counts a giant step `phi^m` as one "phi evaluation".
With only the single-step degree-4 map oracle, naive giant stepping costs
`m` phi evaluations per giant and totals `L_E`; in the Lattes setting one can
implement the jump by lifting `x(Q)` to a curve point and scalar-multiplying
by `2^{+/-m} mod n` at `O(log n)` group operations per giant step, giving
about `O(sqrt(L_E log n))` group operations (still worse than `2 sqrt(L_E)`
and still `sqrt(n)` scale or worse). Thus the numeric `phasePhi` column and
the `~1.12x` `phasePhi/rho` ratio for `C_E=1` are optimistic lower bounds;
the conclusion (no speedup; rho better) is unchanged and strengthened. The
other cost-model caveats: `cycTab` assumes one scalar anchor per cycle is
chosen at cost `1.5 log2 n` group ops (anchor selection itself is not
implemented); the lower bound is for this model, not a universal lower bound
on arbitrary preprocessing.

**C5 (minor implementation/verification gaps and wording).**
- The script derives `1+3` splitting from permutation + no rational critical
  point rather than explicitly factoring every inverse quartic; this is
  mathematically sufficient, but output "verified for all x" overstates what
  was directly computed. Also `pmod(Nphi,cubic,p)!=[]` is weaker than
  `gcd(Nphi,cubic)=1`, though nonsingularity already prevents a 2-torsion root
  of `Nphi`.
- The script never independently counts `#E(F_p)`; it verifies `n` is prime,
  `nG=O`, and `((n-1)/2)G!=O`. For these fixtures `2n > p+1+2 sqrt(p)` and
  Hasse's bound force `#E(F_p)=n`, so the fixture data are valid, but this
  step is implicit rather than asserted.
- The inverse tree phrase "full 4-ary preimage tree attached to every
  odd-order periodic point" (option lines 111-113) is imprecise: such a
  periodic point has four preimages including its cycle predecessor, with
  three off-cycle branches then 4-ary branches; all are unramified there.
  Ramification occurs only over the three critical values, which are level-1
  points of the `infty` tree. The quantitative tree claims otherwise check
  out (apart from C1).
- Additive-feature wording should remain explicitly empirical: MI values are
  small positive finite-sample biases; "no additive scalar bits" means no
  excess over same-structure controls in these tests, not exact mathematical
  independence for all additive predicates. Likewise "cycle ID leaks only
  `log2(C_E)` bits" is the exact uniform-scalar MI statement for the cycle
  label itself; `x(Q)` of course already determines `k` up to sign.
- `H=<2>` at T16001 in option line 281 should be `H=<+/-2>` in general; at
  T16001 `-1` is a square, and the exact QR MI=1 follows because `QR` is a
  nontrivial character on the 4-element quotient.

## 5. `RESEARCH_LOG.md` Sec. 249 consistency

Sec. 249 matches the option/output on fixtures, cycle/coset/power-residue
claims, controls, QR, phase/cycle-table costs, ratios `4.87-25.19`,
dynatomic degrees/factorizations/linear counts, stopping verdict, and the
absence of any positive `O(n^(1/3))`/ECDLP claim (only disclaimers occur in
all audited files). The only substantive correction inherited by Sec. 249 is
C2: "no rational critical/postcritical points" must be "no rational
**finite/affine** critical or postcritical point; `infty` is rational fixed
postcritical." Sec. 249 does not state the erroneous `136` tree count.

## 6. Stopping verdict

**Supported.** Under the tested odd prime-order scope, rational dynamics are
a single permutation with no rational finite critical/postcritical branches;
cycle ID is exactly the multiplicative coset `kH`/power-residue label; no
additive scalar shortcut or sub-`sqrt(n)` cost was found; cycle-table cost
exceeds rho in every fixture; dynatomic and control checks pass. The negative
conclusion and "stop this tested direction" are justified once C1-C4 and
C2/C3 wording are corrected. No `O(n^(1/3))` or ECDLP claim is made or
supported.
