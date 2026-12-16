# LATTES_PERIODIC_FIX_NOTE.md

**Date:** 16 Dec 2026
**Task:** apply the corrections from `LATTES_PERIODIC_AUDIT.md` to the Idea 13
artifacts. Modified only `LATTES_PERIODIC_OPTION.md`,
`lattes_periodic_toy.py`, and `lattes_periodic_output.txt`; created this note.
No other workspace file (including `RESEARCH_LOG.md`) was modified.

## Corrections applied

1. **C1 tree counts.** `#x(E[2^a])=(4^a+4)/2` now states
   `a=1..4 -> 4,10,34,130` (not `...,136`), with exact levels
   `L_0..L_4=1,3,6,24,96` summing to 130. Fixed in:
   - `LATTES_PERIODIC_OPTION.md` (tree bullet and audit/status section);
   - `lattes_periodic_toy.py`: the levels and cumulative counts are now
     computed and asserted (`tree_levels == [1,3,6,24,96]`,
     `tree_cum == [(4**a+4)//2] == [4,10,34,130]`) before printing;
   - `lattes_periodic_output.txt`: all eight per-fixture tree lines now show
     `L0=1, L1=3, L2=6, L3=24, L4=96` and `4,10,34,130`.
   No occurrence of `136` remains in the option, script, or output.

2. **C2 postcritical wording.** `infty` is now consistently stated to be
   rational, fixed, and postcritical (unramified, local multiplier 4). The
   artifacts state that there is no rational finite/affine critical point,
   critical value, or finite postcritical point (and no finite preperiodic
   point). The contradictory literal phrasings ("no rational point meets the
   postcritical set", "no critical/postcritical point in F_p",
   "critical values/postcritical points are non-rational") were removed from
   the option, script docstring/output, and regenerated output reading.

3. **C3 coset size.** `cycle ID(k)` is the coset `kH` in the quotient
   `F_n^*/H`; the coset itself has size `|H|=2L_E=(n-1)/C_E` (containing
   `L_E` x-pairs), while the quotient/label set `F_n^*/H` has size `C_E`.
   Corrected in option items/verdict and output reading. The uniform-scalar
   exact MI statement (`log2(C_E)` for the label alone; `x(Q)` already fixes
   `k` up to sign) is stated explicitly.

4. **C4 phase-BSGS cost.** The numeric `phasePhi=~2sqrt(L_E)` column is
   retained but explicitly labeled an optimistic lower bound because a BSGS
   giant jump is not one `phi` evaluation. Option, script output, and reading
   now note: naive giant stepping costs `m` `phi` evaluations per jump and
   `~L_E` total; lifting `x(Q)` to a curve point and scalar-multiplying by
   `2^{+/-m} mod n` costs `O(log n)` group operations per giant step, hence
   `~sqrt(L_E)*log2(n)` group operations (`O(sqrt(L_E) log n)`, audit
   shorthand `~O(sqrt(L_E log n))`), still worse than `2 sqrt(L_E)` and
   `sqrt(n)`-scale or worse. The verdict is unchanged/worse; the per-fixture
   cost caveat lines print the adjusted estimates. The `cycTab` anchor
   selection and model-specific
   `sqrt(n log n)` lower-bound caveats were added as well.

5. **C5 minor items.**
   - **Explicit 1+3 verification:** for every finite `x in F_p`, the script
     now builds the inverse permutation, takes the unique rational preimage
     `r`, divides `N(X)-xD(X)` by `X-r`, and asserts
     `gcd(q, X^p-X)=1` (residual cubic irreducible); `x=infty` is covered by
     `{infty}` plus the irreducible cubic. The output reports the finite `x`
     count (`p` for each fixture).
   - **Stronger gcd:** `pmod(Nphi,cubic,p)!=[]` was replaced by
     `len(pgcd(Nphi,cubic,p))==1`.
   - **Hasse order certification:** the script asserts the exact integer
     inequality `(2n-(p+1))^2 > 4p` (with `2n>p+1`) and documents that
     `ord(G)=n` plus Hasse forces `#E(F_p)=n`; output and option state this.
   - **4-ary tree wording:** replaced "full 4-ary preimage tree attached to
     every odd-order periodic point" by the precise statement: four
     unramified preimages (cycle predecessor plus three off-cycle 4-ary
     branches); ramification occurs only over the three critical values, the
     level-1 points of the `infty` tree.
   - **Empirical additive features:** wording now says additive-feature MI
     rows are finite-sample empirical tests with no excess over
     same-structure controls in these fixtures, not a proof of exact
     independence for all additive predicates.
   - **Wall-clock wording:** content determinism (fixed seed 20261216) is
     distinguished from non-deterministic wall-clock runtime in option,
     script header/docstring, and output.
   - **`H=<2>`:** changed to `H=<+/-2>` at T16001, noting both `-1` and `2`
     are squares when `n=1 mod 8`.

## Rerun, diff, and determinism

- Command: `python -B lattes_periodic_toy.py` (ASCII output redirected to
  `lattes_periodic_output.txt`), exit 0.
- Regenerated output has 360 lines (original 335). Saved `TOTAL RUNTIME:
  33.042 s`; a second rerun reported `TOTAL RUNTIME: 32.877 s` (wall 33.32 s).
- Normalized comparison (8 per-fixture runtime lines and `TOTAL RUNTIME`
  replaced) between saved output and second rerun: 0 differences, 360/360
  lines identical.
- Diff against the pre-fix output: all cycle/coset checks, critical
  factorizations, dynatomic factor tables, MI/control rows, summary cost
  numbers and ratios (`4.868..25.190`), and all arithmetic values are
  unchanged. Changed lines are the intended tree/postcritical/inverse/Hasse
  corrections, added phase/cost caveats, and updated summary/reading prose.
- The script's explicit 1+3 checks and Hasse/tree assertions all pass; no
  statistical values or seeds changed.

## Stopping verdict / non-claims (unchanged)

The stopping verdict stands: on the tested ordinary odd prime-order curves,
rational dynamics give only the multiplicative coset label and no sub-`sqrt(n)`
algorithm; cycle-table cost exceeds Pollard-rho in every fixture
(`4.87..25.19`). The phase-BSGS cost correction only strengthens the negative
cost conclusion. No `O(n^(1/3))`, sub-`sqrt(n)`, or ECDLP claim is made or
supported.
