# Independent adversarial audit: polynomial-in-index / variable-coefficient bounds

Audited read-only: `POLY_RECURRENCE_BOUND_OPTION.md`, `poly_recurrence_bound_check.py`,
`poly_recurrence_bound_output.txt`.

## Bottom line

**Accept with qualifications; no fatal algebra or metric error found, and no ECDLP/DLP claim is made.**
The core results are correct in the stated clean range: the conditional divisor bound (2.1), the
`f≡0` counter-identities, the polynomial-in-`m` rank criterion and dimension threshold, order-1
interpolation, the homogeneous fit, and the exact single-term bound. All empirical counts and ranks
reproduce exactly. The corrections below are about overstatements, implicit hypotheses, and
proved-versus-empirical wording; none overturns the main conclusions.

## 1. Model (A): divisor bound and explicit identities

### Verified

- **Pole degree / divisor bound (Theorem 1).** For `f=Σ h_j X_j`, `X_j=x(P+jG)` has pole divisor
  `2[-jG]` (`3[-jG]` for `y`). Pole divisors of a sum are bounded coefficientwise by the sum of
  term pole divisors, so
  `deg(f)_∞ ≤ Σ_{h_j≠0}(B_j+ρ)`, with `ρ=2` for `x`, `ρ=3` for `y`. If `f≠0` and all `mG`
  (`m∈S`) are distinct (G order n) and avoid poles of `f`, then `f(mG)=0` on S gives
  `M≤deg(f)_0=deg(f)_∞` on genus 1. This is a valid **conditional** theorem.
- **Constants (`B_j=0`).** With distinct offset residues `j mod n`, a nonzero constant combination
  has an uncancelled leading pole at each `-jG`, hence `f≠0` and `M≤ρs` (`2s` for `x`, `3s` for
  `y`). The distinct-residue / `d<n` hypothesis is needed (see correction C5).
- **Unnormalized identity.** `h_0=-X_1=-x(P+G)`, `h_1=X_0=x(P)` gives `f≡0`, `B_0=B_1=2` for `x`
  (`3` for `y`), RHS of (2.1) `8` (`12` for `y`), and scalar recurrence
  `(-s_{m+1})s_m+s_m s_{m+1}=0` on all valid finite order-1 rows (`m=1..n-2`). Independently
  checked 50/50 on T101/T211 for both `x` and `y`. It is genuinely unnormalized/homogeneous; both
  coefficients are nonconstant rational functions of `P`.
- **Monic ratio.** `h_0=1`, `h_1=-X_0/X_1=-x(P)/x(P+G)` gives the exact identity `X_0+h_1X_1≡0`
  where defined. For `x`, `B_1=4` generically (two simple poles over the zeros of `X_1`, plus the
  order-2 pole at `O`). It is 4 on both fixtures: `x(G)≠0` (78, 155) and
  `x(G)≠a^2/(4b)` (23 vs 78 on T101; 85 vs 155 on T211, excluding `G=±2T_±` zero cancellation).
  Independent check: T101 `x` finite on 49/50 rows (failure `m=2`, `s_3=0`, `s_2≠0`), T211 `x`
  finite 50/50; relation holds on every finite row.
- **Zero indices.** Independently enumerated: T101 `x` zeros at `{3,104}`, T211 `x` zeros at `{}`,
  and `y` zeros at `{}` for both fixtures. Thus at most two obstructing rows for a fixed monic
  order-1 normalization, matching the note.
- **Fixtures valid.** T101 `(101,59,6,107,(78,4))`, T211 `(211,166,158,227,(155,121))`: nonzero
  discriminants (`45`, `202 mod p`), `G` on curve, `n=107,227` prime, subgroup enumeration closes
  with `n` distinct points.

### Corrections / caveats (A)

- **C1 (reporting mismatch; not a false mathematical claim).** The script checks only the
  *unnormalized* identity for `y`; it does not execute or print the monic ratio for `y`. In §4,
  “all `y` checks are 50/50” is true for the checks actually run, but if read as including the monic
  ratio: for `y` that ratio has pole degree `B_1=6` (triple pole at `O` plus three simple poles at
  the three 2-torsion zeros of `Y_1`), not `B=4`. I independently verified the monic `y` ratio is
  finite and holds 50/50 on both fixtures. The note should state `B=6` for monic `y` and label the
  missing check explicitly, or add it to the script.
- **C2 (overstatement).** “Shifting the denominator/using another offset moves, but does not
  eliminate, the at most two zero rows” is too strong as stated for a fixed finite prefix. On T101
  `x`, prefix `m=1..50`, the shifted monic support `{2,3}` with `h_2=1`,
  `h_3=-X_2/X_3=-x(P+2G)/x(P+3G)` has `B=4` generically and is finite and exact on **50/50** rows
  (verified), because zero indices `3,104` are avoided by `m+3∈{4..53}`. The statement survives in
  the weaker form: for the fixed order-1 window `{0,1}`, monic normalization (`p_0=1` or `p_1=1`)
  has one failure on T101 prefix 50; and for the full maximal prefix `1..n-2`, every fixed offset
  `j` has at least one zero row (zeros `3,104`). It should also be noted that at a row where both
  numerator and denominator vanish, `0=0` is vacuous rather than a failure.
- **C3 (generic pole degree).** `B_1=4` for the monic `x` ratio is generic, not universal: if
  `G=±2T_±` (zero cancellation between `X_0` and `X_1`) or special small-order coincidences occur,
  the pole degree can drop (e.g. some `n=3` cases give 3). For T101/T211 it is exactly 4.
- **C4 (implication correctly drawn).** The unnormalized `B=2` identity cannot be made monic at
  `B=2`; monic normalization raises the pole degree to 4 (`x`) or 6 (`y`) and may fail at up to two
  zero rows. Nevertheless bounded-pole rational coefficients still give no unconditional lower
  bound because the unnormalized homogeneous identity fits all valid rows. The note's conclusion
  and its `f≠0` qualifier are correct.

## 2. Model (B): polynomial-in-index linear algebra

### Verified

- **Matrix and rank criterion.** With
  `B_{I,S,r}(m,(j,k))=s_{m+j}m^k` (`0≤k≤r`), `N=|I|(r+1)`, equation (R) is `Bc=0` for
  `p_j(m)=Σ_k c_{j,k}m^k`. Thus a nonzero solution exists iff `rank B<N`. In the clean range
  (`r<p`, `M<p`, distinct `m mod p`, finite rows), nonzero `c` is equivalent to `p_j` not all the
  zero polynomial, so the equivalence is exact.
- **Theorem 2 / `M<N` dimension claim.** If `M<N`, then `rank B≤M<N`, so a nonzero kernel vector
  exists for every data (and clean-range polynomial recurrence). If `M≥N`, a nonzero recurrence
  exists iff `rank B<N`; `rank B=N` (full column rank) is exactly nonexistence. Correct.
- **Degree/order thresholds.** For full window `s=d+1`, `N=s(r+1)`, the strict inequality gives
  `r_dim=floor(M/s)` and `d_dim=floor(M/(r+1))`; verified with exact off-by-one checks:
  `M=52,s=2 ⇒ r_dim=26` (`r=25,N=52` not `>M`; `r=26,N=54` yes); `M=5,s=2 ⇒ r=2` (`N=6>5`);
  `r=0 ⇒ d≥M` (`M<d+1`). No degree-convention error: `deg p_j≤r` means `r+1` coefficients.
- **Trivial order-1 interpolation.** On `M` rows with distinct `m mod p`, interpolating
  `-s_{m+1}` and `s_m` with degree `≤M-1` gives a fit on all rows using `2M` coefficients. With
  `p_1=1`, `p_0=-s_{m+1}/s_m` has degree `≤M-1` where `s_m≠0`; for odd prime `n`, `y(kG)≠0` for
  all nonzero `k` (no 2-torsion in an odd-order subgroup), so this works for every clean-range
  prefix. For `x`, at most two `x`-zeros can obstruct; T101 zeros `3,104` (so one obstruction at
  `m=2` in prefix 50 for `p_1=1`; two possible rows overall), T211 none. Verified.
- **Homogeneous dimension fit.** `r=floor(M/s)` gives `N=s(r+1)>M`, hence a nonzero kernel for any
  `M` rows in the clean range; order 1: `r=floor(M/2)`. At `M=5,s=2,r=2`, `N=6>5`; this is a valid
  counterexample to extending the constant-coefficient `M>4` bound for `x` to degree-2 polynomial
  coefficients. The comparison with constant `r=0` (`B_j=0`) bound `M>2s`/`M>3s` is correct.
- **Single-term `d=0` bound.** With `Z=#{m∈S:s_m=0}` and `p_0(m)s_m=0` on `M` distinct residues,
  `M<p`, `r<p`, the nonzero rows `M-Z` are distinct roots of a nonzero `p_0`, so a nonzero
  degree-`≤r` solution exists iff `M-Z≤r`, i.e. `M≤r+Z`. Attained by the product polynomial of
  degree `M-Z`; the all-zero edge case `M=Z` works with `p_0=1`. For `x`, zero divisor degree 2
  gives `Z≤2`, hence `M≤r+2`; for `y`, `Z≤3` on `E`, and `Z=0` for odd prime `n` (so `M≤r`), while
  `n=2` gives `Z=1`. Fixture checks: T101 `x`, `M=8`: `Z=1`, first degree `r=7`; T101/T211 `y`
  and T211 `x`: `Z=0`, first degree `r=8`. Independent product-polynomial checks pass. The bound
  is correct under its stated clean-range hypotheses (and is not claimed for `s≥2, r≥1`).
- **Common factors / zero rows (intent correct).** A common factor `g` makes rows at its `F_p`-roots
  vacuous; a row with all `s_{m+j}=0` is a zero matrix row and imposes no condition. The rank
  criterion handles both automatically.

### Corrections / caveats (B)

- **C5 (real false statement in §3b common-factor paragraph).** “normalize monically so no common
  factor exists” is false for a monic degree-`r` coefficient: e.g. `p_0(m)=p_1(m)=m` are monic and
  share factor `m` (or `p_0=m^2,p_1=m^2`). Monic normalization of a positive-degree polynomial does
  not imply primitive. Fix: say **normalize primitively** (divide by
  `gcd(p_0,...,p_d)`) or fix a **constant** coefficient `p_{j0}=1` (then any common divisor
  divides 1). Also refine “at the `t` roots of `g`” to “at at most `t` distinct `F_p`-roots of
  `g` that lie in `S`”, and note that after dividing out `g` of degree `t`, the reduced recurrence
  holds only on the rows where `g(m)≠0` (not necessarily at the vacuous root rows).
- **C6 (implicit hypothesis in the `r=0` unconditional bound).** The constant-coefficient divisor
  bound (`M>2s` for `x`, `M>3s` for `y`) needs `d<n` (or distinct offsets `j mod n` for sparse
  supports). If offsets collide mod `n`, `X_{j+n}=X_j`; e.g. `I={0,n}` with `c_0=1,c_n=-1` gives
  `f=X_0-X_n≡0` and a vacuous constant recurrence on all rows. The note mentions distinct residues
  in §2 but should repeat it in the §3c `r=0` statement (and in the §5 proved summary).
- **C7 (clean-range qualification for “every finite prefix”).** The clean range requires `M<p`
  (and distinct `m mod p`). T101 has `p=101<n=107`, so valid prefixes extend to `n-2=105>p`.
  “works on every finite prefix” for monic `y` interpolation is false literally outside the clean
  range: at `M=102`, rows `m=1` and `m=102` have the same residue mod 101, but
  `-s_{m+1}/s_m` is `84` at `m=1` and `65` at `m=102` (T101 `y`), so no polynomial function `p_0`
  over `F_101` can fit both; degree-`≤101` interpolation with `p_1=1` is obstructed. Restrict such
  claims to `M<p` clean prefixes (or explicitly reduce modulo `m^p-m`; then a nonzero coefficient
  vector can represent the zero function, e.g. multiples of `m^p-m`, as the note itself warns).
  The homogeneous kernel existence `M<N` remains valid for nonzero coefficient vectors with
  `r<p` even when `m` repeats, but the monic/interpolation statements need the qualifier.
- **C8 (§5 “proved” overstatement for monic systems).** The `N-1` / `U` parameter thresholds are
  **generic/full-row-rank** statements, not unconditional for arbitrary data. §3b correctly says
  “generically solvable” and “full-row-rank”; §5 lists them under “Proved (unconditional under
  stated hypotheses).” Either move them to conditional/generic or state the full-row-rank and
  ordinary-leading-coordinate-nonzero hypotheses explicitly.
- **C9 (§5 open-statement scope).** “For `M≥s(r+1)`, uniform nonexistence of a primitive nonzero
  polynomial recurrence ... is open” is false as a statement about arbitrary sequences: the
  constant sequence `s_m=1` has the primitive recurrence `1·s_m-1·s_{m+1}=0` (`s=2,r=0`) on every
  `M`, with no zero rows. It is also not a theorem that `rank=min(M,s(r+1))` for arbitrary data:
  zero rows, common factors, and special sequences can force rank drops. Scope the open question
  to actual elliptic sequences (`x(mG)`/`y(mG)`), clean range, primitive kernel vectors, and no
  all-zero `s_{m+j}` rows. The note's “What would refute” bullet does include the no-zero-row
  qualifier; the open bullet should match it.

## 3. Empirical rerun and independent recomputation

- **Rerun:** `python poly_recurrence_bound_check.py` exits 0; all 49 output lines match
  `poly_recurrence_bound_output.txt` exactly after normalizing only the elapsed-time suffix
  (internal `0.14 s`, wall `0.4 s` including Python startup; the saved output says `0.13 s`, the
  note header says `~0.16 s`; timing-only difference). No stderr.
- **Independent implementation (fresh EC arithmetic and independent Gaussian elimination, no
  calls into the check module):**
  - Full-window `1086` prefix-rank cases: **0 deviations** from `rank=min(M-Z_rows,N)`; exactly
    `33` cases contain a trivial zero row, all attributable to `d=0`, T101 `x`, `m=3`. There are
    `84` square `M=N` cases: `4` deficient, all `d=0`, T101 `x`, `r=2..5`, each with the `m=3`
    zero row (`rank=N-1`); **0** accidental kernels without zero rows. All match.
  - Sparse supports: `232` cases, **0 deviations** from `rank=min(M,N)` (no zero rows occur in
    these supports/prefixes). Matches.
  - Order-1 `M=52`, all four fixture/coordinate combinations: `r=25` (`N=52`) rank `52` (no
    kernel); `r=26` (`N=54`) rank `52` (nullity `2`). Matches.
  - Order-1 `M=10`, all four combinations: `r=4` (`N=10`) rank `10`; `r=5` (`N=12`) rank `10`.
    Matches.
  - Interpolation on T101/T211 `y`, `M=10`: script polynomial fits 10/10; independently confirmed
    the polynomial has actual degree **9** (leading coefficient nonzero; all 10 coefficients
    nonzero for T101 and T211 `y`), so “degree 9” is correct, not merely a list-length artifact.
  - Single-term `M=8`: T101 `x` product degree 7 with `Z=1`; the other three fixture/coordinate
    products degree 8 with `Z=0`; all fit all rows. Matches output.
- The output consistently labels these rank scans **empirical**, not proved; that labeling is
  appropriate. The finite checks do not prove generic full column rank for other curves/rows.

## Summary

| Area | Verdict |
|---|---|
| Conditional divisor bound (2.1), `x`/`y` pole orders, `f≠0` proof | Correct |
| Unnormalized `B=2` (`x`) / `B=3` (`y`) identity, all rows | Correct; unnormalized (not monic) |
| Monic ratio `B=4` (`x`), failures `49/50` T101 `x`, `50/50` T211 `x` | Correct for fixtures; generic `B=4`; `y` monic has `B=6` and was not script-checked (independently 50/50) |
| Matrix `B`, `N=|I|(r+1)`, `rank B<N` iff, `M<N` kernel, `M≥N` criterion | Correct in clean range; outside clean range reduce mod `m^p-m` |
| `r_dim`, `d_dim`, order-1 interpolation, homogeneous `floor(M/2)`, `M=5,r=2` | Correct; clean-range / `M<p` qualification needed for interpolation |
| Single-term `M≤r+Z`, `x Z≤2`, `y Z=0` (odd prime `n`), `n=2 Z=1` | Correct under clean-range hypotheses |
| Empirical `1086` + `232` ranks, zero-row/square counts, `M=52`, `M=10` | All reproduce exactly; 0 deviations |
| Common-factor/monic wording, shifted-offset claim, `r=0` offset residues, §5 proved/open wording | Corrections C1–C9 above |

No ECDLP algorithm or sublinear-DLP claim is present or implied.
