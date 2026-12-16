# Independent adversarial audit: `TORSION_DIVISOR_MAPS_OPTION.md`

Auditor: independent read-only audit of `TORSION_DIVISOR_MAPS_OPTION.md`,
`torsion_divisor_maps_toy.py`, and `torsion_divisor_maps_output.txt`, with
context from `RESEARCH_LOG.md` Sec.162–163 and the prior orbit-pole /
residual-collision reports. Existing workspace files were not modified; this is
the only created file. Temp-copy rerun: `29.343 s` internal / `29.55 s` wall
(saved output: `29.698 s` internal / `29.89 s` wall).

## Bottom line

**Core mathematics, deterministic diagnostics, exact identities, and the
negative/stopped verdict are sound and reproducible.** A temp-copy rerun
produced all 393 lines with every non-timing line identical (only `build8`,
`eval_ms`, and `runtime_seconds` values changed). Independent spot checks
reproduced the key branch counts and twist roots.

**There are several concrete documentation/numerical errors and one
overgeneralized control comparison** (listed below). None changes the null
result or the recommendation to abandon this family, but §5.1, §4, §3/§6, and
the orbit-pole comparison need correction before the note is exact.

## Verified

1. **Division polynomials and torsion divisors.** `f_2=2`, `f_3`, `f_4` and the
   unified parity recurrences for `f_{2m+1}` and `f_{2m}` are algebraically
   correct (verified by parity of `ψ_m = f_m` / `y f_m` with `y²=E`, and
   against the script's generic quadratic-algebra recurrences `4/4` per
   fixture). Degrees `[0,4,6,12,16,24]`, coefficient lengths `[1,5,7,13,17,25]`,
   squarefree `6/6` per fixture, orbit-nonzero values, and multiplication
   formula checks all pass. `div(ψ_m)=Σ_{T∈E[m]\setminus{O}}(T)-(m²-1)(O)`
   and the odd/even x-root factorization are right for `p>3`, `p∤m`.
   Because `E(F_p)≅Z/n` has prime order and `m<n`, `E(F_p)∩E[m]={O}`, so no
   `f_m` root or denominator pole lies on `Ω`; all `F_p` roots of `f_m` are
   twist-only (`E(x)` nonsquare). Independently confirmed `E17_11`, `m=5`:
   roots `x=14,16` with `E(x)=7,3`, both Legendre `-1` (nonsquares).
2. **Map formulas, representation, and degree `D`.** The `(A+yB)/C` reduction,
   multiplication/division in `F_p(E)`, and the exact pole-degree formula
   (including the `A²−EB²` branch-cancellation term, 2-torsion-root term, and
   pole order at `O`) are correct for squarefree `C`. All 24 maps and their
   exact `D` values (`3..72`) match the table formulas and output `[2]`.
   `logder` denominator nonvanishing, orbit-zero counts on T101, and the
   mixed-product degree `33` check out. One wording correction is below.
3. **Residual map, collision energy, branch identities.** For
   `F_k=tilde(f(P_k))`, `R(P_k)=[k−F_k]G` collides iff
   `F_{k+h}−F_k=c` with `h=l−k mod n` and `c∈C(h)`. The identities
   `C=Σ_b b(b−1)=Σ_h z_h=Σ_{h,c}Z_{h,c}` and `0≤Z≤R≤2D` are exact.
   `c∈C(h)` is never `0 mod p`; the telescoping argument gives
   `G_{h,c}≢0` and hence `Z≤R≤2D`; `N_branch`, `Q`, and the algebraic ceiling
   `C/(nD)≤2Q(n−1)/n` (≈`5.455` only on `E17_11`, `<4` when `Q=2`) are
   correct. Branch identities pass on all 24 maps for T101, T211 and all three
   small controls, and on the five selected T1009 maps. Independent
   recomputation matched T101 `psi_2*psi_5` (`D=27,C=156,sumZ=156,sumR=298,
   maxZ=6,maxR=6,avgR=1.49,sat=0.0276`) and T1009 `psi_6`
   (`D=35,C=1088,sumZ=1088,sumR=2128,maxR=8,avgR=1.056,sat=0.0151`).
   `avgR` and `sat_frac` ranges in §5.3 match output `[5]` exactly.
4. **Deterministic measurements and controls.** All 24×6 rows, summary ranges,
   selected tables, image/max-bucket ranges, worst nominal row
   `T101 psi_2*psi_5` (`C/n=1.458`, exact `p_perm=0.005`, `p_rand=0.0015`,
   `p_C=1/60≈0.0167`; per-fixture Bonferroni ×24: `0.120/0.036/0.400`), its
   non-replication on T211/T1009 and controls, T1009 `psi_6`/`logder_6` raw
   tails, generator/constant/argument-shift tables, and random rational
   (`B=59/29`), permutation (`B=399/199`), random-map (`B=1999/399`) controls
   match the output. Planted controls give exact `C=24` (`[4,3,3]`,
   `sum_h z_h=24`) and `C=90` (`[10]`). Orbit-pole validation reproduces
   `D/N/C=5/102/106`, `7/220/208`, `11/1002/932`. `E11_13/F_{11^3}` check
   (`u³+u+4`, `q=1331`, 3 2-torsion roots, 12/12 simple `f_5` x-roots in 104
   draws) passes.
5. **Cost/scope/claims.** Construction uses public `(E,p)`-only division
   polynomials and `O(D)` coefficients; single/batch evaluation and per-target
   scalar multiplication costs are correctly stated (`O~(D+T)` field ops plus
   `O(T log n)` group ops; no hidden orbit/table preprocessing). The exhaustive
   full-orbit tables are explicitly diagnostic/known-label, not a deployable
   algorithm cost. Finite-toy scope (`n≤1013`), limited control budgets, and
   the 5-map T1009 identity subset are disclosed. No `O(n^{1/3})`, subpower, or
   ordinary prime-field ECDLP claim appears.

## Errors / corrections required

1. **Mislabeled T1009 `psi_m` sequence (§5.1 and abstract).** The cited
   `C/(nD)` values `0.1145, 0.0426, 0.0307, 0.0197, 0.0135` at
   `D=8,24,35,48,72` are **not** a single `psi_m` family: the `D=72` row is
   `psi_5*psi_7`, not `ψ_m`. The actual `psi_m` rows (`m=2..7`) are
   `D=3,8,15,24,35,48` with `C/(nD)=0.3291,0.1145,0.0695,0.0426,0.0307,0.0197`
   (and `C/n=0.987,0.916,1.042,1.023,1.074,0.948`); `psi_5*psi_7` at `D=72`
   has `0.971/0.0135`. Relabel the sequence (e.g. “`ψ_m` plus `ψ_5ψ_7` at
   `D=72`”) or use the actual `ψ_m` values. `RESEARCH_LOG.md` Sec.163 repeats
   the same mislabel.
2. **Build-time range (§3, line 220).** “`0.30–2.39 ms`” does not match output
   `[1]`/`[8]` (`0.304–0.478 ms`) or the rerun (`0.316–0.506 ms`). Correct to
   `0.30–0.48 ms` (or attribute load-dependent variation); `2.39 ms` is absent
   from the committed output and script run.
3. **Wrong multiplication-check count for `E11_13` (§4).** Output shows
   `E11_13 mult_checks=72` (and rerun confirms 72), not `84/84`. Correct to
   `84/84` on T101/T211/E23_31, `72/72` on E11_13, `60/60` on E17_11.
4. **Verification cost undercount (§3, line 250; §6).** “`branch identity
   assertions ... cost O~(D) field ops plus O(n) diagnostic enumeration`” is
   wrong for the implemented diagnostic: `identity_check` loops over all
   `h=1..n−1` and all `k∈Ω`, i.e. `O(n²)` per checked map (plus `O(Bn)` for
   permutation/control diagnostics). That `O(n²)` loop dominates the ~30 s
   run. It is still diagnostic-only, but should be stated as such rather than
   `O(n)`.
5. **Overgeneralized orbit-pole comparison (§5.2, lines 378–383).**
   - “Comparable-degree orbit-pole rows in `[3]` have `C/n` near `0.9–1.0`”
     is only accurate for T1009/moderate `D` and the validation rows
     (`0.991/0.916/0.920`). Parsed `[3]` ranges are `0.075–0.972` (T101),
     `0.300–0.987` (T211), `0.873–1.102` (T1009), and `0–1.290` on tiny
     controls; high-`D_orb` rows on small `n` are depressed because the domain
     excludes `2m` points.
   - “Torsion maps do not outperform them after domain/size normalization” is
     not supported by the printed normalization `randrat=C/(N(N−1)/n)`:
     torsion rows have `randrat≈0.635–1.500`, whereas high-degree orbit-pole
     rows on T101/T211 have `randrat≈0.64–0.68` (with `orbD=71`), so torsion
     rows actually have *higher* normalized collision ratio there. The valid
     conclusion is narrower: neither saturates; at target scale `D=O(n^{1/3})`
     with `D≪n` both are random-scale (`C/(nD)≈1/D`), and torsion maps show no
     replicated excess or branch-root saturation. Rewrite the comparison
     accordingly and keep the no-saturation verdict.
6. **`logder_m` description in the table (§1.2, lines 104–109).** The equality
   `y f_m'(x)/f_m(x) = y ∂_x log ψ_m` literally holds for odd `m` (`ψ_m=f_m`);
   for even `m`, `ψ_m=y f_m(x)` so `∂_x log ψ_m` includes an extra
   `E'(x)/(2E(x))` term. The implemented/tested function is `y d/dx log
   f_m(x)` (the x-polynomial part), which is fine. Also “finite simple poles at
   nonzero m-torsion” should exclude 2-torsion for even `m` (at 2-torsion
   `y=0`, `f_m≠0`, so `logder_m=0`, not a pole); the later sentence correctly
   says poles are the `2d` points over `f_m`-roots. D values and code are
   correct; fix only the wording.
7. **Unnecessary `D<2n` caveat (§6).** The proof here only needs `c≠0 mod p`,
   which holds for every `c∈C(h)` (`c=0` is the only multiple of `p` in
   `[−(p−1),p−1]`). No step uses `D<2n`; indeed all branch identities pass on
   small controls with `D=72>2n` (`E11_13 2n=26`, `E17_11 2n=22`,
   `E23_31 2n=62`). Drop/clarify “`D<2n` where used”.
8. **Minor scope/transparency notes (non-blocking).**
   - `xpart_m/xpart_l` formula `max(m²−4,l²−4)` presumes no shared odd-factor
     torsion roots; `4/6` shares only 2-torsion, which is excluded from both
     `f_4` and `f_6`, so `D=32` is valid. State that caveat if presenting the
     formula generally.
   - “Planted all residuals 0 ... passes the same identity”: mathematically
     true (`sum_h z_h=90`), but the script/output for the all-zero case only
     checks/prints `C=90`, not `sum_h z_h`; either print it or note it.
   - Bonferroni values are per-fixture `×24`, not global across all six
     fixtures (`×144`) or all three primaries (`×72`); MC floors are
     `1/60,1/400,1/2000`. Since the worst nominal row is already
     non-significant after `×24` and fails replication, this does not affect
     the verdict, but state the multiplicity scope.
   - Control mean range “0.93–1.01 O, 0.92–1.01 finite”: exact printed
     extremes are `0.932–1.006` and `0.916–1.011` (rounding to two decimals
     explains the note).

## Verdict

**The negative/stopped verdict stands.** All tested torsion-divisor maps
(`ψ_m`, x-parts, logarithmic derivatives, powers/products/quotients) show
random-scale `C/n`, `C/(nD)` decaying as `~1/D`, random-scale image/max-bucket
statistics, `avgR=O(1)`, `sat_frac=O(1/D)`, and no Bonferroni/control/shift
excess; branch identities and planted checks pass. Nothing supports an
`O(n^{1/3})`, subpower, or ordinary prime-field ECDLP claim. Correct the
mislabeled `psi_m` sequence, build-time and multiplication-check numbers,
verification-cost `O(n²)` statement, orbit-pole comparison wording, and
`logder`/`D<2n` wording; then accept as a valid negative diagnostic result for
this finite toy family.
