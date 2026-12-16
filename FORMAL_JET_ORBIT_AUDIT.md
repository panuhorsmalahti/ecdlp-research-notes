# Adversarial audit: finite-field formal-group jets at `O` (Idea 10)

Audit file: `FORMAL_JET_ORBIT_AUDIT.md`

Audited artifacts:
- `FORMAL_JET_ORBIT_OPTION.md`
- `formal_jet_orbit_toy.py`
- `formal_jet_orbit_output.txt`
- `RESEARCH_LOG.md` Section 247

Method: independent re-implementation of the field/curve/fixture data, local series `u,x(t),y(t)`, `omega`, `L,E,F`, direct chord-tangent rational group-law series, translation jets, Berlekamp–Massey, exact rank tests, and the `F_7` `Fraction` lift; plus two direct re-runs of a copy of the script in the temp directory. No existing workspace file was modified.

## Verdict

**The negative verdict for scalar extraction and the stopping rule stand.** All numerical results in the output file and the mathematical claims used for the verdict were reproduced independently. No `O(n^(1/3))` algorithm or ECDLP breakthrough is claimed, implemented, or hidden in the tables. The corrections below are wording/precision issues; none changes a computed result or the conclusion.

## Verified items

### 1. Uniformizer, degree, zeros, collisions

- With `E/F_p: y^2=x^3+ax+b`, `p>3`, smooth, and `t=-x/y`: at `O`, `t` is a local uniformizer (simple zero); writing `s=t^2`, `x=t^{-2}u(s)`, `y=-t^{-3}u(s)` gives exactly
  `u^3-u^2+a u s^2+b s^3=0`, `u(0)=1`, with unique recursive solution in `Z[a,b][[s]]`; the displayed terms `u=1-a s^2-b s^3-a^2 s^4-...`, `x=t^{-2}-a t^2-b t^4-a^2 t^6-...`, `y=-t^{-3}+a t+b t^3+a^2 t^5+...` are correct. Independent series satisfy the curve equation through `t^60`.
- `omega=dx/(2y)=(1-s u_s/u)dt` and its independent Laurent computation agree; first coefficients for T101/T211 and `F_7` match the output.
- For `b!=0`, `t` has zeros at `O` and the two `x=0` points (over `F_p` iff `b` is a nonzero square), simple poles at the three 2-torsion points, hence geometric degree 3. Fixture checks independently confirm:
  - T101: `b=6` is a square mod 101; `t_k=0` at finite orbit indices `k=3,104`; 106 points, 65 distinct `t`-values, 21 colliding values, 61 unordered colliding pairs, max fiber 3 (one size-2 fiber at `t=0` plus 20 size-3 fibers).
  - T211: `b=158` is a non-square mod 211; no finite `t_k=0`; 226 points, 146 distinct values, 40 colliding values, 120 unordered colliding pairs, max fiber 3 (40 size-3 fibers).
- T101 hole/forgery check: `t=0` at `O` and at finite points `k=3,104` really happens; `t` is not injective on either orbit and is not a birational coordinate.

### 2. Formal group law, `L/E/F`, precision, and direct rational law

- For `p>M`, all odd denominators `1,3,...,M` are invertible; `L` exists mod `t^{M+1}`, `E=L^{-1}` exists, and `F(t1,t2)=E(L(t1)+L(t2))` mod total degree `M` is correct. Associativity, axes, symmetry, inverse, `L(F)=L1+L2`, `F(t,-t)=0`, and `iota(t)=-t` all independently/script checked true.
- Independent `L,E,F` for T101 and T211 matched every coefficient of the script's `F` (`54` nonzero coefficients in total degree `<=16`; degree counts `1:2, 5:4, 7:6, 9:6, 11:10, 13:12, 15:14`). The degree-5 coefficients are exactly `-2a` on `t1^4 t2,t1 t2^4` and `-4a` on the two middle terms (T101 `84,67`; T211 `90,180`).
- Direct rational chord-tangent checks of `F` along random lines `(t1,t2)=(alpha t,beta t)` over `F_p` (`alpha^2!=beta^2`) agreed with the constructed `F` through total degree 16, and direct rational multiples agreed for `m=2..7`.
- Checks `[m]_F` odd, coefficient of `t` equal to `m mod p`, `[p]_F=0 mod t^17`, `[m+p]_F=[m]_F mod t^17` for `m=1..5`, and nonzero `[n]_F` with linear coefficients `6` (T101) and `16` (T211) are correct.
- `F_7` control (`p=7,a=1,b=6,#E=11`, prime, `M=9>=p`):
  - `omega=[1,0,0,0,2,0,4,0,6] mod 7`; integration fails at degree 7 with coefficient `4` (cannot divide by 7).
  - Exact `Fraction` lift constructed independently: **`F` has 18 coefficients and all are integers**; reducing mod 7 gives the script's 18-coefficient `Fmod`; its axioms hold.
  - Independent iteration and direct rational `[7]`/`[14]` series confirm `[7]_F=4t^7 mod t^10`, `[14]_F=t^7 mod t^10`, `[49]_F=0 mod t^10` (leading degree 49), `[m+7]_F-[m]_F=4t^7 mod t^10` for `m=1,2,3` (and generally `m` here), and linear coefficients `m mod 7` for `m=1..6`.
  - `[11]_F` has linear coefficient `4`, nonzero terms `(1,4),(5,5),(7,3),(9,4)`, and truncated evaluation at `t_G=6` is `5 != t(11G)=0`.

### 3. Truncated evaluation and translation jets

- Independent reproduction of all counts:
  - `[m]_F,M(t_G)` vs `t(mG)` for `m=1..n-1`: T101 `2/106` (`m=1,35`), T211 `2/226` (`m=1,120`); `[n]_F,M(t_G)` is `34` and `132` respectively vs actual `0`.
  - Truncated-log linearization equality counts: m=2 `2/106`,`2/226`; m=3 `0/106`,`4/226`; m=5 `0/106`,`2/226`.
  - Sampled `20x20` pair addition `F_M(t_P,t_Q)` vs actual `t(P+Q)`: `2/400` T101, `0/400` T211.
  - Per-`s`-degree jet/truncated-`F` matches: exactly the arrays in the output (`130/1802` T101, `244/3842` T211); `r=1` matches zero points in both fixtures.
- Translation jets `J_P(s)=t(P+X(s))` independently computed for every orbit point: constant term equals `t_P` for `106/106` and `226/226`; negation symmetry `J_{-P}(s)=-J_P(-s)` holds coefficientwise for all `r=0..16`; script's sampled jet coefficients matched the independent chord-tangent Laurent computation.
- `J_P(s)` coefficients are rational functions of `(x_P,y_P)` (direct chord-tangent with `P` as fixed finite point); `F_M(t_P,s)` matches all points only at `r=0`, and substituting a nonzero scalar `t_P` into the infinite formal series is not a defined formal operation.

### 4. BM, multiplier-index sequences, relation search

- BM prefix lengths `L=53,113` (generic `ceil(L/2)=27,57`): independently reproduced `d(x)=d(y)=d(t)=27,57`; all actual jet coefficient sequences and all truncated-`F` sequences for `r=0..14` have `27,57`; `r=15,16` are identically zero (BM `0`); truncated-log polynomial BM values `27,27,27,26,27` (T101) and `57,57,57,57,57` (T211); controls geometric `1`, order-3 `3`, `k^4` `5`, scalar `k mod p` `2`, shuffled labels and five random sequences `27/57`.
- Multiplier-index sequences `[t^j][m]_F` have BM `{1:2, 2:0, 3:0, 4:0, 5:6, 6:0, 7:8, ..., 15:16, 16:0}`, and `[m]_F,M(t_G)` has BM `16` in both fixtures; coefficient polynomials have degree at most `j` (outcomes `2..16` for odd nonvanishing `j`), and the evaluated polynomial has degree at most `15` (`BM=16`). This is structural polynomial dependence on the unknown multiplier `m`, not an orbit-observable recurrence.
- Relation rank search `(m=k mod p, t=t_k)`: independently reproduced all ranks: full column rank (= number of monomials `3,6,10,15,21,28,45,66`) for every tested `D in {1,2,3,4,5,6,8,10}` on both fixtures, matching random-label controls; no nonzero relation of total degree `<=10` on the tested point sets.

### 5. Re-run, output, runtime, determinism

- Copied `formal_jet_orbit_toy.py` to the temp directory and ran it twice under Python 3.13.14:
  - run 1: `TOTAL RUNTIME: 0.425 s`; run 2: `TOTAL RUNTIME: 0.344 s` (documented output: `0.338 s`; same ~0.34 s regime; wall-clock includes interpreter startup).
  - After normalizing only the `start perf_counter=` value, per-fixture `elapsed so far` lines, and final `TOTAL RUNTIME` line, both runs were byte-for-byte identical to `formal_jet_orbit_output.txt` (and to each other). Mathematical output is deterministic.
- `RESEARCH_LOG.md` Section 247 accurately summarizes the files, numbers, negative finding, and no-ECDLP/no-`O(n^(1/3))` scope; only minor wording caveats below carry over.

## Corrections / wording and minor implementation issues (non-fatal)

1. **Only `F` is integral in the `F_7` lift.** Option Section 2 says "Exact `Fraction` computation of `L,E,F` through degree 9 yields only integer coefficients (18 coefficients, zero non-integers)." That is true for `F` (18 integer coefficients), not for `L` or `E`: `L` has non-integers `L_5=2/5, L_7=18/7, L_9=2/3`, and `E` has e.g. `E_5=-2/5, E_7=-18/7, E_9=2/15`. The script output line is correct ("integral lift of `F` ... non-integer coefficients=0"); the option text should say "integral lift of `F`", not "of `L,E,F`".
2. **Degree 3 needs `b != 0`.** The unqualified "degree-3 global map" (Verdict, Section 1.1, Summary) implicitly assumes `b != 0` (true for both fixtures). If `b=0` on a smooth curve (`a != 0`), `(0,0)` is a 2-torsion point where `t=-x/y` has a simple zero, so there are only two poles of `t` and degree drops to 2. The "three 2-torsion simple poles" statement already notes `b!=0` in Section 5; the earlier degree-3 statement should carry the same qualification.
3. **"Only in constant term `r=0`" overstates the jet mismatch.** Verdict item 1 and Section 1.3 say `F_M(t_P,s)` matches the actual jet "only in constant term `r=0`", which could be read as no matches at higher `r`. In fact there are sporadic accidental matches at `r=2,4,7,8,9,11,12,13,15` (e.g. T101 counts `[106,0,4,0,2,0,0,4,2,6,0,0,2,2,0,2,0]`), while `r=0` matches all points and `r=1` matches none. Section 3.1/line "Only `r=0` matches all points; the first mismatch is always `r=1`" is the accurate version.
4. **BM claim overstates at T101 degree 9.** The statement that no orbit observable built from jets/truncated log polynomials has smaller complexity than `x_k,y_k` is contradicted by the reported T101 `L_9(t_k)` BM `26 < 27`. Section 5 correctly calls this a lone finite-prefix fluctuation; Sections 1.3/2/3.2 should qualify "all actual jets and truncated-`F` coefficients are `27/57`; the single `26` for the degree-9 log polynomial is an isolated prefix fluctuation, not a systematic lower-complexity family."
5. **"Degree-`n-1` interpolation always exists" is not the right statement here.** Because both fixtures have `n>p` (T101 `107>101`, T211 `227>211`), `m=k mod p` is not injective on the orbit (T101 has 5 repeated residues, T211 15), and `t_k` also collides. For `(m,t)` in `F_p^2`, a nonzero relation exists by dimension count once the number of monomials `(D+1)(D+2)/2` exceeds the number of points: `D=14` already gives `120>106` for T101, and `D=20` gives `231>226` for T211. The test itself is still valid for what it claims (no relation of total degree `<=10`), and "higher-degree relations are not ruled out" remains true; only the parenthetical degree-`n-1` explanation is inaccurate.
6. **Minor reported check range:** Output/option say multiplier-coefficient periodicity under `m -> m+p` was "checked for `m=1..5`"; the script loop actually checks `m=1..6` (`range(1, min(6, Lh) + 1)`), while `[m+p]_F=[m]_F mod t^17` is checked for `m=1..5`. Harmless mismatch in reporting.
7. **Minor wording/implementation nits:** the multiplier-index recurrence is structural (formal-group polynomial in `m mod p`), not literally "planted"; the bound `BM<=M+1=17` is looser than the observed tight bound `BM<=16` from degree `<=M-1=15`; the script's log-existence print uses the imprecise notation `F_p[[t]]/(t^M+1)` (should be `mod t^{M+1}`); the translation-jet block computes `first_nonzero_negative` but prints the nonzero-jet sentence without asserting it (independently verified true for both fixtures).

## Bottom line

The formal-algebra and numerical audit supports the option's negative conclusion for this formal-jet route: `t=-x/y` is local-only and degree 3 (for `b!=0`), the formal group law depends only on `(a,b)`, truncated formal evaluation at finite points fails except for trivial/accidental matches, actual translation jets and truncated-log observables are rational coordinate functions with generic BM complexity `27/57`, low-complexity sequences live in the secret multiplier variable rather than public orbit observables, the formal logarithm hits the degree-`p` denominator obstruction, and no low-degree relation was found in the tested range. The stopping rule is justified for the study; the finite empirical scope and open non-formal/lift routes are appropriately acknowledged. No `O(n^(1/3))` or ECDLP claim is present.
