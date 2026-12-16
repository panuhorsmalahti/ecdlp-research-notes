# AUDIT: FROBENIUS_TORSION_FACTORS_OPTION.md / frobenius_torsion_factors.py / output / RESEARCH_LOG Sec.246

Audit date: 16 Dec 2026. Audited `FROBENIUS_TORSION_FACTORS_OPTION.md`,
`frobenius_torsion_factors.py`, `frobenius_torsion_factors_output.txt`, and
RESEARCH_LOG.md Sec.246. No existing workspace file was modified; this is the
only created file.

## Re-run and determinism

- Copied the script to the approved temp area and ran it directly:
  `temp/opencode/frob_audit_rerun\rerun.txt`,
  exit 0, Python 3.13.14, 1025 output lines, internal runtime **52.419 s**
  (original captured output `82.533 s`, note wall `82.734 s`). The rerun was
  faster on this machine, but the captured runtime in the note/output matches.
- `diff` of the two outputs: **976/1025 lines byte-identical; the only 49
  differing lines are `build_ms`, `factor_ms`, `factor_total_ms`, section `[5]`
  timing rows, and `runtime_seconds`.** Every deterministic row, p-value,
  range, factor coefficient, orbit type, control-identity count, and verdict
  line is identical. Determinism claim confirmed.

## Verified

1. **Formalization / divisor and pole degrees.** For odd/even `m`, `psi_m`
   and `f_m` degrees, squarefreeness, exclusion of 2-torsion from even `f_m`,
   `gcd(h_i,E)=1`, and no roots on `Omega` are correct under prime-order
   `m<n`, `p>3` hypotheses. All map degree formulas are exact on `E`:
   - `h_i(x(P))`: `D=2d_i` (zeros: `2d_i` simple points over roots; only pole
     `O` order `2d_i`).
   - `L_i=y h_i'/h_i`: `D=2d_i+1` (simple poles at `2d_i` points over roots,
     simple pole at `O`; zeros allowed on `Omega` where `h_i'(x_k)=0`).
   - `h_i h_j`: `D=2(d_i+d_j)`; `h_i/h_j`: `D=2 max(d_i,d_j)` (finite poles
     `2d_j`, plus `2(d_i-d_j)` at `O` if `d_i>d_j`). `qreduce`/`rational_degree`
     assertions enforce these.
   - `S`/`T` orbit criterion via `E(alpha)^((p^d-1)/2) mod h_i` is correct;
     split gives `d+d`, twist gives `2d`. Odd under `P -> -P` for `L_i` is
     correct.

2. **Factorization / cells / E17_11.** Independently re-verified all **83
   factors** with SymPy over `GF(p)`: every factor is monic and irreducible,
   products equal `monic(f_m)` from an independent division-polynomial
   recurrence, all 30 fixture-`m` cells (`6 x 5`) have the claimed degree
   multisets and factor counts (`T101 12, T211 21, T1009 16, E11_13 10,
   E17_11 15, E23_31 9`), and all **83** `S`/`T` orbit labels match independent
   quadratic-character computation. The `E17_11` `f_5` linear factors are
   exactly `x-16` and `x-14`; `E(16)=3`, `E(14)=7`, both nonsquares mod 17
   (Legendre exponent `(17-1)/2=8` gives `-1`), twist orbits of size 2, maps
   `D=2/3`. Repeated `m=3 -> m=6` factors match the stated instances.
   Independent metric recomputation for representative rows (`T101 h:m5f4`,
   `ld:m5f0`; `T211 h:m3f0`, `ld:m3f0`, `Q:m6f3/m6f0`; `T1009 h:m7f3`;
   `E17_11` linear rows; `E11_13 P:m7f0*m7f1`, including `C=0` row
   `E17_11 ld:m5f2`) exactly matched `C,H,maxb,zeros,avgR,sat_frac` and passed
   the branch identities, including `maxR=2D=10` on `T211 ld:m3f0`.

3. **Branch identities and `D>2n` scope.** The telescoping proof of
   `G_{h,c} != 0` uses only `c != 0 mod p` and `p ∤ n`; it has no `D<2n`
   hypothesis. Script checks `sumZ==C`, `0<=Z<=R<=2D`; rerun confirms all
   **598 actual rows** and all **296 control identity rows** over **148 control
   specs** pass (`48+44+48+44+76+36=296`). The **17** `D>2n` actual rows are
   exactly `5` on `E11_13` (`2n=26`: `P:m6f0*m6f1 D=32`,
   `P:m7f0*m7f1 D=48`, `psi_6 D=35`, `xpart_6 D=32`, `psi_7 D=48`) and `12`
   on `E17_11` (`2n=22`: `h:m6f1 D=24`, `ld:m6f1 D=25`,
   `P:m6f0*m6f1 D=32`, both quotients of `m6f0/m6f1 D=24`, three `m7`
   products `D=24`, `psi_5 D=24`, `psi_6 D=35`, `xpart_6 D=32`, `psi_7 D=48`).
   Cited examples (`E11_13 P:m7f0*m7f1 C=10,avgR=.90,sat=.0094`;
   `E17_11 psi_7 C=12,avgR=.60,sat=.0063`) match. Primary max `D=49<2n`.

4. **All row/control/statistical claims.** Parsed all 598 rows: fixture/class
   counts are exact (`83+200+112+52+104+47=598`; `166` factor + `128` product +
   `256` quotient + `36` psi + `12` xpart). All primary ranges in the note and
   §3.1 table match output exactly (`C/n [.617,1.346]`,
   `C/(nD) [.0179,.3364]`, `H/N [.547,.726]`, `avgR [.79,1.41]`,
   `sat_frac [.0103,.1778]`, primary `maxb 3..8`; primary individual factors
   `C/n [.652,1.346]`, `C/(nD) [.0179,.3364]`, `sat_frac [.0114,.1600]`).
   Small-control `avgR`/`sat_frac` ranges track control-identity ranges
   (`E11_13 [.60,1.70]` vs `[.60,1.70]`, `E17_11 [.20,1.13]` vs `[.13,1.20]`,
   `E23_31 [.82,1.64]` vs `[.77,1.82]`). Worst-row table and Bonferroni numbers
   match (`x83/x200/x112` per fixture; min Bonferroni `0.200` for `T211`
   `p_rand` on `Q:m6f3/m6f0`, all other minima `1.000`; even global `x598`
   leaves `0.001*598=0.598>0.05`). Replication statements for
   `T101 h:m5f4`, `T211 h:m5`/`ld:m3f0`, `T1009 h:m7f3` are supported by the
   rows (with wording fixes below). Whole reference rows reproduce prior
   counts (`T101 psi_3 C=90`, `T1009 psi_3 C=928`, `T1009 psi_6 C=1088`).
   No row or class-mean family excess was found: primary class mean `C/n`
   ranges `.813-1.115` against random expectation `~(n-2)/n` and random
   residual null; raw low p-values occur at chance frequency (e.g. T211
   `p_rand<=.05` in 11/200 rows).

5. **Cost, claims, stop rule.** DDF `O(N M(N) log p)=O~(N^2 log p)=O~(D^2
   log p)` with `N=deg f_m≈D/2` is correct; CZ splitting has the same upper
   order; schoolbook `O(N^3 log p)` and fast `O~(N^2 log p)` are correctly
   distinguished. At target `D≈n^{1/3}`, factorization cost `O~(n^{2/3})` is
   already super-`sqrt(n)`; evaluation, residual scalar multiplication,
   storage, and diagnostic `O(n^2)` identity-check cost are correctly
   identified. The script/output/note make no `O(n^{1/3})`, subpower, or
   ordinary prime-field ECDLP claim; the only `n^{1/3}` mentions are target
   degree and preprocessing-cost obstruction statements. The negative/stop
   verdict is supported by the data and matches RESEARCH_LOG Sec.246.

## Corrections / wording and precision issues (non-blocking; none changes verdict)

1. **Primary vs global ranges in the status paragraph (§ top, lines 17-24).**
   "Every row is random-scale" is followed by primary-only ranges while
   `H/N` and `maxb` are not marked primary. Global 598-row ranges are
   `C/n [0.000,1.455]`, `C/(nD) [0.0000,0.4545]`, `H/N [0.400,1.000]`,
   `maxb [1,8]`, `avgR [0.20,1.70]`, `sat_frac [0.0052,0.1894]`. Small
   controls are `C/n [0.000,1.455]`, `H/N [0.400,1.000]`, `maxb [1,4]`.
   Write "Every primary row..." or state both primary and small-control
   ranges; include the degenerate but real `E17_11 ld:m5f2` row (`C=0`,
   `H/N=1.0`, `maxb=1`, `avgR=.33`, `sat=.0333`).

2. **Tiny-control claims (§3.2, lines 330-332).** "The tiny-control
   `C/n=0.182-0.727` rows" is not the small-control range: `E11_13` is
   `[0.308,1.385]`, `E17_11` is `[0.000,1.455]`, `E23_31` is
   `[0.452,1.419]`. "avgR and sat_frac stay at or below the small-degree
   random expectation" is false pointwise: e.g. `E11_13 ld:m5f1` has
   `avgR=1.70>E[avgR]=1.000`, `sat=.1214>E[sat]=.0714` at `D=7`;
   `E17_11 ld:m5f4` has `avgR=1.13>.529`; `E17_11 Q:m5f0/m5f1` has
   `sat=.1500>.1324`; `E23_31 ld:m3f0` has `avgR=1.41>1.261` and
   `sat=.0783>.0700`. They are random-scale fluctuations around the
   expectation (both sides), which still does not approach `Theta(D)`
   saturation; replace "at or below" with "around/consistent with".

3. **`sat_frac` maximum degree (§3.4, line 380).** "(its maximum occurs at
   `D=3/4/5` ...)" is inaccurate: no fixture maximum is at `D=5`. Global max
   is `0.1894` at `E23_31 psi_2 D=3`; per fixture maxima are `T101` at `D=4`
   (`h:m5f4 .1600`), `E17_11` at `D=2` (`Q:m5f0/m5f1 .1500`), `T211`/
   `T1009`/`E11_13`/`E23_31` at `D=3`. Say "maximum at small `D=2-4` (global
   `D=3`; primary `D=3/4`)" if desired. The `D>=12 <=.07` and `D>=24 <=.04`
   claims are true.

4. **"No factor or partial product exceeds the random-scale range of the
   whole maps" (§3.1, lines 294-295).** Literally false at the extrema:
   primary whole `psi/xpart` `C/n` ranges up to `1.154` (psi max `1.145`),
   while `T101 h:m5f4` reaches `1.346`, `T211 Q:m6f3/m6f0` `1.339`, and
   `T211 prod` `1.189`; factor `C/(nD)` max `.3364` slightly exceeds whole
   max `.3291`. The defensible statement is that no class/family shows a
   systematic excess and the extreme single rows are nominal random
   fluctuations (non-replicated, Bonferroni non-significant); reword
   accordingly.

5. **T211 non-replication wording (§3.3, lines 354-357).** `T211 ld:m3f0`
   is degree `d=2` (`D=5`), but on `T101` `m=3` has only one factor of
   degree `d=4` (`D=9`), so `T101 ld:m3f0` (`C/n=.935`) is **not** a same
   `m=3,d=2` comparison. Correct to: "`T101` has no `m=3,d=2` factor (its
   only `m=3` factor is a quartic, `ld:m3f0 C/n=.935,D=9`); the same
   `m=3,d=2` factors on `T1009` give `.940/.920`." Also note `T211 ld:m3f0`
   and `ld:m6f0` are duplicate rows of the same map (same factor
   `m6f0=m3f0`), so those two low-p rows are not independent replications.
   For `T1009 h:m7f3`, the note correctly notes no comparable degree on
   `T101/T211`, but omits the five other `T1009 m=7` quartics
   (`C/n .983-1.050`; next highest `h:m7f4 1.050`, `p_ctrl .175`), which
   also show no replication—adding that comparison would strengthen the
   claim.

6. **Raw p-value wording (§ top lines 25-28).** Several raw nominal p-values
   are below `.05` (`T211 Q:m6f3/m6f0 p_rand=.001`, `ld:m3f0 p_rand=.005,
   p_ctrl=.025, p_perm=.010`; `T1009 h:m7f3` `.010-.025`; etc.). "None
   survives ... checks" should explicitly mean "none is significant after
   per-fixture Bonferroni/overall multiplicity" (minimum Bonferroni `.200`);
   otherwise it reads as if no raw p-value is small. The §3.3 table already
   reports the raw values, so this is a wording fix only.

7. **Cost-accounting precision.** (a) §4 "building `f_1..f_m` costs
   `O(M(N) log m)=O~(D)` field operations and `O(D)` memory": computing all
   `f_1,...,f_m` with the script's sequential recurrence stores total
   `O(m^3)=O(D^{3/2})` coefficients and costs `O~(D^{3/2})`; the `O~(D)`/
   `O(D)` bound applies to fast doubling/elliptic-net construction of the
   needed `f_m` (or a bounded window of elliptic-net terms). Narrow the
   wording; this does not affect the `O~(D^2 log p)` factorization bound or
   the verdict. (b) Script output line `[5]` says DDF loop `k<=D/2`; under
   pole degree `D`, `deg f_m=N≈D/2`, so the loop is `k<=N/2≈D/4` (factor-2
   notation slip; big-O unchanged). (c) The parenthetical `D=2 deg f_m` in
   §4 is exact for odd `m`/`xpart_m` but even `psi_m` has
   `D=2N+3`; `N≈D/2` remains asymptotic. (d) Minor typo §2 line 225:
   unmatched `)` in "`E11_13,E17_11,E23_31` as well);".

## Verdict

**The negative/stopped verdict stands.** All 598 actual map rows and 296
control identity rows are reproducible and pass exact branch identities,
including all 17 `D>2n` rows; factorization, degrees, counts, and `E17_11`
twist factors check out; observed `C/n`, `H/N`, `maxb`, `avgR`, `sat_frac`,
controls, and non-replication show no structural row/family excess; the
factorization preprocessing cost `O~(D^2 log p)` already exceeds
`sqrt(n)` at `D≈n^{1/3}` and no `O(n^{1/3})`, subpower, or ordinary
prime-field ECDLP claim is made. The corrections above are wording/range/
notation fixes (plus one non-replication comparison wording error); none
reverses the stop decision or supports the abandoned variant.

Exact audit file path:
`FROBENIUS_TORSION_FACTORS_AUDIT.md`
