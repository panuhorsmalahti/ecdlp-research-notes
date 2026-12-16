# Independent adversarial audit: `ORBIT_SUMPRODUCT_OPTION.md` / Idea 11

Date: 16 Dec 2026. Auditor: independent subagent. Existing workspace files were only read and hashed; this file is the only workspace file created.

**Artifacts audited.** `ORBIT_SUMPRODUCT_OPTION.md`, `orbit_sumproduct_toy.py`, `orbit_sumproduct_output.txt`, and `RESEARCH_LOG.md` Sec. 236 (lines 6161-6175).

**Verdict: PASS WITH MINOR CORRECTIONS; NEGATIVE / STOP VERDICT STANDS.** The mathematical formalization, exact random baseline, computations, positive controls, multiplicative CM companion, and stopping conclusion are sound within the finite 13-fixture diagnostic scope. Corrections below are conceptual/sensitivity wording, one false sparse-control sentence, statistical reporting nits, and timing/cost precision; none changes the finite negative result. No general theorem over all prime-order curves and no algorithmic/ECDLP claim is established or claimed.

---

## 1. Verified items

### 1.1 Formalization, baselines, and identities

- **`X` and its size.** For odd-prime-order `E(F_p)=<G>` (`n` odd prime; see correction 6), `x([k]G)=x([n-k]G)` pairs `k=1..n-1`, no finite point has `y=0`, and equality of x-values forces `j=±k mod n`; hence `m=|X|=(n-1)/2`, no duplicate x-values, `X` is exactly all finite x-coordinates, depends only on `(p,a,b)`, and `x in X\{0}` iff `x^3+ax+b` is a nonzero square (`0 in X` iff `b` is a nonzero square). The script's `enumerate_x_orbit` checks pairing, uniqueness, and `|X|=m`; an independent character-based construction plus full orbit also matched on all 13 fixtures.
- **Random baseline `E_rand`.** The distinct-entry classification is correct: counts `p`, `2p(p-1)`, `2p(p-1)`, `p(p-1)(p-3)` for `r=1,2,3,4`; weighting by `(m)_r/(p)_r` gives
  `E_rand = m + 2m(m-1) + 2m(m-1)(m-2)/(p-2) + m(m-1)(m-2)(m-3)/(p-2) = 2m^2-m + m(m-1)^2(m-2)/(p-2)`.
  Verified independently by exact exhaustive averaging over all `m`-subsets for `(p,m)=(7,3),(7,4),(11,4),(11,5),(13,6)`. The expansion `p^3 rho^4 + 2p^2 rho^2(1-rho)^2 + O(p)`, the formal half-density value `m^3/2+m^2/2` at `p=2m`, and the cubic leading term `m^4/p ~ n^3/16` in terms of `p~n, m~p/2` are correct.
- **Additive definitions/bounds.** `E_+=sum_s r_{X+X}(s)^2`, `E_-=E_+` via `(a,b,c,d)->(a,d,c,b)`, Fourier/Parseval `E_+=(1/p)sum_t |S_X(t)|^4=m^4/p+(1/p)sum_{t!=0}|S_X(t)|^4`, the bounds `2m^2-m <= E_+ <= m^3`, `E_+>=m^4/p`, `maxr_+>=m^2/p`, and Cauchy-Davenport `|X±X|>=min(p,2m-1)` are correct. For `n>p` (9/13 fixtures: all `p<n` rows) `n>=p+2`, so `2m-1>=p` forces saturation. Independent bitset cyclic-OR checks confirmed `|X+X|=|X-X|=p` on 13/13.
- **AP control formula.** For a no-wrap interval (`2m-2<p`), `E_AP=(2m^3+m)/3`, `|AP+AP|=2m-1`, `maxr_AP=m`; checked against direct enumeration (including all no-wrap fixtures; wrapped cases correctly use exact cyclic convolution). Leading `E_AP/m^3 -> 2/3`, about `4/3` of the random half-density leading term, is correct.
- **CM structure and sum-product companion.** For `a=0`, `p=1 mod 3`, mapping `x -> zeta x` preserves `x^3+b`, so `zeta*X=X`; zetas `37,1262,3265,5022` and invariance verified on the four `j=0` fixtures. Multiplicative logs identify `X*` with a subset of `Z/(p-1)`, so self-convolution gives exact `r_x(g)` and `E_x`; product set includes `0` iff `0 in X`. Independent bitset cyclic-OR of log indices confirmed `|X.X|=p` when `0 in X` and `p-1` otherwise on 13/13. The multiplicative excess is confined to the four CM rows.

### 1.2 Fixture validation and handling of `X`

- Independently rechecked all 13 rows from `FIXTURES` using trial division for `p,n`, nonsingularity, `G` on curve, exact Legendre-character order sum `p+1+sum_x chi(x^3+ax+b)=n`, `[n]G=O`, `[(n-1)]G=-G`, and Hasse. All pass.
- Independent orbit traversal `k=1..n-1` produced exactly `n-1` distinct affine points and the same x-set as the independent character criterion on every fixture. `m`, `0 in X` flags, and `j=0` tags match the note/output. Table values `(p,a,b,n,G)` in `ORBIT_SUMPRODUCT_OPTION.md` match `FIXTURES` and output.
- Direct independent `O(m^2)` counts on `J0_67,T101,T211,T1009` matched `E_+`, `E_-`, sumsets, max representations, multiplicative energies, product-set sizes, max multiplicative reps, and wrapped AP energies in the stored output.

### 1.3 Re-run, determinism, and numerical comparison

- Direct re-run to a temp file exited 0; the stored output has 186 lines and the re-run reproduced all **183 non-timing lines identically**, including every fixture value, energy, ratio, control mean/sd, z score, tail fraction, AP/sparse/multiplicative value, and final stop summary. Only the three timing lines differed.
- **Runtime/determinism caveat.** Stored internal runtime is `18.469 s`; this audit re-run measured `38.715 s` internal (`39.754 s` wall), with NTT timing lines `3.513 s / 3.737 s` instead of stored `1.579 s / 1.568 s`. Numerical results are deterministic; timing output is not byte-deterministic. Treat `~18 s` as a prior-run measurement, not a fixed runtime.
- `RESEARCH_LOG.md` Sec. 236 numerical summary matches the note and stored output. All control means match `E_rand` (`RS` mean ratio `1.00002499`, `RP` mean ratio `1.00007950`); sparse-control table values reproduce exactly. No fixture, z score, range, or stopping-summary number was found inconsistent between output, note, and log.

---

## 2. Corrections and adversarial findings

1. **Dense-regime “near-minimal / collision-free” discussion is wrong as written (`ORBIT_SUMPRODUCT_OPTION.md` Sec. 1.5, lines 198-202).** At density `m~p/2`, pair sums almost all distinct, near-minimal collisions, and a nearly collision-free 2-sum hash are impossible: there are `p` bins for `m^2` pairs, forcing average multiplicity `~m/2`, support saturation (`p` forced for 9/13 by Cauchy-Davenport), and `E_+ >= m^4/p ~ m^3/2`. The observed `E_+ ~ m^3/2` is large in absolute terms and collision-heavy; it is merely at the **random-subset baseline**. Near-minimal `2m^2-m` and distinct pair sums apply only in the sparse regime `p >> m^2`, not here. Rewrite the dense bullet as “sub-random energy / additive Fourier uniformity,” and keep the stop criterion explicitly as “random-scale,” not “small/near-minimal.”
2. **False sentence in script/output about sparse random sumsets (`orbit_sumproduct_toy.py` lines 691-692; `orbit_sumproduct_output.txt` lines 135-136).** It says sparse random `|A+A|` “already covers almost all of F_p.” The actual reported random means are `~423/1009` (41.9%), `~3304/8209` (40.3%), and `~13123/32803` (40.0%)—about 40%, not almost all. They are still far larger than AP `2m0-1 = 63, 181, 363`, so the sensitivity conclusion stands; reword to “a constant ~40% fraction, far above the AP sumset.” Similarly, the note line 376 “both sumsets cover all of `F_p`” should be qualified: orbit sumsets do; AP sumsets do only on wrapped cases, while the four no-wrap APs have size `2m-1<p` (still `K_AP≈2`).
3. **Control/tail reporting precision.** `B_SUB=64` RS controls alone are used for `tail>=`; the 16 RP controls are used only for `z(RP)`. The note line 447 claim “no positive-tail excess vs 80 random controls per fixture” should say 64 RS tail controls (or actually pool 80). Also, a uniform random permutation image `pi(X)` is distributionally *identical* to a uniform same-size subset, so RP is a valid permutation-invariance/implementation check, not a distinct second null. In Sec. 4.1, `z=-2.497` is the largest `|RS z|`; the largest overall control `|z|` is `RP z=-2.811` (same F6 fixture). The substantive claim—no upper-tail additive excess, finite multiple testing—is intact.
4. **Timing/number mismatches in prose.** Note line 422 quotes NTT times `1.648 s` (additive) and `1.640 s` (multiplicative), but stored output lines 42/49 show `1.579 s` and `1.568 s` (and these timings vary by run). Lines 4-5 and output line 185 should call the *numerical* output deterministic rather than the full output/runtime. Also note line 287 attaches `5.457e-12` to the fixture NTT/FFT array check, where stored output line 41 has `4.093e-12`; `5.457e-12` is the later maximum including Sec. 4/sparse controls (output lines 110/184).
5. **Validation cost nit.** `enumerate_x_orbit` uses `all(xs.count(x)==2 for x in X)`, an `O(m^2)=O(n^2)` validation scan, while output line 168 says “plus `O(p)` validation.” This is diagnostic-only and does not affect the conclusion or the `O(p log p)` convolution claim, but either replace the scan with a `Counter`/sort check or disclose the quadratic validation overhead; timing prose should not suggest all validation is linear.
6. **Missing hypothesis nit in formalization (`ORBIT_SUMPRODUCT_OPTION.md` Sec. 1.1).** Sec. 1.1 states only that `n` is prime and `n != p`, then uses that `n` is odd (`n` odd prime, no 2-torsion, `|X|=(n-1)/2`). A prime-order curve with `n=2` exists (e.g. over `F_5`), where those claims fail. State `n` odd (`n>=3`) explicitly, as Sec. 1.2 later does. All 13 fixtures have odd `n>=79`, so no computed result is affected.

---

## 3. Stop verdict

The negative/stop verdict **stands** for the tested diagnostic direction:

- independently confirmed `|X+X|=|X-X|=p` on 13/13, `K_+=1.7179..2.0434` (`p/m≈2`);
- `E_+/E_rand=0.995071..1.000565` (mean `0.999534`), RS `z in [-2.497,0.561]`, RP `z in [-2.811,0.747]`, no upper-tail excess (tail fractions `0.188..1.000`), and no additive upper anomaly;
- same-size AP positive controls decisively detected (`E_AP/E_rand=1.1409..1.3615`, `maxr=m`, `z_AP=52.8..795888.2`), and sparse controls remain sensitive;
- product sets are saturated (`p` or `p-1`) and multiplicative excess occurs only on `j=0` CM rows (`z=9.6..181.1`, matching `zeta*X=X`), which is a separate operation;
- the diagnostic uses full-orbit enumeration plus `O(p log p)` convolution, excluded from preprocessing; no sublinear representation/exploit is exhibited, and no `O(n^(1/3))` or ECDLP claim is made.

Scope limit: this is finite evidence on 13 curves (`p<=32803`), not a proof that `E_+(X)/E_rand -> 1` for every prime-order family; the note's Open item 9 correctly says so. The stopping rule is triggered for pursuing this as a solver lead, while the corrections above should be applied if the note/output is later revised.
