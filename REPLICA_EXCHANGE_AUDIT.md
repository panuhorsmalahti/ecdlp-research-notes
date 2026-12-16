# Independent audit: `REPLICA_EXCHANGE_OPTION.md` (Codex5 Priority 10)

**Files audited:** `REPLICA_EXCHANGE_OPTION.md`, `replica_exchange_toy.py`,
`replica_exchange_output.txt`, `RESEARCH_LOG.md` Sec. 187.
**Audit action:** re-read all four; re-ran `python replica_exchange_toy.py` from the
workspace root with output redirected to a temp file; independently re-derived the
Markov-chain identities and recomputed selected witness/F5_3/meanH-vs-maxH values.
Only this file was created; no existing file was modified.

## Verdict

**The negative result for the tested toys stands, and stopping this direction in the
tested scope is justified after the documentation corrections below.** No reproducible
elliptic conductance or hitting-time advantage over random codebook permutations was
found. This is a finite-toy falsification/diagnostics study, not an impossibility proof,
and no `O(n^(1/3))`, sub-rho, or ECDLP algorithm is claimed (none appears in the audited
files). The script and delivered output are correct on the substantive computations; the
necessary corrections are all in the write-up/log wording plus one misreported planted
conductance.

## Rerun and numerical verification

- Rerun exited 0. Output has 207 physical lines (185 nonblank) in both the delivered and
  rerun files; **all lines are identical except the final internal-runtime line**
  (`21.681 s` rerun vs delivered `39.803 s`; environment timing only). Doc's "185 lines"
  is the nonblank count.
- All script assertions passed (fixture primality/orders/point counts, encodings
  injective, `q` symmetric/row-stochastic, unique zero sets, Cheeger inequalities on every
  computed exact-conductance case).
- Global residuals match the doc: detailed balance `6.939e-18`, stationarity `1.110e-16`,
  reversible-similarity asymmetry `1.110e-16`, hitting-system residual `6.403e-13`,
  exchange-flux residual `1.735e-18`.
- Tolerance validity: residuals are at float64 roundoff for exact finite matrices.
  Independent condition-number checks for the larger hitting systems gave max condition
  numbers about `5.5e2` (T101 soft), `1.0e3` (T211 soft), and `5.1e2` (witness F3_7,
  N=392), so `6.4e-13` residual corresponds to forward error around `1e-9` or less, far
  below the 3-decimal reported hitting times. Cheeger tolerance `1e-9` is comfortably
  valid for matrices of size <= 12 or 9. Note the "exchange-flux residual" is essentially
  `min(a,b)-min(b,a)` by construction; the substantive reversibility evidence is the
  joint-matrix detailed-balance/stationarity check (which passes).
- The `spectral_gap` similarity symmetrization changes entries by O(`1e-16`) only; gaps
  as small as `4.4e-4` are still resolved to ~13 significant digits.

## Verified items

**Formalization (Sec. 1).**
- Finite spaces, public encoding `B(s)` = fixed-width x-coordinate bits plus y-parity bit,
  injective on every orbit; `m=4,4,3,5,5,6,6,8,9`; witness states
  `(bits, r_1..r_{b-1})`, counts `N=12,200,392`, Horner violation count `A(w)` including
  `s_int>=n`, and `t(w)` from the final Horner step. Unique zero sets verified in code:
  scalar zero set is `{k}` by injectivity; witness zero state is the unique consistent
  witness for the unique scalar with codeword `c*`.
- Energies `E_j` (prefix cumulative mismatches; witness adds `A`) and Gibbs family
  `pi_j(w) ∝ exp(-beta_j E_j(w))` are correctly defined. Exact conditional target
  `pi_L(.|E_L=0)` is uniform on the zero set = `delta_k` (scalar) or singleton witness;
  rejection success `s=pi_L(E_L=0)` and its `1/s` charge are explicit. Hard-prefix
  `Unif(S_j)` is correctly identified as the zero-temperature limit and as a geometry
  diagnostic whose top singleton is not oracle-free initialization.
- Symmetric proposal `q` and MH kernel satisfy detailed balance/stationarity; hard
  restriction is rejection on `S_j^c`. Exchange kernel acceptance is the correct MH
  ratio; for nested hard uniforms expected acceptance is `|S_{j+1}|/|S_j|` (matches code).
  Joint chain is the 1/2 within-level (uniform replica) + 1/2 adjacent-exchange (uniform
  pair) mixture; each component is reversible w.r.t. the product `Pi`, so the mixture is,
  and code matches this construction (including rejection mass on the diagonal).
- Spectral gap, exact conductance by subset enumeration, Cheeger bounds
  `gap/2 <= Phi <= sqrt(2 gap)`, overlap diagnostics `BC/ov/TV`, expected swap acceptance
  sum-min formula, and hitting-time linear system `(I-P_{A^cA^c})h=1` are correctly
  implemented. `ov=swap` in the printed tables is exact here because each adjacent pair
  differs by one binary mismatch at `lambda=ln2` (not a general identity, but not claimed
  as one).
- No target-tuned `k` in energies/kernels/schedules: targets are deterministic functions
  of `n`; `c*=B(Q)` is public; `lambda=ln2`, ladder, and proposal are fixed; random
  controls fix the public codeword and permute the codebook; planted control is the
  declared known-easy encoding. Hard top-level rejection cost and soft `1/s` conditioning
  are charged; no auxiliary conditional sampler is hidden. Witness random controls are
  explicitly not full-histogram matched (`wit_hist_eq=False`), correctly disclosed.

**Results (Sec. 3 and output).**
- Scalar hard-prefix: all table entries match output. T101 min gap `0.0009`, mean hitting
  `178.915`, max `1070`, random controls identical with better gap/hitting `0/8`; T211
  gap `0.0004`, mean `392.985`, max `2270`, better `0/8`. T101 level sizes
  `107,64,30,12,6,2,2,2,1`, swaps `0.5981,0.4688,0.4000,0.5000,0.3333,1,1,0.5000`,
  levels 5--7 gap `0.0009`; top 2-state hitting `1070=1/(2*(0.05/107))` exact. Planted
  T101 gap `0.1031`, maxH `8.838`; T211 `.0944`, `8.284`. Smaller fixtures' counts match
  (`8/12,6/12,6/12,2/12,1/12,1/8,0/8,0/8` for random better gap).
- Scalar soft Gibbs: `hist_eq=True` on all 9 aggregate lines, verified by construction
  (permutation preserves distance histogram for fixed public codeword). T101 ell gap
  `0.0367`, meanH `78.573`, `s=0.0956`, swap mean `0.8367`, random median gap `0.0393`
  `[0.0228,0.0445]`, better gap `5/8`, hitting `6/8`; T211 `0.0365`, `136.417`,
  `s=0.0543`, random median gap `0.0320`, better `2/8`/`4/8`. All nine fixtures' table
  values and planted gaps (`0.1067` T101, `0.0974` T211) match. T101 overlap ranges
  `BC [0.9852,0.9878]`, `ov=swap [0.8285,0.8585]`, `TV [0.1415,0.1715]` verified.
- Witness arithmetic chains: F5_3 `N=12`, ell gap `0.1135`, maxH `19.054`, meanH `9.374`,
  `s=0.2606`, random median gap `0.1400`, median maxH `17.067`, random better `6/8` both.
  F5_5 `N=200`, ell gap `0.0856`, meanH `99.646`, maxH `149.433`, `s=0.0415`, swap
  `0.8613`; random median gap `0.0718 [0.0651,0.0890]`, median maxH
  `170.647 [159.162,183.847]`, better gap `1/8`, hitting `0/8`; planted gap `0.1024`,
  maxH `137.953`, `s=0.0351`. F3_7 `N=392`, ell gap `0.0942`, meanH `200.447`, maxH
  `292.236`, `s=0.0203`; random median gap `0.0903`, maxH `308.098`, better `2/5` both;
  planted gap `0.1076`, maxH `228.336`, `s=0.0187`. All three report
  `code_hist_eq=True`, `wit_hist_eq=False`; F5_5 favor does not replicate on F5_3/F3_7.
- Joint chains: F5_3 levels `[0..4]` (243 states) ell gap `0.0669`, `H_avg=9.444`,
  `Pi(A)=0.5714`, random median gap `0.0827 [0.0669,0.0885]`, H median
  `8.987 [7.629,9.444]`; planted `0.0723`, `8.405`. F5_5 levels `[0,2,4]` (125) ell
  `0.0775`, `10.196`, `0.5000`; random median `0.0784 [0.0534,0.0827]`, H median
  `11.025 [9.794,15.282]`, `Pi(A)=0.5000`; planted `0.0839`, `11.093`, `0.4211`.
  2-level F5_3 `[0,4]` (9 states): ell gap `0.1830`, `Phi=0.1432`; random median gap
  `0.1954`, median `Phi=0.1492 [0.1432,0.1615]`; planted gap `0.2077`, `Phi=0.1615`.
- Cost proxies match output for all fixtures/families: e.g. T101 hard `10006.51` (plant
  `480.01`), T211 hard `23381.41` (`876.37`), T101 soft `7478.69` (`4260.78`), T211 soft
  `25244.75` (`11473.38`), witness F5_5 `12028.50` (`16200.95`), F3_7 `39516.65`
  (`42414.31`); all elliptic entries exceed `B=n^(1/3)`.

## Corrections needed (documentation/log; script itself computes correctly)

1. **Wrong planted F5_3 witness conductance (Sec. 3.4, line ~436).** The doc says
   "planted `Phi=0.1976`". Independent recomputation (both targets; conductance is
   computed on target 1 as coded) gives F5_3 planted `min Phi=0.15859375` (level values
   `0.220139, 0.186979, 0.158594, 0.158594, 0.158594`). `0.1976` is the planted **min
   gap**, not conductance. Correct text: elliptic `0.1399`, random median `0.1501`,
   planted `0.1586`.
2. **Mislabeled F5_3 witness hitting statistics (Sec. 3.4 and Sec. 0 bullet).** The
   sentence "meanH `9.374` vs `17.067` ... planted meanH `15.121`" is wrong: `17.067` is
   the random **median of maxH**, and `15.121` is planted **maxH**, not meanH.
   Correct values: ell meanH `9.374`, maxH `19.054`; random median maxH `17.067`
   (median meanH `8.566`); planted maxH `15.121` (meanH `11.812`). Random-favor
   conclusion for F5_3 still holds on like-for-like statistics. Similarly, the F5_5
   shorthand "hitting `99.646` vs `170.647`" compares ell meanH to random median maxH;
   like-for-like are ell maxH `149.433` vs random median maxH `170.647` (random better
   `0/8` by maxH) and ell meanH `99.646` vs random median meanH `101.400` (random better
   `1/8` by meanH). F5_5 favor survives, but the statistic labels must be separated.
3. **Uncomputed T101/T211 joint claim (Sec. 0, lines ~54--55).** "T101/T211-scale joint
   gaps/hitting times are not smaller than random controls" is unsupported: no joint
   chain was built at T101/T211 scale (largest joint is 243 states). Sec. 3.5 is accurate;
   change Sec. 0 to say joint chains on the smallest toys (F5_3 243, F5_5 125, 2-level
   F5_3 9) show no elliptic advantage. Note also F5_5 [0,2,4] planted `H_avg=11.093` is
   *worse* than elliptic `10.196` (gap is better); "most joint chains" is generous for
   hitting times.
4. **Exact-conductance coverage wording.** "Exact conductance only for n<=11" is
   incomplete: T11 random controls are deliberately skipped for hard `rand>=06` and soft
   `rand>=04` (random median `minphi` there is over 6/12 and 4/12 controls, not all R);
   witness F5_3 computes conductance only for the first target; F5_5/F3_7 witness and
   the 125/243 joint chains use Cheeger bounds only, not exact conductance. Cheeger
   checks pass on every case actually computed. State this subsetting explicitly rather
   than implying all small-chain instances were enumerated.
5. **Control counts and witness targets (Sec. 2).** The stated `R=12` for `n<=13`,
   `R=8` for scalar does not cover Sec. 4: both main joint cases use `R=5`
   (`F5_3` n=3 and `F5_5` n=5), and the 2-level F5_3 conductance uses `R=8`. Witness
   F3_7 uses only the first target scalar (`ks[:1]`), while F5_3/F5_5 use both. Document
   these per-section counts.
6. **Definition of aggregate `s`.** In soft/witness aggregate tables `s` is the mean over
   the two targets: T101 soft `s=0.0956` vs detailed k=71 `0.0944`; F5_5 witness
   `0.0415` vs detailed k=3 `0.0428`. The header `s=pi_m(k)` and text "success s=..."
   suggest a single target; define it as the two-target mean. The cost proxy combines
   worst-target `min_gap`, level/target-averaged `mean_H`, and two-target-mean `s`; call
   this a heuristic aggregate, not a per-target worst-case bound.
7. **Cost/stopping overclaim (Sec. 0, 3.6, 4).** The toy budget `B=n^(1/3)` is
   1.44--6.10, while `C_schedule=Lm` alone is 20--90 and exceeds `B` for every fixture;
   planted controls also have `T_proxy>B` in every row (all `True` in output). Thus
   "`T_proxy>B` in every elliptic case -> stopping rule triggered" is vacuous as a
   quantitative trigger; hard-chain `T_proxy` also includes `n` rejection cost at the
   top singleton. The valid stopping support is: no reproducible elliptic advantage
   over matched/random controls, finite-size witness non-replication and unmatched
   witness histogram disclosed, hard top singleton not oracle-free, and soft `1/s`
   charged. Also `T_proxy` omits `C_verify`/memory and sets `C_move=1` despite per-move
   energy evaluation requiring group/scalar arithmetic; `tau=max(meanH,1/gap)` is a
   diagnostic proxy, not a proven mixing bound. These omissions undercharge, so they do
   not weaken the negative conclusion, but `T_proxy` must not be read as a rigorous
   asymptotic cost. The fixed-`lambda` statement that `1/s` "would decay exponentially
   with b" is a scaling heuristic/extrapolation, not proved for the elliptic codebook
   (a random-codebook normalization supports growth of `1/s=Z_m` like `n^{log2(3/2)}`
   at `lambda=ln2`, i.e. above `n^{1/3}`, but changing `lambda` trades `s` against
   overlap/mixing and is charged). "Statistically indistinguishable" is descriptive of
   the sampled `R=5--12` deterministic controls, not a formal hypothesis test.
8. **RESEARCH_LOG.md Sec. 187.** All numerical entries checked match the output/doc
   (no planted-Phi or T101-joint claims are repeated there). It repeats the shorthand
   "vs random `.0718/170.647`" (ell meanH vs random median maxH) and "scales
   exponentially fixed lambda" without the heuristic caveat; add those caveats when
   recording the audit. "Independent audit pending" is now fulfilled by this file.

## Bottom line

With those corrections, the negative/stopped verdict for the tested finite toys stands:
exact formalization and dense-matrix checks are sound, rerun is deterministic and
matches, planted controls behave as expected (with the stated small-toy cost caveats),
random-permutation controls equal or beat the elliptic instances, witness F5_5 does not
replicate, and no `O(n^(1/3))`/ECDLP claim is made or supported. Audit file:
`REPLICA_EXCHANGE_AUDIT.md`.
