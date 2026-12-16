# Audit: `EXTFIELD_CROSSOVER_ESTIMATE.md` / `extfield_crossover_estimate.py` / `extfield_crossover_estimate_output.txt`

**Auditor:** independent adversarial check, read-only on existing files (only this
new file created). **Runtime:** script re-run 0.06–0.13 s; full audit < 5 s.

## Bottom line

The note is unusually well-scoped and honest about heuristic status: the
toy-solver no-crossover argument, the conditional exponent table, the dense
Froberg crossover range (~130–377 bits), the non-subset S* ceilings
(~2^66/2^46/2^55/2^30.6), the 128/256-bit resource tables, and the "no
prime-field consequence / no practical attack" framing all check out. The
conclusion survives the defects below. However, there are **two real
numeric/label errors** (uncertainty table columns; subset-opt S* table),
**one overclaim about S >= 10^15**, and several smaller consistency issues that
should be corrected before the note is cited.

## Verified

- **Re-run:** `python extfield_crossover_estimate.py` takes ~0.06–0.13 s and
  reproduces `extfield_crossover_estimate_output.txt` byte-for-byte
  (SHA-256 of normalized output matches, 21,355 bytes).
- **Toy formulas/counts:** orbits `C(q+m-1,m)`, ratios
  `(att*ms/att)/BSGS_ms`, `gadd/orbit`, q=5 ratios 6.6x–947.9x, q=3 ratios
  3.2x–143.4x; q=5 selected rows match `ext345_reduced_arity_output.txt`
  (solver ms/att, attempts, BSGS ms, actual toy orders n=127/653/3109/15619).
  m=2 EXT6 figures (168/7008/31536 attempts; 342 BSGS adds, 22.95 ms vs
  29.47 s -> 1284x) match `ext6_index_calculus_output.txt`.
- **No-crossover for measured solvers:** enumeration total
  `q^{d+1}/m! = n^{1+1/d}`, MITM d=6 m=5 total `q^4 = n^{2/3}` (memory
  `q^3`), m=2 total `q^{d-1} = n^{(d-1)/d}` (d=2 tie only); all exceed
  rho/BSGS `n^{1/2}` (or tie) in exponent. Correct.
- **Conditional exponent table (§3 / output §1):** balanced LP
  `(2-2/d)/d` = 1/2, 4/9, 3/8, 8/25, 5/18; plain whole/reduced `2/d`;
  subset-opt `2/(d+1)`; d=2 degenerate reduced. All entries and
  "beats/ties/loses" labels verified. Reduced-LP saturation at `q^2` is
  explicitly labeled a heuristic boundary extrapolation.
- **Dense Froberg proxy:** C values match source estimates in
  `EXT345_REDUCED_ARITY_OPTION.md` / `M5_SYMMETRIZED_OPTION.md`
  (4/66/4,960/1,581,580/2,063,130,048 and 3/36/1,330/230,300), and are
  properly labeled generic size estimates, not measured solvers.
  Crossovers 198.9, 231.3, 130.1, 295.7, 261.6, 197.1, 376.9, 301.6,
  276.7 bits and q-bits all reproduce. **Dense memory arithmetic is
  correct** (`C^2 * lq bits / 8`; log2 MB 44.9 for d=6 m=6 is
  ~3.2e13 MB ~3.3e19 bytes; 3.5 for d=5 m=4 is ~11 MB).
- **S* non-subset rows (§5c / output §5):** all LP, reduced, and plain-whole
  rows verified analytically (e.g. d=2 LP constant 2^5.9; d=4 reduced
  2^6.3; d=6 LP 2^66.0, reduced 2^45.8; d=5 LP 2^54.6, reduced 2^30.6;
  d=4/5/6 plain whole 68.3/79.4/85.9). Dense-vs-S* statements: d=6 LP
  ~2^27 above, d=6 reduced ~2^7.6 above, d=5 reduced ~2^0.5 above;
  d=3 LP and d=4 LP dense are below S* at 256 bits and cross earlier.
- **Resource accounting (§5d / output §7):** all 128- and 256-bit rows
  verified (lq, lBx, lAtt, lLAops, sparse lmem bytes, lPre, lICid,
  lICdense, lRho). E.g. 256-bit d=6 LP: q=2^42.67, Bx=2^34.56 (~2.6e10),
  attempts 2^71.1, LA ops 2^72.7, mem 2^39.78 bytes (~0.95 TB), ideal
  2^73.1, dense 2^163.9, rho 2^137.1. At 128 bits ideal 2^37.6 vs rho
  2^73.1 and dense 2^128.4 (md numbers correct).
- **Uncertainty formula:** `Delta = log2(factor)/(0.5-e_n)` is right, and the
  script's prose example ("10^3 error moves d=6 LP by 45 bits, d=5 reduced
  by 100 bits") is correct (44.85, 99.66).
- **Labels/scope:** proved-vs-heuristic table, unit constants C_ADD=12d^2,
  C_LA=2d, kappa=1, S proxy and LP heuristics are all labeled heuristic /
  unbuilt / not measured. No prime-field ECDLP consequence is claimed
  anywhere; scope is family-specific E(F_{q^d}) with subfield factor base.

## Errors and corrections

### E1. Uncertainty table columns are mislabeled (real arithmetic error)
`extfield_crossover_estimate.py` lines 433–445 print `1.0/gap`, `3.0/gap`,
`6.0/gap` under headers `10x bits`, `1e3x bits`, `1e6x bits`. These are shifts
for factors **2x, 8x, 64x** (1, 3, 6 bits), not 10x, 10^3x, 10^6x.
`EXTFIELD_CROSSOVER_ESTIMATE.md` §6 item 2 (lines 253–258) repeats them as
"Per 10x / 10^3x / 10^6x", understating shifts by 3.32x. The script's own
note at lines 446–448 uses the correct log2(10^3), contradicting its table.

Correct shifts for 10x / 10^3x / 10^6x (`log2 F / gap`):
- d=6 balanced LP (gap 2/9): **14.9 / 44.8 / 89.7** bits (not 4.5/13.5/27.0)
- d=5 reduced (gap 0.1): **33.2 / 99.7 / 199.3** (not 10/30/60)
- d=5 balanced LP (gap 0.18): **18.5 / 55.4 / 110.7** (not 5.6/16.7/33.3)
- d=6 reduced (gap 1/6): **19.9 / 59.8 / 119.6** (not 6/18/36)
- d=4 balanced LP (gap 0.125): **26.6 / 79.7 / 159.5** (not 8/24/48)
- d=3 balanced LP (gap 1/18): **59.8 / 179.4 / 358.8** (not 18/54/108)

Fix: either relabel headers to 2x/8x/64x or change multipliers to
`math.log2(10) * k` for k=1,3,6.

### E2. Subset-opt S* rows in §5 are wrong ("LA>rho" instead of finite ceilings)
Output §5 prints `LA>rho` for every balanced plain subset-opt row, and md
lines 201–202 say "Plain subset-opt ... have LA>rho". Cause:
`s_threshold()` (script lines 160–188) checks `lLA >= lrho` using the S=1
optimal b (invalid for subset-opt because b_opt depends on S) and requires
`win(hi=1000)` where the relation cost at S=2^1000 dominates, so it returns
`None` which the printer always calls `LA>rho`. In fact subset-opt cost goes
to 0 as S -> 0, so a finite S* always exists at fixed n.

True S* at n=2^256 (bisection on the same `log_cost_terms` model):
- d=3 subset-opt: **log2 S* = 9.99** (constant in n; departs from whole/LP)
- d=4 subset-opt: **68.31** (= plain whole; b_opt hits q/2)
- d=5 subset-opt: **79.45** (= plain whole; cap)
- d=6 subset-opt: **85.92** (= plain whole; cap)
- d=2 subset-opt: exponent 2/3 loses asymptotically; fixed-n S* is
  ~2^-56.5 at 256 bits (below 1), so "never for S>=1" is fine but the
  printed reason is still wrong.

At 80/128/160/192/256 bits the d=4/5/6 subset rows should equal the plain
whole rows (24.3/36.3/44.3/52.3/68.3; 26.6/41.0/50.6/60.2/79.4;
27.3/43.3/53.9/64.6/85.9) and d=3 should be 10.0 at all sizes.
Consequences: dense d=6 plain subset (S=2^92.8 > S*=2^85.9) also exceeds S*
at 256 bits and crosses at 276.7, consistent with output §4/§6; dense d=5
subset (2^61.8 < 2^79.5) wins at 256 bits and crosses at 197.1; dense d=4
subset (2^36.8 < 2^68.3) wins and crosses at 130.1; dense d=3 subset
(2^18.1 > 2^10.0) tie-loses at 256 bits by 4.1 bits (already shown as
`tie-4.1` in §4 but omitted from the §5b table and the "never/tie-lose" list).

### E3. Overclaim: "with S >= 10^15 they mostly move above 256 bits" is false
md lines 36–38. Counting the 12 options with finite positive crossovers in
output §4:
- S=1e15: **8 below 256 bits** (d=4 plain/subset 182, d=5 LP 229, d=5
  plain/subset 157, d=6 LP 183, d=6 plain/subset 148) and only **4 above**
  (d=3 LP 769, d=4 LP 335, d=5 reduced 449, d=6 reduced 280).
- S=1e18: still **7 below / 5 above**.
- A majority above 256 bits requires about S ~ 1e21 (at 1e21: 8 above,
  4 below; d=5/d=6 plain whole/subset still below).

Fix wording: "at S >= 10^15 the d=3/d=4 balanced-LP and d=5/d=6 reduced
options move above 256 bits, while d=5/d=6 balanced LP and plain whole/subset
remain below 256 bits until S ~ 10^18–10^21."

### E4. d=4 subset-opt wrongly labeled "tie exponent"
md item 3 (lines 31–33), §5b note (line 170), and §7 bullet (lines 289–290)
attach "(tie exponent n^{1/2}, constant-factor win only)" to "d=4 balanced
plain whole/subset". Only the whole-FB variant has exponent 1/2; subset-opt
has exponent **n^{2/5} (0.4)** and a genuine asymptotic win. Its dense
crossover coincides numerically with whole-FB (130.1 bits) only because at
S=2^36.8 the optimal b hits the cap b=q/2 (checked: unconstrained b_opt
2^33.0 > cap 2^31.5); the same identity holds for d=5/6 subset-opt at large
S (not just "d=5,6" as line 162 says; d=4 too). The tie label also
understates that this 130-bit dense number is a tie-only constant win only
for plain whole.

### E5. Script toy `n` column is q^d, not the measured toy group order
Script line 256 computes `n = q**d`, printing 125/625/3125/15625 for q=5
(and 27/81/243/729 for q=3). The measured curves in
`ext345_reduced_arity_output.txt` have actual orders **127/653/3109/15619**
(q=5) and **37/73/271/757** (q=3); md §4's q=5 table correctly uses the
actual orders (EXT6 q=3/5/7 d=6 orders: 757/15647/117617). So md and script
disagree in the toy n column; the model/extrapolation uses n=q^d, which is
off by up to 37% at q=3 (37 vs 27). Fix: store actual n in `TOY` and/or label
the script column `q^d`. Minor: rounded BSGS timings also drift slightly
from source (e.g. q=5 d=5 m=5 prints 0.60 vs source 0.62 ms; q=3 d=4 m=3
0.04 vs source 0.05 ms), changing toy ratios by ~10–20%; immaterial.

### E6. Minor labeling/model-consistency items
- md line 230: "relation attempts at S=2^53 cost ~2^124 relation ops
  (ideal S=1 total 2^73)" — S=2^53 is **not** dense S for d=6 balanced LP
  (that is 2^92.8, giving dense total 2^163.9); 2^53 is the d=6 reduced
  plain dense constant. Label it as a hypothetical/intermediate S or quote
  the actual dense total 2^163.9.
- md line 240 / output §1 say "total = max(attempts, LA) = q^2", while the
  calculator's `ltot` is the arithmetic sum `S*A + LA` (`logsumexp`).
  Exponents are identical, but constants/crossovers use the sum; state that
  explicitly (sum is the more conservative cost model).
- md item 4 (lines 43–45): "dense S exceeds S* for d=6 m=5/6, d=5 m=5,
  d=5 m=4" is true for d=6 m=5 reduced, d=6 m=6 LP **and** plain
  whole/subset, d=5 m=5 LP only (dense 2^61.8 < whole/subset S* 2^79.4),
  and d=5 m=4 reduced. Worth naming the option since d=5 m=5 plain whole
  actually crosses at 197 bits (<256).
- md §5b "Never/tie-lose ... d=3 reduced and balanced plain" should
  distinguish d=3 plain whole (never, exponent 2/3) from d=3 plain subset
  (tie-lose by 2^4.1); d=4 reduced plain tie-loses by 2^9.2; d=2 LP
  tie-loses by 2^0.1. Output §5/§4 already contain the correct d=3 subset
  value; only the md summary omits it.

## Summary

Verdict: **accept the qualitative conclusions (toy solvers never cross;
conditional exponents right; dense-proxy crossover ~130–377 bits and huge
memory; S* ceilings at 256 bits ~2^66/2^46/2^55/2^30.6; no practical attack;
no prime-field claim), but correct E1–E4 before citing.** E1 and E2 are
genuine arithmetic/algorithm bugs in the calculator output and md tables;
E3 is an overclaim contradicted by the output's own §4 table; E4 is a
mislabeling of subset-opt exponent; E5/E6 are consistency/label fixes.
No existing files were modified.
