# Independent audit — Erasure recovery through redundant elliptic computation (Codex5 Priority 3)

**Date:** 16 December 2026  
**Audited files:** `ERASURE_RECOVERY_OPTION.md`, `erasure_recovery_toy.py`, `erasure_recovery_output.txt`, and `RESEARCH_LOG.md` Sec. 171.  
**Scope:** exact finite toys at `b=5,7` only. No `O(n^(1/3))` or ECDLP claim is made or implied.

## Verdict

**The negative/stopped verdict stands.** All reported exact values and counts reproduced (output identical except the runtime line). The exact seed optima exceed `b/3` in every tested network, the cross-chain saving is exactly one bit (net3), and the stopping rule is supported. Several wording qualifications and one general formal-model overstatement should be corrected, but none changes any computed value or the conclusion.

## Verified items

### 1. Formal model, networks, and functionality

- **Deterministic inference hypergraph / seed model:** variables with finite domains, public set `K`, unknowns `U`, rules `T -> h` with total functions on valid witnesses; seed set `(S, alpha)`; monotone closure `Cl(K union S)`. Model is coherent.
- **`r_bits` vs `r_var`:** `r_bits = r_peel^bits` charges Boolean bits 1 and group words `ceil(log2 n)=b`; `r_var` counts each unknown variable as 1. Since a bit-only seed of size `b-1` exists and `b > b-1` (also exact `log2 n > b-1` for all fixtures), no minimum-bit-cost seed can contain a group word, so scalar-bit subset enumeration is exact for `r_bits`. Independently verified by exhaustive weighted subset search over all unknown variables (weights 1 for bits, `b` for words) for every network at `b=5,7`; exact minima and counts match.
- **Network definitions:** net1 binary `R_{i+1}=2R_i+s_iG` with `F/B/D`; net2 forward `R` + anchored reverse/duplicate chain `T` (`T_0=O`, `T_b=Q`) with `TF/TB/TD` and bidirectional `EQ`; net2nc same without `EQ`; net3 binary chain plus shared-endpoint base-4 window rules `WF/WB/WEa/WEb` on 2-bit blocks (final 1-bit block when `b` odd has no window rules); net4 MSB chain + LSB chain `P` + all block-sum `BSP/BSR` rules. Rule counts, variable counts, active-rule counts, and incidences match the report tables:
  - `b=5`: `U` = 9/13/13/9/13; active rules = 13/34/26/20/34; incidences = 26/60/52/43/68 (net1/net2/net2nc/net3/net4).
  - `b=7`: `U` = 13/19/19/13/19; active rules = 19/50/38/30/50; incidences = 38/88/76/65/100.
- **Fixtures and functionality:** five prime-order elliptic fixtures E17/E31/E67/E127/T101 are valid (nonzero discriminant, `#E=n`, `G` on curve, `[n]G=O`); five modular-multiplication controls have `ord(g)=n`. Re-run confirms **136,632** rule evaluations, 0 mismatches/undefined; opaque group **162,702**/0; alternate generators **108,468**/0; random reversible chains **7,041** pointwise checks/0 violations; value-closure **1,396** target checks/0 failures. Zero-seed value closure recovers 0 bits (`min=max=0`).

### 2. Exact `r_peel` values and diagnostics

- **`r_bits` at `b=5 | b=7`:** net1 = 4|6, net2 = 4|6, net2nc = 4|6, net3 = 3|5, net4 = 4|6; i.e. `b-1` except net3 `b-2`. Ratios: 2.40|2.57 and net3 1.80|2.14; all FAIL (`> b/3`), minimum ratio 1.80.
- **`r_var` at `b=5 | b=7`:** 4|6 for net1/net2/net2nc/net4; **2|3** for net3. Independently checked examples `s4,R2` (b=5) and `s6,R2,R4` (b=7) recover all bits/all variables; these are misleading as bit-cost seeds because each word adds `b` bits (b=5 example costs 6 bits > 4; b=7 example costs 13 bits > 6).
- **Cross-chain synergy:** net3 minimum bit seed sets are all synergy sets (2/2 at b=5, 3/3 at b=7); b=5 example `s0,s1,s4` gives MSB-only 3/5 -> full 5/5; b=7 example `s0,s1,s2,s3,s6` gives MSB-only 5/7 -> full 7/7 via window endpoints `R4,R6` recovering `s4,s5`. Net2 and net4 have 0 synergy sets; saving is exactly one bit.
- **Stopping sets / packing:** exhaustive inclusion-minimal stopping sets at `u<=19` match counts/histograms/examples and maximum disjoint packings 2 (b=5), 3 (b=7). Independent check confirms every minimal stopping set contains a scalar bit, including net2nc. Every minimum bit seed set hits every minimal stopping set (script assertion passes). Packing gives `r_var >= floor(b/2)` (weaker than exact `r_var`).
- **Witness-oracle fakes:** Fake A recovers all `b` bits with 0 bit seeds in all 20 elliptic fixture/network cases when unknown group words are free; rejected and charged `b` bits per word. Fake B in net1 b=7: seeds `s0..s4` give honest 5/7 bits; free `R6` gives fake 7/7; charging `R6` gives cost `5+7=12 > r_bits=6`. Both are clearly rejected accounting.
- **Planted positive controls:** `planted_7` found `r=2` (11 min sets, example `s0,s1`, 0.857 of b/3), PASS; `planted_5` found `r=1` (6 min sets, example `s0`, 0.600 of b/3), PASS. Solver detects genuine sub-`b/3` seeds.

### 3. Re-run and transparency checks

- **Re-run:** two runs executed; output matches `erasure_recovery_output.txt` on all 256 non-runtime lines (all fixtures, tables, counts, verdict text), differing only in the `Runtime:` line. Recorded runtime 9.026 s; one loaded first run 23.458 s (wall 24.3 s), warm rerun 7.903 s (wall 8.1 s). Runtime is ~8–9 s under normal load and well under 2 min; deterministic output confirmed.
- **No hidden target-witness cheat in seed discovery:** `solve_topology` uses only the dependency topology built on a dummy additive cyclic group (`n=1,000,003`); no witness values or target `k` enter the subset search or closure. `witness(k)` is used for functionality/diagnostic checks only, and the fake tests explicitly label and reject free witness injection.
- **Charging:** every guessed scalar bit/group word is charged (or counted as a variable only in the explicitly diagnostic `r_var`); all words cost `b` bits in `r_bits`; fake free words are rejected. Group words are clearly stated as atomic, with partial coordinate-bit splitting explicitly listed as untested.
- **Controls/topology limitation:** clearly stated that opaque, modular-multiplication, and random reversible controls share the elliptic dependency hypergraphs, so equal `r_peel` is structural; this shows absence of an elliptic advantage in this model, not equivalence of all encodings. Random-chain `r_peel` is read from the net1 topology cache rather than independently re-solved, consistent with that stated limit.
- **Finite scope and cost:** caveat states finite `b=5,7` toys, not a universal theorem. Cost formula `T = C_net + C_rule + C_seed + O(2^{r_peel} A)` matches Priority 3; memory proxy `S_net+A`, local table max 4 (net3) / 2 (binary,diff), `O(b)` group ops for halving/block division, no hidden `2^w` table. Rule table charge counts are internally consistent (`C_seed` discovery eval counts 31/26/127/120, `2^r*A` values, ratios).
- **Stopping supported:** exact `r_bits > b/3` (1.80x minimum), discovery eval counts (127 vs `2^{b/3}=5.04` at b=7) exceed budget in toy, no generic advantage, witness-dependent fakes rejected. These support stopping for the tested finite model.

## Corrections / qualifications needed (none changes verdict)

1. **Sec. 1.3 hitting-set equivalence is overgeneralized.** For an arbitrary hypergraph with target subset `B`, failing to hit a stopping set `T` that contains no scalar bit need not prevent recovering all bits. The claim "`S` recovers all scalar bits iff `S` intersects every stopping set" and "`r_peel` is the minimum hitting-set size of minimal stopping sets" require the qualification that every nonempty stopping set meets `B` (or that stopping sets are taken to be those containing a target bit). The qualification holds in all tested networks (verified: every minimal stopping set contains a scalar, including net2nc), so the computations and table are valid; the general statement should be qualified.
2. **Stopping-rule item (2) wording is inverted.** Sec. 5 says "Stopping rule triggered (all applicable)" and the output says "Stopping rules: all fail", then item (2) says exponential rule tables: none used here (max 4). The exponential-table stop criterion is **not triggered** by the tested networks; the generalized base-`2^w` window table tradeoff (`max(b-w,w) >= b/2` at `w=b/2`) is a hypothetical, family-specific accounting obstacle, not an observed exponential table. Stopping instead rests on items (1), (4), (5), plus no generic advantage (3). Also the window tradeoff is heuristic/family-specific (already labeled so in the caveat); for multiple unseeded blocks the analogous table charge is `2^{wc}` balanced against `b-cw`, which also gives exponent `>= b/2` if table extraction is required, but this is not a universal theorem.
3. **Asymptotic extrapolation needs qualification.** The sentence "asymptotically `r_bits = b-O(1)` makes `2^{r_peel}=Omega(n)`" extrapolates the observed `b=5,7` family pattern beyond the exact toy; the caveat correctly disclaims a universal theorem. Label the asymptotic remark as a heuristic extrapolation for these network families rather than a proven result. (The negative/stopped verdict at `b=5,7` does not depend on it.)
4. **Minor wording/coverage gaps.**
   - "Every network" in the 1,396 value-closure check refers to the four main networks; net2nc is excluded from that loop (its structural `closure(K)=0` bits is reported) and from the script's stopping-set enumeration/table. Independent check: net2nc has the same stopping-set counts/histograms/packing as net2 (10 minimal, packing 2 at b=5; 21, packing 3 at b=7), so no numerical issue.
   - Output Fake B says "charging `R6` at `log2(n)=7` bits"; exact `log2 n < 7` for n=67,107,127. Should say `ceil(log2 n)=b=7` (or `>6.74`), as the report itself correctly does; cost still exceeds `r_bits=6`.
   - Cost formula uses `2^{r_peel} A` while the table uses `r_bits`; clarify that `r_peel` in the cost expression is the entropy parameter `r_peel^bits` (`r_bits`), not `r_var` (the report's caveat already says `r_bits` is the meaningful entropy; making the notation explicit would avoid confusion).
   - net3's 1-bit final block when `b` is odd has no window rules; the text says window rules are for 2-bit blocks, which is consistent, but noting that the final 1-bit block is handled by the binary chain alone would remove ambiguity.

## File

Audit report created at: `ERASURE_RECOVERY_AUDIT.md`  
No existing files were modified.
