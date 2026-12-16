# Audit — Arithmetic carry separators (Priority 6)

**Audited:** `CARRY_SEPARATOR_OPTION.md`, `carry_separator_toy.py`,
`carry_separator_output.txt` (independent read-only audit; full rerun took
15.28 s and reproduced every non-timing field of the captured output).

## Bottom line

**Sound negative result within its stated scope; no fatal math or engineering
error.** The stopping verdict and the refusal to claim `O(n^(1/3))` are
supported: the measured separator width is `4 log2 p` bits (13.09–13.98x the
`b/3` linear-DP threshold, 26.18–27.96x the `b/6` pairwise threshold), exact
forward width is `b` at the output, and no cheap exact filter is exhibited.
The report is appropriately explicit that this is an empirical toy result,
not an impossibility theorem. Several documentation corrections are required,
mostly minor; the AC-domain-pruning sentence is factually wrong but does not
change the boundary-box conclusion.

## Verified

- **Circuit and counts (p=127..4093, b=6..11, B=7..12):** gate formulas and
  table entries verified: `10b+1` mul/mux/quotient structure, `10b` add/sub
  and carries, `4b` mux gates, `24b+2` total gates (146–266), word/q/s counts
  (e.g. 174/61/60 at p=127; 314/111/110 at p=4093), raw boundary `(X0,Z0,X1,Z1)`
  = `4B` bits (28–48). Simulation matches affine `x([k]G)` for all `k` and
  prefix-only boundary dependence is checked and passes.
- **Exact states:** `|F_t| = 2^t` at every cut in every fixture (verified in
  output); `|E_t(Q)| <= 4`, with the four listed x-only/`+n` aliases for the
  AC fixtures; p=127 cut `t=3`: `|F_t|=8`, `|E_t(Q)|=4`, box `127^4 =
  260,144,641` (27.95 bits; 24.95 bits above exact forward, 25.95 above exact
  target set).
- **Propagation:** interval box is full `p^4` at every `t>=1` for all six
  fixtures (`p=127`: 260,144,641 ≈ 2^27.95; `p=509`: 67,122,964,561 ≈ 2^35.97;
  etc.); AC full `p^4` at every `t>=1` for p=127,251; at p=509 only `t=1`
  prunes two X-words to `[464,509,464,509]`, product 55,779,102,976 ≈ 35.70
  bits (16.9% eliminated), full `p^4` for `t>=2`; all convergence and
  soundness checks pass; revisions 179/205/233 match.
- **Single-gate inequalities / fixed modulus:** `p^2` canonical mul solutions;
  projections `(w,q)` and `(a,w)` verified independently for p=127,251; fixed
  modulus removes `1-1/p` canonical and `1-2^{-B}` raw; conditional inequality
  eliminations match table (0.585–3.868% on the five tabulated fixtures);
  `(p/2^B)^4` and `4(B-log2 p)` figures match; dense `p=67` values
  `4(B-log2 p)=3.736`, `(p/2^B)^4=0.0751`, inequality elimination `72.6%`
  correct (but see the `B-log2 p` typo below).
- **Controls:** exactly 18 rows (3 fixtures × 2 controls × 3 seeds), all
  reproduce `[1,2,4,...]` exact profile and full `p^4` mid interval box (and
  AC box where run); p=509 `rand_const` seed 1 has 51 preimages as noted.
  Dimension equality for `rand_const` seeds also checked independently (equal
  gate/variable counts); `rand_ladder` equality is asserted in code.
- **DP cost / thresholds:** `L=146,170,194,218`; `log2(L 2^w)` and
  `log2(L 2^{2w})` table entries (35.14/63.10, 39.30/71.18, 43.57/79.53,
  47.75/87.73) verified; `w<=b/3` and `w<=b/6` derivations are correct under
  the stated cost model.

## Errors / corrections

1. **Wrong dense-p example algebra (§2.3, line ~155):** for `B=7, p=67`,
   `B - log2 p = 0.934` bits/word, **not 0.625**; `4(B-log2 p)=3.736` is
   consistent with 0.934. Correct the 0.625 figure.
2. **False AC pruning description (§2.2, lines ~118–120):** "quotient/carry
   domains were filtered only locally near inputs" is wrong for quotient
   domains. Independent recomputation: non-fixed word-domain counts
   20/169, 22/197, 27/225 and minimum domain 2 are correct; `s` carry domains
   are pruned only near inputs (6/60, 6/70, 6/80, first-gate indices <=15),
   but **`q` domains are pruned throughout the circuit, including every ladder
   step and the final target multiplication** (21/61, 23/71, 25/81 pruned;
   first-gate indices up to 144/146, 168/170, 192/194). Reword to "word
   domains pruned only near inputs/constants; carry `s` only near inputs;
   quotient `q` also pruned in each ladder step and at the target gate; none
   of this prunes the boundary words beyond the p=509 t=1 exception." The
   `p^4` boundary conclusion is unaffected.
3. **Inconsistent inequality range (§2.3, lines ~144–147):** the stated
   "0.017–0.114 bits at a 4-word boundary" does not match the six-fixture
   Table 2.1 or §4: values span **0.0042–0.1138** bits (p=1021 is 0.0169,
   p=4093 is 0.0042). Likewise "0.004–0.029 bits per word" covers only the
   five fixtures in the single-gate table; p=4093 is 0.0011 bits/word.
   Clarify five-fixture vs six-fixture ranges.
4. **Misleading dense-modulus bullet (§4, lines ~240–243):** heading "Gains
   only from sparse toy moduli" is backwards for inequality pruning (dense
   moduli retain *more* inequality information, up to ~4 bits vs 0.004–0.114
   bits for sparse). Also "no propagation-box reduction" for dense moduli was
   not actually measured—only single-gate inequality fractions were computed.
   Reword as: sparse fixtures make inequalities nearly vacuous; dense moduli
   make inequalities stronger but still leave ~4B−4 bits at a 4-word boundary
   (~36 bits at B=10), already far above `b/3`; full propagation was not run
   for dense moduli.
5. **Minor wording/precision:**
   - "no downward trend" (§4): the ratio actually declines mildly from 13.98
     to 13.09 across the table, approaching ~12 asymptotically; it shows no
     trend toward the threshold, which is the intended point.
   - "all six dimensions asserted equal" (§2.4): code explicitly asserts
     counts/variable counts only for `rand_ladder`; for `rand_const` this was
     verified independently here, not asserted in the script. The assertion
     compares 5 gate counts plus 4 variable/dimension counts.
   - Mid-cut widths listed as `3,3,4,4.5,5,5.5` mix floor(`b/2`) and `b/2`;
     exact forward widths are `3,3,4,4,5,5` (backward `3,4,4,5,5,6`).
   - Captured script prose says inequalities remove "~1–3%" of raw boundary
     states, whereas its own table/§2.2 gives 0.3–7.6%; fix the script wording.
   - Table 2.2 `w_box_AC` reports the max over cuts (35.97 for p=509); the
     special t=1 value 35.70 is only in the text/output per-cut row—fine, but
     label the summary column as max explicitly.

## Statistical / scope caveats

Controls are 3 seeds per fixture on only p=127,251,509, with AC run only for
p=127,251; `rand_ladder` is a structured injective-shear construction rather
than a uniformly random arithmetic circuit. These are illustrative controls,
not statistical evidence of a lower bound. The report's explicit scope
limitation (local propagation heuristics only; not all non-local/elimination
schemes or encodings) is appropriate and should be retained.

## Audit verdict

**Pass with corrections.** Corrections 1–4 above should be applied before
circulation; none changes the numbers supporting the negative/stopping
verdict or creates an `O(n^(1/3))` claim.
