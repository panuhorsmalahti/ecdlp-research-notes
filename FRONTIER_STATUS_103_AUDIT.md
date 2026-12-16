# Frontier status consistency audit (through §102/§103 check) — 15 Dec 2026

Read-only audit of `RESEARCH_FRONTIER_STATUS_20261215.md` (title/snapshot updates
and the appended consolidated Codex/§94–102 section) against `RESEARCH_LOG.md`
§94–102, the corresponding audit files, and the current log tail.

## Bottom line

**Consistent in substance; one stale pending-status contradiction and a few minor
qualifications.** The §94–102 bullets, the negative objective verdict, the
active Direction 6 / nonmaterialized interval-product note, and the absence of
a practical prime-field `O(n^(1/3+o(1)))` candidate or cryptographic-scale
estimate all match the log and audits. `RESEARCH_LOG.md` currently ends at
§102 (line 3349); there is **no §103 entry**, so "through §102" in the title
and snapshot is accurate.

## Verified

- **Coverage/title/snapshot:** title and snapshot say through §102; log has
  §94–102 only (last line 3349: frontier updated through §102). No §103 to
  incorporate.
- **§94 poly rank:** matches log/`POLY_RECURRENCE_RANK_AUDIT.md` — uniform
  full-column-rank FALSE, counterexamples p=7 n=5 r=0 M=3>N=2; p=13 n=11 r=1
  square/strict; p=13 n=19>p; p=101 n=11; conditional x M≤3r+5 / y M≤4r+7;
  small-prime accidents (p101 small subgroup orders), theorem not sharp.
- **§95 crossover:** matches `EXTFIELD_CROSSOVER_AUDIT.md` and log — toy
  solvers never beat BSGS; conditional ideal balanced double-LP beats rho
  d3..6; dense Fröberg proxy ~130–377 bits; family-specific only.
- **§96 Codex directions:** six directions and mapping to §99 (Dir 1 interval
  products), §98 (Dir 2 sparse agreement), §100 (Dir 3 oriented half-orbit),
  §101 (Dir 4 char-p), §102 (Dir 5 displacement rank), Dir 6 extension-field
  image hypersurface all match `CODEX_NEXT_IDEAS.md`/log.
- **§97 m=5 F4:** q=3 sym F4 qdim 3, 40.28s vs direct 10.36s (audit rerun
  35.86s/9.02s), larger basis/rows; q=5 exceeds budget/timeout; no practical
  `q^{o(1)}` solver. Matches log/`M5_SYMMETRIZED_F4_AUDIT.md`.
- **§98 sparse agreement:** `K≤2√(Dn)+O(1)`, `D=n^{1/3}` → `O(n^{2/3})`;
  no inversion/AP/Frobenius sharpening; controls match random/permutation;
  inversion counterexample (F identically zero) recorded. Matches audit.
- **§99 interval products:** dense `Θ(M²)=Θ(L^{2/3})` intermediate; materialized
  nested resultants ≥`√(L/2)` (or `√(L/4)`); balanced split worse; `M²=n^{2/3}`
  target-independent table prohibited; two-level BDFLS sqrt baseline; no
  compression beyond two-level. Matches audit.
- **§100 oriented half-orbit:** degree-3 quotient `R=κR0`, translation rows
  rank n−1, inversion +1 scalar norm, Frobenius 0, doubling quotient Θ(n), no
  orientation bit, stopping rule triggered. Matches log/audit (audit's n=3
  exception is a toy caveat, not a frontier error).
- **§101 char-p:** zero-indicator/Cartier identities valid; m≥2 state and dense
  `p^m B^m` transition; univariate Bostan-Mori nuance; mod-p multiples caveat;
  no sublinear-p multivariate transition. Matches log/audit.
- **§102 displacement rank:** full rank M/2M on generic tested operators;
  flattening stride destroys Toeplitz/Hankel; symbolic minors are generic, not
  actual elliptic `A(Q)`; no bounded displacement rank found; `M²` preprocessing
  caveat. Negative verdict stands per audit.
- **Active track/verdict:** Direction 6 running (family-specific, no prime-field
  consequence) and nonmaterialized interval-product follow-up active; final
  verdict still negative, no practical candidate, no crypto-scale estimate.

## Remaining issues (none reverses the verdict)

1. **Stale pending status (§93):** line 375 still labels
   "Symmetrized S5 (m=4) F4 robustness (§93, **audit pending**)". The log
   §93 has an appended independent audit (`S5_SYMMETRIZED_F4_B6_AUDIT.md`,
   log lines 3039–3042; rerun 4.31s all counts reproduce, minor correction:
   remainder equations sparse in degree≤B−3 e-space, not dense). This is the
   one real stale contradiction; update to "audited" and optionally note the
   sparse-remainder correction.
2. **Stale snapshot line:** line 309 says "`RESEARCH_FRONTIER_STATUS` snapshot
   updated through §93" inside the file now titled through §102. Historical
   statement, but misleading; qualify as "earlier snapshot".
3. **§101 wording (minor overstatement):** "m≥2 state Θ(B^m)" should be
   qualified as ambient state-dimension **upper bound**, not a reachable lower
   bound (audit correction); also sign-halving is worse only for m≥3 (m=2
   matches direct) and the `p^m B^m` transition is per target.
4. **§102 wording (minor overstatement):** "full rank M/2M on tested operator
   families" omits the 4 isolated M−1 boundary cases (log: 3736 rank M, 4
   isolated M−1); "no bounded displacement rank found" is the accurate scope.
5. **Encoding cosmetic:** the appended §93/§94–102 section has mojibake where
   `§`, `≥`, `√`, `κ`, `→`, `Θ` were lost (`?94?102`, `?93`, `??(L/2)`,
   `K?2?(Dn)`, `m?2 state ?B^m`, `R= ?R0`); headings around lines 338/373
   ("§91§92", "Added after ?92") are also garbled. Meaning is recoverable from
   context and the log, but should be repaired before relying on the file.

## Summary

| Area | Status |
|---|---|
| Coverage through §102 / no §103 missed | OK |
| §94–§102 content vs log and audits | OK (minor §101/§102 qualifications) |
| §94 counterexamples / verdicts / Codex directions | OK |
| Active Direction 6 / nonmaterialized interval note | OK |
| Negative verdict / no candidate / no crypto estimate | OK |
| Stale pending/status text | 1 material-to-status item: §93 "audit pending" |
| Encoding of appended section | Cosmetic mojibake, should fix |
