# Local Lemma Audit — Codex6 Priority 10

**Audited:** `LOCAL_LEMMA_OPTION.md`, `local_lemma_toy.py`, `local_lemma_output.txt`,
`RESEARCH_LOG.md` Sec. 199. **This audit created only this file; no existing file
was modified.**

## Verdict

**The negative/stopped verdict stands within the stated tiny scalar-model scope.**
No mathematical error invalidates the probability ceiling, the LL feasibility
analysis, the edge certificates, or the cost accounting. The corrections needed
are a factual conflation in `RESEARCH_LOG.md` Sec. 199 (`shares M(k) up to 125`)
and several minor wording/labelling imprecisions in the option/log. They do not
change any computed result or the stopping conclusion. No broader impossibility,
sub-rho, `O(n^{1/3})`, or ECDLP claim is supported.

## Re-run and output comparison

- Ran `python local_lemma_toy.py` to a **temp** file outside the workspace:
  internal `runtime_s=6.933`, 456 lines. Delivered output is 456 lines,
  `runtime_s=8.094`; `Compare-Object` shows **only the runtime line differs**.
- Independent spot re-enumeration matched: condaux local-only `|W|=232,323,491,568`
  (Pr `0.725,0.720982,0.697443,0.682692`), Horner `n=5,b=3` `W=1, W_gate=8`,
  partials `n=5,t=4` `W=125, Pr=1/625`, P1 `W=216/256`.

## Verified items

1. **Formalization.** Combined event Γ_var is a valid dependency graph for
   variable resampling. Asymmetric criterion
   `p_i <= x_i ∏_{j∈Γ(i)}(1-x_j)` transforms correctly under
   `y_i=x_i/(1-x_i)` to `y_i >= T_i(y)=B_i/(1-B_i)`,
   `B_i=p_i∏_{j∈Γ(i)}(1+y_j)`. `T` monotone; iteration from 0 yields the
   componentwise least fixed point if it converges, maximizing `∏(1-x_i)` and
   minimizing `∑y_i`; `B_i>=1` or divergence implies no finite feasible `y`.
   Edge proof is correct: on an edge,
   `p_i p_j <= x_i(1-x_i)x_j(1-x_j) <= 1/16`; exact `Fraction` products
   `p_i p_j>1/16` certify infeasibility for Γ_var.
2. **Probability obstruction.** For uniform scalar and mandatory scalar
   correctness, `W ⊆ {Z=k}`, so `Pr(W)=M(k)/(n|U|)<=1/n` (and more generally
   `Pr(W)<=Pr(Z=k)=1/n`); equality iff all auxiliary assignments are valid at
   `k`. All 31 inversion fixtures satisfy exact `Pr<=1/n`; max feasible
   `LB*n=1` (direct/shares). Horner's induced scalar is nonuniform
   (`n=5,b=3`: counts 2/8,2/8,2/8,1/8,1/8), and its `Pr<=1/n` comes from the
   unique target representation plus token dilution (`|W|=1`, `M(k)=1`).
3. **Multiplicity vs dilution.** Shares `M(k)=n^(t-1)` with `Pr=1/n`
   unchanged; partials `M(k)=n^(t-1)` but `Pr=1/n^t`; Horner `M(k)=1`,
   `Pr=1/|Ω|` for these targets; condaux `M(k)=3^c 4^(3-c)` and
   `Pr=(1/n)(3/4)^c<1/n` for `c(k)=2,1,1,2`; outputbits `M(k)=1`, `Pr=1/n`.
   Shares observed `M(k)` values: 5,25,7,49,11,13; **max observed is 49**
   (`n=7,t=3`). The value 125 belongs to **partials** `n=5,t=4` where
   `Pr=1/625`, not `1/n`.
4. **Direct/shares results.** All exact: `y=n-1`, `x=1-1/n`,
   `LB=Pr=1/n`; direct repair draws `n-1`, total `n+4 = 7,9,11,15,17`;
   shares repair draws `t(n-1)`, total `tn+2t+2 = 16,23,20,29,28,32`;
   all exceed `B=n^(1/3)` on every fixture. ACTUAL-MT equals the LL bound.
5. **Multi-event certificates and local baseline.** Exact edge products for
   partials (`4/9,16/25,36/49`), Horner (`4/9,16/25,36/49,100/121,144/169`),
   full condaux (`2/25,9/98,25/242,18/169`), outputbits
   (`3/25,12/49,21/121,40/169`) are all `>1/16`. Graph structures match
   (partials/Horner paths, condaux `K4`, outputbits cliques, condaux-local `K3`).
   Condaux local-only is LL-feasible: LB `0.65160459,0.61980594,0.58910201,0.58048070`,
   all `<=Pr`; criterion residuals `<=1.835e-14`, fixed-point residuals
   `<=3.719e-14`.
6. **Gamma_var vs probability-only graph.** Partials events are mutually
   independent (all-bad product equality true all 7; structurally the residuals
   are independent uniform under a linear bijection). Empty graph gives
   `y_i=n-1`, `LB=Pr=1/n^t`, `∑y_i=t(n-1)`; for `n=5,t=2` this is 8 while
   ACTUAL-MT variable-resampling expectation is 24, so the count bound is not a
   work certificate. All LL infeasibility claims are correctly for Γ_var.
7. **Cost formula.** `C_enc=V+M`, `C_dep=∑|var(A_i)|`, `C_init=V`,
   `C_repair=|var(A_i)|`, `C_verify=M`, `T=C_enc+C_dep+C_init+∑ y_i|var(A_i)|+C_verify`
   match every representative row and memory `V+C_dep` values.
8. **Positive controls/random systems.** P1single/duplicated: `Pr=216/256`,
   `LB 0.80735782/0.57237312`, `∑y 0.22181331/0.58491781`, repair bounds
   `0.44362662/1.1698356`, totals `20.443627/33.169836`, ACTUAL-MT
   `0.176/0.352` (residual 0), MC 300/300 within cap mean `0.17/0.34`, max
   `4/8`. Duplication leaves Pr and actual work unchanged under the
   lowest-index rule (duplicate copies are never selected), lowers LB, raises
   cost. Random 12: 4 feasible/8 infeasible (all `s=1` feasible, `s=2,3`
   infeasible), feasible `LB/Pr∈[0.851632,0.878151]`, `LB<=Pr`, max criterion
   residual `1.65e-14`; infeasibility is numeric divergence, not an exact cert.
9. **Labeling/scope.** Edge certificates are exact rational; multi-event
   feasible fixed points and random divergence are numeric; ACTUAL-MT is
   float64 linear solve under the lowest-index violated-event rule with
   reported residual (max `1.93e-12`, Horner `n=7`), restricted to `Ω<=500`.
   Finite expectations on LL-infeasible encodings (condaux 8.09/9.18,
   outputbits `n-1`, Horner 188.0625 for `n=5` vs restart 200) are explicitly
   not scaling proofs. Tiny generic scalar model only, no full elliptic
   circuits, no general impossibility/O(n^(1/3))/ECDLP claim. Stopping is
   scoped to tested representations and supported.

## Corrections needed (none changes the verdict)

- **RESEARCH_LOG.md Sec. 199 factual error:** says “shares M(k)=n^(t-1) up to
  125 observed while Pr stays exactly 1/n.” For tested shares, max `M(k)=49`
  (`n=7,t=3`); 125 is partials `n=5,t=4` (`Pr=1/625`). Fix to “shares M(k) up
  to 49, Pr=1/n; partials M(k) up to 125, Pr=1/n^t.”
- **Option Verdict item 4 / log multiplicity range:** “Multiplicity 27–125
  coexists with probability far below 1/n” mixes condaux gate-only minimum 27
  (`M_nopin`) with partials pinned maximum 125. Full condaux `M(k)=36..48`
  (`M_nopin=27..64`); partials full `M(k)=3..125`; shares `Pr=1/n` is not “far
  below.” State the family ranges explicitly.
- **Option Verdict item 3 / scope wording:** “Every multi-event local encoding
  is excluded” is too broad read literally (local-only condaux, P1, and random
  controls are multi-event and LL-feasible). Say “every tested multi-event
  **inversion** encoding (with target pin).”
- **Option Sec. 0 item 4:** “shares+partials Pr=1/n^t” is ambiguous; plain
  shares has `Pr=1/n`; only `partials` (shares with explicit tokens) has
  `1/n^t`. Also Horner `Pr=1/|Ω|` holds for tested targets with `M(k)=1`, and
  condaux `<1/n` for tested `c(k)>=1`; keep “tested targets” qualifier attached
  to both.
- **Option Sec. 6 “exact rational arithmetic only for single-event cases”:**
  inaccurate. Exact `Fraction` arithmetic is used for `p_i` and edge
  certificates; single-event/empty-graph values use the exact closed-form
  `y=p/(1-p)` but are evaluated in float64, and `residual_criterion=0.0` is
  hard-coded. Relabel as “exact closed-form, float-evaluated.”
- **Option Sec. 3.5 table “numeric residual”:** the listed values
  (`1.37e-14,3.31e-14,3.72e-14,3.63e-14`) are **fixed-point** residuals, not
  criterion residuals (criterion residuals are `7.772e-15,1.754e-14,1.835e-14,1.761e-14`).
  Relabel column; both are below tolerance.
- **Option Sec. 7 “Max exact-MT matrix size 448 states”:** 448 is the state
  space (`Ω`) for condaux `n=7`; the largest solved bad-state matrix dimension
  is `400` (`n_bad=400`). Rephrase “max state space 448, max matrix dimension
  400.”
- **Option Sec. 1.2 label / Sec. 4 “no use of k”:** output label is
  `ACTUAL-MT(lowest-index rule)` with `linear_residual`, not literally
  “ACTUAL-MT (numeric linear solve).” And while oracle draws/resampling
  distributions are independent of `k`, the toy bad-event predicates compare
  against `k` as a stand-in for a public `[z]G ?= Q` check; note this scalar
  abstraction explicitly alongside “no full elliptic circuits.”
- **Minor wording:** Option Sec. 1.2’s all-bad equality check alone is weaker
  than mutual independence, though the stated linear-residual bijection does
  prove independence of all partials events. Option Sec. 3.3 “explicit tokens
  increase M(k)” is relative to direct; for fixed `n,t`, partials has the same
  `M(k)=n^(t-1)` as shares, while its extra tokens dilute `Pr` by `n^(t-1)`.
  Log Sec. 199 P1 phrase “resampling .176/.352 draws below LL bounds
  .2218/.5849” should separately pair resamplings `.176 <= .2218/.5849` and
  draws `.352 <= .4436/1.1698`.
