# Adversarial audit: `MULTI_FEATURE_COLLISION_OPTION.md`

**Audit date:** 15 Dec 2026. **Scope:** read-only audit of `MULTI_FEATURE_COLLISION_OPTION.md`, `multi_feature_collision.py`, `multi_feature_collision_output.txt`; only this audit file was created in the workspace. Existing files were hashed before/after and are unchanged.

## Bottom line

**PASS with minor, non-fatal corrections.** The core math, cost accounting, toy statistics, and stopping verdict are sound. Union bounds, the \(t^2\) (not \(tD\)) collision scaling, shared-evaluation accounting, \(S+n/S\) balancing, saturated ceiling, LA costs, 1440 decoder runs/0 errors, and the \(1.4\text{--}2.8\sqrt n\) cost range all check out. No fatal arithmetic, statistical, or overclaim defect was found, and the note explicitly makes no \(O(n^{1/3})\) or ECDLP claim.

Corrections are documentary/numeric plus one constant-factor statistical clarification; none reverses the negative/accounting verdict.

## Rerun and independent verification

- Copied the script to a temp directory (so the committed output was not overwritten) and reran: exit 0, **0.967 s wall / 0.88 s internal**, 214 lines. Diff against committed output: **only the `Runtime:` line** (committed 1.33 s vs rerun 0.88 s). Deterministic and reproducible; stated 1.13--1.33 s range is slightly high for this machine, harmless.
- Independent implementation (not importing the target script) confirmed:
  - scalar identity (4) exact on **all 32 rows** (max \(|\)LHS\(-\)RHS\(|=0\)), and all scalar bounds;
  - field-shift identity and bound on **all 24 rows** (max \(C/\text{bound}=0.040739\));
  - all distinct-feature pair and union bounds (6 rows + control);
  - group identities \(R_c=R_0-[c]G\) and \(R_c=R_0-[\delta]G\) (\(\delta=c\) or \(c-p\)) for **all \(k=1,\dots,106\)** and \(c\in\{0,1,7,16\}\) on T101.
- Parsed output: 32 scalar rows, 24 field rows, 18 decoder configurations \(\times 80 =\) **1440 target runs, errors 0**; decoder `cost_obs/sqrt(n)` min/max **1.4197 / 2.7774**.

## Verified

1. **Unions and bounds (exact).**
   - \(D_{ab}=\#\{(k,l):z_a(k)=z_b(l)\}\), \(C_{\rm union}=\sum_r N_r(N_r-1)=\sum_{a,b}D_{ab}-\sum_a|\Omega_a|\).
   - Scalar shifts: \(C_{\rm union}\le 2DQ(n-1)t^2\), exact; \(h=0\) excluded for \(a\ne b\) when shifts are distinct mod \(n\). Observed max ratio \(0.12736\); 32/32 pass.
   - Field shifts: wrap difference in \(\{-1,0,1\}\) gives \(\le 3Q\) branch constants per lag; \(D_{ab}\le 6DQ(n-1)+n\), hence \(C_{\rm union}\le 6DQ(n-1)t^2+nt^2=O(DQnt^2)\); 24/24 pass (max bound ratio \(0.0407\)).
   - Distinct features: \(D_{ij}\le (D_i+D_j)Qn+n\) (diagonal tighter \(N+2D_iQ(n-1)\)), and \(C_{\rm union}\le 2Qnt\sum_iD_i+nt^2=O(Qnt\sum_iD_i+nt^2)\); all asserted rows pass.
   - Random scale \(t^2N(N-1)/n\sim t^2n\); observed scalar \(C/\text{randref}=0.84\text{--}1.22\) (primary); raw \(C/n^{4/3}\) reaches \(13.59\) on T101 \(y,t=8\) and \(21.91\) on E17\_11.
2. **Pole degree / zero capacity.** Cross-layer branch \(f_j(P+[h]G)-f_i(P)-c\) has pole degree \(\le D_i+D_j\le 2D\) (not \(tD\)) and \(\le D_i+D_j\) zeros when nonzero (translate/constant-shift identities excluded in text); summing over \(t^2\) layer pairs produces \(t^2\) ceiling, not a free \(tD\) capacity.
3. **Shared evaluation.** One evaluation of \(f\), one \([F]G\) scalar multiplication, and \(O(t)\) group additions/comparisons give all shifted residuals; public shift points can be precomputed in \(O(t+\log n)\) group ops (note's \(t\log n\) is a valid loose bound). This sharing is real, and table keys \(S=Bt_T\) / query checks \(t_Q\) remain the \(t\)-bearing terms.
4. **Decoder accounting.**
   - \(p_{\rm hit}\sim BD_S/n^2\) (exact hit uses bucket overlap), \(T_{\rm trials}\sim n^2/(BD_S)=n^2t_T/(SD_S)\) capped at 1.
   - Preprocessing \(O\sim(D+B+S)\), memory \(O(S+t)\), online \(O\sim(D+T_{\rm trials}(t_Q+\log n))\); batch multipoint evaluation removes \(T_{\rm trials}D\) but not \(t_Q\) or \(S\).
   - Random scale \(D_S\sim nt_Tt_Q\): \(p_{\rm hit}\sim St_Q/n\), query work \(n/S\), total \(S+n/S\ge 2\sqrt n\) by AM-GM, equality at \(S=\sqrt n\), independent of \(t_T,t_Q\); full-table, shared-table, split \(h\cdot(t/h)\), and saturated branches check out.
   - Saturated ceiling using proved \(D_{ab}\le O(DQn)\): total \(\ge S+\max(t_Q,\,n/(CDQS))\), optimum \(\Theta(\sqrt{n/(DQ)})\), independent of \(t\); reaching \(n^{1/3+o(1)}\) requires \(D=\Omega(n^{1/3})\) plus constant-fraction saturation (single-map open problem); see eval caveat below.
   - Multi-target: random scale \(2\sqrt{Kn}\) (optimized \(S=\sqrt{Kn}\)); optimistic \(2\sqrt{Kn/(DQ)}\); at \(K=D=n^{1/3}\) optimistic total is \(n^{1/2}\), not \(n^{1/3}\). Algebra verified.
   - LA: direct known-scalar decoder has LA \(=0\); relation variant costs \(\tilde O(B^2)\) (standard sparse-LA accounting), giving \(n^{2/3}\) at \(B=n^{1/3}\) and \(n^{4/3}\) at \(B=n^{2/3}\). Sumset/storage-query tradeoff is correctly scoped as generic-encoding/model-level, not an unconditional lower bound.
5. **Toy statistics.** Scalar rows: max \(C/\text{bound}=0.1274\), \(C/(nt^2)=0.73\text{--}1.19\) overall (\(0.81\text{--}1.19\) primary), raw \(>1\) on \(19/32\) rows (including T101 \(y,t=2\) at \(1.00004\), printed `1.000`). Field: \(C/(nt^2)=0.813\text{--}1.182\), max ratio \(0.0407\). Multi-feature primary: \(C/(t^2n)=0.969\text{--}1.069\). Note tables match output.
6. **Stopping / overclaim.** No \(O(n^{1/3})\), cube-root, or ECDLP claim is made; open/model-level caveats are explicitly stated. The negative/refutation verdict for "cheap evaluation + shifts = free \(tD\)" is supported in the stated accounting/generic model. "Average/online \(n^{1/3}\)" in the multi-target paragraph is explicitly conditioned on total \(n^{2/3}\).

## Errors / corrections (non-fatal)

| # | Location | Finding | Correction / impact |
|---|---|---|---|
| 1 | Note lines 117--118, 360--361; script line 239 | Note says identity (4) "was asserted row-by-row in the script" / union histogram "asserted against the difference-correlation identity (4)". **Script never computes \(M_\delta\) or the RHS of (4)**; line 239 is only a comment, followed by `if t == 1: assert C == C0` and an independent Counter check of the histogram. | Math is correct (independently verified exact on all 32 rows), but the verification claim is false. Add the \(M_\delta\) assertion to the script or change the note to "independently verified". |
| 2 | Note lines 17--19 vs 166--170 | Verdict says raw energy measured "up to \(6.4\times n^{4/3}\) on primary curves"; actual primary max is **\(13.59\times\)** on T101 \(y,t=8\) (T211 \(10.42\times\); T1009 \(6.33\text{--}6.41\times\)). Also "at \(t\sim n^{1/6}\) ... measured up to \(6.4\times\)" conflates scaling threshold with \(t=8\) runs. | 6.4x is T1009 only. At \(t\approx n^{1/6}\), \(C/(nt^2)\approx1\) gives \(C/n^{4/3}\approx1\); at \(t=8\), \(8/n^{1/6}\) is \(2.5\text{--}5.4\) on these fixtures, adding a \((t/n^{1/6})^2\) factor. Raw \(>1\) already occurs at \(t=4\) on primary curves (e.g. T1009 1.56) and \(t=2\) on E17\_11 (1.39). Layer-replication trap stands; fix the multiplier/threshold wording. |
| 3 | Output lines 204--205; note lines 495--496 | Output summary says isolated \(p\sim0.01\) cases have "ratios 1.005--1.09 random ref"; T101 \(y,t=2\) scalar ratio is **1.2209** (note body line 381 correctly says 1.221; 1.09 is the 4-feature 1.0918). Note line 495 says multi-feature normalized union "0.97--1.12"; actual six primary rows are **0.969--1.069** (random-ref 0.971--1.092). | Correct ranges: output T101 scalar anomaly is \(1.221\times\); multi-feature normalized is \(0.97\text{--}1.07\) (or random-ref \(0.97\text{--}1.09\)). Qualitative random-scale conclusion unchanged. |
| 4 | Note lines 231--252, 427--448; output decoder table | "Every pair has \(D_{ab}\sim n\)" and exact "total \(2\sqrt n\)" ignore the diagonal \(D_{aa}=N+C_a\approx2n\) (since \(C_a\sim n\)). For actual residuals \(D_S\approx n(t_Tt_Q+r)\) with \(r=\lvert A_T\cap A_Q\rvert\), so \(p_{\rm hit}\approx cSt_Q/n\), \(c\in[1,2]\); optimum is \(2\sqrt{n/c}\), not exactly \(2\sqrt n\) when \(c>1\). Attributing the whole \(1.42\text{--}2.78\sqrt n\) spread to "noise" is incomplete. | At \(t=1\), \(c\approx1+C_0/N\approx2\), so optimum is \(\approx\sqrt{2n}=1.414\sqrt n\), matching t=1 observed \(1.42\text{--}1.59\sqrt n\). As \(t\) grows, \(c\approx1+1/t\to1\), so shared-table cost rises systematically toward \(2\sqrt n\) (T1009 shared \(48.3\to57.9\to66.8\) matches this). T1009 full \(t=16\) (\(80.9\)) is additionally single-table variance with \(B=2\). The claim "cost \(\Theta(\sqrt n)\) independent of \(t\), no \(t\)-dependent reduction" still holds; replace exact "2sqrt(n)" with theta/constant-factor caveat. |
| 5 | Note lines 260--285 | Saturated balance (9) writes \(\mathrm{Total}_1=\Theta(\sqrt{n/(DQ)})\) after dropping the evaluation term, and says cube root "needs \(D=\Omega(n^{1/3})\)". Keeping the already-stated eval \(D\): \(\mathrm{Total}_1\ge D+\Theta(\sqrt{n/(DQ)})\), minimized at \(D=\Theta(n^{1/3})\), giving \(\Theta(n^{1/3})\); for \(D\gg n^{1/3}\) the eval term dominates and (9) is only a lower bound, not the actual total. | Refine to: necessary \(D=\Omega(n^{1/3})\), and the optimistic cube-root regime is \(D=n^{1/3+o(1)}\) (the note already mentions the Codex gate \(D\le n^{1/3}\) at line 225). This strengthens the refutation; it does not change the negative conclusion. |
| 6 | Note lines 6, 434; script lines 70--78, 536--545 | Minor imprecision: (a) runtime stated 1.13--1.33 s vs rerun 0.88 s internal/0.97 s wall; (b) full-table row says \(B=\mathrm{round}(\sqrt n/t)\), but script uses two-stage `sroot=round(sqrt(n))`, then banker's `round(sroot/t)`: T101 \(t=4\) uses \(B=2\) (8 keys), not \(\mathrm{round}(10.34/4)=3\); (c) op-count table is a unit-cost formula proxy, not measured counts (identities themselves verified); (d) `Curve.add` lacks a \(y=0\) doubling guard, harmless because all fixtures have odd prime order and no affine 2-torsion. | Documentation/code hygiene only; no numerical result affected. |

## Statistical notes

- Original control p-values use \(B=99\) (scalar/feature) and \(B=49\) (field), resolution \(0.01/0.02\); one-sided permutation p-values are computed correctly, with only one nominal \(p\le0.05\) per family: scalar T101 \(y,t=2\) (\(p=0.010\)), field T101 \(y,t=2\) (\(p=0.040\)), feature T101 4-feature (\(p=0.010\)).
- Fresh independent permutations (\(B=3000\text{--}4000\)) refine these: T101 \(y,t=2\) scalar \(p\approx0.003\text{--}0.006\) (stronger than 0.010), field \(p\approx0.011\text{--}0.012\), 4-feature \(p\approx0.012\); all remain isolated (scalar T101 \(y,t=4,8\): \(p\approx0.40,0.30\); field: \(p\approx0.24,0.27\)) and are not replicated on T211/T1009. So "non-replicated/multiple-testing noise" is a reasonable reading, but the T101 \(y,t=2\) scalar excess is mildly stronger than the coarse \(B=99\) p-value suggests; it is not evidence of a mechanism.
- Decoder simulation uses one public table per configuration and 80 targets; table-level variance dominates (e.g., T1009 full \(t=16\) cost 80.9 vs 63.7 theory). No confidence intervals are reported, but the caveat for \(B=2\) is noted and the no-\(t\)-reduction conclusion is robust to the variance. The systematic \(t=1\) bucket-collision factor above is the more substantive statistical correction.

## Summary

| Check | Result |
|---|---|
| Scalar union bound \(C_{\rm union}\le2DQ(n-1)t^2\) | PASS (32/32, independent check) |
| Field wrap bound \(O(DQnt^2)\) | PASS (24/24, independent check) |
| Distinct-feature pair/union bounds \(O((D_i+D_j)Qn+n)\) | PASS (independent check) |
| Cross-layer pole degree \(D_i+D_j\), not \(tD\) | PASS |
| Shared evaluation one eval + \(O(t)\) adds; key/query still \(t\) | PASS (identities all points; precompute bound loose but valid) |
| Decoder \(S+n/S\ge2\sqrt n\), \(S=\sqrt n\), independent of \(t\) | PASS; constant \(c\in[1,2]\) correction (exact reference \(2\sqrt{n/c}\)) |
| Saturated ceiling \(\sqrt{n/(DQ)}\), \(D=\Omega(n^{1/3})\) | PASS; with eval term optimum at \(D=\Theta(n^{1/3})\) |
| LA=0 direct; \(\tilde O(B^2)\) relation variant | PASS in stated sparse-LA model |
| Toy stats (32 scalar, 24 field, 6 multi + control) | PASS; matches note tables |
| Decoder 1440 runs, 0 errors, cost \(1.42\text{--}2.78\sqrt n\) | PASS; bucket-factor/noise explanation corrected |
| Rerun determinism/runtime | PASS; identical except runtime line, 0.97 s wall |
| No \(O(n^{1/3})\)/ECDLP overclaim; stopping verdict | PASS; negative/accounting result valid with listed corrections |

**Final verdict:** Accept and keep as a negative/accounting note, subject to six small corrections above (especially the missing identity-(4) assertion, the primary raw-energy multiplier, the two ratio-range typos, the diagonal \(D_{aa}\approx2n\) constant factor, and the saturation/eval wording). No fatal math, statistical, or overclaim issue; no \(O(n^{1/3})\) claim is present or warranted.
