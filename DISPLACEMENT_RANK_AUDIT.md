# Independent audit: `DISPLACEMENT_RANK_OPTION.md`

**Bottom line.** The negative verdict for the tested operator families stands: the reported measurements reproduce, and none of the defects found below reverses the conclusion that no low-rank Sylvester displacement was found for `A(Q)` in these families, nor creates an `O(n^(1/3))` route. However, the report is stronger than its evidence in several places: the proof of `det A(Q) != 0` has a logical gap, the "stopping rule" symbolic-minor condition is not actually met for the structured elliptic matrix, one core operator template is misdefined by a key typo, and several coverage statements overstate what was tested. These should be corrected or downgraded to empirical claims.

## Reproduced / verified

- **Full rerun:** `python displacement_rank_toy.py` completed in **9.96 s** (output file: 11.39 s) and was identical to `displacement_rank_output.txt` except for the timing line. Well under 60 s.
- **Fixtures:** all six `p` and `n` prime, curves nonsingular (`4a^3+27b^2 != 0 mod p`), `nG = O`; for these sizes Hasse's bound plus `n` prime and `2n > p+1+2 sqrt(p)` forces `#E(F_p) = n` (so the groups really have prime order `n`, not merely an `n`-torsion point).
- **Exact algebra:**
  - `H=[M]G`, `J=[M]H=[M^2]G`, `P_ij = Q - [i]H - [j]J`, `A_ij = u(Q-T_ij)`, `T_ij = [i+Mj]H = [M(i+Mj)]G`.
  - `u = F_I(x)` has pole divisor `2M[O]`; the `M^2` translates `u(Q-T_ij)` have distinct poles and are linearly independent over `F_p` when the `T_ij` are distinct (true here since `n > M^3`).
  - Rank-zero classification: the coefficient comparison proving `LA=AR` identically iff `L=R=cI` is correct (constant `L,R`, distinct translates).
  - `A_ij(Q)=0` iff `x(Q-T_ij)=x([a]G)` for some `a`, i.e. `q0 = M(i+Mj) +/- a (mod n)`. Correct as a cyclic interval statement.
  - Diagonal formula `(LA-AR)_ij = (alpha_i-beta_j)A_ij` and the consecutive-interval quotient identity (6) are correct. Code verifies the latter using root offset `s=2`, `a=j+2..j+M+1`, consistently.
  - Flattening: row step changes `k=i+Mj` by `1`, column step by `M`; set of `k` is consecutive `[M+1, M^2+M]`. (Wording caveat below.)
- **Measurements:**
  - Core: `117` core ops + `53` target ops = `170` per case, 22 cases = **3740**; output shows **3736 rank M, 4 rank M-1**, exactly the four named drops. Independently recomputed the drop rows: T101 `target:tsdiag 1-ix` (r=3, rankL=rankR=3), T211 `target:tdiag 1-x` / `1-ix` (r=4, rankL=rankR=5), T4001 `rwt xy,ix|xy,iy t+` (r=3, rankL=rankR=4).
  - 938-operator scan: reproduced `625 (5^4 two-term) + 288 (2 shifts x 12 x 12 single-term) + 25 (mixed) = 938` operators; all names unique; 4 rows x 2 anchorings x 938 = **7504** evaluations, all rank M. Valid.
  - GEN7 linear growth: all `M=4..32` (29 values), all seven operators give rank `M`; `max |min_rank-M| = 0`. The script does not fit a slope, but min-rank = M identically gives slope 1.0.
  - Quotient matrix `H` (M=8,12,16): `quotient_ok=True`, rank and all five reported displacement ranks full M. Blocks `B1,B2`: rank/displacement `2M` (16,24,32). Two-component `X,Y,K`: rank and core minimum M. Random controls: rank/core minimum M. Symbolic determinants for M=2,3: all `True`. All match the output file.
- **Cost caveats:** the report correctly flags grid `Theta(M^2)` (for explicit `A`), naive entries `Theta(M^3)` / multipoint `tilde O(M^2)`, full-rank generators `Theta(rM)=Theta(M^2)`, and explicitly disclaims any `O(n^(1/3))` or sub-rho ECDLP algorithm. At `L=M^3=n`, `M^2=n^(2/3)`. No overclaim of an algorithm found. (The BDFLS `tilde O(M^(3/2))` remark is an external reference and was not independently checked.)

## Errors and corrections

1. **Proof gap in §1.2 (`det A(Q) != 0`).** The fixed-`j` pole argument shows only that no **constant** (`F_p`) linear combination of the entries of a fixed column vanishes identically (equivalently, no constant row relation). That does not imply `det A(Q) != 0` over `F_p(E)`: the rational-function coefficients in a dependence may depend on `Q`. Counterexample: `[[1,x],[x,x^2]]` has rows independent over constants but determinant identically zero. The conclusion `rank A(Q)=M` is true at every tested target (rankA=M in all 22 output rows), but it should be proved properly (or stated as verified at the sampled targets) rather than inferred from the current pole argument. The translate-independence lemma itself is valid.

2. **Operator-definition bug (`core_ops`, line 427).** The weight dictionary keys are `"ix"`, `"iy"`, not `"1/x"`. In `combos`, `("1/x","y","1/x","y")` makes both shifted terms multiply by `0`, so `rwt 1/x,y|1/x,y t+` and `... c` collapse to `L=D(y_row)`, `R=D(y_col)`, i.e. duplicates of `diag y-y`, not rational-weight templates. Thus 2 of the 3740 core evaluations are trivial duplicate operators and the intended `1/x` template is untested in core. It does not change the full-rank counts or conclusion; fix to `"ix"`/add an alias. The 938-scan and other rational templates use valid keys.

3. **Overstated coverage in §2.1.**
   - Diagonal/shifted-diagonal rows claim weights over `{1,x,y,x^2,y^2,xy,x^-1,y^-1,x/y,y/x,(x-y)^-1,(x+y)^-1}` (12 weights), but `core_ops` tests pure `diag`/`sdiag` only for `{1,x,y,ix,iy}` (5 weights). The full `12x12` coverage exists only for single-term **shifted** pairs inside the 938-scan; rational diagonal weights appear only in a few representative two-term templates.
   - Ordinary shifts are described as "`S_+,S_-,S_c,S_c^-1`, all sign combinations", but only 5 pairs are tested: `(Sp,Sp),(Sp,Sm),(Sm,Sm),(Sc,Sc),(Sc,Sc^T)`; e.g. `(Sm,Sp)` and `(Sc^T,Sc)` are absent.
   - Target-anchored operators are a reduced 53-operator suite (`tdiag`, `tsdiag` with truncated `S_+` only; `tcyc` only with matching row/column weight), not the same template set as core.
   - Blocks are tested only against 5 block-cyclic/component shifts (`bops`), not the full core suite; §2.5 is accurate, §2.1's table is looser.
   - Rational weights `1/(x+/-y)` silently become 0 if the denominator vanishes (`wdict`); no such zero denominators occur in the 22 core H/J weight arrays or the four scan weight arrays, so no reported result is affected, but it is a robustness trap.

4. **§2.3 drop explanations are partly inaccurate / incomplete.**
   - T101 M=4 `target:tsdiag 1-ix`: `rank L = rank R = 3` does **not** force `rank(LA-AR)=3`. Exhaustive check over all 35 valid targets for T101 M=4 gives a drop only at `q0=89` (1/35); the same operator is full rank on the other 34 valid targets. It is a target-specific coincidence enabled by the singular truncated shifts, not a structural "boundary truncation" drop.
   - T211 M=5: explanation verifies exactly (for `q0=209`, `x(Q-[4]J)=1`, so `R` has a 1 on the diagonal and `A(I-R)` has a zero column; same for `1/ix`). An exhaustive sweep gives 6/70 valid targets with such a drop for both `tdiag 1-x` and `tdiag 1-ix` (targets where some column weight equals 1), so this is a small-target weight coincidence, not a unique target.
   - T4001 M=4: the "30 other valid targets, 0/30 drops" statement is **not in the script or output**. It independently reproduces 0/30 with a fresh valid-target sample, and an exhaustive sweep of all 3836 valid targets gives only 2 drops (`q0=1075, 2253`, at most 1 extra), which supports "isolated coincidence". Still, the claim should be backed by code/output or removed.
   - All rank measurements are at one selected target per case; the drops show pointwise rank is target-dependent. Call them "target-specific accidental drops", not structural.

5. **Hankel comparison error (§1.1).** For `J=H`, `A_ij=u(Q-[i+j]H)` is Hankel, but its classical Sylvester displacement rank with truncated `(S_+,S_-)` or cyclic `(S_c,S_c^T)` is generically **2**, not "rank-<=1" (checked M=3,4,5 over a large prime: rank 2 for both). Change to <=2 (or state the specific shift convention giving 1). The main stride-mismatch point is unchanged.

6. **Exact interval length and flattening wording (§1.3).** With `k in [M+1, M^2+M]` and `1<=a<=M`, the union `{Mk +/- a}` is exactly the interval `[M^2, M^3+M^2+M] mod n`, of cardinality **`M^3+M+1`**, not exactly `M^3` (still `Theta(M^3)` / `~M^3`). Modulo `n` this is a cyclic interval and can wrap (e.g. T1009 M=10, GEN77 M=22; cardinality `< n` in all core cases). Also, "row-major flattening is a single consecutive block" is loose: `A[i][j]=T_{i+Mj}`; row-major order visits `k` with stride `M`, while the natural consecutive `k` order is column-major (`i` inner), with row stride 1 and column stride `M`. The set is a permuted consecutive block; the obstruction argument stands.

7. **Generic-vs-universal / stopping-rule overclaim.** The SymPy checks are for independent matrix entries with fixed numeric weights at `M=2,3`. They show the determinant polynomial is not identically zero on all matrices; they do **not** give a symbolic minor of the actual elliptic `A(Q)` over `F_p(E)`, and so do not prove a lower bound for structured `A(Q)` or rule out special curves/targets. The report admits this in §4, but §0 still says the families "pass the Direction 5 stopping rule"; the stopping rule asks for a symbolic minor argument, which is strictly not met for the actual matrix. This is empirical evidence, not a universal theorem; the rank-(M-1) drops themselves show pointwise universality is false for some operators/targets. Likewise §0's "no fast matrix-vector, determinant, resultant or entrywise zero-detection operation in `tilde O(M)` is available" is stronger than the evidence: it holds for the tested Sylvester families, while non-Sylvester/two-sided/nonlinear representations are admitted open in §4. Prefer "none follows from / was found in the tested families."

## Summary

| Area | Status |
|---|---|
| Math identities (grid, pole order, translate independence, rank-zero classification, diagonal, quotient, zero interval) | Correct, except proof gap for `det A(Q)!=0`, Hankel rank <=2 (not <=1), and exact interval length `M^3+M+1` |
| Core 3740 / 3736 full / 4 drops | Reproduced; 2 core evaluations are duplicate broken `"1/x"` ops; drop explanations need correction (all target-specific) |
| 938-operator scan (7504 evals) | Reproduced, operator count/definitions valid |
| GEN7 M=4..32, quotient, blocks, controls, symbolic | Reproduced; symbolic is generic independent-entry only, not actual `A(Q)` |
| Cost caveats / no `O(n^(1/3))` claim | Correctly stated |
| Verdict | Negative for tested families stands empirically; remove/downgrade universal and symbolic-support overclaims |
