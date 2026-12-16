# Independent adversarial audit — cubic-phase basis-independent obstruction

**Audited files:** `CUBIC_PHASE_BASIS_OPTION.md`, `cubic_phase_basis_toy.py`,
`cubic_phase_basis_output.txt`, plus `RESEARCH_LOG.md` Sec. 168 and
`QUADRATIC_PHASE_OPTION.md` / `QUADRATIC_PHASE_AUDIT.md` for scope.
**Method:** source inspection; temporary-copy re-execution (exit 0); independent
reimplementation of ranks, RREF subspace enumeration, and tests in temp files
(no workspace files other than this audit were created/modified).
**Verdict:** The core theorem \(r_*=N-\max\dim U\), the contraction-rank bound,
the exact finite values \(r_*(e_3)=1<2\) and \(r_*=w\) for the tested truncated
and full-rectangle AND components, and the negative/stopped verdict for the
standard truncated-multiplier phase **stand**. Two proof/wording corrections
are needed in Sec. 3.5 (general "sub-sum" restriction implication and the
claim that adding cubic terms cannot create isotropic subspaces), plus scope
and numerical wording qualifications below. None changes the verified values
or the standard-circuit verdict when repaired. No \(O(n^{1/3})\) or ECDLP claim
is made or supported.

## 1. Reproduction and numerical checks

- Temp copy under Python 3.13.14 exited 0. Independent run: internal
  `total runtime: 8.527 s`, external wall `8.892 s`. Saved output records
  `total runtime: 8.722 s` (108 lines). Apart from per-step timing lines and
  the final runtime line, the 108 rerun lines are character-for-character
  identical to `cubic_phase_basis_output.txt`.
- **Runtime mismatch (minor, needs correction):** the option doc header says
  "Observed runtime: 9.486 s", and Sec. 7 states that the saved output records
  "`total runtime: 9.486 s`". The saved output actually records **8.722 s**
  (line 108), and the temp rerun gave 8.527 s internal / 8.892 s wall.
  `RESEARCH_LOG.md` Sec. 168 repeats `~9.486s`; update the doc/claim to the
  saved output value or regenerate the output. Same order of magnitude; no
  result changes.
- Independent rank code (fresh elimination and Gray-code update, not importing
  the toy) reproduced **every** rank distribution exactly:
  - truncated \(w=1,2,3,4\) (\(N=3,7,12,18\)):
    `2:7`; `2:13,4:82,6:32`; `2:33,4:278,6:1736,8:1024,10:1024`;
    `2:81,4:1574,6:11080,8:69184,10:49152,12:65536,14:65536`.
  - full rectangle \(w=1,2,3\) (\(N=3,8,15\)):
    `2:7`; `2:9,4:102,6:144`; `2:49,4:294,6:7336,10:25088`.
  - Counts sum to \(2^N-1\) at every size; all ranks are even.
  - Thresholds at \(t=w-1\): \(\ell_{w-1}=0,13,311,12735\) versus
    \(2^{N_w-w+1}-1=7,63,1023,32767\) (truncated), and \(0,9,343\) versus
    \(7,127,8191\) (full rectangle); all strictly below threshold, yielding
    rank LB \(=w\).
- Independent standard-convention RREF enumeration (opposite pivot orientation
  to the toy's reversed-pivot convention) reproduced:
  - \(e_3\) on \(N=4\): isotropic counts by dimension `[1,15,35,7,0]`, max
    isotropic dimension 3, \(r_*=1\); basis `[1,2,12]` (exponent 1,2, and
    \(2+4\)).
  - Controls: `zero5` max dim 5, \(r_*=0\); `decomp5` max dim 4, \(r_*=1\);
    `two_decomp6` max dim 4, \(r_*=2\); `trunc1` max dim 2, \(r_*=1\);
    `decomp7` max dim 6, \(r_*=1\).
  - `trunc2_and` \(N=7\): total subspaces `29212` with dimension counts
    `[1,127,2667,11811,11811,2667,127,1]`; isotropic counts
    `[1,127,2667,6051,1011,13,0,0]`; max isotropic dimension 5, \(r_*=2\),
    13 maximal isotropic subspaces. Over all nonzero vectors in all 13
    maximal isotropic subspaces, max \(\operatorname{rank}B_a=4=2t\), directly
    checking the theorem's inequality.
  - Random controls 9/9 matched `RESEARCH_LOG`/option tables (`rand5_*`
    \(r_*=1\), `rand6_*` \(r_*=2\), `rand7_0` \(r_*=3\) LB 2, `rand7_1/2`
    \(r_*=2\) LB 2); cover values `1,2,2,3,2,2,3,4,4` matched.
- Finite-difference/determinant identities, alternation, symmetry, and the
  strict gap are independently confirmed. The toy executes 192 random
  derivative evaluations (8 forms each on \(N=3,4,5,6\), 6 samples each) with
  4 assertions per iteration = 768 asserted checks; the output's wording
  "linear in each argument" reflects that the script only tests the first
  argument explicitly (the theorem gives all three).

## 2. Mathematical verification

- **Third derivative / cubic form.** For a cubic monomial
  \(x_ix_jx_k\), \(\Delta_a\Delta_b\Delta_c(x_ix_jx_k)\) is indeed the
  \(3\times3\) determinant mod 2; lower-degree terms are killed; hence
  \(T_f\) is trilinear and alternating over \(\mathbb F_2\)
  (\(T(a,a,c)=T(a,b,b)=0\), symmetry under argument swaps included), and
  \(T_f\in\Lambda^3V^*\). In any basis the cubic ANF coefficient of
  \(y_iy_jy_k\) equals \(T_f(u_i,u_j,u_k)\), so
  \(f|_U\) has degree \(\le2\) iff \(T_f|_{U^3}=0\). Correct.
- **Theorem 1.** Translation does not change third derivatives, so an affine
  slice \(x_0+U\) has zero cubic component iff \(U\) is totally isotropic.
  Basis extension in either direction gives a bijection between codimension-\(k\)
  isotropic subspaces and conditioning on \(k\) coordinates after an invertible
  linear change. \(T_{f\circ A}(u,v,w)=T_f(Au,Av,Aw)\) gives basis
  independence of \(r_*\). Correct.
- **\(r_*\le r\).** A coordinate vertex cover \(S\) yields the isotropic
  coordinate subspace \(U_S\) of codimension \(|S|\), so
  \(r_*\le r\). Correct in every fixed basis.
- **Alternating vs symmetric contraction.** For each \(a\),
  \(B_a(b,c)=T_f(a,b,c)\) is alternating:
  \(B_a(b,b)=0\), and symmetric over \(\mathbb F_2\). The doc does **not**
  confuse it with a general symmetric form; its statements that alternating
  rank is even, that \(V/\operatorname{rad}B_a\) is symplectic of dimension
  \(\operatorname{rank}B_a\), and that any \(B_a\)-isotropic subspace \(U\)
  satisfies \(\dim U\le N-\operatorname{rank}(B_a)/2\) are correct.
- **No false radical claim.** The correction in Sec. 2.1 is right:
  \(T|_U=0\) and \(a\in U\) give \(U\subseteq U^{\perp_{B_a}}\), **not**
  \(U\subseteq\operatorname{rad}B_a\). The \(N=3\) example is correct
  (\(U=\mathrm{span}\{e_1,e_2\}\), \(\operatorname{rad}B_{e_1}=\mathrm{span}\{e_1\}\),
  rank 2). Consequently \(\dim U\le N-\operatorname{rank}(B_a)/2\), so for
  \(\operatorname{codim}U=t\), every nonzero \(a\in U\) has
  \(\operatorname{rank}B_a\le2t\). Counting gives
  \(2^{N-t}-1\le\ell_t\); if \(\ell_t<2^{N-t}-1\), no isotropic subspace of
  codimension \(\le t\) exists (downward closure is correctly proved), so
  \(r_*\ge t+1\). The bound is basis-invariant and necessary but not
  sufficient; `rand7_0` (\(r_*=3\), LB 2) demonstrates strictness. Correct.

## 3. Corrections needed

1. **Sec. 3.5 general restriction/sub-sum step is invalid as stated.** If
   \(T_{\rm AND}=T_{\rm full}|_{W^3}\) contains additional cubic terms inside
   \(W\), then \(T_{\rm AND}|_{U^3}=0\) does **not** imply the sub-sum
   \(T_{f_w}|_{U^3}=0\): cancellation on a subspace is possible. Example:
   \(T_{f_w}=e_1^*\wedge e_2^*\wedge e_3^*\),
   \(T_{\rm AND}=T_{f_w}+e_1^*\wedge e_2^*\wedge e_4^*\), and
   \(U=\mathrm{span}\{e_1,e_2,e_3+e_4\}\): \(T_{\rm AND}|_U=0\) but
   \(T_{f_w}|_U\ne0\). The sentence "Adding cubic terms cannot create new
   isotropic subspaces, only destroy them" is also false (the same example
   creates a new isotropic hyperplane for \(T_{\rm AND}\) that is not isotropic
   for \(T_{f_w}\), while destroying others).
   **Repair for the actual standard multiplier:** choose \(W\) to be the span
   of the operand bits and the independent AND multipliers, and require the
   exact identity \(T_{\rm full}|_{W^3}=T_{f_w}\) (not merely containment of the
   monomials plus possible extra \(W\)-supported terms). This exact identity
   holds for the standard truncated majority multiplier: direct inspection of
   `quadratic_phase_toy.build_truncated_multiplier`/`build_phase` for
   \(w=2,3,4\) shows the only cubic phase edges supported entirely in \(W\) are
   exactly the \(1,3,6,10\) operand-AND triples \(\lambda_{ij}a_ib_j\) (all
   other cubic edges involve wire/carry variables or wire/carry multipliers
   outside \(W\)). Then the dimension inequality
   \(\dim(U\cap W)\ge\dim U-(N_{\rm full}-\dim W)\) correctly gives
   \(r_*(f_{\rm full})\ge w\). The proof should state this exact-restriction
   hypothesis; "any larger cubic phase containing those monomials" is too broad.
   `RESEARCH_LOG.md` Sec. 168 ("any full multiplier circuit retaining AND
   component") should receive the same qualification.
2. **Stopping-rule application at production width is conditional.** The exact
   \(r_*=w\) result is proved only for \(w\le4\) (truncated) and \(w\le3\)
   (full rectangle); no all-\(w\) proof/certificate is supplied. The finite
   verified cases \(w=1,2,3,4\) satisfy \(r_*=w>w/3\) and trigger the rule, and
   the general stopping threshold is correctly stated as
   \(r_*^{\rm lb}>b/3+o(b)\). But Sec. 5.3's wording that a standard width
   \(w\approx b\) multiplier "triggers the stopping rule" must be explicitly
   conditional on proving/certifying the lower bound at that width (as caveat
   6.1 itself says); it should not read as an asymptotic all-\(w\) theorem.
   `RESEARCH_LOG.md` Sec. 168 should match that caveat.
3. **Sec. 1.3 "strictly smaller than every monomial vertex cover" needs
   clarification.** \(r_*(e_3)=1\) is strictly smaller than the original
   coordinate cover \(r=2\), and than all vertex covers in that basis. It is
   not smaller than the cover in a basis adapted to the isotropic hyperplane:
   for columns \(e_0,e_1,e_2+e_3,e_3\), the transformed cubic triples are
   `(0,1,3),(0,2,3),(1,2,3)`, all hit by coordinate 3, so cover \(=1=r_*\).
   The correct coordinate-free statement is \(r_*=\min_{\text{bases}} r_{\text{basis}}\)
   (and \(r_*\le r\) in every basis). Also the header's "strictly stronger than
   the monomial-cover audit caveat" is true in quantifier scope (all
   \(\mathrm{GL}_N(\mathbb F_2)\) changes), not in numerical bound: both give
   the same lower-bound value \(w\) for the AND component.
4. **Minor wording/accounting items.** Output's "linear in each argument" is
   only explicitly tested in the first argument (theory covers all three);
   redundant `Counter`/`dict` assertions in the basis-change loop are harmless.
   Sec. 5.2's "If \(r_*>b/3\)" should carry the same \(+o(b)\) qualification as
   the stopping rule/target; cost is for the stated branch-and-Gauss-sum route
   and does not rule out other algorithms outside the model.

## 4. Scope, cost, and verdict

- Scope statements are otherwise accurate and appropriately narrow: exact
  all-\(w\) proof not claimed beyond truncated \(w\le4\) / full \(w\le3\);
  full-circuit \(r_*\) only lower-bounded via the AND component; nonlinear
  substitutions, alternative arithmetic encodings, wire elimination, shared
  multipliers, and non-standard circuits are outside the theorem; the
  \(2^N\) contraction enumeration and exhaustive RREF are diagnostics, not
  deployable algorithms.
- Under the repaired exact-restriction condition for the standard truncated
  multiplier with independent multipliers, the exact values
  \(r_*(f_w)=w\) for verified widths give branch factor \(2^w>2^{w/3}\), and
  for \(w\approx b\) would exceed \(2^{b/3+o(b)}\) provided the width-\(w\)
  lower bound is proved/certified at that width; for the finite verified widths
  the rule triggers relative to \(w/3\). No positive construction of a
  near-maximal isotropic subspace at cryptographic \(N\) and no complexity or
  ECDLP improvement is claimed.
- **Final verdict:** theorem and contraction-rank proof are sound; all saved
  finite computations reproduce independently; the strict gap and the
  negative/stopped verdict for the standard multiplier AND component stand
  after the Sec. 3.5 wording/proof repair and scope qualifications above. No
  \(O(n^{1/3})\) or ECDLP claim.
