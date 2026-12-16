# CODEX10 audit — C10 finite-field first-moment extraction and centered Fourier reps

**Audited files.** `C10_FINITE_MOMENT_FOURIER_OPTION.md`,
`c10_finite_moment_fourier_toy.py`, `c10_finite_moment_fourier_output.txt`,
`RESEARCH_LOG.md` §313.

**Cross-checked sources.** Hexagon v2.4 `search.tex`, `reconstruction.tex`,
`fourier.tex`, `windows.tex`, `lattice.tex`, `integration.tex`, `cost.tex`,
`main.tex`, `introduction.tex`, `evidence.tex`; reference experiments
`dlog.py`, `continuous_prefix.py`, `audit_moment_solver.py`, `MOMENTS.md`,
`modular_faces.py`, `audit_moments.py`; and the Lean development files
`Fourier.lean`, `Auxiliary.lean`, `RecoverFourier.lean`,
`PrefixBlocks.lean`, `FaceMoments.lean`, `ModularIntegral.lean`.

## Verdict

| Item | Audit verdict |
| --- | --- |
| Part A theorem, cases, mod-q caveat, toy counts | **PASS.** Rerun and independent counting confirm every number. Minor wording corrections only. |
| Part A novelty vs Hexagon | **PASS (scoped).** No Hexagon finite-field DLP source or reference routine computes `S(U)` or recovers the log from a moment; all use prefix counts and bisection. |
| Part A weighted-evaluator / `T_moment=Theta(T)` claim | **Structurally credible, still an unproven prototype.** No new `B`-scale frequency, lattice, box, or frequency family is needed, and the face recurrence can be augmented by one scalar weighted moment row. But the report overstates what the existing recurrence already outputs, its `2T+T_moment` accounting double-counts, the `d`-digit “proven fallback” still needs the same unproven weighted evaluator, and the formal error/denominator proof and implementation do not exist. |
| CRT height/precision accounting | **Mostly correct**, with corrections: `+n` means `n=ceil(log2 q)` not `log2 q`; additive credit is `2mn` bits and gives at most `~n/D0` extra blocks, not a “fraction `2mn/h0`”; per-prime global accumulators do not widen, only internal weighted numerators/integers do. |
| Part B centered Fourier theorem and examples | **Theorem and exact examples PASS**, including all `l=5,7,11,13,17,29` table numbers and `l=29`: 111 vs 24, both `24 mod 29`. |
| Part B frequency-saving interpretation | **Substantially WRONG attribution.** The least-nonnegative table `f_nn(u)=[w^u]_l` already has `F_t=0` for every even `t != 0` (only `t=0` survives), so skipping even frequencies does not require centered representatives or signed boxes. Centered adds no guaranteed frequency-count reduction over the existing representative table; it only changes `t=0` and odd-mode values/magnitudes (<1 bit) and needs signed checks. |
| Scope / overclaims | No exponent change, no `O(n^(1/3))`, no ECDLP/index-calculus result. One stray ECDLP-applicability sentence in B.1 contradicts the stated scope. |

---

## 1. Rerun of the toy script and count audit

`python c10_finite_moment_fourier_toy.py` exits 0 in `0.0247 s`; all assertions
pass. Output matches `c10_finite_moment_fourier_output.txt` line for line
except wall-clock runtime (`0.0284 s` saved). Stdlib-only and deterministic.

Independently checked from cyclic-group order distributions (`# elements of
order d` is `phi(d)`):

- Finite fields: `36 + 225 + 576 = 837` pairs; members
  `21 + 147 + 301 = 469`; nonmembers `368`; identity targets `45`;
  repeated/proper-subgroup members `145`; member pairs with `r>p = 430`;
  with `x>=p = 312`. Order histograms in the report/output are exact:
  `F7 {1:1,2:1,3:2,6:2}`, `F16 {1:1,3:2,5:4,15:8}`,
  `F25 {1:1,2:1,3:2,4:2,6:2,8:4,12:4,24:8}`.
- Cyclic `Z/N` (`N=5,6,7,8,9,10,12,15,16`): cases `980`, members `647`,
  nonmembers `333`, identity targets `88`, proper-subgroup members `151`,
  `c` nonunit mod `N = 151` (indeed `c>1` and `c|N` is never a unit mod `N`).
  Per-`N` rows all match.

## 2. Part A formula, cases, modulus distinction

The derivation in A.1 is correct. For `h=g^x`, `0<=x<r`, `M=cr`, solutions
in `[0,M)` are `x+kr`, `0<=k<c`, giving
`H(M)=c`, `S(M)=cx+r*c(c-1)/2`, hence
`x=(S(M)-r*binom(c,2))/c` exactly and, in characteristic `q`,
`x=c^{-1}(S(M)-r*binom(c,2)) mod q`. `gcd(c,q)=1` because `c|q-1`.
`0<=x<r<=q-1` makes the `mod q` residue the unique exact `x`. The toy
directly checks all cases including nonmembers (`H=S=0`, guard before inverse),
`h=1` (`x=0`, `H(M)=c` gives `r=M/c` without factoring), proper subgroups and
repeated solutions, and char 2 (`F16`: odd `c`, integer `binom(c,2)` before
reduction). Mod-`p` reduction is correctly flagged insufficient when `r>p`
(430 pairs with `r>p`, 312 with `x>=p`); Hexagon's reconstruction indeed
recovers the scalar modulo `q` (`reconstruction.tex` eqs. (eq:answer),
(eq:scalar); `R` has characteristic `q`).

Minor wording:
- `n=ceil(log2 q)`, so multiplying the polynomial height by `q` adds **at
  most** `n` bits (not “exactly `n=log2 q` bits” when `q` is not a power of 2).
- In the cyclic tests `c` is a nonunit mod `N` for 151 pairs; exact integer
  division still works for all pairs. The report states this correctly, though
  “this fails for 151 member pairs” refers to modular inversion, not to the
  exact formula.
- Notation collision: Part A uses `r=ord(g)`, while A.3 reuses `r` for the
  auxiliary prime; Part B uses `l`. Prefer `l`/`ell` throughout A.3.

## 3. Novelty versus Hexagon finite-field DLP sources

No inspected finite-field DLP source/reference computes `S(U)` or any weighted
index moment:

- `search.tex` defines only `H(U)` and bisection (lines 8–12); the lifted
  polynomial `Z` has no index factor (eq. (eq:Z), lines 65–70).
- `reconstruction.tex` recovers the scalar `c ≡ -a'_j H(U) mod q`
  (eqs. (eq:answer), (eq:scalar), lines 168–177); no moment variant.
- `fourier.tex` defines least-nonnegative `f_u=[w^u]_r` and the unweighted
  inversion of `f_{P}` (lines 14–24); no index amplitude inside `S_t`.
- `integration.tex` has scalar external amplitude `C` (eq. (eq:integral),
  line 19); `M_j=∫x p_F^j/j!` appears only as an auxiliary proof quantity
  (line 88) to eliminate it from the scalar recurrence (eq. (eq:face1)).
  `modular_faces.py` and Lean `FaceMoments.lean`/`ModularIntegral.lean` output
  only scalar moments `I_j`; no `M_j` rows exist.
- `dlog.py` `prime_residue`/`solve` use prefix counts and bisection (lines
  183–211, 295–309); `negative_transform` uses least-positive table entries
  `x=1; x=x*w%r` (lines 155–164). `continuous_prefix.py` and
  `audit_moment_solver.py` keep prefix/bisection search. `weighted` in
  `audit_moment_solver.py` weights the auxiliary residue table `f_u`, not the
  index `i`; `MOMENTS.md` line 15/126 describes the same residue sum `900 -> 4`.
- `canonical` in `audit_moment_solver.py` pairs slopes `alpha <-> -alpha` in
  two-point slices; it is not auxiliary-table antisymmetry.
- Lean `Fourier.lean` lines 182–229 (`weightTransform`, `f : ℕ → ℤ`) already
  formalizes arbitrary **signed integer residue weights** on `P mod q` and
  negative recovered integers (`recover_integer`). This supports signed
  representative tables in Part B, but it does **not** weight the box
  coordinate/index; `boxTransform` remains the unweighted `innerSum`.
  `Auxiliary.lean` `weight w s = (w^s).val` is least nonnegative; the solver
  still uses all `t ∈ range (r-1)`.

Conclusion: the first-moment index extraction is new relative to these
sources/reference (the identity is elementary; literature novelty is not
claimed here). The report's “Not implemented or formalized” for a linear index
amplitude is accurate.

## 4. Linear-amplitude evaluator and `T_moment=Theta(T)`

### 4.1 What is structurally sound

1. **Fourier inversion.** Replacing `f_{[P]}` by
   `i(x) f_{[P]}`, `i(x)=Σ_{a<d}B^a x_a`, uses the same `F_t`, same
   frequencies `t mod κ`, same boxes, and the same inversion grid:
   `C_B^(1)=κ^{-1}Σ_t F_t S_t^(1)`. The `t=0` term is an elementary box sum
   (`S_0^(1)=Σ_{(x,y)∈B} i(x)`) or vanishes with centered `f`. No new
   `B`-scale frequency family appears. (Strictly, `t=0` contributes
   `κ^{-1}F_0 S_0`, not `F_0 S_0`; the report's wording omits the common
   `1/κ` in the comparison old vs new. The weighted per-box range check
   `size <= integer <= (r-1)*size` must also become a weighted bound
   `<= q*(r-1)*size` in an implementation.)

2. **Window/Poisson stage.** The weight is affine in the digit coordinates;
   after the endpoint-Gaussian decomposition it is affine in the integration
   variables and in the retained dual lattice point (multiplication by a
   coordinate becomes, after Poisson summation, a linear factor in the dual
   variable/t). This changes the integrand by an affine amplitude at each
   retained leaf, not the lattice, groups, boxes, or frequencies. The report
   only parenthetically mentions “similarly on integer variables before
   Poisson summation”; an explicit dual-variable accounting should be added,
   but it does not create a new obstruction. Cost of forming per-leaf affine
   coefficients is absorbed in the existing per-leaf polynomial work.

3. **Face recurrence.** The scalar recurrence does not directly output `M_j`;
   it eliminates `M_j`. However one can carry one scalar weighted moment
   `J_j(F)=∫_{[0,1]^l} l(x) p_F(x)^j/j! dx` alongside `I_j(F)` with a closed
   recurrence. Writing `p=x^T A x+b^T x+c`, `l=l0+lvec^T x`:
   - If `2Az=b` (image branch):
     ```
     (l+1+2j) J_j = sum_i [ J_{j,+,i} + z_i (J_{j,+,i}-J_{j,-,i}) ]
                    + (l0 - lvec^T z) I_j + (2c - z^T b) J_{j-1}.
     ```
     This follows by applying the divergence theorem to
     `(x+z) l(x) p^j/j!`; it works even when `A` is singular with
     `b in im A`.
   - If `Av=0`, `b^Tv=1` (kernel branch):
     ```
     J_j = sum_i v_i (J_{j+1,+,i}-J_{j+1,-,i}) - (lvec^T v) I_{j+1}.
     ```
     This follows from the derivative along `v` of `l p^{j+1}/(j+1)!`.
   These recurrences were checked here exactly (Python `Fraction`) against
   direct monomial integration for rational 2D nonsingular, singular-image,
   singular-kernel, and zero-`A` cases, orders `j=0..3`. They require only
   `O(1)` extra scalar rows per face/order, the same `3^{s'}` face traversal
   and middle-face split, and at most one extra unweighted order on kernel
   faces (`I_{j+1}`). Denominator `l+1+2j` replaces `l+2j` (same magnitude;
   extra shift at most `O(log poly(n))` bits); final integral denominator uses
   `U=lcm(1,...,2N+2)` instead of `lcm(1,...,2N+1)`, whose ratio is at most 2
   (only a new power of 2 can appear), i.e. +1 modulus bit. The derivative
   route `∂_{b_i} I_j = ∫ x_i p^j/j!` is algebraically valid but needs order
   `N+1` rows to cover `l E_N(p)` (derivative of the `N`-truncation loses the
   top term) and care where the image/kernel branch changes; the `J_j`
   recurrence is cleaner.

4. **Error/precision.** The amplitude is bounded by `q<=2^n<=2^b<=2^λ`.
   Unweighted smoothing error `<2^{-26b}` becomes `<=2^{n-26b}<=2^{-25b}`;
   omitted-cell/lattice tails `<2^{-100λ}` become `<2^{-99λ}`; Taylor remainder
   `<2^{-2N}` gains `n` bits; per-leaf rounding at `128λ` bits gains `n` bits
   against a `2^{10λ}` external factor. All remain far below `2^{-20b}` and
   `1/2`; no change to `λ`, `N`, or the grid is needed asymptotically, subject
   to writing the formal weighted error estimates. The Fourier product error
   bound `2^{1+n-18b}+2^{n-40b} < 1/2` is valid for `b>=n` (indeed `b>=n+2`).

### 4.2 Corrections / gaps in the report

- **Existing output:** The report's verdict says existing machinery “already
  computes quadratic moments and uses M_j internally.” It computes `I_j`; `M_j`
  is only an eliminated proof auxiliary. The terms `∫u_i E_N(p0)` are **not**
  available from existing scalar rows without the augmentation above. The
  report's caveat that no linear-amplitude code/test/Lean exists is correct.
- **“Proven fallback”:** Table line 252 and cost summary line 468 call `d`
  separate digit-weighted sums a “proven fallback.” Each digit-weighted sum
  still requires the same new linear-amplitude evaluator; only the amplitude
  bound is smaller (`x_a<B`, so at most `ceil(log2 B)~n/d` height bits instead
  of `n`). It is not proven/implemented either.
- **Cost counting:** Table line 251 says “1 count `H(M)` + 1 weighted moment
  `S(M)`” but costs `2T+T_moment`; under the report's own one-count plan the
  cost is `T+T_moment+O(poly(b)) = (1+c_A)T+...` (unless a second unweighted
  count is deliberately budgeted, which the text does not justify).
  Summary line 461 writes `T_moment=c_A T_eval` while line 251/19 says
  `T_moment=c_A T`/`Theta(T)`. Define `T` (whole scalar extraction) and
  `T_eval` (per box-frequency) consistently; per box-frequency the weighted
  cost is `c_A T_eval`, whole extraction `c_A T`.
- **CRT height arithmetic:**
  - `||Z_S||_1 <= q^3(mq)^E` is right; height `H` increases by at most `n`
    bits with `n=ceil(log2 q)` (not “exactly `log2 q`”).
  - `G0=2m(H+3)` becomes `2m(H+n+3)`: additive `2mn` bits of retained credit.
    Relative to old credit this is `n/(H+3)=O(1/H)` (negligible), and the
    extra block count is at most `~2mn/h0+1 = n/D0+1`, **not** a fraction
    `2mn/h0`. Block-local LLL sizes indeed do not change because `h0,D0`
    depend only on `m,Aν`, not `H`. Supply slack `R0` still covers the extra
    `2mn` credit for `n>=32`.
  - Per-prime weighted box integer: `(r-1)|B|` -> `q(r-1)|B|` (+n bits);
    `|S_t^(1)|<=q|B|<=2^{3n}`; product bound `|F_t S_t^(1)|` is at most
    `2^{2b}*2^{3n}`, which **grows** by at most `n` bits relative to
    `2^{4b}` (since `b>=n`), not “gains” as an improvement. It is harmless
    for error because the existing error bound has `18b` slack.
  - The `2^{146λ+1}` signed partial-sum numerator bound becomes
    `2^{146λ+1+n}` (and `n<=λ`), still polynomial. The global CRT accumulators
    modulo `q` and modulo primes `r` do **not** widen; only per-box weighted
    integers/numerators and transform values need the extra `n` bits. The
    report's “accumulator width +n bits” should distinguish these.
  - `t=0` replacement should include the common `1/κ` factor if quoted as the
    inversion contribution; the box sum itself is elementary.
- **Prototype verdict:** Structurally, one linear amplitude needs no new
  frequency family, lattice, box decomposition, or higher moment rank; an
  absolute-constant-factor augmentation suffices. But no weighted evaluator,
  long-axis box test, error/tail proof with amplitude `q`, denominator/modulus
  proof for `J_j`, or Lean theorem exists. `T_moment=Theta(T)` remains an
  analytic structural expectation with a concrete recurrence sketch, not a
  verified cost. The overall `L_q[1/2,2 sqrt6]` exponent is unchanged; the
  bisection factor `n` was only inside the paper's `poly(n)` factor, so this
  is a constant/polynomial-factor improvement in count calls, not a change of
  `L_q` class.
- **Scope:** B.1 lines 340–342 claim the same computation applies to “any
  ECDLP reconstruction…”. This is outside the audited scope and contradicts
  the report's own “no ECDLP claims.” The analogous least-positive primitive
  root table does appear in the separate ec-dlog `arithmetic.tex` line 30, so
  the remark is plausible there, but it should be qualified/removed here.

## 5. Part B centered Fourier audit

### 5.1 Verified theorem and examples

The proof in B.1 is correct with the paper's convention
`F_t=Σ_u f(u)e(-tu/m)`: `w^{m/2}=-1`, centering commutes with negation, so
`f(j+m/2)=-f(j)`; pairing gives
`F_t=(1-(-1)^t)Σ_{j<m/2}f(j)e(-tj/m)`. Hence even modes vanish, odd modes
satisfy the factor-2 half-sum, `F_0=0`, and `F_{m-t}=conj(F_t)`.
`f_nn(j+m/2)=l-f_nn(j)` is correctly stated. The exact cyclotomic code
(`Z[zeta_m]`, `Phi_m`, exact DFT, conjugate pairing) is sound; all six
primes pass. Table numbers `direct_nn/direct_c`, residues and differences are
correct, including `l=29`: `w=2`, `m=28`, `deg Phi=12`, `111` vs `24`, both
`24 mod 29`, `(111-24)/29=3`, positive candidates `14 -> 7`. The `l=7`
self-conjugate odd mode `F_3=2(1-3+2)=0` is verified; odd accidental zeros do
occur (`l=7` positive odd nonzero count 1 vs candidates 2).

### 5.2 Major correction: `f_nn` already has the even-mode zeros

The report says (B.1, ~lines 344–346) that for least-nonnegative `f_nn`
“no such cancellation occurs.” That is false for every even `t != 0`. Pairing
`f_nn(j+m/2)=l-f_nn(j)` gives, for even `t=2r`:
```
F_t^n n = sum_{j<m/2} [f_nn(j)+f_nn(j+m/2)] e(-tj/m)
        = l * sum_{j=0}^{m/2-1} exp(-2*pi*i*r*j/(m/2))
        = 0                      for 1 <= r <= m/2-1 (i.e. t=2,...,m-2),
        = l*m/2 = l(l-1)/2       for r=0 (t=0).
```
For odd `t`, `F_t^n n = Σ_{j<m/2}(2 f_nn(j)-l)e(-tj/m)`. Thus the nonzero
frequency support of the existing least-nonnegative table is **exactly**
`t=0` plus (possible) odd modes — the same support as centered `f`, except
`t=0`. The script's own output confirms this:
`nonzero_F_nn_full = 3/4, 4/6, 6/10, 7/12, 9/16, 15/28`, i.e. always
`m/2+1` nonzero modes (all `m/2` odd modes plus `t=0`).
Consequences:

- The reference `prime_residue` evaluates all positive frequencies
  `t=1,...,κ/2` and does **not** skip even `t`; it can be changed to skip
  even `t` with the **existing nonnegative table**, with **no** signed table,
  **no** change to per-box bounds/checks, and **no** centering. The factor~2
  frequency reduction (κ/2 -> ceil(κ/4) candidate odd positives) is available
  from `f_nn` alone.
- Switching to centered `f` does not reduce the guaranteed candidate count
  further: both tables have only odd nonzero candidates among positive
  frequencies (`ceil(κ/4)` each); centered only makes `t=0` zero (already
  cheap/analytic) and changes odd-mode values. `l=7` happens to have an
  accidental centered zero at `t=3` (nonnegative `F_3=-7 != 0`), but that is
  not a general saving.
- Therefore the report's statements that centered representatives “halve
  frequencies” beyond conjugate pairing, that “centered tables additionally
  remove even t” (output note/script line 609), and the framing in the verdict
  table, cost summary, and stopping-rule paragraph should be revised: the
  even-mode skip is a property of the paper's own `f_nn` pair relation; the
  recommended micro-tweak is **skip even `t` in the nonnegative table**.
  Centered is unnecessary for that gain.

### 5.3 Magnitude bound and signed-output details

- The report's magnitude comparison `|F_t| <= (l-1)^2 -> (l-1)^2/2`
  “improves by one bit” is loose/misleading. Exact triangle sums:
  `Σ|f_c| = (l^2-1)/4`, while `Σ f_nn = l(l-1)/2` and the sharper odd-mode
  pair bound for `f_nn` is `(l-1)(l-2)/2`. The centered bound is therefore
  `<1` bit better than the nonnegative bound:
  `(l^2-1)/4 / [l(l-1)/2] = (l+1)/(2l)` (0.74 bits at `l=5`, 0.95 bits at
  `l=29`, approaching 1 from below); against the odd pair bound the ratio is
  `(l+1)/(2(l-2))`. The report's `(l-1)^2/2` is looser than the exact
  centered `(l^2-1)/4` and larger than the nonnegative odd pair bound. This
  magnitude change has no effect on `b`, `λ`, or precision anyway.
- Signed per-box handling for centered is correctly identified as requiring
  the Python consistency check change (`size <= integer <= q*size` and the
  `t=0` seed are nonnegative-specific; use `abs(integer) <= (q//2)*size`,
  drop `t=0`, keep signed rounding). `round_ratio` in `dyadic.py` already
  handles negative numerators. Lean `Fourier.lean` `recover_integer` already
  allows negative targets and `weightTransform` signed residue weights, so
  there is no conceptual CRT obstruction. The global CRT accumulators remain
  modulo `q`/primes as before; the extra sign is in per-box/transform values
  and bounds, not a new “signed CRT accumulator.”
- The paper `fourier.tex` displayed bound `|F_t|<=2^{2b}` is valid for both
  tables; saying it “assumes nonnegative magnitudes” is imprecise (it is just
  loose). `cost.tex` does indeed quote “positive-frequency sums.”

### 5.4 Stopping-rule assessment

The paper/reference procedure does not explicitly skip even frequencies, so a
code micro-optimization is still available. However the paper's own
least-nonnegative table already has the equivalent anti-period relation
`f_nn(j+m/2)+f_nn(j)=l` forcing even-mode zeros; centered representatives are
not needed for the ≤1-bit frequency-stage gain. Recommendation: close Idea 6
as a low-priority **skip-even-frequencies** tweak on the existing table (no
signed conversion), noting centered as optional and mostly a magnitude-bound
change with signed-bound overhead.

## 6. Summary of required corrections to C10 report

1. **B.1/B.2/B.3/verdict/cost summary/output note:** state and exploit
   `F_t(f_nn)=0` for all even `t != 0`; do not attribute even-mode removal to
   centered reps; recompute candidate counts for both tables as
   `ceil(κ/4)`; change recommendation to skip even `t` for `f_nn`.
2. **B.1 magnitude paragraph:** replace `(l-1)^2 -> (l-1)^2/2` with exact
   sums `l(l-1)/2` (odd pair `(l-1)(l-2)/2`) -> `(l^2-1)/4`; note saving <1 bit.
3. **B.3 signed section:** drop “signed CRT accumulator”; only per-box
   integer/numerator/transform sign and Python range check/Lean bounds need
   adjustment; Lean `Fourier.lean` already handles signed residue weights and
   negative recovered integers.
4. **A.3 evaluator:** say existing recurrence computes scalar `I_j` only;
   `M_j` is eliminated. State augmented `J_j` recurrence or explicitly mark
   the first-moment/derivative extension as unimplemented. Correct derivative
   order to `N+1`.
5. **Cost table/summary:** fix `2T+T_moment` vs one-count plan (`(1+c_A)T`);
   fix `T_moment=c_A T_eval` typo; stop calling `d` digit-weighted sums
   “proven” (same new evaluator needed); note `n` bisection factor is inside
   paper's `poly(n)`.
6. **CRT bullets:** `+<=n` bits with `n=ceil log2 q`; `+2mn` credit and
   `~n/D0` extra blocks, relative `O(1/H)`; product bound grows by `<=n` bits;
   global CRT accumulators unchanged; include `1/κ` when quoting `t=0`
   contribution.
7. **Minor:** remove/qualify the ECDLP “any reconstruction” sentence; state
   `O(n^(1/3))`/ECDLP nowhere claimed; clarify `repeated_multiplicity` equals
   proper-subgroup count in these groups; avoid reusing `r` for auxiliary
   prime in A.3.
