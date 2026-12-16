# C10_GAUSSIAN_INVOLUTION_OPTION.md

**Deliverables.** `C10_GAUSSIAN_INVOLUTION_OPTION.md` (this note),
`c10_gaussian_involution_toy.py`, `c10_gaussian_involution_output.txt`.
No existing workspace file was modified. The script uses exact `Fraction`
rational/integer arithmetic for every vanishing decision and `mpmath` only for
independent high-precision numerical controls. It is deterministic, runs in
**about 4.5 s** on this machine, and reproduces every number below; the full
transcript is in `c10_gaussian_involution_output.txt`. No `O(n^(1/3))`,
practical ECDLP, or subexponential-algorithm claim is made.

**Source note.** The exact sources used are `gaussian.tex` (Appendix A,
linear-phase half translates and the un-restricted lattice sum),
`shells.tex` (Lemma 6.1/common shell weights, Example 6.2, parity substitution,
affine slope intervals), `arithmetic.tex` (nodes, exact integer sum, damped
congruence, finite Fourier transform (2.22)–(2.25)), `windows.tex` (§9
smoothed intervals, half-integer Fourier frequencies and short boxes),
`search.tex`/`cost.tex`, `PAPER_THETA_GAUSSIAN_IDEAS.md`,
`CODEX9_INTERVAL_PRUNING_OPTION.md` / `codex9_interval_pruning.py` +
output, and `RESEARCH_LOG.md` §§303, 316. There was no
`C10_QUADRATIC*.md` option note at analysis time (only the Idea-15
`c10_quadratic_exponent_toy.py`/output existed; it was not needed or modified).
Small evaluator instances below are explicitly labelled **surrogate** where
parameters such as `g=1`, `V_*`, `P_f`, `ell` or the rational smoothing data
are chosen small; the algebraic formulas and shell identities are exact
instances of the cited TeX, not a full elliptic-curve curve instance.

---

## 0. Verdict

| Question | Result | Evidence / status |
|---|---|---|
| Is the affine-involution zero criterion exact? | **Yes, proven and verified.** | Exact sufficient conditions on `Q`, `P` and amplitude (interval/table/parity character); exact finite orbit pairing on `s=1,2,3`; high-precision residuals `~1e-71` on invariant boxes and nonzero controls on broken boxes. |
| Can restricted `O(s^2)` signed-permutation checks find them? | **Yes, symbolically.** | Candidates: `s` single reflections + `C(s,2)` swaps + `C(s,2)` signed swaps + `C(s,2)` paired reversals + global `-I` (`(3s^2-s+2)/2` raw; 1, 5, 13 unique for `s=1,2,3`). Centre `t` is uniquely forced by `Q`: `2A t = U b - b`; integer `t`; odd `t_i` gives a half-integer centre. Phase checked exactly modulo 1 in integer-valued-polynomial basis. |
| Do actual/small Zhang **top-level Fourier frequency groups** vanish? | **Negligible: 0 weighted fraction in the tested actual-form instances.** | F1 ordinary-theta digit family (`s=3`, 6,144 groups): **0/6,144**, L1-weight fraction **0%**. F2 first-difference quotient digit family (`s=8`, 331,776 groups) with the actual slope interval `k>=0`: **0/331,776**, L1-weight **0%** (all 31 `Q`-symmetric candidates killed by the interval). |
| Is ignoring amplitude/interval dangerous? | **Yes, decisively.** | F2 **without** the interval has a genuine parity-induced `global_neg` involution (`t=(-1,0,...)`, forced by the odd-`L` parity substitution): **165,888/331,776 = 50%** of groups (**38.7426%** of outer L1 weight) vanish iff the auxiliary frequency `t_f` is odd. The actual interval `k>=0` is not invariant under any of the 31 candidates and removes all of them. |
| Are there cases with real exact cancellation? | **Yes, but only known half-translate/odd-characteristic or centre-aligned smoothing cases.** | `gaussian.tex` half-translate family: `s=1,c=1/2`: 2/9 vanishing grid frequencies (`xi=+-1/2`); `s=2,c=(1/2,1/2)`: 32/81 (diagonal `G`) / 12/81 (coupled `G`), exactly the odd theta-characteristic rule. `windows.tex` smoothed endpoint `s=1` with centre exactly `1/2`: 6/96 groups (12.5% of `X=x`, 31.2479% L1 weight; 6.25%/15.6239% combined with `X=x/2`), only for `j in {-8,0}`; generic centre control gives 0. |
| Is there a new selection rule on entire frequency families? | **No new one that survives the actual evaluator amplitude.** | The F2 `t_f` parity rule exists only because the slope interval was dropped; the odd-characteristic rules are already the `gaussian.tex` linear-phase half-translate/theta symmetry; the `nu=0` theta reflection `(l,k)->(1-l,k+b(2l-1))` is a non-signed-permutation shear already applied before evaluation. |
| Cost / stopping rule | **Checks are cheap per group but save nothing on generic top-level groups; stopping rule triggered.** | Exact `O(s^2)` candidates, `O(s^4)` field ops/group worst case (less for diagonal `G`), polynomial bit lengths, no precision allocation; overhead is paid on every group. No leading-constant reduction, no practical ECDLP claim. |

**Bottom line.** Idea 19 is mathematically sound as an exact zero certificate
and was verified concretely, but it does **not** yield a useful new pruning
mechanism for Zhang's actual frequency sums: in actual interval-enforced
frequency groups the vanishing fraction is zero in the tested instances, while
dropping intervals or parity/table signs creates false-positive-looking
symmetries (50% in F2) that the true amplitude destroys. The genuinely
vanishing cases are the already-known half-translate odd theta characteristics
and the paper's existing `nu=0` theta pairing. Stop this route as a leading
cost lever; retain only exact symbolic checks as a safety/no-false-cancel tool.

---

## 1. Exact formalization of involution cancellation

### 1.1 Sum and data

Consider
\[
  S=\sum_{z\in\mathbb Z^s} e^{-\pi Q(z)}\,e^{2\pi iP(z)}\,A(z),
\tag{1.1}
\]
where:

* `Q(z) = z^T A z + b^T z + c_Q` is a real quadratic polynomial of degree
  at most two whose quadratic matrix `A` is symmetric positive definite. In
  the integer-lattice verification examples `Q` is integer-valued rational
  (e.g. `z^2-z`); in smoothed/window or completed-square calls `Q` may have
  rational linear/constant terms (as in `gaussian.tex` and `windows.tex`), and
  the same criterion applies verbatim.
* `P(z)` is a rational quadratic polynomial phase (degree at most two in all
  evaluator occurrences; the pairing proof only uses the difference
  `P(phi(z))-P(z)`). In (2.24) `P` contains the original rational quadratic
  phase plus frequency terms `b_i J_i(z)/L_i'` and auxiliary frequency terms
  `t_f P_{\rm int}(z)/(\ell-1)`. In pre-Fourier form (2.20), parity signs
  `(-1)^{sigma(z)}` from `arithmetic.tex` are either folded into `P` via
  `((ell-1)/2) sigma(z)` or kept explicitly as an amplitude character below.
* `A(z)` is the amplitude. In the damped Fourier frequency sum (2.24),
  `A(z)=prod_{nu=1}^{d'} 1_{[a_nu,a_nu+L_nu)}(p_nu(z))` with integral affine
  `p_nu` and finite integer intervals. In pre-Fourier / raw table form (2.18)
  or (2.20), `A(z)` also includes parity signs and finite table factors
  `prod_i a_{i,J_i(z)} 1_{J_i(z)<=m_i}` with nonnegative integer-valued
  quadratic `J_i`. We allow the amplitude to carry a character:
  `A(z)=(-1)^{sigma(z)} A_0(z)` with `sigma` integer-valued polynomial and
  `A_0` interval/table product.
* The series is absolutely convergent. Since `Q` has positive definite
  quadratic part, `Q(z)>=lambda_min ||z||^2 - C` and
  `sum_z e^{-pi Q(z)} |A(z)| < infinity` whenever the amplitude is bounded
  (all interval/table cases; infinitely many table entries are not summed
  because `J_i(z)<=m_i` and interval indicators cut the support, or table
  weights are bounded constants). In the finite Fourier-expanded sum the
  amplitude is a `0/1` interval product, so absolute convergence is immediate.

### 1.2 Sufficient conditions for exact zero

Let `phi(z) = U z + t` with `U in GL_s(Z)`, `t in Z^s` (so `phi` is a bijection
of `Z^s`). Suppose:

1. **(Involution.)** `phi^2 = id`, equivalently `U^2=I` and `(I+U)t=0`.
2. **(Gaussian invariance.)** `Q(phi(z)) = Q(z)` for all `z in Z^s`
   (equivalently `U^T A U=A`, `2A t=U b-b`, and
   `t^T A t+b^T t=0`; with a valid involution the last equation follows from
   the first two plus `Q(phi(phi(z)))=Q(z)`).
3. **(Amplitude character and domain invariance.)** There is a constant
   `theta in R` such that
   \[
      A(\phi(z))=e^{2\pi i\theta}A(z)
      \quad\text{for all }z\in{\rm supp}(A),
   \tag{1.2}
   \]
   i.e. the support/domain is mapped to itself and for parity amplitude
   `theta=(sigma(phi(z))-sigma(z))/2 mod 1` is constant; for invariant
   interval/table amplitude `theta=0`. Tables require
   `J_i(phi(z))=J_i(z)` (or a matching permutation of equal tables/cutoffs)
   and equal table entries; an interval `1_[a,a+L)(p(z))` requires
   `p(phi(z))=p(z)` with the same interval, or for a finite interval a
   reflection `p(phi(z))=-p(z)+s_0` with `s_0=2a+L-1` (the interval is
   symmetric about `s_0/2`).
4. **(Phase shift / cancellation.)** For `theta=0` (amplitude invariant),
   \[
      P(\phi(z))-P(z)\equiv \tfrac12 \pmod 1
      \quad\text{for all }z\in{\rm supp}(A).
   \tag{1.3}
   \]
   More generally, with amplitude character `theta`,
   \[
      P(\phi(z))-P(z)+\theta \equiv \tfrac12 \pmod 1.
   \tag{1.4}
   \]

Then **S = 0 exactly**.

**Proof.** By (1.2) and (1.4), for every `z` in the support,
\[
 e^{2\pi iP(\phi(z))}A(\phi(z))
 = -\,e^{2\pi iP(z)}A(z),
\]
and `Q(phi(z))=Q(z)`. Also `phi` has no fixed point in the support: if
`phi(z)=z`, the ratio would be `+1`, contradicting `-1` in (1.4). Hence `Z^s`
splits into disjoint pairs `{z, phi(z)}` (plus zeros outside the support), and
each pair sums to zero. Absolute convergence of (1.1) justifies grouping the
series into pairs; the sum is exactly zero. `square`

**Other cancellation pairings.** The same proof gives finite-order and
character pairings. If `phi` has finite order `m` (`phi^m=id`), `Q` is
`phi`-invariant and `A(phi)=e^{2pi i theta}A`, `P(phi)-P=Delta` mod 1, then
each free orbit contributes
\[
 \frac{1-e^{2\pi i m(\Delta+\theta)}}{1-e^{2\pi i(\Delta+\theta)}}\,{\rm term}(z),
\]
which vanishes whenever `m(Delta+theta) in Z` and `Delta+theta notin Z`
(e.g. order `m`, shift `1/m`). For `m=2` this is (1.4). If the amplitude is
invariant but flips sign (`theta=1/2`), cancellation occurs with phase
difference `Delta=0 mod 1`; this is the explicit parity-sign pairing used in
the controls. Combinations of several independent characters/actions are
handled by orbit products. The script implements the involution case (1.2)--
(1.4) including the optional parity character `theta`.

### 1.3 Exact coefficient test for polynomial phase modulo 1

For a rational quadratic in the monomial basis
\[
 R(z)=c+\sum_i l_i z_i+\sum_i q_{ii}z_i^2+\sum_{i<j}q_{ij}z_iz_j,
\]
we have `R(z) == r (mod 1)` for **all** `z in Z^s` iff
\[
 c-r\in\mathbb Z,\qquad q_{ij}\in\mathbb Z\ (i<j),\qquad
 2q_{ii}\in\mathbb Z,\qquad l_i+q_{ii}\in\mathbb Z\quad\forall i.
\tag{1.5}
\]
This is exact finite-difference equivalence on `{0,e_i,2e_i,e_i+e_j}` (a
degree-2 polynomial is determined by those values). In particular, checking
that coefficients are merely `0 mod 1` in the monomial basis would be wrong
for integer-valued quadratics such as `z(z-1)/2`; the script uses (1.5)
throughout (`constant_mod_one`, `half_test_from_numerators`). No floating
phase reduction or precision decision is used.

On a restricted support `D` (intervals, tables), (1.3) is required only for
`z in D`, not all `Z^s`. If `D` contains an affine translate of `{0,1,2}^s`
(e.g. a full-dimensional slab of width at least two lattice steps in every
direction), finite differences again force (1.5) globally. Narrow slabs,
single-point intervals, or parity cosets can admit extra cancellations that
do not extend to `Z^s`; hence a global (1.5) check is a **sufficient but not
necessary** condition, while the script uses it as the symbolic criterion for
infinite-lattice groups and explicit finite support checks for table/parity
controls.

### 1.4 Convergence, finite support and truncation

* **Infinite sum.** `Q` positive definite gives absolute convergence, so
  pairing is valid even though `Q` or `P` can have linear terms.
* **Finite support (interval/table).** The sum has finitely many terms; if the
  whole amplitude support is invariant and (1.2)–(1.4) hold, cancellation is
  finite and exact. The script's `exact_pair_certificate` verifies each finite
  pair using exact rational `Q` equality and exact `P`-difference `==1/2`
  modulo 1.
* **Truncation.** For a finite truncation box/slab `B_N`, if `phi(B_N)=B_N`
  the truncated sum is exactly zero (verification E1/E6/E7/E10–E12). If
  `B_N` is not invariant, the residual is the unmatched boundary sum, bounded
  by `2 sum_{z notin B_N} e^{-pi Q(z)}|A(z)|`; it is **not** zero. In E1,
  truncating `[-2,3]` to `[-2,2]` misses `z=3` and gives residual
  `6.512412e-09 = e^{-6pi}`. In the evaluator, smoothing/truncation errors in
  `windows.tex` and tail bounds in `arithmetic.tex` are separate error
  budgets; exact zero of an algebraic frequency sum does not cancel analytic
  approximation errors, and a truncated non-invariant window must not be
  reported as zero.

---

## 2. Restricted candidate involutions and symbolic conditions

### 2.1 Candidate list (`O(s^2)`)

We restrict `U` to signed permutation matrices `U = D_eps P_pi`, i.e.
`(Uz)_i = eps_i z_{pi(i)}` with `pi` a permutation, `eps_i in {+-1}`. The
script enumerates and deduplicates:

1. **Single-coordinate reflections** `diag(1,...,-1,...,1)`: `s` candidates.
2. **Coordinate swaps** `z_i <-> z_j`: `C(s,2)` candidates.
3. **Signed swaps** `z_i'=-z_j`, `z_j'=-z_i` (and identity on other
   coordinates; the other sign combinations square to a sign change and are
   not involutions): `C(s,2)`.
4. **Paired sign reversals** `z_i -> -z_i`, `z_j -> -z_j` for `i<j`: `C(s,2)`.
5. **Global reversal** `z -> -z`: `1`.

Raw labelled count `s+3C(s,2)+1=(3s^2-s+2)/2`. After deduplicating equal
matrices (`s=1`: single reflection equals global `-I`, unique 1; `s=2`:
paired reversal `(0,1)` equals global `-I`, unique 5), the unique counts for
`s=1..8,16,36,64` are in the script table: `1,5,13,23,36,93,377,1927,6113`.
No general lattice-automorphism / isometry-group enumeration is performed.

### 2.2 Symbolic conditions from coefficients

Write `Q(z)=z^T A z+b^T z+c_Q`, `A=A^T>0`, and `phi(z)=Uz+t`.

* **Involution:** `U^2=I`, `(I+U)t=0`.
* **Centre / translation:** equality of linear terms of `Q(Uz+t)` and `Q(z)`
  gives the nonsingular linear system
  \[
      2A\,t = U b - b,
  \tag{2.1}
  \]
  so `t` is **unique** for a given `U` and `Q`. It is a lattice bijection iff
  all `t_i in Z`. (A single-coordinate reflection has centre `t_i/2`:
  `t_i` odd = half-integer centre, `t_i` even = integer centre; non-flipped
  coordinates have `t_j=0`.) If `Q` is homogeneous (`b=0`), then `t=0` for
  every candidate.
* **Quadratic form invariance:** `U^T A U=A` exactly; then the constant term
  condition `t^TAt+b^Tt=0` is checked/follows from involution.
* **Phase:** compute `D_P=P(Uz+t)-P(z)` exactly, add
  `(sigma(phi)-sigma)/2` if parity is present, and test (1.5) for remainder
  `1/2`. Since `U` is a signed permutation, `P` degree `<=2` needs only
  `O(s^2)` coefficient operations per candidate.
* **Intervals:** transform every affine form `p_nu(phi(z))`; check exact
  multiset matching against the original interval list, allowing either the
  same form/interval or a reflected form `-p+s_0` with
  `s_0=2a+L-1` (finite symmetric interval), or a permutation of equal
  constraints under coordinate swaps. Empty constraint list is invariant.
* **Tables and parity:** for every table require
  `J_i(phi(z))=J_i(z)` (or match another equal table/cutoff/entries) and
  equal values; parity `sigma` is either required even under `phi`
  (`sigma(phi)-sigma in 2Z`) or contributes its character `theta` to (1.4).
  Negative table entries (e.g. `c_2=-15`) are tested as function values, not
  assumed to be signs.

### 2.3 Verification on `s=1,2,3`

The script constructs exact examples where all hypotheses hold and checks
both exact orbit pairing and 50–70-digit `mpmath` sums on invariant finite
boxes. Summary from `c10_gaussian_involution_output.txt`:

| Test | Data | Exact check | High-precision residual / control |
|---|---|---|---|
| E1 | `s=1, Q=z^2-z, P=z/2, phi=1-z`, box `[-2,3]` | 3 pairs, 0 bad, exact `D_P=1/2-z` | `1.910e-71`; non-invariant `[-2,2]` residual `6.512412e-09 = e^{-6pi}` |
| E3 | same with interval `A=1_[0,5)(z)` | interval not invariant, `phi` rejected | sum over `[0,5)` = `0.001867` (nonzero control); symmetric `[-2,4)` invariant pair cert passes |
| E2 | `Q=z^2, P=z/2, phi=1-z` | Gauss invariant but `t=0` / origin obstruction | `0.9135791382` nonzero |
| E4 | `Q=z^2-z, P=0, A=(-1)^z, phi=1-z` | amplitude sign character `theta=1/2`, total `1/2` | `1.424e-72` |
| E5 | same but `P=z/2, A=(-1)^z` | total remainder `0`, no cancellation | `2.003735`; naive detector ignoring parity falsely says vanish |
| E6/E7 | `s=2`: single reflection; paired reversal `(1-z1,-z2)` | 35 pairs each, exact | `2.078e-71`, `1.753e-71` |
| E8 | `s=2` amplitude break `[0,5)x[-3,3)` | interval not invariant | bad box `0.001706`; symmetric box `1.753e-71` |
| E9 | generic `Q=z1^2+z2^2+0.5 z1z2, P=z1/3` | no phase half shift | nonzero control |
| E10–E12 | `s=3`: single reflection; paired reversal; global `-z+(1,1,1)` | 125 / 125 / 256 pairs, 0 bad | `1.596e-61`, `1.268e-61`, `5.428e-51` |
| E13 | `s=3` amplitude break on `z1 in [0,5)` | interval not invariant | `0.002204` |

The exactness checks use rational `Q(z)` equality and rational phase
difference modulo 1; the numeric values agree with the formal theorem within
working precision. Nonzero controls and asymmetry-breaking cases are
included as required.

---

## 3. Actual / small Zhang frequency families: exact counts

### 3.1 Shell identities verified first

From `shells.tex` Lemma 6.1 and Example 6.2, with `A=2`, `B=5`, `N_0=20`:

* `h=1`, weights `c_0=1, c_1=1` (cutoff 1): identity on all 5 residue labels
  verified exactly.
* `h=2`, weights `c_0=1, c_2=1` (cutoff 2): identity on all 25 labels verified
  exactly.
* Example 6.2 `h=2,H=66` weights `c_0=1,c_2=-15,c_{66}=1/3`: identity on all
  25 labels; zero label counts `(a_0,a_2,a_66)=(1,0,0)`, all nonzero labels
  `(0,1,48)` verified.

All three pass in `c10_gaussian_involution_output.txt` (Part B). The frequency
families below use these exact weights and the digit/parity/slope/Fourier
formulas of `shells.tex`, `arithmetic.tex`, `windows.tex`, and `gaussian.tex`
with small toy parameters; they are **small valid-form surrogates**, not
instances derived from an actual 256-bit curve.

### 3.2 F1: ordinary-theta one-coordinate digit family (`s=3`)

Small surrogate parameters: `A_rad=2`, `B=5`, `g=1`; one coordinate
`l=v+2w+5z`, variables `(v,w,z)`; level-0 shell
`J_0=v^2+w^2` with `h=1` table `(1,1)`, `m_0=1`; top ball `J_1=z^2` with
constant table `[1,1,1]`, `m_1=2`; number of tables `h_tables=2`; periods
`L_0'=8*2*(1+1)=32`, `L_1'=8*2*(2+1)=48`; `ell=5`, `P_f=2`,
`G=2[J_0/2+J_1/3]`; phase basis `E_theta=T_l+2l` (integer-valued),
`J_0`, `J_1`, frequencies `(t_f in 0..3, b_0 in 0..31, b_1 in 0..47)`.

Exact outcome:

* frequency groups **6,144**; nonzero outer Fourier weight groups **4,608**
  (aux DFT has 3/4 nonzero; table axes all nonzero); total outer L1 weight
  `6.254410e+03`;
* candidates total `13`; `G`-symmetric with integral `t`: `9`; amplitude
  invariant (no intervals): `9`;
* literal phase-half candidate checks across all 6,144 groups: **0 passes**;
  every one of `9` candidates on all `6,144` groups hits the origin
  obstruction (`origin_zero` flag: `55,296` tuple-candidate hits = `9*6144`);
* vanishing groups **0/6,144 (0.0000%)**, L1-weight fraction **0.000000%**.

Structural reason: `G` is homogeneous (`b=0`) in the un-parity-substituted
ordinary theta coordinates, so every `G`-symmetry has `t=0`; then
`P(phi(0))-P(0)=0`, while (1.3) at `z=0` would require `0 == 1/2 mod 1`.
No interval is present here, so amplitude cannot break anything; there is
simply no nontrivial translation and no origin cancellation.

### 3.3 F2: first-difference quotient digit family with actual interval (`s=8`, surrogate)

Small surrogate for the `nu=0` first-difference piece of `shells.tex`:
coordinates `L` (`m_L=g=1`) and `w` (`m_w=2g=2`), `A_rad=2,B=5,g=1`;
old digits `v_L,w_L,z_L` and `v_{w,0},w_{w,0},v_{w,1},w_{w,1},z_w`.
The odd-`L` parity substitution of `shells.tex` is applied:
\[
 v_L=1+2u-z_L,\qquad L=v_L+2w_L+5z_L=1+2u+2w_L+4z_L .
\]
Variables are `(u,w_L,z_L,v_{w0},w_{w0},v_{w1},w_{w1},z_w)`; `s=8`.
Tables: level-0 2-coordinate shell `h=2` weights `(1,0,1)` (`c_0=1,c_2=1`),
`m_0=2`; level-1 1-coordinate shell `h=1` weights `(1,1)`, `m_1=1`; top
ball `J_2=z_L^2+z_w^2` constant table `m_2=0` (toy top bound `V_*=0`, so
`z_L=z_w=0` on support). Periods
`L'=(8*3*3, 8*3*2, 8*3*1)=(72,48,24)`, `ell=5`, `P_f=2`. Phase basis:
`E_theta=T_l+2l` with `l=1+u+w_L+2z_L`, plus `J_0,J_1,J_2`. Actual affine
slope interval from the first-difference side `H_0-H_{lambda_0}`:
\[
 k(z)=w-3l\ge 0
\]
(integral affine after parity substitution; this is the finite half-line
indicator kept as an interval on all frequencies).

Exact outcomes:

* frequency groups `4*72*48*24 = 331,776`; nonzero outer weight groups
  `3*72*48*24 = 248,832`; total outer L1 weight `6.230945e+03`;
* candidates `93`; `G`-symmetric with integral `t`: **31** (the parity
  substitution introduces linear terms in `G`, so some centres can be
  nonzero); **interval-invariant candidates: 0**;
* the 31 `G`-symmetric candidates have only **2** with nonzero integral `t`:
  `paired_refl_0_2` with `t=(-1,0,0,0,0,0,0,0)` and `global_neg` with the same
  `t`; all others have `t=0`;
* **without interval** (control): `global_neg` satisfies the exact half-shift
  phase condition iff the auxiliary frequency `t_f` is odd (`t_f in {1,3}`):
  **165,888 candidate-freq passes**, **165,888/331,776 = 50.0000%** of groups
  vanish, L1-weight fraction **38.742589%**; `paired_refl_0_2` passes zero;
* **with the actual interval**: phase-half passes **0**, vanishing groups
  **0/331,776 (0.0000%)**, L1-weight fraction **0.000000%**. The interval
  `k>=0` is not invariant under any of the 31 candidates; all are killed at
  the amplitude test. Sample checks: `single_refl_0` fails `G/centre`,
  `single_refl_1` passes `G` but interval false, etc.

**Interpretation.** This is the clearest warning against testing only
`Q`/phase symmetries: parity substitution creates a genuine non-homogeneous
`G` with half-integer centre and a 50%-of-groups parity selection rule on
`t_f`, but the actual cone/slope interval is exactly what destroys it. The
same phenomenon is why the amplitude/intervals must be carried through every
symbolic check.

### 3.4 F3: `windows.tex` smoothed endpoint family (`s=1`, linear Gaussian term)

Small surrogate instance of the half-integer Fourier expansion (2.34) in
`windows.tex`: interval `[2,3)` (`L=1`, `a=2`, endpoint `e=beta=a-1/2=3/2`,
scale `sigma=L=1`), `eps=2`, `D=8`, `R=1`, `J=8` (`j=-8..7`,
`r_j=2j+1=-15..15`), `P'=3` (`k=0,1,2`), original Gaussian `G_0=4z^2`,
original rational phase `Q_orig=(7/16)z`, and endpoint choices
`X=x=z-3/2` or `X=x/2`. The total Gaussian is
\[
 G(z)=4z^2+2(z-3/2)^2=6z^2-6z+\tfrac92=6(z-\tfrac12)^2+3,
\]
which is symmetric about `z=1/2`; the candidate `phi(z)=1-z` (`U=-1,t=1`)
has exact `G`-invariance.

Exact outcomes:

* `X=x`: vanishing `j in {-8,0}` -> **6/48 groups (12.5000%)** (3 `k` values
  each), L1-weight fraction **31.247871%** (outer magnitude proportional to
  `e^{-pi r_j^2/(4D^2)}/|r_j|`; the `r=1` term dominates);
* `X=x/2`: vanishing **0/48 (0%)**, weight `0%`;
* combined `X` choices: **6/96 groups (6.2500%)**, L1-weight fraction
  **15.623935%**;
* high-precision controls (70 dps, `z=-12..12`): vanishing `X=x,j=0` gives
  `|sum|=6.553e-78`; `X=x,j=-8` gives `4.055e-77`; nonzero controls
  `X=x,j=1` gives `5.549e-07`, `X=x/2,j=0` gives `1.421e-07`;
* generic non-centred control `G_0=3z^2`: no candidate passes; largest
  candidate reason `center_not_integral`; vanishing fraction 0.

The selection rule here is a sparse congruence on the half-integer Fourier
index `j` when the smoothed Gaussian centre happens to land exactly at
`1/2` (from the chosen rational `G_0` and endpoint). It is a genuine exact
cancellation of frequency sums, but it lives in the **analytic smoothing /
half-integer Fourier stage** with a linear Gaussian term, not in the
homogeneous top-level (2.24) frequency sum; generic rational data do not put
the centre at `1/2` and the fraction is zero. It is closest to the known
half-translate theta characteristic phenomenon.

### 3.5 `gaussian.tex` half-translate linear-phase family (known theta characteristics)

From `gaussian.tex` eq. (lattice),
`T(G,I,c,xi)=sum_{z in Z^s} exp(-pi ||z+c||_G^2) e(xi^T(z+c))`, with
`c=(1/2,...,1/2)` half translates. Tested on the rational frequency grid
`xi_i=m_i/4`, `m_i=-4..4`:

* `s=1`, `G=1`, `c=1/2`: vanishing `m in {-2,2}` -> **2/9**; selection rule
  `2xi in Z` and `-2xi c == 1/2 mod1`.
* `s=2`, `G=I` (diagonal), `c=(1/2,1/2)`: **32/81**; exactly union of
  single-coordinate odd-characteristic conditions (each coordinate: 2 of 9
  `m` values trigger a factor-zero; union `18+18-4=32`).
* `s=2`, coupled `G=[[1,1/2],[1/2,1]]`: **12/81**; exactly the global
  odd-characteristic rule `r_1+r_2` odd for `m_i=2r_i` (even `r` count 3,
  odd count 2 -> `2*3*2=12`).
* Numeric controls: `xi=(1/2,0)` (odd) `|sum|=9.597e-44`; `xi=(1/2,1/2)`
  (even) `|sum|=7.078e-01`.

These are the already-known half-translate / theta characteristic zeros: the
involution `z -> -z-2c` in `z` coordinates (or `x -> -x` in `x=z+c`) cancels
odd characteristics. They are not a new family-level selection rule; the
`gaussian.tex` linear-phase routine already handles halves/translates in its
table values.

### 3.6 Raw table / parity amplitude controls

* Using `Q=z^2-z`, `P=z/2`, `phi=1-z`, `A=(-1)^z` (parity sign kept in the
  amplitude instead of folded into `P`): the combined remainder is `0`, not
  `1/2`; sum is **2.003735** (nonzero), while a naive phase-only detector
  reports vanish. This is an explicit false-cancellation warning.
* With `P=0`, `A=(-1)^z`: amplitude sign character supplies the `1/2`, sum
  **5.607e-52** (pairs).
* Table cutoff `J=z^2<=2`, `P=z/2`, `Q=z^2-z`: `J(phi(z)) != J(z)` on support
  (`table_inv=False`), sum over `z=-1,0,1` = **0.001867**; symmetric shifted
  table `J=(2z-1)^2<=1` gives `table_inv=True, vanish=True`.
* Example-6.2 table weight `A=c_R` on `(v,w)` with `Q=v^2+w^2`, `P=0`:
  all `5` restricted candidates preserve `Q` and the table function, but
  **0** vanish (homogeneous `t=0`, origin phase obstruction). Negative table
  entry `c_2=-15` does not generate a phase character.

### 3.7 Known `nu=0` theta pairing is outside the restricted list

The paper's `(2.8)`/`shells.tex` `nu=0` pairing
\[
 (l,k)\longmapsto (1-l,\; k+b(2l-1))
\]
has matrix
\[
 U=\begin{pmatrix}-1&0\\ 2b&1\end{pmatrix},\qquad t=(1,-b),\qquad \det U=-1,\ U^2=I,
\]
preserves `T_l`, `w=bl+k`, and flips `(-1)^l`; the script verifies exact
pairing on 169 sample pairs for `b=3`. For `b != 0` this is **not** a signed
permutation (row 1 has entries `2b` and `1`), so the restricted `O(s^2)`
detector does not cover it. It is already applied in `shells.tex` before the
evaluator; expanding the candidate set to all unimodular involutions would
require general lattice/isometry enumeration, which is explicitly excluded.

---

## 4. Cost accounting, precision, and false-cancellation risks

### 4.1 Per-group cost of the restricted check

* **Candidates:** `N_cand = s + 3 C(s,2) + 1 = (3s^2-s+2)/2 = O(s^2)` raw
  (unique values: `1,5,13,23,36,93,377,1927,6113` for
  `s=1,2,3,4,5,8,16,36,64`).
* **Setup per group:** extract `A,b` from `Q` and invert/factor `A` once:
  `O(s^3)` rational operations; store inverse `O(s^2)` entries.
* **Per candidate:** signed-permutation `Q` quadratic-form check is sparse
  (`O(s^2)` coefficient comparisons); solve `t=(1/2)A^{-1}(Ub-b)` with the
  precomputed inverse is `O(s^2)` rational operations in general (for diagonal
  `A` in actual homogeneous digit families it is `O(s)`; early rejection on
  `U^T A U != A` or non-integral `t` is cheaper). Phase difference has at most
  `1+s+s+C(s,2)=O(s^2)` coefficients, checked by `O(s^2)` exact integer
  congruences using a common denominator. Interval matching is `O(d^2)`
  affine comparisons (or `O(d)` when intervals are individually matched);
  table checks `O(h_tab s^2)`.
* **Total:** `O(s^4)` field operations per group worst case (more precisely
  `O(s^2)` candidates x `O(s^2)` coefficient word ops), `O(s^3)` for diagonal
  homogeneous `G`, plus `O(s^2)` memory for one active candidate and
  sparse `O(s^2)` candidate data (or `O(s^4)` if full dense matrices are
  stored). Rational bit lengths are polynomial in input/precision because
  denominators are products of input periods/auxiliary prime; exact integer
  arithmetic avoids any floating-point precision allocation.
* **Toy runtime:** the entire deterministic script including all 6,144 + full
  331,776-group literal loops, exact finite checks and 70-digit controls is
  **4.5 s**. The candidate-check overhead is polynomial and negligible
  asymptotically compared with one `s`-dimensional interval/Gaussian call
  (`2^{O(r)} poly(N,P)` in Theorem A.1 / Theorem 9.1), but it is paid on
  **every** frequency group.

### 4.2 Savings condition and precision avoided

If a fraction `f_w` of groups (weighted by outer Fourier L1 weights / actual
evaluation cost) vanish, the per-group net benefit is
\[
 \Delta C = f_w\, C_{\rm eval} - C_{\rm check},
\tag{4.1}
\]
so a saving requires `f_w > C_check/C_eval`. In the tested actual-form groups
`f_w=0` (F1, F2 with real intervals), so running the check is pure overhead;
in F2's interval-dropped control `f_w=0.3874` but that is an artifact of
dropping the true amplitude. In F3's centre-aligned smoothed surrogate
`f_w=0.1562` combined, but generic data have `f_w=0` (centre not
half-integer). When a group is certified zero, one skips the unrestricted
Gaussian/interval evaluation and its absolute-error budget (`2^{-P}` rounding,
precision allocation, lattice tables for that frequency); outer Fourier table
weights still have to be scanned to enumerate frequencies unless the
selection rule is frequency-independent. Detecting zero symbolically requires
no numerical precision beyond exact input rationals, so **no precision is
spent on eliminated terms**, but the `O(s^4)` exact check is paid on
non-eliminated terms as well.

### 4.3 Risks of false cancellations (all must be guarded)

1. **Ignoring parity/table sign character.** E5: `P=z/2,A=(-1)^z` has phase
   remainder `1/2` but amplitude sign doubles it to `0`; naive test reports
   vanish on a sum of size `2.003735`. Parity signs from `arithmetic.tex`
   `(ell-1)sigma(z)/2` must be included in `P` or as amplitude `theta` in
   (1.4).
2. **Dropping interval/domain indicators.** F2 gives 50% false-looking
   cancellation without `k>=0`; the actual interval kills all candidates.
   Fourier expansion of tables must be done before checking the final
   summand amplitude (which has only intervals); table signs/weights enter
   outer coefficients, not the inner interval summand.
3. **Non-invariant truncation / tail leakage.** E1 non-invariant box residual
   `e^{-6pi}`; exact cancellation requires the truncation/support itself to
   be invariant. Smoothing/analytic errors are additive and do not cancel.
4. **Wrong modulo-1 coefficient test.** Checking monomial coefficients mod 1
   instead of integer-valued finite differences (1.5) fails on `z(z-1)/2`
   style phases; use exact finite-difference basis.
5. **Domain-only cancellation.** A polynomial difference can be `1/2 mod1`
   on a thin parity coset/single slice but not on `Z^s`; global (1.5) is
   sufficient, not necessary. Exact support checks are required for narrow
   tables/parity-restricted sums.
6. **Numerical phase rounding / near-half tests.** Use exact rational
   congruences; floating `frac` tests can misclassify when denominators are
   large or near `1/2`.
7. **General lattice automorphisms.** The `O(s^2)` candidate list misses
   non-signed-permutation involutions (e.g. the `nu=0` shear
   `U=[[-1,0],[6,1]]`); do not infer "no involution" for the full lattice from
   the restricted negative result, and do not run general automorphism
   enumeration per frequency.

### 4.4 Stopping rule (triggered)

Stop this direction as a leading-constant or practical cost lever:

1. In genuine interval-enforced frequency groups (`F1`, `F2`) the weighted
   vanishing fraction is **0%**; every positive case found requires either
   dropping the amplitude/interval (`F2` control, false for the true sum) or
   special linear-Gaussian centre alignment (`F3`, generic control 0), or is
   the already-known half-translate odd-theta-characteristic rule
   (`gaussian.tex`, `A4`).
2. The only family-level selection rule observed without an interval (F2:
   `global_neg` iff `t_f` odd) is destroyed by the actual slope interval;
   no new structural selection rule survives on entire frequency families.
3. The paper's existing `nu=0` theta reflection is outside the restricted
   list and already used; conjugate frequency pairing `b <-> -b` relates
   complex-conjugate sums rather than making an individual interval sum zero.
4. Therefore the surviving exact symmetries are only already-known
   conjugate-pairing/theta-period/half-translate characteristic symmetries,
   matching the Idea 19 stopping condition. Keep the exact symbolic test only
   as an optional safety check / micro-optimization for specially centred
   half-translate smoothing calls; do not claim a leading constant, hidden
   speedup at scale, or any `O(n^(1/3))`/ECDLP improvement.

---

## 5. Reproduction / file list

* `c10_gaussian_involution_toy.py` — deterministic script; run
  `python c10_gaussian_involution_toy.py` (about 4.5 s).
* `c10_gaussian_involution_output.txt` — full transcript including exact
  counts, stage-by-stage candidate counts, weighted fractions, high-precision
  controls, and runtime line.
* `C10_GAUSSIAN_INVOLUTION_OPTION.md` — this report.

No existing file was modified. All arithmetic decisions are exact rational;
all numeric controls use `mpmath` at 50–70 decimal digits. No
`O(n^(1/3))`, practical ECDLP, or subexponential claim is made.
