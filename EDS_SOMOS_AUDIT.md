# Adversarial audit: `EDS_SOMOS_OPTION.md`

**Bottom line:** Pass. I found no sign, normalization, or index error in the core identities. The
quasi-period/subsequence calculation gives no hidden independent equation: `Phi = A_Q^2/q_Q^n` is
identically `1`, and `q_Q` is an even rational function of the public coordinate `x(Q)`. The toy
output reproduces exactly (apart from timings), and independent division-polynomial calculations
confirm the important identities beyond what the toy directly evaluates. The negative verdict is
justified **for the natural EDS/quasi-period/subsequence approach and as a statement that no
sub-rho mechanism was found**; it is not a general impossibility proof. Corrections below are
wording/scope caveats, not substantive math errors.

## Verified

- **Core EDS identities.** `W_1,...,W_4` match the standard division polynomials `psi_m(P)`.
  Ward's recurrence
  `W_{m+2}W_{m-2}=W_2^2 W_{m+1}W_{m-1}-W_3W_1W_m^2` has the correct signs/indexing.
  The formulas for `x([m]P)`, `y([m]P)=W_{2m}/(2W_m^4)`, the zero locus (positive `m`),
  division-polynomial composition `W_m(Q)=W_{km}(G)/W_k(G)^{m^2}`, and `W_{-m}=-W_m` are correct.
- **Quasi-period.** With `q=W_{n+2}/(W_2 W_{n+1})` and `A=W_{n+1}/q`, all signs and indices check:
  `q^2=-W_{n+1}/W_{n-1}`, `A^2=-W_{n+1}W_{n-1}`, `A^2=q^n`, and
  `W_{m+n}=A q^m W_m`. Iterating the shift gives a period dividing `2n ord(q)` (not necessarily equal),
  hence the proved bound `2n ord(q) <= 2n(p-1)`.
- **Subsequence constants for `Q=kG`.** Using
  `W_{a+rn}=A^r q^{r a+n r(r-1)/2}W_a` with `(a,r)=(2k,k)` and `(k,k)` gives exactly
  `q_Q=q^{k^2}/W_k(G)^{2n}` and `A_Q=A^k q^{n k(k-1)/2}/W_k(G)^{n^2}`.
  Hence
  `A_Q^2/q_Q^n = (A^2/q^n)^k = 1` identically. More generally, a monomial
  `A_Q^a q_Q^b` has `W_k(G)`-exponent `-n(an+2b)`; cancellation with `n` odd forces
  `a=2r, b=-nr`, so the monomial is `Phi^r=1`. No hidden scale-invariant character remains.
- **`q_Q` is public information.** For odd `n`, `psi_{n+1}` has a `2y` factor, `psi_{n+2}` is a
  polynomial in `x`, and the `y^2` cancels, so `q_Q in F_p(x_Q)` wherever defined; in particular
  `q_Q(-k)=q_Q(k)` and `q_Q^2` is x-only. `A_Q` is odd in `y` (`A_Q(-k)=-A_Q(k)`) and is still a
  rational function of the public point `Q`. No independent equation beyond `Q=kG` is introduced.
- **Fixture/output audit.** Re-ran `eds_somos_toy.py`: exit 0, total `1.704 s` (recorded: `1.721 s`).
  After masking timing decimals, stdout is **identical** to `eds_somos_output.txt` (stored as
  UTF-16LE). Checked counts include:
  - Ward: `103, 223, 1009, 2035, 3015, 3913`; quasi-period/x formula: `n-1` on every fixture;
    y formula: `106, 226` all-`m` checks and `8` sample checks on each larger fixture.
  - zero locus and `[n]G=O` pass on all six; subsequence `35/35` on each with wrong-index control
    false; `Phi=1` on `106/106, 226/226, 1012/1012`.
  - BM (with matching random controls): `d(W)=[27,57,253,500,500,500]` at
    `L=[53,113,506,1000,1000,1000]`, `ceil(L/2)` in every case; positive controls `1,3`.
  - T101/T211/T1009: distinct `q_Q = 35,65,323`; distinct `q_Q^2 = 23,65,224`; x-orbits
    `53,113,506`; maximum `q_Q^2` fiber `10,12,14`; multiplicativity failures
    `353/361, 351/361, 359/361`; symmetry `q_Q(k)=q_Q(-k)` true.
- **Independent check (not using the script's Ward generator).** I evaluated standard division
  polynomials via the doubling recurrences for all six fixtures through `6n`, and directly checked:
  (i) `psi_m(P)` matches Ward initial terms; (ii) zeros are exactly `n|m` through `6n`;
  (iii) `psi_{m+n}=A q^m psi_m` directly for every `m<3n`; (iv) `x` and `y` formulas for every
  `m<n`; and (v) on all `k<n` of T101/T211/T1009, both closed forms for `q_Q, A_Q`, the subsequence
  identity for `m=1..6`, and `A_Q^2=q_Q^n`. All passed in `~0.6 s`.

## Errors, corrections, and missing caveats

1. **No substantive formula errors found.** In particular, the exponents in `q_Q, A_Q`, the sign
   in `q^2=-W_{n+1}/W_{n-1}`, and the `W_2=2y` normalization are all consistent.
2. **Quasi-period verification in the script is partly circular for `k>2`.** For `k=1,2` the script
   uses prefix terms; for larger `k`, `w_nk` is computed as `C W_k^2/W_{n-k}` from the Ward product
   identity and then compared with `A q^k W_k`. That is valid algebra, but is not an independent
   generation of `W_{n+k}`. The independent `psi_m` check above verifies it directly. Also the script
   checks Ward only for `m=3..n-2`, omitting the two valid boundary cases `m=n-1,n`.
3. **"Only multiplicative invariant" needs its qualifier.** It is true for scale-invariant
   monomials (and hence for rational functions built from `A_Q,q_Q` that cancel `W_k`), not a claim
   that arbitrary non-monomial functions of `(A_Q,q_Q)` are constant. The precise statement is:
   `A_Q^2=q_Q^n`, so all such functions reduce to functions of the single public quantity `q_Q`.
4. **Overbroad wording in §3.** "Any scale-invariant combination of EDS terms is already the group
   law" is too broad: normalized EDS combinations give rational functions of the public point `Q`
   (often higher-degree functions of `x(Q)`), not necessarily just `x(Q)-x(mQ)`. Likewise "any
   non-scale-invariant extraction contains `W_k(G)`" should be read informally; the rigorous point
   is that it is a rational function of `kG` and/or the secret-index term `W_k(G)`, with no known
   inversion shortcut. The conclusion of no new independent equation is unaffected.
5. **A `q_Q` lookup table is possible but does not help asymptotically.** The document says a table
   of `W_m` values is not directly hashable from `Q`; true, but one could precompute
   `q_Q(k)` for all `k` and key by `q_Q(Q)`. This costs `Theta(n)` preprocessing time and memory,
   returns a candidate bucket (at least the `k,-k` pair, plus extra collisions: max `q_Q^2` fibers
   `10,12,14` in the toy), and still needs candidate verification. It is a slightly compressed
   full table, not sub-rho or `O(n^{1/3})` total time, and it does not alter the negative verdict.
6. **Heuristic wording.** "Generically `ord(q)` is of order `p`" should read "has magnitude about
   `p` (indeed `ord(q) | p-1`, typically near `p-1`)"; `Theta(np)` period and `d(W)~L/2` are
   heuristic/empirical, not theorems. The proved statement is only the period bound.
7. **Scope conditions.** `p>5` (indeed fixtures have `p>=101`), `n` odd prime, `n∤k`, positive `m`,
   and `p∤n` keep all denominators nonzero; `q_Q in F_p(x_Q)` uses `n` odd and `p` odd. The
   all-`k` character check covers only T101/T211/T1009, and all-`m` `y`-checks only T101/T211; the
   document largely says this, but the headings should not be read as covering all six uniformly.
   The fixture tests verify `G` has order `n`; Hasse then forces `#E(F_p)=n` (script does not enumerate
   the group, but independent discriminant checks pass for all six).
8. **Scope of the negative result.** The toy uses `O(L)` prefix generation per point, `O(n^2)` total
   field work for the all-`k` validation on three fixtures, and `O(L^2)` BM on `L<=1000`; it contains
   no discrete-log solver, no factor base/precomputation pipeline, no relation collection, no linear
   algebra, and no per-target BSGS-style search. That supports "no mechanism found / natural
   invariants collapse", not "no nonlinear EDS algorithm can exist". The document explicitly
   acknowledges the latter limitation, which is the right scope.

## Proved vs heuristic vs empirical

- **Proved (standard theorems, algebraically checked):** Ward/Somos-4; zero locus; `x,y` formulas;
  subsequence composition; quasi-period `(A,q)` and `A^2=q^n`; period bound; `q_Q,A_Q` formulas;
  `Phi=1` identically; `q_Q` x-only/even; `gcd(n,p-1)=1` under the stated prime/Hasse conditions.
- **Heuristic/empirical:** `ord(q)~p`, period `Theta(np)`, BM linear complexity matching random
  prefixes, distinct-value/collision counts and multiplicative-failure counts (the last are also
  forced in spirit by `q_Q` being even and `gcd(n,p-1)=1`), and the absence of a faster inversion
  method for `q_Q(x)`.
- **Verdict:** Negative is justified as scoped. The natural `(A_Q,q_Q)` invariant is provably
  trivial, `q_Q` is public-coordinate data, and no sub-rho/index-calculus/relation/LA/per-target
  mechanism is present. The toy successfully falsifies the proposed low-complexity and character
  shortcuts on its six fixtures; broader impossibility claims remain outside what is proved.
