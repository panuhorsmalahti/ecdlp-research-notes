# Adversarial audit: Deuring / endomorphism / class-group toy

Audited (read-only):

- `deuring_endomorphism_classgroup_toy.py`
- `deuring_endomorphism_classgroup_output.txt`
- `DEURING_ENDOMORPHISM_CLASSGROUP_TOY.md`

Method: read-only review; clean rerun; independent tiny checks with separate EC arithmetic, Legendre point counts, alternate reduced-form enumeration, and the Dirichlet/order class-number formula. No existing file was modified.

## Bottom line

**PASS with minor prose corrections. No conclusion-changing mathematical or computational error was found.** All fixture numbers, class numbers, the CM scalar, the obstruction argument, and the scope statements check out. The corrections below concern overclaims/imprecision in the write-up, not the negative conclusion.

## Verified items

### Fixture data and class numbers

Clean rerun: exit 0, about 2.1 s, output matches `deuring_endomorphism_classgroup_output.txt` byte-for-byte.

Independent checks confirmed all values below (point counts via Legendre sums, `G` on curve, `[n]G = O`; discriminants; independent class numbers via `h(D)=h(D_K) f prod_{q|f}(1-chi(q)/q)/[O_K^*:O^*]` with `h(D_K)` from the Dirichlet character sum, plus a separate reduced-form enumeration):

| fixture | p | n | t | D | D_K | f | h(D) | h(D_K) | h<n |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:--:|
| T101 | 101 | 107 | -5 | -379 | -379 | 1 | 3 | 3 | yes |
| T211 | 211 | 227 | -15 | -619 | -619 | 1 | 5 | 5 | yes |
| T1009 | 1009 | 1013 | -3 | -4027 | -4027 | 1 | 9 | 9 | yes |
| J0_67 | 67 | 79 | -11 | -147 | -3 | 7 | 2 | 1 | yes |

`p` and `n` are prime in all four cases; `G` lies on the stated curve and has order `n` in each case. `T101/T211/T1009` have fundamental `D` (`f=1`), so `h(D)=h(D_K)` and `D=f^2 D_K` holds trivially. `h(-147)=2` is correct, not 6: the unit index `[O_K^*:O^*]=3` for `D_K=-3` is included (reduced forms `(1,1,37)`, `(3,3,13)`).

Random trace controls (all 15 in the saved output) were rechecked independently: all traces are odd and inside the Hasse interval, all `D'=t'^2-4p` are valid negative order discriminants, and all independent class numbers match the output:

- T101: `h = 4,3,2,4,3` — max 4 < 107.
- T211: `h = 6,6,6,2,5` — max 6 < 227 (the trace `3`/`D'=-835` entry appears twice).
- T1009: `h = 20,8,9,6,20` — max 20 < 1013 (the `+/-5` entries share `D'=-4011`).

So every stated `h<n` holds; in the sampled controls every `D'` also happens to be fundamental, though the code does not rely on that.

### `pi = identity` and `(u+v pi)P = [u+v]P`

The mathematical claim is correct: Frobenius fixes every `E(F_p)` point, and for `alpha = u+v*pi in Z[pi]`, `alpha` acts on `E(F_p)` as `[u+v]` because `pi=1` there. The code's checks pass. Two caveats: `pow(x,p,p)==x` is automatic for integer representatives of `F_p` coordinates (so `pi_ok` is vacuous), and `(u+v*pi)P=[u+v]P` is then a group-law tautology; these are sanity checks, not evidence for the theoretical statement. Also the code computes with variables `u,v` but prints the label `(a+b*pi)P=[a+b]P`, colliding with the curve coefficients `a,b`; the MD uses the clearer `u,v` notation.

For T101/T211/T1009, `D` is fundamental, so `Z[pi] subseteq End(E) subseteq O_K = Z[pi]` forces `End(E)=Z[pi]` on every curve of that trace; the "generic" equality is actually forced for these fixtures. In general `End(E)` is some order between `Z[pi]` and `O_K`; only the CM curve is strictly larger.

### CM control `J0_67`

All verified:

- `E: y^2 = x^3 + 7` over `F_67` has 79 points, `G=(2,22)` lies on it, and `E(F_67) ~= Z/79` is cyclic.
- `t = 67+1-79 = -11`, `D = 121-268 = -147`, `D_K=-3`, `f=7`, `h(D)=2`, `h(D_K)=1`.
- Roots of `w^2+w+1=0 mod 67` are `29` and `37=29^2`; `omega=29` is correct.
- With `zeta(x,y)=(29x,y)`, `zeta(G) = (58,22) = [23]G`; the other root mod 79 is `55`, and `[55]G=(7,22)=zeta^2(G)`. Both roots satisfy `L^2+L+1=0 mod 79`, `23*55=1 mod 79`, `23^2=55`, and `[23]P=zeta(P)` was checked for all 79 points of `E(F_67)`.
- There is no sign/coset error: `p=67 == 1 mod 3`, so `zeta` is defined over `F_67` and acts on the cyclic group directly. The two roots `23` and `55` correspond to `zeta` and `zeta^2=zeta^{-1}` (equivalently `omega=29` vs `37`), not to an ambiguous sign. Replacing `G` by another generator would not change the scalar `lambda`, since `zeta` is a group homomorphism.
- The conclusion that this is only a known-scalar action (GLV-style constant-factor scalar-multiplication speedup), not a point-DLP transfer, is correct.

### Obstruction, asymptotics, and scope

- `E(F_p)` has prime order `n`, so it is cyclic. Any group homomorphism `E(F_p) -> Cl(O)` has image of order dividing `n`; if `h(O)<n`, the image is trivial. This is valid for any order `O` via `n` prime and `n` not dividing `h(O)`.
- Asymptotically, `|D| <= 4p` and `n = p+1-t >= (sqrt(p)-1)^2`. For every order `O` with `Z[pi] subseteq O subseteq O_K` (conductor `f_O | f`), `h(O) <= f h(D_K) = O(sqrt(|D|) log|D|) = O(sqrt(p) log p)` (using the standard upper bound for `h(D_K)`), hence `h(O)=o(n)` for large `p`. Thus for large `p` no such group homomorphism exists for any possible endomorphism order, not just the two endpoints; finite small cases are checked directly.
- The qualitative Deuring statement is right: the class group acts on curves/isogenies, not on `E(F_p)` points, so it gives no point-DLP transfer.
- Scope check passes: this is a finite obstruction/toy, not an ECDLP algorithm; there is no preprocessing, linear algebra, or per-target solver, no DLP solver, no non-homomorphic reduction, and no sub-rho or `n^{1/3}` algorithm. The limitation about non-homomorphic reductions being open is stated explicitly.

## Errors / corrections (none fatal)

1. **Class-number growth in the code docstring is overstated.** Line 8 says `h(D) ~ sqrt(|D|) = Theta(sqrt(p))`. This is false as a general claim, especially for nonfundamental `D` (e.g. `D=-147` has `h=2` while `sqrt(147)~12.1`). Replace with the proved upper bound `h(D)=O(sqrt(|D|) log|D|)`; for fundamental discriminants `h(D)=|D|^{1/2+o(1)}` (Siegel lower bound is ineffective), and for `D=f^2 D_K` use `h(D) <= f h(D_K)`. The MD's upper-bound formulation is the correct one.

2. **Which class group acts on the isogeny class needs precision.** `Cl(O)` of order `h(O)` acts simply transitively on the stratum of curves in the isogeny class with `End(E') ~= O`; it does not act transitively on the whole isogeny class when `f>1`. In particular, for `J0_67`, `End(E)=O_K` (disc `-3`, `h(D_K)=1`), so the acting class group on `E`'s stratum is `Cl(D_K)` of order 1; `h(D)=h(-147)=2` is the class number of the suborder `Z[pi]`, which acts on the `End=Z[pi]` stratum. Both are `<n`, and the code's `max(h,hK)` bound is safe, but the prose should not suggest `Cl(D)` of order `h(D)` is always the acting group, and "freely on the set of curves in the ordinary isogeny class" should read "simply transitively on the curves with the relevant endomorphism ring `O`". In the three main fixtures `D` is fundamental so `O=O_K=Z[pi]` and `h(D)=h(D_K)`; the distinction only bites in `J0_67` and in general nonfundamental cases.

3. **Toy scan cost is misstated.** The code docstring and MD say the class-number scan costs `O(sqrt(|D|) log p)` reduced-form checks. As implemented, `reduced_forms` loops over `a <= sqrt(|D|/3)` and, for each `a`, over `b in [-a,a]`, so it performs `Theta(|D|)` candidate checks (e.g. about 1368 iterations for `D=-4027`), not `O(sqrt(|D|) log p)`. Class-number output is unaffected, and this is still tiny for the toy; the cost statement should be corrected (or `reduced_forms` replaced by a genuinely faster enumeration).

4. **Hypothetical rho cost exponent.** MD line 51 says a generic rho in `Cl(O)` "would cost `h^{1/2}=O(p^{1/4})`". From `h=O(sqrt(p) log p)` one gets `h^{1/2}=O(p^{1/4} sqrt(log p))=p^{1/4+o(1)}`, not `O(p^{1/4})`. This is hypothetical and generic-group reasoning only; it is not an established attack or a hardness claim.

5. **Minor wording/code-test issues.** (a) "random odd traces near `t`" in the code docstring is inaccurate: controls are sampled from odd traces in the Hasse interval, not near `t` specifically; duplicates reduce the effective variety. (b) The `J0_67` print line checks `h(D_K)<n` but not `h(D)<n` explicitly (both are true: 1,2 < 79). (c) `fundamental_and_conductor` is written only for odd `D == 1 mod 4`; that is valid for all uses here (`p` odd, `n` odd prime implies `t` odd), but it is not a general discriminant routine. (d) The `pi` test and `(u+v*pi)` check are tautological sanity checks as noted above.

## Proved vs empirical vs heuristic/open

- **Proved / classical:** trace-discriminant identities, order decomposition `D=f^2 D_K`, reduced primitive form bijection with `Cl(D)`, the class-number formula and upper bound, cyclicness/order obstruction, `pi=1` on `E(F_p)`, the order sandwich `Z[pi] subseteq End(E) subseteq O_K`, the ordinary Deuring/Waterhouse action on curves/isogenies, CM scalar action and GLV constant-factor speedup, and `h(O)=O(sqrt(p) log p)=o(n)` for all intermediate orders. The finite fixture/control numbers are computationally verified.
- **Empirical only:** the 15 random trace controls and the 10 random point checks per fixture. They illustrate and support the bound/identity; they are not a proof of the asymptotic statement.
- **Heuristic / open / not established:** the generic `h^{1/2}` rho cost for a class group is generic-group reasoning (and class-group DLP has subexponential methods in `log|D|`); no non-homomorphic reduction from point DLP to isogeny/class-group data is known or ruled out here. "No sub-rho or `n^{1/3}` algorithm follows" is a scope statement about this obstruction, not a universal lower bound on all ECDLP algorithms.

## Summary

The toy and its note are mathematically sound on every numerical and structural check: fixture/class-number values, `h<n`, CM scalar `lambda=23` (other root `55`), the group-order obstruction, and the scope limits all hold. No computational error or conclusion-changing flaw was found. Recommended non-blocking fixes are to replace the `h(D) ~ Theta(sqrt|D|)` claim by the standard upper bound, clarify `Cl(O)` vs `Cl(O_K)` and the `J0_67` stratum, correct the stated scan complexity to `Theta(|D|)` for the actual loops, fix `O(p^{1/4})` to `O(p^{1/4} sqrt(log p))`, and clean up the `a,b`/`u,v` notation and vacuous `pi` check description.
