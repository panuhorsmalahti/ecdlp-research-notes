# C12-30 - Audit: exclude affine cancellation by short orbits

**Date:** 17 December 2026.  
**Task:** `CODEX_NEXT_IDEAS_12.md`, Idea 30 ("Audit - exclude affine cancellation by short orbits").  
**Predecessors used:** `C11_FINITE_ORDER_CANCELLATION_OPTION.md`, `c11_finite_order_cancellation_toy.py/output`, and the finite-order orbit-character theorem of C11-29. This audit independently checks the short-orbit rejection prefilter; it does not replace C11-29's phase-remainder detector.

**Deliverables (only these three new files):**
- `C12_SHORT_ORBIT_CANCELLATION_AUDIT_OPTION.md` (this note)
- `c12_short_orbit_cancellation_toy.py` (deterministic Python 3 standard-library script, exact integer arithmetic)
- `c12_short_orbit_cancellation_output.txt` (saved transcript)

**Reproduction:**
```text
python c12_short_orbit_cancellation_toy.py > c12_short_orbit_cancellation_output.txt
```
Recorded run: **192 checks passed, 0 failed**, internal runtime **0.001 s**. The script is standalone, deterministic, and uses no third-party package.

**Claim labels:** **PROOF/EXACT** = orbit-length condition, integer SNF solution cosets, and certificate verification; **TOY** = small exact lattice actions and finite invariant supports. No ordinary prime-field ECDLP, practical-runtime, or O(n^(1/3)) claim is made.

---

## 0. Verdict

| Question | Result |
|---|---|
| Is the short-orbit condition exact? | **Yes.** If the phase multiplier has order s, an orbit of length d carrying nonzero constant amplitude contributes zero only when s divides d. If a point has orbit length dividing a proper divisor k of the action order m with s not dividing k, its orbit cannot cancel; a nonzero-amplitude point in that coset is a rejection certificate. |
| How are cosets computed? | Exact Smith normal form of `I - U^k` with tracked unimodular transforms; equation `(I-U^k)z = sum_{i<k} U^i t`. Feasibility requires divisibility of transformed RHS by SNF invariants and zero remainder on zero rows. Particular solution and nullspace columns give the integer affine coset; intersection with the domain is checked against a direct scan. |
| C11-29 fixtures | H3 (order 3, fractional center) passes, 5 orbits of length 3. S4 (order 4) passes, one orbit of length 4. M6 (3D mixed order 6) passes, one orbit of length 6. No short orbits exist for tested s values. |
| Order-6 2D rotation with integer fixed origin | Full invariant support containing origin: **reject** for s=2 and s=6, bad_ks=[1], candidate point (0,0), certificate verified. Clipped invariant support of two 6-orbits excluding origin: **pass** (all orbits length 6). |
| Shifted order-3 integer center | Full support containing integer center: **reject** for s=3, bad_ks=[1], candidate center. Clipped invariant 3-orbit excluding center: **pass**. |
| Cost versus direct phase comparison | Unweighted operation units (optimistic toward SNF): H3 5 vs 15 (prefilter wins); S4 8 vs 4 (direct); M6 44 vs 6 (direct); order-6 full origin early-reject 7 vs 13 (prefilter); order-6 clipped s=6 16 vs 12 (direct), s=2 10 vs 12 (prefilter); shifted order-3 full 7 vs 4 (direct); shifted clipped 6 vs 3 (direct). |
| Repeated metrics | Caching the action/domain table makes per-metric work zero (flag lookup). Order-6 clipped 12-point support: R=1 direct wins (12 vs 16); R>=2 prefilter wins (at R=5, 16 vs 60). Five phase multipliers of orders 2,3,6: cached setup 16 vs 60 direct point checks. |
| Stop rule | **Triggered on tiny single-metric pass cases** S4, M6, order-6 clipped at s=6, and shifted order-3 clipped: feasibility costs more than one direct phase comparison. Retain the prefilter only as an early rejection certificate and as a cached setup for many repeated phase metrics, not as a general standalone saving. |

---

## 1. Exact short-orbit criterion

Let `phi(z) = U z + t` be an integral affine bijection of order m, preserving the support/domain, with constant phase increment c along orbits and multiplier `lambda = exp(2*pi*i*c)` of exact order s > 1. On an orbit of length d the terms form a geometric progression `lambda^0 + ... + lambda^{d-1}`, which vanishes iff `lambda != 1` and `lambda^d = 1`, i.e. iff s divides d. A fixed point or any orbit whose length divides a proper divisor k of m with s not dividing k therefore cannot carry nonzero amplitude.

For such a proper divisor k, `phi^k(z) = z` is equivalent (since `phi^k(z) = U^k z + sum_{i<k} U^i t`) to the integer linear system

\[
  (I - U^k) z = \sum_{i=0}^{k-1} U^i t.
\]

The prefilter:

1. enumerates proper divisors k of m with s not dividing k;
2. solves the integer system by Smith normal form;
3. intersects the affine solution coset with the actual finite support;
4. checks amplitude on candidate points;
5. rejects if any candidate has nonzero amplitude (and verifies its orbit length divides k, hence is not divisible by s).

For the trivial multiplier `s=1` nothing cancels; the audit uses s > 1 only.

---

## 2. Smith normal form and exact coset solver

The script implements integer SNF with tracked unimodular row/column transforms U, V such that `D = U A V`, diagonal positive with divisibility chain, and verifies the identity and divisibility on every call. A standard row/column combination cycles when `a` divides `b` and the extended-gcd coefficients introduce a nonzero entry through the adjacent column/row; the implementation explicitly handles `b % a == 0` by direct row/column elimination, which terminates. A loop guard catches any regression.

Four sanity systems pass:

- `diag(2,3) z = (1,1)`: infeasible;
- `[[1,-1],[0,0]] z = (2,0)`: feasible;
- `diag(1,2) z = (0,1)`: infeasible;
- `[[1,2],[2,4]] z = (3,6)`: feasible, with a free integer parameter.

Given `D = U A V`, the RHS is transformed to `U b`. Feasibility requires `D_ii | (U b)_i` for diagonal rows and `(U b)_i = 0` for zero rows; the particular solution is `z0 = V y0`, and nullspace columns are the remaining columns of V. The script then enumerates the bounded nullspace parameters for the tiny toy domains and asserts the resulting domain intersection equals a direct scan of all domain points (correctness-only check, not charged).

---

## 3. Fixtures and certificates

All domains are finite, small, and (where a full orbit character is claimed) invariant under the action; orbit decompositions were verified.

| Fixture | m | Domain size / orbit lengths | Setup units | Early cost | Direct (1 metric) | Results |
|---|---:|---|---:|---:|---:|---|
| H3 order-3 fractional center | 3 | 15 / five 3-orbits | 5 | 5 | 15 | pass s=3 |
| S4 order-4 | 4 | 4 / one 4-orbit | 8 | 5 (s=2), 8 (s=4) | 4 | pass s=2,4 |
| M6 3D mixed order-6 | 6 | 6 / one 6-orbit | 44 | 34 (s=2), 25 (s=3), 44 (s=6) | 6 | pass s=2,3,6 |
| Order-6 full fixed origin | 6 | 13 / orbit lengths [1,6,6] | 19 | 7 | 13 | **reject** s=2,6; bad_ks=[1], point (0,0) |
| Order-6 clipped no origin | 6 | 12 / [6,6] | 16 | 10 (s=2), 16 (s=6) | 12 | pass s=2,6 |
| Shifted order-3 full center | 3 | 4 / [1,3] | 7 | 7 | 4 | **reject** s=3; bad_ks=[1], center (1,-1) |
| Shifted order-3 clipped | 3 | 3 / one 3-orbit | 6 | 6 | 3 | pass s=3 |

Setup units count one per SNF row/column combination, scan, coset domain check, or amplitude check. They are not weighted by actual big-integer cost, which favors the prefilter (an SNF combination typically costs more than one phase check).

### Rejection certificates

- Order-6 full support: k=1 gives `(I-U6)z = 0`, whose integer solution is exactly the fixed origin (0,0) (det(I-U6)=1). Origin is in the support with amplitude 1. Its orbit length is 1; s=2 and s=6 do not divide 1. Certificate verified; C11-29's claim that every 2D order-6 integral shift has an integral fixed point is consistent with this explicit case.
- Shifted order-3 full support: center c=(1,-1), t=(I-U3)c. k=1 system has the integer solution c, which is in the support with amplitude 1 and orbit length 1; s=3 does not divide 1. Certificate verified.
- Clipped supports remove the fixed center; all remaining points have full orbit length m, so the prefilter passes, and the geometric orbit sum cancels exactly when the phase remainder is nontrivial of order dividing m.
- H3/S4/M6 pass all proper divisors with s not dividing k: no integer solution in the domain, or coset intersection empty. This reproduces the C11-29 orbit-length assertions independently.

---

## 4. Repeated phase metrics and amortization

The short-orbit cosets and domain intersections depend on `(U,t,m,domain,amplitude)` but not on the phase multiplier s. If R phase metrics share the same action/domain, the SNF/coset table is built once and each metric only inspects cached rejection flags for divisors k with s not dividing k.

For the order-6 clipped 12-point support:

| R metrics | Cached prefilter units | Direct point checks (R * 12) | Winner |
|---:|---:|---:|---|
| 1 | 16 | 12 | direct |
| 2 | 16 | 24 | prefilter |
| 5 | 16 | 60 | prefilter |
| 20 | 16 | 240 | prefilter |
| 100 | 16 | 1200 | prefilter |

Explicit five phase multipliers of orders 6, 6, 3, 3, 2 (`c = 1/6, 5/6, 1/3, 2/3, 1/2`) share one cached table of cost 16 vs 5*12 = 60 direct point checks. The crossover in unweighted point-check units is R=2; any real weighting of SNF operations would raise it.

For the full fixed-origin support, early rejection at k=1 costs 7 units vs 13 direct point checks for one metric. This is the favorable regime: a quick fixed-point certificate.

---

## 5. Stop rule and limitations

1. **Exactness:** the short-orbit condition and SNF coset intersection are exact integer arguments; all rejection certificates were independently rechecked by orbit length and amplitude, and all coset intersections were matched against direct domain scans.
2. **Single-metric cost:** on S4 (8 vs 4), M6 (44 vs 6), order-6 clipped at s=6 (16 vs 12), shifted order-3 full (7 vs 4), and shifted order-3 clipped (6 vs 3), the prefilter costs more units than direct phase comparison. The stop rule triggers for these tiny single-metric cases. H3 (5 vs 15), order-6 clipped at s=2 (10 vs 12), and full fixed-origin rejection (7 vs 13) are cheaper.
3. **Repeated metrics:** when many phase multipliers share one metric and domain, the setup amortizes; order-6 clipped crosses at R=2 in point-check units. This is a conditional shared-preprocessing saving, not a per-target or asymptotic win.
4. **No evaluator or ECDLP claim:** the fixtures are 2D/3D integer lattices, not evaluator-frequency families or curves. The audit supports the orbit-length component of C11-29 and supplies an exact rejection prefilter; it does not establish any improved ECDLP cost.
5. **Stopping verdict:** STOP treating the short-orbit SNF prefilter as a standalone cheap filter on small single-metric supports where its feasibility work exceeds direct phase comparison. Retain it as (a) an exact rejection certificate when a fixed lattice point exists in the support, and (b) a cached prefilter for repeated phase metrics on the same action/domain.
