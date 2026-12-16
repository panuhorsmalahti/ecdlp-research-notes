# Sparse inverse Boolean representations (Priority 4 diagnostic)

**Date:** 15 December 2026  
**Scope:** ordinary prime-field ECDLP, prime-order subgroup of order `n ~ p`; known-label diagnostics on five existing fixtures only.  
**Artifacts:** `inverse_boolean_sparse_toy.py`, `inverse_boolean_sparse_output.txt` (run time **12.33 s**).  
**Verdict:** **negative / stop.** Codex's exact quadratic Boolean inconsistency baseline is reproduced on all five fixtures. Narrow Euclidean-word, carry-bit, and sparse-decision-list expansions remain inconsistent with scalar parity; held-out accuracy matches random/cycle-preserving controls. No degree sweep was performed because it has no mathematical justification and the tested dictionaries already contradict at their effective rank. No `O(n^(1/3))` claim is made.

---

## 1. Fixtures and outcome

Fixtures (all prime-order, previously verified in the workspace):

| Fixture | p | a | b | n | G |
|---|---:|---:|---:|---:|---|
| T1009 | 1009 | 1 | 14 | 1013 | (0,425) |
| T2003 | 2003 | 896 | 1219 | 2039 | (1,46) |
| T3001 | 3001 | 1159 | 1467 | 3019 | (1,714) |
| T4001 | 4001 | 2763 | 1486 | 3917 | (3,1329) |
| T16 | 65353 | 1 | 16 | 65003 | (1,15165) |

For `P=[k]G`, `k=1..n-1`, the target is `k mod 2`. The input bits are the canonical representatives of `x(P),y(P)`, each `B=bit_length(p)` bits. The baseline dictionary is all square-free Boolean monomials of degree at most 2 in the `m=2B` coordinate bits, including the constant: `R=1+m+C(m,2)` features. Consistency is tested incrementally over `F_2` in scalar order `k=1,2,...`; the first contradictory sample and the number of independent rows before it are exact.

### Baseline reproduction (Codex table)

| Fixture | B | R | Full/effective rank | First contradiction | Rank at contradiction | Random-label contradiction med [min,max] | Cycle-preserving med [min,max] |
|---|---:|---:|---:|---:|---:|---|---|
| T1009 | 10 | 211 | 211 | **210** | **209** | 212 [210,217] | 210 [210,217] |
| T2003 | 11 | 254 | 254 | **254** | **252** | 254 [252,261] | 254 [252,266] |
| T3001 | 12 | 301 | **299** | **312** | **299** | 297 [294,306] | 297 [294,314] |
| T4001 | 12 | 301 | 301 | **301** | **300** | 301 [301,308] | 301 [301,306] |
| T16 | 16 | 529 | 529 | **530** | **529** | 530.5 [530,535] | 530.5 [530,534] |

The first-contradiction/rank pairs `210/209, 254/252, 312/299, 301/300, 530/529` reproduce Codex's values exactly. Exact rank was computed over the full nonzero orbit for the four small fixtures; for T16 rank 529 was reached on the first 3000 points and equals `R`, proving full rank.

The T3001 effective rank is 299, not 301, because `p=3001<3072=2048+1024` makes the two coordinate monomials `x_10 x_11` and `y_10 y_11` identically zero. Its true first contradiction at 312 is later than all 40 sampled random-label controls (median 297, max 306) and above most cycle controls (max 314). This is an isolated scalar-order/control-tail effect: the system is still exactly inconsistent at sample 312, the held-out accuracy is 0.505, and the effect does not reproduce for any expanded dictionary or other fixture.

### Controls and held-out baseline

- **Random-label control:** uniformly random permutation of the scalar-parity labels on the fixed valid point set (`(n-1)/2` zeros and ones), sampled as a balanced prefix.
- **Cycle-preserving control:** multiplicative relabeling `k -> u*k mod n` for uniformly random `u in {1,...,n-1}` (equivalently changing generator `G` and keeping parity of the new scalar). This commutes with doubling `k->2k` and negation `k->-k`, preserves doubling-cycle/negation structure, and is balanced.
- **Held-out fit:** fit the linear Boolean function on independent rows among the first `R+100` points, then evaluate on the next `<=1000` disjoint points. A full-rank square fit always matches random labels on training; held-out accuracy near 0.5 is the null.

| Fixture | M_fit | M_test | Train rank | True held-out acc | Random control mean [min,max] | Cycle control mean [min,max] |
|---|---:|---:|---:|---:|---|---|
| T1009 | 311 | 701 | 211 | 0.502 | 0.512 [0.485,0.552] | 0.504 [0.465,0.536] |
| T2003 | 354 | 1000 | 254 | 0.487 | 0.501 [0.483,0.523] | 0.499 [0.461,0.528] |
| T3001 | 401 | 1000 | 299 | 0.505 | 0.497 [0.472,0.520] | 0.498 [0.452,0.524] |
| T4001 | 401 | 1000 | 301 | 0.507 | 0.501 [0.489,0.525] | 0.500 [0.465,0.544] |
| T16 | 629 | 1000 | 529 | 0.505 | 0.495 [0.452,0.525] | 0.499 [0.472,0.520] |

Thus the reproduced quadratic basis gives chance-level out-of-sample prediction, matching the contradiction result.

---

## 2. Narrow expansions tested

All expansions use square-free monomials over `F_2`; exact elimination and held-out protocol are unchanged.

### 2.1 Euclidean-word encoding bits (`E`, 8 bits)

For `z in {x,y}`, run the Euclidean algorithm on `(p,z)`, obtaining quotients `a_1,...,a_ell` (`z=0` uses the empty-word convention `ell=0`, sums 0). Four Boolean bits per coordinate are registered:

```
e0 = ell mod 2
e1 = floor(ell/2) mod 2
e2 = (sum_i a_i) mod 2
e3 = high bit of (sum_i (-1)^(i-1) a_i mod 4)
```

`E2_only` is the degree-<=2 monomial dictionary in the 8 combined x/y word bits (`m=8,R=37`). `Q2_plus_E` is the degree-<=2 dictionary in coordinate bits plus these 8 bits (`m=2B+8`).

### 2.2 Selected carry bits (`C`, 8 bits)

Carry positions are fixed as `{B-1, B-2, B//2, B//2-1}`:

- first 4 bits: binary-addition carries into those bit positions in integer `x+y`;
- next 4 bits: low bits of the deterministic schoolbook-multiplication carry sequence for integer `x*y`.

`C2_only` is the degree-<=2 dictionary in these 8 carry bits (`m=8,R=37`); `Q2_plus_C` combines them with the coordinate bits (`m=2B+8`).

Exact rank observation: each `Q2_plus_C` dictionary loses **8 rank dimensions** relative to `R` (e.g. `R=407 -> rank 399` on T1009; T3001 loses 10 = 8 carry identities + 2 zero coordinate monomials). This is exact on all small fixtures (computed over the full orbit); T16 rank is 813 on the first 3000 points. The addition carry illustrates the identity: for carry `c_i` into bit `i` and top addend bits `x_{i-1},y_{i-1}`,

```
c_i (1 + x_{i-1} + y_{i-1}) = x_{i-1} y_{i-1}  over F_2,
```

because both top bits 0 force no carry, both 1 force carry, and mixed top bits leave the carry free. Thus the carry expansion is not an independent enlargement; the observed deficit matches the number of selected carry bits.

### 2.3 Expansion measurements

Every expanded dictionary is exactly inconsistent (`exact_all = False` on all 20 fixture/mode cells). For T16, contradiction occurs within the first 3000 points, so exact inconsistency is already proved; for small fixtures the complete nonzero orbit was available.

| Fixture | Mode | m | R | Effective rank* | First bad | Rank at bad | True held-out acc |
|---|---|---:|---:|---:|---:|---:|---:|
| T1009 | E2_only | 8 | 37 | 37 | 40 | 36 | 0.539 |
| T1009 | Q2_plus_E | 28 | 407 | 407 | 411 | 406 | 0.523 |
| T1009 | C2_only | 8 | 37 | 37 | 10 | 9 | 0.496 |
| T1009 | Q2_plus_C | 28 | 407 | 399 | 402 | 399 | 0.493 |
| T2003 | E2_only | 8 | 37 | 37 | 28 | 27 | 0.498 |
| T2003 | Q2_plus_E | 30 | 466 | 466 | 468 | 466 | 0.515 |
| T2003 | C2_only | 8 | 37 | 37 | 4 | 3 | 0.499 |
| T2003 | Q2_plus_C | 30 | 466 | 458 | 459 | 457 | 0.502 |
| T3001 | E2_only | 8 | 37 | 37 | 38 | 36 | 0.514 |
| T3001 | Q2_plus_E | 32 | 529 | 527 | 532 | 527 | 0.527 |
| T3001 | C2_only | 8 | 37 | 37 | 16 | 15 | 0.509 |
| T3001 | Q2_plus_C | 32 | 529 | 519 | 518 | 517 | 0.493 |
| T4001 | E2_only | 8 | 37 | 37 | 32 | 31 | 0.529 |
| T4001 | Q2_plus_E | 32 | 529 | 529 | 531 | 529 | 0.492 |
| T4001 | C2_only | 8 | 37 | 37 | 33 | 29 | 0.502 |
| T4001 | Q2_plus_C | 32 | 529 | 521 | 522 | 521 | 0.493 |
| T16 | E2_only | 8 | 37 | 37 | 39 | 36 | 0.484 |
| T16 | Q2_plus_E | 40 | 821 | 821 | 822 | 821 | 0.491 |
| T16 | C2_only | 8 | 37 | 37 | 36 | 31 | 0.508 |
| T16 | Q2_plus_C | 40 | 821 | 813* | 814 | 813 | 0.480 |

`*` For small fixtures rank is over the full nonzero orbit; T16 `Q2_plus_C` rank is over the first 3000 points (deficit 8 matches the exact small-fixture deficits and the carry identities). `C2_only` can contradict before reaching rank `R` when early feature rows are already linearly dependent; an inconsistent subset is still an exact impossibility certificate.

Sequential contradiction controls: for `Q2_plus_E`, true bad samples `411,468,532,531,822` sit inside the random-label ranges `[407,411], [464,470], [528,531], [525,538], [822,826]` and cycle ranges `[407,409], [464,472], [528,530], [525,536], [822,827]`. For `Q2_plus_C`, true values `402,459,518,522,814` match the corresponding control ranges (all centered on effective rank + O(1)). For the small `E2_only` and `C2_only` dictionaries, contradictions occur around their low rank/early dependencies and are likewise inconsistent on both true and control labels.

Held-out generalization across all 20 expansion cells: true accuracies span `0.480–0.539`; random-label control means span `0.489–0.505`, cycle-control means `0.491–0.504`. The largest true cell (`T1009 E2_only`, 0.539, ~2.3σ single-cell) is not reproducible on the other fixtures (`0.498, 0.514, 0.529, 0.484`), is not significant under the family-wise control maximum (`0.552` observed among random/cycle controls over the searched cells), and that dictionary is still exactly inconsistent at sample 40. There is no reproducible reduction versus controls.

### 2.4 Sparse Boolean decision lists

Pre-registered family: greedy single-literal decision lists with at most 8 rules over (a) the `2B` coordinate bits (`DL8_coord`) or (b) coordinate + E + C bits (`DL8_aug`). Pure rules maximize covered examples first; a maximum-net-gain rule is used only if no pure rule exists; default is the remaining majority. Fit on the first half (capped at 2000) points and evaluate on the next `<=1000` disjoint points. This is a fixed narrow learner, not an exhaustive search over all sparse decision lists/circuits.

| Fixture | Family | Vars | Rules | Train acc | Held-out acc | Random-control held-out mean [min,max] |
|---|---|---:|---:|---:|---:|---|
| T1009 | DL8_coord | 20 | 8 | 0.603 | 0.453 | 0.498 [0.472,0.518] |
| T1009 | DL8_aug | 36 | 8 | 0.603 | 0.451 | 0.491 [0.447,0.528] |
| T2003 | DL8_coord | 22 | 8 | 0.563 | 0.490 | 0.500 [0.485,0.517] |
| T2003 | DL8_aug | 38 | 8 | 0.566 | 0.517 | 0.494 [0.468,0.519] |
| T3001 | DL8_coord | 24 | 8 | 0.550 | 0.465 | 0.505 [0.488,0.530] |
| T3001 | DL8_aug | 40 | 8 | 0.557 | 0.480 | 0.501 [0.459,0.519] |
| T4001 | DL8_coord | 24 | 6 | 0.545 | 0.521 | 0.497 [0.486,0.519] |
| T4001 | DL8_aug | 40 | 8 | 0.559 | 0.522 | 0.494 [0.478,0.512] |
| T16 | DL8_coord | 32 | 4 | 0.539 | 0.507 | 0.498 [0.478,0.517] |
| T16 | DL8_aug | 48 | 8 | 0.545 | 0.474 | 0.495 [0.472,0.517] |

No true decision list reaches exact training consistency (max train accuracy 0.603), so none is exact on the valid points; held-out accuracy is at chance relative to controls.

### 2.5 Positive controls

- **Linear dictionary positive control:** synthetic labels defined by a fixed sparse linear combination of dictionary features on T1009, T2003, T3001, T4001, T16 for `Q2_coord`, `Q2_plus_E`, `Q2_plus_C` (15 runs): all give `first_bad=None` and `held-out accuracy=1.000`.
- **Decision-list positive control:** synthetic labels `x_0 OR y_0` on all fixtures/families: greedy learner gives train accuracy `1.000`, held-out accuracy `1.000` (3 rules; still exact). This confirms the learner/generalization diagnostic detects a planted small structure.

---

## 3. Dictionary and cost accounting (derived, proved algebra)

For `m` Boolean input bits and square-free degree `<=d` monomials,

```
R(m,d) = sum_{j=0}^d C(m,j).
```

With `m = 2b + O(1)` coordinate/encoding bits and fixed `d`, `R` is polynomial in `b`:

```
R(2b,0) = 1
R(2b,1) = 1+2b
R(2b,2) = 1 + 2b + C(2b,2) = 1 + 2b^2 + b
R(2b,d) = O(b^d)
```

Dense incremental/GF(2) elimination costs `O(R^3)` bit operations before word packing (with `w`-bit words `O(R^3/w)` word operations), and `O(R^2)` bits of storage for a dense row-echelon/coefficient representation. Any known-label training requires enough samples to reach the effective rank; at least `Omega(R)` samples for a full-degree dense identity unless a sparse support is known.

Representative dictionary sizes:

| m | d=0 | d=1 | d=2 | d=3 |
|---:|---:|---:|---:|---:|
| 8 | 1 | 9 | 37 | 93 |
| 20 | 1 | 21 | 211 | 1351 |
| 28 | 1 | 29 | 407 | 3683 |
| 32 | 1 | 33 | 529 | 5489 |
| 40 | 1 | 41 | 821 | 10701 |
| 512 | 1 | 513 | 131329 | 22370049 |

At `b=256` (`B=256`, `m=2B=512`), a bare quadratic coordinate dictionary has `R=131,329`: dense elimination is about `R^3 ≈ 2^51.0` bit operations (before packing), and dense storage `R^2` bits is about `2.16 GB` bit-packed (`17.2e9` bits; larger if stored one byte per entry). A degree-3 sweep would already have `R≈2.24e7` and is far larger.

**Support-discovery cost.** If only `s` of the `R` dictionary features are thought to be active, the support is unknown and must be discovered. Exhaustive support search examines `C(R,s)` supports; each candidate still requires solving/checking a linear system, at least `O(s^2)`–`O(s^3)` bit operations (or `O(s^omega)` with fast algebra) on at least `s+1` samples. Thus exhaustive sparse fitting costs `C(R,s) * poly(s)` (plus sample generation/evaluation). For the `b=256` quadratic dictionary, `log2 C(131329,4)≈63.4` and `log2 C(131329,8)≈120.7`; heuristics/greedy support searches must be charged separately and have no guarantee of finding a planted support. Dense elimination of `O(R^3)` is not avoided by calling the representation "sparse" unless `s` is genuinely small and its support is constructible.

---

## 4. Proved vs empirical / stopping

**Proved / exact within the tested dictionaries:**
- The stated five first-contradiction/rank pairs for the quadratic coordinate-bit dictionary (exact GF(2) elimination; reproduced).
- Exact inconsistency of every tested E/C dictionary and every tested decision-list learner on the stated fixtures; for all tested true expansions the contradiction occurs before or at the fitted effective dimension, and for small fixtures the entire nonzero orbit is covered.
- Rank identities: `R(m,d)=sum C(m,j)`; dense elimination `O(R^3)` bit ops and `O(R^2)` storage; `x_10 x_11 = y_10 y_11 = 0` on T3001; addition-carry quadratic identity; observed/tested carry rank deficits.
- Positive controls attain exact consistency and 1.000 held-out accuracy, validating the diagnostic pipeline.

**Empirical / diagnostic:**
- Held-out accuracy on the `<=1000` test prefixes and random-label/cycle-preserving control distributions (fixed seeds, reported ranges; finite-sample fluctuations up to ~2σ occur under the searched cells and disappear under family-wise control maximum).
- The isolated T3001 baseline first-contradiction delay (312 vs control median 297) does not persist in expanded bases and does not improve held-out accuracy; it is reported as an order/control-tail effect, not an algebraic representation.
- All computations use known scalar labels and full/partial orbit enumeration as a diagnostic; no construction cost for an `n`-point table is proposed for an algorithm.

**Stopping decision:** Stop this direction under the pre-registered rule. No transformed basis produces a reproducible reduction in consistency complexity or held-out error relative to random-label or cycle-preserving controls. No degree sweep was run: degree 2 already contradicts at effective rank on every fixture, and higher degree has no independent mathematical reason here (it only approaches interpolation at dimension comparable to the orbit). No `O(n^(1/3))` algorithm or claim follows from this diagnostic.

---

## 5. Reproduce

```powershell
python inverse_boolean_sparse_toy.py
```

Captured output: `inverse_boolean_sparse_output.txt` (12.33 s, Python 3, no external packages).
