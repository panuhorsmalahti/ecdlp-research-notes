# Independent adversarial audit: Miller-character / embedding-degree toy

Audited files: `miller_character_toy.py`, `miller_character_output.txt`, `MILLER_CHARACTER_EMBEDDING_TOY.md`.

## Bottom line

**Pass on the numbers and the core obstruction, with corrections to the narrative.** I found no arithmetic or output error: all six fixtures, embedding degrees, log sizes, Miller counts, ratio statistics, and order-count statistics reproduce independently; a fresh run exits 0 in **2.39 s** and is line-for-line identical (54 lines, 0 diffs). The exact obstruction (`gcd(n,p-1)=1` => every homomorphism `E(F_p)->F_p^*` is trivial; Weil pairing trivial on cyclic `E(F_p)`) is sound, and the measured embedding degrees rule out MOV/FR for these fixtures.

The main correction is that the "bad/pole k" counts are **not** poles or zeros of the Miller function `f_{n,G}`. They are evaluation skips from uncancelled intermediate line factors (`0`, `infinity`, and `0/0`). The true rational function has divisor `n[G]-n[O]`, hence value `0` of order `n` at `k=1` and finite **nonzero** values at every `k=2..n-1`. All skipped `k>=2` can be evaluated by resolving cancellations, and those values are still random-like. Secondary corrections: the "full n-torsion over `F_{p^k}`" statement needs the `gcd(n,p-1)=1` hypothesis and is a Weil-pairing statement (not Tate in general), and the `log2(p^k)` vs rho-bits comparison and `k≈n` are heuristics, not theorems.

## Verified items

### 1. Fixtures and embedding degrees

Independently checked: `p,n` prime; curve nonsingular; `#E(F_p)=n` by direct Legendre point count; `G` lies on the curve; `G != O`; `[n]G=O`, hence `ord(G)=n`. Also checked every `n-1` factorization, computed `k=ord_n(p)` both by brute-force powers and by repeated division, and verified exact order (`p^k=1 mod n`, `p^(k/q)!=1 mod n` for prime `q|k`).

| fixture | p | n | n-1 | k | log2(p^k) | rho bits | gcd(n,p-1) | n\|p-1? |
|---|---:|---:|---|---:|---:|---:|---:|:--:|
| T101 | 101 | 107 | 2·53 | 53 | 352.9 | 3.4 | 1 | False |
| T211 | 211 | 227 | 2·113 | 226 | 1745.0 | 3.9 | 1 | False |
| T1009 | 1009 | 1013 | 2²·11·23 | 23 | 229.5 | 5.0 | 1 | False |
| T2003 | 2003 | 2039 | 2·1019 | 2038 | 22352.7 | 5.5 | 1 | False |
| T3001 | 3001 | 3019 | 2·3·503 | 1509 | 17430.8 | 5.8 | 1 | False |
| T4001 | 4001 | 3917 | 2²·11·89 | 3916 | 46859.4 | 6.0 | 1 | False |

All `k` match expected `[53, 226, 23, 2038, 1509, 3916]`; all `log2` and rho values match to the printed rounding; `gcd(n,p-1)=1` in every case.

### 2. Theoretical claims

- **Rational character obstruction (proved):** `E(F_p)` has prime order `n`, so it is cyclic. For any homomorphism `phi: Z/n -> F_p^*`, `ord(phi(G))` divides both `n` and `p-1`; with `gcd(n,p-1)=1`, `phi(G)=1`. True in all six fixtures. No rational order-`n` multiplicative character exists.
- **Weil pairing on `E(F_p)` (proved):** `n != p`, so `e_n` is defined. `E(F_p)=<G>` is cyclic, and `e_n` is alternating, so `e_n(aG,bG)=e_n(G,G)^(ab)=1`. This triviality holds for any cyclic prime-order rational subgroup, independent of `gcd(n,p-1)`; the gcd condition is what blocks `F_p^*` characters. Verified logic, no issue.
- **Full `n`-torsion over `F_{p^k}` (proved under the fixture hypothesis):** Let `pi` be Frobenius, trace `t=p+1-n`, char. polynomial `x^2-tx+p`. Mod `n`, `1-t+p=n=0`, so the roots are `1` and `p`; since `gcd(n,p-1)=1`, `p != 1 mod n`, so the roots are distinct and `pi` is diagonalizable on `E[n]` with eigenvalues `1,p`. Therefore `pi^m=I` on `E[n]` iff `p^m=1 mod n`, i.e. iff `k=ord_n(p)` divides `m`. Since `n | p^k-1`, also `mu_n subset F_{p^k}^*`. Hence `E[n] subset E(F_{p^k})`, and `F_{p^k}` is the minimal field over which full `n`-torsion is rational and the Weil pairing can be nontrivial. Checked numerically that `1` and `p` are roots mod `n` and distinct for all six fixtures.
- **Nuance / overclaim:** "A nontrivial pairing requires the full `n`-torsion over `F_{p^k}`" is true for the **Weil** pairing (nondegeneracy needs two independent `n`-torsion points). For the **Tate** pairing, nondegeneracy is on `E(F_q)[n] x E(F_q)/nE(F_q)`, and in general it can be nontrivial even when only cyclic `n`-torsion is rational over `F_q`; so the unqualified sentence conflates the two. Also, `k=ord_n(p)` does **not** imply full `E[n]` rational over `F_{p^k}` without `gcd(n,p-1)=1` (e.g. if `n|p-1`, then `k=1` but `E[n]` need not be rational). In these fixtures the gcd hypothesis holds and full `E[n]` really is rational over `F_{p^k}` at `k=ord_n(p)`, so the conclusion and measured `k` are correct.
- **MOV/FR framing:** Correct: MOV and FR are small-embedding-degree special-curve attacks; the measured `k` are large for T101/T211/T2003/T3001/T4001. T1009 has the smallest `k=23`, yet `p^k` has ~229.5 bits while `n≈2^10`, so even this case is far out of reach.

### 3. Miller algorithm and recomputation

- **Divisor identity (`g_line`):** For nonvertical `A,B`, `g = l/(x-x_{A+B})` with `l = y-y_A-lambda(x-x_A)` has divisor `(A)+(B)-(A+B)-(O)`. For `A+B=O` (including `A=B` with `y=0`), the code returns `x-x_A`, with divisor `(A)+(-A)-2(O) = (A)+(B)-(A+B)-(O)`. The vertical test `x1==x2 and (y1+y2)%p==0` correctly catches both `A=-B` and 2-torsion doubling. Tangent slope for `A=B` is correct. `ec_add` handles `P=Q`, `P=-Q`, and `O` correctly.
- **Binary loop:** `bin(n)[3:]` iterates the bits after the leading 1. `T=P`, `f=1`; each iteration uses `g_{T,T}` **before** doubling, sets `f=f^2*g`, then `T=2T`; on a 1-bit it multiplies `g_{T,P}` and adds `P`. Since partial prefixes are `< n` and `ord(P)=n`, `T` never becomes `O` before the final step; at the end `T=[n]P=O`. Verified for every `k` by an independent binary implementation (0 status/value mismatches on all three fixtures) and by an independent local power-series evaluation of the same rational function (matches **every** good `f` value exactly; recomputed order at `kG` is `n` at `k=1`, `0` at every `k=2..n-1`).
- **Sample values / counts (all reproduced exactly):**

| fixture | good k / (n-1) | bad k | distinct f | ratio distinct f | ratio distinct random | orders f / random |
|---|---:|---:|---:|---:|---:|---:|
| T101 | 88 / 106 | 18 | 63 | 57 / 88 | 60 / 88 | 8 / 9 |
| T211 | 206 / 226 | 20 | 134 | 132 / 206 | 133 / 206 | 13 / 16 |
| T1009 | 982 / 1012 | 30 | 634 | 448 / 600 | 434 / 600 | 28 / 28 |

  Most-common lists also match: T101 `[(12,3),(64,3),(67,2)]`; T211 `[(38,7),(91,4),(206,4)]`; T1009 `[(7,6),(913,6),(159,5)]`. Seeds are `random.Random(20261215+p)` (in code only, not printed in output or stated in the markdown); the sampling loops, attempts (113/220/615, no 20000 cutoff), and RNG call order reproduce exactly. Birthday expectations for distinct ratios, `p(1-((p-1)/p)^m)`, are 58.9, 131.7, 452.4, consistent with both the f and random counts.
- **Order histogram logic:** `factors_orders` correctly reduces `d=p-1` by each prime factor `q` while `v^(d/q)=1`; this computes the exact order. Verified every f value and random value with `sympy.n_order`; histograms sum to 88/206/982; `p-1` factorizations were exact. The output prints only the number of distinct orders, not the histogram itself.
- **Bad/pole classification (important correction):** In `g_line`, denominator zero returns `None` for both `Q=A+B` (genuine pole of `g`) and `Q=-(A+B)` (removable `0/0`; `g` has a finite nonzero limit on the curve). Line zeros return numeric `0`, not `None`. The full breakdown from tracing all line calls:

| fixture | good | bad | `pole+zero` | `removable+zero` | `removable only` | any pole | any removable | any zero factor | would-be good if removables resolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 88 | 18 | 9 | 1 | 8 | 9 | 9 | 10 | 96 / 106 |
| T211 | 206 | 20 | 10 | 1 | 9 | 10 | 10 | 11 | 215 / 226 |
| T1009 | 982 | 30 | 15 | 1 | 14 | 15 | 15 | 16 | 996 / 1012 |

  Every zero-factor `k` also hits a `None` factor, so `miller_f` always returns `None` on bad `k` and **never** returns `f=0`; the `assert f != 0` is never exercised. `k=1` is the genuine zero of `f` (order `n`); the other bad `k` (17, 19, and 29 for the three fixtures) have finite nonzero true values. Resolving all cancellations locally gives nonzero values for **all** `k=2..n-1` (105/225/1011 values), with random-like stats: distinct `f` = 65/139/650, distinct ratios = 70/105, 131/225, 471/600. Thus the conclusion is unchanged on the full nonzero domain.
- **Ratio-test validity:** If `f(k)=c*chi(k)` with `chi:Z/n->F_p^*` a homomorphism and `c` a nonzero constant, then for `k3=k1+k2 mod n`, `f(k1)f(k2)/f(k3)=c`, so every valid ratio is the same constant. Scaling `f` by any `lambda in F_p^*` only changes the constant to `lambda*c`, so the test is normalization-independent. With `gcd(n,p-1)=1`, `chi` is necessarily trivial, so the test reduces to checking whether `f` is constant on the good set. The observed nonconstant ratios refute `c*chi` on the sampled good subset (and a single nonconstant ratio suffices logically; randomness of the control is only calibration). Caveats: the good subset is not closed under addition and excludes `k=1`; the test is sampled, not exhaustive, and says nothing about extension-field characters. Also `f(G)=0`, so a nonzero character identity already fails at `k=1`.

### 4. Rerun, accounting, scope

- **Rerun:** `python miller_character_toy.py` exits 0 in ~2.39 s (<5 s). Compared as text: 54/54 lines identical, 0 diffs. (Raw captures differ only because PowerShell `>` writes UTF-16LE; that is an encoding artifact, not a content difference.)
- **Scope:** No solver, relation collection, linear algebra, reusable preprocessing, or per-target algorithm is present; the code only does point counts, embedding orders, Miller values, and statistics. Note the test itself tabulates all `n-1` points/values in dictionaries (`O(n)` memory); "No preprocessing table" in the markdown should be read as "no reusable solver preprocessing", since the statistics buffer is literally a full `O(n)` table.
- **Costs:** Point counts are `O(p log p)` field operations (Legendre pow per `x`); Miller over all `k` is `O(n log n)` field operations (with modular inversions, `O(n log n log p)` bit operations); memory `O(n)`; `factorint(n-1)`, `factorint(p-1)`, and primality are toy-only. These claims are accurate.
- **Not ruled out:** The markdown limits the test correctly to rational Miller values and `F_p^*` characters; extension-field pairings and non-homomorphic uses of Miller functions are not tested or ruled out. The gcd obstruction is exact; the random-like behavior of Miller values is empirical evidence from three toy curves, not a theorem.
- **Redundancy in printed diagnostics:** For prime `n`, `gcd(n,p-1)=1`, `n|p-1? False`, and "no order-`n` element of `F_p^*`" are three equivalent statements. For five fixtures `n>p-1`, so `n|p-1` is trivially false; only T4001 (`p=4001 > n=3917`, `4000 mod 3917=83`) makes the divisibility check nontrivial. Not misleading, just redundant.
- **`n|p-1?` / order-n elements:** Both are mathematically correct as printed; `F_p^*` is cyclic of order `p-1`, so an order-`n` element exists iff `n | p-1`.

## Proved vs heuristic

- **Proved / exact:** all fixture arithmetic and primality; `#E(F_p)=n`; `ord(G)=n`; `k=ord_n(p)` values and exact minimality; `gcd(n,p-1)=1`; triviality of every homomorphism `E(F_p)->F_p^*`; triviality of the Weil pairing on cyclic `E(F_p) x E(F_p)`; rationality and minimality of `E[n]` over `F_{p^k}` under `gcd(n,p-1)=1`; `g_line` divisor identity and binary Miller recurrence; order-reduction algorithm; all reported counts, distinct values, ratio counts, and order counts.
- **Heuristic / empirical:** "Miller values behave randomly / are not a multiplicative character times a constant" beyond the exact refutation of the `c*chi` hypothesis on evaluated points; sampling controls; "typically `k≈n` for random prime-order curves" (`k` must divide `n-1`, and `k=23=(n-1)/44` in T1009, so this is only a typical-size heuristic); comparing `log2(p^k)` bits directly with rho bits as a MOV cost proxy (field DLP is subexponential in `log(p^k)`, not `sqrt(p^k)`; the proxy is illustrative, though the conclusion for these fixtures is overwhelming); "no sub-rho algorithm follows" (structural observation about what was implemented, not an impossibility theorem).

## Errors and corrections

1. **Misleading "bad/pole k" label and over-skipping.** `g_line` returns `None` at removable `0/0` points `Q=-(A+B)` as well as at true poles `Q=A+B`; line zeros return `0`. Consequently the reported bad counts include many points where `f_{n,G}` is finite nonzero. All bad `k>=2` are finite nonzero (17/19/29 of 18/20/30); only `k=1` is a true zero (of order `n`). The quoted good counts (88/106, 206/226, 982/1012) are correct for the code's convention, and the statistical conclusion survives (full-domain local evaluation gives distinct `f` 65/139/650 and distinct ratios 70/105, 131/225, 471/600). Suggested wording: "evaluation-skipped k (intermediate 0/pole/0/0)", not "bad/pole k".
2. **Code nits (no wrong fixture output).** `g_line` docstring says "None if pole/zero hit", but zeros return `0`; `if S is None: return num` is unreachable dead code (the `A=-B` case is already handled); in `main`, `r[0] is None` is dead (f is never `None`); classifying `f=0` relies on `assert f != 0` instead of cleanly recording it, which would crash if a zero factor occurred without a later `None` (it never happens in these three fixtures because every zero-factor `k` also has a pole/removable factor).
3. **"Nontrivial pairings need full `E[n]` over `F_{p^k}`" needs qualification.** It is a Weil-pairing necessity statement; Tate pairing can be nontrivial without full rational `n`-torsion in general. Also `k=ord_n(p)` alone does not ensure full `E[n]` is rational over `F_{p^k}`; the proof uses `gcd(n,p-1)=1` (distinct Frobenius eigenvalues `1,p`). With that hypothesis, as in all six fixtures, the statement is correct.
4. **Heuristic cost comparison and `k≈n`.** `log2(p^k)` vs `0.5 log2 n` compares field bit length to generic group attack bits, not actual finite-field DLP cost; and `k` is a divisor of `n-1`, typically large but with no general `k≈n` theorem. Rephrase as illustrative/heuristic.
5. **Minor documentation gaps.** RNG seed (`20261215+p`) and attempt counts are not printed in output or stated in the markdown; they are in the code and reproducible. "No preprocessing table" coexists with the test's own `O(n)` value table; "all k up to n" in the script docstring is actually `k=1..n-1` (as in the markdown table and good-count denominators).
6. **Redundant diagnostics.** `gcd(n,p-1)=1`, `n|p-1? False`, and "order-n elements exist? False" encode one condition; five fixtures have `n>p-1`, so only T4001 tests divisibility nontrivially. Harmless.

## Short summary

The toy is numerically correct and its core negative result is valid: prime-order prime-field curves with `gcd(n,p-1)=1` admit no nontrivial homomorphism to `F_p^*`, the rational Weil pairing is trivial on cyclic `E(F_p)`, and the exact embedding degrees (`23..3916`) make `p^k` astronomically larger than `sqrt(n)`. The Miller implementation is a correct Miller function (verified independently, including divisor order `n` at `G` and finite nonzero values elsewhere), and the sampled values decisively fail to be a multiplicative character times a constant. What needs correction is mainly interpretation: "bad/pole" points are uncancelled evaluation artifacts rather than poles/zeros of `f`, and the full-`n`-torsion/Tate wording, cost proxy, and `k≈n` statement are heuristic or need the `gcd(n,p-1)=1`/Weil qualification. No solver, relation collection, preprocessing-based attack, or sub-rho/`n^(1/3)` algorithm is claimed or demonstrated.
