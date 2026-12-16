# Adversarial audit: `INCONSISTENCY_CERTIFICATES_OPTION.md`

Audited files: `INCONSISTENCY_CERTIFICATES_OPTION.md`, `inconsistency_certs_toy.py`,
`inconsistency_certs_output.txt` (output file is UTF-16 LE with BOM; read via Unicode).
Re-ran `python inconsistency_certs_toy.py`: exit 0, script `total_runtime_s=11.22`
(wall 13.29 s incl. startup); original output says `10.05`. All non-timing lines match
the original output exactly. No existing file was modified; this audit is the only new file.

## Bottom line

The negative option verdict is sound at its actual (mixed rigorous + heuristic) level.
The budget arithmetic, certificate algebra, minimal-degree theorem, Macaulay dimensions,
baseline asymptotics, and toy results are correct. No `O(n^{1/3})` algorithm is claimed,
and no arithmetic/numerical error was found in the toy or its comparison table.
The main defects are **overclaims of impossibility/lower bounds**: several statements
that are only proved for the dense Macaulay/standard-basis representation or in a
black-box query model are phrased as unconditional ("no invariant", "at least
`Omega(B^m)`", "information-theoretically blocked", "no compression"), and one
"sub-`B^3` recovery" phrase is weaker than the actual needed budget. The empirical
"dense certificate" evidence is only `m=2,3`, `B<=5`, `p<=1009`; extrapolation to
`m=5/6` at `B=n^{1/6}` is a heuristic, not a theorem. With those qualifications,
the conclusion (no known cheap rejection certificate; frontier unchanged) stands.

## Verified correct

### 1. Budget accounting at `B=n^{1/6}` (`n=B^6`)

- **m=5:** `p_succ = c_m B^5/n = Theta(B^{-1})`. For `B+1` independent relations
  (`O(B)` absorbed) `N_req = Theta(B/p_succ) = Theta(B^2)`, with
  `N_succ = Theta(B)` and `N_unsucc = Theta(B^2)`.
  `T = B^{2+o(1)} + B^2 C_rej + B C_rec <= B^{2+o(1)} = n^{1/3+o(1)}` indeed forces
  `C_rej <= B^{o(1)}` and `C_rec <= B^{1+o(1)}` (both necessary; sufficient if both hold,
  since `o(1)` absorbs the sum). `T_0 = B^{2+o(1)}` is consistent with a `B^2` pair
  table and sparse LA (`B+1` unknowns, `O(1)` nonzeros per row, Wiedemann `~B^2`).
- **m=6:** `B^6/n=1`, so `p_succ = Theta(1)` and `N_req = Theta(B)`,
  `N_unsucc = O(B)`; budget is `C_rej, C_rec <= B^{1+o(1)}` (not `B^{o(1)}`).
  Correct, including the remark that processing more than `Theta(B)` candidates is
  wasteful. Constant factors are loose but harmless to `Theta(B)`: the reachable
  fraction is about `2^m/m!` (`~0.089` for `m=6` over on-curve x-coordinates), not
  near 1; "saturation" means `B^6 ~ n` (constant success probability), not
  `p_succ -> 1`. The "~2^6 ordered signed tuples" count has a factor-2/`m!`
  bookkeeping ambiguity (`deg_T F_T = 2^{m-1}`; expected grid zeros `~2^{m-1}` over
  all `T`, `~2^m` over on-curve `T`), with no effect on scaling.
- **General m:** `N_req ~ B^{7-m}`; `m=4` needs `C_rej <= B^{-1+o(1)}` and `N_req=B^3`
  rejection calls alone exceed `B^{2+o(1)}` even with free recovery. Correct.

### 2. Baselines

- Brute grid `B^m`; MITM m=5 split 2+3 (`B^2` table, `B^3` per target) and m=6
  split 3+3 (`B^3` table, `B^3` per target). Costs `B^4=n^{2/3}` for `B` successes and
  `B^5=n^{5/6}` for `B^2` m=5 rejections are correct. For m=6, the `B^3` table already
  exceeds the `B^2` preprocessing budget; total for `B` candidates is `B^3 + B*B^3 = B^4 =
  n^{2/3}`, still worse than rho `n^{1/2}` (consistent with the note's negative point).
- Product-tree/resultant elimination `O~(B^{m-1})` per target is plausible (output size
  `O_m(B^{m-1})`); gives m=5 `B^4=n^{2/3}`, m=6 `B^5=n^{5/6}`, not competitive with MITM
  `B^3=n^{1/2}`. Cited workspace claims match `SPLIT_ALGEBRA_NORM_M6_TOY.md` (`Theta(B^4)`)
  and `SYMMETRIZED_SEMAEV_AUDIT.md` (additive degree / `O(B^m)` support).
- **Large-prime loophole:** not a flaw in the fixed-S certificate theorem, but the note
  only treats fixed-S full decompositions. A one-large-prime partial relation is easy to
  find (choose `m-1` S-points; the extra point is determined), but it is not a fixed-S
  rejection certificate and introduces large-prime logs/cycles requiring separate
  graph/LA accounting. Double-large-prime variants are outside the stated scope and are
  not ruled out by the `B^{o(1)}` unit-certificate obstruction; the note should say so
  explicitly. No loophole found inside the fixed-S model.

### 3. Certificate formulation and minimal-degree theorem

- `g_S` is squarefree (distinct `S subset F_p`), `I_S` is radical with
  `A_S = R/I_S ~= prod_{s in S^m} F_p`, `dim A_S = B^m`. `F_T` unit in `A_S` iff no grid
  zero iff `1 in (F_T, g_S(x_1),...,g_S(x_m))`. `dim A_S/(F_T) = #{grid zeros}` exactly.
- **D_min theorem is proved correctly** for the stated definition
  `D = max{deg(A_T F_T), deg(V_i g_S(x_i))}`: lower bound `D >= max(B, Delta_T)` follows
  because `A_T F_T=1` or `A_T=0` is impossible; reduction mod monic `g_S(x_i)` does not
  increase total degree, giving `deg U_T <= deg A_T` and
  `D >= deg(A_T F_T) = deg A_T + Delta_T >= deg U_T + Delta_T`; conversely taking
  `A_T=U_T` and dividing `U_T F_T - 1 in I_S` by the monic `g_S(x_i)` gives quotients
  whose products have total degree `<= deg(U_T F_T) = deg U_T + Delta_T`.
  `max(B,Delta_T) <= D_min <= Delta_T + m(B-1)` holds. Degree of `F_T` in `T` is
  `2^{m-1}`, `Delta_T` is x-total degree after fixing `T`.
- Macaulay columns `C(D+m,m)` and rows (`x^alpha F_T`, `x^beta g_S(x_i)`) are correctly
  described; `1` in row space iff a unit certificate of degree `<=D` exists. For `D<B`
  the `g_S` rows are absent and the `x^alpha F_T` rows are linearly independent
  (`rank = #monomials of degree <= D-Delta_T`), hence independent of reachability;
  no *unit certificate* of degree `<max(B,Delta_T)` exists. At `D=Theta(B)`,
  `C(D+m,m)=Theta_m(B^m)` monomials; correct.

### 4. Sparse / random / batch / self-reduction

- The three-way distinction in §3.2 (polynomial identity vs grid vanishing vs unit/
  nonvanishing) is correct. Random grid evaluation: false-rejection probability
  `(1-s_T/B^m)^q`, requiring `q=Omega(B^m/s_T)`; with `s_T=O(1)` gives `q=Omega(B^m)`.
  (`s_T` always includes the `m!` permutation orbit of any decomposition, so `s_T >= m!`,
  still `O(1)` in `B`; the `s_T <= Delta_T B^{m-1}` Schwartz-Zippel bound is correct.)
- Batch CRT argument is algebraically correct: a simultaneous certificate on
  `A_S[T]/(M_N(T)) ~= prod_j A_S` is equivalent to `N` individual certificates; in
  the standard x-monomial basis `A(T,x)` has `N*B^m` coefficients. A mixed batch
  containing reachable targets has no all-target unit certificate; the symbolic
  eliminant degree `Theta(c_m B^m)` (capped at `n`) is correct.
- Self-reduction: an arbitrary-subset `S'_1 x ... x S'_m` decision oracle gives a
  decomposition by `O(m log B)` binary-search calls; a fixed-S unit certificate does not
  provide it because `g_{S'}` changes. Even with free m=5 rejection, MITM recovery
  `B^3` gives `B^4=n^{2/3}` for `B` successes, worse than rho `n^{1/2}`. Correct.

### 5. Toy and output

- Re-run matches output exactly except timing fields. All 11 cases (not all rows shown
  in the markdown table; `T101,m=2,B=3` is omitted from the table but present in output)
  have `mismatches=0`, exact agreement between exhaustive zeros and signed-sum
  reachable x-coordinate sets, and `verified_inverse` equal to the full sample count
  (`U_T(s)F_T(s)=1` checked at every grid node).
- All table values reproduce: e.g. `T101,m=2,B=2`: `4/97` succ/unsucc, `12/12`
  full support and max degree, `D_min=6`, max zero frac `0.500`; `T101,m=2,B=5`:
  `23/78`, `11/12`, `D_min=12`, `0.160`; `T1009,m=2,B=5`: `23/986`, `8/8`,
  `D_min=12`, `0.160`; `T101,m=3,B=2/3/4`: `D_min=15,18,21`, full support `12/12,12/12,7/8`;
  `T1009,m=3,B=2/3/4`: `D_min=15,18,21`, full support `8/8` all; max zero fractions
  `0.500,0.259,0.156`. All sampled unreachable targets saturate `deg U_T=m(B-1)`
  (`sat_degree` equals sample count everywhere).
- Both direct normal-form checks match: `T101,m=2,B=5,T=1` multiplier deg 7
  inconsistent / deg 8 consistent (certificate degrees 11 vs 12); `T101,m=3,B=3,T=0`
  deg 5 inconsistent / deg 6 consistent (17 vs 18). `Delta_T=4` (m=2), `12` (m=3).
- Toy scope is honestly stated: brute force tiny grids, no DLP/LA/preprocessing pipeline,
  no `m=5/6`, no asymptotic claim. No `O(n^{1/3})` claim anywhere.

## Errors / corrections / overclaims

1. **"No unit certificate/invariant below degree `B`" is too broad (§2.2, §5 obstacle 2,
   hypothesis 2).** The *unit certificate* claim is proved: no identity `(N)` of degree
   `< max(B,Delta_T)`. For the *Macaulay matrix of `{F_T,g_S(x_i)}`* below degree `B`,
   only `F_T` multiples are present, so that specific matrix's rank is independent of
   reachability. It is **not proved** that no other low-degree "distinguishing invariant"
   exists: quotient-ring/normal-form systems already use `g_S` reduction (dimension
   `B^m`), and structured norm/elimination `O~(B^{m-1})` decides unit/nonvanishing
   without ever writing `U_T`. Rewrite as "no known low-degree Macaulay/quotient
   certificate and no known sub-`B^m` invariant/algorithm" rather than an absolute
   non-existence statement.
2. **"Macaulay/quotient linear algebra is at least `Omega(B^m)` in representation size"
   is only an explicit/dense-object statement.** It is true for the dense `B^m`-column
   Macaulay matrix, dense `U_T`, or dense quotient normal forms, but not an unconditional
   lower bound on the decision problem; the note's own product-tree elimination
   `O~(B^{m-1})` is a counterexample to a universal `Omega(B^m)` claim (still
   insufficient: m=5 `B^4=n^{2/3}`, m=6 `B^5=n^{5/6}`, both worse than MITM `B^3=n^{1/2}`
   and far above budget). Phrase the obstruction as "dense representation / known
   algorithms", not as a proved lower bound for all certificate or norm algorithms.
3. **Sparse Nullstellensatz lower bound is heuristic, not proved (§3.1).**
   "Generic reciprocal needs `s=Omega(B^m)` terms" is a dimension/counting heuristic;
   the claimed rank `min(s,B^m)` for generic `S` needs qualification for arbitrary
   chosen monomials (evaluation vectors can coincide/depend over finite fields), even
   though the standard-monomial basis is a basis. High-degree sparse `A_T` can reduce
   mod `g_S` to dense normal forms, and finding sparse high-degree certificates is not
   proved impossible, only unconstructed/no known method. The observed full support is
   `m=2,3`, `B<=5`, `p<=1009` only; "typically full-support/max-degree for m=5/6 at
   cryptographic `B`" is extrapolation. Likewise "sparse generators alone do not shrink
   `A_S`/typical support" is plausible/observed, not a theorem.
4. **Random sampling obstruction is black-box only (§3.2).** The `Omega(G)` query lower
   bound holds for arbitrary table queries to `F(s)`; reachable `F_T` are structured
   Semaev polynomials, so this does not rule out structured algebraic/PIT algorithms
   that exploit `F_T`. Also the test "reject if all `q` samples nonzero" has no false
   rejection of unreachable targets but false-rejects reachable targets with probability
   `~1` unless `q=Omega(B^m/s_T)`; this is a completeness/false-negative requirement,
   not "one-sided soundness" in the usual sense. With `s_T=O(1)` (indeed `s_T >= m!`)
   the `Omega(B^m)` sample count conclusion is correct.
5. **"No batching compression" is proved only in the standard coefficient basis.**
   CRT gives a bijection to `N` arbitrary `U_{T_j}` and `N*B^m` standard-basis
   coefficients; a mixed batch truly has no unit certificate; but "no compression unless
   the inverses share low-dimensional parametric structure" is a heuristic about
   representations, not a theorem excluding all succinct batch certificates. Also a batch
   restricted to unreachable targets (size `Theta(B^2-b)` if known) still needs
   `N*B^m` standard coefficients; identifying that subset is circular.
6. **"Sub-`B^3` recovery" in §1 (line ~125) is too weak/imprecise.** With `B` successes
   and free rejection, total is `B*C_rec`. To reach `n^{1/3}=B^2` one needs
   `C_rec <= B^{1+o(1)}`; merely `C_rec < B^3` (e.g. `B^{2.5}`) gives `B^{3.5}`, still
   worse than rho `n^{1/2}=B^3`. To beat rho one needs at least `C_rec < B^2`; §5 states
   the correct `B^{1+o(1)}` target, but §1 should match.
7. **"Obstruction is density/dimension, not degree" is an interpretive summary, not a
   theorem.** Degree `D_min=Delta_T+deg U_T=O_m(B)` is rigorously cheap; density of
   `U_T` and the `Theta(B^m)` monomial count of the degree-`D_min` search space are
   rigorous conditional on `deg U_T`, but `deg U_T=m(B-1)`/full support for generic
   Semaev targets at large `B` is empirical/heuristic (saturated in every toy sample,
   with occasional small-field cancellations). A full-support generic theorem for the
   Semaev family is not supplied.
8. **Minor:** the `c_m=Theta(2^m)` occupancy constant suppresses `m!` and sign-class
   constants and has a factor-2 ambiguity; harmless for `Theta(B^2)/Theta(B)` at fixed
   `m=5,6`, but "expected ~2^6 ordered signed tuples" should not be read as "~64
   distinct representations" or `p_succ~1`. Output file encoding is UTF-16 LE, and the
   markdown table omits the `T101,m=2,B=3` row present in raw output; neither affects
   claims.

## Proved vs heuristic/empirical

| Item | Status |
|---|---|
| Unit/reachability equivalence, `dim A_S=B^m`, `dim A_S/(F_T)=#zeros` | Proved |
| `D_min=Delta_T+deg U_T`, bounds `max(B,Delta_T)<=D_min<=Delta_T+m(B-1)` | Proved |
| Macaulay dimensions/rows, no unit certificate below `max(B,Delta_T)`, rank of `D<B` F_T-only matrix | Proved |
| Budget implications `C_rej<=B^{o(1)}` (m=5), `C_rej,C_rec<=B^{1+o(1)}` (m=6), `C_rec<=B^{1+o(1)}` | Proved algebraically under occupancy accounting |
| MITM `B^3` per target, `B^4/B^5` totals; elimination `O~(B^{m-1})` upper bound | Proved/standard |
| Batch CRT equivalence, `N*B^m` standard-basis coefficient count, mixed-batch non-unit | Proved |
| Arbitrary-subset oracle binary-search self-reduction; free-rejection+MITM total `B^4` | Proved |
| Random grid test false-rejection formula; black-box `Omega(B^m)` query bound | Proved in black-box model |
| Occupancy `p_succ=min(1,c_m B^m/n)`, typical `s_T=O(1)` at cryptographic `B` | Heuristic (standard) |
| Full-support/max-degree `U_T` for generic Semaev targets at `m=5/6`, `B=n^{1/6}` | Empirical tiny-grid extrapolation, not proved |
| Sparse Nullstellensatz `s=Omega(B^m)` lower bound; reciprocal non-sparsity for generic `S` | Heuristic/dimension counting, not proved |
| No low-degree "distinguishing invariant" at all; universal `Omega(B^m)` decision/representation lower bound | Not proved (only dense Macaulay/standard-basis or black-box statements) |
| "No compression" for arbitrary batch certificate representations | Proved in standard basis; heuristic against all succinct representations |
| kSUM conditional barriers, no structured fast norm/inverse | Conditional/heuristic, correctly labeled as barriers/known-method limits |
| Toy exactness, inverse verification, support/degree stats, normal-form checks | Verified by re-run (`m=2,3`, `p=101/1009`, `B=2..5`) |

## Summary

The note is internally consistent and its negative option conclusion is reasonable:
no cheap fixed-S rejection certificate/algorithm is known, known dense certificate costs
are `Theta(B^m)` (and even elimination/MITM are `B^{m-1}`/`B^3`), all far above the
`B^{o(1)}` rejection and `B^{1+o(1)}` recovery budgets needed for `n^{1/3}` at `m=5/6`;
and the toy reproduces exactly with no mismatches. For precision, restrict the
impossibility language to the proved degree bound and to specific dense/black-box
models, label the sparse/full-support and "no invariant/no compression" claims as
heuristics, fix the "sub-`B^3`" wording to the `B^{1+o(1)}` (at least `<B^2` to beat
rho) requirement, and explicitly scope out large-prime/partial-relation variants.
No `O(n^{1/3})` claim is made and none should be inferred.
