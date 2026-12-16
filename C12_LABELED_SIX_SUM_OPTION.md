# C12_LABELED_SIX_SUM_OPTION.md

**Assignment:** C12-03 (CODEX_NEXT_IDEAS_12.md lines 41-56) — prove/test the success bound for labeled six-term witnesses with independent random coefficients.
**Date:** 16 December 2026.
**Deliverables (only these three files created; no existing file modified):**
- `C12_LABELED_SIX_SUM_OPTION.md` (this note)
- `c12_labeled_six_sum_toy.py` (deterministic seeded standard-library Python script)
- `c12_labeled_six_sum_output.txt` (saved run; script elapsed 15.848 s on the audit machine; all assertions passed)

**Scope and non-claims.** No `O(n^(1/3))`, practical-ECDLP, or generic leading-constant improvement is claimed. Direction 03 proves a constant success multiplier for the labeled six-term witness model used by directions 01-02; it gives **zero search saving alone**. A direct 3SUM hash detector for these witnesses costs `M^2 = Theta(r^(2/3))` per pool, worse than Pollard rho `r^(1/2)` and far above the one-target budget `N^(1+o(1)) = r^(1/3+o(1))`. The near-linear-in-`M` detector with nonvanishing accepted-subset density remains `[UNRESOLVED]`.

**Evidence labels used in this note and script output:**
`[PROVED]` analytic proof; `[EXACT]` exact integer/rational enumeration or exact linear algebra; `[TOY]` finite-curve Monte Carlo or planted measurement (not a proof at scale); `[HEURISTIC]` declared comparison proxy (not the true law); `[UNRESOLVED]` open dependency; `[STOPPED]` excluded claim.

---

## 1. Verdict in brief

1. **The model and pairwise independence are correct — with one precise clarification.** With labels `(a_i,c_i)` iid uniform on `F_r^2`, define `Y_i = a_i + x c_i mod r` and `R_i = a_i P + c_i Q = Y_i P`. The map `(a_i,c_i) <-> (Y_i,c_i)` is a bijection for fixed target `x`, so all `Y_i` and all `c_i` are `6b` independent uniform variables. For any six-index support `S` (two entries in each of three labeled colors), `Y_S = sum_S Y_i` and `C_S = sum_S c_i` are independent uniform on `F_r`. A hit is `H_S = {Y_S=0 and C_S!=0}` (equivalently `sum_S a_i + x sum_S c_i = 0` and `sum_S c_i != 0`), with `p = (r-1)/r^2`. For **any two distinct supports** `S != S'`, choose `i in S\S'` and `j in S'\S`; conditioning on all other variables, `(Y_S,Y_S') = (Y_i+alpha, Y_j+beta)` is uniform on `F_r^2`, and the same holds for `(C_S,C_S')`; the two families are independent, so `(Y_S,C_S)` and `(Y_S',C_S')` are independent uniform pairs. Hence the hit indicators are **pairwise independent** with mean
   \[
   \mu=\binom b2^3\frac{1-1/r}{r}.
   \]
   Mutual independence is **false** (explicit rank-3 four-support relation below), but not needed.
2. **Lower bound is valid.** `X = sum_S 1_{H_S}` has `E[X]=mu`, `Var(X)=mu(1-p)`, `E[X^2]=mu^2+mu(1-p)`. Paley–Zygmund/Cauchy–Schwarz gives
   \[
   \Pr[X\ge1]\ge \frac{\mu}{\mu+1-p}\ge \frac{\mu}{1+\mu},
   \]
   and `Pr[X>=1] <= min(1,mu)` by Markov. Fresh-pool restarts satisfy `E[T] <= 1+(1-p)/mu <= 1+1/mu`. At `b=ceil(r^(1/6))`, `M=C(b,2)~N/2~r^(1/3)/2`, `S=M^3~r/8`, so **`mu~1/8`, `Pr[success]>=1/9`, `E[pools]<=9`** (`[PROVED]`). The bound is a constant success multiplier, not a search algorithm.
3. **Useful hits, cancellations, deletions.** Per support, `Pr[Y_S=0]=1/r`, informative probability `p=(1-1/r)/r`, cancelled probability `Pr[Y_S=0,C_S=0]=1/r^2`; conditional on a zero-sum support the cancelled/uninformative fraction is `1/r`. Mean informative hits = `mu`; mean cancelled zero-sums = `mu/(r-1)`. Deleting points at infinity: per-support hit-density ratio is `rho_inf = ((r-1)^6+(r-1))/r^6 = (1-1/r)^6+(r-1)/r^6`; exact all-surviving-pool failure probability is `1-(1-1/r)^(3b) <= 3b/r`. Entry coincidences: exact clean-pool probability is `(r-1)(r-2)...(r-3b)/r^(3b)` (zero if `3b>r-1`), union-bound loss `<= 3b/r + C(3b,2)/r`. Pair-sum coincidences (if a geometric detector requires distinct pair points): pool rejection probability `<= 3*C(M,2)/r + 3M^2/r ~ (9/8) r^(-1/3) -> 0`. Rigorous post-deletion bound (`[PROVED]`): with `P_bad` the probability of any deleted entry/coincidence, `Pr[X_del>=1] >= mu/(1+mu) - P_bad` (and resampling divides by `1-P_bad`). All deletion losses have vanishing density at `b=ceil(r^(1/6))`; tiny-r exact counts exhibit large losses only because `3b >= r-1` (tiny finite field).
4. **Exact tiny-r enumeration (`[EXACT]`, full label space compressed by Y-multisets + exact F_r rank of zero-sum support incidence rows):**

| r,b | M,S | p, mu | s_lb=mu/(1+mu) | exact clean success | any zero-sum | cancelled-only | no_inf success | no_inf_dedup success | binomial control 1-(1-p)^S |
|---|---|---|---|---|---|---|---|---|---|
| 3,2 | 1,1 | 2/9, 2/9 | 2/11 | **2/9 = 0.2222222222** | 1/3 | 1/9 | 44/2187 = 0.0201188843 | 16/2187 = 0.0073159579 | 2/9 |
| 3,3 | 3,27 | 2/9, 6 | 6/7 = 0.8571428571 | **4722578/4782969 = 0.9873737421** | 2167/2187 = 0.9908550526 | 16651/4782969 = 0.0034813105 | 9428452/43046721 = 0.2190283436 | 128/2187 = 0.0585276635 | 0.9988699457 |
| 5,3 | 3,27 | 4/25, 108/25=4.32 | 108/133 = 0.8120300752 | **5937012364/6103515625 = 0.9727201057** | 76429/78125 = 0.9782912000 | 34003261/6103515625 = 0.0055710943 | 68573606448/152587890625 = 0.4494039872 | 5800840704/30517578125 = 0.1900819482 | 0.9909730565 |
| 3,4 | 6,216 | 2/9, 48 | 48/49 = 0.9795918367 | **3485054804/3486784401 = 0.9995039564** | 59023/59049 = 0.9995596877 | 194323/3486784401 = 0.0000557313 | 17380605112/31381059609 = 0.5538565405 | 250000/1594323 = 0.1568063686 | 1 - 2.66e-24 |

   All clean exact values exceed both lower bounds (sharper `mu/(mu+1-p)`: 2/9, 54/61=0.8852459016, 36/43=0.8372093023, 432/439=0.9840546697) and lie below the independent-support binomial control (equal at b=2): positive clustering from higher-order dependence. Exact tiny ordinary-curve brute force (E: `y^2=x^3+1` over `F_7`, `P=(0,1)`, `Q=2P`, r=3, b=2, all `9^6=531,441` label tuples) gives 177,147 zero sums, **118,098 informative hits (=2/9)**, 59,049 cancelled; on all 118,098 hits actual six-point sum=O and recovered `x=-A/C=2` verified.
5. **Monte Carlo and controls (`[TOY]`).** Fresh pools on ordinary prime-order curves (p=1709/r=1783, 3001/3037, 8009/8087, 26003/26111; orders verified by point counting, trace nonzero, all ordinary) match `mu`, both lower bounds, Markov upper, cancellation rate `S/r^2`, and deletion rates. At `mu~0.12`, fresh empirical success is ~0.112-0.124 (lower bound ~0.108-0.114). Actual-curve point detector (real group law, no `x` used to form points) verified `sum_S R_i=O` and `xP=Q` on every hit (1062/1062 hits across 5 batches). Planted informative hits 300/300 found/recovered/sum=O; planted cancelled (C=0) 200/200 rejected; planted infinity-entry hits 300/300 valid in clean model but 0/300 survive infinity deletion; planted misses (Y_S=1) 200/200 not reported; zero false positives.
6. **Reuse defects: mean alone is misleading; pairwise independence is essential.** With copy-color reuse or identical-per-color entries, marginal mean hits per labeled support stays `mu`, but success collapses: identical-per-color has exact success `p~1/r` (vs `mu/(1+mu)` bound, violating the pairwise-independent bound!) with all `S` supports hitting in one block; color-copy collapses to `C(M+2,3)` distinct multiset events (~mu/6 effective); copy-two halves effective events; duplicated entries collapse further; all `c_i=0` gives mean cancelled zero-sums `S/r~mu` but **zero** informative hits/success; stale-pool restarts add zero independent chance (`s` vs `1-(1-s)^20=0.92986`). This distinguishes combinatorial effects from algebraic correctness: every accepted `C_S!=0` hit still yields valid `x`, even under reuse or with infinity entries; reuse only destroys probability/independence.
7. **Cost and stopping rule.** Random bits (`6b log2 r` ideal; rejection sampling `6b k 2^k/r <= 12b k` bits, `k=ceil(log2 r)`), `3b` two-scalar multiplications (~`5.25 b log2 r` group ops, or `6b` single scalar mults), `3M` pair additions, `M^2` hash-join point adds/probes, `O(M log r)=O(N log r)` memory bits, `O(b)` deletion checks, one final scalar-mult validation plus modular inverse, and expected pools `<=1+1/mu~9` are all charged. **One informative row is one rank-1 target relation**, solved directly by `x=-A_S/C_S`; no rank build-up, no sparse solve, no target descent. Direction 03 alone: hash detector expected ~`9 M^2 ~ 2.25 r^(2/3)` ops (worse than rho `r^(1/2)`), direct triple scan ~`9S~1.125 r`; budget `N^(1+o(1))=r^(1/3+o(1))` requires a near-linear-in-`M` detector, which is unresolved. Stopping rule: if the detector's fixed accepted subset has vanishing density `rho->0`, success `<=rho*mu->0` and expected restarts `>=1/(rho*mu)` blows up; stop. Our deletion losses leave `rho=1-O(r^(-1/3)) -> 1`, so they pass; tiny-r finite losses are not asymptotic.

---

## 2. Probabilistic model and proof details

### 2.1 Labels, colors, supports, equations

Let `r` be an odd prime subgroup order in an ordinary prime-field curve `E(F_p)`, `P` a generator, `Q=xP` a target (`x in F_r`; `Q=O` is trivial). Three **disjoint labeled colors** `j=1,2,3`, each of size `b`. For every entry `(j,i)`, draw `(a_i,c_i)` independently and uniformly from `F_r^2` (zeros allowed, including `(0,0)`). Set
`R_i = a_i P + c_i Q`, `Y_i = a_i + x c_i mod r`, so `R_i = Y_i P`.

A **support** is a choice of an unordered 2-subset `e_j in C([b],2)` in each color, `S=(e_1,e_2,e_3)`. This uses six distinct indices (two per color) and there are `S_tot = M^3`, `M=C(b,2)`, such supports. Define
`A_S=sum_S a_i`, `C_S=sum_S c_i`, `Y_S=sum_S Y_i = A_S + x C_S`.
The point sum is `sum_{i in S} R_i = Y_S P`, so
`sum R_i = O  <=>  Y_S=0  <=>  A_S + x C_S = 0 mod r`.
The support is an **informative labeled hit** iff `Y_S=0` and `C_S != 0`; then `x = -A_S C_S^(-1) mod r`. If `C_S=0` and `Y_S=0`, then also `A_S=0` and the row says nothing about `x` (cancelled/uninformative). Notice the equation is `A_S+xC_S=0`, not `A_S=0`; the `(Y,C)` coordinates diagonalize both the point-sum and the coefficient constraint.

### 2.2 Fixed support distribution and pairwise independence

For a fixed support `S`, because `(a_i,c_i)<->(Y_i,c_i)` is a bijection of `F_r^2`, the six `Y_i` are iid uniform and the six `c_i` are iid uniform, all twelve independent. Hence `(Y_S,C_S)` is uniform on `F_r^2`:
- `Pr[Y_S=0] = 1/r`, `Pr[C_S=0] = 1/r`, `Pr[C_S!=0]=1-1/r`;
- `p = Pr[H_S] = (1/r)(1-1/r) = (r-1)/r^2`;
- `Pr[cancelled zero-sum] = 1/r^2`.

For **distinct supports** `S != S'`: since both are size-6 subsets of disjoint-color indices, there exist `i in S\S'` and `j in S'\S`. Write `Y_S = Y_i + alpha`, `Y_{S'} = Y_j + beta` where `alpha,beta` involve variables other than `Y_i,Y_j` (possibly shared between `S,S'`). Conditioned on all variables except `Y_i,Y_j`, the pair `(Y_S,Y_{S'})` is uniform on `F_r^2` independent of the conditioning variables. The same argument with `c_i,c_j` gives `(C_S,C_{S'})` uniform on `F_r^2` independent of the other variables. Since all `Y`'s are independent of all `c`'s, `(Y_S,C_S)` and `(Y_{S'},C_{S'})` are independent uniform on `F_r^2`. Therefore `Pr[H_S cap H_{S'}]=p^2`; all hit indicators are pairwise independent. (Equivalently, `(A_S,C_S)` is also uniform and independent across distinct supports, and `H_S` is a linear transform of it depending only on fixed `x`.)

The script verifies this exactly over all 26 overlap vectors `(k_1,k_2,k_3) in {0,1,2}^3\{(2,2,2)}` (`k_j=|e_j cap e'_j|`), union size `u=12-(k_1+k_2+k_3)`: joint Y-zero count `r^(u-2)`, joint C-nonzero count `r^(u-2)(r-1)^2`, joint hit probability `(r-1)^2/r^4=p^2`; weighted ordered-pair counts sum to `S_tot(S_tot-1)=46,440` for `b=4` (`S_tot=216`) at `r=3,5`.

### 2.3 Second-moment lower bound, restarts, tails

Let `X = sum_S 1_{H_S}`. Then
\[
\mathbb E[X]=\mu=M^3\frac{r-1}{r^2},\qquad
\operatorname{Var}(X)=M^3p(1-p)=\mu(1-p),\qquad
\mathbb E[X^2]=\mu^2+\mu(1-p).
\]
By Cauchy–Schwarz, `mu = E[X 1_{X>=1}] <= sqrt(E[X^2] Pr[X>=1])`, so
\[
\Pr[X\ge1]\ge \frac{\mu^2}{\mathbb E[X^2]}=\frac{\mu}{\mu+1-p}\ge \frac{\mu}{1+\mu}.
\]
The sharper first expression is used in script outputs; the direction's `mu/(1+mu)` follows since `1-p<1`. Also `Pr[X>=1] <= mu` (Markov; capped at 1), so for small `mu` success is pinched between `mu/(1+mu) ~ mu` and `mu`. For fresh independent pools, `T ~ Geom(s_true)` with `s_true >= mu/(mu+1-p)`, hence `E[T] <= (mu+1-p)/mu <= 1+1/mu` and `Pr[T>t] <= (1-s_true)^t <= (1+mu)^(-t)` (`[PROVED]`). At `b=ceil(r^(1/6))`, `M~r^(1/3)/2`, `M^3~r/8`, `mu~1/8`, `s_lb~1/9`, `E[T]<=9` (sharper ~8.999).

### 2.4 Mutual independence genuinely fails

With color-2 pair `(0,1)` and color-3 pair `(0,1)` fixed and `b>=4`, consider the four supports whose color-1 pairs are `(0,1),(2,3),(0,2),(1,3)`. Their incidence vectors on the 12 entries satisfy `v_1+v_2=v_3+v_4` over every odd `F_r` (rank 3, checked for `r=3,5,7,11`), so all four Y-sums vanish with probability `1/r^3` instead of `1/r^4`; higher-order correlations exist (for `r=3`, coefficients can wrap further). Consequently `X` is **not** binomial: the independent-support control `1-(1-p)^S` differs from exact clean success at tiny `r` (table above: control slightly above clean exact, both above lower bound). The second-moment bound needs only pairwise independence and remains valid.

### 2.5 Zero and cancelled coefficients

- Individual `c_i=0` (pure `P`-multiple) occurs with probability `1/r`; `(a_i,c_i)=(0,0)` occurs with probability `1/r^2`. Neither breaks the bijection or theorem, and a support with some zero entries is valid if total `C_S!=0`.
- Forced nonzero `c_i in F_r*` with `a_i` still uniform: `Y_i` remains uniform independent of `c_i`; the number of nonzero 6-tuples in `F_r*` summing to zero is `((r-1)^6+(r-1))/r`, so per-support `p' = p - 1/[r^2(r-1)^5]` (at `r=8087`, difference `4.42e-28`). Simulated `c_nonzero` and `all_a_c_nonzero` controls agree with fresh within Monte Carlo CI.
- Adversarial all `c_i=0`: `C_S=0` identically; zero-sum supports occur at mean `S/r = mu*r/(r-1)` (cancelled), but informative hits and success are **exactly 0**. A detector accepting any zero point sum cannot recover `x`.

---

## 3. Deletions and coincidence losses: exact formulas and bounds

Let `Y_i` be the point label and `R_i=Y_i P`. Deleting a point at infinity means removing `Y_i=0`; deleting coincidences means removing duplicate curve points (`Y_i=Y_j`, probability `1/r` per pair; label equality `(a_i,c_i)=(a_j,c_j)` has probability `1/r^2` and implies point equality). Pair-sum coincidences (`Y_{j,e}=Y_{j,e'}`) are a separate geometric-genericity issue.

**Infinity points.**
- Per entry `Pr[Y_i=0]=1/r`; expected deleted `3b/r`; exact probability any infinity among `3b` entries is `P_inf = 1-(1-1/r)^(3b) <= 3b/r`.
- For a fixed support, requiring all six entries nonzero and a hit: the number of nonzero `Y`-tuples summing to zero is `((r-1)^6+(r-1))/r`; `c` is independent, so
  \[
  \Pr[H_S \text{ and all }6\text{ entries nonzero}]
  =\frac{r-1}{r}\cdot\frac{(r-1)^6+(r-1)}{r^7}
  =p\cdot\frac{(r-1)^6+(r-1)}{r^6}.
  \]
  Thus the **exact mean informative hits** after infinity deletion is `mu * rho_inf` with `rho_inf=((r-1)^6+(r-1))/r^6 = (1-1/r)^6+(r-1)/r^6 = 1-6/r+O(r^-2)` (verified exactly in the tiny-r enumeration for all four cases: `rho_inf=22/243` at `r=3`, `164/625` at `r=5`).
- Exact all-surviving `Y` probability: `(1-1/r)^(3b)`.
- Rigorous success bound after deletion: let `B_inf={exists i:Y_i=0}`. On `B_inf^c`, no deletion occurs, so `X_del = X`; hence `Pr[X_del>=1] >= Pr[X>=1] - P_inf >= mu/(mu+1-p) - [1-(1-1/r)^(3b)] >= mu/(1+mu) - 3b/r`. If resampling until no infinity point, `Pr[hit | clean] >= (s_lb - P_inf)/(1-P_inf)` and expected drafts `<= 1/(1-P_inf)`.

**Entry coincidences.**
- Expected colliding pairs among `3b` entries `<= C(3b,2)/r`; exact probability all `3b` `Y` values are nonzero and pairwise distinct is
  `P_cleanpool = (r-1)(r-2)...(r-3b)/r^(3b)` if `3b<=r-1`, else 0.
- Let `B_ent` = any infinity or point coincidence among `3b` entries. `Pr[B_ent] <= 3b/r + C(3b,2)/r`. Post-deletion `Pr[X_del>=1] >= mu/(1+mu) - Pr[B_ent]`; resampling conditional bound divides by `P_cleanpool=1-Pr[B_clean]>=1-Pr[B_ent]` (exact `P_cleanpool` above). If disjointness is required only within each color, `Pr[B_ent] <= 3[b/r + C(b,2)/r]`.
- If only supports whose six entries are distinct and nonzero are counted, per-support survival probability is `(r-1)(r-2)...(r-6)/r^6 = 1-21/r+O(r^-2)` (6 infinity exclusions + 15 pair coincidences).
- At `b=ceil(r^(1/6))`: `3b/r = 3 r^(-5/6)`, `C(3b,2)/r ~ (9/2) r^(-2/3)`; both vanish, `rho->1`.

**Pair-sum coincidences.**
- Within one color there are `M=C(b,2)` pair sums; distinct pair sums are pairwise independent uniform, so each of `C(M,2)` pairs coincides with probability `1/r`. Expected collisions per color `C(M,2)/r`; across three colors `3*C(M,2)/r`. Across two colors, `M^2` pair-of-pairs, expected `M^2/r`; across three color pairs `3M^2/r`.
- Union bound probability any pair-sum coincidence in the pool `<= 3*C(M,2)/r + 3M^2/r`. If a geometric detector requires generic distinct pair-sum points and rejects such pools, subtract this probability from the success lower bound. At `b=r^(1/6)`: `3*C(M,2)/r ~ (3/8)r^(-1/3)`, `3M^2/r ~ (3/4)r^(-1/3)`, total `(9/8)r^(-1/3) -> 0`. Relative mean-hit loss from within-color pair-sum dedup is `~3M/(2r) ~ (3/4) r^(-2/3)`.
- Algebraically, a pair-sum coincidence does **not** invalidate a six-term relation: e.g., if `S_1=S_2` as points, `2S_1+S_3=0` still gives a valid row when total `C!=0`. For a hit's own three pair sums to contain a cross-color coincidence adds an extra `1/r` constraint (expected losing hits ~ `mu/r` scale); within-color pair-list dedup loses the `O(M/r)` fraction of hits stated above; rejecting whole coincident pools is the larger `O(M^2/r)` pool-probability effect.

**Tiny-r vs asymptotic.** At tiny `r` (r=3,5) the pool condition `3b<=r-1` fails, so exact deletion losses are huge: e.g., `r=3,b=3`, clean success 0.987374 vs `no_inf` 0.219028 (77.8% relative loss) vs `no_inf_dedup` 0.058528 (94.1% relative loss); `r=3,b=2` clean 2/9 vs `no_inf` 44/2187 (90.9% loss). These are finite-field size artifacts, not the `b=r^(1/6)` asymptotic regime; exact asymptotic losses are the vanishing `O(r^(-5/6))`, `O(r^(-2/3))`, `O(r^(-1/3))` terms above.

---

## 4. Exact tiny-r enumeration details (`[EXACT]`)

Method: the full label space is `r^(6b)` (`(Y_i,c_i)` for `3b` entries). Because within each color only the multiset of `Y` values matters for pair sums and support incidence ranks, enumerate the `C(r+b-1,b)^3` color-multiset triples with exact multinomial weights (`sum = r^(3b)` Y-assignments). For each representative: build all pairs per color; find zero-sum pair triples `Z(Y)`; form the `F_r` incidence matrix whose rows are the 0/1 indicator vectors of supports in `Z(Y)` (two 1s per color); compute its rank `rho(Y)`. For fixed `Y`, the `c`-assignments with **no informative hit** are exactly the solutions of `C_S=0` for all `S in Z(Y)`, a homogeneous linear system of rank `rho(Y)`, so there are `r^(3b-rho(Y))` such `c`; the number of informative `c` is `r^(3b)-r^(3b-rho(Y))`. Summing with weights gives exact success; rank histogram gives the full distribution. Assertions check total weights `=r^(3b)`, exact mean `=mu`, exact mean zero sums `=S/r`, exact `no_inf` mean hits `=mu*rho_inf`, and lower bounds. Classes: `(3,2):6`, `(3,3):10`, `(5,3):35`, `(3,4):15`; script time ~3 s. The independent-support binomial control `1-(1-p)^S` is computed in exact rationals for comparison. Tiny ordinary curve `E:y^2=x^3+1` over `F_7` (`#E=12`, ordinary trace `-4`), subgroup order 3 generated by `P=(0,1)`, `Q=2P=(0,6)`: exhaustive enumeration of all `9^6=531,441` actual label assignments using the real curve point table and group addition table yields exactly 118,098 informative hits (=2/9), 59,049 cancelled, 177,147 zero sums; every informative hit satisfies actual six-point sum `O` and recovered `x=2` satisfies `xP=Q`.

---

## 5. Monte Carlo results on synthetic ordinary prime-order curves (`[TOY]`)

Curves verified at runtime by direct Legendre point counting (all orders prime, trace nonzero -> ordinary, discriminant nonzero, generator order `r` verified):
`E: y^2=x^3+3x+5 / F_1709` (`#E=1783`, trace -73);
`y^2=x^3+7x+6 / F_3001` (`#E=3037`, trace -35);
`y^2=x^3+7x+9 / F_8009` (`#E=8087`, trace -77);
`y^2=x^3+9x+4 / F_26003` (`#E=26111`, trace -107).

### 5.1 Fresh pools, scalar-label bijection model (hash 3SUM detector)

95% Wilson CIs; `binom=1-(1-p)^S` independent-support control (comparison only, not true law); `bad=0` recovery-check failures across all hits.

| r | b | trials | mu | emp_s | CI_lo | CI_hi | s_lb | s_SM | binom | hits/trial | canc/trial |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1783 | 3 | 12000 | 0.01513 | 0.01592 | 0.01383 | 0.01832 | 0.01491 | 0.01492 | 0.01502 | 0.01600 | 0.00000 |
| 1783 | 4 | 12000 | 0.12108 | 0.11875 | 0.11308 | 0.12466 | 0.10800 | 0.10805 | 0.11406 | 0.12575 | 0.00000 |
| 8087 | 4 | 10000 | 0.02671 | 0.02800 | 0.02494 | 0.03142 | 0.02601 | 0.02601 | 0.02635 | 0.02820 | 0.00000 |
| 8087 | 5 | 12000 | 0.12364 | 0.12442 | 0.11863 | 0.13044 | 0.11004 | 0.11005 | 0.11631 | 0.13300 | 0.00000 |
| 8087 | 7 | 6000 | 1.14503 | 0.68450 | 0.67263 | 0.69614 | 0.53381 | 0.53384 | 0.68181 | 1.14333 | 0.00000 |
| 3037 | 7 | 5000 | 3.04839 | 0.95300 | 0.94678 | 0.95853 | 0.75299 | 0.75305 | 0.95259 | 3.04500 | 0.00100 |
| 8087 | 8 | 5000 | 2.71414 | 0.93600 | 0.92888 | 0.94246 | 0.73076 | 0.73078 | 0.93375 | 2.72260 | 0.00020 |
| 26111 | 6 | 8000 | 0.12925 | 0.12450 | 0.11745 | 0.13192 | 0.11446 | 0.11446 | 0.12125 | 0.13312 | 0.00000 |
| 26111 | 10 | 3000 | 3.48977 | 0.96733 | 0.96035 | 0.97312 | 0.77727 | 0.77728 | 0.96949 | 3.51000 | 0.00000 |

Observations: `hits/trial` matches `mu` in every case; cancellation rate matches `S/r^2=mu/(r-1)` (visible at mu~3: 0.00100 vs 3.048/3036=0.001004; 0.00020 vs 2.714/8086=0.000336). Empirical success always exceeds `s_lb` (and `s_SM`), sits below Markov `min(1,mu)`; at `mu<1` it tracks the independent-support binomial `1-e^-mu` closely within a few SE (slightly above it in all five `mu<1` rows here, e.g. .12442 vs .11631 at r=8087,b=5, consistent with the positive higher-order clustering seen exactly at tiny r), while at `mu>1` it is very close to `1-e^-mu` (e.g., 0.9530 vs 0.9526, 0.9673 vs 0.9695, 0.9360 vs 0.9338). At the target regime `b~r^(1/6)` (`mu~0.12`), success is ~0.11-0.12: a **constant multiplier**, not small probability.

### 5.2 Actual-curve point detector and recovery validation

Uses real EC group law on affine points `aP+cQ` built from precomputed multiples of `P` and `Q` (no `x` used to form points or pair sums; pair-sum hash keys are actual point coordinates). Every detected support verified by computing the six-point sum via EC additions and by `x_rec P == Q`.

| p | r | b | target x0 | trials | mu | emp_s | CI_lo | CI_hi | hits/trial | recover_ok | sum_O_ok |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 1709 | 1783 | 4 | 1234 | 3000 | 0.12108 | 0.10833 | 0.09771 | 0.11996 | 0.11667 | 350/350 | 350/350 |
| 1709 | 1783 | 4 | 777 | 2000 | 0.12108 | 0.11250 | 0.09939 | 0.12710 | 0.11850 | 237/237 | 237/237 |
| 8009 | 8087 | 5 | 4321 | 2000 | 0.12364 | 0.12850 | 0.11454 | 0.14388 | 0.13950 | 279/279 | 279/279 |
| 8009 | 8087 | 5 | 5678 | 1000 | 0.12364 | 0.11800 | 0.09945 | 0.13947 | 0.12400 | 124/124 | 124/124 |
| 26003 | 26111 | 6 | 12345 | 600 | 0.12925 | 0.11000 | 0.08740 | 0.13756 | 0.12000 | 72/72 | 72/72 |

All 1062 detected actual-curve hits pass both checks; targets fresh across batches (`[TOY]`).

### 5.3 Deletion / coincidence Monte Carlo

Three settings, 5000-6000 trials each. Events per pool: observed vs leading expectation (`3b/r`, `3C(b,2)/r`, `C(3b,2)/r`, approx `3C(M,2)/r`, approx `3M^2/r`); `changed` = probability any entry removed by `no_inf_dedup` vs exact `1-[prod_{k=1..b}(r-k)/r]^3`.

| r,b,trials | inf | dup within | dup all | pair dup color | pair cross colors | changed | success clean / no_inf / dedup / pair_dedup |
|---|---|---|---|---|---|---|---|
| 1783,4,6000 | .00717 / .00673 | .01033 / .01010 | .03433 / .03702 | .02517 / .02524 | .06367 / .06057 | .01750 / .01670 | .11250 / .11217 / .11167 / .11250 |
| 8087,5,6000 | .00150 / .00185 | .00267 / .00371 | .01100 / .01298 | .01217 / .01669 | .03717 / .03710 | .00417 / .00555 | .11683 / .11683 / .11683 / .11683 |
| 26111,6,5000 | .00080 / .00069 | .00300 / .00172 | .00680 / .00586 | .01740 / .01206 | .02980 / .02585 | .00380 / .00241 | .11320 / .11320 / .11320 / .11320 |

(Observed collision counts at small `r` fluctuate by Poisson noise; e.g., the 0.01740 vs 0.01206 within-color at r=26111 is a +3.4 sigma sample draw for that seeded stream; expectation is exact `3C(M,2)/r` because distinct pair sums are pairwise independent uniform.) Deletion success losses are at or below ~0.7% at these toy sizes and within Monte Carlo noise at thousands of trials, consistent with the vanishing asymptotic losses; pair-sum dedup within colors barely changes hits/pool. Compare exact tiny-r table where loss is massive only when `3b>=r-1`.

### 5.4 Fresh vs reused labels and controls

Modes: `fresh`; `copy_colors` (same `b` labels in all 3 colors); `copy_two` (colors 1,2 share labels); `dup_entries` (each label repeated twice inside each color); `identical_per_color` (one label repeated `b` times per color); `all_c_zero`; `c_nonzero` (`c_i in F_r*`, `a_i` uniform); `all_a_c_nonzero`. Entries are `success / hits per pool / cancelled per pool`:

| mode | r=8087,b=5,5000 | r=8087,b=8,2500 | r=1783,b=4,5000 |
|---|---|---|---|
| fresh | .11300 / .12060 / 0 | .93520 / 2.71560 / .00040 | .11000 / .11680 / 0 |
| copy_colors | .01560 / .10340 / 0 | .15280 / 2.57760 / 0 | .02280 / .10800 / 0 |
| copy_two | .05360 / .11800 / 0 | .58120 / 2.62000 / .00080 | .06180 / .11680 / 0 |
| dup_entries | .01460 / .11420 / 0 | .11800 / 2.92040 / 0 | .01620 / .11100 / 0 |
| identical_per_color | .00020 / .20000 / 0 | .00000 / .00000 / 0 | .00020 / .04320 / 0 |
| all_c_zero | 0 / 0 / .13060 | 0 / 0 / 2.77520 | 0 / 0 / .12060 |
| c_nonzero | .11740 / .12760 / 0 | .93920 / 2.72440 / .00040 | .11560 / .12200 / .00020 |
| all_a_c_nonzero | .11040 / .11760 / 0 | .92720 / 2.68920 / .00040 | .11400 / .12060 / 0 |

Theory checks: `identical_per_color` has mean hits `E[X]=S*p=mu` but all `S` labeled supports are one identical event, so exact success `=p~1/r` (obs consistent within rare-event noise; `S*p=mu` verified by exact identity `P(block hits)*S=p*S=mu`); at r=8087,b=8, `E[successes in 2500 trials]=2500*p=0.309`, so observing 0 successes is unremarkable and observed hits/pool is 0 with high variance. `copy_colors` retains marginal mean ~mu but duplicates color permutations (`C(M+2,3)` distinct multisets vs `M^3`: 220 vs 1000 at M=10; 4060 vs 21952 at M=28), reducing effective mean to `C(M+2,3)p` (0.0272 / 0.502) and collapsing success further because events are still dependent. `copy_two` halves effective constraints (success ~half). `dup_entries` collapses distinct pair sums/supports. `all_c_zero` has mean cancelled `S/r=mu*r/(r-1)` matching mu but zero informative hits. `c_nonzero` exact `p'=p-1/[r^2(r-1)^5]` is indistinguishable from `p`; `all_a_c_nonzero` is within noise of fresh. Thus reuse defects do **not** create wrong `x` values, but can violate the lower bound arbitrarily (identical_per_color: actual `p` vs bound `mu/(1+mu)=0.73` at mu=2.71).

**Stale-pool restarts:** at r=8087,b=5, fresh single-pool empirical `s=0.12442`; repeating the detector 20 times on the same pool still gives success `0.12442` (deterministic repeat, perfectly correlated), while 20 fresh independent pools give `1-(1-s)^20=0.92986`. Restarts must draw fresh labels; reusing labels/points adds zero independent chance.

### 5.5 Planted hits, misses, cancelled and infinity controls on actual curve

Curve `p=8009,r=8087,b=5,target x=4321`; random support pairs; plants overwrite one entry (or five for infinity control) using labels `(a,c)`; actual EC six-point sum and recovered `xP=Q` checked via real curve tables.

| plant kind | plants | found_clean | x_rec_ok | EC_sum_O | C_cond_ok | found after no_inf_dedup | miss_ok |
|---|---:|---:|---:|---:|---:|---:|---:|
| informative (`Y_S=0,C_S!=0`) | 300 | 300 | 300 | 300 | 300 | 300 | - |
| cancelled (`Y_S=0,C_S=0`) | 200 | 0 | 0 | 200 | 200 | - | - |
| infinity entry (`Y_t=0`, other 5 sum 0, C!=0) | 300 | 300 | 300 | 300 | 300 | **0** | - |
| miss (`Y_S=1,C_S!=0`) | 200 | 0 | 0 | 0 | 200 | - | 200 |

The infinity row makes a subtle point: a support containing an entry at infinity can be a perfectly valid algebraic witness (`R_t=O` contributes zero, total `C!=0`, recovered `x` verified on curve). Clean index model accepts it; infinity deletion removes the entry and destroys the witness (0/300 survive). Deletion is for geometric/list nondegeneracy, and its loss is what the `rho_inf`/`P_bad` formulas quantify. Detector has zero false positives on misses.

---

## 6. Useful-hit density, expected search cost, rank/solving, and budget accounting

### 6.1 Densities and probabilities

- Fraction of all supports that are informative: `p=(r-1)/r^2~1/r`.
- Among zero-sum supports: informative fraction `1-1/r`, cancelled fraction `1/r`.
- At `b=ceil(r^(1/6))`: `S=M^3~r/8`, `mu~1/8`, `Pr[success]>=mu/(1+mu)~1/9` (`[PROVED]`), `Pr[success]<=min(1,mu)~1/8` (Markov). Mean informative rows per pool `mu~1/8`; expected fresh pools `<=1+1/mu~9` (tail `<= (1+mu)^(-t)`).
- Constant choice `b=alpha*r^(1/6)`: `mu~alpha^6/8`, `E[T]<=1+8/alpha^6`. If a near-linear-in-`M` detector exists (per-pool cost `~M~alpha^2`), expected work factor minimizes `alpha^2+8 alpha^-4` at `alpha=2^(2/3)=1.5874`, giving `mu=2`, `s_lb=2/3`, `E[T]<=1.5`, expected factor 3.7798 vs 9 at `alpha=1` (2.381x less, exponent unchanged). For the hash 3SUM detector (per-pool cost `~M^2~alpha^4`), expected work factor minimizes `alpha^4+8 alpha^-2` at `alpha=2^(1/3)=1.2599`, `mu=0.5`, `s_lb=1/3`, `E[T]<=3`, factor 7.5595 vs 9 (1.191x less, exponent 2/3 unchanged). These are `[PROVED]` bounds on the multiplier, not algorithm speedups.
- Cost per informative labeled row:
  * hash 3SUM stopping at first hit: `<= E[pools]*M^2 <= (1+1/mu)M^2 ~ 9M^2 ~ 2.25 r^(2/3)` point additions/hash probes; continuous scanning average `M^2/mu = r/M ~ 2 r^(2/3)` (same order; empty pools dominate).
  * naive all-support scan: `S/mu = 1/p ~ r` support checks per informative row (or `S~r/8` checks/pool, expected `~9r/8`).
  * both are far above the `N^(1+o(1))=r^(1/3+o(1))` budget; no search saving from direction 03 alone.

### 6.2 Resource ledger (all public construction charged)

For one pool (`n_entries=3b`, `M=C(b,2)`, bit length `k=ceil(log2 r)`, field/p ~ r):
- **Random bits:** `6b` uniform field elements (2 per entry). Ideal entropy `6b log2 r` bits. Exact unbiased rejection sampling from bits: draw `k` bits, accept if `<r`; expected bits per element `k*2^k/r`, so per pool `6b k 2^k/r` expected bits (`<=12b k` since `2^k/r<2`). No free randomness/PRG seed assumed; if a PRG seed is used, expansion cost/security must be charged separately.
- **Scalar multiplications / points:** `3b` points `a_i P+c_i Q`. Naive `6b` single scalar multiplications; with simultaneous double-scalar multiplication, `3b` multiplications at ~`1.75 log2 r` group ops each (~`5.25 b log2 r` group ops per pool), or conservatively `Theta(b log r)`. At `b=r^(1/6)` this is `O(r^(1/6) log r)`, subdominant to `M~r^(1/3)` or `M^2`, but charged.
- **Pair formation:** `3M` curve point additions; store `3M` pair records or build one color's hash table and stream two colors: memory `M` point keys (`2 log2 p` bits) + pair coefficient sums `(A,C)` (`2k` bits) + indices (`2 log2 b` bits), plus labels/points `12 b k` bits; peak `O(M log r)=O(N log r)` bits plus hash load-factor overhead.
- **Detection (hash 3SUM):** `M^2` point additions `S_1+S_2` + `M^2` hash lookups of `-S_1-S_2` in color-3 table + `C_1+C_2+C_3` checks; memory accesses at `k`-bit keys, arithmetic at actual bit lengths (`O(log p)` field ops per addition, inversions avoided with projective coordinates/batch normalization or one inversion per trial). Sorting alternative `O(M^2 log M)`; direct triple nested scan `S=M^3` triple checks (and 2 additions/check if no hash table).
- **Deletions:** `O(b)` infinity checks and hash-set duplicate checks; `O(b log p)` bits; if deleting entries, lists shrink and supports use surviving entries; if resampling to a clean pool, multiply per-draft cost by `1/P_accept <=1/(1-P_bad)`. Pair-sum dedup requires sorting/hashing `M` pair sums (`O(M)` expected time/memory per color).
- **Restarts:** independent fresh labels per pool; expected pools `<=1/s <= (mu+1-p)/mu <=1+1/mu`; setup (base point/precomputation: none free; `P` public/agreed, `Q` given target; no auxiliary tables free) charged once; expected total work = setup + `E[T]*(per-pool work)` + validation. If a trial detector has accepted-subset density `rho`, replace `mu` by `rho*mu`; `E[T] <= 1 + 1/(rho*mu)`, so vanishing `rho` kills the budget.
- **Validation:** on candidate support, recompute/verify six-point sum (`5` group additions, already matched by detector), compute `C_S` mod `r`, reject if 0, modular inverse `C_S^(-1)`/`x=-A_S/C_S` (`O(log r)` modular ops extended Euclid or Fermat), verify `xP=Q` (one scalar multiplication ~`1.5 log r` group ops; or one lookup in a full table only if such table memory already charged). Per accepted hit `O(log r)` group/field ops, negligible vs per-pool cost at large `b`, but charged. Detector false positives are impossible if exact arithmetic is correct; validation check catches implementation errors.
- **Memory peak:** labels `6b k` bits + points `6b k` bits + pair table `M(4k+2 log2 b)` bits = `O(N log r)` bits per pool (e.g., at `r~2^255`, `log2` memory bits ~94.11; `M~2^84`, so hundreds of millions of terabytes: asymptotic research regime, not practical hardware).

### 6.3 Numeric projections at `b=ceil(r^(1/6))`, `N=b^2`

Exact integer `b=ceil(r^(1/6))`; log2 columns floating estimates, audit only (no claim a near-linear detector exists, nor that these sizes are practical):

| r (prime) | log2 r | b | log2 N | log2 M | log2(M^2) | log2(E*M^2) | log2(E*S) | log2 sqrt(r) (rho/BSGS) | log2 memory bits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2^61-1` | 61.00 | 1150 | 20.33 | 19.33 | 38.67 | 41.84 | 61.17 | 30.50 | 27.40 |
| `2^127-1` | 127.00 | 2,353,974 | 42.33 | 41.33 | 82.67 | 85.84 | 127.17 | 63.50 | 50.44 |
| `2^255-19` | 255.00 | 6,219,777,023,951 | 85.00 | 84.00 | 168.00 | 171.17 | 255.17 | 127.50 | 94.11 |

At `r~2^255`, `mu≈0.125`, `s_lb≈1/9`, `E[T]<=9`: random bits per pool `log2(6b*255)≈53.08`, point generation `log2(5.25 b*255)≈52.89`, pair formation `log2(3M)≈85.58`, pair-table memory `~2^94` bits, hash detection `~2^171` group ops expected (vs Pollard rho `~2^127.5`, direct triple scan `~2^255`). The one-target budget `N^(1+o(1))≈2^85` is **not** achieved by direction 03's own search; it requires a separate detector near-linear in `M` with nonvanishing accepted density. Directions 01-02 are exactly attempts at such detectors and currently stop: 01 at a dense degree-`N` bivariate expansion with `Theta(N^2)` entries; 02 if the subresultant requires the quadratic list of differences.

### 6.4 Relation rank, target descent, and stopping rule

- **One informative row = one target relation.** Every entry label involves both `P` and `Q`; an accepted support gives `C_S x = -A_S mod r` with `C_S!=0`. The `1x1` coefficient matrix has rank 1 (full column rank); `x=-A_S/C_S` directly. There is **no** factor-base relation matrix, no rank accumulation/alias removal/sparse solve, and **no separate target descent**: the row is already a target relation. If multiple hits occur, each independently gives the same `x`; stopping at the first accepted hit is valid. Rejected cancelled rows (`C_S=0`) cost `O(1)` to discard; fraction `1/r` of zero-sum supports (1/3 at `r=3` tiny-r exact; negligible at scale).
- **Stopping rule:** fix the detector's accepted support subset `A` independent of outcomes, density `rho=|A|/S_tot`. Markov gives `Pr[hit in A]<=rho*mu`; pairwise independence on `A` gives `Pr[hit in A]>=rho*mu/(1+rho*mu)`. If `rho->0`, success vanishes linearly and `E[T]>=1/(rho*mu)` diverges; **stop**. If `rho>=rho0` fixed constant, success is `Theta(1)` at `mu~1/8` (`>=rho0*mu/(1+rho0*mu)`), so it remains a constant multiplier with `O(1)` restarts. Our entry/infinity loss gives `rho=1-O(b/r)=1-O(r^(-5/6))`; generic pair-sum position rejection gives `rho=1-O(M^2/r)=1-O(r^(-1/3))`; both pass asymptotically. Tiny-r exact losses (`3b>=r-1`) are finite-size exceptions, not vanishing-density detector failures; any detector that filters to a vanishing fraction of supports (e.g., extra global generic-position conditions of probability `o(1)`, or post-hoc selection) must be stopped.

---

## 7. Proof vs toy vs open

| Item | Status |
|---|---|
| Pairwise independence of `(Y_S,C_S)` for distinct supports under iid uniform labels | `[PROVED]` (constructed bijection argument + exact 26-overlap-type count check) |
| Mean `mu=C(b,2)^3(r-1)/r^2`, lower bounds `mu/(mu+1-p) >= mu/(1+mu)`, restart/tail bounds | `[PROVED]` |
| Mutual independence / binomial law; higher-order rank relations | `[PROVED]` false; exact rank-3 four-support example |
| Zero/cancelled coefficients exact counts, forced-nonzero `p'=p-1/[r^2(r-1)^5]`, all-`c=0` collapse | `[PROVED]`; `[TOY]` controls agree |
| Infinity ratio `rho_inf`, clean-pool probability, deletion lower bounds, pair-sum collision union bounds | `[PROVED]`; exact tiny-r deletion counts `[EXACT]`; MC rates `[TOY]` |
| Clean exact tiny-r success counts (r=3,5; b=2,3,4) | `[EXACT]` (full `r^(6b)` label space via exact rank enumeration) |
| Tiny ordinary-curve full label brute force r=3,b=2 | `[EXACT]` (531,441 actual curve label tuples) |
| Monte Carlo fresh success, cancellations, actual-curve recovery, planted hits/misses, reuse defects, zero controls | `[TOY]` finite-size evidence, not a proof at cryptographic scale |
| One-row rank-1 solve `x=-A_S/C_S`; cost formulas; stopping rule | `[PROVED]` conditional on model/labels; no solving overhead beyond validation |
| Near-linear-in-`N` detector (`M^(1+o(1))`) with nonvanishing accepted density achieving budget `N^(1+o(1))` | `[UNRESOLVED]` (directions 01-02; 01 stops at dense degree-`N` expansion `Theta(N^2)`, 02 stops at quadratic differences) |
| Practical ECDLP, `O(n^(1/3))` algorithm, generic leading-constant improvement | **Not claimed / no evidence** |

**Ceiling statement.** Direction 03 delivers a rigorous **constant success multiplier for 01-02**: at `b~r^(1/6)`, informative labeled six-term witnesses exist with probability at least `~1/9` (mean `~1/8`), so up to ~9 fresh pools suffice in expectation, and one accepted informative row solves the one-target ECDLP directly. It delivers **zero search saving alone**: the direct hash 3SUM detector is `Theta(r^(2/3))`, worse than Pollard rho `r^(1/2)` and far above `N^(1+o(1))=r^(1/3+o(1))`; the required sub-quadratic-in-`M` detector remains the open problem.
