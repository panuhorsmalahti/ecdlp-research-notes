# C11-27: Component-aware soundness for randomized batched verification on composite moduli

**Date:** 16 Dec 2026
**Scope:** Cheap follow-up to C10-E20 (Idea 20 batched verification). Checked against the official v1.3 binary-field DLP preprint sources in `temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\` (`adaptive.tex`, `randomized.tex`, `fast.tex`, `space.tex`, `solution.tex`, `parameters.tex`, `cost.tex`, `checks.tex`) and against `C10_BINARY_SOLVE_VERIFY_OPTION.md`, `c10_binary_solve_verify_toy.py`, `c10_binary_solve_verify_output.txt`.

**Deliverables (new only; no existing file modified):**

- `C11_COMPONENT_VERIFY_OPTION.md` (this note)
- `c11_component_verify_toy.py`
- `c11_component_verify_output.txt`

**Reproduction (from `workspace`):**

```text
python c11_component_verify_toy.py > c11_component_verify_output.txt
```

Recorded run: **internal runtime 1.057 s**, exit code 0, Python 3 stdlib only, deterministic seed `20261216`; only the final runtime line varies. Script is entirely ASCII.

**Claim discipline:** Toy cyclic groups `D <= 4050` are diagnostics only. No cryptographic-scale runtime, no `O(n^(1/3))`, no sub-rho, no practical ECDLP claim, and no claim of an algorithmic speedup to the binary-field DLP preprint is made. The preprint itself explicitly makes no practical-efficiency claim at large input sizes (`main.tex` lines 137-153). The three layers below are kept separate throughout: **(T) theorem/analytic proof**, **(E) exhaustive exact enumeration**, **(S) seeded simulation**.

---

## 0. Verdict summary

| Question | Answer |
|---|---|
| Uniform-coefficient component theorem | **True and exact.** In cyclic order `D`, for fixed residuals `E_z=g^{e_z}` generating `H=<E_z>` of order `h`, independent uniform `r_z mod D` give `Pr[prod E_z^{r_z}=1] = 1/h`. For `D=prod_i q_i` (`q_i=p_i^{a_i}`), `Pr=prod_i 1/h_i` where `h_i` is the order of the image of `H` in `C_{q_i}`; detection failure is governed by component orders, not by `D` alone. |
| Error families | Order-2 component only: exact failure `1/2` (only parity matters). Small odd prime `p`: at most `1/p`. High prime power `p^a`: shallow residual of order `p^b` (`b<=a`) gives `1/p^b`, e.g. `1/3` in `3^4` or `1/5` in `5^2`, **not** `1/p^a`. Several incompatible CRT components: failure is the **product** of reciprocals of their orders (e.g. `1/(2*3*5*7)=1/210`), strictly better than any one component under independent uniform coefficients. Non-generator/nonunit residuals are covered by `|H|` with no coprimality hypothesis. |
| Nonuniform coefficients | Exact law is `Pr[accept]=mu({r: <r,e>=0 mod D})`. Truncated `U[0,R)` can raise or lower failure (order-2 `k=3`: `R=3` gives `14/27`, `R=5` gives `63/125`; order-81 in `3^4`: `R=2` gives `1/8` vs `1/81`; `R=5` gives `1/125`). Unit-only coefficients fix parity: order-2 `k=3` gives failure `0`, `k=2` gives `1`. Correlated/shared `r_z=r` can make failure `1` when component coefficients sum to zero (e.g. order-3 `[1,-1]`, order-5 `[1,2,3,4]`, shallow order-3 in `3^4`, pairwise `[105,105,70,140]` in `D=210`). Parity-biased law: `(1+(1-2*pi)^k)/2`. |
| Adaptive resampling | Proper repetition (`t` fresh batches, all must pass): failure `(1/h)^t`. Post-selection (`OR`/accept if any of `T` passes): `1-(1-1/h)^T`. Resample-until-pass: failure `1`. Residual chosen after seeing `r`: failure `1` (toy `20000/20000` with nonzero residual). Localization witness identity is selection-biased by component order/test order (exact `3/5` vs `2/5` in toy, simulation `0.5767/0.4233`), but one-sided soundness is preserved. |
| Deterministic small-component policy | For target failure `eps`, trial-divide `D` only up to `B=ceil(1/eps)` to get `S` (product of full prime powers `p^a || D` with `p<=B`) and unfactored cofactor `D/S` with all primes `>B`. Deterministically verify the `S`-component per candidate via `W_z=V_z^{D/S}` and `W_w^{beta_z}=W_z^{beta_w}` for all `z`; if this passes, residual lies in the large cofactor and one uniform batch has failure `<1/B<=eps`. No full factorization needed. If `S=D`, this check **is** the exact per-`z` test and any batch check is pure overhead. |
| Preprint context | In `adaptive.tex` the modulus `D>1` divides `L`, where `M=S_0 L`, `S_0` contains all full prime powers of `M=2^n-1` at primes `<=2q` (found by trial division), and `L` is explicitly **not factored** (`parameters.tex` lines 23-27). Hence `D|L` is odd and has all prime factors `>2q`: order-2 and small-prime components do not occur in the adaptive `D|L` path, and uniform batching already has failure `<=1/l_min(D)<=1/(2q)` with no additional factorization. Component awareness matters if verification is applied at a modulus retaining small-prime powers (e.g. full `M`), for general composite `D`, or if one wants tighter per-component guarantees requiring `h_i`/factorization. |
| Cost / stopping verdict | Full factorization is not needed for the uniform bound or for the trial-divided policy; requiring it for soundness would risk dominating and triggers the stopping rule. Deterministic small-part checking plus precompute beats exact only when `S` is small enough relative to `D` and amortized over candidates; when `S=D`, or repeated-batch cost `t*batch` reaches exact cost `~3m ell`, or a deterministic/Las Vegas certificate is required, deterministic adaptive `eq.(adapt-test)` or the existing Las Vegas check is already cheaper (same `~3m ell` group mults, no randomness/factorization, exact witness/output). **Stop the advertised speedup; retain the component theorem and policy as soundness housekeeping.** |

---

## 1. Source inspection: residuals, composite moduli, existing exact verification

### 1.1 Adaptive test and local witness (`adaptive.tex`, Sec. `sec:witness`, lines 43-72)

- Current modulus `D>1` divides `L`; `G_z=N_{J/F}((alpha+z)/(alpha+z_0))` and `V_z=G_z^{M/D}` lie in the order-`D` subgroup (`fast.tex` Sec. `sec:digits`). The true order-`D` logs are `beta_z^*` up to a common unit.
- For candidate scalars `beta=pi x` with a unit coordinate `beta_w`, eq. `(adapt-test)` tests `V_w^{beta_z}=V_z^{beta_w}` for **every** `z`. Success implies `beta_w^* beta = beta_w beta^* mod D`; primitivity gives a unit scale.
- On failure at `z`, the three grids for `z,w,z_0` supply a genuine nonzero row witness; this is exact and returns a specific failed `z`.
- Nonzero nonunits in the elimination are handled by splitting at `g=gcd(D,z)` (`fast.tex` eq. `(split)`, lines 270-284 and `space.tex` lines 75-79): retained moduli are strictly smaller, pairwise coprime, and cover all prime divisors of `D`; powers of primes may be discarded. "At a changed modulus recompute the `V_z` and repeat the test if necessary. The fields and `G_z` are fixed." Test cost after preparing `V_z` is `\widetilde O(q n log D)` bits; `V_z` preparation is `\widetilde O(q n^2)` bits per modulus (`adaptive.tex` lines 65-70).

### 1.2 Composite order facts from the preprint

- `parameters.tex` lines 15-27: `d=2n`, `s=2^{ceil(log2(32d))}`, `q=s^2`, `M=2^n-1`, `N=q^d-1`; `M=S_0 L`, `S_0` is the product of full prime powers of `M` at primes `<=2q`, found by trial division; `gcd(S_0,L)=1`; **"The factor `L` will not be factored."**
- Consequently every prime of `L`, and of every `D|L` used in `adaptive.tex`, is `>2q` (and odd). Terminal moduli `D` after splitting can be composite and unfactored; the algorithm never needs their factorization.
- `solution.tex` lines 33-50: primitive projection is assembled over coprime moduli selected by `m'=gcd(m,b^{ceil(log2 L)})` and CRT; no single coordinate is a unit on every component. Lines 105-131: small prime powers `p^a || S_0` are handled separately by `p`-power digit logarithms; `L` is handled by the large-component congruence. `space.tex` lines 107-119 uses pairwise checks `G_i^{M/D c_j}=G_j^{M/D c_i}` modulo composite `D`.

### 1.3 Existing exact checks (`randomized.tex` lines 165-181)

- Find `e_z` with `sum e_z beta_z = 1 mod L` (reject trial if impossible); form `v=prod V_z^{e_z}` with `V_z=G_z^{S_0}`; require `v^{beta_z}=V_z` for all `z`. This is **exact**, uses `O(q)` field powers, no factorization, and every correct table up to a common unit passes.
- Thus both existing variants already verify exactly: the deterministic adaptive test (per-`z`, returns failed `z` and local witness) and the Las Vegas variant (exact check; randomness is in trial generation, not acceptance). Any Monte Carlo batch layer must justify its extra cost against these.

---

## 2. Formal component-aware analysis (T: theorem)

### 2.1 Setup

Let `C=C_D=<g>` be cyclic of order `D>1`. Let `gamma_z=beta_z^* mod D` be the logs of `V_z` relative to `g` (absorbing a common unit into `g`), so `V_z=g^{gamma_z}`. For a candidate `beta_z`, define residuals

```text
E_z = V_w^{beta_z} V_z^{-beta_w} = g^{e_z},
e_z = gamma_w beta_z - gamma_z beta_w  (mod D),   z in Omega.
```

All `E_z=1` is exactly `eq.(adapt-test)`. For coefficients `r_z in Z/DZ`, the batched check is

```text
prod_z E_z^{r_z} = g^{sum_z r_z e_z} = 1  <=>  sum_z r_z e_z == 0 (mod D).
```

Let `H=<E_z : z in Omega> <= C`, `h=|H| = D/gcd(D,e_1,...,e_m)`, where `m=|Omega|`. (One may omit `z=w` since `e_w=0`; keeping it does not change `H`.) `E_z` are fixed before the coefficients are drawn in the nonadaptive model.

### 2.2 Theorem 1 (uniform coefficients; exact component form)

Let `r_z` be independent uniform in `Z/DZ`. Then

```text
Pr[prod_z E_z^{r_z} = 1] = 1/h  = 1/|H|.
```

If `D=prod_{i=1}^s q_i` with `q_i=p_i^{a_i}` pairwise coprime prime powers, then `C_D = prod_i C_{q_i}`. Let `H_i` be the image of `H` in `C_{q_i}` and `h_i=|H_i|`. Then `h=prod_i h_i` and

```text
Pr[false accept] = prod_i (1/h_i),      Pr[detect] = 1 - prod_i (1/h_i).
```

Equivalently, with `e_z^{(i)}=e_z mod q_i`, `h_i = q_i / gcd(q_i, {e_z^{(i)}}_z) = p_i^{a_i-u_i}`, where `u_i=min(a_i, min_{z:e_z^{(i)}!=0} v_{p_i}(e_z^{(i)}))` (and `u_i=a_i` if all `e_z^{(i)}=0`).

**Proof.** `phi:(Z/DZ)^m -> H`, `r |-> prod_z E_z^{r_z}`, is a surjective group homomorphism (abelian group). Every fiber has size `|ker phi| = D^m/h`; the identity lies in the image, so the accepting tuples number `D^m/h` and the probability is `1/h`. CRT identifies `(Z/DZ)^m` with `prod_i (Z/q_iZ)^m` bijectively, and `H` with `prod_i H_i`; the accepting event is the intersection of the independent component events, giving `prod_i 1/h_i`. The valuation formula follows because `C_{q_i}` is cyclic of order `p_i^{a_i}`: the subgroup generated by elements of `p`-adic valuations at least `u_i` has order `p_i^{a_i-u_i}`. If all `E_z=1`, `h=1` and acceptance is `1` (correct acceptance, not a false accept). `QED`

**Immediate corollaries (fixed residual vector, uniform coefficients):**

1. **Support restricted to components `J`:** if `E_z` has trivial `i`-component for all `i not in J` and every `i in J` has `h_i>1`, then failure is `prod_{i in J} 1/h_i`. In particular:
   - **order-2 component only:** `h=2`, exact failure `1/2`; the check sees only the parity of `sum r_z e_z`; only parity of coefficients matters.
   - **single small odd prime `p` component:** failure `1/p^b` (`1<=b<=a`); in particular `<=1/p`. If the component is order `p` and coefficients are uniform, exact `1/p`.
   - **single high prime-power `p^a` component:** residual order `p^b` (`b=a-u`, shallow means small `b`) gives failure `1/p^b`, independent of the unused higher powers; e.g. `a=4,b=1` gives `1/3`, while a component generator `b=4` gives `1/81`.
   - **several components:** failure is the product `prod 1/h_i <= prod 1/p_i`, strictly smaller than each individual factor when at least two nontrivial components are present; CRT components cannot cancel each other under independent uniform coefficients.
2. **Non-generator/nonunit residuals:** no coprimality of `e_z` with `D` is needed; only `gcd(D,e_1,...,e_m)` and the component valuations matter. A proper subgroup `H` has larger failure `1/|H|` than a generator's `1/D`.
3. **Worst case with known lower bound:** if every prime factor of `D` is `>B`, then any nontrivial `E_z` has order at least the smallest prime divisor of `D`, which is `>B`; hence failure `1/h < 1/B`. Without component-specific information, `1/h <= 1/l_min(D)`, where `l_min(D)` is the smallest prime divisor. For `D|L` in the preprint, `l_min(D)>2q`, so failure `<1/(2q)`.
4. **Order-2 parity formulas (uniform special case):** if `D` is even and residuals are nontrivial only in the `2`-component, write `b_z=e_z mod 2 in {0,1}`, `k=# {z:b_z=1}`. Acceptance iff `sum_{z:b_z=1} r_z == 0 mod 2`. Uniform `r_z mod D` gives failure `1/2` for every `k>=1`; the test's information is exactly one parity bit.

### 2.3 Theorem 2 (nonuniform, truncated, correlated coefficients)

Let `mu` be any distribution on `(Z/DZ)^m` independent of the fixed residuals. Then exactly

```text
Pr[accept] = mu({r : sum_z r_z e_z == 0 mod D}).
```

For independent coordinates with laws `mu_z` (not necessarily uniform), the character formula is

```text
Pr[accept] = (1/D) sum_{t=0}^{D-1} prod_z hat mu_z(t e_z),
hat mu_z(a) = E_{r~mu_z}[ exp(2*pi*i*a*r/D) ].
```

Under CRT, let `delta_i = Pr[sum_z r_z e_z^{(i)} == 0 mod q_i]`. Always `Pr[accept] <= min_i delta_i`; equality `prod_i delta_i` holds when the CRT components of the coefficient vector are independent across `i` (e.g. iid `r_z` uniform mod `D`, or any coordinate-wise correlation built from uniform mod-`D` variables). For iid truncated coefficients `r_z ~ U[0,R)` (`R<D`), with Dirichlet kernel `hat U_R(theta)=(1/R) sum_{r=0}^{R-1} exp(2*pi*i*theta*r)`, component `i` has

```text
delta_i = (1/q_i) sum_{t=0}^{q_i-1} prod_z hat U_R(t e_z^{(i)}/q_i).
```

If `R` is a multiple of `q_i`, `r_z mod q_i` is uniform and `delta_i=1/h_i`; otherwise bias can increase or decrease failure. Key exact special cases:

- **Order-2 component, parity-biased iid:** `Pr[r_z odd]=pi`; with `k>=1` nontrivial order-2 residuals,
  `delta_2 = (1 + (1-2*pi)^k)/2`.
  Uniform parity `pi=1/2` gives `1/2`. Truncated `U[0,R)`: `pi=floor(R/2)/R`; if `R` even, `1/2`; if `R` odd, `1-2*pi=1/R`, so `delta_2=(1+R^{-k})/2`. Unit-only odd residues (`pi=1`): failure `1` if `k` even, `0` if `k` odd. All `r_z=r`: `1` if `k` even, `Pr[r even]` if `k` odd.
- **Shared coefficient `r_z=r` for all `z`:** aggregate is `E_1...E_m` raised to `r`, exponent `r*S`, `S=sum_z e_z mod D`; failure is `Pr[r*S==0 mod D]` (`1` if `S==0`, `gcd`-dependent otherwise). This can be better or catastrophically worse than `1/h`; e.g. order-3 `[1,-1]` has `S=0`, failure `1` for every distribution of `r`; shallow order-3 in `3^4` with three residuals of valuation 3 has sum `27+27+27=81==0 mod 81`, failure `1`.
- **Groupwise shared coefficients** (e.g. `r_0=r_1`, `r_2=r_3`): replace each group by the product of its residuals; failure is `1/|H_merged|`, which is `1` if every merged product is trivial (toy `[105,105,70,140]` with pairs `(0,1),(2,3)` gives `e_0+e_1=210==0`, `e_2+e_3=210==0`, failure `1` vs uniform `1/6`).
- **Unit-only coefficients:** sampling units mod `D` forces parity odd when `D` is even, fixing the order-2 component detection to `0` or `1` (as above), and biases any odd component according to the distribution of units mod `q_i`; rejection/gcd sampling is extra cost and does not restore the uniform theorem.
- **Truncated high prime-power component:** e.g. `3^4=81`, residual `e=50` mod `4050` (order 81), three effective indices: `R=2` gives failure `1/8` (only all-zero sum `0 mod 81`; max sum 3), `R=3` gives `1/27`, `R=4` gives `1/64`, `R=5` gives `1/125` (now below uniform `1/81`). Order-3 shallow residual `27+27+27`: `R=2` gives `1/4` (sum of three bits `==0 mod 3`), versus uniform `1/3`.

### 2.4 Adaptive resampling, adversarial dependence, and localization bias

- **Proper repetition:** drawing `t` independent fresh uniform vectors and accepting only if all pass gives failure `(1/h)^t` (residual fixed). **All-trivial residuals** (`h=1`) always pass all `t` batches: `0` false rejects.
- **Post-selection / OR / multiple testing:** accepting if *any* of `T` independent batches passes gives failure `1-(1-1/h)^T`, much larger than `1/h`; **resample-until-pass** gives `1` for every nontrivial residual. Reporting the batch that passes is adaptive stopping bias, not evidence.
- **Adaptive adversary:** if the residual vector may depend on `r` after `r` is drawn, the single-test theorem does not apply. In `D=90`, `m=2`, draw `r_1,r_2` and set `e=(r_2,-r_1) mod 90` (or `(1,0)` if `r=0`); then `e!=0` always and `r.e=0 mod 90` always, so failure is `1`.
- **Conditioning / selection in localization:** binary splitting with fresh coefficients at each node returns an index whose singleton test failed, so the returned index is always genuinely nontrivial (one-sided soundness, regardless of composite order or coefficient law, as long as the failed test computation is correct). However, the *identity* of the returned witness is biased by component orders and child test order. Example `D=90`, length 3, residuals `idx0=45` (order 2), `idx1=0` (trivial), `idx2=30` (order 3): at the root node both children nontrivial; test left first, then right if left passes, retry if both pass. Conditional on eventual return, `P(return 0)=(1/2)/(1/2+1/3)=3/5`, `P(return 2)=(1/2*2/3)/(5/6)=2/5`, `P(return 1)=0`. Order-2 residuals falsely pass more often, so the retry loop and child order distort which failing witness is reported, without ever reporting a trivial index. Root false accepts are `1/h` per root check; both-child-pass retry probability is `<=1/h_parent` under uniform coefficients (`1/6` here), expected retries `(1/6)/(5/6)=1/5` at the top node plus right-subtree retries.

### 2.5 Deterministic small-component policy (algorithm and proof)

Input: composite `D>1`, target false-accept bound `eps>0` (or fixed threshold `B=ceil(1/eps)`; any `B>=1/eps` works, larger `B` means more trial division but smaller leftover).

1. **Trial division to `B` only.** Factor out of `D` all full prime powers `p^a` with primes `p<=B`: `S=prod_{p<=B, p^a||D} p^a`, `D'=D/S`, `gcd(S,D')=1`. Every prime of `D'` is `>B` (if `D'>1`). Stop trial division at `B`; **do not factor `D'`**. Cost: `O(B)` trial divisions / `O(pi(B))` primes, independent of the size of the remaining cofactor.
2. **Deterministic small-part check.** Here `D/S=D'`. Precompute `W_z = V_z^{D/S}` for all `z` once per modulus `D` (if `S=1`, `W_z=V_z` and no work; if `S=D`, `W_z=V_z`). For each candidate, test
   `W_w^{beta_z} = W_z^{beta_w}` for **every** `z` (exponents reduced mod `S`, since `W_z^S=1` iff `S`-component order divides `S`: indeed `W_z^{S}=V_z^{D}=1`).
   This equals checking `(E_z)^{D/S}=1` because `(V_w^{beta_z}V_z^{-beta_w})^{D/S}=W_w^{beta_z}W_z^{-beta_w}`. Raising to `D/S` kills the `D'`-component (order divides `D'`) and is an automorphism on the `S`-component (since `gcd(S,D')=1`), so `E_z^{D/S}=1` iff the `S`-component of `E_z` is trivial. Hence the test is an exact deterministic check of all small-prime components, and on failure it returns a failed `z` with the same three-grid witness as `adaptive.tex` (and no randomization).
3. **Random large-cofactor batch.** If the small-part check passes, every residual `E_z` lies in the `D'`-component. If all residuals are trivial, every batch passes. Otherwise `h=|H|` is the order of a nontrivial subgroup of `C_{D'}`, hence `h>=p` for some prime `p>B`, so `h>B` and one uniform batch has failure `1/h<1/B<=eps`. (Alternatively run the batch on full `D`; the `S`-projection is already zero, so acceptance probability is still `1/h<1/B`.)
4. **If `S=D`** (`D'=1`), step 2 is exactly the full deterministic per-`z` test `V_w^{beta_z}=V_z^{beta_w}` modulo `D`; no random batch is needed or beneficial.
5. **If deterministic check is not used:** with known lower bound `B0` on all prime factors of `D` (e.g. `B0=2q` for `D|L`), `t=ceil(log(1/eps)/log B0)` fresh uniform batches suffice: failure `<=B0^{-t}<=eps`. If a weak small component with known `h_i` exists, `t>=ceil(log(1/eps)/log h_i)` is needed, or deterministically check that component. If neither `B0` nor factorization/orders are known, no nontrivial worst-case bound below `1/2` can be certified from `D` alone without factoring/trial division.
6. **Order of costs:** step 2 costs per candidate `~3m log2 S` group multiplications (two `log2 S`-bit exponentiations per `z`) plus precompute `~1.5m log2(D/S)` per modulus; step 3 costs one batch (or `t` batches). All costs are compared in Sec. 4.

---

## 3. Toy experiments: exact enumeration and simulation

All counts are in `c11_component_verify_output.txt`; the script prints exact fractions from DP/closed forms separately from simulated accept counts. `h_i` printed in Part 1 are component subgroup orders in factor order.

### 3.1 Part 1: uniform coefficients, exact theorem vs exhaustive enumeration vs simulation

- **33 cases** (`D in {6,12,18,30,36,45,90,210,4050}`), **620,000 nontrivial simulated trials** (20,000 each) with **121,984 accepts**, **8,000 all-trivial control trials** with **0 false rejects**, **15 exhaustive exact counts over 97,434 tuples**, all exact (`count*h=total`) and all simulated frequencies within `5 sigma +5` of `1/h`: **PASS**.
- Representative exact rows (exact `1/h`, exhaustive count, simulated accepts/trials):

| `D` | residual family | `h_i` -> `h` | exact failure | exhaustive | simulation |
|---:|---|---:|---:|---:|---:|
| 6 | order-2 only `[3,0,3]` | `2,1 -> 2` | `1/2` | `108/216` | `10004/20000 = .500200` |
| 6 | order-3 only `[2,4,0]` | `1,3 -> 3` | `1/3` | `72/216` | `6529/20000 = .326450` |
| 45 | order-3 dependent `[15,30]` | `3,1 -> 3` | `1/3` | `675/2025` | `.333750` |
| 45 | order-5 `[9,9]` | `1,5 -> 5` | `1/5` | `405/2025` | `.201400` |
| 45 | non-generator order 15 `[3]` | `3,5 -> 15` | `1/15` | `3/45` | `.064850` |
| 45 | generator order 45 `[1]` | `9,5 -> 45` | `1/45` | `1/45` | `.020850` |
| 30 | incompatible 2,3,5 `[15,10,6]` | `2,3,5 -> 30` | `1/30` | `900/27000` | `.034950` |
| 90 | order-2 only `[45,45,0,45]` | `2,1,1 -> 2` | `1/2` | - | `10055/20000 = .502750` |
| 90 | order-3 only `[30,60,0,30]` | `1,3,1 -> 3` | `1/3` | - | `.331000` |
| 90 | order-5 only `[18,36,0,18]` | `1,1,5 -> 5` | `1/5` | - | `.199000` |
| 90 | comps 2,3 `[45,30,0,0]` | `2,3,1 -> 6` | `1/6` | - | `.163350` |
| 90 | comps 2,5 `[45,18,0,0]` | `2,1,5 -> 10` | `1/10` | - | `.105050` |
| 90 | comps 2,3,5 `[45,30,18,0]` | `2,3,5 -> 30` | `1/30` | - | `.033350` |
| 4050 | single shallow order-3 in `3^4` `[1350]` | `1,3,1 -> 3` | `1/3` | `1350/4050` | `.332150` |
| 4050 | shallow order-3 in `3^4` `[1350,1350,0,1350]` | `1,3,1 -> 3` | `1/3` | - | `.333700` |
| 4050 | order-9 in `3^4` `[450,...]` | `1,9,1 -> 9` | `1/9` | - | `.109700` |
| 4050 | order-27 in `3^4` `[150,...]` | `1,27,1 -> 27` | `1/27` | - | `.037350` |
| 4050 | order-81 generator in `3^4` `[50,...]` | `1,81,1 -> 81` | `1/81` | - | `.011250` |
| 4050 | mixed valuations order-9 in `3^4` `[450,1350]` | `1,9,1 -> 9` | `1/9` | - | `.110450` |
| 4050 | shallow order-5 in `5^2` `[810,...]` | `1,1,5 -> 5` | `1/5` | - | `.199850` |
| 4050 | order-25 in `5^2` `[162,...]` | `1,1,25 -> 25` | `1/25` | - | `.040100` |
| 210 | comps 2,3 `[105,70]` | `2,3,1,1 -> 6` | `1/6` | `7350/44100` | `.166250` |
| 210 | comps 3,5 `[0,70,42,0]` | `1,3,5,1 -> 15` | `1/15` | - | `.068250` |
| 210 | comps 2,5,7 `[105,0,42,30]` | `2,1,5,7 -> 70` | `1/70` | - | `.014500` |
| 210 | comps 2,3,5,7 `[105,70,42,30]` | `2,3,5,7 -> 210` | `1/210` | - | `77/20000 = .003850` |
| 90,210 | all-trivial controls | `1` | accept `1` | - | `4000/4000` each, 0 false rejects |

The `1/lmin` column confirms `1/h <= 1/l_min(D)` in every nontrivial case but is often much looser than the component exact value (e.g. `D=4050` has `l_min=2`, bound `1/2`, while residuals only in the `3^4` component have exact `1/3`, `1/9`, `1/27`, or `1/81`).

### 3.2 Part 2: truncated, unit-only, parity-biased, correlated coefficient laws

**69 stress cases, 690,000 seeded trials (10,000 each), every case within `5 sigma+5` of exact DP/closed-form failure: PASS.** Exact and simulated values for all cases are in the output; the decisive patterns:

- **Order-2 component (`D=90`, residuals 45; `h=2`):**
  - uniform or `U[0,2)`: failure `1/2` (sim `.4936`, `.5067`); `U[0,3)` `14/27=.518519` (sim `.5146`); `U[0,5)` `63/125=.504`; `U[0,9)` `365/729=.500686`; `k=2` `U[0,3)` `5/9=.555556`.
  - odd units only: `k=3` failure `0` (sim `0/10000`; always detects), `k=2` failure `1` (sim `10000/10000`; never detects).
  - all `r_z=r` uniform: `k=3` failure `1/2`, `k=2` failure `1` (never detects); all `r_z=r`, `r in U[0,3)`: `k=3` failure `2/3` (sim `.6710`; passes iff `r` even).
  - parity bias `Pr[odd]=1/4`: `k=3` failure `9/16=.5625` (sim `.5636`); `k=2` `5/8=.625` (sim `.6263`).
- **Small odd-prime components (`D=90`):**
  - order-3 `c=[1,2,1]`: uniform `1/3`; `U[0,2)` `3/8=.375` (sim `.3738`); `U[0,3)` `1/3`; `U[0,4)` `11/32=.34375`; `U[0,5)` `42/125=.336`; odd units `1/3`. Single order-3: uniform `1/3`; `U[0,2)` `1/2`; `U[0,4)` `1/2`; `U[0,5)` `2/5`.
  - dependent `[1,-1]`: independent uniform `1/3`; shared `r_z=r` uniform or `U[0,2)` failure `1` (exact, sim `10000/10000`).
  - order-5 `c=[1,2,1]`: uniform `1/5`; `U[0,2)` `1/8=.125`; `U[0,3)` `5/27=.185185`; single order-5: `U[0,2)` `1/2`, `U[0,3)` `1/3`, `U[0,6)` `1/3`. Sum-zero `c=[1,2,3,4]`: independent uniform `1/5`; shared `r_z=r` uniform or `U[0,3)` failure `1` (sim `10000/10000`).
- **High prime-power components (`D=4050=2*3^4*5^2`):**
  - `3^4` order-81 `c=[1,1,1]`: uniform `1/81=.012346` (sim `.0127`); `U[0,2)` `1/8=.125`; `U[0,3)` `1/27=.037037`; `U[0,4)` `1/64=.015625`; `U[0,5)` `1/125=.008`; shared `r` uniform `1/27=.037037` (sum coefficients 3; order drops to 27). Cancel `c=[1,80]` (sum `81==0 mod 81`): independent uniform `1/81`; shared `r` failure `1` (sim `10000/10000`).
  - `3^4` shallow order-3 `c=[27,27,27]` (valuation 3, order 3): independent uniform `1/3`; shared `r` uniform `1`; `U[0,2)` `1/4`; single shallow order-3 `U[0,2)` `1/2`, `U[0,5)` `2/5`.
  - `3^4` order-27 `c=[3,3,3]`: uniform `1/27`; shared `r` uniform `1/9` (sum coefficient 9); `U[0,2)` `1/8`.
  - `5^2` shallow order-5 sum-zero `c=[5,5,5,10]`: uniform `1/5`; shared `r` failure `1`. `5^2` order-25 sum-zero `c=[1,4,20]` (sum 25): uniform `1/25`; shared `r` failure `1` (sim `10000/10000`).
- **Several incompatible CRT components (`D=210=2*3*5*7`, residuals `[105,70,42,30]`):**
  - uniform mod `D`: `1/210=.004762` (sim 50/10000 `.0050`); iid `U[0,2)`: `1/16=.0625` (sim `.0606`, 13.1x worse); `U[0,3)`: `2/81=.024691`; `U[0,5)`: `6/625=.0096`; `U[0,7)`: `24/2401=.009996`; `U[0,30)`: `1/180=.005556`; odd units only: failure `0` (sim `0/10000`; order-2 component forces rejection).
  - `[105,175]` (components 2,3): independent uniform `1/6`; shared `r` uniform `1/3` (sum 70, order 3). `[105,105,70,140]`: independent uniform `1/6`; pairwise shared `r` (`r0=r1`, `r2=r3`) failure `1` (sim `10000/10000`). All four `[105,70,42,30]`: shared `r` uniform `1/210` (sum 37 coprime to 210), shared `r in U[0,2)` failure `1/2` (uniform independent was `1/16`).

### 3.3 Part 3: adaptive resampling, adversary, controls, witness selection bias

Fixed residual `[45,45,45]` in `Z/90` (`h=2`), 20,000 trials per protocol:

| protocol | exact failure | simulated accepts | note |
|---|---:|---:|---|
| single batch, accept iff pass | `1/2` | `.4992` | proper; failure `1/h` |
| AND of `t=2` / `t=3` fresh batches | `1/4` / `1/8` | `.25355` / `.1257` | proper repetition `(1/h)^t` |
| OR of `T=2` / `T=3` batches, accept if any passes | `3/4` / `7/8` | `.7447` / `.87425` | post-selection bias `1-(1-1/h)^T` |
| resample until a batch passes (cap 100) | `1` | `20000/20000 = 1.0` | mean draws `2.0048`, max 18, exact mean `2` |
| adaptive adversary chooses `e` after `r` (`D=90,m=2`) | `1` | `20000/20000 = 1.0` | nonzero residuals in `20000/20000`; violates fixed-residual hypothesis |
| all-trivial controls (single/AND-3/OR-3/resample) | accept `1` | `20000/20000` | **0 false rejects** |

**Localization selection bias** (`D=90`, length 3, `idx0=45` order-2, `idx1=0` trivial, `idx2=30` order-3; 1500 root-retry+localization trials): root false passes `325` (exact mean/trial `0.200`, sim `0.217`); both-child-pass retries/trial `0.431` (exact `0.400`); observed false child accepts/trial `1.074`; average aggregate tests/trial `4.35` including root retries; returned index `idx0=865 (.5767; exact 3/5=.6)`, `idx1=0 (.0000; exact 0)`, `idx2=635 (.4233; exact 2/5=.4)`, **PASS**. Every returned index had nonzero residual; the witness identity is biased, the one-sided location guarantee is not.

### 3.4 Part 4: full protocol and recovery on composite moduli

Protocol: draw `t` fresh uniform root batches; if all pass, accept (false accept if residual nonzero, exact probability `(1/h)^t`); if any fails, run binary-splitting localization with fresh coefficients, retrying any node where both children pass. 6 scenarios, `t in {1,2}`, 300 trials each = **3,600 protocol trials**.

| scenario | `D` | len | `h` | t=1 false accepts / recovered / wrong | t=1 index dist | t=2 false accepts / recovered / wrong | t=2 index dist |
|---|---:|---:|---:|---|---|---|---|
| S1 mixed 2,3,5 | 90 | 8 | 30 | `8/300` / 292 / 0 | `0:145,3:111,5:36` | `1/300` / 299 / 0 | `0:151,3:104,5:44` |
| S2 mixed 2,3,5,7 | 210 | 16 | 210 | `3/300` / 297 / 0 | `1:149,4:96,9:39,13:13` | `0/300` / 300 / 0 | `1:162,4:102,9:31,13:5` |
| S3 `3^4` shallow, `5^2`, 2 | 4050 | 8 | 150 | `2/300` / 298 / 0 | `0:201,4:94,6:3` | `0/300` / 300 / 0 | `0:193,4:105,6:2` |
| S4 mixed 3,5 | 45 | 8 | 15 | `20/300` / 280 / 0 | `1:198,6:82` | `2/300` / 298 / 0 | `1:208,6:90` |
| S5 mixed 2,3 len16 | 6 | 16 | 6 | `68/300` / 232 / 0 | `2:123,11:109` | `6/300` / 294 / 0 | `2:181,11:113` |
| S6 order-2 only | 90 | 8 | 2 | `149/300` / 151 / 0 | `4:151` | `64/300` / 236 / 0 | `4:236` |

**Totals:** `3,600` protocol trials, `3,277` located/recovered, **`0` wrong locations**, `323` false accepts (exact sum expectation `318.45`), `165` root batch passes observed in recovered trials before a later rejecting batch (recovers after a root false accept on a multi-batch protocol), `4,823` both-child-pass retries, `6,383` observed false child accepts, `28,047` aggregate tests total (avg `7.79`). **All-trivial control** (`D=90`, len 8, `t=1` and `t=2`, 2,000 trials each): `4,000` accepts, **`0` false rejects**, `6,000` aggregate tests (exactly `2000*1+2000*2`). One-sided location soundness and recovery: **PASS**.

Note the bias in index distributions is visible: S3 (order-2 trivial residual at index 6 besides order-3 shallow at 0 and order-25 at 4) returns index 6 rarely (`3/300`), while S1 returns order-2 index 0 most (`145` of `292`), consistent with component order / test order selection bias; nevertheless all locations are truly nontrivial.

---

## 4. Cost accounting and stopping rule

### 4.1 Ledger

Let `m` be the number of indices, `ell=log2 D` bits, `eS=log2 S` for the trial-divided small-prime part `S` of `D` (primes `<=B=ceil(1/eps)`), `g(k)~1.5k` group multiplications per binary exponentiation. Counts below are operation-count model, not runtime.

| Cost item | Accounting |
|---|---|
| **Known order information** | `D` is known (`D|L` in `adaptive.tex`); `M=2^n-1=S_0 L` known, `S_0` small-prime power cofactor already extracted by trial division in `parameters.tex`. For `D|L`, all primes of `D` exceed `2q`, so `l_min(D)>2q` is known without factoring `L`; `S=1` relative to `B=2q`. |
| **CRT decomposition / factorization** | Full factorization of `D` or `L` is **not** used by the preprint and is not known in polynomial time here; uniform full batch needs no CRT split. To isolate weak components deterministically, trial division only up to `B=ceil(1/eps)` costs `O(B)` small-integer trial divisions (`pi(B)` primes), yields `S`, and leaves `D/S` unfactored with all primes `>B`. Cost of full factorization: not polynomially bounded/charged; if required for soundness, added decomposition may dominate -> **STOP**. |
| **Exponentiation (exact variants)** | Deterministic adaptive per-`z` test: `2m` exponentiations of `ell`-bit exponents = `~3m ell` gm, `m` table reads, `0` random bits; exact failed `z` and immediate 3-grid witness. Existing Las Vegas check (`randomized.tex`): build `v` (`~1.5m ell` gm) + `m` checks `v^{beta_z}=V_z` (`~1.5m ell` gm) = `~3m ell` gm plus `O(m)` gcd/Bézout scalar work; exact, no factorization. |
| **Exponentiation (batch)** | Naive single uniform batch: `~1.5m ell + 3 ell` gm (`m` exps for `prod V_z^{r_z}` plus two exps). Pippenger optimal window: `nw*(m+2*(2^w-1)+w)+3 ell` gm, `nw=ceil(ell/w)` (C10 model); e.g. at `m=2^27, ell=256, w=22, nw=12`: `1.711e9` gm vs exact `1.031e11` gm (`60.2x` fewer gm). Reads: `m*nw` streaming one window at a time (`12x` one scan) or `m` with `nw*2^w` bucket memory; no reuse across candidates; modulus change invalidates `V_z`. |
| **Deterministic small-part check** | Precompute `W_z=V_z^{D/S}` for all `z`: `~1.5m(ell-eS)` gm once per modulus (`0` if `eS=0` or `eS=ell`). Per candidate test `W_w^{beta_z}=W_z^{beta_w}` all `z`: `2m` exponentiations mod `S` = `~3m eS` gm. Exact for all small-prime components; failed `z` is exact, no localization needed there. If `S=D`, `small_chk=3m ell` = exact full test. |
| **Random coefficients** | Uniform batch: `m ell` random bits + `m` scalar mults mod `D` per batch; `t` repeats: `t m ell` bits; localization: fresh bits on shrinking subsets, total `~1.5m ell` (`~5.15e10` bits at paper scale). Unit-only sampling needs rejection/gcd tests plus parity/component bias; one shared `r` uses `ell` bits but can make failure `1`; truncated generation uses smaller integers but breaks uniformity and biases failure. |
| **Repeated checks** | `t` independent batches: cost `t*batch_gm`, failure `(1/h)^t` (proper AND). OR/any-of-`T`: failure `1-(1-1/h)^T`. Resample-until-pass: failure `1`. |
| **Recovery / resampling** | On a failed batch, binary splitting uses `O(log m)` aggregate tests with fresh coefficients; C10 localization model adds `~2.830e9` gm at paper scale (`1.65x` one Pippenger batch; `0.03x` exact per-`z` test), extra random bits `~5.15e10`, table reads `~20x` table scans, plus both-child-pass retries and root false-accept retries. Deterministic small-part failure avoids localization (gives failed `z`); exact/Las Vegas fallback on passing candidates still needed for deterministic certificates, and false intermediate acceptance in adaptive elimination needs rollback/recomputation. |

### 4.2 Model tables (operation arithmetic only; not a runtime or practicality claim)

**Table 4.1 (from output, small/medium models):** `batch_best = min(naive, Pippenger)`; `total_inf = batch + small_check` (precompute amortized), `total_Nc1` adds full precompute for one candidate at that modulus. `exact_gm = 3m ell`.

| m | ell | eS | exact_gm | naive_batch | batch_best | small_chk | precomp | total_inf | total_Nc1 | exact/total_inf | exact/total_Nc1 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 32 | 0 | 6144 | 3168 | pip(w=4) 880 | 0 | 0 | 880 | 880 | 6.98 | 6.98 |
| 64 | 32 | 8 | 6144 | 3168 | 880 | 1536 | 2304 | 2416 | 4720 | 2.54 | 1.30 |
| 64 | 32 | 16 | 6144 | 3168 | 880 | 3072 | 1536 | 3952 | 5488 | 1.56 | 1.12 |
| 64 | 32 | 24 | 6144 | 3168 | 880 | 4608 | 768 | 5488 | 6256 | 1.12 | 0.98 |
| 64 | 32 | 32 | 6144 | 3168 | 880 | 6144 | 0 | 7024 | 7024 | 0.875 | 0.875 |
| 256 | 64 | 0 | 49152 | 24768 | pip(w=5) 4391 | 0 | 0 | 4391 | 4391 | 11.19 | 11.19 |
| 256 | 64 | 16 | 49152 | 24768 | 4391 | 12288 | 18432 | 16679 | 35111 | 2.95 | 1.40 |
| 256 | 64 | 32 | 49152 | 24768 | 4391 | 24576 | 12288 | 28967 | 41255 | 1.70 | 1.19 |
| 256 | 64 | 48 | 49152 | 24768 | 4391 | 36864 | 6144 | 41255 | 47399 | 1.19 | 1.04 |
| 256 | 64 | 64 | 49152 | 24768 | 4391 | 49152 | 0 | 53543 | 53543 | 0.918 | 0.918 |

At `eS=ell/2` (`S` around `sqrt(D)`) naive batch + small check ties exact (`1.5m ell + 1.5m ell = 3m ell`); with Pippenger there is a modest margin before `S=D`, but only in group-multiplication count, while reads, random bits, and localization/resampling are extra. At `eS=ell` (`S=D`) deterministic check alone is exact and batch is pure overhead.

**Table 4.2 (paper-scale arithmetic, v1.3 basic parameters `d=512, s=16384, q=2^28`, `m~2^27`, `ell=256`; parameter arithmetic only, no end-to-end claim):**

- Exact per-`z` / Las Vegas: `~1.03079e11` gm. Naive batch: `~5.154e10` gm (`2x`). Pippenger best `w=22, nw=12`: `~1.711e9` gm (`60.2x` fewer gm), reads `1.611e9` (`12.0x` one table scan) streaming, random bits `3.436e10` (`34.36 Gbit`), `m` scalar mults.
- With small-part verification `S` (`eS=log2 S`):

| eS | small_chk gm | precomp gm | total_inf gm | total_Nc1 gm | exact/total_inf | exact/total_Nc1 | verdict |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0 | `1.711e9` | `1.711e9` | 60.2 | 60.2 | beats exact in gm only (reads/random/localization extra) |
| 32 | `1.288e10` | `4.510e10` | `1.460e10` | `5.969e10` | 7.06 | 1.73 | beats exact in gm only; single-candidate precompute erodes |
| 128 | `5.154e10` | `2.577e10` | `5.325e10` | `7.902e10` | 1.94 | 1.30 | beats exact in gm only |
| 256 | `1.031e11` | 0 | `1.048e11` | `1.048e11` | 0.984 | 0.984 | `S=D`: check IS exact; batch adds cost -> **STOP** |

- **Preprint special case `D|L`:** `S=1` relative to `B=2q=2^29`; single uniform batch failure `<=1/(2q)=2^-29=1.863e-9` with **no extra factorization/trial division**. For target `eps=2^-80`, `t=ceil(80/29)=3` fresh batches give failure `<=2^-87`; naive `t=3` costs `~1.546e11` gm (`1.50x` exact: worse -> **STOP naive repeats**); Pippenger `t=3` costs `~5.134e9` gm (`20.1x` fewer gm) but triples reads/random bits/root tests and still needs exact verification for deterministic/Las Vegas certificates.
- **If `D` has `l_min=2` and no deterministic small check:** `t=80` batches needed for `eps=2^-80`; naive `80` batches cost `40x` exact, Pippenger `80` batches cost `1.3x` exact (plus `80x` reads/randomness) -> **STOP**.
- **Trial division / factorization:** `B=2q=2^29` scans `~5.4e8` integers (`~2.7e7` primes); this is already part of `S_0` extraction in `parameters.tex`, marginal cost zero for `D|L`. Full factorization of `L` is not required and not known polynomial-time; requiring it for soundness would make added decomposition dominate -> **STOP**.
- **Localization extra:** C10-style geometric subsets (27 levels, ~1.5 tests/level) `~2.830e9` gm (`1.65x` one Pippenger batch, `0.03x` exact per-`z`), extra fresh random bits `~5.154e10`, reads `~20x` table scans; root false-accept retries and both-child-pass retries add more tests. On any accepted candidate a deterministic/Las Vegas exact check is still needed unless Monte Carlo error is accepted, in which case wrong intermediate columns/table entries require rollback and recomputation.

### 4.3 Comparison and stopping rule

- **Versus deterministic adaptive test (`adaptive.tex`):** already exact, `~3m ell` gm, no randomness, no factorization, no component analysis, returns failed `z` and three-grid witness directly. Component policy adds trial division up to `B`, precompute `W_z`, `3m eS` per candidate, t repeats or localization, and risk of adaptive-state corruption on false accepts. It wins in group multiplications only in a restricted regime (`S` small and amortized over many candidates at fixed `D`, fresh uniform coefficients, Monte Carlo error accepted with rollback); when `S=D` or `3m ell` small-check dominates, deterministic test is already cheaper.
- **Versus existing Las Vegas check (`randomized.tex`):** exact, `~3m ell` gm plus Bezout scalar work, no factorization, no false accept; wrong trials only affect runtime. Monte Carlo batch alters acceptance soundness and needs exact fallback, so it does not improve the Las Vegas guarantee.
- **Stopping rule applied:** (i) if soundness requires full factorization of `D`/`L` to know `h_i` or identify weak components, added decomposition may dominate -> stop; our trial-division policy avoids this for the large cofactor, but only if weak small-prime parts are checked deterministically or repeated enough; (ii) if deterministic small-component verification already covers `S=D` (check equals exact test) or its cost plus batch/localization/resampling is no less than deterministic residual verification `~3m ell`, stop advertising speedup and use the deterministic adaptive or Las Vegas check; (iii) in the preprint's `D|L` regime, even though uniform batching satisfies `1/l_min(D)<=1/(2q)` without factorization, the existing exact variants are preferable for correctness certificates and are already cheaper once randomness, reads, localization, and exact fallback are charged. **Stop the advertised speedup.**

---

## 5. Caveats and conclusion

- The component theorem requires a cyclic target group (true for the order-`D` subgroup of `F^×`), fixed residuals independent of `r`, and (for the exact product `prod 1/h_i` bound) independent uniform `r_z mod D` or CRT-product coefficient laws. Truncated/unit/correlated/adaptive laws can increase failure up to `1` or decrease it to `0`; exact probabilities are law-specific (Sec. 2.3 and Part 2 output).
- The toy models `E_z=g^{e_z}` in exponent arithmetic modulo `D <= 4050`; it does not implement `F_{2^n}^×` powering, `J^×`, interpolation, or the full adaptive elimination. It validates the probability theorem, exhaustive small-group counts, stress-law behavior, adaptive bias, localization/recovery, and the operation-count ledger only.
- The preprint's `L` is explicitly unfactored and all its primes exceed `2q`; hence factorization-free bounds hold there with no small-prime issue. The component-aware policy is relevant when batching is proposed for a general composite modulus or any modulus retaining small-prime power factors, and it shows exactly when deterministic small-component checks are required.
- No `O(n^(1/3))`, sub-rho, practical ECDLP, or transfer claim is made. Only the three new deliverables listed at the top were created; no existing workspace file was modified.

**Final toy summary (exact counts from `c11_component_verify_output.txt`):**

- Part 1 (uniform theorem): **33** cases, **620,000** nontrivial simulated trials (`121,984` accepts), **8,000** trivial control trials (`0` false rejects), **15** exhaustive exact checks (`97,434` tuples) all exact; all PASS.
- Part 2 (coefficient laws): **69** stress cases, **690,000** simulated trials, exact DP/closed-form vs simulation all PASS (order-2, small 3/5, high `3^4`/`5^2`, incompatible `2*3*5*7`; truncated, unit-only, parity-biased, shared, pairwise-correlated).
- Part 3 (adaptive bias): single/AND/OR/resample protocols match exact (`1/2`, `1/4`, `1/8`, `3/4`, `7/8`, `1/1`); adaptive adversary `20000/20000` false accepts; trivial controls `20000` trials `0` false rejects; witness selection bias `idx0 .5767` (exact `.6`), `idx2 .4233` (exact `.4`), trivial never returned.
- Part 4 (localization/recovery): **3,600** protocol trials, **3,277** recovered, **0** wrong, `323` false accepts (expected `318.45`), `4,823` both-child retries, `6,383` false child accepts, avg `7.79` tests; trivial controls `4,000` accepts, `0` false rejects.
- Part 5 (cost): paper-scale arithmetic exact `~1.031e11` gm, naive batch `~5.154e10`, Pippenger(w=22) `~1.711e9` (`60.2x` fewer gm); `D|L` `t=3` for `eps=2^-80`; localization extra `~2.830e9` gm; `S=D` or repeated-batch regimes trigger STOP.
- Total internal runtime **1.057 s** (saved output).
