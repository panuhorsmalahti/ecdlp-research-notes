# C12-16: sharp limits on short CM endomorphism annihilators and coefficient heights

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 16.  
**Published baseline:** `ecdlp-cm-lhalf-improvements/NOTE.md` (ordinary `j=0`/`j=1728` CM matrix gate, odd-block/admissibility hypotheses, conditional `sqrt(6)` constant).  
**Related predecessors:** `C12_ODD_DEGREE_COVARIANCE_OPTION.md` (C12-10), `C12_ODD_GENERATOR_OPTION.md` (C12-11), `C12_DEGREE_BUDGET_OPTION.md` (C12-12).  
**Deliverables (only these files were created):** `C12_ANNIHILATOR_LIMIT_OPTION.md`, `c12_annihilator_limit_toy.py`, `c12_annihilator_limit_output.txt`. No existing file was modified.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| Kernel divisibility | **PROVEN (group/order algebra):** for ordinary `E/F_p`, order-`n` point `P` with `p ∤ n` (odd prime `r` or odd squarefree composite `n`), and nonzero `alpha = A + B*tau in End(E)`: `alpha(P)=O` implies `n | N(alpha)=deg(alpha)` and `N(alpha) >= n`. No separability assumption on `alpha` is needed (`n != p` removes the inseparable `p`-power factor). |
| Exact annihilator condition | **PROVEN:** `alpha(P)=O` iff `alpha mod n` lies in `Ann(P)/nO`, an ideal of `O/nO`. Equivalently `alpha in Ann(P) = {beta in O : beta(P)=O}`, an ideal of `O` containing `nO`. For prime `r`: either `Ann(P)=rO` (all `A,B` divisible by `r`, index `r^2`, min norm `r^2`) or `Ann(P)` is an index-`r` ideal (a line `L(A,B)=0 mod r`, min norm `>= r`). For `r` inert in `O`: always `rO`; then `r | N(alpha)` forces `r^2 | N(alpha)` and `r | A,B`. For `r` split: `r | N(alpha)` only says `alpha mod r` lies on one of two lines; killing `P` requires the specific line of `P`, so `N(alpha) == 0 mod r` is necessary but **not sufficient**. For `r` ramified (or dividing the conductor/discriminant): one line; line-points have index-`r` annihilator, points outside the line have annihilator `rO`. |
| Coefficient-height lower bound | **PROVEN in any fixed basis:** `q(A,B)=A^2+TAB+DB^2 <= C_tau H^2`, `H=max(|A|,|B|)`, `C_tau=1+|T|+D`. Hence every annihilator endpoint has `H >= ceil(sqrt(N_min/C_tau)) >= ceil(sqrt(n/C_tau))` (with `N_min=N(alpha)>=n`); if `Ann(P)=rO`, then stronger `H >= r`. On an index-`r` line, `N_min = r*m` with `m>=1`; `m=1` iff that prime ideal is principal. Class-number-1 orders (`Z[zeta_3]`, `Z[i]`, `Z[2i]`) attain `N_min=r`; nonprincipal ideals can raise it (`O_-20`, `r=3`: `N_min=6>3`, inside Minkowski bound `8.541`). Height constants/bounds change with the basis (`C_tau`: Eisenstein 3, Gaussian 2; non-reduced unimodular bases 7 and 5; `O_-16` 5, `O_-20` 6), while `N(alpha)` and `N >= n` are basis-independent. |
| Place count and `t` signed steps | **PROVEN in the specified pure-step model:** canonical base-`Y` expansion of endpoint `(A,B)` has `t <= 4 m_places` steps and per-term quotient-factor count `h = max place+1 = floor(log_Y H)+1`. For **any** chain of `t` nonzero odd pure `I`/`J` steps with per-step quotient count bounded by `h`, each step satisfies `|d_k| <= (Y-2)Y^(h-1)`, so `t(Y-2)Y^(h-1) >= H`. Therefore with `H >= H_min`: `h >= 1 + ceil(log_Y(H_min/(t(Y-2))))` (and `h>=1` if `H_min <= t(Y-2)`); equivalently `t >= ceil(H_min/((Y-2)Y^(h-1)))`. A bound on `t` (or step sizes) is **essential**: more steps buy smaller `h`; at `t >= H_min/(Y-2)` one gets `h=1`. |
| Cancellation / nonorthogonal bases | **Verified exactly in toys + algebra:** same endpoint can have different `(t,h,L1,sum d_k^2)`; total `L1` alone does not determine max place (`L1=10, Y=5`: `[5,5]` has `h=2`, ten `[1]` steps have `h=1`); `sum d_k^2` can exceed/reach far above `N(endpoint)` (cancelled pair, or `N(1+zeta)=1` from two steps of total step-degree 2 in Eisenstein); nonorthogonal bases make coefficient height direction-dependent (`N(5,5)=25` vs `N(5,-5)=75`). The annihilator bound constrains `N(endpoint)` only, not path norms; it is one-sided (all multiples `k*alpha` are annihilators with growing norm/height). |
| Toy verification | **989 assertions, 0 failures**, deterministic stdlib runtime **0.220 s** (`c12_annihilator_limit_output.txt`). Covers 6 order lattices, 14 primes `<=47` modular forms, 23 finite-field annihilator cases (j=0, j=1728, non-maximal `O_-16` at `j=1/F_13`, `O_-20` at `p=41`; prime and composite odd orders; split/ramified/inert; full `E[r]` rational vs rational line), exact `E[r]` partitions, wrong-line counterexamples, cancellation/equal endpoints, basis geometry, place bounds, `t`-vs-`h` frontier, and log-domain ledger at `n=10^6,10^100,10^10000`. |
| Asymptotic sharpness | Under NOTE/C12-12 parameters, `h1 >= (1/2) log_Y r - log_Y t - O(1) >= d/2 - Theta(d/sqrt(L)) - O(1)` for tame `t`; additive gap in places is `Theta(sqrt(n)/L)=o(d)`, **not** `O(1)` under NOTE's rounding of `Y`. In the log2 time exponent the gap is `O(sqrt(n))=o(X_n)`. Inner window exponent `(h1/2)L >= (sqrt(6)/2 - o(1))X_n`, matching the published CM inner term `n^(d/4)` at leading order. |
| Ceiling optimality | **Within the stated pure-step cost proxy only:** `C_proxy(Y,h1)=Y^6 n^(h1/2)` has exponent `>= (6/alpha + alpha/4 - o(1))X_n`, minimized at `alpha=sqrt(24)` with value `sqrt(6) X_n`, the same leading constant as the published CM gate (`h1<=d/2`, `alpha=sqrt(24)`). The `Y^6` factor is imported from the published cost form and is **not** independently lower-bounded here; this is **not** a lower bound on Zhang's algorithm, on interval counts, or on general ECDLP algorithms. |
| Scope / non-claims | No generic-curve improvement, no `O(n^(1/3))`, no practical attack, no all-CM uniformity, no Lean formalization, no claim that place count implies interval count. Full analytic pipeline remains conditional on Zhang's framework as in `NOTE.md`. |

---

## 1. Formalization

### 1.1 Quadratic order lattice and norm form

Let `E/F_p` be ordinary with `End(E) = O`, an order in an imaginary quadratic field. Choose a fixed integral basis `(1,tau)` with

\[
\tau^2 - T\tau + D = 0,\qquad \Delta=T^2-4D<0,\qquad
\alpha=A+B\tau,\qquad
N(\alpha)=\alpha\bar\alpha=A^2+TAB+DB^2.
\]

Examples:

| order / basis | `T` | `D` | `Delta` | `q(A,B)` | `C_tau=1+|T|+D` | `(lam_min,lam_max)` of Gram |
|---|---:|---:|---:|---|---:|---|
| `j=0`, Eisenstein `(1,zeta)` | -1 | 1 | -3 | `A^2-AB+B^2` | 3 | `(0.5, 1.5)` |
| `j=1728`, Gaussian `(1,i)` | 0 | 1 | -4 | `A^2+B^2` | 2 | `(1,1)` |
| Gaussian non-reduced `(1,1+i)` | 2 | 2 | -4 | `A^2+2AB+2B^2` | 5 | `(0.3820, 2.6180)` |
| Eisenstein non-reduced `(1,2+zeta)` | 3 | 3 | -3 | `A^2+3AB+3B^2` | 7 | `(0.1972, 3.8028)` |
| `O_-16=Z[2i]`, basis `(1,2i)` | 0 | 4 | -16 | `A^2+4B^2` | 5 | `(1,4)` |
| `O_-20=Z[sqrt(-5)]`, basis `(1,sqrt(-5))` | 0 | 5 | -20 | `A^2+5B^2` | 6 | `(1,5)` |

The Gram matrix of `q` is `G=[[1,T/2],[T/2,D]]` with determinant `|\Delta|/4>0`. For every `(A,B)`:

\[
\lambda_{\min}(A^2+B^2)\le q(A,B)\le \lambda_{\max}(A^2+B^2),\qquad
q(A,B)\le C_\tau \max(|A|,|B|)^2,
\]

and `C_tau=1+|T|+D` is the exact maximum of `q` on the square `max(|A|,|B|)<=1` (attained at the corner with `sign(AB)=sign(T)`). A unimodular basis change `tau' = tau + k` (integer `k`) gives `T'=T+2k`, `D'=D+kT+k^2`, `C'=1+|T'|+D'`, `A'=a-kb`, `B'=b` if `alpha=a+b tau=A'+B' tau'`. It preserves `N` and the lattice, but changes coefficient height and `C_tau`. The toy verifies `q(A,B)<=C_tau H^2` and the Gram bounds exactly on a box and verifies the two unimodular changes on `[-12,12]^2`.

### 1.2 Exact condition for `alpha(P)=O`

Let `P in E(F_p)` have order `n` with `p ∤ n`, and let `0 != alpha in O`.

**Theorem 1 (norm divisibility).** If `alpha(P)=O`, then:

1. `n | N(alpha) = deg(alpha)`;
2. `N(alpha) >= n`;
3. if `alpha` is separable, `ker(alpha)(F_pbar)` has order `N(alpha)` and contains the subgroup `<P>` of order `n`.

*Proof.* For an ordinary curve, write an isogeny `alpha` as `alpha = alpha_sep ∘ phi_p` with `phi_p` a power of Frobenius (possibly trivial) and `alpha_sep` separable; then `deg(phi_p)` is a power of `p` and `#ker_red(alpha)=#ker(alpha_sep)=deg(alpha_sep)`. Since `alpha(P)=O`, `<P> subset ker_red(alpha)`, so `n | #ker_red(alpha)`. Hence `n | deg(alpha)` because `deg(alpha)/#ker_red(alpha)` is a power of `p` and `p ∤ n`. Since `alpha != 0`, `deg(alpha)>=n`. (Equivalently `N(alpha)=deg(alpha)` and `n | N(alpha)`.) `square`

**Exact annihilator.** Define

\[
\operatorname{Ann}(P)=\{\beta\in O:\beta(P)=O\}.
\]

This is an ideal of `O` containing `nO` (since `[n]P=O`), and `1 notin Ann(P)` (as `P != O`). The map `O/Ann(P) -> E`, `beta |-> beta(P)`, identifies `O/Ann(P)` with the `O`-submodule `O.P subset E[n]`. Thus

\[
[O:\operatorname{Ann}(P)] = |O.P|,\qquad n = |\langle P\rangle| \mid |O.P| \mid n^2.
\]

Hence `alpha(P)=O` **iff** `alpha in Ann(P)` **iff** `alpha mod n in Ann(P)/nO`. This is the exact lattice/ideal condition; `N(alpha) == 0 mod n` is only a consequence.

For prime `r` (with `r != p`), `O/rO` is a 2-dimensional `F_r`-algebra and the intermediate ideals between `rO` and `O` have index `r` or `r^2`:

* **Inert `r`** (`r` not dividing the conductor): `O/rO` is the field `F_{r^2}`. Every nonzero `P in E[r]` generates `E[r]` as an `O`-module, so `Ann(P)=rO`. Equivalently `alpha(P)=O` iff `A == B == 0 (mod r)`. Then `r | N(alpha) <=> r^2 | N(alpha) <=> r | A,B`; no nonzero line elements exist. Minimum norm is `r^2` (attained by `alpha=r`), minimum height is `r` in any basis.
* **Split `r`** (`r` not dividing conductor, `O/rO ~ F_r x F_r` with maximal ideals `p`, `pbar`): `E[r] = E[p] + E[pbar]`. If `P in E[p]\{O}` (the `p`-eigenspace), then `Ann(P)=p`, the index-`r` ideal given by one nonzero linear congruence `L_p(A,B) == 0 (mod r)`. If `P in E[pbar]`, `Ann(P)=pbar`. If `P` has nonzero components in both eigenspaces, `Ann(P)=rO`. The congruence `N(alpha) == 0 (mod r) <=> L_p(A,B)L_pbar(A,B) == 0 (mod r)` defines the union of both lines; it does **not** distinguish which line kills `P`.
* **Ramified `r`** (`r | Delta`, in particular `r | Delta_K`, `r` not dividing conductor): `O/rO ~ F_r[eps]/(eps^2)`, with unique index-`r` ideal `p=(eps)`. Points in `E[p]\{O}` have `Ann(P)=p` (line); points outside `E[p]` have `Ann(P)=rO`. The form `q mod r` is a square of a linear form; `r | N(alpha)` gives the unique line, and elements on that line need not kill points outside `E[p]`.
* **`r` divides conductor** (`r | f=[O_K:O]`, odd `r`): `O/rO ~ F_r[tau]/(tau^2)` is again local with a unique index-`r` ideal; `q mod r` has rank 1 (a square), so `r | N(alpha)` gives one line, and `Ann(P)` is either that ideal or `rO`. (General algebra; no separate odd-`r | f` finite-field curve is instantiated in the toy; the non-maximal toy `O_-16` has conductor 2 and odd prime `r=5` coprime to the conductor.)
* **Composite squarefree odd `n`**: our finite-field examples have cyclic odd `E(F_p)[n]` and `O.P=<P>`, so `[O:Ann(P)]=n`; `Ann(P)/nO` has `n` residue classes (a product of lines/zero components modulo the prime factors). In general `[O:Ann(P)]` can be any divisor of `n^2` between `n` and `n^2`, and `n | N(alpha)` remains necessary.

Toy partitions confirm all three prime behaviours on full rational `E[r]`:

* `j=0, p=43, E:y^2=x^3+3, #E=49, r=7` (split, full `E[7]` rational): the 48 exact order-7 points split as `6` nonzero in `ker(3+zeta)`, `6` in `ker(2-zeta)`, `36` generic with `Ann=7O`; the two kernels intersect only at `O`. For generic `P`, norm-49 elements such as `(3+zeta)^2=(8,5)` (which kill the eigenspace point and have `7^2 | N`) do **not** kill `P`.
* `j=0, p=37, E:y^2=x^3+9, #E=27, r=3` (ramified; full `E[3]` rational): 8 nonzero order-3 points; `2` in `ker(1-zeta)` with `Ann=(1-zeta)` (min norm 3, height 1); `6` outside with `Ann=3O` (min norm 9, height 3). Same partition at `p=109, #E=108`.
* `j=1728, p=101, E:y^2=x^3+x, #E=100, r=5` (split, full `E[5]` rational): 24 nonzero order-5 points: `4` in `ker(2+i)`, `4` in `ker(2-i)`, `16` generic with `Ann=5O`; `(2+i)^2=(3,4)` has norm 25 and kills the eigenspace point but not a generic point.
* Inert examples `j=1728 p=37 #E=36 r=3`, `j=1728 p=113 #E=98 r=7`, `j=0 p=31 #E=25 r=5`: for every exact order-`r` point, every nonzero pair with `0<N<r^2` fails to kill it (tested 24, 144, 84 pairs respectively), while `[r]` kills all; observed minimum over all annihilators in the enumeration box is `r^2` at `(r,0)` with height `r`.
* Wrong-line counterexample `j=1728 p=17 #E=26 r=13`: the 8 integer solutions of `a^2+b^2=13` split into 4 that kill `P` (`(-3,-2),(-2,3),(2,-3),(3,2)`) and 4 that satisfy `13 | N` but do not (`(-3,2),(-2,-3),(2,3),(3,-2)`). Thus exact `Ann(P)` is required, not just `r | N`.

### 1.3 Coefficient-height lower bound and basis geometry

Write `H=max(|A|,|B|)`. From `q(A,B)<=C_tau H^2` and `N(alpha)>=n`:

\[
H\ge H_{\min}:=\left\lceil\sqrt{\frac{n}{C_\tau}}\right\rceil
\quad\text{(general necessary bound)},\qquad
H\ge r\quad\text{if }\operatorname{Ann}(P)=rO.
\]

For an index-`r` ideal `p=Ann(P)`, every nonzero `alpha in p` has `N(alpha)=r m` with integer `m>=1` (since `r | N`), and the minimum over `p\{0}` is `N_min(p)=r m_p`, where `m_p=1` iff `p` is principal. In a maximal order of class number 1 (`Z[zeta_3]`, `Z[i]`) every prime ideal is principal, so `N_min=r` exactly. In `O_-20=Z[sqrt(-5)]` (class number 2), `r=3` splits into two nonprincipal primes and `N_min=6=2*3`; for `r=7,23,43,47` observed minima are `14,46,86,94` respectively, while principal `r=5,29,41` have minima `5,29,41`. In `O_-16=Z[2i]` (class number 1) `r=5,13,...` split and attain `r`.

**Minkowski bound.** For an index-`r` ideal lattice `p` in `O`, covolume is `r * covol(O) = r sqrt(|Delta|)/2`. The disk of radius `R` has area `pi R^2`; if `pi R^2 > 4 r sqrt(|Delta|)/2`, it contains a nonzero lattice point. Hence

\[
r\le N_{\min}(\mathfrak p)\le \frac{2}{\pi}\sqrt{|\Delta|}\,r .
\]

For `O_-20`, `r=3`: `3 <= 6 <= (2/pi)sqrt(20)*3 = 8.541`. For Eisenstein `|Delta|=3`: upper `(2/pi)sqrt(3)r = 1.1027r`, actual `r`; Gaussian `|Delta|=4`: upper `(4/pi)r = 1.2732r`, actual `r`. So `N_min=r` can only be claimed to hold within `[r, C_Delta r]` unless the relevant prime ideal is principal (e.g. class number 1).

**Basis geometry.** Since `q` is positive definite, the condition `q(alpha)=N` defines an ellipse in `(A,B)` coordinates; `H` depends on the basis. The lower bound is correspondingly `sqrt(N/C_tau)`. Examples verified:

* `EIS -> EIS_NR` (`tau' = tau+2`): `alpha=5-zeta` has `N=31`, reduced coords `(5,-1)` height 5, new coords `(7,-1)` height 7; `C_tau` rises 3 -> 7 and `sqrt(31/C_tau)` drops `3.215 -> 2.104`.
* `GAU -> GAU_NR` (`tau'=tau+1`): `alpha=3+2i` has `N=13`, reduced coords `(3,2)` height 3, new coords `(1,2)` height 2; `C_tau` rises 2 -> 5 and `sqrt(13/C_tau)` drops `2.550 -> 1.612`.
* Minimizing over all annihilators of order-31 `P` on `j=0 p=43`: reduced basis min height 5 (lower bound 4); non-reduced `(1,2+zeta)` min height 4 (lower bound 3). For order-41 on `j=1728 p=149`: both reduced and non-reduced height 5, lower bounds 5 and 3. Thus a non-reduced/lopsided basis can weaken or occasionally lower the coefficient max; the degree bound `N>=n` is invariant, and all fixed-basis height statements carry `C_tau`.

### 1.4 Endpoint height, place count, and `t` signed steps

Let `Y>=3` be odd. For a nonzero integer `c`, write `|c|` in base `Y` and split every nonzero even digit `d` into `(d-1)+1` (both nonzero odd `<Y`). For an endpoint `(A,B)` (in the `I,J` basis), the canonical odd-step chain has steps `d_k = a_k Y^{j_k}` with `0<|a_k|<=Y-2` odd, all `d_k` odd nonzero, and:

* `t = t_I+t_J <= 4 m_places` steps (at most two odd digits per base-`Y` place per coefficient), where `m_places(H)=floor(log_Y H)+1` (smallest `m>=1` with `H<Y^m`) and `m_NOTE(H)=ceil(log_Y H)` (smallest `m>=0` with `H<=Y^m`). They satisfy `m_NOTE(H) <= m_places(H) <= m_NOTE(H)+1`, with equality `m_places=m_NOTE+1` exactly when `H` is a power of `Y`.
* Per-term quotient factor count `h = max_k(j_k+1) = m_places(H)`; factoring `C_{|d_k|,v}` via Zhang's composition identity gives `j_k+1` factors of the form `C_{b,w}` with `b<=Y`, so `h<=m_NOTE(H)+1` (and `<=m_NOTE(H)` when `H` is not a power of `Y`).
* `sum_k |d_k| >= H`; `sum_k d_k^2` is the sum of step degrees and is unrelated to `N(endpoint)` from above.

For an **arbitrary** chain of `t` signed pure `I`/`J` steps with nonzero odd integer digits `d_k` and per-step quotient count at most `h` (i.e. `j_k = floor(log_Y |d_k|)` satisfies `j_k+1 <= h`, which holds in particular if `|d_k|<Y^h`), we have `|d_k| <= (Y-2)Y^{h-1}` and therefore

\[
H\le \sum_{k=1}^t |d_k| \le t(Y-2)Y^{h-1}.
\]

Consequently, if the endpoint annihilates a point of order `n` (so `H>=H_min`, or `H>=r` when `Ann=rO`):

\[
\boxed{\ t(Y-2)Y^{h-1} \ge H_{\min} \ }
\]

so

\[
h \ge h_{\mathrm{lb}}(t):=
\begin{cases}
1, & H_{\min}\le t(Y-2),\\
1+\left\lceil \log_Y\!\dfrac{H_{\min}}{t(Y-2)}\right\rceil, & H_{\min}>t(Y-2),
\end{cases}
\qquad
t \ge t_{\mathrm{lb}}(h):=\left\lceil\frac{H_{\min}}{(Y-2)Y^{h-1}}\right\rceil .
\]

Equivalently `h >= 1 + log_Y H - log_Y t - O(1)`. Because each `d_k` is odd, `sum` of `t` odd digits has parity `t mod 2`; for two axes, `t_I == A (mod 2)`, `t_J == B (mod 2)`, `t >= (A mod 2)+(B mod 2)`, which sharpens small cases (e.g. endpoint `(5,0)` at `Y=5` cannot use `t=2` with `h=1`; `t=3` via `1+1+3` is minimal).

**What place count does and does not imply (exact toy counterexamples, `Y=5`):**

| endpoint | chain | `t` | max place | `h` | `L1` | `sum d^2` | `N(endpoint)` |
|---|---|---:|---:|---:|---:|---:|---:|
| `(1,0)` | `[+1I]` | 1 | 0 | 1 | 1 | 1 | 1 |
| `(1,0)` | `[+5I,-9I,+5I]` | 3 | 1 | 2 | 19 | 131 | 1 |
| `(5,0)` | `[+5I]` | 1 | 1 | 2 | 5 | 25 | 25 |
| `(5,0)` | `[+1I,+1I,+3I]` | 3 | 0 | 1 | 5 | 11 | 25 |
| `(10,0)` | `[+5I,+5I]` | 2 | 1 | 2 | 10 | 50 | 100 |
| `(10,0)` | ten `[+1I]` | 10 | 0 | 1 | 10 | 10 | 100 |

* Same endpoint `(1,0)`: cancellation inflates `L1`, `sum d^2`, `t`, and `h` while `N(endpoint)` stays 1.
* Same endpoint `(5,0)`, same `L1=5`: `h=2` with `t=1`, or `h=1` with `t=3`. `m_NOTE(5)=ceil(log_5 5)=1` (digit places 2). Thus **endpoint place count does not determine `h`** without a bound on `t` or step size.
* Same endpoint `(10,0)` and same `L1=10`: `[5,5]` has max place 1 (`h=2`), ten `1`'s have max place 0 (`h=1`). Thus **total `L1` height does not imply max place**.
* Nonorthogonal norm cancellation: in Eisenstein `(1,zeta)`, `N(1,1)=1` since `1+zeta` is a unit, while the two pure steps `+I,+J` have `sum d^2=2`; `N(5,5)=25` vs `N(5,-5)=75` at the same coefficient height 5. In non-reduced Gaussian `(1,1+i)`, `(A,B)=(1,-1)` gives `alpha=-i`, `N=1`, again from two unit steps of total step-degree 2. The annihilator bound applies to `N(endpoint)`, never to `sum d_k^2`.
* `j=1728 p=17 r=13` matrix cancellation: `P=(1,2)`, `phi(P)=(16,8)`, `T=(-5,1)` in `(1,i)`: `(-5)P=(16,9) != O`, `1*phi(P)=(16,8) != O`, but the sum is `O`. Axis-only chains `(m,0)` or `(0,m)` kill `P` only for `13|m`, so minimum degree `169`, height `13`; mixed steps reach `(3,2)` (or `(-3,-2)`), degree `13`, height `3`.
* Growing norms: `alpha0=(-3,-2)` at `p=17,r=13`, `N=13`; for `k=1,2,3,5,10,25`, `k*alpha0` still kills `P`, `N(k alpha0)=13 k^2` (`13,52,117,325,1300,8125`), heights `3,6,9,15,30,75`, `m_NOTE` at `Y=5`: `1,2,2,2,3,3`. The conjugate `(3,-2)` has `N=13` but never kills `P`. Hence norm/height bounds are one-sided lower bounds, and growing norm on the wrong line does not help.
* Canonical chain `T=(-5,1)` (p=17) across bases `Y` in Eisenstein coordinates: `Y=3`: `t=4 (t_I=3,t_J=1), h=2, L1=6, sum d^2=12`; `Y=5`: `t=2 (1,1), h=2, L1=6, sum d^2=26`; `Y=7,11`: `t=2, h=1, L1=6, sum d^2=26`. Same endpoint `N=31` in `Z[zeta_3]`; different digit chain, same endpoint norm.

---

## 2. Exact small finite-field examples

The script enumerates **all** `(a,b)` with `|a|,|b|<=80` and `[a]P+[b]tau(P)=O`; this box covers every residue pair modulo every tested `n<=65`, so the residue-class structure is exhaustive. For `j=0`/`j=1728`, `tau` is the automorphism `phi(x,y)=(beta x,y)` / `(-x,iota y)`. For non-maximal `O_-16` (`j=1/F_13`, `y^2=x^3+7x+5`, `#E=20`, trace -6, `pi=-3+tau` with `tau=pi+3=2i`, `tau^2=-4`) and `O_-20` (`p=41`, `y^2=x^3+x+17`, `#E=30`, trace 12, `pi=6+tau`, `tau=pi-6=sqrt(-5)`, `tau^2=-5`), all endomorphisms of ordinary `E/F_p` are defined over `F_p`, and `tau` acts on `E(F_p)` as the scalar `4` (mod 20) and `-5` (mod 30) respectively; the script uses this exact scalar action and verifies `pi(P)=P`, `T(P)=O` on all rational points.

Selected full table (`p`, `#E`, `n`, `T=(A_pi-1,B_pi)` in the order basis, annihilator type, exact min norm, observed min height `H_obs`, analytic lower bound `ceil sqrt(n/C_tau)`):

| case | `p` | `#E` | `n` | `T` | type of `Ann(P)` | `N_min` | `H_obs` | `ceil sqrt(n/C)` |
|---|---:|---:|---:|---|---|---:|---:|---:|
| `j0_p13_E7_r7` | 13 | 7 | 7 | `(2,-1)` | line (principal) | 7 | 2 | 2 |
| `j0_p13_E21_r3` | 13 | 21 | 3 | `(-4,1)` | line (ramified) | 3 | 1 | 1 |
| `j0_p13_E21_r7` | 13 | 21 | 7 | `(-4,1)` | line | 7 | 2 | 2 |
| `j0_p13_E21_r21` | 13 | 21 | 21 | `(-4,1)` | composite index 21 | 21 | 4 | 3 |
| `j0_p31_E43_r43` | 31 | 43 | 43 | `(-6,1)` | line; `T` has norm 43 | 43 | 6 | 4 |
| `j0_p43_E31_r31` | 43 | 31 | 31 | `(5,-1)` | line; `T` has norm 31 | 31 | 5 | 4 |
| `j0_p43_E49_r7_eig` | 43 | 49 | 7 | `(0,7)` | line `ker(3+zeta)` | 7 | 2 | 2 |
| `j0_p43_E49_r7_gen` | 43 | 49 | 7 | `(0,7)` | `7O` | 49 | 7 | 2 (strong 7) |
| `j0_p37_E27_r3_line` | 37 | 27 | 3 | `(6,3)` | line `ker(1-zeta)` | 3 | 1 | 1 |
| `j0_p37_E27_r3_gen` | 37 | 27 | 3 | `(6,3)` | `3O` | 9 | 3 | 1 (strong 3) |
| `j0_p31_E25_r5_inert` | 31 | 25 | 5 | `(5,5)` | `5O` (inert) | 25 | 5 | 2 (strong 5) |
| `j0_p31_E39_r39` | 31 | 39 | 39 | `(-7,-5)` | composite index 39 | 39 | 5 | 4 |
| `j1728_p13_E20_r5` | 13 | 20 | 5 | `(-4,-2)` | line; `T=2*(-2,-1)` | 5 | 2 | 2 |
| `j1728_p17_E26_r13` | 17 | 26 | 13 | `(-5,1)` | line; `T=(-1+i)(3+2i)` | 13 | 3 | 3 |
| `j1728_p149_E164_r41` | 149 | 164 | 41 | `(-8,-10)` | line; `T=2*(-4,-5)` | 41 | 5 | 5 |
| `j1728_p37_E36_r3_inert` | 37 | 36 | 3 | `(0,6)` | `3O` (inert) | 9 | 3 | 2 (strong 3) |
| `j1728_p113_E98_r7_inert` | 113 | 98 | 7 | `(7,7)` | `7O` (inert) | 49 | 7 | 2 (strong 7) |
| `j1728_p101_E100_r5_eig` | 101 | 100 | 5 | `(0,10)` | line `ker(2+i)` | 5 | 2 | 2 |
| `j1728_p101_E100_r5_gen` | 101 | 100 | 5 | `(0,10)` | `5O` | 25 | 5 | 2 (strong 5) |
| `j1728_p109_E130_r65` | 109 | 130 | 65 | `(-11,-3)` | composite index 65 | 65 | 7 | 6 |
| `O16_p13_E20_r5` | 13 | 20 | 5 | `(-4,1)` | line in `Z[2i]` | 5 | 1 | 1 |
| `O20_p41_E30_r3` | 41 | 30 | 3 | `(5,1)` | line, nonprincipal | 6 | 1 | 1 |
| `O20_p41_E30_r5` | 41 | 30 | 5 | `(5,1)` | line, principal (`sqrt(-5)`) | 5 | 1 | 1 |

Additional details:

* Every enumerated nonzero annihilator satisfies `n | N(alpha)` and `N(alpha)>=n` (all 23 cases; thousands of pairs).
* Composite odd orders `21,39,65`: exact-order point counts are `phi(n)=12,24,48`; residue classes of annihilators modulo `n` form a subgroup of size `n` (index `n`), each prime-factor projection is a line (nonzero), and `min N = n`; `T=pi-1` is itself an annihilator of norm `#E` with height `4,7,11` (resp.). The odd-block factor in `#E` (e.g. `#E=4*13`, `2*13`, `4*41`, `4*65`-type examples) explains why `T` often has height larger than the minimal annihilator: `T` may contain a `2`-part factor that is invertible on the odd subgroup (`T=2*alpha0` at `p=149`, `p=13`, `p=101` generic; `T=(-1+i)*(3+2i)` at `p=17`). Minimal odd-block annihilators therefore can have roughly half the `T` height and half the place count in the toy ranges.
* On `j=0` `p=43, r=31`, `j=0 p=31, r=43`, `j=1728 p=17, r=13`, `j=1728 p=149, r=41`, `j=0 p=13, r=7`, `T` itself attains `N_min=r` and often `H_min`; when `T` has an extra factor, the enumeration finds the smaller principal generator on the same line.
* Basis geometry comparison (same annihilator lattice/degree): `p=43, r=31` reduced min height 5 (lower bound 4), non-reduced `(1,2+zeta)` min height 4 (lower bound 3); `p=149, r=41` reduced min height 5 (lower bound 5), non-reduced `(1,1+i)` min height 5 (lower bound 3). The degree `N_min=31`/`41` is unchanged; only the coefficient coordinates and the constant `C_tau` change.

### 2.1 Place bounds for representative `Y` and step counts

`Hlb = ceil sqrt(n/C_tau)` (or `n` for `rO`); `Hact` observed min height; `HT=max(|T_A|,|T_B|)`; `A` is a min-norm annihilator; `t_T,h_T` are the canonical chain stats of `T`; `m_NOTE(H)=ceil(log_Y H)`.

| case | `n` | `Hlb` | `Hact` | `HT` | `Y` | `m_lb` | `m_act` | `t_T` | `h_T` | `m_T` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `j0_p43_E31_r31` | 31 | 4 | 5 | 5 | 3 | 2 | 2 | 4 | 2 | 2 |
| `j0_p43_E31_r31` | 31 | 4 | 5 | 5 | 5 | 1 | 1 | 2 | 2 | 1 |
| `j0_p43_E31_r31` | 31 | 4 | 5 | 5 | 7 | 1 | 1 | 2 | 1 | 1 |
| `j0_p13_E21_r21` | 21 | 3 | 4 | 4 | 3 | 1 | 2 | 3 | 2 | 2 |
| `j0_p13_E21_r21` | 21 | 3 | 4 | 4 | 5 | 1 | 1 | 3 | 1 | 1 |
| `j1728_p17_E26_r13` | 13 | 3 | 3 | 5 | 5 | 1 | 1 | 2 | 2 | 1 |
| `j1728_p149_E164_r41` | 41 | 5 | 5 | 10 | 3 | 2 | 2 | 6 | 3 | 3 |
| `j1728_p149_E164_r41` | 41 | 5 | 5 | 10 | 5 | 1 | 1 | 4 | 2 | 2 |
| `j1728_p149_E164_r41` | 41 | 5 | 5 | 10 | 7 | 1 | 1 | 4 | 2 | 2 |
| `j1728_p101_E100_r5_gen` | 5 | 5 | 5 | 10 | 3 | 2 | 2 | 2 | 3 | 3 |
| `j1728_p101_E100_r5_gen` | 5 | 5 | 5 | 10 | 5 | 1 | 1 | 2 | 2 | 2 |
| `j1728_p109_E130_r65` | 65 | 6 | 7 | 11 | 3 | 2 | 2 | 4 | 3 | 3 |
| `j1728_p109_E130_r65` | 65 | 6 | 7 | 11 | 5 | 2 | 2 | 4 | 2 | 2 |
| `j1728_p109_E130_r65` | 65 | 6 | 7 | 11 | 7 | 1 | 1 | 4 | 2 | 2 |
| `O20_p41_E30_r3` | 3 | 1 | 1 | 5 | 3 | 0 | 0 | 4 | 2 | 2 |
| `O20_p41_E30_r3` | 3 | 1 | 1 | 5 | 5 | 0 | 0 | 2 | 2 | 1 |

(`m_NOTE(1)=0`; digit places = 1.) The full 44-row table with `tA,hA,h_lb(tA),m_T,t_T,h_T` and `OK` step-bound checks is in `c12_annihilator_limit_output.txt`. For example, for `j1728_p149_E164_r41`, `Y=3`: `m_lb=2`, `T` has `HT=10`, `t_T=6`, `h_T=3`, and `6*(3-2)*3^2=54 >= 10`; at `Y=5`, `T` has `t_T=4`, `h_T=2`, `m_T=2`, while the lower bound at `Hlb=5` is `m_lb=1`. The bound is sharp for the minimal generator (`(3,2)`/`(-3,-2)` etc. often attains `Hlb` at `Y=3,5`), and looser for `T` when `T` carries an extra even/2-part factor or a suboptimal line multiple.

Step-count frontier `h_lb(t)` for `(Y,t)` at `H_min`:

| case | `H_min` | `Y` | `t=1` | `t=2` | `t=4` | `t=8` | `t>=` needed for `h=1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `j0_p43_E31_r31` | 4 | 3 | `h>=3` | `h>=2` | `h>=1` | `h>=1` | 4 |
| `j0_p43_E31_r31` | 4 | 5 | `h>=2` | `h>=1` | `h>=1` | `h>=1` | 2 |
| `j1728_p149_E164_r41` | 5 | 3 | `h>=3` | `h>=2` | `h>=2` | `h>=1` | 5 |
| `j1728_p149_E164_r41` | 5 | 5 | `h>=2` | `h>=1` | `h>=1` | `h>=1` | 2 |
| `j1728_p37_E36_r3_inert` | 3 | 3 | `h>=2` | `h>=2` | `h>=1` | `h>=1` | 3 |
| `j1728_p37_E36_r3_inert` | 3 | 5 | `h>=1` | `h>=1` | `h>=1` | `h>=1` | 1 |

More steps buy smaller `h`: to force `h=1`, one needs `t >= ceil(H_min/(Y-2))`, which grows like `H_min ~ sqrt(n)` for large `n`—far beyond the `O(d)` gate summand budget. This is the precise sense in which the annihilator bound constrains pure-step endpoints without independently forcing large `h` for arbitrary `t`.

### 2.2 Asymptotic ledger

Using NOTE/C12-12 parameters:

\[
n=10^k,\quad L=\lceil\log_2 n\rceil,\quad
a=\lceil\sqrt n\rceil,\quad
d=\left\lceil\sqrt{\frac{24n}{L}}\right\rceil,\quad
g=\left\lceil\frac ad\right\rceil,\quad
A_{\rm rad}=2^{\lceil n/(2a)\rceil},\quad
B=A_{\rm rad}^2+1,\quad
Y=B^g .
\]

`log2 B = 2E + O(2^{-2E})` with `E=ceil(n/(2a))`, so `log2 Y = g*2E*(1+o(1))`. Since `r <= #E` and (NOTE) `p<2^{n-3}`, `log_2 r <= n-3`. For an annihilator `alpha(P)=O` with `P` of order `r` and a pure-step chain of `t` steps (`t = Y^{o(1)}` or bounded by a fixed polynomial, so `log_Y t = o(1)`; more generally subtract `log_Y t`):

\[
h_1 \ge \frac12\log_Y r - \log_Y t - O(1)
\ge \frac{n-3}{2\log_2 Y} - O(1)
= \frac d2\left(1-O\!\left(\sqrt{\frac{24}{L}}\right)\right)-O(1)
= \frac d2 - \Theta\!\left(\frac{\sqrt n}{L}\right)-O(1).
\]

The relative gap is `O(1/sqrt L)`, so the additive gap in places is `Theta(sqrt(n)/L)=Theta(d/sqrt L)=o(d)`, **not** `O(1)` under NOTE's rounding/ceilings of `Y`. In the log2 time exponent, the inner window term `n^{h1/2}` has exponent `(h1/2)L` (since the published clock has `n^{h1/2}`: `h1=d` gives `n^{d/2}`, `h1=d/2` gives `n^{d/4}`), so

\[
\frac{L}{2}h_1 \ge \frac{L}{4}\log_Y r - O(L)
= \left(\frac{\sqrt6}{2}-o(1)\right)X_n,
\qquad X_n=\sqrt{n\log_2 n},
\]

matching the leading exponent `(d/4)L = (sqrt6/2)X_n` of the published CM inner term up to `O(sqrt n)=o(X_n)` (the gap `Delta*L = O(sqrt n)`). The script's log-domain ledger:

| `k` (n=10^k) | `L` | `g` | `log2 d` | `log2(log2 Y)` | `h1_lb/(d/2)` | `inner/X_n` | `proxy/X_n` | `gap/X_n` | `sqrt(24/L)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 20 | 1 | 10.0980 | 9.9658 | 0.912406 | 1.118032 | 2.459675 | `2.15e-1` | 1.09545 |
| 100 | 333 | 4 | 164.1992 | 168.0964 | 0.931229 | 1.140518 | 2.455710 | `1.68e-1` | 0.26846 |
| 10000 | 33220 | 38 | 16604.4231 | 16614.8884 | 0.979063 | 1.199102 | 2.450038 | `5.13e-2` | 0.02688 |

Here `inner/X_n` → `sqrt(6)/2 = 1.224745`, `proxy/X_n` → `sqrt(6) = 2.449490`, and `gap/X_n = Delta*L/X_n = O(1/sqrt L) -> 0` (at `k=10000` it is 0.0513; the `O(sqrt n)` gap in log2 exponent is `~0.05 X_n = O(sqrt n)`).

**Pure-step cost proxy and ceiling.** Consider the model cost proxy

\[
C_{\rm proxy}(Y,h_1)=Y^6\,n^{h_1/2}
\]

(the same functional form as the published clock `D_*(Y^{10}+Y^6 n^{h1/2})` with `h1<=d/2`, ignoring `D_*` and the inactive `Y^{10}` term). For `d~alpha sqrt(n/L)` and `r` near `p` (so `log_Y r ~ n/log_2Y`), the lower bound gives

\[
\log_2 C_{\rm proxy}
\ge 6\log_2Y + \frac L2 h_1
\ge \left(\frac6\alpha+\frac\alpha4-o(1)\right)X_n,
\]

since `Y^d>=B^a>2^n` gives `6 log_2Y >= 6n/d = (6/alpha)X_n`, and `(L/4)log_Y r >= (alpha/4-o(1))X_n` using the upper bound `log_2Y <= n/d + O(sqrt n)`. The minimum of `6/alpha + alpha/4` is at `alpha=sqrt(24)` with value `sqrt(6)`:
`6/sqrt(24) = 6/(2 sqrt(6)) = sqrt(6)/2` and `sqrt(24)/4 = (2 sqrt(6))/4 = sqrt(6)/2`, summing to `sqrt(6)`. The published CM gate with `d=ceil sqrt(24n/L)`, `m<=ceil(d/2)` gives `Y^6 n^{d/4}` with exponent `(6/alpha+alpha/4)X_n = sqrt6 X_n + o(X_n)`. Thus `alpha=sqrt(24)` and place count `~d/2` are optimal **within this pure-step proxy**. The `Y^6` factor is taken from the published upper-bound expression; it is **not** proved here as a lower bound for arbitrary gates or for Zhang's algorithm. The lower bound is only on the inner `n^{h1/2}` term (plus degree/height of pure-step endpoints) and on place count; no claim is made about interval count or total runtime.

---

## 3. Cost accounting, reuse, and stopping rule

### 3.1 Basis and annihilator construction: what is charged

To apply the bound in the NOTE framework one must fix a basis and compute:

* **Order/basis data:** `(1,tau)` for `End(E)=O`; for `j=0`/`j=1728`, `tau=zeta` / `i` with small structure constants `T,D in {0,±1,...}` and `C_tau in {2,3}`; for non-maximal/general CM orders, `tau` generating `O` and the minimal polynomial `(T,D)`. Computing `A,B` for `pi` and orienting by `A+B beta == 0 mod p` (or equivalent differential/endomorphism check) is `O(sqrt p)` by norm enumeration or polynomial-time Cornacchia/CM methods; polynomial in `log p`, hence absorbed in `D_*=2^{O(sqrt n)}` as in NOTE/C12-12 (conditional on polynomial-time CM/endomorphism construction; no new uniform all-CM claim).
* **Annihilator data for `P`:** the ideal `Ann(P)` modulo `n` / prime `r` (line congruence `L_P(A,B)=0 mod r` or `rO`), computed in the toy by exhaustive enumeration over a box of size `(2R+1)^2` with `O(1)` curve additions per `P`; in general from the action of basis endomorphisms on `P` or the `r`-torsion pairing, plus 2D lattice reduction/Gauss reduction to find the shortest/likely generator. This is charged as construction/preprocessing; for fixed CM rank it is polynomial in the toy and asymptotically absorbed in `D_*` under the same standard precomputation ledger as NOTE; the toy's `R=80` exhaustive census is a verification device, not an algorithm claim.
* **Fixed gate bases / coefficient heights:** `T=(A-1)I+BJ` with `A,B=O(sqrt p)`; `m_NOTE(max(|A-1|,|B|))<=ceil(d/2)` in NOTE; annihilator lower bound adds `m_NOTE >= ½ log_Y r - log_Y t - O(1)`, which is a constraint on any pure-step endpoint, not an extra cost by itself. Computing canonical base-`Y` digits and splitting even digits costs `O(t)` field/integer ops and does not change `D_*`.
* **Multiplicity / `h_0`, `h_1`:** for canonical `T`, `t<=4m`; a gate term has `2t-1` ordinary-net factors (baseline) or `2t-1+2k` for degree-`D_0=2k+1` covariance (C12-10/12), and `h_1<=m` small quotients `C_{b,w}` per summand. The annihilator lower bound applies to the **endpoint coefficients** of any pure-step chain; it constrains `m` (hence `h_1` per term) only under a bound on `t` and within the pure-step model. Larger `t` can reduce `h` at the cost of more summands/terms (`h_0`), a tradeoff the frontier `t(Y-2)Y^{h-1}>=H_min` quantifies.
* **Reuse of factored quotients:** a `J`-step with covariance factor `K(w)` expands into `k+1=(D_0+1)/2` ordinary-net monomials (C12-12) or `2^m` naive monomials, all sharing the same scalar quotient product `C_{|d_h|,v}`; canonical base-`Y` steps at different places share prefix quotients `C_{Y,Y^ell v}`. These can be built/factored once per step/place and reused, reducing construction work versus a naive per-monomial charge. Reuse does **not** reduce the per-term quotient count `h_1`: each summand still carries its step's `j_h+1` quotient factors in the normal form used by Zhang's window/lifting cost, and each `J`-monomial still contributes its ordinary-net multiplicity. In the ledger we charge `h_1` per term (maximum over steps) and separately note reuse only saves repeated construction, not the normal-form degree/interval count. Reusing `C_{|d_h|,v}` across `k+1` monomials is already reflected in NOTE/C12-12's `h_1<=m` (one quotient chain per Ward summand) rather than `(k+1)m`.

### 3.2 Stopping rule: where the conclusion stops

Stop extending the claim at each of the following boundaries:

1. **No bound on `t` (or step sizes) => no lower bound on `h_1`.** Counterexample `(5,0)` at `Y=5`: `h=2,t=1` versus `h=1,t=3`; `(10,0)`: `h=2,t=2` versus `h=1,t=10`. To make `h=1` for an order-`r` annihilator requires `t >= ceil(H_min/(Y-2)) ~ sqrt(n)/(Y-2)` steps, which is outside the `O(d)` gate summand budget (and would itself be charged in `h_0`). Without an explicit `t` bound (e.g. `t=O(d)` or `log_Y t=o(1)`), do not claim `h_1 >= ½ log_Y r - O(1)`.
2. **Endpoint place count does not imply `h_1` for arbitrary chains, and `h_1`/max place does not imply interval count.** `h_1` is the number of quotient factors `C_{b,w}` per term in a pure-step canonical factorization. Zhang's interval conditions/window decomposition are separate combinatorial objects (intervals/hyperedges with their own count; e.g. the `h_1` quotient factors appear inside interval groups, and the cost includes `(\log L)^{h_1}` factors and intervals not in one-to-one correspondence with `h_1`). Neither endpoint height `m_NOTE` nor `h_1` alone gives an interval count; stop at the `h_1`/place statement and do not deduce interval-count or total-window-cost lower bounds.
3. **Non-pure-step / nonendpoint objects are outside the model.** If a gate term uses a non-scalar covariance factor directly (e.g. `C_{\phi,v}` not factored into scalar quotients), a higher-degree kernel polynomial/ordinary-net expansion whose endpoint is not `A I+B J` in the fixed basis, or arbitrary non-step expression, the chain is not a pure `I`/`J` step sum; the endpoint-height/place lower bound does not apply. Canonical expansion of `T=pi-1` and of arbitrary annihilators `alpha` is covered; general sums of terms with cancellation across different `v`-dependent ordinary nets are not.
4. **Annihilator formula changes when `P` is not prime/cyclic or when `n` shares `p`/conductor.** For prime `r` not dividing `p`, the `rO` vs line dichotomy is exact. For composite `n`, `[O:Ann(P)]` can exceed `n`; the necessary `n | N(alpha)` still holds, but the index/height sharpness must use the true `Ann(P)`. For `p | n` (p-primary) or inseparable targets, the `p`-part of `deg(alpha)` breaks `n | #ker_red`; excluded by NOTE's odd-block/prime-to-`p` hypotheses. For `r | conductor`, the local-ring case still gives a unique line but principal/min-norm statements need the conductor-specific ideal class; `N_min=r` is not claimed for nonprincipal ideals.
5. **Basis/growing-conductor constants.** Height bounds depend on `C_tau = 1+|T|+D` (equivalently Gram eigenvalues). Changing to a growing or `r`-dependent non-reduced basis can make `C_tau` large and weaken `sqrt(n/C_tau)`; only fixed-basis constants (or fixed CM orders with `C_tau=O(1)`) give the stated `sqrt r` height scale. In non-maximal/growing CM orders, `C_tau`, ideal class, and basis construction costs must be charged; no uniform all-CM claim.
6. **No algorithmic lower bound / no generic or practical claim.** The cost-proxy ceiling uses the published `Y^6` factor without proving it is a lower bound; the annihilator constraint only bounds pure-step endpoint norm/height/place. It does not prove a lower bound for Zhang's algorithm, for other algorithms, for generic curves, or any practical attack; no `O(n^(1/3))`, no numerical claim for deployed curves, no Lean formalization.

### 3.3 Proof vs toy vs conditional

**Proved algebra (exact, independent of toys):**

1. Theorem 1: `alpha(P)=O => n | N(alpha)` and `N(alpha)>=n` for ordinary `E/F_p`, `p∤n`.
2. Exact annihilator ideal `Ann(P)`, index `[O:Ann(P)]=|O.P|`, prime-`r` dichotomy `rO` vs index-`r` line; inert/split/ramified local-ring descriptions and the non-sufficiency of `r | N` on the wrong split line.
3. Height inequality `q(A,B)<=C_tau H^2` (`C_tau=1+|T|+D`), Gram bounds, unimodular basis-change formula, lower bound `H>=ceil sqrt(n/C_tau)` (and `H>=r` for `rO`), nonprincipal ideal min norm `>=2r`, Minkowski bound `<= (2/pi)sqrt(|Delta|) r`.
4. Pure-step chain inequality `H <= t(Y-2)Y^{h-1}`, consequent `h_lb(t)`/`t_lb(h)`, canonical expansion step/factor bounds `t<=4 m_places`, `h=m_places`, parity refinement, and log-domain consequences under NOTE/C12-12 parameters (`log_2Y=n/d+O(sqrt n)`, `h_1>=½log_Y r - log_Y t - O(1)`, `(L/2)h_1 >= (sqrt6/2-o(1))X_n`, proxy optimum `sqrt6` at `alpha=sqrt(24)`).
5. Toy-negative structural facts: identical endpoint chains can differ in `(t,h,L1,sum d^2)`; equal `L1` can differ in max place/h; nonorthogonal basis norm cancellation; one-sided growth under multiples.

**Toy / finite-field evidence only:**

* All finite-field curves have `p<=149` (`j=0` p=13,31,37,43; `j=1728` p=13,17,37,101,109,113,149; non-max `O_-16` at p=13, `O_-20` at p=41). Exact enumeration uses box `|a|,|b|<=80`; for composite `n<=65` this covers all residues mod `n`, but the toy is still finite evidence for the `j=0`/`j=1728`/non-max instances, not a proof for all curves or characteristics.
* `O_-20` `p=41` curve has `End=O_-20` because `Z[pi]=O_-20` is maximal (disc `-20`) and `j=40 not in {0,1728}`; the script verifies group order, trace, `tau^2=-5` on points and scalar action. `O_-16` `p=13` curve has `j=1`, `Z[pi]` maximal `O_-16`, `tau=2i=pi+3`; the script verifies `tau^2=-4` on rational points and scalar action 4. General non-maximal orders with conductor divisible by odd `r` are not separately instantiated on curves; the local-ring/line statement is algebraic and the nonprincipal phenomenon is verified in `O_-20`.
* The `t`-vs-`h` frontier and place bounds are exact finite checks on canonical chains and the stated inequality; they do not exhaust all possible non-canonical chains or arbitrary gate terms.
* Asymptotic ledger uses double-precision log-domain arithmetic (with `log2_big` for large integers); values agree with C12-12 anchors (`L=33220,g=38,log2 d=16604.4231` at `k=10000`). No numerical `D_*` or practical constant is claimed.

**Conditional on Zhang framework (inherited, not re-proved here):** the actual gate cost `D_*(Y^{10}+Y^6 n^{h1/2})`, the role of `h_1` in window cost, the `Y^6` outer term, and the `D_*` absorption of polynomial/fixed-CM factors are as in `NOTE.md`/C12-12; this note only adds a constraint on pure-step endpoints inside that framework.

---

## 4. Files

* `C12_ANNIHILATOR_LIMIT_OPTION.md` — this derivation, ledgers, stopping rules, verdict.
* `c12_annihilator_limit_toy.py` — deterministic standard-library script (runtime ~0.2 s; no existing files modified).
* `c12_annihilator_limit_output.txt` — saved output: `TOTAL ASSERTIONS: checks=989 fails=0`, `Runtime: 0.220 s`, `VERDICT: ALL C12-16 ANNIHILATOR LIMIT CHECKS PASSED`.
