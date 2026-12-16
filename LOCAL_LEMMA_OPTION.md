# Constructive local-lemma inversion under redundant encodings (Priority 10)

**Scope:** ordinary prime-field ECDLP setting of `CODEX_NEXT_IDEAS_6.md` Sec. 3 and
Priority 10: \(E/\mathbb F_p\), \(\langle G\rangle\simeq\mathbb Z/n\mathbb Z\)
with \(n\) prime, \(Q=[k]G\), \(b=\lceil\log_2 n\rceil\), and target total cost
\(T_{\mathrm{total}}=2^{b/3+o(b)}\).  All tests are tiny exact toys; no
\(O(n^{1/3})\), sub-rho, or ECDLP algorithm is claimed.

**Code:** `local_lemma_toy.py` (deterministic, Python 3.13.14 + NumPy 2.5.5).
**Output:** `local_lemma_output.txt` (456 lines; delivered run `runtime_s=8.094 s`,
well under 2 min).  Run from the workspace root as
`python local_lemma_toy.py > local_lemma_output.txt`.
No existing workspace file was modified.  No independent audit yet.

---

## 0. Verdict

**Negative for every tested redundant encoding; the cheap exact rejection tests
fire immediately.**

1. **Exact probability ceiling holds everywhere.**  Across all 31 inversion
   fixtures (`n=3,5,7,11,13`), exhaustive enumeration confirms
   \(\Pr(\text{all constraints satisfied})\le 1/n\).  Feasible asymmetric-LL
   lower bounds satisfy \(\max \mathrm{LB}\le \Pr\) numerically, and
   \(\max(\mathrm{LB}\cdot n)=1\) over all feasible inversion fixtures.
2. **The only feasible variable-resampling LL certificates for inversion are the
   single-global-event encodings** (direct scalar seed, additive shares).  There
   the least fixed point is exact: \(y=n-1\), \(x=1-1/n\),
   \(\mathrm{LB}=\Pr=1/n\), expected repair draws \(t(n-1)\) for \(t\) shares,
   and total toy cost \(n+4\) (direct) or \(tn+2t+2\) (shares), which exceeds
   \(B=n^{1/3}\) for every fixture (`n=3`: 7 > 1.442; `n=13`: 17 > 2.351;
   shares `n=5,t=3`: 23 > 1.710).
3. **Every multi-event local encoding is excluded by an exact edge
   certificate** under the variable-sharing dependency graph
   \(\Gamma_{\rm var}\): there is an edge \(\{i,j\}\) with
   \(p_i p_j>1/16\), which makes the asymmetric-LL inequalities inconsistent
   (proof in Sec. 1.4).  Verified with exact fractions for Horner, shares with
   explicit partial-sum tokens, conditional-auxiliary (`condaux`), and split
   output-bit encodings.  The local-only `condaux` model (without the scalar
   target pin) *is* LL-feasible and passes all probability checks, showing the
   global target pin is what creates the obstruction.
4. **Auxiliary randomness increases valid encodings per scalar only by
   redistributing mass and never raises \(\Pr\) above \(1/n\).**  For shares
   `n=5,t=3`, valid encodings per scalar jump from 1 to \(n^{t-1}=25\), while
   \(\Pr=1/5\) stays exactly \(1/n\).  If auxiliary tokens are explicit random
   seeds, satisfaction probability is *diluted*: shares+partials
   \(\Pr=1/n^t\); Horner \(\Pr=1/|\Omega|\ll 1/n\); `condaux`
   \(\Pr=(1/n)(3/4)^{c(k)}<1/n\) for the tested targets.  Multiplicity 27--125
   coexists with probability far below \(1/n\).
5. **Conditional repair is circular.**  Sampling a share/target/Horner witness
   conditioned on validity requires \(k\) (or a preimage of \(Q\)), i.e.
   inversion; the public rejection version costs \(\Omega/|W|\ge n\) full
   trials.  The explicit public resampler (fresh i.i.d. uniform draws for
   \(\mathrm{var}(A_i)\), cost \(|var(A_i)|\) draws) is cheap per call but either
   has no LL work certificate (all multi-event encodings) or expected work
   \(\asymp tn>B\) (direct/shares).
6. **Positive controls behave correctly.**  The satisfiable redundant path
   formula has feasible LL certificates, \(\mathrm{LB}\le\Pr_{\rm exact}\),
   exact Markov-chain expected resampling 0.176 (both single and duplicated
   versions), and 300/300 deterministic Monte-Carlo trajectories terminate
   within cap.  Duplicating constraints leaves \(\Pr=216/256=0.84375\) and
   actual work unchanged under the lowest-index rule, but lowers the LL lower
   bound (`0.8074 -> 0.5724`), raises \(\sum y_i\) (`0.2218 -> 0.5849`), and
   raises declared cost (`20.44 -> 33.17`).  Random systems: 12 tested,
   4 feasible / 8 infeasible, feasible \(\mathrm{LB}/\Pr\in[0.852,0.878]\).
7. **Stopping rule triggered for the tested representations:** exact
   probability/dependency inequalities exclude every multi-event local encoding;
   the surviving single-event encodings force linear-in-\(n\) repair cost above
   budget, and their conditional repair is as hard as inversion.  No general
   impossibility theorem beyond the tested models is claimed (Sec. 7).

---

## 1. Formalization

### 1.1 Seed variables, bad events, dependency graph, asymmetric LL

A **redundant encoding** has independent seed variables
\(X_1,\dots,X_V\) with finite domains and product distribution (all uniforms in
the toys: \(Z_n\), bits \(\mathbb Z_2\), \(\mathbb Z_q\)).  Public constraint
templates define Boolean bad events \(A_i=\{X: C_i(X)=0\}\), \(i=1,\dots,M\).
Let \(\mathrm{var}(A_i)\) be the seed variables appearing in \(A_i\), and let
the **variable-sharing dependency graph** be
\[
\Gamma(i)=\{j\ne i:\mathrm{var}(A_j)\cap\mathrm{var}(A_i)\ne\varnothing\},
\qquad
\Gamma_{\rm var}(i)=\{i\}\cup\Gamma(i).
\]
This graph is a valid dependency graph, and it is the graph for which the
variable-resampling oracle changes only events in \(\Gamma(i)\cup\{i\}\).

**Asymmetric local-lemma criterion** (as in Priority 10):
\[
\Pr(A_i)\le x_i\prod_{j\in\Gamma(i)}(1-x_j),\qquad 0\le x_i<1.
\]
Then the standard asymmetric LL / Shearer lower bound is
\[
\Pr\Big(\bigcap_i A_i^c\Big)\ge \prod_i(1-x_i).
\]
With \(y_i=x_i/(1-x_i)\ge0\), \(x_i=y_i/(1+y_i)\), \(1-x_i=1/(1+y_i)\),
the criterion is
\[
y_i\ge p_i(1+y_i)\prod_{j\in\Gamma(i)}(1+y_j),\qquad p_i=\Pr(A_i).
\]
For fixed neighbours, its minimal admissible value is
\[
y_i\ge T_i(y):=\frac{B_i}{1-B_i},\qquad
B_i=p_i\prod_{j\in\Gamma(i)}(1+y_j),
\]
provided \(B_i<1\).  \(T\) is monotone, so starting at \(y=0\) the monotone
iteration \(y^{(t+1)}=T(y^{(t)})\) yields the componentwise least fixed point
\(y^\star\) if it converges.  Every feasible \(y\) dominates \(y^\star\);
therefore \(y^\star\)
\[
\text{maximises }\prod_i(1-x_i)=\frac{1}{\prod_i(1+y_i)}
\quad\text{and minimises}\quad \sum_i y_i .
\]
Thus the numerical fixed point is not merely a candidate certificate: it is
the optimal point of this asymmetric criterion, and a divergent iteration
means no finite feasible \(y\) exists.  In the output, single-event/empty-graph
cases are **exact**; multi-event feasible points are labelled **numeric least
fixed point** (tolerance \(10^{-13}\), criterion residual \(<4\times10^{-14}\));
infeasibility is labelled **exact edge certificate** where applicable, otherwise
**numeric fixed-point divergence**.

### 1.2 Explicit resampling oracle and expected work

When event \(A_i\) is violated, the public **variable-resampling oracle**
draws fresh independent uniform values for every variable in
\(\mathrm{var}(A_i)\), overwrites them, and leaves all other variables
unchanged.  Its declared cost is
\[
C_{\mathrm{repair},i}=|\mathrm{var}(A_i)|\quad\text{seed draws}.
\]
Under the asymmetric criterion, the Moser--Tardos variable-resampling bound gives
\[
\mathbb E[N_i]\le \frac{x_i}{1-x_i}=y_i,\qquad
\mathbb E[\text{repair draws}]\le\sum_i y_i|\mathrm{var}(A_i)|.
\]
The chosen stopping/verification test uses the deterministic rule "select the
lowest-index violated event".  Expected resamplings and repair draws for that
finite chain are computed by solving the absorbing Markov chain
\((I-Q)h=\mathbf1\) and \((I-Q)g=c\) exactly up to float64 roundoff; these are
labelled `ACTUAL-MT (numeric linear solve)` with the linear residual printed.
The positive controls also get 300 deterministic SplitMix64 simulation
trajectories.  No hidden conditional sampler is used anywhere.

**Dependency-graph caveat (important).**  For the *probability* lower bound,
any valid dependency graph works, and a tighter probabilistically independent
graph can drop edges.  For the *variable-resampling expected-work* bound,
resampling \(\mathrm{var}(A_i)\) can alter every event sharing a variable with
\(A_i\), so \(\Gamma_{\rm var}\) is required.  The shares+partials encoding
demonstrates this exactly: all its events are in fact mutually independent
(verified all-bad product equality for all 7 fixtures; linear residual bijection
in the text), so an empty probability graph gives \(y_i=n-1\) each,
\(\mathrm{LB}=1/n^t=\Pr_{\rm exact}\), and count bound
\(\sum_i y_i=t(n-1)\).  But the actual variable-resampling expectation is
larger than that count bound (`n=5,t=2`: sum\_y = 8 vs exact actual
E[resamplings] = 24), so the empty-graph count bound is not a work certificate.
All LL infeasibility claims in this note are for the variable-sharing graph
\(\Gamma_{\rm var}\).

### 1.3 Cost formula and memory

Following Priority 10 and Sec. 3, with toy cost unit = one seed draw OR one
constraint check/spec/graph entry:
\[
T=
C_{\rm encoding}+C_{\rm dependency}+C_{\rm initial}
+\sum_i\frac{x_i}{1-x_i}C_{{\rm repair},i}+C_{\rm verify}
\quad(+\text{memory/preprocessing}).
\]
In the output:
\(C_{\rm encoding}=V+M\) (variable + constraint templates),
\(C_{\rm dependency}=\sum_i|\mathrm{var}(A_i)|\) (incidence/adjacency build),
\(C_{\rm initial}=V\) (initial draws),
\(C_{{\rm repair},i}=|\mathrm{var}(A_i)|\),
\(C_{\rm verify}=M\) (check every constraint once).
Memory is \(V\) current variable entries plus \(C_{\rm dependency}\) adjacency
entries; preprocessing is 0 (all templates are public and explicit).  Exhaustive
state enumeration in the script is **diagnostic only** and is never charged as
an algorithm.  For infeasible-LL encodings the output also prints the diagnostic
uniform-restart cost \((\Omega/|W|)(C_{\rm initial}+C_{\rm verify})\).

### 1.4 Exact probability obstruction and certificate ceiling

Let \(Z\in\mathbb Z_n\) be a uniform scalar seed, independent of auxiliary
seeds \(U\).  Suppose validity requires \(Z=k\) (scalar correctness is
mandatory).  Then the satisfying set satisfies
\[
W\subseteq\{(k,u):u\in\mathcal U\},\qquad
\Pr(W)=\frac{|\{u:(k,u)\in W\}|}{n|\mathcal U|}
=\frac{M(k)}{n|\mathcal U|}\le\frac1n ,
\]
where \(M(z)\) is the number of valid auxiliary assignments for scalar \(z\)
(here \(M(z)=0\) for \(z\ne k\)).  Equality holds iff every auxiliary assignment
is valid at \(z=k\) (deterministically valid given the valid scalar).  If the
scalar is derived from non-uniform raw bits (Horner), uniformity of \(Z\) can
fail (e.g. \(n=5,b=3\): \(P(z=0,1,2)=2/8,\ P(z=3,4)=1/8\)); the exhaustive
check still verifies \(\Pr(W)\le1/n\) on every fixture because the extra token
seeds lower the probability further.

For any feasible asymmetric LL certificate,
\[
\prod_i(1-x_i)\le\Pr(W)\le\frac1n .
\]
Hence a certificate claiming a lower bound larger than \(1/n\) is impossible;
equivalently, the optimizer's maximum \(\prod(1-x_i)\) cannot exceed \(1/n\).
Numerically, all feasible inversion fixtures satisfy \(\mathrm{LB}\le\Pr\le1/n\)
and \(\max(\mathrm{LB}\cdot n)=1\).  A wishful certificate on direct `n=11`
taking \(x=1/2\) would give \(\mathrm{LB}=1/2>1/11\), but violates the criterion
\(p=10/11\le1/2\).

Two further exact tools are used:

- **Exact edge infeasibility.**  If \(\{i,j\}\in E(\Gamma_{\rm var})\), then
  multiplying the two LL inequalities gives
  \[
  p_i p_j\le x_i(1-x_i)\,x_j(1-x_j)\le\frac1{16}.
  \]
  Thus \(p_i p_j>1/16\) on any variable-sharing edge certifies that no feasible
  \(x\) exists.  This is exact rational arithmetic on the enumerated counts.
- **Universal log-scale consequence (caveat).**  From
  \(\prod(1-x_i)\le1/n\) one gets
  \(\sum_i y_i\ge\sum_i-\log(1-x_i)\ge\log n\), only a logarithmic lower bound
  on expected event resamplings.  The linear \(n-1\) work in direct/shares comes
  from the single target event having \(p=1-1/n\), forcing \(y\ge n-1\).  A
  hypothetical encoding distributing the target into tiny-\(x_i\) events is not
  ruled out by the probability ceiling alone; the tested multi-event
  distributions fail the variable-graph inequalities instead.

### 1.5 Distinction from replica exchange (Sec. 187 context)

Sec. 187 and `REPLICA_EXCHANGE_OPTION.md` / `replica_exchange_toy.py` /
`replica_exchange_output.txt` (independent audit `REPLICA_EXCHANGE_AUDIT.md`,
negative/stopped stands) studied **equilibrium Markov chains**: hard/soft Gibbs
prefix and witness distributions, replica-exchange swaps, spectral gaps,
conductances, overlaps and hitting times, with terminal soft success \(s\)
charged as \(1/s\).  They found no reproducible elliptic conductance/hitting
advantage over random codebooks, and costs above toy \(B\).

The present local-lemma study is a **static, constructive resampling** test:
bad events on independent seeds, their exact probabilities, an actual
dependency graph, asymmetric LL inequalities, an explicit unconditional
variable-resampling oracle, and an expected-work bound \(\sum y_i\), plus the
exact probability ceiling \(1/n\).  It does not use temperatures, replicas,
stationary distributions, conductance or exchange acceptance; it is not a
rerun of replica exchange.  The two approaches are complementary and reach the
same negative/stopped conclusion for different reasons: equilibrium diagnostics
show no mixing/conductance advantage; local-lemma diagnostics show either no
feasible certificate (exact edge inequality) or a feasible certificate whose
forced resampling work is already linear and whose conditional version is
inversion.  Neither supplies an \(O(n^{1/3})\) algorithm.

---

## 2. Tiny encodings and controls implemented

All models use the generic prime-order cyclic scalar group
\(\mathbb Z_n\) (prime \(n\)); the target scalar \(k\) represents
\(Q=[k]G\).  This is the scalar-level abstraction relevant to LL probability
and dependency structure, not full elliptic-coordinate arithmetic.  Fixtures use
\(n\in\{3,5,7,11,13\}\) with targets \(k=n//2+1\):
\((n,k)=(3,2),(5,3),(7,4),(11,6),(13,7)\) (all \(0<k<n\)).

Implemented families (all exact enumeration unless stated):

1. **Direct scalar pin** `direct(n,k)`: seed \(Z\sim\mathrm{Unif}(\mathbb Z_n)\);
   event \(A_t=\{Z\ne k\}\).  \(V=1,M=1,\Omega=n\).
2. **Additive shares** `shares(n,t,k)`: seeds \(s_1,\dots,s_t\sim\mathbb Z_n\),
   derived scalar \(Z=\sum s_j\bmod n\); event
   \(A_t=\{Z\ne k\}\).  \(V=t,M=1,\Omega=n^t\).  This is also the planted
   auxiliary-multiplicity control: without the pin all \(n\) scalars are valid
   with multiplicity \(n^{t-1}\).
3. **Shares with explicit partial-sum tokens** `partials(n,t,k)`: seeds
   \(s_1,\dots,s_t\) and uniform tokens \(p_1,\dots,p_{t-1}\sim\mathbb Z_n\);
   gates \(A_j=\{p_j\ne p_{j-1}+s_j\bmod n\}\) for \(j=1,\dots,t-1\)
   (\(p_0=0\)), target \(A_t=\{p_{t-1}+s_t\ne k\}\).  \(V=2t-1,M=t\),
   \(\Omega=n^{2t-1}\).
4. **Horner binary witness** `horner(n,b,k)`: bit seeds
   \(\beta_1,\dots,\beta_b\in\{0,1\}\), token seeds
   \(r_1,\dots,r_{b-1}\sim\mathbb Z_n\); gates \(r_i=2r_{i-1}+\beta_i\bmod n\)
   (\(r_0=0\)) for \(i=1,\dots,b-1\), and target
   \(2r_{b-1}+\beta_b\equiv k\pmod n\); scalar output
   \(\sum_{i=1}^b\beta_i2^{b-i}\bmod n\).  \(V=2b-1,M=b\),
   \(\Omega=2^bn^{b-1}\).
5. **Conditional-auxiliary redundant encoding** `condaux(n,k,q=4,m=3)`:
   seeds \(Z\sim\mathbb Z_n\), \(Y_1,\dots,Y_m\sim\mathbb Z_q\); deterministic
   properties \(P_i(Z)\) of size \(c=\lfloor n/2\rfloor\); bad local event
   \(A_i=\{P_i(Z)=1\ \text{and}\ Y_i=(Z+i)\bmod q\}\) (violation of the
   implication constraint), target \(A_t=\{Z\ne k\}\).  \(V=4,M=4\),
   \(\Omega=64n\); local \(p_i=c/(4n)\); target \(p_t=(n-1)/n\).  `condaux`
   **local-only** (drop \(A_t\)) is the local-LL positive baseline.
6. **Split public output-bit checks** `outputbits(n,k)`: seed
   \(Z\sim\mathbb Z_n\); events \(A_j=\{\text{MSB-first bit }j\text{ of }Z
   \ne\text{ bit }j\text{ of }k\}\), \(m=\lceil\log_2 n\rceil\), \(V=1\),
   \(\Omega=n\), all events share \(Z\) (clique).
7. **Positive LL control P1**: 4 variables \(X_0,\dots,X_3\sim\mathbb Z_4\);
   bad event per adjacent path edge = "both endpoints equal 1" (probability
   \(1/16\)); `P1single` has 3 events, `P1duplicated` states every edge
   constraint twice (6 events, identical duplicates).  The planted all-zero
   state satisfies all constraints; \(\Omega=4^4=256\), valid states 216.
8. **Random constraint systems**: \(r=4\) variables \(\sim\mathbb Z_4\),
   \(m=5\) constraints each forbidding \(s\in\{1,2,3\}\) ordered pairs on two
   random variables; 6 unplanted and 6 planted (forbidden pairs exclude a
   planted assignment) with fixed SplitMix64 seeds; \(p=s/16\), \(\Omega=256\).

Sizes: max enumerated \(\Omega=78{,}125\) (partials `n=5,t=4`); exact
absorbing-chain linear solves are restricted to \(\Omega\le500\) (max solved
448 states, residual \(\le2\times10^{-12}\)); positive control MC uses 300
trials/cap 20,000.

---

## 3. Verified results (from `local_lemma_output.txt`)

### 3.1 Direct scalar pin (`direct`)

| n,k | Ω | Pr=1/n | p | graph | LL | sum y | LB | repair draws | TOTAL units | B=n^(1/3) | ACTUAL-MT resamp/draws |
|---|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---|
| 3,2 | 3 | 0.333333 | 2/3 | empty | exact feasible | 2 | 1/3 | 2 | 7 | 1.442 | 2 / 2 |
| 5,3 | 5 | 0.200000 | 4/5 | empty | exact feasible | 4 | 1/5 | 4 | 9 | 1.710 | 4 / 4 |
| 7,4 | 7 | 0.142857 | 6/7 | empty | exact feasible | 6 | 1/7 | 6 | 11 | 1.913 | 6 / 6 |
| 11,6 | 11 | 0.090909 | 10/11 | empty | exact feasible | 10 | 1/11 | 10 | 15 | 2.224 | 10 / 10 |
| 13,7 | 13 | 0.076923 | 12/13 | empty | exact feasible | 12 | 1/13 | 12 | 17 | 2.351 | 12 / 12 |

All exact: \(x=1-1/n,\ y=n-1,\ \mathrm{LB}=\Pr\), criterion residual 0,
linear-solve residual \(\le3.55\times10^{-15}\); `ACTUAL-MT` equals the LL
bound exactly.  This is the basic obstruction instance.

### 3.2 Additive shares (`shares`, planted auxiliary multiplicity)

All cases have \(p=(n-1)/n\), empty graph, exact feasible
\(y=n-1,\ x=1-1/n,\ \mathrm{LB}=1/n=\Pr\), and multiplicity
\(M(k)=n^{t-1}\) valid encodings per valid scalar (without pin every scalar
has the same \(n^{t-1}\)).  \(\Pr=1/n\) is unchanged from `direct`.

| n,t,k | Ω=n^t | M(k)=n^(t-1) | Pr | sum y | repair draws | TOTAL | ACTUAL-MT resamp/draws |
|---|---:|---:|---:|---:|---:|---:|---|
| 5,2,3 | 25 | 5 | 0.2 | 4 | 8 | 16 | 4 / 8 |
| 5,3,4 | 125 | 25 | 0.2 | 4 | 12 | 23 | 4 / 12 |
| 7,2,4 | 49 | 7 | 0.142857 | 6 | 12 | 20 | 6 / 12 |
| 7,3,5 | 343 | 49 | 0.142857 | 6 | 18 | 29 | 6 / 18 |
| 11,2,6 | 121 | 11 | 0.090909 | 10 | 20 | 28 | 10 / 20 |
| 13,2,7 | 169 | 13 | 0.076923 | 12 | 24 | 32 | 12 / 24 |

Repair cost per resampling is \(t\) draws, so expected repair draws
\(=t(n-1)\) and total \(=tn+2t+2\); redundancy multiplies work without
improving probability or LL bound.  No pin (`gate_idxs=[]`) gives
\(\Pr_{\rm gate}=1\), \(M_{\rm nopin}(z)=n^{t-1}\) for every \(z\).

### 3.3 Shares with explicit partial-sum tokens (`partials`)

Exact enumeration on all 7 fixtures:
\(\Omega=n^{2t-1}\), \(|W|=n^{t-1}\), \(\Pr=1/n^t\), \(M(k)=n^{t-1}\)
with pin, and \(M_{\rm nopin}(z)=n^{t-1}\) for all \(z\);
\(\Pr_{\rm gate}=1/n^{t-1}\).  All events have \(p_i=1-1/n\); the
variable-sharing graph is a path on \(t\) events (`E=t-1`), and every fixture
is **LL infeasible by exact edge certificate**
\(p_i p_j=(1-1/n)^2\ge4/9>1/16\).

| n,t,k | Ω | |W| | Pr=1/n^t | M(k) | Pr_gate | LL | ACTUAL-MT resamp/draws (if solved) |
|---|---:|---:|---:|---:|---:|---|---|
| 3,2,2 | 27 | 3 | 0.111111 | 3 | 0.333333 | infeasible, edge 4/9>1/16 | 8 / 16 |
| 3,3,2 | 243 | 9 | 0.037037 | 9 | 0.111111 | infeasible, edge 4/9 | 22 / 50 |
| 5,2,3 | 125 | 5 | 0.040000 | 5 | 0.200000 | infeasible, edge 16/25 | 24 / 48 |
| 5,3,4 | 3125 | 25 | 0.008000 | 25 | 0.040000 | infeasible, edge 16/25 | not solved (Ω>500) |
| 7,2,4 | 343 | 7 | 0.020408 | 7 | 0.142857 | infeasible, edge 36/49 | 48 / 96 |
| 7,3,5 | 16807 | 49 | 0.002915 | 49 | 0.020408 | infeasible, edge 36/49 | not solved |
| 5,4,3 | 78125 | 125 | 0.001600 | 125 | 0.008000 | infeasible, edge 16/25 | not solved |

Exact all-bad product equality holds for all 7 fixtures (mutual independence of
the events via the linear residual bijection), so the probability-only empty
graph yields \(\mathrm{LB}=\Pr=1/n^t\) with \(\sum y_i=t(n-1)\).  But that is
not a variable-resampling work bound: for `n=5,t=2` the count bound is 8 while
actual variable-resampling expectation is 24.  The explicit tokens increase
\(M(k)\) to \(3,9,25,49,125\) while diluting probability from \(1/n\) to
\(1/n^t\) (factor \(n^{t-1}\)).

### 3.4 Horner binary witness (`horner`)

For all 5 fixtures, \(p_i=1-1/n\) for every gate/target event, the
variable-sharing graph is a path (`E=b-1`), and **LL is infeasible by exact
edge certificate** \(p_i p_j=(1-1/n)^2\ge4/9>1/16\).  Chosen targets have
\(M(k)=1\); gate-only multiplicity \(M_{\rm nopin}(z)\in\{1,2\}\) because
\(2^b>n\) (non-uniform induced scalar); \(\Pr_{\rm gate}=1/n^{b-1}\).

| n,b,k | p | Ω=2^b n^(b-1) | |W| | Pr | 1/n | M_nopin min/avg/max | Pr_gate | ACTUAL-MT resamp/draws (if solved) | Ω/|W| restart |
|---|---:|---:|---:|---:|---:|---|---:|---|---:|
| 3,2,2 | 2/3 | 12 | 1 | 0.083333 | 0.333333 | 1/1.333/2 | 0.333333 | 12.5 / 25 | 12 |
| 5,3,3 | 4/5 | 200 | 1 | 0.005000 | 0.200000 | 1/1.600/2 | 0.040000 | 188.0625 / 411.375 | 200 |
| 7,3,4 | 6/7 | 392 | 1 | 0.002551 | 0.142857 | 1/1.143/2 | 0.020408 | 371.69444 / 794.55556 | 392 |
| 11,4,6 | 10/11 | 21296 | 1 | 4.6957e-5 | 0.090909 | 1/1.455/2 | 0.000751 | not solved (Ω>500) | 21296 |
| 13,4,7 | 12/13 | 35152 | 1 | 2.8448e-5 | 0.076923 | 1/1.231/2 | 0.000455 | not solved | 35152 |

Restart diagnostic units (`(V+M)*Ω/|W|`): 60, 1600, 3136, 234256, 386672.
Horner auxiliary randomness does not raise multiplicity; it adds invalid token
states and lowers \(\Pr\) far below \(1/n\).

### 3.5 Conditional-auxiliary encoding (`condaux`) and local-only baseline

Full model (`q=4,m=3`, target pin included): graph is \(K_4\)
(`E=6`, all events share \(Z\)), local \(p_i=c/(4n)\), target \(p_t=(n-1)/n\).
**All four fixtures are LL infeasible by exact edge certificate** on edge
\((0,3)\): local-target products \(2/25=0.08\), \(9/98=0.091837\),
\(25/242=0.103306\), \(18/169=0.106509\), all \(>1/16\); these pairs are
also probabilistically dependent (`pair_prob_dependent=True`, informational).

| n,k,c | Ω | |W| | Pr | 1/n | M(k) | M_nopin min/avg/max | Pr_gate | local p | target p | edge product | ACTUAL-MT resamp/draws (if solved) |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| 5,3,2 | 320 | 36 | 0.112500 | 0.2 | 36 | 36/46.4/64 | 0.725000 | 1/10 | 4/5 | 2/25 | 8.0883876 / 9.6015546 |
| 7,4,3 | 448 | 48 | 0.107143 | 0.142857 | 48 | 27/46.14/64 | 0.720982 | 3/28 | 6/7 | 9/98 | 9.1810173 / 11.459262 |
| 11,6,5 | 704 | 48 | 0.068182 | 0.090909 | 48 | 27/44.64/64 | 0.697443 | 5/44 | 10/11 | 25/242 | not solved (Ω>500) |
| 13,7,6 | 832 | 36 | 0.043269 | 0.076923 | 36 | 36/43.69/64 | 0.682692 | 3/26 | 12/13 | 18/169 | not solved |

\(\Pr=(1/n)(3/4)^{c(k)}\) with \(c(k)=2,1,1,2\), strictly below \(1/n\);
multiplicity \(M(k)=3^{c(k)}4^{3-c(k)}=36,48,48,36\), and without target pin
\(M_{\rm nopin}(z)\in\{27,36,48,64\}\) averaging 43.69--46.4.

**Local-only `condaux` (positive local-LL baseline, target pin removed):**

| n | Pr_gate | graph | sum y | LB | LB≤Pr | x | numeric residual |
|---|---:|---|---:|---:|---|---:|---|
| 5 | 0.725000 | K3 | 0.46040192 | 0.65160459 | True | 0.13304868 | 1.37e-14 |
| 7 | 0.720982 | K3 | 0.51859550 | 0.61980594 | True | 0.14738707 | 3.31e-14 |
| 11 | 0.697443 | K3 | 0.57869279 | 0.58910201 | True | 0.16170508 | 3.72e-14 |
| 13 | 0.682692 | K3 | 0.59632275 | 0.58048070 | True | 0.16581458 | 3.63e-14 |

Thus local redundant constraints admit a valid asymmetric LL certificate; the
full inversion model fails solely because the global scalar pin shares \(Z\)
with every local event and has \(p_t\ge4/5\).

### 3.6 Split output-bit checks (`outputbits`)

All events share the single seed \(Z\), graph is the clique \(K_m\);
\(\Pr=1/n\), \(|W|=1\), \(M(k)=1\), empty auxiliary multiplicity.
**All four fixtures are LL infeasible by exact edge certificate.**

| n,k,m | p_i (exact) | edge cert product | Pr=1/n | ACTUAL-MT resamp/draws | restart Ω/|W| |
|---|---:|---:|---:|---|---:|
| 5,3,3 | 1/5,3/5 | 3/25=0.12 > 1/16 | 0.2 | 4 / 4 | 5 |
| 7,4,3 | 4/7,3/7 | 12/49=0.2449 > 1/16 | 0.142857 | 6 / 6 | 7 |
| 11,6,4 | 3/11,5/11,6/11,7/11 | 21/121=0.1736 > 1/16 | 0.090909 | 10 / 10 | 11 |
| 13,7,4 | 5/13,7/13,8/13 | 40/169=0.2367 > 1/16 | 0.076923 | 12 / 12 | 13 |

Splitting the target into local bit conditions creates a dense dependency
clique; actual resampling reduces to redrawing \(Z\) until \(k\) (expected
\(n-1\) failures), the same work as direct search, with no LL certificate.

### 3.7 Positive controls (`P1single`, `P1duplicated`, MC)

Both have \(\Omega=256, |W|=216, \Pr_{\rm exact}=0.84375\), \(p_i=1/16\),
planted all-good state; no scalar pin (so \(1/n\) bound is `n/a`).

| control | M | graph E/maxdeg | sum y | LB=∏(1−x) | LB≤Pr | repair draw bound | TOTAL units | ACTUAL-MT resamp/draws | MC 300 trials |
|---|---:|---|---:|---:|---|---:|---:|---|---|
| P1single | 3 | 2 / 2 | 0.22181331 | 0.80735782 | True | 0.44362662 | 20.443627 | 0.176 / 0.352 (residual 0) | mean 0.17, max 4; draws mean 0.34 max 8; 300/300 within cap |
| P1duplicated | 6 | 11 / 5 | 0.58491781 | 0.57237312 | True | 1.1698356 | 33.169836 | 0.176 / 0.352 (residual 0) | mean 0.17, max 4; draws mean 0.34 max 8; 300/300 within cap |

Numeric residuals: P1single criterion \(1.12\times10^{-15}\), fixed point
\(1.46\times10^{-15}\) (14 iters); P1duplicated \(1.03\times10^{-14}\),
\(1.99\times10^{-14}\) (30 iters).  Actual expectation is well below the LL
bound.  Duplicating constraints worsens the probability lower bound and cost;
actual work is unchanged because the lowest-index rule never selects the
duplicate when the identical first copy is also violated.

### 3.8 Random constraint systems

12 systems (6 unplanted, 6 planted), \(\Omega=256\), \(m=5\), \(p=s/16\).
Four feasible, eight infeasible (all infeasibilities by numeric monotone
fixed-point divergence; no \(p_ip_j>1/16\) edge because \(s\le3\)).
Feasible lines:

| id | planted | seed | s | p | |W| | Pr | graph E | sum y | LB | LB/Pr |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| R01 | 0 | 201 | 1 | 0.0625 | 192 | 0.750000 | 8 | 0.449319 | 0.650351 | 0.867134 |
| R04 | 0 | 204 | 1 | 0.0625 | 195 | 0.761719 | 8 | 0.452133 | 0.648704 | 0.851632 |
| R09 | 1 | 203 | 1 | 0.0625 | 185 | 0.722656 | 9 | 0.476117 | 0.634601 | 0.878151 |
| R12 | 1 | 206 | 1 | 0.0625 | 185 | 0.722656 | 9 | 0.476117 | 0.634601 | 0.878151 |

Infeasible: R02, R03, R05, R06, R07, R08, R10, R11 (planted and unplanted
with \(s=2,3\)).  Random summary: total 12, feasible 4 (planted 2), infeasible
8 (planted 4); feasible \(\mathrm{LB}/\Pr\in[0.851632,0.878151]\) (all \(\le1\)
verified), max criterion residual \(1.65\times10^{-14}\).  Every feasible line
passed the assertion \(\mathrm{LB}\le\Pr_{\rm exact}+10^{-9}\).

### 3.9 Exact probability-bound / certificate-ceiling checks

- All 31 inversion-family fixtures (direct 5 + shares 6 + partials 7 + Horner 5
  + condaux 4 + outputbits 4): \(\Pr_{\rm exact}\le1/n\) is **True** for all.
- Maximum feasible-LL \(\mathrm{LB}\cdot n\) over all inversion fixtures = **1**
  (attained by direct/shares, where \(\mathrm{LB}=\Pr=1/n\)).
- No feasible certificate anywhere exceeds exact \(\Pr\); all positive/random
  controls also satisfy \(\mathrm{LB}\le\Pr_{\rm exact}\).
- Wishful-certificate demonstration: direct `n=11`, candidate \(x=1/2\) gives
  \(\mathrm{LB}=0.5>\Pr=1/11=0.090909\), but criterion
  \(10/11\le1/2\) is false, so no such certificate exists.

---

## 4. Explicit resampling-oracle costs, memory, stopping assessment

**Public unconditional oracle specs:**
- `direct`: \(A_t\) has \(\mathrm{var}=\{Z\}\); resample 1 scalar uniform
  \(\mathbb Z_n\); cost 1.
- `shares(t)`: \(A_t\) has \(\mathrm{var}=\{s_1,\dots,s_t\}\); resample all
  \(t\) shares uniform; cost \(t\).
- `partials(t)`: gate \(j\) resamples \(\{p_j,s_j\}\) (or
  \(\{p_{j-1},p_j,s_j\}\)); target resamples \(\{p_{t-1},s_t\}\); cost 2--3.
- `horner(b)`: gate \(i\) resamples \(\{r_i,\beta_i\}\) (or
  \(\{r_{i-1},r_i,\beta_i\}\)); target resamples
  \(\{r_{b-1},\beta_b\}\); cost 2--3.
- `condaux`: local event resamples \(\{Z,Y_i\}\) (cost 2); target resamples
  \(\{Z\}\) (cost 1).
- `outputbits`: each check resamples \(\{Z\}\) (cost 1).
- `P1`: each edge event resamples its two endpoint variables (cost 2);
  duplicated copies same.

All these are explicit, public, unconditional uniform draws; no use of \(k\).
The script's `ACTUAL-MT` values confirm the LL bounds where feasible
(direct/shares/P1) and record finite expectations otherwise.

**Conditional repair is not cheap/public.**  Conditioning the target event on
satisfaction asks for a valid witness for \(Q\): for `direct`, \(Z=k\)
literally; for `shares`, set the last share to \(k-\sum_{j<t}s_j\), which needs
\(k\) (solving the DLP); for `partials`/`horner`, local gate conditioning is
easy one-variable repair but conditioning the full target/gates requires a
preimage witness of \(Q\), i.e. inversion.  Public rejection (draw fresh seeds
until target event holds) costs expected \(\Omega/|W|\) full trials: direct
\(n\), shares \(n\) (each trial \(t\) draws, so \(tn\) draws—the same as
unconditional MT), partials \(n^t\), Horner
\(2^bn^{b-1}/M(k)\), condaux \(n(4/3)^{c(k)}\), outputbits \(n\).  Thus either
the repair is circular or it already costs at least the linear search.

**Representative declared costs (toy units):**

| encoding | C_enc | C_dep | C_init | expected repair draws (LL) | C_verify | TOTAL | B=n^(1/3) | status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| direct n=5 | 2 | 1 | 1 | 4 | 1 | 9 | 1.710 | LL feasible, >B by 5.3x |
| direct n=13 | 2 | 1 | 1 | 12 | 1 | 17 | 2.351 | LL feasible, >B by 7.2x |
| shares n=5,t=3 | 4 | 3 | 3 | 12 | 1 | 23 | 1.710 | LL feasible, >B by 13.5x |
| shares n=7,t=3 | 4 | 3 | 3 | 18 | 1 | 29 | 1.913 | LL feasible, >B by 15.2x |
| horner n=5,b=3 | 8 | 7 | 5 | no LL cert | 3 | n/a; restart ~1600 | 1.710 | LL infeasible; Ω/|W|=200 |
| condaux n=5 | 8 | 7 | 4 | no LL cert | 4 | n/a; restart ~71.1 | 1.710 | LL infeasible; Ω/|W|=8.89 |
| P1single | 7 | 6 | 4 | 0.4436 | 3 | 20.44 | n/a (control) | positive LL control |
| P1duplicated | 10 | 12 | 4 | 1.1698 | 6 | 33.17 | n/a (control) | duplicated positive control |

Memory: \(V+C_{\rm dep}\) entries (e.g. direct `1+1`, shares n5t3 `3+3`,
Horner b3 `5+7`, condaux `4+7`; P1 `4+6`/`4+12`);
preprocessing 0.  The exhaustive enumeration and dense Markov-chain solves are
diagnostic tools, not counted as algorithm costs.

**Stopping assessment.**  The exact edge inequalities exclude all tested
multi-event local encodings (`horner`, `partials`, full `condaux`,
`outputbits`) for the variable-sharing LL criterion, independent of any
asymptotic extrapolation.  For `direct`/`shares`, the LL inequalities are
feasible but force \(y=n-1\), hence linear expected resampling work
\(t(n-1)\) already above \(B=n^{1/3}\) on every toy fixture, and their
conditional repair requires inversion.  The probability ceiling \(1/n\) is
attained exactly and cannot be improved by auxiliary randomness; randomness
either merely redistributes multiplicity (`shares`: \(M=n^{t-1}\), \(\Pr=1/n\))
or dilutes \(\Pr\) below \(1/n\) (`partials`, `horner`, `condaux`).  This
satisfies the Priority-10 stopping condition in the tested scope.

---

## 5. Relation to §187 / earlier work (explicit)

- Sec. 187 (`REPLICA_EXCHANGE_OPTION.md`, `replica_exchange_toy.py`,
  `replica_exchange_output.txt`; audit `REPLICA_EXCHANGE_AUDIT.md`): exact
  finite reversible chains, hard prefix and soft Gibbs distributions, replica
  exchange, spectral gap/conductance/Cheeger/hitting time; negative/no
  advantage, stopped; audit corrections recorded.  This file's tests are not a
  rerun and use none of those quantities.
- Priority 10 distinguishes constructive local-lemma resampling with explicit
  dependency inequalities and expected work from equilibrium replica exchange;
  here the local-lemma obstruction is purely probabilistic/dependency-based
  (exact probabilities, exact edge certificates, \(1/n\) ceiling).
- No files from §187 or any other existing workspace file were modified.

---

## 6. Limitations and caveats

- **Tiny toys only:** scalar model \(\mathbb Z_n\), \(n\le13\), seed spaces
  \(\le78{,}125\); no elliptic-curve point arithmetic, modular reduction
  circuit, or cryptographic-size instance is tested.  The scalar abstraction is
  faithful to the target-pin probability obstruction but is not the full ECDLP
  encoding.
- **Toy cost units** are declared draw/check/spec units, not an asymptotic
  lower bound; the \(B=n^{1/3}\) comparison is a finite diagnostic consistent
  with Sec. 3, not a cryptographic estimate.
- **Dependency graph:** LL analysis uses the standard variable-sharing graph
  \(\Gamma_{\rm var}\).  Lopsided/lopsided-shearer refinements and
  event-level resampling oracles with smaller neighbourhoods were not
  implemented; the partials example shows why a probabilistically tighter graph
  cannot automatically carry the variable-resampling work bound.
- **Numerical labels:** exact rational arithmetic only for single-event cases
  and edge certificates; multi-event feasible fixed points are numeric
  (tolerance \(10^{-13}\), residuals reported \(\le3.72\times10^{-14}\));
  random-system infeasibilities are numeric fixed-point divergence, not
  independent proofs.  `ACTUAL-MT` expectations are float64 linear solves with
  reported residuals up to \(1.9\times10^{-12}\), restricted to \(\Omega\le500\)
  and to the lowest-index violated-event rule; other rules can give different
  finite expectations (e.g. duplicate copies are never selected).
- **Probability ceiling scope:** \(1/n\) applies when the scalar seed is
  uniform and scalar correctness is mandatory; Horner's scalar induced from raw
  bits is non-uniform, though exact \(\Pr\le1/n\) still holds on all fixtures
  because tokens dilute.  The ceiling alone yields only a \(\log n\) universal
  bound on \(\sum y_i\); linear work is established for the tested feasible
  direct/share encodings, not for arbitrary hypothetical encodings.
- **Actual MT on infeasible encodings** can still terminate with finite
  expectation (e.g. condaux 8.09/9.18 resamplings on n=5/7, outputbits
  n−1, Horner 188 for n=5 vs Ω/|W|=200); absence of an LL certificate is not a
  proof that a heuristic resampler fails at larger scale, only that no
  expected-work certificate of the required form exists.  Step scaling beyond
  toys is not proved.
- **Positive/random controls** are small; P1 MC uses 300 trials; random systems
  are 12 fixed seeds, not an exhaustive family; duplicate-constraint actual
  work depends on the event-selection rule.
- **No independent audit yet; no \(O(n^{1/3})\), sub-rho, or ECDLP algorithm is
  claimed or supported.**

---

## 7. Files, command, runtime, sizes

- Deliverables only:
  - `LOCAL_LEMMA_OPTION.md` (this file)
  - `local_lemma_toy.py`
  - `local_lemma_output.txt` (456 lines)
- Command: `python local_lemma_toy.py > local_lemma_output.txt` (from
  `workspace`; delivered internal `runtime_s=8.094 s`, under 2 min).
  Environment: Python 3.13.14, NumPy 2.5.5; deterministic SplitMix64 seeds and
  exhaustive enumeration; only the final `runtime_s=` line is timing-dependent.
- Toy sizes: `n ∈ {3,5,7,11,13}`; `direct` Ω≤13; `shares` Ω≤343; `partials`
  Ω≤78,125 (exact MT only Ω≤500); `horner` Ω≤35,152 (exact MT only Ω≤500);
  `condaux` Ω≤832 (exact MT only Ω≤500); `outputbits` Ω≤13; P1 Ω=256; random
  systems Ω=256.  Max exact-MT matrix size 448 states (residual
  \(1.35\times10^{-14}\) for condaux n=7; max reported residual
  \(1.93\times10^{-12}\) for Horner n=7).
- No existing workspace file was modified.

## Audit note (`LOCAL_LEMMA_AUDIT.md`, negative/stopped stands; correction to Sec199 multiplicity claim)

Rerun456 lines identical except runtime6.933 vs8.094; all31 Pr<=1/n/max LB*n1;
direct/shares y/x/LB/Pr/draws/costs verified; multi-event exact edge products
>1/16; condaux local-only residual<=3.719e-14; shares max multiplicity actual49
(n7,t3) with Pr=1/n NOT125; 125 is partials n5,t4 with Pr=1/n^t. Partials
empty-graph bound8 vs actual24; positive controls216/256/.176/.352/300-300;
random4 feasible/8 infeasible LB/Pr .851632-.878151; ACTUAL-MT caveat valid.
Corrections:
- RESEARCH_LOG Sec199 error: shares M(k) up to49 with Pr=1/n; partials up to125
  with Pr=1/n^t.
- Option wording: "every multi-event local encoding" -> tested multi-event
  inversion encodings; shares+partials Pr=1/n^t only partials; multiplicity
 27-125 mixes condaux gate-only27 with partials125.
- Label precision: single-event "exact" closed-form but float64-evaluated not
  rational; condaux residual column fixed-point vs criterion; Sec7 matrix448 is
  448-state space vs max400x400 bad-state matrix; ACTUAL-MT label/output minor;
  "no use of k" holds resampling draws while toy predicates use k placeholder
  for public Q-check; minor P1 draw-bound pairing wording. No O(n^(1/3))/ECDLP.
