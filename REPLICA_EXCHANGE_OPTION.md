# Exact conditional sampling through replica exchange (Priority 10)

**Scope:** ordinary prime-field ECDLP setting of `CODEX_NEXT_IDEAS_5.md` Sec. 3 and
Priority 10: \(E/\mathbb F_p\), \(\langle G\rangle\simeq\mathbb Z/n\mathbb Z\)
with \(n\) prime, \(Q=[k]G\), \(b=\lceil\log_2 n\rceil\), and target total cost
\(T_{\rm total}=2^{b/3+o(b)}\).

**Code:** `replica_exchange_toy.py` · **Output:** `replica_exchange_output.txt`
(185 lines; deterministic non-timing content; run from the workspace root as
`python replica_exchange_toy.py`, Python 3.13.14, NumPy 2.5.5).  Internal
runtime on the delivered run was **39.803 s** (well under 2 min).  No existing
workspace file was modified.

**Status:** no independent audit yet.  All tests are finite small-state toys; this
is an exact/numerical falsification study, not an ECDLP algorithm.

---

## 0. Verdict

**Negative for the tested toys; no reproducible elliptic conductance or
hitting-time advantage over random codebook permutations was found.**  The exact
checks all pass (worst detailed-balance flux residual \(6.9\times10^{-18}\),
worst stationarity residual \(1.1\times10^{-16}\), worst hitting-system residual
\(6.4\times10^{-13}\), worst exchange-flux residual \(1.7\times10^{-18}\)).  The
planted decomposable positive control behaves as intended (substantially larger
gaps and smaller hitting times on the scalar hard/soft chains and on most joint
chains), whereas the elliptic instances are statistically indistinguishable from,
or worse than, the random-permutation controls:

- On scalar hard-prefix chains, for T101 elliptic min gap \(0.0009\), mean
  hitting time \(178.915\), max \(1070\); random permutations give exactly the
  same values and are better \(0/8\) times.  T211: gap \(0.0004\), mean hitting
  \(392.985\), max \(2270\); random better \(0/8\) times.  On smaller fixtures
  random controls are better about half the time (e.g. F5_3 gap \(8/12\), F5_5
  \(6/12\), F3_7 \(6/12\)).
- On scalar soft Gibbs chains at \(\lambda=\ln 2\), the energy histograms at every
  level are **exactly identical** for elliptic and random-permutation controls
  (`hist_eq=True` for all 9 fixtures), by construction.  T101: elliptic min gap
  \(0.0367\), mean hitting \(78.573\), success \(s=0.0956\); random median gap
  \(0.0393\) (range \(0.0228\)--\(0.0445\)), random better gap \(5/8\), better
  hitting \(6/8\).  T211: elliptic gap \(0.0365\), hitting \(136.417\), \(s=0.0543\);
  random median gap \(0.0320\), better gap \(2/8\), better hitting \(4/8\).  The
  planted encoding raises gap to \(0.1067\) (T101) and \(0.0974\) (T211).
- On witness-space arithmetic-constraint chains, the elliptic instance is not
  consistently better across the three fixtures.  F5_5 shows a finite-size
  advantage (elliptic gap \(0.0856\) vs random median \(0.0718\), hitting
  \(99.646\) vs \(170.647\), random better gap \(1/8\), hitting \(0/8\)), but F5_3
  favors random (better gap/hitting \(6/8\)) and F3_7 is mixed (better gap \(2/5\),
  better hitting \(2/5\)).  Moreover the witness random controls preserve scalar
  output codebook mismatch frequencies but **not** the joint witness energy
  histogram (`wit_hist_eq=False`), so the F5_5 gap difference is not a clean
  matched-energy comparison.
- Full joint replica-exchange chains on smallest toys show the same picture:
  T101/T211-scale joint gaps/hitting times are not smaller than random controls,
  and the 2-level smallest joint chain has exact conductance \(0.1432\) for
  elliptic vs random median \(0.1492\) (range \(0.1432\)--\(0.1615\)) and planted
  \(0.1615\).
- Cost/stopping proxies \(T=C_{\rm schedule}+C_{\rm init}+L\tau C_{\rm move}/s\)
  exceed the toy budget \(B=n^{1/3}\) in every tested elliptic case (e.g. T101
  hard \(10006.51>4.747\), T211 hard \(23381.41>6.100\); T101 soft
  \(7478.69>4.747\), T211 soft \(25244.75>6.100\); witness F5_5
  \(12028.50>1.710\)).  The stopping rule is triggered, with finite-parameter
  caveats below.

---

## 1. Formalization

### 1.1 Finite state spaces, public observables, and energies

Let \(\Omega\) be a finite state space and let \(B:\Omega\to\{0,1\}^m\) be a
**public** coordinate-bit encoding.  The public target is the codeword
\(c^*=B(Q)\); the hidden scalar \(k\) is used only to form the test instance
\(Q=[k]G\) and to verify zero sets, never to define an energy, a schedule, or a
transition kernel.

**Scalar space.**  \(\Omega_{\rm sc}=\mathbb Z_n\), state \(s\).  The public
encoding \(B(s)\) is the binary expansion (MSB first) of the \(x\)-coordinate of
\([s]G\), with \(O\) encoded as \(x=p\), followed by the parity bit of \(y\).
For odd \(p\) this is injective on the \(n\) orbit points (verified in the
output).  Define the prefix mismatch energy
\[
E_j^{\rm sc}(s)=\sum_{i=1}^{j}\mathbf 1\{B_i(s)\ne c_i^*\},\qquad j=0,\dots,m,
\]
with \(E_0=0\) and \(E_m(s)=d_H(B(s),c^*)\).  This is the **scalar-only energy
from coordinate mismatch**; it uses only public \(Q\)-coordinate bits.

**Witness space.**  For a small prime-order toy with scalar bit width \(b_s\),
a witness is \(w=(b_0,\dots,b_{b_s-1},r_1,\dots,r_{b_s-1})\), where the bits are
candidate scalar bits and \(r_i\in\mathbb Z_n\) are intermediate Horner tokens
for the modular arithmetic circuit
\[
r_0=0,\qquad r_i\equiv 2r_{i-1}+\beta_i\pmod n\quad (i=1,\dots,b_s),
\]
with \(\beta_i\) the scalar bits from MSB to LSB.  Let
\[
A(w)=\sum_{i=1}^{b_s-1}\mathbf 1\{r_i\not\equiv 2r_{i-1}+\beta_i\pmod n\}
      +\mathbf 1\{s_{\rm int}(w)\ge n\}
\]
be the arithmetic-constraint violation count (including invalid bit patterns),
and let \(t(w)=r_{b_s}(w)\in\mathbb Z_n\) be the output scalar determined by the
bits and the last token.  Define
\[
E_j^{\rm wit}(w)=A(w)+\sum_{i=1}^{j}\mathbf 1\{B_i(t(w))\ne c_i^*\},
\qquad j=0,\dots,m.
\]
This is the **witness-space energy from arithmetic constraint violations on
small circuits/tokens**.  For every state, the last Horner equality is enforced
by the definition of \(t(w)\); the zero set \(E_m^{\rm wit}=0\) is verified to be
the unique consistent witness for \(c^*\), hence for \(Q\).

### 1.2 Intermediate distributions and the exact conditional target

For inverse-temperature parameters \(\beta_j>0\) (or \(\beta_j=\ln 2\) in the
implemented soft chains) define the Gibbs family on a common state space
\[
\pi_j(w)=\frac{\exp(-\beta_j E_j(w))}{Z_j},\qquad
Z_j=\sum_{w\in\Omega}e^{-\beta_j E_j(w)}.
\]
Increasing \(j\) fixes/penalises an increasing subset of the public coordinate
bits of \(Q\).  The terminal **exact conditional target** is the zero-energy
conditional
\[
\pi_* (w)=\pi_L(w\mid E_L(w)=0)
=\frac{\mathbf 1\{E_L(w)=0\}}{|\{v:E_L(v)=0\}|}.
\]
For the injective scalar encoding this is \(\delta_k\); for the witness circuit
it is the uniform distribution on the exact valid witness set (a singleton).
The finite-\(\beta\) Gibbs distribution is an approximation; exact conditional
sampling from it requires rejection/conditioning on \(E_L=0\), with terminal
success probability
\[
s=\pi_L(E_L=0).
\]
This makes the approximation/conditioning explicit and charges \(1/s\) in the
cost.  In the zero-temperature limit \(\beta_j\to\infty\) (all levels), the
prefix Gibbs family converges to the hard nested conditional family
\[
S_j=\{s:B_i(s)=c_i^*,\ i\le j\},\qquad \pi_j=\mathrm{Unif}(S_j),
\]
whose terminal law is exactly \(\delta_k\).  The hard family is included as a
geometry diagnostic; the implementable finite-\(\beta\) family and its exact
joint chain avoid the fact that \(S_m=\{k\}\) already presupposes \(k\) (see
caveats).

**No hand-tuned \(k\).**  \(c^*=B(Q)\) is public; the bit order, level count,
temperatures, and proposal kernel are fixed public functions.  We do not tune a
temperature ladder using \(k\), nor set the terminal distribution by looking up
\(k\).  The planted positive control deliberately uses a decomposable encoding
of the scalar bits, which is a known-easy control, not a proposed ECDLP method.

### 1.3 Reversible transitions and replica exchange

**Within-level kernel.**  Let \(q(x,y)=q(y,x)\) be a fixed symmetric proposal
distribution on \(\Omega\) (support restrictions for hard \(S_j\) are handled by
rejecting proposals outside \(S_j\)).  The Metropolis-Hastings kernel is
\[
P_j(x,y)=q(x,y)\min\!\left(1,\frac{\pi_j(y)}{\pi_j(x)}\right),\quad y\ne x,
\qquad P_j(x,x)=1-\sum_{y\ne x}P_j(x,y).
\]
Then
\[
\pi_j(x)P_j(x,y)=\pi_j(y)P_j(y,x),\qquad \sum_x\pi_j(x)P_j(x,y)=\pi_j(y).
\]
For hard nested supports with uniform \(\pi_j\), this reduces to
\(P_j(x,y)=q(x,y)\) for \(x,y\in S_j\), \(y\ne x\), with reflection/rejection on
\(S_j^c\), symmetric on \(S_j\).

**Exchange kernel.**  For adjacent levels \(j,j+1\) with current states
\(x\in\Omega_j\), \(y\in\Omega_{j+1}\), propose the involution
\((x,y)\mapsto(y,x)\); for hard nested supports reject if \(x\notin S_{j+1}\).
Otherwise accept with probability
\[
a_{j,j+1}(x,y)=\min\!\left(1,\frac{\pi_j(y)\pi_{j+1}(x)}
{\pi_j(x)\pi_{j+1}(y)}\right).
\]
For the hard nested uniform family, whenever allowed this ratio equals \(1\);
the expected exchange acceptance under independent product stationarity is
\[
\mathbb E_{\pi_j\otimes\pi_{j+1}}a_{j,j+1}
=\frac{|S_{j+1}|}{|S_j|},
\]
which depends only on level sizes, not on the elliptic geometry.

**Joint chain.**  The joint target on \(\Omega_0\times\cdots\times\Omega_L\) is
\[
\Pi(x_0,\dots,x_L)=\prod_{j=0}^{L}\pi_j(x_j).
\]
A full sweep kernel mixes (i) single-level updates applying \(P_j\) to one
uniformly chosen replica with probability \(1/2\), and (ii) adjacent exchange
attempts on a uniformly chosen pair with probability \(1/2\).  Each component is
reversible with respect to \(\Pi\); the mixture is reversible, and the
exchange flux satisfies
\(\Pi(x)\Pi\)-swap flux \(=\Pi(x')\) reverse flux pointwise.  All computed
matrices pass the flux/stationarity checks quoted above.

### 1.4 Diagnostics

For a reversible chain with stationary \(\pi\) and edge measure
\(Q(x,y)=\pi(x)P(x,y)\):

- spectral gap \(\lambda_{\rm gap}=1-\lambda_2\), where \(\lambda_2\) is the
  second largest eigenvalue of the reversible similarity
  \(D^{1/2}PD^{-1/2}\);
- conductance
  \[
  \Phi(P,\pi)=\min_{0<\pi(A)\le 1/2}
  \frac{Q(A,A^c)}{\pi(A)},\qquad
  Q(A,A^c)=\sum_{x\in A,y\notin A}\pi(x)P(x,y),
  \]
  computed exactly by subset enumeration on the small chains; Cheeger bounds
  \(\Phi^2/2\le\lambda_{\rm gap}\le 2\Phi\) (equivalently
  \(\lambda_{\rm gap}/2\le\Phi\le\sqrt{2\lambda_{\rm gap}}\)) are checked on
  every exact case;
- overlap diagnostics between adjacent levels:
  Bhattacharyya coefficient
  \(\mathrm{BC}=\sum_w\sqrt{\pi_j(w)\pi_{j+1}(w)}\),
  overlap \(\mathrm{ov}=\sum_w\min(\pi_j(w),\pi_{j+1}(w))\),
  total variation \(1-\mathrm{ov}\), and expected exchange acceptance
  \[
  \bar a_{j,j+1}=\sum_{x,y}\min\!\big(\pi_j(x)\pi_{j+1}(y),
  \pi_j(y)\pi_{j+1}(x)\big);
  \]
- expected hitting time to a target set \(A\):
  \(h_A(x)=\mathbb E_x[\tau_A]\), \(h_A|_A=0\), solving
  \((I-P_{A^c,A^c})h=1\) on \(A^c\); report the mean under the chosen initial
  law (stationary or uniform over starting states).  The Kac return time under
  stationarity is \(1/\pi(A)\).

### 1.5 Distinction from the §66 local-search negative

§66 examined a Boolean/arithmetic-circuit local-search view of scalar
multiplication and found no useful single-temperature gradient (and a polynomial
number of violated gates does not guide local bit flips to a satisfying
assignment).  The present study is not a rerun of that heuristic: it constructs
explicit finite reversible Markov chains, intermediate prefix/Gibbs
distributions, and a joint replica-exchange chain with a verified stationary
product law, then computes exact spectral gaps, conductances, overlaps and
hitting times.  The question is whether the **coupled multi-level process**
has a conductance/overlap advantage.  In the tested toys it does not: the
single-level prefix energies retain the same geometric/additive bottlenecks, and
the energy-histogram-identical random-permutation controls perform equally well
or better.  The terminal law is the exact conditional target defined from
public \(Q\), not a distribution tuned using the hidden \(k\).

### 1.6 Cost accounting

Following Priority 10 and Sec. 3, define
\[
T=C_{\rm schedule}+C_{\rm init}
  +\frac{L\,\tau\,C_{\rm move}}{s},
\]
where \(L\) is the number of replicas, \(\tau\) the number of sweeps (mixing or
hitting-time cost), \(C_{\rm move}\) the per-replica update cost including
**proposed and rejected** transitions and exchange attempts, and \(s\) the
terminal exact-conditional success probability.  Charge additionally:

- \(C_{\rm schedule}\): construction/adaptation of intermediate distributions,
  energies and any adaptive ladder discovery; for a naive prefix ladder we
  charge \(O(Lm)\) energy/coordinate-bit evaluations per schedule build;
- \(C_{\rm init}\): initialization of the full replica population.  For the soft
  chains one uniform scalar per replica is trivial; for the hard diagnostic
  family we charge the public rejection cost
  \(\sum_{j=0}^m n/|S_j|\) (no oracle; this is already \(\ge n\) at level \(m\));
- rejected transitions: included in \(C_{\rm move}\) and in the explicit MH
  diagonal/rejection accounting; exchange rejections are included through
  \(a_{j,j+1}\) (smaller acceptance means more swaps/sweeps to transfer states);
- memory: \(L\) replica states, i.e. \(L|\Omega|\) scalar states or \(L N\)
  witness-token states, plus schedule tables and transition/proposal adjacency;
- \(C_{\rm verify}\): one scalar multiplication/equality check plus checking the
  witness Horner constraints (polynomial in \(b\), not counted as free);
- any auxiliary conditional sampler is disallowed: none is used.  Proposals are
  symmetric local moves plus uniform jumps/token resamples; the only sampling
  from target sets would be explicit public rejection, whose expected cost is
  charged.

---

## 2. Experimental implementation and controls

**Fixtures (all prime-order, curve order and generator order validated):**
`F5_3` \(p=5,a=4,b=2,n=3,G=(3,1)\); `F5_5` \(p=5,a=3,b=2,n=5,G=(1,1)\);
`F3_7` \(p=3,a=2,b=1,n=7,G=(0,1)\); `T11` \(p=11,n=11\);
`T13` \(p=13,n=13\); `T17` \(p=17,n=17\); `T23` \(p=23,n=23\);
`T101` \(p=101,n=107\); `T211` \(p=211,n=227\).  Public encodings have
\(m=4,4,3,5,5,6,6,8,9\) bits respectively and are injective on every orbit.
Two deterministic nonzero target scalars per fixture are used for scalar tests;
tests use only public \(c^*=B(k)\).

**Proposal kernels.**
- Scalar \(q\): with probability \(0.95\), a symmetric local mixture of
  \(\pm1\bmod n\) (total \(1/2\)) and uniform scalar-bit flip (total \(1/2\));
  with probability \(0.05\), a uniform jump over all \(n\) states (including
  self).  Thus \(q\) is symmetric, full support, and hard/reduced chains are
  irreducible after rejection on \(S_j\).
- Witness \(q\): with probability \(0.95\), either a uniform scalar-bit flip
  (weight \(1/2\)) or a single-token uniform resample in \(\mathbb Z_n\)
  (weight \(1/2\)); with probability \(0.05\), a uniform jump over all \(N\)
  witness states.

**Controls.**
- *Random permutation:* fix the public target codeword \(c^*=B_{\rm ell}(k)\)
  and replace the encoding by \(s\mapsto B_{\rm ell}(\rho(s))\) for a
  deterministic xorshift64 Fisher-Yates permutation \(\rho\) of the \(n\)
  scalars.  The codebook and target codeword are unchanged, so every prefix
  coordinate-mismatch histogram is **exactly identical** to the elliptic one
  (verified `hist_eq=True`); only the spatial arrangement relative to local
  proposals changes.  The unique preimage of \(c^*\) is \(\rho^{-1}(k)\), so the
  target scalar moves under the control, as it must under a relabelling.  We
  use \(R=12\) controls for \(n\le13\), \(R=8\) for \(n\ge17\) (scalar);
  \(R=8\) for witness \(N\le200\), \(R=5\) for \(N=392\).
- *Planted decomposable positive control:* \(B_{\rm plant}(s)\) is the
  MSB-first binary expansion of \(s\) (padded with zeros to length \(m\)),
  with target codeword \(B_{\rm plant}(k)\).  Prefix levels therefore fix
  increasing scalar bits directly; local bit flips and small additive moves
  have a gradient.  This is the known-easy positive control.
- *Witness random permutation:* same codebook permutation applied to the scalar
  output \(t(w)\) with fixed c^*.  It preserves scalar output-codebook
  mismatch histograms (`code_hist_eq=True`), but because the arithmetic
  violation count \(A(w)\) couples with the tokens and output, the full witness
  energy histogram need not match (`wit_hist_eq=False`); this is reported as a
  caveat rather than claimed as an exact matching.

**Finite-size/approximation markings.**  Soft Gibbs chains use
\(\lambda=\ln 2\) weights \(2^{-E}\) (exact binary floats) and are proxies for
the \(\lambda\to\infty\) exact conditional law; exact conditional sampling
requires conditioning \(E_L=0\) with success \(s=\pi_L(E_L=0)\), whose inverse is
charged.  Hard-prefix chains are the exact conditional limit and geometric
diagnostics; their top singleton cannot be initialized without knowing \(k\) or
paying public rejection, hence the explicit rejection initialization charge and
the warning that they are not standalone oracle-free samplers.  All tests are
finite small-state toys (\(n\le227\), witness \(N\le392\), joint state spaces
\(9,125,243\)).

---

## 3. Results (verified numbers from `replica_exchange_output.txt`)

### 3.1 Exact/numerical verification residuals

Across all dense matrices (scalar hard, scalar soft, witness, full joint chains):

| check | worst residual |
|---|---:|
| detailed balance \(\max_{i,j}|\pi_iP_{ij}-\pi_jP_{ji}|\) | \(6.939\times10^{-18}\) |
| stationarity \(\max_i|(\pi P)_i-\pi_i|\) | \(1.110\times10^{-16}\) |
| reversible-similarity asymmetry | \(1.110\times10^{-16}\) |
| hitting linear-system residual | \(6.403\times10^{-13}\) |
| adjacent exchange flux residual | \(1.735\times10^{-18}\) |

All exact-conductance cases passed the Cheeger inequalities
\(\lambda_{\rm gap}/2\le\Phi\le\sqrt{2\lambda_{\rm gap}}\) inside the script.
Unique zero sets `E_m=0` were verified for every scalar target and every
witness instance.

### 3.2 Scalar hard-prefix conditional chains

Representative aggregate results (per-fixture worst target across two targets;
`rand med[min,max]` over \(R\) random permutations; `plant` is one positive
control):

| fixture | \(n\) | elliptic min gap | elliptic meanH | elliptic maxH | rand median gap [min,max] | rand better gap | rand better H | planted gap | planted maxH |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| F5_3 | 3 | 0.5083 | 0.461 | 1.967 | 0.9833 [0.5083,0.9833] | 8/12 | 8/12 | 0.9833 | 1.839 |
| F5_5 | 5 | 0.0200 | 5.471 | 50.000 | 0.1507 [0.0200,0.4958] | 6/12 | 6/12 | 0.4958 | 1.758 |
| F3_7 | 7 | 0.0143 | 9.628 | 70.000 | 0.0179 [0.0143,0.3310] | 6/12 | 6/12 | 0.4844 | 2.274 |
| T11 | 11 | 0.0091 | 23.483 | 110.000 | 0.0091 [0.0091,0.0136] | 2/12 | 2/12 | 0.2989 | 2.716 |
| T13 | 13 | 0.0077 | 22.779 | 130.000 | 0.0077 [0.0077,0.0763] | 1/12 | 1/12 | 0.3033 | 4.425 |
| T17 | 17 | 0.0059 | 26.240 | 170.000 | 0.0059 [0.0059,0.0909] | 1/8 | 1/8 | 0.2470 | 3.555 |
| T23 | 23 | 0.0043 | 42.767 | 230.000 | 0.0043 [0.0043,0.0043] | 0/8 | 0/8 | 0.1965 | 3.721 |
| T101 | 107 | 0.0009 | 178.915 | 1070.000 | 0.0009 [0.0009,0.0009] | 0/8 | 0/8 | 0.1031 | 8.838 |
| T211 | 227 | 0.0004 | 392.985 | 2270.000 | 0.0004 [0.0004,0.0004] | 0/8 | 0/8 | 0.0944 | 8.284 |

For T101 the per-level sizes are \(107,64,30,12,6,2,2,2,1\) and the exact
conductance is marked only on small chains; gaps shrink from \(0.1463\) at
level 0 to \(0.0009\) at levels 5--7, with hitting time \(1070\) at level 7
because the final parity moves between a non-local pair of scalars via the
\(0.05/n\) jump.  Expected exchange acceptance is simply
\(|S_{j+1}|/|S_j|\) (e.g. T101 levels: \(0.5981,0.4688,0.4000,0.5000,0.3333,
1.0000,1.0000,0.5000\)), identical for every control with the same codebook.
The planted control reaches gap \(0.1031\) and max hitting \(8.838\) on T101,
confirming the diagnostics detect decomposable structure.

### 3.3 Scalar soft Gibbs chains (\(\lambda=\ln 2\))

For every fixture and target, elliptic and random-permutation energy histograms
at every level are exactly equal (`hist_eq=True` on all 9 aggregate lines).
Representative values:

| fixture | elliptic gap | elliptic meanH | \(s=\pi_m(k)\) | elliptic swap mean | rand median gap [min,max] | rand better gap | rand better H | plant gap | plant \(s\) |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| F5_3 | 0.4655 | 0.774 | 0.5934 | 0.9032 | 0.6637 [0.4655,0.6675] | 9/12 | 9/12 | 0.6675 | 0.5714 |
| F5_5 | 0.2309 | 1.943 | 0.4853 | 0.8615 | 0.2982 [0.1766,0.3900] | 8/12 | 8/12 | 0.4164 | 0.4105 |
| F3_7 | 0.2832 | 3.601 | 0.3478 | 0.8350 | 0.2562 [0.2196,0.3545] | 4/12 | 7/12 | 0.3650 | 0.3200 |
| T11 | 0.1316 | 6.125 | 0.2896 | 0.8598 | 0.1250 [0.0700,0.1637] | 5/12 | 5/12 | 0.1894 | 0.2606 |
| T13 | 0.0787 | 8.378 | 0.2818 | 0.8443 | 0.0878 [0.0750,0.1234] | 8/12 | 3/12 | 0.2043 | 0.2254 |
| T17 | 0.0710 | 10.344 | 0.2337 | 0.8598 | 0.0894 [0.0579,0.1180] | 5/8 | 7/8 | 0.1960 | 0.1939 |
| T23 | 0.0788 | 13.239 | 0.1977 | 0.8508 | 0.0788 [0.0549,0.0889] | 4/8 | 3/8 | 0.1220 | 0.1684 |
| T101 | 0.0367 | 78.573 | 0.0956 | 0.8367 | 0.0393 [0.0228,0.0445] | 5/8 | 6/8 | 0.1067 | 0.0657 |
| T211 | 0.0365 | 136.417 | 0.0543 | 0.8368 | 0.0320 [0.0268,0.0371] | 2/8 | 4/8 | 0.0974 | 0.0419 |

Overlap diagnostics for T101 (elliptic, target \(k=71\)) across levels
\(j=0,\dots,7\) lie in the ranges
\(\mathrm{BC}\in[0.9852,0.9878]\),
\(\mathrm{ov}=\text{swap}\in[0.8285,0.8585]\),
\(\mathrm{TV}\in[0.1415,0.1715]\); for level 0 specifically
\((\mathrm{BC},\mathrm{ov},\mathrm{TV},\text{swap})=(0.9870,0.8496,0.1504,0.8496)\).
Thus at fixed \(\lambda=\ln2\) inter-level acceptance is not exponentially tiny
in the toy, but the terminal success probability is only \(s=0.0956\) (T101)
and \(s=0.0543\) (T211), and the same fixed-\(\lambda\) scaling with \(m\sim b\)
would make \(1/s\) exponential in \(b\) unless \(\lambda\) is changed; larger
\(\lambda\) drives adjacent Gibbs measures apart and shrinks overlap/swap
acceptance.  The soft chains therefore have no free lunch: either \(s\) is
exponentially small (cost \(1/s\)) or the ladder/overlap requires more levels or
adaptive schedule (charged in \(C_{\rm schedule}\)).

### 3.4 Witness-space arithmetic-constraint chains

`F5_3`: \(N=12\), gap \(0.1135\) (ell) vs random median \(0.1400\), meanH
\(9.374\) vs \(17.067\), \(s=0.2606\), planted gap \(0.1976\), planted meanH
\(15.121\), `code_hist_eq=True`, `wit_hist_eq=False`.
`F5_5`: \(N=200\), gap \(0.0856\), meanH \(99.646\), maxH \(149.433\),
\(s=0.0415\), swap mean \(0.8613\); random median gap \(0.0718\)
[0.0651,0.0890], random median maxH \(170.647\) [159.162,183.847]; random
better gap \(1/8\), better hitting \(0/8\); planted gap \(0.1024\), maxH
\(137.953\), \(s=0.0351\).
`F3_7`: \(N=392\), gap \(0.0942\), meanH \(200.447\), maxH \(292.236\),
\(s=0.0203\); random median gap \(0.0903\) [0.0891,0.1048], median maxH
\(308.098\) [228.370,327.194]; random better gap \(2/5\), better hitting \(2/5\);
planted gap \(0.1076\), maxH \(228.336\), \(s=0.0187\).
Only the single F5_5 fixture shows elliptic gap/hitting favor, and it does not
replicate on F5_3 or F3_7; moreover the witness random controls do not preserve
the full witness energy histogram (`wit_hist_eq=False`), so no reproducible
geometric advantage is established.  Exact conductance was computed for F5_3
(all instances, first target; e.g. elliptic \(\Phi=0.1399\), random median
\(0.1501\), planted \(0.1976\)); other witness chains use Cheeger bounds.

### 3.5 Full joint replica-exchange chains

Full matrix product checks pass.  On `F5_3` with all 5 levels
(\(\Omega_{\rm joint}\) size \(3^5=243\)): elliptic gap \(0.0669\), mean hitting
to terminal target \(9.444\), \(\Pi(A)=0.5714\); random median gap \(0.0827\)
[0.0669,0.0885], \(H_{\rm avg}\) median \(8.987\) [7.629,9.444], \(\Pi(A)\)
identical \(0.5714\); planted gap \(0.0723\), \(H_{\rm avg}=8.405\).
On `F5_5` with selected levels \([0,2,4]\) (size \(5^3=125\)): elliptic gap
\(0.0775\), \(H_{\rm avg}=10.196\), \(\Pi(A)=0.5000\); random median gap
\(0.0784\) [0.0534,0.0827], \(H_{\rm avg}\) median \(11.025\) [9.794,15.282],
\(\Pi(A)=0.5000\); planted gap \(0.0839\), \(H_{\rm avg}=11.093\),
\(\Pi(A)=0.4211\).
Smallest 2-level ladder `F5_3`, levels \([0,4]\), state space \(9\), exact
conductance: elliptic gap \(0.1830\), \(\Phi=0.1432\), \(\Pi(A)=0.5714\);
random median gap \(0.1954\), \(\Phi\) median \(0.1492\) [0.1432,0.1615];
planted gap \(0.2077\), \(\Phi=0.1615\).  Thus coupling replicas does not
produce an elliptic conductance/hitting advantage in these exact joint chains.

### 3.6 Cost proxy and stopping rule

The script evaluates \(T_{\rm proxy}=C_{\rm schedule}+C_{\rm init}+L\tau C_{\rm move}/s\)
with \(\tau=\max(\text{mean }H,1/\text{min gap})\), \(C_{\rm move}=1\) per
replica sweep, \(C_{\rm schedule}=Lm\) energy evaluations, and the explicit
initialization costs above (hard: public rejection
\(\sum_j n/|S_j|\); soft: \(L\)); memory is \(L n\) scalar states or \(L N\)
witness states, and verification is one scalar multiplication/constraint
check.  Every elliptic case exceeds the toy budget \(B=n^{1/3}\):

| case | \(n\) | \(B=n^{1/3}\) | elliptic gap | elliptic H | \(s\) | \(T_{\rm proxy}\) | \(>B\)? | planted \(T_{\rm proxy}\) |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| T101 hard | 107 | 4.747 | 0.0009 | 178.915 | 1 | 10006.51 | yes | 480.01 |
| T211 hard | 227 | 6.100 | 0.0004 | 392.985 | 1 | 23381.41 | yes | 876.37 |
| T101 soft | 107 | 4.747 | 0.0367 | 78.573 | 0.0956 | 7478.69 | yes | 4260.78 |
| T211 soft | 227 | 6.100 | 0.0365 | 136.417 | 0.0543 | 25244.75 | yes | 11473.38 |
| witness F5_5 | 5 | 1.710 | 0.0856 | 99.646 | 0.0415 | 12028.50 | yes | 16200.95 |
| witness F3_7 | 7 | 1.913 | 0.0942 | 200.447 | 0.0203 | 39516.65 | yes | 42414.31 |

(The absolute numbers are toy proxies, not asymptotic estimates; the planted
control also exceeds the very small toy \(B\) because of constant factors such
as \(L m\), but its gap/hitting-time improvement is clear.  What matters is that
no elliptic conductance/hitting advantage survives, and the formula's
\(1/s\)/mix/hit terms grow rather than beat the random controls.)

---

## 4. Caveats and stopping-rule assessment

- **Finite toys only:** \(n\le227\), \(b\le9\), witness \(N\le392\), exact
  conductance only for \(n\le11\) / witness \(N=12\) / joint size \(9\).  Other
  conductance values are rigorous Cheeger bounds from the computed spectral
  gaps, not exact conductances.
- **Soft Gibbs is an approximation:** finite \(\lambda=\ln2\) chains have exact
  stationary \(\pi_j\) and verified detailed balance, but exact conditional
  sampling requires conditioning/rejection on \(E_L=0\) with success \(s\)
  shown; \(\lambda\to\infty\) is the exact conditional limit.  The hard-prefix
  family is the exact limit diagnostic; its top level \(S_m=\{k\}\) is not an
  oracle-free initialization, which is why public rejection cost is charged and
  why the full joint chains use the implementable soft family.
- **Witness random controls:** preserve scalar codebook target frequencies
  (`code_hist_eq=True`) but not the joint witness energy histogram
  (`wit_hist_eq=False`); the single F5_5 witness gap/hitting favor is therefore
  a finite-size observation requiring a stricter matched control before any
  interpretation, and it does not replicate on F5_3/F3_7.
- **No adaptive ladder search** was implemented beyond the fixed prefix/Gibbs
  schedules; adaptive schedule discovery is charged in \(C_{\rm schedule}\) and
  is expected to be at least as hard as the overlap problem.  No hand-tuning
  with \(k\) was done.
- **Stopping rule triggered:** conductance/hitting-time proxies imply costs
  above \(B\) in all tested elliptic cases; inter-level acceptance at fixed
  \(\lambda\) is not tiny in these tiny toys, but its terminal success \(s\)
  is already small and would decay exponentially with \(b\) for fixed \(\lambda\);
  no reproducible elliptic advantage over random permutations appears; the
  planted positive control is detected as expected.  Hence this direction is
  stopped in the tested scope.
- **No \(O(n^{1/3})\), sub-rho, or ECDLP algorithm is claimed.**  The study is a
  falsification/diagnostics exercise on tiny exact chains.

## Audit note (`REPLICA_EXCHANGE_AUDIT.md`, negative/stopped stands; write-up corrections only)

Rerun207 lines identical except runtime21.681s vs39.803s; verified formalization
(public encodings/unique zero sets,Gibbs pi_j,exact target vs soft s=pi_L(E_L=0)
charging1/s,hard diagnostic vs oracle-free init,MH/exchange detailed balance,
nested-hard acceptance |S_{j+1}|/|S_j|,reversible joint mixture,gap/conductance/
Cheeger/hitting), residuals/condition numbers, Cheeger cases, all hard/planted/
soft/witness/joint values/random wins/cost proxies; no target-tuned k. Corrections:
1. Sec3.4 planted witness F5_3 conductance0.1586 not0.1976(0.1976 planted min gap).
2. Sec3.4/0 F5_3 mislabels:17.067 random median maxH(median meanH8.566),15.121
   planted maxH(meanH11.812). F5_5 99.646 vs170.647 mixes ell meanH with random
   median maxH; like-for-like slightly favors ell.
3. Sec0 claims T101/T211-scale joint results but joint chains only F5_3(243),
   F5_5(125),2-level F5_3(9); F5_5 planted Havg11.093>ell10.196.
4. Exact-conductance coverage precise wording(T11 random controls partly skipped;
   witness F5_3 first target only; other witness/joint Cheeger only).
5. Control counts joint R5/2-level R8 for n3 notR12; witness F3_7 one target.
6. Aggregate soft/witness s is two-target mean(T101 .0956 vs detailed k71 .0944);
   state and note cost mixes min-gap/mean-H/mean-s.
7. T_proxy>B non-discriminating tiny toys(C_schedule>B and planted everywhere);
   stopping rests no reproducible advantage+disclosed costs not T>B trigger;
   tau/fixed-lambda exponential1/s/"statistically indistinguishable" heuristic/
   descriptive; T_proxy omits verify/memory and undercounts per-move evaluation.
8. Sec187 inherits witness shorthand/exponential heuristic caveats. No O(n^(1/3)).
