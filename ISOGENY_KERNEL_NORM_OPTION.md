# Isogeny-kernel norm option: rational small-degree isogenies with non-rational kernels

**Scope:** ordinary prime-field ECDLP as in `INTERVAL_PRODUCT_NONMATERIALIZED_OPTION.md`,
its audit, and `INTERVAL_PRODUCT_FOURSIGN_OPTION.md`: `E/F_p: y^2=x^3+ax+b`,
`p>3` prime, `n=#E(F_p)` prime, `G` of order `n`, target `Q`, `n != p`,
`gcd(M,n)=1`, `1<M<n`, `p \nmid M`; for asymptotics `L=M^3`, `M \approx n^{1/3}`.
No special CM/isogeny shortcut is assumed in the generic obstruction.  No existing
file was modified.

**Files:** `isogeny_kernel_norm_toy.py`, `isogeny_kernel_norm_output.txt` (exact mod
`p`, deterministic, runtime **~0.10 s internal**), this note.  No `O(n^{1/3})`
ECDLP or interval-product claim is made.

## 0. Verdict

1. **The audit correction is accepted.** Prime order `n` does **not** forbid
   `F_p`-rational isogenies of degree `M` with non-rational kernel points.  For
   prime `ell != p`, such an isogeny exists iff `X^2-tX+p` has a root mod `ell`;
   for `M` square, the scalar map `[sqrt(M)]` is already an `F_p`-rational
   degree-`M` isogeny whose kernel `E[sqrt(M)]` has no nonzero rational point.
   For `M \approx n^{1/3}`, rational small-degree isogenies are common rather
   than forbidden.
2. **Nevertheless they do not produce an order-`M` norm/product evaluator for
   rational interval blocks, EDS windows, or the four-sign resultant that
   escapes the `M^2` barrier.** The kernel `H` of order `M` satisfies
   `H \cap E(F_p) = {O}` (because `gcd(M,n)=1` and `E(F_p)` is cyclic of prime
   order `n`).  Hence every `H`-coset `Q+H` contains **exactly one** rational
   point, and an interval block of `L` rational orbit points lies in `L`
   **distinct** `H`-cosets.  An order-`M` norm collapses full non-rational
   `H`-cosets; it does not collapse a block of rational points.
3. **Concrete identity (the true order-`M` norm).** For odd `M`, a normalized
   rational `M`-isogeny `phi:E->E'=E/H`, kernel polynomial
   `psi_H(X)=prod_{\pm T\in H\setminus O}(X-x(T))` of degree `(M-1)/2`, and
   `phi_x(X)=x(phi(P))` as a degree-`M` rational function of `X=x(P)`:
   \[
   \prod_{T\in H}\bigl(x(P+T)-\alpha\bigr)
   =\psi_H(\alpha)^2\bigl(\phi_x(x(P))-\phi_x(\alpha)\bigr).
   \tag{1}
   \]
   This is an exact `M`-factor collapse, but its `M` roots in the variable `P`
   (or `M` roots in `alpha` for fixed rational `P`) are an `H`-coset, not an
   arithmetic interval.  For a rational block `Q_i=iG`, evaluating the coset
   norm at the target `alpha=x(Q)` gives
   \[
   N_{Q_i}(x(Q)):=\prod_{T\in H}(x(Q_i+T)-x(Q))
   =\psi_H(x(Q))^2\bigl(x(\phi(Q_i))-x(\phi(Q))\bigr)
   \tag{2}
   \]
   and therefore, with `L=|I|`,
   \[
   \prod_{i\in I}N_{Q_i}(x(Q))
   =\psi_H(x(Q))^{2L}\prod_{i\in I}
     \bigl(x(iG')-x(Q')\bigr),
   \qquad G'=\phi(G),\ Q'=\phi(Q).
   \tag{3}
   \]
   Since `psi_H(x(Q)) != 0` for rational `Q`, the zero test is **exactly the
   transported length-`L` interval product on `E'`**, with the same number of
   factors `L`.  No factor, degree, `M^2` pair table, or four-sign resultant is
   reduced.
4. **EDS windows and four-sign resultants transport tautologically.** The
   restriction `phi:E(F_p)->E'(F_p)` is a group isomorphism (not identity)
   sending `[a]G -> [a]G'`; scalar indices, arithmetic progressions, EDS window
   lengths and signed-sum grid dimensions are preserved.  Kernel points have
   order dividing `M` and are disjoint from `<G>`, so they give no new
   relation among the `n`-torsion / EDS indices and no zeros along the rational
   orbit.
5. **Cost.** Even granting the kernel polynomial and `phi_x` for free in
   `O~(M)` space/time, (2)-(3) cost `O~(M)` per `H`-coset/product and leave an
   `L`-factor interval product on `E'`; two-level BDFLS is `O~(sqrt L)=
   O~(M^{3/2})`, and the four-sign/nested-resultant route is still
   `Theta~(M^2)`.  Generic explicit construction of the kernel data is itself
   not `O~(M)` in standard routes (`psi_M` has degree `Theta(M^2)`; the degree-
   `(M-1)/2` rational kernel polynomial is a factor of it).  No `O~(M)` target
   evaluator or `n^{1/3}` algorithm results; the `M^2=L^{2/3}` barrier stands.

---

## 1. Rational isogenies with non-rational kernels: existence and counts

Let `pi` be `p`-power Frobenius on `E`, with characteristic polynomial
\[
f(X)=X^2-tX+p,\qquad t=p+1-n,\qquad D=t^2-4p.
\]
For `ell != p`, `E[ell]` is a two-dimensional `F_ell[pi]`-module.  For
`gcd(M,p)=1`, `E[M] \cong (Z/M)^2`; an `F_p`-rational isogeny of degree `M`
with kernel `H` corresponds to a `pi`-stable subgroup scheme `H \subset E[M]`
of order `M` (finite étale, so Frobenius stability gives definition over `F_p`).

### 1.1 First obstruction: kernel rational points

\[
H(F_p)=H^{\pi=1}\subseteq E(F_p)[M].
\]
Since `E(F_p)` is cyclic of prime order `n` and `gcd(M,n)=1`,
`E(F_p)[M]=0`, hence
\[
H(F_p)=\{O\},\qquad H\cap E(F_p)=\{O\},\qquad H\cap<G>=\{O\}.
\tag{4}
\]
Consequences:

* `phi` is injective on `E(F_p)` and an isomorphism `E(F_p) \to E'(F_p)`
  (same `n=#E(F_p)=#E'(F_p)` for an `F_p`-isogeny).  With `G'=phi(G)`,
  `Q'=phi(Q)`, we have `phi([a]G)=[a]G'` for every `a mod n`; the scalar log
  is preserved, not collapsed.
* Every coset `R+H` with `R \in E(F_p)` contains exactly one rational point,
  namely `R`: if `R+T \in E(F_p)`, then `T=(R+T)-R \in H \cap E(F_p)=\{O\}`.
* For `R \in E(F_p)\setminus\{O\}` and `T \in H\setminus\{O\}`, `R+T` is not
  rational.  Its x-coordinate is also non-rational: if `x(R+T) \in F_p`, then
  `pi(R+T)=\pm(R+T)`.  The `+` case makes `T` rational (impossible); the `-`
  case gives `pi(T)+T=-2R` with left side in `H` and right side in `<G>`,
  hence `2R=O` by (4), impossible for nonzero `R` in odd prime order `n`.
  Thus even the x-coordinates of a rational-point coset `R+H` have only one
  rational value, `x(R)`.

### 1.2 Prime degree `ell`

For prime `ell != p`, rational `ell`-isogeny kernels are 1-dimensional
`pi`-stable subspaces of `E[ell]`, i.e. eigenlines of `pi`.  The number and
field degrees are read from `f(X) mod ell`:

* **Two distinct roots** `lambda, mu in F_ell^*`: two eigenlines, **2**
  rational cyclic `ell`-isogenies.  Neither eigenvalue is `1`, because
  `det(1-pi)=n` and `ell \nmid n`; so neither kernel line contains a rational
  point.  For a nonzero `P` in the `lambda`-eigenline,
  \[
  d_P=\operatorname{ord}_\ell(\lambda),\qquad
  d_x=\min\{d:\lambda^d\equiv \pm1 \pmod\ell\}
  =\begin{cases}d_P/2,& d_P\text{ even and }-1\in<\lambda>,\\
  d_P,& \text{otherwise}\end{cases}
  \tag{5}
  \]
  (odd `ell`), where `d_P` is the point field degree `[F_p(P):F_p]` and `d_x`
  the x-coordinate field degree.  `d_x=1` occurs precisely at `lambda=-1`
  (then `d_P=2`): the point has rational x-coordinate but lies on the
  quadratic twist, not on `E(F_p)`.
* **Double root** `f=(X-lambda)^2 mod ell` (`ell | D`): if `pi` is non-scalar
  on `E[ell]` (a Jordan block; e.g. a ramified prime not dividing the
  conductor of `End(E)`), there is **1** eigenline and **1** rational
  `ell`-isogeny.  If `pi` acts as the scalar `lambda` on `E[ell]` (possible
  when `ell` divides the conductor of `End(E)`/volcano stratum), every line
  is stable and there are **`ell+1`** rational `ell`-isogenies.  Both cases
  are outside the naive "0/1/2" split count and were noted in the
  `ISOGENY_ENSEMBLES_AUDIT.md` correction.
* **Irreducible `f mod ell`**: no eigenline, **0** rational `ell`-isogenies.
  There is still the scalar endomorphism `[ell]:E->E` of degree `ell^2` with
  rational kernel scheme `E[ell]` (order `ell^2`), whose points are all
  non-rational and lie over extension fields.

Thus existence of a rational `ell`-isogeny is equivalent to `f` having a root
mod `ell`; the count is `0` (none), `1` (one eigenline), `2` (two eigenlines),
or `ell+1` (scalar case).

### 1.3 Composite `M`, prime powers, and counts

By CRT, rational subgroup schemes `H \subset E[M]` of order `M` decompose as
`H=\prod_{\ell^e\parallel M} H_\ell` with `H_\ell \subset E[\ell^e]` a
`pi`-stable subgroup of order `ell^e`; the number is multiplicative,
\[
N(M)=\prod_{\ell^e\parallel M} c(\ell^e).
\tag{6}
\]
For primes `ell` not dividing the conductor of `End(E)` (the generic unramified
case), `Z_ell[pi]` is the maximal local order and stable subgroups are ideals
in it:

* **Split distinct roots** `f mod ell`: the two roots lift to `lambda, mu`
  mod `ell^e`; there are **`e+1`** stable subgroups of order `ell^e`
  (`a=0,\ldots,e`), with component orders `ell^a` and `ell^{e-a}`.  Only
  `a=0,e` give cyclic kernels (the two eigenlines); `0<a<e` are non-cyclic
  (for `e=2`, the middle one is `E[ell]=ker[ell]`).  For a cyclic line of
  order `ell^e`, `d_P=ord_{\ell^e}(\lambda_e)` and
  `d_x=min\{d:\lambda_e^d\equiv\pm1\pmod{\ell^e}\}`, where `\lambda_e` is the
  lifted root; for non-cyclic kernels field degrees combine the `lambda`- and
  `mu`-component orders.
* **Ramified double root** (`ell | D_K`, non-scalar local order): a ramified
  quadratic DVR has a unique ideal of each order, hence **1** stable subgroup
  of order `\ell^e` for every `e`.
* **Inert** (`f mod ell` irreducible): the unramified quadratic DVR has
  stable subgroups only of orders `\ell^{2a}`, hence **`c(\ell^e)=1` if `e`
  is even** (the unique subgroup is `E[\ell^{e/2}]`, kernel of the scalar
  `[\ell^{e/2}]`), and **`c(\ell^e)=0` if `e` is odd**.
* **Conductor/scalar strata**: for `ell` dividing the conductor of `End(E)`,
  local counts and volcano positions vary (at `e=1`, `pi` scalar gives
  `ell+1`, non-scalar gives `1`; e.g. `J0_67` has 8 rational 7-isogenies at
  `j=0` and 1 at each conductor-7 curve).  The exact local count is an
  ideal/volcano count; it does not change any obstruction below.

In particular:

* If `M=k^2` is a perfect square, `[k]:E->E` is always an `F_p`-rational
  degree-`M` isogeny with kernel `E[k]` of order `M`; all nonzero kernel points
  are non-rational by (4).
* For squarefree `M` with only generic split primes, `N(M)=2^{\omega(M)}`
  (choices of eigenlines), with genus/kernel species of degree `d_P` up to
  roughly `ell` per prime.
* For `M \approx n^{1/3}`, existence is common, not exceptional: for prime
  `ell \approx M` a random quadratic `f` splits with probability about `1/2`
  (Chebotarev/random-matrix heuristic), and any even prime exponent in `M`
  gives a scalar factor.  T101 in the toy has `N(5)=2`, `N(4)=1` (kernel
  `E[2]=ker[2]`), `N(25)=3`, `N(20)=2`, while `N(8)=0` because `2` is inert
  with odd exponent 3.

---

## 2. The exact order-`M` norm identity and why it misses intervals

Work with odd `M` first (e.g. prime `M \approx n^{1/3}`); even `M` has the same
divisor-pushforward identity with multiplicity at 2-torsion and the same
coset obstruction.  Let `H \subset E` be the rational kernel of order `M`,
`phi:E->E'=E/H`, and choose the standard Vélu normalization `phi^*\omega'=\omega`.
Then the kernel polynomial
\[
\psi_H(X)=\prod_{\{\pm T\}\subset H\setminus\{O\}}(X-x(T))
\in F_p[X]
\]
is monic of degree `(M-1)/2`, and
\[
\phi_x(X)=\frac{N_\phi(X)}{\psi_H(X)^2},
\]
with `N_\phi` of degree `M` and `phi_x(X)=X+O(1/X)` as `X\to\infty` (in
particular `phi_x` has degree `M` as a rational map on the x-line, with poles
at `x(T)` for `T\in H\setminus O`).

**Lemma (norm identity).** For all points `P` (over `\bar F_p`, away from the
poles) and all `alpha`,
\[
\prod_{T\in H}\bigl(x(P+T)-\alpha\bigr)
=\psi_H(\alpha)^2\bigl(\phi_x(x(P))-\phi_x(\alpha)\bigr).
\tag{7}
\]
*Proof sketch.* For fixed `alpha`, the left side is `H`-translation invariant,
hence pulled back from a rational function on `E'`.  Pick `P_0` with
`x(P_0)=\alpha`; as a function on `E'`, the divisor of the left side is
`[\phi(P_0)]+[-\phi(P_0)]-2[O]`.  Hence it is a scalar multiple of
`x(Q')-x(\phi(P_0)) = \phi_x(x(P))-\phi_x(\alpha)`.  Comparing the leading
terms as `P\to O` (or the pole orders at `x(T)`) with the chosen normalization
gives the scalar `\psi_H(\alpha)^2`.  (If `\phi^*\omega'=c\,\omega`, the factor
is a nonzero `alpha`-independent scalar multiple; in the Vélu normalization it
is exactly `1`.) `\square`

The toy verifies (7) exactly over `F_101` for both degree-5 kernels
(`6/6` rational `(P,\alpha)` pairs each, using x-only addition over `F_{p^2}`
for the kernel quadratic roots).

For rational `P \in E(F_p)`, define the **coset norm polynomial**
\[
N_P(\alpha):=\prod_{T\in H}\bigl(x(P+T)-\alpha\bigr)
=\psi_H(\alpha)^2\,x(\phi(P))-N_\phi(\alpha)\in F_p[\alpha],
\tag{8}
\]
a degree-`M` polynomial over `F_p`.  Its rational roots are severely limited:

* `x(P)` is a root (the `T=O` factor).
* If `alpha=x(R)` with `R \in <G>` (a rational orbit x-coordinate) and
  `P \in E(F_p)\setminus\{O\}`, then `N_P(\alpha)=0` iff `P+T=\pm R` for
  some `T\in H`.  Both `P` and `\pm R` are rational, so
  `T=\pm R-P \in H \cap E(F_p)=\{O\}` by (4), hence `P=\pm R` and
  `\alpha=x(P)`.  There are no other rational orbit roots.  (This remains true
  when some `x(T)` are rational on the twist: `P+T` has non-rational x by
  §1.1, and `psi_H(x(P)) != 0` because `X_E` is the square locus while a
  rational kernel x-value would be a non-square/twist x-value.)

So `N_P(\alpha)` has the **single** rational x-root `x(P)`; its other `M-1`
roots are non-rational (± pairs in extension fields, or twist-related
non-rational x-values).  The toy confirms: for `P=Q_i` (`i=1,\ldots,5`) and
all 106 nonzero orbit targets, `N_{Q_i}` has exactly 2 zeros (`k=i,n-i`, one
x-value), never more.

For the target `Q` and orbit block `Q_i=iG`, apply (7) with `P=Q_i`,
`alpha=x(Q)`:
\[
N_{Q_i}(x(Q))
=\psi_H(x(Q))^2\bigl(x(\phi(Q_i))-x(\phi(Q))\bigr)
=\psi_H(x(Q))^2\bigl(x(iG')-x(Q')\bigr).
\tag{9}
\]
Since `psi_H(x(Q))` is a nonzero scalar in `F_p^*` (indeed `x(Q)\notin
\{x(T)\}`), multiplying over `i\in I` gives exactly (3):
\[
\prod_{i\in I} N_{Q_i}(x(Q))
=\psi_H(x(Q))^{2L}\,F_{\phi(I)}(x(Q')),
\tag{10}
\]
where `F_{\phi(I)}(\alpha')=\prod_{i\in I}(\alpha'-x(iG'))` is the interval
product of the **same length `L`** on the isogenous curve `E'`.  This is a
concrete identity, not a lower bound, and it shows precisely what the order-`M`
norm does: it replaces each rational factor by a full `H`-coset norm, which
factors out a known scalar `psi_H(x(Q))^2` times the corresponding rational
factor on `E'`.  Equivalently, the full product is the norm of the interval
polynomial along the isogeny; it is degree `ML` with rational factor
`F_I(x(Q))` of degree `L` and a complementary degree `(M-1)L` non-rational
factor.  Extracting the rational factor from the full norm is equivalent to
the original interval problem (its rational roots are exactly the `x(iG)`
which were already known; no target-dependent compression occurs).

The toy checks (9)-(10) for both 5-isogenies on T101: block `I={1,...,5}`,
all 106 targets, `0/106` mismatches and `0` zero-set mismatches; the full
coset norm product has the same 10 zeros (`k=1..5,102..106`) as the original
5-factor interval product.  No block is a single `H`-coset: `H` has order
`5`, while block differences are nonzero multiples of `G` of order `n=107`.

**Why no block-coset collapse is possible in general.** Suppose a block
`B={R_i}` of rational points were an `H`-coset (or a union of `H`-cosets
permuted by `H`).  Two distinct points in one coset differ by
`T\in H\setminus\{O\}`; if both are rational, `T` is rational, contradicting
(4).  More directly, if `B` is a set of translates closed under a nonzero
`T\in H`, then for `R\in B`, `R+T` must be another rational point in `B`;
then `T=(R+T)-R` is rational, again contradicting (4).  For an arithmetic
block `{Q-iG}`, the difference of two block points is `(j-i)G`, which has
order `n` whenever `0<|j-i|<n`; it cannot lie in `H` of order `M<n`.  This is
the same prime-order obstruction as in the audit, but now stated at the
correct level: it excludes kernel-coset block collapse **even when the
rational degree-`M` isogeny exists with non-rational kernel**.  The stronger
false statement "there is no rational degree-`M` isogeny" is not used and is
not true.

**Kernel x-values can be rational on the twist, but still do not help.**
For example, at a split prime with eigenvalue `lambda=-1`, the kernel points
`T` satisfy `pi(T)=-T`, so `x(T)\in F_p` while `T\notin E(F_p)` (they
correspond to rational points of the quadratic twist `E^d`, with `f(x(T))` a
non-square).  The toy's `J0_67` control at `ell=3` has `psi_3(X)=3X(X^3+28)`
mod 67: the linear kernel `x=0` is rational in x, but `f(0)=7` is a
non-square (`Legendre=-1`), so the kernel points lie in `F_{p^2}\setminus
E(F_p)` and `x=0` never appears among the 78 rational orbit x-values.  Thus
twist-rational x-coordinates are still disjoint from `X_E`, and (9)-(10)
continue to hold without any extra rational roots.

---

## 3. EDS windows, four-sign resultants, and nested norms

### 3.1 EDS / division-polynomial window

The EDS `W_m=\psi_m(G)` is attached to the rational subgroup `<G>` of order
`n`, via `x(kG)-x(iG)=-W_{k+i}W_{k-i}/(W_k^2W_i^2)`.  An `F_p`-rational
`M`-isogeny `phi` acts on rational points by `[a]G \mapsto [a]G'` (scalar
index preserved).  Therefore:

* The EDS of `G'=phi(G)` on `E'` has the same quasi-period/group order `n`;
  the window identity for an interval `I` on `E` transports to the same-length
  window on `E'`, with `2L` (or `2L+1` including `W_k`) terms, not fewer.
* The dual isogeny satisfies `\hat\phi(\phi(P))=[M]P`; pulling a window back
  via `\hat\phi` gives scalar indices multiplied by `M`, a step-`M` window of
  the same length `L`, not a compression of the contiguous interval.
* Kernel points have order dividing `M` with `gcd(M,n)=1`; `H` is disjoint
  from `<G>` and from the `n`-torsion EDS indices.  Their field degrees
  (§1.2-1.3) do not enter `W_{k\pm i}`.  Evaluating a kernel polynomial at
  orbit points gives `psi_H(x(iG)) != 0` for all `i` (`106/106` in toy), no
  zero/telescoping recurrence.  The full division polynomial `\psi_M` has
  degree `\Theta(M^2)`; the order-`M` kernel polynomial is only a factor of
  it, but its roots are unrelated to the `G`-orbit.

Thus no EDS-window collapse beyond the existing secret-index tautology.

### 3.2 Four-sign resultant `T_4`, `F_{BC,4}`, pair-sum barrier

`phi_x` induces a bijection on rational x-coordinate sets `X_E \to X_{E'}`
and `phi` is a group homomorphism, so `phi` maps the progression grid
`A_a=[1+a]G`, `B_b=[M(b+1)]G`, `C_c=[M^2(c+1)]G` to the same grid on `E'`
with `G'` in place of `G`.  Signed sums map bijectively:
\[
x(\pm A_a\pm B_b\pm C_c)\longleftrightarrow
x(\pm A'_a\pm B'_b\pm C'_c).
\]
Hence `T_4`, `F_{BC,4}`, `Res_Z(h_A,F_{BC,4})`, `P_{BC}` and the pair-sum
tables retain their exact degrees (`M^2`, `2M^2`, `4M^2`, etc.) and their
`Theta(M^2)` materialization/streaming costs.  Inserting an `H`-coset norm at
a grid point replaces one rational factor by a degree-`M` coset polynomial
whose `M-1` non-rational roots are additional extension roots; it multiplies
the polynomial degree by `M` and factors out known `psi_H` powers, but does
not reduce the `M^2` pair branches (`x(B\pm C)`), the `M^2` resultant degree,
or the number of target evaluations.  The four-sign counting obstruction
`max(|I|,|J||K|)\ge\sqrt{L/4}` is unchanged because the rational roots of
the full coset products are still one per rational grid point and lie in
distinct `H`-cosets.

### 3.3 Product trees and scalar nested norms

The norm identity (10) is compatible with product trees only by multiplying
the tree leaves: each rational leaf `(x(Q)-x(iG))` becomes a degree-`M`
coset norm, while the transported interval product still has `L` leaves on
`E'`.  Streaming the `M` factors of one coset costs `O~(M)`, but there are
`L` cosets, so direct use is `O~(L M)` (worse), and factoring out the common
`psi_H(x(Q))^{2L}` leaves the `L`-factor product on `E'` (best known structured
evaluator `O~(sqrt L)=O~(M^{3/2})`; four-sign nested resultants
`Theta~(M^2)`).  No new halving/product-tree recurrence arises: `H`-cosets
are not intervals and `phi` does not map a shorter rational interval onto a
longer one.

---

## 4. Cost accounting

Let `M \approx n^{1/3}`, `L=M^3`; `O~` suppresses polylog factors.

| Item / operation | Cost / size | Space | Comment |
|---|---:|---:|---|
| Existence/count of rational `ell`-isogenies | `O(log ell)` field ops | `O(1)` | solve `X^2-tX+p \equiv 0 \pmod\ell`; root count + repeated-root stratum |
| Count/counts for composite `M` | `O(\omega(M))` local tests | `O(1)` | CRT product (6); local prime-power counts as in §1.3 |
| Kernel polynomial `\psi_H` | degree `(M-1)/2`, `O(M)` coefficients | `O(M)` | generic explicit construction is a factor of `\psi_M` of degree `\Theta(M^2)`; standard division-polynomial/modular/Elkies route is not `O~(M)` (no lower bound asserted) |
| `phi_x` rational map | degree `M`, numerator degree `M` | `O(M)` | Vélu from `\psi_H`; evaluation `O~(M)` fast, `O(M)` naive |
| One kernel-coset norm (7)-(9) | `O~(M)` field ops | `O~(M)` | evaluate `\psi_H`, `phi_x`, `phi(P)`; `M` non-rational factors collapsed |
| Coset norm for each of `L` orbit points | `L\cdot O~(M)=O~(M^4)` naive | `O~(M)` | or factor common `\psi_H^{2L}`: leaves same `L`-factor interval on `E'` |
| Rational interval product on `E'` | `O~(M^{3/2})` (two-level BDFLS) | `O~(M^{3/2})` | same exponent as original; no gain |
| Four-sign `T_4` / nested resultant | `Theta~(M^2)` time; `Theta(M^2)` materialized / `O~(M)` streaming | `Theta(M^2)` coeffs | isogeny transports grid and adds only known `psi_H` factors; barrier unchanged |
| Required `O~(M)` non-materialized interval evaluator | **not achieved** | **not achieved** | no `O(n^{1/3})` ECDLP claim |

Special note on construction: in the twist case `lambda=-1\bmod M` (or more
generally when `M` divides the twist order and the kernel is generated by a
rational twist point), one can choose a random twist point, multiply by the
known cofactor `#E^d(F_p)/M`, and enumerate its multiples in `O(M)` group ops
to obtain the rational-x kernel polynomial; this does construct genuine
rational `M`-isogenies cheaply in that family, but their x-values lie in the
non-square locus of `E`, still disjoint from `X_E`, and the norm identity still
only collapses twist/non-rational cosets.  In the generic split case the
kernel points lie in extension fields of degree `d_P` (often `Theta(M)` or a
divisor of `M`), so adjoining individual points is expensive; the `F_p`
kernel polynomial is the compact object.  Neither construction route changes
the rational-block obstruction.

---

## 5. Proved vs empirical vs open

**Proved / exact (given standard elliptic-curve theory).**
* `H(F_p)=\{O\}`, `H\cap E(F_p)=H\cap<G>=\{O\}` for every rational
  degree-`M` isogeny with `\gcd(M,n)=1`, prime `n` (4); `phi` is a group
  isomorphism on `E(F_p)` preserving scalar indices; every rational-point
  `H`-coset has exactly one rational point.
* Prime-degree existence/counts: 0 irreducible, 1 non-scalar double root,
  2 distinct roots, `ell+1` scalar double-root stratum; prime-power local
  counts for unramified split/ramified/inert orders, CRT formula (6);
  rational `M`-isogenies with non-rational kernels exist (e.g. `[k]` for
  `M=k^2`) and are not forbidden by prime `n`.
* Kernel field-degree formulas (5) for split cyclic eigenlines, including
  `x(T)\in F_p` iff `pi T=-T` (twist rational x, point degree 2) and
  disjointness of rational kernel x-values from `X_E`.
* Norm identity (7) (for odd `M`, any normalized rational isogeny), coset
  norm polynomial (8), unique rational orbit root `x(P)`, transport identity
  (9)-(10), and block-coset impossibility.
* Transport of EDS windows and four-sign grids/resultants by an `F_p`-isogeny;
  unchanged degrees/counts and `M^2` table barrier in the nested-resultant
  model.

**Empirical / finite-toy (exact mod `p`, `p<=1009`).**
* Fixture root/degree tables for T101, T211, T1009, J0_67 at primes `2..19`;
  composite counts T101 (`M=4,5,8,19,20,25`); T101 `psi_5` splitting into
  six irreducible quadratics, only two subgroup-closed kernels, both
  x-degree 2/point degree 4; norm identity `6/6` for both 5-isogenies;
  `phi(kG)=k phi(G)` checks; `N_{Q_i}` zeros `[2,2,2,2,2]`; block transport
  identity `0/106` mismatches, zero-set mismatches 0, 10 zeros; original
  interval product same zero set.
* `J0_67` `ell=3` control: `psi_3` factors as linear `x` (rational twist
  x-value, `f(0)=7` non-square, point degree 2) times irreducible cubic;
  `x=0` never occurs in the 78 nonzero rational orbit x-values.
* These finite checks are evidence for the identities/degrees, not asymptotic
  constants or cryptographic-scale measurements.

**Open / model-specific.**
* No unconditional lower bound against arbitrary non-resultant arithmetic
  circuits that might exploit the correlated progression roots without a norm
  or kernel-coset formulation.  The obstruction here is exact for kernel-coset
  norms, isogeny transport, EDS transport, and the four-sign resultant/table
  model; it does not rule out a completely different sub-`M^2` circuit.
* Special CM/endomorphism families (e.g. `j=0`, `j=1728` small-degree
  non-scalar endomorphisms) can have additional rational isogenies/endomorphisms
  (e.g. degree-3 automorphism differences), but their kernels still satisfy
  (4); non-coset special-family theta/endomorphism mechanisms are outside this
  ordinary prime-field analysis.
* Generic explicit construction cost of a rational `M`-isogeny/kernel
  polynomial is not proved `\Omega(M^2)` here; only the standard
  division-polynomial degree `\Theta(M^2)` and the failure of the norm to
  evaluate intervals are shown.
* No cryptographic-scale implementation, constants, or `O(n^{1/3})` ECDLP
  claim; the concrete structured interval baseline remains two-level BDFLS
  `O~(n^{1/2})`, with the four-sign nested route `Theta~(M^2)=Theta~(L^{2/3})`.

**What would refute this note's obstruction (positive mechanism).**
An explicit `O~(M)`-work/space arithmetic circuit evaluating `F_I(x(Q))` (or
`T_4`) from the public progressions, not reducible to (10), with no `L`-factor
transported product and measured slopes near `1` in `M`; or a rational
isogeny/coset of order `M` whose kernel contains a nonzero block difference
(impossible by (4) for `M<n` prime order), or a non-coset norm/identity whose
rational root multiset is an interval block rather than a union of
`H`-cosets.

## Audit note (`ISOGENY_KERNEL_NORM_AUDIT.md`)

Core correction/obstruction sound; toy rerun0.064s vs0.103s exact all checks.
Corrections:
- Toy output mislabels irreducible quadratics as roots_in_Fp2=False (not irreduc
  actually means roots in Fp).
- Note conflates conductor End(E) with conductor Z[pi]; J0_67 ell=7 is
  counterexample (scalar Frobenius at j=0 despite maximal End(E)).
- "Every H-coset contains exactly one rational point" -> every coset meeting
  E(Fp).
- Norm identity (7) needs alpha away from kernel x-values; polynomial form (8)
  extends all alpha.
- d_P divides phi(M), not generally M.
- Minor degree labels P_BC2M^2-1, T4 alpha-degree Theta(M^3), "M^2 resultant
  degree", J0_67 ell3 called split, "78 x-values" actually39 distinct x-values,
  even-M norm sketch unverified.
- Cost generic kernel construction Theta(M^2) via psi_M/division polys not free
  O~(M); only twist cases cheap O(M) and do not help rational blocks.
No O(n^(1/3)) algorithm.
