# Four-sign interval-product norm identity and compressed evaluator

**Scope:** ordinary prime-field ECDLP / Codex Direction 1 as in
`CODEX_NEXT_IDEAS.md`, `INTERVAL_PRODUCT_FAST_OPTION.md`,
`INTERVAL_PRODUCT_NONMATERIALIZED_OPTION.md` and its audit: `E/F_p:
y^2=x^3+a x+b`, `p>3` prime, `n=#E(F_p)` prime, `G` of order `n`, target `Q`,
`L=M^3`, grid `A_a=[1+a]G`, `B_b=[M(b+1)]G`, `C_c=[M^2(c+1)]G` (`0<=a,b,c<M`),
`s0=1+M+M^2`. No existing file was modified. No `O(n^{1/3})` ECDLP/algorithm
claim is made.

**Files:** `interval_product_foursign_toy.py`,
`interval_product_foursign_output.txt` (exact mod-`p`, deterministic, runtime
**0.62 s**), this note.

## 0. Verdict

1. **Corrected algebra.** The old `E_BC` resultant is only the two-class
   product `A ± (B+C)`. The exact four-sign object is
   `T_4(alpha)=prod_{a,b,c} S_4(X_a,Y_b,Z_c,alpha)`, equivalently the norm
   `Res_Z(h_A(Z), F_{BC,4}(alpha,Z))` with
   `F_{BC,4}(alpha,Z)=prod_{b,c} S_4(Z,Y_b,Z_c,alpha)`. It is also a single
   resultant through `P_BC(U)=prod_{b,c} S_3(Y_b,Z_c,U)`:
   `F_{BC,4}=F_0(Z,alpha) Res_U(S_3(Z,alpha,U),P_BC(U))`. The two-branch form
   needs both `x(B+C)` and `x(B-C)` tables (plus one systematic degenerate
   pair `B_{M-1}=C_0`, where `B-C=O`/infinity is handled specially).
2. **Compressed evaluator: space saved, time barrier restored.** A streaming
   resultant evaluator computes `T_4(alpha)` without storing any
   `Theta(M^2)` pair table or polynomial: setup and streaming space are
   `O~(M)`, using `2M` evaluations of `P_BC(u)` (each a degree-`M` by
   degree-`2M` resultant). Its target time is still **`Theta~(M^2)=Theta~(L^{2/3})`**
   in the fast polynomial/resultant model, and materialising `F_{BC,4}` still
   costs `Theta(M^2)` coefficients. This is asymptotically **worse** than the
   existing two-level BDFLS baseline `O~(sqrt L)=O~(M^{3/2})`; it does not
   yield `O~(M)`.
3. **Product-tree correction.** The old one-branch recursion
   `F_[0,2K)(alpha)=F_[0,K)(alpha)F_[0,K)(x(Q-KG))` is false
   (`353 != 209 mod 1009`). The correct translation norm is two-branch:
   `prod_{i in I}(alpha-x(iG+T))(alpha-x(iG-T)) =
   Res_Z(h_I,q(alpha,Z;x(T)))/Res_Z(h_I,F_0(Z,x(T)))`.
   It evaluates a symmetric pair of translated copies, not a half-interval.
   A single norm on `|I|=K` still needs `K` roots/leaves; it saves only a
   constant factor over direct products. Batching translations is BDFLS
   (`O~(sqrt L)`); nesting again gives the `M^2` intermediate,
   not an improved exponent.

All algebraic identities below are exact; the finite toy checks are
empirical evidence for the specific fixtures/degrees, not asymptotic proofs.

---

## 1. Corrected four-sign polynomial/norm identities

### 1.1 Projective `S_3` and `S_4`

Use the homogeneous binary quadratic in `(U,V)`:

\[
\widetilde S_3(X,Y;U,V)=F_0(X,Y)U^2+F_1(X,Y)UV+F_2(X,Y)V^2,
\]
\[
S_3(X,Y,U)=F_0(X,Y)(U-x(P+Q))(U-x(P-Q)),
\]
\[
S_4(X,Y,Z,W)=\operatorname{Res}_{U,V}
 \bigl(\widetilde S_3(X,Y;U,V),\widetilde S_3(Z,W;U,V)\bigr).
\]

`S_3` is symmetric in its three x-arguments and homogeneous degree 2 in
`(U,V)`; `S_4` is symmetric in `X,Y,Z,W` and degree `<=4` in each argument.
Roots at infinity (`F_0=0`, i.e. `P=±Q`) are kept by the fixed-degree
Sylvester/binary resultant. The zero set of `S_4` is the signed four-point
relation `±P±Q±R±S=O`. For fixed `X,Y,Z`, `S_4(X,Y,Z,W)` has degree 4 in
`W` with leading coefficient `S_3(X,Y,Z)^2`; when `S_3(X,Y,Z)=0` (a triple
sum relation such as `A+B=C`) the affine degree drops to 3 and one root is
at infinity.

### 1.2 Four-sign product `T_4`

Define
\[
T_4(\alpha)=\prod_{a,b,c} S_4(X_a,Y_b,Z_c,\alpha)\in\mathbb F_p[\alpha].
\]
Its finite zero set is exactly the orbit four-sign signed x-value set
\[
\mathcal Z_4=\{x(s_1A_a+s_2B_b+s_3C_c): s_i\in\{\pm1\}\}
\]
(duplicates removed), i.e. the four sign classes modulo overall negation.
This is the correct replacement for the old double-sign test `T_2`; `E_BC`
alone gives only `{x(A_a ± (B_b+C_c))}`.

Define also
\[
F_{BC,4}(\alpha,Z)=\prod_{b,c} S_4(Z,Y_b,Z_c,\alpha),
\qquad
h_A(Z)=\prod_a(Z-X_a).
\]
Since `h_A` is monic,
\[
T_4(\alpha)=\operatorname{Res}_Z\bigl(h_A(Z),F_{BC,4}(\alpha,Z)\bigr)
=\prod_a F_{BC,4}(\alpha,X_a).
\tag{4}
\]
This is a norm from the degree-`M` algebra `F_p[Z]/(h_A)`.

### 1.3 Pair-root and `P_BC` forms; degenerate pair

For every pair `(b,c)` except one,
\[
S_4(Z,Y_b,Z_c,\alpha)
=F_0(Y_b,Z_c)^2\,S_3(Z,\alpha,x^+_{bc})\,S_3(Z,\alpha,x^-_{bc}),
\]
with `x^+_{bc}=x(B_b+C_c)`, `x^-_{bc}=x(B_b-C_c)`.
Because `B_{M-1}=[M^2]G=C_0`, exactly one pair `(b*,c*)=(M-1,0)` is
degenerate: `B_{M-1}-C_0=O`, so `x^-_{b*c*}=infinity` and
`\widetilde S_3(Y_*,Z_*;U,V)=V(F_1U+F_2V)` is linear in `U` with one
projective root at infinity. Keep this single factor as
`S_4(Z,Y_*,Y_*,\alpha)` (which still has degree 4 in `Z` for generic
`\alpha`, with a double root `Z=\alpha` from the infinity root). Writing
`\mathcal P` for the nondegenerate pairs and
\[
E^\pm_{BC}(\alpha,Z)=\prod_{(b,c)\in\mathcal P}S_3(\alpha,x^\pm_{bc},Z),
\]
one has the exact identity
\[
F_{BC,4}(\alpha,Z)
=C_{\rm nondeg}\,S_4(Z,Y_*,Y_*,\alpha)\,E^+_{BC}(\alpha,Z)E^-_{BC}(\alpha,Z),
\quad
C_{\rm nondeg}=\prod_{(b,c)\in\mathcal P}F_0(Y_b,Z_c)^2\neq0.
\tag{5}
\]
The plus branch `E^+_{BC}` is the old `E_BC`; adding `E^-_{BC}` and the
degenerate factor supplies `A+B-C` and `A-B+C`.

Equivalently, define the affine polynomial
\[
P_{BC}(U)=\prod_{b,c} S_3(Y_b,Z_c,U).
\]
It has one linear factor from the degenerate pair, so
`deg P_{BC}=D=2M^2-1` (not `2M^2`), and
\[
F_{BC,4}(\alpha,Z)=F_0(Z,\alpha)\,
  \operatorname{Res}_U\bigl(S_3(Z,\alpha,U),P_{BC}(U)\bigr).
\tag{6}
\]
This is exact including the degenerate pair: the `F_0(Z,\alpha)`
`=(Z-\alpha)^2` factor supplies the missing infinity-root contribution.
Equations (4)–(6) are the corrected four-sign product/norm identities.
The old `E_BC`-only test is not a four-sign test and also is not the
interval product `F_S`; even the four-sign `T_4` includes extra signed roots
outside `S` (and the systematic triple `(a,b,c)=(M-1,M-2,0)` with
`A+B=C` drops the generic degree from `4M^3` to `4M^3-1`).

### 1.4 Compressed streaming evaluator

Let `D=2M^2-1`, and for target `\alpha` let `u^\pm_a` be the two roots in
`\mathbb F_p` of the quadratic `S_3(X_a,\alpha,U)=0` in `U` (the Kummer
preimages `x(A_a ± Q)`; if `F_0(X_a,\alpha)=0`, i.e. `\alpha=X_a`, then
`T_4(\alpha)=0` directly). From (6), using the leading coefficient
`F_0(X_a,\alpha)` of `S_3(X_a,\alpha,U)`,
\[
F_{BC,4}(\alpha,X_a)
=F_0(X_a,\alpha)^{D+1}P_{BC}(u^+_a)P_{BC}(u^-_a),
\qquad D+1=2M^2.
\]
Hence
\[
T_4(\alpha)=
\prod_a F_0(X_a,\alpha)^{2M^2}\,P_{BC}(u^+_a)P_{BC}(u^-_a),
\tag{7}
\]
and, because `h_C` is monic,
\[
P_{BC}(u)=\operatorname{Res}_Z\bigl(h_C(Z),E_B(u,Z)\bigr),
\qquad
E_B(u,Z)=\prod_b S_3(Y_b,u,Z).
\tag{8}
\]
Evaluator (7)–(8) stores only `O~(M)` data: `h_C` (degree `M`), the `M`
values `X_a`, and the short progressions; it never constructs the `M^2`
pair table, `P_BC`, `E^\pm_{BC}`, or `F_{BC,4}`. Per target it performs:

- `2M` quadratic root extractions mod `p` (`O(log^2 p)` each, polylog in `n`);
- `2M` scalar values `P_BC(u)`, each building `E_B(u,Z)` (degree `2M`
  from `M` quadratics) and one resultant with `h_C` (degrees `M` and `2M`).

With fast polynomial multiplication/resultants each `P_BC(u)` costs
`O~(M)`, so total target time is **`O~(M^2)`** and streaming space is
`O~(M)`. In schoolbook toy arithmetic the same program is `O(M^3)`
field ops (tiny at `M<=4`); the fast-model exponent is `2`, not `1`.

---

## 2. Exact toy checks (`interval_product_foursign_toy.py`)

Fixtures/cases: T101 `(p,n)=(101,107)`, `M=2,3`; T1009 `(p,n)=(1009,1013)`,
`M=4`. All checks exact mod `p`; `s0=1+M+M^2`; `L=M^3`.

### 2.1 Orbit signed x-values and root counts

| case | `L` | plus interval x-values | four-sign `|Z_4|` | `E_BC` double-sign | missed `four\double` |
|---|---:|---:|---:|---:|---:|
| T101 `M=2` | 8 | 8 | **14** | **11** | 3 |
| T101 `M=3` | 27 | 27 | **39** | **31** | 8 |
| T1009 `M=4` | 64 | 64 | **84** | **69** | 15 |

The counts are distinct orbit x-values; the rows follow
`|Z_4|=M^3+M^2+M` and `|double|=M^3+M+1` (finite empirical pattern, not a
general theorem). Along the full orbit `k=1..n-1`, the number of targets
whose x-value is in `Z_4\double` is 6 (`M=2`), 16 (`M=3`), 30 (`M=4`);
`E_BC` has nonzero resultant at every one of those targets.

### 2.2 Identity, controls, and full-orbit equality

For every case:

- `F_BC4 = C_nondeg * S4(Z,Y*,Y*,alpha) * E+ * E-` verified as an exact
  polynomial identity in `Z` at a generic target (interpolation degree 4
  per pair); `P_BC(u)=Res_Z(h_C,prod_b S3(Y_b,u,Z))` verified `3/3` sample
  evaluations (including `u=0`).
- `F_BC4(alpha,X_a)=F_0(X_a,alpha) Res_U(S3(X_a,alpha,U),P_BC)` verified
  `4/4`, `6/6`, `8/8` for two targets (`alpha=x(3G)` and generic nonzero).
- Exact polynomial degrees at generic `alpha`: `deg E_BC=8,18,32`;
  `deg E^+=deg E^-=6,16,30`; `deg S4deg=4`; `deg F_BC4=16,36,64` (`=4M^2`);
  `P_BC` affine degree `7,17,31` (`=2M^2-1`). Coefficients are generically
  dense (`F_BC4` nz `16/17`, `37/37`, `65/65`; isolated finite-field
  coefficient drops only); the symbolic bivariate `F_BC4(alpha,Z)` is
  generically `(4M^2+1)^2=Theta(M^4)`.

| case | `E_BC`/double root `alpha` | in four | in double | `T_4` direct/fast/compressed | `Res_Z(h_A,E_BC)` |
|---|---:|---|---|---:|---:|
| T101 `M=2` | 0 (`x(3G)`) | yes | **no** | 0 / 0 / 0 | **84 != 0** |
| T101 `M=2` | 70 (plus root) | yes | yes | 0 / 0 / 0 | 0 |
| T101 `M=2` | 55 (generic) | no | no | 72 / 72 / 72 | 69 |
| T101 `M=3` | 0 (`x(3G)`) | yes | **no** | 0 / 0 / 0 | **91 != 0** |
| T101 `M=3` | 32 (plus root) | yes | yes | 0 / 0 / 0 | 0 |
| T101 `M=3` | 89 (generic) | no | no | 59 / 59 / 59 | 28 |
| T1009 `M=4` | 162 (`x(3G)`) | yes | **no** | 0 / 0 / 0 | **798 != 0** |
| T1009 `M=4` | 362 (plus root) | yes | yes | 0 / 0 / 0 | 0 |
| T1009 `M=4` | 621 (generic) | no | no | 898 / 898 / 898 | 492 |

`T4_direct` is the brute product over `M^3` `S_4` values; `T4_fast` is
(4)+(6); `T4_compressed` is (7)+(8) using Tonelli-Shanks quadratic roots
and no stored `P_BC`. On the **full orbit** `k=1..n-1` (106/106/1012
targets):
- `T4_fast==0` iff `x(kG) in Z_4`: **0 mismatches** (28/78/168 zero orbit
  entries, matching `2|Z_4|` since `n` is odd and `x(kG)=x((n-k)G)`);
- `E_BC` zero test iff `x(kG) in double-set`: **0 mismatches**;
- `T4_compressed == T4_fast` at every target: **0 mismatches**
  (`2M=4,6,8` `P_BC` evaluations per target).

The counterexample target `alpha=x(3G)` is in the four-sign set but not the
double-sign set; `T_4` is zero while `Res_Z(h_A,E_BC)` is nonzero (84, 91,
798), independently confirming the old `E_BC` is not a four-sign zero test.
The nonzero generic controls and both root classes have no false
positives/negatives in these rows.

---

## 3. Cost / representation accounting

Let `L=M^3`, `O~` suppress polylog factors.

| Object / method | Representation / degrees | Setup + space | Target time | Verdict |
|---|---|---:|---:|---|
| Direct `S_4` product `T_4` | `M^3` `S_4` evaluations | `O(M)` (stream) | `O(L)=O(M^3)` | baseline |
| Materialised old `E_BC` (two-sign) | pair table `M^2`, `deg E_BC=2M^2` | `Theta(M^2)` | `O~(M^2)` | two-sign only; misses mixed |
| Materialised four-sign `F_BC4` / `E+E-` | two pair branches `2M^2-1`, `F_BC4` deg `4M^2` in `Z`; symbolic bidegree `Theta(M^4)` | `Theta(M^2)` coefficients | `O~(M^2)` | **excluded `Theta(M^2)=Theta(L^{2/3})` materialised object** |
| Compressed streaming (7)-(8) | `h_C` deg `M`, `P_BC` never stored; `2M` degree-`(M,2M)` resultants | `O~(M)` setup + `O~(M)` space | **`O~(M^2)=O~(L^{2/3})`** | avoids `M^2` storage, **restores `M^2` time barrier** |
| Two-level BDFLS (baseline) | `h_I,D_J,E_J`, degrees `O(sqrt L)` | `O~(sqrt L)=O~(M^{3/2})` | `O~(sqrt L)=O~(M^{3/2})` | better than compressed four-sign for large `M` |
| Required Direction 1 target | compact `O~(M)` evaluator | `O~(M)` | `O~(M)` | not achieved |

So the answer to “does a compressed evaluator avoid the `Theta(M^2)`
materialisation barrier?” is: **it avoids `Theta(M^2)` memory/setup and
polynomial storage, but not the `Theta(M^2)` time/degree barrier**. It
merely restores the same `M^2=L^{2/3}` exponent in target work (and is
worse than two-level `L^{1/2}`). No `M^{3/2}`-time four-sign evaluator or
`O~(M)` circuit was found. The same counting obstruction as the audit
applies inside the materialised nested-resultant model with `c=4` sign
classes: covering `L` interval values needs `max(|I|,|J||K|) >= sqrt(L/4)`;
the balanced grid has `|J||K|=M^2`, and optimising drives to `sqrt L`, not
`M`.

---

## 4. Correct product-tree recursion / two-branch translation norm

For a nonzero-index set `I`, translation `T=[t]G`, `\alpha=x(Q)`:

\[
\prod_{i\in I}(\alpha-x(iG+T))(\alpha-x(iG-T))
=F_{I+T}(\alpha)F_{T-I}(\alpha)
=\frac{\operatorname{Res}_Z\bigl(h_I(Z),q(\alpha,Z;x(T))\bigr)}
       {\operatorname{Res}_Z\bigl(h_I(Z),F_0(Z,x(T))\bigr)},
\tag{9}
\]
where `q(\alpha,Z;x(T))=S_3(\alpha,Z,x(T))` and
`F_J(\alpha)=\prod_{j\in J}(\alpha-x(jG))`; `x(T-iG)=x(iG-T)` makes the
two branches mirror copies `I+T` and `T-I`. This is a norm over the
two-sheeted Kummer correspondence `x(Q-T) <-> x(Q+T)`; `F_I(x(Q-T))` alone
is not a rational function of `\alpha` of degree `|I|`. The old identity in
the non-materialised note is false: on T1009, `K=2`, `k=7`, interval
`[1,5)`, the direct product is `353` while
`F_[1,3)(alpha)F_[1,3)(x(Q-2G))=209 (mod 1009)`. Equation (9) checks exactly
on T101 (`I={1,2,3}, T=5, alpha=x(37G)`: LHS=RHS=`70`) and T1009
(`456=456`).

Consequences:
- **Symmetric odd interval, not a halving recurrence.** With `I={1,2}`,
  `T=3`, (9) gives `N=F_[1,2]*F_[4,5]` (verified `N=746` on T1009), and
  multiplying by the center factor `(\alpha-x(3G))` gives
  `F_[1,5]` (verified `689`). More generally `I={1,...,K}`, `T=K+1`
  evaluates the symmetric interval `[1,2K+1]` from `h_I` of degree `K` plus
  one factor. This halves the *leaf count* by at most a factor 2 (each norm
  supplies mirror pairs via addition), but still needs `K` root factors to
  build `h_I` and one `O~(K)` resultant: target/scalar cost is `O~(K)=O~(L)`,
  not a halving recursion `T(2K)=2T(K)` and not sublinear in `L`.
- **What is improved / not improved.** Reusing precomputed `h_I` only
  changes setup vs query; per query the resultant costs `O~(|I|)`.
  Batching `J` translations via `E_J(\alpha,Z)=\prod_{j\in J}q` and one
  resultant gives BDFLS `O~(sqrt L)` for interval length `L`; iterating a
  further norm layer creates the `M^2` intermediate of the four-sign
  component analysis. No improved recursion beyond BDFLS was found.
- The trivial product-tree identity `F_{I\sqcup J}=F_I F_J` has `L` leaves
  and `O~(L)` cost; a binary product tree partitions factors, it does not
  reduce their number.

---

## 5. Proved vs empirical vs open; obstruction and falsification

**Proved / exact.**
- `S_3` homogeneous binary-quadratic factorization/symmetry, `S_4` fixed-degree
  resultant symmetry and signed zero-set relation; leading coefficient
  `S_3(X,Y,Z)^2` and degree drop at triple relations.
- Four-sign identities (4), (5), (6): exact polynomial equalities, including
  the systematic degenerate pair `(b,c)=(M-1,0)` (`B_{M-1}=C_0`,
  `deg P_BC=2M^2-1`, `F_0(Z,\alpha)` supplies the missing infinity root);
  compressed identities (7)-(8) and their leading-coefficient exponent
  `D+1=2M^2`.
- Degrees `deg P_BC=2M^2-1`, `deg E^\pm=2(M^2-1)`, generic `deg F_BC4=4M^2`
  (under nonvanishing leading coefficients), and cost counts
  `O~(M)` setup/space, `2M` resultants of sizes `M,2M` -> `O~(M^2)` target
  time.
- Two-branch translation norm (9) and the fact that `F_I(x(Q-T))` is not a
  single rational branch; counterexample to the old one-branch recursion;
  symmetric odd-interval consequence.
- Conditional counting obstruction inside the materialised nested-resultant
  model (`max(|I|,|J||K|)>=sqrt(L/4)` with four sign classes), and the
  two-level `O~(sqrt L)` BDFLS baseline.

**Empirical / finite-toy.**
- All exact counts in Sections 2.1–2.2 (`14/39/84` vs `11/31/69`, missed
  `3/8/15`, orbit mismatch counts `6/16/30`), identity/resultant value
  checks, control values (`84/91/798`, generic nonzeros), degree/density
  measurements (`16/36/64`, etc.), full-orbit zero-set equality and
  compressed-vs-fast equality on `p<=1009`, `M<=4`.
- Pattern `|Z_4|=M^3+M^2+M`, `|double|=M^3+M+1`, and observed degree
  `4M^3-1` (from audit) are finite observations/generic expectations, not
  proved for all fixtures; isolated mod-`p` coefficient drops occur.

**Open / model-specific.**
- No unconditional lower bound against arbitrary non-resultant arithmetic
  circuits; whether a sub-`M^2` (even `O~(M)`) circuit evaluates `T_4` from
  the progressions is open. The `M^2` time barrier is proved only in the
  dense-polynomial/resultant/streaming evaluation model (and the audit's
  counting model), not against all possible circuit identities.
- Special CM/endomorphism families, extension-field theta/noncoset methods
  and unrelated rational `M`-isogenies are outside this ordinary prime-field
  analysis; prime order excludes only kernels containing `G`/block
  differences, not existence of unrelated rational `M`-isogenies.
- No cryptographic-scale constants or `O(n^{1/3})` ECDLP algorithm claim;
  the concrete best-known structured interval-product baseline remains
  two-level BDFLS `O~(n^{1/2})`.

**Refutation criteria (what would overturn the negative/model verdict).**
1. An explicit arithmetic circuit/straight-line program with total work and
   space `O~(M)` (setup `O~(M)`, no hidden `M^2` table/polynomial) evaluating
   `T_4(\alpha)` or `F_BC4(\alpha,Z)`/`Res_Z(h_A,F_BC4)` from the
   degree-`M` progressions, matching direct products on independent curves
   and showing measured slopes near `1` (not `2`) in `M`.
2. A compact representation/factorization of `P_BC` (degree `2M^2-1`) or
   `F_BC4` (degree `4M^2`) with `M^{o(1)}` parameters and `O~(M)` evaluation,
   or an `o(M^2)`-work method to obtain `P_BC(u^\pm_a)` at the `2M` target
   points without an `M^2`-sized intermediate/displacement rank.
3. A rational single-branch identity for `F_I(x(Q-T))` of degree `|I|`
   avoiding the two-branch denominator, or a product-tree/recursion beating
   `O~(sqrt L)` within the BDFLS/nested-resultant model.
4. Conversely, a proof of an `Omega(M^{2-o(1)})` algebraic/resultant-model
   lower bound for the generic four-sign progression norm, or a conditional
   reduction showing this structured norm solves 3SUM/6SUM-like problems at
   `O~(M)`, would strengthen the obstruction beyond the present finite/model
   statement.

Without such a mechanism, the corrected four-sign object remains a
`Theta(M^2)=Theta(L^{2/3})`-degree/time norm (with an optional `O~(M)`-space
streaming evaluator), nested materialisation optimises only back to the
two-level `L^{1/2}` BDFLS evaluator, and no cube-root interval-product
algorithm is established.

## Audit note (`INTERVAL_PRODUCT_FOURSIGN_AUDIT.md`)

Sound core result; all algebra/counts/controls/counterexample/compressed-vs-fast
reproduce; rerun~0.52s internal/0.67s wall byte-identical except runtime.
Verified S3 symmetry/S4 degree lead S3^2/triple degree drop3/identities4-6 incl
C_nondeg/degenerate pair/double root Z=alpha/deg P_BC=2M^2-1=7,17,31;
compressed evaluator no M^2 table O~(M) space/2M resultants O~(M^2) target no
O~(M); materialized F_BC4 degree16/36/64; counts14/39/84 vs11/31/69 missed
3/8/15 mismatch6/16/30 zero28/78/168; ResEBC at x(3G)=84/91/798 while T4=0;
zero-set mismatches0/106/106/1012; compressed0; eq9 41 extra cases; counterexample
353!=209; symmetric interval746/689. Minor corrections:
1. P_BC samples include u=0 only T101; T1009 samples nonzero162/793/693.
2. Eq(9) needs T notin +-I and x(T)!=x(iG) nondegeneracy.
3. Theta~(M^2)/proved barrier is evaluator/model-conditional upper bound; no
   unconditional circuit LB.
4. Degenerate-factor "from infinity root" wording imprecise though factor/
   double-root algebra correct.
