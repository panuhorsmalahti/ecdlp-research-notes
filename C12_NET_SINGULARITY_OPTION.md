# C12 direction 04 — Detect a common line intersection by a singularity in a net

**Deliverables (only these three workspace files were written; no existing file modified).**
- `C12_NET_SINGULARITY_OPTION.md` — this report.
- `c12_net_singularity_toy.py` — deterministic Python 3.13 stdlib-only exact toy.
- `c12_net_singularity_output.txt` — saved output; measured runtime **24.736 s** (well below 120 s; timings vary slightly with runs).

**Scope and disclaimer.** This is an exact small-field/rational toy plus formal
asymptotic cost accounting. There is **no** `O(n^{1/3})`, index-calculus,
practical ECDLP, or exponent-improvement claim. The exact toy verifies local
discriminant geometry, control behaviour and intermediate sizes; the only
large-parameter statements are the explicit cost formulas in §4.

---

## Verdict at a glance

| Question | Exact finding |
| --- | --- |
| Net singular-member mechanism | Let `C_t = uF + vG + wH` and `J(q)` be the `3×3` matrix with columns `∇F(q),∇G(q),∇H(q)`. A nonzero `t=(u:v:w)` with `J(q)t=0` exists iff `det J(q)=0`; then Euler's identity gives `C_t(q)=0` and `q` is a singular point of member `C_t`. On the curve `S={det J(q)=0}` the kernel map `q -> t` lands on the parameter discriminant curve `D`. |
| Planted cross-colour triple | One line from each colour concurrent at a base point `p` (`F=G=H=0`) gives a unique projective `t0` in `ker[J(p)]` and member `C_{t0}` with an ordinary node at `p` (nondegenerate Hessian). Exact elimination/lifting at `(p,t0)` gives a discriminant germ of **ordinary node type `A1`**: multiplicity `2`, nondegenerate tangent cone, `μ=τ=δ=1`, two smooth branches over the algebraic closure. Verified over `Q` (`φ = (1/4)ab + …`, tangent discriminant `1/16`) and over `F_307`, `F_211` (infinity point), `F_10007` (`b=4,6`). |
| Ordinary moving node | A singular member with one ordinary node at a non-base point `q` (`F,G,H` all nonzero) maps to a **smooth** point of `D`: germ multiplicity `1`, nonzero gradient, `μ=τ=δ=0`. Verified over `F_307` and `F_10007` (`b=4,6`). |
| Reducible coordinate members `[F],[G],[H]` | Generic clean arrangement: `C(m,2)` nodes of the colour-`m` product each yield a smooth branch of `D` through the coordinate vertex with tangent `vG(q)+wH(q)=0`; distinct slopes make `[F]` an **ordinary `C(m,2)`-fold point** of `D`, with `r=C(m,2)` branches, `μ=τ=(r-1)^2`, `δ=C(r,2)`. Toy: `m=6` → 15-fold (`μ=196, δ=105`); `m=15` → 105-fold (`μ=10816, δ=5460`). |
| Monochrome triple | Three concurrent lines of one colour (say `F`) do not create a base point of the net; they alter only the coordinate vertex `[F]`: the 3 collapsed node branches are replaced by **two `A2` cusps** tangent to `vG(p*)+wH(p*)=0`, plus the other `C(m,2)-3` smooth node branches. Multiplicity rises from `C(m,2)` to `C(m,2)+1`. Exact canonical `Q` model gives `(a²-144 s³)(a²+1600/27 s³)` (two cusps, tangent cone `a⁴`, `μ=τ=15, δ=8`). For `m=6`: 12 smooth + 2 cusp branches, mult `16`, 14 analytic branches, `δ=122`, `μ=231`. For `m=15`: 102 smooth + 2 cusp branches, mult `106`. |
| Does local type distinguish? | **At a supplied `(q,t)` candidate**, yes between planted base node, ordinary moving node, reducible vertex and monochrome vertex change. **But the local discriminant singularity type alone does not identify a planted cross triple**: a generic net also has members with **two ordinary nodes**, and their parameter `t_two` is an **ordinary `A1` node of `D`** (product of two smooth branch germs), locally analytically identical to the planted base-point node. Verified exactly on a clean generic `F_307` fixture with zero cross triples (`m=6`): two non-base nodes map to `t_two=(1,279,220)` and the product tangent cone is nondegenerate (`disc=171`). Clean planted/monochrome fixtures also contain such two-node parameters in the toy. |
| Stopping rule | **Triggered on both counts.** (i) Local discriminant type is indistinguishable between planted base-point node and generic two-node false positive unless one additionally solves for/checks base points. (ii) Locating exceptional singularities of `D` without a supplied candidate requires the full discriminant of degree `δ=3(m-1)^2=(3/4)N²-O(N)=Theta(N²)`, whose homogeneous polynomial has `C(δ+2,2)~(9/32)N⁴=Theta(N⁴)` coefficients; the alternative incidence curve `S` has dense expansion `~(9/8)N²=Theta(N²)` coefficients and implicitizes to the same `Theta(N⁴)` output. `D` and its Macaulay matrices were **not formed globally**. |
| Ceiling | Direction ceiling is a **restricted-family filter only**. Even if the local germ check at supplied `(q,t)` is near-linear, candidate location or exclusion of two-node false positives is `Theta(N²)` or worse; **ceiling not reached**. |

---

## 1. Geometry and exact local discriminant types

### 1.1 Singular members and the parameter discriminant

Let `F,G,H` be squarefree products of `m=C(b,2)=M` linear forms each in the
projective plane with coordinates `q=[X:Y:Z]`. A member of the net is
`C_t=uF+vG+wH`, `t=[u:v:w]`. In characteristic not dividing `m` (all toy
fields have `p>m` or char 0), Euler's identity gives
`m C_t(q) = q·∇C_t(q)`. Hence a nonzero `t` satisfies
`C_t(q)=0` and `∇C_t(q)=0` iff `J(q)t=0`, where
`J(q)=[∇F(q), ∇G(q), ∇H(q)]` is `3×3`. Consequently:

- the incidence curve `S = {q in P² : det J(q)=0}` has degree `3(m-1)`;
- the kernel vector `t(q)` (proportional to a row cross product) defines a
  rational map `S -> D ⊂ P²_t`;
- the parameter discriminant `D` is the image curve. Restricting to a generic
  parameter line (a pencil of degree-`m` curves) gives `3(m-1)²` singular
  members (classical `3(d-1)²` for degree `d`), so
  `deg D = 3(m-1)²`. Equivalently the ternary resultant of the three
  degree-`(m-1)` partials is homogeneous of degree `3(m-1)²` in the
  coefficients of `C_t`.

A **cross-colour triple point** `p` (one line of each of `F,G,H` through `p`) is
exactly a common zero `F(p)=G(p)=H(p)=0`, i.e. a base point of the net. Every
member passes through `p`. At `p` the gradients `∇F(p),∇G(p),∇H(p)` lie in the
2-dimensional cotangent space and span it generically, so `ker J(p)` is
1-dimensional spanned by a unique `t0=(u0:v0:w0)`. At `t0`, the linear part of
`C_{t0}` at `p` vanishes, while its quadratic part is generically
nondegenerate: `C_{t0}` has an ordinary node at `p`.

### 1.2 Local discriminant jets by exact formal lifting

For an ordinary node `q0` of `C_{t0}` we use local coordinates `(ξ,η)` around
`q0` (homogeneous chart at any nonzero coordinate of `q0`, so affine and
infinity points are treated uniformly) and local parameter coordinates
`(a,b)` around `t0` in `P²_t`. Solving `∂C_t/∂ξ = ∂C_t/∂η = 0` by the formal
implicit function theorem (Hessian at `q0` invertible) produces exact truncated
power series `ξ(a,b),η(a,b)`. Substituting into `C_t` gives the exact
discriminant germ `φ(a,b) = C_t(ξ(a,b),η(a,b)) mod (a,b)^{D+1}`. Gradients of
`φ` vanish to the stated order as a residual check (`residual_zero=True` in
every run). Because `C_t` is singular near `q0` iff `φ(a,b)=0`, the zero locus
of `φ` is the local discriminant germ at `t0`.

Exact results (`D=8` over `F_307` and `F_10007`; `D=4` over `Q`):

| Location / candidate | Exact leading jet and discriminant type |
| --- | --- |
| Rational `Q`, `m=3`, planted cross at origin, `t0=(-1,-1,1)` | `φ = (1/4)ab - (1/32)b³ + …`; isotropic quadratic form with `disc=1/16 ≠ 0`. **Ordinary node `A1` (split)**: mult `2`, `μ=τ=δ=1`, 2 branches. Hessian of `C_{t0}` at origin det `-16`; residual zero through deg 4. |
| `F_307`, `m=6`, planted cross at `q=(3,7,1)`, `t0=(1,276,238)` | `φ = 199 a²+147 ab+62 b²+…` (local param chart fixed coord 0, vars 1,2); `disc=194`, Legendre `-1`, nonzero. **Ordinary node `A1`**: mult 2, `μ=τ=δ=1`, 2 branches over `F̄_307` (conjugate over `F_307`). |
| `F_211`, `m=6`, planted cross at infinity `q=[1:2:0]` | Chart `Z=0` breaks the naive affine `Z`-chart; homogeneous chart `k=0` (`X=1`, local coords `Y-2,Z`) gives `t0=(1,166,2)`, mult 2, `disc=143 ≠0`, residual zero. **Same `A1` node**. |
| `F_10007`, elliptic `b=4` (`m=6`) planted cross | `q=(1,7600,1014)`, `t0=(1,9820,472)`; `shared_base=True`, `pair_sum_O=True`, `kernel_ok=True`; quad `(7687,3680,7065)`, `disc=265` (Legendre `-1`) ≠ 0. **`A1` node**. |
| `F_10007`, elliptic `b=6` (`m=15`) planted cross | `q=(1,3625,6453)`, `t0=(1,9783,2790)`; quad `(9126,8631,1857)`, `disc=1543` (Legendre `-1`) ≠ 0. **`A1` node**. |
| `F_10007`, zero-target planted fixtures (`b=4,6`) | Same geometry: `shared_base=True`, node mult 2, nonzero quadratic discriminant; recovery later discards `C=0` (`A=C=0`). |
| `F_307`, `m=6`, ordinary moving node (nonbase, `q=(60,0,1)`, `t=(1,105,267)`) | `F(q),G(q),H(q)` all nonzero, Hessian det `129`; germ mult **1** (`smooth_germ`), gradient `(84,279)` nonzero, `μ=τ=δ=0`, one branch. **`D` smooth at an ordinary moving node**. |
| `F_10007`, `b=4` (`m=6`) ordinary moving node, `q=(9187,1,1)`, `t=(1,8867,7178)` | All `F,G,H` nonzero; Hessian det `47`; germ mult **1**, nonzero gradient `(349,8422)`, residual zero. **Smooth `D`**. |
| `F_10007`, `b=6` (`m=15`) ordinary moving node, `q=(9786,0,1)`, `t=(1,1002,9250)` | All `F,G,H` nonzero; Hessian det `9385`; germ mult **1**, nonzero gradient `(5918,8452)`, residual zero. **Smooth `D`**. |
| `F_307`, `m=6`, generic clean two-node member `t_two=(1,279,220)` | Two non-base nodes `q1=(147,73,1)`, `q2=(215,150,1)` map to the same `t_two`. Each branch germ is smooth (`mult=1`, gradients `(90,32)` and `(159,243)`). Product tangent cone `(188,249,101)` has `disc=171 ≠ 0`: **ordinary node `A1`**, `μ=τ=δ=1`, 2 branches. **Locally identical to the planted base-point node!** |

**Why planted base-point node has mult 2.** At a base point all members pass
through `p`, so `C_t(p)≡0` identically in `t`; the first-order term in the
critical value `C_t(q(t))` vanishes. The leading discriminant term is
`-\tfrac12 g(t)^T H_0^{-1}g(t)` with `g(t)=∇C_t(p)` linear of rank 2 and `H_0`
the nondegenerate Hessian at the node, giving an ordinary double point.

### 1.3 Reducible coordinate members and monochrome triples

At `[F]` (`u=1`, local parameters `(v,w)`), consider `C_t=F+vG+wH`. A singular
point of `C_t` near a node `q` of `F` has analytic critical point
`q(v,w)=q+O(v,w)` because the Hessian of `F` at the node is invertible. Its
critical value is
`φ_q(v,w) = v G(q) + w H(q) + O((v,w)²)`.
Thus every node `q` of `F` produces a smooth branch of `D` through `[F]` with
tangent linear form `vG(q)+wH(q)`. If all `C(m,2)` tangent forms are pairwise
nonproportional, `[F]` is an **ordinary `C(m,2)`-fold point** of `D`:
multiplicity `r=C(m,2)`, `r` smooth branches, tangent cone homogeneous
squarefree degree `r`, `μ=τ=(r-1)²`, `δ=C(r,2)`, `(r-1)²=2δ-r+1`.

**Monochrome triple control.** Suppose three lines of `F` concur at `p*` (no
other line through `p*`; `G(p*),H(p*)≠0`). Near `p*`, the local equation of
`C_t` is `f_3(x,y) + a + s L_1(x,y) + …` where `f_3` is a squarefree product of
three linear forms, `a=vG(p*)+wH(p*)` is the normal parameter and `s` a line
parameter along `a=0`. Scaling `x=√s X, y=√s Y`, critical equations are
`∇f_3(X,Y)+∇L_1=0` (4 solutions paired `±`), and the critical value is
`h t³+…` with `s=t²`. Each `±` pair gives a cusp germ
`a² - h² s³ + …` (`A2`), tangent to `a=0`. Exact canonical `Q` calculation for
`F_0=xy(x+y)`, perturbation `a+s(-3x+5y)` gives quadratic `3W²+4W-64=0` with
roots `W=4` and `W=-16/3`, critical values squared `h_1²=144` and
`h_2²=-1600/27` (distinct, nonzero), hence
`(a²-144s³)(a²+1600/27 s³)` up to analytic unit: multiplicity 4, tangent cone
`a⁴`, branches 2, `μ=τ=15`, `δ=1+1+6=8` (cusp–cusp intersection 6).

For `m=6` clean monochrome fixture: 12 ordinary nodes + one triple point;
verified node tangents distinct and cusp tangent `(G(p*),H(p*))` distinct from
all node tangents. Local type at `[F]`: 12 smooth + 2 `A2` cusp branches,
multiplicity `16`, `δ = 2` (two cusps each `δ_i=1`) `+ C(12,2)` (smooth–smooth)
`+ 12·2·2` (smooth–cusp) `+ 6` (cusp–cusp) `= 122`,
`μ=2δ-r+1=231`, `r=14` analytic branches. Generic `[F]`: 15 smooth branches,
`μ=τ=196`, `δ=105`. For `m=15`: generic 105-fold (`μ=10816, δ=5460`);
monochrome 102 smooth + 2 cusps, tangent-cone degree `106`, multiplicity `106`.
Note the monochrome triple does **not** create a node of `D` away from the
coordinate vertices; it changes the local jet inside the already highly
singular vertex.

---

## 2. Exact toy results

### 2.1 Rational and `F_307` clean line-net fixtures

The script searches deterministic clean arrangements over `F_307` for `b=4`,
`m=C(4,2)=6` lines/colour (18 total): duplicate-free, max incidence ≤3, only
the specified 3-line pattern, and all coordinate-vertex branch tangents
distinct. It then scans **all** projective `F_307` points
(`p²+p+1=94557`) to enumerate rational pairs `(q,t)` with `J(q)t=0, t≠0`.

| Fixture | Clean tries / clean scanned | Intersection pattern | Projective scan: q points / distinct `t` / `(q,t)` pairs | Non-vertex `t` with ≥2 rational singular `q` |
| --- | ---: | --- | ---: | --- |
| `generic` | 61 / 2 (2nd clean fixture used) | only `(2,0,0):45`, `(1,1,0):108`; 0 triple points | 94557 / 327 / 370 | **1**: `t_two=(1,279,220)` with two nonbase nodes (A1 node of `D`) |
| `planted_cross` | 27 / 1 | `(2,0,0):45`, `(1,1,1):1`, `(1,1,0):105` | 94557 / 286 / 329 | 1: `(1,82,158)` two nodes (additional false-positive node in toy) |
| `monochrome` | 13 / 1 | `(3,0,0):1`, `(2,0,0):42`, `(1,1,0):108` | 94557 / 298 / 339 | 1: `(1,136,298)` two nodes |

Coordinate-vertex preimage counts in the scan: generic and planted cross
`[F],[G],[H]=15,15,15`; monochrome `[F]=13,15,15` (colour 0 has 12 nodes plus
the triple point, which also maps to `[F]`). Scan time ~3.8 s per fixture.

Local germs at `F_307` are listed in §1.2: planted cross and infinity base
points → `A1` node; ordinary moving node → smooth; two-node parameter → `A1`
node. Infinity control `b=4,m=6` over `F_211` places the planted triple at
`q=[1:2:0]` (`Z=0`), where the naive affine `Z`-chart fails; the homogeneous
chart `k=0` works and gives the same `A1` node. Duplicate-line control
(`F[1]:=F[0]`) is rejected before elimination (`duplicate_line`; repeated
factor makes the singular locus non-isolated and the net resultant
degenerate). Duplicate lines across colours are caught by the same canonical
check.

### 2.2 Ordinary prime-field elliptic-curve fixtures (`p=10007`, `r=10039`)

Charged parameter search: 44 point-count trials, ~0.98 s saved run; found
ordinary prime-order curve
`E: y²=x³+3x+6` over `F_10007`, `#E(F_10007)=r=10039` prime, trace `-31 ≠0`.
Fresh generator `G=(0,1973)`, hidden `w=1953`, `Q=wG=(2767,6330)`. Each of
`b=4,6` and four scenarios is a clean fixture with distinct nonzero listed
points and all `3m` pair sums distinct/nonzero. Dual lines are
`x_S U + y_S V + W=0` for pair sums `S=(x_S,y_S)`. The direct baseline is the
cubic meet-in-the-middle `M²` lookup detector (36 lookups at `b=4`, 225 at
`b=6`).

| `b` | Scenario | `m` | Clean tries | 3-line pattern | Baseline `M²` lookups | Hits | Recovery / verification |
| ---: | --- | ---: | ---: | --- | ---: | ---: | --- |
| 4 | `planted_cross` | 6 | 1 | one `(1,1,1)` | 36 | 1 | recovered `A=2664, C=415`, `x=1953`, `xG=Q`, matches secret, relation sum `O` |
| 4 | `generic` | 6 | 1 | none | 36 | 0 | no cross-colour hit |
| 4 | `monochrome` | 6 | 1 | one `(3,0,0)` | 36 | 0 | no cross-colour hit (monochrome rejected) |
| 4 | `zero_coeff` | 6 | 1 | one `(1,1,1)` | 36 | 1 | `A=C=0`, relation sum `O`; status `discarded_zero_target_coefficient` |
| 6 | `planted_cross` | 15 | 40 | one `(1,1,1)` | 225 | 1 | recovered `A=8010, C=366`, `x=1953`, verified, matches secret |
| 6 | `generic` | 15 | 13 | none | 225 | 0 | no cross-colour hit |
| 6 | `monochrome` | 15 | 9 | one `(3,0,0)` | 225 | 0 | no cross-colour hit |
| 6 | `zero_coeff` | 15 | 40 | one `(1,1,1)` | 225 | 1 | `A=C=0`, relation sum `O`; discarded zero target |

The `planted_cross` and `zero_coeff` fixtures use star triples adapted to the
pair-sum incidence (§6): the forced six points sum to `O`; for
`planted_cross` labels satisfy `A+Cw≡0 mod r` with `C≠0`, while for
`zero_coeff` both `A≡C≡0 mod r`, so the geometric relation holds independently
of `w` but yields no witness (`C=0` discarded). Monochrome fixtures plant one
colour-0 triple using three pairs sharing vertex 0; disjoint pairs would force
all perfect-matching triples, so the star avoids that degeneracy. No
inclusion-exclusion over colour subsets was needed here: incidence patterns
were grouped and validated directly, and local discriminant types were tested
at the resulting points.

Local discriminant tests on the actual elliptic dual-line nets are in §1.2:
both `b=4` and `b=6` planted cross and zero-target fixtures have `A1` node
germs at the planted base point; ordinary moving nodes have smooth germs.
Coordinate-vertex branch counts on the elliptic fixtures confirm:
`b=4` generic `[F]`: 15 nodes, distinct tangents, tangent-cone deg 15 (16
coeffs), `μ=196, δ=105`; monochrome `[F]`: 12 nodes + two-cusp change,
tangent-cone deg 16 (17 coeffs), mult 16. `b=6` generic `[F]`: 105 nodes,
distinct tangents, tangent-cone deg 105 (106 coeffs), `μ=10816, δ=5460`;
monochrome `[F]`: 102 nodes + two-cusp change, tangent-cone deg 106 (107
coeffs), mult 106. `all_vertices_ok` validated all three coordinate vertices
of every clean fixture (ordinary except the planted mono colour 0).

---

## 3. Degree, elimination, exceptional factors, memory and stop rule

Let `N=b²`, `m=M=C(b,2)=(N-b)/2~N/2`, total dual lines `L=3m~1.5N`.

### 3.1 Exact degree and elimination objects

- **Parameter discriminant `D`:** `deg D = δ = 3(m-1)² ~ (3/4)N² = Θ(N²)`.
  Its homogeneous coefficient polynomial has
  `C(δ+2,2) ~ (9/32)N⁴ = Θ(N⁴)` field elements; raw bits
  `~(9/32)nN⁴ = 2^{4n/3+o(1)}` bits at `n=log2 r`.
- **Macaulay ternary resultant at one parameter `t`:** the discriminant of
  `C_t` is the ternary resultant of the three degree-`d=m-1` partials.
  Macaulay `D_mac = sum(d_i-1)+1 = 3d-2 = 3m-5`;
  `rows=C(D_mac+2,2) ~ (9/8)N²`,
  `cols=3*C(D_mac-d+2,2) ~ (3/2)N²`,
  `entries=rows*cols ~ (27/16)N⁴ = Θ(N⁴)` field entries **per evaluation**.
  Recovering the full polynomial by interpolation needs `C(δ+2,2)~Θ(N⁴)`
  evaluations (each also carrying dense coefficient access to partials and
  elimination cost); direct polynomial elimination is at least as large.
- **Incidence/Jacobian curve `S={det J=0}`:** degree `3(m-1)~1.5N`; dense
  ternary/bivariate expansion
  `C(3(m-1)+2,2) ~ (9/8)N² = Θ(N²)` coefficients. The map `q -> t` is given
  by degree `2(m-1)` minors; implicitizing `S` to `D` still outputs
  `Θ(N⁴)` coefficients. Searching rational points of `S` in the toy by
  scanning all `p²+p+1` points is ground-truth verification, not an asymptotic
  algorithm (it is `O(p²)` field work independent of the `b`-scale).
- **Toy table (not globally formed):**

| `b` | `m` | `3m` | `N` | `deg D` | `D` coeffs | raw `D` bits (`p=10007`, 14-bit coeffs) | Macaulay rows | cols | entries/evaluation | `deg S` | dense `S` coeffs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 6 | 18 | 16 | 75 | 2926 | 40,964 | 105 | 135 | 14,175 | 15 | 136 |
| 6 | 15 | 45 | 36 | 588 | 173,755 | 2,432,570 | 861 | 1,134 | 976,374 | 42 | 946 |

  Full `D` coefficient vectors and Macaulay matrices were **not formed**.

### 3.2 Exceptional-factor removal and coefficient access

- Coordinate vertices `[F],[G],[H]` are genuine points **on** `D`, not line
  factors; no coordinate line `u=0` is a component of `D`. Each vertex carries
  local multiplicity `C(m,2)~m²/2~N²/8` in a generic clean arrangement; the
  three vertex subtotal multiplicities are `~3N²/8`, already half of
  `deg D~3N²/4`. Thus removing/ignoring coordinate vertices cannot reduce the
  quadratic degree order. The monochrome triple changes one vertex by only
  `+1` multiplicity / two `A2` cusps inside a degree-`C(m,2)~Θ(N²)` tangent
  cone; reading that change requires the full local branch product.
- Factored `F,G,H` evaluate at a point in `O(m)` field ops; dense partials or
  forms have `C(m+2,2)~N²/8` coefficients each, so dense derivative expansion
  of all colours is `Θ(N²)` coefficients. At a supplied point `q` our toy
  forms the full local degree-`m` Taylor polynomial (`C(m+2,2)` slots,
  sequential `O(m³)` coefficient ops; measured `m=15`: 136 slots, 135
  nonzero, 16.4 KB). A fixed-order jet truncated to degree `D+1` could be
  accessed from factored lines in `O(mD²)` (Hessian `O(m)`) — but only after a
  candidate `(q,t)` is supplied; it does not locate the candidate.
- **Memory / largest actually formed objects in the toy** (`deep_sizeof`
  estimates; not-formed objects listed separately):

| Object actually formed | coeffs | raw bits | Python bytes |
| --- | ---: | ---: | ---: |
| `F_307` generic projective scan dict (327 `t`, 370 pairs) | 370 | 9,990 | 150,512 |
| elliptic `b=6` local Taylor poly (`m=15`) | 135 | 1,669 | 16,448 |
| elliptic `b=6` monochrome `[F]` tangent cone (deg 106) | 107 | 1,498 | 3,908 |
| elliptic `b=6` generic `[F]` tangent cone (deg 105) | 106 | 1,484 | 3,872 |
| elliptic `b=6` germ `φ` `D=8` stored 9×9 (42 active mod `p`) | 42 | 588 | 2,540 |
| `F_307` monochrome `[F]` tangent cone (deg 16) | 17 | 153 | 668 |
| `F_307` generic `[F]` tangent cone (deg 15) | 16 | 144 | 632 |
| elliptic `b=4` generic `[F]` tangent cone (deg 15) | 16 | 224 | 632 |

- **Local lifting charge (measured):** `F_307 m=6` germ `D=8`: planted 2,209
  series multiplications, worst-case scalar-product bound `1,093,455`, 45
  active coefficients, 0.255 s; ordinary node 2,235 series muls, 0.251 s.
  `F_10007 m=15`: planted 10,332 series muls, worst bound `5,114,340`, 45
  active coeffs (of 81 stored), 0.675 s; ordinary node 10,335 series muls,
  0.618 s. Rational `Q m=3,D=4`: 0.079 s, exact fraction germ 1,920 bytes,
  residual zero. Local invariants `μ,τ,δ` at an `A1` node are `O(1)`.
- **Compare against baselines and C12-01:** direct cubic pair-sum baseline is
  `M²~N²/4=2^{2n/3-2}` group additions/lookups with `O(M)=O(N)` hash memory
  (`O(Nn)` bits), strictly cheaper than `D` elimination. C12-01's dense
  scheme has `F_all` degree `3m~1.5N`, expansion `~(9/8)N²=Theta(N²)` coeffs
  and graded saturation matrix entries `~15.19N⁴=Theta(N⁴)`. Here the
  incidence curve `S` has the same `(9/8)N²` dense coefficients, while the
  full parameter discriminant `D` has `~(9/32)N⁴` coefficients and the
  Macaulay matrix has `~(27/16)N⁴` entries per evaluation (same `Θ(N⁴)`
  asymptotic order, and interpolation multiplies it further). No small
  certificate or near-linear elimination was found.

### 3.3 Stopping rule verdict

**Stopped**, and not implemented densely. The rule triggers in both ways:

1. **Indistinguishable by local type alone.** At a supplied `(q,t)`, local jets
   separate planted cross base point (`A1` node), ordinary moving node
   (smooth), reducible vertices (ordinary `C(m,2)`-fold; monochrome cusps), and
   zero-target (same node as planted; only label recovery discards it).
   However, the same `A1` local discriminant singularity occurs at generic
   two-node member parameters, exactly verified over `F_307` (`t_two` with two
   non-base nodes). Checking whether the singular member is singular at a base
   point / has one node rather than two requires locating/verifying singular
   points, i.e. solving the original incidence problem or inspecting the
   global singular-member correspondence.
2. **Full degree-`Θ(N²)` discriminant needed globally.** Finding exceptional
   singularities of `D` without a supplied base point needs the full
   discriminant/elimination or incidence route: `deg D=3(m-1)²=Θ(N²)`,
   `D` coefficients `Θ(N⁴)`, Macaulay per evaluation `Θ(N⁴)` entries, dense
   `S` coefficients `Θ(N²)`. Local checks at supplied points are small but do
   not supply candidates or exclude false positives.

---

## 4. Full cost accounting and ceiling (formal asymptotics, one target)

Parameters: `n=log2 r`, `b=ceil(r^{1/6})~2^{n/6}`, `N=b²~2^{n/3}`,
`M=m=C(b,2)~N/2`, total dual lines `L=3m~1.5N`. No preprocessing, free
logarithm labels, auxiliary powers or distinguished-point tables are assumed.
Toy timings are measurements in `c12_net_singularity_output.txt`; large-`n`
entries are formal leading counts only.

| Stage | Operations / count | Bits / memory charge |
| --- | --- | --- |
| Parameter selection/validation | Toy: 44 point-count trials, 0.981 s charged; in ECDLP curve parameters public, validation only | `O(n)` bits for curve, `G`, `Q` |
| Labels + 3 lists of `b` points | `3b` listed points; each `aG+cQ`: `6b` scalar mults `~O(bn)=N^{1/2+o(1)}` group ops | labels `6bn` bits; point coords `6bn` bits |
| Pair formation + dual lines | `3M=L~1.5N` group additions; `L` line dualizations `O(L)` field ops | line coords `3nL~4.5nN` bits; labels `6bn` bits |
| Direct baseline (cubic MITM) | build hash of `M` pair sums + `M²~N²/4=2^{2n/3-2}` group adds/lookups: toy 36 (`b=4`), 225 (`b=6`) lookups | hash `M` points `O(Nn)` bits; streaming avoids `O(N²)` storage |
| Incidence scan/curve `S=det J=0` | Degree `3(m-1)~1.5N`; dense expansion `C(3(m-1)+2,2)~(9/8)N²=Θ(N²)` coeffs. Toy full projective scan `p²+p+1=94,557` points ~3.8 s/fixture (verification, not asymptotic detector) | dense `S` raw `~(9/8)nN²=2^{2n/3+o(1)}` bits; grouping all rational pairs `Θ(N²)` in worst-case toy-style scan |
| Full parameter discriminant `D` | `deg 3(m-1)²~(3/4)N²`; interpolation/elimination needs `C(δ+2,2)~(9/32)N⁴` evaluations or equivalent; Macaulay per evaluation rows `~(9/8)N²`, cols `~(3/2)N²`, entries `~(27/16)N⁴=Θ(N⁴)`; elimination cost at least matrix scale `Ω(N⁴)` storage, standard Gaussian/minor work `N^6` per evaluation or worse | `D` coefficients raw `~(9/32)nN⁴=2^{4n/3+o(1)}` bits; toy `m=6`: 2926 coeffs/14,175 Macaulay entries; `m=15`: 173,755 coeffs/976,374 entries |
| Exceptional coordinate vertices | `C(m,2)~N²/8` branches per vertex, tangent-cone degree `~N²/8`; resolving monochrome `+1` needs all branches | tangent cone `Θ(N²)` coefficients; vertex subtotal multiplicities `~3N²/8` vs `deg D~3N²/4` |
| Local germ at supplied `(q,t)` | Toy full local Taylor polynomial `C(m+2,2)` slots (sequential `O(m³)`; m=15 0.675 s); fixed-order jet could be `O(mD²)` / Hessian `O(m)` | toy germ 45 active coeffs, 81 slots, ~2.5 KB; node invariants `O(1)` |
| Recovery/verification | sum 6 labels `O(1)` n-bit ops; `x=-A/C mod r` `O(log r)` field ops; `xG=Q` and sum-`O` check `O(log r)` group ops | label bits `≤n`; measured <0.001 s in baseline-scale toy |
| Retries/hit probability | `μ=C(b,2)^3(1-1/r)/r -> 1/8` at `b=ceil(r^{1/6})`; Poisson one-shot `~1-exp(-1/8)=0.1175`; pairwise lower bound `μ/(1+μ)->1/9`; deletions/zero-target only reduce accepted density | Restart with fresh labels/target; no free tables |

**Leading `log2` values** (from saved output; `b~2^{n/6}`, `N=b²~2^{n/3}`):

| `n` bits | `log2 N` | `log2(baseline M²)` | `log2 deg D` | `log2(D coeffs)` | `log2(Macaulay entries)` | `log2(incidence coeffs)` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 21.33 | 40.67 | 42.25 | 83.50 | 86.09 | 42.84 |
| 128 | 42.67 | 83.33 | 84.92 | 168.84 | 171.42 | 85.50 |
| 256 | 85.33 | 168.67 | 170.25 | 339.50 | 342.09 | 170.84 |

For `n=256`, the `D` coefficient vector alone has `~2^{339.50}` field elements
(`~2^{595.50}` raw bits), while the one-target budget is
`N^{1+o(1)}=2^{85.33+o(1)}` field ops. Both the direct baseline and every
discriminant/elimination route here are `Θ(N²)` or worse in the exponent.

**Ceiling / restricted-family verdict.** Direction 04's ceiling is a
restricted-family filter only. Even if a local jet check at a supplied `(q,t)`
were near-linear, neither locating the candidate nor excluding generic
two-node false positives is near-linear; the expected detector cost is
`Θ(N²)` (baseline) or worse (`Θ(N²)` degree / `Θ(N⁴)` coefficients for the
full `D`). **Ceiling not reached.** No `O(n^{1/3})`, practical ECDLP, or
exponent claim is made.

---

## 5. Exact toy vs asymptotic claim — separation

- **Exact toy (verified):** `Q` rational `m=3` germ and monochrome canonical
  cusps; `F_307` clean projective scans and exact `m=6` germs, two-node false
  positive, ordinary vertex, monochrome vertex, infinity/broken-chart `F_211`
  control and duplicate control; `F_10007` ordinary prime-order elliptic-curve
  fixtures for `b=4,6` (`m=6,15`) across planted cross, generic, monochrome
  and zero-target-coefficient scenarios (incidence, baseline, recovery,
  verification, discard), exact `A1`/smooth local germs, vertex branch and
  tangent-cone counts; exact operation/size/memory measurements and runtime
  24.736 s.
- **Asymptotic (formal cost formulas only):** `b=r^{1/6}`, `N=b²`, `M~N/2`,
  `deg D~3N²/4`, `D` coeffs `~9N⁴/32`, Macaulay entries per evaluation
  `~27N⁴/16`, incidence dense coeffs `~9N²/8`, dense member forms `~N²/8`
  coeffs, baseline `M²~N²/4`, hit probability `μ->1/8`. No empirical
  large-`b` scaling or practical ECDLP run was performed or claimed.

## 6. File list

Created (no existing workspace file modified):
- `C12_NET_SINGULARITY_OPTION.md` (this report)
- `c12_net_singularity_toy.py` (deterministic stdlib-only toy)
- `c12_net_singularity_output.txt` (saved output; total runtime 24.736 s)
