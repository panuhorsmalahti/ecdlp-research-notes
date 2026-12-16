# Nonabelian Galois covers (S3/A4/dihedral) of E: exact feasibility study

Code: `nonabelian_covers_toy.py` · output: `nonabelian_covers_output.txt`
(deterministic, total runtime ~0.8 s; Unicode-free ASCII output)

## Verdict up front

- An explicit **S3 (= dihedral D3) Galois cover** `π:C→E` of a prime-order
  elliptic curve over `F_p` (`p≡1 mod 3`) is constructed and executed:
  `C: z³=(w−c)/(w+c)`, `w²=x−x1`, `y²=x³+ax+b`.  It is the Galois closure of
  the non-Galois cubic quotient `X=C/C2`:
  `a³−3a = 2(x−x1+c²)/(x−x1−c²)`, whose discriminant square class is `x−x1`.
- Riemann–Hurwitz gives **genus 8**, Prym dimension 7, with branch points
  `P1,−P1` (transposition inertia) and two points `Q1,Q2` above `x=x1+c²`
  (3-cycle inertia).  `H⁰(C,Ω) ≅ 1 ⊕ ε ⊕ ρ^{⊕3}` as an S3-representation;
  `J(C) ~ E × E' × A_ρ`, `A_ρ ~ B²` for a 3-dimensional abelian variety `B`,
  so `Prym = E' × B²` (dimension `1+6=7`).
- Exact point counts over `F_p,F_{p²},F_{p³}` and the zeta quotient
  `P_C = P_E P_E' P_B²` give exact orders on two fixtures:
  `#J(C)=1,125,670,809,600`, `#Prym=27,455,385,600` (T31) and
  `#J=3,905,332,625,025`, `#Prym=125,978,471,775` (T37), with
  **`gcd(n,#Prym)=1`** in both; hence no nonzero homomorphism
  `E(F_p)→Prym(F_p)` (indeed `E(F_p)` is the full `n`-primary part of
  `J(C)(F_p)`).
- Rational-point lifting is sparse: an unramified `P∈E(F_p)` lifts to
  `C(F_p)` only when its Frobenius class is the identity, probability `1/6`
  (vs `1/3` for cyclic C3 and `1/2` for cyclic C2), and then all 6 points
  above `P` are rational.  Measured unramified splitting on T31/T37:
  identity `5/37`, `5/27`; 3-cycles `12/37`, `8/27`; transpositions `20/37`,
  `14/27`.  Only `N_img=9` distinct `E`-images have rational `C`-lifts in the
  tiny toys (`~n/6` asymptotically, plus branch images).  Target `17G` does
  not lift at all on T31 (transposition class; 0 points in the `C`-fiber,
  though the cubic quotient `X` has one rational root) and does lift to 6
  rational `C`-points on T37 (identity class).
- Relation-generation cost for genus 8 is `n^{16/9}=n^{1.778}` (optimistic
  sparse LA) or `n^{12/5}=n^{2.4}` (dense LA), worse than cyclic genus 2
  (`n^{4/3}`, `n^{3/2}`) and genus 4 (`n^{8/5}`, `n²`).  Generic rho costs
  `n⁴` in `J(C)`, `n^{3.5}` in the Prym, and even the smallest nonabelian
  isotypic building block `B` (dim 3) costs `n^{1.5} > sqrt(n)`.  **Stop:**
  genus/Prym growth is much faster than cyclic covers and all costs exceed
  rho.  A4 is theory-only: minimal genus 12, Prym 11, split probability
  `1/12`, relation exponents `n^{1.846}`/`n^{2.571}`; no advantage.
- No full genus-8 Jacobian/Cantor arithmetic, no Prym arithmetic, no
  end-to-end DLP, and **no `O(n^(1/3))` or ECDLP improvement claim**.

---

## 1. Formal setup: nonabelian Galois cover of `E`

Let `E/F_p` be an elliptic curve (`p>3`) and `π:C→E` a finite separable Galois
cover defined over `F_p`, with deck group `G` nonabelian (S3 of order 6, A4
of order 12, or dihedral `D_m` of order `2m`; `S3=D3`).  Assume tame
ramification `p∤|G|`.  For a branch point `P∈E` with inertia order `e_P`
(cyclic in the tame case) there are `|G|/e_P` points of `C` above `P`, each
of ramification index `e_P`.  Riemann–Hurwitz gives

```
2g(C) − 2 = |G| (2g(E) − 2) + Σ_P |G| (1 − 1/e_P)
          = Σ_P |G| (1 − 1/e_P)        (g(E)=1).
```

The quotient by the full group is `C/G = E`; the **Prym variety** is
`P = Prym(C/E) = ker(π_*: J(C)→E)⁰`, of dimension `g(C)−1`.  Pullback
`π^*:E→J(C)` and norm `π_*:J(C)→E` satisfy `π_*π^*=[|G|]` on `E`; on the
prime-to-`p` part `π^*` is injective (kernel killed by `|G|`), and
`J(C) ~ E × P` up to an isogeny whose kernel has order supported on primes
dividing `|G|`.  The rational projector is
`e_P = 1 − (1/|G|) π^*π_*` (denominator `|G|`; integral on prime-to-`|G|`
torsion).

### 1.1 Rational point lifts and fiber splitting

For an unramified rational point `P∈E(F_p)`, the geometric fiber
`π^{-1}(P)_{\bar F_p}` is a `G`-torsor.  If the cover and its `G`-action are
defined over `F_p`, geometric Frobenius acts on this fiber by an element
`g_P∈G` (the Frobenius class, well defined up to conjugacy).  Under the
regular permutation action of `G` on its own `|G|` sheets:

- fixed geometric points of the fiber correspond to solutions `g_P x=x` in
  the `G`-torsor; these exist **iff `g_P=1`**, in which case all `|G|`
  points above `P` are `F_p`-rational (complete splitting);
- if `g_P≠1` there are **0** `F_p`-rational points above `P` (a Galois cover
  has no partial degree-1 lifts over an unramified base point; partial lifts
  occur only over ramified points or on non-Galois intermediate quotients).

By Chebotarev, an unramified rational `P` splits completely with probability
`1/|G|`: `1/6` for S3, `1/12` for A4, `1/(2m)` for `D_m`.  For S3 the
conjugacy-class probabilities are

| class | size | fraction | `C`-fiber over unramified `P∈E(F_p)` | `D=C/A3` fiber (C2 cover) | `X=C/C2` fiber (deg 3, non-Galois) |
|---|---:|---:|---:|---:|---:|
| identity | 1 | 1/6 | 6 rational points | 2 | 3 |
| 3-cycle | 2 | 1/3 | 0 | 2 | 0 |
| transposition | 3 | 1/2 | 0 | 0 | 1 |

Thus the full Galois cover `C` lifts only `1/6` of unramified points, the
quadratic quotient `D` lifts `1/2`, and the degree-3 non-Galois quotient `X`
has at least one rational point over `2/3` of unramified points (average
number of rational points in the fiber is 1 for every cover).  This is
distinct from a cyclic degree-3 cover (`1/3` split completely) and from a
cyclic degree-2 cover (`1/2`); nonabelian covers have more conjugacy types
and a smaller completely-split locus.  Rational branch points can still
have rational lifts via ramification: for the explicit S3 construction below,
each transposition branch point has 3 rational `C`-points and each 3-cycle
branch point has 2 rational `C`-points (the points `z=0,∞`).

### 1.2 Representation decomposition and why nonabelian factors differ

For a Galois cover `π:C→E` with group `G` defined over `F_p`, `H⁰(C,Ω¹)`
is a `G`-representation and decomposes over `\bar F_p` (or over `F_p` when
characters/representations are rational) as

```
H⁰(C,Ω¹) ≅ 1 ⊕ ⊕_{ρ≠1} ρ ⊗ M_ρ ,      m_ρ = dim M_ρ ,
g(C) = 1 + Σ_{ρ≠1} d_ρ m_ρ ,
```

where `ρ` runs over nontrivial irreducible representations of dimension
`d_ρ` (Chevalley–Weil/Riemann–Roch determines the multiplicities `m_ρ` from
the ramification).  Consequently `J(C)` is `F_p`-isogenous to a product

```
J(C) ~ E × ∏_{ρ≠1} A_ρ ,      dim A_ρ = d_ρ m_ρ ,
```

where the `ρ`-isotypic component `A_ρ` carries the action of the group
algebra component.  If `ρ` is absolutely irreducible with Schur index 1 and
character field `K` (for S3: `ρ` standard 2-dim over `Q`; for A4: standard
3-dim over `Q`), then `Q[G]_ρ ≅ M_{d_ρ}(Q)` acts on `A_ρ`, so matrix units
force

```
A_ρ ~ B_ρ^{d_ρ} ,      dim B_ρ = m_ρ .
```

**Cyclic comparison.**  For cyclic `G=C_m` every irrep is 1-dimensional
(`d_ρ=1`), so each character eigenspace is a single abelian factor of
dimension `m_χ`, and deck transformations/eigenprojectors split the Prym
into as many character pieces as there are eigenvalues (Frobenius either
preserves or pairs `χ, χ⁻¹` when `p∤m`).  For nonabelian `G`:

- higher-dimensional irreps (`d_ρ=2` for S3/dihedral, `3` for A4) force
  `A_ρ ~ B_ρ^{d_ρ}` with `B_ρ` of dimension `m_ρ`; there is **no 1-dimensional
  character projection inside the isotypic block** to split `B_ρ` further
  using deck transformations.  Even if `B_ρ` happens to split through extra
  Frobenius/CM endomorphisms, the deck-visible minimal block has dimension
  `m_ρ`, not 1.
- For S3 the only nontrivial 1-dim character is the sign `ε`, giving the
  quadratic quotient `D=C/A3` (genus 2, elliptic Prym `E'`); this is exactly
  the cyclic genus-2 bielliptic Prym case already studied.  The genuinely
  nonabelian standard representation `ρ` contributes `A_ρ ~ B²` of dimension
  `2m_ρ`; in our toy `m_ρ=3`, so `B` has dimension 3 and `A_ρ` dimension 6.
  Thus the S3 cover does not produce a new 1-dimensional factor beyond the
  cyclic double-cover Prym; it adds a 6-dimensional factor of rho cost
  `~n³` (and its dim-3 building block `B` costs `n^{1.5}`).
- For A4 the abelianization is `C3=A4/V4`: the three 1-dim characters factor
  through the cyclic cubic quotient `C/V4→E` (already a cyclic-cover Prym
  situation); A4 has **no index-2 subgroup/sign character** and its 3-dim
  standard irrep gives `A_3 ~ B³`, a genuinely nonabelian factor with no
  elliptic/quadratic intermediate quotient from a sign character.

### 1.3 Pullback/divisor transfer, homomorphisms, and non-homomorphic lifts

1. **Pullback transfer is homomorphic but unhelpful.**  `π^*:E(F_p)→J(C)(F_p)`,
   `P↦[π^*(P−O)]`, is a group homomorphism.  Since `gcd(|G|,n)=1` when
   `E(F_p)=Z/n` is prime with `n>|G|`, `[|G|]` is invertible on `E(F_p)`, so
   `π^*` is injective on `E(F_p)`.  The image lies in the `E`-factor of
   `J(C)~E×P`; to solve a DLP in this image one is back in `E(F_p)` (or in a
   larger group `J(C)` of rho cost `~n^{g/2}`), no gain.
2. **Homomorphism obstruction to Prym.**  Any `F_p`-group homomorphism
   `φ:E(F_p)→P(F_p)` has image of order dividing `n` and `|P(F_p)|`.  In the
   executed toys the zeta-quotient Prym order is coprime to `n`
   (`gcd(n,#Prym)=1`), and since the splitting isogeny has degree supported
   on primes dividing `|G|=6`, the actual Prym also has `n∤#P(F_p)`.  Hence
   `φ=0`.  Equivalently, `E(F_p)` is the full `n`-primary part of
   `J(C)(F_p)`; no homomorphic transport of a target from `E` to the Prym
   (or to any quotient factor) exists.  More generally, a nonzero
   `Hom(E,P)` would force `E` to be an `F_p`-isogenous elliptic factor of `P`,
   whose `F_p`-point order equals `#E=n` (no smooth-order gain) and whose rho
   cost is `sqrt(n)` (no improvement); all other simple factors of `P` have
   dimension `≥2` and rho cost `≥n` in the worst case (here `B` dimension 3,
   rho `n^{1.5}`).
3. **Non-homomorphic lift/cocycle.**  A rational point `P∈E(F_p)` can be
   lifted to a rational point `R∈C(F_p)` only when `P` splits completely
   (probability `1/|G|`, plus rational branch points).  For such `P` the six
   lifts form an S3-torsor, and a degree-zero divisor `D_R=[R−R₀]` projects to
   the Prym only through `6e_P(D_R)=6D_R−π^*π_*D_R` (or rational projector
   with denominator 6).  Changing the lift `R` by `g∈G` changes
   `D_R` by `[gR−R]∈P`, an orbit under the nonabelian deck group; there is no
   canonical group homomorphism `P↦Prym` on all of `E(F_p)`.  This is the
   nonabelian analogue of the cyclic Prym section/cocycle experiment of
   RESEARCH_LOG §129, but worse: the full `C`-lift is defined on only
   `~1/6` of points instead of `1/3` or `1/2`, and even when it exists the
   lift choice/cocycle is a nonabelian `G`-torsor.  No non-homomorphic
   mechanism turning this into a scalar/smooth-order transfer is known; the
   toy does not assume one.
4. **Norm of a random `J(C)` class / divisor decomposition.**  A random
   reduced degree-`g` divisor class `D∈J(C)(F_p)` maps by `π_*` to a sum of
   `g` points of `E` (counting images of its `g` support points, since
   `π_*` on degree-zero divisors is `Σ Q_i ↦ Σ π(Q_i)`).  If `D` splits as
   `g` rational points of `C` whose `E`-images lie in a factor base of size
   `B` (distinct `E` points with rational lifts), one obtains a relation among
   the logs of those `E` points.  This is the only generic relation-generation
   route and is analyzed in §5; it is the same mechanism as the genus-2/4
   cyclic toys, with `g=8` and `N_img~n/6`.

---

## 2. Explicit S3 cover: construction, branch structure, feasibility

Let `p>3`, `p≡1 mod 3` (so `F_p` contains a primitive cube root `ω`),
`E: y²=g(x)=x³+ax+b` over `F_p`, `P1=(x1,y1)∈E(F_p)` (in the toys
`P1=G`, a generator of prime order `n`), and `c∈F_p^*`.  Define

```
D:  w² = x − x1                                      (genus 2 double cover of E)
C:  z³ = (w−c)/(w+c),   w²=x−x1,  y²=g(x)            (degree 3 over D)
π: C → E,   (w,y,z) ↦ (x,y)=(x1+w², y).
```

Over `F_p`, `G=S3` is generated by

```
r: (w,y,z) ↦ (w,y, ω z)        (order 3)
σ: (w,y,z) ↦ (−w,y, 1/z)       (order 2)
σ r σ = r⁻¹ ,   r³=σ²=1.
```

`r` and `σ` preserve the equations (`σ` sends `(w−c)/(w+c)` to its inverse
`(w+c)/(w−c)`), and `C→E` has degree `2·3=6` with 6 automorphisms, hence is
Galois with group S3.  The intermediate quotients are:

```
C/A3 = D:  y² = G(w) := g(x1+w²) = w⁶ + 3x1 w⁴ + (3x1²+a)w² + (x1³+a x1+b)   (hyperelliptic genus 2)
C/<σ> = X:  a³ − 3a = R(x) := 2(x−x1+c²)/(x−x1−c²),  a=z+1/z  (genus 4, degree 3 over E)
```

The cubic `X→E` is non-Galois of degree 3; its discriminant is
`27(4−R²) = −432 c² (x−x1)/(x−x1−c²)²`, whose square class is `x−x1` because
`−3=(2ω+1)²` is a square in `F_p` for `p≡1 mod 3`; its quadratic resolvent
is exactly `D: w²=x−x1`.  Thus `C` is the Galois closure of `X/E`.

### Branch points and genus

- `P1=(x1,y1)` and `−P1=(x1,−y1)`: `D→E` is ramified (`w=0`, `e=2`), `C→D`
  is unramified there because `h=(w−c)/(w+c)=−1=(−1)³` is a cube; each has
  3 points in `C` with `e=2` over `E`, inertia a transposition.  Contribution
  each: `6(1−1/2)=3`.
- `Q1,Q2` over `x=x1+c²`: `g(x1+c²)≠0` because `E(F_p)` has odd prime order
  `n` (no rational 2-torsion; if `g(x1+c²)` is a square, `Q1,Q2` are
  `F_p`-rational; otherwise they are conjugate over `F_{p²}`).  Over each
  `Q`, `D` has two points `w=±c`; at `w=c`, `h` has a simple zero and at
  `w=−c` a simple pole, so `C→D` is totally ramified of index 3 at both.
  Each `Q` has 2 points in `C` with `e=3`, inertia a 3-cycle.  Contribution
  each: `6(1−1/3)=4`.
- No other branch points (`O` is unramified: `D` has two points at infinity
  and `h→1` there; `c≠0`).

Riemann–Hurwitz:

```
2g(C)−2 = 3+3+4+4 = 14  ⇒  g(C)=8.
```

For the intermediate quotients: `X→E` degree 3 has branch contributions at
`P1,−P1` (`(2,1)` cycle type, contribution 1 each) and `Q1,Q2` (3-cycle,
contribution 2 each), so `2g(X)−2=1+1+2+2=6 ⇒ g(X)=4`; `D` has
`2g(D)−2=2 ⇒ g(D)=2`.

### Representation check

`H⁰(C,Ω) ≅ 1 ⊕ ε ⊕ ρ^{⊕3}` (dimensions `1+1+2·3=8`):

- `D=C/A3`: `H⁰(D,Ω)=H⁰(C,Ω)^{A3}=1⊕ε`, dimension 2 ⇒ `m_ε=1`.
- `X=C/<σ>`: `H⁰(X,Ω)=H⁰(C,Ω)^{<σ>}=1⊕ρ^{<σ>}` with `dim ρ^{<σ>}=1` per
  copy of the 2-dim standard rep, dimension `1+m_ρ=4` ⇒ `m_ρ=3`.
- Hence `J(C) ~ E × E' × A_ρ`, `dim E=1`, `dim E'=1` (Prym of `D/E`),
  `dim A_ρ=2·3=6`; `A_ρ ~ B²` (`Q[S3]_ρ ≅ M_2(Q)`) with `dim B=m_ρ=3`.
  `Prym(C/E) = E' × A_ρ ~ E' × B²`, dimension 7.

### Feasibility over `F_p`

- `p>3`, `p≡1 mod 3` is needed for `ω∈F_p` and the `F_p`-rational deck
  transformation `r`; primes `≡1 mod 3` have density `1/2`.  Prime-order
  curves exist in Hasse range; the toys use `p=31` (`n=41`) and `p=37`
  (`n=31`), with `P1=G` as generator, `c=2` (T31) and `c=4` (T37) chosen so
  `g(x1+c²)` is a square and `Q1,Q2` are `F_p`-rational.
- For `p≡2 mod 3`, the equations for `D,C` still make sense over `F_p` and
  the geometric monodromy is S3, but `ω∉F_p` so `r` is not `F_p`-defined;
  the full S3 deck group only appears over `F_{p²}` (arithmetic twist), and
  the cube map on `F_p` is a bijection so the rational fiber pattern differs.
  These cases are outside the executed toys.
- Tame ramification holds since `p>3` (`2,3` invertible), so R-H/Chevalley–
  Weil and the `1/|G|` splitting heuristics apply.

---

## 3. Executed S3 toy checks and exact results

Fixture curves (`E(F_p)` prime order `n`, generator `G=P1` verified by
enumeration and orbit check):

```
T31: p=31, E: y²=x³+x+3,   n=41, G=(1,6),   c=2, ω=25, d2=d3=3 (F_p²,F_p³)
T37: p=37, E: y²=x³+2x+8,  n=31, G=(1,14),  c=4, ω=26, d2=d3=2
```

Exact point counts (computed by scanning `F_q` and using
`χ₂(A)=Legendre_p(Norm(A))`, `χ₃(A)=cube_char_p(Norm(A))` in `F_{p^k}`;
norm-character method validated against direct exponentiation on 96 nonzero
elements per fixture; `#D(F_{p³})` independently predicted from `P_D` and
matched):

| fixture | `#C(F_p)` | `#C(F_{p²})` | `#C(F_{p³})` | `#D(F_p)` | `#D(F_{p²})` | `#D(F_{p³})` | `P_E(T)` | `P_E'(T)` | `n'=#E'(F_p)` |
|---|---:|---:|---:|---:|---:|---:|---|---|---:|
| T31 | 40 | 1012 | 29200 | 40 | 1004 | 29776 | `1+9T+31T²` | `1−T+31T²` | 31 |
| T37 | 40 | 1492 | 51784 | 32 | 1468 | 50978 | `1−7T+37T²` | `1+T+37T²` | 39 |

Both `#D(F_{p³})` counts (29776 and 50978) equal the independent prediction
from `P_D` (using `N_1,N_2` of `D`).

Extracting `P_C = P_E P_E' P_B²` from `N_1,N_2,N_3` gives an integral degree-6
polynomial `P_B` (all square-root divisibility conditions exact):

| fixture | `P_B(T)` | `#B(F_p)=P_B(1)` | `#B/p³` | `#J(C)(F_p)=n·n'·#B²` | `#Prym(F_p)=n'·#B²` | `gcd(n,#Prym)` |
|---|---|---:|---:|---:|---:|---:|
| T31 | `1+0T+2T²−96T³+62T⁴+0T⁵+29791T⁶` | 29,760 = `2⁶·3·5·31` | 0.998959 | 1,125,670,809,600 | 27,455,385,600 | 1 |
| T37 | `1+4T+14T²+169T³+518T⁴+5476T⁵+50653T⁶` | 56,835 = `3³·5·421` | 1.122046 | 3,905,332,625,025 | 125,978,471,775 | 1 |

Thus in both toys `E(F_p)` (order prime `n`) is the entire `n`-primary part
of `J(C)(F_p)`; the Prym order is coprime to `n`, so no nonzero group
homomorphism `E(F_p)→Prym(F_p)` exists.  `P_B` integrality and `#B≈p³` are a
consistency check of the S3 representation decomposition; the decomposition
itself is the standard Chevalley–Weil/isotypic theorem.

Direct enumeration of `C(F_p)` (brute `(w,y,z)` plus 6 points at infinity)
matches the formula count 40 both fixtures and confirms the fiber patterns:

| fixture | branch `e=2` (`P1,−P1`) | branch `e=3` (`Q1,Q2`) | unramified (+O) | identity | 3-cycle | transposition | split fractions id / 3cyc / transp |
|---|---:|---:|---:|---:|---:|---:|---|
| T31 | 2 pts × 3 C-pts | 2 pts × 2 C-pts | 37 | 5 | 12 | 20 | 0.1351 / 0.3243 / 0.5405 (theory 1/6,1/3,1/2) |
| T37 | 2 pts × 3 C-pts | 2 pts × 2 C-pts | 27 | 5 | 8 | 14 | 0.1852 / 0.2963 / 0.5185 (theory 1/6,1/3,1/2) |

Every unramified non-branch `P` matched the S3 class prediction
`(C-fiber, D-fiber, cubic-X roots)` = `(6,2,3)`, `(0,2,0)`, or `(0,0,1)`;
mismatches 0.  `N_img=9` distinct `E`-images have at least one rational
`C`-lift in each tiny toy (5 completely split including `O`, plus 4 branch
images); multiples `kG` with full 6-point unramified split = 5 (`k` including
0) as expected from the small `n`.

Targets/lift checks:

- T31: `[17]G=(24,5)` is a transposition-class point with 0 points in the
  `C`-fiber and 0 in the `D`-fiber, while the cubic quotient `X` has 1
  rational root (so `X` lifts cannot be confused with `C`-lifts).  Split
  control `[10]G=(26,20)` has 6 `C(F_p)`-lifts; non-lift control `[3]G=(12,10)`
  also has 0.
- T37: `[17]G=(22,9)` is identity class with 6 rational `C`-fiber points, 2
  `D`-points and 3 cubic roots; split control `[14]G=(22,28)` has 6 lifts;
  non-lift control `[2]G=(28,1)` has 0 `C`-lifts (3-cycle class, `D` has 2
  rational points, cubic has 0 roots).

S3 action on the enumerated `C(F_p)` set was checked directly: `r` and `σ`
preserve the 40 points, satisfy `r³=σ²=1` and `σrσ=r⁻¹` on every point, and
are noncommuting on 36/40 points (the exceptions are points with `z=±1`
fixed by `r`).

---

## 4. A4 theory (not instantiated) and dihedral family

A4 has order 12, elements of orders 1,2,3 only (no order 4).  For a tame A4
Galois cover of `E`, branch inertia is cyclic of order 2 or 3.

- Branch-cycle tuples in A4 with product 1 and generating A4: type
  `(2,2,3)` is impossible because two order-2 elements lie in the normal
  `V4` and their product lies in `V4`, not an order-3 element.  The minimal
  generating type is `(2,3,3)`, realized by an explicit permutation triple
  (checked deterministically in the script).  It gives
  `2g−2 = 12(1−1/2)+12(1−1/3)+12(1−1/3) = 6+8+8 = 22 ⇒ g=12`.
  `(3,3,3)` gives `g=13`; `(2,2,2,2)` lies in `V4` and does not generate A4;
  other types are larger.  So **`g(A4 cover) ≥ 12`**.
- Splitting probability of an unramified rational point is `1/12`; Prym
  dimension is `g−1=11`.  A4 has no index-2 subgroup and no sign character.
  Its abelianization is `A4/V4 ≅ C3`: the only degree-1 characters factor
  through the cyclic cubic quotient `C/V4→E`.  At branch type `(2,3,3)`,
  `C/V4` is a cyclic C3 cover of `E` branched at the two 3-cycle points
  (each contribution 2), so `2g(C/V4)−2=4`, `g=3`, with Prym dimension 2
  (already cyclic type, rho `~n^1`).  The remaining `H⁰` is
  `1 ⊕ χ ⊕ χ² ⊕ ρ_3^{⊕3}` (dimensions `1+1+1+3·3=12`); the 3-dim standard
  representation `ρ_3` is rational with `Q[A4]_{ρ_3} ≅ M_3(Q)`, so
  `A_3 ~ B³` with `dim B=m_3=3`, `dim A_3=9`.
- Costs: relation exponents for `g=12` are
  `2g/(g+1)=24/13≈1.846` (sparse) and `3g/(g+2)=36/14=18/7≈2.571` (dense);
  generic rho in the 12-dim Jacobian is `~n⁶`, in the 11-dim Prym `~n^{5.5}`;
  even the dim-3 building block `B` costs `n^{1.5}`.  Explicit construction
  (e.g. a V4-cover tower plus C3 Kummer step) is feasible in principle over
  `F_p` (`p>3`, `p≡1 mod 3` convenient for cube roots/1-dim characters) but
  is much larger than S3 and offers no cost advantage; **A4 is theory-only
  here**.
- **Dihedral control:** `S3=D3` is the smallest nonabelian dihedral group and
  the executed toy is simultaneously the S3 and dihedral control.  For
  general dihedral `D_m` of order `2m` (`m≥4`): branch cycles must generate
  the group, splitting probability is `1/(2m)`, there are 1-dim characters
  (two for odd `m`) plus `(m−1)/2` two-dimensional irreps; the same
  `M_2(Q)` square-block phenomenon gives `A_ρ~B²` and genus/Prym growth with
  `m`; no smaller cost than S3/D3.

---

## 5. Relation generation, Jacobian arithmetic, rho costs, stopping rule

Let `N_img` be the number of distinct `E(F_p)` images of rational points of
`C`.  For a split unramified `E`-point there are `|G|` rational `C`-points
above it, so asymptotically `N_img ~ n/|G|` (S3: `~n/6`; plus
`O(\sqrt p)+O(1)` branch/infinity contributions; toy `N_img=9`).

For a genus-`g` cover, a random reduced degree-`g` divisor class in `J(C)`
splits over `F_p` into `g` distinct rational points with probability
`~1/g!` (Mumford polynomial splits), and conditional on split, all `g`
`E`-images lie in a factor-base image set of size `B` with probability
`~(B/N_img)^g` (each split image has `|G|` lifts; equivalently
`(|G|B/B_total)^g`).  Hence

```
attempts per relation  ~ g! (N_img/B)^g
B+1 relations           ~ g! N_img^g / B^{g-1}  (*)
optimistic sparse LA O(B²):  B ~ N_img^{g/(g+1)}, total ~ N_img^{2g/(g+1)}
dense LA O(B³):              B ~ N_img^{g/(g+2)}, total ~ N_img^{3g/(g+2)}.
```

With `N_img=Θ(n)` (S3 `N_img≈n/6` changes only constants; optimized cost
`N_img^{16/9}=(n/6)^{16/9}` has the same exponent 16/9), all cover exponents
vs rho:

| cover | `|G|` | `g(C)` | `dim Prym` | split prob | sparse exp | dense exp | rho `J` | rho Prym | smallest deck block |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| cyclic C2 (genus 2) | 2 | 2 | 1 | 1/2 | 4/3 ≈1.333 | 3/2=1.5 | `n¹` | `n^{0.5}` | `E'` dim1: `n^{0.5}` |
| cyclic C3 (genus 4) | 3 | 4 | 3 | 1/3 | 8/5=1.6 | 2 | `n²` | `n^{1.5}` | Prym dim3: `n^{1.5}` |
| **S3=D3 (this toy)** | 6 | **8** | **7** | **1/6** | **16/9≈1.778** | **12/5=2.4** | **`n⁴`** | **`n^{3.5}`** | **`B` dim3: `n^{1.5}`; `E'` dim1 `n^{0.5}`** |
| A4 minimal `(2,3,3)` (theory) | 12 | 12 | 11 | 1/12 | 24/13≈1.846 | 18/7≈2.571 | `n⁶` | `n^{5.5}` | `B` dim3 in `A_3=B³`: `n^{1.5}`; C3 quotient Prym dim2: `n¹` |

Measured finite-toy exact orders and generic rho sizes (`sqrt` of group
orders):

| fixture | `#E` | `#E'` | `#B` | `#Prym` | `#J` | rho `E` | rho `E'` | rho `B` | rho Prym | rho `J` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T31 | 41 | 31 | 29,760 | 27,455,385,600 | 1,125,670,809,600 | 6.40 | 5.57 | 172.5 | 165,697 | 1,060,976 |
| T37 | 31 | 39 | 56,835 | 125,978,471,775 | 3,905,332,625,025 | 5.57 | 6.24 | 238.4 | 354,935 | 1,976,191 |

- `J(C)` arithmetic (generic genus-8 divisor arithmetic) is not implemented;
  its rho cost is already `~n⁴`, far above `sqrt(n)`.  Even the 3-dimensional
  isotypic block `B` (if one constructs explicit idempotents/Prym arithmetic)
  costs `~n^{1.5}`; the elliptic factor `E'` has the same rho order as `E`
  and no homomorphism from `E(F_p)` when `gcd(n,#Prym)=1`.
- Relation generation at genus 8 has splitting factor `8!=40,320` and
  exponents `n^{16/9}` (sparse) / `n^{12/5}` (dense), both strictly worse
  than the cyclic genus-2 (`n^{4/3}`/`n^{3/2}`) and genus-4 (`n^{8/5}`/`n²`)
  negative costs from earlier reports; `N_img≈n/6` only improves/alters
  constants, not the exponent.  A4 is worse still.
- **Stopping rule triggered:** genus/Prym dimension grows much faster than
  for cyclic covers (8/7 and 12/11 vs 2/1, 4/3), relation-generation costs
  exceed rho and the cyclic negative baselines, and every available rho
  cost exceeds `sqrt(n)`.  We stop without implementing high-genus Jacobian
  or Prym arithmetic.

---

## 6. Scope and limitations

- Executed: explicit S3 cover equations, S3 deck-action verification on
  `C(F_p)`, exact `#C(F_q)` for `q=p,p²,p³` and `#D(F_q)` for `q=p,p²,p³`
  via norm-character formulas (self-tested against direct exponentiation),
  `P_E'`/`P_B` extraction, exact `#J,#Prym` consistency, brute-force fiber
  splitting/class tally, target and control lift checks, A4/S3 permutation
  triple existence, and full cost/rho table.  Total runtime printed in output
  (~0.8 s deterministic, well under 2 min).
- Not executed: genus-8 Mumford/Cantor Jacobian arithmetic, Prym arithmetic,
  relation collection/LA or end-to-end DLP; the relation-cost model uses the
  standard random-divisor splitting/uniformity heuristic (same model as the
  cyclic genus-2/4 reports), not a theorem/proof.  `A4` is theory-only.
  `p≡2 mod 3` twist and non-prime-order `E(F_p)` are outside scope.
- The extracted `P_B` uses the theoretically standard decomposition
  `P_C=P_E P_E' P_B²`; integrality and `#B≈p³` are consistency checks, not
  independent proof of the decomposition.  The gcd obstruction is exact on
  the zeta-quotient Prym order; the splitting isogeny has degree supported on
  primes dividing `|G|=6`, so the `n`-primary/gcd conclusion is unaffected
  for prime `n>6`.
- **No `O(n^(1/3))`, sub-rho, or ECDLP improvement claim.**  Nonabelian
  Galois covers (S3/D3, A4, dihedral) are negative/stopped in this study:
  they add higher-genus/higher-dimensional isotypic factors with no cheaper
  transfer than cyclic Prym covers; practical non-Bernstein prime-field
  `O(n^(1/3))` ECDLP remains open.

## Audit note (`NONABELIAN_COVERS_AUDIT.md`, negative/stopped stands)

Rerun deterministic saved0.480 vs0.444/~0.58 wall; independent checks verify S3
cover/Galois/branch/R-H genus8/Prym7/rep1+eps+rho^3/J~E x E' x B^2 dimB3;
exact Fp/Fp2/Fp3 counts T31/T37/P_B/#B/#J/#Prym/gcd; split/fibers/Nimg9/target
outcomes; S3 action; A4 g12/Prym11/split1/12/dihedral/cost/rho/stopping/no full
arithmetic. Corrections:
1. Runtime doc~0.8s actual~0.5s.
2. Lines365-366 exceptions wrongly described z=±1 fixed by r; actual four
   exceptions points above Q1,Q2 with z=0/infinity fixed by r.
3. "every available rho cost exceeds sqrt n" overbroad: E,E' sqrt n order rho
   n^0.5; only new/nonabelian blocks exceed.
4. Cyclic-character "preserves or pairs chi,chi^-1" false general C_m; Frobenius
   acts chi->chi^p (irrelevant S3/A4). Exact zeta-order extraction conditional
   on standard decomposition/uses N1,N2,N3 already caveated. No O(n^(1/3))/ECDLP.
