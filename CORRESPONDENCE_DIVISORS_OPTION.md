# Correspondence divisors in `E x E`: the graph of `[k]`, low-degree curves through `(G,Q)`, and exact toy diagnostics

**Status:** corrected after the independent adversarial audit
`CORRESPONDENCE_DIVISORS_AUDIT.md`; repair details are in
`CORRESPONDENCE_DIVISORS_FIX_NOTE.md`. The negative/stop verdict for Idea 9 is
unchanged.

**Files (repair scope):**

- `CORRESPONDENCE_DIVISORS_OPTION.md` (this corrected note)
- `correspondence_divisors_toy.py` (corrected containment/rank/Hecke/skip diagnostics)
- `correspondence_divisors_output.txt` (deterministic output)
- `CORRESPONDENCE_DIVISORS_FIX_NOTE.md` (new repair note)

**Reproduction (from `workspace`):**

```text
python correspondence_divisors_toy.py > correspondence_divisors_output.txt
```

Recorded run on Python 3.13.14 (Windows): **internal runtime 0.974 s**, wall
**1.039 s**, exit code 0. Output is deterministic except the runtime line
(seed `20261216`; pure-Python exact finite-field linear algebra). Exhaustive
orbit/graph tables are used for diagnostics only. **No `O(n^(1/3))`, sub-rho,
or practical ECDLP claim is made.**

---

## 0. Verdict

1. **Exact formal geometry.** On `S=E x E`, with `F1={O}xE`, `F2=Ex{O}`,
   `Delta=diagonal`, the graph `Gamma_m` of `[m]` has universal class
   ```
   [Gamma_m] = m(m-1) F1 + (1-m) F2 + m Delta        in W=<F1,F2,Delta>
   ```
   with `Gamma_m.F1=1`, `Gamma_m.F2=m^2`, `Gamma_m.Delta=(m-1)^2`,
   `Gamma_m^2=0` (arithmetic genus 1), and
   `Gamma_m.Gamma_l=(m-l)^2`. The class coefficients have `a=m(m-1)` quadratic
   in `m`, while `b=1-m` and `c=m` are linear in `m`; in the product
   polarization `O(3O) x O(3O)` the curve degree is `3(1+m^2)`. Direct graph
   data (the map `x o [m]: E -> P^1` of degree `2m^2`, the induced Lattes map on
   the `x`-line `P^1 -> P^1` of degree `m^2`, division-polynomial/Lattes data,
   class) therefore has size **`Theta(m^2)` coefficients**, worst-case balanced
   `m ~ n/2` gives `Theta(n^2)`. The same `E(F_p)` graph point set is realized
   by every lift `m+tn` as a different algebraic curve; the balanced lift
   minimizes `m^2`.
2. **Low-degree divisors through the single point `(G,Q)` impose no scalar
   constraint.** For `L=O(aO) x O(bO)` (class `aF1+bF2`, `h^0=ab`):
   - `(a,b)=(1,1)` has `h^0=1`, unique divisor `F1+F2`, which passes through
     `(G,Q)` only when `Q=O` (`k=0`).
   - For every `a,b>=1` with `ab>=2`, the evaluation map at `(G,Q_k)` is
     nonzero (exact rank 1 over `F_p` for every `k=1..n-1` on all five
     fixtures), curves through `(G,Q_k)` form a family of projective
     dimension `ab-2` and size `(p^{ab-1}-1)/(p-1)`, and **all `n` target
     scalars fit** (including `k=0` via the divisor `aF1+bF2` through `(G,O)`).
   - Plane-cubic projective bidegree `(1,1)` is the class `(a,b)=(3,3)`,
     `h^0=9`, projective family dimension 7 through any point; all `n` fit.
3. **What a low-degree curve does give is at most a finite set of target
   points, not `k`.** The fiber `C cap ({G}xE)` of `C in |aF1+bF2|` is a
   degree-`b` divisor in `|bO|`. If `Q` lies in it: `b=1` forces `Q=O` or
   vertical-fiber containment; `b=2` forces the full divisor `Q+(-Q)`, so the
   only target points are `Q,-Q` (scalar candidates `{k,n-k}` up to the
   sign/that pair); `b>=3` leaves a variable residual divisor. In the toy,
   `x2-xQ` (`b=2`) returns labels `{k,n-k}` on all fixtures, and `y2-yQ`
   (`b=3`) returns 1, 2 or 3 rational fiber points (e.g. `{37}` on T101,
   `{73,163,218}` on T211). These are target **points**;
   converting any one of them to its scalar is ECDLP, and the curve was chosen
   from `(G,Q)`, so 1 label-aware candidate on T101 is circular, not an attack.
4. **Rational point data and intersections are `k`-blind.** Over `F_p`,
   distinct graphs `Gamma_k,Gamma_l` (`k!=l mod n`) meet only at `(O,O)`
   (one point), `Gamma_k cap F2` has one rational point for `k!=0` (and `n`
   for `k=0`), `Gamma_k cap Delta` has `n` rational points only for `k=1`.
   Geometric intersection numbers are `1, m^2, (m-1)^2, (m-l)^2`; the gap is
   non-rational torsion. All `Gamma_m` are isomorphic to `E` over `F_p` via
   `pr1`, so they have identical point counts over every `F_{p^r}`. Exact toy:
   all graph-pair set intersections on tiny fixtures (`78/55/465` pairs) and
   2000 sampled pairs on T101/T211 equal 1, with 0 violations; exact
   `#E(F_{p^2})` counts `143,275,527` match Frobenius formulas.
5. **A low-degree curve chosen through `(G,Q)` does not reveal the quadratic
   intersection number.** For `C={x2=xQ}` in class `2F1+2F2`, rational support
   intersection with every `Gamma_k` (`k!=0`) is 3 points (`(O,O)` plus
   `P=+-[k^{-1}k_tgt]G`), 1 point for `k=0`, while the geometric intersection
   is `C.Gamma_m=2+2m^2` (`34,34,34,2740,10660` for the target scalars of the
   five fixtures). The geometric number is invisible from rational points
   without enumerating the graph/non-rational torsion.
6. **Exact containment criterion (corrected).** Any effective product-type
   divisor `D` of class `aF1+bF2` containing `Gamma_m` (`m>=1`) has residual
   `R=D-Gamma_m`. Set `x=a-m^2=R.F2` and `y=b-1=R.F1`; then
   `R=(x+m,y+m,-m)`, `R^2=2(xy-m^2)`, `R.Gamma_l=x+y l^2+2 m l`. Since `R` is
   effective, hence nef, `x,y>=0` and `R^2>=0` force `x,y>=1` and `xy>=m^2`:
   ```
   a >= m^2+1,   b >= 2,   (a-m^2)(b-1) >= m^2.
   ```
   Conversely `xy>m^2` makes `R` ample (`R^2>0`, `R.(F1+F2)=x+y>0`) with
   `h^0(R)=R^2/2=xy-m^2>0`, so `D=Gamma_m+R` exists; the boundary `xy=m^2` is
   case-by-case and includes effective classes (e.g. `(x,y)=(m^2,1)` gives
   `R=Gamma_{-m}`, `(m,m)` gives `R=m Gamma_{-1}`; rank tests confirm
   `(x,y)=(1,m^2)` at `m=2,3`). **The old claims `a>=2m^2` and `m<=sqrt(a/2)`
   are false:** for `m=2`, `(5,5),(5,6),(6,3),(7,3)` contain `Gamma_2`; for
   `m=3`, `(10,10),(10,11),(12,4)` contain `Gamma_3`. Exact rank evidence:
   e.g. `(5,5)` at `k=2` has `h^0=25`, `rank=24`, drop 1, residual `(3,6,-2)`,
   `R^2=0` on `E23_31/T101/T211`. Correct necessary bounds (sufficient when
   strict): `m<=sqrt(a-1)` and `b>=1+m^2/(a-m^2)`. **What survives:** `ab=(m^2+x)(y+1)>=4m^2` by AM-GM
   (equality iff `(x,y)=(m^2,1)`), so minimum `h^0=4m^2` occurs uniquely at
   `(a,b)=(2m^2,2)`, `D=Gamma_m union Gamma_{-m}`, equation `x(Q)=x([m]P)`.
   It is not the unique minimum class coordinatewise: minimum `a` is `m^2+1`
   at `(m^2+1,m^2+2)`, minimum `a+b` is `(m+1)^2` at `(m^2+m,m+1)`; the
   `Theta(m^2)` barrier (`a>=m^2+1`, `h^0>=4m^2`) stands. Exact controls:
   planted small graphs `Gamma_{+-1}` drop rank in `(2,2)`, `Gamma_{+-2}` in
   `(8,2)`, `Gamma_{+-3}` in `(18,2)`; random permutation graphs give full
   rank `5/5` on `E23_31/T101/T211` (`E11_13/E17_11` rank-control section
   skipped: `n<31`). The rank test itself uses the full graph point table
   diagnostically and is not a solver.
7. **Hecke correspondences are unrelated to `k` (and not in `E x E`).** The
   standard modular Hecke correspondence `T_l` lives on a modular curve (or
   universal elliptic curve), not in `E x E`; it cannot be assigned class
   `(l+1)(F1+F2)` in `W` (on a modular curve `C x C` of genus `g>1`,
   `Delta^2=2-2g != 0`). For prime `l`, `T_l` has bidegree `(l+1,l+1)`;
   `l=1` is the identity (bidegree `(1,1)`); composite `l` have degree
   `sigma_1(l)=sum_{d|l} d` (not `l+1`). Separately, a product-type divisor of
   bidegree `(d,d)` in `E x E` has class `d(F1+F2)`, `h^0=d^2`, and is
   `k`-blind. Fixed isogeny graphs of degree `l` in `End(E)` (e.g. Frobenius
   `pi` of degree `p`) have `k`-independent classes; ordinary `E/F_p` is
   already CM over `Fbar_p`, so `NS(E x E)` has rank 4 over both `Fbar_p` and
   `F_p`, with `W` a rank-3 sublattice. Matching `Gamma_m`'s projection degree
   `m^2` needs degree/data `~m^2` (prime `l`: `l+1~m^2`; otherwise
   `sigma_1(l)~m^2` or `deg(phi)~m^2`), hence `Theta(m^2)` data again.
8. **Stopping rule triggered.** Low-degree data through `(G,Q)` yields only
   generic linear conditions (all targets fit) or a `<=b`-point fiber whose
   scalar conversion is ECDLP; the only `k`-bearing object is the full graph /
   its quadratic class, costing `Theta(m^2)` coefficients or `Theta(n)` orbit
   enumeration. Stop Idea 9; no `O(n^(1/3))` or ECDLP claim.

---

## 1. Formal geometry of `E x E`, graphs, line bundles and correspondences

### 1.1 Surface and intersection lattice

Let `E/F_p` be an elliptic curve (`p>3`, `O` origin), `S=E x E`, and
`pr1,pr2:S->E` the projections. Define
```
F1 = {O} x E,    F2 = E x {O},    Delta = diagonal.
```
The canonical bundle is `K_S=0`. Their intersection numbers are
```
F1.F2 = 1,   F1^2 = F2^2 = Delta^2 = 0,   F1.Delta = F2.Delta = 1,
```
so in the basis `(F1,F2,Delta)` the intersection form is
```
G = [[0,1,1],[1,0,1],[1,1,0]],   det G = 2,   signature (1,2).
```
Over `Fbar_p`, every ordinary elliptic curve is already CM:
`End_{Fbar_p}(E)` has rank 2 (an order in an imaginary quadratic field), so
`NS(E x E)_{Fbar_p}` has rank 4 (for an elliptic curve over an algebraically
closed field the NS rank of `E x E` is 4 in the CM case and 2 in the non-CM
case). All our fixtures are ordinary (`t=p+1-n` odd nonzero), hence CM over
`Fbar_p`. `W:=Z F1 + Z F2 + Z Delta` is an explicit rank-3 sublattice of
`NS(E x E)` (discriminant 2, signature `(1,2)`); the full lattice has rank 4.
Over `F_p`, `End_{F_p}(E)` has rank 2 (generated by `1` and Frobenius `pi`)
and `NS(E x E)_{F_p}` also has rank `2+2=4` by Tate; there is no rank jump
from `Fbar_p` to `F_p` here. Every integer graph `Gamma_m` still lies in `W`
with integral coordinates (formula below); the extra rank comes from CM-type
and Frobenius classes fixed by `E` and `p` (Sec. 1.4).

For a divisor `D` on `S`, `L(D)=O_S(D)` and `h^0` is computed by
Riemann-Roch/Kunneth; for `a,b>=1`,
```
L(aF1+bF2) = pr1^* O_E(aO) tensor pr2^* O_E(bO),    h^0 = a*b,   h^1=h^2=0.
```
An effective divisor `C` of class `aF1+bF2+cDelta` defines a correspondence
`(pr1,pr2): C -> E x E` with projection degrees
```
deg(pr1|C) = C.F1 = b+c,     deg(pr2|C) = C.F2 = a+c.
```
For classes in `W`, the induced action on `Pic^0(E)` (equivalently on `E` via
the Poincare bundle) is multiplication by `c` (`F1,F2` are pullbacks and act
trivially; `Delta` acts as identity). The `Delta` coefficient is thus the
"correspondence scalar" direction in `W`; the `F1,F2` coefficients are the
trivial/homologically fiber parts. Product-type divisors `aF1+bF2` have `c=0`
and zero action on `Pic^0(E)` — they cannot carry the `[k]` scalar direction.
(For ordinary `E/F_p`, the full rank-4 NS lattice also has CM/Frobenius graph
classes whose action is the corresponding CM endomorphism, fixed by `E` and
`k`-independent.)

### 1.2 The graph `Gamma_m` of multiplication by `m`

For an integer `m`, let `Gamma_m = {(P,[m]P) : P in E} subset E x E`. The
projection `pr1: Gamma_m -> E` is an isomorphism, so `deg(pr1|Gamma_m)=1`;
`pr2=[m]` has degree `m^2` (separable if `p` does not divide `m`, inseparable
otherwise, but the projection is an isomorphism and the graph is smooth genus
1 in all cases). Hence
```
Gamma_m.F1 = 1,   Gamma_m.F2 = m^2,   Gamma_m.Delta = deg([m]-1) = (m-1)^2.
```
Write `[Gamma_m]=aF1+bF2+cDelta` in `W`. Pairing with `F1,F2,Delta` gives
```
b+c = 1,   a+c = m^2,   a+b = (m-1)^2,
```
whose unique solution is
```
a = m(m-1),   b = 1-m,   c = m.
```
Equivalently `[Gamma_m]=m(m-1)F1+(1-m)F2+m Delta`. Consequences (all derived
algebraically from the Gram matrix, checked exactly on `m,l in [-8,8]` in the
toy, `PASS=True`):
```
Gamma_m^2 = 0                    (K_S=0, p_a(Gamma_m)=1),
Gamma_m.F1 = 1,
Gamma_m.F2 = m^2,
Gamma_m.Delta = (m-1)^2,
Gamma_m.Gamma_l = (m-l)^2        (for all integers m,l).
```
The coefficient `a=m(m-1)` is quadratic in `m` (with leading `m^2` in `F1`),
while `b=1-m` and `c=m` are linear in `m`.
Modulo `n`, the `Delta` coefficient is `m mod n = k`; hence the class mod `n`
would determine `k`, but the actual integer class has size `Theta(m^2)` and
is not observable from rational points or a single point `(G,Q)`.

Sample classes/degrees (`psi_m` has pole degree `m^2-1`; the product
polarization `L=O(3O) x O(3O)=3F1+3F2` gives `L.Gamma_m=3(1+m^2)`):

| `m` | class `(a,b,c)` | `Gamma_m.F2=m^2` | `Gamma_m.Delta` | `deg_L` | `psi_m` pole degree |
|---:|---:|---:|---:|---:|---:|
| 0 | `(0,1,0)` | 0 | 1 | 3 | — |
| 1 | `(0,0,1)` | 1 | 0 | 6 | 0 |
| 2 | `(2,-1,2)` | 4 | 1 | 15 | 3 |
| 3 | `(6,-2,3)` | 9 | 4 | 30 | 8 |
| 5 | `(20,-4,5)` | 25 | 16 | 78 | 24 |
| 10 | `(90,-9,10)` | 100 | 81 | 303 | 99 |

**Why direct representation is huge.** The rational map `x o [m]: E -> P^1`
has degree `2m^2` (`deg([m])*deg(x) = m^2*2`; also `E -> E` has degree `m^2`),
while the induced Lattes map on the `x`-line `P^1 -> P^1` has degree `m^2`
(it is `x([m]P)` expressed as a rational function of `x(P)`). Its
division-polynomial/Lattes data has `Theta(m^2)` coefficients: `psi_m` has
`(m^2-1)/2` (odd `m`) or `(m^2-4)/2` (even `m`) x-degree coefficients
before the `y` factor; the graph equations in `E x E` have bidegree/data size
`Theta(m^2)`; the divisor class itself has coefficient `a~m^2`. In the
product embedding the graph curve has degree `3(1+m^2)`. The `Theta(m^2)`
data-size conclusion is unaffected by the `2m^2` versus `m^2` distinction.

**Lifts and the balanced representative.** For `k in Z/n`, the rational
point set
```
Gamma_k(F_p) = {(P,[k]P): P in E(F_p)}
```
depends only on `k mod n`. Every integer lift `m = k+tn` gives an algebraic
curve `Gamma_m` over `F_p` with the **same** `n` rational graph points, but
with different degree `m^2` and different class over `Fbar_p` (e.g. on
`E11_13`, `k=12` and `m=-1` both give `{(P,-P)}`: `Gamma_{-1}` has class
`(2,2,-1)`, degree `6`, while positive lift `Gamma_12` has class
`(132,-11,12)`, degree `435`). The lowest-degree representative uses
`m_bal in [-n/2,n/2]`, and worst-case balanced `|m_bal| ~ n/2` gives degree
`~0.75 n^2`. Exact fixture table (`k_tgt`, balanced `m_bal`, class,
`deg_L`, worst `max_k deg_L`):

| fixture | `n` | `k_tgt` | `m_bal` | class(`m_bal`) | `deg_L(k_tgt)` | max over `k` `deg_L` |
|---|---:|---:|---:|---:|---:|---:|
| E11_13 | 13 | 4 | 4 | `(12,-3,4)` | 51 | 111 |
| E17_11 | 11 | 4 | 4 | `(12,-3,4)` | 51 | 78 |
| E23_31 | 31 | 4 | 4 | `(12,-3,4)` | 51 | 678 |
| T101 | 107 | 37 | 37 | `(1332,-36,37)` | 4110 | 8430 |
| T211 | 227 | 73 | 73 | `(5256,-72,73)` | 15990 | 38310 |

A low-degree graph (`|m_bal|` constant or small) is only the small-scalar /
BSGS regime. Generic `k` has no small-degree algebraic graph representative
with those rational points.

### 1.3 Line bundles, degrees and the `F1/F2` product-type divisors

For `C in |aF1+bF2|` (`a,b>=1`), `h^0=ab`, `C.F1=b`, `C.F2=a`; as a
correspondence its bidegree is `(b,a)` (degree `b` over first projection,
`a` over second). Note the toy's "class `(a,b)`" convention means coefficients
of `F1,F2` here, not projection bidegree.

At a non-origin point `(G,Q)`, the evaluation row on a tensor basis
`{f_i(P) g_j(Q)}` has length `ab`. Since `L(aO)` is base-point-free away
from `O` for `a>=2` and contains sections nonzero at `G!=O` also for `a=1`,
the evaluation functional is nonzero and has rank 1:
```
# curves in |aF1+bF2| through (G,Q) = (p^{ab-1}-1)/(p-1)   (ab>=2),
```
projective dimension `ab-2`. For `(a,b)=(1,1)` the unique divisor is
`F1+F2`, through `(G,Q)` iff `Q=O`. For plane-cubic projective bidegree
`(1,1)` (`L=O(3O) x O(3O)`, our `(a,b)=(3,3)`) `h^0=9`, projective dimension
7 through every point.

### 1.4 Frobenius graph and rank-4 NS lattice (marked theoretical)

All five fixtures are ordinary (`t=p+1-n` odd), so `E` is already CM over
`Fbar_p`: `End_{Fbar_p}(E)` has rank 2 and `NS(E x E)_{Fbar_p}` has rank 4.
Over `F_p`, `End_{F_p}(E)` also has rank 2 (generated by `1` and Frobenius
`pi`) and `NS(E x E)_{F_p}` has rank 4 (Tate); `W` is a rank-3 sublattice in
both cases, so there is no rank jump between `Fbar_p` and `F_p`. The graph
`Gamma_pi` of Frobenius has `deg(pi)=p`, fixed scheme `ker(pi-id)` of degree
`n`, `Gamma_pi^2=0`. Its `W`-projection solves `b+c=1`, `a+c=p`, `a+b=n`,
giving
```
(a,b,c) = ((2p-t)/2, 1-t/2, t/2),
```
which is half-integral since `t` is odd (values on fixtures: E11_13
`(11.5,1.5,-0.5)`, E17_11 `(13.5,-2.5,3.5)`, E23_31 `(26.5,4.5,-3.5)`,
T101 `(103.5,3.5,-2.5)`, T211 `(218.5,8.5,-7.5)`). The remaining orthogonal
component lies in the rank-1 complement of `W` in `NS(E x E)` (already
present over `Fbar_p` from the CM structure, represented over `F_p` by the
Frobenius/CM class); it depends only on `E` (`p,n`) and is fixed independently
of the secret `k`. It carries no scalar-`k` information.

---

## 2. Low-degree divisors/correspondences through `(G,Q)`: exact analysis

### 2.1 Single-point incidence does not constrain `k`

For each fixture and each class in
`(1,1),(1,2),(2,1),(2,2),(2,3),(3,2),(3,3),(4,4)`, the toy computes the exact
rank of the evaluation row at `(G,Q_k)` for **every** `k=1..n-1`. All ranks
are `[1]`; hence solution dimension `ab-1`, projective dimension `ab-2`, and
`all n` target scalars fit for `ab>=2`; `(1,1)` has only `k=0`. Representative
counts (`#curves thru point = (p^{ab-1}-1)/(p-1)`):

| fixture (`p,n`) | `(2,2)` `h0=4` | `(2,3)` `h0=6` | `(3,3)` `h0=9` | `(4,4)` `h0=16` | `#k!=0 fit` | `#all k fit` |
|---|---:|---:|---:|---:|---:|---:|
| E11_13 (`11,13`) | 133 | 16,105 | 21,435,888 | 417,724,816,941,565 | 12 | 13 |
| E17_11 (`17,11`) | 307 | 88,741 | 435,984,840 | 178,901,440,719,363,487 | 10 | 11 |
| E23_31 (`23,31`) | 553 | 292,561 | 3,559,590,240 | 12,119,783,430,199,602,073 | 30 | 31 |
| T101 (`101,107`) | 10,303 | 105,101,005 | 108,285,670,562,808 | 11,609,689,553,699,985,351,669,560,515 | 106 | 107 |
| T211 (`211,227`) | 44,733 | 1,991,558,105 | 18,708,559,420,905,488 | 348,351,379,512,634,183,049,620,961,282,565 | 226 | 227 |

`(1,2)` and `(2,1)` have `h^0=2`, exactly 1 curve through each `(G,Q_k)`; all
`n-1` nonzero targets plus `k=0` fit. Thus no incidence/existence test in any
fixed low-degree linear system excludes any `k != 0`; the condition is purely
a generic linear hyperplane depending on `Q_k`, and every `Q_k` gives one.

### 2.2 Fiber theorem: finite target points vs scalar `k`

Let `C in |aF1+bF2|`, `C` not containing the fiber `{G}xE`. Restricting
`L(aF1+bF2)` to `{G}xE` gives `O_E(bO)`, so
```
C cap ({G}xE) is a degree-b divisor in |bO| on E.
```
If `Q in C cap ({G}xE)`:
- `b=1`: the only divisor in `|O|` is `O`; so `Q=O` (i.e. `k=0`), unless `C`
  contains the whole fiber `{G}xE` (then every target is on `C`).
- `b=2`: every degree-2 divisor in `|2O|` is `Q+(-Q)` (since `P1+P2~2O`
  iff `P1+P2=O` in `E`). Thus the fiber points are exactly `{Q,-Q}` and the
  scalar target candidates are `{k,n-k}` (for odd prime `n`, `k!=0`).
- `b>=3`: `C cap ({G}xE)=Q+D_{b-1}` with residual `D_{b-1} in |bO-Q|`,
  a `(b-2)`-dimensional projective family; varying `C` moves the other
  points. For fixed explicit sections, rational fiber points are `<=b`
  points; label-aware counts can be 1, 2 or 3, but each returned object is a
  target **point**, not its discrete log.

Exact toy fibers (using `Q=Q_target` and horizontal sections; O excluded since
these functions have pole order `b` at O):

| fixture | class `(a,b)` / section | `b` | distinct rational fiber pts | label-aware k labels |
|---|---|---:|---:|---|
| E11_13 | `(1,2),(2,2)` / `x2-xQ` | 2 | 2 | `[4, 9]` |
| E11_13 | `(2,3),(3,3)` / `y2-yQ` | 3 | 3 | `[2, 4, 7]` |
| E17_11 | `(1,2),(2,2)` / `x2-xQ` | 2 | 2 | `[4, 7]` |
| E17_11 | `(2,3),(3,3)` / `y2-yQ` | 3 | 1 | `[4]` |
| E23_31 | `(1,2),(2,2)` / `x2-xQ` | 2 | 2 | `[4, 27]` |
| E23_31 | `(2,3),(3,3)` / `y2-yQ` | 3 | 2 | `[4, 29]` |
| T101 | `(1,2),(2,2)` / `x2-xQ` | 2 | 2 | `[37, 70]` |
| T101 | `(2,3),(3,3)` / `y2-yQ` | 3 | 1 | `[37]` |
| T211 | `(1,2),(2,2)` / `x2-xQ` | 2 | 2 | `[73, 154]` |
| T211 | `(2,3),(3,3)` / `y2-yQ` | 3 | 3 | `[73, 163, 218]` |

For `b=2` the labels are always `{k_tgt, n-k_tgt}`. For `b=3`, the cubic
`x^3+ax+b=y_Q^2` has `x_Q` as a root; its residual quadratic contributes 0
or 2 rational roots, or one double rational root (E23_31 has 2 distinct
points, one double, total degree 3). E17_11 and T101 have residual quadratic
irreducible over `F_p`, so the only rational fiber point is `Q` itself; the
label-aware count 1 merely spells out the already-known `Q`. Converting any
fiber point to `k` is ECDLP, and the curve was selected from `Q`, so no
scalar information is gained. This is the precise sense in which low-degree
data can restrict target points to finitely many (`<=b`) possibilities,
without determining `k`.

### 2.3 A fixed low-degree curve through `(G,Q)` vs graph intersections

Take `C` defined by section `1(x)(x2-xQ)` in `O(2O) x O(2O)`, class
`2F1+2F2`; its zero divisor is `2F1 + E x {Q} + E x {-Q}` (support
`F1 union E x {Q} union E x {-Q}`). Rational support intersection with
`Gamma_k`: `(O,O)` from `F1` always, plus for each `k!=0` the two points
`P=+-[k^{-1} k_tgt]G` on the horizontal fibers, because `[k]` is a bijection
on `E(F_p)`. Hence rational support counts are `3` for every `k=1..n-1` and
`1` for `k=0` on all fixtures. Geometric intersection:
```
C.Gamma_m = (2F1+2F2).Gamma_m = 2*1 + 2*m^2 = 2 + 2m^2.
```
Target values: E11_13/E17_11/E23_31 `34` vs rational `3`; T101 `2740` vs 3;
T211 `10660` vs 3. The quadratic geometric intersection `2+2m^2` would
determine `m` up to sign if observable, but rational points only see the
fixed small count; computing the geometric intersection requires the full
graph/division-polynomial/torsion data.

### 2.4 Product-type curves containing the graph: corrected criterion and minimum `h^0`

**Theorem (corrected; supersedes the false `a>=2m^2` claim).** Let `m>=1`. If
`D` is an effective divisor of class `aF1+bF2` containing `Gamma_m`, set
`x=a-m^2` and `y=b-1`. Then necessarily
```
x >= 1,   y >= 1,   xy >= m^2,
```
equivalently
```
a >= m^2+1,   b >= 2,   (a-m^2)(b-1) >= m^2.
```
Conversely, if `x,y` are positive integers with `xy>m^2`, then
`D=Gamma_m+R` is effective for `R=(x+m)F1+(y+m)F2-m Delta`: `R^2=2(xy-m^2)>0`
and `R.(F1+F2)=x+y>0`, so `R` lies in the positive cone and is ample, with
`h^0(R)=R^2/2=xy-m^2>0`. On the boundary `xy=m^2` some classes are effective
and some are not (examples below); the criterion is necessary in general and
sufficient in the strict case. Among all such `D`, the minimum `h^0` is
`4m^2`, attained uniquely at `(a,b)=(2m^2,2)`, i.e. `x=m^2,y=1`,
`R=Gamma_{-m}`, `D=Gamma_m union Gamma_{-m}` with equation `x(Q)=x([m]P)`.
The class `(2m^2,2)` is not the unique minimum class coordinatewise:
`(m^2+1,m^2+2)` minimizes `a`, `(m^2+m,m+1)` minimizes `a+b` (and
product-polarization degree), and `(2m^2,2)` minimizes `b` and `h^0`.

*Proof.* Write `R=D-Gamma_m=a_R F1+b_R F2+c_R Delta`. Comparing with
`[Gamma_m]=(m(m-1),1-m,m)` and `[D]=(a,b,0)` gives `c_R=-m`,
`x=a-m^2=a_R-m=R.F2` and `y=b-1=b_R+m=R.F1`; hence
`R=(x+m,y+m,-m)` and
```
R^2 = 2(xy-m^2),   R.Gamma_l = x + y l^2 + 2 m l.
```
An effective divisor on an abelian surface is nef (it has nonnegative
intersection with every curve; translations/adjunction give `R^2>=0`). Thus
`x=R.F2>=0`, `y=R.F1>=0`, and `R^2=2(xy-m^2)>=0`, so `xy>=m^2>0` forces
`x,y>=1`. This yields the bounds. The earlier proof's integer-`l` argument was
invalid: `R.Gamma_l>=0` for integer `l` does not imply a real discriminant
`<=0` (e.g. `2l^2+2l>=0` on `Z` has discriminant `4>0`), the step
`m+m^2/d>=m+m^2` was backwards for `d>=2`, and it omitted `R^2>=0`; nefness
above uses `R^2>=0` directly. Testing only `Gamma_l in W` is also insufficient
in principle because `NS(E x E)` has rank 4 for our ordinary curves (already
CM over `Fbar_p`), with `W` a rank-3 sublattice; nefness of `R` (with `R^2`
computed in `W`) avoids that gap.

For the converse, `R^2>0` and `R.(F1+F2)=x+y>0` place `R` in the positive
cone; on an abelian surface the ample cone equals the positive cone, so `R` is
ample. Riemann-Roch and vanishing give `h^0(R)=R^2/2=xy-m^2>0` (over `F_p` by
base change), so `|R|` contains an effective divisor and `D=Gamma_m+R` is
effective. For `h^0`, write
```
ab = (m^2+x)(1+y) = m^2 + (m^2 y + x) + xy
   >= m^2 + 2 sqrt(m^2 xy) + xy >= 4m^2,
```
using AM-GM on `m^2 y` and `x`; equality requires `xy=m^2` and `m^2 y=x`,
hence `x=m^2,y=1`, `(a,b)=(2m^2,2)`, `R=Gamma_{-m}`. On that boundary class
`D=Gamma_m union Gamma_{-m}` has `h^0=4m^2` and equation `x(Q)=x([m]P)`. ∎

**Counterexamples to the false old bounds and exact rank evidence.** The
claims `a>=2m^2` and containment failure for `m>sqrt(a/2)` fail for `m>=2`:

- `m=2`: `(a,b)=(5,5),(5,6),(6,3),(7,3)` all contain `Gamma_2`
  (`(x,y)=(1,4),(1,5),(2,2),(3,2)`); also `(8,2)` with `(x,y)=(4,1)` is the
  planted `Gamma_2 union Gamma_{-2}` class, not a minimum class. Exact rank
  tests at `k=2` (rows on `Gamma_2(F_p)`): on `E23_31/T101/T211`, `(5,5)`
  has `h^0=25`, `rank=24`, drop 1, residual `R=(3,6,-2)`, `R^2=0`; `(5,6)`
  has `h^0=30`, `rank=29`, drop 1, `R=(3,7,-2)`, `R^2=2`; `(6,3)` has
  `h^0=18`, `rank=16`, drop 2, `R=(4,4,-2)=2Gamma_{-1}`; `(7,3)` has
  `h^0=21`, `rank=19`, drop 2, `R=(5,4,-2)`, `R^2=4`. Negative control
  `(5,4)` has `(x,y)=(1,3)`, `xy=3<4`, full rank `20/20` (drop 0).
- `m=3`: `(10,10),(10,11),(12,4)` contain `Gamma_3`
  (`(x,y)=(1,9),(1,10),(3,3)`). On `T211` at `k=3`: `(10,10)` has
  `h^0=100`, `rank=99`, drop 1, `R=(4,12,-3)`, `R^2=0`; `(10,11)` has
  `h^0=110`, `rank=109`, drop 1, `R=(4,13,-3)`, `R^2=2`; `(12,4)` has
  `h^0=48`, `rank=45`, drop 3, `R=(6,6,-3)=3Gamma_{-1}`. Negative control
  `(10,9)` has `(x,y)=(1,8)`, `xy=8<9`, full rank `90/90` (drop 0). The same
  drops occur on `T101` for the feasible classes `(10,10)` (rank 99),
  `(12,4)` (rank 45), `(10,9)` (rank 90); `(10,11)` is uninformative on
  `T101` (`h^0=110>106` rows and `D.Gamma_3=109>106`). On `E23_31` all `m=3`
  classes have `h^0>=48>30` rows and are skipped; all `m=2` drops are
  confirmed on all three fixtures.

In each tested case `D.Gamma_m=a+b m^2` is less than the number of rational
graph rows `n-1`, so Bezout forces every curve in the kernel to contain
`Gamma_m`; the rank drop equals `h^0(O(R))` (`xy-m^2` for ample `R`, and `m`
for `R=m Gamma_{-1}`). The `Theta(m^2)` barrier is unchanged: low-degree test
classes have `a=O(1)`, hence containment requires
`m <= sqrt(a-1) = O(sqrt(a))`, so only small `m=O(1)` can occur.

### 2.5 Hecke correspondences and fixed isogenies

The standard modular Hecke correspondence `T_l` does **not** live in `E x E`:
it lives on a modular curve (or universal elliptic curve), and on a modular
curve `C x C` of genus `g>1` one has `Delta^2=2-2g != 0`, not the `E x E` Gram
matrix. It therefore cannot be assigned a class `(l+1)(F1+F2)` in `W`.
Moreover, `(l+1,l+1)` is the bidegree of `T_l` only for prime `l`: `l=1` is
the identity with bidegree `(1,1)`, and composite `l` have degree
`sigma_1(l)=sum_{d|l} d` (e.g. `sigma_1(10)=18`, `sigma_1(100)=217`), not
`l+1`. Separately, a product-type divisor in `E x E` with projection bidegree
`(d,d)` has class `d(F1+F2)` (`c=0`), `h^0=d^2`; this is just a `k`-blind
product-type linear system, unrelated to modular `T_l`. Hecke eigenvalues
depend on `l` and `E` (Frobenius), not on the discrete log `k`. Fixed isogeny
graphs `Gamma_phi` of degree `l` in `End(E)` (Frobenius `pi` of degree `p`;
CM endomorphisms since ordinary `E/F_p` is CM over `Fbar_p`) have
`k`-independent classes and sit in the full rank-4 NS lattice (with `W` rank
3). They provide no `Delta`-coefficient scalar signal. To match `Gamma_m`'s
second projection degree `m^2`, one needs degree/data `~m^2` (prime `l` with
`l+1~m^2`, or `sigma_1(l)~m^2`, or `deg(phi)~m^2`), i.e. `h^0~d^2~m^4`
coefficient slots for the product-type class `d(F1+F2)` (or `Theta(m^2)` for
an isogeny class/graph), far above polynomial-small data; at T101 `m=37`,
`m^2=1369`, `d~1370`, product-type `h^0~1.88e6`; at T211 `m=73`, `m^2=5329`,
`d~5330`, `h^0~2.84e7`. Low-degree Hecke data is public and `k`-blind.

---

## 3. Exact tiny computations (`correspondence_divisors_toy.py`)

### 3.1 Fixtures

All five curves are verified by exact point counting over `F_p`, primality of
`n`, curve membership, and `ord(G)=n`, `[k_tgt]G=Q_tgt`:

| fixture | `p` | `E: y^2=x^3+ax+b` | `n` | `G` | `k_tgt` | `Q_tgt` | `t=p+1-n` |
|---|---:|---|---:|---|---:|---|---:|
| E11_13 | 11 | `a=1,b=6` | 13 | `(2,4)` | 4 | `(10,9)` | -1 |
| E17_11 | 17 | `a=2,b=6` | 11 | `(1,3)` | 4 | `(11,13)` | 7 |
| E23_31 | 23 | `a=5,b=1` | 31 | `(0,1)` | 4 | `(22,8)` | -7 |
| T101 | 101 | `a=59,b=6` | 107 | `(78,4)` | 37 | `(28,28)` | -5 |
| T211 | 211 | `a=166,b=158` | 227 | `(155,121)` | 73 | `(79,79)` | -15 |

### 3.2 Graph invariants, rational intersections and zeta counts

- Exact class/intersection identities checked for all `m,l in [-8,8]`:
  `PASS=True` (class formula, `Gamma_m.F1=1`, `.F2=m^2`,
  `.Delta=(m-1)^2`, `Gamma_m^2=0`, `Gamma_m.Gamma_l=(m-l)^2`).
- Basis dimensions `h^0(a,b)=ab` checked for all used classes.
- Explicit index graph sets `Gamma_k(F_p)={(i,ki mod n)}` size `n` for all
  `k in Z/n`.
- Rational intersection counts verified for all `k`: `F1:1`; `F2:1` except
  `k=0` gives `n`; `Delta:n` iff `k=1` else `1`. All distinct-pair set
  intersections equal 1: all `78` pairs (E11_13), `55` (E17_11), `465`
  (E23_31) exactly; 2000 deterministic sampled pairs on T101 and T211 (formula
  exact); violations `0`.
- E11_13 full table confirms e.g. `k=12` balanced `m=-1`: algebraic
  `Gamma_{-1}.F2=1`, `.Delta=4`; rational counts `1,1`; positive lift
  `Gamma_12` has same 13 rational graph points, class `(132,-11,12)`.
- Zeta: `Gamma_m ~= E` over `F_p` via `pr1` [theoretical], so
  `#Gamma_m(F_{p^r})=#E(F_{p^r})` for all `m,r`. Exact direct `F_{p^2}`
  point counts implement `F_{p^2}` arithmetic for `p<=23` and match
  Frobenius formulas:

| fixture | `t` | `#E(F_p)` | `#E(F_{p^2})` formula | direct | `#E(F_{p^3})` formula |
|---|---:|---:|---:|---:|---:|
| E11_13 | -1 | 13 | 143 | 143 | 1300 |
| E17_11 | 7 | 11 | 275 | 275 | 4928 |
| E23_31 | -7 | 31 | 527 | 527 | 12028 |
| T101 | -5 | 107 | 10379 | skipped (`p>23`) | 1028912 |
| T211 | -15 | 227 | 44719 | skipped (`p>23`) | 9387812 |

### 3.3 Low-degree linear systems and graph detection controls

Linear-system table is in Sec. 2.1/output (all ranks `[1]`, all `n` targets
fit for `ab>=2`, `(1,1)` only `k=0`). Fiber table is in Sec. 2.2/output.
Deterministic curve `C` intersection table is in Sec. 2.3/output.

**Evaluation-rank detection controls.** For each graph point set (rows
`P!=O`, `n-1` rows) the toy computes exact rank of the evaluation matrix of
`|aF1+bF2|` over `F_p`. `rank<h^0` means a nonzero curve in that class
vanishes on all graph points. Informative classes have `h^0<=n-1`; E23_31's
`(18,2)` (`h^0=36>30` rows) is skipped as uninformative (rank<=rows always).
The multi-class rank-control section runs only on fixtures with `n>=31`
(E23_31, T101, T211); E11_13 (`n=13`, rows 12) and E17_11 (`n=11`, rows 10)
are explicitly skipped in the output (`n<31`), so the `5/5` random-permutation
statement applies to E23_31/T101/T211 only. The 2000 sampled pairs on T101/T211
are now drawn as distinct unordered `k!=l` pairs without replacement (exactly
2000 checked).

**Corrected containment counterexample ranks.** The toy tests the corrected
criterion classes on `Gamma_k` at `k=m` (rows `P!=O`) whenever `h^0<=rows`
and `D.Gamma_m=a+b m^2<rows`, so Bezout forces containment:
- `m=2`, all of E23_31/T101/T211: `(5,5),(5,6),(6,3),(7,3)` drop rank by
  `1,1,2,2` (e.g. `(5,5)`: `h^0=25`, rank `24`, residual `(3,6,-2)`), while
  negative control `(5,4)` has `xy=3<4` and full rank `20/20`.
- `m=3`: on T211, `(10,10),(10,11),(12,4)` drop by `1,1,3` (`(12,4)` drop 3
  equals `h^0(O(3Gamma_{-1}))`), negative control `(10,9)` full rank `90/90`;
  on T101, feasible `(10,10),(12,4)` drop by `1,3` and `(10,9)` is full rank
  (`(10,11)` skipped: `h^0=110>106` and `D.Gamma_3=109>106`); on E23_31 all
  `m=3` classes are skipped (`h^0>=48>30` rows).

- **E23_31 (`n=31`, rows 30; all `k=1..30` tested)**:
  - `(2,2) h0=4`: detected `[(1,3),(30,3)]`, full rank for 28 k.
  - `(2,3) h0=6`: `[(1,5),(30,5)]`; `(3,3) h0=9`: `[(1,6),(30,6)]`;
    `(2,4) h0=8`: `[(1,6),(30,6)]`.
  - `(8,2) h0=16`: detected `[(1,10),(2,15),(29,15),(30,10)]` (i.e. `+-1`
    inherited, plus exact `+-2` drop by 1), full rank for 26 k.
  - Random permutation graphs (5, seed fixed): full rank `5/5` in every class.
- **T101 (`n=107`, rows 106; 9 selected targets `{1,2,3,5,37,53,104,105,106}`)**:
  - `(2,2)`: detected `(1,3),(106,3)` (`+-1`); full 7/9 targets.
  - `(2,3)`: `(1,5),(106,5)`; `(3,3)`: `(1,6),(106,6)`; `(2,4)`:
    `(1,6),(106,6)`.
  - `(8,2) h0=16`: `(1,10),(2,15),(105,15),(106,10)` (`+-1,+-2`); full 5/9.
  - `(18,2) h0=36`: `(1,20),(2,26),(3,35),(104,35),(105,26),(106,20)`
    (`+-1,+-2,+-3`; `+-3` drops rank by 1); full 3/9 (generic targets
    `5,37,53`).
  - Random permutation graphs: full rank `5/5` in all six classes (ranks
    `4,6,9,8,16,36`).
- **T211 (`n=227`, rows 226; 9 selected targets `{1,2,3,5,73,113,224,225,226}`)**:
  identical detection pattern with `n-1=226`, `n-2=225`, `n-3=224`;
  `(2,2)` `(1,3),(226,3)`; `(8,2)` `(1,10),(2,15),(225,15),(226,10)`;
  `(18,2)` `(1,20),(2,26),(3,35),(224,35),(225,26),(226,20)`; full counts
  `7,7,7,7,5,3`; random permutation graphs full rank `5/5` in all classes.

These planted controls confirm containment of the planted graphs (`Gamma_{+-1}`
via `x1=x2` in `(2,2)`; `Gamma_{+-2}` via `x(Q)=x([2]P)` in `(8,2)`;
`Gamma_{+-3}` in `(18,2)`), while generic targets and random permutation
graphs are indistinguishable from full-rank random data. They do **not** prove
minimality of `(8,2)` or `(18,2)` for `Gamma_{+-2}`, `Gamma_{+-3}`: the
corrected counterexample classes above contain the same graphs with smaller
`a` (and smaller `a+b`); `(2m^2,2)` is only the unique minimum-`h^0` class.
**The rank test uses the full graph point set and is a diagnostic control,
not an algorithm**; testing a candidate `m` directly by `[m]G=Q` is just BSGS
in the small-scalar regime.

### 3.4 Hecke table (corrected wording)

The standard modular Hecke correspondence `T_l` is not a divisor in `E x E`;
its bidegree is `(d_l,d_l)` where `d_l=l+1` for prime `l`, `d_1=1` (identity),
and `d_l=sigma_1(l)=sum_{d|l} d` for composite `l` (`sigma_1(10)=18`,
`sigma_1(100)=217`). It cannot be assigned a class in `W` of `E x E`. The toy
separately tabulates the product-type `E x E` class `d_l(F1+F2)` (`h^0=d_l^2`)
as a `k`-blind comparison object:

| `l` | `sigma_1(l)` | modular `T_l` bidegree | product-type `E x E` class | `h^0=d^2` | status |
|---:|---:|---:|---|---:|---|
| 1 | 1 | `(1,1)` | `(1,1,0)` | 1 | identity |
| 2 | 3 | `(3,3)` | `(3,3,0)` | 9 | prime: `l+1` |
| 3 | 4 | `(4,4)` | `(4,4,0)` | 16 | prime: `l+1` |
| 5 | 6 | `(6,6)` | `(6,6,0)` | 36 | prime: `l+1` |
| 10 | 18 | `(18,18)` | `(18,18,0)` | 324 | composite: `sigma_1` |
| 100 | 217 | `(217,217)` | `(217,217,0)` | 47,089 | composite: `sigma_1` |

At T101/T211 matching `m^2=1369/5329` in a product-type class needs
`d~1370/5330` and `h^0~1.88e6/2.84e7` (output).

---

## 4. Cost accounting and stopping decision

Let `B=n^{1/3}`; any candidate mechanism would need total
`C_build+C_eval <= B^{1+o(1)}` in the workspace accounting discipline.

| object / operation | exact size / cost | carries `k`? |
|---|---|---|
| Linear system `|aF1+bF2|` eval at `(G,Q)` | `O(ab)` field ops; kernel `O(ab^3)` or `O(ab)` for one row; `(p^{ab-1}-1)/(p-1)` curves through point | **No**: rank 1 for all `k`; all `n` targets fit for `ab>=2` |
| Fiber `C cap ({G}xE)` for explicit `C` | degree-`b` polynomial factor over `F_p`, `poly(b,log p)` | only `<=b` target **points**; scalar conversion = ECDLP; curve chosen from `Q` |
| Graph class/divisor data `[Gamma_m]` | coefficients `(m(m-1),1-m,m)`, `Theta(m^2)` integers; worst balanced `Theta(n^2)` | class mod `n` gives `m`, but constructing/measuring it needs graph/equation data |
| Graph equation / division polynomial / Lattes map | `Theta(m^2)` coefficients (`psi_m` pole degree `m^2-1`; `x o [m]: E->P^1` degree `2m^2`, induced Lattes map on the `x`-line degree `m^2`) | exact graph representation |
| Product polarization degree `L.Gamma_m` | `3(1+m^2)` | geometric degree, invisible rationally |
| Product-type curve containing `Gamma_m` | criterion `a>=m^2+1, b>=2, (a-m^2)(b-1)>=m^2`; minimum `h^0=4m^2` uniquely at `(2m^2,2)`; smaller-`a` effective classes exist e.g. `(m^2+1,m^2+2)` | containment needs `m<=sqrt(a-1)`, small-`m` only for fixed `a`; `h^0>=4m^2=Theta(m^2)` barrier |
| Full graph enumeration `{(P,[k]P)}` | `Theta(n)` point ops + memory (orbit table) | gives all graph points; full orbit enumeration is excluded (`Omega(n) >> B^{1+o}`) |
| Modular Hecke `T_l` / product-type comparison | `T_l` not in `E x E`: bidegree `(l+1,l+1)` for prime `l`, `(1,1)` for `l=1`, `(sigma_1(l),sigma_1(l))` composite; product-type `E x E` class `d(F1+F2)`, `h^0=d^2`, `k`-blind | **No**; matching `m^2` costs `d~m^2`, `h^0~m^4` in a product-type class (`Theta(m^2)` data worst `Theta(n^2)`) |
| Fixed isogeny/Frobenius graphs | `k`-independent NS classes; full rank-4 NS lattice (over `Fbar_p` and `F_p`) fixed by `(p,n)` | **No** |

Exact rank/evaluation toy costs were `0.974 s` internal / `1.039 s` wall total
on five fixtures including exhaustive `n`-point orbit tables, all `k` graph
sets, exact linear algebra, counterexample containment controls and `F_{p^2}`
point counts; these diagnostics confirm the formulas but themselves use
`Theta(n)` orbit data.

**Stopping rule triggered (Idea 9).** Low-degree divisor/correspondence data
through `(G,Q)` gives:
1. only generic linear single-point conditions (every `k != 0` fits; family
   dimension grows with `ab`);
2. finite fiber target sets of size `<=b`, with `b=2` only `{Q,-Q}` and no
   scalar extraction (converting points to scalars is ECDLP; label-aware
   counts are circular);
3. quadratic geometric intersection numbers that cannot be measured from
   rational points because distinct graphs meet rationally only at `O`;
4. exact containment/representation thresholds `Theta(m^2)` (or full
   `Theta(n)` graph enumeration), far above `B^{1+o(1)}`.

Close Idea 9. **No `O(n^(1/3))`, sub-rho, cryptographic-scale, or practical
ECDLP claim is made.**

---

## 5. Caveats

- Finite-fixture exact diagnostics only (five prime-order curves `n<=227`);
  the divisor-class/containment/fiber formulas are general algebraic-geometry
  statements, marked `[theoretical]` where not machine-checked; all numerical
  tables are exact finite-field computations in `correspondence_divisors_output.txt`.
  The corrected containment criterion and its counterexample rank drops are
  checked exactly on E23_31/T101/T211 (Sec. 2.4, 3.3).
- Exhaustive orbit tables and graph point sets are used for diagnostics;
  label-aware k-lists in the fiber table are circular (they use the orbit
  table) and are reported only to count candidates, not as recovery.
- E23_31's `(18,2)` rank test is skipped because `h^0=36>rows=30`; all `m=3`
  counterexample classes are skipped on E23_31 (`h^0>=48>30`), and `(10,11)`
  is skipped on T101 (`h^0=110>106`, `D.Gamma_3=109>106`). The multi-class
  rank-control section skips E11_13 and E17_11 (`n<31`), so its random
  permutation `5/5` controls cover only E23_31/T101/T211. The 2000 sampled
  pair checks on T101/T211 are distinct unordered `k!=l` pairs drawn without
  replacement. E23_31 `y2-yQ` fiber has 2 distinct rational points, one double
  root of the cubic (degree 3 with multiplicity), which is why distinct count
  2 <= b=3.
- For ordinary `E/F_p` the curve is already CM over `Fbar_p`
  (`End_{Fbar_p}(E)` rank 2), so `NS(E x E)` has rank 4 over both `Fbar_p` and
  `F_p`, with `W` a rank-3 sublattice; the rank-4 statement uses Deuring over
  `Fbar_p` and Tate over `F_p`. The half-integral `W`-projection of
  `Gamma_pi` reflects `det G=2`. The toy's `(a,b)` labels denote coefficients
  of `F1,F2`, not projection bidegree `(b+c,a+c)`.
- The Hecke discussion is corrected: modular `T_l` is not a divisor in
  `E x E` and has bidegree `(l+1,l+1)` for prime `l`, `(1,1)` for `l=1`, and
  `(sigma_1(l),sigma_1(l))` for composite `l`; product-type classes
  `d(F1+F2)` in `E x E` are a separate `k`-blind comparison object. Fixed
  isogeny graphs in `End(E)` are `k`-independent; no Hecke construction is
  claimed to solve ECDLP.
- Corrected after independent audit (`CORRESPONDENCE_DIVISORS_AUDIT.md`); see
  `CORRESPONDENCE_DIVISORS_FIX_NOTE.md` for the repair summary. The
  negative/stop verdict for Idea 9 stands. No `O(n^(1/3))`, sub-rho, or
  practical ECDLP claim is made.

## Audit note (`CORRESPONDENCE_DIVISORS_FIX_AUDIT.md`, fix adequate; minor corrections)

Verified corrected containment criterion/necessity/sufficiency/boundary/unique
minimum h0=4m^2 at(2m^2,2)/AM-GM/x(Q)=x([m]P); fresh runs466 lines byte-identical
mod runtime0.757-0.802s; independent reimplementation all m2/m3 drops/controls/
ranks; Bezout skip conditions; NS rank4/W3; degrees; Hecke table; sampling/skip
notes; negative stands. Minor remaining:
1. "Minimum a=m^2+1 at(m^2+1,m^2+2)" misses effective(m^2+1,m^2+1) boundary
   transpose of Gamma_-m (m2 (5,5) row); (2m^2,2) minimizes b=2 only non-uniquely.
2. Option calls (8,2)/(18,2) not a minimum class/minimality not proved, though
   they are unique minimum-h0 classes m2,3; "smaller a+b" false for every listed
   counterexample (10,11 a+b21>18,2=20;5,5 ties8,2 at10).
3. Sec2.4 says boundary some classes not effective without example; soften or
   supply.
4. Log Sec242 lacks inline superseded pointer (Sec275); script docstring cites234
   instead242. No O(n^(1/3))/ECDLP claim.
