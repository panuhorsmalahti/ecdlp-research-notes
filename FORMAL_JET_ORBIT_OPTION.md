# Finite-field formal-group jets at O along a rational orbit (Idea 10)

Exact toy study, no p-adic lifting.

- Code: `formal_jet_orbit_toy.py`
- Output: `formal_jet_orbit_output.txt` (TOTAL RUNTIME 0.338 s, Python 3.13.14, seed 20261216)
- Scope: small exact fixtures only (T101, T211, and an F_7 denominator control). No ECDLP or `O(n^(1/3))` claim is made.

## Verdict

**Negative for scalar extraction; stopping rule triggered.** The formal group law at `O` is a local Taylor expansion depending only on `(a,b)`. The parameter `t=-x/y` is a local uniformizer at `O` but a **degree-3 global map**, not a birational coordinate, so the formal logarithm/group law is not a global rational change of variables. Nevertheless:

1. Substituting a nonzero finite-field value `t(P)` into the infinite formal series is not a valid formal operation; the truncated law `F_M(t_P,s)` differs from the actual rational translation jet `t(P+X(s))` from `s`-degree 1 onward.
2. The actual translation jet at `P=kG` is an explicit rational function of `(x_P,y_P)`; its scalar-indexed sequences have the same generic Berlekamp–Massey complexity `ceil(L/2)` as `x_k,y_k,t_k`.
3. In the **multiplier variable** `m`, the coefficients of `[m]_F(t) mod t^{M+1}` are low-degree polynomials in `m mod p` (planted low-complexity recurrence, BM `<= M+1`), but `m` is the secret scalar and these jets are not observable from `Q=kG`; evaluating the truncated jet at a fixed point does not reproduce `t(mG)`.
4. The formal logarithm fails at degree `p` when `M >= p` (division by `p`); `F` still exists as an integral formal group law reduced mod `p`, and `[p]_F(t)` begins in degree `p` for ordinary curves.
5. No nonzero low-degree polynomial relation between `k mod p` and `t_k` of total degree `<= 10` was found (exact rank test, matching random-label controls).

## 1. Formalization

### 1.1 Parameter `t=-x/y`

Let `E/F_p: y^2 = x^3 + a x + b`, `p>3`, discriminant nonzero, and `O` the point at infinity. Put

```
t = -x/y  in F_p(E).
```

At `O`, `x` has pole order 2, `y` pole order 3, and `t` has a simple zero, so `t` is a local uniformizer at `O`. Writing `s=t^2` and

```
x(t) = t^{-2} u(s),    y(t) = -t^{-3} u(s),
```

the curve equation is equivalent to

```
u^3 - u^2 + a u s^2 + b s^3 = 0,    u(0)=1,
```

which has a unique solution `u(s) in Z[a,b][[s]]` recursively (the coefficient of `u_n` is 1). Its first terms are `u=1 - a s^2 - b s^3 - a^2 s^4 - ...`, hence

```
x(t) = t^{-2} - a t^2 - b t^4 - a^2 t^6 - ...,
y(t) = -t^{-3} + a t + b t^3 + a^2 t^5 + ...
```

**Degree and non-injectivity of `t`.** On `E`, `t=0` at `O` and at the two points with `x=0` (which exist over `F_p` iff `b` is a nonzero square), and `t` has simple poles at the three 2-torsion points `y=0`. Thus `t` has degree 3 and generically three preimages; it is *not* a global coordinate and does not recover `(x,y)`.

The prompt's statement “`t(P)` for finite points is nonzero” is not true in general, and **fails on T101**: `b=6` is a square mod 101 and `t(kG)=0` at the finite orbit indices `k=3,104` (as well as at `O`). On T211, `b=158` is a non-square, so `t_k != 0` for `k=1..n-1`. On both prime-order orbits, `t_k` collides (max fiber size 3): T101 has 65 distinct `t`-values on 106 points (61 colliding pairs); T211 has 146 distinct values on 226 points (120 colliding pairs). Thus `t_k` alone is not even injective on the orbit, let alone scalar-revealing.

### 1.2 Formal group law and formal logarithm

The addition map `(P,Q) -> P+Q` sends a formal neighborhood of `(O,O)` to one of `O`. Its expansion in `t1=t(P)`, `t2=t(Q)` is a formal group law

```
F(t1,t2) = t(P+Q)  in F_p[[t1,t2]].
```

Because `t` is a local parameter, `F` exists for every short Weierstrass curve and its coefficients are polynomials in `a,b` (no dependence on `G,n,k,Q`). Since `t(-P)=-t(P)`, `F(t,-t)=0`, `F(t1,0)=t1`, `F(0,t2)=t2`, `F` is symmetric, and only odd total degrees occur; the first nonlinear terms have total degree 5 and are proportional to `a`. On T101/T211 we find (mod `t^17`):

```
T101: F_5 terms: 84 t1^4 t2 + 67 t1^3 t2^2 + 67 t1^2 t2^3 + 84 t1 t2^4
      (84 = -2a, 67 = -4a mod 101; 54 nonzero bivariate coefficients in total degree <=16)
T211: F_5 terms: 90 t1^4 t2 + 180 t1^3 t2^2 + 180 t1^2 t2^3 + 90 t1 t2^4
      (54 nonzero bivariate coefficients in total degree <=16)
```

The invariant differential and formal logarithm are

```
omega = dx/(2y) = (1 - s u_s/u) dt = (1 + 2a t^4 + 3b t^6 + ...) dt,
L(t) = integral omega = t + (2a/5) t^5 + (3b/7) t^7 + ...  .
```

Over `F_p` the coefficients of `L` require dividing by every odd `k <= M` with nonzero `omega_{k-1}`. Thus:

- **`M < p`**: all `1,3,...,M` are invertible in `F_p`; `L` exists mod `t^{M+1}`, the reversion `E=L^{-1}` exists, and
  ```
  F(t1,t2) = E(L(t1)+L(t2))  mod total degree M,    [m]_F(t) = E(m L(t)) mod t^{M+1},
  L(F(t1,t2)) = L(t1)+L(t2).
  ```
- **`M >= p`**: when `omega_{p-1} != 0` (ordinary curve / nonzero Hasse invariant), the term `t^p/p` cannot be integrated in `F_p[[t]]`, so no formal logarithm exists past degree `p-1`. The integral formal group law `F` itself has integral coefficients; we computed it over Q using exact `Fraction` arithmetic and reduced mod `p`.

### 1.3 Torsion, multiples, and the meaning of “jets at `kG`”

Formal properties verified exactly (see Section 2):

- `[m]_F(t)` has only odd powers, linear coefficient `m mod p`; `[m+p]_F(t) = [m]_F(t) mod t^{M+1}` when `M < p`.
- In characteristic `p`, `[p]_F(t) in F_p[[t^p]]` (Frobenius/Verschiebung), so `[p]_F(t) = 0 mod t^{M+1}` when `M < p`; its first nonzero degree is `p` for an ordinary curve (height 1).
- `[n]_F(t)` for the curve order `n` is **not** zero as a formal series when `p` does not divide `n`: its linear coefficient is `n mod p` (`6` for T101, `16` for T211) and higher odd coefficients are nonzero. This is consistent with `[n]P=O` for every rational point `P`: the rational orbit points are global zeros of the map `[n]` (degree `n^2`), but `[n]` is etale of local degree 1 at `O`; the jet at `O` is not a function evaluated on the whole orbit.
- For an anomalous curve with `n=p`, the linear coefficient `p mod p` vanishes and `[n]_F` starts at `t^p` instead; that is the formal-group shadow used by the p-adic Smart/SSSA lift, which requires lifting to `Z/p^2` (previous `PADIC_LIFT_SMART_TOY.md`). Without lifting there is no `p`-adic digit or linearization at finite points.
- For a finite point `P=kG` (`P != O`), the meaningful local jet at `O` is the **translation germ**
  ```
  J_P(s) = t(P + X(s)) in F_p[[s]],   s=t(X),
  ```
  i.e. the Taylor expansion at `X=O` of the rational map `X -> t(P+X)`. It is computed exactly from the rational chord-tangent formulas using the Laurent series `x(s),y(s)`. Its constant term is `J_P(0)=t(P)`, and it satisfies `J_{-P}(s)=-J_P(-s)` because `t(-R)=-t(R)`.

**Truncated formal evaluation is not evaluation of the germ.** Because `F(t1,t2)` is an infinite series in `t1` and `t2`, substituting `t1=t_P in F_p^*` is not defined in the formal power-series ring (the coefficient of each `s^r` is an infinite sum in `F_p`). Choosing a total-degree cutoff `M` gives a polynomial `F_M(t_P,s)`, which is an artifact of the cutoff: dropping terms `t_P^i s^r` with `i+r>M` changes the answer. For all tested finite points, `F_M(t_P,s)` matches the actual rational translation jet only in constant term `r=0`; at `r=1` it mismatches every point. Similarly `[m]_F,M(t_G)` and `F_M(t_P,t_Q)` are not `t(mG)` and `t(P+Q)`.

### 1.4 What the formal law can and cannot expose

- **Not a global rational change of variables.** `t` has degree 3, so `t(P+Q)` is not a rational function of `t(P),t(Q)`, and `L(t)` is not a rational function on `E`. The truncation `L_M(t)` is only a polynomial in `t` valid as a formal identity near `O`; it does not globally linearize addition.
- **Not new data beyond coordinates along the orbit.** Every actual translation jet coefficient `j_{k,r}=[s^r]J_{kG}(s)` is a rational function of `P=kG`, i.e. of `(x_k,y_k)`. So is every truncated-log polynomial `L_M(t_k)` and every truncated-`F` coefficient `[s^r]F_M(t_k,s)` (a polynomial in `t_k=-x_k/y_k`). These are alternative rational observables on the same coordinates, not additional independent information.
- **What would leak the scalar.** If one had the actual formal jet `[k]_F(t) mod t^{M+1}`, its linear coefficient is already `k mod p`; its `t^j` coefficient is a polynomial in `k mod p` of degree at most `j` (only odd `j`). The target point `Q=kG` exposes `t_Q` only as a single field element, not the jet of `[k]_F`; converting `Q` into that jet is the DLP itself. The truncated jet evaluated at a fixed nonzero scalar `t_G` is a polynomial in the multiplier `m mod p` of degree `<= M-1` (observed BM `16` for `M=16`), explaining the planted low-complexity recurrence, but it is not equal to `t(mG)` and is not observable from `Q`.
- **Pole-degree/rationality constraints.** `t` has total pole degree 3 (three simple poles at 2-torsion); `t_k` sequences therefore fall under the existing coordinate-recurrence divisor bound with `R=3` (and `L_M(t_k)` has pole degree at most `3M` at 2-torsion for fixed `M`). This only gives a linear-in-`L` lower bound for linear recurrences, and empirically BM is the generic `ceil(L/2)`, matching `x_k,y_k`. No smaller-complexity linear recurrence appears in either the actual jets or the truncated-log/polynomial observables.

## 2. Exact toy: implementation and algebraic checks

The script uses only exact integer/`Fraction` arithmetic and standard-library Python. For T101 and T211 it verifies `p`, `n` prime, discriminant, point count `#E(F_p)=n`, `G` on curve, `[n]G=O`, `[k]G=Q`, and all orbit points distinct. It then computes `x(t),y(t)` through `t^56`, solves/checks `omega` two ways (`u` formula vs Laurent `dx/(2y)`), builds `L,E,F` mod total degree `M=16`, and checks all identities:

| Check | T101 | T211 |
|---|---|---|
| `y^2=x^3+ax+b` for local series mod `t^51` | True | True |
| `omega = dx/(2y)` from `u` matches Laurent series | True | True |
| `L` exists through degree 16 (`p>M`, no denominator failures) | True | True |
| `L` odd, `L[1]=1`, `L(E(s))=s`, `E(L(t))=t` mod `t^17` | True | True |
| `F(0,0)=0`, axes `F(t,0)=t`, `F(0,t)=t`, symmetric | True | True |
| Associativity `F(F(x,y),z)=F(x,F(y,z))` mod total degree 16 | True | True |
| Inverse `F(t,-t)=0`; `iota(t)=-t` equals `E(-L(t))` | True | True |
| Log homomorphism `L(F)=L(t1)+L(t2)` mod total degree 16 | True | True |
| `[m]_F` by iterating `F` equals `E(m L(t))` for selected `m=1..21,p-1,p,p+1,n-1,n` | True | True |
| Direct rational group-law Laurent series `[m]_F` equals iterated `F` for `m=2..7` | True | True |
| `[m]_F` only odd powers; `t`-coefficient `= m mod p`; `[p]_F=0 mod t^17`; `[m+p]_F=[m]_F mod t^17` (m=1..5) | True | True |
| `[n]_F` linear coefficient `n mod p` nonzero (`6`/`16`), series nonzero | True | True |
| Actual translation jets `J_k(s)` through `s^16`: constant term `=t_k` for all orbit `k` | 106/106 | 226/226 |
| Negation symmetry `J_{-P}(s)=-J_P(-s)` coefficientwise | True | True |

Additional exact control over `F_7` (`p=7,a=1,b=6,#E=11` prime, `M=9 >= p`):

- `omega = 1 + 2 t^4 + 4 t^6 + 6 t^8 mod 7`; integration fails at degree `7` because coefficient `4` is nonzero and cannot be divided by `7`.
- Exact `Fraction` computation of `L,E,F` through degree 9 yields only integer coefficients (`18` coefficients, zero non-integers), reducing mod 7 to an associative symmetric `F` with axes and `F(t,-t)=0` (all True).
- `[7]_F(t) = 4 t^7 mod t^10` (only degree 7 nonzero, ordinary height 1); `[14]_F = t^7 mod t^10`; `[49]_F = 0 mod t^10` (leading degree 49 > 9); `[m+7]_F - [m]_F = 4 t^7 mod t^10` for `m=1,2,3` (agrees through degree 6, differs at degree 7); `[m]_F` linear coefficient `= m mod 7` for `m=1..6`.
- `[11]_F` has linear coefficient `4 = 11 mod 7`, nonzero series, and `[11]_F,M(t_G)=5 != t(11G)=0`.

## 3. Exact results: truncated formal data vs rational orbit

### 3.1 Truncated law / truncated log tests

| Test (all exact over `F_p`) | T101 | T211 |
|---|---|---|
| `[m]_F,M(t_G)` vs actual `t(mG)`, `m=1..n-1` | matches **2/106** (`m=1,35`) | matches **2/226** (`m=1,120`) |
| `[n]_F,M(t_G)` vs actual `t(nG)=0` | 34 vs 0 (False) | 132 vs 0 (False) |
| `L_M(t_{mk}) == m L_M(t_k)`, `m=2` | 2/106 equal (104 failures) | 2/226 equal (224 failures) |
| `m=3` | 0/106 | 4/226 |
| `m=5` | 0/106 | 2/226 |
| `F_M(t_P,t_Q)` vs actual `t(P+Q)`, `20x20` sampled orbit pairs | matches **2/400** | matches **0/400** |

The sparse matches are accidental collisions in `F_p`, not structural identities (`m=1` is the identity axis; `m=35` etc. are chance matches).

For each orbit point, the actual translation jet coefficients `j_{k,r}` (from rational `t(P+X(s))`) versus the truncated `F_M(t_k,s)` coefficients match per `s`-degree `r=0..16` as:

```
T101: [106, 0, 4, 0, 2, 0, 0, 4, 2, 6, 0, 0, 2, 2, 0, 2, 0]   total 130/1802
T211: [226, 0, 0, 0, 2, 2, 4, 2, 2, 0, 0, 2, 2, 2, 0, 0, 0]   total 244/3842
```

Only `r=0` matches all points; the first mismatch is always `r=1`.

### 3.2 Berlekamp–Massey complexity along the orbit

Prefix length `L=(n-1)//2` (`L=53` for T101, `113` for T211; generic random complexity `ceil(L/2)=27,57`).

| Sequence over `k=1..L` | T101 `L=53` | T211 `L=113` |
|---|---|---|
| `x_k` | 27 | 57 |
| `y_k` | 27 | 57 |
| `t_k=-x_k/y_k` | 27 | 57 |
| Actual translation jet coefficients `j_{k,r}`, `r=0..16` | all 27 | all 57 |
| Truncated `F_M(t_k,s)` coefficients `[s^r]`, `r=0..14` | all 27 | all 57 |
| Same, `r=15,16` | 0 (identically zero polynomials because `F` has only odd total degree) | 0 |
| Truncated log polynomial `L_d(t_k)`, `d=1,5,7,9,16` | `27,27,27,26,27` | `57,57,57,57,57` |
| Shuffled `t_k` labels control | 27 | 57 |
| 5 uniform random sequences, length `L` | `[27,27,27,27,27]` | `[57,57,57,57,57]` |

Planted controls at the same lengths: geometric (order 1) -> `1`; explicit order-3 recurrence -> `3`; polynomial `k^4` -> `5`; the (unobservable) scalar sequence `k mod p` -> `2`. Thus the BM implementation detects low complexity, and no orbit observable built from actual jets or truncated log polynomials has smaller complexity than `x_k,y_k`.

### 3.3 Multiplier-index formal jets (planted polynomial recurrence)

For the multiplier variable `m=1..L` (not orbit coordinates), compute `[m]_F(t)` mod `t^17` from iterating `F` (and confirm against `E(m L(t))`):

```
d([t^j][m]_F(t)) for j=1..16:
  j:   1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16
  d:   2  0  0  0  6  0  8  0 10  0 12  0 14  0 16  0
d([m]_F,M(t_G)) as a sequence in m=1..L: 16  (both fixtures)
coeffs periodic under m -> m+p mod p (checked m=1..5): True
```

These are planted low-complexity recurrences: `[t^j][m]_F` is a polynomial in `m mod p` of degree at most `j` (even `j` vanish by oddness), and `[m]_F,M(t_G)` is a polynomial of degree at most `M-1=15` (BM `16`, bounded by `M+1=17`). This is consistent with the formal group structure, but the low complexity is in the unknown scalar `m`, not in the public scalar-indexed orbit coordinates; the truncated polynomial does not equal `t(mG)`.

### 3.4 Low-degree algebraic relation search `(m=k mod p, t=t_k)`

Exact rank over `F_p` of monomials `m^a t^b` with `a+b <= D` on all orbit points (`106` rows for T101, `226` for T211), with a random-label control replacing `m` by uniform random values in `F_p`:

| `D` | monomials | rank actual (T101) | rank random (T101) | rank actual (T211) | rank random (T211) |
|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 3 | 3 |
| 2 | 6 | 6 | 6 | 6 | 6 |
| 3 | 10 | 10 | 10 | 10 | 10 |
| 4 | 15 | 15 | 15 | 15 | 15 |
| 5 | 21 | 21 | 21 | 21 | 21 |
| 6 | 28 | 28 | 28 | 28 | 28 |
| 8 | 45 | 45 | 45 | 45 | 45 |
| 10 | 66 | 66 | 66 | 66 | 66 |

No nonzero polynomial relation of total degree `<=10` exists on the orbit points (full column rank, defect 0), matching the random-label controls. This does not rule out arbitrary high-degree relations (the degree-`n-1` interpolation always exists), merely low-degree algebraic constraints of the kind that could give a sublinear scalar extraction.

## 4. Cost accounting, preprocessing, memory

- **Orbit generation/preprocessing (toy-only):** `O(n)` elliptic additions, `O(n log p)` bit operations with affine inversions (or `O(n)` projective point ops); `O(n)` memory if storing points and `t_k`. For `n ~ p` this is exponential in the input size `log p` and is *not* claimed as an ECDLP preprocessing algorithm.
- **Point evaluation:** `t(P)=-x/y`, `[m]P`, and rational pair addition cost `O(1)` field operations/inversions (`O(log m)` group ops for `[m]P`). In the toy, point counting for fixture verification is `O(p log p)` and is explicitly toy-only.
- **Actual translation jet `J_P(s)` to order `M`:** exact Laurent chord-tangent uses `O(M^2)` field operations per point (univariate series multiplication/inversion naively `O(M^2)`); all orbit jets cost `O(n M^2)` time and `O(M)` memory per point if streamed, `O(nM)` if stored as in the script.
- **Formal-series preprocessing (curve-only, independent of orbit):** `x(t),y(t),u` coefficient solve is `O(M^3)` in this naive implementation (small dense convolution loop); univariate series add/mul/inv are `O(M^2)`, reversion in this naive implementation is `O(M^4)` (would be `O(M^2)` with Newton iteration); dense total-degree-`M` bivariate `F` has `O(M^2)` coefficients, `O(M^2)` memory and `O(M^4)` naive multiplication cost (`O(M^3)`-`O(M^4)` in checks). With `M=16`, the entire script (both fixtures, all checks, controls, small-field Fraction control) runs in **0.338 s**, far below the 2-minute cap.
- **Berlekamp–Massey:** `O(L^2)` field ops and `O(L)` memory per sequence; about `3(M+1)+...` sequences per fixture, total `O(M L^2)` field ops (for `L=53/113`, negligible). Relation rank tests: `O(n * (D+1)^2 * D)` with `D=10` and `n<=226`, trivial.
- **No hidden large tables / lifting:** no p-adic lift, no relation collection, no ECDLP search, no `O(n^(1/3))` algorithm is implemented or claimed. All reported timings are for exact toys.

## 5. Stopping rule, proved vs empirical, limitations

**Stopping rule triggered.**

- Formal law is independent of the orbit and depends only on `(a,b)`.
- The natural jet observables along the orbit are rational coordinate functions (`t_k`, translation jets) with generic BM complexity `L/2` (`27/57`) equal to `x_k,y_k`; no smaller-complexity family appeared (the lone `26` vs `27` for the T101 degree-9 log polynomial prefix is a finite-prefix fluctuation, while all translation-jet sequences and all T211 observables are `27/57`).
- The only low-complexity recurrences found are in the **multiplier** `m` (`[t^j][m]_F` polynomial in `m mod p`, BM `<= M+1`), which is the unknown secret and is not observable from `Q=kG`; the naive truncated evaluation `[m]_F,M(t_G)` and truncated log linearization do not match the rational orbit values.
- Denominators of the formal logarithm fail at degree `p` for the `F_7` control; the integral `F` survives, with `[p]_F` starting in degree `p`, but no finite-field linearization of the rational orbit follows.
- No low-degree algebraic relation between `k mod p` and `t_k` appeared (degree `<=10`, exact rank test), and controls (planted recurrence, scalar-index `k mod p`, shuffled/random labels) behave as expected.

**Proved / exact algebraic facts:**

- `t=-x/y` is a local uniformizer at `O` of global degree 3, with zeros at `O` and at the `x=0` points when `b` is a nonzero square, and simple poles at the three 2-torsion points `y=0` (for `b != 0`).
- `x(t),y(t),omega,L,E,F` identities tested above are exact formal identities in `F_p[[t]]`/`F_p[[t1,t2]]` (and exact over Q for the `F_7` integral lift).
- `[m]_F` odd, linear coefficient `m mod p`, `[p]_F in F_p[[t^p]]`, polynomial-in-`m` coefficient degree bound, and formal-log denominator obstruction at `p` are standard formal-group facts confirmed by the exact computations.
- Translation jets `J_P(s)` are rational functions of `P` (chord-tangent computation); `J_{-P}(s)=-J_P(-s)`.

**Empirical finite results:**

- Exact counts and fiber/collision data for T101/T211, BM values on prefixes `L=53,113`, translation-jet vs truncated-`F` match counts, relation ranks, and all small-field checks. These are finite-instance computations, not a general impossibility proof.

**Not ruled out / open:**

- Non-formal, global, or lift-based methods (e.g. p-adic Smart/SSSA on anomalous curves; Idea 20 p-adic digits; higher-dimensional correspondences; nonlinear EDS/Somos-type relations; other local parameters or large `M`); the relation search only covers total degree `<=10`, and BM only finite prefixes `L=53/113`. No `O(n^(1/3))` or ECDLP breakthrough is claimed.

## Audit note (`FORMAL_JET_ORBIT_AUDIT.md`, negative verdict stands)

Rerun deterministic0.344/0.425s vs.338; verified uniformizer/degree3 collisions/
finite zeros T101 k3,104,fibers65/106,146/226; u,x(t),y(t),omega,L,E,F and54
coeff matches/direct rational law/translation jets130/1802,244/3842/BM27,57,
multiplierBM16, full rank degree10, F7 [7]=4t^7,[14]=t^7,[49]=0 modt10,[11]eval5.
Corrections:
- Only F integral in F7 lift; L,E have fractions.
- Degree3 claim needs b!=0 (b0 degree drops2).
- "Only constant term matches" overstates sporadic higher-degree accidental matches.
- T101 L9 BM26<27 contradicts blanket "no smaller complexity" wording.
- degree-n-1 interpolation parenthetical inaccurate: dimension count forces relation
  by D14 T101/D20 T211; k modp not injective n>p.
- periodicity check range m1..5 but code checks1..6. No O(n^(1/3))/ECDLP claim.
