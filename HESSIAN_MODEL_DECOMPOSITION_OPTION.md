# Hessian cubic model `X^3+Y^3+Z^3=3dXYZ`: group law, decomposition algebra, conversion and family obstruction

Date: 16 Dec 2026. Idea 4 of `FRESH_20_RESEARCH_IDEAS_20261216.md`; representation context from `EDWARDS_CHAIN_TOY.md`, `PROJECTIVE_EDWARDS_CIRCUIT_TOY.md`, `SEMAEV_DIRECT_VS_CHAIN_TOY.md`, `SYMMETRIZED_SEMAEV_TOY.md`, `CIRCUIT_ALGEBRAIC_OPTION.md`, and `RESEARCH_LOG.md` Sec. 234.

Code: `hessian_model_decomposition_toy.py` · output: `hessian_model_decomposition_output.txt` (deterministic, captured runtime 1.39 s, <2 min limit, all F4 runs completed within their 8 s limit).

**Verdict: negative for any asymptotic/degree gain.** The Hessian chord-tangent law is exact and cheap on its own family, but:
- over `F_p` every Hessian curve has rational 3-torsion (`3 | #H`, and `9 | #H` when `p ≡ 1 mod 3`), so no ordinary prime-order curve (`n>3`) has a Hessian model over `F_p`;
- over `F_{p^2}` only a restricted Frobenius class (`Frob_p=-I` on `E[3]`, equivalently `psi_3` splitting `[1,1,1,1]`) becomes Hessian directly; other classes require a 3-isogeny quotient or higher extension (T101 needs `F_{101^8}`);
- in its natural invariant coordinate `u=(X+Y)/Z`, the Hessian summation-polynomial analog `H3` has 20 terms/total degree 5 generically vs Weierstrass `S3`'s 13 terms/degree 4, but with target fixed both are 9 terms/degree 4, and the direct `m=3` polynomial `H4` has **exactly the same** 125 terms / total degree 12 / degree 4 per variable as Weierstrass `S4` (it is a Möbius-cleared transform of `S4`);
- exact toy F4 solve sizes/times are equal within small constant factors; a few extra chain intermediate roots and extension/conversion costs are model-specific penalties.
No sub-rho, `O(n^(1/3))`, or ECDLP claim is made. Stopping rule triggered.

---

## 1. Hessian curve, chord-tangent group law, 3-torsion

Let `k` be a field with `char k != 3`, and

```
H_d : F(X,Y,Z) = X^3 + Y^3 + Z^3 - 3 d X Y Z = 0.
```

`H_d` is smooth iff `d^3 != 1`. The point `O=(1:-1:0)` is on `H_d`, and since `XYZ=0` is equivalent to flex on `H_d` (`det Hess(F)=216(1-d^3)XYZ` on the curve), `O` is a flex with tangent `X+Y+dZ=0`. Use `O` as the group identity and the chord-tangent law: for `P,Q`, let `R` be the third intersection of line `PQ` with `H_d` (tangent at `P` if `P=Q`); then `P+Q=-R`.

**Inversion.** The line through `O` and `P=(X:Y:Z)` meets `H_d` again at `(Y:X:Z)`, hence

```
-P = (Y : X : Z)        (coordinate swap, no negation or inversion).
```

**Explicit addition (distinct `P,Q`, not opposite).** Put

```
ℓ(P,Q) = X1^2 X2 + Y1^2 Y2 + Z1^2 Z2
         - d (X2 Y1 Z1 + X1 Y2 Z1 + X1 Y1 Z2).
```

On the line `P + t Q`, homogeneity gives `F(P+tQ) = 3 t [ ℓ(P,Q) + t ℓ(Q,P) ]` because `F(P)=F(Q)=0`. Thus the third intersection is `R = ℓ(Q,P) P - ℓ(P,Q) Q`, and with negation,

```
P+Q = ( R_Y : R_X : R_Z ),
R_X = ℓ(Q,P) X1 - ℓ(P,Q) X2,
R_Y = ℓ(Q,P) Y1 - ℓ(P,Q) Y2,
R_Z = ℓ(Q,P) Z1 - ℓ(P,Q) Z2.
```

Each coordinate expands to 6 monomials (bidegree `(2,2)`, total degree 4), with no field inversion; `O` and `Q=-P` are handled separately. `ℓ(P,Q)` is the polar form `(1/3) dF_P(Q)`.

**Doubling.** The tangent polar at `P` gives the degree-4 formula

```
2P = ( Y(Z^3-X^3) : X(Y^3-Z^3) : Z(X^3-Y^3) ).
```

For `P=(1:0:-1)`, `2P=(0:1:-1)=-P`; for `P=O`, `2O=O`.

**Flexes / 3-torsion.** The 9 geometric flexes are the points with `XYZ=0`; they form `H_d[3] ≅ (Z/3)^2` relative to `O`. Over any field, `O`, `(1:0:-1)` and `(0:1:-1)` are rational flexes, and `(1:0:-1)` has order 3, so `H_d(k)` always contains a rational cyclic subgroup of order 3. If `p ≡ 1 mod 3`, the cube roots of unity lie in `F_p`, all 9 flexes are `F_p`-rational, and `(Z/3)^2 ⊂ H_d(F_p)`. If `p ≡ 2 mod 3`, only 3 flexes are `F_p`-rational.

**Exact toy verification (`hessian_model_decomposition_output.txt` Sec. 2).**
- `H_0/F_11`, `#=12`: every point on curve; closure, identity/inverse, doubling formula, commutativity, and **all 12³ = 1728 associativity triples** pass; order histogram `{1:1, 2:1, 3:2, 4:2, 6:2, 12:4}`.
- `p=13,d=0` (`#=9`) and `p=31,d=3` (`#=27`) each have 9 rational flexes (1 identity + 8 order-3 points).
- `p=11,d=0` (`#=12`) and `p=59,d=2` (`#=69`) each have 3 rational flexes (1 identity + 2 order-3).
- `H_2/F_59`: `#=69=3·23`, generator `G=(1:29:20)` of order 23; exhaustive associativity on all `23^3` subgroup triples and a deterministic 300-triple full-group sample pass.

---

## 2. Family restriction, `j`-map, conversion, and when prime-order curves can map to Hessian

### 2.1 `j`-invariant and conversion

Eliminating `d` gives the Hessian `j`-invariant

```
j(H_d) = 27 d^3 (d^3+8)^3 / (d^3-1)^3.
```

The map `d -> j` has degree 12 over an algebraic closure (degree 4 in `t=d^3`, then a cube root), so it is dominant/surjective over `\bar k`, but over `F_p` a given `j` need not have an `F_p`-rational `d`. For example `#j(H_d)(F_101)=50` and the T101 prime-order curve `y^2=x^3+59x+6` (`#E=107`, `j=36`) has `j(E)` outside the image.

An explicit `F_p`-rational conversion exists whenever `d∈F_p`:

```
A = 12(d^3-1),      D0 = X + Y + d Z,
a_W = -27 d (d^3+8),    b_W = 54(d^6 - 20 d^3 - 8),
```

so that `H_d` is isomorphic to the short Weierstrass curve `y^2 = x^3 + a_W x + b_W`, via

```
(X_s : Y_s : W) = ( A Z - 9 d^2 D0  :  3 A (X - Y)  :  D0 ).
```

`O=(1:-1:0)` maps to `(0:1:0)`, the point at infinity. Conversely, for affine short Weierstrass `(x,y)` (`W≠0`):

```
x' = (x + 9 d^2)/A,   y' = y/(3A),
(X:Y:Z) = ( 1 - d x' + y'  :  1 - d x' - y'  :  2 x' ).
```

The code verifies both directions on all 69 points of `H_2/F_59` (short model `y^2=x^3+21x+48`). Per-point conversion is a constant number of field operations, but it is an isomorphism only within the `F_p`-Hessian family; it is not a gain over just using Weierstrass. The degree-2 quotient coordinate naturally attached to `O` is

```
u = (X+Y)/Z = 1/x' - d = A/(x+9d^2) - d,
x_s = A/(u+d) - 9 d^2,
```

so `u` is a Möbius transform of the short Weierstrass `x`-coordinate; `u` is invariant under `P -> -P`, its fiber is `{P,-P}`, and `u=-d` is the branch value at `O` (no affine point has `u=-d`, since substituting in the cubic gives `4(1-d^3)≠0`).

### 2.2 Obstruction over `F_p`

Every Hessian over `F_p` has `3 | #H_d(F_p)`, and `9 | #H_d(F_p)` when `p≡1 mod3`. Hence:

> **No elliptic curve over `F_p` with prime order `n>3` (and no rational 3-torsion) is `F_p`-isomorphic to a Hessian curve.** Also no `F_p`-isogeny can map it to a Hessian curve, because an `F_p`-isogeny preserves `#E(F_p)=n` while a Hessian over `F_p` has order divisible by 3.

Scan of all 1110 smooth `d` across primes `5≤p≤101`: zero violations of `3|#H`, zero violations of `9|#H` for `p≡1 mod3`, zero prime full orders `>3`.

### 2.3 Extension / isogeny cases

Over `F_{p^2}`, `p^2≡1 mod3`, so every Hessian `H_d` has all 9 flexes rational and `9 | #H_d(F_{p^2})`. Let `E/F_p` have prime order `n>3` (`E(F_p)[3]=0`), trace `a=p+1-n`, and `#E(F_{p^2}) = n(2p+2-n)`. The following classification uses the factor pattern of the 3-division polynomial `psi_3(x)=3x^4+6a x^2+12b x-a^2` over `F_p` (and `F_{p^2}`):

| `psi_3` factor degrees | Frobenius on `E[3]` | Minimal direct Hessian extension / workaround | Toy example |
|---|---|---|---|
| `[1,1,1,1]` (splits completely over `F_p`) | `Frob_p=-I` (scalar; charpoly `(T+1)^2`, semisimple) | Full `E[3]` rational over `F_{p^2}`; `E` itself is isomorphic to a Hessian `H_d` over `F_{p^2}` (level-3 structure rational). If `j(E)` is already in the `F_p` Hessian `j`-image, `d∈F_p` and the isomorphism is a quadratic twist scaling by `sqrt(ns)∈F_{p^2}`. | `p=31`, `E:y^2=x^3+3x+11`, `#E=37`, `j=30`; `H_3/F_31` has `#=27=3^3`, `j=30`; `d∈F_p`, explicit `F_{31^2}` map below. |
| `[1,3]` | `Frob_p=-I+N` unipotent `N≠0` | Not full `E[3]` over `F_{p^2}`; over `F_{p^2}`, `Frob_{p^2}=I+N`, unique invariant line (defined over `F_p`). The quotient by this rational 3-isogeny has `Frob=-I` and is Hessian over `F_{p^2}`; `E` itself has full `E[3]` only over `F_{p^6}`. | `p=13`, `E:y^2=x^3+4x+1`, `#=19`; `p=7`, `#=7`. |
| `[4]` irreducible | `Frob_p` order 8 in `GL_2(F_3)` (charpoly `T^2-T+2`) | `Frob^4=-I`, `Frob^8=I`; x-coordinates of `E[3]` lie in `F_{p^4}`, full points/level structure only over `F_{p^8}`. No invariant line over `F_{p^2}`, so no `F_{p^2}` 3-isogeny shortcut. | T101 (`p=101`, `#=107`, trace `-5`): `psi_3` irreducible quartic over `F_101`; direct Hessian over `F_{101^8}` (8× field dimension). |

Thus the answer to “can a prime-order curve with no rational 3-torsion map to Hessian?” is:
- **not over `F_p`** (not even after an `F_p`-isogeny, by order preservation);
- **over `F_{p^2}` directly only for the scalar `Frob_p=-I` / split-`psi_3` class** (equivalently a quadratic twist of an `F_p`-Hessian, or a more general `F_{p^2}`-Hessian with `d∈F_{p^2}`);
- **for the unipotent `[1,3]` class, a rational 3-isogeny quotient is needed** before the Hessian model over `F_{p^2}`;
- **for the irreducible `[4]` class such as T101, full Hessian structure requires `F_{p^8}`** (in general the minimal extension is governed by the order of Frobenius in `GL_2(F_3)`).

**Explicit extension toy (`p=31`, `F_{31^2}=\F_{31}[w]/(w^2-3)`).** `H_3/F_{31}` has short Weierstrass `y^2=x^3+17x+9` and order 27; `E:y^2=x^3+3x+11` has prime order 37. With `u=3w` (`u^2=27`, `u^3=19w`), the twist scaling `X_H=u^2 x_E`, `Y_H=u^3 y_E` maps every one of the 37 `E(F_{31})` points to the Hessian `H_3(F_{31^2})` via the inverse conversion above. The code verifies all curve equations in `F_{31^2}`, `ord(H_G)=37`, the group homomorphism on all `37^2=1369` pairs, and a 300-triple associativity sample. `H3` evaluated in `F_{31^2}` matches brute signed-sum truth on all 4 ordered `m=2,B=2` pairs. In this quadratic-twist subcase (`d_H=3∈F_p`), even the subgroup `u`-values lie in `F_p` (all 18 orbits have zero `w` component), so the `x`-only equations descend to `F_p`; the actual Hessian points (`w`-components), full projective group law, and twist isomorphism still require `F_{p^2}`. Generically `d∈F_{p^2}\F_p` and all coordinates are genuine `F_{p^2}` pairs. Either way, field arithmetic costs at least a factor 2 in dimension (4 base multiplications per `F_{p^2}` multiply, plus base inversion), and splitting an `F_{p^2}` system over `F_p` doubles variable/equation count.

---

## 3. Point-decomposition relation / Hessian summation-polynomial analog

Use the degree-2 invariant coordinate `u=(X+Y)/Z`. For affine `Z=1`, setting `U=X+Y=u`, `W=X-Y=w` gives the projective linear change `(X:Y:Z) -> (U:W:Z)` and the cubic

```
3(U + d Z) W^2 + U^3 - 3 d U^2 Z + 4 Z^3 = 0.
```

On `Z=1`, `X=(u+w)/2`, `Y=(u-w)/2`; negation is `w -> -w`. The collinearity determinant of three affine points `(X_i,Y_i,1)` equals `(1/2)` times the determinant of `(u_i,w_i,1)`, so chord-tangent relations are exactly plane-cubic collinearity in `(u,w)` too. The short-Weierstrass coordinate is `x_s = A/(u+d) - 9d^2` as above.

**Hessian `H3`.** Define

```
H3(u1,u2,u3) = c_d · (u1+d)^2 (u2+d)^2 (u3+d)^2
               · S3( A/(u1+d)-9d^2, A/(u2+d)-9d^2, A/(u3+d)-9d^2 ; a_W,b_W ),
```

where `c_d` is a nonzero rational scalar; equivalently `H3=0` iff there exist signs/points in the three `u`-orbits that are collinear, i.e. `±P1 ± P2 ± P3 = O`. It is symmetric in `u1,u2,u3`. The direct `m=3` analog is

```
H4(u1,u2,u3,T) = Res_s( H3(u1,u2,s), H3(s,u3,T) ).
```

**Exact degree/term counts (integer arithmetic, output Sec. 1).**

| polynomial | vars | terms | total degree | degree per var |
|---|---:|---:|---:|---|
| Weierstrass `S3` generic | 3 | 13 | 4 | 2,2,2 |
| `S3` with target `T` fixed | 2 | 9 | 4 | 2,2 |
| Hessian `H3` generic | 3 | **20** | **5** | 2,2,2 |
| `H3` with target `T` fixed | 2 | **9** | **4** | 2,2 |
| Weierstrass `S4` with `T` fixed | 3 | 125 | 12 | 4,4,4 |
| Hessian `H4` with `T` fixed | 3 | **125** | **12** | 4,4,4 |

Key consequences:
- **`m=2` (fixed target): identical support counts** (`9` monomials, total degree 4, degree 2 per variable); generic 3-variable `H3` is slightly larger (`20` terms/degree 5 vs `13`/degree 4) solely because of the Möbius shift/denominator clearing, with the same per-variable degree 2.
- **`m=3` direct: identical counts** (`125` terms, total degree 12, degree 4 per variable). `H4` is just `∏(u_i+d)^4 (T+d)^4` times `S4` after the Möbius substitution; no new monomial support or degree is gained.
- **`m=3` chain:** Weierstrass `S3(x1,x2,s)` has 13 terms/degree 4 and `S3(s,x3,T)` has 9/degree 4; Hessian `H3(u1,u2,s)` has 20/degree 5 and `H3(s,u3,T)` has 9/degree 4. Only the intermediate equation is modestly larger, and H4 expansion merges back to the same 125-term support.

**Exact toy decomposition check (`H_2/F_59`, `n=23`).** Factor base orbits use random distinct `u`-values from the 11 subgroup `±`-orbits. `H3`/`H4` zero tests match brute signed-sum truth on **all ordered tuples**:

| `m` | `B` | `S` (u-values) | target `T` | ordered tuples | zero iff truth | zeros | unreachable `T_u=0` zeros |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 2 | `[2,38]` | 39 | 4 | 4/4 | 1 | 0 |
| 3 | 2 | `[2,38]` | 41 | 8 | 8/8 | 3 | 0 |
| 2 | 3 | `[36,41,50]` | 41 | 9 | 9/9 | 2 | 0 |
| 3 | 3 | `[36,41,50]` | 34 | 27 | 27/27 | 9 | 0 |

Controls include repeated-orbit tuples, all sign combinations, and targets from outside the prime-order subgroup (`u=0`, no solutions). Mod-`p` term counts can drop by accidental coefficient cancellation (e.g. 116/122 or 119/125 for different target values over `F_59`), but the degree bounds and generic integer counts above are stable.

---

## 4. Complexity / F4 comparison vs Weierstrass and Edwards

Same curve/subgroup/targets on `H_2/F_59` (`p=59`, `n=23`), with the short-Weierstrass `x`-coordinates of the same `±`-orbits used for the Weierstrass baseline (`S_x = A/(s+d)-9d^2`). Sparse F4-style solver from `f4_chain_scaling_toy.py`, 8 s limit; all runs completed (no timeouts):

| system (`m,B`) | vars/eqs | eq degrees / terms (H vs W where applicable) | qdim | basis | rows | maxcols | time |
|---|---:|---|---:|---:|---:|---:|---:|
| W direct `(2,2)` | 2/3 | `[4,2,2]/[9,3,3]` | 2 | 5 | 12 | 9 | 0.001 s |
| H direct `(2,2)` | 2/3 | identical counts | 2 | 5 | 12 | 9 | 0.001 s |
| W direct `(3,2)` | 3/4 | `[12,2,2,2]/[116,3,3,3]` | 3 | 9 | 36 | 116 | 0.009 s |
| H direct `(3,2)` | 3/4 | `[12,2,2,2]/[122,3,3,3]` | 3 | 9 | 36 | 122 | 0.009 s |
| W chain `(3,2)` | 4/5 | `[4,4,2,2,2]/[13,9,3,3,3]` | 3 | 21 | 118 | 59 | 0.016 s |
| H chain `(3,2)` | 4/5 | `[5,4,2,2,2]/[20,9,3,3,3]` | 3 | 21 | 118 | 60 | 0.019 s |
| W direct `(3,3)` | 3/4 | `[12,3,3,3]/[119,4,4,4]` | 10 | 21 | 108 | 119 | 0.044 s |
| H direct `(3,3)` | 3/4 | `[12,3,3,3]/[125,4,4,4]` | 10 | 21 | 108 | 125 | 0.055 s |
| W chain `(3,3)` | 4/5 | `[4,4,3,3,3]/[13,9,4,4,4]` | 12 | 38 | 206 | 101 | 0.154 s |
| H chain `(3,3)` | 4/5 | `[5,4,3,3,3]/[20,9,4,4,4]` | 15 | 43 | 234 | 114 | 0.279 s |

Non-reachable controls: W/H direct systems (`m=2,3`, `B=2`, target outside subgroup) both return `unit=True` in 0.000–0.020 s.

Observations:
- Direct x-only systems have **identical** variable/equation counts, degree profiles and essentially identical F4 sizes/times; `m=3,B=3` H direct is 125 vs 119 terms and 0.055 vs 0.044 s, a constant factor.
- Hessian chain at `m=3,B=3` has `qdim=15` vs W `qdim=12` and rows/cols/basis/time about 1.1–1.8× larger. The extra intermediate roots are consistent with the denominator-cleared `H3` chain admitting spurious solutions on the pole hyperplane `s=-d` (e.g. when `u3=T` or `u1=u2`); the direct `H4` system is exact and has the same `qdim=10` as W. Saturating by `s+d` (or avoiding the pole value) removes this model-specific overhead in principle but adds no degree gain.
- **Projective Hessian chain proxy (sizing only, not F4-solved):** fixing factor points `Z_i=1`, an exact projective chain uses `5m-6` variables and `4m-3` equations (`m=2`: 4 vars/5 eqs; `m=3`: 9 vars/9 eqs); equations are curve cubics (4 terms), `L_S(X+Y)` degree `B`, and collinearity determinants (degree 3, 6 terms), max degree `max(3,B)`. Dense monomial proxy at max degree: `C(4+3,3)=35` for `m=2,B=2/3`; `C(9+3,3)=220` for `m=3,B=2/3`. This is much smaller than the projective Edwards quadratic circuit (32 vars/33 eqs, m=3 timeout >30 s in `PROJECTIVE_EDWARDS_CIRCUIT_TOY.md`) and comparable to the affine complete-Edwards chain (8 vars/9 eqs degree ≤5), but still worse than the Weierstrass x-only chain (4 vars/5 eqs). A bare collinearity determinant has a diagonal/tangency extraneous component when two points coincide unless saturated or split; the x-only `H3`/`H4` systems avoid it and are the exact benchmark used above.

Thus the Hessian model offers no degree reduction, no solution-count reduction, and no elimination scaling gain; it only shuffles the Möbius coordinate and adds conversion/family restrictions.

---

## 5. Accounting, controls, stopping rule

- **Realistic full pipeline cost not run:** this is a local exact toy for decomposition systems only; no relation collection, linear algebra, or full ECDLP is run. Generic baselines remain rho `n^(1/2)` and MITM `n^(2/3)`; no preprocessing tradeoff is claimed.
- **Costs included:** curve/subgroup enumeration, exact Hessian group law, exhaustive/controlled associativity checks, conversion correctness, all 1110 smooth `d` family scans, exact decomposition truth checks, F4 rows/columns/basis/times with an 8 s limit, and extension conversion/group homomorphism checks in `F_{31^2}`.
- **Controls:** exhaustive small prime `p=11` full group; exhaustive `n=23` subgroup; non-reachable target outside subgroup gives `unit=True` and zero polynomial roots; repeated `u`-orbits and all signs included in truth matching; extension homomorphism checked on all 1369 pairs.
- **Family / extension costs:** `F_p` Hessian impossible for prime order `n>3`; `F_{p^2}` costs at least 2× field dimension plus twist/conversion, with `[1,3]` needing a 3-isogeny and `[4]` needing `F_{p^8}` (8× dimension). Even in the favorable quadratic-twist `F_p^2` case, `x`-only equations can descend to `F_p` but actual points/group law remain in `F_{p^2}`; no net algebraic advantage over the original Weierstrass curve.
- **Stopping rule:** model-specific/constant-factor representation change only; no degree or monomial-support gain in the fixed-target direct decomposition polynomial; no sub-`B^3` single-target solver; no `O(n^(1/3))` or ECDLP claim. **Stop and record as negative/exhausted for this idea.**

Files:
- `HESSIAN_MODEL_DECOMPOSITION_OPTION.md` (this report)
- `hessian_model_decomposition_toy.py` (deterministic exact toy; `python -B hessian_model_decomposition_toy.py`)
- `hessian_model_decomposition_output.txt` (captured output; runtime ~1.4 s)

## Audit note (`HESSIAN_MODEL_DECOMPOSITION_AUDIT.md`, negative/constant-factor verdict holds)

Rerun identical non-timing1.13-1.16s vs1.387; verified Hessian law/inversion/
6-term addition/doubling/flex/3-torsion/order divisibility1110 d scan/j-map/
conversion/u/poly counts S3 13/4 vs H3 20/5,fixed-target9/4,S4/H4 125/12; F31^2
track/T101 F101^8/F4 sizes. Corrections:
1. "[1,3] quotient" claim false generally: p7 E:y2=x3+3 #=13,psi3=[1,3] has
   #E(F49)=39 not divisible9, no F49-isogenous Hessian model; quotient stays
   unipotent, F_{7^6} needed. Report examples(13,4,1),(7,3,5) favorable subcase.
2. Missing [2,2] class: p7 E:y2=x3+x+1 #=5 trace3 Frob order4,F^2=-I needs F_{7^4}
   (4x extension).
3. Report F4 timings mismatch captured output (e.g. H chain m3B3 .279 vs.423).
4. Output line144/script1432 aH=(16,0),bH=(29,0) wrong; correct aH=(17,0),
   bH=(9,0).
5. Domain char k !=3 must !=2,3; extension-cost claim overstated for descended
   x-only twist subcase; minor max_terms/determinant sign/s=-d wording. No
   O(n^(1/3))/ECDLP claim.
