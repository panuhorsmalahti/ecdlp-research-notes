# Genus-2 bielliptic split and Prym-to-E transfer obstruction toy

Code: `prym_genus2_split_toy.py` · output: `prym_genus2_split_output.txt`

## Construction and question

For `E: y²=g(x)=x³+ax+b` over `F_p` and a point `P1=(x1,y1)∈E(F_p)`
(`P1=G` in the fixtures), the genus-2 curve

```
C:  Y² = g(x1 + W²) = (x1+W²)³ + a(x1+W²) + b          (monic degree 6)
```

has two elliptic quotients over `F_p`:

```
E :  y² = g(x),                       x = x1 + W²,  y = Y,
E':  v² = u · g(x1 + u),              u = W²,       v = W·Y.
```

`Jac(C)` is `(2,2)`-isogenous over `F_p` to `E × E'`; `E'` is the Prym
variety of the double cover `C→E`.

**Question tested:** when `E(F_p)` has prime order `n` (so no Pohlig–Hellman
or generic subexponential gain on `E`), can a target `Q∈E(F_p)` be transferred
homomorphically to the Prym `E'`—especially when `E'(F_p)` has smooth order
where DLP is easy? Equivalently, is there a nonzero group homomorphism
`E(F_p)→E'(F_p)`?

We verify the split at the level of exact point counts via the genus-2 zeta
function and then test the obstruction.

## Exact point-count checks (no genus-2 Jacobian arithmetic)

For a genus-2 curve over `F_p`, let `N1=#C(F_p)`, `N2=#C(F_{p²})`, and
`e1=p+1−N1`, `e2=(e1²−(p²+1−N2))/2`.  Then

```
#Jac(C)(F_p) = 1 − e1 + e2 − p·e1 + p².
```

We count `C(F_p)` and `C(F_{p²})` directly by scanning all coordinates and
testing quadratic residuosity (`(q−1)/2` exponentiation), and count `E'(F_p)`
directly by scanning `u∈F_p`.  Both `C` and `E'` have two points at infinity
(monic square leading coefficient), included below.

| fixture | p | a | b | n=#E | x1 | #C(Fp) affine / total N1 | #E'(Fp) affine / total n' | factorization n' | #C(Fp²) affine / total N2 | e1 | e2 | #Jac(C) | n·n' | match |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:--:|
| T101 | 101 | 59 | 6 | 107 | 78 | 114 / 116 | 109 / 111 | 3·37 | 10498 / 10500 | −14 | 247 | 11877 | 11877 | yes |
| T211 | 211 | 166 | 158 | 227 | 155 | 222 / 224 | 207 / 209 | 11·19 | 45130 / 45132 | −12 | 377 | 47443 | 47443 | yes |

Pseudorandom controls (deterministic seeds `20261215+p`): for each fixture we
drew 3 further `x`-coordinates of points on `E` (uniform `x∈F_p` with `g(x)`
a square) and repeated the exact counts.  All 6 satisfied
`#Jac(C)=n·n'`, and all had `gcd(n,n')=1`:

| fixture | controls `(x1, n', #Jac=n·n', gcd(n,n'))` |
|---|---|
| T101 | `(44, 87, True, 1)`, `(9, 99, True, 1)`, `(57, 99, True, 1)` |
| T211 | `(202, 225, True, 1)`, `(105, 217, True, 1)`, `(149, 217, True, 1)` |

The order equality is consistent with the standard `(2,2)`-isogeny
`Jac(C) ~ E × E'` (it is an order-level check, not an explicit construction
of the isogeny in this script; the earlier genus-2 cover toy verified the
pullback homomorphism and split-divisor relations explicitly).

## Obstruction: no homomorphic Prym transfer

In both fixtures `E(F_p)` has prime order `n`, while `E'(F_p)` has order `n'`
with `gcd(n,n')=1` (also true for the random `x1` controls).

- Any group homomorphism `ψ: E(F_p)→E'(F_p)` has image of order dividing
  `|E(F_p)|=n` and `|E'(F_p)|=n'`, hence dividing `gcd(n,n')=1`; therefore
  `ψ=0` (and likewise in the reverse direction).  The factorization
  `Jac(C)~E×E'` gives no nonzero projection from the `E` factor to the Prym
  `E'` factor: any composition `E(F_p)→Jac(C)(F_p)→E'(F_p)` of group
  homomorphisms is zero.  Since `(2,2)`-isogeny is an isomorphism on the
  odd-order groups (`#Jac=n·n'`), pullback lands in the `E`-primary part.
- `E'(F_p)` has smooth order `3·37` (T101) or `11·19` (T211), so its own DLP
  is easy by Pohlig–Hellman (a standard result, not implemented here).  The
  obstruction is precisely that no homomorphic reduction over `F_p` in these
  fixtures transports a target from `E` to this easy group.
- Over `F_p`, an isogeny `E→E'` would preserve the trace `p+1−#E`; here
  `#E'=111≠107` and `209≠227`, so `E` and `E'` are not `F_p`-isogenous and no
  nonconstant `F_p`-morphism (equivalently, no nonzero `F_p`-isogeny or group
  homomorphism induced by one) between them exists.
- Non-homomorphic uses of the cover (e.g. pulling back points to degree-2
  divisors on `C`, or using the Prym as auxiliary data) are not ruled out by
  this toy; none is known to yield a point-DLP transfer.

## Accounting / scope

- This is a finite obstruction/transfer test, **not an ECDLP algorithm**.  No
  relation collection, linear algebra, preprocessing table, or per-target
  solver is proposed, so there is no sub-rho or `n^{1/3}` complexity claim.
- Executed costs: direct point counts use `O(p)` quadratic-residuosity tests
  for `#C(F_p)` and `#E'(F_p)`, and `O(p²)` tests for `#C(F_{p²})`; each
  exponentiation costs `polylog(p)` field operations, so total is
  `O(p log p)`/`O(p² log p)` field operations (suppressing polylog factors,
  `Õ(p)` and `Õ(p²)`); memory `O(1)` beyond loop state.  Measured
  single-fixture timings (Python): T101 `#C(F_p)` ~0.001s, `#E'(F_p)` <0.001s,
  `#C(F_{p²})` ~0.06s; T211 ~0.0004s, <0.001s, ~0.36s.  The `O(p² log p)`
  count is toy-only and not competitive with any DLP method; it is used solely
  to certify the split order.
- Affine convention: `#E'(F_p)` counts all affine `u∈F_p`, including `(0,0)`
  (the image of the `W=0` fiber over `x1` on `C`, since `u=W²`, `v=WY`),
  plus the two points at infinity; this differs from earlier toys that
  omitted `(0,0)`.  `#C(F_p)` counts all finite `W∈F_p` plus two infinities.
  Both conventions were checked directly.
- No preprocessing reuse, multi-target amortization, special-curve assumption
  (curve is ordinary prime-order prime-field; cover exists for any point on
  `E`), or unproved complexity assumption is used; the splitting is standard
  bielliptic genus-2 theory and the order counts are exact.
- Earlier genus-2 cover/Jacobian experiment (§53) already showed relation
  generation costs `n^{4/3}`–`n^{3/2}`, worse than rho; this toy adds the
  precise obstruction to the hoped-for *easy-Prym* shortcut.

**Verdict:** negative/obstruction result: exact split counts confirm
`#Jac(C)=n·n'`, and the coprime-order obstruction rules out homomorphic
`Prym↔E` DLP transfer even when the Prym DLP is smooth.  No sub-rho or
`n^{1/3}` algorithm follows; practical non-Bernstein prime-field `O(n^{1/3})`
ECDLP remains open.
