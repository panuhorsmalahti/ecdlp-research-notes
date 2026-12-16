# Forward sum polynomial growth `R_k(s)` — iterated resultants / norms (toy)

Code: `forward_sum_polynomial_growth_toy.py` · output: `forward_sum_polynomial_growth_output.txt`.

## Mechanism

`R_k(s)` is the monic polynomial over `F_p` whose roots (with multiplicity) are
the x-coordinates of all signed sums of `k` factor-base x-orbits from `S`
(`|S| = B`). It is the forward object to which sequential resultants /
norms / multipoint composition are applied in meet-in-the-middle membership
tests:

```
R_1(s) = prod_{x in S} (s-x),                       deg = B
R_2(s) = prod_{x<=y in S} S3(x,y,s) normalized,     deg = B^2 (split pair algebra)
R_{k+1}(s) = prod_{y in Roots(R_k)} prod_{x in S} monic_factor(S3(y,x,s)),
             deg(R_{k+1}) <= 2 B deg(R_k), so generically deg(R_k) ~ 2^{k-2} B^k.
```

A decomposition of target `T` into `m` summands is equivalent to
`gcd(R_k(s), H_{m-k}(s;T)) != 1` for a forward/backward split `k + (m-k) = m`,
where the backward polynomial `H_{m-k}(s;T)` (predecessors of `T`) has
degree `~ 2^{m-k} B^{m-k}`. The best split balances both sides at
`B^{ceil(m/2)}`.

## Cost model and barrier

At `B = n^{1/6}`:

* `m=6`, `k=3`: `deg R_3 ~ 2 B^3 = 2 n^{1/2}` (both sides). The meet-in-the-middle
  join needs polynomials of degree `Theta(B^3) = Theta(n^{1/2})`; even writing
  them (dense, `deg+1` coefficients) costs `n^{1/2}`, and polynomial
  gcd/resultant work adds another factor. This is the generic MITM exponent.
* Reducing modulo the other side does not avoid building the intermediate:
  the backward `H_3` before reduction has degree `Theta(B^3)`, and computing
  `Res_x(L(x), Res_u(H_2(u), S3(s,x,u))) mod R_2(s)` in the `B^2`-dimensional
  algebra `F_p[s]/(R_2)` costs at least `Theta(B^4)` coefficient operations.
* For `B = n^{1/m}` (fixed-`beta` conventions) the same balance gives
  `B^{m/2} = n^{1/2}` asymptotically in every case; no split avoids a
  `sqrt(n)`-size intermediate.

## Measured (random `S`, roots match DP reachable sets in every row)

T101 (`p=101, a=59, b=6, n=107`):

| B | S | k | deg | #terms | distinct roots | DP reachable |
|--:|:--|--:|--:|--:|--:|--:|
| 2 | [85,73] | 1 | 2 | 3 | 2 | 2 |
| 2 | [85,73] | 2 | 4 | 5 | 4 | 4 |
| 2 | [85,73] | 3 | 16 | 17 | 7 | 7 |
| 2 | [85,73] | 4 | 26 | 25 | 9 | 9 |
| 3 | [81,94,40] | 1 | 3 | 4 | 3 | 3 |
| 3 | [81,94,40] | 2 | 9 | 9 | 9 | 9 |
| 3 | [81,94,40] | 3 | 54 | 55 | 19 | 19 |
| 3 | [81,94,40] | 4 | 111 | 106 | 31 | 31 |

j=0 curve T67j0 (`p=67, a=0, b=7, n=79`): same pattern (`B=3`:
`k=2` deg 9, `k=3` deg 48, `k=4` deg 99; all root sets match).

All polynomials are dense (`#terms ~ deg`); the degree is `2 B * (#distinct
roots of previous level)`, which is `~2 B^3` at `k=3` before collisions.

## Negative result

Sequential resultants/norms/modular composition do not reduce the exponent:
the shared forward object at the middle level has `Theta(B^{ceil(m/2)})`
coefficients, which at `B=n^{1/6}, m=6` is `Theta(n^{1/2})`, not
`O(B^{2+o(1)}) = O(n^{1/3})`. Modular reduction against the backward
polynomial does not help because the unreduced backward intermediate already
has the same `Theta(B^3)` degree, and reducing it inside the `B^2`-dimensional
algebra costs `Theta(B^4)`. This matches the outcome of the batched Groebner
experiments (`BATCHED_RELATION_DISCOVERY_TOY.md`) and the split pair-sum
algebra experiment (`SPLIT_ALGEBRA_NORM_M6_TOY.md`).
