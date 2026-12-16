# Genus-2 double cover / Jacobian transfer and relation-generation toy

Code: `genus2_cover_jacobian_toy.py` · output: `genus2_cover_jacobian_output.txt`

## Construction

For prime-order `E: y^2=x^3+a x+b` over `F_p` and a rational point
`P1=(x1,y1)∈E(F_p)` (chosen `P1=G`), define

```
C: Y^2 = (x1 + W^2)^3 + a (x1 + W^2) + b =: f(W)   (monic sextic in W).
```

`C` is a smooth genus-2 hyperelliptic curve with two rational points at
infinity and a degree-2 map

```
phi: C -> E,   phi(W,Y) = (x1 + W^2, Y).
```

Branch points are the two points above `+-P1` at `W=0`; `phi^*(O_E)=infty_+ +
infty_-`.  For `Q=(x,y)∈E`, the pullback class is

```
D_Q = [phi^*Q - phi^*O] :  u(W)=W^2-(x-x1),  v(W)=y,
```

valid whether `x-x1` is a square or not.  `phi_*` maps a reduced degree-2
divisor class to the sum of the `phi`-images in `E`, and `phi_* phi^*=[2]`
on `E`; since `n` is odd prime, `Q -> D_Q` embeds `E(F_p)` into
`Jac(C)(F_p)` (odd-order part).

The second elliptic quotient is

```
E': Z^2 = W * ((x1+W)^3 + a(x1+W) + b),   (W,Z)=(W^2, W Y),
```

and pullback of `Q'=(W_Q,Z_Q)∈E'(F_p)` is the kernel class
`u=W_var^2-W_Q`, `v=(Z_Q/W_Q) W_var`, which projects to `O_E` in `E`.

## Executed checks (T101 p=101,n=107 and T211 p=211,n=227)

- Fixture curves: T101 `(p=101,a=59,b=6,n=107,G=(78,4))`; T211
  `(p=211,a=166,b=158,n=227,G=(155,121))`.  `alpha=17`, `Q=17G`.
- `C` smooth: `f` monic sextic, `gcd(f,f')=1`.  Enumerated affine points:
  T101 `|C(F_p)|_affine=114` (total `116` including the two rational
  infinities), distinct **non-ramified** `E`-images `56` after excluding the
  two ramified images `+-G` at `x=x1`; `E'(F_p)` enumerated affine points
  `108` (excludes the `(W,Z)=(0,0)` point and points at infinity; affine
  total `109`, projective total `111`).
  T211 `|C(F_p)|_affine=222` (total `224`), distinct non-ramified `E`-images
  `110`; `E'` enumerated affine `206` (affine total `207`, projective `209`).
- Pullback homomorphism `D_Q + D_R = D_{Q+R}` under Cantor addition:
  **20/20** random pairs on each curve.

## Relation generation and end-to-end DLP

Factor base: `B` C-points with distinct, non-ramified `E`-images
(`B=3,5` on T101; `B=5` on T211), with unknown logs `e_i`.

For a random target `R_E=uG+vQ`:
- write `R_E=2R` with `R=((n+1)/2)R_E mod n`;
- choose random `Q'∈E'(F_p)` and form the class
  `D = D_R + pullback_E'(Q')` in `Jac(C)` by Cantor addition; then
  `phi_*(D)=2R=R_E`;
- reduce `D=(u(W),v(W))` with `deg u<=2`.  If the quadratic `u` splits over
  `F_p` into `W1,W2` and both images
  `phi(W_i,v(W_i))=(x1+W_i^2,v(W_i))` lie in the `B`-image factor base, this
  gives a two-term `E`-relation `e_i+e_j = u+v*alpha`.

Collect `B+1` independent rows (fresh random `u,v` per attempt), solve for
`e_i,alpha`, verify actual `E1+E2=R_E` and `[alpha]G=Q`.

| fixture | B | attempts | split `u` | factor-base hits | verified | rank | solved | alpha |
|---|---:|---:|---:|---:|---:|---:|:--:|---:|
| T101 | 3 | 13,116 | 7,090 | 9 | 9/9 | 4/4 | yes | 17 |
| T101 | 5 | 1,169 | 613 | 7 | 7/7 | 6/6 | yes | 17 |
| T211 | 5 | 13,105 | 6,775 | 8 | 8/8 | 6/6 | yes | 17 |

Split probability is near `1/2` (0.52–0.54; theory 0.5 for a random degree-2
`u`), and observed hit fractions roughly track `split*(B/N_img)^2` up to
small finite-toy factors.  All accepted relations verified by actual `E`
point sum (`bad=0`); all 3/3 runs recovered `alpha=17` end-to-end.

## Cost model (full accounting)

Let `N_img ~ p/2` be the number of distinct `E`-images of `C(F_p)` and `B` the
factor-base size.  A random class above a target splits with probability
`~1/2`; conditional on split its two `C`-points have `E`-images approximately
uniform among the `N_img` images, so the probability both lie in the factor
base is `~(B/N_img)^2`.  Thus:

```
expected attempts per relation ~ 2 (N_img/B)^2
B relations                    ~ 2 N_img^2 / B
```

Linear algebra: `B` unknowns (`e_i` right-hand image logs + `alpha`), rows are
2-sparse + alpha coefficient; optimistic sparse LA `O(B^2)` field ops (not
implemented; the toy uses dense incremental elimination `O(B^3)`).  Balancing
`N_img^2/B = B^2` gives `B ~ N_img^{2/3} ~ p^{2/3}` and total `~p^{4/3}`
(optimistic sparse) or, with dense LA, `B~p^{1/2}`, total `~p^{3/2}`.
Since `n≈p`, these are `n^{4/3}` (or `n^{3/2}`), far worse than Pollard rho
`n^{1/2}` and far above the `n^{1/3}` target.

Generic transfer view: `Jac(C)(F_p)` has size `~p^2≈n^2`, so generic rho in
`Jac(C)` costs `~p≈n` per DLP, while rho in `E(F_p)` costs `~sqrt(n)`; the
cover transfer itself loses an exponent faster than the extra points help.
Per-attempt cost is one Cantor addition + polynomial square-root/split test
(`O(log p)` field ops, suppressed as `p^{o(1)}`); memory is `O(B)` factor
base, `|C(F_p)|`/`|E'(F_p)|` point lists and `O(B^2)` sparse basis.

## Limitations / scope

- Toy implementation uses Cantor addition for coprime `u` (non-coprime /
  exact doubling paths are retried/skipped); pullback homomorphism verified
  20/20.  No full Cantor implementation for all repeated divisors.  Audit
  flagged a latent `u1==u2` branch bug: it had returned identity for identical
  divisors (`D+D`); fixed to return identity only when `v1+v2≡0 mod u`, and to
  raise (so `add_retry` skips) for identical-divisor doubling.  Not triggered
  by the accepted relations in the reported runs.
- Smooth curve-family construction works for any prime-order `E` with a
  rational point (`P1=G`), not a special curve; this is a bielliptic genus-2
  cover, no preprocessing reuse beyond fixed factor-base images, no
  multi-target amortization, no cryptographic-scale estimate.
- No relation between `Jac(C)` index calculus and a sub-`B^3` single-target
  decomposition oracle is established; the tested relation route is a
  2-term `E` relation from split divisors, and its cost exponent is
  `n^{4/3}`/`n^{3/2}`.

**Verdict:** genus-2 cover/Jacobian transfer and relation generation works
end-to-end on prime-order toys (3/3 solved, alpha verified), but costs
`n^{4/3}`–`n^{3/2}` and generic Jac rho costs `n`, both worse than `sqrt(n)`.
No sub-rho or `n^{1/3}` algorithm follows; practical non-Bernstein prime-field
`O(n^{1/3})` ECDLP remains open.
