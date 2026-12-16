# Auxiliary-variable S₃-chain m=4 bounded decomposition — end-to-end toy test

**Code:** `s3_chain_m4_index_calculus_toy.py`
**Output:** `s3_chain_m4_index_calculus_output.txt`

## Candidate implemented

An m=4 bounded Semaev decomposition solver that avoids expanding the
degree-8 polynomial `S₅(x₁,x₂,x₃,x₄,x_R)`. Instead it introduces intermediate
partial-sum x-coordinates `s₁ = x(P₁+P₂)`, `s₂ = x(P₁+P₂+P₃)` and solves the
low-degree chain

```text
S₃(x₁, x₂, s₁) = 0
S₃(s₁, x₃, s₂) = 0
S₃(s₂, x₄, x_R) = 0
L(x_i) = 0,   i = 1..4,   L(T) = ∏_{v∈FB_x}(T − v)
```

over `GF(p)` with a lex Gröbner basis. Each recovered x-tuple is lifted over
all 16 sign combinations, verified by actual elliptic-curve addition, and
accepted signed decompositions produce rows of the discrete-log linear
system.

Curves are `E: y² = x³ + 7` over `F_67` (`n=79`, `FB_x={2,4}`) and over
`F_163` (`n=139`, `FB_x={2,3,4}`).

## Verified output

```text
p= 67 n= 79 FB_x=[2, 4] attempts=33 decomps=6 rows=6 rank=3/3 gb=1.696s extract=0.387s maxdeg=4 maxpolys=8 total=2.158s solved=True
p=163 n=139 FB_x=[2, 3, 4] attempts=4 decomps=18 rows=18 rank=4/4 gb=6.418s extract=1.229s maxdeg=3 maxpolys=9 total=7.687s solved=True

Solved 2/2 curves end-to-end.
```

Both discrete logarithms were recovered and verified by `[α]G = Q`.

## Scaling barrier observed

- `p=67`, factor-base polynomial degree 2: ~0.05 s per GB call.
- `p=163`, degree 3: ~1.5 s per GB call (total 6.4 s for 4 attempts).
- `p=2089`, factor-base x-values `{1,2,3,4}` (degree 4): the same lex
  Gröbner computation exceeded a 60 s timeout in testing.

Thus the auxiliary-variable S₃ chain is a correct algebraic m=4 interface for
tiny instances, but its Gröbner cost grows sharply with the factor-base
polynomial degree. It does not supply a scalable m=4/5 bounded Semaev oracle
or a practical non-Bernstein `O(n^(1/3))` ECDLP algorithm.

## Fresh-source note

Also checked new Dec 2026 Semaev-related repos:
`enessubass/pfaffian-schur-dixon-syms4` (Dixon/Pfaffian reduction for S₄ over
`F_{q^3}`, extension-field setting, crossover still ~155–160 bits vs rho),
`Ziakun/t4-semaev-lean` (uniqueness/collision counting for interval sums),
`Anvexis/Semaev-S3-Rank-Theory`, `Desalzes/semaev-s3-zero-count`,
`ebarschkis/SemaevSummationPolynomials` (Sage chain solver), and
`pavelric/JavaECDLP` (Amadori-Pintore-Sala implementation). None gives a
practical prime-field cube-root attack.
