# Auxiliary-variable S₃-chain m=5 bounded decomposition — end-to-end toy test

**Code:** `s3_chain_m5_index_calculus_toy.py`
**Output:** `s3_chain_m5_index_calculus_output.txt`

## Candidate implemented

An **m=5** bounded Semaev decomposition solver using a chain of low-degree
S₃ relations, avoiding the degree-16 Semaev polynomial S₆:

```text
S₃(x₁,x₂,s₁)=0
S₃(s₁,x₃,s₂)=0
S₃(s₂,x₄,s₃)=0
S₃(s₃,x₅,x_R)=0
L(x_i)=0,   i=1..5,   L(T)=(T−2)(T−4)
```

on `E: y²=x³+7` over `F_67` (`n=79`), with factor-base x-orbits `{2,4}`
(four signed factor-base points). Solved by a lex Gröbner basis over `GF(67)`;
every recovered 5-tuple is lifted over all 32 sign patterns, verified by actual
elliptic-curve addition, and produces a row in the discrete-log linear system.

## Verified output

```text
p=67 b=7 n=79 m=5 FB_x=[2, 4] attempts=3 decomps=43 rows=43 rank=3/3 gb=5.644s extract=9.397s maxdeg=5 maxpolys=19 total=15.176s solved=True
```

The full discrete logarithm was recovered and verified by `[α]G = Q`.

## Scaling barrier

- `p=67`, factor-base polynomial degree 2: one target solve ~1.3 s lex GB;
  3 attempts total 15.2 s (including solution extraction).
- `p=163`, factor-base polynomial degree 3 (`FB_x={2,3,4}`): a single m=5
  chain Gröbner computation exceeded a **40 s timeout**.

Thus the S₃-chain gives a correct end-to-end **m=5** algebraic interface at
toy scale, but its cost explodes with the factor-base polynomial degree and
cannot serve as a scalable bounded Semaev oracle for 256-bit curves. The
requested practical non-Bernstein `O(n^(1/3))` algorithm remains unfound.
