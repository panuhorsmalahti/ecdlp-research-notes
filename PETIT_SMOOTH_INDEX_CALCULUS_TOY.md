# Faithful smooth-subgroup composed-map index calculus — end-to-end toy test

**Code:** `petit_smooth_index_calculus_toy.py`
**Output:** `petit_smooth_index_calculus_output.txt`

## Candidate implemented

The `p - 1`-smooth composed-map factor-base construction of
Petit–Kosters–Messeng (PKC 2016), implemented faithfully on tiny prime-order
prime-field curves:

- curve `E: y² = x³ + b` over `F_p` with prime order `n`;
- factor-base `x`-orbits are the order-4 subgroup
  `H = {x ∈ F_p^* : x⁴ = 1}` that lie on `E`;
- target decomposition is the `m = 3` Semaev equation
  `S₄(x₁,x₂,x₃,x_R) = 0` together with `x_i⁴ = 1`;
- solved by a lex Gröbner basis over `GF(p)` (SymPy), extracting all
  solutions `(x₁,x₂,x₃)` and verifying signs by actual elliptic-curve
  addition;
- every accepted decomposition gives a row in the factor-base discrete-log
  linear system. Rows are collected until full rank and `α = log_G(Q)` is
  recovered and checked by `[α]G = Q`.

The same factor-base polynomial is also presented as a composition of
low-degree maps:

```text
raw:    x_i^4 - 1 = 0
chain:  t_i - x_i^2 = 0,  t_i^2 - 1 = 0
```

## Verified output

```text
p= 13 b= 2 n= 19 |F_x|=3 |F|=6 xs=[1, 5, 12] attempts= 3 rels=28 rank=4/4 raw_gb/call=0.0420s raw_total/call=0.0579s maxdeg=3 chain_gb=0.0851s total=0.413s solved=True
p= 37 b= 5 n= 37 |F_x|=3 |F|=6 xs=[6, 31, 36] attempts= 3 rels=13 rank=4/4 raw_gb/call=0.0402s raw_total/call=0.0502s maxdeg=4 chain_gb=0.0845s total=0.424s solved=True
p= 61 b= 2 n= 61 |F_x|=4 |F|=8 xs=[1, 11, 50, 60] attempts= 4 rels=25 rank=5/5 raw_gb/call=0.0408s raw_total/call=0.0778s maxdeg=4 chain_gb=0.0689s total=0.640s solved=True
p= 97 b= 5 n= 79 |F_x|=3 |F|=6 xs=[1, 75, 96] attempts=11 rels=25 rank=4/4 raw_gb/call=0.0405s raw_total/call=0.0601s maxdeg=4 chain_gb=0.0803s total=1.311s solved=True
p=109 b=30 n=127 |F_x|=4 |F|=8 xs=[1, 33, 76, 108] attempts=13 rels=43 rank=5/5 raw_gb/call=0.0388s raw_total/call=0.0600s maxdeg=4 chain_gb=0.0686s total=1.524s solved=True

Solved 5/5 curves.
Log-log slope of total GB time vs p (fixed factor-base degree 4): 0.665
```

Every one of the five full discrete logarithms was recovered and verified.
The ability to solve at toy size is real; scalability is not.

## What this shows and does not show

- **Positive:** the faithful smooth-subgroup factor-base/oracle interface is
  correct end-to-end on prime-order standard-form curves; relation solving
  yields valid DLP rows and recovers `α`.
- **Negative:** the chain presentation (`x⁴=1` replaced by two quadratic
  equations in an extra variable) does **not** beat the raw quartic
  presentation in total cost; pure Gröbner time is comparable to or slower
  than raw, and the ring has extra variables. This matches the earlier KeyAI
  toy `p4_petit` observation.
- **Scaling:** the factor base here is stuck at `x⁴=1` (`|F_x| = 3` or `4`).
  Increasing to `x⁸=1` or larger already causes SymPy's lex basis to blow up
  beyond the 30-second test timeout. Thus the low-degree composition does not
  remove the bounded-decomposition cost barrier; the `p - 1`-smooth factor
  base is also unavailable at size `≈ p^(1/6)` for P-256/secp256k1.
- **Objective status:** this is a correctness/reference implementation of one
  non-generic algebraic candidate, not a practical non-Bernstein O(n^(1/3))
  ECDLP algorithm. The missing mathematical ingredient remains a genuinely
  fast bounded Semaev decomposition oracle (or another non-generic attack).
