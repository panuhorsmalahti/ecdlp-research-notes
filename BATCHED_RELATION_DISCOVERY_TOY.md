# Batched algebraic relation discovery — toy Groebner experiments (direction 1)

Code: `batched_relation_discovery_toy.py` · output: `batched_relation_discovery_output.txt`
(Byproduct: `oracle_cost_frontier_arity.py` / `oracle_cost_frontier_arity_output.txt`,
`split_algebra_norm_m6_toy.py` / `split_algebra_norm_m6_output.txt`.)

## Question

For factor base `F` of size `B = n^{1/6}` and targets `R_j = a_j G + b_j Q`,
can shared algebraic elimination compute `B` independent relations in
`B^{2+o(1)}` total work instead of solving every decomposition
`P_1+...+P_6 = R_j` independently?

## Mechanism tested

For a prime-field curve `E: y^2 = x^3 + a x + b` over `F_p` with subgroup
order `n`, use the Semaev `S_3`-chain with x-coordinate factor-base set `S`
(`|S| = B`):

```
S3(x1,x2,s1), S3(s1,x3,s2), ..., S3(s_{m-3}, x_{m-1}, s_{m-2}), S3(s_{m-2},x_m,T)
L_S(x_i) = 0  for i=1..m,   L_S(z) = prod_{s in S} (z - s)
```

where
`S3(X,Y,Z) = (X-Y)^2 Z^2 - 2((X+Y)(XY+a)+2b)Z + (XY-a)^2 - 4b(X+Y)`.
This encodes all signed sums of `m` factor-base x-orbits equal to ±T.
Three shared-computation formulations were timed with SymPy over `GF(p)`:

* **fixed**: substitute `T = t_j` for each target, solve lex Groebner basis
  in `(x_i, s_i)`;
* **batch**: add `M_U(T) = prod_j (T - t_j) = 0`, solve once in
  `(x_i, s_i, T)`, read the eliminant roots in `T`;
* **symbolic**: leave `T` symbolic and compute the shared eliminant
  `g(T)` (generator of `I ∩ F_p[T]`).

## Non-generic property exploited

None beyond the curve group law / Semaev polynomials. The targets are
independent pseudorandom group points (or a structured sequence `Q + jG`).

## Symbolic cost model

Let `B = n^beta`, arity `m`, unlabelled factor base, sparse LA `~B^2`.
A target-independent eliminant `g(T)` has roots equal to the distinct
x-coordinates reachable as signed sums of `m` factor-base x-orbits. Its
degree is at most `2^{m-1} B^m` (ordered tuples and signs) and at most `n`.
At `B = n^{1/6}`, `m = 6`: `2^5 B^6 = 32 n`, so `deg g = Theta(n)`.
Writing `g` down requires `Omega(n)` coefficients, far above the
`B^{2+o(1)} = n^{1/3}` total budget.

For a batch of `N` targets, the product constraint `M_U(T)=0` forces the
solutions to split into `N` disjoint blocks tagged by `T = t_j`; the
eliminant degree grows by the number of reachable targets (up to `N`),
and the lex Groebner basis carries `T` through the elimination. There is
no algebraic fact making the `N` blocks share a low-degree description
in this formulation: any exact single solution block must still be
separated per target. The batch time is therefore at best linear in `N`
(if one could reuse all elimination work) and in practice superlinear.

## Measured results (T101: p=101, a=59, b=6, n=107, G=(78,4), Q=(28,28))

Factor base `S = [25, 28]` (`B=2`), `m=4`, 12 targets (4 constructed
m-sums + 8 random `uG+vQ`; 5 of 12 are actually reachable):

| N targets | batch time (s) | sum of independent fixed solves (s) | ratio | batch eliminant roots |
|--:|--:|--:|--:|:--|
| 1 | 0.643 | 0.488 | 1.32 | `[24]` |
| 2 | 1.202 | 0.705 | 1.70 | `[24, 30]` |
| 4 | 6.770 | 1.269 | 5.34 | `[24, 30, 31, 99]` |
| 8 | 56.191 | 2.383 | 23.58 | `[24, 30, 31, 99]` |
| 12 | >60 (timeout) | 3.414 | - | - |

Batch roots exactly matched the independent GB reachability for every
prefix. Per-target fixed lex GB time: ~0.2–0.5 s.

**Symbolic-target eliminant:**

| case | direct distinct signed sums | symbolic lex GB |
|---|---:|---|
| T101, B=1, m=4, S=[25] | 2 | 0.164 s, deg 2, roots match |
| T101, B=2, m=3, S=[85,73] | 7 | timeout >20 s |
| T101, B=2, m=4, S=[25,28] | 12 | timeout >25 s |
| j=0 p=67 a=0 b=7, B=2, m=4, generic S=[64,56] | 12 | timeout >25 s |
| j=0 p=67 a=0 b=7, B=2, m=4, S=[2,4] | 8 | timeout >25 s |

**Structured targets `R_j = Q + jG` vs random targets (8 targets, B=2, m=4):**

* `Q+jG`: independent total 3.661 s; batch timeout >60 s.
* random `uG+vQ`: independent total 3.193 s; batch 37.310 s (ratio 11.68),
  batch roots `[30, 100]`.

No amortization from the structured target sequence.

**Individual fixed-target lex GB time vs factor-base size (T101, m=4, 3 reachable targets):**

| B | S | solve times (s) |
|--:|:--|:--|
| 1 | [45] | 0.133, 0.178 |
| 2 | [85,94] | 0.272, 0.348, 0.363 |
| 3 | [89,35,63] | 6.679, 3.861, 5.714 |
| 4 | [89,79,45,9] | >30, >30, >30 (timeouts) |

## Negative results and their explanation

1. **Batch `M_U(T)` elimination is superlinear in the number of targets**
   and 5–50× slower than independent solves on the same targets; at
   `N=12` it times out while independent solves total 3.4 s. Mechanism:
   the target tag `T` enlarges the eliminant degree linearly in the number
   of reachable targets and the Groebner basis carries `T`-dependent
   coefficients through every elimination step.
2. **Symbolic-target elimination is not a viable shared preprocessing.**
   The output polynomial `g(T)` has degree `Theta(n)` at `B=n^{1/6}, m=6`
   (`2^5 B^6 = 32n`); even at tiny toy sizes `B=2, m=4, p=101` the lex
   basis times out (>25 s), while a single fixed target solves in ~0.2 s.
   Multipoint evaluation / remainder trees only help after `g` (or a
   compact circuit for it) exists; no compact circuit of size `B^{2+o(1)}`
   is known, and the chain's first nontrivial intermediate resultant
   already has degree `B^2`, the next `B^3`, etc.
3. **Structured target sequences** `x(Q+jG)` show no batch advantage over
   random targets; both are dominated by the same eliminant growth.
4. **Special/degenerate S matters only as a warning:** a factor base built
   from initial consecutive multiples of `G` has many pair-sum collisions
   and a much smaller reachable set; any claimed batched speedup must be
   compared against a random factor base of the same size and against the
   cost of independent solves.
5. **Single-target GB itself blows up with B** at fixed `p=101` (`B=2`:
   0.2 s, `B=3`: 4–7 s, `B=4`: >30 s), far from practical curve sizes.

## Necessary breakthrough (precise)

To obtain `B` relations in `B^{2+o(1)}` work through shared elimination,
one needs a representation of the decomposition condition as a function
of the target `T` of size at most `B^{2+o(1)}` that can be evaluated at
the `B` target x-coordinates in total near-linear time, without expanding
an eliminant of degree `Theta(B^m)`. Equivalently (for the `3+3` pair-sum
reformulation; see `SPLIT_ALGEBRA_NORM_M6_TOY.md`), one needs a structured
unit/zero-divisor test in the split algebra `F_p[Y]/(R_2) (x) F_p[Y]/(R_2)`
of dimension `N^2 = B^4` in time `O(N^{1/2+o(1)}) = O(B^{1+o(1)})` — a
3SUM-Indexing-type statement. Neither parametric Groebner bases nor
iterated resultants / multipoint evaluation provide such a representation;
this direction is therefore **rejected as an implemented route** on
current evidence and recorded as a precisely stated open problem.

## Cost-model note: oracle budgets with variable arity (direction 6)

See `ORACLE_FRONTIER_ARITY.md`: at fixed `B = n^{1/6}` all `m >= 6`
require per-target oracle cost `D <= n^{1/6+o(1)}` (`< 2^42.7` at 256
bits) for total `n^{1/3}`; at `B = n^{1/m}` the budget relaxes to
`delta <= 1/3 - 1/m` (`m=6: 1/6`, `m=8: 5/24`, `m=12: 1/4`). `m=4` can
never reach `n^{1/3}` even with a free oracle (best `n^{2/5}`).
