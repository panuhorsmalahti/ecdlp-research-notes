# Nonlinear EDS / Somos-4 option: exact derivation, toy audit, and negative verdict

**Verdict:** Nonlinear elliptic divisibility sequences (EDS) and the associated
Somos-4/Ward recurrence give exact, efficiently computable formulas, but no DLP
shortcut, no sub-rho index/factor-base/relation mechanism, and no
`O(n^(1/3+o(1)))` total-time route. The natural quasi-period/subsequence
normalization collapses to an algebraic identity (`Phi = 1` identically) and to
a rational function of the public point coordinate `x(Q)`; it yields no new
independent scalar or character. The only new empirical test (BM on EDS terms)
is also negative. Files: `eds_somos_toy.py`, `eds_somos_output.txt` (run ~1.7 s,
exit 0).

## 1. Scope, curves, and assumptions

Six prime-order prime-field curves reused from `RESEARCH_LOG.md` §60/§61:
`T101, T211, T1009, T2003, T3001, T4001` (`p=101..4001`, `p>5`; `n=#E(F_p)`
prime; `G` generator; `1<=k<n` and `Q=kG`). No special CM/anomalous/small-order
curve assumption; ordinary generic prime-order curves. `n` odd prime and
`p>=11` implies `gcd(n,p-1)=1` (Hasse: `n >= p+1-2sqrt(p) > (p-1)/2`, and
`n | p-1` would force `p-1=n`, impossible since both `p,n` are odd and `p=n+1`
is even). No claim is made about special curve/point families where the
quasi-period multiplier `q` defined below has tiny multiplicative order.

## 2. Exact EDS / Somos-4 definitions mod p

For `P=(x,y)` in `E(F_p): Y^2=X^3+aX+b` and the standard division polynomials
`psi_m` (with `psi_0=0, psi_1=1, psi_2=2y`), set `W_m = psi_m(P) mod p`. Initial
values and Ward recurrence are

```
W_0=0, W_1=1, W_2=2y,
W_3=3x^4+6a x^2+12b x-a^2,
W_4=4y(x^6+5a x^4+20b x^3-5a^2 x^2-4ab x-8b^2-a^3),

W_{m+2} W_{m-2} = W_2^2 W_{m+1} W_{m-1} - W_3 W_1 W_m^2      (Ward/Somos-4)
```

i.e. Somos-4 `tau_{m+2}tau_{m-2}=alpha tau_{m+1}tau_{m-1}+beta tau_m^2` with
`alpha=W_2^2`, `beta=-W_3 W_1=-W_3` (Ward normalization `W_1=1`; `W_{-m}=-W_m`).
Standard identities (all exact theorems, verified in the toy):

```
W_m = psi_m(P),   W_m=0 iff m[P]=O iff n | m    (when order(P)=n prime)
x([m]P) = x(P) - W_{m-1} W_{m+1} / W_m^2       (W_m != 0)
y([m]P) = W_{2m} / (2 W_m^4)                   (W_m != 0)
W_m(kP) = W_{km}(P) / W_k(P)^{m^2}             (n does not divide k, m<n)
```

The recurrence generates `W_1..W_L` in `O(L)` field operations (one inversion
per step, or batch inversion), `O(L)` memory if stored / `O(1)` streaming.
`W_{n+2}` can be obtained before the zero denominator `W_n` blocks the naive
forward recurrence.

### Quasi-period theorem for prime order n

Let `P` have order `n` and `W` its EDS. Then `W_n=0`, `W_{n±1}!=0`, and,

```
C = W_{n+1} W_{n-1} != 0,
q = W_{n+2} / (W_2 W_{n+1}) in F_p^*,     A = W_{n+1}/q in F_p^*,
q^2 = -W_{n+1}/W_{n-1},   A^2 = -W_{n+1}W_{n-1} = -C,
W_{m+n} = A q^m W_m       for all m,
A^2 = q^n                 (consequence of two Ward shifts).
```

Proof sketch: Ward with indices `(n,k)` gives
`W_{n+k}W_{n-k}=C W_k^2`; together with `W_{-m}=-W_m` and the definition of
`q,A` this gives the identity at `m=0,1,2,-1,3`, and both sides satisfy the
same translation-invariant Ward recurrence, giving the identity by induction.
The toy checks `A^2=q^n` and `W_{n+k}=A q^k W_k` for every `k=1..n-1` on all six
fixtures. Consequently the sequence `W_m` is **not** periodic of period `n`;
it has a `q^m` quasi-period, with period dividing `2 n ord(q) <= 2n(p-1)`
(generically `ord(q)` is of order `p`, so period is `Theta(np)`, much larger
than `n`; a non-periodic-looking geometric twist, not a hidden short period).

## 3. Subsequence normalization and why it does not recover k

For `Q=kG` (order `n`, `n∤k`), let `W^(Q)` be the EDS of `Q`. By division
polynomial composition,

```
W_m(Q) = W_{km}(G) / W_k(G)^{m^2}.
```

Let `A_Q,q_Q` be the quasi-period constants of `Q` from its own EDS. Applying
`W_{r+n}=A q^r W_r` `k` times to `r=km` gives

```
q_Q = q^{k^2} / W_k(G)^{2n},
A_Q = A^k q^{n k(k-1)/2} / W_k(G)^{n^2}.
```

Eliminating the unknown `W_k(G)^{2n^2}`:

```
A_Q^2 / q_Q^n = (A^2 / q^n)^k = 1^k = 1.
```

This is the precise obstruction to the natural `F_p^*` character idea: the
only multiplicative invariant formed from `(A_Q,q_Q)` is identically `1`,
because `A^2=q^n` is a theorem (not an accident of fixtures). Equivalently,
`A_Q^2=q_Q^n` for every point `Q` of order `n` (verified all `k` on
T101/T211/T1009: `106/106, 226/226, 1012/1012`). This is consistent with
`gcd(n,p-1)=1`: there is no nontrivial group homomorphism from the order-`n`
group `E(F_p)` into `F_p^*`.

Moreover `q_Q` itself is not new information:
`q_Q = W_{n+2}(Q)/(W_2(Q) W_{n+1}(Q))`. Since `n+1` is even,
`W_{n+1}(Q)=psi_{n+1}(Q)` is `2y_Q` times a polynomial in `x_Q`
(`psi_{even}` has the `psi_2=2y` factor), `W_2(Q)=2y_Q`, and `n+2` is odd so
`W_{n+2}(Q)` is a polynomial in `x_Q`. The `y_Q^2` cancels to
`x_Q^3+a x_Q+b`, hence

```
q_Q in F_p(x_Q)   (a rational function of the x-coordinate alone),
q_Q^2 = -W_{n+1}(Q)/W_{n-1}(Q) in F_p(x_Q).
```

Thus `q_Q` is computable directly from `Q` (and `q_Q(k)=q_Q(-k)`); it is an
ordinary coordinate function, not a new equation tying `k` to a small-field
DLP. In the toy, `q_Q` is also not multiplicative:
`q_Q(k1+k2)=q_Q(k1)q_Q(k2)` fails `353/361, 351/361, 359/361` small-pair tests
on T101/T211/T1009; distinct `q_Q` values are `35,65,323` versus `53,113,506`
x-orbits, so the map is not even injective on x-orbits (max `q_Q^2` preimage
`10,12,14`). No hidden permutation/decimation index is exposed.

Finally, any scale-invariant combination of EDS terms (ratios cancelling
`W_k^{m^2}`) is already the elliptic-curve group law: `W_{m-1}W_{m+1}/W_m^2 =
x(Q)-x(mQ)`. Any non-scale-invariant extraction contains the unknown number
`W_k(G)` (the EDS term at the secret index `k`), whose recovery is exactly the
hard part. The first low-index terms already encode `Q`: `W_2(Q)=2y_Q` and
`W_3(Q)=3x_Q^4+6ax_Q^2+12b x_Q-a^2`.

## 4. What was tested (falsifiable hypotheses + controls)

Toy `eds_somos_toy.py` (exact mod-p arithmetic, all fixtures, ~1.7 s):

1. **H_lin:** EDS/Somos terms `W_m(G)` have low linear complexity (a short
   linear recurrence might allow index prediction). Tested BM on
   `W_1..W_L` with `L=min((n-1)//2,1000)`. Result:
   `d(W)=27,57,253,500,500,500` at `L=53,113,506,1000,1000,1000`, matching
   `ceil(L/2)` and all random controls (`[d,d,d]` per fixture); positive BM
   controls order 1/order 3 give `d=1,3`. Negative: no low-order linear
   recurrence in the tested EDS prefixes (closes the nonlinear-EDS gap left by
   §60 for these datasets).
2. **H_char:** quasi-period constants give a computable `F_p^*` character or
   DLP reduction. Tested all `k=1..n-1` on T101/T211/T1009:
   `q_Q in F_p`, `A_Q^2=q_Q^n`, `Phi=A_Q^2/q_Q^n=1` on every point; negative
   character test; `q_Q` rational in `x(Q)`; negative.
3. **H_subseq:** subsequence normalization identifies the decimation index `k`
   without candidate search. Exact identity `W_m(kG)=W_{km}/W_k^{m^2}` verified
   `35/35` sample `(k,m)` checks per fixture (six fixtures), plus wrong-index
   `m=2` control failing as expected. It is a tautology of division
   polynomials, not an index extractor; negative.
4. **Exact identity audit:** Ward identities all `m=3..n-2` on all six fixtures;
   `x([m]P)` formula all `m=1..n-1` on all six; `y([m]P)=W_{2m}/(2W_m^4)`
   tested all `m` on T101/T211 and sample `m` on the rest; `W_n=0`, no earlier
   zeros; quasi-period all `k=1..n-1`; `A^2=q^n` all fixtures. Positive
   controls confirm code paths (BM order 1/3, subsequence mismatch control).

## 5. Cost model, theorem vs heuristic

- **Public EDS generation:** `L` terms via Ward = `O(L)` field operations
  (`O(1)` streaming memory, `O(L)` stored); measured prefix `L=1000` ~`0.001-
  0.003 s` toy. Fast single term `W_m(P)` via division-polynomial doubling is
  `O(log m)` field ops (`O(log m)` or `O(1)` memory); quasi constants
  `(A,q)` for any point cost `O(log n)` with such doubling (the toy uses the
  simpler `O(n)` prefix). For target `Q`, `q_Q` costs `O(log n)`.
- **Preprocessing/table:** storing `W_1..W_T` costs `Theta(T)` time and memory.
  A full period is typically `Theta(np)` (`2n ord(q)` upper bound), and even a
  table of length `n` is already larger than the `n^(1/3)` budget. More
  importantly, the normalization denominator `W_k(G)^(m^2)` depends on the
  unknown `k`, so a table of `W_m` values is not a hashable target index; no
  `O(1)`/sublinear lookup from `Q` to `k` is obtained.
- **Per-target:** a candidate `k` is checked with `O(log n)` EC or EDS field
  ops; direct search is `Theta(n log n)`, generic BSGS is `Theta(sqrt(n))`
  time/memory. EDS costs add no index/factor-base/relation/LA mechanism: in
  `F_p` terms are nonzero field elements, zeros occur only at `n|m` (same for
  every `Q` of order `n`, so zero patterns carry no `k`), and Ward identities
  are equivalent to the EC `x`-addition formula. There is no smoothness or
  divisibility factorization over `F_p` to build a structured factor base, and
  no relation linear algebra step is generated.
- **Theorems:** Ward/Somos-4; division-polynomial composition/subsequence
  relation; `x,y` formulas; zero locus `n|m`; quasi-period
  `W_{m+n}=A q^m W_m` with `A^2=q^n`; `Phi=1`; `q_Q in F_p(x_Q)`;
  `gcd(n,p-1)=1` for `p>=11` odd prime order; period bound.
- **Heuristics/empirical:** BM complexity typical/random on the tested finite
  prefixes and six fixtures; no theorem says every possible nonlinear
  EDS-derived function has high linear complexity, nor that no arbitrary
  EDS-based algorithm exists. `ord(q)~p` is typical, not proved for every
  curve. The negative verdict is a concrete obstruction plus measured
  falsification, not a generic-group impossibility proof.

## 6. Honest conclusion and what would resolve it

**Verdict:** Negative for the stated objective. Nonlinear EDS/Somos-4 supplies
an elegant exact sequence representation and identities, but its subsequence
normalization and quasi-period structure are algebraically tautological or
rational functions of the already-public point `Q`. No discrete-log recovery,
no sub-rho factor-base/index mechanism, no preprocessing/per-target tradeoff,
and no `O(n^(1/3+o(1)))` total-time algorithm was found. All six fixtures and
all exact identities were verified with positive/random controls.

**What evidence would overturn this:** a concrete construction extracting `k`
from `O(log n)` EDS terms without testing candidates, e.g. an invariant not
reducible to a rational function of `Q`, an efficiently invertible relation
between an EDS-derived quantity and `k` in `F_p^*` or a small extension (the
natural `(A_Q,q_Q)` invariant is provably `1`), a factor-base/relation
mechanism using EDS values with sub-`B^3` matching, or a special curve/point
family (e.g. `q=1` or very small `ord(q)`) where the quasi-period degenerates
and a separate family-specific shortcut exists. Until then this option is
closed as negative/obstructed.
