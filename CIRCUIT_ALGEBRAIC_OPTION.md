# Circuit / algebraic cryptanalysis of bit-encoded scalar multiplication

**Date:** 15 December 2026  
**Scope:** prime-field ECDLP `Q=[x]G` on a prime-order subgroup of order
`n ~ p ~ 2^b`; total expected `O(n^(1/3+o(1)))` time, excluding
Bernstein–Lange distinguished-point preprocessing.  
**Artifacts:** `circuit_algebraic_toy.py`, `circuit_algebraic_output.txt`.  
**Verdict:** **negative.** Encoding scalar multiplication as a Boolean or
arithmetic circuit in the bits of `x`, then invoking SAT/ANF/Gröbner/tensor
network/local search, yields no practical sub-rho attack and no
`O(n^(1/3+o(1)))` algorithm. The circuit is small enough to write down
(`O(b^3)` Boolean gates with schoolbook arithmetic, `O(b^2 log b)` with fast
multiplication), but every generic solver bound is far worse than Pollard rho,
and exact tiny experiments show maximal algebraic degree, near-maximal
algebraic immunity, and SAT solving already losing to exhaustive scalar
enumeration at 7–8 bit subgroup orders.

This is an algorithmic/empirical negative result, not a proven impossibility
theorem: no unconditional circuit lower bound is known for this explicit map,
and the 2026 refutation of ETH removes the usual ETH-conditional hardness
argument. Details and exact caveats are below.

---

## 1. Encoding and circuit size

Let `E/F_p` be an elliptic curve with prime-order subgroup `<G>` of order `n`,
`p` prime, `B = ceil(log2 p)`, `b = ceil(log2 n)`. For deployed curves
`B = b + O(1)`. Write

```
x = sum_{i=0}^{b-1} x_i 2^i ,   x_i in {0,1}.
```

### 1.1 Boolean (bit-level) circuit

Use an inversion-free scalar-multiplication chain:

- Montgomery x-only ladder: `10` field multiplications per scalar bit
  (5 for `xDBL` including `a24*C`, 5 for `xADD` after exploiting `ZD=1` and one
  constant multiplication by `xG`), plus one final target multiplication.
  This is the circuit used in the toy.
- Projective Weierstrass or complete Edwards double-and-add: about `24` field
  multiplications per scalar bit if both the doubling and conditional addition
  are evaluated in the circuit. Same asymptotic order, larger constant.

Each `F_p` operation is implemented on `B`-bit words:

| operation | Boolean gates (constructive) |
|---|---|
| add/sub mod `p` | `O(B)` |
| multiply mod `p` (schoolbook + reduction) | `O(B^2)` |
| multiply mod `p` (FFT/Fürer-style integer mult.) | `M(B) = O(B log B)` up to `polyloglog` factors |

Unrolling the ladder gives the following **proved construction**.

**Proposition 1 (circuit size).** For every `E/F_p`, `G`, `Q` there is a
Boolean circuit with `b` input bits and `S` gates computing `x([x]G)` (or both
coordinates) with

```
S = O(b B^2) = O(b^3)                  (schoolbook multiplication)
S = O(b M(B)) = O(b^2 log b)           (fast integer multiplication)
```

and depth `O(b log B)` with standard addition/multiplication circuits
(`O(b polylog b)` in general). Converting the circuit to 3-CNF by Tseitin
introduces `Theta(S)` variables and clauses. ∎

For a 256-bit curve, Montgomery ladder:

```
field multiplications = 10*b + 1 = 2561
core schoolbook AND count = 2561 * 256^2 = 167,837,696  (~2^27.3)
```

This counts only the `B^2` partial-product ANDs per field multiplication;
adders, reduction and XOR gates raise the full gate/CNF count by a small
constant factor. The word-level circuit is only thousands of field operations,
but a SAT solver must bit-blast it to order `10^8`–`10^9` gates (billions of
clauses, tens of GB for an explicit CNF, depending on encoding).

Windowing/NAF, Jacobian coordinates, GLV endomorphisms on special curves, and
fixed-base addition chains change only constant factors or family-specific
constant-factor speedups; they do not change the `b`-dependence.

### 1.2 Arithmetic circuit over `F_p`

Alternatively, keep field elements as words:

- variables: `b` Boolean bits `x_i` plus `N_aux = C b` auxiliary `F_p`
  variables (for the ladder, roughly `10b` multiplication outputs plus
  additions/state variables);
- equations: `x_i^2 - x_i = 0` (`b` equations), `O(b)` quadratic/linear gate
  equations, and one or two target coordinate equations.

This is a zero-dimensional quadratic system over `F_p` in `Theta(b)` variables
with a unique full assignment (up to `x+n` or the x-only sign ambiguity).
Equivalently, eliminating gates gives a high-degree rational function of the
integer `x` (division-polynomial degree grows quadratically with the scalar;
it is not a low-degree polynomial model); after substituting `x = sum x_i 2^i` and reducing
`x_i^2 = x_i` it becomes a multilinear polynomial in `b` bits over `F_p` of
degree at most `b` (maximal degree `b` measured in the toy). A dense explicit
representation then has up to `2^b` coefficients even for one coordinate
function, so the compact representation is the circuit, not a low-degree
polynomial.

---

## 2. Generic solver bounds vs Pollard rho

Let `S` be Boolean circuit size. Circuit-SAT on `S` gates becomes a 3-CNF with
`Theta(S)` variables and clauses.

1. **CDCL/DPLL SAT.** For CDCL/DPLL-style solvers no nontrivial subexponential
   worst-case bound in the CNF size is known for general 3-CNF; the generic
   upper bound is `2^{O(S)}`. (The 2026 general 3-SAT algorithms below give a
   subexponential-in-`S` bound.) Nothing in the encoding guarantees that CDCL
   learns the hidden scalar bits efficiently.
2. **2026 subexponential 3-SAT algorithms.** The OpenAI/Anthropic results
   reviewed in `AI_PAPERS_REVIEW.md` give time
   `2^{O(S log log S / log S)}` (with unquantified/astronomical constants) for
   3-CNF on `S` variables. Substituting the circuit sizes above:

   ```
   schoolbook S = O(b^3):
       2^{O(b^3 log log b / log b)}
   fast multiplication S = O(b^2 log b):
       2^{O(b^2 log log b)}
   ```

   Both exponents are **superlinear in `b`** and therefore asymptotically much
   larger than Pollard rho's `2^{b/2 + o(1)}`; at 256 bits the generic SAT
   algorithm is astronomically worse than brute force over `x` (`2^256`), let
   alone rho (`~2^128.3`). The recent tensor/counting-engine ECDLP route is
   already documented as galactic/non-executable in `AI_PAPERS_REVIEW.md`;
   this calculation shows the generic SAT corollary is not an alternative.
3. **Pollard rho.** Expected `sqrt(pi n/2) ~ 1.25 n^(1/2)` group operations,
   `O(1)` group-element memory, no preprocessing. At `n ~ 2^256` this is
   `~2^128.3` operations.
4. **Exhaustive scalar scan.** `n` scalar evaluations, memory `O(1)` (or `b`
   bits); strictly worse than rho.

Consequently, using only known generic SAT algorithms, the circuit route is
**worse than rho**, not merely lacking an `n^(1/3)` improvement. To beat rho
would require a solver exploiting the specific arithmetic/elliptic structure in
a way not captured by these bounds.

### 2.1 Tensor-network contraction

View the unrolled circuit as a tensor network.

- At the word level each ladder step passes `O(1)` field elements (e.g.
  `(X,Z)` on Montgomery x-only), so the chronological pathwidth is `Theta(b)`
  field bits (or `O(1)` words of domain `p`). Naive transfer-matrix/dynamic
  programming contraction along the `b` steps costs `2^{Theta(b)}` time and
  memory (`n`-scale) — i.e. exhaustive evaluation, not sub-rho.
- Cutting at the midpoint leaves at most `2^{b/2}` distinct boundary states.
  Exploiting linearity (`[prefix*2^k + suffix]G = [prefix]2^k G + [suffix]G`)
  recovers the usual meet-in-the-middle/rho collision search at `2^{b/2}` time
  (and `2^{b/2}` memory for the plain table), not below rho.
- The Boolean gate-level tensor network has width at least the state bits at a
  chronological cut; internal multiplication gadgets add only bounded-width
  local tensors. No contraction order with `o(b)`-scale exponent is known, and
  the boundary-rank/state arguments above cap the straightforward contraction
  at the generic rho scale.

This is a structural/heuristic obstruction, not a proved lower bound against
all tensor-network contraction algorithms.

### 2.2 Local search

The input space has size `2^b` (or `n`). For a fixed non-identity target, the
x-only condition `x([x]G) = x(Q)` has at most two solutions modulo `n`
(`x = ±log_G Q`); the full-coordinate condition has one. Random sampling
therefore succeeds with probability at most `2/n ~ 2^{-b+1}`; memoryless
random search needs expected `Omega(2^b)` circuit evaluations. Flipping input
bit `i` shifts the candidate point by `±2^i G`; a group-aware local move is
just a small multiple of `G`. The coordinate landscape behaves pseudorandomly
(no known gradient), and the known group-aware collision methods are
rho/BSGS-type, i.e. `n^{1/2}` time. A rigorous lower bound for arbitrary local
search is not available; this is a heuristic/algorithmic assessment.

---

## 3. Algebraic degree and algebraic immunity: exact toy evidence

The toy uses prime-order subgroups of Montgomery curves

```
E_A: y^2 = x^3 + A x^2 + x (mod p),   p = 2^B - c (c small),   #E_A(F_p) = 4n, n prime
```

for `b = n.bit_length() = 6,7,8,9,10,11`. Full truth tables over all `2^b`
bit assignments give exact ANF/degree/AI values. `Fp_deg` is the multilinear
degree over `F_p` after substituting `k = sum k_i 2^i`; `F2_bit_deg` is the
ANF degree of each output coordinate bit over `F_2`; AI is the algebraic
immunity of each coordinate bit (minimum degree of a nonzero annihilator of
the bit or its complement).

| p | A | n | b | B | #E=4n | Fp degree (x,y) | F2 bit degree min/mean/max | AI min/mean/max |
|---:|---:|---:|---:|---:|---:|---|---|---|
| 127 | 10 | 37 | 6 | 7 | 148 | (6,6) | 5 / 5.64 / 6 | 2 / 2.79 / 3 |
| 251 | 38 | 67 | 7 | 8 | 268 | (7,7) | 6 / 6.38 / 7 | 3 / 3.00 / 3 |
| 509 | 20 | 131 | 8 | 9 | 524 | (8,8) | 7 / 7.50 / 8 | 3 / 3.94 / 4 |
| 1021 | 4 | 269 | 9 | 10 | 1076 | (9,9) | 8 / 8.35 / 9 | 4 / 4.05 / 5 |
| 2039 | 74 | 523 | 10 | 11 | 2092 | (10,10) | 9 / 9.36 / 10 | 5 / 5.00 / 5 |
| 4093 | 4 | 1031 | 11 | 12 | 4124 | (11,11) | 10 / 10.50 / 11 | not measured |

Interpretation:

- The `F_p` multilinear degree of both coordinates is **exactly `b`**, the
  maximum possible for a function of `b` Boolean variables. There is no degree
  collapse.
- Every tested coordinate bit has ANF degree `b-1` or `b` (min `b-1`, max `b`).
  No low-degree Boolean equations appear.
- AI is broadly near the generic `floor(b/2)..ceil(b/2)` band (and reaches the
  general upper bound `ceil(b/2)` at even `b=6,8,10`), but the audit notes the
  table itself has minimum AI `2` at `b=6` (`floor=3`) and `3` at `b=8`
  (`floor=4`): quadratic/cubic annihilators exist for some bits. Thus “no
  low-degree annihilator” must be qualified; only constant/linear annihilators
  are excluded in these tiny tests, and individual-bit AI is not a circuit
  lower bound.
- Caveat: these are properties of individual output-bit functions, not lower
  bounds for solving the full circuit/system. They are necessary-condition
  checks against obvious low-degree algebraic attacks; random balanced
  functions show similar values. For `b=11` AI was not computed to keep the
  script runtime small.

Direct dense polynomial/Macaulay attacks face the corresponding blow-up:
working in `F_p[w,k]/(k_i^2-k_i)` with the `2^b`-monomial Boolean quotient, or
bit-blasting the circuit to `S = O(b^3)` quadratic Boolean equations, gives
Macaulay matrices whose monomial count at solving degree `D` is
`binom(S+D, D)` (or `sum_{i<=D} binom(b,i)` in the quotient). At
cryptographic `b`, even `D = b/2` already has `Theta(2^b)` columns; XL/F4/lex
Gröbner offer no feasible route. This is the same circuit-elimination failure
already seen for projective Edwards quadratic encodings in
`PROJECTIVE_EDWARDS_CIRCUIT_TOY.md` (32 variables at `m=3,B=2` already timed
out in F4 >30 s).

---

## 4. SAT toy: solver vs exhaustive baseline

Model: x-only Montgomery ladder as a `QF_BV` bit-vector circuit over `B`-bit
words, with explicit carry-fold reduction modulo `p = 2^B - c` and final
constraint `X0 = target_x * Z0 mod p`. Solved by Z3 `5.5.0` with
`1200 ms` timeout per target, three deterministic targets per size. Timeouts
are reported as `unknown`; no warm-start/known-answer push was used.

| b | p | n | targets solved (1.2 s limit) | SAT solve times (s) | SAT conflicts | exhaustive brute baseline |
|---:|---:|---:|---|---|---|---|
| 6 | 127 | 37 | **3/3** | 0.917, 0.888, 0.575 | 114, 903, 242 | 7.0 adds, ~8 µs avg |
| 7 | 251 | 67 | **0/3** original run; audit rerun **1/3** at 1.150 s (conflicts 37, verified `k=100`); flaky/borderline | original all `unknown` at 1.2 s; audit one solved 1.150 s | 34, 33, 280 (incomplete runs); audit solved run 37 | 12.0 adds, ~17 µs avg |
| 8 | 509 | 131 | **0/3** | all `unknown` at 1.2 s | not reported on timeout | 22.7 adds, ~22 µs avg |

At `b=6` the SAT solver returns valid representatives `k` (verified by affine
`[k]G`; because `k` ranges over `2^b` and the model is x-only, returned values
can be congruent modulo `n` or negatives, e.g. `55 ≡ 18 (mod 37)`). In the
original run `b=7` and `b=8` solved no instance within 1.2 s, while exhaustive
scalar addition takes microseconds. The audit rerun found `b=7` is flaky:
one target solved at 1.150 s (37 conflicts, verified `k=100`), so “0/3” is
not stable at `b=7`; `b=8` remained 0/3. This is a tiny exact toy, not a
cryptographic benchmark; the SAT route is already far behind brute force at
7–8 bits, but the `b=7` timing should not be overinterpreted.

---

## 5. Bit-security / cost model and comparison

Let `n ~ 2^b`. The table is an order-of-magnitude model; all circuit numbers
are for the Montgomery x-only ladder with schoolbook multiplication unless
noted.

| method | time | memory | preprocessing / notes |
|---|---|---|---|
| Pollard rho | `~1.25 n^(1/2) = 2^{b/2+0.32}` group adds | `O(1)` group elements | no preprocessing; best generic baseline |
| exhaustive scalar scan | `n = 2^b` scalar steps | `O(1)` | trivial baseline |
| BSGS / generic precomputed table | `T` per target, table `M`, `M*T >= n`; `T=n^(1/2)` at `M=n^(1/2)` | `M` entries | `T=n^(1/3)` needs `M=n^(2/3)` table/setup (excluded tradeoff) |
| Boolean circuit + CDCL SAT | `2^{Theta(S)}` generic worst case; `S=O(b^3)` schoolbook or `O(b^2 log b)` fast mult | explicit CNF `Theta(S)` gates: `~10^8` core ANDs (~`10^8`–`10^9` gates) at `b=256`; rough estimate tens of GB | circuit compile `O(S)`, no target table; per-target solve bottleneck |
| Boolean circuit + generic 2026 3-SAT | `2^{O(b^3 loglog b/log b)}` schoolbook; `2^{O(b^2 loglog b)}` fast mult | polynomial space possible in theory; astronomical constants | still far above `2^b`, hence far above rho `2^{b/2}` |
| arithmetic circuit over `F_p` + Gröbner/XL | `Theta(b)` quadratic equations/variables; no feasible general bound; dense Macaulay blow-up | large matrices / sparse linear algebra | toy shows maximal degree/AI; no structural low-degree collapse |
| tensor-network contraction | naive `2^{Theta(b)}`; midpoint cut recovers at best `2^{b/2}` MITM/rho | naive `2^{Theta(b)}`; midpoint table `2^{b/2}` | no sub-rho contraction known |
| local search over `x` | `Omega(2^b)` random/black-box attempts; heuristic no gradient | `O(b)` | group-aware search returns to rho-type walks |

At `b=256`:

```
rho:                   ~2^128.3 group operations, tiny memory
target cube-root:       ~2^85.3  group operations (if an algorithm existed)
circuit size:           ~2^27.3 core ANDs (10^8 scale), billions of CNF clauses
generic SAT upper bound: log2(time) <= O(1) * 10^7--10^8 bits (hidden constant; useless)
```

**Preprocessing/per-target accounting.** Circuit construction and bit-blasting
cost `O(S)` once per curve/target-independent part; the target enters only in
one or two output constants. That preprocessing is small and gives no
substantial table or speedup. Any attempt to precompute partial scalar states
to speed per-target inversion becomes a generic BSGS/table tradeoff
(`M*T >= n`): an `n^(1/3)` per-target method needs an `n^(2/3)` table/setup,
which is excluded and impractical. Thus total time is dominated by the
per-target solver and does not have an `O(n^(1/3+o(1)))` tradeoff.

**Bit-security statement.** Under the generic solver models above, the circuit
route gives at best rho-level security (`b/2` bits) if all overhead is
ignored, and practically much less (worse time than rho) because the bit-level
circuit is huge. No credible mechanism found reduces the exponent below
`1/2`; there is no evidence for `1/3`. This applies to general prime-order
curves such as P-256, secp256k1 and Curve25519. Special families with known
endomorphisms (GLV) or small embedding degree/anomalous order are separate and
do not give a general prime-field algorithm.

---

## 6. Lower bounds, ETH-style statements, and honest limits

- **Nechaev–Shoup generic lower bound:** any generic group algorithm needs
  `Omega(n^(1/2))` group operations, even with preprocessing advice in the
  relevant model. A circuit/SAT attack is *non-generic* (it uses the bit
  representation of `F_p`), so that lower bound does not rule it out. It is
  therefore not a proof against this option.
- **Circuit-SAT / complexity lower bounds:** circuit inversion is NP-complete
  in general. No superpolynomial lower bound is known for the specific
  invertible map `x -> x([x]G)`, and proving one would be a major circuit
  lower bound. After the 2026 subexponential 3-SAT results (see
  `AI_PAPERS_REVIEW.md`), ETH and SETH cannot be invoked to claim
  `2^{Omega(b)}` hardness for a polynomial-size circuit. In particular, the
  negative verdict here is **not** “proved impossible”; it is “no algorithm
  and strong structural/empirical obstructions.”
- **Why not a linear-size circuit loophole?** If one found an `O(b)`-gate
  Boolean circuit (or a solver that works directly on the `Theta(b)`-word
  arithmetic circuit with exponent linear in `b`), generic subexponential SAT
  could in principle be relevant. The standard bit-blasted circuit is
  `Theta(b^2 log b)`–`Theta(b^3)` gates, which makes the generic bound
  superlinear in `b`. Whether a substantially smaller circuit exists or
  whether word-level structure helps a specialized algebraic solver is open,
  but neither is supplied by the scalar-multiplication circuit itself.
- **2026 tensor/counting-engine work** is not re-evaluated here per scope.
  Existing reviews (`AI_PAPERS_REVIEW.md`, `RESEARCH_FRONTIER_STATUS_20261215.md`)
  already classify it as asymptotic/galactic for practical prime-field ECDLP.

**Would-be breakthrough:** a compact algebraic representation of the
scalar-multiplication circuit with degree `o(b)` (or a solver whose running
time is `2^{o(b)}` directly, e.g. exploiting the group law to split the
circuit into `b/3`-sized independent pieces), or a special family with an even
smaller circuit. None is known, and the toy degree/AI tests show no sign of
low degree at small sizes.

---

## 7. Files and reproducibility

- `circuit_algebraic_toy.py`: exact truth-table ANF/AI, Z3 `QF_BV` model,
  exhaustive tiny baseline (run time ~13 s, under the 60 s limit).
- `circuit_algebraic_output.txt`: captured run output, including fixture
  generators, ANF/AI table, SAT table and brute-force baseline.

Reproduce with:

```powershell
python circuit_algebraic_toy.py
```

**Final verdict:** circuit/algebraic cryptanalysis of bit-encoded scalar
multiplication is a valid non-generic framing and is not excluded by
Nechaev–Shoup, but it does **not** yield a practical sub-rho, sub-exponential,
or `O(n^(1/3+o(1)))` ECDLP algorithm. The circuit is polynomial-size in `b`
with exponent 2–3, its algebraic degree is maximal in toy tests, its
coordinate-bit algebraic immunity is near-maximal, and generic SAT/tensor/local
search methods are no better than brute force or rho. **Negative; record as an
exhausted option unless a new compact-circuit or word-level algebraic-solver
breakthrough is supplied.**
