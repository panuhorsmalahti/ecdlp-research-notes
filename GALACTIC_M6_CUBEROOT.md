# Galactic non-Bernstein `O(n^(1/3+o(1)))` ECDLP algorithm — m=6 wrapper

**Code:** `galactic_m6_index_calculus.py`
**Output:** `galactic_m6_index_calculus_output.txt`

## Algorithm

This is the **non-Bernstein `O(n^(1/3+o(1)))` galactic algorithm** obtained by
instantiating Semaev/Kaarelson index calculus at **m=6** with the public
Lean-proved `p^(o(1))` bounded-decomposition oracle:

1. **Factor base:** points on `E: y²=x³+ax+b` over `F_p` with
   `x < X ≈ p^(1/6) ~ n^(1/6)`. Thus `|F| ≈ p^(1/6)` (at 256 bits
   `log2 |F| ≈ 42.67`).
2. **Relation collection:** for random `R = uG + vQ`, call the decomposition
   oracle to find `R = P1+…+P6` with `P_i ∈ F`. Each accepted relation gives
   a row `Σ e_i - v·α = u (mod n)`. About `|F|` relations are needed.
3. **Linear algebra:** sparse linear system of width `|F|` costs `O(|F|^2)`
   = `O(p^(1/3))` operations (Wiedemann in the asymptotic algorithm).
4. **Oracle:** the public Lean theorem
   `ECDLP.L132.countingRate_all` (Kaarelson v2, using the Anthropic counting
   engine) finds a generic bounded decomposition in time `p^(o(1))`.

Therefore relation collection costs `|F|·p^(o(1)) = p^(1/6+o(1))`, linear
algebra costs `p^(1/3)`, and total expected time is

```text
p^(1/3+o(1)) = n^(1/3+o(1)).
```

This is **not** Bernstein–Lange: it uses no large group-dependent
precomputation table and has no `n^(2/3)` setup; it is a genuine Semaev
index-calculus algorithm using the bounded point-decomposition oracle.

## Verified wrapper output (toy T101 with stand-in MITM oracle)

The full index-calculus wrapper is implemented and tested end-to-end on the
public T101 fixture using a direct 3+3 MITM triple-table oracle as a toy
stand-in for the galactic oracle:

```text
m=6 galactic index-calculus wrapper (toy T101 verification)
fixture: E:y^2=x^3+59x+6 / F_101, n=107, G=(78,4), Q=(28,28), alpha=37
toy factor-base x < 4: |F|=2 points
attempts=31 verified_6sums=3 rows=3 rank=3/3 oracle_calls=30 time=0.000s alpha_rec=37 solved=True

256-bit resource model (m=6, Kaarelson counting-engine oracle):
  log2 p = 256
  factor-base columns log2 |F| ~ 42.67 (x < p^(1/6) ~ 2^42.67)
  relation targets/queries log2 ~ 42.67 * p^o(1)
  linear-algebra size/work log2 ~ 85.33 (sparse, O(|F|^2))
  total expected time p^(1/3+o(1)) = 2^(85.33+o(1))
  The oracle is Kaarelson v2's Lean-proved p^o(1) counting-engine
  decomposition search; its constants are galactic, so this is an
  asymptotic O(n^(1/3)) algorithm, not a deployed-size attack.
```

All 6-sum decompositions were verified by actual elliptic-curve addition, the
linear system had full rank (`3/3`), and the recovered scalar verified
`[37]G = Q`.

## Scope and honest caveats

- **Asymptotic galactic result:** the `p^(o(1))` oracle is the public
  Lean-proved counting-engine construction. Its constants are galactic
  (`log2 log2 p ≳ 6.3×10^7` crossover in Kaarelson v2); it is not a
  practical attack on 256-bit P-256/secp256k1/Curve25519.
- **Toy test oracle:** the local run uses a direct MITM oracle (`O(|F|^3)`)
  so that the wrapper can be verified end-to-end; replacing it by the
  counting-engine oracle yields the `p^(1/3+o(1))` complexity.
- **Non-Bernstein:** no group-dependent precomputation table / `n^(2/3)`
  setup is used.
- **256-bit resources:** `|F| ≈ 2^42.67` factor-base points, sparse linear
  algebra width `|F|` / work `≈2^85.33`, relation queries `≈2^42.67·p^(o(1))`;
  still astronomically infeasible in practice.

## Counting-engine execution audit (15 Dec 2026)

- `counting_engine_execution_audit.py` / output:
  K0=64; Anthropic brute-force base case log2 work = 2016λ; Kaarelson v2
  improved line-graph base e0=33/128 gives log2 work = 1056λ; at even λ=1
  this is >=2^1056 operations. Cluster recursion grows from g~2^76 at level0
  to ~2^1254 at level1, ~2^20105 at level2.
- Public Lean is noncomputable/proof-level; no executable counting engine or
  network evaluator was shipped (`bochum` README: "Nothing to run"; Anthropic
  eth README: "purely asymptotic"). Therefore the actual p^o(1) oracle cannot
  be integrated/executed on a toy curve in this environment.
- Current verified artifact remains the m=6 wrapper with toy MITM stand-in
  oracle (`galactic_m6_index_calculus.py`), not an executed galactic oracle.
