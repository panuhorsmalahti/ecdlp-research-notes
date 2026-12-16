# p-adic lift / formal-group linearization toy: anomalous vs non-anomalous prime-order curves

Code: `padic_lift_smart_toy.py` · output: `padic_lift_smart_output.txt`

## Hypothesis tested

The anomalous-curve Smart/SSSA attack lifts `E/F_p` to `E(Z/p^2)`, computes
`[p]P~` (which reduces to `O`, hence lies in the formal group `E_1`), takes the
formal parameter `t=-x/y` and recovers `k` from `t([p]Q~)/t([p]G~) mod p`.
Since `#E(F_p)=p` for anomalous curves, this is polynomial time, but applies
only to trace-1 curves.

**Question:** can the same `p`-adic lift linearization be generalized to an
arbitrary prime-order prime-field curve by replacing `p` with `n=#E(F_p)`,
using `[n]P~ ∈ E_1`?  We implement the general `[n]`-linearization over
`Z/p^2` for both anomalous (`n=p`) and non-anomalous (`n≠p`, `n` prime) toy
curves, and vary the arbitrary coordinate lifts.

## Derivation

Let `Q = kG` in `E(F_p)`, choose arbitrary lifts `G~,Q~ ∈ E(Z/p^2)` and write
`R = Q~ − kG~ ∈ E_1` (because both reduce to `Q=kG`).  Since `[n]G~` and
`[n]Q~` reduce to `O`, they lie in `E_1`.  The formal logarithm is a
homomorphism `E_1 → pZ/p²Z` and is `log_F(t) ≡ t mod p²` for short
Weierstrass (higher terms are divisible by `p²`).  Writing
`L_P = log_F(t([n]P~)) = p·B_P mod p²` with `B_P ∈ F_p`, we have

```
[n]Q~ = k[n]G~ + [n]R
L_Q  = k L_G + n·log_F(R)        (mod p²)
B_Q  = k B_G + n·c               (mod p)
```

where `c = log_F(R)/p mod p` depends on the arbitrary lifts.

- **Anomalous (`n=p`):** provided `B_G≠0`, `n·c ≡ 0 mod p`, so
  `B_Q/B_G = k mod p` for every choice of lifts.  This is the standard
  Smart/SSSA phenomenon.  If `B_G=0` (i.e. `[p]G~=O mod p²`), the mod-`p²`
  ratio is `0/0` and higher precision is needed; the audit found the rare
  counterexample `p=13,a=1,b=6` (`#E=13`).  All three fixtures below have
  `B_G≠0` on all lifts (`B_G=57,192,426` respectively, independent of lift).
- **Non-anomalous prime `n≠p`:** `n mod p ≠ 0`, so the `[n]`-ratio is
  `k + n·c/B_G mod p` when `B_G≠0`; the arbitrary-lift error varies with
  `G~,Q~`.  It vanishes only for *compatible* lifts satisfying
  `Q~ = kG~` exactly (`c=0`), or is undefined if `B_G=0`; for independent
  lifts it is nonzero and varies with `G~,Q~`.  It does not cancel by using
  higher p-adic precision or multiplying the scalar by further powers of
  `p` (the relative error has the same p-adic valuation as `B_G`).  The lift
  trick does not recover `k` generically.

## Executed checks

Arithmetic is exact in Jacobian coordinates over `Z/p²` (no division except
by units `Y` and `2y` via modular inverses), and the lifted point is checked
to lie on the lifted curve.  Five lift perturbations are used per fixture:
three deterministic `(α_G,α_Q)` pairs `(1,3),(2,1),(3,2)` and two seeded
pseudorandom pairs; the five `α_G` values (and five `α_Q` values) are
distinct, so there are five distinct `G~` lifts.  `Q=[k]G mod p` is computed
independently in `E(F_p)` and `#E(F_p)` is verified by direct point counting.

### Anomalous fixtures (`#E=p`, trace 1)

| fixture | p | a | b | n | G | k | Q | B_G (all lifts) | recovered `[p]`-ratios (5 lifts) | exact all lifts? |
|---|---:|---:|---:|---:|---|---:|---|---:|---|---|:--:|
| A101 | 101 | 1 | 69 | 101 | (1,24) | 37 | (25,8) | 57 | `[37,37,37,37,37]` | yes |
| A211 | 211 | 53 | 155 | 211 | (1,93) | 89 | (4,3) | 192 | `[89,89,89,89,89]` | yes |
| A1009 | 1009 | 92 | 667 | 1009 | (2,394) | 333 | (316,416) | 426 | `[333,333,333,333,333]` | yes |

### Non-anomalous prime-order fixtures (from earlier cycles)

| fixture | p | a | b | n | G | k | Q | `[n]`-ratios (5 lifts) | matches true k | distinct ratios |
|---|---:|---:|---:|---:|---|---:|---|---|---|:--:|---:|
| T101 | 101 | 59 | 6 | 107 | (78,4) | 53 | (16,20) | `[42,49,13,55,95]` | 0/5 | 5 |
| T211 | 211 | 166 | 158 | 227 | (155,121) | 89 | (77,93) | `[172,41,68,161,121]` | 0/5 | 5 |
| T1009 | 1009 | 1 | 14 | 1013 | (0,425) | 333 | (231,195) | `[532,30,343,389,249]` | 0/5 | 5 |

Every anomalous fixture returned the correct `k` for all five lifts with
`B_G≠0`; every non-anomalous fixture produced a different, lift-dependent
ratio (with `B_G≠0` in all sampled lifts) and never the true `k`.

## Accounting / scope

- **Curve families:** anomalous `#E(F_p)=p` (trace 1) is a known special
  family attacked in polynomial time by Smart/SSSA (not an original attack
  and not applicable to standard curves such as P-256, secp256k1, Curve25519,
  where `n≠p`).  The non-anomalous test shows the `[n]`-linearization does
  not extend to generic prime-order prime-field curves.
- **Cost:** the implemented `[n]` computation uses `O(log n)` group operations
  in `E(Z/p²)` per target (each a constant number of multiplications mod
  `p²`), memory `O(1)`; no preprocessing table, relation collection, linear
  algebra, or multi-target reuse.  The point counts to select/verify fixtures
  are `O(p log p)` field operations—exponential in `log p`, toy-only, not part
  of a generic DLP algorithm.  Anomalous recovery takes `O(log p)` group
  operations per target (when `B_G≠0`), but only on the special trace-1
  family; non-anomalous recovery fails.
- The formal-log identification `log_F(t)≡t mod p²` and Smart/SSSA mechanism
  are standard; the executable novel content here is the exact lifted
  arithmetic and the explicit lift-variation falsification of the generalized
  `[n]` recurrence.  No heuristic or unproved assumption is used.
- **Limitation:** the test uses only lifts mod `p²` and scalar `[n]`; the
  derivation shows multiplying by further `p`-powers / using higher precision
  does not change the relative lift error for non-anomalous curves, but no
  non-lift (e.g. canonical-lift/Frobenius) generalization is ruled out.  The
  anomalous `B_G=0` case (`[p]G~=O mod p²`) is not handled by the mod-`p²`
  ratio and requires higher p-adic precision (audit counterexample `p=13`,
  `a=1,b=6`, not among the three fixtures).

**Verdict:** negative for generic curves, positive only for the known
anomalous special family.  No sub-rho or `n^{1/3}` algorithm for practical
prime-field ECDLP follows; the objective remains open.
