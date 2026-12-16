# Coordinate-bit parity predictor probe on secp256k1-like toy curves

**Code:** `parity_coordinate_bias_toy.py`
**Output:** `parity_coordinate_bias_output.txt`

## Candidate tested

A non-generic parity-oracle route: predict the least-significant bit of
`k = log_G(P_k)` from a feature of the point `P_k = [k]G` (or its Weierstrass
zeta value). If such a predictor had non-negligible correlation with `k mod 2`,
the Lauter–Stange halving reduction would recover `k` in polynomial time.

For `E: y² = x³ + 7 mod p` (secp256k1-like) with prime order `n`, the exact
correlation measured is

```text
corr(f) = 1/(n-1) * sum_{k=1}^{n-1} (-1)^k * (-1)^{f([k]G)}
```

Accuracy is `1/2 + corr/2`.

## Verified output

```text
p=   163 n=   139 corr_xlsb=+0.0000 corr_ylsb=+0.1594 corr_yhigh=-0.0725 |corr_ylsb|*sqrt(n)=1.880
p=  2089 n=  2143 corr_xlsb=+0.0000 corr_ylsb=+0.0215 corr_yhigh=-0.0215 |corr_ylsb|*sqrt(n)=0.994
p=  8209 n=  8293 corr_xlsb=+0.0000 corr_ylsb=-0.0178 corr_yhigh=+0.0193 |corr_ylsb|*sqrt(n)=1.625
p= 32803 n= 32497 corr_xlsb=+0.0000 corr_ylsb=-0.0004 corr_yhigh=+0.0112 |corr_ylsb|*sqrt(n)=0.067
p=131251 n=130579 corr_xlsb=+0.0000 corr_ylsb=-0.0029 corr_yhigh=+0.0022 |corr_ylsb|*sqrt(n)=1.057

p=163 n=139 corr_zeta_lsb=-0.1014 corr_zeta_msb=-0.0435 |corr_lsb|*sqrt(n)=1.196
```

## Interpretation

- `corr_xlsb = 0` exactly for every curve: `x(-P)=x(P)` while
  `(-1)^{n-k} = -(-1)^k` for odd `n`, so all x-only features cancel.
- `y`-bit correlations are nonzero only at the `O(1/sqrt(n))` scale:
  `|corr|*sqrt(n)` stays near a small constant, consistent with the
  Weil/Fourier-transfer scale. It decays from `~0.16` at 139-bit order to
  `~0.003` at 130k order.
- The finite-field Weierstrass zeta lowest-bit correlation is likewise
  `O(1/sqrt(n))` at toy size (`corr=-0.101` at `n=139`).

At `n ≈ 2^256` a `1/sqrt(n)` correlation is `~2^-128`, useless for halving.
The halving reduction needs a constant-bias predictor, not a vanishing one.
This probe rules out the tested coordinate/ζ parity candidates; it is not an
ECDLP algorithm or a cube-root attack.

## Note on Kaarelson v2

The public `Slait/fast-ecdlp` v2 paper does contain a Lean-proved
`p^(o(1))` bounded Semaev decomposition oracle via the Anthropic counting
engine, giving asymptotic `p^(2/m+o(1))`. Its own Section 11 states the
constants are galactic (crossover `log2 log2 p ≥ 6.29×10^7`), and lists tested
practical routes (meet-in-the-middle, character sums, Coppersmith, separator
counting, cheaper networks) that did not improve it. This confirms that an
asymptotic oracle exists publicly, but no practical bounded-decomposition
oracle at 256-bit parameters is available.
