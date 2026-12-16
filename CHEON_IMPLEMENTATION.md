# Cheon's auxiliary-input ECDLP algorithm — implementation and verification

**Reference:** Jung Hee Cheon, "Discrete Logarithm Problems with Auxiliary
Inputs", EUROCRYPT 2006 / Journal of Cryptology 2010.

**Implementation:** `cheon_ecdlp_toy.py`
**Output:** `cheon_ecdlp_output.txt`

## What was implemented

The `n - 1` case of Cheon's algorithm, on prime-order elliptic-curve
subgroups `G = <P>` of order `n`:

- Input: `P`, `Q = [alpha]P`, primitive root `zeta` of `F_n^*`, and the
  **auxiliary point** `H = [alpha^d]P` where `d | n - 1`.
- Stage 1: write `alpha = zeta^k (mod n)` and find `k mod M`,
  `M = (n-1)/d`, by BSGS of size `O(sqrt(M))` using
  `H = [c^k]P`, `c = zeta^d mod n`.
- Stage 2: write `k = k0 + M*k1` with `0 <= k1 < d`; find `k1` by BSGS of
  size `O(sqrt(d))` using `eta = zeta^M mod n`.
- Recover `alpha = zeta^k mod n`, verify `[alpha]P = Q`.

The toy curves were deliberately generated so `n - 1 = d*q` with a known
divisor `d ≈ n^(1/3)`, `n` prime, and `E: y^2 = x^3 - x` over `F_p`,
`p = 4n - 1` (giving a prime-order subgroup of order `n`).  The experiment
generates `H` from the secret `alpha` only to test the algorithm; recovering
`H` from `P,Q` is not part of the algorithm and is not known to be possible
in general.

## Verified result (`cheon_ecdlp_output.txt`)

```
bits=18 n=129023       d=62   M=2081    m1=46   m2=8  scalar-mults=83.2   [1.65 n^(1/3)] solved=5/5
bits=24 n=7586687      d=158  M=48017   m1=220  m2=13 scalar-mults=281.6  [1.43 n^(1/3)] solved=5/5
bits=30 n=425077727    d=614  M=692309  m1=833  m2=25 scalar-mults=1465.6 [1.95 n^(1/3)] solved=5/5
bits=36 n=20497256603  d=2342 M=8752031 m1=2959 m2=49 scalar-mults=3977.2 [1.45 n^(1/3)] solved=5/5

Log-log slope of scalar multiplications vs n : 0.332 (theory 1/3 = 0.333)
```

All 20/20 random instances were recovered and verified.

## Important limitation

Cheon's algorithm is a genuine non-Bernstein **O(n^(1/3))-exponentiation**
algorithm for elliptic-curve groups, but only in the **auxiliary-input
model**. Standard ECDSA/ECDH public keys contain only `P` and `Q = [alpha]P`;
the point `H = [alpha^d]P` is not available from those, and computing it
would solve/require the ECDLP-level problem. Therefore this is not a break of
standard P-256/secp256k1/Curve25519 ECDLP and not the rumored practical attack.

## Reproduction

```powershell
python cheon_ecdlp_toy.py
```
