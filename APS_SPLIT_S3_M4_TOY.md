# APS m=4 split-S₃ pair-root hash-join — end-to-end tests through 24-bit prime-order curves

**Code:** `aps_split_s3_m4_toy.py`
**Output:** `aps_split_s3_m4_output.txt`

## Candidate implemented

The Dec 14 `isogeny-labs/crypto` lead **L4**: an exact, non-F4 APS m=4
relation finder using the identity

```text
S₄(x₁,x₂,x₃,x₄) = Res_Y(S₃(x₁,x₂,Y), S₃(x₃,x₄,Y)).
```

For a random labeled factor base `R_i = [u_i]G + [v_i]Q` split into four
equal parts `V₁…V₄`:

1. For every pair in `V₁×V₂`, solve the quadratic `S₃(x₁,x₂,Y)=0` over
   `F_p` or `F_{p²}` and hash the canonical roots.
2. Do the same for `V₃×V₄` and join on equal root keys.
3. For each collision, verify all 16 signed 4-sums by actual EC addition.
4. Any accepted zero-sum gives `A·G + B·Q = O`; if `B ≠ 0`, recover
   `α = −A/B mod n`.

## Verified output

```text
T101  p=     101 n=     107 s= 8 part= 2 attempts=  1 pair_tab=   16 time=0.000s solved=True
T211  p=     211 n=     227 s= 8 part= 2 attempts=  4 pair_tab=   16 time=0.000s solved=True
T1009 p=    1009 n=    1013 s= 8 part= 2 attempts=  7 pair_tab=   16 time=0.002s solved=True
T16   p=   65353 n=   65003 s=24 part= 6 attempts=  8 pair_tab=  144 time=0.014s solved=True
T20   p=  550813 n=  550657 s=36 part= 9 attempts= 13 pair_tab=  324 time=0.038s solved=True
T24a  p=16777199 n=16782299 s=88 part=22 attempts= 19 pair_tab= 1934 time=0.209s solved=True

Solved 6/6 fixtures end-to-end.
log-log slope of pair_table_entries vs n: 0.416
log-log slope of time vs n: 0.584
```

All six full discrete logarithms on public prime-order fixtures up to
`n ≈ 16.8M` were recovered and verified by `[α]G = Q`.

## Scaling limit and 256-bit resource estimate

- The obvious intended scaling is `s = Θ(n^(1/4))` and each pair table
  `Θ((s/4)²) = Θ(n^(1/2)/16)`, i.e. generic square-root complexity. The
  measured finite-size slopes are affected by rounding `s` and retry counts.
- At 256 bits: `s ≈ (3·2^256)^(1/4) ≈ 2^64.3`, so each pair table has about
  `(s/4)² ≈ 2^124.3` entries. Time and memory are `~n^(1/2)`, far beyond
  practicality and **not** `n^(1/3)`.
- This is an exact non-generic algebraic relation finder and a useful baseline,
  but not a bounded Semaev cube-root oracle.
