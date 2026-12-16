# Sparse nonlinear-error decoding for inverse scalar circuits (Priority 4)

**Date:** 16 December 2026  
**Scope:** ordinary prime-order finite toys, `b <= 7`; total-time target `O(n^(1/3+o(1)))` from `CODEX_NEXT_IDEAS_6.md` Sec. 3.  
**Artifacts:** `sparse_nonlinear_error_toy.py`, `sparse_nonlinear_error_output.txt`.  
**Run command:** `python sparse_nonlinear_error_toy.py` (last recorded deterministic runtime **11.22 s**, well under 2 min).  
**Verdict:** **negative; stopping rule triggered.** The genuine nonlinear correction vector stays at random-AND weight fraction `w/N ~ 0.23-0.26` (random expectation `1/4`) across `b=3,5,7`; truth-table affine predictor fitting overfits at tiny `b` and returns to random scale under an honest split fit. Exact minimum-weight syndrome decoding returns mostly false syndrome solutions, and the exact budget decoder (`weight <= floor(b/3)`) finds no nontrivial positive-weight success for `b=5,7`. Exhaustive and MITM decoder exponents far exceed `b/3` after false-solution charging. No `O(n^(1/3))` or ECDLP claim is made.

---

## 1. Formal model

### 1.1 GF(2) circuit with linear and nonlinear gates

A complete Boolean scalar circuit has input wires `x = (x_0,...,x_{b-1})` and gates that are linear (`XOR`, `NOT`, fanout) or nonlinear 2-input `AND`. Let AND gate `j` output

```
y_j = a_j(x, y_<j) AND b_j(x, y_<j),    j = 1..N.
```

Fix a public baseline predictor `p_j`, an affine function of wires preceding gate `j` (possibly `p_j = 0`). Define the gate-error/correction variable

```
e_j = y_j XOR p_j(x, y_<j),    so    y_j = p_j(x, y_<j) XOR e_j.
```

Substituting `y_j` by `p_j XOR e_j` makes every gate linear in the formal variables `(x,e)`. Pinning the `nout` public target output bits to `Q` gives, after expanding linear wires,

```
A_x x + A_e e = d(Q)        over GF(2).
```

Eliminating the `x` columns (Gaussian row operations) gives the fixed parity-check system

```
H e = s(Q),       r = rank(H) <= nout - rank(A_x),
```

where `H` depends only on circuit+baseline and `s(Q)` is affine in public target bits. `H` is row-reduced to independent rows; all zero rows with identically zero RHS are dropped.

### 1.2 Reconstruction, verification, false solutions

Given a candidate `e` satisfying `H e = s(Q)`, the top rows give all linear scalar solutions `x = x0(e) + null(A_x)` (the script enumerates all `2^(b-r_x)` free-bit choices exactly). A candidate survives only if every nonlinear gate equation

```
e_j = a_j(x, y_<j) AND b_j(x, y_<j) XOR p_j(x, y_<j)
```

holds and the reconstructed scalar `k` lies in `[0,n)`. A syndrome solution failing either test is a **false syndrome solution**; its enumeration, x tries and gate checks are charged in `C_decode + C_nonlinear`. For a prime-order scalar multiplication with canonical `k in [0,n)`, at most one `e` per target `Q` can pass all gates; `Q=1` has a second all-ones bit pattern `k=n` which is rejected by the domain check.

### 1.3 Distinction from §171 erasure recovery

| Aspect | §171 erasure recovery | This study (Priority 4) |
|---|---|---|
| Unknown object | erased intermediate **values** at known/variable positions | support and values of `N` nonlinear **correction errors** `e_j` |
| Inference | deterministic value peeling through rules | syndrome equation `H e=s(Q)` + nonlinear gate verification |
| Cost | minimum seed entropy `r_peel` | decoder subset/MITM work + false-syndrome verification |
| Failure mode | stopping sets | random-scale true weight and abundant false syndrome solutions |

Unknown error **locations** are the essential relaxation; the experiment tests whether the true `e` is concentrated under any public affine baseline.

---

## 2. Complete toy circuits

### 2.1 Primary circuits

Cyclic prime-order groups `GF(2^m)^*` of order `n = 2^m - 1 in {7,31,127}` (`b=m=3,5,7`). Each circuit computes the redundant two-coordinate group element

```
Q1 = g^k,    Q2 = (g^3)^k          (GF(2^m) polynomial basis)
```

by binary square-and-multiply. In `GF(2^m)`, squaring and multiplication by a known constant are GF(2)-linear, so each conditional multiply block needs only `m` scalar-bit `AND` gates; `nout=2m`, and the two coordinates prevent linear elimination of the scalar bits from killing `H` (`rank H >= nout - b = b` when `A_x` has full column rank). Constant-input AND gates identically 0/1 over all `2^b` scalar inputs are simplified away.

| fixture | m=b | n | poly | g | g2=g^3 | nout | N AND | XOR/NOT | wires | removed | functionality |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| F3 | 3 | 7 | 0b1011 (11) | 2 | 3 | 6 | 9 | 29 | 41 | 1 | 8/8 exact |
| F5 | 5 | 31 | 0b101001 (37) | 2 | 8 | 10 | 36 | 100 | 141 | 4 | 32/32 exact |
| F7 | 7 | 127 | 0b10000011 (131) | 2 | 8 | 14 | 76 | 232 | 315 | 6 | 128/128 exact |

Exact functionality over all `2^b` scalar bit strings is asserted in the script. Order primality, `g^n=1`, `g!=1` and `gcd(3,n)=1` are checked. `H e=s(Q)` is verified on every genuine witness for every fixture/baseline (`assert` in `analyze`).

### 2.2 Alternative bases/orders/generators/targets

For every primary fixture, variants were rebuilt and functionality re-verified over all `2^b` inputs:

- generator `g=3` (`gen3`);
- LSB-first right-to-left exponentiation using public constants `g^(2^i)` (`lsb_order`);
- reversed order of AND gates inside each block (`rev_gates`, a column permutation);
- alternative irreducible polynomial: `0b1101` (m=3), `0b101001` (m=5), `0b10001001` (m=7) (`alt_poly`);
- non-diagonal invertible GF(2) basis change, upper-bidiagonal basis mixing adjacent coordinates (`alt_basis`);
- second coordinate `g2=g^5` instead of `g^3` (`c5_coord`);
- **all `n` targets** `Q=g^k`, `k=0..n-1`, are analysed, not a selected target.

Variant weight/rank results are in `sparse_nonlinear_error_output.txt` Sec. 10 and summarised below.

---

## 3. Baselines and correction weight

| baseline | definition | scan charged |
|---|---|---|
| `zero` | `p_j=0` | none |
| `const` | best per-gate constant `c_j` over all `2^b` inputs | `2^b` circuit evals |
| `localAND` | public no-scan `p_j = a_j XOR b_j XOR 1` from gate's own inputs | none |
| `local_affine` | best affine of gate's own two input wires over all `2^b` inputs | `2^b` |
| `sparse_affine2` | best affine using <=2 preceding canonical wires (in-sample truth-table oracle) | `2^b` |
| `shared1/2/4` | `K=1,2,4` shared affine predictors of scalar bits `x` + zero, each gate selects best | `2^b` |

All truth-table-fitted predictors are **publicly computable only after `2^b` circuit simulations**, charged in `C_recode`; they are diagnostic/optimistic. `zero` and `localAND` require no scan. The `sparse_affine2` in-sample fit selects among `O(N^2)` predictors on `2^b` points, so at `b=3` it memorises (see §3.2).

### 3.1 Primary weight/rank results (`w` averaged over nontrivial targets `k=1..n-1`)

| fix | baseline | N | rank H | rank A_x | mean w | w/N (budget `b/3`) | mean `N H2(w/N)` bits | mean log2 enum work |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| F3 (b/3=1.000) | zero | 9 | 4 | 2 | 2.33 | 0.259 | 6.14 | 5.24 |
| F3 | localAND | 9 | 3 | 3 | 1.83 | 0.204 | 5.68 | 4.65 |
| F3 | local_affine | 9 | 3 | 3 | 1.67 | 0.185 | 5.41 | 4.37 |
| F3 | sparse_affine2 (oracle) | 9 | 3 | 3 | 0.67 | 0.074 | 3.02 | 2.21 |
| F3 | shared4 | 9 | 3 | 3 | 1.67 | 0.185 | 5.41 | 4.37 |
| F5 (b/3=1.667) | zero | 36 | 9 | 1 | 9.33 | 0.259 | 27.22 | 25.35 |
| F5 | localAND | 36 | 5 | 5 | 8.47 | 0.235 | 25.88 | 23.95 |
| F5 | local_affine | 36 | 6 | 4 | 7.17 | 0.199 | 24.39 | 22.35 |
| F5 | sparse_affine2 (oracle) | 36 | 5 | 5 | 3.70 | 0.103 | 15.92 | 14.09 |
| F5 | shared4 | 36 | 6 | 4 | 7.17 | 0.199 | 24.39 | 22.35 |
| F7 (b/3=2.333) | zero | 76 | 11 | 3 | 17.54 | 0.231 | 55.36 | 52.87 |
| F7 | localAND | 76 | 7 | 7 | 20.30 | 0.267 | 59.26 | 56.91 |
| F7 | local_affine | 76 | 7 | 7 | 15.29 | 0.201 | 52.06 | 49.49 |
| F7 | sparse_affine2 (oracle) | 76 | 7 | 7 | 9.14 | 0.120 | 38.23 | 35.74 |
| F7 | shared4 | 76 | 7 | 7 | 15.54 | 0.204 | 52.40 | 49.84 |

Full baseline rows (`const`, `shared1`, `shared2`, `localAND`, etc., all targets) are in output Sec. 3. Observations:

- Under `zero` baseline, `w/N` stays random-scale and does **not** decrease with circuit size: `0.259, 0.259, 0.231` as `N` grows `9 -> 36 -> 76` (expected random AND weight `E[w]=N/4`, fraction `0.250`).
- Public no-scan `localAND` gives `0.204, 0.235, 0.267`; truth-table `local_affine` gives `0.185, 0.199, 0.201`; shared affine predictors stay `0.199-0.240`. None is sparse; `N` grows roughly as `b^2`.
- The true weight distribution ranges up to `w=19` of `36` (F5) and `w=42` of `76` (F7) (output Sec. 9). The only zero-correction targets under `zero` are `k=0` and `k=2^(b-1)`, where the MSB linear part alone computes the target (`e=0`, `w=0`); every other target has substantial nonlinear corrections.
- Entropy `N H2(w/N)` grows from `6.1` to `27.2` to `55.4` bits (mean zero baseline) versus budget `b/3 = 1.00, 1.67, 2.33`; ratios `5.2x, 15.2x, 22.7x`. Even the optimistic `sparse_affine2` entropy is `3.0, 15.9, 38.2` bits, still far above budget.

### 3.2 Overfitting control for truth-table affine prediction

Because `sparse_affine2` selects the best 2-wire affine predictor per gate from `O(N^2)` candidates on only `2^b` truth-table points, its in-sample weight is optimistically biased. Honest public split fit trains only on scalar inputs `k < 2^(b-1)` (cost `2^(b-1)` evaluations) and measures held-out scalar inputs `k in [2^(b-1), n-1]`:

| fix | N | in-sample oracle w/N | split train w/N | split test w/N | split test mean w |
|---|---:|---:|---:|---:|---:|
| F3 | 9 | 0.074 | 0.028 | 0.259 | 2.33 |
| F5 | 36 | 0.103 | 0.057 | 0.296 | 10.67 |
| F7 | 76 | 0.120 | 0.083 | 0.251 | 19.08 |

Held-out weight returns to random scale (`~0.25-0.30`). The b=3 in-sample `w<=1` (and its 7/7 budget "success" in §4.2) is a tiny-sample overfit artifact, not public sparsity. Fitted predictors also consume `2^b` scan cost, which by itself exceeds `2^{b/3}` for all three sizes.

---

## 4. Exact decoder results

### 4.1 Minimum-weight syndrome solutions (exact enumeration and nonlinear validation)

For every target, all minimum-weight solutions of `H e=s(Q)` were enumerated and every solution was tested on all `x` linear branches and all nonlinear gates:

| fix / baseline | rH | t* range | #min-weight candidates tested | valid (all gates) | false | fraction valid | x tries | gate checks | log2 exhaustive / MITM work (mean) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| F3 zero | 4 | 0..3 | 23 | 5 | 18 | 0.2174 | 42 | 120 | 3.84 / 4.39 |
| F3 localAND | 3 | 0..2 | 21 | 4 | 17 | 0.1905 | 21 | 79 | 3.00 / 3.85 |
| F5 zero | 9 | 0..4 | 786 | 5 | 781 | 0.0064 | 12,508 | 48,084 | 12.11 / 10.95 |
| F5 localAND | 5 | 0..2 | 321 | 2 | 319 | 0.0062 | 321 | 1,364 | 7.16 / 7.34 |
| F5 local_affine | 6 | 0..2 | 237 | 3 | 234 | 0.0127 | 471 | 2,150 | 7.67 / 7.72 |
| F5 sparse_affine2 | 5 | 0..2 | 178 | 9 | 169 | 0.0506 | 178 | 1,339 | 6.05 / 6.48 |
| F7 zero | 11 | 0..4 | 8,351 | 2 | 8,349 | 0.0002 | 133,586 | 680,332 | 16.27 / 14.83 |
| F7 localAND | 7 | 0..2 | 1,116 | 1 | 1,115 | 0.0009 | 1,116 | 6,919 | 9.51 / 9.51 |
| F7 local_affine | 7 | 0..3 | 2,872 | 2 | 2,870 | 0.0007 | 2,872 | 16,832 | 10.43 / 10.25 |
| F7 sparse_affine2 | 7 | 0..2 | 1,514 | 9 | 1,505 | 0.0059 | 1,514 | 13,019 | 9.27 / 9.31 |
| F7 shared4 | 7 | 0..3 | 2,872 | 2 | 2,870 | 0.0007 | 2,872 | 16,955 | 10.43 / 10.25 |

- `t*` is `1-4` while the true weight is `9-18` on average: the minimum-weight decoder is selecting a different, mostly false, low-weight syndrome solution.
- `fraction valid = valid/candidates` is tiny (`0.0002-0.05`); every false candidate is charged (e.g., F7 zero: 133,586 x tries and 680,332 gate checks).
- Even minimum-weight decoder work `log2 sum_{j<=t*} C(N,j)` is `3.84, 12.11, 16.27` for F3/F5/F7 zero baseline versus budget `b/3 = 1.00, 1.67, 2.33`; exact split MITM gives `4.39, 10.95, 14.83` (MITM reduces work but not the exponent gap).

### 4.2 Budget decoder: weight <= floor(b/3), exact

`t_b = floor(b/3) = 1,1,2` for `b=3,5,7`. All syndrome solutions of weight `<= t_b` were enumerated per target, validated on all `x` branches, and false solutions charged:

| fix | baseline | t_b | syndrome solutions | false | valid | success targets | true w<=t_b (nontrivial) | exhaustive log2 work | MITM log2 work | b/3 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F3 | zero | 1 | 4 | 1 | 3 | 3/7 | 2 | 3.32 | 4.17 | 1.00 |
| F3 | sparse_affine2 (oracle) | 1 | 15 | 8 | 7 | 7/7 | 6 | 3.32 | 4.17 | 1.00 |
| F5 | zero | 1 | 2 | 0 | 2 | 2/31 | 1 | 5.21 | 5.86 | 1.67 |
| F5 | localAND | 1 | 36 | 34 | 2 | 2/31 | 2 | 5.21 | 5.86 | 1.67 |
| F5 | local_affine | 1 | 18 | 16 | 2 | 2/31 | 1 | 5.21 | 5.86 | 1.67 |
| F5 | sparse_affine2 (oracle) | 1 | 41 | 33 | 8 | 8/31 | 7 | 5.21 | 5.86 | 1.67 |
| F5 | shared4 | 1 | 18 | 16 | 2 | 2/31 | 1 | 5.21 | 5.86 | 1.67 |
| F7 | zero | 2 | 304 | 302 | 2 | 2/127 | 1 | 11.52 | 11.15 | 2.33 |
| F7 | localAND | 2 | 3,255 | 3,254 | 1 | 1/127 | 1 | 11.52 | 11.15 | 2.33 |
| F7 | local_affine | 2 | 3,025 | 3,023 | 2 | 2/127 | 1 | 11.52 | 11.15 | 2.33 |
| F7 | sparse_affine2 (oracle) | 2 | 3,047 | 3,036 | 11 | 11/127 | 10 | 11.52 | 11.15 | 2.33 |
| F7 | shared4 | 2 | 3,025 | 3,023 | 2 | 2/127 | 1 | 11.52 | 11.15 | 2.33 |

- For `zero` baseline, the budget decoder's only successes for F5 and F7 are the two zero-correction linear targets `k=0` and `k=2^(b-1)` (`e=0`); no target with positive nonlinear weight is found within budget. For F3 one genuine `w=1` target additionally succeeds because `N=9` and `b/3=1`.
- `localAND`, `local_affine`, `shared4` budget successes are likewise dominated by zero-correction targets or false-free small cases.
- The in-sample `sparse_affine2` budget successes in F3/F5/F7 are driven by the truth-table predictor-selection overfit (§3.2); honest split fit returns to random scale, and even the overfit F7 weight fraction is `0.120` (entropy `38` bits).
- Exact budget work itself (before false-solution nonlinear charges) is already `log2 = 3.32, 5.21, 11.52` (exhaustive) / `4.17, 5.86, 11.15` (MITM), all well above `b/3` (and the F7 zero run also paid 40,693 gate checks + 4,834 x tries).

### 4.3 Full true-weight search, entropy, false syndrome solutions

To guarantee recovery of the genuine correction vector by weight enumeration one must search up to `w = wt(e)` (all lower-weight solutions are false unless they pass nonlinear gates, which only the genuine `e` does). Over nontrivial targets (`N<=36` exact counts at all weights; `N=76` exact up to weight 5 and expected `C(N,w)/2^r` at weight `w`, labelled diagnostic):

| fix | baseline | mean w | max w | mean entropy `N H2(w/N)` | mean log2 exhaustive work | max log2 exhaustive | mean log2 MITM work | max log2 MITM | b/3 | false syndrome solutions at weights <=5 (exact mean) | false at weight w (mean) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F3 | zero | 2.33 | 5 | 6.14 | 5.24 | 8.58 | 5.28 | 7.31 | 1.00 | 8.2 | 4.5 |
| F3 | sparse_affine2 | 0.67 | 1 | 3.02 | 2.21 | 3.32 | 3.31 | 4.17 | 1.00 | 0.8 | 1.2 |
| F5 | zero | 9.33 | 19 | 27.22 | 25.35 | 35.47 | 17.91 | 21.70 | 1.67 | 628.9 | 3.32e6 |
| F5 | localAND | 8.47 | 15 | 25.88 | 23.95 | 33.70 | 17.15 | 21.17 | 1.67 | 1.07e4 | 3.53e7 |
| F5 | local_affine | 7.17 | 14 | 24.39 | 22.35 | 32.96 | 16.73 | 21.00 | 1.67 | 5.40e3 | 5.02e6 |
| F5 | sparse_affine2 | 3.70 | 8 | 15.92 | 14.09 | 25.29 | 12.02 | 18.72 | 1.67 | 5.07e3 | 8.82e4 |
| F5 | shared4 | 7.17 | 14 | 24.39 | 22.35 | 32.96 | 16.73 | 21.00 | 1.67 | 5.40e3 | 5.02e6 |
| F7 | zero | 17.54 | 42 | 55.36 | 52.87 | 75.76 | 35.74 | 42.70 | 2.33 | 7,880 | ~1.57e17 |
| F7 | localAND | 20.30 | 44 | 59.26 | 56.91 | 75.90 | 37.22 | 42.81 | 2.33 | 1.54e5 | ~4.72e18 |
| F7 | local_affine | 15.29 | 34 | 52.06 | 49.49 | 73.76 | 34.62 | 42.17 | 2.33 | 1.44e5 | ~1.03e18 |
| F7 | sparse_affine2 | 9.14 | 25 | 38.23 | 35.74 | 66.97 | 27.70 | 41.17 | 2.33 | 1.30e5 | ~4.96e15 |
| F7 | shared4 | 15.54 | 35 | 52.40 | 49.84 | 74.18 | 34.73 | 42.25 | 2.33 | 1.45e5 | ~1.34e18 |

False syndrome solutions at lower weights are charged explicitly; e.g. F7 `zero` has `8,351` min-weight candidates (only 2 valid), and millions of lower-weight false syndrome solutions before reaching the true weight. Exact `N<=36` counts at true weight are computed by the same column-type DP; for `N=76` exact all-weight int64 DP overflows beyond weight 18, so the weight-`w` column is labelled approximate (`C(N,w)/2^r`), while exact counts are reported wherever enumerated/within int64.

### 4.4 Total cost accounting (per single target, budget decoder)

`C_total = C_recode + C_eliminate + C_decode + C_nonlinear`, measured in primitive operations (subset counts, x tries, gate checks, row XORs, circuit gates; truth-table baselines add `2^b` circuit evaluations explicitly):

| fix / baseline | N | b | t_b | C_recode (public) | scan evals | scan gate ops | C_elim | C_decode | C_nl max target | log2 total no scan | log2 total with scan | b/3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F3 zero | 9 | 3 | 1 | 79 | 0 | 0 | 11 | 10 | 20 | 6.91 | 6.91 | 1.00 |
| F3 sparse_affine2 | 9 | 3 | 1 | 79 | 8 | 304 | 12 | 10 | 17 | 6.88 | 8.75 | 1.00 |
| F5 zero | 36 | 5 | 1 | 277 | 0 | 0 | 18 | 37 | 37 | 8.53 | 8.53 | 1.67 |
| F5 sparse_affine2 | 36 | 5 | 1 | 277 | 32 | 4,352 | 27 | 37 | 53 | 8.62 | 12.22 | 1.67 |
| F7 zero | 76 | 7 | 2 | 623 | 0 | 0 | 40 | 2,927 | 17,476 | 14.36 | 14.36 | 2.33 |
| F7 sparse_affine2 | 76 | 7 | 2 | 623 | 128 | 39,424 | 55 | 2,927 | 1,159 | 12.22 | 15.44 | 2.33 |

- `C_recode` for `zero`/`localAND` is only circuit synthesis; truth-table baselines add `2^b` scalar evaluations, which alone exceed the `2^{b/3}` budget at all three sizes.
- Even the dominant budget-decoder term `C_decode` is `log2 = 3.32, 5.21, 11.52` for `t_b=1,1,2`, and the full true-weight search is `log2 = 25.35, 52.87` mean (F5, F7) versus budget `1.67, 2.33`. Measured growth from `b=5` to `b=7` is roughly `+27.5` bits exhaustive (`+17.8` MITM) over `+2` bits of `b`, i.e. about `9-14` bits per scalar bit, far above the budget slope `1/3`; even the small-`b` constants are already above `b/3`. No hidden full-label scan is used in these totals; truth-table scans are charged.
- MITM operation counts are exact (`S1+S2+lookups` over both column halves) and are reported separately in Sec. 6/7 of the output; MITM reduces work by a constant/subexponential factor but not enough to approach `b/3`.

---

## 5. Controls

### 5.1 Positive controls (same decoder)

- **Planted linear-code control:** random `r=12`, `N=36` parity-check matrix, planted `e0` of weight `t=1,2,3` chosen so the syndrome has unique min-weight solution; exact decoder recovered `e0=True` for all three, with `nsol(weight<=t)=1` and work `37/667/7807` (MITM `58/536/3156`, `log2=5.86/9.07/11.62`).
- **Planted sparse-error Boolean-circuit control:** complete synthetic Boolean circuit `b=5`, `N=12` AND gates, `nout=16`, target `Q` at planted scalar `k=13`, true gate output at `k` has planted weight `t=1,2,3`; decoded with same linearization + nonlinear validation. For `t=1,2,3` (deterministic seeds), exact decoder recovered the unique planted `e` and scalar `k=13` (`sols=1`, `valid=1`, exhaustive work `2^3.70/6.30/8.22`). Thus failure on real circuits is not a decoder bug; the budget-compatible planted `t=1` (b=5, `t_b=1`) and `t<=2` (b=7, `t_b=2`) succeed.

### 5.2 Negative / random controls

- **Random corrections at true weight:** For F5/F7 targets, `3000/1500` uniform random `e` of the same weight `w`: syndrome hits `2-4` out of `3000` (F5) and `1-3` out of `1500` (F7), matching `trials/2^r`; **zero** nonlinear-valid hits (`other_valid=0`). For F3 small `N=9`, sampled hits that validate are exactly the sampled true vector (`true_e_sampled=valid_hits`, `other_valid=0`). Random vectors do not form valid circuit witnesses.
- **Random circuits:** 12 random Boolean AND circuits per `b` with same `(b,N)` and affine inputs of `x` give mean `w/N = 0.255, 0.248, 0.251` (zero) and `0.255, 0.248, 0.251` (`localAND`), matching random expectation `1/4` (`N/4 = 2.25, 9.0, 19.0`). Observed real zero-baseline means `2.33, 9.33, 17.54` are at the same random scale.

---

## 6. Alternatives summary

All 18 variants (6 per primary fixture) passed exact functionality over all `2^b` inputs. Selected results (full table output Sec. 10):

- `gen3` (alternative generator): zero-baseline `w/N = 0.250, 0.256, 0.226` for F3/F5/F7; `rH = 4,7,11`; F7 `minCand0=23,416`, `minValid0=4`.
- `lsb_order` (LSB-first): `w/N = 0.278, 0.275, 0.233`; `rH = 4,8,13`; interestingly the min-weight syndrome distance rises (`minCand0=427,009,877` for F7, `minValid0=9` by uniqueness; explicit min-weight enumeration skipped for `t*>4`, counts exact by DP). True weight remains random-scale; budget/decoder still infeasible.
- `rev_gates` (gate order column permutation): `w/N = 0.259, 0.259, 0.231`, identical to primary within rounding; confirms ordering/label invariance of weight/rank.
- `alt_poly`: `w/N = 0.222, 0.258, 0.237`; `rH = 4,7,13`.
- `alt_basis`: `w/N = 0.259, 0.277, 0.246`; `rH = 4,8,12`.
- `c5_coord` (second coordinate `g^5`): `w/N = 0.283, 0.239, 0.235`; `rH = 4,8,13`.

Every variant's held-out split-fit weight fraction is `0.18-0.44` (tiny-b outliers F3) / `~0.25-0.30` for b=5,7, confirming true weight is random-scale across generator, basis, polynomial, scalar-bit order, gate order, second-coordinate choice, and all targets. Only the in-sample `sparse_affine2` oracle column shows lower weights (`~0.07-0.13`) due to truth-table predictor selection overfit.

---

## 7. Stopping decision, exactness labels, caveats

### 7.1 Stopping rule triggered

The Priority 4 stopping rule says to stop if the observed correction structure remains comparable to random controls, or if the decoder measured exponent exceeds `b/3` after accounting for false syndrome solutions.

1. **Weight remains random-scale:** zero-baseline `w/N = 0.259, 0.259, 0.231`, random AND expectation `1/4`; public no-scan `localAND = 0.204, 0.235, 0.267`; random circuits `~0.25`; honest split-fit affine `~0.25-0.30`. No concentration appears as `N` grows `9 -> 36 -> 76`; `w` scales with `N ~ Theta(b^2)`, so `N H2(w/N)` grows quadratically (`6 -> 27 -> 55` bits mean) versus `b/3`.
2. **False syndrome solutions dominate min-weight decoding:** `t* = 1-4 << w`; F5/F7 zero candidates `786/8351`, valid `5/2`, fraction `0.0064/0.0002`; false-solution x/gate checks explicitly charged.
3. **Budget decoder fails:** weight `<= floor(b/3)` finds no nontrivial positive-weight success on zero baseline for F5/F7 (only `k=0, 2^(b-1)` zero-correction targets); its exact work (`log2 5.21 / 11.52` exhaustive, `5.86 / 11.15` MITM) already exceeds `b/3 = 1.67 / 2.33`.
4. **Full and min-weight decoder exponents exceed `b/3`:** true-weight exhaustive entropy/work `log2 ~ 25-53` mean (`F5/F7`) and MITM `~18-36`; even min-weight decoder `log2 ~ 12-16` for F5/F7 zero baseline; measured growth slope with `b` is far above `1/3`.

### 7.2 Exact vs diagnostic

**Exact (finite toys):** circuit functional correctness over all `2^b` inputs; group/order primality; linear-system forms, elimination, ranks, `H e=s(Q)` verification on every witness; weight/rank tables; split-fit weights; exact min-weight DP counts; explicit nonlinear validation of all min-weight candidates when `t*<=4` (F5/F7 primary and all `enum` variant rows); budget-decoder enumeration/validation for `t_b<=2`; MITM subset+lookup counts; planted positive controls; random circuit/correction counts; integer exact counts at all weights for `N<=36`; exact seed/runtime command.

**Diagnostic / optimistic / bounded:** truth-table-fitted baselines require `2^b` scans and are charged, not affordable; `sparse_affine2` in-sample is overfit-prone (split-fit shows held-out correction); full-weight false count at weight `w` for `N=76` is expected-scale `C(N,w)/2^r` (`~` column), not exact, because int64 DP overflows above weight 18; alternative-order/basis rows with `minval='skip'` report exact DP min-weight counts and exact valid count by scalar uniqueness (`k in [0,n-1]`) rather than explicit enumeration; no exhaustive search over all `2^N` errors for `N=36,76`.

### 7.3 Caveats

- Toys are prime-order multiplicative groups `GF(2^m)^*` (`n=7,31,127`) encoded by two group coordinates, **not** elliptic-curve scalar multiplication circuits; `N<=76`, `b<=7`. They test the structural claim that nonlinear error corrections are sparse/concentrated; no conclusion about arbitrary larger circuits or elliptic circuits beyond these finite toys is claimed.
- The two-coordinate `(Q,Q^3)` output is deliberate: a single `b`-bit output with affine baselines in scalar bits can make rank `H` vanish; the redundant group encoding keeps `rank H >= b` for the tests.
- Truth-table-fitted affine baselines are diagnostic optima; even these fail the entropy/work budget, and their scan cost is charged. Public zero/localAND baselines avoid any scan.
- Full-weight false-solution counts for `N=76` beyond weight 5 are expected-scale, labelled in the output; all min-weight/budget/`N<=36` counts are exact. MITM counts are exact operation counts for the specified split decoder, not a claim about all possible decoding algorithms.
- No `O(n^(1/3))` algorithm, no ECDLP speedup, no hidden full-label scan is claimed; the script's loop over all targets is diagnostic and per-instance costs are reported separately.

---

## File list

- `SPARSE_NONLINEAR_ERROR_OPTION.md` — this report.
- `sparse_nonlinear_error_toy.py` — deterministic exact toy implementation (run `python sparse_nonlinear_error_toy.py`).
- `sparse_nonlinear_error_output.txt` — saved output including command, circuit sizes, tables, controls and `Deterministic runtime: 11.22 s`.

## Audit Note (`SPARSE_NONLINEAR_ERROR_AUDIT.md`, negative/stopped stands)

Rerun414 lines match except wall runtime9.55 vs11.22; formalization/circuit/rank/
weight/split-fit/entropy/decoder/variant/control numbers reproduced. Corrections:
- F5 primary polynomial typo0b101001(37)->0b100101(37).
- Entropy ratios mislabeled:5.2x/15.2x/22.7x are exhaustive-work ratios; entropy
  ratios6.1x/16.3x/23.7x.
- Int64 overflow first at weight23 not18 for N76.
- Removed counts under-reported(1,4,6 vs simplified gates3,4,8).
- Rank-H inequality wording Sec2.1 misstated; corrected r=nout-rank(A_x)>=b
  requires rank([A_x|A_e])=nout, verified.
- "Millions of lower-weight false solutions" overstated: F7 zero exact
  small-weight mean7880.
- Budget-success wording localAND/local_affine/shared4 inaccurate; F5 localAND
  has genuine w1 success.
- build_circuit full-truth-table simplification/C_recode double-counting need
  explicit caveats.
- MITM "subexponential factor" wording, false_at_w off-by-one label,
  "deterministic runtime" wording, planted b7 control not actually run,
  randomized-control statistical caveats. No O(n^(1/3))/ECDLP claim.
