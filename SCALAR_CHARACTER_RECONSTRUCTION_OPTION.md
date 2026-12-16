# Scalar multiplicative-character reconstruction (Priority 7)

**Code:** `scalar_character_reconstruction_toy.py` · **Output:** `scalar_character_output.txt` · **Runtime:** ~5.6 s

**Verdict:** **negative / stopped per the Priority 7 stopping rule** on this restricted-order secondary track. For all 15 fixture/order pairs (six prime-order toy curves; orders `ell = 2, 3, 11, 23, 53, 89, 113, 503, 1019`), the known-label scalar character exponent `L_ell` is **not** in the exact linear span of the fixed 61–72-feature arithmetic dictionary (`0/15`), and no single feature represents it even affinely (`0/15`). Random-label and negation-preserving controls are inconsistent `180/180` and `90/90`; positive synthetic targets are recovered exactly `15/15`. Even the four orders already large enough that `ell >= n^(2/3)` (so direct coset enumeration would have cost `<= n^(1/3+o(1))` up to logs) have no exact representation. This is an **explicitly restricted-order special track** result: it makes **no general prime-field and no `O(n^(1/3))` ECDLP claim**.

---

## 1. Experiment

Six existing prime-order prime-field fixtures with varied `n-1`:

| fixture | p | n | n-1 factorization |
|---|---:|---:|---|
| T101 | 101 | 107 | 2·53 |
| T211 | 211 | 227 | 2·113 |
| T1009 | 1009 | 1013 | 2²·11·23 |
| T2003 | 2003 | 2039 | 2·1019 |
| T3001 | 3001 | 3019 | 2·3·503 |
| T4001 | 4001 | 3917 | 2²·11·89 |

For every prime divisor `ell | (n-1)`, choose a primitive root `g` of `F_n^*` and define on nonzero points `P=[k]G`:

```
L_ell(P) = log_g(k) mod ell,        L_ell(P) in F_ell,
chi_ell(P) = k^((n-1)/ell) mod n = (g^((n-1)/ell))^L_ell(P) in mu_ell.
```

`ell=2` is the quadratic character `(k/n)`; odd `ell` are higher-order scalar characters. Labels are known only because this is a toy diagnostic.

### Fixed arithmetic dictionary

No feature-family sweep. Every feature is built only from canonical coordinates `x,y in [0,p-1]` and public `(p,n)`:

- **Residue / Jacobi / higher power symbols (R):** for the 11 expressions `E = [x, y, (x+1)%p, (y+1)%p, (x-1)%p, (y-1)%p, (x+y)%p, (x-y)%p, xy%p, (p-x)%p, (p-y)%p]`, take the `mu_ell` exponent of `E^((n-1)/ell) mod n` (for `ell=2` this is the Jacobi/Legendre symbol `(E/n)`); when `ell | (p-1)` also take the same power-residue symbol modulo `p`; plus quadratic symbols `(x/q),(y/q)` for `q=3,5,7`. Non-units are assigned exponent 0 (trivial convention).
- **Euclidean-word statistics (E):** for `(p,x)`, `(p,y)`, `(n,x mod n)`, `(n,y mod n)`, `(max(x,y),min(x,y))`, take 7 statistics of the quotient word: length, sum, alternating sum, first quotient, last quotient, number of even quotients, number of quotients equal to 1 (reduced mod `ell`).
- **Reciprocity factors (F):** `h(u,v)=((u-1)/2)((v-1)/2)` mod `ell` (0 if `u` even) for `(u,v) in {(x,n),(y,n),(x,p),(y,p)}`; and swapped Jacobi bits `(v mod u / u)` for the same four pairs.
- **Constant feature (C):** `1` for affine offsets.

`R = 72` when `ell | (p-1)` (always for `ell=2`), otherwise `R = 61`.

### Exact test

Representability is tested as exact linear-span membership over `F_ell`:

```
A c = L_ell  (mod ell),      A = N x R feature matrix, N=n-1.
```

Because multiplication of `mu_ell` symbols adds exponents mod `ell` (and XORs bits for `ell=2`), membership in the linear span covers **all products and small combinations** of the listed residue-symbol observations simultaneously, not just individual features. No training/heuristic fit is used for the exact verdict; incremental elimination also records the first contradictory sample.

Controls: `12` random-label permutations per pair (`180` total), `6` negation-structure-preserving shuffles per pair (`90` total; preserving `L(n-k)=L(k)+L(-1)`), and positive synthetic targets. Positive synthetics: `L_syn = 1 + e_n(x) + e_n(y)` (an exact 3-feature combination), `L_syn1 = e_n(x)` (single feature), and a constant-shifted synthetic target checking generator-decimation coefficient covariance.

---

## 2. Measurements

`rankPhi` is the rank of `A`; `exact=False` means `rank([A|L])=rankPhi+1`, i.e. `L` is outside the span. `contra` is the first inconsistent prefix (real / random-control median). `cov2,cov3` are maximum feature covariance match fractions for scalar multipliers `m=2,3` with permutation-null p-values in parentheses; the true character target has match fraction `1.000`.

| fixture | ell | R | rankPhi | exact | contra real/rand | cov2 max (p) | cov3 max (p) | enum (n-1)/ell | ell>=n^(2/3) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|
| T101 | 2 | 72 | 58 | False | 59 / 60 | 0.623 (.429) | 0.660 (.952) | 53 | no |
| T101 | 53 | 61 | 59 | False | 60 / 60 | 0.283 (.524) | 0.057 (.143) | 2 | **yes** |
| T211 | 2 | 72 | 57 | False | 56 / 56 | 0.584 (.238) | 0.628 (1.000) | 113 | no |
| T211 | 113 | 61 | 59 | False | 60 / 60 | 0.274 (.238) | 0.027 (.286) | 2 | **yes** |
| T1009 | 2 | 72 | 56 | False | 56 / 56.5 | 0.545 (.190) | 0.534 (.571) | 506 | no |
| T1009 | 11 | 61 | 59 | False | 59 / 59 | 0.650 (.333) | 0.250 (.619) | 92 | no |
| T1009 | 23 | 61 | 59 | False | 58 / 58 | 0.055 (.429) | 0.250 (.429) | 44 | no |
| T2003 | 2 | 72 | 57 | False | 63 / 56.5 | 0.640 (.952) | 0.645 (.810) | 1019 | no |
| T2003 | 1019 | 61 | 59 | False | 60 / 60 | 0.002 (.476) | 0.002 (.667) | 2 | **yes** |
| T3001 | 2 | 72 | 57 | False | 55 / 55 | 0.520 (.381) | 0.528 (.095) | 1509 | no |
| T3001 | 3 | 72 | 65 | False | 66 / 65 | 0.365 (.048) | 0.630 (.810) | 1006 | no |
| T3001 | 503 | 61 | 59 | False | 59 / 59 | 0.245 (.857) | 0.003 (.524) | 6 | **yes** |
| T4001 | 2 | 72 | 55 | False | 57 / 55 | 0.518 (.333) | 0.525 (.048) | 1958 | no |
| T4001 | 11 | 61 | 59 | False | 60 / 60 | 0.245 (.762) | 0.102 (.190) | 356 | no |
| T4001 | 89 | 61 | 59 | False | 60 / 60 | 0.245 (.714) | 0.015 (.143) | 44 | no |

Additional measurements:

- **Single-feature affine exact:** `0/15`; positive single-feature synthetic detected `15/15`.
- **Contradiction sample (real):** min 55, median 59, max 66; random-label median-of-medians 59.0. Random-label controls ever consistent `0/180`; negation-preserving controls ever consistent `0/90`.
- **Positive 3-term synthetic:** exact + re-verified on all points `15/15`, recovered support `3/3`; generator-decimation constant-shift covariance passes `15/15`.
- **Target covariance identity `L(mP)=L(P)+L(m)`** (`m=2,3,5`) holds exactly `15/15`; real and generator-decimated targets remain outside the dictionary span `15/15`.
- **Feature decimation covariance:** no feature gets near `1.000`; maximum match fraction over all pairs is `0.650` for `m=2` and `0.660` for `m=3`, comparable to the dictionary permutation-null 95% values (`~0.64–0.70` for binary features, `~1/ell` for large-`ell` symbols). Only `2/30` tests have nominal `p<0.05` (one each for cov2/cov3), consistent with multiple comparisons; degenerate constant columns are excluded from this test.
- **Quadratic single-feature correlation** (`|corr| = |2*agree-1|`, random-label max-over-dictionary null, 200 permutations): real best features are `0.113` (T101, null mean 0.245, p=1.00), `0.150` (T211, null 0.168, p=0.74), `0.075` (T1009, null 0.079, p=0.59), `0.047` (T2003, null 0.056, p=0.90), `0.040` (T3001, null 0.045, p=0.76), `0.058` (T4001, null 0.041, p=0.020 nominal, p≈0.12 after six-fixture multiple testing; correlation magnitude negligible). No useful quadratic signal.
- **Threshold check:** `4/15` pairs satisfy `ell >= n^(2/3)` (`T101 ell=53`, `T211 ell=113`, `T2003 ell=1019`, `T3001 ell=503`), with enumeration cost `(n-1)/ell in {2,2,2,6}`, yet all four still have no exact representation.

---

## 3. Cost accounting

Let `C_d` be the complete cost of constructing and evaluating an order-`d` character representation (including preprocessing, training if any, roots of unity, and representation conversions), and let `N=n-1`.

**Direct enumeration.** Knowing the character value of the target partitions `F_n^*` into `d` cosets of size `N/d`. After obtaining the coset index `r mod d`, enumerating the surviving class means checking `[g^(r+dj)]G` for `j=0,...,N/d-1` (or updating the point by the fixed scalar `[g^d]`, `O(log n)` group operations per step). Thus

```
T_direct = Otilde(C_d + n/d).
```

(If the representation outputs only a value in `mu_d` rather than the exponent `r`, converting `mu_d -> Z/d` is a discrete log in the order-`d` subgroup and belongs in `C_d`.)

To meet a total `n^(1/3+o(1))` budget one needs **both** `C_d <= n^(1/3+o(1))` and `d >= n^(2/3-o(1))`; at the optimal balance `d ≈ n^(2/3)`, both `n/d` and generic conversion cost are `≈ n^(1/3)`.

**Cheap vs. expensive character-construction steps:**

- **Factoring `n-1`:** general GNFS heuristic `n^(o(1))` (polynomial for smooth `N`; `sympy.factorint` toy-only); absorbed by `n^(1/3+o(1))`.
- **Primitive root / roots of unity:** after factoring `N`, finding `g` costs expected `O(log log N)` trials of `g^(N/q) != 1`; `zeta = g^(N/d) mod n` costs `O(log n)` modular multiplications. These are `n^(o(1))`, not the barrier.
- **Converting character representations:** building the full `mu_d` value-to-exponent table costs `O(d)` time/memory, i.e. `>= n^(2/3)` at the needed `d`, already above the total budget; generic BSGS/Pollard conversion in `mu_d` costs `O(sqrt(d)) >= n^(1/3)` at `d>=n^(2/3)`, consuming the entire budget (and `sqrt(d)` grows if `d` is larger). Only smooth `d` admits cheap Pohlig-Hellman conversion; direct closed-form exponent output would avoid this DLP, but no such representation was found.
- **Feature evaluation:** per-point evaluation of the tested dictionary is `poly(log n)` bit operations (modular powers/Jacobi/Euclid), so a fixed formula would be cheap. **Training/learning** is not: each known labeled point costs a scalar multiplication, so at most `n^(1/3)/polylog(n)` labeled samples fit in the total budget, while a random-label linear representation over `F_ell` has dimension `Θ(n)` (our targets leave the 72-feature span even with all `N=n-1` labels, and already contradict after ~59 samples). The negative result is representation failure itself, not only sample cost.

**Unavailable scalar powers.** The dictionary uses only canonical coordinate integers; no public operation supplies `[k^d]G`, `[k^a]G`, or Cheon's auxiliary point `H=[k^d]G` from `Q=[k]G`. Factoring `n-1` does not supply them. Any proposed construction requiring such scalar powers exits the standard prime-field model into the Cheon auxiliary-input model and was not used here.

---

## 4. Scope and conclusion

- **Restricted-order special track only:** any use requires `d >= n^(2/3)` dividing `n-1` plus a cheap exact character representation. No general prime-field ECDLP claim, no `O(n^(1/3))` algorithm, no speedup over generic `sqrt(n)` is claimed or obtained.
- **Stopped:** small orders (`2,3,11,23`) already match random-label inconsistency/contradiction behavior and admit no exact dictionary representation even with all points; larger orders (`53,89,113,503,1019`) fail identically. Per the stopping rule, no higher-order or larger-dictionary continuation is warranted on this track.
- **Limitations:** exact results are conditional on the pre-registered finite dictionary (61–72 features, fixed, no sweep) and six toy fixtures. They do not rule out arithmetic identities outside this dictionary (e.g. high-degree rational/nonlocal statistics, larger feature families, or direct exponent formulas not expressible as linear combinations of these features), nor do they constitute a theorem about cryptographic-size curves. The positive synthetic tests confirm the diagnostic detects both single-feature and 3-feature exact representations and coefficient covariance, and the random/negation controls confirm the null behavior.
