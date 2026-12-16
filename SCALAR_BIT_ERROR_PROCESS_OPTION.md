# Scalar-bit error processes and entropy-rate decoding: small-field diagnostic

**Code:** `scalar_bit_error_toy.py` · **Output:** `scalar_bit_error_output.txt`
(runtime 32.4 s; deterministic; no existing file modified; files created have the
`scalar_bit_error` prefix plus this note).

**Verdict.** Negative diagnostic for the preregistered cheap-observation family on the
ten existing prime-order fixtures (`n = 107 .. 64,153`). Held-out error entropy stays
at ~1 bit, longer histories give no out-of-sample reduction, and the held-out
enumeration rank of the true error sequence is statistically indistinguishable from
cycle-preserving randomized controls. The positive synthetic planted control is
detected strongly, validating the estimator/rank pipeline. **Stop this tested family**
under the advisory stopping rule. No `O(n^(1/3))` or ECDLP claim is made; all runs are
known-label diagnostics on small curves.

## 1. Process, observations and controls

For `Q=[k]G`, `b=ceil(log2 n)`, `j=0..b-1`:

```
d_j(k) = floor(2 * frac(2^j k / n)) = 1[2^j k mod n >= n/2]
z_j(k) = h([2^j]Q)
e_j(k) = d_j(k) XOR z_j(k)
```

`d_0..d_{b-1}` are the first `b` binary digits of `k/n`, which uniquely determine `k`.
The 22 preregistered observations `h` are:

* coordinate comparison bits: `x_hi`, `y_hi`, `x_gt_y`, `xy_carry`;
* selected canonical binary digits (fixed width `ceil(log2 p)`): `x_top`, `y_top`,
  `x_mid`, `y_mid`, `x_low`, `y_low`;
* Euclidean parity features: length/first-quotient/quotient-sum parity of `(p,x)` and
  `(p,y)`, plus length/quotient-sum parity of `(max(x,y),min(x,y))` (zero guard);
* pre/post-doubling comparisons: `x(P)<x(2P)`, `y(P)<y(2P)`, top-bit flips of `x`,
  `y` from `P` to `2P`.

Fixtures are the ten existing prime-order curves `T101, T211, T1009, T2003, T3001,
T4001, T8009, T16001, T32003, T64007`; `p,n` primality, nonsingularity and `[n]G=O`
were checked. Doubling cycles `k->2k mod n` were enumerated for the controls
(`ord_n(2)` ranges `92 .. 31,698`, cycles up to 11). Scalars `k=1..n-1` were split
50/50 into train/test. Context probabilities use Jeffreys smoothing (`+0.5`); entropy
orders are `m=0..min(5,b-1)`, and held-out enumeration uses full sequence models of
orders `m=1,2,3`. Rank is the midrank among all `2^b` error strings, normalized by `2^b`
(uniform midrank = 0.5).

Controls, all preserving the doubling-permutation cycle structure on scalar indices:

* **cyc_shift**: independent random cyclic rotation of `h` within each doubling cycle;
* **cyc_shuf**: independent random permutation of `h` within each cycle;
* **rand_gen**: random generator relabeling `h(a) -> h(c*a mod n)`.

Positive control: independent balanced Markov error sequences with flip probability
`0.05` (`H(e_j|e_{j-1}) = H_2(0.05) = 0.2864` bits, marginal = 1 bit).

## 2. Measurements

### Global over all 220 fixture x observation cells

| variant | `H(e_j)` med (range) | `H_emp(e_j\|e_{j-1})` med | `H_emp(e_j\|e_{j-1},e_{j-2})` med | held-out `H(e_j\|e_{j-1},e_{j-2})` med (range) | rank ratio m=2 med (mean; range) | rank ratio m=3 med |
|---|---:|---:|---:|---|---|---:|
| real | 1.0000 (0.9052..1.0000) | 0.9998 | 0.9994 | 0.9998 (0.8783..1.0202) | 0.48464 (0.46794; 0.25427..0.54312) | 0.47316 |
| cyc_shift | 1.0000 (0.9835..1.0000) | 0.9998 | 0.9993 | 0.9997 (0.8830..1.0413) | 0.48217 (0.47051; 0.27985..0.56066) | 0.47490 |
| cyc_shuf | 0.9999 (0.9795..1.0000) | 0.9997 | 0.9994 | 0.9997 (0.9369..1.0316) | 0.48176 (0.47115; 0.34463..0.52838) | 0.47231 |
| rand_gen | 1.0000 (0.9687..1.0000) | 0.9998 | 0.9995 | 0.9997 (0.8390..1.0702) | 0.48249 (0.46982; 0.25066..0.55491) | 0.47302 |

Longer empirical plug-in histories show finite-sample downward bias only on the
smallest fixtures (`H_emp_5` med 0.9929, min 0.5513 real), but held-out values remain
~1 (`H_ho_1/2/3` med 0.9999/0.9998/0.9993), confirming overfit rather than structure.
Paired over the 220 cells, real minus median-control: rank2 mean `-0.00219`, median
`-0.00050`, real-better fraction `0.518`; `H_ho2` mean `-0.00187`, real-lower fraction
`0.505` — chance-level.

### Scaling (mean over all 22 observations per fixture)

| fixture | n | b | group | `H(e_j)` | `H_emp\|1` | `H_emp\|2` | `H_emp\|3` | `H_ho\|2` | rank m=2 |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 7 | real | 0.9827 | 0.9733 | 0.9505 | 0.9319 | 0.9659 | 0.3895 |
| T101 | 107 | 7 | controls | 0.9951 | 0.9852 | 0.9656 | 0.9249 | 0.9827 | 0.4209 |
| T1009 | 1013 | 10 | real | 0.9995 | 0.9984 | 0.9957 | 0.9915 | 0.9966 | 0.4570 |
| T1009 | 1013 | 10 | controls | 0.9996 | 0.9988 | 0.9972 | 0.9943 | 0.9985 | 0.4700 |
| T8009 | 7963 | 13 | real | 0.9999 | 0.9997 | 0.9995 | 0.9987 | 0.9996 | 0.4818 |
| T8009 | 7963 | 13 | controls | 0.9999 | 0.9998 | 0.9995 | 0.9991 | 0.9997 | 0.4824 |
| T32003 | 31699 | 15 | real | 1.0000 | 0.9999 | 0.9999 | 0.9998 | 0.9999 | 0.4894 |
| T32003 | 31699 | 15 | controls | 1.0000 | 0.9999 | 0.9999 | 0.9998 | 0.9999 | 0.4904 |
| T64007 | 64153 | 16 | real | 1.0000 | 1.0000 | 0.9999 | 0.9999 | 1.0000 | 0.4924 |
| T64007 | 64153 | 16 | controls | 1.0000 | 1.0000 | 1.0000 | 0.9999 | 1.0000 | 0.4943 |

At `n=64,153`, across all 22 observations the real order-2 rank ratio lies in
`0.4818..0.5032` (median `0.4915`) versus controls `0.4872..0.5016` (median `0.4938`);
that is roughly `0.49 * 2^16 ≈ 32,200` candidates examined, about half the orbit, not
a compression. Small-fixture deviations (notably `T101`, and `T211`) appear in both
real and control groups; no observation survives comparisons with its controls.

### Positive synthetic planted control

| fixture | n | `H_emp\|1` | held-out `H\|1` | rank ratio m=1 | rank ratio m=2 |
|---|---:|---:|---:|---:|---:|
| T101 | 107 | 0.2390 | 0.2774 | 0.02646 | 0.03081 |
| T1009 | 1013 | 0.2945 | 0.2905 | 0.00956 | 0.00953 |
| T8009 | 7963 | 0.2861 | 0.2771 | 0.00276 | 0.00273 |
| T64007 | 64153 | 0.2859 | 0.2850 | 0.00096 | 0.00094 |

Theory `H_2(0.05)=0.2864`; median order-1 rank ratio over the ten fixtures is
`0.00424` (at `T64007`, rank ~63 of 65,536). The diagnostic clearly detects planted
conditional structure while real/control cells remain flat.

## 3. Cost accounting and memory

Let `S` be the number of training scalar trajectories, `b=ceil(log2 n)`, `D` the cost
of one observation evaluation, `C` the fitting/construction cost, `L` the number of
error sequences examined per target, and `s` the verified success probability:

```
T = S b D + C + (b D + b L) / s
```

* Training: construct `S` public known-scalar trajectories (e.g. sampled known
  scalars or `[j]G`), evaluate `b` observations along each doubling trajectory:
  `S b D`. Here `D` is cheap integer comparison/bit extraction, Euclidean parity
  (`O(b)` word operations), or one pre/post-doubling comparison (one EC doubling).
* Fitting `C`: count context transitions over `S b` bits (`O(S b)` time); order-`m`
  table has `2^(m+1)-1` context nodes (`m=1,2,3`: 3,7,15 nodes; max entropy order 5:
  63 nodes). Streaming training uses `O(2^m)` state memory (no need to store the orbit
  table); materializing all labeled error bits costs `O(S b)` bits.
* Per target attempt: compute `z_0..z_{b-1}` (`b D`), order/enumerate `L` candidate
  length-`b` error strings (`O(b L)` bit/table work). Verification of each candidate
  by scalar multiplication adds `O(b)` group operations per candidate in a conservative
  accounting; the formula above is already the optimistic bit-work model. Repeat over
  attempts: divide by `s`.

Observed `L` is the empirical enumeration rank: at `T64007`, `L ≈ 0.49 * 2^16 ≈
32,000` (median) and `~0.5 n`, giving no exponent gain; a usable rate would need
`L = n^{1/3+o(1)}` at `s` not exponentially small, which is not observed. Positive
control shows the pipeline can represent small `L` (~63 at `n=64,153`) when structure
is genuinely planted.

## 4. Stopping-rule verdict

* Held-out conditional entropy converges to 1 with context length and sample size
  (`H_ho2` median `0.9998`; `T64007` range `0.9998..1.0000`).
* Apparent small-sample improvements vanish against cycle-preserving randomized
  controls (paired rank2 real-better fraction `0.518`; `H_ho2` `0.505`).
* Context state counts are tiny (`2^m` bit states, max 63 nodes at `m=5`) versus `n`
  for `n>=1013`; the only near-`n` state regime (`63` vs `n=106` on `T101`) shows
  plug-in overfit with no held-out gain. Capturing an arbitrary error map would require
  `~n` states, failing the stopping rule.
* No substantial held-out rank improvement remains after construction cost: examined
  work stays `Theta(n)` (half-orbit), not sublinear.

**Close the tested 22-observation family.** This does not rule out other public
observations, higher-degree rational features, or larger-`n` phenomena; no such
extension was tested here.

**Files created:** `SCALAR_BIT_ERROR_PROCESS_OPTION.md`, `scalar_bit_error_toy.py`,
`scalar_bit_error_output.txt` (full per-fixture/observation/variant table).
