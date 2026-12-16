# Arithmetic carry separators in inverse scalar multiplication (Priority 6)

**Date:** 15 December 2026  
**Scope:** ordinary prime-field ECDLP `Q=[x]G`, prime subgroup order `n≈p≈2^b`,
total expected time `O(n^(1/3+o(1)))`, excluding Bernstein–Lange preprocessing.  
**Artifacts:** `carry_separator_toy.py`, `carry_separator_output.txt`
(wall time ≈14–15 s, under the 60 s limit).  
**Verdict:** **negative.** Explicit integer quotients/carries, canonical
inequalities, and fixed-modulus constraints do **not** reduce the effective
separator width below `b/3` (or `b/6` for pairwise compatibility).
The stopping rule is triggered; no `O(n^(1/3))` claim is made.

---

## 1. What was tested

I used the smallest scalar-multiplication circuit from the previous study:
the x-only Montgomery ladder over `F_p` (`p=2^B-c`, `#E_A=4n`, `n` prime),
with 5 field multiplications for `xDBL`, 5 for `xADD` (optimized `ZD=1`),
10 add/subtracts per bit, 4 conditional-swap mux gates per bit, plus one
final target multiplication and equality `X0 = target_x * Z0 (mod p)`.
For `b=6..11`: `10b+1` multiplications, `10b` add/subtracts, `4b` mux gates,
146–266 gates total.

Each field gate is an explicit integer constraint, not a field identity:

```
mul: a*b = w + q*p       0<=a,b,w<p, 0<=q<=p-2
add: a+b = w + s*p       s in {0,1}
sub: a+s*p = b+w         s in {0,1}
mux: conditional swap controlled by a scalar bit
eq : X0 = target_x*Z0 mod p  (extra mul gate + word equality)
```

`q` (per multiplication) and `s` (per add/sub) are explicit integer
variables.  There are `10b+1` quotient variables (`B` bits each) and `10b`
carry variables (`1` bit each), all local to a gate; none crosses a
scalar-bit cut.

Fixtures are the six prime-order Montgomery curves from
`circuit_algebraic_toy.py`: `(p,A,n) = (127,10,37)`, `(251,38,67)`,
`(509,20,131)`, `(1021,4,269)`, `(2039,74,523)`, `(4093,4,1031)`.
The simulation reproduces `X0/Z0 = x([k]G)` for every `k in [0,2^b)`.

### Boundary and four different counts

At the chronological cut after `t` processed scalar bits, the boundary is
the 4 projective words `(X0,Z0,X1,Z1)`: **4 word variables = 4B raw
Boolean bits** (28–48 bits for the fixtures).

1. **`F_t` — exact forward boundary states:** distinct boundary tuples over
   all `2^b` scalar inputs, by exhaustive toy enumeration.
   `w_F(t)=log2|F_t|`.
2. **`E_t(Q)` — exact target-consistent boundary states:** distinct boundary
   tuples among scalar inputs satisfying the fixed target `Q`.
   `w_E(Q)=log2|E_t(Q)|`.  Computing this is the DLP/enumeration itself.
3. **`P_int(t)` — interval/bounds propagation box:** product over the four
   boundary words of propagated integer interval sizes.  Propagation includes
   all quotient/carry domains, canonical inequalities, fixed `p`, and the
   fixed target equality.
4. **`P_AC(t)` — word-domain arc-consistency box:** product of propagated
   finite-domain sizes after generalized arc consistency (AC) on every exact
   integer constraint.  This is local propagation, not exact feasibility.

Both propagation boxes are sound upper bounds: all convergence checks passed
and every exact solution boundary word was verified to lie inside both boxes
(`soundness=True` in the output).  The product of boundary domain sizes is
conservative because cross-word correlations are not represented.

---

## 2. Measurements

### 2.1 Circuit dimensions and raw boundary bits

| p | B | b | gates | mul | add/sub | mux | word vars | q vars | s vars | raw boundary bits | p/2^B | 4(B-log2 p) bits |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 127 | 7 | 6 | 146 | 61 | 60 | 24 | 174 | 61 | 60 | 28 | 0.9922 | 0.0453 |
| 251 | 8 | 7 | 170 | 71 | 70 | 28 | 202 | 71 | 70 | 32 | 0.9805 | 0.1138 |
| 509 | 9 | 8 | 194 | 81 | 80 | 32 | 230 | 81 | 80 | 36 | 0.9941 | 0.0339 |
| 1021 | 10 | 9 | 218 | 91 | 90 | 36 | 258 | 91 | 90 | 40 | 0.9971 | 0.0169 |
| 2039 | 11 | 10 | 242 | 101 | 100 | 40 | 286 | 101 | 100 | 44 | 0.9956 | 0.0254 |
| 4093 | 12 | 11 | 266 | 111 | 110 | 44 | 314 | 111 | 110 | 48 | 0.9993 | 0.0042 |

The last column is the inequality information `4(B-log2 p)` retained at a
4-word boundary for canonical ranges `0<=w<p`.

### 2.2 Exact boundary counts vs propagation boxes vs thresholds

Exact solution scalars for the four fixtures with AC are
`[12,25,49,62]` (`p=127`), `[22,45,89,112]` (`p=251`),
`[43,88,174,219]` (`p=509`), `[89,180,358,449]` (`p=1021`);
always 4 x-only aliases.  Mid-cut is `t=floor(b/2)`.

| p | B | b | b/3 | b/6 | raw 4B | w_F(mid) | w_F(max) | w_box int | w_box AC | w_E(Q) | max w_box / (b/3) | verdict |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 127 | 7 | 6 | 2.00 | 1.00 | 28 | 3.00 | 6.00 | 27.95 | 27.95 | 2.00 | 13.98 | FAIL > b/3 |
| 251 | 8 | 7 | 2.33 | 1.17 | 32 | 3.00 | 7.00 | 31.89 | 31.89 | 2.00 | 13.67 | FAIL > b/3 |
| 509 | 9 | 8 | 2.67 | 1.33 | 36 | 4.00 | 8.00 | 35.97 | 35.97 | 2.00 | 13.49 | FAIL > b/3 |
| 1021 | 10 | 9 | 3.00 | 1.50 | 40 | 4.00 | 9.00 | 39.98 | — | 2.00 | 13.33 | FAIL > b/3 |
| 2039 | 11 | 10 | 3.33 | 1.67 | 44 | 5.00 | 10.00 | 43.97 | — | 2.00 | 13.19 | FAIL > b/3 |
| 4093 | 12 | 11 | 3.67 | 1.83 | 48 | 5.00 | 11.00 | 48.00 | — | 2.00 | 13.09 | FAIL > b/3 |

Exact facts visible in the per-cut tables:

- **`|F_t|=2^t`** for every cut `t=0..b` in every fixture; exact forward
  width grows linearly from 0 to `b` at the output.  A midpoint split still
  needs forward/backward boundary widths `~b/2` (`3,3,4,4.5,5,5.5` bits for
  `b=6..11`), above `b/3` and far above `b/6`.
- **Propagation boxes stay full:** for every fixture and every cut `t>=1`,
  interval propagation leaves all four boundary word intervals `[0,p-1]`, so
  `P_int=p^4` and `w_box=4 log2 p` (e.g. `p=127`: `260,144,641 = 2^27.95`;
  `p=509`: `67,122,964,561 = 2^35.97`).
- **AC is essentially identical:** at `p=127,251`, AC leaves the full box
  `p^4` at every `t>=1`.  At `p=509, t=1` only, AC prunes two X-word domains
  from 509 to 464 (`P_AC=55,779,102,976`, 35.70 bits; 16.9% eliminated at
  that single cut); every cut `t>=2` is full `p^4` again.  Across the whole
  circuit only 20/169, 22/197, 27/225 non-fixed word domains were pruned
  (mostly near inputs/constants; minimum domain 2); quotient/carry domains
  were filtered only locally near inputs.  AC converged in 179/205/233
  constraint revisions (roughly `0.2 / 0.8-1.1 / 3.8-5.0 s` at
  `p=127/251/509`, varying with load).
- **Exact target-consistent count is tiny but not free:** `|E_t(Q)|<=4`
  (`w_E<=2` bits) because the target fixes the answer up to four aliases.
  At `p=127`, mid-cut `t=3`: exact forward `|F_t|=8`, exact solution
  `|E_t(Q)|=4`, while both propagation boxes are `127^4 = 260,144,641`
  states (27.95 bits) — about 25.95 bits larger than the exact
  target-consistent set and 24.95 bits larger than the exact forward image.  Local propagation cannot identify the 4 feasible boundary
  tuples; exact enumeration of the `2^b` inputs is what found them.

### 2.3 Inequalities and fixed-modulus constraints

Single multiplication `a*b = w + q*p` with canonical `a,b,w in [0,p)` has
`p^2` solutions; boundary projections have sizes:

| p | B | p/2^B | mul solutions | proj (w,q) | proj (a,w) | fixed-mod elim raw | fixed-mod elim canonical | ineq elim given mod raw | B-log2 p bits/word |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 127 | 7 | 0.9922 | 16129 | 4520 | 16003 | 0.992188 | 0.992126 | 0.015564 | 0.0113 |
| 251 | 8 | 0.9805 | 63001 | 16890 | 62751 | 0.996094 | 0.996016 | 0.038681 | 0.0285 |
| 509 | 9 | 0.9941 | 259081 | 66671 | 258573 | 0.998047 | 0.998035 | 0.011684 | 0.0085 |
| 1021 | 10 | 0.9971 | 1042441 | 258004 | 1041421 | 0.999023 | 0.999021 | 0.005851 | 0.0042 |
| 2039 | 11 | 0.9956 | 4157521 | 995486 | 4155483 | 0.999512 | 0.999510 | 0.008770 | 0.0064 |

- **Inequalities retain almost nothing on the sparse fixture family**
  `p=2^B-c`: `0.004–0.029` bits per word, `0.017–0.114` bits at a 4-word
  boundary; the fraction of raw boundary tuples satisfying canonical
  `w<p` is `(p/2^B)^4 = 0.924–0.997` (eliminates only 0.3–7.6%).
- **Fixed-modulus congruence** (`w ≡ a*b mod p` / existence of integer `q`)
  eliminates `1-1/p` (`99.2–99.95%`) of canonical triples and `1-2^{-B}` of
  raw B-bit triples, i.e. it removes about `B` bits and leaves the full
  `~2B` bits of a multiplication boundary.  Conditional on the fixed-modulus
  relation, canonical inequalities remove only `0.6–3.9%` of raw valid
  triples here.
- Illustration with dense B-bit primes (not the sparse fixture family):
  for `B=7,p=67`, `B-log2 p=0.625` bits/word, `4(B-log2 p)=3.74` bits at a
  4-word boundary, `(p/2^B)^4=0.075`, and inequalities remove `72.6%` of
  fixed-modulus-consistent raw triples.  Even this denser case leaves about
  `4B-4` raw bits (~36 bits at `B=10`) — far above `b/3`, and the fixture
  family's near-sparse modulus hides the inequality effect almost entirely.
- Per-gate boundaries never fall below one field word: `(w,q)` at `p=127`
  has `4520` states (12.14 bits), `(a,w)` has `16003` (13.97 bits), and
  add/sub projection `(w,s)` has `2p-1` states (~`B+1` bits).  All exceed
  `B > b/3`.

### 2.4 Realistic coordinate arithmetic vs random arithmetic circuits

Controls used the same `p,B,b`, exact gate counts, variable counts, modulus,
depth and cut schedule (all six dimensions asserted equal):
`rand_const` = nonlinear ladder with random constants/target;
`rand_ladder` = random invertible shear arithmetic block with exact same
gate/variable counts.  Results over 3 seeds per fixture (18 rows):

| p | control | seeds | exact `F_t` profile | mid interval box | mid AC box |
|---:|---|---:|---|---:|---:|
| 127 | rand_const | 3 | `[1,2,4,8,16,32,64]` | `127^4` | `127^4` |
| 127 | rand_ladder | 3 | `[1,2,4,8,16,32,64]` | `127^4` | `127^4` |
| 251 | rand_const | 3 | `[1,2,4,8,16,32,64,128]` | `251^4` | `251^4` |
| 251 | rand_ladder | 3 | `[1,2,4,8,16,32,64,128]` | `251^4` | `251^4` |
| 509 | rand_const | 3 | `[1,2,4,8,16,32,64,128,256]` | `509^4` | skipped (`B>8`) |
| 509 | rand_ladder | 3 | `[1,2,4,8,16,32,64,128,256]` | `509^4` | skipped (`B>8`) |

Every control row reproduces the realistic boundary profile `2^t` and the
same full-box propagation result `p^4`; random constant target
multiplicities occasionally differ (e.g. 51 preimages in one `p=509`
`rand_const` seed) without changing boundary profiles or boxes.  Thus the
curve/coordinate structure supplies no separator-width advantage over random
arithmetic circuits of equivalent dimensions.

---

## 3. DP cost model and thresholds

Let the effective boundary have `w` bits (at most `2^w` surviving boundary
states), `L` layers, and transition cost `C`.

- **Explicit boundary-state DP:** time `O(L 2^w C)`, memory `O(2^w)`
  (plus the state table; streamed transitions do not reduce time).
- **Pairwise compatibility** (testing every left/right boundary state pair
  when transitions/cuts are not factorized): time `O(L 2^{2w} C)`, memory
  can remain `O(2^w)` with streaming, but time is quadratic in the state
  count.
- **Thresholds:** for total time `2^{b/3+o(b)}` with polynomial construction
  factors charged separately, linear DP requires `w<=b/3`; pairwise
  compatibility requires `2w<=b/3`, hence `w<=b/6`.

Measured widths against thresholds:

| p | b | L | b/3 | b/6 | w_box(int) | log2(L 2^w) | log2(L 2^{2w}) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 127 | 6 | 146 | 2.00 | 1.00 | 27.95 | 35.14 | 63.10 |
| 251 | 7 | 170 | 2.33 | 1.17 | 31.89 | 39.30 | 71.18 |
| 509 | 8 | 194 | 2.67 | 1.33 | 35.97 | 43.57 | 79.53 |
| 1021 | 9 | 218 | 3.00 | 1.50 | 39.98 | 47.75 | 87.73 |

The propagation box width is `~4 log2 p ≈ 4b` bits, roughly `13.1–14.0x`
the linear threshold `b/3` and `26.2–28.0x` the pairwise threshold `b/6`.
Even the exact forward-DP width is `b` at the output and `~b/2` at a
midpoint bidirectional split, still above both thresholds.  The tiny
`w_E(Q)<=2` is not an obtainable DP width: it is the exact solution
projection, whose recovery is the original inversion problem, while local
propagation leaves `~13x` larger boxes.

---

## 4. Stopping-rule check and verdict

- **Effective width above threshold:** yes, in every fixture and every cut
  `t>=1`; propagation width `4 log2 p` with ratio `13.1–14.0` to `b/3`, no
  downward trend, and raw boundary `4B` is larger still.
- **Propagation cost:** interval propagation is cheap; word-domain AC is
  `O(p^2)` per multiplication revision worst case and took roughly
  `0.2 / 1.1 / 5.0 s` for the three AC fixtures, but it leaves boundary
  domains full at all
  cuts after `t=1` (only a 16.9% elimination at one `p=509,t=1` cut).
  Local propagation is therefore polynomial, not exponential, in this
  word-level model; it fails by not pruning rather than by blowing up.
  Exact feasibility was obtained only by exhaustive `2^b` simulation; no
  cheap exact filter is exhibited.  Compatibility is pairwise quadratic
  (`2^{2w}`) with no factorization found, triggering the `b/6` threshold.
- **Gains only from sparse toy moduli:** the fixture family `p=2^B-c`
  makes canonical inequalities retain only `0.004–0.114` bits at a 4-word
  boundary; dense moduli retain at most ~4 bits there, still leaving `~36`
  raw bits at `B=10` and no propagation-box reduction.
- **Controls:** random arithmetic circuits of identical dimensions give the
  same `2^t` boundary profiles and full `p^4` boxes; no curve-specific gain.

**Scope and limitations (proved vs empirical).** The circuit simulation,
exact boundary state counts `F_t`/`E_t(Q)`, interval propagation, word-domain
AC, gate/variable counts, and inequality/fixed-modulus fractions are exact
for the stated tiny fixtures.  AC/interval propagation are local
consistency heuristics; this does not rule out every conceivable non-local
or higher-arity propagation/elimination scheme, nor other arithmetic
encodings.  It is not an impossibility theorem and does not claim generic
lower bounds.  It establishes that the natural explicit integer
quotients/carries, canonical inequalities and fixed-modulus constraints do
not produce the required small effective separator on this smallest
scalar-multiplication circuit, and no `O(n^(1/3))` algorithm is obtained.

---

## 5. Files and reproducibility

- `carry_separator_toy.py` — standalone exact toy and propagation study
  (Python 3, standard library; runtime ≈14–15 s).
- `carry_separator_output.txt` — captured output, including all per-cut
  tables, exact/AC/interval comparisons, single-gate counts, controls and
  DP cost table.

Reproduce with:

```powershell
python carry_separator_toy.py
```

## Audit note (`CARRY_SEPARATOR_AUDIT.md`)

Sound negative within toy scope; rerun15.28s all non-timing output matched;
circuit counts, F_t=2^t, E_t<=4, interval/AC full boxes p509 t1 exception,
width ratios13.09-13.98x b/3, 18 controls, single-gate fractions/DP table
verified; stopping/no-O(n^(1/3)) supported. Corrections:
1. Dense p67 B-log2p=.934 not.625.
2. AC quotient/carry "only locally near inputs" false for quotients: q domains
   pruned across every ladder step and final target gate (word-domain/min2
   otherwise verified).
3. Inequality range.017-.114 bits inconsistent table; full six-fixture range
   .0042-.1138 bits (p4093 .0011 bits/word).
4. "Gains only sparse toy moduli" backwards; dense-modulus propagation boxes
   not actually run.
5. Minor mild ratio decline asymptote~12 not no trend; rand_const dimension
   equality not asserted code; mixed floor/average midpoint widths; script
   "~1-3%" vs actual0.3-7.6%.
Negative verdict unchanged.
