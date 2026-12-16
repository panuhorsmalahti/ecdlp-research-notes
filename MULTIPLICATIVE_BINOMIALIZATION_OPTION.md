# Multiplicative binomialization of inverse scalar-multiplication circuits

**Priority 4 diagnostic toy — exact negative/stopped result**

Files:
- `MULTIPLICATIVE_BINOMIALIZATION_OPTION.md` (this note)
- `multiplicative_binomialization_toy.py`
- `multiplicative_binomialization_output.txt`

Run from `workspace` with:
```text
python multiplicative_binomialization_toy.py > multiplicative_binomialization_output.txt
```
Latest measured wall time: **11.18 s** (Python 3.13.14; earlier runs 9.3–9.9 s; wall time and per-SNF timings are the only run-dependent outputs). All non-timing numbers below are copied from `multiplicative_binomialization_output.txt`.

**Scope/status.** This is a smallest falsifiable study of Priority 4 of `CODEX_NEXT_IDEAS_4.md`, read against `RESEARCH_FRONTIER_STATUS_20261215.md` and `RESEARCH_LOG.md` through Sec.139. It is an exact toy diagnostic on ordinary prime-field elliptic subgroups with `b = 5`; it is **not** an ECDLP algorithm, establishes no speedup, and makes **no rho/sub-cube-root/`O(n^(1/3))` claim**. The stopping rule is triggered: additive defect stays proportional to the number of additive gates, no schedule removes it, and root extraction alone never completes a toy inverse.

---

## 1. Formalization

### 1.1 Torus variables, exponent matrix, and two gate classes

For a fixed prime `p`, put `N = p - 1` and `F_p^* = <g>`. Each **nonzero** quantity computed by a straight-line arithmetic circuit receives a torus variable `z_j in F_p^*` (`j = 1..m`). A circuit is split into two gate classes.

**Multiplicatively compatible gates** (multiplication, squaring, inversion, nonzero-constant scaling/division):
```text
z_k = c * prod_i z_i^{e_i},    c in F_p^*, e_i in Z
```
This is exactly one monomial equation
```text
prod_j z_j^{A_ij} = C_i,       A_ij in Z, C_i in F_p^*.
```
Stacking all such gates gives the **integer exponent matrix** `A in Z^{s x m}` and right-hand side `C in (F_p^*)^s`. If a product gate has only known-constant inputs, it still introduces a fresh computed-quantity variable (`z_k = c` is a one-term monomial row); this avoids silently folding away the formula.

**Genuine additive gates** (field addition/subtraction of at least two nonconstant terms, or a nonconstant wire plus a nonzero constant):
```text
z_k = c_0 + sum_l c_l z_{i_l}.
```
This is **not** binomial in the torus variables. Introducing `z_k` merely relocates the addition:
```text
z_k - sum_l c_l z_{i_l} = c_0.
```
It becomes monomial only on a special branch where a sum/difference is zero (a zero-coordinate branch), or under an extra algebraic relation that collapses the number of terms. Thus field addition, not multiplication/inversion, is the principal obstruction.

### 1.2 Zero-coordinate exceptional branches

Every `z_j` above lies in `F_p^*`. If any computed wire or intermediate evaluates to `0`, that assignment is **outside the torus model** and is marked as an exception rather than included in `A`:

- an additive gate `z_k = u + v` with `u + v = 0` has `z_k = 0`;
- projective formulas can have zero intermediate/output coordinates on degenerate inputs even when the projective output is well-defined (e.g. `X3 = 0` when `P = -Q`, or `H = 0` for equal points in a generic addition formula);
- a projective target equality with affine target `(x_Q, y_Q)` has to handle `x_Q = 0` or `y_Q = 0` separately.

The implementation records every zero wire created by the builder. Gadget scans count these exceptions over all subgroup inputs; scalar chains use only zero-free branches and list the excluded branches explicitly (`k = 1` identity only, in these fixtures). Zero branches are not hidden in the SNF/solution count.

### 1.3 Smith normal form reduction

Substitute `z_j = g^{x_j}` and `C_i = g^{b_i}` with `x in (Z/NZ)^m`, `b in (Z/NZ)^s`. The monomial system is the linear congruence
```text
A x = b   (mod N).
```
Take an integer Smith normal form with unimodular transforms:
```text
U A V = D = diag(d_1, ..., d_r, 0, ..., 0),   d_1 | d_2 | ... | d_r,
```
where `U in GL_s(Z)`, `V in GL_m(Z)`, `r = rank_Z(A)`. Set `x = V y` and transform the right-hand side:
```text
D y = U b   (mod N).
```
Let `g_i = gcd(d_i, N)`. The system is consistent iff:

1. for every `i > r`, `(U b)_i == 0 (mod N)`;
2. for every `i <= r`, `(U b)_i == 0 (mod g_i)`.

If consistent, the solution set in the torus has:
- `m - r` free variables `y_{r+1}, ..., y_m in Z/NZ`;
- for each `i <= r`, `g_i` solutions for `y_i` modulo `N`;
- total number of torus solutions
```text
L_torus = N^(m-r) * prod_{i=1}^r g_i.
```
When `g_i = 1`, `y_i = d_i^{-1} (Ub)_i mod N` is obtained by exponentiation, so no root extraction is needed. When `g_i > 1`, one needs a `g_i`-tuple of roots (or a generator of the `g_i`-th roots of unity); this cost `C_roots` must be charged. The toy tracks `max |entry|` in `A, U, V` during SNF (coefficient growth) and the dense `U, V` storage `O(m^2)` integers. In these circuits every chain monomial matrix has **all invariant factors 1**; the only nontrivial invariant factors appear in the pure-monomial positive controls, where root multiplicities are explicit.

### 1.4 What counts as a genuinely additive residual constraint

Let `T_M subset (F_p^*)^m` be the torus solution set of the monomial equations `M` (including any monomial endpoint pins). For additive residual equations `g_1(z) = ... = g_{s_A}(z) = 0`, the additive defect is defined locally at a nonzero point `z*` by
```text
delta = rank(J_all) - rank(J_M),
```
where:
- `J_M` has rows `(A_ij / z*_j)` (the logarithmic Jacobian of `prod z_j^{A_ij} = C_i`);
- `J_all` stacks `J_M` with the gradients of all additive residuals (each gate row `z_k - c_0 - sum c_l z_{i_l}` has gradient `e_k - sum c_l e_{i_l}`).

`delta` is the number of independent additive conditions modulo all consequences of the monomial equations; it equals `dim T_M - dim(T_M cap {g=0})` locally and, for a smooth fixed-branch chain where all gate rows are triangular and full rank, it equals `m - rank(J_M)`. It is not merely the number of times an addition symbol was written. A gate additive constraint is called **redundant** when the independent defect is smaller than the nominal number of additive gates (`delta < s_A_gates`). Endpoint conventions matter:

- **Projective endpoint** `(X:Y:Z) = (x_Q:y_Q:1)` gives `X - x_Q Z = 0`, `Y - y_Q Z = 0` (homogeneous/Edwards), or `X - x_Q Z^2 = 0`, `Y - y_Q Z^3 = 0` with monomial wires `Z^2, Z^3` (Jacobian). These are extra **additive** rows (2 per branch); in a full-rank fixed-branch chain they are redundant with the gate rows and do not lower `delta`.
- **Normalized endpoint** computes affine output coordinates by monomial inversion/scaling and imposes `x = x_Q`, `y = y_Q`. These are **monomial** rows; they increase `rank(J_M)` by 2 and can absorb 2 additive gates, lowering `delta` by 2.

For raw gadget circuits with free inputs, every gate introduces a new output variable; ordering rows and columns by variable creation gives a triangular gate Jacobian with diagonal `1` (additive gate) or `1/z_out` (monomial gate). Hence gate rows are independent, `rank J_all = number_of_gates`, `rank J_M = s_M`, and `delta = s_A`. Symbolic tracking on a generic line slice certifies every wire is nonzero, so the diagonal entries are nonzero rational functions. This is also why the raw gate exponent matrix has SNF invariant factors all `1`.

---

## 2. Executed projective gadgets, schedules, and fixtures

### 2.1 Fixtures

All are exact prime-order subgroups of tiny ordinary prime-field curves (`b = ceil(log2 n) = 5`):

| Label | Curve | `p` | Curve params | `#E(F_p)` | `n` | Generator `G` |
|---|---|---:|---|---:|---:|---|
| W101 | `y^2 = x^3 + a x + b` | 101 | `a=1, b=28` | 92 = 4·23 | 23 | `(4,46)` |
| W103 | `y^2 = x^3 + a x + b` | 103 | `a=3, b=9` | 124 = 4·31 | 31 | `(13,44)` |
| W107 | `y^2 = x^3 + a x + b` | 107 | `a=1, b=10` | 92 = 4·23 | 23 | `(1,36)` |
| E101 | complete Edwards `x^2+y^2=1+d x^2 y^2` | 101 | `d=27` (nonsquare) | 92 = 4·23 | 23 | `(5,95)` |
| E103 | complete Edwards `x^2+y^2=1+d x^2 y^2` | 103 | `d=57` (nonsquare) | 124 = 4·31 | 31 | `(2,33)` |

W107 is used for formula verification only; scalar chains use W101, W103, E101, E103. Exact formula verification (exhaustive subgroup pairs including `P=Q` and `P=-Q`, plus 300 deterministic random projective rescalings per fixture) gives **4,752 pair-cases, 0 mismatches** across Jacobian, homogeneous, standard Edwards, low-add Edwards, and the dedicated Edwards doubling formulas.

### 2.2 Coordinate models and additive-gate counts

- **Jacobian** (`(X:Y:Z) -> (X/Z^2, Y/Z^3)`): doubling `A=X^2, B=Y^2, C=B^2, D=4XB, Z2=Z^2, Z4=Z2^2, E=3A+aZ4, F=E^2, X3=F-2D, Y3=E(D-X3)-8C, Z3=2YZ` has **4** additive gates; mixed/full addition has **6** additive gates (using the algebraically equivalent monomial simplification `Z3 = 2 Z1 Z2 H`).
- **Homogeneous Weierstrass** (`(X:Y:Z) -> (X/Z, Y/Z)`): cleared-denominator addition and doubling each have **6** and **4** additive gates respectively.
- **Standards Edwards projective addition** (the workspace formula `X3=AF((X1+Y1)(X2+Y2)-C-D), Y3=AG(D-C), Z3=FG`): **7** additive gates with two generic affine input points; **6** when the fixed base point's second operand is constant-folded. Dedicated doubling (`Z2=Z^2, Z4=Z2^2, T=dX^2Y^2, A=Z4-T, B=Z4+T, C=Y2-X2, D=2XYZ2, X3=DA, Y3=CZ2B, Z3=AB`) has **3** additive gates.
- **Low-add Edwards addition** (derived here by clearing the two affine Edwards denominators):
```text
A=Z1Z2; B=A^2; C=X1X2; D=Y1Y2; E=dCD;
F=B+E; G=B-E; Nx=X1Y2+Y1X2; Ny=D-C;
X3=A*Nx*G; Y3=A*Ny*F; Z3=F*G.
```
  This valid complete projective formula has **4** additive gates (it trades extra multiplications for fewer additions; `F,G,Nx,Ny` are the four additive gates). Dedicated Edwards doubling still has **3** additive gates.

The counts are formula-specific, not lower bounds. Monomial-only algebraic simplifications (`4XB`, `2Z1Z2H`, factoring constants) were applied so that the additive count does not include additions that can be removed by algebra; no general circuit lower bound over all possible recodings is claimed.

### 2.3 Normalization schedules

For every projective model the fixed-branch chain was exercised under three schedules:

1. **`proj`**: keep projective coordinates throughout; endpoint equality is imposed projectively by 2 extra additive rows (plus `Z^2,Z^3` monomial wires for Jacobian).
2. **`norm_end`**: run the whole chain projectively, then compute `1/Z` and affine `(x,y)` by monomial inversion/scaling; target endpoint is imposed by 2 monomial pins `x=x_Q, y=y_Q`.
3. **`norm_each`**: normalize after every doubling/addition, feed `Z=1` (affine coordinates) into the next formula, and pin final `x,y` monomially.

`norm_each` adds more monomial normalization gates and variables than `norm_end`; neither adds additive gates to the chain. Scalar chains are binary left-to-right double-and-add on the fixed bit string of `k`, initialized at the leading 1 bit with `R=G`. Each `k in {1..n-1}` is one scalar branch; `k=1` has no operations and is excluded as an identity branch. For all four chain fixtures, every `k=2..n-1` branch had **no zero wires** and nonzero target coordinates, so no nontrivial chain branch was dropped. (Generic addition gadgets do have zero inputs on degenerate pairs; see Sec. 3.2.)

---

## 3. Exact gadget measurements

### 3.1 Generic projective gadgets (symbolic free inputs)

Inputs are free torus variables at a zero-free generic subgroup point with fixed projective scales. `in` is the number of input variables; `sM` and `sA` are monomial and additive gates; `rankAll` is the number of gates, `m - in`; `delta = rankAll - rankM`; `free` is the SNF free torus dimension.

| Model | Op | in | m | sM | sA | rankM | rankAll | delta | SNF invariant factors | free | root mult | symbolic nonzero/total, maxdeg |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---|
| Jacobian | double | 3 | 20 | 13 | 4 | 13 | 17 | 4 | `[1]^13` | 7 | all 1 | 20/20, 12 |
| Jacobian | add | 6 | 28 | 16 | 6 | 16 | 22 | 6 | `[1]^16` | 12 | all 1 | 28/28, 13 |
| Homogeneous | double | 3 | 20 | 13 | 4 | 13 | 17 | 4 | `[1]^13` | 7 | all 1 | 20/20, 6 |
| Homogeneous | add | 6 | 26 | 14 | 6 | 14 | 20 | 6 | `[1]^14` | 12 | all 1 | 26/26, 8 |
| Edwards standard | double | 3 | 15 | 9 | 3 | 9 | 12 | 3 | `[1]^9` | 6 | all 1 | 15/15, 8 |
| Edwards standard | add | 6 | 24 | 11 | 7 | 11 | 18 | 7 | `[1]^11` | 13 | all 1 | 24/24, 8 |
| Edwards low-add | double | 3 | 15 | 9 | 3 | 9 | 12 | 3 | `[1]^9` | 6 | all 1 | 15/15, 8 |
| Edwards low-add | add | 6 | 22 | 12 | 4 | 12 | 16 | 4 | `[1]^12` | 10 | all 1 | 22/22, 8 |

`free = in + sA`; raw gate SNF is unimodular with all invariant factors `1` and no roots. Symbolic tracking represents every wire as an exact rational function in `F_p(t)` on a generic linear slice (univariate polynomial arithmetic with gcd normalization); the table reports no zero wire and maximum numerator/denominator degree 6–13.

### 3.2 Zero-wire exceptional inputs for generic gadgets

Scan over all nonzero subgroup input pairs `(P,Q)` at affine scale 1 (doubling: 22 inputs; addition: 22² = 484 ordered pairs):

| Model | Op | Total | Zero-wire branches | Fraction | Leading first-zero wires |
|---|---|---:|---:|---:|---|
| Jacobian | double | 22 | 0 | 0 | — |
| Jacobian | add | 484 | 66 | 0.13636 | `add_H:44, add_VmX3:22` |
| Homogeneous | double | 22 | 0 | 0 | — |
| Homogeneous | add | 484 | 66 | 0.13636 | `add_u:22, add_v2X1Z2_m_w:22, add_v:22` |
| Edwards standard | double | 22 | 0 | 0 | — |
| Edwards standard | add | 484 | 24 | 0.04959 | `add_H:22, add_prod_m_C:2` |
| Edwards low-add | double | 22 | 0 | 0 | — |
| Edwards low-add | add | 484 | 22 | 0.04545 | `add_Nx:22` |

Even complete Edwards formulas have zero **intermediate or output coordinates** on degenerate pairs (mostly `P=-Q`, where `x_3=0`; a few extra `H=0`/intermediate cancellations for standard Edwards). These are marked zero-coordinate exceptions and excluded from torus SNF/root counting. No doubling branch had a zero wire on nonzero subgroup points.

---

## 4. Scalar-multiplication chains: measured additive defect

### 4.1 Ranges over all valid branches

There are 24 tested configurations: 2 Weierstrass fixtures × {Jacobian, homogeneous} × 3 schedules, plus 2 Edwards fixtures × {Edwards standard, Edwards low-add} × 3 schedules. Valid branches per configuration are `n-1 = 22` or `30` (W101/E101: 21 valid + 1 identity exception; W103/E103: 29 valid + 1 identity exception). **Totals: 600 valid branches, 24 exceptions (all `k=1` identity), global delta range `1..34`; no nontrivial branch has `delta = 0`.**

| Model | Schedule | `sA_gates` range | `delta` range | `gate_reduction = sA_gates - delta` | `free_torus_dim` | `extra_add/extra_mon` |
|---|---|---:|---:|---:|---:|---:|
| Jacobian | `proj` | 4–34 | 4–34 | 0 | = delta | 2 / 0 |
| Jacobian | `norm_end` | 4–34 | 2–32 | 2 | = delta | 0 / 2 |
| Jacobian | `norm_each` | 4–34 | 2–32 | 2 | = delta | 0 / 2 |
| Homogeneous | `proj` | 4–34 | 4–34 | 0 | = delta | 2 / 0 |
| Homogeneous | `norm_end` | 4–34 | 2–32 | 2 | = delta | 0 / 2 |
| Homogeneous | `norm_each` | 4–34 | 2–32 | 2 | = delta | 0 / 2 |
| Edwards standard | `proj` | 3–30 | 3–30 | 0 | = delta | 2 / 0 |
| Edwards standard | `norm_end` | 3–30 | 1–28 | 2 | = delta | 0 / 2 |
| Edwards standard | `norm_each` | 3–30 | 1–28 | 2 | = delta | 0 / 2 |
| Edwards low-add | `proj` | 3–24 | 3–24 | 0 | = delta | 2 / 0 |
| Edwards low-add | `norm_end` | 3–24 | 1–22 | 2 | = delta | 0 / 2 |
| Edwards low-add | `norm_each` | 3–24 | 1–22 | 2 | = delta | 0 / 2 |

Per branch, operations are 1–4 doublings and 0–3 additions; `m` ranges from 12 (Edwards double-only, `proj`) up to 163 (W103 Jacobian `norm_each`). `sA` and `delta` grow with the popcount/length of the scalar chain. `norm_each` has the same `delta` as `norm_end` but more variables/monomial gates (e.g. at `k=7`, W101 Jacobian `m=79` vs `94`, `sM_total=61` vs `76`).

### 4.2 Exact SNF at representative branch `k=7` (`111`: 2 doublings + 2 additions)

| Fixture/model | Schedule | m | sM_total | sA_gates | extra(a/m) | delta | SNF rank | D set | maxcoef | free | root mult | `log2 L` | `5 + log2 L` | SNF time |
|---|---|---:|---:|---:|---|---:|---:|---|---:|---:|---|---:|---:|---:|
| W101 Jacobian | `proj` | 76 | 56 | 20 | 2/0 | 20 | 56 | `{1}` | 4 | 20 | all 1 | 132.877 | 137.877 | 0.099 s |
| W101 Jacobian | `norm_end` | 79 | 61 | 20 | 0/2 | 18 | 61 | `{1}` | 4 | 18 | all 1 | 119.589 | 124.589 | 0.127 s |
| W101 Jacobian | `norm_each` | 94 | 76 | 20 | 0/2 | 18 | 76 | `{1}` | 4 | 18 | all 1 | 119.589 | 124.589 | 0.213 s |
| W101 homogeneous | `proj` | 74 | 54 | 20 | 2/0 | 20 | 54 | `{1}` | 8 | 20 | all 1 | 132.877 | 137.877 | 0.095 s |
| W101 homogeneous | `norm_end` | 77 | 59 | 20 | 0/2 | 18 | 59 | `{1}` | 9 | 18 | all 1 | 119.589 | 124.589 | 0.101 s |
| W101 homogeneous | `norm_each` | 86 | 68 | 20 | 0/2 | 18 | 68 | `{1}` | 6 | 18 | all 1 | 119.589 | 124.589 | 0.186 s |
| E101 Edwards std | `proj` | 58 | 40 | 18 | 2/0 | 18 | 40 | `{1}` | 4 | 18 | all 1 | 119.589 | 124.589 | 0.045 s |
| E101 Edwards std | `norm_end` | 61 | 45 | 18 | 0/2 | 16 | 45 | `{1}` | 4 | 16 | all 1 | 106.302 | 111.302 | 0.047 s |
| E101 Edwards std | `norm_each` | 70 | 54 | 18 | 0/2 | 16 | 54 | `{1}` | 2 | 16 | all 1 | 106.302 | 111.302 | 0.096 s |
| E101 Edwards low | `proj` | 56 | 42 | 14 | 2/0 | 14 | 42 | `{1}` | 4 | 14 | all 1 | 93.014 | 98.014 | 0.040 s |
| E101 Edwards low | `norm_end` | 59 | 47 | 14 | 0/2 | 12 | 47 | `{1}` | 4 | 12 | all 1 | 79.726 | 84.726 | 0.070 s |
| E101 Edwards low | `norm_each` | 68 | 56 | 14 | 0/2 | 12 | 56 | `{1}` | 2 | 12 | all 1 | 79.726 | 84.726 | 0.100 s |

W103/E103 are in the output and show the same pattern with `log2 L = delta * log2(102)` (e.g. W103 Jacobian `proj`: delta 20, `log2 L = 133.449`, `5+ = 138.449`; E103 Edwards low `norm_each`: delta 12, `log2 L = 80.069`, `5+ = 85.069`). `log2 L` is exact because `L = N^free` and all root multiplicities are 1. SNF seconds are wall-time measurements and vary slightly by run; all combinatorial values are exact.

**Full SNF sweep.** W101 / Jacobian / `norm_each`, all 21 valid branches: 21/21 consistent, every invariant-factor set is `(1,)`, max `|entry|` in `A,U,V` is 4, max `m = 141`, total SNF time 6.441 s (max 0.700 s per branch), dense transform memory proxy max `m^2 = 19,881` integers.

### 4.3 Interpretation

1. **No root-extraction-only inverse.** For every tested chain and schedule, SNF has invariant factors all `1`, so `C_roots` has no nontrivial root at all (exponentiation would recover the monomial variables if the additive equations were absent). The free torus dimension equals `delta` and is at least 1 on every nontrivial branch. Therefore monomial elimination leaves `L = (p-1)^delta` torus points; additive residual equations are genuine and necessary. No branch returns a finite/unique candidate set from root extraction alone.
2. **Schedule reduction exists but is only a constant `-2`.** Normalizing the output and imposing the target as 2 monomial pins raises `rank(J_M)` by 2 and lowers `delta` by exactly 2 relative to `proj` (`gate_reduction = 2`). This is a real nonzero-fraction reduction on small branches: at `k=2` Edwards doubling-only, `sA=3`, `proj delta=3`, normalized `delta=1` (2/3 = 66.7% reduction, the weakest branch in the whole study, still nonzero); at `k=7` E101 Edwards low-add, 14→12 (1/7 = 14.3%); at `k=7` W101 Jacobian, 20→18 (1/10 = 10%). As chain length grows, `sA = Theta(b)` and the fraction `2/sA -> 0`. In the `proj` schedule the two projective endpoint additive rows are redundant with the full-rank gate Jacobian; they do not reduce `delta`.
3. **`norm_end` vs `norm_each`.** Both absorb 2 additive gates, with identical `delta`/`free`, but `norm_each` increases variables, monomial gates and SNF time; per-operation normalization alone does not remove additive gates.
4. **Model/formula comparison.** For fixed-output-size doubling/addition chains the additive counts per gate are: Jacobian 4/6, homogeneous 4/6, Edwards standard 3/7 generic (3/6 fixed-G), Edwards low-add 3/4 (3/6 fixed-G). Low-add Edwards is the best additive per-operation model here, a constant-factor formula improvement, not an exponent change; all models have `delta` linear in the number of additions in the chain. Model conversion / rational-map costs were not hidden: these are native-coordinate circuits only.

---

## 5. Positive and negative controls

### 5.1 Positive controls: pure monomial gadgets with known solutions

Over `F_101^*`, `N = 100`, with RHS computed from planted values (the solver uses discrete logs `b_i` of the field constants, not the constants themselves):

| Control | `diag(A)` | SNF `D` | `gcd(D_i, 100)` | root multiplicities | free | total solutions | planted satisfies | planted found | enumerated | maxcoef |
|---|---|---|---|---:|---:|---:|---|---|---:|---:|
| `unique_coprime` | `3,7,11` | `1,1,231` | `1,1,1` | `1,1,1` | 0 | 1 | True | True | 1 | 231 |
| `nontrivial_roots` | `2,2,1` | `1,2,2` | `1,2,2` | `1,2,2` | 0 | 4 | True | True | 4 | 2 |

- `unique_coprime`: every invariant factor is coprime to `N=100`; all `g_i=1`, so the unique solution is obtained by exponentiation, and the planted point is recovered.
- `nontrivial_roots`: SNF `diag(1,2,2)` gives `g=(1,2,2)`, 4 solutions (the sign choices on the two squared variables); explicit enumeration recovers all 4 and the planted point. This demonstrates the `C_roots` / multiplicity charge in the formal reduction.

### 5.2 Negative/obstruction and random additive controls

- **Pure additive gadget** `z3 = z1 + z2` over `F_101`, with `z1,z2` free: `m=3, sM=0, sA=1, rank_M=0, rank_all=1, delta=1, free_torus_dim=3`, actual wire values `(3,5,8)`. SNF is empty; no monomial row exists to eliminate the addition.
- **Random additive circuits**: 4 inputs, 30 monomial gates, requested `n_add in {8,14,20}` genuine additions, 20 deterministic seeds each. All have nonzero values. Columns show ranges/values (all 20/20 trials per row): `delta(free) = observed sA`, `delta(input-pinned) = observed sA`, and with 2 terminal pins on independent additive-gate outputs `delta(input+2 pins) = observed sA - 2`, drop 2, extra pin rows 2.

| Requested `n_add` | Trials | Observed `sA` | `delta` (free inputs) | `delta` (4 inputs pinned) | `delta` (inputs + 2 terminal pins) | drop |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 20 | 8 | 8 | 8 | 6 | 2 |
| 14 | 20 | 14 | 14 | 14 | 12 | 2 |
| 20 | 20 | 20 | 20 | 20 | 18 | 2 |

One input-pinned random control (`n_add=14`, seed 0): `m=48, rank=34, D_set=[1], maxcoef=14, free=14, root_mult_set=[1], consistent=True`. Every random control obeys `delta = sA`; with free inputs, terminal pins raise full rank and do not lower `delta`. Once inputs are pinned (no free inputs, matching a fixed-branch scalar chain), 2 terminal monomial pins lower `delta` by exactly 2 — the same mechanism as normalized elliptic schedules. The `-2` normalization reduction is therefore generic monomial pinning, not an elliptic-specific phenomenon.

---

## 6. Full cost accounting

With `r` binary branches, monomial residual count `L`, and verification cost `C_verify` per root/free assignment, the Priority 4 model is
```text
T = C_transform + 2^r ( C_SNF + C_roots + L * C_verify ).
```
For the toy scalar chains:

- **Branching `r`.** Full scalar branching in these `b=5` toys has `r = 5` (`2^5 = 32` branches), with one valid branch per `k in {2..n-1}` and the `k=1` identity exception. This branch count is exhaustive; no selector-compression is claimed.
- **`C_transform`.** Assembling integer rows from the circuit and dense integer `U,V` transforms costs the measured SNF time (e.g. 0.040–0.213 s per representative branch at `k=7`; full 21-branch sweep 6.441 s total) plus trivial `O(m+s)` circuit assembly. `C_transform` is per branch/per target with no reused large preprocessing table; fixture setup is only an `O(n)` subgroup point list in this diagnostic and is not hidden as a solver asset.
- **`C_SNF`, coefficient growth, memory.** Dense SNF uses `O(m^2)` transform entries; max `m^2 = 19,881` integers in the heaviest swept branch. Tracked `max |entry|` in `A,U,V`: raw gadgets 1; representative chain branches 2–9 (W101/E101 table; W101 `norm_each` full sweep max 4; random control max 14; positive `unique_coprime` control 231). Integer entries remained small here; the toy charges `C_SNF` directly and makes no asymptotic claim that coefficient growth stays bounded for larger circuits.
- **`C_roots`.** All elliptic gadgets and all 600 valid chain branches have invariant factors `1`, so `C_roots = 0` nontrivial field roots (exponentiation is the identity/free action mod `N` once exponents are known). Positive control `nontrivial_roots` separately exhibits `g=(1,2,2)` and 4 roots, confirming that nontrivial `g_i > 1` would be charged and would multiply `L`.
- **`L` and `L C_verify`.** `L = (p-1)^delta * prod g_i = (p-1)^delta` in every tested chain, with `log2 L = delta log2(p-1)` exactly. At `k=7` representative branches: W101 Jacobian `proj`, `delta=20`, `log2 L=132.877` (100^20 candidates); W101 Jacobian `norm_end`, `delta=18`, `log2 L=119.589`; E101 Edwards low-add `norm_end`, `delta=12`, `log2 L=79.726`; E101 Edwards low-add `proj`, `delta=14`, `log2 L=93.014`. Multiplying by `2^5` gives `r + log2 L` from 84.726 to 138.449 bits at the representative branch; the global valid-branch range is `delta=1..34` (candidate counts up to roughly `34 log2(102)` bits per branch). `C_verify` is `O(sA + m)` field operations per candidate to test the additive residuals or full chain; no random-sampling shortcut is assumed.
- **Success probability.** For the correct branch, enumerating all `L` torus assignments and filtering by all `delta` independent additive residuals succeeds with probability 1 and costs `L`; the true wire assignment is among them. A uniformly random torus assignment passes `delta` independent additive residuals with heuristic probability about `p^{-delta}` (no gain over enumeration). Root extraction alone returns `L` candidates and cannot decide among them because no monomial equation enforces the additive residuals. Root extraction alone therefore **never completes** a toy inverse.
- **Stopping rule.** Additive defect remains proportional to the arithmetic circuit size (number of additions per chain): at `b=5`, `sA_gates` ranges 3–34 and `delta >= 1` everywhere, with no schedule reaching 0. Normalization gives only a constant `-2`; all model choices retain linear growth. The Priority 4 stopping rule is triggered.

---

## 7. Caveats and honest limitations

1. **Toy scale / selected formulas.** Only `b=5`, `p in {101,103,107}`, and prime-order subgroups `n in {23,31}` were tested. The additive gate counts are for the explicit formulas in the script (including the derived low-add Edwards addition); they are not lower bounds over all possible elliptic addition chains, coordinate systems, or alternative encodings. `norm_each`/`norm_end` were tested; other normalization/batching schedules could change monomial variable counts, but the triangular/Jacobian argument shows the additive defect of a fixed straight-line encoding is the count of independent non-monomial gates, and the `-2` endpoint effect is generic pinning.
2. **Local/Jacobian rank vs global ideal membership.** The defect `delta` is a local Jacobian rank at a verified nonzero branch point, checked exactly over `F_p`; a global polynomial consequence on a singular sublocus is not ruled out by rank alone. For these fixed-branch chains the gate Jacobian is triangular with nonzero diagonal, so the rank statement is exact on the whole zero-free branch; raw gadget additive residuals are independent for the same reason. The symbolic `F_p(t)` line-slice check certifies nonzero wires on a generic slice; it is a symbolic nonzero check, while the generic Jacobian rank is also checked exactly in finite fields in the script.
3. **Zero-coordinate branches.** They are marked and excluded from the torus SNF/root count. They were absent for all tested nontrivial scalar-chain branches (`k=2..n-1`) but present for 4.5–13.6% of generic addition gadget input pairs. A complete solver would need separate handling; no completeness claim over zero branches is made.
4. **Root extraction is not free in general.** In these smooth-order toys all relevant `g_i=1`; the positive controls show nontrivial roots (4 solutions) and SNF coefficient growth (231). Any larger `g_i` adds `C_roots` and multiplies `L`; no hidden assumption that arbitrary multiplicative discrete logarithms are free is made (the toy converts field RHS constants to exponents only in the tiny prime-order groups where a full log table is trivial, and charges this as diagnostic bookkeeping).
5. **No preprocessing/table is concealed.** Fixture subgroup points and primitive roots are tiny `O(p)`/`O(n)` diagnostic tables, not reusable speedup tables. The accounting includes per-branch SNF, root/free enumeration `L`, and per-candidate verification; there is no sub-rho or `O(n^(1/3))` algorithm, and the result is negative/stopped for Priority 4.

---

## 8. Bottom line

- **Verified exact result:** on all tested projective models and normalization schedules, monomial elimination leaves a genuine additive residual of dimension `delta = sA_gates` (projective) or `delta = sA_gates - 2` (normalized endpoint), never 0; SNF invariant factors are all `1`, root multiplicities all `1`, and root extraction alone leaves `L = (p-1)^delta` candidates.
- **Only nonzero-fraction schedule effect:** affine endpoint pinning reduces defect by exactly 2; this is a constant-factor effect, proportionally vanishing as chains lengthen, and is reproduced by random input-pinned circuits with two terminal monomial pins.
- **Formula effect:** low-add Edwards addition (4 additive gates vs 6/7) and dedicated Edwards doubling (3 vs 4) improve the additive constant but not the linear growth.
- **Verdict:** honest negative; Priority 4 stopping rule triggered; no claim of `O(n^(1/3))` or any exponent improvement.

## Audit note (`MULTIPLICATIVE_BINOMIALIZATION_AUDIT.md`, negative/stopped stands)

Rerun deterministic output matches stored (11.366s printed/11.93s external vs
stored11.183s). Verified4752 formula cases/0 mismatches,4 coordinate models+
dedicated Edwards doubling/5 fixtures; raw gadget SNF/defect/free/zero-wire
scans;24 configs/600 valid branches/24 k1 no-ops/global delta1..34;k7 SNF table;
21-branch sweep all(1,) maxcoef4 maxm141 m²19881; controls/random additive
controls; -2 normalization and low-add constant-factor effects; stopping
supported; SNF/congruence/root-count formulas/defect essentially correct.
Corrections:
1. RHS constants converted to exponents via explicit tiny O(p) discrete-log
   table; cost only in caveats not T; "exponentiation is free" wrong; charging
   strengthens negative.
2. C_transform defined as measured SNF time while C_SNF also in T; separate
   assembly/preprocessing from per-branch SNF.
3. Option line233 low-add Edwards "3/6 fixed-G" wrong: fixed-G low-add remains
   4 additive gates; only standard Edwards drops7->6.
4. Output[1] reports Edwards #E(Fp)93/125 because curve_points_edwards double-
   counts identity(0,1); true orders92/124.
5. r=5,2^5=32 upper bound; only n-1 scalar branches built(22/30,valid21/29);
   k=1 no-op circuit for target G not group identity.
6. Clarify proj->norm rank(J_M) change (normalization adds gates/vars;2 pins
   give-2); qualify "all chain invariant factors1" verified SNF branches (24
   reps+21 sweep); maxcoef updated per outer pivot only.
7. Compare r+log2L(~11.6 bits min at k2) vs b/3+o(b)(~1.67 at b5); preprocessing
   O(n) points/tiny O(p) tables not O(1). No O(n^(1/3))/ECDLP claim.
