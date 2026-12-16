# C11 — Denominator stress option: rational reconstructed bases vs reciprocal denominator growth (C11-23)

**Scope.** Adversarial stress test of active C10-E12 rational bases `u ≡ a/b (mod M)`
against reciprocal denominator growth and the complete Hexagon CRT bit target.
**Deliverables.** `C11_DENOMINATOR_STRESS_OPTION.md`,
`c11_denominator_stress_toy.py`, `c11_denominator_stress_output.txt`.
**Environment.** Deterministic Python 3.13 stdlib only, no randomness. Saved
runtime **1.649 s** total (Sec. 1 formal/controls 0.058 s; Sec. 2 correlated
boxes 0.002 s; Sec. 3 prime fields 1.393 s; Sec. 4 extension rings + n=256
0.188 s). All claims below are verified by the exact runs in the saved output.

## Verdict at a glance

| Question | Exact toy result | Verdict |
| --- | --- | --- |
| Does uniform clearing keep best short rational reps small? | Positive range: `a^e v^H ≡ u^e v^(H-e)`; negative range `a^e u^L v^U ≡ u^(e+L) v^(U-e)`. 700 positive + 600 negative checks, 0 failures on `M=7,9,16,25,27,49`. | Identity is exact, but width is `L+U` and negative exponents add a `u^L v^U` multiplier and `gcd(u,M)=1`/bad-prime requirements. |
| Do best admissible rational reps reduce the complete CRT target in actual small Hexagon prime fields? | Tight actual-domain caps, full query, `h=2`: passes 22/22 (`+2` to `+543` bits saving vs positive). Natural full-box caps: **fails 7/22** (`p=7,11,23,79,83,97,101`, deltas `+25,+12,+9,+7,+436,+330,+176` bits). h-scan over 260 actual instances: `rat>=pos` 6, `rat>=signed` 19, envelope saves but exact target loses 3. | **Fails the general stopping rule.** Rational envelope/immediate caps are not enough; tight caps and per-instance checks are mandatory. |
| Do correlated exponent rectangles help rational reps? | Rational correlated corner max is strictly below the independent exponent rectangle in every tested prefix box (`p=11..31`), gaps 3–17 bits; but in `p=19` one box rational corner max exceeds positive corner max by `21233×` (denominator inflation). | Correlation tightens the rational bound but does not rescue denominator inflation. |
| What about repeated bases / Hankel collisions? | `p=7,h=2,d=2,B=4`: value `4` occurs in 5 cells, full-box cap `3·9+2·3=33` vs naive one-occurrence cap `9`; merging by value gives cap 33 (actual query cap 6). | Naive dedup caps **undercount**; multiplicity-weighted cap sums are required. Height product is unchanged after correct merging. |
| Failed denominator candidates? | `M=16,a=7`: valid `(5,3)` h=5 vs non-unit `(-2,2)` h=2, `gcd(2,16)=2`; `M=27,a=8`: valid `(5,4)` h=5 vs `(-3,3)` h=3, `gcd=3`. Actual F16 lifted bases: 300/848 have a smaller non-unit candidate (example `(1,9,8,0)`: valid h=8 vs `v=2` h=2). | Rejection of `gcd(v,M)>1` is essential; prime fields have no nonzero non-unit `v`, prime-power/ring moduli do. |
| Extension rings `m≥2`? | Exact ring toys F25/F16: vector common-denominator reconstruction reduces small-query `G0` (`228→100`, `440→264`, `648→416` bits on tiny queries), revised LLL multiplier + CRT reconstruction verified. But n=256 reduction term `(m-1)E⌈log2 Aν⌉` and multiplier/prefactor costs are unchanged; typical vector base-term saving is only fraction `1/(m+1)`, giving `13.0%, 6.1%, 3.5%, 1.2%` of `G0` for `m=2,3,4,7` (optimistic half-base upper bound `19.7%,12.3%,8.9%,4.9%`). | **Stop general extension-ring proposal.** Retain at most an instance-checked prime-field `m=1` constant-factor hybrid with `v=1` fallback; universal CRT heights remain `Θ(E log q)`. No `O(n^(1/3))`, ECDLP or index-calculus claim. |

---

## 1. Formalization

### 1.1 Admissible representatives and clearing

Let `M` be the coefficient modulus (prime `p=q` for prime fields, prime power/ring
coefficient modulus `q=p^m` in controls). A rational representative of a unit
`a ∈ (Z/MZ)^×` is `(u,v)` with

```
u ≡ a·b (mod M),   b>0,   gcd(b,M)=1,   minimize h = max(|u|, b).
```

Write `b=v` below. The best representative minimizes `(max(|u|,v), |u|+v, v)`.
The signed trivial fallback `(centered(a),1)` is always admissible, so the best
balanced height never exceeds the signed height; positive lift `(a,1)` is compared
separately. Exhaustive search, 2D Gauss-lattice reduction, and a
continued-fraction/Euclidean basis search agree on **210** unit residues for
`M∈{7,9,11,16,25,27,49,101}` and on 7 sample residues for `M=1000003`.

**Positive exponents `0 ≤ e ≤ E`.** For any cap `H ≥ E`:
```
a^e v^H ≡ u^e v^(H-e) (mod M),        0 ≤ e ≤ H.
```
Each base contributes cleared term `u^e v^(H-e)` and common denominator multiplier
`v^H`; with several bases `D = ∏ v_i^{H_i}`. The denominator itself must be a
unit: `gcd(v_i,M)=1`.

**Negative exponent coefficients `-L ≤ e ≤ U`.** Multiply by the unit
`K = u^L v^U`:
```
a^e u^L v^U ≡ u^(e+L) v^(U-e) (mod M),      -L ≤ e ≤ U.
```
The two exponents on `u` and `v` are nonnegative and have total width `T=L+U`.
For a general range `[e_min,e_max]`, set `L=max(0,-e_min)`, `U=max(0,e_max)`,
`T=L+U`; both `u` and `v` must be units. For original positive bases the
comparable cleared term is `a^(e+L)` with common multiplier `a^L`. Positive
clearing (`e_min=0`) is the special case `L=0,U=E,T=E`.
Verified: **700** positive checks (`0≤e≤6`) and **600** negative checks
(`-3≤e≤2`) across all units of `M=7,9,16,25,27,49`, 0 failures. Actual-lifted
negative-exponent control (`p=17,h=2`, bases `H_b=h^(B^b)` with exponents `-y_b`):
distinct values widths `[9,18,9,3,3]`, identity verified, target bits
`84→54` on that small query (but the extra `u_i` unit/bad-prime checks are
charged).

### 1.2 Height envelopes, correlated domains, repeated bases

For independent exponent ranges `0≤e_i≤H_i` (or total widths `T_i`) define
```
h_i = max(|u_i|, v_i).
```
* Rational independent envelope: `∏ h_i^{T_i}` (cleared term bound).
* Original positive envelope: `∏ a_i^{T_i}`; signed original:
  `∏ |centered(a_i)|^{T_i}`.
* Joint numerator/denominator split: numerator max `∏ |u_i|^{e_i^{max}}`,
  denominator max `∏ v_i^{T_i-e_i^{min}}`, common multiplier `∏ v_i^{T_i}`
  (or `∏ u_i^{L_i} v_i^{U_i}` for signed ranges).
* Exact correlated domain: maximize `∏ |u_i|^{e_i} v_i^{T_i-e_i}` over valid
  digit/exponent vectors. On a digit prefix box, `log|term|` is multi-affine in
  digit coordinates (`x_a y_b` terms), so its **maximum is attained at a box
  vertex**; exact vertex enumeration was used. Independent per-base exponent
  ranges are a relaxation and can overestimate the rational bound.
* Repeated bases (Hankel `U_{ab}=U_{a+b}` or value collisions): merge occurrences
  by value and **add** caps; total cap sum is unchanged, but per-distinct cap
  must include multiplicity. Dropping multiplicity undercounts (p=7 example
  below).

Exact output examples (section [2]/[3]):
* Correlated prefix boxes: rational corner max is strictly below independent
  rectangle in all boxes tested (`p=11:4/4 gap≤5 bits; 13:1/1 gap6; 17:1/1 gap3;
  19:4/4 gap17; 23:9/9 gap9; 29:4/4 gap4; 31:9/9 gap15`). However in `p=19,h=2`
  one box has rational corner max `~2^29` vs positive corner max `~2^14`
  (ratio `21233.66`) — correlation does not eliminate denominator inflation.
* Repeated bases `p=7,h=2`: `U_k=[3,4,4]`, `V_b=[4,4]`; distinct `{3,4}`.
  Value 4 occurs in 5 cells (`U_1` twice, `U_2`, `V_0`, `V_1`); full-box cap
  `33`, actual query cap `6`, naive single-occurrence cap `9` → undercounts
  the full-box cap; representative `(1,2)`. Correct merged height product equals
  the cellwise product.

### 1.3 Complete CRT bit target (including reduction/multiplier factors)

**Scalar prime fields `m=1`.** Let
```
S = Σ_terms |∏_i u_i^{e_i} v_i^{H_i-e_i}|,    Z = Σ_terms ∏_i a_i^{e_i},
N = Σ_terms ∏_i u_i^{e_i} v_i^{H_i-e_i}
```
(exact integers). Then `N ≡ D Z (mod p)`, `D = ∏ v_i^{H_i}`.
The toy uses the complete paper target:
```
H = S.bit_length()          (so S < 2^H),
complete target bits = H + 3  (prime-field remark: retained credit H+3).
```
The older C10 "raw signed" figure is `(2S).bit_length() = ⌈log2(2S+1)⌉`
(typically `H+1`, two bits below `H+3`). The revised reconstruction reconstructs
`N` (not `Z`) from residues computed directly from specialized `(u,v)` modulo
auxiliary primes, then outputs `−N·D^(-1) (mod p)`; congruence `N≡DZ` holds
**mod p, not mod auxiliary r**, so residues must come from `N` evaluations.
Actual verification (target bits / primes / `P>2|N|` / `N_rec==N_exact` /
output count): `(7,2,U=6): 22/6 primes/True/True/1==1`;
`(7,2,U=2): 12/4/True/True/0==0`; `(11,2,U=10): 22/6/True/True/1==1`;
`(13,2,U=12): 38/9/True/True/1==1`. Residue from base evaluations was checked
equal to `N mod r`; root/log phase for `p=11,h=2` at `r=7,w=3` passed 4096
digit-pair checks with 0 failures, Hankel failures 0, constant phase `C=2`;
primes ≤500: original excluded `{3,5}`, newly excluded by `u,v`: 0 on this
instance (general charge remains).

**Extension rings `m≥2`.** `reconstruction.tex` gives
```
H = 1 + 2n + E⌈log2(mq)⌉ + K⌈log2 A_ν⌉,     K=(m-1)E,
D0 = m + ⌈log2 m⌉ + (2m-2)⌈log2 A_ν⌉,      G0 = 2m(H+3),
```
with local LLL multiplier `A_ν^(2m-2)‖U_W‖_1 ≤ W^(1−1/(2m))` and retained
product `P ≥ 2^G0` (the `H+3` prime-field remark replaces `2m(H+3)` when
`m=1`). Rational scalar/vector certified base heights can only change the
base-norm term: replacing `⌈log2(mq)⌉` by `⌈log2(mh)⌉`. The shifted-reduction
term `K⌈log2 A_ν⌉`, `D0`, the LLL smallness factor, and the `2m` multiplier on
`H+3` are unchanged. For common-denominator vector reconstruction of a degree
`<m` base, the lattice has determinant `q^m` and dimension `m+1`, so typical
`h ≈ q^(m/(m+1))` (no `√q`); only fraction `≈1/(m+1)` of the base-term exponent
can be saved. Actual vector reconstruction was implemented and verified for F16
and F25 (section 3).

---

## 2. Exact finite/toy results

### 2.1 Failed denominators and scalar controls

From output section [1]:
* `M=16,a=7`: valid `(5,3)` h=5; non-unit `(-2,2)` h=2 (`gcd=2`) → reject.
* `M=27,a=8`: valid `(5,4)` h=5; non-unit `(-3,3)` h=3 (`gcd=3`) → reject.
  (`M=9,25`: no strictly smaller non-unit candidate in this small scan; actual
  F16 ring scan finds 300/848 smaller non-unit candidates.)
* Loose-cap control `M=1000003,a=653160`, best balanced `(-404,839)`, actual
  `0≤e≤2`: complete target bits **naive positive 42, tight H=2 rational 24,
  loose H=10 rational 101** (loose is `+59` bits worse than naive, `+77` than
  tight). Forced `u=1` at `M=101`: `a=50` balanced `(-1,2)` h=2 vs `(1,99)` h=99
  (`49.5×` worse); `a=99` balanced `(-2,1)` h=2 vs `(1,50)` h=50 (`25×`).
  Small bases `[2,3,5,7,11,13,17,19,23,29,31]` mod `1000003`: 0/11 nontrivial
  `v>1`, 0 bits saved vs signed. Negative-range scalar control `M=101,a=50`,
  `-2≤e≤3`: target bits `35→12` (exact sums `32→9` bits), identity verified.

### 2.2 Actual lifted prime fields (`m=1`)

Prime-field `h=2` full query `i<M=q−1, j<M`, official `d,B` from `cost.tex`.
Targets are complete `H+3` bits with tight actual-domain caps. Columns
`pos/sgn/rat` and envelope (`env pos/rat`), plus rational target under natural
full-digit-box caps (`box-cap`, delta vs positive):

| p | d,B | #vals | target pos/sgn/rat | save pos/rat | env pos/rat | box-cap rat (Δ vs pos) |
| ---: | --- | ---: | --- | ---: | --- | --- |
| 7 | 2,4 | 2 | 24/23/22 | +2/+1 | 35/24 | 49 (+25) |
| 11 | 3,4 | 4 | 42/36/22 | +20/+14 | 62/35 | 54 (+12) |
| 13 | 3,4 | 4 | 53/50/38 | +15/+12 | 60/51 | 44 (−9) |
| 17 | 3,4 | 5 | 106/63/54 | +52/+9 | 114/65 | 54 (−52) |
| 19 | 3,4 | 7 | 123/79/50 | +73/+29 | 146/80 | 86 (−37) |
| 23 | 3,4 | 6 | 97/95/78 | +19/+17 | 120/93 | 106 (+9) |
| 29 | 3,4 | 7 | 154/118/72 | +82/+46 | 186/90 | 85 (−69) |
| 31 | 3,4 | 5 | 157/115/71 | +86/+44 | 181/95 | 115 (−42) |
| 37 | 3,4 | 7 | 184/180/91 | +93/+89 | 199/120 | 142 (−42) |
| 41 | 3,4 | 5 | 231/219/127 | +104/+92 | 249/147 | 175 (−56) |
| 43 | 3,4 | 7 | 249/162/102 | +147/+60 | 274/123 | 116 (−133) |
| 53 | 3,4 | 7 | 280/274/138 | +142/+136 | 303/161 | 168 (−112) |
| 59 | 3,4 | 8 | 287/240/166 | +121/+74 | 330/189 | 180 (−107) |
| 61 | 3,4 | 6 | 287/285/152 | +135/+133 | 328/172 | 172 (−115) |
| 67 | 3,8 | 8 | 892/673/434 | +458/+239 | 949/465 | 870 (−22) |
| 71 | 3,8 | 5 | 933/930/465 | +468/+465 | 994/523 | 654 (−279) |
| 73 | 3,8 | 3 | 514/512/226 | +288/+286 | 526/291 | 380 (−134) |
| 79 | 3,8 | 8 | 616/596/334 | +282/+262 | 683/470 | 623 (+7) |
| 83 | 3,8 | 8 | 644/644/431 | +213/+213 | 703/532 | 1080 (+436) |
| 89 | 3,8 | 6 | 925/791/498 | +427/+293 | 978/544 | 842 (−83) |
| 97 | 3,8 | 6 | 737/699/472 | +265/+227 | 791/583 | 1067 (+330) |
| 101 | 3,8 | 8 | 1006/893/463 | +543/+430 | 1076/554 | 1182 (+176) |

**Key failures.**
* Under natural full-box caps, rational reps **worsen** the complete target in
  7/22 instances (`p=7,11,23,79,83,97,101`; worst `+436` bits at `p=83`).
* h-scan over all `h∈F_p^×` for `p∈{7,11,13,17,19,23,29,31,37,41,43}` (260
  instances, tight caps): `rat>=pos` **6**, `rat>=signed` **19**, envelope
  saves but exact target loses **3**. Selected:
  - `p=7,h=1`: target `(pos,sgn,rat)=(18,18,19)` while envelope `(29,28,21)`
    — envelope saves 8 bits but exact target is 1 bit worse (denominator growth:
    exact max term bits pos/sgn/rat `15/15/13`, but sum `15/15/16` bits,
    `D_int` 13 bits).
  - `p=7,h=3`: target `(25,21,21)` (no saving vs signed); `p=7,h=4`:
    `(21,21,21)`; `p=13,h=1`: `(38,38,38)`; `p=13,h=4`:
    `(51,46,46)`; `p=17,h=1`: `(84,54,54)` (no saving vs signed).
* Tight caps were required for the 22/22 pass at `h=2`; e.g. `p=83` exact
  target `644→431` (`−213` bits) only with actual query caps, but
  `644→1080` (`+436` bits) with natural box caps. This is exactly the stopping
  rule trigger: best admissible reps do not reduce the complete target under the
  natural fixed box cap, and even with tight caps 19/260 actual instances fail
  vs signed / 6 vs positive.
* Favorable scalar family does show the intended constant factor. For
  `p=1000003` actual lifted bases (`d=4,B=32`, box caps), exact complete targets:
  `h=2: 277895→137792` (`+140103` bits, ~50.4%); `h=3: 277689→137819`;
  `h=5: 277924→137827`; `h=7: 277868→137662`; `h=12345: 277935→137852`;
  `h=p−1: 276119→136868`. Mean per-base log2 heights match C10 (`192.83→86.66`
  etc.). This is only a constant-factor option for `m=1`, not a change of the
  CRT exponent.

### 2.3 Actual lifted bases in extension rings F16 and F25 (`m≥2`)

Teichmüller lifts in `R=(Z/qZ)[Y]/(F)` (`F16: F=Y^4−Y−1,q=16`; `F25:
F=Y^2−3,q=25`), `d=3,B=4`, `g` primitive, `h=g^3`; all verified in output.

**Best common-scalar-denominator vector reps (`u(Y)≡a(Y)v mod q`, `gcd(v,q)=1`).**
F25 (6 distinct values): `((1,6): u=(4,−1),v=4,h=4)`, `((13,16): u=(3,−4),v=6,h=6)`,
`((12,9): u=(−3,4),v=6,h=6)`, `((0,12): u=(0,−1),v=2,h=2)`, `((24,0): u=(−1,0),v=1)`,
`((1,0): u=(1,0),v=1)`. F16 (4 distinct values): heights `h=4,2,3,4` with
some `v=1` signed centering and `((0,11,6,5): u=(0,1,2,−1),v=3,h=3)`,
`((4,4,1,5): u=(−4,−4,3,−1),v=3,h=4)`.
Failed denominator scan over all primitive `g`, all `h`, `d=2,3`:
F16 848 base instances, 264 valid nontrivial `v>1`, **300** with a smaller
non-unit candidate; example base `(1,9,8,0)`: valid `u=(1,−7,−8,0),v=1,h=8`
vs non-unit `v=2,u=(2,2,0,0),h=2` (`gcd=2`) → reject. F25 1720 instances,
1544 nontrivial `v>1`, 0 smaller non-unit candidates in this scan.
Homogenized power identity in R (`e=0..6,H=6`): 70 checks, 0 failures.

**Exact ring query sums and full revised multiplier/CRT verification.**
For query `i<Umax, j<M`, caps tight over query; exact integer polynomials
`Z(Y),N(Y)` computed, reduced modulo `F_ν` (`ν=0`), and verified
coefficientwise `N≡D Z mod q` and in `R`.
* F25, `Umax=2`, 48 terms, cap sum 14, count 0: `z` L1 54 bits, `zN` L1 22
  bits; `G0: 228→100` bits (saving 128, 56.1%).
* F25, `Umax=5`, 120 terms, cap sum 28, count 1: `z` L1 107 bits, `zN` 63
  bits; `G0: 440→264` (saving 176, 40.0%).
* F16, `Umax=5`, 75 terms, cap sum 24, count 1: `z` L1 78 bits, `zN` 49 bits;
  `G0: 648→416` (saving 232, 35.8%).
* Revised local multiplier: F25 `U=5`: `ν=0,A_ν=3`, 40 retained primes,
  `W`=292 bits ≥ `G0=264`; `T_W` CRT of roots; `C_W` synthetic division;
  exact LLL on `(W, C_W)` gives `U_W` L1 145 bits, annihilates `(Y−t_r)` at
  every retained prime, nonzero mod `p=5`; smallness
  `(A_ν^2‖U_W‖_1)^4 ≤ W^3` True; `L=(U_W·z_N mod F_ν)`, `L1(L)` 209 bits,
  `8‖L‖≤W` True; residues `a_j' N(t_r)` match `c=[Y^j]L`; signed CRT recovers
  `N`-coefficient exactly; output count `1` (F25 `U=2`: 0; F16 `U=5`: 59
  primes/W 439 bits, `U_W` L1 330 bits, `8‖L‖≤W`, recovered count 1).
* Root evaluation/exclusions (`primes≤500`, `ν=0`): F25 47 primes with roots,
  46 original-usable, 46 rational-usable, 0 primes lost, 1 extra lost
  `(prime,root)` choice; at `(r,t)=(11,5),w=2`, 120 query-term log phase checks
  0 failures, Hankel failures 0, constant `C=9`. F16 61 with roots, 61→59
  rational-usable, 2 primes lost (`[11,29]`), 4 extra lost root choices; at
  `(r,t)=(7,3),w=3`, 75 log phase checks 0 failures, Hankel 0, constant `C=0`.
  Extra prime/root exclusions are real small costs even though they do not
  change leading exponents.

**Realistic n=256 formula (including reduction/multiplier factors).**
`n=256,d=10,B=67108864,E=450359963408138240,⌈log2 R0⌉=139,⌈log2 Aν⌉=396`.
For `m=1,2,3,4,7`:

| m | naive H | reduction term | typical vector log2(mh) | G0 naive | G0 typ | G0 saving | D0 | h0=2mD0 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 115292150632483389953 | 0 | 128 | 115292150632483389956 | 57646075316241695236 | 50.0% | 1 | 2 |
| 2 | 294085056105514271233 | 178342545509622743040 | 172 | 1176340224422057084944 | 1023217836863290083344 | 13.0% | 795 | 3180 |
| 3 | 472877961578545152513 | 356685091019245486080 | 194 | 2837267769471270915096 | 2664329543522545830936 | 6.1% | 1589 | 9534 |
| 4 | 651220507088167895553 | 535027636528868229120 | 207 | 5209764056705343164448 | 5026017191634822762528 | 3.5% | 2382 | 19056 |
| 7 | 1186698503580444262913 | 1070055273057736458240 | 227 | 16613779050126219680824 | 16412017786519373749304 | 1.2% | 4762 | 66668 |

For comparison the optimistic "half the base term for every m" upper bound
gives `H` saving `50.0%, 19.7%, 12.3%, 8.9%, 4.9%`; the common-denominator
lattice determinant limit gives only `50.0%, 13.0%, 6.1%, 3.5%, 1.2%`. In both,
`G0` saving is the same fraction of `H` (for `m≥2`), the reduction term
dominates for `m≥2`, and `D0`/LLL smallness factor are unchanged. The tiny-ring
toy queries pass because their query caps are tiny; they are exact finite
checks, not asymptotic evidence.

---

## 3. Stopping rule and clear rejection

**Exact height criterion.** For an instance, chosen fixed caps `H_i` (or range
widths `T_i`) and admissible `(u_i,v_i)` with `gcd(v_i,M)=1` (and `u_i` units
for negative exponents), let `S_orig`, `S_rat` be the exact sums of absolute
cleared terms, `H_orig = S_orig.bit_length()`, `H_rat = S_rat.bit_length()`
(or the corresponding `H` including `K⌈log2 Aν⌉` in `reconstruction.tex`).
* `m=1`: complete target is `H+3` bits; pass iff `H_rat < H_orig` (equivalently
  `S_rat < 2^(H_orig)`), with the same cap vector and with `v=1` fallback
  checked against the signed original; reject if `H_rat ≥ H_orig` or if savings
  appear only in a loose independent envelope.
* `m≥2`: complete target is `G0=2m(H+3)` bits with
  `H=1+2n+E⌈log2(mh)⌉+(m−1)E⌈log2 Aν⌉` (plus unchanged `D0`, LLL smallness and
  multiplier factor `2m`). Rational reps pass only if `G0_rat < G0_orig`; with
  common-denominator vector bases the typical base-term saving is `1/(m+1)` and
  never the scalar `1/2`; if reduction term `(m−1)E⌈log2 Aν⌉`, multiplier
  `2m(H+3)`, base-count doubling, phase constant, or extra exclusions erase the
  gain, reject the general proposal.

**Observed test of the rule.**
1. Best admissible reps fail under natural fixed box caps in 7/22 actual small
   prime fields (`+7` to `+436` bits) and fail vs positive/signed on 6/19 of 260
   h-scan instances even with tight caps; 3/260 have envelope savings but exact
   target loss (`p=7,h=1,4`; `p=7` h-scan detail).
2. Loose caps/denominators worsen dramatically (`M=1000003,a=653160`:
   `42→101` bits with `H=10` vs actual `2`; forced `u=1` gives `99`/`50`
   height vs `2`; small bases save 0).
3. Extension-ring actual lifted bases fail the asymptotic general test:
   vector common-denominator reconstruction has determinant `q^m` (no `√q`),
   reduction term and multiplier/LLL factors unchanged, n=256 typical `G0`
   saving only `1.2%–13.0%` for `m=2..7`; even the optimistic half-base upper
   bound leaves `80%–95%` of `H` for `m≥2`. Exact small-ring toy reconstruction
   succeeds only on tiny queries and confirms the accounting/overhead.

**Verdict.**
* **Stop the general proposal** that replacing lifted bases by best short
  admissible rational representatives reduces the complete CRT bit target.
  Keep the exact clearing identities, admissibility rules (`gcd(v,M)=1`,
  multiplicity-weighted caps), and the verified toy reconstruction pipeline as
  audit results.
* **Retain only** an optional, instance-checked **prime-field `m=1` constant-factor
  hybrid**: use best balanced reps only when `gcd(v,p)=1`, keep `(centered(a),1)`
  or `(a,1)` fallback whenever `v=1`/no target reduction, use tight
  actual-domain caps (box caps fail in 7/22), charge added bad-prime exclusions,
  one Hankel-preserving constant phase `C`, and denominator inverse mod `p`.
  Even there the gain is at most a constant factor (`≈1/2` of base norm in
  favorable families), **not** an exponent improvement; universal CRT heights
  remain `Θ(E log q)` and the Hexagon `L_q[1/2,2√6]` class is unchanged.
* **No claim** of `O(n^(1/3))`, ECDLP improvement, or index-calculus speedup is
  made. All finite statements are exact toy results; asymptotic statements are
  limited to the stated height/bit accounting.

## Files

- `C11_DENOMINATOR_STRESS_OPTION.md` (this document)
- `c11_denominator_stress_toy.py` (deterministic stdlib script; 1.649 s)
- `c11_denominator_stress_output.txt` (exact saved output)
