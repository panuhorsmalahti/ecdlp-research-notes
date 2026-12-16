# Fix note: `CORRESPONDENCE_DIVISORS_OPTION.md`, `correspondence_divisors_toy.py`, `correspondence_divisors_output.txt`

**Trigger:** independent audit `CORRESPONDENCE_DIVISORS_AUDIT.md` (RESEARCH_LOG
Sec. 268). **Scope:** only the three existing files listed above were modified,
and this new fix note was created. `RESEARCH_LOG.md` and the audit file were
not modified (Sec. 242 of the log still needs its separate annotation).

**Bottom line:** the main **negative/stop verdict for Idea 9 stands unchanged**.
The substantive false containment theorem and all secondary math/wording errors
found by the audit were repaired. No `O(n^(1/3))`, sub-rho, or practical ECDLP
claim is made anywhere.

---

## 1. Corrections made

### 1.1 False containment theorem replaced by the audit-corrected criterion

For effective product-type `D ~ aF1+bF2` containing `Gamma_m` (`m>=1`), write
`R = D - Gamma_m` and
```
x = a - m^2 = R.F2,    y = b - 1 = R.F1.
```
Then
```
R = (x+m, y+m, -m),    R^2 = 2(xy - m^2),    R.Gamma_l = x + y l^2 + 2 m l.
```
**Corrected theorem.** Necessarily
```
x >= 1,   y >= 1,   xy >= m^2,
```
equivalently
```
a >= m^2 + 1,   b >= 2,   (a - m^2)(b - 1) >= m^2.
```
Reason: `R` is effective, hence nef, so `x = R.F2 >= 0`, `y = R.F1 >= 0`,
and `R^2 = 2(xy - m^2) >= 0`; together these force `x,y >= 1`, `xy >= m^2`.
Conversely, if `xy > m^2`, then `R^2 > 0` and `R.(F1+F2) = x+y > 0`, so `R`
lies in the positive cone and is ample; Riemann-Roch/vanishing gives
`h^0(R) = R^2/2 = xy - m^2 > 0`, so `D = Gamma_m + R` is effective. On the
boundary `xy = m^2` some classes are effective (`(x,y)=(m^2,1)` gives
`R=Gamma_{-m}`; `(m,m)` gives `R=m Gamma_{-1}`; rank tests confirm
`(x,y)=(1,m^2)` at `m=2,3`) and the boundary is case-by-case.

**Proof errors fixed in the text:** (i) `R.Gamma_l >= 0` for integer `l` does
not imply the real discriminant is `<= 0` (`2l^2+2l >= 0` on `Z` has
discriminant `4>0`); (ii) `m+m^2/d >= m+m^2` was backwards for `d>=2`;
(iii) the old proof omitted `R^2 >= 0`; (iv) testing only `Gamma_l in W` misses
the rank-4 full NS lattice (ordinary `E` is already CM over `Fbar_p`).

**What survives (kept):**
- Minimum `h^0` is `ab = 4m^2`; by
  `ab = (m^2+x)(1+y) = m^2 + (m^2 y + x) + xy >= m^2 + 2 sqrt(m^2 xy) + xy >= 4m^2`,
  equality holds iff `x=m^2, y=1`, i.e. uniquely at `(a,b)=(2m^2,2)`,
  `D=Gamma_m union Gamma_{-m}`, equation `x(Q)=x([m]P)`.
- The `Theta(m^2)` barrier remains: `a >= m^2+1`, `h^0=ab >= 4m^2`; fixed
  low-degree `a=O(1)` only allows `m <= sqrt(a-1)=O(1)`.
- `(2m^2,2)` is **not** the unique minimum class coordinatewise: minimum `a`
  is `m^2+1` at `(m^2+1,m^2+2)`; minimum `a+b` is `(m+1)^2` at
  `(m^2+m,m+1)`; `(2m^2,2)` minimizes `b` and `h^0`.
- Old claims `a >= 2m^2`, `m > sqrt(a/2)` fails, and unique minimum class are
  explicitly marked false.

**Counterexamples and exact rank-drop evidence** (rows are `P!=O` on
`Gamma_k` at `k=m`; when `rank<h^0` and `D.Gamma_m=a+b m^2 < n-1` rows,
Bezout forces the kernel curve to contain `Gamma_m`; drop = `h^0 - rank =
h^0(O(D-Gamma_m))`):

| `m` | `(a,b)` | `(x,y)` | `h^0` | `rank` | drop | residual `R=(x+m,y+m,-m)` | `R^2` | fixtures / note |
|---:|---|---|---:|---:|---:|---|---:|---|
| 2 | `(5,5)` | `(1,4)` | 25 | 24 | 1 | `(3,6,-2)` | 0 | E23_31/T101/T211, boundary |
| 2 | `(5,6)` | `(1,5)` | 30 | 29 | 1 | `(3,7,-2)` | 2 | all three, ample `xy>m^2` |
| 2 | `(6,3)` | `(2,2)` | 18 | 16 | 2 | `(4,4,-2)=2Gamma_{-1}` | 0 | all three, boundary |
| 2 | `(7,3)` | `(3,2)` | 21 | 19 | 2 | `(5,4,-2)` | 4 | all three, ample |
| 2 | `(5,4)` | `(1,3)` | 20 | 20 | 0 | `(3,5,-2)` | -2 | negative control `xy=3<4` |
| 3 | `(10,10)` | `(1,9)` | 100 | 99 | 1 | `(4,12,-3)` | 0 | T101/T211, boundary |
| 3 | `(10,11)` | `(1,10)` | 110 | 109 | 1 | `(4,13,-3)` | 2 | T211, ample; skipped T101 (`h0>106`, `D.Gamma_3>106`) |
| 3 | `(12,4)` | `(3,3)` | 48 | 45 | 3 | `(6,6,-3)=3Gamma_{-1}` | 0 | T101/T211, boundary |
| 3 | `(10,9)` | `(1,8)` | 90 | 90 | 0 | `(4,11,-3)` | -2 | negative control `xy=8<9` |

E23_31 skips all `m=3` classes (`h^0>=48>30` rows); E23_31 `(18,2)` remains
skipped (`h^0=36>30`). Planted `(8,2)` and `(18,2)` controls remain valid
containment diagnostics for `Gamma_{+-2}`, `Gamma_{+-3}` but do not prove
minimality.

### 1.2 NS rank correction

All five fixtures are ordinary, hence already CM over `Fbar_p`:
`End_{Fbar_p}(E)` has rank 2 and `NS(E x E)_{Fbar_p}` has rank **4**, not 3.
`NS(E x E)_{F_p}` also has rank 4 (Tate), and `W = Z F1 + Z F2 + Z Delta` is
an explicit **rank-3 sublattice** (discriminant 2, signature `(1,2)`). The
Frobenius graph `Gamma_pi` W-projection `((2p-t)/2, 1-t/2, t/2)` and its
`k`-independence are unchanged; the extra rank-1 complement of `W` is fixed by
`E`/`p`, not the secret `k`.

### 1.3 Degree of `x([m]P)`

As a map `E -> P^1`, `x o [m]` has degree **`2m^2`** (`deg([m]) * deg(x) =
m^2 * 2`). The induced Lattes map on the `x`-line `P^1 -> P^1` has degree
`m^2`. Division-polynomial/Lattes data still has `Theta(m^2)` coefficients;
the `Theta(m^2)`/`Theta(n^2)` data-size barrier is unchanged.

### 1.4 Hecke asides corrected

- The standard modular Hecke correspondence `T_l` is **not** a divisor in
  `E x E`; it lives on a modular curve (or universal elliptic curve), and on a
  modular curve `C x C` of genus `g>1`, `Delta^2 = 2-2g != 0`.
- It cannot be assigned class `(l+1)(F1+F2)` in `W` of `E x E`.
- Bidegree is `(l+1,l+1)` for **prime** `l`; `l=1` is the identity with
  bidegree `(1,1)`; composite `l` have degree
  `sigma_1(l) = sum_{d|l} d` (`sigma_1(10)=18`, `sigma_1(100)=217`), not
  `l+1`.
- The toy/output table now separately lists the product-type `E x E` class
  `d(F1+F2)` (`d=sigma_1(l)`, `h^0=d^2`) as a `k`-blind comparison object.
- Fixed isogeny/Frobenius graphs in `End(E)` remain `k`-independent; the
  `k`-blind conclusion is unchanged.

### 1.5 Minor control/skip and wording repairs

- The multi-class rank-control section explicitly prints that E11_13
  (`n=13<31`, rows 12) and E17_11 (`n=11<31`, rows 10) are skipped; the `5/5`
  random-permutation claim now applies only to E23_31/T101/T211.
- The 2000 sampled pair checks on T101/T211 now draw distinct unordered
  `k!=l` pairs without replacement (exactly 2000 checked; 0 violations).
- E23_31 (`18,2`), all E23_31 `m=3` counterexample classes, and T101
  `(10,11)` skip notes are explicit in the output/report.
- Class-coefficient wording fixed (`a=m(m-1)` quadratic; `b=1-m`, `c=m`
  linear); duplicate `if n==31` branch in the script removed.

---

## 2. Output diffs and runtime

`correspondence_divisors_output.txt` was regenerated by
`python correspondence_divisors_toy.py` (Python 3.13.14, Windows), exit code
0. New output is **466 lines** (old: 369 lines). Recorded run: **internal
runtime 0.974 s**, wall **1.039 s**. A second run was byte-identical except
the `Internal runtime` line (deterministic seed `20261216`).

Section diffs:
- **Sec. 0:** fixture verification now states ordinary => already CM over
  `Fbar_p`, `NS(E x E)` rank 4 over both `Fbar_p` and `F_p`, `W` rank 3.
- **Sec. 1:** added class-coefficient degree wording (`a` quadratic, `b,c`
  linear); corrected `x o [m]: E->P^1` degree `2m^2` and Lattes x-line degree
  `m^2`; Frobenius section now rank-4 NS over both fields with rank-3 `W`.
- **Sec. 2:** sampled-pair lines now say 2000 distinct unordered `k!=l` pairs
  drawn without replacement; all numerical intersection/zeta values unchanged.
- **Sec. 3–4:** low-degree linear-system, fiber, fixed-curve intersection and
  rank-1 tables unchanged.
- **Sec. 5:** old false containment theorem/proof lines replaced by corrected
  criterion, bounds, counterexamples, minimum-`h^0` statement and proof-error
  notes; new exact counterexample rank table added (with assertions on all
  drops); explicit E11_13/E17_11 skip lines; planted-control interpretation
  no longer claims minimality of `(8,2)`/`(18,2)`.
- **Sec. 6:** Hecke wording/table corrected (not in `E x E`; prime `l+1`,
  `l=1` identity, composites `sigma_1(l)`; product-type class separate).
- **Sec. 7:** containment cost item updated to the corrected criterion and
  minimum `h^0`; degree/NS/Hecke wording updated; stopping rule and "no
  `O(n^(1/3))`/ECDLP claim" unchanged.
- **Runtime line:** changed to `0.974 s` (old 0.630 s); added counterexample
  rank tests account for the increase.

`CORRESPONDENCE_DIVISORS_OPTION.md` was updated to match: header/status/runtime,
verdict items 1, 6, 7; Secs. 1.1, 1.2, 1.4, 2.4, 2.5, 3.3, 3.4, 4, 5.

---

## 3. Verification and verdict

- Script exit code 0; deterministic output identical across two runs except
  runtime line; assertions for all expected counterexample rank drops passed.
- All valid prior results retained: graph class/intersection `PASS=True`;
  `Gamma_m.Gamma_l=(m-l)^2`; low-degree evaluation ranks all `[1]` and all
  `n` targets fit for `ab>=2`; `(1,1)` only `k=0`; fiber tables; rational
  intersection counts (`78/55/465`, sampled T101/T211 with 0 violations);
  zeta/`F_{p^2}` counts (`143,275,527`); planted/random controls.
- Main negative/stop verdict unchanged: low-degree data through `(G,Q)` gives
  only generic linear conditions or `<=b` target points (scalar conversion is
  ECDLP); only `Theta(m^2)` graph/class data or `Theta(n)` orbit enumeration
  carries `k`. **No `O(n^(1/3))`, sub-rho, or ECDLP claim is made.**

**Files touched:**
- `CORRESPONDENCE_DIVISORS_OPTION.md` (modified)
- `correspondence_divisors_toy.py` (modified)
- `correspondence_divisors_output.txt` (regenerated)
- `CORRESPONDENCE_DIVISORS_FIX_NOTE.md` (new)
