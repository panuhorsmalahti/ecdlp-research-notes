# Independent fix audit: correspondence-divisors repair (Idea 9)

**Audited:** `CORRESPONDENCE_DIVISORS_AUDIT.md`, `CORRESPONDENCE_DIVISORS_FIX_NOTE.md`,
updated `CORRESPONDENCE_DIVISORS_OPTION.md`, `correspondence_divisors_toy.py`,
`correspondence_divisors_output.txt`, `RESEARCH_LOG.md` Sec. 268/275 (Sec. 242 for
context). **Only this file was created; no existing file was modified.**

## Verdict

**The fix is adequate.** Every substantive finding of the original adversarial audit
is correctly repaired, the negative/stop verdict is unchanged, and the script/output
and counterexample rank evidence reproduce independently. A few residual wording
slips remain (Sec. 2 below); none affects the containment theorem, the unique
minimum-`h^0` statement, the `Theta(m^2)` barrier, the rank evidence, or the stopping
verdict. No `O(n^(1/3))`, sub-rho, or practical ECDLP claim appears.

## 1. Verified items

### 1.1 Corrected containment criterion and proof
- With `R = D - Gamma_m = (x+m, y+m, -m)`, `x = a-m^2 = R.F2`, `y = b-1 = R.F1`:
  `R^2 = 2(xy-m^2)` and `R.Gamma_l = x + y l^2 + 2 m l` verified algebraically
  from the Gram matrix and `[Gamma_m]=(m(m-1),1-m,m)`.
- Necessity `x,y>=1`, `xy>=m^2` (equivalently `a>=m^2+1`, `b>=2`,
  `(a-m^2)(b-1)>=m^2`): correct via `R` effective => nef => `x,y>=0`, `R^2>=0`.
- Sufficiency for `xy>m^2`: `R^2>0`, `R.(F1+F2)=x+y>0` puts `R` in the positive
  cone (= ample cone on an abelian surface); `h^0(R)=R^2/2=xy-m^2>0` (RR; no
  vanishing needed beyond `h^0(-R)=0`) gives effective `D=Gamma_m+R`. Correct.
- Boundary `xy=m^2`: treated as case-by-case; checked effective examples
  `(x,y)=(m^2,1) => R=Gamma_{-m}`, `(m,m) => R=m Gamma_{-1}`, and
  `(x,y)=(1,m^2) => R=(m+1,m^2+m,-m)` (transpose of `Gamma_{-m}`; rank drops
  confirm `m=2,3`). The strict criterion is not overclaimed as sufficient on the
  boundary.
- Old proof defects (integer-`l`/discriminant, reversed `m+m^2/d`, missing
  `R^2>=0`, rank-4 NS gap) are documented; old claims `a>=2m^2` and the
  `sqrt(a/2)` threshold are explicitly marked false/superseded in option,
  script, output, and fix note. No wrong containment or reversed inequality
  remains.
- Unique minimum `h^0`: `ab=(m^2+x)(y+1) >= 4m^2` by AM-GM with equality iff
  `(x,y)=(m^2,1)`, i.e. uniquely `(a,b)=(2m^2,2)`, `D=Gamma_m union Gamma_{-m}`,
  `h^0=4m^2`, equation `x(Q)=x([m]P)`. Verified.

### 1.2 Re-run, output, timing, determinism
- Direct and captured re-runs under Python 3.13.14: exit code **0**, **466 lines**,
  34,555 bytes. Two fresh runs are byte-identical except the `Internal runtime`
  line; fresh output is byte-identical to `correspondence_divisors_output.txt`
  except that line (seed `20261216` deterministic).
- Observed internal runtime **0.757-0.802 s**, wall **0.849-0.922 s** (recorded
  0.974 s / 1.039 s in note/output is consistent with ~1 s within machine noise).
- Output length/banner/sections match the fix note's 466-line description; all
  previously verified numerical tables and disclaimers are retained.

### 1.3 Independent rank-drop and control verification
A fresh, non-importing implementation (own curve arithmetic, pole basis, GF(p)
rank) reproduced every executed row of the Sec. 5 counterexample table:
- `m=2` (all of E23_31/T101/T211): `(5,5)` 25/24 drop 1, `(5,6)` 30/29 drop 1,
  `(6,3)` 18/16 drop 2, `(7,3)` 21/19 drop 2; control `(5,4)` 20/20 drop 0.
  Residual classes/R^2/`xy-m^2` and notes match exactly.
- `m=3`: T101/T211 `(10,10)` 100/99 drop 1, `(12,4)` 48/45 drop 3, control
  `(10,9)` 90/90 drop 0; T211 `(10,11)` 110/109 drop 1; T101 `(10,11)` skipped
  (`h0=110>106`, `D.Gamma_3=109>106`); E23_31 all `m=3` skipped (`h0>=48>30`);
  E11_13/E17_11 all skipped (`h0>rows`). Skip reasons/lines in output are correct.
- Bezout condition `D.Gamma_m=a+b m^2 < rows` and `h^0<=rows` hold for every
  executed row; `R^2=2(xy-m^2)` assertions match.
- Planted controls independently confirmed: `(2,2)` drops at `+-1` (rank 3) all
  fixtures; `(8,2)` drops at `+-1,+-2` (ranks 10,15); T101/T211 `(18,2)` drops at
  `+-1,+-2,+-3` (ranks 20,26,35). All 5 random-permutation graphs have full rank
  5/5 in every informative class on E23_31/T101/T211; E11_13/E17_11 skip note
  (`n<31`) is printed.
- Low-degree rank-1 property rechecked independently over all `k=1..n-1` and all
  eight classes on all fixtures.

### 1.4 Geometry, NS, degree, Hecke, minor repairs
- NS rank corrected: all fixtures ordinary (`t` odd nonzero) => already CM over
  `Fbar_p`, `End_{Fbar_p}(E)` rank 2, `NS(E x E)` rank **4** over both `Fbar_p`
  and `F_p`; `W` rank **3** (discriminant 2, signature `(1,2)`); Frobenius
  `W`-projection `((2p-t)/2, 1-t/2, t/2)` and half-integrality correct.
- Degree corrected: `x o [m]: E -> P^1` degree **`2m^2`**; induced Lattes map on
  the `x`-line degree `m^2`; `Theta(m^2)` data-size barrier unchanged.
- Hecke asides/table corrected: modular `T_l` not in `E x E` (modular curve
  `C x C`, `Delta^2=2-2g != 0`), cannot be class `(l+1)(F1+F2)` in `W`;
  bidegree `(l+1,l+1)` for prime `l`, `(1,1)` for `l=1`, composites `sigma_1(l)`
  (`sigma_1(10)=18`, `sigma_1(100)=217`); product-type `E x E` class `d(F1+F2)`,
  `h^0=d^2` listed separately with correct values `1,9,16,36,324,47089`;
  matching `m^2` costs `d~m^2`, `h^0~m^4`; fixed isogeny/Frobenius graphs
  `k`-independent.
- Minor repairs verified: 2000 sampled pairs are distinct unordered `k!=l` without
  replacement; `5/5` random-permutation scope restricted to the three fixtures
  `n>=31`; class-coefficient degrees fixed (`a` quadratic, `b,c` linear);
  duplicate `if n==31` branch gone.

### 1.5 Negative/stop verdict and scope
Old false claims are clearly marked false/superseded within the repaired files;
negative/stopping conclusion unchanged; disclaimers consistent; no
`O(n^(1/3))`, sub-rho, or ECDLP claim anywhere.

## 2. Remaining corrections (minor, non-blocking)

1. **Minimum-`a` location slip.** Option lines 106-107 and 421-422, script line 624
   / output line 271, and fix note lines 58-60 say minimum `a` is `m^2+1` at
   `(m^2+1,m^2+2)`. But `x=1, y=m^2` gives `R=(m+1,m^2+m,-m)`, the transpose of
   `Gamma_{-m}`, which is effective, giving `(a,b)=(m^2+1,m^2+1)` — exactly the
   `m=2` `(5,5)` row already in the table. More generally all `(m^2+1,b)` with
   `b>=m^2+1` are effective (boundary at `b=m^2+1`, ample residual above). Reword
   to e.g. "minimum `a=m^2+1` is attained at `(m^2+1,m^2+1)` (boundary, transpose
   of `Gamma_{-m}`) and at `(m^2+1,m^2+2)` (ample)". Also `(2m^2,2)` "minimizes
   `b`" only non-uniquely (`b=2` for every `(a,2)`, `a>=2m^2`); only the
   minimum-`h^0` class is unique.
2. **"Not a minimum class" / "smaller `a+b`" wording.** Option line 461 calls
   `(8,2)` "not a minimum class" and lines 614-616 say the planted controls do not
   prove minimality of `(8,2)`/`(18,2)` and that counterexample classes have
   "smaller `a` (and smaller `a+b`)". However `(8,2)` and `(18,2)` are exactly the
   unique minimum-`h^0` classes `(2m^2,2)` for `m=2,3`; clarify they are not
   coordinatewise / `a+b` minimizers. Also not every listed counterexample has
   smaller `a+b` than the planted class: `(10,11)` has `a+b=21` vs `(18,2)` 20,
   and `(5,5)` ties `(8,2)` at 10; smaller `a` holds for all, and the minimizer
   `(m^2+m,m+1)` is smaller for `m>=2`.
3. **Unsupported boundary parenthetical.** Option Sec. 2.4 lines 415-416 say on
   `xy=m^2` "some classes are effective and some are not (examples below)", but
   only effective examples are given. Either supply a non-effective boundary
   example or soften to "not covered by the strict ample sufficiency; case-by-case".
4. **Log annotation pending.** `RESEARCH_LOG.md` Sec. 242 still carries the old
   unannotated text (`a>=2m^2` / minimal class / Hecke `(l+1)(F1+F2)`), though
   Sec. 268 and Sec. 275 explicitly mark those claims false/superseded and the fix
   note/log Sec. 275 already flag this pending annotation. Add an inline
   "superseded by Sec. 268/275" pointer at Sec. 242 (outside repair scope).
   Trivial metadata nit: script docstring line 6 cites `RESEARCH_LOG Sec. 234`
   (brainstorm) rather than the Idea 9 probe, Sec. 242.

If any of the script print strings are edited, regenerate
`correspondence_divisors_output.txt` (currently deterministic 466 lines).

**Audit file:** `CORRESPONDENCE_DIVISORS_FIX_AUDIT.md`
