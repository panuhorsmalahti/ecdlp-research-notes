# Independent audit — C10-1 ball aggregation and C10-3 anisotropic top-digit isolation

**Date:** 16 December 2026  
**Scope:** `C10_BALL_AGGREGATION_OPTION.md` + `c10_ball_aggregation_toy.py`/`_output.txt`; `C10_ANISOTROPIC_TOPDIGIT_OPTION.md` + `c10_anisotropic_topdigit_toy.py`/`_output.txt`; `RESEARCH_LOG.md` §304, §307.  
**Only file created:** this audit. No existing file was modified.

## 0. Bottom line

- **C10-1 ball aggregation:** The conditional theorem is correct as stated. The scalar-fiber identity, multiplicity bound and tightness, one-solution ball identity, log-phase isolation, moment caveat, small-characteristic failure, and order-phase correction all survive checking. The **verdict stands conditionally** on the paper's exact Section 5–8 evaluator (including correct `J_T` factors/shared lifts) and on the explicit implementation gap for the prefix/geometric table sum and weighted moment. Several minor wording/numeric slips are listed below; none changes the verdict. **No leading-constant, practical-ECDLP, or `O(n^{1/3})` claim is made or justified.**
- **C10-3 anisotropic top-digit:** Coverage/width lemmas, `alpha`/`J` scaling, `111/111` toy pass count, query-ledger arithmetic, and the fact that `L=2` weighted center elimination loses to the tuned baselines **in prefix-extraction ball mode** are verified. Two qualifications are material:
  1. The formal definition writes only the weighted ellipsoid `Q_int <= J_int`, while the toy **also caps `|y| <= Y`**, and the ledger's `2Y+1` top-prefix cost and `(2Y+1)L_0^{p-1}` multiplicity bound rely on that cap. If the cap is intended, the extra coordinate-box constraint and its Section 8 cost are not established. If the full ellipsoid is intended, the top-prefix count is `2*floor(sqrt(J_int/U))+1`, which reduces the claimed upper-radix `RANGE_ALPHA1` saving from **~12% to ~6.8%** (still a saving) and erases the `L<=256` ~1.5% advantage over unweighted tuned; `L=2` remains worse.
  2. The claim that eliminating centers worsens total ball queries assumes **prefix extraction** (`qball = L + qext`). Combined with C10-1's (still unverified) **weighted moment extraction**, `qball` becomes `~L + O(1)`, so `L=2` would instead be a large query-count win over `L~65k/118k` at the cost of the `1.19x` scalar period / `2–3.4x` `K^4` proxy. The option's "evaluate independently / don't double-count" caveat does not cover this change of extraction tradeoff; the "stop center elimination as total-work improvement" wording should be qualified.
  
  The **leading constant `sqrt(12)` is unchanged** and no `O(n^{1/3})`/ECDLP claim is made or supported.

## 1. Reproduction check

Decoded the saved outputs (they are UTF-16LE) and re-ran both scripts in-process capturing stdout, comparing after normalizing only the runtime line:

| script | saved runtime line | re-run runtime line / wall | output match |
|---|---:|---:|---|
| `c10_ball_aggregation_toy.py` | 0.539 s, 1195 assertions | 0.509 s internal (~0.61 s wall) | **identical** apart from runtime line |
| `c10_anisotropic_topdigit_toy.py` | 1.728 s | 1.687 s internal (~1.77 s wall) | **identical** apart from runtime line |

`111/111` scheme-instance PASS and all three pooled toy statistics reproduce exactly. All 111 printed test lines have `correct=samples`, `fail=0`, `flip_detected=samples`, `shrink_ctrl_missing>0`, `nonmem_zero=True`, witness flags true; no `SKIPPED`, `ERROR`, or `center-removed` fallback lines.

---

## 2. C10-1 ball aggregation audit

### 2.1 Verified

- **Net weight normalization / formula (1).** The squared factor `W_{A_h v+e}^2` is right and the extracted-text flattening caveat is real. Independent recomputation on Example 3.3 (`E:y^2=x^3+x+1/F13`, `P=(4,2)`, chain `[0,1,4,9]`) gives `Omega(i)=[10,0,...,0,4]` for `i=0..9`, `Omega(18)=12` (nonzero), and terms `(12,9,5)` at `i=1` summing to `0`. Replacing the square by `W_{2A_h v+e}` gives `Omega(1)=2 != 0` at a non-solution, confirming the claimed extraction error.
- **Column normalization and scalar fiber.** `W_{Tu}=J_T(u) \widetilde W_u` with `A_l(u)=2u_l^2-u_l sum_m u_m` and `C_{beta,Tu}=J_T^{beta^2-1}\widetilde C_{beta,u}` are internally consistent (`J_T(beta u)=J_T(u)^{beta^2}`). The toy's `T=[2]` checks (9 cases of (3), 27 of (4)) reproduce. For columns `[1,5]` on the two base-5 representations of scalar `9`, `J_T=8` and `12` mod 13 are confirmed. **Gap:** the script checks only that `J_T` varies and that old `Omega(9)=4` is the same function; it does not compute the transformed new-net summand. An independent rank-2 check (`\widetilde W_u=W_{Tu}/J_T(u)`) confirms normalization `\widetilde W_{e1}=\widetilde W_{e2}=\widetilde W_{e1+e2}=1`, the 3-term net relation on 195 random triples, and raw rank-2 weights that differ across the scalar fiber (2 vs 1 with basis `e1`; 11 vs 4 with basis `e2`). So the caveat is true, but the option overstates what the delivered toy directly checks.
- **Ball theorem and grouping.** `F(C,J)=sum_t m(t-C,J) Omega(v(t))`; one-solution isolation gives `F=m(i0-C,J)Omega(v(i0))`; `p∤m` (weaker than `p>m`) makes it nonzero; no-solution gives zero. Verified.
- **Multiplicity bound.** Proof of `m(t,J)<=L^{k-1}`, `L=floor(2R/B)+1`, is correct. Tightness verified at `(B,k)=(17,3)` (`m=4=2^2`) and `(17,4)` (`m=8=2^3`). **Minor correction:** the option says small `B=5,9` rows are loose; output also shows `(9,2)` (and `(17,2)`, `(5,2)`) tight. Exact table numbers and all 491 DP cross-checks/brute-force checks reproduce.
- **Concrete toy values.** `p=1009`, `r=517`, chain `[0,1,4,517]`: `Omega(r)=396`, `Omega(2r)=935`, sample non-solutions zero. Single-solution ball `B=5,k=3,J=12,C=500,t0=17`: representations `(2,-2,1)` norm 9 and `(-3,-1,1)` norm 11; `F=2*396=792`; `G=819`; `G/F=517`; prefix high-to-low `[1,-2,2]` in 12 queries. `J=16` gives `m=3`, `F=179`; two-solution control `C=625,k=4,J=16` gives `3*396+935=105`, moment `316` neither `517` nor `1034`. Actual `F81` curve order 91: `Omega(91)=46`, sphere `J=1` gives `46 !=0`, ball `J=29` gives `m=3`, `3*46=0` in characteristic 3. All verified.
- **Moment caveats.** `G/F=i0 mod p` in the prime subfield; exact integer recovery requires interval width `<p`; extension fields give only mod `p`; undefined if `F=0`. Correct.
- **Log-phase isolation.** Width bound `< sqrt(a)(B^{k0}-1) < r/(8 sqrt(a)) < r`, nearest balanced center coverage, and at most one solution integer per ball are correct. Nonmembership `F=0` is sound.
- **Order-phase correction.** The paper's “entire family in `(0,2r)`, only `r` contributes” is indeed false: at `a=17, k0=16 < a`, `A=8aB+1`, `C` is about `2^279` while `r<2^256`, and the width `sqrt(a)(B^{16}-1)` exceeds `r`; even within `k0=k0*` large `A` can put the center near `B r`. Positivity and the least-witness prefix argument (`r` from the true `k0*` ball is the minimum positive solution witness) are sound. **Nuance:** the toy control `C=625, B=5, k=4, a=4` uses `k0=a`, one above the paper's `k0<a` family; it is a valid multi-solution failure/structural control, but the literal refutation of (12) at 256-bit parameters is the analytic `k0=16` example.
- **Small-characteristic control.** The `F81` field/curve/order computation and `3*46=0` result are genuine and correctly show `F=0` no longer certifies nonmembership and moment extraction fails.
- **Cost accounting direction.** `log2(J*+1)=34.087463`, `J*+1=18,253,611,009`, radius-scan vs one ball query, `N_C<=8,913,034`, `N_ord<=142,607,456`, and hidden-factor-only status are arithmetically correct. No ECDLP or `O(n^{1/3})` claim.

### 2.2 Corrections / wording issues

1. **Wrong toy label `J_*+1=13` (option §2.3 and script line 754/printed output).** In that toy `a=4,B=5`, `J_*=16`; the number 13 is `J+1` for the chosen query ball `J=12`. Worst-case original scan with `J_*=16` is 17 sphere queries, not 13; alternatively label it `J+1=13` for the `J=12` ball.
2. **Prefix-slice inheritance of `p∤m` is not automatic (option §3.3).** A parent with `p∤m_parent` can have a slice with `p|m_slice` (e.g. `p=3`, `m_parent=4`, `m_slice=3`). What is true is: since the slice sums add to `F !=0`, at least one slice is nonzero; choosing a nonzero slice gives `p∤m_slice` on the chosen path. Thus prefix extraction remains valid, but “slices inherit ... `p∤m_slice`; nonzero iff the slice contains the solution” is false as stated; either weaken to the existence/path argument or assume `p>m_max`.
3. **Exponent looseness in characteristic bound.** Since `k0<a`, the bound is `m<=L^{k0-1}<=L^{a-2}`. At `n=259` this is `5^{15}=2^{34.83}`, not `5^{16}=2^{37.15}`; at `n=256` it is `4^{14}=2^{28}`, not `4^{15}=2^{30}`. The option's numbers are valid weaker upper bounds, and `p~2^256` still easily satisfies them; the “k<=17” wording behind `5^{16}` is inconsistent with `k0<=16`. Likewise `B=17,k=4,J=256` matches paper `(B,J*)` at `n=16` but uses `k=a=4`, above the query family's `k0<=a-1=3`; it is a valid multiplicity-bound stress row, not a literal query row.
4. **`J_*=o(X_n)` slip (option §4.3).** Literally `J*=2^{Theta(sqrt n)}` is not `o(X_n)` for `X_n=sqrt(n log n)`; it is `log2 J*=O(sqrt n)=o(X_n)` (equivalently `J*=2^{o(X_n)}`), a subexponential-in-`n` prefactor inside `D_*`. Correct this sentence; the leading-constant conclusion is unaffected.
5. **Bottom-line “30–34 bits” / “extraction negligible relative to `N_C`” overstates the prefix case at the upper 256-bit radix.** At `r~2^256`, `N_C<=65,523`; prefix extraction costs up to `4,323,376` queries, i.e. **larger** than `N_C` (not negligible). Original scan worst case `~65,523*(J*+1)~1.196e15` (`2^50.09`); ball+one-prefix-witness `~4.39e6` (`2^22.07`) gives about **28 bits**, not 30–34. Moment extraction gives about 34 bits. The “30–34 bits” range applies to moment extraction or to the larger safe `N_C~8.91e6` bound (`~33.5–34` bits), while the table's “all balls nonzero” worst case is `~12` bits per center. Reword by extraction mode/`N_C`.
6. **Table row arithmetic.** The log/order “Ball+prefix” table entries use `4,593,587` (`k0<=17`) per witness, giving `4.09e13`/`6.55e14`; with the valid `k0<=16` bound `4,323,376` they are `3.85e13`/`6.17e14` (about 0.09 bits less). Harmless conservative choice, but inconsistent with the bullet that highlights `k0<=16`.
7. **Section 8 integration remains conditional/plausible, not proved.** Replacing the point mass by a prefix table and evaluating it (and its first moment) as `O(1)` geometric sums assumes the specific phase dependence of (8.1); denominator nonvanishing, dyadic/CRT precision, and weighted-band implementation are explicitly unverified. The option does flag this, so this is a limitation, not a false claim; do not cite Section 8 integration as verified.
8. **Minor script assertion hygiene.** `c10_ball_aggregation_toy.py:618` uses `check(... == 0 or True)` (vacuous) and line 621 accepts either `[0,9,18]` or `[0,9]`; output actually has `[0,9,18]`, so no numerical issue, but the assertion count includes a vacuous check.

---

## 3. C10-3 anisotropic top-digit audit

### 3.1 Verified

- **Coverage / box tiling / width.** Lemma A (`val` of box `|x_j|<=H, |y|<=Y` equals all integers in `[-S,S]`, `S=(P-1)/2`, `P=B^p(2Y+1)`) and Lemma B (`M^2=J_int(S_p/V+B^{2p}/U)`) are algebraically correct. Centers `C_l=lP+S` with `L=ceil(r/P)` cover `[0,r)` and `2M<r` gives exact image width `<r` and injectivity modulo `r`. Verified.
- **Quadratic in `alpha` and scaling.** The width inequality multiplied by `alpha` gives exactly (Q). The asymptotic balance `alpha_min ~ pB^2/[R^2(1-L^{-2})]`, `alpha Y^2~pH^2/(L^2-1)`, `J/J*~(p/a)(1+1/(L^2-1))` is correct. Independent exact checks reproduce all key ledger entries and minimal integer `alpha`: e.g. upper-radix `L=2`: `p=15,Y=16380`, `alpha=20` fails width, `alpha=21` succeeds, `J=21,740,519,760`, `rho=1.191026`; mid `alpha=81973`, lower `alpha=4650920` with `alpha-1` failing.
- **Toy 111/111 and ledgers.** All 111/111 PASS instances, pooled multiplicity/uniqueness counts (`72/17917`, `0/11346`, `324/114298`, `8/1558`), representative rows, and ledger arithmetic for `PUBLISHED`, `UNWEIGHTED`, `RANGE_TUNED`, and `L<=...` rows reproduce. The counterexample `B=5,p=1,H=2,Y=1,alpha=13,t=3`: box `(-2,1)` has `Q=17`, `(3,0)` has `Q=9<17`, so balanced is not shortest. The carry multiplicity bound `(2Y+1)L_0^{p-1}` is correct **for the capped digit set** discussed below.
- **Query totals (for the ledger's stated formula `qball=L+qext`).** At `r~2^256`: published tight `L=65,523`, `qext=4,053,165`, `qball=4,118,688`; `RANGE_ALPHA1` `p=14,Y=18147,J=15,361,699,145,rho=0.8416,L=118,310,qext=3,506,685,qball=3,624,995` giving **11.987%** fewer queries than published tight; `L=2 WEIGHT` `Y=16380,alpha=21,J/J*=1.1910,L=2,qext=4,456,156,qball=4,456,158`, i.e. **8.2% worse than published tight and 22.9% worse than `RANGE_ALPHA1`**. `L=3..4` are near publication tight and worse than range-tuned. Mid/lower-radix rows match the option's numbers. `K`/`K^4` proxies relative to published (`[1.191,1.355]`, `[2.01,3.37]`) match output.

### 3.2 Material corrections and unproven steps

1. **Top-coordinate cap mismatch (`|y|<=Y`) — affects `qext`, multiplicity bound, toy enumeration, and the “~12%” magnitude.**
   - The formal definition in §2.1 defines `E` only through `Q_int(x,y)<=J_int`; it never writes `|y|<=Y` as part of `E`. But `c10_anisotropic_topdigit_toy.py::enumerate_digits` explicitly enforces `ymax=min(isqrt(rem//anum), Y)`, and the ledger's `qext` uses `2Y+1` top candidates. All toy vector/multiplicity/width numbers and `111/111` tests are therefore for the **capped** digit set `E_cap={Q_int<=J_int, |y|<=Y}`. The option also uses `(2Y+1)` in the multiplicity bound.
   - **If the intended digit set is capped**, the option must state this extra coordinate-box constraint explicitly and justify why it is accepted by the Section 8 evaluator at no extra period/table cost. §3.2 only invokes acceptance of a positive-definite quadratic constraint `J_i(z)<=m_i`; an additional linear box on `y` is not covered there.
   - **If the full weighted ellipsoid is intended**, the top digit ranges to `y_max=floor(sqrt(J_int/U))`, which is much larger than `Y` in the upper-radix rows. Then top-prefix candidates and the multiplicity factor must use `2*y_max+1`, not `2Y+1`. Independent recomputation:

     | upper-radix scheme | `Y` | `y_max=floor sqrt(J/alpha)` | doc `qball` | full-E `qball` | saving vs pub (full E) |
     |---|---:|---:|---:|---:|---:|
     | `RANGE_ALPHA1` | 18,147 | 123,942 | 3,624,995 | **3,836,585** | **6.85%** (not 11.99%) |
     | `L=2 WEIGHT` | 16,380 | 32,175 | 4,456,158 | **4,487,748** | -8.96% (still worse) |
     | `L<=256 WEIGHT` | 128 | 31,727 | 3,807,827 | **3,871,025** | 6.01% (vs unweighted `3,872,807`: only 0.04%, not ~1.5%) |

     At mid/lower radix the full-E `RANGE_ALPHA1` savings become about 9.0%/9.2% (not 14.9%/15.2%); `L=2` remains ~8.5% worse. **Qualitative verdicts survive for this scheme comparison** (`L=2` still worse; `RANGE_ALPHA1` still best of these), but the “~12%” saving and the `L<=256` saving over unweighted tuned are cap-dependent and become ~7% / ~0 under the natural full-ellipsoid reading. The toy `111/111` checks are still valid for coverage/width/witnesses (full-E width is what `width_ok` tests), but they do not enumerate full-E multiplicities or top-prefix extraction costs.
2. **Prefix extraction of `L=2` weighted vs C10-1 moment extraction (scope gap in the “worsens ball totals” verdict).** The ledger `qball=L+qext` assumes prefix extraction over `O(p sqrt(J)+(2Y+1))` candidates. With C10-1's moment extraction, detection is `L` unweighted ball calls plus one weighted moment call per selected nonzero center (or `O(sqrt a)` if multiple centers overlap). Then `L=2` costs `~2+1` evaluator calls vs `65,523+1`/`118,310+1` for published/range baselines, so **center elimination flips to a large query-count win** (though per-query evaluator proxies are worse: `rho=1.191`, `K^4` `2.0–3.4x` vs published and ~`4–6.7x` vs range-tuned, plus unverified weighted moment evaluation). The option's caveat “Idea 1 is separate; don't double-count” does not address this; the statements “aggressive center elimination ... loses on total query count” and “Stop the weighted-ball center-elimination route as a total-work improvement” should be qualified as **prefix-extraction ball mode only**; the combination with Idea 1 must be assessed separately.
3. **Evaluator proxies are not proved; one relative-proxy bullet has inconsistent arithmetic.**
   - `K` proxy bracket `[rho, rho(D'/D)^2]` is a heuristic, not derived from (5.2)/(4.6): if both `e0` (through `H_C`/`sum b_nu^2`) and the explicit `s^2` factor grow with dimension, an extra `(D'/D)^2` is possible; this would make `L=2` look worse, not better (range-tuned/unweighted keep `D=15` so their comparison is unaffected). Exact `V_*`, `N_f`, `K`, `s` growth remain unverified instrumentation items; the option acknowledges this.
   - In §5.2 (“Against the range-tuned baseline ...”), the listed `K` factor `~[1.7,2.3]` and `K^4` factor `~[4,7.7]` are mutually inconsistent (`1.7^4=8.35`, `2.3^4=28.0`). Relative to `RANGE_TUNED` (`rho=0.8416`, `D=15`), the doc's own proxy ratios are `K ~ [1.191/0.8416, 1.355/0.8416]=[1.415,1.610]` and `K^4 ~ [4.01,6.72]`; the qualitative “worse than range-tuned” conclusion is unchanged.
   - §6 “`L<=256` recovers only ~1.5% over unweighted tuned **by spending centers for J**, not by weight anisotropy” is misdescribed: under the capped ledger `L<=256` uses *fewer* centers (`255` vs `65,522`) via a small weighted top digit, with tiny `J` increase and `257` top candidates; it is not an instance of spending centers for `J`. `RANGE_ALPHA1` is the scheme that spends centers to lower `J`.
4. **Arbitrary centers are an unverified Section 8 assumption.** `RANGE_ALPHA1` and weighted schemes use shifted tiling centers `C_l=lP+S`, not the paper's multiples `A B^k`; the option asserts “evaluator-compatible because the center enters only as an additive index” without a Section 8 derivation. This is essential for the range-tuned query saving and should be listed with the other evaluator caveats.
5. **Vacuous toy nonmembership check.** In `test_scheme`, `sentinel=-1` and the test loops `if (C+v)%r == -1`; `(C+v)%r` is always `0..r-1`, so `nonmembership_ball_sum==0`/`sphere_sum==0` is tautological. Also `nonmembership_prefix_fail_queries` is only a printed formula, not an executed failing search. Structural nonmembership follows from `Omega(i)≡0` when `Q∉<P>`, not from this toy check. The code's `pass` predicate also omits `shrink_control_ok`, `nonmembership_zero`, and flip-control detection (though parsing all 111 printed lines shows those values do pass).
6. **Minor wording.** The bottom line writes `alpha=w^2`; the formal family and ledger use arbitrary integer `alpha` (21, 17, 16, etc., not squares). The quadratic-form formalization supports general integer/rational `alpha`, so only the `w^2` wording is inaccurate (no integer `w`). Also published `L` in the representative table prints the tile count `ceil(r/P)` while `qball/qsphere` use `L_paper=L_tile+1` (off by one in display; e.g. `B=17,a=4`: printed `L=290`, `qball=357=291+66`). This is cosmetic.

---

## 4. `RESEARCH_LOG.md` §304/§307

Both entries faithfully mirror the option files/outputs and correctly state the conditional/hidden-factor status and the absence of any leading-constant or ECDLP claim. They inherit the qualifications above:

- §304 reproduces the toy numbers and the `~12 bits/center` worst-case prefix vs `~34 bits` moment distinction; it does not carry the erroneous `J_*+1=13` label or the prefix-slice `p∤m_slice` wording issue, but “Idea 1 conditional on Section 8” and the order-phase toy control nuance remain.
- §307 repeats `111/111` and the `~12%` `RANGE_ALPHA1` saving without noting the `|y|<=Y` cap / full-ellipsoid distinction, the arbitrary-center Section 8 assumption, the vacuous sentinel control, or the fact that combining weighted center elimination with C10-1 moment extraction reverses the center-elimination query conclusion. Those should be added if the log is updated later (this audit does not modify it).

## 5. Verdict table

| Claim | Verdict |
|---|---|
| C10-1 scalar-fiber identity (old weight depends only on integer; raw new-net weight not constant; `J_T` compensates) | **Verified conditional** on fixed admissible columns + exact evaluator/lifts/quotient exponents |
| Multiplicity bound `m<=L^{k-1}`, tight at `(17,3),(17,4)` | **Verified**; small-B “loose” wording slightly overbroad; exponent bounds `5^16/4^15` are loose (valid) |
| Ball identity `F=m Omega(i0)` under one solution and `p∤m`; fails with multiple solution integers | **Verified**; controls reproduce |
| Log-phase one-solution isolation and nonmembership | **Verified** |
| Order-phase paper “only r” claim false; least-witness prefix still recovers `r` | **Verified**; toy `k=4=a` control is illustrative, 256-bit `k0=16<a` is literal |
| Prefix extraction validity/cost under only `p∤m_parent` | **Proof wording corrected**; path argument gives validity, cost bound correct; slice inheritance false |
| Moment `G/F=i0 mod p`, width `<p`, extension fields mod `p` | **Verified** |
| Section 8 ball/moment integration | **Conditional/unproved** (prefix/geometric and weighted evaluator implementation gap acknowledged) |
| Anisotropic coverage/width Theorem 1 | **Verified** (under standard support/evaluator conditions) |
| `alpha`/`J` scaling and ledger arithmetic | **Verified**; minimal integer `alpha` checks reproduce |
| `111/111` toy pass | **Reproduced**, but for capped `|y|<=Y` digit sets and support/count model; nonmembership sentinel test vacuous |
| `L=2` weighted center elimination worsens ball totals | **Stands for capped ledger with prefix extraction** (`+8.2%` vs published, `+22.9%` vs range); under full ellipsoid still worse; **reverses in query count if combined with C10-1 moment extraction** |
| `RANGE_ALPHA1` gives ~12% fewer ball queries than published tight | **Arithmetic verified under capped ledger**; ~6.8% under full ellipsoid; relies on unproven arbitrary-center evaluator compatibility |
| Leading constant `sqrt(12)` / hidden-factor-only / no `O(n^{1/3})` or ECDLP claim | **Verified as stated** |
