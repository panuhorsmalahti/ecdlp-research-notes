# C10_BINARY_DEGREE_OPTION — Independent Audit

**Date:** 16 Dec 2026  
**Audited files:** `C10_BINARY_DEGREE_OPTION.md`, `c10_binary_degree_toy.py`, `c10_binary_degree_output.txt` (RESEARCH_LOG Sec. 326), against `BINARY_DLOG_PAPER_IDEAS.md` and official preprint v1.3 sources in  
`temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\`.  
**No existing file was modified. This audit is the only file created.**

---

## 0. Verdict

The core mathematical and numerical claim is **verified**: `d = 2n` is not forced by the incidence/norm-valuation/primitive-lift argument, and the preprint itself explicitly permits even `6 <= d <= 2n` with `n | e d` in `shortparams.tex:229-240` and `shortgraph.tex:329-338` (with `e = log_2 s`). All five target tables, all target `valid_d` counts, all 59-value even-`n` results, all 23 odd-prime results, exact `L` checks, and negative controls E1-E3/E5-E7 reproduce exactly. No `O(n^(1/3))`, sub-rho, practical ECDLP, or new-exponent claim is made.

The audit found **one material cost-comparison error, one terminology error in a negative control, one scope overstatement, and several minor precision/typo issues**:

1. **Material cost error (SG multiplier):** `O((s/r)^4)` is only a loose upper bound from the statement of `prop:sg`. The proof's explicit bound `ceil(s/r)^2 * ceil(d/(r-1)) * (1 + J_2)` (`shortgraph.tex:173-179, 286-289, 308-312`, with `J_2 = ceil(d(e_0+1)/B)`, `B=(r-1)(s+1)`, `e_0=s-2(d+r)-3`) is 12-28x smaller for the five target SG candidates. In particular the n=768 statement that **"SG interpolation stage is slightly worse"** than SP1 reverses under the paper's own explicit bound: SG is about **7.9x cheaper** in `q^3 * systems`, not 1.58x worse. The table's `(s/r)^4` column is a valid conservative bound, not an exact count.
2. **E4 is not a Hasse failure:** for `n=10,e=4,d=10,q=256`, `m=280, trace=-23`; the actual Hasse bound `|trace| <= 2*sqrt(q) = 32` **passes**. What fails is the paper's stricter sufficient condition `(q+1-m)^2 < q` (trace^2=529 > 256), plus `s < 4d`, `s < 32d`, and `q > 2ds`. The script key `hasse_trace_sq_lt_q` is a misnomer.
3. **Scope overstatement on adaptive/projector:** the paper's `thm:adaptive` (`adaptive.tex:26`) explicitly retains original parameters `eq:params` (`d=2n`), and `projector.tex` Cor. 21.1 builds on it. Claiming the smaller-`d` variant "keeps" `n^{9.6617636348...+o(1)}` time and `O~(n^{8.486})` space is plausible asymptotically but is **not established** by the note/script or by the existing theorems. The basic `n^{14+o(1)}` time / `O~(n^9)` space bound does transfer (all bounds monotone once `q=O(n^2)` and `d log q=O(n log n)`). Folding/online also retain `d=2n` (see below), and `dual.tex:63` uses `d=2n >= 8` (specifically excludes order 6 at `3R_*=Z`).
4. **Minor errors/typos:** `cost.tex` `eq:time` substitution has no `q^6 n` term (terms are `q^7`, `q^6 n^2`, `q^5 n^2`, `q^5 n^3`, `q^4 n`); "Waterbury" -> "Waterhouse"; n=96 row/col ratios are approximate (`rows` ratio ~4122, not exactly 4096); `valid_d = n-2` includes parameter-feasible but exponential-`q` candidates (e.g. `n=768,d=766,e=384,q=2^768`) that are not in the polynomial-time search; the paper's search stops at `e <= e_0`; small-integer factoring of `d`/`m` (not just `n`) is also used; `12->8` for n=48 omits SG's `6`.

---

## 1. Reproduction and exact enumeration

Rerun command: `python c10_binary_degree_toy.py` (Python 3.13.14, Windows).

- **Exit code 0; output byte-identical to `c10_binary_degree_output.txt` except the runtime line.** Recorded runtime was `0.112 s`; independent rerun gave internal `0.134 s` (wall `0.258 s`). Only the runtime line varies.
- Independent exact-arithmetic recomputation reproduced:
  - Paper-main baseline `e_0 = ceil(log2(64n))`: n=48,96,192,384,768 -> `12,13,14,15,16`, `d=2n`, `q=2^{24,26,28,30,32}`.
  - Best candidates (all `k=e d/n = 1`):

    | n | M best `(d,e,s,q)` | SP1 best | SG best | `q_base/q_SG` |
    |---:|---|---|---|---:|
    | 48 | `(6,8,256,2^16)` | `(6,8,256,2^16)` | `(8,6,64,2^12)` | 4096 |
    | 96 | `(8,12,4096,2^24)` | `(12,8,256,2^16)` | `(16,6,64,2^12)` | 16384 |
    | 192 | `(16,12,4096,2^24)` | `(24,8,256,2^16)` | `(24,8,256,2^16)` | 4096 |
    | 384 | `(32,12,4096,2^24)` | `(32,12,4096,2^24)` | `(48,8,256,2^16)` | 16384 |
    | 768 | `(64,12,4096,2^24)` | `(64,12,4096,2^24)` | `(96,8,256,2^16)` | 65536 |

  - `valid_d = n-2 = 46,94,190,382,766` for every target/regime. Caveat: this counts parameter-feasible pairs at each `d`'s own minimal feasible `e`; for large `d` coprime to `n`, that `e` can be `O(n)` (e.g. `n=768,d=766 -> e=384, q=2^768`). These are not cost-relevant/polynomial-time candidates; the paper's upward scan stops by `e_0 <= 16`. The claim about the count is numerically true as defined.
  - Even `n=4..120` (59 values): M improved `58/59` (only n=4 ties e=8; `d=6<8` still), SP1 `59/59`, SG `59/59`; `d<2n` all `59/59`; max log2(q_base/q) = `8,12,14` at the listed n; SG minimal-e distribution `e=5:3 [6,10,30], e=6:19, e=7:11, e=8:22, e=9:4`. All exact.
  - Odd primes 5..97 (23 primes): M forces `d=2n` 23/23; SG 22/23, sole exception n=5 `(e=5,d=6,q=2^10)`; n=101 `(base e=13,d=202; M e=13,d=202; SG e=9,d=202)`. Exact.
  - Exact `L` via independent trial division through `2q`:
    - n=48: `L=1` for M/SP1/SG (all prime factors of `2^48-1` <=673 removed).
    - n=96 SG (`q=4096`): `L=1458419568449 = 65537 * 22253377`, 41 bits; `L | s^d-1`, `gcd((s^d-1)/L,L)=1`, `q^{d/2}=1 mod L`, `k=1`, `M|N`, all units `q,q-1,q+1,2d,m,T,T_0,d` coprime to L; quotient identity `((s^d-1)/L) mod L = (S_0 k) mod L = 1458419568063` (matches output).
    - n=96 SP1 (`q=65536`): `L=22253377`, 25 bits; checks pass.
    - n=192 SG/SP1 (`q=65536`): `L` 112 bits; checks pass. n=384 SG: 294 bits. n=768 SG: 678 bits; checks pass. No prime `<= 2q` divides `L`.
  - L-relaxation scan (B) and all negative controls E1-E7 numerically verified; see Sec. 3.

---

## 2. TeX verification of the generalized degree

### 2.1 Explicit permission and parity/curve conditions

- `shortparams.tex:229-240`: "For `s=2^j` take any even `6 <= d <= 2n` with `n | j d` ... scan `j` upwards, trying the smallest such even degree before testing the size condition. The choice `2n` guarantees termination. Now `s^d=(2^n)^{jd/n}`, so `(s^d-1)/L ≡ S_0(jd/n) mod L` is a unit since `1 <= jd/n <= 2j < 2q`. Also `F⊂J` and `q^{d/2}=s^d≡1 mod L`."
- `shortgraph.tex:329-338`: same scan using the least even `d>=6` with `n|jd`, applying `eq:sg-search` with `g=s-2d`; same `s^d`, valuation-unit, `F⊂J`, `q^{d/2}` claims.
- No hidden `d=2n` in the base circle/parameter/solution/cost path was found beyond:
  - `parameters.tex:45` proof of `lem:extra` writes `s^d=(2^n)^{log_2 q}`, which is the `d=2n` specialization; generalized proof uses `(2^n)^{ed/n}`. The lift `uhat=s-(s^d-1)/(ds^{d-1})` still works with `d` a unit and `(s^d-1)/L` a unit: since `s^d=1+a`, `a^2=0 mod L^2`, `uhat=s-sa/d`, `q-uhat^2=2qa/d=L*unit`, `uhat^d=1`, `q-uhat^{-2}` unit. The quoted explicit identity in the note (`q-z_*=2qa/d`, giving `Psi^T W Psi = 4m(q-1)/d (s^d-1)`) is correct.
  - `cost.tex:40` needs `n | d log_2 q = 2ed` for the input polynomial to split over `J`; `n|ed` suffices. `cost.tex:55` needs `q=O(n^2)` and `d log_2 q=O(n log n)`; holds for all selected candidates (`e<=e_0=O(log n)`, `d<=2n`).
  - `fast.tex:41-44` uses `d` even so `R_* notin 2G`; holds for all candidates.
- Even `d` is genuinely required by the base proof:
  - `parameters.tex:201-203`: `T∩H={O,Z}` uses `d` even; odd `d` gives `phi(T)=T_1 != T_0` (E3).
  - `shortparams.tex:252-255`, `shortgraph.tex:353`: absolute-table recovery uses `(d/2)Q` and `q^{d/2}≡1 mod L`.
  - `cost.tex:22` and quotient polynomial formula use `Z_2 in H`.
- `2Q!=O` (`d>2`, in fact `d>=6`) is needed at `parameters.tex:89-99` (`alpha` degree `d`); `2R_*!=O` (`d>=3`) at `circles.tex:50`, `secants.tex:30-33`, `parameters.tex:179`. `d>4` (`ord R_* >= d > 4`) at `circles.tex:170-174, 220`. With even `d`, minimum is `d=6`, matching the generalized passages.
- Curve/twist:
  - Main/SP1 `m=4d(floor(q/(4d))+1)` (`parameters.tex:59-73`): `d|m`, `4|m`, `q<m<=q+4d`, `|trace|<4d`, `s>4d` gives `trace^2<q`, `trace` odd; Waterhouse/Voloch gives cyclic `E(k)` order `m` and `Q` order `d`. Works for any even `d>=6` with main/SP1 margin (`s>=32d` or `s>=8d+8`).
  - SG `m=2d(floor(q/(2d))+1)` (`shortgraph.tex:316-325`): for even `d`, `4|m`, `d|m`, `q<m<=q+2d`, `s>2d` gives `|trace|<2d<s` and `trace^2<q`; `q>7d` gives `m-d>q-d>6d`; twist order `2 mod 4`.
- Interpolation:
  - `thm:two` (`interpolation.tex:15-26, 40-50`): `d>=2, s>=32d`, `deg W,G<=2ds`, root-multiplicity bound `[ord_xi W]_s <= 4d+4`. No `d|n` or `2n|d`.
  - `prop:shortparams` (`shortparams.tex:9-19`): `s >= (4+4/h)d+8`; for h=1, `s>=8d+8`, two systems (`O(q^3)`).
  - `prop:sg` (`shortgraph.tex:9-21, 316-338`): `g=s-2d>0, g^2>=5rs`; system count `O((s/r)^4)` (loose; see Sec. 4). Script's checks `g e>=s`, `g^2>=10s`, `r=floor(g^2/(5s))>=2`, `g>=5r`, `2(d+r)<s-1`, `s<=10e^2 r`, `g>=10`, `q>7d` follow the paper's `eq:sg-search`/proof conditions and are satisfied by all candidates.
  - Folding keeps `d=2n` (`shortparams.tex:270-272`, `shortgraph.tex:363-366`); `sec:online` common-table preparation keeps original `eq:params` (`online.tex:294-296`); adaptive keeps `eq:params` (`adaptive.tex:26`); `dual.tex:63` uses `d=2n>=8` for order exclusion (potential `d=6` exception: if `ord R_*=6`, `3R_*=Z` and the `h^2=B_1` exclusion in `dual.tex:60-63` needs rechecking). These are outside the base deterministic cost path but limit the claim that "only constants change" in the advanced variants.
- Norm-back/digit reconstruction (`solution.tex:63-103`): needs `M|N` (`n|2ed`), `L|M|N`, exact integer `N/L`, and `thm:two` with `beta=alpha^{-1}` degree `d`; all hold under `n|ed`, `d>=6`. Small-prime lifting and absolute tables (`shortparams.tex:243-264`) need `d` even and `q^{d/2}≡1 mod L`; both hold.
- Units: prime factors of `L` exceed `2q`; `q,q±1,2d,m,T,T_0` lie in `(0,2q)` and `2d<2q`, so all are units mod `L` and mod `L^2`. `d` is also a unit.
- Matrix dimensions (`circles.tex:139-142`): columns `<= q^2+1+|T_1|`; rows `<= |Gamma|+(|T_0|-1)(q+1)^2+|T_1|`; row weight `<=q+5`; with `|T_1|=2(q+1)-m=Theta(q)`, `|T_0|=|T_1|/2`, `m=Theta(q)`, `|Gamma|=m|T_1|=Theta(q^2)`, these are `Theta(q^2)` and `Theta(q^3)`. No `d=2n`-specific constant.

### 2.2 Factorization / `L` dependence

- The uniform candidate search uses only `n,e,d,gcd` and threshold inequalities; it never constructs or factors `L`. Trial division through `2q` computes `S_0,L` deterministically, and `L` stays unfactored (`parameters.tex:23-27`). The proof of `k=e d/n < 2q <` every prime of `L` makes the valuation unit automatic for `n|ed`, `d<=2n`.
- The algorithm also needs trial division/factoring of small integers `d` (order test `dQ=O`, `(d/p)Q!=O`, `fast.tex:136-138`) and `m`/generator choices (all `O(n^2)` integers, sqrt-trials `O(n)`); this is not factorization of `2^n-1` or `L`. The note's phrase "factorization of the small integer `n`" should be "small integers `n,d,m`".
- Section B's L-dependent scan uses exact `L` and big-integer quotient only for verification, not in the algorithm. It uses a generous superset threshold `s>2d or s>=4d+8` and still found no passes at `e < best SG e` for any target.

---

## 3. Cost audit and corrections

### 3.1 Verified dimensions and scaling

- `q=s^2` exact; `c_cols=Theta(q^2)`, `a_rows=Theta(q^3)`, `p_row=q+5=Theta(q)` exact.
- Target SG table values (m, trace, T, T0, cols, rows, p_row, J-degree `2ed`, interpolation columns `2ds+2`) independently matched every entry in Sec. 3.1, including n=768: `m=65664, trace=-127, T=65410, T0=32705, cols=4,295,032,707, rows=140,471,192,207,426, p_row=65541, J_deg=1536, 2ds+2=49154`.
- Baseline n=768: `cols=18,446,744,078,004,516,867 (~2^64)`, `rows=39,614,062,404,559,716,684,545,393,666 (~2^95)`; SG reduction `~2^32` in cols and `~2^48` in rows matches `q` reduction `2^16` and `q^2/q^3` leading scaling (rows ratio ~2^48.007, cols ~2^32.000).
- `J` degree `d log_2 q = 2ed`; target optima all `k=1`, so `2ed=2n`; baseline `4 e_0 n` (n=768: 49,152 bits vs 1,536; factor 32). `2ds+2` n=768 201,326,594 -> 49,154 exact.
- `eq:time` substitution: with `a=q^3,c=q^2,p=q,b=n`, terms are `q^7`, `q^6 n^2`, `q^5 n^2`, `q^6 n^2`, `q^5 n^3` (plus lower `q^4 n`). Dominant `q^7` and `q^6 n^2`; **the text's "plus `q^6 n` etc." is wrong** (should be `q^5 n^2`, `q^5 n^3`). Scaling by `K` gives `K^7`/`K^6` for dominant terms; correct.

### 3.2 SG interpolation multiplier correction (material)

The note/script compute `systems_factor=(s/r)^4` and label it exact in comparisons. `prop:sg` only states `O((s/r)^4)`, while the proof (`shortgraph.tex:173-179, 286-289, 308-312`) bounds systems by

`N_sys <= ceil(s/r)^2 * ceil(d/(r-1)) * (1+J_2)`, with `B=(r-1)(s+1)`, `e_0=s-2(d+r)-3`, `J_2=ceil(d(e_0+1)/B)`.

For the target SG optima (SP1 h=1 uses 2 systems; `q^3` per system):

| n | SG `(d,e,s,q,r)` | loose `(s/r)^4` | explicit `N_sys` | `q^3 * N_sys` | SP1/M `2 q_SP1^3` |
|---:|---|---:|---:|---:|---:|
| 48 | `(8,6,64,4096,7)` | 6,988 | **400** | 2.75e13 | 5.63e14 (q=2^16) |
| 96 | `(16,6,64,4096,3)` | 2.071e5 | **15,488** | 1.06e15 | 5.63e14 (q=2^16) |
| 192 | `(24,8,256,65536,33)` | 3,622 | **128** | 3.60e16 | 5.63e14 (q=2^16) |
| 384 | `(48,8,256,65536,20)` | 2.684e4 | **1,521** | 4.28e17 | 5.63e14 (SG peer SP1 q=2^16) / M 9.44e21 |
| 768 | `(96,8,256,65536,3)` | 5.302e7 | **4,260,096** | 1.20e21 | 9.44e21 (q=2^24) |

Consequences vs note Sec. 3.3:
- n=48: loose comparison "comparable" is 4.80e14 vs 5.63e14; explicit bound gives SG ~**20x cheaper**.
- n=96: loose "SG interpolation ~25x more field ops" becomes explicit ~**1.9x more** (still more).
- n=192,384: SP1 still has fewer systems at equal q (2 vs 128 or 1,521), so "SP1 strictly cheaper in interpolation" remains true, but factors are 64x/760x, not 3622x/2.684e4x.
- **n=768: "SG interpolation stage slightly worse" is false under the explicit proof bound.** SG explicit `1.20e21` vs M/SP1 `9.44e21`: SG is ~**7.9x cheaper** in interpolation field ops, in addition to much smaller circle dimensions. (The loose `(s/r)^4` arithmetic `1.49e22 vs 9.4e21` is internally consistent but not the paper's sharp proof bound.)

Also minor: for n=96, `cols` ratio is ~255.98 and `rows` ratio is ~4122, not exactly 256/4096 (leading-order approximations; the note's "lower by 256x/4096x" is approximate).

### 3.3 Asymptotics

- For any improving candidate, `e <= e_0 = log_2 n + 6 + O(1)`, and feasibility (`n | e d`, `m_e <= d`, `d < s/2` under SG) gives `n/e <= d < s/2 = 2^{e-1}` (also valid for M/SP1 where `d<s/32` or `s/8`), hence `e >= log_2 n - log_2 log_2 n + O(1)`. Thus `e_0-e = O(log log n)`, `q_base/q_opt <= 2^{O(log log n)} = O((log n)^2)`, and `q = n^{2+o(1)}` for all cost-relevant candidates. Exponents of the **basic** `n^{14+o(1)}` time and `O~(n^9)` space are unchanged.
- Adaptive `n^{9.6617636348...+o(1)}` time and projector `O~(n^{8.486})` space are **not proved** for smaller `d` by the existing text (`adaptive.tex:26` retains `eq:params`; folding/online/dual also retain `d=2n` or use `d>=8`). The asymptotic expectation is plausible if all schedules/ratios are rechecked, but the note should label it as unverified rather than "existing ... keep the same exponents".

---

## 4. Negative controls

- **E1** (`n=96,e=6,d=8`): `n|2ed` true, `n∤ed`; exact `L=1458419568449`, `2^{48} mod L = L-1 !=1`, `L∤s^d-1`; same `(e,d)` at n=48 has `L=1` and passes. Verified.
- **E2** (`n=96,e=6,d=16*65537=1048592`): `k=65537`, `L|s^d-1` but `gcd((s^d-1)/L,L)=65537 !=1`; `d>2n`, `k>2q=8192`. Verified (also outside interpolation margin by design).
- **E3** (`n=18,e=6,d=9`): only `d_even` fails in `parameter_checks`; `T=4090, T0=2045`, `|T|!=|T0|`; `4|m` and `d|m` hold, so parity is independent of twist congruences. Verified.
- **E4** (`n=10,e=4,d=10,q=256`): `m=280`, `trace=-23`, `trace^2=529 >= q=256`; `s<32d`, `s<4d`, and `q<=2ds` fail. **Correction:** ordinary Hasse `|trace| <= 2*sqrt(256)=32` passes (`23<=32`); this is a failure of the paper's stronger `trace^2<q` sufficient condition (and margins), not literally a Hasse inequality failure. Rename `hasse_trace_sq_lt_q` to e.g. `trace_sq_lt_q`.
- **E5** (`n=6,e=6,d=2`): `n|ed`, `T=4094,T0=2047,m=4100`; fails `d_ge_6,d_gt_4,2Q_ne_O,2Rstar_ne_O`; `2Q=O`, and order-2 `R_*` is not excluded. Verified.
- **E6** (`n=48,e=7,d=48,s=128,q=16384`): `n|ed` (`k=7`), even `d`, `s>2d`, curve/twist checks pass (`trace=-31`, `|trace|<s`, `T%4=2`); `g=32`, `g^2=1024<10s=1280`, `r=1<2`; main/SP margins also fail. Verified.
- **E7** (`n=101`): base/M e=13,d=202; SG e=9,d=202; odd prime + `e<n` + `n|ed` + even `d` + `d<=2n` forces `d=2n`. Verified (with the n=7 e=7 and n=5 e=5 caveats already noted).

---

## 5. Overclaim check

- No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim appears in `C10_BINARY_DEGREE_OPTION.md`, the script, or output. The note explicitly calls the gain a restricted composite-`n` constant/polylog improvement conditional on preprint correctness and the hand-proof short-parameter/two-graph sections.
- **Typo/scope fixes:** "Waterbury" -> "Waterhouse" (Sec. 5 stopping rule); "exact obstruction is only `n|ed`" should distinguish the exact necessary L-dependent condition (`n|2ed` and `L|s^d-1` with valuation unit) from the factorization-free uniform sufficient condition `n|ed`; n=48 e-list `12->8` omits SG `6`; mention `online.tex:294-296` and `dual.tex:63` alongside folding/adaptive caveats; clarify `valid_d` semantics and small-`d`/`m` factorization.

---

## 6. Exact paths

- Audit file: `C10_BINARY_DEGREE_AUDIT.md`
- Audited option: `C10_BINARY_DEGREE_OPTION.md`
- Script/output: `c10_binary_degree_toy.py`, `c10_binary_degree_output.txt`
- Official preprint TeX: `temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\` (`main.tex`, `overview.tex`, `interpolation.tex`, `parameters.tex`, `circles.tex`, `secants.tex`, `solution.tex`, `cost.tex`, `fast.tex`, `randomized.tex`, `adaptive.tex`, `projector.tex`, `shortparams.tex`, `shortgraph.tex`, `online.tex`, `dual.tex`, `cm.tex`).
