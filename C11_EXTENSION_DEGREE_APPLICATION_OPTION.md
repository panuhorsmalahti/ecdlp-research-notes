# C11 — Extension-special application of the C10-E7 composite-degree reduction

**Date:** 16 December 2026  
**Files (new only; no existing workspace file modified):**

- `C11_EXTENSION_DEGREE_APPLICATION_OPTION.md` (this note)
- `c11_extension_degree_application_toy.py`
- `c11_extension_degree_application_output.txt`

**Reproduction (from `workspace`):**

```text
python c11_extension_degree_application_toy.py > c11_extension_degree_application_output.txt
```

Recorded run on Python 3.13.14 (Windows, pure stdlib, no NumPy): **internal runtime 0.090 s**, exit code 0. All mathematical content is deterministic; only the final runtime line varies. **No `O(n^(1/3))`, sub-rho, practical ECDLP, or new polynomial-exponent claim is made.** Correctness is **conditional on the preprint** (v1.3, 14 December 2026, primarily AI-generated and awaiting human peer review; `BINARY_DLOG_PAPER_IDEAS.md` §1.4). The sharp cost bounds and the SP1/SG variants are hand proofs; only an existential polynomial-time core is Lean-checked.

**Sources read.**

- `CODEX_NEXT_IDEAS_11.md` C11-28 (lines 1860–1906); `CODEX_NEXT_IDEAS_10.md` Idea 7.
- `C10_BINARY_DEGREE_OPTION.md`, `C10_BINARY_DEGREE_AUDIT.md`, `C10_BINARY_INTERP_OPTION.md`.
- `BINARY_DLOG_PAPER_IDEAS.md`, `BINARY_DLOG_TRANSFER_THEOREM.md`, `PAIRING_EXTENSION_OPTION.md`.
- Official preprint v1.3 TeX sources in  
  `temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\`:
  `main.tex`, `interpolation.tex`, `parameters.tex`, `circles.tex`, `secants.tex`, `solution.tex`, `cost.tex`, `adaptive.tex`, `projector.tex`, `randomized.tex`, `shortparams.tex`, `shortgraph.tex`, `online.tex`, `dual.tex`, `checks.tex`; supplementary `pairing.tex` (self-pairing comparison, not an elliptic-curve pairing reduction), and `checks.tex` §"Numerical checks" / `experiments/binary-dlog` summary.

**Symbol convention (important).** This note writes

- `m` = target binary-field degree, `F = F_{2^m}` (this is the paper's `n` and C10's `n`);
- `d` = auxiliary relative degree, `J = F_{q^d}`, `e = log_2 s`, `s = 2^e`, `q = s^2`;
- `N_curve = #E(k)` (this is the paper's `m` in `parameters.tex`/`circles.tex`; renamed to avoid the clash);
- `M_bin = 2^m - 1 = S_0 L`, `N = q^d - 1`, `k = F_q`, `k_2 = F_{q^2}`.

---

## 0. Bottom line

1. **Full symbolic ledger built.** For target degrees `m = 48, 96, 192, 384, 768`, all four regimes — baseline `d=2m`, best main-theorem `M`, best short-parameter `SP1` (`h=1`), best short-graph `SG` — pass every parameter, curve/twist/Hasse, unit, embedding, and first-order valuation check. Every best reduced candidate has `k = e d / m = 1`, so `[J:F_2] = 2 e d = 2m` (a quadratic extension of `F`), versus baseline `4 e_0 m = O(m log m)`.
2. **The raw `q` reduction survives the complete basic deterministic computation** for the hard-path targets `m = 96, 192, 384, 768` (`L > 1`): best basic total bit-time drops by **94.4 bits (m=96, SG), 82.1 bits (m=192, SP1), 94.4 bits (m=384, SG), 106.5 bits (m=768, SG)**; memory `c^2 m` drops by **56, 48, 56, 64 bits** respectively. At `m = 48`, all regimes have `L = 1` (all prime factors of `2^48-1` are `<= 673 < 2q`), so the paper skips the hard circle/cost path entirely; the formal `m=48` ledger is **not exercised** in practice.
3. **Corrected SG proof multiplier.** Using
   \[
     N_{\rm sys}=\Big\lceil\frac{s}{r}\Big\rceil^2
       \Big\lceil\frac{d}{r-1}\Big\rceil\bigl(1+J_2\bigr),\qquad
     B=(r-1)(s+1),\quad J_2=\Big\lceil\frac{d(e_0+1)}{B}\Big\rceil,\quad
     e_0=s-2(d+r)-3,
   \]
   gives `N_sys = 400, 15488, 128, 1521, 4260096` for `m = 48, 96, 192, 384, 768` (12–28× below the loose `(s/r)^4`). The interpolation stage is **subordinate** to the incidence solve/generation terms in every row. It is *not* always a win for SG: at **`m = 192`, SP1 and SG have identical `(d,e,s,q)` and identical curve/incidence dimensions, but SP1 uses 2 systems per decode vs SG's 128**, so SP1 is strictly cheaper overall (SG's below-baseline advantage is erased relative to SP1, though both beat baseline heavily). At `m = 96` SG interpolation is ~1.9× more expensive than SP1, yet SG's `q` is 16× smaller and its total basic cost is far lower. At `m = 384, 768` SG wins on both incidence and interpolation; at `m = 48` SG is formally best but `L=1` skips the path.
4. **Omitted SG requirements were found and all pass** for the five target SG candidates: `T=g/2-2r-1>0`, `gT >= (r/2-1)g+5rd > (3r+1)d`, `K_0 d < s` with `K_0=2+(3r+1)/T` (tightest at `m=768`: `230.4 < 256`), `e_0>0`, the `|\Omega_c|` lower bound `(s-1)^2-2>2ds`, `trace^2<q`, `|trace|<s`, `q>7d`, `q>2ds`, `q>=256`, `q>8m`, the SG curve `q<N_curve<=q+2d`, `N_curve-d>6d`, and absolute-table prerequisites `d` even and `q^{d/2}≡1 mod L`.
5. **Stopping rule: stop as a practical/asymptotic direction, keep only the conditional finite basic-path saving.** All practical hard-path sizes are infeasible (even `m=96` SG: `cols = 16.78M`, `rows = 34.1B`, `MEM ~2^54.6` bits ≈3 PB; `m=768` SG: `cols=4.30B`, `rows=1.40e14`, `MEM ~2^73.6` bits). No exponent changes: `q = m^{2+o(1)}` and the basic `m^{14+o(1)}` time / `~m^9` space exponents are unchanged. Adaptive `m^{9.6617636348+o(1)}` and projector `~m^{8.486}` space **retain `d=2m` in the paper** (`adaptive.tex:26`, `projector.tex`), as do fold/online/dual; smaller-`d` transfer to those variants is **not established**. Pairing application survives only conditionally with a supplied/poly-time-constructed target field; exhaustive target-field construction dominates, and ordinary prime-field transfer stops immediately because `F_{p^k}` is not a binary field and C10-E7 does not apply.
6. **Executed toy instance** (reduced parameters, below theorem margins): `m=16`, reduced `d=8 < 32`, `e=2`, `s=4`, `q=16`, `L=257`, `J=F_{2^{32}}` quadratic over `F=F_{2^{16}}`, `k=F_{16}`. Actual fields, embeddings, `q`-Frobenius conjugates, trace subset, norm/ratio table, `eq:power-table` identity, Sylow projectors and CRT recovery were executed and verified against direct BSGS discrete log (`x=12345`). Odd-prime control `m=11`: exhaustive scan confirms `d=2m=22` is forced for all relevant `e<m` and all regimes select `d=22`.

---

## 1. Parameter and condition ledger

For fixed `m`, `e`, `d` we use exactly the conditions audited in C10 plus the omitted SG checks. Here `s=2^e`, `q=s^2`, `N_curve` is from `parameters.tex:59-63` (main/SP1) or `shortgraph.tex:316-325` (SG):

```
main/SP1: N_curve = 4 d (floor(q/(4d)) + 1),  q < N_curve <= q+4d
SG:       N_curve = 2 d (floor(q/(2d)) + 1),  q < N_curve <= q+2d
trace = q+1-N_curve;  T1 = 2(q+1)-N_curve;  T0 = T1/2
Gamma = N_curve*T1;  cols = q^2+1+T1;
rows = Gamma + (T0-1)(q+1)^2 + T1;  p_row = q+5
```

All 20 rows satisfy:

- `d` even, `d>=6`, `d<=2m`, `m | e d`, `k=ed/m>=1`, `k<2q`, `M_bin | N`, so `F⊂J`, `M_bin|N`, and `(s^d-1)/L ≡ S_0 k (mod L)` is a unit automatically (`k<2q<` every prime of `L`); hence `q^{d/2}=s^d≡1 mod L` and the exact valuation unit condition;
- `q<N_curve<=upper`, `trace` odd, **`trace^2<q`** (the paper's stronger sufficient condition, not merely Hasse `|trace|<=2√q`), `|trace|<s`, `4|N_curve`, `d|N_curve`, `T1≡2 mod4`, `T0` odd, `2Q≠O` and `2R_*≠O` (`d>2`);
- `q>2ds`, `q>=256`, `q>8m`, `q>7d` (SG), threshold `s>=32d` (M), `s>=8d+8` (SP1), and all SG proof inequalities listed in §3;
- units `q, q±1, 2d, N_curve, T1, T0, d` coprime to `L` (all lie in `(0,2q)` and prime factors of `L` exceed `2q`).

Exact `L` by deterministic trial division through `2q` was constructed whenever `q<=65536` (all SG rows, M/SP1 where `q=2^16`), verifying `L | s^d-1`, `gcd((s^d-1)/L,L)=1`, `q^{d/2}≡1 mod L`, `M_bin|N`, `((s^d-1)/L) mod L = (S_0 k) mod L`, and no prime `<=2q` divides `L`. For `q>65536` (M/SP1 `q=2^24`), exact `L` construction was skipped (sieve limit), but the symbolic valuation bound `k=1<2q` and all unit/curve conditions pass.

### 1.1 Parameters, dimensions, and curve/twist data

| `m` | regime | `d` | `e` | `s` | `q` | `J` deg | `N_curve` | `trace` | `T1` | `T0` | `cols` | `rows` | `2ds+2` | systems/decode |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 48 | BASE | 96 | 12 | 4096 | `2^24` | 2304 | 16777344 | -127 | 16777090 | 8388545 | 281474993487747 | 2361165789984177766466 | 786434 | 2 |
| 48 | M | 6 | 8 | 256 | `2^16` | 96 | 65544 | -7 | 65530 | 32765 | 4295032827 | 140728898125766 | 3074 | 2 |
| 48 | SP1 | 6 | 8 | 256 | `2^16` | 96 | 65544 | -7 | 65530 | 32765 | 4295032827 | 140728898125766 | 3074 | 2 |
| 48 | SG | 8 | 6 | 64 | `2^12` | 96 | 4112 | -15 | 4082 | 2041 | 16781299 | 34259023626 | 1026 | 400 |
| 96 | BASE | 192 | 13 | 8192 | `2^26` | 4992 | 67109376 | -511 | 67108354 | 33554177 | 4503599694478851 | 151114583537489169613058 | 3145730 | 2 |
| 96 | M | 8 | 12 | 4096 | `2^24` | 192 | 16777248 | -31 | 16777186 | 8388593 | 281474993487843 | 2361179300784670506002 | 65538 | 2 |
| 96 | SP1 | 12 | 8 | 256 | `2^16` | 192 | 65568 | -31 | 65506 | 32753 | 4295032803 | 140677356944402 | 6146 | 2 |
| 96 | SG | 16 | 6 | 64 | `2^12` | 192 | 4128 | -31 | 4066 | 2033 | 16781283 | 34124739602 | 2050 | 15488 |
| 192 | BASE | 384 | 14 | 16384 | `2^28` | 10752 | 268435968 | -511 | 268434946 | 134217473 | 72057594306362883 | 9671388254288011264262402 | 12582914 | 2 |
| 192 | M | 16 | 12 | 4096 | `2^24` | 384 | 16777280 | -63 | 16777154 | 8388577 | 281474993487811 | 2361174797184506261538 | 131074 | 2 |
| 192 | SP1 | 24 | 8 | 256 | `2^16` | 384 | 65568 | -31 | 65506 | 32753 | 4295032803 | 140677356944402 | 12290 | 2 |
| 192 | SG | 24 | 8 | 256 | `2^16` | 384 | 65568 | -31 | 65506 | 32753 | 4295032803 | 140677356944402 | 12290 | 128 |
| 384 | BASE | 768 | 15 | 32768 | `2^30` | 23040 | 1073743872 | -2047 | 1073739778 | 536869889 | 1152921505680586755 | 618968841356910233982600194 | 50331650 | 2 |
| 384 | M | 32 | 12 | 4096 | `2^24` | 768 | 16777344 | -127 | 16777090 | 8388545 | 281474993487747 | 2361165789984177766466 | 262146 | 2 |
| 384 | SP1 | 32 | 12 | 4096 | `2^24` | 768 | 16777344 | -127 | 16777090 | 8388545 | 281474993487747 | 2361165789984177766466 | 262146 | 2 |
| 384 | SG | 48 | 8 | 256 | `2^16` | 768 | 65568 | -31 | 65506 | 32753 | 4295032803 | 140677356944402 | 24578 | 1521 |
| 768 | BASE | 1536 | 16 | 65536 | `2^32` | 49152 | 4294969344 | -2047 | 4294965250 | 2147482625 | 18446744078004516867 | 39614062404559716684545393666 | 201326594 | 2 |
| 768 | M | 64 | 12 | 4096 | `2^24` | 1536 | 16777472 | -255 | 16776962 | 8388481 | 281474993487619 | 2361147775583520751746 | 524290 | 2 |
| 768 | SP1 | 64 | 12 | 4096 | `2^24` | 1536 | 16777472 | -255 | 16776962 | 8388481 | 281474993487619 | 2361147775583520751746 | 524290 | 2 |
| 768 | SG | 96 | 8 | 256 | `2^16` | 1536 | 65664 | -127 | 65410 | 32705 | 4295032707 | 140471192207426 | 49154 | 4260096 |

Here `p_row=q+5`; `cols`, `rows` are the exact bounds from `circles.tex:139-142`; `J` deg = `2ed`; `systems/decode` = 2 for M/SP1 (`thm:two` / `prop:shortparams h=1`: one first + one second system per target decode), and the corrected SG proof bound `N_sys` per decode. The main algorithm needs one decode for each of `g` and `h` (2 total); the optional absolute-table variant adds one extra ratio decode at `w_0` (`shortparams.tex:243-264`).

---

## 2. Complete cost model and charged ledger

The script charges every material step explicitly in **bit operations** (up to fixed polynomial/log factors as in the preprint; the model is conservative where the paper only gives `\tilde O`):

| charge | symbolic model (bits) | paper source |
|---|---|---|
| irreducible poly for `k=F_q` | `s^3` (`q^{3/2}=s^3`) | `cost.tex:9-12` (`\tilde O(q^{3/2})`) |
| `k_2` quadratic extension | `q` (trace-one `a` enumeration) | `cost.tex:13-15` |
| defining poly for `J` + embedding `F→J` + input split | `m^8` (regime-independent upper bound) | `cost.tex:39-69` (`\tilde O(n^8)`) |
| Frobenius table for `β` conjugates | `2ed · J_mul` | `parameters.tex:89-99`; `interpolation.tex` |
| quotient curve (`x_1,y_1,R_H`) | `(qd+d^2)e^2` | `cost.tex:73-95` |
| point tables `T_1,G,Γ`, cosets | `q^2(2e)^2 + qd(2e)` | `cost.tex:97-99`; `parameters.tex:182-206` |
| auxiliary curve/point search | `q^5` | `cost.tex:16-18` (`\tilde O(q^5)`) |
| order certification `Q`, `4|N_curve`, etc. | `(ω(d)+1)·bits(d)·(2e)^2 + q·2e` | `parameters.tex:70-85`; `fast.tex:136-138` |
| incidence generation | `q^6 m^2` | `cost.tex:116-126` (`\tilde O(q^6 n^2)`) |
| basic modular elimination (`eq:time`) | `(a//m+1)c^2 m + a p c m^2 + a m c m + c^3 m^2 + a c m^3` | `cost.tex:187-192` |
| interpolation | `2 · systems_per_decode · q^3 · (2ed)^3` | `interpolation.tex:273-277`; `shortparams.tex:9-19`; `shortgraph.tex:309-312` |
| verification/extraction | `2T_1 m^3` (power tables for `g,h`) `+ T_1 c m^3` (primitive generator/gcd/CRT) `+ 2q m^4` (small-prime digit lifting) `+ m^3` | `cost.tex:193-210`; `solution.tex:33-131` |
| memory | `c^2 m` (matrix `B`) `+ q(2ds+2)·2ed` (field systems) `+ Γ·2e + T_1·bits(d)` (tables) | `cost.tex:197-215` |

Here `J_mul=(2ed)^2` and the per-`J`-operation charge in the interpolation term is `(2ed)^3` (matching the paper's conservative `\tilde O(n^3)`-per-op charge, refined to the actual `[J:F_2]`). The curve search `q^5` is included separately; the order certification is separated from the `q^5` search; memory is reported in bits. `adaptive`/`projector` are not charged into the basic total because the paper's theorems retain `d=2m` (see §4).

### 2.1 Cost ledger (log2 bits; all subterms in output)

| `m` | regime | setup (`s^3+q+m^8`) | `q^5` search | incidence gen | basic solve | interp | verify | **BASIC TOTAL** | **MEM TOTAL** | bottleneck |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 48 | BASE | 44.68 | 120.00 | 155.17 | 167.00 | 107.51 | 88.75 | **167.00** | **101.58** | solve |
| 48 | M | 44.68 | 80.00 | 107.17 | 111.14 | 69.75 | 64.75 | **111.23** | **69.59** | solve |
| 48 | SP1 | 44.68 | 80.00 | 107.17 | 111.14 | 69.75 | 64.75 | **111.23** | **69.59** | solve |
| 48 | SG | 44.68 | 60.00 | 83.17 | 84.43 | 65.40 | 52.75 | **84.93** | **53.59** | solve |
| 96 | BASE | 52.68 | 130.00 | 169.17 | 181.00 | 116.86 | 97.75 | **181.00** | **110.58** | solve |
| 96 | M | 52.68 | 120.00 | 157.17 | 167.00 | 96.75 | 91.75 | **167.00** | **102.58** | solve |
| 96 | SP1 | 52.68 | 80.00 | 109.17 | 111.51 | 72.75 | 67.75 | **111.77** | **70.59** | solve |
| 96 | SG | 52.68 | 60.00 | 85.17 | 85.96 | 73.67 | 55.74 | **86.62** | **54.59** | solve |
| 192 | BASE | 60.68 | 140.00 | 183.17 | 195.00 | 126.18 | 106.75 | **195.00** | **119.58** | solve |
| 192 | M | 60.68 | 120.00 | 159.17 | 167.01 | 99.75 | 94.75 | **167.02** | **103.58** | solve |
| 192 | SP1 | 60.68 | 80.00 | 111.17 | 112.43 | 75.75 | 70.75 | **112.93** | **71.59** | solve |
| 192 | SG | 60.68 | 80.00 | 111.17 | 112.43 | 81.75 | 70.75 | **112.93** | **71.59** | solve |
| 384 | BASE | 68.68 | 150.00 | 197.17 | 209.00 | 135.48 | 115.75 | **209.00** | **128.58** | solve |
| 384 | M | 68.68 | 120.00 | 161.17 | 167.04 | 102.75 | 97.75 | **167.06** | **104.58** | solve |
| 384 | SP1 | 68.68 | 120.00 | 161.17 | 167.04 | 102.75 | 97.75 | **167.06** | **104.58** | solve |
| 384 | SG | 68.68 | 80.00 | 113.17 | 113.96 | 88.33 | 73.75 | **114.62** | **72.59** | solve |
| 768 | BASE | 76.68 | 160.00 | 211.17 | 223.00 | 144.75 | 124.75 | **223.00** | **137.58** | solve |
| 768 | M | 76.68 | 120.00 | 163.17 | 167.14 | 105.75 | 100.75 | **167.23** | **105.58** | solve |
| 768 | SP1 | 76.68 | 120.00 | 163.17 | 167.14 | 105.75 | 100.75 | **167.23** | **105.58** | solve |
| 768 | SG | 76.68 | 80.00 | 115.17 | 115.81 | 102.78 | 76.75 | **116.53** | **73.59** | solve |

Notes:

- `setup` is dominated by `m^8` (field/embedding factorization), which is independent of `(d,e)` in this model; `irred_k=s^3` is much smaller (`2^36` baseline vs `2^24` reduced at fixed `m`). The `q^5` curve search is always below `q^6 m^2`/solve, but still drops by `2^40–2^80` bits.
- `basic solve` includes the `q^6 m^2` terms (`apcn^2`, `c^3n^2`) and the `q^7` `(a/b+1)c^2n` term; the independently charged `incidence gen = q^6 m^2` is close to solve for SG rows where `m^2 > q` (e.g. `m=96,768`: gen `2^85.17/2^115.17` vs solve `2^85.96/2^115.81`). Both are covered by `BASIC TOTAL`.
- The `q^5` search is `2^60–2^80` for reduced SG rows and never dominates; the interpolation term is at least ~`2^65–2^103`, also never dominant. Memory is overwhelmingly `c^2 m` (`B`), exactly the paper's `O(c^2 m)` working matrix.
- Every exact integer subterm (including `frob_beta`, `point_tables`, `quotient_curve`, `order_cert`, individual `eq:time` terms) is printed in `c11_extension_degree_application_output.txt`.

### 2.2 Does the `q` reduction survive? Savings table

| `m` | baseline `q` | best full regime | `(d,e,s,q)` | `q_base/q` | BASIC TOTAL saving | MEM saving | hard path? |
|---:|---:|---|---|---:|---:|---:|---|
| 48 | `2^24` | SG (formal) | `(8,6,64,2^12)` | 4096 | 82.07 bits | 48.00 bits | **No: `L=1`**, hard path skipped in all regimes; actual small-prime PH identical |
| 96 | `2^26` | SG | `(16,6,64,2^12)` | 16384 | 94.38 bits | 56.00 bits | Yes: exact `L` 41 bits |
| 192 | `2^28` | **SP1** | `(24,8,256,2^16)` | 4096 | 82.07 bits | 48.00 bits | Yes: exact `L` 112 bits; SG same total/q/dims but 64× interp |
| 384 | `2^30` | SG | `(48,8,256,2^16)` | 16384 | 94.38 bits | 56.00 bits | Yes: exact `L` 294 bits |
| 768 | `2^32` | SG | `(96,8,256,2^16)` | 65536 | 106.47 bits | 64.00 bits | Yes: exact `L` 678 bits |

In all five rows the reduction lowers `q`, `d`, `e`, `s`, `J` degree, `2ds+2`, `cols`, `rows`, `p_row`, and interpolation columns simultaneously; **no other dimension increases** except the SG system count relative to SP1 at equal `m`. The `q`-reduction therefore survives the full basic computation **conditionally on the paper**, with large finite constants, but remains a constant/polylog factor (`q = m^{2+o(1)}`), not an exponent change.

---

## 3. SG interpolation multiplier, omitted shortgraph requirements, and SG vs SP1/M

### 3.1 Corrected SG multiplier (`shortgraph.tex:173-179, 286-312`)

For SG candidates (`g=s-2d`, `r=floor(g^2/(5s))`):

| `m` | `(d,e,s,q,r)` | `g` | `T=g/2-2r-1` | `e0=s-2(d+r)-3` | `B=(r-1)(s+1)` | `J2` | loose `(s/r)^4` | **explicit `N_sys`** | `interp` per decode | ratio `N_sys_abs` (absolute table) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 48 | `(8,6,64,4096,7)` | 48 | 9 | 31 | 390 | 1 | 6987.6 | **400** | `2^64.40` | 400 |
| 96 | `(16,6,64,4096,3)` | 32 | 9 | 23 | 130 | 3 | 207126 | **15488** | `2^72.67` | 8712 |
| 192 | `(24,8,256,65536,33)` | 208 | 37 | 139 | 8224 | 1 | 3621.6 | **128** | `2^80.75` | 128 |
| 384 | `(48,8,256,65536,20)` | 160 | 39 | 117 | 4883 | 2 | 26843.5 | **1521** | `2^87.33` | 1521 |
| 768 | `(96,8,256,65536,3)` | 64 | 25 | 55 | 514 | 11 | 5.3024e7 | **4260096** | `2^101.78` | 1893376 |

Consequences:

- The corrected `N_sys` is **12.4–28.3× smaller** than the loose `(s/r)^4` bound; using the loose bound overstates the SG interpolation stage by up to ~4.8 bits.
- Comparing interpolation stages (`2 × systems_per_decode × q^3 × J^3`, same `J` degree 2m for all reduced rows at a given `m`):
  - `m=48`: SG `2^65.40` vs M/SP1 `2^69.75` → SG **20× cheaper** (but `L=1` skips path).
  - `m=96`: SG `2^73.67` vs SP1 `2^72.75` → SG **1.9× more expensive**; vs M `2^96.75` SG is far cheaper. SG total still wins by ~25 bits over SP1 because incidence drops from `2^109.17` to `2^85.17`.
  - `m=192`: SP1 `2^75.75` vs SG `2^81.75` → SP1 **64× cheaper**, with identical `(d,e,s,q)` and identical curve/incidence dimensions; therefore **SP1 is the best full-computation regime at m=192 and SG's advantage over SP1 is erased** (both still beat baseline by 82 bits). Absolute-table variant (`N_sys_abs=128`) does not help SG because it adds an extra `w0` decode without reducing systems.
  - `m=384`: SG `2^88.33` vs SP1/M `2^102.75` → SG **2^14.4 ≈ 21,000× cheaper** plus much smaller incidence; SG wins.
  - `m=768`: SG `2^102.78` vs SP1/M `2^105.75` → SG **~7.9× cheaper** plus much smaller incidence; SG wins.
- Absolute-table variant (`shortgraph.tex:341-353`): with known multiplier one may include `R(0)` and use `B_abs=r(s+1)-1`, `ceil(d/r)` first-round bounds and `J2_abs=ceil(d(e0+1)/B_abs)`; for `L>1` obtaining absolute labels costs one extra ratio decode at `w0`. Total system calls ratio path `2 N_sys` vs absolute path `N_sys + 2 N_sys_abs`: at `m=768` absolute is slightly cheaper (`8,046,848` vs `8,520,192`, ~5.6%), at `m=96/384` nearly tie/worse, and at all targets the absolute-table path requires `q^{d/2}≡1 mod L` (verified exact where `q<=65536`). We charge the ratio path in the main ledger and report the absolute path separately; the extra `w0` decode is included in verification/extraction charges where relevant.

### 3.2 Omitted shortgraph proof requirements (all explicit in script)

Besides the C10 checks, the proof of `prop:sg` uses and the audit identifies:

1. `T = g/2 - 2r - 1 > 0` and `gT >= (r/2-1)g + 5rd > (3r+1)d` (`shortgraph.tex:237-240`), needed for `eq:sg-small`;
2. `K_0 = 2 + (3r+1)/T` with `K_0 d < s` (`shortgraph.tex:258-260`), needed in the periodic circle argument (tightest `m=768`: `230.4 < 256`);
3. `e_0 = s - 2(d+r) - 3 > 0` (and `<= s-2`) together with `B=(r-1)(s+1)>0`, `J_2` and `N_sys` formulas;
4. `|\Omega_c|` lower bound from `t >= (s-1)^2`: `(s-1)^2 - 2 > 2ds` (`shortgraph.tex:46`);
5. `trace^2<q`, `|trace|<s`, `q<N_curve<=q+2d`, `N_curve-d>6d` (from `q>7d`), `T_1≡2 mod4`, `T_0` odd, `d` even; `2Q≠O`, `2R_*≠O`; `q>2ds`, `q>=256`, `q>7d`;
6. absolute-table prerequisites: `d` even, `q^{d/2}≡1 mod L`, extra `w0` recovery for `L>1`, row `D(0)=λA(0)`.

All checks **PASS** for all five SG candidates (script Section B); C10's script did not check items 1–3 explicitly and used only the loose `(s/r)^4` multiplier.

### 3.3 Other omitted/retained constraints

- `shortparams.tex:270-272` and `shortgraph.tex:363-366` (folding) explicitly retain `d=2n` at the start of the binary-degree rounding; `online.tex:294-296` keeps original parameters for translated samples; `adaptive.tex:26` explicitly retains `eq:params` (`d=2n`); `projector.tex` builds on Theorem 15.1; `dual.tex:63` uses `d=2n>=8` (order-6 exception at `d=6` needs recheck there). Thus the `q` saving is proved for the base circle/solution/cost path, **not** automatically for folding/online/adaptive/projector/dual.

---

## 4. Adaptive solving vs `d=2m` retention in adaptive/projector

- **Basic deterministic path:** `cost.tex` `eq:time` and all bounds are monotone in `q` and `d log q` once `q=O(m^2)` and `d log q=O(m log m)`; all reduced candidates satisfy these (`e<=e0`, `d<=2m`, `2ed<=baseline J_deg`), so the basic `\tilde O(m^{14})` time / `\tilde O(m^9)` space bound transfers conditionally and the finite saving in §2 is valid.
- **Adaptive Theorem 15.1 (`adaptive.tex:10-29`):** explicitly "We retain the original parameters `eq:params`" (`adaptive.tex:26`) and uses `c` of order `q^2=Theta(n^4)`, schedule ratios and `n^{10-α+o(1)}` with `10-α = 9.6617636348...`. The paper does **not** prove this theorem for reduced `d` (different `s,d,q` change the schedule/ratio hypotheses and `c=O(q^2)` constants). If one insists on the paper's adaptive theorem, one must stay at `d=2m` and obtains **no C10-E7 saving**; the baseline adaptive claimed estimates are `log2 time ~ 9.6617636348 log2 m` (e.g. `53.96, 63.62, 73.28, 82.95, 92.61` bits for `m=48..768`) and projector space `~8.486 log2 m` bits (`47.39, 55.88, 64.37, 72.85, 81.34` bits). Reduced-`d` transfer would require a new proof; we do not claim it.
- **Projector Corollary 21.1:** builds on Theorem 15.1 and inherits the `d=2m` retention; no reduced-`d` `O~(m^{8.486})` space claim is made.
- **Fold/online/dual:** retained `d=2m` as listed in §3.3.

---

## 5. Executed toy instance and odd-prime negative control

### 5.1 Executed feasible toy (reduced parameters, clearly below theorem margins)

Script Section C executes actual binary field arithmetic:

- `m=16` (composite), reduced `d=8 < 2m=32`, `e=2`, `s=4`, `q=16`, `k=ed/m=1`, `[J:F_2]=2ed=32`. `M_bin=2^16-1=65535=255·257`, `S_0=255`, `L=257 > 2q=32`, `N=q^d-1=2^32-1`, `N/L=16711935`.
- Valuation: `s^d=4^8=65536`, `(s^d-1)/L=255`, `gcd(255,257)=1` (unit); `q^{d/2}=16^4≡1 mod 257`; all units `q,q±1,2d` coprime to 257; `M_bin|N`.
- Actual fields: `F=F_{2^{16}}` with primitive polynomial `x^16+x^12+x^3+x+1` (generator `t=2`, order 65535), `k=F_{16}` as the fixed subfield `{z:z^16=z}`, `J=F[α]/(α^2+α+δ)` with `Tr_{F/F2}(δ)=1`, so `J≅F_{2^{32}}` contains `F` and `k`; `β=α` has degree `d=8` over `k` (8 distinct `q=16`-Frobenius conjugates, `α^{q^4}≠α`, `α^{q^8}=α`, `α^{2^{16}}=α+1`).
- Operations verified: `k⊂F⊂J` embeddings; `q`-Frobenius/power identity `(1+βz)^q=1+β^q z` on `Ω_c`; trace subset in `k` with `c=1`, `η=0`, `|Ω_c|=8` (`8` and `7` for `η=0,1`); norm `N_{J/F}` and ratio table `b_z = log_γ(N_{J/F}((α+z)/(α+z0))) mod 257` (`z0=26`); exact `eq:power-table` identity `w^{S_0 b_z} = ρ_z^{(N/L)x_w}` for all `z∈Ω_c` with `w=h=g^{12345}`, `x_w=9` and `w=g`, `x_w=1`.
- Recovery verified against direct discrete log: direct BSGS on `F×` gives `x=12345`; Sylow projectors modulo `3,5,17,257` give `x mod p = (0,0,3,9)`; CRT returns `x=12345 mod 65535` with `g^x=h`; subgroup projector `F×→` order-15 subgroup `=k×` (exponent `M/15=4369`) lands in `k×`; relative trace `Tr_{F/k}` lands in `k`.
- **Caveat:** `s=4` violates SP1 (`s>=72`), main (`s>=256`), and SG (`s>2d`) margins, and no auxiliary curve/circle/incidence system is built for this reduced toy. It is an exact algebraic/embedding/projector/recovery diagnostic, **not** a theorem-parameter verification or counterexample; the scaled ledger is separate.

### 5.2 Odd-prime extension degree negative control (`m=11`)

Script Section D scans all even `d∈[6,22]` and `e=1..10`: for every `e<m=11`, `gcd(11,e)=1`, so `11 | e d` forces `11 | d`; with `d` even and `d<=2m` this forces `d=2m=22`; no `d<22` occurs (`hits=[]`). Best candidates: baseline `(e=10,d=22,q=2^20)`, M `(e=10,d=22,q=2^20)`, SP1 `(e=8,d=22,q=2^16)`, SG `(e=7,d=22,q=2^14)` — all have `d=2m=22` and pass checks. The tiny `m=5` exception (`d=6` at `e=5=n`) is outside the control and not used. Thus odd prime degrees have no C10-E7 degree reduction.

---

## 6. Pairing applications: entire setup and stopping rules

### 6.1 Binary-field small-embedding-degree family

For a supersingular elliptic curve `E/F_{2^b}` with prime subgroup order `l` and embedding degree `k∈{2,4}`, MOV/Tate pairing reduces ECDLP to DLP in `F_{2^{bk}}^×`. The target binary degree is `m=bk`, which is even/composite for `b>1` and `k∈{2,4}`; all five ledger targets arise naturally as `m=b·2` with `b=m/2` (24, 48, 96, 192, 384) or `k=4` when `4|m`. The binary DLP solver solves the target subgroup DLP (it handles arbitrary `g,h∈F_{2^m}^×` including prime-order subgroups). Finite `q` saving therefore survives conditionally **provided the pairing and target-field setup are charged below the DLP cost**:

- target field `F_{2^m}` given (as DLP input `f` of degree `m`) or constructed by a polynomial-time method; embedding the base subfield `F_{2^b}⊂F_{2^m}` costs `~m^3` bits;
- supersingular curve/point setup `~b^4` bits (explicit families; no `q^5` search needed for the curve over `F_{2^b}`);
- Miller loop + final exponentiation `~(2b+3m)m^2` bits (conservative arithmetic in `F_{2^m}`).

| `m` | `b=m/2`, `k=2` | pairing+embedding `log2` bits | exhaustive target irred `log2=1.5m` | SG total `log2` | BASE total `log2` | saving survives if field given? | naive irred dominates? |
|---:|---:|---:|---:|---:|---:|---|---|
| 48 | 24 | 19.75 | 72.0 | 84.93 (formal `L=1`) | 167.00 | yes (formal) | no vs formal, yes vs actual smooth path |
| 96 | 48 | 23.21 | 144.0 | 86.62 | 181.00 | yes | **yes** |
| 192 | 96 | 26.84 | 288.0 | 112.93 | 195.00 | yes | **yes** |
| 384 | 192 | 30.61 | 576.0 | 114.62 | 209.00 | yes | **yes** |
| 768 | 384 | 34.48 | 1152.0 | 116.53 | 223.00 | yes | **yes** |

### 6.2 Target-field setup and stopping conditions

- **If target field representation is supplied / poly-time constructed:** pairing + embedding setup is `~2^20–2^34` bits, far below the reduced binary-DLP cost (`2^86–2^117`), so the finite `q` saving survives conditionally within this binary pairing family. This is not a practical attack (`m=48` pairing family is already special small-`k` MOV-vulnerable; larger ledger sizes remain infeasible), and no `O(n^{1/3})`/ECDLP claim follows.
- **If the irreducible polynomial for the target field `F_{2^m}` is constructed by the paper's exhaustive deterministic test** (`cost.tex:9-12`: cost `(2^m)^{3/2}=2^{1.5m}` bits), this dominates the reduced DLP ledger for `m=96,192,384,768` (`2^144,2^288,2^576,2^1152` vs `2^86.6,2^113,2^114.6,2^116.5`) and also dominates the actual smooth `m=48` path (`2^72` bits vs trivial small-prime PH). **Stopping rule triggered**: charge of target-field setup eliminates the intended advantage unless a supplied or separately poly-time irreducible/tower representation is available.
- **Ordinary prime-field `E/F_p` transfer: STOP IMMEDIATELY.** Pairing target is `F_{p^k}^×` with `k=ord_l(p)`, characteristic `p≠2`. The paper/C10-E7 machinery requires `q=2^{2e}` (power of two), characteristic-2 trace subset `Ω_c`, and target field `F_{2^m}`; there is no field isomorphism between `F_{p^k}` and `F_{2^m}`, and C10-E7 applies only to the extension degree `m` of a binary field, not the prime-field extension degree `k`. For generic prime-order curves `k~l` makes `F_{p^k}` galactic (`PAIRING_EXTENSION_OPTION.md`); for special small `k`, `F_{p^k}` is still non-binary and the known MOV/Frey-Rück attack, not a C10-E7 transfer, applies. Thus the embedding degree/target field eliminates any ordinary prime-field advantage.

---

## 7. Stopping rule, correctness, and final verdict

1. **Conditional correctness on paper.** All parameter/curve/twist/Hasse/unit/valuation checks are exact finite arithmetic; the cryptographic correctness of the underlying circle/comparison/interpolation machinery is assumed from preprint v1.3 (hand proofs for sharp bounds, SP1, SG; Lean core only existential polynomial time). The toy instance verifies only algebraic field/embedding/norm/projector/recovery identities, not the full geometric proof.
2. **Actual finite saving.** For `m=96,192,384,768` (`L>1`, hard path genuinely invoked), the C10-E7 candidate reduces `q` by factors `2^14,2^12,2^14,2^16` (best overall SP1 at `m=192`, SG elsewhere) and reduces the full basic deterministic bit-time by `94.4,82.1,94.4,106.5` bits and memory by `56,48,56,64` bits in the charged model. At `m=48`, `L=1` skips the hard path for every regime, so the ledger is formal only and actual work (small-prime PH) is unchanged. At `m=192`, SG's corrected 128-system multiplier relative to SP1's 2 systems erases SG's advantage at equal `(d,e,s,q,dims)`; SP1 is selected. No other dimension increased for the best rows; all omitted SG inequalities pass (tightest `K_0 d<s` at `m=768`: `230.4<256`).
3. **No exponent change / no practical claim.** `q=m^{2+o(1)}` still; basic exponents `m^{14+o(1)}` time / `~m^9` space are unchanged (only constants/polylogs), adaptive `m^{9.6617636348+o(1)}` and projector `~m^{8.486}` **retain `d=2m` and are not transferred**. All practical hard-path sizes are infeasible (even best `m=96` SG memory ≈`2^54.6` bits ≈3 PB, cols 16.78M, rows 34.1B; `m=768` SG memory ≈`2^73.6` bits, cols 4.30B, rows 1.40e14). No `O(n^{1/3})`, sub-rho, practical ECDLP or new polynomial-exponent claim is made.
4. **Stopping rule outcome:** stop as a **practical/asymptotic-exponent** direction; keep as a **conditional finite constant/polylog improvement** for the base deterministic binary-field DLP at composite degrees `m=96,192,384,768`, with the explicit caveats above. Stop ordinary prime-field transfer immediately (target field not binary / embedding degree); stop binary pairing when exhaustive target-field setup is charged; do not use reduced `d` in adaptive/projector/fold/online/dual without new proofs.

---

## 8. File/output index

- `C11_EXTENSION_DEGREE_APPLICATION_OPTION.md`: this analysis, ledger tables, toy/negative control, pairing setup, verdict.
- `c11_extension_degree_application_toy.py`: deterministic stdlib script, Sections A–F (full symbolic ledger with all subterms, SG omitted audit, executed toy, prime control, pairing ledger, runtime).
- `c11_extension_degree_application_output.txt`: recorded output (runtime 0.090 s; only runtime line varies).

No existing workspace file was modified.
