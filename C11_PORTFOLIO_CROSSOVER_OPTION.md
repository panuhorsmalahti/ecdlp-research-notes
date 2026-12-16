# C11_PORTFOLIO_CROSSOVER_OPTION.md

**Assignment:** C11-30 (CODEX_NEXT_IDEAS_11.md lines ~1975-2051) — finite compatibility / cost certificate for the verified portfolio.
**Date:** 16 December 2026.
**Deliverables (only these three files created; no existing file modified):**
- `C11_PORTFOLIO_CROSSOVER_OPTION.md` (this note)
- `c11_portfolio_crossover.py` (deterministic standard-library Python script)
- `c11_portfolio_crossover_output.txt` (saved run: script elapsed **~0.25 s**, total wall ~0.3 s; deterministic apart from the timing line)

**Scope.** No `O(n^(1/3))`, practical-ECDLP, or generic leading-constant improvement is claimed. The only leading-constant improvement included is the verified CM matrix-gate `sqrt6` result for ordinary `j=0` / `j=1728` families, conditional on Zhang's Theorem 1.2 framework and the stated odd-block/admissibility hypotheses. Generic curves stay `sqrt12`. D* = 2^{O(sqrt n)} is kept symbolic everywhere and is never set to zero or one.

**Evidence labels used in this note and in the script output:**
`[EXACT]` exact integer / exact parameter-rule arithmetic;
`[LOG-INT]` certified log2 interval computed by exact integer fixed-point squaring (width 2^-36; lower/upper endpoints printed);
`[PROVED-UB]` proved upper bound with D* kept symbolic;
`[PROVED-LB]` proved lower bound;
`[TOY]` exact finite fixture / empirical measurement (not a proof at scale);
`[HEURISTIC]` declared proxy or optimistic assumption, not an exact cost;
`[UNRESOLVED]` first unresolved dependency (row stops);
`[CONFLICT]` direct mathematical or interface conflict;
`[STOPPED]` invalid, refuted, or stopped claim excluded from the portfolio.

---

## 1. Verdict in brief

1. **Compatibility is not a single scalar chain.** The verified local algebraic/evaluation options are mostly compatible on the shared standing hypotheses, but four conflicts/qualifications are material:
   - **C10-1 ball vs C10-E15 exact sphere:** direct conflict. `Q_J = R(z)-J` does not vanish on the ball interior; for `J >= 2` no nonzero quadratic vanishes on the whole integer ball (rank full 6/6, 10/10). Only shell-by-shell reversion or the conditional ring-valued **C11-01** radial table merges them.
   - **C10-1 / C11-01 vs C10-3 weighted top digit:** C11-01 is proved for the unweighted ball `R(z) <= J`; the weighted-ellipsoid extension is unverified. C10-3's own savings depend on the unproved `|y| <= Y` cap vs full ellipsoid (6.85% vs 11.99%) and on prefix vs (unverified) moment extraction; arbitrary centers are not established as Section-8 compatible.
   - **C10-1 order-phase ball vs branch pairing:** rank-2 search has constant sign `+1`; rank-1 order has sign `(-1)^(1-C-J)` constant per sphere, which varies with radius inside one ball. Order-phase needs parity splitting or exact spheres.
   - **C10-4 pole clearing vs local shell weights (C10-E9):** different denominators (net clearing `Q(S)` vs Lemma 6.1 `D_w, M_0`); algebraically compatible but no double-counting, and both carry preprocessing charges. Local shell `e=0` is stopped at scale.
2. **Real audit-corrected savings are modest hidden/polynomial factors, except the special-family CM `sqrt6`.** No additive sum of bit savings across resource ledgers is valid. Corrected headline figures are in Section 6.
3. **Three ledgers are kept separate and each stops at its first unresolved dependency:** (1) published proof schedule, (2) conventional random-access implementation, (3) optimistic lower-cost implementation with explicit assumptions (D* still symbolic). Exact parameter tuples, J*, H_h, query counts, Y-powers, and proved K/N/W/auxiliary/memory bounds are preserved as partial certificates; totals are never claimed.
4. **Best valid fallback per size:** the published (4.1) schedule with safe public `A_rad` (generic), and for ordinary `j=0`/`j=1728` only the CM `d24` schedule. Finite-size C9-2 public-power-of-two improvements are exact-inequality valid but change no asymptotic constant; non-power-of-two `A_rad` remains conditional on a proof-guide check.
5. **Corrected invalid/stopped figures are excluded:** E18's original `h=t` endpoint removal (`W_(Mv+e)=W_e`, `W_(Mv+2e)=Z_1`) is false (`W_10=3, W_11=10`); the valid h0-only removal saves 0.80-1.27 bits (not 2.15-2.48) and leaves max h0=5. C11-03/06/07/12(fixed-h)/14/15/16/18(unrestricted)/20(general) claims are stopped and excluded.

---

## 2. Compatibility matrix (18 verified/retained options)

Rows/columns: C9-1 shifts, C9-2 radix selection, C10-1 ball, C10-2 signed chains, C10-3 top-digit tiling, C10-4 pole denominators, C10-E8 branch pairing, C10-E9 local shell weights, C10-E15 quadratic reduction, C10-E18c corrected h0-only column planning, C11-01 radial table, C11-04 Section-8 oracle, C11-08 final functional, C11-09 shell certificates, C11-10 extrapolation, C11-19 height accounting, C11-20L localized staged precision, CM-sqrt6 matrix gate.

Legend: `C` compatible on shared standing hypotheses; `D` row depends on column; `d` column depends on row; `P` partially/conditionally compatible or cross-combination unverified; `X` direct conflict; `V` verification-only/preprocessing certificate; `-` diagonal.

| row\col | C9-1 | C9-2 | C10-1 | C10-2 | C10-3 | C10-4 | E8 | E9 | E15 | E18c | C11-01 | C11-04 | C11-08 | C11-09 | C11-10 | C11-19 | C11-20L | CM |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C9-1 | - | C | C | C | C | C | C | C | C | C | d | V | C | V | C | C | C | C |
| C9-2 | C | - | C | C | C | C | C | P | C | C | C | V | C | P | C | C | C | P |
| C10-1 | C | C | - | C | P | C | P | C | X | C | D | V | C | V | C | C | P | P |
| C10-2 | C | C | C | - | C | C | C | C | C | C | C | V | C | V | C | C | C | P |
| C10-3 | C | C | P | C | - | C | P | C | X | C | P | V | C | V | C | P | P | P |
| C10-4 | C | C | C | C | C | - | C | C | C | C | C | V | C | V | C | C | C | P |
| E8 | C | C | P | C | P | C | - | C | C | C | C | V | C | V | C | C | C | C |
| E9 | C | P | C | C | C | C | C | - | C | C | C | V | C | P | C | C | P | P |
| E15 | C | C | X | C | X | C | C | C | - | C | D | P | C | V | C | C | C | P |
| E18c | C | C | C | C | C | C | C | C | C | - | C | V | C | V | C | C | C | P |
| C11-01 | D | C | d | C | P | C | C | C | d | C | - | V | P | V | P | P | P | P |
| C11-04 | V | V | V | V | V | V | V | V | V | V | V | - | V | V | V | V | V | V |
| C11-08 | C | C | C | C | C | C | C | C | C | C | P | V | - | V | C | C | P | P |
| C11-09 | V | P | V | V | V | V | V | P | V | V | V | V | V | - | V | V | V | V |
| C11-10 | C | C | C | C | C | C | C | C | C | C | P | V | C | V | - | C | P | C |
| C11-19 | C | C | C | C | P | C | C | C | C | C | P | V | C | V | C | - | P | P |
| C11-20L | C | C | P | C | P | C | C | P | C | C | P | V | P | V | P | P | - | P |
| CM | C | P | P | P | P | P | C | P | P | P | P | V | P | V | C | P | P | - |

**Key dependencies/notes (full list in output Section 3):**
- C11-01 depends on E15 and C10-1 (and uses C9-1 shifts/undo); `D` / `d` entries.
- C9-1 shifts require full-domain (including full ball-domain) bounds; shared lifts and unit node differences.
- C10-E8 rank-2 search sign `+1` also holds for CM scalar search index `(i,0,-1,0)` since `D = i^2+i+1 = 1 mod 2`; rank-1/CM order sign is per-sphere parity.
- C10-4 vs E9 are compatible on separate denominators but must not be double-counted; both require expensive preprocessing at scale.
- All CM cross-combinations with C10-1/E15/E18/C10-4/C10-2 are conditional/unverified except exact-sphere branch pairing parity; do not add their savings.

**Excluded invalid/stopped claims:** E18 `h=t` annihilator removal; C11-03 leading constant via first-decisive prefix; C11-06 pointwise orbit shell identity; C11-07 generic quotient-precision saving; C11-12 fixed/sublinear-h radial cutoff lower bound (only growing-h trivial coverage bound proved); C11-14 generic interval permutation symmetry; C11-15 generic phase decoupling; C11-16 exponential Walsh sparsity (only one-bit parity plus ~0.5 log2 s bits in one family); C11-18 unrestricted interval lower bound (only bounded-amplification restricted theorem); C11-20 general staged refinement; unconditional C10-1 moment/prefix Section-8 evaluator, C10-3 ~12% saving, C10-4 practical secp256k1 rescue, C11-01 universal improvement, local shell `e=0` at scale.

---

## 3. Parameters, exact inequalities, and charged C9-2 optimization

Convention: field bit size M, Zhang bit parameter `n = 3 + M`, `L = ceil(log2 n)`, `a = ceil(sqrt n)`, `A_rad = 2^ceil(n/(2a))`, `B = A_rad^2 + 1`, `d = ceil(sqrt(c n / L))` with `c=12` (generic) or `c=24` (CM), `g = ceil(a/d)`, `Y = B^g`.

All six published/CM tuples satisfy, by exact integer checks, `B` odd, `B^a > 2^n`, `Y^d >= B^a`, and `gd <= a+d`.

| M | n | L | a | A_rad | generic (d,g) | generic log2Y | generic long / local [LOG-INT] | CM d24,g | CM long / local [LOG-INT] |
|---:|---:|---:|---:|---:|---|---:|---|---:|---|
| 256 | 259 | 9 | 17 | 256 | 19,1 | 16.000022 | 160.000220 / 172.159811 | 27,1 | 160.000220 / 150.113588 |
| 384 | 387 | 9 | 20 | 1024 | 23,1 | 20.000001 | 200.000014 / 218.856190 | 33,1 | 200.000014 / 190.918574 |
| 521 | 524 | 10 | 23 | 4096 | 26,1 | 24.000000 | 240.000001 / 261.434500 | 36,1 | 240.000001 / 225.300808 |
| 1024 | 1027 | 11 | 33 | 65536 | 34,1 | 32.000000 | 320.000000 / 362.071748 | 48,1 | 320.000000 / 312.050646 |
| 4096 | 4099 | 13 | 65 | 4294967296 | 62,2 | 128.000000 | 1280.000000 / 1140.032745 | 87,1 | 640.000000 / 645.022974 |
| 16384 | 16387 | 15 | 129 | 18446744073709551616 | 115,2 | 256.000000 | 2560.000000 / 2341.015188 | 162,1 | 1280.000000 / 1335.010698 |

Generic displayed bound `T <= D*(Y^10 + Y^6 n^{d/2})`; CM special bound `T <= D*(Y^10 + Y^6 n^{d/4})` with `h1 <= m+1 = d/2 + O(1)` (exact `m_places+1`: 10, 11, 12, 18, 34, 66 for the six sizes). At M=4096 and 16384 the CM tuple's displayed drop vs published generic is heavily the `g:2->1` rounding cliff; at equal radix schedule the CM real local `n^{d/4}` factor remains (e.g. M=16384 public-A g=1 generic best joint 1661.0157 vs CM 1335.0107).

**C9-2 finite-size sweep (charged).** The script swept 142,170 exact `(a,d,g,A)` configurations across the six sizes (2,187 exact big-integer `B^a>2^n` checks; exact inequality flags; measured total sweep time ~0.21 s). Best passing power-of-two-A configuration and best arbitrary-even-A configuration:

| M | best power-of-two A (a,d,g,A) joint | best arbitrary even A (conditional) (a,d,g,A) joint |
|---:|---|---|
| 256 | (17,17,1,256) 164.1430 | (20,20,1,90) 158.0714 |
| 384 | (20,20,1,1024) 205.9619 | (23,23,1,342) 199.8705 |
| 521 | (22,22,1,4096) 243.3677 | (26,26,1,1082) 238.3883 |
| 1024 | (33,33,1,65536) 357.0696 | (35,35,1,26094) 351.1310 |
| 4096 | (57,57,1,68719476736) 774.0301 | (64,64,1,4365311624) 768.3151 |
| 16384 | (119,119,1,590295810358705651712) 1661.0157 | (119,119,1,533090058848590489564) 1659.2510 |

The 16384 arbitrary-A row reproduces CODEX9's 1659.25; published-to-candidate displayed drop is 888.98 bits = 900.76 (893.49 g-ceiling + 6.52 A_rad + 0.75 shape) minus 11.78 (0 + 5.81 + 5.97). This is a finite rounding cliff, not a lower asymptotic constant. Non-power-of-two `A_rad` still requires the proof-guide check noted by CODEX9; published `A_rad` remains the safe fallback. Audit corrections carried: branch-log ranges over all passing rows, H_h = (4/3)hB^2 denominator scale.

---

## 4. Per-size exact ledger and resource bounds

All exact values below are in output Section 2; logs are certified intervals (width 2^-36). "Unresolved" means the row stops there.

| M | J* [EXACT] | log2(J*+1) | H_1 [EXACT] | K lower bound 4Y^2 | N lower bound K+1 | N_C <= 8aB+2 | N_ord | prefix/witness (a-1)(2R+1) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 18,253,611,008 | 34.087463 | 5,726,797,825 | 17,180,393,476 | 17,180,393,477 | 8,913,034 | 142,607,456 | 4,323,376 |
| 384 | 5,497,558,138,880 | 42.321928 | 1,466,018,299,905 | 4,398,054,899,716 | 4,398,054,899,717 | 167,772,322 | 3,187,672,598 | 89,098,125 |
| 521 | 1,618,481,116,086,272 | 50.523562 | 375,300,013,686,785 | 1,125,900,041,060,356 | 1,125,900,041,060,357 | 3,087,007,930 | 67,914,172,436 | 1,770,135,422 |
| 1024 | 152,185,638,608,103,800,832 | 67.044394 | 24,595,658,776,399,314,945 | 73,786,976,329,197,944,836 | 73,786,976,329,197,944,837 | 1,133,871,366,410 | 36,283,883,720,896 | 789,526,678,304 |
| 4096 | 5.5296e39 (exact in output) | 132.022368 | 4.5371e38 (exact) | 4.63168e77 (exact) | 4.63168e77+1 | 9.5923e21 | 6.1391e23 | 9.5182e21 |
| 16384 | 3.7343e78 (exact) | 261.011227 | 1.5439e77 (exact) | 5.3631e154 (exact) | 5.3631e154+1 | 3.5117e41 | 4.4950e43 | 4.9470e41 |

**Core resource status (per size, published generic and CM identify same unresolved list):**
- **Y powers / frequency products:** exact `Y^2, Y^4, Y^6, Y^8, Y^10` integers (or certified logs) in output; proved upper bound `N_f <= D* Y^4`; `2g+2` low tables (4 for g=1, 6 for g=2); table periods `<= B^2 n^{O(1)}`. No new frequency period from C10-1/C11-01; C10-3 weighted scalar period ratio `rho = J/J*` structural proxy.
- **K:** proved lower bound `K >= 4Y^2`; proved upper bound `K <= D* Y^2`. Heuristic proxies (declared assumptions `H_W=Y, H_C=1, sum b^2=h1 Y^2, s=a+gd=a+gd`) are labelled [HEURISTIC] in output; e.g. M=256 paper proxy log2 K 57.2824 vs loc proxy 43.6421 (ratio comes from `s` proxy and pole `34` vs `128s^2`; not an exact cost). C9-1 exact node formula `N' <= 1+E*+(2J0-1)K r0` vs old `1+E*+3KJ0r0`; exact ratio of pair addends `(2J0-1)/(3J0)` saving 0.584963 bits on uniform bound.
- **W:** proved upper bound `W_new <= sum(u+s) <= (2J0-1)r <= (2/3) W_old = 2J0 r` (uniform old budget), and `3J0 r <= D*`; exact toy sphere-pair counts/savings: B3-1 `W 234->24`, B3-2 `60->18`, B3-3 `111->27` [TOY]. `W_eff = W_red+1` for C11-01 radial table, accepted only if `W_red+1 < W_C9` (toy F1/F3 8<19, F4 13<24; embedded J=4 22=22 reject).
- **e, M0:** [UNRESOLVED] at all six sizes. `e` is not determined by `n`; `M0 = p^(e+1)`, lower bound `M0 >= p` (`log2 p in [M-1, M]`). Toy/fixture: C11-04 `e=2, D_w=9, M0=27`; C10-E9 shows toy grid 30/30 cells `e_p=0` and Example 6.2 alternate integral weights `e=0`, but no uniform scale proof; `B=65537` dense HNF is prohibitive. Cannot substitute `e=0`.
- **H_h / shell buffers:** exact `H_1,H_2,H_3` in output. C11-09 dense certificate at B=65537 (M=256): `H_1=5,726,797,825`; one 64-bit buffer 45,814,382,608 bytes (45.81 GB decimal), 3 buffers 137,443,147,824 bytes, dense one-coordinate table 3.75e14 entries; h=2/3 buffers 91.63/137.44 GB per buffer. C10-4 Lemma-6.1 determinant bit bound at h=1 is log2 [37.52005, 37.52006] = ~1.971e11 bits (~22.94 GiB / 24.64 GB) at M=256, growing steeply with M; unchanged by pole accounting.
- **V_*:** [UNRESOLVED] explicit value at target (depends on rounded coordinate/index bounds; C11-04 toy did not instantiate a top-ball table); C10-3 brackets top-table period growth up to `rho`; do not substitute 0.
- **Sphere/ball queries:** exact formulas and values in table above; radius scan/center `J*+1`; ball detection 1 query/center; prefix extraction worst-case `(a-1)(2R+1)`; at M=256 upper-radix `r~2^256` (`N_C<=65,523`), ball + one prefix is ~4.39e6 (~22.07 bits) vs sphere scan ~1.196e15 (~50.09 bits), about 28 bits not 30-34; moment mode (unverified evaluator) gives ~34 bits; all-ball prefix worst ~12.04 bits/center. Order phase high-k0 balls can contain multiple multiples of r; only least-witness prefix extraction survives, `F=0` is not nonmembership. `p > m_max` exact check holds at all six sizes (`p > 2^(M-1)`).
- **Auxiliary-prime work:** [UNRESOLVED] exact prime count at target because `W, s, e, M0, m, C` enter `D_Z=(m-1)W`, `U_Z=(2C+1)^s M0^h (mM0)^W`, threshold `ell > D_Z + sum deg V_j + 2`. Toy ledger: C11-04 `D_Z=42`, `U_Z_cert=857,263,183,593,750` (log2 49.6067), 9 primes [53..89], 387 X-points; C11-19 toy S0->S3e: log2 U 158.9001->33.8574, primes 24->7, X-points 1032->196, outer terms 30,960->5,880, CRT register 7,237->1,171 bits. Scale requires shell-folded/DP term-norm accounting (brute tuple enumeration cost already exceeded saving in toy).
- **Interpolation memory:** [PROVED-UB] `S <= D*(K+N) <= D*Y^2` bits; C11-08 transposed stores ~`N+1` R-records vs ordinary ~`2N+K+1`, direct low-only ~`N+K+1`; ring-valued radial table `(J*+1)(K+1)m log2 M0` bits [UNRESOLVED K,m,M0]; small toy C11-04 peak 1.155 MiB; C11-20 certificate sizes final 1.001x(R)/1.093x(P), full trace 1.59x/2.12x uniform.
- **Lattice dimensions:** scalar query dimension `k0 < a` (`k0_max=a-1`: 16,19,22,32,64,128); `s=O(a+gd)` constant unresolved (`s_proxy=a+gd`: 36,43,49,67,189,359 published generic; 44,53,56,81,152,291 CM); interval count `d'<=h1<=d` generic, CM `h1<=m+1` (10,11,12,18,34,66); C10-3 weighted scalar dimension `D=p+1` with topological `Delta s in [D,3D]+s_theta` bracket; Section-9 lattice intervals unchanged (no new quadratic constraint from C10-1; C10-3 adds/renames one quadratic constraint). C10-4 removes `s^2` from `K_loc` but not from `H_W` bounds.
- **Precision:** paper extrapolation `P=16 l0`, `l0=1024 Lambda0`; C11-10 adaptive scenario table exact (below); node ring precision `M0=p^(e+1)` unresolved; C11-04 toy `dps=120`, `P_f=60/64`, B*=37,500; C11-20 tested `E=1/4` (R mode) and `P=32 bits` (P mode). Inner/local extrapolation reduction is a hidden polynomial factor, not a change of leading exponents.

**C11-10 exact scenario ledger [PROOF bounds + exact script evaluations]:**

| Lambda0, b+5d | paper N | paper P | paper log2 sum|w| | paper error log2 | adaptive N | adaptive P | adaptive log2 sum|w| | adaptive error log2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64, 20 | 65,537 | 1,048,576 | 655,360 | -1429.6 | 104 | 702 | 61.8 | -644.8 |
| 256, 100 | 262,145 | 4,194,304 | 2,621,440 | -5713.5 | 318 | 2,748 | 187.0 | -2574.2 |
| 1024, 500 | 1,048,577 | 16,777,216 | 10,485,760 | -22768.9 | 1,032 | 10,845 | 604.7 | -10246.9 |

Inner Gaussian ledger drops: at Lambda0=1024,d=4, J 2.25e15->1.05e9, l1 1.34e8->9.19e4, A1 1.44e17->6.70e10, W2 7.79e9->3.40e6. Adaptive rule rejects fixed sigma=2^-12 at Lambda0=64 (Lemma 1 requires R0=1807>R_low=707, inflating J ~6.5x). Boundary probe stable. All are hidden polynomial factors; exponents `2^{O(s+d log log(n+4))} n^{O(1)}` unchanged.

---

## 5. Three separate ledgers (stop at first unresolved dependency)

**Ledger 1 — published proof schedule.** Exact parameters, exact displayed long/local log intervals, exact `J*, H_1, N_C, N_ord, Y^4, N_lower=4Y^2+1`. Proved bounds `K in [4Y^2, D*Y^2]`, `N<=D*Y^2`, `N_f<=D*Y^4`, `S<=D*Y^2 bits`; D* not set. **First unresolved:** D* unspecified plus hidden numeric K,N,W,e,M0,s,V_* not determined by n; row stops; no exact total. CM special-family row uses `d24`, `h1<=m+1`, displayed `Y^10+Y^6 n^{d/4}`, leading `sqrt6` only special family; stops at same dependency.

**Ledger 2 — conventional random-access implementation.** Stack: published generic parameters + C9-1 shifts + C10-2 signed chains (worst-case factors) + branch pairing (exact-sphere order phase) + C10-1 ball aggregation in log phase with prefix extraction (not moment) + C11-08 transposed functional + C11-10 adaptive extrapolation + C11-19 cheap individual/centred/support/degree height accounting (DP assumed). Exact partial certificate includes C9-1 pair-addend ratio 2/3 (0.584963 bits uniform), C10-2 h0<=2d+1/h1<=d, branch halving, C10-1 radius query multiplicity exact `J*+1 -> 1` with prefix cost, C11-08 storage/ops, C11-10 scenario bounds, C11-19 toy ledger. **First unresolved:** exact shell denominator `e/M0` at target scale (no p-integral weights proof) and `s=O(a+gd)` constant/e0 for K_loc, hence K,N,W,U_Z,D_Z, auxiliary primes, interpolation memory stay symbolic/D*-bounded; D* not set; row stops; no total cost. Excluded from this stack: C10-1+E15 conflict, C10-3 unverified cap/moment/center, CM special family, C11-01 unconditional, C11-20 general.

**Ledger 3 — optimistic lower-cost implementation (explicit assumptions; NOT exact cost).** Assumptions stated in output: min-even A proof-guide check assumed passed if beneficial; `e=0` with cheap uniform p-integral shell construction assumed; `s=a+gd` proxy assumed; compressed geometric radial/prefix table sum implemented and charged; C11-10 adaptive extrapolation and C11-19 DP height available; CM `sqrt6` j=0/j=1728 and cross-combinations assumed verified; localized Stage-1 rejection allowed only in rounding/localized regimes; **D* kept symbolic**. Reported separately: best conditional finite-size radix tuple and CM special displayed log terms; resource multipliers kept separate (query multiplicity, pair addend 2/3, branch 1/2, K_loc ratio `~3.7647 s^2` with s proxy, C11-10 polynomial factors, C11-19 height factor); **no additive total cost or summed bit savings is formed**. **First unresolved:** D* remains unspecified 2^{O(sqrt n)} plus unverified compressed table/CM cross-combinations; row stops.

**Best valid fallback per size (safe public parameters; D* excluded):** table in output Section 7. Safe generic `(a,d,g,A_rad)` = (17,19,1,256), (20,23,1,1024), (23,26,1,4096), (33,34,1,65536), (65,62,2,4294967296), (129,115,2,18446744073709551616) with joint displayed 172.1598, 218.8562, 261.4345, 362.0717, 1280.0000, 2560.0000. CM special `(a,d24,g)` = (17,27,1), (20,33,1), (23,36,1), (33,48,1), (65,87,1), (129,162,1) with joint displayed 160.0002, 200.0000, 240.0000, 320.0000, 645.0230, 1335.0107.

---

## 6. Audit-corrected real savings and what cannot be combined

**Real (corrected) figures:**
- **C9-1:** uniform pair-addend ratio `(2J0-1)/(3J0)` -> 0.584963 bits (old log2 160.024237 -> 159.439274 on secp256k1-floor subset; `W` 85.211116 -> 84.626153); E* corrected `2.6094480039852632141911726082e29`, log2 97.719659; CRT register O(W^2) not linear.
- **C9-2:** finite rounding cliffs only: M=16384 drop 888.98 displayed bits (900.76=893.49+6.52+0.75 minus 11.78=0+5.81+5.97); M=4096 1280 -> 768.32 min-even (774.03 best public-A); branch-log hidden ranges corrected [4.46,195]/[6.64,243]/[7.61,483] for all passing rows.
- **C10-1:** removes radius multiplicity `J*+1` = 34.09 bits at M=256; exact `S=18,253,611,008`, `L=5`, corrected `m<=5^15=2^34.83` (not 5^16). Prefix extraction 4,323,376 queries: ~28-bit upper-radix saving (4.39e6 vs 1.196e15 calls), not 30-34; moment ~34 bits unverified; all-balls prefix worst ~12 bits/center; corrected table totals 3.85e13/6.17e14. Order-phase "only r" claim false; least-witness prefix survives; small characteristic fails (`3*46=0` in F81).
- **C10-2:** `t<=d+1`, `h0<=2d+1` (worst ~half), `h1<=d` unchanged; quotient max never decreases (`q_less=0`), often rises; `e0` proxy avg ratio 0.95-0.99, K proxy saves only ~0.23 bits at n=256; no leading/Y-power change.
- **C10-3:** full-ellipsoid RANGE_ALPHA1 6.85% (not 11.99%); L=2 prefix 8.96% worse; L<=256 full-E only 0.04% over unweighted tuned; L=2 + C10-1 moment becomes query win but K^4 4.01-6.72x vs range-tuned and moment unverified; arbitrary centers unproven.
- **C10-4:** `K_loc` replaces `128 s^2` by `34` (`rho ~3.7647 s^2`; nodes up to `s^6`, W/D_Z/J0 up to `rho^2`, CRT up to `rho^4` conditional); `H1=5,726,797,825` and ~1.97e11-bit level-1 denominator unchanged; s constant unresolved; no practical rescue.
- **C10-E8:** exactly one bit (`2^s -> 2^(s-1)`), no other changes; order ball parity caveat.
- **C10-E9:** e=0 on 30/30 toy cells (B=5,17 h<=3), Example 6.2 published weights e=1/level D_w=9 M0=27, integral alternative support 2/67; B17 h3 witness 45/1157, 2690 bits; pivot det 32, gcd-minor equivalence false; stopped at scale.
- **C10-E15:** exact sphere only; R2 C3 W23->6 N47->13; R3 C3 W42->16 N85->33; beats strong C9 baseline only 2210/9374 grid cases, ties 1224, loses 5940; bit growth 5460; conflicts with ball/ellipsoid.
- **C10-E18 corrected:** only h=0 `W_e=1` removal; max h0 stays 5; raw->valid proxy savings 0.80-1.27 bits (six exact values in output); best-plan deltas -3.762, 0, -4.425, 0, -2.859, -3.460; generic rank reduction stopped; 144/144 W-side checks do not verify C-identity.
- **C11-01:** `W_eff=W_red+1`; toy F1/F3 8 vs 19 (N17 vs39), F4 13 vs24 (N27 vs49); F2 15>5 reject; embedded J=4 22=22; ring-valued table/interface + compressed geometric Fourier sum required; fallback lambda=0 plain C10-1.
- **C11-04:** 541/541 assertions, 27.45 s, peak 1.155 MiB; K=1,N'=18,e=2,M0=27,D_Z=42 (actual deg 33), U_Z_cert log2 49.6067, 9 primes, 387 X-points, 4,006,400 Cartesian frequency tuples, dps=120, error 6.11e-45<1/4; factorized surrogate, verification only.
- **C11-08:** node count unchanged; minimum support N-K attained for arbitrary functional family, actual paper gamma full support N; weight gen naive O(N^2+NK+K^2)/fast O(M(N)log N+K^2); storage ~N+1 records; scalar divisibility check weaker; no leading change.
- **C11-09:** block certificate O(h) sparse combinations + h-1 truncated mults length H_h+1; dense H_h buffers at B=65537 (45.81 GB, 3 buffers 137.44 GB, 1.8e10 lattice points, 3.75e14 dense entries); p<=h single-family blind 0/400, block 390-398/400; stop practical scalability.
- **C11-10:** 630-1016x fewer nodes, 1494-1547x fewer precision bits vs paper exact (288-469x nodes / 404-423x precision vs slack-normalized); inner J 10^6-10^7x; hidden polynomial only.
- **C11-19:** toy S0->S3e log2 U 158.9001->33.8574, primes 24->7, X-pts 1032->196, outer terms 30,960->5,880 (-81%), CRT register 7,237->1,171 bits; joint optimization adds 0 bits; ellipsoid dominated; brute tuple norm enumeration costs more than saved; shell folding/DP required.
- **C11-20 localized:** R-mode saves 55.02% calls / 40.84% term*dps; P-mode is worse by 34.01% calls / 36.78% term*dps; generic P saves 42.11% term*dps despite 2x calls; wide +160%/+394%; keep Stage-1 geometric rejection + global coarse acceptance only in localized/rounding regimes; failed coarse passes/recomputations/certs charged.
- **CM sqrt6:** ordinary j=0/j=1728 only; `h1<=d/2+O(1)`, rank 4; leading `sqrt6` at alpha=`sqrt24`, outer `5/sqrt6=2.04124<sqrt6`; verify/audit/redteam assertions all pass (audit 55,292/0; redteam 12,569 gate vectors/0 failures); conditional on Zhang Thm 1.2 + odd-block/admissibility; no practical/ECDLP/O(n^(1/3)); generic still `sqrt12`.

**Cannot be combined directly (must fallback or stay conditional):** C10-1 ball + C10-E15 exact-sphere (use C11-01 radial or shell-by-shell/fallback); C10-1/C11-01 + C10-3 weighted ellipsoid (unverified, cap/moment); C10-1 order-phase ball + branch pairing (split parity/exact spheres); C10-1 moment + C10-3 center elimination (verdict flips but moment unverified and structural costs grow); CM with signed-chain/E15/E18/pole/ball cross-combinations (unverified); C11-01 unconditional (requires E15+C10-1 and W_eff<W_C9); local shell `e=0` as a proved scale construction; general C11-20 staged precision.

---

## 7. Separate bounds / evidence classes

- **Proved upper bounds (D* symbolic unless stated):** generic `T <= D*(Y^10+Y^6 n^{d/2})`; CM special `T <= D*(Y^10+Y^6 n^{d/4})`; C9-1 `N' <= 1+E*+(2J0-1)K r0`, `W_new <= (2/3)W_old`; `K <= D*Y^2`, `N <= D*Y^2`, `N_f <= D*Y^4`, `S <= D*Y^2 bits`; C10-1 log-phase width `<r` and one-solution/multiplicity `m<=L^(k0-1)`; C10-4 `K_loc` formula and `rho` ratios; C11-10 conformal-circle error/weight bounds; C11-19 individual norm/degree upper bounds; C11-08 min-support lower theorem and exact transpose identity; C11-09 block polarization equivalence + Schwartz-Zippel; branch pairing parity identities.
- **Independently established lower bounds/obstructions:** E15 no nonzero quadratic identity on ball J>=2 (rank 6/6, 10/10); C11-08 min support N-K for fixed-node functional family; C11-12 exact minimal shell cutoffs in 19 grid cells and growing-h coverage `H_min(h)>=h rho(A)>=h(sqrt(B)-1)^2/4` (trivial coverage, not fixed-h Omega(B^2)); C11-18 restricted bounded-amplification 1D dictionary `Omega(log L)` scale-location lower bound (makes no unrestricted theorem); generic asymptotic envelope `min max{10/alpha,6/alpha+alpha/2}=sqrt12`; CM special envelope `sqrt6`; C10-2 h1<=d unchanged; C10-E18 false-identity counterexample `W_10=3,W_11=10`.
- **Exact toy/empirical measurements (not scale proofs):** C9-1 472 assertions / exact cases; C10-1 1195 assertions and exact DP/toy curves; C10-2 789,444 exhaustive inputs; C10-3 111/111; C10-4 36/6/6/65 checks; branch/shell 162/162; E15 1933 assertions; E18 144/144 W-side checks; C11-01 244 assertions; C11-04 541 assertions; C11-08 391 assertions; C11-09 272 assertions; C11-10 exact arithmetic + boundary experiments; C11-19 356 assertions; C11-20 7050 assertions; CM/repo audit assertions.
- **Heuristic estimates (explicitly not exact):** `K` proxies using `H_W=Y,H_C=1,sum b^2=h1 Y^2,s=a+gd`; pair/J0 proxy with r0=1; C10-3 K/K^4/frequency structural brackets; C11-19 toy-to-scale extrapolation; optimistic ledger resource multipliers. D* never zero/one; no exact implementation total cost is claimed.

---

## 8. Reproducibility and files

Run from `workspace`:
```powershell
python -X utf8 c11_portfolio_crossover.py | Out-File -Encoding utf8 c11_portfolio_crossover_output.txt
```
Deterministic standard library only; measured script elapsed **~0.25 s**, total wall ~0.3 s (well under 2 min). Output includes full 18x18 matrix, explicit conflict/dependency notes, per-size exact integers and certified log intervals, option corrected figures, three ledgers stopped at first unresolved dependency, and invalid/stopped exclusions.

**Deliverables:** `C11_PORTFOLIO_CROSSOVER_OPTION.md`, `c11_portfolio_crossover.py`, `c11_portfolio_crossover_output.txt`.
