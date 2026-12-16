# Extension-field index-calculus crossover and resource estimates (d=2..6)

**Files:** `EXTFIELD_CROSSOVER_ESTIMATE.md` (this note),
`extfield_crossover_estimate.py` (~0.1 s, stdlib only),
`extfield_crossover_estimate_output.txt` (captured stdout). **No existing
files were modified.** **Scope:** family-specific **Gaudry–Diem / Joux–Vitse
index calculus over E(F_{q^d}), d=2..6**, factor base x(P)∈F_q (needs proper
subfield F_q ⊂ F_{q^d}), plain and double-large-prime (LP), balanced m=d vs
reduced m=d-1. **No prime-field ECDLP consequence and no practical attack
claim** on P-256, secp256k1, Curve25519, or any standard prime-field curve.

---

## 1. Verdict

1. **Measured toy solvers never beat BSGS, at any size.** Exact orbit
   enumeration (total q^{d+1}/m!), MITM 3+2 for d=6,m=5 (total q^4, memory
   q^3), and the m=2 resultant solver (attempts q^{d-1}, total exponent
   (d-1)/d) all have exponents worse than (or, m=2 d=2, equal to) BSGS/rho
   q^{d/2}=n^{1/2}. Measured toy ratios are 3×–948× slower than BSGS at
   q=3,5 and grow with q; extrapolating these solver classes gives **no
   finite crossover**.
2. **Conditional ideal-solver exponents (n=q^d):** balanced LP beats rho for
   d=3..6 (n^{4/9}, n^{3/8}, n^{8/25}, n^{5/18}; ties d=2 at n^{1/2}).
   Plain whole-FB balanced/reduced beat rho only for d=5,6 (n^{2/5}, n^{1/3};
   tie d=4 at n^{1/2}; lose d=3 at n^{2/3}). Balanced plain subset-opt beats
   for d≥4 (n^{2/(d+1)}). Reduced m=d-1 gains no LP exponent over plain q^2
   (yield 1/q penalty, LP balance saturates at B~q).
3. **Crossover depends entirely on the unbuilt per-attempt solver constant
   S.** With dense generic Froberg C^3 constants (a pessimistic proxy, not a
   measured solver), conditional crossovers span **~130–377 n-bits**
   (q~2^{32.5}–2^{62.8}): d=4 balanced plain whole ~130 (tie exponent; subset-opt is n^{2/5}, not tie)
   `n^{1/2}`, constant-factor win only); d=5 balanced plain whole ~197; d=3
   balanced LP ~199; d=4 balanced LP ~231; d=5 reduced plain ~262; d=6
   balanced plain whole ~277; d=5 balanced LP ~296; d=6 reduced plain ~302;
   d=6 balanced LP ~377. With optimistic S=10^6–10^12 F_q ops/attempt,
   crossovers fall to tens–hundreds of bits; with S≥10^15 they mostly move
   above 256 bits. **No solver with S=q^{o(1)} has been built or measured**;
   toy solvers are enumeration-limited and give no upper bound on S.
4. **At n=2^256, solver-cost ceilings S* (to tie rho) are** about 2^{66}
   F_q ops/attempt for d=6 balanced LP, 2^{46} for d=6 reduced plain, 2^{55}
   for d=5 balanced LP, 2^{31} for d=5 reduced plain (full table §5). Dense
   Froberg S exceeds S* at 256 bits for d=6 m=5/6, d=5 m=5, and marginally
   for d=5 m=4 (~2^{31.1} vs S*~2^{30.6}), so dense-proxy d=5 reduced plain
   crosses just above 256 bits (~262).
5. **Tie/near-tie constants matter and are not robust.** d=4 reduced plain
   and balanced plain whole have exponent 1/2 equal to rho; whether IC wins
   by a constant factor depends on unmeasured S and on the field-op/group-op
   and LA constants. No asymptotic gain exists for d=2 or d=4 reduced/plain.
6. **No practical attack.** Even the most optimistic conditional crossover
   (~130 bits under dense proxy) requires a q^{o(1)} solver that does not
   exist, and sparse-LA memory alone reaches ~2^{40} bytes at a 256-bit d=6
   balanced LP instance (dense Froberg matrices are far larger). Nothing
   here transfers to prime-field ECDLP: F_p has no proper subfield.

---

## 2. What is proved/exact vs heuristic/conditional

| layer | content | status |
|---|---|---|
| Algebraic/combinatorial | Semaev relation `S_{m+1}(x_1..x_m,x_R)=0`; Weil descent gives d scalar F_q equations in m unknowns; degree per variable 2^{m-1}; sym-variable total e-degree ≤2^{m-1} and simplex support `C(2^{m-1}+m,m)`; toy counts/relations | proved in prior notes / exact toy checks (q=3,5) |
| Generic baseline | BSGS ~sqrt(n) group adds + sqrt(n) memory; Pollard rho expected ~sqrt(π n/2) group adds, O(1) memory | standard generic-group results; constants C_ADD used below are a heuristic arithmetic proxy |
| Exponent accounting (conditional) | plain whole `q^2=n^{2/d}`; subset-opt `q^{2d/(d+1)}=n^{2/(d+1)}`; balanced LP `q^{2-2/d}=n^{(2-2/d)/d}`; reduced plain/LP `q^2=n^{2/d}`; BSGS/rho `n^{1/2}` | exact algebra given the model; **not** ECDLP theorems. They use heuristic random-sum yield and a q^{o(1)} per-attempt solver; LP balance and reduced-LP boundary are heuristic extrapolations |
| Measured toy constants | q=3,5 solver ms/attempt, attempts, orbit counts, BSGS ms/adds, dense-vs-sym counts | measured, verified in `ext345_reduced_arity_output.txt`, `ext6_index_calculus_output.txt`, `m5_symmetrized_output.txt` |
| Cryptographic constants | S (per-attempt F_q ops), κ_LP, C_LA, C_ADD, Froberg C^3, crossover bits, memory bytes | **heuristic/pessimistic proxies, not measured at scale**; uncertainty quantified in §6 |

`lp` exponent formula used (from `EXT345_REDUCED_ARITY_OPTION.md`): for m≥d-1,
balance factor a=(d-1)/m, exponent q^{2(d-1)/m}; for balanced m=d this is
q^{2-2/d}; for m=d-1 it saturates at q^2. Equations:

```
n=q^d, B_x ≈ q/2 x-orbits, |F|≈q, p_m ≈ q^m/(m! n)
plain balanced m=d:    A ≈ (d!/2) q
plain reduced  m=d-1:  A ≈ ((d-1)!/2) q^2
plain m=2:             A ≈ q^{d-1}
plain subset-opt m=d:  minimize S*d! q^d/(2^d b^{d-1}) + C_LA b^2, b≤q/2
LP balanced m=d:       b=0.5 q^{(d-1)/d}, A=κ q^{2-2/d}, LA=C_LA b^2
LA sparse Wiedemann:   ~C_LA B_x^2 F_q ops, O(d B_x) field elements memory
rho:                   ~1.253 sqrt(n) group adds; C_ADD(d)=12 d^2 F_q ops/add
```

---

## 3. Exponent table (n=q^d; BSGS/rho exponent 0.5)

| d | balanced plain whole | balanced plain subset-opt | balanced double-LP | reduced m=d-1 plain/LP | BSGS/rho |
|---:|---:|---:|---:|---:|---:|
| 2 | n^{1} | n^{2/3} | n^{1/2} (tie) | m=1 degenerate | n^{1/2} |
| 3 | n^{2/3} | n^{1/2} (tie) | n^{4/9} | n^{2/3} | n^{1/2} |
| 4 | n^{1/2} (tie) | n^{2/5} | n^{3/8} | n^{1/2} (tie) | n^{1/2} |
| 5 | n^{2/5} | n^{1/3} | n^{8/25} | n^{2/5} | n^{1/2} |
| 6 | n^{1/3} | n^{2/7} | n^{5/18} | n^{1/3} | n^{1/2} |

(Degree D=2^{m-1}: reduced d=3..6 gives 2,4,8,16; balanced d=2..6 gives
2,4,8,16,32. Sym support: reduced 6/35/495/20,349; balanced
6/35/495/20,349/2,760,681. Generic Froberg max-columns estimates: reduced
3/36/1,330/230,300; balanced 4/66/4,960/1,581,580/2,063,130,048.)

---

## 4. Measured toy constants and what they imply

Selected exact q=5 runs from `ext345_reduced_arity_output.txt` (q=3 rows and
all details are in the script output §2):

| d | m | role | n | orbits/att | ms/att | att | att×ms | BSGS ms | ratio | gadd/orbit |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | reduced | 127 | 15 | 0.029 | 16 | 0.46 | 0.07 | 6.6× | 0.50 |
| 3 | 3 | balanced | 127 | 35 | 0.117 | 8 | 0.94 | 0.07 | 13.4× | 0.86 |
| 4 | 3 | reduced | 653 | 35 | 0.110 | 63 | 6.93 | 0.20 | 34.6× | 0.77 |
| 4 | 4 | balanced | 653 | 70 | 2.075 | 21 | 43.6 | 0.20 | 218× | 7.26 |
| 5 | 4 | reduced | 3109 | 70 | 2.212 | 50 | 110.6 | 0.60 | 184× | 5.79 |
| 5 | 5 | balanced | 3109 | 126 | 9.823 | 21 | 206.3 | 0.60 | 344× | 14.29 |
| 6 | 5 | reduced | 15619 | 126 | 12.638 | 75 | 947.9 | 1.00 | 948× | 12.54 |

q=3 ratios are 3×–143× (e.g. d=5 reduced 112×, balanced 143×; d=6 m=5
66×). Here `gadd/orbit` = measured per-orbit solver time divided by measured
BSGS ms per group add. Toy curves have B_x=q (all x∈F_q valid, |F|=2q), not
the asymptotic B_x≈q/2, so attempt constants are optimistic/small-sample.
m=2 (`EXT6`): solver ~0.1–0.5 ms/attempt nearly independent of q,d, attempts
q^{d-1} (d=6: 168, 7008, 31536 at q=3,5,7; BSGS 342 adds/22.95 ms vs total
29.47 s at q=7, ratio ~1284×).

**Extrapolating measured enumeration solvers:** with S_enum per attempt
~c_orbit C(q+m-1,m) and attempts q (balanced) or q^2 (reduced), relation
collection total is ~q^{d+1}/m!; in n this is n^{(d+1)/d}=n^{1+1/d}, far
above rho n^{1/2}. m=2 resultant total q^{d-1}=n^{(d-1)/d} (d≥3 worse; d=2
tie). MITM m=5,d=6 total q^4=n^{2/3}. **No measured solver class has a
finite crossover**; ratios grow with q.

---

## 5. Conditional crossover estimates and resource accounting

Constants: C_ADD(d)=12 d^2 F_q ops/group add, C_LA(d)=2d, κ_LP=1,
rho=√(π n/2) group adds, dense solver proxy S=Froberg_maxcols^3 F_q ops per
attempt. These are all uncertain at the orders-of-magnitude level (§6).

### 5a. Crossover n-bits vs solver constant S (F_q ops per attempt)

`tie-c`: exponent 1/2, IC loses constant factor 2^c at n=2^256 under that S;
`never`: exponent >1/2. Full table with S=1e3..1e18 is in the output §4.

| d,m option | S=1 | S=1e6 | S=1e12 | S=1e18 | Froberg dense | e_n |
|---|---:|---:|---:|---:|---:|---:|
| 2,2 balanced LP | <1 | tie-14.0 | tie-34.0 | tie-53.9 | tie-0.1 | 0.5000 |
| 3,3 balanced LP | <1 | 231.3 | 590.1 | 948.9 | 198.9 | 0.4444 |
| 3,2 reduced plain/LP | never | never | never | never | never | 0.6667 |
| 4,4 balanced LP | <1 | 96.2 | 255.6 | 415.1 | 231.3 | 0.3750 |
| 4,3 reduced plain/LP | <1 | tie-13.6 | tie-33.5 | tie-53.5 | tie-9.2 | 0.5000 |
| 4,4 balanced plain whole | <1 | 62.5 | 142.2 | 221.9 | 130.1 | 0.5000 |
| 5,5 balanced LP | <1 | 63.2 | 173.9 | 284.7 | 295.7 | 0.3200 |
| 5,4 reduced plain/LP | <1 | 149.6 | 348.9 | 548.3 | 261.6 | 0.4000 |
| 5,5 balanced plain whole | <1 | 57.6 | 124.1 | 190.5 | 197.1 | 0.4000 |
| 6,6 balanced LP | <1 | 48.8 | 138.5 | 228.2 | 376.9 | 0.2778 |
| 6,5 reduced plain/LP | <1 | 100.5 | 220.1 | 339.7 | 301.6 | 0.3333 |
| 6,6 balanced plain whole | <1 | 58.0 | 117.8 | 177.6 | 276.7 | 0.3333 |

`<1` means tiny model artifacts (e.g. q<2), not meaningful field sizes.
For plain subset-opt, the same trend holds; at large S the optimal subset hits
the whole-FB cap b=q/2 (hence identical dense numbers for d=5,6).

### 5b. Dense generic Froberg proxy (NOT a solver)

| d,m option | C_cols | log2 S | crossover n bits | q bits | dense mem log2 MB | note |
|---|---:|---:|---:|---:|---:|---|
| 3,3 balanced LP | 66 | 18.1 | 198.9 | 66.3 | −4.9 | |
| 4,4 balanced LP | 4,960 | 36.8 | 231.3 | 57.8 | 7.4 | |
| 4,4 balanced plain whole/subset | 4,960 | 36.8 | 130.1 | 32.5 | 6.6 | tie exponent n^{1/2}, constant win only |
| 5,5 balanced LP | 1,581,580 | 61.8 | 295.7 | 59.1 | 24.1 | |
| 5,4 reduced plain/LP | 1,330 | 31.1 | 261.6 | 52.3 | 3.5 | |
| 5,5 balanced plain whole | 1,581,580 | 61.8 | 197.1 | 39.4 | 23.5 | |
| 6,6 balanced LP | 2,063,130,048 | 92.8 | 376.9 | 62.8 | 44.9 | |
| 6,5 reduced plain/LP | 230,300 | 53.4 | 301.6 | 50.3 | 18.3 | |
| 6,6 balanced plain whole | 2,063,130,048 | 92.8 | 276.7 | 46.1 | 44.4 | |

Never/tie-lose in this proxy: d=2 all; d=3 reduced and balanced plain; d=4
reduced plain (tie but dense loses constant by 2^9.2). Dense memory at
crossover: log2 MB 44.9 for d=6 m=6 is ~3×10^{13} MB (~3×10^{19} bytes);
even d=5 m=4 at 2^3.5 MB is only modest because crossover is at q~2^52 and
C=1330. Dense LA ops per attempt are 2^{log2 S}; e.g. 66^3=2.9e5 for d=3
m=3, 230,300^3=1.2e16 for d=6 m=5, 2.06e9^3=8.8e27 for d=6 m=6.

### 5c. Solver-cost ceiling S* (log2 F_q ops/attempt to tie rho)

| d,m option | n=2^80 | 2^128 | 2^160 | 2^192 | 2^256 |
|---|---:|---:|---:|---:|---:|
| 2,2 balanced LP | 5.9 | 5.9 | 5.9 | 5.9 | 5.9 |
| 3,3 balanced LP | 11.5 | 14.2 | 16.0 | 17.7 | 21.3 |
| 4,4 balanced LP | 17.9 | 23.9 | 27.9 | 31.9 | 39.9 |
| 4,3 reduced plain/LP | 6.3 | 6.3 | 6.3 | 6.3 | 6.3 |
| 5,5 balanced LP | 23.0 | 31.6 | 37.4 | 43.1 | 54.6 |
| 5,4 reduced plain/LP | 13.0 | 17.8 | 21.0 | 24.2 | 30.6 |
| 6,6 balanced LP | 26.9 | 37.5 | 44.6 | 51.7 | 66.0 |
| 6,5 reduced plain/LP | 16.5 | 24.5 | 29.8 | 35.2 | 45.8 |
| 4,4 balanced plain whole | 24.3 | 36.3 | 44.3 | 52.3 | 68.3 |
| 5,5 balanced plain whole | 26.6 | 41.0 | 50.6 | 60.2 | 79.4 |
| 6,6 balanced plain whole | 27.3 | 43.3 | 53.9 | 64.6 | 85.9 |

(Plain subset-opt/LP/balanced plain whole d=2/3 have LA>rho in the tie/loss
regime; see output §5.) For comparison dense log2 S: d=3 LP 18.1, d=4 LP
36.8, d=5 LP 61.8, d=6 LP 92.8, d=5 reduced 31.1, d=6 reduced 53.4, d=6
plain whole 92.8. Thus at n=2^256 dense d=6 LP is ~2^{27} above its ceiling;
reduced d=6 is ~2^{7.6} above; d=5 reduced is essentially at its ceiling.

### 5d. Resource accounting at n=2^256 (log2 units)

n=2^128 rows are in the output §7. `lBx` = log2 relations/factor-base
x-orbits; `lAtt` = log2 attempts; `lLAops` = log2 sparse-Wiedemann F_q ops;
`lmem` = log2 sparse-LA memory bytes ((d+1)B_x entries at log2 q bits each);
`lICid`/`lICdense` = log2 total F_q ops with S=1/Froberg C^3; `lRho` = log2
rho F_q ops.

| d,m option | q bits | lBx | lAtt | lLAops | lmem bytes | lICid | lICdense | lRho |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,2 bal LP | 128.0 | 63.0 | 128.0 | 128.0 | 68.6 | 129.0 | 134.0 | 133.9 |
| 3,3 bal LP | 85.3 | 55.9 | 113.8 | 114.4 | 61.3 | 115.1 | 131.9 | 135.1 |
| 3,2 red plain | 85.3 | 84.3 | 170.7 | 171.3 | 89.8 | 172.0 | 175.5 | 135.1 |
| 4,4 bal LP | 64.0 | 47.0 | 96.0 | 97.0 | 52.3 | 97.6 | 132.8 | 135.9 |
| 4,3 red plain | 64.0 | 63.0 | 129.6 | 129.0 | 68.3 | 130.3 | 145.1 | 135.9 |
| 5,5 bal LP | 51.2 | 40.0 | 81.9 | 83.2 | 45.2 | 83.7 | 143.7 | 136.6 |
| 5,4 red plain | 51.2 | 50.2 | 106.0 | 103.7 | 55.5 | 106.3 | 137.1 | 136.6 |
| 6,6 bal LP | 42.7 | 34.6 | 71.1 | 72.7 | 39.8 | 73.1 | 163.9 | 137.1 |
| 6,5 red plain | 42.7 | 41.7 | 91.2 | 86.9 | 46.9 | 91.3 | 144.7 | 137.1 |

Interpretation (conditional): at a 256-bit group size, d=6 balanced LP would
need q≈2^{42.7} (≈7×10^{12}), B_x≈2^{34.6} (~2.6×10^{10}) relations/columns,
2^{71} attempts, sparse Wiedemann ~2^{72.7} F_q ops and ~2^{39.8} bytes
(~0.95 TB) LA memory; relation attempts at S=2^{53} cost ~2^{124} relation ops
(ideal S=1 total 2^{73}). Preprocessing: factor-base enumeration ~q points
(2^{42.7}, negligible op-count vs relations, but storing B_x points ~100+ GB);
curve generation/point counting at crypto scale requires SEA/CM (toy
log-table curve search 0.08 s at q=3 to 23.04 s at q=5 is non-scalable);
elimination-template/parametric precomputation is unknown and could dominate;
LP large-prime pool/cycle graph storage is not modeled and adds at least
O(B_x) memory; individual-log descent/multi-target reuse was not implemented
(toy solves one target as the α column of the same LA). At 128-bit group size
the ideal gaps are smaller (e.g. d=6 balanced LP 2^{37.6} vs rho 2^{73.1}),
but dense solver totals are 2^{128.4}, already above rho 2^{73.1}.

---

## 6. Uncertainty from toy extrapolation

1. **No upper bound on S from toys.** Toy solvers are exact orbit/truth-table
   enumeration; their per-attempt cost scales like q^m/m! and they already
   lose to BSGS at q=3,5. A cryptographic solver would need a different,
   algebraic q^{o(1)} elimination algorithm (sparse F4/F5/template/resultant
   tower); none was built or benchmarked. Dense Froberg C^3 is only a crude
   pessimistic proxy; structured systems could be much cheaper (or template
   preprocessing could be much worse).
2. **Crossover sensitivity to constants.** For exponent gap g=0.5−e_n, a
   factor-F error in S, κ_LP, C_ADD or C_LA shifts crossover by log2(F)/g
   bits. Per 10× / 10^3× / 10^6×: d=6 balanced LP 4.5/13.5/27 bits; d=5
   reduced 10/30/60; d=5 LP 5.6/16.7/33.3; d=6 reduced 6/18/36; d=4 LP
   8/24/48; d=3 LP 18/54/108. Tie rows (d=2 LP, d=4 reduced/plain) have no
   exponent margin: constants decide win/lose at all n.
3. **Unit constants are heuristic.** C_ADD(d)=12 d^2 F_q ops per group add
   and C_LA(d)=2d, κ_LP=1 are order-of-magnitude choices; changing
   C_ADD/C_LA moves all thresholds/crossovers (especially tie rows). In
   practice field arithmetic could use Karatsuba/normal basis (smaller
   d^2), while solver coefficients/template memory may be worse.
4. **Toy finite-size effects.** Toy q=3,5 have B_x=q (not q/2), tiny factor
   bases (≤5), sample-noise attempt counts (e.g. balanced q=5 d=3 predicted
   ~4.5 attempts, observed 8), log/exp tables O(q^d) non-scalable, and
   dense Gaussian LA O(B_x^3) toy-only. The yield/factor constants are
   asymptotic random-sum heuristics; observed toy success rates vary by 2×+
   and do not pin down constants.
5. **LP not implemented.** Double-large-prime exponents and constant κ_LP
   are standard literature heuristics, not measured in this repo; reduced
   m=d-1 LP=plain q^2 is a boundary extrapolation. Large-prime table/pool
   and cycle-finding costs are unquantified.
6. **Preprocessing/amortization omitted.** Template construction,
   curve/factor-base setup, and multi-target descent can be one-time or
   amortized, but toy runs do not measure them at any scalable size. Dense
   Froberg memory alone (log2 MB 24–45 at crossovers) is prohibitive for
   d=5/6 m=5/6.

---

## 7. What field sizes/extension degrees would be needed (conditional)

- **Asymptotic requirement:** n=q^d with d≥3 for balanced LP; d≥5 for plain
  balanced/reduced; d≥4 for balanced plain subset-opt; d=2 only tie at best.
  For standard 128/256-bit group sizes, q-bit sizes are: d=3 → 42.7/85.3;
  d=4 → 32/64; d=5 → 25.6/51.2; d=6 → 21.3/42.7. (q may itself be a prime
  field F_q; n=q^d is the extension-field group order.)
- **Dense Froberg proxy crossovers:** earliest ~130-bit group size at
  d=4 balanced plain whole/subset (q~2^{32.5}, tie exponent constant win);
  ~197 bits at d=5 balanced plain whole (q~2^{39.4}); ~199 bits at d=3
  balanced LP (q~2^{66.3}); ~231 bits at d=4 balanced LP (q~2^{57.8});
  ~262 bits at d=5 m=4 reduced (q~2^{52.3}); ~277 bits at d=6 balanced plain
  whole (q~2^{46.1}); ~296 bits at d=5 balanced LP (q~2^{59.1}); ~302 bits
  at d=6 m=5 reduced (q~2^{50.3}); ~377 bits at d=6 balanced LP (q~2^{62.8}).
- **If a hypothetical solver had small constant S:** S=10^6 F_q ops/attempt
  gives crossovers ~49 bits (d=6 LP), ~63 bits (d=5 LP), ~58 bits (d=6 plain
  whole); S=10^12 gives ~139/174/118 bits; S=10^15 gives ~183/229/148 bits
  (output §4). These are hypotheticals, not attacks.
- **Reduced vs balanced:** reduced m=d-1 has smaller solver degree/support
  and dense constant (e.g. d=6 m=5 C=230,300 vs m=6 C=2.06×10^9), so under
  large solver constants reduced crosses earlier at d=5/6; with small S the
  better LP exponent of balanced m=d wins. d=5 m=4 is the closest practical
  constant competitor; d=6 balanced LP is asymptotically best but needs the
  largest elimination constant.

---

## 8. Files and reproducibility

- `extfield_crossover_estimate.py`: stdlib-only calculator; ~0.1 s.
- `extfield_crossover_estimate_output.txt`: full tables (measured toy rows,
  exponent model, S sweep, S* ceilings, dense proxy, 128/256-bit resource
  tables, uncertainty, field-size table).
- `EXTFIELD_CROSSOVER_ESTIMATE.md`: this note.
- No existing files modified. Family-specific extension-field track only;
  no prime-field ECDLP consequence; no practical attack on standard
  prime-field curves is claimed.


## Audit corrections (`EXTFIELD_CROSSOVER_AUDIT.md`)

Qualitative conclusions verified; script rerun ~0.06-0.13s byte-identical.
Corrections:
- E1: Section 6 uncertainty columns labeled 10x/10^3x/10^6x actually use
  factors 2x/8x/64x; e.g. d=6 LP shifts should be 14.9/44.8/89.7 bits, not
  4.5/13.5/27.
- E2: subset-opt S* rows wrongly printed LA>rho; true 256-bit ceilings are
  2^9.99 (d=3), 2^68.3 (d=4), 2^79.5 (d=5), 2^85.9 (d=6).
- E3: "S>=10^15 mostly above 256 bits" false: at 10^15 only 4 of 12 winning
  options exceed 256 bits; 8 remain below.
- E4: d=4 subset-opt is n^{2/5}, not tie exponent; its 130-bit dense
  crossover matches plain-whole only because optimal FB hits q/2 cap. (Table
  line already lists n^{2/5}; summary wording fixed.)
- Minor: toy n prints q^d not actual toy curve orders; unclear S=2^53 example;
  max-vs-sum cost wording; dense-exceedance phrasing.
