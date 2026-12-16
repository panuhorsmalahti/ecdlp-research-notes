# Independent audit: `INTEGER_AUGMENTATION_OPTION.md` (Codex6 Priority 6)

**Audit date:** 16 December 2026  
**Audited deliverables:** `INTEGER_AUGMENTATION_OPTION.md`, `integer_augmentation_toy.py`, `integer_augmentation_output.txt`, and `RESEARCH_LOG.md` Sec. 204.  
**Scope:** independent formalization/proof check, exact integer re-execution, comparison of all substantive values, and scrutiny of caveats/cost/stopping claims. Only this audit file was created; no existing file was modified. No `O(n^(1/3))` or ECDLP claim is made or supported.

---

## 1. Bottom line

**The negative/stopped verdict stands for the tested finite-scope study, subject to the corrections below.** The arithmetic is exact, the stored output reproduces completely, the Graver-enumeration algorithm and certified-completeness arguments are mathematically sound, and all headline counts/outcomes check out. The corrections below are wording, accounting, and one printed-output threshold error plus one complexity-accounting error; none changes a computed result or reverses the stop.

The study does **not** prove an asymptotic lower bound, a universal impossibility theorem, or that the certified large-coefficient Graver elements are required for augmentation from any tested bounded start. The stop is supported by the finite-family evidence (exponential-size Graver coefficients in the constant-modular-multiplication family, exponential/million-scale enumeration even at toy size, and short-support failures/local minima), not by a proven reduction or asymptotic theorem.

---

## 2. Re-execution and output comparison

- Ran `python integer_augmentation_toy.py` with stdout redirected to an approved temporary file outside the workspace.
- **Exit code 0; wall time 24.50 s; internal `RUNTIME_INTERNAL_SEC=23.990`** (stored run `24.870`). Under the 2-minute budget.
- **Both outputs have 865 lines; exactly 1 line differs** (the runtime line). All **864 non-timing lines are identical**.
- Verified substantive values from the stored/re-run output:
  - self-test 300 random tiny boxes, 0 mismatches;
  - 1,898 enumerated oriented moves, all `A g=0`, all in `±` pairs;
  - 504 starts, all box-slack equations and `sum(a+b)=V(z)` verified;
  - 21 fixtures and all table counts checked against the report table;
  - 7 certified-complete fixtures (`ADD1`, `ADD1_UNSAT`, `GATE_EQ`, `CMUL_k2`, `CMUL_k3`, `NET4`, `NET5`);
  - `ADD1/ADD1_UNSAT/GATE_EQ/CMUL_k2/CMUL_k3/NET4/NET5` all 24/24 reaching `V*`;
  - `ADD2/ADD3` cutoffs `20/24,20/24,24/24` and `7/24,12/24,19/24,24/24`; connectivity of `ADD3` bounded solutions already `1C` at support `<=2` while starts remain stuck;
  - `MUL2`: 0 moves at support `<=2`, 10/24 at `<=3` and `<=4`, **23/24 full L6 with 1 stuck at V=2**, explicit kernel path support 11/l1 11;
  - `MULRED2`: 0/24, 14/24, 15/24, 24/24 at full L7, with 3 bounded solutions in 2 components under that partial move set;
  - `SCALAR_b3_n7`: 5/24, 20/24, 20/24, 24/24; `SCALAR_b4_n11`: 7/24, 21/24, 21/24, 24/24 with 2 components under L8; `SCALAR_b3_n7_g5`: **18/24 (6 stuck at V=1)** at full L8, explicit paths support 5/l1 10 and support 7/l1 14;
  - `NET4` support `<=2`: 11/24, 16 components on 69 solutions; `NET5`: 0/24, 70 isolated solutions; both 24/24 and connected from support `<=3`;
  - random controls at full L6: 24/24 and connected, with failures at short support (`RAND_M2_N6` 6/24 at `<=2`; `RAND_M3_N6` 6/24 at `<=2`, 13/24 at `<=3`; `RAND_CIRC` 12/24 at `<=2`, 23/24 at `<=3`, connected only at `<=4`);
  - candidate totals: 5,064,792 (`MUL2`), 4,673,344 (`SCALAR_b4_n11`), 3,800,304 (`MULRED2`), 2,908,410 (`CMUL_k3`); per-fixture sum 18,870,794;
  - certified family values `6,12,24,48` with l1 `7,13,25,49`; full `CMUL_k2/k3` oriented bases 42/114 (max l1 11/17);
  - widths: ADD common `l1<=5` 18/96/138; CMUL common `l1<=6` 24/48/74/90; scalar common `l1<=4` 22/10/2/12; per-fixture L8 68/88/44/38.
- Independently re-enumerated `SCALAR_b3_n7` at L5/L6/L8: 10/16/88 oriented moves, confirming the report's "10 at L5, 16 at L6, 88 at L8" (L5 is not printed in the stored output, which prints L4=10 and L8=88).

---

## 3. Verified formalization and proofs

1. **Formulation and slacks.** `A z=b_Q, l<=z<=u`; `F_Q=z^0+ker_Z(A)`; box violation `V(z)=sum(max(0,l_i-z_i)+max(0,z_i-u_i))` is separable convex integer-valued; zero iff bounded feasible. The stated box-slack formulas satisfy `z_i-p_i+a_i=l_i`, `z_i+q_i-b_i=u_i`, nonnegativity, and `sum(a_i+b_i)=V(z)`. All starts lie in the fibre by construction, so equality slacks are zero. `ADD1_UNSAT` has exact `V*=1`: `(0,1,1,0)` is a fibre point at violation 1, while the box point `(1,1,1,0)` is not in the fibre.
2. **Graver definitions and augmentation theorem.** Conformal order, central symmetry, finite Graver basis, and local-minimum definition match the standard theory. The separable-convex augmentation claim for the full Graver basis is correct: if `V(z)` is not globally minimal, some `g in G(A)` gives `V(z+g)<V(z)` (conformal decomposition plus discrete convexity), so local minima under full `G(A)` are global. Testing all `alpha>=1` is stronger than needed. `best_step_for_move`'s breakpoint candidate set is exact for integer convex piecewise-linear `V` along a ray: floor/floor+1 of every bound-crossing plus `alpha=1` covers all integer minima. The self-test is genuine (it checks values, with brute force bounded at `alpha<=60`, sufficient for the tiny boxes used).
3. **Bounded-`l1` enumeration.** Supports, positive compositions and signs enumerate exactly all nonzero integer vectors with `||g||_1<=L`; the printed candidate counts are the actual scanned counts. Sorting by `l1` and filtering against previously kept minimal vectors is exact: any conformal dominator is a nonzero kernel vector of strictly smaller `l1`, and a minimal dominator is already kept. No false completeness is claimed for truncated rows.
4. **Universal bound and completeness.** The classical bound `||g||_1 <= (2mΔ+1)^m` is valid and is applied correctly: `m=1` gives `2Δ+1` (L=5 for `[1,1,-1,-2]`, L=13/25 for `CMUL_k2/k3`), certifying those rows. For directed network node-arc incidence matrices, kernel vectors are circulations and the conformally minimal nonzero ones are simple directed cycles with coefficients `±1` and support/l1 at most the number of nodes; L=5 covers `NET4` (4 nodes) and `NET5` (5 nodes). Thus the seven certified-complete rows are correctly marked.
5. **Large-coefficient family.** For `CMUL_k`, `g` with `g_{x_{k-1}}=1`, `g_r=3*2^{k-1}` (others zero) satisfies `A g=0`. Any nonzero kernel vector `h <=_c g` is supported on `{x_{k-1},r}`; the equation forces `h_r=3*2^{k-1}h_x`, and a singleton support is impossible because every column is nonzero. Hence `g` is conformally minimal. Values `6,12,24,48` and l1 `7,13,25,49` are correct. The claims that `CMUL_k2/k3` complete bases contain these (`max|coef|` 6/12, l1 13 in k3 histogram) are correct.
6. **Encodings.** Ripple-carry rows, `GATE_EQ`/`GATE_INEQ` (same three projected AND assignments, 2 vs 3 solutions with pins), `MUL2` (unique Boolean extension per input pair; 19 binary variables; two product-6 preimages), `MULRED2` (q in [0,1], r pinned 1; three preimages), `CMUL_k`, and the cyclic `Z_n` double-and-add scalar circuit all match their descriptions. The scalar circuit is correctly labelled a cyclic-group index encoding, not bit-level field arithmetic. Network and random fixtures are exact bounded-fibre enumerations. The LP/complementarity distinction is structural and matches the prior complementarity study (gadget matrices fail P/PD/monotone/positive-triangular; Lemke stops trivially or on a ray; no LP/LCP solver is run here).
7. **Caveats that are present and correct.** Tiny sizes `m<=8,N<=19`; partial cutoffs marked; stuck on PARTIAL rows is cutoff-limited; scalar circuit is not a field-arithmetic circuit; local-min verification is sampled (greedy endpoints plus sampled solution+large-move perturbations), not an exhaustive classification of fibre points; random controls are seeded comparisons; no LP/complementarity solve; no `O(n^(1/3))`/ECDLP claim. All headline success/stuck/connectivity numbers and the connectivity table match the output.

---

## 4. Corrections needed

### 4.1 Concrete output / math / accounting errors

1. **Wrong cutoff threshold in output [2] and script (printed text error).** Output line 174 / script line 1067 says the certified family lies outside the common `l1<=6` cutoff **"for k>=3"**. For `k=2`, `3*2^{k-1}=6` gives `l1=7`, which is also outside `l1<=6`. The text should say **for all k=2..5 shown (already k=2, l1=7)**. (The report's Sec. 3.2 table of verified values is correct.)
2. **"Exponential bit-length coefficients" is the wrong description.** Option lines 279-280 ("needs exponential bit-length coefficients") and line 387 ("coefficient bit lengths can grow exponentially (`CMUL` 3*2^{k-1})") are incorrect. The coefficient **magnitude** is `3*2^{k-1}` (exponential in `k`), while its **bit length is `Theta(k)`** (polynomial in `k`; output line 1309 already says `bit length O(k)`). The blow-up relevant to enumeration is that the cutoff/value `L>=3*2^{k-1}+1` itself is exponential in `k`, not that individual coefficient bit-lengths are exponential. Option line 398 ("`O(2^k)` coefficients") should also explicitly say coefficient magnitude, not bit-length. Reword accordingly in the report and log if repeated.
3. **`C_S` complexity is understated by a factor of `N` for the implementation.** Option lines 392-395 and output lines 1310-1311 claim `O(M*N)` per augmentation step and `O(A*M*N)` per start. In `best_step_for_move`, there are `O(N)` candidate `alpha` values, and for each the code recomputes `V(z+alpha g)` from scratch in `O(N)` operations, so one move costs `O(N^2)` (plus sorting `O(N log N)`), one greedy step over `M` moves costs `O(M N^2)`, and a start costs `O(A M N^2)` exact integer operations (before coefficient bit complexity). A sweep maintaining violation incrementally could achieve better, but that is not the code as written. Correct the ledger; `C_M` still dominates in the observed runs, so the conclusion is unchanged.
4. **`C_M` candidate formula is ambiguously/incompletely written.** Option line 384 and output line 1307 write `sum_{s<=L} C(N,s) C(l-1,s-1) 2^s` without defining the outer sum over `ell` or the symbol `l`. The exact count is `sum_{s=1}^{min(N,L)} C(N,s) [sum_{ell=s}^{L} C(ell-1,s-1)] 2^s = sum_s C(N,s) C(L,s) 2^s`. Also, each candidate check performs up to `m*s` row-dot operations (and sorting/conformal filtering adds `O(K log K)`/comparison work), so the candidate count is the number of vectors scanned, not the full operation count. The exponential-in-`N,L` conclusion stands.
5. **Complete-basis list omits `ADD1_UNSAT`.** Option caveat line 431-432 says `ADD1/GATE_EQ/CMUL_k2/CMUL_k3/NET4/NET5` have complete certified bases and "all other rows" are partial. `ADD1_UNSAT` has the same matrix/`L=5` and is certified complete in the table, Sec. 3.3, and code (`plan`); it must be included in the complete list. Section 2 line 215 similarly mnemonically lists `ADD1/GATE_EQ` but omits `ADD1_UNSAT`.

### 4.2 Caveats and stopping-rule overclaims

6. **"Full L6/L7/L8" means full *enumerated* set at cutoff L, not the full Graver basis** on partial rows. Option Sec. 3.3 usually says "partial move set", but phrases like "24/24 at full L7" and especially `RESEARCH_LOG.md` line 5588 ("MULRED2 all starts reach target full L7 yet 3 solutions in2 components") can be misread as a contradiction of full-Graver connectivity. Add "under the partial L7 enumerated move set" to the log and use "all enumerated moves (l1<=L)" instead of bare "full L..." where not complete.
7. **On PARTIAL rows, the support-`<=s` sets are additionally `l1`-truncated.** The report defines `M_s={g in enumerated G(A): support(g)<=s}` (line 146-148), which is precise, but section labels `[support<=s]` and connectivity claims should make clear that for partial rows these are `{G(A) elements with l1<=L and support<=s}`, not all Graver elements of support `<=s`. For example, the certified support-2 family elements of `CMUL_k4/k5` (l1 25/49) are excluded from the L9 support-`<=2` sets. This reinforces, rather than removes, the cutoff caveat; complete rows (`CMUL_k2/k3` etc.) are exact support-truncations.
8. **Stopping-rule trigger (i) is overstated as written.** Option line 414 says "exact examples require increasingly large conformal moves" citing the `3*2^{k-1}` family. What is proved is that `G(A)` **contains** certified conformally minimal moves with exponentially growing coefficient magnitude; it is not proved that any augmentation from the tested bounded/fibre starts requires them (indeed all tested `CMUL_k4/k5` starts reach the target using enumerated support `<=4` moves, and the stuck `CMUL_k3` escapes are support 3-4 small-coefficient moves). Reword trigger (i) as "the Graver basis itself contains certified moves with exponentially growing coefficient magnitude / cutoff requirement" and explicitly note no augmentation lower bound is proved.
9. **Monotonicity claim in Sec. 3.4 is too broad.** Option lines 365-366 say "move counts/support/coefficients increase with bit width". Counterexamples in the same output: scalar common `l1<=4` counts are `22/10/2/12` (b3 < b2; g5 =2); per-fixture L8 scalar counts are `68/88/44/38` (b4 < b3) with max coefficient `4/7/7/4`; ADD common max support is `3/5/5`; the `g=5` generator reduces counts (10->2, 88->44) and worsens success. Reword as "tend to grow in the selected sequences, but not monotonically; the generator variant changes the basis and lowers counts." The report's own disclaimer that this is evidence, not an asymptotic proof, is appropriate.
10. **Selection-equivalence claim is informal.** Option lines 402-411 ("choosing it requires information equivalent to solving the inverse fibre") is not established by a proof or reduction; the tested unique-witness fixtures only show that improving moves are fibre-dependent and that target-independent move generation does not identify an improving move. Soften to "in these examples the improving move depends on the hidden fibre/scalar; no formal equivalence or lower bound is proved." This matters to trigger (iii): trigger (iii) is heuristic evidence, not a theorem.
11. **Minor wording/provenance points.**
    - Option line 431/section 2 omission already noted; code comment line 972 ("k>=3 partial cutoff") is stale because `CMUL_k3` is marked complete at L=25 in `plan`.
    - The local-min caveat says verification "covers the sampled starts plus sampled ... perturbations"; operationally `local_minima_verified` counts distinct greedy stuck endpoints plus sampled perturbation probes that fail `is_local_min`, not every start itself. Clarify "greedy endpoints from sampled starts plus sampled probes" and that counts are unique probe points.
    - Network/random fixtures have no wrong-target forward table points (their table consists entirely of bounded solutions); their 24 starts are solution perturbations only. The general sentence describing starts as wrong-target forward points and perturbations is accurate for arithmetic fixtures but should note this for network/random controls.
    - "Random controls have larger coefficients/support" is not uniformly true versus arithmetic fixtures (e.g., `RAND_M3_N6` max coef 2/support 5 vs `CMUL_k3` max coef 12); it is true relative to the `±1` network controls. Clarify the comparison.
    - `RESEARCH_LOG.md` Sec. 204 should be updated for: the `ADD1_UNSAT` completeness caveat (log already lists it among complete, good), the partial-L7 qualifier for `MULRED2` connectivity, and "bit-length" wording if repeated (the log currently says "max|coef|=3*2^{k-1}" which is fine).

---

## 5. Verdict and stopping-rule assessment

**The negative/stopped verdict stands** as a finite-scope stop of this specific Priority-6 direction, with the corrections above. Verified support:

- Exact complete Graver bases exist and augment to `V*` on every start for the seven certified-complete fixtures; short-support subsets fail on some of these exact cases (`CMUL_k2/k3`, `GATE_EQ`, `NET4/NET5`), showing genuine support-limited local minima, not step-size artifacts.
- The `CMUL_k` family gives a rigorous certified family of conformally minimal kernel moves with coefficient magnitude `3*2^{k-1}` and `l1=3*2^{k-1}+1`, forcing the universal cutoff `L` (and hence exact enumeration cost) to grow exponentially in `k` for that family.
- Exact bounded-`l1` enumeration is already at millions of candidate vectors and ~25 s total at `m<=8,N<=19`; complete bases are limited to tiny one-row cases and the easy TU network controls. No compact implicit move generator that finds improving moves without embedded fibre/target search is exhibited.
- Partial rows show stuck points, non-global local minima, and connectivity lag (including `ADD3` connected bounded solutions yet trapped starts, and `MULRED2` 2 components under the partial L7 set), but these are explicitly cutoff-limited observations, not failures of full-Graver augmentation.

The stop should **not** be read as proving an asymptotic lower bound, an impossibility of compact generators, or a reduction from inverse arithmetic; the report's own caveats mostly say this, and the corrections above align the remaining overstatements with the finite evidence. No `O(n^(1/3))` or ECDLP claim is present or supported.

---

**Audit file path:** `INTEGER_AUGMENTATION_AUDIT.md`
