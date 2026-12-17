# C12-29 - Audit: bound adaptive circle reuse by a trace invariant

**Date:** 17 December 2026.  
**Task:** `CODEX_NEXT_IDEAS_12.md`, Idea 29 ("Audit - bound adaptive circle reuse by a trace invariant").  
**Predecessors used:** `C11_SPARSE_CIRCLE_OPTION.md`, `C11_SPARSE_CIRCLE_AUDIT.md`, `c11_sparse_circle_toy.py/output` (embedded 18-run measured schedule and break-even formulas). C12-20's unbounded-sign obstruction and C11-26's adaptive-branch stop decision are respected.

**Deliverables (only these three new files):**
- `C12_CIRCLE_REUSE_AUDIT_OPTION.md` (this note)
- `c12_circle_reuse_toy.py` (deterministic Python 3 standard-library script)
- `c12_circle_reuse_output.txt` (saved transcript)

**Reproduction:**
```text
python c12_circle_reuse_toy.py > c12_circle_reuse_output.txt
```
Recorded run: **118 checks passed, 0 failed**, internal runtime **3.937 s**. The script reads the `MEASURED_JSON` literal from its sibling `c11_sparse_circle_toy.py`; both files are present in the workspace and the curated research-notes repository. All exact arithmetic uses integers/rationals; no third-party dependency is used.

**Claim labels:** **PROOF/EXACT** = group, convolution-equivariance and cost formulas; **MEASURED** = 18-run C11-26 schedule data; **TOY** = synthetic q=16 vectors over Z/257Z and synthetic schedule traces. No ordinary prime-field ECDLP, practical-runtime, or O(n^(1/3)) claim is made.

---

## 0. Verdict

| Question | Result |
|---|---|
| Corrected C11-26 q=16 break-even | Reproduced: adds-only K_r*=128, Q*=2048; arithmetic K_r*=160, Q*=2560; fully charged K_r*=161.03, Q* steady=2580.65, fresh=4810.32. |
| Optimistic grouping of the 242 measured nonzero-request states by exact radius-count vector | 60 classes; largest class totals **2016 norm rows** across 8 states. This is a relaxed profile-trace upper bound, not a verified vector equivalence. |
| Does the largest profile class cross break-even? | **Adds-only cached kernels: yes, conditionally** (+3072 weighted units, 10 radii selected). Adds-only fresh kernels: no (-3072). Arithmetic: no (-1024 best nonempty; choose direct). Fully charged: no (-2304 best nonempty; choose direct; fresh -8768). |
| Per-radius aggregate | The largest 1936-row class has aggregate up to 192 requests in one radius (>161 marginal fully charged), but shared forward cost keeps every nonempty subset negative. |
| Exact verified symmetry model | On k2 for q=16 the affine norm-isometry group has 256 translations x 34 norm-preserving linear maps = 8704 permutations. Convolution equivariance and canonicalization are verified exactly. |
| Synthetic trace comparison | Reference: 8 generic vectors = 8 exact classes, gain 0, while profile-only grouping falsely shows +98808. Forced reuse: 8 distinct exact-equivalent vectors = 1 class, gain +98808 cached / +34928 fresh. One changed coefficient: 8 singleton classes, gain 0, while profile-only still shows +98808. |
| Classification cost | Exact canonicalization inspects 2,228,224 entries per vector (table 2,228,224 bytes). For 8 vectors 17.8M reads; for 242 states 539.2M reads, about **1152x** the 468,016 measured direct raw norm adds. Break-even checks already gave classification for free. |
| Stop rule | **STOP** full-charged and arithmetic reuse on the measured schedule. Retain only a conditional adds-only observation: the largest profile class could gain +3072 if its 8 actual vectors were verified equivalent and kernels were cached, but actual vectors are absent from the measured trace, fresh-kernel adds-only loses, and exact classification would cost far more than direct. |

---

## 1. Corrected break-even thresholds (q=16, N=256)

The C11-26 audit found that inverse-WHT memory had been double-charged. This audit rebuilds the cost formulas directly from the corrected counts:

- direct raw norm row: q adds + 2(q+1) reads;
- inverse radius (full): N pointwise mults, N log2 N adds, (2N+K) reads, (N + N log2 N) writes, plus K index maps and 2K batch-collection units;
- forward transform per vector: N log2 N adds, N mults, (2N + N log2 N) reads, (N + N log2 N) writes, N index maps;
- kernel setup per radius: N log2 N adds, (N + N log2 N) reads, (N + N log2 N) writes, N small ops, N index maps.

With C11-26's `full_charged` weights (`adds=1, mults=2, reads=writes=index_maps=batch_collect=small_ops=0.5`), the script obtains:

| Metric | direct/row | slope/K | fixed radius | forward | kernel | K_r* marginal / standalone / fresh | Q* steady / fresh |
|---|---:|---:|---:|---:|---:|---|---|
| adds_only | 16 | 0 | 2048 | 2048 | 2048 | 128 / 256 / 384 | 2048 / 3968 |
| arith | 16 | 0 | 2560 | 2560 | 2048 | 160 / 320 / 448 | 2560 / 4480 |
| full_charged | 33 | 2 | 4992 | 5120 | 4608 | 161.03 / 326.19 / 474.84 | 2580.65 / 4810.32 |

These match the corrected C11-26 audit numbers (`K_r* = 161.0`, `Q*_steady = 2581`). The old script formulas are not reused.

---

## 2. Measured schedule: optimistic profile-trace bound

The C11-26 embedded schedule has 18 runs, 266 evaluated content states, 254 nonzero content states, and 242 states with at least one norm request. The measured totals reproduce exactly:

- total norm requests = **29,251**;
- maximum in one state = **721** norm rows;
- global maximum per radius in one state = **63**;
- zero-vector and non-request states are excluded from transform reuse analysis, as in C11-26.

The measured data record each state's request shape `(k_r vector, row types, counts)` but **not the actual column coordinates**. Therefore a verified transform-input equivalence cannot be tested directly on these 242 states. Instead we form a **relaxed profile-trace upper bound**:

> Group all states with the exact same radius-count vector `(k_1,...,k_{q-1})`. Allow every group to share one transform and cached kernels with zero classification cost and perfect future knowledge.

This is optimistic because two states with the same `k_r` vector need not have column vectors related by any permitted symmetry. It is a valid upper bound on reuse under norm-preserving symmetry because such a symmetry preserves each norm radius; any verified reused request set has the same radius counts.

Results:

- 60 profile classes.
- Largest class: 8 states, total **2016** norm rows, profile `[23,22,20,20,20,20,20,19,18,18,14,14,12,12]`.
- Second-largest: 8 states, total 1936, profile `[24,22,22,22,22,19,18,17,16,14,12,12,12,10]`, with per-radius aggregate up to **192**.

Best nonempty transform-subset gain over direct (row post-processing and descriptor normalization cancel; kernels are free/cached in the optimistic case):

| Metric | Best profile class | Best gain (nonempty) | Fresh-kernel gain | Decision |
|---|---|---:|---:|---|
| adds_only | 8 states, 2016 rows, 10 radii | **+3072** | -3072 | Conditional opportunity only |
| arith | 8 states, 1936 rows, 5 radii | -1024 | -4096 | Direct wins |
| full_charged | 8 states, 1936 rows, 5 radii | -2304 | -8768 | Direct wins |

The 192 per-radius aggregate exceeds the 161 marginal radius threshold, but a transform still must pay the shared forward cost and kernels for every selected radius. No subset of radii in that profile class repays the fixed cost under arithmetic or fully charged weights.

**Interpretation.** Under fully charged and arithmetic accounting, even a free, maximally optimistic classification of the measured profile traces misses break-even. The stop rule is triggered. The adds-only cached-kernel row is retained only as a conditional observation, not a saving: it requires all 8 actual column vectors to be equivalent, cached kernels, and a cost metric that ignores pointwise multiplications and memory traffic; the fresh-kernel variant is already negative.

---

## 3. Exact symmetry group and trace invariant (TOY)

To test what "verified permutations and scalar factors" can mean beyond profile shapes, the script constructs k2 = F_256 for q=16 explicitly and enumerates affine maps

\[
  \sigma(x)=L(x)+t,\qquad t\in k_2,
\]

where L runs over the norm-preserving linear maps: multiplication by a norm-one element times optional Frobenius. Exact checks give:

- norm-one group size q+1 = 17;
- linear norm-isometry group size 2(q+1) = 34, each map a permutation of the 256 elements preserving N(x);
- affine group size 256 x 34 = **8704** distinct permutations.

For a column vector p on k2, define the transformed input `p'(x) = s p(sigma(x))` with s != 0 in Z/257Z. The script verifies, for 3 maps x 4 radii x 3 centers, the exact convolution-equivariance identity

\[
  C'_r(a) = s\,C_r(L(a)+t),
\]

so one transform can serve p' up to a verified output row permutation and scalar. The scalar factor changes every output by s and can be undone/absorbed after reading.

For grouping, a cheap necessary invariant is the **power-sum trace signature**: find the smallest k >= 1 with `P_k = sum_i v_i^k != 0 (mod 257)`, then take the sorted multiset of `v_i^k / P_k` (plus zero count). Under v -> s v and any permutation, this is exactly invariant. The exact canonical form is the lexicographically minimum scalar-normalized vector over all 8704 affine permutations. Tests:

- trace signature invariant on 4/4 random symmetric copies;
- exact canonical form invariant on 4/4 copies;
- one changed coefficient changes both trace signature and exact class.

The trace signature is necessary, not sufficient; e.g. generic vectors can share a signature without being related by the group. It is used only for reporting and bucketing, while the exact class uses the canonical form.

---

## 4. Synthetic schedule traces: reference, forced reuse, changed coefficient

All three traces use 8 states with the worst measured request profile (`K_r = [58,56,56,55,55,54,54,52,48,48,46,44,38,30,27]`, total 721; 8-state aggregate 5768 rows). Full-charged gains use corrected costs and free cached kernels unless stated.

| Trace | Exact classes | Trace signatures | Exact-class total gain (cached / fresh) | Profile-only gain |
|---|---:|---:|---:|---:|
| Reference: 8 independent random vectors | 8 singleton | 8 | 0 / 0 | +98808 (false positive) |
| Forced reuse: 8 distinct affine-symmetric copies | 1 class of 8 | 1 | **+98808 / +34928** | +98808 |
| One changed coefficient in 7 copies | 8 singleton | 8 | 0 / 0 | +98808 (false positive) |

Forced-reuse detail: direct cost = 190,344; selecting all 15 radii yields +98,808 cached-kernel gain and +34,928 fresh-kernel gain. The one-coefficient control confirms that an arbitrarily small perturbation destroys the exact class and removes the gain even though the profile trace is unchanged. Thus bundle/profile reuse without vector verification would overstate savings by ~98.8k weighted units in this synthetic trace.

---

## 5. Charges and resource accounting

Even though Section 2 grants classification for free, the actual costs are:

| Item | Cost |
|---|---|
| Affine group table construction | 8704 x 256 = 2,228,224 byte entries; table 2,228,224 bytes (~2.23 MB) |
| Exact canonicalization per vector | 8704 permutations x 256 entries = 2,228,224 entry reads plus scalar inverses |
| 8-vector synthetic trace | 17,825,792 entry reads |
| Naive classification of 242 measured states | 539,230,208 entry reads, ~**1152x** the 468,016 measured direct raw norm adds (29251 rows x 16) |
| Transform cache per reusable class | spectrum 256 words + global kernel table 3840 words; full stored outputs 15 x 256 = 3840 words, or 721 requested rows for the worst profile |
| Invalidation | any one-coefficient change changes trace signature and exact class (verified); per-state canonicalization must be repeated after updates |
| Permutation verification | 34 linear maps x 256 norm checks; 8704 distinct affine maps checked |
| Output permutation / row remapping | 1 row index map per requested norm circle, already counted in the C11-26 `slope` term; scalar factor can be folded into row post-processing |

For small q the group enumeration is feasible; at larger q the norm-one group has q+1 elements and the affine group has q^2(q+1) maps, so naive canonicalization is cubic in q. A hash could reject most non-symmetric pairs cheaply, but it cannot certify equivalence; exact verification still has to be paid whenever a candidate matches. The measured-schedule STOP decision does not depend on this cost because classification was free there.

---

## 6. Limitations and stopping judgment

1. The measured C11-26 schedule records request shapes, not actual column coordinates. Section 2 is therefore an **optimistic relaxed upper bound**, not a verified exact-equivalence audit of the 242 measured vectors.
2. The exact symmetry test is a q=16 toy over Z/257Z; it is not an ECDLP group or cryptographic-scale experiment.
3. The adds-only cached-kernel class at 2016 rows is the sole nonnegative result. It is 32 rows below the 2048 adds-only threshold in class total, yet a subset of 10 radii gains +3072 because per-radius aggregates exceed 128; this gain is wiped out by fresh kernel setup (-3072) and by arithmetic/full-charged accounting.
4. Under the standard fully charged model, the best measured profile class is negative by 2304 units even with free classification, free cached kernels and perfect future knowledge. The synthetic forced-reuse trace shows that actual repeated symmetric vectors could cross break-even, but measured updates/coefficients do not supply that recurrence and one changed coefficient destroys it.
5. **Stopping rule verdict:** STOP pursuing adaptive transform reuse under arithmetic or fully charged accounting. Retain only the conditional adds-only observation and the exact symmetry/trace test as a diagnostic. No ordinary prime-field improvement, practical ECDLP attack, or asymptotic claim follows.
