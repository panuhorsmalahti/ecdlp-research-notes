# Matroid-intersection exchange-graph orientation fix note

**Date:** 16 Dec 2026
**Scope:** fixes the exchange-graph orientation bug identified in
`MATROID_INTERSECTION_AUDIT.md` (see also `RESEARCH_LOG.md` Sec. 176).
Only `matroid_intersection_toy.py` and `matroid_intersection_output.txt` were
modified; this note was created. `MATROID_INTERSECTION_OPTION.md` and
`RESEARCH_LOG.md` were not modified (file-scope restriction), so the minor
wording/count corrections noted in the audit remain for a separate pass.

**Verdict:** the negative / stopped verdict stands, and all scope/caveats in
`MATROID_INTERSECTION_OPTION.md` and the audit stand. No `O(n^(1/3))` or ECDLP
claim is made.

---

## 1. Bug reproduced and exact swapped roles

**Before fix**, `matroid_intersection` used:

- sources `S0`: elements addable to `I` in `M1`;
- sinks `T0`: elements addable to `I` in `M2`;
- exchange graph arcs:
  - `y(out) -> x(in)` if `I - x + y` is independent in **`M1`**;
  - `x(in) -> y(out)` if `I - x + y` is independent in **`M2`**.

That is the opposite arc-to-oracle association for the chosen source/sink
roles. The standard augmenting-path exchange digraph with `M1` sources and
`M2` sinks needs:

- `y(out) -> x(in)` if `I - x + y` is independent in **`M2`**;
- `x(in) -> y(out)` if `I - x + y` is independent in **`M1`**.

Equivalently, one could keep the old arcs and swap the source/sink roles
(traverse from `M2`-addable to `M1`-addable); the chosen minimal fix swaps the
two oracle conditions in the arc construction and leaves `S0`/`T0` unchanged.

**Pre-fix reproduction** (exactly the audit counterexample: `F_5`, `b=3`,
aux 0, `p=5`, `r=3`, `N=6`):

```
A = [[3, 4, 1, 2, 3, 1],
     [2, 2, 2, 0, 1, 1],
     [2, 1, 0, 0, 0, 3]]   over F_5
```

With `ind1 = make_partition_oracle(3,0)` and `ind2 = make_linear_oracle(A,5)`,
the buggy routine returned `(1, 2, 4)`: `ind1((1,2,4)) = True` but
`ind2((1,2,4)) = False` (dependent columns in `M_Q`). Exhaustive search finds
maximum common independent size `3`, e.g. `(0,3,4)`, `(0,3,5)`, `(1,2,5)`,
`(1,3,4)`.

**After fix**, the same call returns `(0, 3, 4)`, with `ind1=True`,
`ind2=True`, and size `3` equal to the exhaustive maximum.

**Minimal code change:** in `matroid_intersection`, swapped `if o1(I2)` /
`if o2(I2)` on the two arc additions (`y -> x` now tests `o2`, `x -> y` now
tests `o1`) and corrected the explanatory comment. No changes to oracles,
fixtures, determinant enumeration, families, barriers, or controls.

---

## 2. Regression and independent stress evidence

The old `mi_selftest(40)` with seed `1234567` (which passed 40/40 on the buggy
code by seed luck) was replaced by `mi_selftest(1000)` with:

1. an **explicit regression check** on the `F_5,b=3` counterexample, checking
   returned-set feasibility in both matroids and exact size against exhaustive
   search;
2. **independent deterministic randomized stress** using a new seed derived
   from `SHA-256(SEED_TAG + "|mi_selftest_stress_v2")` (not the old seed
   `1234567`), comparing each `matroid_intersection` result's feasibility in
   both matroids and exact maximum common-independent-set size against
   exhaustive subset search over all `2^N` subsets.

Every randomized trial is checked for both feasibility and optimum size.

**Fixed implementation (committed output):**

| test | trials | passed | mismatches |
|---|---:|---:|---:|
| explicit `F_5,b=3` counterexample regression | 1 | 1 | 0 |
| `partition_x_linear_noaux` (`b in {2,3,4}`, `p in {2,3,5,7,11}`, `r in {b,b+1}`) | 400 | 400 | 0 |
| `partition_x_linear_aux1` (`b in {2,3}`, `p in {2,3,5,7,11}`) | 300 | 300 | 0 |
| `partition_x_linear_F2` (`b in {2,3,4}`, `p=2`) | 200 | 200 | 0 |
| `linear_x_linear` (`N in {4,5,6}`, `p in {2,3,5,7}`) | 100 | 100 | 0 |
| **total (regression + randomized stress)** | **1001** | **1001** | **0** |

Randomized stress alone: **1000/1000 passed, 0 mismatches**; combined with
the explicit regression: **1001/1001 checked, 0 mismatches**.

**Same new test run against the saved pre-fix buggy routine** (independent
verification that the test is not underpowered): counterexample failed (returns
`(1,2,4)`, `M_Q`-dependent) and randomized stress had **57/1000 mismatches**
(`noaux` 9/400, `aux1` 28/300, `F2` 15/200, `linear_x_linear` 5/100), total
**58/1001 failures**. Thus no false "40/40 lucky seed" pass remains.

---

## 3. Full deterministic rerun and output diffs

**Command:** `python matroid_intersection_toy.py` (Python 3.13.14, Windows).
Exit code `0`; assertions all passed.

**Runtime observed on this run:** captured run external wall `25.341 s`
(internal `elapsed_seconds=25.023`); an immediate second determinism run took
`23.403 s` wall (`elapsed_seconds=23.249`). For context, the original study
documented `23.342 s` external / `23.181 s` internal, and the audit observed
`50.897 s` external / `50.161 s` internal on its machine; runtime is
host/load dependent. The captured output file records the first run's
`elapsed_seconds=25.023`.

**Determinism:** the second full rerun produced identical output on all
non-timing lines (355/355 lines match ignoring the single `elapsed_seconds=`
line).

**Output diff before vs after fix:**
- Before: 348 lines. After: 355 lines (+7 lines, all in Section 2
  self-test: explicit counterexample line, stress summary line, 4 category
  lines, and expanded parenthetical/description lines).
- The **only** other changed line is `elapsed_seconds` (from `23.181` in the
  old output file to `25.023` in the regenerated file).
- **No changes** to any fixture, barrier table, function-space dimension
  check, sharpness diagnostic, planted-control sample rows (query counts
  `160/280/280/672` and max exchange arcs `14/21/21/40` unchanged), public
  family table, sweep lines, random-matrix controls, subset/label-permutation
  controls, generator-change lines, cost table, or summary counts.
- All main counts and conclusions remain unchanged: 56 main public family runs
  (40 `F_p` + 16 small-field) with identical exact/unique/nonempty/singleton/
  maxzero/barrier values; 174 sweep runs with `runs_with_exact_positive=0`;
  24 generator-rebuilt + 12 transplant controls; 158 planted targets all
  correct; 48 fixed random matrices unchanged; 120 subset trials and 100
  label-permutation trials unchanged; barrier-allowed `T101` `poly5/proj6`
  exact/unique/singleton all `0`; `T11 lin_F2` collision artifact unchanged
  (exact=1, unique=3, 4/10 distinct evaluation vectors, 8 colliding pairs);
  barrier table statuses and zero-count assertions unchanged. Main
  family/barrier results are computed by exhaustive determinant enumeration,
  independent of the matroid-intersection helper.

Self-test improvement: Section 2 now reports explicit regression pass=True and
1000/1000 randomized stress pass (1001/1001 total checks, 0 mismatches),
instead of the old underpowered 40/40 seed-lucky result.

---

## 4. File list and hashes

- Modified: `matroid_intersection_toy.py`
  (SHA-256 `6E5E167CC115E4AE4D662FB3E4877CF7A9B40F5E2168E141036194FA63940488`)
- Modified: `matroid_intersection_output.txt`
  (SHA-256 `916D7FCF1AA6CF05A053CD05AD8B021DD3B0147AB71BE3299863E088105ED213`)
- Created: `MATROID_INTERSECTION_FIX_NOTE.md` (this note)
- Not modified: all other existing workspace files, including
  `MATROID_INTERSECTION_OPTION.md`, `MATROID_INTERSECTION_AUDIT.md`, and
  `RESEARCH_LOG.md`.

**Negative/stopped verdict and all scope/caveats stand** (tested public
fixed-low-degree families; succinct high-degree arithmetic-circuit /
Boolean-coordinate / finite-state families remain untested/open; barrier
results are finite deterministic public draws where allowed). **No
`O(n^(1/3))` or ECDLP claim is made or supported.**
