# Independent audit of matroid-intersection exchange-graph fix

**Audited files:** `MATROID_INTERSECTION_AUDIT.md`,
`MATROID_INTERSECTION_FIX_NOTE.md`, `matroid_intersection_toy.py`,
`matroid_intersection_output.txt`, `RESEARCH_LOG.md` Sec. 176/178.
Only this audit file was created in the workspace; no existing workspace file
was modified.

**Bottom line:** The exchange-graph orientation bug is genuinely fixed, the
expanded self-test is valid and sensitive (0/1001 failures fixed vs 58/1001 on
the saved pre-fix routine), and the full rerun/output/scope claims check out.
I found **no remaining algorithm bug in the fix**. The negative/stopped verdict
stands. No `O(n^(1/3))` or ECDLP claim is made or supported.

---

## 1. Exchange-graph orientation and counterexample

**Verified in code.** `matroid_intersection` now uses sources `S0` addable in
`M1`, sinks `T0` addable in `M2`, with arcs

- `y(out) -> x(in)` if `I - x + y` is independent in `M2`;
- `x(in) -> y(out)` if `I - x + y` is independent in `M1`.

This is the correct standard orientation for `M1` sources / `M2` sinks: adding
`y` is already `M1`-safe, removing `x` repairs `M2` (`y -> x`), and adding the
next outside element must repair `M1` (`x -> y`). BFS finds a shortest
alternating path from `S0` to `T0`; toggling it is the standard augmentation.
The directed graph includes both directions between an outside/inside pair
when both exchanges are independent, and length-1 paths from `S0 ∩ T0` work.

**Independent counterexample check (`F_5`, `b=3`, aux 0, `p=5`, `r=3`, `N=6`):**

```
A = [[3,4,1,2,3,1],
     [2,2,2,0,1,1],
     [2,1,0,0,0,3]]
```

- Reconstructed pre-fix routine: returns `(1,2,4)`; `M_bit`-independent but
  `M_Q`-dependent (invalid).
- Fixed routine: returns `(0,3,4)`; independent in both matroids, size 3.
- Independent exhaustive rank check over all 8 masks gives exactly four common
  bases: `(0,3,4)`, `(1,3,4)`, `(1,2,5)`, `(0,3,5)` (masks `2,3,5,6`), so
  exhaustive maximum is 3. All four listed bases independently confirmed.

**Independent randomized stress (different seed/families from the script):**
720 trials, seed derived from `INDEP_AUDIT_MI_STRESS_9917`, `N in {5,6,7,8}`,
with independently implemented oracles and exhaustive subset reference:
partition×graphic 120, linear×linear 120, graphic×graphic 120,
partition×partition 120, uniform×linear 120, partition×linear 120.
Fixed routine: **720/720 passed, 0 failures**; every returned set was sorted,
duplicate-free, feasible in both matroids, and of size equal to the exhaustive
maximum. Same stress on the old routine: 48 failures (16/1/19/11/0/1 by
family), confirming the stress distinguishes the versions. No false positives
or missing feasibility/size failures were found.

## 2. Self-test validity and sensitivity

**Test structure (`mi_selftest(1000)`):**

- 1 explicit regression check on the `F_5,b=3` counterexample.
- 1000 randomized trials split 400 no-aux partition×linear, 300 aux1
  partition×linear, 200 `F_2` partition×linear, 100 linear×linear, giving
  `checked = 1 + 1000 = 1001`.
- Each trial computes `best = exhaustive_max_common_size(N, ind1, ind2)` by
  descending-size `itertools.combinations` over all `2^N` subsets using both
  oracles, then calls `matroid_intersection` and requires
  `len(I) == best and ind1(I) and ind2(I)`. Thus it checks feasibility in
  **both** matroids and exact maximum size, not just one or an internal proxy.
- The reference enumeration uses the simple explicit oracles but is not
  circular with the augmenting-path routine; it is an independent brute-force
  search. The regression check also verifies both matroid independences.

**Reproduced results using the actual saved pre-fix file:**

- Original old self-test `mi_selftest(40)` on the buggy backup: 40/40,
  mismatches 0 (seed-luck pass confirmed).
- New `mi_selftest(1000)` on saved buggy routine: **58/1001 failures**
  (explicit counterexample fails + 9/400 no-aux + 28/300 aux1 + 15/200 `F_2` +
  5/100 linear×linear = 57 randomized + 1 regression).
- New `mi_selftest(1000)` on fixed routine: **1001/1001 passed, 0 mismatches**.

## 3. Full rerun, output diff, determinism, runtime

- `python matroid_intersection_toy.py` run directly from the workspace (stdout
  captured only to temp): exit code 0, **355 lines**.
- SHA-256 matches the fix note exactly: script
  `6E5E167CC115E4AE4D662FB3E4877CF7A9B40F5E2168E141036194FA63940488`,
  output `916D7FCF1AA6CF05A053CD05AD8B021DD3B0147AB71BE3299863E088105ED213`.
  Saved pre-fix script backup also matches the old audit hash
  `1AA5303782C39D479045FA0CDD7BD7DEC55208B667C4EF1DD9E620A53F65CB74`.
- Diff vs saved prior 348-line output: only Section 2 changed (old 2 self-test
  lines replaced by 9 lines, net +7) and line 354 `elapsed_seconds`
  (`23.181` -> `25.023`). All Sections 1 and 3–10 are byte-identical; barrier
  table/statuses, all family/sweep rows, planted query/arc rows
  (`160/280/280/672`, `14/21/21/40`), random-matrix, subset/label-permutation,
  generator-change and summary counts are unchanged (56 main family runs,
  174 sweep runs with `runs_with_exact_positive=0`, 158 planted targets,
  48 fixed matrices, etc.).
- Two independent full reruns produced 355 lines each, identical to each other
  and to the committed file on all non-timing lines; only `elapsed_seconds`
  differed (`25.057`, `30.528`). Observed wall times 25.60 s and 31.41 s
  (internal `25.057`/`30.528`), close to the fix note's observed 25.341/25.023
  and 23.403/23.249; host/load-dependent, so the exact documented runtime is
  not a fixed benchmark but is plausible and the output is deterministic.
- Script diff vs saved pre-fix version confirms changes are confined to
  docstring/comment, the two swapped oracle conditions, the expanded
  `mi_selftest`, and the Section 2 printing/assert; no oracle, fixture,
  determinant-enumeration, family, barrier, or control code changed. Main
  family/barrier results remain computed by exhaustive determinant enumeration,
  independent of `matroid_intersection`.

## 4. Fix-note claim check and remaining items

All substantive fix-note claims checked above are exact: counterexample
old/new outputs, category counts 9/28/15/5, 58/1001 old vs 1001/1001 fixed,
355 vs 348 diff, determinism except elapsed, unchanged counts. The only thing
not reproduced bit-for-bit is the elapsed-time value, which the note itself
already labels host/load dependent.

No remaining bug found in the fixed routine or its test. Minor items outside
the fix scope remain as the fix note states: the prior audit's documentation
corrections (Sec. 4.2 eight nonempty-exception rows, `C_rep_minimal` cost-table
label clarification, Sec. 170 wording) were intentionally not applied to
`MATROID_INTERSECTION_OPTION.md`/`RESEARCH_LOG.md`; they do not affect the
algorithm or verdict. Optional hardening only: `matroid_intersection` has no
internal post-augmentation feasibility assert, but every self-test and
independent stress result is checked in both matroids, and none failed.

**Verdict:** fix is adequate and verified; the negative/stopped verdict on the
tested public fixed-low-degree matroid-intersection route stands, scope caveats
stand, and no `O(n^(1/3))` or ECDLP claim is supported.

**Audit file:** `MATROID_INTERSECTION_FIX_AUDIT.md`
