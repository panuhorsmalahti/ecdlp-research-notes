# Independent adversarial audit — `M5_EXT6_TOY.md`

**Verdict: PASS WITH MINOR CORRECTIONS.** The core mathematics, fixtures, exact
S_6/point-sum equivalence, end-to-end DLP runs, MITM reference, monomial stats,
and scope/attribution are sound and reproducible. Two documentation statements
need correction (Macaulay ratio at D=8; ">=q^5 coefficients" claim), one wording
contradiction should be fixed ("dense Wiedemann"), and the BSGS baseline needs an
important disclosure (q=5 hit early only because alpha=34). No blocking error, no
hidden prime-field claim, and no unjustified practical-speedup claim was found.

## Method and rerun scope

Read-only audit; no existing file was modified. Checks were run on Python 3 with
sympy. Full `m5_ext6_toy.py` was **not** rerun end-to-end because its own capture
already takes 51.50 s (24 s of which is the q=5 F4 timeout). Instead all cheap
parts were rerun, including full truth-table and MITM runs at q=3 and q=5
(~11 s total), plus the q=3 F4 solve (~15 s). The q=5 F4 timeout row was not
rerun (reason: ~24 s against the 60 s audit budget); its input data were checked
and its output is consistent with the code.

## Verified

### Fixtures and exact S_6
- Both modpolys are monic and irreducible over F_q (q=3,5); `setup_curve` passes.
- A,B are **not** in F_q (base-q digits nonconstant): q=3 A=250, B=669; q=5
  A=7903, B=12750.
- n=757 and n=15619 are prime (sympy and `ext6.is_prime`), and
  `count_points(F,A,B)==n` in both cases.
- All x in F_q have nonzero square RHS: `Bx=3, |F|=6, xs=[0,1,2]` and
  `Bx=5, |F|=10, xs=[0..4]`; no factor-base filter is hidden.
- Rerun validation: resultant-by-Euclid vs Sylvester **30/30** at both q;
  5-sum S_6=0 **16/16** and random wrong x_R gives S_6!=0 **16/16** at both q.
- Field-table tracemalloc peaks reproduced: 133.6 KB (q=3), 3166.2 KB (q=5),
  vs reported 133.8 / 3169.5 KB (run/machine variance).
- Curve-search numbers (55 tries/0.08 s; 317 tries/23.04 s) are hardcoded
  constants from an external/earlier search; not independently reproduced here.
  Also, q=5 total_time excludes that 23.04 s one-time search (see caveats).

### End-to-end truth-table and MITM runs
Reran `run_m5_truth_instance` and `run_m5_mitm_instance` at q=3 and q=5, wrapping
the solvers to inspect per-attempt data and global relation keys. All counts
matched the capture exactly:

| check | q=3 | q=5 |
|---|---:|---:|
| truth attempts / relation-producing attempts / failed | 11 / 4 / 7 | 75 / 6 / 69 |
| truth relations (verified, globally distinct) | 8 | 9 |
| ordered x-tuple solutions (sum over attempts) | 135 | 280 |
| ordered sign witnesses / spurious / verification failures | 320 / 0 / 0 | 280 / 0 / 0 |
| tuples tested | 2,673 | 234,375 |
| Fcache entries | 27 | 125 |
| LA matrix / calls / rank | (8,4) / 3 / 4 | (9,6) / 2 / 6 |
| recovered alpha = true alpha | 735 = 735 | 34 = 34 |
| MITM triple entries / x-keys | 47 / 22 | 195 / 90 |
| MITM pair scans per attempt / total scans | 21 / 231 | 55 / 4,125 |
| MITM lookup hits / validated raw hits | 118 / 59 | 176 / 88 |
| MITM relations / LA rank | 8 / 4 | 9 / 6 |
| truth set == MITM set; alpha equal; both verified | True | True |

- Per-attempt solution counts: q=3 `[60,45,10,20]` on 4 of 11 attempts; q=5
  `[20,60,30,40,50,80]` on 6 of 75 attempts. All are multiples of 5/10, as
  expected from S_6 symmetry. No spurious x-tuples at any attempt.
- Global deduplication check: no relation key repeats across attempts in either
  solver; truth and MITM produce the identical canonical signed relation sets.
- Digit-stage sums reproduce the reported averages exactly:
  q=3 `[82.73,40.45(pre-fix; corrected 40.73),25.09,13.18,12.27,12.27]`, q=5
  `[605.05,125.33,29.16,7.68,4.13,3.73]`; the last stage equals the average
  x-tuple solution count.
- `lookup_hits = 2 * raw_hits` is expected, not a bug: the x-key table cannot
  distinguish T from -T, and orientation verification filters the losing sign.
- Independent group-law brute force (without S_6) on the `reduced_system_for_target`
  targets confirmed 45 (q=3) and 120 (q=5) unique x-tuples with a signed ordered
  5-sum equal to +-R; zero coefficients of the interpolated reduced polynomials
  reproduced the truth-table components on 50/50 random tuples in each case.
- DLP checks are genuine: `[alpha]G=Q` and `alpha==true_alpha` both hold, with
  alpha=735 (q=3) and alpha=34 (q=5).

### Monomial/Macaulay/F4 stats
- `chain_m5_stats(3,6)` reran exactly: 23 scalar vars, 24 degree<=4 equations,
  per-group terms/union `(45,232,98), (481,2286,833), (481,2286,833),
  (57,297,84)`, total max 481 terms/component, sum 5101, union 1827, maxdeg 4.
- Direct-system arithmetic all verified: `17^5=1,419,857`; `6*17^5=8,519,142`;
  `C(84,4)=1,929,501`; `6*C(84,4)=11,577,006`; `C(85,5)=32,801,517`.
- Chain/balanced Macaulay counts verified: `C(26,4)=14,950`,
  `C(30,8)=5,852,925`, `C(34,12)=548,354,040`, `C(33,4)=40,920`,
  `C(37,8)=38,608,020`.
- Reduced-system inputs reran essentially identically:
  q=3 terms `[161,177,148,112,96,106]`, sum 800, maxdeg 10, truth count 45;
  q=5 terms `[2585,2507,2604,2579,2524,2574]`, sum 15373, maxdeg 20, truth
  count 120.
- q=3 F4 rerun: **qdim=45** (= truth/brute count 45), basis=113, rows=660,
  max_cols=1101, max_LM_deg=4, time 14.80 s vs reported 15.06 s. This validates
  the q=3 F4 claim; `qdim` counts ordered **x-tuples**, not signed point tuples
  (q=3: 45 x-tuples vs 320 ordered sign witnesses over the whole run).
- q=5 F4 row (basis 29, rows 36, max_cols 13308, max_LM_deg 17, qdim=None,
  timeout=True at 23.93 s) was not rerun; input stats were verified, and the
  overshoot beyond the 10 s limit is consistent with `f4_solve` checking the clock
  only once per degree batch. Treat this row as plausible output, not independently
  reproduced in this audit.

### Cost model / accounting / attribution
- Yield formulas and predicted attempts verified: m=2 `1/(2q^4)->q^5` and
  `2/q^4->q^5/2`; m=5 `1/(120q)->60q^2` and `4/(15q)->3.75q^2`; m=6
  `1/720->360q` and `64/720->4/45->~11q`. Degrees/var 2,16,32 and vars/eqs are
  consistent with Semaev S_3,S_6,S_7.
- Toy asymptotic accounting is right: truth-table `q^5/attempt`, total
  `q^7`; MITM `q^3` precompute/memory + `q^2/attempt`, total `q^4`; full
  5-sum table `q^5` total; toy dense LA `O(Bx^2)` storage / `O(Bx^3)` time;
  scalable version sparse Wiedemann `O(q^2)` time (with `Bx~q`).
- Preprocessing/memory/relations/LA/per-target accounting is disclosed honestly:
  Fcache `q^3` (27/125), truth table `q^5`, MITM table `q^3` (47/195), no
  separate individual-log descent phase; target Q is solved directly as the
  alpha column. This is a single-target joint solve, not amortized multi-target
  descent.
- Attribution is accurate. The Joux-Vitse reduced-arity attribution and quote
  match Gorla-Massierer (arXiv:1405.1059), Remark 3.3 ("...one factor base point
  less than suggested by Gaudry..."). Symmetrized summation polynomials and
  generic F4/Groebner, sparse LA, and the double-large-prime variant are
  correctly labeled standard; symmetrized and double-large-prime are explicitly
  not implemented. The "original" list is implementation/measurement-level only,
  and the note explicitly disclaims any new asymptotic algorithm.
- Scope is consistently family-specific `E(F_{q^6})` with `x in F_q`. The only
  `n^{1/3}` statements are conditional on an unachieved `q^{o(1)}` solver for
  this extension-field family; no prime-field or practical ECDLP claim appears.

## Errors / corrections

1. **Wrong Macaulay ratio (documentation error).** `M5_EXT6_TOY.md:95-96` says
   m=5 is "~2.7x smaller at degree 8 than balanced m=6". At D=8 the ratio is
   `38,608,020 / 5,852,925 = 6.60x` smaller, not 2.7x. The 2.7x figure is the
   **D=4** ratio (`40,920 / 14,950 = 2.74x`). Change to "~6.6x smaller at degree
   8 (and ~2.7x at degree 4)".
2. **Overstated lower bound ">=q^5 coefficients" (mathematical overclaim).**
   `M5_EXT6_TOY.md:103-104` and `:253-254` say any exact reduced-on-F_q^5
   representation "has >=q^5 coefficients by definition" / "any exact
   reduced-on-F_q^5 representation has >=q^5 coefficients". A reduced polynomial
   (degree <q in each variable) can be sparse: measured per-component term counts
   at q=3 are 96..177, each **less** than q^5=243. What is true: the truth-table
   construction evaluates 6 components on q^5 grid points (6q^5 scalar values);
   a dense coefficient vector has up to 6q^5 coefficients; and building the
   representation by full interpolation costs Theta(q^5). Reword to "this
   truth-table/dense representation has Theta(q^5) values and construction cost;
   sparse reduced polynomials are possible but were only obtained from the
   Theta(q^5) table". Then tone down the verdict bullet accordingly.
3. **"Dense Wiedemann q^2" contradiction (`M5_EXT6_TOY.md:23`).** A dense
   Wiedemann solve is `O(Bx^3)`, not `O(Bx^2)`. The relation matrix is sparse
   (`O(1)` nonzeros per row, `nnz=O(Bx)`), so the intended claim is **sparse
   Wiedemann `O(q^2)` time**. This matches the later, correct wording at
   `:203-204`. Replace "dense Wiedemann" with "sparse Wiedemann".
4. **BSGS q=5 baseline needs the alpha=34 disclosure.** The reported 125
   additions at q=5 is exactly the baby-step table size `m=125`: because
   alpha=34 < m, BSGS finds Q in the baby table at giant step i=0. For a typical
   random target (~alpha not tiny), baby + giant steps cost roughly `m + uniform(0,m)`
   ~190 additions on average (up to ~250), plus the uncounted `[m]P` scalar
   multiplication (~7 adds). For q=3 alpha=735 is large and 54 additions is
   typical. The table numbers are true for these exact instances, but add alpha
   values / early-hit note so the q=5 row is not misread as typical sqrt(n)
   behavior. The conclusion "BSGS is far faster at these sizes" is unaffected
   (10 s truth-table vs ~1 ms BSGS).
5. **Minor counting/timing clarifications.**
   - Truth `total_time` includes `setup_curve`/field-table construction, but the
     BSGS `time` is only the BSGS function body; both exclude the hardcoded
     curve-search time. For q=5, full one-time cost is ~23.04 s search + ~10 s
     run, not 10.21 s total. The note mentions the 23.04 s in prose, but the
     table's "total 10.21 s" should not be read as full end-to-end setup cost.
   - Timing rows are single-run snapshots: audit rerun gave truth 0.13 s / 9.87 s
     (vs 0.15 / 10.21), truth 11.0 / 129.7 ms per attempt (vs 12.19 / 134.24),
     MITM 0.43 / 1.15 ms per attempt (vs 0.38 / 0.84), and BSGS 0.77 / 1.07 ms
     (vs 0.21 / 0.59); F4 q=3 14.80 s vs 15.06 s. Counts/stats are deterministic;
     timings vary with machine/load and should be labeled as illustrative.
   - `M5_EXT6_TOY.md:3` attaches "(this note)" to `m5_ext6_output.txt`; this note
     is `M5_EXT6_TOY.md`. Trivial header typo.
   - `M5_EXT6_TOY.md:114` "~2000x slower" uses 0.007 s build alone; including the
     0.003 s reduced transform gives ~1500x. Say "~1500-2200x" or cite the exact
     baseline. Not a substantive issue.
   - The symmetrized-toy cross-reference at `:219-222` is correctly attributed to
     the *prime-field* symmetrized toy; it was not tested for this m=5/F_{q^6}
     system. Wording is acceptable as written ("noting that the prime-field
     symmetrized toy found..."), but keep it clearly scoped if edited.

## Summary

All headline positive results reproduce: exact S_6 validation 30/30 and 16/16
at q=3,5; end-to-end truth-table and MITM m=5 index calculus with 11/4/7 and
75/6/69 attempt statistics, 8 and 9 verified relations, 135 and 280 ordered
x-tuple solutions, zero spurious/verification failures, full-rank LA (4 and 6),
and verified DLPs (alpha=735, 34). The q=3 F4 claim reproduces (qdim 45=truth 45);
q=5 F4 input stats reproduce and the timeout row is consistent but was not
independently retimed. Monomial/Macaulay/cost-model arithmetic checks out except
the D=8 ratio misstatement. The negative conclusion (no q^{o(1)}-per-attempt
solver; toy solvers are memory/time baselines; no prime-field claim) is supported
and honestly scoped. After correcting the two substantive doc statements, the
"dense Wiedemann" wording, and adding the BSGS alpha/early-hit and timing
caveats, the artifact is sound.
