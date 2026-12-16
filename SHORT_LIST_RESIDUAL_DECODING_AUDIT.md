# Audit: Short-list residual decoding option

Audit of `SHORT_LIST_RESIDUAL_DECODING_OPTION.md`, `short_list_residual_toy.py`,
`short_list_residual_output.txt`. Read-only on existing files; full toy re-run
took **13.2 s** (within 60 s), reproduced the saved output line-for-line modulo
timings (132 lines, 0 diffs). Independently recomputed T101, T211, T4001
(direct/poly counts, oracle top-M) and the residual-0 bin sizes for
T1009/T2003/T3001: all match the output.

## Bottom line

**The core mathematics, cost accounting, sparse bound, and empirical
conclusions are sound.** The decoder algebra and `\tilde O(M+d+n/K)` /
`\tilde O(M+n/K)` accounting are correct; the hidden-`S` scan/sampling rejection
argument is correctly labelled heuristic; the cube-root conditions are
correct; the `K(S) <= 6\sqrt{2} M\sqrt{n} = O(n^{5/6})` bound follows
correctly from the sparse-agreement theorem. All seven fixture counts,
controls, oracle top-M numbers, and 0-error decoder checks reproduce.
The option note makes **no `O(n^{1/3})` or ECDLP claim**; its stopping rule is
supported.

There are **four prose/numeric inaccuracies** (one omits two nonzero direct
held-out fixtures, one has an off-by-one distance, one misstates anchor-bin
size, one ambiguous trials phrase) and a few precision caveats. None changes
the verdict or the "no excess capture" conclusion.

## Verified

1. **Decoder and cost.** Table `T={[s]G -> s}`; `T_a=Q+[a]G=[k]G` with uniform
   `k=x+a`; `R=T_a-[v(T_a)]G=[k-v(T_a)]G=[s]G`; output `x*=v+s-a`; verified hit
   forces `k-v(T_a)=s` since `ord(G)=n`, so no false positives. Hit probability
   `K/n`, expected `n/K` trials, tail `exp(-tK/n)`. Batch multipoint evaluation
   at `B~n/K` targets gives `\tilde O(M+d+B+n/K)=\tilde O(M+d+n/K)` field/group
   operations (`\tilde O(M+n/K)` for `d<=O(M)`), with space `\tilde O(M+B)`.
   Necessity of `M<=n^{1/3+o(1)}` and `K>=n^{2/3-o(1)}` for cube-root
   time/space is correct under the stated assumptions (`d<=O(M)`, public
   construction in budget).
2. **Hidden learned `S`.** Exhaustive residual histogram costs `\Theta(n)` group
   operations (ignoring `log M` heap factors). For balanced `S` with class count
   `c=K/M`, coupon-collector sampling takes `~(n/c)\log M=(Mn/K)\log M`; at
   `K=M^2=n^{2/3}`, `M=n^{1/3}`, this is `n^{2/3}\log n`, `n^{1/3}` above `M`
   up to logs. Irregular `S` has `c_min <= K/M`, so at least as large. The note
   correctly calls this a black-box-learning heuristic, not an unconditional
   lower bound, and correctly rejects target-dependent `S` and storage of `K`
   captured points.
3. **Sparse bin bound.** Branch split `x(P_k)=k-r+en` in `F_p` has at most 2
   branches for `p<n` and 3 for `p>n` (since `p<2n` on fixtures, Hasse);
   `f=x-C` has pole degree `D=2` and satisfies the sparse-agreement theorem
   (`p != n`, `D<2n`), giving `<=2\sqrt{2n}+O(1)` per branch and
   `c_r <= 6\sqrt{2n}+O(1) = (6\sqrt2+o(1))\sqrt n`. Hence
   `K(S)=sum_{r in S} c_r <= C_0 M\sqrt n = O(n^{5/6})` at `M=n^{1/3}`. This
   does not rule out `K=n^{2/3}` (gap `n^{2/3}` to `n^{5/6}`), as stated.
4. **Fixtures and `M`.** All `M` values verified (`65,7,11,13,15,16,41` for
   `n=107,227,1013,2039,3019,3917,65003`; `M=\lceil n^{1/3}\rceil`), all
   `W=[M,M^2+M-1]` windows have `M^2` points, `M` anchors, `M^2-M` held-out;
   `end<n`. `p,n` primality, curve nonsingularity, `#E(F_p)=n` by direct point
   count, and `ord(G)=n` are enforced by asserts and re-ran cleanly.
5. **Controls.** 99 sign-pair-shuffled controls for six fixtures, 49 for T16;
   permutation preserves exact `x` multiset and `x(-P)=x(P)`, reruns full
   direct/poly pipeline, re-interpolates each control. One-sided Monte Carlo
   p-value `(1+#\{null>=true\})/(1+B)` implemented correctly.
6. **Headline numbers.** Direct `K` = `3,6,15,13,9,23,38` (sum **107**); control
   mean sum **107.56**; `K/M^2` `0.12 -> 0.023`. Poly `K` sum **221** vs
   control mean sum **214.48**; anchors `5+7+11+13+15+16+41=108`; held-out hits
   `2,2,0,0,1,0,4` (sum **9**) out of `20+42+110+156+210+240+1640=2418`
   (target-M^2 held-out requirement `2526-108=2418`); control held mean sum
   `0.96+1.14+1.07+1.05+1.08+0.80+1.04=7.14`. Oracle top-M: direct
   `17,27,48,62,77,78,255` (sum **564**), poly `18,27,54,72,89,94,278` (sum
   **632**); T16 `255/1681=15.2%`, `278/1681=16.5%`. All table rows match output.
7. **Duplicate abscissae.** All true fixtures `kept=M`, `same_dup=0`,
   `conflict_drop=0`; self-test passes; T4001 control anchor hits
   mean `15.99`, min `15`, max `16` confirms one conflict drop handled. True
   anchor distinctness `iM+jM<2M^2<n` verified for all fixtures.
8. **Decoder checks.** Deterministic verification on all captured points: 107
   direct, 221 poly, all exact; 20 uncaptured misses per fixture/feature; 1500
   direct + 500 poly randomized trials per fixture, all hits recovered from
   table, **0 errors**; observed hit counts consistent with `(trials-skipped)K/n`
   (`skipped_identity` accounts for the small gap, e.g. T101 direct expected
   41.69 from 1487 effective trials). `n/K` predictions: 7.64 to 1710.61.
   Independent recomputation matched T101/T211/T4001 counts and oracle bins.

## Errors / corrections

1. **Direct held-out count understated (lines 246-247).** Text says "Window
   held-out hits are 0 in five fixtures and 4/240 at T4001". Actual direct
   held-out hits: **0 in four** fixtures (T101, T1009, T2003, T16), **3/42**
   at T211 (all at `d=3`), **1/210** at T3001 (`d=4`), **4/240** at T4001
   (`d=2,8,8,14`). Total direct held-out = **8/2418**, versus control held-out
   mean sum **8.54**. Conclusion "no excess" still holds; the prose should be
   corrected to 8 direct held-out hits and four zero fixtures.
2. **T16 distance typo (lines 235, 256).** Held-out hits are at `d=3,11,20,38`,
   not `3,11,21,38` (per-distance list confirms `20`).
3. **Anchor-bin size overstatement (lines 260-262).** "For `P(x)` the largest
   bin is the forced anchor bin `=M`" is false in three fixtures: the residual-0
   (anchor) bin has size **13** (T1009, `M=11`), **14** (T2003, `M=13`), **16**
   (T3001, `M=15`) because 1-2 non-anchor points also have residual 0; it equals
   `M` only in T101/T211/T4001/T16. Should say "`>=M` (the anchor bin, with 1-2
   extra residual-0 background hits in T1009/T2003/T3001)". Also, oracle-poly
   top-M **includes the `M` forced anchors** (e.g. T16 `278=41+237`); non-anchor
   capture is even smaller than the quoted 278. Not a conclusion-changing error.
4. **Trials sentence wrong/ambiguous (lines 273-275).** "it is `~n^{2/3}` at
   target scale, not `n^{1/3}`": with the observed `K~M` (or `2M`), `n/K~n^{2/3}`;
   **at the capture target `K=M^2`**, `n/K = n^{1/3}`. Clarify "at the tested
   fixture scale (~T16), `n/K` is `~n^{2/3}` because `K~M`, not because of a
   cube-root capture; reaching `K=M^2` would give `n/K=n^{1/3}`." Also
   "proving empirically" should be "shows empirically".

## Precision / statistical nits (not errors affecting verdict)

- **Table construction for arbitrary `S` (lines 44-45, 309).** `M-1` sequential
  additions is valid for contiguous `S={0,...,M-1}`. For arbitrary public `S`,
  building `[s]G` costs `O(M\log n)=\tilde O(M)` group ops, so the
  `\tilde O(M+n/K)` bound survives; wording should say Õ(M), not O(M)
  sequential, for general `S`.
- **`B=1` parenthetical (lines 62-67).** `B=1` gives O(M) space but for degree-d
  polynomial `v` costs `O(d n/K)` offline; batch `B~n/K` is needed for the
  `\tilde O(M+d+n/K)` time. The note says this elsewhere (red flag 3), but the
  parenthetical could be read as a time-optimal sequential variant.
- **Toy runtime is diagnostic, not the fast algorithm.** The script uses naive
  `O(M^2)` Newton interpolation and `O(nM)` full-orbit polynomial evaluation
  (T16 is 12.4 s of the 13-14 s). The note mentions naive vs fast interpolation
  and warns naive per-target eval is insufficient, but should state explicitly
  that the toy's timings do not demonstrate the `\tilde O(M+d+n/K)` decoder
  cost; `\tilde O(M)` interpolation and batch multipoint evaluation are cited,
  not exercised.
- **"deg `P=M-1`"** is reported as `len(coef)-1` without checking the leading
  Newton coefficient is nonzero; true degree is `<=M-1` (nonzero generically,
  so harmless).
- **Minor:** line 21-24 says held-out hits "against target sum `M^2=2526`";
  held-out target is `2418` (correctly stated later at line 250).
- **Multiple testing quantification.** 28 nominal p-values are printed (4 per
  fixture). The two `p=0.020` values: T16 poly held-out is the resolution floor
  `1/50` (49 controls, 0 controls >=4; true 4 vs null max 3), and T101 poly
  total `2/100` (one control tied at 14). Bonferroni `28*0.02=0.56`; even under
  independence `P(min of 28 Uniform <=.02) ~ 43%`, so neither is significant.
  The note's "one nominal value among many tests" is right; adding this
  quantification would strengthen it. Aggregate poly held-out 9 vs control mean
  7.14 is ~0.7 null sd (roughly Poisson-scale), not excess. The direct-total
  p-range quoted as .09-.96 excludes the direct held-out p=.07 at T4001 (which
  is mentioned separately), so contextualize the range as total-`K` only.
- **Oracle top-M on T16** `255` and `278` include different concepts (direct no
  anchors; poly includes 41 forced anchors); report non-anchor poly `237` if
  comparing held-out capture.

## Summary verdict

Audit **passes with corrections**: decoder correctness, cost reduction,
cube-root conditions, hidden-`S` rejection heuristic, sparse `O(n^{5/6})` bin
bound, fixture identities, control protocol, oracle scaling, and 0-error
decoder checks all verified/reproduced (13.2 s full run; independent spot
checks match). Correct the four prose/numeric items above (especially the
direct held-out `8/2418` vs stated `4/240`, T16 `d=20`, anchor-bin `13/14/16`,
and trials-at-target wording); nits do not affect the conclusions. No
`O(n^{1/3})` claim is made or supported; the stopping rule is justified on the
seven fixtures.
