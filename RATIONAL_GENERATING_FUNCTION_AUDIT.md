# Independent Audit: Short Signed Rational Generating Functions (Codex5 Priority 8)

Audited files: `RATIONAL_GENERATING_FUNCTION_OPTION.md`,
`rational_generating_function_toy.py`, `rational_generating_function_output.txt`,
and `RESEARCH_LOG.md` Sec.173 (16 Dec 2026). Read-only audit of existing files;
the only new workspace file is this audit. No `O(n^(1/3))`, subpower, or ECDLP
claim is made here.

## Bottom line

The core formalization, elementary progression obstruction, exact cover
computation, bounded-scan arithmetic, positive/permutation controls, exact
slicing and binary-search recovery, and output/reproducibility all check out.
The **negative/stopped verdict stands for the tested bounded scope**: exact
`r=1` scan gives `L=18,30,56,208 > N`; bounded `r=2,3` scans give
`L=32,55,108,412` and `51,92,176,634 > N`; all-fractional support-norm bounds on
the best scanned `B` exceed `N`; positive controls compress to `L=2` and `L=8`;
construction uses the full orbit; no fast slicing oracle is assumed.

Several text/table errors need correction (none overturn the verdict):
(i) status summary mis-states the `k=1` support-norm range as `13–18` (should be
`18–208`); (ii) Sec.6 table under-reports sign-bit `r=1` minima for three
fixtures (`28,54,204`, not `30,56,208`); (iii) box-control planted formula is
missing its leading `X` factor; (iv) the mixed bare-monomial example uses
`L+t0≥16` instead of the correct `L+2t0≥16`; plus wording/scope clarifications
below.

## Verified

- **Rerun and output match.** Direct run and temp-copy run both reproduce the
  saved output line-for-line after normalizing only timing lines (286/286
  lines, zero content diffs). Wall/internal runtime: direct `11.468 s` wall /
  `11.152 s` internal; temp copy `14.612 s` wall / `14.406 s` internal; doc
  reports `12.927 s`. This is consistent with "~13 s" within normal load
  variation.
- **Fixtures and graph formalization.** All four fixtures pass primality,
  nonsingularity, `nG=O`, `#E(F_p)=n`, Hasse, orbit closure, and unique
  coordinate-pair checks. `E7_11, E11_17, E23_31` are smallest-p (Hasse bound
  excludes smaller primes; existence verified), `T101=(p=101,n=107,G=(78,4))`.
  `V_G={(s,x([s]G),y([s]G)):1≤s<n}` has `N=n-1` points; `G_G` and the rational
  normal form `∑ c_j m_a / ∏(1-m_{u_i})` give the stated nonnegative-vector
  partition-count coefficient formula, and `[Y^xZ^y]G_G=X^s` for each graph
  target. Prefix counts `C_{x,y}(m)` are step functions because the graph has
  unique `(x,y)` per scalar, so binary search recovers `s` correctly.
- **Elementary obstruction (including degeneracies).** The proof is valid.
  For `m≥2` distinct progression points, `t≠0`; if `(u,v)≡(0,0) mod p`, least
  residues force constant `(x,y)` and impossible repeated graph points with
  distinct `s`; otherwise affine `F_p` points lie on a nonzero-direction line:
  nonvertical substitution `(λx+μ)^2-(x^3+ax+b)` has degree 3 leading `-1`
  (≤3 affine roots), vertical substitution `y^2-(c^3+ac+b)` has degree 2
  leading `1` (≤2 affine roots), tangencies only reduce distinct roots, and `O`
  is excluded from `V_G`. The proof that `j` residues mod `p` inject into these
  points correctly handles `n>p` wrapping via graph uniqueness. Degeneracies
  (`t=0`, `(u,v)=(0,0)`, non-integer-zero multiples of `p`, vertical/horizontal
  lines, tangent/flex, `O`) are all covered. (`p≥5` is stronger than needed;
  harmless.)
- **Zero 3-APs and exact covers.** Independent pair-midpoint enumeration gives
  zero 3-term APs and max progression length 2 on all four fixtures; maximal
  progression distributions are `{2:C(N,2)}` (`45,120,435,5565`). Hence
  `min-cover=ceil(N/2)=5,8,15,53`, stronger than the general `ceil(N/3)=4,6,10,36`.
  The formula `ceil((N-M)/2)` for max progression length `≤3` is correct:
  overlapping triples can be replaced by one triple+one pair without increasing
  cover size, leaving disjoint triples (`m≤M`) plus arbitrary pairs; the
  self-test matches exact DP `3/3`. No hidden use of the positive-cover bound as
  a lower bound on signed-cone representations: the doc explicitly calls
  signed/higher-dimensional cancellation open, and cancellation-free positive
  representations are correctly reduced to polynomials with at least `N`
  monomials.
- **Bounded scans.** Independent recomputation matches the output exactly:
  `D1` sizes `16,45,151,1670`; exact `r=1` minima `18,30,56,208` at
  `(1,2,0),(1,3,0),(2,1,4),(20,14,5)` (also confirmed via max pairwise
  difference multiplicity `1,1,2,2`, yielding `2N-2maxC`); `D2` sizes
  `39,50,50,51` and combos `741,1225,1225,1275`; bounded `r=2` best
  `32,55,108,412`; full pair-diff `r=2` for `n≤31` best `32,55,106` at the
  stated factors; `U3` 24 vectors/2024 combos; bounded `r=3` best
  `51,92,176,634`, worst `80,128,240,848`, with stated `maxabs`/`sumabs`;
  sequential profiles `10→18→32`, `16→30→55`, `30→58→108`, `106→210→412`.
- **Support-norm bound.** The clearing inequality is valid:
  each fractional summand clears to at most `2^{k-|S_j|}≤2^{k-1}` monomials, so
  `L≥ceil(|supp(G_GD_B)|/2^{k-1})`. Table values `18/16/13`, `30/28/23`,
  `56/54/44`, `208/206/159` (full `E23_31` pair bound `53`) all exceed `N`.
- **Controls and encodings.** Independent checks confirm affine AP length 30,
  box/para maximal-progression distribution `{2:297,3:26,5:6}`, planted
  numerator supports `L=2` and `L=8`, truncated-series matches (`T=182,11,26`),
  and all permutation-control numbers. Generator `2G,3G,5G` rows and `maxAPlen=2`,
  `#3AP=0`, `mincover=N/2` in Sec.6 are correct; only the sign-bit `r=1` entries
  are mis-tabulated (below).
- **Slicing, binary search, op counts.** The recursive `slice_poly` enumeration
  is exact (pruning `ax>tx/ay>ty/as>smax` valid only because denominator vectors
  are nonnegative, as assumed). Independent implementation for `T101 r=1`
  reproduces all `106/106` full slices `{s:1}` and all `106/106` binary-search
  recoveries. Baseline arithmetic checks: binary-search call totals
  `35,65,149,721`, giving `r0` oracle ops `350,1040,4470,76426`; `T101 r1`
  total `166712` at `721` calls (`231.22/call`) and full-slice `26512` all match
  the output/doc. `T101 r0=76426` vs `r1=166712` confirms rational slicing is
  more expensive, not a faster oracle.
- **Truncation and stopping evidence.** Truncated formal-series checks are exact
  for all tested reps/controls (`T=33,71,25,182,11,26`). Construction uses the
  full orbit (`O(N^2)` pair differences, bounded dictionary enumeration,
  numerator expansion/storage); `C_slice` in the toy explicitly scans numerator
  monomials and enumerates nonnegative solutions, with `r=2`/`r=3` loops up to
  `O(p)`/`O(p^2)` worst case. Intermediate coefficients stay small (`maxabs≤3`)
  on these tiny fixtures. No fast coefficient-extraction oracle is assumed.

## Corrections needed

1. **Status summary support-norm range (OPTION.md status, line ~25).** It says
   `|B|=1` gives `L≥13–18`; the actual `k=1` bounds are `18,30,56,208`
   (range `18–208`). `13–18` appears to mix the `k=3` minimum (`13`) with the
   `k=1` minimum (`18`). The `k=2` range `16–206` and `k=3` range `13–159` are
   correct.
2. **Sec.6 sign-bit `r=1` column (table, lines ~377–379).** Output gives
   sign-bit `r1_min` values `E7_11=18`, `E11_17=28`, `E23_31=54`, `T101=204`;
   the table says `30 all`, `56 all`, `208 all`, which is right for
   `G,2G,3G,5G` but wrong for sign-bit on three fixtures. The later text
   `r1/N=1.75–1.925` already uses the corrected sign-bit values (`28/16=1.75`,
   `204/106=1.925`). Also qualify "generator replacement merely relabels the
   scalar axis, leaving the `r=1` minimum unchanged": unchanged here is an
   observed fact for `c=2,3,5`, not a general invariance (scalar relabeling can
   change multiplicities of nonnegative 3D differences); sign-bit itself changes
   `r1` on `E11/E23/T101`.
3. **Box control planted formula (Sec.4 table, line ~332).** For
   `V={(s,x,y):1≤s≤2,0≤x≤2,0≤y≤4}`, the rational function should be
   `X(1-X^2)(1-Y^3)(1-Z^5)/((1-X)(1-Y)(1-Z))`. The printed formula omits the
   leading `X`, so its series is supported on `s=0,1` instead of `s=1,2`
   (support `L=8` is unchanged; the code correctly builds the `X`-shifted
   numerator).
4. **Mixed bare-monomial example (Sec.3.2, lines ~317–320).** A bare monomial
   clears to up to `2^k` monomials, not `2^{k-1}`; the correct bound is
   `2^{k-1}L + 2^k t0 ≥ |supp(G_GD_B)|`, i.e.
   `L + 2t0 ≥ ceil(|supp(G_GD_B)|/2^{k-1})`. For `E7_11,k=2` (`supp=32`) this is
   `L+2t0≥16`, so `L≤9` requires at least `4` bare terms, not `7`. The caveat
   that mixed bare+fractional reps remain uncovered stands.
5. **Cost-accounting formula wording (Sec.1.2).** If `C_slice(r,b)` includes
   scanning all `L` numerator monomials (as the prose says), then one target
   costs `O(b C_slice)`, not `O(b L C_slice)`; if it is per-monomial work, then
   `O(b L C_slice)` is right. Define `C_slice` precisely and state that the toy
   measures total ops over all targets, while `C_construct` and intermediate
   precision/memory are charged qualitatively, not as a measured end-to-end
   `T_total`.
6. **Cover vs term wording (Sec.2.2/Sec.9).** The exact `N/2` minimum is a
   lower bound on **progression-cover pieces**, not on terms of an arbitrary
   signed rational representation. Sec.2.2 mostly acknowledges this, but Sec.9's
   "all tested positive fits require `Ω(N)` terms (actual minimum positive cover
   `N/2`, exact)" should be split into: cancellation-free polynomial needs `N`
   monomials; progression-cover pieces are `≥N/2`; bounded signed scans show
   `L>N` only in the scanned common-denominator family.
7. **Bounded-scan scope details.** The scans use `combinations` of **distinct**
   denominator vectors from `D2`/`U3`; repeated factors such as `(1-m_u)^2` were
   not tested at all (say this explicitly rather than only "repeated factors
   beyond `B`"). `U3` is the 24 shortest vectors of `D2`; for `E23_31`/`T101`
   (and the affine control) it drops the best `r=1` direction, so `r=3` bounded
   results do not include products containing that long direction. Also
   non-binomial denominators, negative/Laurent exponents, `r>3`, larger
   exponents, other dictionaries, and multi-group incompatible denominators are
   outside the scans (most are acknowledged; keep all in the final scope list).
   Sec.8's "T exceeds the total degree of the cleared numerator difference" is
   better phrased as "T bounds the degree of the constructed numerator and hence
   of the cleared numerator difference" (equality suffices).

## Supplementary check beyond the author's run

The author correctly states the full pair-difference `r=2` scan for `T101`
(`C(1670,2)=1,393,615` pairs) was not run. This audit ran it independently: best
is `L=408` at `((20,14,5),(39,3,52))`, `maxabs=1`, `sumabs=408`, `pos=neg=204`
(`3.849N`), improving the bounded `r=2` value `412` but still far above `N=106`.
Its support-norm bound is `ceil(408/2)=204>N`. This does not change any claim
(the paper only claimed a bounded `r=2` result for `T101`), and strengthens the
negative observation in the same tested scope.

## Proved vs empirical / scope caveats

- **Exact in tested scope:** fixture/orbit arithmetic; line-intersection bound
  `m≤3`; exact cover values `5,8,15,53`; exact `r=1` minima and D1 `2N` argument;
  all bounded `r=2/3` scan values; support-norm inequalities for the specified
  scanned `B`; slicing coefficients/prefix counts and binary-search recoveries
  on all tested reps; formal-series truncation checks.
- **Empirical/sampled only:** `N`-scale behavior is observed on four tiny
  elliptic fixtures plus shuffles/encodings; "grows linearly with `n`", "no
  compression", and minor generator variation are finite-sample observations,
  not asymptotic theorems. `r=2/r=3` optimality is only within bounded
  dictionaries (plus full pair-diff `r=2` for `n≤31`); `r=1` is exact over all
  single nonzero nonnegative denominator vectors. Intermediate coefficient
  growth is small only in these tiny tests; larger `r`/exponents were not
  tested. The construction is explicitly full-orbit and not a public efficient
  construction. General signed cancellation among higher-dimensional cones,
  mixed terms, Laurent chambers, and arbitrary rational denominators remains
  open. Positive controls demonstrate the scanner is not blind to compact signed
  reps, but do not prove a lower bound for all rational representations.

## Verdict

**The negative/stopped bounded verdict stands.** The audited claims are
reproducible and the corrections above are numerical/table/wording fixes or
scope clarifications, not changes to the bounded stopping conclusion. No
`O(n^(1/3))` or ECDLP claim was found.

Audit file path: `RATIONAL_GENERATING_FUNCTION_AUDIT.md`.
