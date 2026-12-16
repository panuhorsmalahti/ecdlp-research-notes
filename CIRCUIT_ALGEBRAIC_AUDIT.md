# Independent audit: `CIRCUIT_ALGEBRAIC_OPTION.md`, toy and output

**Date:** 15 December 2026  
**Scope:** read-only audit of `CIRCUIT_ALGEBRAIC_OPTION.md`,
`circuit_algebraic_toy.py`, `circuit_algebraic_output.txt`; toy rerun and
independent arithmetic/ANF/AI checks.  
**Environment:** Python 3.13, Z3 5.5.0 installed; full toy rerun took **12.44 s**.

## Bottom line

**The core negative verdict is sound.** I found no practical sub-rho attack, no
`n^(1/3+o(1))` algorithm, and no false claim that circuit inversion is excluded
by Nechaev–Shoup. The asymptotics, Montgomery operation count, 256-bit AND
arithmetic and 2026 SAT-exponent substitutions check out. The document is
appropriately explicit that this is a negative algorithmic/empirical assessment,
not an impossibility theorem.

However, it contains several **literal overstatements/errors in the supporting
narrative**, one of which is contradicted by its own table, and one headline SAT
datum is **not reproducible at the stated 1.2 s timeout**:

1. The theorem-level AI column is correct, but the claim that AI lies in
   `floor(b/2)..ceil(b/2)` is false for this table: at `b=6` min AI is 2
   (`floor=3`), at `b=8` min AI is 3 (`floor=4`). Consequently “no
   low-degree annihilator” must mean no degree-0/1 annihilator; quadratic
   annihilators **do** exist at `b=6`, cubic at `b=8`.
2. Z3 at `b=7` is borderline at 1.2 s. A rerun solved one target
   (`target_x=108`) in 1.150 s, giving **1/3 SAT, not 0/3**; repeated standalone
   runs of that target timed out with varying conflict counts. The captured
   `0/3` is one sample, not a robust result. The conclusion that SAT is far
   slower than brute force still holds.
3. Several “Theta”/“every bound” wordings should be upper-bound (`O`) or
   CDCL-specific statements; the `log2(time) >= 10^5--10^8` line reverses the
   direction of the SAT upper bound.

None of these changes the negative recommendation.

---

## Verified

### Math / cost

- **Circuit size:** unrolling the `b`-step ladder over `B`-bit words gives
  `O(b B^2)=O(b^3)` Boolean gates schoolbook and `O(b M(B))=O(b^2 log b)` with
  `M(B)=O(B log B)` fast multiplication (`B=b+O(1)` prime-order scope). Tseitin
  conversion of an `S`-gate fan-in-2 circuit indeed adds `Theta(S)` variables
  and clauses. Depth `O(b log B)` is a valid upper bound.
- **Montgomery count:** xDBL uses 5 field mults (2 squarings, 2 general, one
  `a24` constant mult); xADD with `ZD=1` uses 4 general/squaring mults plus one
  constant mult by `xG` = 5. Thus `10b` ladder mults + 1 final target multiply
  = `10b+1`. At `b=256`: `10*256+1=2561`;
  `2561 * 256^2 = 2561 * 65536 = 167,837,696 ≈ 2^27.32` (**arithmetic
  correct**). This is a conservative core-AND proxy: the `2b+1` constant
  multiplications and optimized squarings cost fewer than `B^2` partial-product
  ANDs; magnitude remains `~10^8`.
- **2026 3-SAT substitution:** for time
  `2^{O(S log log S / log S)}`, `S=O(b^3)` gives
  `2^{O(b^3 log log b / log b)}`; `S=O(b^2 log b)` gives
  `2^{O(b^2 log log b)}` because `log S=Theta(log b)` cancels the `log b`.
  Both exponents are superlinear in `b`, hence asymptotically above rho’s
  `2^{b/2+o(1)}`. (The 2026 results are external to this audit: Anthropic’s is
  Lean-formalized per `AI_PAPERS_REVIEW.md`; OpenAI’s is a preprint. The
  algebra is correct.)
- **Rho and baselines:** `sqrt(pi n/2) ≈ 1.253 n^{1/2}` (log2 offset `0.326`,
  doc’s `2^{128.3}` at 256 bits fine). BSGS tradeoff `M*T>=n`, with `T=n^{1/3}`
  requiring `M=n^{2/3}` setup, is correctly excluded by the total-time scope.
- **Tensor / local search:** chronological boundary is `Theta(b)` field bits
  (`O(1)` words), naive contraction `2^{Theta(b)}`, midpoint split gives at most
  `2^{b/2}` boundary states and recovers `2^{b/2}` MITM/rho. Correctly labeled
  heuristic/structural, not a proved lower bound. Random search success is
  `O(2^{-b})`, so expected `Omega(2^b)` evaluations for black-box sampling;
  local-search lower bound correctly left unproved.
- **Lower bounds / scope:** no unconditional lower bound is claimed; 2026 3-SAT
  subexponential results are correctly noted as refuting ETH/SETH-conditional
  `2^{Omega(b)}` arguments. Nechaev–Shoup is a generic-group bound and the
  document correctly says **non-generic** circuit/SAT inversion is not excluded.
  Circuit construction is `O(S)` target-independent preprocessing with the
  target in only 1–2 output constants, so the preprocessing accounting and
  exclusion of `n^{2/3}`-table tradeoffs are consistent.

### Toy and output

- **Fixtures:** independently checked all six: `p` and `n` prime, curve count
  `#E(F_p)=4n` exactly (`148, 268, 524, 1076, 2092, 4124`), `G` on curve and of
  exact prime order `n`, `B=b+1` in every fixture. Output matches the doc.
- **F_p degree:** independent top-ANF-coefficient check gives nonzero
  coefficients for both `x,y` at every fixture, confirming multilinear degree
  exactly `b=6..11` (no code-dependent Möbius bug).
- **ANF bit degrees:** output table (min `b-1`, max `b`, means
  `5.64/6.38/7.50/8.35/9.36/10.50`) matches the document.
- **AI correctness:** `has_annihilator` is mathematically correct (row
  dependence over monomial evaluation vectors = nonzero annihilator). Verified
  by cross-checking 20 random `b=5` functions against SymPy GF(2) rank, and
  independently checking the `b=6` minimum bit (`x0`, AI 2: no degree 0/1
  annihilator, degree-2 annihilator exists via SymPy GF(2) rank). Recomputed
  table matches: `2.79, 3.00, 3.94, 4.05, 5.00`; all 22 coordinate bits at
  `b=10` have AI 5. Maximal upper bound `ceil(b/2)` is attained at `b=6,8,10`.
- **Z3 rerun (12.44 s, Z3 5.5.0):**
  - `b=6`: **3/3 SAT**, conflicts **114, 903, 242** exactly reproduced; solve
    times `0.836, 0.889, 0.535 s` (captured `0.917, 0.888, 0.575`; same range
    `0.58–0.92 s`).
  - `b=8`: **0/3**, all `unknown` at timeout, conflicts not reported — matches.
  - Brute scan: `7.00, 12.00, 22.67` avg group adds (matches); avg wall
    `10, 11, 22 µs` versus captured `8, 17, 22 µs` (normal timing noise).
  - `b=7`: see correction below.
- **SAT model:** Montgomery formulas, carry-fold reduction, conditional swaps
  and x-only target equation are correct; returned `b=6` solutions verified.

---

## Errors / corrections

1. **AI band and “low-degree annihilator” claim (factual, contradicted by own
   table).** Section 3 says AI “lies in the generic `floor(b/2)..ceil(b/2)`
   band.” At `b=6`, `floor=ceil=3` but the table has min **2** (bits `x0, x6,
   y4`); at `b=8`, `floor=ceil=4` but min is **3** (bit `x6`). Correct wording:
   AI lies at or just below the generic upper half — here between
   `ceil(b/2)-1` and `ceil(b/2)` for even `b=6,8`, and exactly `ceil(b/2)` at
   `b=10` — and attains the known upper bound `ceil(b/2)` at `b=6,8,10`.
   Likewise, “no constant or low-degree annihilator” should say **no degree-0/1
   annihilator**; degree-2 annihilators exist at `b=6` and degree-3 at `b=8`.
   The AI values themselves are correct; only the interpretation is overstated.

2. **Z3 `b=7` `0/3` is not reproducible as stated.** Captured output has all
   three `unknown` (conflicts 34, 33, 280). Independent rerun got
   `target_x=108` **SAT** at solve `1.150 s`, conflicts `37`, decisions `84`,
   `k=100` (valid, `100 ≡ 33 mod 67`), i.e. **1/3**; timeout counter became
   `2`. Four standalone repeats of `b=7` target 108 all returned `unknown` with
   conflicts 23–137, and `target_x=205/194` conflict counts also varied across
   runs (e.g. 102 vs 34). The problem is essentially at the 1.2 s boundary and
   Z3 runs are not deterministic in conflict count. Report it as
   “0/3 captured; 1/3 observed on rerun; borderline” rather than “does not
   solve a single instance.” Direction of conclusion unchanged: brute scan
   takes ~17 µs (rerun ~11 µs) per target versus ≥1 s SAT.

3. **Inconsistent “no better than exponential” and `Theta(S)` wording.**
   Section 2 item 1 says “No nontrivial worst-case bound better than exponential
   in the CNF size is known for general 3-CNF,” immediately before item 2
   states a subexponential `2^{O(S loglog S/log S)}` 3-CNF algorithm. Restrict
   item 1 to **CDCL/DPLL** (or “naive generic SAT”), and write `2^{O(S)}` as the
   trivial/worst-case upper bound, not `2^{Theta(S)}` (which suggests a matching
   lower bound). Same for “standard bit-blasted circuit is
   `Theta(b^2 log b)–Theta(b^3)` gates” in Section 6: only the **upper bound**
   `O(...)` is proved; no circuit-size lower bound is shown.

4. **Reversed inequality in the 256-bit summary (Section 5).** The 2026 SAT
   result gives a running-time **upper bound** `time <= 2^{O(S loglog S/log S)}`;
   hence `log2(time) <= O(S loglog S/log S)` (with hidden constant), **not**
   `log2(time) >= 10^5--10^8 bits`. At `S≈10^8–10^9` the exponent scale is
   roughly `10^7–10^8` bits, not a proven lower bound starting at `10^5`.
   “Uselessly astronomical upper bound” is the defensible statement. Relatedly,
   “every generic solver bound is far worse than rho” should stay explicitly
   about worst-case upper bounds; neither a lower bound on CDCL nor on
   specialized solvers is proved (the doc’s caveats mostly say this).

5. **Minor imprecisions / typos.**
   - Section 1.2: “eliminating gates gives a rational function of the integer
     `x` of degree `Theta(n)`” is imprecise/unsupported; `[x]G` is not a
     rational function of scalar `x` over `F_p` of degree `Theta(n)`. The
     rigorous statement is the next one: multilinear polynomial of degree
     `<=b` in the bits, hence up to `2^b` dense coefficients. Drop or reword
     the rational-function sentence.
   - Section 2.2: modulo `n`, x-only has 2 solutions, but over `b`-bit inputs
     there can be up to 4 aliases (`k, n-k, k+n, 2n-k` inside `[0,2^b)`), so
     bit-uniform random search success is `<=4/2^b`, not strictly `2/n`; the
     `Omega(2^b)` expected-time conclusion is unchanged.
   - Toy comment line 31: `p=251` has `c=2^8-251=5`, not 3 (comment says
     `c=1,3,3,3,9,3`); `fold` handles `c<=9`, so no functional bug.
   - Toy `xadd` emits `fmul(ZDc, ...)` with `ZDc=1`; printed
     `field_mults=10b+1`/`core_ANDs` use the optimized count (omitting the
     multiply by 1), while literal `fmul` calls are `11b+1`. Multiplication by
     1 is harmless and likely simplified, but the literal AST is slightly
     larger than the reported count. Constant multiplications/squarings make
     the `B^2` AND proxy conservative, as noted.
   - `circuit_algebraic_output.txt` is UTF-16LE (with BOM), not UTF-8; some
     reading tools treat it as binary. Reproducibility is unaffected.
   - Nechaev–Shoup’s `Omega(sqrt(n))` is a generic-group bound without large
     advice; the “even with preprocessing advice in the relevant model”
     phrasing is acceptable only because large tables are excluded (generic
     advice tradeoffs apply). It still does not touch non-generic circuits.

---

## Proved vs empirical

- **Proved / constructive:** circuit-size upper bounds `O(b^3)` and
  `O(b^2 log b)`; `Theta(S)` Tseitin encoding; Montgomery `10b+1` mult count;
  2561 and `167,837,696` arithmetic; fixture primality/orders/`#E=4n`; exact
  truth-table ANF degrees and AI values for the stated tiny functions; algebraic
  substitution of the cited 2026 SAT bound. Conditional on the 2026 preprints
  (not independently reproved here), ETH/SETH-based hardness is unavailable.
- **Empirical / heuristic:** toy Z3 timings and conflicts (flaky at `b=7`);
  brute-scan times; extrapolation that SAT/CDCL fails at cryptographic sizes;
  tensor contraction “no sub-rho order known”; local-search no-gradient
  assessment. These are properly flagged as heuristic/algorithmic, not
  impossibility proofs.
- **Open / not proved:** any unconditional lower bound against all circuits or
  SAT/algebraic/tensor/local-search solvers; uniqueness of compact circuits;
  whether word-level structure helps. No `O(n^{1/3+o(1)})` attack is supplied,
  and no practical `n^(1/3)` or `n^(2/3)`-table tradeoff is hidden in the
  accounting.

## Summary

| Item | Audit result |
|---|---|
| Circuit size / 256-bit arithmetic / SAT exponents | **Correct** (upper bounds; minor `Theta` wording) |
| Montgomery `10b+1` / rho / tensor / local-search scaling | **Correct** |
| Toy fixtures, F_p degree, ANF degrees, AI computation | **Correct** |
| AI “generic floor..ceil” and “no low-degree annihilator” wording | **Incorrect/overstated** (own table gives 2 at b=6, 3 at b=8) |
| Z3 b=6 3/3; b=8 0/3; brute baseline | **Reproduced** |
| Z3 b=7 0/3 | **Flaky**; rerun 1/3 (1.150 s), conflicts variable |
| Scope: non-generic not excluded by Nechaev–Shoup; no false sub-rho/n^(1/3) claim; post-2026 ETH caveat | **Correct and honest** |

**Disposition:** keep the negative verdict; fix the AI band/low-degree wording,
the b=7 SAT claim, the CDCL/`Theta`/inequality wording and the listed minor
typos. No substantive false claim of an attack or of a generic lower bound
against this non-generic route was found.
