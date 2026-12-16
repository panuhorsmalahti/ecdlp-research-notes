# Independent adversarial audit: Even delta-matroid option (Priority 6)

**Audited artifacts:** `EVEN_DELTA_MATROID_OPTION.md`, `even_delta_matroid_toy.py`, `even_delta_matroid_output.txt`, `RESEARCH_LOG.md` Sec. 148 (lines 4560-4589).  
**Audit date:** 15 December 2026.  
**Method:** read and checked proofs/definitions; copied the script to a temp directory and re-ran it; independently re-enumerated EDM relations on scopes 1-3; independently verified the printed decompositions, occurrence counts, and parity-law checks; inspected random-control passers; checked arithmetic/cost tables. No original file was modified.

## Overall verdict

**The negative/obstruction verdict stands** as a local obstruction + bounded toy + primitive-gate/accounting stopping decision:

- Theorems 1 (WSE projection obstruction, arbitrary auxiliary count) and 2 (boundary parity law, exact-two same-parity sub-CSPs) are correct as stated, with the scope qualifications noted below.
- All substantive script results reproduce exactly. The negative verdict is **not** a global impossibility proof for arbitrary compilations or all ECDLP algorithms, and no `O(n^(1/3))`/ECDLP claim is made or supported.
- One sentence in the option is literally false (`"any even-parity relation"` is eligible) and several qualifiers should be tightened. None changes the obstruction results or the stopping decision.

## 1. Definitions and theorems: verified

### Even delta-matroid and symmetric exchange

The definition (nonempty `F`, uniform parity `p`, and for all `X,Y in F`, `u in X Δ Y`, exists `v in (X Δ Y)\{u}` with `X Δ {u,v} in F`) is the standard same-parity/even delta-matroid definition and matches CODEX Priority 6. The script's `dm_check` implements it exactly (including nonemptiness and both parity values). Positive controls verify: all-even subsets of 4 wires (`|F|=8`), path `P4` matching family (`|F|=5`), and gadget positives `XOR2`, `XOR3` (4-bit all-even-weight relation), `EQ2`.

Minor wording nit: §1.1's "allowing both parities is equivalent up to twisting by a fixed element" is ambiguous. The formal definition correctly requires a single common parity `p in {0,1}`; twisting toggles the common parity, it does not permit mixed-parity families.

### Theorem 1 (WSE projection obstruction)

Statement and proof are sound for **any finite auxiliary set `A`** and any even delta-matroid `F'` on `V ∪ A` projecting onto `R`:

- Lifts `X̃, Ỹ in F'` exist for `X,Y in R`; `u in X Δ Y` implies `u in X̃ Δ Ỹ`.
- Symmetric exchange in `F'` supplies `ṽ in (X̃ Δ Ỹ)\{u}` with `X̃ Δ {u,ṽ} in F'`.
- If `ṽ in V`, projecting gives `X Δ {u,v} in R` (case (i)); if `ṽ in A`, projecting gives `X Δ {u} in R` (case (ii)).

The `wse_check` implementation matches this inclusive disjunction and excludes `v = u`. WSE witnesses printed for `EQ3`, `EQ4`, `AND2`, `OR2`, `NAND2`, `MAJ3`, `HALF_ADD`, `FULL_ADD`, `MUX`, `CNOT_COPY`, `CSWAP`, `MUL2` are valid; therefore no single even delta-matroid relation on `V ∪ A` with projection `R` exists for these relations for **any** `|A|`. The proof does not depend on bounded search or on the gadget's mixed parity.

**Important structural observation (supports a correction below):** if `R` is itself same-parity, case (ii) `X Δ {u} in R` can never hold because `|X Δ {u}|` has opposite parity to `|X|`. Thus on same-parity relations WSE reduces exactly to the symmetric-exchange axiom, i.e. WSE + same-parity is equivalent to `R` itself being an even delta-matroid. Theorem 1's added obstruction is only for **mixed-parity** `R`: `R` cannot itself be EDM, and WSE still rules out any auxiliary projection.

### Theorem 2 (boundary parity law)

The proof is a correct degree-parity count and needs only same-parity local relations (not exchange, planarity, or connectivity):

- For each constraint `j`, `Σ_{v in scope(C_j)} a_v ≡ p_j (mod 2)`.
- Summing over `j`: `Σ_{v in V} deg_C(v) a_v ≡ Σ_j p_j (mod 2)`.
- Internal variables have degree 2 (contribute 0 mod 2); interface variables have degree 1, leaving `Σ_{b in B} a_b ≡ Σ_j p_j (mod 2)`.

Consequences for exact-two same-parity sub-CSPs are valid **when the sub-CSP's interface `B` is exactly its declared ports** (all non-port auxiliaries occur twice inside, i.e. are internal). Then the interface relation is same-parity and any mixed-parity port relation (all listed mixed-parity gadgets) or 3-port `EQ3` fan-out is impossible regardless of auxiliary count, arity, or internal decomposition into same-parity constraints. An ineligible ("exception") constraint is unavoidable in each such gate sub-CSP.

**Degree-1 auxiliary loophole / fan-out handling: verified, with one precision note:**

- Under the at-most-two convention, internal degree-1 auxiliaries (and gadget ports of degree 1) lie in `B` and can absorb parity. This is exactly how the standalone `AND2`/`OR2`/`NAND2`/`HALF_ADD`/`CNOT_COPY`/`EQ3` decompositions avoid the external-port parity restriction. The option states this correctly.
- Under the exact-two convention, a composable gate sub-CSP cannot have hidden degree-1 internal auxiliaries: any variable occurring once inside must connect outside and is an additional boundary port. The option's degree/occurrence argument is correct, but the theorem should explicitly say "closed sub-CSP / no extra degree-1 boundary wires beyond the declared ports." An extra boundary wire is not a hidden auxiliary and changes the port relation; this is the same caveat as open item (i) (global merging).
- 3-port fan-out (`EQ3` on one producer + two consumers) has interface tuples `000` (even) and `111` (odd), so Theorem 2 rules it out in exact-two. The at-most-two binary decomposition `EQ2(x,y) ∧ EQ2(x,z)` uses `x` twice inside, leaving only `y,z` as degree-1 ports; it does not implement 3-way copy.
- 4-port `EQ4` has uniform even parity (not ruled out by Theorem 2), fails single-relation WSE (exchange witness `X=∅, Y={x,y,z,t}, u=x`), and the bounded composable (`terminal <=1`, `aux <=2`, `k<=2`) search finds none. That is correctly a bounded negative only.

## 2. Re-run and output comparison: verified

Script copied to temp and run with Python 3.13.14, deterministic seed `20261215`:

- Wall time **63.98 s**; script-reported internal runtime **63.64 s**. Original output records `TOTAL RUNTIME: 60.09 s` (the script's internal timer, not strictly wall time). Both are ~60 s and under the 2-minute limit; timing is the only variation.
- 243 output lines; all substantive lines identical to `even_delta_matroid_output.txt`. Only the six per-gadget timing values and the total runtime differ.
- Gadget table matches exactly: `XOR2`, `XOR3`, `EQ2` DM/WSE PASS; `EQ3`, `EQ4`, `AND2`, `OR2`, `NAND2`, `MAJ3`, `HALF_ADD`, `FULL_ADD`, `MUX`, `CNOT_COPY`, `CSWAP`, `MUL2` DM/WSE FAIL, with the printed table widths, `|R|`, parity sets, and failure witnesses matching the option's table and witness list.
- Controls match: random seed `20261215`, 32 relations on `w=4`: same-parity 0/32, WSE 2/32, full DM 0/32; unary `{0,1}` search positive at `k=1` with `F'={{},{x,aux}}`, `checked=1`.
- Auxiliary search counts and results match exactly: `EQ3`/`EQ4` k=1..4 (`2, 18, 450, 130050`; sum 130,520 each); `AND2`, `OR2`, `NAND2`, `HALF_ADD`, `CNOT_COPY` k=1..3 (`2, 162, 101250`; sum 101,414 each); `MAJ3`, `FULL_ADD`, `MUX`, `CSWAP` k=1..2 (`2, 13122`; sum 13,124 each); `MUL2` k=1 only (`2`), all INFEAS on the tested domain. Candidate-count formula `2 * (2^(2^(k-1)) - 1)^|R|` and the `MUL2 k=2` count `2*3^16 = 86,093,442` (not run) are correct.
- Join failures match: `EQ2⋈EQ2 = EQ3` weights `[0,3]`; `XOR2⋈XOR2` weights `[0,2,3,4]`; `XOR2⋈EQ2` weights `[0,2,3]`; all DM FAIL with parity witness. The local constraints remain eligible.

## 3. Decomposition search: independently verified

Independently re-enumerated nonempty EDM relations on scopes of size 1, 2, 3: **{1: 2, 2: 6, 3: 30}**, matching the script cache. Independently reconstructed and checked the printed positive decompositions:

- `XOR2`: k=0, one ternary relation, occurrences 1/1/1, exact projection, boundary parity P=0.
- `EQ3`: k=0, `(x,y)` and `(x,z)` equalities; x occurs 2, y,z occur 1; exact projection; odd boundary `{y,z}`, P=0.
- `AND2`, `OR2`, `NAND2`: k=3, three ternary constraints each; `x,z` each occur 2, `y,aux0,aux2` each occur 1 (aux1 occurs 2); exact projection and parity law hold (P=1 for AND2, P=0 for OR2/NAND2). All three are standalone at-most-two only; `x,z` cannot be external ports without a third occurrence, and degree-1 auxiliaries absorb parity.
- `HALF_ADD`: k=2, three ternary constraints; `a,b,s` occur 1, `c,aux0,aux1` occur 2; exact projection (4 solutions), odd boundary `{a,b,s}`, P=0, parity law holds. The carry `c` is internal degree 2 and cannot be exposed as a fourth port without a third occurrence (Theorem 2).
- `CNOT_COPY`: k=0, `EQ2(c,c2)` and ternary XOR2 on `(c,x,y)`; c occurs 2, `x,c2,y` occur 1; exact projection; parity law holds. Standalone only because `c` is internal degree 2.

Bounded negatives reproduce with identical node counts: `MAJ3` 121,374; `MUX` 123,310; `FULL_ADD` 248,662; `CSWAP` 253,686 (all NONE for `k<=3`, `<=3` constraints, arity `<=3`, at-most-two). `EQ4` composable search (`terminals <=1`, `aux <=2`, `k<=2`): `k=1` candidates 370 / leaves 373 / none; `k=2` candidates 702 / leaves 12,709 / none. `MUL2` decomposition search not run (candidate set too large). These are finite-domain negatives only; no global multi-constraint impossibility is claimed for `MAJ3`/`MUX`/`FULL_ADD`/`CSWAP`, and none is proven here beyond the exact-two composable obstruction of Theorem 2. Search implementation was inspected: nondecreasing constraint choices, occurrence limits, target-coverage pruning, and exact projection checks are sound.

## 4. Cost accounting and stopping rule: verified with qualifications

- `T_total = C_realization + 2^r * poly(S)` matches CODEX Priority 6; `2^r` branches and `poly(S)` solver work are accounted. Memory/branching and verification remarks are reasonable.
- Table cost `Theta(2^w)` and necessary budget `max(r, w_max) <= b/3 + o(b)`: arithmetic is consistent **under the full explicit truth-table encoding** (`S >= 2^{w_max}`), and the option notes the `log(#constraints)` term. Strictly, the necessary condition is `r <= b/3 + o(b)` and `w_max + O(log m) <= b/3 + o(b)` for `m` constraints; the stated `max(r,w_max)` form suppresses `log m`. For the scalar-multiplication circuit `m` is polynomial in `b`, so `log m = O(log b) = o(b)` and the budget is unaffected.
- Primitive counts and table reproduce:
  - Single schoolbook multiplication: `G = b^2`; `b^2 > b/3` for all `b>=1` (ratio `3b`).
  - Ladder scalar-bit round: `10` field mults, `10` field add/sub, `4` word muxes; `r >= 10b^2 + 10b + 4b = 10b^2 + 14b`; ratio vs `b/3` is `30b+42`. Table values for `b=6,7,8,9,10,11,256` match (`36/444`, ..., `65536/658944`).
  - Bundled trade-off under gate-cover accounting: `r >= G/W` and `poly(S) >= 2^W` gives exponent `>= min_W (G/W + W) = 2*sqrt(G)`. Single mult: `2b` (ratio 6 vs `b/3`); ladder round: `2*sqrt(10)*b ≈ 6.32b` (ratio ≈18.97). Values (`b=6: 12/37.95`; `b=256: 512/1619.09` vs threshold `85.33`) are correct.
- Caveat: `r >= b^2` and the "`Theta(b^2)` unavoidable" phrasing are **primitive/separate-gate accounting** statements plus the bundled gate-cover model, not a fully general lower bound for arbitrary circuits. The option states this in §5.3 caveats; §5.2/§6.4 should carry the same qualifier ("at the primitive/composable-gate accounting level"). Counting only AND gates omits carry/adder/mux and possible fan-out exceptions, so the unbundled count is conservative in that direction.

## 5. Corrections / clarifications needed

These are wording/scope fixes; none overturns the theorems, reproduced results, or stopping verdict.

1. **False sentence in §6.1:** "`XOR2`, `XOR3` (any even-parity relation), and `EQ2` are eligible." Literally, not every relation whose feasible sets have even weight is an even delta-matroid (e.g. `EQ4 = {0000,1111}` is all-even and fails exchange/WSE). Replace "(any even-parity relation)" with "the XOR parity-check relations (equivalently the all-even-weight relations on their scope)" or similar.
2. **Random-control interpretation (§2, §3.1):** the sentence "2 of 32 random relations ... pass WSE but fail the full delta-matroid exchange check" is wrong: all 32 fail same-parity (`0/32`), and those 2 WSE passers are mixed-parity (inspected `|F|=11` and `|F|=12`, both non-uniform parity); `dm_check` returns at parity before testing exchange. State that WSE alone omits the parity requirement, so WSE is necessary but not sufficient only for that reason; for same-parity relations WSE is exactly symmetric exchange (independently checked: among all 255 nonempty same-parity families on `w=4`, 0 pass WSE while failing DM, as the general argument predicts).
3. **`S` / table-size wording (§5.1 and script output):** "`S = sum_j |R_j|` (number of listed tuples)" conflicts with "explicit tabulation costs `Theta(2^{w_j})` per scope" for sparse relations (e.g. equality relations have only 2 satisfying tuples). Define `S` as total explicit **truth-table** size `Σ_j Theta(2^{w_j})`, or explicitly state full-table encoding is assumed; otherwise `S >= 2^{w_max}` and the `w_max <= b/3` budget need not follow for sparse tuple lists. Also state `w_max + O(log m)` rather than only `w_max` when suppressing the constraint-count term.
4. **Exception-count qualifiers:** in §5.2 ("gives `r >= b^2` exceptions") and §6.4 ("`Theta(b^2)` unavoidable"), add "at the primitive-gate / separate-gate accounting level"; the bundled `G/W + W` bound is a gate-cover accounting model, as §5.3(a) already admits, not an unconditional lower bound for arbitrary global exception relations.
5. **EQ4 search scope (§2 line 88):** "bounded search finds no at-most-two realization at `k<=2`" should read "no composable (`terminal <=1`) realization at `k<=2`". The script searches `ext_max_occ=1` for terminals; an at-most-two search with terminal degree 2 was not run for EQ4 at `k<=2`. §4.2/line 207 states the correct domain.
6. **Exact-two precise wording:** state in Theorem 2's consequences that a "composable gadget" sub-CSP has no degree-1 boundary wires other than its declared ports (all auxiliaries occur twice inside). Any extra degree-1 wire is an additional port connected to the rest of the circuit; this is the boundary of the global-merge open item (i), not a hidden auxiliary.
7. **Runtime wording (§ header):** "final output-file wall time 60.09 s" is the script's internal `TOTAL RUNTIME` (timer started after import); observed rerun wall time was 63.98 s (internal 63.64 s). Still ~60 s and under the 2-minute limit; call it "script-reported runtime" if precision matters.

## 6. Caveats/qualifiers confirmed present

- Theorem 1 rules out only a **single relation** `R'` on `V ∪ A` projecting to `R`; it explicitly does **not** rule out a conjunction of several eligible constraints (and indeed at-most-two conjunctions exist for AND/OR/NAND/HALF_ADD/etc.).
- At-most-two decompositions are **standalone only**: they use degree-1 auxiliaries and/or degree-2 external ports and are not composable exact-two gadgets. The option states this correctly.
- Bounded decomposition negatives (`MAJ3`, `MUX`, `FULL_ADD`, `CSWAP`, `EQ4`, and `MUL2` not run) are finite bounded searches, not global impossibility claims; the option says so. Exact-two composability is separately blocked by Theorem 2 (and `EQ4` remains open beyond the bounded search).
- `MUL2` single-relation search ran only `k=1`; `k=2` (86,093,442 candidates) is explicitly marked not run; Theorem 1 supplies the all-`k` obstruction.
- Planarity of any global incidence graph was **not tested**; the local obstructions apply independently of planarity, and planarity remains an untested additional requirement for the KKR planar solver.
- No `O(n^(1/3))` or ECDLP algorithm claim is made; the work is a negative/stopped route with target budget `2^{b/3+o(b)}` used only as the stopping benchmark.

## Bottom line

Verified: definitions, exact checkers, Theorems 1-2 and their proofs, unbounded single-relation obstruction, at-most-two vs exact-two distinction, degree-1 auxiliary loophole, fan-out handling, rerun reproducibility (~60 s), all controls, all bounded search counts/results, decomposition positives/negatives, and cost arithmetic.

Corrections needed are wording/qualifier fixes only (principally the false "(any even-parity relation)" phrase, the random-control WSE interpretation, `S`/table and exception-count qualifications, and the EQ4 search-domain wording). **The negative/obstruction verdict and stopping decision stand under the stated exact-two/primitive-gate/explicit-table accounting model.**
