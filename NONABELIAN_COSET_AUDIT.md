# Independent audit: NONABELIAN_COSET_OPTION.md / nonabelian_coset_toy.py / nonabelian_coset_output.txt / RESEARCH_LOG.md §181

**Date:** 16 December 2026  
**Auditor scope:** independent proof check, temp-file rerun, and adversarial review of claims, implementation, finite-size caveats, cost model and stopping verdict.  
**Files audited (read-only):** `NONABELIAN_COSET_OPTION.md`, `nonabelian_coset_toy.py`, `nonabelian_coset_output.txt`, `RESEARCH_LOG.md` §181.  
**Only file created by this audit:** `NONABELIAN_COSET_AUDIT.md`.

## Overall verdict

**The central negative verdict stands** for the tested finite class: no nonempty relation preserved by a common nontrivial Maltsev operation survives the minimal addition-plus-multiplication gadget on the tested arithmetic monoids, multiplication already fails alone on every tested monoid with non-invertibles (and on nonabelian group multiplication graphs), pins/copy/fanout do not create a common nontrivial preserver, and the tested nonabelian coset couplings reduce to abelian quotients or automorphism-twisted copies.

However, the audit found **one substantive mathematical wording error** (the Landau/exponent and `O(polylog p)` argument in §5), **one scope overclaim** (S3×Z2 is included in the Goursat-classification claim although only S3 and A4 were classified, and only for arity-2 `G×G`), **one code/output discrepancy** (Section 4C loops over 17 operations rather than the claimed 19 BIG operations; the reported compatibility counts remain correct after an independent full-19 check), and several wording/scope corrections. None overturns the negative verdict. No `O(n^(1/3))` or ECDLP claim is made or supported.

## 1. Rerun and reproducibility

- Command run from `workspace`: `cmd /c "python nonabelian_coset_toy.py > %TEMP%\nonabelian_coset_audit_rerun.txt"` (Python 3.13.14, numpy 2.5.5, same as recorded).
- Rerun output: **437 lines**, exit 0; **byte-for-byte identical to `nonabelian_coset_output.txt` after normalizing only the `Runtime:` line**.
- Internal runtime: **14.17 s** rerun vs **15.75 s** recorded (timing variation only; all counts deterministic, seeded).
- No existing workspace file was modified.

## 2. Verified formalization and proofs

### 2.1 Definitions, pins, copy/fanout, multi-sorted compatibility

- §1.1 multi-sorted preservation definition, Maltsev identities `m(x,x,y)=y`, `m(x,y,y)=x`, and idempotence `m(x,x,x)=x` are correct.
- **Pins:** every Maltsev operation preserves singleton `{c}` since `m(c,c,c)=c`; for a nonempty pinned relation, preservation is equivalent to preservation of its projection onto free coordinates (the pinned coordinate always maps to `c`, and every projected tuple lifts uniquely). The script's raw-vs-projected checks are valid. The caveat that pinning changes the relation and hence the preserver set is correct.
- **Copy/fanout:** diagonal relations `{(x,x)}`, `{(x,x,x)}` are preserved by every idempotent operation, hence by all Maltsev operations. Correct.
- §1.3 encoding graph `D_phi = {(a,phi(a))}`: preservation by `(m_A,m_B)` is exactly `m_B(phi(x),phi(y),phi(z)) = phi(m_A(x,y,z))` for all `x,y,z`, i.e. isomorphism of ternary algebras. Relabeling transports operations by conjugation and preserves preservation counts. Correct.

### 2.2 Coset characterization (Theorem 1)

- Correct for **nonempty** `R ⊆ H^t`, including nonabelian `H` and coordinatewise products.
- Forward direction: for `x=ak_1,y=ak_2,z=ak_3`, `xy^{-1}z = a(k_1k_2^{-1}k_3) ∈ aK` (the `a^{-1}a` cancellation is valid).
- Converse: translating by `b∈R` gives `K=b^{-1}R` containing `e^t`; preservation of `R` gives preservation of `K`; with `m(e,x,e)=e x^{-1} e=x^{-1}∈K` and `m(x,y^{-1},e)=x(y^{-1})^{-1}e=xy∈K`, `K` is a subgroup and `R=bK`. Valid.
- The empty relation is preserved vacuously by all operations and is correctly excluded from the theorem's “nonempty” hypothesis.
- The coordinatewise extension to separate groups on each coordinate is valid; the multsorted relation characterization and compatibility condition are correct.
- The claim that CSPs with a common Maltsev polymorphism are polynomial-time solvable is standard (no solver is implemented in this study, and §7.4 says so).

### 2.3 Addition-graph uniqueness (Theorem 2)

- Preservation of `R_add={(x,y,x+y)}` on a finite abelian group `A` is exactly additivity `m(u+v)=m(u)+m(v)` for `u,v∈A^3`.
- Additivity forces `m(u_1,u_2,u_3)=f_1(u_1)+f_2(u_2)+f_3(u_3)` with `f_i(0)=0`; the Maltsev axioms then force `f_3=id`, `f_1=id`, `f_2=-id`, i.e. the unique Maltsev preserver `m(x,y,z)=x-y+z`.
- Valid for `Z_2,Z_3,Z_4,V_4` (in fact any abelian group). Hence on `Z_4` and `V_4` the unique Maltsev preserver is established among **all `4^64` ternary operations**, not merely BIG, as claimed. The exhaustive 64-map and 4096-map enumerations are consistent and exact.

### 2.4 Multiplication-graph nonexistence (Theorem 3)

- Preservation of `R_mul={(a,b,ab)}` on a finite monoid `M` with identity is exactly multiplicativity `m(uv)=m(u)m(v)` on `M^3`.
- `m(1,1,1)=1` by idempotence; with `f_i(x)=m(...,x,...)`, multiplicativity gives `m(x,y,z)=f_1(x)f_2(y)f_3(z)`. The Maltsev axioms force `f_3=id`, `f_1=id`, and `f_2(y)y=1` for all `y`, hence every element is invertible. Therefore any finite monoid with a non-invertible element has **no** Maltsev polymorphism of its multiplication graph. Correct.
- For a group `G`, the same identities force `m(x,y,z)=xy^{-1}z`; this preserves `R_mul` iff `G` is abelian (the surjective images `f_1(G)=f_3(G)=G` commute). Nonabelian groups have no Maltsev polymorphism. Applies to `Z_m`, `F_q` (with `0`), Boolean AND, 2-bit bitwise AND, `S_3`, `A_4`, `S_3×Z_2` multiplication graphs. Correct.
- Minor wording: in Theorem 3(2), “the unique polymorphism is `xy^{-1}z`” should say “the unique **Maltsev** polymorphism” (there are many non-Maltsev homomorphisms preserving the graph). Also “not cosets of subgroups for any `t`-coordinate relation” should be stated as “not a coset of any subgroup of `G^3`” for the fixed group structure.

### 2.5 Counts, controls, and scope verified

- **D=2:** 256 ternary ops, 4 Maltsev; XOR all-256=8 / Maltsev=1; AND all-256=9 / Maltsev=0; both arbitrary ops=4 (3 projections + constant-0), both Maltsev=0; all 27 pin patterns correct (XOR single pin 0 gives copy all 4, pin 1 gives anti-copy ops `[1,2]`, 4 empty patterns; AND unpinned and z=0 give 0 of 4 Maltsev, remaining nonempty patterns ≤2 tuples all 4, 6 empty). Independent recomputation confirmed these counts.
- **D=3:** `3^12=531441` all Maltsev operations exactly generated; `R_add3`=1 survivor (`x-y+z mod 3`), `R_mul3`=0, `mul3` pinned `z=0` (5 pairs) 0; pinned counts (`81`, `729`, `236196`, `118098`, `531441` as applicable) match. Theorem 2 also independently proves uniqueness for `R_add3` among all ops; Theorem 3 proves `R_mul3` failure for all ops.
- **D=4:** full `4^64` is explicitly not enumerated; 4 lifts, 16 relabeled lifts, 4 group heaps (3 cyclic-Z4 + 1 V4), BIG=19; `R_add4`=1 (`x-y+z mod 4`), `R_addV4`=1 (`x⊕y⊕z`), `R_mul4`/`R_mulF4`/`R_bitand`=0 in BIG and 0 among all `4^64` by Theorem 3; `R_zero4` (8 pairs) and `R_zeroF4` (7 pairs) are 0 in BIG only and the document/note correctly caveats this (but see correction 5 below for the output checklist wording). 64 `Z_4`-linear maps → exactly 1 Maltsev `(1,3,1)`; 4096 `F_2`-linear maps → exactly 1.
- **Multi-sorted/bit-level:** half-adder (arity 4), 2-bit adder (arity 6), 2-bit multiplier (arity 8) each have 0 Boolean Maltsev preservers and 0 per-wire assignments over `4^4,4^6,4^8`; XOR per-wire assignment unique `(2,2,2)`; AND per-wire 0. Numpy enumeration logic is exact (see §3).
- **Dimension-2 compatibility:** mathematically 16 relLifts × 19 BIG × 24 permutations = 7296 triples, with 384 compatible (all relabeled-Boolean conjugates), 0 with the unique `R_add4` survivor, 24 with the `R_addV4`/XOR survivor. **Independent check over full BIG(19) confirms 384/0/24**, but the actual script Section 4C loop iterates only 17 operations (see correction 3).
- **Quotient graphs:** `S_3→Z_2` sign, `Z_4→Z_2` parity, `A_4→A_4/V_4≅Z_3` each have exactly 1 compatible target operation (XOR, XOR, standard Z3 op) **with the source operation fixed to the standard group heap** (see correction 4).
- **Controls:** 80/80 random coset positives pass; 69/80 brute-closure checked; 0/96 random negatives cosets/preserved with coset test and brute closure agreeing on all 96; affine Boolean: all 256 subsets of `F_2^3` have 52 XOR-closed (empty + 51 nonempty affine cosets), and all 307 affine cosets in `F_2^4` preserved; deterministic seeds.
- **Goursat / S3, A4:** all 72 relation-suite rows (57 cosets, 15 non-cosets) agree between exact coset test and brute `xy^{-1}z` closure; `S_3^2`: 6 subgroups, 12 `(H,N)` pairs, 60 subgroups of `S_3^2` = 36 product + 24 coupled, 584 cosets = 324 product + 260 coupled, all 584 brute-closed, independent BFS also 60, all 6 inner automorphisms permute them; `A_4^2`: 10 subgroups, 23 pairs, 216 subgroups = 100 product + 116 coupled, 6196 cosets = 2500 product + 3696 coupled, all 216 verified subgroups, 60 deterministic sampled cosets brute-closed, all 12 inner automorphisms permute them. Goursat coupling breakdown (S3: 18 abelian quotient + 6 nonabelian automorphism graphs; A4: 92 abelian quotient (36 order-2, 50 order-3, 6 order-4 V4) + 24 nonabelian automorphism graphs) matches output exactly.
- **Relabeling/generator invariance:** D=2 both perms 1/0; Z3 all 6 perms add=1/mul=0 (survivor invariant); Z4 all 24 perms add=1/mul=0 in BIG (transported cyclic heap); unit scalings `x→2x`/`x→3x` fix add graph, scale mul graph to `2uv`/`3uv`, still 0 survivors. Correct.
- **Implementation exactness:** `build_maltsev3` constructs every Maltsev operation once by free entries (rows are unique by construction); `count_preserving3` and `count_maltsev_assignments_bits` use numpy uint8/int32/boolean LUTs with exact early pruning followed by a full Python recheck over all triples for remaining candidates (≤64 / ≤200); no approximate sampling in “all ops” counts. No overflow: codes ≤3^8 or 2^8, table entries uint8. The distinct-row assertion in `build_maltsev3` (`len(...)>0`) is vacuous (code-quality nit only).

## 3. Corrections and qualification needed

1. **Substantive math wording error — Landau/exponent and `polylog` argument (§5 “Permutation-group costs” item 2, line 241; §1.4 line 64; script lines 1679–1682/output lines 403–406).**
   - “exponent is at most `exp(O(sqrt(d log d)))`” is **false as stated**: Landau's bound bounds the **maximum element order** in `S_d`, not the group **exponent** (the exponent of `S_d` is `lcm(1,...,d) ≈ exp(d)`). For example `S_5` has exponent 60 while its maximal element order is 6.
   - Even replacing “exponent” by “maximal element order”, `exp(O(sqrt(d log d))) = p^{o(1)}` does **not** follow for general `d = O(polylog p)`: with `d=(log p)^2`, `sqrt(d log d) = Θ(log p · sqrt(log log p))`, so the bound is not `p^{o(1)}`. It needs `d = o((log p)^2 / log log p)` (for example `d=O(log p)`), or simply the elementary orbit argument.
   - The clean fix is to drop the Landau aside: an element of order `p` acting on `d` points has orbits of size `1` or `p`, so `d ≥ p`; a quotient `Z_p` forces an element of order `p` (Cauchy/preimage argument), so the same `d ≥ p` applies. No exponent calculation is needed.
   - Also scope this to **permutation degree / explicit-domain materialization**. A matrix group such as `GL_2(F_p)` contains a unipotent element of order `p` with only `O(log p)`-bit matrix entries, so “no compact group representation of `Z_p` exists” would be false; the obstruction here is faithful small-degree permutation representation and explicit `D=Theta(p)` tables. The negative preservation theorem itself is representation-independent.
2. **S3×Z2 and arity-2 overclaim in Goursat claims (Option verdict line 6; §1.4 line 63; §6/stopping table line 256).**
   - Only `S_3` and `A_4` were Goursat-classified, and only for subgroups of `G×G` (arity 2). `S_3×Z_2` was used only in the relation/preservation/control tables (9 relations, positive and negative controls), **not** in the exhaustive Goursat classification. Remove `S_3×Z_2` from the claim “over S3, A4, S3xZ2 exhaustive Goursat classification shows…”, or state separately that it was not classified.
   - Qualify “every coupled subgroup / all nonabelian coset couplings are exactly abelian quotient pullbacks plus automorphism-twisted equality” as **arity-2 subgroups of `G×G` for `G=S_3,A_4`**. Higher-arity subgroups `K≤G^t` were not enumerated (the caveat §7.1 acknowledges this, but the verdict/stopping-table prose does not consistently carry the qualification).
   - S3×Z2 has a nonabelian quotient `S_3` (and central `Z_2`), so the unqualified S3×Z2 clause is not established by the run.
3. **Section 4C actually tests 17 operations, not 19 BIG operations (script lines 1092–1097, 1154–1168; output lines 208–212; Option line 140; §181 line 5166).**
   - In `section4_multisorted`, `big = sorted({z4_base, v4_base} | set(rel_lifts))` has **17** elements, not 19: `v4_base` is already in the 16 relLifts, and the two other cyclic-`Z_4` conjugates from Section 3's `group_ops` are omitted. The loop therefore executes `16×17×24 = 6528` triples, not the hardcoded/printed `16×19×24 = 7296`.
   - The audited independent rerun over full `BIG(19)` gives **384/0/24** (384 total compatible, 0 with `z4_base`, 24 with `v4_base`), identical to the reported numbers; no mathematical conclusion changes. Fix the script to build BIG with all four group heaps (or clearly label 17) so the printed 7296 is actually executed; then the option note and §181 line remain true. As currently written, the reported work count overstates the executed loop in that subsection.
4. **Quotient-graph compatibility counts fix the source operation (Option §2.4 line 141; output §4D lines 220–223).**
   - For `S_3→Z_2`, `Z_4→Z_2`, and `A_4→A_4/V_4`, the script fixes the source-sort operation to the standard group heap (`m_S3`, `z4_base`, standard `A_4` heap) and enumerates only the target-sort Maltsev operations (4 Boolean ops or 531,441 Z3 ops). The statement “graph of quotient `A_4→A_4/V_4` is compatible with exactly 1 of all 531,441 Z3 Maltsev ops” is therefore conditional on the standard source heap; it is **not** a count over all possible Maltsev operations on the `A_4` sort. State the fixed-source-heap condition explicitly. (For `S_3→Z_2`, other Boolean Maltsev target ops could plausibly be induced by other lifts on the source if arbitrary source Maltsev ops were allowed; that was not tested.)
5. **“0 preservers” / “zero relations 0” must be qualified by operation class (Option pins summary lines 88–90 and corollary line 170; output line 417 / script line 1693).**
   - In the pins summary, “0 preservers” and “1 preserver” refer to the **4 Boolean Maltsev operations**, not all 256 ternary Boolean ops. Independent check: XOR unpinned has 8 preservers of 256 (1 of 4 Maltsev); AND output-pinned-0 zero-divisor relation has **40** preservers of 256 (0 of 4 Maltsev); XOR pin-1 anti-copy has 16 of 256 (2 of 4 Maltsev). Qualify every such sentence as “among the 4 Boolean Maltsev operations”.
   - Output line 417 says “mul4/mulF4/bitand/zero relations 0” without saying the `R_zero4`/`R_zeroF4` zeros are **BIG-only**; this is inconsistent with the valid caveat in Option §7.1 and output lines 176–179. Add “zero relations: BIG-only” to the checklist line.
   - Similarly, Theorem 3's “0 preservers” for multiplication graphs is genuinely all-ops; do not let the phrase spill over to `R_zero4`/`R_zeroF4`, which remain untested outside BIG.
6. **Cost/discovery wording and universal-sounding solver claims (Option §5 lines 234–245, §7.4; output lines 424–425).**
   - “`D^(D^3)` in general; 256, 531,441 for D=2,3” conflates all ternary operations with Maltsev operations at `D=3`: `3^27` is all ternary ops on 3 points, whereas `531,441=3^12` is the exhaustive **Maltsev** class. Say “all `2^8` ops for `D=2`; all `3^12` Maltsev ops for `D=3`; unconstrained general `D^(D^3)`”.
   - “The exact solver … cost polynomial in `D`” applies to fixed-arity table/preservation checks; subgroup/coset enumeration depends on subgroup-lattice size (tiny here). Also “No executable compact solver exists…” should read “No compact solver is implemented or exhibited in this study…” (the note's §7.4 already says no claim about all future solvers; the checklist/output wording is stronger than the support).
   - “exact coset membership/subgroup algorithms need degree/domain Theta(p)” is too broad outside the explicit-table/permutation-degree model: for cyclic `Z_p`, cosets given compactly by generators/bases can be handled by linear algebra over `F_p` in polynomial bit time; that language is exactly ordinary affine addition, and multiplication still has no Maltsev polymorphism, so the negative verdict does not depend on this cost statement. Scope the cost argument to explicit domain/relation materialization and permutation-group degree.
7. **Minor wording/notation fixes.**
   - S3^2 coupled table in Option line 200: “`1` with proj `18`” should be “`1` with `|K|=18`, projections `6×6`”; projections of a subgroup of `S_3^2` cannot have order 18.
   - Option line 140 / §1.3 line 56: “binary encoding of Z_4 addition with compatible Maltsev ops is impossible” holds within the enumerated families (`m_bit` in the 16 relabeled Boolean lifts, `m_other` in the tested BIG / unique `R_add4` survivor). It is not a theorem excluding arbitrary 4-element Maltsev operations on a 2-bit sort or arbitrary multi-sorted encodings; say so. Also “V_4-type” for the 16 relabels is imprecise: only the XOR lift is the `V_4` heap; the other three Boolean Maltsev operations are non-heap.
   - Option line 5/§1.4/§5: `n ~ p = 2^b` is shorthand for `n ≍ p` and `b = ceil(log2 n)`; `p` is `Theta(2^b)`, not exactly `2^b`. Minor.
   - `build_maltsev3` line 312's distinctness assertion is vacuous (`len(set(...)) > 0`); rows are in fact distinct because free coordinates are assigned from all `3^12` tuples, but the assertion should be replaced or dropped. No effect on results.
   - RESEARCH_LOG §181 otherwise faithfully summarizes the deliverables and already carries the D4 partial, `R_zero` BIG-only, higher-arity, no-compact-solver and no-`O(n^(1/3))`/ECDLP caveats; if Section 4C is fixed to actually run 19 ops, its “7296” entry is correct; if not, it should be annotated as 17 ops executed / full-19 recheck 384/0/24.

## 4. What is not established / statistical scope

- The random controls (80 positives, 96 negatives, 12 per group) are small deterministic sanity checks, not statistical evidence; the document's finite-size caveats (e.g. all 2-element subsets of `Z_2^2` are cosets) are appropriate and should be retained.
- No conclusion is established for higher-arity subgroup lattices (`A_4^3`, `S_3^3`, etc.), for `S_3×Z_2` Goursat couplings, for all-op preservers of `R_zero4`/`R_zeroF4`, for arbitrary non-Boolean/non-tiny encodings, or for arbitrary group families. The document mostly states these caveats; corrections 2, 5 and 6 align the remaining prose with them.
- No compact solver for target size is implemented; `D = Theta(p)` explicit tables and faithful small-degree permutation representations are outside `2^{b/3+o(b)}`. This supports the stopping decision in the explicit/permutation model, while the non-preservation theorems are the robust core.

## 5. Bottom line

- **Negative verdict:** stands for the tested finite class and the stated stopping criteria. The proof of the coset characterization and the two structural uniqueness/nonexistence theorems are sound; exhaustive counts and controls were reproduced (`437/437` lines after runtime normalization; full-BIG compatibility recheck `384/0/24`).
- **Required edits before citing as final:** fix correction 1 (Landau/exponent/polylog wording), correction 2 (S3×Z2/arity-2 scope), correction 3 (17 vs 19 BIG loop), correction 4 (fixed source heap in quotient compatibility), correction 5 (“0 preservers” operation-class qualifiers and BIG-only zero relations), and correction 6 (cost/discovery wording). These are documentation/code-accuracy fixes; none changes the negative mathematical result.
