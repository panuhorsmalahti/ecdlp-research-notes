# Independent Audit: CODEX9 Interval Pruning / Shell Functional and Binary-DLP Transfer Theorem

**Audited files:** `CODEX9_INTERVAL_PRUNING_OPTION.md`, `codex9_interval_pruning.py`, `codex9_interval_pruning_output.txt`, `BINARY_DLOG_TRANSFER_THEOREM.md`, `binary_dlog_transfer_toy.py`, `binary_dlog_transfer_output.txt`, and `RESEARCH_LOG.md` §§299/303. Both outputs were decoded as UTF-16LE. No existing workspace file was modified; the two scripts were rerun to a temp location and all non-timing output lines matched the recorded outputs.

## Overall verdicts

| Area | Verdict | Summary |
|---|---|---|
| CODEX9 Route (a): interval pruning | **PASS with one numeric correction + scope caveat** | Algebra, leaf counts, pruning totals, and no-uniform-saving argument for the relaxation check out. One d=4 leaf-bound claim is overstated; the script samples only one common leaf due to premature `break`s. |
| CODEX9 Route (b): shell cutoffs | **PASS (exact grid), heuristic only at A=16** | All nine requested `H_min`, certificates, `H_paper`, coverage counts, and `gamma_eff` values verified. A=16 is one-prime modular screening only; `gamma -> 2` is evidence, not proof. |
| CODEX9 leading constants | **PASS after correcting one prose formula** | `alpha^2`, `F_{u,v,w}`, and every scenario constant are correct. The stated `log_2 Y=(1/sqrt(12))X` relation is wrong for general `alpha`. |
| Binary-DLP transfer (a–e) | **PASS; minor rigor/wording corrections** | No transfer to ECDLP is supported. (a),(e) generic; (b),(c) binary-field multiplicative mechanisms; (d) abstract comparison lemma only. Prop. 2.4 is worded almost tautologically; O/Ω and unit-condition wording need tightening. |
| Binary toy diagnostics / cost | **PASS** | Counts, planted decoder, negative controls, quartic/circle geometry, Z/15 controls all match. Under the document's `d=2n` scaling, `Omega(n^4)` columns, `Omega(n^6)` rows, `Omega(n^8)` memory entries (indeed Theta) and incompatibility with `B=n^{1/3}` / `B_6=n^{1/6}` are correct. |
| Disclaimers | **PASS** | No `O(n^{1/3})`, practical ECDLP, sub-rho, or ECDLP algorithm overclaim found in either document or log §§299/303. |

---

## 1. CODEX9 interval pruning

### Verified

- **A1 exact conditioning.** `M=10^4` gives exact `min=0`, determinant bit length 31, `cond_2 ~ 1.062e8`, `max diag(M^{-1})=72/305`; conditioning scales as `M^2` with `O(log M)` rational bit growth.
- **A2 small sum.** Exact support `z=0,1`; value `1.69465423884133+0.225706844271226i`. All `121` leaf sums match the smoothed sum to `1.568e-61`; smoothing error `9.964e-24 <= 2.958e-22`; envelope `0/121` failures, max ratio `4.679e-4`. Pruning budget `2^-12`: `NG=121`, visited `93`, pruned leaves/subtrees `28`, actual omitted `1.608e-9`, certified IV bound `2.381e-4 <= 2.441e-4`.
- **A3 generic wedges.** d=2: `NG=225`, visited `41` (`18.2%`), pruned leaves `184`, subtrees `72`. d=4: `NG=50625`, visited `9751` (`19.3%`), pruned leaves `40874`, subtrees `2136`; both IV checks true.
- **A4 ties and counts.** d=2 `J=6,7,8`: `NG=169,225,289`, visited `80,99,119`, common-side leaves `49,64,81=(J+1)^2`, no common prefix pruned, min common bound `785.8`; `log(common)/log(NG)=0.7587,0.7679,0.7755`. d=4 near-parallel `M=16,J=6`: `NG=28561`, visited `15402`, pruned `13159`, common leaves `2401=7^4`, `x_i(z*)=0` exact, no common prefix pruned. All match the recorded output.
- **Gaussian envelope / mass bound.** The bound `sum_z exp(-pi(z-z0)^T M(z-z0)) <= prod_r(1+sqrt((M^{-1})_{rr}))` is valid (Poisson/conditional-variance one-dimensional theta bound), and the implementation's use of `U_P=max diag(M_P^{-1})` plus exact rational minima is sound.
- **Requested shell grid.** All verified:
  - `A=2,B=5`: `H_min=1,2,3` (`h=1,2,3`), `H_paper=33,66,100`, cover `1,2,3`, `floor B^1.5=11`.
  - `A=4,B=17`: `H_min=5,10,31`, `H_paper=385,770,1156`, cover `5,10,15`, target `70`.
  - `A=8,B=65`: `H_min=29,98,477`, `H_paper=5633,11266,16900`, cover `25,50,75`, target `524`.
  - Orbit row counts `2,3,4; 5,15,35; 17,153,969` and all `gamma_eff` values match.
  - Exact weight supports/denominator bits match the table; exact dual certificates at `H_min-1` match. For `A=8,h=3`, 8 modular primes are genuinely needed for CRT, weights have support `478/478` and 71-bit max denominator, and at `H=476` modular ranks `477` vs `478` plus a nonzero `478x478` augmented minor mod `10^9+7` prove exact rational inconsistency.
  - Planted Example 6.2 counts `(1,0,0)` / `(0,1,48)`, identity on 25 labels, and norm-shell transform over `1177` tuples verified. Zero-row and random-target controls verified.
- **A=16 probe arithmetic.** `H=136` (`h=1`: `gamma=0.8853`, ratio `0.00206`) and `H=1472` (`h=2`: `gamma=1.3145`, ratio `0.02229`); h=2 ratios `0.02320 -> 0.02229`, h=3 ratios `0.10727 -> 0.11290`. Correct as modular screening data.
- **Leading constants.** Formula `alpha^2=max(v,u-v)/w` and both cases for the minimum are correct. Scenarios: `(10,6,1/2)->2sqrt3=3.4641`; `(10,5,1/2)->sqrt10=3.1623`; `(10,6,1/4)->sqrt6=2.4495`; `(10,5,1/4)->sqrt5=2.2361`; `(10,4,1/2)->5/sqrt3=2.8868`. Thus shell `gamma=1.5` gives `v=5,w=1/2 -> sqrt10=3.1623`, **not** `sqrt6=2.4495`, and only shell `gamma=1.5` plus `w=1/4` gives `sqrt5`.

### Corrections / limitations

1. **Wrong `log_2 Y` scaling in the exponent derivation (doc §7, line 532).** With `X=sqrt(b log_2 b)` and `d ~ alpha sqrt(b/log_2 b)`, one has `log_2 Y ~ b/d = (1/alpha)X`, **not** `(1/sqrt(12))X` for general `alpha`; the latter is only the baseline value at `alpha=sqrt(12)`. Using a fixed `(1/sqrt(12))X` would not yield `max(u/alpha, v/alpha+w alpha)`. The formula (C.1), optimizer, script Part C, and all table constants are unaffected and correct once this line is fixed.
2. **False "every common leaf" bound in the d=4 toy (doc §3, line 260; script lines 461–478).** The script's four nested loops each `break` after one iteration, so it evaluates only the all-coarse common leaf (`8.637e5`), not the minimum over all `2401` common leaves. Actual minimum is `434,619.6757` at the all-finest-left common leaf (`mu=0`, `U=65/21636`). This is still far above budget `2.441e-4` (and a rigorous universal lower bound is `25^4=390,625` because mass factor `>=1`), so all `2401` leaves still survive and the conclusion stands. Output wording "a common leaf IV bound >= 8.637e5" is technically true; the note's "every ... at least 8.6e5" is false.
3. **Pruning certification wording (doc §2, lines 144–153; script `try_prune`).** Per-node pruning uses float heuristics, and subtrees with tiny float bounds skip the per-node IV check; the final pass recomputes an IV bound for every accepted prefix and checks the total (`<=2.44e-4` true in all reported runs). Thus the reported totals are certified collectively after the fact, not by every individual decision; the note's final-sum recheck is the essential safeguard and should be kept explicit.
4. **Scope of the counterexample.** The d=2/d=4 examples are synthetic quadratic/affine instances proving that the completed-square relaxation has no uniform worst-case saving on arbitrary feasible real boundary ties. They are not shown to be realizable as actual §6.3 all-middle slope-block data; the "no structural nondegeneracy" statement is plausible but the actual-application realizability is an extra assumption. Line 18's shorthand "on all-middle groups" should be read with that caveat.
5. **A=16 is screening only.** `H_min=136,1472` are first-consistency values for one prime (`p1`), with no second prime and no exact rational certificate; the ratio/crossover argument (`c_2~0.022 -> B~2000`, `c_3~0.11 -> B~80`) is a heuristic trend from two points per `h`, and the note mostly says so. The nine-cell exact claims are unaffected.

---

## 2. Binary-DLP transfer theorem

### Verified

- **(a) Common-unit congruence (Prop. 2.1).** Correct generic cyclic-group statement and converse: `x_g X = x_h mod L` determines `X mod L/gcd(x_g,L)` when solvable. Toy checks all 24 units mod 35, nonunit `(5,10)` period 7 with 5 solutions, failure `(5,3)`, separate-unit mismatch, and E(F_101) order 107 (`G=(78,4)`, `Q=(28,28)`, `k=37`). No field/curve content; transfers only as a conditioning step after scaled logs exist.
- **(b) Trace-subset interpolation (Prop. 2.2).** Correctly identifies reliance on `J^*` multiplicative structure, Frobenius as exponentiation, base-`q`/`s` digit decomposition, and the Artin–Schreier trace subset. Elliptic target group law is additive; Frobenius is identity on rational points and additive on extension points, with no digit-shift structure. Caveat that this does not rule out unrelated ECC algorithms is explicit.
- **(c) Auxiliary quartic/plane sections.** Correctly framed as geometry on an auxiliary small-field curve `E/k`, producing relations among logs in `J^*` via `Lambda:J^* -> Z/L`; no algebraic-group homomorphism to `G_m` carries target point logarithms. `E(F_{2^b})` does not repair this.
- **(d) Weighted incidence/2x2 minors.** Transfers only as abstract self-pairing linear algebra; the specific `L*unit` coefficient and comparison geometry do not supply ECDLP equations. Z/15 positive control and L=2 nonunit-norm negative control both match.
- **(e) Composite-ring elimination / primitive selection.** Generic over `Z/L`; prime-order target `n` makes most gcd/composite machinery trivial and creates no relations/decoder.
- **Norm-vs-trace toy (Prop. 2.3).** `E/F_11: y^2=x^3+x+6` has `#E(F_121)=143`, `#E(F_11)=13`; norm `F_121^* -> F_11^*` identity and kernel invisibility verified; trace kernel has 10 nonzero points, `G` has 11 preimages (10 non-rational), equivariance and target-point/blocked-decoder behavior match.
- **Trace-subset decoder toy (Part 2).** Minimal admissible parameters `d=2,s=64,q=4096,k=F_{2^12},J=F_{2^24}`, `|Omega_c|=2024>256`, `e0=12`, `N=16777215` all correct. T1/T2 ranks, root residues, shifts `12695187`/`8525858`, degrees `64`/`66`, digits, and exact recovery of `12345678` and `16777214` reproduced. Single-entry corruption is honestly reported as still decoding (first rank `257/257`, second `256`, degD `65`), not an integrity check; bulk-random and pseudorandom tables are rejected at rank `257`; below-threshold `s=16` run (`x=40000`) is correctly labeled a hypothesis-violation diagnostic, not a theorem counterexample.
- **Char-2 geometry / Z15 (Part 3).** `E/F_4: y^2+xy=x^3+1` has `#E(F_4)=8`, `#E(F_16)=16`; found `Q=(0,1)`, `P=(8,7)` with `pi(P)-P=Q`, `alpha=8`, `beta=15` both degree 2. Quartic image has 16 distinct points (injective), implicit system rank 8/nullity 1, coefficients in F4, vanishes on all 16 points, zero **F16-rational** singular points. All 85 Hermitian forms have total multiplicity 5; 68 split `(1,1,1,1,1)`, 17 rank-1 `(5)`; plane-section counts `{0:32,1:26,2:8,3:6,4:13}` all `<=4`. Z/15: orthogonality, `Psi^T Psi=15=15*1` (unit), Gram symmetry, true projection `(1,2,3)`, lambda=7 minors zero, elimination over 18 vars/45 rows all proportional, residual modulus 1, saved `[15]`, unit column `[8,1,9]` all match. Negative L=2 control fails proportionality exactly as predicted.
- **Cost scaling.** Under the document's explicit `d=2n` scaling: `s=Theta(n)`, `q=s^2=Theta(n^2)`, `c=Theta(q^2)=Theta(n^4)` columns (indeed `p_b(x)` variables alone give `q^2+1`), `a=Theta(q^3)=Theta(n^6)` rows, dense generator `B` memory `Theta(c^2)=Theta(n^8)` entries (`Omega(n^8 log n)` bits). Incompatible with `B=n^{1/3}` and `B^2=n^{2/3}`, and vastly above `m=6, B_6=n^{1/6}`; bit-length matching `ell=log_2 n=b` only yields logs in unrelated `J^*` of order `n^{Theta(log log n)}`, with polynomial-in-`b` dimensions but no target ECDLP map. Thus no compatibility claim survives in either scaling.
- **Caveats / disclaimers.** The theorem says it is a structural obstruction study, not a lower bound against all ECDLP algorithms; toy caveats (tiny fixtures, not full circle system, not a general proof verification) are explicit. No overclaim of `O(n^{1/3})`, sub-rho, or practical ECDLP found.

### Corrections / limitations

1. **Prop. 2.4 wording is circular/too weak.** The sentence "If solutions ... satisfy `d_a d'_{a'}=d_{a'}d'_a`, then the projection module is controlled..." assumes the proportionality/minor conclusion rather than deriving it from the three pairing identities; precise lifted error equations (`M_r p - d_r Psi = L e_r` etc.) are needed. The toy's positive instance (`M_r=c_r M_base`, `W=I`) has proportionality by construction and does not exercise a general self-pairing deduction; the negative control only confirms the `L*unit` hypothesis is needed.
2. **O/Omega notation in Prop. 2.5 and cost table.** `c=O(q^2)=Omega(n^4)`, `a=O(q^3)=Omega(n^6)` should be `c=Theta(q^2)=Theta(n^4)`, `a=Theta(q^3)=Theta(n^6)`. More importantly, "each `O(q)=Omega(n^2)` nonzeros" (and table "`Omega(n^2)` nonzeros/row") is false as a lower bound: row sparsity is at most `q+5=O(q)=O(n^2)`, not at least `Omega(n^2)`. The headline lower bounds `Omega(n^4)` columns, `Omega(n^6)` rows, `Omega(n^8)` dense-`B` entries remain correct.
3. **Unit-condition shorthand.** Verdict item 4 says `q,q+1,m,rho` "already fail" invertibility mod `n`; not every named quantity necessarily vanishes for a given odd prime `n` (e.g. `q=s^2` is invertible mod odd `n`). What fails unavoidably is the Zhang hypothesis that all small counts are units and primes of `L` exceed `2q`: `2d=4n=0 mod n`, `n=Theta(sqrt(q)) << 2q`, and prime `n` has no small-prime cofactor to strip. Prop. 2.5's fuller "can vanish ... for some q" wording is better; align the verdict.
4. **"No homomorphism" shorthand (Prop. 2.5 item 2).** Literally an abstract group homomorphism `E(F_p)->J^*` could exist as groups; what is absent is an algebraic/known computable homomorphism compatible with the table/linear-factor construction (as Prop. 2.3 correctly states for algebraic-group maps). Rephrase to avoid a literal group-theory overstatement.
5. **Determinism wording (binary header line 16).** Several per-step timing values are printed, not only the final runtime line; all non-timing numerical lines are deterministic.

---

## 3. Reproducibility checks

- `codex9_interval_pruning.py` rerun exit 0, internal runtime `23.81 s` (recorded `20.29 s`), wall `24.03 s`; all deterministic result lines matched; only embedded timing values differed. Part B line is cumulative, so "Part B (20.2 s)" in the note is not a standalone Part B duration (Part C is ~0.1 s).
- `binary_dlog_transfer_toy.py` rerun exit 0, internal runtime `15.99 s` (recorded `13.08 s`), wall `16.17 s`; all non-timing lines matched.
- Independent recomputation confirmed the 8-prime CRT count for `A=8,h=3` and the corrected d=4 minimum common-leaf IV bound `434,619.6757`.
- RESEARCH_LOG §§299/303 accurately summarize the documents/outputs and preserve the no-transfer/no-`n^{1/3}`/no-ECDLP overclaim boundary; §303 inherits the note's scope shorthand but contains no additional numerical contradiction.

**Bottom line:** Both deliverables are mathematically useful and correctly stop the claimed lines, with exact finite certificates/diagnostics and honest disclaimers. Fix the `log_2 Y` scaling sentence and the d=4 "every common leaf >= 8.6e5" claim (actual min `4.346e5`, still safe), and tighten the Prop. 2.4, O/Omega, unit-condition, and homomorphism wording in the binary note; none of these changes the main verdicts.
