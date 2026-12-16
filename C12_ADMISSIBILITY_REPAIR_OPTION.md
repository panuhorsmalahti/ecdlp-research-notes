# C12-13: deterministic admissibility repair for composite odd blocks (`Q -> Q + [u]P`)

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 13.  
**Published baseline:** `C:\dev\ecdlp-cm-matrix-gate-sqrt6\NOTE.md` (CM matrix gate, odd-block/admissibility hypotheses, conditional `sqrt(6)` constant; `verify_cm_matrix_gate.py`, `redteam.py`).  
**Related options:** `C12_ODD_DEGREE_COVARIANCE_OPTION.md`, `C12_ODD_GENERATOR_OPTION.md`.  
**Deliverables (only these files were created):** `C12_ADMISSIBILITY_REPAIR_OPTION.md`, `c12_admissibility_repair_toy.py`, `c12_admissibility_repair_output.txt`. No existing file was modified.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| Repair move | Replace `Q` by `Q' = Q + [u]P` with a known deterministic integer `u`. Columns become `R(u) = (P, phi(P), Q+uP, phi(Q+uP))`. If `Q = [x]P` in the odd block then `Q' = [x+u]P`; a gate solution `x'` gives `x = (x' - u) mod ord(P)`. `u` is chosen, `Q'` is computed directly, and no discrete log is needed for planning or log recovery. |
| Forbidden-equation extraction | **PROVEN** for the published rank-4 degree-1 CM gate: every admissibility exception is exactly `A + uB = O` in the odd block `G_odd`, including all fixed `B=O` conditions. All Q-dependent zero fixed-base `W_t`/`W_pair` exceptions are **redundant with the nine core equations** on `G_odd` (`E1: R3=O`, six `E3` cross x-collisions, two `E4` pair-(3,4) collisions); zero-ordinate `E2` rows are empty in `G_odd` (at most 3 extra before odd-block projection). |
| Forbidden-class bound | **PROVEN:** for each equation with `B != O`, `m = ord(B)` and the forbidden set is either empty or one residue class `mod m`. For `B = O`, it is all of `Z` if `A = O`, else empty. On an interval `I_L` of `L` consecutive integers, if no all-forbidden fixed condition holds, the number of covered shifts is at most `sum_e ceil(L/m_e) <= L * sum_e (1/m_e) + K`, with `K = 9` core equations on `G_odd` (`K <= 12` including zero-ordinate rows). If all `m_e > K(K+1) = 90`, any `10` consecutive shifts contain an admissible shift. |
| Deterministic shift method | Check fixed `P`/odd-block conditions once. Scan `u = 0,1,...,L-1` incrementally; at each `u`, directly test the finite admissibility predicate (affine, `y != 0`, distinct `x`, `W_t`/`W_pair != 0`, `2P != O`). First admissible `u*` is used; no forbidden residue `r_e mod m_e` needs to be solved for large `m_e` (which could encode the target DLP). If all `L` candidates fail, the forbidden classes cover `I_L`: **stop and use the published fallback** (or another `P`/chart). |
| Can forbidden classes cover the whole search interval? | **YES — explicit examples in the toy:** (i) fixed `B=O, A=O` (`P` order 3 fixed by `phi` on j=0, or `2P=O`): all shifts forbidden; (ii) whole curve `E:y^2=x^3+2/F_7` (`Z/3 x Z/3`): all 64 `(P,Q)` pairs and all 3 shifts inadmissible; (iii) j=0 `p=13, b=4`, `P` of order 7, `Q in <P>`: collision targets `{O, +-P, +-phi(P), +-phi^{-1}(P)}` fill `<P>` (7 residues), all shifts forbidden; (iv) interval coverage without global coverage: j=0 `p=13, b=4`, `P` order 21, target `x=20`: `[0,3)` covered (`u=0` collision, `u=1` column `O`, `u=2` tangent), `[0,4)` not covered (`u=3` admissible). |
| Toy verification | **13,554 assertions, 0 failures**, deterministic stdlib runtime **4.431 s** (`c12_admissibility_repair_output.txt`). 13 small ordinary curves (j=0 and j=1728, `p <= 113`, cyclic and noncyclic odd blocks `Z/3xZ/3`, `Z/3xZ/9`, `Z/5xZ/5`, `Z/5xZ/15`, `Z/9xZ/9`, `Z/3xZ/15`, `Z/7xZ/7`), 660 `(curve,P,Q)` pairs, 4,620 interval-bound checks, exact equation-union equality, `B=O`/zero-ordinate/mixed-block/nonmember/noncyclic controls, and two full shifted-log + rank-4 gate-support runs. |
| Cost impact | Order tests on at most four actual `B`-images of `P` (factoring `N_odd`), `O(1)` admissibility tests per shift candidate, `O(1)` fixed net-base recomputation for the chosen `Q'`, incremental shifts. `q`, `p`, `d`, `a`, `g`, `Y`, `h_1`, `T`, column count, frequencies `D_*Y^4`, nodes `D_*Y^2`, memory `D_*Y^2` bits, lifting degrees and all `Y`-powers are unchanged. Extra work is polynomial in `n` (absorbed in `D_* = 2^{O(sqrt n)}`) and is charged explicitly in §4. |
| Scope | Exceptional-input theorem + finite-field toy evidence only. Conditional on Zhang's framework as in NOTE.md. **No** generic-curve improvement, **no** `O(n^{1/3})`, **no** practical ECDLP claim; the published `sqrt(6)` constant and all its hypotheses are unchanged. |

---

## 1. Admissibility exceptions in the published CM gate

Let `phi` be the `F_p`-rational degree-1 CM automorphism: j=0 has `phi(x,y)=(beta x, y)` and j=1728 has `phi(x,y)=(-x, beta y)`. Fix an `F_p`-rational odd-block base `P` and target `Q`, and define

\[
R_1=P,\quad R_2=\phi(P),\quad R_3(u)=Q+uP,\quad R_4(u)=\phi(Q+uP)=\phi(Q)+u\phi(P),\qquad u\in\mathbb Z.
\]

Here "odd block" means both 2-primary and `p`-primary components have been removed (`P,Q in G_odd`, `|G_odd| = N_odd` odd, `gcd(N_odd,p)=1`), so `2` and `phi` are invertible on `G_odd`, and every nonzero odd-block point is affine with nonzero ordinate. The rank-4 net uses the confluent determinant on columns `R_1,...,R_4`; it requires affine columns, nonzero ordinates `Z_j = 2 y_j`, distinct `x`-coordinates, and nonzero fixed `J`-change bases

\[
t = J e_i,\qquad t_i+t_j,\qquad J=\begin{pmatrix}0&-1\\1&-1\end{pmatrix}\ (j=0),
\quad J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}\ (j=1728)
\]
on each pair `(P,phi(P))`, `(Q,phi(Q))`. On admissible columns, `W_v(R)=0` iff `sum_i v_i R_i = O`. Also `W_{e_i}=1`, `W_{e_i+e_j}=1`, and `W_t in {+1,-1}`; the explicit values were checked in the toy (§3, Section 2 of the output).

### 1.1 Complete exception table with `A + uB = O`

Notation: `phi^{-1}P = phi^2(P)` for j=0 and `-phi(P)` for j=1728; "same" means `R_i=R_j` (identical columns, tangent/duplicate), "opp" means `R_i=-R_j` (vertical/secant sum `O`).

**Fixed `P`-only exceptions (`B = O`, independent of `u`):**

| ID | Published exception | Forbidden condition | `A` | `B` | Effect on shifts |
|---|---|---|---|---|---|
| F1 | `P=O` or `phi(P)=O` | `P=O` | `P` | `O` | if `A=O`: **all `u` forbidden** (`F=Z`) |
| F2 | zero ordinate `y(P)=0` (equiv. `2P=O`; also `y(phi(P))=0`) | `2P=O` | `2P` | `O` | if `2P=O`: **all `u` forbidden** |
| F3 | x-collision `(1,2)`, same | `P=phi(P)` | `(1-phi)P` | `O` | all `u` forbidden iff `(1-phi)P=O` (j=0 fixed 3-torsion; j=1728 odd block only `P=O`), else none |
| F4 | x-collision `(1,2)`, opp | `P=-phi(P)` | `(1+phi)P` | `O` | all `u` forbidden iff `(1+phi)P=O` (odd block: only `P=O`, since `1+phi` is a unit for j=0 and has norm 2 for j=1728) |
| F5 | rank-2 fixed `W_t`/`W_pair` zero | j=0: `W_t=+-1, W_pair=-1`; j=1728: `W_pair=x(phi P)-x(P)` | j=1728 `(phi-1)P` | `O` | identical to F3 same; no new class |
| F6 | `2P = O` (gate support at `R_{Tv+2e}=2P`) | `2P=O` | `2P` | `O` | if `2P=O`: **all `u` forbidden** |
| F7 | odd-block / curve-level hypotheses | `P,Q in G_odd`, `N_odd` odd, `p nmid N_odd`, `p>3`, ordinary, orientation `A+B beta=0`, `p nmid Y` | — | — | invariant input checks; failure is **not repairable by shifting `Q`** (fallback) |

**Q-dependent exceptions:**

| ID | Published exception | Forbidden condition at `R(u)` | `A` | `B` | Order `m=ord(B)` / comments |
|---|---|---|---|---|---|
| E1 | column at infinity `R_3=O` (and `R_4=O`) | `Q+uP=O` | `Q` | `P` | `m=ord(P)` |
| E2 | zero ordinate `y(R_3)=0` (equiv. `y(R_4)=0`) | `Q+uP=T`, `T in E[2]\\{O}` rational 2-torsion | `Q-T` | `P` | empty in `G_odd` because `T notin G_odd`; at most 3 rows before projection; toy control gives a nonempty class `u=7 mod 13` before projection, zero solutions after |
| E3a | x-collision `(1,3)`/`(2,4)`, same (tangent) | `Q+uP=+P` | `Q-P` | `P` | `m=ord(P)` |
| E3b | x-collision `(1,3)`/`(2,4)`, opp | `Q+uP=-P` | `Q+P` | `P` | `m=ord(P)` |
| E3c | x-collision `(2,3)`, same | `Q+uP=+phi(P)` | `Q-phi(P)` | `P` | `m=ord(P)` |
| E3d | x-collision `(2,3)`, opp | `Q+uP=-phi(P)` | `Q+phi(P)` | `P` | `m=ord(P)` |
| E3e | x-collision `(1,4)`, same | `Q+uP=+phi^{-1}(P)` | `Q-phi^{-1}(P)` | `P` | `m=ord(P)` |
| E3f | x-collision `(1,4)`, opp | `Q+uP=-phi^{-1}(P)` | `Q+phi^{-1}(P)` | `P` | `m=ord(P)` |
| E4a | x-collision `(3,4)`, same (tangent) | `R_4=R_3`, i.e. `(1-phi)(Q+uP)=O` | `(1-phi)Q` | `(1-phi)P` | `m=ord((1-phi)P)`, divides `ord(P)`; for j=0 can drop to `ord(P)/3` (toy `p=19,b=5`: `9 -> 3`; `p=13,b=4`: `21 -> 7`; `p=61,b=4`: `15 -> 5`; `p=73,b=2`: `9 -> 9`) |
| E4b | x-collision `(3,4)`, opp | `(1+phi)(Q+uP)=O` | `(1+phi)Q` | `(1+phi)P` | on `G_odd` equivalent to E1 (`R_3=O`): `1+phi` is a unit for j=0 and norm 2 (invertible on odd block) for j=1728; `m=ord(P)` in all toy odd blocks |
| E5 | `W_t` Q-dependent zero | `W_{e4}=0 <=> R_4=O <=> R_3=O`; j=0 `W_{-(e3+e4)}=0 <=> R_3+R_4=O`; j=1728 `W_{-e3}=0 <=> R_3=O` | e.g. `phi(Q)` / `Q+phi(Q)` / `Q` | `phi(P)` / `P+phi(P)` / `P` | **redundant** with E1 on `G_odd` |
| E6 | `W_pair` Q-dependent zero (j=0) | `W_{t1+t4}=0 <=> R_2-R_3-R_4=O`; `W_{t2+t3}=0 <=> -R_1-R_2+R_4=O`; `W_{t2+t4}=0 <=> R_1+R_2+R_3+R_4=O` | `phi P-Q-phi Q` / `phi Q-P-phi P` / `P+phi P+Q+phi Q` | `-(P+phi P)` / `phi P` / `P+phi P` | **redundant** on `G_odd`: using `(1+phi)^{-1}=-phi`, they are exactly E3f (`R_3=-phi^{-1}P`), E3d (`R_3=-phi P`), E3b (`R_3=-P`) |
| E6' | `W_pair` zero (j=1728) | `t1+t2: R_2-R_1=O`; `t1+t4: R_2-R_3=O`; `t2+t3: R_4-R_1=O`; `t2+t4: R_1+R_3=O`; `t3+t4: R_4-R_3=O`; `t1+t3: R_2+R_4=O` | `(phi-1)P` (fixed B=O); `phi P-Q`; `phi Q-P`; `P+Q`; `phi Q-Q`; `phi P+phi Q` | `O`; `-P`; `phi P`; `P`; `(phi-1)P`; `phi P` | all **redundant** with F3/E3/E4 (last one: `R_2+R_4=O` implies `x(R_2)=x(R_4)`, E3b/E3d collision) |

Proof of redundancy (used to keep the bound at `K=9`): for j=0, `(1+phi)` has norm 1 and inverse `-phi`, `(1-phi)` has norm 3 (its kernel is the fixed 3-torsion line, handled by E4a). For j=1728, `1-phi` and `1+phi` have norm 2, hence are automorphisms of `G_odd`; `phi^{-1}=-phi`, so E3e/E3f duplicate E3c/E3d, and E4b duplicates E1. In the toy, 7,944 non-core equation-hit patterns were checked to lie inside the core/actual bad set, and for all 660 `(curve,P,Q)` pairs the union of core equations equalled the raw admissibility predicate on the whole period.

### 1.2 Forbidden-class lemma and coverage bound

For each row `A_e + u B_e = O`, with `m_e = ord(B_e)` when `B_e != O`:

1. **`B_e = O`:** the row holds either for every `u` (`A_e=O`, all-forbidden) or for no `u` (`A_e != O`).
2. **`B_e != O`:** if `A_e notin <B_e>`, the row forbids no `u`. If `A_e = k B_e` for the unique `k mod m_e`, the row forbids exactly the residue class `u == -k (mod m_e)`.
3. **Interval bound:** let `I_L={0,...,L-1}`. If some row has `B_e=O, A_e=O`, then `|F cap I_L| = L` (complete coverage). Otherwise
\[
|F\cap I_L|\le \sum_{e:\,B_e\neq O}\left\lceil \frac{L}{m_e}\right\rceil
\le L\sum_{e:\,B_e\neq O}\frac1{m_e}+K,
\]
where `K` is the number of Q-dependent rows with `B_e != O`. For the published rank-4 gate on `G_odd`, the core rows are E1 (1) + E3 (6) + E4 (2): **`K = 9`**. Zero-ordinate rows E2 contribute at most 3 extra before projection (`K <= 12`); E5/E6 are redundant.
4. **Guaranteed uncovered shift:** if `sum 1/m_e < 1` and `L > K/(1 - sum 1/m_e)`, then `I_L` (indeed any `L` consecutive shifts) contains an admissible shift. If all `m_e >= M > K`, the simpler sufficient condition is `L > KM/(M-K)`; with `L = K+1 = 10` this holds whenever `M > K(K+1) = 90`. For small actual `m_e` (composite odd blocks with small torsion, or the `ord(P)/3` drop from E4a), the union bound may fail or be weak (`sum 1/m_e >= 1`), so explicit small-modulus classes or the direct scan + stopping rule is used.

**Important cost/planning subtlety.** Computing the class `r_e mod m_e` explicitly means solving `A_e in <B_e>` and a DLP in `<B_e>`. For equations with `B_e=P` and `A_e=Q+-S`, this is the target DLP itself; for `B_e=phi P` or `(1+-phi)P`, it is a DLP in the cyclic subgroup generated by those images. This is **not needed** for planning: a chosen integer `u` is known, `Q'=Q+uP` is computed directly, and admissibility at `u` is tested by the finite predicate (group/field arithmetic only). Only small-order classes `m_e <= T` should ever be enumerated explicitly (cost `O(sum m_e) <= O(KT)` group operations).

### 1.3 Target relation and deterministic method

- **Known shift / log recovery:** choose `u in Z` deterministically. Set `Q' = Q + [u]P`, `phi(Q') = phi(Q) + [u]phi(P)` (verified as a map identity in the toy). If the original target satisfies `Q=[x]P` in `<P>`, then `Q'=[x+u]P`; a gate solution index `x'` satisfies `x' == x+u (mod ord(P))`, hence `x = (x'-u) mod ord(P)` (if the target lies in a prime-order subgroup `r`, reduce mod `r`). Conversely, given `x'`, the original log is recovered with one subtraction modulo `ord(P)`; `Q` and `Q'` are related by the known `u`, with no unknown discrete log.
- **Membership invariant:** `Q+uP in <P> <=> Q in <P>`. Shifting never turns a nonmember into a member (or conversely); nonmember targets are flagged as nonmembers by the preprocessing/membership test (the scalar slice `[x']P-Q'=O` has no solution for any `x'` if `Q notin <P>`), and admissibility repair cannot and does not repair membership. Membership testing in the toy is by subgroup enumeration; it is not claimed as a new efficient ECDLP subroutine.
- **Default scan:** test fixed conditions F1-F7 once (if any fixed `B=O,A=O` holds: stop/fallback immediately). Then for `u=0,1,...,L-1` (or symmetric `0,+1,-1,...`, equivalent modulo the period), maintain `Q_u=Q+uP` incrementally (one addition per step), compute `phi(Q_u)` (or increment `phi(Q)` by `phi(P)`), and test: both affine with `y != 0`, all four `x` distinct, the 4 `W_t` and 6 `W_pair` fixed bases nonzero, `2P != O`. First admissible `u*` is accepted; set `Q* = Q_{u*}` and run the gate.
- **Stopping rule:** if fixed checks fail, or an all-forbidden `B=O,A=O` row appears, or all `u in I_L` fail (forbidden classes cover the search interval), or `Q` is a nonmember, or the odd-block condition fails: **stop the shift search and use the published fallback** (direct relation handling if a failed test yields a small relation with nonzero `Q` coefficient; otherwise Zhang's finite exceptional handling / another base `P` or chart). No free preprocessing or hidden fallback is assumed.
- **Choice of `L`:** a simple fixed deterministic window is `L=10` (`K=9`); it is guaranteed to contain an admissible shift when all core orders exceed `90`. Alternatively, compute the at most four distinct actual orders `m_e` (orders of `P`, `phi P`, `(1-phi)P`, `(1+phi)P`; order tests need no DLP), enumerate classes only for `m_e <= T` (e.g. `T=12`), and choose `L` from the interval bound / small-class union; if the small classes already cover all of `Z` (detected by their union over the period or by direct scan), stop immediately without running the gate. In all cases the direct predicate at every scanned `u` is authoritative; the bound is a planning/guarantee tool.

---

## 2. What the toy verifies (exact finite-field evidence)

`c12_admissibility_repair_toy.py` is self-contained stdlib Python; net/C_regular code is adapted from the published `verify_cm_matrix_gate.py`. All arithmetic is exact in `F_p`. For every curve, `#E`, `beta`, `pi=(A,B)` orientation `A+B beta=0`, `pi(R)=R` and `T=pi-1` annihilation were checked on **every** rational point. 2-primary and `p`-primary projection is `[c]R` with `c = 2^{v_2(#E)} p^{v_p(#E)}`, and log preservation under projection was checked on the gate curve.

### 2.1 Curve inventory (13 ordinary prime-field curves, all `p <= 113`)

| Label | j | p | #E | c | `N_odd` | `G_odd ~ Z/n1 x Z/n2` | cyclic | beta | pi=(A,B) | T=(A-1,B) | # rational 2-torsion |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|---:|---:|
| j0 p13 b4 | 0 | 13 | 21 | 1 | 21 | (1,21) | Y | 3 | (-3,1) | (-4,1) | 0 |
| j0 p19 b5 | 0 | 19 | 27 | 1 | 27 | (3,9) | N | 7 | (-2,3) | (-3,3) | 0 |
| j0 p31 b11 | 0 | 31 | 25 | 1 | 25 | (5,5) | N | 5 | (6,5) | (5,5) | 0 |
| j0 p61 b4 | 0 | 61 | 75 | 1 | 75 | (5,15) | N | 13 | (-4,5) | (-5,5) | 0 |
| j0 p73 b2 | 0 | 73 | 81 | 1 | 81 | (9,9) | N | 8 | (1,9) | (0,9) | 0 |
| j0 p7 b2 | 0 | 7 | 9 | 1 | 9 | (3,3) | N | 2 | (1,3) | (0,3) | 0 |
| j0 p7 b1 | 0 | 7 | 12 | 4 | 3 | (1,3) | Y | 2 | (-3,-2) | (-4,-2) | 3 |
| j1728 p13 a7 | 1 | 13 | 18 | 2 | 9 | (3,3) | N | 5 | (-2,3) | (-3,3) | 1 |
| j1728 p29 a2 | 1 | 29 | 26 | 2 | 13 | (1,13) | Y | 12 | (2,-5) | (1,-5) | 1 |
| j1728 p37 a2 | 1 | 37 | 50 | 2 | 25 | (1,25) | Y | 6 | (-6,1) | (-7,1) | 1 |
| j1728 p41 a6 | 1 | 41 | 50 | 2 | 25 | (5,5) | N | 9 | (-4,5) | (-5,5) | 1 |
| j1728 p73 a5 | 1 | 73 | 90 | 2 | 45 | (3,15) | N | 27 | (-8,3) | (-9,3) | 1 |
| j1728 p113 a5 | 1 | 113 | 98 | 2 | 49 | (7,7) | N | 15 | (8,7) | (7,7) | 1 |

For all 13 curves, `j=0` has `p==1 mod 3`, `E:y^2=x^3+b`; `j=1728` has `p==1 mod 4`, `E:y^2=x^3+ax`. j=1728 curves always have rational 2-torsion `(0,0)`, so odd block is a proper subgroup (`c=2`); j=0 `p=7,b=1` has `#E=12` and odd block of order 3.

### 2.2 Fixed `W_t` / `W_pair` extraction (Section 2 of output)

On 11 curves with at least one admissible rank-4 tuple (all except `j0 p7 b2` and `j0 p7 b1`, where no admissible tuple exists at all):
- `W_{e_i}=1` and `W_{e_i+e_j}=1` on admissible columns.
- Rank-4 `W_t = [1, -1, 1, -1]` for both j=0 and j=1728 (never zero).
- Observed `W_pair` lists (sorted pairs `(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)`), e.g. j=0 `p=13,b=4`: `[12,1,4,4,3,12]` (a unit `12=-1`, then `1`, then three varying values? note the three varying values are the three `W_{t1+t4}, W_{t2+t3}, W_{t2+t4}` positions); j=1728 `p=29,a=2`: `[12,1,13,13,28,14]`, all nonzero and explicitly matching `+-1` or `x`-differences. The toy verified on all 11 curves that **none** of these fixed bases vanishes on an admissible tuple; the equations in E5/E6 show any vanishing forces an x-collision or affine failure already listed.
- Rank-2 bases: j=0 `W_t` and `W_pair` are `+-1`; j=1728 `W_pair = x(phi P)-x(P)` (up to sign), zero exactly at the fixed `(1,2)` x-collision.

### 2.3 Exhaustive equation-union, order, and interval-bound tests (Section 3 of output)

For every curve with eligible nonfixed `P` (rank-2 admissible), two `P` choices were used where available (`max` order and `small` order). All `Q in G_odd\{O}` were tested over the exact period `ord(P)` (because `u -> u+ord(P)` leaves `Q+uP` and `phi(Q)+u phi(P)` unchanged). Totals:

| Quantity | Count |
|---|---:|
| `(curve, P, Q)` pairs tested | **660** |
| pairs with at least one admissible shift | **618** |
| pairs where **every** shift residue mod `ord(P)` is forbidden | **42** |
| pairs where every residue is admissible | **320** |
| member pairs `Q in <P>` (allbad) | **138** (**24**) |
| nonmember pairs `Q notin <P>` (some admissible / allbad) | **522** (**504** / **18**) |
| equation-union checks (core == all == raw predicate) | **660** |
| interval-bound checks (`L in {1,2,3,4,7,12,16}`) | **4,620** |
| non-core `W_t`/`W_pair` redundancy checks | **7,944** |
| max actual bad fraction in a period | **1.000** (`j0 p13 b4`, `P=(7,3)`, `Q=(7,3)`) |
| max bad fraction among repairable pairs | **0.600** (`j0 p31 b11`, `P=(2,9)`, `Q=(2,9)`, bad `3/5`) |

Key exact order drops and class counts observed:
- `j0 p13 b4`, `P=(2,5)` order 21: `ord((1-phi)P)=7`, others 21; every `Q` has exactly `9` bad residues mod 21 (the 9 distinct classes from E1+E3(6)+E4a(3-residue lift)=9).
- `j0 p19 b5` (`Z/3 x Z/9`), `P=(1,5)` order 9: `ord((1-phi)P)=3`; bad counts per period `2..5 / 9`; 26/26 Qs repairable; nonmembers 18/18 have admissible shifts. `P=(8,2)` order 3: bad `0..3/3`; 8 Qs allbad (2 members, 6 nonmembers), 18 Qs full-ok (all 3 residues admissible).
- `j0 p61 b4` (`Z/5 x Z/15`), `P=(2,16)` order 15: `ord((1-phi)P)=5`; all 74 Qs repairable, bad `0..5 / 15`, 30 full-ok; `P=(1,26)` order 5: all 74 repairable, 50 full-ok.
- `j0 p73 b2` (`Z/9 x Z/9`), `P=(1,21)` order 9: all 9 images order 9 (no drop); all 80 Qs repairable, bad `0..3 / 9`; `P=(18,33)` order 3: 8 allbad, 72 full-ok.
- `j0 p7 b2` (`Z/3 x Z/3`): P nonfixed order 3; all 8 Qs allbad (2 members, 6 nonmembers), bad `3/3`.
- `j1728 p13 a7` (`Z/3 x Z/3`): 6 Qs some admissible, 2 allbad, bad `1..3 / 3`.
- `j1728 p29 a2` (`Z/13`): all 12 Qs repairable, exactly `5/13` bad residues each; `j1728 p37 a2` (`Z/25`): exactly `5/25` bad each; `j1728 p41 a6` (`Z/5 x Z/5`): 20 reps, 4 allbad, bad `0..5/5`; `j1728 p73 a5` (`Z/3 x Z/15`): all 44 repairable, bad `1..3/15` for order 15 and `0..3/3` for order 3 (2 allbad); `j1728 p113 a5` (`Z/7 x Z/7`): all 48 repairable, bad `0..3/7`, 28 full-ok.
- Interval bound checks: in all 4,620 cases, actual bad count in `I_L` was `<= sum_{core B!=O} ceil(L/m_e)` (adding `L` if an all-forbidden `B=O` row existed); no violation.

### 2.4 Controls (Section 4 of output)

- **`B=O` fixed failures:** `j0 p7 b1`, `P=(0,1)` in the order-3 fixed line: reason `x(P)=x(phi(P))_same` (`A=(1-phi)P=O, B=O`); all Q and u inadmissible. `j0 p13 b4`, `P=(0,2)` order 3 fixed by `phi`: same; all Q,u inadmissible. `j1728 p29 a2`, `P=T2=(0,0)`: reasons `y(P)=0`, `2P=O`, `y(phi(P))=0`, x-collision same; `A=2P=O,B=O` => all u forbidden.
- **Zero ordinates before/after odd projection:** on `j1728 p29 a2`, full group `#E=26`, take full `Q_full` (with 2-component `T2=(0,0)`, `x=12`, `Pproj=(23,27)` order 13). Before projection, the zero-ordinate row `y(R3)=0` is `A=Q_full-T2, B=Pproj` and has the single class `u == 7 (mod 13)`, at which `R3=T2=(0,0)`, `y3=0`; odd-block membership of `Q_full+uPproj` fails for every `u` (shift cannot remove the 2-component). After projection, `Qproj=[2]Q_full`, `Pproj=[2]R_full` has `Qproj=[12]Pproj`; the zero-ordinate equation has 0 solutions; admissible pattern mod 13 is `[F,F,F,T,T,T,F,T,T,F,T,T,T]`; first `u*=3`, `x'=2`, `x=(2-3) mod 13=12`.
- **Nonmembers / noncyclic order tests:** on `j0 p19 b5` (`Z/3 x Z/9`), `P=(1,5)` order 9, `<P>` has 8 nonzero points, 18 nonmembers. `Qnm=(8,2)` order 3 satisfies `9*Qnm=O` yet `Qnm notin <P>`; the order-kill test alone would wrongly accept `A=Qnm` for `B=P`, while `A+uB=O` has **no** solution for `u mod 9` (membership in `<B>` must be tested, not just `m A=O`). Nonmember `Q=(7,5)` has admissible shifts `u mod 9 = [2,3,4,5,6,7,8]`; `Q+uP` stays outside `<P>` for all `u`, and the scalar slice `x'P=Q'` has no solution for any `x'`.
- **Whole-curve failure:** `j0 p7 b2` (`Z/3 x Z/3`): all 64 `(P,Q)` pairs (all 8 affine odd points for P and Q) and all 3 shifts are inadmissible; no admissible rank-4 tuple exists on the curve. This is a genuine coverage of the entire search interval for every target.

### 2.5 Repair examples and coverage vs interval (Section 5 of output)

- **j0 p13 b4, `E:y^2=x^3+4/F13`, `P=(2,5)` order 21, `T=(-4,1)`, `Y=3`, target `x=20` (`Q=-P`):** shifts:
  - `u=0`: `Q'=-P`, x-collision `(1,3)`/`(2,4)` opposite (vertical);
  - `u=1`: `Q'=O`, column at infinity;
  - `u=2`: `Q'=+P`, x-collision same (tangent);
  - `u=3`: `Q'=2P=(12,9)`, admissible.
  Core classes for this target: E1 `u=1 mod21`; E3 `u=2,0,5,18,17,6 mod21` (`+P,-P,+phiP,-phiP,+phi^{-1}P,-phi^{-1}P`); E4a `u=1 mod7`; E4b `u=1 mod21`; E5/E6 duplicate E1/E3. Interval counts (actual vs theorem-safe bound `sum ceil(L/m_e)`): `L=1: 1 vs 9; L=2: 2 vs 9; L=3: 3 vs 9` (covered); `L=4: 3 vs 9; L=7: 5 vs 9; L=12: 6 vs 10; L=16: 7 vs 11` (not covered once `L>=4`). First admissible `u*=3`, `x'=2`, recovered `x=(2-3) mod 21=20`.
- **Small-torsion full coverage:** same curve, `P7=(7,3)` order 7, `phiP7=(8,3)`, `Q=P7`; collision targets `{O,+-P7,+-phiP7,+-phi^{-1}P7}` have size 7 and equal the entire subgroup `<P7>`; all 7 residues blocked, admissibility pattern `[F,F,F,F,F,F,F]`; every interval and all of `Z` covered -> stop/fallback.
- **Noncyclic partial coverage:** `j1728 p13 a7` (`N_odd=9`, `Z/3 x Z/3`), `P=(3,3)` order 3; 8 Qs: 2 allbad, 6 partial; allbad example `Q=(3,3)` (pattern `[F,F,F]`), repairable example `Q=(4,1)` pattern `[T,F,T]`.
- **j1728 p29 a2 repair:** odd block order 13, `beta=12`, `pi=(2,-5)`, `T=(1,-5)`, `P=(6,5)` order 13, target `x=12` (`Q=-P`): `u=0` collision opposite, `u=1` `Q'=O`, `u=2` collision same, `u=3` admissible; admissible residues `8/13`; `x'=2`, `x=(2-3) mod 13=12`.

### 2.6 Shifted-log recovery and net/gate support (Section 6 of output)

Two complete rank-4 gate runs were performed on shifted admissible columns (after repair), with `Y=3`:

| Gate | Curve / endpoint / steps | Shift and target | Gate support on scalar slice `v=(x',0,-1,0)` | Log recovery |
|---|---|---|---|---|
| 1 | `j=0`, `p=13`, `E:y^2=x^3+4`, `#E=21`, `beta=3`, `pi=(-3,1)`, `T=(-4,1)`, steps `[I:-1@0, I:-1@1, J:+1@0]` | `P=(2,5)` order 21; target `x=20`; `u*=3`; `Q'=(12,9)=[2]P`; columns `(P,phiP,Q',phi Q')` admissible | Solution `x'=2`: `R_v=O`, `W_v=0`, `Omega=4 != 0`. Non-solutions `x' in {0,1,3,4,5,6,20}`: `R_v != O`, `W_v != 0`, `Omega=0`. `W_{Jv}=M_J(v)W_v` checked on six sample vectors. | `x'=2`, `(2-3) mod21=20`, `[20]P=Q` |
| 2 | `j=1728`, `p=29`, `E:y^2=x^3+2x`, `#E=26`, `beta=12`, `pi=(2,-5)`, `T=(1,-5)`, steps `[I:+1@0, J:-1@0, J:-1@0, J:-1@1]` | Odd projection `[2]R_full`: `P=(23,27)` order 13; `x=12`; `Q=[2]Q_full=[12]P`; `u*=3`; `Q'=[2]P=(7,26)`; columns admissible | Solution `x'=2`: `R_v=O`, `W_v=0`, `Omega=6 != 0`. Non-solutions `x' in {0,1,3,4,5,12}`: `R_v != O`, `W_v != 0`, `Omega=0`. `W_{Jv}=M_J(v)W_v` checked on six sample vectors. | `x'=2`, `(2-3) mod13=12`, `[12]P=Q` |

All solution endpoints had all `p_j`? The gate support checks above assert `Omega != 0` iff `R_v=O` and `W_v=0` iff `R_v=O`; the J-covariance and C_regular factor checks are exercised by the steps (place 1 uses `C_3`). No failure occurred. This verifies the shifted-log relation and the gate support on the toy, not an asymptotic theorem.

---

## 3. Cost accounting and stopping rule

All costs below are extra relative to the published gate on original columns; `D_* = 2^{O(sqrt n)}` absorbs polynomial-in-`n` factors only where explicitly noted.

1. **Preprocessing (once per input):** remove 2- and `p`-primary components by `[c]P,[c]Q` (`O(log N)` group operations); check curve/CM/orientation/`p nmid Y` once. In the toy, `c` projection preserves the log `x` relative to `P'=[c]P` (`Q'=[c]Q=[x]P'` if `Q=[x]P`).
2. **Order tests (once per `P`, no `Q`-DLP):** the distinct actual `B`-images are at most `P`, `phi(P)`, `(1-phi)P`, `(1+phi)P` (signs do not change order). Compute exact orders `m_e` by factoring `N_odd` and multiplying by `m_e/q` for prime factors `q | N_odd`: `O(log N_odd)` group operations per factor, plus factoring `N_odd`. In the toy, trial division; asymptotically factoring the `O(n)`-bit group order is `2^{o(sqrt n)}` (NFS) and is absorbed in `D_*`; if Zhang's parameter setup already supplies the factorization of `#E`, the cost is only the scalar multiplications. Order tests are **not** repeated per `Q` or per candidate shift.
3. **Bad residue classes / membership:** For a row with `B != O`, `m=ord(B)`:
   - **Not required for the default direct scan:** testing `A+uB=O` at a chosen `u` is one group addition. Planning uses known `u`, `Q'=Q+uP`, `phi(Q')`; no unknown DLP is called.
   - **Small-order explicit enumeration (optional):** for `m <= T` (e.g. `T=12`), scan `r=0,...,m-1` testing `A+rB=O`; at most one hit; cost `O(m)` group ops per row, total `O(K T)` for small torsion. This also tests `A in <B>` (membership in the cyclic subgroup) without DLP. For large `m`, explicit class computation would solve a DLP in `<B>` (target-hard); it is avoided. In the toy, all moduli are small (`m <= 25`) so the script also computes exact classes for verification.
   - **Noncyclic warning:** `m A=O` does not imply `A in <B>` (toy `Z/3 x Z/9`: `Qnm` order 3, `9 Qnm=O`, `Qnm notin <P>`); membership/class tests must use `<B>`, not just order annihilation.
4. **Shift range and candidate cost:** deterministic scan `u=0,...,L-1`; incremental `Q_u=Q+(uP)` uses one group addition per step (`phi(Q_u)` one `phi` application or another addition by `phi(P)`). At each `u`: check `Q_u != O`, `y(Q_u) != 0`, `y(phi Q_u) != 0`, distinct `x` among 4 columns (`O(1)` field comparisons), evaluate at most 4 `W_t` and 6 `W_pair` constant-index bases (in fact `W_t=+-1` and the pair bases are explicit `+-1`, `x`-differences, or group-sum tests; `O(1)` field/group ops), and test `2P != O` once. Thus each candidate costs `O(1)` group/field operations; the whole window costs `O(L)` such operations (plus `O(L * 14)` net-base evaluations in a literal implementation). No gate net/lifting recomputation is done until `u*` is selected.
5. **Net recomputation after selecting `u*`:** set `Q* = Q + [u*]P`, `phi(Q*) = phi(Q) + [u*]phi(P)`; recompute the fixed `M_J` bases (`W_t` 4 values, `W_pair` 6 values, plus `beta`, and `x_j`-data; `C_regular` is polynomial, no fixed denominator). This is `O(1)` constant-index net evaluations + O(1) group ops. The gate query expression (3.8) is unchanged: same steps `T_0..T_t`, same endpoint `T=(A-1)I+BJ`, same `Y`, `d`, `h_1`, summand count. In particular `q`/`p`, `d`, `a`, `g`, `Y`, `B`, `A_rad`, `h_0` and `h_1` bounds are unchanged; the base column count is still 4 paired columns `(P,phi(P),Q*,phi(Q*))` (rank 2 unchanged for the order stage); lifted column family/count `O(a+gd)=O(sqrt n)`, frequencies `N_f <= D_* Y^4`, node count `D_* Y^2`, outer record `D_* Y^8`, live memory `D_* Y^2` bits, local Gaussian dimension `O(a+gd)`, lifting degrees `H_W<=Y D_*`, `H_C<=D_*`, and the `Y^{10}`, `Y^6 n^{d/4}`, `Y^4` powers are all unchanged. The extra `O(L)` pre-gate work is polynomial in `n` (with `L` a constant `10`, or adaptive in small torsion with explicit class cost) and is absorbed in `D_*`; no new `Y`-power or interval per shift appears. The conditional leading constant remains `sqrt(6)` (at `alpha=sqrt(24)`) **conditional on Zhang's framework** and the same admissibility/odd-block hypotheses applying to the repaired columns.
6. **Fallback / worst-case coverage cost:** if the direct scan fails on `I_L` (all forbidden classes cover `I_L`), or an all-forbidden fixed row holds, the shift search stops immediately after at most `L` candidate tests (`O(L)` work). Fallback options charged separately: (i) if the failing test produces a small relation with nonzero `Q` coefficient, use direct relation handling as in NOTE §5 (cost of extracting/verifying the relation); (ii) enumerate the explicit small-modulus forbidden classes (already bounded by `O(KT)` if done) to choose a different interval residue/period or to certify global coverage; (iii) choose another base `P`/chart and repeat fixed checks + net recomputation (`O(1)` net/base work + curve-level checks); (iv) Zhang's finite exceptional handling. If fallback instead uses a fresh enumeration of all `ord(P)` shifts, cost `ord(P)` admissibility tests (worst case large); the stopping rule does not hide this. In the toy, full coverage examples (`p=7,b=2`; `P7` order 7; fixed 3-torsion; `2P=O`) trigger stop/fallback; 618 of the 660 `(curve,P,Q)` pairs are repairable with the first admissible shift found in the period (both gate curves use `u*=3`; interval `[0,3)` is covered but `[0,4)` is not).
7. **Stopping rule (explicit):** stop/fallback if any of:
   - fixed `B=O, A=O` condition (F1-F4,F6) holds, including `P=O`, `2P=O`, `y(P)=0`, `x(P)=x(phi P)` same/opp (e.g. j=0 fixed 3-torsion), fixed rank-2 base zero;
   - odd-block condition fails (`P` or `Q` outside `G_odd`, or membership `Q in <P>` fails -> nonmember target; not repairable by shifting);
   - every `u in I_L` fails the direct admissibility predicate (forbidden classes cover the search interval), including global coverage via small-order classes;
   - no eligible `P`/chart yields a nonzero admissible fixed-base set (e.g. entire curve `j0 p7 b2`).
   When none triggers, accept first admissible `u*`, run gate, recover `x=(x'-u*) mod ord(P)`, verify `[x]P=Q`.

---

## 4. What is proved vs toy/conditional

**Proved (exact algebra / elementary group argument, within published CM gate definitions):**
1. **Equation extraction:** all admissibility exceptions in the published rank-4 degree-1 CM gate (fixed `P` conditions, `2P!=O`, zero ordinates, six cross x-collision pairs incl. tangent/opposite cases, pair `(3,4)` same/opp, fixed `W_t`/`W_pair` bases) have the form `A+uB=O` in `G_odd` as tabulated in §1.1; fixed conditions have `B=O`. On `G_odd`, all Q-dependent `W_t`/`W_pair` equations are redundant with the nine core equations E1+E3(6)+E4(2); zero-ordinate rows E2 are empty in `G_odd`.
2. **Forbidden-class bound:** `B=O` gives all or none; `B!=O` gives empty or one residue class mod `m=ord(B)`; interval bound `sum ceil(L/m_e)`, union bound, and guarantee corollary (`K=9` on `G_odd`, `L=K+1=10` suffices if all `m_e>K(K+1)=90`; with at most 3 zero-ordinate rows before projection, `K<=12`). Actual orders of `B` (not just `ord(P)`) must be used; `ord((1-phi)P)` can be `ord(P)/3` in j=0 composite 3-power blocks.
3. **Shift/log identity and no-DLP planning:** `Q'=Q+[u]P`, `phi(Q')=phi(Q)+[u]phi(P)`; if `Q=[x]P` then the shifted gate solution `x'` recovers `x=(x'-u) mod ord(P)` with known `u` and known `Q'`; nonmember coset invariant; direct admissibility planning requires no unknown discrete log.
4. **Cost accounting and stopping rule** as in §3, conditional on Zhang's framework and the published hypotheses; no change to `q`, `d`, `Y`, columns, frequencies, nodes, memory, `h_1` or `sqrt(6)`.

**Toy / finite-field evidence only:**
- All 13,554 checks on 13 small ordinary prime-field curves (`p<=113`, j=0 and j=1728), including cyclic/noncyclic odd blocks of orders `3,9,13,21,25,27,45,49,75,81`, nonmembers, small-torsion order drops, `B=O`/zero-ordinate/mixed-block controls, all-u-bad coverage, interval-bound counts, and two rank-4 shifted-log + gate-support examples. These are exact on the tested instances, not a proof for all curves or all characteristics.
- The gate tests are rank-4 scalar-slice support checks on two curves; the general support statement follows the published Ward-telescope argument with repaired admissible columns, not formalized here. Large characteristic / deployed curves, `p | Y`, `p | #E`, `p=2,3`, non-cyclic kernel covariance beyond degree-1, and the rest of Zhang's analytic pipeline are not tested.

**Non-claims:** no generic-curve improvement, no `O(n^{1/3})`, no practical ECDLP attack, no claim of a new global theorem beyond exceptional-input repair; published `sqrt(6)` remains conditional on NOTE.md's hypotheses and Zhang's unreviewed framework.

---

## 5. Files

* `C12_ADMISSIBILITY_REPAIR_OPTION.md` — this derivation, equation/bound theorem, cost accounting, toy summary, verdict.
* `c12_admissibility_repair_toy.py` — deterministic standard-library verification script (13,554 checks, runtime 4.431 s).
* `c12_admissibility_repair_output.txt` — saved output (`checks=13554 fails=0`, `Runtime: 4.431 s`, `ALL C12-13 ADMISSIBILITY REPAIR CHECKS PASSED`).
