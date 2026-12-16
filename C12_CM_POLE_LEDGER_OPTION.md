# C12-17: Separating CM interpolation gains from pole losses — joint C9/C10 ledger on actual CM gate terms

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 17 ("Separate CM interpolation gains from pole losses").  
**Baselines read:** published `ecdlp-cm-lhalf-improvements/NOTE.md` and `verify_cm_matrix_gate.py`/`redteam.py` (gate/quotient/M_J structure), `C12_ODD_DEGREE_COVARIANCE_OPTION.md`, `C12_ODD_GENERATOR_OPTION.md`, `CODEX9_INTERPOLATION_OPTION.md` + `CODEX9_INTERP_COST_AUDIT.md`, `C10_POLE_DIVISOR_OPTION.md` + `C10_CHAIN_POLEDIV_AUDIT.md`, `C11_PORTFOLIO_CROSSOVER_OPTION.md` (C11-30 matrix), and the actual C12-14 fixture script/output `c12_gate_lift_toy.py` and `c12_gate_lift_output.txt` (`C12_GATE_LIFT_OPTION.md` was not present when inspected).  
**Deliverables (only these files were created):** `C12_CM_POLE_LEDGER_OPTION.md`, `c12_cm_pole_ledger_toy.py`, `c12_cm_pole_ledger_output.txt`. No existing file was modified.

**Evidence labels.** **PROVED** = exact algebra / cited local identity checked in this note or by the script (local to the stated formulas, not the full Zhang pipeline). **TOY** = exact finite computation on the two tiny C12-14 fixtures. **CONTROL** = deliberately incompatible / lossy / failing case that must trigger the stopping rule. **No generic-curve, `O(n^(1/3))`, practical-ECDLP, deployed-curve, or new leading-constant claim is made.**

---

## 0. Bottom line

1. **Question answered:** *Does changing paired-column shifts minimize the joint interpolation/pole ledger?* **No.** On the actual CM gate term lists, column shifts can reduce maximum pole order and denominator degree, but they do so by creating new nonzero external fixed bases with wide quadratic exponent ranges. This **increases** the C9 exponent budget `W_9`, node counts `N'_9` and combined C10 node bound `N_10 = 1+E_*+K_loc Σ_b(u_b+s_b)`, and CRT height `log₂U_Z`. The canonical identity paired-column basis minimizes `W_9`, `N'_9`, `N_10` and `log₂U_Z` among all feasible shifts in the enumerated 49-candidate family.
2. **Exact headline comparisons (TOY, actual C12-14 fixtures):**

   | Fixture | Plan | max pole order `max M_pq` | denominator degree `ΣM_pq` | `H_W` | `K_loc` | `rext` | `W_9` | `N'_9` | `N_10` | `log₂U_Z` |
   |---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | j=1728, `p=29` | identity (canonical) | **360** | 656 | 65 | 1,020,578 | **1** | **400** | **787** | **394,963,699** | **5862.43** |
   | j=1728, `p=29` | C12-14 change `col3+1col0` | 360 | 661 | 68 | 1,115,540 | 4 | 1,340 | 2,667 | 1,480,321,593 | 19561.93 |
   | j=1728, `p=29` | shared pole-best `col2-2col3` | **180** | **512** | 61 | 910,418 | 5 | 914 | 1,815 | 820,286,631 | 13353.43 |
   | j=0, `p=19` | identity (canonical) | 108 | 254 | 37 | 154,666 | **1** | **400** | **787** | **59,855,755** | **5126.70** |
   | j=0, `p=19` | C12-14 change `col3+1col0` | 108 | 257 | 36 | 147,220 | 4 | 706 | 1,399 | 102,023,473 | 9026.30 |
   | j=0, `p=19` | shared pole-best `col3+2col1` | **72** | **230** | 43 | 203,626 | 5 | 842 | 1,671 | 168,805,967 | 10759.45 |

   Identity beats every pole-reducing shift on `W_9`, `N_9`, `N_10`, `log₂U_Z` and collected-base count `rext`; `K_loc` alone sometimes falls (`H_W 65→61`, `K_loc 1,020,578→910,418` on j=1728), but `W_9 400→914` dominates the joint ledger. For j=0 pole-best, `K_loc` also rises.
3. **Independently optimized per-term shifts are not a feasible shared basis:** in the j=0 fixture the per-term pole minima require different matrices for `h=0` and `h=1` (`[72,54]` vs shared `[72,68]`, sum gap 14; denominator gap 13); in j=1728 the per-term worst-term-sum minima require `col2-2col3` for `h=0,1,2` and `col3+2col1` for `h=3` (shared gap 78). No single enumerated feasible `T` attains all per-term minima for those metrics. **Stop any independent-shift savings claim.**
4. **Setup cost control:** the 49-candidate search charges 196 column constructions, 268 column point operations and 190/250 fixed-base net evaluations (j=1728 / j=0). Even the pole-only degree saving (144 / 24) is smaller than the charged search operations (458 / 518), before counting the `W/N/CRT` losses. The stopping rule is triggered on the joint ledger.
5. **C11-30 compatibility cell:** the `CM × C10-4` entry (previously `P`) is **algebraically compatible** on the actual CM gate term list under the standing hypotheses (`P → C` algebraically): C10's `E_j=0`, pair exponent `e_pq` with equal-point exception, and quotient denominator formula were applied termwise, verified by exact branch series and column-change identities. But **the compatibility yields zero positive cost gain**; do not add a C10-4 saving to the CM `sqrt6` ledger. `CM × C9-1` remains `C` with the combined `N_10` formula. C10-4 and C10-E9 denominators remain separate (`Q(S)` vs `D_w, M_0`); no double counting.
6. **What is actually saved (PROVED/local + TOY):** the C9 common-inverse-removal shift reduces the toy `W_9` from old-tight/old-paper values `1560 / 2322` to `400` and `N'_9` from `1561 / 2335` to `787` (sparse toy with one nontrivial base; the uniform proven C9 ratio is the `2/3` pair addend bound). C10 exact pole clearing remains a valid sparse denominator cleanup; both are `D_*`-hidden local factors and do not change the CM leading constant or practical feasibility.
7. **Verification:** `18,114` assertions passed, `0` failed; deterministic standard-library runtime `1.225 s` (well under 2 min), tracemalloc peak `1.641 MiB` (`c12_cm_pole_ledger_output.txt`).

---

## 1. Actual CM gate term structure extracted

### 1.1 General normal form (published NOTE and C12 reports)

For paired rank-4 columns `R=(P,φ(P),Q,φ(Q))` and scalar search slice `v(x)=(x,0,-1,0)`, the endpoint is `T=π_p-1=(A-1)I+BJ`, with base-`Y` chain increments `Δ_h∈{d_hI,d_hJ}`. The Ward telescoping gate is NOTE (3.8):

\[
\Omega_{\rm CM}(v)=\sum_{h=0}^{t-1}\Gamma_h(v)\,\operatorname{sgn}(d_h)\,
 C_{|d_h|,v}\,
 W_{(T_{h+1}+T_h)v+2e}
 \prod_{\substack{0\le j\le t\\ j\ne h,h+1}} p_j,
 \qquad p_j=W_{T_jv+e}^2,\quad p_0=W_e^2=1.
\]

Thus, on the actual term list:

* **Ordinary net factors:** one `W_{(T_{h+1}+T_h)v+2e}` (multiplicity 1) and `p_j=W_{T_jv+e}^2` (multiplicity 2) for the surviving `j`; hence the paper slot count `h_0=2t-1` (counting multiplicity) before dropping the identically-one `p_0` slot.
* **Scalar quotient factors:** `C_{|d_h|,v}` splits by C9/Zhang composition into `C_{|d_h|,Y^{j_h}v}` and `l<j_h` copies of `C_{Y,Y^l v}` (here `|d_h|=1`, so the only quotient is `C_{3,v(x)}` on a place-1 J-step).
* **External `M_J` fixed bases:** only on J-steps, from `W_{Jw}=M_J(w)W_w`; rank 4 has four `W_t` bases and six `W_pair` bases plus `β^{1-D_w}`. All exponents are integer quadratic polynomials in `w=d_hY^{j_h}v`, hence in `x`.
* **Degree-3 covariance note:** if a `J`-step came from an odd-degree `D_0=3` endomorphism, C12-10/C12-11 replace the single `W` factor by two-term ordinary-net factors `W_w²` and `W_{w+e}W_{w-e}` (at most 2 monomials per J-step factor, no new `C_{b,w}` quotient, no new interval, `h_1` and leading `h_0` unchanged). The ledger formulas below are termwise and apply unchanged to those extra ordinary-net factors; the actual C12-14 fixtures use degree-1 CM automorphisms (`j=0,1728`), so no degree-3 factor is instantiated here.

### 1.2 The two actual C12-14 fixtures (fixed net values and divisors)

From `c12_gate_lift_toy.py` / `c12_gate_lift_output.txt`:

| Fixture | Curve | `β`, columns | `#E`, odd `r`, `T`, `Y` | Steps `(type,d,place)` | Terms |
|---|---|---|---|---|---:|
| `j1728_p29` | `E:y²=x³+2x/F_29` | `β=12`, `(P,φP,Q,φQ)=((22,22),(7,3),(20,23),(9,15))`, `Q=2P` | `#E=26`, prime odd subgroup `r=13`, `T=1I-5J`, `Y=3` | `[('I',1,0),('J',-1,0),('J',-1,0),('J',-1,1)]` | `t=4` |
| `j0_p19` | `E:y²=x³+2/F_19` | `β=7`, `(P,φP,Q,φQ)=((4,3),(9,3),(18,18),(12,18))`, `Q=2P` | `#E=13`, prime odd subgroup `r=13`, `T=1I-3J`, `Y=3` | `[('I',1,0),('J',-1,1)]` | `t=2` |

The complete old-coordinate term lists (with the identically-one `p_0=W_e²` factor removed) are:

| Fixture, term | Ordinary `W` factors (affine index in `x`, multiplicity) | Quotient `C_{b,w}` | Nonzero-exponent `M_J` entries (base, `q(x)`) |
|---|---|---|---|
| `j1728 h=0` (I, place 0) | `(2+x,0,-1,0)^1; (1+x,-x,-1,1)^2; (1+x,-2x,-1,2)^2; (1+x,-5x,-1,5)^2` | none | none (I-step) |
| `j1728 h=1` (J, place 0) | `(2+2x,-x,-2,1)^1; (1+x,-2x,-1,2)^2; (1+x,-5x,-1,5)^2` | none | base `12`: `-x-x²` (other `M_J` bases have exponent `0` or base `1`) |
| `j1728 h=2` (J, place 0) | `(2+2x,-3x,-2,3)^1; (1+x,0,-1,0)^2; (1+x,-5x,-1,5)^2` | none | base `12`: `-x-x²` |
| `j1728 h=3` (J, place 1) | `(2+2x,-7x,-2,7)^1; (1+x,0,-1,0)^2; (1+x,-x,-1,1)^2` | `(3,(x,0,-1,0))` | base `12`: `-8-9x-9x²` |
| `j0 h=0` (I, place 0) | `(2+x,0,-1,0)^1; (1+x,-3x,-1,3)^2` | none | none |
| `j0 h=1` (J, place 1) | `(2+2x,-3x,-2,3)^1` | `(3,(x,0,-1,0))` | base `7`: `-8-9x-9x²` |

Fixed `M_J` base values: for `j1728`: `Wt=[1,28,1,28]`, `Wpair=(0,1):15,(0,2):1,(0,3):13,(1,2):13,(1,3):28,(2,3):11`; for `j0`: `Wt=[1,18,1,18]`, `Wpair=(0,1):18,(0,2):1,(0,3):17,(1,2):17,(1,3):10,(2,3):18`. Many `M_J` exponents are identically `0` and many bases equal `1`; collecting equal bases and dropping `b=1`/zero-exponent bases leaves only the `β` base (`12` or `7`) in the identity ledger.

### 1.3 What a column shift changes

Let `T` be a unimodular `4×4` integer matrix whose columns are the new paired columns in old-coordinate basis (`newcols=oldcols·T`; e.g. the C12-14 change `col3+=col0` is `newcol3=col3+col0`, i.e. `R'=(P,φP,Q,P+φQ)`). Put `Tinv=T^{-1}`.

* New ordinary-net and quotient indices: `a_new(x)=Tinv·a_old(x)`. Pole exponents `e_pq` and `(b²-1)[w_pw_q]_+` are computed on these new integer coordinate vectors, so `W/K/N` and pole divisor exponents change per term.
* External entries after the change: old `M_J` entries **plus** the J-change entries from every old `W` factor (scale = multiplicity `m`) and old `C` factor (scale = `b²-1`), using the fixed old-net bases `W_{tcols[k]}` and `W_{tcols[k]+tcols[l]}` with quadratic coefficients
  `A_k(θ)=2θ_k²-θ_kΣ_iθ_i`, `B_kl(θ)=θ_kθ_l` (Zhang change-of-variables formula; verified termwise in the script).
* Collected external bases: for each field value `b∈F_p^*`, sum all quadratic exponent polynomials `q_b(h,x)`. Drop `b=1` (since `1^q=1`) and drop bases whose collected `q_b≡0` (identically one). This collection is essential: before collection, label-wise counting overcounts `M_J` bases with zero exponents and base `1`, and misses equal-base mergers (`28` appears in several labels, etc.).

---

## 2. Formal joint objective

For an admissible unimodular shift `T` (new columns affine nonzero `y`, distinct `x`, all fixed change bases nonzero) and domain `X={-6,...,6}` (the scalar ball, a complete residue system mod `r=13`, used as the C9 "whole domain" bound set):

### 2.1 C10 exact pole ledger (per term `h`, point `x`)

Using C10 `POLE_DIVISOR_OPTION.md` (TeX numerator convention, `E_j` exponent `0`, pair-equal exception):

\[
E_{pq}(h,x;T)=
\sum_{W\text{ factors }(v,m)} m\, e_{pq}(v(x))
+\sum_{C\text{ factors }(b,w)} (b^2-1)\,[w_p(x)w_q(x)]_+,
\]
\[
e_{pq}(v)=\max\!\Bigl(0,\ [v_pv_q]_+
-\mathbf 1\{\operatorname{supp}(v)=\{p,q\},\ v_p=v_q\}\Bigr),
\]
\[
M_{pq}(T)=\max_{h,x}E_{pq}(h,x;T),\qquad
D_{\rm den}(T)=\sum_{p<q}M_{pq}(T),\qquad
P_{\max}(T)=\max_{p<q}M_{pq}(T).
\]

`P_max` is the maximum pole order of any pair factor in the common clearing polynomial `Q(S)=∏_{p<q}(x_q-x_p)^{M_pq}`; `D_den` is its denominator degree (each pair factor weight `1`). We also record `worst_term_pole = max_{h,x}Σ_{p<q}E_pq(h,x;T)`. `E_j=0` and the quotient coefficient `(b²-1)` are the exact C10 formulas (1.3), (1.6); no universal `H²` or `(H+2)²b²` charging is done.

### 2.2 C9 common-inverse-removal ledger (collected external bases)

For each collected nontrivial base `b` with `q_b(h,x)` (and `q_b=0` if absent from a term) over the whole domain and all terms:

\[
l_b=\min_{h,x}q_b(h,x)\le 0\ \text{(including absent-term 0)},\quad
u_b=\max_{h,x}q_b(h,x),
\]
\[
s_b=\max(0,1-l_b),\qquad m_b=u_b+s_b,\qquad
W_9=\sum_b m_b+(E_*+1).
\]

Strict positivity `1≤q_b+s_b≤u_b+s_b` holds for every term/x and for absent terms (`s_b≥1`); `E_* =12` is the explicit `λ^{E(x)}` exponent range with `E(x)=x+6∈[0,12]` and C9's `E`-pair budget `E_*+1=13` included in `W_9` (toy `K_ser=2`, separate from `E_*` in nodes, matching CODEX9 B3-1 convention). Node count:

\[
N'_9(T)=1+E_*+K_{\rm ser}\sum_b m_b.
\]

For comparison, the old C9 representation with `J_0=1+\max(1,E_*,\max_b\max(|l_b|,|u_b|))` has per-pair max `u_b+2J_0`, so
`W_9^{old,tight}=Σ_b(u_b+2J_0)+(E_*+2J_0)`, `N_9^{old,tight}=1+E_*+K_ser Σ_b(u_b+2J_0)`, and paper-uniform `W_9^{old,paper}=3J_0(r_{\rm ext}+1)`, `N_9^{old,paper}=1+E_*+3K_{\rm ser}J_0r_{\rm ext}`.

### 2.3 C10 local degree and combined node bound

With `h_0` the maximum ordinary-net multiplicity sum per term (`7` for j1728, `3` for j0 after p0 removal), `h_1` max quotient count (`1` if any `C`), `B_2=max_h Σ_ν b_ν²` (`9` when a `C_3` occurs), and coordinate bounds
`H_W=Σ_p max_{h,x}|v_{h,p}(x)|`, `H_C=Σ_p max_{h,x}|w_{h,p}(x)|` on new indices,

\[
e_{0,\rm loc}(T)=h_0H_W(T)^2+H_C(T)^2B_2,\qquad
K_{\rm loc}(T)=\left\lceil\max\{4Y^2,\,34(e_{0,\rm loc}(T)+1)\}\right\rceil,
\]
\[
N_{10}(T)=1+E_*+K_{\rm loc}(T)\sum_b m_b(T)
\]
(the C9-shift-tightened form of the C10 node count; paper forms `1+E_*+3K_loc J_0 r_ext` and old-tight `Σ(u+2J_0)` are also recorded in the output).

### 2.4 CRT / auxiliary-prime heights

Same block parameters as the C12-14 lift toy: `e=2, D_w=p², M_0=p³`, `h=2` levels, `s=1` scalar variable, coordinate bound `C=6`, residue degree `m=1` for the prime field (`D_Z=(m-1)W_9=0`). For `W_9(T)`:

\[
U_Z(T)=(2C+1)^s\,M_0^h\,(mM_0)^{W_9(T)},\qquad
D_Z(T)=(m-1)W_9(T).
\]

The script computes exact `U_Z`, `ceil(log₂ U_Z)`, and exact primes `ℓ>D_Z+sumdeg+2` until `∏ℓ>2U_Z` (prime count, last `ℓ`, `log₂∏ℓ`) and the paper CRT register bound `(D_Z+1)(⌈log₂(2U_Z)⌉+⌈log₂ℓ_max⌉+1)`. An illustrative `m=2` sensitivity is printed but is not claimed to be the fixture's residue field.

### 2.5 Objective vector and comparison

The joint objective is the componentwise vector
`(P_max, D_den, r_ext, W_9, N'_9, K_loc, N_10, log₂U_Z, setup/search ops)`, never pole order alone. We report:
* **canonical shifts:** identity `T=I` (and the C12-14 change `col3+1col0` for context);
* **independently optimized terms:** for each term `h`, minimize that term's `max_pair`, `den` or `worst_sum` separately; check whether the tie-intersection across terms contains one shared feasible `T`;
* **one shared feasible choice:** minimize the group metric over all feasible `T` (max over terms then sum, plus lexicographic `P_max, D_den, W_9, N_10`), and separately the joint ledger minimum (`N_10`, `N'_9`, `W_9`, `log₂U_Z`).

---

## 3. Exact toy results

All numbers below are from `c12_cm_pole_ledger_output.txt` (exact integer/rational arithmetic in `F_p`/`Z/p³Z`; deterministic).

### 3.1 Shift enumeration and feasibility

Candidate family: identity plus all elementary column shifts `newcol_l = oldcol_l + c·oldcol_k` (`k≠l`, `c∈{-2,-1,1,2}`), `49` matrices, all unimodular; this includes the C12-14 change `newcol3=oldcol3+oldcol0`.

| Fixture | Candidates | Feasible | Rejected inadmissible cols | Rejected zero fixed base | Search time | New W-cache misses | Charged fixed-base evals | Column point ops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `j1728_p29` | 49 | 19 | 30 | 0 | 0.2115 s | 55 | 190 | 268 |
| `j0_p19` | 49 | 25 | 24 | 0 | 0.1258 s | 61 | 250 | 268 |

Many shifts are inadmissible on these tiny prime-order `r=13` curves because a shifted column becomes `O`, has `y=0`, or collides/negates with another column; this is recorded, not treated as a mathematical failure. Fixed bases were nonzero on every column-admissible candidate here (`zero_fixed_base=0`).

### 3.2 Canonical vs shared column ledger (exact)

**j=1728, p=29** (`M0=p³=24389`, `K_ser=2`, `E_*=12`, `Y=3`):

| Plan | `T` expression | `P_max` | `D_den` | worst term | `H_W` | `H_C` | `e0loc` | `K_loc` | `r_ext` | `J0` | `W9` | `W9 old tight` | `N9` | `N9 old tight` | `N10` | `log₂U_Z` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| identity (canonical) | `T=I` | **360** | 656 | 394 | 65 | 7 | 30,016 | 1,020,578 | **1** | 387 | **400** | 1,560 | **787** | 1,561 | **394,963,699** | **5862.43** |
| C12-14 change | `newcol3=oldcol3+oldcol0` | 360 | 661 | 410 | 68 | 7 | 32,809 | 1,115,540 | 4 | 387 | 1,340 | 4,303 | 2,667 | 7,047 | 1,480,321,593 | 19561.93 |
| shared pole-best = min-denom | `newcol2=oldcol2-2oldcol3` | **180** | **512** | 362 | 61 | 9 | 26,776 | 910,418 | 5 | 387 | 914 | 4,927 | 1,815 | 8,295 | 820,286,631 | 13353.43 |
| shared joint-min `N10`/`W9` | `T=I` | 360 | 656 | 394 | 65 | 7 | 30,016 | 1,020,578 | 1 | 387 | 400 | 1,560 | 787 | 1,561 | 394,963,699 | 5862.43 |

`M_pq` identity: `{(0,2):88,(0,3):112,(1,2):96,(1,3):360}` (pairs `(0,1),(2,3)` zero; sum 656). Pole-best `col2-2col3`: `{(0,2):88,(0,3):126,(1,2):96,(1,3):180,(2,3):22}` (sum 512). C12-14 change: `{(0,1):40,(0,2):104,(0,3):61,(1,2):96,(1,3):360}` (sum 661). Old paper `W9=2322`, `N9=2335`, `N10_paper=1,184,891,071`, `N10_old_tight=789,927,385` at identity.

**j=0, p=19** (`M0=p³=6859`):

| Plan | `T` expression | `P_max` | `D_den` | worst term | `H_W` | `H_C` | `e0loc` | `K_loc` | `r_ext` | `J0` | `W9` | `W9 old tight` | `N9` | `N9 old tight` | `N10` | `log₂U_Z` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| identity (canonical) | `T=I` | 108 | 254 | 122 | 37 | 7 | 4,548 | 154,666 | **1** | 387 | **400** | 1,560 | **787** | 1,561 | **59,855,755** | **5126.70** |
| C12-14 change | `newcol3=oldcol3+oldcol0` | 108 | 257 | 128 | 36 | 7 | 4,329 | 147,220 | 4 | 387 | 706 | 4,023 | 1,399 | 6,487 | 102,023,473 | 9026.30 |
| shared pole-best = min-denom | `newcol3=oldcol3+2oldcol1` | **72** | **230** | 104 | 43 | 7 | 5,988 | 203,626 | 5 | 387 | 842 | 4,896 | 1,671 | 8,233 | 168,805,967 | 10759.45 |
| shared joint-min `N10`/`W9` | `T=I` | 108 | 254 | 122 | 37 | 7 | 4,548 | 154,666 | 1 | 387 | 400 | 1,560 | 787 | 1,561 | 59,855,755 | 5126.70 |

`M_pq` identity: `{(0,2):68,(0,3):42,(1,2):36,(1,3):108}` (sum 254). Pole-best `col3+2col1`: `{(0,2):68,(0,3):42,(1,2):48,(1,3):72}` (sum 230). C12-14 change: `{(0,1):6,(0,2):74,(0,3):33,(1,2):36,(1,3):108}` (sum 257). Old paper `W9=2322`, `N9=2335`, `N10_paper=179,567,239`, `N10_old_tight=119,711,497` at identity.

**Other single-metric minimizers** (showing componentwise conflict): for j=1728 `K_loc`, `e0loc`, `H_W` are individually minimized at `col0-1col1` (`K_loc=771,698`, `e0loc=22,696`, `H_W=55`), and for j=0 `K_loc/e0loc` at the C12-14 change `col3+1col0` (`147,220/4,329`) and `H_W` at `col2-1col3` (`36`), while `W9/N9/N10/log₂U_Z/r_ext` are all minimized at identity. Thus no single non-identity shift minimizes the joint ledger.

### 3.3 Collected external-base ledger (canonical vs pole-best vs C12-14 change)

All base-1 and identically-zero exponent entries are dropped; `q(x)` is the collected quadratic exponent.

| Fixture / plan | Base `b` | Collected `q_b(x)` | `l_b` | `u_b` | `s_b` | `m_b=u+s` |
|---|---:|---|---:|---:|---:|---:|
| j1728 identity | 12 | `-x-x²` (terms h=1,2); `-8-9x-9x²` (h=3) | -386 | 0 | 387 | 387 |
| j1728 pole-best `col2-2col3` | 3 | `16x` | -96 | 96 | 97 | 193 |
| | 12 | (as above) | -386 | 0 | 387 | 387 |
| | 18 | `-2` | -2 | 16 | 3 | 19 |
| | 22 | `17-9x` | -37 | 71 | 38 | 109 |
| | 25 | `-8-7x` | -104 | 88 | 105 | 193 |
| j1728 C12-14 `col3+1col0` | 12 | (as above) | -386 | 0 | 387 | 387 |
| | 14 | `-16` | -16 | 0 | 17 | 17 |
| | 27 | `-60x` | -360 | 360 | 361 | 721 |
| | 28 | `-44+16x` | -140 | 61 | 141 | 202 |
| j0 identity | 7 | `-8-9x-9x²` | -386 | 0 | 387 | 387 |
| j0 pole-best `col3+2col1` | 5 | `54+12x` | -18 | 126 | 19 | 145 |
| | 7 | (as above) | -386 | 0 | 387 | 387 |
| | 14 | `6+6x` | -30 | 42 | 31 | 73 |
| | 15 | `-6` | -6 | 0 | 7 | 7 |
| | 18 | `-36-18x` | -144 | 72 | 145 | 217 |
| j0 C12-14 `col3+1col0` | 3 | `-18x` | -108 | 108 | 109 | 217 |
| | 7 | (as above) | -386 | 0 | 387 | 387 |
| | 15 | `-12+6x` | -48 | 33 | 49 | 82 |
| | 17 | `-6` | -6 | 0 | 7 | 7 |

Explicit `t^{E}` pair: `l=0,u=12,s=1,u+s=13` in every plan, included in `W9` as `E_*+1=13`; `Σ_b m_b = W9-13` = `387` (identity both), `901` (j1728 pole-best), `829` (j0 pole-best), `1327` (j1728 T0), `693` (j0 T0). The new change bases and their wide quadratic ranges are exactly what offsets the pole-exponent reduction.

### 3.4 Per-term pole ledger and independently optimized terms vs one shared choice

Per-term `(max_pair / den / worst_sum)` for the main plans:

| Plan | j1728 h=0 | h=1 | h=2 | h=3 | j0 h=0 | h=1 |
|---|---|---|---|---|---|---|
| identity | 360/602/394 | 354/602/394 | 354/602/394 | 306/602/394 | 108/200/122 | 68/200/122 |
| C12-14 change | 360/598/410 | 354/599/410 | 354/599/410 | 306/588/410 | 108/194/128 | 74/197/128 |
| shared pole-best | 180/356/236 | 180/364/256 | 180/364/256 | 126/458/362 | 72/176/90 | 68/194/104 |

Independent per-term optima vs shared (full tie sets in output):

| Fixture | Metric | Independent per-term minima | Ties per term | Common single `T`? | Best shared `T` / values | Gap (shared sum − indep sum) |
|---|---|---|---:|---|---|---:|
| j1728 | `maxp` | `[180,180,180,126]` (sum 666) | all `col2-2col3` | **yes** (`col2-2col3`) | `col2-2col3` `[180,180,180,126]` | 0 |
| j1728 | `den` | `[356,364,364,458]` (sum 1542) | all `col2-2col3` | **yes** | `col2-2col3` same | 0 |
| j1728 | `worst` | `[236,256,256,292]` (sum 1040) | `col2-2col3` for h=0,1,2; `col3+2col1` for h=3 | **NO** (empty) | `col3+2col1` `[274,276,276,292]` | **78 (control: infeasible independent bound)** |
| j0 | `maxp` | `[72,54]` (sum 126) | h=0 `{col3+2col1, col2-1col3}`; h=1 `col3-1col2` | **NO** | `col3+2col1` `[72,68]` | **14 (control)** |
| j0 | `den` | `[151,165]` (sum 316) | h=0 `col2-1col3`; h=1 `col3-1col2` | **NO** | `col2-1col3` `[151,178]` | **13 (control)** |
| j0 | `worst` | `[90,104]` (sum 194) | both `col3+2col1` | **yes** | `col3+2col1` same | 0 |

Thus independent term-wise optimization can look better only on incompatible metrics; the shared feasible choice has strictly larger sum than the independent lower bound, and the shared pole-best still loses the joint `W/N/CRT` ledger to identity.

### 3.5 CRT / auxiliary-prime heights (exact)

Toy block parameters: `M0=p³`, `e=2`, `h=2` levels, `s=1`, `C=6`, `m=1` (prime field; `D_Z=0`), `W9` as above.

| Fixture | Plan | `W9` | `D_Z(m=1)` | `log₂U_Z` | `U_Z` bits | primes | `ℓ_max` | `log₂∏ℓ` | CRT register bits |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| j1728 | identity | 400 | 0 | 5862.43 | 5863 | 568 | 4133 | 5869.36 | 5878 |
| j1728 | C12-14 change | 1340 | 0 | 19561.93 | 19562 | 1619 | 13697 | 19565.05 | 19578 |
| j1728 | shared pole-best | 914 | 0 | 13353.43 | 13354 | 1159 | 9377 | 13362.35 | 13370 |
| j0 | identity | 400 | 0 | 5126.70 | 5127 | 506 | 3623 | 5130.19 | 5141 |
| j0 | C12-14 change | 706 | 0 | 9026.30 | 9027 | 824 | 6337 | 9030.11 | 9042 |
| j0 | shared pole-best | 842 | 0 | 10759.45 | 10760 | 960 | 7573 | 10765.93 | 10775 |

Illustrative `m=2` height-formula sensitivity at identity: j1728 `D_Z=400`, `log₂U_Z=6262.43`, bits 6263; j0 `D_Z=400`, `log₂U_Z=5526.70`, bits 5527. Old-tight controls at identity: j1728 `W9=1560 → log₂U_Z=22768.20`, old paper `W9=2322 → 33873.54`; j0 `1560 → 19909.49`, `2322 → 29620.25`.

### 3.6 Exact identity verification performed (TOY)

* **Column-changed term identities (field):** identity 8/8 terms at `x=2,-3` (j1728) and 4/4 (j0); C12-14 `col3+1col0` 8/8 and 4/4; shared pole-best 8/8 and 4/4; independent first optima verified on the own term (`2/2` each). Wrong control dropping all J-change external entries mismatches `7/8` (j1728 T0), `4/4` (j0 T0), `5/8` (j1728 shared pole-best) — collected change bases are essential. (The `I` plan has no change entries, so its drop-control is identically 0, as expected.)
* **`C_b` composition:** `C_{|d|Y^j,v}=∏ C_{b,w}` passes `8/8` (j1728) and `4/4` (j0) at `x=2,-3` for all terms with quotient factors.
* **C10 pole formula on actual curves (local series over `F_p[[δ]]/δ^{10}`):** along the negation branch `x_2=x_1+δ, y_2→-y_1`, and the collision branch `y_2→+y_1`, for both curves:

  | `v` | formula `e_{01}` | negation order | pole `-order` | collision order | match |
  |---|---:|---:|---:|---:|---|
  | `(1,1)` | 0 | 0 | 0 | 0 | ✓ |
  | `(2,1)` | 2 | -2 | 2 | 0 | ✓ |
  | `(2,2)` | **3** (raw 4 minus equal-point exception 1) | -3 | 3 | 0 | ✓ |
  | `(3,1)` | 3 | -3 | 3 | 0 | ✓ |
  | `(3,3)` | 8 | -8 | 8 | 0 | ✓ |

  `W_{(2,0)}=Z_1=2y_1` and `W_{(0,2)}=Z_2=2y_2` verified; quotient `C_{3,(1,1)}` pole `= -ord(W_{3v})+ord(W_v) = 8 = (3²-1)·1·1` verified; `E_j` exponent 0 is the cited/used C10 regularity statement (no `Z_j` denominator in the local denominator formula).
* **C9 common-inverse-removal identities in `(Z/p³Z)[t]/(t³)` (`K_ser=2`):** for identity and shared pole-best plans, all collected-base occurrences satisfy `1≤q_b+s_b≤u_b+s_b`, `l_b≤q_b≤u_b`; power identity `U_b^{q+s}=U_b^s U_b^q`; old representation `U^{q+J_0}(U')^{J_0}=U^q`; group identity `S_new=U_sh S_old`; `U_sh^{-1}=∏(U_b')^{s_b}`; and positive node powers at a nonzero zero-divisor node value (deliberately `U(1)=p mod p³`, nonunit; no node inverse used). Checks: j1728 identity 106 / pole-best 522; j0 identity 54 / pole-best 262; node positive-power evaluations 52/260/26/130. This verifies the C9 shift/undo algebra on the actual collected exponents.

---

## 4. Cost accounting, controls, stopping rule

### 4.1 Why shifts do not minimize the joint ledger

* **Pole side:** changing `T` changes the integer coordinates of every affine net index `a(x)` and quotient index `w(x)`. The C10 pair exponent is quadratic in coordinates with same-sign support and a possible `-1` equal-point exception; mixing columns can cancel large same-sign products on some pairs (e.g. j1728 `(1,3)` 360→180, denominator 656→512), but can also activate previously zero pairs (`(2,3):0→22`) and raises others.
* **Interpolation/CRT side:** every non-identity `T` introduces nonzero J-change fixed bases (`W_{tcols[k]}`, `W_{tcols[k]+tcols[l]}`) with collected quadratic exponent polynomials over the whole domain. Because `s_b=max(0,1-l_b)` and `m_b=u_b+s_b≈u_b-l_b+1`, even small quadratic coefficients create large ranges (e.g. j1728 T0 base `27`: `u+s=721`; j0 T0 base `3`: `217`). Since `W_9` is a sum of these ranges and `N'_9`, `N_10`, `log₂U_Z` grow linearly with `W_9`, the extra bases dominate. Identity has only the unavoidable `β` base (`u+s=387`) plus the `E` pair (`13`), so `W_9=400`, `r_ext=1` — the minimum over every feasible shift. In this toy, `l_b,u_b` ranges are dominated by `β`'s `x²` coefficient `-9` (max `386` at `x=6`); any shift adding a second wide range immediately more than doubles `Σ m_b`.
* **K_loc caveat:** `K_loc` depends on `H_W,H_C`; a shift can lower `H_W` slightly (j1728 65→61 → `K_loc` 1,020,578→910,418; `col0-1col1` reaches 771,698) and C12-14 change lowers j0 `K_loc` (154,666→147,220), but the combined node bound `N_10=1+E_*+K_loc Σ m_b` and `log₂U_Z` increase because `Σ m_b` rises much more. This is an exact componentwise conflict, not an approximation.
* **Setup/search cost:** enumerating 49 candidates and evaluating the fixed change bases costs `196` column constructions, `268` column point operations, and `190` (j1728) / `250` (j0) fixed-base net evaluations (measured search time 0.2115 s / 0.1258 s; distinct new W-cache misses 55/61). Even under the most favorable pole-only accounting (one operation per pair-exponent degree saved), the search point+fixed operations (`458/518`) exceed the actual denominator-degree savings (`144/24`), and `W/N/CRT` worsen. Independent per-term shifts would require `2` (j1728 worst-sum) or `3` (j0) distinct adopted column bases across metrics, charging multiple `10`-base fixed sets (e.g. `20` vs `10` or `30` vs `10` fixed bases) and extra net column instances, with no compensating `W/N/CRT` gain. This is **Control C: setup erases savings**; the stopping rule is triggered.
* **What remains:** C9's shift `s_b=max(0,1-l_b)` and common-inverse removal are valid (PROVED local algebra; toy identities above), and C10 exact pole clearing is valid (PROVED/C10 audit; branch series here). Their compatibility with the CM gate term list is exact. But neither produces a leading-constant or `Y`-power change; both change only `D_*=2^{O(\sqrt n)}`-hidden factors. The CM `sqrt6` leading constant comes solely from `h_1≤d/2+O(1)` in the matrix-annihilator gate (published/audited), not from pole or interpolation shifts.

### 4.2 Controls summary

| Control | Result |
|---|---|
| **A. `p_0=W_e²=1` removal (C10-E18c h=0-only)** | Dropped 3 slots (j1728, terms h≥1) and 1 slot (j0); max `h_0` unchanged (`7==7`, `3==3`), so `K_loc` unaffected; removes spurious constant factors under column shifts. |
| **B. Incompatible per-term shifts** | j0 maxp `[72,54]` vs shared `[72,68]` gap 14; j0 den `[151,165]` vs shared `[151,178]` gap 13; j1728 worst-sum `[236,256,256,292]` vs shared `[274,276,276,292]` gap 78. Common tie set empty for these. **No single feasible `T` realizes independent per-term optima.** |
| **C. Setup/search cost erasure** | Charged search point+fixed ops 458/518 > pole degree saved 144/24; pole-best shifts also increase `W9` (+514/+442), `N10` (+425,322,932/+108,950,212), `log2UZ` (+7491/+5633 bits); independent multi-shift setup adds 10–20 extra fixed bases plus column-net instances. |
| **D. C11-30 cell `CM × C10-4`** | Previously `P` in `C11_PORTFOLIO_CROSSOVER_OPTION.md`; on the actual C12-14 term list C10-4 applies termwise with collected bases, `E_j=0`, exact `e_pq`/quotient formulas and identities. **Algebraically compatible (`P→C`)** under the same standing hypotheses; **zero positive joint-ledger saving**. `CM × C9-1` remains `C`; combined `N10=1+E*+K_loc Σ(u_b+s_b)` is well defined; keep `CM × C10-4` saving uncounted and `CM × C10-E9`/`C10-3`/signed-chain/E18 cross-combinations conditional as in C11-30. No double counting with `E9` (`Q(S)` vs `D_w,M_0`). |
| **E. Wrong compiled change (drop all CH external entries)** | Fails term identities `7/8` (j1728 T0), `4/4` (j0 T0), `5/8` (j1728 shared pole-best); collected J-change external bases are required and correctly included. |

### 4.3 Stopping rule verdict

**STOP** the branch "optimize paired-column shifts for pole order / count independent per-term savings on CM gate terms":
1. No shift in the 49-candidate family improves the joint ledger; identity minimizes `W_9,N'_9,N_10,log₂U_Z` and `r_ext`, and pole reductions are paired with strictly larger interpolation/CRT costs and search setup.
2. Independent per-term optima are incompatible with one shared feasible column basis on j=0 (`maxp`, `den`) and j=1728 (`worst_sum`), and even the compatible pole-only optimum (`col2-2col3` on j=1728) loses the joint ledger.
3. Setup/search operations exceed the pole-only denominator-degree saving; no credible net saving survives even before `W/N/CRT` losses.
4. C11-30 `CM × C10-4` is resolved as algebraically compatible (`P→C` on actual term list) with zero positive cost gain; do **not** add a C10-4 factor to the CM `sqrt6` saving. The certified portfolio entry remains the finite conditional CM `sqrt6` schedule and the local C9/C10 algebraic cleanups, not a new practical or asymptotic attack.

---

## 5. Proven vs toy/conditional

**Proved / exact local identities (conditional only on the cited standing hypotheses and the formulas quoted from C9/C10/CM gate):**
1. C10 pair-exponent formulas used here (`E_j` exponent 0, `e_pq(v)` including the pair-equal `-1`, quotient `(b²-1)[w_pw_q]_+`) and their branch-series behavior; C10 clearing denominator degree is `Σ_{p<q}M_pq`.
2. C9 shift algebra: `s_b=max(0,1-l_b)`, strict positivity on the whole domain and absent terms, `U^{q+s}=U^sU^q mod t^{K+1}`, `S_new=U_sh S_old`, once-per-group inverse `U_sh^{-1}=∏(U_b')^{s_b}`, old representation equality, node count `N'=1+E_*+K_ser Σ(u+s)`, and `W_9` budget including `λ^E` pairs.
3. Unimodular column-change term identity with collected `M_J` and J-change external bases; `C_b` composition identity; exact CRT `U_Z`/prime/register arithmetic.
4. Algebraic compatibility of the C10-4 pole ledger with the CM matrix-gate term list, and the negative cost verdict on the toy ledger plus setup-erasure control.

**Toy / finite-field evidence only (not proofs at scale):**
* Two tiny ordinary CM curves (`j=1728,p=29`; `j=0,p=19`), prime odd subgroup `r=13`, scalar ball `x∈[-6,6]` (13 points), `K_ser=2`, `E_*=12`, `M0=p³`, 49 single-column shift candidates (19/25 feasible), and small toy CRT parameters. Values such as `W9=400`, `N10=394,963,699` are exact for these fixtures, not estimates for deployed sizes or asymptotic constants.
* The 49-candidate family is only elementary single-column shifts `I+cE_{k,l}` with `c∈{-2,-1,1,2}` (plus identity); no claim is made that a larger or different shift family cannot have a different local tradeoff. The structural mechanism (new change bases with wide quadratic exponent ranges entering `W9`) is exact algebra, but the exhaustive optimality claim is only for the enumerated family.
* Branch-series checks cover rank-2 small vectors up to `u=6` on these two curves; the general C10 formula and E_j=0 regularity are taken from the audited C10 note/algebra, not re-proved for all ranks/characteristics here.
* No machine-checked formalization; no proof of Zhang's full Theorem 1.2 pipeline; no Lean; no random sampling/statistical claim.

**Non-claims:** no generic-curve improvement; no `O(n^(1/3))` algorithm; no practical ECDLP attack; no numerical claim for secp256k1 or any deployed curve; no change to the published/audited conditional CM `sqrt6` constant or to `D*=2^{O(\sqrt n)}`; `D*` is never set to 0/1; no C10-4/C9-1 savings are added to the CM leading-constant ledger.

---

## 6. Reproducibility and files

Run from `workspace`:
```powershell
python -X utf8 c12_cm_pole_ledger_toy.py | Out-File -Encoding utf8 c12_cm_pole_ledger_output.txt
```
Deterministic standard library only; no random choices. Saved run: **18,114 assertions passed, 0 failed**, script runtime **1.225 s** (well under 2 min), tracemalloc peak **1.641 MiB**; output saved as `c12_cm_pole_ledger_output.txt`.

* `C12_CM_POLE_LEDGER_OPTION.md` — this note: extraction, formal objective, exact ledger tables, controls, stopping rule, scope.
* `c12_cm_pole_ledger_toy.py` — deterministic stdlib script (actual C12-14 fixtures, 49-shift enumeration, C9/C10 ledgers, exact branch-series and ring checks, CRT/primes, controls).
* `c12_cm_pole_ledger_output.txt` — saved output (`18114` assertions, `0` failed, `1.225 s`, verdict `ALL C12-17 CM POLE-LEDGER CHECKS PASSED (compatibility exact; no joint ledger saving; stop shift-pole optimization)`).
