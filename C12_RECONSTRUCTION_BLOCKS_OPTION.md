# C12_RECONSTRUCTION_BLOCKS_OPTION.md

**Assignment:** C12-22 (`CODEX_NEXT_IDEAS_12.md`, Idea 22) — in Hexagon's one-root reconstruction, partition auxiliary primes by actual short-multiplier height and root availability; test whether unequal blocks reduce product height enough to drop primes after certification; exhaust partitions of eight primes and compare equal blocks, missing roots, and an intentionally nonscalar remainder; charge root search, repeated lattice reduction, modulus growth, scalar evaluations and storage; stop if selection/partition-search costs exceed calls saved.

**Date:** 17 December 2026.

**Deliverables (only these three files were created; no existing file was modified):**
- `C12_RECONSTRUCTION_BLOCKS_OPTION.md` (this note)
- `c12_reconstruction_blocks_toy.py` (deterministic standard-library exact script)
- `c12_reconstruction_blocks_output.txt` (saved UTF-8 run: **317 assertions passed, 0 failed**, wall-clock ~1.6 s; wall timings are machine-dependent, all counts/decisions are deterministic)

**Evidence labels.**
- **PROVEN** = local algebra and inequalities over the stated rings, quoting `reconstruction.tex` and the C11-21 algebra (verified exactly in the toy).
- **TOY** = exact finite computation in this workspace, useful for falsification/confirmation only; not an implementation of Zhang's full Tate/net/elliptic-net pipeline.
- **CONJECTURE** = heuristic scaling stated only in Section 6. No ordinary prime-field \(O(n^{1/3})\), practical-ECDLP, subexhaustive, generic-curve or leading-clock claim is made.

**Relevant prior material read.** `CODEX_NEXT_IDEAS_12.md` Idea 22; `C11_TRACE_RECONSTRUCTION_OPTION.md` and `c11_trace_reconstruction_output.txt`; `C11_HEIGHT_ACCOUNTING_OPTION.md` / `C11_HEIGHT_ACCOUNTING_AUDIT.md`; Hexagon `build/reconstruction.tex` (`prop:blocks`, `lem:mult`, `eq:center`–`eq:scalar`, `rem:prime`). `C11_TRACE_RECONSTRUCTION_AUDIT.md` was not present in the workspace, so the C11-21 note and saved output were used directly.

---

## 0. Verdict summary

1. **The measured-height certificate is valid and gives a real finite prime drop, but the gain comes from replacing the crude per-block proxy \(W^{1-1/(2m)}\), not from unequal partitioning. (PROVEN algebra + TOY)** For any partition \(\pi\) of retained primes, the exact multiplier norms give the rigorous bound
   \[
   \|L\|_1\le \|z\|_1\prod_{S\in\pi}\bigl(A_\nu^{2m-2}\|U_{W_S}\|_1\bigr)\le 2^H\prod_{S\in\pi}\bigl(A_\nu^{2m-2}\|U_{W_S}\|_1\bigr).
   \]
   On the main \(m=2\) scalar fixture (\(p=3\), \(q=9\), \(F_\nu=Y^2+1\), \(A_\nu=1\), \(H=6\), \(G_0=36\), \(h_0=12\)) this measured certificate on a fixed 5-prime single block satisfies the paper \(P/8\) criterion with margin \(0.964\) bits and reconstructs the scalar \(s=2\) exactly. Hexagon's worst-case greedy \(G_0\) rule on the same stream retains **10 primes in 3 blocks**; the measured 5-prime block uses **5 scalar evaluations, 125 root-scan evaluations, 1 LLL reduction and a 21-bit modulus** instead of 10, 683, 3 blocks and 50 bits — saving 5 scalar calls, 558 root-scan evaluations, 2 LLL blocks and 29 modulus bits. Under exact signed-CRT uniqueness \(2\cdot\text{bound}<P\) (weaker than the paper's \(P/8\) margin), a 4-prime prefix already certifies (saving 6 calls); 3 primes fail both criteria.

2. **Exhaustive partitions of eight usable primes do not reduce the product height enough to drop a prime. (TOY)** For \(Q_8=[5,13,17,29,37,41,53,61]\), all \(B_8=4140\) set partitions were enumerated exactly using 255 exact subset LLL reductions. The measured product factor \(F=\log_2\prod_S A_\nu^2\|U_{W_S}\|_1\) ranges only over **18.8061 to 21.6428 bits** (spread 2.837 bits):
   - minimum: the single block of all 8 primes, \(F=18.8061\);
   - equal \(4+4\) blocks: \(F=19.0042\) (0.198 bits above optimal);
   - best unequal 2-block partition \([5,13,17,53]\mid[29,37,41,61]\): \(F=18.8116\) (only 0.193 bits better than equal \(4+4\), and 0.0055 bits above single-block);
   - worst: all eight singleton blocks, \(F=21.6428\).
   The best partition is always the single block, not an unequal multi-block partition; fewer blocks are monotonically better across \(k=1,\dots,8\). Equal \(4+4\) and the optimal partition cross the exact integer-\(H\) certification threshold at the **same** \(H\): at \(H=15\) both pass (90/4140 partitions pass overall), at \(H=16\) both fail (0/4140 pass). For every 7-prime subset (drop one prime from \(Q_8\)), the best partition is again the single block, and whenever any 7-subset certifies at some \(H\) the best 2-block/equal-style partition certifies too. In particular, some 7-subsets pass \(P/8\) at \(H\le13\), none pass at \(H\ge14\) while \(Q_8\) still passes at \(H=14,15\); unequal partition search never changes whether a prime can be dropped.

3. **Root availability is a first-class cost and is not removed by partition search. (TOY)** For \(F_\nu=Y^2+1\), an odd prime has a root iff \(r\equiv1\pmod4\); half the candidate stream is unusable. Collecting the first 5/8/10 usable primes by direct root scan requires 125/320/683 trial \(F_\nu\)-evaluations (missing roots account for 91/125, 240/320, 540/683 evaluations). Missing roots cannot enter \(T_W/C_W\) (r=7 control: root `None` after 7 evaluations; pretending \(t=0\) fails \(F(0)=1\ne0\pmod7\)). An alternate-root control (\(r-t\) instead of least root) gives the same measured norm on the two tested sets, but roots still must be found and fixed; root search is charged and is actually reduced by the fixed measured-prefix stop (125 vs 683), whereas exhaustive partition refinement of \(Q_8\) still pays all 320 evaluations.

4. **Exhaustive partition selection is stopped by its own cost. (TOY)** Partition search over \(Q_8\) costs **255 subset LLL reductions** (or **17,007 block LLL reductions** if recomputed naively per partition), **4,140 partition comparisons**, and subset metadata of **4,533 U-coefficient bits + 4,889 W bits = 9,422 bits** (single-block optimum: 74 bits; equal4: 72 bits), in order to save at most **1 scalar call** (8→7), and in the tested fixtures it saves **0 additional calls**. The fixed-order measured-height prefix needs no partition search, uses only 1 LLL reduction and 1 block, and saves 5–6 scalar calls. **STOP the adaptive/exhaustive partition-by-height selection branch.** The fixed-order measured-prefix certificate is retained only as a finite toy observation; no asymptotic or leading-clock claim follows.

5. **Negative controls behave as required. (TOY)**
   - Missing-root prime 7 is rejected; 4-prime \(P/8\) fails by 1.807 bits though exact \(P/2\) passes; 3-prime prefix fails both; the all-singleton \(Q_8\) partition fails \(P/8\) at \(H=15\) while the best partition passes.
   - Intentionally nonscalar remainder \(z_{\rm arb}\) with reduction \((1,2)\bmod9\) (same \(H=6\), same multipliers) breaks the scalar hypothesis: the fixed 5-prime block yields one-coordinate output \(s_{\rm hat}=3\), with \(A_5z_{\rm arb}\bmod9=(6,5)\) nonconstant \(5\ne0\). Across all 4140 partitions, **2139/4140** accidentally make \(Az_{\rm arb}\) scalar modulo 9, with partition-dependent induced scalar \(4\) (1055 partitions) or \(5\) (1084 partitions); one-coordinate CRT still reconstructs the coordinate \(c_j\) mechanically, but this is a partition/\(A\)-dependent linear-functional scalar, not \(H_{\rm arb}\). No partition repairs failure of (H-scalar).
   - Secondary exhaustive 8-prime partition checks at \(m=3,4\) confirm the toy is not rigged to always beat the proxy: the single block is still the best partition, but measured factors (31.237 and 36.653 bits) exceed the paper proxies (30.763 and 30.790 bits) at those tiny block sizes, and all 255 subset blocks fail the per-block smallness inequality because \(A_\nu^{2m-2}\) and the tiny \(W\) dominate.

---

## 1. Hexagon one-root reconstruction blocks: exact hypothesis and certificate (PROVEN)

Source: Hexagon `reconstruction.tex` (`prop:blocks`, `lem:mult`, `eq:annihilate`–`eq:small`, `eq:center`–`eq:scalar`, `rem:prime`); C11-21 extraction.

**Setting.** \(p\) prime, \(m\) residue degree, \(q\) input/coefficient modulus, \(F(Y)\in\mathbb Z[Y]\) monic degree \(m\), \(F_\nu=F-\nu q\), \(A_\nu=\max\{1,\nu q+\sum_{i<m}|a_i|\}\), \(z=Z\bmod F_\nu\) with \(\|z\|_1<2^H\). The scalar hypothesis **(H-scalar)** says \(z\bmod q\in(\mathbb Z/q\mathbb Z)\cdot1_R\), written as scalar \(s\).

**Blocks and local multipliers.** A block is a nonempty set of usable auxiliary primes \(r\) with chosen roots \(t_r\) of \(F_\nu\bmod r\). Let \(W=\prod r\), let \(T_W\bmod W\) be the CRT of the roots, define \(C_W(Y)=(F_\nu(Y)-F_\nu(T_W))/(Y-T_W)\bmod W\), and LLL-reduce (parameter \(3/4\)) the rank-\(m\) lattice with basis \(W,WY,\dots,WY^{m-2},C_W\). The first vector \(U_W\) (or first nonzero mod \(p\) in the deterministic toy selection) satisfies
\[
(Y-t_r)U_W\equiv0\pmod{(F_\nu,r)}\quad(r\mid W),
\]
is nonzero in \(\mathbb F_q\), and if the paper block-size condition holds,
\[
A_\nu^{2m-2}\|U_W\|_1\le W^{1-1/(2m)}. \tag{1}
\]
The paper closes blocks when accumulated credit \(\sum_{r\mid W}\lfloor\log_2r\rfloor\) reaches \(h_0=2mD_0\), \(D_0=m+\lceil\log_2m\rceil+(2m-2)\lceil\log_2A_\nu\rceil\), and stops at the first block boundary with cumulative credit \(G_0=2m(H+3)\).

**Global product, exact and measured certificate.** For any partition \(\pi\) of retained primes into blocks with products \(W_S\) and \(P=\prod_S W_S\), set
\[
A=\prod_{S\in\pi}U_{W_S}\bmod F_\nu,\qquad L=Az\bmod F_\nu .
\]
By the growth inequality \(\|UV\bmod F_\nu\|_1\le A_\nu^{2m-2}\|U\|_1\|V\|_1\) (C11/`eq:growth`), induction over the blocks gives the unconditional exact-product inequality
\[
\|L\|_1\le \|z\|_1\prod_{S\in\pi}\bigl(A_\nu^{2m-2}\|U_{W_S}\|_1\bigr)
\le 2^H\prod_{S\in\pi}\bigl(A_\nu^{2m-2}\|U_{W_S}\|_1\bigr)=:B_H(\pi). \tag{2}
\]
If every block also satisfies (1), the product of the proxies gives the paper bound
\[
B_H(\pi)\le 2^H P^{1-1/(2m)}\le P/8
\quad\text{whenever}\quad P\ge2^{G_0}. \tag{3}
\]
The identities for the selected coordinate \(j\) with \(a'_j=[Y^j]A\) coprime to \(p\), \(c=[Y^j]L\), are
\[
c\equiv a'_j s\pmod q\quad\text{(uses H-scalar)},\qquad
c\equiv a'_jZ(t_r)\pmod r\quad(r\mid P)\quad\text{(holds for every remainder)}. \tag{4}
\]
Thus:
- **(PROVEN)** The measured bound (2) is always valid, independent of whether each block satisfies (1), and is computable a priori from the exact LLL vectors and the known height \(H\). It certifies exact signed-CRT uniqueness when \(2B_H(\pi)<P\) and Hexagon's streaming-CRT error proof when \(8B_H(\pi)<P\).
- **(PROVEN)** For a fixed retained prime set, \(P\) and \(\log_2P\) are partition-independent. Partitioning changes only the product of exact multiplier factors \(\prod_S A_\nu^{2m-2}\|U_{W_S}\|_1\) (and the block count/storage). The paper proxy product \(\prod_S W_S^{1-1/(2m)}=P^{1-1/(2m)}\) is also partition-independent.
- **(PROVEN)** The gap between the proxy exponent \(1-\frac1{2m}\) and the generic shortest-vector exponent \(1-\frac1m\) for an \(m\)-dimensional lattice of determinant \(W^{m-1}\) is what allows actual measured factors to be far below the proxy in favorable small-\(m\) cases. Unequal partitions have only constant/LLL-quality effects on top of that exponent.

---

## 2. Toy fixture, exact machinery, and controls (TOY)

Script: `c12_reconstruction_blocks_toy.py`; output: `c12_reconstruction_blocks_output.txt`.

### 2.1 Main fixture

Take \(p=3\), \(e=1\), \(q=9=M_0\), \(R=(\mathbb Z/9\mathbb Z)[X]/(X^2+1)\), residue field \(k=\mathbb F_9\), extension degree \(m=2\). Choose shift \(\nu=0\), so
\[
F_\nu(Y)=Y^2+1,\qquad A_\nu=\max\{1,0\cdot9+1\}=1.
\]
Take \(H=6\), giving \(D_0=m+\lceil\log_2m\rceil+(2m-2)\lceil\log_2A_\nu\rceil=2+1+0=3\), \(h_0=2mD_0=12\), \(G_0=2m(H+3)=36\).

- **Scalar positive control:** \(z_s=2+9\cdot(4X)=[2,36]\), \(\|z_s\|_1=38\), bit length \(6=H\), reduction \((2,0)\bmod9\) scalar with \(s=2\).
- **Intentionally nonscalar control:** \(H_{\rm arb}=(1,2)\), \(z_{\rm arb}=H_{\rm arb}+9\cdot(4X)=[1,38]\), same norm scale/\(H=6\), reduction \((1,2)\bmod9\) non-scalar.
- **Prime stream:** odd primes \(5,\dots,89\) excluding \(p=3\), each tested by the direct trial scan \(t=0,\dots,r-1\) of \(F_\nu(t)\bmod r\) (the Hexagon direct-root-scan model). Usable primes are exactly \(r\equiv1\pmod4\) for \(Y^2+1\): \([5,13,17,29,37,41,53,61,73,89]\); missing-root primes are \(r\equiv3\pmod4\): \([7,11,19,23,31,43,47,59,67,71,79,83]\).
- **Exact block construction:** CRT roots \(T_W\), quotient \(C_W\), exact `Fraction` LLL with deterministic tie rule, first row nonzero mod 3, verify \(F_\nu(T_W)\equiv0\bmod W\), root residues, quotient identity mod \(W\), annihilation at every block prime, and the exact integer form of (1): \((A_\nu^{2m-2}\|U_W\|_1)^{2m}\le W^{2m-1}\). For \(m=2,A_\nu=1\) this is \(\|U_W\|_1^4\le W^3\).
- **Exact certificate decisions:** all pass/fail decisions use integer comparisons \(8\cdot 2^H\prod_S\text{factor}_S<P\) (paper \(P/8\)) and \(2\cdot 2^H\prod_S\text{factor}_S<P\) (exact signed CRT uniqueness); floats are used only for printed log tables.
- **Scalar evaluations:** each retained prime is evaluated once at its root, \(Z(t_r)\bmod r\), and the same value is reused for all coordinates; residue relation (4) is verified for every coordinate and every prime. Signed CRT recovers the selected integer coordinate \(c_j\) exactly.

### 2.2 Root availability and root-scan accounting (TOY)

| retained usable count | candidates scanned (primes \(5\ldots\le\) last) | total \(F_\nu\)-evals | usable-prime evals | missing-root evals | usable list |
|---:|---:|---:|---:|---:|---|
| 5 | 10 (up to 37) | **125** | 34 | 91 | \(5,13,17,29,37\) |
| 8 | 16 (up to 61) | **320** | 80 | 240 | \(5,13,17,29,37,41,53,61\) |
| 10 | 22 (up to 89) | **683** | 143 | 540 | \(5,13,17,29,37,41,53,61,73,89\) |

- Usable roots in the scan are the least roots: \((5,2),(13,5),(17,4),(29,12),(37,6),(41,9),(53,23),(61,11),\dots\); every missing prime \(r\equiv3\pmod4\) consumes all \(r\) trial evaluations.
- **Missing-root rejection:** for \(r=7\), root=`None` after 7 evaluations; pretending \(t=0\) fails \(F_\nu(0)=1\not\equiv0\pmod7\), so \(C_W\) cannot be formed at a root. Such primes must be skipped; root search is charged.
- **Root-choice control:** replacing every chosen root by \(r-t\) gives blocks that still annihilate the chosen roots and have the same measured norms (Q5: 1187; Q8: 458349). Root choice must still be found and canonicalized; the toy does not exploit alternative roots and shows no height change for these two sets.
- The 5-prime measured stop substantially reduces root search (125 vs 683 evaluations); exhaustive partition refinement of \(Q_8\) starts from the full 8-prime scan (320 evaluations) and cannot avoid it.

### 2.3 Measured-height prefix table: prime drop after certification (TOY, \(m=2,H=6\))

| prefix \(n\) | primes | \(P\) | \(\log_2P\) | \(\|U\|_1\) | \(F=\log_2(A_\nu^2\|U\|)\) | \(B_H=2^H\|U\|_1\) | \(P/8\) margin | cert \(P/8\) | cert exact \(P/2\) | \(\|L\|_1\) | signed CRT \(c_j\) | output \(\hat s\) |
|---:|---|---:|---:|---:|---:|---:|---:|:---:|:---:|---:|:---:|---:|
| 2 | 5,13 | 65 | 6.022 | 9 | 3.1699 | 576 | -6.148 | no | no | 338 | mismatch | 4 |
| 3 | 5,13,17 | 1105 | 10.110 | 37 | 5.2095 | 2368 | -4.100 | no | no | 1274 | mismatch | 7 |
| 4 | 5,13,17,29 | 32045 | 14.968 | 219 | 7.7748 | 14016 | -1.807 | **no** | **yes** | 8138 | match | 2 |
| **5** | **5,13,17,29,37** | **1185665** | **20.177** | **1187** | **10.2131** | **75968** | **+0.964** | **yes** | **yes** | **44694** | **match** | **2** |

- The 5-prime block itself is a formal Hexagon block: credit \(2+3+4+4+5=18\ge h_0=12\), smallness exact check \(1187^4=1{,}985{,}193{,}642{,}961\le 1{,}185{,}665^3=1{,}666{,}809{,}626{,}278{,}954{,}625\) passes, root/annihilation/quotient identities all pass. Only the stopping rule is tightened from the worst-case credit \(P\ge2^{G_0}\) to the measured certificate \(8B_H<P\); that is why fewer primes are needed.
- \(P/8\): \(8\cdot75968=607{,}744<1{,}185{,}665\); margin \(20.177-3-6-10.2131=0.964\) bits. Exact signed uniqueness \(P/2\): \(2\cdot75968=151{,}936<1{,}185{,}665\), margin \(2.964\) bits.
- 4-prime prefix fails paper \(P/8\) (margin \(-1.807\) bits) but passes exact \(P/2\) uniqueness (margin \(+0.193\) bits), with \(c_j\) and signed CRT matching and \(\hat s=2\). 3-prime prefix fails both certificates.
- Residue relation \([X^i]L\equiv A_iZ(t_r)\pmod r\) holds for all \(i=0,1\) and every retained prime in every row; exactly one scalar evaluation per retained prime is used.

### 2.4 Hexagon greedy \(G_0\) baseline (same fixture, TOY)

Using the paper rule (\(h_0=12\), close blocks on credit, stop at block boundary with cumulative credit \(\ge G_0=36\)):

| block | primes | credit | \(W\) bits | \(\|U_W\|_1\) | smallness |
|---:|---|---:|---:|---:|:---:|
| 0 | 5,13,17,29 | 13 | 15 | 219 | pass |
| 1 | 37,41,53 | 15 | 17 | 401 | pass |
| 2 | 61,73,89 | 17 | 19 | 885 | pass |

- Retained primes: **10** usable primes, 3 blocks, total credit 45 \(\ge36\), \(P\approx2^{49.859}\) (50 bits), \(\prod\|U_W\|_1=77{,}719{,}815\) (\(F=26.2118\) bits).
- Paper proxy bound \(H+\tfrac34\log_2P=43.394\) bits, \(P/8\) margin \(3.465\) bits; measured bound \(H+F=32.212\) bits, \(P/8\) margin \(14.647\) bits. One scalar evaluation per prime gives 10 scalar calls; signed CRT recovers \(s=2\).
- Comparison table (same fixture):

| strategy | primes | blocks | scalar evals | root-scan evals | LLL blocks | \(P\) bits | \(P/8\) cert | exact \(P/2\) |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|
| Hexagon greedy \(G_0\) rule | 10 | 3 | 10 | 683 | 3 | 50 | yes | yes |
| measured 5-prime single block | 5 | 1 | 5 | 125 | 1 | 21 | yes | yes |
| measured 4-prime single block | 4 | 1 | 4 | 87 | 1 | 15 | no | yes |
| measured 3-prime single block | 3 | 1 | 3 | 32 | 1 | 11 | no | no |

Measured-prefix saving over greedy baseline: **-5 primes, -5 scalar evals, -558 root-scan evaluations, -2 LLL blocks, -2 blocks, \(P\) bits 50→21**. This is a finite toy gain from measured certification on a fixed prefix, not from partition search.

---

## 3. Exhaustive partitions of eight primes \(Q_8\) (TOY)

### 3.1 Subset cache and partition factor

Let \(Q_8=[5,13,17,29,37,41,53,61]\), \(P_8=157{,}163{,}452{,}745\approx2^{37.193475}\) (38 bits). All 255 nonempty subsets \(S\subseteq Q_8\) were independently processed: CRT roots verified, quotient identities verified, LLL reduced exactly, annihilation verified at every prime in \(S\), \(U_S\not\equiv0\pmod3\). All 255 subsets satisfy the paper per-block smallness inequality \(\|U_S\|_1^4\le W_S^3\) at this \(m=2,A_\nu=1\) scale. However, only **76/4140** partitions have every block credit \(\ge h_0=12\), i.e. are formal Hexagon block partitions under the paper's block-size rule; the other 4064 fail the \(h_0\) credit rule even though their measured certificate is valid.

The all-4140 partition enumeration used the exact subset cache (each block factor is an integer), and all exact certification tests use \(8\cdot2^H\prod_S\text{factor}_S<P_8\). Results:

| partition class | blocks | factor \(F=\log_2\prod_S\|U_S\|_1\) | gain vs equal4 |
|---|---:|---:|---:|
| minimum: single block \([255]\) | 1 | **18.806087** | +0.198120 |
| best 2-block unequal: \([5,13,17,53]\mid[29,37,41,61]\) | 2 | 18.811579 | +0.192628 |
| equal \(4+4\): \([5,13,17,29]\mid[37,41,53,61]\) | 2 | 19.004207 | 0 |
| best 3-block | 3 | 18.821958 | +0.182249 |
| best 4-block | 4 | 19.209151 | -0.204944 |
| worst: all 8 singleton blocks | 8 | **21.642810** | -2.638603 |

Full spread across 4140 partitions: **2.836723 bits**. Best partition by block count \(k=1,\dots,8\) is strictly increasing in \(k\):
\(18.8061, 18.8116, 18.8220, 19.2092, 19.6215, 20.1591, 20.8961, 21.6428\).
The smallest block count (one block, i.e. merging all primes into one block) is optimal; unequal blocks never outperform the best lower-block-count partition. Equal4 → best unequal2 saves only 0.193 bits; best unequal2 → single block saves only 0.0055 bits.

Representative partition table at fixture \(H=6\) (exact):

| label | blocks (primes) | \(F\) bits | \(H+F\) bound log2 | \(P/8\) margin | cert \(P/8\) | cert \(P/2\) | \(\|L\|_1\) |
|---|---|---:|---:|---:|:---:|:---:|---:|
| best1 | [5,13,17,29,37,41,53,61] | 18.8061 | 24.8061 | 9.387 | yes | yes | 17,146,298 |
| equal4 | [5,13,17,29] \| [37,41,53,61] | 19.0042 | 25.0042 | 9.189 | yes | yes | 17,146,298 |
| best2 unequal | [5,13,17,53] \| [29,37,41,61] | 18.8116 | 24.8116 | 9.382 | yes | yes | 17,146,298 |
| all singleton | [5]\|[13]\|[17]\|[29]\|[37]\|[41]\|[53]\|[61] | 21.6428 | 27.6428 | 6.551 | yes | yes | 17,146,298 |

For these four Q8 partitions the actual \(\|L\|_1\) happens to be identical (17,146,298), further confirming that partition choice did not reduce the actual product height here; only the certified multiplier product changed by at most 2.837 bits across all partitions and 0.198 bits between equal4 and single-block.

### 3.2 Certification threshold scan over \(H\)

Exact count of the 4140 partitions satisfying paper \(P/8\), \(8\cdot2^H\prod_S\text{factor}_S<P_8\):

| \(H\) | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| passing partitions | 4140 | 4140 | 4140 | 4140 | 4140 | 4140 | 4140 | 4110 | 2594 | 90 | 0 |

- At the fixture \(H=6\), all 4140 partitions pass with huge slack; at the boundary \(H=15\), only 90/4140 pass; at \(H=16\), none pass.
- **Equal4 and best1 have identical pass/fail boolean at every integer \(H=6,\dots,16\)** (both pass through \(H=15\), both fail at \(H=16\)). Exhaustive partition optimization cannot change the 8-prime certification threshold.
- The all-singleton partition fails \(P/8\) at \(H=15\) while the single-block best passes: the measured spread is real for extreme bad partitions, but it does not create a prime drop versus good/equal partitions.

### 3.3 Seven-prime subsets and prime-drop test

For each 7-prime subset of \(Q_8\) (drop one prime), all partitions of the 7 primes were evaluated exactly using the same subset cache (no extra LLL calls because subset multipliers depend only on the subset). "best2" is the best 2-block partition; as shown in the output table, the best 7-prime partition is always the single block (mask \(127\) mapped into Q8 bits), matching the Q8 result.

| dropped prime | \(\log_2P_7\) | best \(F\) (1 block) | best2 \(F\) | \(P/8\) margin at \(H=12\) | \(P/8\) margin at \(H=15\) |
|---:|---:|---:|---:|---:|---:|
| 5 | 34.8715 | 17.9195 | 17.9355 | +1.952 | -1.048 |
| 13 | 33.4930 | 17.1459 | 17.1513 | +1.347 | -1.653 |
| 17 | 33.1060 | 16.9526 | 16.9646 | +1.153 | -1.847 |
| 29 | 32.3355 | 16.4133 | 16.4169 | +0.922 | -2.078 |
| 37 | 31.9840 | 16.3417 | 16.3548 | +0.642 | -2.358 |
| 41 | 31.8359 | 16.3597 | 16.3672 | +0.476 | -2.524 |
| 53 | 31.4656 | 15.8712 | 15.8746 | +0.594 | -2.406 |
| 61 | 31.2627 | 16.0811 | 16.0889 | +0.182 | -2.818 |

Exact boolean checks for every dropped prime and every integer \(H=6,\dots,16\):
- for paper \(P/8\), whenever the best partition of a 7-subset certifies, its best2 (2-block) partition certifies too;
- the same statement holds for exact \(P/2\) uniqueness;
- some 7-subsets pass \(P/8\) at \(H\le13\); **none pass at \(H\ge14\)** although \(Q_8\) passes at \(H=14\) and \(H=15\);
- at \(H=13\), where 7-subsets first approach the boundary, best2 equal-style partitions also pass (e.g. smallest positive margins 0.153 bits best vs ~0.141 bits best2 for drop17), and at \(H=14\) both best and best2 fail.

Thus no unequal-partition choice can certify a 7-prime subset where an equal/2-block or single-block partition cannot; the measured-height prime drop comes from the factor gap (paper proxy \(W^{3/4}\) vs actual \(\approx W^{1/2}\) at \(m=2\)), not from partition optimization.

---

## 4. Cost accounting and stopping rule (TOY)

### 4.1 Charged items

| item | measured 5-prime fixed prefix | greedy \(G_0\) baseline | Q8 exhaustive partition search |
|---|---:|---:|---:|
| retained primes / scalar evals | 5 | 10 | 8 (Q8); only ≤1 call theoretically droppable, 0 actually |
| root-scan \(F_\nu\)-evals | 125 | 683 | 320 (all Q8 roots must be found) |
| lattice reductions (LLL blocks) | 1 | 3 | **255** subset LLLs (naive per-partition sum **17,007** blocks) |
| partition comparisons | 0 | 0 | **4,140** |
| product modulus \(P\) bits | 21 (\(P=1{,}185{,}665\)) | 50 (\(P\approx2^{49.859}\)) | 38 fixed (\(P_8\approx2^{37.193}\)); partition does not change \(P\) |
| block \(W\) bits sum / max | 21 | 15+17+19=51 | best1 38; equal4 38; subset sum 4,889 |
| \(U\)-vector coefficient bits | 18 (U=[-1084,103]) | 14+16+18=48 | best1 36; equal4 34; all 255 subsets 4,533 (max coeff 19 bits) |
| extra metadata storage | roots + T_W + block list (~tiny) | 3 block records | 255 subset records: U bits 4,533 + W bits 4,889 = **9,422 bits** before roots/CRT metadata; ~127× single-block 74 bits |
| modulus growth check | \(P/8\) margin +0.964 bits | proxy margin +3.465, measured margin +14.647 | partition changes only 0.198 bits (equal4 vs best) / 2.837 bits (max spread) of bound factor |

Indicative wall-clock in the saved Python run: building the 255 subset LLL cache + evaluating 4,140 partitions took about 0.045 s, while one scalar evaluation of a degree-2 polynomial at a small prime is a few modular operations (microseconds); this timing is illustrative only and non-deterministic, whereas the deterministic operation counts above already decide the comparison. Even in the paper's abstract cost model, 255 LLL reductions (or 17,007 naive) to save at most one scalar evaluator call is an unequivocal loss.

### 4.2 Stopping verdict

**STOP** adaptive/exhaustive partition-by-height selection (and any selection rule that scans many subsets/partitions to squeeze the block product factor):
- The partition search over eight primes costs 255 exact LLL reductions (minimum, via subset caching; 17,007 block reductions without caching), 4,140 partition evaluations, and ~9.4 kbit of cached U/W metadata, while saving at most 1 scalar evaluation (and actually 0 additional calls in the tested fixture because equal-style partitions certify whenever unequal best partitions do).
- Root search (320 evaluations for Q8) is unavoidable for the fixed 8-prime set and cannot be reduced by partition search; storage grows by >100× over the single-block/equal4 certificate.
- The only positive finite finding is the **fixed-order measured-height certificate**: using the exact LLL norm of one fixed block instead of the worst-case credit \(G_0\) rule drops the toy scalar fixture from 10 primes/3 blocks/10 scalar evals to 5 primes/1 block/5 scalar evals (paper \(P/8\)), or 4 primes under exact \(P/2\), while also reducing root scans (683→125), LLL calls (3→1) and \(P\) bits (50→21). No partition search is used; this is a finite reconstruction accounting gain only.

---

## 5. Negative and secondary controls (TOY)

1. **Missing roots.** \(r=7\) has no root of \(Y^2+1\); direct scan spends 7 evaluations and returns `None`. Pretending \(t=0\) fails the root equation, so `C_W` is not defined. All 8 missing primes among the first 16 candidates are skipped and charged.
2. **Boundary certificate failures.** 4-prime prefix fails paper \(P/8\) by 1.807 bits (though exact \(P/2\) passes with margin 0.193 bits and reconstructs \(s=2\)); 3-prime fails both; 2-prime fails both and actual \(\|L\|_1>P/2\). At \(H=15\), all-singleton Q8 partition fails \(P/8\) while best single block passes.
3. **Alternate roots.** Replacing least roots by \(r-t\) keeps \(\|U_{Q5}\|_1=1187\) and \(\|U_{Q8}\|_1=458349\) and all annihilation checks pass; root choice does not rescue partition search but must be canonicalized/charged.
4. **Intentionally nonscalar remainder.** \(z_{\rm arb}=[1,38]\) has \(z_{\rm arb}\bmod9=(1,2)\) non-scalar, same \(H=6\) and same block multipliers as the scalar control.
   - Fixed best 5-prime block: \(A_5=[-1084,103]\), \(L_{\rm arb}=[-4998,-41089]\), \(\|L_{\rm arb}\|_1=46087\); selected \(j=0\), \(a'_0\bmod9=5\), \(c_0=-4998\equiv6\pmod9\); signed CRT exactly recovers \(c_0\) (identity (4) second line holds for any remainder), but one-coordinate output is \(\hat s=3\), not meaningful for \(H_{\rm arb}\); \(A_5z_{\rm arb}\bmod9=(6,5)\) has nonconstant coordinate \(5\ne0\).
   - Across all 4140 partitions of Q8, **2139/4140** accidentally make \(Az_{\rm arb}\) scalar modulo 9; the induced scalar is \(4\) on 1055 partitions and \(5\) on 1084 partitions. It is partition-dependent and does not reconstruct \(z_{\rm arb}\) or \(H_{\rm arb}\). No partition optimization can repair violation of (H-scalar).
5. **Secondary degrees \(m=3,4\) with eight usable primes each.**
   - \(m=3\): \(F_\nu=X^3+2X^2+1\), \(A_\nu=3\), first eight usable primes \([11,13,17,23,31,37,43,47]\), \(P\approx2^{36.9154}\) (37 bits), total credit 33 vs \(h_0=78\). Exhaustive 4140 partitions: min \(F=31.2370\) (single block), max \(F=78.5430\) (8 singletons), spread 47.306 bits; best \(F\) by \(k=1..8\) strictly increasing; paper proxy \((1-1/(2m))\log_2P=30.7628\), so measured min is **+0.4742 bits worse** than proxy; all 255 subsets fail smallness.
   - \(m=4\): \(F_\nu=X^4+X^3+X^2+1\), \(A_\nu=3\), first eight usable primes \([11,13,17,19,23,29,31,41]\), \(P\approx2^{35.1886}\) (36 bits), total credit 31 vs \(h_0=144\). Exhaustive 4140 partitions: min \(F=36.6531\) (single block), max \(F=107.5149\) (8 singletons), spread 70.862 bits; paper proxy \(=30.7900\), measured min **+5.8632 bits worse**; all 255 subsets fail smallness.
   - In both, the single block remains the best partition and increasing block count is monotonically worse; measured-height optimization is not universally favorable at tiny block sizes with large \(A_\nu^{2m-2}\) prefactors and insufficient credit for formal blocks.

---

## 6. Exact/proven vs toy vs conjecture; limits

**PROVEN (algebra, cited from Hexagon/C11 and verified exactly in toy).** For any partition of rooted primes, (2) bounds \(\|L\|_1\) by the known height times the product of exact LLL multiplier factors; selecting \(j\) with \(a'_j\) coprime to \(p\) gives (4), and signed CRT determines \(c\) uniquely whenever \(2B_H(\pi)<P\) (paper \(P/8\) sufficient for the truncated streaming proof). Measured factors are independent of the scalar hypothesis; root usability is required to define \(C_W\) and (4)'s second congruence. The scalar first congruence requires (H-scalar); a non-scalar remainder cannot be repaired by reblocking.

**TOY (exact finite observations, one main fixture plus two secondary-degree partition studies).** On \(m=2,q=9,F_\nu=Y^2+1,A_\nu=1,H=6\):
- measured fixed-prefix certificate drops retained primes 10→5 (paper \(P/8\)) or 10→4 (exact \(P/2\)), saving 5–6 scalar evals and associated root/LLL/modulus work;
- exhaustive 4140 partitions of Q8 have only 2.837 bits spread, best is single block, best unequal 2-block gains 0.193 bits over equal4, no 7-subset/partition threshold is changed by unequal partitioning, and actual \(\|L\|_1\) coincides for representative Q8 partitions;
- missing roots halve root availability in the candidate stream and dominate root-scan cost;
- exhaustive partition search costs 255 LLLs/17007 naive/4140 comparisons/9.4 kbit cache to save at most 1 scalar call (actual 0), so the adaptive partition branch is stopped;
- nonscalar remainder fails one-coordinate reconstruction (fixed output 3; 2139/4140 accidental scalar partitions with induced scalar 4 or 5);
- m=3,4 eight-prime exhaustive partitions have best single block and measured factors above the paper proxy at tiny block size.

**CONJECTURE (heuristic only, not proved).** Generic LLL shortest-vector scale in a rank-\(m\) lattice of determinant \(W^{m-1}\) is roughly \(W^{1-1/m}\), versus the paper's proved bound factor \(W^{1-1/(2m)}\). If this scale holds with controlled constants, the measured certificate condition \(H+3+(1-1/m)\log_2P<\log_2P\) would require \(\log_2P\gtrsim m(H+3)\) instead of Hexagon's \(2m(H+3)\), roughly halving required prime-product bits (and prime count) at larger scale. The toy at \(m=2\) realizes exactly this nearly factor-2 drop (10→5 primes), but \(m=3,4\) tiny blocks do not, and no uniform LLL-quality theorem, no bound on \(A_\nu\) prefactors at paper scale, and no savings in the number \(N\) of node evaluators or postprocessing are proved here. This remains in the \(D_*\)-suppressed hidden-factor accounting if it holds at all; it changes neither the leading clock \(D_*(Y^{10}+Y^6n^{d/2})\) nor the leading constant \(\sqrt{12}\).

**Limits.** Only one small Galois-ring fixture \(R=(\mathbb Z/9\mathbb Z)[X]/(X^2+1)\) with exact Fractions LLL and direct trial root scans; no Zhang Tate-series/elliptic-net node reconstruction, no large \(q\), no interval/Gaussian evaluator, no full GR(27,3)/GR(27,5) pipeline. Root availability is tested only for roots of \(F_\nu\) (no digit-base zero exclusions beyond root existence). The m=3,4 checks study partition height only, not scalar reconstruction. Wall-clock timings are single-run Python measurements, not deterministic counts. No Lean/formal verification; the local algebra is elementary and verified by exact toy assertions.

**No result here changes published constants or establishes ordinary prime-field \(O(n^{1/3+o(1)})\), practical-ECDLP or generic-curve work.**

---

## 7. Reproduction

From `workspace` (UTF-8 output):

```powershell
cmd /c "python -X utf8 c12_reconstruction_blocks_toy.py > c12_reconstruction_blocks_output.txt"
```

Saved run: **317 passed, 0 failed**, wall-clock ~1.6 s (timings machine-dependent; all counts, prime lists, LLL rows, factors, certificates, CRT outputs, negative controls and assertions are deterministic and exact). The saved output contains the full 22-prime root scan table, prefix table, greedy blocks, all 4140-partition summaries and boundary counts, 7-subset table, representative partition table, cost/storage table, non-scalar accidental-scalarity distribution, and m=3/4 partition tables.
