# CODEX9 cost modeller option: streaming count-only ledger for Zhang EC

**Date:** 16 December 2026
**Scope:** `CODEX_NEXT_IDEAS_9.md` A.2/A.3; Zhang EC preprint Sections 4, 7, 8, 9, 10; official `search.tex` (4.1). This is a count-only/streaming model of the two displayed terms of (10.5), not a proof audit, not a runtime measurement of an implementation, and not an ECDLP or \(O(n^{1/3})\) claim.

**Deliverables (only these were created):**
- `CODEX9_COST_MODELLER_OPTION.md` (this file)
- `codex9_cost_modeller.py` (stdlib-only deterministic script)
- `codex9_cost_modeller_output.txt` (full run output; runtime printed at end)

Last run: **0.386 s** (well under 2 minutes), deterministic apart from the timing line.
Reproduce: `python codex9_cost_modeller.py` (or pipe to a file).

---

## 1. Exact parameter rule implemented

Let \(M=\lceil\log_2 q\rceil\) be the field bit size used in the requested baselines (\(M=256,4096,16384\)), and let \(n=3+\lceil\log_2 q\rceil=3+M\) be Zhang's bit length. Using \(M\) directly instead of \(n=3+M\) does not reproduce the published \(M=256\) or \(M=16384\) rows.

From `search.tex` (4.1), all exact integers:

\[
\ell=\lceil\log_2 n\rceil,\quad
a=\lceil\sqrt n\rceil,\quad
d=\left\lceil\sqrt{\frac{12n}{\ell}}\right\rceil,\quad
g=\left\lceil\frac{a}{d}\right\rceil,\quad
A_{\rm rad}=2^{\lceil n/(2a)\rceil},
\]
\[
B=A_{\rm rad}^{2}+1,\qquad Y=B^{g}.
\]

The extracted PDF text prints `A_rad = 2⌈n/(2a)⌉` (flattened superscript); official `search.tex` has the exponent, and \(M=256\Rightarrow A_{\rm rad}=256, B=65537\) confirms it. The script also checks, with exact integer powers: \(B\) odd, \(B^a>2^n\), \(Y^d\ge B^a\), and \(gd\le a+d\).

Displayed terms of (10.5):

\[
\log_2(\text{long})=10\log_2 Y,\qquad
\log_2(\text{local})=6\log_2 Y+\frac d2\log_2 n,
\]
\[
T\le D_*\bigl(Y^{10}+Y^6 n^{d/2}\bigr),\qquad D_*=2^{O(\sqrt n)}.
\]

Here \(n\) is the input bit length \(3+\lceil\log_2 q\rceil=16387\) at the 16,384-bit baseline. The local exponent is \(n^{d/2}\), **not** field-bits\(^{d/2}\) and not \(p^{d/2}\); its log2 contribution is exactly \((d/2)\log_2 n\). In the modeller, `joint_max = max(long,local)` and `joint_sum = log2(2^long+2^local)`; they agree to \(<0.001\) bits whenever the two terms are far apart.

---

## 2. Verified baseline rows

| \(M\) | \(n\) | \(a\) | \(d\) | \(g\) | \(A_{\rm rad}\) | \(\log_2B\) | \(\log_2Y\) | long | local | joint_max | joint_max/\(X_n\) | exact flags |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 256 | 259 | 17 | 19 | 1 | \(2^8\) | 16.000022 | 16.000022 | 160.000220 | 172.159811 | 172.159811 | 3.7782 | all pass |
| 4096 | 4099 | 65 | 62 | 2 | \(2^{32}\) | 64.000000 | 128.000000 | 1280.000000 | 1140.032745 | 1280.000000 | 5.7711 | all pass |
| 16384 | 16387 | 129 | 115 | 2 | \(2^{64}\) | 128.000000 | 256.000000 | 2560.000000 | 2341.015188 | 2560.000000 | 5.3447 | all pass |

\(X_n=\sqrt{n\log_2 n}\). Comparison with `CODEX_NEXT_IDEAS_9.md` A.2:
- 256 bits: CODEX \(a,d,g=(17,19,1)\), logY=16.00002, long=160.00, local=172.16 — **verified**.
- 4096 bits: not tabulated there; exact rule gives \((65,62,2)\), logY=128, long=1280, local=1140.03.
- 16384 bits: CODEX \((129,115,2)\), logY=256, long=2560, local=2341.02 — **verified** (2341.015).
- 16384 candidate \((129,129,1)\): CODEX logY=128, long=1280, local=1671.02 — **verified** (long=1280.000000, local=1671.017037, joint_max=1671.017037, \(g=1,d=a\)).

Exact inequality audit for the candidate and failure modes (M=16384):

| case | \(a,d,g\) | \(A_{\rm rad}\) | \(B\) odd | \(B^a>2^n\) | \(Y^d\ge B^a\) | \(gd\le a+d\) | pass |
|---|---|---:|---:|---:|---:|---:|---:|
| published | 129,115,2 | \(2^{64}\) | Y | Y | Y | Y | Y |
| candidate | 129,129,1 | \(2^{64}\) | Y | Y | Y | Y | Y |
| candidate min-even \(A\) | 129,129,1 | 13184748693316667156 | Y | Y | Y | Y | Y |
| bad \(g=1,d=115\) | 129,115,1 | \(2^{64}\) | Y | Y | **N** | Y | N |
| bad odd \(A=\min A_{\rm any}\) | 129,129,1 | 13184748693316667155 | **N** | Y | Y | Y | N |
| bad \(A=2^{63}\) | 129,129,1 | \(2^{63}\) | Y | **N** | Y | Y | N |
| dominated neighbor | 129,130,1 | \(2^{64}\) | Y | Y | Y | Y | Y (larger local) |

Min-even \(A_{\rm rad}\) gives \(\log_2 B=127.031008\) vs 128 for the paper's power-of-two \(A_{\rm rad}\) (saving 0.968992 bits in \(\log_2B\)); candidate displayed terms become long=1270.31, local=1665.20. This is a finite-size \(O(1)\) log-radix saving only. Sections 4-10 only use \(A_{\rm rad}\) as \(u\) in (6.4), and Lemma 6.1 requires \(A\) even with \(B=A^2+1\); no power-of-two identity was found there, but adopting non-power-of-two \(A_{\rm rad}\) still requires an independent proof-guide check.

The exact candidate is therefore valid under all four (4.1) inequalities, not just an informal relaxation: it trades \(d:115\to129\) for \(g:2\to1\), lowering displayed long scans 2560→1280 and local 2341.02→1671.02.

---

## 3. Hidden \(D_*\), \(Y\) powers and loop ledger

`D*` is an unspecified \(2^{O(\sqrt n)}\) time/space multiplier with \(\log_2D_*=o(X_n)\); it is **not** set to one. Derivable bounds from Sections 4,7,8,9,10:

| item | bound / formula | source / note |
|---|---|---|
| global queries | \(\le D_*\) | §4.2–4.3, §10.1; includes order/search/recovery |
| sums (4.6) per query | \(\le D_*\) | nets/quotients; \(h_0\le4d-1\), \(h_1\le d\), odd \(b_\nu\le Y\), columns \(s=O(a+gd)\) |
| slope/branch choices | \((2g+4)^d\le D_*\) | §6.2–6.3; \(\log_2=d\log_2(2g+4)\) |
| truncation degree | \(K\le D_*Y^2\); \(K\ge\max(4Y^2,128s^2(e_0+1))\) | §10.1, (5.2) |
| nodes per group | \(N=1+E_*+3Kr_0J_0\le D_*Y^2\) | (7.4); \(J_0=C^2+1\), \(E_*\le Y^2D_*\) |
| total node calls | \(N_0\le D_*Y^2\) | Lemma 10.1 (absorbs \(D_*\) queries) |
| live outer arrays | \(S\le D_*(K+N)\le D_*Y^2\) bits | Lemma 10.1; peak space \(D_*Y^2\) bits |
| outer record operations | \(G\le D_*Y^8\) | Lemma 10.1: \(K^4+NK+N^3+K+N\le D_*Y^8\) |
| frequency tuples per node | \(N_f\le D_*Y^4\) | Prop. 8.1: \(\le D_*(B^2n^{O(1)})^{2g}\le D_*B^{4g}=D_*Y^4\) |
| work per frequency tuple | \(\le D_*n^{d/2}\) | Thm 9.1/(10.2): \((O(X_n))^d=D_*n^{d/2}\) plus polynomial factors |
| local work per node | \(L_0\le D_*Y^4n^{d/2}\) | Lemma 10.3: \(2^d\le D_*\) signs × frequency tuples |
| local workspace | \(S_0\le D_*\) bits | Lemma 10.3 |
| single-tape total | \(T\le(1+R_0)^{O(1)}[(G+N_0+1)(1+S+S_0)+N_0(L_0+1)(1+S_0)]\) | Lemma 10.4; gives \(D_*^2Y^{10}+D_*^3Y^6n^{d/2}\) |

Thus the displayed \(Y^{10}\) comes from \(G\cdot S\): \(Y^8\) outer record operations × \(Y^2\) live-array bits/scan. The displayed \(Y^6n^{d/2}\) comes from \(N_0L_0S_0\): \(Y^2\) nodes × \(Y^4\) frequency tuples per node × \(n^{d/2}\) per tuple. Other derived terms (\(N_0S\sim Y^4\), \(G S_0\sim Y^8\), Horner \(N K\), Lagrange \(N^3\), cross-call copies) are lower \(Y\)-powers and are absorbed into \(D_*Y^{10}\) or \(D_*Y^6n^{d/2}\).

Concrete hidden snapshots at 16384 (published g=2 vs candidate g=1, public A): \(\log_2J^*=261.0\) where \(J^*=a(B-1)^2/4\); \(\log_2(8aB)=138.0\); digit-recovery query log2 \(\approx138.5\); illustrative \(H_h\) at \(h=a\): log2 \(\approx263.4\); slope-choice log2 \(=345.0\) (g=2) vs \(333.5\) (g=1); leading \(N_f\) \(B^{4g}\) log2 \(=1024\) vs \(512\) (already leading part of \(Y^4\)). At 4096 those branch logs are 186.0; at 256 49.1. The exact \(N\) lower bound needs \(E_*,K,C,r_0\) not derivable from \(n\) alone; for the secp256k1 conditional example in CODEX9 D the script reproduces exactly \(\log_2N_0=160.024237\) and \(\log_2(N_0/Y^2)=128.024193\) from \(K_0,C_0,N_0\).

---

## 4. Parameter sweeps: top configurations and rounding cliffs

Sweep per field size around \(a\approx\sqrt n\), including radix-jump boundaries of \(e(a)=\lceil n/(2a)\rceil\), both neighbours of every \(d=\lceil a/j\rceil\) boundary plus \(d_{\rm rule}\pm1\), and \(A_{\rm rad}\in\{A_{\rm pub},A_{\rm pub}\pm2,\min\text{-even},\min\text{-even}\pm2,\min A_{\rm any},\lfloor A_{\rm pub}/2\rfloor\}\).

| M | #configs | pass all 4 | unique passing \((a,d,g)\) | failures |
|---:|---:|---:|---:|---|
| 256 | 2971 | 1937 | 496 | \(B\) not odd 173; \(B^a\le2^n\) 861; \(Y^d<B^a\) 0; \(gd>a+d\) 0 |
| 4096 | 7830 | 5080 | 1016 | \(B\) not odd 718; \(B^a\le2^n\) 2032 |
| 16384 | 20424 | 13585 | 2717 | \(B\) not odd 1405; \(B^a\le2^n\) 5434 |

With \(g=\lceil a/d\rceil\), the \(Y^d\ge B^a\) and \(gd\le a+d\) inequalities hold automatically; explicit counterexamples are shown in the output (`g=1,d=a-1`, odd A, half-power A). Full top-10 tables (all passing, with all flags and exact \(A_{\rm rad}\)) are in `codex9_cost_modeller_output.txt` §4; top distinct \((a,d,g)\) rows:

**M=256** (top-10 spread 1.54 bits; published joint=172.16):

| rank | \(a\) | \(d\) | \(g\) | \(A_{\rm rad}\) (kind) | logB | logY | long | local | joint_max | /Xn |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 20 | 20 | 1 | 90 (min even) | 12.9839 | 12.9839 | 129.84 | 158.07 | 158.07 | 3.4690 |
| 2 | 19 | 19 | 1 | 114 (min even, radix jump) | 13.6659 | 13.6659 | 136.66 | 158.16 | 158.16 | 3.4708 |
| 3 | 21 | 21 | 1 | 72 | 12.3401 | 12.3401 | 123.40 | 158.22 | 158.22 | 3.4722 |
| 4 | 18 | 18 | 1 | 148 (min even) | 14.4190 | 14.4190 | 144.19 | 158.67 | 158.67 | 3.4820 |
| 5 | 22 | 22 | 1 | 60 | 11.8142 | 11.8142 | 118.14 | 159.07 | 159.07 | 3.4909 |

Best holding \(a=17\): \(d=17,g=1,A=198\) gives joint_max=159.695; published \(d=19\) gives 172.160.

**M=4096** (top-10 spread 0.40 bits; published joint=1280.00):

| rank | \(a\) | \(d\) | \(g\) | \(A_{\rm rad}\) (kind) | logB | logY | long | local | joint_max | /Xn |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 64 | 64 | 1 | 4365311624 (min even) | 64.0469 | 64.0469 | 640.47 | 768.32 | 768.32 | 3.4641 |
| 2 | 65 | 65 | 1 | 3102468102 (min even, radix jump) | 63.0615 | 63.0615 | 630.62 | 768.40 | 768.40 | 3.4645 |
| 3 | 63 | 63 | 1 | 6209138782 (min even, radix jump) | 65.0635 | 65.0635 | 650.63 | 768.41 | 768.41 | 3.4645 |
| 4 | 66 | 66 | 1 | 2227889146 | 62.1061 | 62.1061 | 621.06 | 768.67 | 768.67 | 3.4657 |
| 5 | 62 | 62 | 1 | 8932715160 | 66.1129 | 66.1129 | 661.13 | 768.71 | 768.71 | 3.4659 |

**M=16384** (top-10 spread 0.34 bits; published joint=2560.00; explicit candidate 129,129,1 public A = 1671.02):

| rank | \(a\) | \(d\) | \(g\) | \(A_{\rm rad}\) (kind) | logB | logY | long | local | joint_max | /Xn |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 119 | 119 | 1 | 533090058848590489564 (min even; radix jump) | 137.7059 | 137.7059 | 1377.06 | 1659.25 | 1659.25 | 3.4641 |
| 2 | 118 | 118 | 1 | 798824610301258625438 (min even; radix jump) | 138.8729 | 138.8729 | 1388.73 | 1659.25 | 1659.25 | 3.4641 |
| 3 | 120 | 120 | 1 | 358160135440760618530 (min even) | 136.5583 | 136.5583 | 1365.58 | 1659.37 | 1659.37 | 3.4644 |
| 4 | 117 | 117 | 1 | 1205326950540622266846 | 140.0598 | 140.0598 | 1400.60 | 1659.37 | 1659.37 | 3.4644 |
| 5 | 121 | 121 | 1 | 242219352375928485806 | 135.4298 | 135.4298 | 1354.30 | 1659.59 | 1659.59 | 3.4648 |

Best holding \(a=129\): \(d=129,g=1,A=\) min-even gives 1665.203; public-A candidate gives 1671.017.

### Rounding-cliff decomposition

\(joint_{\max}-\sqrt{12}X_n = g_{\rm round}+A_{\rm round}+shape\), where \(g_{\rm round}\) is the penalty from replacing fractional \(g=a/d\) by integer \(\lceil a/d\rceil\), \(A_{\rm round}\) replaces \(B\) by min-even-\(A\) \(B\), and `shape` is the residual finite-\(d/a\) gap to the continuous bound:

| configuration | joint_max | \(\sqrt{12}X_n\) | g_round | A_round | shape | c_lead |
|---|---:|---:|---:|---:|---:|---:|
| M=256 published | 172.16 | 157.85 | 10.11 | 3.98 | 0.23 | 3.46630 |
| M=256 best | 158.07 | 157.85 | 0.00 | 0.00 | 0.22 | 3.46453 |
| M=4096 published | 1280.00 | 768.32 | 505.39 | 5.90 | 0.40 | 3.46588 |
| M=4096 best | 768.32 | 768.32 | 0.00 | 0.00 | 0.00 | 3.46410 |
| M=16384 published | 2560.00 | 1659.24 | 893.49 | 6.52 | 0.75 | 3.46567 |
| M=16384 candidate (129,129,1, public A) | 1671.02 | 1659.24 | 0.00 | 5.81 | 5.97 | 3.47656 |
| M=16384 best (119,119,1, min-even A) | 1659.25 | 1659.24 | 0.00 | 0.00 | 0.01 | 3.46413 |

**Interpretation:** the huge published→candidate drop (2560→1671.02, −888.98 displayed bits; local 2341.02→1671.02) is overwhelmingly the integer ceiling \(g=\lceil a/d\rceil: 2\to1\) (g_round 893.49 bits at published) plus a small power-of-two \(A_{\rm rad}\) rounding term (≈5–6 bits). At 4096 the drop 1280→774 (public A) /768.32 (min even) is the same \(g:2\to1\) cliff. No swept configuration lowers the asymptotic leading constant: for every fixed \(\alpha=d/\sqrt{n/\log_2 n}\), the envelope is \(\max\{10/\alpha,\,6/\alpha+\alpha/2\}\ge\sqrt{12}=3.4641016\), uniquely minimized at \(\alpha=\sqrt{12}\) where long constant \(10/\sqrt{12}=2.88675<\sqrt{12}\). All passing sweep rows have \(c_{\rm lead}\ge\sqrt{12}\). Forcing \(g=1\) for all \(n\) while keeping \(a=\Theta(\sqrt n)\) makes \(\alpha\sim\sqrt{\log_2 n}\to\infty\) and local constant \(\to\infty\); the finite \(g=1\) top rows exist only because \(\sqrt{\log_2 16387}\approx3.74\) is near \(\sqrt{12}\). Top-10 ordering is not robust: hidden slope-choice log2 \(d\log_2(2g+4)\) is 51.7/165.4/307.6 bits at M=256/4096/16384, orders of magnitude above the 0.34–1.54 bit top-10 spread; adding it changes the best row in output (e.g. M=16384 to \(a=101\)). The broad published→rounding-cliff drop is robust inside displayed terms, but total cost still contains unscaled \(D_*\).

---

## 5. Largest groups by estimated cost

From §6.2 levels and §6.3, for a group with max low-level count \(L_{\max}\), leading table period is \(B^{2L_{\max}}\); node allowance is \(Y^2=B^{2g}\), so the per-group local proxy is \(2g\log_2B+2L_{\max}\log_2B+(d/2)\log_2 n\) (exact \(N=1+E_*+3Kr_0J_0\) and branch counts are \(D_*\)-hidden).

| group (levels) | Lmax | proxy at M=16384 published (g=2,d=115) | proxy at candidate (g=1,d=129) | note |
|---|---:|---:|---:|---|
| ordinary theta \(l\): \(g\) | g | 1829.02 | 1415.02 | |
| first diff \(\nu=0\): \(g,2g\) | 2g | **2341.02** | **1671.02** | ties max; \(w\le4K, |L|\le5\sqrt K\) |
| middle \(j=0\): \(g,0,2g\) | 2g | **2341.02** | **1671.02** | ties max; worst-case all-middle \(j=0\) group permits both \(2g\) levels and up to \(d\) half-lines/separated intervals; test first |
| middle \(j=1\) (for g=2): \(g,1,3\) | 3 | 2085.02 | n/a (g=1) | lower than j=0 |
| last diff: \(g,g,g\) | g | 1829.02 | 1415.02 | |

At M=4096 published (g=2): first/middle j=0 =1140.03, middle j=1=1012.03, ordinary/last=884.03. At M=256 (g=1): first/middle j=0=172.16, ordinary/last=140.16. Thus all-middle \(j=0\) and first-difference groups are the largest derivable classes; exact tie-breaking needs the hidden \(E_*,K,r_0,C,J_0\), table denominators and branch choices, not derivable from \(n\) alone.

---

## 6. Social chart reconciliation: UNVERIFIED / UNREACHABLE

Chart sequence: \(32042\to20879\to14152\to10960\to7772\to5473\) at 16,384-bit curve (labels: Papers01-03, Papers04-06, Round12a, Paper07a, Paper07b; rho \(2^{8192}\)). No immutable papers, parameter sets, or calculator were available; every row is **UNVERIFIED**.

- Our M=16384 published displayed values are long=2560, local=2341.015, joint=2560.000; candidate displayed values long=1280, local=1671.017, joint=1671.017. None matches any chart row; chart magnitudes are 2×–12.5× larger in log2.
- Chart ratios: 1.534652, 1.475339, 1.291241, 1.410190, 1.420062. Our published/candidate joint_max ratio is 1.532001 (close to the first ratio 1.534652 only by numerical coincidence), long ratio 2.0, local ratio 1.400952. No row or full ratio chain is reproduced.
- Nearest sweep displayed `joint_sum` values (M=16384, passing configs, different \((a,d,g,A)\), no \(D_*\)) to chart rows are: 32774 (to 32042), 20880 (to 20879), 14147.05 (to 14152), 10980 (to 10960), 7750.61 (to 7772), 5462.33 (to 5473). These are coincidental crossings of an unrelated parameter sweep, not the claimed revisions; the chart rows remain **unreachable/unverified**.
- \(16384/3=5461.333\); the last chart value 5473 is 11.667 bits above the bare cube-root benchmark, and \(<8192\) by 2719 bits. This is not evidence for an \(O(n^{1/3})\) method or an ECDLP improvement. No such claim is made here.

---

## 7. Hidden charges that could invalidate or reorder apparent wins

- **Sphere counts / \(J^*\):** \(J^*=a(B-1)^2/4\) (log2≈261 at M=16384 published/candidate with public A; 259 with min-even A). A naive sphere-by-sphere or digit-vector enumeration is \(\sim J^*\), not present in displayed terms; D* absorbs paper-level query counts, not an implementation's enumeration. Local terms assume all frequency tuples are summed by §9 machinery and bounded by D*n^{d/2}.
- **Table sizes/periods:** \(\le2g+2\) low tables each length \(\le B^2n^{O(1)}\); storing/copying them is D* hidden. The leading period product \(B^{4g}=Y^4\) is inside displayed local; g=1 reduces tables 6→4, favorable, but table entries have D* bit cost and D* is not 1.
- **Branch/slope/half-line factors:** \(2^s\) and \((2g+4)^d\) are D* hidden, hundreds of log2 bits at M=16384 (345 published, 333.5 candidate g=1; for other sweep rows 261–313), already larger than top-10 displayed spreads. All-middle \(j=0\) can carry up to \(d\) intervals.
- **Precision/interpolation:** \(P_0,P_f,q^*,l_0=1024\Lambda_0,l_1=8(P+\lceil\log_2B_2\rceil+32)\), endpoint \(2^d\), group counts \([O(\log L)]^d\), polynomial precision bits; all hidden in D* and the \(n^{O(1)}\) factor, but larger \(d\) inflates exponents and exact-rational work.
- **CRT/auxiliary primes/denominators:** \(D_Z=(m-1)W\), \(\log_2(2U_Z)\le D_*\), ~D* primes, CRT registers D* bits; Lemma 6.1 denominators (H_h~B²) are astronomically large in practice though polynomial bit length.
- **Memory traffic:** single-tape \(Y^{10}\) is \(G\cdot S\) with \(S\le D_*Y^2\) bits/records; peak live bits D*Y². A RAM/cache model or different record-scan accounting changes the balance; D* factors in S/S0/records cannot be dropped.
- **Setup/fallback:** Schoof/order/primary reduction polynomial time hidden in D*; bounded sizes fall back to repeated addition up to \(r\sim q\); no practical crossover and no comparison to rho without D*.
- **Non-power-of-two \(A_{\rm rad}\):** only finite \(O(1)\) log-radix saving; requires independent audit of any power-of-two reliance outside Sections 4–10. Published A_rad remains the safe fallback.

---

## 8. Verdict and fallback

1. Exact (4.1) baseline rules and both CODEX9 baseline rows (M=256, M=16384) plus the M=16384 candidate 129,129,1 displayed terms 1280/1671 vs 2560/2341 are reproduced; M=4096 baseline is 65,62,2 with 1280/1140.03.
2. The displayed-term drop at M=4096/16384 from published \(g=2\) to \(g=1\) is a **rounding cliff** (g ceiling ~893 bits at 16384; ~505 bits at 4096; plus small A_rad power-of-two rounding), not a lower asymptotic leading constant. The continuous envelope remains \(\sqrt{12}\) at \(\alpha=\sqrt{12}\); g=1 with standard \(a=\Theta(\sqrt n)\) is asymptotically worse.
3. Sweeps pass exact inequalities for candidate and neighbors, but top-10 ordering is fragile under hidden factors (branch/precision/table/CRT/sphere/memory); no total-cost win is certified without a full D* ledger.
4. Keep published (4.1) parameters as fallback/default. If using candidate 129,129,1, use only as a documented finite-size displayed-term option with public \(A_{\rm rad}=2^{64}\) unless min-even A is independently audited. Do not promote any choice on asymptotic or practical ECDLP grounds; no \(O(n^{1/3})\) claim.
