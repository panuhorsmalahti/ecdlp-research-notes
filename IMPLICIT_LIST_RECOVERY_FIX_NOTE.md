# Fix note: implicit list recovery restricted-kernel analysis and documentation corrections

**Files modified (allowed scope only):**
- `implicit_list_recovery_toy.py`
- `implicit_list_recovery_output.txt`
- created `IMPLICIT_LIST_RECOVERY_FIX_NOTE.md` (this file)

`IMPLICIT_LIST_RECOVERY_OPTION.md` and `RESEARCH_LOG.md` Sec. 197/208 were **not**
modified because the task restricted edits to the files above. Their remaining
audit-identified wording corrections are enumerated at the end of this note for
follow-up.

**Verdict unchanged:** negative/stopped for the bounded toy study. The justification
is the discovery threshold \(D_{\mathrm{eff}}\sim n\) versus the dense budget
\(D\le n^{1/9}\), **not** a false claim that restricted kernels have no robust
held-out relation. No \(O(n^{1/3})\)-time algorithm, ECDLP break, or lower bound for
arbitrary public features is claimed or supported.

## 1. Before/after finding: canonical basis vs restricted-kernel hit subspace

**Before.** `restricted_fit` evaluated only the canonical RREF nullspace basis vectors
of the training kernel and reported `validrel` / `maxrel` on those individual basis
vectors. At sample-capped large-\(M\) fits these canonical vectors had `validrel=0`,
and the stopping narrative described the restricted fits as overfit with no robust
held-out generalization (apart from the tiny `E11_13` basis-alignment artifact).

**After.** PART C2 of the script/output adds an exact subspace analysis. Let
\(C_1,\dots,C_{K_{\mathrm{rest}}}\) be the canonical restricted-kernel basis (rows
of the RREF nullspace basis, free columns ascending). For each held-out target
\(k\), contains-\(k\) is a linear equation in the combination coordinates
\(\alpha\) of \(c=\sum_i \alpha_i C_i\):
\[
H_{t,b}=F_{C_b}(k_t,Q_{k_t}),\qquad
c\text{ hits every held target}\iff H\alpha^{T}=0.
\]
Hence combinations achieving **100% held-out contains-\(k\)** form the exact
subspace \(\ker H\), with dimension
\[
\mathrm{hitdim}=K_{\mathrm{rest}}-\operatorname{rank}H
=D_{\mathrm{tr}}-\operatorname{rank}(A_{\mathrm{all}}\text{ on training pivots}),
\]
where \(D_{\mathrm{tr}}=(d+1)M_{\mathrm{tr}}\). The script solves for this subspace,
evaluates all its basis combinations on held-out targets, and prints an explicit
single combination `alpha0` with verified hit rate.

**Result.** In the rerun, among 77 rows with \(K_{\mathrm{rest}}>0\):
- 67 rows have `hitdim > 0`, all with \(D_{\mathrm{tr}}\ge n-1\) (four tiny rows
  have equality \(D_{\mathrm{tr}}=n-1\) and rank deficiency
  \(\operatorname{rank} A_{\mathrm{all}}=n-2\): `E11_13 d=2 M=4`,
  `E17_11 d=4 M=2`, `E23_31 d=2 M=17`, `E23_31 d=4 M=6`);
- all 10 rows with \(D_{\mathrm{tr}}<n-1\) have `hitdim=0`;
- every reported T101/T211 positive-hitdim row has \(D_{\mathrm{tr}}>n-1\), and on the
  large-M rows where \(M_{\mathrm{tr}}\) equals the full-orbit feature rank,
  `hitdim` equals the full-label \(K_{\mathrm{info}}\). The combinations are then
  exactly the full-orbit relations of the training-pivot feature subspace, appearing
  only at sample-capacity saturation \(D_{\mathrm{tr}}\sim n\), far above the public
  dense budget \(D\le n^{1/9}\); they are **not public affordable discovery**.
- For \(D_{\mathrm{tr}}<n-1\) the restricted kernel has `hitdim=0` and is genuinely
  interpolative.

### 1.1 Audit counterexamples reproduced exactly

Canonical basis `validrel=0` on every row below, while explicit combinations hit all
held-out targets at 100%. “hit-all basis” aggregates all `hitdim` combinations from
the printed `alpha0`/null(H) basis; “single combo” is `alpha0` alone.

| case | \(n\) | \(D_{\mathrm{tr}}\) | \(K_{\mathrm{rest}}\) | hitdim | canonical validrel | single combo nondeg/hit | hit-all basis nondeg/hit | rate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 d=2 M=46 | 107 | 111 | 58 | 5 | 0 | 53/53 | 265/265 | 1.0000 |
| T101 d=4 M=46 | 107 | 185 | 132 | 79 | 0 | 53/53 | 4187/4187 | 1.0000 |
| T101 d=8 M=46 | 107 | 333 | 280 | 227 | 0 | 53/53 | 12031/12031 | 1.0000 |
| T101 d=8 M=24 | 107 | 135 | 82 | 29 | 0 | 53/53 | 1537/1537 | 1.0000 |
| T211 d=8 M=35 | 227 | 234 | 121 | 8 | 0 | 113/113 | 904/904 | 1.0000 |
| T211 d=8 M=46 | 227 | 333 | 220 | 107 | 0 | 113/113 | 12091/12091 | 1.0000 |

Single-combination polynomial statistics from the rerun:
- T101 d=2 M=46: nondeg 53/53, hit 53/53, deg `{1:2,2:51}`, roots mean 1.943.
- T101 d=4 M=46: nondeg 53/53, hit 53/53, deg `{1:2,2:51}`, roots mean 1.943.
- T101 d=8 M=46: nondeg 53/53, hit 53/53, deg `{1:2,2:51}`, roots mean 1.943.
- T101 d=8 M=24: nondeg 53/53, hit 53/53, deg `{7:53}`, roots mean 1.887 max 4.
- T211 d=8 M=35: nondeg 113/113, hit 113/113, deg `{8:113}`, roots mean 2.000 max 5.
- T211 d=8 M=46: nondeg 113/113, hit 113/113, deg `{6:113}`, roots mean 1.956 max 4.

Additional T101/T211 rows found by the same solve (all canonical `validrel=0`,
single-combo 100% held-out hits): T101 d=2 M=45 (`D_tr=108`, `K=55`, hitdim=2),
T101 d=3 M=36 (`D_tr=108`, `K=55`, hitdim=2), T101 d=3 M=46 (`D_tr=148`, `K=95`,
hitdim=42), T101 d=4 M=31 (`D_tr=110`, `K=57`, hitdim=4), T101 d=8 M=20
(`D_tr=108`, `K=55`, hitdim=2). Tiny fixtures also have capacity-saturated
`hitdim>0` rows once \(D_{\mathrm{tr}}\ge n-1\) (see PART C2 table).

### 1.2 Exact combinations

The canonical basis \(C_i\) is the standard RREF nullspace basis of the restricted
training matrix (free columns ascending). Coefficients are listed sparsely as
`idx:coef`; omitted coordinates are 0. The combination is \(c=\sum_i \alpha_{0,i} C_i\).

- **T101 d=2 M=46** (same `alpha0` also works for T101 d=3 M=46, d=4 M=46, d=8 M=46):
  `{0:81,1:2,2:97,3:25,4:7,5:9,6:73,7:47,8:77,9:96,10:4,11:52,12:40,13:79,14:59,15:36,16:37,17:98,18:77,19:62,20:25,21:92,22:37,23:87,24:58,25:33,26:103,27:105,28:11,29:27,30:80,31:82,32:67,33:18,34:73,35:58,36:63,37:39,38:52,39:53,40:25,41:27,42:2,43:82,44:31,45:40,46:6,47:96,48:93,49:51,50:57,51:59,52:43,53:1}`
- **T101 d=4 M=46** and **T101 d=8 M=46**: same `alpha0` vector as above
  (entries 54.. remain zero).
- **T101 d=8 M=24**:
  `{0:61,1:53,2:68,3:104,4:18,5:42,6:85,7:51,8:29,9:50,10:43,11:34,12:10,13:100,14:5,15:88,16:16,17:72,18:102,19:75,20:17,21:89,22:54,23:82,24:17,25:8,26:92,27:51,28:83,29:50,30:73,31:94,32:66,33:36,34:1,35:25,36:56,37:92,38:78,39:96,40:42,41:7,42:95,43:45,44:67,45:55,46:63,47:87,48:35,49:15,50:95,51:28,52:7,53:1}`
- **T211 d=8 M=35**:
  `{0:132,1:115,2:175,3:15,4:53,5:209,6:209,7:106,8:23,9:104,10:88,11:131,12:119,13:93,14:131,15:220,17:96,18:125,19:174,20:87,21:188,22:36,23:202,24:205,25:159,26:63,27:217,28:46,29:87,30:168,31:82,32:134,33:152,34:9,35:57,36:218,37:133,38:198,39:30,40:158,41:191,42:223,43:30,44:18,45:184,46:164,47:31,48:87,49:179,50:33,51:123,52:195,53:65,54:93,55:178,56:212,57:55,58:205,59:145,60:85,61:165,62:151,63:219,64:128,65:206,66:141,67:101,68:8,69:120,70:108,71:27,72:196,73:94,74:220,75:119,76:89,77:71,78:36,79:165,80:162,81:204,82:91,83:147,84:157,85:169,86:128,87:58,88:37,89:70,90:10,91:223,92:203,93:70,94:192,95:101,96:164,97:152,98:123,99:82,100:94,101:28,102:158,103:64,104:60,105:50,106:88,107:89,108:16,109:114,110:93,111:79,112:48,113:1}`
- **T211 d=8 M=46**:
  `{0:132,1:64,2:57,3:91,4:89,5:52,6:123,7:222,8:192,9:121,10:127,11:57,12:164,13:104,14:11,15:74,16:117,17:13,18:99,19:134,20:116,21:216,22:53,23:81,24:93,25:210,26:52,27:217,28:215,29:221,30:82,31:15,32:179,33:143,34:17,35:177,36:59,38:8,39:212,40:51,41:131,42:187,43:75,44:2,45:214,46:56,47:224,48:190,49:165,50:187,51:158,52:205,53:102,54:18,55:53,56:23,57:94,58:172,59:15,60:115,61:184,62:63,63:196,64:107,65:26,66:136,67:13,68:115,69:211,70:202,71:80,72:220,73:46,74:16,75:40,76:36,77:198,78:117,79:154,80:48,81:183,82:35,83:224,84:32,85:34,86:181,87:205,88:124,89:129,90:72,91:189,92:92,93:136,94:204,95:192,96:160,97:29,98:208,99:142,100:147,101:86,102:80,103:1,104:152,105:75,106:150,107:154,108:38,109:36,110:168,111:6,112:52,113:1}`

All 11 T101/T211 rows with hitdim>0 have exact `alpha0` vectors printed in PART C2
output; their single-combination evaluations verify `hit/nondeg=1.0000` (53/53 or
113/113). The sparse vectors above give an explicit 100%-hit combination for each
of the six audit counterexample rows.

## 2. Other audit corrections applied to script and regenerated output

1. **`T211 d=4 M=46` effective dimension.** Output PART B already computed
   `max D_eff=185` (`M_eff=37`, \(D_{\mathrm{eff}}=5\cdot 37=185<226\)); the
   interpretation line now explicitly states `M_eff=37, D_eff=185<226, not 175`,
   and PART C2 lists restricted `M_tr=37, D_tr=185`. (The `175` typo in the
   unmodified Markdown/log still needs separate follow-up.)
2. **Equality \(D_{\mathrm{eff}}=n-1\) count.** PART B interpretation is now computed
   from the sweep data and states `rankA=n-1 in 13 of 17` rows and
   `D_eff=n-1 equality in 4 rows: E11_13 d=2, E17_11 d=4, E23_31 d=2, E23_31 d=4`
   (was “two cases”).
3. **`E11_13` capacity artifact wording.** Output now states the canonical basis
   `validrel=1` for every tested \(d=2,3,4,8\) at every prefix \(M=6,14,24,46\)
   (with \(D_{\mathrm{tr}}=18,24,30,54\) depending on \(d\)); PART D at each first
   full-label \(M\) has `validrel=0`; P1/P2/P3 have `validrel=0`; only original and
   P4 retain the aligned canonical direction. The old single-\(D=18\) wording was
   removed.
4. **Planted control explanation and `Psi_alt` duplicate.** PART F now explains
   extra synthetic kernel dimensions by \(D>S\) sample interpolation
   (`E23_31 d=8`: \(D=18<n=31\) but \(S=15<D\Rightarrow K=3\);
   `E11_13 d=3`: \(D=8<n=13\) but \(S=6<D\Rightarrow K=2\)), not by \(D\) approaching
   \(n\). `Psi_alt` is explicitly labelled numerically identical to `Psi`
   (`Psi_alt==Psi: True`); the second fit is labelled a duplicate same-Psi replay,
   **not** an independent \(G'=2G\) test. Planted relation membership and 100%
   held-out hit numbers are unchanged.
5. **F2 effective content.** Feature-dictionary output now states that on \(p<n\)
   fixtures (`E11_13`, `E23_31`, `T101`, `T211`) all coordinate lifts \(u<n\), so
   \(q_u=0\), \(q_u c_u=0\), and \(s_u=(pu)\bmod n=p(u\bmod n)\bmod n\) is an
   F1-linear combination of \(\bar x,\bar y\); only \(c_x,c_y\) add rank (2
   effective features, not 8; the other 6 contribute to `feat_null`). On
   T101/T211 the full 46-feature rank is 37 (6 F2 nulls + 3 F3 nulls = 9); on
   E17_11 (\(p=17>n=11\)) F2 adds 4 effective features (\(M_{\mathrm{eff}}=10\) at
   \(M=14\)).
6. **Restricted degrees, rate ranges, and \(D_{\mathrm{tr}}>S\).**
   - Output states restricted degrees at large \(d\) spread over the allowed range;
     only first full-label relations concentrate near \(d\) (no “mostly full \(d\)
     or \(d-1\)” claim).
   - Output computes exact nondeg held-out contain-\(k\) ranges instead of stale
     selected numbers:
     PART C: `E11_13 0.1181-0.2083; E17_11 0.1507-0.2083; E23_31 0.0000-0.0444;
     T101 0.0000-0.0120; T211 0.0016-0.0051`.
     PART C+D: `E11_13 0.0000-0.2083; E17_11 0.0000-0.2083; E23_31 0.0000-0.0508;
     T101 0.0000-0.0120; T211 0.0016-0.0051`.
     It notes E11/E17 elevated PART C rates are tiny-\(n\)/capacity effects.
   - Nonzero restricted kernel condition is stated as the effective condition
     \(D_{\mathrm{tr}}=(d+1)M_{\mathrm{tr}}>S\) (necessary, not sufficient), with
     the example six PART C rows having nominal \(D>S\) but \(K=0\), e.g.
     `T211 d=2 M=46` nominal \(D=138>S=113\) but \(M_{\mathrm{tr}}=37\),
     \(D_{\mathrm{tr}}=111\le S\), rank 111, \(K=0\).
7. **Stopping-rule wording.** The verdict now rests explicitly on the discovery
   threshold \(D_{\mathrm{eff}}\sim n\) versus the dense budget \(D\le n^{1/9}\)
   (derived from \(O(D^3)\) fitting vs \(n^{1/3+o(1)}\) work), states that
   high-heldout-hit combinations exist only at capacity/overfit regions
   \(D_{\mathrm{tr}}\ge n-1\) and are not affordable public discovery, and removes
   the claim that nonzero restricted kernels have no robust relation.

## 3. Rerun, determinism, diff, and core-number verification

- Regenerated via `python implicit_list_recovery_toy.py` (captured to
  `implicit_list_recovery_output.txt` with UTF-8/CRLF).
- Saved output runtime line: `TOTAL_RUNTIME_SECONDS: 6.275` (wall ~6.7 s; second
  identical run printed `6.258 s`; pre-edit local baseline rerun printed `4.815 s`,
  wall ~5.2 s; old saved file had `7.833 s`).
- Determinism: two full reruns produced identical output excluding the runtime line
  (`deterministic_except_runtime=True`).
- Output size/diff: 611 → 785 lines (+174). Excluding the runtime line, line diff
  shows 217 inserted / 43 removed-or-replaced lines in 28 change spans (new feature
  note, PART B interpretation, PART C note, new PART C2 block, PART F note/labels,
  PART G exact ranges/stopping text).
- New output SHA-256:
  `0775825707fcf01b8d7fa6851fc8d366c2afcc6edf4ded29200dcf23adfa4c7f`.
- RREF calls: 786 → 864 (added null(H) solves; max matrix size unchanged at
  `(227, 414)`).
- Core-number checks against the pre-edit output:
  - PART A full-label diagnostic block: identical.
  - PART B threshold table rows: identical (13 rank \(n-1\), four equality rows).
  - PART C 85 numeric lines: identical (added only the header `NOTE`; all
    original restricted-fit numbers and canonical-basis stats unchanged).
  - PART D 20 numeric rows: identical.
  - PART E controls block: identical.
  - PART F 60 planted-control numeric rows: identical after relabeling the
    duplicate-`Psi` line; all `K`, `planted_in_kernel`, `planted_in_fitspan`,
    degree/root/hit numbers unchanged.
- PART C2 adds 77 rows of restricted-hit-subspace analysis, summary counts
  (5 fixtures, all restricted fits with \(K>0\)), and 11 exact `alpha0` T101/T211
  combinations with single-combination stats.

## 4. Scope and remaining unmodified-document corrections

This remains a finite negative report for five toy curves, the stated 46-feature
dictionary, degrees \(d\in\{2,3,4,8\}\), and the study's dense-work budget
(\(D\le n^{1/9}\) from \(O(D^3)\) elimination; at these toys \(n^{1/9}\le1.83\), so
it is a boundary check only). It is **not** an \(O(n^{1/3})\)-time algorithm, an
ECDLP break, or a lower bound for arbitrary public features.

Remaining corrections in the files outside the allowed edit scope (for a follow-up
editor):
- `IMPLICIT_LIST_RECOVERY_OPTION.md`: abstract wording; Sec. 3.2 heading and
  “no robust relation” phrasing; line 177/203 `175` → `185`; two-vs-four equality
  rows; E11 all-\(d\) artifact wording and P1/P2 exception; planted \(D>S\) and
  `Psi_alt` duplicate wording; F2 effective-features note; restricted degree/rate
  wording and \(D_{\mathrm{tr}}>S\) example; verdict caveat that high-hit
  combinations exist only at capacity; P5 “usually retains” and P4 spot-check scope;
  training-pivot quotient scope condition.
- `RESEARCH_LOG.md` Sec. 197: `175` → `185`, “no robust relation except
  E11_13” wording, and restricted rate/degree/D>S wording.
