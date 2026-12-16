# C12-23: Binary-field two-erasure certificate at the main-local d=2, s=64 row

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 23 ("Binary-field -- certify all two-erasure cases without enumerating pairs").

**Date:** 17 Dec 2026

**Deliverables (new only; no existing file modified):**

- `C12_TWO_ERASURE_CERT_OPTION.md` (this note)
- `c12_two_erasure_cert_toy.py`
- `c12_two_erasure_cert_output.txt`

**Reproduction (from `workspace`):**

```text
python c12_two_erasure_cert_toy.py > c12_two_erasure_cert_output.txt
```

Recorded run on Python 3.13.14 (Windows, pure standard library, no numpy): **internal runtime 40.675 s**, exit code 0. The script is entirely ASCII and uses no random numbers; every mathematical assertion/counter is deterministic, only elapsed-time lines vary between runs.

**Scope / claim discipline.** This is a **binary-field secondary-track certificate only**. It makes **no** ordinary prime-field `O(n^(1/3))`, sub-rho, practical-ECDLP, or generic-curve claim. The finite computation is for the **smallest main-local interpolation row** `d=2, s=64`; it is **not** a global `parameters.tex` parameter row (`n>=4` with `d=2n` gives `d>=8`), and it does not establish exponent uniqueness or a decoder theorem. The two-erasure statement certified here is a rank/coefficient-safety statement about the parity-check matrix of one explicit theorem-valid planted table.

**Sources read.**

- `CODEX_NEXT_IDEAS_12.md` Idea 23 (lines 283-291; execution note line 380).
- `C11_BINARY_PUNCTURE_OPTION.md`, `c11_binary_puncture_toy.py`, `c11_binary_puncture_output.txt` (dual parity check, rank identity, destructive punctures, smaller `s=8,16` regimes).
- `C11_COMPONENT_VERIFY_OPTION.md` (verification-cost housekeeping; no dependency of this computation on its toy moduli).
- `C10_BINARY_INTERP_OPTION.md`, `c10_binary_interp_toy.py` (trace interpolation setup, erasure threshold `e_max=s/8-2d-2`, toy decoder, structured matrix conventions).
- `BINARY_DLOG_PAPER_IDEAS.md` (claim-discipline and preprint provenance caveat).
- Official preprint v1.3 sources in  
  `temp/opencode/kzoacn-binary-v1.3\preprints\A-deterministic-polynomial-time-algorithm-for-discrete-logarithms-in-binary-fields-December-14-2026\build\`:  
  `interpolation.tex` (`thm:two` lines 15-26, `lem:interpolate` lines 40-144, first/second systems lines 167-271), `parameters.tex` (`eq:params` lines 13-27, curve-count condition lines 59-63).

The v1.3 provenance caveat is retained: the preprint is primarily AI-generated and awaits human review; the Lean core is existential polynomial-time only, and sharp cost/margin hand proofs are not independently human-audited here. The margin arithmetic and finite algebra below are exact.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| Exact two-erasure criterion | **PROVEN.** For `H` a parity-check matrix of the evaluation image `C_code=im M_Omega`, `E={i,j}` is kernel-safe (`rank M_{Omega\E}=rank M_Omega`, no new kernel) iff `rank(H_E)=2`, iff `H`-columns `h_i,h_j` are nonzero and not scalar multiples. Normalize a nonzero column by the inverse of its first nonzero coordinate; then two columns are projectively equal iff their normalized tuples are exactly equal. |
| Theorem margins at `d=2, s=64` | **All local margins PASS** (`d>=2`, `s=2^6=32d`, `q=4096`, `J=F_{2^24}`, `beta=t` degree 2 over `k`, `|Omega|=2024>2ds=256`, `l=6<=s/8=8`, `2l=12<s`, `sep(e)=256,192,128` for `e=0,1,2` all `>s=64`, `e_max=2`, `e_crit=3`, `e0=12`, centered digit intervals inside `[0,64)`, second-round margins, Hasse count `4050` vs `q+1=4097`). Global `parameters.tex` condition `n>=4` with `d=2n` **does not hold** here (`d=2` gives `n=1`); this is explicitly a local theorem-valid row. |
| Actual `d=2,s=64` configuration | `k=F_{2^12}` (`0x1053`), `J=F_{2^24}=k[t]/(t^2+t+delta)` with `delta=2048` (`Tr_{k/F2}(delta)=1`), `c=1`, `eta=0`, `beta=t`, planted `x=0x123456=1,193,046`, `lambda=1`. `|Omega|=2024`, `C=257` normalized columns (`258` homogeneous). `R(z)` is outside `k` for `2024/2024` samples, so the table is genuinely `J`-valued. |
| Baseline rank/kernel | `rank M_Omega = r = 256 / 257`, so baseline intrinsic coefficient kernel `kappa=C-r=1` already exists at `E=empty`. `h=n-r=1768`. Unique nonpivot column is `j0=215` (`D_87`); explicit baseline kernel vector has support size `88`, `degA=72`, `degD=87`, verified `M_Omega v=0`. |
| Streamed certificate | Systematic parity check `H=[Cmat|I_h]`: `256` dense pivot columns (length `h=1768`) streamed and normalized; `1768` free columns are standard basis vectors (not materialized/enumerated). `0` zero columns, `0` weight-one dense columns, `0` projective collisions, `0` digest-bucket hits, `0` adjacent equal sorted tuples. **All `C(2024,2)=2,047,276` two-erasure pairs are safe**, with no pair enumeration. |
| Negative / small-field controls | Exact direct rank tests on `F_2^4, F_2^6, F_2^8` (clean, exact-duplicate, scalar-multiple, zero column, combined bad `H`, and evaluation-code rank identity on `55` pair cases) match the normalized-column criterion on every case. Direct-rank controls over `J` itself (scalar multiple, duplicate, zero) also agree exactly (`7` unsafe pairs). |
| Stopping verdict | **No counterexample found.** The run stops at an explicit resource bound: `O(n C^2 + r^3 + n C)` `J`-operations, measured `221,084,438` `J`-scalar multiply-adds (`~884M` `k`-multiplications), implicit `H` storage `454,376` of `3,578,432` `J`-entries (`12.70%`), total runtime `40.675 s`. The certificate is parameter-specific and **separate from exponent uniqueness**; baseline `kappa=1` is unchanged and no decoder/exponent claim is made. |

---

## 1. Exact criterion and what it does not say

### 1.1 Rank identity and two-column criterion (PROVEN)

Let `M_Omega` be the `n x C` matrix of the normalized evaluation map (rows indexed by `z in Omega`, columns `A_0,...,A_ds, D_1,...,D_ds`, `C=2ds+1`), with `r=rank M_Omega`, `h=n-r`, and `H` an `h x n` matrix whose rows are a basis of `ker M_Omega^T`. For `E subset Omega`, `H_E` is the `h x |E|` submatrix of columns indexed by `E`.

From C11's rank identity (re-proved here for completeness):
\[
  r-\operatorname{rank}M_{\Omega\setminus E}=|E|-\operatorname{rank}(H_E).
\]
Hence `E` causes a new kernel/rank drop iff `rank(H_E)<|E|` iff the `H`-columns on `E` are linearly dependent. For `|E|=2`, `E={i,j}` is safe iff `rank(H_E)=2`, iff `h_i,h_j` are both nonzero and not scalar multiples. Over any field, scale a nonzero column by the inverse of its first nonzero coordinate: the resulting canonical vector is unique, so projective equality is exact normalized-tuple equality. This is the entire criterion; no pair enumeration is needed.

For the systematic basis used in the computation, take `r` independent rows `P` of `M_Omega` and `r` pivot columns `Q` so `B=M_P[:,Q]` is `r x r` invertible. For each free row `f in F`, set `c_f = M_f[:,Q] B^{-1} in J^r`. Then `c_f M_P = M_f` on all `C` columns (checked on sample rows), so
\[
  H = [\,C_{\rm mat}\mid I_h\,],\qquad (C_{\rm mat})_{f,*}=c_f,
\]
annihilates `M_Omega`. Columns of `H` indexed by `P` are the `r` dense columns of `C_mat` (length `h`); columns indexed by `F` are the standard basis vectors `e_f`. The `h` free columns are nonzero and pairwise projectively distinct for `h>=2` without any pairwise checks; a dense normalized column can collide with an `e_f` only if it has Hamming weight `1`. Thus only `r=256` dense columns need streaming, normalization, and comparison.

### 1.2 Rank safety vs coefficient/exponent uniqueness

The criterion certifies **no new kernel / no rank drop** at `|E|=2`. It does **not** say the baseline coefficient representation is unique: here `kappa=C-r=1`, so `ker M_Omega` is already one-dimensional at `E=empty`. It also does not say the two-round decoder recovers the planted exponent or that the table identifies the exponent modulo `N`; that is the separate coefficient-vs-exponent distinction documented in `C11_BINARY_PUNCTURE_OPTION.md` §1.3. No error-correction/value-error claim is made.

---

## 2. Theorem margins checked for `d=2, s=64`

The script enumerates `Omega` exactly and checks every local hypothesis/margin used by `thm:two`, `lem:interpolate`, and the C10-E13 erasure extension. All pass:

| Margin | Value / check | Result |
|---|---|---|
| `d >= 2` | `d=2` | PASS |
| `s` power of two | `s=64=2^6` | PASS |
| `s >= 32d` | `64 >= 64` (equality, smallest main row) | PASS |
| `q=s^2`, `N=q^d-1` | `q=4096`, `N=16,777,215=2^24-1` | PASS |
| `beta` degree `d=2` over `k` | `beta=t`; `beta^q=t+1`, `beta^{q^2}=t` | PASS |
| `beta_i` and roots | `beta_i=[t,t+1]`; `root_D=[(181,1),(180,1)]`, `root_A=[(2545,2545),(0,2545)]`; distinct each list, none in `k` | PASS |
| `c in k^x`, `eta in F_2` | `c=1`, `eta=0` | PASS |
| `|Omega| > 2ds` | exact `|Omega|=2024 > 256` | PASS |
| `|Omega| > ds` (second-round uniqueness) | `2024 > 128` | PASS |
| Hasse bound for twist `2|Omega|+2` | `4050` vs `q+1=4097`, slack `47 <= 2s=128` | PASS |
| `l=2d+2 <= s/8` | `6 <= 8` | PASS |
| `2l < s` | `12 < 64` | PASS |
| `q/8-2ds >= q/16 > s` | `256 >= 256 > 64` | PASS |
| Erasure threshold | `e_max=s/8-2d-2=2`, `e_crit=s/8-2d-1=3` | PASS |
| Support separation `sep(e)=q/8-(2ds+se)` | `sep(0..3)=256,192,128,64`; `>s=64` for `e<=2`, equality at `e=3` (proof boundary, not a counterexample) | PASS |
| `e_max < s/2` | `2 < 32` (so `h_max=2d`, `l` unchanged) | PASS |
| `h_max(e_max) <= 2d` | `floor((2ds+e+s/2)/s)=4 <= 4` | PASS |
| Centered digit intervals | `a' in [20,33]`, `b' in [32,45]` inside `[0,64)`; `s-(s/2+1)=31>e0=12`; `s/2+1=33>12` | PASS |
| Available rows after `e_max` | `2024-2=2022 > ds=128` | PASS |
| Ancillary local curve arithmetic | `m=4d(floor(q/4d)+1)=4104`; `q<m<=q+4d`; `4|m`; `(q+1-m)^2=49<q` | PASS |

**Global caveat (explicit).** `parameters.tex` sets `n>=4`, `d=2n` for main parameters; `d=2` would correspond to `n=1`, so this is **not** a global `parameters.tex` row (the global smallest main row is `d=8, s=256`, not run here). Idea 23/C11 called `d=2, s=64` the smallest **main-local** interpolation row: all theorem hypotheses local to `thm:two`/`lem:interpolate`/the erasure proof hold, while the global `n>=4` condition does not. No extrapolation from this local row to global parameters is made.

---

## 3. Actual `d=2, s=64` construction and streamed certificate

### 3.1 Field construction and planted table

- `k = F_{2^12}` with primitive polynomial `x^12+x^6+x^4+x+1` (`0x1053`); `q=4096`, order `4095`.
- `J = F_{2^24} = k[t]/(t^2+t+delta)` with `delta=2048`, the first trace-1 element of `k`. This is a genuine quadratic extension; `t` has degree 2 over `k`. `q`-Frobenius fixes `k` and sends `t -> t+1` (the conjugate root of `t^2+t+delta`), so `beta=t`, `beta^q=t+1`, `beta^{q^2}=t`; `beta^{-1}=(2545,2545)`.
- `J` arithmetic is performed in tower coordinates `(a0,a1)`, `a0,a1 in k`: no `2^24`-sized log/exp table is constructed (the full `k` exp/log tables are size `4096`). A `J` multiplication uses 4 `k` products with a precomputed `delta`-multiplication table; inversion uses the norm `a0^2+a0*a1+delta*a1^2 in k`.
- `Omega = {z in k^x : Tr_{k/F2}(z + 1/z)=1}` for `c=1, eta=0`; exact enumeration gives `|Omega|=2024`.
- Planted table `R(z)=lambda(1+beta z)^x` with `x=0x123456=1,193,046 < N`, `lambda=1`, base-`64` digits `(a_i,b_i)=[(17,22),(4,35)]`. `R(z)` is not in `k` for all `2024` sample points, so the table is not a degenerate subfield table.
- `M_Omega` has `n C = 2024*257 = 520,168` `J` entries. Column layout: `A_j` (`j=0..128`) entries `R(z) z^j`; `D_j` (`j=1..128`) entries `z^{64j}`. Built in `0.079 s`.

### 3.2 Baseline rank, kernel, and parity-check generation

- Row-echelon over all `n=2024` rows gives `r=256/257`, `kappa=C-r=1`, `h=n-r=1768`. The unique nonpivot column is `j0=215` (`D_87`); `Q` missing `[215]`, `|Q|=256`. Independent row set `P` has 256 original indices; free set `F` has `1768` rows.
- Baseline kernel vector: `v_215=1` (plus `v_Q=B^{-1} M_P[:,215]`); verified `M_Omega v=0` on all `2024` rows. Support size `88`, `degA=72`, `degD=87`. This baseline `kappa=1` is reported explicitly and is unchanged by the erasure certificate (rank safety is relative to baseline).
- `B=M_P[:,Q]` (`256 x 256`) inverted by exact Gauss-Jordan over `J`; exact full check `I*B=I_r` passed on all `65,536` entries (`3.019 s`). `Cmat=M_F[:,Q] B^{-1}` computed (`1768 x 256 = 452,608` stored `J` entries); `H=[Cmat|I_h]` is implicit, storing `454,376` of the full `3,578,432` `J` entries (`12.70%`). Sample recovery `c_f M_P = row_f` verified on 3 free rows across all 257 columns.

### 3.3 Streaming normalized columns and exact collision resolution

- Dense pivot columns: `256/256` streamed (length `h=1768`); each nonzero column normalized by inverting its first nonzero coordinate and scaling all entries. Result: `0` zero dense columns, `0` weight-one dense columns.
- Free/identity columns: `1768` standard basis vectors `e_f`, nonzero and pairwise projectively distinct for `h>=2`; a dense column could match an `e_f` only with weight `1` (none found). No pair enumeration is performed.
- Exact collision resolution: each canonical dense column is packed to a tuple of exact `k`-pair integers and streamed into a deterministic FNV-1a-64 digest bucket table; any equal digest triggers full tuple equality (hash collisions are false positives only, resolved exactly). Bucket hits `0`, exact tuple compares `0`, exact dense collisions `0`. Independently, exact lexicographic sorting of the `256` canonical tuples gives `0` adjacent equal pairs and `0` duplicate pairs inside digest buckets. (Sorting is exact tuple comparison, not a probabilistic fingerprint.)
- **Certificate result:** all `n=2024` parity-check columns are nonzero and pairwise projectively distinct; hence all `C(2024,2)=2,047,276` two-erasure pairs are safe. No counterexample occurred.

Pair enumeration was avoided: direct rank testing of all `2,047,276` pairs via `H_E` would require at least `O(h)` work per pair (`~3.6e9` `J`-ops at `h=1768`), whereas the streamed certificate costs only `r=256` normalizations of length `h` (`452,608` `J`-scalar multiplications) plus hashing/sorting of `256` tuples.

---

## 4. Small-field comparisons and negative controls

### 4.1 Small fields (`F_2^4`, `F_2^6`, `F_2^8`)

For each field the script constructs exact `H` matrices and exhaustively direct-rank-tests every pair:

- Clean `3 x 6` `H` (different support patterns): all `15` pair ranks `=2`, normalized certificate zero `0`/collision `0`.
- Exact duplicated column pair `(0,1)`: direct rank `1`, normalized collision detected.
- Nonzero scalar multiple with `alpha=exp[1]=2 != 1`: direct rank `1`, normalized collision detected.
- Zero column `col1`: direct rank `0/1` for `(0,1)`, zero column flagged `[1]`.
- Combined bad `3 x 7` `H` (`{0,1,2}` one projective class, column `3` zero, others clean): direct unsafe pairs `9/21`, criterion unsafe `9`, exact unsafe-pair set agreement `True`; zero list `[3]`, representative collisions `[(0,1),(0,2)]` (`3` pairs within the 3-member class plus `6` pairs involving the zero column).

Evaluation-code rank identity was checked exhaustively on small `M`:

| Field / `M` | `rank` | `h` | pairs checked | rank identity | destructive/rank-drop pairs | H-criterion pairs | zero / rep-collisions |
|---|---:|---:|---:|---|---:|---:|---|
| `F_2^4`, `4x3` Vandermonde | 3 | 1 | `C(4,2)=6` | True | 6 | 6 | 0 / 3 (all 4 columns in one class; all 6 pairs dependent) |
| `F_2^6`, `7x3` | 3 | 4 | `C(7,2)=21` | True | 0 | 0 | 0 / 0 |
| `F_2^8`, `8x4` | 4 | 4 | `C(8,2)=28` | True | 0 | 0 | 0 / 0 |

Total small-field rank-identity checks: `55`, all exact. (`rep-collisions` counts collisions with the first representative of a class; full pair sets are compared separately.) Total direct pair-rank calls in Section 1: `117`.

### 4.2 Negative controls over `J` itself

A `3 x 5` matrix over `J` with columns `c0=c`, `c1=alpha c` (`alpha=t`), `c2=0`, `c3=c` (exact duplicate), `c4` independent: direct rank tests give `7` unsafe pairs `[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(2,4)]`; the normalized criterion gives the identical set; zero list `[2]`, representative collisions `[(0,1),(0,3)]`. Scalar-multiple pair `(0,1)` rank `1`; duplicate pair `(0,3)` rank `1`. Exact agreement `True`.

---

## 5. Cost accounting and explicit resource bound

### 5.1 Measured charge (final run)

| Task | Charge / measurement |
|---|---|
| Field `k=F_{2^12}` | Primitive `0x1053`; exp table `5*4095=20,475` cells (cyclic `4095` + zero sentinel), log `4096`, trace `4096`, `delta=2048`, delta-mul `4096`; setup `~0.004 s`. |
| Field `J=F_{2^24}` | Tower pairs `(a0,a1)` over `k`; no `2^24` table; each `J` mul `4` `k`-products + delta lookup; inverse via norm in `k`; `Omega` enumeration `4095` nonzero `z` tests. |
| Evaluation matrix `M_Omega` | `n*C=520,168` `J`-entries; `2024` row builds `0.079 s`; stored as two `k`-arrays per row. |
| Rank row-echelon | `480,580` vector row updates; `63,532,184` `J`-scalar multiply-adds (`254,128,736` `k`-mults); `13.110 s`; yields `r=256`, `kappa=1`, `h=1768`. |
| `B` inverse (`256x256`) | `64,550` vector updates; `24,963,198` `J`-scalar multiply-adds (`99,852,792` `k`-mults; bound `~1.5r^3=25,165,824`); `4.795 s`. |
| Exact `I*B=I_r` check | All `65,536` entries; `16,721,408` `J`-scalar updates (`66,885,632` `k`-mults); `3.019 s`. |
| Parity check `Cmat=M_F[:,Q]B^{-1}` | `1768x256=452,608` stored `J`-entries; `452,608` vector updates; `115,867,648` `J`-scalar multiply-adds (`463,470,592` `k`-mults = full bound `h r^2`); `19.301 s`. |
| Implicit `H=[Cmat\mid I_h]` | `454,376` stored `J`-entries vs full `h n=3,578,432` (`12.70%`); no `h x n` materialization. Sample row recovery `193,007` scalar ops. |
| Column normalization / streaming | `256` dense columns of length `1768`; `452,608` `J`-scalar multiplications = `1,810,432` `k`-products; `0.185 s` including hashing/sorting; zero/weight-one/collisions all `0`. |
| Exact sorting / collision resolution | FNV-1a-64 buckets: `0` hits, `0` exact compares needed, `0` collisions; exact sort of `256` canonical tuples `0.000 s`, `0` adjacent equal, `0` bucket duplicates; verification checks `65,545`. |
| Total | `40.675 s` internal runtime; measured `J`-scalar multiply-add total `63,532,184 + 24,963,198 + 16,721,408 + 115,867,648 = 221,084,438` (`~884.3M` `k`-mults). Memory: `M_Omega` `520,168` `J`-pairs, inverse `65,536` `J`-pairs, `Cmat` `452,608` `J`-pairs. |

### 5.2 Explicit resource bound and stopping rule

- The certificate runs in `O(n C^2 + r^3 + n C)` `J`-operations and `O(n C + r^2 + h r)` `J`-entries, with `k`-tables of size `O(q)` (`q=4096`) and no `2^24` table. At this configuration the explicit bound is the measured ledger above: `221,084,438` `J`-scalar multiply-adds, `~454k` stored `H` entries, `40.675 s`, `exit 0`.
- **Stopping verdict:** no counterexample or boundary failure was found at `d=2,s=64`; the loop stops because the explicit resource bound is reached after the complete streamed certificate. The `e_crit=3` boundary is a proof boundary (strict separation `>s` fails) and is **not** tested as a counterexample; only `|E|=2` safety is certified. Had any zero column, weight-one dense column, or exact normalized-tuple collision appeared, the script would have reported the explicit pair/index and stopped at that counterexample instead.
- This result is parameter-specific and **separate from exponent uniqueness**. It does not repeat C11-25's smaller-regime exhaustive puncture counts (`s=8,16`, where theorem margins fail and explicit weight-3/47/48 destructive sets occurred); it supplies the exact two-erasure rank certificate at the theorem-valid local row that C11 left as an analytic table row.

**Final labels:** criterion/rank identity **PROVEN**; exact `d=2,s=64` finite certificate **EXACT** (computed, all assertions passed); small-field/control comparisons **TOY** (exact finite diagnostics); no counterexample; stop at the explicit resource bound above. No ordinary prime-field `O(n^(1/3))`, practical-ECDLP, or generic-curve claim is made.
