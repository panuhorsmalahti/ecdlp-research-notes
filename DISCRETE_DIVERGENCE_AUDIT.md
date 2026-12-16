# Discrete divergence certificates — independent audit

**Reviewed deliverables:** `DISCRETE_DIVERGENCE_OPTION.md`, `discrete_divergence_toy.py`, `discrete_divergence_output.txt`, and `RESEARCH_LOG.md` §143 (lines 4439–4462).  
**Audit status:** **PASS with minor wording/edge-case corrections; negative compact-certificate verdict stands.** No error found in the recovery identity, rank/gauge dimension counts, exceptional-case handling, path certificate, or reported numerical results. No existing file was modified; this audit is the only new workspace file.

## 1. Independently verified

### 1.1 Reproduction and fixtures

- Copied the script to a temp directory and re-ran it under Python 3.13.14 on Windows: exit code 0, **236 output lines**, **51.18 s** total vs the recorded **39.09 s** (recorded earlier run: 31.08 s). Only the per-family timing strings and the final total-runtime line differ; every numeric result, rank/nullity/gauge count, fixture line, control result, and verdict text is identical. The ~39 s runtime is therefore not byte-reproducible (load-dependent) but is confirmed to be the same order; all deterministic outputs are reproduced exactly.
- Independently recounted `#E(F_p)` for all eight fixtures with separate code: every `p` and `n` is prime, `#E = n` for all rows, `G` is on the curve, and `[n]G = O` (independent scalar multiplication). The fixture table, `k1=floor(0.381n)`, `k2=floor(0.271n)`, and `M=ceil(n^(1/3))` values (`5,7,11,13,15,16`) match.
- Independently recomputed the T101 public coordinate-slab counts `(j,t,N_aff,#L=t,known_mass)`: all six tuples match output exactly.

### 1.2 Exact algebra

- **Identity and sign convention.** With `(D_A f)(P)=f(P-A)-f(P)`, `A=G` or `Q` nonzero, and `ℓ([m]G)=m`:
  `sum_P ℓ(P)(D_A u)(P) = sum_R (ℓ(R+A)-ℓ(R))u(R) = ℓ(A) sum_R u(R)`.
  Applied to `D_G u = D_Q v` this gives `U = k V` in `F_n`; `V≠0` gives `k=U V^{-1}`. The proof and signs are correct.
- **Script convention matches.** `D_G` columns are `e` at `j+1` minus `e` at `j` (i.e. `f(i-1)-f(i)`); the second block is `f(i)-f(i-k) = -(D_Q f)(i)`. Thus `A=[D_G|-D_Q]` has kernel exactly `{(α,β): D_G u = D_Q v}` with `u=Σα_i f_i`, `v=Σβ_j f_j`; the appended `m_v` row correctly tests the `V` functional.
- **Ranks, gauge, quotient.** For prime `n` and `A≠O`, `P↦P-A` is one `n`-cycle, so `ker D_A=⟨1⟩`, `rank D_A=n-1`, `im D_A=Z={sum 0}`. Since `im D_Q⊂Z=im D_G` for every `Q` (including `Q=O`), `rank[D_G|-D_Q]=n-1` and nullity `2n-(n-1)=n+1`. The map `h↦(D_Q h,D_G h)` has kernel constants and image dimension `n-1` for both `Q≠O` and `Q=O`; hence quotient dimension 2, `dim ker(V)=n`, `ker(V)/K0` dimension 1. Correct.
- **Independent rank spot-check.** Separate Gaussian elimination on the `n×n` matrices for `E11_13` (`n=13`, `k=4,0`) and `E17_11` (`n=11`, `k=4,0`) reproduced `rank D_G=n-1`, `rank D_Q=n-1` (`Q≠O`) or `0` (`Q=O`), `rank A=n-1`, and nullity `n+1`. Script results for `T101` (`n=107`) also match the table.
- **Exceptional `Q=O`.** `D_Q=0`, `rank D_Q=0`, but `rank A=n-1`, nullity `n+1`, gauge `n-1`, quotient 2, `ker(V)=n`, `ker(V)/gauge=1`, `U=0`, and `k=U/V=0` when `V≠0`. Correct.
- **Kernel parametrization/path.** `D_G u_k = D_Q δ_O = δ_Q-δ_O` for `u_k=1_{ {0,...,k-1} }` (empty at `k=0`), with `U=k`, `V=1`. The parametrization `(D_Q h+a·1+c u_k, D_G h+c δ_O)` and the converse proof using `c=sum v` are correct; parameter count `(n-1)+1+1=n+1`. The relation of `(1,0)` and `(0,1)` modulo `K0` via `h([m]G)=-k^{-1}m` gives `(D_Q h,D_G h)=(1,k^{-1}·1)`, matching the sign convention.
- **Translation-invariant dictionary.** `T_G` has minimal polynomial `(t-1)^n`; invariant subspaces are `(T_G-I)^r` of dimension `m=n-r`. For `1≤m≤n-1`, `F⊂Z`, all masses vanish, `nullity=m+1`, `gauge dim=m`, extra nullity 1 `((1,0))`. The tested cases `F=Z` (`m=n-1`) give `rankA=n-2`, nullity `n`, gauge `n-1`, extra 1, `inc_v=0` as reported. **Edge-case correction:** the `m+1`/extra-1 formula requires `m≥1`; for `m=0` (`F={0}`) nullity and gauge are both 0 (no extra direction). Also translation-invariant subspaces require the single-Jordan-block/prime-order setting stated.

### 1.3 Families, finite-size exception, controls

- **BASELINE_MASK:** all 12 fixture×target rows have `rank=cols` and nullity 0; reproduced **12/12 full column rank**.
- **Coupled families (primary target):** counts and profiles match both document and rerun:
  - `INV1` `M=10`, rank 20/nullity 0 on all four fixtures.
  - `INV2` `M=24` (25 constructions, 1 duplicate skipped), rank 48/nullity 0 on all four.
  - `INV_T` `M=29`, rank 48/nullity 10/gauge 10/extra 0/`inc_v=0` on all four.
  - `COUPLED_CMP` `M=20`, rank 40/nullity 0 on all four.
  - `COORD_PART` `M=21`, rank 35/nullity 7/gauge 7/extra 0/`inc_v=0` on all four; all known masses checked with `mass_bad=0`.
  - `ALL` `M=76` (`dup=18`), `inc_v=0`, `rank=126`, nullity 26, gauge 21, extra 5 on `T211`, `T1009`, `T2003`; on `T101` `rank=106=n-1`, nullity 46, gauge 39, extra 7, `inc_v=1`.
- **Secondary targets:** `T101 k2=28`, `T211 k2=61`, `T1009 k2=274`; `INV2` 48/0, `INV_T` 47/11 (T101) or 48/10 (T211,T1009) with gauge=nullity, `COUPLED_CMP` 40/0, `COORD_PART` 35/7 gauge 7, all `inc_v=0`. Matches.
- **T101 ALL certificate:** exact `U=4`, `V=75`, `4 ≡ 40·75 (mod 107)` (since `3000 mod 107 = 4`), `k_rec=40`, `|supp u|=106`, `|supp v|=105`, `nnz_coeffs=106`, `cert_ok=True`. The nullity lower bound `2·76-(107-1)=46` is correct. Independent inspection confirms `INV1` contains `delta_fix[0]=δ_O`.
- **Random-mask threshold:** `T101` `M=53` 0/3 informative (rank 106, nullity 0); `M=54` 3/3 (rank 106, nullity 2, all `k_rec=40`). `T211` `M=113` 0/3 (rank 226, nullity 0); `M=114` 3/3 (rank 226, nullity 2, all `k_rec=86`). Matches. (`k_recs_ok=True` on 0-hit rows is vacuous, which is harmless.)
- **Controls:** random masks/orderings and negation-compatible random orderings give full rank (`M=5/7/11` and `M=25`), `inc_v=0`. Generator change `G'=[7]G` and random targets `25/22/753` reproduce the same zero-information profiles. Planted common-potential grows nullity and gauge by 1 (`23/1/1/0`, `inc_v=0`). Planted path gives `inc_v=1`, `extra=1`, `k_rec=40/86/385`, `cert_ok=True`. Scaled shifted variants give `U=70,V=82` (`40` true) and `U=171,V=163` (`86` true). All match.
- **Planted path `M=11` explained:** `δ_O` is already `delta_fix[0]` in `INV1`, so the `v=δ_O` addition is skipped as a duplicate and only `u_k` adds a new column. This is a valid control (coefficient vector uses `u_k` and the existing `δ_O`, `nnz=2`), but the document should state the deduplication rather than read as if two columns were added.

### 1.4 Cost accounting and classification

- The explicit orbit array `pts[m]=[m]G`, explicit `n×2M` matrix `A`, and dense elimination are correctly labeled **diagnostic only / non-compact**. This is not a compact symbolic certificate.
- `Ω(nd)` matrix construction and `Θ(nd)` storage are correct for explicit evaluation on all `n` points; `O(nd^2)` classical dense elimination and `O(d^2)` streaming memory are correct for `d≪n`. The dense cubic budget `d≤n^{1/9+o(1)}` matches the common-accounting table. The explicit orbit matrix already costs `Ω(nd)` for any `d≥1`, exceeding the `n^{1/3+o(1)}` target, so the approach is diagnostic regardless of `d`; random threshold dictionaries (`M≈n/2`) cost `Θ(n^3)` dense. Correct.
- Stopping-rule disposition is substantively right: baseline and coupled small dictionaries have zero-mass kernels / full rank (rule 1); `T101 ALL` and threshold random masks are full-dimensional, orbit-traversal, and generic-encoding phenomena (rules 2, 3, 5). No sub-rho/ECDLP-solver claim is made.

## 2. Corrections / overclaims to fix in the documents (not script numerics)

1. **Prefix sweep lower bound is not exhaustive.** Only `M ∈ {20,40,53,54,60,65,70,76}` were tested. Saying informative vectors appear only at `M≥65` (or “prefix needs M≥65”) is an overstatement; the correct statement is “minimum observed at the 65 sampled point; `M=55–64` and `66–69` were not tested.” The table values themselves are correct. Update `RESEARCH_LOG.md` §143 accordingly.
2. **“Forced by linear dimension” / “once `2M>n-1`” needs qualification.** The rank bound forces only `nullity ≥ 2M-(n-1)`; it does **not** force the mass functional to be nonzero on that kernel. The informative vector on `T101 ALL` is an empirical fact for that specific dictionary (and `inc_v=1` is checked), and the random-mask threshold shows 3/3 at `M=54,114` and 0/3 below—only **three deterministic trials per threshold**, so no tight success probability or universal “once” statement is established. Better wording: “at the tested thresholds, 3/3 trials were informative; nullity is forced by dimension, while nonzero mass is the observed generic behavior.” The dimension-threshold conclusion (linear dictionary size, not compact) is unaffected.
3. **Translation-invariant formula edge case.** Add hypothesis `1≤m≤n-1` to the claims `nullity=m+1`, `gauge=m`, `extra=1`; `m=0` gives all zero.
4. **Planted path dedup.** State that `v=δ_O` is already in `INV1`, so `M=11` (not 12) and `nnz_coeffs=2` refers to `u_k` plus the existing `delta_fix[0]`. The control remains valid.
5. **Stopping-rule label inconsistencies.** Script output line 218 prints `STOP rules 2 and 3` for `ALL`, while the document and later summary say rules 2, 3, 5; baseline output says `rule 1/2` while the document table says rule 1. The document table also says “no compact representative (4 open/negative)” for `ALL`, although rule 4 is not demonstrated there (rule 4 fits the planted path/oracle control). Align to rule 1 for baseline, rules 2/3/5 for `ALL`, and do not imply rule 4 was established.
6. **Minor wording.** “Controls confirm no hidden reusable preprocessing advantage” should be “show no observed profile advantage in this toy”; controls are finite diagnostics, not a proof about all preprocessing. The “necessary and sufficient” sentence following `U=kV` should be read as “necessary and sufficient for this certificate test to determine `k`,” not as `U=kV` alone implying `D_G u=D_Q v`.

## 3. Bottom line

The exact identity, rank/nullity/gauge/quotient formulas, exceptional `Q=O` treatment, path certificate, and all reported finite-toy numerical results are verified. The **negative compact-certificate verdict stands**: no tested compact coupled family yields an informative kernel; the only non-planted informative vector is the `T101 ALL` linear-size full-orbit dense artifact (`M=76>n/2`, support `~n`), matched by generic random masks at `M=(n-1)/2+1`. No `O(n^(1/3))` algorithm or ECDLP solver is claimed or supported.

Audit file: `DISCRETE_DIVERGENCE_AUDIT.md`
