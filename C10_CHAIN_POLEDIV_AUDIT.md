# Adversarial audit: C10-2 signed odd-step chain and C10-4 exact pole-divisor clearing

Audited files: `C10_SIGNED_CHAIN_OPTION.md`, `c10_signed_chain_toy.py`,
`c10_signed_chain_output.txt`, `C10_POLE_DIVISOR_OPTION.md`,
`c10_pole_divisor_toy.py`, `c10_pole_divisor_output.txt`, and
`RESEARCH_LOG.md` Sec. 305–306 (lines 7195–7234).
Only this audit file was created; no existing file was modified.

Method: line-by-line algebra and inequality checks; independent arithmetic
and small exhaustive recoding recomputation; preservation of the TeX
numerator convention checked in the symbolic formulas and toy; both scripts
rerun directly to temporary files and compared line-by-line against saved
output (ignoring only the printed runtime line).

## Bottom line

- **C10-2 signed chain:** the signed Prop. 3.2 generalization, identities,
  zero-extension, partial-zero support proof, and factor bounds are correct.
  Exhaustive totals, representative examples, field checks, and the stopped
  cost verdict reproduce. Only minor dead-code/wording cleanups are needed.
- **C10-4 pole divisor:** the exact `W_v` and `C_{b,v}` denominator formulas,
  TeX numerator correction, local clearing/K_loc/nodes/rho accounting, test
  counts (36/6/6/65), and all "unchanged / secp-impossible" claims are
  correct within the paper's conditional bounds. One proof step for the
  local degree bound is terse, and two wording statements should be tightened.
- **No `O(n^(1/3))`, practical-ECDLP, or leading-constant improvement is
  claimed or implied in either artefact.** `RESEARCH_LOG.md` Sec. 305–306
  accurately summarizes both notes and outputs.

## Reproducibility

- `python c10_signed_chain_toy.py`: saved output runtime `10.392 s`, rerun
  `11.228 s`; 321 lines, differing only in the runtime line. All 789,444
  exhaustive inputs, 12,000 random samples, F13 rank-1/rank-3 checks, and
  cost rows match.
- `python c10_pole_divisor_toy.py`: saved runtime `39.56 s`, rerun `39.25 s`
  (under the 2-minute cap); 205 lines, differing only in the runtime line.
  Symbolic and finite-field outputs match.
- Independent recomputation confirms `#odd M = 789,444`, paper probes
  `(312, 1496, 1176, 0)` and `(41760, 235808, 190752, 0)`, secp256k1
  `n=259,a=17,d=19,g=1,B=Y=65537`, `H_1=5,726,797,825`,
  `rho(36)=4879.0588`, `K_0/rho=6.802e18`, `N_min/rho^3=1.280e37`
  (`log2=123.27`), and the n=256 `e_0`/`K` values below.

## C10-2 signed chain — verified

- **Signed algebra.** With `C_{b,v}=sgn(b)C_{|b|,v}` for nonzero odd `b`,
  the identities `C_{-b,v}=-C_{b,v}`, `C_{b,-v}=C_{b,v}`,
  `W_{bv}=W_vC_{b,v}`, `C_{bc,v}=C_{b,cv}C_{c,v}`, the zero-value formula
  `C_{b,v}=bX_v^{(b^2-1)/2}` at `W_v=0`, and `C_{1,v}=1`, `C_{-1,v}=-1`,
  `C_{b,0}=b` all check, including negative `b`.
- **Signed Proposition 3.2.** Ward's identity with triple
  `(A_{j+1}v+e,A_jv+e,e)` gives the stated telescoping
  `q_{j+1}p_j-q_jp_{j+1}=W_{b_jv}W_{(A_{j+1}+A_j)v+2e}` using only oddness
  `W_{-u}=-W_u`; the leading cancellation leaves
  `W_{Mv+2e}W_{Mv}\prod_{h=1}^{t-1}W_{A_hv+e}^2` with `p_0=W_e^2=1`. At
  `v=0` both sides equal `M W_{2e}` using `sum b_j=M`. Support uses
  `R_{v\pm e}=\pm R_1`, `R_{A_hv+e}=R_1`, `W_{2e}=Z_1\ne0`, and
  `R_{Mv}=O`; it is valid through partial-product zeros and needs no
  monotonicity, positivity, or endpoint-avoiding-`O` assumption. The
  `p\nmid M` and admissible `R_1\ne O`/`Z_1\ne0` hypotheses are stated.
- **Factor bounds.** Unsigned split: all steps odd `<=Y-2`; `t` odd and
  `<=2d-1`; `h0=2t-1<=4d-3`; `q_h=h+1_{c>1}`, `h1<=d`, quotient shift
  `j<=d-1`. Signed recoding: digits in `{0}` or odd with `|c_h|<=Y-2`;
  `m_h<=Y^{d-h}` so `c_d=1` if present and `t<=d+1` (odd; `<=d` if `d`
  odd); `h0=2t-1<=2d+1` (`<=2d-1` if `d` odd); top carry has `C_1=1`, so
  `q_d=d` and `h1<=d` is **unchanged**; max shift still `j<=d-1`. Increasing-
  place endpoints are distinct and satisfy `|A_j|<Y^d` (top carry puts
  `A_{t-1}=M-Y^d\in(-Y^d,0)`). Bound attainment (`B=5,d=2,M=7` and
  `B=5,d=4,M=157`) verified.
- **Exhaustive/random outcomes.** Table values match output: `q_less=0` in
  every row, `max h1=d` in both schedules every row, signed steps never
  exceed unsigned (`S>U=0` all rows, including random `d=8,12`), signed
  `h1` rises on many inputs (`qmore` values match), and average `e0proxy`
  `S/U` is `>1` in 9/12 exhaustive rows (values `1.385,1.104,1.087,1.033,
  1.367,1.017,1.072,0.988,1.360,0.962,1.078,0.955`; random `d=8,12`
  ratios `0.9953,0.9829,0.9830,0.9711,0.9577,0.9563`). Representative
  `M=37,7,157` step/quotient/e0 values and random `d=8,12` rows match.
- **Toy field checks.** Rank-1 Example 3.3 table (i=0,1,8,9) matches exactly;
  Ward 400/400, zero support `9|n`, oddness, signed identities and
  `W_{bv}=W_vC_{b,v}` pass; signed base-5 `M=9` chain
  `b=[-1,-15,25]`, `A=[0,-1,-16,9]` passes identity/support on
  `v\in[-18,26]`, including `p_1=W_0^2=0` at `v=1`, with weights
  `[(-18,12),(-9,4),(0,10),(9,12),(18,4)]`. Negative controls match
  (non-annihilator `M'=3` fails support at 18 non-solutions; wrong
  `C_{-b}=+C_b` gives 35 identity/30 support failures). Rank-3 determinant
  net validates on axis, boundary values, and all 125 vectors of
  `[-2,2]^3`; Prop. 3.2 passes on all 7 tested vectors for both
  `[0,1,4,9]` and `[0,-1,4,9]`, including partial zero at `(1,0,0)`.
  The rank-3 full base-5 carry-chain caveat is explicitly disclosed.
- **Cost/stop.** Branch count `2^s`, columns `s=O(a+gd)`, exclusions
  `s^2-1`, normalization `J(v)`, external coefficient signs, interval
  exponent `d'<=h1<=d`, and all `Y` powers (`Y^10,Y^6,Y^2,Y^4,Y^8`) are
  unchanged. Worst-case proxy ratio `(2d+1+9d)/(4d-1+9d)` is
  `0.8557,0.8533,0.8523,0.8516` at `d=15,20,23,26`; at n=256
  `log2 e0=40.02/39.79`, `log2 K=57.36/57.13` (saves 0.23 bits). The
  correction to `PAPER_PRACTICAL_ENGINEERING.md` is valid: `e0≈13dY^2`
  at `d=20` is `2^40.02`, not `2^38.0`, while its `K≈2^57.4` matches
  `e0=2^40.02`.

## C10-4 pole divisor — verified

- **Source/TeX correction.** Eq. (3.2) in the official TeX has
  `∏(-ε_iZ_i)^{h_i}` in the **numerator**; all symbolic/toy code uses it.
  This is also algebraically forced: the determinant's apparent `Z_j`-poles
  must be canceled to agree with the regular sigma quotient, and the toy
  reproduces the Example 3.3 table.
- **Exact `W_v` denominator.** Every `E_j=Z_j^2` exponent is 0 (regularity
  along `Z_j=0` follows from the sigma quotient; apparent poles cancel).
  Pair exponent is `e_{pq}=[v_pv_q]_+ - 1{supp(v)={p,q}, v_p=v_q}`,
  clamped at 0; the `-1` is the genuine simple numerator-zero cancellation
  on negation `R_p+R_q=O`, with collision giving pole 0. Formula verified
  against exact symbolic cases and 6 branch-series controls: for
  `v=(2,2)`, raw denominator order 4, numerator order 1 on negation gives
  pole 3 and local exponent 3; for `v=(2,1)` pole 2; `v=(1,1)` pole 0.
- **Exact `C_{b,v}` denominator.** Every `E_j` exponent is 0, and pair
  exponent is `(b^2-1)[v_pv_q]_+`; the pair-equal `-1` cancels between
  `W_{bv}` and `W_v`. Symbolic C cases pass; for rank-2 `v=(1,1), b=3`
  the raw quotient denominator is exactly `(x_1-x_2)^8` and local clearing
  exponent is 8. Finite-field identities and zero rule
  `C_{3,v}=3X_v^4=3` pass on E13 and T101.
- **Local clearing / K_loc / nodes / rho.** With
  `E_{pq}(x)` summed over the `h0` `W` factors and `h1` `C` factors and
  `M_{pq}=\max_{\|x\|^2=J}E_{pq}(x)`, the bound
  `∑_{p<q}M_{pq}<=e_{0,loc}/2` with
  `e_{0,loc}=h_0H_W^2+H_C^2∑b_\nu^2<=e_0` is correct (using
  coordinate-product bounds, no sphere iteration). Then
  `wt deg(Q(S)∏W∏C)<=16.5e_{0,loc}`, and after substitution `S`
  `deg G_loc<=33e_{0,loc}`. Thus
  `K_loc=ceil(max(4Y^2,34(e_{0,loc}+1)))` is valid and `<=K_paper`
  (`34<=128s^2`, `e_{0,loc}<=e_0`). Ratios
  `rho=K_paper/K_loc≈128s^2/34=3.7647s^2`; node bound shrinks up to
  `rho^3≈s^6` in the dominant `3Kr_0J_0` term, `W,D_Z,J_0` up to `rho^2`,
  and CRT register length up to `rho^4≈s^8` when the stated `W log(mM_0)`
  term dominates (all conditional/up-to, as worded). `e_0` itself changes
  only via `(H_C+2)^2\to H_C^2`.
- **Test counts.** Output reports exactly 36 symbolic W checks (14 local
  polynomial/identity pairs + 8 expanded universal-equality checks),
  6/6 branch controls, 6 symbolic C checks, and 65/65 finite-field checks
  (including Example 3.3, T101 rank 1/2/3, 24 rank-2 and 47 rank-3 support
  vectors, C identities/zero rules, 16 rank-2/3 Prop. 3.2 vectors, tangent
  controls); all values match the option note.
- **Unchanged claims and secp impossibility.** Lemma 6.1 `H_1=5,726,797,825`
  exact; level-1 determinant bit-length upper bound `1.9709e11` bits
  (`~24.64 GB`), level-2 `8.1126e11` bits (`~101.41 GB`); `D_w,M_0`
  dimensions/bit lengths, frequency `Y^4`, `T<=D_*(Y^10+Y^6 n^{d/2})`
  powers, and leading constant `sqrt(12)` are unaffected (K gain has
  `log2 rho=O(log n)=o(X_n)` and is absorbed in `D_*`). Conditional secp
  audit numbers and table rows `s=36,72,144` reproduce; even optimistic
  `s=36` leaves `K~6.8e18`, `N~1.3e37`, and the `H_1`/`D_w,M_0` blow-up
  intact. Conditional labeling and no-`O(n^(1/3))`/practical disclaimers are
  present.

## Corrections / caveats (none changes the stop verdict)

1. **Dead-code sign bug in `c10_signed_chain_toy.py` (`endpoints_and_checks`,
   line 143).** Signed steps already store the signed digit in `c` (e.g.
   `-3`) plus a separate sign flag `sg=-1`; `A.append(A[-1] + sg*c*B**h)`
   multiplies the sign twice and would add `+|c|B^h` instead of the negative
   step for signed inputs. The function is only called by the unused helper
   `chain_stats_full`; the actual exhaustive/random/rank-1 paths inline the
   correct `c*B**h` and results are unaffected. Fix to `c*B**h` or delete the
   dead helpers.
2. **Signed-chain wording/completeness.** Lines 16/291 say `e0` ratio `>1`
   for "several d=2..4 rows"; the table shows it is `>1` in 9/12 rows
   including `(B=5,d=5)=1.033`, with only `(9,5),(17,3),(17,5)` below 1.
   Line 288's "empirical average t ratio ~0.70-0.80" excludes the two
   `d=2` rows where the ratio is `1.000`; write `~0.70-0.81` for `d>=3`
   or include `1.00`. These are reporting nits.
3. **Pole-divisor base-ring wording (lines 97–99).** "A polynomial in the
   base ring cannot distinguish `C^+_{pq}` from `C^-_{pq}`" is too absolute:
   `Z_p+Z_q` is a coordinate-ring polynomial vanishing on negation (not
   collision, away from 2-torsion), as the next sentence itself notes; it
   has extra zeros, branch dependence, higher weight 2 versus 1 for
   `x_q-x_p`, and can vanish at `S=1`. Say "a factor depending only on the
   common x-difference cannot distinguish the two components;" the exponent
   formula and cost argument are unchanged.
4. **Terse proof of (1.8) and minor wording.** Regularity of
   `Q_{C,b,v}C_{b,v}=N_{bv}/N_v` alone does not immediately give
   `wt deg(Q_CC)<=16(b\|v\|_1)^2` because the curve relation is
   nonhomogeneous; a direct row-scaling/explicit-(3.5) degree argument
   (or a safe `s`-independent constant) should be cited. The toy values are
   far below the bound and any `s`-independent constant preserves the `s^2`
   removal in `K_loc`; so this is a proof-presentation gap, not a numerical
   contradiction. Also line 30's "level-1 determinant denominator bound"
   should read "determinant bit-length upper bound", and line 98's
   `e_pq` sum cap `u^2/2` applies directly to `W_v`; for `C_{b,v}` it is
   `(b^2-1)u^2/2` (as used later). Exact pair exponents are sharp over the
   generic/characteristic-zero field and for characteristics not dividing
   the small indices; in bad characteristic the clearing exponents remain
   upper bounds and can only be conservative.

## Verdicts

- **C10-2 signed chain:** PASS on mathematics, enumeration, field checks,
  cost accounting, and stop decision; fix the dead helper sign and minor
  wording nits. Retain only as an exact modest hidden-factor recoding option.
- **C10-4 pole divisor:** PASS on denominator algebra, TeX correction,
  local clearing constants, test counts, unchanged/secp-impossibility
  claims, and stop decision; tighten the base-ring wording and the (1.8)
  degree-bound justification. No practical secp256k1 or asymptotic leading
  gain follows; the secp256k1 obstruction remains Lemma 6.1 weights and the
  `Y`-power structure, not net denominators.

Audit file: `C10_CHAIN_POLEDIV_AUDIT.md`
