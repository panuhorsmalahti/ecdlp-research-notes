# C10 weighted-moment prototype audit

**Audited files.** `C10_WEIGHTED_MOMENT_PROTOTYPE.md`,
`c10_weighted_moment_prototype.py`, `c10_weighted_moment_prototype_output.txt`,
`RESEARCH_LOG.md` §344.

**Cross-checked sources.** `C10_FINITE_MOMENT_FOURIER_OPTION.md`,
`CODEX10_MOMENT_AUDIT.md`; Hexagon v2.4 `integration.tex`, `fourier.tex`,
`windows.tex`, `lattice.tex`, `reconstruction.tex`, `search.tex`, `cost.tex`,
`evidence.tex`; reference experiments `modular_faces.py`,
`continuous_prefix.py`, `audit_moment_solver.py`, `dlog.py`, `MOMENTS.md`.

**Bottom line.** The exact algebra, recurrence, denominator claim, exact
Fourier/CRT toy pipeline, and row-count measurements are correct (minor wording
corrections below). The report is honest about most gaps, but the claim that the
error bound is simply the unweighted bound times $q$ is not yet established for
the full Poisson/leaf pipeline, and "2–2.5× arithmetic" is an estimate, not a
measurement. Conditional on Hexagon's correctness, the C10-5 formula plus the
augmented recurrence is a concrete structural reduction of the bisection factor
to one count + one weighted moment (~$c_A T$, $c_A\approx2$–$2.5$; or
$(1+c_A)T$ sequential), but it is **not yet a proved/implemented end-to-end DLP
speedup** and makes no exponent, ECDLP, or $O(n^{1/3})$ claim.

## Verdict at a glance

| Item | Audit verdict |
| --- | --- |
| Rerun / exact tests / negative controls | **PASS.** Exits 0, non-timing output matches saved file; ~1.7 s warm (up to ~2.8 s under load); 465 tracked assertions; all exact checks pass. |
| Augmented recurrence $J_j$ (image/kernel/singular/affine/3D), dual equivalence | **PASS.** Independently re-derived (3)–(4); prototype matches direct integration and dual derivatives on all branches as claimed. Extra parent $I_{K_l+1}$ row confirmed necessary for kernel branch. |
| Row counts / streaming / cost accounting | **PASS with wording fix.** Per-face $2K_l+3$ vs $K_l+1$; exact ratio $2+1/(N+1+2s'/3)$ (measured table matches). Four-layer augmented streaming vs two-layer unweighted is valid for $s'\le4$. Arithmetic ratio is a structural estimate, not measured. |
| Denominator $U'/U\in\{1,2\}$, iff $N+1$ power of two; weighted divisibility | **PASS.** Proof and test ($N=1..4096$: 4084/12) verified; divisibility and scaled recurrence (5) verified (independently also checked (6)). Modular implementation bookkeeping with $z,v$ and weight denominators remains untested. |
| Exact Fourier inversion / $t=0$ / negative controls | **PASS.** 232 Fourier assertions, analytic weighted $t=0$ sum independently verified on random boxes, all negative controls fire and mismatch. |
| End-to-end F5 (16) / F7 (36) and F16/F25 formula audit | **PASS.** All counts match C10/CODEX10; F5/F7 include exact lifted $Z,Z_S$ CRT recovery and H=0 rejection. Prime-field $m=1$ only. |
| Weighted error/precision proof | **PARTIAL / unproven at full pipeline.** Margin arithmetic is correct if the weighted leaf error is $\le q$ times unweighted; that factor is only heuristic after Poisson (linear prefactor in dual variables is not pointwise $\le q$). Acknowledged as gap; Sec. 2.3/verdict table should say "conditional". |
| Publication readiness | **Sound technical prototype/exact algebra; not yet a proven full-pipeline improvement.** The extraction identity + recurrence + toy verification are publishable with corrections; the full DLP cost claim requires weighted Poisson/error proof, FLINT/modular and long-axis timing, extension-ring weighted reconstruction, and Lean. |

---

## 1. Rerun and exact verification

`python c10_weighted_moment_prototype.py` exits 0. Removing wall-clock and
per-section timing lines, all 78 output lines match
`c10_weighted_moment_prototype_output.txt` exactly (saved runtime 1.7040 s;
reruns 1.68–1.72 s direct, 2.8 s once under subprocess/load). Tracked assertion
total is exact: Test 1 96, Test 2 11, Test 3 $63+5=68$, Test 4 5, Test 5 232,
Test 6 $16+36=52$, Test 7 1, sum **465** (plus untracked internal assertions and
per-box loops, hence `>= 465`).

Independently spot-checked outside the prototype's own loops: random rational
1D/2D/3D recurrence cases against monomial integration (52 checks, including
singular zeros in $A$), the weighted box sum formula for $S_0^{(1)}$ on 50
random digit boxes, and the scaled kernel recurrence (6) on a 1D affine face for
$j=0..3$. All matched. The denominator ratio iff-power-of-two check also holds
for $N=0..5000$ if $1=2^0$ is counted as a power of two; the report's test
$N=1..4096$ has exactly 12 ratio-2 cases ($N+1=2,4,\dots,4096$, 4084 ratio-1).

## 2. Recurrence, closure, denominator and cost

**Image branch.** With $p=x^TAx+b^Tx+c$, $2Az=b$, $r(x)=r_0+r^Tx$,
$(x+z)^T\nabla p=2p-f$ with $f=2c-z^Tb$, and $r^Tx\,p^j/j!=r\,p^j/j!-r_0p^j/j!$.
Divergence of $(x+z)r\,p^j/j!$ gives
$(l+1+2j)J_j=\sum_i[J_{j,+,i}+z_i(J_{j,+}-J_{j,-})]+fJ_{j-1}+(r_0-r^Tz)I_j$,
with $J_{-1}=0$; the $j=0$ case and singular $A$ with $b\in\operatorname{im}A$
are covered. **Kernel branch** ($Av=0,b^Tv=1$): $v^T\nabla p=1$; integrating
$v\cdot\nabla(rp^{j+1}/(j+1)!)$ gives
$J_j=v^T(J_{j+1,+}-J_{j+1,-})-(r^Tv)I_{j+1}(F)$. Vertices:
$J_j=r(\text{vertex})I_j$. The dual-number identity
$J_j=\partial_\lambda I_{j+1}(p+\lambda r)|_0$ is correct; the prototype tests it
only where the image branch is stable (nonsingular $A$), as stated.

**Closure/rows.** Standard $K_l=N+s'-l$. Extended $I$ needs $0..K_l+1$;
$K_{l-1}=K_l+1$ covers all child image rows ($j\le K_l+1$) and child kernel
rows ($j+1\le K_l+2$), while child $J$ up to $K_l+1$ covers parent image
$j\le K_l$ and kernel $j+1\le K_l+1$. Hence $I_{\text{ext}}$ has $K_l+2$ rows,
$J$ has $K_l+1$ rows, total $2K_l+3=2(K_l+1)+1$ (extra $K_l+2$ rows per face).
The extra $I_{K_l+1}$ row is needed only at faces whose own $J$ recurrence uses
the kernel branch (the report's "no kernel branch in its subtree" is a valid but
looser sufficient condition); uniform $+1$ is a worst-case streaming scheme.

Across $3^{s'}$ faces, $\sum K_l+1=3^{s'}(N+1+2s'/3)$, so the exact total ratio
is $2+1/(N+1+2s'/3)$ (not just $2+O(3^{s'}/N)$). Measured s=2 ratios
2.2308, 2.1579, 2.0968, 2.0545, 2.0291 at N=2,4,8,16,32 match this formula.
Height $h=j+l$: image $J_j$ needs parent $I_h$, parent $J_{h-1}$, child
$J_{h-1}$; kernel $J_j$ needs parent $I_{h+1}$ and child $J_h$ (lower
dimension). Keeping $(I_h,I_{h+1},J_{h-1},J_h)$ and computing $I_{h+1}$ then
$J_h$ is a valid schedule, $4\cdot3^{s'}$ slots vs $2\cdot3^{s'}$ for $s'\le4$,
independent of $N$. No new frequency, lattice, box table, roots or $F_t$ is
introduced; the affine weight changes only the box evaluator, and $t=0$ is
analytic with the common $1/\kappa$ factor.

**Denominator.** $rE_N(p)$ has degree $\le2N+1$ in each variable, so the local
integral denominator divides $(U')^s$ with $U'=\operatorname{lcm}(1,\dots,2N+2)$.
$U'=\operatorname{lcm}(U,2N+2)$ differs from $U$ only in the 2-adic exponent;
the proof that $U'/U=2\iff N+1$ is a power of two is correct. With $S$ clearing
$p$ and affine weight denominators (a separate $S_r$ may be absorbed),
$\tilde I_j=S^jj!I_j\in U^{-s}\mathbb Z[i]$ and
$\tilde J_j\in (U')^{-s}S^{-1}\mathbb Z[i]$; the Taylor-sum denominator bound
$(U')^sS^{N+1}N!$ is valid (loose but sufficient). Equations (5)–(6) are
algebraically correct; (5) was checked in the prototype, (6) checked here.
The statement that $h[\text{dim}]$ grows by only $O(\log N)$ bits covers the new
divisors $l+1+2j$ vs $l+2j$, but not denominators of $z,v$ or of the affine
weight after rational changes of variables (absorbing $S_r$ into $S$ can change
the binary shift by $\log_2 S_r$, still polynomial). This must be accounted for
in the untested modular implementation.

**Error bounds.** The arithmetic of the Fourier-product bound
$2^{1+n-18b}+2^{n-40b}<1/2$ for $b\ge n$ is correct, as are the displayed
margin exponents. However, "every unweighted absolute error is multiplied by at
most $q$" is only directly justified on the original digit box, where
$0\le i(x)<q$. After Poisson summation the linear weight becomes an affine
prefactor in dual variables/integration variables; its pointwise magnitude on a
leaf need not be $\le q$ (it carries factors such as $B^a$ times dual
coordinates/derivatives, plus rational denominators). A formal bound should
show these factors contribute only polynomial/subexponential slack absorbed by
the $26b,100\lambda,120\lambda$ margins. The report's Sec. 5 gap 1
acknowledges the missing leaf derivation; Sec. 2.3 and the verdict table should
therefore label the bound conditional rather than proved.

## 3. Prototype tests checked

- **Test 1:** 7 cases (1D nonsingular, 1D affine/kernel, 2D nonsingular, 2D
  singular image, 2D singular kernel, 2D affine nullity 2, 3D mixed rank-1 with
  both branches on faces), $N=2..4$; all $I_j,J_j$ match direct integration,
  unweighted rows match, 9 dual-number derivative checks, 96 total. Branch
  coverage confirmed.
- **Test 2:** 2D cell, $N=5$, $r(u)=6+3u_0+8u_1$ from $i=x_0+4x_1$ with
  $x_0=2+3u_0$, $x_1=1+2u_1$; 11 assertions, all $3^2=9$ faces visited.
- **Test 3:** 63 denominator assertions for $N=0..6$, $S=6$, s=2; 5 scaled
  image-branch recurrence checks for $N=4$; ratio test 4084/12.
- **Test 4:** table exponents reproduce exactly: $(n,D,b,\lambda)$ rows give
  smooth/tail/product exponents as printed, all below $2^{-20b}$ and product
  error $<1/2$.
- **Test 5:** F7 full/prefix, F11 full, F13 full with two auxiliary primes each;
  full and paired inversions, conjugate/sign pairing, analytic $S_0^{(1)}$;
  all prefixes F5(1..4)/F7(1..6) per-box = 26 checks; 232 total. Negative
  controls (2×/3× scaling, $S^{(1)}+S$, unweighted $S$, dropped $t=0$,
  unweighted box size replacing weighted $S_0^{(1)}$ when distinct, no
  conjugation, minus sign) all run under their guards and mismatch.
- **Test 6:** F5 (16 pairs: 11/5/4/3, max 5 primes) and F7 (36 pairs:
  21/15/6/9, max 14 primes; $P$ 12–66 bits, $Z_S$ 7–34 bits, input bound
  8–60 bits) all pass; CRT reconstructs exact lifted $Z,Z_S$; $H,S$ mod $q$
  match; C10-5 formula recovers members and rejects nonmembers. F16
  $x^4+x+1$: 225 cases, 147/78/15/27, $r>p$ 146, $x\ge p$ 118; F25 $x^2+2$:
  576 cases, 301/275/24/109, $r>p$ 284, $x\ge p$ 194; all match C10/CODEX10.
  Note the toy's CRT height bound is a tighter input-only bound than the
  paper's $H=q^2(mq)^E$; it is valid for this $m=1$ toy and is not the
  extension-ring reconstruction.
- **Test 7:** row-count table matches; identity $2(\text{std})+\#\text{faces}$
  exact.

## 4. Corrections, wording and gaps

1. **Minor formula typos.** The text writes $F_0=\sum_{u=0}^{\ell-1}f_u$;
   with $f_u$ defined for $0\le u<\kappa=\ell-1$, the sum should end at
   $\kappa-1=\ell-2$. "mode/order $N+1$" (Sec. 2) should be "order $N+1$".
   "$H\to H+n$ bits" should be "at most $n=\lceil\log_2 q\rceil$ bits".
2. **Error proof conditional.** Qualify the "weight $\le q$ multiplies every
   unweighted error by at most $q$" statement and the weighted evaluation bound
   $q\cdot2^{-20b}$ as pending the full Poisson/dual-variable leaf proof
   (including affine prefactor magnitude and denominators), not as already
   proved from prop:sum. Update the verdict table accordingly.
3. **Arithmetic constant not measured.** Only row/state counts are measured;
   "~2–2.5× modular operations" and $c_A$ are structural estimates. Label them
   estimates until scaled modular/FLINT timing exists.
4. **Exact row ratio.** Replace/annotate $2+O(3^{s'}/N)$ with the exact
   $2+1/(N+1+2s'/3)$; the extra $I$ row is needed only on kernel-branch faces
   themselves, not necessarily every face in a subtree; uniform $+1$ is a
   convenient worst-case scheme and is what the prototype counts.
5. **Scaled recurrence bookkeeping.** Equations (5)–(6) omit explicit handling
   of denominators of $z,v$ and of the affine weight coefficients in the modular
   ring; prototype verifies exact rational identities, not the $(Z/2^KZ)[i]$
   algorithm with $h$ shifts and four-layer streaming. State this in the
   modular/FLINT gap.
6. **Combined scan / nonmembers.** A combined augmented scan costs ~$c_A T$
   for every target; stopping nonmembers at $T$ requires running the unweighted
   pass first (then members cost $(1+c_A)T$). The wording "nonmembers can either
   stop early ... or pay the combined scan" is fine only if these are understood
   as two strategies.
7. **No extension-ring weighted reconstruction.** Prime-field $m=1$, $A=1$,
   $c=Z$ only; Teichmüller lifts, $F_\nu$ shifts, LLL/block lattices,
   characteristic-$q$ scalar recovery with $Z_S$ (and char-2 beyond the direct
   F16 formula audit) are untested. Say so explicitly even in the publication
   claim.
8. **No Lean/formalization** of $J_j$, denominators, weighted bounds, Fourier
   identity, CRT height $H+n$, or streaming schedule; existing Lean covers only
   unweighted $I_j$.
9. **Scope wording is clean.** The report and §344 state no $O(n^{1/3})$,
   ECDLP, or index-calculus claim and do not change Hexagon's
   $L_q[1/2,2\sqrt6]$ class; keep that framing. (The only edit needed is to
   attach "conditional/structural" to $T_{\rm moment}=\Theta(T)$ and combined
   cost claims; the report already mostly does.)

## 5. What is proved vs missing; publication verdict

**Actually proved here:** the C10-5 identity/mod-q formula (audited separately);
the augmented scalar recurrence (3)–(4) on all branches including singular and
affine $A$; its closure with one extra parent-I order and row counts
$2K_l+3$; the denominator theorem $U'/U\in\{1,2\}$ with the power-of-two iff;
the structural statement that $S_t^{(1)}$ uses the same frequencies, boxes,
lattice, roots and $F_t$ as $S_t$, with an analytic $t=0$ term; exact finite
algebra/Fourier/CRT toy verification on F5/F7 and formula audit on F16/F25.
The row-count overhead and streaming-memory doubling are proved/measured.

**Still missing for a full Hexagon/ECDLP connection:** (i) weighted Gaussian
window/Poisson derivation and rigorous absolute error/tail/rounding bounds with
the affine prefactor (including denominators), which is the main analytic gap;
(ii) scaled modular/FLINT implementation of (5)–(6) with $h$/weight-denominator
bookkeeping, four-layer streaming, consistency check update to
$q(\ell-1)|\mathcal B|$ (or signed bound), weighted long-axis box and full
default-schedule timing; (iii) extension-ring Teichmüller/LLL weighted scalar
reconstruction and characteristic-2 coverage beyond the formula audit;
(iv) Lean formalization; (v) full bit-operation constant measurement.

**Is it now a concrete finite-field DLP improvement?** Conditionally on Hexagon
being correct, yes at the algorithmic/structural level: one unweighted count
$H(M)$ plus one weighted moment $S(M)$ replaces the $\Theta(n)$ bisection prefix
counts; the augmented scan shares all box/frequency work and costs
$\approx c_A T$ (~2–2.5T) with $c_A$ structural, or $(1+c_A)T$ sequentially
with early nonmember rejection at $T$; this is a factor-$\Theta(n)$ reduction in
dominant scalar evaluations, hence a polynomial-prefactor improvement inside
Hexagon's existing $\operatorname{poly}(n)$ factor, **not** a change of the
$L_q[1/2,2\sqrt6]$ exponent. It is not yet a proved or benchmarked end-to-end
DLP speedup because the weighted analytic error proof, modular/FLINT
implementation, extension-ring reconstruction and Lean layer are absent.

**Publishable claim without overreach:** a finite-field DLP extraction note
proving the first-moment formula, the augmented weighted-moment recurrence and
denominator/row-count bounds, with exact prime-field toy verification and a
clearly conditional statement that replacing Hexagon's bisection by
$H(M)+S(M)$ reduces the dominant evaluation count from $\Theta(n)T$ to
$O(T)$ with constant ~2–2.5 (or $(1+c_A)T$ sequential), subject to closing the
weighted analytic/implementation/formalization gaps. Do **not** claim a proven
full-pipeline speedup, an ECDLP/index-calculus consequence, or any
$O(n^{1/3})$ result. The prototype report is publication-ready as an internal
technical note after the wording corrections above; it is not yet ready as a
standalone fully proved algorithmic-improvement paper.

**Audit file path:** `C10_WEIGHTED_MOMENT_AUDIT.md`.
