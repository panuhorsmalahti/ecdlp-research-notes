# C10 — Finite-field structure option: Hankel auxiliary logs, rational lifted bases, and subgroup-order projectors

**Scope.** Independent audit of Ideas 10, 12 and 14 in `CODEX_NEXT_IDEAS_10.md`
(lines ~965–1034, ~1103–1171, ~1245–1308) against the Hexagon v2.4 sources
(`search.tex`, `reconstruction.tex`, `fourier.tex`, `windows.tex`,
`integration.tex`, `lattice.tex`, `reduction.tex`, `cost.tex`, `main.tex`) and
the reference experiments in `kzoacn-binary-v1.3/experiments/dlog/`
(especially `dlog.py`, `digit_arithmetic.py`, `extension.py`,
`extension_block.py`, `theta_lattice.py`, `continuous_prefix.py`,
`audit_moment_solver.py`).

**Deliverables.** `C10_FINITE_STRUCTURE_OPTION.md`,
`c10_finite_structure_toy.py`, `c10_finite_structure_output.txt`.

**Environment.** The toy script is deterministic Python 3.13 stdlib only
(no FLINT/Sage), total runtime **1.384 s** in the saved output
(Idea 10: 0.311 s; Idea 12: 0.057 s; Idea 14: 1.014 s).  All claims below are
verified by the exact toy runs recorded in `c10_finite_structure_output.txt`.

## Verdict at a glance

| Item | Mathematical status | Exact toy verification | Practical / complexity verdict |
| --- | --- | --- | --- |
| **10. Hankel auxiliary log matrix** | Verified exactly. $U_{ab}=\widehat g^{B^{a+b}}$ is identical in $R$ to $U_{a+b}$; specialization to a root mod an auxiliary prime commutes with this identity, so with one primitive root $w$ per auxiliary prime, $\alpha_{ab}=u_{a+b}$ is Hankel (displacement rank 2, dense rank can remain $d$). | All 837 nonzero $(g,h)$ pairs in $\mathbb F_7^\times,\mathbb F_{16}^\times,\mathbb F_{25}^\times$, for $d=2,3$ (1674 pairs), 4185 Hankel equations and 12864 digit-pair phase checks: zero failures. Synthetic controls $d=2,\ldots,6$: structured entries $2d-1$, random $d^2$; structured displacement rank 2, random rank $d$; structured dense rank $d$. | Preprocessing/storage only. Distinct parameters fall from $d^2$ to at most $2d-1$ (at $n=256,d=10$: $100\to19$; total paper bases $110\to29$). The reference `extension.lift_data` already computes $2d-1$ powers, but `Lift.u`/`bases()` and `logs_mod` re-expand/repeat $d^2$ entries. Structure is lost **before lattice enumeration**: nonuniform window widths column-scale the off-diagonal block, even uniform widths give a non-Hankel Gram matrix $F_0F_0^T$, and the first LLL size reduction mixes rows. NTT matvec is slower than dense $d^2$ for all tested $d\le128$ ($0.07\times$–$0.49\times$). **Stop as a leading-constant direction; keep preprocessing/storage dedup.** |
| **12. Rational reconstruction of lifted bases / CRT heights** | Formalized and verified on scalar prime and prime-power moduli: $a\equiv u/v\pmod M$ with $v$ a unit gives $a^e v^H\equiv u^e v^{H-e}$, and the homogenized scalar sum satisfies $N\equiv D Z\pmod M$ with $D=\prod v_i^{H_i}$ a unit. Extra phase: $\log(u_i)-\log(v_i)$ per base with one constant phase $w^C$; bases double unless trivial $v=1$ factors are skipped. | 2D Gauss lattice matches exhaustive on 210 unit residues ($M=7,9,11,16,25,27,49,101$). All unit reconstructions have unit denominators; 371 power-identity checks; exact homogenized sums at $M=7,16,25$; $p=1000003$ families save average $8$–$10$ bits/base vs positive lifts ($7.9$–$8.8$ vs signed), e.g. $192.8\to86.7$ bits for $h=2$. Controls: forced small numerator blows up height $49.5\times$; non-unit denominator $v=2$ at $M=16$ rejected; small bases save 0 bits while doubling bases. | Only a **constant-factor (~$1/2$) reduction of the base-norm term** in the favorable scalar case ($m=1$ prime field: $H$ halves). For extension degree $m\ge2$ the untouched shifted-reduction term $(m-1)E\log A_\nu$ dominates: at $n=256$ halving the base term saves only $19.7\%,12.3\%,8.9\%,4.9\%$ of $H$ for $m=2,3,4,7$. Extension-ring bases are vectors in $R$, not scalars in $\mathbb Z/q\mathbb Z$; a general common-denominator vector reconstruction has determinant $q^m$ and no $\sqrt q$ saving, so direct application stops for $m\ge2$. It does **not** avoid universal CRT heights. |
| **14. Subgroup order in character projectors** | Verified in the Galois ring $R$: if $\gcd(r,q)=1$, $g^r=1$ and $h^r=1$, then $r^{-1}\sum_{j=0}^{r-1}(\widehat g^i\widehat h^{-1})^j$ is exactly the indicator of $g^i=h$; the $1/(q-1)$ projector is the same indicator without any membership hypothesis. For promised $r=\operatorname{ord}(g)\mid q-1$, membership is $h^r=1$. | All 837 field pairs: 469 member pairs (7581 member $i$-tests, 0 failures, 0 pair-sum failures), 368 nonmember pairs (1974 $i$-tests; h^r\ne1$ holds and the unverified $r$-projector is nonzero in every case); full $1/(q-1)$ projector: 9555 $i$-tests, 0 failures. Common-exponent refinement: 178 triples, 1644 $i$-tests, 0 failures. Cyclic groups $C_N$ ($N=5,6,7,8,9,10,12,15,16$): 980 pairs, 647 members; 6757 member $i$-tests, 0 failures; full projector 7920 $i$-tests, 0 failures. | Promised-order theorem is clean. With $r=q^\delta$, digit dimension/box counts shrink ($d_r<d_q$ in the toy table), and the **leading** $X$-coefficient of the Hexagon bound scales by $\sqrt\delta$ while heights remain $q$-controlled only in polynomial factors. But without cheap order data the general algorithm fails the stopping rule: determining $r$ by a full-field Hexagon count over $M=q-1$ costs the original $\delta=1$ exponential bound, erasing the gain; factoring $q-1$ or generic order search is extra cost, and with factorization available Pohlig–Hellman/Pollard are far faster for small/practical subgroups. **Promised-order refinement only; not a general algorithmic improvement.** |

No claim here changes the Hexagon $L_q[1/2,2\sqrt6]$ exponent. There are **no**
$O(n^{1/3})$, ECDLP, or index-calculus claims.

---

## 0. Exact toy setup shared by all three audits

For each field $\mathbb F_q$ with $q=p^m$ and monic relation
$F(Y)=Y^m-\sum_{i<m}a_iY^i$ over $\mathbb F_p$, the script uses the Galois ring
$$
R=(\mathbb Z/q\mathbb Z)[Y]/(F),\qquad
\rho:R\to\mathbb F_q\quad\text{(reduce coefficients mod }p\text{)}.
$$
This is exactly `search.tex` lines 18–30. The fields and relations are
$$
\begin{array}{c|c|c|c}
\text{name}&p&m&F=Y^m-\sum a_iY^i\\ \hline
\mathbb F_7&7&1&Y\\
\mathbb F_{16}&2&4&Y^4-Y-1\\
\mathbb F_{25}&5&2&Y^2-3
\end{array}
\qquad q=p^m .
$$
For every nonzero $u\in\mathbb F_q$ the Teichmüller lift is
$\widehat u=V^q\in R$ (`search.tex` Lemma `lem:lift`), computed with $V$ the
canonical lift whose coefficients lie in $[0,p)$. The script verifies:
$\widehat{u}\widehat{v}=\widehat{uv}$ for all nonzero pairs (837 pairs across
the three fields), distinct Teichmüller units number $q-1$, and adding $p$ to a
nonzero coefficient before the $q$-th power gives the same lift
($15/15$ tests in $\mathbb F_{16}$, $24/24$ in $\mathbb F_{25}$; no second
coefficient lift exists for $m=1$).

The Hexagon digit parameters are
$n=\lceil\log_2 q\rceil$, $B=2^{\lceil n/d\rceil}$, and, when a range $R$ is
shortened, the official `cost.tex` digit formula is applied to
$\lceil\log_2 R\rceil$:
$$
d=\min\!\left(n,\left\lceil\sqrt{\frac{8n}{3\lceil\log_2 n\rceil}}\right\rceil\right),
\qquad B=2^{\lceil n/d\rceil},
\qquad E=d^2B^2+dB.
$$
The toy verifies the Hankel/log identities for $d=2,3$ in each of the three
fields, and separately uses the official $d$ formula for the digit-shrink and
cost tables.

---

## Part I — Idea 10: Hankel structure of lifted digit bases

### I.1 Definition and exact verification

From `search.tex` eqs. (eq:bases)–(eq:Z), the lifted bases are
$$
U_{ab}=[\widehat g^{B^{a+b}}]_R,\qquad
V_b=[(\widehat h^{-1})^{B^b}]_R
\qquad (0\le a,b<d).
$$
Because the right-hand element of $R$ depends only on $a+b$, it is immediate
that
$$
U_{a+1,b}=U_{a,b+1}=[\widehat g^{B^{a+b+1}}]_R
\quad (a,b<d-1).
$$
Equivalently $U_{ab}=U_{a+b}$ with $U_k=\widehat g^{B^k}$, $0\le k\le2d-2$.
The chain recurrence $U_{k+1}=U_k^B$ matches direct exponentiation
$\widehat g^{B^k}$ in $R$ (270 chain checks), and reduction satisfies
$\rho(U_k)=g^{B^k}$ in $\mathbb F_q$ (360 $\rho$-checks). The script also
checks $V_b=\widehat{h^{-1}}^{B^b}$ and the inverse identity in $R$.

At an auxiliary prime $r\ne p$ and a root $t_r$ of $F_\nu=F-\nu q$ modulo $r$
at which all bases are nonzero, specialization
$\operatorname{ev}_{t_r}:R\text{ representatives}\to\mathbb F_r$ is a ring
homomorphism on the chosen polynomial representative products; the $s$
evaluated bases admit discrete logarithms to the **same** primitive root $w$
of $\mathbb F_r^\times$ (just as in `fourier.tex` lines 3–12, which uses one
generator $w$ and one traversal of $\mathbb F_r^\times$ per retained prime).
Writing $u_k=\log_w U_k(t_r)$ and $\beta_b=\log_w V_b(t_r)$, the phase matrix is
$$
\alpha_{ab}=\log_w U_{ab}(t_r)=u_{a+b},
\qquad
P(x,y)=x^{\mathsf T}\alpha y+\beta^{\mathsf T}y .
$$
Thus $\alpha$ is a Hankel matrix (constant on anti-diagonals $a+b=k$). The
script tested this for every nonzero $g,h$ pair in all three fields and both
$d=2,3$:

| Field | $(g,h)$ pairs (per $d$) | Hankel equations $\alpha_{a+1,b}=\alpha_{a,b+1}$ | Failures | Chain / $\rho$ checks | Digit-pair phase checks (per field, both $d$) |
| --- | ---: | ---: | ---: | ---: | ---: |
| $\mathbb F_7$ | 36 | 36 + 144 = 180 | 0 | 36 / 48 | 320 |
| $\mathbb F_{16}$ | 225 | 225 + 900 = 1125 | 0 | 90 / 120 | 4352 |
| $\mathbb F_{25}$ | 576 | 576 + 2304 = 2880 | 0 | 144 / 192 | 8192 |
| **Total** | **837 per $d$, 1674 both** | **4185** | **0** | **270 / 360** | **12864** |

For a representative $(g,h)$ in each field, the script additionally checks the
full bilinear phase identity
$\prod_{a,b}U_{ab}(t_r)^{x_ay_b}\prod_bV_b(t_r)^{y_b}
=w^{x^{\mathsf T}\alpha y+\beta^{\mathsf T}y}\pmod r$
for **every** digit pair $x,y\in[0,B)^d$ (12864 checks, all passed). The
specialization tests use $\nu=0$ roots of $F$; for a general shift $F_\nu$ the
same identity $U_{ab}=U_{a+b}$ holds as an equality in $\mathbb Z[Y]/(F_\nu)$
modulo $q$ because the integer polynomial representatives of the Teichmüller
bases are unchanged, and only the chosen root $t_r$ and the usable prime set
change.

**Toy collision caveat (exact, not an error).** The bound "$2d-1$ distinct
entries" is an upper bound from $a+b\in\{0,\ldots,2d-2\}$, not a lower bound.
In tiny finite fields the powers $B^k$ can collide modulo $\operatorname{ord}(g)$:
e.g. in $\mathbb F_{16}$, $B=4$ and $4^2=16\equiv1\pmod{15}$, so $U_0=U_2=U_4$;
in $\mathbb F_{25}$ with $B=4$, $4^2=16$ and $4^3\equiv16\pmod{24}$. The
saved output records the exact histograms of distinct $U_k$ and distinct log
entries over all $g$ (e.g. for $\mathbb F_{25},d=3$ the distinct ring counts
are $\{1:3,2:9,3:12\}$; representative $g$ of order 24 has only 3 distinct
values among 9 matrix cells). The Hankel identities hold in every case; the
savings are at most $d^2\to2d-1$, and can be even larger when collisions occur.
For the synthetic controls with large order, the distinct count is exactly
$2d-1$.

### I.2 Quantified coefficient/storage savings

The paper writes $s=d^2+d$ bases (`search.tex` line 57). The distinct Upper
parameters are at most $2d-1$ ($U_k$), plus $d$ linear bases $V_b$:
$$
s_{\text{distinct}}\le (2d-1)+d=3d-1,\qquad
\text{matrix cells }d^2\longrightarrow2d-1.
$$
For Hexagon-like field sizes (official `cost.tex` digits):

| $n=\log_2q$ | $d$ | $B$ | matrix cells $d^2$ | $U$ parameters $2d-1$ | distinct bases $3d-1$ | paper $d^2+d$ | cell/param | paper/distinct |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 5 | 128 | 25 | 9 | 14 | 30 | 2.78× | 2.14× |
| 64 | 6 | 2048 | 36 | 11 | 17 | 42 | 3.27× | 2.47× |
| 128 | 7 | 524288 | 49 | 13 | 20 | 56 | 3.77× | 2.80× |
| 256 | 10 | 67108864 | 100 | 19 | 29 | 110 | 5.26× | 3.79× |
| 512 | 13 | 1099511627776 | 169 | 25 | 38 | 182 | 6.76× | 4.79× |
| 1024 | 17 | 2305843009213693952 | 289 | 33 | 50 | 306 | 8.76× | 6.12× |

**What the reference implementation already does.** `extension.py`
`lift_data` (line 68) computes only the $2d-1$ powers
`power(gg, base**i)` and builds `u[i][j] = u[i+j]`; so the expensive
Teichmüller exponentiation is already deduplicated there. However
`digit_arithmetic.py` `Lift.bases()` (line 37) flattens all $d^2+d$ entries,
`logs_mod` (line 50) performs $d^2$ dictionary lookups, `Lift.upper_bound`
(line 40) and `dlog.py` `lift_height` (line 221) loop over $d^2$ entries, and
the prime-field `lift_coefficients` in `digit_arithmetic.py` (line 55)
recomputes `pow(g, base**(i+j), p)` for every matrix cell. `positive_log_table`
in `dlog.py` deduplicates its `wanted` set automatically, so the number of
discrete-log table entries actually needed is $3d-1$ rather than $d^2+d$.
The independent savings are therefore **storage/bookkeeping of $U$ entries,
$2d-1$ logged values, and avoiding duplicate power/lookup work**; they are
polynomial preprocessing factors, not changes to the bilinear-sum cost.

**Non-Hankel/random controls.** For $d=2,\ldots,6$, 50 independent trials each
mod $L=1000003$:

| $d$ | Hankel distinct | random distinct | Hankel dense rank | random dense rank | Hankel disp. rank | random disp. rank | Hankel eq. failures / random satisfactions |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 3 | 4 | 2 | 2 | 2 | 2 | 0/50 ; 0/50 |
| 3 | 5 | 9 | 3 | 3 | 2 | 3 | 0/200 ; 0/200 |
| 4 | 7 | 16 | 4 | 4 | 2 | 4 | 0/450 ; 0/450 |
| 5 | 9 | 25 | 5 | 5 | 2 | 5 | 0/800 ; 0/800 |
| 6 | 11 | 36 | 6 | 6 | 2 | 6 | 0/1250 ; 0/1250 |

Here the displacement operator is $D=ZA-AZ^{\mathsf T}$ with $Z$ the
subdiagonal shift (`D` has rank at most 2 for Hankel $A$ because entries with
$i,j\ge1$ cancel). Note the Hankel matrices are still **full dense rank $d$**:
the low displacement rank, not rank deficiency, is the exploitable structure.
As a field-level control, 200 independent random log matrices at the same
auxiliary prime satisfy only accidental equations (F7 at $r=5$: 224/800 vs
structured 4/4; F16 at $r=7$: 150/800; F25 at $r=11$: 78/800), the larger
counts reflecting the tiny log modulus $r-1$.

### I.3 Where the structure disappears in the Hexagon pipeline

The identity $\alpha_{ab}=u_{a+b}$ lives in the **original digit coordinates**.
The Hexagon evaluator does not evaluate $P(x,y)$ by a matrix-vector product
over digit vectors; it feeds $\alpha$ into the Gaussian window/lattice machinery
of `fourier.tex` and `lattice.tex`. The exact rational toy tracks the first
transformations for $\mathbb F_{25}$, $d=3,B=4$, auxiliary $r=11$, root
$t=5$, $\kappa=r-1=10$, frequency $t=1$:

1. **Stage 0 — integer log matrix $\alpha$**: $\alpha_{ij}=u_{i+j}$. It is
   Hankel, adjacent equations fail $0/4$, displacement rank $2$, dense rank
   $3/3$ (distinct entries $3/9$ in this toy due to collisions).
2. **Stage 1 — frequency scaling and reduction mod 1**:
   $A_{ij}=[t u_{i+j}]_\kappa/\kappa$. This is still Hankel exactly
   ($0/4$ failures, displacement rank $2$): scalar multiplication and
   reduction modulo $\kappa$ act entrywise on the single sequence $u_k$.
3. **Stage 2 — lattice basis $F_0$**: In the row-basis convention of
   `theta_lattice.py` `geometry(matrix, widths)` (lines 247–271), the first
   $d$ rows are
   $$
   F_{0,i}=\bigl(e_i^{\mathsf T}S_x^{-1},\;-A_{i,*}S_y\bigr),
   $$
   and the last $d$ rows are $(0,S_y)$; this is the transpose convention of
   `lattice.tex` eq. (eq:theta), with $S_x,S_y$ diagonal width matrices. The
   off-diagonal block entry is $-A_{ij}s_{y,j}=-a_{i+j}s_{y,j}$. Its adjacent
   values on an anti-diagonal are equal only when $s_{y,j}=s_{y,j+1}$. In
   `windows.tex` and `continuous_prefix.py` each digit axis independently
   chooses a coarse scale $L_i$ or a fine scale $L_i2^{-j}$, so $S_y$ (and
   $S_x$) are **nonuniform**: in the toy with $s_y=(1,1/2,1/4)$ all $4/4$
   off-block Hankel equations fail and the off-block displacement rank is
   already full $3$ (generic rank $d$ for nonuniform diagonal scaling). With
   a uniform-width control $s_y=(1,1,1)$ the off-block is still a scalar
   multiple of the Hankel $A$ ($0/4$ failures), but the whole basis is merely
   block triangular, not a Hankel matrix.
4. **Stage 3 — Gram matrix $G=F_0F_0^{\mathsf T}$**: Even in the uniform-width
   control, the top-left block is $I+AA^{\mathsf T}$ (more generally 
   $S_x^{-2}+AS_y^2A^{\mathsf T}$), which is not Hankel. The whole Gram matrix
   is not Hankel in either the uniform or nonuniform case (distinct entries
   $11/36$ uniform, $15/36$ nonuniform). The Gram–Schmidt/HKZ input is dense.
5. **Stage 4 — exact rational LLL (first integer basis change)**: the recording
   shows 13 LLL events; the first event is a swap and the first nonzero
   size-reduction is row $1\leftarrow$ row $1-$row $0$. The final transform $E$
   has 6 nonzero off-diagonal entries out of 30, max $|E_{ij}|=1$, one row
   mixing more than one original row ($[1,0,0,1,0,0]$), and the top-right
   $3\times3$ block fails $2/4$ adjacent Hankel equations. At this point the
   reduced basis rows are arbitrary integer linear combinations of rows of
   $F_0$; HKZ recursion, projected suffixes and dualization
   (`lattice.tex` Lemma `lem:split`, `reduction.tex` Proposition `prop:hkz`)
   operate on these dense rational/unimodular objects. There is no preserved
   $2d-1$-parameter Hankel representation of the basis during enumeration.

**Structured matvec / convolution.** A Hankel matrix-vector product is a
polynomial convolution; the script verified exact modular convolution using an
NTT modulo $998244353$ against dense $d^2$ multiplication for $d=4..128$.
In pure Python the NTT is **slower than dense** over the whole tested range:

| $d$ | dense mults $d^2$ | NTT size / butterflies | dense $\mu$s | Hankel+conv $\mu$s | speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 16 | 16 / 96 | 3.80 | 57.07 | 0.07× |
| 8 | 64 | 32 / 240 | 5.83 | 74.74 | 0.08× |
| 16 | 256 | 64 / 576 | 18.40 | 144.73 | 0.13× |
| 32 | 1024 | 128 / 1344 | 61.68 | 291.23 | 0.21× |
| 64 | 4096 | 256 / 3072 | 226.72 | 655.95 | 0.35× |
| 128 | 16384 | 512 / 6912 | 900.10 | 1842.58 | 0.49× |

Asymptotically the NTT gives $O(d\log d)$ ring operations versus $O(d^2)$, but
(a) Hexagon's $d$ is $O(\sqrt{n/\log n})$ (at $n=256$, $d=10$; at $n=1024$,
$d=17$), squarely in the dense-favored small-$d$ regime; (b) the phase entries
are rational or live modulo composite $\kappa$ and involve coefficients of
size $O(\log\kappa)$; a single NTT prime is not enough for exact convolution
without CRT/sign recovery and reduction, adding log factors and coefficient
growth; and (c) the Hexagon evaluator does not perform a naked $\alpha y$
matvec per point. The lattice basis $F_0$ materializes $d^2$ rational entries
before HKZ anyway, and once LLL/HKZ transforms rows the matrix is dense.

### I.4 Full cost accounting and stopping rule (Idea 10)

- **Distinct coefficients**: $d^2\to2d-1$ for $U$, $d^2+d\to3d-1$ for all
  bases; storage/lookup savings as in I.2.
- **Base construction**: reference `extension.lift_data` is already at
  $2d-1$ powers; prime-field `lift_coefficients` is not (recomputes $d^2$
  pows) and can be deduplicated. This is polynomial preprocessing, negligible
  versus the per-box bilinear sums.
- **Phase evaluation**: $P(x,y)$ is still a dense bilinear form of rank up to
  $d$; the only structured speedup is convolution for a **single vector**
  matvec, which at realistic $d$ is slower than dense $d^2$ and requires exact
  modular convolution/coefficient growth handling. For multi-dimensional
  sums/windows one still uses the full theta/window machinery.
- **Lattice/Gram/HKZ**: structure is absent from $G=F_0F_0^{\mathsf T}$ even
  with uniform widths, and absent from $F_0$ itself with the nonuniform widths
  produced by `windows.tex`. HKZ/LLL/enumeration costs
  ($2^{O(D)}D^{D/2}\poly(n)$ per reduction, and the $2^{O(d)}$ node trees)
  dominate; see `reduction.tex` and `cost.tex`.
- **Stopping rule applied**: the Hankel representation disappears before
  lattice enumeration and does not alter the $2^{O(D)}X^{3D}$ bilinear-sum
  work or the `2√6 X` leading exponent. **Stop as a leading-constant
  direction.** Keep the verified storage/deduplication improvement ($2d-1$
  logged values and distinct bases) independently; reference `extension.py`
  can avoid flattening $U_{a+b}$ into $d^2$ entries for lookups and height
  bounds.

---

## Part II — Idea 12: Rational reconstruction of lifted bases and CRT heights

### II.1 Formalization in the scalar-base setting

Let $M$ be the coefficient modulus (a prime $p$ in the prime-field toy, or a
prime power $p^e$ in the prime-power controls). For a scalar base
$a\in(\mathbb Z/M\mathbb Z)^\times$, a reduced rational representative is a
pair $(u,v)$ with
$$
u\equiv a v\pmod M,\qquad v>0,\qquad \gcd(v,M)=1,\qquad
|u|,\ |v|\ \text{small}.
$$
The pair is obtained as a short vector of the rank-two lattice
$$
\mathcal L_{a,M}=\{(u,v)\in\mathbb Z^2:\ u-a v\equiv0\pmod M\}
=\mathbb Z(M,0)+\mathbb Z(a,1),
$$
via exact two-dimensional Gauss reduction (then short enumeration of nearby
combinations, with the signed trivial vector $(u,v)=(\langle a\rangle_M,1)$ as
fallback). The script verifies this lattice routine against exhaustive search
for all unit residues of $M=7,9,11,16,25,27,49,101$ (210 checks, identical
optimum height $\max(|u|,v)$).

**Homogenized power identity.** Let $H\ge e\ge0$. Since $u\equiv av\pmod M$ and
$v$ is a unit,
$$
a^e v^H \equiv (av)^e v^{H-e}\equiv u^e v^{H-e}\pmod M.
\tag{12.1}
$$
Equivalently $a^e\equiv v^{-H}u^e v^{H-e}\pmod M$: the denominator power is
$v^H$, and the complementary exponent $H-e\ge0$ needs no negative powers.

**Homogenized sum.** In the bilinear digit sum of `search.tex`,
$a_i^{e_i}$ with $e_i=\sum_{a,b}x_ay_b$ (for $U_{a+b}$) or $y_b$ (for $V_b$)
is replaced by $u_i^{e_i}v_i^{H_i-e_i}$ using **fixed cell bounds**
$H_{ab}=(B-1)^2$ and $H_b=B-1$ (or actual coordinate maxima for tightened
bounds). Construct
$$
N(Y)=\sum_{0\le i<U}\sum_{0\le j<M}
 \prod_{a,b}\Bigl(u_{a+b}^{\,e_{ab}}v_{a+b}^{\,H_{ab}-e_{ab}}\Bigr)
 \prod_b\Bigl(w_b^{y_b}t_b^{H_b-y_b}\Bigr),
\tag{12.2}
\]
where $u_k,v_k$ reconstruct the distinct base $a_k$, and $w_b,t_b$ reconstruct
the $V_b$. Let $D=\prod v_k^{H_k}\prod t_b^{H_b}\pmod M$ be the total
denominator (a unit). Termwise (12.1) gives
$$
N(Y)\equiv D\,Z(Y)\pmod M
\quad\text{in the coefficient ring/quotient, hence scalar coefficients.}
\tag{12.3}
$$
For prime fields $M=p=q$, CRT recovers the exact integer $N$ from its residues
mod auxiliary primes; then $H(U)\equiv -N D^{-1}\pmod p$ (using the paper's
$-H(U)$ sign convention for the unnormalized $M=q-1$ inner sum). For a general
extension ring $R$, the rational reconstruction of a **polynomial vector** base
is a separate multidimensional problem: requiring one common denominator for
$m$ coefficients modulo $q$ gives lattice determinant $q^m$ and typical height
$\approx q$ (no square-root gain), while coefficientwise rational
reconstruction couples coefficients under multiplication in $R$ and multiplies
denominator/bookkeeping costs. The exact scalar tests therefore certify the
prime-field/scalar-base family, not general $R$-bases.

**Extra phase contribution and Hankel preservation.** At an auxiliary prime
$\ell$ with primitive root $w'$ (rename to avoid collision with the $t_b$
denominator; in the script the single log table is used), taking discrete logs
of (12.2) gives
$$
P_{\rm rat}(x,y)
= \sum_{a,b}x_ay_b\bigl(\log u_{a+b}-\log v_{a+b}\bigr)
+ \sum_b y_b\bigl(\log w_b-\log t_b\bigr)+C,
\tag{12.4}
$$
$$
C=\sum_{a,b}H_{ab}\log v_{a+b}+\sum_bH_b\log t_b .
$$
The bilinear matrix is still **Hankel** with entries
$\alpha'_{ab}=\log u_{a+b}-\log v_{a+b}$; the linear vector is
$\beta'_b=\log w_b-\log t_b$; the only new term is the constant phase $C$.
Since $w'^{P_{\rm rat}}=w'^C\,w'^{\text{bilinear}}$, the box sum is the
original bilinear box sum multiplied by the single scalar $w'^C$ (equivalently
a shift of the residue table by $C\bmod(\ell-1)$), computable with one
modular exponentiation/scalar multiplication per box and prime. Thus the
Fourier/window/integration dimensions and the Hankel structure are unchanged;
only the number of scalar bases/log lookups roughly doubles
($3d-1\to6d-2$ distinct bases before skipping trivial $v=1$ factors), and one
constant box factor is added.

**Unit and bad-prime checks.**
- $v$ must be a unit modulo $M$: for prime $M$ this is $v\ne 0\bmod M$; for
  prime-power $M=p^e$ it is $p\nmid v$. A candidate congruence with
  nonunit $v$ must be rejected even if it has tiny height (see control below).
- Both $u$ and $v$ must be nonzero at the chosen auxiliary prime/root for
  logarithms to exist; primes dividing integer $u_i$ or $v_i$, or points where
  their evaluated polynomial vanishes, are bad and skipped. Replacing each
  base by two bases at most doubles the exclusion count in the supply estimate
  of `reconstruction.tex` (each nonzero coefficient/base still excludes at
  most $\log$ many primes), so the prime supply argument is unchanged up to
  constants. If the original base is a unit, then $u\equiv av\bmod M$ is also
  a unit modulo $M$, and $u=0$ cannot occur for a valid pair modulo prime
  power $p^e$ unless $a=0$ (not a unit base).
- The inverse $D^{-1}\bmod M$ exists exactly when all $v_i$ are units; the final
  multiplication by $D^{-1}$ is the compensating factor $v^{-H}$ of the idea.

**Combined powers.** Replacing a *combined power* $\prod_i a_i^{e_i}$ (or a
whole term) by a single rational representative $(u(x,y),v(x,y))$ can shrink
that one term's height to $\sqrt M$, but $u(x,y)$ and $v(x,y)$ are then
arbitrary functions of the digit vectors with no additive-linear discrete-log
factorization. The resulting box sum has no bilinear phase/Fourier
representation and degenerates to direct enumeration of $q^2$ terms. Only
per-base rational reconstruction preserves the bilinear character, at the cost
of doubling the base count and adding the constant phase $C$.

### II.2 Prime and prime-power toy verifications

**Small-modulus exhaustive table.** For $M=7,9,11,16,25,27,49$ the script
reconstructs every nonzero residue (units exhaustively; nonunits also checked
for representation with unit denominator), verifies $u\equiv av\pmod M$ and
$\gcd(v,M)=1$, and compares log heights $\log_2$ to positive lift $a$
(`search.tex` representative) and signed trivial lift $\langle a\rangle_M$:

| $M$ (type) | units | unit failures | nonunit represented | avg $\log_2 a$ | avg signed | avg $\log_2\max(|u|,v)$ | max height | avg bits saved vs pos | vs signed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 (prime) | 6 | 0/6 | — | 1.58 | 0.86 | 0.67 | 2 | 0.92 | 0.19 |
| 9 (prime-power) | 6 | 0/6 | 2/2 | 1.85 | 1.00 | 0.67 | 2 | 1.19 | 0.33 |
| 11 (prime) | 10 | 0/10 | — | 2.18 | 1.38 | 1.03 | 3 | 1.15 | 0.35 |
| 16 (prime-power) | 8 | 0/8 | 7/7 | 2.62 | 1.68 | 1.37 | 5 | 1.25 | 0.31 |
| 25 (prime-power) | 20 | 0/20 | 4/4 | 3.26 | 2.32 | 1.43 | 4 | 1.82 | 0.89 |
| 27 (prime-power) | 18 | 0/18 | 8/8 | 3.36 | 2.40 | 1.70 | 5 | 1.66 | 0.70 |
| 49 (prime-power) | 42 | 0/42 | 6/6 | 4.21 | 3.24 | 1.91 | 6 | 2.30 | 1.33 |

(Small $M$ gives only ~1–2 bits because of integer rounding; at cryptographic
sizes the leading term halves.)

**Power identity and exact homogenized scalar sums.** The script checks (12.1)
for all $a\in\{1,\ldots,M-1\}$, $H=6$, $e=0..6$ at $M=7,9,16,25$: 371 checks,
all passed. It then constructs exact integer sums (16 terms, $d=2$, base 2,
$4$ cell bases + $2$ $V$-bases) over the digit vectors $x,y\in\{0,1\}^2$ at
$M=7,16,25$:
$$
Z_{\rm exact}=\sum\prod a_i^{e_i},\qquad
N_{\rm exact}=\sum\prod u_i^{e_i}v_i^{H_i-e_i},
$$
verifies $N_{\rm exact}\equiv D\,Z_{\rm exact}\pmod M$ in all three cases
($M=7$: $Z=N=0\bmod7$, $D=1$; $M=16$: $Z=N=0\bmod16$, $D=3$; $M=25$:
$Z=9,N=22\bmod25$, $D=8$), and compares maximum term heights and exact CRT
sum-bound bits ($\lceil\log_2(2\sum|\text{term}|+1)\rceil$, the basic requirement
$P>2|\text{sample}|$ for signed CRT reconstruction):

| $M$ | max $|$term$|$ bits naive $\to$ rational | sum of $|$terms$|$ bits naive $\to$ rational | CRT modulus bits naive $\to$ rational |
| ---: | ---: | ---: | ---: |
| 11 | 10.32 $\to$ 7.75 | 11 $\to$ 10 | 12 $\to$ 11 |
| 16 | 12.68 $\to$ 10.14 | 13 $\to$ 12 | 14 $\to$ 13 |
| 25 | 12.00 $\to$ 9.00 | 13 $\to$ 10 | 14 $\to$ 11 |

**Controls where denominator blow-up offsets the gain.**

1. *Forced tiny numerator.* Minimizing only $|u|$ (not $\max(|u|,v)$) chooses
   $u=1$, $v=a^{-1}\bmod M$ and can explode the denominator:
   at $M=101,a=50$ the balanced pair is $(-1,2)$ (height 2) while forced
   $u=1$ gives $(1,99)$ (height 99, $49.5\times$ worse than balanced and
   $2.0\times$ worse than the original positive base); at $M=101,a=99$,
   balanced $(-2,1)$ height 2 vs forced $(1,50)$ height 50 ($25\times$ worse);
   at $M=9,a=8$, balanced $(-1,1)$ height 1 vs forced $(1,8)$ height 8.
2. *Non-unit denominator.* At $M=16,a=9$, the balanced valid pair is $(-5,3)$
   (height 5), while the non-unit candidate $(u,v)=(2,2)$ satisfies
   $u\equiv av\pmod{16}$ with height 2 but $\gcd(v,16)=2$: it must be
   rejected. This confirms the explicit unit check is essential in
   prime-power rings.
3. *Loose exponent box (denominator inflation).* At $M=1000003$,
   $a=653160$, balanced $(u,v)=(-404,839)$, suppose actual exponents satisfy
   $0\le e\le2$ but one uses the crude homogeneous bound $H=10$. Exact sums
   $\sum_{e=0}^2 a^e$ versus $\sum_{e=0}^2 u^e v^{H-e}$ give CRT bounds:
   naive 40 bits, tightened $H=2$ 22 bits, loose $H=10$ **99 bits** (59 bits
   worse than naive). The bound must be set to the actual exponent maximum
   over the domain; otherwise the $v^{H-e}$ factors inflate every low-exponent
   term and offset the numerator reduction.
4. *Small bases (no rational gain).* For synthetic bases
   $[2,3,5,7,11,13,17,19,23,29,31]$ modulo $1000003$, every optimal
   reconstruction is trivial $v=1$: saving 0 bits while naive doubling of
   bases/log lookups would add overhead. A hybrid must keep the original base
   whenever $v=1$ (or whenever the height gain is negligible).

### II.3 Favorable scalar families and realistic height accounting

**Actual Hexagon digit bases at $p=1000003$** ($m=1$, $q=p$, $n=20$,
official $d=4$, $B=32$, distinct $U$ parameters $2d-1=7$, $d=4$ $V$-bases,
total 11 bases; $p-1=2\cdot3\cdot166667$ avoids the Fermat-prime collapse
seen at $p=65537$, where $B=32$ has $32^4\equiv0$ on the order-$2^{16}$ part
and makes many bases trivial). Heights summed over all 11 bases:

| family | nontrivial $v>1$ / 11 | sum $\log_2$ positive | sum $\log_2$ signed | sum $\log_2$ rational | mean saving vs positive (bits/base) | mean saving vs signed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $h=2$ | 10 | 192.83 | 181.16 | 86.66 | 9.652 | 8.591 |
| $h=3$ | 10 | 186.18 | 179.26 | 87.53 | 8.968 | 8.340 |
| $h=5$ | 10 | 193.75 | 178.47 | 87.80 | 9.632 | 8.243 |
| $h=7$ | 10 | 191.94 | 179.38 | 82.48 | 9.951 | 8.809 |
| $h=12345$ | 10 | 194.11 | 175.60 | 88.59 | 9.593 | 7.910 |
| $h=p-1$ | 6 | 135.54 | 109.69 | 56.85 | 7.154 | 4.804 |

Synthetic families at $M=1000003$: near-square bases around $p/2$ go
$208.25\to85.30$ bits (saving $11.18$ bits/base, $11.18$ vs signed); random
residues go $203.64\to101.98$ (saving $9.24$ bits/base, $8.90$ vs signed);
the small-base family saves 0. In all actual families
$\max(\max(|u|,v)/a)=1.0$, i.e. the optimal balanced pair never exceeds the
original positive base in height (the signed trivial $v=1$ fallback ensures
this). Note the first few $U_k$ outputs are shared across $h$, so per-family
differences come from the $V_b$ bases.

**Realistic Hexagon coefficient bounds vs extension degree.** In
`reconstruction.tex` (eq. 35), the integer polynomial coefficient height is
$$
H=1+2n+E\lceil\log_2(mq)\rceil+K\lceil\log_2 A_\nu\rceil,\qquad K=(m-1)E,
\tag{12.5}
$$
with $A_\nu\le2R_0q$, $R_0=(E+1)(n+1)^{10}$, and $m$ the extension degree.
Rational scalar bases can at best replace the base-norm term
$E\lceil\log_2(mq)\rceil$ by roughly half of it (the shifted-reduction term
$K\lceil\log_2A_\nu\rceil$ is untouched, and $q$ remains the coefficient
modulus). At $n=256$, official $d=10$, $B=67108864$,
$E=450359963408138240$, $\lceil\log_2R_0\rceil=139$:

| extension degree $m$ | $\lceil\log_2(mq)\rceil$ | $\lceil\log_2A_\nu\rceil$ | naive $H$ | base term | halved base term | $H$ saving | saving if base term halved |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 256 | 396 | $1.1529215063\times10^{20}$ | $1.1529215063\times10^{20}$ | $5.7646075316\times10^{19}$ | **50.0%** | 50.0% |
| 2 | 257 | 396 | $2.9408505611\times10^{20}$ | $1.1574251060\times10^{20}$ | $5.7871255298\times10^{19}$ | 19.7% | 19.7% |
| 3 | 258 | 396 | $4.7287796158\times10^{20}$ | $1.1619287056\times10^{20}$ | $5.8096435280\times10^{19}$ | 12.3% | 12.3% |
| 4 | 258 | 396 | $6.5122050709\times10^{20}$ | $1.1619287056\times10^{20}$ | $5.8096435280\times10^{19}$ | 8.9% | 8.9% |
| 7 | 259 | 396 | $1.1866985036\times10^{21}$ | $1.1664323052\times10^{20}$ | $5.8321615261\times10^{19}$ | 4.9% | 4.9% |

Thus the "about half height" heuristic is real only for prime fields
($m=1$, where $K=0$ and the base term is the entire $E$-dependent height).
For $m\ge2$ the unchanged reduction-growth term dominates, and vector bases in
an extension ring do not admit a scalar square-root reconstruction without a
new multidimensional analysis. Even in the $m=1$ win, the savings are a
constant factor in the number of auxiliary primes/blocks, not a new exponent:
the CRT height remains $\Theta(E\log q)$ controlled by the universal bound,
and `cost.tex`'s $R_0^3+R_0^2\cdots$ time is already polynomial-dominated in
the prefactor.

### II.4 Phase overhead, stopping rule and verdict (Idea 12)

- **Overhead**: rational reconstruction preprocessing (one 2D Gauss reduction
  per distinct base, polynomial bit time, negligible); denominator power $D$
  and its inverse modulo $M$ (one modular exponentiation per base or product,
  cheap); doubling of distinct bases/log lookups in the worst case
  ($3d-1\to6d-2$; at $d=10$, $29\to58$), though nontrivial $v$ reduces this
  and $v=1$ should be skipped; one additional constant phase $w'^C$ multiply
  per box/prime (or one folded factor into the residue table); exclusion of
  additional bad auxiliary primes dividing $u_i$ or $v_i$ (at most doubles the
  excluded-prime count in the supply proof). The bilinear dimension $d$,
  boxes, Fourier frequencies, windows, theta lattice and integration are
  unchanged, and by (12.4) the phase matrix is still Hankel, so this composes
  with Idea 10.
- **Stopping rule applied**: for general extension rings ($m\ge2$) the
  realistic $H$ shrinks by only $1/m$ fraction while extending rational
  reconstruction to vector coefficients is multidimensional and unverified;
  the base-count/log/constant-phase overhead can offset it -> **stop for
  general Hexagon extensions**. For prime fields ($m=1$) the base term halves
  and the constant phase/base lookup overhead is small compared with halving
  CRT height/primes; retain only as an optional constant-factor
  preprocessing variant for favorable scalar-base families, with a hybrid
  fallback $(a,1)$ per base (and skip $v=1$ factors) and tightened exponent
  bounds $H$ (control 3 shows loose $H$ makes it worse). It **does not avoid
  universal CRT heights**; it changes only their constant in the favorable
  scalar case.

---

## Part III — Idea 14: Subgroup order in character projectors

### III.1 Promised-order theorem and full-field comparison

Let $q=p^m$, $M=q-1$, $R=(\mathbb Z/q\mathbb Z)[Y]/(F)$ be the Hexagon Galois
ring, and $\widehat{\cdot}:\mathbb F_q^\times\to R^\times$ the Teichmüller
section (`search.tex` Lemma `lem:lift`). For $u\ne1$, $\widehat u-1$ is a unit
of $R$: its reduction modulo the maximal ideal $pR$ is $u-1\ne0$, and $R$ is
local with residue field $\mathbb F_q$. Also $\widehat y^{M}=1$ for all
$y\in\mathbb F_q^\times$, and the order of $\widehat y$ equals
$\operatorname{ord}(y)$.

**Theorem (promised order).** Let $r=\operatorname{ord}(g)\mid M=q-1$ (or more
generally let $\gcd(r,q)=1$ and $g^r=1$, e.g. $r$ any divisor of $M$ that is
a multiple of $\operatorname{ord}(g)$). Assume additionally $h^r=1$. Then in
$R$, for every integer $i$,
$$
\frac1r\sum_{j=0}^{r-1}\bigl(\widehat g^{\,i}\widehat h^{-1}\bigr)^j
=
\begin{cases}
1,& g^i=h,\\
0,& g^i\ne h,
\end{cases}
\tag{14.1}
$$
where $1/r$ denotes the inverse of $r$ modulo $q$ (exists since
$\gcd(r,q)=1$). Consequently the restricted count satisfies
$$
Z_r:=\sum_{0\le i<U}\sum_{0\le j<r}
\prod_{a,b}U_{ab}^{x_ay_b}\prod_bV_b^{y_b}
\;\equiv\; r\,H(U)\cdot1\pmod q,
\qquad
H(U)\equiv r^{-1}Z_r\pmod q,
\tag{14.2}
$$
and the exponent search may be restricted to $0\le i<r$.

*Proof.* Put $y=g^ih^{-1}$ and $\widehat y=\widehat g^i\widehat h^{-1}$.
Since $g^r=h^r=1$, $y^r=1$, so $\widehat y^r=\widehat{y^r}=1$. If $y=1$, the
sum is $r\cdot1$. If $y\ne1$, then $\widehat y-1$ is a unit in $R$ and
$$
(\widehat y-1)\sum_{j=0}^{r-1}\widehat y^j=\widehat y^r-1=0,
$$
so the sum is $0$ in $R$. Multiplying by $r^{-1}$ proves (14.1). The identity
(14.2) is the expansion of each factor through the digit bases exactly as in
`search.tex` eq. (eq:Z), with $j$ now ranging over $0\le j<r$ instead of
$0\le j<M$; since $r\mid q-1$ (or $\gcd(r,q)=1$), $r^{-1}\bmod q$ exists.
If a solution $x$ exists, its representative with $0\le x<\operatorname{ord}(g)\le r$
lies in the search range, so the least solution is recovered by prefix
bisection on $H(U)$. $\square$

**Corollary (promised exact order).** If $r=\operatorname{ord}(g)$ is
promised with $r\mid q-1$, then for $h\in\mathbb F_q^\times$:
$$
h\in\langle g\rangle \iff h^r=1.
$$
The implication from left to right is immediate; conversely, the set of roots
of $X^r=1$ in the cyclic group $\mathbb F_q^\times$ has size $\gcd(r,q-1)=r$
and contains the $r$-element subgroup $\langle g\rangle$, hence equals it. So
verification is one exponentiation $h^r$ (and $g^r=1$ if not promised), and a
failed check rejects a nonmember immediately.

**Important nonmember control and no-membership-check warning.** For
$h$ with $h^r\ne1$, the sum in (14.1) is **not** zero: for $y=g^ih^{-1}$ we
have $y^r=g^{ir}h^{-r}=h^{-r}\ne1$, so the geometric sum is nonzero in general
(and $\widehat y-1$ remains a unit because $y\ne1$ if $h$ is nonmember). The
toy tests show this explicitly: in all 368 field nonmember pairs (and all 333
cyclic-group nonmember pairs), every nonmember $i$-test gives a nonzero
restricted value. Thus the restricted formula must only be used after
verifying $h^r=1$ (and rejecting when it fails), or with the full $M=q-1$
projector. The **common-exponent refinement** above does hold even for
nonmembers when $g^R=h^R=1$: if $R$ is a multiple of $\operatorname{ord}(g)$
with $\gcd(R,q)=1$ and $h^R=1$ (e.g. $h$ lies in the order-$R$ subgroup
outside $\langle g\rangle$), then $y^R=1$ for all $i$, so (14.1) with $R$ is
still the exact equality indicator; the toy verifies this for proper multiples
$R\mid M$ ($178$ triples, $1644$ $i$-tests, zero failures). This shows the
projector theorem itself needs only a common verified annihilating exponent
with $\gcd(R,q)=1$, whereas the *membership shortcut* $h^r=1\iff h\in\langle g\rangle$
needs the exact order promise $r=\operatorname{ord}(g)$ (or a subgroup-unique
argument).

**Comparison with the full $1/(q-1)$ projector.** With $M=q-1$, for every
$i$ and every $h$ (member or not), $y=g^ih^{-1}$ has $y^M=1$; if $y=1$ the
normalized sum is $1$, else $0$ because $\widehat y^M=1$ and $\widehat y-1$
is a unit. In $R$ the paper's unnormalized inner sum gives
$\sum_{j=0}^{M-1}\widehat y^j=M\cdot1=-1\pmod q$ if $g^i=h$ and $0$ otherwise;
hence the paper's count $Z\equiv -H(U)\pmod q$. The restricted $r$ sum gives
$+rH(U)$, so the final normalization changes from negation to multiplication
by $r^{-1}$ (a sign/bookkeeping caveat). The full projector needs no order or
membership check and works for all nonmembers, at the cost of the full
$M$-length sum and full exponent search; the restricted one saves only when
$r<M$ is known/verified cheaply. In the toy, the full $1/(q-1)$ projector
passed all $9555$ field $i$-tests and all $7920$ cyclic-group $i$-tests with
zero failures, including every nonmember.

### III.2 Exhaustive tests: proper subgroups and cyclic groups

The script exhausts all nonzero $g,h$ in $\mathbb F_7^\times,\mathbb F_{16}^\times,
\mathbb F_{25}^\times$ (using exact $R$ arithmetic, not reductions mod $p$),
computes $r=\operatorname{ord}(g)$, checks membership both by enumeration and
by $h^r=1$, and evaluates the restricted and full projectors for every
$0\le i<r$:

| Field | $q$ | $M$ | order histogram | pairs | member pairs | nonmember pairs | member restricted $i$-tests / fails | nonmember restricted nonzero $i$-tests / pairs | full $1/(q-1)$ $i$-tests / fails |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $\mathbb F_7$ | 7 | 6 | $\{1{:}1,2{:}1,3{:}2,6{:}2\}$ | 36 | 21 | 15 | 95 / 0 | 31 / 15 of 15 | 126 / 0 |
| $\mathbb F_{16}$ | 16 | 15 | $\{1{:}1,3{:}2,5{:}4,15{:}8\}$ | 225 | 147 | 78 | 1919 / 0 | 286 / 78 of 78 | 2205 / 0 |
| $\mathbb F_{25}$ | 25 | 24 | $\{1{:}1,2{:}1,3{:}2,4{:}2,6{:}2,8{:}4,12{:}4,24{:}8\}$ | 576 | 301 | 275 | 5567 / 0 | 1657 / 275 of 275 | 7224 / 0 |
| **Total** | | | | **837** | **469** | **368** | **7581 / 0** | **1974 / 368 of 368** | **9555 / 0** |

All 837 membership checks pass ($h^r=1$ iff member; 0 mismatches). For
members, restricted pair-sums over $i<r$ equal $1$ (0 pair-sum failures).
Nonmember pairs all have $h^r\ne1$, and all 1974 nonmember $i$-tests give
nonzero restricted values (expected failure of the unverified formula).
Proper-subgroup counts (elements $g$ of order $r<M$, member/nonmember pairs):

- $\mathbb F_7$: $r=1$ (1, 1/5), $r=2$ (1, 2/4), $r=3$ (2, 6/6).
- $\mathbb F_{16}$: $r=1$ (1, 1/14), $r=3$ (2, 6/24), $r=5$ (4, 20/40).
- $\mathbb F_{25}$: $r=1$ (1, 1/23), $r=2$ (1, 2/22), $r=3$ (2, 6/42),
  $r=4$ (2, 8/40), $r=6$ (2, 12/36), $r=8$ (4, 32/64), $r=12$ (4, 48/48).

The common-exponent proper-multiple control covers $178$ $(g,R,h)$ triples
(F7: 5 triples, 3 nonmember pairs, 13 $i$-tests; F16: 8 triples, 6 nonmember
pairs, 34 $i$-tests; F25: 165 triples, 111 nonmember pairs, 1597 $i$-tests),
all zero failures.

**Cyclic groups.** To cover composite/prime-power cyclic orders beyond field
multiplicative groups, the script embeds $C_N$ into $\mathbb F_\ell^\times$
for a small prime $\ell\equiv1\pmod N$ (finding $\ell$ and a primitive root),
exhausts all $g,h\in C_N$ and $0\le i<\operatorname{ord}(g)$:

| $N$ | $\ell$ | pairs | members | nonmembers | member restricted $i$-tests / fails | nonmember restricted nonzero / total | full $i$-tests / fails |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 11 | 25 | 21 | 4 | 105 / 0 | 4 / 4 | 105 / 0 |
| 6 | 7 | 36 | 21 | 15 | 126 / 0 | 31 / 31 | 126 / 0 |
| 7 | 29 | 49 | 43 | 6 | 301 / 0 | 6 / 6 | 301 / 0 |
| 8 | 17 | 64 | 43 | 21 | 344 / 0 | 51 / 51 | 344 / 0 |
| 9 | 19 | 81 | 61 | 20 | 549 / 0 | 44 / 44 | 549 / 0 |
| 10 | 11 | 100 | 63 | 37 | 630 / 0 | 125 / 125 | 630 / 0 |
| 12 | 13 | 144 | 77 | 67 | 924 / 0 | 221 / 221 | 924 / 0 |
| 15 | 31 | 225 | 147 | 78 | 2205 / 0 | 286 / 286 | 2205 / 0 |
| 16 | 17 | 256 | 171 | 85 | 2736 / 0 | 395 / 395 | 2736 / 0 |
| **Total** | | **980** | **647** | **333** | **6757 / 0** | **1163 / 1163** | **7920 / 0** |

These counts match the cyclic-group pair/member totals of the earlier C10
moment audit ($980$ pairs, $647$ members, $333$ nonmembers). All member
tests and full-projector tests pass; every nonmember restricted test is
nonzero, again confirming that $h^r=1$ verification is not optional.

### III.3 Digit-domain shrink and promised $r=q^\delta$ scaling

If the exponent search is restricted to $0\le i<U\le r$ and the projector sum
to $0\le j<r$, the digit ranges $i,j<r$ can use the official `cost.tex`
digit choice for range $r$: $n_r=\lceil\log_2 r\rceil$,
$d_r=\min(n_r,\lceil\sqrt{8n_r/(3\lceil\log_2n_r\rceil)}\rceil)$,
$B_r=2^{\lceil n_r/d_r\rceil}$. Then the prefix boxes have dimension
$D_r=2d_r$, at most $d_r^2$ boxes instead of $d_q^2$, and
$E_r=d_r^2B_r^2+d_rB_r$ in the height bound. Toy examples (all proper
subgroup orders):

| field ($q$) | $r$ | $d_q,B_q,D_q$, $d_q^2$ | $d_r,B_r,D_r$ | $d_r/d_q$ | box-pair ratio $(d_r/d_q)^2$ | $B_r/B_q$ |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| F7 (7) | 2 | 2,4,4; 4 | 1,2,2 | 0.500 | 0.250 | 0.500 |
| F7 (7) | 3 | 2,4,4; 4 | 2,2,4 | 1.000 | 1.000 | 0.500 |
| F16 (16) | 3 | 3,4,6; 9 | 2,2,4 | 0.667 | 0.444 | 0.500 |
| F16 (16) | 5 | 3,4,6; 9 | 2,4,4 | 0.667 | 0.444 | 1.000 |
| F25 (25) | 2 | 3,4,6; 9 | 1,2,2 | 0.333 | 0.111 | 0.500 |
| F25 (25) | 3 | 3,4,6; 9 | 2,2,4 | 0.667 | 0.444 | 0.500 |
| F25 (25) | 4 | 3,4,6; 9 | 2,2,4 | 0.667 | 0.444 | 0.500 |
| F25 (25) | 6 | 3,4,6; 9 | 2,4,4 | 0.667 | 0.444 | 1.000 |
| F25 (25) | 8 | 3,4,6; 9 | 2,4,4 | 0.667 | 0.444 | 1.000 |
| F25 (25) | 12 | 3,4,6; 9 | 3,4,6 | 1.000 | 1.000 | 1.000 |

(Using `official_digits(r)` with the direct small-$r$ fallback; for $r=3$,
$n_r=2,d_r=2$, etc.) The asymptotic promised scaling stated in Idea 14 is
correct in leading order: if $r=q^\delta$, then
$n_r\sim\delta n$, $d_r\sim c\sqrt{\delta n/\log n}$ (up to lower-order
ceiling differences), and
$\sqrt{\log r\log\log r}\sim\sqrt\delta\sqrt{\log q\log\log q}$.
In the Hexagon cost formula, replace $d,E,X$ by $d_r,E_r,X_r$:
$$
d_r\approx\sqrt\delta\,d_q,\qquad
\log_2E_r=\frac2c X_r+O(\log n)
=\frac2c\sqrt\delta\,X+O(\log n).
\tag{14.3}
$$
The leading exponent coefficient in $X$ scales by $\sqrt\delta$; equivalently
the conditional bound has the same $L_r[1/2,2\sqrt6]$ form in $r$ up to
polynomial factors.

**But CRT heights remain $q$-controlled.** The ring $R$ still has
characteristic $q$, coefficients $[0,q)$, field degree $m$, shifted relation
$F_\nu=F-\nu q$ with $A_\nu\asymp R_0q$, and the final CRT recovers the count
modulo $q$ (not modulo $r$). Adapting (12.5) with $E_r$ gives
$$
H_r=1+2n+E_r\lceil\log_2(mq)\rceil+(m-1)E_r\lceil\log_2A_\nu\rceil
\tag{14.4}
$$
(where $n=\lceil\log_2q\rceil$, $\lceil\log_2(mq)\rceil\ge n$, and
$\lceil\log_2A_\nu\rceil\ge n$). Therefore $H_r$ contains an extra linear
factor $n/\log r=1/\delta$ relative to a field of size $r$, and the number of
retained auxiliary primes $H_r/\log_2 r$ has the same factor. This is
polynomial in $n$ and does not change the leading exponential constant
$\sqrt\delta$, but it is a real constant-factor overhead and part of why
small $\delta$ or moderate $n$ may not beat direct methods. Also the digit
base construction, lifting, arithmetic field operations, and output
verification all happen in $\mathbb F_q$/$R$ of size $q$, unchanged by the
smaller subgroup order. If one wanted heights purely controlled by $r$, one
would need a different ring of characteristic $\approx r$ compatible with the
count identity, which is not part of the official Hexagon construction.

### III.4 Cost accounting: order data, membership, comparisons, stopping rule

**Promised-order theorem vs general algorithm.** These are distinct:

1. *Promised-order/verified-exponent theorem.* If $r$ is given with
   $\gcd(r,q)=1$ and $g^r=1$ (e.g. promised $r=\operatorname{ord}(g)\mid q-1$),
   checking $g^r=1$ and $h^r=1$ costs $O(\log r)$ field multiplications each
   via square-and-multiply. Then (14.1)–(14.2) hold and the exponent domain is
   $0\le i<r$; if $r=\operatorname{ord}(g)$, $h^r=1$ is also the exact
   membership shortcut (failure rejects nonmember). The verification of
   *exactness* of $r$ from an untrusted promise, if required, needs the
   factorization of $r$ and tests $g^{r/\ell}\ne1$ for each prime $\ell\mid r$
   (cheap $O(\omega(r)\log r)$ field multiplications once the factorization of
   $r$ is given), but **not** a factorization of all of $q-1$. As noted, the
   common-exponent theorem does not even need exactness once $g^r=h^r=1$.
   Output verification $\operatorname{pow}(g,x,q)=h$ and the exact count
   extraction are $O(\log r)$ operations plus the usual scalar comparison.
2. *General algorithm.* To use the small $r$, one must obtain it. Without
   external data, exact order determination requires either factoring $q-1$
   (then repeated exponent tests to strip prime factors of $M$ from
   $\operatorname{ord}(g)$) or a generic order-finding procedure. Factoring
   $q-1$ is not known in polynomial deterministic time and is explicitly
   avoided by Hexagon (`introduction.tex` lines 91–94 and the no-factorization
   claims). Generic BSGS/order search up to the subgroup costs
   $\Theta(\sqrt r)$ group operations (and often comparable memory), or
   rather $\sqrt M$ if the order could be as large as $M$ before discovery;
   Pollard/order methods are randomized expected-cost and can require
   repeated work/factor handling. Alternatively, Hexagon itself can evaluate
   the full-range count at $h=1$ over $M=q-1$ to get $c=H(M)=M/r$ and hence
   $r=M/c$ in one query, but that query uses the full-field digit range
   $E_q$ (i.e. $\delta=1$): it already pays the original $2\sqrt6 X$
   exponential cost. After that, the promised-order solve adds a second cost
   $\sim 2\sqrt6\sqrt\delta X$; the total is dominated by the full-field query,
   so there is no leading-exponent saving. This is exactly the stopping-rule
   failure: if determining the order already incurs the original full-field
   cost, the improvement is not a general algorithmic improvement.
3. *Comparison with Pohlig–Hellman and Pollard for the same subgroup.*
   - Pohlig–Hellman with known factorization $r=\prod p_i^{e_i}$ solves the
     DLP in $O(\sum_i e_i(\sqrt{p_i}+\log p_i))$ group operations (with
     BSGS inside factors), polynomial in $\log r$ when $r$ is smooth; it
     needs the factorization of $r$ (often available if one already knows
     $r$ to exploit this idea) and memory for BSGS tables.
   - Pollard rho/lambda solves DLP in a subgroup of order $r$ in expected
     $O(\sqrt r)$ group operations with $O(1)$ group-element memory,
     randomized and without requiring the factorization of $r$.
   - Hexagon restricted to promised order $r$ is deterministic and
     subexponential in $r$ with leading $\log$-time $2\sqrt6 X_r$ (plus the
     $q$-controlled polynomial factors of III.3); asymptotically
     $L_r[1/2,2\sqrt6]$ is smaller than $r^{1/2}=\exp(\frac12\ln r)$ for
     sufficiently large $r$. For all toy and practical small/moderate
     subgroups, PH/Pollard are dramatically faster: at $r\le24$, PH uses at
     most $\sim\sqrt{7}$ group steps and Pollard $\sim\sqrt r\le4.9$; in
     the toy cost table at $q=25,r=12$, PH $\sqrt{p_{\max}}=\sqrt3\approx1.73$
     and Pollard $\sqrt{12}\approx3.46$ whereas the restricted Hexagon
     $E$-scale ratio is $<1$ only in the leading exponent sense and its
     actual preprocessing/CRT constants are enormous. For prime-order
     $r$ of cryptographic size, PH is $O(\sqrt r)$ (essentially Pollard
     scale) while Hexagon is subexponential but still far from practical
     parameter sizes; no claim is made about ECDLP or $O(n^{1/3})$ methods.
   - If $r$ is smooth and its factorization is already known, PH's
     polynomial-in-$\log r$ (or small-prime-factor) cost is far below
     Hexagon's; the Hexagon restricted refinement matters only for worst-case
     deterministic guarantees on large prime-order subgroups with trusted
     order data, not for ordinary practical DLP.

**Stopping rule applied.** As a general improvement, stop: establishing
$\operatorname{ord}(g)$ without extra factorization/data costs at least generic
order-finding work or the original full-field Hexagon count, and with
factorization data PH/Pollard are cheaper for practical/small subgroups.
Retain the **promised-order theorem** as a clean conditional refinement: it
is mathematically valid, improves the digit/box domains and the leading
$X$-coefficient by $\sqrt{\log r/\log q}$, and rigorously accounts for the
q-controlled CRT heights and verification costs. It should be presented as a
conditional reduction "given verified order data / common annihilating
exponent", not as a general faster DLP algorithm.

---

## Part IV — Consolidated accounting, caveats, stopping rules, and exact test summary

### IV.1 Full cost accounting summary

- **Idea 10.** Savings: distinct $U$ coefficients $d^2\to\le2d-1$, total
  bases $d^2+d\to3d-1$, log lookups/storage reduced; construction chain
  $U_{k+1}=U_k^B$ avoids duplicate exponentiation (reference
  `extension.lift_data` already $2d-1$; prime-field `lift_coefficients` does
  not). Costs/negative findings: phase matvec convolution needs exact modular
  convolution/CRT and is slower than dense $d^2$ for $d\le128$; window widths
  make $F_0$'s off-block non-Hankel; Gram $F_0F_0^{\mathsf T}$ is non-Hankel
  even for uniform widths; LLL/HKZ unimodular transformations mix rows and
  destroy any structured representation. Enumeration/theta costs
  $2^{O(d)}X^{3d}$ and `reduction.tex` HKZ costs dominate. **Stop as a
  leading-constant direction; retain preprocessing/storage dedup.**
- **Idea 12.** Costs: 2D Gauss reconstruction per base (polynomial, cheap);
  denominator power and inverse; doubling distinct bases/log lookups
  ($3d-1\to\le6d-2$, hybrid skips $v=1$); one constant phase $w'^C$ per
  box/prime; unit checks ($\gcd(v,M)=1$) and extra bad-prime exclusions
  ($u_i,v_i$ roots/divisors); tight exponent bounds are mandatory (loose box
  bound control worsens by 59 bits). Savings: base-norm term of height
  halves in the favorable scalar case; at $n=256$ $H$ saving $50\%$ for
  $m=1$, $19.7\%$ for $m=2$, $12.3\%$ for $m=3$, $8.9\%$ for $m=4$,
  $4.9\%$ for $m=7$; number of auxiliary primes/blocks falls by the same
  constant factor. Does **not** avoid universal CRT heights. **Stop for
  general extension rings; retain optional constant-factor prime-field hybrid.**
- **Idea 14.** Promised order $r$: verification/membership/output check each
  $O(\log r)$ field multiplications; smaller digits $d_r,B_r$ reduce boxes
  $d_r^2\to$, dimension $D_r$, $E_r$; leading $X$-coefficient scales by
  $\sqrt{\log r/\log q}$; CRT heights $H_r$ still contain
  $E_r\lceil\log_2(mq)\rceil$ and $(m-1)E_r\lceil\log_2A_\nu\rceil$ with
  $q$-linear factors ($n/\log r$); arithmetic until final reconstruction
  stays in $\mathbb F_q/R$; output verification extra $O(\log r)$.
  General algorithm: order determination costs factorization of $q-1$ or
  generic order search, or a full-range Hexagon query with budget $E_q$
  (leading $\delta=1$), wiping out the improvement. PH/Pollard comparisons:
  toy subgroup costs $\sqrt r$/$ \sqrt{p_{\max}}$ are tiny; with known
  factorization PH is often polynomial/far faster; Pollard expected
  $O(\sqrt r)$; promised Hexagon is deterministic $L_r[1/2,2\sqrt6]$ only
  in the leading exponent. **Stop as general algorithm; retain
  promised-order/common-exponent theorem.**

### IV.2 Errors, caveats, and exact test counts

- **Toy table collisions.** In small fields, $B^k$ can collide modulo
  $\operatorname{ord}(g)$ (F16/F25 examples in I.1), so actual distinct $U_k$
  counts can be below $2d-1$; Hankel equality still holds and $2d-1$ is only
  an upper bound. Field-level random controls at tiny auxiliary primes have
  expected accidental equalities (small $\kappa$); the large-modulus synthetic
  control isolates the structure cleanly.
- **Specialization roots.** Tests use $\nu=0$ roots of $F$ modulo the first
  usable prime where all bases are nonzero; the identity $U_{ab}=U_{a+b}$ is
  polynomial-exact, so shift/root choices do not affect $\alpha_{ab}=u_{a+b}$
  provided the same primitive root is used at each prime.
- **Rational reconstruction.** Only scalar bases are certified in the
  prime-field/prime-power setting; extension-ring vector bases are not
  scalar-reconstructible with a $\sqrt q$ height gain. `rational_reconstruct`
  for $M>5000$ uses exact 2D Gauss reduction plus local short enumeration;
  agreement with exhaustive search was checked on 210 unit residues for
  $M\in\{7,9,11,16,25,27,49,101\}$. Non-unit denominators are rejected even
  when they satisfy the congruence with small height. Loose exponent bounds
  can make homogenization worse than the naive sum (explicit control).
- **Character projectors.** Exact arithmetic is in the Galois ring $R$
  characteristic $q$, not just modulo $p$; this avoids the characteristic-$p$
  count-wrap issue of `search.tex`. The restricted formula must be guarded by
  $h^r=1$ (all nonmember field/cyclic tests confirm nonzero garbage otherwise).
  The promised-order theorem is separated from general order computation.
  Full-projector tests use all $i<r$ for each $(g,h)$ pair; for $r=1$ the
  loop is vacuous but handled directly (member $h=1$ yields 1, nonmembers
  yield 0 when restricted only if $h^1=1$; at $i=0$, $g^0=h$ iff $h=1$; full
  projector handles all $h$).
- **Determinism/runtime.** Script uses fixed seeds (`20261216`, `777+q`,
  `991`, `42+M`, `5+i`) for all random controls; no system randomness; only
  stdlib; runtime 1.384 s (<2 min requirement). Output includes exact counts
  and per-section runtimes.
- **Test-count ledger (all zero failures except noted expected nonzero
  nonmember controls):**
  - Idea 10: 837 Teich multiplicativity pairs; 270 chain and 360 $\rho$
    checks; 225 Hankel equations in $R$; 4185 $\alpha$-equations; 12864
    digit-pair phase checks; 1674 specialized $(g,h)$ pairs; 50 trials each
    $d=2..6$ synthetic controls (random rank/equations); 200 random log
    matrices per field; one exact rational pipeline with LLL; NTT exactness
    $d=4..128$.
  - Idea 12: 210 lattice-vs-exhaustive checks; exhaustive tables for 7
    moduli; 371 power-identity checks; 3 exact scalar sums (16 terms each);
    exact height/CRT tables for $M=11,16,25$; one exponent-box control;
    11-base scalar families for six $h$ at $p=1000003$ plus three synthetic
    families; controls for forced numerator, non-unit denominator, small
    bases.
  - Idea 14: 837 membership checks (469 members, 368 nonmembers); 7581
    member restricted $i$-tests (0 fails) and 1974 nonmember restricted
    nonzero controls; 9555 full-projector $i$-tests (0 fails); 178
    common-exponent proper-multiple triples / 1644 $i$-tests (0 fails); 980
    cyclic pairs / 647 members / 6757 member restricted $i$-tests (0 fails) /
    1163 nonmember restricted nonzero controls; 7920 full cyclic-projector
    $i$-tests (0 fails).

### IV.3 Final recommendations

1. **Idea 10**: Keep the verified deduplication of $U_{a+b}$ in
   preprocessing, log lookup, and height bounds (use $2d-1$ distinct $U$
   parameters and $3d-1$ distinct bases; the reference `extension.py` already
   computes $2d-1$ powers, so propagate that through `Lift` and log lookups).
   Do not pursue structured HKZ/lattice enumeration: the structure is lost
   before Gram/HKZ, and structured matvec convolution is not competitive at
   Hexagon's $d$. Verified storage/preprocessing improvement only.
2. **Idea 12**: In prime fields with favorable scalar bases, optional
   rational reconstruction with homogeneous per-base factors, tightened
   exponent maxima, unit checks, bad-prime filtering, and trivial-$v=1$
   fallback can halve the CRT height base term (constant factor); it never
   removes universal CRT dependence and is dominated by the reduction-growth
   term in extensions $m\ge2$. Stop as a general improvement.
3. **Idea 14**: State and retain the promised-order/common-exponent
   projector theorem with the exact $h^r=1$ guard, nonmember counterexample, and
   the $q$-controlled height accounting. Do not claim a general algorithm:
   determining the order incurs the full-field/generic-order cost, and
   Pohlig–Hellman/Pollard beat it for practical/toy subgroups. The
   promised-order refinement merely scales the leading Hexagon exponent
   coefficient by $\sqrt{\log r/\log q}$ under verified order data.
