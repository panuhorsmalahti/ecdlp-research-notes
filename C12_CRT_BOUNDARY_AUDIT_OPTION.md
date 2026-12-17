# C12_CRT_BOUNDARY_AUDIT_OPTION.md

**Assignment:** C12-26 (`CODEX_NEXT_IDEAS_12.md`, Idea 26) — audit CRT uniqueness at the exact reconstruction boundary. Construct signed coefficients near half the product of the retained primes, with a top-degree term cancelling only after reduction; compare C11-19's pre-reduction height ledger with exact integer expansion and a one-prime deletion; charge representative selection, skipped roots, polynomial products, modulus bits and signed decoding; stop at an unbounded coefficient or a non-strict uniqueness inequality.

**Date:** 17 December 2026.

**Deliverables (only these three files were created; no existing file was modified; no subagent or Codex request was launched):**
- `C12_CRT_BOUNDARY_AUDIT_OPTION.md` (this note)
- `c12_crt_boundary_toy.py` (deterministic standard-library exact script)
- `c12_crt_boundary_output.txt` (saved UTF-8 run: **258 assertions passed, 0 failed**, saved run 0.4373 s, peak tracemalloc 133.785 KiB; wall time is machine-dependent, all counts/decisions are deterministic)

**Evidence labels.**
- **PROVEN** = exact local algebra/inequalities over $\mathbb Z$ and $R=\mathbb Z/27\mathbb Z[X]/(\tilde f)$ on the stated objects.
- **TOY** = exact finite computation on the C11-19 $GR(27,3)$ fixture, useful for falsification/confirmation only; not an implementation of Zhang's full Tate/net/elliptic-net pipeline.
- **CONJECTURE** = none is needed or claimed here.

**Relevant prior material read.** `CODEX_NEXT_IDEAS_12.md` Idea 26; `C11_HEIGHT_ACCOUNTING_OPTION.md`, `C11_HEIGHT_ACCOUNTING_AUDIT.md`, `c11_height_accounting_toy.py`, `c11_height_accounting_output.txt` (including the corrected ellipsoid values and C11-19 S0–S3e ledger); `C11_SECTION8_ORACLE_AUDIT.md` (C11-04 oracle fixture); `C11_TRACE_RECONSTRUCTION_OPTION.md` (C11-21 scalar-coordinate reconstruction); `C12_RECONSTRUCTION_BLOCKS_OPTION.md` (C12-22 Hexagon one-root blocks); `C12_RADIAL_POWERING_OPTION.md` (CRT reconstruction test pattern). This audit does not repeat the already-audited C11-19 norm/ellipsoid derivation or the C11-21 scalar-hypothesis test; it targets the **interface between support pruning and the pre-reduction integer lift fed into auxiliary-prime CRT reconstruction**.

**Scope statement.** Exact toy audit on the C11-19 fixture $R=(\mathbb Z/27\mathbb Z)[X]/(X^3+2X^2+1)$ ($p=3,e=2,m=3,M_0=27$), $\lambda^*=X$, shell table $a=(3,0,1,0,2)$ (factor $225$), cone domain with 30 support points, and the C11-19 S3e support-only ledger ($D=27$, $U_{\rm supp,sum}=15{,}562{,}968{,}750$, primes $[37,41,43,47,53,59,61]$). **No ordinary prime-field $O(n^{1/3})$, practical-ECDLP, subexhaustive, generic-curve, or leading-constant claim is made.** The stopping verdict is **STOP the claim that the C11-19 pre-reduction height ledger alone guards support pruning/reconstruction at the boundary**; the required lift-pinning and strict-uniqueness guard is stated in Section 6.

---

## 0. Verdict summary

| Question | Result |
|---|---|
| **Does the C11-19 S3e ledger reproduce?** | **Yes (TOY, exact).** $Z_{\rm support}$ has degree 27, max coefficient $1{,}923{,}630{,}525$, $\|Z_{\rm support}\|_1=14{,}090{,}746{,}500$, and reduces to $T^{(1)}=(0,9,0)$. $U_{\rm supp,sum}=15{,}562{,}968{,}750$ ($\log_2=33.8574$) bounds both; 7 primes $[37,\dots,61]$ with $P_7=584{,}803{,}025{,}179$ ($40$ bits, $\log_2=39.0892$) satisfy $P_7>2U_{\rm supp,sum}$ by $4.231762$ bits. |
| **Near-half coefficient boundary** | **Constructed and verified (PROVEN algebra + TOY).** Let $\tilde f=X^3+2X^2+1$, $h=(P_7-1)/2=292{,}401{,}512{,}589$, and form $\Delta_r(c)=cX^r\tilde f(X)$ with every **lower** coefficient reduced to its centered residue mod 27 while the top coefficient $c$ is kept. Then $\Delta_r(c)\bmod 27=(c\bmod 27)X^r\tilde f$, so its top-degree term cancels only after reduction mod $(27,\tilde f)$; $\Delta_r(c)$ is neither coefficientwise divisible by 27 nor an exact multiple of $\tilde f$ over $\mathbb Z$ when $c\bmod27\ne0$. At $r=28$, $c=h$: degree 31, max coefficient $h$ (exact floor half of $P_7$), lower coefficients $12$ (deg 28) and $-3$ (deg 30), L1 $=h+15=292{,}401{,}512{,}604$. Both $Z_B=Z_{\rm support}+\Delta_{28}(h)$ and the minimal-carrier lift $M_B=9X+\Delta_{28}(h)$ reduce to $T^{(1)}$, have max coefficient $h$, and **exceed the C11-19 ledger $U_{\rm supp,sum}$ by $4.2318$ bits (factor $18.7883$)**. |
| **Signed uniqueness exactly at the boundary** | **Strict coefficientwise inequality holds for odd $P_7$ at $\pm h$, but fails for the L1 ledger of the minimal lift unless $c$ is lowered (TOY/PROVEN).** $2h=P_7-1<P_7$ is strict by 1; L1 of $M_B$ is $h+24$, so $2\mathrm{L1}=P_7+47>P_7$ fails strict uniqueness by 47. Lowering the top coefficient to $c=h-24$ gives $M_{\rm safe}$ with $\mathrm{L1}=h$, $2\mathrm{L1}=P_7-1<P_7$ (strict margin 1); the adjacent $c=h-23$ gives $\mathrm{L1}=h+2$, $2\mathrm{L1}=P_7+3>P_7$ (fails by 3). |
| **Full auxiliary-prime reconstruction at $D=31$** | **Succeeds for the pinned boundary lift, at higher cost (TOY).** With primes $[37,\dots,61]$, threshold $\ell>31+3+2=36$ (37 still admissible), 224 main X points (+28), 6,720 outer support terms (+840), 693 extra sparse $\Delta$ terms, skipped roots $[3,1,1,1,3,3,1]$ (sum 13 vs 12; prime 53 gains a skipped root $x=31$), interpolated exact $Z_B$ modulo every prime, extra check points 7/7, signed CRT recovers $Z_B$ coefficientwise exactly, reduces to $T^{(1)}$. CRT register bound rises $1171\to1473$ bits (+302). |
| **Degree-ledger alias control** | **Fails loudly (TOY).** Using the C11-19 degree $D=27$ (28 points) on degree-31 $Z_B$: extra check point fails at all 7 primes; per-prime coefficient mismatches are $28,27,27,28,28,27,28$ (sum 193); signed CRT vector mismatches 28/28; output reduces to $(20,10,23)\ne T^{(1)}$. |
| **Degree-32 threshold crossing** | **Changes admissible primes (TOY).** Degree 32 makes threshold $\ell>37$; prime 37 is excluded, prime list becomes $[41,43,47,53,59,61,67]$, $P_{\rm alt}=1{,}058{,}967{,}640{,}189$ ($40$ bits, $\log_2=39.9458$, margin over $2h$ is $0.856636$ bits), 231 main X points and 6,930 support terms. (At $\ell=37$ the two base polynomials have 3 distinct roots $\{0,20,29\}$, leaving 34 nonroots $=D+2$ needed; the paper's strict threshold rule excludes 37 anyway.) |
| **One-prime deletion** | **Breaks the boundary lift for every deleted prime (TOY).** All seven 6-prime products $P_6$ are $9{,}586{,}934{,}839$–$15{,}805{,}487{,}167$ ($\log_2=33.1584$–$33.8797$), all $<2U_{\rm supp,sum}$ (never a-priori certified) while all $>2\max|Z_{\rm support}|$ (the exact support polynomial still recovers post hoc). For $Z_B$, every deletion wraps only the top coefficient to a value in $[0,P_6/2]$; **all seven decoded max coefficients are $\le U_{\rm supp,sum}$ (silent bound pass)** while all decoded L1 norms exceed $U$; every ring output is wrong: $(18,0,0),(19,22,3),(21,12,9),(13,25,12),(16,10,21),(1,4,3),(3,21,9)$, all $\ne(0,9,0)$. Deleting one prime from the exact $Z_{\rm support}$ residues still recovers $Z_{\rm support}$ exactly and reduces to $T^{(1)}$ (post-hoc only). |
| **Unbounded equivalent lifts / silent wrap** | **STOP trigger (PROVEN + TOY).** The family $Z_K=Z_{\rm support}+27K X^{28}$ reduces to $T^{(1)}$ for every $K\ge0$ and has unbounded coefficients. $K=576{,}406{,}250$ gives coefficient exactly $U_{\rm supp,sum}$ (non-strict ledger equality); $K+1$ gives $U+27$ (violates ledger, still uniquely decodable by $P_7$). $K_{\rm silent}=21{,}659{,}371{,}302$ gives coefficient $P_7-25=584{,}803{,}025{,}154>P_7/2$; signed CRT wraps it to $-25$, producing a recovered polynomial with max $1{,}923{,}630{,}525\le U$ and L1 $14{,}090{,}746{,}525\le U$ (all ledger bound checks pass, $P_7>2U$ passes), yet reducing to $(9,3,11)\ne T^{(1)}$. A reduction-only variant with $c=P_7-24$ at $r=25$ ($c\bmod27=1$, degree 28) has the same silent failure $(9,3,11)$. |
| **Non-strict uniqueness controls** | **STOP trigger (PROVEN + TOY).** For odd $P_7$ no integer has $2|c|=P_7$; for odd $P_7$ and integer $U$, $P_7\ge2U$ is equivalent to $P_7>2U$ by parity. Nevertheless a ceil-half decoder $(P_7+1)//2=h+1$ maps residue $h+1$ to $+(h+1)$ (non-minimal) instead of $-h$, and the box $[-U,U]$ with $U=h+1$ contains both congruent integers $h+1$ and $-h$. With an even modulus $P_{\rm even}=2P_7=1{,}169{,}606{,}050{,}358$, $c=\pm P_7$ both lie in $[-P_{\rm even}/2,P_{\rm even}/2]$, satisfy $2|c|=P_{\rm even}$ (non-strict equality), and share the same residue $P_7$; `signed_crt` returns $+P_7$ for both. Strict $2\max|c|<P$ (odd primes) and balanced floor-half decoding are mandatory. |
| **Stopping verdict** | **STOP relying on the C11-19 pre-reduction ledger alone for the support-pruning/reconstruction interface; STOP at unbounded coefficients and non-strict uniqueness.** C11-19's numbers are correct for its pinned lifts ($Z_{\rm support},Z_{\rm centered},Z_{\rm oracle}$), but equivalent lifts of the same ring element can be unbounded, have a reduction-only top-degree term outside the ledger's degree, cross the prime threshold, or fail one-prime-deletion uniqueness while passing bound checks after decoding. Retain only with the explicit lift-pinning/strict-uniqueness guard of Section 6. |

---

## 1. C11-19 exact fixture and pre-reduction ledger (TOY reproduction)

The script rebuilds the C11-19 fixture from its definitions (no existing files were modified): $R=(\mathbb Z/27\mathbb Z)[X]/(\tilde f)$, $\tilde f=X^3+2X^2+1$, $M_0=27$, $D_{\rm w}=9$, shell table $a=(3,0,1,0,2)$ (factor $225$), 60 cone points with 30 support points ($+18/-12$), $P\in[-6,4]$, $E\in[-1,6]$, $s_P=7$, $E^*=6$, bases $U=[1,1,3]$, $\lambda=[0,1,0]$, $\lambda^{-1}=[0,25,26]$, centered inverse $[0,-2,-1]$.

Exact integer expansions and polynomial-product counts (`ip_mul` calls / scalar coefficient multiplications / `ip_add` calls):

| Polynomial | deg | max $\lvert$coeff$\rvert$ ($\log_2$) | $\|Z\|_1$ ($\log_2$) | reduce mod $(27,\tilde f)$ | build products / scalar mults / adds |
|---|---:|---:|---:|---|---|
| $Z_{\rm support}$ (S3e) | 27 | 1,923,630,525 (30.8412) | 14,090,746,500 (33.7140) | $(0,9,0)$ | 262 / 4,578 / 30 |
| $Z_{\rm centered}$ (S2e) | 33 | 17,101,374,075 (33.9934) | 126,811,278,900 (36.8839) | $(0,9,0)$ | 390 / 6,212 / 30 |
| $Z_{\rm oracle}$ (S1e) | 33 | 4,865,525,206,425 (42.1457) | 36,646,882,029,900 (45.0588) | $(0,9,0)$ | 390 / 6,212 / 30 |

All C11-19 bounds reproduce exactly: $U_{\rm supp,sum}=15{,}562{,}968{,}750$ ($\log_2=33.8574$, 34 bits), $U_{\rm cent,sum}=140{,}066{,}718{,}750$, $U_{\rm or,sum}=40{,}479{,}281{,}718{,}750$, $U_{\rm supp}=329{,}589{,}843{,}750$, $U_{\rm cent}=2{,}966{,}308{,}593{,}750$, $U_{\rm or}=857{,}263{,}183{,}593{,}750$, $U_{\rm pub}=681{,}872{,}153{,}756{,}852{,}533{,}272{,}765{,}428{,}084{,}119{,}323{,}440{,}738{,}203{,}125$ ($\log_2=158.9001$). Each associated bound dominates its exact max and L1; $U_{\rm cent,sum}$ does not bound $Z_{\rm oracle}$ (C11-19 failed-candidate control remains).

For the S3e support-only ledger: $D_{\rm ind}=27$, base degree sum $=2+1=3$, prime threshold $\ell>27+3+2=32$; first 7 primes are $[37,41,43,47,53,59,61]$; exact product
\[
P_7=37\cdot41\cdot43\cdot47\cdot53\cdot59\cdot61=584{,}803{,}025{,}179
\quad(40\text{ bits},\ \log_2=39.0892).
\]
The a-priori bound requires $P>2U$:
\[
2U_{\rm supp,sum}=31{,}125{,}937{,}500\ (\log_2=34.8574),\qquad
\frac{P_7}{2U_{\rm supp,sum}}=18.788286\ (\text{+}4.231762\text{ bits}),
\]
and the floor half is $h=(P_7-1)/2=292{,}401{,}512{,}589$ ($39$ bits, $\log_2=38.0892$), with $P_7=2h+1$. Thus the 7-prime product overshoots the ledger by $4.23$ bits, and a coefficient up to $h=18.7883\,U_{\rm supp,sum}$ still fits the strict per-coefficient signed decoding range $[-h,h]$. Part of this overshoot is the ledger's $14.09$e9 L1/max gap; the maximal L1 allowed by $2U<P_7$ is $h$, and $h$ is $18.79\times$ the S3e bound.

Exact one-prime deletion products $P_6=P_7/\ell$ and ledger checks (TOY):

| deleted $\ell$ | $P_6$ | $\log_2 P_6$ | floor half $h_6$ | $P_6<2U_{\rm supp,sum}$ | $P_6>2\max\lvert Z_{\rm support}\rvert$ | $P_6<2\|Z_{\rm support}\|_1$ |
|---:|---:|---:|---:|:---:|:---:|:---:|
| 37 | 15,805,487,167 | 33.8797 | 7,902,743,583 | yes | yes | yes |
| 41 | 14,263,488,419 | 33.7316 | 7,131,744,209 | yes | yes | yes |
| 43 | 13,600,070,353 | 33.6629 | 6,800,035,176 | yes | yes | yes |
| 47 | 12,442,617,557 | 33.5346 | 6,221,308,778 | yes | yes | yes |
| 53 | 11,034,019,343 | 33.3612 | 5,517,009,671 | yes | yes | yes |
| 59 | 9,911,915,681 | 33.2065 | 4,955,957,840 | yes | yes | yes |
| 61 | 9,586,934,839 | 33.1584 | 4,793,467,419 | yes | yes | yes |

All six-prime products are below $2U_{\rm supp,sum}$ (so the a-priori S3e ledger never certifies a one-prime deletion), while all are above $2\max|Z_{\rm support}|$ (so post-hoc coefficientwise uniqueness would still hold for the exact $Z_{\rm support}$); all are below $2\|Z_{\rm support}\|_1$, so an L1-based six-prime certificate would fail even for the exact polynomial. Every $h_6$ is below $U_{\rm supp,sum}$, which becomes the silent-pass window in Section 3.

---

## 2. Boundary lifts with near-half signed coefficients and a reduction-only top-degree term (PROVEN algebra + TOY)

### 2.1 Construction and exact reduction behavior

Let $\tilde f(X)=X^3+2X^2+1$ (ascending $[1,0,2,1]$). For shift $r\ge0$ and coefficient $c$, start from the identity multiple
\[
cX^r\tilde f(X)=cX^{r+3}+2cX^{r+2}+cX^r\in (f)\subset\mathbb Z[X].
\]
Keep the top coefficient $c$ at degree $r+3$ **un-reduced**, and replace every lower coefficient by its centered residue modulo 27 in $[-13,13]$; write
\[
\Delta_r(c)=\text{this adjusted polynomial}
=cX^{r+3}+b_2X^{r+2}+b_0X^r,
\qquad b_2\equiv2c,\ b_0\equiv c\pmod{27},\quad |b_2|,|b_0|\le13.
\]
Then (PROVEN):
1. $\Delta_r(c)\equiv cX^r\tilde f(X)\pmod{27}$, hence $\Delta_r(c)$ reduces to $0$ in $(\mathbb Z/27\mathbb Z)[X]/(\tilde f)$. Its top-degree term cancels only after this combined reduction modulo $(27,\tilde f)$; neither coefficientwise mod-27 reduction nor exact divisibility by $\tilde f$ over $\mathbb Z$ kills it when $c\bmod27\ne0$. (Explicit check: at $r=28,c=h$, $\Delta\bmod27$ has nonzero coefficients $12X^{31}+24X^{30}+12X^{28}=12X^{28}\tilde f$, and the exact polynomial division of $\Delta$ by $\tilde f$ over $\mathbb Z$ has nonzero remainder.)
2. The representative adjustment is exact integer bookkeeping: $b_2=2c-27k_2$, $b_0=c-27k_0$ with $k_2,k_0$ the centered quotients. For $r=28,c=h$, $(k_0,k_2)=(10{,}829{,}685{,}651,\ 21{,}659{,}371{,}303)$ (bit lengths 34, 35), and 2 integer divisions by 27 are sufficient. No polynomial multiplication is needed to construct $\Delta$ directly (the raw $cX^r\tilde f$ uses the three nonzero coefficients $1,2,1$).
3. For any fixed $r,c$, $Z_{\rm alt}=Z_{\rm support}+\Delta_r(c)$ differs from $Z_{\rm support}$ by a polynomial reducing to zero in $R$; any $c$ tied to the retained prime product yields the same ring element $T^{(1)}=(0,9,0)$ after reduction mod $(27,\tilde f)$. In particular $c$ can be as large as $h=(P_7-1)/2$ or arbitrarily larger (Section 3.4).

### 2.2 Main boundary objects and ledger comparison

Take $r=28$ (top degree 31, so $D_{\rm ind}=27$ is exceeded by 4) and $c=h=292{,}401{,}512{,}589$. The three nonzero terms of $\Delta_{28}(h)$ are $12X^{28}-3X^{30}+hX^{31}$ (top kept as $h$). Its L1 is $h+15=292{,}401{,}512{,}604$.

| Lift | Definition | deg | max coeff | L1 | $2\mathrm{L1}-P_7$ | reduce | relation to C11-19 ledger $U_{\rm supp,sum}$ |
|---|---|---:|---:|---:|---:|---|---|
| $Z_{\rm support}$ | C11-19 support-only exact expansion | 27 | 1,923,630,525 | 14,090,746,500 | $-556{,}621{,}532{,}179$ | $(0,9,0)$ | max $\le U$, L1 $\le U$ (margin 0.1434 bits) |
| $Z_B$ | $Z_{\rm support}+\Delta_{28}(h)$ | 31 | $h=292{,}401{,}512{,}589$ | 306,492,259,104 | $+28{,}181{,}493{,}029$ | $(0,9,0)$ | max exceeds $U$ by 4.2318 bits; L1 exceeds $U$ by 4.2997 bits |
| $M_B$ | $9X+\Delta_{28}(h)$ (minimal carrier) | 31 | $h=292{,}401{,}512{,}589$ | 292,401,512,613 | $+47$ | $(0,9,0)$ | max and L1 exceed $U$ by 4.2318 bits |
| $M_{\rm minus}$ | $9X+\Delta_{28}(-h)$ | 31 | $h$ (top $-h$) | 292,401,512,613 | $+47$ | $(0,9,0)$ | same negative boundary sign control |
| $M_{\rm safe}$ | $9X+\Delta_{28}(h-24)$ | 31 | 292,401,512,565 | $h=292{,}401{,}512{,}589$ | $-1$ | $(0,9,0)$ | max and L1 exceed $U$ by 4.2318 bits; L1 strict passes by 1 |
| $M_{\rm bad}$ | $9X+\Delta_{28}(h-23)$ | 31 | 292,401,512,566 | $h+2=292{,}401{,}512{,}591$ | $+3$ | $(0,9,0)$ | L1 strict fails by 3 while max strict passes by 47 |

Here $2h=P_7-1<P_7$ (coefficientwise strict uniqueness at exact floor half) always passes for $c\le h$. The L1-based strict inequality $2\|M\|_1<P_7$ is far more fragile: $M_B$'s L1 is $h+24$ (fails by 47), $M_{\rm safe}$'s L1 is exactly $h$ (passes by 1), and $M_{\rm bad}$'s is $h+2$ (fails by 3). A representative-selection sweep of $M(c)=9X+\Delta_{28}(c)$ near $c=h$ shows the discrete jumps caused by centered mod-27 lower coefficients:

| $c$ | $c\bmod27$ | lower centered $(b_0,b_2)$ | L1 | $2\mathrm{L1}-P_7$ | $2\mathrm{L1}<P_7$ | $2\max c<P_7$ |
|---:|---:|---|---:|---:|:---:|:---:|
| $h=292{,}401{,}512{,}589$ | 12 | $(12,-3)$ | 292,401,512,613 | $+47$ | no | yes |
| $h-23=292{,}401{,}512{,}566$ | 16 | $(-11,5)$ | 292,401,512,591 | $+3$ | no | yes |
| $h-24=292{,}401{,}512{,}565$ | 15 | $(-12,3)$ | 292,401,512,589 | $-1$ | yes (margin 1) | yes |
| $h-12=292{,}401{,}512{,}577$ | 0 | $(0,0)$ | 292,401,512,586 | $-7$ | yes (margin 7) | yes |

At $c=h-12$ the top coefficient is divisible by 27 so the reduction-only mechanism degenerates to trivial mod-27 cancellation; at $c=h$ and $c=h-24$ the non-divisible top term requires the $(\bmod 27,\tilde f)$ reduction and the signed boundary is tight. Note $Z_B$'s L1 exceeds $P_7/2$ because it retains the full $Z_{\rm support}$ L1 in addition to $h$; $Z_B$'s max still passes strict boundary, illustrating that the C11-19 L1 ledger and per-coefficient uniqueness are different conditions.

### 2.3 Degree and prime-threshold boundary

Shifting the reduction-only top term changes the interpolation degree $D$ and the paper prime threshold $\ell>D+\sum\deg V_j+2$ with $\sum\deg V_j=2+1=3$:

| $r$ | top degree $D$ | threshold $\ell>$ | admissible primes until $P>2h$ | product $P$ ($\log_2$) | main X points | outer support terms |
|---:|---:|---:|---|---:|---:|---:|
| 25 | 28 | 33 | $[37,41,43,47,53,59,61]$ | 584,803,025,179 (39.0892) | 203 | 6,090 |
| 28 | 31 | 36 | $[37,41,43,47,53,59,61]$ | 584,803,025,179 (39.0892) | 224 | 6,720 |
| 29 | 32 | 37 | $[41,43,47,53,59,61,67]$ | 1,058,967,640,189 (39.9458) | 231 | 6,930 |

At degree 32 the strict threshold $\ell>37$ removes the prime 37; the replacement prime 67 raises the product by $0.856636$ bits over $2h=584{,}803{,}025{,}178$, and $D+1=33$ points per prime gives 231 main X points. (With bases $U=[1,1,3]$, $\lambda=[0,1,0]$ modulo 37, the distinct roots are $\{0,20,29\}$, leaving 34 nonroots $=D+2$ needed; the paper's strict rule excludes 37 regardless. This is a TOY root count, not a proof that 37 must fail.)

---

## 3. Auxiliary-prime reconstruction, alias, one-prime deletion, silent wrap (TOY)

### 3.1 Exact auxiliary runs and charges

Every run below uses the C11-19 primitive-root/log-table point selector, Newton interpolation in $X$ modulo each prime, an extra check point, signed CRT with floor half $P//2$, and exact ring reduction mod $(27,\tilde f)$. For boundary runs with a support decomposition, the script also verifies at every accepted point that the C11-19 support-log sum plus $\Delta(x)$ equals the direct evaluation of the integer lift modulo $\ell$ (0 failures everywhere: 6,090 term checks for S3e, 6,930 for $Z_B$ D31, 6,300 each for silent runs D28).

Summary of deterministic counts and outputs:

| Run | $D$ | primes | $P$ bits | main X pts | accepted pts | skipped sum | support terms main | extra sparse evals | primitive power+log entries | CRT updates | decode comparisons | ring reduce |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| S3e $Z_{\rm support}$ | 27 | 7 | 40 | 196 | 203 | 12 | 5,880 | 0 | 675 | 196 | 28 | $(0,9,0)$ |
| Boundary $Z_B$ | 31 | 7 | 40 | 224 | 231 | 13 | 6,720 | 693 | 675 | 224 | 32 | $(0,9,0)$ |
| Boundary $M_B$ | 31 | 7 | 40 | 224 | 231 | 13 | 6,720 | 0 | 675 | 224 | 32 | $(0,9,0)$ |
| Boundary $M_{\rm minus}$ | 31 | 7 | 40 | 224 | 231 | 13 | 6,720 | 0 | 675 | 224 | 32 | $(0,9,0)$ |
| Boundary $M_{\rm safe}$ | 31 | 7 | 40 | 224 | 231 | 13 | 6,720 | 0 | 675 | 224 | 32 | $(0,9,0)$ |
| Alias $Z_B$ at $D=27$ | 27 | 7 | 40 | 196 | 203 | 12 | 5,880 | 0 | 675 | 196 | 28 | $(20,10,23)$ **wrong** |
| Silent $Z_{\rm silent}$ | 28 | 7 | 40 | 203 | 210 | 13 | 6,090 | 210 | 675 | 203 | 29 | $(9,3,11)$ **wrong** |
| Silent $Z_{\rm silent2}$ | 28 | 7 | 40 | 203 | 210 | 13 | 6,090 | 630 | 675 | 203 | 29 | $(9,3,11)$ **wrong** |

Root/table facts reproduced exactly: roots $[2,6,3,5,2,2,2]$, primitive-root trials 15, skipped roots $[3,1,1,1,2,3,1]$ (sum 12) for $D=27$ and $[3,1,1,1,3,3,1]$ (sum 13) for $D\ge28$; prime 53 has $U$-roots $\{4,31\}$ and $\lambda$-root $0$, so the additional accepted points of $D=31$ reach the root $x=31$ at 53 and add one skipped test. Candidate counts are accepted + skipped: $215$ vs $244$ ($430$ vs $488$ base-polynomial evaluations). Primitive tables contribute 675 entries in both schedule sizes; the $D$ increase is $4$ points/prime (28 X points, 840 outer support terms, 693 sparse $\Delta$ terms for $Z_B$, inversions $2646\to3472$, interpolation multiplications $10780\to14112$, CRT updates $196\to224$, decode comparisons $28\to32$).

CRT register bounds via C11-19 formula $\lceil(D+1)(\log_2(2U)+\log_2\ell_{\max}+1)\rceil$:

- S3e ($D=27$, $U=U_{\rm supp,sum}$): **1171 bits** (reproduces C11-19).
- Boundary $M_{\rm safe}$ ($D=31$, $U=\mathrm{L1}=h$): **1473 bits** ($+302$ bits); with $U=h$ for $M_B/Z_B$ (max bound only) also 1473 bits. $M_B$'s L1 bound $h+24$ would fail $P_7>2U$ by 47.
- Degree-32 alternative schedule ($[41,\dots,67]$, $P=1{,}058{,}967{,}640{,}189$): 7 primes, $D+1=33$ points/prime, 231 main X points, 6,930 support terms.

### 3.2 Exact interpolation and alias control

For $Z_B$ at $D=31$: every extra check point passes (7/7), every interpolated polynomial equals $Z_B\bmod\ell$ at all 32 coefficients (mismatch list $[0,\dots,0]$), signed CRT recovers $Z_B$ coefficientwise, max $=h$, L1 $=306{,}492{,}259{,}104$, and reduction is $T^{(1)}$. The same holds for $M_B$, $M_{\rm minus}$ (top coefficient decodes to $-h$ from residue $h\bmod\ell$? $(-h)\bmod\ell$; signed CRT recovers $-h$), and $M_{\rm safe}$ (max $h-24$, L1 $h$). Boundary sign test: residue $h$ decodes to $+h$, residue $h+1$ decodes to $-h$ under floor-half convention.

Alias control at $D=27$ on degree-31 $Z_B$: the extra check point fails at all 7 primes; per-prime interpolated coefficient mismatch counts are $[28,27,27,28,28,27,28]$ out of 28 (sum 193); signed CRT produces a 28-vector mismatching 28/28; its max is $268{,}113{,}542{,}040$, L1 $3{,}746{,}296{,}548{,}140$, and its ring reduction is $(20,10,23)\ne(0,9,0)$. Thus using the pre-reduction degree ledger $D=27$ while an unpruned/reduction-only top term of degree 31 is present is detected loudly here (extra point and coefficient checks fail), not silently—but it would be silently wrong if those checks were omitted.

### 3.3 One-prime deletion

With residues from the exact $D=31$ $Z_B$ run, deleting any one prime and running signed CRT gives exactly one coefficient mismatch (the top coefficient wraps) and a wrong ring output:

| deleted $\ell$ | $P_6$ | decoded top $c_{\rm rec}$ | wrap $h-c_{\rm rec}$ | ring reduction |
|---:|---:|---:|---:|---|
| 37 | 15,805,487,167 | 7,902,743,583 | 284,498,769,006 $=18P_6$ | $(18,0,0)$ |
| 41 | 14,263,488,419 | 7,131,744,209 | 285,269,768,380 $=20P_6$ | $(19,22,3)$ |
| 43 | 13,600,070,353 | 6,800,035,176 | 285,601,477,413 $=21P_6$ | $(21,12,9)$ |
| 47 | 12,442,617,557 | 6,221,308,778 | 286,180,203,811 $=23P_6$ | $(13,25,12)$ |
| 53 | 11,034,019,343 | 5,517,009,671 | 286,884,502,918 $=26P_6$ | $(16,10,21)$ |
| 59 | 9,911,915,681 | 4,955,957,840 | 287,445,554,749 $=29P_6$ | $(1,4,3)$ |
| 61 | 9,586,934,839 | 4,793,467,419 | 287,608,045,170 $=30P_6$ | $(3,21,9)$ |

Every decoded vector has max $\le U_{\rm supp,sum}$ (because any decoded coefficient has magnitude $\le h_6<P_6/2<U_{\rm supp,sum}$), so a per-coefficient bound check $\max|c|\le U$ after decoding **passes silently** for all seven deletions; its L1 exceeds $U$ for all seven. Every ring output is distinct and wrong. On the exact support polynomial $Z_{\rm support}$ at $D=27$, all seven one-prime deletions still recover $Z_{\rm support}$ exactly (mismatch 0/28), max and L1 $\le U$, reduction $(0,9,0)$—consistent with the post-hoc observation that six primes suffice for the actual $Z_{\rm support}$ max, though not certified a priori ($P_6<2U$).

### 3.4 Silent unbounded wrap with all seven primes

The retained product $P_7$ does not protect against an unbounded equivalent lift even without deleting a prime.

1. **Divisible-by-27 family.** $Z_K=Z_{\rm support}+27K X^{28}$ reduces to $T^{(1)}$ for every integer $K\ge0$ (since $27K X^{28}\equiv0\bmod27$). $K=576{,}406{,}250$ gives coefficient $27K=U_{\rm supp,sum}=15{,}562{,}968{,}750$ exactly (non-strict ledger equality; $P_7>2U$ still holds with huge margin); $K+1$ gives $U+27$, exceeding the ledger bound while still far below $P_7/2$. At $K_{\rm silent}=21{,}659{,}371{,}302$, the top coefficient is
   \[
   c=P_7-25=584{,}803{,}025{,}154>P_7/2,
   \]
   and the full $D=28$ auxiliary run recovers top coefficient $-25$ instead of $c$ (one mismatch out of 29); the decoded polynomial has max $1{,}923{,}630{,}525\le U$ and L1 $14{,}090{,}746{,}525\le U$ (both ledger max and L1 checks pass; the product $P_7>2U$ also passes), yet reduction gives $(9,3,11)\ne T^{(1)}$. The extra check points pass at all 7 primes, because the residues are genuinely those of $Z_{\rm silent}\bmod\ell$; the failure is purely the uniqueness gap between the unbounded lift and the retained modulus. $K$ arbitrary makes coefficients unbounded while the ring element stays $T^{(1)}$.
2. **Reduction-only silent variant.** $c=P_7-24=584{,}803{,}025{,}155$ ($c\bmod27=1\ne0$) at $r=25$ (degree 28) gives $Z_{\rm silent2}=Z_{\rm support}+\Delta_{25}(c)$ reducing to $T^{(1)}$ with top term cancelling only after mod-$(27,\tilde f)$ reduction (not coefficientwise 27, not an exact $\tilde f$ multiple). Its $D=28$ run also wraps the top coefficient to $-24$; decoded max $1{,}923{,}630{,}525\le U$ and L1 $14{,}090{,}746{,}521\le U$ pass, extra checks pass, and reduction is again $(9,3,11)\ne T^{(1)}$.

This is the first explicit **unbounded coefficient** stop: no finite a-priori ledger or fixed prime product can make signed CRT unique across arbitrary equivalent lifts; the integer lift must be pinned before the bound and evaluator are chosen.

### 3.5 Non-strict uniqueness and decoder boundary controls

- **Odd $P_7$ strict boundary.** $P_7=584{,}803{,}025{,}179$ is odd; no integer $c$ has $2|c|=P_7$. The balanced signed range is $[-h,h]$ with $h=292{,}401{,}512{,}589$; $+h$ and $-h$ are distinct residues $h$ and $h+1$, both decode uniquely under $x\to x$ if $x\le P_7//2=h$ else $x-P_7$. For odd $P_7$ and integer $U$, $P_7\ge2U$ is equivalent to $P_7>2U$ because parity forbids equality; this is verified for sample $U$ values and noted honestly: the odd-prime strict/non-strict distinction is vacuous for integer $U$, but becomes real with even moduli or ceiling bounds.
- **Ceil-half decoder / off-by-one bound.** Residue $h+1=292{,}401{,}512{,}590$ equals $-h\bmod P_7$. A floor-half decoder returns $-h$; a ceil-half decoder using $(P_7+1)//2=h+1$ returns $+(h+1)$, which is outside $(-P_7/2,P_7/2)$ and has $2(h+1)=P_7+1>P_7$. In the non-strict box $[-U,U]$ with $U=h+1$, both $+(h+1)$ and $-h$ are feasible and congruent mod $P_7$, so uniqueness fails. `signed_crt` uses the strict floor half $P//2$ and rejects this misdecoding.
- **Even modulus.** $P_{\rm even}=2P_7=1{,}169{,}606{,}050{,}358$ ($41$ bits) has $c_1=+P_7$ and $c_2=-P_7$ in $[-P_{\rm even}/2,P_{\rm even}/2]$ with $|c_1|=|c_2|=P_{\rm even}/2$ and $2|c|=P_{\rm even}$ (non-strict equality, strict fails). Both have residue $P_7\bmod P_{\rm even}$; `signed_crt` returns $+P_7$ for both input vectors. The factor 2 is excluded by the paper's odd-prime rule, but this is the explicit non-strict uniqueness control: $P_{\rm even}\ge2U$ with $U=P_7$ passes equality yet is ambiguous.
- **Strict L1 sweep.** See table in Section 2.2: $M_B$ fails L1 strict by 47 while max strict passes; $M_{\rm safe}$ passes L1 strict by 1; $M_{\rm bad}$ fails L1 strict by 3; the $c=h-12$ degenerate (divisible-by-27) lift passes by 7.

---

## 4. Charged items (deterministic toy ledger)

1. **Representative selection.**
   - Base representative hygiene already priced in C11-19: $\|\lambda^{-1}\|_1=51$ for $[0,25,26]$ vs $3$ for centered $[0,-2,-1]$; sign $-1$ as 26 vs 1; monomial $\lambda=X$ has norm 1. These choices must match the evaluator (C11-19 failed-candidate control).
   - Boundary lift selection: keeping the top coefficient $h$ uncentered mod 27 (residue 12) while centering the lower coefficients $c$ and $2c$ costs 2 integer divisions by 27 and produces quotients $k_0=10{,}829{,}685{,}651$ (34 bits), $k_2=21{,}659{,}371{,}303$ (35 bits), stored only as construction metadata; lower coefficients are small ($12,-3$). The sign choice $\pm h$ gives two distinct boundary residues ($h$ vs $h+1$) and two full runs; both recover exactly. The arbitrary lift choice $c=h$ vs $h-24$ vs $h-23$ shifts L1 across the strict boundary by 47/1/3 in modulus units.
   - Silent/unbounded controls choose $K$ quotients $K_{\rm eq}=576{,}406{,}250$, $K_{\rm silent}=21{,}659{,}371{,}302$; arbitrary $K$ makes coefficient height unbounded.
2. **Skipped roots / point selection.** Exact per-prime skipped counts $[3,1,1,1,2,3,1]$ (sum 12) for $D=27$ and $[3,1,1,1,3,3,1]$ (sum 13) for $D=31$/$D=28$; roots $[2,6,3,5,2,2,2]$; primitive-root trials 15; accepted+basis candidates 215 vs 244; base polynomial evaluations 430 vs 488; prime 53 extra skipped $x=31$ reached only at $D=31$. The degree-32 alternative would require a fresh point selection at primes $[41,\dots,67]$ (231 main points; 7 check points; skipped roots not run in the count-only variant, explicitly charged as would-be work).
3. **Polynomial products.** Exact Z builds: $Z_{\rm support}$ 262 `ip_mul` calls / 4,578 scalar coefficient multiplications / 30 additions; $Z_{\rm centered}$ and $Z_{\rm oracle}$ 390 / 6,212 / 30 each. $\Delta_{28}(h)$ direct construction uses one 3-nonzero-coefficient raw multiply, 2 divisions by 27, no `ip_mul`; adding to $Z_{\rm support}$ is 1 polynomial addition; $M_B=9X+\Delta$ is 1 addition; silent lifts add 1 monomial/monomial-plus-small polynomial. Auxiliary support sums evaluate 30 outer terms per accepted point (and shell factor 225 folded; full tuple count would be $30\times81=2430$ per point); $Z_B$ adds 3 sparse $\Delta$ terms per point (693 total extra term evaluations).
4. **Modulus bits and prime schedule.** $P_7=584{,}803{,}025{,}179$ ($40$ bits, $\log_2=39.0892$); $2U_{\rm supp,sum}=31{,}125{,}937{,}500$ ($\log_2=34.8574$); margin $4.231762$ bits; half $h$ is $39$ bits ($\log_2=38.0892$). $P_6$ range $9.59$–$15.81\times10^9$ ($34$ bits, $\log_2=33.16$–$33.88$). $P_{\rm alt}=1{,}058{,}967{,}640{,}189$ ($40$ bits, $\log_2=39.9458$, +0.856636 bits over $2h$) for degree 32. $P_{\rm even}=1{,}169{,}606{,}050{,}358$ ($41$ bits). CRT register bounds 1171 bits (S3e) vs 1473 bits (boundary D31, $+302$); silent D28 would be $\lceil 29(\log_2(2U_{\rm supp,sum})+\log_2 61+1)\rceil$ if using the invalid ledger U (we do not claim it; its decoded coefficients pass max/L1 checks while wrong).
5. **Signed decoding / interpolation / CRT operations.** Decode comparisons $28$ vs $32$ (one per coefficient); CRT updates $196$ vs $224$ (one per coefficient per prime), CRT inversions 7 each; Newton interpolation per all primes: inversions 2,646 vs 3,472, multiplications 10,780 vs 14,112, subtractions 5,292 vs 6,944, additions 5,488 vs 7,168. Extra check points 7 each; signed CRT modulo every prime tested against exact coefficients and ring reduction; one-prime deletion reruns reuse per-prime interpolations (no extra point evaluations, only CRT/decode reductions).
6. **Timing / memory (non-deterministic caveat).** Saved run 0.4373 s and peak tracemalloc 133.785 KiB; these are single-host Python wall measurements, not deterministic counts. All counts, polynomials, residues, roots, skipped lists, CRT decisions and assertions are deterministic and reproducible (two saves differ only in runtime/peak lines if machine load changes).

---

## 5. What is PROVEN vs TOY vs not claimed

**PROVEN (elementary algebra/inequalities verified exactly):**
- For odd primes with product $P$, signed decoding `x if x<=P//2 else x-P` is unique on integers with $2|c|<P$ (equiv. $|c|\le(P-1)/2$); at equality in an even modulus two distinct signed integers are congruent. For odd $P$ and integer $U$, $P\ge2U$ is equivalent to $P>2U$; ceiling-bound/off-by-one and even-modulus controls are genuinely non-unique.
- $\Delta_r(c)\equiv cX^r\tilde f\pmod{27}$ reduces to 0 in $R$; when $c\bmod27\ne0$ its top term cancels only after reduction modulo $(27,\tilde f)$; adding $\Delta$ or $27K X^r$ preserves the ring element while changing the integer lift and pre-reduction height arbitrarily.
- If a lift's exact integer coefficients satisfy $\max|c|<P/2$ and interpolation degree matches its degree, signed CRT recovers them uniquely; if an equivalent lift has a coefficient outside $[-P/2,P/2]$ (or degree above the interpolation degree), signed CRT/alias fails as demonstrated.

**TOY (exact finite observations on the C11-19 fixture):**
- The C11-19 S3e ledger reproduces; boundary $Z_B/M_B$ reductions, prime overshoot, L1/max boundary margins, exact interpolation/CRT recovery, skipped-root increase, alias failure values, one-prime deletion wrap values and silent max/L1 bound passes, silent $(9,3,11)$ wrong ring outputs, unbounded family, and all charge counts above.

**CONJECTURE / general claims:** none. No claim is made about all prime schedules, arbitrary node systems, Zhang's full pipeline, or asymptotic constants. No $O(n^{1/3})$, practical-ECDLP, subexhaustive, generic-curve, or leading-constant claim is made.

---

## 6. Stopping verdict and required guard

**STOP** the following claims/uses at the boundary:

1. **STOP treating the C11-19 pre-reduction height ledger alone as a guard on the support-pruning/reconstruction interface.** The ledger is valid for the pinned exact lifts $Z_{\rm support},Z_{\rm centered},Z_{\rm oracle}$; equivalent integer lifts of the same ring element are not bounded by it. A reduction-only top-degree term can sit at degree 31/32 outside the individual degree $27$ and at coefficient $h$ or $P_7-25$, changing $D$, prime threshold, skipped roots, modulus bits and uniqueness.
2. **STOP at any unbounded coefficient.** $Z_{\rm support}+27K X^{28}$ (and reduction-only variants) have unbounded coefficients for one fixed ring element; no fixed prime product makes CRT unique across all equivalent lifts. A post-decoding bound check is not a certificate (silent wrap passes max/L1 bound checks yet yields $(9,3,11)\ne(0,9,0)$).
3. **STOP at any non-strict uniqueness inequality or non-balanced decoder.** Use odd primes and strict per-coefficient $2\max|c|<P$ (or a proven sufficient bound $P>2U$ with $U$ covering **all** evaluated coefficients, including L1 if using an L1 ledger); use floor-half decoding $P//2$. Never accept $2|c|=P$ (even modulus control), never use ceil-half $(P+1)//2$, and do not rely on post-hoc actual heights as a-priori certification.
4. **STOP if an extra termed/off-support/reduction-only term is not either removed before evaluation or charged in the ledger.** The evaluator's integer polynomial mod $\ell$ must equal the ledger polynomial; the same representatives (bases, supports, centered coefficients, top terms) must be fixed before both bound computation and auxiliary evaluation. If pruning changes the integer lift, recompute $D$, $U$, prime threshold/list, skipped roots, point counts, and CRT register cost; do not use the pruned ledger for an unpruned lift.

**Certified guard (retained, PROVEN local conditions + TOY checks).** For a fixed lift $Z\in\mathbb Z[X]$ evaluated modulo auxiliary primes, let $U$ be an a-priori bound covering every coefficient of that exact $Z$ (and its L1 if used), $D\ge\deg Z$ the interpolation degree, and choose distinct odd primes $\ell$ with $\ell>D+\sum_j\deg V_j+2$ (not killing any base) and product $P>2U$ (strict; preferably verify coefficientwise $2\max|c|<P$ from the recovered bound). Interpolate at $D+1$ nonroot points plus at least one extra check point, run signed CRT with floor half $P//2$, verify every coefficient satisfies the a-priori bound and the final reduction mod $(27,\tilde f)$ equals the expected target. Support pruning is safe only when it produces exactly the lift being evaluated and bounded; a reduction-only top term that cancels only after reduction must be either removed from the integer polynomial before evaluation (using a ring operation that is replicated in the evaluator) or included in $D$ and $U$ with the corresponding extra points, primes and CRT bits charged.

**Bottom line.** On the exact C11-19 fixture, the support-pruned ledger and exact expansion are consistent and reconstruct correctly, and a near-half boundary lift with a reduction-only top-degree term can still be reconstructed exactly with the retained 7 primes at $D=31$ if its degree and max are charged—but the ledger does not protect arbitrary equivalent lifts, one-prime deletion silently loses the top coefficient, an even/non-strict or ceil-half decoder admits ambiguity, and unbounded lifts silently pass ledger bound checks while producing a wrong ring element. The stopping triggers are therefore hit: **STOP the ledger-alone boundary claim; retain only the explicit lift-pinning/strict-uniqueness guard above, with no practical-ECDLP or $O(n^{1/3})$ claim.**

---

## 7. Reproduction

From `workspace` (UTF-8 output; `cmd` redirection avoids PowerShell UTF-16):

```powershell
cmd /c "python -X utf8 c12_crt_boundary_toy.py > c12_crt_boundary_output.txt"
```

Saved run: **258 assertions passed, 0 failed**, 0.4373 s, peak tracemalloc 133.785 KiB. The script is deterministic standard-library Python 3; all exact polynomials, bounds, roots, skipped lists, interpolation/CRT results, alias/deletion/silent controls, non-strict controls and cost counts are reproduced in `c12_crt_boundary_output.txt`. Only this note, the script, and the output file were created; no existing file was modified.
