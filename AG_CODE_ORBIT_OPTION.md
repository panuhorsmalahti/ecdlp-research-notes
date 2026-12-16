# AG-code / list-recovery option for the x-orbit sequence: smallest falsifiable toy study

Code: `ag_code_orbit_toy.py` · deterministic output: `ag_code_orbit_output.txt`
(seed `20261216`; exact arithmetic over `F_p`; command
`python ag_code_orbit_toy.py`; internal runtime `65.721 s` on the saved run,
`55.556 s` on a repeat run; all 239 non-runtime output lines reproduce
byte-for-byte).  Existing workspace files were read only; this note and the two
`ag_code_orbit*` artifacts are the only created files.

**Status / verdict (diagnostic, stopped in tested scope).** Treating
`f(k)=x([k]G)` as a word over an additive index domain and asking for a
low-complexity model within list-decoding distance gives a sharp negative
answer on `E17_11`, `T101`, `T211`:

* Exact exhaustive low-degree polynomial tests (`D=1..3` on `T101/T211`,
  `D=1..5` on tiny `E17_11`) and exact exhaustive degree-`<=1` rational tests
  (all `p^3` functions on all fixtures) put the x-orbit word **at the random
  permutation-null scale**.  On `T101/T211` every low-degree maximum has
  agreement fraction `<=0.094` (`10/106`, `10/226`), while Johnson/GS
  list-decoding agreement thresholds are `15..31` and unique-decoding
  thresholds are `54..116`.  Exact list sizes at the observed maxima are small
  (`2..15`), while at low agreement `t=3` lists are already huge (`90,908` and
  `874,798` rational functions; `92,303` and `881,600` quadratic
  polynomials).
* Exact linear-recurrence tests show the orbit word **saturates the divisor
  zero bound** `2(d+1)`: order `1` gives max `4` (=bound) and order `2` gives
  max `6` (=bound) on `T101/T211`; many recurrences tie at the maximum
  (`4..99`), but no fixed low-order recurrence can ever agree on more than
  `2(d+1)` positions.  Prefix Berlekamp-Massey complexities (`27,53` on `T101`;
  `57,113` on `T211`) sit near `L/2`, far above the proved divisor lower bound
  `ceil((L-2)/3)`.
* In the natural genus-1 **self-evaluation AG code**
  `C_m={ev_{P_k}(F): F in L(mO)}`, the word is exactly `ev(x)` (`x in L(2O)`),
  so it is trivially a codeword of dimension `2`.  This is not an index-domain
  model and does not recover `k`: constructing the evaluation points
  `P_k=[k]G` already costs the full orbit.  Every other `F in L(mO)` differs
  from `x` by a nonzero function with at most `m` zeros, so max agreement is
  `2` (`m=2`) or `3` (`m=3`), with astronomically large low-agreement lists
  (`180,200` / `1,756,020` codewords at agreement `3` for `m=3`).
* Planted polynomial, rational and AG-code positive controls are recovered
  uniquely (`N/N` or `N-e` agreement, list size `1`), and tiny
  Berlekamp-Welch / Guruswami-Sudan diagnostics recover planted codewords and
  reproduce the exact tiny list of size `2`; they fail/are inconsistent on
  actual orbit words outside the decoded radius.

Thus **list recovery cannot create a model if none exists**: no non-degenerate
low-complexity index-domain model appears beyond interpolation/degree/zero
bounds or random controls, and lowering the agreement radius to the observed
`~0.03..0.09` makes lists explode rather than yielding a small list.  The
stopping rule is triggered.  No `O(n^(1/3))` or ECDLP claim is made.

## 1. Formalization

### 1.1 The word and its index domains

Let `E/F_p: y^2=x^3+ax+b` be nonsingular, `p>3` prime, `G in E(F_p)` have
prime order `n` with `E(F_p)=<G>`, and `Q=[k]G`.  For every `1<=k<n`,
`[k]G != O` is affine, and `x(kG) in F_p`.  Define the full nonzero-orbit word

```
f : {1,...,N} -> F_p,     N = n-1,     f(k) = x([k]G)   (or prefix length L<=N).
```

The sequence satisfies `x(kG)=x((n-k)G)`, so each attained x-value occurs at
least twice (`(n-1)/2` distinct x-values on the orbit).

**Additive index domain.**  The natural RS/evaluation reduction is
`r_k = k mod p`, evaluating a polynomial/rational model at `z=r_k`.  This
exposes the `Z/n` vs `F_p` field mismatch:

| fixture | p | n | N=n-1 | distinct residues `k mod p` | multiplicities | duplicated residues | equal-x duplicate |
|---|---:|---:|---:|---:|---|---|---|
| E17_11 | 17 | 11 | 10 | 10 | `{1:10}` | none (`n<p`) | — |
| T101 | 101 | 107 | 106 | 101 | `{1:96, 2:5}` | `1..5` | residue `3` |
| T211 | 211 | 227 | 226 | 211 | `{1:196, 2:15}` | `1..15` | residue `8` |

Because `n>p` on `T101/T211`, `k -> k mod p` is **not injective** (repeated
coordinates) and is not a ring homomorphism `Z/n -> F_p`.  Even an *arbitrary*
function of `k mod p` (degree `<=p-1`) can match at most `102/106` on `T101`
and `212/226` on `T211` (one duplicated residue happens to have equal `x` on
each curve), and `10/10` on `E17_11` (where `n<p`, all residues distinct).
This shows both why high-degree interpolation is trivial and why low-degree
models must be tested directly on the index coordinates.

**Cyclic additive / multiplicative index domain.**  The orbit is naturally
parameterized by the cyclic group `Z/n` (`k` mod `n`, translation
`P -> P+G`).  A multiplicative-character or DFT index would need an `n`-th root
of unity; `n` does not divide `p-1` on any fixture (`p-1=16,100,210` vs
`n=11,107,227`), so characters live only in an extension `F_{p^d}`,
`d=ord_n(p)`, and the word values still live in `F_p`.  Likewise mapping
indices to `F_p^*` via `g^k` has length `p-1 != n` and wraps/mismatches.  Thus
there is no nontrivial `F_p`-rational multiplicative evaluation domain of
length `n` here; cyclic shift structure is handled by the recurrence tests,
and additive `k mod p` by the evaluation-code tests.

### 1.2 Candidate low-complexity models

1. **Low-degree polynomials** `P(z)=sum_{j=0}^{D-1} c_j z^j` over `F_p`,
   degree `<D`, model dimension `D`, evaluated at `z=r_k=k mod p`.  On
   distinct residues this is the Reed-Solomon code `[N,D,N-D+1]`; with
   repeated residues (`T101/T211`) it is a repeated-column evaluation code,
   where two distinct `deg<D` polynomials (`D<p` in all tests) agree at `<=D-1`
   residues and at `<=mult_max*(D-1)` indices (`mult_max=1` or `2`).  Any word
   can be interpolated on any `D` indices with distinct residues, so
   `A_max>=min(D, #distinct residues)` is the interpolation baseline; e.g.
   `E17_11` length `10` is fully interpolated by degree `<=9` (`D=10`), not by
   the tested low `D`.
2. **Rational functions of degree `<=1`** in `z=k mod p`:
   `R(z)=A(z)/B(z)` with `deg A,deg B<=1`, finite-value agreement only
   (poles excluded).  The complete family has `p^3` functions: `p^2` affine
   polynomials `Az+B` plus `p^2(p-1)` functions `a + b/(z-c)` with
   `b!=0`, pole `c in F_p`.  This is the `(d_A,d_B)=(1,1)` case with model
   dimension `d_A+d_B+1=3`; two distinct such maps agree at `<=2` residues
   (numerator degree `<=2`), i.e. `<=2*mult_max` indices.
3. **Linear recurrences of order `d`** over `F_p`:
   `s_k + c_1 s_{k-1}+...+c_d s_{k-d}=0`, coefficient vector
   `c in F_p^d` (a fixed recurrence has `d` coefficients; its solution space
   has dimension `d`), tested on valid positions `k=d+1..N`.
   *Known coordinate-recurrence bound.*  For `d<n`,
   `H_c(P)=x(P)+sum_{i=1}^d c_i x(P-iG)` has distinct double poles at
   `0,G,...,dG`, hence pole degree `<=2(d+1)` and is nonzero (unique pole at
   `P=iG` for any nonzero coefficient, and `c_0=1`).  Its zeros on `E` number
   at most `2(d+1)`, so **any fixed order-`d` recurrence agrees at at most
   `2(d+1)` orbit positions**, regardless of `N`.  Fitting `L` consecutive
   terms requires `L-d<=2(d+1)`, i.e. `d>=ceil((L-2)/3)` (Abel sharpening:
   `d>=ceil((L-1)/3)`).  Thus a target agreement fraction `tau` on `N`
   positions needs `d >= tau*N/2 - 1` (linear in `N`), and long consecutive
   fits need `d=Omega(L)`; constant/log-order linear recurrences are
   mathematically ruled out and were not searched.
4. **Algebraic-geometric code words.**
   *Self-evaluation on `E` (genus 1):* for `m>=1`,
   `C_m = { (F(P_1),...,F(P_N)) : F in L(mO) }`, evaluation points
   `P_k=[k]G`.  Since `E` has genus 1, `dim L(mO)=m`, and nonzero
   `F in L(mO)` has at most `m` zeros, so `d_min>=N-m` and any two distinct
   codewords agree at `<=m` positions.  The word `f` equals `ev(x)` with
   `x in L(2O)`, so `f` is **exactly a codeword of dimension 2** for every
   `m>=2`.  This is degenerate as an index model: evaluating `F=x` at
   `P_k=[k]G` requires the orbit (or the secret scalar), and returns the
   coordinate function, not `k` (the target `x(Q)` is already public).
   Every `F != x` in `L(mO)` has `F-x in L(mO)` nonzero, hence agreement
   `<=m` with `f` (attained, e.g. `m=2` by `x=c`, `m=3` by collinear orbit
   triples summing to `O`).
   *Auxiliary index-domain AG code:* an AG code from a curve `C` of genus `g`
   and divisor `G` of degree `m` has dimension `>=m-g+1`, designed distance
   `>=N-m`, pairwise agreement `<=m`, and needs a public index map
   `k -> Q_k in C(F_p)`.  The only natural map supplied by the ECDLP instance
   is `k -> [k]G in E(F_p)` (the self-evaluation code above) or `k -> k mod p
   in P^1` (genus 0 = Reed-Solomon/rational codes).  No other `F_p`-rational
   low-genus index map is available without extra structure; extension
   character maps are not `F_p`-rational.  So AG theory reduces to the RS
   tests or the trivial self-evaluation case here.

### 1.3 List-recovery framework and applicability of code theory

For a received word `w in F_p^N`, model family `C`, and a bound `lambda` such
that any two distinct models agree in at most `lambda` positions, let
`t=tau N` be the agreement count and
`L(t)=#{c in C : #(i: c_i=w_i)>=t}` the list size at agreement radius `tau`.

* **Unique decoding:** errors `e=N-t<(N-lambda)/2`, i.e. agreement
  `t>(N+lambda)/2`.  For clean RS `deg<D`, `lambda=D-1` and
  `t_uni=ceil((N+D)/2)`.  For repeated columns `lambda=mult_max*(D-1)`; for
  rational degree `<=1`, `lambda=2*mult_max`; for self-evaluation AG `L(mO)`,
  `lambda=m`.
* **List decoding (Johnson/GS):** if `t^2>lambda N` (agreement fraction
  `tau>sqrt(lambda/N)`), the Johnson pair-counting bound gives
  `L(t) <= N(t-lambda)/(t^2-lambda N) = O(1/tau^2)` (for `lambda=0`,
  `L(t)<=N/t`).  For clean RS `lambda=D-1`, the Guruswami-Sudan algorithm
  list-decodes up to radius approaching `tau>sqrt((D-1)/N)~sqrt(D/N)`
  (`t_GS~sqrt(DN)`); AG list-decoding algorithms have the analogous
  `tau>~sqrt(m/N)` guarantee.  Berlekamp-Welch decodes within the unique
  radius.
* **Below the list-decoding radius:** no polynomial list-size guarantee
  applies; the expected random-word list size is
  `p^D * P(Bin(N,1/p)>=t)` (with repeated-coordinate correlations handled by
  direct counting in the toy), and worst-case/large-realized lists can be
  enormous.  The toy measures this directly: at low agreement the lists are
  tens of thousands to millions.
* **Needed model dimension.**  For an RS-like model of dimension `D` to have
  list-decoding radius `tau~0.05` at `N=106` would need
  `D/N <= tau^2 ~ 0.0025`, i.e. `D<1`; even at `tau=0.1`, `D<=1`; at
  `tau=0.5` (`N=106`), `D<=26`.  A low-degree code can only be list-decoded
  at a small agreement radius if its dimension is a tiny fraction `tau^2 N` of
  the length.  For recurrences the zero bound is stronger: every fixed order
  `d` dies above `2(d+1)` agreements, so reaching fraction `tau` needs
  `d~tau N/2` (linear dimension) and consecutive-window fitting needs
  `d~L/3`.
* **Do code-theory lower bounds / algorithms apply?**  Yes for the clean
  `F_p`-rational evaluation domains once a model family is specified:
  Singleton/Johnson/Plotkin bounds and BW/GS/AG list-decoding algorithms apply
  and correctly return an empty/small list only above their radii.  They do
  **not** rule out an arbitrary word having one accidental low-agreement match
  below the radius, so exact exhaustive/model-specific counts are needed there
  (supplied below).  On `T101/T211` the additive index has repeated columns and
  `n>p`; the code is a repeated-column evaluation code on `F_p` residues, not a
  standard length-`n` MDS RS code, and thresholds are adjusted by
  `mult_max`.  Multiplicative/character index codes would need extension-field
  evaluation points not present in the public `F_p` data.  Crucially, all
  decoding algorithms only **find** a model if the received word lies within
  the model's decoding radius; they cannot manufacture a low-complexity model
  that is not there.

## 2. Exact toy experiments and results

All fixtures were validated (`p,n` prime, nonsingular, `#E(F_p)=n`, `G`
prime-order generator, distinct orbit, x-pairing): `E17_11: y^2=x^3+2x+6`,
`p=17,n=11,G=(1,3)`; `T101: y^2=x^3+59x+6`, `p=101,n=107,G=(78,4)`;
`T211: y^2=x^3+166x+158`, `p=211,n=227,G=(155,121)`.  Every "exact" row
enumerates all models of the stated family; "random" rows are deterministic
label-permutation controls (shuffling the `N` x-values with seed derived from
`20261216`; `p_emp=(1+#{random max>=actual})/(trials+1)`).

### 2.1 Low-degree polynomials `deg<D` over `F_p` in `z=k mod p`

Exact histogram over all `p^D` polynomials; `A_max` counts indices of the full
word `N` (duplicated residues counted separately); `t_uni`, `t_J` use the
pairwise agreement bound `lambda=min(N,mult_max*(D-1))`; `t_GS_low` is the
clean-column `floor(sqrt((D-1)N))+1` reference.

| fixture | D | A_max (frac) | list@A_max | t_uni | t_J | t_GS_low | random trials / mean / max / p_emp |
|---|---:|---|---:|---:|---:|---:|---|
| E17_11 | 1 | 2/10 (.200) | 5 | 6 | 1 | 1 | 20 / 2.00 / 2 / 1.000 |
| E17_11 | 2 | 3/10 (.300) | 4 | 6 | 4 | 4 | 20 / 3.15 / 4 / 1.000 |
| E17_11 | 3 | 6/10 (.600) | 2 | 7 | 5 | 5 | 20 / 4.60 / 6 / 0.095 |
| E17_11 | 4 | 6/10 (.600) | 2 | 7 | 6 | 6 | 20 / 5.35 / 6 / 0.381 |
| E17_11 | 5 | 6/10 (.600) | 16 | 8 | 7 | 7 | 8 / 6.25 / 7 / 1.000 |
| T101 | 1 | 2/106 (.0189) | 53 | 54 | 1 | 1 | 30 / 2.00 / 2 / 1.000 |
| T101 | 2 | 7/106 (.0660) | 2 | 55 | 15 | 11 | 30 / 6.80 / 8 / 0.613 |
| T101 | 3 | 10/106 (.0943) | 2 | 56 | 21 | 15 | 8 / 8.88 / 10 / 0.333 |
| T211 | 1 | 2/226 (.0088) | 113 | 114 | 1 | 1 | 30 / 2.00 / 2 / 1.000 |
| T211 | 2 | 7/226 (.0310) | 4 | 115 | 22 | 16 | 30 / 7.50 / 8 / 0.968 |
| T211 | 3 | 10/226 (.0442) | 15 | 116 | 31 | 22 | 3 / 10.00 / 10 / 1.000 |

Low-agreement list sizes show the explosion: `T101` `D=2`: `L(>=3)=944`,
`D=3`: `L(>=3)=92,303`; `T211` `D=2`: `L(>=3)=4,130`, `D=3`: `L(>=3)=881,600`
(out of `p^3=9,393,931` candidates).  On `T101/T211` every tested low-degree
`A_max` is at or below the permutation-null maximum and far below both the
list-decoding and unique-decoding thresholds.  On tiny `E17_11` (`N=10`),
`D=3` reaches `6/10` (`t_J=5`, list size `2`), but the random null also reaches
`6` and the exact GS diagnostic finds those two polynomials (Sec. 2.5); `D=5`
has `A_max=6` versus random max `7` and list size `16`, i.e. pure tiny-length
interpolation/noise, not a compressing family (`D=5` on 10 points).

**Planted full-word positive controls** (`deg<=2`, `D=3`, full word including
duplicated residues, deterministic corruptions): `E17_11`: planted
`P*(z)=2z^2+3z+5`, `e=2`, target `8/10` → exact `A_max=8`, list@max `1`;
`T101`: `3z^2+4z+7`, `e=5`, target `101/106` → `A_max=101`, list `1`;
`T211`: `5z^2+2z+9`, `e=5`, target `221/226` → `A_max=221`, list `1`.
The scanner therefore detects a genuine polynomial model and uniquely recovers
it when one is planted.

### 2.2 Rational functions of degree `<=1` over `F_p`

Exact line-histogram enumeration of all `p^3` functions (`Az+B` and
`a+b/(z-c)`); algorithm cross-checked against brute force over all `p^3` on
`E17_11` (`4913` maps) and against duplicate-residue synthetic words
(`p=11,N=12`, five words).  `lambda=2*mult_max` (tiny `2`, big `4`).

| fixture | functions | A_max/N | list@A_max | t_uni | t_J | top histogram | L(>=3) | random trials/mean/max/p_emp |
|---|---:|---|---:|---:|---:|---|---:|---|
| E17_11 | 4,913 | 4/10 (.400) | 6 | 7 | 5 | `{1:1656,2:441,3:56,4:6}` | 62 | 20 / 4.15 / 5 / 1.000 |
| T101 | 1,030,301 | 9/106 (.0849) | 2 | 56 | 21 | `{6:662,7:110,8:8,9:2}` | 90,908 | 5 / 8.60 / 9 / 0.667 |
| T211 | 9,393,931 | 10/226 (.0442) | 4 | 116 | 31 | `{7:1062,8:118,9:12,10:4}` | 874,798 | 1 / 10.00 / 10 / 1.000 |

Again the actual orbit word lies inside the permutation-null scale, far below
`t_J/t_uni`, and low-agreement lists are ~`p^3/10` (millions on `T211`).
Planted rational controls `R*(z)=3+5/z` (pole residue `0`): `E17_11` `e=1`
out of 10 non-pole indices → direct `9`, exact `A_max=9`, list `1`;
`T101` `e=3` of 105 non-pole → `102`, `A_max=102`, list `1`;
`T211` `e=4` of 225 non-pole → `221`, `A_max=221`, list `1` (planted model
unique maximum in all three).

### 2.3 Linear recurrence words and Berlekamp-Massey

Prefix BM minimal linear complexity over `F_p` (positive controls order `1`
and `3` pass):

| fixture | L | BM d | bound `ceil((L-2)/3)` | Abel `ceil((L-1)/3)` | satisfies |
|---|---:|---:|---:|---:|---|
| E17_11 | 10 | 6 | 3 | 3 | yes |
| T101 | 53 | 27 | 17 | 18 | yes |
| T101 | 106 | 53 | 35 | 35 | yes |
| T211 | 113 | 57 | 37 | 38 | yes |
| T211 | 226 | 113 | 75 | 75 | yes |

All match the earlier empirical `d~L/2`, with the proved divisor lower bound
satisfied; no low-order recurrence fits a long prefix.

Exact exhaustive fixed-order recurrence agreement (valid positions
`k=d+1..N`, zero bound `2(d+1)`):

| fixture | d | positions | A_max | zero bound | list@A_max | random trials/mean/max/p_emp |
|---|---:|---:|---:|---:|---:|---|
| E17_11 | 1 | 9 | 2 | 4 | 1 | 20 / 1.80 / 3 / 0.667 |
| E17_11 | 2 | 8 | 3 | 6 | 2 | 20 / 3.40 / 5 / 1.000 |
| E17_11 | 3 | 7 | 5 | 8 | 1 | 20 / 3.85 / 4 / 0.048 |
| T101 | 1 | 105 | 4 | 4 | 4 | 30 / 4.20 / 6 / 0.935 |
| T101 | 2 | 104 | 6 | 6 | 13 | 5 / 6.40 / 7 / 1.000 |
| T211 | 1 | 225 | 4 | 4 | 16 | 30 / 4.83 / 7 / 0.968 |
| T211 | 2 | 224 | 6 | 6 | 99 | 2 / 8.50 / 9 / 1.000 |

The actual word **hits the divisor zero bound exactly** for `d=1,2` on
`T101/T211` (`4=4`, `6=6`) and cannot exceed it; shuffled controls can exceed
it (`6,7,9`) because shuffled labels do not come from a rational function on
`E`.  The multiple ties at the bound (`4,13,16,99` recurrences) saturate with
zeros at distinct orbit points; still `<=6` agreement is negligible versus
`N=106/226`.  The tiny `E17_11 d=3` `p_emp=0.048` is one small-sample
fluctuation among many tests (actual `5/7` positions, zero bound `8`), not a
model.  Reaching fraction `tau` by order `d` requires `2(d+1)>=tau*N`, hence
`d=Omega(tau N)`.

### 2.4 Self-evaluation AG code / function space `L(mO)` on the orbit

`C_m={ev_{P_k}(F): F in L(mO)}`, `m=2,3`, genus 1, dimension `m`, designed
distance `>=N-m`, pairwise agreement `<=m`.

* **m=2** (`F=a+b x`): exact histogram/formula gives `F=x` at agreement `N`
  (`list=1`, the trivial word itself), every `F!=x` at agreement `<=2`
  (`t_uni=6/54/114`, `t_J=5/15/22` for `E17_11/T101/T211`), with huge
  agreement-2 lists: `80` (tiny), `5,300` (`T101`), `23,730` (`T211`).
  Tiny brute-force histogram matches the closed form
  (`{0:208,2:80,10:1}` on `E17_11`; `{0:4900,2:5300,106:1}` on `T101`;
  `{0:20790,2:23730,226:1}` on `T211`).
* **m=3** (`F=a+b x+c y`): exact tiny histogram
  `{0:2592,1:1920,2:240,3:160,10:1}` on `E17_11`; formula for the agreement-3
  list size `(p-1)*(n-1)*(n-5)/6` from collinear orbit triples summing to `O`:
  `triples=1802`, list `180,200` on `T101`; `triples=8362`, list `1,756,020`
  on `T211`; exact tiny `160` matches.  `F=x` at `N` is unique; all
  `F!=x` agree at `<=3` (`t_uni=7/55/115`, `t_J=6/18/27`), far below.
  Random-word control (shuffled word): exhaustive tiny shuffled max agreement
  `4` with list@max `4` (`hist {2:459,3:94,4:4}`); sampling `20,000` random `F`
  in `L(3O)` gives shuffled max `8` (`T101`) and `7` (`T211`), versus sampled
  original-word max `3` (zero bound).
* **Planted AG code control:** `F*(P)=2+3x(P)+5y(P)` evaluated on all
  `P_k=[k]G`; 3-point interpolation at orbit indices `(1,2,3)` (determinants
  `5,78,144`) recovers coefficients `(2,3,5)` on all three fixtures with
  agreement `10/10`, `106/106`, `226/226`.  This shows the code machinery and
  Riemann-Roch dimension counting are sound, while also illustrating why the
  model is tied to evaluation points `P_k` (it needs the orbit and returns a
  function on `E`, not `k`).

### 2.5 Berlekamp-Welch / Guruswami-Sudan diagnostic (tiny `n/degree` only)

Dense exact modular RREF; cost reported as matrix dimensions / pivot count /
elimination ops.  On `E17_11` (`N=10`, distinct residues `1..10`, `p=17`,
`k=2` degree bound, planted `P*(z)=5+3z+2z^2`):

| decoder / case | status | matrix/cost | result |
|---|---|---|---|
| BW planted `e=2` (agree>=8) | ok | rows10 cols_with_rhs8 unknowns7 pivots7 elim_ops335 | recovers `[5,3,2]` |
| BW planted `e=3` (agree>=7) | ok | rows10 cols10 unknowns9 pivots9 ops502 | recovers `[5,3,2]` |
| BW planted `e=4` (agree>=6) | nondivisible | rows10 cols12 unknowns11 pivots10 ops710 | fails (`2e=d_min=8`, outside unique radius) |
| GS planted `e=4`, `t=6,m=2,l=5` | ok | `D_X=10`, monomials35, constraints30, nullity6, pivots29, elim_ops13,814; `p^(k+1)=4913` root candidates, 1 bivariate root, list size1 | recovers `[5,3,2]` |
| GS actual word `t=6,m=2,l=5` | ok | same matrix, nullity7, list size2 | `[(7,7,4),(13,15,11)]`, matches exact polynomial histogram `{6:2}` at agreement 6 |
| GS actual `t=5,m=2,l=5` | no parameters within `t*m` | monomials30 at `D_X=9` not >30 constraints | not tested below guaranteed radius |

The planted `e=4` case shows the intended diagnostic separation: BW (unique
decoder) fails, GS (multiplicity 2) recovers the planted polynomial with tiny
list size `1`; on the actual tiny word GS actually finds the two accidental
agreement-6 polynomials, exactly matching exhaustive count `2`.  This is a
tiny-length (`N=10`) coincidence at the Johnson radius (`6>5`), not evidence
of a family; on `T101/T211` actual low-degree maxima `10` are far below
`t_J/t_GS` (`21/15` and `31/22`).

Toy-length BW controls on distinct-residue subsets (`k=2`, `e=10`):

| fixture/subset | case | status | matrix/cost | result |
|---|---|---|---|---|
| T101, `k=1..100` residues distinct | planted `3z^2+4z+7` | ok | rows100, cols_with_rhs24, unknowns23, pivots23, elim_ops29,768 | recovers `[7,4,3]` |
| T101, same | actual orbit word | inconsistent | elim_ops29,856 | no decoded polynomial |
| T211, `k=1..211` all residues distinct | planted `5z^2+2z+9` | ok | rows211, cols24, unknowns23, pivots23, elim_ops63,024 | recovers `[9,2,5]` |
| T211, same | actual orbit word | inconsistent | elim_ops63,183 | no decoded polynomial |

The toy root extraction in GS brute-forces `p^(k+1)=4913` candidates and is
valid only because `D_X=10<17=p`; production root extraction would use
`gcd`/factorization, not an exhaustive scan.  All BW/GS runs are diagnostic
and do not affect the negative model-existence conclusion.

## 3. Cost accounting: `C_model + C_decode + C_verify`, list size, preprocessing

For a hypothetical index-domain attack, total work is
`T = C_model + C_decode + C_verify` (plus any public preprocessing).  In the
toy all full-orbit evaluations are explicitly diagnostic and are charged:

* **Preprocessing / orbit construction (`C_orbit`, diagnostic).** Producing
  the word requires `N=n-1` sequential group additions and `N` field values,
  `O(n)` group/field operations, `O(n)` memory.  This is linear in `n` and is
  not an affordable public preprocessing for a sub-`sqrt(n)` claim; a public
  model learner would see only `S` samples `(i, x([i]G))` at cost
  `O(S log n)` group ops.  No hidden label tables or full-orbit scans are used
  outside the clearly labelled exhaustive diagnostics.
* **`C_model` (search/learning).**
  * Polynomials `deg<D`: family size `p^D`.  Exhaustive intercept tally costs
    `p^(D-1)*N*(D-1)` residual point updates plus `p^D` frequency bins (toy
    candidate counts `101..9,393,931`, output Sec. 1); dense sample fitting
    costs `O(N D^2)` field ops (or fast polynomial interpolation), but the
    model dimension needed to reach decoding radius `tau` is `D=O(tau^2 N)`
    (or interpolation `D~N`), so `C_model` is linear-to-quadratic in `N`.
  * Rational `deg<=1`: family `p^3`; exact pole-line oracle costs
    `O(p*N_support^2)` pair/dict work per fixture (`N_support<=N`; measured
    whole-script runtime dominated by this on `T211`, cross-checked against
    brute force on tiny/duplicate words); general degree `(d_A,d_B)` has
    `~p^(d_A+d_B+1)` models and dimension `d_A+d_B+1`.
  * Recurrences order `d`: family `p^d`; BM on prefix `L` costs `O(L^2)` field
    ops (production fast BM/quasi-linear is still `Omega(L)` for the prefix);
    exhaustive agreement checking costs `p^d*(N-d)` (output column
    `coeff_vectors`: `101..9,393,931` etc.).  Coordinate bound forces
    `d=Omega(tau N)` for agreement fraction `tau` and `d>=ceil((L-2)/3)` for a
    consecutive window.
  * AG self-evaluation: basis of `L(mO)` has size `m`; evaluating a word
    requires the orbit points `P_k` (`O(n)` preprocessing), and interpolating
    `F` from `m` points costs `O(m^3)` plus `O(N)` verification.  It returns
    `F` (a function on `E`), not scalar `k`; testing all `F` costs `p^m`.
* **`C_decode` (list decoding + list size).**
  * Exhaustive model histograms already give exact list sizes; verifying each
    candidate on the word costs `O(N)` per candidate (`O(N p^D)` total in
    brute-force mode), and low-agreement lists explode (`90k..1.76M` entries
    in Sec. 2), making enumeration/list output itself large.
  * BW dense RREF cost in toy: `O(N w^2)` elimination operations with
    `w=k+2e+1` (`w=7..23`; measured `335..63,183` ops in output).  GS cost:
    interpolation matrix `constraints x monomials` (`30x35` tiny), RREF
    `13,814` ops, plus root extraction (`4,913` candidate checks by brute
    force on tiny); general GS/AG list decoding is polynomial in `N`, degree,
    multiplicity/list parameters once parameters are chosen, but only
    guarantees success above the list-decoding radius.
  * **List recovery cannot create a model if none exists:** on actual
    `T101/T211` words BW is inconsistent and no low-degree/rational/recurrence
    model exists near the radius; list decoding at the actual `~0.03..0.09`
    agreement would require outputting huge lists (or lowering radius below
    any polynomial list-size guarantee), with no model to recover.
* **`C_verify`.**  Given a candidate model, checking agreement on `t` held-out
  indices costs `O(t)` evaluations (`O(t*D)` for polynomial/rational
  Horner-style evaluation, `O(t*d)` for recurrence, `O(t*m)` for AG function
  evaluation), plus `O(N)` for full-word verification.  In toys planted
  controls verify at `N/N` with trivial cost; verification is cheap but cannot
  supply a model that was not found/does not exist.

Measured toy cost: total deterministic runtime `65.721 s` internal
(`55.556 s` repeat) for all exact searches, planted/random controls and
BW/GS diagnostics; all outputs saved.  No timing-based asymptotic claim is
made from these small fixtures.

## 4. Stopping rule, verdict, and scope

**Stopped in tested scope.**  The stopping criterion "no model agreement beyond
interpolation/degree bounds or list exponential" is met:

1. Low-degree polynomial/rational maxima on `T101/T211` are `7..10` out of
   `106/226` (`tau=0.031..0.094`), statistically indistinguishable from
   label-permutation controls (`p_emp=0.33..1.00`), far below Johnson/GS
   thresholds (`15..31`) and unique thresholds (`54..116`).  Lists at low
   agreement `t=3` are already `~10^5..10^6`.
2. Recurrences exactly saturate the proved divisor zero bound `2(d+1)` for
   `d=1,2` and BM grows like `L/2` (`27,53` and `57,113`), consistent with the
   coordinate-recurrence lower bound `d>=ceil((L-2)/3)`; no low-order
   recurrence is possible beyond `2(d+1)` positions.
3. Self-evaluation AG code `C_m` contains the word trivially as `F=x`
   (dimension `2`), but evaluation needs the orbit and returns a function on
   `E`, not `k`; all `F!=x` have agreement `<=m` (`2` or `3`) with enormous
   low-agreement lists (`180,200` / `1,756,020` for `m=3`).  Code-theory
   bounds/decoders (BW/GS/AG) only apply above their decoding radii and cannot
   manufacture a model; the tiny `E17_11` GS coincidence (`list=2` at
   agreement `6`) is fully explained by exhaustive counting and random-null
   behavior at `N=10`.
4. Positive controls (planted polynomial, rational, AG code, and BW/GS)
   confirm the machinery is not blind: genuine models are uniquely recovered
   with `list=1` in all planted cases, and tiny GS reproduces the exact actual
   tiny list.

**Caveats / open beyond tested scope.**  Finite tests cover `D<=5`/`<=3`
polynomials, degree-`<=1` rationals, order-`<=3` recurrences, `L(mO)` for
`m=2,3`, and only three tiny fixtures; they do not prove impossibility for
degree-`>=2` rational functions on large curves, variable-coefficient/nonlinear
recurrences (EDS/Somos), non-consecutive sparse recurrences, higher-genus or
non-`F_p`-rational auxiliary index maps, or `D` near `N` (which is ordinary
interpolation).  Within the tested families, however, there is no low-complexity
x-orbit model near the list-decoding regime, and the dimension/list-size
obstruction is explicit.  **No ECDLP algorithm, no `O(n^(1/3))` claim, and no
subexponential-index claim is made.**

## 5. Files

* `AG_CODE_ORBIT_OPTION.md` — this note.
* `ag_code_orbit_toy.py` — deterministic exact diagnostic (seed `20261216`).
* `ag_code_orbit_output.txt` — saved output including validation, tables,
  controls, BW/GS diagnostic and runtime (`65.721 s`).

## Audit note (`AG_CODE_ORBIT_AUDIT.md`, negative/stopped stands tested scope)

Rerun239 non-runtime lines identical (43.4s vs saved); fixture/poly/rational
counts, recurrence saturation, AG histograms/triple formula, planted controls,
tiny GS list size2, diagnostic accounting reproduce. Corrections:
- AG m=2 unique-decoding thresholds off by one:6/54/114 ->7/55/115.
- AG list@2/list@3 exclude F=x; true tail counts +1:81/5301/23731 and161/180201/
  1756021.
- Johnson-bound text O(1/tau^2) wrong (O(1/tau) lambda0); examples use D instead
  D-1.
- C_m dimension m; ev(x) lies dim2 L(2O) subcode; evaluation no secret scalar.
- BW e4 "nondivisible" artifact setting free variable0; valid P*E exists.
- "Lists explode at observed radius" overclaim: huge lists at t=3; observed
  maxima lists2..15.
- C_model linear-to-quadratic wrong: D=Theta(N) makes enumeration exponential,
  dense fitting cubic.
- Random-control trials very small; permutation controls limited power.
- Recurrence pole/Abel/AG conditions wording; Log Sec244 overgeneralizations.
No O(n^(1/3))/ECDLP claim.
