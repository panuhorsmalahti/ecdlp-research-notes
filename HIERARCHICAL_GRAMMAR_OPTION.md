# Hierarchical / context-free grammatical representations of the joint scalar-coordinate graph language

**Status:** research note / negative option analysis (Codex5 Priority 7). No existing
workspace files were modified. Deliverables: this note,
`hierarchical_grammar_toy.py`, `hierarchical_grammar_output.txt` (stdlib plus
optional Z3 for the tiny bounded CFG probe; deterministic; ~43 s on the recorded
run). Diagnostic known-label toy study only. **No ECDLP algorithm and no
O(n^(1/3)) claim is made.**

**Verdict in one paragraph.** The finite graph language
`L_G = { encode(s, [s]G) : 0 <= s < n }` has, for every tested ordinary
prime-order toy fixture and every pre-registered fixed-width binary ordering, an
exact minimized-DFA grammar whose production count tracks linear-in-`n` orbit
enumeration (within a constant factor 0.65--0.8 of the unshared prefix-trie
grammar); no interleaving or tree ordering produced a sublinear collapse. A
format/range-only box control has `O(b)`-size DFA/grammar (e.g. 67 productions
versus 1116 for `T101`), isolating padding/formatting sharing from graph content.
Random coordinate permutations and generator changes have the same order of
grammar size; in block field orders the minimized-DFA size is exactly
permutation-invariant, so apparent block-order compression is formatting, not
graph structure. Balanced-tree context-equivalence classes and cut/tree
rectangle lower bounds (exact GF(2) rank, fooling set, and exact cover for small
cases) are near `n` on the graph languages. However, planted recursive
palindrome controls (`2^r` words of length `3r`, explicit CNF size `5r`) have
balanced-split lower bounds equal to `n` while their unrestricted CFG is tiny;
so fixed-tree lower bounds alone do **not** prove unrestricted-CFG
impossibility. Exact bounded acyclic-CNF synthesis on the tiniest fixture proves
only small bounded lower bounds (no grammar with `<=4` nonterminals or with
`<=5` nonterminals and `<=25` productions on the stated finite sample), not a
global impossibility. Within the tested scope the stopping rule is met:
observed compression is only formatting/range or linear orbit enumeration, with
no invalid-combination compression and no cheap public compact construction.

---

## 1. Formal language, grammar, cost, witness recovery

### 1.1 Finite joint language

Let `E/F_p` have prime order `n`, generator `G`, target `Q=[k]G`, and put
`b = ceil(log_2 n)`, `B = n^(1/3)`.  Choose nonnegative fixed widths
`bw = ceil(log_2 n)`, `cw = ceil(log_2(p+1))` and an injective encoding of a
scalar-coordinate pair as a word over a finite alphabet `Sigma` (here binary,
`|Sigma|=2`),

```
encode(s, P) = pi( bin_bw(s) || bin_cw(x(P)) || bin_cw(y(P)) ) ,
```

where `pi` is a fixed position permutation/interleaving, and the point at
infinity is represented by `(p,p)` (or any reserved symbol pair outside affine
coordinates).  Define

```
L_G = { encode(s, [s]G) : 0 <= s < n }  subset of Sigma^m ,   m = bw + 2*cw = O(b).
```

For `p asymp n`, `m = 3b + O(1)`.  Every word of `L_G` has the same length, and
`|L_G| = n` (distinct scalars give distinct points, and the encoding is
injective on valid pairs).

### 1.2 Exact CNF grammar and size

Use a context-free grammar in Chomsky normal form with productions

```
A -> B C        (B,C nonterminals)
A -> a          (a terminal in Sigma)
```

start symbol `S`, no epsilon productions, no unit productions, and no
unreachable/unproductive nonterminals.  Define size `L = L_prod` as the number
of productions (reported also alongside total nonterminals; in binary normal
form total RHS length `L_sym = 2*L_bin + L_term`).  An exact grammar for `L_G`
must satisfy `L(G) = L_G` as sets: it must generate every valid pair and must
generate **no** invalid scalar-coordinate combination.  This exactness
condition is what turns parsing into exact membership/witness testing; a
compressed grammar that over-generates (spurious cross-combinations) is not a
valid representation.

Every finite language has a trivial exact grammar by unshared prefix-trie
enumeration (`L_enum = O(n m)`); the question is whether the particular graph
language has a much smaller exact grammar.

### 1.3 Exact CYK parsing, time and memory

For a word/pattern `w` of length `m`, define chart cells
`C[i,j] subseteq N` (nonterminals deriving positions `[i,j)`), `0 <= i < j <= m`.
Initialize `C[i,i+1]` from terminal rules and recurse by span length:

```
C[i,j] = union over A->BC in P, i<k<j with B in C[i,k], C in C[k,j] of {A}.
```

Acceptance is `S in C[0,m]`.  With `L` productions and `|N| = O(L)`:

* time `O(L m^3)` (more precisely `O(P_bin m^3 + P_term m)`);
* memory `O(L m^2)` bits if each cell stores an `|N|`-bit mask (or
  `O(L m^2)` entries for an explicit chart/backpointer table).

Witness recovery: store for each true cell a backpointer `(production A->BC,
split k)` or terminal rule on the first discovery.  Reconstructing from
`(S,0,m)` yields a derivation tree and hence a concrete terminal word `w`; the
scalar bits are read at the scalar bit positions and the coordinate bits can be
checked against the input pins.  `O(L m^2)` backpointer memory is sufficient.
Our implementation stores bitmask charts and reconstructs by searching the
chart for a matching rule/split, and uses the optimized active-left-mask loop.

### 1.4 Target-coordinate pins and scalar recovery

Given a target point `Q` with encoding `q = encode_Q` (a bit pattern on the
coordinate positions; the scalar field positions are left as wildcards `?`),
build the length-`m` pattern `p_Q` obtained from `q` by replacing every scalar
bit position by `?`.  Modify terminal initialization only:

```
C[i,i+1] = { A : A -> a in P,  a = p_Q[i] if p_Q[i] != ?,  any a elsewhere }.
```

Then `S in C[0,m]` iff there exists a completion of the wildcard scalar bits
giving a word in `L(G)`.  If `L(G) = L_G` exactly and the coordinate encoding is
injective on the orbit, there is at most one completion (the true `k`), and the
parse-chart witness yields the scalar bits; checking `[s]G = Q` verifies it
independently.  No spurious cross-combinations can pass because membership is
tested by an exact derivation of the grammar, not by concatenating independent
prefix/suffix lists.

### 1.5 Public compact construction requirement

The cost model separates grammar discovery/construction from parsing:

```
T_total = C_reusable + (C_instance + C_grammar + C_parse + C_decode + C_verify)/s
```

(Codex5 Sec. 3, `s` repetition success probability).  A grammar of size `L`
only helps if:

1. it is **publicly and cheaply constructible** from `(E,G)` without
   enumerating the orbit and without exponential search (`C_grammar` inside
   budget);
2. its size is at most `B^(1+o(1)) = n^(1/3+o(1))`, so that parsing
   `O(L m^3)` (plus construction) fits `2^(b/3+o(b))`; and
3. parsing is exact and witness-producing.

Storing a list of `n` graph entries is not a grammar; a grammar that only
compresses repeated fixed-width zeros/range formatting is not graph structure;
a grammar discovered by exponential search violates the construction budget.
These are the stopping-rule conditions tested below.

### 1.6 Difference from sequential branching programs and cut ranks

A sequential (oblivious) branching program reads variables/positions in a fixed
order.  At any cut `i`, every state/branching node exposes a monochromatic
rectangle of the relation matrix
`R_i = {(w[0:i], w[i:m]) : w in L}`; therefore width at cut `i` is at least the
rectangle partition/cover lower bound (GF(2) rank, fooling set) of `R_i`.
Context-free grammars add **nested, two-sided reuse**: a nonterminal can be
reused across different contexts/positions, parse trees can choose different
root split positions for different words, and a small recursive grammar
(e.g. palindromes) can generate exponentially many words whose every single
balanced cut has a permutation-like, full-rank relation matrix.  Thus:

* cut-rank / rectangle bounds at a fixed linear cut are appropriate lower bounds
  for **aligned** grammars (all parse trees split at that cut, or a fixed tree
  skeleton is imposed at each node);
* they are **not** general CFG lower bounds (Section 4.2 gives the explicit
  palindrome counterexample);
* our study reports both aligned lower bounds and exact DFA/grammar upper bounds
  plus tiny exact bounded unrestricted-CNF synthesis, so the distinction is not
  blurred.

---

## 2. Cost accounting and stopping rule mapping

For a grammar of size `L` in binary normal form and word length `m = O(b)`:

* parsing time `C_parse = O(L m^3)`,
* memory `O(L m^2)` bits for explicit chart representation,
* target recovery time `O(L m^3)` (same parse plus `O(m)` backpointer walk),
* construction time `C_grammar` must also be accounted for; our exact DFA/trie
  grammar construction itself is `O(n m)` (orbit enumeration), which is
  **linear in the orbit** and not permitted as a subexponential algorithm, only
  as an experimental exact upper bound.

Affordable candidate regime per Codex5: `L <= B^(1+o(1)) = n^(1/3+o(1))` with
`C_grammar` within the same `2^(b/3+o(b))` budget.  Stopping rules from
Priority 7 and their observed outcomes:

| Stopping condition | Observed in this study |
|---|---|
| Compression exploits repeated formatting or padding | Yes, box/format grammar `O(b)` explains fixed-width/range sharing; graph DFA/tree sizes remain linear in `n` |
| Grammar generates invalid scalar-coordinate combinations | No such compressed grammar found; all constructed grammars exact; parser rejects all tested invalid mixed pins; exactness required throughout |
| Exact representation requires linear-size orbit enumeration | DFA grammar `prod_DFA` tracks `prod_ENUM` (0.65--0.92x) across fixtures/orderings; tree-DAG grammar ~3.7--4.7`n`; no sublinear construction found |
| Balanced context lower bounds exceed target scale | Cut/tree ranks and context classes are near `n` on true graph languages, far above `B ~ n^(1/3)`; but see palindrome caveat for unrestricted CFG scope |
| Grammar discovery requires exponential optimization | Exact bounded CFG synthesis only feasible on tiny fixture at small `(N,L)`; no cheap public discovery procedure |
| Random permutation/generator controls | Random permutations/generator changes have same grammar-size order; block-order DFA size is exactly permutation-invariant |

Result: **stopped / negative within the tested scope**; no claim of global
impossibility.

---

## 3. Pre-registered experimental protocol

### 3.1 Fixtures

All fixtures are ordinary prime-field short Weierstrass curves over small
`F_p` with prime order `n`; orbits are fully verified (`[n]G=O`, curve
membership, orbit size `n`).  `F3`, `F5`, `F11`, `F13`, `F17`, `F31` are
prime-order (trace-1) toy curves over `F_p` with `p=n`; `T101` is the workspace
fixture `(p,a,b,n,G) = (101,59,6,107,(78,4))`.

| fixture | p | a | b | n | bw | cw | m=bw+2cw | G |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| F3 | 5 | 4 | 2 | 3 | 2 | 3 | 8 | (3,1) |
| F5 | 5 | 3 | 2 | 5 | 3 | 3 | 9 | (1,1) |
| F11 | 11 | 1 | 5 | 11 | 4 | 4 | 12 | (0,4) |
| F13 | 13 | 1 | 6 | 13 | 4 | 4 | 12 | (2,4) |
| F17 | 17 | 1 | 3 | 17 | 5 | 5 | 15 | (2,8) |
| F31 | 31 | 1 | 16 | 31 | 5 | 5 | 15 | (0,4) |
| T101 | 101 | 59 | 6 | 107 | 7 | 7 | 21 | (78,4) |

### 3.2 Pre-registered encodings / interleavings / trees

Canonical bits are `s` (`bw` bits MSB first), `x` (`cw` bits), `y` (`cw` bits).
Six position permutations (all fixed before measurements):

| name | ordering of canonical bit positions |
|---|---|
| `SXY_BLOCK` | `s` block, `x` block, `y` block |
| `XYS_BLOCK` | `x` block, `y` block, `s` block |
| `SLICE_SXY` | round-robin slices `(s_i, x_i, y_i)` |
| `SLICE_XSY` | round-robin slices `(x_i, s_i, y_i)` |
| `MIRROR_IO` | outside-in mirror `0, m-1, 1, m-2, ...` |
| `BITREV_TREE` | canonical positions sorted by bit-reversal tree key |

For every ordering we use the balanced contiguous binary tree on positions
`[0,m)` (split at `floor((l+r)/2)`) and additionally all linear cuts
`i=1..m-1` (which include field boundaries and the balanced root cut).

### 3.3 Exact grammar constructions (upper bounds, all verified exact)

1. **Minimal acyclic DFA grammar (`prod_DFA`)**: bottom-up hash-consing of
   identical suffix subtrees of the prefix trie gives the exact minimal partial
   DFA for the fixed-length finite language (Myhill--Nerode residual classes).
   Conversion: state `q` with edge `a -> r` gives `X_q -> a` if `r` is the
   accept leaf, else `X_q -> T_a X_r`, plus `T_a -> a`.  This is exact,
   unambiguous and in CNF; its production count is our strongest generic exact
   grammar upper bound.  It is a **DFA/regular** grammar class, not all CFGs.
2. **Unshared prefix-trie enumeration grammar (`prod_ENUM`)**: no suffix
   merging; one state per distinct prefix; exact baseline `~O(n m)`.
3. **Balanced-substring tree-DAG grammar (`prod_TREE`)**: for every internal
   node of the pre-registered balanced tree and every distinct split
   `(u -> a b)` appearing at that node, create singleton-yield nonterminal
   `X_u` (or terminal `T_a` for `|a|=1`); start `S` gets one production per root
   pair.  This is exact (`X_u` derives exactly the single string `u`; no
   spurious strings), gives constant-factor substring sharing, but is still
   linear-in-`n` on graph languages.
4. **Format/range-box control (`box_prod_DFA`)**: exact minimized DFA/CNF for
   `{s<n, 0<=x<=p, 0<=y<=p}` in canonical order, built symbolically as a
   layered interval-comparator DFA.  Size `O(b)`; isolates formatting/padding
   and coordinate-range constraints.
5. **Explicit planted palindrome grammars**: `PAL_Rr = {w rev(w) 0^r}` and
   `CMPAL_Rr = {w comp(rev(w)) 0^r}`, `w in {0,1}^r`, `n=2^r`, `m=3r`; explicit
   exact CNF grammar with `5r` productions and `4r` nonterminals.

Every grammar used for witness tests was constructed exactly and checked by the
CYK parser; exhaustive membership checks below confirm no over-generation.

### 3.4 Metrics and lower bounds

* **Minimal DFA size (exact)**: `dfa_partial = (#nonleaf residual states) + 1`
  accepting leaf; `dfa_complete = dfa_partial + 1` dead state.
* **Linear-cut relation `R_i`**: rows = distinct length-`i` prefixes, columns =
  distinct length-`m-i` suffixes, one entry per word (or distinct pair).
  Computed: exact GF(2) rank (a partition into `r` all-1 rectangles has rank
  `<= r`, so `rank <=` rectangle partition number and `<=` cover? rank is a
  partition lower bound; fooling-set lower bound applies to both cover and
  partition), exact max fooling set for `<=15` matrix ones (greedy valid lower
  bound otherwise, marked `*`), and exact minimum all-1 rectangle cover via
  maximal-biclique enumeration/branch-and-bound for the canonical true
  languages with `<=15` ones (`cov` column; exact partition number is at least
  `max(rank,fool)` and equals `cov` whenever `cov` equals that lower bound).
* **Balanced recursive tree metrics**: at each internal node interval `[l,r)`
  with split `k`: distinct yields `{w[l:r]}`, distinct context signatures
  `{(w[:l], w[r:]) : w with w[l:r]=u}` (two-sided Myhill--Nerode style context
  classes; if two yields share a nonterminal in a derivation that uses this span
  as a constituent, substituting one for the other must preserve membership),
  and the same rank/fooling/cover statistics for the left-yield/right-yield
  relation.  Note context classes at the root interval are trivially 1 (empty
  context); informative counts are the maximum over internal nodes (`maxCtx`),
  which is near `n` on all true graph languages.
* **Scope of aligned lower bounds**: if every derivation of every word has a
  constituent with span `[l,r)` split at `k` (fixed root split, or fixed tree
  skeleton with node-labelled nonterminals), then each production at that node
  is a rectangle inside the node relation, so the number of such productions is
  at least the rectangle cover number.  These bounds are explicitly local /
  aligned, not unrestricted CFG lower bounds.
* **Controls**:
  * `RAND1`: deterministic shuffle of the `n` coordinate pairs among the same
    scalar values (same coordinate multiset, random pairing);
  * `GEN_u2`, `GEN_u3`: replacement generator `G'=[u]G`, language pairs
    `(s, [us]G)` for `u in {2,3}` coprime to `n`;
  * word reversal `{w^R : w in L}`;
  * format/range box languages above;
  * planted recursive palindrome / complemented-palindrome grammars above.
* **Parser verification**:
  * exhaustive membership for all `2^m` binary words when `m<=12`;
  * exact target-pin recovery with wildcard scalar positions and fixed
    coordinate pins, every recovered scalar independently verified by
    `ec_mul(s,G)==Q`; for `n<=17` every scalar target and every mismatched
    scalar/coordinate full-pin pair tested; for `n>17` deterministic fixed plus
    seeded random targets and invalid pairs;
  * generator-change/random-permutation control witnesses; for invalid mixed
    pins the parser must reject (no spurious cross-combinations).

### 3.5 Tiny bounded exact CFG synthesis (bounded scope only)

Any exact CFG for a finite language can be trimmed to reachable/productive
nonterminals and is WLOG acyclic there: a productive reachable cycle in binary
CNF (no epsilon/unit rules) pumps derivations to unbounded lengths, yielding
infinitely many words, contradiction.  Therefore we may label nonterminals in a
topological order, start highest, and allow binary `A->BC` only for `B,C<A`.
For a fixed maximum nonterminal count `N` and production bound `L` (counting
terminal and binary rules), an SMT (Z3) formula encodes span-chart derivability
for positive words and a finite negative sample; UNSAT is a valid bounded
statement (no exact grammar with `<=N` nonterminals and `<=L` productions even
on the sample), while SAT candidates would require full verification.  This is
**not** a global impossibility result.

---

## 4. Recorded results

Full tables are in `hierarchical_grammar_output.txt`; key numbers follow.

### 4.1 Grammar and DFA upper bounds

Canonical `SXY_BLOCK` true graph language versus range-box control:

| fixture | n | m | DFA_part | DFA_compl | prod_DFA | prod_ENUM | prod_TREE | box_part | box_prod |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F3 | 3 | 8 | 20 | 21 | 23 | 25 | 14 | 12 | 21 |
| F5 | 5 | 9 | 29 | 30 | 34 | 42 | 23 | 14 | 24 |
| F11 | 11 | 12 | 75 | 76 | 86 | 112 | 43 | 18 | 32 |
| F13 | 13 | 12 | 89 | 90 | 102 | 132 | 48 | 20 | 36 |
| F17 | 17 | 15 | 143 | 144 | 160 | 208 | 77 | 26 | 42 |
| F31 | 31 | 15 | 221 | 222 | 252 | 373 | 123 | 20 | 39 |
| T101 | 107 | 21 | 1009 | 1010 | 1116 | 1715 | 418 | 38 | 67 |

* `prod_DFA` grows linearly in `n` (roughly `6.8n` at `F5` to `10.4n` at
  `T101`), tracking `prod_ENUM` at ratio `0.65--0.92` across fixtures
  (`0.65` at `T101`, `0.68` at `F31`; the ratio is largest only at tiny `F3`).  The
  substring tree-DAG gives a constant factor `~3.7--4.7n` but no sublinear
  scaling.  The box/format grammar is `O(b)` (`67` vs `1116` at `T101`), so the
  graph language is not paying merely for fixed-width formatting/range.
* Across the six orderings (full Section 2.2 table), `prod_DFA` ranges at
  `T101` from `1013` (`SLICE_XSY`) to `1116` (`SXY_BLOCK`) vs `prod_ENUM`
  `1606--1715`; at `F31` `214--259` vs `326--373`; at `F17` `134--160` vs
  `178--208`; at `F11` `74--86` vs `98--112`.  No ordering yields a
  qualitatively smaller grammar; interleaving changes only constant factors.
* Reversal control: exact word reversal preserves `DFA_part` and `prod_DFA`
  identically for every fixture (checked numerically, all invariant).
* Permutation invariance: in `SXY_BLOCK` and `XYS_BLOCK` the minimized-DFA
  grammar size of a fixed scalar/coordinate string set is independent of the
  pairing between scalar and coordinate strings; consequently `RAND1` and
  `GEN_u*` rows can equal `TRUE` exactly there (e.g. `T101` `SXY_BLOCK`:
  `DFA_part=1009, prod_DFA=1116` for all).  In interleaved orders,
  `RAND1`/`GEN_u*` differ slightly but stay in the same linear-size band (e.g.
  `T101 SLICE_SXY`: `TRUE 911/1018`, `RAND1 905/1012`, `GEN_u2 917/1024`,
  `GEN_u3 899/1006`).  Block-order "compression" is therefore formatting, not
  graph content.
* Planted palindrome controls (canonical order):

| control | n | m | explicit_prod | DFA_part | prod_DFA | prod_ENUM | prod_TREE | rootTreeRk | maxBndRk | maxNodeCtx |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PAL_R4 | 16 | 12 | 20 | 50 | 66 | 160 | 46 | 4 | 16 | 8 |
| CMPAL_R4 | 16 | 12 | 20 | 50 | 66 | 160 | 50 | 4 | 16 | 8 |
| PAL_R5 | 32 | 15 | 25 | 99 | 131 | 384 | 96 | 8 | 32 | 8 |
| CMPAL_R5 | 32 | 15 | 25 | 99 | 131 | 384 | 96 | 8 | 32 | 8 |
| PAL_R7 | 128 | 21 | 35 | 389 | 517 | 2048 | 319 | 16 | 128 | 32 |

  The explicit CFG size is `5r` (`20,25,35`), while DFA/tree grammar sizes grow
  linearly in `n`.  Their balanced root/cut rank can still equal `n`
  (`maxBndRk=16,32,128`), yet `rootTreeRk` is only `4,8,16` at the aligned
  recursive node.  This is the sharp witness that high balanced-cut ranks do
  **not** imply high unrestricted CFG size.

### 4.2 Subtree equivalence and rectangle lower bounds

* True graph languages have context-class counts `maxCtx` essentially equal to
  `n` at some internal balanced-tree node: `F11 11`, `F13 13`, `F17 17`,
  `F31 31`, `T101 105` across orderings (e.g. `T101 SXY_BLOCK` `maxCtx=105`,
  `SLICE_SXY 100`, `MIRROR_IO 101`, `BITREV_TREE 101`).  Root context classes
  are trivially 1 (empty context).
* Cut-rank profiles (`rank[i]` for cuts `i=1..m-1`, canonical `SXY_BLOCK`):
  * `F11`: `[2,3,6,11,11,11,9,7,7,4,2]`
  * `F13`: `[2,4,7,13,13,13,13,9,7,4,2]`
  * `F17`: `[2,3,5,9,17,17,17,17,15,13,12,8,4,2]`
  * `F31`: `[2,4,8,16,31,31,31,27,21,19,15,8,4,2]`
  * `T101`: `[2,4,7,14,27,54,107,107,105,105,103,99,89,69,53,32,16,8,4,2]`
  In `SXY_BLOCK` the cuts spanning the middle fields give rank `n` (or near
  `n` after scalar bits are no longer all present in prefix); `SLICE_SXY` still
  peaks at `n` for `F11/F13/F17/F31` and `104` for `T101`.  `maxBndRk` is
  `T101 107`, `F31 31`, `F17 17`, etc.; fooling-set lower bounds match `rank`
  on the displayed profiles (exact for small, greedy for `>15` ones).
* Balanced-tree node relations similarly have high rank and fooling lower
  bounds: `T101 SXY_BLOCK` `maxNodeRk=105`, `rootRk=105`, `maxNodeFool=105`;
  `SLICE_SXY` `100`; `F31 SXY_BLOCK` `31`; `F17 SXY_BLOCK` `17`.  Exact
  rectangle covers (`<=15` ones, canonical true languages) matched
  `max(rank,fool)` in all 74 displayed computed cut/node rows (e.g. `F11` cuts
  `cov=rank=11` on the scalar/coordinate-spanning cuts), giving matching
  partition and cover lower bounds there.
* Controls: `RAND1`, `GEN_u2/3` have the same high-rank/tree-class profile as
  `TRUE` (no structural weakness); box grammar is small; palindrome controls
  show high `maxBndRk` but tiny explicit CFG.

### 4.3 Parser, witnesses, no spurious cross-combinations

* Exhaustive length-`m` membership for `m<=12`:
  * `F3`: 256 words, accepted 3/3, spurious 0, missed 0;
  * `F5`: 512 words, accepted 5/5, spurious 0, missed 0;
  * `F11`: 4096 words, accepted 11/11, spurious 0, missed 0;
  * `F13`: 4096 words, accepted 13/13, spurious 0, missed 0.
* Target pins across all fixtures × six orderings: `405` targets tested, `405`
  recovered with exact scalar/point and independent `ec_mul` check; every
  mismatched scalar/coordinate full-pin pattern rejected (`TOTALS:
  targets_tested=405, spurious_accept=0`).  For `n<=17`, all `n(n-1)` mismatched
  full-pin pairs per ordering were tested; for `n>17`, deterministic fixed plus
  seeded random targets and invalid pairs were tested.
* Controls: random-permutation and generator-change witness tests all recovered
  exactly with zero spurious accepts (table 4.3 of output, e.g. `T101 RAND1`
  8/8 per ordering; `F31 GEN_u2` 8/8 etc.).  Planted palindrome grammars:
  all valid words accepted, 72--96 single-bit-flip negatives tested per grammar
  rejected, no wrong-length accepts.  Box grammars accepted all sampled valid
  range words and rejected out-of-range samples (e.g. `T101` 8 positive, 3
  negative, zero errors).

### 4.4 Bounded exact CFG synthesis (Z3)

* Sanity control `L={01,10}`, `m=2`: `N=3, L=3` UNSAT, `N=3, L=4` SAT with 4
  productions `(0->1),(1->0),(S->0 1),(S->1 0)` (terminal relabeling), matching
  the exact minimum 4.
* `F3` canonical `SXY_BLOCK` (`3` words length `8`) with 6 pre-registered
  negative words `00011001, 00011100, 01101101, 01011100, 10101101, 11011100`:
  * `N=4`: UNSAT for every `L=4..22` (22 is the maximum possible number of
    terminal+binary productions with 4 topologically ordered nonterminals), so
    no grammar with `<=4` nonterminals exists even on this sample;
  * `N=5`: UNSAT for every `L=4..25`; hence any grammar for this sample needs
    either `>=6` nonterminals or `>=26` productions (within the tested class).
  No SAT candidate or timeout occurred; runtimes were `<0.1 s` per incremental
  query after solver construction.
* Scope: these are bounded statements about the fixed sample and ordered-CNF
  class; they do not prove global lower bounds for `F3`, let alone larger
  fixtures.  Full unrestricted CFG minimization beyond tiny `(N,L)` is not
  feasible here and is not claimed.

---

## 5. Interpretation, caveats, stopping

1. **No natural encoding showed compact exact grammar compression.**  Every
   graph language is linear-in-`n` in minimized DFA/trie/tree-DAG grammar size;
   ordering only changes constant factors (interleavings sometimes reduce DFA
   states by ~10--15% at `T101`, never to sublinear).  The exact substring
   tree-DAG grammar stays ~4n, far above `n^(1/3)` at the tested toy sizes.
2. **Formatting/padding artifact separated.**  The range box control has
   `O(b)` grammar (67 productions at `T101` vs 1116 graph); block-order DFA size
   is permutation-invariant, so any compression in block order is purely
   formatting/range, not graph content.
3. **Controls behave as expected.**  Reversal preserves grammar size; random
   permutations and generator changes stay in the same linear band; planted
   palindrome/recursive controls have explicit `5r`-size CFGs demonstrating
   that the CFG class *can* compress exponentially when recursive structure is
   genuinely present, and that our DFA/tree upper bounds are not universal
   grammar lower bounds.
4. **Lower bounds are local/aligned.**  Exact rank/fooling/cover lower bounds
   are high at balanced cuts/nodes for all true graph languages, but because of
   the palindrome controls these bounds only constrain fixed-split/aligned
   hierarchical decompositions; they cannot rule out an unrestricted CFG with
   cleverly varying split points.  The tiny bounded synthesis probe partially
   probes unrestricted CFGs only at `F3` and very small bounds.
5. **Cost accounting conclusion.**  Any positive route would need public
   construction of an exact grammar of size `L <= B^(1+o(1))` with
   `C_grammar + O(L m^3)` inside `2^(b/3+o(b))` and `O(L m^2)` memory.  None is
   exhibited; both natural upper bounds and observed lower-bound profiles point
   away from such a grammar for the joint scalar-coordinate graph.
6. **No O(n^(1/3)) / ECDLP claim.**  This is a finite toy falsification study;
   it provides negative evidence under the stated encodings/fixtures, not a
   cryptographic algorithm or a theorem of impossibility.

**Stopping decision:** stop this direction as negative/obstructed in the tested
scope (formatting/linear-orbit compression only; no exact compact public
grammar; discovery by general CFG minimization not cheap).  Reopen only with a
specific public grammar family/construction whose size is provably
`B^(1+o(1))` and whose parser/witness exactness is machine-checked at larger
toy scale.

---

## 6. Reproduction

```
cd workspace
python hierarchical_grammar_toy.py
```

Deterministic (seed `20261216`), runtime ~43 s on the recorded run (Python
3.13.14; stdlib only plus optional Z3 for Section 5).  Output is written to
`hierarchical_grammar_output.txt`.  Files added by this study:

* `HIERARCHICAL_GRAMMAR_OPTION.md` (this note),
* `hierarchical_grammar_toy.py` (exact implementation),
* `hierarchical_grammar_output.txt` (exact recorded output).

No existing files were modified.  No O(n^(1/3)) / ECDLP claim.

## Audit note (`HIERARCHICAL_GRAMMAR_AUDIT.md`, negative/stopped stands tested scope)

Rerun753 lines zero substantive differences (~59.3s vs43.31 recorded,18 timing
lines). Independent recomputation matches DFA86/160/252/1116,ENUM112/208/373/
1715,TREE43/77/123/418, box T101 38/67 vs1009/1116,7x6,exact grammars,
reversal/block covariance,405/405 targets0 spurious, exhaustive canonical
membership0/0, palindromes5r prod/4r NTs DFA66/131/517,Z3 sanity+F3 N4 19 rows
and N5 22 rows UNSAT. Corrections:
1. Palindrome "balanced-cut" claims false: PAL_R7 rank128 cut is fixed linear
   cut i=7=r=m/3, not balanced; root cut and all balanced-tree node ranks only
   4/8/16 not n. Fix option lines23-26/159-163/385-389,output206-208,log184.
2. Context-class counts are diagnostics not lower bounds: PAL_R7 maxNodeCtx32
   but exact grammar28 NTs; remove "Balanced context lower bounds"(option196).
   Rectangle rank/fool/cover at fixed cuts/nodes remain valid aligned bounds.
3. Exact-cover count107 not74:37 cuts+70 tree nodes all107 match max(rank,fool);
   independent exact partition search confirms cover=partition=max(rank,fool) all
   107. But stated inference cov=M=>partition=M invalid as written (rank<=cover
   <=partition; state lower bound or cite partition check). Fix option278-285/
   output219-220.
4. Numeric ranges: prod_DFA/ENUM .651-.920 canonical but .615-.958 across all
   TRUE orderings not.65-.8/.65-.92; tree-DAG3.69-4.67n canonical but3.65-5.20n
   all; T101 interleaving DFA reduction max~10.2% not10-15%(~17% at F31); F13
   SLICE_SXY peaks12 not13.
5. Minor scope: exhaustive membership canonical SXY_BLOCK only; recorded
   palindrome membership r4/5 only(R7 independently exact); GEN_u3 never witness-
   tested; one T101 RAND1 ordering7/7 not8/8; invalid mismatch pairs n>17 random
   only; clarify CNF-only acyclicity. No O(n^(1/3))/ECDLP claim.
