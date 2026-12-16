# 3SUM/kSUM-Indexing tradeoffs specialized to `C=V+V` and full-cost accounting

Code: `sum_indexing_tradeoffs_toy.py` · output: `sum_indexing_tradeoffs_output.txt`

References checked (15 Dec 2026):
- 3SUM-Indexing definition and conjectures: Dinur–Golovnev, *Improved
  Time-Space Tradeoffs for 3SUM-Indexing*, arXiv:2512.04258v2 / ICALP 2026.
  In that literature, 3SUM-Indexing preprocesses a list `A` of size `n` and a
  query asks for a **pair** `a_i+a_j=y` (equivalently, it is 2SUM-Indexing);
  trivial tradeoffs are `(S,T)=(O(n),O(n))` (sorted list) and
  `(O(n²),O(1))` (full sumset `A+A`).
- Fiat–Naor tradeoff for 3SUM-Indexing: `S=O~(n^{2-δ/3})`, `T=O~(n^δ)`
  (`T S^3=O~(n^6)` on the k=3 curve).
- Dinur–Golovnev Theorem 1: for `0≤δ≤1`, space `S=O~(n^{2.5-δ})`, query
  `T=O~(n^δ)` (`T S=O~(n^{2.5})`), improving on Fiat–Naor/trivial in the
  range `n^{3/2} ≪ S ≪ n^{7/4}`; preprocessing time `O~(n²)` for k=3.
- General kSUM-Indexing (Theorem 2): `S=O~(n^{k-0.5-δ})`, `T=O~(n^δ)`,
  trivial `S=O~(n^{k-2})`, `T=O~(n)`, Fiat–Naor `S=O~(n^{k-1-δ/3})`,
  `T=O~(n^δ)`; **preprocessing time is `O~(n^{k-1})`** (Section 3.2/6).
  (Here k−1 list elements sum to the query.)

## Part A — empirical toy: `C=V+V` vs random control in `Z/M`

`M` prime, `M ~ B^6` (large universe to avoid saturation); `V` random `B`
elements; `C=V+V` (unordered sums, `N≈B²/2`); random control list same `N`.
Build all unordered pair sums of the list and count distinct keys.

| B | N | `C=V+V` pairs | distinct | ratio | random pairs | distinct | ratio | rand/C distinct |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 4 | 10 | 55 | 35 | 0.636 | 55 | 55 | 1.000 | 1.57 |
| 5 | 15 | 120 | 70 | 0.583 | 120 | 120 | 1.000 | 1.71 |
| 6 | 21 | 231 | 126 | 0.545 | 231 | 230 | 0.996 | 1.83 |
| 8 | 36 | 666 | 330 | 0.495 | 666 | 666 | 1.000 | 2.02 |
| 10 | 55 | 1540 | 715 | 0.464 | 1540 | 1540 | 1.000 | 2.15 |
| 12 | 78 | 3081 | 1365 | 0.443 | 3081 | 3078 | 0.999 | 2.26 |

For `C=V+V`, a pair of elements of `C` is a 4-multiset of `V`, so distinct
pair-sum keys are at most `C(B+3,4)≈B^4/24` vs `≈B^4/8` unordered pairs of
`C`; the ratio tends to **1/3** (values 0.636→0.443; approaching 1/3 at tiny
B).  Random control ratio ≈1.  **Constant-factor only; slopes of pairs and
distinct keys are both ~N² in `B` (4 in B).**

Toy 3SUM query cost (exists `a,b,c∈L` with `a+b+c=t`, 20 queries):
B=4,6,8 (`N=10,21,36`): pair-table query `O(N)` was 6.2×/12.0×/23.4× faster
than no-table `O(N²)`; hits 20/20 both.  Expected `O(N)` vs `O(N²)`.

## Part B — asymptotic full-cost accounting for m=6 relation collection

Factor base `B=n^b` x-orbits; pair-sum list `C` size `N=B²=n^{2b}`.
Targets/attempts for `B` relations: `A = n^{max(b, 1-5b)}` (sparse `b≤1/6`,
saturated `b>1/6`).  Total time is build time plus expected query time:
`A*Q` applies to full scans (worst case / fixed `b=1/6`); for full j-sum
tables with early-stop scanning, expected scanned entries per relation is
`n/B^j` including failed targets that exhaust the table, so
`total = max(B^j, n/B^{j-1})`, balanced at `b=1/(2j-1)` with exponent
`j/(2j-1)`.  Preprocessing TIME is counted, not just space.  (`P_time`/`Q`
exponents in `n`; `space` also.)

| scheme | best total exp | best b | space exp | sub-rho? |
|---|--:|--:|--:|:--:|
| no-table 3SUM on C (sorted/hash C) | 0.8333 | 1/6 | 0.3333 | no |
| trivial pair table on C (`P=N²`, `Q=N`) | 0.5714 | 1/7 | 0.5714 | no |
| full 3-sum table on S + early-stop scan 3-sums (3+3) | 0.6000 | 1/5 | 0.6000 | no |
| full 4-sum table on S + scan 2-sums | 0.5714 | 1/7 | 0.5714 | no |
| full 5-sum table on S + scan 1-sums | 0.5556 | 1/9 | 0.5555 | no |
| full 6-sum table on S | 0.5455 (6/11) | 1/11 | 0.5455 | no |
| offline batched wedge streaming (`P=N²` time, `Q=N`; memory `A·N`) | 0.5714 | 1/7 | 0.5714 | no |
| Fiat–Naor k=4 on C (`P_time=N³=N^{k-1}`, `S=N^{3-δ/3}`, `T=N^δ`) | 0.5455 (δ=0) | 1/11 | 0.5455 | no |
| Dinur–Golovnev k=4 on C (`P_time=N³`, `S=N^{3.5-δ}`, `T=N^δ`, δ∈[.75,1]) | 0.6316 (δ=.75) | 0.1053 | 0.5789 | no |
| Fiat–Naor k=3 on C via `≤2N` 2SUM queries (`P_time=N²`, `S=N^{2-δ/3}`, `T_q=N^δ`) | 0.5714 (δ=0) | 1/7 | 0.5714 | no |
| Dinur–Golovnev k=3 on C via 2N 2SUM queries (`P_time=N²`, `S=N^{2.5-δ}`, `T_q=N^δ`, δ∈[.75,1]) | 0.7500 (δ=.75) | 1/6 | 0.5833 | no |

**Correction (early-stop scanning; supersedes the earlier saturation note).**
For fixed arity `m=6`, a full table of `j`-sums (`j=3..6`) with early-stop
scanning of the complementary `(6-j)`-sums costs
`build B^j + B*(n/B^j) = B^j + n/B^{j-1}` (expected scanned entries per
relation `n/B^j`, including failed targets that exhaust the table).  Balancing
`jb = 1-(j-1)b` gives `b=1/(2j-1)` and total exponent `j/(2j-1)`:
`j=3 -> 3/5` at `b=1/5`, `j=4 -> 4/7` at `b=1/7`, `j=5 -> 5/9` at `b=1/9`,
`j=6 -> 6/11` at `b=1/11`.  The earlier correction to `n^{2/3}` for `j=3`
assumed a full `B^3` scan for every target even when `B^6/n >> 1` and the
first match occurs after `~n/B^3` scanned entries; the naive `A*Q` formula
with full scan `Q=B^3` gives `2/3` at fixed `b=1/6` (and `4/5` at `b=1/5`
with `A=B`), but the optimized early-stop protocol balances at `b=1/5` and
gives **`n^{3/5}`** for fixed-`m=6` 3+3.  Numerically this equals the
3-summand full-table exponent, but it is valid here for `m=6` 3+3; the
warning is only that it does not follow from the full-scan-per-target
accounting.  For fixed `m=6`, the best full-table exponent is still
`6/11=0.5455` (`j=6`).  See `SATURATED_MITM36_CORRECTION.md` and
`saturated_mitm36_toy.py`.

**Other conclusions.**
- Known 3SUM-Indexing tradeoffs applied to the list `C` do not beat rho
  (`0.5`) or even the full 6-sum table (`6/11`); Fiat–Naor k=4 ties the full
  table only at `δ=0` (space = all triples = `N³`), and Dinur–Golovnev's
  improved space/query range is worse in full-cost total because of its
  `O~(N³)` preprocessing time for k=4 (and for k=3 via 2N queries best is
  the pair-table `4/7`).
- `C=V+V` gives a real ~3× reduction in distinct pair-table keys (4-multiset
  regrouping) but no exponent improvement; the structure is already captured
  by the wedge/root-membership algorithms.
- No preprocessed data-structure tradeoff reaches `P+BQ=o(B^4)` or the
  cube-root target; the generic 6-sum table/full-table exponents approach
  `1/2` only as arity grows, and fixed `m=6` bottoms at `6/11`.
