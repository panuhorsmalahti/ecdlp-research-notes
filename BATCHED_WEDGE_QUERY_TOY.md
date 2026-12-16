# Batched multi-target wedge pair-root query (m=6, toys)

Code: `batched_wedge_query_toy.py` · output: `batched_wedge_query_output.txt`
(uses helpers from `wedge_line_incidence_toy.py`).

## Mechanism

From the wedge identity and `S3(c,T,U)` splitting:

```
T is 6-decomposable  <=>  X4 intersects Wset(T),
X4       = { w : S3(a,b,w)=0 for some a,b in C }      (TARGET-INDEPENDENT)
Wset(T)  = { w : S3(c,T,w)=0 for some c in C }        (<= 2N values)
```

`X4` has ~`N^2` values in the sparse regime; `Wset(T)` has <=`2N` values.
Per-target L3 (`query_root_membership`) enumerates all `N(N+1)/2` pairs
`(a,b)` for every target.  Batching `T` targets instead:

1. Build one hash map `w -> [target indices j with w in Wset(T_j)]`
   (<=`2NT` entries, memory `O(NT)`); cost `O(TN)` quadratic root solves.
2. Enumerate every unordered pair `a<=b in C` **once**; compute the <=2 roots
   `w` of `S3(a,b,W)=0`; look up `w` in the union map and mark all matching
   targets.

Total time `O(N^2 + TN)` field ops **once for all T targets**, memory
`O(NT)` (no `N^2` `X4` table stored).  At `T~B` (one target per relation
attempt; `N~B^2`): time `O(N^2)=B^4=n^{2/3}` at `beta=1/6`, memory
`O(BN)=B^3=n^{1/2}`.

## Measured verification (all mismatches 0)

| fixture | B | `|C|` | targets | found | brute-checked | batched pairs | per-target pairs | pair speedup | union keys | `N^2` table |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| T101 | 3 | 9 | 24 | 8 | 24 | 45 | 1080 | 24.0x | 53 | 81 |
| T101 | 4 | 14 | 8 | 8 | 8 | 105 | 840 | 8.0x | 53 | 196 |
| T211 | 3 | 9 | 24 | 8 | 24 | 45 | 1080 | 24.0x | 107 | 81 |
| T1009 | 3 | 9 | 24 | 11 | 0 (cross-check) | 45 | 1080 | 24.0x | 268 | 81 |

Batched results matched per-target L3 for every target and brute `R6`
reachability where `p<=211`; T101 B=4 had all curve x-coordinates reachable
(saturated) so only 8 reachable targets were available.

## Space-time accounting and comparison

For `T` targets and `N~B^2`:

* **Per-target L3**: time `T*N^2`, memory `O(N)` (plus `Wset`).
* **Full X4 hash table**: preprocess `N^2`, memory `N^2`; per target query
  `O(N)` (scan `Wset`); time `N^2 + TN`, memory `N^2`.
* **Batched streaming (this script)**: time `N^2 + TN`, memory `TN`.
  At `beta=1/6`, `T~B`: time `n^{2/3}`, memory `n^{1/2}`.  This matches the
  generic 3+3 meet-in-the-middle resources (3-sum table size `B^3=n^{1/2}`,
  per-target scan `B^3`, attempts `~B`, total `B^4=n^{2/3}`).
* **Optimizing factor-base exponent** (early-stop scan correction).  For a
  full `j`-sum table and early-stop scanning of `(6-j)`-sums, expected
  scanned entries per relation is `n/B^j` (failed targets exhaust the table),
  so total is `max(B^j, n/B^{j-1}) = max(n^{jb}, n^{1-(j-1)b})`, balanced at
  `b=1/(2j-1)` with exponent `j/(2j-1)`:
  - batched streaming (4+2 split): total `max(n^{4b}, A*n^{2b})`; at
    `b=1/7` (sparse) `n^{4/7}` (matches full 4-sum table);
  - generic 3+3 full table: `max(n^{3b}, n^{1-2b})` balances at `b=1/5`
    giving **`n^{3/5}`** (not `n^{2/3}`).  The `n^{2/3}` value is only the
    fixed `b=1/6` (or full-scan-per-target) cost; the earlier "b=1/5 invalid
    saturated" correction overcounted by forcing a full `B^3` scan per
    target.  At `b=1/5`, a random target has many triple-sum pairs, so early
    stop needs only `~n/B^3 = B^2` scanned entries; failed attempts are
    included and asymptotically rare at the optimal constants.  Thus at
    fixed arity `m=6`, 3+3 gives `n^{3/5}`, while 4+2 (`n^{4/7}`), 5+1
    (`n^{5/9}`) and 6+0 full table (`n^{6/11}`) are better; the best fixed
    `m=6` generic table remains `n^{6/11}`.  See
    `SATURATED_MITM36_CORRECTION.md`.
* **Target cube root `n^{1/3}=B^2`**: would require total work `B^2` at
  `b=1/6`, i.e. per-target `O(B)=O(N^{1/2})` after `O(N)` preprocessing
  (conditional 6SUM/3SUM-Indexing barriers apply), or a new table tradeoff
  beating `B^4` total; still open.

## Verdict

Multi-target batching is a real toy-verified improvement over separate
per-target queries (pair enumeration shared once; 24x fewer pair checks for
24 targets) and trades the full `N^2` table for `O(TN)` memory, but it does
**not** change the optimal exponent (`n^{4/7}` for the 4+2 split; generic
3+3 fixed-`m=6` is `n^{3/5}` optimized / `n^{2/3}` at fixed `b=1/6`; full
6-sum table is `n^{6/11}`) nor approach `n^{1/3}`.  The exact wedge identity yields a
strong circuit/representation compression and cleaner algorithms, but no
sub-`N^2`-per-target/ sub-`B^4`-total breakthrough was found.
