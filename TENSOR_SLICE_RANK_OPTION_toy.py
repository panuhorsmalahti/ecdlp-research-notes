#!/usr/bin/env python3
"""Tiny exact slice-rank / support-count toy for TENSOR_SLICE_RANK_OPTION.md.

Exact slice rank of 3x... tensors is computed by enumerating all subspaces of
the dual coordinate spaces and using the Tao-Sawin dual characterisation:
sr(T) = n1+n2+n3 - max(dim U1+dim U2+dim U3), where T vanishes on U1 x U2 x U3.
Feasible only for tiny dimensions/fields (q=2,n<=4; q=3,n<=3 here).
Everything is deterministic and takes only a few seconds.
No existing repository file is read or modified.
"""
import itertools
import random
import time
import numpy as np


def rref_rows(rows, q):
    M = [list(r) for r in rows]
    m = len(M)
    n = len(M[0]) if m else 0
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if M[i][c] % q), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = pow(M[r][c] % q, -1, q)
        M[r] = [(x * inv) % q for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] % q:
                f = M[i][c] % q
                M[i] = [(M[i][j] - f * M[r][j]) % q for j in range(n)]
        r += 1
        if r == m:
            break
    return tuple(tuple(M[i]) for i in range(r))


def all_subspaces(n, q):
    """All subspaces of GF(q)^n as tuples of RREF basis rows, grouped by dim."""
    vecs = [v for v in itertools.product(range(q), repeat=n) if any(v)]
    subs = {tuple()}
    frontier = {tuple()}
    while frontier:
        nxt = set()
        for S in frontier:
            for v in vecs:
                R = rref_rows(list(S) + [v], q)
                if R not in subs:
                    subs.add(R)
                    nxt.add(R)
        frontier = nxt
    bydim = {}
    for S in subs:
        bydim.setdefault(len(S), []).append(S)
    return bydim


_SUB_CACHE = {}


def get_subs(q, shape):
    key = (q, tuple(shape))
    if key not in _SUB_CACHE:
        _SUB_CACHE[key] = [all_subspaces(n, q) for n in shape]
    return _SUB_CACHE[key]


def vanishes_on(T, b1, b2, b3, q):
    if len(b1) == 0 or len(b2) == 0 or len(b3) == 0:
        return True
    A = np.array(b1, dtype=np.int64)
    X = np.tensordot(T, A, axes=([0], [1]))
    X = np.tensordot(X, np.array(b2, dtype=np.int64), axes=([0], [1]))
    Y = np.tensordot(X, np.array(b3, dtype=np.int64), axes=([0], [1]))
    return not np.any(Y % q)


def slice_rank_3(T, q):
    """Exact 3-tensor slice rank over GF(q); T entries reduced mod q."""
    T = np.asarray(T, dtype=np.int64) % q
    shape = T.shape
    by1, by2, by3 = get_subs(q, shape)
    N = sum(shape)
    items = []
    for d1, L1 in by1.items():
        for d2, L2 in by2.items():
            for d3, L3 in by3.items():
                items.append((d1 + d2 + d3, L1, L2, L3))
    items.sort(key=lambda z: -z[0])
    for tot, L1, L2, L3 in items:
        for b1 in L1:
            for b2 in L2:
                # quick pre-contraction for this pair
                if len(b1) == 0 or len(b2) == 0:
                    return N - tot
                A = np.array(b1, dtype=np.int64)
                X = np.tensordot(T, A, axes=([0], [1]))
                X = np.tensordot(X, np.array(b2, dtype=np.int64), axes=([0], [1]))
                for b3 in L3:
                    if len(b3) == 0:
                        return N - tot
                    Y = np.tensordot(X, np.array(b3, dtype=np.int64), axes=([0], [1]))
                    if not np.any(Y % q):
                        return N - tot
    return N


def tensor_sum(S, N, R, q):
    B = len(S)
    T = np.zeros((B, B, B), dtype=np.int64)
    for i, a in enumerate(S):
        for j, b in enumerate(S):
            for k, c in enumerate(S):
                if (a + b + c - R) % N == 0:
                    T[i, j, k] = 1
    return T


def sols3(S, N, R):
    return [(a, b, c) for a in S for b in S for c in S if (a + b + c - R) % N == 0]


def count_solutions_m(S, N, R, m):
    out = 0
    for tup in itertools.product(S, repeat=m):
        if sum(tup) % N == R:
            out += 1
    return out


def full_group_tensor(G, q):
    idx = {g: i for i, g in enumerate(G)}
    n = len(G)
    T = np.zeros((n, n, n), dtype=np.int64)
    for i, a in enumerate(G):
        for j, b in enumerate(G):
            c = tuple((a[t] + b[t]) % 2 for t in range(len(a))) if isinstance(a, tuple) else (a + b) % n
            T[i, j, idx[c]] = 1
    return T


def main():
    t0 = time.time()
    print("TENSOR_SLICE_RANK_OPTION toy: exact tiny slice ranks + support counts")
    print("Exact 3-tensor slice rank = Tao-Sawin subspace-enumeration value over GF(q).")
    print()

    print("A. Full-group addition tensors T(x,y,z)=1[x+y+z=0] (tiny)")
    for q in (2, 3):
        for n in (2, 3):
            G = list(range(n))
            T = full_group_tensor(G, q)
            sr = slice_rank_3(T, q)
            print(f"  cyclic Z/{n}, GF({q}): exact sr={sr} (|G|={n})")
    G4 = list(range(4))
    sr = slice_rank_3(full_group_tensor(G4, 2), 2)
    print(f"  cyclic Z/4, GF(2) [char divides order]: exact sr={sr} (|G|=4)")
    G22 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    sr = slice_rank_3(full_group_tensor(G22, 2), 2)
    print(f"  elementary abelian Z/2 x Z/2, GF(2) [defining char]: exact sr={sr} (|G|=4)")
    print("  Controls: diagonal tensors diag(1,...,1) on n=3 over GF(2),GF(3) give sr=3;")
    Td = np.zeros((3, 3, 3), dtype=np.int64)
    for i in range(3):
        Td[i, i, i] = 1
    print(f"    recheck: {slice_rank_3(Td, 2)}, {slice_rank_3(Td, 3)}; single-edge sr=1")
    print()

    print("B. Interval S={0,...,B-1} inside Z/N (N=101, no wrap), target R")
    for q, B in ((2, 3), (2, 4)):
        S = list(range(B))
        vals = [0, 2, 3, 4, 6] if B == 3 else [0, 3, 4, 5, 6, 7, 9, 12]
        for R in vals:
            T = tensor_sum(S, 101, R, q)
            sr = slice_rank_3(T, q)
            print(f"  B={B}, GF({q}), R={R:2d}: #solutions={len(sols3(S,101,R)):2d}, exact sr={sr}")
    print("  (central targets have dense triangular families; exact sr reaches B; edge R gives 1 or 0)")
    print()

    print("C. Random S subset Z/N, B=3, GF(3), 4 seeded trials per N")
    rng = random.Random(20261215)
    for N in (7, 11, 13, 17, 23, 29):
        vals = []
        for _ in range(4):
            S = rng.sample(range(N), 3)
            R = rng.randrange(N)
            M = len(sols3(S, N, R))
            sr = slice_rank_3(tensor_sum(S, N, R, 3), 3) if M else 0
            vals.append((M, sr))
        print(f"  N={N:2d} (critical N~B^3=27): (#solutions, exact sr) = {vals}")
    print()

    print("D. Random S subset Z/N, B=4, GF(2), seeded trials per N")
    rng = random.Random(20261216)
    for N, trials in ((13, 3), (67, 5)):
        vals = []
        for _ in range(trials):
            S = rng.sample(range(N), 4)
            R = rng.randrange(N)
            M = len(sols3(S, N, R))
            sr = slice_rank_3(tensor_sum(S, N, R, 2), 2) if M else 0
            vals.append((M, sr))
        label = "dense" if N == 13 else "~B^3 critical"
        print(f"  N={N:2d} ({label}): (#solutions, exact sr) = {vals}")
    print()

    print("E. Subgroup / coset controls in Z/9, B=3, GF(2) and GF(3)")
    for q in (2, 3):
        cases = [("H={0,3,6}, R=0", [0, 3, 6], 0),
                 ("H={0,3,6}, R=1 (unreachable)", [0, 3, 6], 1),
                 ("coset {1,4,7}, R=3 (1+1+1)", [1, 4, 7], 3)]
        for name, S, R in cases:
            M = len(sols3(S, 9, R))
            sr = slice_rank_3(tensor_sum(S, 9, R, q), q) if M else 0
            print(f"  GF({q}) {name}: #solutions={M}, exact sr={sr}")
    print()

    print("F. 6SUM fixed-target support counts, small random controls (upper bound pr,sr <= min(B,M))")
    rng = random.Random(20261217)
    B = 4
    N = 4099  # prime, about B^6=4096
    S = rng.sample(range(N), B)
    triples = list(itertools.product(S, repeat=3))
    sums = {}
    for t in triples:
        sums.setdefault(sum(t) % N, []).append(t)

    # distribution of ordered 6-tuples over all targets (B=4 => 4096 tuples)
    dist6 = {}
    for tup in itertools.product(S, repeat=6):
        R = sum(tup) % N
        dist6[R] = dist6.get(R, 0) + 1

    def stats(R):
        M = dist6.get(R, 0)
        # rank of the 3|3 flattening (number of represented rows/columns)
        Mflat = sum(len(sums.get((R - s) % N, [])) for s in sums)
        return M, Mflat

    print(f"  S={sorted(S)}, N={N}; 3|3 flatten rank=#paired triple sums")
    print(f"  reachable targets |6S|={len(dist6)}/{N} (coverage {len(dist6)/N:.4f}); sum of ordered multiplicities={sum(dist6.values())}")
    nz = 0
    for trial in range(8):
        R = rng.randrange(N)
        M, Mflat = stats(R)
        nz += (M > 0)
        print(f"  uniform random target {trial+1}: M={M}, 3|3 flatten rank={Mflat}, trivial sr/pr upper=min(B,M)={min(B,M)}")
    print(f"  uniform random targets nonzero: {nz}/8 (expected {8*len(dist6)/N:.2f} at tiny B)")
    for trial in range(3):
        R = sum(rng.choice(S) for _ in range(6)) % N
        M, Mflat = stats(R)
        print(f"  constructed target {trial+1}: R=sum of 6 sampled elements: M={M}, 3|3 flatten rank={Mflat}, sr/pr upper=min(B,M)={min(B,M)}")
    print()

    print("G. Runtime and scope")
    print(f"  total wall time ~ {time.time()-t0:.2f} s")
    print("  Exact values are for the indicated small GF(2)/GF(3) tensors only.")
    print("  No exact slice/partition rank for 6-tensors or cryptographic sizes was computed.")


if __name__ == "__main__":
    main()
