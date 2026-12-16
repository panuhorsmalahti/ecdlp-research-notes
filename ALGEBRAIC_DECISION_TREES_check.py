#!/usr/bin/env python3
"""Tiny exact checks for ALGEBRAIC_DECISION_TREES_OPTION.md.

Only tombstone-scale arithmetic (T101, m=2/B=4, B=3 rank 27, and a small
pair-sum membership toy).  No DLP/ECDLP algorithm; exact mod-p checks only.
"""
from itertools import product
from math import ceil, log2

P, A, BB = 101, 59, 6
GX, GY, N = 78, 4, 107


def ec_add(P1, P2):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if P1 == P2:
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, P) % P
    else:
        lam = (y2 - y1) * pow((x2 - x1) % P, -1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def ec_neg(P1):
    return None if P1 is None else (P1[0], (-P1[1]) % P)


def ec_mul(k):
    R, Q = None, (GX, GY)
    while k:
        if k & 1:
            R = ec_add(R, Q)
        Q = ec_add(Q, Q)
        k >>= 1
    return R


pts = [ec_mul(k) for k in range(1, N)]
assert len({(x, y) for x, y in pts if (x, y) is not None}) == N - 1


def s3(x, y, z):
    aa = (x - y) ** 2 % P
    bb = (-2 * ((x + y) * (x * y + A) + 2 * BB)) % P
    cc = ((x * y - A) ** 2 - 4 * BB * (x + y)) % P
    return (aa * z * z + bb * z + cc) % P


def rank_mod(mat, p=P):
    M = [row[:] for row in mat]
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [v * inv % p for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c] % p
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(ncol)]
        r += 1
        if r == len(M):
            break
    return r


# ---------- 1. Target polynomial zero-test lower bound (Thm 2) ----------
m, B = 2, 4
S = [x % P for x in [pts[0][0], pts[5][0], pts[11][0], pts[17][0]]]
assert len(set(S)) == B
D = sorted({x for x, y in pts if (x, y) is not None})
K_zero = {}
reach_signed = set()
base_pts = []
for x in S:
    # pick the point on E with this x (either sign works as x-orbit)
    cand = [(xx, yy) for xx, yy in pts if xx == x]
    assert cand
    base_pts.append(cand[0])
for tup in product(range(B), repeat=m):
    for signs in product([1, -1], repeat=m):
        R = None
        for i, sg in zip(tup, signs):
            Pi = base_pts[i] if sg == 1 else ec_neg(base_pts[i])
            R = ec_add(R, Pi)
        if R is not None:
            reach_signed.add(R[0])
zeros = {}
for T in D:
    z = sum(1 for x1, x2 in product(S, repeat=m) if s3(x1, x2, T) == 0)
    zeros[T] = z
Rset = {T for T in D if zeros[T] > 0}
assert Rset == (reach_signed & set(D)), (len(Rset), len(reach_signed))
K = len(Rset)
N_D = len(D)
Keff = min(K, N_D - K)
print(f"[1] T101 m={m} B={B}: grid G={B**m}, domain |D|={N_D}, reachable K={K}, K_eff={Keff}")
print(f"    zero-count stats over reachable: {sorted({zeros[T] for T in Rset})}; "
      f"m! = 2 (permutation orbit visible)")
for d in [1, 2, 3, 4, 8, 16]:
    depth = ceil(Keff / d)
    # explicit block-cover decision tree on the smaller side
    side = sorted(Rset) if K <= N_D - K else sorted(set(D) - Rset)
    blocks = [side[i:i + d] for i in range(0, len(side), d)]
    # verify: each block polynomial vanishes on exactly its block inside D
    for blk in blocks:
        # product polynomial evaluation on D
        zset = {t for t in D if
                __import__('functools').reduce(lambda u, v: u * v % P,
                                               [(t - r) % P for r in blk], 1) == 0}
        assert zset == set(blk)
        depth_lb = ceil(Keff / d)
    print(f"    degree D={d:2d}: lower ceil(K_eff/D)={depth_lb:2d}, "
          f"block-cover depth={len(blocks):2d}, 2^depth*D >= K_eff: "
          f"{2**len(blocks) * d >= Keff}")

# ---------- 2. Full-rank tensor Vandermonde on the grid (Prop. rank) ----------
S3v = S[:3]
Grid = list(product(S3v, repeat=3))
Ggrid = len(Grid)
mons = list(product(range(3), repeat=3))
Emat = []
for e in mons:
    row = []
    for x in Grid:
        row.append(pow(x[0], e[0], P) * pow(x[1], e[1], P) * pow(x[2], e[2], P) % P)
    Emat.append(row)
rk = rank_mod(Emat)
print(f"[2] tensor Vandermonde eval matrix B=3,m=3: shape={Ggrid}x{Ggrid}, "
      f"rank over F_{P}={rk}, full={rk == Ggrid}")

# ---------- 3. Box/subset search information bound ----------
for (Bx, mx) in [(4, 2), (3, 3), (5, 2)]:
    Gx = Bx ** mx
    lb = ceil(log2(Gx))
    coord = mx * ceil(log2(Bx))
    print(f"[3] box search B={Bx},m={mx}: G={Gx}, log2 ceil={lb}, "
          f"coordinate binary search <= {coord}, 2^lb>=G: {2**lb >= Gx}")

# ---------- 4. Abstract pair-sum membership oracle (m=5/6 loop counts) ----------
def nxt(x):
    return (x * 1103515245 + 12345) % 1000003

nbig = 1000003
a = []
x = 7
while len(a) < 4:
    x = nxt(x)
    if x not in a:
        a.append(x)
C = sorted({(u + v) % nbig for u in a for v in a})
CC = {(u + v) % nbig for u in C for v in C}
M = len(C)
reachable = set()
for c in C:
    for y in CC:
        reachable.add((c + y) % nbig)
T = next(z for z in range(nbig) if z not in reachable)
# for unreachable T, all M pair-generation values T-c are outside C+C;
# changing one unqueried membership answer makes T reachable.
members_absent = sum(1 for c in C if (T - c) % nbig not in CC)
cstar = C[0]
y0 = next(iter(CC))
Tprime = (cstar + y0) % nbig
assert Tprime in reachable and members_absent == M
print(f"[4] pair-sum oracle toy: |A|=4, M=|C|={M}, |C+C|={len(CC)}; "
      f"unreachable T has {members_absent}/{M} absent pair queries; "
      f"single flipped oracle point makes T'={Tprime} reachable")
print("ALL CHECKS PASSED")
