"""Tiny independent checks for ZERO_MINOR_ATTACK_REVIEW.md.

No third-party packages. Runtime < 2 s.
1. Recompute the paper's binomial probability models vs the distinct-candidate count.
2. Exact toy zero-minor <-> relation check on E/F_101, n=109, n'=2, l=6.
"""
from math import comb, log2, exp, log1p, floor
from itertools import combinations

# ---------------------------------------------------------------- probability
def p_succ_product(L, lp, d, kind):
    """Paper-type Poisson exponent using C(lp+d,d) ('d') or C(lp+d,d-1) ('d-1')."""
    p = 2 ** L
    c1 = comb(lp + d, d if kind == 'd' else d - 1)
    c2 = comb(lp, d)
    q = (p - 2 * d + 1) / (p * (p - d + 1))
    lam = -c1 * c2 * log1p(-q)
    return 1.0 - exp(-lam), lam

def p_succ_effective(L, lp, d):
    """Distinct Q-subsets reachable for one a: R=b union X, |R|=lp, |R cap second half|<=d."""
    p = 2.0 ** L
    N = sum(comb(lp, j) ** 2 for j in range(d + 1))
    lam = N / p                      # first-moment/Poisson heuristic
    return 1.0 - exp(-lam), lam, N

print("== Table 2 rows: paper value vs product(d), product(d-1), distinct N_eff ==")
for L, d, lp, paper in [(100,17,60,0.98464),(102,18,60,0.99999),(110,19,66,1.0),
                        (120,20,72,0.99535),(125,20,78,0.98227)]:
    pd, ld = p_succ_product(L, lp, d, 'd')
    pm, lm = p_succ_product(L, lp, d, 'd-1')
    pe, le, N = p_succ_effective(L, lp, d)
    print(f"L={L:3d} d={d:2d} lp={lp:2d} paper={paper:.5f} | "
          f"prod(d)={pd:.6f} prod(d-1)={pm:.5f} | N_eff={le:.3g} -> {pe:.5f}")

print("\n== Table 3 rows: l'=1.5 L, paper min d vs product(d) vs N_eff ==")
for L, d in [(150,15),(250,24),(500,47),(530,50)]:
    lp = int(1.5 * L)
    pd, ld = p_succ_product(L, lp, d, 'd')
    pe, le, N = p_succ_effective(L, lp, d)
    print(f"L={L:3d} lp={lp:3d} d={d:2d} | prod(d) exponent={ld:.3g} prob={pd:.5f} | "
          f"N_eff exponent={le:.3g} prob={pe:.4f}")

print("\n== Asymptotic per-a work / success exponent (entropy model) ==")
H = lambda x: -x*log2(x) - (1-x)*log2(1-x)
g = lambda x: (1+x)*log2(1+x) + (1-x)*log2(1-x)
for x in [0.01, 0.05, 0.1, 0.2, 0.28]:
    alpha = 1/(2*H(x))               # boundary N_eff ~ p
    delta = alpha*x
    print(f"x=d/lp={x:4.2f} alpha={alpha:7.3f} delta={delta:6.4f} "
          f"work exponent 1+alpha*g(x)={1+alpha*g(x):.4f}")

# ---------------------------------------------------------------- toy field / EC
QMOD = 101
AA, BB, ORD = 5, 39, 109              # E: y^2 = x^3 + 5x + 39 over F_101, #E = 109 prime

def inv(a):
    return pow(a % QMOD, QMOD - 2, QMOD)

def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1, x2, y2 = P[0], P[1], Q[0], Q[1]
    if x1 == x2 and (y1 + y2) % QMOD == 0:
        return None
    if P == Q:
        s = ((3 * x1 * x1 + AA) * inv(2 * y1)) % QMOD
    else:
        s = ((y2 - y1) * inv(x2 - x1)) % QMOD
    x3 = (s * s - x1 - x2) % QMOD
    y3 = (s * (x1 - x3) - y1) % QMOD
    return (x3, y3)

def mul(k, P):
    R = None
    while k:
        if k & 1: R = add(R, P)
        P = add(P, P); k >>= 1
    return R

def points_on_curve():
    pts = []
    for x in range(QMOD):
        rhs = (x*x*x + AA*x + BB) % QMOD
        for y in range(QMOD):
            if y*y % QMOD == rhs:
                pts.append((x, y))
    return pts

pts = points_on_curve()
print(f"\n== Toy E/F_101: order={len(pts)+1}, generator search on curve with {len(pts)} affine pts ==")
# any affine point is a generator because ORD is prime and curve order=ORD
G = pts[0]
assert mul(ORD, G) is None and all(mul(k, G) is not None for k in range(1, ORD))

# ------------------------------ linear algebra mod QMOD
def rref(A):
    A = [row[:] for row in A]
    m, n = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(n):
        pivrow = next((i for i in range(r, m) if A[i][c] % QMOD), None)
        if pivrow is None: continue
        A[r], A[pivrow] = A[pivrow], A[r]
        z = inv(A[r][c])
        A[r] = [(v * z) % QMOD for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % QMOD:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % QMOD for j in range(n)]
        piv.append(c); r += 1
        if r == m: break
    return A, piv

def nullspace(A):
    """Right nullspace basis of A (rows x cols)."""
    R, piv = rref(A)
    n = len(A[0])
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * n; v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-R[i][fc]) % QMOD
        basis.append(v)
    return basis

def det_mod(M):
    A = [[v % QMOD for v in row] for row in M]
    n = len(A); d = 1
    for c in range(n):
        pivrow = next((i for i in range(c, n) if A[i][c]), None)
        if pivrow is None: return 0
        if pivrow != c:
            A[c], A[pivrow] = A[pivrow], A[c]; d = (-d) % QMOD
        pv = A[c][c]; d = (d * pv) % QMOD
        iz = inv(pv)
        for i in range(c + 1, n):
            if A[i][c]:
                f = (A[i][c] * iz) % QMOD
                for j in range(c, n):
                    A[i][j] = (A[i][j] - f * A[c][j]) % QMOD
    return d % QMOD

# ------------------------------ build toy K, n'=2, l=6, 2l=12 points
import random
rng = random.Random(20261215)
nprime = 2
l = 3 * nprime                     # 6, even
m_secret = 37
Qpub = mul(m_secret, G)
while True:
    nP = rng.sample(range(1, ORD), l)
    nQ = rng.sample(range(1, ORD), l)
    Ppoints = [mul(k, G) for k in nP]
    Qpoints = [mul(ORD - k, Qpub) for k in nQ]   # -n_j Q
    allpts = Ppoints + Qpoints
    if len(set(allpts)) == 2 * l and None not in allpts:
        break

# degree-2 homogeneous monomials at affine points (z=1): x^2, xy, x, y^2, y, 1
Mrows = []
for x, y in allpts:
    Mrows.append([(x*x) % QMOD, (x*y) % QMOD, x % QMOD,
                  (y*y) % QMOD, y % QMOD, 1])
# left kernel K = nullspace(M^T); len=6 rows, each length 12
Kb = nullspace([[Mrows[r][c] for r in range(2*l)] for c in range(len(Mrows[0]))])
assert len(Kb) == l
K = [[Kb[i][j] for j in range(2*l)] for i in range(l)]

# verify reduction: zero maximal minor on columns T <=> complement support sums to O <=> exponent eq = 0 mod ORD
zero_minors = 0; nonzero_minors = 0; bad = 0; solving = 0
for T in combinations(range(2*l), l):
    T = list(T)
    sub = [[K[i][j] for j in T] for i in range(l)]
    z = (det_mod(sub) == 0)
    S = [j for j in range(2*l) if j not in T]
    sumpts = None
    for j in S: sumpts = add(sumpts, allpts[j])
    sumP = sum(nP[j] for j in S if j < l) % ORD
    sumQ = sum(nQ[j - l] for j in S if j >= l) % ORD
    eq = ((sumP - m_secret * sumQ) % ORD == 0)
    groupzero = (sumpts is None)
    # equation mod ORD should match group sum zero (G has order ORD)
    if z != eq or groupzero != eq:
        bad += 1
    if z:
        zero_minors += 1
        if sumQ % ORD != 0 and any(j < l for j in S) and any(j >= l for j in S):
            if (sumP * pow(sumQ, -1, ORD)) % ORD == m_secret:
                solving += 1
    else:
        nonzero_minors += 1

print(f"l={l}, 2l={2*l}, #6-subsets={comb(2*l,l)}, zero minors={zero_minors}, nonzero={nonzero_minors}, mismatches={bad}")
print(f"zero minors that recover m={m_secret} via sumP/sumQ: {solving}")
print("toy check:", "PASS" if bad == 0 and zero_minors > 0 and solving > 0 else "FAIL")
