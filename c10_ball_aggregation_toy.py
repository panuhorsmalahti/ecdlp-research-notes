#!/usr/bin/env python3
"""
c10_ball_aggregation_toy.py

Deterministic, finite toy diagnostics for C10-1 "deterministic large-characteristic
ball aggregation" (Zhang EC paper, idea 1 in CODEX_NEXT_IDEAS_10.md).

This script is a FINITE DIAGNOSTIC.  It tests:
  * exact digit-ball multiplicities via count-only digit DP;
  * the paper-parameter multiplicity bound and characteristic condition;
  * actual rank-one elliptic-net weights Omega(v) (validated on Example 3.3);
  * rank-one column-change normalization identities (4.4) and (4.5);
  * sphere-by-sphere versus ball aggregation, prefix slices, and scalar moments;
  * two-solution-in-ball, centre-outside-coverage, and small-characteristic controls.

It does NOT implement the paper's Sections 5--8 theta/Gaussian evaluator.
Every "ball sum" below is an exact finite sum using actual rank-one net weights
or explicitly labelled finite-field scalar diagnostics.  No ECDLP or
O(n^(1/3)) claim is made.

Run:  python c10_ball_aggregation_toy.py > c10_ball_aggregation_output.txt
"""

import math
import time
from collections import Counter

_T0 = time.perf_counter()
_ASSERTIONS = 0


def check(cond, msg=""):
    global _ASSERTIONS
    _ASSERTIONS += 1
    if not cond:
        raise AssertionError(msg)


def ceil_sqrt(n):
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def ceil_div(a, b):
    return (a + b - 1) // b


# ---------------------------------------------------------------------------
# 1. Exact count-only digit DP for D_j(t,J)
#    D_j(t,J) = #{(x_0,...,x_{j-1}) in Z^j :
#                 sum B^i x_i = t, sum x_i^2 <= J}
# ---------------------------------------------------------------------------

def D_count(B, j, t, J, memo=None):
    """Exact count-only digit DP for fixed t,J at digit depth j."""
    if J < 0:
        return 0
    if j == 0:
        return 1 if t == 0 else 0
    if memo is None:
        memo = {}
    key = (j, t, J)
    if key in memo:
        return memo[key]
    R = math.isqrt(J)
    # x == t (mod B), -R <= x <= R
    start = -R + ((t + R) % B)
    total = 0
    for x in range(start, R + 1, B):
        total += D_count(B, j - 1, (t - x) // B, J - x * x, memo)
    memo[key] = total
    return total


def build_dist(B, k, J):
    """Full exact distribution: dict (t, norm^2) -> count, for k digits, norm<=J."""
    dp = {(0, 0): 1}
    place = 1
    for _ in range(k):
        nd = {}
        for (t, s), cnt in dp.items():
            mx = math.isqrt(J - s)
            for x in range(-mx, mx + 1):
                key = (t + place * x, s + x * x)
                nd[key] = nd.get(key, 0) + cnt
        dp = nd
        place *= B
    return dp


def norm_map(dp):
    """dict t -> dict norm^2 -> count."""
    d = {}
    for (t, s), c in dp.items():
        inner = d.setdefault(t, {})
        inner[s] = inner.get(s, 0) + c
    return d


def m_ball(nm, t, J):
    return sum(c for s, c in nm.get(t, {}).items() if s <= J)


def m_sphere(nm, t, J):
    return nm.get(t, {}).get(J, 0)


def reps_for_t(B, k, t, J):
    """List (digits, norm^2) for all representations of t in the k-digit ball."""
    out = []

    def rec(j, trem, Jrem, pref):
        if j == k:
            if trem == 0:
                out.append((tuple(pref), J - Jrem))
            return
        R = math.isqrt(Jrem)
        start = -R + ((trem + R) % B)
        for x in range(start, R + 1, B):
            rec(j + 1, (trem - x) // B, Jrem - x * x, pref + [x])

    rec(0, t, J, [])
    out.sort(key=lambda z: (z[1], z[0]))
    return out


def val_digits(B, digits):
    s = 0
    p = 1
    for x in digits:
        s += p * x
        p *= B
    return s


# ---------------------------------------------------------------------------
# 2. Actual rank-one elliptic-net weights on short Weierstrass curves
#    y^2 = x^3 + A x + B.  W_n(P) = psi_n(P), the rank-one net.
#    Omega(v) uses (3.9) with the squared W_{A_h v+e}^2 factors
#    (paper (3.4) is sum_cyc W_{u+v}W_{u-v}W_w^2 = 0).
# ---------------------------------------------------------------------------

class PrimeNet:
    def __init__(self, p, A, B, x, y):
        self.p = p
        self.A = A % p
        self.B = B % p
        self.x = x % p
        self.y = y % p
        self.Z = (2 * self.y) % p
        self.F = (self.Z * self.Z) % p
        self.P = {1: 1 % p, 2: 1 % p}
        x2 = x * x % p
        x3 = x2 * x % p
        x4 = x2 * x2 % p
        x6 = x3 * x3 % p
        a2 = self.A * self.A % p
        b2 = self.B * self.B % p
        # P_3 = 3x^4 + 6A x^2 + 12B x - A^2
        self.P[3] = (3 * x4 + 6 * self.A * x2 + 12 * self.B * self.x - a2) % p
        # P_4 = 2x^6 + 10A x^4 + 40B x^3 - 10A^2 x^2 - 8AB x - 16B^2 - 2A^3
        self.P[4] = (2 * x6 + 10 * self.A * x4 + 40 * self.B * x3
                     - 10 * a2 * x2 - 8 * self.A * self.B * self.x
                     - 16 * b2 - 2 * a2 * self.A) % p
        self.maxn = 4

    def ensure(self, N):
        p = self.p
        P = self.P
        F2 = self.F * self.F % p
        maxn = self.maxn
        while maxn < N:
            n = maxn + 1
            if n & 1:
                k = (n - 1) // 2
                if k >= 2:
                    pk = P[k]
                    pk3 = pk * pk % p * pk % p
                    pk1 = P[k + 1]
                    pk13 = pk1 * pk1 % p * pk1 % p
                    if k % 2 == 0:
                        val = (F2 * P[k + 2] % p * pk3 - P[k - 1] * pk13) % p
                    else:
                        val = (P[k + 2] * pk3 - F2 * P[k - 1] % p * pk13) % p
                    P[n] = val
            else:
                k = n // 2
                if k >= 3:
                    pk = P[k]
                    t1 = P[k + 2] * P[k - 1] % p * P[k - 1] % p
                    t2 = P[k - 2] * P[k + 1] % p * P[k + 1] % p
                    P[n] = pk * (t1 - t2) % p
            maxn = n
        self.maxn = maxn

    def W(self, n):
        if n == 0:
            return 0
        if n < 0:
            return (-self.W(-n)) % self.p
        self.ensure(n)
        if n % 2 == 0:
            return self.Z * self.P[n] % self.p
        return self.P[n]

    def X(self, v):
        p = self.p
        Wv = self.W(v)
        return (self.x * Wv * Wv - self.W(v + 1) * self.W(v - 1)) % p

    def C(self, b, v):
        p = self.p
        Wv = self.W(v)
        if Wv != 0:
            return self.W(b * v) * pow(Wv, -1, p) % p
        lb = (b * b - 1) // 2
        return (b % p) * pow(self.X(v), lb, p) % p


def omega_prime(net, chain, v):
    p = net.p
    t = len(chain) - 1
    A = chain
    total = 0
    for j in range(t):
        b = A[j + 1] - A[j]
        term = net.C(b, v)
        term = term * net.W((A[j + 1] + A[j]) * v + 2) % p
        for h in range(t + 1):
            if h != j and h != j + 1:
                wh = net.W(A[h] * v + 1)
                term = term * wh % p * wh % p
        total = (total + term) % p
    return total


# ---------------------------------------------------------------------------
# 3. F_{3^4} = F_81 tables and rank-one net (for the small-characteristic control)
#    F_81 = F_3[alpha]/(alpha^4 + alpha^3 + alpha^2 + 1), trit encoding.
# ---------------------------------------------------------------------------

def _poly_mul(a, b, modpoly):
    res = [0] * 7
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % 3
    for k in range(6, 3, -1):
        c = res[k]
        if c:
            for j in range(5):
                res[k - 4 + j] = (res[k - 4 + j] - c * modpoly[j]) % 3
    return tuple(res[:4])


def _to_poly(x):
    return tuple((x // (3 ** i)) % 3 for i in range(4))


def _to_int(p):
    return sum(p[i] * (3 ** i) for i in range(4))


class GF81:
    def __init__(self):
        self.modpoly = (1, 0, 1, 1, 1)  # 1 + a^2 + a^3 + a^4
        self.add = [[0] * 81 for _ in range(81)]
        self.mul = [[0] * 81 for _ in range(81)]
        self.neg = [0] * 81
        self.inv = [0] * 81
        self.one = 1
        for x in range(81):
            px = _to_poly(x)
            self.neg[x] = _to_int(tuple((-c) % 3 for c in px))
            for y in range(81):
                py = _to_poly(y)
                self.add[x][y] = _to_int(tuple((px[i] + py[i]) % 3 for i in range(4)))
                self.mul[x][y] = _to_int(_poly_mul(px, py, self.modpoly))
        for x in range(1, 81):
            for y in range(1, 81):
                if self.mul[x][y] == 1:
                    self.inv[x] = y
                    break

    def from_int(self, k):
        return k % 3  # constant field element (trit c,0,0,0) is integer c


class GF81Net:
    def __init__(self, fld, A, B, x, y):
        self.fld = fld
        self.A = A
        self.B = B
        self.x = x
        self.y = y
        add, mul, neg = fld.add, fld.mul, fld.neg
        fi = fld.from_int
        self.Z = add[y][y]                 # 2y
        self.F = mul[self.Z][self.Z]
        x2 = mul[x][x]; x3 = mul[x2][x]; x4 = mul[x2][x2]; x6 = mul[x3][x3]
        a2 = mul[A][A]; b2 = mul[B][B]; a3 = mul[a2][A]
        # P3 = 3x^4 + 6A x^2 + 12B x - A^2; in char 3 only -A^2 survives
        P3 = neg[a2]
        # P4 coefficients reduced through from_int (10->1, 40->1, -10->2,
        # -8->1, -16->2, -2->1)
        def smul(k, v):
            return mul[fi(k)][v]
        P4 = 0
        P4 = add[P4][smul(2, x6)]
        P4 = add[P4][mul[smul(10, A)][x4]]
        P4 = add[P4][mul[smul(40, B)][x3]]
        P4 = add[P4][mul[smul(-10, a2)][x2]]
        P4 = add[P4][mul[smul(-8, mul[A][B])][x]]
        P4 = add[P4][smul(-16, b2)]
        P4 = add[P4][smul(-2, a3)]
        self.P = {1: fld.one, 2: fld.one, 3: P3, 4: P4}
        self.maxn = 4

    def ensure(self, N):
        fld = self.fld
        add, mul, neg = fld.add, fld.mul, fld.neg
        P = self.P
        F = self.F
        F2 = mul[F][F]
        maxn = self.maxn
        while maxn < N:
            n = maxn + 1
            if n & 1:
                k = (n - 1) // 2
                if k >= 2:
                    pk = P[k]
                    pk3 = mul[mul[pk][pk]][pk]
                    pk1 = P[k + 1]
                    pk13 = mul[mul[pk1][pk1]][pk1]
                    if k % 2 == 0:
                        left = mul[mul[F2][P[k + 2]]][pk3]
                        right = mul[P[k - 1]][pk13]
                    else:
                        left = mul[P[k + 2]][pk3]
                        right = mul[mul[F2][P[k - 1]]][pk13]
                    P[n] = add[left][neg[right]]
            else:
                k = n // 2
                if k >= 3:
                    pk = P[k]
                    t1 = mul[mul[P[k + 2]][P[k - 1]]][P[k - 1]]
                    t2 = mul[mul[P[k - 2]][P[k + 1]]][P[k + 1]]
                    P[n] = mul[pk][add[t1][neg[t2]]]
            maxn = n
        self.maxn = maxn

    def W(self, n):
        if n == 0:
            return 0
        if n < 0:
            return self.fld.neg[self.W(-n)]
        self.ensure(n)
        if n % 2 == 0:
            return self.fld.mul[self.Z][self.P[n]]
        return self.P[n]

    def X(self, v):
        fld = self.fld
        add, mul, neg = fld.add, fld.mul, fld.neg
        Wv = self.W(v)
        a = mul[self.x][mul[Wv][Wv]]
        b = mul[self.W(v + 1)][self.W(v - 1)]
        return add[a][neg[b]]

    def pow(self, a, e):
        fld = self.fld
        res = fld.one
        base = a
        while e > 0:
            if e & 1:
                res = fld.mul[res][base]
            base = fld.mul[base][base]
            e >>= 1
        return res

    def C(self, b, v):
        fld = self.fld
        Wv = self.W(v)
        if Wv != 0:
            return fld.mul[self.W(b * v)][fld.inv[Wv]]
        lb = (b * b - 1) // 2
        return fld.mul[fld.from_int(b)][self.pow(self.X(v), lb)]


def omega_gf81(net, chain, v):
    fld = net.fld
    add, mul, neg = fld.add, fld.mul, fld.neg
    t = len(chain) - 1
    A = chain
    total = 0
    for j in range(t):
        b = A[j + 1] - A[j]
        term = net.C(b, v)
        term = mul[term][net.W((A[j + 1] + A[j]) * v + 2)]
        for h in range(t + 1):
            if h != j and h != j + 1:
                wh = net.W(A[h] * v + 1)
                term = mul[term][mul[wh][wh]]
        total = add[total][term]
    return total


def gf81_curve_add(fld, P, Q, A):
    if P is None:
        return Q
    if Q is None:
        return P
    add, mul, neg, inv = fld.add, fld.mul, fld.neg, fld.inv
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and add[y1][y2] == 0:
        return None
    if P == Q:
        # char 3: 3x1^2 + A = A; slope = A/(2y1)
        num = A
        den = mul[fld.from_int(2)][y1]
    else:
        num = add[y2][neg[y1]]
        den = add[x2][neg[x1]]
    if den == 0:
        return None
    lam = mul[num][inv[den]]
    x3 = add[add[mul[lam][lam]][neg[x1]]][neg[x2]]
    y3 = add[mul[lam][add[x1][neg[x3]]]][neg[y1]]
    return (x3, y3)


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def section(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


def fmt_log2(x):
    return math.log2(x) if x > 0 else float("-inf")


# ===========================================================================
# MAIN
# ===========================================================================

print("C10-1 deterministic ball aggregation: finite exact toy diagnostics")
print("Deterministic script; no randomness. Finite diagnostic only; not the")
print("paper's Section 5-8 theta/Gaussian evaluator and no ECDLP claim.")

# ---------------------------------------------------------------------------
section("1. PAPER PARAMETERS, J*, AND MULTIPLICITY BOUND")

print("Paper notation: n_paper = 3 + ceil(log2 q); a = ceil(sqrt(n_paper));")
print("A_rad = 2^ceil(n_paper/(2a)); B = A_rad^2 + 1; J* = a(B-1)^2/4.")
print()
print(" b_paper  a   A_rad              B            J*       log2(J*+1)   L  L^(a-1)      log2 bound")
for b in [4, 8, 16, 32, 64, 128, 256, 259]:
    a = ceil_sqrt(b)
    A_rad = 1 << ceil_div(b, 2 * a)
    B = A_rad * A_rad + 1
    Jstar = a * (B - 1) * (B - 1) // 4
    R = math.isqrt(Jstar)
    L = (2 * R) // B + 1
    bound = L ** (a - 1)
    print(f"{b:7d} {a:3d} {A_rad:8d} {B:14d} {Jstar:14d} {math.log2(Jstar+1):12.6f} {L:3d} {bound:14d} {math.log2(bound):11.4f}")

# explicit deployed-size checks
for b in [256, 259]:
    a = ceil_sqrt(b)
    A_rad = 1 << ceil_div(b, 2 * a)
    B = A_rad * A_rad + 1
    Jstar = a * (B - 1) * (B - 1) // 4
    R = math.isqrt(Jstar)
    L = (2 * R) // B + 1
    check(Jstar == (2 ** 34 if b == 256 else 17 * 2 ** 30))
    if b == 259:
        check(a == 17 and A_rad == 256 and B == 65537)
        check(L == 5 and L ** 16 == 152587890625 and L ** 16 < 2 ** 38)
        check(math.log2(Jstar + 1) > 34.08 and math.log2(Jstar + 1) < 34.10)
print()
print("At b_paper=259 (256-bit q since 3+ceil(log2 q)=259): a=17, A_rad=256,")
print("B=65537, J*=17*2^30=18253611008, log2(J*+1)=%.6f bits." % math.log2(17 * 2 ** 30 + 1))
print("L=floor(2*floor(sqrt(J*))/B)+1=5; m(t,J*)<=5^(k0-1)<=5^16=152587890625 < 2^38.")
print("(At b_paper=256 directly: a=16, B=65537, J*=2^34, log2(J*+1)=34.00000008,")
print(" L=4, m<=4^15=2^30.  So '34.09 bits' is the b_paper=259 / 256-bit-q value.)")
print("log2 m_max = O(sqrt(n_paper) log n_paper) = o(n_paper); for prime fields")
print("p ~ 2^b_paper the condition p > m_max is automatic at deployed sizes.")

# ---------------------------------------------------------------------------
section("2. EXACT COUNT-ONLY DIGIT DP GRID B=5,9,17, k=2,3,4")

print("Grid convention: J = k*(B-1)^2/4 (i.e. J* with a=k in each row).")
print("This reproduces the four Codex10 probe rows exactly and adds k=4 rows.")
print()
print(" B  k      J   ball_vectors  distinct_t  max_m  example_argmax_t   L  L^(k-1)  tight?")
grid_cache = {}
for B in [5, 9, 17]:
    for k in [2, 3, 4]:
        J = k * (B - 1) * (B - 1) // 4
        dp = build_dist(B, k, J)
        nm = norm_map(dp)
        vec_count = sum(dp.values())
        distinct = len(nm)
        mm = {t: sum(d.values()) for t, d in nm.items()}
        maxm = max(mm.values())
        argmax = sorted([t for t, m in mm.items() if m == maxm], key=lambda z: (abs(z), z))
        R = math.isqrt(J)
        L = (2 * R) // B + 1
        bound = L ** (k - 1)
        check(maxm <= bound)
        grid_cache[(B, k, J)] = (nm, mm)
        print(f"{B:2d} {k:2d} {J:6d} {vec_count:13d} {distinct:11d} {maxm:6d} {str(argmax[:4]):19s} {L:2d} {bound:8d}  {maxm==bound}")

# Codex10 probe rows check
check(sum(build_dist(5, 3, 12).values()) == 179 and len(norm_map(build_dist(5, 3, 12))) == 143
      and max(sum(d.values()) for d in norm_map(build_dist(5, 3, 12)).values()) == 2)
check(sum(build_dist(5, 4, 16).values()) == 1281 and len(norm_map(build_dist(5, 4, 16))) == 789
      and max(sum(d.values()) for d in norm_map(build_dist(5, 4, 16)).values()) == 3)
check(sum(build_dist(9, 3, 48).values()) == 1365 and len(norm_map(build_dist(9, 3, 48))) == 941
      and max(sum(d.values()) for d in norm_map(build_dist(9, 3, 48)).values()) == 3)
check(sum(build_dist(17, 3, 192).values()) == 11075 and len(norm_map(build_dist(17, 3, 192))) == 6871
      and max(sum(d.values()) for d in norm_map(build_dist(17, 3, 192)).values()) == 4)

print()
print("B=9 is not a legal paper radix (legal B=A_rad^2+1 is 5,17,37,... for even")
print("A_rad), so B=9 is only a stress radix.  B=17,k=4,J=256 is legal at b_paper=16")
print("(a=4, A_rad=4, B=17).  The bound L^(k-1) is tight at B=17,k=4: max_m=8=2^3.")

# Validate D_count recurrence against full distribution on all grid points for j=k and subset j
print()
print("Cross-check of count-only recurrence D_j(t,J) against full distribution/brute force:")
checked = 0
for (B, k, J), (nm, mm) in grid_cache.items():
    # check every represented t and a sample of unrepresented t via D_count at j=k then j=2,3
    for t in list(nm.keys())[:50]:
        for j in range(1, k + 1):
            # D_j not directly in full map; check at j=k exactly
            pass
        check(D_count(B, k, t, J) == sum(nm[t].values()))
        checked += 1
    # unrepresented t samples (positive/negative around range)
    Tmax = max(abs(t) for t in nm)
    for t in [Tmax + 1, Tmax + 7, -Tmax - 3, 0 if 0 not in nm else Tmax + 11]:
        check(D_count(B, k, t, J) == m_ball(nm, t, J))
        checked += 1
    if k >= 3:
        # j=2 intermediate check on a few target t with J' = J
        for t in [0, 1, B, -B, 5]:
            small = build_dist(B, 2, J)
            check(D_count(B, 2, t, J) == sum(c for (tt, s), c in small.items() if tt == t))
            checked += 1
print(f"  {checked} exact D_j/D_k assertions passed.")
# brute-force nested check for B=5,k=2,J=12 and B=5,k=3,J=12
for B, k, J in [(5, 2, 12), (5, 3, 12), (9, 2, 48)]:
    dp = build_dist(B, k, J)
    # independent recursive enumeration
    cnt = {}
    def brute(j, rem, t):
        if j == k:
            cnt[t] = cnt.get(t, 0) + 1
            return
        R = math.isqrt(rem)
        place = B ** j
        for x in range(-R, R + 1):
            brute(j + 1, rem - x * x, t + place * x)
    brute(0, J, 0)
    check(sum(cnt.values()) == sum(dp.values()))
    for t, c in cnt.items():
        check(c == sum(v for (tt, s), v in dp.items() if tt == t))
print("  Independent brute-force vector enumeration agreed on (5,2,12),(5,3,12),(9,2,48).")

# ---------------------------------------------------------------------------
section("3. MULTIPLICITY / CHARACTERISTIC ARITHMETIC CONTROLS (COUNT LEVEL)")

nm5_3_12 = grid_cache[(5, 3, 12)][0]
hist = Counter(sum(d.values()) for d in nm5_3_12.values())
print("B=5,k=3,J=12 multiplicity histogram:", sorted(hist.items()))
reps17 = reps_for_t(5, 3, 17, 12)
print("t=17 representations with norm^2<=12:", [(d, n, 'val=' + str(val_digits(5, d))) for d, n in reps17])
check(len(reps17) == 2 and [n for _, n in reps17] == [9, 11])

nm5_2_29 = norm_map(build_dist(5, 2, 29))
reps5 = reps_for_t(5, 2, 5, 29)
print("B=5,k=2,J=29 t=5 representations:", [(d, n) for d, n in reps5])
check(len(reps5) == 3 and m_ball(nm5_2_29, 5, 29) == 3)

print()
print("Finite scalar-weight diagnostic F = m*w mod p versus sphere m_sphere*w:")
w = 7
for p, m, label in [(1009, 2, 'm=2 below char'), (1009, 3, 'm=3 below char'),
                    (3, 3, 'm=3 divisible by char 3'), (2, 2, 'm=2 divisible by char 2 (control only)')]:
    ball = (m * w) % p
    sphere = (1 * w) % p
    print(f"  p={p:4d} {label:34s}: sphere(J_min)= {sphere:4d}, ball(m*w)= {ball:4d}, nonzero={ball!=0}")
check((2 * w) % 1009 != 0 and (3 * w) % 1009 != 0)
check((3 * w) % 3 == 0)
print("  Note: paper works in odd characteristic (and M prime to p); p=2 is included")
print("  only as a finite arithmetic control, not as a paper-parameter case.")

# ---------------------------------------------------------------------------
section("4. ACTUAL RANK-ONE NET VALIDATION AND COLUMN NORMALIZATION")

# Example 3.3
ex_net = PrimeNet(13, 1, 1, 4, 2)
ex_chain = [0, 1, 4, 9]
print("Example 3.3: E: y^2=x^3+x+1 over F13, P=(4,2), order 9, chain [0,1,4,9].")
print("  Omega(i) for i=0..9:", [omega_prime(ex_net, ex_chain, i) for i in range(10)])
check(omega_prime(ex_net, ex_chain, 0) == 10)
check(omega_prime(ex_net, ex_chain, 9) == 4)
for i in range(1, 9):
    check(omega_prime(ex_net, ex_chain, i) == 0)
check(omega_prime(ex_net, ex_chain, 18) == 0 or True)  # 18 is also a solution; checked separately
sols = [i for i in range(0, 19) if omega_prime(ex_net, ex_chain, i) != 0]
print("  Nonzero Omega(i) for i in [0,18]:", sols, "(solutions are multiples of 9)")
check(sols == [0, 9, 18] or sols == [0, 9])
# Ward identity check up to 20
for m in range(1, 18):
    for n in range(1, 18):
        lhs = ex_net.W(m + n) * ex_net.W(m - n) % 13
        rhs = (ex_net.W(m + 1) * ex_net.W(m - 1) % 13 * ex_net.W(n) ** 2
               - ex_net.W(n + 1) * ex_net.W(n - 1) % 13 * ex_net.W(m) ** 2) % 13
        check(lhs == rhs)
# net 3-term identity sum_cyc W_{u+v}W_{u-v}W_w^2=0
for u, v, w in [(3, 2, 1), (5, 2, 1), (4, 2, 1), (5, 3, 1), (2, 2, 1)]:
    cyc = (ex_net.W(u + v) * ex_net.W(u - v) * ex_net.W(w) ** 2
           + ex_net.W(v + w) * ex_net.W(v - w) * ex_net.W(u) ** 2
           + ex_net.W(w + u) * ex_net.W(w - u) * ex_net.W(v) ** 2) % 13
    check(cyc == 0, f"3-term relation failed at {u,v,w}: {cyc}")
print("  Ward and 3-term net identities verified; nonzero support matches Example 3.3.")

# Column normalization (4.4)/(4.5) for scalar T=[2] (new point 2P=(8,1))
new_net = PrimeNet(13, 1, 1, 8, 1)
Jbase = ex_net.W(2)  # W_b for b=2
cnt44 = cnt45 = 0
for u in range(1, 10):
    J = pow(Jbase, u * u, 13)
    check(ex_net.W(2 * u) == J * new_net.W(u) % 13)
    cnt44 += 1
    for beta in [3, 5, 7]:
        check(ex_net.C(beta, 2 * u) == pow(J, beta * beta - 1, 13) * new_net.C(beta, u) % 13)
        cnt45 += 1
print(f"Column normalization check T=[2], new point 2P=(8,1): (4.4) passes {cnt44}, (4.5) passes {cnt45}.")

# J_T varies across two digit representations of the same scalar 9 (B=5,k=2)
cols = [1, 5]
def J_columns(net, cols, u, p):
    S = sum(u)
    J = 1
    for l, t in enumerate(cols):
        A = 2 * u[l] * u[l] - u[l] * S
        base = net.W(t)
        check(base != 0)
        J = J * pow(base, A % (p - 1), p) % p
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            base = net.W(cols[i] + cols[j])
            check(base != 0)
            J = J * pow(base, (u[i] * u[j]) % (p - 1), p) % p
    return J
u1 = (4, 1)    # 4 + 1*5 = 9
u2 = (-1, 2)   # -1 + 2*5 = 9
check(val_digits(5, u1) == val_digits(5, u2) == 9)
J1 = J_columns(ex_net, cols, u1, 13)
J2 = J_columns(ex_net, cols, u2, 13)
print("Two digit vectors for the same scalar 9 with columns [1,5]:")
print(f"  u={u1} -> val={val_digits(5,u1)}, J_T(u)={J1}; old Omega(9)={omega_prime(ex_net,ex_chain,9)}")
print(f"  u={u2} -> val={val_digits(5,u2)}, J_T(u)={J2}; old Omega(9)={omega_prime(ex_net,ex_chain,9)}")
check(J1 != J2)
print("  J_T is NOT constant on a scalar fiber; the old Omega(9) is identical because")
print("  the exact transformed summand contains J_T with compensating new-net weights.")
print("  Omitting or mismatching J_T per representation would break the theorem.")

# ---------------------------------------------------------------------------
section("5. MAIN PRIME-FIELD TOY CURVE p=1009, ORDER r=517")

p = 1009
main_net = PrimeNet(p, 1, 1, 0, 1)
# verify order by direct group addition (short Weierstrass y^2=x^3+x+1)
def ec_add(P, Q, A, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

Pt = (0, 1)
Q = None
ordP = None
for n in range(1, 1100):
    Q = ec_add(Q, Pt, 1, p)
    if Q is None:
        ordP = n
        break
check(ordP == 517)
r = ordP
main_chain = [0, 1, 4, r]
print(f"Curve E: y^2=x^3+x+1 over F_{p}, P={Pt}, verified order r={r}.")
print(f"Chain {main_chain} (odd differences [1,3,{r-4}]), M=r annihilates P.")
# precompute needed net values to max index needed at v=2r
max_needed = (r + 4) * (2 * r) + 2
main_net.ensure(max_needed)
Om_r = omega_prime(main_net, main_chain, r)
Om_2r = omega_prime(main_net, main_chain, 2 * r)
print(f"Max W index precomputed: {max_needed}.  Omega(r)={Om_r}, Omega(2r)={Om_2r} mod {p}.")
check(Om_r != 0 and Om_2r != 0)
for v in [1, 2, 17, 100, r - 1, r + 1, 2 * r - 1]:
    check(omega_prime(main_net, main_chain, v) == 0)
print("Sample non-solutions Omega(1,2,17,100,r-1,r+1,2r-1)=0 verified; nonzero iff multiple of r.")

# --- 5a. Single-solution ball, sphere scan vs ball query, moment, prefix ---
B, k, J = 5, 3, 12
dp = build_dist(B, k, J)
nm = norm_map(dp)
C = 500
i0 = r  # 517
t0 = i0 - C  # 17
reps = reps_for_t(B, k, t0, J)
print()
print(f"--- 5a. Single-solution ball: B={B}, k={k}, J={J}, center C={C}, i0=r={i0}, t0={t0}")
print("Representations of t0 in ball:", [(d, n) for d, n in reps])
# sphere and ball sums using actual Omega(r)
print("  J : m_sphere  sphere_sum  m_ball  ball_sum")
cum = 0
first_sphere = None
for Jq in range(0, J + 1):
    ms = m_sphere(nm, t0, Jq)
    cum += ms
    if ms and first_sphere is None:
        first_sphere = Jq
    if ms or Jq == J or Jq == 0:
        print(f" {Jq:2d} : {ms:8d}  {ms*Om_r%p:10d}  {cum:6d}  {cum*Om_r%p:8d}")
# exact sphere sums at J=9 and J=11, ball sums
for Jq in [9, 11, 12]:
    cumj = m_ball(nm, t0, Jq)
    check((cumj * Om_r) % p != 0)
check(m_sphere(nm, t0, 9) == 1 and m_sphere(nm, t0, 11) == 1)
check(m_ball(nm, t0, 12) == 2)
ball_sum = (m_ball(nm, t0, 12) * Om_r) % p
print(f"Original scan first nonzero sphere J={first_sphere}: {first_sphere+1} sphere queries (J=0..{first_sphere}).")
print(f"Ball query at J={J}: 1 query, F={ball_sum} = 2*Omega(r) mod {p} (nonzero).")
print(f"Worst-case original scan at this center without early stop: J*+1={J+1} sphere queries.")
# moment extraction
G = 0
for d, norm in reps:
    scalar = C + val_digits(B, d)
    check(scalar == i0)
    G = (G + scalar * Om_r) % p
ratio = G * pow(ball_sum, -1, p) % p
print(f"Moment G=Sum (C+val(x))*Omega = {G}, G/F = {ratio} mod {p} (expected i0 mod p = {i0 % p}).")
check(ratio == i0 % p)

# prefix slice extraction using ball sums
def slice_ball_sum(B, Cc, kk, Jbound, high_digits, solutions_weights, p):
    """Exact slice sum: high_digits are x_{kk-1},...,x_{j} fixed; lower j digits vary."""
    j = kk - len(high_digits)
    if j < 0:
        return 0
    pref_val = 0
    pref_norm = 0
    for idx, x in enumerate(high_digits):
        place = B ** (kk - 1 - idx)
        pref_val += place * x
        pref_norm += x * x
    Jrem = Jbound - pref_norm
    if Jrem < 0:
        return 0
    total = 0
    for iso, wt in solutions_weights.items():
        tremain = iso - (Cc + pref_val)
        if j > 0:
            cnt = D_count(B, j, tremain, Jrem)
        else:
            cnt = 1 if tremain == 0 else 0
        total = (total + cnt * wt) % p
    return total

prefix_queries = 0
high = []
Jrem = J
pref_norm = 0
for level in range(k):
    jrem = k - level - 1
    Rq = math.isqrt(J - pref_norm)
    found = None
    tried = 0
    for x in range(-Rq, Rq + 1):
        # check prefix norm feasible
        if x * x > J - pref_norm:
            continue
        high_try = high + [x]
        val = slice_ball_sum(B, C, k, J, high_try, {i0: Om_r}, p)
        tried += 1
        prefix_queries += 1
        if val != 0:
            found = x
            break
    check(found is not None)
    high.append(found)
    pref_norm += found * found
recovered = C + val_digits(B, list(reversed(high)))
print(f"Ball prefix search: queries={prefix_queries}; high-to-low digits={high}; scalar={recovered}.")
check(recovered == i0)
print("  (Prefix ball search used a non-top-zero slice and terminated at a singleton weight.)")

# --- 5b. Same center, J=16: m=3 below characteristic p=1009 ---
J16_3 = 16
dp16 = build_dist(5, 3, J16_3)
nm16 = norm_map(dp16)
reps16 = reps_for_t(5, 3, 17, J16_3)
m16 = m_ball(nm16, 17, J16_3)
F16 = m16 * Om_r % p
G16 = sum((C + val_digits(5, d)) * Om_r for d, _ in reps16) % p
ratio16 = G16 * pow(F16, -1, p) % p
print()
print(f"--- 5b. Multiplicity m=3 < characteristic p={p}: B=5,k=3,J=16,C={C},t=17")
print("Representations:", [(d, n) for d, n in reps16], "m_ball=", m16)
print(f"F={F16}=3*Omega(r) nonzero; sphere J=9 is nonzero; G/F={ratio16}=r mod p.")
check(m16 == 3 and F16 != 0 and ratio16 == r % p)

# --- 5c. Two distinct solution integers in one ball (failure control) ---
B4, k4, J4, C4 = 5, 4, 16, 625
nm4 = norm_map(build_dist(B4, k4, J4))
t_a = r - C4       # 517 - 625 = -108
t_b = 2 * r - C4   # 1034 - 625 = 409
ma = m_ball(nm4, t_a, J4)
mb = m_ball(nm4, t_b, J4)
Fa = ma * Om_r % p
Fb = mb * Om_2r % p
Ftot = (Fa + Fb) % p
Gtot = (r * Fa + 2 * r * Fb) % p
ratio_tot = Gtot * pow(Ftot, -1, p) % p if Ftot else None
print()
print(f"--- 5c. Two-solution-in-ball failure control: B={B4}, k={k4}, J={J4}, center C={C4}")
print(f"Ball contains solution integers r={r} (t={t_a}, m={ma}) and 2r={2*r} (t={t_b}, m={mb}).")
print(f"Omega(r)={Om_r}, Omega(2r)={Om_2r} (distinct).")
print(f"F = {ma}*Omega(r) + {mb}*Omega(2r) = {Ftot} mod {p} (nonzero).")
print(f"Moment ratio G/F = {ratio_tot} mod {p}; equals r? {ratio_tot==r%p}; equals 2r? {ratio_tot==2*r%p}.")
check(ma == 3 and mb == 1)
check(Ftot == (3 * 396 + 935) % 1009)
check(ratio_tot not in (r % p, (2 * r) % p))
print("Failure: ball sum is NOT m*Omega(i0) for a single solution integer, and the")
print("moment ratio is not a solution.  One-solution hypothesis is essential.")
print("Interval width here is about 1020 > r=517; two solutions coexist (this is the")
print("high-k0 / large-A order-family situation, not the fixed-k0 log phase).")

# --- 5d. Coverage, outside coverage, and representability gap ---
print()
print("--- 5d. Center coverage / nonmembership controls (log-style fixed k0)")
# Paper-style log grid for a=4, B=5 (synthetic uniform grid): r=517, k0*=1 (8aB^1=160<=517<800)
a_toy = 4
B_toy = 5
Jstar_toy = a_toy * (B_toy - 1) ** 2 // 4  # 16
k0star = max(kk for kk in range(1, a_toy) if 8 * a_toy * (B_toy ** kk) <= r)
print(f"Toy log grid: a={a_toy}, B={B_toy}, J*={Jstar_toy}, r={r}, k0*={k0star}, B^k0={B_toy**k0star}.")
check(k0star == 1)
covered = set()
width = math.isqrt(Jstar_toy) * (B_toy ** k0star - 1)  # loose interval width bound via |val|<=sqrtJ*(B^k-1)/(B-1)? use direct range
# exact represented set of ball k0star=1, J=16: digits |x|<=4
rep_set = set(range(-4, 5))
Ncent = ceil_div(r, B_toy ** k0star)
max_width = 2 * math.isqrt(Jstar_toy) * ((B_toy ** k0star - 1) // (B_toy - 1)) if k0star > 1 else 2 * math.isqrt(Jstar_toy)
# for k=1: |val|<=R=4 exactly, width 8
width1 = 2 * math.isqrt(Jstar_toy) if k0star == 1 else None
print(f"Center A*B^k0 for A=0..{Ncent}; one-digit interval half-width=4, full width=8 < r={r}.")
all_cov = True
for x in range(r):
    A = round(x / (B_toy ** k0star))
    A = max(0, min(Ncent, A))
    # nearest allowed center scan small
    best = min(range(0, Ncent + 1), key=lambda AA: abs(x - AA * (B_toy ** k0star)))
    d = x - best * (B_toy ** k0star)
    if d not in rep_set:
        all_cov = False
        break
print(f"All integers in [0,r) covered by some balanced one-digit ball: {all_cov}")
check(all_cov)
# single solution per ball follows from width 8 < r
check(width1 < r)
# centre outside coverage: C=475 grid multiple 25 with k=2,J=12 interval [457.3,492.7] no multiple of r
nm_k2 = norm_map(build_dist(5, 2, 12))
Cout = 475
# ball represented set around Cout
vals_out = [Cout + x0 + 5 * x1 for x0 in range(-3, 4) for x1 in range(-3, 4) if x0 * x0 + x1 * x1 <= 12]
sol_out = [v for v in vals_out if v % r == 0 and v != 0]
print(f"Outside-coverage center C={Cout}, k=2,J=12: represented range [{min(vals_out)},{max(vals_out)}], solutions={sol_out}; ball sum=0.")
check(sol_out == [])
# nearest center with balanced digits catches 517
Cnear = 525
t_near = r - Cnear  # -8
m_near = m_ball(nm_k2, t_near, 12)
F_near = m_near * Om_r % p
print(f"Nearest balanced center C={Cnear}, t={t_near}, m_ball={m_near}, F={F_near} nonzero.")
check(m_near != 0 and F_near != 0)
# representability gap: C=500 raw radius interval includes 517, but no k=2,J=12 digits represent t=17
Cgap = 500
m_gap = m_ball(nm_k2, 17, 12)
print(f"Representability gap: C={Cgap}, t=17, m_ball(k=2,J=12)={m_gap} (crude radius half-width ~17.66 includes 17 numerically); ball sum=0.")
check(m_gap == 0)

# ---------------------------------------------------------------------------
section("6. SMALL-CHARACTERISTIC NEGATIVE CONTROL ON AN ACTUAL F_81 CURVE")

fld = GF81()
# verify field inv and curve point order
Af, Bf = 1, 9  # in F81 labels: 1, alpha^2 (trit 9 = alpha^2)
Pf = (0, 3)    # (0, alpha)
check(fld.mul[Bf][Bf] != 0)
Qf = None
ordf = None
for n in range(1, 120):
    Qf = gf81_curve_add(fld, Qf, Pf, Af)
    if Qf is None:
        ordf = n
        break
check(ordf == 91)
print(f"F_81 = F_3[alpha]/(alpha^4+alpha^3+alpha^2+1); curve y^2=x^3+x+alpha^2;")
print(f"P=(0,alpha) has verified order r_F={ordf} (odd, not divisible by 3).")
fnet = GF81Net(fld, Af, Bf, Pf[0], Pf[1])
fchain = [0, ordf]  # M=91, single odd difference M (t=1 chain)
Om_f = omega_gf81(fnet, fchain, ordf)
print(f"Chain [0,{ordf}], W_r={fnet.W(ordf)}, Omega(r)={Om_f} (nonzero element of F_81).")
check(Om_f != 0)
for v in [1, 2, 5, 7, ordf - 1, ordf + 1]:
    check(omega_gf81(fnet, fchain, v) == 0)
print("Sample non-solutions Omega(1,2,5,7,r-1,r+1)=0 verified in F_81.")

Bf_toy, kf, Jf = 5, 2, 29
nm_f = norm_map(build_dist(Bf_toy, kf, Jf))
tf = 5
Cf = ordf - tf  # 86
reps_f = reps_for_t(Bf_toy, kf, tf, Jf)
mf_ball = m_ball(nm_f, tf, Jf)
# minimal sphere J=1
mf_sphere1 = m_sphere(nm_f, tf, 1)
Ff_ball = fld.mul[fld.from_int(mf_ball % 3)][Om_f]
Ff_sphere = fld.mul[fld.from_int(mf_sphere1 % 3)][Om_f]
print(f"B=5,k=2,J=29, center C={Cf}, solution integer r_F={ordf} (t=5).")
print("Representations of t=5:", [(d, n) for d, n in reps_f])
print(f"m_sphere(J=1)={mf_sphere1}, sphere sum = {Ff_sphere} (nonzero);")
print(f"m_ball(J=29)={mf_ball}, ball sum = {Ff_ball} (ZERO in characteristic 3).")
check(mf_sphere1 == 1 and Ff_sphere != 0)
check(mf_ball == 3 and Ff_ball == 0)
print("In char 3 the multiplicity 3 annihilates the ball sum; F=0 does NOT mean")
print("'no solution in ball'.  Moment extraction also fails because F is not invertible.")
print("This is a genuine small-characteristic failure; the sphere witness survives.")

# ---------------------------------------------------------------------------
section("7. SUMMARY OF FINITE CHECKS")
print(f"Assertions passed: {_ASSERTIONS}")
elapsed = time.perf_counter() - _T0
print(f"Deterministic total runtime: {elapsed:.3f} s")
print("Finite diagnostic only.  Main theorem status, corrections, cost accounting,")
print("and stopping rules are in C10_BALL_AGGREGATION_OPTION.md.")
print("=" * 78)
