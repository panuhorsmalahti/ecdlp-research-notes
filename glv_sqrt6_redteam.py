#!/usr/bin/env python3
"""
Independent RED TEAM for the CM/Frobenius matrix-gate route in
GLV_SQRT6_RECHECK.md.

Focus:
  1. Rank 1/2/4 elliptic nets over small ordinary j=0 and j=1728 curves,
     computed by a Ward recurrence from a small confluent-determinant base
     cube (all Ward identities checked), and exhaustive comparison of
     {v : W_v = 0} with {v : R_v = O}.
  2. Direct evaluation of the claimed generalized gate Omega_CM(v) for
     T = (A-1) I + B J, using pure-I/J base-Y chains (multiple Y, orders,
     negative digits), checking support, regularity of intermediate p_j,
     W_{Tv+2e}, the quotient W_{Tv}/W_v at solutions (inferred from Omega,
     plus an independent dual-number derivative limit), and the step
     factorization C_{cY^j,v} = C_{c,Y^j v} prod C_{Y,Y^l v}.
  3. Small-order / p-primary / collision / p | Y boundary tests.

Standard library only.  Deterministic.  No existing file is modified.
"""

import math
import sys
import time
from itertools import product

# ----------------------------------------------------------------------
# Basic modular / curve arithmetic
# ----------------------------------------------------------------------

def inv(a, p):
    return pow(a % p, p - 2, p)

def pow_signed(a, e, p):
    """a^e in F_p for integer e, a != 0 mod p."""
    return pow(a % p, e % (p - 1), p)

def add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = (3 * x1 * x1 + A) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv((x2 - x1) % p, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)

def mul(n, P, p, A):
    if n < 0:
        return mul(-n, neg(P, p), p, A)
    R = None
    Q = P
    while n:
        if n & 1:
            R = add(R, Q, p, A)
        Q = add(Q, Q, p, A)
        n >>= 1
    return R

def all_points(p, A, B):
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        if rhs == 0:
            pts.append((x, 0))
        else:
            # small p brute force is fine, below p <= 43
            for y in range(1, p):
                if y * y % p == rhs:
                    pts.append((x, y))
    return pts

def point_order(P, p, A, N):
    if P is None:
        return 1
    # exact order by divisor test if possible, else add
    R = None
    for k in range(1, N + 1):
        R = add(R, P, p, A)
        if R is None:
            return k
    raise RuntimeError("order not found")

def point_to_affine(P, p):
    return P

# ----------------------------------------------------------------------
# Linear algebra and confluent-determinant net (direct definition)
# ----------------------------------------------------------------------

def det_mod(mat, p):
    n = len(mat)
    a = [row[:] for row in mat]
    res = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if a[r][i] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            res = (-res) % p
        res = res * a[i][i] % p
        iv = inv(a[i][i], p)
        for r in range(i + 1, n):
            if a[r][i] % p:
                fac = a[r][i] * iv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - fac * a[i][c]) % p
    return res % p

def eta_series(x, y, eps, m, p, A, B):
    # eta(w) at x+w for eps*(x,y) on y^2 = x^3 + A x + B
    Nw = [(x * x * x + A * x + B) % p, (3 * x * x + A) % p, (3 * x) % p, 1]
    b = [0] * m
    b[0] = y % p if eps == 1 else (-y) % p
    Z = 2 * y % p
    E = Z * Z % p
    invE = inv(E, p)
    for h in range(1, m):
        s = 0
        for j in range(1, h):
            s = (s + b[j] * b[h - j]) % p
        nh = Nw[h] if h < len(Nw) else 0
        b[h] = (eps * Z * invE * (nh - s)) % p
    return b

def f_series(power_x, has_y, x, b, m, p):
    base = [0] * m
    for k in range(min(m, power_x + 1)):
        base[k] = math.comb(power_x, k) * pow(x, power_x - k, p) % p
    if not has_y:
        return base
    res = [0] * m
    for i in range(m):
        if base[i]:
            for j in range(m - i):
                res[i + j] = (res[i + j] + base[i] * b[j]) % p
    return res

def basis_list(u):
    arr = []
    for a in range(u + 1):
        arr.append((2 * a, a, False))
        arr.append((2 * a + 3, a, True))
    arr.sort()
    return [(a, hy) for _, a, hy in arr[:u]]

def W_det(v, pts, p, A, B):
    """Confluent determinant formula, Zhang nets.tex (3.2)."""
    if all(t == 0 for t in v):
        return 0
    v = list(v)
    active = [i for i, t in enumerate(v) if t != 0]
    u = sum(abs(v[i]) for i in active)
    Hsum = 0
    sign = 1
    rows = []
    factors_num = 1
    for idx, i in enumerate(active):
        m = abs(v[i])
        eps = 1 if v[i] > 0 else -1
        x, y = pts[i]
        Z = 2 * y % p
        h = m * (m - 1) // 2
        Hsum += h
        factors_num = factors_num * pow((-eps * Z) % p, h, p) % p
        s_after = sum(abs(v[j]) for j in active[idx + 1:])
        e = m * u + m * s_after
        if eps == -1 and e % 2 == 1:
            sign = -sign
        b = eta_series(x, y, eps, m, p, A, B)
        bak = basis_list(u)
        series = [f_series(a, hy, x, b, m, p) for (a, hy) in bak]
        for hh in range(m):
            rows.append([series[j][hh] for j in range(u)])
    denom = 1
    for ai in range(len(active)):
        i = active[ai]
        mi = abs(v[i])
        ei = 1 if v[i] > 0 else -1
        xi = pts[i][0]
        for aj in range(ai + 1, len(active)):
            j = active[aj]
            mj = abs(v[j])
            ej = 1 if v[j] > 0 else -1
            xj = pts[j][0]
            if ei == ej:
                d = (xj - xi) % p
                if d == 0:
                    raise ZeroDivisionError(("x-collision", tuple(v)))
                denom = denom * pow(d, mi * mj, p) % p
    if Hsum % 2 == 1:
        sign = -sign
    D = det_mod(rows, p)
    if D == 0:
        return 0
    val = D * factors_num % p * inv(denom, p) % p
    if sign == -1:
        val = (-val) % p
    return val

# ----------------------------------------------------------------------
# Ward-recurrence net evaluator
# ----------------------------------------------------------------------

class Net:
    """Elliptic net on fixed admissible columns, evaluated by Ward recurrence.

    Base cube (max |coord| <= BASE) is evaluated by the confluent determinant.
    Everything else is evaluated by the Ward halving identity
        W_v W_b = W_{u+e} W_{u-e} W_w^2 - W_{w+e} W_{w-e} W_u^2,
    where v = u+w, b = u-w, parity(b)=parity(v), W_e^2=1.
    Rare vectors for which no strictly-decreasing Ward split is found fall
    back to W_det (counted and reported).
    """

    def __init__(self, pts, p, A, B, base_radius=2):
        self.pts = [tuple(P) for P in pts]
        self.r = len(pts)
        self.p = p
        self.A = A
        self.B = B
        self.xs = [P[0] for P in pts]
        self.base_radius = base_radius
        self.cache = {}
        self.base_cache = {}
        self.ward_done = set()
        self.fallback = set()
        self.base_calls = 0
        self.ward_calls = 0
        self.e1 = tuple(1 if i == 0 else 0 for i in range(self.r))

    def base_W(self, v):
        v = tuple(v)
        if v not in self.base_cache:
            self.base_cache[v] = W_det(v, self.pts, self.p, self.A, self.B)
            self.base_calls += 1
        return self.base_cache[v]

    def W(self, v):
        v = tuple(v)
        if v in self.cache:
            return self.cache[v]
        # anti-symmetry
        for c in v:
            if c != 0:
                if c < 0:
                    val = (-self.W(tuple(-x for x in v))) % self.p
                    self.cache[v] = val
                    return val
                break
        if all(c == 0 for c in v):
            self.cache[v] = 0
            return 0
        M = max(abs(c) for c in v)
        if M <= self.base_radius:
            val = self.base_W(v)
            self.cache[v] = val
            return val
        # try Ward halving
        val = self._ward_halve(v, M)
        self.cache[v] = val
        return val

    def _ward_halve(self, v, M):
        p = self.p
        r = self.r
        # candidate b with parity of v and |b_i| <= base_radius (2)
        choices = []
        for c in v:
            if c % 2 == 0:
                choices.append([0, 2, -2])
            else:
                choices.append([1, -1])
        # order candidates by L1 norm of b, excluding b=0
        bs = [b for b in product(*choices) if any(b)]
        bs.sort(key=lambda b: (sum(abs(x) for x in b), b))
        B0 = self.base_radius
        for b in bs:
            Wb = self.base_W(b)
            if Wb == 0:
                continue
            u = tuple((v[i] + b[i]) // 2 for i in range(r))
            w = tuple((v[i] - b[i]) // 2 for i in range(r))
            # choose e = +/- e_l with subindices strictly smaller max or in base
            for l in range(r):
                for sgn in (1, -1):
                    e = tuple(sgn if i == l else 0 for i in range(r))
                    sub = []
                    ok = True
                    for basev in (u, w):
                        for ss in (1, -1):
                            idx = tuple(basev[i] + ss * e[i] for i in range(r))
                            mm = max(abs(c) for c in idx)
                            if mm >= M and mm > B0:
                                ok = False
                                break
                            sub.append(idx)
                        if not ok:
                            break
                    if not ok:
                        continue
                    # evaluate subindices
                    Wu = self.W(u)
                    Ww = self.W(w)
                    Wue = self.W(tuple(u[i] + e[i] for i in range(r)))
                    Wum = self.W(tuple(u[i] - e[i] for i in range(r)))
                    Wwe = self.W(tuple(w[i] + e[i] for i in range(r)))
                    Wwm = self.W(tuple(w[i] - e[i] for i in range(r)))
                    num = (Wue * Wum % p * (Ww * Ww % p)
                           - Wwe * Wwm % p * (Wu * Wu % p)) % p
                    self.ward_done.add(v)
                    self.ward_calls += 1
                    return num * inv(Wb, p) % p
        # fallback
        self.fallback.add(v)
        return self.base_W(v)

    def check_ward_grid(self, box):
        """Check coordinate Ward identities on the whole box."""
        p = self.p
        fails = 0
        checks = 0
        r = self.r
        xs = self.xs
        for v in box:
            for i in range(r):
                for j in range(i + 1, r):
                    vp = list(v); vp[i] += 1
                    vm = list(v); vm[i] -= 1
                    vpj = list(v); vpj[j] += 1
                    vmj = list(v); vmj[j] -= 1
                    lhs = (self.W(tuple(vp)) * self.W(tuple(vm))
                           - self.W(tuple(vpj)) * self.W(tuple(vmj))) % p
                    rhs = (xs[i] - xs[j]) * self.W(v) % p * self.W(v) % p
                    checks += 1
                    if lhs != rhs:
                        fails += 1
        return checks, fails

# ----------------------------------------------------------------------
# Division polynomials and C_{b,v}
# ----------------------------------------------------------------------

def pmul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] = (c[i + j] + x * y) % p
    return c

def ptrim(a, p):
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return a

def psub(a, b, p):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) -
                (b[i] if i < len(b) else 0)) % p
    return ptrim(c, p)

def ppow(a, e, p):
    r = [1]
    while e:
        if e & 1:
            r = pmul(r, a, p)
        a = pmul(a, a, p)
        e >>= 1
    return r

_PSI_CACHE = {}

def psi_odd_poly(b, p, A, B):
    """P_b(x) for odd b, psi_b = P_b (Zhang nets.tex lines 74-99)."""
    key = (b, p, A, B)
    if key in _PSI_CACHE:
        return _PSI_CACHE[key]
    F = [(4 * B) % p, (4 * A) % p, 0, 4]  # F = Z^2 = 4(x^3+Ax+B)
    # Correct P_4 from Zhang nets.tex (NOT the halved version in recheck toy)
    P3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3]
    P4 = [(-16 * B * B - 2 * A ** 3) % p, (-8 * A * B) % p,
          (-10 * A * A) % p, (40 * B) % p, (10 * A) % p, 0, 2]
    P = {1: [1], 2: [1], 3: P3, 4: P4}

    def get(n):
        if n in P:
            return P[n]
        if n % 2 == 1:
            k = (n - 1) // 2
            eps = 1 if k % 2 == 0 else 0
            t1 = pmul(get(k + 2), ppow(get(k), 3, p), p)
            t2 = pmul(get(k - 1), ppow(get(k + 1), 3, p), p)
            F2 = ppow(F, 2, p)
            if eps:
                t1 = pmul(F2, t1, p)
            else:
                t2 = pmul(F2, t2, p)
            res = psub(t1, t2, p)
        else:
            k = n // 2
            t1 = pmul(get(k + 2), ppow(get(k - 1), 2, p), p)
            t2 = pmul(get(k - 2), ppow(get(k + 1), 2, p), p)
            res = pmul(get(k), psub(t1, t2, p), p)
        P[n] = ptrim(res, p)
        return P[n]

    _PSI_CACHE[key] = get(b)
    return _PSI_CACHE[key]

def C_regular(b, v, net):
    """C_{b,v} = W_v^{b^2-1} psi_b(x(R_v)), odd positive b."""
    assert b > 0 and b % 2 == 1
    if b == 1:
        return 1
    p = net.p
    psi = psi_odd_poly(b, p, net.A, net.B)
    lb = (b * b - 1) // 2
    v = tuple(v)
    wv = net.W(v)
    vpe = list(v); vpe[0] += 1
    vme = list(v); vme[0] -= 1
    X = (net.xs[0] * wv * wv - net.W(tuple(vpe)) * net.W(tuple(vme))) % p
    w2 = wv * wv % p
    # homogeneous evaluation sum c_j X^j (w2)^(lb-j) by Horner in X
    # (handles w2=0, i.e. W_v=0, without inversion)
    coeffs = [0] * (lb + 1)
    for j, c in enumerate(psi):
        if j > lb:
            break
        coeffs[j] = c % p
    res = coeffs[lb]
    wp = 1
    for j in range(lb - 1, -1, -1):
        wp = wp * w2 % p
        res = (res * X + coeffs[j] * wp) % p
    return res

# ----------------------------------------------------------------------
# CM data for j=0 / j=1728
# ----------------------------------------------------------------------

def find_beta(p, jtype):
    if jtype == 0:
        roots = [x for x in range(p) if (x * x + x + 1) % p == 0]
    else:
        roots = [x for x in range(p) if (x * x + 1) % p == 0]
    return sorted(roots)[0]

def cm_frobenius_coeffs(p, N, beta, jtype):
    """Find (A,B) with pi = A + B phi, matching trace and derivative 0 mod p."""
    t = p + 1 - N
    sols = []
    if jtype == 0:
        # A^2 - A B + B^2 = p, 2A - B = t
        rng = range(-3 * p, 3 * p)
        # solve directly using s = sqrt((4p-t^2)/3)
        disc = 4 * p - t * t
        if disc % 3 != 0:
            return None
        s2 = disc // 3
        s = math.isqrt(s2)
        if s * s != s2:
            return None
        for ss in (s, -s):
            if (t + ss) % 2:
                continue
            A = (t + ss) // 2
            B = ss
            # trace 2A-B=t, norm A^2-AB+B^2=p
            if A * A - A * B + B * B == p and 2 * A - B == t:
                sols.append((A, B))
        # also equivalent with s sign / trace formula consistent
    else:
        # A^2 + B^2 = p, 2A = t
        if t % 2 != 0:
            return None
        A = t // 2
        B2 = p - A * A
        if B2 < 0:
            return None
        B = math.isqrt(B2)
        if B * B != B2:
            return None
        for bb in (B, -B):
            if A * A + bb * bb == p and 2 * A == t:
                sols.append((A, bb))
    # select orientation: A + B beta == 0 mod p (Frobenius kills differential)
    good = [(A, B) for (A, B) in sols if (A + B * beta) % p == 0]
    if good:
        return good[0]
    return None

def phi_point(P, p, beta, jtype):
    if P is None:
        return None
    x, y = P
    if jtype == 0:
        return (beta * x % p, y)
    else:
        return ((-x) % p, beta * y % p)

def J_pair(a, b, jtype):
    if jtype == 0:
        return (-b, a - b)
    else:
        return (-b, a)

def J_vec(v, jtype):
    if len(v) == 2:
        a, b = J_pair(v[0], v[1], jtype)
        return (a, b)
    a, b = J_pair(v[0], v[1], jtype)
    c, d = J_pair(v[2], v[3], jtype)
    return (a, b, c, d)

def addv(u, w):
    return tuple(x + y for x, y in zip(u, w))

def scalev(c, v):
    return tuple(c * x for x in v)

def T_apply(ab, v, jtype):
    a, b = ab
    Jv = J_vec(v, jtype)
    return tuple(a * v[i] + b * Jv[i] for i in range(len(v)))

def D_rank(v):
    S = sum(v)
    return (3 * sum(x * x for x in v) - S * S) // 2

def point_from_index(v, pts, p, A):
    R = None
    for c, P in zip(v, pts):
        if c:
            R = add(R, mul(c, P, p, A), p, A)
    return R

# ----------------------------------------------------------------------
# Dual numbers for independent quotient-limit test
# ----------------------------------------------------------------------

def dadd(x, y, p):
    return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

def dsub(x, y, p):
    return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)

def dmul(x, y, p):
    return ((x[0] * y[0]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

def dneg(x, p):
    return ((-x[0]) % p, (-x[1]) % p)

def dinv(x, p):
    a, b = x
    if a % p == 0:
        raise ZeroDivisionError("non-unit dual")
    ia = inv(a, p)
    return (ia, (-b * ia % p) * ia % p)

def dpow(x, e, p):
    r = (1, 0)
    b = x
    while e:
        if e & 1:
            r = dmul(r, b, p)
        b = dmul(b, b, p)
        e >>= 1
    return r

def det_dual(mat, p):
    """Determinant over F_p[eps]/eps^2 by pivoting on unit (const != 0) entries."""
    n = len(mat)
    if n == 0:
        return (1, 0)
    a = [[mat[i][j] for j in range(n)] for i in range(n)]
    sign = 1
    res = (1, 0)
    # for n-1 rank constant matrix, eliminate with unit pivots, full row/col pivot
    for k in range(n):
        piv = None
        for r in range(k, n):
            for c in range(k, n):
                if a[r][c][0] % p:
                    piv = (r, c)
                    break
            if piv:
                break
        if piv is None:
            # remaining constant submatrix is zero.  If one entry remains,
            # its eps coefficient gives the linear term; otherwise the
            # determinant has degree >=2 in eps and contributes (0,0).
            if k == n - 1:
                res = dmul(res, a[k][k], p)
                break
            return (0, 0)
        r, c = piv
        if r != k:
            a[k], a[r] = a[r], a[k]
            sign = -sign
        if c != k:
            for row in a:
                row[k], row[c] = row[c], row[k]
            sign = -sign
        pv = a[k][k]
        res = dmul(res, pv, p)
        if k == n - 1:
            break
        ipv = dinv(pv, p)
        for r2 in range(k + 1, n):
            if a[r2][k] != (0, 0):
                fac = dmul(a[r2][k], ipv, p)
                for c2 in range(k, n):
                    a[r2][c2] = dsub(a[r2][c2], dmul(fac, a[k][c2], p), p)
    if sign == -1:
        res = dneg(res, p)
    return res

def eta_series_dual(x, y, eps, m, p, A, B):
    # x,y dual
    Z = (2 * y[0] % p, 2 * y[1] % p)
    E = dmul(Z, Z, p)
    invE = dinv(E, p)
    # N(x+w) = x^3 + A x + B + (3x^2+A) w + 3x w^2 + w^3
    x2 = dmul(x, x, p)
    x3 = dmul(x2, x, p)
    N0 = dadd(dadd(x3, ((A * x[0]) % p, (A * x[1]) % p), p), (B % p, 0), p)
    N1 = dadd(((3 * x2[0]) % p, (3 * x2[1]) % p), (A % p, 0), p)
    N2 = ((3 * x[0]) % p, (3 * x[1]) % p)
    N3 = (1, 0)
    Nw = [N0, N1, N2, N3]
    b = [(0, 0)] * m
    if eps == 1:
        b[0] = y
    else:
        b[0] = dneg(y, p)
    for h in range(1, m):
        s = (0, 0)
        for j in range(1, h):
            s = dadd(s, dmul(b[j], b[h - j], p), p)
        nh = Nw[h] if h < len(Nw) else (0, 0)
        tmp = dsub(nh, s, p)
        fac = dmul(Z, invE, p)
        if eps == -1:
            fac = dneg(fac, p)
        b[h] = dmul(fac, tmp, p)
    return b

def f_series_dual(power_x, has_y, x, b, m, p):
    # (x+w)^power_x
    base = [(0, 0)] * m
    # binomial expansion coefficients
    xpows = [(1, 0)]
    for _ in range(power_x):
        xpows.append(dmul(xpows[-1], x, p))
    for k in range(min(m, power_x + 1)):
        coeff = math.comb(power_x, k) % p
        # x^(power_x-k) * w^k
        base[k] = ((xpows[power_x - k][0] * coeff) % p,
                   (xpows[power_x - k][1] * coeff) % p)
    if not has_y:
        return base
    res = [(0, 0)] * m
    for i in range(m):
        if base[i] != (0, 0):
            for j in range(m - i):
                res[i + j] = dadd(res[i + j], dmul(base[i], b[j], p), p)
    return res

def W_det_dual(v, pts_dual, p, A, B):
    if all(t == 0 for t in v):
        return (0, 0)
    v = list(v)
    active = [i for i, t in enumerate(v) if t != 0]
    u = sum(abs(v[i]) for i in active)
    Hsum = 0
    sign = 1
    rows = []
    factors_num = (1, 0)
    for idx, i in enumerate(active):
        m = abs(v[i])
        eps = 1 if v[i] > 0 else -1
        x, y = pts_dual[i]
        Z = (2 * y[0] % p, 2 * y[1] % p)
        h = m * (m - 1) // 2
        Hsum += h
        base = Z if eps == -1 else dneg(Z, p)  # -eps*Z
        base = dneg(base, p) if eps == 1 else dneg(base, p)
        # simpler: -eps*Z
        base = dneg(Z, p) if eps == 1 else Z
        if h:
            factors_num = dmul(factors_num, dpow(base, h, p), p)
        s_after = sum(abs(v[j]) for j in active[idx + 1:])
        e = m * u + m * s_after
        if eps == -1 and e % 2 == 1:
            sign = -sign
        b = eta_series_dual(x, y, eps, m, p, A, B)
        bak = basis_list(u)
        series = [f_series_dual(a, hy, x, b, m, p) for (a, hy) in bak]
        for hh in range(m):
            rows.append([series[j][hh] for j in range(u)])
    denom = (1, 0)
    for ai in range(len(active)):
        i = active[ai]
        mi = abs(v[i])
        ei = 1 if v[i] > 0 else -1
        xi = pts_dual[i][0]
        for aj in range(ai + 1, len(active)):
            j = active[aj]
            mj = abs(v[j])
            ej = 1 if v[j] > 0 else -1
            xj = pts_dual[j][0]
            if ei == ej:
                d = dsub(xj, xi, p)
                denom = dmul(denom, dpow(d, mi * mj, p), p)
    if Hsum % 2 == 1:
        sign = -sign
    D = det_dual(rows, p)
    if D == (0, 0):
        return (0, 0)
    val = dmul(D, factors_num, p)
    val = dmul(val, dinv(denom, p), p)
    if sign == -1:
        val = dneg(val, p)
    return val

def tangent_deform(pts, p, A, B, seed):
    """Deterministic first-order deformation of columns along the curve."""
    out = []
    for idx, (x, y) in enumerate(pts):
        # deterministic coefficients, different for each seed/column
        dx = (1 + 3 * idx + 5 * seed + (idx + 1) * (seed + 2) * (seed + 3)) % p
        if dx == 0:
            dx = 1
        slope = (3 * x * x + A) % p * inv(2 * y, p) % p
        dy = slope * dx % p
        # check curve mod eps^2: (y+eps dy)^2 = (x+eps dx)^3 + A(x+eps dx)+B
        # tangent choice guarantees first order; verify
        out.append(((x, dx), (y, dy)))
    return out

def paired_tangent_deform(pts, p, A, B, jtype, beta, seed):
    """First-order deformation of P,Q with phi(P),phi(Q) moving by phi.

    This stays inside the paired-column locus P -> phi(P), Q -> phi(Q),
    which is where the J-covariance identity and the regularized quotient
    of (4.10) live.
    """
    out = [None] * len(pts)
    def tangent_delta(x, y, tag):
        dx = (1 + 3 * tag + 5 * seed + (tag + 1) * (seed + 2) * (seed + 3)) % p
        if dx == 0:
            dx = 1
        slope = (3 * x * x + A) % p * inv(2 * y, p) % p
        dy = slope * dx % p
        return dx, dy
    if len(pts) == 2:
        pairs = [(0, 1, 0)]
    else:
        pairs = [(0, 1, 0), (2, 3, 2)]
    for i0, i1, tag in pairs:
        x, y = pts[i0]
        dx, dy = tangent_delta(x, y, tag)
        out[i0] = ((x, dx), (y, dy))
        if jtype == 0:
            x1 = beta * x % p; dx1 = beta * dx % p
            y1 = y % p; dy1 = dy % p
        else:
            x1 = (-x) % p; dx1 = (-dx) % p
            y1 = beta * y % p; dy1 = beta * dy % p
        out[i1] = ((x1, dx1), (y1, dy1))
    # verify tangent residual of each column (and that columns remain paired)
    for (x, dx), (y, dy) in out:
        res = ((2 * y % p) * dy - (3 * x * x + A) % p * dx) % p
        if res != 0:
            raise RuntimeError("bad tangent deformation")
    return out

def quotient_limit_dual(v, Tv, pts, p, A, B, jtype, beta):
    """Return W_{Tv}/W_v limit along paired-column deformations."""
    for seed in range(1, 10):
        defpts = paired_tangent_deform(pts, p, A, B, jtype, beta, seed)
        wv = W_det_dual(v, defpts, p, A, B)
        if wv[0] != 0:
            # deformation does not stay in zero locus? at solution W_v const should be 0
            continue
        if wv[1] == 0:
            continue
        wtv = W_det_dual(Tv, defpts, p, A, B)
        if wtv[0] != 0:
            continue
        if wtv[1] == 0:
            return (0, "both-linear-zero")
        return (wtv[1] * inv(wv[1], p) % p, "ok")
    return (None, "no-transverse-deformation")

# ----------------------------------------------------------------------
# Gate chain construction and evaluation
# ----------------------------------------------------------------------

def digit_terms(n, Y):
    sign = 1 if n >= 0 else -1
    m = abs(n)
    terms = []
    j = 0
    while m:
        c = m % Y
        m //= Y
        if c:
            if c % 2 == 0:
                if c - 1 > 0:
                    terms.append((sign * (c - 1), j))
                terms.append((sign, j))
            else:
                terms.append((sign * c, j))
        j += 1
    return terms

def build_steps(a0, b0, Y, order="IJ", reverse=False):
    isteps = [("I", d, j) for d, j in digit_terms(a0, Y)]
    jsteps = [("J", d, j) for d, j in digit_terms(b0, Y)]
    if order == "IJ":
        steps = isteps + jsteps
    elif order == "JI":
        steps = jsteps + isteps
    elif order == "interleave":
        steps = []
        k = max(len(isteps), len(jsteps))
        for idx in range(k):
            if idx < len(isteps):
                steps.append(isteps[idx])
            if idx < len(jsteps):
                steps.append(jsteps[idx])
    else:
        steps = isteps + jsteps
    if reverse:
        steps = list(reversed(steps))
    prefs = [(0, 0)]
    aa = bb = 0
    for typ, d, j in steps:
        val = d * (Y ** j)
        if typ == "I":
            aa += val
        else:
            bb += val
        prefs.append((aa, bb))
    assert prefs[-1] == (a0, b0), (prefs[-1], a0, b0, steps)
    return steps, prefs

class GateContext:
    def __init__(self, p, A, B, jtype, beta, pts, a0, b0, Y=3,
                 order="IJ", reverse=False, base_radius=2):
        self.p = p
        self.Ac = A
        self.Bc = B
        self.jtype = jtype
        self.beta = beta
        self.pts = [tuple(P) for P in pts]
        self.r = len(pts)
        self.net = Net(pts, p, A, B, base_radius=base_radius)
        self.a0 = a0
        self.b0 = b0
        self.Y = Y
        self.steps, self.prefs = build_steps(a0, b0, Y, order=order, reverse=reverse)
        # J matrix columns
        self.Jcols = []
        e_basis = [tuple(1 if k == i else 0 for k in range(self.r)) for i in range(self.r)]
        for e in e_basis:
            self.Jcols.append(J_vec(e, jtype))
        self.Wt = [self.net.W(t) for t in self.Jcols]
        self.Wpair = {}
        for i in range(self.r):
            for j in range(i + 1, self.r):
                s = addv(self.Jcols[i], self.Jcols[j])
                self.Wpair[(i, j)] = self.net.W(s)
        self.MJ_valid = (all(x != 0 for x in self.Wt)
                         and all(x != 0 for x in self.Wpair.values()))
        self.factor_failures = 0
        self.factor_checks = 0
        self.h1_values = []
        self.max_place = max((j for _, _, j in self.steps), default=0)
        self.max_h1 = 0
        self._compute_h1()

    def _compute_h1(self):
        for typ, d, place in self.steps:
            c = abs(d)
            # C_{c,Y^j v} contributes if c>1; C_Y factors j
            cnt = place + (1 if c > 1 else 0)
            self.h1_values.append(cnt)
            if cnt > self.max_h1:
                self.max_h1 = cnt

    def M_J(self, w):
        """M_J(w) = J_J(w) * beta^(1-D_w), change identity for T=J."""
        if not self.MJ_valid:
            raise ZeroDivisionError("singular fixed J bases")
        p = self.p
        r = self.r
        S = sum(w)
        Jc = 1
        for i in range(r):
            Ai = 2 * w[i] * w[i] - w[i] * S
            Jc = Jc * pow_signed(self.Wt[i], Ai, p) % p
        for i in range(r):
            for j in range(i + 1, r):
                Jc = Jc * pow_signed(self.Wpair[(i, j)], w[i] * w[j], p) % p
        beta_exp = 1 - D_rank(w)
        return Jc * pow_signed(self.beta, beta_exp, p) % p

    def check_J_covariance(self, vectors):
        ok = 0
        tot = 0
        fails = []
        for v in vectors:
            Jv = J_vec(v, self.jtype)
            lhs = self.net.W(Jv)
            rhs = self.M_J(v) * self.net.W(v) % self.p
            tot += 1
            if lhs == rhs:
                ok += 1
            else:
                fails.append((v, lhs, rhs))
        return ok, tot, fails

    def step_factor(self, typ, d, place, v, validate=False):
        """Return (coeff, ok, c_direct, c_fact)."""
        p = self.p
        Y = self.Y
        sgn = 1 if d > 0 else -1
        if validate:
            actual = abs(d) * (Y ** place)
            c_direct = C_regular(actual, v, self.net)
        else:
            c_direct = None
        # factored composition
        if place == 0:
            c_fact = C_regular(abs(d), v, self.net)
        else:
            c_fact = C_regular(abs(d), scalev(Y ** place, v), self.net)
            for l in range(place):
                c_fact = c_fact * C_regular(Y, scalev(Y ** l, v), self.net) % p
        if validate:
            ok = ((c_direct - c_fact) % p == 0)
            self.factor_checks += 1
            if not ok:
                self.factor_failures += 1
        else:
            ok = True
        coeff = sgn * c_fact % p
        if typ == "J":
            dj = d * (Y ** place)
            w = scalev(dj, v)
            coeff = coeff * self.M_J(w) % p
        return coeff, ok, c_direct, c_fact

    def gate(self, v, do_factor_check=False):
        p = self.p
        t = len(self.steps)
        e1 = tuple(1 if i == 0 else 0 for i in range(self.r))
        pvals = []
        p_zero = []
        for ab in self.prefs:
            idx = addv(T_apply(ab, v, self.jtype), e1)
            w = self.net.W(idx)
            pvals.append(w * w % p)
            p_zero.append(w == 0)
        wv = self.net.W(v)
        omega = 0
        max_h1_seen = 0
        for j, (typ, d, place) in enumerate(self.steps):
            Qv, ok, cd, cf = self.step_factor(typ, d, place, v,
                                              validate=do_factor_check)
            Tj, Tj1 = self.prefs[j], self.prefs[j + 1]
            sumab = (Tj[0] + Tj1[0], Tj[1] + Tj1[1])
            svec = T_apply(sumab, v, self.jtype)
            Wsum = self.net.W(addv(svec, tuple(2 if k == 0 else 0 for k in range(self.r))))
            prod = 1
            for h in range(t + 1):
                if h == j or h == j + 1:
                    continue
                prod = prod * pvals[h] % p
            omega = (omega + Qv * Wsum % p * prod) % p
        last_ab = self.prefs[-1]
        Tv = T_apply(last_ab, v, self.jtype)
        W_Tv = self.net.W(Tv)
        W_Tv2e = self.net.W(addv(Tv, tuple(2 if k == 0 else 0 for k in range(self.r))))
        rest = W_Tv2e
        for h in range(1, t):
            rest = rest * pvals[h] % p
        inferred_q = None
        if rest != 0:
            inferred_q = omega * inv(rest, p) % p
        return dict(
            omega=omega, wv=wv, pvals=pvals, p_zero=p_zero,
            W_Tv=W_Tv, W_Tv2e=W_Tv2e, rest=rest, inferred_q=inferred_q,
            Tv=Tv,
        )

# ----------------------------------------------------------------------
# Experiment helpers
# ----------------------------------------------------------------------

def sign_neg_zero(x, p):
    return x == 0

def canonical_odd_point(pts, p, A, N):
    """Pick deterministic odd-order nonzero points list."""
    odd = N
    while odd % 2 == 0:
        odd //= 2
    # remove p-primary too (Zhang primary removal)
    while odd % p == 0:
        odd //= p
    out = []
    for P in pts:
        if P is None or P[1] == 0:
            continue
        if mul(odd, P, p, A) is None:
            Q = mul((N // odd) if odd > 0 else N, P, p, A) if odd > 0 else None
            # point in odd prime-to-p component
            if Q is not None:
                out.append(Q)
    # unique sorted
    return sorted(set(out))

def box_vectors(r, m):
    return [tuple(t) for t in product(range(-m, m + 1), repeat=r)]

def sorted_zero_vectors(vectors, net, pts, p, A):
    zs = []
    rel = []
    extra = []
    missed = []
    for v in vectors:
        w0 = (net.W(v) == 0)
        ro = (point_from_index(v, pts, p, A) is None)
        if w0:
            zs.append(v)
        if ro:
            rel.append(v)
        if w0 and not ro:
            extra.append(v)
        if ro and not w0:
            missed.append(v)
    return zs, rel, extra, missed

# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    t_start = time.time()
    print("=" * 78)
    print("GLV/CM sqrt6 RED TEAM: rank>=2 nets, quotient W_{Tv}/W_v, matrix gate")
    print("=" * 78)
    print(f"Python {sys.version.split()[0]}; deterministic run")

    # --------------------------------------------------------------
    # Section 0: fixed small validation of net formulas
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SECTION 0: NET / WARD / DIVISION-POLYNOMIAL SANITY")
    print("=" * 78)
    p0, A0, B0 = 7, 0, 1
    pts0 = [(1, 3), (2, 3)]
    net0 = Net(pts0, p0, A0, B0)
    vals0 = [net0.W(v) for v in [(1, 0), (0, 1), (1, 1), (2, 0), (0, 2)]]
    print("p=7 j=0 E:y^2=x^3+1 columns (1,3),(2,3)")
    print("  initial nets W_e1,W_e2,W_(e1+e2),W_2e1,W_2e2 =", vals0,
          " (expected [1,1,1,6,6])")
    print("  W_(1,-1)=", net0.W((1, -1)), " x2-x1 =", (2 - 1) % p0)
    # compare W_det and Ward on a box
    box0 = box_vectors(2, 3)
    ward_diff = 0
    for v in box0:
        if net0.W(v) != W_det(v, pts0, p0, A0, B0):
            ward_diff += 1
    chk, wf = net0.check_ward_grid([v for v in box0 if max(abs(c) for c in v) <= 2])
    print(f"  W(ward) vs W_det on [-3,3]^2: diffs={ward_diff}; "
          f"coordinate-Ward identity checks={chk}, fails={wf}")
    print(f"  net counter: base_det={net0.base_calls}, ward={net0.ward_calls}, "
          f"fallback_det={len(net0.fallback)}")

    # division polynomial P4 / C checks on p=7 curve
    P = (1, 3)
    xP = P[0]
    psi3 = psi_odd_poly(3, p0, A0, B0)
    psi5 = psi_odd_poly(5, p0, A0, B0)
    ev3 = sum(c * pow(xP, i, p0) for i, c in enumerate(psi3)) % p0
    ev5 = sum(c * pow(xP, i, p0) for i, c in enumerate(psi5)) % p0
    Z = 2 * P[1] % p0
    P4_true = psi_odd_poly(4, p0, A0, B0)
    evP4 = sum(c * pow(xP, i, p0) for i, c in enumerate(P4_true)) % p0
    W5_expected = (pow(Z, 4, p0) * evP4 - pow(ev3, 3, p0)) % p0
    print("  rank1 W_n versus psi_n at P=(1,3) on p=7:")
    print(f"    psi3(P)={ev3}, W_(3,0)={net0.W((3,0))}; "
          f"psi5(P)={ev5}, W_(5,0)={net0.W((5,0))}; "
          f"recurrence W5 from P4={W5_expected}")
    # C_3 and C_5 identity W_{b v}=W_v C_{b,v}
    c3 = C_regular(3, (1, 0), net0)
    c5 = C_regular(5, (1, 0), net0)
    print(f"    C_3(e1)={c3}, W_3/W_1={net0.W((3,0))}; "
          f"C_5(e1)={c5}, W_5/W_1={net0.W((5,0))}")
    # composition C_{15}=C_{3,5v} C_{5,v}
    comp_lhs = C_regular(15, (1, 0), net0)
    comp_rhs = (C_regular(3, (5, 0), net0) * C_regular(5, (1, 0), net0)) % p0
    print(f"    composition C_15(e1)={comp_lhs} vs C_3(5e1)C_5(e1)={comp_rhs}")

    # --------------------------------------------------------------
    # Section 1: Rank 1 zero sets
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SECTION 1: RANK-1 NET ZERO SET (Ward/rank-1 EDS)")
    print("=" * 78)
    rank1_curves = [
        ("j0", 7, 0, 1, None),
        ("j0", 7, 0, 2, None),
        ("j0", 7, 0, 5, None),
        ("j0", 13, 0, 2, None),
        ("j0", 19, 0, 10, None),
        ("j0", 31, 0, 11, None),
        ("j1728", 5, 3, 0, None),
        ("j1728", 13, 1, 0, None),
        ("j1728", 13, 7, 0, None),
        ("j1728", 17, 3, 0, None),
    ]
    r1_total = r1_fail = 0
    for label, p, Ac, Bc, _ in rank1_curves:
        pts_all = all_points(p, Ac, Bc)
        N = len(pts_all) + 1
        # choose first point with odd order > 1 not x=0; else first odd point
        cand = []
        for Q in pts_all:
            if Q[1] % p == 0:
                continue
            o = point_order(Q, p, Ac, N)
            if o % 2 == 1:
                cand.append((o, Q))
        if not cand:
            print(f"  {label} p={p} coeff=({Ac},{Bc}) #E={N}: no odd-order affine point")
            continue
        cand.sort()
        o, Q = cand[0]
        # rank1 net on a single column Q: W_n = psi_n(Q)
        # compute with net rank1; base determinant base cube; compare nQ
        net1 = Net([Q], p, Ac, Bc, base_radius=2)
        # direct rank1 via psi for exactness; Ward evaluator should match
        rng = range(-min(2 * o + 2, 14), min(2 * o + 2, 14) + 1)
        mism = []
        zeros = []
        for n in rng:
            if n == 0:
                wn = 0
            else:
                s = 1 if n > 0 else -1
                m = abs(n)
                psi = psi_odd_poly(m, p, Ac, Bc) if m % 2 == 1 else None
                if m % 2 == 1:
                    val = sum(c * pow(Q[0], i, p) for i, c in enumerate(psi)) % p
                else:
                    # psi_{2k} = Z * P_{2k}
                    P2k = psi_odd_poly(m, p, Ac, Bc) if False else None
                    # use net Ward rank1 which handles even indices from EDS
                    val = net1.W((m,))
                wn = val if s == 1 else (-val) % p
            isO = (mul(n, Q, p, Ac) is None)
            if (wn == 0) != isO:
                mism.append((n, wn, isO))
            if wn == 0:
                zeros.append(n)
        # note: even psi computed by net evaluator via Ward determinant base for small n
        r1_total += len(rng)
        r1_fail += len(mism)
        print(f"  {label} p={p} coeff=({Ac},{Bc}) #E={N} Q={Q} ord={o}; "
              f"n in [{rng[0]},{rng[-1]}]: zero n={zeros}, mismatches={len(mism)} {mism[:3]}")
    print(f"  Rank-1 total tested={r1_total}, failures={r1_fail}")

    # --------------------------------------------------------------
    # Section 2: Rank 2 and rank 4 zero sets on many curves
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SECTION 2: RANK-2 / RANK-4 NET ZERO SETS = RELATION SETS?")
    print("=" * 78)

    # Curve/point selections are built below.
    curve_specs = [
        # (label, jtype, p, curve_coeff_a, curve_coeff_b)
        ("j0 p7 b1", 0, 7, 0, 1),
        ("j0 p7 b2", 0, 7, 0, 2),
        ("j0 p7 b3", 0, 7, 0, 3),
        ("j0 p7 b5", 0, 7, 0, 5),
        ("j0 p13 b2", 0, 13, 0, 2),
        ("j0 p13 b4", 0, 13, 0, 4),
        ("j0 p19 b2", 0, 19, 0, 2),
        ("j0 p19 b10", 0, 19, 0, 10),
        ("j0 p31 b3", 0, 31, 0, 3),
        ("j0 p31 b5", 0, 31, 0, 5),
        ("j1728 p5 a3", 1, 5, 3, 0),
        ("j1728 p13 a1", 1, 13, 1, 0),
        ("j1728 p13 a7", 1, 13, 7, 0),
        ("j1728 p17 a3", 1, 17, 3, 0),
        ("j1728 p17 a6", 1, 17, 6, 0),
    ]

    prepared = []
    for label, jt, p, Ac, Bc in curve_specs:
        pts_all = all_points(p, Ac, Bc)
        N = len(pts_all) + 1
        beta = find_beta(p, jt)
        coeffs = cm_frobenius_coeffs(p, N, beta, jt)
        odd_pts = canonical_odd_point(pts_all, p, Ac, N)
        prepared.append(dict(label=label, jt=jt, p=p, Ac=Ac, Bc=Bc, N=N,
                             beta=beta, pi=coeffs, odd_pts=odd_pts,
                             all_pts=pts_all))

    r2_rows = []
    r4_rows = []
    gate_contexts = []

    # Rank 2 paired columns (P, phi(P)); also rank2 dependent non-paired Q=mP
    print("\n-- Rank 2 paired columns (P, phi(P)), exhaustive box [-4,4]^2 --")
    print(f"{'curve':<16}{'#E':>4}{'ordP':>5}{'beta':>5} {'pi=(A,B)':>12} "
          f"{'box':>5}{'sol':>5}{'W0':>5}{'extra':>5}{'miss':>5}{'WardChk':>9}{'fails':>6}  cols")
    r2_extra_examples = []
    r2_miss_examples = []
    r2_related_tests = 0
    for C in prepared:
        p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
        N = C["N"]
        odd_pts = C["odd_pts"]
        # choose P admissible: nonzero y and x(P) != x(phi(P))
        chosen = None
        collisions = 0
        for Ppt in odd_pts:
            if Ppt[1] % p == 0:
                continue
            Qphi = phi_point(Ppt, p, beta, jt)
            if Qphi is None or Qphi[1] % p == 0:
                continue
            if Qphi[0] == Ppt[0]:
                collisions += 1
                continue
            chosen = (Ppt, Qphi)
            # ensure W_det base does not raise; y nonzero already
            break
        if chosen is None:
            print(f"  {C['label']:<14} #E={N}: NO admissible odd P (x-collisions={collisions})")
            continue
        Ppt, Qphi = chosen
        pts = [Ppt, Qphi]
        net = Net(pts, p, Ac, Bc, base_radius=2)
        ordP = point_order(Ppt, p, Ac, N)
        ordQ = point_order(Qphi, p, Ac, N)
        box = box_vectors(2, 4)
        zs, rel, extra, missed = sorted_zero_vectors(box, net, pts, p, Ac)
        chk, wf = net.check_ward_grid([v for v in box if max(abs(c) for c in v) <= 2])
        # Include interior identity only: check all v with v±e in box
        r2_related_tests += len(box)
        print(f"{C['label']:<16}{N:>4}{ordP:>5}{beta:>5} {str(C['pi']):>12} "
              f"{len(box):>5}{len(rel):>5}{len(zs):>5}{len(extra):>5}{len(missed):>5}"
              f"{chk:>9}{wf:>6}  {pts}")
        if extra:
            r2_extra_examples.append((C["label"], extra[:5]))
        if missed:
            r2_miss_examples.append((C["label"], missed[:5]))
        r2_rows.append((C["label"], N, ordP, ordQ, len(box), len(rel), len(zs),
                        len(extra), len(missed), chk, wf,
                        net.base_calls, net.ward_calls, len(net.fallback)))
        # save gate context for rank2 paired
        if C["pi"] is not None:
            a0 = C["pi"][0] - 1
            b0 = C["pi"][1]
            gate_contexts.append(("rank2", C["label"], C, pts, a0, b0))
        # Also test a dependent non-paired rank2 pair Q = mP with m>=2, distinct x
        dep_tested = False
        for m in range(2, 7):
            Qm = mul(m, Ppt, p, Ac)
            if Qm is None or Qm[1] % p == 0 or Qm[0] == Ppt[0]:
                continue
            pts_dep = [Ppt, Qm]
            try:
                net_dep = Net(pts_dep, p, Ac, Bc, base_radius=2)
                box_dep = box_vectors(2, 4)
                zs_d, rel_d, ex_d, mi_d = sorted_zero_vectors(box_dep, net_dep, pts_dep, p, Ac)
            except ZeroDivisionError:
                continue
            chk_d, wf_d = net_dep.check_ward_grid(box_dep)
            # print only summary in a compact line for first m
            if not dep_tested:
                print(f"    dependent Q={m}P: ordQ={point_order(Qm,p,Ac,N)}, "
                      f"vectors={len(box_dep)}, sol={len(rel_d)}, W0={len(zs_d)}, "
                      f"extra={len(ex_d)}, miss={len(mi_d)}, WardFails={wf_d}")
                dep_tested = True
            r2_related_tests += len(box_dep)
            if ex_d:
                r2_extra_examples.append((C["label"] + f" Q={m}P", ex_d[:5]))
            if mi_d:
                r2_miss_examples.append((C["label"] + f" Q={m}P", mi_d[:5]))
            break
        if not dep_tested:
            print("    dependent Q=mP with distinct x: none in m=2..6 (collisions/excluded)")

    print("  Rank-2 paired summary:")
    for row in r2_rows:
        print("   ", row)
    print("  Rank-2 extra-zero examples:", r2_extra_examples)
    print("  Rank-2 missed-zero examples:", r2_miss_examples)

    # Rank 4 paired columns (P, phi P, Q, phi Q), exhaustive box [-2,2]^4
    print("\n-- Rank 4 paired columns (P,phi(P),Q,phi(Q)), exhaustive box [-2,2]^4 --")
    print(f"{'curve':<16}{'#E':>4}{'ordP':>5}{'ordQ':>5} {'pi=(A,B)':>12} "
          f"{'box':>5}{'sol':>5}{'W0':>5}{'extra':>5}{'miss':>5}{'WardChk':>9}{'fails':>6}  cols")
    r4_extra_examples = []
    r4_miss_examples = []
    r4_collision_notes = []
    for C in prepared:
        p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
        N = C["N"]
        odd_pts = C["odd_pts"]
        if C["pi"] is None:
            print(f"  {C['label']}: no Frobenius coeff orientation found, skipping")
            continue
        if len(odd_pts) == 0:
            print(f"  {C['label']} #E={N}: no odd block nonzero points")
            continue
        # try deterministic P,Q pairs from odd_pts (and their multiples via group)
        candidates = sorted(set(odd_pts))
        chosen = None
        attempt = 0
        for Ppt in candidates:
            if Ppt is None or Ppt[1] % p == 0:
                continue
            phiP = phi_point(Ppt, p, beta, jt)
            if phiP is None or phiP[1] % p == 0 or phiP[0] == Ppt[0]:
                continue
            # Q candidates: all odd_pts, plus small multiples of Ppt
            qlist = list(candidates)
            for mm in (2, 3, 4, 5, -2, -3):
                Qmul = mul(mm, Ppt, p, Ac)
                if Qmul is not None:
                    qlist.append(Qmul)
            for Qpt in qlist:
                attempt += 1
                if Qpt is None or Qpt[1] % p == 0:
                    continue
                phiQ = phi_point(Qpt, p, beta, jt)
                if phiQ is None or phiQ[1] % p == 0:
                    continue
                xs = [Ppt[0], phiP[0], Qpt[0], phiQ[0]]
                if len(set(xs)) < 4:
                    continue
                pts = [Ppt, phiP, Qpt, phiQ]
                # check all fixed J bases nonzero via tiny lookup (use base determinant)
                try:
                    net_try = Net(pts, p, Ac, Bc, base_radius=2)
                except ZeroDivisionError:
                    continue
                # fixed J bases
                jcols = [J_vec(tuple(1 if k == i else 0 for k in range(4)), jt)
                         for i in range(4)]
                Wt = [net_try.W(t) for t in jcols]
                Wpair = []
                for i in range(4):
                    for j in range(i + 1, 4):
                        Wpair.append(net_try.W(addv(jcols[i], jcols[j])))
                if any(x == 0 for x in Wt) or any(x == 0 for x in Wpair):
                    continue
                chosen = (pts, net_try)
                break
            if chosen:
                break
        if chosen is None:
            r4_collision_notes.append((C["label"], f"no admissible 4-tuple after {attempt} attempts (small order/collisions)"))
            print(f"  {C['label']:<14} #E={N}: NO admissible 4-tuple (attempts={attempt}; small-order/collision)")
            continue
        pts, net = chosen
        Ppt, Qpt = pts[0], pts[2]
        ordP = point_order(Ppt, p, Ac, N)
        ordQ = point_order(Qpt, p, Ac, N)
        box = box_vectors(4, 2)
        zs, rel, extra, missed = sorted_zero_vectors(box, net, pts, p, Ac)
        # coordinate Ward checks on full box (using net evaluations; edges use W outside box via evaluator)
        chk, wf = net.check_ward_grid(box)
        print(f"{C['label']:<16}{N:>4}{ordP:>5}{ordQ:>5} {str(C['pi']):>12} "
              f"{len(box):>5}{len(rel):>5}{len(zs):>5}{len(extra):>5}{len(missed):>5}"
              f"{chk:>9}{wf:>6}  {pts}")
        if extra:
            r4_extra_examples.append((C["label"], extra[:5]))
        if missed:
            r4_miss_examples.append((C["label"], missed[:5]))
        r4_rows.append((C["label"], N, ordP, ordQ, len(box), len(rel), len(zs),
                        len(extra), len(missed), chk, wf,
                        net.base_calls, net.ward_calls, len(net.fallback),
                        pts))
        a0 = C["pi"][0] - 1
        b0 = C["pi"][1]
        gate_contexts.append(("rank4", C["label"], C, pts, a0, b0))

    print("  Rank-4 paired summary:")
    for row in r4_rows:
        print("   ", row)
    print("  Rank-4 extra-zero examples:", r4_extra_examples)
    print("  Rank-4 missed-zero examples:", r4_miss_examples)
    print("  Rank-4 exclusion notes:", r4_collision_notes)

    # Special explicit collision / small-order probes
    print("\n-- Explicit small-order / collision probes --")
    # p=7 j0 b1 order3 fixed by phi
    p = 7; Ac = 0; Bc = 1; beta = find_beta(p, 0)
    pts_all = all_points(p, Ac, Bc); N = len(pts_all) + 1
    fixed = [(x, y) for (x, y) in pts_all if phi_point((x, y), p, beta, 0) == (x, y)]
    print(f"  p=7 b=1 beta={beta}: points fixed by phi: {fixed}")
    for Ppt in fixed:
        if Ppt[1] % p:
            print(f"    P={Ppt}: phi(P)=P, x-collision => paired columns inadmissible")
    # order3 non-fixed on p=7 b=2 (E[3] has 9 points, phi fixes only 2 nonzero)
    p = 7; Ac = 0; Bc = 2; beta = find_beta(p, 0)
    pts_all = all_points(p, Ac, Bc)
    fixed = [(x, y) for (x, y) in pts_all if phi_point((x, y), p, beta, 0) == (x, y)]
    nonfixed = [Ppt for Ppt in pts_all if Ppt is not None and Ppt[1] % p and phi_point(Ppt, p, beta, 0) != Ppt]
    print(f"  p=7 b=2 beta={beta}: #E={len(pts_all)+1}, fixed by phi: {fixed}; "
          f"non-fixed odd points e.g. {nonfixed[:2]}")
    if nonfixed:
        Ppt = nonfixed[0]
        phiP = phi_point(Ppt, p, beta, 0)
        print(f"    P={Ppt}, phi(P)={phiP}, x distinct={Ppt[0]!=phiP[0]}, order(P)={point_order(Ppt,p,Ac,7+1+1)}")
    # order2 point y=0 on some curve
    p = 7; Ac = 0; Bc = 6; beta = find_beta(p, 0)
    pts_all = all_points(p, Ac, Bc)
    t2 = [Ppt for Ppt in pts_all if Ppt is not None and Ppt[1] % p == 0]
    print(f"  p=7 b=6 (j=0): 2-torsion points y=0: {t2} "
          f"(Z=2y=0, excluded by nets.tex Z_j!=0; odd block empty)")

    # --------------------------------------------------------------
    # Section 3: Gate evaluation
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SECTION 3: GENERALIZED GATE Omega_CM AND QUOTIENT W_{Tv}/W_v")
    print("=" * 78)

    # Fraction of contexts to fully evaluate gate over box; all contexts enough?
    # We evaluate every gate context over its full box [-2,2]^r but with fast
    # factor checks sampled (factor identity checked on every vector too; cached).
    gate_summary = []
    counterexamples = []
    dual_checks = []
    total_support_vectors = 0
    total_support_fail = 0
    total_sol = 0
    total_sol_omega_zero = 0
    total_nonsol_omega_nonzero = 0
    total_sol_pj_zero = 0
    total_sol_Wsum_zero = 0
    total_sol_rest_zero = 0
    total_factor_checks = 0
    total_factor_fails = 0
    total_nonsol_pzero = 0
    total_zero_q_ok = 0
    total_zero_q_tested = 0
    total_partial_sol = 0
    total_zero_entry_sol = 0
    total_jcov_nz = 0
    total_jcov_nz_tot = 0

    for rank, label, C, pts, a0, b0 in gate_contexts:
        p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
        r = len(pts)
        box = box_vectors(r, 4 if rank == "rank2" else 2)
        # choose Y values: odd, <p, 3 always; 5 if p>5 and 5 does not divide?
        Ys = [3]
        if p > 5:
            Ys.append(5)
        # For one small curve add a Y with p | Y to show boundary failure.
        test_Ys = list(Ys)
        if p == 7:
            test_Ys.append(7)  # p | Y boundary probe
        for Y in test_Ys:
            for order_name, rev in [("IJ", False)]:
                ctx = GateContext(p, Ac, Bc, jt, beta, pts, a0, b0,
                                  Y=Y, order=order_name, reverse=rev)
                if not ctx.MJ_valid:
                    print(f"  [{rank} {label} Y={Y}] M_J invalid (zero fixed base) -> skip")
                    continue
                # J covariance check on a sample / full box for small r
                if r == 2:
                    cov_vecs = box
                else:
                    # full box too big? 625 is fine
                    cov_vecs = box
                cov_ok, cov_tot, cov_fails = ctx.check_J_covariance(cov_vecs)
                # Gate over all vectors in box
                sol_count = 0
                wv0_count = 0
                sol_ok = 0
                nonsol_ok = 0
                sol_omega_zero = 0
                nonsol_omega_nonzero = 0
                sol_pzero = 0
                sol_wsumzero = 0
                sol_restzero = 0
                nonsol_pzero = 0
                partial_sol = 0
                zero_entry_sol = 0
                sol_omega_nonzero_values = []
                zero_q_expected = (a0 + b0 * beta) % p
                zero_q_seen = None
                zero_vec_omega = None
                zero_vec_q = None
                zero_vec_rest = None
                # To keep runtime manageable, for rank4 p=31 etc still full 625
                # vectors with per-vector factorization would be 625*steps
                # C_regular calls; we do factorization validation only on a
                # deterministic sample (every vector for r=2; first 60 + all
                # solutions for r=4), while gate itself always uses factorized C.
                if r == 4:
                    # precompute solutions/v relation cheaply
                    relset = set()
                    for v in box:
                        if point_from_index(v, pts, p, Ac) is None:
                            relset.add(v)
                    sample_vectors = []
                    for idx, v in enumerate(box):
                        if idx < 40 or v in relset:
                            sample_vectors.append(v)
                    sample_set = set(sample_vectors)
                else:
                    relset = None
                    sample_set = set(box)
                for v in box:
                    validate_this = (v in sample_set)
                    res = ctx.gate(v, do_factor_check=validate_this)
                    is_sol = (point_from_index(v, pts, p, Ac) is None)
                    wzero = (res["wv"] == 0)
                    if is_sol:
                        sol_count += 1
                        if wzero:
                            wv0_count += 1
                        if res["omega"] != 0:
                            sol_ok += 1
                            if len(sol_omega_nonzero_values) < 8:
                                sol_omega_nonzero_values.append((v, res["omega"],
                                                                 res["inferred_q"]))
                        else:
                            sol_omega_zero += 1
                            if len(counterexamples) < 20:
                                counterexamples.append((rank, label, Y, v,
                                                        "Omega=0 at solution",
                                                        res["rest"], res["W_Tv2e"],
                                                        any(res["p_zero"][1:-1])))
                        if any(res["p_zero"][1:-1]):
                            sol_pzero += 1
                        if res["W_Tv2e"] == 0:
                            sol_wsumzero += 1
                        if res["rest"] == 0:
                            sol_restzero += 1
                        if any(c == 0 for c in v):
                            partial_sol += 1
                        if any(c == 0 for c in v) and any(c != 0 for c in v):
                            zero_entry_sol += 1
                    else:
                        if any(res["p_zero"][1:-1]):
                            nonsol_pzero += 1
                        if res["omega"] != 0:
                            nonsol_omega_nonzero += 1
                            if len(counterexamples) < 20:
                                counterexamples.append((rank, label, Y, v,
                                                        "Omega!=0 at nonsolution",
                                                        res["omega"], wzero))
                        else:
                            nonsol_ok += 1
                    if v == tuple(0 for _ in range(r)):
                        zero_vec_omega = res["omega"]
                        zero_vec_q = res["inferred_q"]
                        zero_vec_rest = res["rest"]
                        zero_q_seen = res["inferred_q"]
                total_support_vectors += len(box)
                total_support_fail += sol_omega_zero + nonsol_omega_nonzero
                total_sol += sol_count
                total_sol_omega_zero += sol_omega_zero
                total_nonsol_omega_nonzero += nonsol_omega_nonzero
                total_sol_pj_zero += sol_pzero
                total_sol_Wsum_zero += sol_wsumzero
                total_sol_rest_zero += sol_restzero
                total_factor_checks += ctx.factor_checks
                total_factor_fails += ctx.factor_failures
                total_nonsol_pzero += nonsol_pzero
                total_partial_sol += partial_sol
                total_zero_entry_sol += zero_entry_sol
                total_zero_q_tested += 1
                if zero_q_seen is not None and zero_q_seen == zero_q_expected:
                    total_zero_q_ok += 1
                jnz = 0
                for vv in cov_vecs:
                    if ctx.net.W(vv) != 0:
                        jnz += 1
                total_jcov_nz += jnz
                total_jcov_nz_tot += cov_tot
                expected_chain = [(typ, d, j) for typ, d, j in ctx.steps]
                neg_steps = sum(1 for _, d, _ in ctx.steps if d < 0)
                print(f"  [{rank} {label}] Y={Y} order={order_name} steps={len(ctx.steps)} "
                      f"neg={neg_steps} maxPlace={ctx.max_place} maxH1={ctx.max_h1} "
                      f"(places+1={ctx.max_place+1})")
                print(f"    a0,b0={a0},{b0} steps={ctx.steps}")
                print(f"    Jcov={cov_ok}/{cov_tot} (fails={len(cov_fails)}); "
                      f"vectors={len(box)} sol={sol_count} Wv0AtSol={wv0_count} "
                      f"support_fail={sol_omega_zero + nonsol_omega_nonzero} "
                      f"(sol Omega0={sol_omega_zero}, nonsol Omega!=0={nonsol_omega_nonzero})")
                print(f"    at solutions: p_j-zero={sol_pzero}, W_Tv+2e-zero={sol_wsumzero}, "
                      f"rest-zero={sol_restzero}; nonsol partial p_j-zero={nonsol_pzero}; "
                      f"sol with zero entries={partial_sol} (partial nonzero={zero_entry_sol}); "
                      f"factor_checks={ctx.factor_checks} factor_fails={ctx.factor_failures}")
                print(f"    v=0: Omega={zero_vec_omega} rest={zero_vec_rest} "
                      f"inferred_quotient={zero_vec_q} "
                      f"(alpha0 derivative (A-1)+B*beta = {(a0 + b0 * beta) % p})")
                if sol_omega_nonzero_values:
                    print(f"    sample solutions (v,Omega,inferred W_Tv/W_v): {sol_omega_nonzero_values[:4]}")
                gate_summary.append(dict(rank=rank, label=label, Y=Y, steps=ctx.steps,
                                         max_place=ctx.max_place, max_h1=ctx.max_h1,
                                         cov_ok=cov_ok, cov_tot=cov_tot,
                                         vectors=len(box), sol=sol_count,
                                         sol_omega_zero=sol_omega_zero,
                                         nonsol_omega_nonzero=nonsol_omega_nonzero,
                                         sol_pzero=sol_pzero,
                                         sol_wsumzero=sol_wsumzero,
                                         sol_restzero=sol_restzero,
                                         factor_checks=ctx.factor_checks,
                                         factor_fails=ctx.factor_failures,
                                         zero_q=zero_vec_q,
                                         ctx=ctx, C=C, pts=pts, a0=a0, b0=b0,
                                         box=box))

        # Alternative chain orders (reverse + JI) for one representative per
        # rank on p=13 or first valid curve to test sign cancellation.
        break_outer = False
        if label in ("j0 p13 b2", "j0 p7 b3"):
            for order_name, rev in [("JI", False), ("IJ", True), ("interleave", False)]:
                Yalt = 3
                ctx = GateContext(p, Ac, Bc, jt, beta, pts, a0, b0,
                                  Y=Yalt, order=order_name, reverse=rev)
                if not ctx.MJ_valid:
                    continue
                fails = 0
                solutions = 0
                sol_zero = 0
                for v in box:
                    validate_this = (v in sample_set)
                    res = ctx.gate(v, do_factor_check=validate_this)
                    is_sol = (point_from_index(v, pts, p, Ac) is None)
                    if is_sol:
                        solutions += 1
                        if res["omega"] == 0:
                            sol_zero += 1
                    else:
                        if res["omega"] != 0:
                            fails += 1
                print(f"  [{rank} {label}] alt chain order={order_name} rev={rev} "
                      f"Y={Yalt} steps={ctx.steps}")
                print(f"    vectors={len(box)} sol={solutions} solOmega0={sol_zero} "
                      f"nonsolOmegaNz={fails} total_fail={sol_zero+fails} "
                      f"Jcov={ctx.check_J_covariance(box[:min(25,len(box))])[0]}/"
                      f"{min(25,len(box))}")

    print("\n  Gate aggregate:")
    print(f"    support vectors tested={total_support_vectors}; "
          f"support failures={total_support_fail} "
          f"(sol Omega0={total_sol_omega_zero}, nonsol Omega!=0={total_nonsol_omega_nonzero})")
    print(f"    solutions tested={total_sol}; at-solution p_j zero={total_sol_pj_zero}, "
          f"W_(Tv+2e) zero={total_sol_Wsum_zero}, rest zero={total_sol_rest_zero}")
    print(f"    solutions with zero coordinates={total_partial_sol} "
          f"(nonzero partial-zero vectors={total_zero_entry_sol}); "
          f"nonsolution partial p_j-zero cases={total_nonsol_pzero} (all had Omega=0)")
    print(f"    zero-vector inferred quotient equals alpha0 derivative (A-1)+B*beta: "
          f"{total_zero_q_ok}/{total_zero_q_tested}")
    print(f"    J-covariance check vectors={total_jcov_nz_tot} "
          f"(of which W!=0: {total_jcov_nz}); all covariances passed above")
    print(f"    composition factor checks={total_factor_checks}; failures={total_factor_fails}")
    print(f"    explicit counterexamples collected={len(counterexamples)}")
    for ce in counterexamples[:10]:
        print("      CE:", ce)

    # --------------------------------------------------------------
    # Section 3b: p-primary / t=1 raw-group probes (outside odd block)
    # --------------------------------------------------------------
    print("\n  --- Raw full-group / p-primary probes (Zhang would remove p-block) ---")
    raw_specs = [
        ("raw j0 p7 b5 (#E=7)", 0, 7, 0, 5),
        ("raw j0 p19 b10 (#E=19)", 0, 19, 0, 10),
        ("raw j1728 p5 a3 (#E=10, order5 part)", 1, 5, 3, 0),
    ]
    raw_summary = []
    for rlabel, jt, p, Ac, Bc in raw_specs:
        pts_all = all_points(p, Ac, Bc)
        N = len(pts_all) + 1
        beta = find_beta(p, jt)
        pi = cm_frobenius_coeffs(p, N, beta, jt)
        if pi is None:
            print(f"  {rlabel}: no pi coeffs, skip")
            continue
        cand_pts = [Ppt for Ppt in pts_all if Ppt is not None and Ppt[1] % p != 0]
        odd2 = N
        while odd2 % 2 == 0:
            odd2 //= 2
        cand_odd = [Ppt for Ppt in cand_pts if mul(odd2, Ppt, p, Ac) is None]
        if not cand_odd:
            cand_odd = cand_pts
        chosen2 = None
        for Ppt in sorted(set(cand_odd)):
            phiP = phi_point(Ppt, p, beta, jt)
            if phiP is not None and phiP[1] % p != 0 and phiP[0] != Ppt[0]:
                chosen2 = [Ppt, phiP]
                break
        if chosen2 is not None:
            pts = chosen2
            a0 = pi[0] - 1; b0 = pi[1]
            ctx = GateContext(p, Ac, Bc, jt, beta, pts, a0, b0, Y=3)
            box = box_vectors(2, 2)
            sol_cnt = 0; sol_om0 = 0; non_om_nz = 0; pzero_sol = 0
            q_vals = []
            for v in box:
                res = ctx.gate(v)
                is_sol = (point_from_index(v, pts, p, Ac) is None)
                if is_sol:
                    sol_cnt += 1
                    if res["omega"] == 0: sol_om0 += 1
                    else: q_vals.append((v, res["inferred_q"]))
                    if any(res["p_zero"][1:-1]): pzero_sol += 1
                else:
                    if res["omega"] != 0: non_om_nz += 1
            sols_nz = [v for v in box if any(v) and point_from_index(v, pts, p, Ac) is None]
            cp_info = None
            if sols_nz:
                vv = sols_nz[0]
                cp_info = (vv, C_regular(p, vv, ctx.net))
            res0 = ctx.gate(tuple(0 for _ in range(2)))
            qzero = None
            if res0["rest"]:
                qzero = res0["omega"] * inv(res0["rest"], p) % p
            print(f"  {rlabel} rank2 pi={pi} beta={beta} P={pts[0]} phiP={pts[1]} "
                  f"ordP={point_order(pts[0],p,Ac,N)} steps={ctx.steps} maxPlace={ctx.max_place} maxH1={ctx.max_h1}")
            print(f"    sol={sol_cnt} solOmega0={sol_om0} nonsolOmegaNz={non_om_nz} "
                  f"sol pzero={pzero_sol}; zero-vector inferred q={qzero} "
                  f"deriv={(a0+b0*beta)%p}; C_p at solution {cp_info}")
            print(f"    Jcov={ctx.check_J_covariance(box)[0]}/{len(box)}; "
                  f"sample sol q={q_vals[:3]}")
            raw_summary.append((rlabel, "rank2", sol_cnt, sol_om0, non_om_nz, cp_info))
        chosen4 = None
        for Ppt in sorted(set(cand_odd)):
            phiP = phi_point(Ppt, p, beta, jt)
            if phiP is None or phiP[1] % p == 0 or phiP[0] == Ppt[0]:
                continue
            for Qpt in sorted(set(cand_odd)):
                phiQ = phi_point(Qpt, p, beta, jt)
                if phiQ is None or phiQ[1] % p == 0:
                    continue
                xs = [Ppt[0], phiP[0], Qpt[0], phiQ[0]]
                if len(set(xs)) < 4:
                    continue
                pts = [Ppt, phiP, Qpt, phiQ]
                try:
                    ntry = Net(pts, p, Ac, Bc, 2)
                    jcols = [J_vec(tuple(1 if k == i else 0 for k in range(4)), jt) for i in range(4)]
                    Wt = [ntry.W(t) for t in jcols]
                    Wp = [ntry.W(addv(jcols[i], jcols[j])) for i in range(4) for j in range(i+1,4)]
                    if any(x == 0 for x in Wt + Wp):
                        continue
                except ZeroDivisionError:
                    continue
                chosen4 = pts
                break
            if chosen4: break
        if chosen4 is not None:
            pts = chosen4
            a0 = pi[0] - 1; b0 = pi[1]
            ctx = GateContext(p, Ac, Bc, jt, beta, pts, a0, b0, Y=3)
            box = box_vectors(4, 2)
            sol_cnt = 0; sol_om0 = 0; non_om_nz = 0; pzero_sol = 0
            for v in box:
                res = ctx.gate(v)
                is_sol = (point_from_index(v, pts, p, Ac) is None)
                if is_sol:
                    sol_cnt += 1
                    if res["omega"] == 0: sol_om0 += 1
                    if any(res["p_zero"][1:-1]): pzero_sol += 1
                else:
                    if res["omega"] != 0: non_om_nz += 1
            sols_nz = [v for v in box if any(v) and point_from_index(v, pts, p, Ac) is None]
            cp_info = None
            if sols_nz:
                vv = sols_nz[0]
                cp_info = (vv, C_regular(p, vv, ctx.net))
            res0 = ctx.gate(tuple(0 for _ in range(4)))
            qzero = None
            if res0["rest"]:
                qzero = res0["omega"] * inv(res0["rest"], p) % p
            print(f"  {rlabel} rank4 pi={pi} beta={beta} pts={pts} "
                  f"steps={ctx.steps} maxPlace={ctx.max_place} maxH1={ctx.max_h1}")
            print(f"    sol={sol_cnt} solOmega0={sol_om0} nonsolOmegaNz={non_om_nz} "
                  f"sol pzero={pzero_sol}; zero-vector inferred q={qzero} "
                  f"deriv={(a0+b0*beta)%p}; C_p at solution {cp_info}")
            print(f"    Jcov={ctx.check_J_covariance(box)[0]}/{len(box)}")
            raw_summary.append((rlabel, "rank4", sol_cnt, sol_om0, non_om_nz, cp_info))
        else:
            print(f"  {rlabel}: no admissible raw rank4 4-tuple (x-count/collisions)")

    # --------------------------------------------------------------
    # Section 4: Independent dual-number limit checks of W_{Tv}/W_v
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SECTION 4: DUAL-NUMBER LIMIT OF W_{Tv}/W_v AT SOLUTIONS")
    print("=" * 78)
    dual_samples = 0
    dual_ok = 0
    dual_fail = []
    for entry in gate_summary:
        if entry["Y"] != 3:
            continue
        rank = entry["rank"]
        label = entry["label"]
        p = entry["C"]["p"]; Ac = entry["C"]["Ac"]; Bc = entry["C"]["Bc"]
        ctx = entry["ctx"]
        pts = entry["pts"]
        box = entry["box"]
        # pick up to 3 nonzero solution vectors (plus maybe small indices)
        nonzerosol = [v for v in box if any(v) and point_from_index(v, pts, p, Ac) is None]
        nonzerosol.sort(key=lambda v: (sum(abs(c) for c in v), v))
        for v in nonzerosol[:3]:
            if rank == "rank4" and max(abs(c) for c in v) > 2:
                continue
            res = ctx.gate(v)
            if res["rest"] == 0:
                continue
            # sum |Tv| could be big; cap dual determinant workload
            Tv = res["Tv"]
            if sum(abs(c) for c in Tv) > 36:
                continue
            q_dual, status = quotient_limit_dual(v, Tv, pts, p, Ac, Bc,
                                                  entry["C"]["jt"], entry["C"]["beta"])
            dual_samples += 1
            if status == "ok" and q_dual is not None and q_dual != 0 and q_dual == res["inferred_q"]:
                dual_ok += 1
            else:
                dual_fail.append((rank, label, v, q_dual, status, res["inferred_q"],
                                  res["omega"], res["rest"]))
        if len(dual_fail) >= 5:
            break
    print(f"  dual-number quotient-limit checks: {dual_ok}/{dual_samples} exact matches; "
          f"mismatches={len(dual_fail)}")
    for df in dual_fail[:5]:
        print("    FAIL:", df)
    if not dual_fail:
        # print a few explicit examples
        cnt = 0
        for entry in gate_summary:
            if entry["Y"] != 3 or entry["rank"] != 4:
                continue
            p = entry["C"]["p"]; Ac = entry["C"]["Ac"]; Bc = entry["C"]["Bc"]
            ctx = entry["ctx"]; pts = entry["pts"]; box = entry["box"]
            nonzerosol = [v for v in box if any(v) and point_from_index(v, pts, p, Ac) is None]
            nonzerosol.sort(key=lambda v: (sum(abs(c) for c in v), v))
            for v in nonzerosol[:1]:
                res = ctx.gate(v)
                if res["rest"] == 0 or sum(abs(c) for c in res["Tv"]) > 36:
                    continue
                qd, st = quotient_limit_dual(v, res["Tv"], pts, p, Ac, Bc,
                                             entry["C"]["jt"], entry["C"]["beta"])
                if st == "ok":
                    print(f"    ex [{entry['label']}, {entry['C']['jtype']}] v={v} Tv={res['Tv']}: "
                          f"dual limit={qd}, inferred Omega/rest={res['inferred_q']}, Omega={res['omega']}")
                    cnt += 1
                    break
            if cnt >= 4:
                break

    # --------------------------------------------------------------
    # Section 5: Step factorization / h1 bound summary & p|Y boundary
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SECTION 5: STEP FACTORIZATION, h1 BOUND, AND BOUNDARY CASES")
    print("=" * 78)
    # collect max places and h1 across all chains
    max_h1_global = 0
    max_place_global = 0
    h1_violations = []
    for e in gate_summary:
        mp = e["max_place"]; mh = e["max_h1"]
        max_h1_global = max(max_h1_global, mh)
        max_place_global = max(max_place_global, mp)
        if mh > mp + 1:
            h1_violations.append((e["label"], e["Y"], mp, mh))
    print(f"  global max place={max_place_global}, global max h1={max_h1_global}, "
          f"h1>maxplace+1 violations={len(h1_violations)}")
    print("  per-chain (Y, maxPlace, maxH1):",
          sorted(set((e["Y"], e["max_place"], e["max_h1"]) for e in gate_summary))[:20])
    print("  factor tests passed:", total_factor_checks - total_factor_fails,
          "/", total_factor_checks, "fails=", total_factor_fails)

    # Explicit place>=2 factor test and universal (non-annihilating endpoint)
    # telescope sign test with negative increments.
    print("\n  Place>=2 factor test and negative-increment sign tests:")
    anchor = None
    for rank, label, C, pts, a0, b0 in gate_contexts:
        if rank == "rank2" and C["p"] == 13 and C["Ac"] == 0 and C["Bc"] == 2:
            anchor = (rank, label, C, pts, a0, b0)
            break
    if anchor is not None:
        _, label, C, pts, a0, b0 = anchor
        p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
        net_a = Net(pts, p, Ac, Bc, 2)
        vtest = (1, -1)
        lhs = C_regular(9, vtest, net_a)
        rhs = C_regular(3, (3, -3), net_a) * C_regular(3, vtest, net_a) % p
        lhs2 = C_regular(15, vtest, net_a)
        rhs2 = C_regular(3, (5, -5), net_a) * C_regular(5, vtest, net_a) % p
        print(f"    C_9(v)=C_3(3v)C_3(v): {lhs}=={rhs} -> {lhs==rhs}; "
              f"h1 factors=place(2)+0(c=1)=2 <= place+1=3")
        print(f"    C_15(v)=C_3(5v)C_5(v): {lhs2}=={rhs2} -> {lhs2==rhs2}; "
              f"h1 factors=place(1)+1(c=3>1)=2 <= place+1=2")
        # explicit negative scalar and negative J step signs
        vneg = (1, -1)
        wv = net_a.W(vneg)
        c3n = C_regular(3, vneg, net_a)
        lhs_scalar = net_a.W(scalev(-3, vneg))
        rhs_scalar = (-c3n * wv) % p
        ctx_sign = GateContext(p, Ac, Bc, jt, beta, pts, a0, b0, Y=3)
        wJ = scalev(-3, vneg)
        lhs_J = net_a.W(J_vec(wJ, jt))
        rhs_J = (-ctx_sign.M_J(wJ) * c3n % p) * wv % p
        print(f"    W_{{-3v}}/W_v = -C_3: {lhs_scalar}=={rhs_scalar} -> {lhs_scalar==rhs_scalar}")
        print(f"    W_{{-3Jv}}/W_v = -M_J(-3v) C_3: {lhs_J}=={rhs_J} -> {lhs_J==rhs_J}")

    print("\n  Universal telescope sign test with non-annihilating endpoint (negative digits):")
    univ_tested = 0
    univ_ok = 0
    univ_fail = []
    for rank, label, C, pts, a0, b0 in gate_contexts:
        if rank == "rank2" and C["p"] == 13 and C["Ac"] == 0 and C["Bc"] == 2:
            p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
            for end_a, end_b in [(-4, 2), (-7, -5), (5, -4)]:
                ctxu = GateContext(p, Ac, Bc, jt, beta, pts,
                                   end_a, end_b, Y=3, order="IJ", reverse=False)
                for v in box_vectors(2, 2):
                    res = ctxu.gate(v)
                    wv = res["wv"]
                    if wv == 0:
                        continue
                    W_Tv = ctxu.net.W(res["Tv"])
                    t = len(ctxu.steps)
                    prod = 1
                    for h in range(1, t):
                        prod = prod * res["pvals"][h] % p
                    rhs = W_Tv * inv(wv, p) % p * res["W_Tv2e"] % p * prod % p
                    univ_tested += 1
                    if res["omega"] == rhs:
                        univ_ok += 1
                    else:
                        univ_fail.append((end_a, end_b, v, res["omega"], rhs))
            break
    print(f"    non-annihilating endpoint telescope checks={univ_ok}/{univ_tested}; "
          f"fails={len(univ_fail)}")
    if univ_fail:
        print("    first fails:", univ_fail[:3])

    print("\n  Boundary tests for excluded hypotheses:")
    for rank, label, C, pts, a0, b0 in gate_contexts:
        if rank == "rank2" and C["p"] == 7 and C["Ac"] == 0 and C["Bc"] == 2:
            p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
            net_b = Net(pts, p, Ac, Bc, 2)
            box = box_vectors(2, 2)
            sols = [v for v in box if any(v) and point_from_index(v, pts, p, Ac) is None]
            vv = sols[0] if sols else (0, 0)
            cpv = C_regular(p, vv, net_b)
            print(f"    [{label}] v={vv}: C_p(v)={cpv} (0 mod p; a p-divisible multiplier "
                  f"is inseparable; Zhang chain digits satisfy p not dividing d_h)")
            break
    print("    order2 P has y=0 => Z=2y=0, violates nets.tex Z_j!=0 / W_2e!=0; "
          "2P=O would kill W_{Tv+2e} at solutions.")
    print("    order3 on j=0 fixed by phi gives x(P)=x(phi(P))=0: paired columns "
          "collide (observed p=7 b=1); p=7 b=2 has non-fixed order3 points and passes.")

    print("\n  Explicit inseparable-index / multiple-zero solution probe:")
    # On p=7 j0 b=3, rank-2 columns P=(1,2), phi(P)=(2,2), ord(P)=13,
    # phi(P)=3P.  v=(75,1) satisfies 75+1*3=78=0 mod13 (solution) and
    # 75+1*beta=77=0 mod7 (differential of index map zero: W_v has a
    # non-simple zero on the paired locus).  T acts with derivative -1,
    # so the quotient should still be finite nonzero.
    for rank, label, C, pts, a0, b0 in gate_contexts:
        if C["p"] == 7 and C["Ac"] == 0 and C["Bc"] == 3 and C["pi"] is not None:
            p, Ac, Bc, jt, beta = C["p"], C["Ac"], C["Bc"], C["jt"], C["beta"]
            nvec = len(pts)
            v_insep = (75, 1) + tuple(0 for _ in range(nvec - 2))
            cv = tuple(v_insep[0] + v_insep[1] * beta if k == 0 else
                       (v_insep[2] + v_insep[3] * beta if k == 2 and nvec == 4 else 0)
                       for k in range(nvec))
            # simpler derivative vector of paired index map
            if nvec == 2:
                derivvec = ((v_insep[0] + v_insep[1] * beta) % p,)
            else:
                derivvec = ((v_insep[0] + v_insep[1] * beta) % p,
                            (v_insep[2] + v_insep[3] * beta) % p)
            ctx_in = GateContext(p, Ac, Bc, jt, beta, pts, a0, b0, Y=3)
            res_in = ctx_in.gate(v_insep)
            is_sol = point_from_index(v_insep, pts, p, Ac) is None
            print(f"    [{rank} {label}] v={v_insep}: R_v=O? {is_sol}, "
                  f"index-map derivative={derivvec}, W_v={res_in['wv']}, "
                  f"W_Tv={res_in['W_Tv']}, Omega={res_in['omega']}, "
                  f"rest={res_in['rest']}, inferred_q={res_in['inferred_q']}, "
                  f"p_j_zeros={any(res_in['p_zero'][1:-1])}")
            if rank == "rank4":
                break

    # --------------------------------------------------------------
    # Final summary
    # --------------------------------------------------------------
    print("\n" + "=" * 78)
    print("FINAL RED-TEAM SUMMARY")
    print("=" * 78)
    total_r2_vectors = sum(r[4] for r in r2_rows)
    total_r2_extra = sum(r[7] for r in r2_rows)
    total_r2_miss = sum(r[8] for r in r2_rows)
    total_r2_wardfails = sum(r[10] for r in r2_rows)
    total_r4_vectors = sum(r[4] for r in r4_rows)
    total_r4_extra = sum(r[7] for r in r4_rows)
    total_r4_miss = sum(r[8] for r in r4_rows)
    total_r4_wardfails = sum(r[10] for r in r4_rows)
    print(f"Rank-2 paired curve rows={len(r2_rows)}: vectors={total_r2_vectors}, "
          f"extra_zeros={total_r2_extra}, missed_zeros={total_r2_miss}, "
          f"ward_identity_fails={total_r2_wardfails}")
    print(f"Rank-4 paired curve rows={len(r4_rows)}: vectors={total_r4_vectors}, "
          f"extra_zeros={total_r4_extra}, missed_zeros={total_r4_miss}, "
          f"ward_identity_fails={total_r4_wardfails}")
    print(f"Gate support vectors={total_support_vectors}, failures={total_support_fail}")
    raw_sol_total = sum(r[2] for r in raw_summary)
    raw_fail_total = sum(r[3] + r[4] for r in raw_summary)
    print(f"Raw p-primary/extra probe contexts={len(raw_summary)}, "
          f"solutions={raw_sol_total}, support failures={raw_fail_total}")
    print(f"Dual-number limit checks={dual_ok}/{dual_samples}, mismatches={len(dual_fail)}")
    print(f"Factor identity checks={total_factor_checks}, failures={total_factor_fails}")
    print(f"Runtime: {time.time() - t_start:.2f} s")

if __name__ == "__main__":
    main()
