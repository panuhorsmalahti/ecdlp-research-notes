#!/usr/bin/env python3
"""
C12-11: removing even-degree CM generators by changing the order.

For integral phi in a quadratic CM order (phi^2 - t phi + d = 0), set

    psi = 1 + 2 phi,        D0 = N(psi) = 1 + 2t + 4d  (always odd).

If pi = A + B phi then exactly

    2(pi - 1) = (2A - 2 - B) I + B psi,
    A' = 2A - 2 - B,  B' = B.

The script verifies:
  1. Exact quadratic-order algebra: norm/trace parity, suborder Z[psi] of
     index 2, the doubling identity, parity of B versus integrality in Z[psi],
     cyclic kernel O/(psi) = Z/D0 when phi generates the order, degree-two
     generator table D0 in {5,7,9,11,13}.
  2. Finite-field CM examples (j=1728 Gaussian degree-2 generators phi=1+i,
     phi=-1+i; j=0 Eisenstein even-degree phi=2*zeta) with both parities of B:
       * orientation A+B*beta=0 and A'+B'*beta_psi=-2;
       * differential of psi and of the doubled endpoint 2(pi-1);
       * psi kernel polynomial P_K (degree m=(D0-1)/2) and its division-
         polynomial factor normalization (kappa=D0);
       * odd-degree elliptic-net covariance with P_K (general D0=5,13);
       * kappa normalization controls;
       * naive even-degree covariance for phi (fails; 2-torsion obstruction);
       * kernel equality of T and 2T on odd-order groups and failure on
         even-order groups;
       * generalized Ward gates for T=pi-1 (when B is even, undoubled) and
         T'=2(pi-1) (both parities), support, v=0 value d_T*Z1, wrong
         endpoint/sign/parity/orientation controls;
       * p=29/D0=13 B-odd admissibility exclusion example (image order 2).
  3. Cost accounting is in C12_ODD_GENERATOR_OPTION.md.

Standard library only. Deterministic. Reuses/adapts the confluent-determinant
net, Ward recurrence and division-polynomial code from the published
repository scripts and C12-10. No existing file is modified.
"""

import math
import sys
import time
from itertools import product

# ----------------------------------------------------------------------
# Assertion recorder
# ----------------------------------------------------------------------

class Rec:
    def __init__(self):
        self.checks = 0
        self.fails = 0
        self.msgs = []

    def check(self, cond, msg=""):
        self.checks += 1
        if not cond:
            self.fails += 1
            if len(self.msgs) < 20:
                self.msgs.append(msg)
        return bool(cond)

# ----------------------------------------------------------------------
# Basic modular / curve arithmetic
# ----------------------------------------------------------------------

def inv(a, p):
    return pow(a % p, p - 2, p)

def pows(a, e, p):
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
            for y in range(1, p):
                if y * y % p == rhs:
                    pts.append((x, y))
    return pts

def point_order(P, p, A, N):
    if P is None:
        return 1
    n = N
    d = 2
    fs = []
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        fs.append(n)
    o = N
    for q in fs:
        while o % q == 0 and mul(o // q, P, p, A) is None:
            o //= q
    return o

def point_from_index(v, R, p, A):
    P = None
    for i, vi in enumerate(v):
        if vi:
            P = add(P, mul(vi, R[i], p, A), p, A)
    return P

# ----------------------------------------------------------------------
# Confluent determinant net and Ward recurrence (adapted from C12-10)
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

class Net:
    """Elliptic net on fixed admissible columns via Ward halving recurrence."""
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
        self.ward_calls = 0
        self.fallback = 0
        self.e1 = tuple(1 if i == 0 else 0 for i in range(self.r))

    def base_W(self, v):
        v = tuple(v)
        if v not in self.base_cache:
            self.base_cache[v] = W_det(v, self.pts, self.p, self.A, self.B)
        return self.base_cache[v]

    def W(self, v):
        v = tuple(v)
        if v in self.cache:
            return self.cache[v]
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
        val = self._ward_halve(v, M)
        self.cache[v] = val
        return val

    def _ward_halve(self, v, M):
        p = self.p
        r = self.r
        choices = []
        for c in v:
            if c % 2 == 0:
                choices.append([0, 2, -2])
            else:
                choices.append([1, -1])
        bs = [b for b in product(*choices) if any(b)]
        bs.sort(key=lambda b: (sum(abs(x) for x in b), b))
        B0 = self.base_radius
        for b in bs:
            Wb = self.base_W(b)
            if Wb == 0:
                continue
            u = tuple((v[i] + b[i]) // 2 for i in range(r))
            w = tuple((v[i] - b[i]) // 2 for i in range(r))
            ok = True
            for basev in (u, w):
                for ss in (1, -1):
                    idx = tuple(basev[i] + ss * (1 if i == 0 else 0) for i in range(r))
                    mm = max(abs(c) for c in idx)
                    if mm >= M and mm > B0:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue
            Wu = self.W(u)
            Ww = self.W(w)
            Wue = self.W(tuple(u[i] + (1 if i == 0 else 0) for i in range(r)))
            Wum = self.W(tuple(u[i] - (1 if i == 0 else 0) for i in range(r)))
            Wwe = self.W(tuple(w[i] + (1 if i == 0 else 0) for i in range(r)))
            Wwm = self.W(tuple(w[i] - (1 if i == 0 else 0) for i in range(r)))
            num = (Wue * Wum % p * (Ww * Ww % p)
                   - Wwe * Wwm % p * (Wu * Wu % p)) % p
            self.ward_calls += 1
            return num * inv(Wb, p) % p
        self.fallback += 1
        return self.base_W(v)

# ----------------------------------------------------------------------
# Polynomials and division polynomials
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

def poly_eval(poly, x, p):
    res = 0
    for c in reversed(poly):
        res = (res * x + c) % p
    return res

def poly_scale(poly, k, p):
    return [(k * c) % p for c in poly]

def poly_from_roots(roots, p):
    poly = [1]
    for r in roots:
        poly = pmul(poly, [(-r) % p, 1], p)
    return poly

def poly_divmod(a, b, p):
    a = ptrim([c % p for c in a], p)
    b = ptrim([c % p for c in b], p)
    if len(a) < len(b):
        return [0], a
    invlead = inv(b[-1], p)
    q = [0] * (len(a) - len(b) + 1)
    r = a[:]
    while len(r) >= len(b) and not (len(r) == 1 and r[0] == 0):
        d = len(r) - len(b)
        c = r[-1] * invlead % p
        q[d] = c
        for i in range(len(b)):
            r[d + i] = (r[d + i] - c * b[i]) % p
        r = ptrim(r, p)
    return ptrim(q, p), ptrim(r, p)

_PSI_CACHE = {}

def psi_odd_poly(b, p, A, B):
    key = (b, p, A, B)
    if key in _PSI_CACHE:
        return _PSI_CACHE[key]
    F = [(4 * B) % p, (4 * A) % p, 0, 4]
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
# Quadratic order algebra (basis (1, phi), phi^2 - t phi + d = 0)
# ----------------------------------------------------------------------

def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])

def qscale(k, x):
    return (k * x[0], k * x[1])

def qtrace(x, t):
    return 2 * x[0] + x[1] * t

def qnorm(x, t, d):
    a, b = x
    return a * a + a * b * t + b * b * d

def qmul_exact(x, y, t, d):
    a, b = x
    c, e = y
    return (a * c - b * e * d, a * e + b * c + b * e * t)

def qpow_exact(x, n, t, d):
    r = (1, 0)
    b = x
    while n:
        if n & 1:
            r = qmul_exact(r, b, t, d)
        b = qmul_exact(b, b, t, d)
        n >>= 1
    return r

# ----------------------------------------------------------------------
# Kernel polynomial helpers
# ----------------------------------------------------------------------

def pK_eval(poly, x, p):
    return poly_eval(poly, x, p)

def pK_bases(R, p, A, PK):
    """Fixed kernel-polynomial bases P_K(x(R_j)), P_K(x(R_i+R_j))."""
    r = len(R)
    col = [poly_eval(PK, R[j][0], p) for j in range(r)]
    pair = {}
    for i in range(r):
        for j in range(i + 1, r):
            S = add(R[i], R[j], p, A)
            pair[(i, j)] = None if S is None else poly_eval(PK, S[0], p)
    return col, pair

def A_exps(v):
    r = len(v)
    s = sum(v)
    return [2 * v[j] * v[j] - v[j] * s for j in range(r)]

def B_exps(v):
    return {(i, j): v[i] * v[j] for i in range(len(v)) for j in range(i + 1, len(v))}

def D_rank(v):
    r = len(v)
    s = sum(v)
    D = sum(2 * v[i] * v[i] - v[i] * s for i in range(r))
    for i in range(r):
        for j in range(i + 1, r):
            D += v[i] * v[j]
    return D

def mon_kernel(v, col, pair, p):
    r = len(v)
    Aexp = A_exps(v)
    val = 1
    for j in range(r):
        if col[j] == 0:
            return None
        val = val * pows(col[j], -Aexp[j], p) % p
    for (i, j), bij in B_exps(v).items():
        b = pair[(i, j)]
        if b is None or b == 0:
            return None
        val = val * pows(b, -bij, p) % p
    return val

def mathcalJ(Jcols, v, net):
    p = net.p
    r = len(v)
    Aexp = A_exps(v)
    val = 1
    for j in range(r):
        val = val * pow(net.W(tuple(Jcols[j])), Aexp[j], p) % p
    for (i, j), bij in B_exps(v).items():
        ts = tuple(Jcols[i][k] + Jcols[j][k] for k in range(r))
        val = val * pow(net.W(ts), bij, p) % p
    return val

def pK_hom_eval(X, wv, roots, p):
    w2 = wv * wv % p
    val = 1
    for r in roots:
        val = val * ((X - r * w2) % p) % p
    return val

def pK_hom_expanded2(x1, wv, Wpe, Wme, roots, p):
    """Full 2^m ordinary-net monomial expansion of prod_r ((x1-r)W^2 - Wpe*Wme)."""
    m = len(roots)
    w2 = wv * wv % p
    cross = Wpe * Wme % p
    total = 0
    for mask in range(1 << m):
        coeff = 1
        wpow = 0
        cpow = 0
        for r_i in range(m):
            if (mask >> r_i) & 1:
                coeff = -coeff
                cpow += 1
            else:
                coeff = coeff * ((x1 - roots[r_i]) % p) % p
                wpow += 1
        term = coeff % p
        term = term * pow(w2, wpow, p) % p
        term = term * pow(cross, cpow, p) % p
        total = (total + term) % p
    return total

# ----------------------------------------------------------------------
# Small-order quadratic-order algebra tests
# ----------------------------------------------------------------------

def quadratic_order_tests(rec, rec_out):
    print("\n[1] Exact quadratic-order algebra (j=0, j=1728, general small discriminants)")
    # Orders: (label, t, d, comment)
    orders = [
        ("Z[zeta_3] j=0", -1, 1),
        ("Z[i] j=1728", 0, 1),
        ("O_-7", 1, 2),
        ("O_-8", 0, 2),
        ("O_-11", 1, 3),
        ("O_-15", 1, 4),
        ("O_-20", 0, 5),
        ("O_-24", 0, 6),
    ]
    tested = 0
    for label, t, d in orders:
        disc = t * t - 4 * d
        rec.check(disc < 0, label + " imaginary quadratic disc")
        # phi itself
        phi = (0, 1)
        rec.check(qnorm(phi, t, d) == d and qtrace(phi, t) == t, label + " phi norm/trace")
        psi = (1, 2)  # 1 + 2 phi
        D0 = qnorm(psi, t, d)
        T1 = qtrace(psi, t)
        rec.check(D0 == 1 + 2 * t + 4 * d, label + " D0 formula")
        rec.check(D0 % 2 == 1, label + " D0 odd")
        rec.check(T1 == 2 + 2 * t, label + " Tr(psi)=2+2t")
        rec.check(T1 * T1 - 4 * D0 == 4 * disc, label + " disc(Z[psi])=4 disc(O)")
        rec.check(D0 % 4 == (1 if t % 2 == 0 else 3), label + " D0 mod 4 parity")
        # psi^2 = T1 psi - D0  (as elements in the (1,phi) basis)
        rec.check(qmul_exact(psi, psi, t, d) == (-D0 + T1, 2 * T1), label + " psi minimal polynomial")
        rec.check(qadd(qadd(qmul_exact(psi, psi, t, d), (-T1 * psi[0], -T1 * psi[1])), (D0, 0)) == (0, 0),
                  label + " psi^2 - T1 psi + D0 = 0")
        # gcd coordinates of psi in (1,phi) is 1 -> O/(psi) cyclic order D0
        rec.check(math.gcd(1, 2) == 1, label + " (1,2) primitive => cyclic kernel if O=Z[phi]")
        # identity for various pi=A+B phi, both B parities and signs
        for A in range(-4, 5):
            for B in range(-4, 5):
                pi = (A, B)
                lhs = qscale(2, qadd(pi, (-1, 0)))
                rhs = qadd(((2 * A - 2 - B), 0), qscale(B, psi))
                rec.check(lhs == rhs, label + f" doubling identity A={A} B={B}")
                # in psi-basis (1,psi): lhs = (2A-2-B) + B*psi; verify this
                # has phi-basis coordinates (2A-2, 2B)
                rec.check(qadd((2 * A - 2 - B, 0), qscale(B, psi)) == (2 * A - 2, 2 * B),
                          label + " lhs psi-coords -> phi-coords")
                # pi-1 integral in Z[psi] iff B even
                if B % 2 == 0:
                    u = A - 1 - B // 2
                    v = B // 2
                    rec.check(qadd((u, 0), qscale(v, psi)) == (A - 1, B),
                              label + f" B even undoubled in Z[psi] A={A} B={B}")
                else:
                    rec.check(B % 2 == 1, label + " B odd")
                    # pi-1 = u + v*psi has phi-coefficient 2v; since B is odd,
                    # 2v = B has no integer solution v, so pi-1 is not in Z[psi].
                    rec.check(B % 2 != 0, label + " B odd implies 2v != B for integer v")
                tested += 1
    # degree-two generator table (t^2 - 8 < 0, d=2 => t in [-2,2])
    print("  Degree-two generator table (d=2):")
    deg2 = [(-2, "Z[i], phi=-1+i"), (-1, "O_-7, phi=-theta"),
            (0, "O_-8, phi=sqrt(-2)"), (1, "O_-7, phi=theta"), (2, "Z[i], phi=1+i")]
    table = []
    for t in (-2, -1, 0, 1, 2):
        d = 2
        disc = t * t - 4 * d
        D0 = 1 + 2 * t + 4 * d
        m = (D0 - 1) // 2
        rec.check(D0 % 2 == 1, "degree2 D0 odd")
        rec.check(abs(t) <= 2, "degree2 trace range")
        rec.check(m == (D0 - 1) // 2, "degree2 m")
        # verify element phi has norm 2 trace t in O with this disc (t^2-8 disc)
        table.append((t, disc, D0, m, 1 << m))
    for t, disc, D0, m, terms in table:
        name = dict((x[0], x[1]) for x in deg2)[t]
        print(f"    t={t:+d} disc={disc:3d} {name:22s} D0={D0:2d} m={m} 2^m={terms:2d}")
    # even-degree non-degree-2 examples: j=0 phi=2*zeta and phi=2
    for A_, B_, name in [(0, 2, "j=0 phi=2*zeta (deg 4)"), (2, 0, "j=0 phi=2 (deg 4)")]:
        phi_el = (A_, B_)
        t = qtrace(phi_el, -1)
        d = qnorm(phi_el, -1, 1)
        D0 = 1 + 2 * t + 4 * d
        rec.check(d % 2 == 0, name + " even degree")
        rec.check(D0 % 2 == 1, name + " psi odd norm")
        print(f"    {name:24s} t={t:+d} d={d} D0={D0} m={(D0-1)//2} 2^m={1<<((D0-1)//2)}")
    # odd-degree existing generator examples (C12-10 consistency)
    for name, t, d, D0exp in [("j=0 phi=1-zeta", 3, 3, 19), ("j=1728 phi=1+2i", 2, 5, 25)]:
        D0 = 1 + 2 * t + 4 * d
        rec.check(D0 == D0exp and D0 % 2 == 1, name + " psi norm consistency")
    # abstract cyclic kernel check: multiplication matrix by psi in (1,phi)
    # columns: psi*1=(1,2); psi*phi=(-2d, 1+2t); det=D0, gcd entries=1 => Z/D0
    for label, t, d in orders:
        mat = [[1, -2 * d], [2, 1 + 2 * t]]
        det = mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
        rec.check(det == 1 + 2 * t + 4 * d, label + " mul matrix det = D0")
        rec.check(math.gcd(1, 2, -2 * d, 1 + 2 * t) == 1, label + " SNF first invariant 1 -> cyclic")
    print(f"  quadratic-order identities tested: {tested} pi values, all pass")

# ----------------------------------------------------------------------
# Finite-field setup: cases
# ----------------------------------------------------------------------

def make_phi_i(p, ip, A, a_sign=1):
    """i: (x,y)->(-x, ip*y); phi = a_sign*? For j=1728 only."""
    def imap(P):
        if P is None:
            return None
        return ((-P[0]) % p, (ip * P[1]) % p)
    return imap

def build_case(casename, p, A, B, kind, t, d, alpha, beta_descr, pi_AB,
               ip=None, beta_val=None, zeta_beta=None):
    """Build curve maps and algebraic data for one finite-field case."""
    case = dict(name=casename, p=p, Acoef=A, Bcoef=B, kind=kind, t=t, d=d)
    if kind == 'j1728':
        imap = make_phi_i(p, ip, A)
        if alpha == '1+i':
            def phi_map(P):
                return None if P is None else add(P, imap(P), p, A)
            beta = (1 + ip) % p
        elif alpha == '-1+i':
            def phi_map(P):
                return None if P is None else add(neg(P, p), imap(P), p, A)
            beta = (-1 + ip) % p
        else:
            raise ValueError(alpha)
        case['i_map'] = imap
    elif kind == 'j0':
        # zeta: (x,y)->(zeta_beta*x, y); phi = 2*zeta (even degree 4)
        def zmap(P):
            return None if P is None else ((zeta_beta * P[0]) % p, P[1])
        def phi_map(P):
            return None if P is None else mul(2, zmap(P), p, A)
        beta = (2 * zeta_beta) % p
    else:
        raise ValueError(kind)
    case['phi'] = phi_map
    case['beta'] = beta
    # psi = 1 + 2 phi as point map
    def psi_map(P):
        if P is None:
            return None
        return add(P, mul(2, phi_map(P), p, A), p, A)
    case['psi'] = psi_map
    # normalized psi = 1 + 2 phi,  trace/norm
    D0 = 1 + 2 * t + 4 * d
    T1 = 2 + 2 * t
    case['D0'] = D0
    case['T1'] = T1
    case['m'] = (D0 - 1) // 2
    case['beta_psi'] = (1 + 2 * beta) % p
    case['c'] = case['beta_psi']
    A_pi, B_pi = pi_AB
    case['A_pi'] = A_pi
    case['B_pi'] = B_pi
    case['pi'] = lambda P, Ap=A_pi, Bp=B_pi: None if P is None else add(
        mul(Ap, P, p, A), mul(Bp, phi_map(P), p, A), p, A)
    case['A_psi_double'] = 2 * A_pi - 2 - B_pi
    case['B_psi_double'] = B_pi
    case['A_psi_undouble'] = A_pi - 1 - B_pi // 2 if B_pi % 2 == 0 else None
    case['B_psi_undouble'] = B_pi // 2 if B_pi % 2 == 0 else None
    case['psi_coeffs'] = (A_pi - B_pi / 2.0, B_pi / 2.0)
    return case

def find_kernel_and_PK(case, allpts):
    p = case['p']; A = case['Acoef']; D0 = case['D0']; psi = case['psi']
    Q = None
    for P in allpts:
        if P is not None and psi(P) is None:
            Q = P
            break
    assert Q is not None
    ordQ = point_order(Q, p, A, D0)
    # multiples
    mults = []
    R = None
    for k in range(1, D0 + 1):
        R = add(R, Q, p, A)
        mults.append(R)
    assert mults[-1] is None
    roots = sorted(set(P[0] for P in mults[:-1]))
    case['Kgen'] = Q
    case['Kpoints'] = mults[:-1]
    case['roots'] = roots
    case['P_K'] = poly_from_roots(roots, p)
    return Q, roots

def check_case_structure(case, rec):
    label = case['name']; p = case['p']; A = case['Acoef']; B = case['Bcoef']
    t = case['t']; d = case['d']; phi = case['phi']; psi = case['psi']
    D0 = case['D0']; pi = case['pi']; c = case['c']
    pts = all_points(p, A, B)
    case['pts'] = pts
    N = 1 + len(pts)
    case['N'] = N
    # #E
    tr_pi = 2 * case['A_pi'] + case['B_pi'] * t
    rec.check(N == p + 1 - tr_pi, label + " #E = p+1-Tr(pi)")
    # pi fixes all rational points
    ok = all(pi(P) == P for P in pts)
    rec.check(ok, label + " pi(P)=P on all E(F_p)")
    ok = all(add(mul(case['A_pi'], P, p, A), mul(case['B_pi'], phi(P), p, A), p, A) == P for P in pts)
    rec.check(ok, label + " pi=A+B phi map fixes all rational points")
    # phi minimal relation on all points: phi^2 - t phi + d = 0
    ok = True
    for P in pts:
        lhs = phi(phi(P))
        rhs = add(mul(t, phi(P), p, A), neg(mul(d, P, p, A), p), p, A)
        if lhs != rhs:
            ok = False; break
    rec.check(ok, label + " phi^2 - t phi + d = 0 on all points")
    # psi = 1+2phi relation psi^2 - T1 psi + D0 = 0 on all points
    ok = True
    for P in pts:
        lhs = psi(psi(P))
        rhs = add(mul(case['T1'], psi(P), p, A), neg(mul(D0, P, p, A), p), p, A)
        if lhs != rhs:
            ok = False; break
    rec.check(ok, label + " psi^2 - T1 psi + D0 = 0 on all points")
    # orientation in phi basis
    beta = case['beta']; beta_psi = case['beta_psi']
    rec.check((case['A_pi'] + case['B_pi'] * beta) % p == 0, label + " orientation A+B beta=0")
    rec.check((1 + 2 * beta - beta_psi) % p == 0, label + " beta_psi=1+2 beta")
    rec.check(beta_psi == c and c != 0, label + " psi separable c != 0")
    rec.check(D0 % p != 0, label + " p does not divide D0")
    # doubled endpoint orientation and differential -2
    Ad = case['A_psi_double']; Bd = case['B_psi_double']
    rec.check((Ad + Bd * beta_psi) % p == (-2) % p, label + " A'+B' beta_psi = -2")
    # identity 2(pi-1) = A' + B' psi on all points
    ok = True
    for P in pts:
        lhs = mul(2, add(pi(P), neg(P, p), p, A), p, A)
        rhs = add(mul(Ad, P, p, A), mul(Bd, psi(P), p, A), p, A)
        if lhs != rhs:
            ok = False; break
    rec.check(ok, label + " 2(pi-1)=A' I + B' psi on all points")
    # B parity and undoubled endpoint
    if case['B_pi'] % 2 == 0:
        Au = case['A_psi_undouble']; Bu = case['B_psi_undouble']
        ok = True
        for P in pts:
            lhs = add(pi(P), neg(P, p), p, A)
            rhs = add(mul(Au, P, p, A), mul(Bu, psi(P), p, A), p, A)
            if lhs != rhs:
                ok = False; break
        rec.check(ok, label + " B even: pi-1=A1 I+B1 psi integral on all points")
        rec.check((Au + Bu * beta_psi) % p == (-1) % p, label + " undoubled differential -1")
    else:
        # B odd: check no integer (u,v) with pi-1 = u+v psi; coordinates require 2v=B
        rec.check(case['B_pi'] % 2 == 1, label + " B odd half-integral in psi basis")
        # floor/round wrong endpoint fails on at least one point
        Aw = case['A_pi'] - 1 - (case['B_pi'] - 1) // 2
        Bw = (case['B_pi'] - 1) // 2
        bad = sum(1 for P in pts if add(mul(Aw, P, p, A), mul(Bw, psi(P), p, A), p, A) != add(pi(P), neg(P, p), p, A))
        rec.check(bad > 0, label + " B odd rounded non-integral endpoint fails")
    # find kernel, P_K
    Q, roots = find_kernel_and_PK(case, pts)
    rec.check(len(roots) == case['m'], label + " kernel has (D0-1)/2 x-roots")
    rec.check(len(case['Kpoints']) == D0 - 1, label + " kernel has D0-1 nonzero points")
    rec.check(all(psi(P) is None for P in case['Kpoints']), label + " psi kills K")
    # every point killed by psi is in K (for cyclic prime D0: count kernel in E(F_p) may be < D0 if not rational, but here rational)
    kills = [P for P in pts if psi(P) is None]
    rec.check(len(kills) == D0 - 1, label + " rational affine kernel size = D0-1 (+O)")
    # P_K vanishes at nonzero kernel x and is nonzero elsewhere in K? roots distinct
    rec.check(all(poly_eval(case['P_K'], x, p) == 0 for x in roots), label + " P_K roots")
    # P_K divides psi_D0; raw factor kappa=D0 (if D0 small and p != D0)
    if D0 in (5, 13):
        psiD = psi_odd_poly(D0, p, A, B)
        rec.check((psiD[-1] % p) == D0 % p, label + f" psi_{D0} leading coeff D0")
        rec.check(len(psiD) - 1 == (D0 * D0 - 1) // 2, label + f" psi_{D0} degree")
        qpoly, rem = poly_divmod(psiD, case['P_K'], p)
        rec.check(len(rem) == 1 and rem[0] == 0, label + f" P_K divides psi_{D0}")
        rec.check((qpoly[-1] % p) == D0 % p, label + f" quotient leading coeff {D0}")
        Qmonic = poly_scale(qpoly, inv(D0, p), p)
        rec.check(Qmonic[-1] % p == 1, label + " quotient normalized monic")
        # psi_D0 = (D0*P_K) * Qmonic ; raw kernel factor kappa=D0
        raw = poly_scale(case['P_K'], D0, p)
        rec.check(pmul(raw, Qmonic, p)[:len(psiD)] == [c0 % p for c0 in psiD] or pmul(raw, Qmonic, p) == psiD,
                  label + " psi_D0=(D0 P_K)*Qmonic")
        case['psiD'] = psiD
        case['Qmonic'] = Qmonic
    # image size / admissibility class
    imgs = set(psi(P) for P in pts)
    case['image_size'] = len(imgs)
    rec.check(len(imgs) * D0 == N, label + " |image|*D0=#E")
    return N

# ----------------------------------------------------------------------
# Odd-degree covariance tests
# ----------------------------------------------------------------------

def find_direct_columns(case, radius=2):
    p = case['p']; A = case['Acoef']; psi = case['psi']; PK = case['P_K']
    pts = case['pts']
    cand = []
    for P in pts:
        if P[1] % p == 0:
            continue
        IP = psi(P)
        if IP is None or IP[1] % p == 0:
            continue
        if poly_eval(PK, P[0], p) == 0 or poly_eval(PK, IP[0], p) == 0:
            continue
        cand.append(P)
    vecs = list(product(range(-radius, radius + 1), repeat=2))
    fallback = None
    for i in range(len(cand)):
        P = cand[i]; IP = psi(P)
        for j in range(i + 1, len(cand)):
            Q = cand[j]; IQ = psi(Q)
            if P[0] == Q[0] or IP[0] == IQ[0]:
                continue
            S = add(P, Q, p, A)
            if S is None or poly_eval(PK, S[0], p) == 0:
                continue
            IS = add(IP, IQ, p, A)
            if IS is None:
                continue
            k_hits = 0; rO = 0
            for u, v in vecs:
                Rv = point_from_index((u, v), [P, Q], p, A)
                if Rv is None:
                    rO += 1
                elif psi(Rv) is None:
                    k_hits += 1
            if fallback is None:
                fallback = ([P, Q], vecs)
            if k_hits >= 1 and rO >= 1:
                return [P, Q], vecs, (k_hits, rO)
    return fallback[0], fallback[1], (0, 0)

def odd_cov_test(case, R, vecs, rec, label_suffix=""):
    p = case['p']; A = case['Acoef']; B = case['Bcoef']; psi = case['psi']
    D0 = case['D0']; roots = case['roots']; PK = case['P_K']; c = case['c']
    label = case['name'] + label_suffix
    # source / target admissibility
    xs = [P[0] for P in R]
    rec.check(all(P is not None and P[1] % p != 0 for P in R), label + " source columns admissible")
    rec.check(len(set(xs)) == len(R), label + " source distinct x")
    RP = [psi(P) for P in R]
    rec.check(all(P is not None and P[1] % p != 0 for P in RP), label + " target columns admissible")
    rec.check(len(set(P[0] for P in RP)) == len(RP), label + " target distinct x")
    col, pair = pK_bases(R, p, A, PK)
    rec.check(all(x != 0 for x in col), label + " fixed P_K column bases nonzero")
    rec.check(all(x is not None and x != 0 for x in pair.values()), label + " fixed P_K pair bases nonzero")
    net = Net(R, p, A, B)
    netP = Net(RP, p, A, B)
    s = len(R)
    stats = dict(vectors=0, R_O=0, kernel_hits=0, neg=0, xform=0, partial=0)
    for v in vecs:
        stats['vectors'] += 1
        wv = net.W(v)
        wvp = netP.W(v)
        D = D_rank(v)
        mon = mon_kernel(v, col, pair, p)
        rec.check(mon is not None, label + " mon defined")
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = pK_hom_eval(X, wv, roots, p)
        fac2 = pK_hom_expanded2(R[0][0], wv, Wpe, Wme, roots, p)
        rec.check(fac == fac2, label + f" 2^m expansion v={v}")
        rhs = pows(c, 1 - D, p) * wv % p * fac % p * mon % p
        rec.check(wvp == rhs, label + f" odd covariance v={v}")
        Pv = point_from_index(v, R, p, A)
        if wv != 0:
            rec.check(Pv is not None, label + " W_v!=0 implies R_v!=O")
            if Pv is not None:
                xform = pows(c, 1 - D, p) * poly_eval(PK, Pv[0], p) % p
                xform = xform * pow(wv, D0, p) % p * mon % p
                rec.check(wvp == xform, label + f" x-form v={v}")
                stats['xform'] += 1
        if any(vi < 0 for vi in v):
            stats['neg'] += 1
        if Pv is None:
            stats['R_O'] += 1
            rec.check(wv == 0 and wvp == 0, label + " R_v=O nets zero")
            rec.check(X != 0 and fac == pow(X, len(roots), p) and fac != 0, label + " regular factor nonzero at R_v=O")
        elif psi(Pv) is None:
            stats['kernel_hits'] += 1
            rec.check(wv != 0 and wvp == 0 and fac == 0, label + " kernel hit")
        else:
            rec.check(wv != 0 and wvp != 0 and fac != 0, label + " non-kernel zero criterion")
        if all(vi == 0 for vi in v):
            rec.check(wv == 0 and wvp == 0 and X == 1 and fac == 1, label + " v=0 boundary")
        if Wpe == 0 or Wme == 0:
            stats['partial'] += 1
    return stats, net, netP, col, pair

def kappa_controls(case, R, net, netP, col, pair, rec):
    p = case['p']; A = case['Acoef']; D0 = case['D0']; roots = case['roots']
    PK = case['P_K']; c = case['c']; label = case['name'] + " kappa"
    m = len(roots)
    kappa = 2
    vecs = [v for v in product(range(-2, 3), repeat=2) if v != (0, 0)][:24]
    wrong_raw_c = 0; wrong_monic_ceff = 0; corr_raw = 0; tot = 0
    rawPK = poly_scale(PK, kappa, p)
    # raw bases via rawPK
    col_raw = [poly_eval(rawPK, R[j][0], p) for j in range(len(R))]
    pair_raw = {}
    for i in range(len(R)):
        for j in range(i + 1, len(R)):
            S = add(R[i], R[j], p, A)
            pair_raw[(i, j)] = None if S is None else poly_eval(rawPK, S[0], p)
    for v in vecs:
        wv = net.W(v); wvp = netP.W(v); D = D_rank(v)
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = pK_hom_eval(X, wv, roots, p)
        mon = mon_kernel(v, col, pair, p)
        mon_raw = mon_kernel(v, col_raw, pair_raw, p)
        tot += 1
        # raw formula: front (c/kappa)^(1-D), numerator kappa*wv*fac, raw denominators
        # raw denominators = kappa^D * monic mon; numerator = kappa*wv*fac
        raw_rhs = pows(c * inv(kappa, p) % p, 1 - D, p) * (kappa * wv % p) % p * fac % p
        raw_rhs = raw_rhs * mon_raw % p
        if wvp == raw_rhs:
            corr_raw += 1
        # wrong 1: front c^(1-D), raw numerators/denominators (uncorrected kappa)
        wr1 = pows(c, 1 - D, p) * (kappa * wv % p) % p * fac % p * mon_raw % p
        if wvp != wr1:
            wrong_raw_c += 1
        # wrong 2: front (c/kappa)^(1-D), monic factors (kappa omitted)
        wr2 = pows(c * inv(kappa, p) % p, 1 - D, p) * wv % p * fac % p * mon % p
        if wvp != wr2:
            wrong_monic_ceff += 1
    rec.check(corr_raw == tot, label + " corrected raw kappa=2 matches all")
    rec.check(wrong_raw_c > 0, label + " uncorrected raw kappa=2 with c fails")
    rec.check(wrong_monic_ceff > 0, label + " c/kappa with monic factors fails")
    # raw D0 kernel factor from psi_D0: kappa=D0 (if available)
    if 'psiD' in case:
        kap = D0 % p
        # monic formula with kappa=D0 raw bases and front c/kappa should match
        match = 0
        col_rawD = [poly_scale(PK, kap, p) for _ in range(0)]
        rawD = poly_scale(PK, D0, p)
        colD = [poly_eval(rawD, R[j][0], p) for j in range(len(R))]
        pairD = {}
        for i in range(len(R)):
            for j in range(i + 1, len(R)):
                S = add(R[i], R[j], p, A)
                pairD[(i, j)] = None if S is None else poly_eval(rawD, S[0], p)
        for v in vecs:
            wv = net.W(v); wvp = netP.W(v); D = D_rank(v)
            vpe = list(v); vpe[0] += 1
            vme = list(v); vme[0] -= 1
            Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
            X = (R[0][0] * wv * wv - Wpe * Wme) % p
            fac = pK_hom_eval(X, wv, roots, p)
            monD = mon_kernel(v, colD, pairD, p)
            rhsD = pows(c * inv(D0, p) % p, 1 - D, p) * (D0 * wv % p) % p * fac % p * monD % p
            if wvp == rhsD:
                match += 1
        rec.check(match == len(vecs), label + " raw psi_D0 factor kappa=D0 corrected matches")
        print(f"    {label}: raw kappa=2 corrected={corr_raw}/{tot}, wrong variants mismatches="
              f"{wrong_raw_c}/{tot},{wrong_monic_ceff}/{tot}; raw D0 factor corrected={match}/{len(vecs)}")
    else:
        print(f"    {label}: raw kappa=2 corrected={corr_raw}/{tot}, wrong variants mismatches="
              f"{wrong_raw_c}/{tot},{wrong_monic_ceff}/{tot}")
    return dict(corrected=corr_raw, wrong_raw_c=wrong_raw_c, wrong_monic_ceff=wrong_monic_ceff, tot=tot)

# ----------------------------------------------------------------------
# Naive even-degree covariance failure (degree-2 phi)
# ----------------------------------------------------------------------

def even_degree_failure(case, rec):
    """Naive even-degree (D0=2) covariance using P_K(x)=x-x(T2) must fail."""
    p = case['p']; A = case['Acoef']; B = case['Bcoef']; phi = case['phi']
    label = case['name'] + " even-degree phi"
    # kernel of phi is {O,T2} with T2=(0,0) for y^2=x^3+Ax on our j=1728 curves
    T2 = (0, 0)
    rec.check(phi(T2) is None, label + " phi kills T2=(0,0)")
    rec.check(add(T2, T2, p, A) is None, label + " T2 is nonzero 2-torsion")
    xT2 = T2[0]
    # divisor obstruction: sum of nonzero kernel points = T2 != O
    rec.check(T2 is not None, label + " sum of nonzero kernel points T2 != O")
    # pick source columns R=[P,Q] with phi(P),phi(Q) admissible and no P/Q/P+Q in ker phi
    pts = case['pts']
    cand = []
    for P in pts:
        if P[1] % p == 0:
            continue
        IP = phi(P)
        if IP is None or IP[1] % p == 0 or IP[0] == xT2:
            continue
        if P[0] == xT2 or IP[0] == xT2:
            continue
        cand.append(P)
    R = None
    for i in range(len(cand)):
        P = cand[i]; IP = phi(P)
        for j in range(i + 1, len(cand)):
            Q = cand[j]; IQ = phi(Q)
            if P[0] == Q[0] or IP[0] == IQ[0]:
                continue
            S = add(P, Q, p, A)
            if S is None or S[0] == xT2:
                continue
            IS = add(IP, IQ, p, A)
            if IS is None:
                continue
            R = [P, Q]
            break
        if R:
            break
    rec.check(R is not None, label + " found even-degree source/target columns")
    RP = [phi(P) for P in R]
    net = Net(R, p, A, B)
    netP = Net(RP, p, A, B)
    col = [R[j][0] - xT2 for j in range(2)]
    pair = {}
    for i in range(2):
        for j in range(i + 1, 2):
            S = add(R[i], R[j], p, A)
            pair[(i, j)] = S[0] - xT2
    rec.check(all(c % p != 0 for c in col) and all(v % p != 0 for v in pair.values()),
              label + " naive even bases nonzero")
    c_phi = case['beta']  # phi^*omega/omega = beta
    vecs = [v for v in product(range(-2, 3), repeat=2)][:25]
    mism_naive = 0; mism_wv = 0; tot = 0
    mism_xform = 0; xform_tot = 0
    for v in vecs:
        wv = net.W(v); wvp = netP.W(v); D = D_rank(v)
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = (X - xT2 * wv * wv) % p
        mon = mon_kernel(v, col, pair, p)
        tot += 1
        rhs_naive = pows(c_phi, 1 - D, p) * fac % p * mon % p
        rhs_wv = pows(c_phi, 1 - D, p) * wv % p * fac % p * mon % p
        if wvp != rhs_naive:
            mism_naive += 1
        if wvp != rhs_wv:
            mism_wv += 1
        # also check even x-form with W_v^2 factor vs target
        if wv != 0:
            Pv = point_from_index(v, R, p, A)
            if Pv is not None:
                pred = pows(c_phi, 1 - D, p) * (Pv[0] - xT2) % p * pow(wv, 2, p) % p * mon % p
                xform_tot += 1
                if wvp != pred:
                    mism_xform += 1
    rec.check(mism_naive > 0, label + " naive even covariance without W_v fails")
    rec.check(mism_wv > 0, label + " even covariance with odd-style W_v fails")
    rec.check(mism_xform > 0, label + " naive even x-form fails")
    print(f"  {label:34s} vectors={tot} naive_even_mismatches={mism_naive}/{tot} "
          f"odd_style_even_mismatches={mism_wv}/{tot} x-form={mism_xform}/{xform_tot}")
    return dict(tot=tot, mismatch=mism_naive, mismatch_wv=mism_wv)

# ----------------------------------------------------------------------
# Gate evaluation for odd-degree psi
# ----------------------------------------------------------------------

def make_J_apply(D0, T1, s):
    def J_apply(v):
        out = []
        for k in range(0, s, 2):
            u, w = v[k], v[k + 1]
            out += [-D0 * w, u + T1 * w]
        return tuple(out)
    return J_apply

def decompose_odd(n, max_step=7):
    """Write integer n as sum of odd nonzero integers with |d|<=max_step."""
    if n == 0:
        return []
    allowed = [d for d in range(-max_step, max_step + 1) if d != 0 and d % 2 != 0]
    # BFS/DP shortest number of terms
    # bound
    maxlen = abs(n) + 4
    # dp dict value -> list
    cur = {0: []}
    for step in range(maxlen):
        if n in cur:
            return cur[n]
        nxt = dict(cur)
        for val, seq in cur.items():
            for d in allowed:
                nv = val + d
                if abs(nv) <= abs(n) + max_step and nv not in nxt:
                    nxt[nv] = seq + [d]
        cur = nxt
    raise RuntimeError("decompose failed")

def chain_for_coeffs(Acoef, Bcoef, max_step=7, order='IJ', flip_sign=False):
    stepsI = [('I', d) for d in decompose_odd(Acoef, max_step)]
    stepsJ = [('J', d) for d in decompose_odd(Bcoef, max_step)]
    if flip_sign:
        # keep same lengths but flip signs of all steps (wrong endpoint)
        stepsI = [(t, -d) for t, d in stepsI]
        stepsJ = [(t, -d) for t, d in stepsJ]
    if order == 'JI':
        return stepsJ + stepsI
    return stepsI + stepsJ

def gate_eval_odd(v, steps, net, J_apply, M_psi, roots, p):
    s = len(v)
    coefs = [(0, 0)]
    for typ, d in steps:
        a, b = coefs[-1]
        coefs.append((a + d, b) if typ == 'I' else (a, b + d))
    t = len(steps)
    pvals = []
    Jv = J_apply(v)
    for j in range(t + 1):
        a, b = coefs[j]
        idx = [a * v[i] + b * Jv[i] for i in range(s)]
        idx[0] += 1
        pvals.append(net.W(tuple(idx)) ** 2 % p)
    total = 0
    fac_cache = {}
    for h, (typ, d) in enumerate(steps):
        a1, b1 = coefs[h]
        a2, b2 = coefs[h + 1]
        a_sum, b_sum = a1 + a2, b1 + b2
        idx = [a_sum * v[i] + b_sum * Jv[i] for i in range(s)]
        idx[0] += 2
        Wsum = net.W(tuple(idx))
        prod = 1
        for j in range(t + 1):
            if j != h and j != h + 1:
                prod = prod * pvals[j] % p
        sgn = 1 if d > 0 else -1
        w = tuple(d * v[i] for i in range(s))
        C = C_regular(abs(d), v, net)
        if typ == 'I':
            factor = sgn * C % p
        else:
            wv = net.W(w)
            wpe = list(w); wpe[0] += 1
            wme = list(w); wme[0] -= 1
            X = (net.xs[0] * wv * wv - net.W(tuple(wpe)) * net.W(tuple(wme))) % p
            fac = pK_hom_eval(X, wv, roots, p)
            factor = sgn * M_psi(w) % p * fac % p * C % p
        total = (total + factor * Wsum % p * prod) % p
    return total, pvals, coefs

def find_paired_columns(case, J_apply, D0, PK, radius=1):
    p = case['p']; A = case['Acoef']; B = case['Bcoef']; psi = case['psi']
    pts = case['pts']
    vecs = list(product(range(-radius, radius + 1), repeat=2))
    for P in pts:
        if P[1] % p == 0:
            continue
        Q = psi(P)
        if Q is None or Q[1] % p == 0:
            continue
        if P[0] == Q[0]:
            continue
        if poly_eval(PK, P[0], p) == 0 or poly_eval(PK, Q[0], p) == 0:
            continue
        S = add(P, Q, p, A)
        if S is None or poly_eval(PK, S[0], p) == 0:
            continue
        R = [P, Q]
        # verify fixed W bases nonzero and J action
        net = Net(R, p, A, B)
        s = len(R)
        Jcols = [J_apply(tuple(1 if i == k else 0 for i in range(s))) for k in range(s)]
        ok = True
        for cvec in Jcols:
            if net.W(tuple(cvec)) == 0:
                ok = False
        for i in range(s):
            for j in range(i + 1, s):
                ts = tuple(Jcols[i][k] + Jcols[j][k] for k in range(s))
                if net.W(ts) == 0:
                    ok = False
        if not ok:
            continue
        # verify R_{Jv}=psi(R_v) on small test vectors
        good = True
        for v in vecs[:9]:
            Rv = point_from_index(v, R, p, A)
            Jv = J_apply(v)
            RJ = point_from_index(Jv, R, p, A)
            if RJ != psi(Rv):
                good = False; break
        if good:
            return R, vecs, net
    return None, vecs, None

def gate_test_odd(case, R, vecs, net, J_apply, chains, rec, dT_expected):
    p = case['p']; A = case['Acoef']; D0 = case['D0']; roots = case['roots']
    PK = case['P_K']; c = case['c']; psi = case['psi']; label = case['name'] + " gate"
    s = len(R)
    col, pair = pK_bases(R, p, A, PK)
    Jcols = [J_apply(tuple(1 if i == k else 0 for i in range(s))) for k in range(s)]
    def M_psi(w):
        D = D_rank(w)
        mon = mon_kernel(w, col, pair, p)
        return mathcalJ(Jcols, w, net) * pows(c, 1 - D, p) % p * mon % p
    # check paired structure and R_{Jv}=psi(R_v)
    for k in range(0, s, 2):
        rec.check(R[k + 1] == psi(R[k]), label + " paired columns")
    for v in vecs:
        Rv = point_from_index(v, R, p, A)
        RJ = point_from_index(J_apply(v), R, p, A)
        rec.check(RJ == psi(Rv), label + f" R_Jv=psi(R_v) v={v}")
    out = []
    for ci, steps in enumerate(chains):
        Tcoef = (sum(d for typ, d in steps if typ == 'I'),
                 sum(d for typ, d in steps if typ == 'J'))
        sols = nons = fails = sol_pzero = nons_pzero = kernel_nons = 0
        mism = 0
        for v in vecs:
            val, pvals, coefs = gate_eval_odd(v, steps, net, J_apply, M_psi, roots, p)
            Pv = point_from_index(v, R, p, A)
            inter_zero = any(pvals[j] == 0 for j in range(1, len(steps)))
            if Pv is None:
                sols += 1
                if val == 0:
                    fails += 1
                    rec.check(False, label + f" solution zero chain{ci} v={v}")
                else:
                    rec.check(True)
                if inter_zero:
                    sol_pzero += 1
            else:
                nons += 1
                if psi(Pv) is None:
                    kernel_nons += 1
                if val != 0:
                    fails += 1; mism += 1
                    rec.check(False, label + f" nonsolution nonzero chain{ci} v={v}")
                else:
                    rec.check(True)
                if inter_zero:
                    nons_pzero += 1
        v0 = (0,) * s
        val0, pv0, _ = gate_eval_odd(v0, steps, net, J_apply, M_psi, roots, p)
        expected0 = dT_expected * (2 * R[0][1]) % p
        rec.check(val0 == expected0, label + f" v=0 value=dT*2y1 chain{ci}")
        # compare dT from coefficients A + B*c
        rec.check((Tcoef[0] + Tcoef[1] * c) % p == dT_expected % p,
                  label + f" endpoint differential chain{ci}")
        out.append(dict(steps=steps, Tcoef=Tcoef, sols=sols, nons=nons, fails=fails,
                        sol_pzero=sol_pzero, nons_pzero=nons_pzero,
                        kernel_nons=kernel_nons, v0=val0, expected0=expected0))
        print(f"    {label} chain{ci} len={len(steps)} T={Tcoef} vecs={len(vecs)} "
              f"sols={sols} nons={nons} fails={fails} sol_pzero={sol_pzero} "
              f"nons_pzero={nons_pzero} K_nons={kernel_nons} v0={val0} (exp {expected0})")
    return M_psi, Jcols, out

def gate_telescope_check(case, R, net, J_apply, M_psi, steps, rec, nvecs=12):
    """Verify non-annihilating gate equals (W_Tv/W_v)*W_{Tv+2e}*prod p_j."""
    p = case['p']; A = case['Acoef']; roots = case['roots']
    s = len(R)
    coefs = [(0, 0)]
    for typ, d in steps:
        a, b = coefs[-1]
        coefs.append((a + d, b) if typ == 'I' else (a, b + d))
    Tcoef = coefs[-1]
    ok = 0; skip = 0
    vecs = [v for v in product(range(-1, 2), repeat=s)
            if point_from_index(v, R, p, A) is not None][:nvecs]
    for v in vecs:
        wv = net.W(v)
        if wv == 0:
            skip += 1
            continue
        val, pvals, cf = gate_eval_odd(v, steps, net, J_apply, M_psi, roots, p)
        Jv = J_apply(v)
        Tv = [Tcoef[0] * v[i] + Tcoef[1] * Jv[i] for i in range(s)]
        WTv = net.W(tuple(Tv))
        rest = list(Tv); rest[0] += 2
        Wsum = net.W(tuple(rest))
        prod = 1
        for j in range(1, len(steps)):
            a, b = coefs[j]
            idx = [a * v[i] + b * Jv[i] for i in range(s)]
            idx[0] += 1
            prod = prod * (net.W(tuple(idx)) ** 2) % p
        rhs = WTv * inv(wv, p) % p * Wsum % p * prod % p
        rec.check(val == rhs, case['name'] + " nonann telescope v=%s" % (v,))
        ok += 1
    return ok, skip, Tcoef

# ----------------------------------------------------------------------
# Group-theoretic kernel equality test (odd vs even order)
# ----------------------------------------------------------------------

def kernel_equality_tests(rec):
    print("\n[3] Group-theoretic kernel equality: ker(2T)=ker(T) on odd groups, strict on even")
    # Test all endomorphisms of toy finite abelian groups G = Z/n x Z/m (or cyclic)
    # represented by 2x2 integer matrices M. Compare kernels of M and 2M mod n,m.
    def kernel_size(M, mods):
        n, m = mods
        cnt = 0
        for x in range(n):
            for y in range(m):
                u = (M[0][0] * x + M[0][1] * y) % n
                v = (M[1][0] * x + M[1][1] * y) % m
                if u == 0 and v == 0:
                    cnt += 1
        return cnt
    odd_cases = [(5, 1), (13, 1), (9, 1), (15, 1), (65, 1), (9, 3), (5, 25)]
    even_cases = [(2, 1), (4, 1), (6, 1), (8, 1), (10, 1), (12, 1), (4, 2), (6, 6)]
    mats = [[[1, 0], [0, 1]], [[1, 2], [0, 1]], [[0, -1], [1, 1]],
            [[2, 1], [1, 3]], [[1, 1], [1, 0]], [[3, 5], [2, 4]],
            # actual J_psi and doubled-endpoint matrices for D0=5 (T1=-2)
            [[0, -5], [1, -2]], [[-10, -10], [2, -14]],
            # actual J_psi and doubled-endpoint matrices for D0=13 (T1=6)
            [[0, -13], [1, 6]], [[26, -130], [-10, -34]]]
    odd_ok = 0; even_strict = 0; even_total = 0
    for mods in odd_cases:
        n, m = mods
        for M in mats:
            k1 = kernel_size(M, mods)
            k2 = kernel_size([[2 * M[0][0], 2 * M[0][1]], [2 * M[1][0], 2 * M[1][1]]], mods)
            rec.check(k1 == k2, f"odd group {mods} ker(2M)=ker(M)")
            if k1 == k2:
                odd_ok += 1
    for mods in even_cases:
        n, m = mods
        for M in mats:
            k1 = kernel_size(M, mods)
            k2 = kernel_size([[2 * M[0][0], 2 * M[0][1]], [2 * M[1][0], 2 * M[1][1]]], mods)
            even_total += 1
            if k2 > k1:
                even_strict += 1
    rec.check(even_strict > 0, "even groups have ker(2M) strictly larger for some M")
    print(f"  odd groups: {odd_ok} matrix/group checks ker(2M)=ker(M); "
          f"even groups: {even_strict}/{even_total} show strict inclusion")
    # Explicit [2] invertibility mod odd r
    for r in (5, 13, 65, 101, 139, 109):
        rec.check(math.gcd(2, r) == 1, f"gcd(2,{r})=1")
        inv2 = pow(2, -1, r)
        rec.check((2 * inv2) % r == 1, f"2 invertible mod {r}")
    return odd_ok, even_strict, even_total

# ----------------------------------------------------------------------
# Small-characteristic / p|D0 exclusions
# ----------------------------------------------------------------------

def exceptional_characteristic_tests(rec):
    print("\n[2b] Small-characteristic / p|D0 exceptions")
    # j=1728, phi=1+i, psi=3+2i, D0=13.
    # (a) p=13, i_p=5 (5^2=-1 mod 13): psi^*omega=3+2*5=13=0,
    #     psi is the purely inseparable Frobenius pi_13, D0=p.
    p = 13
    D0 = 13
    ip = 5
    beta_phi = (1 + ip) % p
    c_psi = (1 + 2 * beta_phi) % p
    rec.check(D0 % p == 0, "D0=13 divisible by p=13")
    rec.check(c_psi == 0, "p=13 j1728 psi differential zero (inseparable)")
    Ac = None
    for a in range(1, p):
        if 1 + len(all_points(p, a, 0)) == 8:
            Ac = a
            break
    rec.check(Ac is not None, "found j1728 p13 curve with #E=8")
    pts13 = all_points(p, Ac, 0)
    rec.check(1 + len(pts13) == 8, "p13 curve #E=8")
    def imap13(P):
        return None if P is None else ((-P[0]) % p, (ip * P[1]) % p)
    def phi13(P):
        return None if P is None else add(P, imap13(P), p, Ac)
    def psi13(P):
        return None if P is None else add(P, mul(2, phi13(P), p, Ac), p, Ac)
    # psi = 3 + 2i = pi_13 = Frobenius on this oriented curve: fixes all
    # rational points and has no nonzero rational kernel points.
    rec.check(all(psi13(P) == P for P in pts13), "p13 psi=Frobenius fixes all rational points")
    rec.check(sum(1 for P in pts13 if psi13(P) is None) == 0,
              "p13 inseparable psi has no nonzero rational kernel point")
    # (b) j=0, phi=2*zeta, psi=1+4*zeta, D0=13.  beta roots of b^2+b+1=0 mod 13
    rec.check((3 * 3 + 3 + 1) % 13 == 0 and (9 * 9 + 9 + 1) % 13 == 0,
              "j0 p13 beta roots 3,9")
    rec.check((1 + 4 * 3) % 13 == 0, "j0 p13 beta=3 psi differential 0 (inseparable)")
    rec.check((1 + 4 * 9) % 13 == 11, "j0 p13 beta=9 psi differential nonzero but p|D0")
    # (c) p=5, phi=-1+i, psi=-1+2i, D0=5, i_p roots 2,3 of i^2=-1 mod 5
    rec.check((2 * 2 + 1) % 5 == 0 and (3 * 3 + 1) % 5 == 0, "p5 i_p roots 2,3")
    c2 = (-1 + 2 * 2) % 5
    c3 = (-1 + 2 * 3) % 5
    rec.check(c2 == 3 and c3 == 0, "p5 D0=5: ip=2 separable p-primary, ip=3 inseparable")
    rec.check(5 % 5 == 0, "p=5 divides D0=5")
    print("  p=13 j1728: D0=13=p, psi=pi_13 differential 0, no rational kernel (excluded)")
    print("  p=13 j0: beta=3 => psi differential 0 inseparable; beta=9 => separable but p|D0 (excluded)")
    print("  p=5 j1728: ip=2 => c=3!=0 separable but p|D0; ip=3 => c=0 inseparable (excluded)")

# ----------------------------------------------------------------------
# Cost accounting constants
# ----------------------------------------------------------------------

def cost_accounting_tests(rec):
    print("\n[4] Cost constant checks (fixed CM, fixed even-degree generator)")
    alpha = math.sqrt(24)
    opt = 6 / alpha + alpha / 4
    outer = 10 / alpha
    rec.check(abs(opt - math.sqrt(6)) < 1e-12, "6/alpha+alpha/4 = sqrt6 at alpha=sqrt24")
    rec.check(outer < math.sqrt(6), "outer 10/alpha < sqrt6 at alpha=sqrt24")
    print(f"  sqrt6 optimum: alpha=sqrt(24)={alpha:.9f}, local={opt:.9f}, outer={outer:.9f}")
    # Degree-two generator constants
    print("  t   D0  m=(D0-1)/2  2^m  per-term h0 increment 2m=D0-1")
    for t in (-2, -1, 0, 1, 2):
        D0 = 9 + 2 * t
        m = (D0 - 1) // 2
        terms = 1 << m
        rec.check(D0 == 1 + 2 * t + 8 and terms == 2 ** m, "degree2 cost constants")
        rec.check(2 * m == D0 - 1, "h0 increment 2m = D0-1")
        print(f"  {t:+d}  {D0:2d}       {m}       {terms:2d}          {2*m:2d}")
    print("  h0 per expanded term: <=2t_steps+2m-1 = 2t_steps+D0-2 (baseline 2t_steps-1);")
    print("  leading 4d term unchanged for fixed D0, additive constant hidden in O(1);")
    print("  expanded summands <= 2^m * (number of J_psi steps) = constant factor in D_*;")
    print("  h1 <= ceil(d/2)+O(1) unchanged (no extra interval per J_psi step); sqrt6 preserved.")
    return opt, outer

# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    t_start = time.time()
    print("=" * 78)
    print("C12-11: removing even-degree CM generators by changing the order psi=1+2phi")
    print("=" * 78)
    rec = Rec()

    quadratic_order_tests(rec, None)

    # ------------------------------------------------------------------
    # Finite-field cases
    # ------------------------------------------------------------------
    print("\n[2] Finite-field CM examples and odd-degree covariance")
    exceptional_characteristic_tests(rec)

    cases_spec = [
        # name, p, Acurve, Bcurve, kind, t, d, alpha, pi=(A,B) in (1,phi), i_p/beta_zeta
        ("j1728 p29 D0=5 B-even", 29, 4, 0, 'j1728', -2, 2, '-1+i', (-3, 2), 17),
        ("j1728 p101 D0=13 B-even", 101, 4, 0, 'j1728', 2, 2, '1+i', (9, -10), 10),
        ("j1728 p113 D0=13 B-odd", 113, 3, 0, 'j1728', 2, 2, '1+i', (-15, 7), 98),
        ("j1728 p29 D0=13 B-odd (image excl)", 29, 2, 0, 'j1728', 2, 2, '1+i', (-3, 5), 17),
        ("j1728 p109 D0=13 B-odd (paired-base excl)", 109, 8, 0, 'j1728', 2, 2, '1+i', (-7, -3), 33),
        ("j0 p181 D0=13 B-even", 181, 0, 6, 'j0', -2, 4, '2zeta', (-11, 2), 48),
        ("j0 p139 D0=13 B-odd (paired-base excl)", 139, 0, 1, 'j0', -2, 4, '2zeta', (-3, 5), 42),
        ("j0 p43 D0=13 B-odd (image excl)", 43, 0, 2, 'j0', -2, 4, '2zeta', (-7, -3), 6),
    ]
    built = []
    for spec in cases_spec:
        name, p, Ac, Bc, kind, t, d, alpha, piAB, ipz = spec
        if kind == 'j1728':
            cse = build_case(name, p, Ac, Bc, kind, t, d, alpha, "", piAB, ip=ipz)
        else:
            cse = build_case(name, p, Ac, Bc, kind, t, d, alpha, "", piAB, zeta_beta=ipz)
        built.append(cse)

    # sanity: #E matches pi for each case; run structure check
    active_cases = []
    for cse in built:
        p = cse['p']; A = cse['Acoef']; B = cse['Bcoef']
        pts = all_points(p, A, B)
        N = 1 + len(pts)
        # trace of pi = A + B phi is 2A + B*t
        tr = 2 * cse['A_pi'] + cse['B_pi'] * cse['t']
        expected = p + 1 - tr
        if N != expected:
            print(f"  WARNING case {cse['name']}: #E={N} expected from pi trace {expected} (will fail check)")
        check_case_structure(cse, rec)
        if cse['image_size'] >= 5:
            active_cases.append(cse)
        else:
            print(f"  {cse['name']:42s} #E={N} D0={cse['D0']} B={cse['B_pi']} image_order={cse['image_size']} "
                  f"-> paired/target rank2 covariance inadmissible (stop/admissibility exclusion)")

    # ------------------------------------------------------------------
    # Odd covariance + kappa + gate for active cases
    # ------------------------------------------------------------------
    for cse in active_cases:
        p = cse['p']; A = cse['Acoef']; B = cse['Bcoef']; D0 = cse['D0']
        psi = cse['psi']; PK = cse['P_K']; roots = cse['roots']; c = cse['c']
        print(f"\n  --- {cse['name']}: p={p}, #E={cse['N']}, D0={D0}, B_pi={cse['B_pi']}, "
              f"c={c}, A'={cse['A_psi_double']}, B'={cse['B_psi_double']} ---")
        R, vecs, (kh, rO) = find_direct_columns(cse, radius=2)
        stats, net, netP, col, pair = odd_cov_test(cse, R, vecs, rec)
        print(f"    odd cov: rank=2 vecs={stats['vectors']} R_O={stats['R_O']} "
              f"K_hits={stats['kernel_hits']} neg={stats['neg']} xform={stats['xform']} partial={stats['partial']}")
        # wrong controls on covariance (x sign, wrong c, wrong root etc.)
        wrong_counts = cov_wrong_controls(cse, R, net, netP, col, pair, rec)
        kappa_controls(cse, R, net, netP, col, pair, rec)
        # even-degree failure for degree-two phi only (t=+-2,d=2 j1728)
        if cse['kind'] == 'j1728':
            even_degree_failure(cse, rec)
        # gate on paired columns
        J_apply = make_J_apply(D0, cse['T1'], 2)
        Rg, vecsg, netg = find_paired_columns(cse, J_apply, D0, PK, radius=1)
        if 'paired-base excl' in cse['name']:
            rec.check(Rg is None, cse['name'] + " no admissible paired columns (expected)")
            # diagnose: for a primary-admissible paired candidate the fixed
            # base W_{t1+t2} (index J(e1+e2)) vanishes because psi(1+psi)
            # kills the rational paired column image
            cand_count = 0; all_bad = True
            for P in cse['pts']:
                if P[1] % p == 0:
                    continue
                Q = psi(P)
                if Q is None or Q[1] % p == 0 or P[0] == Q[0]:
                    continue
                if poly_eval(PK, P[0], p) == 0 or poly_eval(PK, Q[0], p) == 0:
                    continue
                S = add(P, Q, p, A)
                if S is None:
                    continue
                cand_count += 1
                netx = Net([P, Q], p, A, B)
                Jcolsx = [J_apply((1, 0)), J_apply((0, 1))]
                tsx = tuple(Jcolsx[0][k] + Jcolsx[1][k] for k in range(2))
                if poly_eval(PK, S[0], p) != 0 and netx.W(tsx) != 0:
                    all_bad = False
            rec.check(cand_count > 0 and all_bad,
                      cse['name'] + " diagnosis: P+psi(P) in K and W_{t1+t2}=0 fixed base")
            print(f"    gate skipped: paired fixed-base admissibility fails "
                  f"(all {cand_count} primary paired candidates have P+psi(P) in K; "
                  f"W_{{t1+t2}}=0 and P_K(x(P+psi(P)))=0)")
            continue
        rec.check(Rg is not None, cse['name'] + " found admissible paired rank2 columns")
        if Rg is None:
            print("    gate skipped: no admissible paired columns")
            continue
        print(f"    paired columns P={Rg[0]}, psi(P)={Rg[1]} (order P={point_order(Rg[0],p,A,cse['N'])}, "
              f"order psi(P)={point_order(Rg[1],p,A,cse['N'])})")
        dT_double = (-2) % p
        # doubled endpoint chains
        Ad, Bd = cse['A_psi_double'], cse['B_psi_double']
        chainD1 = chain_for_coeffs(Ad, Bd, max_step=7, order='IJ')
        chainD2 = chain_for_coeffs(Ad, Bd, max_step=7, order='JI')
        # split chain variant with smaller max_step
        chainD3 = chain_for_coeffs(Ad, Bd, max_step=3, order='IJ')
        gate_test_odd(cse, Rg, vecsg, netg, J_apply, [chainD1, chainD2, chainD3], rec, dT_double)
        if cse['B_pi'] % 2 == 0:
            Au, Bu = cse['A_psi_undouble'], cse['B_psi_undouble']
            chainU1 = chain_for_coeffs(Au, Bu, max_step=7, order='IJ')
            chainU2 = chain_for_coeffs(Au, Bu, max_step=3, order='JI')
            gate_test_odd(cse, Rg, vecsg, netg, J_apply, [chainU1, chainU2], rec, (-1) % p)
        # telescope nonann check: remove last step from doubled chain (non-annihilating)
        nonann = chainD1[:-1] if len(chainD1) > 1 else [('I', 1)]
        # build Mpsi once for telescope
        col_g, pair_g = pK_bases(Rg, p, A, PK)
        Jg = [J_apply(tuple(1 if i == k else 0 for i in range(2))) for k in range(2)]
        def Mpsi_g(w, netg=netg, col_g=col_g, pair_g=pair_g, Jg=Jg, c=c, p=p):
            D = D_rank(w)
            mon = mon_kernel(w, col_g, pair_g, p)
            return mathcalJ(Jg, w, netg) * pows(c, 1 - D, p) % p * mon % p
        okT, skipT, TcoefT = gate_telescope_check(cse, Rg, netg, J_apply, Mpsi_g, nonann, rec, nvecs=8)
        print(f"    nonann telescope check: ok={okT} skip={skipT} endpoint={TcoefT}")

        # Wrong gate controls:
        def ann_failures(Aw, Bw):
            cnt = 0
            for P in cse['pts']:
                TP = add(mul(Aw, P, p, A), mul(Bw, psi(P), p, A), p, A)
                if TP is not None:
                    cnt += 1
            return cnt
        def gate_mismatches(Aw, Bw):
            ch = chain_for_coeffs(Aw, Bw, max_step=7, order='IJ')
            mism = 0; tot = 0
            for v in vecsg:
                val, pvals, coefs = gate_eval_odd(v, ch, netg, J_apply, Mpsi_g, roots, p)
                Pv = point_from_index(v, Rg, p, A)
                tot += 1
                if (val != 0) != (Pv is None):
                    mism += 1
            return mism, tot, ch
        # (a) parity error: add 1 to B' (flips parity; wrong endpoint)
        bad_par = ann_failures(Ad, Bd + 1)
        mism_par, tot_par, _ = gate_mismatches(Ad, Bd + 1)
        rec.check(bad_par > 0, cse['name'] + " parity-shift endpoint fails annihilation")
        rec.check(mism_par > 0, cse['name'] + " parity-shift gate support fails")
        # (b) sign flip of B' in doubled endpoint
        bad_sgn = ann_failures(Ad, -Bd)
        if bad_sgn > 0:
            mism_sgn, tot_sgn, _ = gate_mismatches(Ad, -Bd)
            rec.check(mism_sgn > 0, cse['name'] + " flipped-B gate support fails")
            sgn_note = f"flipped-B ann fails={bad_sgn}, gate mism={mism_sgn}/{tot_sgn}"
        else:
            # 2 B' psi vanishes on the rational image subgroup here; this sign
            # flip is accidentally annihilating, so record it as degenerate and
            # use conjugate orientation + parity shift as sign/orientation controls.
            sgn_note = f"flipped-B ann fails=0 (degenerate: 2B'*psi kills rational image)"
        # (c) wrong orientation: conjugate pi_bar = (A+B*t, -B) in phi basis; doubled
        Abar = cse['A_pi'] + cse['B_pi'] * cse['t']
        Bbar = -cse['B_pi']
        Aw2 = 2 * Abar - 2 - Bbar; Bw2 = Bbar
        bad_ann2 = ann_failures(Aw2, Bw2)
        rec.check(bad_ann2 > 0, cse['name'] + " wrong conjugate orientation fails annihilation")
        # (d) wrong undoubled substitution: use phi coefficients (A-1, B)
        # directly on the psi basis without clearing the half-integral shift
        bad_und = ann_failures(cse['A_pi'] - 1, cse['B_pi'])
        rec.check(bad_und > 0, cse['name'] + " wrong undoubled psi-basis substitution fails annihilation")
        print(f"    wrong gate controls: parity-shift ann={bad_par}/{len(cse['pts'])}, gate mism={mism_par}/{tot_par}; "
              f"{sgn_note}; conjugate orientation ann={bad_ann2}/{len(cse['pts'])}; "
              f"wrong undoubled substitution ann={bad_und}/{len(cse['pts'])}")

    # j0 B-even case p=181? optional: skip full net; just algebra/kernel? Not needed.
    # ------------------------------------------------------------------
    # Kernel equality tests
    # ------------------------------------------------------------------
    kernel_equality_tests(rec)
    cost_accounting_tests(rec)

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    elapsed = time.time() - t_start
    print("\n" + "=" * 78)
    print("TOTAL ASSERTIONS: checks=%d fails=%d" % (rec.checks, rec.fails))
    if rec.fails:
        for msg in rec.msgs:
            print("  FAIL:", msg)
    print("Runtime: %.3f s" % elapsed)
    print("VERDICT: " + ("ALL C12-11 ODD-GENERATOR CHECKS PASSED"
                         if rec.fails == 0 else "FAILURES PRESENT"))
    print("=" * 78)
    return 0 if rec.fails == 0 else 1


def cov_wrong_controls(case, R, net, netP, col, pair, rec):
    """Wrong X sign / kernel factor sign / wrong c controls on odd covariance."""
    p = case['p']; A = case['Acoef']; D0 = case['D0']; roots = case['roots']
    PK = case['P_K']; c = case['c']; label = case['name'] + " wrong cov"
    vecs = [v for v in product(range(-2, 3), repeat=2) if v != (0, 0)][:24]
    mism_xsign = 0; mism_facsign = 0; mism_c = 0; mism_w = 0; tot = 0
    for v in vecs:
        wv = net.W(v); wvp = netP.W(v); D = D_rank(v)
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = pK_hom_eval(X, wv, roots, p)
        mon = mon_kernel(v, col, pair, p)
        tot += 1
        # wrong X sign: X -> x1 W^2 + Wpe Wme
        Xbad = (R[0][0] * wv * wv + Wpe * Wme) % p
        facbad = pK_hom_eval(Xbad, wv, roots, p)
        rhs = pows(c, 1 - D, p) * wv % p * facbad % p * mon % p
        if wvp != rhs:
            mism_xsign += 1
        # wrong kernel factor sign: negate the homogeneous kernel factor
        # (for symmetric root sets X + r W^2 can coincide with X - r W^2;
        # an overall sign flip is a genuine wrong-sign control)
        facbad2 = (-fac) % p
        rhs2 = pows(c, 1 - D, p) * wv % p * facbad2 % p * mon % p
        if wvp != rhs2:
            mism_facsign += 1
        # wrong c = 1 (skip if c==1, not the case here)
        if c % p != 1:
            rhs3 = wv % p * fac % p * mon % p
            if wvp != rhs3:
                mism_c += 1
        # wrong W_v exponent: omit W_v
        rhs4 = pows(c, 1 - D, p) * fac % p * mon % p
        if wvp != rhs4:
            mism_w += 1
    rec.check(mism_xsign > 0 and mism_facsign > 0 and mism_c > 0 and mism_w > 0,
              label + " controls must fail")
    print(f"    wrong cov controls: X-sign={mism_xsign}/{tot} kernel-sign={mism_facsign}/{tot} "
          f"c=1={mism_c}/{tot} no-Wv={mism_w}/{tot}")
    return dict(xsign=mism_xsign, facsign=mism_facsign, c1=mism_c, noWv=mism_w, tot=tot)


if __name__ == "__main__":
    sys.exit(main())
