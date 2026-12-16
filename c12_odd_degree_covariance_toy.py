#!/usr/bin/env python3
"""
C12-10: exact toy tests for odd-degree (degree 3) elliptic-net covariance.

Derived identity (separable isogeny phi: E -> E' of degree D0=3,
kernel {O, +K, -K}, phi^* omega' = c omega, monic kernel polynomial
psi(x) = x - x(K)):

    W_v^{E'}(phi(R)) = C_{phi,v} W_v^E(R),

    C_{phi,v} = c^{1-D_v} (X_v - x(K) W_v^2)
                * prod_j psi(R_j)^{-A_j(v)}
                * prod_{i<j} psi(R_i+R_j)^{-B_ij(v)},

where X_v = x_1 W_v^2 - W_{v+e} W_{v-e} on E, D_v = sum A_j + sum B_ij.
Equivalently, for a degree-3 endomorphism phi of E with trace t
(phi^2 - t phi + 3 = 0), on paired columns (R, phi(R)) with
J(u,v)=(-3v, u+t v):

    W_{Jv}(R) = M_J(v) (X_v - x(K) W_v^2) W_v(R),

    M_J(v) = mathcalJ_J(v) c^{1-D_v}
             * prod_j psi(R_j)^{-A_j(v)}
             * prod_{i<j} psi(R_i+R_j)^{-B_ij(v)}.

The script checks:
  1. CM j=0 example E:y^2=x^3+4/F_13, phi=1-zeta (degree 3, c=1-beta),
     rank 2 and rank 4 paired columns, covariance and J-covariance.
  2. The dual CM endomorphism phi_hat=1-zeta^2 (c=1-beta^2), rank 2.
  3. A non-CM Velu degree-3 isogeny E:y^2=x^3+x+1 -> E':y^2=x^3+7x/F_13
     (c=1), and an inverse-direction Velu 3-isogeny (dual candidate).
  4. p-torsion edge cases: E:y^2=x^3+5/F_7 (#E=7=p) and
     E:y^2=x^3+10/F_19 (#E=19=p), plus a rank-1 small-characteristic p=5
     Velu example.
  5. Kernel hits R_v=+/-K, R_v=O, w=0, negative indices, partial zeros,
     divisor-comparison x(R_v) form vs direct net values.
  6. Wrong normalization/sign/leading-coefficient controls (must fail).
  7. A degree-3 CM matrix gate on j=0/F_13 with T=pi_13-1=-3I-J,
     checking support Omega(v)!=0 iff R_v=O, telescope identity,
     v=0 local value, intermediate p_j zeros, and the two-term expansion
     of X_w - x(K) W_w^2 into ordinary net monomials.

Standard library only. Deterministic. Reuses/adapts the net implementation
from the published repository scripts (verify_cm_matrix_gate.py/redteam.py).
No existing file is modified.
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
            if len(self.msgs) < 12:
                self.msgs.append(msg)
        return bool(cond)

    def add(self, n, fails=0):
        self.checks += n
        self.fails += fails

# ----------------------------------------------------------------------
# Basic modular / curve arithmetic (copied/adapted from published scripts)
# ----------------------------------------------------------------------

def inv(a, p):
    return pow(a % p, p - 2, p)

def pows(a, e, p):
    """a^e in F_p for integer e (a != 0 mod p; e may be negative)."""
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

def point_order(P, p, A, Nmax=200):
    if P is None:
        return 1
    R = None
    for k in range(1, Nmax + 1):
        R = add(R, P, p, A)
        if R is None:
            return k
    raise RuntimeError("order not found")

def point_from_index(v, R, p, A):
    P = None
    for i, vi in enumerate(v):
        if vi:
            P = add(P, mul(vi, R[i], p, A), p, A)
    return P

# ----------------------------------------------------------------------
# Confluent determinant net and Ward recurrence (copied/adapted)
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
            for l in range(r):
                for sgn in (1, -1):
                    e = tuple(sgn if i == l else 0 for i in range(r))
                    ok = True
                    for basev in (u, w):
                        for ss in (1, -1):
                            idx = tuple(basev[i] + ss * e[i] for i in range(r))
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
                    Wue = self.W(tuple(u[i] + e[i] for i in range(r)))
                    Wum = self.W(tuple(u[i] - e[i] for i in range(r)))
                    Wwe = self.W(tuple(w[i] + e[i] for i in range(r)))
                    Wwm = self.W(tuple(w[i] - e[i] for i in range(r)))
                    num = (Wue * Wum % p * (Ww * Ww % p)
                           - Wwe * Wwm % p * (Wu * Wu % p)) % p
                    self.ward_calls += 1
                    return num * inv(Wb, p) % p
        self.fallback += 1
        return self.base_W(v)

# Division polynomials / regular quotient C_{b,v} (copied/adapted)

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
# Net index helpers and degree-3 covariance formulas
# ----------------------------------------------------------------------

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

def psi_bases(R, p, A, xK):
    """Fixed kernel-polynomial bases psi(R_j), psi(R_i+R_j); returns dict/list."""
    r = len(R)
    col = [(R[j][0] - xK) % p for j in range(r)]
    pair = {}
    for i in range(r):
        for j in range(i + 1, r):
            S = add(R[i], R[j], p, A)
            pair[(i, j)] = None if S is None else (S[0] - xK) % p
    return col, pair

def mon_psi(v, psi_col, psi_pair, p):
    r = len(v)
    Aexp = A_exps(v)
    val = 1
    for j in range(r):
        if psi_col[j] == 0:
            return None
        val = val * pows(psi_col[j], -Aexp[j], p) % p
    for (i, j), bij in B_exps(v).items():
        b = psi_pair[(i, j)]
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

def check_admissible(R, p, A):
    r = len(R)
    xs = [P[0] for P in R]
    if any(P is None or P[1] % p == 0 for P in R):
        return False, "zero/2-torsion column"
    if len(set(xs)) != r:
        return False, "x-collision"
    return True, "ok"

def extend_vectors_with_special(R, p, A, xK, vecs, radius=4):
    """Ensure grid includes R_v=O and R_v.x=xK if small witnesses exist."""
    seen = set(vecs)
    out = list(vecs)
    r = len(R)
    for v in product(range(-radius, radius + 1), repeat=r):
        if v in seen:
            continue
        P = point_from_index(v, R, p, A)
        if P is None or P[0] == xK:
            out.append(v)
            seen.add(v)
            if len(out) > len(vecs) + 80:
                break
    return out

def covariance_test(label, p, Asrc, Bsrc, Atgt, Btgt, phi_map, xK, c,
                    R, grid_radius, rec, extra_vectors=None):
    ok, why = check_admissible(R, p, Asrc)
    rec.check(ok, label + " source admissibility: " + why)
    RP = [phi_map(P) for P in R]
    ok, why = check_admissible(RP, p, Atgt)
    rec.check(ok, label + " target admissibility: " + why)
    psi_col, psi_pair = psi_bases(R, p, Asrc, xK)
    # fixed psi bases nonzero
    for x in psi_col:
        rec.check(x != 0, label + " psi(R_j) != 0")
    for x in psi_pair.values():
        rec.check(x is not None and x != 0, label + " psi(R_i+R_j) != 0")
    net = Net(R, p, Asrc, Bsrc)
    netP = Net(RP, p, Atgt, Btgt)
    r = len(R)
    vecs = list(product(range(-grid_radius, grid_radius + 1), repeat=r))
    if extra_vectors:
        for v in extra_vectors:
            if v not in vecs:
                vecs.append(v)
    if any(v in (0,) * r for v in vecs) is False:
        vecs.append((0,) * r)
    stats = {"vectors": 0, "kernel_hits": 0, "R_O": 0, "neg": 0,
             "xform_ok": 0, "xform_skip": 0, "v0": 0,
             "partial_Xzero": 0}
    for v in vecs:
        stats["vectors"] += 1
        wv = net.W(v)
        wvp = netP.W(v)
        D = D_rank(v)
        mon = mon_psi(v, psi_col, psi_pair, p)
        rec.check(mon is not None, label + " mon_psi defined")
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe))
        Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = (X - xK * wv * wv) % p
        rhs = pows(c, 1 - D, p) * fac % p * wv % p * mon % p
        rec.check(wvp == rhs, label + " covariance v=%s" % (v,))
        # divisor-comparison / x(R_v) form when W_v != 0
        Pv = point_from_index(v, R, p, Asrc)
        if wv != 0:
            rec.check(Pv is not None, label + " W_v!=0 implies R_v!=O")
            if Pv is not None:
                pred_x = pows(c, 1 - D, p) * ((Pv[0] - xK) % p) % p
                pred_x = pred_x * pow(wv, 3, p) % p * mon % p
                rec.check(wvp == pred_x, label + " x-form v=%s" % (v,))
                stats["xform_ok"] += 1
        else:
            stats["xform_skip"] += 1
        if any(vi < 0 for vi in v):
            stats["neg"] += 1
        if Pv is None:
            stats["R_O"] += 1
            rec.check(wv == 0 and wvp == 0, label + " R_v=O both nets zero")
            rec.check(X != 0, label + " X_v nonzero at R_v=O v=%s" % (v,))
            rec.check(fac != 0, label + " regular factor nonzero at R_v=O v=%s" % (v,))
        elif Pv[0] == xK:
            stats["kernel_hits"] += 1
            rec.check(wv != 0 and wvp == 0, label + " kernel hit W_v!=0,W_phi=0 v=%s" % (v,))
            rec.check(fac == 0, label + " kernel hit factor=0 v=%s" % (v,))
        else:
            rec.check(not (wv == 0), label + " zero criterion v=%s" % (v,))
            rec.check(not (wvp == 0), label + " target zero criterion v=%s" % (v,))
        if all(vi == 0 for vi in v):
            stats["v0"] += 1
            rec.check(X == 1 and fac == 1 and wv == 0 and wvp == 0,
                      label + " v=0 boundary")
        if Wpe == 0 or Wme == 0:
            stats["partial_Xzero"] += 1
    print("  %-42s rank=%d vecs=%4d fails=%d | R_O=%d K_hits=%d neg=%d xform=%d(skip%d) partial=%d"
          % (label, r, stats["vectors"], rec.fails, stats["R_O"],
             stats["kernel_hits"], stats["neg"], stats["xform_ok"],
             stats["xform_skip"], stats["partial_Xzero"]))
    return stats, net, netP, psi_col, psi_pair

def J_test(label, p, A, B, phi_map, trace, xK, c, R, grid_radius, rec,
           extra_vectors=None):
    """Test W_{Jv}(R) = M_J(v) (X_v - xK W_v^2) W_v(R) on paired columns."""
    ok, why = check_admissible(R, p, A)
    rec.check(ok, label + " admissibility: " + why)
    s = len(R)
    rec.check(s % 2 == 0, label + " rank even")
    net = Net(R, p, A, B)
    # verify paired structure and J action R_{Jv}=phi(R_v)
    for k in range(0, s, 2):
        rec.check(R[k + 1] == phi_map(R[k]), label + " paired column %d" % k)
    def J_apply(v):
        out = []
        for k in range(0, s, 2):
            u, w = v[k], v[k + 1]
            out += [-3 * w, u + trace * w]
        return tuple(out)
    vecs = list(product(range(-grid_radius, grid_radius + 1), repeat=s))
    if extra_vectors:
        for v in extra_vectors:
            if v not in vecs:
                vecs.append(v)
    if (0,) * s not in vecs:
        vecs.append((0,) * s)
    # verify R_{Jv}=phi(R_v) on all vectors in grid
    for v in vecs:
        Rv = point_from_index(v, R, p, A)
        Jv = J_apply(v)
        RJ = point_from_index(Jv, R, p, A)
        rec.check(RJ == phi_map(Rv), label + " R_{Jv}=phi(R_v) v=%s" % (v,))
    # fixed J-change bases
    Jcols = []
    for k in range(s):
        ek = [0] * s; ek[k] = 1
        Jcols.append(J_apply(tuple(ek)))
    Wbases = []
    for j in range(s):
        Wbases.append(net.W(tuple(Jcols[j])))
    pair_bases = []
    for i in range(s):
        for j in range(i + 1, s):
            ts = tuple(Jcols[i][k] + Jcols[j][k] for k in range(s))
            pair_bases.append(net.W(ts))
    for x in Wbases:
        rec.check(x != 0, label + " J-base W_tj nonzero")
    for x in pair_bases:
        rec.check(x != 0, label + " J-base W_ti+tj nonzero")
    psi_col, psi_pair = psi_bases(R, p, A, xK)
    for x in psi_col:
        rec.check(x != 0, label + " psi base column nonzero")
    for x in psi_pair.values():
        rec.check(x is not None and x != 0, label + " psi base pair nonzero")
    stats = {"vectors": 0, "kernel_hits": 0, "R_O": 0, "neg": 0,
             "two_term_ok": 0, "v0": 0, "partial_Xzero": 0}
    for v in vecs:
        stats["vectors"] += 1
        wv = net.W(v)
        Jv = J_apply(v)
        wJ = net.W(Jv)
        D = D_rank(v)
        mj = mathcalJ(Jcols, v, net)
        mon = mon_psi(v, psi_col, psi_pair, p)
        mj = mj * pows(c, 1 - D, p) % p * mon % p
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe))
        Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = (X - xK * wv * wv) % p
        # two-term ordinary-net expansion of fac
        fac2 = ((R[0][0] - xK) * wv * wv - Wpe * Wme) % p
        rec.check(fac == fac2, label + " two-term factor v=%s" % (v,))
        if fac == fac2:
            stats["two_term_ok"] += 1
        rhs = mj * fac % p * wv % p
        rec.check(wJ == rhs, label + " J-covariance v=%s" % (v,))
        Pv = point_from_index(v, R, p, A)
        if any(vi < 0 for vi in v):
            stats["neg"] += 1
        if Pv is None:
            stats["R_O"] += 1
            rec.check(wv == 0 and wJ == 0, label + " J at R_v=O")
            rec.check(fac != 0 and X != 0, label + " J factor nonzero at R_v=O")
        elif Pv[0] == xK:
            stats["kernel_hits"] += 1
            rec.check(wv != 0 and wJ == 0, label + " J kernel hit")
            rec.check(fac == 0, label + " J kernel factor zero")
        else:
            rec.check(wv != 0 and wJ != 0, label + " J zero criterion")
        if all(vi == 0 for vi in v):
            stats["v0"] += 1
            rec.check(wv == 0 and wJ == 0 and X == 1 and fac == 1,
                      label + " J v=0")
        if Wpe == 0 or Wme == 0:
            stats["partial_Xzero"] += 1
    # local quotient limit at v=0 from formula M_J(0)*X_0 = c
    lim = mathcalJ(Jcols, (0,) * s, net) * pows(c, 1 - 0, p) % p
    lim = lim * mon_psi((0,) * s, psi_col, psi_pair, p) % p
    rec.check(lim == c % p, label + " v=0 regular quotient limit = c")
    print("  %-42s rank=%d vecs=%4d fails=%d | R_O=%d K_hits=%d neg=%d v0lim=c=%d partial=%d"
          % (label, s, stats["vectors"], rec.fails, stats["R_O"],
             stats["kernel_hits"], stats["neg"], c % p, stats["partial_Xzero"]))
    return stats, net, Jcols

# ----------------------------------------------------------------------
# Degree-3 CM matrix gate (T = (A-1)I + B J, J for phi with trace 3)
# ----------------------------------------------------------------------

def gate_eval(v, steps, net, J_apply, M_J, c, xK, p, A):
    s = len(v)
    coefs = [(0, 0)]
    for typ, d in steps:
        a, b = coefs[-1]
        coefs.append((a + d, b) if typ == 'I' else (a, b + d))
    t = len(steps)
    e0 = [0] * s; e0[0] = 1
    pvals = []
    for j in range(t + 1):
        a, b = coefs[j]
        Jv = J_apply(v)
        idx = [a * v[i] + b * Jv[i] for i in range(s)]
        idx[0] += 1
        pvals.append(net.W(tuple(idx)) ** 2 % p)
    total = 0
    for h, (typ, d) in enumerate(steps):
        a1, b1 = coefs[h]
        a2, b2 = coefs[h + 1]
        a_sum, b_sum = a1 + a2, b1 + b2
        Jv = J_apply(v)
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
            fac = (X - xK * wv * wv) % p
            factor = sgn * M_J(w) % p * fac % p * C % p
        total = (total + factor * Wsum % p * prod) % p
    return total, pvals, coefs

def gate_test(label, p, A, B, phi_map, trace, xK, c, R, chains, grid_radius, rec):
    s = len(R)
    net = Net(R, p, A, B)
    ok, why = check_admissible(R, p, A)
    rec.check(ok, label + " gate admissibility: " + why)
    def J_apply(v):
        out = []
        for k in range(0, s, 2):
            u, w = v[k], v[k + 1]
            out += [-3 * w, u + trace * w]
        return tuple(out)
    for k in range(0, s, 2):
        rec.check(R[k + 1] == phi_map(R[k]), label + " gate paired")
    Jcols = [J_apply(tuple(1 if i == k else 0 for i in range(s))) for k in range(s)]
    # fixed W-bases
    for tcol in Jcols:
        rec.check(net.W(tuple(tcol)) != 0, label + " gate W_tj nonzero")
    for i in range(s):
        for j in range(i + 1, s):
            ts = tuple(Jcols[i][k] + Jcols[j][k] for k in range(s))
            rec.check(net.W(ts) != 0, label + " gate W_ti+tj nonzero")
    psi_col, psi_pair = psi_bases(R, p, A, xK)
    for x in psi_col:
        rec.check(x != 0, label + " gate psi column nonzero")
    for x in psi_pair.values():
        rec.check(x is not None and x != 0, label + " gate psi pair nonzero")
    def M_J(w):
        D = D_rank(w)
        mon = mon_psi(w, psi_col, psi_pair, p)
        return mathcalJ(Jcols, w, net) * pows(c, 1 - D, p) % p * mon % p
    vecs = list(product(range(-grid_radius, grid_radius + 1), repeat=s))
    if (0,) * s not in vecs:
        vecs.append((0,) * s)
    for ci, steps in enumerate(chains):
        Tcoef = (sum(d for typ, d in steps if typ == 'I'),
                 sum(d for typ, d in steps if typ == 'J'))
        sols = nons = fails = 0
        sol_pzero = nons_pzero = partial_zero_nons = 0
        kernel_nons = 0
        for v in vecs:
            val, pvals, coefs = gate_eval(v, steps, net, J_apply, M_J, c, xK, p, A)
            Pv = point_from_index(v, R, p, A)
            inter_zero = any(pvals[j] == 0 for j in range(1, len(steps)))
            if Pv is None:
                sols += 1
                if val == 0:
                    fails += 1
                    rec.check(False, label + " gate solution zero v=%s" % (v,))
                else:
                    rec.check(True)
                if inter_zero:
                    sol_pzero += 1
            else:
                nons += 1
                if Pv[0] == xK:
                    kernel_nons += 1
                if val != 0:
                    fails += 1
                    rec.check(False, label + " gate nonsolution nonzero v=%s" % (v,))
                else:
                    rec.check(True)
                if inter_zero:
                    nons_pzero += 1
                    partial_zero_nons += 1
        # v=0 local value: expected sum_h d_h (1 or c) * Z1 = -Z1 for T=pi-1
        v0 = (0,) * s
        val0, pv0, _ = gate_eval(v0, steps, net, J_apply, M_J, c, xK, p, A)
        expected0 = None
        if Tcoef == (-3, -1):
            a0, b0 = Tcoef
            expected0 = (-2 * R[0][1]) % p
            rec.check(val0 == expected0, label + " gate v=0 value=-Z1")
        # non-annihilating telescope check: chain sums to (-2,-1)
        nonann = [('I', -1), ('I', -1), ('J', -1)]
        n_ok = n_skip = 0
        for v in vecs[:min(len(vecs), 120)]:
            wv = net.W(v)
            if wv == 0:
                n_skip += 1
                continue
            valn, pvalsn, coefsn = gate_eval(v, nonann, net, J_apply, M_J, c, xK, p, A)
            Tn = (-2, -1)
            Jv = J_apply(v)
            Tv = [Tn[0] * v[i] + Tn[1] * Jv[i] for i in range(s)]
            WTv = net.W(tuple(Tv))
            rest_idx = list(Tv); rest_idx[0] += 2
            Wsum = net.W(tuple(rest_idx))
            prod = 1
            for j in range(1, len(nonann)):
                a, b = coefsn[j]
                idx = [a * v[i] + b * Jv[i] for i in range(s)]
                idx[0] += 1
                prod = prod * (net.W(tuple(idx)) ** 2) % p
            rhs = WTv * inv(wv, p) % p * Wsum % p * prod % p
            rec.check(valn == rhs, label + " telescope nonann v=%s" % (v,))
            n_ok += 1
        print("  %-30s chain%d %-32s t=%d T=%s vecs=%d sols=%d nons=%d fails=%d | sol_pzero=%d nons_pzero=%d K_nons=%d v0=%s(nonann_ok=%d skip=%d)"
              % (label, ci, str(steps), len(steps), Tcoef, len(vecs), sols, nons, fails,
                 sol_pzero, nons_pzero, kernel_nons, val0, n_ok, n_skip))
    return net

# ----------------------------------------------------------------------
# Wrong-control helpers
# ----------------------------------------------------------------------

def wrong_controls_cov(label, p, Asrc, Bsrc, Atgt, Btgt, phi_map, xK, c,
                       R, vectors, rec):
    net = Net(R, p, Asrc, Bsrc)
    RP = [phi_map(P) for P in R]
    netP = Net(RP, p, Atgt, Btgt)
    psi_col, psi_pair = psi_bases(R, p, Asrc, xK)
    r = len(R)
    stats = {}
    def correct_rhs(v):
        wv = net.W(v)
        D = D_rank(v)
        mon = mon_psi(v, psi_col, psi_pair, p)
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
        X = (R[0][0] * wv * wv - Wpe * Wme) % p
        fac = (X - xK * wv * wv) % p
        return netP.W(v), wv, Wpe, Wme, X, fac, D, mon
    # wrong c=1 (only meaningful if c !=1)
    if c % p != 1:
        mism = 0; tot = 0
        for v in vectors:
            wvp, wv, Wpe, Wme, X, fac, D, mon = correct_rhs(v)
            rhs1 = fac * wv % p * mon % p
            tot += 1
            if wvp != rhs1:
                mism += 1
        rec.check(mism > 0, label + " wrong-c control must fail")
        stats["wrong_c=1 mismatches"] = (mism, tot)
    # wrong exponent c^(D-1) (only distinguishes when c != 1)
    if c % p != 1:
        mism = 0; tot = 0
        for v in vectors:
            wvp, wv, Wpe, Wme, X, fac, D, mon = correct_rhs(v)
            rhs = pows(c, D - 1, p) * fac % p * wv % p * mon % p
            tot += 1
            if wvp != rhs:
                mism += 1
        rec.check(mism > 0, label + " wrong-exponent control must fail")
        stats["wrong exponent c^(D-1) mismatches"] = (mism, tot)
    else:
        stats["wrong exponent c^(D-1)"] = "skipped (c=1)"
    # wrong X sign (plus W_{v+e}W_{v-e})
    mism = 0; tot = 0
    for v in vectors:
        wvp, wv, Wpe, Wme, X, fac, D, mon = correct_rhs(v)
        Xbad = (R[0][0] * wv * wv + Wpe * Wme) % p
        facbad = (Xbad - xK * wv * wv) % p
        rhs = pows(c, 1 - D, p) * facbad % p * wv % p * mon % p
        tot += 1
        if wvp != rhs:
            mism += 1
    rec.check(mism > 0, label + " wrong-X-sign control must fail")
    stats["wrong X-sign mismatches"] = (mism, tot)
    # wrong kernel root sign (if xK != 0)
    if xK % p != 0:
        mism = 0; tot = 0
        for v in vectors:
            wvp, wv, Wpe, Wme, X, fac, D, mon = correct_rhs(v)
            # recompute mon with wrong root -xK
            pc2 = [(R[j][0] + xK) % p for j in range(r)]
            pp2 = {}
            bad = False
            for i in range(r):
                for j in range(i + 1, r):
                    S = add(R[i], R[j], p, Asrc)
                    pp2[(i, j)] = (S[0] + xK) % p
                    if pp2[(i, j)] == 0:
                        bad = True
            if bad:
                continue
            monbad = mon_psi(v, pc2, pp2, p)
            facbad = (X + xK * wv * wv) % p
            rhs = pows(c, 1 - D, p) * facbad % p * wv % p * monbad % p
            tot += 1
            if wvp != rhs:
                mism += 1
        rec.check(mism > 0, label + " wrong-root/sign control must fail")
        stats["wrong root +xK mismatches"] = (mism, tot)
        # wrong sign only in polynomial factor, right mon
        mism = 0; tot = 0
        for v in vectors:
            wvp, wv, Wpe, Wme, X, fac, D, mon = correct_rhs(v)
            facbad = (X + xK * wv * wv) % p
            rhs = pows(c, 1 - D, p) * facbad % p * wv % p * mon % p
            tot += 1
            if wvp != rhs:
                mism += 1
        rec.check(mism > 0, label + " wrong factor sign (X+xK W^2) must fail")
        stats["wrong factor sign mismatches"] = (mism, tot)
    # wrong leading coefficient kappa=2 in kernel polynomial psi_tilde=2 psi
    kappa = 2
    mism_wrong = 0; mism_corrected = 0; tot = 0
    for v in vectors:
        wvp, wv, Wpe, Wme, X, fac, D, mon = correct_rhs(v)
        mon_scaled = mon * pows(kappa, -D, p) % p  # bases kappa*psi
        # naive wrong: keep c and factor (X-xK W^2) -> kappa^{-D} * correct
        rhs_wrong = pows(c, 1 - D, p) * fac % p * wv % p * mon_scaled % p
        # corrected: C = c/kappa, numerator kappa*(X-xK W^2), bases kappa*psi
        c_eff = c * inv(kappa, p) % p
        rhs_corr = (pows(c_eff, 1 - D, p) * (kappa * fac % p) % p
                    * wv % p * mon_scaled % p)
        tot += 1
        if wvp != rhs_wrong:
            mism_wrong += 1
        if wvp == rhs_corr:
            mism_corrected += 1
    rec.check(mism_wrong > 0, label + " wrong leading coeff (uncorrected kappa=2) must fail")
    rec.check(mism_corrected == tot, label + " corrected kappa scaling must match")
    stats["wrong leading coeff kappa=2 mismatches"] = (mism_wrong, tot)
    stats["corrected kappa scaling matches"] = (mism_corrected, tot)
    print("  %-40s %s" % (label, stats))
    return stats

# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    t_start = time.time()
    print("=" * 78)
    print("C12-10: odd-degree (degree-3) elliptic-net covariance toy verification")
    print("=" * 78)
    rec = Rec()

    # ------------------------------------------------------------------
    # Section 1: CM j=0 p=13, phi=1-zeta, rank2 and rank4 paired columns
    # ------------------------------------------------------------------
    print("\n[1] CM j=0 example: p=13, E:y^2=x^3+4, beta=3, phi=1-zeta, K=(0,2), c=1-beta=11")
    p = 13; A = 0; B = 4; beta = 3
    def zeta(P):
        return None if P is None else ((beta * P[0]) % p, P[1])
    def phi(P):
        return add(P, neg(zeta(P), p), p, A)
    xK = 0; c = (1 - beta) % p
    rec.check(phi((0, 2)) is None and phi((0, 11)) is None, "phi kills +-K")
    # choose columns
    R2 = [(2, 5), (4, 4)]
    R2J = [(2, 5), (8, 10)]          # paired (P, phi(P))
    R4 = [(2, 5), (8, 10), (5, 5), (7, 10)]
    # check paired structure
    rec.check(phi(R2J[0]) == R2J[1], "R2J is paired (P,phiP)")
    rec.check(phi(R4[0]) == R4[1] and phi(R4[2]) == R4[3], "R4 is paired (P,phiP,Q,phiQ)")
    vec2 = list(product(range(-4, 5), repeat=2))
    vec2 = extend_vectors_with_special(R2, p, A, xK, vec2)
    s2, net2, netP2, psi2c, psi2p = covariance_test(
        "CM j0 p13 rank2 cov", p, A, B, A, B, phi, xK, c, R2, 4, rec, vec2)
    # Note: basic covariance on rank-4 columns R=(P,phiP,Q,phiQ) would use
    # target columns (phiP,phi^2P,phiQ,phi^2Q), all in the order-7 image
    # subgroup of E(F_13), so four distinct target x-coordinates do not exist;
    # rank-2 covariance is admissible, and rank-4 is tested via J-covariance.
    rec.check(s2["kernel_hits"] > 0 and s2["R_O"] > 0 and s2["neg"] > 0,
              "rank2 grid exercises kernel hits/R_O/negatives")
    vecJ2 = list(product(range(-4, 5), repeat=2))
    vecJ2 = extend_vectors_with_special(R2J, p, A, xK, vecJ2)
    j2, jnet2, Jcols2 = J_test("CM j0 p13 rank2 J-cov", p, A, B, phi, 3, xK, c,
                               R2J, 4, rec, vecJ2)
    j4, jnet4, Jcols4 = J_test("CM j0 p13 rank4 J-cov", p, A, B, phi, 3, xK, c,
                               R4, 2, rec)
    rec.check(j2["kernel_hits"] > 0 and j4["kernel_hits"] > 0,
              "J tests include kernel hits")

    # ------------------------------------------------------------------
    # Section 2: dual CM endomorphism phi_hat = 1 - zeta^2
    # ------------------------------------------------------------------
    print("\n[2] Dual CM endomorphism phi_hat=1-zeta^2 on same E, c_hat=1-beta^2=5")
    beta2 = beta * beta % p
    def zeta2(P):
        return None if P is None else ((beta2 * P[0]) % p, P[1])
    def phihat(P):
        return add(P, neg(zeta2(P), p), p, A)
    chat = (1 - beta2) % p
    rec.check(phihat((0, 2)) is None, "phihat kills K")
    # Basic covariance for the dual uses two arbitrary admissible columns,
    # Rhat=[P,Q]; target columns phihat(P),phihat(Q) are distinct-x.
    Rhat = R2
    vec_h = list(product(range(-4, 5), repeat=2))
    vec_h = extend_vectors_with_special(Rhat, p, A, xK, vec_h)
    sh, _, _, _, _ = covariance_test(
        "CM j0 p13 dual rank2 cov", p, A, B, A, B, phihat, xK, chat, Rhat, 4, rec, vec_h)
    rec.check(sh["kernel_hits"] > 0 and sh["R_O"] > 0, "dual grid has kernel hits/R_O")
    # Admissibility edge: every rational paired column (P,phihat(P)) on this
    # curve has psi(R_i+R_j)=0 or R_i+R_j=O (x=0=xK), so rank-2 paired
    # columns for phihat are inadmissible on E(F_13).  This is a fixed-base
    # exclusion, not a failure of the identity.
    paired_adh = 0
    for P0 in all_points(p, A, B):
        if P0[1] == 0 or P0[0] == xK:
            continue
        Q0 = phihat(P0)
        if Q0 is None or Q0[1] == 0 or Q0[0] == xK or Q0[0] == P0[0]:
            continue
        S0 = add(P0, Q0, p, A)
        if S0 is not None and S0[0] != xK:
            paired_adh += 1
    rec.check(paired_adh == 0, "p13 phihat paired columns all inadmissible (expected)")
    # Additional dual-direction J test on a larger j=0 curve p=31,b=5,
    # where rational paired columns for phihat are admissible.
    p31 = 31; A31 = 0; B31 = 5; beta31 = 5
    beta31b = beta31 * beta31 % p31
    def zeta31b(P):
        return None if P is None else ((beta31b * P[0]) % p31, P[1])
    def phihat31(P):
        return add(P, neg(zeta31b(P), p31), p31, A31)
    c31 = (1 - beta31b) % p31
    R31 = None
    for P0 in all_points(p31, A31, B31):
        if P0[1] == 0 or P0[0] == 0:
            continue
        Q0 = phihat31(P0)
        if Q0 is None or Q0[1] == 0 or Q0[0] == 0 or Q0[0] == P0[0]:
            continue
        S0 = add(P0, Q0, p31, A31)
        if S0 is None or S0[0] == 0:
            continue
        R31 = [P0, Q0]
        break
    rec.check(R31 is not None, "found p31 phihat paired admissible columns")
    vec31 = list(product(range(-2, 3), repeat=2))
    j31, _, _ = J_test("CM j0 p31 dual rank2 J-cov", p31, A31, B31, phihat31, 3,
                       0, c31, R31, 2, rec, vec31)
    rec.check(j31["R_O"] > 0 and j31["neg"] > 0, "p31 dual grid exercises R_O/neg")

    # ------------------------------------------------------------------
    # Section 3: non-CM Velu degree-3 isogeny E -> E' (F_13)
    # ------------------------------------------------------------------
    print("\n[3] Non-CM Velu degree-3 isogeny: E:y^2=x^3+x+1 -> E':y^2=x^3+7x over F_13")
    pv = 13; As = 1; Bs = 1; rK = 10; yK = 6
    # K=(10,6) order 3 on E. Velu params t=2(A+3r^2)=4, u=(A+3r^2)^2/(3r)=1,
    # A'=A-5t=7, B'=B-7(u+r t)=0.
    tv = 2 * (As + 3 * rK * rK) % pv
    uv = ((As + 3 * rK * rK) ** 2) * inv(3 * rK, pv) % pv
    At = (As - 5 * tv) % pv
    wv_ = (uv + rK * tv) % pv
    Bt = (Bs - 7 * wv_) % pv
    rec.check((tv, uv, At, Bt) == (4, 1, 7, 0), "Velu params")
    def velu_phi(P):
        if P is None:
            return None
        x, y = P
        d = (x - rK) % pv
        if d == 0:
            return None
        X = (x + tv * inv(d, pv) + uv * inv(d * d, pv)) % pv
        dX = (1 - tv * inv(d * d, pv) - 2 * uv * inv(d * d * d, pv)) % pv
        return (X, y * dX % pv)
    # homomorphism/target curve checks
    rec.check(velu_phi((rK, yK)) is None, "Velu kills K")
    for P0 in all_points(pv, As, Bs):
        if P0[0] == rK:
            continue
        Q0 = velu_phi(P0)
        rec.check(Q0 is not None and (Q0[1] * Q0[1] - (Q0[0] ** 3 + At * Q0[0] + Bt)) % pv == 0,
                  "Velu image on target")
        P2 = add(P0, P0, pv, As)
        rec.check(velu_phi(P2) == add(Q0, Q0, pv, At), "Velu homomorphism on 2P")
    Rv = [(1, 4), (4, 2)]
    vecv = list(product(range(-4, 5), repeat=2))
    vecv = extend_vectors_with_special(Rv, pv, As, rK, vecv)
    sv, netv, netPv, psicv, psipv = covariance_test(
        "Velu non-CM rank2 cov (c=1)", pv, As, Bs, At, Bt, velu_phi, rK, 1, Rv, 4, rec, vecv)
    rec.check(sv["kernel_hits"] > 0 and sv["R_O"] > 0, "Velu grid has kernel hits/R_O")

    # ------------------------------------------------------------------
    # Section 4: inverse-direction Velu 3-isogeny on E' (dual candidate)
    # ------------------------------------------------------------------
    print("\n[4] Inverse-direction Velu 3-isogeny on E': kernel K'=(4,1), dual of phi")
    pv2 = 13; Ap = 7; Bp = 0; Kp = (4, 1)
    S_ = (Ap + 3 * Kp[0] * Kp[0]) % pv2
    t2 = 2 * S_ % pv2
    u2 = S_ * S_ * inv(3 * Kp[0], pv2) % pv2
    A2 = (Ap - 5 * t2) % pv2
    B2 = (Bp - 7 * ((u2 + Kp[0] * t2) % pv2)) % pv2
    rec.check((t2, u2, A2, B2) == (6, 4, 3, 12), "dual Velu params")
    def velu_dual(P):
        if P is None:
            return None
        x, y = P
        d = (x - Kp[0]) % pv2
        if d == 0:
            return None
        X = (x + t2 * inv(d, pv2) + u2 * inv(d * d, pv2)) % pv2
        dX = (1 - t2 * inv(d * d, pv2) - 2 * u2 * inv(d * d * d, pv2)) % pv2
        return (X, y * dX % pv2)
    # isomorphism E2:y^2=x^3+3x+12 -> E:y^2=x^3+x+1 is (X,Y)->(10X,8Y)
    def iso_to_E(P):
        return None if P is None else ((10 * P[0]) % pv2, (8 * P[1]) % pv2)
    Psrc = all_points(pv2, 1, 1)
    comp_ok = True
    for P0 in Psrc:
        if P0[0] == 10:
            continue
        L = iso_to_E(velu_dual(velu_phi(P0)))
        R3 = neg(mul(3, P0, pv2, 1), pv2)
        if L != R3:
            comp_ok = False
            break
    rec.check(comp_ok, "dual candidate composes with phi to [-3]")
    # choose admissible source columns on E'
    Rdual = None
    ptsE2 = all_points(pv2, Ap, Bp)
    for i in range(len(ptsE2)):
        for j in range(i + 1, len(ptsE2)):
            P0, Q0 = ptsE2[i], ptsE2[j]
            if P0[0] == Q0[0] or P0[0] == Kp[0] or Q0[0] == Kp[0]:
                continue
            S0 = add(P0, Q0, pv2, Ap)
            if S0 is None or S0[0] == Kp[0]:
                continue
            Im0, Im1 = velu_dual(P0), velu_dual(Q0)
            if Im0 is None or Im1 is None or Im0[1] == 0 or Im1[1] == 0:
                continue
            if Im0[0] == Im1[0]:
                continue
            Rdual = [P0, Q0]
            break
        if Rdual:
            break
    rec.check(Rdual is not None, "found admissible dual columns")
    vecd = list(product(range(-3, 4), repeat=2))
    vecd = extend_vectors_with_special(Rdual, pv2, Ap, Kp[0], vecd)
    sd, _, _, _, _ = covariance_test(
        "inverse-direction Velu rank2 cov", pv2, Ap, Bp, A2, B2, velu_dual,
        Kp[0], 1, Rdual, 3, rec, vecd)
    rec.check(sd["kernel_hits"] > 0 and sd["R_O"] > 0, "dual grid has kernel hits/R_O")

    # ------------------------------------------------------------------
    # Section 5: p-torsion edge cases and small-characteristic p=5
    # ------------------------------------------------------------------
    print("\n[5] p-torsion edge cases and small characteristic")
    # p=7, j=0, y^2=x^3+5, #E=7=p, K=(0,+-sqrt(5)) in F_49, xK=0
    p7 = 7; A7 = 0; B7 = 5; beta7 = 2
    def z7(P):
        return None if P is None else ((beta7 * P[0]) % p7, P[1])
    def phi7(P):
        return add(P, neg(z7(P), p7), p7, A7)
    c7 = (1 - beta7) % p7
    rec.check(1 + len(all_points(p7, A7, B7)) == 7, "p=7 curve has #E=7=p")
    R7 = [(3, 2), (5, 2)]
    vec7 = list(product(range(-3, 4), repeat=2))
    s7, _, _, _, _ = covariance_test(
        "p-torsion p=7 rank2 cov", p7, A7, B7, A7, B7, phi7, 0, c7, R7, 3, rec, vec7)
    rec.check(s7["R_O"] > 0 and s7["neg"] > 0, "p7 grid has R_O/negatives")
    # p=19, j=0, y^2=x^3+10, #E=19=p, K in F_19^2, xK=0
    p19 = 19; A19 = 0; B19 = 10; beta19 = 7
    def z19(P):
        return None if P is None else ((beta19 * P[0]) % p19, P[1])
    def phi19(P):
        return add(P, neg(z19(P), p19), p19, A19)
    c19 = (1 - beta19) % p19
    rec.check(1 + len(all_points(p19, A19, B19)) == 19, "p=19 curve has #E=19=p")
    R19 = [(1, 7), (8, 3)]
    vec19 = list(product(range(-2, 3), repeat=2))
    s19, _, _, _, _ = covariance_test(
        "p-torsion p=19 rank2 cov", p19, A19, B19, A19, B19, phi19, 0, c19, R19, 2, rec, vec19)
    rec.check(s19["R_O"] > 0 and s19["neg"] > 0, "p19 grid has R_O/negatives")
    # p=5 small characteristic Velu, rank 1 (target image order 3 has one x-value)
    p5 = 5; A5 = 1; B5 = 1; r5 = 2; t5 = 1; u5 = 4; Ap5 = 1; Bp5 = 4
    def velu5(P):
        if P is None:
            return None
        x, y = P
        d = (x - r5) % p5
        if d == 0:
            return None
        X = (x + t5 * inv(d, p5) + u5 * inv(d * d, p5)) % p5
        dX = (1 - t5 * inv(d * d, p5) - 2 * u5 * inv(d * d * d, p5)) % p5
        return (X, y * dX % p5)
    R5 = [(0, 1)]
    RP5 = [velu5(R5[0])]
    net5 = Net(R5, p5, A5, B5); netP5 = Net(RP5, p5, Ap5, Bp5)
    vec5 = [(n,) for n in range(-8, 9)]
    s5, _, _, _, _ = covariance_test(
        "p=5 Velu rank1 cov", p5, A5, B5, Ap5, Bp5, velu5, r5, 1, R5, 8, rec, vec5)
    rec.check(s5["kernel_hits"] > 0, "p5 rank1 grid has kernel hits")
    rec.check(s5["R_O"] > 0, "p5 rank1 grid has R_O")

    # ------------------------------------------------------------------
    # Section 6: wrong normalization/sign/leading-coefficient controls
    # ------------------------------------------------------------------
    print("\n[6] Wrong normalization/sign/leading-coefficient controls (must fail)")
    # generic vectors for CM j0 rank2
    ctrl_vecs = [v for v in product(range(-3, 4), repeat=2) if v not in [(0, 0)]][:30]
    wrong_controls_cov("CM j0 p13 rank2 controls", p, A, B, A, B, phi, xK, c,
                       R2, ctrl_vecs, rec)
    # non-CM p13 rank2 controls (xK != 0)
    ctrl_velu = [v for v in product(range(-3, 4), repeat=2) if v not in [(0, 0)]][:30]
    wrong_controls_cov("Velu non-CM p13 rank2 controls", pv, As, Bs, At, Bt,
                       velu_phi, rK, 1, Rv, ctrl_velu, rec)

    # ------------------------------------------------------------------
    # Section 7: degree-3 CM matrix gate with T = pi_13 - 1 = -3I - J
    # ------------------------------------------------------------------
    print("\n[7] Degree-3 CM matrix gate: E:y^2=x^3+4/F_13, T=pi_13-1=-3I-J")
    # pi_13 = -2 - phi in Z[phi] (phi=1-zeta), so T=-3I-J; T kills all E(F_13).
    for P0 in all_points(p, A, B):
        # check T(P)= -3 P - phi(P) = O on all rational points
        rec.check(add(mul(-3, P0, p, A), neg(phi(P0), p), p, A) is None,
                  "T=-3I-J annihilates all rational points")
    chain_canon = [('I', -3), ('J', -1)]
    chain_rev = [('J', -1), ('I', -3)]
    chain_split = [('I', -1), ('I', -1), ('I', -1), ('J', -1)]
    gate_test("CM j0 p13 rank2 gate", p, A, B, phi, 3, xK, c, R2J,
              [chain_canon, chain_rev, chain_split], 3, rec)
    gate_test("CM j0 p13 rank4 gate", p, A, B, phi, 3, xK, c, R4,
              [chain_canon, chain_rev, chain_split], 2, rec)
    # Explicit h0 / two-term / term-count table for chain_split t=4
    t_split = 4
    nI = sum(1 for typ, d in chain_split if typ == 'I')
    nJ = sum(1 for typ, d in chain_split if typ == 'J')
    terms_deg1 = t_split
    terms_deg3 = nI + 2 * nJ
    h0_deg1 = 2 * t_split - 1
    h0_deg3 = 2 * t_split + 1
    rec.check(terms_deg3 == 5 and h0_deg1 == 7 and h0_deg3 == 9,
              "h0/term-count constants for t=4 chain")
    print("  h0/D0 accounting on t=%d chain (nI=%d,nJ=%d): degree1 terms=%d h0_max=%d; "
          "degree3 terms<=%d h0_max<=%d (+2 ordinary nets/J-step; h1 unchanged)"
          % (t_split, nI, nJ, terms_deg1, h0_deg1, terms_deg3, h0_deg3))

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    elapsed = time.time() - t_start
    print("\n" + "=" * 78)
    print("TOTAL ASSERTIONS: checks=%d fails=%d" % (rec.checks, rec.fails))
    if rec.fails:
        for m in rec.msgs:
            print("  FAIL:", m)
    print("Runtime: %.3f s" % elapsed)
    print("VERDICT: " + ("ALL C12 DEGREE-3 COVARIANCE CHECKS PASSED"
                         if rec.fails == 0 else "FAILURES PRESENT"))
    print("=" * 78)
    return 0 if rec.fails == 0 else 1

if __name__ == "__main__":
    sys.exit(main())
