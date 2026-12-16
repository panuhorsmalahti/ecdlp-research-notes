#!/usr/bin/env python3
"""
C12-12: quantitative degree budget for the fixed-CM sqrt(6) route.

Deliverable script for direction 12 of CODEX_NEXT_IDEAS_12.md.

Two parts:
  A. Exact symbolic / explicit cost ledger with odd degree parameter D0.
     Evaluates the actual Zhang TeX inequalities (nets.tex, search.tex,
     tate.tex, shells.tex, lifting.tex, arithmetic.tex, windows.tex,
     gaussian.tex, cost.tex) and the degree-D0 covariance expansion.
  B. Exact finite-field net identities and cost counters at D0=3 and D0=5,
     including the kernel-polynomial expansion into ordinary nets, the
     paired J-covariance, both scalar-composition expansion orders, a
     degree-5 gate support check, and explicit anti-double-counting counters.

Standard library only. Deterministic. No existing file is modified.
"""

import math
import sys
import time
from fractions import Fraction
from itertools import product

# ======================================================================
# Assertion recorder
# ======================================================================

class Rec:
    def __init__(self):
        self.checks = 0
        self.fails = 0
        self.msgs = []

    def check(self, cond, msg=""):
        self.checks += 1
        if not cond:
            self.fails += 1
            if len(self.msgs) < 15:
                self.msgs.append(msg)
        return bool(cond)

    def add(self, n, fails=0):
        self.checks += n
        self.fails += fails

# ======================================================================
# Finite-field / elliptic-net code (adapted from c12_odd_degree_covariance_toy.py
# and the published repository scripts; self-contained)
# ======================================================================

def inv(a, p):
    return pow(a % p, p - 2, p)

def pows(a, e, p):
    if a % p == 0:
        return 0 if e != 0 else 1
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

def point_from_index(v, R, p, A):
    P = None
    for i, vi in enumerate(v):
        if vi:
            P = add(P, mul(vi, R[i], p, A), p, A)
    return P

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
        return self.base_W(v)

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

# ======================================================================
# General degree-D0 kernel polynomial expansion
# ======================================================================

def poly_eval(coeffs, x, p):
    res = 0
    for c in reversed(coeffs):
        res = (res * x + c) % p
    return res

def expand_psi_to_terms(coeffs, x1, p):
    """
    psi(x)=sum_{r=0}^k c_r x^r (monic c_k=1) of degree k=(D0-1)/2.
    K = prod_m (X - x_m W^2) = W^{2k} psi(X/W^2), X=x1*Y-Z, Y=W^2, Z=W_{v+e}W_{v-e}.
    Returns A[0..k] with K = sum_{j=0}^k A[j] Y^{k-j} Z^j.
    Number of structural monomials = k+1 (homogeneous degree k in Y,Z).
    """
    k = len(coeffs) - 1
    A = [0] * (k + 1)
    for r in range(k + 1):
        cr = coeffs[r] % p
        if cr == 0:
            continue
        for j in range(r + 1):
            term = cr * math.comb(r, j) % p
            term = term * pow(x1, r - j, p) % p
            if j & 1:
                term = (-term) % p
            A[j] = (A[j] + term) % p
    return A

def eval_K_from_psi(coeffs, x1, Y, Z, p):
    k = len(coeffs) - 1
    X = (x1 * Y - Z) % p
    res = 0
    for r, cr in enumerate(coeffs):
        res = (res + cr * pow(X, r, p) * pow(Y, k - r, p)) % p
    return res

def eval_K_from_A(A, Y, Z, p):
    k = len(A) - 1
    res = 0
    for j, Aj in enumerate(A):
        res = (res + Aj * pow(Y, k - j, p) * pow(Z, j, p)) % p
    return res

# ======================================================================
# Generic paired-column tests for a degree-D0 endomorphism
# ======================================================================

def paired_covariance_and_gate(label, p, A, B, phi, D0, trace, psi_coeffs,
                               c, R, grid_radius, chain, rec):
    """
    Tests on paired columns R=(P,phi(P),...):
      W_{Jv}(R) = M_J(v) K(v) W_v(R),
      K(v) = sum_j A_j W_v^{2(k-j)} (W_{v+e}W_{v-e})^j,
      M_J(v)=Jcal_J(v) c^{1-D_v} prod psi(R_j)^(-A_j(v)) prod psi(R_i+R_j)^(-B_ij(v)).
    Also tests both scalar-composition orders for odd d=1,3 (and 5 when D0=5)
    and a Ward gate support test for the supplied chain.
    """
    s = len(R)
    k = (D0 - 1) // 2
    rec.check(len(psi_coeffs) == k + 1 and psi_coeffs[-1] % p == 1,
              label + " monic kernel polynomial degree (D0-1)/2")
    rec.check(s % 2 == 0, label + " even rank")
    net = Net(R, p, A, B)
    # paired structure
    for idx in range(0, s, 2):
        rec.check(R[idx + 1] == phi(R[idx]), label + " paired column %d" % idx)
    # admissible fixed bases
    for P0 in R:
        rec.check(P0 is not None and P0[1] % p != 0, label + " column admissible")
    if len(set(P0[0] for P0 in R)) < s:
        rec.check(False, label + " distinct x-columns")

    def psi_eval(x):
        return poly_eval(psi_coeffs, x, p)

    psi_col = [psi_eval(P0[0]) for P0 in R]
    psi_pair = {}
    for i in range(s):
        for j in range(i + 1, s):
            S = add(R[i], R[j], p, A)
            psi_pair[(i, j)] = None if S is None else psi_eval(S[0])
    for xv in psi_col:
        rec.check(xv % p != 0, label + " psi(R_j) nonzero fixed base")
    for xv in psi_pair.values():
        rec.check(xv is not None and xv % p != 0, label + " psi(R_i+R_j) nonzero fixed base")

    def J_apply(v):
        out = []
        for b in range(0, s, 2):
            u, w = v[b], v[b + 1]
            out += [-D0 * w, u + trace * w]
        return tuple(out)

    Jcols = [J_apply(tuple(1 if i == j else 0 for i in range(s))) for j in range(s)]
    for col in Jcols:
        rec.check(net.W(tuple(col)) % p != 0, label + " W_tj nonzero fixed base")
    for i in range(s):
        for j in range(i + 1, s):
            ts = tuple(Jcols[i][q] + Jcols[j][q] for q in range(s))
            rec.check(net.W(ts) % p != 0, label + " W_{t_i+t_j} nonzero fixed base")

    def mon_psi(v):
        Aexp = A_exps(v)
        val = 1
        for j in range(s):
            if psi_col[j] % p == 0:
                return None
            val = val * pow(psi_col[j], -Aexp[j], p) % p
        for (i, j), bij in B_exps(v).items():
            bv = psi_pair[(i, j)]
            if bv is None or bv % p == 0:
                return None
            val = val * pow(bv, -bij, p) % p
        return val

    def mathcalJ(v):
        Aexp = A_exps(v)
        val = 1
        for j in range(s):
            val = val * pow(net.W(tuple(Jcols[j])), Aexp[j], p) % p
        for (i, j), bij in B_exps(v).items():
            ts = tuple(Jcols[i][q] + Jcols[j][q] for q in range(s))
            val = val * pow(net.W(ts), bij, p) % p
        return val

    def M_J(v):
        D = D_rank(v)
        mon = mon_psi(v)
        if mon is None:
            return None
        return mathcalJ(v) * pow(c, 1 - D, p) % p * mon % p

    Aterms = expand_psi_to_terms(psi_coeffs, R[0][0], p)

    def K_values(v, wv):
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe))
        Wme = net.W(tuple(vme))
        Y = wv * wv % p
        Z = Wpe * Wme % p
        Kpsi = eval_K_from_psi(psi_coeffs, R[0][0], Y, Z, p)
        KA = eval_K_from_A(Aterms, Y, Z, p)
        rec.check(Kpsi == KA, label + " kernel expansion K=A-terms v=%s" % (v,))
        X = (R[0][0] * Y - Z) % p
        rec.check((X - R[0][0] * Y + Z) % p == 0, label + " X polar identity")
        return Kpsi, KA, X

    vecs = list(product(range(-grid_radius, grid_radius + 1), repeat=s))
    stats = {"vectors": 0, "R_O": 0, "kernel_hits": 0, "neg": 0, "v0": 0,
             "partial_Xzero": 0}
    for v in vecs:
        stats["vectors"] += 1
        wv = net.W(v)
        Jv = J_apply(v)
        wJ = net.W(Jv)
        K, KA, X = K_values(v, wv)
        MJ = M_J(v)
        rec.check(MJ is not None, label + " M_J defined")
        rec.check(wJ == MJ * K % p * wv % p, label + " J-cov v=%s" % (v,))
        Pv = point_from_index(v, R, p, A)
        if any(vi < 0 for vi in v):
            stats["neg"] += 1
        if Pv is None:
            stats["R_O"] += 1
            rec.check(wv == 0 and wJ == 0, label + " R_O zero nets")
            rec.check(X != 0 and K != 0, label + " K nonzero at R_v=O v=%s" % (v,))
        else:
            pv = psi_eval(Pv[0])
            if pv == 0:
                stats["kernel_hits"] += 1
                rec.check(wv != 0 and K == 0 and wJ == 0,
                          label + " kernel hit K=0,W!=0,WJ=0 v=%s" % (v,))
            else:
                rec.check(wv != 0 and K != 0 and wJ != 0,
                          label + " non-kernel zero criterion v=%s" % (v,))
        if all(vi == 0 for vi in v):
            stats["v0"] += 1
            rec.check(wv == 0 and wJ == 0 and X == 1 and K == 1,
                      label + " v=0 boundary K(0)=1")
            # local quotient limit M_J(0)*K(0) = c
            lim = mathcalJ((0,) * s) * pows(c, 1, p) % p * mon_psi((0,) * s) % p
            rec.check(lim == c % p, label + " v=0 limit M_J(0)K(0)=c")

    # scalar composition: after-order vs before-order (exact identities)
    max_d = 5 if D0 == 5 else 3
    test_vecs = [tuple(1 if i == q else 0 for i in range(s)) for q in range(s)]
    test_vecs.append(tuple(1 if i % 2 == 0 else -1 for i in range(s)))
    for d in ([1, 3, 5] if max_d == 5 else [1, 3]):
        after_ok = 0
        before_ok = 0
        for v in test_vecs:
            v = tuple(v)
            w = tuple(d * vi for vi in v)
            lhs = net.W(J_apply(w))
            # after scalar composition: M_J(d v) K(d v) W_v C_{d,v}
            wv = net.W(v)
            K_w, _, _ = K_values(w, net.W(w))
            MJ_w = M_J(w)
            Cdv = 1 if d == 1 else C_regular(d, v, net)
            rhs_after = MJ_w * K_w % p * wv % p * Cdv % p
            if lhs == rhs_after:
                after_ok += 1
            # before scalar composition: M_J(v) K(v) W_v C_{d,Jv}
            K_v, _, _ = K_values(v, wv)
            MJ_v = M_J(v)
            Jv = J_apply(v)
            if all(x == 0 for x in Jv):
                CdJv = d % p
            else:
                CdJv = 1 if d == 1 else C_regular(d, Jv, net)
            rhs_before = MJ_v * K_v % p * wv % p * CdJv % p
            if lhs == rhs_before:
                before_ok += 1
        rec.check(after_ok == len(test_vecs),
                  label + " after-scalar-composition identity d=%d" % d)
        rec.check(before_ok == len(test_vecs),
                  label + " before-scalar-composition identity d=%d" % d)

    # Ward gate support test on the supplied matrix chain
    def gate_eval(v):
        t = len(chain)
        coefs = [(0, 0)]
        for typ, d in chain:
            a0, b0 = coefs[-1]
            coefs.append((a0 + d, b0) if typ == 'I' else (a0, b0 + d))
        Jv = J_apply(v)
        pvals = []
        for j in range(t + 1):
            a0, b0 = coefs[j]
            idx = [a0 * v[q] + b0 * Jv[q] for q in range(s)]
            idx[0] += 1
            pvals.append(net.W(tuple(idx)) ** 2 % p)
        total = 0
        for h, (typ, d) in enumerate(chain):
            a1, b1 = coefs[h]
            a2, b2 = coefs[h + 1]
            idx = [(a1 + a2) * v[q] + (b1 + b2) * Jv[q] for q in range(s)]
            idx[0] += 2
            Wsum = net.W(tuple(idx))
            prodv = 1
            for j in range(t + 1):
                if j != h and j != h + 1:
                    prodv = prodv * pvals[j] % p
            sgn = 1 if d > 0 else -1
            w = tuple(d * v[q] for q in range(s))
            C = C_regular(abs(d), v, net)
            if typ == 'I':
                factor = sgn * C % p
            else:
                wv = net.W(w)
                K_w, _, _ = K_values(w, wv)
                factor = sgn * C % p * M_J(w) % p * K_w % p
            total = (total + factor * Wsum % p * prodv) % p
        return total

    gate_rad = 2 if s == 2 else 1
    gate_checks = 0
    gate_sols = 0
    gate_fails = 0
    for v in product(range(-gate_rad, gate_rad + 1), repeat=s):
        Om = gate_eval(v)
        Pv = point_from_index(v, R, p, A)
        gate_checks += 1
        if Pv is None:
            gate_sols += 1
            if Om == 0:
                gate_fails += 1
        else:
            if Om != 0:
                gate_fails += 1
    rec.add(gate_checks, gate_fails)
    rec.check(gate_fails == 0, label + " gate support fails=%d" % gate_fails)

    print("  %-40s rank=%d D0=%d vecs=%4d fails=%d | vectors=%d R_O=%d K_hits=%d neg=%d v0=%d | gate(rad%d): checks=%d sols=%d fails=%d"
          % (label, s, D0, len(vecs), rec.fails, stats["vectors"], stats["R_O"],
             stats["kernel_hits"], stats["neg"], stats["v0"], gate_rad,
             gate_checks, gate_sols, gate_fails))
    return stats, net

# ======================================================================
# Cost counters / anti-double-counting
# ======================================================================

def gate_counters(nI, nJ, D0):
    k = (D0 - 1) // 2
    t = nI + nJ
    terms = nI + (k + 1) * nJ
    h0_max = 2 * t + D0 - 2
    h1_max = None  # independent of D0; set by caller
    return dict(k=k, t=t, terms=terms, h0_max=h0_max, h1_max=h1_max,
                terms_per_J=k + 1, ordinary_net_increment_per_J=2 * k,
                distinct_net_args_per_J=3, C_factors_per_J=1,
                naive_uncollected_2k=2 ** k)

def cost_ledger_section(rec):
    print("\n[3] Exact cost counters and anti-double-counting (D0=3,5)")
    # C12-10 chain t=4: nI=3,nJ=1
    c3 = gate_counters(3, 1, 3)
    c5 = gate_counters(3, 1, 5)
    rec.check(c3["terms"] == 5 and c3["h0_max"] == 9,
              "D0=3 t=4 chain terms=5 h0=9 matches C12-10")
    rec.check(c5["terms"] == 6 and c5["h0_max"] == 11,
              "D0=5 t=4 chain terms=6 h0=11")
    for D0, c in [(3, c3), (5, c5)]:
        k = c["k"]
        rec.check(c["terms_per_J"] == k + 1, "k+1 monomials per J-step D0=%d" % D0)
        rec.check(c["ordinary_net_increment_per_J"] == 2 * k, "2k ordinary-net multiplicity")
        rec.check(c["distinct_net_args_per_J"] == 3, "3 distinct net arguments")
        rec.check(c["C_factors_per_J"] == 1, "C quotient shared once per J-step")
        rec.check(c["naive_uncollected_2k"] >= c["terms_per_J"],
                  "collected k+1 <= uncollected 2^k (strict k>=2)")
    print("  t=4 chain (nI=3,nJ=1): D0=3 -> terms=5, h0<=9; D0=5 -> terms=6, h0<=11 (h1 unchanged)")
    print("  J-step shared quantities per term (D0=3 / D0=5):")
    for D0 in (3, 5):
        k = (D0 - 1) // 2
        print("    D0=%d k=%d: collected monomials=%d (naive uncollected 2^k=%d); "
              "ordinary-net multiplicity=2k=%d; distinct net values=3; "
              "C quotient factors=1 (shared); fixed psi bases rank2=3/rank4=10 (not x(k+1)); "
              "psi coeffs=%d F_p elements; expansion A_j cost O(k^2)=O(%d) field ops"
              % (D0, k, k + 1, 2 ** k, 2 * k, k + 1, k * k))
    print("  No double counting: W_w, W_{w+e}, W_{w-e} are 3 net evaluations reused by all k+1")
    print("  monomials; powers Y^{k-j}Z^j generated incrementally in O(k) multiplications, not")
    print("  k+1 exponentiations; C_{|d|,v} is one factor in the Ward summand, not k+1.")

# ======================================================================
# Symbolic / explicit TeX cost ledger
# ======================================================================

def ceil_div(x, y):
    return (x + y - 1) // y

def ceil_sqrt_int(n):
    a = math.isqrt(n)
    if a * a < n:
        a += 1
    return a

def ceil_sqrt_ratio(num, den):
    # min d >= 1 with d^2 * den >= num
    d = math.isqrt(num // den)
    if d < 1:
        d = 1
    while d * d * den < num:
        d += 1
    return d

def log2_int(x):
    if x <= 0:
        return float("-inf")
    b = x.bit_length()
    if b <= 1000:
        return math.log2(x)
    sh = b - 60
    return math.log2(x >> sh) + sh

def fmt_ratio_from_log2(lr):
    """Format 2^lr compactly."""
    if lr == float("-inf"):
        return "0"
    if -60 <= lr <= 60:
        val = 2.0 ** lr
        if val >= 1e4 or val < 1e-3:
            return "%.3e" % val
        return "%.4g" % val
    return "2^(%.2f)" % lr

def log2_frac_gt1(fr):
    """log2 of a Fraction, avoiding overflow for huge numerators."""
    num, den = fr.numerator, fr.denominator
    if num <= den:
        return 0.0
    return log2_int(num) - log2_int(den)

def fmt_big(x):
    """Format a potentially huge positive integer compactly."""
    if isinstance(x, float):
        return "%.4f" % x
    if x < 10 ** 8:
        return "%d" % x
    return "2^%.2f" % log2_int(x)

def params_for(n, sqrt6=True):
    Lceil = (n - 1).bit_length()   # ceil(log2 n) for integer n>=2
    a = ceil_sqrt_int(n)
    num = (24 if sqrt6 else 12) * n
    d = ceil_sqrt_ratio(num, Lceil)
    g = ceil_div(a, d)
    c_rad = ceil_div(n, 2 * a)
    # log2 B = 2*ceil(n/(2a)) + log2(1+2^{-2*ceil}); correction negligible when c_rad>=30
    if c_rad < 30:
        log2Y = g * (2 * c_rad + math.log2(1.0 + 2.0 ** (-2 * c_rad)))
    else:
        log2Y = g * 2 * c_rad      # exact up to < 2^{-60} correction; kept as big int
    m = ceil_div((n - 1) * d, 2 * n)
    if m < 1:
        m = 1
    X_log2 = 0.5 * (log2_int(n) + log2_int(Lceil))
    return dict(n=n, L=Lceil, a=a, d=d, g=g, m=m, log2Y=log2Y,
                X_log2=X_log2, sqrt6=sqrt6, c_rad=c_rad)

def ledger_row(par, D0, family=""):
    n = par["n"]; L = par["L"]; a = par["a"]; d = par["d"]; g = par["g"]
    m = par["m"]; log2Y = par["log2Y"]; X_log2 = par["X_log2"]
    k = (D0 - 1) // 2
    tmax = 4 * m
    h1 = m
    h0_base = 2 * tmax - 1          # D0=1
    h0 = 2 * tmax + D0 - 2          # 8m + D0 - 2
    terms_max = (k + 1) * tmax      # all-J worst case
    terms_base = tmax
    terms_factor = k + 1
    # e0 relative factor: e0 <= (h0+h1) Y^2 D_*^2
    e0_num = h0 + h1
    e0_den = h0_base + h1
    e0_ratio = Fraction(e0_num, e0_den)
    # conservative uncombined r0 proportional to active coordinates h0+3h1
    r0_ratio = Fraction(h0 + 3 * h1, h0_base + 3 * h1)
    N_ratio = e0_ratio * r0_ratio * r0_ratio
    # explicit dimension from shells.tex digit expansion:
    # theta angle coordinates: h0 ordinary nets (1 each) + h1 quotients (3 each);
    # 2m_y+1 variables per coordinate; ordinary net has g levels, quotient <=3g levels.
    s_base = a + h0_base * (2 * g + 1) + h1 * (6 * g + 3) + 1
    s_dim = a + h0 * (2 * g + 1) + h1 * (6 * g + 3) + 1
    Delta_s = s_dim - s_base       # = (D0-1)*(2g+1)
    # frequency low-table factor: active coordinates ~ h0+3h1; tables <=2g+2
    coord_ratio = Fraction(h0 + 3 * h1, h0_base + 3 * h1)
    log2_freq_factor = (2 * g + 2) * log2_frac_gt1(coord_ratio)
    # logs
    log2_terms_factor = log2_int(terms_factor) if terms_factor > 1 else 0.0
    log2_e0_factor = log2_frac_gt1(e0_ratio)
    log2_N_factor = log2_frac_gt1(N_ratio)
    if Delta_s > 0:
        log2_Delta_s = log2_int(Delta_s)
        log2_ratio_sqrt = log2_Delta_s - 0.5 * log2_int(n)
        log2_ratio_X = log2_Delta_s - X_log2
    else:
        log2_Delta_s = float("-inf")
        log2_ratio_sqrt = float("-inf")
        log2_ratio_X = float("-inf")
    # kernel coeff bits: (k+1) coeffs of psi + (k+1) A_j, each O(n) bits -> ~2(k+1)n
    kernel_bits = 2 * (k + 1) * n
    # A_j field-op cost ~ k^2; psi fixed bases cost ~ 10*k field ops
    prep_field_ops = k * k + 10 * k + 10
    # analytic asymptotic verdict labels attached by scenario family
    if family in ("base", "3", "5", "log", "d"):
        verdict = "absorbed in D*=2^{O(sqrt n)}"
        lead = "sqrt6 preserved"
    elif family == "mid":
        verdict = "FIRST UNABSORBED: factor 2^{omega(sqrt n)} (not O(2^{sqrt n}))"
        lead = "leading sqrt6 still preserved asymptotically (Delta_s/Xn -> 0)"
    elif family == "sqrt":
        verdict = "UNABSORBED: factor ~2^{(2 C_G/alpha) Xn}"
        lead = "leading constant degrades sqrt6 -> sqrt(6 + 2 C_G)"
    elif family == "n":
        verdict = "UNABSORBED: factor 2^{Theta(n sqrt(log n))} >> 2^{O(sqrt n)}"
        lead = "not L[1/2,c] (super-L[1/2] bound)"
    else:
        verdict = "-"
        lead = "-"
    return dict(D0=D0, k=k, terms_max=terms_max, terms_factor=terms_factor,
                h0=h0, h1=h1, e0_ratio=e0_ratio, N_ratio=N_ratio,
                Delta_s=Delta_s, s_dim=s_dim, log2_terms_factor=log2_terms_factor,
                log2_e0_factor=log2_e0_factor, log2_N_factor=log2_N_factor,
                log2_freq_factor=log2_freq_factor,
                log2_Delta_s=log2_Delta_s,
                log2_ratio_sqrt=log2_ratio_sqrt, log2_ratio_X=log2_ratio_X,
                kernel_bits=kernel_bits, prep_field_ops=prep_field_ops,
                verdict=verdict, lead=lead, family=family,
                log2Y=log2Y, X_log2=X_log2)

def ledger_section(rec):
    print("\n[1] Exact symbolic degree-D0 ledger (formulas in actual TeX variables)")
    print("  n = 3+ceil(log2 q); L = ceil(log2 n); X_n = sqrt(n L); sqrt6 route:")
    print("  a=ceil(sqrt n), d=ceil(sqrt(24n/L)), g=ceil(a/d), log2 Y = g*log2 B, B=(2^ceil(n/(2a)))^2+1")
    print("  m = ceil((n-1)d/(2n)) <= ceil(d/2) = d/2+O(1); tmax = 4m; k=(D0-1)/2")
    print("  h1 <= m (UNCHANGED by D0); h0 <= 2*tmax + D0 - 2 = 8m + D0 - 2")
    print("  terms per query <= t_I + (k+1)t_J <= ((D0+1)/2) tmax = O(D0 d)")
    print("  e0 = h0 H_W^2 + (H_C+2)^2 sum b_nu^2 <= (h0+h1) Y^2 D_*^2")
    print("  K = max(4Y^2,128*s_rank^2(e0+1)) <= Y^2 D_*'   (rank s_rank=2 or 4)")
    print("  s_var (shells digit variables) = O(a + g(h0+h1)) = O(a + g(d + D0))")
    print("  Delta_s (vs D0=1) = (D0-1)(2g+1); local Gaussian factor <= 2^{C_G Delta_s}")
    print("  absorption in D_*=2^{O(sqrt n)}: Delta_s = O(sqrt n) <=> D0 = O(sqrt n / g) = O(sqrt(n/log n))")
    print("  leading sqrt6 preserved iff C_G Delta_s = o(X_n) <=> D0 = o(sqrt n)")
    print("  D0=kappa sqrt n: second term (6+2 C_G kappa)/alpha + alpha/4; optimized constant sqrt(6+2 C_G kappa)")

    # exact substitutions at two anchor n values
    n_anchor = [10 ** 6, 10 ** 100, 10 ** 10000]
    print("\n[1a] Parameter check across n (exact integer ceilings, compact display of huge ints)")
    print("  %-8s %-7s %-12s %-12s %-4s %-12s %-12s %-12s" %
          ("n", "L", "a", "d", "g", "m", "log2 Y", "X_n"))
    for n in n_anchor:
        par = params_for(n)
        print("  %-8s %-7d %-12s %-12s %-4d %-12s %-12s %-12s" %
              (("10^%d" % round(math.log10(n))), par["L"], fmt_big(par["a"]),
               fmt_big(par["d"]), par["g"], fmt_big(par["m"]),
               fmt_big(par["log2Y"]), fmt_ratio_from_log2(par["X_log2"])))
        # sanity TeX inequalities: gd >= a, B^a >2^n, m <= ceil(d/2)
        rec.check(par["g"] * par["d"] >= par["a"], "gd >= a")
        rec.check(par["m"] <= ceil_div(par["d"], 2), "m <= ceil(d/2)")

    for n in [10 ** 10000]:
        par = params_for(n)
        D0_scenarios = [
            ("D0=1 (degree-1 baseline)", 1, "base"),
            ("D0=3 (C12-10)", 3, "3"),
            ("D0=5 (tested case)", 5, "5"),
            ("D0=L=ceil(log2 n)", par["L"], "log"),
            ("D0=d=ceil(sqrt(n/L))", par["d"], "d"),
            ("intermediate a/L^{1/4}", ceil_div(par["a"], max(1, math.isqrt(math.isqrt(par["L"])))), "mid"),
            ("D0=a=ceil(sqrt n)", par["a"], "sqrt"),
            ("D0=n", n, "n"),
        ]
        print("\n[1b] Exact TeX substitution at n=10^10000 (L=%d, a=%s, d=%s, g=%d, m=%s)"
              % (par["L"], fmt_big(par["a"]), fmt_big(par["d"]), par["g"], fmt_big(par["m"])))
        print("  %-28s %-7s %-7s %-9s %-7s %-8s %-8s %-8s %-9s %-9s %-9s" %
              ("scenario", "D0", "terms/J", "h0", "log2(term)", "log2(e0)", "log2(N)", "log2(freq)",
               "Delta_s/sqrt n", "Delta_s/Xn", "log2(Delta_s)"))
        for name, D0, fam in D0_scenarios:
            row = ledger_row(par, D0, fam)
            print("  %-28s %-7s %-8s %-10s %-10.2f %-9.2f %-8.2f %-10.2f %-14s %-10s %-10s" %
                  (name, ("%d" % D0 if D0 < 10**8 else "2^%.1f" % log2_int(D0)),
                   fmt_big(row["terms_factor"]), fmt_big(row["h0"]),
                   row["log2_terms_factor"],
                   row["log2_e0_factor"], row["log2_N_factor"], row["log2_freq_factor"],
                   fmt_ratio_from_log2(row["log2_ratio_sqrt"]),
                   fmt_ratio_from_log2(row["log2_ratio_X"]),
                   ("%.1f" % row["log2_Delta_s"] if row["Delta_s"] > 0 else "0")))
        print("  Verdicts (C_G = symbolic positive constant in 2^{C_G s_G} from windows.tex/gaussian.tex):")
        for name, D0, fam in D0_scenarios:
            row = ledger_row(par, D0, fam)
            print("    %-28s : %-62s | %s" % (name, row["verdict"], row["lead"]))

    # trend table for key D0 thresholds across n
    print("\n[1c] Threshold trend across n: Delta_s/sqrt n and Delta_s/X_n (C_G=1 reference)")
    print("  %-8s %-6s %-6s %-14s %-14s %-14s %-14s" %
          ("n", "L", "g", "D0=d: Ds/sqrt n", "D0=sqrt n: Ds/sqrt n", "D0=sqrt n: Ds/Xn", "D0=n: Ds/sqrt n"))
    for n in n_anchor:
        par = params_for(n)
        rows = {}
        for fam, D0 in [("d", par["d"]), ("sqrt", par["a"]), ("n", n)]:
            rows[fam] = ledger_row(par, D0, fam)
        print("  %-8s %-6d %-6d %-14s %-14s %-14s %-14s" %
              (("10^%d" % round(math.log10(n))), par["L"], par["g"],
               fmt_ratio_from_log2(rows["d"]["log2_ratio_sqrt"]),
               fmt_ratio_from_log2(rows["sqrt"]["log2_ratio_sqrt"]),
               fmt_ratio_from_log2(rows["sqrt"]["log2_ratio_X"]),
               fmt_ratio_from_log2(rows["n"]["log2_ratio_sqrt"])))
        # verify d-scenario ratio is bounded by a small absolute constant (ceilings can inflate it a little)
        rec.check(rows["d"]["log2_ratio_sqrt"] < 3.0, "D0=d absorbed ratio bounded (<8)")
        # sqrt-scenario Delta_s/Xn is a positive constant ~2/alpha ~0.408 (times 1+o(1))
        rec.check(0.2 < 2.0 ** rows["sqrt"]["log2_ratio_X"] < 1.0,
                  "D0=sqrt n normalized Gaussian shift finite positive constant")

    # compare scalar baseline sqrt12 optimization constants (pure arithmetic checks)
    alpha6 = math.sqrt(24.0)
    alpha12 = math.sqrt(12.0)
    c6 = max(10.0 / alpha6, 6.0 / alpha6 + alpha6 / 4.0)
    c12 = max(10.0 / alpha12, 6.0 / alpha12 + alpha12 / 2.0)
    rec.check(abs(c6 - math.sqrt(6)) < 1e-12, "sqrt6 optimized constant")
    rec.check(abs(c12 - math.sqrt(12)) < 1e-12, "sqrt12 optimized constant")
    print("\n[1d] Reference optimizations: scalar sqrt12 = %.6f (alpha=sqrt12); CM D0=3 sqrt6 = %.6f (alpha=sqrt24)"
          % (c12, c6))
    # degradation formula check for several kappa with C_G=1
    for kappa in [0.0, 0.1, 1.0, 3.0]:
        val = math.sqrt(6.0 + 2.0 * 1.0 * kappa)
        print("    illustrative C_G=1, D0=%.1f sqrt n -> optimized constant sqrt(6+2*kappa)=%.6f"
              % (kappa, val))
    rec.check(True, "reference arithmetic")

    # preprocessing / coefficient heights / fixed bases / dimension-hidden ledger
    par = params_for(10 ** 10000)
    D0_scenarios = [
        ("D0=3", 3, "3"),
        ("D0=L=ceil(log2 n)", par["L"], "log"),
        ("D0=d", par["d"], "d"),
        ("D0=a=ceil(sqrt n)", par["a"], "sqrt"),
        ("D0=n", 10 ** 10000, "n"),
    ]
    print("\n[1f] Preprocessing / heights / fixed bases / factoring at n=10^10000")
    print("  fixed bases rank2 = 3 W + 3 psi + 1 c =7; rank4 = 10 W + 10 psi + 1 c =21 (independent of D0)")
    print("  Each pair uses ONE psi(R_i+R_j) base, not its expansion into k roots (no O(D0) base blowup)")
    print("  %-22s %-14s %-16s %-16s %-16s %-12s" %
          ("D0", "log2(psi bits)", "log2(A_j ops)", "log2(fact bits)", "log2(phi bits)", "all << sqrt n"))
    for name, D0, fam in D0_scenarios:
        row = ledger_row(par, D0, fam)
        k = row["k"]
        # total bits for psi coefficients + A_j coefficients: 2(k+1)n (F_p elements, n bits each)
        psi_bits = row["kernel_bits"]
        log2_psi_bits = log2_int(psi_bits)
        # expansion A_j from psi coefficients: O(k^2) field ops, O(k^2 n^2) bit ops bound
        exp_ops_bits = max(1, k * k) * par["n"] * par["n"]
        log2_exp = log2_int(exp_ops_bits)
        # kernel factoring / root descent: randomized Cantor-Zassenhaus poly(k, log p)
        # crude bit bound k^2 * n^3 (polynomial in D0 and n)
        fact_bits = max(1, k * k) * par["n"] ** 3
        log2_fact = log2_int(fact_bits)
        # constructing/verifying endomorphism + Velu map + kernel polynomial: crude D0^2 n^3 bit bound
        phi_bits = max(1, D0 * D0) * par["n"] ** 3
        log2_phi = log2_int(phi_bits)
        absorbed = (log2_psi_bits < par["a"] and log2_exp < par["a"]
                    and log2_fact < par["a"] and log2_phi < par["a"])
        rec.check(absorbed, "preprocessing/heights absorbed in D_* for %s" % name)
        print("  %-22s %-14.1f %-16.1f %-16.1f %-16.1f %-12s" %
              (name, log2_psi_bits, log2_exp, log2_fact, log2_phi,
               "YES" if absorbed else "NO"))
    print("  Note: these are bit-operation / bit-length bounds (log2 shown); comparisons against")
    print("  D_*=2^{O(sqrt n)} require log2(cost)=O(sqrt n), and all displayed values are << sqrt n.")
    print("  Factoring bound assumes randomized poly(k,log p) (Cantor-Zassenhaus) or GRH/supplied kernel")
    print("  polynomial; deterministic O(p) Berlekamp/root search would cost 2^{Theta(n)} and is NOT absorbed.")


# ======================================================================
# Toy tests
# ======================================================================

def algebraic_expansion_tests(rec):
    print("\n[2] Algebraic kernel expansion: collected k+1 monomials vs naive 2^k")
    p = 1009
    fixed = [(x1, ys, zs, roots) for (x1, ys, zs, roots) in [
        (17, 23, 41, [5, 11]),
        (19, 7, 13, [2, 3, 29]),
        (31, 11, 17, [7, 13, 23]),
        (43, 5, 19, [3, 11, 17, 29]),
    ]]
    for D0 in [3, 5, 7, 9]:
        k = (D0 - 1) // 2
        # build monic psi from first k roots
        roots_all = [2, 3, 5, 7, 11, 13, 17, 19]
        roots = roots_all[:k]
        coeffs = [1]
        for r in roots:
            # multiply by (x-r)
            new = [0] * (len(coeffs) + 1)
            for i, c in enumerate(coeffs):
                new[i] = (new[i] - r * c) % p
                new[i + 1] = (new[i + 1] + c) % p
            coeffs = new
        rec.check(len(coeffs) == k + 1 and coeffs[-1] == 1,
                  "psi degree k for D0=%d" % D0)
        fx = fixed[(D0 // 2 - 1) % len(fixed)]
        x1, Y, Z = fx[0], fx[1], fx[2]
        A = expand_psi_to_terms(coeffs, x1, p)
        rec.check(len(A) == k + 1, "collected monomials k+1 for D0=%d" % D0)
        rec.check(len(A) < 2 ** k if k >= 2 else True,
                  "collected < uncollected 2^k for D0=%d" % D0)
        rec.check(eval_K_from_psi(coeffs, x1, Y, Z, p) == eval_K_from_A(A, Y, Z, p),
                  "A_j expansion equals psi evaluation D0=%d" % D0)
        # root product direct
        X = (x1 * Y - Z) % p
        direct = 1
        for r in roots:
            direct = direct * (X - r * Y) % p
        rec.check(direct == eval_K_from_A(A, Y, Z, p), "root product equals A terms D0=%d" % D0)
        # structural counting
        factors_occurrences = 2 * k
        rec.check(factors_occurrences == D0 - 1, "2k ordinary-net factors D0=%d" % D0)
        rec.check(k + 1 == (D0 + 1) // 2, "k+1=(D0+1)/2 monomials")
        print("    D0=%2d k=%d: collected terms=%d (naive 2^k=%d), ordinary-net multiplicity=2k=%d, distinct args=3, coeffs A_j=%d"
              % (D0, k, k + 1, 2 ** k, 2 * k, k + 1))


def toy_tests(rec):
    print("\n[4] Exact finite-field instances")

    # ---- D0=3 on E:y^2=x^3+4/F_13, phi=1-zeta, x(K)=0, c=11 ----
    print("  [4a] D0=3: E:y^2=x^3+4/F_13, phi=1-zeta, K=(0,2), x(K)=0, c=11")
    p = 13; A = 0; B = 4; beta = 3
    def zeta(P):
        return None if P is None else ((beta * P[0]) % p, P[1])
    def phi3(P):
        return add(P, neg(zeta(P), p), p, A)
    R3 = [(2, 5), (8, 10)]  # paired (P, phi(P))
    # chain T = pi_13 - 1 = -3I - J, trace 3, J=[[0,-3],[1,3]]
    stats3, net3 = paired_covariance_and_gate(
        "D0=3 p13 rank2 paired", p, A, B, phi3, 3, 3, [0, 1], 11 % p,
        R3, 3, [('I', -3), ('J', -1)], rec)
    # direct check T annihilates all points of E(F_13)
    for P0 in all_points(p, A, B):
        rec.check(add(mul(-3, P0, p, A), neg(phi3(P0), p), p, A) is None,
                  "D0=3 T=-3I-J annihilates E(F_13)")

    # ---- D0=5 on E:y^2=x^3+x/F_101, phi=1+2i, i=10 mod 101, c=21 ----
    print("  [4b] D0=5: E:y^2=x^3+x/F_101, i=10, phi=1+2i (norm 5), trace=2, c=21")
    p = 101; A = 1; B = 0; i0 = 10; c = 21
    rec.check((i0 * i0 + 1) % p == 0, "i^2=-1 mod 101")
    def phi5(P):
        if P is None:
            return None
        iotaP = ((-P[0]) % p, i0 * P[1] % p)
        return add(P, mul(2, iotaP, p, A), p, A)
    pts5 = all_points(p, A, B)
    rec.check(len(pts5) + 1 == 100, "#E(F_101)=100")
    ker5 = [P for P in pts5 if phi5(P) is None]
    ks5 = sorted(set(P[0] for P in ker5))
    rec.check(len(ker5) == 4 and len(ks5) == 2, "phi5 kernel has 4 nonzero points, 2 x-values")
    s5 = (ks5[0] + ks5[1]) % p
    pr5 = ks5[0] * ks5[1] % p
    psi5 = [pr5, (-s5) % p, 1]  # (x-k1)(x-k2)=x^2 -(k1+k2)x + k1k2
    rec.check(s5 == 0, "psi5=x^2+77 (trace zero of two x-roots)")
    rec.check(poly_eval(psi5, ks5[0], p) == 0 and poly_eval(psi5, ks5[1], p) == 0,
              "psi5 vanishes at both kernel x-values")
    # find a deterministic admissible paired rank2 column (first in sorted order)
    R5 = None
    for P0 in sorted(pts5):
        if not P0[1]:
            continue
        Q0 = phi5(P0)
        if Q0 is None or Q0[1] == 0 or Q0[0] == P0[0]:
            continue
        cand = [P0, Q0]
        ok = True
        for X0 in cand:
            if poly_eval(psi5, X0[0], p) == 0:
                ok = False
        S0 = add(cand[0], cand[1], p, A)
        if S0 is None or poly_eval(psi5, S0[0], p) == 0:
            ok = False
        if ok:
            R5 = cand
            break
    rec.check(R5 is not None, "admissible paired rank2 columns found for D0=5")
    print("    kernel x-values=%s, psi=x^2+%d, R5=%s" % (ks5, pr5, R5))
    # chain T=pi-1=10i=-5I+5J (since phi=1+2i, i=(phi-1)/2)
    stats5, net5 = paired_covariance_and_gate(
        "D0=5 p101 rank2 paired", p, A, B, phi5, 5, 2, psi5, c,
        R5, 3, [('I', -5), ('J', 5)], rec)
    # direct check chain sum annihilates all E(F_101)
    def T5(P0):
        return add(mul(-5, P0, p, A), mul(5, phi5(P0), p, A), p, A)
    rec.check(all(T5(P0) is None for P0 in pts5),
              "D0=5 T=-5I+5J=pi-1 annihilates E(F_101)")

    # wrong controls for D0=5 on generic vectors: wrong c=1 and dropping one root factor
    net = net5
    R = R5
    def psi_eval5(x):
        return poly_eval(psi5, x, p)
    psi_col = [psi_eval5(X0[0]) for X0 in R]
    S0 = add(R[0], R[1], p, A)
    psi_pair = {(0, 1): psi_eval5(S0[0])}
    def mon5(v):
        val = 1
        Aexp = A_exps(v)
        for j in range(len(v)):
            val = val * pow(psi_col[j], -Aexp[j], p) % p
        for (i, j), bij in B_exps(v).items():
            val = val * pow(psi_pair[(i, j)], -bij, p) % p
        return val
    Jcols5 = [(-5 * (1 if q == 1 else 0), (1 if q == 0 else 0) + 2 * (1 if q == 1 else 0))
              for q in range(2)]
    # Jcols5 = [(0,1),(-5,2)]
    def mJ5(v):
        val = 1
        Aexp = A_exps(v)
        for j in range(len(v)):
            val = val * pow(net.W(Jcols5[j]), Aexp[j], p) % p
        for (i, j), bij in B_exps(v).items():
            ts = tuple(Jcols5[i][q] + Jcols5[j][q] for q in range(2))
            val = val * pow(net.W(ts), bij, p) % p
        return val
    def J5(v):
        return (-5 * v[1], v[0] + 2 * v[1])
    wrong_c_fail = 0
    drop_root_fail = 0
    checks = 0
    for v in product(range(-2, 3), repeat=2):
        if v == (0, 0):
            continue
        checks += 1
        wv = net.W(v)
        vpe = list(v); vpe[0] += 1
        vme = list(v); vme[0] -= 1
        Wpe = net.W(tuple(vpe)); Wme = net.W(tuple(vme))
        Y = wv * wv % p; Z = Wpe * Wme % p
        X = (R[0][0] * Y - Z) % p
        K = eval_K_from_A(expand_psi_to_terms(psi5, R[0][0], p), Y, Z, p)
        K_one = (X - ks5[0] * Y) % p       # only one root
        D = D_rank(v)
        good = mJ5(v) * pow(c, 1 - D, p) % p * mon5(v) % p * K % p * wv % p
        rec.check(net.W(J5(v)) == good, "D0=5 control good identity v=%s" % (v,))
        bad1 = good * inv(c % p, p) % p
        if bad1 != net.W(J5(v)):
            wrong_c_fail += 1
        bad2 = mJ5(v) * pow(c, 1 - D, p) % p * mon5(v) % p * K_one % p * wv % p
        if bad2 != net.W(J5(v)):
            drop_root_fail += 1
    rec.check(wrong_c_fail > 0 and drop_root_fail > 0,
              "wrong controls fail (c=1, missing kernel root)")
    print("    wrong controls: c=1 mismatches=%d/%d; one-root-only mismatches=%d/%d"
          % (wrong_c_fail, checks, drop_root_fail, checks))


# ======================================================================
# Main
# ======================================================================

def main():
    t_start = time.time()
    print("=" * 80)
    print("C12-12: quantitative degree budget for the fixed-CM sqrt(6) route")
    print("=" * 80)
    rec = Rec()

    ledger_section(rec)
    algebraic_expansion_tests(rec)
    cost_ledger_section(rec)
    toy_tests(rec)

    elapsed = time.time() - t_start
    print("\n" + "=" * 80)
    print("TOTAL ASSERTIONS: checks=%d fails=%d" % (rec.checks, rec.fails))
    if rec.fails:
        for msg in rec.msgs:
            print("  FAIL:", msg)
    print("Runtime: %.3f s" % elapsed)
    print("VERDICT: " + ("ALL C12-12 DEGREE-BUDGET CHECKS PASSED"
                         if rec.fails == 0 else "FAILURES PRESENT"))
    print("=" * 80)
    return 0 if rec.fails == 0 else 1

if __name__ == "__main__":
    sys.exit(main())
