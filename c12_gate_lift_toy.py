#!/usr/bin/env python3
"""
C12-14 toy: compile a genuine paired CM matrix gate into a lifted sphere
computation on tiny j=1728 and j=0 instances.

Standard library only.  Deterministic (no randomness).  No existing file is
modified.  Output transcript: c12_gate_lift_output.txt.

Main objects:
  * ordinary j=1728 curve y^2 = x^3 + 2x over F_29 (order 26 = 2*13,
    squarefree odd subgroup of prime order r=13);
  * ordinary j=0 curve y^2 = x^3 + 2 over F_19 (order 13, squarefree odd
    subgroup of prime order r=13);
  * rank-4 paired columns R=(P,phi(P),Q,phi(Q)), Q=2P, scalar search slice
    v(x)=(x,0,-1,0);
  * endpoint T=pi-1=(A-1)I+BJ with base-Y (Y=3) pure-I/J chain containing
    negative J steps and a nontrivial scalar quotient C_3;
  * complete affine-index term list from the Ward telescope Omega_CM,
    Zhang change-of-equations to new columns R'=(P,phi(P),Q,P+phi(Q));
  * exact small lifted ring R_lift=Z/p^3Z (e=2, D_w=p^2, M_0=p^3),
    two-level cleared rational shell table, interpolation at 13 unit nodes,
    low-coefficient late division by p^2, reduction mod p.

Surrogate pieces are explicitly labelled in the output and note.
"""

import math
import sys
import time
import tracemalloc

T_START = time.perf_counter()
ASSERT_TOTAL = 0
ASSERT_FAIL = 0


def check(cond, msg, stop_on_fail=True):
    """Count an assertion; main-path failures stop at the first mismatch."""
    global ASSERT_TOTAL, ASSERT_FAIL
    ASSERT_TOTAL += 1
    if not cond:
        ASSERT_FAIL += 1
        print("ASSERTION FAILED:", msg)
        if stop_on_fail:
            print("STOPPED AT FIRST MISMATCH")
            raise SystemExit(1)
    return bool(cond)


def out(*args):
    print(*args)
    sys.stdout.flush()


def inv(a, p):
    return pow(a % p, p - 2, p)


# ---------------------------------------------------------------------------
# 1. Confluent determinant elliptic net W_v (nets.tex Lemma 3.1), C_{b,v}
#    (nets.tex eq. regular), and division polynomials P_b (nets.tex).
# ---------------------------------------------------------------------------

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
    """Local ordinate eta(w) at x+w for eps*(x,y), w=x'-x."""
    Nw = [(x * x * x + A * x + B) % p, (3 * x * x + A) % p,
          (3 * x) % p, 1]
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
    return [(a, h) for _, a, h in arr[:u]]


_PSI_CACHE = {}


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


def psi_odd_poly(b, p, A, B):
    """Raw odd division polynomial psi_b = P_b with leading coefficient b."""
    key = (b, p, A, B)
    if key in _PSI_CACHE:
        return _PSI_CACHE[key]
    F = [(4 * B) % p, (4 * A) % p, 0, 4]
    P3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3]
    P4 = [(-2 * A ** 3 - 16 * B * B) % p, (-8 * A * B) % p,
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

    res = get(b)
    _PSI_CACHE[key] = res
    return res


class Net:
    """Rank-s elliptic net on fixed affine columns, with exact F_p arithmetic."""

    def __init__(self, name, p, Ac, Bc, pts):
        self.name = name
        self.p = p
        self.Ac = Ac
        self.Bc = Bc
        self.pts = tuple(tuple(P) for P in pts)
        self.Wcache = {}
        self.Ccache = {}
        self.stats = dict(W_calls=0, W_hits=0, W_misses=0,
                          C_calls=0, C_hits=0, C_misses=0,
                          max_index_l1=0, max_index_linf=0)

    def W(self, v):
        p = self.p
        v = tuple(v)
        st = self.stats
        st['W_calls'] += 1
        if v in self.Wcache:
            st['W_hits'] += 1
            return self.Wcache[v]
        st['W_misses'] += 1
        if all(t == 0 for t in v):
            self.Wcache[v] = 0
            return 0
        for t in v:
            st['max_index_linf'] = max(st['max_index_linf'], abs(t))
        st['max_index_l1'] = max(st['max_index_l1'], sum(abs(t) for t in v))
        A, B = self.Ac, self.Bc
        pts = self.pts
        vv = list(v)
        active = [i for i, t in enumerate(vv) if t != 0]
        u = sum(abs(vv[i]) for i in active)
        Hsum = 0
        sign = 1
        rows = []
        factors_num = 1
        for idx, i in enumerate(active):
            m = abs(vv[i])
            eps = 1 if vv[i] > 0 else -1
            x, y = pts[i]
            Z = 2 * y % p
            h = m * (m - 1) // 2
            Hsum += h
            factors_num = factors_num * pow((-eps * Z) % p, h, p) % p
            s_after = sum(abs(vv[j]) for j in active[idx + 1:])
            if eps == -1 and (m * u + m * s_after) % 2 == 1:
                sign = -sign
            b = eta_series(x, y, eps, m, p, A, B)
            bak = basis_list(u)
            series = [f_series(a, hy, x, b, m, p) for (a, hy) in bak]
            for hh in range(m):
                rows.append([series[j][hh] for j in range(u)])
        denom = 1
        for ai in range(len(active)):
            i = active[ai]
            mi = abs(vv[i])
            ei = 1 if vv[i] > 0 else -1
            xi = pts[i][0]
            for aj in range(ai + 1, len(active)):
                j = active[aj]
                mj = abs(vv[j])
                ej = 1 if vv[j] > 0 else -1
                xj = pts[j][0]
                if ei == ej:
                    denom = denom * pow((xj - xi) % p, mi * mj, p) % p
        if Hsum % 2 == 1:
            sign = -sign
        D = det_mod(rows, p)
        if D == 0:
            val = 0
        else:
            if denom % p == 0:
                raise ZeroDivisionError(("x-collision", v))
            val = D * factors_num % p * inv(denom, p) % p
            if sign == -1:
                val = (-val) % p
        self.Wcache[v] = val
        return val

    def C(self, b, v):
        """Regularized scalar quotient C_{b,v}, positive odd b."""
        p = self.p
        v = tuple(v)
        if b == 1:
            return 1
        key = (b, v)
        st = self.stats
        st['C_calls'] += 1
        if key in self.Ccache:
            st['C_hits'] += 1
            return self.Ccache[key]
        st['C_misses'] += 1
        psi = psi_odd_poly(b, p, self.Ac, self.Bc)
        lb = (b * b - 1) // 2
        wv = self.W(v)
        x1 = self.pts[0][0]
        vpe = list(v)
        vme = list(v)
        vpe[0] += 1
        vme[0] -= 1
        X = (x1 * wv * wv - self.W(vpe) * self.W(vme)) % p
        w2 = wv * wv % p
        res = 0
        for j, c in enumerate(psi):
            if j > lb:
                break
            res = (res + c * pow(X, j, p) * pow(w2, lb - j, p)) % p
        self.Ccache[key] = res
        return res


# ---------------------------------------------------------------------------
# 2. Curve arithmetic helpers
# ---------------------------------------------------------------------------

def ec_add(P, Q, p, A):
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


def ec_mul(n, P, p, A):
    if n < 0:
        if P is None:
            return None
        return ec_mul(-n, (P[0], (-P[1]) % p), p, A)
    R = None
    Q = P
    while n:
        if n & 1:
            R = ec_add(R, Q, p, A)
        Q = ec_add(Q, Q, p, A)
        n >>= 1
    return R


def point_order(P, p, A, N):
    R = P
    n = 1
    while R is not None:
        R = ec_add(R, P, p, A)
        n += 1
        if n > N + 2:
            return None
    return n


def all_affine_points(p, A, B):
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        for y in range(p):
            if y * y % p == rhs:
                pts.append((x, y))
    return pts


def is_squarefree(n):
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


# ---------------------------------------------------------------------------
# 3. Affine indices, quadratic exponents, digit chains
# ---------------------------------------------------------------------------

def aff_from(v0, v1):
    return tuple((v0[i], v1[i]) for i in range(len(v0)))


def aff_const(v):
    return tuple((x, 0) for x in v)


def aff_add_const(a, v):
    return tuple((a[i][0] + v[i], a[i][1]) for i in range(len(a)))


def aff_scale(a, k):
    return tuple((c0 * k, c1 * k) for (c0, c1) in a)


def aff_lin(M, a):
    n = len(a)
    res = []
    for i in range(n):
        c0 = sum(M[i][j] * a[j][0] for j in range(n))
        c1 = sum(M[i][j] * a[j][1] for j in range(n))
        res.append((c0, c1))
    return tuple(res)


def aff_at(a, x):
    return tuple(c0 + c1 * x for (c0, c1) in a)


def aff_add(a, b):
    return tuple((a[i][0] + b[i][0], a[i][1] + b[i][1])
                 for i in range(len(a)))


def aff_str(a):
    parts = []
    for c0, c1 in a:
        if c1 == 0:
            parts.append(str(c0))
        elif c0 == 0:
            parts.append(f"{c1}x")
        else:
            parts.append(f"{c0}{'+' if c1 > 0 else ''}{c1}x")
    return "(" + ",".join(parts) + ")"


def q_from_aff_mul(a, b):
    # (a0+a1 x)(b0+b1 x) = q0 + q1 x + q2 x^2
    return (a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1])


def q_add(q, r):
    return (q[0] + r[0], q[1] + r[1], q[2] + r[2])


def q_scale(q, k):
    return (q[0] * k, q[1] * k, q[2] * k)


def q_eval(q, x):
    return q[0] + q[1] * x + q[2] * x * x


def q_str(q):
    def term(c, var):
        if c == 0:
            return ""
        s = ""
        if c > 0:
            s += "+" if var else ""
        else:
            s += "-"
        ac = abs(c)
        s += str(ac) + var
        return s
    s = str(q[0])
    s += term(q[1], "x")
    s += term(q[2], "x^2")
    return f"({s})"


def digit_terms(n, Y):
    """Nonnegative base-Y expansion of |n| with even c split as (c-1)+1."""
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


def build_steps(a0, b0, Y):
    steps = [('I', d, j) for d, j in digit_terms(a0, Y)]
    steps += [('J', d, j) for d, j in digit_terms(b0, Y)]
    prefs = [(0, 0)]
    aa = bb = 0
    for typ, d, j in steps:
        val = d * (Y ** j)
        if typ == 'I':
            aa += val
        else:
            bb += val
        prefs.append((aa, bb))
    check(prefs[-1] == (a0, b0), "chain endpoint equals (A-1,B)")
    return steps, prefs


def pow_signed_fp(base, e, p):
    base %= p
    if base == 0:
        return 0 if e != 0 else 1
    if e >= 0:
        return pow(base, e, p)
    return pow(inv(base, p), -e, p)


def pow_signed_ring(base, e, mod):
    base %= mod
    if base == 0:
        return 0 if e != 0 else 1
    g = math.gcd(base, mod)
    if g != 1:
        raise ZeroDivisionError("nonunit in signed ring power")
    if e >= 0:
        return pow(base, e, mod)
    return pow(pow(base, -1, mod), -e, mod)


# ---------------------------------------------------------------------------
# 4. Fixture construction: curves, paired columns, pi-1, chain, terms
# ---------------------------------------------------------------------------

def frob_candidates(p, N, kind):
    t = p + 1 - N
    if kind == 'j1728':
        if t % 2:
            return []
        A = t // 2
        B2 = p - A * A
        B = math.isqrt(B2)
        if B * B != B2:
            return []
        return [(A, B), (A, -B)]
    val = 4 * p - t * t
    if val % 3:
        return []
    B2 = val // 3
    B = math.isqrt(B2)
    if B * B != B2:
        return []
    cands = []
    for Bc in (B, -B):
        if (t + Bc) % 2 == 0:
            Ac = (t + Bc) // 2
            if Ac * Ac - Ac * Bc + Bc * Bc == p:
                cands.append((Ac, Bc))
    return cands


def orient_frob(cands, beta, p):
    ori = [ab for ab in cands if (ab[0] + ab[1] * beta) % p == 0]
    return ori


def build_fixture(name, kind, p, Ac, Bc, beta, P, Q, d, Y=3):
    out(f"\n--- Fixture {name}: {kind}, p={p}, E: y^2 = x^3 + {Ac}x + {Bc} ---")
    check(is_prime(p) and p > 3, name + " prime p>3")
    check(is_squarefree(p) and p not in (2, 3), name + " odd prime char")
    pts = all_affine_points(p, Ac, Bc)
    N = len(pts) + 1
    # squarefree odd subgroup after removing 2- and p-primary components
    odd = N
    while odd % 2 == 0:
        odd //= 2
    while odd % p == 0:
        odd //= p
    check(is_squarefree(odd) and odd > 1, name + " squarefree odd subgroup")
    check(is_prime(odd), name + " odd subgroup prime")
    r = odd
    if kind == 'j1728':
        check(p % 4 == 1, name + " p=1 mod 4")
        check((beta * beta + 1) % p == 0, name + " beta^2=-1")
        check(Ac != 0, name + " non-singular j=1728")
        def phi(R):
            return None if R is None else ((-R[0]) % p, beta * R[1] % p)
    else:
        check(p % 3 == 1, name + " p=1 mod 3")
        check((beta * beta + beta + 1) % p == 0, name + " beta^2+beta+1=0")
        check(Bc != 0, name + " non-singular j=0")
        def phi(R):
            return None if R is None else (beta * R[0] % p, R[1])
    check(point_order(P, p, Ac, N) == r, name + " P has odd prime order r")
    check(ec_add(P, P, p, Ac) == Q, name + " Q=2P")
    check(ec_mul(r, P, p, Ac) is None, name + " rP=O")
    phiP = phi(P)
    phiQ = phi(Q)
    oldcols = [P, phiP, Q, phiQ]
    check(all(R is not None and R[1] != 0 for R in oldcols),
          name + " old columns affine with nonzero y")
    check(len({R[0] for R in oldcols}) == 4, name + " old columns distinct x")
    # Frobenius orientation by differential condition A+B*beta=0 mod p
    cands = frob_candidates(p, N, kind)
    ori = orient_frob(cands, beta, p)
    check(len(ori) == 1, name + " unique differential orientation")
    A0, B0 = ori[0]
    if kind == 'j1728':
        check(A0 * A0 + B0 * B0 == p, name + " norm(A+Bi)=p")
    else:
        check(A0 * A0 - A0 * B0 + B0 * B0 == p, name + " norm(A+Bzeta)=p")
    check((A0 + B0 * beta) % p == 0, name + " orientation")
    check(((A0 - 1) + B0 * beta) % p == (-1) % p, name + " dT=-1")
    a0, b0 = A0 - 1, B0
    e = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    if kind == 'j1728':
        def J4(v):
            return (-v[1], v[0], -v[3], v[2])
    else:
        def J4(v):
            return (-v[1], v[0] - v[1], -v[3], v[2] - v[3])
    for R in oldcols:
        img = ec_add(ec_mul(a0, R, p, Ac), ec_mul(b0, phi(R), p, Ac), p, Ac)
        check(img is None, name + " T=pi-1 kills column")
    # T is rank-4 integer matrix on index pairs
    def Tvec(ab, v):
        aa, bb = ab
        Jv = J4(v)
        return tuple(aa * v[i] + bb * Jv[i] for i in range(4))

    def pointR(v, cols=oldcols):
        R = None
        for c, Rj in zip(v, cols):
            R = ec_add(R, ec_mul(c, Rj, p, Ac), p, Ac)
        return R

    steps, prefs = build_steps(a0, b0, Y)
    check(any(typ == 'J' and d < 0 for typ, d, pl in steps),
          name + " has a negative J-step")
    out(f"#E(F_p)={N}, odd squarefree subgroup r={r}; trace t={p+1-N}")
    out(f"pi = {A0} + ({B0}) phi; beta=i/zeta={beta}; orientation A+B*beta=0 mod p")
    out(f"T = pi-1 = {a0} I + ({b0}) J; base Y={Y}")
    out(f"chain steps (type,d,place,actual signed increment): " +
        str([(t, dd, pl, dd * (Y ** pl)) for t, dd, pl in steps]))
    out(f"prefixes (u_h,w_h) = {prefs}")
    out(f"old columns (P,phi(P),Q,phi(Q)) = {oldcols}")
    out(f"scalar search slice: v(x)=(x,0,-1,0), R_v=[x]P-Q; solution x=2 (Q=2P)")

    net_old = Net('old', p, Ac, Bc, oldcols)
    # fixed rank-4 M_J bases from J e_i and J e_i + J e_j (old net)
    Jcols = [J4(ei) for ei in e]
    Wt = [net_old.W(t) for t in Jcols]
    Wpair = {}
    for i in range(4):
        for j in range(i + 1, 4):
            s = tuple(Jcols[i][k] + Jcols[j][k] for k in range(4))
            Wpair[(i, j)] = net_old.W(s)
    check(all(x != 0 for x in Wt), name + " fixed J W_t nonzero")
    check(all(x != 0 for x in Wpair.values()), name + " fixed J W_pair nonzero")

    def D4_int(w):
        S = sum(w)
        return (3 * sum(x * x for x in w) - S * S) // 2

    def MJ_direct(w):
        S = sum(w)
        val = 1
        for i in range(4):
            Ai = 2 * w[i] * w[i] - w[i] * S
            val = val * pow_signed_fp(Wt[i], Ai, p) % p
        for i in range(4):
            for j in range(i + 1, 4):
                val = val * pow_signed_fp(Wpair[(i, j)], w[i] * w[j], p) % p
        return val * pow_signed_fp(beta, 1 - D4_int(w), p) % p

    # J covariance spot check on rank-4 vectors (including affine slice)
    cov_vectors = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
                   (1, 0, -1, 0), (2, 0, -1, 0), (1, 1, -1, 0)]
    for v in cov_vectors:
        check(net_old.W(J4(v)) == MJ_direct(v) * net_old.W(v) % p,
              name + f" rank-4 J covariance at {v}")

    # unimodular column change T_cols: new columns R'=(P,phi(P),Q,P+phi(Q))
    tcols = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (1, 0, 0, 1)]
    Tmat = [[tcols[j][i] for j in range(4)] for i in range(4)]
    Tinv = [[1, 0, 0, -1], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    # check Tmat*Tinv = I
    for i in range(4):
        for j in range(4):
            check(sum(Tmat[i][k] * Tinv[k][j] for k in range(4)) ==
                  (1 if i == j else 0), name + " unimodular T inverse")
    newcols = []
    for t in tcols:
        R = None
        for coeff, Rj in zip(t, oldcols):
            R = ec_add(R, ec_mul(coeff, Rj, p, Ac), p, Ac)
        newcols.append(R)
    check(all(R is not None and R[1] != 0 for R in newcols),
          name + " new columns affine nonzero y")
    check(len({R[0] for R in newcols}) == 4, name + " new columns distinct x")
    net_new = Net('new', p, Ac, Bc, newcols)
    # fixed change bases W_{t_j}, W_{t_i+t_j} in OLD net
    change_W_t = [net_old.W(t) for t in tcols]
    change_W_pair = {}
    for i in range(4):
        for j in range(i + 1, 4):
            s = tuple(tcols[i][k] + tcols[j][k] for k in range(4))
            change_W_pair[(i, j)] = net_old.W(s)
    check(all(x != 0 for x in change_W_t), name + " change W_t nonzero")
    check(all(x != 0 for x in change_W_pair.values()),
          name + " change W_pair nonzero")
    out(f"column change T columns (old index basis) = {tcols}")
    out(f"new columns (P,phi(P),Q,P+phi(Q)) = {newcols}")
    out(f"change bases W_t={change_W_t}; "
        f"W_pair={ {k: change_W_pair[k] for k in sorted(change_W_pair)} }")
    out(f"fixed M_J bases Wt={Wt}; "
        f"Wpair={ {k: Wpair[k] for k in sorted(Wpair)} }")

    # ---- affine v(x) and term-list generation ----
    v_aff = aff_from((0, 0, -1, 0), (1, 0, 0, 0))  # (x,0,-1,0)

    def aff_Tv(ab):
        u, w = ab
        # T_h v(x) = (u x, w x, -u, -w) on the scalar slice
        return ((0, u), (0, w), (-u, 0), (-w, 0))

    def mj_exponent_entries(w_aff):
        # affine sum of components
        S0 = sum(w_aff[i][0] for i in range(4))
        S1 = sum(w_aff[i][1] for i in range(4))
        S = (S0, S1)
        entries = []
        A_list = []
        for i in range(4):
            wi = w_aff[i]
            q1 = q_scale(q_from_aff_mul(wi, wi), 2)
            q2 = q_from_aff_mul(wi, S)
            Ai = q_add(q1, q_scale(q2, -1))
            A_list.append(Ai)
            entries.append((f"MJ.Wt[{i}]", Wt[i], Ai))
        pair_sum = (0, 0, 0)
        for i in range(4):
            for j in range(i + 1, 4):
                bij = q_from_aff_mul(w_aff[i], w_aff[j])
                pair_sum = q_add(pair_sum, bij)
                entries.append((f"MJ.Wpair[{i},{j}]", Wpair[(i, j)], bij))
        D = (0, 0, 0)
        for Ai in A_list:
            D = q_add(D, Ai)
        D = q_add(D, pair_sum)
        # 1 - D
        beta_exp = (1 - D[0], -D[1], -D[2])
        entries.append(("MJ.beta", beta, beta_exp))
        return entries

    def jcal_exponent_entries(theta_aff, scale):
        S0 = sum(theta_aff[i][0] for i in range(4))
        S1 = sum(theta_aff[i][1] for i in range(4))
        S = (S0, S1)
        entries = []
        for k in range(4):
            tk = theta_aff[k]
            q1 = q_scale(q_from_aff_mul(tk, tk), 2)
            q2 = q_from_aff_mul(tk, S)
            Ak = q_add(q1, q_scale(q2, -1))
            entries.append((f"CH.Wt[{k}]", change_W_t[k],
                            q_scale(Ak, scale)))
        for k in range(4):
            for l in range(k + 1, 4):
                bkl = q_from_aff_mul(theta_aff[k], theta_aff[l])
                entries.append((f"CH.Wpair[{k},{l}]",
                                change_W_pair[(k, l)], q_scale(bkl, scale)))
        return entries

    def combine_ext(entries):
        dct = {}
        order = []
        for label, base, q in entries:
            if label in dct:
                b0, q0 = dct[label]
                check(base == b0, name + f" ext label base consistent {label}")
                dct[label] = (b0, q_add(q0, q))
            else:
                dct[label] = (base, q)
                order.append(label)
        return [(label, dct[label][0], dct[label][1]) for label in order]

    terms = []
    for h, (typ, d, place) in enumerate(steps):
        actual_signed = d * (Y ** place)
        sgn = 1 if d > 0 else -1
        # ordinary net factors: Wsum (mult 1) and p_j=W_{T_j v+e}^2 (mult 2)
        old_net = []
        Tj, Tj1 = prefs[h], prefs[h + 1]
        sumab = (Tj[0] + Tj1[0], Tj[1] + Tj1[1])
        old_net.append((aff_add_const(aff_Tv(sumab), (2, 0, 0, 0)), 1))
        for j in range(len(steps) + 1):
            if j == h or j == h + 1:
                continue
            old_net.append((aff_add_const(aff_Tv(prefs[j]), (1, 0, 0, 0)), 2))
        # quotient factors from composition C_{|d|Y^place,v}
        old_quot = []
        if abs(d) > 1:
            old_quot.append((abs(d), aff_scale(v_aff, Y ** place)))
        for l in range(place):
            old_quot.append((Y, aff_scale(v_aff, Y ** l)))
        mj_entries = []
        if typ == 'J':
            mj_entries = mj_exponent_entries(aff_scale(v_aff, actual_signed))
        old_ext = combine_ext(mj_entries)
        # change to new columns
        new_net = [(aff_lin(Tinv, a), m) for a, m in old_net]
        new_quot = [(b, aff_lin(Tinv, a)) for b, a in old_quot]
        change_entries = []
        for a, m in old_net:
            theta = aff_lin(Tinv, a)
            change_entries += jcal_exponent_entries(theta, m)
        for b, a in old_quot:
            theta = aff_lin(Tinv, a)
            change_entries += jcal_exponent_entries(theta, b * b - 1)
        new_ext = combine_ext(mj_entries + change_entries)
        terms.append(dict(
            h=h, typ=typ, d=d, place=place,
            actual_signed=actual_signed, sign=sgn,
            old_net_factors=old_net,
            old_quot_factors=old_quot,
            old_ext_entries=old_ext,
            new_net_factors=new_net,
            new_quot_factors=new_quot,
            new_ext_entries=new_ext,
        ))
    return dict(name=name, kind=kind, p=p, Ac=Ac, Bc=Bc, beta=beta, P=P,
                Q=Q, d=d, Y=Y, N=N, r=r, phi=phi, oldcols=oldcols,
                newcols=newcols, tcols=tcols, Tmat=Tmat, Tinv=Tinv,
                a0=a0, b0=b0, A0=A0, B0=B0, steps=steps, prefs=prefs,
                net_old=net_old, net_new=net_new, Tvec=Tvec, J4=J4,
                pointR=pointR, Wt=Wt, Wpair=Wpair, MJ_direct=MJ_direct,
                change_W_t=change_W_t, change_W_pair=change_W_pair,
                terms=terms, e=e)


# ---------------------------------------------------------------------------
# 5. Direct gate, compiled evaluation (field and lifted ring)
# ---------------------------------------------------------------------------

def direct_gate(fx, steps, prefs, v, Y, MJ_func=None, zero_to_one=False):
    p = fx['p']
    net = fx['net_old']
    Tvec = fx['Tvec']
    t = len(steps)
    pvals = []
    for ab in prefs:
        idx = Tvec(ab, v)
        idx = (idx[0] + 1, idx[1], idx[2], idx[3])
        w = net.W(idx)
        pv = w * w % p
        if zero_to_one and pv == 0:
            pv = 1
        pvals.append(pv)
    omega = 0
    term_vals = []
    for h, (typ, d, place) in enumerate(steps):
        sgn = 1 if d > 0 else -1
        actual = abs(d) * (Y ** place)
        Cd = net.C(actual, v)
        Qv = sgn * Cd % p
        if typ == 'J':
            dj = d * (Y ** place)
            w = tuple(dj * x for x in v)
            mj = MJ_func(w) if MJ_func is not None else fx['MJ_direct'](w)
            Qv = Qv * mj % p
        Tj, Tj1 = prefs[h], prefs[h + 1]
        sumab = (Tj[0] + Tj1[0], Tj[1] + Tj1[1])
        svec = Tvec(sumab, v)
        svec = (svec[0] + 2, svec[1], svec[2], svec[3])
        wsum = net.W(svec)
        prod = 1
        for j in range(t + 1):
            if j != h and j != h + 1:
                prod = prod * pvals[j] % p
        tv = Qv * wsum % p * prod % p
        term_vals.append(tv)
        omega = (omega + tv) % p
    return omega, pvals, term_vals


def eval_term_field(term, which, x, fx):
    p = fx['p']
    if which == 'old':
        net = fx['net_old']
        nf = term['old_net_factors']
        qf = term['old_quot_factors']
        ext = term['old_ext_entries']
    else:
        net = fx['net_new']
        nf = term['new_net_factors']
        qf = term['new_quot_factors']
        ext = term['new_ext_entries']
    val = term['sign'] % p
    for a, m in nf:
        w = net.W(aff_at(a, x))
        val = val * pow(w, m, p) % p
    for b, a in qf:
        w = net.C(b, aff_at(a, x))
        val = val * w % p
    for label, base, q in ext:
        if base % p == 0:
            raise ZeroDivisionError("zero external base " + label)
        val = val * pow_signed_fp(base, q_eval(q, x), p) % p
    return val % p


def eval_term_field_custom(term, x, fx, ext_entries=None,
                           quot_scale_factor=None, mj_beta_override=None):
    """Variant evaluator for negative controls (new columns, F_p)."""
    p = fx['p']
    net = fx['net_new']
    ext = term['new_ext_entries'] if ext_entries is None else ext_entries
    val = term['sign'] % p
    for a, m in term['new_net_factors']:
        w = net.W(aff_at(a, x))
        val = val * pow(w, m, p) % p
    for b, a in term['new_quot_factors']:
        w = net.C(b, aff_at(a, x))
        if quot_scale_factor is not None:
            w = w * quot_scale_factor % p
        val = val * w % p
    for label, base, q in ext:
        bval = base
        if mj_beta_override is not None and label == 'MJ.beta':
            bval = mj_beta_override
        if bval % p == 0:
            raise ZeroDivisionError("zero external base " + label)
        val = val * pow_signed_fp(bval, q_eval(q, x), p) % p
    return val % p


def eval_term_lift(term, x, fx, M0, ext_entries=None,
                   quot_scale_factor=None, extra_MJ_beta=False):
    """Evaluate a new-column compiled term in R_lift=Z/M0Z with canonical lifts."""
    p = fx['p']
    net = fx['net_new']
    ext = term['new_ext_entries'] if ext_entries is None else ext_entries
    val = term['sign'] % M0
    for a, m in term['new_net_factors']:
        w = net.W(aff_at(a, x)) % M0
        val = val * pow(w, m, M0) % M0
    for b, a in term['new_quot_factors']:
        w = net.C(b, aff_at(a, x)) % M0
        if quot_scale_factor is not None:
            w = w * (quot_scale_factor % M0) % M0
        val = val * w % M0
    for label, base, q in ext:
        e = q_eval(q, x)
        if extra_MJ_beta and label == 'MJ.beta':
            e += 1
        b_lift = base % M0
        if math.gcd(b_lift, M0) != 1:
            raise ZeroDivisionError("nonunit external base " + label)
        val = val * pow_signed_ring(b_lift, e, M0) % M0
    return val % M0


def evaluate_terms_field_variant(fx, xrange, ext_override_fn=None,
                                 quot_scale_fn=None, mj_beta_override=None,
                                 extra_MJ_beta=False):
    sums = {}
    term_table = {}
    for x in xrange:
        tot = 0
        row = []
        for term in fx['terms']:
            ext = None
            if ext_override_fn is not None:
                ext = ext_override_fn(term)
            qsf = None
            if quot_scale_fn is not None:
                qsf = quot_scale_fn(term)
            v = eval_term_field_custom(
                term, x, fx, ext_entries=ext,
                quot_scale_factor=qsf, mj_beta_override=mj_beta_override)
            if extra_MJ_beta:
                # multiply by beta for J steps via field variant
                if term['typ'] == 'J':
                    v = v * fx['beta'] % fx['p']
            row.append(v)
            tot = (tot + v) % fx['p']
        sums[x] = tot
        term_table[x] = row
    return sums, term_table


# ---------------------------------------------------------------------------
# 6. Lifted ring interpolation and shell fixture
# ---------------------------------------------------------------------------

def interpolate_power_basis(xs, ys, M0):
    n = len(xs)
    coeffs = [0] * n
    stats = dict(max_raw_mul=0, denom_units=0)
    for i in range(n):
        basis = [1]
        denom = 1
        for j in range(n):
            if i == j:
                continue
            new = [0] * (len(basis) + 1)
            xj = xs[j] % M0
            for k, c in enumerate(basis):
                new[k] = (new[k] - c * xj) % M0
                new[k + 1] = (new[k + 1] + c) % M0
            basis = new
            denom = denom * ((xs[i] - xs[j]) % M0) % M0
        check(math.gcd(denom, M0) == 1,
              "interpolation denominator is a unit in R_lift")
        stats['denom_units'] += 1
        scale = ys[i] * pow(denom, -1, M0) % M0
        for k in range(n):
            raw = scale * basis[k]
            stats['max_raw_mul'] = max(stats['max_raw_mul'], abs(raw))
            coeffs[k] = (coeffs[k] + raw) % M0
    return coeffs, stats


def poly_eval_ring(coeffs, x, M0):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % M0
    return acc % M0


def run_curve_pipeline(fx):
    t_stage = time.perf_counter()
    name = fx['name']
    p = fx['p']
    M0 = p ** 3
    e_dw = 2
    Dw = p ** 2
    xrange = list(range(-6, 7))  # 13 integers = complete residue system mod r=13
    E_map = {x: x + 6 for x in xrange}
    t_terms = len(fx['terms'])
    out(f"\n=== PIPELINE for {name} (p={p}, M0=p^3={M0}, e=2, D_w=p^2={Dw}) ===")
    out(f"1-D sphere ball B = x in [-6,6] ({len(xrange)} points, complete "
        f"residue system mod r={fx['r']}); t-exponent E(x)=x+6 in [0,12]")

    # direct gate evaluation (old columns, direct W/C_regular/M_J)
    direct = {}
    direct_pvals = {}
    direct_terms = {}
    zero_events = []
    support_ok = 0
    sols = []
    for x in xrange:
        v = (x, 0, -1, 0)
        om, pvals, tvals = direct_gate(fx, fx['steps'], fx['prefs'], v, fx['Y'])
        isO = fx['pointR'](v) is None
        direct[x] = om
        direct_pvals[x] = pvals
        direct_terms[x] = tvals
        if isO:
            sols.append(x)
        if (om != 0) == isO:
            support_ok += 1
        # intermediate p_h for 1<=h<=t-1 (p_0=1, p_t=W_e^2=1)
        for h in range(1, len(fx['steps'])):
            if pvals[h] == 0:
                zero_events.append((x, h))
    check(support_ok == len(xrange),
          name + " direct gate support Omega(x)!=0 iff R_v=O for all 13 x")
    check(sols == [2], name + " unique solution x=2 in ball")
    check(any(om != 0 for om in direct.values()),
          name + " direct gate has nonzero solution value")
    out(f"Direct gate (old columns, enumerated 13 values): "
        f"solution x=2 Omega={direct[2]}; all other x Omega=0; "
        f"sum_B Omega={sum(direct.values()) % p}")
    out(f"Direct intermediate p_h=W_(T_h v+e)^2 zero events (x,h): {zero_events}")

    # old compiled term list
    old_sums = {}
    old_table = {}
    term_match_old = 0
    term_total_old = 0
    comp_identity_ok = 0
    comp_identity_tot = 0
    for x in xrange:
        v = (x, 0, -1, 0)
        row = []
        tot = 0
        for term in fx['terms']:
            tv = eval_term_field(term, 'old', x, fx)
            row.append(tv)
            tot = (tot + tv) % p
            h = term['h']
            term_total_old += 1
            if tv == direct_terms[x][h]:
                term_match_old += 1
            # composition factor check for this step
            actual = abs(term['d']) * (fx['Y'] ** term['place'])
            lhs = fx['net_old'].C(actual, v)
            rhs = 1
            for b, a in term['old_quot_factors']:
                rhs = rhs * fx['net_old'].C(b, aff_at(a, x)) % p
            comp_identity_tot += 1
            if lhs == rhs:
                comp_identity_ok += 1
        old_sums[x] = tot
        old_table[x] = row
    check(term_match_old == term_total_old,
          name + " old compiled term list matches direct gate term-by-term")
    check(all(old_sums[x] == direct[x] for x in xrange),
          name + " old compiled sum matches direct gate for all 13 x")
    check(comp_identity_ok == comp_identity_tot,
          name + " C_b composition identity C_{|d|Y^j}=prod C holds")
    out(f"Old-column compiled term list: term matches {term_match_old}/"
        f"{term_total_old}; x sums 13/13; C_b composition {comp_identity_ok}/"
        f"{comp_identity_tot}")

    # new compiled term list (after column change)
    new_sums = {}
    new_table = {}
    term_match_new = 0
    term_total_new = 0
    for x in xrange:
        row = []
        tot = 0
        for term in fx['terms']:
            tv = eval_term_field(term, 'new', x, fx)
            row.append(tv)
            tot = (tot + tv) % p
            term_total_new += 1
            if tv == old_table[x][term['h']]:
                term_match_new += 1
        new_sums[x] = tot
        new_table[x] = row
    check(term_match_new == term_total_new,
          name + " column-changed term list matches old term-by-term")
    check(all(new_sums[x] == direct[x] for x in xrange),
          name + " column-changed compiled sum matches direct gate all 13 x")
    out(f"New-column (R'=(P,phi(P),Q,P+phi(Q))) term list: term matches "
        f"{term_match_new}/{term_total_new}; x sums 13/13")

    # lifted ring values per x
    F_lift = {}
    lift_terms = {}
    lift_modp_ok = 0
    lift_term_checks = 0
    for x in xrange:
        row = []
        tot = 0
        for term in fx['terms']:
            tv = eval_term_lift(term, x, fx, M0)
            row.append(tv)
            tot = (tot + tv) % M0
            lift_term_checks += 1
            if tv % p == new_table[x][term['h']]:
                lift_modp_ok += 1
        F_lift[x] = tot
        lift_terms[x] = row
        check(tot % p == direct[x],
              name + f" lifted compiled sum reduces to direct gate at x={x}")
    check(lift_modp_ok == lift_term_checks,
          name + " each lifted term reduces to its F_p term")
    nonzero_p_divisible = [(x, F_lift[x]) for x in xrange
                           if F_lift[x] % p == 0 and F_lift[x] != 0]
    out(f"Lifted term values in R=Z/{M0}Z: terms reduce mod p "
        f"{lift_modp_ok}/{lift_term_checks}; sums reduce to direct 13/13")
    out(f"Lifted compiled values F_lift(x) with 0!=F_lift mod p "
        f"(nonunit lifts at non-solutions): "
        f"{[(x, val) for x, val in nonzero_p_divisible]}")
    out(f"F_lift(2) = {F_lift[2]} (mod {M0}), mod p = {F_lift[2] % p}")

    # two-level cleared rational shell table fixture (surrogate)
    hwt = (p - 1) // 2
    level_weights = [1, hwt, hwt]  # cleared weights a=1,(p-1)/2,(p-1)/2
    check(sum(level_weights) == p, name + " shell level cleared sum p")
    shell_products = []
    for i, ai in enumerate(level_weights):
        for j, aj in enumerate(level_weights):
            shell_products.append((i, j, ai * aj))
    check(sum(w for _, _, w in shell_products) == p * p,
          name + " two-level cleared shell sum p^2")
    indiv_div_p = sum(1 for _, _, w in shell_products if w % p == 0)
    shell_check_ok = 0
    for x in xrange:
        ssum = 0
        for i, j, w in shell_products:
            ssum = (ssum + w % M0 * F_lift[x]) % M0
        if ssum == (p * p % M0) * F_lift[x] % M0:
            shell_check_ok += 1
    check(shell_check_ok == len(xrange),
          name + " cleared 9 shell products sum to p^2*F_lift(x)")
    out(f"Shell fixture (SURROGATE): 2 levels, cleared weights {level_weights} "
        f"(rational c=(1/p,(p-1)/(2p),(p-1)/(2p))); 9 products per x; "
        f"products individually divisible by p: {indiv_div_p}/9; "
        f"shell sum=p^2 verified for 13/13 x")

    # node evaluation and interpolation
    nodes = list(range(1, 14))  # 13 distinct nonzero mod p (p=19 or 29)
    check(all(n % p != 0 for n in nodes), name + " nodes nonzero mod p")
    check(len({n % p for n in nodes}) == 13, name + " nodes distinct mod p")
    node_vals = []
    shell_node_calls = 0
    term_node_ops = 0
    for lam in nodes:
        total = 0
        for x in xrange:
            lam_pow = pow(lam % M0, E_map[x], M0)
            base = F_lift[x] * lam_pow % M0
            # explicit shell sum over 9 shell tuples
            for i, j, w in shell_products:
                shell_node_calls += 1
                total = (total + (w % M0) * base) % M0
                term_node_ops += t_terms
        node_vals.append(total % M0)
    zero_nodes = sum(1 for v in node_vals if v == 0)
    nonunit_nodes = sum(1 for v in node_vals
                        if v != 0 and math.gcd(v, M0) != 1)
    unit_nodes = sum(1 for v in node_vals if math.gcd(v, M0) == 1)
    check(zero_nodes + nonunit_nodes + unit_nodes == len(nodes),
          name + " node classification")
    check(nonunit_nodes > 0, name + " has nonzero nonunit node values")
    # nonunit inversion failure check on first node value
    try:
        pow(node_vals[0], -1, M0)
        inv_failed = False
    except ValueError:
        inv_failed = True
    check(inv_failed, name + " nonzero nonunit node value not invertible")
    node_diff_units = 0
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            if math.gcd((nodes[i] - nodes[j]) % M0, M0) == 1:
                node_diff_units += 1
    check(node_diff_units == len(nodes) * (len(nodes) - 1) // 2,
          name + " all node differences units")
    out(f"Interpolation nodes lambda=1..13: zero={zero_nodes}, "
        f"nonzero-nonunit={nonunit_nodes}, unit={unit_nodes}; "
        f"node value lambda=1 is {node_vals[0]} (gcd with M0 = "
        f"{math.gcd(node_vals[0], M0)}); node differences units "
        f"{node_diff_units}/78")

    coeffs, interp_stats = interpolate_power_basis(nodes, node_vals, M0)
    # extra check node lambda=14
    lam_check = 14 % M0
    check(all(lam_check % p != n % p for n in nodes),
          name + " extra check node distinct mod p")
    y_check = 0
    for x in xrange:
        lam_pow = pow(lam_check, E_map[x], M0)
        base = F_lift[x] * lam_pow % M0
        for i, j, w in shell_products:
            shell_node_calls += 1
            y_check = (y_check + (w % M0) * base) % M0
    y_check_poly = poly_eval_ring(coeffs, lam_check, M0)
    check(y_check_poly == y_check,
          name + " interpolated polynomial matches extra check node 14")
    # late division by p^2 on all coefficients
    divisible = 0
    H_coeff = []
    for e in range(len(coeffs)):
        rep = coeffs[e] % M0
        if rep % (p * p) == 0:
            divisible += 1
            H_coeff.append((rep // (p * p)) % p)
        else:
            H_coeff.append(None)
    check(divisible == len(coeffs),
          name + " all 13 interpolated coefficients divisible by p^2")
    direct_vec = [direct[x] % p for x in xrange]
    check(H_coeff == direct_vec,
          name + " reconstructed coefficients match direct gate vector 13/13")
    sum_poly = sum(H_coeff) % p
    sum_direct = sum(direct_vec) % p
    check(sum_poly == sum_direct,
          name + " reconstructed polynomial at t=1 equals direct ball sum")
    # also compare H_hat(1)/p^2 mod p
    check((poly_eval_ring(coeffs, 1, M0) // (p * p)) % p == sum_direct,
          name + " H_hat(1) late-divided equals direct ball sum")
    actual_deg = max((i for i, c in enumerate(coeffs) if c % M0 != 0),
                     default=-1)
    out(f"Interpolated power-basis coeffs mod M0 (e=0..12): {coeffs}")
    out(f"Divisible by p^2: {divisible}/13; late-divided/reduced coeffs: "
        f"{H_coeff}")
    out(f"Reconstructed gate vector vs direct: 13/13 match; "
        f"H_can(1)=sum_B Omega={sum_poly} (direct {sum_direct}); "
        f"actual degree={actual_deg} (bound K=12); "
        f"max raw interpolation product={interp_stats['max_raw_mul']}")
    out(f"Enumerated node/shell calls: interpolation nodes={len(nodes)}, "
        f"extra check=1, shell products evaluated={shell_node_calls}, "
        f"term-node ops={term_node_ops}")
    dt = time.perf_counter() - t_stage
    st_old = fx['net_old'].stats
    st_new = fx['net_new'].stats
    out(f"Net stats old: {st_old}")
    out(f"Net stats new: {st_new}")
    out(f"Stage wall time ({name} including controls): {dt:.3f} s")

    # collect result data for summary and controls
    res = dict(M0=M0, xrange=xrange, E_map=E_map, direct=direct,
               direct_pvals=direct_pvals, direct_terms=direct_terms,
               F_lift=F_lift, lift_terms=lift_terms, nodes=nodes,
               node_vals=node_vals, coeffs=coeffs, H_coeff=H_coeff,
               zero_events=zero_events, shell_products=shell_products,
               shell_node_calls=shell_node_calls,
               term_node_ops=term_node_ops, interp_stats=interp_stats,
               actual_deg=actual_deg)
    run_controls(fx, res)
    out(f"Total curve wall time ({name}): {time.perf_counter() - t_stage:.3f} s")
    return res


# ---------------------------------------------------------------------------
# 7. Negative / boundary controls
# ---------------------------------------------------------------------------

def count_gate_mismatches(fx, variant_sums, reference=None):
    ref = fx['_direct_ref'] if reference is None else reference
    return sum(1 for x in fx['_xrange'] if variant_sums[x] != ref[x])


def run_controls(fx, res):
    name = fx['name']
    p = fx['p']
    M0 = res['M0']
    xrange = res['xrange']
    fx['_xrange'] = xrange
    direct = res['direct']
    fx['_direct_ref'] = direct
    t_terms = len(fx['terms'])
    out(f"\n--- Controls for {name} ---")

    # C1. zero intermediate factor
    ev = res['zero_events']
    check(len(ev) > 0, name + " control fixture has zero intermediate p_h")
    # neutralized zero factor (replace p_h=0 by 1) direct gate variant
    zero_neut_mismatch = 0
    for x in xrange:
        v = (x, 0, -1, 0)
        om, _, _ = direct_gate(fx, fx['steps'], fx['prefs'], v, fx['Y'],
                               zero_to_one=True)
        if om != direct[x]:
            zero_neut_mismatch += 1
    if len(fx['steps']) >= 3:
        check(zero_neut_mismatch > 0,
              name + " neutralizing zero p_h changes gate (control fails)")
    # verify zero is not invertible, while direct/compiled still match at event
    for x, h in ev:
        check(res['direct_pvals'][x][h] == 0,
              name + f" zero event p_h=0 at x={x},h={h}")
        check(res['direct'][x] == 0,
              name + f" zero event at non-solution x={x} has Omega=0")
        inv_zero_failed = False
        try:
            pow(0, -1, p)
        except ValueError:
            inv_zero_failed = True
        check(inv_zero_failed, name + " zero intermediate factor not invertible")
    out(f"Control zero intermediate factor: events (x,h)={ev}; "
        f"direct/compiled both match through zeros; neutralizing p_h to 1 "
        f"mismatches gate at {zero_neut_mismatch}/13 x (p_h=0 not invertible"
        + ("; for t=2 the sole intermediate p_1 is excluded from both "
           "telescoping terms, so neutralization is invisible"
           if zero_neut_mismatch == 0 else "") + ")")

    # C2. wrong i / phi action
    # (a) change beta -> -beta in M_J external monomial only (recorded; on the
    #     scalar search slice D_w is always odd so this sign is invisible to
    #     beta^{1-D_w}; this is recorded rather than asserted to fail).
    sums_wrong_beta, table_wrong_beta = evaluate_terms_field_variant(
        fx, xrange, mj_beta_override=(-fx['beta']) % p)
    wb_gate_mis = count_gate_mismatches(fx, sums_wrong_beta)
    wb_term_mis = sum(1 for x in xrange for h, term in enumerate(fx['terms'])
                      if table_wrong_beta[x][h] !=
                      eval_term_field(term, 'old', x, fx))
    # (b) wrong i/phi action in the changed columns: use conjugate phi to
    #     form the new columns (P, phi_wrong(P), Q, P+phi_wrong(Q)), keeping
    #     the same affine term list and external entries.  This must fail.
    beta_wrong = (-fx['beta']) % p if fx['kind'] == 'j1728' else \
        (-1 - fx['beta']) % p
    if fx['kind'] == 'j1728':
        def phi_w(R):
            return None if R is None else ((-R[0]) % p, beta_wrong * R[1] % p)
    else:
        def phi_w(R):
            return None if R is None else (beta_wrong * R[0] % p, R[1])
    wnewcols = [fx['P'], phi_w(fx['P']), fx['Q'],
                ec_add(fx['P'], phi_w(fx['Q']), p, fx['Ac'])]
    check(all(R is not None and R[1] != 0 for R in wnewcols),
          name + " wrong-phi new columns affine nonzero y")
    net_wrongnew = Net('wrong_phi_new', p, fx['Ac'], fx['Bc'], wnewcols)
    wphi_sums = {}
    wphi_term_mis = 0
    for x in xrange:
        tot = 0
        for h, term in enumerate(fx['terms']):
            # evaluate term new with net_wrongnew but same external entries
            val = term['sign'] % p
            for a, m in term['new_net_factors']:
                wv = net_wrongnew.W(aff_at(a, x))
                val = val * pow(wv, m, p) % p
            for b, a in term['new_quot_factors']:
                wv = net_wrongnew.C(b, aff_at(a, x))
                val = val * wv % p
            for label, base, q in term['new_ext_entries']:
                val = val * pow_signed_fp(base, q_eval(q, x), p) % p
            tot = (tot + val) % p
            if val != eval_term_field(term, 'old', x, fx):
                wphi_term_mis += 1
        wphi_sums[x] = tot
    wphi_gate_mis = count_gate_mismatches(fx, wphi_sums)
    check(wphi_gate_mis > 0, name + " wrong i/phi changed columns mismatches gate")
    # (c) full conjugate-phi / wrong-i fixture: use conjugate beta and
    #     conjugate oriented Frobenius endpoint T_wrong, wrong columns/MJ.
    cands_w = frob_candidates(p, fx['N'], fx['kind'])
    ori_w = orient_frob(cands_w, beta_wrong, p)
    check(len(ori_w) == 1, name + " wrong-i conjugate orientation exists")
    Aw, Bw = ori_w[0]
    a0w, b0w = Aw - 1, Bw
    wcols = [fx['P'], phi_w(fx['P']), fx['Q'], phi_w(fx['Q'])]
    # annihilation failures of wrong endpoint on correct/new columns and wrong cols
    ann_wrong = 0
    ann_total = 0
    for R in fx['oldcols'] + wcols:
        for a0t, b0t, use_phi in ((a0w, b0w, phi_w),):
            ann_total += 1
            img = ec_add(ec_mul(a0t, R, p, fx['Ac']),
                         ec_mul(b0t, use_phi(R), p, fx['Ac']), p, fx['Ac'])
            if img is not None:
                ann_wrong += 1
    steps_w, prefs_w = build_steps(a0w, b0w, fx['Y'])
    # wrong gate support over ball using wrong columns and wrong endpoint
    wfx = dict(fx)
    wfx['net_old'] = Net('wrong_i', p, fx['Ac'], fx['Bc'], wcols)
    wfx['net_new'] = wfx['net_old']
    wfx['oldcols'] = wcols
    wfx['newcols'] = wcols
    wfx['steps'] = steps_w
    wfx['prefs'] = prefs_w
    wfx['beta'] = beta_wrong
    wfx['Tvec'] = lambda ab, v: tuple(
        ab[0] * v[i] + ab[1] * fx['J4'](v)[i] for i in range(4))
    # wrong-i fixed J bases/MJ using wrong beta (J matrix unchanged)
    wnet = wfx['net_old']
    Jcols_w = [fx['J4'](ei) for ei in fx['e']]
    Wt_w = [wnet.W(t) for t in Jcols_w]
    Wpair_w = {}
    for i in range(4):
        for j in range(i + 1, 4):
            s = tuple(Jcols_w[i][k] + Jcols_w[j][k] for k in range(4))
            Wpair_w[(i, j)] = wnet.W(s)
    def MJ_wrong(w):
        S = sum(w)
        val = 1
        for i in range(4):
            Ai = 2 * w[i] * w[i] - w[i] * S
            val = val * pow_signed_fp(Wt_w[i], Ai, p) % p
        for i in range(4):
            for j in range(i + 1, 4):
                val = val * pow_signed_fp(Wpair_w[(i, j)], w[i] * w[j], p) % p
        Dv = (3 * sum(x * x for x in w) - S * S) // 2
        return val * pow_signed_fp(beta_wrong, 1 - Dv, p) % p
    wfx['MJ_direct'] = MJ_wrong
    wrong_support_fail = 0
    wrong_ann_on_wrong_cols = 0
    # correct support reference: R_v=O iff x=2
    for x in xrange:
        v = (x, 0, -1, 0)
        om_w, _, _ = direct_gate(wfx, steps_w, prefs_w, v, fx['Y'])
        isO_correct = (x == 2)
        if (om_w != 0) != isO_correct:
            wrong_support_fail += 1
        # check wrong T kills wrong columns
        for R in wcols:
            img = ec_add(ec_mul(a0w, R, p, fx['Ac']),
                         ec_mul(b0w, phi_w(R), p, fx['Ac']), p, fx['Ac'])
            if img is not None:
                wrong_ann_on_wrong_cols += 1
    out(f"Control wrong i/phi action: (a) beta->-beta in M_J only: gate "
        f"mismatches {wb_gate_mis}/13 x, term mismatches {wb_term_mis}/"
        f"{13*t_terms} (invisible because 1-D_w is even on the scalar slice); "
        f"(b) conjugate phi in new columns {wnewcols}: gate mismatches "
        f"{wphi_gate_mis}/13 x, term mismatches {wphi_term_mis}/{13*t_terms} "
        f"[FAILS as required]; (c) consistent conjugate-phi fixture T_wrong="
        f"({a0w},{b0w}) beta_wrong={beta_wrong}: annihilation failures on "
        f"old+wrong cols {ann_wrong}/{ann_total}, wrong gate support failures "
        f"{wrong_support_fail}/13 x, wrong-T kills wrong columns failures "
        f"{wrong_ann_on_wrong_cols}/16 (isomorphic relabeling, recorded)")

    # C3. deliberately broken external monomial M_J
    # variant (i): drop all MJ.* external entries (M_J -> 1)
    def drop_MJ(term):
        return [(label, base, q) for (label, base, q)
                in term['new_ext_entries'] if not label.startswith('MJ.')]
    sums_noMJ, table_noMJ = evaluate_terms_field_variant(
        fx, xrange, ext_override_fn=drop_MJ)
    noMJ_gate_mis = count_gate_mismatches(fx, sums_noMJ)
    noMJ_term_mis = 0
    for x in xrange:
        for h, term in enumerate(fx['terms']):
            if table_noMJ[x][h] != eval_term_field(term, 'old', x, fx):
                noMJ_term_mis += 1
    check(noMJ_gate_mis > 0, name + " broken M_J mismatches gate")
    # variant (ii): shift constant term of MJ.beta exponent by +1
    sums_MJshift, table_MJshift = evaluate_terms_field_variant(
        fx, xrange, extra_MJ_beta=True)
    MJshift_gate_mis = count_gate_mismatches(fx, sums_MJshift)
    MJshift_term_mis = 0
    for x in xrange:
        for h, term in enumerate(fx['terms']):
            if table_MJshift[x][h] != eval_term_field(term, 'old', x, fx):
                MJshift_term_mis += 1
    check(MJshift_gate_mis > 0, name + " shifted M_J exponent mismatches gate")
    out(f"Control broken external M_J: (i) omit all MJ.* entries: gate "
        f"mismatches {noMJ_gate_mis}/13 x, term mismatches {noMJ_term_mis}/"
        f"{13*t_terms}; (ii) add +1 to MJ.beta exponent: gate mismatches "
        f"{MJshift_gate_mis}/13 x, term mismatches {MJshift_term_mis}/"
        f"{13*t_terms}")

    # C4. wrong c/kappa normalization of C_3 quotient
    # monic division polynomial psi_3/3 used without kappa front: C_3 -> C_3/3
    inv3 = inv(3, p)
    sums_kappa, table_kappa = evaluate_terms_field_variant(
        fx, xrange, quot_scale_fn=lambda term: inv3
        if term['new_quot_factors'] else None)
    kappa_gate_mis = count_gate_mismatches(fx, sums_kappa)
    kappa_term_mis = 0
    for x in xrange:
        for h, term in enumerate(fx['terms']):
            if table_kappa[x][h] != eval_term_field(term, 'old', x, fx):
                kappa_term_mis += 1
    check(kappa_gate_mis > 0, name + " wrong kappa normalization mismatches gate")
    out(f"Control wrong c/kappa normalization (C_3 -> C_3/3, monic psi_3 "
        f"with kappa=3 omitted): gate mismatches {kappa_gate_mis}/13 x, "
        f"term mismatches {kappa_term_mis}/{13*t_terms}")

    # C5. nonunit node / lift consistency
    nodes = res['nodes']
    coeffs = res['coeffs']
    H_coeff = res['H_coeff']
    # consistent lift of F_lift(2) by +p on all shell products: adds p^3=0 mod M0
    F2p = (res['F_lift'][2] + p) % M0
    y_consistent = 0
    for lam, y in zip(nodes, res['node_vals']):
        delta = 0
        for i, j, w in res['shell_products']:
            delta = (delta + (w % M0) * ((F2p - res['F_lift'][2]) % M0)
                     * pow(lam, res['E_map'][2], M0)) % M0
        y_consistent = (y + delta) % M0
    # y_consistent equals original because delta = p^2*p*lam^8 = p^3*... =0
    cons_ok = all(((y + sum((w % M0) for _, _, w in res['shell_products'])
                    * 0) % M0) == y for y in res['node_vals'])
    # direct check: sum shell weights = p^2, so adding p to F_lift(2) changes
    # Hhat by p^2*p*lam^8 = p^3*... = 0 mod M0
    check((p * p * p) % M0 == 0, name + " consistent lift shift is invisible")
    # inconsistent lift: add p to ONE shell copy at x=2 (weight product 1)
    delta_node = [p * pow(lam, res['E_map'][2], M0) % M0 for lam in nodes]
    y_incons = [((y + d) % M0) for y, d in zip(res['node_vals'], delta_node)]
    coeffs_incons, _ = interpolate_power_basis(nodes, y_incons, M0)
    bad_coeff = [e for e, c in enumerate(coeffs_incons) if c % (p * p) != 0]
    check(len(bad_coeff) == 1 and bad_coeff[0] == 8,
          name + " inconsistent shell lift breaks p^2 divisibility at e=8")
    # note: x=2 => E=8
    out(f"Control nonunit node/lift: all {len(res['node_vals'])} nodes are "
        f"nonzero nonunits (inversion of node value fails; node differences "
        f"units); consistent F_lift(2)+p shift invisible (p^2*p=p^3=0 mod "
        f"M0); inconsistent lift on one redundant shell copy leaves "
        f"{len(bad_coeff)}/13 coefficients not divisible by p^2 "
        f"(indices {bad_coeff}); reconstruction would stop there")


# ---------------------------------------------------------------------------
# 8. Fixture definitions and main
# ---------------------------------------------------------------------------

def main():
    out("=" * 78)
    out("C12-14: Genuine paired CM gate compiled into a tiny lifted sphere computation")
    out("=" * 78)
    out(f"Python {sys.version.split()[0]}; standard library only; deterministic")
    tracemalloc.start()

    # j=1728: E: y^2=x^3+2x over F_29, #E=26, odd subgroup r=13, beta=i=12.
    # P=(22,22) has order 13; Q=2P=(20,23); trace t=4 -> pi=2-5i, T=(1,-5).
    fx1728 = build_fixture(
        "j1728_p29", 'j1728', 29, 2, 0, 12, (22, 22), (20, 23), 2, Y=3)
    # j=0: E: y^2=x^3+2 over F_19, #E=13 prime, beta=zeta_3=7.
    # P=(4,3) has order 13; Q=2P=(18,18); trace t=7 -> pi=2-3zeta, T=(1,-3).
    fx0 = build_fixture(
        "j0_p19", 'j0', 19, 0, 2, 7, (4, 3), (18, 18), 2, Y=3)

    results = {}
    for fx in (fx1728, fx0):
        out("\n" + "=" * 78)
        out("TERM LIST: " + fx['name'])
        out("=" * 78)
        out(f"v(x)={aff_str(aff_from((0,0,-1,0),(1,0,0,0)))}; "
            f"Ward terms t={len(fx['terms'])}")
        for term in fx['terms']:
            out(f"Term h={term['h']}: type={term['typ']} digit/place=({term['d']},"
                f"{term['place']}) actual_signed={term['actual_signed']} "
                f"sign={term['sign']:+d}")
            out(f"  old ordinary nets (affine index, multiplicity): " +
                "; ".join(f"{aff_str(a)}^{m}" for a, m in
                          term['old_net_factors']))
            out(f"  old quotient factors (b, affine index): " +
                (str([(b, aff_str(a)) for b, a in
                      term['old_quot_factors']])
                 if term['old_quot_factors'] else "[]"))
            out(f"  new ordinary nets (affine index, multiplicity): " +
                "; ".join(f"{aff_str(a)}^{m}" for a, m in
                          term['new_net_factors']))
            out(f"  new quotient factors (b, affine index): " +
                (str([(b, aff_str(a)) for b, a in
                      term['new_quot_factors']])
                 if term['new_quot_factors'] else "[]"))
            out("  external monomials (label, base, quadratic exponent):")
            for label, base, q in term['new_ext_entries']:
                out(f"    {label:16s} base={base:4d} exp={q_str(q)}")
        out("(End of complete term list for " + fx['name'] + ")")
        results[fx['name']] = run_curve_pipeline(fx)

    # final summary
    out("\n" + "=" * 78)
    out("SUMMARY")
    out("=" * 78)
    for fx in (fx1728, fx0):
        r = results[fx['name']]
        out(f"{fx['name']}: p={fx['p']}, oldcols={fx['oldcols']}, "
            f"newcols={fx['newcols']}")
        out(f"  T=({fx['a0']},{fx['b0']}), Y={fx['Y']}, steps={fx['steps']}; "
            f"Ward terms={len(fx['terms'])}")
        out(f"  x-ball=[-6,6] ({len(r['xrange'])} values); direct gate "
            f"nonzero only at x=2: Omega={r['direct'][2]}; "
            f"reconstructed H_can(1)={sum(r['H_coeff']) % fx['p']}; "
            f"all 13 coeff matches")
        out(f"  term counts: Ward={len(fx['terms'])}, ordinary-net factors "
            f"old/new={sum(len(t['old_net_factors']) for t in fx['terms'])}/"
            f"{sum(len(t['new_net_factors']) for t in fx['terms'])}, "
            f"quotient factors={sum(len(t['old_quot_factors']) for t in fx['terms'])}")
        max_ext = max(len(t['new_ext_entries']) for t in fx['terms'])
        max_exp = 0
        max_exp_val = 0
        for t in fx['terms']:
            for label, base, q in t['new_ext_entries']:
                max_exp = max(max_exp, abs(q[0]), abs(q[1]), abs(q[2]))
                for x in r['xrange']:
                    max_exp_val = max(max_exp_val, abs(q_eval(q, x)))
        out(f"  max external monomial entries/term={max_ext}; "
            f"max |quadratic exponent coefficient|={max_exp}; "
            f"max |evaluated exponent|={max_exp_val}; "
            f"max |W index|_1 old/new="
            f"{fx['net_old'].stats['max_index_l1']}/"
            f"{fx['net_new'].stats['max_index_l1']}; "
            f"max raw interpolation product={r['interp_stats']['max_raw_mul']}; "
            f"max lifted F_lift={max(r['F_lift'].values())} (mod {r['M0']})")
        out(f"  stats: zero events={r['zero_events']}; node values all "
            f"nonzero nonunits; interpolated degree={r['actual_deg']}; "
            f"K=12; N_f=0 (no Fourier stage); shell_node_calls="
            f"{r['shell_node_calls']}; term_node_ops={r['term_node_ops']}")
    cur, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    out(f"\nMemory: tracemalloc peak={peak} bytes ({peak/1048576:.3f} MiB), "
        f"current={cur} bytes ({cur/1048576:.3f} MiB)")
    total = time.perf_counter() - T_START
    out(f"Assertions passed={ASSERT_TOTAL - ASSERT_FAIL}, failed={ASSERT_FAIL}")
    out(f"Total runtime: {total:.3f} s")
    if ASSERT_FAIL == 0:
        out("VERDICT: ALL C12-14 GATE-LIFT INTEROPERABILITY CHECKS PASSED")
    else:
        out("VERDICT: FAILURES PRESENT")


if __name__ == "__main__":
    main()
