#!/usr/bin/env python3
"""
Tiny explicit extension-field pairing toy for prime-order prime-field curves.

Tests the claims in PAIRING_EXTENSION_OPTION.md on deliberately small-embedding-
degree fixtures (k = ord_n(p) in {2,3,4,6}):

  * a single independent n-torsion point T outside E(F_p) is defined only over
    F_{p^k} (checked exhaustively over all n^2 points of E[n]);
  * the Weil pairing e_n(G, aG) on the rational cyclic subgroup is trivial,
    while e_n(G, T) is a primitive n-th root of unity in F_{p^k} whose minimal
    polynomial over F_p has degree exactly k;
  * the reduced Tate pairing t_n(G, Q) is trivial for Q in <G> (and for all
    points over proper subfields d < k) and nontrivial at T over F_{p^k};
  * e_n([x]G, T) = e_n(G, T)^x and t_n([x]G, T) = t_n(G, T)^x (DLP reduction);
  * field-size / cost table for these special small-k curves versus the generic
    curves of RESEARCH_LOG section 61.

No new algorithm is claimed.  The toy is a verification/obstruction experiment.
"""

import math
import random
import time


# ----------------------------------------------------------------------------
# Small integer helpers
# ----------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def mult_order(p, n):
    """Order of p modulo prime n (n does not divide p)."""
    if math.gcd(p, n) != 1:
        return None
    x = p % n
    k = 1
    while x != 1:
        x = (x * p) % n
        k += 1
        if k > n:
            raise RuntimeError("order not found")
    return k


def prime_divisors(m):
    out = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            out.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        out.append(m)
    return out


# ----------------------------------------------------------------------------
# Polynomials over F_p (lists low -> high), used to find irreducible degree-k f
# ----------------------------------------------------------------------------

def ptrim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b, p):
    n = max(len(a), len(b))
    c = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return ptrim(c)


def psub(a, b, p):
    n = max(len(a), len(b))
    c = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return ptrim(c)


def pmul(a, b, p):
    if not a or not b:
        return []
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    c[i + j] = (c[i + j] + ai * bj) % p
    return ptrim(c)


def pdivmod(a, b, p):
    a = a[:]
    ptrim(a)
    b = b[:]
    ptrim(b)
    if not b:
        raise ZeroDivisionError
    db = len(b) - 1
    inv_lead = pow(b[-1], p - 2, p)
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) - 1 >= db and a:
        da = len(a) - 1
        coef = a[-1] * inv_lead % p
        shift = da - db
        q[shift] = coef
        if coef:
            for i in range(len(b)):
                a[shift + i] = (a[shift + i] - coef * b[i]) % p
        ptrim(a)
    return ptrim(q), a


def pmod(a, b, p):
    return pdivmod(a, b, p)[1]


def pgcd(a, b, p):
    a = a[:]
    b = b[:]
    ptrim(a)
    ptrim(b)
    while b:
        a, b = b, pmod(a, b, p)
    return a


def ppowmod(base, exp, mod, p):
    res = [1]
    base = pmod(base, mod, p)
    while exp > 0:
        if exp & 1:
            res = pmod(pmul(res, base, p), mod, p)
        base = pmod(pmul(base, base, p), mod, p)
        exp >>= 1
    return res


def is_irreducible(f, p):
    """Rabin irreducibility test for monic f over F_p."""
    f = f[:]
    ptrim(f)
    k = len(f) - 1
    if k <= 0:
        return False
    if k == 1:
        return True
    x = [0, 1]
    # f | x^{p^k} - x
    if psub(ppowmod(x, p ** k, f, p), x, p):
        return False
    for q in prime_divisors(k):
        h = psub(ppowmod(x, p ** (k // q), f, p), x, p)
        g = pgcd(f, h, p)
        if len(g) - 1 > 0:
            return False
    return True


def find_irreducible(p, k, seed=20261215):
    if k == 1:
        return [0, 1]
    # sparse trinomials first
    for a in range(p):
        for b in range(p):
            f = [b, a] + [0] * (k - 2) + [1]
            if is_irreducible(f, p):
                return f
    rng = random.Random(seed + 1000 * k + p)
    while True:
        f = [rng.randrange(p) for _ in range(k)] + [1]
        if is_irreducible(f, p):
            return f


# ----------------------------------------------------------------------------
# F_{p^k} = F_p[z]/(f), elements are length-k tuples of coefficients
# ----------------------------------------------------------------------------

class GFpk:
    def __init__(self, p, k, f):
        self.p = p
        self.k = k
        self.f = f  # monic degree k, low -> high
        self.q = p ** k
        self.zero = tuple([0] * k)
        self.one = tuple([1] + [0] * (k - 1))
        self.basis = [tuple(1 if j == i else 0 for j in range(k)) for i in range(k)]
        # Frobenius is F_p-linear; precompute F(z^i) = z^{i*p} mod f
        self.frob_basis = [self._pow_raw(b, p) for b in self.basis]

    # ---- basic arithmetic ----
    def from_int(self, a):
        return (a % self.p,) + (0,) * (self.k - 1)

    def is_zero(self, a):
        return all(c == 0 for c in a)

    def eq(self, a, b):
        return a == b

    def add(self, a, b):
        p = self.p
        return tuple((a[i] + b[i]) % p for i in range(self.k))

    def sub(self, a, b):
        p = self.p
        return tuple((a[i] - b[i]) % p for i in range(self.k))

    def neg(self, a):
        p = self.p
        return tuple((-a[i]) % p for i in range(self.k))

    def scalar(self, c):
        return self.from_int(c)

    def scale(self, a, c):
        p = self.p
        c %= p
        return tuple((x * c) % p for x in a)

    def _mul_raw(self, a, b):
        p = self.p
        k = self.k
        f = self.f
        res = [0] * (2 * k - 1)
        for i in range(k):
            ai = a[i]
            if ai:
                for j in range(k):
                    bj = b[j]
                    if bj:
                        res[i + j] = (res[i + j] + ai * bj) % p
        for d in range(2 * k - 2, k - 1, -1):
            c = res[d] % p
            if c:
                for i in range(k):
                    fi = f[i]
                    if fi:
                        res[d - k + i] = (res[d - k + i] - c * fi) % p
        return tuple(res[:k])

    def mul(self, a, b):
        return self._mul_raw(a, b)

    def _pow_raw(self, a, e):
        res = self.one
        base = a
        while e > 0:
            if e & 1:
                res = self._mul_raw(res, base)
            base = self._mul_raw(base, base)
            e >>= 1
        return res

    def pow(self, a, e):
        return self._pow_raw(a, e)

    def inv(self, a):
        if self.is_zero(a):
            raise ZeroDivisionError("zero inverse in GF(p^k)")
        return self._pow_raw(a, self.q - 2)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    # ---- Frobenius ----
    def frob(self, a):
        """a^p, using F_p-linearity of Frobenius."""
        p = self.p
        out = [0] * self.k
        for i, c in enumerate(a):
            if c:
                fb = self.frob_basis[i]
                for j in range(self.k):
                    out[j] = (out[j] + c * fb[j]) % p
        return tuple(out)

    def frob_pow(self, a, d):
        for _ in range(d):
            a = self.frob(a)
        return a

    def is_in_subfield(self, a, d):
        """Fixed by Frobenius^d, i.e. a in F_{p^d} when d | k."""
        return self.frob_pow(a, d) == a

    def sqrt(self, a):
        """Tonelli-Shanks square root in F_q; returns None if non-square."""
        q = self.q
        if self.is_zero(a):
            return self.zero
        if self._pow_raw(a, (q - 1) // 2) != self.one:
            return None
        if q % 4 == 3:
            r = self._pow_raw(a, (q + 1) // 4)
            return r if self.mul(r, r) == a else None
        Q = q - 1
        S = 0
        while Q % 2 == 0:
            Q //= 2
            S += 1
        # deterministic non-residue search
        cnt = 2
        while True:
            coeff = []
            x = cnt
            for _ in range(self.k):
                coeff.append(x % self.p)
                x //= self.p
            if x > 0:
                # wrap around by reducing modulo p^k
                x = cnt % q
                coeff = []
                for _ in range(self.k):
                    coeff.append(x % self.p)
                    x //= self.p
            z = tuple(coeff)
            if not self.is_zero(z) and self._pow_raw(z, (q - 1) // 2) != self.one:
                break
            cnt += 1
        M = S
        c = self._pow_raw(z, Q)
        t = self._pow_raw(a, Q)
        R = self._pow_raw(a, (Q + 1) // 2)
        while t != self.one:
            i = 1
            t2 = self.mul(t, t)
            while i < M and t2 != self.one:
                t2 = self.mul(t2, t2)
                i += 1
            if i == M:
                return None
            b = self._pow_raw(c, 1 << (M - i - 1))
            R = self.mul(R, b)
            bb = self.mul(b, b)
            t = self.mul(t, bb)
            c = bb
            M = i
        return R if self.mul(R, R) == a else None

    def random_element(self, rng):
        return tuple(rng.randrange(self.p) for _ in range(self.k))


# ----------------------------------------------------------------------------
# Elliptic curve y^2 = x^3 + a x + b over F_p (int points) and over F_{p^k}
# ----------------------------------------------------------------------------

def count_curve_fp(p, a, b):
    cnt = 1  # infinity
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def first_point_fp(p, a, b):
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if (y * y) % p == rhs:
                return (x, y)
    return None


def ec_add_fp(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, p - 2, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, p - 2, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_fp(k, P, p, a):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add_fp(R, Q, p, a)
        Q = ec_add_fp(Q, Q, p, a)
        k >>= 1
    return R


# Points over GFpk: None = infinity, else (x, y) with x,y GFpk tuples.

def ec_add(F, P, Q, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if F.add(y1, y2) == F.zero:
            return None
        # doubling (char != 2; y1 == y2)
        num = F.add(F.scale(F.mul(x1, x1), 3), a)
        den = F.add(y1, y1)
        lam = F.div(num, den)
    else:
        lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
    x3 = F.sub(F.sub(F.mul(lam, lam), x1), x2)
    y3 = F.sub(F.mul(lam, F.sub(x1, x3)), y1)
    return (x3, y3)


def ec_neg(F, P):
    if P is None:
        return None
    x, y = P
    return (x, F.neg(y))


def ec_mul(F, k, P, a):
    if k < 0:
        P = ec_neg(F, P)
        k = -k
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(F, R, Q, a)
        Q = ec_add(F, Q, Q, a)
        k >>= 1
    return R


def ec_eq(P, Q):
    return P == Q


def on_curve(F, P, a, b):
    if P is None:
        return True
    x, y = P
    lhs = F.mul(y, y)
    rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.mul(a, x)), b)
    return lhs == rhs


def point_order_is_n(F, P, n, a):
    return ec_mul(F, n, P, a) is None and P is not None


# ----------------------------------------------------------------------------
# Miller function, Weil pairing, reduced Tate pairing
# ----------------------------------------------------------------------------

def line_step(F, U, V, Q, a):
    """Line through U,V evaluated at Q divided by vertical through U+V at Q.
    Returns (line_eval / vline_eval, W=U+V).  Raises ZeroDivisionError on
    degenerate Q (never happens below for independent n-torsion points)."""
    if U is None or V is None:
        raise ValueError("line_step with infinity")
    xU, yU = U
    xV, yV = V
    W = ec_add(F, U, V, a)
    xQ, yQ = Q
    if W is None:
        # vertical line through U = -V
        line = F.sub(xQ, xU)
        return line, None
    if xU == xV:
        # doubling (same point)
        lam = F.div(F.add(F.scale(F.mul(xU, xU), 3), a), F.add(yU, yU))
    else:
        lam = F.div(F.sub(yV, yU), F.sub(xV, xU))
    line = F.sub(F.sub(yQ, yU), F.mul(lam, F.sub(xQ, xU)))
    den = F.sub(xQ, W[0])
    if den == F.zero:
        raise ZeroDivisionError("vertical denominator vanishes at Q")
    return F.div(line, den), W


def miller(F, n, P, Q, a):
    """Canonical Miller value f_{n,P}(Q) (divisor n[P] - n[O])."""
    if n <= 0:
        raise ValueError("n must be positive")
    T = P
    f = F.one
    bits = bin(n)[3:]  # bits after the leading 1
    for bit in bits:
        val, T = line_step(F, T, T, Q, a)
        f = F.mul(F.mul(f, f), val)
        if bit == '1':
            val, T = line_step(F, T, P, Q, a)
            f = F.mul(f, val)
    # after loop T should be [n]P = O
    if T is not None:
        raise RuntimeError("Miller loop did not end at infinity")
    return f


def weil_pairing(F, n, P, Q, a):
    """e_n(P,Q) = (-1)^n f_{n,P}(Q) / f_{n,Q}(P), n odd."""
    fP = miller(F, n, P, Q, a)
    fQ = miller(F, n, Q, P, a)
    if F.is_zero(fP) or F.is_zero(fQ):
        raise ZeroDivisionError("Miller value zero in Weil pairing")
    val = F.div(fP, fQ)
    if n % 2 == 1:
        val = F.neg(val)
    return val


def tate_pairing_reduced(F, n, P, Q, a):
    """Reduced Tate pairing with P in E(F_q)[n], Q in E(F_q); q=p^k, n|q-1.
    Uses canonical Miller value f_{n,P}(Q)^((q-1)/n)."""
    f = miller(F, n, P, Q, a)
    if F.is_zero(f):
        raise ZeroDivisionError("Miller value zero in Tate pairing")
    return F.pow(f, (F.q - 1) // n)


def minimal_poly_degree(F, zeta):
    """Degree of the minimal polynomial of zeta over F_p (via Frobenius orbit)."""
    orbit = []
    cur = zeta
    while cur not in orbit:
        orbit.append(cur)
        cur = F.frob(cur)
    return len(orbit), orbit


# ----------------------------------------------------------------------------
# Fixtures: small prime-order curves with small k = ord_n(p)
# (a,b chosen by direct point count; G = first affine point)
# ----------------------------------------------------------------------------

FIXTURES = [
    # label, p, n, k, a, b
    ("K2",  13,   7, 2,   0,   6),
    ("K3",  47,  37, 3,   1,  43),
    ("K4",  43,  37, 4,   1,   5),
    ("K6",  37,  31, 6,   2,   8),
    ("K4b", 211, 197, 4,  1, 148),
]

GENERIC = [
    # from RESEARCH_LOG.md section 61 (p, n, k)
    (101, 107, 53),
    (211, 227, 226),
    (1009, 1013, 23),
    (2003, 2039, 2038),
    (3001, 3019, 1509),
    (4001, 3917, 3916),
]


def run_fixture(label, p, n, k_expected, a, b, exhaustive=True, verbose=True):
    t0 = time.time()
    assert is_prime(p) and is_prime(n), (label, "p,n not prime")
    cnt = count_curve_fp(p, a, b)
    assert cnt == n, (label, "curve order mismatch", cnt, n)
    t_trace = p + 1 - n
    k = mult_order(p, n)
    assert k == k_expected, (label, "embedding degree mismatch", k, k_expected)
    assert abs(t_trace) <= 2 * math.isqrt(p) + 1

    # base point G (any affine point; #E=n prime)
    Gp = first_point_fp(p, a, b)
    assert Gp is not None and ec_mul_fp(n, Gp, p, a) is None
    assert ec_mul_fp(n - 1, Gp, p, a) is not None or n == 1
    # verify all multiples distinct up to n
    cur = None
    mult_set = set()
    for _ in range(n):
        cur = ec_add_fp(cur, Gp, p, a)
        mult_set.add(cur)
    assert len(mult_set) == n and None in mult_set

    # extension field
    f = find_irreducible(p, k)
    F = GFpk(p, k, f)
    aF = F.from_int(a)
    bF = F.from_int(b)
    G = (F.from_int(Gp[0]), F.from_int(Gp[1]))
    assert on_curve(F, G, aF, bF)
    assert ec_mul(F, n, G, aF) is None

    # #E(F_{p^k}) from zeta function: s_0=2,s_1=t,s_j=t*s_{j-1}-p*s_{j-2}
    prev, cur_s = 2, t_trace
    if k == 1:
        sk = t_trace
    else:
        for _ in range(2, k + 1):
            prev, cur_s = cur_s, t_trace * cur_s - p * prev
        sk = cur_s
    Nk = p ** k + 1 - sk
    assert Nk % (n * n) == 0, (label, "n^2 does not divide #E(F_{p^k})")
    cof = Nk // (n * n)
    # selected fixtures all have v_n(#E(F_q)) = 2 so cof is coprime to n
    assert math.gcd(cof, n) == 1, (label, "v_n(#E)>2; cofactor extraction needs care")

    # find independent n-torsion point T in E(F_{p^k})
    ext_mults = set()
    curP = None
    for _ in range(n):
        curP = ec_add(F, curP, G, aF)
        ext_mults.add(curP)
    assert len(ext_mults) == n
    rng = random.Random(20261215 + p * 1009 + n)
    attempts = 0
    T = None
    while T is None:
        attempts += 1
        if attempts > 500:
            raise RuntimeError("failed to find independent n-torsion point")
        xr = F.random_element(rng)
        rhs = F.add(F.add(F.mul(F.mul(xr, xr), xr), F.mul(aF, xr)), bF)
        yr = F.sqrt(rhs)
        if yr is None:
            continue
        if rng.randrange(2) == 1:
            yr = F.neg(yr)
        R = (xr, yr)
        cand = ec_mul(F, cof, R, aF)
        if cand is None:
            continue
        # exclude <G> (n small)
        if cand in ext_mults:
            continue
        # project onto the eigenvalue-p eigenspace H = ker(pi - p):
        # for T=aG+bH, (pi-1)T=(p-1)bH; multiply by (p-1)^-1 mod n
        pi_cand = (F.frob(cand[0]), F.frob(cand[1]))
        diff = ec_add(F, pi_cand, ec_neg(F, cand), aF)
        inv_pm1 = pow((p - 1) % n, -1, n)
        Hcand = ec_mul(F, inv_pm1, diff, aF)
        if Hcand is None or Hcand in ext_mults:
            continue
        T = Hcand
    assert ec_mul(F, n, T, aF) is None
    assert T not in ext_mults
    # T lies in H = ker(pi - p): Frobenius(T) = [p]T
    frob_T = (F.frob(T[0]), F.frob(T[1]))
    assert ec_eq(frob_T, ec_mul(F, p, T, aF))
    # and T is not rational
    assert (F.frob(T[0]), F.frob(T[1])) != T

    # exhaustive E[n] enumeration: n^2 points aG+bT; check subfield degrees
    # and find the minimal d with P in E(F_{p^d}) for each nonzero b.
    if exhaustive:
        n2 = n * n
        bad_subfield_checks = 0
        independent_min_degrees = set()
        aG_list = [ec_mul(F, aa, G, aF) for aa in range(n)]
        bT_list = [ec_mul(F, bb, T, aF) for bb in range(n)]
        for aa in range(n):
            aG = aG_list[aa]
            for bb in range(n):
                bT = bT_list[bb]
                P = ec_add(F, aG, bT, aF)
                if P is None:
                    continue  # O is fixed by every Frobenius
                # check Frobenius^d(P) == P for d=1..k-1
                fixed_ds = []
                xP, yP = P
                xd, yd = xP, yP
                for d in range(1, k):
                    xd = F.frob(xd)
                    yd = F.frob(yd)
                    if xd == xP and yd == yP:
                        fixed_ds.append(d)
                if bb == 0:
                    # rational multiples: fixed already at d=1
                    if 1 not in fixed_ds:
                        bad_subfield_checks += 1
                else:
                    # no proper d < k may fix P
                    if fixed_ds:
                        bad_subfield_checks += 1
                    independent_min_degrees.add(k)
        # x-degree of T (same for all nonzero bT up to Frobenius? record T)
        xdeg = k
        xd = T[0]
        for d in range(1, k + 1):
            if F.frob_pow(T[0], d) == T[0]:
                xdeg = d
                break
        assert bad_subfield_checks == 0, (label, "subfield check failed")
        assert independent_min_degrees == {k}
    else:
        xdeg = None

    # also count fixed points of pi^d in E[n] for each d<k: should be n
    # (computed from the algebra: b*(p^d-1)=0 mod n; check directly on T)
    fixed_counts = []
    for d in range(1, k):
        assert (pow(p, d, n) - 1) % n != 0
        fixed_counts.append(n)

    # ---- Weil pairing ----
    zeta_W = weil_pairing(F, n, G, T, aF)
    assert F.pow(zeta_W, n) == F.one and zeta_W != F.one
    # primitive: n prime so != 1 suffices; check frobenius orbit length k
    w_deg, w_orbit = minimal_poly_degree(F, zeta_W)
    assert w_deg == k, (label, "Weil value degree != k", w_deg)
    # bilinearity / DLP reduction checks e_n([x]G, T)=zeta^x
    for x in [2, 3, 5, 7, 11, n - 1]:
        if x >= n:
            continue
        Qx = ec_mul(F, x, G, aF)
        lhs = weil_pairing(F, n, Qx, T, aF)
        assert lhs == F.pow(zeta_W, x), (label, "Weil bilinearity failed", x)
        # e_n(G, [x]T) too
        xT = ec_mul(F, x, T, aF)
        lhs2 = weil_pairing(F, n, G, xT, aF)
        assert lhs2 == F.pow(zeta_W, x), (label, "Weil bilinearity Q failed", x)
    # e_n([a]G, [b]T)=zeta^{ab}
    for aa, bb in [(3, 5), (7, 11), (n - 3, n - 5)]:
        aa %= n
        bb %= n
        if aa == 0 or bb == 0:
            continue
        lhs = weil_pairing(F, n, ec_mul(F, aa, G, aF), ec_mul(F, bb, T, aF), aF)
        assert lhs == F.pow(zeta_W, (aa * bb) % n)
    # e_n(T,G) = zeta^{-1}
    assert weil_pairing(F, n, T, G, aF) == F.inv(zeta_W)
    # rational pairs e_n(G, aG) should be 1 where Miller evaluation is defined
    # (Q in the divisor support of f_{n,G} or f_{n,aG} gives 0/0, skipped)
    rational_weil = []
    rational_weil_skipped = 0
    for aa in range(2, n):
        Qa = ec_mul(F, aa, G, aF)
        try:
            val = weil_pairing(F, n, G, Qa, aF)
            rational_weil.append(val)
        except ZeroDivisionError:
            rational_weil_skipped += 1
    assert all(v == F.one for v in rational_weil)
    rational_weil_all_one = all(v == F.one for v in rational_weil)

    # ---- reduced Tate pairing ----
    zeta_T = tate_pairing_reduced(F, n, G, T, aF)
    assert F.pow(zeta_T, n) == F.one and zeta_T != F.one
    t_deg, t_orbit = minimal_poly_degree(F, zeta_T)
    assert t_deg == k, (label, "Tate value degree != k", t_deg)
    # trivial on rational Q=aG (a != 1 where Q != P? f_{n,G}(G) is zero/support;
    # use a=2..n-1)
    rational_tate = []
    rational_tate_skipped = 0
    rat_defined_aa = None
    for aa in range(2, n):
        Qa = ec_mul(F, aa, G, aF)
        try:
            val = tate_pairing_reduced(F, n, G, Qa, aF)
            rational_tate.append(val)
            if rat_defined_aa is None:
                rat_defined_aa = aa
        except ZeroDivisionError:
            rational_tate_skipped += 1
    assert all(v == F.one for v in rational_tate)
    # t_n(G, aG+bT) = zeta_T^b for b != 0 (Q independent of G -> no Miller
    # divisor-support degeneracy)
    for aa, bb in [(0, 1), (3, 5), (7, 11), (n - 4, n - 3)]:
        aa %= n
        bb %= n
        if bb == 0:
            continue
        Q = ec_add(F, ec_mul(F, aa, G, aF), ec_mul(F, bb, T, aF), aF)
        lhs = tate_pairing_reduced(F, n, G, Q, aF)
        assert lhs == F.pow(zeta_T, bb % n), (label, "Tate bilinearity Q failed")
    # t_n([x]G, T) = zeta_T^x (first-argument bilinearity, direct Miller)
    for x in [2, 3, 5, 7, 11, n - 1]:
        if x >= n:
            continue
        Qx = ec_mul(F, x, G, aF)
        lhs = tate_pairing_reduced(F, n, Qx, T, aF)
        assert lhs == F.pow(zeta_T, x), (label, "Tate bilinearity P failed", x)
    # check f_{n,G}(aG) really lies in F_p for a nondegenerate rational aG
    if rat_defined_aa is not None:
        fp_check = miller(F, n, G, ec_mul(F, rat_defined_aa, G, aF), aF)
        assert F.frob(fp_check) == fp_check and fp_check != F.one
        # and its exponent (p^k-1)/n kills it because n | (p^k-1)/(p-1)
        assert F.pow(fp_check, (F.q - 1) // n) == F.one

    # relation between Weil and Tate values: both are in mu_n; report discrete log
    # c with zeta_T = zeta_W^c by brute force (n small)
    rel_c = None
    cur = F.one
    for c in range(n):
        if cur == zeta_T:
            rel_c = c
            break
        cur = F.mul(cur, zeta_W)
    assert rel_c is not None

    # x-coordinate degree of T (for even k expected k/2, for odd k expected k)
    xdeg_T = k
    for d in range(1, k + 1):
        if F.frob_pow(T[0], d) == T[0]:
            xdeg_T = d
            break
    if k % 2 == 0:
        assert F.is_in_subfield(T[0], k // 2)
        assert xdeg_T == k // 2
    else:
        assert xdeg_T == k

    # subfield / no order-n elements checks: for d<k, n does not divide p^d-1
    subfield_trivial = []
    for d in range(1, k):
        assert (pow(p, d, n) - 1) % n != 0
        assert (pow(p, d) - 1) % n != 0
        subfield_trivial.append(True)

    # cost figures
    bits_pk = k * math.log2(p)
    bits_rho = 0.5 * math.log2(n)
    dt = time.time() - t0
    res = dict(label=label, p=p, n=n, t=t_trace, k=k, a=a, b=b, f=f, G=Gp,
               zeta_W=zeta_W, zeta_T=zeta_T, w_deg=w_deg, t_deg=t_deg,
               xdeg_T=xdeg_T, rel_c=rel_c, Nk=Nk, cof=cof, attempts=attempts,
               bits_pk=bits_pk, bits_rho=bits_rho, dt=dt,
               rational_weil_count=len(rational_weil),
               rational_weil_skipped=rational_weil_skipped,
               rational_weil_all_one=rational_weil_all_one,
               rational_tate_count=len(rational_tate),
               rational_tate_skipped=rational_tate_skipped,
               fixed_counts=fixed_counts)
    if verbose:
        print(f"\n=== Fixture {label}: E: y^2=x^3+{a}x+{b} over F_{p} ===")
        print(f"  #E(F_p)=n={n} (prime), trace t={t_trace}, Hasse ok; "
              f"G={Gp}, order n verified")
        print(f"  embedding degree k=ord_n(p)={k}; irreducible f(z) over F_p: "
              f"{f} (z^{k}+... low->high)")
        print(f"  #E(F_{{p^k}})={Nk} = n^2 * {cof} (v_n=2); "
              f"T found after {attempts} random-point trials")
        print(f"  T in H=ker(pi-p): Frobenius(T)=[p]T yes; T not rational yes; "
              f"x(T) degree over F_p = {xdeg_T}")
        print(f"  exhaustive E[n] (n^2={n*n}) subfield check: every independent "
              f"point has field of definition F_{{p^{k}}} (no point fixed by "
              f"pi^d, d<k); fixed counts <G> only = {n}")
        print(f"  Weil  e_n(G,T) = {zeta_W}")
        print(f"        primitive n-th root: yes; minimal-polynomial degree "
              f"over F_p = {w_deg} (= k)")
        print(f"        e_n(G,aG)=1 for {len(rational_weil)} Miller-defined "
              f"rational a!=1 ({rational_weil_skipped} hit divisor support): "
              f"{rational_weil_all_one}")
        print(f"        e_n([x]G,T)=e_n(G,T)^x verified for x=2,3,5,7,11,n-1; "
              f"e_n(T,G)=inverse")
        print(f"  Tate  t_n(G,T) = {zeta_T}")
        print(f"        primitive n-th root: yes; minimal-polynomial degree "
              f"over F_p = {t_deg} (= k)")
        print(f"        t_n(G,aG)=1 for all {len(rational_tate)} Miller-defined "
              f"rational a (skipped {rational_tate_skipped} divisor-support); "
              f"t_n([x]G,T)=t_n(G,T)^x verified")
        print(f"        t_n(G,T) = e_n(G,T)^{rel_c} with rel_c={rel_c}")
        print(f"  proper subfields d<k: n does not divide p^d-1 (no mu_n); "
              f"E(F_{{p^d}})[n]=<G> (no new n-torsion)")
        print(f"  size: log2(p^k)={bits_pk:.1f} bits vs rho log2(sqrt(n))="
              f"{bits_rho:.1f} bits; ratio 2^{bits_pk-bits_rho:.1f}; "
              f"fixture runtime {dt:.3f}s")
    return res


def generic_table():
    print("\n=== Generic prime-order prime-field curves (from RESEARCH_LOG section 61) ===")
    print("  p      n      k=ord_n(p)   log2(p^k)     log2(sqrt(n))   ratio bits")
    for p, n, k in GENERIC:
        b_pk = k * math.log2(p)
        b_rho = 0.5 * math.log2(n)
        # verify k (n small enough for direct order loop)
        kk = mult_order(p, n)
        assert kk == k, (p, n, k, kk)
        print(f"  {p:<6} {n:<6} {k:<12} {b_pk:<13.1f} {b_rho:<15.1f} "
              f"{b_pk - b_rho:.1f}")
    # cryptographic-size illustration
    B = 256
    nbits = B
    log2_pk = (2 ** B) * B  # k ~ n ~ 2^B, so k*log2 p ~ 2^B * B
    print(f"  crypto illustration B=256: generic k~n~2^256 gives "
          f"log2(p^k)~2^256*256 = 2^{B+8} bits; rho log2(sqrt n)=128 bits")
    print(f"  (storing one F_{{p^k}} element needs ~2^{B+8} bits = 2^{B+5} bytes; "
          f"comparison: rho ~2^128 group ops)")


def small_k_prevalence():
    print("\n=== Prevalence of small embedding degree among prime-order curves p<500 ===")
    total = 0
    small = {2: 0, 3: 0, 4: 0, 6: 0, 8: 0}
    k_values = []
    for p in range(5, 500):
        if not is_prime(p):
            continue
        R = math.isqrt(4 * p)
        for t in range(-R, R + 1):
            n = p + 1 - t
            if n > 2 and n != p and is_prime(n):
                total += 1
                k = mult_order(p, n)
                k_values.append(k)
                for kk in small:
                    if k <= kk:
                        small[kk] += 1
    print(f"  total prime-order prime-field traces with p<500: {total}")
    for kk in sorted(small):
        print(f"    k <= {kk}: {small[kk]} ({100.0*small[kk]/total:.1f}%)")
    print(f"  k == 1 or 2 only tiny p (exceptions); small k<=8 are rare special "
          f"curves; typical k is a large divisor of n-1.")
    print(f"  min k={min(k_values)}, max k={max(k_values)}, "
          f"median k={sorted(k_values)[len(k_values)//2]}")


def main():
    t_start = time.time()
    print("Pairing / extension-field obstruction toy (prime-order E/F_p)")
    print("All arithmetic explicit; fixtures deliberately have small k to make "
          "F_{p^k} manageable.")
    print("Exhaustive E[n] enumeration is done for n^2 up to 197^2.")
    results = []
    for label, p, n, k, a, b in FIXTURES:
        # exhaustive E[n] enumeration for all fixtures (largest n^2 = 197^2)
        res = run_fixture(label, p, n, k, a, b, exhaustive=True)
        results.append(res)
    generic_table()
    small_k_prevalence()

    print("\n=== Summary ===")
    print("  fixture  p    n    k   log2(p^k)  log2 sqrt(n)  Weil deg  Tate deg  x(T) deg  rational pairings")
    for r in results:
        print(f"  {r['label']:<7} {r['p']:<4} {r['n']:<4} {r['k']:<3} "
              f"{r['bits_pk']:<10.1f} {r['bits_rho']:<12.1f} {r['w_deg']:<9} "
              f"{r['t_deg']:<9} {r['xdeg_T']:<9} "
              f"Weil rational({r['rational_weil_count']})={r['rational_weil_all_one']},"
              f"Tate rational({r['rational_tate_count']})=1")
    print("\n  all checks passed; total runtime %.2fs" % (time.time() - t_start))
    print("  Verdict: any nontrivial pairing with G yields a primitive n-th root")
    print("  of unity in F_{p^k}; its minimal polynomial over F_p has degree k;")
    print("  for generic prime-order curves k=ord_n(p) is huge (often ~n), so")
    print("  F_{p^k} cannot be constructed/represented cheaply. Small-k fixtures")
    print("  above are special curves (and are the known MOV-attacked family).")


if __name__ == "__main__":
    main()
