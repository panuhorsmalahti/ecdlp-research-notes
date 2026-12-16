#!/usr/bin/env python3
"""
c11_final_functional_toy.py

Deterministic exact toy checks for C11-08: reconstructing only the final
specialization functional L(H) = sum_j omega_j H(lambda_j) in Zhang's
interpolation pipeline (Sections 7, 8, 10).

All arithmetic is exact over:
  R27 = Z/27Z, and
  R   = (Z/27Z)[X]/(X^5 + 2 X^4 + 1)  (unramified GR(27,5), residue F_{3^5}),
with p=3, e=2, p^e=9, M0=p^(e+1)=27, D_w = p^e D'.

No external libraries.  Runtime target < 2 minutes.
Toy checks only; not a proof of Zhang's full Sections 7-10 pipeline.
"""

import sys
import time
import random
from math import ceil, log2

T_START = time.perf_counter()

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MESSAGES = []


def check(cond, msg="check"):
    global ASSERT_PASS, ASSERT_FAIL
    if cond:
        ASSERT_PASS += 1
    else:
        ASSERT_FAIL += 1
        FAIL_MESSAGES.append(msg)
        print("  [FAIL]", msg)
    return cond


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def info(msg):
    print(msg)


# ---------------------------------------------------------------------------
# Ring R = (Z / p^(e+1) Z)[X] / (f~); elements are tuples length m mod M.
# ---------------------------------------------------------------------------

class Ring:
    def __init__(self, p, e, m, f_lo):
        self.p = p
        self.e = e
        self.M = p ** (e + 1)
        self.m = m
        self.f_lo = [c % self.M for c in f_lo]
        self.zero = tuple([0] * m)
        self.one = tuple([1] + [0] * (m - 1))
        self._inv_cache = {}

    def from_int(self, a):
        a %= self.M
        if self.m == 1:
            return (a,)
        return (a,) + tuple([0] * (self.m - 1))

    def is_zero(self, a):
        return all(x == 0 for x in a)

    def eq(self, a, b):
        return a == b

    def add(self, a, b):
        M = self.M
        return tuple((x + y) % M for x, y in zip(a, b))

    def sub(self, a, b):
        M = self.M
        return tuple((x - y) % M for x, y in zip(a, b))

    def neg(self, a):
        M = self.M
        return tuple((-x) % M for x in a)

    def smul(self, c, a):
        M = self.M
        c %= M
        return tuple((c * x) % M for x in a)

    def mul(self, a, b):
        M = self.M
        m = self.m
        if m == 1:
            return ((a[0] * b[0]) % M,)
        tmp = [0] * (2 * m - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        tmp[i + j] += ai * bj
        flo = self.f_lo
        for k in range(2 * m - 2, m - 1, -1):
            c = tmp[k] % M
            if c:
                base = k - m
                for i in range(m):
                    tmp[base + i] -= c * flo[i]
        return tuple(tmp[i] % M for i in range(m))

    def is_unit(self, a):
        p = self.p
        return any(x % p != 0 for x in a)

    def _poly_inv_mod_p(self, a):
        """Inverse of a mod p in F_p[X]/(f); assumes a nonzero mod p."""
        p = self.p
        m = self.m
        a = tuple(x % p for x in a)
        key = a
        if key in self._inv_cache:
            return self._inv_cache[key]
        if m == 1:
            inv0 = pow(a[0], p - 2, p)
            res = (inv0,)
            self._inv_cache[key] = res
            return res

        def trim(v):
            while len(v) > 1 and v[-1] % p == 0:
                v = v[:-1]
            return [x % p for x in v]

        def divmod_poly(u, v):
            u = trim(u[:])
            v = trim(v[:])
            if len(v) == 1 and v[0] == 0:
                raise ZeroDivisionError
            invlead = pow(v[-1], p - 2, p)
            q = [0] * max(1, len(u) - len(v) + 1)
            while len(u) >= len(v) and not (len(u) == 1 and u[0] == 0):
                d = len(u) - len(v)
                coeff = (u[-1] * invlead) % p
                q[d] = coeff
                for i in range(len(v)):
                    u[d + i] = (u[d + i] - coeff * v[i]) % p
                u = trim(u)
            return trim(q), trim(u)

        def sub_poly(u, v):
            n = max(len(u), len(v))
            return trim([((u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0)) % p for i in range(n)])

        def mul_poly(u, v):
            out = [0] * (len(u) + len(v) - 1)
            for i, ui in enumerate(u):
                if ui:
                    for j, vj in enumerate(v):
                        if vj:
                            out[i + j] = (out[i + j] + ui * vj) % p
            return trim(out)

        f_poly = [c % p for c in self.f_lo] + [1]
        r0 = f_poly
        r1 = list(a)
        while len(r1) > 1 and r1[-1] % p == 0:
            r1 = r1[:-1]
        if len(r1) == 1 and r1[0] == 0:
            raise ZeroDivisionError("element not a unit mod p")
        t0 = [0]
        t1 = [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r = divmod_poly(r0, r1)
            r0, r1 = r1, r
            t0, t1 = t1, sub_poly(t0, mul_poly(q, t1))
        invc = pow(r0[0] % p, p - 2, p)
        t0 = [(x * invc) % p for x in t0]
        res = tuple((t0[i] if i < len(t0) else 0) % p for i in range(m))
        self._inv_cache[key] = res
        return res

    def inv(self, a):
        if not self.is_unit(a):
            raise ZeroDivisionError("Ring.inv called on nonunit")
        b = self._poly_inv_mod_p(a)
        p = self.p
        e = self.e
        ab = self.mul(a, b)
        x = self.sub(self.one, ab)
        term = self.one
        acc = self.one
        for _ in range(e):
            term = self.mul(term, x)
            acc = self.add(acc, term)
        return self.mul(b, acc)

    def pow(self, a, n):
        if n < 0:
            a = self.inv(a)
            n = -n
        res = self.one
        base = a
        while n > 0:
            if n & 1:
                res = self.mul(res, base)
            n >>= 1
            if n:
                base = self.mul(base, base)
        return res

    def reduce_mod_p(self, a):
        p = self.p
        return tuple(x % p for x in a)

    def coords_divisible_by(self, a, pe):
        return all(x % pe == 0 for x in a)

    def exact_div_coords(self, a, pe):
        if not self.coords_divisible_by(a, pe):
            raise ValueError("coordinate not divisible")
        return tuple(x // pe for x in a)

    def div_pe_mod_p(self, a, pe):
        """Exact coordinatewise division by p^e followed by reduction mod p."""
        if not self.coords_divisible_by(a, pe):
            return None
        p = self.p
        return tuple((x // pe) % p for x in a)


# ---------------------------------------------------------------------------
# Field k = F_{p^m}: elements are Ring tuples reduced mod p.
# ---------------------------------------------------------------------------

def k_zero(R):
    return tuple([0] * R.m)


def k_one(R):
    return tuple([1] + [0] * (R.m - 1))


def k_from_int(R, c):
    c %= R.p
    return tuple([c] + [0] * (R.m - 1))


def k_is_zero(R, a):
    return all(x % R.p == 0 for x in a)


def k_add(R, a, b):
    p = R.p
    return tuple((x + y) % p for x, y in zip(a, b))


def k_sub(R, a, b):
    p = R.p
    return tuple((x - y) % p for x, y in zip(a, b))


def k_neg(R, a):
    p = R.p
    return tuple((-x) % p for x in a)


def k_mul(R, a, b):
    return R.reduce_mod_p(R.mul(a, b))


def k_inv(R, a):
    if k_is_zero(R, a):
        raise ZeroDivisionError("k_inv(0)")
    return R.reduce_mod_p(R.inv(a))


def k_red(R, a):
    return R.reduce_mod_p(a)


# ---------------------------------------------------------------------------
# Polynomials over R and linear algebra helpers
# ---------------------------------------------------------------------------

def poly_mul_full(R, a, b):
    if not a or not b:
        return []
    out = [R.zero] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if R.is_zero(ai):
            continue
        for j, bj in enumerate(b):
            if not R.is_zero(bj):
                out[i + j] = R.add(out[i + j], R.mul(ai, bj))
    return out


def poly_eval(R, coeffs, lam):
    acc = R.zero
    for c in reversed(coeffs):
        acc = R.add(R.mul(acc, lam), c)
    return acc


def interpolate(R, xs, ys, inv_cache=None):
    """Newton interpolation over R; xs[i]-xs[j] units. Coeffs low->high, length n."""
    n = len(xs)
    a = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            key = (i, j)
            if inv_cache is not None and key in inv_cache:
                invden = inv_cache[key]
            else:
                invden = R.inv(R.sub(xs[i], xs[i - j]))
                if inv_cache is not None:
                    inv_cache[key] = invden
            a[i] = R.mul(R.sub(a[i], a[i - 1]), invden)
    res = [a[n - 1]]
    for i in range(n - 2, -1, -1):
        new = [R.zero] * (len(res) + 1)
        xi = xs[i]
        for d, c in enumerate(res):
            new[d + 1] = R.add(new[d + 1], c)
            new[d] = R.sub(new[d], R.mul(c, xi))
        new[0] = R.add(new[0], a[i])
        res = new
    return res


def build_A(R, nodes, K):
    """Explicit (K+1) x N matrix A: c = A H is interpolation + low extraction."""
    N = len(nodes)
    A = [[R.zero] * N for _ in range(K + 1)]
    for j, lam in enumerate(nodes):
        poly = [R.one]
        for m in range(N):
            if m == j:
                continue
            x = nodes[m]
            new = [R.zero] * (len(poly) + 1)
            for d, c in enumerate(poly):
                new[d + 1] = R.add(new[d + 1], c)
                new[d] = R.sub(new[d], R.mul(c, x))
            poly = new
        den = poly_eval(R, poly, lam)
        invden = R.inv(den)
        for r in range(K + 1):
            A[r][j] = R.mul(poly[r], invden)
    return A


def mat_vec_R(R, A, v):
    rows = len(A)
    cols = len(v)
    out = []
    for r in range(rows):
        acc = R.zero
        for j in range(cols):
            if not R.is_zero(A[r][j]) and not R.is_zero(v[j]):
                acc = R.add(acc, R.mul(A[r][j], v[j]))
        out.append(acc)
    return out


def row_vec_R(R, row, A):
    m = len(row)
    N = len(A[0])
    out = []
    for j in range(N):
        acc = R.zero
        for r in range(m):
            if not R.is_zero(row[r]) and not R.is_zero(A[r][j]):
                acc = R.add(acc, R.mul(row[r], A[r][j]))
        out.append(acc)
    return out


def mul_matrix(R, a):
    """m x m matrix over Z/M of multiplication by a in the power basis."""
    m = R.m
    cols = []
    for j in range(m):
        e = [0] * m
        e[j] = 1
        cols.append(R.mul(a, tuple(e)))
    return [[cols[j][i] for j in range(m)] for i in range(m)]


def flatten_R_matrix(R, A):
    """Flatten the R-linear map A to a (m*rows) x (m*cols) matrix over Z/M."""
    rows = len(A)
    N = len(A[0])
    m = R.m
    out = []
    for r in range(rows):
        blocks = [mul_matrix(R, A[r][j]) for j in range(N)]
        for i in range(m):
            row = []
            for j in range(N):
                row.extend(blocks[j][i])
            out.append(row)
    return out


def mat_vec_int(mat, v, mod):
    out = []
    for row in mat:
        acc = 0
        for a, b in zip(row, v):
            acc += a * b
        out.append(acc % mod)
    return out


def flat_R_vec(H):
    out = []
    for h in H:
        out.extend(h)
    return out


def rank_int_mod_p(mat, p):
    A = [[x % p for x in row] for row in mat]
    nr = len(A)
    if nr == 0:
        return 0
    nc = len(A[0])
    rank = 0
    for col in range(nc):
        piv = None
        for i in range(rank, nr):
            if A[i][col] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], p - 2, p)
        A[rank] = [(x * inv) % p for x in A[rank]]
        for i in range(nr):
            if i != rank and A[i][col] % p != 0:
                fac = A[i][col]
                A[i] = [(A[i][c] - fac * A[rank][c]) % p for c in range(nc)]
        rank += 1
        if rank == nr:
            break
    return rank


def k_mat_rank(R, rows):
    nr = len(rows)
    if nr == 0:
        return 0
    nc = len(rows[0])
    A = [list(row) for row in rows]
    rank = 0
    for col in range(nc):
        piv = None
        for i in range(rank, nr):
            if not k_is_zero(R, A[i][col]):
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = k_inv(R, A[rank][col])
        A[rank] = [k_mul(R, inv, x) for x in A[rank]]
        for i in range(nr):
            if i != rank and not k_is_zero(R, A[i][col]):
                fac = A[i][col]
                A[i] = [k_sub(R, A[i][c], k_mul(R, fac, A[rank][c])) for c in range(nc)]
        rank += 1
        if rank == nr:
            break
    return rank


def k_mat_vec(R, mat, v):
    out = []
    for row in mat:
        acc = k_zero(R)
        for a, b in zip(row, v):
            acc = k_add(R, acc, k_mul(R, a, b))
        out.append(acc)
    return out


def k_mat_T_vec(R, mat, v):
    """mat is nr x nc; return mat^T v in k^nc."""
    nr = len(mat)
    nc = len(mat[0])
    out = []
    for c in range(nc):
        acc = k_zero(R)
        for r in range(nr):
            acc = k_add(R, acc, k_mul(R, mat[r][c], v[r]))
        out.append(acc)
    return out


def k_null_vector(R, B):
    """One nonzero vector in right nullspace of B over k, or None."""
    nr = len(B)
    nc = len(B[0])
    M = [list(row) for row in B]
    pivots = []
    row = 0
    for col in range(nc):
        piv = None
        for i in range(row, nr):
            if not k_is_zero(R, M[i][col]):
                piv = i
                break
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = k_inv(R, M[row][col])
        M[row] = [k_mul(R, inv, x) for x in M[row]]
        for i in range(nr):
            if i != row and not k_is_zero(R, M[i][col]):
                fac = M[i][col]
                M[i] = [k_sub(R, M[i][c], k_mul(R, fac, M[row][c])) for c in range(nc)]
        pivots.append(col)
        row += 1
        if row == nr:
            break
    free = [c for c in range(nc) if c not in pivots]
    if not free:
        return None
    fc = free[0]
    vec = [k_zero(R)] * nc
    vec[fc] = k_one(R)
    for ri, pc in enumerate(pivots):
        vec[pc] = k_neg(R, M[ri][fc])
    return vec


# ---------------------------------------------------------------------------
# k-valued truncated series for substitution t(S), branch factor W(S)
# ---------------------------------------------------------------------------

def kser_mul(R, a, b, K):
    out = [k_zero(R)] * (K + 1)
    for i in range(min(K, len(a) - 1) + 1):
        if k_is_zero(R, a[i]):
            continue
        for j in range(min(K - i, len(b) - 1) + 1):
            if not k_is_zero(R, b[j]):
                out[i + j] = k_add(R, out[i + j], k_mul(R, a[i], b[j]))
    return out


def kser_inv(R, a, K):
    if k_is_zero(R, a[0]):
        raise ZeroDivisionError("kser_inv: nonunit constant")
    inv0 = k_inv(R, a[0])
    b = [k_zero(R)] * (K + 1)
    b[0] = inv0
    for n in range(1, K + 1):
        acc = k_zero(R)
        for i in range(1, n + 1):
            if i < len(a) and not k_is_zero(R, a[i]):
                acc = k_add(R, acc, k_mul(R, a[i], b[n - i]))
        b[n] = k_neg(R, k_mul(R, inv0, acc))
    return b


def build_post(R, K, Dprime):
    """
    Build the k-linear postprocessing functional gamma_base on low coefficients:
      h(t) -> h(t(S)) mod S^(K+1) -> * W(S) mod S^(K+1) -> eval S=1 -> * D(1)^(-e0).
    gamma_final = (D' mod p)^(-1) * gamma_base.
    t(S) = -S + O(S^2).  Branch factor from eq. (branch) with one column:
      D(S)=1+S, e0=1, y=0, Y+=1+S, Y-=2+S^2 (mod S^(K+1)).
    """
    kz = k_zero(R)
    k1 = k_one(R)
    k2 = k_from_int(R, 2)
    # t(S)
    t = [kz] * (K + 1)
    if K >= 1:
        t[1] = k_neg(R, k1)
    for r in range(2, K + 1):
        coords = [0] * R.m
        coords[0] = (r * r + 1) % R.p
        if R.m > 1:
            coords[1] = r % R.p
        if R.m > 2:
            coords[2] = (2 * r + 1) % R.p
        t[r] = tuple(coords)
    # T[m][r] = [S^m] t(S)^r
    T = [[kz] * (K + 1) for _ in range(K + 1)]
    cur = [kz] * (K + 1)
    cur[0] = k1
    for r in range(K + 1):
        if r > 0:
            cur = kser_mul(R, cur, t, K)
        for m in range(K + 1):
            T[m][r] = cur[m]
    # D(S)=1+S, Y+=1+S, Y-=2+S^2, y=0, e0=1
    D = [kz] * (K + 1)
    D[0] = k1
    if K >= 1:
        D[1] = k1
    Yplus = [kz] * (K + 1)
    Yplus[0] = k1
    if K >= 1:
        Yplus[1] = k1
    Yminus = [kz] * (K + 1)
    Yminus[0] = k2
    if K >= 2:
        Yminus[2] = k1
    y = [kz] * (K + 1)
    num = [k_sub(R, y[i], Yminus[i]) for i in range(K + 1)]
    den = [k_sub(R, Yplus[i], Yminus[i]) for i in range(K + 1)]
    ratio = kser_mul(R, num, kser_inv(R, den, K), K)
    W = kser_mul(R, D, ratio, K)  # D(S)^{e0}, e0=1
    # mu = D(1)^(-e0)
    D1 = kz
    for c in D:
        D1 = k_add(R, D1, c)
    mu = k_inv(R, D1)
    # gamma_base = mu * (1^T M_W T)
    v = [kz] * (K + 1)
    for l in range(K + 1):
        acc = kz
        for q in range(0, K - l + 1):
            acc = k_add(R, acc, W[q])
        v[l] = acc
    gamma_base = []
    for r in range(K + 1):
        acc = kz
        for l in range(K + 1):
            acc = k_add(R, acc, k_mul(R, v[l], T[l][r]))
        gamma_base.append(k_mul(R, mu, acc))
    Dinv = k_inv(R, k_from_int(R, Dprime % R.p))
    gamma_final = [k_mul(R, Dinv, g) for g in gamma_base]
    return {
        "t": t, "T": T, "W": W, "D": D, "mu": mu, "Dinv": Dinv,
        "gamma_base": gamma_base, "gamma_final": gamma_final,
    }


def apply_post_direct(R, K, post, h):
    T = post["T"]
    W = post["W"]
    mu = post["mu"]
    g = [k_zero(R)] * (K + 1)
    for m in range(K + 1):
        acc = k_zero(R)
        for r in range(K + 1):
            acc = k_add(R, acc, k_mul(R, T[m][r], h[r]))
        g[m] = acc
    prod = kser_mul(R, W, g, K)
    s = k_zero(R)
    for c in prod:
        s = k_add(R, s, c)
    return k_mul(R, mu, s)


def gamma_dot(R, gamma, vec):
    acc = k_zero(R)
    for a, b in zip(gamma, vec):
        acc = k_add(R, acc, k_mul(R, a, b))
    return acc


# ---------------------------------------------------------------------------
# Series over R for the Example 6.2 / B3-1 cleared-sum fixture
# ---------------------------------------------------------------------------

def s_add(R, a, b):
    return [R.add(x, y) for x, y in zip(a, b)]


def s_mul(R, a, b, K):
    out = [R.zero] * (K + 1)
    for i in range(min(K, len(a) - 1) + 1):
        if R.is_zero(a[i]):
            continue
        for j in range(min(K - i, len(b) - 1) + 1):
            if not R.is_zero(b[j]):
                out[i + j] = R.add(out[i + j], R.mul(a[i], b[j]))
    return out


def s_inv(R, a, K):
    inv0 = R.inv(a[0])
    b = [R.zero] * (K + 1)
    b[0] = inv0
    for n in range(1, K + 1):
        acc = R.zero
        for i in range(1, n + 1):
            if i < len(a) and not R.is_zero(a[i]):
                acc = R.add(acc, R.mul(a[i], b[n - i]))
        b[n] = R.neg(R.mul(inv0, acc))
    return b


def s_pow_unit(R, a, n, K):
    if n == 0:
        res = [R.zero] * (K + 1)
        res[0] = R.one
        return res
    if n < 0:
        a = s_inv(R, a, K)
        n = -n
    res = [R.zero] * (K + 1)
    res[0] = R.one
    base = a[:K + 1]
    while n > 0:
        if n & 1:
            res = s_mul(R, res, base, K)
        n >>= 1
        if n:
            base = s_mul(R, base, base, K)
    return res


def nodes_for(R, N):
    p = R.p
    m = R.m
    total = p ** m - 1
    if N > total:
        raise ValueError(f"need {N} nodes but residue field has only {total} nonzero elements")
    out = []
    idx = 1
    while len(out) < N:
        t = idx
        digs = []
        for _ in range(m):
            digs.append(t % p)
            t //= p
        out.append(tuple(digs))
        idx += 1
    return out


def enumerate_example62():
    from itertools import product
    w_clear = {0: 3, 2: -45, 66: 1}
    counts = {}
    totals = {0: 0, 2: 0, 66: 0}
    for v1, v2, w1, w2 in product(range(-8, 9), repeat=4):
        Rv = v1 * v1 + v2 * v2 + w1 * w1 + w2 * w2
        if Rv not in w_clear:
            continue
        lbl = ((v1 + 2 * w1) % 5, (v2 + 2 * w2) % 5)
        arr = counts.setdefault(lbl, {0: 0, 2: 0, 66: 0})
        arr[Rv] += 1
        totals[Rv] += 1
    return {"w_clear": w_clear, "counts": counts, "totals": totals}


def b31_direct_counts():
    """Distribution over (P,E) for two-level Example 6.2 labels, weight 1 per label pair."""
    counts = {}
    total_terms = 0
    for d10 in range(5):
        for d20 in range(5):
            for d11 in range(5):
                for d21 in range(5):
                    for z in (-1, 0, 1):
                        P = d10 * d11 + z
                        E = z * z
                        counts[(P, E)] = counts.get((P, E), 0) + 1
                        total_terms += 1
    return counts, total_terms


def compute_S_dir(R, K, counts_pe, x_el):
    U0 = [R.zero] * (K + 1)
    U0[0] = R.one
    if K >= 1:
        U0[1] = R.one
    if K >= 2:
        U0[2] = R.smul(3, x_el)
    S = [R.zero] * (K + 1)
    for (P, E), cnt in sorted(counts_pe.items()):
        term = s_pow_unit(R, U0, P, K)
        term = [R.smul(cnt % R.M, c) for c in term]
        shifted = [R.zero] * (K + 1)
        for i in range(K + 1 - E):
            shifted[i + E] = term[i]
        S = s_add(R, S, shifted)
    return S


# ---------------------------------------------------------------------------
# Random helpers
# ---------------------------------------------------------------------------

def rand_R(R, rng, unit=False, nonzero=False):
    while True:
        coords = tuple(rng.randrange(R.M) for _ in range(R.m))
        if nonzero and all(c == 0 for c in coords):
            continue
        if unit and not R.is_unit(coords):
            continue
        return coords


def rand_k(R, rng, nonzero=False):
    while True:
        coords = tuple(rng.randrange(R.p) for _ in range(R.m))
        if nonzero and all(c == 0 for c in coords):
            continue
        return coords


# ---------------------------------------------------------------------------
# Ordinary and transposed pipeline scalar evaluations
# ---------------------------------------------------------------------------

def ordinary_scalar_from_c(R, c, K, Dprime, post, pe=9):
    d = []
    for cr in c:
        q = R.div_pe_mod_p(cr, pe)
        if q is None:
            return None, None
        d.append(q)
    Dinv = post["Dinv"]
    h = [k_mul(R, Dinv, q) for q in d]
    y = apply_post_direct(R, K, post, h)
    return y, (d, h)


def transposed_scalar_from_H(R, omega, H, pe=9):
    acc = R.zero
    for oj, hj in zip(omega, H):
        acc = R.add(acc, R.mul(oj, hj))
    q = R.div_pe_mod_p(acc, pe)
    return q, acc


def build_K_info(R, K, Dprimes=(1, 2)):
    N = K + 4
    nodes = nodes_for(R, N)
    A = build_A(R, nodes, K)
    A_k = [[k_red(R, A[r][j]) for j in range(N)] for r in range(K + 1)]
    posts = {D: build_post(R, K, D) for D in Dprimes}
    omegas = {}
    for D in Dprimes:
        gamma_final = posts[D]["gamma_final"]
        # gamma_final coordinates are tuples mod p, valid R elements (lifted by 0..p-1)
        omegas[D] = row_vec_R(R, gamma_final, A)
    return {
        "K": K, "N": N, "nodes": nodes, "A": A, "A_k": A_k,
        "inv_cache": {}, "posts": posts, "omegas": omegas,
    }


# ---------------------------------------------------------------------------
# Main test suite
# ---------------------------------------------------------------------------

def main():
    rng = random.Random(20261216)

    # =====================================================================
    section("SETUP: rings, irreducible f mod 3, Example 6.2 counts")
    # =====================================================================
    R27 = Ring(3, 2, 1, [0])
    # f(X)=X^5+2X^4+1 mod 3; coefficient list low->high [1,0,0,0,2,1]
    f_mod3 = [1, 0, 0, 0, 2, 1]

    def trim_p(v):
        while len(v) > 1 and v[-1] % 3 == 0:
            v = v[:-1]
        return [x % 3 for x in v]

    def mod_p(a, f):
        a = trim_p(a[:])
        f = trim_p(f)
        while len(a) >= len(f) and not (len(a) == 1 and a[0] == 0):
            d = len(a) - len(f)
            c = (a[-1] * pow(f[-1], 1, 3)) % 3  # f monic
            for i in range(len(f)):
                a[d + i] = (a[d + i] - c * f[i]) % 3
            a = trim_p(a)
        return a

    def mul_p(a, b, f):
        out = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        out[i + j] = (out[i + j] + ai * bj) % 3
        return mod_p(out, f)

    def pow_p(a, n, f):
        res = [1]
        base = mod_p(a, f)
        while n > 0:
            if n & 1:
                res = mul_p(res, base, f)
            n >>= 1
            if n:
                base = mul_p(base, base, f)
        return res

    def gcd_p(a, b):
        a = trim_p(a[:])
        b = trim_p(b[:])
        while not (len(b) == 1 and b[0] == 0):
            r = mod_p(a, b)
            a, b = b, r
        return a

    no_roots = all(sum(c * pow(x, i, 3) for i, c in enumerate(f_mod3)) % 3 != 0 for x in range(3))
    x3 = pow_p([0, 1], 3, f_mod3)
    d1 = x3[:]
    if len(d1) < 2:
        d1 = d1 + [0] * (2 - len(d1))
    d1[1] = (d1[1] - 1) % 3
    g1 = gcd_p(d1, f_mod3)
    x9 = pow_p([0, 1], 9, f_mod3)
    d2 = x9[:]
    if len(d2) < 2:
        d2 = d2 + [0] * (2 - len(d2))
    d2[1] = (d2[1] - 1) % 3
    g2 = gcd_p(d2, f_mod3)
    check(no_roots and len(g1) == 1 and len(g2) == 1, "f mod 3 = X^5+2X^4+1 should be irreducible")
    R = Ring(3, 2, 5, [1, 0, 0, 0, 2])
    check(R.M == 27 and R.p == 3 and R.e == 2 and R.m == 5, "GR(27,5) ring parameters")
    check(R27.M == 27 and R27.m == 1, "Z/27 ring parameters")
    info("R27 = Z/27Z (p=3,e=2,M0=27,m=1, nonzero residues in F_3: 2)")
    info("R   = (Z/27Z)[X]/(X^5+2X^4+1) mod 3 irreducible; residue field F_{3^5}, 242 nonzero residues")
    info("toy truncation K in {4,8,16}; node counts N = K+4 = {8,12,20}")

    ex = enumerate_example62()
    check(ex["totals"] == {0: 1, 2: 24, 66: 1152}, "Example 6.2 tuple totals")
    check(len(ex["counts"]) == 25, "Example 6.2 all 25 residue labels")
    zero_counts = ex["counts"][(0, 0)]
    check(zero_counts == {0: 1, 2: 0, 66: 0}, "Example 6.2 zero label counts")
    non_labels_ok = all(
        a == {0: 0, 2: 1, 66: 48}
        for lbl, a in ex["counts"].items() if lbl != (0, 0)
    )
    check(non_labels_ok, "Example 6.2 nonzero labels all (0,1,48)")
    cleared_ok = all(
        3 * a[0] - 45 * a[2] + a[66] == 3
        for a in ex["counts"].values()
    )
    check(cleared_ok, "Example 6.2 cleared sum 3 for all 25 labels")
    info("Example 6.2 enumeration: counts by R = {0:1, 2:24, 66:1152}; 25 labels; cleared weights (3,-45,1)")
    info("  zero label (a0,a2,a66)=(1,0,0); all 24 nonzero labels (0,1,48); cleared sum 3 every label")
    info("  two levels: D_w=3*3=9=3^2, D'=1, p^e=9, M0=27")

    counts_pe, total_b31_terms = b31_direct_counts()
    check(total_b31_terms == 1875, "B3-1 domain term count 625*3=1875")
    check(len(counts_pe) == 25, "B3-1 distinct (P,E) pairs = 25")

    # =====================================================================
    section("EXPLICIT MATRICES AND TRANSPOSED WEIGHTS FOR K=4,8,16")
    # =====================================================================
    infos = {}
    for K in (4, 8, 16):
        N = K + 4
        inf = build_K_info(R, K, (1, 2))
        infos[K] = inf
        nodes = inf["nodes"]
        A = inf["A"]
        A_k = inf["A_k"]
        # ranks
        rank_k = k_mat_rank(R, A_k)
        rank_AT_k = k_mat_rank(R, [list(col) for col in zip(*A_k)])
        flatA = flatten_R_matrix(R, A)
        rank_flat = rank_int_mod_p(flatA, R.p)
        check(rank_k == K + 1, f"K={K}: rank_k(A) should be K+1")
        check(rank_AT_k == K + 1, f"K={K}: rank_k(A^T) should be K+1")
        check(rank_flat == R.m * (K + 1), f"K={K}: flattened Z/27 rank mod 3 should be 5(K+1)")
        # flattened matrix-vector agreement on 3 random H
        flat_ok = True
        for _ in range(3):
            H = [rand_R(R, rng) for _ in range(N)]
            lhs = mat_vec_int(flatA, flat_R_vec(H), R.M)
            rhs = flat_R_vec(mat_vec_R(R, A, H))
            if lhs != rhs:
                flat_ok = False
        check(flat_ok, f"K={K}: flattened Z/27 matrix matches R matrix on random H")
        # transpose identity omega = A^T tilde gamma on 3 random H
        trans_ok = True
        for D in (1, 2):
            post = inf["posts"][D]
            tilde = post["gamma_final"]
            omega = inf["omegas"][D]
            for _ in range(3):
                H = [rand_R(R, rng) for _ in range(N)]
                c = mat_vec_R(R, A, H)
                lhs = R.zero
                for g, cr in zip(tilde, c):
                    lhs = R.add(lhs, R.mul(g, cr))
                rhs = R.zero
                for oj, hj in zip(omega, H):
                    rhs = R.add(rhs, R.mul(oj, hj))
                if lhs != rhs:
                    trans_ok = False
        check(trans_ok, f"K={K}: transpose identity tilde_gamma^T A H = omega^T H")
        # low matrix vs full Newton interpolation on 2 random H
        low_ok = True
        for _ in range(2):
            H = [rand_R(R, rng) for _ in range(N)]
            full = interpolate(R, nodes, H, inf["inv_cache"])
            c = mat_vec_R(R, A, H)
            if any(full[r] != c[r] for r in range(K + 1)):
                low_ok = False
        check(low_ok, f"K={K}: A H equals low K+1 coefficients of full interpolation")
        # postprocessing direct vs gamma_base dot h on 2 random h
        post_ok = True
        for D in (1, 2):
            post = inf["posts"][D]
            for _ in range(2):
                h = [rand_k(R, rng) for _ in range(K + 1)]
                y1 = apply_post_direct(R, K, post, h)
                y2 = gamma_dot(R, post["gamma_base"], h)
                if y1 != y2:
                    post_ok = False
        check(post_ok, f"K={K}: postprocessing series map equals gamma_base dot h")
        # weight support for actual pipeline
        omega1 = inf["omegas"][1]
        supp_modp = sum(1 for w in omega1 if not k_is_zero(R, k_red(R, w)))
        supp_modM = sum(1 for w in omega1 if not R.is_zero(w))
        check(supp_modM == N, f"K={K}: lifted pipeline weights should have full support N mod 27")
        check(supp_modp >= N - K, f"K={K}: mod-3 weight support must satisfy lower bound N-K")
        inf["supp_modp"] = supp_modp
        inf["supp_modM"] = supp_modM
        info(f"K={K:2d}, N={N:2d}: A is {K+1}x{N} over R; flattened over Z/27 is {5*(K+1)}x{5*N}; "
             f"rank_k(A)={rank_k}, rank_k(A^T)={rank_AT_k}, rank_F3(flat A)={rank_flat}")
        info(f"          actual omega (D'=1): support mod 3 = {supp_modp}/{N}, support mod 27 = {supp_modM}/{N}")

    # Pure Z/27 (m=1, F_3): max unit-difference N = 2, so only K=1 matrix is feasible.
    nodes27m = nodes_for(R27, 2)
    check([x[0] for x in nodes27m] == [1, 2], "Z/27 nodes 1,2 distinct nonzero mod 3")
    A27m = build_A(R27, nodes27m, 1)
    flatA27m = flatten_R_matrix(R27, A27m)
    check(rank_int_mod_p(flatA27m, 3) == 2, "Z/27 K=1,N=2 flattened matrix rank 2 mod 3")
    post27m = build_post(R27, 1, 1)
    omega27m = row_vec_R(R27, post27m["gamma_final"], A27m)
    z27_ok = 0
    for _ in range(3):
        poly = [R27.smul(9, rand_R(R27, rng)), R27.smul(9, rand_R(R27, rng))]
        H = [poly_eval(R27, poly, lam) for lam in nodes27m]
        full = interpolate(R27, nodes27m, H, {})
        check(full == poly, "Z/27 K=1,N=2 interpolation recovers degree<2 poly")
        c = mat_vec_R(R27, A27m, H)
        y_ord, _ = ordinary_scalar_from_c(R27, c, 1, 1, post27m)
        y_tr, _ = transposed_scalar_from_H(R27, omega27m, H)
        check(y_ord is not None and y_ord == y_tr, "Z/27 K=1,N=2 ordinary=transposed")
        if y_ord == y_tr:
            z27_ok += 1
    check(z27_ok == 3, "Z/27 K=1,N=2 random polynomials all agree")
    info("Pure Z/27 (m=1): unit-difference N<=2 (F_3 has 2 nonzero residues); K=1,N=2 matrix 2x2,")
    info(f"  flattened rank 2; omega support mod27={sum(1 for w in omega27m if not R27.is_zero(w))}/2; "
         f"random polys ordinary=transposed: {z27_ok}/3")
    info("  K=4,8,16 with N=K+4 requires >2 nonzero residues, hence GR(27,5) above.")

    # =====================================================================
    section("RANDOM POLYNOMIALS: ORDINARY vs TRANSPOSED (low coeffs divisible by 9)")
    # =====================================================================
    random_summary = {}
    n_polys_per_pair = 6
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        nodes = inf["nodes"]
        A = inf["A"]
        odd_ok_total = 0
        eq_count = 0
        num_relation_count = 0
        total_polys = 0
        high_nondiv_count = 0
        for D in (1, 2):
            post = inf["posts"][D]
            omega = inf["omegas"][D]
            gamma_final = post["gamma_final"]
            for _ in range(n_polys_per_pair):
                total_polys += 1
                # low coefficients divisible by 9; high coefficients arbitrary, K+1 unit
                poly = [R.zero] * N
                for r in range(K + 1):
                    poly[r] = R.smul(9, rand_R(R, rng))
                for r in range(K + 1, N):
                    poly[r] = rand_R(R, rng)
                poly[K + 1] = rand_R(R, rng, unit=True)
                if any(not R.coords_divisible_by(poly[r], 9) for r in range(K + 1, N)):
                    high_nondiv_count += 1
                H = [poly_eval(R, poly, lam) for lam in nodes]
                # full interpolation recovers polynomial
                full = interpolate(R, nodes, H, inf["inv_cache"])
                check(all(full[i] == poly[i] for i in range(N)),
                      f"K={K} D'={D}: full interpolation recovers random poly")
                c = mat_vec_R(R, A, H)
                low_ok = all(c[r] == poly[r] for r in range(K + 1))
                check(low_ok, f"K={K} D'={D}: A H = low coeffs of random poly")
                eq_count += K + 1
                # ordinary
                y_ord, details = ordinary_scalar_from_c(R, c, K, D, post)
                check(y_ord is not None, f"K={K} D'={D}: ordinary division defined")
                # transposed
                y_tr, acc = transposed_scalar_from_H(R, omega, H)
                check(y_tr is not None, f"K={K} D'={D}: transposed division defined")
                check(y_ord == y_tr, f"K={K} D'={D}: ordinary and transposed scalar outputs agree")
                # direct expected post applied to divided low coeffs
                d_direct = [R.div_pe_mod_p(poly[r], 9) for r in range(K + 1)]
                h_direct = [k_mul(R, post["Dinv"], q) for q in d_direct]
                y_dir = apply_post_direct(R, K, post, h_direct)
                check(y_ord == y_dir, f"K={K} D'={D}: ordinary matches direct expected scalar")
                # numerator relation
                rhs = R.zero
                for g, cr in zip(gamma_final, c):
                    rhs = R.add(rhs, R.mul(g, cr))
                check(acc == rhs, f"K={K} D'={D}: accumulated numerator equals tilde_gamma^T c")
                num_relation_count += 1
                if y_ord == y_tr:
                    odd_ok_total += 1
        check(high_nondiv_count == total_polys, f"K={K}: all random polys have high coeff not divisible by 9")
        random_summary[K] = {
            "total_polys": total_polys,
            "D1_polys": n_polys_per_pair,
            "D2_polys": n_polys_per_pair,
            "agree": odd_ok_total,
            "coeff_checks": eq_count,
            "high_nondiv": high_nondiv_count,
        }
        info(f"K={K:2d}: random valid polynomials = {total_polys} "
             f"({n_polys_per_pair} with D'=1, {n_polys_per_pair} with D'=2); "
             f"ordinary=transposed scalar agreements = {odd_ok_total}/{total_polys}; "
             f"high-degree coeff not divisible by 9 in {high_nondiv_count}/{total_polys}; "
             f"low coefficient equality checks = {eq_count}")

    # =====================================================================
    section("ACTUAL CLEARED-SUM FIXTURE (Example 6.2 / B3-1 style, GR(27,5))")
    # =====================================================================
    x_el = tuple([0, 1, 0, 0, 0])
    fixture_summary = {}
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        nodes = inf["nodes"]
        A = inf["A"]
        post = inf["posts"][1]
        omega = inf["omegas"][1]
        S_dir = compute_S_dir(R, K, counts_pe, x_el)
        low_cleared = [R.smul(9, c) for c in S_dir]
        div_ok = all(R.coords_divisible_by(c, 9) for c in low_cleared)
        check(div_ok, f"K={K}: actual cleared low coeffs divisible by 9")
        # low coefficients of H_can mod 3
        S_mod3 = [R.reduce_mod_p(c) for c in S_dir]
        # polynomial with actual cleared low part and high coeffs NOT divisible by 9
        poly = [R.zero] * N
        for r in range(K + 1):
            poly[r] = low_cleared[r]
        for r in range(K + 1, N):
            poly[r] = rand_R(R, rng)
        poly[K + 1] = rand_R(R, rng, unit=True)
        high_unit_non9 = not R.coords_divisible_by(poly[K + 1], 9) and not R.coords_divisible_by(poly[K + 1], 3)
        check(high_unit_non9, f"K={K}: fixture high-degree coefficient not divisible by 9 or 3")
        H = [poly_eval(R, poly, lam) for lam in nodes]
        # full interpolation
        full = interpolate(R, nodes, H, inf["inv_cache"])
        check(all(full[i] == poly[i] for i in range(N)), f"K={K}: fixture full interpolation exact")
        # node values not all divisible by 9 / by 3
        nodes_nondiv9 = sum(1 for h in H if not R.coords_divisible_by(h, 9))
        nodes_nondiv3 = sum(1 for h in H if not R.coords_divisible_by(h, 3))
        check(nodes_nondiv9 > 0, f"K={K}: fixture has node values not divisible by 9")
        check(nodes_nondiv3 > 0, f"K={K}: fixture has node values not divisible by 3")
        c = mat_vec_R(R, A, H)
        c_low_ok = all(c[r] == low_cleared[r] for r in range(K + 1))
        check(c_low_ok, f"K={K}: fixture A H equals cleared low coefficients")
        y_ord, details = ordinary_scalar_from_c(R, c, K, 1, post)
        check(y_ord is not None, f"K={K}: fixture ordinary division defined")
        # recovered low coeffs mod 3 must equal direct H_can mod 3
        d_ord = details[0]
        d_ok = all(d_ord[r] == S_mod3[r] for r in range(K + 1))
        check(d_ok, f"K={K}: fixture ordinary recovered low coeffs match direct H_can mod 3")
        y_tr, acc = transposed_scalar_from_H(R, omega, H)
        check(y_tr is not None, f"K={K}: fixture transposed division defined")
        check(y_ord == y_tr, f"K={K}: fixture ordinary and transposed scalar outputs agree")
        y_dir = apply_post_direct(R, K, post, S_mod3)
        check(y_ord == y_dir, f"K={K}: fixture ordinary scalar equals direct post(H_can mod 3)")
        check(y_tr == y_dir, f"K={K}: fixture transposed scalar equals direct post(H_can mod 3)")
        # late-division controls: node values and individual terms
        late_node_fail = sum(1 for h in H if R.div_pe_mod_p(h, 9) is None)
        term_fail = 0
        for oj, hj in zip(omega, H):
            if R.div_pe_mod_p(R.mul(oj, hj), 9) is None:
                term_fail += 1
        check(late_node_fail > 0, f"K={K}: early division at nodes fails on some node")
        check(term_fail > 0, f"K={K}: dividing individual omega_j H_j terms by 9 fails on some term")
        fixture_summary[K] = {
            "N": N, "nodes_nondiv9": nodes_nondiv9, "nodes_nondiv3": nodes_nondiv3,
            "term_fail": term_fail, "div_ok": div_ok, "y_ok": y_ord == y_tr == y_dir,
        }
        info(f"K={K:2d}, N={N:2d}: B3-1 distinct (P,E)={len(counts_pe)}, 1875 label-pair*z terms; "
             f"low=9*S_dir divisible by 9: {div_ok}; recovered mod3 matches direct: {d_ok}")
        info(f"          fixture high coeff at t^{K+1} unit non-div by 9: True; "
             f"nodes not div by 9: {nodes_nondiv9}/{N}; not div by 3: {nodes_nondiv3}/{N}; "
             f"early node div9 failures: {late_node_fail}/{N}; individual-term div9 failures: {term_fail}/{N}")
        info(f"          ordinary=transposed=direct post scalar: {y_ord == y_tr == y_dir}")

    # =====================================================================
    section("HIGH-DEGREE COEFFICIENTS NOT DIVISIBLE BY p^e (Example 7.1 analog)")
    # =====================================================================
    # Scalar Z/27 illustration: node value of P(t)=9+t^2 at t=1 is 10, not div by 3.
    # (Exact interpolation of a degree-2 polynomial with unit node differences needs N>=3
    # distinct nonzero residues; F_3 has only 2, so the pipeline test uses GR(27,5) below.)
    R27_ok = R27.from_int(9)
    H27_at1 = R27.add(R27_ok, R27.pow(R27.one, 2))
    check(H27_at1 == R27.from_int(10), "Z/27 9+t^2 value at t=1 equals 10")
    check(not R27.coords_divisible_by(H27_at1, 3), "Z/27 9+t^2 node value not divisible by 3")
    check(3 ** 1 - 1 == 2, "F_3 has only 2 nonzero residues, so K=4,8,16 needs extension GR(27,5)")
    # Z/9 Zhang Example 7.1 literal node value: P(t)=3+t^{K+1} at t=1 gives 4 mod 9.
    R9_check = Ring(3, 1, 1, [0])
    for K_ex in (1, 2, 4):
        P_at1 = R9_check.add(R9_check.from_int(3), R9_check.one)
        check(P_at1 == R9_check.from_int(4), f"Z/9 3+t^{K_ex+1} value at t=1 equals 4")
        check(not R9_check.coords_divisible_by(P_at1, 3), f"Z/9 3+t^{K_ex+1} node value not divisible by 3")
    info("Z/27: P(t)=9+t^2, node value at t=1 is 10 mod 27, not div by 3; low coeffs (9,0) div by 9.")
    info("  F_3 has only 2 nonzero residues, so pure Z/27 allows unit-difference N<=2;")
    info("  K=4,8,16 pipeline matrices therefore use GR(27,5) (242 nonzero residues).")
    info("Z/9:  P(t)=3+t^{K+1} at t=1 gives 4 mod 9, not div by 3 (Zhang Example 7.1 illustration).")

    # Over GR(27,5) K=4,8,16: P(t)=9 + t^{K+1} (t^{K+1} unit; N=K+4 > K+1)
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        nodes = inf["nodes"]
        A = inf["A"]
        post = inf["posts"][1]
        omega = inf["omegas"][1]
        poly_hi = [R.zero] * N
        poly_hi[0] = R.from_int(9)
        poly_hi[K + 1] = R.one
        H_hi = [poly_eval(R, poly_hi, lam) for lam in nodes]
        c_hi = mat_vec_R(R, A, H_hi)
        check(all(c_hi[r] == poly_hi[r] for r in range(K + 1)), f"GR K={K} 9+t^{K+1} low coeffs exact")
        check(all(R.div_pe_mod_p(c_hi[r], 9) is not None for r in range(K + 1)), f"GR K={K} 9+t^{K+1} low divisible by 9")
        y_hi_ord, _ = ordinary_scalar_from_c(R, c_hi, K, 1, post)
        y_hi_tr, _ = transposed_scalar_from_H(R, omega, H_hi)
        check(y_hi_ord is not None and y_hi_ord == y_hi_tr, f"GR K={K} 9+t^{K+1} ordinary=transposed")
        hi_node_fail = sum(1 for h in H_hi if R.div_pe_mod_p(h, 9) is None)
        check(hi_node_fail > 0, f"GR K={K} 9+t^{K+1} early node division fails on some nodes")
        info(f"GR(27,5) K={K:2d},N={N:2d}: P(t)=9+t^{K+1}, node values not div by 9 at {hi_node_fail}/{N} nodes; "
             f"ordinary=transposed: {y_hi_ord == y_hi_tr}")

    # =====================================================================
    section("NEGATIVE CONTROLS: EARLY DIVISION, WRONG LIFTS, TRUNCATED PRECISION")
    # =====================================================================
    # (1) Inconsistent lift of two redundant copies of same unit (weights 5,4 summing to 9)
    oneR = R.one
    wrongR = R.add(oneR, R.from_int(9))  # 10 = 1 + 9, same residue mod 3
    check(R.reduce_mod_p(oneR) == R.reduce_mod_p(wrongR), "duplicate-lift control: same residue mod 3")
    num_shared = R.add(R.smul(5, oneR), R.smul(4, oneR))
    num_indep = R.add(R.smul(5, oneR), R.smul(4, wrongR))
    q_shared = R.div_pe_mod_p(num_shared, 9)
    q_indep = R.div_pe_mod_p(num_indep, 9)
    check(q_shared is not None and q_indep is not None, "duplicate-lift control: both numerators divisible by 9")
    check(q_shared != q_indep, "duplicate-lift control: inconsistent lifts give different quotient mod 3")
    check(q_shared == k_one(R) and k_red(R, q_indep) == k_from_int(R, 2), "duplicate-lift quotients 1 vs 2 mod 3")
    # consistent wrong lift on both copies is harmless mod 27
    num_both_wrong = R.smul(9, wrongR)
    q_both_wrong = R.div_pe_mod_p(num_both_wrong, 9)
    check(q_both_wrong == q_shared, "duplicate-lift control: consistent lift cancels mod p^(e+1)")
    info("Wrong-lift control 1 (independent lifts of redundant copies):")
    info(f"  shared lifts numerator=5*1+4*1={num_shared[0]} -> div9={q_shared[0]} mod3; "
         f"independent lifts 1 and 10: 5*1+4*10={num_indep[0]} -> div9={q_indep[0]} mod3 (DIFFERS)")
    info(f"  consistent wrong lifts both 10: 9*10={num_both_wrong[0]} mod27 -> div9={q_both_wrong[0]} mod3 (same as shared)")

    # (2) Inconsistent node lift (weights from shifted node lift, H evaluated at original nodes)
    K = 4
    inf = infos[K]
    N = inf["N"]
    nodes = inf["nodes"]
    A = inf["A"]
    post = inf["posts"][1]
    omega = inf["omegas"][1]
    nodes_wrong = list(nodes)
    nodes_wrong[0] = R.add(nodes[0], R.from_int(9))  # same residue mod 3, +9 lift
    check(k_red(R, nodes_wrong[0]) == k_red(R, nodes[0]), "node-lift control: same residue mod 3")
    A_wrong = build_A(R, nodes_wrong, K)
    omega_wrong = row_vec_R(R, post["gamma_final"], A_wrong)
    wl_total = 0
    wl_bad = 0
    wl_consistent_ok = 0
    for _ in range(4):
        poly = [R.zero] * N
        for r in range(K + 1):
            poly[r] = R.smul(9, rand_R(R, rng))
        for r in range(K + 1, N):
            poly[r] = rand_R(R, rng)
        poly[K + 1] = rand_R(R, rng, unit=True)
        H = [poly_eval(R, poly, lam) for lam in nodes]
        c0 = mat_vec_R(R, A, H)
        y0, _ = ordinary_scalar_from_c(R, c0, K, 1, post)
        # wrong: use A_wrong / omega_wrong on original H
        c_w = mat_vec_R(R, A_wrong, H)
        y_w_ord, _ = ordinary_scalar_from_c(R, c_w, K, 1, post)
        y_w_tr, _ = transposed_scalar_from_H(R, omega_wrong, H)
        wl_total += 1
        if y_w_ord != y0 or y_w_tr != y0 or y_w_ord is None or y_w_tr is None:
            wl_bad += 1
        # consistent lift: evaluate H at nodes_wrong and use A_wrong
        H_w = [poly_eval(R, poly, lam) for lam in nodes_wrong]
        c_cons = mat_vec_R(R, A_wrong, H_w)
        y_cons, _ = ordinary_scalar_from_c(R, c_cons, K, 1, post)
        if y_cons == y0:
            wl_consistent_ok += 1
    check(wl_bad > 0, "wrong node lift control: inconsistent node lift fails/mismatches some polys")
    check(wl_consistent_ok == wl_total, "wrong node lift control: consistent changed node lift preserves answer")
    info(f"Wrong-lift control 2 (node lift +9 at one node, K=4): inconsistent lift fails/mismatches "
         f"{wl_bad}/{wl_total}; consistent lift at both evaluation and weights agrees on {wl_consistent_ok}/{wl_total}")

    # (3) Mod-p-truncated weights / node values lose the p-adic digit needed for div9
    trunc_weights_fail = 0
    trunc_weights_total = 0
    trunc_H_fail = 0
    trunc_H_total = 0
    # explicit invalid-input example where transposed single-numerator check passes
    spurious_defined = 0
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        nodes = inf["nodes"]
        A = inf["A"]
        post = inf["posts"][1]
        omega = inf["omegas"][1]
        A_modp = [[k_red(R, A[r][j]) for j in range(N)] for r in range(K + 1)]
        omega_p = row_vec_R(R, post["gamma_final"], A_modp)
        for tcase in range(4):
            poly = [R.zero] * N
            if tcase < 3:
                # valid cleared poly
                for r in range(K + 1):
                    poly[r] = R.smul(9, rand_R(R, rng))
                for r in range(K + 1, N):
                    poly[r] = rand_R(R, rng)
                poly[K + 1] = rand_R(R, rng, unit=True)
                H = [poly_eval(R, poly, lam) for lam in nodes]
                c = mat_vec_R(R, A, H)
                y0, _ = ordinary_scalar_from_c(R, c, K, 1, post)
                # truncated weights
                y_p, _ = transposed_scalar_from_H(R, omega_p, H)
                trunc_weights_total += 1
                if y_p != y0:
                    trunc_weights_fail += 1
                # truncated node values
                H_p = [R.reduce_mod_p(h) for h in H]  # coords <p, lifted into R
                y_hp, _ = transposed_scalar_from_H(R, omega, H_p)
                trunc_H_total += 1
                if y_hp != y0:
                    trunc_H_fail += 1
            else:
                # explicit invalid poly: c_0=3*1 (not div9), c_1 cancels gamma^T c mod 9
                # choose r with unit gamma_r; gamma_0,gamma_1 likely units; find first unit
                idx = [r for r in range(K + 1) if not k_is_zero(R, post["gamma_final"][r])]
                r0, r1 = idx[0], idx[1]
                c = [R.zero] * (K + 1)
                c[r0] = R.smul(3, R.one)  # 3*one not div by 9
                c1 = R.neg(R.mul(R.mul(c[r0], post["gamma_final"][r0]), R.inv(post["gamma_final"][r1])))
                c[r1] = c1
                # node values H = A^{-1}-consistent? Build H from a polynomial with these low coeffs:
                poly = [R.zero] * N
                for r in range(K + 1):
                    poly[r] = c[r]
                for r in range(K + 1, N):
                    poly[r] = R.zero
                H = [poly_eval(R, poly, lam) for lam in nodes]
                c_check = mat_vec_R(R, A, H)
                ord_ok = all(R.div_pe_mod_p(cr, 9) is not None for cr in c_check)
                y_tr, acc = transposed_scalar_from_H(R, omega, H)
                if (not ord_ok) and y_tr is not None:
                    spurious_defined += 1
    check(trunc_weights_fail > 0, "mod-p-truncated weights control fails on some valid polynomial")
    check(trunc_H_fail > 0, "mod-p-truncated node values control fails on some valid polynomial")
    check(spurious_defined == 3, "single-numerator divisibility does not certify invalid low coeffs (3 Ks)")
    info(f"Wrong-precision controls over K=4,8,16 (3 valid polys each):")
    info(f"  weights reduced mod p before accumulation: {trunc_weights_fail}/{trunc_weights_total} mismatch/fail")
    info(f"  node values reduced mod p before accumulation: {trunc_H_fail}/{trunc_H_total} mismatch/fail")
    info(f"  invalid polynomials (c_0=3 not div9, c_1 cancels gamma^T c): ordinary fails while transposed scalar "
         f"divisibility passes in {spurious_defined}/3 K cases (final verification caveat)")

    # (4) Wrong D' handling and arbitrary invalid polynomial cohorts
    wrongD_mismatch = 0
    wrongD_total = 0
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        nodes = inf["nodes"]
        A = inf["A"]
        post1 = inf["posts"][1]
        post2 = inf["posts"][2]
        omega2 = inf["omegas"][2]
        for _ in range(4):
            poly = [R.zero] * N
            for r in range(K + 1):
                poly[r] = R.smul(9, rand_R(R, rng))
            for r in range(K + 1, N):
                poly[r] = rand_R(R, rng)
            poly[K + 1] = rand_R(R, rng, unit=True)
            H = [poly_eval(R, poly, lam) for lam in nodes]
            c = mat_vec_R(R, A, H)
            y_correct, _ = ordinary_scalar_from_c(R, c, K, 2, post2)
            # wrong: omit (D' mod p)^(-1)
            y_wrong = apply_post_direct(R, K, post2, [R.div_pe_mod_p(c[r], 9) for r in range(K + 1)])
            wrongD_total += 1
            if y_wrong != y_correct:
                wrongD_mismatch += 1
    check(wrongD_mismatch > 0, "omitting D' inverse changes output on some D'=2 polynomial")
    info(f"Wrong D' control (D'=2, 12 polys): omitting (D' mod 3)^(-1) mismatches {wrongD_mismatch}/{wrongD_total}")

    # arbitrary (not cleared) random polynomials
    invalid_total = 0
    invalid_ord_undefined = 0
    invalid_both_undef = 0
    invalid_tr_defined_ord_undef = 0
    invalid_both_defined_agree = 0
    invalid_both_defined = 0
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        nodes = inf["nodes"]
        A = inf["A"]
        post = inf["posts"][1]
        omega = inf["omegas"][1]
        for _ in range(4):
            poly = [rand_R(R, rng) for _ in range(N)]
            H = [poly_eval(R, poly, lam) for lam in nodes]
            c = mat_vec_R(R, A, H)
            invalid_total += 1
            ord_ok = all(R.div_pe_mod_p(cr, 9) is not None for cr in c)
            y_ord, _ = ordinary_scalar_from_c(R, c, K, 1, post)
            y_tr, _ = transposed_scalar_from_H(R, omega, H)
            if not ord_ok:
                invalid_ord_undefined += 1
            if ord_ok and y_tr is None:
                invalid_both_undef += 1
            if (not ord_ok) and y_tr is not None:
                invalid_tr_defined_ord_undef += 1
            if ord_ok and y_tr is not None:
                invalid_both_defined += 1
                if y_ord == y_tr:
                    invalid_both_defined_agree += 1
    check(invalid_ord_undefined > 0, "arbitrary random polys: ordinary division fails for some")
    check(invalid_both_defined == invalid_both_defined_agree, "when both defined on arbitrary polys outputs agree")
    info(f"Arbitrary random polys (12 total, low coeffs not forced div9): ordinary div9 undefined in "
         f"{invalid_ord_undefined}/{invalid_total}; transposed defined while ordinary undefined in "
         f"{invalid_tr_defined_ord_undef}/{invalid_total}; both defined: {invalid_both_defined} (agree {invalid_both_defined_agree})")

    # =====================================================================
    section("DENSITY / RANK / SUPPORT OF FUNCTIONAL ON FIXED NODE SET")
    # =====================================================================
    # Lower bound: any nonzero functional in the row space has support >= N-K.
    # Tightness: solve K linear conditions for gamma; get support exactly N-K.
    density_summary = {}
    for K in (4, 8, 16):
        inf = infos[K]
        N = inf["N"]
        A_k = inf["A_k"]
        # Actual pipeline support already checked; random covectors
        supp_random = []
        for _ in range(100):
            gamma = [rand_k(R, rng) for _ in range(K + 1)]
            if all(k_is_zero(R, g) for g in gamma):
                continue
            omega = k_mat_T_vec(R, A_k, gamma)
            supp_random.append(sum(1 for w in omega if not k_is_zero(R, w)))
        min_rand = min(supp_random)
        check(min_rand >= N - K, f"K={K}: every random functional in row space has support >= N-K")
        # tight support construction: S = first N-K nodes, T = rest (K conditions)
        S_size = N - K
        S_idx = list(range(S_size))
        T_idx = list(range(S_size, N))
        B = [[A_k[r][j] for r in range(K + 1)] for j in T_idx]  # K x (K+1)
        gamma = k_null_vector(R, B)
        check(gamma is not None, f"K={K}: nonzero null vector exists for K conditions")
        omega_tight = k_mat_T_vec(R, A_k, gamma)
        supp_tight = sum(1 for w in omega_tight if not k_is_zero(R, w))
        check(supp_tight == N - K, f"K={K}: tight minimum support should equal N-K")
        check(all(k_is_zero(R, omega_tight[j]) for j in T_idx), f"K={K}: tight functional vanishes on complement")
        # F_3-rational covectors enumeration for K=4 (3^5-1 = 242)
        f3_min = None
        f3_count = 0
        if K == 4:
            from itertools import product as iproduct
            for coeffs in iproduct(range(3), repeat=K + 1):
                if all(c == 0 for c in coeffs):
                    continue
                gamma = [k_from_int(R, c) for c in coeffs]
                omega = k_mat_T_vec(R, A_k, gamma)
                supp = sum(1 for w in omega if not k_is_zero(R, w))
                if f3_min is None or supp < f3_min:
                    f3_min = supp
                f3_count += 1
            check(f3_min >= N - K, "K=4: F_3-rational covectors also satisfy support >= N-K")
        # actual omega support counts all Ks
        omega_actual = inf["omegas"][1]
        actual_supp = sum(1 for w in omega_actual if not k_is_zero(R, k_red(R, w)))
        density_summary[K] = {
            "min_random": min_rand, "supp_tight": supp_tight, "actual_supp": actual_supp,
            "f3_min": f3_min, "f3_count": f3_count,
        }
        modp_supp = inf["supp_modp"]
        modM_supp = inf["supp_modM"]
        msg = (f"K={K:2d}, N={N:2d}: rank(A^T)={K+1}; actual lifted omega support mod27={modM_supp}/{N} "
               f"(mod3={modp_supp}/{N}); random 100 covectors min support={min_rand} (bound N-K={N-K}); "
               f"constructed tight support={supp_tight}/{N}")
        if f3_min is not None:
            msg += f"; F_3-rational covectors ({f3_count}) min support={f3_min}"
        info(msg)
    info("Proof note: nonzero functional supported on S implies gamma orthogonal to low(H) for all")
    info("  H vanishing on S; low(H) spans min(N-|S|,K+1) because P_S(0) is a unit. Thus |S|>=N-K.")
    info("  Tight construction attains |S|=N-K. No support reduction below N-K; actual omega is dense (N).")

    # =====================================================================
    section("COST ACCOUNTING")
    # =====================================================================
    info("Ring-operation models for post-node stage (N nodes, truncation degree K):")
    info("  paper Lagrange interpolation (form each basis afresh): O(N^3) ring ops, O(N) records")
    info("  efficient product-tree interpolation: O(M(N) log N) ring ops, O(N) records")
    info("  direct low-only barycentric recovery (no full interpolant):")
    info("      P_low mod t^(K+1): ~N*K ring mults; barycentric weights via product tree O(M(N)log N)")
    info("      or naive O(N^2); per-node low recurrence + accumulation ~N*(2K+2) ring mults; acc K+1")
    info("  transposed functional:")
    info("      weight generation naive: ~N(N+1)/2 (P build) + N^2 (P' evaluations) + 3N (batch inv)")
    info("          + K(K+1)/2 (c_m correlation) + N(K+1) (g(u_j) Horner) + N (w_j*g_j) ring mults")
    info("      weight generation fast: O(M(N) log N + K^2) ring ops (product tree + multipoint evaluation)")
    info("      post-node accumulation: N ring mults + N adds, accumulator 1 R element")
    info("  lifted precision: all weights, P, denominators, accumulators in R mod p^(e+1)=27 (full record)")
    info("")
    info("  K    N   naiveLagrange~N^2(N-1)/2   directLow~(3K+2)N+K^2   transGen~N^2+NK+K^2/2   transAccum")
    for K in (4, 8, 16):
        N = K + 4
        lag = N * N * (N - 1) // 2
        direct = (3 * K + 2) * N + K * K
        tgen = N * (N + 1) // 2 + N * N + 3 * N + K * (K + 1) // 2 + N * (K + 1) + N
        info(f"  {K:2d}   {N:2d}   {lag:20d}        {direct:20d}         {tgen:20d}        {N:10d}")
    info("")
    info("Memory records (rough, one R record per ring element):")
    info("  ordinary paper: N node values + N interpolant coeffs + K+1 low/acc ~ 2N+K+1 records")
    info("  direct low-only: N barycentric weights (or P coeffs) + K+1 accumulator ~ N+K+1 records")
    info("  transposed stored weights: N weights/denominators + 1 accumulator ~ N+1 records")
    info("  transposed streamed/recomputed: O(K) coeffs + 1 accumulator but extra O(N^2) recomputation time")
    info("  (node list itself may be generated deterministically from its counter; peak order O(N) unchanged")
    info("   if weights must be stored, or O(N^2) extra time to stream with O(1) weight storage)")
    info("")
    info("All N node evaluations are unchanged (N calls, each local node work D_*Y^4 n^{d/2});")
    info("input-series construction U,U' unchanged; no N, Y-power, leading-constant, or node-count reduction.")

    # =====================================================================
    section("FINAL SUMMARY")
    # =====================================================================
    elapsed = time.perf_counter() - T_START
    info(f"Assertions passed: {ASSERT_PASS}, failed: {ASSERT_FAIL}")
    info(f"Random valid polynomials: {sum(v['total_polys'] for v in random_summary.values())} "
         f"({sum(v['agree'] for v in random_summary.values())} scalar agreements); "
         f"low coefficient equality checks: {sum(v['coeff_checks'] for v in random_summary.values())}")
    info(f"Actual cleared-sum fixture K=4,8,16: all three ordinary=transposed=direct post scalar and division agree")
    info(f"Density: actual lifted omega support mod27 N=8,12,20 (mod3 support {infos[4]['supp_modp']},"
         f"{infos[8]['supp_modp']},{infos[16]['supp_modp']}); rank(A^T)=K+1=5,9,17; tight min support N-K=4 in all Ks")
    info("Verdict: no node-count reduction; post-node materialization/single-scalar accumulation reduced,")
    info("  but weight generation + lifted precision offset unless cached/streamed; similar post-node saving")
    info("  already possible by direct barycentric low-coefficient recovery; against product-tree interpolation")
    info("  only constant-factor/rearrangement. No O(n^(1/3))/ECDLP claim; no leading L-constant change.")
    info(f"Runtime: {elapsed:.3f} s")
    if ASSERT_FAIL:
        info("FAIL MESSAGES:")
        for msg in FAIL_MESSAGES:
            info("  " + msg)
    return ASSERT_FAIL


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
