#!/usr/bin/env python3
"""C11-22: Does Hankel/displacement structure survive the Hexagon DLP evaluator?

Deterministic Python 3 stdlib only (exact Fraction arithmetic, fixed seeds).
No external libraries, no randomness outside fixed-seed controls.

The script measures ordinary rank, Z-shift displacement rank
    Delta(A) = Z A - A Z^T            (lower shift)
and the upper-shift control, plus exact rational coefficient heights, on
small genuine Hexagon evaluator matrices constructed from the paper's
F_7, F_16 and F_25 toy fields and the reference experiments in
kzoacn-binary-v1.3/experiments/dlog/.

Stages covered:
  S0 integer log matrix alpha_ij = u_{i+j} (Hankel)
  S1 frequency phase matrix A^(t)_ij = [t alpha_ij]_kappa / kappa
  S2 digit/window translations (linear/constant phase only) and nonuniform
     Gaussian widths S_x, S_y -> lattice basis F_0
  S3 Gram matrix G = F_0 F_0^T
  S4 exact rational LLL basis change E, reduced basis B, top-right block
  S5 split lattice, reverse-dual prefix, orthogonal projection, cross coupling
  S6 integration quadratic q_0 (real/imag homogeneous matrices), affine
     cube pullback, face restrictions and moment edge transfer matrices
  S7 inverse unimodular transform, reconstruction multiplier lattice/LLL,
     multiplication matrix mod F_nu, Fourier/DFT inversion control

All tests are finite exact linear algebra.  No asymptotic O(n^(1/3)) or
ECDLP claim is made.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm
import random
import time

START = time.perf_counter()


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------

def ceil_log2(x):
    if x < 1:
        raise ValueError("positive integer required")
    return (x - 1).bit_length()


def ceil_div(a, b):
    return (a + b - 1) // b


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


def factorize(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def primitive_root_prime(r):
    if r == 2:
        return 1
    phi = r - 1
    factors = [p for p, _ in factorize(phi)]
    for g in range(2, r):
        if all(pow(g, phi // p, r) != 1 for p in factors):
            return g
    raise ArithmeticError("no primitive root")


def F(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def fmt(x):
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def print_matrix(label, A, indent="  "):
    print(f"{indent}{label} ({len(A)}x{len(A[0])}):")
    for row in A:
        print(indent + "  [" + ", ".join(fmt(x) for x in row) + "]")


# ---------------------------------------------------------------------------
# Finite field F_q and Galois ring R = (Z/qZ)[Y]/(F), q=p^m
# ---------------------------------------------------------------------------

def f_mul(a, b, rule, p):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k] % p
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple(v % p for v in t[:m])


def f_pow(a, e, rule, p):
    result = (1 % p,) + (0,) * (len(rule) - 1)
    base = a
    while e:
        if e & 1:
            result = f_mul(result, base, rule, p)
        e >>= 1
        if e:
            base = f_mul(base, base, rule, p)
    return result


def r_mul(a, b, rule, q=None):
    """Multiplication in (Z/qZ)[Y]/(F), or over Z if q is None."""
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k] if q is None else t[k] % q
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    if q is None:
        return tuple(t[:m])
    return tuple(v % q for v in t[:m])


def r_pow(a, e, rule, q):
    result = (1 % q,) + (0,) * (len(rule) - 1)
    base = a
    while e:
        if e & 1:
            result = r_mul(result, base, rule, q)
        e >>= 1
        if e:
            base = r_mul(base, base, rule, q)
    return result


def eval_ring_mod(a, t, r):
    val = 0
    for c in reversed(a):
        val = (val * t + c) % r
    return val


def roots_mod_prime(rule, r):
    m = len(rule)
    out = []
    for t in range(r):
        val = 0
        pw = 1
        for c in rule:
            val = (val + c * pw) % r
            pw = pw * t % r
        if (pow(t, m, r) - val) % r == 0:
            out.append(t)
    return tuple(out)


@lru_cache(maxsize=64)
def cached_logs(r):
    w = primitive_root_prime(r)
    logs = {}
    x = 1
    for e in range(r - 1):
        logs[x] = e
        x = x * w % r
    return w, logs


class FieldCtx:
    def __init__(self, name, p, rule, q):
        self.name = name
        self.p = p
        self.rule = tuple(rule)
        self.q = q
        self.m = len(rule)
        assert p ** self.m == q
        self.one = (1 % p,) + (0,) * (self.m - 1)
        self.elems = [a for a in product(range(p), repeat=self.m) if any(a)]
        self.orders = {}
        for a in self.elems:
            x = a
            k = 1
            while x != self.one:
                x = f_mul(x, a, self.rule, p)
                k += 1
                if k > q:
                    raise ArithmeticError("bad field relation")
            self.orders[a] = k
        self.hat = {a: r_pow(a, q, self.rule, q) for a in self.elems}

    def generators(self):
        return [a for a in self.elems if self.orders[a] == self.q - 1]

    def generator(self):
        return self.generators()[0]


def find_specialization(ctx, ring_list, start_prime=3):
    r = start_prime | 1
    while True:
        if is_prime(r) and r != ctx.p:
            roots = roots_mod_prime(ctx.rule, r)
            for t in roots:
                vals = tuple(eval_ring_mod(a, t, r) for a in ring_list)
                if all(vals):
                    return r, t, vals
        r += 2


def build_instance(ctx, d, g=None, h=None):
    if g is None:
        g = ctx.generator()
    if h is None:
        h = ctx.elems[1]
    n = ceil_log2(ctx.q)
    B = 1 << ceil_div(n, d)
    gg = ctx.hat[g]
    U = [gg]
    for _ in range(1, 2 * d - 1):
        U.append(r_pow(U[-1], B, ctx.rule, ctx.q))
    hh = ctx.hat[h]
    inv_hh = r_pow(hh, ctx.q - 2, ctx.rule, ctx.q)
    V = [inv_hh]
    for _ in range(1, d):
        V.append(r_pow(V[-1], B, ctx.rule, ctx.q))
    r, t_root, vals = find_specialization(ctx, U + V)
    w, logs = cached_logs(r)
    u_logs = [logs[vals[k]] for k in range(2 * d - 1)]
    beta = [logs[vals[2 * d - 1 + b]] for b in range(d)]
    alpha = [[u_logs[i + j] for j in range(d)] for i in range(d)]
    return dict(ctx=ctx, d=d, g=g, h=h, n=n, B=B, r=r, t=t_root, w=w,
                U=U, V=V, vals=vals, u_logs=u_logs, beta=beta,
                alpha=alpha, kappa=r - 1)


# ---------------------------------------------------------------------------
# Exact rational linear algebra
# ---------------------------------------------------------------------------

def dot(u, v):
    return sum((a * b for a, b in zip(u, v)), Fraction(0))


def minus_multiple(x, k, y):
    return tuple(a - k * b for a, b in zip(x, y))


def nearest(x):
    return int((x + Fraction(1, 2)).__floor__())


def mat_rank(A):
    """Exact rank over Q."""
    if not A:
        return 0
    M = [[F(x) for x in row] for row in A]
    rows = len(M)
    cols = len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(r + 1, rows):
            if M[i][c]:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return r


def rank_mod_int(A, mod):
    def red(x):
        x = F(x)
        return (x.numerator % mod) * pow(x.denominator % mod, -1, mod) % mod
    M = [[red(x) for x in row] for row in A]
    rows = len(M)
    cols = len(M[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] % mod:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c] % mod, -1, mod)
        M[r] = [(x * inv) % mod for x in M[r]]
        for i in range(r + 1, rows):
            if M[i][c] % mod:
                f = M[i][c] % mod
                M[i] = [(a - f * b) % mod for a, b in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return r


def mat_mul(A, B):
    rows, inner, cols = len(A), len(B), len(B[0])
    return [[sum((F(A[i][k]) * F(B[k][j]) for k in range(inner)), Fraction(0))
             for j in range(cols)] for i in range(rows)]


def transpose(A):
    return [list(row) for row in zip(*A)]


def mat_inverse(A):
    n = len(A)
    M = [[F(A[i][j]) for j in range(n)] +
         [F(1 if i == j else 0) for j in range(n)] for i in range(n)]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, n):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            raise ZeroDivisionError("singular matrix")
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(n):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return [row[n:] for row in M]


def gram_rows(B):
    d = len(B[0])
    return [[sum((F(B[i][k]) * F(B[j][k]) for k in range(d)), Fraction(0))
             for j in range(len(B))] for i in range(len(B))]


def disp_matrix(A, mode="lower"):
    """Delta(A) = Z_m A - A Z_n^T (lower) or Z_m^T A - A Z_n (upper)."""
    m = len(A)
    n = len(A[0])
    D = [[Fraction(0)] * n for _ in range(m)]
    for i in range(m):
        for j in range(n):
            if mode == "lower":
                za = A[i - 1][j] if i >= 1 else 0
                azt = A[i][j - 1] if j >= 1 else 0
            else:
                za = A[i + 1][j] if i + 1 < m else 0
                azt = A[i][j + 1] if j + 1 < n else 0
            D[i][j] = F(za) - F(azt)
    return D


def disp_ranks(A):
    return mat_rank(disp_matrix(A, "lower")), mat_rank(disp_matrix(A, "upper"))


def hankel_failures(A):
    m, n = len(A), len(A[0])
    bad = total = 0
    for i in range(m - 1):
        for j in range(n - 1):
            total += 1
            if F(A[i + 1][j]) != F(A[i][j + 1]):
                bad += 1
    return bad, total


def coeff_stats(A):
    max_num = max_den = 0
    max_entry = 1
    dense_bits = 0
    lcm_den = 1
    for row in A:
        for x in row:
            x = F(x)
            an = abs(x.numerator)
            ad = x.denominator
            bn = an.bit_length()
            bd = ad.bit_length()
            max_num = max(max_num, bn)
            max_den = max(max_den, bd)
            max_entry = max(max_entry, bn, bd)
            lcm_den = lcm(lcm_den, ad)
            dense_bits += max(1, bn, bd)
    return dict(max_num_bits=max_num, max_den_bits=max_den,
                max_entry_bits=max_entry, lcm_den_bits=lcm_den.bit_length(),
                dense_entry_bits=dense_bits)


def summary(A):
    m, n = len(A), len(A[0])
    bad, total = hankel_failures(A)
    dl, du = disp_ranks(A)
    cs = coeff_stats(A)
    return dict(m=m, n=n, rank=mat_rank(A), disp_l=dl, disp_u=du,
                hankel_bad=bad, hankel_total=total, **cs)


def print_stat_row(label, A):
    s = summary(A)
    print(f"  {label:<47} {s['m']}x{s['n']:<2} rank={s['rank']:<2} "
          f"dispL={s['disp_l']:<2} dispU={s['disp_u']:<2} "
          f"Hfail={s['hankel_bad']}/{s['hankel_total']:<2} "
          f"bits={s['max_entry_bits']:<3} lcmDenBits={s['lcm_den_bits']:<3} "
          f"denseBits={s['dense_entry_bits']}")
    return s


# ---------------------------------------------------------------------------
# Exact rational LLL, HKZ/split port of theta_lattice.py, projections
# ---------------------------------------------------------------------------

def orthogonalize(rows):
    orth, squares, mu = [], [], []
    for row in rows:
        row = tuple(F(x) for x in row)
        coeff = tuple(dot(row, o) / h for o, h in zip(orth, squares))
        v = row
        for c, o in zip(coeff, orth):
            if c:
                v = minus_multiple(v, c, o)
        norm2 = dot(v, v)
        if not norm2:
            raise ValueError("dependent rows")
        orth.append(v)
        squares.append(norm2)
        mu.append(coeff)
    return tuple(orth), tuple(squares), tuple(mu)


def lll_rational(rows, delta=Fraction(3, 4), events=None):
    """Exact LLL on row basis; return reduced rows, integer transform E, events."""
    n = len(rows)
    B = [list(F(x) for x in r) for r in rows]
    E = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    if events is None:
        events = []

    def gso(prefix):
        orth, sq, mu = [], [], []
        for i in range(prefix):
            v = B[i][:]
            coeff = []
            for j in range(i):
                c = dot(B[i], orth[j]) / sq[j]
                coeff.append(c)
                if c:
                    v = [a - c * b for a, b in zip(v, orth[j])]
            orth.append(v)
            sq.append(dot(v, v))
            mu.append(coeff)
        return orth, sq, mu

    k = 1
    steps = 0
    while k < n:
        steps += 1
        if steps > 20000:
            raise ArithmeticError("LLL loop guard")
        orth, sq, mu = gso(k + 1)
        for j in range(k - 1, -1, -1):
            c = mu[k][j]
            q = nearest(c)
            if q:
                events.append(("size", k, j, q))
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                E[k] = [a - q * b for a, b in zip(E[k], E[j])]
                orth, sq, mu = gso(k + 1)
        if sq[k] >= (delta - mu[k][k - 1] ** 2) * sq[k - 1]:
            k += 1
        else:
            events.append(("swap", k, k - 1, 1))
            B[k], B[k - 1] = B[k - 1], B[k]
            E[k], E[k - 1] = E[k - 1], E[k]
            k = max(1, k - 1)
    return [tuple(r) for r in B], E, events


def sphere(gso, shift, bound):
    orth, squares, mu = gso
    dim = len(orth)
    offset = tuple(dot(shift, o) / h for o, h in zip(orth, squares))
    coords = [0] * dim

    def visit(i, rem):
        if i < 0:
            yield tuple(coords), bound - rem
            return
        t = offset[i]
        for j in range(i + 1, dim):
            t += mu[j][i] * coords[j]
        a, b = t.numerator, t.denominator
        width = isqrt(int((rem * b * b / squares[i]).__floor__()))
        lo = -((width + a) // b)
        hi = (width - a) // b
        for z in range(lo, hi + 1):
            coords[i] = z
            yield from visit(i - 1, rem - squares[i] * (z + t) ** 2)

    yield from visit(dim - 1, Fraction(bound))


def _reduce_pair(a, b):
    while True:
        b = minus_multiple(b, nearest(dot(b, a) / dot(a, a)), a)
        if dot(b, b) >= dot(a, a):
            return a, b
        a, b = b, a


def _primitive_extend(coeffs, rows):
    result = list(rows)
    a = coeffs[0]
    for j, b in enumerate(coeffs[1:], 1):
        if not b:
            continue
        g = gcd(a, b)
        s = pow(a // g, -1, abs(b // g))
        t = (g - a * s) // b
        x, y = result[0], result[j]
        result[0] = tuple((a // g) * u + (b // g) * v for u, v in zip(x, y))
        result[j] = tuple(-t * u + s * v for u, v in zip(x, y))
        a = g
    if abs(a) != 1:
        raise ArithmeticError("shortest vector not primitive")
    if a < 0:
        result[0] = tuple(-v for v in result[0])
    return tuple(result)


def _project_out(rows, first):
    norm = dot(first, first)
    return tuple(minus_multiple(v, dot(v, first) / norm, first) for v in rows)


def _lift_reduced_to_tail(projected, reduced, tail):
    k = len(projected)
    D = len(projected[0])
    if projected == reduced:
        return tail
    G = [[dot(projected[i], projected[j]) for j in range(k)] for i in range(k)]
    inv = mat_inverse(G)
    RP = [[dot(reduced[i], projected[j]) for j in range(k)] for i in range(k)]
    change = [[sum((RP[i][l] * inv[l][j] for l in range(k)), Fraction(0))
               for j in range(k)] for i in range(k)]
    if any(x.denominator != 1 for row in change for x in row):
        raise ArithmeticError("non-integral change of basis")
    return tuple(tuple(sum((change[i][l] * tail[l][d] for l in range(k)), Fraction(0))
                       for d in range(D)) for i in range(k))


def hkz_tail(rows):
    first, tail = rows[0], rows[1:]
    projected = _project_out(tail, first)
    reduced = hkz(projected)
    tail = _lift_reduced_to_tail(projected, reduced, tail)
    norm = dot(first, first)
    return (first,) + tuple(
        minus_multiple(v, nearest(dot(v, first) / norm), first) for v in tail)


def hkz(rows):
    if len(rows) <= 1:
        return tuple(rows)
    if len(rows) == 2:
        return _reduce_pair(rows[0], rows[1])
    rows = tuple(lll_rational(rows)[0])
    while True:
        rows = hkz_tail(rows)
        best = dot(rows[0], rows[0])
        if 4 * dot(rows[1], rows[1]) >= 3 * best:
            break
        rows = _reduce_pair(rows[0], rows[1]) + tuple(rows[2:])
    best = dot(rows[0], rows[0])
    shortest = None
    best_norm = best
    for coeffs, norm in sphere(orthogonalize(rows),
                               (Fraction(0),) * len(rows[0]), best):
        if 0 < norm < best_norm:
            best_norm, shortest = norm, coeffs
    if shortest is None:
        return rows
    return hkz_tail(tuple(lll_rational(_primitive_extend(shortest, rows))[0]))


def reverse_dual(rows):
    if not rows:
        return ()
    k = len(rows)
    D = len(rows[0])
    G = [[dot(rows[i], rows[j]) for j in range(k)] for i in range(k)]
    inv = mat_inverse(G)
    dual = [[sum((inv[i][j] * F(rows[j][d]) for j in range(k)), Fraction(0))
             for d in range(D)] for i in range(k)]
    return tuple(tuple(r) for r in dual[::-1])


def _size_reduce(rows):
    orth, squares, _ = orthogonalize(rows)
    result = []
    for i, row in enumerate(rows):
        row = tuple(F(x) for x in row)
        for j in reversed(range(i)):
            q = nearest(dot(row, orth[j]) / squares[j])
            if q:
                row = minus_multiple(row, q, result[j])
        result.append(row)
    return tuple(result)


def _split_reduce(rows, initial):
    reduced = hkz(rows)
    _, squares, _ = orthogonalize(reduced)
    volume2 = Fraction(1)
    best = Fraction(1)
    t = 0
    for i, h in enumerate(squares, 1):
        volume2 *= h
        if volume2 < best:
            t, best = i, volume2
    if not t:
        return reduced, 0
    if not initial and t == len(rows):
        raise ArithmeticError("prefix rank did not decrease")
    dual, j = _split_reduce(_size_reduce(reverse_dual(reduced[:t])), False)
    return _size_reduce(reverse_dual(dual) + reduced[t:]), t - j


def split_lattice(rows):
    return _split_reduce(tuple(tuple(F(x) for x in r) for r in rows), True)


def proj_onto(v, orth, squares):
    res = [Fraction(0)] * len(v)
    for o, h in zip(orth, squares):
        c = dot(v, o) / h
        if c:
            res = [r + c * oo for r, oo in zip(res, o)]
    return tuple(res)


def add_vec(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub_vec(u, v):
    return tuple(a - b for a, b in zip(u, v))


class Geometry:
    def __init__(self, basis, k):
        self.basis = tuple(basis)
        self.k = k
        self.D = len(basis[0])
        orth, squares, _ = orthogonalize(self.basis)
        self.orth = orth
        self.squares = squares
        self.prefix = tuple(self.basis[:k])
        self.suffix = tuple(self.basis[k:])
        self.prefix_orth = orth[:k]
        self.prefix_sq = squares[:k]
        self.dual = reverse_dual(self.prefix)
        self.projected = tuple(sub_vec(v, proj_onto(v, self.prefix_orth,
                                                    self.prefix_sq))
                               for v in self.suffix)
        self.gso = orthogonalize(self.projected + self.dual)

    def project(self, v):
        return proj_onto(v, self.prefix_orth, self.prefix_sq)

    def project_perp(self, v):
        return sub_vec(v, self.project(v))


def build_F0(A, sx, sy):
    d = len(A)
    rows = []
    for i in range(d):
        left = [Fraction(1, sx[i]) if j == i else Fraction(0)
                for j in range(d)]
        right = [-F(A[i][j]) * sy[j] for j in range(d)]
        rows.append([F(x) for x in left + right])
    for i in range(d):
        rows.append([Fraction(0)] * d +
                    [F(sy[i]) if j == i else Fraction(0) for j in range(d)])
    return rows


def build_geometry(A, sx, sy):
    basis, k = split_lattice(build_F0(A, sx, sy))
    return Geometry(basis, k)


# ---------------------------------------------------------------------------
# Section 1: genuine instances and frequency scan
# ---------------------------------------------------------------------------

FIELDS = [
    ("F7", 7, (0,), 7),
    ("F16", 2, (1, 1, 0, 0), 16),
    ("F25", 5, (3, 0), 25),
]


def section_instances():
    print("\n" + "=" * 78)
    print("1. GENUINE SMALL HEXAGON INSTANCES AND ALL-FREQUENCY SCAN")
    print("=" * 78)
    print("  F_7: p=7,m=1,F=Y;  F_16: p=2,m=4,F=Y^4-Y-1;  F_25: p=5,m=2,F=Y^2-3.")
    print("  alpha_ij = u_{i+j}, u_k = log_w(U_k(t_r)), kappa=r-1.")
    print("  Frequencies t=0..kappa-1; A^(t) = [t alpha]_kappa / kappa.")
    instances = {}
    for name, p, rule, q in FIELDS:
        ctx = FieldCtx(name, p, rule, q)
        g = ctx.generator()
        for d in (2, 3):
            inst = build_instance(ctx, d, g=g)
            alpha = inst["alpha"]
            kappa = inst["kappa"]
            dense_hist = Counter()
            disp_l_hist = Counter()
            disp_u_hist = Counter()
            hfail_total = 0
            t1_rank = t1_dl = t1_du = None
            for t in range(kappa):
                At = [[Fraction((t * alpha[i][j]) % kappa, kappa)
                       for j in range(d)] for i in range(d)]
                rk = mat_rank(At)
                dl, du = disp_ranks(At)
                dense_hist[rk] += 1
                disp_l_hist[dl] += 1
                disp_u_hist[du] += 1
                bad, total = hankel_failures(At)
                hfail_total += bad
                if t == 1:
                    t1_rank, t1_dl, t1_du = rk, dl, du
            print(f"\n  {name} d={d}: g={g}, h={ctx.elems[1]}, n={inst['n']}, "
                  f"B={inst['B']}, aux r={inst['r']}, root t_r={inst['t']}, "
                  f"w={inst['w']}, kappa={kappa}")
            print(f"    u_k logs (k=0..{2*d-2}): {inst['u_logs']}; "
                  f"beta logs: {inst['beta']}")
            print("    alpha_ij (integer log matrix): " +
                  str(alpha))
            print(f"    all {kappa} frequencies: dense-rank hist="
                  f"{dict(sorted(dense_hist.items()))}, "
                  f"dispL hist={dict(sorted(disp_l_hist.items()))}, "
                  f"dispU hist={dict(sorted(disp_u_hist.items()))}, "
                  f"Hankel failures={hfail_total}")
            print(f"    representative t=1: dense rank={t1_rank}, "
                  f"dispL={t1_dl}, dispU={t1_du}")
            instances[(name, d)] = inst
    # Choose main instance: F25 d=3 (full dense rank at t=1).
    main = instances[("F25", 3)]
    return instances, main


# ---------------------------------------------------------------------------
# Section 2: detailed pipeline survival for F25 d=3
# ---------------------------------------------------------------------------

def make_controls(n, seed):
    rng = random.Random(seed)
    while True:
        seq = [rng.randrange(1, 10 ** 6) for _ in range(2 * n - 1)]
        H = [[seq[i + j] for j in range(n)] for i in range(n)]
        if mat_rank(H) == n and disp_ranks(H) == (2, 2):
            break
    while True:
        R = [[rng.randrange(1, 10 ** 6) for _ in range(n)] for _ in range(n)]
        if mat_rank(R) == n and disp_ranks(R) == (n, n):
            break
    return H, R


def section_pipeline(main):
    ctx = main["ctx"]
    d = main["d"]
    B = main["B"]
    kappa = main["kappa"]
    alpha = main["alpha"]
    A = [[Fraction((alpha[i][j] % kappa), kappa) for j in range(d)]
         for i in range(d)]
    beta = main["beta"]
    v_beta = [Fraction((1 * beta[b]) % kappa, kappa) for b in range(d)]
    sx = [Fraction(1, 2 ** i) for i in range(d)]
    sy = [Fraction(1, 2 ** i) for i in range(d)]
    sx_u = [Fraction(1)] * d
    sy_u = [Fraction(1)] * d

    print("\n" + "=" * 78)
    print("2. DETAILED MATRIX PIPELINE: F25, d=3, B=4, aux r=%d, t_r=%d, kappa=%d"
          % (main["r"], main["t"], kappa))
    print("=" * 78)
    print("  Explicit objects (row convention of theta_lattice.py):")
    print_matrix("alpha (integer Hankel log matrix)", [[Fraction(x) for x in row]
                                                        for row in alpha])
    print_matrix("A^(t=1) = [alpha]_kappa/kappa (rational Hankel)", A)
    print("  beta logs =", beta, " -> v^(t=1) =", [fmt(x) for x in v_beta])
    print("  nonuniform widths sx =", [fmt(x) for x in sx],
          ", sy =", [fmt(x) for x in sy])
    print("  uniform-width control sx=sy=[1,1,1]")

    off_non = [[-A[i][j] * sy[j] for j in range(d)] for i in range(d)]
    off_uni = [[-A[i][j] * sy_u[j] for j in range(d)] for i in range(d)]
    F0_non = build_F0(A, sx, sy)
    F0_uni = build_F0(A, sx_u, sy_u)
    G_non = gram_rows(F0_non)
    G_uni = gram_rows(F0_uni)
    print_matrix("F_0 (nonuniform widths, 6x6)", F0_non)
    print_matrix("G = F_0 F_0^T (nonuniform widths, 6x6)", G_non)

    print("\n  Stage table (exact rank over Q, Z-shift displacement ranks):")
    print("  label                                            dim   rank dispL dispU Hfail  bits lcmDen denseBits")
    rows = []
    rows.append(("S0 alpha (Hankel)", print_stat_row(
        "S0 alpha (Hankel)", [[F(x) for x in r] for r in alpha])))
    rows.append(("S1 A^(t=1) Hankel", print_stat_row(
        "S1 A^(t=1) Hankel", A)))
    # translation test: digit box shift leaves A unchanged, changes linear term only
    lo = [1, 2, 1]
    hi = [2, 1, 3]
    lin_shift_ok = True
    for x in product(range(2), repeat=d):
        for y in product(range(2), repeat=d):
            P_direct = sum((F(lo[i] + x[i]) * F(alpha[i][j]) * F(hi[j] + y[j])
                            for i in range(d) for j in range(d)), Fraction(0))
            P_new = sum((F(x[i]) * F(alpha[i][j]) * F(y[j])
                        for i in range(d) for j in range(d)), Fraction(0))
            b_lo = [sum((F(alpha[i][j]) * F(lo[i]) for i in range(d)), Fraction(0))
                    for j in range(d)]
            b_hi = [sum((F(alpha[i][j]) * F(hi[j]) for j in range(d)), Fraction(0))
                    for i in range(d)]
            P_split = P_new + sum((b_hi[i] * F(x[i]) for i in range(d)), Fraction(0)) \
                + sum((b_lo[j] * F(y[j]) for j in range(d)), Fraction(0)) \
                + sum((F(alpha[i][j]) * F(lo[i]) * F(hi[j])
                       for i in range(d) for j in range(d)), Fraction(0))
            if P_direct != P_split:
                lin_shift_ok = False
    print(f"  translation check (digit box shifts lo={lo}, hi={hi}): "
          f"bilinear matrix unchanged, only linear/constant phase changes: "
          f"{'PASS' if lin_shift_ok else 'FAIL'} (64 exact comparisons)")
    rows.append(("S2 off-block -A Sy (nonuniform)", print_stat_row(
        "S2 off-block -A Sy (nonuniform)", off_non)))
    rows.append(("S2 off-block -A Sy (uniform)", print_stat_row(
        "S2 off-block -A Sy (uniform)", off_uni)))
    rows.append(("S2 F0 nonuniform", print_stat_row(
        "S2 F0 nonuniform (2d x 2d)", F0_non)))
    rows.append(("S2 F0 uniform", print_stat_row(
        "S2 F0 uniform (2d x 2d)", F0_uni)))
    rows.append(("S3 Gram nonuniform", print_stat_row(
        "S3 Gram G=F0 F0^T nonuniform", G_non)))
    rows.append(("S3 Gram uniform", print_stat_row(
        "S3 Gram G=F0 F0^T uniform", G_uni)))

    # LLL on F0 nonuniform
    events = []
    B_red, E, events = lll_rational(F0_non, events=events)
    B_red = [tuple(r) for r in B_red]
    E_frac = [[Fraction(x) for x in row] for row in E]
    print("\n  Exact LLL on F_0 (nonuniform): events=%d, size-reductions=%d, "
          "swaps=%d" % (len(events),
                        sum(1 for e in events if e[0] == "size"),
                        sum(1 for e in events if e[0] == "swap")))
    print("  first event:", events[0] if events else None,
          "; first size-reduction:", next((e for e in events if e[0] == "size"), None),
          "; first swap:", next((e for e in events if e[0] == "swap"), None))
    print_matrix("LLL transform E (rows: reduced = E * F0)", E_frac)
    print_matrix("LLL-reduced basis B (rows)", B_red)
    off_red = [[B_red[i][d + j] for j in range(d)] for i in range(d)]
    rows.append(("S4 LLL transform E", print_stat_row(
        "S4 LLL transform E (integer unimodular)", E_frac)))
    rows.append(("S4 LLL reduced basis B", print_stat_row(
        "S4 LLL-reduced basis B", B_red)))
    rows.append(("S4 reduced top-right block", print_stat_row(
        "S4 reduced top-right block", off_red)))

    # actual split_lattice geometry on F0 nonuniform
    basis_split, k_split = split_lattice(F0_non)
    geo_actual = Geometry(basis_split, k_split)
    print(f"\n  Actual split_lattice on F_0: k={k_split} "
          f"(prefix rank, suffix rank {2*d-k_split}); basis rows:")
    print_matrix("split/HKZ basis", basis_split)
    if 0 < k_split < 2 * d:
        rows.append(("S5 split basis", print_stat_row(
            "S5 split+HZ basis", basis_split)))
        if geo_actual.prefix:
            rows.append(("S5 actual dual prefix", print_stat_row(
                "S5 actual reversed-dual prefix (k x 2d)",
                [list(r) for r in geo_actual.dual])))
        if geo_actual.projected:
            rows.append(("S5 actual projected suffix", print_stat_row(
                "S5 actual projected suffix ((2d-k) x 2d)",
                [list(r) for r in geo_actual.projected])))
        # theta_lattice.transformed_points cross block uses dot(dual, suffix),
        # not dot(dual, projected), because the suffix enters t0 before P bars.
        cross_actual = [[dot(u, v) for v in geo_actual.suffix]
                        for u in geo_actual.dual]
        rows.append(("S5 actual cross", print_stat_row(
            "S5 actual cross matrix C=<dual,suffix>", cross_actual)))
        print_matrix("actual split cross matrix C (dual x suffix)",
                     [[F(x) for x in r] for r in cross_actual])
    else:
        rows.append(("S5 split basis", print_stat_row(
            "S5 split/HKZ basis", basis_split)))
        print("  actual split has k=0 or k=2d: cross block empty for this instance")

    # explicit dualization/projection at k=d on LLL-reduced basis
    k_exp = d
    prefix = [list(r) for r in B_red[:k_exp]]
    suffix = [list(r) for r in B_red[k_exp:]]
    dual = [list(r) for r in reverse_dual(prefix)]
    por, psq, _ = orthogonalize(prefix)
    proj_suffix = [list(sub_vec(tuple(v), proj_onto(tuple(v), por, psq)))
                   for v in suffix]
    G_pref = [[dot(prefix[i], prefix[j]) for j in range(k_exp)]
              for i in range(k_exp)]
    G_pref_inv = mat_inverse(G_pref)
    cross_exp = [[sum((F(dual[i][l]) * F(suffix[j][l])
                       for l in range(2 * d)), Fraction(0))
                  for j in range(2 * d - k_exp)] for i in range(k_exp)]
    # full symmetric phase coupling Hessian (scale 1/2 irrelevant to rank)
    m_suf = 2 * d - k_exp
    H_phase = [[Fraction(0)] * (2 * d) for _ in range(2 * d)]
    for i in range(k_exp):
        for j in range(m_suf):
            c = cross_exp[i][j] / 2
            H_phase[j][m_suf + i] = c
            H_phase[m_suf + i][j] = c
    E_inv = mat_inverse(E_frac)
    # dual-round inverse transform J * (E^{-1})^T (reindex reversal)
    E_dual = [[E_inv[2 * d - 1 - j][i] for j in range(2 * d)]
              for i in range(2 * d)]
    print("\n  Explicit dualization/projection at prefix k=d on reduced basis:")
    print_matrix("reversed-dual prefix (d x 2d)", [[F(x) for x in r] for r in dual])
    print_matrix("projected suffix (d x 2d)", [[F(x) for x in r] for r in proj_suffix])
    print_matrix("cross matrix C=<dual,suffix> (d x d)",
                 [[F(x) for x in r] for r in cross_exp])
    rows.append(("S5 prefix Gram inverse", print_stat_row(
        "S5 prefix Gram G_C^{-1} (d x d)", G_pref_inv)))
    rows.append(("S5 reverse-dual prefix", print_stat_row(
        "S5 reversed-dual prefix (d x 2d)", dual)))
    rows.append(("S5 projected suffix", print_stat_row(
        "S5 projected suffix (d x 2d)", proj_suffix)))
    rows.append(("S5 cross coupling C", print_stat_row(
        "S5 cross coupling matrix C (d x d)", cross_exp)))
    rows.append(("S5 symmetric phase Hessian", print_stat_row(
        "S5 symmetric coupling Hessian (2d x 2d)", H_phase)))
    rows.append(("S5 inverse transform", print_stat_row(
        "S5 inverse LLL transform E^{-1}", E_inv)))
    rows.append(("S5 dual-round inverse", print_stat_row(
        "S5 dual-round J (E^{-1})^T", E_dual)))

    # controls
    H3, R3 = make_controls(3, 1103)
    H6, R6 = make_controls(6, 2207)
    print("\n  Controls (exact rational rank / displacement):")
    print("  label                                            dim   rank dispL dispU Hfail  bits lcmDen denseBits")
    print_stat_row("control exact Hankel 3x3", [[F(x) for x in r] for r in H3])
    print_stat_row("control random dense 3x3", [[F(x) for x in r] for r in R3])
    print_stat_row("control exact Hankel 6x6", [[F(x) for x in r] for r in H6])
    print_stat_row("control random dense 6x6", [[F(x) for x in r] for r in R6])
    return dict(main=main, A=A, beta=beta, v_beta=v_beta, sx=sx, sy=sy,
                sx_u=sx_u, sy_u=sy_u, F0=F0_non, G=G_non,
                B_red=B_red, E=E_frac, k_split=k_split,
                geo_actual=geo_actual, geo_explicit=Geometry(B_red, d))


# ---------------------------------------------------------------------------
# Complex rational helpers for the integration stage
# ---------------------------------------------------------------------------

def c_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def c_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def c_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def c_div(x, y):
    den = y[0] * y[0] + y[1] * y[1]
    return ((x[0] * y[0] + x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


def c_is_zero(x):
    return x[0] == 0 and x[1] == 0


def rank_complex(A):
    n = len(A)
    if n == 0:
        return 0
    m = len(A[0])
    M = [[(F(a), F(b)) for a, b in row] for row in A]
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if not c_is_zero(M[i][c]):
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [c_div(x, pv) for x in M[r]]
        for i in range(r + 1, n):
            if not c_is_zero(M[i][c]):
                f = M[i][c]
                M[i] = [c_sub(a, c_mul(f, b)) for a, b in zip(M[i], M[r])]
        r += 1
        if r == n:
            break
    return r


def disp_complex(A, mode="lower"):
    m, n = len(A), len(A[0])
    z = (Fraction(0), Fraction(0))
    D = [[z] * n for _ in range(m)]
    for i in range(m):
        for j in range(n):
            if mode == "lower":
                za = A[i - 1][j] if i >= 1 else z
                azt = A[i][j - 1] if j >= 1 else z
            else:
                za = A[i + 1][j] if i + 1 < m else z
                azt = A[i][j + 1] if j + 1 < n else z
            D[i][j] = c_sub(za, azt)
    return D


def complex_stats(A):
    m, n = len(A), len(A[0])
    dl = rank_complex(disp_complex(A, "lower"))
    du = rank_complex(disp_complex(A, "upper"))
    maxbits = 1
    for row in A:
        for re, im in row:
            for x in (re, im):
                x = F(x)
                maxbits = max(maxbits, abs(x.numerator).bit_length(),
                              x.denominator.bit_length())
    return dict(m=m, n=n, rank=rank_complex(A), disp_l=dl, disp_u=du,
                bits=maxbits)


def print_complex_row(label, A):
    s = complex_stats(A)
    print(f"  {label:<47} {s['m']}x{s['n']:<2} rank={s['rank']:<2} "
          f"dispL={s['disp_l']:<2} dispU={s['disp_u']:<2} "
          f"bits={s['bits']} (over Q(i))")
    return s


# ---------------------------------------------------------------------------
# Section 6: integration q_0, faces, moment edge matrices
# ---------------------------------------------------------------------------

CUTOFF = 3


def build_integration_q(geo, widths, linear, centers, axis_specs, z):
    """Build exact homogeneous real/imag matrices of q_0 for one geometry point.

    Generalizes audit_continuous.polynomial to d axes.  Returns (Ma, Mb,
    direct evaluator, metadata).  axis_specs is a list of length 2d of
    dicts {'fine': bool, 'slope': int}.  z has length D in the geometry
    coordinate order: first len(projected) suffix coordinates, then dual.
    """
    d = len(widths) // 2
    D = 2 * d
    sx = widths[:d]
    sy = widths[d:]
    c = tuple(Fraction(-centers[i]) / sx[i] for i in range(d))
    c += tuple(Fraction(-sy[j]) * Fraction(linear[j]) for j in range(d))
    xi = (Fraction(0),) * d + tuple(Fraction(-centers[d + j]) / sy[j]
                                    for j in range(d))
    qc = geo.project_perp(c)
    py = geo.project(xi)
    m_suf = len(geo.projected)
    x0 = list(qc)
    for a, zval in zip(range(m_suf), z[:m_suf]):
        if zval:
            x0 = [u + F(zval) * v for u, v in zip(x0, geo.projected[a])]
    y0 = [Fraction(0)] * D
    for b, zval in enumerate(z[m_suf:]):
        if zval:
            y0 = [u + F(zval) * v for u, v in zip(y0, geo.dual[b])]
    y0 = [u - v for u, v in zip(y0, py)]
    x0 = tuple(x0)
    y0 = tuple(y0)
    length2 = dot(x0, x0) + dot(y0, y0)

    # Projection matrices P and P_perp in R^D, exact.
    P = [[sum((geo.prefix_orth[l][i] * geo.prefix_orth[l][j] /
               geo.prefix_sq[l] for l in range(len(geo.prefix_orth))),
              Fraction(0)) for j in range(D)] for i in range(D)]
    Pperp = [[(Fraction(1) if i == j else Fraction(0)) - P[i][j]
              for j in range(D)] for i in range(D)]

    var_index = {}
    extra_index = {}
    next_var = 1
    for axis in range(2 * d):
        var_index[axis] = next_var
        if axis_specs[axis]["fine"]:
            extra_index[axis] = next_var + 1
            next_var += 2
        else:
            next_var += 1
    s_dim = next_var - 1
    Hdim = 1 + s_dim
    dvec = {}
    for axis in range(2 * d):
        slope = Fraction(axis_specs[axis]["slope"])
        v = [Fraction(0)] * Hdim
        v[0] = -slope / 2
        v[var_index[axis]] = slope
        dvec[axis] = v

    def add_outer(M, coeff, u, v):
        if not coeff:
            return
        for i in range(Hdim):
            if not u[i] and not v[i]:
                continue
            for j in range(Hdim):
                if u[i] and v[j]:
                    M[i][j] += coeff * u[i] * v[j]

    def add_linear(M, coeff, v):
        if not coeff:
            return
        M[0][0] += 2 * coeff * v[0]
        for j in range(1, Hdim):
            if v[j]:
                M[0][j] += coeff * v[j]
                M[j][0] += coeff * v[j]

    Ma = [[Fraction(0)] * Hdim for _ in range(Hdim)]
    Mb = [[Fraction(0)] * Hdim for _ in range(Hdim)]
    Ma[0][0] -= length2
    # real linear terms
    for i in range(d):
        add_linear(Ma, x0[i], dvec[i])          # +2 z_x_i <x0,Pperp e_i>
        add_linear(Ma, -y0[d + i], dvec[d + i])  # -2 z_y_i <y0,P e_{d+i}>
    # real quadratic x block: -Pperp[i][k] z_xi z_xk
    for i in range(d):
        for k in range(d):
            add_outer(Ma, -Pperp[i][k], dvec[i], dvec[k])
    # real quadratic y block: -P[d+i][d+k] z_yi z_yk
    for i in range(d):
        for k in range(d):
            add_outer(Ma, -P[d + i][d + k], dvec[d + i], dvec[d + k])
    # imaginary linear terms from 2i delta_phi
    for i in range(d):
        add_linear(Mb, -y0[i], dvec[i])          # -2 y0[i] z_xi
        add_linear(Mb, -x0[d + i], dvec[d + i])  # -2 x0[d+i] z_yi
    # imaginary cross x_i y_j: 2 Pperp[i][d+j] z_xi z_yj
    for i in range(d):
        for j in range(d):
            coeff = Pperp[i][d + j]
            if coeff:
                add_outer(Mb, coeff, dvec[i], dvec[d + j])
                add_outer(Mb, coeff, dvec[d + j], dvec[i])
    # fine weight -(CUTOFF^2/3) (u_axis + u_extra)^2
    fine_coeff = -Fraction(CUTOFF * CUTOFF, 3)
    for axis in range(2 * d):
        if axis_specs[axis]["fine"]:
            i1 = var_index[axis]
            i2 = extra_index[axis]
            for a in (i1, i2):
                for b in (i1, i2):
                    Ma[a][b] += fine_coeff

    def q_direct(u):
        # u length s_dim in [0,1]^s_dim
        h = (Fraction(1),) + tuple(F(x) for x in u)
        alpha0 = [Fraction(0)] * D
        beta0 = [Fraction(0)] * D
        for i in range(d):
            zx = dvec[i][0] + sum((dvec[i][j] * h[j] for j in range(1, Hdim)),
                                  Fraction(0))
            alpha0[i] = zx
            zy = dvec[d + i][0] + sum((dvec[d + i][j] * h[j]
                                       for j in range(1, Hdim)), Fraction(0))
            beta0[d + i] = zy
        Pa = [sum((Pperp[i][j] * alpha0[j] for j in range(D)), Fraction(0))
              for i in range(D)]
        Pb = [sum((P[i][j] * beta0[j] for j in range(D)), Fraction(0))
              for i in range(D)]
        X = tuple(x0[i] - Pa[i] for i in range(D))
        Y = tuple(y0[i] + Pb[i] for i in range(D))
        real = -dot(X, X) - dot(Y, Y)
        for axis in range(2 * d):
            if axis_specs[axis]["fine"]:
                uv = h[var_index[axis]] + h[extra_index[axis]]
                real -= Fraction(CUTOFF * CUTOFF, 3) * uv * uv
        delta = (-sum((beta0[i] * x0[i] for i in range(D)), Fraction(0))
                 - sum((y0[i] * alpha0[i] for i in range(D)), Fraction(0))
                 + sum((beta0[i] * Pa[i] for i in range(D)), Fraction(0)))
        imag = 2 * delta
        qM_real = sum((h[i] * Ma[i][j] * h[j]
                       for i in range(Hdim) for j in range(Hdim)), Fraction(0))
        qM_imag = sum((h[i] * Mb[i][j] * h[j]
                       for i in range(Hdim) for j in range(Hdim)), Fraction(0))
        return real, imag, qM_real, qM_imag

    return Ma, Mb, q_direct, dict(Hdim=Hdim, s_dim=s_dim, x0=x0, y0=y0,
                                  P=P, Pperp=Pperp, dvec=dvec,
                                  var_index=var_index, extra_index=extra_index)


def restrict_face(Ma, Mb, ring, face, s_dim):
    """Restrict complex homogeneous matrix (Ma,Mb) to a cube face.

    face is tuple of length s_dim with -1 free, 0 fixed at 0, 1 fixed at 1.
    Returns complex matrix on {homogeneous} U free coordinates.
    """
    free = [j + 1 for j, side in enumerate(face) if side == -1]
    fixed = [(j + 1, side) for j, side in enumerate(face) if side != -1]
    idxs = [0] + free
    n = len(idxs)
    R = [[(Ma[idxs[i]][idxs[j]], Mb[idxs[i]][idxs[j]]) for j in range(n)]
         for i in range(n)]
    for j, side in fixed:
        if side:
            for a in range(n):
                ia = idxs[a]
                val = (Ma[ia][j], Mb[ia][j])
                R[a][0] = c_add(R[a][0], val)
                R[0][a] = c_add(R[0][a], val)
            diag = (Ma[j][j], Mb[j][j])
            R[0][0] = c_add(R[0][0], diag)
    return R


def solve_real_system(A, b):
    n = len(A)
    M = [[F(A[i][j]) for j in range(n)] + [F(b[i])] for i in range(n)]
    r = 0
    pivots = []
    for c in range(n):
        piv = None
        for i in range(r, n):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(n):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [a - f * bb for a, bb in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    for i in range(r, n):
        if M[i][n]:
            return None
    x = [Fraction(0)] * n
    for i, c in enumerate(pivots):
        x[c] = M[i][n]
    return x


def solve_complex_system(A, b):
    """Solve A z = b over Q(i), returning one solution or None."""
    n = len(A)
    R = [[Fraction(0)] * (2 * n) for _ in range(2 * n)]
    rhs = [Fraction(0)] * (2 * n)
    for i in range(n):
        for j in range(n):
            ar, ai = A[i][j]
            R[i][j] = ar
            R[i][n + j] = -ai
            R[n + i][j] = ai
            R[n + i][n + j] = ar
        rhs[i] = b[i][0]
        rhs[n + i] = b[i][1]
    sol = solve_real_system(R, rhs)
    if sol is None:
        return None
    return tuple((sol[j], sol[n + j]) for j in range(n))


def face_direction(a_complex, half_b):
    z = solve_complex_system(a_complex, half_b)
    if z is not None:
        return True, z
    # singular branch: find v with A v = 0 and b^T v = 1
    # solve A v = 0 plus b^T v = 1 (append row b^T, rhs (0..,1))
    n = len(a_complex)
    B = [list(row) for row in a_complex]
    rhs = [(Fraction(0), Fraction(0))] * n
    # append equation b^T v = 1 (use half_b*2 or half_b; normalized)
    B.append([(2 * half_b[j][0], 2 * half_b[j][1]) for j in range(n)])
    rhs.append((Fraction(1), Fraction(0)))
    # least solve rectangular via normal equations? Here overdetermined; use
    # real 2n x 2n with extra equation: solve via rectangular RREF
    rows = 2 * n + 2
    cols = 2 * n
    M = [[Fraction(0)] * (cols + 1) for _ in range(rows)]
    for i in range(n):
        for j in range(n):
            ar, ai = B[i][j]
            M[i][j] = ar
            M[i][n + j] = -ai
            M[n + i][j] = ai
            M[n + i][n + j] = ar
    for j in range(n):
        ar, ai = B[n][j]
        M[2 * n][j] = ar
        M[2 * n][n + j] = -ai
        M[2 * n + 1][j] = ai
        M[2 * n + 1][n + j] = ar
    M[2 * n][cols] = rhs[n][0]
    M[2 * n + 1][cols] = rhs[n][1]
    # RREF
    r = 0
    pivots = []
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [a - f * bb for a, bb in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    for i in range(r, rows):
        if M[i][cols]:
            raise ArithmeticError("singular face direction missing")
    sol = [Fraction(0)] * cols
    for i, c in enumerate(pivots):
        sol[c] = M[i][cols]
    return False, tuple((sol[j], sol[n + j]) for j in range(n))


def enumeration_shift(geo, widths, linear, centers):
    d = len(widths) // 2
    sy = widths[d:]
    c_vec = tuple(Fraction(-centers[i]) / widths[i] for i in range(d))
    c_vec += tuple(Fraction(-sy[j]) * Fraction(linear[j]) for j in range(d))
    xi_vec = (Fraction(0),) * d + tuple(Fraction(-centers[d + j]) / sy[j]
                                       for j in range(d))
    qc = geo.project_perp(c_vec)
    px = geo.project(xi_vec)
    return tuple(qc[i] - px[i] for i in range(2 * d))


def first_retained_point(geo, widths, linear, centers):
    shift = enumeration_shift(geo, widths, linear, centers)
    for bound in (Fraction(1), Fraction(4), Fraction(16), Fraction(64),
                  Fraction(256)):
        pts = list(sphere(geo.gso, shift, bound))
        if pts:
            return pts[0][0], bound, len(pts)
    raise ArithmeticError("no lattice point found in toy ball")


def section_integration(pipeline, instances):
    print("\n" + "=" * 78)
    print("3. WINDOW/INTEGRATION QUADRATIC q_0, FACE RESTRICTIONS, EDGE MATRICES")
    print("=" * 78)
    inst2 = instances[("F25", 2)]
    d = 2
    kappa = inst2["kappa"]
    alpha = inst2["alpha"]
    A2 = [[Fraction(alpha[i][j] % kappa, kappa) for j in range(d)]
          for i in range(d)]
    beta2 = inst2["beta"]
    v2 = [Fraction(beta2[b] % kappa, kappa) for b in range(d)]
    sx = [Fraction(1), Fraction(1, 2)]
    sy = [Fraction(1), Fraction(1, 2)]
    widths = tuple(sx + sy)
    geo = build_geometry(A2, sx, sy)
    print(f"  Toy instance F25 d=2: aux r={inst2['r']}, t_r={inst2['t']}, "
          f"kappa={kappa}, B={inst2['B']}")
    print(f"  widths sx={[fmt(x) for x in sx]}, sy={[fmt(x) for x in sy]}; "
          f"split_lattice k={geo.k} (D={geo.D})")
    print("  A2^(t=1) =", [[fmt(x) for x in row] for row in A2])
    print("  v^(t=1)  =", [fmt(x) for x in v2])
    # Find a first retained lattice point with small toy radius, centers at B/2.
    B = inst2["B"]
    centers = tuple(Fraction(B, 2) for _ in range(2 * d))
    linear = tuple(v2)
    found, used_bound, npoints = first_retained_point(geo, widths, linear,
                                                      centers)
    print(f"  first retained point z={found} (toy ball bound R^2={used_bound}, "
          f"points in ball={npoints})")

    # all-coarse axes: s'=4, 81 faces
    specs_coarse = [{"fine": False, "slope": 1} for _ in range(2 * d)]
    Ma, Mb, q_direct, meta = build_integration_q(
        geo, widths, linear, centers, specs_coarse, found)
    # verification against direct q_0 formula at deterministic points
    rng = random.Random(4242)
    check_ok = True
    for _ in range(8):
        u = [Fraction(rng.randrange(0, 9), 8) for _ in range(meta["s_dim"])]
        real, imag, qr, qi = q_direct(u)
        if real != qr or imag != qi:
            check_ok = False
    print(f"  all-coarse q_0: dimension s'={meta['s_dim']} (homogeneous "
          f"{meta['Hdim']}x{meta['Hdim']}); direct-vs-matrix exact check: "
          f"{'PASS' if check_ok else 'FAIL'} (8 rational points)")
    print_matrix("q_0 real homogeneous matrix Ma (coarse)", Ma)
    print_matrix("q_0 imag homogeneous matrix Mb (coarse)", Mb)
    pair_coarse = [[(Ma[i][j], Mb[i][j]) for j in range(meta["Hdim"])]
                   for i in range(meta["Hdim"])]
    print_complex_row("q_0 complex homogeneous matrix (coarse)", pair_coarse)
    # real / imag separate ranks for full face
    print(f"    real part alone: rank={mat_rank(Ma)}, dispL={disp_ranks(Ma)[0]}, "
          f"dispU={disp_ranks(Ma)[1]}; imag part alone: rank={mat_rank(Mb)}, "
          f"dispL={disp_ranks(Mb)[0]}, dispU={disp_ranks(Mb)[1]}")
    # translation check: shift centers by 1 -> only row/col 0 of Ma,Mb changes;
    # quadratic free-free block unchanged.
    centers_t = tuple(c + 1 for c in centers)
    Ma_t, Mb_t, _, _ = build_integration_q(geo, widths, linear, centers_t,
                                           specs_coarse, found)
    quad_same = all(Ma[i][j] == Ma_t[i][j] and Mb[i][j] == Mb_t[i][j]
                    for i in range(1, meta["Hdim"])
                    for j in range(1, meta["Hdim"]))
    print(f"  center translation (all centers +1): free-free quadratic block "
          f"unchanged={quad_same}; only linear/constant (row/col 0) changes")

    # face restriction scan over {-1,0,1}^s'
    sdim = meta["s_dim"]
    by_dim = defaultdict(lambda: Counter())
    all_face_stats = []
    for face in product((-1, 0, 1), repeat=sdim):
        R = restrict_face(Ma, Mb, None, face, sdim)
        st = complex_stats(R)
        free_dim = face.count(-1)
        key = (st["rank"], st["disp_l"], st["disp_u"])
        by_dim[free_dim][key] += 1
        all_face_stats.append((free_dim, st))
    print(f"  face restrictions on all 3^{sdim}={3**sdim} faces of the cube "
          f"(complex homogeneous matrices):")
    for dim in sorted(by_dim, reverse=True):
        total = sum(by_dim[dim].values())
        items = ", ".join(f"(rank,dispL,dispU)={k}: {v}" for k, v in
                          sorted(by_dim[dim].items()))
        print(f"    free dim={dim} ({total} faces): {items}")

    # one-fine-axis case for dimension and full-face stats (s'=5)
    specs_mixed = [{"fine": (axis == 1), "slope": (CUTOFF if axis == 1 else 1)}
                   for axis in range(2 * d)]
    Ma_f, Mb_f, q_f, meta_f = build_integration_q(
        geo, widths, linear, centers, specs_mixed, found)
    pair_f = [[(Ma_f[i][j], Mb_f[i][j]) for j in range(meta_f["Hdim"])]
              for i in range(meta_f["Hdim"])]
    print(f"  one-fine-axis window (axis 1 fine, CUTOFF={CUTOFF}): "
          f"s'={meta_f['s_dim']}, homogeneous {meta_f['Hdim']}x{meta_f['Hdim']}")
    print_complex_row("q_0 complex homogeneous matrix (1 fine axis)", pair_f)
    print(f"    real part rank={mat_rank(Ma_f)} dispL={disp_ranks(Ma_f)[0]}; "
          f"imag part rank={mat_rank(Mb_f)} dispL={disp_ranks(Mb_f)[0]}")

    # Mixed-prefix geometry: the actual split above put pure-y width rows in
    # the prefix, so the integration cross block vanishes in that tiny case.
    # A valid partial-Poisson split can have a mixed prefix (the first x-row
    # of F_0 already mixes x and y coordinates).  Test that case explicitly
    # to exercise nonzero cross-coupling in q_0.
    F0_2 = build_F0(A2, sx, sy)
    geo_mix = Geometry(F0_2, 1)
    found_m, bound_m, npts_m = first_retained_point(geo_mix, widths, linear,
                                                    centers)
    Ma_m, Mb_m, q_m, meta_m = build_integration_q(
        geo_mix, widths, linear, centers, specs_coarse, found_m)
    pair_m = [[(Ma_m[i][j], Mb_m[i][j]) for j in range(meta_m["Hdim"])]
              for i in range(meta_m["Hdim"])]
    # verify direct evaluation on mixed geometry too
    check_m = True
    for _ in range(5):
        u = [Fraction(rng.randrange(0, 9), 8) for _ in range(meta_m["s_dim"])]
        real, imag, qr, qi = q_m(u)
        if real != qr or imag != qi:
            check_m = False
    cross_quad = any(Mb_m[1 + i][1 + d + j] != 0 for i in range(d)
                     for j in range(d)) or \
        any(Mb_m[1 + d + j][1 + i] != 0 for i in range(d) for j in range(d))
    print(f"  mixed-prefix geometry Geometry(F0,k=1): split prefix mixes x/y; "
          f"point z={found_m} (bound {bound_m}, points {npts_m}); "
          f"direct check={'PASS' if check_m else 'FAIL'}; "
          f"nonzero x-y quadratic imag cross={cross_quad}")
    print_complex_row("q_0 complex homogeneous matrix (mixed prefix)", pair_m)
    print(f"    real part rank={mat_rank(Ma_m)} dispL={disp_ranks(Ma_m)[0]}; "
          f"imag part rank={mat_rank(Mb_m)} dispL={disp_ranks(Mb_m)[0]}; "
          f"imag dispU={disp_ranks(Mb_m)[1]}")
    print_matrix("mixed-prefix q_0 imag matrix Mb", Mb_m)

    # Moment edge transfer matrix from a regular face recurrence.
    # Search faces of positive dimension for b in the image of A (eq. face1).
    chosen_face = None
    chosen_data = None
    for face_try in product((-1, 0, 1), repeat=sdim):
        free_try = [j for j, side in enumerate(face_try) if side == -1]
        if not free_try:
            continue
        # homogeneous coordinates: 0 = homogeneous, 1..sdim = variables
        idxs0 = [0] + [1 + j for j in free_try]
        R0 = restrict_face(Ma, Mb, None, face_try, sdim)
        # R0 already in basis [homogeneous]+free; free block indices 1..l
        l_try = len(free_try)
        a_free = [[R0[1 + i][1 + j] for j in range(l_try)] for i in range(l_try)]
        half_b = [R0[1 + i][0] for i in range(l_try)]
        c_const = R0[0][0]
        in_image, vec = face_direction(a_free, half_b)
        if in_image:
            chosen_face = face_try
            z_dot_b = (Fraction(0), Fraction(0))
            for z_i, hb in zip(vec, half_b):
                z_dot_b = c_add(z_dot_b, c_mul(z_i, hb))
            factor = c_mul((Fraction(2), Fraction(0)), c_sub(c_const, z_dot_b))
            chosen_data = (l_try, in_image, factor)
            break
    if chosen_data is None:
        raise ArithmeticError("no regular face found for edge matrix")
    ell, in_image, factor = chosen_data
    print(f"  moment edge recurrence on a regular face {chosen_face}: "
          f"free dim l={ell}, b in image of A={in_image}, "
          f"factor=({fmt(factor[0])}, {fmt(factor[1])})i")
    for size in (4, 8):
        # Transfer from one child moment vector to parent after forward
        # substitution: lower triangular, y_j=(x_j + factor*y_{j-1})/(l+2j).
        L = [[(Fraction(0), Fraction(0))] * size for _ in range(size)]
        for j in range(size):
            denom = (Fraction(ell + 2 * j), Fraction(0))
            L[j][j] = c_div((Fraction(1), Fraction(0)), denom)
            if j:
                L[j][j - 1] = c_div(factor, denom)
        print_complex_row(f"moment edge transfer L (size {size})", L)

    return dict(geo=geo, widths=widths, linear=linear, centers=centers,
                found=found, Ma=Ma, Mb=Mb, meta=meta,
                face_summary=dict(by_dim), pair_coarse=pair_coarse)


# ---------------------------------------------------------------------------
# Section 7: reconstruction and Fourier inversion
# ---------------------------------------------------------------------------

def poly_divided_difference(rule, W, T):
    """C_W(Y) = (F(Y)-F(T))/(Y-T) mod W for monic F=Y^m-sum rule_i Y^i."""
    m = len(rule)
    # high-to-low coefficients of F: p[m]=1, p[i]=-rule[i]
    p = [0] * (m + 1)
    p[m] = 1
    for i, ri in enumerate(rule):
        p[i] = (-ri) % W
    F_T = 0
    pw = 1
    for i in range(m + 1):
        F_T = (F_T + p[i] * pw) % W
        pw = pw * T % W
    p[0] = (p[0] - F_T) % W
    # divide P(Y) by (Y-T): P=(Y-T)Q, Q degree m-1
    Q = [0] * m
    Q[m - 1] = p[m] % W  # =1
    for k in range(m - 1, 0, -1):
        # p[k] = Q[k-1] - T*Q[k]  => Q[k-1] = p[k] + T Q[k]
        Q[k - 1] = (p[k] + T * Q[k]) % W
    # check constant: p[0] == -T*Q[0] mod W
    if (p[0] + T * Q[0]) % W != 0:
        raise ArithmeticError("synthetic division failed")
    return tuple(Q)


def poly_mul_mod(a, b, rule, mod):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k] % mod
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple(v % mod for v in t[:m])


def poly_mul_plain_mod(a, b, mod):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % mod
    return tuple(out)


def poly_mul_mod_Q(a, b, rule):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k]
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple(t[:m])


def multiply_matrix_mod(U, rule):
    """Matrix of multiplication by U in the monic quotient (columns are Y^k U)."""
    m = len(rule)
    cols = []
    for k in range(m):
        e = [0] * m
        e[k] = 1
        cols.append(poly_mul_mod_Q(U, tuple(e), rule))
    return [[Fraction(cols[j][i]) for j in range(m)] for i in range(m)]


def section_reconstruction():
    print("\n" + "=" * 78)
    print("4. RECONSTRUCTION LATTICE, MULTIPLIER, MULTIPLICATION MATRIX, DFT")
    print("=" * 78)
    for name, p, rule, q, blocksize in [
            ("F25", 5, (3, 0), 25, 2),
            ("F16", 2, (1, 1, 0, 0), 16, 2)]:
        ctx = FieldCtx(name, p, rule, q)
        # choose small primes r != p with a root t_r; first blocksize primes
        chosen = []
        r = max(3, p + 1 if p % 2 == 0 else p + 2)
        if r % 2 == 0:
            r += 1
        while len(chosen) < blocksize:
            if is_prime(r) and r != p:
                roots = roots_mod_prime(rule, r)
                if roots:
                    chosen.append((r, roots[0]))
            r += 2
        W = 1
        for r_i, _ in chosen:
            W *= r_i
        T = 0
        for r_i, t_i in chosen:
            part = W // r_i
            T = (T + t_i * part * pow(part, -1, r_i)) % W
        C_W = poly_divided_difference(rule, W, T)
        m = len(rule)
        # verify C_W identity mod W: (Y-T)C_W(Y) = F(Y)-F(T) as plain polys
        shift_poly = ((-T) % W, 1 % W)
        prod = poly_mul_plain_mod(C_W, shift_poly, W)
        F_T = 0
        pw = 1
        for i, ri in enumerate(rule):
            F_T = (F_T - ri * pw) % W
            pw = pw * T % W
        F_T = (F_T + pow(T, m, W)) % W
        Fpoly = [(-ri) % W for ri in rule] + [1 % W]
        Fpoly[0] = (Fpoly[0] - F_T) % W
        identity_ok = (prod == tuple(Fpoly))
        # lattice rows m x m
        lat = []
        for k in range(m - 1):
            row = [0] * m
            row[k] = W
            lat.append(row)
        lat.append(list(C_W))
        lat_frac = [[Fraction(x) for x in row] for row in lat]
        ev = []
        red, E, ev = lll_rational(lat_frac, events=ev)
        U_W = tuple(int(x) for x in red[0])
        if all(c % p == 0 for c in U_W):
            # deterministic fallback: first reduced basis row nonzero mod p
            for cand in red:
                ci = tuple(int(x) for x in cand)
                if any(c % p for c in ci):
                    U_W = ci
                    break
        nonzero_mod_p = any(c % p for c in U_W)
        # verify (Y - t_r) U_W = 0 mod (F, r) for each r in block
        annih = True
        for r_i, t_i in chosen:
            ym = tuple(((-t_i) % r_i if i == 0 else (1 % r_i if i == 1 else 0))
                       for i in range(m))
            Umod = tuple(c % r_i for c in U_W)
            if any(poly_mul_mod(ym, Umod, rule, r_i)):
                annih = False
        M_U = multiply_matrix_mod(U_W, rule)
        print(f"\n  {name}, m={m}, block primes={chosen}, W={W}, "
              f"CRT root T_W={T}")
        print(f"    C_W coeffs (low->high)={C_W}; divided-difference identity "
              f"mod W: {identity_ok}")
        print_matrix("reconstruction lattice rows W*Y^k, C_W", lat_frac)
        print(f"    LLL events={len(ev)}; first reduced vector U_W={U_W}; "
              f"nonzero mod p={nonzero_mod_p}; annihilates every (Y-t_r) "
              f"in block mod (F,r)={annih}")
        print_matrix("multiplication-by-U_W matrix mod F_nu", M_U)
        print_stat_row("reconstruction lattice", lat_frac)
        print_stat_row("LLL first vector U_W (row)", [list(map(Fraction, U_W))])
        print_stat_row("multiplication matrix M_U", M_U)
        # max coefficient bits growth
        print(f"    max bits: W={W.bit_length()}, C_W={max(abs(c).bit_length() for c in C_W)}, "
              f"U_W={max(abs(c).bit_length() for c in U_W)}, "
              f"M_U={max(abs(int(x)).bit_length() for row in M_U for x in row)}")
        # product of two local blocks if a second block exists
        chosen2 = []
        r = chosen[-1][0] + 2
        while len(chosen2) < blocksize:
            if is_prime(r) and r != p:
                roots = roots_mod_prime(rule, r)
                if roots:
                    chosen2.append((r, roots[0]))
            r += 2
        # second block is independent; U2 construction below
        W2 = 1
        for r_i, _ in chosen2:
            W2 *= r_i
        T2 = 0
        for r_i, t_i in chosen2:
            part = W2 // r_i
            T2 = (T2 + t_i * part * pow(part, -1, r_i)) % W2
        C2 = poly_divided_difference(rule, W2, T2)
        lat2 = []
        for k in range(m - 1):
            row = [0] * m
            row[k] = W2
            lat2.append(row)
        lat2.append(list(C2))
        red2, _, _ = lll_rational([[Fraction(x) for x in row] for row in lat2])
        U2 = tuple(int(x) for x in red2[0])
        prodU = poly_mul_mod_Q(U_W, U2, rule)
        print(f"    second block primes={chosen2}, W2={W2}; product U_W*U_W2 "
              f"coeff max bits={max(abs(c).bit_length() for c in prodU)}")

    # DFT inversion matrix control mod r=11, kappa=10
    r = 11
    kappa = r - 1
    w, logs = cached_logs(r)
    # m=1 field-style phase kappa excluded from modulus? Use r=11, D_tu=w^{tu}
    DFT = [[pow(w, (t * u) % kappa, r) for u in range(kappa)]
           for t in range(kappa)]
    dl_mat = disp_matrix(DFT, "lower")
    du_mat = disp_matrix(DFT, "upper")
    print(f"\n  Fourier inversion DFT control mod r={r}, kappa={kappa}, w={w}:")
    print(f"    DFT size {kappa}x{kappa} (entries w^(tu) mod r, treated mod r): "
          f"rank mod r={rank_mod_int(DFT, r)}, dispL rank mod r="
          f"{rank_mod_int(dl_mat, r)}, dispU rank mod r="
          f"{rank_mod_int(du_mat, r)}")
    print("    Actual Hexagon inversion accumulates scalar (1/kappa) sum_t F_t S_t;")
    print("    no dense DFT or phase-matrix matvec is performed per box.")


# ---------------------------------------------------------------------------
# Section 8: structured vs dense matvec / cost accounting
# ---------------------------------------------------------------------------

NTT_MOD = 998244353
NTT_ROOT = 3


def ntt(a, invert):
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        wlen = pow(NTT_ROOT, (NTT_MOD - 1) // length, NTT_MOD)
        if invert:
            wlen = pow(wlen, NTT_MOD - 2, NTT_MOD)
        half = length // 2
        for i in range(0, n, length):
            wcur = 1
            for j in range(i, i + half):
                u = a[j]
                v = a[j + half] * wcur % NTT_MOD
                a[j] = (u + v) % NTT_MOD
                a[j + half] = (u - v) % NTT_MOD
                wcur = wcur * wlen % NTT_MOD
        length <<= 1
    if invert:
        inv_n = pow(n, NTT_MOD - 2, NTT_MOD)
        for i in range(n):
            a[i] = a[i] * inv_n % NTT_MOD


def conv_ntt(a, b):
    need = len(a) + len(b) - 1
    n = 1
    while n < need:
        n <<= 1
    fa = [x % NTT_MOD for x in a] + [0] * (n - len(a))
    fb = [x % NTT_MOD for x in b] + [0] * (n - len(b))
    ntt(fa, False)
    ntt(fb, False)
    for i in range(n):
        fa[i] = fa[i] * fb[i] % NTT_MOD
    ntt(fa, True)
    return fa[:need]


def hankel_dense(u, v):
    d = len(v)
    return [sum(u[i + j] * v[j] for j in range(d)) % NTT_MOD for i in range(d)]


def hankel_ntt(u, v):
    d = len(v)
    c = conv_ntt(list(reversed(u)), v)
    return [c[2 * d - 2 - i] % NTT_MOD for i in range(d)]


def section_cost():
    print("\n" + "=" * 78)
    print("5. COST ACCOUNTING: STRUCTURED VS DENSE MATVEC AND HEXAGON SCALES")
    print("=" * 78)
    print("  Exact mod-998244353 Hankel convolution vs dense d^2 multiplication:")
    print("  d   denseMults  nttSize  butterflies(3 NTT)  dense_us  hankelNTT_us  speedup  correct")
    rng = random.Random(991)
    for d, reps in [(2, 300), (4, 300), (8, 200), (16, 100), (32, 40),
                    (64, 15), (128, 5)]:
        u = [rng.randrange(NTT_MOD) for _ in range(2 * d - 1)]
        v = [rng.randrange(NTT_MOD) for _ in range(d)]
        ok = hankel_dense(u, v) == hankel_ntt(u, v)
        t0 = time.perf_counter()
        for _ in range(reps):
            hankel_dense(u, v)
        td = (time.perf_counter() - t0) / reps * 1e6
        t0 = time.perf_counter()
        for _ in range(reps):
            hankel_ntt(u, v)
        tn = (time.perf_counter() - t0) / reps * 1e6
        ntt_size = 1
        while ntt_size < 2 * d - 1:
            ntt_size <<= 1
        butterflies = 3 * (ntt_size // 2) * (ntt_size.bit_length() - 1)
        print(f"  {d:<3} {d*d:<10} {ntt_size:<8} {butterflies:<18} "
              f"{td:<9.2f} {tn:<13.2f} {td/tn:<8.2f} {ok}")
    print("  Note: NTT benchmark uses one prime 998244353.  Hexagon phases are")
    print("  rational denominators kappa=r-1 (or composite moduli), so exact")
    print("  convolution needs CRT/sign recovery across enough primes to clear")
    print("  coefficient bounds, plus conversion to/from the structured sequence.")
    print("  For d<=17 (Hexagon n<=1024) dense d^2<=289 is already the small side.")

    print("\n  Hexagon-like parameter scales (official cost.tex digit formula):")
    print("  n=log2(q)  d  B          dense A cells d^2  Hankel params 2d-1  "
          "F0/Gram cells 4d^2  NTTlen  denseMults  NTTmult(3NTT+pointwise)")
    # d from C10 table for consistent official digits
    table = [(32, 5, 128), (64, 6, 2048), (128, 7, 524288),
             (256, 10, 67108864), (512, 13, 1099511627776),
             (1024, 17, 2305843009213693952)]
    for n, d, B in table:
        ntt_size = 1
        while ntt_size < 2 * d - 1:
            ntt_size <<= 1
        ntt_mults = 3 * (ntt_size // 2) * (ntt_size.bit_length() - 1) + ntt_size
        print(f"  {n:<9} {d:<2} {B:<10} {d*d:<16} {2*d-1:<14} {4*d*d:<18} "
              f"{ntt_size:<7} {d*d:<10} {ntt_mults}")
    print("  Dominant Hexagon work is not A matvec: cost.tex has")
    print("    T <= poly(n) * (R0^3 + R0^2 * 2^{O(d)} X^{3d}),")
    print("  with at most 2^{4*lambda} window groups per bilinear sum, exact")
    print("  lattice reduction/HKZ per group, node enumeration, and a face")
    print("  moment recursion at each retained leaf.  All those matrices are")
    print("  materialized dense (F_0, G, projections, duals, face blocks).")
    print("  Even an O(d log d) A-matvec would be subleading and is not used.")
    print("\n  Stage usage / repeated-product accounting (Hexagon sources):")
    print("  * S1 A^(t): entrywise scaling of alpha for each retained prime r,")
    print("    box and frequency t; O(d) work if kept as the 2d-1 sequence u_k,")
    print("    O(d^2) cells if flattened.  No A*y matvec in the evaluator.")
    print("  * S2 F_0: assembled once per (frequency, width tuple) geometry;")
    print("    O(d^2) scaling/copy from A, no matrix-vector product with A.")
    print("  * S3 Gram: D^2 dot products of length D (O(D^3)=O(d^3)) once per")
    print("    geometry; dense rational data; not a matvec with A.")
    print("  * S4/S5 LLL/HKZ/split/dual/projection: per geometry, O(events*d)")
    print("    row updates and O(D^3) rational solves, all on dense bases.")
    print("  * Enumeration: one fixed cross matrix per geometry; each retained")
    print("    point evaluates a quadratic form (repeated scalar bilinear")
    print("    evaluation), never a repeated matvec by the phase matrix A.")
    print("  * S6 face moments: every retained leaf runs all 3^{s'} faces; edge")
    print("    matrices have size about N+s'-dim+1 (N=2^{20}lambda formally)")
    print("    and are dense lower-triangular transfer operators.")
    print("  * S7 reconstruction: LLL once per prime block, then multiplication")
    print("    by U_W mod F_nu (O(m^2), m <= log_2 q) per rescan; scalar CRT.")
    print("\n  Tracked toy preprocessing/verification costs: exact Z-shift")
    print("  displacement rank is O(min(m,n)^3) rational ops in this script;")
    print("  structured sequence -> dense A conversion is O(d^2) writes and")
    print("  d^2 memory; displacement generators for a rank-2 Hankel need")
    print("  2d-1 entries (plus two boundary vectors); after F_0 the full")
    print("  (2d)x(2d) matrices have Theta(d) entries and Theta(d) displacement")
    print("  rank, so conversion loses the 2d-1 parameterization completely.")


# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------

def section_verdict():
    print("\n" + "=" * 78)
    print("6. VERDICT (EXACT FINITE TOY; NO ASYMPTOTIC ECDLP CLAIM)")
    print("=" * 78)
    print("  * S0 alpha and S1 A^(t): exact Hankel, displacement rank 0 or 2")
    print("    (never >2) for every genuine instance and every frequency")
    print("    t=0..kappa-1 tested (Hankel failures 0 throughout).")
    print("  * Digit-box and center translations leave the bilinear matrix A")
    print("    unchanged; only linear/constant phase terms change.")
    print("  * First structure loss: window width scaling / lattice basis F_0.")
    print("    - For nonuniform widths (the actual windows.tex regime), the")
    print("      A-carrying off-block -A*S_y already has full displacement rank d")
    print("      (generic nonuniform diagonal breaks Hankel in the block itself).")
    print("    - Even for artificial uniform widths where -A*S_y keeps disp rank 2,")
    print("      the full 2d x 2d basis F_0 has Theta(d) displacement rank because")
    print("      its diagonal width blocks and block-triangular structure are not")
    print("      Hankel; its Gram matrix G=F_0 F_0^T is dense/full rank 2d and")
    print("      displacement rank 2d.")
    print("  * Later stages do not recover bounded displacement rank: ordinary")
    print("    ranks are full on nonempty blocks; displacement ranks grow with")
    print("    dimension, typically full or within 1-2 of full (examples: B 5/6,")
    print("    H_phase 4/6, q_0 4/5 or 6/6, face matrices ~dim, edge L 4/4 and")
    print("    8/8, M_U 4/4 on F16), with growing rational heights.  The only")
    print("    low-rank exceptions are literal scaled/scrambled Hankel blocks")
    print("    (alpha/A, uniform off-block, and the diagonal-prefix cross block);")
    print("    those blocks are consumed by dense assembly, not repeated matvecs.")
    print("  * No materially contributing stage retains a structured fast")
    print("    Hankel matvec: the evaluator materializes dense F_0/Gram and")
    print("    runs lattice reduction/enumeration/face integration; repeated")
    print("    applications of A itself do not occur per enumeration point or")
    print("    per face.  Stopping rule (disp rank Theta(d) before dominant")
    print("    lattice/face operations) is triggered at F_0.")
    print("  * Only preprocessing/storage dedup survives: represent alpha via")
    print("    2d-1 logarithms instead of d^2 cells, and avoid flattening U_{a+b};")
    print("    this is polynomial bookkeeping and does not change the leading")
    print("    2*sqrt(6)*X exponent or create any O(n^(1/3)) or ECDLP claim.")


def main():
    print("C11-22 Hankel / displacement structure survival audit")
    print("Deterministic stdlib exact-rational toy; fixed seeds; no FLINT/Sage.")
    print("Convention: Delta(A) = Z_m A - A Z_n^T with Z lower shift (ones on")
    print("subdiagonal).  For Hankel A_ij=u_{i+j}, only first row/column of")
    print("Delta are nonzero, so disp rank <= 2.  Upper shift is also reported.")
    instances, main_inst = section_instances()
    pipeline = section_pipeline(main_inst)
    section_integration(pipeline, instances)
    section_reconstruction()
    section_cost()
    section_verdict()
    elapsed = time.perf_counter() - START
    print(f"\nRuntime: {elapsed:.3f} s (deterministic modulo machine timing)")


if __name__ == "__main__":
    main()
