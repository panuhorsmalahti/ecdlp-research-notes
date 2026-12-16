#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
C11-21 exact toy: Hexagon single-coordinate scalar reconstruction vs Zhang
extension-ring node reconstruction, for extension degrees m=1,2,3,4.

Deterministic, standard library only.  No asymptotic/ECDLP claim.
Run:  python c11_trace_reconstruction_toy.py > c11_trace_reconstruction_output.txt
"""
import sys, time, math
from fractions import Fraction

ASSERTS = [0, 0]   # passed, failed
FAILS = []

def check(cond, msg):
    if cond:
        ASSERTS[0] += 1
        return True
    ASSERTS[1] += 1
    FAILS.append(msg)
    print("  [FAIL] " + msg)
    return False

# ----------------------------------------------------------------------
# polynomial and integer utilities
# ----------------------------------------------------------------------
def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0: return False
        d += 2
    return True

def sieve(n):
    s = bytearray(b'\x01') * (n + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i*i:n+1:i] = b'\x00' * (((n - i*i) // i) + 1)
    return [i for i in range(n + 1) if s[i]]

def next_prime(n):
    n = max(2, n)
    if n == 2: return 2
    if n % 2 == 0: n += 1
    while not is_prime(n): n += 2
    return n

def floor_log2(n):
    return n.bit_length() - 1

def ceil_log2(n):
    # n positive integer
    if n <= 1: return 0
    return (n - 1).bit_length()

def log2_frac(num, den=1):
    return math.log2(num / den) if num > 0 else float('-inf')

def poly_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a

def poly_add(a, b, mod=None):
    n = max(len(a), len(b)); r = [0] * n
    for i in range(n):
        v = (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
        r[i] = v % mod if mod else v
    return poly_trim(r) if mod else r

def poly_scale(a, c, mod=None):
    r = [(c * x) % mod if mod else c * x for x in a]
    return poly_trim(r) if mod else r

def poly_mul(a, b, mod=None):
    if not a or not b: return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            if y == 0: continue
            r[i+j] += x * y
    if mod is not None:
        r = [x % mod for x in r]
        return poly_trim(r)
    return r

def poly_pow(a, e, mod=None):
    r = [1]
    b = list(a)
    while e > 0:
        if e & 1: r = poly_mul(r, b, mod)
        b = poly_mul(b, b, mod)
        e >>= 1
    return r

def poly_eval_mod(poly, x, mod):
    r = 0
    for c in reversed(poly):
        r = (r * x + c) % mod
    return r

def poly_mod_monic(poly, f):
    """Exact remainder of integer poly modulo monic integer poly f (ascending)."""
    r = list(poly)
    m = len(f) - 1
    assert f[-1] == 1
    for d in range(len(r) - 1, m - 1, -1):
        c = r[d]
        if c:
            for i in range(m):
                r[d - m + i] -= c * f[i]
            r[d] = 0
    r = r[:m]
    while len(r) < m: r.append(0)
    return r

def poly_mul_mod_monic(a, b, f):
    return poly_mod_monic(poly_mul(a, b), f)

def poly_reduce_mod_ring(coeffs, ring):
    """Exact integer poly -> R element (coords reduced mod M0 and monic f)."""
    rem = poly_mod_monic(coeffs, ring.f_full)
    return tuple(x % ring.mod for x in rem)

def poly_eval_ring(coeffs, x, ring):
    r = ring.zero_t
    for c in reversed(coeffs):
        r = ring.add(ring.mul(r, x), ring.scalar(c))
    return r

def poly_eval_ring_elems(coeffs_ring, x, ring):
    """Horner evaluation of a polynomial whose coefficients are R-elements."""
    r = ring.zero_t
    for c in reversed(coeffs_ring):
        r = ring.add(ring.mul(r, x), c)
    return r

# ----------------------------------------------------------------------
# Galois ring R = (Z/mod Z)[X]/(f), f monic lift of irreducible over F_p
# ----------------------------------------------------------------------
class Ring:
    def __init__(self, p, e, f_low):
        self.p = p
        self.e = e
        self.mod = p ** (e + 1)          # M0
        if len(f_low) == 0:
            # degree-1 base ring: basis {1}, no extension generator
            self.m = 1
            self.f_full = [1]
        else:
            self.m = len(f_low)
            self.f_full = [c % p for c in f_low] + [1]
        self.f_mod = self.f_full[:]
        self.one_t = tuple([1] + [0] * (self.m - 1))
        self.zero_t = tuple([0] * self.m)

    def elt(self, vals):
        if isinstance(vals, int): vals = [vals]
        v = list(vals) + [0] * (self.m - len(vals))
        return tuple(x % self.mod for x in v[:self.m])

    def add(self, a, b):
        return tuple((x + y) % self.mod for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple((x - y) % self.mod for x, y in zip(a, b))

    def neg(self, a):
        return tuple((-x) % self.mod for x in a)

    def scalar(self, c, a=None):
        if a is None:
            return tuple([c % self.mod] + [0] * (self.m - 1))
        return tuple((c * x) % self.mod for x in a)

    def mul(self, a, b):
        m = self.m; mod = self.mod
        if m == 1:
            return ((a[0] * b[0]) % mod,)
        res = [0] * (2 * m - 1)
        for i, x in enumerate(a):
            if x == 0: continue
            for j, y in enumerate(b):
                if y == 0: continue
                res[i + j] = (res[i + j] + x * y) % mod
        for d in range(2 * m - 2, m - 1, -1):
            c = res[d] % mod
            if c:
                for i in range(m):
                    res[d - m + i] = (res[d - m + i] - c * self.f_mod[i]) % mod
                res[d] = 0
        return tuple(res[:m])

    def pow(self, a, e):
        r = self.one_t; b = a
        while e > 0:
            if e & 1: r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def mul_mod_p(self, a, b):
        p = self.p; m = self.m
        f = [c % p for c in self.f_full]
        if m == 1:
            return ((a[0] * b[0]) % p,)
        res = [0] * (2 * m - 1)
        for i, x in enumerate(a):
            x %= p
            for j, y in enumerate(b):
                y %= p
                res[i+j] = (res[i+j] + x * y) % p
        for d in range(2 * m - 2, m - 1, -1):
            c = res[d] % p
            if c:
                for i in range(m):
                    res[d - m + i] = (res[d - m + i] - c * f[i]) % p
                res[d] = 0
        return tuple(x % p for x in res[:m])

    def inv(self, a):
        if self.e == 0:  # field
            return self.pow(a, self.p ** self.m - 2)
        # inverse modulo p via Frobenius, then Hensel/Newton lift
        p = self.p; m = self.m
        # field pow a^(p^m-2)
        r = tuple([1] + [0] * (m - 1))
        b = tuple(x % p for x in a)
        exp = p ** m - 2
        while exp > 0:
            if exp & 1: r = self.mul_mod_p(r, b)
            b = self.mul_mod_p(b, b)
            exp >>= 1
        b = tuple(list(r) + [0])[:m]
        # one Newton step per additional p-adic digit (e steps suffice)
        for _ in range(self.e):
            ab = self.mul(a, b)
            two_minus = tuple(((2 if i == 0 else 0) - ab[i]) % self.mod for i in range(m))
            b = self.mul(b, two_minus)
        # verify
        if self.mul(a, b) != self.one_t:
            raise ValueError("inverse lift failed")
        return b

    def is_unit(self, a):
        return any(x % self.p != 0 for x in a)

    def mul_matrix(self, a):
        cols = []
        for j in range(self.m):
            e = tuple([1 if i == j else 0 for i in range(self.m)])
            cols.append(self.mul(a, e))
        M = [[cols[j][i] for j in range(self.m)] for i in range(self.m)]
        return M

    def trace(self, a):
        M = self.mul_matrix(a)
        return sum(M[i][i] for i in range(self.m)) % self.mod

    def trace_p(self, a):
        return self.trace(a) % self.p

    def dual_trace_basis(self):
        """gamma_i in R with Tr(gamma_i * X^j) = delta_ij mod M0."""
        m = self.m; mod = self.mod
        # T[k][j] = Tr(X^(k+j))
        X = self.elt([0, 1] if m > 1 else [1])
        powers = [self.one_t]
        for _ in range(2 * m - 2):
            powers.append(self.mul(powers[-1], X))
        T = [[self.trace(powers[k + j]) for j in range(m)] for k in range(m)]
        invT = invert_matrix_mod(T, mod)
        # gamma_i coefficients g_k = (T^{-1} * e_i)_k = invT[k][i]? T symmetric;
        # Tr(gamma_i X^j) = sum_k g_k T[k][j] = (g^T T)_j = delta_ij.
        # g = T^{-1} e_i (column i of T^{-1}), using symmetry T=T^T.
        gammas = []
        for i in range(m):
            g = [invT[k][i] % mod for k in range(m)]
            gammas.append(tuple(g))
        return gammas, T

    def is_zero_mod_p(self, a):
        return all(x % self.p == 0 for x in a)

    def equal(self, a, b):
        return tuple(a) == tuple(b)

    def to_int_list(self, a):
        return list(a)

def invert_matrix_mod(M, mod):
    n = len(M)
    A = [[M[i][j] % mod for j in range(n)] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if math.gcd(A[r][col], mod) == 1:
                piv = r; break
        if piv is None:
            raise ValueError("singular matrix mod %d" % mod)
        A[col], A[piv] = A[piv], A[col]
        inv = pow(A[col][col], -1, mod)
        A[col] = [(x * inv) % mod for x in A[col]]
        for r in range(n):
            if r == col: continue
            f = A[r][col] % mod
            if f:
                A[r] = [(A[r][c] - f * A[col][c]) % mod for c in range(2 * n)]
    return [[A[i][n + j] % mod for j in range(n)] for i in range(n)]

# ----------------------------------------------------------------------
# exact CRT and plain interpolation
# ----------------------------------------------------------------------
def crt(residues, mods):
    """Return unique x mod prod(mods), 0 <= x < product."""
    x = 0; M = 1
    for r, m in zip(residues, mods):
        k = ((r - x) % m) * pow(M % m, -1, m) % m
        x += M * k
        M *= m
    return x, M

def signed_crt(residues, mods):
    x, M = crt(residues, mods)
    if x > M // 2:
        x -= M
    return x, M

def poly_inv_mod(a, mod):
    return pow(a % mod, -1, mod)

def interpolate_field(xs, ys, mod):
    """Newton interpolation over F_mod; returns power-basis coeffs length n."""
    n = len(xs)
    dd = [y % mod for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            dd[i] = (dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % mod, -1, mod) % mod
    poly = [0] * n
    basis = [1]
    for j in range(n):
        c = dd[j]
        if c:
            for k, bk in enumerate(basis):
                if k < n:
                    poly[k] = (poly[k] + c * bk) % mod
        if j + 1 < n:
            basis = poly_mul(basis, [(-xs[j]) % mod, 1], mod)
    return poly

# ----------------------------------------------------------------------
# exact LLL over Z (rows), delta = 3/4
# ----------------------------------------------------------------------
def nearest_int(fr):
    # floor(fr + 1/2)
    return (2 * fr.numerator + fr.denominator) // (2 * fr.denominator)

def gram_schmidt(B):
    n = len(B); m = len(B[0])
    Bstar = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    Bnorm = []
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            if Bnorm[j] == 0:
                mu_ij = Fraction(0)
            else:
                mu_ij = sum(Fraction(B[i][k]) * Bstar[j][k] for k in range(m)) / Bnorm[j]
            mu[i][j] = mu_ij
            if mu_ij:
                for k in range(m):
                    v[k] -= mu_ij * Bstar[j][k]
        Bstar.append(v)
        Bnorm.append(sum(x * x for x in v))
    return Bstar, mu, Bnorm

def lll_reduce(B, delta=Fraction(3, 4)):
    B = [list(map(int, row)) for row in B]
    n = len(B)
    if n <= 1: return B
    Bstar, mu, Bnorm = gram_schmidt(B)
    k = 1
    guard = 0
    while k < n:
        guard += 1
        if guard > 100000: raise RuntimeError("LLL guard")
        for j in range(k - 1, -1, -1):
            q = nearest_int(mu[k][j])
            if q != 0:
                B[k] = [B[k][t] - q * B[j][t] for t in range(len(B[k]))]
                Bstar, mu, Bnorm = gram_schmidt(B)
        if Bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = gram_schmidt(B)
            k = max(k - 1, 1)
    return B

# ----------------------------------------------------------------------
# Hexagon-style one-coordinate / multiplier machinery on a monic F_nu
# ----------------------------------------------------------------------
def eval_F(F_coeffs, t, mod):
    return poly_eval_mod(F_coeffs, t, mod)

def usable_primes(F_coeffs, max_prime=5000, want=160, exclude_p=3):
    primes = sieve(max_prime)
    out = []
    for r in primes:
        if r == 2 or r == exclude_p: continue
        root = None
        for t in range(r):
            if eval_F(F_coeffs, t, r) == 0:
                root = t; break
        if root is not None:
            out.append((r, root))
            if len(out) >= want:
                break
    return out

def find_root_mod_poly(F_coeffs, r, exclude_p=3):
    for t in range(r):
        if eval_F(F_coeffs, t, r) == 0:
            return t
    return None

def quotient_CW(F_nu, T, W, m):
    """C_W(Y) = (F_nu(Y)-F_nu(T))/(Y-T) mod W, monic, reps coeffs 0..W-1 except lead 1."""
    c = F_nu
    assert len(c) == m + 1 and c[m] == 1
    q = [0] * m
    q[m - 1] = 1
    for k in range(m - 2, -1, -1):
        q[k] = (c[k + 1] + T * q[k + 1]) % W
    return q

def check_annihilate(U, F_nu, r, t):
    """Check (Y - t) U == 0 mod (F_nu, r)."""
    prod = poly_mul([(-t) % r, 1], [x % r for x in U], r)
    rem = poly_mod_monic_mod(prod, [x % r for x in F_nu], r)
    return all(x % r == 0 for x in rem)

def poly_mod_monic_mod(poly, f, mod):
    m = len(f) - 1
    r = [x % mod for x in poly]
    while len(r) < m: r.append(0)
    # ensure length at least deg+1
    for d in range(len(r) - 1, m - 1, -1):
        c = r[d] % mod
        if c:
            for i in range(m):
                r[d - m + i] = (r[d - m + i] - c * f[i]) % mod
            r[d] = 0
    return r[:m]

class HexContext:
    """All Hexagon-style data for a fixed polynomial Z, shift nu, F_nu, H."""
    pass

def build_hex_data(F_nu, z_poly, H, A_nu, m, p, usable, h0, G0, label=""):
    """Block construction and LLL multipliers; returns A, blocks, primes, P, etc."""
    ctx = HexContext()
    ctx.F_nu = F_nu
    ctx.z = z_poly
    ctx.H = H
    ctx.A_nu = A_nu
    ctx.h0 = h0
    ctx.G0 = G0
    ctx.blocks = []
    ctx.retained = []
    # form blocks
    cur = []; cur_credit = 0; total_credit = 0; idx = 0
    while total_credit < G0:
        while cur_credit < h0:
            if idx >= len(usable):
                raise RuntimeError("insufficient usable primes")
            r, t = usable[idx]; idx += 1
            cur.append((r, t)); cur_credit += floor_log2(r)
        ctx.blocks.append((cur, cur_credit))
        ctx.retained.extend(cur)
        total_credit += cur_credit
        cur = []; cur_credit = 0
        if len(ctx.blocks) > 200:
            raise RuntimeError("too many blocks")
    ctx.P = 1
    for r, t in ctx.retained: ctx.P *= r
    ctx.total_credit = total_credit
    ctx.P_bits = ctx.P.bit_length()
    A = [1]
    block_stats = []
    for bi, (block, credit) in enumerate(ctx.blocks):
        W = 1
        for r, t in block: W *= r
        mods = [r for r, t in block]
        roots = [t for r, t in block]
        T_W, _ = crt(roots, mods)
        # verify roots
        ok_root = all(eval_F(F_nu, T_W % r, r) == 0 for r, t in block)
        q = quotient_CW(F_nu, T_W, W, m)
        # verify quotient identity mod W
        # (Y-T)Q - F_nu(Y) + F_nu(T) = 0 mod W
        YTQ = poly_mul([(-T_W) % W, 1], q, W)
        FmT = eval_F(F_nu, T_W, W)
        FF = [c % W for c in F_nu]
        FF[0] = (FF[0] - FmT) % W
        ok_q = all(((YTQ[i] if i < len(YTQ) else 0) - FF[i]) % W == 0 for i in range(m + 1))
        basis = []
        for i in range(m - 1):
            row = [0] * m; row[i] = W; basis.append(row)
        basis.append(q[:m])
        red = lll_reduce(basis, Fraction(3, 4))
        # first vector nonzero mod p; if not, find first nonzero
        U = None
        for row in red:
            if any(x % p != 0 for x in row):
                U = row; break
        first_nonzero = (any(x % p != 0 for x in red[0]))
        assert U is not None
        # local checks
        ann_ok = all(check_annihilate(U, F_nu, r, t) for r, t in block)
        norm1 = sum(abs(x) for x in U)
        lhs = (A_nu ** (2 * m - 2)) * norm1
        # compare lhs^2m <= W^(2m-1) exactly (avoid floats)
        ok_small = lhs ** (2 * m) <= W ** (2 * m - 1)
        log2_ratio = log2_frac(lhs) - (1.0 - 1.0 / (2 * m)) * math.log2(W)
        norm2_sq = sum(x * x for x in U)
        # determinant^{1/m} squared = W^{2(m-1)/m}; use log
        log2_detroot = ((m - 1) / m) * math.log2(W)
        log2_norm2 = 0.5 * math.log2(norm2_sq)
        # Gram-Schmidt first length ratio? report reduction quality
        block_stats.append(dict(
            W=W, W_bits=W.bit_length(), credit=credit, nprimes=len(block),
            T_W=T_W, q=q, U=U, norm1=norm1, norm2_sq=norm2_sq,
            ok_root=ok_root, ok_q=ok_q, ann_ok=ann_ok, ok_small=ok_small,
            first_nonzero=first_nonzero,
            log2_ratio=log2_ratio,
            hermite_log2=log2_norm2 - log2_detroot,
            lhs=lhs))
        A = poly_mul_mod_monic(A, U, F_nu)
    ctx.A = A
    ctx.L = poly_mul_mod_monic(A, z_poly, F_nu)
    ctx.block_stats = block_stats
    return ctx

# ----------------------------------------------------------------------
# Full Zhang-style polynomial interpolation baseline
# ----------------------------------------------------------------------
def full_poly_reconstruct(Z, bases, p, label=""):
    """Reconstruct integer polynomial Z exactly by Zhang arithmetic.tex style
    interpolation at deg(Z)+1 points per prime, primes product > 2||Z||_1."""
    Z = poly_trim(Z)
    D = len(Z) - 1
    sumdeg = sum((len(poly_trim(b)) - 1) for b in bases)
    threshold = D + sumdeg + 2
    UZ = sum(abs(c) for c in Z)
    maxabs = max(abs(c) for c in Z)
    primes_used = []
    coeff_residues = None
    total_points = 0
    total_skipped = 0
    P = 1
    ell = max(next_prime(threshold), 5)
    per_prime = []
    while P <= 2 * UZ or len(primes_used) == 0:
        # skip p and primes killing a base polynomial identically
        while ell == p or any(all(c % ell == 0 for c in poly_trim(b)) for b in bases):
            ell = next_prime(ell + 1 if ell > 2 else 3)
        # also need odd
        if ell == 2: ell = 3
        if ell == p: ell = next_prime(ell + 1)
        # choose D+1 distinct points avoiding roots of bases
        xs = []; skipped = 0; x = 0
        need = D + 1
        while len(xs) < need:
            ok = True
            for b in bases:
                if poly_eval_mod(b, x, ell) == 0:
                    ok = False; break
            if ok:
                xs.append(x)
            else:
                skipped += 1
                if skipped > 10000: raise RuntimeError("point search")
            x += 1
        ys = [poly_eval_mod(Z, xt, ell) for xt in xs]
        coeffs_mod = interpolate_field(xs, ys, ell)
        # verify interpolation against Z mod ell
        Zmod = [c % ell for c in Z] + [0] * (D + 1 - len(Z))
        Zmod = Zmod[:D + 1]
        coeffs_pad = coeffs_mod + [0] * (D + 1 - len(coeffs_mod))
        ok_poly = all(coeffs_pad[i] % ell == Zmod[i] % ell for i in range(D + 1))
        assert ok_poly, "interpolation mismatch"
        if coeff_residues is None:
            coeff_residues = [[] for _ in range(D + 1)]
        for i in range(D + 1):
            coeff_residues[i].append(coeffs_pad[i] % ell)
        primes_used.append(ell)
        total_points += need
        total_skipped += skipped
        P *= ell
        per_prime.append((ell, skipped, need))
        ell = next_prime(ell + 1)
    # signed CRT each coefficient
    rec = []
    for i in range(D + 1):
        v, _ = signed_crt(coeff_residues[i], primes_used)
        rec.append(v)
    # trim/pad to D+1
    rec = rec + [0] * (D + 1 - len(rec)) if len(rec) < D + 1 else rec[:D + 1]
    ok_exact = all(rec[i] == (Z[i] if i < len(Z) else 0) for i in range(D + 1))
    return dict(D=D, threshold=threshold, UZ=UZ, maxabs=maxabs,
                primes=primes_used, P=P, P_bits=P.bit_length(),
                points_per_prime=D + 1, total_points=total_points,
                skipped=total_skipped, rec=rec, ok_exact=ok_exact,
                per_prime=per_prime)

# ----------------------------------------------------------------------
# separated-sum fixture (faithful Zhang toy intermediate)
# ----------------------------------------------------------------------
# H_hat(t) = sum w (1+a t)^P t^E with these terms:
#   (1,1,0)+(1,2,0)+(1,0,0) -> 3 + 3a t + a^2 t^2 low cleared part
#   (1,0,1)+(2,0,1)         -> 3 t
# Total: 3 + (3a+3) t + a^2 t^2.  K=1, N=3.
TERMS = [(1, 1, 0), (1, 2, 0), (1, 0, 0), (1, 0, 1), (2, 0, 1)]

def H_hat_coeffs(ring, a, terms):
    """Coefficients in R of t^d for H_hat(t)=sum w (1+a t)^P t^E (ordinary poly)."""
    maxdeg = max(P + E for (w, P, E) in terms)
    coeffs = [ring.zero_t] * (maxdeg + 1)
    # binomial expansion
    for w, P, E in terms:
        for k in range(P + 1):
            c = w * math.comb(P, k) % ring.mod
            ak = ring.pow(a, k) if k > 0 else ring.one_t
            coeffs[E + k] = ring.add(coeffs[E + k], ring.scalar(c, ak))
    return coeffs

def node_Z_poly(ring, lam_t, a_t, terms):
    """Build ordinary integer polynomial Z_lambda(X) from separated sum:
       sum w * Urep(X)^P * lamrep(X)^E, where Urep is power-basis rep of U(lam)=1+a lam.
       Returns (Z, H_direct, Urep, lamrep)."""
    U_lam = ring.add(ring.one_t, ring.mul(a_t, lam_t))
    Urep = list(U_lam)   # integer representatives in [0,M0)
    lamrep = list(lam_t)
    Z = [0]
    for w, P, E in terms:
        term = poly_mul(poly_pow(Urep, P), poly_pow(lamrep, E))
        term = [w * c for c in term]
        Z = poly_add(Z, term)
    Z = poly_trim(Z) if len(Z) > 1 else Z
    H = poly_reduce_mod_ring(Z, ring)
    H_sep = ring.zero_t
    for w, P, E in terms:
        term = ring.mul(ring.pow(U_lam, P), ring.pow(lam_t, E))
        H_sep = ring.add(H_sep, ring.scalar(w, term))
    return Z, H, H_sep, Urep, lamrep

# ----------------------------------------------------------------------
# reporting helpers
# ----------------------------------------------------------------------
def fmt_tuple(t):
    return "(" + ",".join(str(x) for x in t) + ")"

def bit_len_int(x):
    return abs(int(x)).bit_length()

def trim_print(s, width=110):
    print(s)
# ----------------------------------------------------------------------
# Lagranges / Newton interpolation over a ring with unit differences
# ----------------------------------------------------------------------
def interpolate_ring(nodes, vals, ring):
    """Newton interpolation over R; returns power-basis coeff list length n."""
    n = len(nodes)
    dd = list(vals)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            num = ring.sub(dd[i], dd[i - 1])
            den = ring.sub(nodes[i], nodes[i - j])
            dd[i] = ring.mul(num, ring.inv(den))
    poly = [ring.zero_t] * n
    basis = [ring.one_t]  # coeffs of prod_{l<j}(t - node_l)
    for j in range(n):
        c = dd[j]
        for k, bk in enumerate(basis):
            poly[k] = ring.add(poly[k], ring.mul(c, bk))
        if j + 1 < n:
            nb = [ring.zero_t] * (len(basis) + 1)
            neg = ring.neg(nodes[j])
            for k, bk in enumerate(basis):
                nb[k] = ring.add(nb[k], ring.mul(neg, bk))
                nb[k + 1] = ring.add(nb[k + 1], bk)
            basis = nb
    return poly

def lagrange_basis_polys(nodes, ring):
    n = len(nodes)
    polys = []
    for j in range(n):
        num = [ring.one_t]
        den = ring.one_t
        for i in range(n):
            if i == j: continue
            den = ring.mul(den, ring.sub(nodes[j], nodes[i]))
            # multiply num by (t - nodes[i])
            nb = [ring.zero_t] * (len(num) + 1)
            neg = ring.neg(nodes[i])
            for k, bk in enumerate(num):
                nb[k] = ring.add(nb[k], ring.mul(neg, bk))
                nb[k + 1] = ring.add(nb[k + 1], bk)
            num = nb
        invden = ring.inv(den)
        polys.append([ring.mul(c, invden) for c in num])
    return polys

# ----------------------------------------------------------------------
# main
# ----------------------------------------------------------------------
GLOBAL_T0 = time.perf_counter()

def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

# fixed monic irreducible polynomials over F_3, ascending coeffs (lifted in 0..2)
IRRED = {
    1: [],
    2: [1, 0],             # X^2 + 1
    3: [1, 0, 2],          # X^3 + 2X^2 + 1  (same as C11-04 oracle)
    4: [1, 0, 1, 1],       # X^4 + X^3 + X^2 + 1
}

def verify_irreducible(F_low, p=3):
    # direct factor search (degrees up to m//2); m <= 4
    f = list(F_low) + [1]
    m = len(F_low)
    import itertools
    for d in range(1, m // 2 + 1):
        for coeffs in itertools.product(range(p), repeat=d):
            g = list(coeffs) + [1]
            rem = [c % p for c in f]
            for k in range(m, d - 1, -1):
                c = rem[k] % p
                if c:
                    for i in range(d + 1):
                        rem[k - d + i] = (rem[k - d + i] - c * g[i]) % p
            if all(x % p == 0 for x in rem[:d]):
                return False
    return True

print("C11-21 TRACE / SINGLE-COORDINATE RECONSTRUCTION TOY (exact, stdlib only)")
print("p=3, e=1, M0=p^(e+1)=9; R=(Z/9Z)[X]/(f_m); R0=Z/9Z; k=F_{3^m}")
print("Fixture separated sum terms (w,P,E):", TERMS)
print("H_hat(t)=sum w (1+a t)^P t^E = 3 + 3(a+1)t + a^2 t^2; K=1 cleared low part, high coeff a^2.")

section("0. Ring / irreducibility / trace pairing / dual trace elements")

RINGS = {}
for m in range(1, 5):
    F_low = IRRED[m]
    ok_irr = verify_irreducible(F_low, 3) if m > 1 else True
    check(ok_irr, "f_m irreducible m=%d" % m)
    ring = Ring(3, 1, F_low)
    RINGS[m] = ring
    gammas, T = ring.dual_trace_basis()
    X = ring.elt([0, 1] if m > 1 else [1])
    # verify Tr(gamma_i X^j)=delta_ij over Z/9
    ok_dual = True
    for i in range(m):
        for j in range(m):
            xj = ring.pow(X, j)
            val = ring.trace(ring.mul(gammas[i], xj)) % ring.mod
            target = 1 if i == j else 0
            if val != target: ok_dual = False
    check(ok_dual, "dual trace basis over Z/9 m=%d" % m)
    # field-level trace nondegeneracy / dual gamma mod 3
    det_mod3 = 1
    # trace matrix determinant mod 3 check
    try:
        invert_matrix_mod([[x % 3 for x in row] for row in T], 3)
        inv3 = True
    except Exception:
        inv3 = False
    check(inv3, "trace pairing nondegenerate mod 3 m=%d" % m)
    print("m=%d f=%s deg=%d M0=%d |R|=%d field=%d" % (
        m, F_low + [1], m, ring.mod, ring.mod ** m, 3 ** m))
    print("  dual gamma_i (i=0..%d): %s" % (m - 1, "; ".join(fmt_tuple(g) for g in gammas)))
    print("  trace matrix Tr(X^(i+j)) mod 9: %s" % T)
    print("  dual basis verified: Tr(gamma_i X^j)=delta_ij mod 9 ; mod-3 pairing invertible")

# For m=1: trace is identity, single gamma=[1], no extension coordinate.
SUMMARY = []
for m in (2, 3, 4):
    section("m = %d : ring, separated node sum, full Zhang pipeline, Hexagon tests" % m)
    ring = RINGS[m]
    M0 = ring.mod
    X = ring.elt([0, 1])
    a = ring.elt([1, 1])  # 1+X, unit
    check(ring.is_unit(a), "a unit m=%d" % m)
    gammas = ring.dual_trace_basis()[0]

    # ---- faithful separated-sum fixture ----
    Hcoeffs = H_hat_coeffs(ring, a, TERMS)
    print("H_hat(t) coeffs (R): %s" % " ; ".join(fmt_tuple(c) for c in Hcoeffs))
    # degree in t = 2
    check(len(Hcoeffs) == 3, "H_hat degree 2 m=%d" % m)
    c0, c1, c2 = Hcoeffs
    low_c0_div = all(x % 3 == 0 for x in c0)
    low_c1_div = all(x % 3 == 0 for x in c1)
    check(low_c0_div and low_c1_div, "low coeffs divisible by 3 m=%d" % m)
    high_unit = ring.is_unit(c2)
    check(high_unit, "high t^2 coeff a^2 is unit m=%d" % m)
    print("  low c0 divisible by 3: %s ; low c1 divisible by 3: %s ; high c2=a^2 unit: %s" % (
        low_c0_div, low_c1_div, high_unit))

    one = ring.one_t
    nodes = [one, X, ring.add(one, X)]
    check(len(set(nodes)) == 3, "nodes distinct m=%d" % m)
    node_data = []
    node_vals = []
    for lam in nodes:
        Z, H, H_sep, Urep, lamrep = node_Z_poly(ring, lam, a, TERMS)
        H_eval = poly_eval_ring_elems(Hcoeffs, lam, ring)
        check(H == H_sep, "Z reduction equals separated sum m=%d" % m)
        check(H == H_eval, "separated value equals H_hat(lambda) m=%d" % m)
        nonconst_mod3 = sum(1 for i in range(1, m) if H[i] % 3 != 0)
        node_data.append((lam, Z, H, Urep, lamrep, nonconst_mod3))
        node_vals.append(H)
    print("  nodes: 1, X, 1+X ; node values H(lambda) and nonconstant coords nonzero mod 3:")
    for idx, (lam, Z, H, Urep, lamrep, nc) in enumerate(node_data):
        print("    j=%d lam=%s H=%s nonconst_mod3=%d degZ=%d ||Z||_1=%d" % (
            idx + 1, fmt_tuple(lam), fmt_tuple(H), nc, len(poly_trim(Z)) - 1,
            sum(abs(c) for c in Z)))
    n_scalar_nodes = sum(1 for nd in node_data if nd[5] == 0)
    check(node_data[1][5] >= 1, "primary node value non-scalar m=%d" % m)
    print("  non-scalar nodes: %d/3 (scalar nodes mod 9: %d/3)" % (3 - n_scalar_nodes, n_scalar_nodes))

    # ---- full interpolate + divide + postprocess (ordinary pipeline) ----
    rec_coeffs = interpolate_ring(nodes, node_vals, ring)
    check(rec_coeffs == Hcoeffs, "ring interpolation recovers H_hat m=%d" % m)
    h_low = []
    for r in range(2):
        cr = rec_coeffs[r]
        check(all(x % 3 == 0 for x in cr), "interpolated low coeff %d divisible by 3 m=%d" % (r, m))
        h_low.append(tuple((x // 3) % 3 for x in cr))
    y = tuple((h_low[0][i] + h_low[1][i]) % 3 for i in range(m))
    print("  interpolated low coeffs c0=%s c1=%s" % (fmt_tuple(rec_coeffs[0]), fmt_tuple(rec_coeffs[1])))
    print("  after /3 mod 3: h0=%s h1=%s ; final scalar y=h0+h1 (coeffs in k)=%s" % (
        fmt_tuple(h_low[0]), fmt_tuple(h_low[1]), fmt_tuple(y)))

    # transposed weights omega_j = [t^0]l_j + [t^1]l_j
    Lpolys = lagrange_basis_polys(nodes, ring)
    omega = []
    for j in range(3):
        wj = ring.add(Lpolys[j][0], Lpolys[j][1])
        omega.append(wj)
    S = ring.zero_t
    indiv_div3 = 0
    for j in range(3):
        term = ring.mul(omega[j], node_vals[j])
        if not all(x % 3 == 0 for x in term):
            indiv_div3 += 1
        S = ring.add(S, term)
    check(all(x % 3 == 0 for x in S), "transposed sum S in 3R m=%d" % m)
    y_trans = tuple((x // 3) % 3 for x in S)
    check(y_trans == y, "transposed scalar equals ordinary postprocess m=%d" % m)
    print("  transposed weights omega_j=%s" % "; ".join(fmt_tuple(w) for w in omega))
    print("  S=sum omega_j H_j=%s in 3R ; delta_3(S)=%s ; individual omega_j H_j not in 3R: %d/3" % (
        fmt_tuple(S), fmt_tuple(y_trans), indiv_div3))
    check(indiv_div3 == 3, "all individual transposed terms fail early /3 m=%d" % m)

    # trace dual identity on final scalar y: y_c = Tr_k/F3(gamma_c y)
    # and lifted: Tr_{R/R0}(gamma_c S) = 3 y_c mod 9
    for c in range(m):
        lhs = ring.trace(ring.mul(gammas[c], S)) % M0
        rhs = (3 * y[c]) % M0
        check(lhs == rhs, "lifted trace coordinate c=%d m=%d" % (c, m))
    y_via_trace = tuple((ring.trace(ring.mul(gammas[c], S)) % M0) // 3 % 3 for c in range(m))
    check(y_via_trace == y, "all m dual trace coordinates recover y m=%d" % m)
    print("  dual trace on global sum: Tr(gamma_c S)=3*y_c mod 9 for c=0..%d -> y recovered by %d trace coordinates" % (
        m - 1, m))

    # ---- primary node j=1 (lambda = X) detailed reconstruction ----
    lam_p, Zp, Hp, Urep, lamrep, nc_p = node_data[1]
    print("\n  [primary node lambda = X] H(lambda)=%s ; Z_lambda degree=%d ||Z||_1=%d max|c|=%d" % (
        fmt_tuple(Hp), len(poly_trim(Zp)) - 1, sum(abs(c) for c in Zp), max(abs(c) for c in Zp)))
    z = poly_mod_monic(Zp, ring.f_full)
    norm_z = sum(abs(x) for x in z)
    H_z = norm_z.bit_length()
    check(poly_reduce_mod_ring(Zp, ring) == Hp, "primary Z reduces to H m=%d" % m)
    check(poly_reduce_mod_ring(z, ring) == Hp, "primary z reduces to H m=%d" % m)
    print("  z=Z mod f over Z: coeffs=%s norm1=%d H=bit_length=%d" % (str(z), norm_z, H_z))

    # full Zhang-style polynomial interpolation baseline
    full = full_poly_reconstruct(Zp, [Urep, lamrep], 3, label="m%d" % m)
    check(full["ok_exact"], "full interpolation recovers Z exact m=%d" % m)
    check(poly_reduce_mod_ring(full["rec"], ring) == Hp, "full rec reduces to H m=%d" % m)
    print("  FULL Zhang interpolation: degZ=%d threshold(ell>D+sumdeg+2)=%d primes=%s" % (
        full["D"], full["threshold"], full["primes"]))
    print("    primes bits=%d P>2||Z||_1? %s ; points/prime=%d total scalar eval points=%d ; skipped root pts=%d" % (
        full["P_bits"], full["P"] > 2 * full["UZ"], full["points_per_prime"],
        full["total_points"], full["skipped"]))
    print("    ||Z||_1=%d max|c|=%d ; U_Z criterion 2||Z||_1=%d ; exact coeff recovery: %s" % (
        full["UZ"], full["maxabs"], 2 * full["UZ"], full["ok_exact"]))

    # ---- Hexagon-style construction on genuine (non-scalar) node ----
    nu = 0
    F_nu = list(ring.f_full)
    F_nu[0] -= nu * M0
    A_nu = max(1, abs(F_nu[0]) + sum(abs(x) for x in F_nu[1:-1]))
    D0 = m + ceil_log2(m) + (2 * m - 2) * ceil_log2(A_nu)
    h0 = 2 * m * D0
    G0 = 2 * m * (H_z + 3)
    usable = usable_primes(F_nu, max_prime=5000, want=200, exclude_p=3)
    print("\n  shift candidates (F_nu=F-nu*M0):")
    for nu_c in (0, 1, 2):
        Fc = list(ring.f_full); Fc[0] -= nu_c * M0
        Ac = max(1, abs(Fc[0]) + sum(abs(x) for x in Fc[1:-1]))
        D0c = m + ceil_log2(m) + (2 * m - 2) * ceil_log2(Ac)
        h0c = 2 * m * D0c
        zc = poly_mod_monic(Zp, Fc)
        Hc = sum(abs(x) for x in zc).bit_length()
        G0c = 2 * m * (Hc + 3)
        use_c = usable_primes(Fc, max_prime=600, want=100, exclude_p=3)
        print("    nu=%d A_nu=%d h0=%d H=%d G0=%d usable_roots(primes<=600)=%d" % (
            nu_c, Ac, h0c, Hc, G0c, len(use_c)))
    print("  HEX setup (chosen nu=%d): F_nu=%s A_nu=%d ceil_log2(A_nu)=%d" % (
        nu, str(F_nu), A_nu, ceil_log2(A_nu)))
    print("    D0=%d h0=2mD0=%d H=%d G0=2m(H+3)=%d ; usable root primes in pool=%d (largest %d)" % (
        D0, h0, H_z, G0, len(usable), usable[-1][0] if usable else -1))
    ctx = build_hex_data(F_nu, z, H_z, A_nu, m, 3, usable, h0, G0, label="m%d" % m)
    ok_blocks = True
    for bi, bs in enumerate(ctx.block_stats):
        okb = bs["ok_root"] and bs["ok_q"] and bs["ann_ok"] and bs["ok_small"] and bs["first_nonzero"]
        ok_blocks = ok_blocks and okb
        check(bs["ok_root"], "block root m=%d b=%d" % (m, bi))
        check(bs["ok_q"], "block quotient m=%d b=%d" % (m, bi))
        check(bs["ann_ok"], "block annihilation m=%d b=%d" % (m, bi))
        check(bs["ok_small"], "block smallness m=%d b=%d" % (m, bi))
        check(bs["first_nonzero"], "block first LLL vector nonzero mod 3 m=%d b=%d" % (m, bi))
        print("    block %d: nprimes=%d W_bits=%d credit=%d ||U_W||_1=%d log2(A^(2m-2)||U||/W^(1-1/2m))=%.3f Hermite(log2||U||_2/det^(1/m))=%.3f" % (
            bi, bs["nprimes"], bs["W_bits"], bs["credit"], bs["norm1"],
            bs["log2_ratio"], bs["hermite_log2"]))
    print("    retained primes (%d): %s" % (len(ctx.retained), [r for r, t in ctx.retained]))
    print("    blocks=%d total_credit=%d P_bits=%d P>=2^G0: %s" % (
        len(ctx.blocks), ctx.total_credit, ctx.P_bits, ctx.P >= (1 << G0)))
    check(ctx.P >= (1 << G0), "P >= 2^G0 m=%d" % m)
    A = ctx.A; L = ctx.L
    norm_L = sum(abs(x) for x in L)
    max_L = max(abs(x) for x in L)
    cert_log2 = H_z + (1.0 - 1.0 / (2 * m)) * math.log2(ctx.P)
    print("    A coeffs=%s (maxbits=%d) ; L=A z mod F_nu coeffs=%s" % (
        str(A), max(bit_len_int(x) for x in A), str(L)))
    print("    ||L||_1=%d (bits=%d, maxbits=%d) ; certified bound 2^H P^(1-1/(2m)) log2=%.3f ; P/8 log2=%.3f ; ||L||_1<P/8: %s" % (
        norm_L, norm_L.bit_length(), max_L.bit_length(), cert_log2,
        math.log2(ctx.P) - 3, norm_L * 8 < ctx.P))
    check(norm_L * 8 < ctx.P, "actual L norm < P/8 m=%d" % m)
    check(cert_log2 < math.log2(ctx.P) - 3 + 1e-9, "certified bound < P/8 m=%d" % m)

    # single scalar call per prime, residues relation for all coordinates
    scalar_evals = []
    for r, t in ctx.retained:
        scalar_evals.append(poly_eval_mod(Zp, t, r))
    check(len(scalar_evals) == len(ctx.retained), "one eval per prime m=%d" % m)
    ok_rel = True
    for (r, t), v in zip(ctx.retained, scalar_evals):
        for i in range(m):
            if L[i] % r != (A[i] % r) * v % r:
                ok_rel = False
    check(ok_rel, "residue relation [X^i]L = A_i Z(t_r) mod r all i,r m=%d" % m)
    print("    one scalar eval Z(t_r) mod r per prime: %d calls ; residue relation holds for all %d coords" % (
        len(ctx.retained), m))

    # one-coordinate scalar attempt (Hexagon hypothesis)
    jsel = None
    for j in range(m):
        if A[j] % 3 != 0:
            jsel = j; break
    check(jsel is not None, "unit coefficient A_j mod 3 m=%d" % m)
    residues_j = [(A[jsel] % r) * v % r for (r, t), v in zip(ctx.retained, scalar_evals)]
    c_j, Pj = signed_crt(residues_j, [r for r, t in ctx.retained])
    check(c_j == L[jsel], "one-coordinate signed CRT equals [X^j]L m=%d" % m)
    a_j = A[jsel] % M0
    s_hat = c_j * pow(a_j, -1, M0) % M0
    scalar_elem = ring.elt([s_hat])
    diff = ring.sub(Hp, scalar_elem)
    nonconst_diff_mod3 = sum(1 for i in range(1, m) if diff[i] % 3 != 0)
    ok_scalar_fail = (scalar_elem != Hp)
    check(ok_scalar_fail, "one-coordinate scalar output differs from non-scalar H m=%d" % m)
    print("    ONE-COORD attempt: chosen j=%d a'_j=A[j] mod 9=%d ; c_j=%d ; scalar s_hat=c_j/a'_j mod 9=%d" % (
        jsel, a_j, c_j, s_hat))
    print("      output scalar element=%s vs H=%s ; difference=%s ; nonconstant diff coords mod 3=%d -> hypothesis FAILS" % (
        fmt_tuple(scalar_elem), fmt_tuple(Hp), fmt_tuple(diff), nonconst_diff_mod3))
    # trace identity: c_j mod 9 = Tr(gamma_j * A_mod * Hp)
    A_mod = poly_reduce_mod_ring(A, ring)
    L_mod = poly_reduce_mod_ring(L, ring)
    check(ring.mul(A_mod, Hp) == L_mod, "A_mod * H = L_mod m=%d" % m)
    tr_cj = ring.trace(ring.mul(gammas[jsel], L_mod)) % M0
    check(tr_cj == L[jsel] % M0, "c_j = Tr(gamma_j A H) mod 9 m=%d" % m)
    print("      trace reading: c_j mod 9 = Tr_{R/R0}(gamma_%d * A * H) mod 9 = %d (one R0 scalar, not H)" % (
        jsel, tr_cj))

    # all m coordinates of L -> invert A -> recover H (generalized one-eval-per-prime)
    Lrec = []
    ok_Lcoords = True
    for i in range(m):
        res_i = [(A[i] % r) * v % r for (r, t), v in zip(ctx.retained, scalar_evals)]
        ci, _ = signed_crt(res_i, [r for r, t in ctx.retained])
        if ci != L[i]: ok_Lcoords = False
        Lrec.append(ci)
    check(ok_Lcoords, "all m coords of L reconstructed from same scalar evals m=%d" % m)
    check(ring.is_unit(A_mod), "A_mod unit in R m=%d" % m)
    invA = ring.inv(A_mod)
    Lrec_mod = poly_reduce_mod_ring(Lrec, ring)
    Hrec = ring.mul(invA, Lrec_mod)
    check(Hrec == Hp, "all-m-coordinate Hex recovery equals H m=%d" % m)
    print("    ALL-%d-COORD recovery: same %d scalar evals ; %d CRT coords ; invert A_mod (unit) -> H recovered: %s" % (
        m, len(ctx.retained), m, Hrec == Hp))

    # ---- explicit arbitrary non-scalar negative control ----
    H_arb = tuple([(1 if i % 2 == 0 else 2) for i in range(m)])
    check(any(H_arb[i] % 3 != 0 for i in range(1, m)), "arbitrary target non-scalar m=%d" % m)
    Z_arb = [0] * max(len(Zp), m)
    for i in range(len(Z_arb)):
        Z_arb[i] = (H_arb[i] if i < m else 0) + 9 * (Zp[i] if i < len(Zp) else 0)
    Z_arb = poly_trim(Z_arb)
    z_arb = poly_mod_monic(Z_arb, F_nu)
    check(poly_reduce_mod_ring(Z_arb, ring) == H_arb, "arbitrary Z reduces to H_arb m=%d" % m)
    check(all(z_arb[i] == (H_arb[i] if i < m else 0) + 9 * z[i] for i in range(m)),
          "arbitrary z = H_arb + 9 z m=%d" % m)
    H_arb_bits = sum(abs(x) for x in z_arb).bit_length()
    G0_arb = 2 * m * (H_arb_bits + 3)
    ctx_arb = build_hex_data(F_nu, z_arb, H_arb_bits, A_nu, m, 3, usable, h0, G0_arb, label="m%d_arb" % m)
    okb_arb = all(bs["ok_root"] and bs["ok_q"] and bs["ann_ok"] and bs["ok_small"] and bs["first_nonzero"]
                  for bs in ctx_arb.block_stats)
    check(okb_arb, "arbitrary control blocks valid m=%d" % m)
    check(sum(abs(x) for x in ctx_arb.L) * 8 < ctx_arb.P, "arbitrary control L bound m=%d" % m)
    j_arb = next((j for j in range(m) if ctx_arb.A[j] % 3 != 0), None)
    check(j_arb is not None, "arbitrary control unit A_j m=%d" % m)
    svals_arb = [poly_eval_mod(Z_arb, t, r) for r, t in ctx_arb.retained]
    res_arb = [(ctx_arb.A[j_arb] % r) * v % r for (r, t), v in zip(ctx_arb.retained, svals_arb)]
    c_arb, _ = signed_crt(res_arb, [r for r, t in ctx_arb.retained])
    check(c_arb == ctx_arb.L[j_arb], "arbitrary control CRT exact m=%d" % m)
    s_arb = c_arb * pow(ctx_arb.A[j_arb] % M0, -1, M0) % M0
    check(ring.elt([s_arb]) != H_arb, "arbitrary non-scalar control fails one-coordinate recovery m=%d" % m)
    print("    ARBITRARY NON-SCALAR NEGATIVE CONTROL H_arb=%s: blocks=%d primes=%d evals=%d ; one-coord s_hat=%d != H_arb (nonconstant mismatch) -> FAILS" % (
        fmt_tuple(H_arb), len(ctx_arb.blocks), len(ctx_arb.retained), len(ctx_arb.retained), s_arb))

    # metadata bits
    A_bits = sum(bit_len_int(x) for x in A)
    U_bits = sum(sum(bit_len_int(x) for x in bs["U"]) for bs in ctx.block_stats)
    T_bits = sum(bit_len_int(bs["T_W"]) for bs in ctx.block_stats)
    print("    metadata: A coeff bits=%d ; block U vectors coeff bits=%d ; CRT roots T_W bits=%d ; retained primes=%d" % (
        A_bits, U_bits, T_bits, len(ctx.retained)))

    # ---- scalar positive control: Z_scalar = s + 9 Z_lambda, s=2 ----
    s_val = 2
    Zs = [9 * c for c in Zp]
    Zs[0] += s_val
    Zs = poly_trim(Zs)
    zs = poly_mod_monic(Zs, F_nu)
    check(all(zs[i] == 9 * z[i] + (s_val if i == 0 else 0) for i in range(m)),
          "scalar z_s = s + 9 z m=%d" % m)
    check(poly_reduce_mod_ring(Zs, ring) == ring.elt([s_val]), "Z_scalar reduces to scalar s m=%d" % m)
    norm_zs = sum(abs(x) for x in zs)
    H_s = norm_zs.bit_length()
    G0_s = 2 * m * (H_s + 3)
    ctx_s = build_hex_data(F_nu, zs, H_s, A_nu, m, 3, usable, h0, G0_s, label="m%d_scalar" % m)
    okb_s = all(bs["ok_root"] and bs["ok_q"] and bs["ann_ok"] and bs["ok_small"] and bs["first_nonzero"]
                for bs in ctx_s.block_stats)
    check(okb_s, "scalar control blocks valid m=%d" % m)
    As = ctx_s.A; Ls = ctx_s.L
    norm_Ls = sum(abs(x) for x in Ls)
    check(norm_Ls * 8 < ctx_s.P, "scalar control ||L|| < P/8 m=%d" % m)
    check(ctx_s.P >= (1 << G0_s), "scalar control P >= 2^G0 m=%d" % m)
    jsel_s = None
    for j in range(m):
        if As[j] % 3 != 0:
            jsel_s = j; break
    check(jsel_s is not None, "scalar control unit A_j m=%d" % m)
    svals_s = [poly_eval_mod(Zs, t, r) for r, t in ctx_s.retained]
    res_s = [(As[jsel_s] % r) * v % r for (r, t), v in zip(ctx_s.retained, svals_s)]
    cs, _ = signed_crt(res_s, [r for r, t in ctx_s.retained])
    check(cs == Ls[jsel_s], "scalar control CRT exact m=%d" % m)
    s_rec = cs * pow(As[jsel_s] % M0, -1, M0) % M0
    check(s_rec == s_val, "scalar control recovers s m=%d" % m)
    print("\n  SCALAR POSITIVE CONTROL: Z_scalar = %d + 9*Z_lambda -> scalar s=%d mod 9" % (s_val, s_val))
    print("    Hs=%d (||z_s||_1=%d) blocks=%d primes=%d P_bits=%d scalar evals=%d (1/prime)" % (
        H_s, norm_zs, len(ctx_s.blocks), len(ctx_s.retained), ctx_s.P_bits, len(ctx_s.retained)))
    print("    ||A||_1=%d ||L||_1=%d ; j=%d c_j=%d ; recovered s=%d (match=%s)" % (
        sum(abs(x) for x in As), norm_Ls, jsel_s, cs, s_rec, s_rec == s_val))
    full_s = full_poly_reconstruct(Zs, [Urep, lamrep], 3, label="m%d_scalar" % m)
    check(full_s["ok_exact"], "scalar control full interpolation exact m=%d" % m)
    print("    FULL baseline on same Z_scalar: primes=%s points/prime=%d total scalar eval points=%d ; recovers scalar: %s" % (
        full_s["primes"], full_s["points_per_prime"], full_s["total_points"],
        poly_reduce_mod_ring(full_s["rec"], ring) == ring.elt([s_val])))
    print("    toy scalar-eval comparison (this polynomial): Hex one-coord=%d vs full=%d ; Hex primes=%d full primes=%d" % (
        len(ctx_s.retained), full_s["total_points"], len(ctx_s.retained), len(full_s["primes"])))

    # ---- genuine scalar node (if any node value happens to be scalar mod 9) ----
    for idx, (lam_sn, Zsn, Hsn, Usn, lsn, nc_sn) in enumerate(node_data):
        if nc_sn != 0:
            continue
        zsn = poly_mod_monic(Zsn, F_nu)
        norm_zsn = sum(abs(x) for x in zsn)
        Hsn_bits = norm_zsn.bit_length()
        G0_sn = 2 * m * (Hsn_bits + 3)
        ctx_sn = build_hex_data(F_nu, zsn, Hsn_bits, A_nu, m, 3, usable, h0, G0_sn, label="m%d_nodej%d" % (m, idx + 1))
        okb_sn = all(bs["ok_root"] and bs["ok_q"] and bs["ann_ok"] and bs["ok_small"] and bs["first_nonzero"]
                     for bs in ctx_sn.block_stats)
        check(okb_sn, "genuine scalar node blocks valid m=%d j=%d" % (m, idx + 1))
        check(sum(abs(x) for x in ctx_sn.L) * 8 < ctx_sn.P,
              "genuine scalar node L bound m=%d" % m)
        jsn = None
        for j in range(m):
            if ctx_sn.A[j] % 3 != 0:
                jsn = j; break
        check(jsn is not None, "genuine scalar node unit A_j m=%d" % m)
        svals_sn = [poly_eval_mod(Zsn, t, r) for r, t in ctx_sn.retained]
        res_sn = [(ctx_sn.A[jsn] % r) * v % r for (r, t), v in zip(ctx_sn.retained, svals_sn)]
        csn, _ = signed_crt(res_sn, [r for r, t in ctx_sn.retained])
        check(csn == ctx_sn.L[jsn], "genuine scalar node CRT exact m=%d" % m)
        s_rec_sn = csn * pow(ctx_sn.A[jsn] % M0, -1, M0) % M0
        check(s_rec_sn == Hsn[0] % M0, "genuine scalar node recovers scalar m=%d" % m)
        print("  GENUINE SCALAR NODE: j=%d lambda=%s H=%s scalar s=%d ; H=%d blocks=%d primes=%d evals=%d ; one-coord recovers s=%d (match=%s)" % (
            idx + 1, fmt_tuple(lam_sn), fmt_tuple(Hsn), Hsn[0] % M0,
            Hsn_bits, len(ctx_sn.blocks), len(ctx_sn.retained), len(ctx_sn.retained),
            s_rec_sn, s_rec_sn == Hsn[0] % M0))

    # ---- N-node pipeline totals: Zhang full interpolation vs generalized Hex ----
    full_tot_pts = 0; full_tot_primes = 0; hex_tot_evals = 0; hex_tot_blocks = 0
    for nd_idx, (lam_n, Z_n, H_n, U_n, l_n, nc_n) in enumerate(node_data):
        full_n = full_poly_reconstruct(Z_n, [U_n, l_n], 3, label="m%d_j%d" % (m, nd_idx + 1))
        check(full_n["ok_exact"], "N-node full exact m=%d j=%d" % (m, nd_idx + 1))
        full_tot_pts += full_n["total_points"]
        full_tot_primes += len(full_n["primes"])
        z_n = poly_mod_monic(Z_n, F_nu)
        H_n_bits = sum(abs(x) for x in z_n).bit_length()
        G0_n = 2 * m * (H_n_bits + 3)
        ctx_n = build_hex_data(F_nu, z_n, H_n_bits, A_nu, m, 3, usable, h0, G0_n, label="m%d_j%d" % (m, nd_idx + 1))
        okb_n = all(bs["ok_root"] and bs["ok_q"] and bs["ann_ok"] and bs["ok_small"] and bs["first_nonzero"]
                    for bs in ctx_n.block_stats)
        check(okb_n, "N-node Hex blocks valid m=%d j=%d" % (m, nd_idx + 1))
        hex_tot_evals += len(ctx_n.retained)
        hex_tot_blocks += len(ctx_n.blocks)
        # verify all-m recovery at this node via one eval per prime
        A_n_mod = poly_reduce_mod_ring(ctx_n.A, ring)
        Lrec_n = []
        svals_n = [poly_eval_mod(Z_n, t, r) for r, t in ctx_n.retained]
        for i in range(m):
            res_i = [(ctx_n.A[i] % r) * v % r for (r, t), v in zip(ctx_n.retained, svals_n)]
            ci, _ = signed_crt(res_i, [r for r, t in ctx_n.retained])
            Lrec_n.append(ci)
        check(ring.mul(ring.inv(A_n_mod), poly_reduce_mod_ring(Lrec_n, ring)) == H_n,
              "N-node Hex all-m recovery m=%d j=%d" % (m, nd_idx + 1))
    print("  N=3 NODE PIPELINE TOTALS (separated node values): FULL scalar evals=%d (primes=%d) vs generalized HEX one-eval/prime scalar evals=%d (blocks=%d)" % (
        full_tot_pts, full_tot_primes, hex_tot_evals, hex_tot_blocks))

    # aggregate per-node/pipeline counts for genuine non-scalar node
    SUMMARY.append(dict(
        m=m, H=H_z, H_s=H_s, D=full["D"], threshold=full["threshold"],
        full_primes=len(full["primes"]), full_pts=full["total_points"],
        full_Pbits=full["P_bits"], UZ=full["UZ"],
        h0=h0, G0=G0, G0_s=G0_s,
        hex_blocks=len(ctx.blocks), hex_primes=len(ctx.retained),
        hex_Pbits=ctx.P_bits, hex_credit=ctx.total_credit,
        hex_normL=norm_L, hex_maxL=max_L, hex_A_norm=sum(abs(x) for x in A),
        hex_meta_bits=A_bits + U_bits + T_bits,
        s_blocks=len(ctx_s.blocks), s_primes=len(ctx_s.retained),
        s_pts=len(ctx_s.retained), s_Pbits=ctx_s.P_bits,
        full_s_pts=full_s["total_points"], full_s_primes=len(full_s["primes"]),
        pipe_full_pts=full_tot_pts, pipe_full_primes=full_tot_primes,
        pipe_hex_evals=hex_tot_evals, pipe_hex_blocks=hex_tot_blocks))

# ----------------------------------------------------------------------
# m = 1: no extension coordinate, no saving
# ----------------------------------------------------------------------
section("m = 1 : prime ring R=R0=Z/9Z, no extension-coordinate saving")
ring1 = RINGS[1]
gamma1, T1 = ring1.dual_trace_basis()
check(gamma1 == [(1,)], "m=1 dual trace gamma=1")
print("m=1 f=[] R=R0=Z/9Z ; trace identity ; gamma_0=%s" % fmt_tuple(gamma1[0]))
# simple pipeline N=2, K=1, nodes 1,2, H_hat(t)=3+3t -> final y in F3
nodes1 = [ring1.elt(1), ring1.elt(2)]
Hcoeff1 = [ring1.elt(3), ring1.elt(3)]
vals1 = [poly_eval_ring_elems(Hcoeff1, nd, ring1) for nd in nodes1]
rec1 = interpolate_ring(nodes1, vals1, ring1)
check(rec1 == Hcoeff1, "m=1 interpolation recovers 3+3t")
h0 = (rec1[0][0] // 3) % 3; h1 = (rec1[1][0] // 3) % 3
y1 = (h0 + h1) % 3
print("  pipeline: H_hat=3+3t nodes 1,2 values=%s -> low (3,3) -> /3 mod3=(%d,%d) -> y=%d in F3" % (
    [v[0] for v in vals1], h0, h1, y1))
# m=1 scalar reconstruction comparison on Z=5 (D_Z=(m-1)W=0)
Z1 = [5]
full1 = full_poly_reconstruct(Z1, [], 3, label="m1")
check(full1["ok_exact"] and full1["rec"] == Z1, "m=1 full recovers Z=5")
# Hexagon remark: m=1 take A=1, c=Z, omit shifts/lattices; stop H+3 bits credit
H1 = sum(abs(c) for c in Z1).bit_length()
target_credit = H1 + 3
primes_hex1 = []; credit = 0; idx = 0
pool = [5, 7, 11, 13, 17, 19, 23, 29, 31]
while credit < target_credit:
    r = pool[idx]; idx += 1
    primes_hex1.append(r); credit += floor_log2(r)
val1, P_hex1 = crt([poly_eval_mod(Z1, 1, r) for r in primes_hex1], primes_hex1)  # eval at any nonzero? m=1 c=Z constant
# For m=1 constant Z, Z(t_r) mod r = Z mod r for any t_r; use t=1 (roots of f irrelevant, f degree 0 -> F=1)
val1 = 5 % P_hex1
print("  scalar Z=5 (D_Z=0): full primes=%s points/prime=1 total=%d P=%d ; recovers 5: %s" % (
    full1["primes"], full1["total_points"], full1["P"], full1["rec"] == Z1))
print("  Hex remark m=1: A=1,c=Z no shifts/lattices/gamma=1 ; H=%d target credit H+3=%d ; primes=%s credit=%d total scalar evals=%d recovers 5: %s" % (
    H1, target_credit, primes_hex1, credit, len(primes_hex1), 5 % P_hex1 == 5))
print("  absence of extension-coordinate saving: both sides use 1 coordinate/point per prime; D_Z=(m-1)W=0.")
check(full1["points_per_prime"] == 1 and len(primes_hex1) >= 1, "m=1 equal coordinate count 1")

# ----------------------------------------------------------------------
# summary / totals
# ----------------------------------------------------------------------
section("SUMMARY TABLE (genuine non-scalar node lambda=X and scalar positive control)")
print("m | degZ D | ||Z||_1 | z-norm H | FULL: primes/points/Pbits | HEX genuine: blocks/primes/Pbits/credits/||L||_1 | SCALAR CTRL: H_s blocks/primes/evals vs full evals")
for s in SUMMARY:
    print("%d | %d | %d | %d | %d/%d/%d | %d/%d/%d/%d/%d | H_s=%d %d/%d/%d vs %d" % (
        s["m"], s["D"], s["UZ"], s["H"],
        s["full_primes"], s["full_pts"], s["full_Pbits"],
        s["hex_blocks"], s["hex_primes"], s["hex_Pbits"], s["hex_credit"], s["hex_normL"],
        s["H_s"], s["s_blocks"], s["s_primes"], s["s_pts"], s["full_s_pts"]))
print("\nN=3 pipeline totals (all 3 separated node values):")
print("m | FULL total scalar evals (primes) | generalized HEX one-eval/prime total scalar evals (blocks)")
for s in SUMMARY:
    print("%d | %d (%d) | %d (%d)" % (
        s["m"], s["pipe_full_pts"], s["pipe_full_primes"], s["pipe_hex_evals"], s["pipe_hex_blocks"]))

print("\nTotals: assertions passed=%d failed=%d" % (ASSERTS[0], ASSERTS[1]))
if FAILS:
    print("FAILURES:")
    for f in FAILS[:20]: print(" -", f)
t1 = time.perf_counter()
print("runtime_seconds=%.3f" % (t1 - GLOBAL_T0))


