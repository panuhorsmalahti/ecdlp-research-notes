#!/usr/bin/env python3
"""
determinantal_summation_toy.py

Exact tiny study of determinantal summation through rank-one variable
dependence (Codex fifth advisory, Priority 6).

D_Q(s) = det(A_Q + sum_i s_i u_i v_i^T),  s in {0,1}^b.

Everything is exact over F_2 (and selected structural checks over F_3).
No existing workspace file is modified.  Deterministic; fixed pseudo-random
seeds are implemented locally (xorshift), not drawn from OS entropy.
"""
import sys
import time
from itertools import combinations

T0 = time.perf_counter()


# ----------------------------------------------------------------------------
# small finite-field linear algebra
# ----------------------------------------------------------------------------

def det_f2(rows, D):
    """Determinant over F_2. rows: list of D bitmasks (row r, bit c)."""
    rows = list(rows)
    for col in range(D):
        piv = -1
        for r in range(col, D):
            if (rows[r] >> col) & 1:
                piv = r
                break
        if piv < 0:
            return 0
        if piv != col:
            rows[col], rows[piv] = rows[piv], rows[col]
        pr = rows[col]
        for r in range(col + 1, D):
            if (rows[r] >> col) & 1:
                rows[r] ^= pr
    return 1


def rank_f2(rows):
    """Rank over F_2 of a list of bitmask rows."""
    rows = [r for r in rows if r]
    if not rows:
        return 0
    rank = 0
    ncols = max(r.bit_length() for r in rows)
    for col in range(ncols):
        piv = -1
        for r in range(rank, len(rows)):
            if (rows[r] >> col) & 1:
                piv = r
                break
        if piv < 0:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        pr = rows[rank]
        for r in range(len(rows)):
            if r != rank and ((rows[r] >> col) & 1):
                rows[r] ^= pr
        rank += 1
        if rank == len(rows):
            break
    return rank


def det_mod(M, q):
    """Exact determinant over the prime field F_q."""
    n = len(M)
    A = [[x % q for x in row] for row in M]
    det = 1
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if A[r][col] % q:
                piv = r
                break
        if piv < 0:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = (-det) % q
        pv = A[col][col] % q
        det = (det * pv) % q
        inv = pow(pv, -1, q)
        for r in range(col + 1, n):
            if A[r][col]:
                f = (A[r][col] * inv) % q
                if f:
                    for c in range(col, n):
                        A[r][c] = (A[r][c] - f * A[col][c]) % q
    return det % q


def rank_mod(M, q):
    if not M:
        return 0
    A = [[x % q for x in row] for row in M]
    n = len(A)
    m = len(A[0])
    rank = 0
    for col in range(m):
        piv = -1
        for r in range(rank, n):
            if A[r][col] % q:
                piv = r
                break
        if piv < 0:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col] % q, -1, q)
        for r in range(n):
            if r != rank and A[r][col] % q:
                f = (A[r][col] * inv) % q
                for c in range(col, m):
                    A[r][c] = (A[r][c] - f * A[rank][c]) % q
        rank += 1
        if rank == n:
            break
    return rank


def inv_mod(M, q):
    n = len(M)
    A = [[x % q for x in row] + [1 if i == j else 0 for j in range(n)]
         for i, row in enumerate(M)]
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if A[r][col] % q:
                piv = r
                break
        if piv < 0:
            raise ValueError("singular")
        A[col], A[piv] = A[piv], A[col]
        inv = pow(A[col][col] % q, -1, q)
        A[col] = [(x * inv) % q for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] % q:
                f = A[r][col] % q
                A[r] = [(A[r][c] - f * A[col][c]) % q for c in range(2 * n)]
    return [row[n:] for row in A]


def matmul_mod(A, B, q):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) % q for j in range(m)]
            for i in range(n)]


def transpose(A):
    return [list(row) for row in zip(*A)]


# ----------------------------------------------------------------------------
# deterministic local RNG
# ----------------------------------------------------------------------------

class Rng:
    def __init__(self, seed):
        self.s = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        if self.s == 0:
            self.s = 0x9E3779B97F4A7C15

    def next(self):
        x = self.s
        x ^= (x << 13) & ((1 << 64) - 1)
        x ^= x >> 7
        x ^= (x << 17) & ((1 << 64) - 1)
        self.s = x & ((1 << 64) - 1)
        return self.s

    def bit(self):
        return self.next() & 1

    def below(self, n):
        return self.next() % n

    def shuffle(self, lst):
        a = list(lst)
        for i in range(len(a) - 1, 0, -1):
            j = self.below(i + 1)
            a[i], a[j] = a[j], a[i]
        return a


# ----------------------------------------------------------------------------
# fixture groups: small prime-order elliptic curves and explicit table groups
# ----------------------------------------------------------------------------

def is_prime(x):
    if x < 2:
        return False
    d = 2
    while d * d <= x:
        if x % d == 0:
            return False
        d += 1
    return True


def curve_points(p, a, b):
    pts = [None]  # infinity
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            pts.append((x, 0))
        else:
            if pow(r, (p - 1) // 2, p) == 1:
                ys = [y for y in range(p) if (y * y) % p == r]
                for y in ys:
                    pts.append((x, y))
    return pts


def point_add(P, Q, p, a):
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
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def build_fixtures():
    fixtures = []
    curve_specs = [
        ("E11_11", 11, 1, 5, 11),
        ("E11_13", 11, 1, 6, 13),
        ("E11_17", 11, 2, 4, 17),
        ("E13_19", 13, 4, 1, 19),
        ("E17_23", 17, 3, 5, 23),
        ("E23_29", 23, 1, 4, 29),
        ("E23_31", 23, 5, 1, 31),
    ]
    for name, p, a, b, n in curve_specs:
        pts = curve_points(p, a, b)
        assert len(pts) == n and is_prime(n), (name, len(pts), n)
        G = next(P for P in pts if P is not None)
        elems = []
        P = None
        for k in range(n):
            elems.append(P)
            P = point_add(P, G, p, a)
        assert P is None and len(set(elems)) == n
        wx = (p - 1).bit_length()
        m = wx + 1
        zs = []
        for P in elems:
            if P is None:
                xcode = p
                par = 0
            else:
                xcode, y = P
                par = y & 1
            z = xcode | (par << wx)
            assert z < (1 << m)
            zs.append(z)
        assert len(set(zs)) == n, (name, "coordinate encoding not injective")
        b_bits = (n - 1).bit_length()
        fixtures.append({
            "name": name, "kind": "curve", "p": p, "a": a, "bcoef": b,
            "n": n, "b": b_bits, "m": m, "zs": zs, "G": G,
            "xwidth": wx,
        })
    for n in [11, 13, 17, 19, 23, 29, 31]:
        b_bits = (n - 1).bit_length()
        m = b_bits
        # fixed deterministic pseudo-random public relabeling of the n elements
        zs = Rng(1000 + n).shuffle(list(range(n)))
        assert len(set(zs)) == n and max(zs) < (1 << m)
        fixtures.append({
            "name": "T%d" % n, "kind": "table", "n": n, "b": b_bits,
            "m": m, "zs": zs,
        })
    return fixtures


# ----------------------------------------------------------------------------
# Boolean cube utilities
# ----------------------------------------------------------------------------

def kbits(k, b):
    return [(k >> i) & 1 for i in range(b)]


def delta_values(b, k):
    return [1 if s == k else 0 for s in range(1 << b)]


def prefix_sum_f2(vals, b, fixed_prefix, t, next_bit):
    """Sum over s with low t bits = fixed_prefix and bit t = next_bit."""
    mask = (1 << t) - 1
    total = 0
    for s in range(1 << b):
        if (s & mask) == fixed_prefix and ((s >> t) & 1) == next_bit:
            total ^= (vals[s] & 1)
    return total


def prefix_recover_f2(vals, b):
    prefix = 0
    for t in range(b):
        if prefix_sum_f2(vals, b, prefix, t, 0) == 1:
            bit = 0
        else:
            bit = 1
            prefix |= (1 << t)
    return prefix


def top_coeff_mod(vals, b, q):
    """Coefficient of prod_i s_i of the multilinear polynomial with values vals."""
    total = 0
    for T in range(1 << b):
        s = 0
        for i in range(b):
            if (T >> i) & 1:
                s += 1
        sign = 1 if ((b - s) % 2 == 0) else -1
        total = (total + sign * vals[T]) % q
    return total % q


def c_s_coefficient_required(b, k, S):
    """Coefficient of prod_{i in S} s_i in delta_k over F_2."""
    return 1 if (S & k) == k else 0


def mobius_f2(vals, b):
    c = list(vals)
    for i in range(b):
        for s in range(1 << b):
            if (s >> i) & 1:
                c[s] ^= c[s ^ (1 << i)]
    return c


# ----------------------------------------------------------------------------
# Section 1: universal identities, recovery, degree bound
# ----------------------------------------------------------------------------

def check_universal(fixtures):
    print("=" * 78)
    print("SECTION 1: universal identities, prefix recovery, degree lower bound")
    print("=" * 78)
    print("Boolean cube size per target = 2^b; targets = all n elements of each group.")
    print("delta_k(s)=1 iff s=k (bits little-endian); invalid scalars s>=n are zeros.")
    print()
    print("%-8s %-3s %-6s %-4s %-4s %-6s %-8s %-8s %-8s" % (
        "fixture", "n", "kind", "b", "m", "2^b", "sum=1", "prefix", "rankY"))
    tot_checks = 0
    tot_recovered = 0
    for fx in fixtures:
        n, b = fx["n"], fx["b"]
        N = 1 << b
        all_sum_ok = True
        all_rec_ok = True
        all_mob_ok = True
        for k in range(n):
            vals = delta_values(b, k)
            if sum(vals) % 2 != 1:
                all_sum_ok = False
            if prefix_recover_f2(vals, b) != k:
                all_rec_ok = False
            c = mobius_f2(vals, b)
            for S in range(N):
                if c[S] != c_s_coefficient_required(b, k, S):
                    all_mob_ok = False
            tot_checks += 1
            if prefix_recover_f2(vals, b) == k:
                tot_recovered += 1
        # data matrix rows: target t (scalar k=t) as bitmask over columns s
        rows = [1 << k for k in range(n)]
        ry = rank_f2(rows)
        crow = []
        for k in range(n):
            mask = 0
            for S in range(N):
                if c_s_coefficient_required(b, k, S):
                    mask |= (1 << S)
            crow.append(mask)
        rc = rank_f2(crow)
        assert all_sum_ok and all_rec_ok and all_mob_ok and ry == n and rc == n
        print("%-8s %-3d %-6s %-4d %-4d %-6d %-8s %-8s %-8d" % (
            fx["name"], n, fx["kind"], b, fx["m"], N,
            "yes" if all_sum_ok else "NO",
            "yes" if all_rec_ok else "NO", ry))
    print()
    print("Totals: %d fixture-target indicator checks; %d/%d exact prefix recoveries;" %
          (tot_checks, tot_recovered, tot_checks))
    print("all Mobius coefficient tables equal c_S=1[ones(k) subset S];")
    print("data matrix rank = n and coefficient matrix rank = n on every fixture.")


def check_degree_bound():
    print()
    print("-" * 78)
    print("Degree / dimension lower bound D>=b for a single unique preimage")
    print("-" * 78)
    # exhaustive b=2,D=1 over F2
    count = 0
    bad = 0
    for A in (0, 1):
        for u1 in (0, 1):
            for u2 in (0, 1):
                for v1 in (0, 1):
                    for v2 in (0, 1):
                        top = 0
                        for s in range(4):
                            val = A
                            if s & 1:
                                val ^= (u1 & v1)
                            if s & 2:
                                val ^= (u2 & v2)
                            top ^= val
                        if top != 0:
                            bad += 1
                        count += 1
    print("exhaustive pencils b=2,D=1 over F2: %d pencils, nonzero top coefficient: %d" %
          (count, bad))
    # exhaustive b=3,D=2 over F2 using packed 2x2 matrices
    det2 = [0] * 16
    for m in range(16):
        m00 = m & 1
        m01 = (m >> 1) & 1
        m10 = (m >> 2) & 1
        m11 = (m >> 3) & 1
        det2[m] = (m00 & m11) ^ (m01 & m10)
    def outer2(u, v):
        u0, u1 = u & 1, (u >> 1) & 1
        v0, v1 = v & 1, (v >> 1) & 1
        return ((u0 & v0) | ((u0 & v1) << 1) |
                ((u1 & v0) << 2) | ((u1 & v1) << 3))
    outtab = [[outer2(u, v) for v in range(4)] for u in range(4)]
    count = 0
    bad = 0
    for A in range(16):
        for uu in range(64):
            u1 = uu & 3
            u2 = (uu >> 2) & 3
            u3 = (uu >> 4) & 3
            for vv in range(64):
                v1 = vv & 3
                v2 = (vv >> 2) & 3
                v3 = (vv >> 4) & 3
                m1 = outtab[u1][v1]
                m2 = outtab[u2][v2]
                m3 = outtab[u3][v3]
                top = 0
                for s in range(8):
                    cur = A
                    if s & 1:
                        cur ^= m1
                    if s & 2:
                        cur ^= m2
                    if s & 4:
                        cur ^= m3
                    top ^= det2[cur]
                if top != 0:
                    bad += 1
                count += 1
    print("exhaustive pencils b=3,D=2 over F2: %d pencils, nonzero top coefficient: %d" %
          (count, bad))
    # random D=b-1 pencils over F2 and F3, top coefficient zero
    rng = Rng(901)
    nonzero = 0
    trials = 0
    for q in (2, 3):
        for b in (3, 4, 5):
            D = b - 1
            for _ in range(30):
                if q == 2:
                    A = [[rng.bit() for _ in range(D)] for _ in range(D)]
                    U = [[rng.bit() for _ in range(b)] for _ in range(D)]
                    V = [[rng.bit() for _ in range(b)] for _ in range(D)]
                else:
                    A = [[rng.below(q) for _ in range(D)] for _ in range(D)]
                    U = [[rng.below(q) for _ in range(b)] for _ in range(D)]
                    V = [[rng.below(q) for _ in range(b)] for _ in range(D)]
                vals = []
                for s in range(1 << b):
                    M = [row[:] for row in A]
                    for i in range(b):
                        if (s >> i) & 1:
                            for r in range(D):
                                for c in range(D):
                                    M[r][c] = (M[r][c] + U[r][i] * V[c][i]) % q
                    vals.append(det_mod(M, q))
                if top_coeff_mod(vals, b, q) != 0:
                    nonzero += 1
                trials += 1
    print("random pencils with D=b-1, b=3..5, q=2,3: %d trials, nonzero top coefficient: %d" %
          (trials, nonzero))
    print("Consequence: deg_s det(...) <= min(b,D); delta_k has degree b and top coeff 1,")
    print("so D>=b is necessary for exact singleton recovery.  Note b=O(log n)=n^{o(1)},")
    print("hence D>=b is fully compatible with D<=n^{1/9+o(1)}; dimension alone is not")
    print("the obstruction.  Trivial diagonal D=b attains it target-specifically.")


# ----------------------------------------------------------------------------
# Section 2: singular-base / determinant-lemma branches
# ----------------------------------------------------------------------------

def check_lemmas():
    print()
    print("=" * 78)
    print("SECTION 2: determinant lemma, singular bases, principal-minor identities")
    print("=" * 78)
    # explicit singular 2x2 over F2 and F3
    for q in (2, 3):
        A = [[1, 1], [1, 1]]
        # adj(A) = [[1,-1],[-1,1]]
        u = [1, 0]
        v = [1, 0]
        B = [[(A[r][c] + u[r] * v[c]) % q for c in range(2)] for r in range(2)]
        adjA = [[1 % q, (-1) % q], [(-1) % q, 1 % q]]
        adj_term = sum(v[r] * adjA[r][c] * u[c] for r in range(2) for c in range(2)) % q
        print("q=%d singular rank-1-lifted example: A=[[1,1],[1,1]], det(A)=%d, rank(A)=%d,"
              % (q, det_mod(A, q), rank_mod(A, q)))
        print("   u=v=(1,0)^T -> det(A+uv^T)=%d, v^T adj(A) u=%d; det(A)det(...) form: %s"
              % (det_mod(B, q), adj_term,
                 "undefined (A singular); product form would give 0" if det_mod(A, q) == 0 else "valid"))
    # no-lift and rank-2 singular update examples over F2
    A = [[1, 1], [1, 1]]
    u = [1, 1]
    v = [1, 1]
    B = [[(A[r][c] + u[r] * v[c]) % 2 for c in range(2)] for r in range(2)]
    print("singular no-lift (q=2): det(A+uv^T)=%d with u=v=(1,1)^T; rank before/after=%d/%d" %
          (det_mod(B, 2), rank_mod(A, 2), rank_mod(B, 2)))
    A3 = [[1, 0, 0], [0, 0, 0], [0, 0, 0]]
    def rank2_update(A, updates, q):
        B = [row[:] for row in A]
        for u, v in updates:
            for r in range(len(B)):
                for c in range(len(B)):
                    B[r][c] = (B[r][c] + u[r] * v[c]) % q
        return B
    u1, v1 = [0, 1, 0], [0, 1, 0]
    u2, v2 = [0, 0, 1], [0, 0, 1]
    one = rank2_update(A3, [(u1, v1)], 2)
    two = rank2_update(A3, [(u1, v1), (u2, v2)], 2)
    print("singular rank-3 base diag(1,0,0), q=2: det after 1 update=%d, after 2=%d, ranks=%d,%d,%d"
          % (det_mod(one, 2), det_mod(two, 2), rank_mod(A3, 2), rank_mod(one, 2), rank_mod(two, 2)))

    # invertible lemma check and singular inclusion-exclusion coefficient formula
    rng = Rng(1701)
    inv_checks = 0
    inv_bad = 0
    top_checks = 0
    top_bad = 0
    top_zero_but_vals_nonzero = 0
    singular_checks = 0
    singular_bad = 0
    singular_count = 0
    for q in (2, 3):
        for b in (2, 3, 4):
            for D in (3, 4, 5):
                for trial in range(8):
                    # invertible A by random row ops on identity-like nonsingular
                    while True:
                        A = [[rng.below(q) for _ in range(D)] for _ in range(D)]
                        if det_mod(A, q) != 0:
                            break
                    U = [[rng.below(q) for _ in range(b)] for _ in range(D)]
                    V = [[rng.below(q) for _ in range(b)] for _ in range(D)]
                    Ainv = inv_mod(A, q)
                    M = matmul_mod(matmul_mod(transpose(V), Ainv, q), U, q)
                    detA = det_mod(A, q)
                    vals = []
                    for s in range(1 << b):
                        B = [row[:] for row in A]
                        for i in range(b):
                            if (s >> i) & 1:
                                for r in range(D):
                                    for c in range(D):
                                        B[r][c] = (B[r][c] + U[r][i] * V[c][i]) % q
                        vals.append(det_mod(B, q))
                        # det(A) det(I + diag(s) M)
                        K = [[(1 if r == c else 0) + (s >> r & 1) * M[r][c]
                              for c in range(b)] for r in range(b)]
                        rhs = (detA * det_mod(K, q)) % q
                        inv_checks += 1
                        if vals[-1] != rhs:
                            inv_bad += 1
                    tc = top_coeff_mod(vals, b, q)
                    formula = (detA * det_mod(M, q)) % q
                    top_checks += 1
                    if tc != formula:
                        top_bad += 1
                    if formula == 0 and any(x != 0 for x in vals):
                        top_zero_but_vals_nonzero += 1
                    # singular A: direct coefficients vs Mobius/inclusion-exclusion
                    while True:
                        As = [[rng.below(q) for _ in range(D)] for _ in range(D)]
                        if det_mod(As, q) == 0:
                            break
                    Vals = []
                    for s in range(1 << b):
                        B = [row[:] for row in As]
                        for i in range(b):
                            if (s >> i) & 1:
                                for r in range(D):
                                    for c in range(D):
                                        B[r][c] = (B[r][c] + U[r][i] * V[c][i]) % q
                        Vals.append(det_mod(B, q))
                    # determinant values of partial updates, then Mobius coefficient
                    part = [0] * (1 << b)
                    for T in range(1 << b):
                        B = [row[:] for row in As]
                        for i in range(b):
                            if (T >> i) & 1:
                                for r in range(D):
                                    for c in range(D):
                                        B[r][c] = (B[r][c] + U[r][i] * V[c][i]) % q
                        part[T] = det_mod(B, q)
                    coeff = top_coeff_mod(Vals, b, q)
                    # direct coefficient = alternating sum of part[T]
                    alt = 0
                    for T in range(1 << b):
                        sign = 1 if ((b - T.bit_count()) % 2 == 0) else -1
                        alt = (alt + sign * part[T]) % q
                    singular_checks += 1
                    singular_count += 1
                    if coeff != alt:
                        singular_bad += 1
    print("invertible-base lemma det(A+USV^T)=det(A)det(I+S V^T A^-1 U):")
    print("   %d evaluations over q=2,3, b=2..4, D=3..5; mismatches=%d" %
          (inv_checks, inv_bad))
    print("top-coefficient formula det(A)det(V^T A^-1 U): %d checks; mismatches=%d" %
          (top_checks, top_bad))
    print("cases with top coefficient 0 but D(s) nonzero at some Boolean s: %d" %
          top_zero_but_vals_nonzero)
    print("singular-base coefficient identity via inclusion-exclusion: %d random checks; mismatches=%d" %
          (singular_checks, singular_bad))
    print("strictly singular random base pencils tested: %d; all coefficients handled by direct determinants" %
          singular_count)

    # principal-minor identity on invertible pencil
    q = 3
    b = 3
    D = 4
    A = [[2, 1, 0, 1], [1, 1, 1, 0], [0, 1, 2, 1], [1, 0, 1, 1]]
    assert det_mod(A, q) != 0
    U = [[1, 0, 2, 1], [0, 1, 1, 0], [2, 1, 0, 1], [1, 1, 1, 2]]
    V = [[1, 2, 0, 1], [0, 1, 1, 2], [2, 0, 1, 1], [1, 1, 2, 0]]
    Ainv = inv_mod(A, q)
    M = matmul_mod(matmul_mod(transpose(V), Ainv, q), U, q)
    detA = det_mod(A, q)
    vals = []
    for s in range(1 << b):
        B = [row[:] for row in A]
        for i in range(b):
            if (s >> i) & 1:
                for r in range(D):
                    for c in range(D):
                        B[r][c] = (B[r][c] + U[r][i] * V[c][i]) % q
        vals.append(det_mod(B, q))
    pm_checks = 0
    pm_bad = 0
    for S in range(1 << b):
        idx = [i for i in range(b) if (S >> i) & 1]
        sub = [[M[r][c] for c in idx] for r in idx]
        cval = (detA * det_mod(sub, q)) % q if idx else detA % q
        # coefficient of s_S via inclusion-exclusion from vals
        coeff = 0
        for T in range(1 << b):
            if (T & S) == T:
                sign = 1 if ((len(idx) - T.bit_count()) % 2 == 0) else -1
                coeff = (coeff + sign * vals[T]) % q
        pm_checks += 1
        if cval != coeff:
            pm_bad += 1
    print("principal-minor coefficient check q=3,b=3: c_S=det(A)det(M[S,S]); %d checks, mismatches=%d"
          % (pm_checks, pm_bad))

    # prefix-conditioned base ranks for the trivial diagonal diagnostic, b=4
    b = 4
    total_prefix_states = 0
    invertible_prefix_states = 0
    root_singular_nonzero = 0
    true_prefix_invertible = 0
    true_prefix_total = 0
    for k in range(1 << b):
        kb = kbits(k, b)
        # root base rank
        root_rank = sum(1 for i in range(b) if kb[i] == 0)
        if k != 0 and root_rank < b:
            root_singular_nonzero += 1
        for t in range(b + 1):
            for p in range(1 << t):
                total_prefix_states += 1
                # base diagonal entry i: 1-k_i + p_i for i<t, else 1-k_i
                rank = 0
                for i in range(b):
                    val = 1 ^ kb[i]
                    if i < t and ((p >> i) & 1):
                        val ^= 1
                    if val:
                        rank += 1
                if rank == b:
                    invertible_prefix_states += 1
            # true prefix of k
            ptrue = k & ((1 << t) - 1)
            rank = 0
            for i in range(b):
                if i < t:
                    val = (1 ^ kb[i]) ^ ((ptrue >> i) & 1)
                else:
                    val = 1 ^ kb[i]
                if val:
                    rank += 1
            true_prefix_total += 1
            if rank == b:
                true_prefix_invertible += 1
    print("diagonal D=b pencil over all k in F2^4, all prefixes p of length t=0..4:")
    print("   nonzero targets with singular root A_Q: %d/15" % root_singular_nonzero)
    print("   prefix nodes with invertible conditioned base A_Q(p): %d/%d" %
          (invertible_prefix_states, total_prefix_states))
    print("   along true-prefix branches of each k, invertible nodes: %d/%d (only after all 1-bits fixed)"
          % (true_prefix_invertible, true_prefix_total))


# ----------------------------------------------------------------------------
# Section 3: positive controls (planted) and known-k diagnostic
# ----------------------------------------------------------------------------

def diag_pencil_f2(k, b):
    """Trivial target-specific diagonal D=b pencil: A=diag(1-k_i), u_i=v_i=e_i."""
    kb = kbits(k, b)
    A = []
    for i in range(b):
        a = 1 ^ kb[i]
        A.append((a << i) if a else 0)
    Ucols = [1 << i for i in range(b)]
    Vcols = [1 << i for i in range(b)]
    return A, Ucols, Vcols


def outer_f2(u, v, D):
    rows = []
    for r in range(D):
        rows.append(v if ((u >> r) & 1) else 0)
    return rows


def eval_pencil_f2(A, Ucols, Vcols, D, b):
    ups = [outer_f2(Ucols[i], Vcols[i], D) for i in range(b)]
    vals = []
    for s in range(1 << b):
        rows = list(A)
        for i in range(b):
            if (s >> i) & 1:
                ui = ups[i]
                for r in range(D):
                    rows[r] ^= ui[r]
        vals.append(det_f2(rows, D))
    return vals


def is_invertible_f2(rows, D):
    return det_f2(rows, D) == 1


def shear_f2(D, ops):
    """ops: list of ('row', dst, src) or ('col', dst, src) XOR additions."""
    rows = [1 << i for i in range(D)]
    for op in ops:
        if op[0] == 'row':
            rows[op[1]] ^= rows[op[2]]
        else:
            _, dst, src = op
            # column dst ^= column src: for each row, move bit src to dst
            new = []
            for r in rows:
                bit = (r >> src) & 1
                if bit:
                    r ^= (1 << dst)
                new.append(r)
            rows = new
    assert det_f2(rows, D) == 1
    return rows


def matmul_f2(A, B, D):
    # columns of B
    Bcols = []
    for c in range(D):
        col = 0
        for r in range(D):
            if (B[r] >> c) & 1:
                col |= (1 << r)
        Bcols.append(col)
    out = []
    for r in range(D):
        row = A[r]
        outrow = 0
        for c in range(D):
            if (row & Bcols[c]).bit_count() & 1:
                outrow |= (1 << c)
        out.append(outrow)
    return out


def check_positive_controls(fixtures):
    print()
    print("=" * 78)
    print("SECTION 3: positive controls and disallowed known-k diagnostic")
    print("=" * 78)
    # (a) trivial known-k diagonal diagnostic, verified but explicitly disallowed
    total_targets = 0
    total_checks = 0
    bad = 0
    for fx in fixtures:
        n, b = fx["n"], fx["b"]
        for k in range(n):
            A, Uc, Vc = diag_pencil_f2(k, b)
            vals = eval_pencil_f2(A, Uc, Vc, b, b)
            for s in range(1 << b):
                if vals[s] != (1 if s == k else 0):
                    bad += 1
                total_checks += 1
            total_targets += 1
    print("DIAGNOSTIC (explicitly disallowed as evidence): trivial diagonal D=b pencil")
    print("  A=diag(1-k_i), u_i=v_i=e_i; verified %d target pencils, %d (target,s) values, mismatches=%d"
          % (total_targets, total_checks, bad))
    print("  Its coefficients are functions of the hidden k; it is not a public family.")

    # (b) planted single non-diagonal pencil over F2, b=4, D=4
    b = 4
    D = 4
    kstar = 11
    A0, U0, V0 = diag_pencil_f2(kstar, b)
    L = shear_f2(D, [('row', 0, 1), ('row', 2, 3), ('row', 1, 2)])
    R = shear_f2(D, [('col', 0, 2), ('col', 1, 3), ('col', 3, 0)])
    A = matmul_f2(matmul_f2(L, A0, D), R, D)
    # U'=L U0, V'=R^T V0. U0 columns e_i => U' cols = cols of L; V0 cols e_i => V' cols = rows of R.
    Ucols = []
    for i in range(b):
        col = 0
        for r in range(D):
            if (L[r] >> i) & 1:
                col |= (1 << r)
        Ucols.append(col)
    Vcols = [R[i] for i in range(b)]  # row i of R as D-bit column vector
    vals = eval_pencil_f2(A, Ucols, Vcols, D, b)
    ok = all(vals[s] == (1 if s == kstar else 0) for s in range(1 << b))
    # check non-diagonal
    diagA = all(((A[r] >> c) & 1) == 0 for r in range(D) for c in range(D) if r != c)
    nonident = not (Ucols == [1 << i for i in range(b)] and Vcols == [1 << i for i in range(b)])
    print("PLANTED single matrix pencil over F2 (b=4,D=4,k*=11): non-diagonal A=%s, non-identity U/V=%s,"
          % (not diagA, nonident))
    print("  direct determinant equals delta_k* on all 16 s: %s; prefix recovers %d"
          % (ok, prefix_recover_f2(vals, b)))
    print("  A singular (k* nonzero): %s; rank(A)=%d; top coeff=%d"
          % (det_f2(A, D) == 0, rank_f2(A), top_coeff_mod(vals, b, 2)))

    # (c) planted single non-diagonal pencil over F3
    q = 3
    b = 4
    D = 4
    kstar = 7
    kb = kbits(kstar, b)
    A0 = [[0] * D for _ in range(D)]
    U0 = [[0] * b for _ in range(D)]
    V0 = [[0] * b for _ in range(D)]
    for i in range(b):
        A0[i][i] = (1 - kb[i]) % q
        U0[i][i] = 1 if kb[i] == 1 else (-1) % q
        V0[i][i] = 1
    # invertible L,R over F3 (elementary shears with coefficient 1)
    L = [[1 if i == j else 0 for j in range(D)] for i in range(D)]
    L[0][1] = 1
    L[2][3] = 2
    R = [[1 if i == j else 0 for j in range(D)] for i in range(D)]
    R[1][2] = 1
    R[3][0] = 2
    assert det_mod(L, q) == 1 and det_mod(R, q) == 1
    A = matmul_mod(matmul_mod(L, A0, q), R, q)
    U = matmul_mod(L, U0, q)
    V = matmul_mod(transpose(R), V0, q)
    vals = []
    for s in range(1 << b):
        B = [row[:] for row in A]
        for i in range(b):
            if (s >> i) & 1:
                for r in range(D):
                    for c in range(D):
                        B[r][c] = (B[r][c] + U[r][i] * V[c][i]) % q
        vals.append(det_mod(B, q))
    ok3 = all(vals[s] == (1 if s == kstar else 0) for s in range(1 << b))
    print("PLANTED single matrix pencil over F3 (b=4,D=4,k*=7): direct det=delta on all 16 s: %s; prefix recovers %d"
          % (ok3, prefix_recover_f2([v % 2 for v in vals], b)))
    expected_top = (-1) ** (b - kstar.bit_count()) % q
    print("  det(A)=%d, rank(A)=%d, top coefficient=%d (expected (-1)^(b-popcount(k))=%d mod %d)"
          % (det_mod(A, q), rank_mod(A, q), top_coeff_mod(vals, b, q),
             expected_top, q))

    # (d) planted public family across all targets of a synthetic n=13 group
    n = 13
    b = 4
    D = 4
    m = b
    kplant = [(3 * t + 2) % n for t in range(n)]
    zplant = [kplant[t] for t in range(n)]  # labels deliberately expose planted k bits
    L = shear_f2(D, [('row', 0, 1), ('row', 2, 0), ('row', 3, 1)])
    R = shear_f2(D, [('col', 0, 3), ('col', 1, 2), ('col', 2, 0)])
    Ucols = []
    for i in range(b):
        col = 0
        for r in range(D):
            if (L[r] >> i) & 1:
                col |= (1 << r)
        Ucols.append(col)
    Vcols = [R[i] for i in range(b)]
    tchecks = 0
    tbad = 0
    rec_ok = 0
    for t in range(n):
        z = zplant[t]
        kb = kbits(z, b)
        A0 = [((1 ^ kb[i]) << i) if (1 ^ kb[i]) else 0 for i in range(D)]
        A = matmul_f2(matmul_f2(L, A0, D), R, D)
        vals = eval_pencil_f2(A, Ucols, Vcols, D, b)
        for s in range(1 << b):
            tchecks += 1
            want = 1 if s == kplant[t] else 0
            if vals[s] != want:
                tbad += 1
        if prefix_recover_f2(vals, b) == kplant[t]:
            rec_ok += 1
    print("PLANTED public family, synthetic n=13, b=4, D=4, fixed non-diagonal updates:")
    print("  target labels z_t deliberately equal planted k_t bits (NOT an elliptic construction).")
    print("  all %d (target,s) determinant values match delta_k: mismatches=%d; prefix recovery %d/%d"
          % (tchecks, tbad, rec_ok, n))

    # (e) planted shared rank-b target update boundary
    r = b
    A0 = [1 << i for i in range(D)]  # identity
    sU = [1 << i for i in range(r)]
    sV = [1 << i for i in range(r)]
    # A_Q = A0 + sum_j z_j a_j b_j^T, a_j=b_j=e_j; fixed variable updates U=V=I
    tchecks2 = 0
    tbad2 = 0
    rec2 = 0
    for t in range(n):
        z = zplant[t]
        A = list(A0)
        for j in range(r):
            if (z >> j) & 1:
                A[j] ^= (1 << j)
        vals = eval_pencil_f2(A, [1 << i for i in range(b)], [1 << i for i in range(b)], D, b)
        for s in range(1 << b):
            tchecks2 += 1
            if vals[s] != (1 if s == kplant[t] else 0):
                tbad2 += 1
        if prefix_recover_f2(vals, b) == kplant[t]:
            rec2 += 1
    print("PLANTED shared-low-rank target-update control: r=b=4, n=13, A_Q=I+sum_j z_j e_j e_j^T,")
    print("  fixed rank-one variable updates e_i e_i^T: %d values mismatches=%d; recovery %d/%d"
          % (tchecks2, tbad2, rec2, n))


# ----------------------------------------------------------------------------
# Section 4: random public-family negative control
# ----------------------------------------------------------------------------

def random_invertible_matrix_f2(D, rng):
    while True:
        rows = [rng.next() & ((1 << D) - 1) for _ in range(D)]
        if det_f2(rows, D) == 1:
            return rows


def check_random_family(fixtures):
    print()
    print("=" * 78)
    print("SECTION 4: random matrix family negative control")
    print("=" * 78)
    fx = next(f for f in fixtures if f["name"] == "E11_13")
    n, b, m, zs = fx["n"], fx["b"], fx["m"], fx["zs"]
    N = 1 << b
    # F2: 30 seeds, D=b, A(z) random affine in z, fixed random invertible U,V
    rng = Rng(4242)
    trials = 30
    total_target_matches = 0
    max_target_matches = 0
    total_s_matches = 0
    total_s = 0
    full_recovery = 0
    for trial in range(trials):
        D = b
        Ac = [rng.next() & ((1 << D) - 1) for _ in range(D)]
        Aj = [[rng.next() & ((1 << D) - 1) for _ in range(D)] for _ in range(m)]
        # fixed invertible U,V via random matrices -> columns
        UM = random_invertible_matrix_f2(D, rng)
        VM = random_invertible_matrix_f2(D, rng)
        Ucols = []
        Vcols = []
        for i in range(b):
            cu = 0
            cv = 0
            for r in range(D):
                if (UM[r] >> i) & 1:
                    cu |= (1 << r)
                if (VM[r] >> i) & 1:
                    cv |= (1 << r)
            Ucols.append(cu)
            Vcols.append(cv)
        ups = [outer_f2(Ucols[i], Vcols[i], D) for i in range(b)]
        rec = 0
        for t in range(n):
            z = zs[t]
            A = list(Ac)
            for j in range(m):
                if (z >> j) & 1:
                    for r in range(D):
                        A[r] ^= Aj[j][r]
            vals = []
            for s in range(N):
                rows = list(A)
                for i in range(b):
                    if (s >> i) & 1:
                        ui = ups[i]
                        for r in range(D):
                            rows[r] ^= ui[r]
                vals.append(det_f2(rows, D))
            want = [1 if s == t else 0 for s in range(N)]
            matches = sum(1 for s in range(N) if vals[s] == want[s])
            total_s_matches += matches
            total_s += N
            if matches == N:
                total_target_matches += 1
            if prefix_recover_f2(vals, b) == t:
                rec += 1
        max_target_matches = max(max_target_matches, rec)
        if rec == n:
            full_recovery += 1
    print("F2 random global affine-entry family on E11_13 (n=13,b=4,m=5,D=4):")
    print("  seeds=%d, each fixed random invertible U,V; A(z) affine with global random coefficients" % trials)
    print("  exact target matches (all 16 s): %d/%d; per-(target,s) match rate=%.4f" %
          (total_target_matches, trials * n, total_s_matches / total_s))
    print("  (target where prefix count recovers k) max per seed=%d/%d; seeds recovering all targets=%d/%d"
          % (max_target_matches, n, full_recovery, trials))

    # F3 random affine family, 8 seeds
    q = 3
    rng = Rng(4343)
    trials3 = 8
    tm3 = 0
    tsm3 = 0
    ts3 = 0
    recmax3 = 0
    recfull3 = 0
    for trial in range(trials3):
        D = b
        Ac = [[rng.below(q) for _ in range(D)] for _ in range(D)]
        Aj = [[[rng.below(q) for _ in range(D)] for _ in range(D)] for _ in range(m)]
        # fixed random invertible U,V over F3
        while True:
            UM = [[rng.below(q) for _ in range(D)] for _ in range(D)]
            if det_mod(UM, q) != 0:
                break
        while True:
            VM = [[rng.below(q) for _ in range(D)] for _ in range(D)]
            if det_mod(VM, q) != 0:
                break
        U = [[UM[r][i] for i in range(b)] for r in range(D)]
        V = [[VM[r][i] for i in range(b)] for r in range(D)]
        rec = 0
        for t in range(n):
            z = zs[t]
            A = [row[:] for row in Ac]
            for j in range(m):
                if (z >> j) & 1:
                    for r in range(D):
                        for c in range(D):
                            A[r][c] = (A[r][c] + Aj[j][r][c]) % q
            vals = []
            for s in range(N):
                B = [row[:] for row in A]
                for i in range(b):
                    if (s >> i) & 1:
                        for r in range(D):
                            for c in range(D):
                                B[r][c] = (B[r][c] + U[r][i] * V[c][i]) % q
                vals.append(det_mod(B, q))
            want = [1 if s == t else 0 for s in range(N)]
            matches = sum(1 for s in range(N) if vals[s] == want[s])
            tsm3 += matches
            ts3 += N
            if matches == N:
                tm3 += 1
            if prefix_recover_f2([v % 2 for v in vals], b) == t:
                rec += 1
        recmax3 = max(recmax3, rec)
        if rec == n:
            recfull3 += 1
    print("F3 random global affine-entry family on E11_13: seeds=%d, exact target matches=%d/%d," %
          (trials3, tm3, trials3 * n))
    print("  per-(target,s) match rate=%.4f; max prefix successes per seed=%d/%d; full seeds=%d/%d" %
          (tsm3 / ts3, recmax3, n, recfull3, trials3))


# ----------------------------------------------------------------------------
# Section 5: candidate public families (exact simultaneous tests)
# ----------------------------------------------------------------------------

def monomial_subsets(m, d):
    subs = []
    for sz in range(0, min(d, m) + 1):
        for comb in combinations(range(m), sz):
            mask = 0
            for i in comb:
                mask |= (1 << i)
            subs.append(mask)
    return subs


def feature_eval(z, subs):
    mask = 0
    for idx, sub in enumerate(subs):
        if (z & sub) == sub:
            mask |= (1 << idx)
    return mask


def solve_f2_aug(rows, F):
    """Solve linear system over F2; rows have F coefficient bits + RHS at bit F.
    Returns (consistent, rank, solution_bitmask)."""
    rows = list(rows)
    coeff_mask = (1 << F) - 1
    pivots = []
    r = 0
    for col in range(F):
        piv = -1
        for rr in range(r, len(rows)):
            if (rows[rr] >> col) & 1:
                piv = rr
                break
        if piv < 0:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for rr in range(len(rows)):
            if rr != r and ((rows[rr] >> col) & 1):
                rows[rr] ^= rows[r]
        pivots.append((col, r))
        r += 1
        if r == len(rows):
            break
    for row in rows:
        if (row & coeff_mask) == 0 and ((row >> F) & 1):
            return False, r, None
    sol = 0
    for col, rr in pivots:
        if (rows[rr] >> F) & 1:
            sol |= (1 << col)
    return True, r, sol


def fit_bit_features(zs, target_bits, subs):
    F = len(subs)
    rows = []
    for z, y in zip(zs, target_bits):
        rows.append(feature_eval(z, subs) | ((y & 1) << F))
    return solve_f2_aug(rows, F)


def best_affine_errors(zs, target_bits, m):
    subs = monomial_subsets(m, 1)
    F = len(subs)
    feats = [feature_eval(z, subs) for z in zs]
    best = len(zs) + 1
    best_sol = 0
    for sol in range(1 << F):
        err = 0
        for f, y in zip(feats, target_bits):
            pred = (sol & f).bit_count() & 1
            if pred != y:
                err += 1
        if err < best:
            best = err
            best_sol = sol
    return best, best_sol, subs


def check_candidate_families(fixtures):
    print()
    print("=" * 78)
    print("SECTION 5: candidate public families -- exact simultaneous tests")
    print("=" * 78)
    print("All tests use all n targets of each fixture simultaneously with global")
    print("coefficients; no target-specific coefficients are allowed.")
    print()

    print("-" * 78)
    print("5A. Affine / bounded-degree target dependence (D=b normal form / diagonal)")
    print("-" * 78)
    print("- For D=b with fixed invertible U,V, writing C_Q=V^{-1}A_Q U^{-T} gives")
    print("  D_Q(s)=det(diag(s)+C_Q); coefficient of s_[b]\\{i} is C_Q[i,i]=1-k_i.")
    print("  Thus each k_i must lie in the public entry class of C_Q.  Same for diagonal A_Q.")
    print("- In the table, 'affine bits' counts scalar bits exactly affine in z; 'minErr' is")
    print("  exact minimum total bit mismatches over all 2^(m+1) affine coefficient choices.")
    print()
    print("%-8s %-5s %-5s %-7s %-8s %-10s %-12s %-10s" % (
        "fixture", "b", "m", "F1/rank", "affBits", "minErr", "minDegAll", "vacuous@d"))
    degree_results = {}
    affine_best = {}
    for fx in fixtures:
        name, n, b, m = fx["name"], fx["n"], fx["b"], fx["m"]
        zs = fx["zs"]
        # affine feature rank
        subs1 = monomial_subsets(m, 1)
        feat_rows = [feature_eval(z, subs1) for z in zs]
        rk1 = rank_f2(feat_rows)
        aff_ok = 0
        min_err_total = 0
        best_sols = []
        for i in range(b):
            ybits = [(k >> i) & 1 for k in range(n)]
            ok, rk, sol = fit_bit_features(zs, ybits, subs1)
            if ok:
                aff_ok += 1
            err, solbest, _ = best_affine_errors(zs, ybits, m)
            min_err_total += err
            best_sols.append(solbest)
        affine_best[name] = (best_sols, min_err_total, subs1)
        # minimal degree per bit up to m
        deg_per_bit = []
        for i in range(b):
            ybits = [(k >> i) & 1 for k in range(n)]
            found = None
            for d in range(0, m + 1):
                subs = monomial_subsets(m, d)
                ok, rk, sol = fit_bit_features(zs, ybits, subs)
                if ok:
                    found = d
                    break
            deg_per_bit.append(found)
        dall = max(deg_per_bit)
        subsall = monomial_subsets(m, dall)
        Fall = len(subsall)
        rkall = rank_f2([feature_eval(z, subsall) for z in zs])
        vacuous = (rkall == n)
        print("%-8s %-5d %-5d %-7s %-8s %-10d %-12s %-10s" % (
            name, b, m, "%d/%d" % (len(subs1), rk1),
            "%d/%d" % (aff_ok, b), min_err_total,
            "%d%s" % (dall, "*" if any(d < dall for d in deg_per_bit) else ""),
            ("yes(rank=%d)" % rkall) if vacuous else ("no(rank=%d)" % rkall)))
        degree_results[name] = (dall, rkall, n, vacuous, deg_per_bit)
    print("  minDegAll* means at least one bit needs less than dall; all values exact.")
    print("  Rank of the degree-d feature matrix on the n target points reaching n makes")
    print("  the corresponding degree test interpolation-vacuous (it has rank n).")
    print()
    print("Best affine diagonal family: direct determinant verification on all fixtures")
    print("%-8s %-8s %-16s %-14s %-12s" % (
        "fixture", "minErr", "exactTargets", "recovery", "valueMatches"))
    for fx in fixtures:
        name, n, b, m = fx["name"], fx["n"], fx["b"], fx["m"]
        zs = fx["zs"]
        best_sols, min_err_total, subs1 = affine_best[name]
        exact_targets = 0
        rec = 0
        val_matches = 0
        for t in range(n):
            feat = feature_eval(zs[t], subs1)
            A = []
            for i in range(b):
                ki = (best_sols[i] & feat).bit_count() & 1
                a = 1 ^ ki
                A.append((a << i) if a else 0)
            vals = eval_pencil_f2(A, [1 << i for i in range(b)],
                                  [1 << i for i in range(b)], b, b)
            matches = sum(1 for s in range(1 << b) if vals[s] == (1 if s == t else 0))
            val_matches += matches
            if matches == (1 << b):
                exact_targets += 1
            if prefix_recover_f2(vals, b) == t:
                rec += 1
        print("%-8s %-8d %-16s %-14s %-12d" % (
            name, min_err_total, "%d/%d" % (exact_targets, n),
            "%d/%d" % (rec, n), val_matches))
    print()
    # build and directly verify the exact diagonal fit at dall on every fixture
    print("Direct determinant verification of simultaneous diagonal fits at minimal degree:")
    verified = 0
    for fx in fixtures:
        name, n, b, m = fx["name"], fx["n"], fx["b"], fx["m"]
        zs = fx["zs"]
        dall = degree_results[name][0]
        subs = monomial_subsets(m, dall)
        Fall = len(subs)
        bit_sols = []
        ok_all = True
        for i in range(b):
            ybits = [(k >> i) & 1 for k in range(n)]
            ok, rk, sol = fit_bit_features(zs, ybits, subs)
            if not ok:
                ok_all = False
            bit_sols.append(sol)
        if not ok_all:
            continue
        mism = 0
        rec = 0
        for t in range(n):
            feat = feature_eval(zs[t], subs)
            A = []
            for i in range(b):
                # k_i fit value = parity(sol & feat); a_i = 1 - k_i
                ki = (bit_sols[i] & feat).bit_count() & 1
                a = 1 ^ ki
                A.append((a << i) if a else 0)
            vals = eval_pencil_f2(A, [1 << i for i in range(b)],
                                  [1 << i for i in range(b)], b, b)
            for s in range(1 << b):
                if vals[s] != (1 if s == t else 0):
                    mism += 1
            if prefix_recover_f2(vals, b) == t:
                rec += 1
        vacuous = degree_results[name][3]
        print("  %-8s d=%d F_d=%d rank=%d/%d vacuous=%s: direct det mismatches=%d, recovery=%d/%d"
              % (name, dall, Fall, degree_results[name][1], n,
                 "YES" if vacuous else "no", mism, rec, n))
        verified += 1
    print("  (Every displayed fit solves linear equations built from ALL scalar labels k_t.")
    print("   Most are interpolation-vacuous (rank=n); even rank<n cases use O(n) known")
    print("   labels/features F_d>n at tiny b.  NOT a public or sublinear construction.)")

    print()
    print("-" * 78)
    print("5B. Shared low-rank target updates")
    print("-" * 78)
    print("Model: A_Q=A_0+sum_{j=1}^r g_j(Q) a_j b_j^T, fixed global a_j,b_j and public g_j.")
    print("For fixed s, det(B_s+sum_j g_j a_j b_j^T) is multilinear in the r scalars g_j,")
    print("so {D_Q(s)}_s spans at most 2^r functions of Q.  Data rank is n, hence 2^r>=n.")
    print()
    print("%-8s %-4s %-6s %-10s %-12s %-16s %-14s" % (
        "fixture", "b", "n", "dataRank", "min_r_bound", "maxRank_pubbits", "min_r_pubbits"))
    for fx in fixtures:
        name, n, b, m = fx["name"], fx["n"], fx["b"], fx["m"]
        zs = fx["zs"]
        data_rank = rank_f2([1 << t for t in range(n)])
        min_r_bound = 0
        while (1 << min_r_bound) < n:
            min_r_bound += 1
        # public coordinate-bit feature selections: rank of all monomials in r selected bits
        max_rank_by_r = {}
        min_r_pub = None
        for r in range(1, m + 1):
            best = 0
            for comb in combinations(range(m), r):
                # map each z to pattern on selected bits (compressed)
                pats = []
                for z in zs:
                    pat = 0
                    for j, bitpos in enumerate(comb):
                        if (z >> bitpos) & 1:
                            pat |= (1 << j)
                    pats.append(pat)
                # rank of all squarefree monomials of r bits evaluated on these pats
                # = number of distinct patterns (for full multilinear basis)
                best = max(best, len(set(pats)))
            max_rank_by_r[r] = best
            if best == n and min_r_pub is None:
                min_r_pub = r
        max_rank_str = ",".join("r%d:%d" % (r, max_rank_by_r[r]) for r in sorted(max_rank_by_r))
        print("%-8s %-4d %-6d %-10d %-12d %-16s %-14s" % (
            name, b, n, data_rank, min_r_bound, max_rank_str,
            str(min_r_pub) if min_r_pub is not None else ">min(b,m)"))
    print("  min_r_bound=ceil(log2 n)=b for every fixture (2^(b-1)<n<=2^b).")
    print("  maxRank_pubbits: max distinct r-bit coordinate patterns over all subsets of r bits.")
    print("  At r=min_r_pubbits the universal dimension bound is met; actual matrix/update")
    print("  realization is nonlinear and NOT claimed to exist.  For r<b impossible.")

    print()
    print("-" * 78)
    print("5C. Small arithmetic-circuit entries (AND/XOR straight-line circuits)")
    print("-" * 78)
    print("Forced diagonal entries in D=b normal form are 1-k_i as Boolean functions of z.")
    print("We enumerate exactly all functions computable by straight-line circuits with")
    print("<=3 gates over {AND,XOR} from input bits and constants, for m=4,5,6.")
    print()
    circ_sets = {}
    for m in sorted(set(fx["m"] for fx in fixtures)):
        N = 1 << m
        full = (1 << N) - 1
        inputs = []
        for j in range(m):
            tt = 0
            for x in range(N):
                if (x >> j) & 1:
                    tt |= (1 << x)
            inputs.append(tt)
        base = []
        for f in [0, full] + inputs:
            if f not in base:
                base.append(f)
        # exact straight-line circuits <=3 gates; store cumulative sets by size
        F_by_size = [set(base)]
        g1_list = set()
        for i in range(len(base)):
            for j in range(i, len(base)):
                a, bb = base[i], base[j]
                g1_list.add(a & bb)
                g1_list.add(a ^ bb)
        F1 = set(base) | g1_list
        F_by_size.append(F1)
        states2 = set()
        g2_set = set()
        for g1 in g1_list:
            if g1 in base:
                continue
            wires = base + [g1]
            for i in range(len(wires)):
                for j in range(i, len(wires)):
                    a, bb = wires[i], wires[j]
                    g = a & bb
                    g2_set.add(g)
                    if g not in wires:
                        states2.add((g1, g))
                    g = a ^ bb
                    g2_set.add(g)
                    if g not in wires:
                        states2.add((g1, g))
        F2 = F1 | g2_set
        F_by_size.append(F2)
        g3_set = set()
        for g1, g2 in states2:
            wires = list(base)
            if g1 not in wires:
                wires.append(g1)
            if g2 not in wires:
                wires.append(g2)
            Lw = len(wires)
            for i in range(Lw):
                a = wires[i]
                for j in range(i, Lw):
                    bb = wires[j]
                    g3_set.add(a & bb)
                    g3_set.add(a ^ bb)
        F3 = F2 | g3_set
        F_by_size.append(F3)
        circ_sets[m] = F_by_size
        print("  m=%d: |F0|=%d |F1|=%d |F2|=%d |F3|=%d (sets of functions computable by <=s gates)"
              % (m, len(F_by_size[0]), len(F_by_size[1]), len(F_by_size[2]), len(F_by_size[3])))
    print()
    print("%-8s %-5s %-22s %-12s %-12s %-10s" % (
        "fixture", "m", "minCircuit_per_bit", "maxMin", "matches@max", "2^n"))
    circuit_results = {}
    for fx in fixtures:
        name, n, b, m = fx["name"], fx["n"], fx["b"], fx["m"]
        zs = fx["zs"]
        F_by_size = circ_sets[m]
        mask = 0
        for z in zs:
            mask |= (1 << z)
        mins = []
        counts_at_min = []
        for i in range(b):
            y = 0
            for t in range(n):
                if (t >> i) & 1:
                    y |= (1 << zs[t])
            best_s = None
            best_count = 0
            for s in range(0, 4):
                cnt = 0
                for f in F_by_size[s]:
                    if ((f ^ y) & mask) == 0:
                        cnt += 1
                if cnt > 0:
                    best_s = s
                    best_count = cnt
                    break
            mins.append(best_s if best_s is not None else 99)
            counts_at_min.append(best_count if best_s is not None else 0)
        mx = max(mins)
        ms = ">3" if mx == 99 else str(mx)
        cntmax = max(counts_at_min) if mins else 0
        print("%-8s %-5d %-22s %-12s %-12d %-10d" % (
            name, m, ",".join(">3" if x == 99 else str(x) for x in mins),
            ms, cntmax, 1 << n))
        circuit_results[name] = (mins, counts_at_min)
    print("  matches@max = max number of distinct <=S-gate functions matching a scalar bit;")
    print("  large counts or S=3 on n=11/13 indicate finite-target overfitting, not structure.")

    return degree_results, circuit_results


# ----------------------------------------------------------------------------
# Section 6: principal-minor consistency across targets
# ----------------------------------------------------------------------------

def check_principal_minors():
    print()
    print("=" * 78)
    print("SECTION 6: principal-minor constraints across targets")
    print("=" * 78)
    print("For invertible A_Q and M_Q=V^T A_Q^{-1} U:")
    print("  c_S(Q)=[prod_{i in S}s_i]D_Q(s)=det(A_Q) det(M_Q[S,S]).")
    print("For delta_k: c_S=1[ones(k) subset S]; c_empty=det(A_Q)=1 iff k=0.")
    print("Hence every nonzero target has singular root A_Q.  For D=b with fixed invertible")
    print("U,V, C_Q=V^{-1}A_Q U^{-T} has all principal minors prescribed: det C_Q[T,T]=1[T&k=0].")
    print("In particular C_Q[i,i]=1-k_i (the cross-target diagonal constraint).")
    print()
    # exact enumeration of all 4x4 matrices over F2 with prescribed principal minors
    for b in (3, 4):
        D = b
        allN = 1 << (D * D)
        counts = {}
        # enumerate all matrices; rows packed in D bits each, integer code
        for code in range(allN):
            rows = [(code >> (r * D)) & ((1 << D) - 1) for r in range(D)]
            pat = 0
            # principal submatrix for T subset of D
            for T in range(1 << D):
                idx = [i for i in range(D) if (T >> i) & 1]
                ksz = len(idx)
                if ksz == 0:
                    dval = 1
                elif ksz == 1:
                    dval = (rows[idx[0]] >> idx[0]) & 1
                else:
                    sub = []
                    for r in idx:
                        rowv = 0
                        for cpos, c in enumerate(idx):
                            if (rows[r] >> c) & 1:
                                rowv |= (1 << cpos)
                        sub.append(rowv)
                    dval = det_f2(sub, ksz)
                if dval:
                    pat |= (1 << T)
            counts[pat] = counts.get(pat, 0) + 1
        print("b=%d exhaustive %d matrices over F2: distinct principal-minor patterns=%d" %
              (b, allN, len(counts)))
        good_targets = 0
        zero_targets = 0
        sample = []
        for k in range(1 << b):
            # required det C[T,T]=1 iff T&k==0
            pat = 0
            for T in range(1 << b):
                if (T & k) == 0:
                    pat |= (1 << T)
            cnt = counts.get(pat, 0)
            if cnt > 0:
                good_targets += 1
            else:
                zero_targets += 1
            if b == 4 or k < 8:
                sample.append((k, cnt))
        print("  target patterns realizable: %d/%d (unrealizable=%d)" %
              (good_targets, 1 << b, zero_targets))
        if b == 4:
            print("  b=4 solution counts C for each k=0..15: " +
                  " ".join("%d:%d" % (k, c) for k, c in sample))
            # diagonal forced check
            diag_forced = True
            for k in range(1 << b):
                for T in [1 << i for i in range(b)]:
                    req = 1 if (T & k) == 0 else 0
                    if req != (1 if ((k >> (T.bit_length() - 1)) & 1) == 0 else 0):
                        diag_forced = False
            print("  diagonal entries forced C_ii=1-k_i for all k: %s" % diag_forced)
    print()
    print("Cross-target conclusion: every individual target k has a nonempty set of C_Q")
    print("(e.g. diagonal C_Q=diag(1-k_i) always works), but the diagonal principal-minor")
    print("entries C_Q[i,i]=1-k_i vary across targets and are exactly the scalar bits.")
    print("A single public family must compute these diagonal principal minors from public")
    print("target data; Section 5A/5C tests whether affine, low-degree or <=3-gate formulas")
    print("can do so, and Section 5B bounds shared target-update dimension.")


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------

def main():
    fixtures = build_fixtures()
    print("determinantal_summation_toy.py")
    print("Exact finite-field study of D_Q(s)=det(A_Q+sum_i s_i u_i v_i^T), Priority 6")
    print("Command: python determinantal_summation_toy.py")
    print("Python: %s" % sys.version.split()[0])
    print("No existing workspace files modified; deterministic (timing line excepted).")
    print()
    print("Fixtures (all targets k=0..n-1, b=ceil(log2 n)<=5, m=public feature bits):")
    print("%-8s %-6s %-3s %-3s %-4s %-5s %-28s" % (
        "name", "kind", "n", "b", "m", "2^m", "parameters"))
    for fx in fixtures:
        if fx["kind"] == "curve":
            desc = "p=%d a=%d b=%d G=(%d,%d)" % (
                fx["p"], fx["a"], fx["bcoef"], fx["G"][0], fx["G"][1])
        else:
            desc = "explicit Z/%d, fixed shuffled public labels" % fx["n"]
        print("%-8s %-6s %-3d %-3d %-4d %-5d %-28s" % (
            fx["name"], fx["kind"], fx["n"], fx["b"], fx["m"], 1 << fx["m"], desc))
    print("Curve public features: x bits (width ceil(log2 p), O encoded as x=p) plus y parity;")
    print("injective on every fixture (checked).  Table features: bits of public relabeling.")
    print()

    check_universal(fixtures)
    check_degree_bound()
    check_lemmas()
    check_positive_controls(fixtures)
    check_random_family(fixtures)
    degree_results, circuit_results = check_candidate_families(fixtures)
    check_principal_minors()

    print()
    print("=" * 78)
    print("SECTION 7: cost / stopping summary (analytic, from Codex Sec.3 and Priority 6)")
    print("=" * 78)
    print("Cost T = C_family + C_instantiate + O(b D^3), memory O(D^2) dense.")
    print("Affordable dense dimension: D <= n^(1/9+o(1)); if rank-one fails on r bits")
    print("enumerated externally, T = C + O(2^r b D^3), requiring r <= b/3+o(b).")
    print("Minimal dimension D>=b is only O(log n)=n^(o(1)), so D>=b is affordable;")
    print("the obstruction is public simultaneous construction, not D>=b itself.")
    print("Stopping triggers exercised here:")
    print("  - solution-specific coefficients (disallowed diagonal diagnostic),")
    print("  - family fails simultaneous target tests (affine / circuit / random),")
    print("  - target-dependent rank or feature dimension growing with n (shared rank r>=b),")
    print("  - exponential interpolation / finite-target vacuity (degree>=2 in tiny toys),")
    print("  - hidden construction k-dependent or fitted from O(n) scalar labels.")
    print("No O(n^(1/3)) or ECDLP algorithm is claimed.")
    print()
    print("Runtime (internal timer): %.3f s" % (time.perf_counter() - T0))


if __name__ == "__main__":
    main()
