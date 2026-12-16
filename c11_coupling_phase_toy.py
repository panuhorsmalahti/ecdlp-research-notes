#!/usr/bin/env python3
"""
c11_coupling_phase_toy.py

C11-15: exact cross-block Hessian ranks and finite-character decoupling costs
for small genuine Zhang Section 8 / Section 9 phases after digit substitution.

All algebra/rank/SNF claims are exact (integers/Fractions).  The finite-sum
reconstruction checks use high-precision mpmath (60-80 dps) and exact modular
exponent checks.  No ECDLP or O(n^(1/3)) claim is made.

Output is intended to be redirected to c11_coupling_phase_output.txt.
"""
import sys, time, math, itertools
from fractions import Fraction as F
from math import gcd

T0 = time.time()
def elapsed(t0=None):
    return time.time() - (T0 if t0 is None else t0)

# ===========================================================================
# 0. Exact quadratic polynomial, integral-basis, Hessian, rank, SNF toolkit
# ===========================================================================

class Poly:
    """Quadratic polynomial in s variables over Q.
    Keys are sorted tuples of variable indices of length 0,1,2 (with repeats
    allowed for squares).  Coefficient of () is constant, (i,) linear,
    (i,i) z_i^2, (i,j) i<j z_i z_j.
    """
    __slots__ = ("s", "t")
    def __init__(self, s, terms=None):
        self.s = s
        self.t = {}
        if terms:
            for k, v in terms.items():
                v = F(v)
                if v:
                    self.t[k] = v
    def copy(self):
        return Poly(self.s, dict(self.t))
    def add(self, other, scale=1):
        out = self.copy()
        sc = F(scale)
        for k, v in other.t.items():
            nv = out.t.get(k, F(0)) + sc * v
            if nv:
                out.t[k] = nv
            elif k in out.t:
                del out.t[k]
        return out
    def scale(self, c):
        c = F(c)
        return Poly(self.s, {k: v * c for k, v in self.t.items() if v * c})
    def const(self):
        return self.t.get((), F(0))
    def eval(self, z):
        val = F(0)
        for k, v in self.t.items():
            if len(k) == 0:
                val += v
            elif len(k) == 1:
                val += v * z[k[0]]
            else:
                val += v * z[k[0]] * z[k[1]]
        return val

def const_poly(s, c):
    return Poly(s, {(): F(c)})

def lin_poly(s, i, coef=1, const=0):
    t = {}
    if const:
        t[()] = F(const)
    if coef:
        t[(i,)] = F(coef)
    return Poly(s, t)

def add_polys(*ps):
    out = ps[0].copy()
    for p in ps[1:]:
        out = out.add(p)
    return out

def mul_aff(A, B):
    """Product of two affine polynomials (degree <=1 each)."""
    assert all(len(k) <= 1 for k in A.t) and all(len(k) <= 1 for k in B.t)
    out = {}
    for ka, va in A.t.items():
        for kb, vb in B.t.items():
            key = tuple(sorted(ka + kb))
            out[key] = out.get(key, F(0)) + va * vb
    return Poly(A.s, {k: v for k, v in out.items() if v})

def T_aff(A):
    """Integer-valued T_A = A(A-1)/2 for an integer-valued affine A."""
    return mul_aff(A, A).add(A, -1).scale(F(1, 2))

def sq_poly(s, i, coef=1):
    return Poly(s, {(i, i): F(coef)})

def integral_basis_coeffs(P):
    """Return dict with keys () const, ('z',i), ('b',i), ('c',i,j)
    such that P(z)=c0+sum l_i z_i+sum b_i C(z_i,2)+sum c_ij z_i z_j."""
    d = {}
    def acc(k, v):
        d[k] = d.get(k, F(0)) + v
    for k, val in P.t.items():
        if len(k) == 0:
            acc((), val)
        elif len(k) == 1:
            acc(('z', k[0]), val)
        else:
            i, j = k
            if i == j:
                # a z_i^2 = 2a C(z_i,2) + a z_i
                acc(('b', i), 2 * val)
                acc(('z', i), val)
            else:
                acc(('c', i, j), val)
    return {k: v for k, v in d.items() if v}

def lcm(a, b):
    return a // gcd(a, b) * b

def phase_denominator(P):
    ib = integral_basis_coeffs(P)
    M = 1
    for v in ib.values():
        M = lcm(M, v.denominator)
    return M

def phase_to_integer_hessian(P):
    """Return (M, q_ib, H_int) where M is the least positive integer with
    M*P integer-valued on Z^s, q_ib=M*P in integral basis, and H_int is the
    integer Hessian matrix of q=M*P: H_ii = binom coeff, H_ij = cross coeff
    (with Q = 1/2 z^T H z + linear + const)."""
    ib = integral_basis_coeffs(P)
    M = 1
    for v in ib.values():
        M = lcm(M, v.denominator)
    q = {}
    for k, v in ib.items():
        nv = v * M
        assert nv.denominator == 1
        q[k] = int(nv)
    s = P.s
    H = [[0] * s for _ in range(s)]
    for k, v in q.items():
        if k and k[0] == 'b':
            H[k[1]][k[1]] = v
        elif k and k[0] == 'c':
            H[k[1]][k[2]] = v
            H[k[2]][k[1]] = v
    return M, q, H

def eval_integer_basis(q, z):
    val = q.get((), 0)
    for k, v in q.items():
        if k == ():
            continue
        if k[0] == 'z':
            val += v * z[k[1]]
        elif k[0] == 'b':
            zi = z[k[1]]
            val += v * (zi * (zi - 1) // 2 if zi >= 0 else zi * (zi - 1) // 2)
        elif k[0] == 'c':
            val += v * z[k[1]] * z[k[2]]
    return val

def rank_frac(mat):
    if not mat or not mat[0]:
        return 0
    A = [[F(x) for x in row] for row in mat]
    m, n = len(A), len(A[0])
    rk = 0
    for c in range(n):
        piv = None
        for r in range(rk, m):
            if A[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        pv = A[rk][c]
        for j in range(c, n):
            A[rk][j] /= pv
        for r in range(m):
            if r != rk and A[r][c] != 0:
                fac = A[r][c]
                for j in range(c, n):
                    A[r][j] -= fac * A[rk][j]
        rk += 1
        if rk == m:
            break
    return rk

def rank_mod_p(mat, p):
    if not mat or not mat[0]:
        return 0
    A = [[x % p for x in row] for row in mat]
    m, n = len(A), len(A[0])
    rk = 0
    for c in range(n):
        piv = None
        for r in range(rk, m):
            if A[r][c] % p:
                piv = r
                break
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c] % p, p - 2, p)
        for j in range(c, n):
            A[rk][j] = (A[rk][j] * inv) % p
        for r in range(m):
            if r != rk and A[r][c] % p:
                fac = A[r][c] % p
                for j in range(c, n):
                    A[r][j] = (A[r][j] - fac * A[rk][j]) % p
        rk += 1
        if rk == m:
            break
    return rk

def smith_diag(A):
    """Return nonzero Smith invariant factors (positive ints) of integer matrix."""
    if not A or not A[0]:
        return []
    M = [list(map(int, row)) for row in A]
    m, n = len(M), len(M[0])
    t = 0
    while t < m and t < n:
        # find a nonzero pivot in the remaining submatrix (favour small abs)
        pos = None
        best = None
        for i in range(t, m):
            for j in range(t, n):
                v = M[i][j]
                if v != 0:
                    av = abs(v)
                    if best is None or av < best:
                        best = av
                        pos = (i, j)
        if pos is None:
            break
        i, j = pos
        if i != t:
            M[t], M[i] = M[i], M[t]
        if j != t:
            for r in range(m):
                M[r][t], M[r][j] = M[r][j], M[r][t]
        while True:
            changed = False
            # reduce entries below the pivot in column t
            for i in range(t + 1, m):
                if M[i][t] != 0:
                    q = M[i][t] // M[t][t]
                    if q:
                        for jj in range(t, n):
                            M[i][jj] -= q * M[t][jj]
                    if M[i][t] != 0:
                        M[t], M[i] = M[i], M[t]
                        changed = True
                        break
            if changed:
                continue
            # reduce entries right of the pivot in row t
            for j in range(t + 1, n):
                if M[t][j] != 0:
                    q = M[t][j] // M[t][t]
                    if q:
                        for ii in range(t, m):
                            M[ii][j] -= q * M[ii][t]
                    if M[t][j] != 0:
                        for r in range(m):
                            M[r][t], M[r][j] = M[r][j], M[r][t]
                        changed = True
                        break
            if changed:
                continue
            # ensure the pivot divides every entry of the trailing submatrix
            pv = M[t][t]
            bad = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if M[i][j] % pv != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad is not None:
                i, j = bad
                # add row i (zero in column t) to row t; re-enter reduction
                for jj in range(t, n):
                    M[t][jj] += M[i][jj]
                continue
            break
        if M[t][t] < 0:
            for jj in range(t, n):
                M[t][jj] = -M[t][jj]
        t += 1
    return [abs(M[i][i]) for i in range(t) if M[i][i] != 0]

def factorize(n):
    n = int(n)
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac

def vp(n, p):
    if n == 0:
        return 10**9
    n = abs(int(n))
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def block_matrix(H, rows, cols):
    return [[H[i][j] for j in cols] for i in rows]

def interface_data(Hblock, M):
    """Exact separable character-frame interface data for phase cross-block
    matrix Hblock (integer Hessian block of q=M*Q) modulo M."""
    diag = smith_diag(Hblock)
    rk = len(diag)
    fac = factorize(M)
    per_prime = {}
    total_iface = 1
    for p, e in sorted(fac.items()):
        vals = [min(vp(d, p), e) for d in diag]
        c_p = sum(e - v for v in vals)
        iface_p = p ** c_p
        total_iface *= iface_p
        per_prime[p] = {
            'e': e, 'vals': vals, 'c': c_p, 'iface': iface_p,
            'eff_dirs': sum(1 for v in vals if v < e),
            'rank_mod_p_raw': rank_mod_p(Hblock, p),
        }
    # direct product formula M/gcd(d,M)
    prod = 1
    for d in diag:
        prod *= M // gcd(d, M)
    assert prod == total_iface or rk == 0
    return {
        'snf': diag, 'rank': rk, 'M': M, 'factors': fac,
        'per_prime': per_prime, 'iface': total_iface,
        'naive': (M ** rk) if rk else 1,
    }

def block_report(Q, blocks, label, print_detail=True, M_nominal=None):
    """Q is rational phase e(Q). blocks is dict name->list of variable indices
    partitioning 0..s-1.  Reports phase denominator, Hessian cross-block ranks,
    SNF data and exact interface counts for every block pair."""
    s = Q.s
    allidx = sorted(i for idxs in blocks.values() for i in idxs)
    assert allidx == list(range(s)), (label, allidx, s)
    M, qib, H = phase_to_integer_hessian(Q)
    names = list(blocks.keys())
    pairs = []
    total_sep_rank = 0
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            na, nb = names[a], names[b]
            Hb = block_matrix(H, blocks[na], blocks[nb])
            rk = rank_frac([[F(x) for x in row] for row in Hb])
            idata = interface_data(Hb, M)
            # diagonal within-block Gaussian/phase check not needed here
            pairs.append((na, nb, rk, idata))
            total_sep_rank += rk
    if print_detail:
        print(f"  [{label}] vars={s} blocks={{{', '.join(f'{k}:{len(v)}' for k,v in blocks.items())}}}")
        print(f"    phase denominator M={M}" + (f" (nominal {M_nominal})" if M_nominal else "") +
              f" = {fmt_fac(factorize(M))}; Hessian rank total={rank_frac([[F(x) for x in row] for row in H])}")
        for na, nb, rk, idata in pairs:
            if rk == 0:
                print(f"    block {na}|{nb}: cross_rank_Q=0, iface=1")
            else:
                pp = ", ".join(
                    f"p={p}^{d['e']}: vals={d['vals']} c_p={d['c']} fac={d['iface']} rankFp={d['rank_mod_p_raw']}"
                    for p, d in idata['per_prime'].items())
                print(f"    block {na}|{nb}: shapes {len(blocks[na])}x{len(blocks[nb])}, "
                      f"cross_rank_Q={rk}, SNF={idata['snf']}, naive M^r={idata['naive']}, "
                      f"exact_iface=|im(C mod M)|={idata['iface']} [{pp}]")
        if len(names) > 2:
            print(f"    sum of pairwise block-separable ranks r_sep={total_sep_rank}")
    return {'label': label, 'M': M, 'H': H, 'qib': qib, 'blocks': blocks,
            'pairs': pairs, 'r_sep': total_sep_rank,
            'rank_total': rank_frac([[F(x) for x in row] for row in H])}

def fmt_fac(fac):
    if not fac:
        return "1"
    return "*".join(str(p) + (f"^{e}" if e > 1 else "") for p, e in sorted(fac.items()))

# ===========================================================================
# 1. Small helpers for printing
# ===========================================================================

def hdr(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

def sub(title):
    print("\n" + title)

# ===========================================================================
# PART A: exact finite-character decoupling identities and controls
# ===========================================================================

def verify_bilinear_identity(M, C, mp_dps=50):
    """Verify pointwise e(x^T C y/M) = sum_{v in im(C mod M)}
       e(v^T x/M) 1_{C y = v mod M} on the full residue grid (when small)."""
    import mpmath as mp
    mp.mp.dps = mp_dps
    m = len(C)
    n = len(C[0])
    # image and map y -> v
    # enumerate residues only if grid manageable
    if M ** (m + n) > 200000:
        return None
    img = set()
    ymap = {}
    for y in itertools.product(range(M), repeat=n):
        v = tuple(sum(C[i][j] * y[j] for j in range(n)) % M for i in range(m))
        img.add(v)
        ymap[y] = v
    maxerr = mp.mpf(0)
    for x in itertools.product(range(M), repeat=m):
        for y in itertools.product(range(M), repeat=n):
            lhs_arg = sum(x[i] * C[i][j] * y[j] for i in range(m) for j in range(n)) % M
            lhs = mp.exp(2j * mp.pi * lhs_arg / M)
            v = ymap[y]
            # expansion: only v0 = C y contributes; value e(v0.x/M)
            rhs = sum(mp.exp(2j * mp.pi * sum(v[i] * x[i] for i in range(m)) / M)
                      for vv in img if vv == v)
            err = abs(lhs - rhs)
            if err > maxerr:
                maxerr = err
    # direct row evaluation of expansion formula (same thing, explicit)
    return {'image_size': len(img), 'maxerr': maxerr, 'grid_pts': M ** (m + n)}

def crt_atom(M, mp_dps=50):
    """Return factors p^e, CRT coefficients c_p with 1/M = sum c_p/p^e mod 1,
    and verify e(q/M)=prod_p e(c_p q/p^e) for all q mod M."""
    import mpmath as mp
    mp.mp.dps = mp_dps
    fac = factorize(M)
    mods = [(p, p ** e) for p, e in sorted(fac.items())]
    coeffs = {}
    for p, pe in mods:
        other = M // pe
        cp = pow(other % pe, -1, pe)
        coeffs[pe] = cp
        # check cp * other = 1 mod pe
        assert (cp * other - 1) % pe == 0
    sm = sum(coeffs[pe] * (M // pe) for _, pe in mods)
    assert (sm - 1) % M == 0
    maxerr = mp.mpf(0)
    for q in range(M):
        lhs = mp.exp(2j * mp.pi * q / M)
        rhs = mp.mpf(1)
        for p, pe in mods:
            rhs *= mp.exp(2j * mp.pi * (coeffs[pe] * q % pe) / pe)
        err = abs(lhs - rhs)
        if err > maxerr:
            maxerr = err
    return mods, coeffs, maxerr

def part_a():
    hdr("PART A. Exact finite-character decoupling identities and low-rank controls")
    import mpmath as mp
    mp.mp.dps = 60

    sub("A1. Composite-modulus CRT and separation rank = |im(C mod M)|")
    tests = [
        (12, [[1]], "M=12, C=[1]"),
        (12, [[2]], "M=12, C=[2]"),
        (12, [[6]], "M=12, C=[6]"),
        (12, [[2, 0], [0, 3]], "M=12, C=diag(2,3)"),
        (4, [[1, 1], [1, 1]], "M=4, C=[[1,1],[1,1]] rank1"),
        (3, [[1, 0], [0, 1]], "M=3, C=I2"),
        (12, [[1, 0], [0, 1]], "M=12, C=I2 (no grid enumeration)"),
    ]
    for M, C, lab in tests:
        idata = interface_data(C, M)
        mods, coeffs, crterr = crt_atom(M)
        print(f"  {lab}: SNF={idata['snf']}, rank_Q={idata['rank']}, "
              f"M={M}={fmt_fac(idata['factors'])}, naive M^r={idata['naive']}, "
              f"exact_iface=prod M/gcd(d,M)={idata['iface']}")
        pp = "; ".join(f"p={p}^{d['e']}: vals={d['vals']} c={d['c']} iface={d['iface']}"
                       for p, d in idata['per_prime'].items())
        print(f"    per prime power: {pp}")
        print(f"    CRT atom max |e(q/M)-prod e(c_p q/p^e)|={mp.nstr(crterr, 5)}")
        res = verify_bilinear_identity(M, C)
        if res is not None:
            print(f"    pointwise grid check ({res['grid_pts']} pts): image_size={res['image_size']} "
                  f"maxerr={mp.nstr(res['maxerr'], 5)}")

    sub("A2. Artificial decoupled / low-rank finite-sum reconstruction controls")
    # finite box variables: block A = (x1,x2), block B=(y1,y2), ranges 0..2
    rng = [0, 1, 2]
    wA = lambda x: F(1, 1 + x[0] * x[0] + 2 * x[1] * x[1])
    wB = lambda y: F(1, 1 + y[0] * y[0] + y[1] * y[1] + y[0] * y[1])
    ptsA = list(itertools.product(rng, repeat=2))
    ptsB = list(itertools.product(rng, repeat=2))
    # phase Q = Q_A + Q_B + x^T C y / M (Q_A=0 for simplicity, include rational linear/quad local)
    def direct_sum(M, C, QA=None, QB=None):
        tot = mp.mpc(0)
        for x in ptsA:
            qa = QA(x) if QA else F(0)
            for y in ptsB:
                qb = QB(y) if QB else F(0)
                cross = sum(x[i] * C[i][j] * y[j] for i in range(2) for j in range(2))
                arg = (qa + qb + F(cross, M))
                tot += (mp.mpf(wA(x).numerator) / wA(x).denominator) * \
                       (mp.mpf(wB(y).numerator) / wB(y).denominator) * \
                       mp.exp(2j * mp.pi * mp.mpf(arg.numerator) / arg.denominator)
        return tot

    def reconstruct_sum(M, C, QA=None, QB=None):
        m, n = len(C), len(C[0])
        img = sorted({tuple(sum(C[i][j] * y[j] for j in range(n)) % M for i in range(m))
                      for y in ptsB})
        QA = QA or (lambda x: F(0))
        QB = QB or (lambda y: F(0))
        total = mp.mpc(0)
        callsA = 0
        callsB = 0
        for v in img:
            sA = mp.mpc(0)
            callsA += 1
            for x in ptsA:
                arg = QA(x) + F(sum(v[i] * x[i] for i in range(m)), M)
                sA += (mp.mpf(wA(x).numerator) / wA(x).denominator) * \
                      mp.exp(2j * mp.pi * mp.mpf(arg.numerator) / arg.denominator)
            sB = mp.mpc(0)
            callsB += 1
            for y in ptsB:
                vy = tuple(sum(C[i][j] * y[j] for j in range(n)) % M for i in range(m))
                if vy == v:
                    arg = QB(y)
                    sB += (mp.mpf(wB(y).numerator) / wB(y).denominator) * \
                          mp.exp(2j * mp.pi * mp.mpf(arg.numerator) / arg.denominator)
            total += sA * sB
        return total, len(img), callsA, callsB

    controls = [
        ("fully decoupled C=0, M=12", 12, [[0, 0], [0, 0]]),
        ("rank1 C=[[1,0],[0,0]], M=12", 12, [[1, 0], [0, 0]]),
        ("rank1 gcd2 C=[[2,0],[0,0]], M=12", 12, [[2, 0], [0, 0]]),
        ("rank2 C=[[1,0],[0,0]]+... I2, M=12", 12, [[1, 0], [0, 1]]),
        ("rank2 C=I2, M=3", 3, [[1, 0], [0, 1]]),
        ("rank1 C=[[1,1],[1,1]], M=4", 4, [[1, 1], [1, 1]]),
    ]
    for lab, M, C in controls:
        D = direct_sum(M, C)
        R, iface, cA, cB = reconstruct_sum(M, C)
        err = abs(D - R)
        idata = interface_data(C, M)
        print(f"  {lab}: rank_Q={idata['rank']}, exact_iface={idata['iface']} "
              f"(naive M^r={idata['naive']}), component_calls={cA}+{cB}, "
              f"direct_pts={len(ptsA)*len(ptsB)}, |direct-reconstructed|={mp.nstr(err,5)}")

    sub("A3. Mixed-product rank vs block-separable rank and interface cost")
    # For two blocks, one mixed product A=(a1 x + a2 y), B=(b1 x + b2 y) can
    # encode a rank-2 cross matrix, but exact finite-character decoupling of
    # A*B needs two characters (h,k) in Z/M (or indicator+Fourier), i.e. M^2.
    for M in (3, 12):
        C = [[1, 0], [0, 1]]
        idata = interface_data(C, M)
        print(f"  M={M}, C=I2: block-separable product count r=rank_Q=2, exact_iface={idata['iface']}; "
              f"mixed-product count ceil(r/2)=1 but two-sided character cost M^2={M*M} (same order).")

# ===========================================================================
# PART B: genuine Section 8 digit-substituted phases and Example 6.2 shell
# ===========================================================================

def build_F1():
    # c10_gaussian_involution_toy.py F1: s=3, A=2,B=5,g=1, ell=5
    # variables v,w,z ; l=v+2w+5z ; E=T_l+2l ; J0=v^2+w^2 ; J1=z^2
    s = 3
    v = lin_poly(s, 0, 1)
    w = lin_poly(s, 1, 1)
    z = lin_poly(s, 2, 1)
    l = add_polys(v, w.scale(2), z.scale(5))
    E = add_polys(T_aff(l), l.scale(2))
    J0 = add_polys(sq_poly(s, 0), sq_poly(s, 1))
    J1 = sq_poly(s, 2)
    return {'s': s, 'E': E, 'J0': J0, 'J1': J1, 'ell': 5, 'l': l,
            'blocks_level': {'level0_vw': [0, 1], 'top_z': [2]}}

def build_F2():
    # c10_gaussian_involution_toy.py F2: s=8, A=2,B=5, ell=5, levels L:1, w:2
    # vars: [u, wL, zL, vw0, ww0, vw1, ww1, zw]
    s = 8
    u = lin_poly(s, 0, 1)
    wL = lin_poly(s, 1, 1)
    zL = lin_poly(s, 2, 1)
    vL = add_polys(const_poly(s, 1), u.scale(2), zL.scale(-1))
    L = add_polys(vL, wL.scale(2), zL.scale(5))
    l = L.add(const_poly(s, 1)).scale(F(1, 2))  # 1+u+wL+2zL
    w = add_polys(lin_poly(s, 3, 1), lin_poly(s, 4, 2),
                  lin_poly(s, 5, 5), lin_poly(s, 6, 10), lin_poly(s, 7, 25))
    k = w.add(l, -3)
    E = add_polys(T_aff(l), l.scale(2))
    J0 = add_polys(mul_aff(vL, vL), sq_poly(s, 1), sq_poly(s, 3), sq_poly(s, 4))
    J1 = add_polys(sq_poly(s, 5), sq_poly(s, 6))
    J2 = add_polys(sq_poly(s, 2), sq_poly(s, 7))
    return {'s': s, 'E': E, 'J0': J0, 'J1': J1, 'J2': J2, 'ell': 5,
            'k': k, 'l': l, 'w': w,
            'blocks_level': {'level0': [0, 1, 3, 4], 'level1': [5, 6], 'top': [2, 7]},
            'blocks_lw': {'l_side': [0, 1, 2], 'w_side': [3, 4, 5, 6, 7]}}

def build_quotient_phase(t_factors=1, k0=3, cols=3, M_nom=12, weights_mode='generic'):
    """Genuine last-difference quotient digit phase(s) with shared sphere digits.

    Variables per factor: for each of l,nu,k: (v,w,z) -> 9 vars/factor,
    expanded at 1 level base B=5,A_rad=2:
       y = v + 2 w + 5 z.
    Shared sphere digits x_0..x_{k0-1}.
    Phase P (integer-valued) copied from Zhang:
      E = T_l + T_{nu+1} + nu*k
      prefactor gammaLambda exponent (b^2-1) D_v(x)
      U_j exponent T_{b v_j}-T_{v_j} + (b*l + k)*v_j(x)
    and Q = P/M_nom.  Weights are discrete logs mod M_nom=12 (prime ell=13,
    primitive root 2) for deterministic nonzero unit values.
    """
    B, Arad = 5, 2
    m = 1
    per_factor = 3 * (2 * m + 1)  # l,nu,k each 3 vars
    s = t_factors * per_factor + k0
    # actual logs mod 12 for prime ell=13, primitive root 2:
    # residues 2,6,11,7 have logs 1,5,7,11 (all units mod 12)
    log_vals = {2: 1, 6: 5, 11: 7, 7: 11, 3: 4, 4: 2, 5: 9, 8: 3, 9: 8, 10: 10, 12: 6}
    # choose unit bases residues for gammaLambda, U1..Ucols
    base_res_gamma = 3 if weights_mode != 'unit' else 2  # log gamma 4 vs 1
    if weights_mode == 'generic':
        gamma_log = 1  # residue 2
        U_logs = [1, 5, 7, 11, 1, 5, 7, 11][:cols]
    elif weights_mode == 'unit':
        gamma_log = 1
        U_logs = [1] * cols
    elif weights_mode == 'decoupled':
        gamma_log = 1
        U_logs = [0] * cols  # kills all U-dependent cross terms (control)
    else:
        raise ValueError(weights_mode)

    # sphere affine forms x_i and per-factor net columns v_j^(mu)(x)
    x_affs = [lin_poly(s, t_factors * per_factor + i, 1) for i in range(k0)]
    P = Poly(s, {})
    meta_factors = []
    rng = [F(0)]  # deterministic constants
    # deterministic distinct affine column vectors for generic mode
    for mu in range(t_factors):
        base_idx = mu * per_factor
        # variable indices: l: (v,w,z), nu: (v,w,z), k: (v,w,z)
        def digit_aff(off):
            va = lin_poly(s, base_idx + off, 1)
            wa = lin_poly(s, base_idx + off + 1, Arad)
            za = lin_poly(s, base_idx + off + 2, B)
            return add_polys(va, wa, za)
        la = digit_aff(0)
        nua = digit_aff(3)
        ka = digit_aff(6)
        l_aff = la
        nu_aff = nua
        k_aff = ka
        bq = 3 + mu  # odd quotient bases 3,5,7... (b=3+mu; for mu=2 b=5 odd)
        if bq % 2 == 0:
            bq += 1
        # theta/cone phase
        E = add_polys(T_aff(l_aff), T_aff(nu_aff.add(const_poly(s, 1))),
                      mul_aff(nu_aff, k_aff))
        P = P.add(E, gamma_log if weights_mode == 'decoupled' else 1)  # w_E
        # simple genuine net column forms: v_j(x) = c_j + linear comb of x
        # generic: distinct Vandermonde-like coefficients; unit: all same
        v_affs = []
        for j in range(cols):
            if weights_mode == 'unit' or weights_mode == 'decoupled':
                # all columns share same coupling vector -> rank<=1 control if U nonzero
                coefs = [1 if i == 0 else 0 for i in range(k0)]
                c0 = F(0)
            else:
                # deterministic generic polynomial coefficients
                coefs = []
                for i in range(k0):
                    val = (mu + 1) * (j + 1) * (i + 2) + (mu * j + i + 1) * (j + 2)
                    val = ((val % 5) - 2) or 1
                    coefs.append(val)
                c0 = F(mu + j + 1)
            af = const_poly(s, c0)
            for i in range(k0):
                if coefs[i]:
                    af = af.add(x_affs[i], coefs[i])
            v_affs.append(af)
        # D_v(x)
        D = {}
        S = const_poly(s, 0)
        for af in v_affs:
            S = S.add(af)
        Dp = Poly(s, {})
        for af in v_affs:
            Aj = add_polys(mul_aff(af, af).scale(2), mul_aff(af, S).scale(-1))
            Dp = Dp.add(Aj)
        for i in range(cols):
            for j in range(i + 1, cols):
                Dp = Dp.add(mul_aff(v_affs[i], v_affs[j]))
        # prefactor gammaLambda exponent (b^2-1) D_v
        P = P.add(Dp, gamma_log * (bq * bq - 1))
        # U_j exponents: logU_j * [ T_{b v_j} - T_{v_j} + (b l + k) v_j ]
        blk = add_polys(l_aff.scale(bq), k_aff)
        for j in range(cols):
            lj = U_logs[j]
            if lj == 0:
                continue
            vj = v_affs[j]
            pref = add_polys(T_aff(vj.scale(bq)), T_aff(vj).scale(-1))
            theta = mul_aff(blk, vj)
            P = P.add(pref, lj)
            P = P.add(theta, lj)
        meta_factors.append({'mu': mu, 'vars': list(range(base_idx, base_idx + per_factor)),
                             'l': l_aff, 'nu': nu_aff, 'k': k_aff, 'b': bq})
    Q = P.scale(F(1, M_nom))
    blocks_factor = {}
    for mf in meta_factors:
        blocks_factor[f"factor{mf['mu']+1}"] = mf['vars']
    blocks_factor['sphere'] = list(range(t_factors * per_factor, s))
    blocks_level = {
        'level0_vw': [i for i in range(t_factors * per_factor) if
                      (i % 3) in (0, 1)],
        'top_z': [i for i in range(t_factors * per_factor) if (i % 3) == 2],
        'sphere': list(range(t_factors * per_factor, s)),
    }
    blocks_rest = {'factors': list(range(t_factors * per_factor)),
                   'sphere': list(range(t_factors * per_factor, s))}
    return {'s': s, 'P': P, 'Q': Q, 'M_nom': M_nom, 'blocks_factor': blocks_factor,
            'blocks_level': blocks_level, 'blocks_rest': blocks_rest,
            'meta': meta_factors, 'k0': k0, 'cols': cols, 't_factors': t_factors,
            'per_factor': per_factor}

def verify_example62_shell():
    """Verify Example 6.2 shell counts/identity and minimal H=2 identity."""
    A, B, h = 2, 5, 2
    # enumerate (v,w) in [-8,8]^4
    labels = list(itertools.product(range(B), repeat=h))
    a0 = {z: 0 for z in labels}
    a2 = {z: 0 for z in labels}
    a66 = {z: 0 for z in labels}
    R = 8
    for vals in itertools.product(range(-R, R + 1), repeat=4):
        v1, w1, v2, w2 = vals
        j = v1 * v1 + w1 * w1 + v2 * v2 + w2 * w2
        if j in (0, 2, 66):
            z = ((v1 + A * w1) % B, (v2 + A * w2) % B)
            if j == 0: a0[z] += 1
            elif j == 2: a2[z] += 1
            else: a66[z] += 1
    ok0 = all(a0[z] == (1 if z == (0, 0) else 0) for z in labels)
    ok2 = all(a2[z] == (0 if z == (0, 0) else 1) for z in labels)
    ok66 = all(a66[z] == (0 if z == (0, 0) else 48) for z in labels)
    # weights c0=1,c2=-15,c66=1/3 ; multiply by 3 for exact integers
    ok_id = True
    ok_min = True
    for z in labels:
        s = 3 * a0[z] - 45 * a2[z] + 1 * a66[z]
        ok_id = ok_id and (s == 3)
        ok_min = ok_min and (a0[z] + a2[z] == 1)
    return {'ok_counts': (ok0 and ok2 and ok66), 'ok_identity': ok_id,
            'ok_minimal_c0c2': ok_min}

def build_example62_digit_phase(m_levels=2):
    """Genuine Example 6.2 h=2 shell coordinates y1,y2 expanded with
    m_levels redundant base-B digits (A=2,B=5); phase P=T_{y1}+T_{y2}."""
    s_digits = 2
    B, Arad = 5, 2
    m = m_levels
    per_coord = 2 * m + 1
    s = s_digits * per_coord
    ys = []
    for c in range(s_digits):
        base = c * per_coord
        y = const_poly(s, 0)
        for j in range(m):
            y = y.add(lin_poly(s, base + 2 * j, B ** j), 1)
            y = y.add(lin_poly(s, base + 2 * j + 1, Arad * B ** j), 1)
        y = y.add(lin_poly(s, base + 2 * m, B ** m), 1)
        ys.append(y)
    P = Poly(s, {})
    for y in ys:
        P = P.add(T_aff(y))
    blocks_level = {}
    for j in range(m):
        idx = []
        for c in range(s_digits):
            base = c * per_coord
            idx += [base + 2 * j, base + 2 * j + 1]
        blocks_level[f'level{j}'] = sorted(idx)
    blocks_level['top'] = sorted([c * per_coord + 2 * m for c in range(s_digits)])
    blocks_coord = {f'coord{c+1}': list(range(c * per_coord, (c + 1) * per_coord))
                    for c in range(s_digits)}
    # shell quadratic forms per level (Gaussian exponent part)
    J_levels = []
    for j in range(m):
        J = Poly(s, {})
        for c in range(s_digits):
            base = c * per_coord
            J = J.add(sq_poly(s, base + 2 * j))
            J = J.add(sq_poly(s, base + 2 * j + 1))
        J_levels.append(J)
    J_top = Poly(s, {})
    for c in range(s_digits):
        J_top = J_top.add(sq_poly(s, c * per_coord + 2 * m))
    return {'s': s, 'P': P, 'J_levels': J_levels, 'J_top': J_top,
            'ys': ys, 'blocks_level': blocks_level,
            'blocks_coord': blocks_coord, 'm': m, 'per_coord': per_coord}

def finite_reconstruction_bipartition(Qpoly, blocksA, blocksB, rng_by_var, name,
                                      mp_dps=60):
    """Direct sum over a small box vs reconstructed sum via exact interface
    characters for a two-block bipartition of phase e(Qpoly).
    Weights are deterministic rational product weights per variable."""
    import mpmath as mp
    mp.mp.dps = mp_dps
    s = Qpoly.s
    M, qib, H = phase_to_integer_hessian(Qpoly)
    # verify qib eval matches M*Q on all box points? check few
    A = sorted(blocksA); B = sorted(blocksB)
    assert sorted(A + B) == list(range(s))
    Hb = block_matrix(H, A, B)
    idata = interface_data(Hb, M)
    # split q into qA(zA), qB(zB), cross zA^T Hb zB:
    # cross coefficient from qib ('c',i,j) equals H_ij ; for block disjoint:
    # q(z)=qA+qB+cross+const (check by definition)
    def eval_q_blocks(z):
        val = qib.get((), 0)
        for k, v in qib.items():
            if k == ():
                continue
            if k[0] == 'z':
                val += v * z[k[1]]
            elif k[0] == 'b':
                zi = z[k[1]]
                val += v * (zi * (zi - 1) // 2)
            elif k[0] == 'c':
                val += v * z[k[1]] * z[k[2]]
        return val
    ptsA = list(itertools.product(*[rng_by_var[i] for i in A]))
    ptsB = list(itertools.product(*[rng_by_var[i] for i in B]))
    Bpos = {v: i for i, v in enumerate(B)}
    Apos = {v: i for i, v in enumerate(A)}
    def embed_A(pa):
        z = [0] * s
        for idx, v in enumerate(A):
            z[v] = pa[idx]
        return z
    def embed_B(pb):
        z = [0] * s
        for idx, v in enumerate(B):
            z[v] = pb[idx]
        return z
    qA = [eval_q_blocks(embed_A(pa)) for pa in ptsA]
    qB = [eval_q_blocks(embed_B(pb)) for pb in ptsB]
    q0 = qib.get((), 0)
    wA = [F(1, 1 + sum(v * v for v in pa)) for pa in ptsA]
    wB = [F(1, 1 + sum(v * v for v in pb)) for pb in ptsB]
    def mpf(fr):
        return mp.mpf(fr.numerator) / fr.denominator
    def expphi(arg_frac):
        return mp.exp(2j * mp.pi * mp.mpf(arg_frac.numerator) / arg_frac.denominator)
    # direct
    direct = mp.mpc(0)
    for ia, pa in enumerate(ptsA):
        za = embed_A(pa)
        for ib, pb in enumerate(ptsB):
            zb = embed_B(pb)
            cross = sum(za[i] * Hb[Apos[i]][Bpos[j]] * zb[j]
                        for i in A for j in B)
            arg = F(qA[ia] + qB[ib] - q0 + cross, M)
            direct += mpf(wA[ia]) * mpf(wB[ib]) * expphi(arg)
    # image of the finite box (for grouping B points)
    box_map = {}
    for ib, pb in enumerate(ptsB):
        zb = embed_B(pb)
        v = tuple(sum(Hb[ii][col] * zb[B[col]] for col in range(len(B))) % M
                  for ii in range(len(A)))
        box_map.setdefault(v, []).append(ib)
    # full image of C mod M for exact interface enumeration cost
    full_img = None
    if M ** len(B) <= 100000:
        seen = set()
        for yres in itertools.product(range(M), repeat=len(B)):
            v = tuple(sum(Hb[ii][col] * yres[col] for col in range(len(B))) % M
                      for ii in range(len(A)))
            seen.add(v)
        full_img = sorted(seen)
    else:
        full_img = sorted(box_map)
    recon = mp.mpc(0)
    callsA = 0
    callsB = 0
    for v in full_img:
        sB = mp.mpc(0)
        callsB += 1
        for ib in box_map.get(v, []):
            sB += mpf(wB[ib]) * expphi(F(qB[ib] - q0, M))
        sA = mp.mpc(0)
        callsA += 1
        for ia, pa in enumerate(ptsA):
            lin = sum(v[ii] * pa[ii] for ii in range(len(A)))
            sA += mpf(wA[ia]) * expphi(F(qA[ia] + lin, M))
        recon += sA * sB
    err = abs(direct - recon)
    # CRT prime-power decomposition reconstruction test
    fac = factorize(M)
    primes = sorted(fac.items())
    crt_err = None
    crt_tuples = None
    prime_ifaces = {}
    if full_img is not None and M ** len(B) <= 100000:
        img_by_p = []
        ok_crt = True
        for p, e in primes:
            pe = p ** e
            if pe ** len(B) > 100000:
                ok_crt = False
                break
            seen_p = set()
            for yres in itertools.product(range(pe), repeat=len(B)):
                v = tuple(sum(Hb[ii][col] * yres[col] for col in range(len(B))) % pe
                          for ii in range(len(A)))
                seen_p.add(v)
            img_by_p.append((p, e, pe, sorted(seen_p)))
            prime_ifaces[pe] = len(seen_p)
        if ok_crt:
            prod = 1
            for pe, sz in prime_ifaces.items():
                prod *= sz
            if prod == idata['iface'] and prod <= 20000:
                # CRT lift of coordinatewise residues
                coeffs = {}
                for p, e, pe, _ in img_by_p:
                    other = M // pe
                    coeffs[pe] = pow(other % pe, -1, pe)
                recon_crt = mp.mpc(0)
                count = 0
                for tup in itertools.product(*[imgs for (_, _, _, imgs) in img_by_p]):
                    v = []
                    for ii in range(len(A)):
                        val = 0
                        for idx, (p, e, pe, _) in enumerate(img_by_p):
                            val += tup[idx][ii] * (M // pe) * coeffs[pe]
                        v.append(val % M)
                    v = tuple(v)
                    sB = mp.mpc(0)
                    for ib in box_map.get(v, []):
                        sB += mpf(wB[ib]) * expphi(F(qB[ib] - q0, M))
                    sA = mp.mpc(0)
                    for ia, pa in enumerate(ptsA):
                        lin = sum(v[ii] * pa[ii] for ii in range(len(A)))
                        sA += mpf(wA[ia]) * expphi(F(qA[ia] + lin, M))
                    recon_crt += sA * sB
                    count += 1
                crt_err = abs(direct - recon_crt)
                crt_tuples = count
    return {'M': M, 'rank_Hb': idata['rank'], 'snf': idata['snf'],
            'iface': idata['iface'], 'naive': idata['naive'],
            'ptsA': len(ptsA), 'ptsB': len(ptsB), 'direct_terms': len(ptsA) * len(ptsB),
            'component_calls': callsA + callsB, 'maxerr': err, 'direct_abs': abs(direct),
            'crt_err': crt_err, 'crt_tuples': crt_tuples,
            'prime_ifaces': prime_ifaces, 'full_img': len(full_img)}

def part_b():
    hdr("PART B. Genuine Section 8 digit-substituted phases: Hessians and ranks")
    import mpmath as mp
    mp.mp.dps = 60

    sub("B1. Example 6.2 shell identity and 2-coordinate digit phase P=T_y1+T_y2")
    ex = verify_example62_shell()
    print(f"  Example 6.2 (A=2,B=5,h=2): counts match={ex['ok_counts']}, "
          f"c=(1,-15,1/3) identity all 25 labels={ex['ok_identity']}, "
          f"minimal c=(1,1) identity={ex['ok_minimal_c0c2']}")
    for mlev in (1, 2):
        g = build_example62_digit_phase(mlev)
        Q = g['P'].scale(F(1, 4))  # ell=5 -> denominator M=ell-1=4
        print(f"\n  Example 6.2 digit phase, m={mlev} levels, B=5,A=2, ell=5, Q=P/4:")
        r_lev = block_report(Q, g['blocks_level'], f"Ex62 m={mlev} by digit level", M_nominal=4)
        r_coord = block_report(Q, g['blocks_coord'], f"Ex62 m={mlev} by coordinate (quotient) factor", M_nominal=4)
        # Gaussian shell part: P_f=2, m_low=H_2=66 ; G = P_f sum J_j/(m_j+1)
        P_f = F(2)
        G = Poly(g['s'], {})
        for J in g['J_levels']:
            G = G.add(J, P_f / (66 + 1))
        G = G.add(g['J_top'], P_f / (66 + 1))
        Mg, qg, Hg = phase_to_integer_hessian(G)
        # check cross blocks of G by level and coord
        def cross_ranks(H, blocks):
            names = list(blocks)
            out = {}
            for a in range(len(names)):
                for b in range(a + 1, len(names)):
                    Hb = block_matrix(H, blocks[names[a]], blocks[names[b]])
                    out[f"{names[a]}|{names[b]}"] = rank_frac([[F(x) for x in r] for r in Hb])
            return out
        print(f"    Gaussian G=P_f*sum J_level/(H+1), H=66, P_f=2: integer clear M={Mg}, "
              f"cross ranks by level={cross_ranks(Hg, g['blocks_level'])}, "
              f"by coord={cross_ranks(Hg, g['blocks_coord'])}")
        # frequency tuple counts for ell=5, h_tables=3, m_low=66, m_top=66
        L_low = 8 * 3 * (66 + 1)
        L_top = 8 * 3 * (66 + 1)
        Nf = 4 * L_low * L_low * L_top
        print(f"    table-period frequency tuples (ell-1)*(L0'*L1'*Ltop') = 4*{L_low}^2*{L_top} = {Nf}")
        if mlev == 2:
            # reconstruction test across level0|level1? include top with level? partition
            # blocksA=level0 [0,1,5,6], blocksB=rest? Use partition level0 (4 vars) vs
            # remaining 6 vars (level1 4 + top 2); box 0/1 -> 16*64=1024 direct
            rng = [range(0, 2)] * g['s']
            A = g['blocks_level']['level0']
            B = sorted(set(range(g['s'])) - set(A))
            rec = finite_reconstruction_bipartition(Q, A, B, rng,
                                                    "Ex62 m=2 level0 vs rest")
            print(f"    reconstruction test level0|rest on box {{0,1}}^10: M={rec['M']}, "
                  f"rank={rec['rank_Hb']}, SNF={rec['snf']}, exact_iface={rec['iface']} "
                  f"(naive {rec['naive']}), full_image={rec['full_img']}, "
                  f"direct_pts={rec['direct_terms']}, "
                  f"component_calls={rec['component_calls']}, maxerr={mp.nstr(rec['maxerr'],5)}")
            if rec['crt_err'] is not None:
                print(f"    CRT prime-power reconstruction: per-prime image sizes="
                      f"{rec['prime_ifaces']}, product_tuples={rec['crt_tuples']}, "
                      f"maxerr={mp.nstr(rec['crt_err'],5)}")

    sub("B2. F1 ordinary theta digit family (c10_gaussian_involution_toy.py F1)")
    f1 = build_F1()
    Q1 = f1['E'].scale(F(1, 4))
    r1 = block_report(Q1, f1['blocks_level'], "F1 E_theta/4 by digit level", M_nominal=4)
    # F1 Gaussian
    G1 = f1['J0'].add(f1['J1'].scale(F(2, 3)))  # P_f=2: 2/2 and 2/3
    M1g, q1g, H1g = phase_to_integer_hessian(G1)
    Hb = block_matrix(H1g, [0, 1], [2])
    print(f"  F1 Gaussian (P_f=2, m0=1,m1=2): cross rank level0|top="
          f"{rank_frac([[F(x) for x in r] for r in Hb])}, "
          f"table periods L0'=32,L1'=48, M_ell={4}, N_f=4*32*48={4*32*48}")

    sub("B3. F2 first-difference quotient digit family (c10 toy F2, s=8)")
    f2 = build_F2()
    Q2 = f2['E'].scale(F(1, 4))
    r2a = block_report(Q2, f2['blocks_level'], "F2 E_theta/4 by digit level", M_nominal=4)
    r2b = block_report(Q2, f2['blocks_lw'], "F2 E_theta/4 by l-side vs w-side", M_nominal=4)
    G2 = f2['J0'].scale(F(2, 3)).add(f2['J1'], 1).add(f2['J2'], 2)
    M2g, q2g, H2g = phase_to_integer_hessian(G2)
    def cross_ranks2(H, blocks):
        names = list(blocks); out = {}
        for a in range(len(names)):
            for b in range(a + 1, len(names)):
                Hb = block_matrix(H, blocks[names[a]], blocks[names[b]])
                out[f"{names[a]}|{names[b]}"] = rank_frac([[F(x) for x in r] for r in Hb])
        return out
    print(f"  F2 Gaussian G=(2/3)J0+J1+2J2, integer clear M={M2g}: "
          f"cross ranks by level={cross_ranks2(H2g, f2['blocks_level'])}, "
          f"by l/w={cross_ranks2(H2g, f2['blocks_lw'])}")
    print(f"  F2 table periods L'=(72,48,24) (h_tables=3,m=2,1,0) and ell-1=4 => "
          f"N_f=4*72*48*24={4*72*48*24}; interval k=w-3l couples l-side and w-side.")
    # Pointwise check interval k values on a small grid: it is not separable in l,w
    print(f"  F2 interval form k = w - 3 l; quadratic phase E_theta depends only on l,")
    print(f"    so phase Hessian l/w cross rank=0, yet interval k>=0 and shared")
    print(f"    table frequencies keep N_f={4*72*48*24} and couple the sides.")

    sub("B4. Genuine last-difference quotient phase(s) with shared sphere digits")
    for mode in ('generic',):
        for t in (1, 2, 3):
            qd = build_quotient_phase(t_factors=t, k0=3, cols=3, M_nom=12,
                                      weights_mode=mode)
            r_rest = block_report(qd['Q'], qd['blocks_rest'],
                                  f"quotient t={t} ({mode}) factors|sphere", M_nominal=12)
            r_lev = block_report(qd['Q'], qd['blocks_level'],
                                 f"quotient t={t} ({mode}) by digit level", M_nominal=12)
            # Also individual factor|sphere pairwise block data
            if t >= 2:
                r_ind = block_report(qd['Q'], qd['blocks_factor'],
                                     f"quotient t={t} ({mode}) individual factors|sphere",
                                     M_nominal=12)
                pw = []
                for na, nb, rk, idt in r_ind['pairs']:
                    if na == 'sphere' or nb == 'sphere':
                        pw.append(f"{na}|{nb}: rank={rk}, iface={idt['iface']}, SNF={idt['snf']}")
                    else:
                        pw.append(f"{na}|{nb}: rank={rk}")
                print("    individual pairwise block data: " + "; ".join(pw))
    # decoupled and unit rank1 controls
    for mode in ('decoupled', 'unit'):
        qd = build_quotient_phase(t_factors=3, k0=3, cols=3, M_nom=12,
                                  weights_mode=mode)
        r_rest = block_report(qd['Q'], qd['blocks_rest'],
                              f"quotient t=3 CONTROL {mode} factors|sphere", M_nominal=12)
        r_lev = block_report(qd['Q'], qd['blocks_level'],
                             f"quotient t=3 CONTROL {mode} by digit level", M_nominal=12)

    sub("B5. Exact finite-sum reconstruction on genuine quotient phase (t=1, box {0,1}^11)")
    qd1 = build_quotient_phase(t_factors=1, k0=2, cols=2, M_nom=12, weights_mode='generic')
    # s = 9 + 2 = 11 ; blocks factors (9 vars) vs sphere (2 vars)
    rng = [range(0, 2)] * qd1['s']
    rec = finite_reconstruction_bipartition(qd1['Q'], qd1['blocks_rest']['factors'],
                                            qd1['blocks_rest']['sphere'], rng,
                                            "quotient t=1 generic reconstruction")
    print(f"  genuine quotient Q=P/12, t=1,k0=2,cols=2,vars=11, box {{0,1}}^11:")
    print(f"    M={rec['M']}, cross rank={rec['rank_Hb']}, SNF={rec['snf']}, "
          f"exact_iface={rec['iface']} (naive M^r={rec['naive']}), "
          f"full_image={rec['full_img']}, direct_pts={rec['direct_terms']}, "
          f"component_calls={rec['component_calls']}, maxerr={mp.nstr(rec['maxerr'],5)}, "
          f"|direct|={mp.nstr(rec['direct_abs'],6)}")
    if rec['crt_err'] is not None:
        print(f"    CRT prime-power reconstruction: per-prime image sizes="
              f"{rec['prime_ifaces']}, product_tuples={rec['crt_tuples']}, "
              f"maxerr={mp.nstr(rec['crt_err'],5)}")
    # Also report CRT reconstruction for the Ex62 m=2 test was printed above separately
    # CRT prime factors check for this interface:
    idata = interface_data(block_matrix(rec_hess(qd1), qd1['blocks_rest']['factors'],
                                        qd1['blocks_rest']['sphere']), rec['M'])
    print(f"    per-prime-power interface factors: " + ", ".join(
        f"p={p}^{d['e']}: vals={d['vals']} c_p={d['c']} iface={d['iface']} "
        f"rankFp={d['rank_mod_p_raw']}" for p, d in idata['per_prime'].items()))

def rec_hess(qd):
    M, qib, H = phase_to_integer_hessian(qd['Q'])
    return H

# ===========================================================================
# PART C: Section 9 interval scale systems, Fourier windows, Gaussian terms
# ===========================================================================

def build_window_phase_A2(P=4, bmass=2, eps_num=2):
    """Codex9 A2 interval system s=1: G=z^2/10, Q=z^2/20,
    p1=z on [0,4), p2=2z on [-1,3).
    Build the eq(9.9) short-box quadratic phase for one coarse leaf, X=x."""
    s = 1 + 2 + 2  # z, j1,j2,k1,k2
    z = lin_poly(s, 0, 1)
    Q0 = z.scale(1)
    Q0 = mul_aff(z, z).scale(F(1, 20))
    d = 2
    R = P + bmass + 20 * d + 32
    D = 8 * R
    J = D * R
    # B2 = 2^b * (8J)^d ; l1 = 8*(P + ceil(log2 B2) + 32)
    B2 = (1 << bmass) * ((8 * J) ** d)
    log2B2 = B2.bit_length() - 1
    if (1 << log2B2) < B2:
        log2B2 += 1
    l1 = 8 * (P + log2B2 + 32)
    A1 = 64 * J + 4 * l1
    Pprime = A1  # j=0 node
    # leaves: coarse sigma=L, endpoint beta=a-1/2
    intervals = [([1], 0, 4), ([2], -1, 4)]  # p=bvec.z+dconst; [a,a+L)
    # x_i(z) = (p_i(z)-beta)/sigma = alpha_i z + gamma_i
    alphas = []
    gammas = []
    for bvec, a0, L in intervals:
        beta = F(a0) - F(1, 2)
        sigma = F(L)
        alphas.append(F(bvec[0], 1) / sigma)
        gammas.append(-beta / sigma)
    # variables: z=0, j1=1,j2=2, k1=3,k2=4
    Q = Q0
    for i in range(d):
        jvar = 1 + i
        kvar = 1 + d + i
        # X_i = x_i = alpha_i z + gamma_i
        Xi = add_polys(lin_poly(s, 0, alphas[i]), const_poly(s, gammas[i]))
        jaff = lin_poly(s, jvar, 2, const=1)  # (2j+1)
        Q = Q.add(mul_aff(jaff, Xi), F(1, 2 * D))
        kaff = lin_poly(s, kvar, 1)
        Q = Q.add(mul_aff(jaff, kaff), F(1, 2 * Pprime))
    blocks = {'z': [0], 'j': [1, 2], 'k': [3, 4]}
    # Gaussian leaf G_leaf=G + eps * sum x_i^2 with eps=eps_num
    G = sq_poly(s, 0, F(1, 10))
    for i in range(d):
        Xi = add_polys(lin_poly(s, 0, alphas[i]), const_poly(s, gammas[i]))
        G = G.add(mul_aff(Xi, Xi), F(eps_num))
    return {'s': s, 'Q': Q, 'blocks': blocks, 'G': G, 'R': R, 'D': D,
            'J': J, 'l1': l1, 'A1': A1, 'Pprime': Pprime, 'P': P, 'b': bmass,
            'alphas': alphas, 'gammas': gammas}

def build_window_phase_A3(P=4, bmass=2, d=4, eps_num=2):
    """Codex9 A3 interval system s=2: G=4(z1^2+z2^2), intervals [-4,4) on
    p=(z1,z2,z1+z2,z1-z2).  Build eq(9.9) phase with coarse leaves X=x."""
    s = 2 + d + d
    z1 = lin_poly(s, 0, 1)
    z2 = lin_poly(s, 1, 1)
    Q = Poly(s, {})
    R = P + bmass + 20 * d + 32
    D = 8 * R
    J = D * R
    B2 = (1 << bmass) * ((8 * J) ** d)
    log2B2 = B2.bit_length() - 1
    if (1 << log2B2) < B2:
        log2B2 += 1
    l1 = 8 * (P + log2B2 + 32)
    A1 = 64 * J + 4 * l1
    Pprime = A1
    bvecs = [[1, 0], [0, 1], [1, 1], [1, -1]]
    a0, L = -4, 8
    beta = F(a0) - F(1, 2)
    alphas = []
    for i in range(d):
        sigma = F(L) if i != 3 else F(L, 2)  # asymmetric p4 scale to make G_cross nonzero
        alpha = [F(c, 1) / sigma for c in bvecs[i]]
        gamma = -beta / sigma
        alphas.append((alpha, gamma))
        Xi = add_polys(lin_poly(s, 0, alpha[0]), lin_poly(s, 1, alpha[1]),
                       const_poly(s, gamma))
        jvar = 2 + i
        kvar = 2 + d + i
        jaff = lin_poly(s, jvar, 2, const=1)
        Q = Q.add(mul_aff(jaff, Xi), F(1, 2 * D))
        kaff = lin_poly(s, kvar, 1)
        Q = Q.add(mul_aff(jaff, kaff), F(1, 2 * Pprime))
    blocks = {'z': [0, 1], 'j': list(range(2, 2 + d)), 'k': list(range(2 + d, 2 + 2 * d))}
    G = Poly(s, {})
    G = G.add(sq_poly(s, 0, 4)).add(sq_poly(s, 1, 4))
    for alpha, gamma in alphas:
        Xi = add_polys(lin_poly(s, 0, alpha[0]), lin_poly(s, 1, alpha[1]),
                       const_poly(s, gamma))
        G = G.add(mul_aff(Xi, Xi), F(eps_num))
    return {'s': s, 'Q': Q, 'blocks': blocks, 'G': G, 'R': R, 'D': D, 'J': J,
            'l1': l1, 'A1': A1, 'Pprime': Pprime, 'P': P, 'b': bmass,
            'alphas': alphas, 'd': d}

def gaussian_cross_rank_only(G, blocks):
    """Exact rational Hessian cross ranks of real quadratic G (not a phase)."""
    s = G.s
    # Hessian of G via monomial coefficients: G=sum a z_i^2 + b z_i z_j
    H = [[F(0)] * s for _ in range(s)]
    for k, v in G.t.items():
        if len(k) == 2:
            i, j = k
            if i == j:
                H[i][i] += 2 * v
            else:
                H[i][j] += v
                H[j][i] += v
    names = list(blocks)
    out = {}
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            Hb = block_matrix(H, blocks[names[a]], blocks[names[b]])
            out[f"{names[a]}|{names[b]}"] = rank_frac(Hb)
    return out, H

def part_c():
    hdr("PART C. Section 9 interval-scale / window phases and continuous Gaussian")
    import mpmath as mp
    mp.mp.dps = 60

    sub("C1. Codex9 A2 interval system (s=1,d=2), eq(9.9) phase and leaf Gaussian")
    a2 = build_window_phase_A2(P=4, bmass=2)
    print(f"  parameters: P={a2['P']}, b={a2['b']}, d=2 => R={a2['R']}, D={a2['D']}, "
          f"J={a2['J']}, l1={a2['l1']}, P'={a2['Pprime']}")
    rA2 = block_report(a2['Q'], a2['blocks'], "A2 window phase by z|j|k", M_nominal=None)
    # C2 will print factors/interface details; here Gaussian
    gr, Hg = gaussian_cross_rank_only(a2['G'], a2['blocks'])
    print(f"  A2 leaf Gaussian G_leaf cross ranks by z|j|k={gr} (G has z-only quadratic; j,k absent)")
    print(f"  Note: phase denominators include 20, 2D={2*a2['D']}, 2P'={2*a2['Pprime']}.")

    sub("C2. Codex9 A3 interval system (s=2,d=4), eq(9.9) phase and Gaussian cross terms")
    a3 = build_window_phase_A3(P=4, bmass=2, d=4)
    print(f"  parameters: P={a3['P']}, b={a3['b']}, d=4 => R={a3['R']}, D={a3['D']}, "
          f"J={a3['J']}, l1={a3['l1']}, P'={a3['Pprime']}")
    rA3 = block_report(a3['Q'], a3['blocks'], "A3 window phase by z|j|k", M_nominal=None)
    gr3, H3 = gaussian_cross_rank_only(a3['G'], {'z1': [0], 'z2': [1], 'j': a3['blocks']['j'], 'k': a3['blocks']['k']})
    print(f"  A3 leaf Gaussian (asymmetric scales, p4 fine scale) cross ranks by z1|z2|j|k={gr3}")
    # off-diagonal z1-z2 value
    det2 = H3[0][0] * H3[1][1] - H3[0][1] * H3[1][0]
    print(f"    G_leaf z-Hessian=[[{H3[0][0]}, {H3[0][1]}], [{H3[1][0]}, {H3[1][1]}]], "
          f"det={det2}>0 and diagonal entries>0 -> positive definite: "
          f"{det2 > 0 and H3[0][0] > 0}")
    print(f"    z1-z2 entry = {H3[0][1]} (nonzero continuous Gaussian cross term)")
    # symmetric-scale control: all sigma=L
    Gsym = Poly(a3['s'], {})
    Gsym = Gsym.add(sq_poly(a3['s'], 0, 4)).add(sq_poly(a3['s'], 1, 4))
    bvecs = [[1, 0], [0, 1], [1, 1], [1, -1]]
    beta = F(-4) - F(1, 2)
    for bv in bvecs:
        alpha = [F(c, 8) for c in bv]
        gamma = -beta / 8
        Xi = add_polys(lin_poly(a3['s'], 0, alpha[0]), lin_poly(a3['s'], 1, alpha[1]),
                       const_poly(a3['s'], gamma))
        Gsym = Gsym.add(mul_aff(Xi, Xi), 2)
    grsym, Hsym = gaussian_cross_rank_only(Gsym, {'z1': [0], 'z2': [1]})
    print(f"  A3 all-coarse similar-symmetric control: z1|z2 Hessian rank={grsym}, "
          f"z1-z2 entry={Hsym[0][1]} (cancellation of Gaussian cross term; intervals still couple)")

    sub("C3. Synthetic dense interval Gaussian controls vs decoupled control (s=4,d=6)")
    # genuine-style dense affine intervals mixing two 2-coordinate blocks
    s = 4
    bvecs = [
        ([1, 2, -1, 1], 3), ([2, -1, 1, 2], 5), ([1, 0, 2, -1], 7),
        ([0, 1, -1, 3], 11), ([3, 1, 1, -2], 2), ([1, -2, 2, 1], 4),
    ]
    G = Poly(s, {})
    for i in range(s):
        G = G.add(sq_poly(s, i, 1))
    for bv, sig in bvecs:
        Xi = const_poly(s, F(1, 2))
        for i in range(s):
            Xi = Xi.add(lin_poly(s, i, F(bv[i], sig)))
        G = G.add(mul_aff(Xi, Xi), 2)
    gr, H = gaussian_cross_rank_only(G, {'blockA': [0, 1], 'blockB': [2, 3]})
    Hb = block_matrix(H, [0, 1], [2, 3])
    print(f"  synthetic dense interval system s=4,d=6: blockA(2)|blockB(2) cross rank={gr['blockA|blockB']}, "
          f"SNF={smith_diag([[x.numerator * 2520 // x.denominator for x in row] for row in Hb])} (cleared by 2520)")
    # decoupled control: intervals only inside each block
    Gdec = Poly(s, {})
    for i in range(s):
        Gdec = Gdec.add(sq_poly(s, i, 1))
    for bv, sig in [([1, 2, 0, 0], 3), ([0, 1, 0, 0], 5), ([0, 0, 1, -1], 7), ([0, 0, 2, 1], 11)]:
        Xi = const_poly(s, F(1, 2))
        for i in range(s):
            if bv[i]:
                Xi = Xi.add(lin_poly(s, i, F(bv[i], sig)))
        Gdec = Gdec.add(mul_aff(Xi, Xi), 2)
    grd, _ = gaussian_cross_rank_only(Gdec, {'blockA': [0, 1], 'blockB': [2, 3]})
    print(f"  artificial decoupled interval control: blockA|blockB cross rank={grd['blockA|blockB']}")

    sub("C4. Continuous Gaussian kernel is not finite-character decouplable")
    # Kernel K(x,y)=exp(-pi*a*x*y) on N x N grid; strict total positivity => rank N.
    N = 5
    for a in (F(1, 10), F(1)):
        mat = mp.matrix(N, N)
        for x in range(N):
            for y in range(N):
                mat[x, y] = mp.exp(-mp.pi * mp.mpf(a.numerator) / a.denominator * x * y)
        # singular values via rank numerical threshold
        sv = mp.svd_r(mat, compute_uv=False)
        rank_num = sum(1 for v in sv if abs(v) > mp.mpf('1e-40'))
        print(f"  kernel exp(-pi*{a}*x*y) on {{0..{N-1}}}^2: singular values nonzero (tol 1e-40) "
              f"rank={rank_num}/{N}; smallest |sv|={mp.nstr(min(abs(v) for v in sv),5)}")
    print("  e^{-pi a xy} is not periodic: no exact finite modulus M expansion exists;")
    print("  real Gaussian cross terms require exact rational Schur/complete-square or")
    print("  certified interval treatment (as in codex9 pruning / Appendix A routine).")

def part_d():
    hdr("PART D. Cost accounting and stopping rule")
    # Summarize key genuine vs control facts by recomputing summaries quickly
    qd = build_quotient_phase(t_factors=3, k0=3, cols=3, M_nom=12, weights_mode='generic')
    # interface for factors|sphere
    Hb = None
    M, qib, H = phase_to_integer_hessian(qd['Q'])
    A = qd['blocks_rest']['factors']; B = qd['blocks_rest']['sphere']
    Hb = block_matrix(H, A, B)
    idata = interface_data(Hb, M)
    print("  Cost components charged in this study:")
    print("    - exact finite-character interface enumeration: |im(C mod M)| <= M^r,")
    print("      where r=rank_Q cross block; per prime power p^e contribution p^{sum(e-v_p(d_i))}")
    print("    - CRT factorization/combine, interface phases, memory O(interface),")
    print("      repeated component calls (one per interface slot unless cached), reconstruction.")
    print("    - for a mixed product A*B spanning both sides, two characters are needed")
    print("      (cost M^2 per product), so mixing does not reduce the character cost.")
    # measured toy factorization/CRT costs
    sub("D1. Measured factorization and memory/call charges on toy denominators")
    for Mlab, Mval in [("genuine quotient/Example6.2", 12), ("A2 window", 243160320),
                       ("A3 window", 57062912), ("F2 table-related", 331776)]:
        t_start = time.time()
        # trial division count
        n = Mval
        divs = 0
        d = 2
        fac = {}
        while d * d <= n:
            while n % d == 0:
                fac[d] = fac.get(d, 0) + 1
                n //= d
            divs += 1
            d = 3 if d == 2 else d + 2
        if n > 1:
            fac[n] = fac.get(n, 0) + 1
        tf = time.time() - t_start
        print(f"  {Mlab}: M={Mval} (bits={Mval.bit_length()}, factor={fmt_fac(fac)}), "
              f"trial divisions={divs}, factor time={tf:.5f}s, #prime powers={len(fac)}")
    print("    Interface enumeration counts: B5 reconstruction 12 slots (24 component calls,")
    print("      box direct 2048 terms); Ex62 m=2 16 slots (32 calls, box direct 1024 terms);")
    print("      A2 window z|j iface=2496, j|k iface=9,718,432,153,600; A3 larger (see Part C).")
    print("    Memory per slot O(#variables^2) for one component table; if all component")
    print("      sums are stored for reconstruction, O(interface) values (not done in direct")
    print("      tests beyond small boxes).")
    print("    Reconstruction: O(interface * components) multiply-adds; interface phases")
    print("      require O(interface * block_size) character exponent computations or caching.")
    print("\n  Genuine vs control interface summary:")
    print(f"    quotient t=1,2,3 (M_nom=12): cross rank grows 1,2,3; M^r = 12,144,1728;")
    print(f"      exact_iface at t=3 generic = {idata['iface']} (SNF {idata['snf']})")
    print(f"    Example 6.2 digit phase P/4 (m=2): by level rank2 -> M^2=16 (per adjacent pair);")
    print(f"      by coordinate factor rank0, but shared shell table frequencies N_f huge")
    print(f"      (4*1608^3 with H=66, or 4*72^3=1,492,992 with minimal H=2).")
    print(f"    F2 first-difference: phase rank 0 on l-side|w-side, rank1 on level0|top;")
    print(f"      table frequency tuples N_f=331,776; interval k=w-3l still couples l,w.")
    print(f"    A3 window phase s=2,d=4: cross ranks z|j=2, j|k=4, z|k=0; M has factors")
    print(f"      from 20, 2D, 2P' and M^r is enormous (exact SNF/interface printed above).")
    print("\n  Stopping-rule check:")
    print("    (1) Genuine digit/factor coupling ranks are NOT uniformly small: for the")
    print("        last-difference quotient family with shared sphere digits, rank factors|sphere")
    print("        grows linearly with the number of quotient factors t (t=1,2,3 tested);")
    print("        by digit level ranks grow with t and levels.  Thus M^r grows as M^t with")
    print("        t scaling with the paper's d, while the toy auxiliary prime denominator is")
    print("        already M=12; in Zhang's actual CRT recovery M=ell-1 has bit length Omega(sqrt n)")
    print("        from U_Z/lifting bounds, so M^r restores/exceeds the saved interval/scale")
    print("        product for r growing with d.")
    print("    (2) The low-rank cases (Example 6.2 by quotient coordinate, F2 l|w phase,")
    print("        decoupled controls) do NOT give a cheap full-sum decoupling: shared")
    print("        shell/slope table weights and frequency tuples couple components, and")
    print("        intervals couple digit levels/sides; N_f or interval scale product survives.")
    print("    (3) Real Gaussian interval cross terms are continuous, non-periodic and")
    print("        cannot be finite-character decoupled; synthetic dense intervals give")
    print("        full cross rank (2 for 2x2 blocks, rank min(s,d) generally).")
    # Illustrative parameter table using the paper's own parameter rule (not a new theorem)
    sub("D2. Illustrative comparison at n=256 using the paper's parameter rule")
    n_bits = 256
    a_par = math.isqrt(n_bits)
    if a_par * a_par < n_bits:
        a_par += 1
    log2n = math.log2(n_bits)
    d_par = math.ceil(math.sqrt(12 * n_bits / math.ceil(log2n)))
    g_par = math.ceil(a_par / d_par)
    A_rad = 1 << math.ceil(n_bits / (2 * a_par))
    B_rad = A_rad * A_rad + 1
    Xn = math.sqrt(n_bits * log2n)
    saved_bits = d_par * math.log2(Xn)  # log2 of interval-scale product ~ X_n^d
    # lower estimate log2 M ~ 2 sqrt(n)+log2 n from W>=3B^2 and CRT product > U_Z
    log2M_est = 2 * math.sqrt(n_bits) + log2n + 2
    iface_bits = d_par * log2M_est
    print(f"  n={n_bits}: a={a_par}, d={d_par}, g={g_par}, B={B_rad} (log2 B={math.log2(B_rad):.3f}), "
          f"X_n={Xn:.3f}")
    print(f"  saved interval-scale log2 N_G ~ d*log2(X_n) = {saved_bits:.1f} bits")
    print(f"  illustrative log2 M ~ 2sqrt(n)+log2 n+O(1) = {log2M_est:.1f} bits")
    print(f"  if r grows like d (tested rank growth t=1,2,3 for quotient factors): "
          f"log2 M^r ~ {iface_bits:.1f} bits >> saved {saved_bits:.1f} bits")
    print(f"  if r are bounded constant (artificial low-rank controls only), "
          f"log2 M^r would be ~{log2M_est:.1f}*r bits (subdominant for small r).")
    print("    (Illustration only; the exact rank growth beyond t=3 is not proved here,")
    print("    and no new asymptotic/ECDLP claim is made.)")
    print("    VERDICT: STOP for genuine families; no exact low-rank cross-block")
    print("    decoupling with cheap interface reduces interval/dimension cost. Artificial")
    print("    decoupled controls (r=0) and rank1 controls pass identities only because")
    print("    their phase is built decoupled; they do not model genuine shared sphere,")
    print("    shell-table or interval coupling. No O(n^(1/3))/ECDLP claim is made.")

# ===========================================================================
# main
# ===========================================================================

def main():
    print("c11_coupling_phase_toy.py -- C11-15 exact coupling-phase decomposition")
    print("All rank/SNF/algebra claims exact; finite sums with mpmath (60 dps).")
    print("No ECDLP or O(n^(1/3)) claim.")
    part_a()
    part_b()
    part_c()
    part_d()
    print("\nRuntime = %.3f s" % elapsed())

if __name__ == "__main__":
    main()
