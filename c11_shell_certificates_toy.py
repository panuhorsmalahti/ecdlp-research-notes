#!/usr/bin/env python3
"""
c11_shell_certificates_toy.py

C11-09: polynomial identity certificates for Zhang Lemma 6.1 shell weights.

Contents:
  1. Exact fixture systems for B=5,17 (A=2,4), h=1,2,3 (paper cutoffs and
     B=17,h=3 minimal cutoff H=31), exact weights from C10-6/C9-3 fixtures
     (recomputed by orbit HNF, plus the published Example 6.2 vector).
  2. Deterministic verification methods:
       - exact enumeration of all B^h ordered residue tuples (via exact
         orbit-row products and exact tuple multiplicities);
       - compressed product-span pair verification over F_P (Lemma 6.1);
       - randomized single-family polarization tests (p>h) and block
         (multi-linear) polarization tests over F_P and small extension
         fields F_{p^k}.
  3. Single-coefficient perturbations, sign errors, wrong-support and
     partial-match malicious weights, detection counts and empirical rates.
  4. Small-characteristic negative controls for naive polarization
     (p<=h) and positive controls (p>h), including an exact polynomial
     coefficient/Lucas check of which multinomials survive in F_p.
  5. Cost / memory accounting (measured toy counts and B=65537 estimates).

All arithmetic is exact integer, rational, finite-field, or Kronecker-packed
exact convolution.  Standard library only; deterministic seeds; no existing
file is modified.  No O(n^(1/3)), practical-ECDLP, or leading-constant claim
is made.
"""

import sys
import time
import math
import random
import itertools
from fractions import Fraction
from collections import Counter

START = time.time()
PASS = 0
FAIL = 0


def check(cond, msg=""):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print("  [FAIL]", msg, flush=True)
    return bool(cond)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)


def sub(title):
    print("\n--- " + title + " ---", flush=True)


# ============================================================================
# 0. Exact polynomial multiplication via Kronecker substitution
# ============================================================================

def _pack_slots(slots, nbytes):
    buf = bytearray(len(slots) * nbytes)
    for i, a in enumerate(slots):
        if a:
            buf[i * nbytes:(i + 1) * nbytes] = int(a).to_bytes(nbytes, "little")
    return int.from_bytes(buf, "little")


def _unpack_slots(value, nslots, nbytes, total_slots=None):
    if total_slots is None:
        total_slots = nslots
    data = value.to_bytes((total_slots + 1) * nbytes, "little")
    out = [0] * nslots
    for i in range(nslots):
        out[i] = int.from_bytes(data[i * nbytes:(i + 1) * nbytes], "little")
    return out


def poly_mul_exact_int(A, B, limit):
    """Exact nonnegative-integer polynomial product truncated to < limit."""
    la, lb = len(A), len(B)
    n = min(la + lb - 1, limit)
    if n <= 0:
        return []
    ma = max(A) if A else 0
    mb = max(B) if B else 0
    C = min(la, lb) * ma * mb
    nbytes = max(1, (C.bit_length() + 7) // 8)
    while (1 << (8 * nbytes)) <= C:
        nbytes += 1
    ia = _pack_slots(A, nbytes)
    ib = _pack_slots(B, nbytes)
    prod = ia * ib
    return _unpack_slots(prod, n, nbytes, la + lb - 1)


def poly_mul_mod_prime(A, B, p, limit):
    """Polynomial product modulo prime p, coefficients in [0,p), truncated."""
    la, lb = len(A), len(B)
    n = min(la + lb - 1, limit)
    if n <= 0:
        return []
    C = min(la, lb) * (p - 1) * (p - 1)
    nbytes = max(1, (C.bit_length() + 7) // 8)
    while (1 << (8 * nbytes)) <= C:
        nbytes += 1
    ia = _pack_slots(A, nbytes)
    ib = _pack_slots(B, nbytes)
    prod = ia * ib
    raw = _unpack_slots(prod, n, nbytes, la + lb - 1)
    return [x % p for x in raw]


# ============================================================================
# 1. Shell matrices, orbit compression, exact HNF
# ============================================================================

def one_coord_shells(A, H):
    """P[r][j] = #{(v,w): v+A w = r mod B, v^2+w^2 = j}, 0<=j<=H."""
    B = A * A + 1
    P = [[0] * (H + 1) for _ in range(B)]
    R = math.isqrt(H)
    scan = 0
    for v in range(-R, R + 1):
        vv = v * v
        for w in range(-R, R + 1):
            scan += 1
            j = vv + w * w
            if j <= H:
                P[(v + A * w) % B][j] += 1
    return B, P, scan


def orbit_types(A):
    B = A * A + 1
    seen = set()
    reps = []
    orbits = {}
    for z in range(B):
        if z in seen:
            continue
        orb = []
        x = z
        for _ in range(4):
            if x not in orb:
                orb.append(x)
            x = (A * x) % B
        seen.update(orb)
        for u in orb:
            orbits[u] = len(reps)
        reps.append(min(orb))
    return B, reps, orbits


def column_hnf_exact(rows):
    """Exact column Hermite basis with coefficient tracking (from C10-6)."""
    R = len(rows)
    N = len(rows[0])
    piv = []
    basis = []
    bcoef = []

    def egcd(a, b):
        old_r, r = a, b
        old_s, s = 1, 0
        old_t, t = 0, 1
        while r:
            q = old_r // r
            old_r, r = r, old_r - q * r
            old_s, s = s, old_s - q * s
            old_t, t = t, old_t - q * t
        if old_r < 0:
            old_r, old_s, old_t = -old_r, -old_s, -old_t
        return old_r, old_s, old_t

    for j in range(N):
        v = [int(rows[i][j]) for i in range(R)]
        c = [0] * N
        c[j] = 1
        inserted = False
        idx = 0
        while idx < len(piv):
            q = -1
            for r in range(R):
                if v[r] != 0:
                    q = r
                    break
            if q == -1:
                inserted = True
                break
            p = piv[idx]
            if q < p:
                if v[q] < 0:
                    v = [-x for x in v]
                    c = [-x for x in c]
                piv.insert(idx, q)
                basis.insert(idx, v)
                bcoef.insert(idx, c)
                inserted = True
                break
            if q > p:
                idx += 1
                continue
            h = basis[idx]
            a = h[p]
            b = v[p]
            g, s, t = egcd(a, b)
            bg = b // g
            ag = a // g
            hnew = [s * h[r] + t * v[r] for r in range(R)]
            vnew = [-bg * h[r] + ag * v[r] for r in range(R)]
            hc = bcoef[idx]
            for jj in range(N):
                hj = hc[jj]
                cj = c[jj]
                if hj or cj:
                    hc[jj] = s * hj + t * cj
                    c[jj] = -bg * hj + ag * cj
            basis[idx] = hnew
            v = vnew
            idx += 1
        if not inserted:
            q = -1
            for r in range(R):
                if v[r] != 0:
                    q = r
                    break
            if q != -1:
                if v[q] < 0:
                    v = [-x for x in v]
                    c = [-x for x in c]
                piv.append(q)
                basis.append(v)
                bcoef.append(c)
    return piv, basis, bcoef


def solve_hnf_coords(piv, basis, b):
    R = len(b)
    s = len(piv)
    A = [[Fraction(basis[j][piv[i]]) for j in range(s)] for i in range(s)]
    rhs = [Fraction(b[piv[i]]) for i in range(s)]
    for i in range(s):
        pos = None
        for r in range(i, s):
            if A[r][i] != 0:
                pos = r
                break
        if pos is None:
            raise ZeroDivisionError("singular pivot block")
        if pos != i:
            A[i], A[pos] = A[pos], A[i]
            rhs[i], rhs[pos] = rhs[pos], rhs[i]
        pv = A[i][i]
        for r in range(i + 1, s):
            if A[r][i] != 0:
                fac = A[r][i] / pv
                for c in range(i, s):
                    A[r][c] -= fac * A[i][c]
                rhs[r] -= fac * rhs[i]
    x = [Fraction(0)] * s
    for i in range(s - 1, -1, -1):
        val = rhs[i]
        for c in range(i + 1, s):
            val -= A[i][c] * x[c]
        x[i] = val / A[i][i]
    consistency = all(
        sum(Fraction(basis[j][r]) * x[j] for j in range(s)) == Fraction(b[r])
        for r in range(R)
    )
    return consistency, x


def hnf_sparse_weights(A, h, H, rows, multis):
    piv, basis, bcoef = column_hnf_exact(rows)
    ok, xcoord = solve_hnf_coords(piv, basis, [1] * len(rows))
    if not ok:
        raise RuntimeError("HNF inconsistent")
    all_int = all(x.denominator == 1 for x in xcoord)
    N = H + 1
    cdict = {}
    if all_int:
        xint = [x.numerator for x in xcoord]
        for j in range(N):
            val = sum(xint[i] * bcoef[i][j] for i in range(len(piv)))
            if val:
                cdict[j] = Fraction(val, 1)
    else:
        for j in range(N):
            val = sum(xcoord[i] * bcoef[i][j] for i in range(len(piv)))
            if val:
                cdict[j] = val
    return cdict, len(piv), all_int


# ============================================================================
# 2. Exact system builder (orbit rows, tuple multiplicities, product-span)
# ============================================================================

def build_system(A, h, H):
    t0 = time.time()
    B, reps, orbits = orbit_types(A)
    _, P, scan = one_coord_shells(A, H)
    nnz_total = sum(1 for b in range(B) for x in P[b] if x)
    m = len(reps)
    multis = list(itertools.combinations_with_replacement(range(m), h))
    rows = []
    mul_count = 0
    for ms in multis:
        poly = P[reps[ms[0]]][:]
        for t in ms[1:]:
            poly = poly_mul_exact_int(poly, P[reps[t]], H + 1)
            mul_count += 1
        if len(poly) < H + 1:
            poly = poly + [0] * (H + 1 - len(poly))
        rows.append(poly)
    multiset_index = {ms: i for i, ms in enumerate(multis)}
    # Exact enumeration of all B^h ordered tuples, collapsed by orbit multiset.
    tuple_row_counts = Counter()
    total_tuples = 0
    for tup in itertools.product(range(B), repeat=h):
        key = tuple(sorted(orbits[z] for z in tup))
        tuple_row_counts[multiset_index[key]] += 1
        total_tuples += 1
    t_rows = time.time() - t0
    return {
        "A": A, "B": B, "h": h, "H": H, "reps": reps, "orbits": orbits,
        "P": P, "multis": multis, "rows": rows, "nnz_total": nnz_total,
        "scan": scan, "tuple_row_counts": tuple_row_counts,
        "total_tuples": total_tuples, "row_mul_count": mul_count,
        "row_time": t_rows,
    }


def build_product_span(system, Pmod=1_000_000_007):
    t0 = time.time()
    B = system["B"]
    h = system["h"]
    H = system["H"]
    P0 = system["P"]
    Vmod = [[x % Pmod for x in P0[b]] for b in range(B)]
    L = H + 2
    basis = []  # list of (pivot, row_vector length L)
    stage_stats = []
    mul_count = 0

    def insert_vec(v):
        nonlocal basis
        for idx, (p, row) in enumerate(basis):
            fac = v[p]
            if fac:
                v = [(x - fac * y) % Pmod for x, y in zip(v, row)]
        # find first nonzero
        p = -1
        for i, x in enumerate(v):
            if x:
                p = i
                break
        if p == -1:
            return False
        inv = pow(v[p], Pmod - 2, Pmod)
        v = [(x * inv) % Pmod for x in v]
        inserted = False
        for idx, (q, _) in enumerate(basis):
            if p < q:
                basis.insert(idx, (p, v))
                inserted = True
                break
        if not inserted:
            basis.append((p, v))
        return True

    # Stage 0 pair (1, 1)
    v0 = [0] * L
    v0[0] = 1
    v0[H + 1] = 1
    basis.append((0, v0))
    for stage in range(1, h + 1):
        new_basis = []
        old_basis = basis
        basis = new_basis
        candidates = 0
        for p_old, row in old_basis:
            poly = row[:H + 1]
            cval = row[H + 1]
            for b in range(B):
                if stage == 1 and p_old == 0 and poly[0] == 1 and all(
                        x == 0 for x in poly[1:]):
                    W = Vmod[b][:]
                else:
                    W = poly_mul_mod_prime(poly, Vmod[b], Pmod, H + 1)
                    mul_count += 1
                if len(W) < H + 1:
                    W = W + [0] * (H + 1 - len(W))
                vec = W + [cval]
                insert_vec(vec)
                candidates += 1
        basis = new_basis
        stage_stats.append((stage, len(old_basis), candidates, len(basis)))
    basis_pairs = [(row[:H + 1], row[H + 1]) for _, row in basis]
    dt = time.time() - t0
    return basis_pairs, stage_stats, mul_count, dt


def check_product_span(basis_pairs, c_support_mod, Pmod):
    """c_support_mod: list of (j, c_j mod P). Returns (ok, nfail_basis)."""
    nfail = 0
    for poly, cval in basis_pairs:
        lhs = 0
        for j, cj in c_support_mod:
            if cj and poly[j]:
                lhs = (lhs + cj * poly[j]) % Pmod
        if lhs != cval % Pmod:
            nfail += 1
    return nfail == 0, nfail


# ============================================================================
# 3. Rational weights, cleared form, exact row evaluation, mod-p reduction
# ============================================================================

def cleared_form(cdict):
    """cdict {j: Fraction/int} -> (support list [(j,C_j)], common D>0)."""
    den = 1
    for val in cdict.values():
        fr = Fraction(val)
        den = den * fr.denominator // math.gcd(den, fr.denominator)
    supp = []
    for j in sorted(cdict):
        fr = Fraction(cdict[j])
        Cj = fr.numerator * (den // fr.denominator)
        if Cj:
            supp.append((j, int(Cj)))
    return supp, den


def supp_to_mod(supp, den, p):
    if den % p == 0:
        return None
    invd = pow(den % p, p - 2, p)
    out = []
    for j, Cj in supp:
        v = (Cj % p) * invd % p
        if v:
            out.append((j, v))
    return out


def eval_rows_exact(rows, supp):
    vals = []
    for row in rows:
        s = 0
        for j, Cj in supp:
            if Cj and row[j]:
                s += Cj * row[j]
        vals.append(s)
    return vals


def add_dicts(a, b):
    out = dict(a)
    for j, val in b.items():
        out[j] = Fraction(out.get(j, Fraction(0))) + Fraction(val)
        if out[j] == 0:
            del out[j]
    return out


def perturb_cdict(cdict, H, rows, kind):
    """Return (new_cdict, description) for a single-coefficient perturbation."""
    if kind == "sign":
        nz = [j for j in sorted(cdict) if cdict[j] != 0 and j > 0]
        if not nz:
            nz = [j for j in sorted(cdict) if cdict[j] != 0]
        j0 = nz[0]
        c = dict(cdict)
        c[j0] = -Fraction(c[j0])
        return c, f"sign flip c[{j0}]"
    if kind == "unit_shift":
        nz = [j for j in sorted(cdict) if cdict[j] != 0 and j > 0]
        if not nz:
            nz = [j for j in sorted(cdict) if cdict[j] != 0]
        j0 = nz[0]
        c = dict(cdict)
        c[j0] = Fraction(c[j0]) + 1
        return c, f"c[{j0}] += 1"
    if kind == "zero_shift":
        zeros = [j for j in range(H + 1) if j not in cdict]
        if not zeros:
            j0 = H
            c = dict(cdict)
            c[j0] = Fraction(c.get(j0, 0)) + 1
            return c, f"c[{j0}] += 1 (dense support fallback)"
        best = None
        bestcnt = -1
        for j in zeros:
            cnt = sum(1 for row in rows if row[j] != 0)
            if cnt > bestcnt:
                bestcnt = cnt
                best = j
        j0 = best
        c = dict(cdict)
        c[j0] = Fraction(1)
        return c, f"c[{j0}] = 1 (zero coeff, {bestcnt} rows nonzero)"
    raise ValueError(kind)


# ============================================================================
# 4. Finite fields: prime field path + small extension fields F_{p^k}
# ============================================================================

def _poly_mod_mul_small(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % p
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_mod_rem(a, f, p):
    f = f[:]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    invlead = pow(f[-1], p - 2, p)
    a = a[:]
    while len(a) >= len(f) and any(a):
        if a[-1] != 0:
            fac = a[-1] * invlead % p
            shift = len(a) - len(f)
            for i, c in enumerate(f):
                a[shift + i] = (a[shift + i] - fac * c) % p
        a.pop()
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a if a else [0]


def _poly_mod_gcd(a, b, p):
    a = _poly_mod_rem(a, b, p)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, _poly_mod_rem(a, b, p)
    # normalize monic
    if not (len(a) == 1 and a[0] == 0):
        inv = pow(a[-1], p - 2, p)
        a = [(x * inv) % p for x in a]
    return a


def _is_irreducible(f, p):
    k = len(f) - 1
    if k == 1:
        return True
    # Rabin test: x^{p^k} = x mod f, gcd(x^{p^{k/q}} - x, f)=1 for prime q|k
    def x_pow_mod(exp):
        res = [1]
        base = [0, 1]
        e = exp
        while e:
            if e & 1:
                res = _poly_mod_rem(_poly_mod_mul_small(res, base, p), f, p)
            base = _poly_mod_rem(_poly_mod_mul_small(base, base, p), f, p)
            e >>= 1
        return res
    pk = p ** k
    xr = x_pow_mod(pk)
    if xr != [0, 1]:
        return False
    # prime divisors of k
    kk = k
    qs = []
    d = 2
    while d * d <= kk:
        if kk % d == 0:
            qs.append(d)
            while kk % d == 0:
                kk //= d
        d += 1
    if kk > 1:
        qs.append(kk)
    for q in qs:
        xq = x_pow_mod(p ** (k // q))
        diff = xq[:]
        if len(diff) < 2:
            diff += [0] * (2 - len(diff))
        diff[1] = (diff[1] - 1) % p
        g = _poly_mod_gcd(f, diff, p)
        if len(g) > 1:
            return False
    return True


def find_irreducible(p, k):
    if k == 1:
        return [0, 1]
    # monic x^k + c_{k-1}x^{k-1}+...+c_0, c_0 != 0
    for code in range(p ** k):
        digits = []
        x = code
        for _ in range(k):
            digits.append(x % p)
            x //= p
        if digits[0] == 0:
            continue
        f = digits + [1]
        if _is_irreducible(f, p):
            return f
    raise RuntimeError("no irreducible polynomial found")


class SmallField:
    """F_{p^k}, elements are integers 0..q-1 (base-p polynomial digits)."""

    def __init__(self, p, k):
        self.p = p
        self.k = k
        self.q = p ** k
        self.irr = find_irreducible(p, k)[:-1]  # x^k + sum irr[i] x^i
        q = self.q
        p_local = p
        k_local = k
        digits = []
        for e in range(q):
            x = e
            ds = []
            for _ in range(k_local):
                ds.append(x % p_local)
                x //= p_local
            digits.append(tuple(ds))
        self.digits = digits
        add = [[0] * q for _ in range(q)]
        for a in range(q):
            da = digits[a]
            for b in range(q):
                db = digits[b]
                idx = 0
                mul_pow = 1
                for u in range(k_local):
                    idx += ((da[u] + db[u]) % p_local) * mul_pow
                    mul_pow *= p_local
                add[a][b] = idx
        self.add = add
        mul = [[0] * q for _ in range(q)]
        # scalar multiplication by p-element encoded as integer 0..p-1
        for a in range(q):
            da = digits[a]
            for b in range(q):
                db = digits[b]
                tmp = [0] * (2 * k_local - 1)
                for u in range(k_local):
                    if da[u]:
                        au = da[u]
                        for v in range(k_local):
                            if db[v]:
                                tmp[u + v] += au * db[v]
                # reduce theta^{2k-2}..theta^k using irr
                for w in range(2 * k_local - 2, k_local - 1, -1):
                    val = tmp[w] % p_local
                    if val:
                        for i in range(k_local):
                            tmp[w - k_local + i] -= val * self.irr[i]
                idx = 0
                mul_pow = 1
                for u in range(k_local):
                    idx += (tmp[u] % p_local) * mul_pow
                    mul_pow *= p_local
                mul[a][b] = idx
        self.mul = mul


def poly_mul_ext(A, B, field, limit):
    """Truncated polynomial product over F_{p^k} via bivariate Kronecker."""
    la, lb = len(A), len(B)
    n = min(la + lb - 1, limit)
    if n <= 0:
        return []
    p = field.p
    k = field.k
    D = 2 * k - 1
    digits = field.digits
    C = min(la, lb) * k * (p - 1) * (p - 1)
    nbytes = max(1, (C.bit_length() + 7) // 8)
    while (1 << (8 * nbytes)) <= C:
        nbytes += 1

    def pack_poly(Aarr):
        slots = [0] * (len(Aarr) * D)
        for i, e in enumerate(Aarr):
            if e:
                ds = digits[e]
                base = i * D
                for u in range(k):
                    if ds[u]:
                        slots[base + u] = ds[u]
        return _pack_slots(slots, nbytes)

    ia = pack_poly(A)
    ib = pack_poly(B)
    prod = ia * ib
    nslots = n * D
    raw = _unpack_slots(prod, nslots, nbytes, (la + lb - 1) * D)
    out = [0] * n
    irr = field.irr
    for i in range(n):
        base = i * D
        slot = [raw[base + w] % p for w in range(D)]
        for w in range(D - 1, k - 1, -1):
            val = slot[w]
            if val:
                for u in range(k):
                    slot[w - k + u] = (slot[w - k + u] - val * irr[u]) % p
        idx = 0
        mul_pow = 1
        for u in range(k):
            idx += slot[u] * mul_pow
            mul_pow *= p
        out[i] = idx
    return out


# ============================================================================
# 5. Randomized polarization tests (prime field and small extension field)
# ============================================================================

def make_S_prime(V_nz, B, H, t, Pmod):
    arr = [0] * (H + 1)
    for b in range(B):
        tb = t[b]
        if tb:
            for j, val in V_nz[b]:
                arr[j] = (arr[j] + tb * val) % Pmod
    return arr


def make_S_ext(V_nz, B, H, t, field):
    arr = [0] * (H + 1)
    add = field.add
    mul = field.mul
    for b in range(B):
        tb = t[b]
        if tb:
            rowmul = mul[tb]
            for j, val in V_nz[b]:
                arr[j] = add[arr[j]][rowmul[val]]
    return arr


def eval_L_prime(poly, csupp, Pmod):
    s = 0
    for j, cj in csupp:
        if cj and poly[j]:
            s = (s + cj * poly[j]) % Pmod
    return s


def eval_L_ext(poly, csupp, field):
    add = field.add
    mul = field.mul
    acc = 0
    for j, cj in csupp:
        if cj and poly[j]:
            acc = add[acc][mul[cj][poly[j]]]
    return acc


def random_trials_prime(V_nz, B, H, h, csupp, Pmod, mode, trials, rng):
    detected = 0
    mults = 0
    for _ in range(trials):
        if mode == "single":
            t = [rng.randrange(Pmod) for _ in range(B)]
            S = make_S_prime(V_nz, B, H, t, Pmod)
            pw = S
            for _r in range(1, h):
                pw = poly_mul_mod_prime(pw, S, Pmod, H + 1)
                mults += 1
            lhs = eval_L_prime(pw, csupp, Pmod)
            rhs = pow(sum(t) % Pmod, h, Pmod)
        else:
            Slist = []
            sums = []
            for _r in range(h):
                t = [rng.randrange(Pmod) for _ in range(B)]
                sums.append(sum(t) % Pmod)
                Slist.append(make_S_prime(V_nz, B, H, t, Pmod))
            pw = Slist[0]
            for r in range(1, h):
                pw = poly_mul_mod_prime(pw, Slist[r], Pmod, H + 1)
                mults += 1
            lhs = eval_L_prime(pw, csupp, Pmod)
            rhs = 1
            for s in sums:
                rhs = rhs * s % Pmod
        if lhs != rhs:
            detected += 1
    return detected, mults


def random_trials_ext(V_nz, B, H, h, csupp, field, mode, trials, rng):
    detected = 0
    mults = 0
    add = field.add
    mul = field.mul
    q = field.q
    for _ in range(trials):
        if mode == "single":
            t = [rng.randrange(q) for _ in range(B)]
            S = make_S_ext(V_nz, B, H, t, field)
            pw = S
            for _r in range(1, h):
                pw = poly_mul_ext(pw, S, field, H + 1)
                mults += 1
            lhs = eval_L_ext(pw, csupp, field)
            st = 0
            for tb in t:
                st = add[st][tb]
            rhs = 1
            for _ in range(h):
                rhs = mul[rhs][st]
        else:
            Slist = []
            sums = []
            for _r in range(h):
                t = [rng.randrange(q) for _ in range(B)]
                st = 0
                for tb in t:
                    st = add[st][tb]
                sums.append(st)
                Slist.append(make_S_ext(V_nz, B, H, t, field))
            pw = Slist[0]
            for r in range(1, h):
                pw = poly_mul_ext(pw, Slist[r], field, H + 1)
                mults += 1
            lhs = eval_L_ext(pw, csupp, field)
            rhs = 1
            for st in sums:
                rhs = mul[rhs][st]
        if lhs != rhs:
            detected += 1
    return detected, mults


# ============================================================================
# 6. Formal multinomial / Lucas helper and F_p linear solver
# ============================================================================

def multinomial(h, mults):
    val = math.factorial(h)
    for m in mults:
        val //= math.factorial(m)
    return val


def no_carry_mod_p_full(h, mults, p):
    ms = list(mults)
    hh = h
    while hh or any(ms):
        target = hh % p
        hh //= p
        s = 0
        for i in range(len(ms)):
            s += ms[i] % p
            ms[i] //= p
        if s != target:
            return False
    return True


def solve_mod_p(rows, rhs, p):
    m = len(rows)
    n = len(rows[0])
    M = [[x % p for x in rows[i]] + [rhs[i] % p] for i in range(m)]
    piv = []
    r = 0
    for c in range(n):
        pr = None
        for i in range(r, m):
            if M[i][c] % p:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(n + 1)]
        piv.append(c)
        r += 1
        if r == m:
            break
    for i in range(r, m):
        if all(M[i][j] % p == 0 for j in range(n)) and M[i][n] % p:
            return None
    x = [0] * n
    for i, c in enumerate(piv):
        x[c] = M[i][n] % p
    return x


# ============================================================================
# MAIN
# ============================================================================

P = 1_000_000_007

SYSTEM_SPECS = [
    ("B5_h1_H33", 2, 1, 33),
    ("B5_h2_H66", 2, 2, 66),
    ("B5_h3_H100", 2, 3, 100),
    ("B17_h1_H385", 4, 1, 385),
    ("B17_h2_H770", 4, 2, 770),
    ("B17_h3_H1156", 4, 3, 1156),
    ("B17_h3_H31", 4, 3, 31),
]


def main():
    section("0. BUILD EXACT SHELL SYSTEMS, ORBIT ROWS, PRODUCT-SPAN BASES, FIXTURE WEIGHTS")

    systems = {}
    for name, A, h, H in SYSTEM_SPECS:
        t0 = time.time()
        sys = build_system(A, h, H)
        B = sys["B"]
        check(len(sys["multis"]) == math.comb(len(sys["reps"]) + h - 1, h),
              f"{name} multiset count")
        check(sys["total_tuples"] == B ** h, f"{name} tuple enumeration count B^h")
        check(sum(sys["tuple_row_counts"].values()) == B ** h,
              f"{name} tuple multiplicity sum")
        # orbit invariance of one-coordinate polys
        ok_inv = all(sys["P"][(A * r) % B] == sys["P"][r] for r in range(B))
        check(ok_inv, f"{name} one-coordinate orbit invariance")
        basis_pairs, stage_stats, ps_muls, ps_time = build_product_span(sys, P)
        sys["basis_pairs"] = basis_pairs
        sys["stage_stats"] = stage_stats
        sys["ps_muls"] = ps_muls
        sys["ps_time"] = ps_time
        systems[name] = sys
        print(f"  {name}: B={B} h={h} H={H} N={H+1} orbit_types={len(sys['reps'])} "
              f"orbit_rows={len(sys['multis'])} B^h={B**h} "
              f"onecoord_scan={sys['scan']} onecoord_nnz={sys['nnz_total']} "
              f"row_muls={sys['row_mul_count']} rows_time={sys['row_time']:.3f}s")
        print(f"    product-span: stages={stage_stats} ps_muls={ps_muls} "
              f"basis_dim={len(basis_pairs)} time={ps_time:.3f}s "
              f"stage_wall={time.time()-t0:.3f}s")

    # ---- fixture weights from C10-6 / C9-3 ----
    hnf_cache = {}

    def get_hnf(name):
        if name in hnf_cache:
            return hnf_cache[name]
        sys = systems[name]
        t0 = time.time()
        cdict, rank, all_int = hnf_sparse_weights(
            sys["A"], sys["h"], sys["H"], sys["rows"], sys["multis"])
        dt = time.time() - t0
        hnf_cache[name] = (cdict, rank, all_int, dt)
        return hnf_cache[name]

    sub("HNF fixture weights (exact orbit column HNF; C10-6/C9-3 fixtures)")
    for name in ["B5_h1_H33", "B5_h3_H100", "B17_h1_H385", "B17_h2_H770",
                 "B17_h3_H1156", "B17_h3_H31"]:
        cdict, rank, all_int, dt = get_hnf(name)
        sys = systems[name]
        supp, den = cleared_form(cdict)
        maxnum = max((abs(C).bit_length() for _, C in supp), default=0)
        maxrednum = max((abs(Fraction(v).numerator).bit_length()
                         for v in cdict.values()), default=0)
        denbits = den.bit_length()
        # exact check on all orbit rows and all tuples
        vals = eval_rows_exact(sys["rows"], supp)
        rows_pass = sum(1 for v in vals if v == den)
        matched = sum(cnt for r, cnt in sys["tuple_row_counts"].items() if vals[r] == den)
        check(rows_pass == len(sys["rows"]) and matched == sys["B"] ** sys["h"],
              f"{name} HNF weights verify exact rows/tuples")
        # product-span check
        csupp_mod = supp_to_mod(supp, den, P)
        check(csupp_mod is not None, f"{name} denom not divisible by P")
        ps_ok, ps_nf = check_product_span(sys["basis_pairs"], csupp_mod, P)
        check(ps_ok, f"{name} HNF weights pass product-span")
        print(f"  {name}: rank={rank} all_int={all_int} support={len(supp)}/{sys['H']+1} "
              f"den={den} den_bits={denbits} max_cleared_num_bits={maxnum} "
              f"max_reduced_num_bits={maxrednum} "
              f"rows={rows_pass}/{len(sys['rows'])} tuples={matched}/{sys['B']**sys['h']} "
              f"product_span_ok={ps_ok} HNF_time={dt:.3f}s")

    fixtures = []
    c1 = get_hnf("B5_h1_H33")[0]
    fixtures.append(("B5 h1 H33 HNF", "B5_h1_H33", c1))
    fixtures.append(("B5 h2 H66 published", "B5_h2_H66",
                     {0: Fraction(1), 2: Fraction(-15), 66: Fraction(1, 3)}))
    fixtures.append(("B5 h2 H66 alt integral", "B5_h2_H66",
                     {0: Fraction(1), 2: Fraction(1)}))
    fixtures.append(("B5 h3 H100 HNF", "B5_h3_H100", get_hnf("B5_h3_H100")[0]))
    fixtures.append(("B17 h1 H385 HNF", "B17_h1_H385", get_hnf("B17_h1_H385")[0]))
    fixtures.append(("B17 h2 H770 HNF", "B17_h2_H770", get_hnf("B17_h2_H770")[0]))
    fixtures.append(("B17 h3 H1156 HNF integer", "B17_h3_H1156",
                     get_hnf("B17_h3_H1156")[0]))
    fixtures.append(("B17 h3 H31 HNF minimal", "B17_h3_H31",
                     get_hnf("B17_h3_H31")[0]))

    sub("Exact verification + randomized valid-weight tests on all fixtures")
    rng_seed = 20261216
    valid_summary = []
    for idx, (label, sname, cdict) in enumerate(fixtures):
        sys = systems[sname]
        B, h, H = sys["B"], sys["h"], sys["H"]
        supp, den = cleared_form(cdict)
        vals = eval_rows_exact(sys["rows"], supp)
        rows_pass = sum(1 for v in vals if v == den)
        matched = sum(cnt for r, cnt in sys["tuple_row_counts"].items() if vals[r] == den)
        check(rows_pass == len(sys["rows"]) and matched == B ** h,
              f"{label} exact enumeration and rows pass")
        csupp_mod = supp_to_mod(supp, den, P)
        check(csupp_mod is not None, f"{label} denominator invertible mod P")
        ps_ok, ps_nf = check_product_span(sys["basis_pairs"], csupp_mod, P)
        check(ps_ok, f"{label} product-span pass")
        # nz table mod P for random tests
        V_nz = []
        for b in range(B):
            row = sys["P"][b]
            V_nz.append([(j, row[j] % P) for j in range(H + 1) if row[j] % P])
        T = 25 if H >= 700 else 60
        rng = random.Random(rng_seed + 101 * idx)
        det_s, mul_s = random_trials_prime(V_nz, B, H, h, csupp_mod, P, "single", T, rng)
        det_b, mul_b = random_trials_prime(V_nz, B, H, h, csupp_mod, P, "block", T, rng)
        check(det_s == 0 and det_b == 0, f"{label} valid random tests pass all trials")
        valid_summary.append((label, len(supp), H, T, det_s, det_b))
        print(f"  {label}: support={len(supp)}/{H+1} den_bits={den.bit_length()} "
              f"exact_tuples={matched}/{B**h} rows={rows_pass}/{len(sys['rows'])} "
              f"ps_ok={ps_ok} random(single,block)={det_s}/{T},{det_b}/{T}")

    # ========================================================================
    section("1. PERTURBATION DETECTION: SINGLE-COEFFICIENT CHANGES, SIGN ERRORS, ZERO-SUPPORT SHIFTS")
    sub("Exact detection counts over all B^h tuples + product-span + random F_P tests")
    perturb_rows_out = []
    for idx, (label, sname, cdict) in enumerate(fixtures):
        sys = systems[sname]
        B, h, H = sys["B"], sys["h"], sys["H"]
        base_supp, base_den = cleared_form(cdict)
        base_vals = eval_rows_exact(sys["rows"], base_supp)
        V_nz = []
        for b in range(B):
            row = sys["P"][b]
            V_nz.append([(j, row[j] % P) for j in range(H + 1) if row[j] % P])
        T = 25 if H >= 700 else 60
        for kind in ("sign", "unit_shift", "zero_shift"):
            cpert, desc = perturb_cdict(cdict, H, sys["rows"], kind)
            supp, den = cleared_form(cpert)
            vals = eval_rows_exact(sys["rows"], supp)
            matched = sum(cnt for r, cnt in sys["tuple_row_counts"].items()
                          if vals[r] == den)
            detected_tuples = B ** h - matched
            rows_detected = sum(1 for v in vals if v != den)
            check(detected_tuples > 0, f"{label} {kind} must fail some tuple")
            csupp_mod = supp_to_mod(supp, den, P)
            check(csupp_mod is not None, f"{label} {kind} mod P defined")
            # Check reduced failure mod P is nonzero (needed for SZ theorem)
            bad_modP = any((v - den) % P != 0 for r, v in enumerate(vals)
                           if sys["tuple_row_counts"].get(r, 0) > 0)
            check(bad_modP, f"{label} {kind} reduced discrepancy nonzero mod P")
            ps_ok, ps_nf = check_product_span(sys["basis_pairs"], csupp_mod, P)
            check(not ps_ok, f"{label} {kind} product-span rejects")
            rng = random.Random(rng_seed + 7001 + 37 * idx + len(kind) + len(desc))
            Tloc = T
            det_s, mul_s = random_trials_prime(V_nz, B, H, h, csupp_mod, P, "single",
                                               Tloc, rng)
            det_b, mul_b = random_trials_prime(V_nz, B, H, h, csupp_mod, P, "block",
                                               Tloc, rng)
            check(det_s == Tloc and det_b == Tloc,
                  f"{label} {kind} random detection {det_s}/{Tloc} {det_b}/{Tloc}")
            perturb_rows_out.append((label, desc, len(supp), matched, B ** h,
                                     rows_detected, ps_ok, det_s, det_b, Tloc))
            print(f"  {label:28s} | {desc:42s} | supp={len(supp):2d} "
                  f"matched={matched:4d}/{B**h:4d} fail_tuples={detected_tuples:4d} "
                  f"fail_rows={rows_detected:2d}/{len(sys['rows']):2d} "
                  f"ps_ok={ps_ok} random={det_s}/{Tloc},{det_b}/{Tloc}")

    # check aggregate detection counts
    total_pert_cases = len(perturb_rows_out)
    total_pert_trials_single = sum(r[7] for r in perturb_rows_out)
    total_pert_trials_block = sum(r[8] for r in perturb_rows_out)
    total_pert_T = sum(r[9] for r in perturb_rows_out)
    print(f"  Perturbation summary: {total_pert_cases} bad candidates; "
          f"single-family detected {total_pert_trials_single}/{total_pert_T}; "
          f"block detected {total_pert_trials_block}/{total_pert_T}; "
          f"all exact/compressed/random tests reject.")
    check(total_pert_trials_single == total_pert_T and total_pert_trials_block == total_pert_T,
          "all perturbations detected in every random trial")

    # ========================================================================
    section("2. MALICIOUS WEIGHTS: PARTIAL MATCH, WRONG SUPPORT, SIGN ERRORS (B=5,h=2,H=66)")
    sys52 = systems["B5_h2_H66"]
    B52, h52, H52 = sys52["B"], sys52["h"], sys52["H"]
    V_nz52 = [[(j, sys52["P"][b][j] % P) for j in range(H52 + 1)
               if sys52["P"][b][j] % P] for b in range(B52)]
    malicious52 = [
        ("published valid", {0: Fraction(1), 2: Fraction(-15), 66: Fraction(1, 3)}),
        ("alt valid diff support", {0: Fraction(1), 2: Fraction(1)}),
        ("nonzero-label only", {2: Fraction(1)}),
        ("sign flip c0 of alt", {0: Fraction(-1), 2: Fraction(1)}),
        ("sign flip c2 of alt", {0: Fraction(1), 2: Fraction(-1)}),
        ("published truncated", {0: Fraction(1), 2: Fraction(-15)}),
        ("extra odd shell j=1", {0: Fraction(1), 1: Fraction(1)}),
        ("unit shift c2=2", {0: Fraction(1), 2: Fraction(2)}),
    ]
    malicious52_out = []
    for idx, (label, cdict) in enumerate(malicious52):
        supp, den = cleared_form(cdict)
        vals = eval_rows_exact(sys52["rows"], supp)
        matched = sum(cnt for r, cnt in sys52["tuple_row_counts"].items()
                      if vals[r] == den)
        rows_matched = sum(1 for v in vals if v == den)
        csupp_mod = supp_to_mod(supp, den, P)
        check(csupp_mod is not None, "malicious52 mod P")
        ps_ok, ps_nf = check_product_span(sys52["basis_pairs"], csupp_mod, P)
        rng = random.Random(rng_seed + 88001 + idx)
        T = 80
        det_s, _ = random_trials_prime(V_nz52, B52, H52, 2, csupp_mod, P, "single", T, rng)
        det_b, _ = random_trials_prime(V_nz52, B52, H52, 2, csupp_mod, P, "block", T, rng)
        if label.endswith("valid") or "valid" in label:
            check(matched == 25 and ps_ok and det_s == 0 and det_b == 0,
                  f"{label} valid passes")
        else:
            check(matched < 25 and not ps_ok, f"{label} bad detected exact/compressed")
            check(det_s == T and det_b == T, f"{label} random detected")
        malicious52_out.append((label, len(supp), matched, rows_matched, ps_ok, det_s, det_b, T))
        print(f"  {label:24s} | supp={len(supp):2d} matched_tuples={matched:2d}/25 "
              f"matched_rows={rows_matched}/3 product_span_ok={str(ps_ok):5s} "
              f"random(single,block)={det_s}/{T},{det_b}/{T}")

    # ========================================================================
    section("3. POLARIZATION ALGEBRA: MULTINOMIAL SURVIVAL IN F_p (EXACT COEFFICIENT TEST)")
    sub("Coefficient of t^m in T^h vs (sum t)^h is M_m; single-family tests only M_m != 0 mod p")
    POLY_TESTS = 0
    for h in (2, 3, 4):
        labels = 5
        total_multi = math.comb(labels + h - 1, h)
        for p in (2, 3, 5, 7):
            tested = 0
            lucas_ok = True
            for ms in itertools.combinations_with_replacement(range(labels), h):
                cnt = Counter(ms)
                mults = list(cnt.values())
                M = multinomial(h, mults)
                nz_modp = (M % p != 0)
                nz_lucas = no_carry_mod_p_full(h, mults, p)
                if nz_modp != nz_lucas:
                    lucas_ok = False
                if nz_modp:
                    tested += 1
            check(lucas_ok, f"Lucas criterion h={h} p={p}")
            POLY_TESTS += 1
            regime = "p<=h partial" if p <= h else "p>h all"
            print(f"  h={h} p={p}: multiset labels={labels} total={total_multi:2d} "
                  f"multinomial_nonzero_mod_p={tested:2d} lost={total_multi-tested:2d} ({regime})")
    # explicit key cases
    for h, p, expect in [(2, 2, 5), (3, 2, 25), (3, 3, 5), (2, 3, 15), (3, 5, 35)]:
        labels = 5
        tested = 0
        for ms in itertools.combinations_with_replacement(range(labels), h):
            if multinomial(h, list(Counter(ms).values())) % p != 0:
                tested += 1
        check(tested == expect, f"expected multinomial survival h={h},p={p}: {tested}=={expect}")

    # ========================================================================
    section("4. SMALL-CHARACTERISTIC NEGATIVE CONTROLS (p<=h) AND POSITIVE CONTROLS (p>h)")

    def get_orbit_rows_mod(sname, p):
        sys = systems[sname]
        return [[x % p for x in row] for row in sys["rows"]]

    def rowval_mod(row, cvec, p):
        s = 0
        for j, cj in enumerate(cvec):
            if cj and row[j]:
                s = (s + cj * row[j]) % p
        return s

    sub("4a. h=2, p=2: naive single-family tests only diagonal tuples (V_b^2); off-diagonal escapes")
    sys = systems["B5_h2_H66"]
    B, h, H = sys["B"], sys["h"], sys["H"]
    field22 = SmallField(2, 8)  # q=256
    check(field22.q == 256, "F_{2^8} built")
    # mod-2 V_nz
    V_nz_22 = []
    for b in range(B):
        row = sys["P"][b]
        V_nz_22.append([(j, row[j] % 2) for j in range(H + 1) if row[j] % 2])
    c_valid = [0] * (H + 1)
    c_valid[0] = 1
    c_valid[2] = 1
    c_bad = c_valid[:]
    c_bad[1] = (c_bad[1] + 1) % 2  # odd coefficient invisible to V_b^2 in char 2
    rows_mod2 = get_orbit_rows_mod("B5_h2_H66", 2)
    # tested keys: multinomial odd
    tested_keys = []
    untested_keys = []
    for idx, ms in enumerate(sys["multis"]):
        cnt = Counter(ms)
        M = multinomial(2, list(cnt.values()))
        if M % 2:
            tested_keys.append(idx)
        else:
            untested_keys.append(idx)
    check(len(tested_keys) == 2 and len(untested_keys) == 1, "B5 h2 p2 tested/untested row split")
    for namec, cvec, expected_pass in [("valid", c_valid, True), ("bad", c_bad, False)]:
        tv = [rowval_mod(rows_mod2[i], cvec, 2) for i in tested_keys]
        uv = [rowval_mod(rows_mod2[i], cvec, 2) for i in untested_keys]
        if expected_pass:
            check(all(v == 1 for v in tv) and all(v == 1 for v in uv), "p2 h2 valid all tuples")
        else:
            check(all(v == 1 for v in tv) and any(v != 1 for v in uv),
                  "p2 h2 bad passes diagonal tested and fails off-diagonal")
        vals = [rowval_mod(rows_mod2[i], cvec, 2) for i in range(len(rows_mod2))]
        matched = sum(cnt for i, cnt in sys["tuple_row_counts"].items() if vals[i] == 1)
        print(f"  h=2 p=2 {namec}: support={sum(1 for x in cvec if x)} "
              f"tested_diagonal_pass={all(v == 1 for v in tv)} "
              f"untested_values={uv} exact_matched_tuples={matched}/{B**h}")
        if not expected_pass:
            check(matched == 17, "p2 h2 bad matches 17/25 tuples (all diagonal + same-orbit)")
        csupp = [(j, x) for j, x in enumerate(cvec) if x]
        rng = random.Random(rng_seed + 4101)
        T = 400
        det_s, _ = random_trials_ext(V_nz_22, B, H, h, csupp, field22, "single", T, rng)
        det_b, _ = random_trials_ext(V_nz_22, B, H, h, csupp, field22, "block", T, rng)
        print(f"    F_2^8 (q=256): single-family detected {det_s}/{T} "
              f"(naive polarization blind); block detected {det_b}/{T} "
              f"(SZ lower bound {1-2/256:.4f}/trial)")
        if expected_pass:
            check(det_s == 0 and det_b == 0, "p2 h2 valid random pass")
        else:
            check(det_s == 0, "p2 h2 bad single-family blind (negative control)")
            check(det_b >= int(0.9 * T), "p2 h2 bad block detects")

    sub("4b. h=3, p=2: carry-free multinomials (3),(2,1) tested; all-distinct orbit triples invisible")
    sys = systems["B17_h3_H31"]
    B, h, H = sys["B"], sys["h"], sys["H"]
    rows_mod2 = get_orbit_rows_mod("B17_h3_H31", 2)
    tested_keys, untested_keys = [], []
    for idx, ms in enumerate(sys["multis"]):
        cnt = Counter(ms)
        M = multinomial(3, list(cnt.values()))
        (tested_keys if M % 2 else untested_keys).append(idx)
    check(len(tested_keys) == 25 and len(untested_keys) == 10,
          "B17 h3 p2 tested=25 untested=10 orbit rows")
    c_bad = solve_mod_p([rows_mod2[i] for i in tested_keys],
                        [1] * len(tested_keys), 2)
    check(c_bad is not None, "B17 h3 p2 carry-free constraint system consistent")
    tv = [rowval_mod(rows_mod2[i], c_bad, 2) for i in tested_keys]
    uv = [rowval_mod(rows_mod2[i], c_bad, 2) for i in untested_keys]
    check(all(v == 1 for v in tv), "p2 h3 bad satisfies all naive-tested rows")
    bad_unt = [i for i, v in zip(untested_keys, uv) if v != 1]
    check(len(bad_unt) > 0, "p2 h3 bad fails some all-distinct untested rows")
    allvals = [rowval_mod(rows_mod2[i], c_bad, 2) for i in range(len(rows_mod2))]
    matched = sum(cnt for i, cnt in sys["tuple_row_counts"].items() if allvals[i] == 1)
    print(f"  B=17 h=3 H=31 p=2: bad support={sum(1 for x in c_bad if x)}/{H+1} "
          f"tested(25) all pass; untested fails={len(bad_unt)}/10; "
          f"exact_matched_tuples={matched}/{B**h}")
    field2 = SmallField(2, 8)
    V_nz_2 = [[(j, sys["P"][b][j] % 2) for j in range(H + 1) if sys["P"][b][j] % 2]
              for b in range(B)]
    csupp = [(j, x) for j, x in enumerate(c_bad) if x]
    rng = random.Random(rng_seed + 4201)
    T = 400
    det_s, _ = random_trials_ext(V_nz_2, B, H, h, csupp, field2, "single", T, rng)
    det_b, _ = random_trials_ext(V_nz_2, B, H, h, csupp, field2, "block", T, rng)
    print(f"    F_2^8 (q=256): single-family detected {det_s}/{T} (negative control); "
          f"block detected {det_b}/{T} (SZ lower bound {1-3/256:.4f}/trial)")
    check(det_s == 0, "p2 h3 bad single-family blind")
    check(det_b >= int(0.9 * T), "p2 h3 bad block detects")

    sub("4c. h=3, p=3: naive polarization tests only diagonal triples")
    sys = systems["B5_h3_H100"]
    B, h, H = sys["B"], sys["h"], sys["H"]
    rows_mod3 = get_orbit_rows_mod("B5_h3_H100", 3)
    tested_keys, untested_keys = [], []
    for idx, ms in enumerate(sys["multis"]):
        cnt = Counter(ms)
        M = multinomial(3, list(cnt.values()))
        (tested_keys if M % 3 else untested_keys).append(idx)
    check(len(tested_keys) == 2 and len(untested_keys) == 2,
          "B5 h3 p3 tested=2 untested=2 orbit rows")
    c_bad = solve_mod_p([rows_mod3[i] for i in tested_keys],
                        [1] * len(tested_keys), 3)
    check(c_bad is not None, "B5 h3 p3 diagonal system consistent")
    tv = [rowval_mod(rows_mod3[i], c_bad, 3) for i in tested_keys]
    uv = [rowval_mod(rows_mod3[i], c_bad, 3) for i in untested_keys]
    check(all(v == 1 for v in tv) and any(v != 1 for v in uv),
          "p3 h3 bad passes diagonal and fails non-diagonal")
    allvals = [rowval_mod(rows_mod3[i], c_bad, 3) for i in range(len(rows_mod3))]
    matched = sum(cnt for i, cnt in sys["tuple_row_counts"].items() if allvals[i] == 1)
    print(f"  B=5 h=3 H=100 p=3: bad support={sum(1 for x in c_bad if x)}/{H+1} "
          f"tested(2) pass={tv}; untested values={uv}; "
          f"exact_matched_tuples={matched}/{B**h}")
    field34 = SmallField(3, 4)  # q=81
    V_nz = [[(j, sys["P"][b][j] % 3) for j in range(H + 1) if sys["P"][b][j] % 3]
            for b in range(B)]
    csupp = [(j, x) for j, x in enumerate(c_bad) if x]
    rng = random.Random(rng_seed + 4301)
    T = 400
    det_s, _ = random_trials_ext(V_nz, B, H, h, csupp, field34, "single", T, rng)
    det_b, _ = random_trials_ext(V_nz, B, H, h, csupp, field34, "block", T, rng)
    print(f"    F_3^4 (q=81): single-family detected {det_s}/{T} (negative control); "
          f"block detected {det_b}/{T} (SZ lower bound {1-3/81:.4f}/trial)")
    check(det_s == 0, "p3 h3 bad single-family blind")
    check(det_b >= int(0.9 * T), "p3 h3 bad block detects")

    sub("4d. POSITIVE CONTROL p>h: h=2, p=3 over F_{3^4}")
    sys = systems["B5_h2_H66"]
    B, h, H = sys["B"], sys["h"], sys["H"]
    field34 = SmallField(3, 4)
    V_nz = [[(j, sys["P"][b][j] % 3) for j in range(H + 1) if sys["P"][b][j] % 3]
            for b in range(B)]
    c_valid = [0] * (H + 1)
    c_valid[0] = 1
    c_valid[2] = 1
    c_bad = c_valid[:]
    c_bad[2] = (c_bad[2] + 1) % 3  # 1 -> 2 = -1 mod 3
    for nm, cvec, is_valid in [("valid", c_valid, True), ("bad", c_bad, False)]:
        csupp = [(j, x) for j, x in enumerate(cvec) if x]
        rng = random.Random(rng_seed + 4401 + (0 if is_valid else 1))
        T = 500
        det_s, _ = random_trials_ext(V_nz, B, H, h, csupp, field34, "single", T, rng)
        det_b, _ = random_trials_ext(V_nz, B, H, h, csupp, field34, "block", T, rng)
        print(f"  h=2 p=3 {nm}: single-family (naive works, p>h) detected {det_s}/{T}; "
              f"block detected {det_b}/{T}; SZ lower bound {1-2/81:.4f}/trial")
        if is_valid:
            check(det_s == 0 and det_b == 0, "p3>h2 valid passes")
        else:
            check(det_s >= int(0.9 * T) and det_b >= int(0.9 * T),
                  "p3>h2 bad detected by naive polarization")
    sub("4e. POSITIVE CONTROL p>h: h=3, p=5 over F_{5^3}")
    sys = systems["B5_h3_H100"]
    B, h, H = sys["B"], sys["h"], sys["H"]
    field53 = SmallField(5, 3)  # q=125
    c_hnf_dict = get_hnf("B5_h3_H100")[0]
    supp, den = cleared_form(c_hnf_dict)
    check(den % 5 != 0, "B5 h3 HNF denom invertible mod 5")
    supp5 = supp_to_mod(supp, den, 5)
    c_valid = [0] * (H + 1)
    for j, v in supp5:
        c_valid[j] = v
    c_bad = c_valid[:]
    jpert = supp5[0][0]
    if jpert == 0 and len(supp5) > 1:
        jpert = supp5[1][0]
    c_bad[jpert] = (c_bad[jpert] + 1) % 5
    rows_mod5 = get_orbit_rows_mod("B5_h3_H100", 5)
    vals_bad = [rowval_mod(r, c_bad, 5) for r in rows_mod5]
    check(any(v != 1 for v in vals_bad), "p5 h3 bad really fails some tuples mod 5")
    V_nz = [[(j, sys["P"][b][j] % 5) for j in range(H + 1) if sys["P"][b][j] % 5]
            for b in range(B)]
    for nm, cvec, is_valid in [("valid", c_valid, True), ("bad", c_bad, False)]:
        csupp = [(j, x) for j, x in enumerate(cvec) if x]
        rng = random.Random(rng_seed + 4501 + (0 if is_valid else 1))
        T = 500
        det_s, _ = random_trials_ext(V_nz, B, H, h, csupp, field53, "single", T, rng)
        det_b, _ = random_trials_ext(V_nz, B, H, h, csupp, field53, "block", T, rng)
        print(f"  h=3 p=5 {nm}: single-family (naive works, p>h) detected {det_s}/{T}; "
              f"block detected {det_b}/{T}; SZ lower bound {1-3/125:.4f}/trial")
        if is_valid:
            check(det_s == 0 and det_b == 0, "p5>h3 valid passes")
        else:
            check(det_s >= int(0.9 * T) and det_b >= int(0.9 * T),
                  "p5>h3 bad detected by naive polarization")

    sub("4f. Extension-field random tests on B=17 fixture (B=17,h=2,H=770) over F_{7^2}, q=49")
    sys = systems["B17_h2_H770"]
    B, h, H = sys["B"], sys["h"], sys["H"]
    field72 = SmallField(7, 2)  # q=49
    check(field72.q == 49, "F_{7^2} built")
    rows_mod7 = get_orbit_rows_mod("B17_h2_H770", 7)
    cdict17 = get_hnf("B17_h2_H770")[0]
    supp17, den17 = cleared_form(cdict17)
    supp7 = supp_to_mod(supp17, den17, 7)
    c_valid7 = [0] * (H + 1)
    for j, v in supp7:
        c_valid7[j] = v
    vals_v7 = [rowval_mod(r, c_valid7, 7) for r in rows_mod7]
    check(all(v == 1 for v in vals_v7), "B17 h2 valid weights pass all rows mod 7")
    c_bad7 = c_valid7[:]
    jpert = supp7[0][0]
    if jpert == 0 and len(supp7) > 1:
        jpert = supp7[1][0]
    c_bad7[jpert] = (c_bad7[jpert] + 1) % 7
    vals_b7 = [rowval_mod(r, c_bad7, 7) for r in rows_mod7]
    check(any(v != 1 for v in vals_b7), "B17 h2 bad weights fail mod 7")
    V_nz7 = [[(j, sys["P"][b][j] % 7) for j in range(H + 1) if sys["P"][b][j] % 7]
             for b in range(B)]
    for nm, cvec, is_valid in [("valid", c_valid7, True), ("bad", c_bad7, False)]:
        csupp = [(j, x) for j, x in enumerate(cvec) if x]
        rng = random.Random(rng_seed + 4601 + (0 if is_valid else 1))
        T = 300
        det_s, _ = random_trials_ext(V_nz7, B, H, h, csupp, field72, "single", T, rng)
        det_b, _ = random_trials_ext(V_nz7, B, H, h, csupp, field72, "block", T, rng)
        print(f"  B=17 h=2 H=770 p=7 {nm}: support={len(csupp)} "
              f"single detected {det_s}/{T}; block detected {det_b}/{T}; "
              f"SZ lower bound {1-2/49:.4f}/trial")
        if is_valid:
            check(det_s == 0 and det_b == 0, "B17 h2 F_7^2 valid passes")
        else:
            check(det_s >= int(0.85 * T) and det_b >= int(0.85 * T),
                  "B17 h2 F_7^2 bad detected")

    # ========================================================================
    section("5. COST ACCOUNTING (MEASURED TOYS + B=65537 DENSE-OBJECT ESTIMATES)")
    # toy measured table
    print("  Measured toy costs:")
    for name, A, h, H in SYSTEM_SPECS:
        sys = systems[name]
        hnf_t = f"{hnf_cache[name][3]:.4f}s" if name in hnf_cache else "explicit"
        print(f"    {name}: H+1={H+1} buffers~3*(H+1)={3*(H+1)} coefficients; "
              f"onecoord scan={sys['scan']} pts nnz={sys['nnz_total']} "
              f"B^h={sys['B']**h} orbit_rows={len(sys['multis'])} "
              f"ps_rank={len(sys['basis_pairs'])} ps_muls={sys['ps_muls']} "
              f"rows_muls={sys['row_mul_count']} "
              f"rows_t={sys['row_time']:.4f}s ps_t={sys['ps_time']:.4f}s "
              f"HNF_t={hnf_t}")
    # B=65537 estimates
    B_big = 65537
    A_big = 256
    check(A_big * A_big + 1 == B_big, "65537 = 256^2 + 1")
    print("\n  B=65537 (A=256) dense-object estimates (integer arithmetic only):")
    for h in (1, 2, 3):
        H_h = (4 * h * B_big * B_big) // 3
        buf_bits_32 = (H_h + 1) * 32
        buf_bits_64 = (H_h + 1) * 64
        print(f"    h={h}: H_h={H_h:,} (H_h+1={H_h+1:,}); one dense buffer="
              f"{buf_bits_32/8/1e9:.2f} GB at 32-bit, {buf_bits_64/8/1e9:.2f} GB at 64-bit; "
              f"3 buffers={3*buf_bits_64/8/1e9:.2f} GB at 64-bit; "
              f"lattice scan ~pi*H_h={math.pi*H_h:,.0f} points; "
              f"one-coord dense table B*(H+1)={B_big*(H_h+1):,} entries")
        check(H_h == (h * (4 * B_big) ** 2) // 12, f"H_h formula at B=65537,h={h}")
    H1 = (4 * B_big * B_big) // 3
    print(f"  Compare h=1: B^h={B_big:,} labels vs H_1+1={H1+1:,} dense polynomial entries;")
    print(f"  direct orbit rows m~{(B_big-1)//4+1:,} each length {H1+1:,} "
          f"-> ~{((B_big-1)//4+1)*(H1+1):,} entries (infeasible);")
    print("  randomized certificate: O(h) dense H_h buffers + O(h) convolutions, "
          "still O(H_h log H_h) words/time -> 45.8 GB per 64-bit buffer at h=1, not feasible.")

    # ========================================================================
    section("OVERALL SUMMARY")
    print(f"Checks passed: {PASS}; failed: {FAIL}")
    print(f"Total wall time: {time.time() - START:.2f} s")
    print("No O(n^(1/3)), practical-ECDLP, or leading-constant claim is made.")
    if FAIL == 0:
        print("RESULT: ALL CHECKS PASSED")
    else:
        print("RESULT: FAILURES PRESENT")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
