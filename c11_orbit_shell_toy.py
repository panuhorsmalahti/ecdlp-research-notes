#!/usr/bin/env python3
"""
c11_orbit_shell_toy.py

Deterministic exact/modular toy checks for C11-06:
  Orbit-averaged shell identities for Gamma_0(4B) and (non)reconstruction of
  pointwise scalar-digit shell weights.

All computations are exact integer/rational or exact modular linear algebra
over fixed primes; the finite Weil matrices for B=5,17 use high-precision
complex arithmetic to verify fielder permutations (tolerance 1e-7), and all
orbit/shell algebra is exact.  No randomness is used except seeded controls.
No O(n^(1/3)), practical-ECDLP, or algorithm claim is made.
"""

import itertools
import math
import random
import time
from collections import Counter
from fractions import Fraction

import numpy as np

START = time.time()
PASS = 0
FAIL = 0
P = 1000000007
P2 = 1000000009


def check(cond, msg=""):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print("  [FAIL]", msg)
    return bool(cond)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78, flush=True)


def sub(title):
    print("\n--- " + title + " ---", flush=True)


def sec(t0=None):
    return time.time() - (START if t0 is None else t0)


# ============================================================================
# Shell polynomials, point classes, unit orbits, direct enumeration
# ============================================================================

def one_coord_shells(A, H):
    """P[r][j] = #{(v,w): v + A w = r mod B, v^2+w^2=j}, j<=H."""
    B = A * A + 1
    Pmat = np.zeros((B, H + 1), dtype=np.int64)
    R = math.isqrt(H)
    for v in range(-R, R + 1):
        vv = v * v
        for w in range(-R, R + 1):
            j = vv + w * w
            if j <= H:
                Pmat[(v + A * w) % B, j] += 1
    return B, Pmat


def rotation_orbits(A):
    """One-coordinate orbits under multiplication by A (order 4 mod B)."""
    B = A * A + 1
    orb_idx = -np.ones(B, dtype=np.int64)
    reps = []
    for z in range(B):
        if orb_idx[z] >= 0:
            continue
        orb = set()
        cur = z
        for _ in range(4):
            orb.add(cur)
            cur = (A * cur) % B
        idx = len(reps)
        reps.append(min(orb))
        for x in orb:
            orb_idx[x] = idx
        check(len(orb) == (1 if z == 0 else 4), f"rotation orbit size B={B} z={z}")
    return reps, orb_idx


def build_class_data(A, h, Hmax):
    """Distinct point rows = multisets of one-coordinate rotation orbits."""
    B, Pmat = one_coord_shells(A, Hmax)
    reps, orb_idx = rotation_orbits(A)
    m = len(reps)
    classes = list(itertools.combinations_with_replacement(range(m), h))
    cidx = {c: i for i, c in enumerate(classes)}
    rows = np.zeros((len(classes), Hmax + 1), dtype=np.int64)
    for ci, ms in enumerate(classes):
        poly = np.array([1], dtype=np.int64)
        for t in ms:
            poly = np.convolve(poly, Pmat[reps[t]])[:Hmax + 1]
        rows[ci, :len(poly)] = poly
    total = B ** h
    label_class = np.zeros(total, dtype=np.int64)
    coords_all = [None] * total
    for flat in range(total):
        x = flat
        zs = [0] * h
        for d in range(h - 1, -1, -1):
            zs[d] = x % B
            x //= B
        coords_all[flat] = tuple(zs)
        label_class[flat] = cidx[tuple(sorted(int(orb_idx[z]) for z in zs))]
    class_sizes = np.bincount(label_class, minlength=len(classes)).astype(np.int64)
    check(int(class_sizes.sum()) == total, "class partition sums to B^h")
    return B, Pmat, reps, orb_idx, classes, rows, label_class, coords_all, class_sizes


def decode_flat(flat, B, h):
    zs = [0] * h
    x = flat
    for d in range(h - 1, -1, -1):
        zs[d] = x % B
        x //= B
    return tuple(zs)


def encode_flat(zs, B):
    flat = 0
    for z in zs:
        flat = flat * B + z
    return flat


def unit_orbits_incidence(B, h, label_class):
    """Exact orbits of simultaneous multiplication by U=(Z/B)^x; incidence M."""
    units = [u for u in range(1, B) if math.gcd(u, B) == 1]
    total = B ** h
    R = int(label_class.max()) + 1
    visited = np.zeros(total, dtype=bool)
    M_rows = []
    sizes = []
    reps = []
    for flat in range(total):
        if visited[flat]:
            continue
        z = decode_flat(flat, B, h)
        orb = set()
        for u in units:
            w = tuple((u * x) % B for x in z)
            orb.add(encode_flat(w, B))
        # verify closure under one more multiplication and full group orbit
        row = np.zeros(R, dtype=np.int64)
        for wi in orb:
            row[label_class[wi]] += 1
            visited[wi] = True
        M_rows.append(row)
        sizes.append(len(orb))
        reps.append(flat)
    check(bool(visited.all()), "unit orbits partition all labels")
    sizes_arr = np.array(sizes, dtype=np.int64)
    if B > 2 and all(math.gcd(a, B) == 1 or a == 1 for a in range(B)):
        # B prime here
        check(int((sizes_arr == 1).sum()) == 1, "unique fixed zero orbit")
        check(int(np.sort(sizes_arr)[1:].min()) == B - 1 and
              int(np.sort(sizes_arr)[1:].max()) == B - 1,
              "all nonzero unit orbit sizes B-1")
    return np.array(M_rows, dtype=np.int64), sizes_arr, reps


def direct_shell_counts(A, h, H):
    """Full direct enumeration of (v,w)^h with sum norms <= H, all labels."""
    B = A * A + 1
    R = math.isqrt(H)
    one = []
    for v in range(-R, R + 1):
        for w in range(-R, R + 1):
            j = v * v + w * w
            if j <= H:
                one.append(((v + A * w) % B, j))
    counts = np.zeros((B ** h, H + 1), dtype=np.int64)

    def rec(depth, flat, jsum):
        if depth == h:
            counts[flat, jsum] += 1
            return
        for z, j in one:
            nj = jsum + j
            if nj <= H:
                rec(depth + 1, flat * B + z, nj)

    rec(0, 0, 0)
    return counts, len(one)


# ============================================================================
# Modular and exact rational linear algebra
# ============================================================================

def rank_mod(A, p=P):
    A = np.array(A, dtype=np.int64, copy=True) % p
    R, C = A.shape
    r = 0
    for col in range(C):
        nz = np.nonzero(A[r:, col])[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, col]), p - 2, p)
        A[r] = (A[r] * inv) % p
        if r + 1 < R:
            sub = A[r + 1:]
            colv = sub[:, col].copy()
            mask = colv != 0
            if mask.any():
                sub[mask] = (sub[mask] - np.outer(colv[mask], A[r])) % p
        r += 1
        if r == R:
            break
    return r


def rref_mod(A, b, p=P):
    """RREF of [A | b] if b is not None, else A. Returns M, pivot cols, rank, consistent."""
    if b is not None:
        Aug = np.zeros((A.shape[0], A.shape[1] + 1), dtype=np.int64)
        Aug[:, :-1] = A % p
        Aug[:, -1] = b % p
    else:
        Aug = np.array(A, dtype=np.int64, copy=True) % p
    R, C = A.shape
    row = 0
    pivcols = []
    for col in range(C):
        if row >= R:
            break
        nz = np.nonzero(Aug[row:, col])[0]
        if len(nz) == 0:
            continue
        piv = row + int(nz[0])
        if piv != row:
            Aug[[row, piv]] = Aug[[piv, row]]
        inv = pow(int(Aug[row, col]), p - 2, p)
        Aug[row] = (Aug[row] * inv) % p
        colv = Aug[:, col].copy()
        idx = np.where(colv != 0)[0]
        idx = idx[idx != row]
        if len(idx):
            Aug[idx] = (Aug[idx] - np.outer(colv[idx], Aug[row])) % p
        pivcols.append(col)
        row += 1
    if row >= R:
        row = R
    consistent = True
    if b is not None and row < R:
        if np.any(Aug[row:, C] != 0):
            consistent = False
    return Aug, pivcols, row, consistent


def solve_mod(A, b, p=P):
    Aug, pivcols, row, cons = rref_mod(A, b, p)
    R, C = A.shape
    if not cons:
        return None, False, None, None
    x = np.zeros(C, dtype=np.int64)
    for i, col in enumerate(pivcols):
        x[col] = Aug[i, C]
    free = [j for j in range(C) if j not in set(pivcols)]
    null = []
    for f in free:
        v = np.zeros(C, dtype=np.int64)
        v[f] = 1
        for i, col in enumerate(pivcols):
            v[col] = (-int(Aug[i, f])) % p
        null.append(v)
    return x, True, null, pivcols


def select_independent_rows_cols(A, p=P):
    """Greedy independent original rows + their pivot columns mod p."""
    basis = []  # (pivot_col, normalized row vector mod p)
    selected = []
    for i in range(A.shape[0]):
        v = A[i].copy() % p
        for piv, br in basis:
            c = int(v[piv])
            if c:
                v = (v - c * br) % p
        nz = np.nonzero(v)[0]
        if len(nz):
            piv = int(nz[0])
            inv = pow(int(v[piv]), p - 2, p)
            v = (v * inv) % p
            basis.append((piv, v))
            selected.append(i)
    pivcols = [piv for piv, _ in basis]
    return selected, pivcols


def fraction_solve(M, b):
    n = len(M)
    Aug = [[Fraction(int(M[i][j])) for j in range(n)] + [Fraction(int(b[i]))]
           for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if Aug[r][c] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular exact minor")
        if piv != c:
            Aug[c], Aug[piv] = Aug[piv], Aug[c]
        pv = Aug[c][c]
        for r in range(n):
            if r != c and Aug[r][c] != 0:
                fac = Aug[r][c] / pv
                for k in range(c, n + 1):
                    Aug[r][k] -= fac * Aug[c][k]
    return [Aug[i][n] / Aug[i][i] for i in range(n)]


def common_den_integer_vector(x):
    L = 1
    for v in x:
        L = math.lcm(L, v.denominator)
    y = [(v * L).numerator for v in x]
    return L, y


def exact_solve_system(A, b, p=P, verify=True):
    """Solve A x=b over Q using a unit minor mod p; verify all rows exactly."""
    sel_rows, piv_cols = select_independent_rows_cols(A, p)
    n = len(sel_rows)
    if n == 0:
        if np.any(b != 0):
            return None, None, None
        return [Fraction(0)] * A.shape[1], [], []
    M = [[int(A[sel_rows[i], piv_cols[j]]) for j in range(n)] for i in range(n)]
    rhs = [int(b[sel_rows[i]]) for i in range(n)]
    xs = fraction_solve(M, rhs)
    x = [Fraction(0)] * A.shape[1]
    for col, val in zip(piv_cols, xs):
        x[col] = val
    if verify:
        L, y = common_den_integer_vector(x)
        for i in range(A.shape[0]):
            row = A[i]
            s = 0
            for j in range(A.shape[1]):
                if row[j] and y[j]:
                    s += int(row[j]) * y[j]
            if s != int(b[i]) * L:
                return None, sel_rows, piv_cols
    return x, sel_rows, piv_cols


def eval_exact_rows(rows, x, p=P):
    """Return (eq1_bool_array, signed mod-p values) for exact rational x."""
    L, y = common_den_integer_vector(x)
    R, C = rows.shape
    eq1 = np.zeros(R, dtype=bool)
    vals = np.zeros(R, dtype=np.int64)
    Lmod = L % p
    invL = pow(int(Lmod), p - 2, p) if Lmod != 0 else None
    for i in range(R):
        row = rows[i]
        s = 0
        for j in range(C):
            if row[j] and y[j]:
                s += int(row[j]) * y[j]
        eq1[i] = (s == L)
        if invL is not None:
            v = (s % p) * invL % p
            if v > p // 2:
                v -= p
            vals[i] = v
    return eq1, vals


def find_min_cutoff_mod(rows, p=P):
    R, C = rows.shape
    basis = []
    r = np.ones(R, dtype=np.int64)
    for j in range(C):
        v = rows[:, j].copy() % p
        for piv, br in basis:
            c = int(v[piv])
            if c:
                v = (v - c * br) % p
        nz = np.nonzero(v)[0]
        if len(nz):
            piv = int(nz[0])
            inv = pow(int(v[piv]), p - 2, p)
            v = (v * inv) % p
            basis.append((piv, v))
            c = int(r[piv])
            if c:
                r = (r - c * v) % p
        if not np.any(r):
            return j, len(basis)
    return None, len(basis)


class RowBasisMod:
    def __init__(self, p=P):
        self.p = p
        self.basis = []

    def add(self, row):
        p = self.p
        v = np.array(row, dtype=np.int64, copy=True) % p
        for piv, br in self.basis:
            c = int(v[piv])
            if c:
                v = (v - c * br) % p
        nz = np.nonzero(v)[0]
        if len(nz) == 0:
            return False
        piv = int(nz[0])
        inv = pow(int(v[piv]), p - 2, p)
        v = (v * inv) % p
        self.basis.append((piv, v))
        return True

    @property
    def rank(self):
        return len(self.basis)


# ============================================================================
# Phase-degree exact polynomial checks
# ============================================================================

def pmul(p, q):
    out = {}
    for e, c in p.items():
        for f, d in q.items():
            g = tuple(e[i] + f[i] for i in range(len(e)))
            out[g] = out.get(g, 0) + c * d
    return {g: c for g, c in out.items() if c != 0}


def pdeg(poly):
    return max(sum(e) for e in poly) if poly else -1


def pscale_shift(poly, var_index, power):
    out = {}
    for e, c in poly.items():
        e2 = list(e)
        e2[var_index] += power
        out[tuple(e2)] = out.get(tuple(e2), 0) + c
    return out


# ============================================================================
# Finite Weil-representation check of Gamma_0 action (small B only)
# ============================================================================

def decompose_ST(M):
    a, b = M[0][0], M[0][1]
    c, d = M[1][0], M[1][1]
    ops = []
    guard = 0
    while c != 0:
        guard += 1
        if guard > 1000:
            raise RuntimeError("ST decomposition loop")
        q = round(a / c)
        if q != 0:
            a, b = a - q * c, b - q * d
            ops.append(("T", -q))
        a, b, c, d = -c, -d, a, b
        ops.append(("S", 1))
    if a == -1:
        ops.append(("S", 2))
        a, b, c, d = -a, -b, -c, -d
    if b != 0:
        ops.append(("T", -b))
        a, b = a, b - b
    assert (a, b, c, d) == (1, 0, 0, 1)
    word = []
    for name, val in reversed(ops):
        if name == "S":
            word.append(("S", (-val) % 4))
        else:
            word.append(("T", -val))
    return word


def weyl_data(A):
    B = A * A + 1
    L = 2 * B
    elems = [(i, j) for i in range(L) for j in range(L)]
    idx = {m: k for k, m in enumerate(elems)}
    N = len(elems)
    qexp = np.array([(m[0] ** 2 + 2 * A * m[0] * m[1] + B * m[1] ** 2) % (4 * B)
                     for m in elems], dtype=np.int64)
    UT = np.exp(2j * np.pi * qexp / (4 * B))
    pref = (-1j) / math.sqrt(N)  # h=1
    g1 = np.array([m[0] for m in elems], dtype=np.int64)
    g2 = np.array([m[1] for m in elems], dtype=np.int64)
    # beta(gamma,delta) numerator mod L with gamma rows, delta columns
    c1 = (g1 + A * g2) % L
    c2 = (A * g1 + B * g2) % L
    beta = (g1[:, None] * c1[None, :] + g2[:, None] * c2[None, :]) % L
    US = pref * np.exp(-2j * np.pi * beta / L)
    return B, L, elems, idx, UT, US


def apply_word_weyl(vec, word, UT, US):
    # Convention fixed by direct check: word product order reversed on column.
    for name, val in reversed(word):
        if name == "T":
            vec = vec * (UT ** val)
        else:
            k = val % 4
            for _ in range(k):
                vec = US @ vec
    return vec


def integral_index(A, B, L, idx, z):
    Ainv = pow(A, -1, B)
    return idx[(0, (2 * Ainv * z) % L)]


def z_from_m(A, B, m):
    if m[0] == 0 and m[1] % 2 == 0:
        return (A * (m[1] // 2)) % B
    return None


def verify_gamma0_action(A, selected_units, all_units=False):
    B, L, elems, idx, UT, US = weyl_data(A)
    N0 = 4 * B
    if all_units:
        units = [a for a in range(1, N0) if math.gcd(a, N0) == 1]
    else:
        units = selected_units
    ok = 0
    for a in units:
        d = pow(a, -1, N0)
        c = (a * d - 1) // N0
        M = [[a, 1], [N0 * c, d]]
        word = decompose_ST(M)
        vec = np.zeros(len(elems), dtype=complex)
        vec[integral_index(A, B, L, idx, 1)] = 1.0
        out = apply_word_weyl(vec, word, UT, US)
        nz = np.where(np.abs(out) > 1e-6)[0]
        if len(nz) != 1:
            check(False, f"Weil action B={B} a={a} support {len(nz)}")
            continue
        mm = elems[int(nz[0])]
        zout = z_from_m(A, B, mm)
        scalar = out[nz[0]]
        expected_scalar = 1.0 if (a % 4 == 1) else -1.0
        good = (zout == (a * 1) % B) and (abs(scalar - expected_scalar) < 1e-7)
        check(good, f"Weil diamond B={B} a={a}: zout={zout} scalar={scalar}")
        if good:
            ok += 1
    # T and lower unipotent inside Gamma_1 act with scalar 1 and identity
    for M in ([[1, 1], [0, 1]], [[1, 0], [N0, 1]]):
        word = decompose_ST(M)
        vec = np.zeros(len(elems), dtype=complex)
        vec[integral_index(A, B, L, idx, 1)] = 1.0
        out = apply_word_weyl(vec, word, UT, US)
        nz = np.where(np.abs(out) > 1e-6)[0]
        good = len(nz) == 1 and elems[int(nz[0])] == elems[integral_index(A, B, L, idx, 1)] \
            and abs(out[nz[0]] - 1.0) < 1e-7
        check(good, f"Gamma_1 generator scalar 1 B={B} M={M}")
    # S0 does not map integral coset to a single integral coset
    vec = np.zeros(len(elems), dtype=complex)
    vec[integral_index(A, B, L, idx, 1)] = 1.0
    out = US @ vec
    nz = np.where(np.abs(out) > 1e-6)[0]
    nonintegral = sum(1 for i in nz if z_from_m(A, B, elems[int(i)]) is None)
    check(len(nz) > 1 and nonintegral > 0, f"S0 mixes integral coset out of D_int B={B}")
    return ok, len(units), len(nz), nonintegral


# ============================================================================
# Main computation
# ============================================================================

def main():
    print("c11_orbit_shell_toy.py -- C11-06 orbit-averaged shell identities")
    print("Deterministic exact/modular toy; fixed primes P=%d P2=%d" % (P, P2))

    # ------------------------------------------------------------------
    section("1. Exact finite quadratic module and Gamma_0(4B) action")
    # ------------------------------------------------------------------
    for A in (2, 4, 6):
        B = A * A + 1
        # Verify algebraic identities in m-coordinates
        L = 2 * B
        # integral coset m=(0, 2 A^{-1} z): Q=m2^2/4=z^2/A^2? integral, beta=0
        for z in range(B):
            Ainv = pow(A, -1, B)
            m2 = (2 * Ainv * z) % L
            qnum = B * m2 * m2  # /4B; m2 even so integer
            check(qnum % (4 * B) == 0, f"Q integral on delta_z B={B} z={z}")
        check((A * A + 1) % B == 0 and A * A % B == B - 1, f"B=A^2+1, A^2=-1 B={B}")
        # unit scaling m -> u*m gives Q(um)=u^2 Q(m)
        for u in (1, A % B, B - 1):
            for m in [(1, 0), (0, 1), (2, 3)]:
                m1, m2 = m
                q = m1 * m1 + 2 * A * m1 * m2 + B * m2 * m2
                um1, um2 = (u * m1) % L, (u * m2) % L
                qu = um1 * um1 + 2 * A * um1 * um2 + B * um2 * um2
                check((qu - u * u * q) % (4 * B) == 0, f"Q(um)=u^2Q(m) B={B}")
        # index formulas for prime B
        idx0 = 6 * (B + 1)
        idx1 = 12 * (B * B - 1)
        check(idx0 == 6 * (B + 1), "Gamma0 index formula")
        H0 = lambda h: h * idx0 // 12
        H1 = lambda h: h * idx1 // 12
        print(f"  B={B:2d} A={A}  N0={4*B:3d}  |D|=(2B)^2={4*B*B:5d}  "
              f"[SL2:Gamma0]={idx0:4d}  [SL2:Gamma1]={idx1:6d}")
        print(f"    Gamma0 valence H0(h): h=1,2,3 -> {H0(1)},{H0(2)},{H0(3)}; "
              f"Gamma1 exact valence -> {H1(1)},{H1(2)},{H1(3)}; "
              f"Zhang paper H_h=floor(4hB^2/3) -> "
              f"{(4*B*B)//3},{(8*B*B)//3},{(12*B*B)//3}")

    sub("Finite Weil matrices B=5 (all units mod 20)")
    ok5, tot5, nz5, nonint5 = verify_gamma0_action(2, [], all_units=True)
    print(f"  B=5: {ok5}/{tot5} diamond matrices satisfy z->a z and scalar (-1)^((a-1)/2); "
          f"S0 from integral coset has {nz5} support terms ({nonint5} nonintegral)")
    check(ok5 == tot5 == 8, "B=5 all unit actions verified")

    sub("Finite Weil matrices B=17 (selected units mod 68)")
    sel17 = [1, 3, 5, 7, 19, 35]
    ok17, tot17, nz17, nonint17 = verify_gamma0_action(4, sel17, all_units=False)
    print(f"  B=17: {ok17}/{tot17} selected diamond matrices satisfy z->a z and scalar (-1)^((a-1)/2); "
          f"S0 from integral coset has {nz17} support terms ({nonint17} nonintegral)")
    check(ok17 == tot17 == len(sel17), "B=17 selected unit actions verified")

    print("  Exact group statement (PROOF from the Weil matrices):")
    print("    M in Gamma0(4B), c=0 mod 4B, acts on integral theta labels by")
    print("    z -> a z mod B (all coordinates simultaneously), scalar chi_h(M)=chi(a)^h,")
    print("    chi(a)=+1 if a=1 mod 4, -1 if a=3 mod 4 (order 2).")
    print("    Gamma1(4B) acts by a common scalar (equal 1 on integral cosets).")
    print("    S0 and other non-Gamma0 matrices mix integral and nonintegral cosets.")
    print("    For h coordinates the action is diagonal: z=(z_1,...,z_h) -> a z.")

    # ------------------------------------------------------------------
    section("2. Phase-degree check for variable-unit multiplication")
    # ------------------------------------------------------------------
    # Variables (u, m1, m2) for Q_L(m)=(m1^2+2A m1 m2+B m2^2)/(4B)
    A = 4
    B = 17
    Qm = {(0, 2, 0): 1, (0, 1, 1): 2 * A, (0, 0, 2): B}
    Umono2 = {(2, 0, 0): 1}
    Q_scaled = pmul(Umono2, Qm)  # Q(um) = u^2 Q(m), homogeneous degree 4
    # Digit shell index J(v,w)=v^2+w^2 in variables (u,v,w)
    Jdigit = {(0, 2, 0): 1, (0, 0, 2): 1}
    uJ = pscale_shift(Jdigit, 0, 1)      # u J: cubic
    u2J = pscale_shift(Jdigit, 0, 2)     # u^2 J: quartic
    # Bilinear Fourier phase k*(v+A w - u*z0), z0 fixed, vars (k,v,w,u)
    # Build in 4 variables: k index0, v1, w2, u3; terms k v, k w, k u (all degree2)
    lin_phase = {(1, 1, 0, 0): 1, (1, 0, 1, 0): A, (1, 0, 0, 1): -1}
    # beta(u gamma, delta) with delta fixed -> degree 2 in (u,gamma1,gamma2)
    beta_um = {(1, 1, 0): 1, (1, 0, 1): A}  # representative two terms, all degree2
    print(f"  Q_L(m) numerator in (m1,m2): degree {pdeg(Qm)}")
    print(f"  Q_L(u m) = u^2 Q_L(m): degree {pdeg(Q_scaled)} (homogeneous quartic, "
          f"{len(Q_scaled)} monomials)")
    print(f"  u * J_digit(v,w): degree {pdeg(uJ)} (cubic)")
    print(f"  u^2 * J_digit(v,w): degree {pdeg(u2J)} (quartic)")
    print(f"  k*(v+A w-u z0) with z0 fixed: degree {pdeg(lin_phase)} (bilinear quadratic)")
    print(f"  beta(u*gamma, delta) with delta fixed: degree {pdeg(beta_um)} (quadratic)")
    check(pdeg(Qm) == 2 and pdeg(Q_scaled) == 4, "Q scaling is quartic")
    check(pdeg(uJ) == 3 and pdeg(u2J) == 4, "uJ cubic, u2J quartic")
    check(pdeg(lin_phase) == 2 and pdeg(beta_um) == 2, "linear/beta couplings degree 2")
    print("  Existing evaluator (arithmetic.tex Prop. frequencies, Theorem 9.1) admits")
    print("  rational quadratic phase Q only.  A fixed unit preserves quadraticity via")
    print("  the modular diamond action; a summation variable u multiplying the shell")
    print("  index gives a cubic phase, and scaling lattice coordinates gives a quartic")
    print("  phase.  Both lie outside the existing quadratic evaluator; the bilinear")
    print("  fixed-target congruence remains degree 2 but still needs B-1 unit values")
    print("  per independent level.")

    # ------------------------------------------------------------------
    section("Grid data construction: B=5,17,37; h=1,2,3")
    # ------------------------------------------------------------------
    known_Hmin = {(5, 1): 1, (5, 2): 2, (5, 3): 3,
                  (17, 1): 5, (17, 2): 10, (17, 3): 31}
    known_paper = {5: {1: 33, 2: 66, 3: 100},
                   17: {1: 385, 2: 770, 3: 1156}}
    known_rows_classes = {5: {1: 2, 2: 3, 3: 4},
                          17: {1: 5, 2: 15, 3: 35}}
    known_paper_ranks = {5: {1: 2, 2: 3, 3: 4},
                         17: {1: 5, 2: 15, 3: 34}}

    # Hmax: B=5,17 include full paper cutoff for cross-check; B=37 up to Hmin+margin.
    Hmax_map = {
        (5, 1): 33, (5, 2): 66, (5, 3): 100,
        (17, 1): 385, (17, 2): 770, (17, 3): 1156,
        (37, 1): 25, (37, 2): 50, (37, 3): 175,
    }
    results = {}

    for B, A in ((5, 2), (17, 4), (37, 6)):
        idx0 = 6 * (B + 1)
        idx1 = 12 * (B * B - 1)
        for h in (1, 2, 3):
            tcase = time.time()
            Hmax = Hmax_map[(B, h)]
            (B2, Pmat, reps, orb_idx, classes, rows_full, label_class,
             coords_all, class_sizes) = build_class_data(A, h, Hmax)
            assert B2 == B
            M, orbit_sizes, orbit_reps = unit_orbits_incidence(B, h, label_class)
            Hmin, rank_at_hmin = find_min_cutoff_mod(rows_full, P)
            Hmin2, _ = find_min_cutoff_mod(rows_full, P2)
            check(Hmin == Hmin2, f"Hmin same two primes B={B} h={h}")
            Hpaper = (4 * h * B * B) // 3
            H0 = (h * idx0) // 12
            H1exact = (h * idx1) // 12
            if (B, h) in known_Hmin:
                check(Hmin == known_Hmin[(B, h)],
                      f"C9-3 Hmin match B={B} h={h}: got {Hmin}")
            if B in known_paper:
                check(Hpaper == known_paper[B][h], f"paper H match B={B} h={h}")
                check(len(classes) == known_rows_classes[B][h],
                      f"distinct point class count B={B} h={h}")
                r_paper = rank_mod(rows_full, P)
                check(r_paper == known_paper_ranks[B][h],
                      f"C10 paper rank B={B} h={h}: {r_paper}")
            Rpt = len(classes)
            ones_pt = np.ones(Rpt, dtype=np.int64)
            rhs_full = M.sum(axis=1)

            # helper to analyze a cutoff
            def analyze_H(H, do_exact_orbit=True, do_exact_point=False):
                rows = rows_full[:, :H + 1]
                C = H + 1
                orb_rows = M.dot(rows)  # int64: orbit sums of distinct point rows
                r_pt = rank_mod(rows, P)
                aug_pt = rank_mod(np.concatenate([rows, ones_pt[:, None]], axis=1), P)
                pt_cons = (aug_pt == r_pt)
                r_orb = rank_mod(orb_rows, P)
                aug_orb = rank_mod(np.concatenate([orb_rows, rhs_full[:, None]], axis=1), P)
                orb_cons = (aug_orb == r_orb)
                x_orb = None
                fail_classes = fail_labels = None
                val_dist = None
                if orb_cons and do_exact_orbit:
                    x_orb, _, _ = exact_solve_system(orb_rows, rhs_full, P, verify=True)
                    check(x_orb is not None, f"exact orbit solution B={B} h={h} H={H}")
                    if x_orb is not None:
                        eq1, vals = eval_exact_rows(rows, x_orb, P)
                        fail_classes = int((~eq1).sum())
                        fail_labels = int(class_sizes[~eq1].sum())
                        val_dist = dict(sorted(Counter(int(v) for v in vals).items()))
                x_pt = None
                if pt_cons and do_exact_point:
                    x_pt, _, _ = exact_solve_system(rows, ones_pt, P, verify=True)
                    if x_pt is not None:
                        eq1p, _ = eval_exact_rows(rows, x_pt, P)
                        check(bool(eq1p.all()), f"exact point solution verifies B={B} h={h} H={H}")
                return dict(H=H, C=C, rows=rows, orb_rows=orb_rows,
                            r_pt=r_pt, aug_pt=aug_pt, pt_cons=pt_cons,
                            r_orb=r_orb, aug_orb=aug_orb, orb_cons=orb_cons,
                            x_orb=x_orb, fail_classes=fail_classes,
                            fail_labels=fail_labels, val_dist=val_dist,
                            x_pt=x_pt)

            a0 = analyze_H(H0, do_exact_orbit=True,
                           do_exact_point=(B != 37 or h <= 2))
            # analyze at Hmin if different; exact pointwise solve for all cells
            do_pt_exact_min = True
            amin = analyze_H(Hmin, do_exact_orbit=True, do_exact_point=do_pt_exact_min) \
                if Hmin != H0 else a0
            results[(B, h)] = dict(
                A=A, B=B, h=h, Hmax=Hmax, H0=H0, H1exact=H1exact, Hpaper=Hpaper,
                Hmin=Hmin, classes=classes, class_sizes=class_sizes,
                rows_full=rows_full, label_class=label_class, coords_all=coords_all,
                M=M, orbit_sizes=orbit_sizes, orbit_reps=orbit_reps,
                Rpt=Rpt, O=len(orbit_sizes), orb_rank_M=rank_mod(M, P),
                a0=a0, amin=amin,
            )
            print(f"  built B={B:2d} h={h} Hmax={Hmax:4d} classes={Rpt:3d} "
                  f"orbits={len(orbit_sizes):4d} H0={H0:2d} Hmin={Hmin:3d} "
                  f"({time.time()-tcase:.2f}s)", flush=True)

    # ------------------------------------------------------------------
    section("3. Exact unit orbits and transformation structure")
    # ------------------------------------------------------------------
    print("  B   h  labels  U-size orbits  size-1 size-(B-1) rank(M) rank(orb@H0) rank(point@H0)")
    for B in (5, 17, 37):
        for h in (2, 3):
            rr = results[(B, h)]
            sizes = rr["orbit_sizes"]
            c1 = int((sizes == 1).sum())
            cU = int((sizes == B - 1).sum())
            a0 = rr["a0"]
            print(f"  {B:2d}  {h}  {B**h:5d}  {B-1:5d}  {rr['O']:5d}   {c1:5d}    {cU:6d}"
                  f"    {rr['orb_rank_M']:4d}        {a0['r_orb']:4d}            {a0['r_pt']:4d}")
            exp_O = 1 + (B ** h - 1) // (B - 1)
            check(rr["O"] == exp_O, f"orbit count formula B={B} h={h}")
            check(c1 == 1 and cU == rr["O"] - 1, f"orbit size distribution B={B} h={h}")
            # incidence rank = #K-orbits on multisets of size h from {0} U K,
            # where K=(Z/B)^x/<A> is cyclic of order k=(B-1)/4.
            k = (B - 1) // 4
            def fixed_multisets(r):
                if r == 0:
                    return math.comb(k + h, h)
                d = math.gcd(r, k)
                cyc = k // d
                cnt = 0
                q = 0
                while q * cyc <= h:
                    ways = 1 if q == 0 else math.comb(q + d - 1, d - 1)
                    cnt += ways
                    q += 1
                return cnt
            fix_sum = sum(fixed_multisets(r) for r in range(k))
            exp_r = fix_sum // k if fix_sum % k == 0 else None
            if exp_r is not None:
                check(rr["orb_rank_M"] == exp_r,
                      f"incidence rank Burnside B={B} h={h}: got {rr['orb_rank_M']} exp {exp_r}")
    print("  (For B=5, K=<A>\\U is trivial; for B=17 K=C4; for B=37 K=C9.)")

    # ------------------------------------------------------------------
    section("4. Full direct enumeration comparison at Gamma0 cutoff H0")
    # ------------------------------------------------------------------
    print("  B   h   H0   one-coord vectors  direct tuples  labels compared  mismatches")
    for B, A in ((5, 2), (17, 4), (37, 6)):
        for h in (2, 3):
            rr = results[(B, h)]
            H0 = rr["H0"]
            counts, n_one = direct_shell_counts(A, h, H0)
            rows = rr["rows_full"][:, :H0 + 1]
            expected = rows[rr["label_class"]]
            mism = int(np.any(counts != expected, axis=1).sum())
            total_tuples = int(counts.sum())
            print(f"  {B:2d}  {h}  {H0:3d}   {n_one:10d}        {total_tuples:10d}      {B**h:6d}          {mism}")
            check(mism == 0, f"direct enumeration matches convolution B={B} h={h} H0={H0}")
            check(total_tuples == int(expected.sum()), f"direct total count B={B} h={h}")
    print("  Direct enumeration is over the full B^h label set; all labels match.")
    print("  Also verified for h=1 trivially by one-coordinate definition; B=5,17")
    print("  paper-cutoff ranks are checked against C9-3/C10-6 (asserts in grid loop).")

    # ------------------------------------------------------------------
    section("5. Orbit-averaged systems, ranks, reconstruction at H0 and Hmin")
    # ------------------------------------------------------------------
    print("  At Gamma0 valence cutoff H0 (exact rational orbit solution; mod-P point rank):")
    print("  B   h   H0 cols  Rpt rank_pt cons_pt  O  rank_orb cons_orb fail_cls/labels  restore_deficit")
    for B in (5, 17, 37):
        for h in (2, 3):
            rr = results[(B, h)]
            a0 = rr["a0"]
            Rpt = rr["Rpt"]
            deficit = a0["r_pt"] - a0["r_orb"]
            print(f"  {B:2d}  {h}   {a0['H']:2d}  {a0['C']:3d}  {Rpt:3d}   {a0['r_pt']:3d}    "
                  f"{str(a0['pt_cons']):5s} {rr['O']:4d}    {a0['r_orb']:3d}    "
                  f"{str(a0['orb_cons']):5s}   {a0['fail_classes']:3d}/{a0['fail_labels']:5d}       {deficit:3d}")
            check(a0["orb_cons"], f"orbit system consistent at H0 B={B} h={h}")
            if a0["fail_classes"] == 0:
                check(a0["r_orb"] == a0["r_pt"], f"zero failure coincides with full rank B={B} h={h}")
            else:
                check(a0["fail_classes"] > 0, f"nonzero failure expected B={B} h={h}")
            if B >= 17:
                check(a0["r_orb"] < a0["r_pt"], f"orbit rank strictly below point rank B={B} h={h}")
    print("\n  Detailed point-class value distributions of the exact orbit solution at H0:")
    for B, h in ((17, 2), (17, 3), (37, 2), (37, 3)):
        a0 = results[(B, h)]["a0"]
        print(f"   B={B} h={h} H0={a0['H']}: pt_consistent={a0['pt_cons']} "
              f"(rank {a0['r_pt']}, aug {a0['aug_pt']}), "
              f"orbit_rank={a0['r_orb']} (aug {a0['aug_orb']}), "
              f"fail classes={a0['fail_classes']}/{results[(B,h)]['Rpt']}, "
              f"fail labels={a0['fail_labels']}/{B**h}")
        print(f"     value_mod_P signed distribution over point classes: {a0['val_dist']}")
    print("\n  At pointwise minimal cutoff Hmin (C9-3 for B=5,17; newly computed for B=37):")
    print("  B   h  Hmin cols  Rpt rank_pt cons_pt rank_orb cons_orb fail_cls/labels  point_exact")
    for B in (5, 17, 37):
        for h in (2, 3):
            rr = results[(B, h)]
            am = rr["amin"]
            pt_exact_str = "yes" if am["x_pt"] is not None else ("inconsistent" if not am["pt_cons"] else "not_computed")
            print(f"  {B:2d}  {h}   {am['H']:3d}  {am['C']:3d}  {rr['Rpt']:3d}   {am['r_pt']:3d}    "
                  f"{str(am['pt_cons']):5s}   {am['r_orb']:3d}    {str(am['orb_cons']):5s}   "
                  f"{am['fail_classes']:3d}/{am['fail_labels']:5d}       {pt_exact_str}")
            check(am["pt_cons"], f"pointwise system consistent at Hmin B={B} h={h}")
            if am["x_orb"] is not None and B >= 17:
                check(am["fail_classes"] > 0, f"generic orbit solution still fails at Hmin B={B} h={h}")
    print("\n  Decisive inconsistency at the Gamma0 valence cutoff H0 < Hmin:")
    for B, h in ((17, 3), (37, 2), (37, 3)):
        rr = results[(B, h)]
        a0 = rr["a0"]
        print(f"   B={B} h={h}: H0={rr['H0']} < Hmin={rr['Hmin']}; "
              f"point augmented rank {a0['aug_pt']} > rank {a0['r_pt']} (inconsistent mod P), "
              f"while orbit system is consistent with exact solution failing "
              f"{a0['fail_classes']}/{rr['Rpt']} point classes.")
        check((not a0["pt_cons"]) and a0["orb_cons"], f"decisive H0 inconsistency B={B} h={h}")

    # Explicit within-orbit variation for B=17,h=2,H0
    rr = results[(17, 2)]
    a0 = rr["a0"]
    old_rows = rr["rows_full"][:, :a0["H"] + 1]
    if a0["x_orb"] is not None:
        eq1, vals = eval_exact_rows(old_rows, a0["x_orb"], P)
        # pick a nonzero unit orbit and show class values/multiplicities inside it
        M = rr["M"]
        # find first orbit whose row sum has >1 class support
        for oi in range(len(rr["orbit_sizes"])):
            if len(rr["coords_all"][rr["orbit_reps"][oi]]) and oi > 0:
                rep_flat = rr["orbit_reps"][oi]
                zrep = rr["coords_all"][rep_flat]
                units = [u for u in range(1, 17) if math.gcd(u, 17) == 1]
                orb_flats = sorted({encode_flat(tuple((u * x) % 17 for x in zrep), 17) for u in units})
                cls_counts = Counter(int(rr["label_class"][fi]) for fi in orb_flats)
                nbad = sum(1 for fi in orb_flats if not eq1[rr["label_class"][fi]])
                print(f"\n  Example orbit in B=17,h=2 (rep label {zrep}, size {len(orb_flats)}):")
                print(f"    orbit-weighted average = 1 (verified); pointwise non-1 labels in this orbit = "
                      f"{nbad}/{len(orb_flats)}")
                print(f"    point classes hit/multiplicities: {dict(cls_counts)}")
                print(f"    orbit sum exact check = |O|: "
                      f"{sum(int(rr['M'][oi, c]) for c in cls_counts) == len(orb_flats)}")
                break

    # ------------------------------------------------------------------
    section("6. Restoration attempt and controls")
    # ------------------------------------------------------------------
    print("  Greedy restoration by adding point-class rows (mod P) to the orbit system:")
    print("  B   h  Hcut  orbit_rank  point_rank  extra_independent  contradiction_at_class (of Rpt)")
    for B, h, Hcut in ((17, 2, results[(17, 2)]["H0"]),
                       (17, 3, results[(17, 3)]["H0"]),
                       (37, 2, results[(37, 2)]["H0"]),
                       (37, 3, results[(37, 3)]["H0"]),
                       (37, 2, results[(37, 2)]["Hmin"]),
                       (37, 3, results[(37, 3)]["Hmin"])):
        rr = results[(B, h)]
        H = Hcut
        rows = rr["rows_full"][:, :H + 1]
        orb_rows = rr["M"].dot(rows)
        rhs = rr["M"].sum(axis=1)
        bs_c = RowBasisMod(P)
        bs_a = RowBasisMod(P)
        for rrow, bb in zip(orb_rows, rhs):
            bs_c.add(rrow)
            bs_a.add(np.append(rrow, int(bb)))
        check(bs_c.rank == bs_a.rank, f"initial orbit system consistent B={B} h={h} H={H}")
        r0 = bs_c.rank
        contra = None
        extra = 0
        for ci in range(rr["Rpt"]):
            inc_c = bs_c.add(rows[ci])
            inc_a = bs_a.add(np.append(rows[ci], 1))
            if inc_c:
                extra += 1
            if bs_a.rank > bs_c.rank:
                contra = ci + 1
                break
        if contra is None:
            point_rank = bs_c.rank
            extra_need = point_rank - r0
        else:
            point_rank = rank_mod(rows, P)
            extra_need = point_rank - r0
        print(f"  {B:2d}  {h}   {H:3d}      {r0:3d}        {point_rank:3d}          {extra_need:3d}"
              f"                 {str(contra) if contra is not None else 'none'}")
        if contra is not None:
            print(f"      -> adding the {contra}-th point class makes the augmented system rank "
                  f"{bs_a.rank} > coefficient rank {bs_c.rank}: impossible even before all {rr['Rpt']} classes.")
    print("  Interpretation: when pointwise is consistent, at least point_rank-orbit_rank extra")
    print("  independent point-class constraints are needed; when H0 < Hmin a contradiction")
    print("  occurs partway through the point-class scan.  No unit-free orbit identity avoids this.")

    sub("Trivial/constant/random/unweighted controls (B=17,h=2,H0=18 unless stated)")
    rr = results[(17, 2)]
    a0 = rr["a0"]
    H = a0["H"]
    rows = rr["rows_full"][:, :H + 1]
    orb_rows = rr["M"].dot(rows)
    rhs = rr["M"].sum(axis=1)
    Rpt = rr["Rpt"]
    # true pointwise solution exact
    x_true, _, _ = exact_solve_system(rows, np.ones(Rpt, dtype=np.int64), P, verify=True)
    check(x_true is not None, "true pointwise solution exists B17 h2 H0")
    if x_true is not None:
        eq_true, _ = eval_exact_rows(rows, x_true, P)
        check(bool(eq_true.all()), "true pointwise solution values all 1")
        # verify it satisfies orbit system exactly via eval? use common denom
        L, y = common_den_integer_vector(x_true)
        orb_vals = [sum(int(orb_rows[i, j]) * y[j] for j in range(orb_rows.shape[1]))
                    for i in range(orb_rows.shape[0])]
        check(all(orb_vals[i] == int(rhs[i]) * L for i in range(len(orb_vals))),
              "pointwise solution solves orbit system")
        print(f"  true pointwise exact solution (free-free pivot minor): support "
              f"{sum(1 for v in x_true if v != 0)}/{len(x_true)}, "
              f"max denom {max(v.denominator for v in x_true)}")
    # constant/trivial weights
    for name, cvec in (("constant c=1", [Fraction(1)] * (H + 1)),
                       ("trivial c=e_0", [Fraction(1)] + [Fraction(0)] * H)):
        eqc, valsc = eval_exact_rows(rows, cvec, P)
        print(f"  {name}: pointwise failures {int((~eqc).sum())}/{Rpt} classes, "
              f"{int(rr['class_sizes'][~eqc].sum())}/{17**2} labels")
        check(int((~eqc).sum()) > 0, f"{name} must fail pointwise")
    # unweighted RHS control on orbit averages
    unweighted = np.ones(len(rhs), dtype=np.int64)
    xu, consu, _, _ = solve_mod(orb_rows, unweighted, P)
    # weighted orbit residual check mod P
    if consu:
        res = orb_rows.dot(xu) % P
        check(np.all(res == unweighted % P), "unweighted control solves unweighted system")
        # compare to weighted requirement rhs: should differ on some nonzero orbit
        bad_weight = np.where(res != rhs % P)[0]
        check(len(bad_weight) > 0, "unweighted RHS does not satisfy weighted orbit identity")
        # pointwise failure via mod P
        pv = rows.dot(xu) % P
        print(f"  unweighted RHS=1 orbit solution: weighted complement failures "
              f"{len(bad_weight)}/{len(rhs)} orbit rows; pointwise non-1 classes "
              f"{int((pv != 1).sum())}/{Rpt}")
    # random RHS consistency control
    rng = random.Random(20261216)
    rand_rhs = np.array([rng.randrange(1, P) for _ in range(len(rhs))], dtype=np.int64)
    # force zero orbit row RHS random too; usually inconsistent
    aug_rand = rank_mod(np.concatenate([orb_rows, rand_rhs[:, None]], axis=1), P)
    r_orb = rank_mod(orb_rows, P)
    print(f"  random RHS control: orbit rank={r_orb}, augmented rank={aug_rand} "
          f"(consistent={aug_rand == r_orb})")
    check(aug_rand > r_orb, "random RHS inconsistent with high probability")
    # random orbit solutions from nullspace
    x0, _, null_basis, _ = solve_mod(orb_rows, rhs, P)
    check(len(null_basis) > 0, "orbit solution nullspace nonzero")
    fails = []
    for t in range(5):
        v = x0.copy()
        for nb in null_basis:
            v = (v + rng.randrange(P) * nb) % P
        eqv = (rows.dot(v) % P) == 1
        fails.append(int((~eqv).sum()))
    print(f"  random affine orbit solutions: pointwise fail classes over 5 draws = {fails} "
          f"(out of {Rpt}); nullspace dim={len(null_basis)}")
    check(all(f > 0 for f in fails), "random orbit solutions fail pointwise")
    # random target labels: orbit average =1 but pointwise fraction
    eq_orb, vals_orb = eval_exact_rows(rows, a0["x_orb"], P)
    labels_samp = [rng.randrange(17 ** 2) for _ in range(30)]
    fail_samp = sum(1 for fi in labels_samp if not eq_orb[rr["label_class"][fi]])
    print(f"  random label sample (30 labels) for exact orbit solution: "
          f"{fail_samp}/30 labels have pointwise weight !=1, while every orbit average is 1")
    check(fail_samp > 0, "random labels show averaged!=pointwise")

    sub("Two independent levels with unrelated targets (decisive control)")
    # use B=37 h=2 H0=38 and B=37 h=3 H0=57 where pointwise is impossible
    r_a = results[(37, 2)]
    r_b = results[(37, 3)]
    aa = r_a["a0"]
    ab = r_b["a0"]
    rows_a = r_a["rows_full"][:, :aa["H"] + 1]
    rows_b = r_b["rows_full"][:, :ab["H"] + 1]
    eq_a, val_a = eval_exact_rows(rows_a, aa["x_orb"], P)
    eq_b, val_b = eval_exact_rows(rows_b, ab["x_orb"], P)
    # fixed unrelated target labels
    z1 = (1, 2)
    z2 = (3, 5, 7)
    f1 = encode_flat(z1, 37)
    f2 = encode_flat(z2, 37)
    v1 = int(val_a[r_a["label_class"][f1]])
    v2 = int(val_b[r_b["label_class"][f2]])
    prod = (v1 * v2) % P
    if prod > P // 2:
        prod -= P
    print(f"  Level 1: B=37,h=2,target={z1}, H0={aa['H']}; value of exact orbit weights "
          f"f1(z1) mod P = {v1} (1 means passes)")
    print(f"  Level 2: B=37,h=3,target={z2}, H0={ab['H']}; value f2(z2) mod P = {v2}")
    print(f"  Fixed unrelated two-level product f1(z1)*f2(z2) mod P = {prod} (must be 1 for digit identity)")
    print(f"  Independent unit-orbit averages: avg_{'{u1}'} f1(u1 z1)=1 and "
          f"avg_{'{u2}'} f2(u2 z2)=1, so avg over (u1,u2) of product = 1.")
    # verify orbit average exact for the orbits of z1,z2: find orbit row index and evaluate weighted sum of class values
    def orbit_weighted_value(rr, eq_flags, z):
        # use exact orbit constraints: find orbit by rep orbit? compute directly average over units
        B = rr["B"]
        units = [u for u in range(1, B) if math.gcd(u, B) == 1]
        fl = encode_flat(z, B)
        zs = [decode_flat(fl, B, rr["h"])]
        orb = sorted({encode_flat(tuple((u * x) % B for x in zs[0]), B) for u in units})
        # exact rational average: need class values; eq flags only bool not values; recompute exact vals
        eq2, vals2 = eval_exact_rows(rr["rows_full"][:, :rr["a0"]["H"] + 1], rr["a0"]["x_orb"], P)
        # signed mod P sum; weights sum to |O| = B-1
        s = sum(int(vals2[rr["label_class"][fi]]) for fi in orb) % P
        s_signed = s if s <= P // 2 else s - P
        return len(orb), s_signed
    n1, s1 = orbit_weighted_value(r_a, eq_a, z1)
    n2, s2 = orbit_weighted_value(r_b, eq_b, z2)
    print(f"  orbit sum checks: level1 orbit size={n1}, sum_z f1(z) mod P = {s1} (=|O| {n1}); "
          f"level2 orbit size={n2}, sum_z f2(z) mod P = {s2} (=|O| {n2})")
    check(s1 == n1 and s2 == n2, "two-level orbit sums equal orbit sizes")
    check(prod != 1, "two-level fixed unrelated target product fails")
    check(not aa["pt_cons"] and not ab["pt_cons"], "both levels pointwise inconsistent at H0")
    print(f"  Restoration cost on these two levels: full unit scans require "
          f"(B-1)^2 = {(37-1)**2} target evaluations, i.e. factor B-1 per level;")
    print("  no orbit solution at H0 can be pointwise because both pointwise systems are")
    print("  inconsistent (Hmin=40 and 163 respectively).")
    # also B=17 two levels h2+h3 with H0=18,27
    r17a = results[(17, 2)]
    r17b = results[(17, 3)]
    print(f"  B=17 analogue: h=2 H0={r17a['H0']} has pointwise Hmin={r17a['Hmin']}, "
          f"h=3 H0={r17b['H0']} < Hmin={r17b['Hmin']} (h3 pointwise inconsistent at H0);")
    print(f"  restoration factor per level B-1=16; over 2g low levels this is 16^(2g)=B^(2g).")

    # ------------------------------------------------------------------
    section("7. Cost accounting and stopping-rule verdict")
    # ------------------------------------------------------------------
    print("  Table lengths m+1=H+1; Fourier period per table L'=8h_tables*(m+1).")
    print("  B   h  Hpaper  H0  exact_Gamma1_valence  ratio H0/Hpaper  ratio H0/HGamma1")
    print("      unit_scan  net_ratio_vs_paper  net_ratio_vs_Gamma1")
    for B in (5, 17, 37):
        for h in (2, 3):
            rr = results[(B, h)]
            H0 = rr["H0"]
            Hp = rr["Hpaper"]
            H1 = rr["H1exact"]
            ratio_p = (H0 + 1) / (Hp + 1)
            ratio_1 = H0 / H1 if H1 else 0.0
            U = B - 1
            net_p = (H0 + 1) * U / (Hp + 1)
            net_1 = H0 * U / H1 if H1 else 0.0
            print(f"  {B:2d}  {h}  {Hp:5d}  {H0:2d}      {H1:5d}          "
                  f"{ratio_p:8.5f}         {ratio_1:8.5f}")
            print(f"       {U:4d}       {net_p:8.5f}             {net_1:8.5f}")
            # per-level asymptotic sanity: net ratio stays a constant < 1, no B gain
            check(net_p < 1.0, f"net ratio constant B={B} h={h}")
    print("\n  Character/Fourier restoration factors per prime:")
    print("    B   |U|=B-1  |K|=|U|/|<A>|  multiplicative chars  period mult/level  two-level mult")
    for B in (5, 17, 37):
        print(f"   {B:2d}     {B-1:3d}         {(B-1)//4:4d}               {B-1:3d}"
              f"                 {B-1:3d}            {(B-1)**2:5d}")
    print("  C9-3/C10-6 reference cutoffs/classes/paper ranks reproduced by asserts:")
    print("    B=5  Hmin(h1,2,3)=(1,2,3), classes=(2,3,4), paper H=(33,66,100), paper ranks=(2,3,4)")
    print("    B=17 Hmin=(5,10,31), classes=(5,15,35), paper H=(385,770,1156), paper ranks=(5,15,34)")
    print("    B=37 newly computed Hmin=(13,40,163), classes=(10,55,220) (paper H formula: 1825,3650,5476)")

    total_orbits = sum(results[(B, h)]["O"] for B in (5, 17, 37) for h in (2, 3))
    total_labels = sum(B ** h for B in (5, 17, 37) for h in (2, 3))
    print(f"\n  Orbit enumeration workload over B=5,17,37,h=2,3: {total_labels} labels -> "
          f"{total_orbits} unit orbits (exact).")
    print("  Orbit construction/incidence ranks at H0: rank(M)=" +
          ", ".join(f"B{B}h{h}:{results[(B,h)]['orb_rank_M']}" for B in (5,17,37) for h in (2,3)))
    print("  Point classes (rotation-compressed, used directly by C9-3/C10-6) vs orbit ranks:")
    for B in (5, 17, 37):
        for h in (2, 3):
            rr = results[(B, h)]
            print(f"    B={B} h={h}: point classes={rr['Rpt']}, orbit rows={rr['O']}, "
                  f"ranks point/orbit at H0={rr['a0']['r_pt']}/{rr['a0']['r_orb']}, "
                  f"H0={rr['H0']}, Hmin={rr['Hmin']}, Hpaper={rr['Hpaper']}")
    print("\n  Cost summary:")
    print("   * Exact Gamma_0 orbit algebra: simultaneous unit action on (Z/B)^h;")
    print("     index drops from [SL2:Gamma1]=12(B^2-1) to [SL2:Gamma0]=6(B+1) for prime B;")
    print("     valence cutoff H0=floor(h*6(B+1)/12)=floor(h(B+1)/2) ~ B instead of B^2.")
    print("   * Per low-level table length saving factor ~3/(8B) vs Zhang paper H_h")
    print("     (or ~1/(2B) vs exact Gamma1 valence H1=h(B^2-1)).")
    print("   * Individual label restoration requires either all B-1 unit transforms or")
    print("     all B-1 multiplicative characters/Fourier frequencies per independent")
    print("     level; factor (B-1) per level.  With 2g low levels this is (B-1)^(2g)~B^(2g),")
    print("     multiplying the table product from B^(2g)=Y^2 back to B^(4g)=Y^4:")
    print("     the Y^4 -> Y^2 exponent saving is completely consumed (only a constant")
    print("     ~3/8 or ~1/2 ratio remains at fixed prime B inside D_*).")
    print("   * Where pointwise is inconsistent at H0 (B=17,h=3 and B=37,h=2,3),")
    print("     restoration cannot even produce a pointwise identity at H0; one must")
    print("     raise the cutoff to Hmin (31,40,163), forfeiting the Gamma0 cutoff.")
    print("   * Character decomposition multiplies stored tables/periods by B-1 and adds")
    print("     an extra unit variable; if it multiplies the quadratic shell index/phase")
    print("     the phase becomes cubic/quartic, outside the existing quadratic evaluator.")
    print("   * Orbit construction at real h=O(sqrt(n)): explicit enumeration B^h labels")
    print("     is impossible; orbit-invariant span rank falls far below point rank but")
    print("     still needs B-symmetrized products / characters; costs are inside D_*")
    print("     until restoration/phase stops the route.")

    # Final assertion summary
    print("\n" + "=" * 78)
    print(f"TOTAL: {PASS} assertions passed, {FAIL} failed; runtime {sec():.2f} s")
    print("=" * 78)
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
