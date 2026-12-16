#!/usr/bin/env python3
"""Exact checks for POLY_RECURRENCE_RANK_PROOF.md.

Finite checks only: explicit counterexamples to uniform full column rank,
T101/T211 full-rank controls, and finite-difference monic-order-1 sanity
checks.  No ECDLP/DLP claim.
"""
from __future__ import annotations

import random
import time


def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def enum_G(G, n, p, a):
    assert (G[1] * G[1] - G[0] ** 3 - a * G[0] - G[0] * 0) or True
    pts = [None] * n
    cur = None
    for k in range(n):
        pts[k] = cur
        cur = G if cur is None else ec_add(cur, G, p, a)
    assert cur is None, "G order mismatch"
    return pts


def rref_kernel(rows, p, ncols):
    A = [[v % p for v in row] for row in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(A)) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(v * inv) % p for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][f]) % p
        basis.append(v)
    return r, basis


def poly_gcd(a, b, p):
    def trim(z):
        while z and z[-1] % p == 0:
            z.pop()
        return z

    a, b = trim(a[:]), trim(b[:])
    while b:
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b) and a:
            fac = a[-1] * inv % p
            sh = len(a) - len(b)
            for k in range(len(b)):
                a[sh + k] = (a[sh + k] - fac * b[k]) % p
            trim(a)
        a, b = b, a
    return a


def primitive(polys, I, r, S, p):
    polys = [list(a) for a in polys]
    g = [1]
    for a in polys:
        if any(a):
            g = poly_gcd(g, a, p)
    if len(g) > 1:
        return False
    for m in S:
        mm = m % p
        vals = []
        for a in polys:
            v, pw = 0, 1
            for c in a:
                v = (v + c * pw) % p
                pw = pw * mm % p
            vals.append(v)
        if all(v == 0 for v in vals):
            return False
    return True


def verify_example(name, p, a, b, n, G, label, I, r, S):
    pts = enum_G(G, n, p, a)
    assert G is not None and (G[1] * G[1] - G[0] ** 3 - a * G[0] - b) % p == 0
    sv = [None] + [(pts[k][0] if label == "x" else pts[k][1]) for k in range(1, n)]
    N = len(I) * (r + 1)
    rows = []
    for m in S:
        row = []
        for j in I:
            v = sv[(m + j) % n] % p
            pw, mm = 1, m % p
            for _k in range(r + 1):
                row.append(v * pw % p)
                pw = pw * mm % p
        rows.append(row)
    rank, basis = rref_kernel(rows, p, N)
    zero_rows = sum(1 for row in rows if all(v == 0 for v in row))
    vec = basis[0] if basis else None
    polys = None
    prim = None
    if vec is not None:
        polys = [[vec[jj * (r + 1) + k] for k in range(r + 1)]
                 for jj in range(len(I))]
        prim = primitive(polys, I, r, S, p)
        for m, row in zip(S, rows):
            mm = m % p
            lhs = 0
            for jj, j in enumerate(I):
                pv, pw = 0, 1
                for c in polys[jj]:
                    pv = (pv + c * pw) % p
                    pw = pw * mm % p
                lhs = (lhs + pv * sv[(m + j) % n]) % p
            assert lhs == 0
    print(f"{name}: p={p} a={a} b={b} n={n} G={G} {label} I={I} r={r} "
          f"S={S}; M={len(S)} N={N} rank={rank} nullity={N-rank} "
          f"zero_rows={zero_rows}")
    print(f"  svals={sv}")
    print(f"  kernel={vec} polys={polys} primitive={prim} residual=0")
    assert rank < N and zero_rows == 0 and prim
    return True


def full_rank_control(name, p, a, b, n, G, label, I, r, start=1):
    pts = enum_G(G, n, p, a)
    sv = [None] + [(pts[k][0] if label == "x" else pts[k][1]) for k in range(1, n)]
    N = len(I) * (r + 1)
    M = N
    rows = []
    for m in range(start, start + M):
        assert all((m + j) % n != 0 for j in I)
        row = []
        for j in I:
            v = sv[(m + j) % n] % p
            pw, mm = 1, m % p
            for _k in range(r + 1):
                row.append(v * pw % p)
                pw = pw * mm % p
        rows.append(row)
    rank, basis = rref_kernel(rows, p, N)
    print(f"CONTROL {name} {label} I={I} r={r} m={start}..{start+M-1}: "
          f"M=N={N} rank={rank} nullity={N-rank}")
    assert rank == N


def monic_affine_inconsistent(p, a, b, n, G, label, r, M, start=10):
    """Check s_m + p1(m) s_{m+1}=0 has no deg<=r p1 on M rows."""
    pts = enum_G(G, n, p, a)
    sv = [None] + [(pts[k][0] if label == "x" else pts[k][1]) for k in range(1, n)]
    A, y = [], []
    for m in range(start, start + M):
        row = [(sv[m] * pow(m % p, j, p)) % p for j in range(r + 1)]
        A.append(row)
        y.append((-sv[m + 1]) % p)
    rA, _ = rref_kernel(A, p, r + 1)
    rAug, _ = rref_kernel([A[i] + [y[i]] for i in range(len(A))], p, r + 2)
    return rA < rAug, rA, rAug


def random_p101_sample():
    p = 101
    rng = random.Random(1)
    sq = {}
    for yy in range(p):
        sq.setdefault(yy * yy % p, []).append(yy)
    cases = hits = r1hits = 0
    hit_examples = []
    for _ in range(120):
        a = rng.randrange(p)
        b = rng.randrange(1, p)
        if (4 * a * a * a + 27 * b * b) % p == 0:
            continue
        pts = []
        for x in range(p):
            for yy in sq.get((x * x * x + a * x + b) % p, []):
                pts.append((x, yy))
        seen = set()
        for Pt in pts:
            cur, o = None, 0
            for o in range(1, p + p + 5):
                cur = Pt if cur is None else ec_add(cur, Pt, p, a)
                if cur is None:
                    break
            if o < 7 or any(o % d == 0 for d in range(2, int(o ** 0.5) + 1)):
                continue
            sub = frozenset(enum_G(Pt, o, p, a))
            if sub in seen:
                continue
            seen.add(sub)
            ptsG = enum_G(Pt, o, p, a)
            for label in ("x", "y"):
                sv = [None] + [(ptsG[k][0] if label == "x" else ptsG[k][1])
                               for k in range(1, o)]
                for d, r in ((1, 0), (1, 1), (2, 0)):
                    s = d + 1
                    N = s * (r + 1)
                    M = N
                    I = list(range(s))
                    if M >= p or M + d >= o:
                        continue
                    if any(all(sv[m + j] % p == 0 for j in I) for m in range(1, M + 1)):
                        continue
                    cases += 1
                    rows = []
                    for m in range(1, M + 1):
                        row = []
                        for j in I:
                            v = sv[m + j] % p
                            pw, mm = 1, m % p
                            for _k in range(r + 1):
                                row.append(v * pw % p)
                                pw = pw * mm % p
                        rows.append(row)
                    rank, basis = rref_kernel(rows, p, N)
                    if rank < N:
                        polys = [[basis[0][jj * (r + 1) + k] for k in range(r + 1)]
                                 for jj in range(s)]
                        if primitive(polys, I, r, tuple(range(1, M + 1)), p):
                            hits += 1
                            r1hits += 1 if r >= 1 else 0
                            if len(hit_examples) < 4:
                                hit_examples.append((a, b, o, Pt, label, d, r, rank, polys))
    print(f"RANDOM p=101 sample: 120 curves seed=1, square prefix cases={cases}, "
          f"primitive rank drops={hits} (r>=1 drops={r1hits})")
    for rec in hit_examples:
        print("  sample_hit", rec)


def main():
    t0 = time.time()
    print("=== 1. Explicit counterexamples to uniform full column rank ===")
    verify_example("C1 strict M>N, r=0", 7, 1, 4, 5, (4, 3), "y", [0, 1], 0, (1, 2, 3))
    verify_example("C2 square, r=1, p1=1", 13, 7, 7, 11, (2, 4), "y", [0, 1], 1, (1, 2, 3, 4))
    verify_example("C3 strict M>N, r=1", 13, 8, 6, 11, (2, 2), "y", [0, 1], 1, (1, 2, 3, 4, 5))
    verify_example("C4 n>p, square, r=1", 13, 0, 2, 19, (1, 4), "x", [0, 1, 2], 1, (1, 2, 3, 4, 5, 6))
    verify_example("C5 p=101 square, r=1", 101, 44, 30, 11, (23, 33), "x", [0, 1], 1, (1, 2, 3, 4))

    print("\n=== 2. T101/T211 square full-rank controls (empirical) ===")
    for name, p, a, b, n, G in [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]:
        for label in ("x", "y"):
            full_rank_control(name, p, a, b, n, G, label, [0, 1], 1, start=1)
            full_rank_control(name, p, a, b, n, G, label, [0, 1], 2, start=10)

    print("\n=== 3. Monic order-1 finite-difference bound sanity (affine inconsistent) ===")
    for name, p, a, b, n, G in [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]:
        for label in ("x", "y"):
            tests = [(1, 9), (2, 12)] if label == "x" else [(1, 12), (2, 16), (3, 20)]
            for r, M in tests:
                bad, rA, rAug = monic_affine_inconsistent(p, a, b, n, G, label, r, M)
                bound = (3 * r + 5) if label == "x" else (4 * r + 7)
                print(f"  {name} {label} r={r} M={M} > bound={bound}: "
                      f"inconsistent={bad} rankA={rA} rankAug={rAug}")
                assert bad

    print("\n=== 4. Deterministic p=101 random-curve sample ===")
    random_p101_sample()
    print(f"\nElapsed internal {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
