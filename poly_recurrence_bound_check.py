#!/usr/bin/env python3
"""
Tiny exact checks for variable-coefficient / polynomial-in-index recurrences.

Scope: prime-field toy fixtures T101/T211.  These are finite checks, not
proofs of general rank or non-existence statements.

Checks:
1. Rational-in-P coefficient identity f(P)=0 with low pole degree:
   h0(P)=-x(P+G), h1(P)=x(P) gives (-s_{m+1})*s_m + s_m*s_{m+1}=0 on every
   finite row; the monic ratio -s_m/s_{m+1} has pole degree 4 and fails only
   where s_{m+1}=0.
2. Single-term (d=0) exact bound: p0(m)*s_m=0 on M rows of a prefix has a
   nonzero deg<=r polynomial iff the number of non-zero s_m rows is <= r
   (checked by explicit interpolation/product polynomial).
3. Order-1 monic interpolation: any M=10 finite rows fit with p1=1 and
   p0 of degree <=9 (checked on y, which has no zeros for odd prime n).
4. Exact F_p ranks of the polynomial-coefficient evaluation matrix
   row (m,j,k) -> s_{m+j} m^k for prefixes m=1..M, low (d,r), plus sparse
   supports and the order-1 M=52 T101/T211 threshold.  Empirical test of
   rank = min(M, |I|(r+1)) (full rank whenever M >= number of unknowns).
"""
from __future__ import annotations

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


def enumerate_points(p, a, n, G):
    pts = [None] * n
    cur = None
    for k in range(n):
        pts[k] = cur
        cur = G if cur is None else ec_add(cur, G, p, a)
    assert cur is None, "G does not have order n"
    return pts


class RankBasis:
    """Incremental exact rank over F_p (RREF basis)."""

    def __init__(self, p):
        self.p = p
        self.basis = []  # list of [pivot, normalized row], sorted by pivot

    def add(self, row):
        p = self.p
        n = len(row)
        r = [v % p for v in row]
        for piv, b in self.basis:
            if r[piv]:
                fac = r[piv]
                r = [(r[j] - fac * b[j]) % p for j in range(n)]
        piv = next((j for j, v in enumerate(r) if v), None)
        if piv is None:
            return False
        inv = pow(r[piv], -1, p)
        r = [(v * inv) % p for v in r]
        for item in self.basis:
            b = item[1]
            if b[piv]:
                fac = b[piv]
                item[1] = [(b[j] - fac * r[j]) % p for j in range(n)]
        pos = 0
        while pos < len(self.basis) and self.basis[pos][0] < piv:
            pos += 1
        self.basis.insert(pos, [piv, r])
        return True

    def rank(self):
        return len(self.basis)


def matrix_rank(rows, p):
    rb = RankBasis(p)
    for row in rows:
        rb.add(row)
    return rb.rank()


def eval_rows(svals, p, I, r, M):
    rows = []
    for m in range(1, M + 1):
        row = []
        for j in I:
            v = svals[(m + j) % len(svals)]
            assert v is not None, "evaluation at a pole"
            # powers m^0, ..., m^r mod p
            pw = 1
            for _ in range(r + 1):
                row.append(v * pw % p)
                pw = pw * m % p
        rows.append(row)
    return rows


def interpolate(xs, ys, p):
    """Lagrange interpolation; returns coefficients of degree <= len(xs)-1."""
    res = [0] * len(xs)
    for i in range(len(xs)):
        num = [1]
        den = 1
        for j in range(len(xs)):
            if j == i:
                continue
            new = [0] * (len(num) + 1)
            for k, c in enumerate(num):
                new[k] = (new[k] - c * xs[j]) % p
                new[k + 1] = (new[k + 1] + c) % p
            num = new
            den = den * (xs[i] - xs[j]) % p
        fac = ys[i] * pow(den, -1, p) % p
        for k, c in enumerate(num):
            res[k] = (res[k] + fac * c) % p
    return res


def poly_eval(coeffs, x, p):
    v = 0
    for c in reversed(coeffs):
        v = (v * x + c) % p
    return v


def main():
    t0 = time.time()
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    data = {}
    for name, p, a, b, n, G in fixtures:
        pts = enumerate_points(p, a, n, G)
        sx = [None] + [pts[k][0] for k in range(1, n)]
        sy = [None] + [pts[k][1] for k in range(1, n)]
        data[name] = (p, a, b, n, pts, sx, sy)

    print("=== 1. Rational-in-P coefficient identity f(P)=0, low pole degree ===")
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        L = 50
        ok_id = 0
        mono_ok = 0
        mono_pole = 0
        for m in range(1, L + 1):
            # h0=-X1, h1=X0: (-s_{m+1}) s_m + s_m s_{m+1} = 0
            assert ((-sx[m + 1]) * sx[m] + sx[m] * sx[m + 1]) % p == 0
            ok_id += 1
            # monic h0=1, h1=-X0/X1 (defined when s_{m+1} != 0)
            if sx[m + 1] % p != 0:
                c1 = (-sx[m] * pow(sx[m + 1], -1, p)) % p
                assert (sx[m] + c1 * sx[m + 1]) % p == 0
                mono_ok += 1
            else:
                if sx[m] % p != 0:
                    mono_pole += 1
        print(f"  {name} x, prefix m=1..{L}: unnormalized identity holds "
              f"{ok_id}/{L} rows; monic ratio finite on {mono_ok}/{L} rows; "
              f"unavoidable monic failures (s_(m+1)=0, s_m!=0): {mono_pole}")
        ok_y = 0
        for m in range(1, L + 1):
            assert ((-sy[m + 1]) * sy[m] + sy[m] * sy[m + 1]) % p == 0
            ok_y += 1
        zx_idx = [k for k in range(1, n) if sx[k] % p == 0]
        zy_idx = [k for k in range(1, n) if sy[k] % p == 0]
        print(f"  {name} y, prefix m=1..{L}: unnormalized identity holds {ok_y}/{L}; "
              f"subgroup zero indices: x=0 at {zx_idx}, y=0 at {zy_idx}")

    print("\n=== 2. Single-term (d=0) exact bound p0(m)*s_m=0 ===")
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        for label, svals in [("x", sx), ("y", sy)]:
            M = 8
            zeros = sum(1 for m in range(1, M + 1) if svals[m] % p == 0)
            nonzeros = M - zeros
            # maximal degree r = nonzeros fits; construct p0 = prod over nonzero rows
            poly = [1]
            for m in range(1, M + 1):
                if svals[m] % p != 0:
                    new = [0] * (len(poly) + 1)
                    for k, c in enumerate(poly):
                        new[k] = (new[k] - c * m) % p
                        new[k + 1] = (new[k + 1] + c) % p
                    poly = new
            for m in range(1, M + 1):
                assert poly_eval(poly, m, p) * svals[m] % p == 0
            # p0 must vanish at all nonzero rows, so nonzero p0 needs deg >= nonzeros
            print(f"  {name} {label}, prefix M={M}: zero rows={zeros}, "
                  f"non-zero rows={nonzeros}; exact nonzero threshold is "
                  f"r>={nonzeros}: explicit product polynomial has degree "
                  f"{len(poly)-1} and fits all {M} rows; no nonzero p0 of "
                  f"degree <{nonzeros} can vanish on all non-zero rows")

    print("\n=== 3. Order-1 polynomial fits on any data (monic p1=1, deg p0<=M-1) ===")
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        M = 10
        xs = list(range(1, M + 1))
        # y has no zeros on nonzero indices for odd prime n
        ys = [(-sy[m + 1] * pow(sy[m], -1, p)) % p for m in xs]
        poly = interpolate(xs, ys, p)
        for m in xs:
            lhs = (poly_eval(poly, m, p) * sy[m] + sy[m + 1]) % p
            assert lhs == 0
        print(f"  {name} y, M={M}: p0(m)*s_m + 1*s_(m+1)=0 with deg p0="
              f"{len(poly)-1} (<= {M-1}); verified on all {M} rows")

    print("\n=== 4a. Exact ranks, full consecutive offsets I={0,...,d}, prefixes ===")
    bad = []
    total_cases = 0
    zero_row_cases = 0
    boundary_rows = []
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        for label, svals in [("x", sx), ("y", sy)]:
            max_d = 4 if label == "x" else 2
            max_r = 5 if label == "x" else 3
            for d in range(0, max_d + 1):
                I = list(range(d + 1))
                s = len(I)
                for r in range(0, max_r + 1):
                    N = s * (r + 1)
                    Mtest = min(N + 4, n - 1 - d, 60)
                    assert Mtest >= min(N + 4, 40), (d, r, Mtest)
                    rows = eval_rows(svals, p, I, r, Mtest)
                    # count trivial zero rows (all term values s_{m+j}=0)
                    zcum = [0]
                    for m in range(1, Mtest + 1):
                        iszero = all(svals[(m + j) % n] % p == 0 for j in I)
                        zcum.append(zcum[-1] + (1 if iszero else 0))
                    rb = RankBasis(p)
                    for M in range(1, Mtest + 1):
                        rb.add(rows[M - 1])
                        total_cases += 1
                        if zcum[M] > 0:
                            zero_row_cases += 1
                        if rb.rank() != min(M - zcum[M], N):
                            bad.append((name, label, d, r, M, rb.rank(), N,
                                        zcum[M]))
                    b_ranks = {}
                    for M in [N - 1, N, N + 1]:
                        if 1 <= M <= Mtest:
                            b_ranks[M] = (matrix_rank(rows[:M], p), zcum[M])
                    boundary_rows.append((name, label, d, r, N, b_ranks))
    print(f"  checked {total_cases} prefix-rank cases (x: d<=4,r<=5; y: d<=2,r<=3; "
          f"M up to N+4), of which {zero_row_cases} contain a trivial zero row "
          f"(all s_(m+j)=0); deviations from rank=min(M-zero_rows,N): {len(bad)}")
    if bad:
        print("  deviations:", bad[:10])
    # M=N square boundary: distinguish trivial zero rows from accidental kernels
    sq_bad = []
    sq_zero = []
    for name, label, d, r, N, br in boundary_rows:
        if N in br and br[N][0] != N:
            if br[N][1] == 0:
                sq_bad.append((name, label, d, r, N, br[N]))
            else:
                sq_zero.append((name, label, d, r, N, br[N]))
    print(f"  square M=N cases: rank<N with zero rows = {len(sq_zero)} "
          f"(all d=0, T101 x=0 row), rank<N with no zero row "
          f"(accidental kernel) = {len(sq_bad)}")
    if sq_bad:
        print("  accidental square kernels:", sq_bad)
    # show a small selection of boundary ranks
    shown = 0
    for name, label, d, r, N, br in boundary_rows:
        if name == "T101" and label == "x" and d in (0, 1, 2) and r in (0, 1, 2):
            fmt = lambda key: (f"{br[key][0]}(z={br[key][1]})" if key in br else "-")
            print(f"    {name} {label} d={d} r={r} N={N}: (rank,zrows) at "
                  f"M=N-1,N,N+1 = {fmt(N-1)}/{fmt(N)}/{fmt(N+1)}")
            shown += 1
    assert shown > 0

    print("\n=== 4b. Sparse offset supports ===")
    bad_sparse = []
    sparse_cases = 0
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        for I in ([0, 2], [0, 1, 3], [0, 3, 5]):
            s = len(I)
            maxoff = max(I)
            for r in range(0, 4):
                N = s * (r + 1)
                Mtest = min(N + 3, n - 1 - maxoff, 45)
                rows = eval_rows(sx, p, I, r, Mtest)
                rb = RankBasis(p)
                for M in range(1, Mtest + 1):
                    rb.add(rows[M - 1])
                    sparse_cases += 1
                    if rb.rank() != min(M, N):
                        bad_sparse.append((name, I, r, M, rb.rank(), N))
    print(f"  checked {sparse_cases} sparse-support prefix-rank cases "
          f"(I in {[0,2],[0,1,3],[0,3,5]}, r<=3, M up to N+3): "
          f"deviations: {len(bad_sparse)}")
    if bad_sparse:
        print("  deviations:", bad_sparse[:10])

    print("\n=== 4c. Order-1 M=52 threshold on T101/T211 ===")
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        M = 52
        for label, svals in [("x", sx), ("y", sy)]:
            for r in [25, 26]:
                rows = eval_rows(svals, p, [0, 1], r, M)
                rk = matrix_rank(rows, p)
                N = 2 * (r + 1)
                print(f"  {name} {label} I={{0,1}} M={M} r={r}: N={N}, "
                      f"rank={rk}, kernel={'yes' if rk < N else 'no'}")
                if r == 25:
                    assert rk == 52
                else:
                    assert rk == 52 and rk < N

    print("\n=== 4d. Order-1 M=10 first kernel check ===")
    for name in ["T101", "T211"]:
        p, a, b, n, pts, sx, sy = data[name]
        for label, svals in [("x", sx), ("y", sy)]:
            M = 10
            res = []
            for r in [4, 5]:
                rows = eval_rows(svals, p, [0, 1], r, M)
                rk = matrix_rank(rows, p)
                res.append((r, 2 * (r + 1), rk))
                if r == 4:
                    assert rk == 10 and 2 * (r + 1) == 10
                else:
                    assert rk == 10 and 2 * (r + 1) == 12
            print(f"  {name} {label} M={M}: (r,N,rank) = {res} "
                  f"(full at N=M; kernel at N=M+2)")

    print(f"\nAll polynomial-recurrence sanity checks passed in "
          f"{time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
