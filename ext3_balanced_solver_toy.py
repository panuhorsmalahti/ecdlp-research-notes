#!/usr/bin/env python3
"""
Balanced-arity index calculus over F_{q^3} with specialized sparse-F4 solver
(secondary family-specific track; NOT prime-field ECDLP).

For E over F_{q^3} (generic coefficients) and factor base x in F_q:
a random target R decomposes as P1+P2+P3 = R with P_i in factor base iff
f4(x1,x2,x3,x_R)=0 for x1,x2,x3 in F_q.  Expanding f4 in the F_q basis
gives 3 polynomial equations (degree up to 4 per variable / total deg 12)
in 3 F_q-variables.  We solve this system with the sparse F4 solver
(f4_chain_scaling_toy.py), extract F_q-rational solutions from the quotient
algebra, recover signs, collect q relations, solve linear algebra mod n,
and verify [alpha]G=Q.
"""

from __future__ import annotations

import math
import random
import time

import f4_chain_scaling_toy as f4


# ---------------------------------------------------------------------------
# F_{q^3} arithmetic (tuple coefficients in basis 1,t,t^2)
# ---------------------------------------------------------------------------


def find_irreducible(q):
    for c0 in range(1, q):
        for c2 in range(q):
            for c1 in range(q):
                # x^3 + c2 x^2 + c1 x + c0 irreducible iff no root in F_q
                if all((x * x * x + c2 * x * x + c1 * x + c0) % q != 0
                       for x in range(q)):
                    return (c0, c1, c2)
    raise RuntimeError("no irreducible cubic")


class GFq3:
    def __init__(self, q, poly):
        self.q = q
        self.poly = poly  # x^3 + c2 x^2 + c1 x + c0
        self.Q = q ** 3
        self.zero = (0, 0, 0)
        self.one = (1, 0, 0)
        # find primitive element
        factors = self._prime_factors(self.Q - 1)
        g = None
        for a0 in range(q):
            for a1 in range(q):
                for a2 in range(q):
                    cand = (a0, a1, a2)
                    if cand == self.zero:
                        continue
                    if all(self._pow_slow(cand, (self.Q - 1) // p) != self.one
                           for p in factors):
                        g = cand
                        break
                if g:
                    break
            if g:
                break
        self.exp = [None] * (self.Q - 1)
        self.log = {}
        cur = self.one
        for i in range(self.Q - 1):
            self.exp[i] = cur
            self.log[cur] = i
            cur = self._mul_slow(cur, g)

    @staticmethod
    def _prime_factors(n):
        out = []
        d = 2
        while d * d <= n:
            if n % d == 0:
                out.append(d)
                while n % d == 0:
                    n //= d
            d += 1
        if n > 1:
            out.append(n)
        return out

    def add(self, a, b):
        q = self.q
        return ((a[0] + b[0]) % q, (a[1] + b[1]) % q, (a[2] + b[2]) % q)

    def sub(self, a, b):
        q = self.q
        return ((a[0] - b[0]) % q, (a[1] - b[1]) % q, (a[2] - b[2]) % q)

    def neg(self, a):
        q = self.q
        return ((-a[0]) % q, (-a[1]) % q, (-a[2]) % q)

    def _mul_slow(self, a, b):
        q = self.q
        c0, c1, c2 = self.poly
        # product polynomial degrees 0..4
        d = [0] * 5
        for i in range(3):
            for j in range(3):
                d[i + j] = (d[i + j] + a[i] * b[j]) % q
        # reduce x^3 = -c2 x^2 - c1 x - c0
        for k in (4, 3):
            coef = d[k]
            if coef:
                # x^k = x^{k-3} * x^3
                shift = k - 3
                d[shift] = (d[shift] - coef * c0) % q
                d[shift + 1] = (d[shift + 1] - coef * c1) % q
                d[shift + 2] = (d[shift + 2] - coef * c2) % q
                d[k] = 0
        return (d[0] % q, d[1] % q, d[2] % q)

    def mul(self, a, b):
        if a == self.zero or b == self.zero:
            return self.zero
        return self.exp[(self.log[a] + self.log[b]) % (self.Q - 1)]

    def inv(self, a):
        if a == self.zero:
            raise ZeroDivisionError
        return self.exp[(-self.log[a]) % (self.Q - 1)]

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def _pow_slow(self, a, e):
        r = self.one
        b = a
        while e:
            if e & 1:
                r = self._mul_slow(r, b)
            b = self._mul_slow(b, b)
            e >>= 1
        return r

    def pow(self, a, e):
        if a == self.zero:
            return self.zero if e > 0 else self.one
        return self.exp[(self.log[a] * e) % (self.Q - 1)]

    def scalar(self, c):
        return (c % self.q, 0, 0)

    def quad_char(self, a):
        if a == self.zero:
            return 0
        return 1 if self.pow(a, (self.Q - 1) // 2) == self.one else -1

    def sqrt(self, a):
        if a == self.zero:
            return self.zero
        if self.quad_char(a) != 1:
            return None
        # generic Tonelli-Shanks in F_{Q}
        Q = self.Q
        if Q % 4 == 3:
            return self.pow(a, (Q + 1) // 4)
        # factor Q-1 = odd * 2^s
        odd = Q - 1
        s = 0
        while odd % 2 == 0:
            odd //= 2
            s += 1
        z = None
        for cand in self.exp:
            if self.quad_char(cand) == -1:
                z = cand
                break
        m = s
        c = self.pow(z, odd)
        t = self.pow(a, odd)
        r = self.pow(a, (odd + 1) // 2)
        while t != self.one:
            i = 1
            t2 = self.mul(t, t)
            while t2 != self.one:
                t2 = self.mul(t2, t2)
                i += 1
            b = self.pow(c, 1 << (m - i - 1))
            r = self.mul(r, b)
            t = self.mul(t, self.mul(b, b))
            c = self.mul(b, b)
            m = i
        return r


# ---------------------------------------------------------------------------
# EC over F_{q^3}
# ---------------------------------------------------------------------------


def ec_add(P, Q, F, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if F.add(y1, y2) == F.zero:
            return None
        lam = F.div(F.add(F.mul(F.scalar(3), F.mul(x1, x1)), A),
                    F.mul(F.scalar(2), y1))
    else:
        lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
    x3 = F.sub(F.sub(F.mul(lam, lam), x1), x2)
    y3 = F.sub(F.mul(lam, F.sub(x1, x3)), y1)
    return (x3, y3)


def ec_mul(k, P, F, A):
    R = None
    X = P
    while k:
        if k & 1:
            R = ec_add(R, X, F, A)
        X = ec_add(X, X, F, A)
        k >>= 1
    return R


def curve_order(F, A, B):
    Q = F.Q
    cnt = 1
    for a0 in range(F.q):
        for a1 in range(F.q):
            for a2 in range(F.q):
                x = (a0, a1, a2)
                rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.mul(A, x)), B)
                c = F.quad_char(rhs)
                if c == 0:
                    cnt += 1
                elif c == 1:
                    cnt += 2
    return cnt


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def find_curve(F, rng):
    Q = F.Q
    while True:
        A = tuple(rng.randrange(F.q) for _ in range(3))
        B = tuple(rng.randrange(F.q) for _ in range(3))
        n = curve_order(F, A, B)
        if is_prime(n) and n > 2 * F.q:
            return A, B, n


def find_point(F, A, B, rng):
    while True:
        x = tuple(rng.randrange(F.q) for _ in range(3))
        rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.mul(A, x)), B)
        y = F.sqrt(rhs)
        if y is not None and y != F.zero:
            return (x, y)


# ---------------------------------------------------------------------------
# 3-variable polynomials over K=F_{q^3}: dict exp(3) -> K tuple
# ---------------------------------------------------------------------------


def kp_add(P, Q, F):
    R = dict(P)
    for e, c in Q.items():
        nv = F.add(R.get(e, F.zero), c)
        if nv == F.zero:
            R.pop(e, None)
        else:
            R[e] = nv
    return R


def kp_scale(P, c, F):
    if c == F.zero:
        return {}
    out = {}
    for e, v in P.items():
        nv = F.mul(v, c)
        if nv != F.zero:
            out[e] = nv
    return out


def kp_mul(P, Q, F):
    R = {}
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            e = (e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2])
            nv = F.add(R.get(e, F.zero), F.mul(c1, c2))
            if nv == F.zero:
                R.pop(e, None)
            else:
                R[e] = nv
    return R


def kp_const(c, F):
    return {} if c == F.zero else {(0, 0, 0): c}


def kp_var(i, F):
    e = [0, 0, 0]
    e[i] = 1
    return {tuple(e): F.one}


def f3_coeff_polys(X1, X2, A, B, F):
    # coefficients c0,c1,c2 in U of S3(X1,X2,U), as K-poly dicts
    # c2=(X1-X2)^2
    d = kp_add(X1, kp_scale(X2, F.neg(F.one), F), F)
    c2 = kp_mul(d, d, F)
    s = kp_add(X1, X2, F)
    prod = kp_add(kp_mul(X1, X2, F), kp_const(A, F), F)
    bracket = kp_add(kp_mul(s, prod, F), kp_const(F.mul(F.scalar(2), B), F), F)
    c1 = kp_scale(bracket, F.scalar(-2 % F.q), F)
    xaxb = kp_add(kp_mul(X1, X2, F), kp_const(F.neg(A), F), F)
    c0 = kp_mul(xaxb, xaxb, F)
    term = kp_scale(s, F.mul(F.scalar(4), B), F)
    c0 = kp_add(c0, kp_scale(term, F.neg(F.one), F), F)
    return c0, c1, c2


def f4_poly_in_x(A, B, xR, F):
    # R = Q(v(a,b) wedge v(c,T)) = (a2 b0-a0 b2)^2 - (a2 b1-a1 b2)(a1 b0-a0 b1)
    X1, X2, X3 = kp_var(0, F), kp_var(1, F), kp_var(2, F)
    a0, a1, a2 = f3_coeff_polys(X1, X2, A, B, F)
    b0, b1, b2 = f3_coeff_polys(X3, kp_const(xR, F), A, B, F)

    def prod_sub(A, B, C, D):  # A*B - C*D
        return kp_add(kp_mul(A, B, F),
                      kp_scale(kp_mul(C, D, F), F.neg(F.one), F), F)

    W20 = prod_sub(a2, b0, a0, b2)
    W21 = prod_sub(a2, b1, a1, b2)
    W10 = prod_sub(a1, b0, a0, b1)
    # Q=(a2 b0-a0 b2)^2 - (a2 b1-a1 b2)(a1 b0-a0 b1)
    # note W21=a2 b1-a1 b2; W10=a1 b0-a0 b1
    return kp_add(kp_mul(W20, W20, F),
                  kp_scale(kp_mul(W21, W10, F), F.neg(F.one), F), F)


def kp_to_components(P, F):
    # expand in basis 1,t,t^2: tuple (c0,c1,c2) already basis coords
    comps = [{}, {}, {}]
    for e, c in P.items():
        for i in range(3):
            if c[i] % F.q:
                comps[i][e] = c[i] % F.q
    return [c for c in comps if c]


# ---------------------------------------------------------------------------
# solve zero-dimensional system and extract F_q roots via quotient algebra
# ---------------------------------------------------------------------------


def det_mod(M, q):
    n = len(M)
    A = [[v % q for v in row] for row in M]
    det = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col]:
                piv = r
                break
        if piv is None:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = (-det) % q
        det = det * A[col][col] % q
        inv = pow(A[col][col], -1, q)
        for r in range(col + 1, n):
            if A[r][col]:
                f = A[r][col] * inv % q
                for c in range(col, n):
                    A[r][c] = (A[r][c] - f * A[col][c]) % q
    return det % q


def nullspace_mod(M, q):
    # returns list of basis vectors for right nullspace
    nrows = len(M)
    ncols = len(M[0])
    A = [[v % q for v in row] for row in M]
    pivots = []
    row = 0
    for col in range(ncols):
        pr = next((r for r in range(row, nrows) if A[r][col]), None)
        if pr is None:
            continue
        A[row], A[pr] = A[pr], A[row]
        inv = pow(A[row][col], -1, q)
        A[row] = [(v * inv) % q for v in A[row]]
        for r in range(nrows):
            if r != row and A[r][col]:
                f = A[r][col]
                A[r] = [(A[r][c] - f * A[row][c]) % q for c in range(ncols)]
        pivots.append(col)
        row += 1
        if row == nrows:
            break
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for r, pc in enumerate(pivots):
            v[pc] = (-A[r][fc]) % q
        basis.append(v)
    return basis


def nf_full(poly, basis_by_lm, LMs, q):
    row = {e: c % q for e, c in poly.items() if c % q}
    while row:
        cand = None
        for m in row:
            if any(f4.mon_div(m, L) for L in LMs):
                if cand is None or f4.grevlex_key(m) > f4.grevlex_key(cand):
                    cand = m
        if cand is None:
            break
        L = next(L for L in LMs if f4.mon_div(cand, L))
        g = basis_by_lm[L]
        mon = f4.mon_sub(cand, L)
        fac = row[cand]
        for e, c in g.items():
            en = f4.mon_add(mon, e)
            nv = (row.get(en, 0) - fac * c) % q
            if nv:
                row[en] = nv
            elif en in row:
                del row[en]
    return row


def extract_solutions(res, eqs, q, rng):
    std = res["std_monomials"]
    d = len(std)
    if d == 0:
        return []
    idx = {m: i for i, m in enumerate(std)}
    basis_by_lm = res["basis_by_lm"]
    LMs = list(basis_by_lm.keys())
    Mvars = []
    for var in range(3):
        mat = [[0] * d for _ in range(d)]
        for j, mon in enumerate(std):
            e = list(mon)
            e[var] += 1
            nf = nf_full({tuple(e): 1}, basis_by_lm, LMs, q)
            for exp, coef in nf.items():
                if exp not in idx:
                    raise RuntimeError("non-standard monomial in NF")
                mat[idx[exp]][j] = (mat[idx[exp]][j] + coef) % q
        Mvars.append(mat)
    sols = set()
    for trial in range(12):
        w = [rng.randrange(1, q) for _ in range(3)]
        ML = [[sum(w[t] * Mvars[t][i][j] for t in range(3)) % q
               for j in range(d)] for i in range(d)]
        for lam in range(q):
            A = [[(ML[i][j] - (lam if i == j else 0)) % q for j in range(d)]
                 for i in range(d)]
            if det_mod(A, q) != 0:
                continue
            ns = nullspace_mod(A, q)
            if len(ns) != 1:
                continue
            v = ns[0]
            vals = []
            ok = True
            for var in range(3):
                wv = [sum(Mvars[var][i][j] * v[j] for j in range(d)) % q
                      for i in range(d)]
                k = next((i for i in range(d) if v[i] % q), None)
                if k is None:
                    ok = False
                    break
                val = wv[k] * pow(v[k], -1, q) % q
                if any(wv[i] % q != val * v[i] % q for i in range(d)):
                    ok = False
                    break
                vals.append(val)
            if ok:
                # verify equations
                def evalp(poly, pt):
                    tot = 0
                    for (i, j, k), c in poly.items():
                        tot = (tot + c * pow(pt[0], i, q) * pow(pt[1], j, q)
                               * pow(pt[2], k, q)) % q
                    return tot
                if all(evalp(e, vals) == 0 for e in eqs):
                    sols.add(tuple(vals))
        if len(sols) >= 1:
            # one random linear form usually separates all solutions; continue
            # a couple of trials to collect more, then stop
            if trial >= 3:
                break
    return sorted(sols)


# ---------------------------------------------------------------------------
# main toy
# ---------------------------------------------------------------------------


def run_q(q, rng):
    poly = find_irreducible(q)
    F = GFq3(q, poly)
    A, B, n = find_curve(F, rng)
    print(f"=== q={q}: F_{q}^3 irred={poly}, Q={F.Q}, curve n={n} ===")
    G = find_point(F, A, B, rng)
    alpha = rng.randrange(2, n - 1)
    Qpt = ec_mul(alpha, G, F, A)
    # factor base x-orbit reps in F_q with y in F_{q^3}
    fb = []
    for c in range(q):
        x = F.scalar(c)
        rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.mul(A, x)), B)
        y = F.sqrt(rhs)
        if y is not None and y != F.zero:
            fb.append((c, x, y))
    Bf = len(fb)
    print(f"  factor base x-values={Bf} (points={2*Bf})")
    # relation collection
    rows = []
    rhs_list = []
    attempts = 0
    solve_total = 0.0
    solve_stats = []
    # known logs for verification? We solve for logs of x-orbits (choosing +y reps)
    # x-orbit reps use point +y; signs in decomposition multiply logs by +-1.
    target_relations = Bf + 1
    max_attempts = 20 * (Bf + 1) + 200
    while len(rows) < target_relations and attempts < max_attempts:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n - 1)
        R = ec_add(ec_mul(u, G, F, A), ec_mul(v, Qpt, F, A), F, A)
        if R is None:
            continue
        xR, yR = R
        t0 = time.perf_counter()
        P = f4_poly_in_x(A, B, xR, F)
        eqs = kp_to_components(P, F)
        if len(eqs) < 3:
            # degenerate; skip
            continue
        # Frobenius / rational-point constraints x_i^q - x_i = 0 (i=0,1,2):
        # without them the component system has positive-dimensional
        # components over the algebraic closure (x_i are forced into F_q).
        for i in range(3):
            e = [0, 0, 0]
            e[i] = q
            lin = [0, 0, 0]
            lin[i] = 1
            eqs.append({tuple(e): 1, tuple(lin): (q - 1) % q})
        res = f4.f4_solve(eqs, 3, q, time_limit=20.0)
        dt = time.perf_counter() - t0
        solve_total += dt
        solve_stats.append((res.get("quotient_dim"), res["basis"], res["total_rows"],
                            res["max_cols"], res["time"], res["timeout"], res["unit"]))
        if res["unit"] or res.get("std_monomials") is None:
            continue
        sols = extract_solutions(res, eqs, q, rng)
        # for each solution x1,x2,x3 in F_q, check factor base and signs
        xv_to_idx = {c: i for i, (c, x, y) in enumerate(fb)}
        for sol in sols:
            if any(c not in xv_to_idx for c in sol):
                continue
            yvals = [fb[xv_to_idx[c]][2] for c in sol]
            pts = [(fb[xv_to_idx[c]][1], yvals[k]) for k, c in enumerate(sol)]
            found_signs = None
            for signs in [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1),
                          (-1, 1, 1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1)]:
                S = None
                for P0, sg in zip(pts, signs):
                    Q0 = P0 if sg == 1 else (P0[0], F.neg(P0[1]))
                    S = ec_add(S, Q0, F, A)
                if S == R:
                    found_signs = (signs, 1)
                    break
                if S is not None and S[0] == R[0] and S[1] == F.neg(R[1]):
                    found_signs = (signs, -1)
                    break
            if found_signs is not None:
                signs, sigma = found_signs
                ncols = Bf + 1
                row = [0] * ncols
                for c, sg in zip(sol, signs):
                    row[xv_to_idx[c]] = (row[xv_to_idx[c]] + sg) % n
                # equation sum c_i log_i = sigma*(u + v alpha)
                row[Bf] = (-sigma * v) % n
                rows.append(row)
                rhs_list.append((sigma * u) % n)
                break
        if len(rows) >= target_relations:
            break
    # solve linear system
    rank, sol = f4_rank_solve(rows, rhs_list, n, Bf + 1)
    print(f"  attempts={attempts}, rows={len(rows)}, rank={rank}/{Bf+1}, "
          f"total solve time={solve_total:.3f}s")
    if solve_stats:
        first = solve_stats[0]
        last = solve_stats[-1]
        print(f"  F4 per-target stats first(qdim,basis,rows,maxcols,time,complete,unit)={first}")
        print(f"  F4 per-target stats last ={last}")
        # average qdim
        qd = [s[0] for s in solve_stats if s[0] is not None]
        if qd:
            print(f"  qdim min/max/avg = {min(qd)}/{max(qd)}/{sum(qd)/len(qd):.1f}")
    if sol is not None:
        alpha_rec = sol[Bf] % n
        ok = (alpha_rec == alpha) and (ec_mul(alpha_rec, G, F, A) == Qpt)
        print(f"  alpha recovered={alpha_rec}, true={alpha}, verified={ok}")
    else:
        print("  no full-rank solution")
    print()


def f4_rank_solve(rows, rhs, mod, ncols):
    M = [[v % mod for v in r] + [b % mod] for r, b in zip(rows, rhs)]
    nr = len(M)
    rank = 0
    piv = []
    for col in range(ncols):
        pr = next((r for r in range(rank, nr) if M[r][col] % mod), None)
        if pr is None:
            continue
        M[rank], M[pr] = M[pr], M[rank]
        inv = pow(M[rank][col], -1, mod)
        M[rank] = [(v * inv) % mod for v in M[rank]]
        for r in range(nr):
            if r != rank and M[r][col] % mod:
                f = M[r][col]
                M[r] = [(M[r][c] - f * M[rank][c]) % mod for c in range(ncols + 1)]
        piv.append(col)
        rank += 1
        if rank == nr:
            break
    for r in range(rank, nr):
        if all(M[r][c] % mod == 0 for c in range(ncols)) and M[r][ncols] % mod != 0:
            return rank, None
    if rank < ncols:
        return rank, None
    sol = [0] * ncols
    for r, col in enumerate(piv):
        sol[col] = M[r][ncols] % mod
    return rank, sol


def main():
    rng = random.Random(20261215)
    # q=11 was attempted separately and exceeded the 180 s total budget;
    # the reproducible default run covers q=3,5,7.
    for q in [3, 5, 7]:
        run_q(q, rng)


if __name__ == "__main__":
    main()
