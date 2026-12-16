#!/usr/bin/env python3
"""
F4-style scaling benchmark for m=4 / m=5 Semaev S3-chain systems over GF(p).

Environment note: no Singular/msolve/Macaulay2/WSL distribution or compiler is
installed.  We implement a sparse F4-style Groebner solver (pair selection with
product and chain criteria; same-degree S-polynomial batches reduced by sparse
Gaussian elimination; divisibility normal-form reduction against the current
basis) and validate it against SymPy on small cases.  We report matrix sizes,
basis growth, quotient dimension, degree of regularity, and wall time.

System for signed sum of m factor-base x-orbits equal to target x-coordinate T:
  f3(x1,x2,s1), f3(s1,x3,s2), ..., f3(s_{m-2},x_m,T)   (m-1 equations)
  L_S(x_i) = prod_{s in S}(x_i - s) = 0                 (m equations)
Variables: x1..xm, s1..s_{m-2}  (2m-2 variables over F_p).
f3 has total degree 4; L_S has total degree B.
"""

from __future__ import annotations

import math
import random
import time

# ---------------------------------------------------------------------------
# curve helpers
# ---------------------------------------------------------------------------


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def point_from_x(x, p, a, b):
    rhs = (x * x * x + a * x + b) % p
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def pick_S(n, G, p, a, B, rng):
    xs = []
    while len(xs) < B:
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
    return xs


# ---------------------------------------------------------------------------
# sparse multivariate polynomials
# ---------------------------------------------------------------------------


def pnorm(poly, p):
    return {e: c % p for e, c in poly.items() if c % p}


def padd(A, B, p):
    C = dict(A)
    for e, c in B.items():
        nv = (C.get(e, 0) + c) % p
        if nv:
            C[e] = nv
        elif e in C:
            del C[e]
    return C


def pmul(A, B, p):
    C = {}
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            C[e] = (C.get(e, 0) + c1 * c2) % p
    return {e: c for e, c in C.items() if c}


def pscale(A, c, p):
    c %= p
    if c == 0:
        return {}
    return {e: (v * c) % p for e, v in A.items() if (v * c) % p}


def pvar(i, nvars):
    e = [0] * nvars
    e[i] = 1
    return {tuple(e): 1}


def pconst(c, nvars, p):
    c %= p
    return {(0,) * nvars: c} if c else {}


def f3_third(Avar, Bvar, Cvar, Cconst, nvars, p, a, b):
    XA = pvar(Avar, nvars)
    XB = pvar(Bvar, nvars)
    one = pconst(1, nvars, p)
    C = pvar(Cvar, nvars) if Cvar is not None else pconst(Cconst, nvars, p)
    d = padd(XA, pscale(XB, -1, p), p)
    term1 = pmul(pmul(d, d, p), pmul(C, C, p), p)
    s = padd(XA, XB, p)
    prod = padd(pmul(XA, XB, p), pscale(one, a, p), p)
    bracket = padd(pmul(s, prod, p), pscale(one, 2 * b, p), p)
    term2 = pscale(pmul(bracket, C, p), -2, p)
    xaxb_a = padd(pmul(XA, XB, p), pscale(one, -a, p), p)
    term3 = pmul(xaxb_a, xaxb_a, p)
    term4 = pscale(s, 4 * b, p)
    return pnorm(padd(padd(term1, term2, p),
                      padd(term3, pscale(term4, -1, p), p), p), p)


def L_S_poly(var_idx, S, nvars, p):
    poly = {tuple([0] * nvars): 1}
    for s in S:
        fac = padd(pvar(var_idx, nvars), pconst(-s, nvars, p), p)
        poly = pmul(poly, fac, p)
    return pnorm(poly, p)


def build_system(S, m, Tval, p, a, b):
    nvars = 2 * m - 2
    x_idx = list(range(m))
    s_idx = list(range(m, m + max(0, m - 2)))
    eqs = []
    if m == 2:
        eqs.append(f3_third(x_idx[0], x_idx[1], None, Tval, nvars, p, a, b))
    else:
        eqs.append(f3_third(x_idx[0], x_idx[1], s_idx[0], 0, nvars, p, a, b))
        for i in range(1, m - 2):
            eqs.append(f3_third(s_idx[i - 1], x_idx[i + 1], s_idx[i], 0, nvars, p, a, b))
        eqs.append(f3_third(s_idx[m - 3], x_idx[m - 1], None, Tval, nvars, p, a, b))
    for i in range(m):
        eqs.append(L_S_poly(x_idx[i], S, nvars, p))
    return eqs, nvars


# ---------------------------------------------------------------------------
# sparse F4-style Groebner solver
# ---------------------------------------------------------------------------


def deg(e):
    return sum(e)


def grevlex_key(e):
    return (sum(e), tuple(-x for x in reversed(e)))


def monomials_degree(nvars, k):
    if nvars == 1:
        yield (k,)
        return
    for i in range(k + 1):
        for rest in monomials_degree(nvars - 1, k - i):
            yield (i,) + rest


def mon_add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mon_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mon_div(a, b):
    return all(x >= y for x, y in zip(a, b))


def mon_lcm(a, b):
    return tuple(max(x, y) for x, y in zip(a, b))


def poly_lm(poly):
    return max(poly, key=grevlex_key)


def mul_mon(poly, mon):
    return {mon_add(e, mon): c for e, c in poly.items()}


def poly_sub_scaled(A, c, B, p):
    C = dict(A)
    for e, v in B.items():
        nv = (C.get(e, 0) - c * v) % p
        if nv:
            C[e] = nv
        elif e in C:
            del C[e]
    return C


def normal_form(poly, basis_by_lm, LMs, p):
    row = dict(poly)
    while row:
        lm = max(row, key=grevlex_key)
        div = None
        for L in LMs:
            if mon_div(lm, L):
                div = L
                break
        if div is None:
            break
        g = basis_by_lm[div]
        mon = mon_sub(lm, div)
        fac = row[lm]
        for e, c in g.items():
            en = mon_add(mon, e)
            nv = (row.get(en, 0) - fac * c) % p
            if nv:
                row[en] = nv
            elif en in row:
                del row[en]
    return row


def f4_solve(eqs, nvars, p, time_limit=30.0, use_chain=True):
    t0 = time.perf_counter()
    basis = []          # monic polys with distinct leading monomials
    LMs = []
    basis_by_lm = {}
    unit = False
    timeout = False
    zero = (0,) * nvars

    def add_initial(poly):
        nf = normal_form(pnorm(poly, p), basis_by_lm, LMs, p)
        if not nf:
            return False
        lm = poly_lm(nf)
        inv = pow(nf[lm], -1, p)
        nf = {e: (c * inv) % p for e, c in nf.items()}
        if lm == zero:
            return True  # unit
        basis.append(nf)
        LMs.append(lm)
        basis_by_lm[lm] = nf
        return False

    for eq in eqs:
        if add_initial(eq):
            unit = True
            break
    pairs = []
    seen = set()
    done = set()

    def add_pair(i, j):
        nonlocal pairs
        a, b = (i, j) if i < j else (j, i)
        if a == b or (a, b) in seen:
            return
        li, lj = LMs[a], LMs[b]
        if all(min(x, y) == 0 for x, y in zip(li, lj)):
            return  # product criterion
        l = mon_lcm(li, lj)
        seen.add((a, b))
        pairs.append((deg(l), l, a, b))

    if not unit:
        for i in range(len(basis)):
            for j in range(i + 1, len(basis)):
                add_pair(i, j)

    steps = []
    total_rows = 0
    max_cols = 0
    max_row_terms = 0
    max_step_degree = 0
    while pairs and not unit:
        if time.perf_counter() - t0 > time_limit:
            timeout = True
            break
        pairs.sort(key=lambda x: (x[0], x[1]))
        d = pairs[0][0]
        sel = []
        while pairs and pairs[0][0] == d:
            sel.append(pairs.pop(0))
        # chain criterion against pairs already processed (optional)
        filt = []
        for (dd, l, i, j) in sel:
            redundant = False
            if use_chain:
                for k in range(len(basis)):
                    if k == i or k == j:
                        continue
                    if mon_div(l, LMs[k]):
                        a = (min(i, k), max(i, k))
                        b = (min(j, k), max(j, k))
                        if a in done and b in done:
                            redundant = True
                            break
            if not redundant:
                filt.append((dd, l, i, j))
            done.add((min(i, j), max(i, j)))
        sel = filt
        if not sel:
            continue
        max_step_degree = max(max_step_degree, d)
        rows = []
        all_monos = set()
        for (_, l, i, j) in sel:
            li, lj = LMs[i], LMs[j]
            r1 = mul_mon(basis[i], mon_sub(l, li))
            r2 = mul_mon(basis[j], mon_sub(l, lj))
            rows.append(r1)
            rows.append(r2)
        total_rows += len(rows)
        for r in rows:
            all_monos.update(r.keys())
            max_row_terms = max(max_row_terms, len(r))
        cols = len(all_monos)
        max_cols = max(max_cols, cols)
        # sparse Gaussian elimination (exact-column pivot echelon)
        piv = {}
        for row in rows:
            r = {e: c % p for e, c in row.items() if c % p}
            while r:
                lm = poly_lm(r)
                if lm in piv:
                    fac = r[lm]
                    pr = piv[lm]
                    for e, c in pr.items():
                        nvv = (r.get(e, 0) - fac * c) % p
                        if nvv:
                            r[e] = nvv
                        elif e in r:
                            del r[e]
                else:
                    inv = pow(r[lm], -1, p)
                    piv[lm] = {e: (c * inv) % p for e, c in r.items()}
                    break
        # extract candidates, reduce by current basis, add new basis elements
        new_count = 0
        cand = list(piv.values())
        for np in cand:
            nf = normal_form(np, basis_by_lm, LMs, p)
            if not nf:
                continue
            lm = poly_lm(nf)
            if lm == zero:
                unit = True
                break
            if any(mon_div(lm, L) for L in LMs):
                continue
            inv = pow(nf[lm], -1, p)
            nf = {e: (c * inv) % p for e, c in nf.items()}
            new_id = len(basis)
            basis.append(nf)
            LMs.append(lm)
            basis_by_lm[lm] = nf
            new_count += 1
            for i in range(new_id):
                add_pair(i, new_id)
        steps.append(dict(d=d, pairs=len(sel), rows=len(rows), cols=cols,
                          pivots=len(piv), new=new_count, basis=len(basis),
                          time=time.perf_counter() - t0))
        if unit:
            break

    # quotient dimension / standard monomials
    unit = unit or (zero in basis_by_lm)
    quotient_dim = None
    std_degree_profile = None
    std_monomials = None
    if not unit and not timeout:
        # zero-dimensional iff every variable has a pure power among LMs
        pure_powers = []
        zero_dim = True
        for var in range(nvars):
            exps = [L[var] for L in LMs if all(L[j] == 0 for j in range(nvars) if j != var)]
            if not exps:
                zero_dim = False
                break
            pure_powers.append(min(exps))
        if zero_dim:
            bound = sum(e - 1 for e in pure_powers)
            dim = 0
            profile = []
            std_monomials = []
            for d in range(bound + 1):
                c = 0
                for mon in monomials_degree(nvars, d):
                    if not any(mon_div(mon, L) for L in LMs):
                        c += 1
                        std_monomials.append(mon)
                profile.append(c)
                dim += c
            quotient_dim = dim
            std_degree_profile = profile
        else:
            quotient_dim = None

    # minimal leading monomials (drop LMs divisible by another LM)
    minimal_LMs = [L for L in LMs if not any(L != L2 and mon_div(L, L2) for L2 in LMs)]
    max_LM_deg = max((deg(L) for L in minimal_LMs), default=0)
    return dict(
        unit=unit, timeout=timeout, basis=len(basis), LMs=minimal_LMs,
        quotient_dim=quotient_dim, std_profile=std_degree_profile,
        steps=steps, total_rows=total_rows, max_cols=max_cols,
        max_row_terms=max_row_terms, max_step_degree=max_step_degree,
        max_LM_deg=max_LM_deg, time=time.perf_counter() - t0,
        pairs_processed=len(seen), basis_by_lm=basis_by_lm,
        std_monomials=std_monomials,
    )


# ---------------------------------------------------------------------------
# instances
# ---------------------------------------------------------------------------

FIXTURES = [
    dict(name="T101", p=101, a=59, b=6, n=107, G=(78, 4)),
    dict(name="T211", p=211, a=166, b=158, n=227, G=(155, 121)),
    dict(name="T1009", p=1009, a=1, b=14, n=1013, G=(0, 425)),
]


def make_reachable_target(S, m, p, a, b, rng):
    pts = [point_from_x(x, p, a, b) for x in S]
    while True:
        R = None
        for _ in range(m):
            P = rng.choice(pts)
            if rng.random() < 0.5:
                P = (P[0], (-P[1]) % p)
            R = ec_add(R, P, p, a)
        if R is not None:
            return R[0]


def main():
    rng = random.Random(20261215)
    print("F4-style sparse Groebner scaling benchmark for S3-chain systems")
    print("(no Singular/msolve installed; own F4-style pair/linear-algebra solver)")
    print("system: m-1 f3-chain equations (deg 4) + m L_S(x_i) (deg B); 2m-2 variables")
    print()
    instances = []
    for fx in FIXTURES:
        for m, B in [(4, 2), (4, 3)]:
            instances.append((fx, m, B))
    instances += [(FIXTURES[0], 4, 4), (FIXTURES[0], 5, 2), (FIXTURES[1], 5, 2),
                  (FIXTURES[0], 5, 3), (FIXTURES[2], 5, 2)]
    rows = []
    for fx, m, B in instances:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        S = pick_S(n, G, p, a, B, rng)
        Tval = make_reachable_target(S, m, p, a, b, rng)
        eqs, nvars = build_system(S, m, Tval, p, a, b)
        print(f"--- {fx['name']} m={m} B={B} p={p} n={n} S={S} T={Tval} nvars={nvars} ---")
        res = f4_solve(eqs, nvars, p, time_limit=20.0)
        print(f"  unit={res['unit']} timeout={res['timeout']} basis={res['basis']} "
              f"minLMs={len(res['LMs'])} qdim={res['quotient_dim']} "
              f"rows={res['total_rows']} max_cols={res['max_cols']} "
              f"max_row_terms={res['max_row_terms']} max_step_deg={res['max_step_degree']} "
              f"time={res['time']:.3f}s")
        if res['std_profile']:
            print(f"  std_profile={res['std_profile']}")
        for st in res["steps"]:
            print(f"    step d={st['d']} pairs={st['pairs']:3d} rows={st['rows']:4d} "
                  f"cols={st['cols']:5d} piv={st['pivots']:4d} new={st['new']:2d} "
                  f"basis={st['basis']:3d} t={st['time']:.3f}s")
        rows.append((fx["name"], m, B, p, res))
        print()

    print("=== summary ===")
    print(f"{'fixture':8s} {'m':>2} {'B':>2} {'p':>5} {'nvars':>5} {'qdim':>6} "
          f"{'basis':>5} {'rows':>6} {'maxcols':>7} {'maxdeg':>6} {'time_s':>8} {'status'}")
    for name, m, B, p, res in rows:
        status = "UNIT" if res["unit"] else ("TIMEOUT" if res["timeout"] else "complete")
        print(f"{name:8s} {m:>2} {B:>2} {p:>5} {2*m-2:>5} {str(res['quotient_dim']):>6} "
              f"{res['basis']:>5} {res['total_rows']:>6} {res['max_cols']:>7} "
              f"{res['max_LM_deg']:>6} {res['time']:>8.3f} {status}")

    # cross-check two small cases against SymPy grevlex GB
    try:
        import sympy as sp
        print("\n=== SymPy validation (m=4, B=2, T101) ===")
        fx = FIXTURES[0]
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        S = pick_S(n, G, p, a, 2, random.Random(7))
        Tval = make_reachable_target(S, 4, p, a, b, random.Random(11))
        eqs, nvars = build_system(S, 4, Tval, p, a, b)
        res = f4_solve(eqs, nvars, p, time_limit=20.0)
        # SymPy
        xs = sp.symbols(f'x1:{5}')
        ss = sp.symbols('s1:3')
        vars_ = list(xs) + list(ss)
        def f3sp(A, Bv, C):
            return sp.expand((A - Bv) ** 2 * C ** 2
                             - 2 * ((A + Bv) * (A * Bv + a) + 2 * b) * C
                             + (A * Bv - a) ** 2 - 4 * b * (A + Bv))
        def Lsp(z):
            r = sp.Integer(1)
            for v in S:
                r = sp.expand(r * (z - v))
            return r
        sp_eqs = [f3sp(xs[0], xs[1], ss[0]), f3sp(ss[0], xs[2], ss[1]),
                  f3sp(ss[1], xs[3], sp.Integer(Tval))] + [Lsp(x) for x in xs]
        t0 = time.perf_counter()
        Gb = sp.groebner(sp_eqs, *vars_, order='grevlex', modulus=p)
        tsp = time.perf_counter() - t0
        LMs_sp = [tuple(g.LM(order='grevlex')) for g in Gb.polys]
        pure = []
        zero_dim = True
        for var in range(len(vars_)):
            exps = [L[var] for L in LMs_sp if all(L[j] == 0 for j in range(len(vars_)) if j != var)]
            if not exps:
                zero_dim = False
                break
            pure.append(min(exps))
        dim_sp = None
        if zero_dim:
            bound = sum(e - 1 for e in pure)
            dim_sp = sum(1 for d in range(bound + 1) for mon in monomials_degree(len(vars_), d)
                         if not any(mon_div(mon, L) for L in LMs_sp))
        print(f"  S={S} T={Tval}: F4 unit={res['unit']} qdim={res['quotient_dim']} "
              f"time={res['time']:.3f}s | SymPy timeout/unit={Gb.polys[0].as_expr()==1 if len(Gb.polys)==1 else False} "
              f"qdim={dim_sp} time={tsp:.3f}s")
    except Exception as e:
        print("  SymPy validation skipped/failed:", repr(e))


if __name__ == "__main__":
    main()
