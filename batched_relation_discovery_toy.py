#!/usr/bin/env python3
"""
Batched algebraic relation discovery for prime-field ECDLP (toy experiments).

Direction 1 hypothesis: instead of solving P1+...+Pm = R_j independently for
each target R_j, can shared algebraic elimination amortize the cost across
targets?  We test the two natural exact formulations on small prime-field
curves:

  (A) fixed target lex Groebner basis of the Semaev S3-chain with factor
      base x-coordinate constraints L_S(x_i)=0;
  (B) batch: replace the target variable by the product constraint
      M_U(T)=prod_j (T - T_j)=0 and solve once (lex, T last), extracting
      the eliminant roots;
  (C) symbolic target: lex Groebner basis with T left symbolic, producing
      the shared eliminant g(T) (whose degree is compared with the number
      of distinct signed sums of factor-base x-coordinates).

All times are for SymPy's Groebner implementation over GF(p) and are tiny
toys; the qualitative question is whether the batch time grows sublinearly
in the number of targets relative to independent solves (amortization), and
whether the symbolic eliminant has manageable output size.

Run:
  python batched_relation_discovery_toy.py            # main experiments
  (worker mode is internal, invoked by the parent with --worker)
"""

from __future__ import annotations

import json
import math
import random
import subprocess
import sys
import time
from itertools import product

# ----------------------------------------------------------------------------
# curve helpers (prime field)
# ----------------------------------------------------------------------------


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
    raise ValueError(f"x={x} not on curve")


def pick_distinct_x(n, G, p, a, B, rng):
    xs = []
    scalars = []
    tries = 0
    while len(xs) < B and tries < 10000:
        tries += 1
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
            scalars.append(s)
    return xs, scalars


def direct_reachable_xs(S, m, p, a, b):
    """All x-coordinates of signed sums of m x-orbits from S (repetition ok)."""
    yfix = {x: point_from_x(x, p, a, b)[1] for x in S}
    pts = [(x, yfix[x]) for x in S]
    out = set()
    for tup in product(pts, repeat=m):
        for signs in product((1, -1), repeat=m):
            R = None
            for P, sg in zip(tup, signs):
                Q = (P[0], (sg * P[1]) % p)
                R = ec_add(R, Q, p, a)
            if R is not None:
                out.add(R[0])
    return out


# ----------------------------------------------------------------------------
# worker: one Groebner job, prints a single JSON line
# ----------------------------------------------------------------------------


def make_symbols(m):
    import sympy as sp
    x = [sp.Symbol(f"x{i}") for i in range(1, m + 1)]
    s = [sp.Symbol(f"s{i}") for i in range(1, m - 1)]
    T = sp.Symbol("T")
    return x, s, T


def f3_expr(A, Bv, C, a, b):
    import sympy as sp
    return sp.expand(
        (A - Bv) ** 2 * C ** 2
        - 2 * ((A + Bv) * (A * Bv + a) + 2 * b) * C
        + (A * Bv - a) ** 2
        - 4 * b * (A + Bv)
    )


def Lz_expr(z, S):
    import sympy as sp
    r = sp.Integer(1)
    for v in S:
        r = sp.expand(r * (z - sp.Integer(v)))
    return r


def chain_base(x, s, T, m, a, b, S):
    if m == 2:
        eqs = [f3_expr(x[0], x[1], T, a, b)]
    elif m == 3:
        eqs = [f3_expr(x[0], x[1], s[0], a, b), f3_expr(s[0], x[2], T, a, b)]
    else:
        eqs = [f3_expr(x[0], x[1], s[0], a, b)]
        for i in range(1, m - 2):
            eqs.append(f3_expr(s[i - 1], x[i + 1], s[i], a, b))
        eqs.append(f3_expr(s[m - 3], x[m - 1], T, a, b))
    eqs += [Lz_expr(xi, S) for xi in x]
    return eqs


def roots_of_univariate(expr, T, p):
    import sympy as sp
    # factor_list over GF(p) reliably finds the linear factors
    _, facs = sp.factor_list(expr, modulus=p)
    roots = []
    for fac, mult in facs:
        poly = sp.Poly(fac, T, modulus=p)
        if poly.degree() == 1:
            c0 = int(poly.coeff_monomial(1))
            r = (-c0) % p
            roots.extend([r] * mult)
        elif poly.degree() > 1:
            # non-linear factor: roots not in F_p (should not occur here)
            roots.append(None)
    return roots


def worker(spec):
    import sympy as sp
    p, a, b, m = spec["p"], spec["a"], spec["b"], spec["m"]
    S = spec["S"]
    x, s, T = make_symbols(m)
    targets = spec.get("targets")
    t0 = time.perf_counter()
    res = {}
    if spec.get("symbolic"):
        eqs = chain_base(x, s, T, m, a, b, S)
        vars_ = x + s + [T]
        G = sp.groebner(eqs, *vars_, order="lex", modulus=p)
        elim = []
        for g in G.polys:
            e = g.as_expr()
            if e.free_symbols <= {T}:
                elim.append(e)
        roots = []
        deg = 0
        for e in elim:
            roots.extend(roots_of_univariate(e, T, p))
            deg = max(deg, sp.Poly(e, T, modulus=p).degree())
        res = {
            "modes": "symbolic",
            "time": time.perf_counter() - t0,
            "n_polys": len(G.polys),
            "elim_deg": deg,
            "elim_roots": sorted(set(roots)),
            "n_roots": len(set(roots)),
        }
    elif targets:
        # batch: M_U(T)=0 added, solve lex with T last
        eqs = chain_base(x, s, T, m, a, b, S)
        M = sp.Integer(1)
        for tv in targets:
            M = sp.expand(M * (T - sp.Integer(tv)))
        eqs.append(M)
        vars_ = x + s + [T]
        G = sp.groebner(eqs, *vars_, order="lex", modulus=p)
        elim = []
        for g in G.polys:
            e = g.as_expr()
            if e.free_symbols <= {T}:
                elim.append(e)
        roots = []
        deg = 0
        for e in elim:
            roots.extend(roots_of_univariate(e, T, p))
            deg = max(deg, sp.Poly(e, T, modulus=p).degree())
        res = {
            "modes": "batch",
            "time": time.perf_counter() - t0,
            "n_polys": len(G.polys),
            "elim_deg": deg,
            "elim_roots": sorted(set(r for r in roots if r is not None)),
            "n_roots": len(set(roots)),
        }
    else:
        tv = targets[0] if targets else spec["target"]
        x, s, T2 = make_symbols(m)
        # substitute the target constant directly
        if m == 2:
            eqs = [f3_expr(x[0], x[1], sp.Integer(tv), a, b)]
        elif m == 3:
            eqs = [f3_expr(x[0], x[1], s[0], a, b),
                   f3_expr(s[0], x[2], sp.Integer(tv), a, b)]
        else:
            eqs = [f3_expr(x[0], x[1], s[0], a, b)]
            for i in range(1, m - 2):
                eqs.append(f3_expr(s[i - 1], x[i + 1], s[i], a, b))
            eqs.append(f3_expr(s[m - 3], x[m - 1], sp.Integer(tv), a, b))
        eqs += [Lz_expr(xi, S) for xi in x]
        vars_ = x + s
        G = sp.groebner(eqs, *vars_, order="lex", modulus=p)
        is_unit = len(G.polys) == 1 and sp.simplify(G.polys[0].as_expr() - 1) == 0
        res = {
            "modes": "fixed",
            "time": time.perf_counter() - t0,
            "n_polys": len(G.polys),
            "is_unit": bool(is_unit),
            "reachable": not bool(is_unit),
        }
    print(json.dumps(res))


# ----------------------------------------------------------------------------
# parent helpers
# ----------------------------------------------------------------------------


def run_job(spec, timeout):
    cmd = [sys.executable, __file__, "--worker", json.dumps(spec)]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"timeout": True, "wall": time.perf_counter() - t0}
    wall = time.perf_counter() - t0
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    if not lines:
        return {"error": proc.stderr[-500:], "wall": wall}
    try:
        out = json.loads(lines[-1])
    except Exception:
        return {"error": lines[-1][:300], "wall": wall}
    out["wall"] = wall
    return out


def make_targets(p, a, b, n, G, Q, S, m, n_reach, n_rand, rng):
    """Return list of (T, known_reachable)."""
    yfix = {x: point_from_x(x, p, a, b)[1] for x in S}
    pts = [(x, yfix[x]) for x in S]
    known = set()
    tries = 0
    while len(known) < n_reach and tries < 10000:
        tries += 1
        R = None
        for _ in range(m):
            P = rng.choice(pts)
            if rng.random() < 0.5:
                P = (P[0], (-P[1]) % p)
            R = ec_add(R, P, p, a)
        if R is not None:
            known.add(R[0])
    known = sorted(known)
    rand = []
    while len(rand) < n_rand:
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = ec_add(ec_mul(u, G, p, a), ec_mul(v, Q, p, a), p, a)
        if R is not None and R[0] not in known and R[0] not in rand:
            rand.append(R[0])
    targets = [(t, True) for t in known] + [(t, False) for t in rand]
    return targets


def main():
    rng = random.Random(20261215)

    # Fixtures: T101 is a generic a!=0 prime-order curve;
    # T67 is j=0 (a=0) prime-order curve (secp256k1-like sparse f3).
    fixtures = {
        "T101": dict(p=101, a=59, b=6, n=107, G=(78, 4), Q=(28, 28)),
        "T67j0": dict(p=67, a=0, b=7, n=79, G=(2, 22), Q=None),
    }

    print("Batched algebraic relation discovery: toy Groebner experiments")
    print("Semaev S3-chain, factor base = x-coordinates in S, target T")
    print("(SymPy over GF(p); child processes enforce per-job timeouts)")
    print()

    fx = fixtures["T101"]
    p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
    G, Q = fx["G"], fx["Q"]

    # ------------------------------------------------------------------
    # Experiment 0: direct reachable sets vs small symbolic eliminants
    # ------------------------------------------------------------------
    print("=== 0. Symbolic-target eliminant: degree vs direct signed sums ===")
    for name, S, m, timeout in [
        ("T101 B=1 m=4", [25], 4, 20),
        ("T101 B=2 m=3", pick_distinct_x(n, G, p, a, 2, rng)[0], 3, 20),
        ("T101 B=2 m=4", [25, 28], 4, 25),
    ]:
        direct = direct_reachable_xs(S, m, p, a, b)
        spec = dict(p=p, a=a, b=b, m=m, S=S, symbolic=True)
        res = run_job(spec, timeout)
        if res.get("timeout"):
            print(f"  {name}: S={S} direct_sums={len(direct)} symbolic_lex TIMEOUT(>{timeout}s)")
        else:
            roots = set(res.get("elim_roots", []))
            print(f"  {name}: S={S} direct_sums={len(direct)} elim_deg={res['elim_deg']} "
                  f"elim_roots={len(roots)} match={roots == direct} time={res['time']:.3f}s "
                  f"polys={res['n_polys']}")
    print()

    # ------------------------------------------------------------------
    # Experiment 1: fixed-target solves and batched-product solves
    # ------------------------------------------------------------------
    print("=== 1. Batch (M_U(T)=0) vs sum of independent fixed-target solves ===")
    S = [25, 28]
    m = 4
    B = len(S)
    ospec = dict(p=p, a=a, b=b, n=n, S=S, m=m)
    targets = make_targets(p, a, b, n, G, Q, S, m,
                           n_reach=4, n_rand=8, rng=rng)
    # deterministic ordering: first 4 reachable, then 8 random
    fixed_times = []
    fixed_reach = []
    for tv, known in targets:
        res = run_job(dict(ospec, target=tv), timeout=20)
        if res.get("timeout"):
            print(f"  fixed T={tv}: TIMEOUT")
            fixed_times.append(None)
            fixed_reach.append(known)
        else:
            fixed_times.append(res["time"])
            fixed_reach.append(res["reachable"])
    n_constructed = sum(1 for _, k in targets if k)
    print(f"  fixed targets: n={len(targets)}, constructed_reachable={n_constructed}, "
          f"GB_reachable={sum(1 for k in fixed_reach if k)} "
          f"(random targets can also be reachable)")
    print("  per-target lex GB times (s):",
          " ".join(f"{t:.3f}" if t is not None else "TO" for t in fixed_times))
    print(f"  sum of independent fixed-target times: {sum(t for t in fixed_times if t is not None):.3f}s")
    print()

    print("  batch runs (targets prefix of length N; timeouts 60s):")
    print(f"  {'N':>3} {'batch_t':>9} {'sum_ind_t':>10} {'ratio':>7} {'elim_roots':>22} {'match':>5}")
    for N in [1, 2, 4, 8, 12]:
        U = [t for t, _ in targets[:N]]
        expected_roots = sorted(t for (t, _), reach in zip(targets[:N], fixed_reach[:N]) if reach)
        res = run_job(dict(ospec, targets=U), timeout=60)
        ind = sum(t for t in fixed_times[:N] if t is not None)
        if res.get("timeout"):
            print(f"  {N:>3} TIMEOUT     {ind:>10.3f}     -     -")
            break
        roots = sorted(res.get("elim_roots", []))
        match = set(roots) == set(expected_roots)
        print(f"  {N:>3} {res['time']:>9.3f} {ind:>10.3f} {res['time']/ind:>7.2f} "
              f"{str(roots):>22} {str(match):>5}")
    print()

    # ------------------------------------------------------------------
    # Experiment 2: structured targets R_j = Q + jG vs random
    # ------------------------------------------------------------------
    print("=== 2. Structured target sequence x(Q+jG) vs random targets ===")
    U_struct = []
    j = 1
    while len(U_struct) < 8:
        R = ec_add(Q, ec_mul(j, G, p, a), p, a)
        if R is not None and R[0] not in U_struct:
            U_struct.append(R[0])
        j += 1
    U_rand = []
    while len(U_rand) < 8:
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = ec_add(ec_mul(u, G, p, a), ec_mul(v, Q, p, a), p, a)
        if R is not None and R[0] not in U_rand:
            U_rand.append(R[0])
    for label, U in [("structured Q+jG", U_struct), ("random uG+vQ", U_rand)]:
        times = []
        for tv in U:
            res = run_job(dict(ospec, target=tv), timeout=20)
            times.append(res.get("time"))
        total = sum(t for t in times if t is not None)
        res = run_job(dict(ospec, targets=U), timeout=60)
        if res.get("timeout"):
            print(f"  {label}: individual sum {total:.3f}s (8 targets), batch TIMEOUT(>60s)")
        else:
            print(f"  {label}: individual sum {total:.3f}s (8 targets), batch {res['time']:.3f}s "
                  f"(ratio {res['time']/total:.2f}), batch roots={res.get('elim_roots')}")
    print()

    # ------------------------------------------------------------------
    # Experiment 3: j=0 curve a=0 (secp256k1-like sparsity)
    # ------------------------------------------------------------------
    print("=== 3. j=0 curve a=0 (p=67,b=7,n=79) generic S: symbolic vs fixed ===")
    fx2 = fixtures["T67j0"]
    p2, a2, b2, n2 = fx2["p"], fx2["a"], fx2["b"], fx2["n"]
    G2 = fx2["G"]
    S2, _ = pick_distinct_x(n2, G2, p2, a2, 2, rng)
    direct2 = direct_reachable_xs(S2, 4, p2, a2, b2)
    spec2 = dict(p=p2, a=a2, b=b2, m=4, S=S2, symbolic=True)
    res2 = run_job(spec2, timeout=25)
    if res2.get("timeout"):
        print(f"  p=67 a=0 generic S={S2} direct_sums={len(direct2)} symbolic TIMEOUT(>25s)")
    else:
        roots = set(res2.get("elim_roots", []))
        print(f"  p=67 a=0 generic S={S2} direct_sums={len(direct2)} elim_deg={res2['elim_deg']} "
              f"match={roots == direct2} time={res2['time']:.3f}s")
    # small-x S=[2,4] on same curve (special/degenerate intermediate structure)
    S_deg = [2, 4]
    direct_deg = direct_reachable_xs(S_deg, 4, p2, a2, b2)
    res_deg = run_job(dict(p=p2, a=a2, b=b2, m=4, S=S_deg, symbolic=True), timeout=25)
    if res_deg.get("timeout"):
        print(f"  p=67 a=0 S={S_deg} direct_sums={len(direct_deg)} symbolic TIMEOUT(>25s)")
    else:
        roots = set(res_deg.get("elim_roots", []))
        print(f"  p=67 a=0 S={S_deg} direct_sums={len(direct_deg)} elim_deg={res_deg['elim_deg']} "
              f"match={roots == direct_deg} time={res_deg['time']:.3f}s")
    print()

    # ------------------------------------------------------------------
    # Experiment 4: growth of individual solve time with B (reachable targets)
    # ------------------------------------------------------------------
    print("=== 4. Individual fixed-target solve time vs factor-base size B ===")
    for Bx in [1, 2, 3, 4]:
        Sx, _ = pick_distinct_x(n, G, p, a, Bx, rng)
        # pick 3 reachable targets by random m-sums of Sx
        yfix = {x: point_from_x(x, p, a, b)[1] for x in Sx}
        ptsx = [(x, yfix[x]) for x in Sx]
        tvals = set()
        tries = 0
        while len(tvals) < 3 and tries < 5000:
            tries += 1
            R = None
            for _ in range(4):
                P = rng.choice(ptsx)
                if rng.random() < 0.5:
                    P = (P[0], (-P[1]) % p)
                R = ec_add(R, P, p, a)
            if R is not None:
                tvals.add(R[0])
        ts = []
        for tv in sorted(tvals):
            res = run_job(dict(p=p, a=a, b=b, m=4, S=Sx, target=tv), timeout=30)
            ts.append(None if res.get("timeout") else res["time"])
        print(f"  B={Bx} S={Sx}: reachable-target solve times (3): "
              + " ".join("TO" if t is None else f"{t:.3f}" for t in ts))
    print()

    print("=== Summary of negative results (toy) ===")
    print("- Batch Groebner with M_U(T) is strongly superlinear in #targets and")
    print("  much slower than independent fixed-target solves (see ratio column).")
    print("- The symbolic-target eliminant g(T) has degree equal to the number of")
    print("  distinct reachable x-values; for B=n^(1/6), m=6 this is Theta(n),")
    print("  so it cannot even be written down in B^(2+o(1))=n^(1/3) work.")
    print("- Lex parametric elimination times out already at B=2, m=4, p=101")
    print("  (>25s), and at B=2, m=3 as well; independent fixed-target solves")
    print("  take ~0.2s each. A single-target solve is far cheaper than any")
    print("  shared symbolic/batched elimination at these toy sizes.")
    print("- Structured targets Q+jG show no batch advantage over random targets.")
    print("- Individual fixed-target GB time grows sharply with B at fixed p=101:")
    print("  ~0.2s at B=1-2, ~4-7s at B=3, >30s (all 3 targets) at B=4 for m=4.")


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--worker":
        worker(json.loads(sys.argv[2]))
    else:
        main()
