#!/usr/bin/env python3
"""
Hybrid / intermediate-subfield descent options over F_{q^6} (family-specific).

NOT prime-field ECDLP.  Uses the same generic prime-order curves over F_{q^6}
as M5_EXT6_TOY (A,B not in any proper subfield, factor base points x in a
subfield / F_q-linear subspace).

Implemented exact toys, q=3 and q=5:
  * H1: intermediate quadratic base F_{q^2}, arity m=3, x_1,x_2,x_3 in F_{q^2};
        S_4(x1,x2,x3,x_R)=0 is 3 quartic equations over F_{q^2} (6 scalar
        F_q equations, degree<=4 per scalar variable, total degree<=12).
        Exact solver: iterate (x1,x2) in F_{q^2}^2, compute f_4(x1,x2,x_R,z),
        decompose coefficients into 3 F_{q^2}-components, take GCD in z,
        find F_{q^2}-roots.
  * H2: intermediate cubic base F_{q^3}, arity m=2, x_1,x_2 in F_{q^3};
        S_3(x1,x2,x_R)=0 is 2 quartic equations over F_{q^3} (bidegree (2,2);
        6 scalar F_q equations, degree<=2 per scalar variable, total<=4).
        Exact solver: iterate x1 in F_{q^3}, form the two quadratic-in-x2
        equations over F_{q^3}, take GCD, find F_{q^3}-roots.
  * Direct m=2 baseline on the same curves/factor base x in F_q and same walk.
  * Component-stage early-rejection counts (exact over full tuple spaces).
  * End-to-end relation collection, signed point-sum checks, dense LA,
    verified discrete logs, on the same target walks as M5_EXT6_TOY.

All arithmetic uses the ext6_index_calculus_toy log/exp tables (O(q^6)
memory, not scalable); timings are toy measurements, not asymptotic claims.
"""

from __future__ import annotations

import itertools
import random
import time

import ext6_index_calculus_toy as ext6
import m5_ext6_toy as m5


# ---------------------------------------------------------------------------
# subfield K = F_{q^r} inside F_{q^6}, basis {1,theta,...,theta^{e-1}},
# and coordinate table coords[z] = (c_0,...,c_{e-1}) in K^e
# ---------------------------------------------------------------------------

def subfield_elements(F, q, r):
    Q = F.Q
    return [x for x in range(Q) if F.pow(x, q ** r) == x]


def build_subfield_coords(F, q, r, K):
    e = 6 // r
    Q = F.Q
    Kset = set(K)
    t0 = time.perf_counter()
    for theta in range(Q):
        if theta in Kset:
            continue
        pows = [1]
        for _ in range(1, e):
            pows.append(F.mul(pows[-1], theta))
        coords = [None] * Q
        ok = True
        for c in itertools.product(K, repeat=e):
            v = 0
            for ci, pi in zip(c, pows):
                if ci and pi:
                    v = F.add(v, F.mul(ci, pi))
            if coords[v] is not None:
                ok = False
                break
            coords[v] = c
        if ok:
            assert all(x is not None for x in coords)
            return theta, pows, coords, time.perf_counter() - t0
    raise RuntimeError("no K-basis found")


def check_coords(F, K, pows, coords, seed=777, trials=25):
    rng = random.Random(seed)
    Q = F.Q
    ok = 0
    for _ in range(trials):
        z = rng.randrange(Q)
        c = coords[z]
        v = 0
        for ci, pi in zip(c, pows):
            if ci and pi:
                v = F.add(v, F.mul(ci, pi))
        if v == z:
            ok += 1
    return ok


# ---------------------------------------------------------------------------
# univariate polynomial arithmetic over K (coefficients are F-element ints in K)
# all field operations use F.mul/add/sub/inv restricted to the subfield K
# ---------------------------------------------------------------------------

def k_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def k_divmod(F, a, b):
    a = k_trim(a)
    b = k_trim(b)
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    invlc = F.inv(b[-1])
    db = len(b) - 1
    qout = [0] * max(0, len(a) - len(b) + 1)
    r = a[:]
    while r and len(r) - 1 >= db:
        sh = len(r) - 1 - db
        c = F.mul(r[-1], invlc)
        qout[sh] = c
        if c:
            for j in range(db + 1):
                r[sh + j] = F.sub(r[sh + j], F.mul(c, b[j]))
        k_trim(r)
        r = k_trim(r)
    return k_trim(qout), r


def k_gcd(F, a, b):
    a = k_trim(a)
    b = k_trim(b)
    while b:
        _, r = k_divmod(F, a, b)
        a, b = b, r
    if a:
        inv = F.inv(a[-1])
        a = [F.mul(c, inv) for c in a]
    return k_trim(a)


def k_eval(F, p, x):
    v = 0
    for c in reversed(p):
        v = F.add(F.mul(v, x), c)
    return v


def k_roots(F, p, Klist):
    p = k_trim(p)
    if not p:
        return list(Klist)
    return [x for x in Klist if k_eval(F, p, x) == 0]


# ---------------------------------------------------------------------------
# H2 solver: x1,x2 in K = F_{q^3}, S_3(x1,x2,x_R)=0
# f_3(a,b,z) as a polynomial in b:
#   C2 = (a-z)^2
#   C1 = -2 a z^2 - 2(a^2+A) z - 2 A a - 4B
#   C0 = a^2 z^2 - 2(aA+2B) z + A^2 - 4B a
# Decompose C0,C1,C2 into e=2 K-coordinates; each coordinate gives a quadratic
# in b over K; common roots via GCD.
# ---------------------------------------------------------------------------

def h2_solve(F, A, B, K3, coords3, R):
    xR = R[0]
    z = xR
    z2 = F.mul(z, z)
    two = F.const(2)
    four = F.const(4)
    A2 = F.mul(A, A)
    sols = []
    slices = 0
    gcd_nontriv = 0
    for a in K3:
        slices += 1
        a2 = F.mul(a, a)
        d = F.sub(a, z)
        C2 = F.mul(d, d)
        C1 = F.neg(F.mul(F.mul(two, a), z2))
        C1 = F.sub(C1, F.mul(two, F.mul(F.add(a2, A), z)))
        C1 = F.sub(C1, F.mul(two, F.mul(A, a)))
        C1 = F.sub(C1, F.mul(four, B))
        C0 = F.mul(a2, z2)
        C0 = F.sub(C0, F.mul(two, F.mul(F.add(F.mul(a, A), F.mul(two, B)), z)))
        C0 = F.add(C0, A2)
        C0 = F.sub(C0, F.mul(four, F.mul(B, a)))
        c0 = coords3[C0]
        c1 = coords3[C1]
        c2 = coords3[C2]
        q0 = k_trim([c0[0], c1[0], c2[0]])
        q1 = k_trim([c0[1], c1[1], c2[1]])
        if not q0 and not q1:
            for b in K3:
                sols.append((a, b))
            gcd_nontriv += len(K3)
            continue
        g = k_gcd(F, q0, q1)
        if len(g) >= 2:
            gcd_nontriv += 1
            for b in k_roots(F, g, K3):
                if ((not q0) or k_eval(F, q0, b) == 0) and \
                   ((not q1) or k_eval(F, q1, b) == 0):
                    sols.append((a, b))
    return sols, {"slices": slices, "gcd_nontriv": gcd_nontriv}


# ---------------------------------------------------------------------------
# H1 solver: x1,x2,x3 in K = F_{q^2}, S_4(x1,x2,x3,x_R)=0
# f_4(x1,x2,x_R,z) = m5.f4_poly_z(F,A,B,x1,x2,x_R) (polynomial in z over F).
# Decompose its coefficients into e=3 K-coordinates; each coordinate gives a
# polynomial in z over K (degree <=4); common roots via GCD.
# ---------------------------------------------------------------------------

def h1_solve(F, A, B, K2, coords2, R):
    xR = R[0]
    sols = []
    pairs = 0
    stage1 = 0  # first K-component has a root in K
    stage2 = 0  # first two K-components share a root in K
    stage3 = 0  # all three share a root in K (pairs with solution)
    for a in K2:
        for b in K2:
            pairs += 1
            poly = m5.f4_poly_z(F, A, B, a, b, xR)
            comps = [[0] * len(poly) for _ in range(3)]
            for k, c in enumerate(poly):
                cc = coords2[c]
                for j in range(3):
                    comps[j][k] = cc[j]
            ps = [k_trim(comps[j]) for j in range(3)]
            if not ps[0]:
                r0 = K2
            else:
                r0 = k_roots(F, ps[0], K2)
            if r0:
                stage1 += 1
            if not ps[0] and not ps[1]:
                r01 = K2
            elif not ps[0]:
                r01 = k_roots(F, ps[1], K2)
            elif not ps[1]:
                r01 = r0
            else:
                g01 = k_gcd(F, ps[0], ps[1])
                r01 = k_roots(F, g01, K2) if len(g01) >= 2 else []
            if r01:
                stage2 += 1
            # common root of all three
            if not ps[0]:
                g = ps[1]
            else:
                g = ps[0]
            for p in ps[1:]:
                if not k_trim(g):
                    g = p
                elif p:
                    g = k_gcd(F, g, p)
            roots = k_roots(F, g, K2) if g else list(K2)
            any_sol = False
            for c in roots:
                if all((not p) or k_eval(F, p, c) == 0 for p in ps):
                    sols.append((a, b, c))
                    any_sol = True
            if any_sol:
                stage3 += 1
    return sols, {"pairs": pairs, "pairs_root_comp1": stage1,
                  "pairs_common_comp12": stage2, "pairs_with_solution": stage3}


# ---------------------------------------------------------------------------
# component-stage early-rejection scans over the full tuple space
# ---------------------------------------------------------------------------

def h2_component_scan(F, A, B, K3, coords3, targets):
    """Exact over all (x1,x2) in K3^2, for each target: survivors after 1 or 2
    F_{q^3}-components of S_3=0."""
    z2_cache = {}
    out = []
    for xR in targets:
        if xR not in z2_cache:
            z = xR
            z2 = F.mul(z, z)
            two = F.const(2)
            four = F.const(4)
            A2 = F.mul(A, A)
            rows = []
            for a in K3:
                a2 = F.mul(a, a)
                d = F.sub(a, z)
                C2 = F.mul(d, d)
                C1 = F.neg(F.mul(F.mul(two, a), z2))
                C1 = F.sub(C1, F.mul(two, F.mul(F.add(a2, A), z)))
                C1 = F.sub(C1, F.mul(two, F.mul(A, a)))
                C1 = F.sub(C1, F.mul(four, B))
                C0 = F.mul(a2, z2)
                C0 = F.sub(C0, F.mul(two, F.mul(F.add(F.mul(a, A), F.mul(two, B)), z)))
                C0 = F.add(C0, A2)
                C0 = F.sub(C0, F.mul(four, F.mul(B, a)))
                rows.append((a, C0, C1, C2))
            z2_cache[xR] = rows
        st1 = 0
        st2 = 0
        tot = 0
        for a, C0, C1, C2 in z2_cache[xR]:
            for b in K3:
                tot += 1
                b2 = F.mul(b, b)
                # components of C0 + C1 b + C2 b^2 via coords3 of each term
                # compute sum in F then decompose (exact)
                val = F.add(C0, F.add(F.mul(C1, b), F.mul(C2, b2)))
                c = coords3[val]
                if c[0] == 0:
                    st1 += 1
                    if c[1] == 0:
                        st2 += 1
        out.append((tot, st1, st2))
    return out


def h1_component_scan(F, A, B, K2, coords2, targets):
    """Exact over all (x1,x2,x3) in K2^3, for each target: survivors after
    1, 2, or 3 F_{q^2}-components of S_4=0."""
    out = []
    for xR in targets:
        st1 = st2 = st3 = tot = 0
        for a in K2:
            for b in K2:
                poly = m5.f4_poly_z(F, A, B, a, b, xR)
                for c in K2:
                    tot += 1
                    val = 0
                    for coef in reversed(poly):
                        val = F.add(F.mul(val, c), coef)
                    cc = coords2[val]
                    if cc[0] == 0:
                        st1 += 1
                        if cc[1] == 0:
                            st2 += 1
                            if cc[2] == 0:
                                st3 += 1
        out.append((tot, st1, st2, st3))
    return out


# ---------------------------------------------------------------------------
# validation helpers
# ---------------------------------------------------------------------------

def brute_h2(F, A, B, K3, coords3, xR):
    return sorted(h2_solve(F, A, B, K3, coords3, (xR, 0))[0])


def brute_h2_ref(F, A, B, K3, coords3, xR):
    # independent direct evaluation of f3(a,b,xR) over F
    z = xR
    z2 = F.mul(z, z)
    two = F.const(2)
    four = F.const(4)
    sols = []
    for a in K3:
        for b in K3:
            d = F.sub(a, z)  # placeholder to keep structure? no
            val = (F.mul(F.mul(F.sub(a, b), F.sub(a, b)), z2))
            amb = F.mul(a, b)
            s = F.add(a, b)
            inner = F.add(F.mul(s, F.add(amb, A)), F.mul(two, B))
            val = F.sub(val, F.mul(two, F.mul(inner, z)))
            t = F.sub(amb, A)
            val = F.add(val, F.mul(t, t))
            val = F.sub(val, F.mul(four, F.mul(B, s)))
            c = coords3[val]
            if c[0] == 0 and c[1] == 0:
                sols.append((a, b))
    return sorted(sols)


def brute_h1_ref(F, A, B, K2, coords2, xR):
    sols = []
    for a in K2:
        for b in K2:
            poly = m5.f4_poly_z(F, A, B, a, b, xR)
            for c in K2:
                val = 0
                for coef in reversed(poly):
                    val = F.add(F.mul(val, c), coef)
                cc = coords2[val]
                if cc[0] == 0 and cc[1] == 0 and cc[2] == 0:
                    sols.append((a, b, c))
    return sorted(sols)


def validate_hybrids(q, F, A, B, K2, coords2, K3, coords3):
    rng = random.Random(4242 + q)
    res = {}
    # H2 solver vs independent full enumeration
    trials = 8 if q == 3 else 3
    t0 = time.perf_counter()
    ok = 0
    for _ in range(trials):
        xR = rng.randrange(F.Q)
        s1, _ = h2_solve(F, A, B, K3, coords3, (xR, 0))
        s2 = brute_h2_ref(F, A, B, K3, coords3, xR)
        if sorted(s1) == s2:
            ok += 1
    res["h2"] = (ok, trials, time.perf_counter() - t0)
    # H1 solver vs independent full enumeration
    trials = 8 if q == 3 else 2
    t0 = time.perf_counter()
    ok = 0
    for _ in range(trials):
        xR = rng.randrange(F.Q)
        s1, _ = h1_solve(F, A, B, K2, coords2, (xR, 0))
        s2 = brute_h1_ref(F, A, B, K2, coords2, xR)
        if sorted(s1) == s2:
            ok += 1
    res["h1"] = (ok, trials, time.perf_counter() - t0)
    # Semaev identity on actual sums of factor-base points
    # H2: P1+P2 = R with x1,x2 in K3
    xs3 = [x for x in K3 if F.is_square(ext6.curve_rhs(F, A, B, x)) and ext6.curve_rhs(F, A, B, x) != 0]
    xs2 = [x for x in K2 if F.is_square(ext6.curve_rhs(F, A, B, x)) and ext6.curve_rhs(F, A, B, x) != 0]
    ok2 = 0
    for _ in range(8):
        x1 = rng.choice(xs3)
        x2 = rng.choice(xs3)
        P1 = (x1, F.sqrt(ext6.curve_rhs(F, A, B, x1)))
        P2 = (x2, F.sqrt(ext6.curve_rhs(F, A, B, x2)))
        R = ext6.pt_add(P1, P2, F, A)
        if R is None:
            ok2 += 1
            continue
        sols, _ = h2_solve(F, A, B, K3, coords3, R)
        if (x1, x2) in sols or (x2, x1) in sols:
            # verify signed sum via point addition (one of 4 sign choices)
            good = False
            for s1 in (1, -1):
                for s2 in (1, -1):
                    Q1 = P1 if s1 > 0 else ext6.pt_neg(P1, F)
                    Q2 = P2 if s2 > 0 else ext6.pt_neg(P2, F)
                    T = ext6.pt_add(Q1, Q2, F, A)
                    if T == R or T == ext6.pt_neg(R, F):
                        good = True
            if good:
                ok2 += 1
    res["h2_sum"] = (ok2, 8)
    ok1 = 0
    for _ in range(5):
        xs = [rng.choice(xs2) for _ in range(3)]
        Ps = [(x, F.sqrt(ext6.curve_rhs(F, A, B, x))) for x in xs]
        R = ext6.pt_add(ext6.pt_add(Ps[0], Ps[1], F, A), Ps[2], F, A)
        if R is None:
            ok1 += 1
            continue
        sols, _ = h1_solve(F, A, B, K2, coords2, R)
        # check some permutation of xs is a solver solution
        if any(tuple(perm) in sols for perm in set(itertools.permutations(xs))):
            ok1 += 1
    res["h1_sum"] = (ok1, 5)
    return res


# ---------------------------------------------------------------------------
# end-to-end hybrid runner and direct m=2 control on the same curve/walk
# ---------------------------------------------------------------------------

def make_target_walk(F, A, n, G, Qpt, seed):
    """Same deterministic walk construction as m5_ext6_toy.make_walk."""
    rng = random.Random(seed)
    while True:
        u0 = rng.randrange(1, n)
        v0 = rng.randrange(1, n)
        c1 = rng.randrange(1, n)
        c2 = rng.randrange(1, n)
        R = ext6.pt_add(ext6.scalar_mul(u0, G, F, A, n),
                        ext6.scalar_mul(v0, Qpt, F, A, n), F, A)
        S = ext6.pt_add(ext6.scalar_mul(c1, G, F, A, n),
                        ext6.scalar_mul(c2, Qpt, F, A, n), F, A)
        if R is not None and S is not None:
            return R, S, u0, v0, c1, c2


def factor_base(F, A, B, Klist):
    xs, pts = [], {}
    for x in Klist:
        rhs = ext6.curve_rhs(F, A, B, x)
        if rhs != 0 and F.is_square(rhs):
            xs.append(x)
            pts[x] = (x, F.sqrt(rhs))
    return xs, pts


def run_hybrid_instance(q, r, m, solver, F, A, B, n, K_r, pts_r,
                        max_attempts=5000, time_limit=25.0):
    t_start = time.perf_counter()
    xs_r = sorted(pts_r.keys())
    Bx = len(xs_r)
    cols = Bx + 1
    x_index = {x: i for i, x in enumerate(xs_r)}
    # G and walk exactly as M5_EXT6_TOY: G = pts[q-curve xs[0]] = point with x=0
    _, _, _, _, xs_base, pts_base = (None, None, None, None, None, None)
    # reconstruct G from setup curve: x=0 point (on both fixed curves x=0 is valid)
    rhs0 = ext6.curve_rhs(F, A, B, 0)
    G = (0, F.sqrt(rhs0))
    rng = random.Random(20261215 + 31 * q)
    true_alpha = rng.randrange(2, n)
    Qpt = ext6.scalar_mul(true_alpha, G, F, A, n)
    R, S, u, v, c1, c2 = make_target_walk(F, A, n, G, Qpt, 20261215 + 100 * q)

    rows = []
    attempts = rel_attempts = fail_attempts = 0
    total_sols = 0
    non_fb_y_sols = 0
    total_witnesses = 0
    spurious = verification_fail = 0
    relation_checks = 0
    solver_time = 0.0
    stage_acc = {}
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    final_rank = 0
    la_mat = (0, 0)
    solved = False
    alpha_rec = None
    deadline = t_start + time_limit

    def add_row_from_solution(tup, st):
        nonlocal total_witnesses, spurious, verification_fail, relation_checks
        pts_t = [pts_r[x] for x in tup]
        witnesses = []
        # fix first sign +1; global negation gives same x-orbit target
        for mask in range(1 << (m - 1)):
            signs = [1] + [1 if ((mask >> k) & 1) == 0 else -1 for k in range(m - 1)]
            T = None
            for s, P in zip(signs, pts_t):
                T = ext6.pt_add(T, P if s > 0 else ext6.pt_neg(P, F), F, A)
            if T == R:
                witnesses.append(tuple(signs))
            elif T == ext6.pt_neg(R, F):
                witnesses.append(tuple(-s for s in signs))
        if not witnesses:
            spurious += 1
        for w in witnesses:
            total_witnesses += 1
            key = tuple(sorted(zip(tup, w)))
            if key in st["seen"]:
                continue
            st["seen"].add(key)
            # independent verification of signed point sum
            Psum = None
            for s, x in zip(w, tup):
                P = pts_r[x]
                Psum = ext6.pt_add(Psum, P if s > 0 else ext6.pt_neg(P, F), F, A)
            relation_checks += 1
            if not (Psum == R):
                verification_fail += 1
                continue
            row = [0] * (cols + 1)
            for s, x in zip(w, tup):
                ii = x_index[x]
                row[ii] = (row[ii] + s) % n
            row[Bx] = (-v) % n
            row[cols] = u % n
            rows.append(row)

    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        t0 = time.perf_counter()
        sols, stats = solver(R)
        solver_time += time.perf_counter() - t0
        for k, val in stats.items():
            stage_acc[k] = stage_acc.get(k, 0) + val
        attempts += 1
        total_sols += len(sols)
        st = {"seen": set()}
        before = len(rows)
        for tup in sols:
            # S_4/S_3=0 over F_{q^6} also admits solutions whose y-coordinates
            # lie outside E(F_{q^6}) (rhs non-square); those are not points of
            # E(F_{q^6}) and are skipped (counted separately).
            if any(x not in pts_r for x in tup):
                non_fb_y_sols += 1
                continue
            add_row_from_solution(tup, st)
        accepted_here = len(rows) - before
        if accepted_here:
            rel_attempts += 1
        else:
            fail_attempts += 1
        R = ext6.pt_add(R, S, F, A)
        u = (u + c1) % n
        v = (v + c2) % n
        if len(rows) >= cols and len(rows) != last_la_rows:
            last_la_rows = len(rows)
            tla = time.perf_counter()
            sol, rank = ext6.gauss_solve_mod(rows, cols, n)
            la_time += time.perf_counter() - tla
            la_calls += 1
            la_mat = (len(rows), cols)
            final_rank = rank
            if sol is not None:
                cand = sol[Bx] % n
                if ext6.scalar_mul(cand, G, F, A, n) == Qpt:
                    alpha_rec = cand
                    solved = True
                    break
    total_time = time.perf_counter() - t_start
    verified = (alpha_rec is not None and
                ext6.scalar_mul(alpha_rec, G, F, A, n) == Qpt and
                alpha_rec == true_alpha)
    return {
        "q": q, "r": r, "m": m, "Bx": Bx, "Fsize": 2 * Bx, "n": n,
        "attempts": attempts, "relations": len(rows),
        "rel_attempts": rel_attempts, "fail_attempts": fail_attempts,
        "total_sols": total_sols, "non_fb_y_sols": non_fb_y_sols,
        "total_witnesses": total_witnesses,
        "spurious": spurious, "verification_fail": verification_fail,
        "relation_checks": relation_checks,
        "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "stage_acc": stage_acc,
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time,
    }


def run_direct_m2_instance(q, F, A, B, n, xs, pts,
                           max_attempts=100000, time_limit=25.0):
    """Direct m=2 baseline (x1,x2 in F_q, S_3=0) on same curve and walk."""
    t_start = time.perf_counter()
    Bx = len(xs)
    cols = Bx + 1
    x_index = {x: i for i, x in enumerate(xs)}
    rhs0 = ext6.curve_rhs(F, A, B, 0)
    G = (0, F.sqrt(rhs0))
    rng = random.Random(20261215 + 31 * q)
    true_alpha = rng.randrange(2, n)
    Qpt = ext6.scalar_mul(true_alpha, G, F, A, n)
    R, S, u, v, c1, c2 = make_target_walk(F, A, n, G, Qpt, 20261215 + 100 * q)
    rows = []
    attempts = rel_attempts = fail_attempts = 0
    total_sols = total_witnesses = spurious = verification_fail = 0
    relation_checks = 0
    solver_time = 0.0
    resdeg_sum = 0
    max_terms = 0
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    final_rank = 0
    la_mat = (0, 0)
    solved = False
    alpha_rec = None
    deadline = t_start + time_limit
    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        t0 = time.perf_counter()
        comps = ext6.build_s3_components(F, A, B, R[0])
        sols, info = ext6.solve_m2(comps, q)
        solver_time += time.perf_counter() - t0
        attempts += 1
        resdeg_sum += info.get("res_deg", 0)
        max_terms = max(max_terms, info.get("max_terms", 0))
        total_sols += len(sols)
        seen = set()
        before = len(rows)
        for (x1, x2) in sols:
            P1, P2 = pts[x1], pts[x2]
            witnesses = []
            for s2 in (1, -1):
                T = ext6.pt_add(P1, P2 if s2 > 0 else ext6.pt_neg(P2, F), F, A)
                if T == R:
                    witnesses.append((1, s2))
                elif T == ext6.pt_neg(R, F):
                    witnesses.append((-1, -s2))
            if not witnesses:
                spurious += 1
            for w in witnesses:
                total_witnesses += 1
                key = tuple(sorted(((x1, w[0]), (x2, w[1]))))
                if key in seen:
                    continue
                seen.add(key)
                row = [0] * (cols + 1)
                row[x_index[x1]] = (row[x_index[x1]] + w[0]) % n
                row[x_index[x2]] = (row[x_index[x2]] + w[1]) % n
                row[Bx] = (-v) % n
                row[cols] = u % n
                rows.append(row)
        if len(rows) > before:
            rel_attempts += 1
        else:
            fail_attempts += 1
        R = ext6.pt_add(R, S, F, A)
        u = (u + c1) % n
        v = (v + c2) % n
        if len(rows) >= cols and len(rows) != last_la_rows:
            last_la_rows = len(rows)
            tla = time.perf_counter()
            sol, rank = ext6.gauss_solve_mod(rows, cols, n)
            la_time += time.perf_counter() - tla
            la_calls += 1
            la_mat = (len(rows), cols)
            final_rank = rank
            if sol is not None:
                cand = sol[Bx] % n
                if ext6.scalar_mul(cand, G, F, A, n) == Qpt:
                    alpha_rec = cand
                    solved = True
                    break
    total_time = time.perf_counter() - t_start
    verified = (alpha_rec is not None and
                ext6.scalar_mul(alpha_rec, G, F, A, n) == Qpt and
                alpha_rec == true_alpha)
    return {
        "q": q, "Bx": Bx, "Fsize": 2 * Bx, "n": n,
        "attempts": attempts, "relations": len(rows),
        "rel_attempts": rel_attempts, "fail_attempts": fail_attempts,
        "total_sols": total_sols, "total_witnesses": total_witnesses,
        "spurious": spurious, "verification_fail": verification_fail,
        "relation_checks": relation_checks, "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "resdeg_avg": resdeg_sum / max(1, attempts), "max_terms": max_terms,
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time,
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    t_main = time.perf_counter()
    print("Hybrid / intermediate-subfield descent over F_{q^6} (family-specific)")
    print("NOT prime-field ECDLP; same generic prime-order curves as M5_EXT6_TOY.")
    print("H1: x in F_{q^2}, m=3 (S_4); H2: x in F_{q^3}, m=2 (S_3).")
    print("Log/exp table arithmetic O(q^6) memory; toy timings only.\n")

    results = {}
    for q in (3, 5):
        F, A, B, n, xs_base, pts_base = m5.setup_curve(q)
        t0 = time.perf_counter()
        K2 = subfield_elements(F, q, 2)
        K3 = subfield_elements(F, q, 3)
        th2, pows2, coords2, tb2 = build_subfield_coords(F, q, 2, K2)
        th3, pows3, coords3, tb3 = build_subfield_coords(F, q, 3, K3)
        ok2 = check_coords(F, K2, pows2, coords2)
        ok3 = check_coords(F, K3, pows3, coords3)
        xs2, pts2 = factor_base(F, A, B, K2)
        xs3, pts3 = factor_base(F, A, B, K3)
        print(f"== q={q} curve same as M5_EXT6_TOY (A={A}, B={B}, n={n}) ==")
        print(f"  F_{{q^2}}: |K|={len(K2)}, F_q2-basis theta={th2}, "
              f"coords check {ok2}/25, build {tb2*1e3:.2f} ms; "
              f"FB x in F_q2: Bx={len(xs2)} |F|={2*len(xs2)}")
        print(f"  F_{{q^3}}: |K|={len(K3)}, F_q3-basis theta={th3}, "
              f"coords check {ok3}/25, build {tb3*1e3:.2f} ms; "
              f"FB x in F_q3: Bx={len(xs3)} |F|={2*len(xs3)}")
        print(f"  Direct F_q FB: Bx={len(xs_base)} |F|={2*len(xs_base)}")

        val = validate_hybrids(q, F, A, B, K2, coords2, K3, coords3)
        print(f"  H2 solver vs independent full K3^2 enumeration: "
              f"{val['h2'][0]}/{val['h2'][1]} random x_R "
              f"({val['h2'][2]:.3f}s); H1 solver vs full K2^3 enumeration: "
              f"{val['h1'][0]}/{val['h1'][1]} random x_R "
              f"({val['h1'][2]:.3f}s)")
        print(f"  Semaev sum checks: H2 {val['h2_sum'][0]}/{val['h2_sum'][1]}, "
              f"H1 {val['h1_sum'][0]}/{val['h1_sum'][1]}")

        # early-rejection component scans on the current walk target and one
        # random target (exact full tuple space)
        rhs0 = ext6.curve_rhs(F, A, B, 0)
        G = (0, F.sqrt(rhs0))
        rng = random.Random(20261215 + 31 * q)
        _alpha = rng.randrange(2, n)
        Qpt = ext6.scalar_mul(_alpha, G, F, A, n)
        R0, S0, u0, v0, c10, c20 = make_target_walk(
            F, A, n, G, Qpt, 20261215 + 100 * q)
        targets2 = [R0[0], random.Random(99 + q).randrange(F.Q)]
        tsc = time.perf_counter()
        scan2 = h2_component_scan(F, A, B, K3, coords3, targets2)
        scan1 = h1_component_scan(F, A, B, K2, coords2, targets2)
        dtsc = time.perf_counter() - tsc
        print(f"  Early-rejection component scans (2 targets, full tuple space, "
              f"{dtsc:.2f}s):")
        for idx, (tot, s1, s2) in enumerate(scan2):
            print(f"    H2 q={q} target{idx}: tuples={tot}, after 1 K3-component="
                  f"{s1:.1f} (1/|K3|={1/len(K3):.4f}), after 2={s2:.2f}")
        for idx, (tot, s1, s2, s3) in enumerate(scan1):
            print(f"    H1 q={q} target{idx}: tuples={tot}, after 1 K2-component="
                  f"{s1:.1f} (1/|K2|={1/len(K2):.4f}), after 2={s2:.1f}, "
                  f"after 3={s3:.2f}")

        # end-to-end runs
        def solver_h1(R):
            return h1_solve(F, A, B, K2, coords2, R)

        def solver_h2(R):
            return h2_solve(F, A, B, K3, coords3, R)

        t0 = time.perf_counter()
        r_direct = run_direct_m2_instance(q, F, A, B, n, xs_base, pts_base)
        r_h1 = run_hybrid_instance(q, 2, 3, solver_h1, F, A, B, n, K2, pts2)
        r_h2 = run_hybrid_instance(q, 3, 2, solver_h2, F, A, B, n, K3, pts3)
        bsgs = ext6.bsgs(G, Qpt, n, F, A)
        print(f"  End-to-end (same walk/curve, dense LA):")
        for tag, res in (("direct m=2 (F_q)", r_direct),
                         ("H1 (F_q2, m=3)", r_h1),
                         ("H2 (F_q3, m=2)", r_h2)):
            extra = ""
            if tag.startswith("direct"):
                extra = (f" resdeg={res['resdeg_avg']:.2f} "
                         f"terms={res['max_terms']}")
            else:
                extra = " stages=" + str({k: round(v / max(1, res['attempts']), 2)
                                          for k, v in res['stage_acc'].items()})
            print(f"    {tag}: Bx={res['Bx']} cols={res['Bx']+1} n={res['n']} "
                  f"attempts={res['attempts']} rel_att={res['rel_attempts']} "
                  f"relations={res['relations']} sols={res['total_sols']} "
                  + ("" if tag.startswith("direct") else
                     f"non_fb_y={res.get('non_fb_y_sols', 0)} ")
                  + f"witnesses={res['total_witnesses']} spurious={res['spurious']} "
                  f"verif_fail={res['verification_fail']}")
            print(f"      solver={res['solver_ms_per_attempt']:.3f} ms/attempt "
                  f"LA_calls={res['la_calls']} LA_mat={res['la_mat']} "
                  f"rank={res['rank']} LA={res['la_time']*1e3:.2f} ms "
                  f"total={res['total_time']:.3f}s solved={res['solved']} "
                  f"verified={res['verified']}{extra}")
        print(f"    BSGS on same instance: adds={bsgs[1]} time={bsgs[2]*1e3:.2f} ms "
              f"ok={bsgs[0] == _alpha}")
        print()
        results[q] = dict(direct=r_direct, h1=r_h1, h2=r_h2,
                          bsgs=bsgs, val=val,
                          Bx2=len(xs2), Bx3=len(xs3),
                          scan2=scan2, scan1=scan1)

    # cost-model summary table
    print("== Family-specific asymptotic exponents in q (N=q^6; BSGS=q^3) ==")
    print("  option                       factor base   yield/attempt   plain    "
          "double-large-prime (standard ref)")
    print("  direct m=2, x in F_q         B~q           ~q^-4           q^5      "
          "not competitive")
    print("  direct m=5, x in F_q         B~q           ~q^-1           q^2      "
          "yield penalty; no q^{5/3} (J-V reduced arity)")
    print("  direct m=6, x in F_q         B~q           const           q^2      "
          "q^{5/3} (Gaudry-Diem)")
    print("  H1 x in F_q2, m=3            B~q^2         const~1/6       q^4      "
          "q^{8/3} (degree-3 over F_q2; J-V table)")
    print("  H2 x in F_q3, m=2            B~q^3         const~1/2       q^6      "
          "q^3 = BSGS (degree-2 over F_q3; J-V)")
    print("  trace-zero T_6 (E/F_q,n=6)   B~q (curve)   const            q^2      "
          "q^{8/5} (Gorla-Massierer formula; n=6 caveats)")
    print("  GHS cover + decomp (J-V)     B~q           const           q^2      "
          "q^{5/3}, degree-2 systems, restricted curves")
    print()
    print("== Verdict ==")
    for q in (3, 5):
        r = results[q]
        print(f"  q={q}: H1 {r['h1']['total_time']:.2f}s ({r['h1']['solver_ms_per_attempt']:.2f} "
              f"ms/att, {r['h1']['attempts']} att, LA {r['h1']['la_time']*1e3:.1f} ms), "
              f"H2 {r['h2']['total_time']:.2f}s ({r['h2']['solver_ms_per_attempt']:.2f} "
              f"ms/att, {r['h2']['attempts']} att, LA {r['h2']['la_time']*1e3:.1f} ms), "
              f"direct m=2 {r['direct']['total_time']:.2f}s "
              f"({r['direct']['attempts']} att), BSGS {r['bsgs'][2]*1e3:.2f} ms.")
    print("  All three toy index-calculus variants are far slower than BSGS at")
    print("  q=3/5; hybrid systems are genuinely lower degree but have larger")
    print("  factor bases/LA; no exponent beats direct m=5/6 ideal or q^{5/3}.")
    print(f"Total script wall time: {time.perf_counter() - t_main:.2f}s")


if __name__ == "__main__":
    main()
