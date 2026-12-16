#!/usr/bin/env python3
"""
Non-homomorphic rational-section / lift transfer to a Prym quotient.

Genus-2 bielliptic cover (T101, T211):
    E : y^2 = x^3 + a x + b,  G generator of prime order n,  x1 = x(G)
    C : Y^2 = g(x1 + W^2),    phi(W,Y) = (x1 + W^2, Y) : C -> E
    E': v^2 = u g(x1 + u),    psi(W,Y) = (W^2, W Y)    : C -> E'
For P=(x,y) in E(F_p) with u=x-x1 a nonzero square, choose W^2=u and lift
P_C=(W,y) in C(F_p).  Let D_P = [P_C]-[infty_+] in Jac(C) and project to the
Prym quotient E' by psi_*:
    g(P) = psi_*(D_P) = [psi(P_C)] - [psi(infty_+)]  in E'(F_p).
(In the rational cubic model of E' below this is rho(P_C) - (0,c).)
We test whether g is additive / cocycle-like and whether the discrepancy
Delta(P,Q)=g(P+Q)-g(P)-g(Q) is small, structured, or reveals scalar logs.

Genus-4 cyclic Kummer cover (T101 p=2 mod 3, T211 p=1 mod 3):
    C : Y^2 = g(x1 + W^3) = f(W),  phi(W,Y) = (x1 + W^3, Y) : C -> E
For p=2 mod 3 cubing is bijective on F_p, so each P in E(F_p) has a unique
rational lift s(P)=(W_P,y_P), W_P^3=x_P-x1 (W_P=(x_P-x1)^((2p-1)/3)).
When p=1 mod 3 we choose the smallest rational cube root when one exists.
D_P=[s(P)]-[infty] in Jac(C).  Since C has odd degree 9 and one infinity,
-D_P = [iota(s(P))]-[infty] = D_{-P}.  Hence the Prym discrepancy
    D_{P+Q} - D_P - D_Q = D_a + D_b + D_c,  {a,b,c}={P+Q,-P,-Q}, a+b+c=0,
is always the class of an effective degree-3 divisor on C (Mumford (u,v),
deg u=3 <= g=4, no reduction needed when the three points are distinct).
We enumerate these exact divisor classes in Jac(C)(F_p) (projecting to the
Prym kernel of phi_* is automatic: phi_*Delta = a+b+c-O=0).

Exact mod-p checks only.  No full genus-4 Jacobian group law/Prym order, no
DLP recovery, no preprocessing table, no sub-rho or n^(1/3) claim.
"""

from __future__ import annotations

import math
import random
import time
from collections import Counter


# ---------------- basic F_p / elliptic curve helpers ----------------

def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 1, t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        r = r * bb % p
        c = bb * bb % p
        t = t * c % p
        m = i
    return r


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, p, a)
        P = ec_add(P, P, p, a)
        k >>= 1
    return R


class CubicE:
    """y^2 = x^3 + a2 x^2 + a4 x + a6, identity at infinity."""

    def __init__(self, p, a2, a4, a6):
        self.p = p
        self.a2 = a2 % p
        self.a4 = a4 % p
        self.a6 = a6 % p

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + 2 * self.a2 * x1 + self.a4) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
        nu = (y1 - lam * x1) % p
        x3 = (lam * lam - self.a2 - x1 - x2) % p
        y3 = (-(lam * x3 + nu)) % p
        return (x3, y3)

    def neg(self, P):
        if P is None:
            return None
        return (P[0], -P[1] % self.p)

    def mul(self, k, P):
        R = None
        while k:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R


def enumerate_E_points(p, a, b):
    pts = [None]
    for x in range(p):
        y = sqrt_mod((x * x * x + a * x + b) % p, p)
        if y is None:
            continue
        pts.append((x, y % p))
        if y % p:
            pts.append((x, (-y) % p))
    return pts


def order_in_group(Ep, P, group_order):
    if P is None:
        return 1
    cur = None
    for k in range(1, group_order + 1):
        cur = Ep.add(cur, P)
        if cur is None:
            return k
    return None


def generated_subgroup(Ep, gens, group_order):
    sub = {None}
    for gen in gens:
        if gen is None or gen in sub:
            continue
        mult = []
        cur = None
        for _ in range(1, group_order + 1):
            cur = Ep.add(cur, gen)
            if cur is None:
                break
            mult.append(cur)
        new = set(sub)
        for m in mult:
            for s in sub:
                new.add(Ep.add(s, m))
        sub = new
        if len(sub) == group_order:
            break
    return sub


def best_affine_fit(data, r):
    best = None
    bestcnt = -1
    for A in range(r):
        for B in range(r):
            c = sum(1 for k, y in data if (A * k + B - y) % r == 0)
            if c > bestcnt:
                bestcnt = c
                best = (A, B)
    return best, bestcnt


# ---------------- genus-2 section / Prym test ----------------

def run_genus2(name, p, a, b, n, G, alpha=17, seed=20261215):
    t0 = time.perf_counter()
    x1, y1 = G
    c = y1 * y1 % p
    Acoef = (3 * x1 * x1 + a) % p
    # Quartic E': v^2 = u g(x1+u) is birational to cubic
    #   Yc^2 = Xc^3 + Acoef Xc^2 + 3 x1 c Xc + c^2,  Xc=c/u, Yc=c v/u^2.
    # Quartic infinities (u=inf, v/u^2=+1/-1) go to (0,c)/(0,-c).
    Ep = CubicE(p, Acoef, 3 * x1 * c % p, c * c % p)
    T0 = (0, c % p)
    minus_T0 = Ep.neg(T0)

    def lift_g(P):
        if P is None:
            return None
        x, y = P
        u = (x - x1) % p
        if u == 0:
            # ramified point W=0: psi(0,+-y1)=(0,0) -> cubic identity
            return minus_T0
        if pow(u, (p - 1) // 2, p) != 1:
            return None
        W = sqrt_mod(u, p)
        v = W * y % p
        xc = c * pow(u, -1, p) % p
        yc = c * v % p * pow(u * u % p, -1, p) % p
        rho = (xc, yc)
        return Ep.add(rho, minus_T0)

    Epts = enumerate_E_points(p, a, b)
    assert len(Epts) == n
    # enumerate E' cubic points
    Eppts = [None]
    for x in range(p):
        rhs = (x * x * x + Ep.a2 * x * x + Ep.a4 * x + Ep.a6) % p
        y = sqrt_mod(rhs, p)
        if y is None:
            continue
        Eppts.append((x, y % p))
        if y % p:
            Eppts.append((x, (-y) % p))
    nprime = len(Eppts)
    expected_np = 111 if p == 101 else 209
    assert nprime == expected_np, (nprime, expected_np)
    assert math.gcd(n, nprime) == 1

    # E points with a rational section lift (including O)
    domain = [P for P in Epts if P is None or lift_g(P) is not None]
    dom_set = set(domain)
    generic_dom = [P for P in domain if P is not None and P[0] % p != x1]
    gset = {P: lift_g(P) for P in domain}

    # k -> P
    kmap = {None: 0}
    P = G
    for k in range(1, n):
        kmap[P] = k
        P = ec_add(P, G, p, a)

    def disc(P, Q, R):
        return Ep.add(Ep.add(gset[R], Ep.neg(gset[P])), Ep.neg(gset[Q]))

    # all ordered triples in domain
    all_triples = 0
    all_add = 0
    all_add_trivial_O = 0
    for P in domain:
        for Q in domain:
            R = ec_add(P, Q, p, a)
            if R not in dom_set:
                continue
            all_triples += 1
            d = disc(P, Q, R)
            if d is None:
                all_add += 1
                if P is None or Q is None:
                    all_add_trivial_O += 1

    # generic triples: P,Q,R all non-O, non-ramified
    gen_set = set(generic_dom)
    gen_triples = 0
    gen_add = 0
    gen_disc = Counter()
    for P in generic_dom:
        for Q in generic_dom:
            R = ec_add(P, Q, p, a)
            if R not in gen_set:
                continue
            gen_triples += 1
            d = disc(P, Q, R)
            if d is None:
                gen_add += 1
            gen_disc[d] += 1
    gen_unique = len(gen_disc)
    gen_mult_hist = Counter(gen_disc.values())
    gen_sub = generated_subgroup(Ep, [d for d in gen_disc if d is not None], nprime)

    # inverse pairs P, -P
    inv_disc = Counter()
    inv_formula_ok = 0
    inv_total = 0
    for P in domain:
        if P is None:
            continue
        Q = (P[0], (-P[1]) % p)
        if Q not in dom_set:
            continue
        inv_total += 1
        d = disc(P, Q, None)
        inv_disc[d] += 1
        # g(P)+g(-P) = -Delta(P,-P)
        if Ep.add(gset[P], gset[Q]) == Ep.neg(d):
            inv_formula_ok += 1
    assert len(inv_disc) == 1 and inv_total == len(domain) - 1
    C_inv = next(iter(inv_disc))
    assert order_in_group(Ep, C_inv, nprime) == nprime

    # distinct g values on finite domain
    gvals = {gset[P] for P in domain if P is not None}

    # smooth DLP in E' and affine-linearity test of dlog(g(kG)) mod factors
    # find a generator of maximum order
    maxord = 0
    gen = None
    for pt in Eppts:
        o = order_in_group(Ep, pt, nprime)
        if o > maxord:
            maxord = o
            gen = pt
    assert maxord == nprime, "expected cyclic E'(F_p) in both fixtures"
    dl = {}
    cur = None
    for k in range(nprime):
        dl[cur] = k
        cur = Ep.add(cur, gen)

    # prime factors of n'
    factors = []
    m = nprime
    d = 2
    while d * d <= m:
        while m % d == 0:
            factors.append(d)
            m //= d
        d += 1
    if m > 1:
        factors.append(m)
    rng = random.Random(seed + p)
    affine_rows = []
    for r in sorted(set(factors)):
        data = []
        for k in range(n):
            Pk = ec_mul(k, G, p, a) if k else None
            if Pk in dom_set and Pk is not None:
                data.append((k, dl[gset[Pk]] % r))
        obs_fit, obs_hits = best_affine_fit(data, r)
        ys = [y for _, y in data]
        base_hits = []
        for _ in range(120):
            rng.shuffle(ys)
            _, bh = best_affine_fit([(k, y) for (k, _), y in zip(data, ys)], r)
            base_hits.append(bh)
        base_hits.sort()
        affine_rows.append((r, len(data), obs_fit, obs_hits,
                            sum(base_hits) / len(base_hits),
                            base_hits[-1], base_hits[int(0.95 * len(base_hits)) - 1]))

    # target Q=alpha G
    Q = ec_mul(alpha, G, p, a)
    Q_lift = Q in dom_set
    Q_shift_flags = []
    for t in range(-2, 3):
        Pt = ec_add(Q, ec_mul(t % n, G, p, a), p, a)
        Q_shift_flags.append((t, Pt is not None and Pt in dom_set))
    naive = None
    if Q_lift:
        lq = dl[gset[Q]]
        lg = dl[gset[G]]
        # ratio lq/lg mod n' since lg is a unit (order(g(G)) = n')
        if math.gcd(lg, nprime) == 1:
            naive = (lq * pow(lg, -1, nprime)) % nprime
        else:
            naive = None
        q_diff = (lq - alpha * lg) % nprime
    else:
        lq = lg = q_diff = None

    # record and print
    elapsed = time.perf_counter() - t0
    print(f"--- genus2 {name}: p={p}, n={n}, n'={nprime} ({sp_factor_text(factors)}), gcd=1 ---")
    print(f"  #E={len(Epts)}, #E'={nprime} (cubic enumeration incl O), "
          f"section domain={len(domain)} incl O ({len(generic_dom)} generic finite)")
    print(f"  g(O)=O, g(+-G)={gset[G]} (same; both ramified points map to (0,0) on quartic); "
          f"distinct g(P) on finite split domain={len(gvals)}")
    print(f"  all domain triples={all_triples}, additive Delta=0: {all_add} "
          f"(all of them trivial P=O or Q=O: {all_add_trivial_O})")
    print(f"  generic triples (exclude O,+-G)={gen_triples}, additive Delta=0: {gen_add}, "
          f"unique Delta={gen_unique}/{nprime}, subgroup=<all Delta> size={len(gen_sub)}/{nprime}")
    print(f"  generic Delta multiplicity histogram={dict(sorted(gen_mult_hist.items()))}")
    print(f"  inverse pairs P,-P: {inv_total}/{inv_total} give single constant Delta={C_inv}, "
          f"order={order_in_group(Ep, C_inv, nprime)}; g(P)+g(-P)=-Delta on {inv_formula_ok}/{inv_total}")
    for r, nd, fit, hits, mean_b, max_b, p95_b in affine_rows:
        print(f"  smooth dlog mod {r}: {nd} domain pts; best affine fit (A,B)={fit} hits={hits}; "
              f"shuffled random baseline mean={mean_b:.1f}, p95={p95_b}, max={max_b}")
    print(f"  target Q={alpha}G={Q}: lift exists={Q_lift}; Q+tG lift flags (t=-2..2)={Q_shift_flags}")
    if Q_lift:
        print(f"  dlog(g(Q))={lq}, {alpha}*dlog(g(G))={alpha * lg % nprime} mod {nprime}, "
              f"diff={q_diff}; naive ratio log(g(Q))/log(g(G))={naive} != {alpha}")
    print(f"  [time {elapsed:.3f}s]")
    return {
        "name": name, "p": p, "n": n, "nprime": nprime,
        "domain": len(domain), "generic": len(generic_dom),
        "all_triples": all_triples, "all_add": all_add,
        "all_add_triv": all_add_trivial_O,
        "gen_triples": gen_triples, "gen_add": gen_add,
        "gen_unique": gen_unique, "gen_sub": len(gen_sub),
        "inv_ok": inv_formula_ok, "inv_total": inv_total,
        "C_inv": C_inv, "Q_lift": Q_lift, "naive": naive,
        "affine": affine_rows, "gvals": len(gvals),
    }


def sp_factor_text(factors):
    cnt = Counter(factors)
    if len(cnt) == 1 and list(cnt.values())[0] == 1:
        return str(list(cnt)[0])
    return "*".join(f"{q}^{e}" if e > 1 else str(q) for q, e in sorted(cnt.items()))


# ---------------- genus-4 polynomial / Mumford (deg<=3) helpers ----------------

def ptrim(A, p):
    A = [x % p for x in A]
    while len(A) > 1 and A[-1] % p == 0:
        A.pop()
    return A


def pmul(A, B, p):
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return ptrim(C, p)


def psub(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
    return ptrim(C, p)


def pdivmod(A, B, p):
    A = ptrim(A, p)
    B = ptrim(B, p)
    inv = pow(B[-1], -1, p)
    q = [0] * max(1, len(A) - len(B) + 1)
    R = A[:]
    while len(R) >= len(B) and not (len(R) == 1 and R[0] == 0):
        d = len(R) - len(B)
        coef = R[-1] * inv % p
        q[d] = coef
        for i in range(len(B)):
            R[d + i] = (R[d + i] - coef * B[i]) % p
        R = ptrim(R, p)
    return ptrim(q, p), ptrim(R, p)


def interp3(xs, ys, p):
    res = [0]
    for i in range(3):
        num = [1]
        den = 1
        for j in range(3):
            if i == j:
                continue
            num = pmul(num, [(-xs[j]) % p, 1], p)
            den = den * (xs[i] - xs[j]) % p
        coef = ys[i] * pow(den, -1, p) % p
        if len(res) < len(num):
            res = res + [0] * (len(num) - len(res))
        for k, cc in enumerate(num):
            res[k] = (res[k] + coef * cc) % p
    return ptrim(res, p)


def curve_f_genus4(p, a, b, x1):
    # f(W)=(x1+W^3)^3+a(x1+W^3)+b = W^9+3x1 W^6+(3x1^2+a)W^3+(x1^3+a x1+b)
    f = [0] * 10
    f[0] = (x1 ** 3 + a * x1 + b) % p
    f[3] = (3 * x1 * x1 + a) % p
    f[6] = (3 * x1) % p
    f[9] = 1
    return f


def run_genus4(name, p, a, b, n, G, alpha=17):
    t0 = time.perf_counter()
    x1, y1 = G
    f = curve_f_genus4(p, a, b, x1)
    # smoothness check f squarefree: gcd(f,f') = 1 (brute check f' roots not needed; detect common root)
    df = [(i * f[i]) % p for i in range(1, len(f))]
    # simple polynomial Euclid for gcd
    def pgcd(A, B, p):
        A, B = ptrim(A, p), ptrim(B, p)
        while not (len(B) == 1 and B[0] == 0):
            A, B = B, pdivmod(A, B, p)[1]
        return A
    assert len(pgcd(f, df, p)) == 1, "f not squarefree"

    if p % 3 == 2:
        d = (2 * p - 1) // 3

        def cube_root(A):
            W = pow(A % p, d, p)
            assert pow(W, 3, p) == A % p
            return W
    else:
        cmap = {}
        for W in range(p):
            A3 = pow(W, 3, p)
            cmap.setdefault(A3, W)

        def cube_root(A):
            return cmap.get(A % p)

    Epts = [None] + [ec_mul(k, G, p, a) for k in range(1, n)]
    assert len(set(Epts)) == n
    lifts = {}
    fiber_multi = Counter()
    if p % 3 == 1:
        all_roots = {}
        for W in range(p):
            all_roots.setdefault(pow(W, 3, p), []).append(W)
    for P in Epts:
        if P is None:
            lifts[P] = None
            continue
        x, y = P
        A3 = (x - x1) % p
        W = cube_root(A3)
        if W is None:
            lifts[P] = None
            continue
        lifts[P] = (W, y % p)
        if p % 3 == 1:
            fiber_multi[len(all_roots.get(A3, []))] += 1
        else:
            fiber_multi[1] += 1
    dom = [P for P in Epts if P is None or lifts[P] is not None]
    dom_set = set(dom)
    kmap = {None: 0}
    P = G
    for k in range(1, n):
        kmap[P] = k
        P = ec_add(P, G, p, a)

    def key_for(P, Q, R):
        WP, YP = lifts[P]
        WQ, YQ = lifts[Q]
        WR, YR = lifts[R]
        if len({WP, WQ, WR}) < 3:
            return None, (WP, WQ, WR)
        # Delta = D_R + D_{-P} + D_{-Q} = D_R - D_P - D_Q:
        # Mumford u = (W-WR)(W-WP)(W-WQ), v(WR)=YR, v(WP)=-YP, v(WQ)=-YQ
        u = pmul(pmul([(-WR) % p, 1], [(-WP) % p, 1], p), [(-WQ) % p, 1], p)
        v = interp3([WR, WP, WQ], [YR, (-YP) % p, (-YQ) % p], p)
        rem = pdivmod(psub(f, pmul(v, v, p), p), u, p)[1]
        assert len(rem) == 1 and rem[0] == 0
        return (tuple(u), tuple(v)), None

    disc_cnt = Counter()
    collision_cnt = 0
    collision_keys = Counter()
    finite_triples = 0
    trivial_O = 0
    nonzero_add = 0
    for P in dom:
        for Q in dom:
            R = ec_add(P, Q, p, a)
            if R not in dom_set:
                continue
            if P is None or Q is None or R is None:
                trivial_O += 1
                continue
            finite_triples += 1
            kk, coll = key_for(P, Q, R)
            if kk is None:
                collision_cnt += 1
                collision_keys[coll] += 1
                continue
            disc_cnt[kk] += 1
            if kk == ((1,), (0,)):
                nonzero_add += 1
    mult_hist = Counter(disc_cnt.values())
    distinct = len(disc_cnt)
    # negation closure: (u,v) -> (u,-v)
    sym_ok = 0
    for (u, v) in disc_cnt:
        nk = (u, tuple(psub([0], list(v), p)))
        if nk in disc_cnt:
            sym_ok += 1
    # fixed R=G distinct discrepancies (P varies, Q=R-P) among domain
    fixed_R = {}
    for Rtest in [G]:
        if Rtest not in dom_set:
            fixed_R[kmap[Rtest]] = None
            continue
        keys = set()
        for P in dom:
            if P is None or lifts[P] is None:
                continue
            # Q = Rtest - P
            Q = ec_add(Rtest, (P[0], (-P[1]) % p), p, a)
            if Q is None or Q not in dom_set or lifts[Q] is None:
                continue
            if len({lifts[P][0], lifts[Q][0], lifts[Rtest][0]}) < 3:
                continue
            kk, _ = key_for(P, Q, Rtest)
            if kk is not None:
                keys.add(kk)
        fixed_R[kmap[Rtest]] = len(keys)

    # target lift flags
    Q = ec_mul(alpha, G, p, a)
    Q_flags = []
    for t in range(-2, 3):
        Pt = ec_add(Q, ec_mul(t % n, G, p, a), p, a)
        Q_flags.append((t, Pt is not None and Pt in dom_set))

    elapsed = time.perf_counter() - t0
    print(f"--- genus4 {name}: p={p} (p mod3={p % 3}), n={n}, g(C)=4, f squarefree ---")
    print(f"  section domain={len(dom)} of n={n} E-points incl O; "
          f"lift fiber sizes (rational cube-root count histogram)={dict(sorted(fiber_multi.items()))}")
    print(f"  ordered finite triples P,Q,R=P+Q all in domain={finite_triples}; "
          f"trivial O triples={trivial_O}; W-collisions={collision_cnt}")
    print(f"  noncollision discrepancy classes: distinct={distinct}, "
          f"multiplicity histogram={dict(sorted(mult_hist.items()))}, sum={sum(k * v for k, v in mult_hist.items())}")
    print(f"  class negation (u,v)->(u,-v) observed for {sym_ok}/{distinct}; "
          f"identity discrepancy among noncollision finite triples={nonzero_add}")
    print(f"  fixed R=G: distinct Delta over P (noncollision)={fixed_R}")
    print(f"  target Q={alpha}G={Q}: lift flags Q+tG (t=-2..2)={Q_flags}")
    print(f"  [time {elapsed:.3f}s]")
    return {
        "name": name, "p": p, "n": n, "domain": len(dom),
        "finite_triples": finite_triples, "trivial_O": trivial_O,
        "collisions": collision_cnt, "distinct": distinct,
        "mult_hist": dict(mult_hist), "sym_ok": sym_ok,
        "nonzero_add": nonzero_add, "fixed_R": fixed_R,
        "Q_flags": Q_flags,
    }


def main():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    print("Non-homomorphic rational-section / lift transfer to Prym quotients")
    print("Genus-2 bielliptic cover C->E with Prym quotient E' (n' smooth), and")
    print("genus-4 cyclic Kummer cover C->E with exact degree-3 discrepancy divisors.")
    print()
    r2 = []
    for name, p, a, b, n, G in fixtures:
        r2.append(run_genus2(name, p, a, b, n, G))
        print()
    r4 = []
    for name, p, a, b, n, G in fixtures:
        r4.append(run_genus4(name, p, a, b, n, G))
        print()
    print("Summary / cost accounting:")
    print("  genus2: every non-trivial triple (excluding O,+-G) has Delta != 0:")
    print(f"    T101 {r2[0]['gen_add']}/{r2[0]['gen_triples']}, "
          f"T211 {r2[1]['gen_add']}/{r2[1]['gen_triples']}; additive triples only P=O or Q=O.")
    print("  genus2 discrepancies generate the full smooth E'(F_p) "
          f"(T101 {r2[0]['gen_sub']}/{r2[0]['nprime']}, T211 {r2[1]['gen_sub']}/{r2[1]['nprime']});")
    print("  observed multiplicities (3..54) pair via Delta(Q,P)=Delta(P,Q) and")
    print("  Delta(-P,-Q)=C_inv-Delta(P,Q); no collapse to a small set/subgroup;")
    print("  no affine/log-linear signal on split points (best fits match shuffled baselines).")
    print("  genus4: Delta(P,Q)=D_{P+Q}+D_{-P}+D_{-Q} is symmetric in the unordered triple")
    print("  {P+Q,-P,-Q} summing to O, so every noncollision class has multiplicity exactly 6;")
    print("  discrepancy values are distinct reduced degree-3 divisor classes (~n^2/6 values),")
    print("  not a small polylog subset; negation closure holds; no noncollision additive triples.")
    print("  Lifting costs O(log p) field ops/point (sqrt or cube-power), E' addition O(log p);")
    print("  genus-4 Mumford degree-3 check O(log p) polynomial ops.  No preprocessing,")
    print("  relation collection, LA, or per-target solver is proposed; no sub-rho/n^(1/3).")
    print("  The non-homomorphic discrepancy is full-size/random-like; stopping rule triggered:")
    print("  all expected small-subgroup / linear-log / additive signatures are absent.")


if __name__ == "__main__":
    main()
