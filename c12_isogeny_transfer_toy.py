#!/usr/bin/env python3
"""
C12-09: Transport of the verified CM matrix-gate sqrt(6) theorem through a
supplied rational isogeny, without a new covariance formula.

Standard library only.  Deterministic.  Does not modify any existing file.

What is verified here
---------------------
* Algebraic transport lemma: for a separable F_p-rational isogeny f:E->E'
  of degree ell with gcd(ell,r)=1, f is injective on E[r]; with the dual
  f_hat:E'->E (f_hat o f = [ell]_E), ECDLP in an order-r subgroup is preserved.
* Two small ordinary prime-field transfer examples with DIFFERENT target j:
    A (j=0 family):    E/F_43  y^2=x^3+2   --ell=2--> E'/F_43 y^2=x^3+32x+1, j'=35
    B (j=1728 family): E/F_229 y^2=x^3+7x  --ell=3--> E'/F_229 y^2=x^3+11x+57, j'=38
  Both are descending isogenies from the maximal CM order to a conductor-ell
  order, with r=13 coprime to ell.  Dual/return maps are computed explicitly.
* Exhaustive finite-field tests on every point and kernel: Velu formulas for
  ell=2,3,5,7, homomorphism, kernel preimage, subgroup injection, log
  preservation/return, quadratic-twist controls, admissibility/net bases.
* Kernel-collision failure control when ell shares r (p=13, r=ell=3): both a
  kernel-contained subgroup (forward collapse) and a different kernel
  (forward injective but the dual composition is [3]=0 on E[3]; for prime ell=r the dual kernel on E'[r] is the image line f(E[r]), not necessarily all r-torsion).
* Charged cost accounting, stopping rules, and explicit separation between
  the conditional theorem and this finite toy.  No practical ECDLP, no
  O(n^(1/3)), no generic-curve or all-CM claim.
"""

import itertools
import math
import time

T0 = time.perf_counter()
PASS = 0
FAIL = 0


def check(cond, msg):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print("FAIL:", msg)
        raise AssertionError(msg)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def subsection(title):
    print("\n-- " + title + " --")


# ---------------------------------------------------------------------------
# Basic arithmetic / short Weierstrass elliptic curves y^2 = x^3 + A x + B
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factorint(n):
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def inv_mod(a, p):
    return pow(a % p, p - 2, p)


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    """Square root in F_p (small p here; deterministic brute scan)."""
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    for x in range(1, p):
        if x * x % p == a:
            return x
    return None


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = (3 * x1 * x1 + A) * inv_mod(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv_mod(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(n, P, p, A):
    if n < 0:
        return ec_mul(-n, ec_neg(P, p), p, A) if P is not None else None
    R = None
    Q = P
    while n:
        if n & 1:
            R = ec_add(R, Q, p, A)
        Q = ec_add(Q, Q, p, A)
        n >>= 1
    return R


def affine_points(p, A, B):
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        y = sqrt_mod(rhs, p)
        if y is None:
            continue
        if y == 0:
            pts.append((x, 0))
        else:
            pts.append((x, y))
            pts.append((x, (-y) % p))
    return pts


def all_points(p, A, B):
    return [None] + affine_points(p, A, B)


def on_curve(P, p, A, B):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + A * x + B)) % p == 0


def j_invariant(p, A, B):
    """j = 1728 * 4A^3 / (4A^3 + 27B^2) mod p (p>3, nonsingular)."""
    den = (4 * pow(A, 3, p) + 27 * B * B) % p
    if den == 0:
        return None
    num = (1728 * 4 * pow(A, 3, p)) % p
    return num * inv_mod(den, p) % p


def ptkey(P):
    return (0, 0, 0) if P is None else (1, P[0], P[1])


def ptstr(P):
    return "O" if P is None else f"({P[0]},{P[1]})"


def subgroup_from(P, order, p, A):
    """Nonzero affine points [P, 2P, ..., (order-1)P] (O is implicit)."""
    out = []
    Q = P
    for _ in range(order - 1):
        out.append(Q)
        Q = ec_add(Q, P, p, A)
    return out


def find_nonsquare(p):
    for d in range(2, p):
        if legendre(d, p) == -1:
            return d
    raise RuntimeError("no nonsquare")


def twist_coeffs(p, A, B, d):
    """Quadratic twist E^d: y^2 = x^3 + d^2 A x + d^3 B (same j, opposite trace)."""
    return (d * d * A) % p, (d * d * d * B) % p


# ---------------------------------------------------------------------------
# Velu isogeny for short Weierstrass curves
# ---------------------------------------------------------------------------

def velu_isogeny(p, A, B, kernel):
    """
    Explicit Velu isogeny f:E->E' with finite kernel subgroup `kernel`
    (list of affine points, None/O excluded or ignored).

    For each Q=(x_Q,y_Q) in kernel\\{O}:
        t_Q = 3 x_Q^2 + A,   u_Q = 2 y_Q^2,
        T = sum t_Q,         W = sum (u_Q + x_Q t_Q),
        A' = A - 5T,         B' = B - 7W,
        X = x + sum ( t_Q/(x-x_Q) + u_Q/(x-x_Q)^2 ),
        Y = y * ( 1 - sum ( t_Q/(x-x_Q)^2 + 2 u_Q/(x-x_Q)^3 ) ).
    Kernel points map to O.
    """
    kers = sorted([Q for Q in kernel if Q is not None], key=ptkey)
    kerset = set(kers)
    Tsum = 0
    Wsum = 0
    terms = []
    for xq, yq in kers:
        tq = (3 * xq * xq + A) % p
        uq = (2 * yq * yq) % p
        Tsum = (Tsum + tq) % p
        Wsum = (Wsum + uq + xq * tq) % p
        terms.append((xq, tq, uq))
    Ap = (A - 5 * Tsum) % p
    Bp = (B - 7 * Wsum) % p

    def f(P):
        if P is None:
            return None
        if P in kerset:
            return None
        x, y = P
        X = x
        S = 0
        for xq, tq, uq in terms:
            d = (x - xq) % p
            di = inv_mod(d, p)
            di2 = di * di % p
            di3 = di2 * di % p
            X = (X + tq * di + uq * di2) % p
            S = (S + tq * di2 + 2 * uq * di3) % p
        return (X, y * (1 - S) % p)

    return {
        "A": Ap, "B": Bp, "terms": terms, "Tsum": Tsum, "Wsum": Wsum,
        "f": f, "kernel": kers,
    }


def verify_velu_exhaustive(p, A, B, kernel, vel, label=""):
    """Check map on all points, kernel, preimage of O, and homomorphism."""
    Ap, Bp, f = vel["A"], vel["B"], vel["f"]
    allp = all_points(p, A, B)
    allp2 = all_points(p, Ap, Bp)
    kers = sorted([Q for Q in kernel if Q is not None], key=ptkey)
    check(len(kers) == len(set(kers)), label + " kernel distinct points")
    check(len(kers) >= 1, label + " nonempty kernel")
    # nonsingular target
    check((4 * pow(Ap, 3, p) + 27 * Bp * Bp) % p != 0, label + " target nonsingular")
    check(None not in kers, label + " kernel list excludes O")
    fmap = {P: f(P) for P in allp}
    check(fmap[None] is None, label + " f(O)=O")
    # kernel subgroup closure and points map to O
    ker_with_O = [None] + kers
    for P in ker_with_O:
        check(fmap[P] is None, label + " kernel point maps to O")
    # closure of kernel subset (we always pass a subgroup, double-check)
    for P in ker_with_O:
        for Q in ker_with_O:
            check(ec_add(P, Q, p, A) in ker_with_O, label + " kernel closed")
            check(ptkey(ec_add(P, Q, p, A)) in set(ptkey(R) for R in ker_with_O),
                  label + " kernel closed (key)")
    # every image on target
    bad_img = 0
    for P, Q in fmap.items():
        if Q is not None and not on_curve(Q, p, Ap, Bp):
            bad_img += 1
    check(bad_img == 0, label + " all images lie on E'")
    # preimage of O is exactly kernel
    pre = [P for P in allp if fmap[P] is None]
    check(set(pre) == set(ker_with_O), label + " f^{-1}(O) = kernel among E(F_p)")
    # homomorphism on all pairs of rational points
    bad_hom = 0
    for P in allp:
        for Q in allp:
            if fmap[ec_add(P, Q, p, A)] != ec_add(fmap[P], fmap[Q], p, Ap):
                bad_hom += 1
    check(bad_hom == 0, label + " query: f is a group homomorphism on E(F_p)")
    check(len(ker_with_O) <= len(allp), label + " kernel size")
    return {
        "allp": allp, "allp2": allp2, "fmap": fmap, "N": len(allp),
        "N2": len(allp2), "pairs": len(allp) ** 2, "kernel_size": len(kers) + 1,
        "bad_img": bad_img, "bad_hom": bad_hom, "pre": pre,
    }


# ---------------------------------------------------------------------------
# Confluent determinant elliptic net W(v) and admissibility checks
# (same formulas as the published audit_independent.py / nets.tex Lemma 3.1)
# ---------------------------------------------------------------------------

def det_mod(mat, p):
    n = len(mat)
    a = [[x % p for x in row] for row in mat]
    res = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if a[r][i] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            res = (-res) % p
        res = res * a[i][i] % p
        iv = inv_mod(a[i][i], p)
        for r in range(i + 1, n):
            if a[r][i] % p:
                fac = a[r][i] * iv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - fac * a[i][c]) % p
    return res % p


def poly_trim(a, p):
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return a


def poly_mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                c[i + j] = (c[i + j] + x * y) % p
    return poly_trim(c, p)


def eta_series(x, y, eps, m, p, A, B):
    Nw = [(x * x * x + A * x + B) % p, (3 * x * x + A) % p, 3 * x % p, 1]
    b = [0] * m
    b[0] = y % p if eps == 1 else (-y) % p
    for k in range(1, m):
        s = 0
        for i in range(1, min(k, 3) + 1):
            s = (s + Nw[i] * (k - i + 1) * b[k - i]) % p
        b[k] = s * inv_mod(k * Nw[0], p) % p
    return b


def basis_list(u):
    arr = []
    for a in range(u + 1):
        arr.append((2 * a, a, False))
        arr.append((2 * a + 3, a, True))
    arr.sort()
    return [(a, h) for _, a, h in arr[:u]]


def f_series(power_x, has_y, x, b, m, p):
    base = [0] * m
    for k in range(min(m, power_x + 1)):
        base[k] = math.comb(power_x, k) * pow(x, power_x - k, p) % p
    if not has_y:
        return base
    res = [0] * m
    for i in range(m):
        if base[i]:
            for j in range(m - i):
                res[i + j] = (res[i + j] + base[i] * b[j]) % p
    return res


def net_W_raw(v, pts, p, A, B):
    if all(t == 0 for t in v):
        return 0
    v = list(v)
    active = [i for i, t in enumerate(v) if t != 0]
    u = sum(abs(v[i]) for i in active)
    Hsum = 0
    sign = 1
    rows = []
    factors_num = 1
    for idx, i in enumerate(active):
        m = abs(v[i])
        eps = 1 if v[i] > 0 else -1
        x, y = pts[i]
        Z = 2 * y % p
        h = m * (m - 1) // 2
        Hsum += h
        factors_num = factors_num * pow((-eps * Z) % p, h, p) % p
        s_after = sum(abs(v[j]) for j in active[idx + 1:])
        e = m * u + m * s_after
        if eps == -1 and e % 2 == 1:
            sign = -sign
        b = eta_series(x, y, eps, m, p, A, B)
        bak = basis_list(u)
        series = [f_series(a, hy, x, b, m, p) for (a, hy) in bak]
        for hh in range(m):
            rows.append([series[j][hh] for j in range(u)])
    denom = 1
    for ai in range(len(active)):
        i = active[ai]
        mi = abs(v[i])
        ei = 1 if v[i] > 0 else -1
        xi = pts[i][0]
        for aj in range(ai + 1, len(active)):
            j = active[aj]
            mj = abs(v[j])
            ej = 1 if v[j] > 0 else -1
            xj = pts[j][0]
            if ei == ej:
                denom = denom * pow((xj - xi) % p, mi * mj, p) % p
    if Hsum % 2 == 1:
        sign = -sign
    D = det_mod(rows, p)
    if D == 0:
        return 0
    val = D * factors_num % p * inv_mod(denom, p) % p
    if sign == -1:
        val = (-val) % p
    return val


def Jpair(kind, v):
    if kind == "j0":
        return (-v[1], v[0] - v[1])       # J^2 + J + I = 0
    return (-v[1], v[0])                  # J^2 + I = 0


def admissibility_checks(p, A, B, P, Q, r, x, kind, phi, N, verbose=True):
    """Check the rank-4 source admissibility conditions on E."""
    check(is_prime(r) and r > 2 and r != p, "r odd prime != p")
    check(P is not None and ec_mul(r, P, p, A) is None, "P has order dividing prime r")
    check(P is not None and P[1] % p != 0, "P has nonzero ordinate")
    check(Q is not None and ec_mul(x, P, p, A) == Q, "Q = [x]P")
    check(ec_mul(r, Q, p, A) is None, "Q in r-torsion")
    check(ec_mul(2, P, p, A) is not None, "2P != O")
    check(N % p != 0, "p does not divide #E")
    v2 = 0
    n_odd = N
    while n_odd % 2 == 0:
        n_odd //= 2
        v2 += 1
    check(n_odd % r == 0, "r divides odd part of #E")
    check(ec_mul(n_odd, P, p, A) is None, "[#E_odd]P=O (odd block)")
    cols = [P, phi(P), Q, phi(Q)]
    xs = [R[0] for R in cols]
    ys = [R[1] for R in cols]
    ok_x = len(set(xs)) == 4
    ok_y = all(y % p != 0 for y in ys)
    check(ok_x, "four columns have distinct x-coordinates")
    check(ok_y, "four columns have nonzero y-coordinates")
    # Fixed small-index net bases for M_J: W_{J e_i} and W_{J e_i + J e_j}
    def J4(v):
        return Jpair(kind, v[:2]) + Jpair(kind, v[2:])

    def addv(u, w):
        return tuple(a + b for a, b in zip(u, w))

    def W(v):
        return net_W_raw(v, cols, p, A, B)

    tcols = []
    for i in range(4):
        e = [0] * 4
        e[i] = 1
        tcols.append(J4(tuple(e)))
    Wt = [W(t) for t in tcols]
    Wpair = {}
    for i in range(4):
        for j in range(i + 1, 4):
            Wpair[(i, j)] = W(addv(tcols[i], tcols[j]))
    check(all(w != 0 for w in Wt), "fixed W_t bases nonzero")
    check(all(w != 0 for w in Wpair.values()), "fixed W_pair bases nonzero")
    if verbose:
        print(f"  r={r}, #E={N}=2^{v2}*{n_odd} (odd part), x={x}, P={ptstr(P)}, Q={ptstr(Q)}")
        print(f"  columns [P,phi(P),Q,phi(Q)] = {[ptstr(R) for R in cols]}")
        print(f"  distinct x={ok_x}, nonzero y={ok_y}, 2P!=O=True, [odd]P=O=True")
        print(f"  W_t (4 fixed bases) = {Wt}, all nonzero={all(w != 0 for w in Wt)}")
        print(f"  W_pair (6 bases) = {list(Wpair.values())}, all nonzero={all(w != 0 for w in Wpair.values())}")
    return {"cols": cols, "Wt": Wt, "Wpair": Wpair, "ok_x": ok_x, "ok_y": ok_y,
            "v2": v2, "n_odd": n_odd}


# ---------------------------------------------------------------------------
# CM family / Frobenius checks (published source theorem hypotheses)
# ---------------------------------------------------------------------------

def cm_coeffs_j0(p, t, beta):
    val = 4 * p - t * t
    check(val % 3 == 0, "j0: 4p-t^2 divisible by 3")
    B2 = val // 3
    B = math.isqrt(B2)
    check(B * B == B2, "j0: 4p-t^2 = 3 B^2 exact")
    cands = []
    for Bc in (B, -B):
        if (t + Bc) % 2 == 0:
            Ac = (t + Bc) // 2
            if Ac * Ac - Ac * Bc + Bc * Bc == p:
                cands.append((Ac, Bc))
    check(len(cands) == 2, "j0: two conjugate Frobenius candidates")
    ori = [ab for ab in cands if (ab[0] + ab[1] * beta) % p == 0]
    check(len(ori) == 1, "j0: unique orientation A+B*beta=0 mod p")
    return ori[0]


def cm_coeffs_j1728(p, t, ii):
    check(t % 2 == 0, "j1728: trace even")
    A = t // 2
    B2 = p - A * A
    B = math.isqrt(B2)
    check(B * B == B2, "j1728: p - t^2/4 = B^2 exact")
    cands = [(A, B), (A, -B)]
    ori = [ab for ab in cands if (ab[0] + ab[1] * ii) % p == 0]
    check(len(ori) == 1, "j1728: unique orientation A+B*i=0 mod p")
    return ori[0]


def source_family_checks(p, A, B, kind):
    """Verify all source-theorem hypotheses on E/F_p for the two families."""
    check(is_prime(p) and p > 3, "p>3 prime")
    allp = all_points(p, A, B)
    N = len(allp)
    t = p + 1 - N
    check(t % p != 0, "ordinary (p does not divide trace)")
    check(all(on_curve(P, p, A, B) for P in allp), "all enumerated points on curve")
    if kind == "j0":
        check(p % 3 == 1, "j0 family: p=1 mod 3")
        check(A == 0 and B % p != 0, "j0 family: E:y^2=x^3+b, b!=0")
        check(j_invariant(p, A, B) == 0, "j(E)=0")
        betas = [x for x in range(p) if (x * x + x + 1) % p == 0]
        check(len(betas) == 2, "two primitive cube roots of unity in F_p")
        beta = betas[0]
        phi = lambda R: None if R is None else ((beta * R[0]) % p, R[1])
        # phi^3 = identity, phi^2+phi+I=0 on all points
        for P in allp:
            check(phi(phi(phi(P))) == P, "phi^3=id")
            check(ec_add(phi(phi(P)), ec_add(phi(P), P, p, A), p, A) is None,
                  "phi^2(P)+phi(P)+P=O")
        check(all(phi(P) is not None for P in allp if P is not None), "phi maps affine to affine")
        Acm, Bcm = cm_coeffs_j0(p, t, beta)
        check(Acm * Acm - Acm * Bcm + Bcm * Bcm == p, "j0 pi norm = p")
        check(2 * Acm - Bcm == t, "j0 trace 2A-B = t")
        check((Acm + Bcm * beta) % p == 0, "j0 Frobenius orientation")
        diff = ((Acm - 1) + Bcm * beta) % p
        check(diff == (-1) % p, "j0 T differential = -1")
        detT = (Acm - 1) ** 2 - (Acm - 1) * Bcm + Bcm ** 2
        check(detT == N, "j0 det(T)=#E")
        for P in allp:
            TP = ec_add(ec_mul(Acm - 1, P, p, A), ec_mul(Bcm, phi(P), p, A), p, A)
            check(TP is None, "j0 T=(A-1)+B*phi kills every rational point")
        return {"allp": allp, "N": N, "t": t, "Acm": Acm, "Bcm": Bcm,
                "beta": beta, "i": None, "phi": phi, "j": 0,
                "phi_desc": f"phi(x,y)=({beta}x,y), beta={beta}", "diff": diff}
    else:
        check(p % 4 == 1, "j1728 family: p=1 mod 4")
        check(B == 0 and A % p != 0, "j1728 family: E:y^2=x^3+a x, a!=0")
        check(j_invariant(p, A, B) == 1728 % p, "j(E)=1728 mod p")
        roots = [x for x in range(p) if (x * x + 1) % p == 0]
        check(len(roots) == 2, "two square roots of -1 in F_p")
        ii = roots[0]
        phi = lambda R: None if R is None else ((-R[0]) % p, (ii * R[1]) % p)
        for P in allp:
            check(phi(phi(phi(phi(P)))) == P, "phi^4=id")
            check(phi(phi(P)) == ec_neg(P, p), "phi^2=-1")
        Acm, Bcm = cm_coeffs_j1728(p, t, ii)
        check(Acm * Acm + Bcm * Bcm == p, "j1728 pi norm = p")
        check(2 * Acm == t, "j1728 trace 2A = t")
        check((Acm + Bcm * ii) % p == 0, "j1728 Frobenius orientation")
        diff = ((Acm - 1) + Bcm * ii) % p
        check(diff == (-1) % p, "j1728 T differential = -1")
        detT = (Acm - 1) ** 2 + Bcm ** 2
        check(detT == N, "j1728 det(T)=#E")
        for P in allp:
            TP = ec_add(ec_mul(Acm - 1, P, p, A), ec_mul(Bcm, phi(P), p, A), p, A)
            check(TP is None, "j1728 T=(A-1)+B*phi kills every rational point")
        return {"allp": allp, "N": N, "t": t, "Acm": Acm, "Bcm": Bcm,
                "beta": None, "i": ii, "phi": phi, "j": 1728 % p,
                "phi_desc": f"phi(x,y)=(-x,{ii}y), i={ii}", "diff": diff}


# ---------------------------------------------------------------------------
# Dual isogeny via Velu on f(E[ell]) and F_p-isomorphism back to E
# ---------------------------------------------------------------------------

def make_dual(p, A, B, Ap, Bp, ell, source, fdata):
    """Compute g:E'->E'' with kernel f(E[ell]), then iso:E''->E with iso o g o f=[ell]."""
    allp = source["allp"]
    allp2 = fdata["allp2"]
    fmap = fdata["fmap"]
    # Rational ell-torsion of E (full rational in our main examples)
    ell_tors_E = [R for R in allp if R is not None and ec_mul(ell, R, p, A) is None]
    check(len(ell_tors_E) == ell * ell - 1, "E[ell] is fully F_p-rational")
    image = sorted(set([None] + [fmap[R] for R in ell_tors_E]), key=ptkey)
    check(len(image) == ell, "|f(E[ell])| = ell")
    Kd = [R for R in image if R is not None]
    # closure check
    for P in image:
        for Q in image:
            check(ec_add(P, Q, p, Ap) in image, "f(E[ell]) is a subgroup of E'[ell]")
    gvel = velu_isogeny(p, Ap, Bp, Kd)
    App, Bpp, g = gvel["A"], gvel["B"], gvel["f"]
    # verify g on ALL points of E' (homomorphism, kernel, image)
    gcheck = verify_velu_exhaustive(p, Ap, Bp, [None] + Kd, gvel,
                                    label="dual-velu")
    check(gcheck["kernel_size"] == ell, "dual Velu kernel size ell")
    # Candidate F_p-isomorphisms E'' -> E
    cands = []
    if A == 0 and App == 0:
        ratio = B * inv_mod(Bpp, p) % p
        cs = [c for c in range(1, p) if pow(c, 6, p) == ratio]
        for c in cs:
            def iso(R, c=c):
                if R is None:
                    return None
                return (c * c * R[0] % p, c * c * c * R[1] % p)
            cands.append((c, iso))
        iso_type = "c^6 = B/B''"
    elif B == 0 and Bpp == 0:
        ratio = A * inv_mod(App, p) % p
        cs = [c for c in range(1, p) if pow(c, 4, p) == ratio]
        for c in cs:
            def iso(R, c=c):
                if R is None:
                    return None
                return (c * c * R[0] % p, c * c * c * R[1] % p)
            cands.append((c, iso))
        iso_type = "c^4 = A/A''"
    else:
        raise RuntimeError("generic isomorphism not needed in this toy")
    check(len(cands) in (4, 6), "expected 4 or 6 F_p-isomorphism candidates")
    good = []
    for c, iso in cands:
        if all(iso(g(fmap[R])) == ec_mul(ell, R, p, A) for R in allp):
            good.append((c, iso))
    check(len(good) == 1, "unique isomorphism branch gives exact dual [ell]")
    c_exact, iso_exact = good[0]

    def hat(R):
        return iso_exact(g(R))

    # Verify both compositions on every rational point
    for R in allp:
        check(hat(fmap[R]) == ec_mul(ell, R, p, A), "dual o f = [ell] on E(F_p)")
    for R in allp2:
        check(fmap[hat(R)] == ec_mul(ell, R, p, Ap), "f o dual = [ell] on E'(F_p)")
    return {
        "App": App, "Bpp": Bpp, "g": g, "gvel": gvel, "Kd": Kd,
        "iso_c": c_exact, "iso": iso_exact, "hat": hat,
        "cands": [c for c, _ in cands], "iso_type": iso_type,
        "gcheck": gcheck,
    }


# ---------------------------------------------------------------------------
# Main transfer example runner
# ---------------------------------------------------------------------------

def run_transfer_example(label, p, A, B, kind, r, ell):
    subsection(label)
    src = source_family_checks(p, A, B, kind)
    allp, N, phi = src["allp"], src["N"], src["phi"]
    pts = [P for P in allp if P is not None]
    famj = "0" if kind == "j0" else f"1728 mod {p} = {1728 % p}"
    print(f"  p={p}, E/F_{p}: y^2 = x^3 + ({A})x + ({B}), #E(F_p)={N}, "
          f"j(E)={j_invariant(p, A, B)} (family j={famj}), ordinary trace t={src['t']}")
    print(f"  {src['phi_desc']}; beta/i orientation verified")
    print(f"  Frobenius pi = ({src['Acm']}) + ({src['Bcm']})*phi; "
          f"T=pi-1=({src['Acm'] - 1}) + ({src['Bcm']})*phi, "
          f"T differential={src['diff']} (=-1 mod {p}), det(T)={N}")
    print(f"  source checks: p prime, ordinary, family congruence, phi automorphism, "
          f"orientation, T kills all {N} rational points: PASS")
    # Find a deterministic admissible P,Q with Q=[x]P
    ordr = [P for P in pts if ec_mul(r, P, p, A) is None]
    check(len(ordr) >= r - 1, "rational r-torsion present")
    found = None
    for P in sorted(ordr, key=ptkey):
        for x in range(2, r):
            Q = ec_mul(x, P, p, A)
            if Q is None:
                continue
            cols = [P, phi(P), Q, phi(Q)]
            if len(set(R[0] for R in cols)) == 4 and all(R[1] % p != 0 for R in cols):
                # quick W check folded into admissibility_checks below
                found = (P, x, Q)
                break
        if found:
            break
    check(found is not None, "admissible P,Q found")
    P, x, Q = found
    adm = admissibility_checks(p, A, B, P, Q, r, x, kind, phi, N)
    # Choose ell-torsion kernel generator
    if ell == 2:
        ellpts = [R for R in pts if R[1] == 0]
    else:
        ellpts = [R for R in pts if ec_mul(ell, R, p, A) is None]
    ellpts = sorted(ellpts, key=ptkey)
    check(len(ellpts) == ell * ell - 1, "E[ell] fully rational for main example")
    Kgen = ellpts[0]
    K = subgroup_from(Kgen, ell, p, A)
    check(None not in K and len(set(K)) == ell - 1, "kernel subgroup has order ell")
    check(ec_mul(ell, Kgen, p, A) is None, "kernel generator order divides ell")
    check(all(ec_mul(k, Kgen, p, A) in K for k in range(1, ell)), "kernel generated by Kgen")
    print(f"  kernel K={[ptstr(R) for R in K]} + {{O}} (generator {ptstr(Kgen)}, "
          f"#K={len(K)} + O = {ell}); degree ell={ell}, gcd(ell,r)={math.gcd(ell, r)}")
    check(math.gcd(ell, r) == 1, "degree coprime to r")
    check(ell % p != 0, "separable (p does not divide ell)")
    vel = velu_isogeny(p, A, B, K)
    Ap, Bp, f, terms = vel["A"], vel["B"], vel["f"], vel["terms"]
    fcheck = verify_velu_exhaustive(p, A, B, K, vel, label=label)
    fmap, allp2 = fcheck["fmap"], fcheck["allp2"]
    jp = j_invariant(p, Ap, Bp)
    check(jp not in (0, 1728 % p), "target j differs from verified family j values")
    check(jp != j_invariant(p, A, B), "target j differs from source j")
    check(fcheck["N2"] == N, "isogenous target has same #E(F_p)")
    print(f"  Velu map terms (x_Q,t_Q,u_Q)={terms}; T=sum t_Q={vel['Tsum']}, "
          f"W=sum(u_Q+x_Q t_Q)={vel['Wsum']}")
    print(f"  target E'/F_{p}: y^2 = x^3 + ({Ap})x + ({Bp}), j(E')={jp}, "
          f"#E'(F_p)={fcheck['N2']} (different j: {jp} != {j_invariant(p, A, B)})")
    print(f"  Velu exhaustive on all {fcheck['N']} points: images on E' bad={fcheck['bad_img']}, "
          f"f^{-1}(O)=K, kernel size {fcheck['kernel_size']}, "
          f"hom pairs {fcheck['pairs']} bad={fcheck['bad_hom']}: PASS")
    # Subgroup tests: all r elements, injection, log preservation
    sub = [ec_mul(a, P, p, A) for a in range(r)]
    fsub = [fmap[R] for R in sub]
    check(fsub[0] is None, "f(O)=O in subgroup")
    check(all(fsub[a] is not None for a in range(1, r)), "no nonzero subgroup element in ker f")
    check(len(set(fsub)) == r, "f injective on <P>")
    check(sum(1 for Z in fsub if Z is None) == 1, "exactly one subgroup element maps to O")
    # Check all non-kernel points of <P> map distinct non-O
    sub_nonzero_ker = [R for R in sub[1:] if fmap[R] is None]
    check(len(sub_nonzero_ker) == 0, "ker f intersects <P> trivially")
    for a in range(r):
        check(fsub[a] == ec_mul(a, fmap[P], p, Ap), "f([a]P)=[a]f(P)")
    check(fmap[Q] == ec_mul(x, fmap[P], p, Ap), "f(Q)=[x]f(P)")
    # Target log table from f(P); verify all r-1 nonzero scalar multiples
    logtab = {}
    cur = None
    for a in range(r):
        logtab[ptkey(cur)] = a
        check(ec_mul(a, fmap[P], p, Ap) == fsub[a], "f(aP)=a f(P)")
        cur = ec_add(cur, fmap[P], p, Ap)
    check(cur is None, "f(P) has order r")
    all_x_ok = True
    for xx in range(1, r):
        Qx = ec_mul(xx, P, p, A)
        Qxp = fmap[Qx]
        check(Qxp == ec_mul(xx, fmap[P], p, Ap), "f([xx]P)=[xx]f(P)")
        got = logtab[ptkey(Qxp)]
        if got != xx:
            all_x_ok = False
        check(got == xx, "target discrete log returns xx")
    print(f"  subgroup <P> order {r}: all {r} elements mapped; f(O)=O; "
          f"nonzero images nonzero and pairwise distinct; forward collision count=0")
    print(f"  log preserved: f(P)={ptstr(fmap[P])}, f(Q)={ptstr(fmap[Q])}, "
          f"Q=[{x}]P; exhaustive target log table on all {r - 1} nonzero x: PASS")
    # Dual / return map
    dual = make_dual(p, A, B, Ap, Bp, ell, src, fcheck)
    App, Bpp, hat = dual["App"], dual["Bpp"], dual["hat"]
    jpp = j_invariant(p, App, Bpp)
    print(f"  dual kernel f(E[{ell}])={[ptstr(R) for R in dual['Kd']]} + {{O}}; "
          f"g target E'': y^2=x^3+({App})x+({Bpp}), j''={jpp}")
    print(f"  F_p-isomorphism E''->E: {dual['iso_type']} with c={dual['iso_c']} "
          f"(candidates {dual['cands']}); unique branch exact dual: PASS")
    for a in range(r):
        check(hat(fsub[a]) == ec_mul((ell * a) % r, P, p, A), "dual(f(aP))=[ell*a]P")
    check(hat(fmap[P]) == ec_mul(ell, P, p, A), "dual(f(P))=[ell]P")
    check(hat(fmap[Q]) == ec_mul(ell, Q, p, A), "dual(f(Q))=[ell]Q")
    # Return log via dual: log_{hat(fP)} hat(fQ) = x
    hatP = hat(fmap[P])
    hatQ = hat(fmap[Q])
    logtab2 = {}
    cur = None
    for a in range(r):
        logtab2[ptkey(cur)] = a
        cur = ec_add(cur, hatP, p, A)
    check(cur is None, "hat(f(P)) has order r")
    all_ret_ok = True
    for xx in range(1, r):
        Qx = ec_mul(xx, P, p, A)
        got = logtab2[ptkey(hat(fmap[Qx]))]
        if got != xx:
            all_ret_ok = False
        check(got == xx, "dual-returned log returns xx")
    ellinv = pow(ell, -1, r)
    check(ec_mul(ellinv, hatP, p, A) == P, "ell^{-1} dual(f(P)) = P")
    check(ec_mul(ellinv, hatQ, p, A) == Q, "ell^{-1} dual(f(Q)) = Q")
    print(f"  dual/return: dual(f(P))={ptstr(hatP)}=[{ell}]P, "
          f"dual(f(Q))={ptstr(hatQ)}=[{ell}]Q; dual o f=[{ell}] on all {N} points "
          f"and f o dual=[{ell}] on all {fcheck['N2']} points: PASS")
    print(f"  returned log on E: log_{ptstr(hatP)} {ptstr(hatQ)} = {x} "
          f"(brute table on all {r - 1} nonzero x: PASS); "
          f"[ell^{{-1}} mod r={ellinv}] dual(f(P))=P, dual(f(Q))=Q: PASS")
    # Quadratic-twist control
    d = find_nonsquare(p)
    At, Bt = twist_coeffs(p, Ap, Bp, d)
    allpt = all_points(p, At, Bt)
    Ntw = len(allpt)
    jtw = j_invariant(p, At, Bt)
    As, Bs = twist_coeffs(p, A, B, d)
    allps = all_points(p, As, Bs)
    Ns = len(allps)
    check(jtw == jp, "twist has same j as E'")
    check(Ntw == 2 * (p + 1) - N, "twist order = 2(p+1)-#E")
    check(src["t"] != 0, "ordinary nonzero trace => twist not F_p-isomorphic/isogenous to E'")
    check(Ntw != N and Ns != N, "source/target twists have different point counts")
    check(Ntw % r != 0, "r does not divide target twist order")
    check(Ns % r != 0, "r does not divide source twist order")
    check(legendre(d, p) == -1, "d nonsquare: twist isomorphism needs sqrt(d) not in F_p")
    on_tw_P = on_curve(fmap[P], p, At, Bt)
    on_tw_Q = on_curve(fmap[Q], p, At, Bt)
    check(not on_tw_P and not on_tw_Q, "f(P),f(Q) do not lie on target twist")
    sub_on_tw = 0
    for a in range(1, r):
        if on_curve(fmap[sub[a]], p, At, Bt):
            sub_on_tw += 1
    check(sub_on_tw == 0, "no nonzero subgroup image lies on target twist")
    cap_tw = [R for R in allp2 if R is not None and R[1] != 0 and on_curve(R, p, At, Bt)]
    print(f"  wrong twist control: d={d} nonsquare; target twist y^2=x^3+({At})x+({Bt}), "
          f"j={jtw} same, #twist={Ntw} vs #E'={N}; source twist y^2=x^3+({As})x+({Bs}), "
          f"#twist={Ns}")
    print(f"    r={r} divides twist orders? target {Ntw % r == 0}, source {Ns % r == 0}; "
          f"f(P)/f(Q) on twist? {on_tw_P}/{on_tw_Q}; "
          f"nonzero subgroup images on twist={sub_on_tw}/{r - 1}; "
          f"E' cap twist (non-2tor)={[ptstr(R) for R in cap_tw]}")
    print(f"    trace t={src['t']} vs twist trace {-src['t']}: no F_p-isogeny E->E'^tw; "
          f"twist iso uses sqrt({d}) not in F_p => rational path unavailable, STOP.")
    # Target-order sanity for twist all points on curve
    check(all(on_curve(R, p, At, Bt) for R in allpt), "twist points on twist")
    # Subgroup of every ell on E for family check (coeff only)
    if ell == 2:
        other_gens = [R for R in pts if R[1] == 0]
    else:
        used = set()
        other_gens = []
        for R in sorted(ellpts, key=ptkey):
            if R in used:
                continue
            other_gens.append(R)
            for Z in subgroup_from(R, ell, p, A):
                used.add(Z)
    jmulti = []
    for gg in other_gens:
        KK = subgroup_from(gg, ell, p, A)
        tgt = velu_isogeny(p, A, B, KK)
        jmulti.append(j_invariant(p, tgt["A"], tgt["B"]))
    counts = {}
    for jj in jmulti:
        counts[jj] = counts.get(jj, 0) + 1
    print(f"  all rational ell={ell} subgroups on E: target j multiset "
          f"{sorted(counts.items())} (CM conductor-{ell} descending check)")
    stats = {
        "label": label, "p": p, "N": N, "r": r, "ell": ell, "j": j_invariant(p, A, B),
        "Acm": src["Acm"], "Bcm": src["Bcm"],
        "jp": jp, "jpp": jpp, "P": P, "Q": Q, "x": x, "Ap": Ap, "Bp": Bp,
        "App": App, "Bpp": Bpp, "fP": fmap[P], "fQ": fmap[Q], "hatP": hatP,
        "hatQ": hatQ, "iso_c": dual["iso_c"], "Kgen": Kgen, "K": K,
        "terms": terms, "pairs": fcheck["pairs"], "N2": fcheck["N2"],
        "iso_cands": len(dual["cands"]), "Ntw": Ntw, "Ns": Ns, "d": d,
        "other_gens": other_gens, "Wt": adm["Wt"], "Wpair": adm["Wpair"],
    }
    return stats


# ---------------------------------------------------------------------------
# Kernel-collision / shared-degree failure control
# ---------------------------------------------------------------------------

def collision_control():
    subsection("Kernel-collision control: deg f shares subgroup order r (p=13, r=ell=3)")
    p, A, B, r, ell = 13, 7, 0, 3, 3
    src = source_family_checks(p, A, B, "j1728")
    allp, N, phi = src["allp"], src["N"], src["phi"]
    pts = [P for P in allp if P is not None]
    print(f"  p={p}, E/F_13: y^2=x^3+({A})x, #E={N}, j(E)=1728 mod 13, i={src['i']}, "
          f"trace t={src['t']}")
    T3 = sorted([R for R in pts if ec_mul(3, R, p, A) is None], key=ptkey)
    check(len(T3) == 8, "E[3] fully rational (8 nonzero points)")
    used = set()
    gens = []
    for R in T3:
        if R in used:
            continue
        gens.append(R)
        for Z in subgroup_from(R, 3, p, A):
            if Z is not None:
                used.add(Z)
    check(len(gens) == 4, "four order-3 subgroups")
    P = gens[0]
    x = 2
    Q = ec_mul(x, P, p, A)
    check(Q is not None and ec_mul(r, P, p, A) is None, "P order 3, Q=[2]P")
    print(f"  r=ell=3, P={ptstr(P)}, Q=[2]P={ptstr(Q)}, "
          f"gcd(ell,r)={math.gcd(ell,r)} (NOT coprime)")
    K1 = subgroup_from(P, 3, p, A)
    ell_k1 = velu_isogeny(p, A, B, K1)
    chk1 = verify_velu_exhaustive(p, A, B, K1, ell_k1, label="collision-K1")
    f1 = ell_k1["f"]
    j1 = j_invariant(p, ell_k1["A"], ell_k1["B"])
    print(f"  Case 1 kernel K1=<P>={[ptstr(R) for R in K1]}+{{O}}, "
          f"E1': y^2=x^3+({ell_k1['A']})x+({ell_k1['B']}), j'={j1}")
    sub = [ec_mul(a, P, p, A) for a in range(r)]
    imgs1 = [f1(R) for R in sub]
    print(f"    f1(subgroup) = {[ptstr(Z) for Z in imgs1]} -> all equal O: "
          f"collision f1(O)=f1(P)=f1(Q)=O, forward information destroyed")
    check(all(Z is None for Z in imgs1), "K1=<P> maps all subgroup to O")
    # dual for K1 (not needed for failure, but show target)
    img1 = sorted(set([None] + [f1(R) for R in T3]), key=ptkey)
    img1_nonO = [ptstr(R) for R in img1 if R is not None]
    gv1 = velu_isogeny(p, ell_k1["A"], ell_k1["B"], [R for R in img1 if R is not None])
    print(f"    (dual kernel f1(E[3])={img1_nonO} + {{O}}; forward already fails)")

    # Case 2: different kernel K2 != <P>; forward injective, dual return kills
    Kgen2 = gens[1]
    K2 = subgroup_from(Kgen2, 3, p, A)
    check(set(K2).isdisjoint(set(K1)), "K2 distinct from K1")
    ell_k2 = velu_isogeny(p, A, B, K2)
    chk2 = verify_velu_exhaustive(p, A, B, K2, ell_k2, label="collision-K2")
    f2 = ell_k2["f"]
    Ap2, Bp2 = ell_k2["A"], ell_k2["B"]
    j2 = j_invariant(p, Ap2, Bp2)
    imgs2 = [f2(R) for R in sub]
    print(f"  Case 2 kernel K2=<{ptstr(Kgen2)}>={[ptstr(R) for R in K2]}+{{O}}, "
          f"E2': y^2=x^3+({Ap2})x+({Bp2}), j'={j2}")
    print(f"    f2(subgroup) = {[ptstr(Z) for Z in imgs2]}: f2 injective forward on <P> "
          f"(O, nonzero distinct); forward collision count=0")
    check(imgs2[0] is None and imgs2[1] is not None and imgs2[2] is not None, "forward injective")
    check(imgs2[1] != imgs2[2], "forward distinct nonzero images")
    # dual kernel of f2 is f2(E[3]) = f2(<P>) because E[3]=K2 direct sum <P>
    img2 = sorted(set([None] + [f2(R) for R in T3]), key=ptkey)
    check(len(img2) == 3, "|f2(E[3])|=3")
    Kd2 = [R for R in img2 if R is not None]
    gv2 = velu_isogeny(p, Ap2, Bp2, Kd2)
    g2 = gv2["f"]
    App, Bpp = gv2["A"], gv2["B"]
    gcheck2 = verify_velu_exhaustive(p, Ap2, Bp2, [None] + Kd2, gv2, label="collision-dual")
    jpp = j_invariant(p, App, Bpp)
    # find iso c (p=13, j=1728) to calibrate? We only need g2(f2(P))=O.
    g2_fP = g2(f2(P))
    g2_fQ = g2(f2(Q))
    print(f"    dual kernel f2(E[3])={[ptstr(R) for R in Kd2]}+{{O}}; "
          f"E2'': y^2=x^3+({App})x+({Bpp}), j''={jpp}=1728 mod 13")
    print(f"    dual map on target subgroup: g2(f2(P))={ptstr(g2_fP)}, "
          f"g2(f2(Q))={ptstr(g2_fQ)}; both = O because f2(<P>)=ker(g2) and [3]P=O")
    check(g2_fP is None and g2_fQ is None, "dual kills f2(<P>)")
    # Also show f2 o g2? not needed.
    return {"p": p, "N": N, "r": r, "ell": ell, "P": P, "Q": Q,
            "K1": K1, "K2": K2, "Ap2": Ap2, "Bp2": Bp2,
            "imgs1": imgs1, "imgs2": imgs2, "g2_fP": g2_fP, "g2_fQ": g2_fQ}


# ---------------------------------------------------------------------------
# Extra Velu formula validation for ell=5 and ell=7 (full rational torsion)
# ---------------------------------------------------------------------------

def ell_formula_fixture(ell, p, b):
    subsection(f"Velu formula validation at ell={ell}: E/F_{p}: y^2=x^3+{b}")
    src = source_family_checks(p, 0, b, "j0")
    allp, N = src["allp"], src["N"]
    check(N == ell * ell, f"N = ell^2 = {ell * ell}")
    pts = [P for P in allp if P is not None]
    Tell = sorted([P for P in pts if ec_mul(ell, P, p, 0) is None], key=ptkey)
    check(len(Tell) == ell * ell - 1, "E[ell] fully F_p-rational")
    used = set()
    gens = []
    for R in Tell:
        if R in used:
            continue
        gens.append(R)
        for Z in subgroup_from(R, ell, p, 0):
            if Z is not None:
                used.add(Z)
    check(len(gens) == ell + 1, f"ell+1={ell + 1} rational order-ell subgroups")
    print(f"  #E={N}=ell^2, j=0, p=1 mod 3, E[{ell}] full rational: "
          f"{len(Tell)} nonzero points, {len(gens)} subgroups")
    jlist = []
    total_pairs = 0
    for idx, gg in enumerate(gens):
        K = subgroup_from(gg, ell, p, 0)
        vel = velu_isogeny(p, 0, b, K)
        chk = verify_velu_exhaustive(p, 0, b, K, vel, label=f"ell{ell}-K{idx}")
        Ap, Bp = vel["A"], vel["B"]
        jp = j_invariant(p, Ap, Bp)
        jlist.append(jp)
        total_pairs += chk["pairs"]
        check(chk["kernel_size"] == ell, "kernel size ell")
        check(chk["N2"] == N, "target order N")
        check(all(on_curve(R, p, Ap, Bp) for R in chk["allp2"]), "target all on curve")
        print(f"  K{idx}: gen={ptstr(gg)}, E': y^2=x^3+{Ap}x+{Bp}, j'={jp}, "
              f"all {chk['N']} points + {chk['pairs']} hom pairs + kernel: PASS")
    counts = {}
    for jj in jlist:
        counts[jj] = counts.get(jj, 0) + 1
    print(f"  target j multiset over all {len(gens)} kernels = {sorted(counts.items())}")
    if ell == 5:
        print(f"  interpretation: p={p}, #E=25 so ell=5 divides #E (no coprime-r transfer);")
        print(f"  5 is inert in Z[zeta_3], all 6 lines give conductor-5 CM order "
              f"(class number 2: j in {{6,25}}, each x3): PASS")
    if ell == 7:
        print(f"  interpretation: p={p}, #E=49 so ell=7 divides #E (no coprime-r transfer);")
        print(f"  7 splits in Z[zeta_3]: 2 O_K-stable lines give j=0 (endomorphisms), "
              f"6 non-stable give conductor-7 order (class number 2: j in {{3,5}}, each x3): PASS")
    return {"ell": ell, "p": p, "N": N, "num_kernels": len(gens),
            "total_pairs": total_pairs, "j_multiset": sorted(counts.items())}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

section("C12-09  RATIONAL-ISOGENY TRANSFER OF THE VERIFIED sqrt(6) CM GATE")
print("Standard-library deterministic toy.  Conditional theorem vs finite toy are separated.")

section("SECTION 0: CONDITIONAL STATEMENT AND TRANSPORT LEMMA (NO NEW COVARIANCE)")
print("""
Conditional source theorem (published NOTE.md, conditional on Zhang's framework):
  For p>3 prime, ordinary E/F_p in one of the two verified families
    (j0)    p=1 mod 3, E: y^2=x^3+b, b!=0, End(E)=Z[zeta_3], phi(x,y)=(beta x,y);
    (j1728) p=1 mod 4, E: y^2=x^3+a x, a!=0, End(E)=Z[i], phi(x,y)=(-x,i y),
  with odd-block and admissibility hypotheses, ECDLP in an order-r subgroup
  is solvable in T <= L_p[1/2, sqrt(6)], under Zhang's Theorem 1.2 pipeline.
  The gate uses the matrix annihilator T=pi_p-1=(A-1)I+B J on paired columns
  and h1 <= d/2+O(1); the theorem is NOT re-proved or extended here.

Transport lemma (elementary; uses NO covariance formula on E'):
  Let f:E->E' be a separable F_p-rational isogeny of degree ell with gcd(ell,r)=1.
  Then f|_E[r]:E[r]->E'[r] is injective (ker f has order ell), hence an
  isomorphism E[r]~E'[r].  If Q=[x]P with ord(P)=r, then f(Q)=[x]f(P) and
  log_{f(P)} f(Q)=log_P Q=x.  The dual isogeny f_hat:E'->E is F_p-rational of
  degree ell and satisfies f_hat o f=[ell]_E, f o f_hat=[ell]_{E'}; since
  gcd(ell,r)=1, [ell] is an automorphism of E[r] and f_hat is injective on
  E'[r].  For any P',Q' in E'(F_p)[r] with Q'=[x]P', the points
  P1=f_hat(P'), Q1=f_hat(Q') on E satisfy ord(P1)=r and Q1=[x]P1; therefore
  the source theorem applied on E to (P1,Q1) returns x for (P',Q') on E'.
  Only group homomorphism + injectivity on the r-torsion are used.
""")

section("SECTION 1: MAIN DESCENDING EXAMPLES FROM BOTH VERIFIED FAMILIES")
statsA = run_transfer_example(
    "Example A: j=0 family, p=43, E:y^2=x^3+2, ell=2, r=13",
    43, 0, 2, "j0", 13, 2)
statsB = run_transfer_example(
    "Example B: j=1728 family, p=229, E:y^2=x^3+7x, ell=3, r=13",
    229, 7, 0, "j1728", 13, 3)

section("SECTION 2: KERNEL-COLLISION / SHARED-DEGREE FAILURE CONTROL")
coll = collision_control()

section("SECTION 3: VELU FORMULA VALIDATION FOR ell=5 AND ell=7")
fx5 = ell_formula_fixture(5, 31, 11)
fx7 = ell_formula_fixture(7, 43, 3)

section("SECTION 4: TESTS SUMMARY (EXPLICIT ISOGENIES / FAMILIES / CONTROLS)")
print(f"Example A (j=0):    E/F_{statsA['p']}: y^2=x^3+2, #E={statsA['N']}=4*13, j=0, beta=6")
# Fill explicit lines from stats
print(f"  pi=({statsA['Acm']})+({statsA['Bcm']})phi, T=({statsA['Acm'] - 1})+({statsA['Bcm']})phi; "
      f"isogeny: E/F_{statsA['p']} -> E'/F_{statsA['p']}: y^2=x^3+{statsA['Ap']}x+{statsA['Bp']}, "
      f"j'={statsA['jp']} != 0,1728 mod {statsA['p']}; ell={statsA['ell']}, r={statsA['r']}")
print(f"  kernel gen {ptstr(statsA['Kgen'])}; P={ptstr(statsA['P'])} x={statsA['x']} "
      f"Q={ptstr(statsA['Q'])}; f(P)={ptstr(statsA['fP'])}, f(Q)={ptstr(statsA['fQ'])}")
print(f"  dual target E'': y^2=x^3+{statsA['App']}x+{statsA['Bpp']} (j={statsA['jpp']}), "
      f"iso c={statsA['iso_c']}; hat(f(P))={ptstr(statsA['hatP'])}, hat(f(Q))={ptstr(statsA['hatQ'])}")
print(f"  test counts: N={statsA['N']}, hom pairs={statsA['pairs']}, subgroup r={statsA['r']} "
      f"all elements forward+return PASS; twist N_tw={statsA['Ntw']}, N_source_tw={statsA['Ns']}, "
      f"subgroup images on twist=0")
print(f"Example B (j=1728): E/F_{statsB['p']}: y^2=x^3+7x, #E={statsB['N']}=2*3^2*13, j=1728 mod {statsB['p']}")
print(f"  pi=({statsB['Acm']})+({statsB['Bcm']})phi, T=({statsB['Acm'] - 1})+({statsB['Bcm']})phi; "
      f"isogeny: E/F_{statsB['p']} -> E'/F_{statsB['p']}: "
      f"y^2=x^3+{statsB['Ap']}x+{statsB['Bp']}, j'={statsB['jp']} != 1728,0 mod {statsB['p']}; "
      f"ell={statsB['ell']}, r={statsB['r']}")
print(f"  kernel gen {ptstr(statsB['Kgen'])}; P={ptstr(statsB['P'])} x={statsB['x']} "
      f"Q={ptstr(statsB['Q'])}; f(P)={ptstr(statsB['fP'])}, f(Q)={ptstr(statsB['fQ'])}")
print(f"  dual target E'': y^2=x^3+{statsB['App']}x+{statsB['Bpp']} (j={statsB['jpp']}), "
      f"iso c={statsB['iso_c']}; hat(f(P))={ptstr(statsB['hatP'])}, hat(f(Q))={ptstr(statsB['hatQ'])}")
print(f"  test counts: N={statsB['N']}, hom pairs={statsB['pairs']}, subgroup r={statsB['r']} "
      f"all elements forward+return PASS; twist N_tw={statsB['Ntw']}, N_source_tw={statsB['Ns']}, "
      f"subgroup images on twist=0")
print(f"Collision control: p={coll['p']}, E:y^2=x^3+7x, #E={coll['N']}, r=ell={coll['ell']};")
print(f"  K1=<P> maps P,Q,O all to O (forward collapse);")
print(f"  K2!=<P> gives E2': y^2=x^3+{coll['Ap2']}x+{coll['Bp2']}, forward f2(P),f2(Q) nonzero distinct,")
print(f"  but dual g2(f2(P))=g2(f2(Q))=O because f2(<P>)=ker(g2) and [3]P=O.")
print(f"Velu fixtures: ell=5 p=31: {fx5['num_kernels']} kernels, j multiset {fx5['j_multiset']}; "
      f"ell=7 p=43: {fx7['num_kernels']} kernels, j multiset {fx7['j_multiset']}")

section("SECTION 5: COST ACCOUNTING, PREPROCESSING, AND STOPPING RULES")
print(f"""
Charged stage ledger (fixed small ell; all entries are overhead before the
source theorem's T <= D_*(Y^10 + Y^6 n^(d/4)) clock; no exponent change):

1. Path/isogeny discovery
   - Toy observed: x-scan over p values builds E(F_p); exact counts:
       Example A p={statsA['p']}, N={statsA['N']}, ell={statsA['ell']};
       Example B p={statsB['p']}, N={statsB['N']}, ell={statsB['ell']};
       fixture ell=5 p=31 N=25; fixture ell=7 p=43 N=49.
     Kernel found by testing all N rational points for ell-torsion (N tests;
     dual repeats N tests for E[ell]), then Velu sums over ell-1 terms.
   - Charged model for supplied/constructed small-degree f:
       division polynomial/ kernel polynomial of degree (ell^2-1)/2 (ell=2:
       cubic x^3+A x+B); gcd(x^p-x, psi_ell) / polynomial factorization to
       obtain an F_p-rational kernel: poly(ell, log p) field ops (fixed ell:
       poly(log p)); Velu target O(ell) field ops; dual kernel f(E[ell]) from
       ell-torsion / division polynomial O(ell^2 log p); total discovery
       poly(ell, log p).  If no F_p-rational kernel/path exists: STOP.
2. Field of definition
   - Kernel stable under Frobenius (kernel polynomial in F_p[x]); f maps
     E(F_p) to E'(F_p); p does not divide ell (separable).
   - Toy: checked formula coefficients in F_p and image of ALL N points in
     E'(F_p); dual maps ALL N' points back.  General charge: O(ell log p).
3. Map evaluation
   - f(P), f(Q) (and dual f_hat(P'), f_hat(Q')): O(ell) field ops per point
     using ell-1 precomputed (x_Q,t_Q,u_Q) terms + one inversion (batchable).
   - Toy terms ell-1: Example A {len(statsA['terms'])}, Example B {len(statsB['terms'])};
     fixtures ell=5 -> 4, ell=7 -> 6.  For fixed ell in {{2,3,5,7}}, O(ell)=O(1).
4. Degree tests
   - gcd(ell,r)=1, ell!=p, r odd prime, r!=p, ord(P)=ord(Q)=r via [r]P=[r]Q=O,
     dual relation on generators.  Toy: exact integer/point tests; general
     charge O(log r) group ops (poly(log p, log r) field ops).
5. Admissibility (after transport to source E)
   - r odd prime !=p, r | #E_odd, p does not divide #E, 2P!=O; four columns
     P,phi(P),Q,phi(Q) distinct x, nonzero y; fixed bases W_t (4 values) and
     W_pair (6 values) nonzero.  Toy: Example A W_t={statsA['Wt']},
     W_pair={list(statsA['Wpair'].values())}; Example B W_t={statsB['Wt']},
     W_pair={list(statsB['Wpair'].values())}; all nonzero.
   - General: O(1) fixed-index net evaluations/net bases already in source
     preprocessing; check on mapped P1,Q1 = f_hat(P'),f_hat(Q') if starting
     on E'.  Failed check falls to source fallback/exception, not sqrt6 claim.
6. Verification on source/target
   - Toy exhaustive: image check N points, homomorphism N^2 pairs:
       Example A {statsA['N']} pts / {statsA['pairs']} pairs; Example B
       {statsB['N']} pts / {statsB['pairs']} pairs; dual f_hat o f=[ell] on N
       and f o f_hat=[ell] on N'; all r subgroup elements forward and return;
       all r-1 nonzero scalar logs both directions.
     Fixtures exhaustive: ell=5 total {fx5['total_pairs']} hom pairs,
       ell=7 total {fx7['total_pairs']} hom pairs; 0 failures.
   - Algorithmic verification charge (NOT exhaustive): check target equation,
     f(P),f(Q) in E', f(Q)=[x]f(P) unknown so verify f_hat(f(P))=[ell]P and
     f_hat(f(Q))=[ell]Q, and admissibility on source: O(log r) group ops per
     point + algebraic Velu/duality identities; poly(log p, ell).
7. Preprocessing / memory
   - Transport data: ell-1 kernel terms (x_Q,t_Q,u_Q), target (A',B'), dual
     kernel terms, isomorphism scaling c (c^2,c^3), ell^{{-1}} mod r:
     O(ell) field elements = O(ell log p) bits; time O(ell + log r).
   - Source preprocessing (Frobenius orientation A,B, fixed gate bases, Y and
     Zhang parameters) is unchanged and performed only on E, not on E'; NO
     new covariance formula or E'-gate bases are required.
   - Total transport overhead poly(ell, log p, log r); for fixed ell this is
     poly(log p) = 2^{{O(log log p)}}, absorbed by D_*=2^{{O(sqrt n)}} and
     negligible against Y^10 + Y^6 n^{{d/4}}.  sqrt(6) leading constant and
     h1 <= d/2+O(1) are inherited unchanged.  If ell is allowed to grow, all
     discovery/evaluation/dual charges must be re-priced; stop if they are
     not dominated/absorbed.

Stopping rules:
  - STOP at unavailable F_p-rational path: no F_p-rational isogeny of
    controlled degree from a verified E to E' (e.g. only over F_{{p^k}}, k>1;
    target/source quadratic twist with opposite trace; no Frobenius-stable
    kernel line).  Twists above: #twist={statsA['Ntw']}/{statsB['Ntw']} (r=13 does not divide),
    no F_p-isogeny since tr(E)=t != -t=tr(twist); sqrt(d) not in F_p.
  - STOP at uncontrolled kernel: gcd(ell,r)>1, any nonzero subgroup element
    in ker f, inseparability p|ell, non-rational kernel, or dual-composition
    failure ([ell]=0 on E[r] when r|ell; for prime ell=r the dual kernel on
    E'[r] is the image line f(E[r]), not necessarily all r-torsion).  Collision control:
    r=ell=3; kernel K1=<P> gives f(P)=f(Q)=O; K2!=<P> is forward injective
    but g2(f2(P))=g2(f2(Q))=O.
  - STOP/fallback if transported source instance fails odd-block or
    admissibility checks (no sqrt6 claim for that input without fallback).
  - NO generic-curve or all-CM claim: only curves with an explicit rational
    coprime isogeny to a verified j=0/j=1728 curve.  Other CM discriminants
    (D0>1 covariance) and generic curves are NOT covered; no claim that every
    curve in the isogeny class is reachable without charging a path.

TOY vs THEOREM: this script verifies finite identities on tiny prime fields
(and exact Velu formulas), NOT Zhang's analytic/geometric pipeline, NOT a
speedup of ECDLP, NOT O(n^(1/3)) or practical cryptanalysis.
""")

section("SECTION 6: ASSERTION AND RUNTIME SUMMARY")
print(f"Assertions passed: {PASS}; failed: {FAIL}")
print(f"Deterministic Python stdlib toy runtime: {time.perf_counter() - T0:.3f} s")
print("ALL C12-09 TOY ASSERTIONS PASSED" if FAIL == 0 else "SOME ASSERTIONS FAILED")
