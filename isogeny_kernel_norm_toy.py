#!/usr/bin/env python3
"""Tiny exact toy for rational small-degree isogenies with non-rational kernels.

Scope: ordinary prime-order curves over F_p.  No existing files are modified.
Deterministic; stdlib + sympy.  Runtime target < 60 s.

Checks:
  1. Existence/counts and kernel field degrees from X^2 - tX + p mod ell.
  2. T101 ell=5: psi_5 factors into six quadratics over F_p, only two are
     rational cyclic 5-isogeny kernels (x-degree 2, point degree 4).
  3. Exact kernel-coset norm identity
        prod_{T in H} (x(P+T)-alpha) = psi_H(alpha)^2 (phi_x(x(P))-phi_x(alpha))
     for both 5-isogenies.
  4. phi is an isomorphism of rational point groups (scalar index preserved),
     kernel x-values are disjoint from the rational orbit, every kernel coset
     contains at most one rational x-root.
  5. Transport identity for an interval block: the full H-coset norm product
     at x(Q) is psi_H(x(Q))^(2L) times the transported interval product on E'.
  6. J0_67 ell=3 control: rational kernel x=0 on the twist, point degree 2;
     x=0 is not an x-coordinate of a rational point.
"""
import time
import warnings
import sympy as sp

warnings.filterwarnings("ignore")

T0 = time.perf_counter()


def ec_add(P, Q, a, p):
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
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul(k, P, a, p):
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def legendre(v, p):
    v %= p
    if v == 0:
        return 0
    return 1 if pow(v, (p - 1) // 2, p) == 1 else -1


class Fp2:
    """F_p[sqrt(d)], d a fixed nonsquare."""

    def __init__(self, p, d):
        self.p = p
        self.d = d

    def add(self, u, v):
        p = self.p
        return ((u[0] + v[0]) % p, (u[1] + v[1]) % p)

    def sub(self, u, v):
        p = self.p
        return ((u[0] - v[0]) % p, (u[1] - v[1]) % p)

    def mul(self, u, v):
        p, d = self.p, self.d
        return ((u[0] * v[0] + d * u[1] * v[1]) % p,
                (u[0] * v[1] + u[1] * v[0]) % p)

    def smul(self, k, u):
        p = self.p
        return ((k * u[0]) % p, (k * u[1]) % p)

    def inv(self, u):
        p, d = self.p, self.d
        den = pow((u[0] * u[0] - d * u[1] * u[1]) % p, -1, p)
        return ((u[0] * den) % p, (-u[1] * den) % p)

    def sqrt(self, u):
        p = self.p
        for i in range(p):
            for j in range(p):
                if self.mul((i, j), (i, j)) == u:
                    return (i, j)
        return None


def order_mod(lam, mod):
    x = 1
    for k in range(1, mod + 2):
        x = x * lam % mod
        if x == 1:
            return k
    raise RuntimeError("order_mod failed")


def x_order_mod(lam, mod):
    x = 1
    for k in range(1, mod + 2):
        x = x * lam % mod
        if x in (1, mod - 1):
            return k
    raise RuntimeError("x_order_mod failed")


print("=" * 78)
print("ISOGENY KERNEL NORM TOY (ordinary prime-order curves, exact mod p)")
print("=" * 78)

# ---------------------------------------------------------------------------
# 1. Existence/counts/degrees from the Frobenius characteristic polynomial
# ---------------------------------------------------------------------------
print("\n[1] Rational small-prime isogeny data from f(X)=X^2-tX+p mod ell")
FIX = [("T101", 101, -5), ("T211", 211, -15),
       ("T1009", 1009, -3), ("J0_67", 67, -11)]
for name, p, t in FIX:
    n = p + 1 - t
    assert sp.isprime(p) and sp.isprime(n)
    print(f"  {name}: p={p} t={t} n={n} D=t^2-4p={t*t-4*p}")
    for ell in [2, 3, 5, 7, 11, 13, 17, 19]:
        if ell == p or n % ell == 0:
            continue
        roots = [r for r in range(ell) if (r * r - t * r + p) % ell == 0]
        if len(roots) == 2:
            info = []
            for r in roots:
                dP = order_mod(r, ell)
                dX = x_order_mod(r, ell)
                info.append(f"lam={r}(dP={dP},dX={dX})")
            print(f"    ell={ell:2d}: split distinct, count(ell)=2, "
                  + ", ".join(info))
        elif len(roots) == 1:
            r = roots[0]
            dP = order_mod(r, ell)
            dX = x_order_mod(r, ell)
            print(f"    ell={ell:2d}: double root lam={r}(dP={dP},dX={dX}); "
                  "1 if pi non-scalar, ell+1 if pi scalar (conductor stratum)")
        else:
            print(f"    ell={ell:2d}: irreducible, count(ell)=0 "
                  "(but scalar kernel E[ell] gives 1 rational isogeny of degree ell^2)")

# Local counts for composite M on T101 (ell=2 inert, ell=5 split)
print("  T101 composite-M rational subgroup-scheme counts (CRT local product):")
for M, desc in [(4, "ell=2,e=2 inert -> E[2]=ker[2]"),
                (5, "ell=5,e=1 split -> 2 eigenlines"),
                (8, "ell=2,e=3 inert -> none"),
                (19, "ell=19,e=1 split -> 2 eigenlines"),
                (20, "M=4*5 -> 1*2"),
                (25, "ell=5,e=2 split -> 3: two cyclic + ker[5]")]:
    # local counts via the stated classification for ell=2 inert, ell=5 split
    def local(M):
        out = 1
        for ell in sp.factorint(M):
            e = int(sp.factorint(M)[ell])
            if ell == 2:  # inert: 1 iff e even
                c = 1 if e % 2 == 0 else 0
            elif ell == 5:  # split: e+1
                c = e + 1
            elif ell == 19:
                c = 2 if e == 1 else None
            else:
                raise ValueError
            out *= c
        return out
    print(f"    M={M:2d}: N(M)={local(M)} ({desc})")

# ---------------------------------------------------------------------------
# 2. T101 ell=5 explicit kernels and norm identity
# ---------------------------------------------------------------------------
p, a, b, n, G = 101, 59, 6, 107, (78, 4)
assert b == 6 and (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
assert ec_mul(n, G, a, p) is None
orbit = [None] + [ec_mul(k, G, a, p) for k in range(1, n)]
assert len({P[0] for P in orbit[1:]}) == (n - 1) // 2
print("\n[2] T101: p=101 a=59 b=6 n=107, G=(78,4); all 106 nonzero orbit points ok")

xs = sp.Symbol("x")
fx = xs ** 3 + a * xs + b
psi3 = 3 * xs ** 4 + 6 * a * xs ** 2 + 12 * b * xs - a ** 2
psi4y = (xs ** 6 + 5 * a * xs ** 4 + 20 * b * xs ** 3
         - 5 * a ** 2 * xs ** 2 - 4 * a * b * xs - 8 * b ** 2 - a ** 3)
psi5 = sp.expand(32 * fx ** 2 * psi4y - psi3 ** 3)
fac = sp.factor_list(psi5, modulus=p)[1]
quads = []
for f, mult in fac:
    Q = sp.Poly(f, xs, modulus=p)
    assert Q.degree() == 2 and mult == 1
    quads.append((int(Q.nth(1)) % p, int(Q.nth(0)) % p))
print(f"  psi_5 degree=12; irreducible factors over F_101: {len(quads)} quadratics "
      + str(quads))

d = 2
assert legendre(d, p) == -1
F = Fp2(p, d)


def q_roots(c1, c0):
    disc = (c1 * c1 - 4 * c0) % p
    sq = F.sqrt((disc, 0))
    inv2 = pow(2, -1, p)
    base = F.smul((-c1) % p, (inv2, 0))
    half = F.mul(sq, (inv2, 0))
    return [F.add(base, half), F.sub(base, half)]


def x_double_f2(r):
    x2 = F.mul(r, r)
    x3 = F.mul(x2, r)
    fr = F.add(F.add(x3, F.smul(a, r)), (b, 0))
    gx = F.add(F.smul(3, x2), (a, 0))
    return F.sub(F.mul(F.mul(gx, gx), F.inv(F.smul(4, fr))), F.smul(2, r))


kernels = []
for c1, c0 in quads:
    r1, r2 = q_roots(c1, c0)
    d1, d2 = x_double_f2(r1), x_double_f2(r2)
    subgroup = ((d1 == r2 and d2 == r1) or (d1 == r1 and d2 == r2)) and r1 != r2
    irreduc = legendre((c1 * c1 - 4 * c0) % p, p) == -1
    print(f"    quad x^2+{c1}x+{c0}: irreducible={irreduc} "
          f"roots_in_Fp2={not irreduc} subgroup_closure={subgroup}")
    if subgroup:
        kernels.append((c1, c0, r1, r2))
assert len(kernels) == 2
print(f"  rational cyclic 5-isogeny kernels identified: {len(kernels)} (matches count)")

# Velu data and functions for the two kernels
def velu_data(c1, c0, roots):
    sumt = (0, 0)
    sumw = (0, 0)
    for r in roots:
        x2 = F.mul(r, r)
        x3 = F.mul(x2, r)
        fr = F.add(F.add(x3, F.smul(a, r)), (b, 0))
        tr = F.add(F.smul(3, x2), (a, 0))
        ur = F.smul(2, fr)
        wr = F.add(ur, F.mul(r, tr))
        sumt = F.add(sumt, tr)
        sumw = F.add(sumw, wr)
    assert sumt[1] == 0 and sumw[1] == 0
    ap = (a - 10 * sumt[0]) % p
    bp = (b - 14 * sumw[0]) % p

    def phi_eval(P, roots=roots, ap=ap, bp=bp):
        if P is None:
            return None
        x0, y0 = P
        X0 = (x0, 0)
        X = X0
        dX = (1, 0)
        for r in roots:
            dx = F.sub(X0, r)
            dinv = F.inv(dx)
            x2 = F.mul(r, r)
            x3 = F.mul(x2, r)
            fr = F.add(F.add(x3, F.smul(a, r)), (b, 0))
            tr = F.add(F.smul(3, x2), (a, 0))
            ur = F.smul(2, fr)
            term = F.add(F.mul(F.smul(2, tr), dinv),
                         F.mul(F.smul(2, ur), F.mul(dinv, dinv)))
            X = F.add(X, term)
            dterm = F.add(F.mul(F.smul(-2, tr), F.mul(dinv, dinv)),
                          F.mul(F.smul(-4, ur), F.mul(dinv, F.mul(dinv, dinv))))
            dX = F.add(dX, dterm)
        assert X[1] == 0 and dX[1] == 0
        return (X[0], y0 * dX[0] % p)

    return ap, bp, phi_eval


def qval(c1, c0, X):
    return (X * X + c1 * X + c0) % p


def S3_f2(X, Y, Z):
    F0 = F.mul(F.sub(X, Y), F.sub(X, Y))
    XY = F.mul(X, Y)
    t1 = F.mul(F.add(X, Y), F.add(XY, (a, 0)))
    F1 = F.smul(-2, F.add(t1, (2 * b % p, 0)))
    t2 = F.sub(XY, (a, 0))
    F2 = F.sub(F.mul(t2, t2), F.smul(4 * b % p, F.add(X, Y)))
    return F.add(F.add(F.mul(F0, F.mul(Z, Z)), F.mul(F1, Z)), F2)


pairs = [(5, 7), (10, 23), (42, 77), (88, 3), (17, 64), (29, 91)]
for idx, (c1, c0, r1, r2) in enumerate(kernels):
    ap, bp, phi = velu_data(c1, c0, [r1, r2])
    print(f"\n[3] Kernel #{idx+1} x^2+{c1}x+{c0}: curve'(a,b)=({ap},{bp})")

    # kernel x polynomial irreducible, orbit disjoint
    assert legendre((c1 * c1 - 4 * c0) % p, p) == -1
    assert all(qval(c1, c0, P[0]) != 0 for P in orbit[1:])
    print("    q irreducible over F_p; q(x(iG)) != 0 for all i=1..106: 106/106")

    # x-only Velu evaluation independent of y
    def phi_x_val(c1_, c0_, roots_, X_):
        X0 = (X_ % p, 0)
        Xv = X0
        for r in roots_:
            dx = F.sub(X0, r)
            dinv = F.inv(dx)
            x2 = F.mul(r, r)
            x3 = F.mul(x2, r)
            fr = F.add(F.add(x3, F.smul(a, r)), (b, 0))
            tr = F.add(F.smul(3, x2), (a, 0))
            ur = F.smul(2, fr)
            term = F.add(F.mul(F.smul(2, tr), dinv),
                         F.mul(F.smul(2, ur), F.mul(dinv, dinv)))
            Xv = F.add(Xv, term)
        assert Xv[1] == 0
        return Xv[0]

    matches = 0
    for X, alpha in pairs:
        if qval(c1, c0, X) == 0 or qval(c1, c0, alpha) == 0:
            continue
        prod = (X - alpha) % p
        num = (1, 0)
        den = (1, 0)
        for r in (r1, r2):
            s = S3_f2((X, 0), r, (alpha, 0))
            num = F.mul(num, s)
            dr = F.sub((X, 0), r)
            den = F.mul(den, F.mul(dr, dr))
        assert num[1] == 0 and den[1] == 0
        qX = qval(c1, c0, X)
        assert den[0] == qX * qX % p
        lhs = prod * num[0] * pow(den[0], -1, p) % p
        rhs = (qval(c1, c0, alpha) ** 2
               * (phi_x_val(c1, c0, [r1, r2], X)
                  - phi_x_val(c1, c0, [r1, r2], alpha))) % p
        assert lhs == rhs
        matches += 1
    print(f"    norm identity prod_T(x(P+T)-alpha)=q(alpha)^2(phi_x(xP)-phi_x(alpha)): "
          f"{matches}/{len(pairs)} exact matches")

    # group isomorphism / scalar index preservation
    Gp = phi(G)
    assert Gp is not None and ec_mul(n, Gp, ap, p) is None
    Q = ec_mul(37, G, a, p)
    assert phi(Q) == ec_mul(37, Gp, ap, p)
    checks = 0
    for k in [2, 3, 5, 17, 64, 106]:
        assert phi(ec_mul(k, G, a, p)) == ec_mul(k, Gp, ap, p)
        checks += 1
    print(f"    phi(G)!=O, order(phi(G))=n; phi(kG)=k*phi(G): {checks}/{checks}; "
          "phi(37G)=37phi(G)")

    # every coset has at most one rational x root; N_i(x_k) zero count
    zero_counts = []
    for i in range(1, 6):
        xi = orbit[i][0]
        cnt = 0
        for k in range(1, n):
            xk = orbit[k][0]
            Ni = qval(c1, c0, xk) ** 2 * ((phi_x_val(c1, c0, [r1, r2], xi)
                                           - phi_x_val(c1, c0, [r1, r2], xk)) % p) % p
            if Ni == 0:
                cnt += 1
        zero_counts.append(cnt)
    print(f"    coset norm polynomial N_i(alpha) rational orbit zeros i=1..5: "
          f"{zero_counts} (expected [2,2,2,2,2] at k=+/-i)")

    # block transport identity and zero-set
    block = list(range(1, 6))
    xblockp = [phi_x_val(c1, c0, [r1, r2], orbit[i][0]) for i in block]
    mism = 0
    zero_mism = 0
    zero_cnt = 0
    expected_zeros = set(block) | {(n - i) % n for i in block}
    for k in range(1, n):
        xk = orbit[k][0]
        xkp = phi_x_val(c1, c0, [r1, r2], xk)
        lhs_prod = 1
        for i in block:
            xi = orbit[i][0]
            Ni = qval(c1, c0, xk) ** 2 * ((phi_x_val(c1, c0, [r1, r2], xi)
                                           - phi_x_val(c1, c0, [r1, r2], xk)) % p) % p
            lhs_prod = lhs_prod * Ni % p
        rhs = pow(qval(c1, c0, xk), 10, p)
        for i in range(5):
            rhs = rhs * (xblockp[i] - xkp) % p
        if lhs_prod != rhs:
            mism += 1
        if (lhs_prod == 0) != (k in expected_zeros):
            zero_mism += 1
        if lhs_prod == 0:
            zero_cnt += 1
    print(f"    block I=1..5 transport prod_i N_i(x_k)=q(x_k)^(10)*prod_i(x(iG')-x(kG')): "
          f"mismatches={mism}/106; zero-set mismatches={zero_mism}; zeros={zero_cnt}")
    # interval product zero set on original curve for comparison
    orig_zero_mism = 0
    orig_zero = 0
    for k in range(1, n):
        xk = orbit[k][0]
        prod = 1
        for i in block:
            prod = prod * (orbit[i][0] - xk) % p
        if prod == 0:
            orig_zero += 1
        if (prod == 0) != (k in expected_zeros):
            orig_zero_mism += 1
    print(f"    original interval product zero-set mismatches={orig_zero_mism}; "
          f"zeros={orig_zero}")

# ---------------------------------------------------------------------------
# 4. J0_67 ell=3 twist rational-x control
# ---------------------------------------------------------------------------
print("\n[4] J0_67 twist rational-x control: p=67, E:y^2=x^3+7, n=79")
p67, a67, b67, n67, G67 = 67, 0, 7, 79, (2, 22)
assert ec_mul(n67, G67, a67, p67) is None
psi3_67 = sp.expand(3 * xs ** 4 + 6 * a67 * xs ** 2 + 12 * b67 * xs - a67 ** 2)
fac3 = sp.factor_list(psi3_67, modulus=p67)[1]
degs = sorted([(sp.Poly(f, xs, modulus=p67).degree(), int(m)) for f, m in fac3])
assert degs == [(1, 1), (3, 1)], degs
# linear factor is x (root 0)
lin = [f for f, m in fac3 if sp.Poly(f, xs, modulus=p67).degree() == 1][0]
root0 = int(sp.solve(lin, xs)[0]) % p67
assert root0 == 0
assert legendre((0 ** 3 + a67 * 0 + b67) % p67, p67) == -1
orb67 = [None] + [ec_mul(k, G67, a67, p67) for k in range(1, n67)]
assert all(P[0] != 0 for P in orb67[1:])
print(f"    psi_3 factor degrees={degs}; linear kernel x={root0} rational in x,")
print(f"    f(x=0)=7 Legendre={legendre(7, p67)} -> kernel points in F_{{p^2}}\\E(F_p); "
      "point degree 2, x-degree 1")
print(f"    x=0 in rational orbit X_E? {any(P[0] == 0 for P in orb67[1:])} "
      "(0 orbit x-hits; disjoint from X_E)")


print(f"\nRuntime internal: {time.perf_counter() - T0:.3f} s")
