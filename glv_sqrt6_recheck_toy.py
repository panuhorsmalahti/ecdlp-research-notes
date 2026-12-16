#!/usr/bin/env python3
"""
Fresh recheck of GLV/CM routes for Zhang's L[1/2] ECDLP cost.

Part 1: exact parameter/cost checks (sqrt12 baseline; naive halving failure;
        sqrt6 from a genuine CM endomorphism chain with h1 <= d/2).
Part 2: finite-field toy checks of the algebraic ingredients on j=0 curves:
        - confluent elliptic-net values (nets.tex (3.2)/(3.4));
        - W_{Jv} = M_J(v) W_v for paired columns (P, phi(P), ...);
        - generalized Ward gate with a matrix annihilator T = pi_p - 1,
          built from odd scalar I and J=multiplication-by-phi steps;
        - support: Omega_CM(v) != 0 iff R_v = O.

Standard library only.  No existing files are modified.
"""

import math

# ----------------------------------------------------------------------
# Part 1. Exact cost/parameter arithmetic
# ----------------------------------------------------------------------

def ceil_sqrt_ratio(num, den):
    """ceil(sqrt(num/den)) exactly."""
    # find smallest k with k^2 * den >= num
    k = math.isqrt((num + den - 1) // den)
    while k * k * den < num:
        k += 1
    while k > 0 and (k - 1) * (k - 1) * den >= num:
        k -= 1
    return k

def zhang_params(n, c=12):
    L = math.ceil(math.log2(n))
    a = math.ceil(math.sqrt(n))
    d = ceil_sqrt_ratio(c * n, L)
    g = (a + d - 1) // d
    Ar_exp = (n + 2 * a - 1) // (2 * a)
    # logs only; A_rad^2 is an exact power of two
    logB = math.log2(1.0 + 2.0 ** (-2 * Ar_exp)) + 2 * Ar_exp
    logY = g * logB
    X = math.sqrt(n * L)
    return dict(n=n, L=L, a=a, d=d, g=g, Ar_exp=Ar_exp,
                logB=logB, logY=logY, X=X)

def show_cost_tables():
    print("=" * 70)
    print("PART 1: EXACT PARAMETER / COST ARITHMETIC")
    print("=" * 70)
    print("Continuous optimization:")
    print("  baseline  max(10/a, 6/a + a/2): min = sqrt(12) =",
          f"{math.sqrt(12):.12f}", "at alpha =", f"{math.sqrt(12):.12f}")
    print("  improved  max(10/a, 6/a + a/4): min = sqrt(6)  =",
          f"{math.sqrt(6):.12f}", "at alpha =", f"{math.sqrt(24):.12f}")
    print("  outer at improved optimum: 10/sqrt(24) =",
          f"{10/math.sqrt(24):.12f}", "< sqrt(6)")
    print()
    print("Literal Zhang(4.1) parameters (n is the scalar/field bit bound,")
    print("not the log2(n) in the interval exponent):")
    print(f"{'n':>7} {'L':>3} {'a':>5} {'d12':>5} {'g':>3} {'logY':>10} "
          f"{'10logY':>10} {'local_d':>10} {'T_b':>10} "
          f"{'d24':>5} {'local_i':>10} {'T_i':>10}")
    for n in (256, 259, 4099, 16384):
        b = zhang_params(n, 12)
        m = zhang_params(n, 24)
        # baseline T bound exponent (ignoring D*): max(10 logY, 6 logY + (d/2) log n)
        local_b = 6 * b['logY'] + (b['d'] / 2.0) * b['L']
        Tb = max(10 * b['logY'], local_b)
        # improved: interval count <= d/2, so d/2 intervals each log_2(2L)=O(X);
        # after discarding the o(X) loglog factor the n-power is n^{d/4};
        # displayed normalized local term is 6 logY + (d/4) log2 n.
        local_i = 6 * m['logY'] + (m['d'] / 4.0) * m['L']
        Ti = max(10 * m['logY'], local_i)
        print(f"{n:7d} {b['L']:3d} {b['a']:5d} {b['d']:5d} {b['g']:3d} "
              f"{b['logY']:10.4f} {10*b['logY']:10.4f} {local_b:10.4f} "
              f"{Tb:10.4f} {m['d']:5d} {local_i:10.4f} {Ti:10.4f}")
    print("Note: the displayed finite log terms omit the loglog(n)^d factor")
    print("inside D*=2^{O(sqrt n)}; the normalized asymptotics below are exact.")
    print()
    print("Asymptotic normalized limits with d=alpha*sqrt(n/log2 n), X=sqrt(n log2 n):")
    for alpha in (math.sqrt(12), 2, math.sqrt(24), 3.5):
        base = max(10/alpha, 6/alpha + alpha/2)
        impr = max(10/alpha, 6/alpha + alpha/4)
        print(f"  alpha={alpha:.6f}: baseline={base:.6f}, improved={impr:.6f}")
    print()
    print("False step: halving chain digits without a matrix annihilator gate.")
    for n in (256, 16384):
        b = zhang_params(n, 12)
        dh = b['d'] // 2
        cov_full = b['logY'] * b['d']
        cov_half = b['logY'] * dh
        logY_needed = n / dh
        local_naive = 6 * b['logY'] + (dh / 2.0) * b['L']
        local_cover = 6 * logY_needed + (dh / 2.0) * b['L']
        print(f"  n={n}: d={b['d']}, d/2={dh}; coverage full={cov_full:.2f} >= {n}, "
              f"half={cov_half:.2f} < {n}")
        print(f"    keeping Y with half chain: coverage FAILS; "
              f"locals {local_naive:.2f} (meaningless) vs baseline "
              f"{max(10*b['logY'],6*b['logY']+b['d']/2*b['L']):.2f}")
        print(f"    restoring coverage needs logY={logY_needed:.2f} (Y^2); "
              f"local={local_cover:.2f}; d/2 with logY doubled has "
              f"alpha_eff=alpha/2, giving the same sqrt(12)")
    print()
    print("Two half-key coordinates do not reduce entropy/centers:")
    n = 256
    b = zhang_params(n, 12)
    ku = math.ceil((n / 2) / b['logB'])
    kv = math.ceil((n / 2) / b['logB'])
    print(f"  n=256, log2 B={b['logB']:.4f}: k_u={ku}, k_v={kv}, "
          f"k_u+k_v={ku+kv} ~ a={b['a']} (same total digit dimension)")
    print(f"  pair center count ~ 2^(n/2)/B^ku * 2^(n/2)/B^kv = "
          f"2^n/B^(ku+kv), exponent {n - (ku+kv)*b['logB']:.4f} bits; "
          f"one-coordinate count 2^n/B^k0 has the same exponent.")
    print()


# ----------------------------------------------------------------------
# Part 2. Finite-field elliptic nets and CM gate toys
# ----------------------------------------------------------------------

def inv(a, p):
    return pow(a % p, p - 2, p)

def det_mod(mat, p):
    n = len(mat)
    a = [row[:] for row in mat]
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
        iv = inv(a[i][i], p)
        for r in range(i + 1, n):
            if a[r][i] % p:
                fac = a[r][i] * iv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - fac * a[i][c]) % p
    return res % p

def eta_series(x, y, eps, m, p, A, B):
    # local ordinate eta(w) at x+w for eps * (x,y), w=x'-x
    Nw = [(x*x*x + A*x + B) % p, (3*x*x + A) % p, (3*x) % p, 1]
    b = [0] * m
    b[0] = y % p if eps == 1 else (-y) % p
    Z = 2 * y % p
    E = Z * Z % p
    invE = inv(E, p)
    for h in range(1, m):
        s = 0
        for j in range(1, h):
            s = (s + b[j] * b[h - j]) % p
        nh = Nw[h] if h < len(Nw) else 0
        b[h] = (eps * Z * invE * (nh - s)) % p
    return b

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

def basis_list(u):
    arr = []
    for a in range(u + 1):
        arr.append((2 * a, a, False))
        arr.append((2 * a + 3, a, True))
    arr.sort()
    return [(a, h) for _, a, h in arr[:u]]

def W(v, pts, p, A, B):
    """Confluent-determinant elliptic net W_v from nets.tex Lemma 3.1."""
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
    if denom % p == 0:
        raise ZeroDivisionError(("x-collision", tuple(v)))
    val = D * factors_num % p * inv(denom, p) % p
    if sign == -1:
        val = (-val) % p
    return val

# Short Weierstrass group arithmetic
def add(P, Q, p, A):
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
        lam = (3 * x1 * x1 + A) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv((x2 - x1) % p, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def mul(n, P, p, A):
    if n < 0:
        if P is None:
            return None
        return mul(-n, (P[0], (-P[1]) % p), p, A)
    R = None
    Q = P
    while n:
        if n & 1:
            R = add(R, Q, p, A)
        Q = add(Q, Q, p, A)
        n >>= 1
    return R

# Division polynomial and regularized scalar quotient C_{b,v}
def pmul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] = (c[i + j] + x * y) % p
    return c

def ptrim(a, p):
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return a

def psub(a, b, p):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) -
                (b[i] if i < len(b) else 0)) % p
    return ptrim(c, p)

def ppow(a, e, p):
    r = [1]
    while e:
        if e & 1:
            r = pmul(r, a, p)
        a = pmul(a, a, p)
        e >>= 1
    return r

def psi_odd_poly(b, p, A, B):
    # P_n with psi_n = Z^{[2|n]} P_n; for odd b, psi_b=P_b.
    F = [B % p, A % p, 0, 1]
    P3 = [(-A*A) % p, (12*B) % p, (6*A) % p, 0, 3]
    P4 = [(-8*B*B - A**3) % p, (-4*A*B) % p, (-5*A*A) % p,
          (20*B) % p, (5*A) % p, 0, 2]
    P = {1: [1], 2: [1], 3: P3, 4: P4}

    def get(n):
        if n in P:
            return P[n]
        if n % 2 == 1:
            k = (n - 1) // 2
            eps = 1 if k % 2 == 0 else 0
            t1 = pmul(get(k + 2), ppow(get(k), 3, p), p)
            t2 = pmul(get(k - 1), ppow(get(k + 1), 3, p), p)
            F2 = ppow(F, 2, p)
            if eps:
                t1 = pmul(F2, t1, p)
            else:
                t2 = pmul(F2, t2, p)
            res = psub(t1, t2, p)
        else:
            k = n // 2
            t1 = pmul(get(k + 2), ppow(get(k - 1), 2, p), p)
            t2 = pmul(get(k - 2), ppow(get(k + 1), 2, p), p)
            res = pmul(get(k), psub(t1, t2, p), p)
        P[n] = ptrim(res, p)
        return P[n]

    return get(b)

def C_regular(b, v, pts, p, A, B):
    """C_{b,v}=W_v^{b^2-1} psi_b(x(R_v)) for positive odd b, regular."""
    assert b > 0 and b % 2 == 1
    if b == 1:
        return 1
    psi = psi_odd_poly(b, p, A, B)
    lb = (b * b - 1) // 2
    wv = W(v, pts, p, A, B)
    x1 = pts[0][0]
    v = list(v)
    vpe = v[:]
    vme = v[:]
    vpe[0] += 1
    vme[0] -= 1
    X = (x1 * wv * wv - W(vpe, pts, p, A, B) * W(vme, pts, p, A, B)) % p
    w2 = wv * wv % p
    res = 0
    for j, c in enumerate(psi):
        if j > lb:
            break
        res = (res + c * pow(X, j, p) * pow(w2, lb - j, p)) % p
    return res

def digit_terms(n, Y):
    # nonnegative base-Y expansion of |n|; split even c as (c-1)+1.
    sign = 1 if n >= 0 else -1
    m = abs(n)
    terms = []
    j = 0
    while m:
        c = m % Y
        m //= Y
        if c:
            if c % 2 == 0:
                if c - 1 > 0:
                    terms.append((sign * (c - 1), j))
                terms.append((sign, j))
            else:
                terms.append((sign * c, j))
        j += 1
    return terms

def build_steps(a0, b0, Y):
    steps = []
    for d, j in digit_terms(a0, Y):
        steps.append(('I', d, j))
    for d, j in digit_terms(b0, Y):
        steps.append(('J', d, j))
    prefs = [(0, 0)]
    aa = bb = 0
    for typ, d, j in steps:
        val = d * (Y ** j)
        if typ == 'I':
            aa += val
        else:
            bb += val
        prefs.append((aa, bb))
    assert prefs[-1] == (a0, b0)
    return steps, prefs

# ---------------- rank 2 instantiation (j=0, order-type search) ----------------
def toy_rank2():
    print("=" * 70)
    print("TOY RANK 2: E: y^2=x^3+1 over F_7, phi(x,y)=(2x,y)")
    print("=" * 70)
    p, A, B, beta = 7, 0, 1, 2
    P = (1, 3)
    phiP = (beta * P[0] % p, P[1])
    pts = [P, phiP]
    print("P =", P, " phi(P) =", phiP, " beta =", beta)
    print("initial nets W_e1,W_e2,W_(e1+e2),W_(2e1),W_(2e2) =",
          [W(v, pts, p, A, B) for v in [(1,0),(0,1),(1,1),(2,0),(0,2)]])

    def J(v):
        return (-v[1], v[0] - v[1])  # phi action on pair coefficients

    def D2(v):
        # D_v = sum A_j + sum B_ij = (3||v||^2-(sum v)^2)/2
        S = sum(v)
        return (3 * (v[0]*v[0] + v[1]*v[1]) - S*S) // 2

    okay = 0
    total = 0
    identity_vectors = [(1,0),(0,1),(1,1),(1,-1),(2,1),(1,2),(2,-1),(-1,2),(3,-1)]
    for v in identity_vectors:
        lhs = W(J(v), pts, p, A, B)
        # rank-2 J-normalization: J_J(v) = (-1)^{v2}
        rhs = ((-1 if v[1] % 2 else 1) *
               pow(beta, (1 - D2(v)) % (p - 1), p) *
               W(v, pts, p, A, B)) % p
        total += 1
        okay += (lhs == rhs)
    print(f"W_{{Jv}} = M_J(v) W_v checks: {okay}/{total} passed")

    # Frobenius pi = -1 + 2 phi for E/F7 (#E=12, t=-4), so pi-1 = -2 + 2 phi.
    a0, b0 = -2, 2
    print("Frobenius pi = -1 + 2*phi; matrix endpoint pi-1 = -2*I + 2*J")
    # check annihilation of basis columns
    kills = []
    for R in pts:
        phiR = (beta * R[0] % p, R[1])
        kills.append(add(mul(a0, R, p, A), mul(b0, phiR, p, A), p, A) is None)
    print("endpoint kills P and phi(P):", all(kills))

    Y = 3
    steps, prefs = build_steps(a0, b0, Y)
    print("base-Y=3 chain steps (type, odd digit, place):", steps)
    print("max place =", max(j for _, _, j in steps),
          "=> quotient factors per term <= max_place+1 =",
          max(j for _, _, j in steps) + 1)

    def Tvec(ab, v):
        aa, bb = ab
        Jv = J(v)
        return (aa*v[0] + bb*Jv[0], aa*v[1] + bb*Jv[1])

    def addv(u, w):
        return (u[0]+w[0], u[1]+w[1])

    def pointR(v):
        R = None
        for c, Rj in zip(v, pts):
            R = add(R, mul(c, Rj, p, A), p, A)
        return R

    def gate(v):
        t = len(steps)
        e1 = (1, 0)
        pvals = []
        for ab in prefs:
            idx = Tvec(ab, v)
            pvals.append(W(addv(idx, e1), pts, p, A, B) ** 2 % p)
        wv = W(v, pts, p, A, B)
        omega = 0
        for j, (typ, d, place) in enumerate(steps):
            sgn = 1 if d > 0 else -1
            actual = abs(d) * (Y ** place)
            Qv = sgn * C_regular(actual, v, pts, p, A, B) % p
            if typ == 'J':
                dj = d * (Y ** place)
                w = (dj * v[0], dj * v[1])
                MJ = ((-1 if w[1] % 2 else 1) *
                      pow(beta, (1 - D2(w)) % (p - 1), p)) % p
                Qv = Qv * MJ % p
            Tj, Tj1 = prefs[j], prefs[j + 1]
            sumab = (Tj[0] + Tj1[0], Tj[1] + Tj1[1])
            svec = Tvec(sumab, v)
            wsum = W(addv(svec, (2, 0)), pts, p, A, B)
            prod = 1
            for h in range(t + 1):
                if h == j or h == j + 1:
                    continue
                prod = prod * pvals[h] % p
            omega = (omega + Qv * wsum % p * prod) % p
        return omega, wv

    failures = []
    nz_zero = []
    nz_nonzero = []
    for u in range(-2, 3):
        for w in range(-2, 3):
            v = (u, w)
            omega, wv = gate(v)
            isO = pointR(v) is None
            if isO:
                if omega == 0:
                    nz_zero.append(v)
            else:
                if omega != 0:
                    nz_nonzero.append(v)
            if (omega != 0) != isO:
                failures.append((v, isO, omega))
    print("generalized gate support over v in [-2,2]^2:")
    print("  total vectors =25; nonzero Omega at R_v=O but Omega=0:",
          nz_zero, "; Omega!=0 at R_v!=O:", nz_nonzero)
    print("  failures =", len(failures))
    sols = []
    for u in range(-2, 3):
        for w in range(-2, 3):
            if pointR((u, w)) is None:
                om, wv = gate((u, w))
                sols.append(((u, w), om, wv))
    print("  solution vectors (v, Omega, W_v):", sols)
    assert len(failures) == 0 and len(sols) == 3
    print()

# ---------------- rank 4 instantiation (log-type search) ----------------
def toy_rank4():
    print("=" * 70)
    print("TOY RANK 4: E: y^2=x^3+2 over F_13, phi(x,y)=(3x,y)")
    print("columns (P, phi(P), Q, phi(Q)), endpoint pi-1 = -5*I - 3*J")
    print("=" * 70)
    p, A, B, beta = 13, 0, 2, 3
    P = (1, 4)
    Q = (2, 6)
    phiP = (beta * P[0] % p, P[1])
    phiQ = (beta * Q[0] % p, Q[1])
    pts = [P, phiP, Q, phiQ]
    print("columns =", pts, " beta =", beta)
    print("#E(F_13) = 19 (prime), trace t = -5; Frobenius pi = -4-3*phi,")
    print("so pi-1 = -5-3*phi kills all rational points.")

    def Jpair(x):
        return (-x[1], x[0] - x[1])

    def J4(v):
        a = Jpair(v[:2])
        b = Jpair(v[2:])
        return (a[0], a[1], b[0], b[1])

    def addv(u, w):
        return tuple(u[i] + w[i] for i in range(4))

    def Tvec(ab, v):
        aa, bb = ab
        Jv = J4(v)
        return tuple(aa * v[i] + bb * Jv[i] for i in range(4))

    # J change-of-variable bases at small fixed indices tcols
    tcols = [(0,1,0,0), (-1,-1,0,0), (0,0,0,1), (0,0,-1,-1)]
    Wt = [W(tcols[i], pts, p, A, B) for i in range(4)]
    Wpair = {}
    for i in range(4):
        for j in range(i + 1, 4):
            s = tuple(tcols[i][k] + tcols[j][k] for k in range(4))
            Wpair[(i, j)] = W(s, pts, p, A, B)
    print("fixed J-change bases W_t =", Wt)
    print("fixed pair bases W_(t_i+t_j) =", Wpair)

    def D4(v):
        S = sum(v)
        return (3 * sum(x * x for x in v) - S * S) // 2

    def Jc4(w):
        Jc = 1
        S = sum(w)
        for i in range(4):
            Ai = 2 * w[i] * w[i] - w[i] * S
            Jc = Jc * pow(Wt[i], Ai, p) % p
        for i in range(4):
            for j in range(i + 1, 4):
                Jc = Jc * pow(Wpair[(i, j)], w[i] * w[j], p) % p
        return Jc

    def MJ4(w):
        return Jc4(w) * pow(beta, (1 - D4(w)) % (p - 1), p) % p

    identity_vectors = [(1,0,0,0),(0,0,1,0),(1,0,0,1),(1,1,0,0),
                        (0,1,0,-1),(1,-1,0,1),(1,2,-1,0)]
    oki = 0
    for v in identity_vectors:
        lhs = W(J4(v), pts, p, A, B)
        rhs = MJ4(v) * W(v, pts, p, A, B) % p
        oki += (lhs == rhs)
    print(f"W_{{Jv}} = M_J(v) W_v rank-4 checks: {oki}/{len(identity_vectors)} passed")

    a0, b0 = -5, -3
    kills = []
    for R in pts:
        phiR = (beta * R[0] % p, R[1])
        kills.append(add(mul(a0, R, p, A), mul(b0, phiR, p, A), p, A) is None)
    print("endpoint T = -5 I - 3 J kills all four columns:", all(kills))

    Y = 3
    steps, prefs = build_steps(a0, b0, Y)
    print("base-Y=3 chain steps (type, odd digit, place):", steps)
    print("max place =", max(j for _, _, j in steps),
          "=> quotient factors per term <= max_place+1 =",
          max(j for _, _, j in steps) + 1)

    def pointR(v):
        R = None
        for c, Rj in zip(v, pts):
            R = add(R, mul(c, Rj, p, A), p, A)
        return R

    def gate(v):
        t = len(steps)
        e1 = (1,0,0,0)
        pvals = []
        for ab in prefs:
            idx = Tvec(ab, v)
            pvals.append(W(addv(idx, e1), pts, p, A, B) ** 2 % p)
        wv = W(v, pts, p, A, B)
        omega = 0
        for j, (typ, d, place) in enumerate(steps):
            sgn = 1 if d > 0 else -1
            actual = abs(d) * (Y ** place)
            Qv = sgn * C_regular(actual, v, pts, p, A, B) % p
            if typ == 'J':
                dj = d * (Y ** place)
                w = tuple(dj * x for x in v)
                Qv = Qv * MJ4(w) % p
            Tj, Tj1 = prefs[j], prefs[j + 1]
            sumab = (Tj[0] + Tj1[0], Tj[1] + Tj1[1])
            svec = Tvec(sumab, v)
            wsum = W(addv(svec, (2,0,0,0)), pts, p, A, B)
            prod = 1
            for h in range(t + 1):
                if h == j or h == j + 1:
                    continue
                prod = prod * pvals[h] % p
            omega = (omega + Qv * wsum % p * prod) % p
        return omega, wv

    test_nonzero = [(1,0,0,0),(0,0,1,0),(1,0,0,1),(0,1,0,-1),
                    (-1,0,0,0),(1,1,1,1)]
    test_zero = [(0,0,0,0),(2,0,1,0),(-1,2,1,0),(1,2,2,0)]
    fails = 0
    print("selected non-solution vectors (expect Omega=0):")
    for v in test_nonzero:
        om, wv = gate(v)
        isO = pointR(v) is None
        ok = (om == 0 and not isO)
        fails += (not ok)
        print("  v=", v, " R_v=O?", isO, " W_v=", wv, " Omega=", om, " ok=", ok)
    print("selected solution vectors (expect W_v=0, Omega!=0):")
    for v in test_zero:
        om, wv = gate(v)
        isO = pointR(v) is None
        ok = (om != 0 and isO and wv == 0)
        fails += (not ok)
        print("  v=", v, " R_v=O?", isO, " W_v=", wv, " Omega=", om, " ok=", ok)
    print("rank-4 generalized gate failures:", fails)
    assert fails == 0
    print()
    print("Note: in the p=13 rank-4 toy the endpoint pi-1=(-5,-3) has")
    print("base-3 digits -5=1*3-... (split) and -3=-1*3^1; place 1 occurs,")
    print("so regular scalar quotients C_3 (degree 4) are exercised.")
    print()

if __name__ == "__main__":
    show_cost_tables()
    toy_rank2()
    toy_rank4()
    print("ALL TOY ASSERTIONS PASSED")
