#!/usr/bin/env python3
"""Independent adversarial check of the MachineFi (Chai-Fan, 16 Dec 2026)
secp256k1 L[1/2,sqrt(6)] note.  Offline, standard library only.

This script does NOT import machinefi_run_quick_verify.py.  It checks:
  A. secp256k1 trace/norm/GLV numbers, unit-factor correction to pi_p-1=m0+m1*phi,
     Gauss-reduced shortest vector, and the sqrt(6) optimization arithmetic.
  B. Rank-1 Stange net covariance for m=0 (j=0,j=1728) and m=1 (deg-3 j=8000).
  C. Eisenstein/hex lattice claims, 24x valence-bound discrepancy, rank-64 params,
     Zhang parameter-validity mismatch, coset-collapse phase/coset identities,
     and a small random-lattice test of mod-3 Dijkstra from coset 0.
  D. Re-minimization of the Theorem-3 ansatz (and h0=2d-1 vs 4d-1 mismatch).
  E. Re-computation of the heuristic 2^1489.6 ledger and its internal consistency.
"""
import math
import cmath
import heapq
import random
from fractions import Fraction
from itertools import product

CHECKS = 0


def ck(cond, msg):
    global CHECKS
    CHECKS += 1
    if not cond:
        raise AssertionError("FAIL: " + msg)
    print("  [PASS]", msg)


# ============================================================================
# A. secp256k1
# ============================================================================
def ec_add(P, Q, a4, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a4) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a4, p):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = (P[0], (-P[1]) % p)
        k = -k
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a4, p)
        Q = ec_add(Q, Q, a4, p)
        k >>= 1
    return R


def gauss_reduce(u, v):
    u = list(u)
    v = list(v)
    while True:
        nu = u[0] * u[0] + u[1] * u[1]
        nv = v[0] * v[0] + v[1] * v[1]
        if nv < nu:
            u, v = v, u
            nu, nv = nv, nu
        mu = (2 * (u[0] * v[0] + u[1] * v[1]) + nu) // (2 * nu)
        if mu == 0:
            break
        v = [v[0] - mu * u[0], v[1] - mu * u[1]]
    return tuple(u), tuple(v)


def ring_mul(x, y):
    """Z[w], w^2 = -1-w, tuple (a,b) = a+b*w."""
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def section_A():
    print("\nA. secp256k1 arithmetic and Theorem-1 reduction")
    p = (1 << 256) - (1 << 32) - 977
    r = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    t = p + 1 - r
    m0 = -0xe4437ed6010e88286f547fa90abfe4c3
    m1 = 0x3086d221a7d46bcde86c90e49284eb15
    G = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
         0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)
    beta_a = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
    lam_a = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72

    ck(m0 * m0 - m0 * m1 + m1 * m1 == r, "m0^2 - m0*m1 + m1^2 = r_secp256k1")
    rem = 4 * p - t * t
    s = math.isqrt(rem // 3)
    ck(rem % 3 == 0 and 3 * s * s == rem, "4p - t^2 = 3*s^2 (CM discriminant -3)")
    ck(s == -m0, "s = sqrt((4p-t^2)/3) = -m0 (m0 is the phi-coordinate magnitude)")

    # Choose the conjugate beta=beta_a^2 matching the announced m0,m1 relation.
    beta, lam = pow(beta_a, 2, p), pow(lam_a, 2, r)
    ck(pow(beta, 3, p) == 1 and beta != 1, "beta is a primitive cube root of unity in F_p")
    ck((lam * lam + lam + 1) % r == 0, "lambda^2 + lambda + 1 = 0 mod r")
    ck((m0 + m1 * lam) % r == 0, "m0 + m1*lambda = 0 mod r for chosen phi=(beta*x,y)")
    phiG = ((beta * G[0]) % p, G[1])
    ck(ec_mul(lam, G, 0, p) == phiG, "phi(G) = [lambda]G on the actual curve")
    ck(ec_add(ec_mul(m0, G, 0, p), ec_mul(m1, phiG, 0, p), 0, p) is None,
       "[m0]G + [m1]phi(G) = O on secp256k1")

    # Unit-factor correction: pi-1 != m0+m1*phi as an endomorphism.
    tr_claimed = 2 * m0 - m1  # trace of a+b*phi in Z[phi], phi^2+phi+1=0
    ck(tr_claimed != t - 2, "trace(m0+m1*phi)=2m0-m1 is NOT t-2: stated endomorphism equality is false")
    alpha = (m0, m1)
    phi = (0, 1)
    phi2 = ring_mul(phi, phi)
    pi_minus_1 = ring_mul(phi2, alpha)  # = phi^2 (m0 + m1*phi)
    a0, a1 = pi_minus_1
    ck((a0, a1) == (m1 - m0, -m0), "pi_p-1 = (m1-m0) + (-m0)*phi = phi^2 (m0+m1*phi)")
    ck(2 * a0 - a1 == t - 2, "trace(pi_p-1)=t-2 for corrected coefficients")
    ck(a0 * a0 - a0 * a1 + a1 * a1 == r, "norm(pi_p-1)=r for corrected coefficients")
    pi = (a0 + 1, a1)
    ck(2 * pi[0] - pi[1] == t and pi[0] * pi[0] - pi[0] * pi[1] + pi[1] * pi[1] == p,
       "corrected pi_p has trace t and norm p")
    ck((m0 + m1 * beta) % p == (-beta) % p,
       "differential check: alpha=m0+m1*phi has alpha^*omega=-beta*omega (pi_p^*omega=0)")
    print("      correction: m0+m1*phi = phi*(pi_p-1), not pi_p-1; the off-by-unit")
    print("      error does not change the kernel/GLV lattice or lambda_1.")

    # Deterministic extraction from trace/p (for this CM order).
    # root 1: pi-1 = ((t-s-2)/2, -s) = (m1,m0); corrected is (m1-m0,-m0).
    ck((t - s - 2) // 2 == m1, "trace/p representation yields (m1,m0) for pi_p-1")
    print("      extraction: solve 4p-t^2=3s^2, choose sign by differential")
    print("      a0+a1*beta=-1 mod p (or by checking [a0]G+[a1]phi(G)=O); no factoring.")

    u, v = gauss_reduce((m0, m1), (-m1, m0 - m1))
    lam1_sq = u[0] * u[0] + u[1] * u[1]
    ck(abs(u[0] * v[1] - u[1] * v[0]) == r, "Gauss basis determinant = r")
    ck(lam1_sq == m0 * m0 + m1 * m1, "shortest vector=(m0,m1) (already Gauss-reduced)")
    print(f"      lambda_1(L_GLV)^2 = {lam1_sq}  => log2(lambda_1)=0.5*log2={0.5*math.log2(lam1_sq):.6f}")

    # sqrt(6) optimization arithmetic vs baseline.
    a_star = 1.0 / math.sqrt(24.0)
    val_claim = 6 * a_star + 1.0 / (4 * a_star)
    ab_star = math.sqrt(12.0)
    val_base = 6 / ab_star + ab_star / 2
    ck(abs(val_claim - math.sqrt(6)) < 1e-12, "min_alpha (6a+1/(4a)) = sqrt(6) at a*=1/sqrt(24)")
    ck(abs(val_base - math.sqrt(12)) < 1e-12, "min_alpha (6/a+a/2) = sqrt(12) at a=sqrt(12)")
    print("      baseline local exponent: 6*logY + (d_s/2)*log n, d_s=n/logY -> sqrt(12)")
    print("      claimed halving: reuses coefficient 1/(4a) with ONE coordinate chain d_s/2")
    print("      two GLV coords u,v have total bit entropy n: 2*(n/2)/logY = d_s,")
    print("      so restoring both coordinates restores coefficient 1/(2a) and sqrt(12).")


# ============================================================================
# B. Rank-1 net covariance checks
# ============================================================================
def div_poly_table(max_n, x, y, a4, a6, p):
    psi = [0] * (max_n + 1)
    psi[1] = 1
    if max_n >= 2:
        psi[2] = (2 * y) % p
    if max_n >= 3:
        psi[3] = (3 * pow(x, 4, p) + 6 * a4 * x * x + 12 * a6 * x - a4 * a4) % p
    if max_n >= 4:
        psi[4] = (4 * y * (pow(x, 6, p) + 5 * a4 * pow(x, 4, p) + 20 * a6 * pow(x, 3, p)
                           - 5 * a4 * a4 * x * x - 4 * a4 * a6 * x - 8 * a6 * a6 - pow(a4, 3, p))) % p
    inv_2y = pow((2 * y) % p, -1, p) if (2 * y) % p else 0
    for n in range(5, max_n + 1):
        if n % 2 == 1:
            m = (n - 1) // 2
            psi[n] = (psi[m + 2] * pow(psi[m], 3, p) - psi[m - 1] * pow(psi[m + 1], 3, p)) % p
        else:
            m = n // 2
            num = (psi[m + 2] * psi[m - 1] ** 2 - psi[m - 2] * psi[m + 1] ** 2) % p
            psi[n] = (psi[m] * num * inv_2y) % p
    return psi


def section_B():
    print("\nB. Rank-1 Stange net covariance (m=0 j=0/1728; m=1 deg-3 j=8000)")
    # j=0
    p0, a4, a6 = 103, 0, 7
    beta0 = pow(5, (p0 - 1) // 3, p0)
    ck(pow(beta0, 3, p0) == 1 and beta0 != 1, "j=0: cube root beta0 in F_103")
    pts0 = [(x, y) for x in range(1, p0) for y in range(1, p0) if (y * y - x ** 3 - 7) % p0 == 0]
    for P0 in pts0:
        if all(ec_mul(k, P0, a4, p0) is not None for k in range(2, 8)):
            break
    phiP0 = ((beta0 * P0[0]) % p0, P0[1])
    ok = True
    for v in (3, 5, 7):
        wp = div_poly_table(v, P0[0], P0[1], a4, a6, p0)[v]
        wphi = div_poly_table(v, phiP0[0], phiP0[1], a4, a6, p0)[v]
        ok = ok and (wphi == pow(beta0, 1 - v * v, p0) * wp % p0)
    ck(ok, "m=0 j=0: W_v(phi(P)) = alpha^(1-v^2) W_v(P), alpha=beta0, v=3,5,7")

    # j=1728
    p4, a4, a6 = 101, 3, 0
    i4 = pow(2, (p4 - 1) // 4, p4)
    ck(i4 * i4 % p4 == p4 - 1, "j=1728: i^2=-1 in F_101")
    pts4 = [(x, y) for x in range(1, p4) for y in range(1, p4) if (y * y - x ** 3 - 3 * x) % p4 == 0]
    for P4 in pts4:
        if all(ec_mul(k, P4, a4, p4) is not None for k in range(2, 8)):
            break
    phiP4 = ((-P4[0]) % p4, (i4 * P4[1]) % p4)
    ok = True
    for v in (3, 5, 7):
        wp = div_poly_table(v, P4[0], P4[1], a4, a6, p4)[v]
        wphi = div_poly_table(v, phiP4[0], phiP4[1], a4, a6, p4)[v]
        ok = ok and (wphi == pow(i4, 1 - v * v, p4) * wp % p4)
    ck(ok, "m=0 j=1728: W_v(phi(P)) = alpha^(1-v^2) W_v(P), alpha=i, v=3,5,7")

    # j=8000 deg-3 isogeny (m=1)
    p8, a4_8, a6_8 = 83, (-30) % 83, 56
    alpha = (1 + 9) % p8
    a4p, a6p = pow(alpha, 4, p8), pow(alpha, 6, p8)
    x0sq = (-((a4p + 9) * a4_8) * pow(30, -1, p8)) % p8
    xK = (((a6p + 27) * a6_8) * pow((-70 * x0sq - 42 * a4_8) % p8, -1, p8)) % p8
    ck((3 * pow(xK, 4, p8) + 6 * a4_8 * x0sq + 12 * a6_8 * xK - a4_8 * a4_8) % p8 == 0,
       "j=8000 deg-3 kernel polynomial root xK satisfies psi_3(xK)=0")
    v0 = (6 * x0sq + 2 * a4_8) % p8
    u0 = (4 * (pow(xK, 3, p8) + a4_8 * xK + a6_8)) % p8
    inva2, inva3 = pow(alpha, -2, p8), pow(alpha, -3, p8)

    def phi8(pt):
        x, y = pt
        i1 = pow((x - xK) % p8, -1, p8)
        i2 = i1 * i1 % p8
        i3 = i2 * i1 % p8
        return (((x + v0 * i1 + u0 * i2) * inva2) % p8,
                (y * (1 - v0 * i2 - 2 * u0 * i3) * inva3) % p8)

    pts8 = [(xc, yc) for xc in range(1, p8) if xc != xK for yc in range(1, p8)
            if (yc * yc - pow(xc, 3, p8) - a4_8 * xc - a6_8) % p8 == 0]
    P8 = None
    for cand in pts8:
        good = True
        for k in range(1, 15):
            Rk = ec_mul(k, cand, a4_8, p8)
            if Rk is None or Rk[0] == xK:
                good = False
                break
        if good:
            P8 = cand
            break
    ck(P8 is not None, "found generic j=8000 point")
    phiP8 = phi8(P8)
    ok = True
    for v in (3, 5, 7):
        wp = div_poly_table(v, P8[0], P8[1], a4_8, a6_8, p8)[v]
        wphi = div_poly_table(v, phiP8[0], phiP8[1], a4_8, a6_8, p8)[v]
        vP = ec_mul(v, P8, a4_8, p8)
        rhs = pow(alpha, 1 - v * v, p8)
        rhs = rhs * pow((P8[0] - xK) % p8, -v * v, p8) % p8
        rhs = rhs * pow(wp, 2, p8) % p8           # W_v^{2m}, m=1
        rhs = rhs * pow((vP[0] - xK) % p8, 1, p8) % p8  # psi(x([v]P))
        rhs = rhs * wp % p8
        ok = ok and (wphi == rhs)
    ck(ok, "m=1 deg-3: W_v(phi(P)) = alpha^(1-v^2)(xP-xK)^(-v^2) W_v^2 psi(x(vP)) W_v, v=3,5,7")
    print("      sign/exponent check: sigma'(alpha z)=alpha*exp(c z^2)*sigma(z)^(2m+1)*psi(x(z)),")
    print("      C_{phi,v}=W_v^(2m)*psi(x([v.R])), C=1 when m=0.")


# ============================================================================
# C. Theorem 2 algebra and parameters
# ============================================================================
def section_C():
    print("\nC. Theorem 2: Eisenstein 3B shells, valence, rank-64 config, Dijkstra")
    for A in (2, 3, 5, 6, 2592225):
        B = A * A + A + 1
        if A % 3 == 1:
            continue
        ck(B % 2 == 1 and B % 3 != 0 and math.gcd(B, 6) == 1,
           f"A={A}: B=A^2+A+1 odd and coprime to 6")
        # G is Gram matrix for 2Q = 2(v^2-vw+w^2) on basis (B,0),(-A,1)
        G = [[2 * B * B, -B * (2 * A + 1)], [-B * (2 * A + 1), 2 * B]]
        det = G[0][0] * G[1][1] - G[0][1] * G[1][0]
        ck(det == 3 * B * B, f"A={A}: det(G)=3B^2")
        H = [[2, 2 * A + 1], [2 * A + 1, 2 * B]]
        # check G*H = 3B I
        prod = [[sum(G[i][k] * H[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        ck(prod == [[3 * B, 0], [0, 3 * B]] and H[0][0] % 2 == 0 and H[1][1] % 2 == 0,
           f"A={A}: 3B*G^-1=H integral with even diagonal -> odd Weil level 3B")
        ck(math.gcd(math.gcd(abs(H[0][0]), abs(H[0][1])), abs(H[1][1])) == 1,
           f"A={A}: gcd(H entries)=1 -> 3B is minimal for integrality")
        # multiplication by omega in L basis has matrix M=[[A,-1],[B,-(A+1)]]
        # verify M^2+M+I=0 and det=1 (order 3, with -I order 6)
        M = [[A, -1], [B, -(A + 1)]]
        M2 = [[sum(M[i][k] * M[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        ck(all((M2[i][j] + M[i][j] + (1 if i == j else 0)) == 0 for i in range(2) for j in range(2)),
           f"A={A}: unit omega has order-3 matrix on L (order 6 with -I)")
        # U6 scalars mod B: A^2+A+1=0 mod B, A^3=1, (-A)^3=-1
        ck((pow(A, 3, B) - 1) % B == 0 and (pow(-A, 3, B) + 1) % B == 0,
           f"A={A}: U6 scalars {{+-1,+-A,+-A^2}} have order 6 mod B (A+1=-A^2 mod B)")

    # Valence bound discrepancy (arithmetic only)
    print("      valence arithmetic: square N0=4B -> h N0^2/12 = (4/3)hB^2;")
    print("      hex N0=3B -> h N0^2/12 = (3/4)hB^2; ratio square/hex-naive = 16/9 = 1.777...")
    print("      claimed (1/18)hB^2 is 24x below square and 13.5x below hex-naive;")
    print("      an order-6 symmetry factor can supply at most 6x, not 27/2. UNPROVED/implausible.")
    ck(abs((4/3)/(3/4) - 16/9) < 1e-15 and abs((4/3)/(1/18) - 24) < 1e-15
       and abs((3/4)/(1/18) - 13.5) < 1e-15, "24x/13.5x valence ratio arithmetic")

    # B=7 h=1 trivial weights (what the packaged verifier actually checks)
    A, B = 2, 7
    shell_counts = {r: [0] * 3 for r in range(B)}
    for v in range(-2, 3):
        for w in range(-2, 3):
            q = v * v - v * w + w * w
            if q <= 1:
                shell_counts[(v + A * w) % B][q] += 1
    c = [1, 1]
    ck(all(sum(c[q] * shell_counts[r][q] for q in range(2)) == 1 for r in range(B)),
       "B=7 h=1: c0=c1=1 satisfies shell identity for norms 0,1 (H=1, trivial)")
    print("      claimed H_h(1)=floor(49/18)=2; support H=1 is below it (not a test of 24x).")

    # Rank-64 configuration
    A = 2592225
    B = A * A + A + 1
    m0 = -0xe4437ed6010e88286f547fa90abfe4c3
    m1 = 0x3086d221a7d46bcde86c90e49284eb15
    p = (1 << 256) - (1 << 32) - 977
    r = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    lam1 = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
    # recompute lambda_1 from m0,m1
    u, vg = gauss_reduce((m0, m1), (-m1, m0 - m1))
    lam1_sq = u[0] * u[0] + u[1] * u[1]
    k0, h1, h0, g, a2d = 2, 3, 11, 1, 4
    r64 = a2d + h1 * (6 * g + 3) + h0 * (2 * g + 1)
    Js = a2d * ((B - 1) ** 2) // 4
    dsq = 4 * Js * ((B ** (2 * k0) - 1) // (B * B - 1))
    ck(B == 6719633042851 and A % 3 == 0, "A=2592225, B=A^2+A+1=6719633042851, A=0 mod3 valid")
    ck(B ** 3 > max(abs(m0), abs(m1)), "B^(g*d)=B^3 just exceeds max(|m0|,|m1|)")
    ck(dsq < lam1_sq and r64 == 64, "diam_2D < lambda_1 and r_64=4+3*9+11*3=64")
    print(f"      log2(B)={math.log2(B):.6f}, diam_2D=2^{0.5*math.log2(dsq):.3f}, "
          f"lambda_1=2^{0.5*math.log2(lam1_sq):.6f}, r_64={r64}")
    print(f"      Zhang single-coordinate validity fails: log2(B^3)={3*math.log2(B):.6f} < 256; "
          f"ceil(256/log2B)={math.ceil(256/math.log2(B))} base-Y digits needed, not 3.")
    print("      B^3 covers only the 128-bit half-key; gd=3 < a for any B^a>2^256.")
    ck(3 * math.log2(B) < 256 and math.ceil(256 / math.log2(B)) == 7,
       "single 256-bit chain requires 7 base-Y digits, not d_GLV=3")

    kappa = 2 * math.log2(6)
    print(f"      solver constants: log2(6^2)={kappa:.6f} per Gaussian dim s; "
          f"space log2(3^2)={2*math.log2(3):.6f}")
    ck(abs(kappa * 64 - math.log2(6 ** 128)) < 1e-9, "6^(2s) time at s=64: log2=330.875")

    # Coset-collapse phase identity and affine decomposition (algebraic fractions).
    rng = random.Random(7)
    ok = True
    for _ in range(20):
        sdim = 3
        eps = [rng.randint(0, 1) for _ in range(sdim)]
        eta = [rng.randint(0, 1) for _ in range(sdim)]
        rho = [rng.randint(0, 1) for _ in range(sdim)]
        h = [eps[i] & eta[i] for i in range(sdim)]
        sig = [eps[i] ^ eta[i] for i in range(sdim)]
        delta = [eps[i] - eta[i] for i in range(sdim)]
        fac = ((-1) ** sum(rho[i] * h[i] for i in range(sdim))) * \
              (1j ** sum(rho[i] * delta[i] for i in range(sdim)))
        # phase in (u,k) after Poisson: rho.u/2 + delta.k/2 + delta.rho/4
        # shifting u -> u+h and replacing delta/2 by sigma/2 mod 1 gives
        # phase difference factor exp(2pi i(-rho.h/2+delta.rho/4)) = fac mod 1.
        fac2 = cmath.exp(2j * math.pi * (-sum(rho[i] * h[i] for i in range(sdim)) / 2.0
                                          + sum(rho[i] * delta[i] for i in range(sdim)) / 4.0))
        if abs(fac - fac2) > 1e-9:
            ok = False
    ck(ok, "coset-collapse phase factor (-1)^{rho.(eps&eta)} i^{rho.(eps-eta)} matches derivation")
    # affine coset decomposition c = c0 + F(sigma/2,rho/2)+F(h,0)
    ok = True
    for _ in range(10):
        sdim = 3
        C = [[Fraction(rng.randint(-2, 2)) for _ in range(sdim)] for _ in range(sdim)]
        # symmetrize C
        C = [[(C[i][j] + C[j][i]) / 2 for j in range(sdim)] for i in range(sdim)]
        a = [Fraction(rng.randint(-2, 2)) for _ in range(sdim)]
        q1 = [Fraction(rng.randint(-2, 2)) for _ in range(sdim)]
        eps = [rng.randint(0, 1) for _ in range(sdim)]
        eta = [rng.randint(0, 1) for _ in range(sdim)]
        rho = [rng.randint(0, 1) for _ in range(sdim)]
        h = [eps[i] & eta[i] for i in range(sdim)]
        sig = [eps[i] ^ eta[i] for i in range(sdim)]
        def matvec(Mv, x):
            return [sum(Mv[i][j] * x[j] for j in range(sdim)) for i in range(sdim)]
        aprime = [a[i] - Fraction(eps[i] + eta[i], 2) for i in range(sdim)]
        b_eps = [4 * x + 2 * y for x, y in zip(matvec(C, eps), q1)]
        b_eta = [4 * x + 2 * y for x, y in zip(matvec(C, eta), q1)]
        gvec = [(b_eps[i] + b_eta[i] - rho[i]) / 2 for i in range(sdim)]
        cvec = [-aprime[i] for i in range(sdim)] + [-gvec[i] for i in range(sdim)]
        c0 = [-a[i] for i in range(sdim)] + [-2 * q1[i] for i in range(sdim)]
        # F = [[I,0],[-4C,I]]; F(sig/2,rho/2)+F(h,0)
        Fv = [Fraction(sig[i], 2) for i in range(sdim)] + [Fraction(rho[i], 2) for i in range(sdim)]
        Fh = [Fraction(h[i]) for i in range(sdim)] + [Fraction(0) for i in range(sdim)]
        def Fapply(x):
            top = x[:sdim]
            bot = x[sdim:]
            ctop = matvec(C, top)
            return top + [bot[i] - 4 * ctop[i] for i in range(sdim)]
        fv = Fapply(Fv)
        fh = Fapply(Fh)
        if any(cvec[i] != c0[i] + fv[i] + fh[i] for i in range(2 * sdim)):
            ok = False
    ck(ok, "c = c0 + F(sigma/2,rho/2) + F(eps&eta,0): all child cosets are half-translates of c0")

    # Small random-lattice check of mod-3 Dijkstra from 0 (not a proof, just evidence).
    def sqnorm(Fm, G, z):
        rdim = len(z)
        v = [sum(Fm[i][j] * z[j] for j in range(rdim)) for i in range(rdim)]
        return sum(v[i] * G[i][j] * v[j] for i in range(rdim) for j in range(rdim))

    random.seed(11)
    dijk_ok = 0
    trials = 0
    for _ in range(10):
        rdim = 2
        Fm = [[random.randint(-2, 2) for _ in range(rdim)] for _ in range(rdim)]
        det = Fm[0][0] * Fm[1][1] - Fm[0][1] * Fm[1][0]
        if det == 0:
            continue
        M = [[random.randint(-2, 2) for _ in range(rdim)] for _ in range(rdim)]
        G = [[sum(M[k][i] * M[k][j] for k in range(rdim)) + (2 if i == j else 0)
              for j in range(rdim)] for i in range(rdim)]
        # A list: shortest vector in each nonzero mod-2 parity class
        best_par = {}
        for z in product(range(-12, 13), repeat=rdim):
            if all(t == 0 for t in z):
                continue
            par = tuple(t & 1 for t in z)
            if all(t == 0 for t in par):
                continue
            nm = sqnorm(Fm, G, z)
            if par not in best_par or nm < best_par[par][0]:
                best_par[par] = (nm, z)
        A_list = []
        for nm, z in best_par.values():
            A_list.append(z)
            A_list.append(tuple(-t for t in z))
        # Dijkstra on Z^r / 3Z^r from 0
        best = {tuple([0] * rdim): (0, tuple([0] * rdim))}
        pq = [(0, tuple([0] * rdim))]
        settled = set()
        while pq:
            nm, cc = heapq.heappop(pq)
            if cc in settled or nm != best[cc][0]:
                continue
            settled.add(cc)
            zc = best[cc][1]
            for dz in A_list:
                zn = tuple(zc[i] + dz[i] for i in range(rdim))
                cn = tuple(t % 3 for t in zn)
                if cn in settled:
                    continue
                nmn = sqnorm(Fm, G, zn)
                if cn not in best or nmn < best[cn][0]:
                    best[cn] = (nmn, zn)
                    heapq.heappush(pq, (nmn, cn))
        brute = {}
        for z in product(range(-14, 15), repeat=rdim):
            cc = tuple(t % 3 for t in z)
            nm = sqnorm(Fm, G, z)
            if cc not in brute or nm < brute[cc][0]:
                brute[cc] = (nm, z)
        trials += 1
        # compare only cosets where brute has a point with norm <= dijkstra key
        good = True
        for cc, (nm, z) in best.items():
            if cc in brute and nm > brute[cc][0]:
                good = False
        if good:
            dijk_ok += 1
    ck(trials >= 3 and dijk_ok == trials,
       f"mod-3 Dijkstra from coset 0 matched brute force on {dijk_ok}/{trials} random rank-2 lattices")
    print("      caveat: affine h!=0 needs a precomputed global minimizer/seed and construction")
    print("      of the Voronoi-relevant edge list A(Lambda); both are uncharged in the note/verifier.")


# ============================================================================
# D. Theorem 3 ansatz re-minimization
# ============================================================================
def section_D():
    print("\nD. Theorem 3 seesaw ansatz: independent re-minimization")
    p = (1 << 256) - (1 << 32) - 977
    r = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    m0 = -0xe4437ed6010e88286f547fa90abfe4c3
    m1 = 0x3086d221a7d46bcde86c90e49284eb15
    Mmax = max(abs(m0), abs(m1))
    u, vv = gauss_reduce((m0, m1), (-m1, m0 - m1))
    lam1_sq = u[0] * u[0] + u[1] * u[1]
    kappa = 2 * math.log2(6)

    def valid_diam(Bc, k0):
        a = 2 * k0
        Js = a * ((Bc - 1) ** 2) // 4
        dsq = 4 * Js * ((Bc ** (2 * k0) - 1) // (Bc * Bc - 1))
        return dsq < lam1_sq

    def bare(Bc, g, k0, rmin):
        tw = Bc ** k0
        nc = max(1, (r + tw * tw - 1) // (tw * tw))
        outer = math.log2(nc) + 2 + 2 * g * math.log2(Bc) + \
                2 * g * max(0.0, math.log2(Bc * Bc / 36.0))
        return outer + kappa * rmin, outer + 1.0 * rmin, outer, nc

    def amin_for(g, d):
        A = max(2, int(Mmax ** (1.0 / (2.0 * g * d))) - 2)
        while A < 2 or ((A * A + A + 1) ** (g * d)) <= Mmax:
            A += 1
        return A

    def amax_for(Amin, k0):
        lo = hi = Amin
        # for k0=1 and small Amin, hi doubling may get huge; only call when k0>=3g
        while valid_diam(hi * hi + hi + 1, k0):
            hi *= 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if valid_diam(mid * mid + mid + 1, k0):
                lo = mid
            else:
                hi = mid
        return lo

    best517 = (1e9, None)
    best10 = (1e9, None)
    # Reproduce packaged search box first, then wider d/g endpoints.
    for d in range(1, 81):
        for g in range(1, 31):
            Amin = amin_for(g, d)
            h0min = max(1, 2 * d - 1)
            for k0 in range(1, 47):
                if not valid_diam(Amin * Amin + Amin + 1, k0):
                    continue
                rmin = 2 * k0 + d * (6 * g + 3) + h0min * (2 * g + 1)
                if k0 >= 3 * g:
                    Amax = amax_for(Amin, k0)
                    cands = {Amin, Amax, max(Amin, Amax - 1)}
                else:
                    cands = {Amin}
                for Ac in cands:
                    Bc = Ac * Ac + Ac + 1
                    v517, v10, outer, nc = bare(Bc, g, k0, rmin)
                    if v517 < best517[0]:
                        best517 = (v517, (d, g, Ac, Bc, k0, rmin, outer))
                    if v10 < best10[0]:
                        best10 = (v10, (d, g, Ac, Bc, k0, rmin, outer))
    ck(abs(best517[0] - 570.6997392407801) < 1e-9 and best517[1][:4] == (3, 1, 2592225, 6719633042851),
       "kappa=2log2(6) ansatz floor = 2^570.6997 at (d,g,A,B)=(3,1,2592225,6719633042851)")
    ck(abs(best10[0] - 234.77930572030775) < 1e-9 and best10[1][:4] == (8, 1, 510, 260611),
       "kappa=1.0 dream floor = 2^234.7793 at (d,g,A,B)=(8,1,510,260611)")
    print(f"      best517={best517[0]:.6f} args={best517[1][:6]}")
    print(f"      best10 ={best10[0]:.6f} args={best10[1][:6]}")
    # h0 mismatch: lower-bound r uses h0=2d-1 while ledger uses 4d-1
    for (d, g, Ac, k0, name) in [(3, 1, 2592225, 2, "config517"), (8, 1, 510, 7, "config10")]:
        Bc = Ac * Ac + Ac + 1
        r_min = 2 * k0 + d * (6 * g + 3) + (2 * d - 1) * (2 * g + 1)
        r_act = 2 * k0 + d * (6 * g + 3) + (4 * d - 1) * (2 * g + 1)
        v_min = bare(Bc, g, k0, r_min)
        v_act = bare(Bc, g, k0, r_act)
        print(f"      {name}: h0=2d-1 -> r={r_min}, floor bits={v_min[0]:.3f}/{v_min[1]:.3f}; "
              f"h0=4d-1 -> r={r_act}, bits={v_act[0]:.3f}/{v_act[1]:.3f}")
        ck(r_min < r_act, f"{name}: stated minimum uses auxiliary r={r_min}, not actual r={r_act}")
    print("      The 570.70/234.78 numbers are minima of the stated heuristic ansatz using the")
    print("      ultra-generous r_min; they are NOT an unrestricted lower bound over Zhang algorithms.")


# ============================================================================
# E. Ledger recomputation
# ============================================================================
def section_E():
    print("\nE. 256-bit ledger arithmetic (heuristic formula audit)")
    m0 = -0xe4437ed6010e88286f547fa90abfe4c3
    m1 = 0x3086d221a7d46bcde86c90e49284eb15
    r_k1 = m0 * m0 - m0 * m1 + m1 * m1
    u, vg = gauss_reduce((m0, m1), (-m1, m0 - m1))
    span_0, span_1 = abs(u[0]) + abs(vg[0]), abs(u[1]) + abs(vg[1])
    A = 2592225
    B = A * A + A + 1
    h1, h0, g, k0 = 3, 11, 1, 2
    a_2d = 4
    r_64 = a_2d + h1 * (6 * g + 3) + h0 * (2 * g + 1)
    s_cols = 14
    J_star = a_2d * ((B - 1) ** 2) // 4
    tile_w = B ** k0
    N_cent = ((span_0 + tile_w - 1) // tile_w) * ((span_1 + tile_w - 1) // tile_w)
    log2_cent = math.log2(N_cent)
    log2_K = 2 * math.log2(B) + math.log2(128 * (s_cols ** 2) * (h0 + h1))
    log2_J0 = 2 * (math.log2(B) + 7)
    log2_N_nodes = log2_K + log2_J0 + math.log2(750)
    log2_x_max = math.log2(1.05 * math.log(2.0) * 256 * 750) + log2_J0
    log2_crt = math.log2(1.25506 / (log2_x_max * math.log(2.0))) + 2.0 * log2_x_max
    log2_ell = math.ceil(log2_x_max)
    h_low = 3 * h1 + h0
    m_vals = [int((1.0 / 18.0) * h_low * B * B), int((1.0 / 18.0) * h1 * B * B), J_star, h_low * B * B]
    log2_Nf_all = sum(math.log2(32 * (mv + 1)) for mv in m_vals)
    P0 = 8 + 2 * log2_ell
    b_mass = r_64 * (math.ceil(math.log2(B)) + 3)
    Pf = P0 + b_mass + 4 * log2_ell + 12
    log2_Wf = sum(math.log2(mv + 1) + 5 * Pf + log2_ell for mv in m_vals)
    M_prec = math.ceil(P0 + 8 + log2_Nf_all + b_mass + log2_Wf)
    T0 = M_prec + b_mass + h1 + 32
    Ji = math.ceil(1 + math.ceil(0.5 * math.log2(4 * T0)) + 2 * math.log2(B) + 4)
    log2_NG = h1 * math.log2(1 + 2 * Ji)
    Lam0 = M_prec + b_mass + 5 * h1 + math.ceil(log2_NG) + 32
    l0 = 1024 * Lam0
    Peps = 16 * l0
    Rg = Peps + b_mass + 20 * h1 + 32
    Jg = 8 * Rg * Rg
    log2_hg = math.log2(l0 + 1) + h1 + h1 * math.log2(2 * Jg)
    kappa = 2 * math.log2(6)
    log2_vor = kappa * r_64
    log2_space = 2 * math.log2(3) * r_64
    log2_branch_slope = s_cols + h1 * math.log2(2 * g + 4) + h1
    log2_total = log2_cent + log2_N_nodes + log2_crt + log2_Nf_all + \
                 log2_branch_slope + log2_NG + log2_hg + log2_vor
    ck(abs(log2_total - 1489.566063672115) < 1e-9, "ledger total = 1489.5661 bits (internal arithmetic)")
    ck(abs(log2_space - 202.87520009230798) < 1e-9, "ledger space = 202.8752 bits = 2*log2(3)*64")
    ck(Peps == 1322221568 and l0 == 82638848 and r_64 == 64,
       "P_epsilon=1,322,221,568 (~1.32e9), l0=82,638,848, r_64=64")
    print(f"      Loop1 cent      {log2_cent:9.3f} bits")
    print(f"      Loop2 nodes     {log2_N_nodes:9.3f} bits")
    print(f"      Loop3 CRT       {log2_crt:9.3f} bits")
    print(f"      Loop4 Nf        {log2_Nf_all:9.3f} bits (uses unproved 1/18 shell bound)")
    print(f"      Loop5 smooth    {log2_branch_slope+log2_NG+log2_hg:9.3f} bits "
          f"(=branch {log2_branch_slope:.3f}+NG {log2_NG:.3f}+hg {log2_hg:.3f})")
    print(f"      Loop6 Voronoi   {log2_vor:9.3f} bits")
    print(f"      TOTAL           {log2_total:9.3f} bits; Space {log2_space:.3f} bits")
    print("      Baseline 2^7971.2 = 1489.566+6481.6 is asserted, not derived from Zhang's paper")
    print("      (Zhang's published D_* has unspecified constants). Ledger magic constants include")
    print("      750, 1.05, 1.25506, 128, 2^7, 36, 32, 1024, 16, 20, 12, 8; all are heuristic.")
    ck(abs((7971.166 - 1489.566) - 6481.6) < 1e-9, "7971.2 bookkeeping identity only")


if __name__ == "__main__":
    print("=" * 78)
    print("Independent checks for MachineFi sqrt(6) note (audit companion)")
    print("=" * 78)
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    print("\n" + "=" * 78)
    print(f"ALL {CHECKS} INDEPENDENT ASSERTIONS COMPLETED")
    print("Verdicts: covariance lemma valid (with unit-factor correction);")
    print("sqrt(6) reduction unsupported/refuted; 24x valence bound unproved;")
    print("mod-3 Dijkstra plausible but seed/edge construction uncharged;")
    print("seesaw numbers are minima of a heuristic ansatz, not a theorem over all algorithms.")
    print("=" * 78)
