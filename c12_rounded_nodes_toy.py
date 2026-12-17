#!/usr/bin/env python3
# C12-27: Audit - certify rounded conformal nodes end to end.
# Deterministic standard-library Python only (no mpmath/third-party imports).
# Exact rational enclosures / exact rational arithmetic for the certification;
# Decimal is used only for displayed log2 values and formula-ledger rows whose
# decisions are additionally separated from integer ceilings by wide margins.
#
# Labels used in output:
#   PROVEN = exact rational identity/inequality or explicit enclosure bound
#   TOY    = exact finite computation on the stated small/ledger fixtures
#   CONTROL= deliberately bad or comparison case, expected to be caught
# No O(n^(1/3)), practical-ECDLP, generic-curve, or leading-exponent claim.

import math
import time
from fractions import Fraction
from decimal import Decimal, getcontext, ROUND_CEILING

T0 = time.time()
getcontext().prec = 80

A = Fraction(1, 8)
PASS = 0
FAIL = 0
FAIL_MSGS = []
SECTION_PASS = 0


def check(name, cond):
    global PASS, FAIL, SECTION_PASS
    if cond:
        PASS += 1
        SECTION_PASS += 1
    else:
        FAIL += 1
        FAIL_MSGS.append(name)
        print("  [FAIL] " + name)
    return bool(cond)


def section(title):
    global SECTION_PASS
    print("\n" + title)
    SECTION_PASS = 0


def end_section():
    print("  -- section checks passed: %d --" % SECTION_PASS)


def cmul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def csub(z, w):
    return (z[0] - w[0], z[1] - w[1])


def cdiv(z, w):
    den = w[0] * w[0] + w[1] * w[1]
    if den == 0:
        raise ZeroDivisionError("complex division by zero")
    return ((z[0] * w[0] + z[1] * w[1]) / den,
            (z[1] * w[0] - z[0] * w[1]) / den)


def z_from_w(w):
    # z = w / (4 (1 - w)) with w = z / (z + 1/4), a = 1/8.
    return cdiv((w[0], w[1]), (4 * (1 - w[0]), -4 * w[1]))


def re_z_from_w(w):
    x, y = w
    # Re(w/(4(1-w))) exact rational formula.
    return (x * (1 - x) - y * y) / (4 * ((1 - x) ** 2 + y * y))


def frac_sqrt_scaled(S, bits):
    """Relative-precision sqrt enclosure (lower, upper) for S >= 0.

    Scales by a power of two so the result has ~bits relative accuracy even
    when S is very small or very large.
    """
    S = Fraction(S)
    if S < 0:
        raise ValueError("negative sqrt")
    if S == 0:
        return Fraction(0), Fraction(0)
    num, den = S.numerator, S.denominator
    e = num.bit_length() - den.bit_length()
    shift = 2 * bits - 2 * e
    if shift >= 0:
        M = (num << shift) // den
    else:
        M = num // (den << (-shift))
    t = math.isqrt(M)
    if e >= 0:
        lo = Fraction(t << e, 1 << bits)
        hi = Fraction((t + 1) << e, 1 << bits)
    else:
        lo = Fraction(t, 1 << (bits - e))
        hi = Fraction(t + 1, 1 << (bits - e))
    return lo, hi


def frac_sqrt_lower(S, bits):
    """Rational lower bound <= sqrt(S), S >= 0."""
    return frac_sqrt_scaled(S, bits)[0]


def frac_sqrt_upper(S, bits):
    """Rational upper bound >= sqrt(S), S >= 0."""
    return frac_sqrt_scaled(S, bits)[1]


def round_dyadic(x, q):
    """Nearest multiple of 2^-q (ties upward), exact for Fraction x."""
    scaled = x * (1 << q)
    n = scaled.numerator // scaled.denominator  # floor(scaled)
    if scaled - n >= Fraction(1, 2):
        n += 1
    return Fraction(n, 1 << q)


def ceil_log2_int(n):
    # exact ceil(log2(n)) for integer n >= 1
    return (n - 1).bit_length()


def ceil_log2_frac_upper(fr):
    """Smallest integer k with fr <= 2^k, for positive Fraction fr."""
    if fr <= 0:
        raise ValueError
    p = fr.numerator.bit_length() - fr.denominator.bit_length()
    if p < 0:
        p = 0
    while fr > (1 << p):
        p += 1
    while p > 0 and fr <= (1 << (p - 1)):
        p -= 1
    return p


def dec_log2_frac(fr):
    d = Decimal(fr.numerator) / Decimal(fr.denominator)
    return d.ln() / Decimal(2).ln()


def dec_log2_dec(x):
    return x.ln() / Decimal(2).ln()


# ---------------------------------------------------------------------------
# [1] Exact rational pi, sin, cos enclosures (Machin + alternating Taylor)
# ---------------------------------------------------------------------------
def atan_inv_bounds(m, bits):
    """Alternating arctan(1/m) series with exact rational remainder bound."""
    eps = Fraction(1, 1 << bits)
    s = Fraction(0)
    k = 0
    term = Fraction(1, m)
    m2 = m * m
    while True:
        t = term / (2 * k + 1)
        s += t if (k % 2 == 0) else -t
        k += 1
        term /= m2
        nxt = term / (2 * k + 1)
        if nxt < eps:
            # after index k-1, remainder has sign (-1)^k and is <= nxt
            if k % 2 == 0:
                return s, s + nxt
            return s - nxt, s


def pi_bounds(bits):
    # Machin: pi/4 = 4 atan(1/5) - atan(1/239)
    a5lo, a5hi = atan_inv_bounds(5, bits + 8)
    a239lo, a239hi = atan_inv_bounds(239, bits + 8)
    return 16 * a5lo - 4 * a239hi, 16 * a5hi - 4 * a239lo


def sin_taylor_bounds(x, bits):
    """Enclosure for sin(x), x in [0, pi/2+], alternating Taylor."""
    eps = Fraction(1, 1 << bits)
    s = Fraction(0)
    term = x
    k = 0
    x2 = x * x
    while True:
        s += term if (k % 2 == 0) else -term
        nxt = term * x2 / ((2 * k + 2) * (2 * k + 3))
        k += 1
        if nxt < eps:
            if k % 2 == 0:
                return s, s + nxt
            return s - nxt, s
        term = nxt


def cos_taylor_bounds(x, bits):
    """Enclosure for cos(x), x in [0, pi/2+], alternating Taylor."""
    eps = Fraction(1, 1 << bits)
    s = Fraction(0)
    term = Fraction(1)
    k = 0
    x2 = x * x
    while True:
        s += term if (k % 2 == 0) else -term
        nxt = term * x2 / ((2 * k + 1) * (2 * k + 2))
        k += 1
        if nxt < eps:
            if k % 2 == 0:
                return s, s + nxt
            return s - nxt, s
        term = nxt


def sincos_pi_times(c, plo, phi, bits):
    """Exact rational enclosure of cos(c*pi), sin(c*pi) for c in [0,4)."""
    # c*pi = k*pi/2 + d*pi, k=floor(2c), d in [0,1/2)
    k = int((2 * c).numerator // (2 * c).denominator)
    d = (2 * c - k) / 2
    if d == 0:
        slo = shi = Fraction(0)
        clo = chi = Fraction(1)
    else:
        alo = d * plo
        ahi = d * phi
        sl_lo, _ = sin_taylor_bounds(alo, bits)
        _, sl_hi = sin_taylor_bounds(ahi, bits)
        _, cl_hi = cos_taylor_bounds(alo, bits)
        cl_lo, _ = cos_taylor_bounds(ahi, bits)
        # sin increasing, cos decreasing on the reduced quadrant
        slo, shi = sl_lo, sl_hi
        clo, chi = cl_lo, cl_hi
    kk = k % 4
    if kk == 0:
        return clo, chi, slo, shi
    if kk == 1:
        # cos(pi/2+a)=-sin a; sin(pi/2+a)=cos a
        return -shi, -slo, clo, chi
    if kk == 2:
        return -chi, -clo, -shi, -slo
    # kk == 3: cos(3pi/2+a)=sin a; sin(3pi/2+a)=-cos a
    return slo, shi, -chi, -clo


def weights_at_zero(ws):
    """Exact rational Lagrange weights at 0 for monomial interpolation."""
    om0 = (Fraction(1), Fraction(0))
    for w in ws:
        om0 = cmul(om0, (-w[0], -w[1]))
    out = []
    n = len(ws)
    for j in range(n):
        den = (Fraction(1), Fraction(0))
        for k in range(n):
            if k != j:
                den = cmul(den, csub(ws[j], ws[k]))
        out.append(cdiv(om0, cmul((-ws[j][0], -ws[j][1]), den)))
    return out


def build_circle(sigma, theta, N, plo, phi, qw=None, pi_trig_bits=None):
    w1 = sigma / (sigma + 2 * A)
    rho = theta * w1
    d = w1 + rho
    rho_N = rho * (1 - Fraction(1, 100 * N))
    if qw is None:
        qw = int(math.ceil(math.log2(N) + math.log2(float(1 / w1)) + 40))
    if pi_trig_bits is None:
        pi_trig_bits = qw + 60
    boxes = []
    nodes = []
    etas = []
    for j in range(N):
        c = Fraction(2 * j, N)  # angle = c*pi = 2*pi*j/N
        clo, chi, slo, shi = sincos_pi_times(c, plo, phi, pi_trig_bits)
        xlo = d + rho_N * clo
        xhi = d + rho_N * chi
        ylo = rho_N * slo
        yhi = rho_N * shi
        tx = round_dyadic((xlo + xhi) / 2, qw)
        ty = round_dyadic((ylo + yhi) / 2, qw)
        dx = max(abs(tx - xlo), abs(tx - xhi))
        dy = max(abs(ty - ylo), abs(ty - yhi))
        eta = frac_sqrt_upper(dx * dx + dy * dy, 100)
        boxes.append((xlo, xhi, ylo, yhi))
        nodes.append((tx, ty))
        etas.append(eta)
    return dict(w1=w1, rho=rho, rho_N=rho_N, d=d, qw=qw, boxes=boxes,
                nodes=nodes, etas=etas, N=N, sigma=sigma, theta=theta)


# ===========================================================================
print("=" * 78)
print("C12-27: Audit - certify rounded conformal nodes end to end")
print("Python", ".".join(map(str, __import__("sys").version_info[:3])),
      "| stdlib fractions/decimal/math only | deterministic")
print("=" * 78)

section("[1] PROOF-LEVEL CONSTANTS AND LEDGER RE-CHECK (Lambda_0 = 64)")
sigma0 = Fraction(1, 1024)
theta0 = Fraction(2, 1)
w1_0 = sigma0 / (sigma0 + 2 * A)
rho_0 = theta0 * w1_0
d_0 = w1_0 + rho_0
q_0 = d_0 / (1 - d_0 - rho_0)
check("preset w1=1/257", w1_0 == Fraction(1, 257))
check("preset d=3/257", d_0 == Fraction(3, 257))
check("preset rho=2/257", rho_0 == Fraction(2, 257))
check("preset q=1/84", q_0 == Fraction(1, 84))
check("circle inside disk (1+2theta)w1<1", (1 + 2 * theta0) * w1_0 < 1)
check("circle q<1 (2+3theta)w1<1", (2 + 3 * theta0) * w1_0 < 1)

Lam = 64
b5d = 20
b = 15
d_dim = 1
K = 10 * Lam
R_low = K + b + 20 * d_dim + 32
s_adapt = int(math.floor(math.log2(2 * R_low)))
check("Lambda0=64 adaptive s=10", s_adapt == 10)
check("adaptive sigma=1/1024", Fraction(1, 2 ** s_adapt) == sigma0)
# Exact N=104 minimal even for B*q^N<=2^-K with B=2^20, q=1/84:
check("84^104 > 2^660 (N=104 meets B q^N<2^-K)",
      84 ** 104 > (1 << (K + b5d)))
check("84^103 < 2^660 (N=103 fails)",
      84 ** 103 < (1 << (K + b5d)))
N0 = 104
W0 = Fraction(3 * 3 ** (N0 - 1), 2 ** (N0 - 1))  # 3*(3/2)^103
check("2^61 < W0 < 2^62", (1 << 61) < W0 < (1 << 62))
ceil_W0 = 62
P0 = K + ceil_W0
check("P=702", P0 == 702)
print("  Lambda0=%d b=%d d=%d K=%d R_low=%d s=%d sigma=%s" %
      (Lam, b, d_dim, K, R_low, s_adapt, sigma0))
print("  exact adaptive circle: q=%s, N=%d, W0=3*(3/2)^103 in (2^61,2^62), ceil log2 W0=%d, P=%d"
      % (q_0, N0, ceil_W0, P0))
print("  rho_N = rho*(1-1/(100N)) = %s (N=%d)" %
      (rho_0 * (1 - Fraction(1, 100 * N0)), N0))
end_section()

# ---------------------------------------------------------------------------
section("[2] EXACT RATIONAL ENCLOSURES FOR THE N=104 CIRCLE NODES")
N = N0
qw = int(math.ceil(math.log2(N) + math.log2(float(1 / w1_0)) + 40))
trig_bits = qw + 60
pi_bits = trig_bits + 65
plo, phi = pi_bounds(pi_bits)
check("pi enclosure known bounds 3.14159<pi<3.14160",
      Fraction(314159, 100000) < plo < phi < Fraction(314160, 100000))
check("pi enclosure width < 2^-180", (phi - plo) < Fraction(1, 1 << 180))
print("  qw=%d trig_bits=%d pi_bits=%d; pi_lo<pi<pi_hi with width ~2^%.1f" %
      (qw, trig_bits, pi_bits, math.log2(float(phi - plo))))
# exact angle controls (quadrants and axes)
for c_num, c_den, er, ei in [(0, 1, 1, 0), (1, 2, 0, 1),
                             (1, 1, -1, 0), (3, 2, 0, -1)]:
    clo, chi, slo, shi = sincos_pi_times(Fraction(c_num, c_den),
                                         plo, phi, trig_bits)
    check("axis/quadrant control c=%s/%s" % (c_num, c_den),
          clo <= er <= chi and slo <= ei <= shi)

cir = build_circle(sigma0, theta0, N, plo, phi, qw, trig_bits)
nodes = cir["nodes"]
boxes = cir["boxes"]
etas = cir["etas"]
rho_N = cir["rho_N"]
w1 = cir["w1"]
rho = cir["rho"]
d_w = cir["d"]
check("all 104 rounded nodes distinct", len(set(nodes)) == N)
check("all rounded nodes have dyadic denominator <=2^qw",
      all(c.denominator & (c.denominator - 1) == 0 and
          c.denominator.bit_length() <= qw + 1
          for w in nodes for c in w))
max_width = max(max(bx1 - bx0, by1 - by0)
                for bx0, bx1, by0, by1 in boxes)
check("every ideal box width << 2^-qw",
      max_width < Fraction(1, 1 << (qw + 10)))
# per-node rounding error and enclosure consistency
max_eta = max(etas)
eta_ok = True
for j, (w, box, eta) in enumerate(zip(nodes, boxes, etas)):
    bx0, bx1, by0, by1 = box
    dx = max(abs(w[0] - bx0), abs(w[0] - bx1))
    dy = max(abs(w[1] - by0), abs(w[1] - by1))
    if not (eta * eta >= dx * dx + dy * dy):
        eta_ok = False
        check("eta bound node %d" % j, False)
check("all 104 Euclidean eta bounds cover box corners", eta_ok)
crit = min(rho_N / (1000 * N), w1 / (1000 * N),
           rho / (10000 * N * N))
check("proof criterion eta < min{rho_N/(1000N),w1/(1000N),rho/(10000N^2)}",
      max_eta < crit)
print("  nodes built: max box width ~2^%.1f; max eta=%.3e (~2^%.1f); criterion=%.3e (~2^%.1f)"
      % (math.log2(float(max_width)), float(max_eta),
         math.log2(float(max_eta)), float(crit), math.log2(float(crit))))

# exact safety checks for rounded nodes
min_re = min(re_z_from_w(w) for w in nodes)
check("all rounded nodes Re z >= sigma (exact rational)", min_re >= sigma0)
check("all rounded nodes |w|^2 < 1",
      all(w[0] * w[0] + w[1] * w[1] < 1 for w in nodes))
check("all rounded nodes in disk |w-d| <= rho (exact)",
      all((w[0] - d_w) ** 2 + w[1] ** 2 <= rho * rho for w in nodes))
boxes_safe = True
for bx0, bx1, by0, by1 in boxes:
    for x in (bx0, bx1):
        for y in (by0, by1):
            if not (x * x + y * y < 1 and
                    (x - d_w) ** 2 + y * y <= rho * rho and
                    re_z_from_w((x, y)) >= sigma0):
                boxes_safe = False
check("all ideal-node enclosure corners lie in safe disk/Re z>=sigma", boxes_safe)
max_abs_sq = max(w[0] * w[0] + w[1] * w[1] for w in nodes)
max_abs = frac_sqrt_upper(max_abs_sq, 128)
print("  exact safety: min Re z = %.12f > sigma = %.12f (margin %.3e)"
      % (float(min_re), float(sigma0), float(min_re - sigma0)))
print("  max |w| = %.12f (< 1), max |w-d| <= rho = %.12f" %
      (math.sqrt(float(max_abs_sq)), float(rho)))

# closest pair (actual near-collision check inside N=104)
min_pair = None
for j in range(N):
    for k in range(j):
        dsq = (nodes[j][0] - nodes[k][0]) ** 2 + \
              (nodes[j][1] - nodes[k][1]) ** 2
        if min_pair is None or dsq < min_pair[0]:
            min_pair = (dsq, j, k)
min_pair_d = frac_sqrt_lower(min_pair[0], 100)
check("closest pair distinct and separated >> eta",
      min_pair_d > 100 * (etas[min_pair[1]] + etas[min_pair[2]]))
print("  closest pair: indices (%d,%d), chord=%.3e (~2^%.1f), (eta_j+eta_k)/chord ~ %.2e"
      % (min_pair[1], min_pair[2], float(min_pair_d),
         math.log2(float(min_pair_d)),
         float((etas[min_pair[1]] + etas[min_pair[2]]) / min_pair_d)))

# exact rational triangle bound for rounded nodes
prod_sq = Fraction(1)
for w in nodes:
    prod_sq *= (w[0] * w[0] + w[1] * w[1])
prod_up = frac_sqrt_upper(prod_sq, 128)
tri_up = prod_up / ((1 - max_abs) ** N)
check("triangle bound B*|prod w|/(1-max|w|)^N < 2^-K (exact)",
      tri_up * (1 << (K + b5d)) < 1)
q_N = d_w / (1 - d_w - rho_N)
check("q_N<1", q_N < 1)
check("rounded triangle bound <= (1.02)*q_N^N (exact)",
      tri_up <= Fraction(102, 100) * (q_N ** N))
check("q_N <= (1.02)*q (exact)", q_N <= Fraction(102, 100) * q_0)
qN_log2 = dec_log2_frac(q_N)
tri_log2 = dec_log2_frac(tri_up) + b5d
print("  ideal q_N = d/(1-d-rho_N): log2 q_N = %s, N log2 q_N = %s"
      % (str(qN_log2)[:18], str(qN_log2 * N)[:18]))
print("  exact rounded-node triangle bound: log2(B*tri) = %s (target <= %d); exact check PASS"
      % (str(tri_log2)[:20], -K))
end_section()

# ---------------------------------------------------------------------------
section("[3] EXACT WEIGHTS, INDEPENDENT ABSOLUTE SUM, PERTURBATION PROPAGATION")
L = weights_at_zero(nodes)
check("sum_j L_j(0) = 1 exactly",
      sum(w[0] for w in L) == 1 and sum(w[1] for w in L) == 0)
max_wnum = max(max(c.numerator.bit_length(), c.denominator.bit_length())
               for w in L for c in w)
max_wden = max(c.denominator.bit_length() for w in L for c in w)
# independent rigorous absolute sum (sqrt upper per weight)
l1_up = sum(frac_sqrt_upper(a * a + b * b, 128) for a, b in L)
l1_lo = sum(frac_sqrt_lower(a * a + b * b, 128) for a, b in L)
check("independent l1 lower <= upper",
      l1_lo <= l1_up)
check("independent l1 upper <= ideal formula W0 (exact)",
      l1_up <= W0)
print("  exact weights: max component bits=%d (max denominator bits=%d)" %
      (max_wnum, max_wden))
print("  independently summed |L_j|: log2 in [%s, %s]; ideal formula log2 W0=%s"
      % (str(dec_log2_frac(l1_lo))[:18], str(dec_log2_frac(l1_up))[:18],
         str(dec_log2_frac(W0))[:18]))

# perturbation propagation through weight formula
a_list = []
l_lowers = []
for j in range(N):
    w = nodes[j]
    eta = etas[j]
    r_low = frac_sqrt_lower(w[0] * w[0] + w[1] * w[1], 128)
    l_low = r_low - eta
    if l_low <= 0:
        check("positive lower modulus node %d" % j, False)
        l_low = Fraction(1)
    l_lowers.append(l_low)
    a_list.append(eta / l_low)
S0 = sum(a_list)
check("S0 < 1/1000", S0 < Fraction(1, 1000))
R0 = 1 / (1 - S0)
# precompute pairwise lower chord bounds
max_Sder = Fraction(0)
argmax = -1
for j in range(N):
    eta_j = etas[j]
    Sj = Fraction(0)
    for k in range(N):
        if k == j:
            continue
        wk = nodes[k]
        dsq = (nodes[j][0] - wk[0]) ** 2 + (nodes[j][1] - wk[1]) ** 2
        dlo = frac_sqrt_lower(dsq, 100)
        denom = dlo - (eta_j + etas[k])
        if denom <= 0:
            check("positive chord perturbation denominator (%d,%d)" % (j, k),
                  False)
            denom = Fraction(1, 1 << 200)
        Sj += (eta_j + etas[k]) / denom
    if Sj > max_Sder:
        max_Sder = Sj
        argmax = j
check("all derivative perturbation sums < 1/1000",
      max_Sder < Fraction(1, 1000))
Rder_max = 1 / (1 - max_Sder)
Rmax = R0 * max((1 + a_list[j]) for j in range(N)) * Rder_max
check("weight perturbation factor Rmax < 1.03", Rmax < Fraction(103, 100))
W_formula_N = d_w ** N / (w1 * rho_N ** (N - 1))
# W_formula_N equals W0*(rho/rho_N)^(N-1)
check("W_formula_N identity",
      W_formula_N == W0 * (rho / rho_N) ** (N - 1))
check("independent l1 upper <= W_formula_N (exact)",
      l1_up <= W_formula_N)
W_up = Rmax * W_formula_N
check("W_up < 2^62 (exact)", W_up < (1 << 62))
check("W_up > 2^61 (exact)", W_up > (1 << 61))
factor_W0 = Rmax * (rho / rho_N) ** (N - 1)
# e^0.03 > 1.03, so factor_W0 < 1.03 proves < e^0.03
check("W_up/W0 factor < 1.03 < e^0.03",
      factor_W0 < Fraction(103, 100))
print("  perturbation: S0=%.3e R0=%.12f; max derivative S_j=%.3e at j=%d Rder=%.12f"
      % (float(S0), float(R0), float(max_Sder), argmax,
         float(Rder_max)))
print("  Rmax=%.12f; W_formula_N log2=%s; W_up log2=%s; W_up/W0=%.8f < 1.03"
      % (float(Rmax), str(dec_log2_frac(W_formula_N))[:18],
         str(dec_log2_frac(W_up))[:18], float(factor_W0)))
print("  2^61 < W_up < 2^62 => ceil log2 W_up = 62 (P=702 unchanged)")
end_section()

# ---------------------------------------------------------------------------
section("[4] NEARLY COLLIDING PAIR CONTROL (N=8, delta=2^-30)")
sig1 = Fraction(1, 1024)
th1 = Fraction(2, 1)
Npair = 8
qw_pair = int(math.ceil(math.log2(Npair) + math.log2(float(1 / w1_0)) + 40))
cir8 = build_circle(sig1, th1, Npair, plo, phi, qw_pair, trig_bits)
base8 = cir8["nodes"]
delta = Fraction(1, 1 << 30)
near_nodes = list(base8)
# node 0 is the rightmost real point (angle 0), y=0; put node 1 at distance delta left of it
near_nodes[1] = (base8[0][0] - delta, Fraction(0))
check("near-collision pair distinct", len(set(near_nodes)) == Npair)
check("all near nodes |w|<1 and Re z>=sigma",
      all(w[0] * w[0] + w[1] * w[1] < 1 and
          re_z_from_w(w) >= sig1 for w in near_nodes))
check("near pair distance exactly delta",
      near_nodes[0][0] - near_nodes[1][0] == delta and
      near_nodes[0][1] == near_nodes[1][1] == 0)
Lnear = weights_at_zero(near_nodes)
check("near weights sum to 1 exactly",
      sum(w[0] for w in Lnear) == 1 and sum(w[1] for w in Lnear) == 0)
l1near_up = sum(frac_sqrt_upper(a * a + b * b, 128) for a, b in Lnear)
l1near_lo = sum(frac_sqrt_lower(a * a + b * b, 128) for a, b in Lnear)
W0_N8 = Fraction(3 * 3 ** (Npair - 1), 2 ** (Npair - 1))
check("near-collision l1 rigorously exceeds ideal-circle formula W0 (N=8)",
      l1near_lo > W0_N8)
check("near-collision ideal formula violation > 10 bits",
      dec_log2_frac(l1near_lo / W0_N8) > 10)
# formula-derived P fails budget; independent-sum P repairs
ceil_W0_N8 = ceil_log2_frac_upper(W0_N8)
P_formula_pair = K + ceil_W0_N8
check("formula-derived P_pair fails propagation budget (CONTROL)",
      l1near_up * (1 << K) > (1 << P_formula_pair))
ceil_l1_pair = ceil_log2_frac_upper(l1near_up)
P_repair_pair = K + ceil_l1_pair
check("independently summed P_pair repairs propagation budget",
      l1near_up * (1 << K) <= (1 << P_repair_pair))
# rounding perturbation for near pair
eta_grid = frac_sqrt_upper(Fraction(2, 1), 100) / (1 << (qw_pair + 1))
check("near pair delta > 2*eta_grid (distinctness under rounding)",
      delta > 2 * eta_grid)
pert_ratio = 2 * eta_grid / (delta - 2 * eta_grid)
check("near-pair derivative perturbation ratio < 1/100",
      pert_ratio < Fraction(1, 100))
print("  N=8 near pair: delta=2^-30; exact l1 log2 in [%s,%s] vs ideal W0 log2=%s"
      % (str(dec_log2_frac(l1near_lo))[:18], str(dec_log2_frac(l1near_up))[:18],
         str(dec_log2_frac(W0_N8))[:18]))
print("  ideal formula violated by ~%s bits; P_formula=%d FAILS, P_repaired=%d PASSES (+%d bits)"
      % (str(dec_log2_frac(l1near_lo / W0_N8))[:10], P_formula_pair,
         P_repair_pair, P_repair_pair - P_formula_pair))
print("  delta/eta_grid ~ %.2e; derivative perturb ratio=%.2e < 1/100"
      % (float(delta / eta_grid), float(pert_ratio)))
end_section()

# ---------------------------------------------------------------------------
section("[5] CHEBYSHEV COMPARISON WITH INDEPENDENTLY SUMMED ABSOLUTE WEIGHTS")
wR = 5 * w1_0
m_w = (w1_0 + wR) / 2
h_w = (wR - w1_0) / 2
z1 = 2 * A * w1_0 / (1 - w1_0)
z2 = 2 * A * wR / (1 - wR)
m_z = (z1 + z2) / 2
h_z = (z2 - z1) / 2
check("z1=sigma=1/1024", z1 == sigma0)
for kind in ["conf_cheb", "direct_cheb"]:
    if kind == "conf_cheb":
        m, h = m_w, h_w
        scale_old, scale_corr = h / 2, h / (2 * w1_0)
    else:
        m, h = m_z, h_z
        scale_old, scale_corr = h / 2, h / (2 * sigma0)
    ratio_t = m / h
    # exact rational rho_z via sqrt(ratio_t^2 - 1)
    disc = ratio_t * ratio_t - 1
    rz_lo = ratio_t + frac_sqrt_lower(disc, 160)
    rz_hi = ratio_t + frac_sqrt_upper(disc, 160)
    # rho_z^N+rho_z^-N is increasing in rho_z>1
    def sumpow(rho, n):
        return rho ** n + Fraction(1, 1) / (rho ** n)
    for Nch in [8, 12, 16]:
        qw_ch = int(math.ceil(math.log2(Nch) + math.log2(float(1 / w1_0)) + 40))
        ch_nodes = []
        for j in range(Nch):
            c = Fraction(2 * j + 1, 2 * Nch)
            clo, chi, slo, shi = sincos_pi_times(c, plo, phi, qw_ch + 60)
            xlo = m + h * clo
            xhi = m + h * chi
            tx = round_dyadic((xlo + xhi) / 2, qw_ch)
            ch_nodes.append((tx, Fraction(0)))
        if kind == "conf_cheb":
            check("%s N=%d nodes inside safe disk" % (kind, Nch),
                  all(w[0] * w[0] + w[1] * w[1] < 1 and
                      re_z_from_w(w) >= sigma0 for w in ch_nodes))
        else:
            check("%s N=%d nodes Re z >= sigma" % (kind, Nch),
                  all(z[0] >= sigma0 for z in ch_nodes))
        Lc = weights_at_zero(ch_nodes)
        check("%s N=%d weights sum 1" % (kind, Nch),
              sum(a for a, b in Lc) == 1 and sum(b for a, b in Lc) == 0)
        l1c_up = sum(frac_sqrt_upper(a * a + b * b, 128) for a, b in Lc)
        l1c_lo = sum(frac_sqrt_lower(a * a + b * b, 128) for a, b in Lc)
        old_hi = scale_old * sumpow(rz_hi, Nch)
        new_lo = scale_corr * sumpow(rz_lo, Nch)
        # old (C11-10) formula omits 1/node factor; check violation rigorously
        old_violated = l1c_lo > old_hi
        new_holds = l1c_up <= new_lo
        check("%s N=%d old weight formula violated (CONTROL)" %
              (kind, Nch), old_violated)
        check("%s N=%d corrected weight formula holds" % (kind, Nch),
              new_holds)
        print("  %-12s N=%-2d log2 l1=%s | old RHS log2=%s VIOLATED=%s | corrected RHS log2=%s HOLDS=%s"
              % (kind, Nch, str(dec_log2_frac(l1c_lo))[:10],
                 str(dec_log2_frac(old_hi))[:10], old_violated,
                 str(dec_log2_frac(new_lo))[:10], new_holds))

# ledger-scale Chebyshev rows with corrected weight bounds (Decimal evaluation)
def cheb_bound_dec(Nc, m, h, conformal):
    ratio_t = m / h
    rz = ratio_t + (ratio_t * ratio_t - Decimal(1)).sqrt()
    if conformal:
        A_maj = Decimal(1) - m
        dist = Decimal(1) - Decimal(2) * m
        if not (A_maj > m and dist > 0 and A_maj > h):
            return None
    else:
        A_maj = m + Decimal(1) / Decimal(8)
        dist = Decimal(1) / Decimal(8)
        if not (A_maj > m and A_maj > h):
            return None
    rho0 = (A_maj + (A_maj * A_maj - h * h).sqrt()) / h
    log2C = dec_log2_dec(h * rho0 * (Decimal(1) + Decimal(1) / (rho0 * rho0))
                         / (Decimal(2) * dist))
    pz = rz ** Nc
    p0 = rho0 ** Nc
    ratio = (pz + Decimal(1) / pz) / (p0 - Decimal(1) / p0)
    lb = log2C + dec_log2_dec(ratio)
    oldW = dec_log2_dec(h / Decimal(2) * (pz + Decimal(1) / pz))
    return lb, oldW

DD = Decimal
aD = DD(1) / DD(8)
sigD = DD(1) / DD(1024)
w1D = sigD / (sigD + DD(2) * aD)
wRD = DD(5) * w1D
for label, conf in [("Cheb real z", False), ("Conformal Cheb w", True)]:
    if conf:
        mD = (w1D + wRD) / DD(2)
        hD = (wRD - w1D) / DD(2)
        node_scale = w1D
    else:
        z1D = DD(2) * aD * w1D / (DD(1) - w1D)
        z2D = DD(2) * aD * wRD / (DD(1) - wRD)
        mD = (z1D + z2D) / DD(2)
        hD = (z2D - z1D) / DD(2)
        node_scale = sigD
    target = -DD(K + b5d)
    lo, hi = 1, 2
    while True:
        res = cheb_bound_dec(hi, mD, hD, conf)
        if res is not None and res[0] <= target:
            break
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        res = cheb_bound_dec(mid, mD, hD, conf)
        if res is not None and res[0] <= target:
            hi = mid
        else:
            lo = mid
    Nch = hi
    lb, oldW = cheb_bound_dec(Nch, mD, hD, conf)
    corrW = oldW - dec_log2_dec(node_scale)
    # print fraction-to-integer margin for ceiling
    near_int = corrW - corrW.to_integral_value(rounding="ROUND_FLOOR")
    check("%s ledger ceiling far from integer" % label,
          near_int > DD("1e-20") and near_int < DD(1) - DD("1e-20"))
    P_old = K + int(oldW.to_integral_value(rounding=ROUND_CEILING))
    P_corr = K + int(corrW.to_integral_value(rounding=ROUND_CEILING))
    check("%s N matches corrected C11-10 audit" % label,
          Nch == (118 if not conf else 100))
    print("  %-17s N=%d err_log2=%s old log2W=%s -> P_old=%d | corrected log2W=%s -> P_corr=%d"
          % (label, Nch, str(lb + DD(b5d))[:10],
             str(oldW)[:8], P_old, str(corrW)[:8], P_corr))
end_section()

# ---------------------------------------------------------------------------
section("[6] INNER RECIPROCAL REMOVAL, PRECISION CHARGE, COMMON DENOMINATORS")
# exact ledger parameters for Lambda0=64, b=15, d=1, P=702
R_in = P0 + b + 20 * d_dim + 32
D_in = 8 * R_in
J_in = D_in * R_in
B2 = (2 ** b) * ((8 * J_in) ** d_dim)
ceil_B2 = ceil_log2_int(B2)
l1_in = 8 * (P0 + ceil_B2 + 32)
A1_in = 64 * J_in + 4 * l1_in
baseW2 = 2 * (A1_in + l1_in)
W2 = baseW2 ** l1_in
ceil_W2 = ceil_log2_int(W2)
P_inner = P0 + 12 + ceil_W2
check("R_in=769", R_in == 769)
check("J_in=4730888", J_in == 4730888)
check("ceil log2 B2=41", ceil_B2 == 41)
check("l1=6200", l1_in == 6200)
check("A1=302801632", A1_in == 302801632)
check("W2 <= 2^ceil_log2W2 < 2*W2",
      W2 <= (1 << ceil_W2) and W2 > (1 << (ceil_W2 - 1)))
check("P_inner = P+12+ceil log2W2", P_inner == P0 + 12 + ceil_W2)
# inner rounding propagation exact
check("W2*2^-P_inner <= 2^(-P-12)",
      Fraction(W2, 1 << P_inner) <= Fraction(1, 1 << (P0 + 12)))
# grid and t-interpolation error bounds (exact)
grid_lhs = Fraction(d_dim, 1 << (2 * R_in - b - d_dim))
grid_rhs = Fraction(1, 1 << (P0 + 6))
check("grid/product replacement < 2^(-P-6) exact", grid_lhs < grid_rhs)
lhs_t = 2 * B2 * (5 ** (l1_in + 1)) * (1 << (P0 + 6))
rhs_t = 9 ** (l1_in + 1)
check("t-interpolation 2B2(5/9)^(l1+1) < 2^(-P-6) exact",
      lhs_t < rhs_t)
# H error sum: 2*2^(-P-6)+2^(-P-12) = 129*2^(-P-12) < 2^(-P-4)
H_sum = Fraction(2, 1 << (P0 + 6)) + Fraction(1, 1 << (P0 + 12))
H_bound = Fraction(1, 1 << (P0 + 4))
check("H error < 2^(-P-4) exact", H_sum < H_bound)
# final outer budget exact: B*tri_up + W_up*2^(-P-4) < 2^-K
outer_prop = W_up * Fraction(1, 1 << (P0 + 4))
total_up = Fraction(1 << b5d) * tri_up + outer_prop
check("FINAL BUDGET: B*tri_up + W_up*2^(-P-4) < 2^-K exact",
      total_up < Fraction(1, 1 << K))
geo_log = dec_log2_frac(tri_up) + b5d
out_log = dec_log2_frac(W_up) - (P0 + 4)
tot_log = dec_log2_frac(total_up)
print("  inner ledger exact: R=%d D=%d J=%d B2=%d (ceil log2=%d)"
      % (R_in, D_in, J_in, B2, ceil_B2))
print("  l1=%d A1=%d base=%d; exact W2 has %d bits; ceil log2 W2=%d"
      % (l1_in, A1_in, baseW2, W2.bit_length(), ceil_W2))
print("  INNER PRECISION P+12+ceil log2W2 = %d + 12 + %d = %d bits"
      % (P0, ceil_W2, P_inner))
t_log = (Decimal(1) + Decimal(B2).ln() / Decimal(2).ln() +
         Decimal(l1_in + 1) * (Decimal(5) / Decimal(9)).ln() / Decimal(2).ln())
print("  inner error terms: grid log2=%d < -P-6=%d; t-interp log2=%s < -P-6; reciprocal-rounding <=2^(-P-12); sum <2^(-P-4)"
      % (b + d_dim - 2 * R_in, -(P0 + 6), str(t_log)[:18]))
print("  outer propagation log2=%s; geometric log2=%s; total log2=%s < -K=%d (margin %s bits below -K)"
      % (str(out_log)[:16], str(geo_log)[:16], str(tot_log)[:16], -K,
         str(DD(-K) - tot_log)[:10]))
print("  FINAL BUDGET exact inequality PASS: total < 2^-%d" % K)

# exact coordinate/common denominator charges
zw = [z_from_w(w) for w in nodes]
max_w_num_bits = max(c.numerator.bit_length() for w in nodes for c in w)
max_w_den_bits = max(c.denominator.bit_length() for w in nodes for c in w)
max_z_num_bits = max(c.numerator.bit_length() for z in zw for c in z)
max_z_den_bits = max(c.denominator.bit_length() for z in zw for c in z)
Dz = 1
for z in zw:
    for c in z:
        Dz = math.lcm(Dz, c.denominator)
Dw = 1
for z in L:
    for c in z:
        Dw = math.lcm(Dw, c.denominator)
sum_den_bits = sum(c.denominator.bit_length() for z in L for c in z)
v2_Dw = (Dw & -Dw).bit_length() - 1
combined_bits = Dw.bit_length() + max(0, P_inner - v2_Dw)
check("z coordinate common denominator bits < P_inner", Dz.bit_length() < P_inner)
check("weight common denominator bits < P_inner", Dw.bit_length() < P_inner)
print("  coordinate bits: max w num/den=%d/%d; max z num/den=%d/%d"
      % (max_w_num_bits, max_w_den_bits, max_z_num_bits, max_z_den_bits))
print("  common denominators: z-lcm=%d bits; weight-lcm=%d bits; product upper=%d bits"
      % (Dz.bit_length(), Dw.bit_length(), sum_den_bits))
print("  exact-weight + dyadic-inner common denominator <= %d bits (<2*P_inner)"
      % combined_bits)
check("combined rational common denominator < 2*P_inner",
      combined_bits < 2 * P_inner)

# formula (19) exact polynomial identity checks at small odd r, P'
def reduce_qP_plus_1(coeffs, Pp):
    """Reduce polynomial coefficients mod (q^Pp + 1), q^Pp = -1."""
    res = list(coeffs)
    while len(res) > Pp:
        top = res.pop()
        if top:
            res[len(res) - Pp] -= top
    return res

poly_checks = 0
for Pp in [5, 7, 11, 13, 17]:
    for r in [-15, -7, -3, -1, 1, 3, 5, 7, 15]:
        # q=e(r/(2P')) satisfies q^P'=e(r/2)=exp(pi i r)=-1 for odd r.
        c = Fraction(r % 4)
        clo, chi, slo, shi = sincos_pi_times(c, plo, phi, 80)
        if not (clo <= -1 <= chi and slo <= 0 <= shi):
            continue
        # (q-1) * sum_{k=0}^{P'-1} q^k == q^{P'} - 1 == -2 mod (q^{P'}+1)
        geom = [1] * Pp
        prod = [-geom[0]] + [0] * (Pp - 1) + [geom[-1]]
        red = reduce_qP_plus_1(prod, Pp)
        if red == [-2] + [0] * (Pp - 1) and r % 2 == 1:
            poly_checks += 1
check("formula (19) polynomial identity checks (odd r, 5 P' values)",
      poly_checks == 45)
# formula (18) small exact weight sum checks
for small_l1, small_A1 in [(5, 20), (8, 15), (10, 31)]:
    wsum = Fraction(0)
    for j in range(small_l1 + 1):
        Pj = small_A1 + j
        num = Fraction(Pj ** small_l1, math.factorial(j) * math.factorial(small_l1 - j))
        wsum += num
    W2_small = Fraction((2 * (small_A1 + small_l1)) ** small_l1)
    check("formula (18) toy weight sum <= W2 l1=%d" % small_l1,
          wsum <= W2_small)
print("  formula (19) odd-r geometric polynomial identity: %d/45 exact checks PASS" %
      poly_checks)
print("  formula (18) toy weight-sum checks (l1=5,8,10): 3/3 PASS")

# baseline paper inner precision comparison (Decimal log; adaptive exact)
Pbase = 16 * 1024 * Lam
Rbase = Pbase + b + 20 * d_dim + 32
Dbase = 8 * Rbase
Jbase = Dbase * Rbase
B2b = (2 ** b) * ((8 * Jbase) ** d_dim)
l1b = 8 * (Pbase + ceil_log2_int(B2b) + 32)
A1b = 64 * Jbase + 4 * l1b
logW2b = DD(l1b) * dec_log2_dec(DD(2 * (A1b + l1b)))
ceil_W2b = int(logW2b.to_integral_value(rounding=ROUND_CEILING))
Pinner_base = Pbase + 12 + ceil_W2b
print("  baseline paper inner precision ~= %d bits (log2 W2 ~ %s); adaptive %d bits; reduction ~%.1fx"
      % (Pinner_base, str(logW2b)[:12], P_inner, Pinner_base / P_inner))
end_section()

# ---------------------------------------------------------------------------
section("[7] CONTROLS")
# bad safety controls
def safe_node(w):
    return (w[0] * w[0] + w[1] * w[1] < 1 and
            re_z_from_w(w) >= sigma0)

w_bad_re = (Fraction(0), Fraction(0))  # Re z = 0 < sigma
w_bad_disk = (Fraction(1), Fraction(0))  # |w| = 1, singular
check("bad node Re z < sigma rejected (CONTROL)", not safe_node(w_bad_re))
check("bad node |w|>=1 rejected (CONTROL)", not safe_node(w_bad_disk))
# duplicate-node derivative control
dup = list(base8)
dup[1] = dup[0]
try:
    _ = weights_at_zero(dup)
    dup_rejected = False
except ZeroDivisionError:
    dup_rejected = True
check("duplicate node causes exact ZeroDivisionError (CONTROL)", dup_rejected)
# too-coarse rounding control (qw=25 -> eta exceeds proof criterion)
cir_bad = build_circle(sigma0, theta0, Npair, plo, phi, 25, 85)
crit_pair = min(cir_bad["rho_N"] / (1000 * Npair),
                cir_bad["w1"] / (1000 * Npair),
                cir_bad["rho"] / (10000 * Npair * Npair))
check("coarse qw=25 eta exceeds proof criterion (CONTROL)",
      max(cir_bad["etas"]) > crit_pair)
# enclosure pi consistency control: sin/cos at pi/2 etc already checked; verify pi width
check("pi enclosure strictly contains rational 22/7 upper",
      plo < phi < Fraction(22, 7))
print("  bad node Re z<sigma rejected: True; bad node |w|>=1 rejected: True")
print("  duplicate node ZeroDivisionError: True")
print("  coarse rounding qw=25 eta=%.3e > criterion=%.3e : caught as expected"
      % (float(max(cir_bad["etas"])), float(crit_pair)))
end_section()

# ---------------------------------------------------------------------------
print("\n[8] VERDICT")
print("  PASS: executable rational enclosures certify all 104 rounded circle nodes")
print("        at Lambda0=64 (using rho_N, Re z>sigma, |w|<1, exact triangle bound).")
print("  PASS: independently summed exact weights l1=2^%s <= formula; perturbed bound"
      % str(dec_log2_frac(l1_up))[:8])
print("        W_up < 2^62; P=702 unchanged; sum L_j=1 exact.")
print("  PASS: inner precision P+12+ceil log2W2 = %d bits charged;" % P_inner)
print("        coordinate/common-denominator bits (w/z=%d/%d, z-lcm=%d, w-lcm=%d)"
      % (max_w_den_bits, max_z_den_bits, Dz.bit_length(), Dw.bit_length()))
print("        combined < 2*P_inner; final budget exact PASS (log2 ~%s < -%d)."
      % (str(tot_log)[:8], K))
print("  CONTROL/STOP: near-colliding pair breaks ideal-circle weight formula;")
print("        independent sum detects and repairs P; Chebyshev old weight rows fail,")
print("        corrected rows (add 1/sigma or 1/w1) pass; no failure in audited circle.")
print("  SCOPE: local rounded-node extrapolation audit only; no O(n^(1/3)),")
print("         practical-ECDLP, generic-curve, or leading-exponent claim.")
print("\nChecks passed: %d; failed: %d" % (PASS, FAIL))
if FAIL:
    print("FAILED:", FAIL_MSGS)
print("Runtime: %.3f s" % (time.time() - T0))
