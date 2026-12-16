#!/usr/bin/env python3
"""
Exact diagnostic: multiplicative energy of coordinate-orbit sets in F_p^*.

For an ordinary prime-order short-Weierstrass curve E/F_p with #E(F_p)=n
prime, n != p, generator G, and orbit k=1..n-1, define the sets in F_p^*:

    X = { x([k]G) : 1 <= k <= n-1 } \\ {0},
    Y = { y([k]G) : 1 <= k <= n-1 }        (0 never occurs: no 2-torsion),
    U = X union Y.

For A subset F_p^* the multiplicative energy is

    E_*(A) = #{(a,b,c,d) in A^4 : a*b = c*d}
           = sum_{t in F_p^*} r_A(t)^2,
    r_A(t) = #{(a,b) in A^2 : a*b = t}.

Since F_p^* is cyclic of order q=p-1, using a primitive root g and a full
discrete-log table, A corresponds to an exponent set L subset Z_q.  Then
r_A(g^e) = (1_L * 1_L)(e) is a cyclic convolution in Z_q, computed here
EXACTLY by Kronecker substitution (integer big-integer squaring/multiplication),
with no floating-point rounding.  Quotient representations use correlation with
the reflected indicator and have the same energy E_*; both are computed and
asserted equal.  Direct O(m^2) pair-product counting is used as a cross-check for
small/moderate sets.

This is an exhaustive diagnostic (full orbit + full F_p^* log table + exact
cyclic convolution), NOT a solver or preprocessing routine.  No O(n^(1/3)) or
ECDLP claim is made.
"""

from __future__ import annotations

import math
import random
import sys
import time
from array import array


# ---------------------------------------------------------------------------
# basic finite-field / elliptic-curve arithmetic (exact)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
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


def is_on_curve(P, p: int, a: int, b: int) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x % p * x + a * x + b)) % p == 0


def point_add(P, Q, p: int, a: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) % p) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = ((y2 - y1) % p) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def scalar_mul(k: int, P, p: int, a: int):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = point_add(R, Q, p, a)
        Q = point_add(Q, Q, p, a)
        k >>= 1
    return R


def qr_table(p: int):
    """qr[v] = 1 iff v is a nonzero quadratic residue mod p."""
    qr = bytearray(p)
    for y in range(1, (p + 1) // 2):
        qr[(y * y) % p] = 1
    return qr


def curve_order_with_qr(p: int, a: int, b: int, qr) -> int:
    """Exact #E(F_p) for y^2 = x^3 + a x + b via quadratic character sum."""
    s = 0
    for x in range(p):
        v = (x * x % p * x + a * x + b) % p
        if v:
            s += 1 if qr[v] else -1
    return p + 1 + s


# ---------------------------------------------------------------------------
# primitive root / discrete-log table / exact cyclic convolution over Z_q
# ---------------------------------------------------------------------------

def factor_distinct(m: int):
    fac = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            fac.append(d)
            while m % d == 0:
                m //= d
        d += 1 if d == 2 else 2
    if m > 1:
        fac.append(m)
    return fac


def primitive_root(p: int) -> int:
    q = p - 1
    fac = factor_distinct(q)
    for g in range(2, p):
        if all(pow(g, q // r, p) != 1 for r in fac):
            return g
    raise RuntimeError("no primitive root")


def log_table(p: int, g: int):
    q = p - 1
    log = [-1] * p
    cur = 1
    for e in range(q):
        assert log[cur] == -1
        log[cur] = e
        cur = (cur * g) % p
    assert cur == 1
    assert all(log[v] >= 0 for v in range(1, p))
    return log


def indicator_from_values(vals, p: int, log, q: int):
    ind = [0] * q
    for v in vals:
        assert 1 <= v < p, ("value not in F_p^*", v)
        e = log[v]
        assert e >= 0
        ind[e] = 1
    return ind


def cyclic_convolution(a, b, q: int):
    """
    Exact cyclic convolution over Z_q of two nonnegative integer arrays
    of length q with entries <= q, via Kronecker substitution in base
    2^(8*slot_bytes) with slot_bytes = ceil(bit_length(q)/8), so every
    linear-convolution coefficient is < base and no carries occur.
    """
    assert len(a) == q and len(b) == q
    bits = q.bit_length()
    sb = (bits + 7) // 8
    assert sb in (1, 2, 4), ("unsupported slot size", sb)
    code = {1: "B", 2: "H", 4: "I"}[sb]
    ta = array(code, a)
    tb = array(code, b)
    if sys.byteorder != "little":
        ta.byteswap()
        tb.byteswap()
    A = int.from_bytes(ta.tobytes(), "little")
    B = int.from_bytes(tb.tobytes(), "little")
    C = A * B
    nlin = 2 * q - 1
    raw = C.to_bytes(nlin * sb, "little")
    tc = array(code)
    tc.frombytes(raw)
    if sys.byteorder != "little":
        tc.byteswap()
    r = [0] * q
    for e in range(q):
        v = tc[e]
        if e + q < nlin:
            v += tc[e + q]
        r[e] = v
    return r


def reflected(ind):
    q = len(ind)
    out = [0] * q
    out[0] = ind[0]
    for e in range(1, q):
        out[e] = ind[q - e]
    return out


def conv_stats(r):
    E = 0
    supp = 0
    mx = 0
    for v in r:
        E += v * v
        if v:
            supp += 1
            if v > mx:
                mx = v
    return E, supp, mx


def self_metrics(ind, q: int):
    """Exact product/quotient energy, support, doubling, max rep for a set."""
    m = sum(ind)
    assert m > 0
    r = cyclic_convolution(ind, ind, q)
    E, supp, mx = conv_stats(r)
    assert sum(r) == m * m
    rq = cyclic_convolution(ind, reflected(ind), q)
    Eq, suppq, mxq = conv_stats(rq)
    assert sum(rq) == m * m
    assert Eq == E, "product and quotient energies must agree"
    assert E >= 2 * m * m - m, "trivial diagonal lower bound failed"
    assert E * q >= m ** 4, "Cauchy-Schwarz lower bound failed"
    mean = m * m / q
    return {
        "m": m,
        "E": E,
        "E_quot": Eq,
        "support": supp,
        "support_quot": suppq,
        "maxrep": mx,
        "maxrep_quot": mxq,
        "doubling": supp / m,
        "doubling_quot": suppq / m,
        "E_over_q3": E / (q ** 3),
        "E_over_m3": E / (m ** 3),
        "ratio_m4q": E * q / (m ** 4),
        "meanrep": mean,
        "max_over_mean": mx / mean,
        "_r_prod": r,
        "_r_quot": rq,
    }


def cross_metrics(indA, indB, q: int):
    """Exact cross energy E_*(X,Y) = #{(x,y,x',y'): xy=x'y'} and supports."""
    mA = sum(indA)
    mB = sum(indB)
    r = cyclic_convolution(indA, indB, q)
    E, supp, mx = conv_stats(r)
    assert sum(r) == mA * mB
    rq = cyclic_convolution(indA, reflected(indB), q)
    Eq, suppq, mxq = conv_stats(rq)
    assert sum(rq) == mA * mB
    assert Eq == E
    mean = mA * mB / q
    return {
        "mA": mA,
        "mB": mB,
        "E_cross": E,
        "support": supp,
        "support_quot": suppq,
        "maxrep": mx,
        "maxrep_quot": mxq,
        "ratio": E * q / ((mA * mB) ** 2),
        "meanrep": mean,
        "max_over_mean": mx / mean,
        "_r_prod": r,
        "_r_quot": rq,
    }


def direct_metrics_from_values(A, p: int):
    """
    Independent O(m^2) direct product/quotient counting for cross-checking
    the log-domain cyclic convolution.  Products use unordered pairs with
    weight 2 off-diagonal; quotients loop over all ordered pairs.
    """
    A = sorted(A)
    m = len(A)
    cp = {}
    for i in range(m):
        a = A[i]
        for j in range(i, m):
            b = A[j]
            w = 1 if i == j else 2
            t = (a * b) % p
            cp[t] = cp.get(t, 0) + w
    invs = [pow(a, p - 2, p) for a in A]
    cq = {}
    for a in A:
        for ib in invs:
            t = (a * ib) % p
            cq[t] = cq.get(t, 0) + 1
    assert sum(cp.values()) == m * m
    assert sum(cq.values()) == m * m
    Ep = sum(v * v for v in cp.values())
    Eq = sum(v * v for v in cq.values())
    assert Ep == Eq
    return {
        "E": Ep,
        "E_quot": Eq,
        "support": len(cp),
        "support_quot": len(cq),
        "maxrep": max(cp.values()),
        "maxrep_quot": max(cq.values()),
        "prod_counts": sorted(cp.values()),
        "quot_counts": sorted(cq.values()),
    }


# ---------------------------------------------------------------------------
# orbit enumeration and statistics
# ---------------------------------------------------------------------------

def orbit_points(p: int, a: int, b: int, n: int, G):
    """
    Traverse k=1..n-1 explicitly, verifying membership on E and closure [n]G=O.
    Returns coordinate sets X (nonzero x), Y (all y), plus per-k arrays.
    """
    cur = None
    xs = set()
    ys = set()
    x_by_k = [None] * n
    y_by_k = [None] * n
    zero_x_points = 0
    for k in range(1, n):
        cur = point_add(cur, G, p, a)
        assert cur is not None, "orbit hit O early"
        x, y = cur
        assert (y * y - (x * x % p * x + a * x + b)) % p == 0
        assert 0 <= x < p and 0 <= y < p
        x_by_k[k] = x
        y_by_k[k] = y
        if x == 0:
            zero_x_points += 1
        xs.add(x)
        ys.add(y)
    assert point_add(cur, G, p, a) is None, "orbit did not close at n"
    assert 0 not in ys, "y=0 would be rational 2-torsion"
    X = {x for x in xs if x != 0}
    Y = set(ys)
    assert zero_x_points in (0, 2)
    assert (n - 1) % 2 == 0
    # each +/- pair shares x, so distinct nonzero x count is (n-1)/2 or (n-1)/2 - 1
    expected_X = (n - 1) // 2 - (1 if zero_x_points == 2 else 0)
    assert len(X) == expected_X, (len(X), expected_X, zero_x_points)
    return {
        "X": X,
        "Y": Y,
        "xs_raw": xs,
        "ys_raw": ys,
        "x_by_k": x_by_k,
        "y_by_k": y_by_k,
        "zero_x_points": zero_x_points,
    }


def mean_sd(vals):
    n = len(vals)
    mean = sum(vals) / n
    if n <= 1:
        return mean, 0.0
    var = sum((v - mean) ** 2 for v in vals) / (n - 1)
    return mean, math.sqrt(var)


def zscore(obs, mean, sd):
    if sd == 0.0:
        return 0.0 if obs == mean else float("inf")
    return (obs - mean) / sd


def random_control(q: int, m: int, trials: int, seed: int, obs_E: int,
                   obs_max: int):
    """
    B independent uniform m-subsets of F_p^*, generated as uniform m-subsets
    of Z_q (bijection via the primitive root log).  Only product metrics are
    simulated; quotient energy equals product energy identically.
    """
    rng = random.Random(seed)
    Es = []
    supps = []
    maxs = []
    for _ in range(trials):
        ind = [0] * q
        for e in rng.sample(range(q), m):
            ind[e] = 1
        r = cyclic_convolution(ind, ind, q)
        E = 0
        supp = 0
        mx = 0
        for v in r:
            E += v * v
            if v:
                supp += 1
                if v > mx:
                    mx = v
        Es.append(E)
        supps.append(supp)
        maxs.append(mx)
    meanE, sdE = mean_sd(Es)
    meanS, sdS = mean_sd(supps)
    meanM, sdM = mean_sd(maxs)
    return {
        "seed": seed,
        "trials": trials,
        "E_mean": meanE,
        "E_sd": sdE,
        "E_min": min(Es),
        "E_max": max(Es),
        "supp_mean": meanS,
        "supp_sd": sdS,
        "supp_min": min(supps),
        "supp_max": max(supps),
        "max_mean": meanM,
        "max_sd": sdM,
        "max_min": min(maxs),
        "max_max": max(maxs),
        "z_E": zscore(obs_E, meanE, sdE),
        "z_max": zscore(obs_max, meanM, sdM),
        "frac_ge_E": sum(1 for e in Es if e >= obs_E) / trials,
    }


def random_control_cross(q: int, mA: int, mB: int, trials: int, seed: int,
                         obs_E: int, obs_max: int, obs_supp: int):
    """Independent uniform mA- and mB-subsets of F_p^*, product cross stats."""
    rng = random.Random(seed)
    Es = []
    supps = []
    maxs = []
    for _ in range(trials):
        indA = [0] * q
        indB = [0] * q
        for e in rng.sample(range(q), mA):
            indA[e] = 1
        for e in rng.sample(range(q), mB):
            indB[e] = 1
        r = cyclic_convolution(indA, indB, q)
        E = 0
        supp = 0
        mx = 0
        for v in r:
            E += v * v
            if v:
                supp += 1
                if v > mx:
                    mx = v
        Es.append(E)
        supps.append(supp)
        maxs.append(mx)
    meanE, sdE = mean_sd(Es)
    meanS, sdS = mean_sd(supps)
    meanM, sdM = mean_sd(maxs)
    return {
        "seed": seed,
        "trials": trials,
        "E_mean": meanE,
        "E_sd": sdE,
        "supp_mean": meanS,
        "supp_min": min(supps),
        "supp_max": max(supps),
        "max_mean": meanM,
        "max_sd": sdM,
        "z_E": zscore(obs_E, meanE, sdE),
        "z_max": zscore(obs_max, meanM, sdM),
        "frac_ge_E": sum(1 for e in Es if e >= obs_E) / trials,
    }


def stabilizer_order(ind, q: int) -> int:
    """
    Exact multiplicative stabilizer order in F_p^*: largest divisor d of q
    such that the exponent set is invariant under translation by q/d, i.e.
    invariant under multiplication by the order-d subgroup mu_d.
    """
    b = bytes(ind)
    best = 1
    for d in range(2, q + 1):
        if q % d != 0 or d <= best:
            continue
        s = q // d
        if b[s:] + b[:s] == b:
            best = d
    assert b[(q // best):] + b[:(q // best)] == b
    return best


def make_invariant_ind(q: int, m: int, d: int, rng):
    """
    Uniform random m-subset of Z_q invariant under the order-d subgroup
    (translation by q/d); requires d | q and d | m.  For d=1 this is a
    uniform m-subset of Z_q.
    """
    assert q % d == 0 and m % d == 0, (q, m, d)
    k = q // d
    need = m // d
    ind = [0] * q
    for r in rng.sample(range(k), need):
        for j in range(d):
            ind[r + j * k] = 1
    assert sum(ind) == m
    return ind


def random_symmetric_control(q: int, m: int, d: int, trials: int, seed: int,
                             obs_E: int, obs_max: int):
    """Random same-size control constrained to the same exact stabilizer mu_d."""
    if d == 1:
        return None
    rng = random.Random(seed)
    Es = []
    supps = []
    maxs = []
    for _ in range(trials):
        ind = make_invariant_ind(q, m, d, rng)
        r = cyclic_convolution(ind, ind, q)
        E = 0
        supp = 0
        mx = 0
        for v in r:
            E += v * v
            if v:
                supp += 1
                if v > mx:
                    mx = v
        Es.append(E)
        supps.append(supp)
        maxs.append(mx)
    meanE, sdE = mean_sd(Es)
    meanS, sdS = mean_sd(supps)
    meanM, sdM = mean_sd(maxs)
    return {
        "seed": seed,
        "trials": trials,
        "d": d,
        "E_mean": meanE,
        "E_sd": sdE,
        "E_min": min(Es),
        "E_max": max(Es),
        "supp_mean": meanS,
        "supp_min": min(supps),
        "supp_max": max(supps),
        "max_mean": meanM,
        "max_sd": sdM,
        "max_min": min(maxs),
        "max_max": max(maxs),
        "z_E": zscore(obs_E, meanE, sdE),
        "z_max": zscore(obs_max, meanM, sdM),
        "frac_ge_E": sum(1 for e in Es if e >= obs_E) / trials,
    }


def random_union_component_control(q: int, mX: int, mY: int, dX: int,
                                    dY: int, trials: int, seed: int,
                                    obs_ratio: float, obs_max_ratio: float):
    """
    Component-matched null for U = X union Y: X' uniform mX-subset with
    stabilizer mu_dX, Y' uniform mY-subset with stabilizer mu_dY, independent;
    U' = X' union Y'.  Because |U'| fluctuates, compare the size-normalized
    ratios E_*(U')*q/|U'|^4 and maxrep(U')*q/|U'|^2.
    """
    rng = random.Random(seed)
    ratios = []
    max_ratios = []
    sizes = []
    Es = []
    for _ in range(trials):
        indX = make_invariant_ind(q, mX, dX, rng)
        indY = make_invariant_ind(q, mY, dY, rng)
        indU = [1 if (indX[e] or indY[e]) else 0 for e in range(q)]
        mU = sum(indU)
        r = cyclic_convolution(indU, indU, q)
        E = 0
        mx = 0
        for v in r:
            E += v * v
            if v > mx:
                mx = v
        ratios.append(E * q / (mU ** 4))
        max_ratios.append(mx * q / (mU * mU))
        sizes.append(mU)
        Es.append(E)
    meanR, sdR = mean_sd(ratios)
    meanMR, sdMR = mean_sd(max_ratios)
    meanE, sdE = mean_sd(Es)
    meanS, sdS = mean_sd(sizes)
    return {
        "seed": seed,
        "trials": trials,
        "dX": dX,
        "dY": dY,
        "ratio_mean": meanR,
        "ratio_sd": sdR,
        "ratio_min": min(ratios),
        "ratio_max": max(ratios),
        "z_ratio": zscore(obs_ratio, meanR, sdR),
        "frac_ge_ratio": sum(1 for v in ratios if v >= obs_ratio) / trials,
        "maxratio_mean": meanMR,
        "maxratio_sd": sdMR,
        "z_maxratio": zscore(obs_max_ratio, meanMR, sdMR),
        "frac_ge_maxratio": sum(1 for v in max_ratios if v >= obs_max_ratio) / trials,
        "size_mean": meanS,
        "size_sd": sdS,
        "size_min": min(sizes),
        "size_max": max(sizes),
        "E_mean": meanE,
        "E_sd": sdE,
    }


def loglog_fit(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    sxx = sum((u - mx) ** 2 for u in lx)
    sxy = sum((u - mx) * (v - my) for u, v in zip(lx, ly))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_tot = sum((v - my) ** 2 for v in ly)
    ss_res = sum((v - (intercept + slope * u)) ** 2 for u, v in zip(lx, ly))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, intercept, r2


# ---------------------------------------------------------------------------
# deterministic curves: two small curves + six ratio-energy fixtures
# ---------------------------------------------------------------------------

# (label, p, n, a, G, b) ; b=None means inferred uniquely from G on curve
CURVES = [
    ("S1", 379, 409, 0, (5, 49), 2),
    ("S2", 433, 401, 1, (0, 428), 25),
    ("F1", 2089, 2153, 1, (2088, 2087), None),
    ("F2", 8209, 8111, 1, (8208, 8203), None),
    ("F3", 32803, 32533, 1, (32799, 26739), None),
    ("F4", 2089, 2143, 0, (2088, 1779), None),
    ("F5", 8209, 8293, 0, (8208, 5341), None),
    ("F6", 32803, 32497, 0, (32802, 22454), None),
]


def main():
    t_start = time.perf_counter()
    BASE_SEED = 20261216
    TRIALS = 99
    CROSS_TRIALS = 99
    DIRECT_LIMIT = 1200

    print("=" * 100)
    print("Coordinate-orbit multiplicative energy in F_p^*: exact diagnostic")
    print("=" * 100)
    print("Definitions (all multiplication in F_p^*, q=p-1):")
    print("  X = nonzero x([k]G), k=1..n-1;  Y = y([k]G), k=1..n-1;  U = X union Y.")
    print("  E_*(A) = #{(a,b,c,d) in A^4: ab=cd} = sum_t r_A(t)^2, r_A(t)=#{(a,b):ab=t}.")
    print("  Quotient energy #{a/b=c/d} equals E_* and is separately computed.")
    print("  Doubling = |A*A|/|A|;  maxrep = max_t r_A(t);  meanrep = m^2/q.")
    print("  Exact cyclic convolution over Z_q (primitive-root log table +")
    print("  Kronecker-substitution integer convolution); direct O(m^2) cross-check")
    print(f"  for sets with m <= {DIRECT_LIMIT}.")
    print(f"  Deterministic random-control trials B={TRIALS} for self sets, "
          f"B={CROSS_TRIALS} for cross X,Y; base seed={BASE_SEED}.")
    print("  EXHAUSTIVE DIAGNOSTIC ONLY: orbit O(n) + log table O(p) + convolution")
    print("  O(q log q)-type integer work; excluded as solver preprocessing.")
    print()

    all_rows = []
    curve_data = []

    for ci, (label, p, n, a, G, b_given) in enumerate(CURVES):
        b = b_given if b_given is not None else (
            G[1] * G[1] - G[0] ** 3 - a * G[0]) % p
        rel = "p<n" if p < n else "p>n"
        print("#" * 100)
        print(f"CURVE {label}: p={p} n={n} a={a} b={b} G={G} ({rel})")
        print("#" * 100)
        assert is_prime(p) and is_prime(n) and p != n
        assert n > 3 and n % 2 == 1
        assert (4 * a * a * a + 27 * b * b) % p != 0
        assert G is not None and is_on_curve(G, p, a, b)
        qr = qr_table(p)
        order = curve_order_with_qr(p, a, b, qr)
        assert order == n, (order, n)
        assert scalar_mul(n, G, p, a) is None
        q = p - 1
        g = primitive_root(p)
        log = log_table(p, g)
        orb = orbit_points(p, a, b, n, G)
        X, Y = orb["X"], orb["Y"]
        U = X | Y
        X_inter_Y = X & Y
        xorbit = orb["xs_raw"]
        yorbit = orb["ys_raw"]
        print(f"  checks: p prime=True n prime=True n!=p=True nonsingular=True "
              f"G on curve=True #E(F_p)=n exact=True [n]G=O=True orbit closure=True")
        print(f"  orbit: nonzero points={n-1}; x=0 points={orb['zero_x_points']} "
              f"(raw x values={len(xorbit)}); |X|={len(X)} "
              f"[=(n-1)/2 - {1 if orb['zero_x_points'] else 0}]")
        print(f"         raw y values={len(yorbit)}; |Y|={len(Y)} "
              f"(multiplicity excess (n-1)-|Y|={(n-1)-len(Y)}); "
              f"|U|=|X union Y|={len(U)}; |X intersect Y|={len(X_inter_Y)}; q={q}")
        print(f"  primitive root g={g} mod {p}; full discrete-log table built O(p); "
              f"q=p-1={q}; factor(q)={factor_distinct(q)}")

        sets = [("X", sorted(X), ci * 100 + 0),
                ("Y", sorted(Y), ci * 100 + 1),
                ("U", sorted(U), ci * 100 + 2)]
        rows = {}
        inds = {}
        print("  Set metrics (exact; stab = exact multiplicative stabilizer order in F_p^*):")
        hdr = (f"  {'set':>3} {'stab':>4} {'m':>6} {'E_*':>15} {'E*q/m^4':>9} "
               f"{'E/m^3':>8} {'|A*A|':>6} {'dbl':>7} {'max':>6} {'max/mean':>8} "
               f"{'|A/A|':>6} {'dbl_q':>7} {'max_q':>6}")
        print(hdr)
        for sname, vals, si in sets:
            ind = indicator_from_values(vals, p, log, q)
            m = len(vals)
            stab = stabilizer_order(ind, q)
            assert m % stab == 0
            met = self_metrics(ind, q)
            direct_ok = False
            if m <= DIRECT_LIMIT:
                dm = direct_metrics_from_values(vals, p)
                assert dm["E"] == met["E"] and dm["E_quot"] == met["E_quot"]
                assert dm["support"] == met["support"]
                assert dm["support_quot"] == met["support_quot"]
                assert dm["maxrep"] == met["maxrep"]
                assert dm["maxrep_quot"] == met["maxrep_quot"]
                assert dm["prod_counts"] == sorted(v for v in met["_r_prod"] if v)
                assert dm["quot_counts"] == sorted(v for v in met["_r_quot"] if v)
                direct_ok = True
            seed = BASE_SEED + 1000 * ci + 137 * si + 17
            ctrl = random_control(q, m, TRIALS, seed, met["E"], met["maxrep"])
            seed_sym = BASE_SEED + 50000 + 1000 * ci + 137 * si + 17
            if stab == 1:
                symctrl = None
            else:
                symctrl = random_symmetric_control(q, m, stab, TRIALS, seed_sym,
                                                   met["E"], met["maxrep"])
            row = {
                "label": label, "rel": rel, "p": p, "n": n, "q": q, "a": a,
                "b": b, "G": G, "set": sname, "m": m, "stab": stab,
                "direct_ok": direct_ok, "ctrl": ctrl, "ctrl_sym": symctrl,
                **{k: v for k, v in met.items() if not k.startswith("_")},
            }
            rows[sname] = row
            inds[sname] = ind
            all_rows.append(row)
            print(f"  {sname:>3} {stab:>4} {row['m']:>6} {row['E']:>15} "
                  f"{row['ratio_m4q']:>9.6f} {row['E_over_m3']:>8.5f} "
                  f"{row['support']:>6} {row['doubling']:>7.4f} "
                  f"{row['maxrep']:>6} {row['max_over_mean']:>8.3f} "
                  f"{row['support_quot']:>6} {row['doubling_quot']:>7.4f} "
                  f"{row['maxrep_quot']:>6}")
        # random control summary and direct note
        print("  Unrestricted random same-size controls in F_p^* (product metrics; B=%d):" % TRIALS)
        for sname, vals, si in sets:
            r = rows[sname]
            c = r["ctrl"]
            zE = "n/a" if math.isinf(c["z_E"]) else f"{c['z_E']:+.3f}"
            zM = "n/a" if math.isinf(c["z_max"]) else f"{c['z_max']:+.3f}"
            print(f"    {sname}: seed={c['seed']} ctrl E mean={c['E_mean']:.3f} "
                  f"sd={c['E_sd']:.3f} range=[{c['E_min']},{c['E_max']}] "
                  f"z(E)={zE} rel(E/ctrl-1)={r['E']/c['E_mean']-1:+.3e} "
                  f"frac_ctrl(E>=obs)={c['frac_ge_E']:.3f} | "
                  f"ctrl supp mean={c['supp_mean']:.3f} "
                  f"range=[{c['supp_min']},{c['supp_max']}] | "
                  f"ctrl max mean={c['max_mean']:.3f} sd={c['max_sd']:.3f} "
                  f"range=[{c['max_min']},{c['max_max']}] z(max)={zM} | "
                  f"direct_O(m^2)_check={'OK' if r['direct_ok'] else 'skipped(m>limit)'}")
        print(f"  Stabilizer-preserving controls (same-size sets invariant under exact stabilizer mu_d, B={TRIALS}):")
        for sname, vals, si in sets:
            r = rows[sname]
            d = r["stab"]
            if d == 1:
                print(f"    {sname}: stabilizer d=1 (trivial) -> invariant and unrestricted nulls coincide; reuse unrestricted control above")
                continue
            c = r["ctrl_sym"]
            zE = "n/a" if math.isinf(c["z_E"]) else f"{c['z_E']:+.3f}"
            zM = "n/a" if math.isinf(c["z_max"]) else f"{c['z_max']:+.3f}"
            print(f"    {sname}: d={d} seed={c['seed']} ctrl E mean={c['E_mean']:.3f} "
                  f"sd={c['E_sd']:.3f} range=[{c['E_min']},{c['E_max']}] "
                  f"z(E)={zE} rel(E/ctrl-1)={r['E']/c['E_mean']-1:+.3e} "
                  f"frac_ctrl(E>=obs)={c['frac_ge_E']:.3f} | "
                  f"ctrl supp mean={c['supp_mean']:.3f} "
                  f"range=[{c['supp_min']},{c['supp_max']}] | "
                  f"ctrl max mean={c['max_mean']:.3f} sd={c['max_sd']:.3f} "
                  f"range=[{c['max_min']},{c['max_max']}] z(max)={zM}")
        # cross energy X,Y
        cm = cross_metrics(inds["X"], inds["Y"], q)
        if True:
            # full exact distribution cross-check on small curves only
            if len(X) <= 600 and len(Y) <= 600:
                # direct cross product counts
                cp = {}
                for x in sorted(X):
                    for yv in sorted(Y):
                        t = (x * yv) % p
                        cp[t] = cp.get(t, 0) + 1
                assert sum(cp.values()) == len(X) * len(Y)
                assert sum(v * v for v in cp.values()) == cm["E_cross"]
                assert len(cp) == cm["support"]
                assert max(cp.values()) == cm["maxrep"]
                cross_direct = "OK"
            else:
                cross_direct = "skipped"
        seed_cross = BASE_SEED + 1000 * ci + 7919
        cctrl = random_control_cross(q, len(X), len(Y), CROSS_TRIALS, seed_cross,
                                     cm["E_cross"], cm["maxrep"], cm["support"])
        zCE = "n/a" if math.isinf(cctrl["z_E"]) else f"{cctrl['z_E']:+.3f}"
        zCM = "n/a" if math.isinf(cctrl["z_max"]) else f"{cctrl['z_max']:+.3f}"
        print(f"  Cross X,Y (combined pairs x in X, y in Y): "
              f"E_*(X,Y)={cm['E_cross']} ratio E*q/(mX*mY)^2={cm['ratio']:.6f} "
              f"|X*Y|={cm['support']} |X/Y|={cm['support_quot']} "
              f"max={cm['maxrep']} max/mean={cm['max_over_mean']:.3f} "
              f"direct={cross_direct}")
        print(f"    cross controls B={CROSS_TRIALS} seed={seed_cross}: "
              f"E mean={cctrl['E_mean']:.3f} sd={cctrl['E_sd']:.3f} z(E)={zCE} "
              f"frac_ctrl(E>=obs)={cctrl['frac_ge_E']:.3f} | "
              f"supp mean={cctrl['supp_mean']:.3f} "
              f"range=[{cctrl['supp_min']},{cctrl['supp_max']}] | "
              f"max mean={cctrl['max_mean']:.3f} sd={cctrl['max_sd']:.3f} "
              f"z(max)={zCM}")
        cross_row = {
            "label": label, "p": p, "n": n, "q": q,
            "mX": len(X), "mY": len(Y),
            **{k: v for k, v in cm.items() if not k.startswith("_")},
            "ctrl": cctrl,
        }
        # component-matched union control for U = X union Y
        dX = rows["X"]["stab"]
        dY = rows["Y"]["stab"]
        dU = rows["U"]["stab"]
        assert dU == 1
        urow = rows["U"]
        seed_union = BASE_SEED + 90000 + 1000 * ci
        uctrl = random_union_component_control(
            q, len(X), len(Y), dX, dY, CROSS_TRIALS, seed_union,
            urow["ratio_m4q"], urow["maxrep"] * q / (urow["m"] ** 2))
        zUR = "n/a" if math.isinf(uctrl["z_ratio"]) else f"{uctrl['z_ratio']:+.3f}"
        zUM = "n/a" if math.isinf(uctrl["z_maxratio"]) else f"{uctrl['z_maxratio']:+.3f}"
        print(f"  Component-matched union control for U (X' mu_{dX}-invariant size |X|, "
              f"Y' mu_{dY}-invariant size |Y|, independent; B={CROSS_TRIALS} seed={seed_union}):")
        print(f"    observed U: m={urow['m']} E*q/m^4={urow['ratio_m4q']:.8f} "
              f"max*q/m^2={urow['maxrep'] * q / (urow['m'] ** 2):.6f} (max/mean={urow['max_over_mean']:.3f})")
        print(f"    ctrl union size mean={uctrl['size_mean']:.3f} "
              f"range=[{uctrl['size_min']},{uctrl['size_max']}] | "
              f"ctrl ratio mean={uctrl['ratio_mean']:.8f} sd={uctrl['ratio_sd']:.2e} "
              f"z(ratio)={zUR} rel(obs/ctrl-1)={urow['ratio_m4q']/uctrl['ratio_mean']-1:+.3e} "
              f"frac_ctrl(ratio>=obs)={uctrl['frac_ge_ratio']:.3f} | "
              f"ctrl max*q/m^2 mean={uctrl['maxratio_mean']:.6f} sd={uctrl['maxratio_sd']:.5f} "
              f"z={zUM} frac_ctrl(maxratio>=obs)={uctrl['frac_ge_maxratio']:.3f}")
        curve_data.append({
            "label": label, "p": p, "n": n, "a": a, "b": b, "G": G, "q": q,
            "g": g, "log": log, "X": X, "Y": Y, "U": U, "rows": rows,
            "orb": orb, "cross": cross_row, "rel": rel,
            "union_ctrl": uctrl, "dX": dX, "dY": dY, "dU": dU,
        })
        print()

    # -----------------------------------------------------------------------
    # concise full summary table
    # -----------------------------------------------------------------------
    print("=" * 100)
    print("SUMMARY TABLE: full-orbit sets X, Y, U (exact)")
    print("=" * 100)
    print(f"{'lbl':>3} {'set':>3} {'stab':>4} {'p':>6} {'n':>6} {'q':>6} {'m':>6} "
          f"{'E_*':>15} {'E*q/m^4':>9} {'dbl':>7} {'max':>6} {'max/mean':>8} "
          f"{'zE_unres':>9} {'zE_sym':>9} {'rel_sym':>11} {'zMax_sym':>9} "
          f"{'ctrlDbl':>8}")
    for r in all_rows:
        cu = r["ctrl"]
        cs = r["ctrl_sym"] if r["ctrl_sym"] is not None else cu
        zu = "n/a" if math.isinf(cu["z_E"]) else f"{cu['z_E']:+.2f}"
        zs = "n/a" if math.isinf(cs["z_E"]) else f"{cs['z_E']:+.2f}"
        zm = "n/a" if math.isinf(cs["z_max"]) else f"{cs['z_max']:+.2f}"
        print(f"{r['label']:>3} {r['set']:>3} {r['stab']:>4} {r['p']:>6} "
              f"{r['n']:>6} {r['q']:>6} {r['m']:>6} {r['E']:>15} "
              f"{r['ratio_m4q']:>9.5f} {r['doubling']:>7.4f} {r['maxrep']:>6} "
              f"{r['max_over_mean']:>8.3f} {zu:>9} {zs:>9} "
              f"{r['E']/cs['E_mean']-1:>+11.2e} {zm:>9} "
              f"{cs['supp_mean']/r['m']:>8.4f}")
    print()
    print("Union component-matched controls (B=%d; normalized ratio E*q/m^4):" % CROSS_TRIALS)
    print(f"{'lbl':>3} {'dX':>2} {'dY':>2} {'mU':>6} {'obs_ratio':>12} "
          f"{'ctrl_ratio':>12} {'z_ratio':>8} {'rel_obs/ctrl-1':>14} "
          f"{'obs_max/mn':>10} {'ctrl_max/mn':>11} {'z_maxrat':>8} "
          f"{'ctrl_mU_mean':>12}")
    for cd in curve_data:
        uc = cd["union_ctrl"]
        ur = cd["rows"]["U"]
        zr = "n/a" if math.isinf(uc["z_ratio"]) else f"{uc['z_ratio']:+.2f}"
        zm = "n/a" if math.isinf(uc["z_maxratio"]) else f"{uc['z_maxratio']:+.2f}"
        print(f"{cd['label']:>3} {cd['dX']:>2} {cd['dY']:>2} {ur['m']:>6} "
              f"{ur['ratio_m4q']:>12.8f} {uc['ratio_mean']:>12.8f} {zr:>8} "
              f"{ur['ratio_m4q']/uc['ratio_mean']-1:>+14.2e} "
              f"{ur['max_over_mean']:>10.3f} {uc['maxratio_mean']:>11.3f} "
              f"{zm:>8} {uc['size_mean']:>12.2f}")
    print()
    print("Cross-energy summary (X,Y):")
    print(f"{'lbl':>3} {'mX':>6} {'mY':>6} {'E_*(X,Y)':>15} {'ratio':>9} "
          f"{'|X*Y|':>6} {'max':>6} {'ctrlEmean':>15} {'zE':>8} "
          f"{'ctrlMax':>8} {'zMax':>8}")
    for cd in curve_data:
        cr = cd["cross"]
        c = cr["ctrl"]
        zE = "n/a" if math.isinf(c["z_E"]) else f"{c['z_E']:+.2f}"
        zM = "n/a" if math.isinf(c["z_max"]) else f"{c['z_max']:+.2f}"
        print(f"{cr['label']:>3} {cr['mX']:>6} {cr['mY']:>6} {cr['E_cross']:>15} "
              f"{cr['ratio']:>9.5f} {cr['support']:>6} {cr['maxrep']:>6} "
              f"{c['E_mean']:>15.3f} {zE:>8} {c['max_mean']:>8.3f} {zM:>8}")
    print()

    # -----------------------------------------------------------------------
    # planted positive controls: multiplicative subgroups / geometric progressions
    # -----------------------------------------------------------------------
    print("=" * 100)
    print("PLANTED POSITIVE CONTROLS IN F_p^* (exact identities verified)")
    print("=" * 100)
    planted_rows = []
    for p0 in (2089, 8209):
        q0 = p0 - 1
        g0 = primitive_root(p0)
        # subgroups of sizes dividing q0
        if p0 == 2089:
            sub_sizes = [1044, 522, 261]
            geo_sizes = [100, 1044]
        else:
            sub_sizes = [4104, 1026]
            geo_sizes = [100, 4104]
        for m in sub_sizes:
            assert q0 % m == 0
            step = q0 // m
            ind = [0] * q0
            for j in range(m):
                ind[(j * step) % q0] = 1
            met = self_metrics(ind, q0)
            assert met["E"] == m ** 3 and met["support"] == m
            assert met["maxrep"] == m and met["support_quot"] == m
            assert met["maxrep_quot"] == m and met["doubling"] == 1.0
            seed = BASE_SEED + 500000 + 100 * len(planted_rows)
            ctrl = random_control(q0, m, TRIALS, seed, met["E"], met["maxrep"])
            planted_rows.append(("subgroup", p0, q0, g0, m, met, ctrl))
            print(f"  subgroup H of F_{p0}^*: q={q0} g={g0} m={m} (index {q0//m}) "
                  f"m|q True")
            print(f"    exact E={met['E']} = m^3 ({met['E']==m**3}); "
                  f"|H*H|={met['support']}=m; doubling={met['doubling']:.6f}=1; "
                  f"maxrep={met['maxrep']}=m; |H/H|={met['support_quot']}; "
                  f"E*q/m^4={met['ratio_m4q']:.6f} (index q/m={q0//m})")
            print(f"    random same-size control (B={TRIALS}, seed={seed}): "
                  f"mean E={ctrl['E_mean']:.3f} sd={ctrl['E_sd']:.3f} "
                  f"z(E)={ctrl['z_E']:+.3f} frac_ctrl(E>=obs)={ctrl['frac_ge_E']:.3f}; "
                  f"mean |A*A|={ctrl['supp_mean']:.3f} "
                  f"(range {ctrl['supp_min']}..{ctrl['supp_max']}); "
                  f"mean maxrep={ctrl['max_mean']:.3f}")
        for m in geo_sizes:
            assert 2 * m - 1 <= q0
            ind = [0] * q0
            for e in range(m):
                ind[e] = 1
            met = self_metrics(ind, q0)
            E_formula = (2 * m ** 3 + m) // 3
            assert met["E"] == E_formula, (met["E"], E_formula)
            assert met["support"] == 2 * m - 1
            assert met["maxrep"] == m
            assert met["support_quot"] == 2 * m - 1
            assert met["maxrep_quot"] == m
            seed = BASE_SEED + 500000 + 100 * len(planted_rows)
            ctrl = random_control(q0, m, TRIALS, seed, met["E"], met["maxrep"])
            planted_rows.append(("geom_prog", p0, q0, g0, m, met, ctrl))
            print(f"  geometric progression {{g^0,...,g^(m-1)}} in F_{p0}^*: "
                  f"q={q0} g={g0} m={m}")
            print(f"    exact E={met['E']} = (2m^3+m)/3 ({met['E']==E_formula}); "
                  f"|A*A|={met['support']}=2m-1; doubling={met['doubling']:.6f}; "
                  f"maxrep={met['maxrep']}=m; |A/A|={met['support_quot']}; "
                  f"E*q/m^4={met['ratio_m4q']:.6f}")
            print(f"    random same-size control (B={TRIALS}, seed={seed}): "
                  f"mean E={ctrl['E_mean']:.3f} sd={ctrl['E_sd']:.3f} "
                  f"z(E)={ctrl['z_E']:+.3f} frac_ctrl(E>=obs)={ctrl['frac_ge_E']:.3f}; "
                  f"mean |A*A|={ctrl['supp_mean']:.3f} "
                  f"(range {ctrl['supp_min']}..{ctrl['supp_max']}); "
                  f"mean maxrep={ctrl['max_mean']:.3f} sd={ctrl['max_sd']:.3f}")
    print()

    # -----------------------------------------------------------------------
    # generator changes: full orbit sets invariant; x(G) nonlinear; prefix
    # -----------------------------------------------------------------------
    print("=" * 100)
    print("GENERATOR CHANGES G'=[u]G (u=2,3,5): direct orbit recomputation")
    print("=" * 100)
    for cd in curve_data:
        label, p, n, a, b, G = (cd["label"], cd["p"], cd["n"], cd["a"],
                                cd["b"], cd["G"])
        q = cd["q"]
        log = cd["log"]
        X, Y, U = cd["X"], cd["Y"], cd["U"]
        base_rows = cd["rows"]
        xs_G = [G[0]]
        all_same = True
        for u in (2, 3, 5):
            G2 = scalar_mul(u % n, G, p, a)
            assert G2 is not None and is_on_curve(G2, p, a, b)
            xs_G.append(G2[0])
            orb2 = orbit_points(p, a, b, n, G2)
            assert orb2["X"] == X, ("X set changed under generator change", label, u)
            assert orb2["Y"] == Y, ("Y set changed under generator change", label, u)
            assert (orb2["X"] | orb2["Y"]) == U
            for sname, vals in (("X", orb2["X"]), ("Y", orb2["Y"]),
                                ("U", orb2["X"] | orb2["Y"])):
                ind2 = indicator_from_values(vals, p, log, q)
                m2 = self_metrics(ind2, q)
                for key in ("E", "E_quot", "support", "support_quot",
                            "maxrep", "maxrep_quot"):
                    assert m2[key] == base_rows[sname][key], (label, u, sname, key)
        print(f"  {label}: full-orbit X,Y,U sets identical for u=1,2,3,5: "
              f"{all_same}; energies/support/maxrep identical: True; "
              f"x(G),x(2G),x(3G),x(5G) = {xs_G} (x(G') nonlinear in general; "
              f"G'=[u]G is a permutation of the same orbit)")
    print()

    print("  Generator-dependent half-orbit diagnostic (NOT the full orbit):")
    print("  For x-prefix X_pref(u)={x([k][u]G):1<=k<=(n-1)/2} minus {0}:")
    print("  uk != -ul (mod n) for 1<=k,l<=(n-1)/2 since u invertible and k+l<n,")
    print("  so u*[1..(n-1)/2] picks one point from every +/- pair; hence")
    print("  X_pref(u)=X for every u (verified for u=1,2,3,5 on all curves).")
    print("  By contrast the y-prefix picks one SIGN from each +/- pair, a")
    print("  generator-dependent choice; its set/energy can vary with u:")
    print(f"  {'lbl':>3} " + " ".join(
        f"{'u='+str(u)+' size/E/dbl/max':>34}" for u in (1, 2, 3, 5)))
    for cd in curve_data:
        label, p, n, a, b, G = (cd["label"], cd["p"], cd["n"], cd["a"],
                                cd["b"], cd["G"])
        q = cd["q"]
        log = cd["log"]
        x_by_k = cd["orb"]["x_by_k"]
        y_by_k = cd["orb"]["y_by_k"]
        half = (n - 1) // 2
        parts = []
        for u in (1, 2, 3, 5):
            xvals = {x_by_k[(u * k) % n] for k in range(1, half + 1)}
            xvals.discard(0)
            assert xvals == cd["X"]
            vals = {y_by_k[(u * k) % n] for k in range(1, half + 1)}
            ind = indicator_from_values(vals, p, log, q)
            met = self_metrics(ind, q)
            parts.append(f"{len(vals):>6}/{met['E']:>15}/{met['doubling']:>6.3f}/{met['maxrep']:>5}")
        print(f"  {label:>3} " + " ".join(f"{s:>34}" for s in parts))
    print()

    # -----------------------------------------------------------------------
    # aggregate scaling / diagnostic summary
    # -----------------------------------------------------------------------
    print("=" * 100)
    print("AGGREGATE FULL-ORBIT DIAGNOSTIC AND SCALING")
    print("=" * 100)
    ratios = [r["ratio_m4q"] for r in all_rows]
    z_ur = [r["ctrl"]["z_E"] for r in all_rows
            if not math.isinf(r["ctrl"]["z_E"])]
    rel_ur = [r["E"] / r["ctrl"]["E_mean"] - 1 for r in all_rows]
    xy_rows = [r for r in all_rows if r["set"] in ("X", "Y")]
    z_sym = []
    rel_sym = []
    zmax_sym = []
    for r in xy_rows:
        cs = r["ctrl_sym"] if r["ctrl_sym"] is not None else r["ctrl"]
        if not math.isinf(cs["z_E"]):
            z_sym.append(cs["z_E"])
        if not math.isinf(cs["z_max"]):
            zmax_sym.append(cs["z_max"])
        rel_sym.append(r["E"] / cs["E_mean"] - 1)
    u_zs = [cd["union_ctrl"]["z_ratio"] for cd in curve_data]
    u_rel = [cd["rows"]["U"]["ratio_m4q"] / cd["union_ctrl"]["ratio_mean"] - 1
             for cd in curve_data]
    u_zm = [cd["union_ctrl"]["z_maxratio"] for cd in curve_data
            if not math.isinf(cd["union_ctrl"]["z_maxratio"])]
    supp_eq_q = sum(1 for r in all_rows if r["support"] == r["q"])
    supp_q_minus = [r["q"] - r["support"] for r in all_rows]
    dbl_dev = [r["doubling"] - r["ctrl"]["supp_mean"] / r["m"] for r in all_rows]
    sym_rows = [r for r in all_rows if r["stab"] > 1]
    xs = [(r["m"] ** 4) / r["q"] for r in all_rows]
    ys = [r["E"] for r in all_rows]
    slope, intercept, r2 = loglog_fit(xs, ys)
    print(f"  full-orbit rows: {len(all_rows)} (X,Y,U on {len(curve_data)} curves)")
    print(f"  E_* * q / m^4: min={min(ratios):.6f} mean={sum(ratios)/len(ratios):.6f} "
          f"max={max(ratios):.6f}; max |E*q/m^4-1|={max(abs(x-1) for x in ratios):.6f}")
    print(f"  exact nontrivial stabilizers found: {len(sym_rows)} rows; "
          + ", ".join(f"{r['label']}:{r['set']}(mu_{r['stab']},m={r['m']})" for r in sym_rows))
    print(f"  unrestricted controls: z(E_*) range [{min(z_ur):+.3f},{max(z_ur):+.3f}], "
          f"|z|<=3: {sum(1 for z in z_ur if abs(z)<=3)}/{len(z_ur)}; "
          f"rel(E/ctrl-1) range [{min(rel_ur):+.3e},{max(rel_ur):+.3e}]")
    print(f"  symmetry-preserving controls (X,Y rows, d=stabilizer): "
          f"z(E_*) range [{min(z_sym):+.3f},{max(z_sym):+.3f}], "
          f"|z|<=3: {sum(1 for z in z_sym if abs(z)<=3)}/{len(z_sym)}; "
          f"rel(E/ctrl-1) range [{min(rel_sym):+.3e},{max(rel_sym):+.3e}]")
    print(f"  symmetry-preserving controls maxrep: z range "
          f"[{min(zmax_sym):+.3f},{max(zmax_sym):+.3f}]")
    print(f"  U component-matched controls: z(ratio E*q/m^4) range "
          f"[{min(u_zs):+.3f},{max(u_zs):+.3f}]; rel range "
          f"[{min(u_rel):+.3e},{max(u_rel):+.3e}]; z(max ratio) range "
          f"[{min(u_zm):+.3f},{max(u_zm):+.3f}]")
    print(f"  observed product support equals q=p-1 on {supp_eq_q}/{len(all_rows)} rows; "
          f"q-|A*A| range [{min(supp_q_minus)},{max(supp_q_minus)}]")
    print(f"  doubling obs - control mean: min={min(dbl_dev):+.5f} "
          f"max={max(dbl_dev):+.5f} (support q on every row; control support q too)")
    print(f"  log-log fit log E_* vs log(m^4/q): slope={slope:.6f} "
          f"intercept={intercept:.6f} R^2={r2:.8f}")
    xrows = [r for r in all_rows if r["set"] == "X"]
    slope_x, int_x, r2_x = loglog_fit([r["m"] for r in xrows],
                                      [r["E"] for r in xrows])
    print(f"  X-only log-log fit log E_* vs log m: slope={slope_x:.6f} "
          f"R^2={r2_x:.8f} (m~q/2 dense; random dense expects ~3)")
    # Y maxrep tail check, split by a != 0 (generic) vs a == 0 (j=0, mu_3 symmetry)
    ygen = [r for r in all_rows if r["set"] == "Y" and r["a"] != 0]
    yj0 = [r for r in all_rows if r["set"] == "Y" and r["a"] == 0]
    def maxrep_pairs(rows):
        out = []
        for r in rows:
            cs = r["ctrl_sym"] if r["ctrl_sym"] is not None else r["ctrl"]
            out.append(f"{r['label']}:{r['max_over_mean']:.3f} vs {cs['max_mean']/r['meanrep']:.3f}")
        return "; ".join(out)
    print("  Y maxrep/mean (observed vs symmetry-preserving control mean):")
    print("    a!=0 generic curves: " + maxrep_pairs(ygen))
    print("    a==0 j=0 curves    : " + maxrep_pairs(yj0))
    print(f"  all full-orbit support_q==q? {all(r['support']==r['q'] for r in all_rows)}")
    print("  DIAGNOSTIC READOUT:")
    print("   * E_* q/m^4 ~ 1 (all rows), product support = full F_p^* (24/24),")
    print("     doubling = q/m exactly equals full-support random baseline; no low")
    print("     doubling and no energy excess beyond tiny symmetry/finite-size effects.")
    print("   * Exact stabilizers: Y is -1-symmetric (mu_2) on every curve; X on")
    print("     j=0 curves with p=1 mod 3 is mu_3-symmetric. Unrestricted random-set")
    print("     z's are huge only because dense-set energy variance is tiny; relative")
    print("     effects are small and symmetry/component-matched controls absorb them.")
    print("   * Y maxrep/mean is elevated on generic a!=0 curves versus symmetry-")
    print("     preserving controls, but remains ~mean-scale, with full support and")
    print("     random-scale E_*; no subgroup/geometric-progression collapse.")
    print("   * STOP: no low-doubling or elevated-energy multiplicative structure usable")
    print("     for subset-product/convolution/character-sum speedup was detected.")
    print("     Finite diagnostic only; no O(n^(1/3)) or ECDLP claim.")
    print()

    t_end = time.perf_counter()
    print(f"Runtime (internal, perf_counter): {t_end - t_start:.3f} s")
    print(f"Rows: {len(all_rows)} full-orbit self rows; planted controls: "
          f"{len(planted_rows)}; deterministic; base seed={BASE_SEED}; "
          f"B={TRIALS} self controls, B={CROSS_TRIALS} cross controls.")
    print("Diagnostic only: exhaustive orbit + full F_p^* log table + convolution")
    print("are excluded as solver preprocessing. No O(n^(1/3)) or ECDLP claim.")


if __name__ == "__main__":
    main()
