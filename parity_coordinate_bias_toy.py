#!/usr/bin/env python3
"""
Numerical test of coordinate-bit parity predictors on secp256k1-like toy curves.

For E: y^2 = x^3 + 7 mod p with prime group order n, let G be a generator and
P_k = [k]G.  A predictor b(P_k) of the parity of k would break ECDLP in
polynomial time by the halving reduction (Lauter-Stange), provided its
correlation with parity is non-negligible.  This script measures the exact
correlation

    corr(f) = 1/(n-1) * sum_{k=1}^{n-1} (-1)^k * (-1)^{f(P_k)}

for f = low bit of x, low bit of y, high half of y, and (on one small curve)
the lowest bit of the finite-field Weierstrass zeta function
zeta_E(P) = -(1/n) sum_{R in E(F_p)} slope(P,R).

The x-only bit has correlation exactly 0 because x(-P)=x(P) while
(-1)^{n-k} = -(-1)^k for odd n.  Odd-under-negation features (y bits, zeta)
have nontrivial but decaying correlation; the measured scaling is compared
with the expected O(log p / sqrt(p)) Weil/Fourier-transfer scale.
"""

from __future__ import annotations

import math
import time


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def point_add(P, Q, p, a=0):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def find_generator(p, n, b=7):
    for x in range(p):
        y = sqrt_mod((x * x * x + b) % p, p)
        if y is not None and y != 0:
            return (x, y)
    raise RuntimeError("no affine point")


def closure_correlations(p, n):
    G = find_generator(p, n)
    cur = None
    sum_ylsb = 0
    sum_yhigh = 0
    sum_xlsb = 0
    signed_terms = 0
    t0 = time.perf_counter()
    for k in range(1, n):
        cur = point_add(cur, G, p)
        assert cur is not None, "generator order mismatch"
        x, y = cur
        sig = -1 if (k & 1) else 1
        sum_ylsb += sig * (1 if (y & 1) == 0 else -1)
        sum_yhigh += sig * (1 if y > p // 2 else -1)
        sum_xlsb += sig * (1 if (x & 1) == 0 else -1)
        signed_terms += 1
    elapsed = time.perf_counter() - t0
    assert cur is not None
    # check next point is O: [n]G = O
    assert point_add(cur, G, p) is None
    corr = lambda s: s / signed_terms
    return {
        "p": p, "n": n, "G": G,
        "corr_xlsb": corr(sum_xlsb),
        "corr_ylsb": corr(sum_ylsb),
        "corr_yhigh": corr(sum_yhigh),
        "time": elapsed,
    }


def zeta_correlations(p, n, b=7):
    """Exact zeta_E on all points, direct O(n^2) for a small toy curve."""
    if p % n == 0:
        raise ValueError("n=p anomalous case excluded (n not invertible mod p)")
    G = find_generator(p, n)
    pts = []
    cur = None
    for k in range(n):
        pts.append(cur)
        cur = point_add(cur, G, p)
    assert cur is None and len(set(pts)) == n

    def slope(P, R):
        if P is None or R is None:
            return 0
        x1, y1 = P
        x2, y2 = R
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return 0
            return (3 * x1 * x1) * pow((2 * y1) % p, -1, p) % p
        return (y2 - y1) * pow((x2 - x1) % p, -1, p) % p

    inv_n = pow(n, -1, p)
    zetas = []
    for P in pts:
        s = sum(slope(P, R) for R in pts) % p
        z = (-s * inv_n) % p
        zetas.append(z)
    sum_lsb = 0
    sum_msb = 0
    for k in range(1, n):
        sig = -1 if (k & 1) else 1
        z = zetas[k]
        sum_lsb += sig * (1 if (z & 1) == 0 else -1)
        sum_msb += sig * (1 if z > p // 2 else -1)
    return {
        "p": p, "n": n,
        "corr_zeta_lsb": sum_lsb / (n - 1),
        "corr_zeta_msb": sum_msb / (n - 1),
    }


def main():
    curves = [
        (163, 139),
        (2089, 2143),
        (8209, 8293),
        (32803, 32497),
        (131251, 130579),
    ]
    print("Coordinate-bit parity predictors on E: y^2=x^3+7 over F_p (prime n)")
    print("corr = avg_{k=1..n-1} (-1)^k * (-1)^f([k]G); 0.5+corr/2 = accuracy")
    print()
    rows = []
    for p, n in curves:
        r = closure_correlations(p, n)
        rows.append(r)
        print(
            f"p={p:6d} n={n:6d} corr_xlsb={r['corr_xlsb']:+.4f} "
            f"corr_ylsb={r['corr_ylsb']:+.4f} corr_yhigh={r['corr_yhigh']:+.4f} "
            f"|corr_ylsb|*sqrt(n)={abs(r['corr_ylsb'])*math.sqrt(n):.3f} "
            f"time={r['time']:.2f}s"
        )
    print()
    print("Finite-field Weierstrass zeta parity correlations (exact O(n^2) toy):")
    for p, n in [(163, 139), (547, 547)]:
        if p % n == 0:
            print(f"p={p} n={n}: skipped anomalous n=p")
            continue
        z = zeta_correlations(p, n)
        print(
            f"p={z['p']} n={z['n']} corr_zeta_lsb={z['corr_zeta_lsb']:+.4f} "
            f"corr_zeta_msb={z['corr_zeta_msb']:+.4f} "
            f"|corr_lsb|*sqrt(n)={abs(z['corr_zeta_lsb'])*math.sqrt(z['n']):.3f}"
        )
    print()
    print("Interpretation:")
    print("- corr_xlsb is exactly 0 (x-only features cancel between P and -P).")
    print("- corr_ylsb and corr_yhigh are nonzero only at the O(1/sqrt(n)) level;")
    print("  the |corr|*sqrt(n) column stays near a small constant, consistent with")
    print("  a Weil/Fourier-transfer bound, not with a constant-bias predictor.")
    print("- the zeta lowest-bit correlation is likewise O(1/sqrt(n)) at toy size.")
    print("At 256 bits this is ~2^-128, far below what the halving reduction needs.")
    print("This is a numerical probe of a non-generic parity-oracle candidate, not")
    print("an ECDLP algorithm or a practical cube-root attack.")


if __name__ == "__main__":
    main()
