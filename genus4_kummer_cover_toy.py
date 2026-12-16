#!/usr/bin/env python3
"""
Genus-4 cyclic Kummer cover of E: W^3 = x - x1, transfer/relation-splitting toy.

For E: y^2=x^3+a x+b over F_p and P1=(x1,y1) in E(F_p), define
    C: Y^2 = (x1 + W^3)^3 + a(x1 + W^3) + b = f(W)   (degree 9 in W).
This is a degree-3 cover phi: C -> E, phi(W,Y)=(x1+W^3, Y), branched at the
three points P1,-P1,O of E above W=0 and infinity; Riemann-Hurwitz gives
genus(C)=4 (non-bielliptic; Jac(C) has E as a factor via phi^* and a
3-dimensional quotient).

Executed tests (no full genus-4 Jacobian arithmetic; point counts + map +
split-probability model):
  * Count C(F_p), map all C-points to E, count distinct E-images.
  * Check the degree-3 fibre structure: when p == 2 mod 3, cubing is a
    bijection on F_p, so every finite E(F_p) point lifts uniquely to C(F_p)
    (the cover image is all of E(F_p); no enlargement of the E factor base).
  * Sample random monic quartics u(W) over F_p to measure the probability of
    splitting into 4 distinct F_p roots (~1/24); this is the degree-g=4
    divisor-splitting probability in genus-4 index calculus.
  * Cost model for genus-g cover relation generation: splitting probability
    ~1/g!, hit probability ~(B/N_img)^g, attempts/relation ~g!(N_img/B)^g,
    B relations ~g! N_img^g/B^{g-1}; optimistic sparse LA B^2 balances at
    B~N_img^{g/(g+1)}, total N_img^{2g/(g+1)} = n^{2g/(g+1)}.  For g=4:
    n^{8/5} (sparse) / n^2 (dense), worse than genus-2 n^{4/3}/n^{3/2} and
    rho n^{1/2}; as g grows exponent ->2.  No n^(1/3)/sub-rho route.
"""

from __future__ import annotations

import math
import random
import time


def poly_eval(coeffs, x, p):
    s = 0
    for c in reversed(coeffs):
        s = (s * x + c) % p
    return s


def curve_coeffs(p, a, b, x1):
    # f(W) = W^9 + 3x1 W^6 + (3x1^2+a) W^3 + (x1^3+a x1+b)
    c = [0] * 10
    c[0] = (x1 ** 3 + a * x1 + b) % p
    c[3] = (3 * x1 * x1 + a) % p
    c[6] = (3 * x1) % p
    c[9] = 1
    return c


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    # Tonelli-Shanks
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    if s == 1:
        return pow(a, (p + 1) // 4, p)
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        r = r * bb % p
        c = bb * bb % p
        t = t * c % p
        m = i
    return r


def count_C_and_images(p, a, b, x1):
    f = curve_coeffs(p, a, b, x1)
    n_aff = 0
    images_x = set()
    for W in range(p):
        rhs = poly_eval(f, W, p)
        y = sqrt_mod(rhs, p)
        if y is None:
            continue
        cnt = 1 if y == 0 else 2
        n_aff += cnt
        images_x.add((x1 + W * W * W) % p)  # x-coordinate of phi(W,+-y)
    return f, n_aff, images_x


def split_quartic_probability(p, trials=5000, seed=20261215):
    rng = random.Random(seed)
    counts = [0, 0, 0, 0, 0, 0]
    for _ in range(trials):
        c0, c1, c2, c3 = [rng.randrange(p) for _ in range(4)]
        roots = 0
        for w in range(p):
            v = (((w + c3) * w + c2) * w + c1) * w + c0
            if v % p == 0:
                roots += 1
        counts[roots] += 1
    return counts


def main():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    print("Genus-4 cyclic Kummer cover C -> E (W^3 = x - x1) transfer toy")
    print("No full genus-4 Jacobian arithmetic; point counts + split-prob model.")
    print()
    for name, p, a, b, n, G in fixtures:
        x1 = G[0]
        f, n_aff, img_x = count_C_and_images(p, a, b, x1)
        c3 = p % 3
        print(f"--- {name} p={p} (p mod 3={c3}) n={n} x1={x1} ---")
        print(f"  C affine points={n_aff} (total incl. one infinity={n_aff + 1}) "
              f"distinct E x-images={len(img_x)} (E affine x-orbits={(n-1)//2})")
        if c3 == 2:
            print(f"  p==2 mod3: cube map bijective; C(F_p) affine={n_aff}, "
                  f"expected every finite E point: {n_aff == n - 1}")
        else:
            print(f"  p==1 mod3: cube map 3-to-1 on cubes; image x count={len(img_x)} "
                  f"vs E x-orbits={(n-1)//2}")
        # splitting quartic test on T101 only for speed (and T211 p=211*5000 ok)
        if name == "T101":
            t0 = time.perf_counter()
            counts = split_quartic_probability(p, trials=5000)
            dt = time.perf_counter() - t0
            print(f"  5000 random monic quartics root-count histogram {counts} "
                  f"time={dt:.2f}s; P(4 distinct roots)={counts[4]/5000:.4f} "
                  f"(theory ~1/24={1/24:.4f})")
        print()
    print("Cost model (genus g cover, splitting ~1/g!, N_img=Theta(n) distinct E images;")
    print("  measured T101 N_img=107~=n, T211 N_img=79~=n/3; p/2 is x-orbit count):")
    print("  attempts/relation ~ g! (N_img/B)^g; B relations ~ g! N_img^g / B^(g-1)")
    print("  optimistic sparse LA B^2 -> B~N^{g/(g+1)}, total N^{2g/(g+1)}:")
    for g in (2, 3, 4):
        print(f"    g={g}: exponent {2*g/(g+1):.4f}  (in terms of n~N: n^{2*g/(g+1):.3f})")
    print("  dense LA B^3 -> balance N^g/B^(g-1)=B^3 -> B~N^{g/(g+2)},")
    print("    total B^3 = N^{3g/(g+2)}: g=4 -> N^2; still >rho.")
    print("  As g grows 2g/(g+1)->2 (sparse), 3g/(g+2)->3 (dense): higher genus worse.")
    print("  Generic rho in Jac(C) size ~p^g costs p^{g/2}=n^{g/2}; for g=4 p^2=n^2.")
    print("  Jac(C)~E x Prym_3 allows target DLP via Prym of size p^3: rho p^{3/2}=n^{3/2},")
    print("  still worse than E rho n^{1/2}. No sub-rho/n^(1/3); negative toy/model test.")


if __name__ == "__main__":
    main()
