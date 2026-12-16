#!/usr/bin/env python3
"""
correspondence_divisors_toy.py

Exact/diagnostic tiny study of divisors and correspondences on E x E for
Idea 9 (FRESH_20_RESEARCH_IDEAS_20261216.md; RESEARCH_LOG Sec. 234).

Deterministic.  Exhaustive orbit/graph tables are used for diagnostics only.
No O(n^(1/3)), sub-rho, or practical ECDLP claim is made.
Repaired after CORRESPONDENCE_DIVISORS_AUDIT.md: corrected containment
criterion/counterexample ranks, rank-4 NS over Fbar_p, x([m]P) degree 2m^2,
Hecke asides, and control skip notes (see CORRESPONDENCE_DIVISORS_FIX_NOTE.md).

Run from C:\\dev\\math-opencode:
    python correspondence_divisors_toy.py > correspondence_divisors_output.txt
"""
import sys
import time
import random

SEED = 20261216
T0 = time.time()

# ---------------------------------------------------------------------------
# Fixtures: same prime-order ordinary curves as prior workspace toys.
# name, p, a, b (curve y^2=x^3+a x+b), n, G, public target k
# ---------------------------------------------------------------------------
FIXTURES = [
    ("E11_13", 11, 1, 6, 13, (2, 4), 4),
    ("E17_11", 17, 2, 6, 11, (1, 3), 4),
    ("E23_31", 23, 5, 1, 31, (0, 1), 4),
    ("T101", 101, 59, 6, 107, (78, 4), 37),
    ("T211", 211, 166, 158, 227, (155, 121), 73),
]


# ---------------------------------------------------------------------------
# Basic arithmetic / elliptic-curve group law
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


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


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
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    if k < 0:
        if P is None:
            return None
        k = -k
        P = (P[0], (-P[1]) % p)
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def count_curve_points(p, a, b):
    cnt = 1  # O
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        cnt += 1 + legendre(rhs, p)
    return cnt


def build_fixture(name, p, a, b, n, G, k_target):
    assert is_prime(p) and p > 3 and is_prime(n), name
    npts = count_curve_points(p, a, b)
    assert npts == n, f"{name}: #E={npts} != n={n}"
    assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
    pts = [None] * n
    P = G
    for i in range(1, n):
        pts[i] = P
        P = ec_add(P, G, p, a)
    assert P is None, f"{name}: G has wrong order"
    # distinct points
    assert len(set(pts[1:])) == n - 1
    Q_target = pts[k_target]
    return pts, Q_target


# ---------------------------------------------------------------------------
# Exact linear algebra over F_p (small matrices, pure Python)
# ---------------------------------------------------------------------------
def rank_mod(rows, mod):
    if not rows:
        return 0
    A = [[v % mod for v in row] for row in rows]
    nr = len(A)
    nc = len(A[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, mod)
        A[r] = [(v * inv) % mod for v in A[r]]
        for i in range(r + 1, nr):
            f = A[i][c]
            if f:
                rowr = A[r]
                rowi = A[i]
                A[i] = [(rowi[j] - f * rowr[j]) % mod for j in range(nc)]
        r += 1
        if r == nr:
            break
    return r


def nullspace_vector(row, mod):
    """One nonzero kernel vector of a single nonzero row over F_mod."""
    m = len(row)
    piv = None
    for j, v in enumerate(row):
        if v % mod:
            piv = j
            break
    assert piv is not None
    free = 0 if piv != 0 else 1
    inv = pow(row[piv] % mod, -1, mod)
    c = [0] * m
    c[free] = 1
    c[piv] = (-row[free] * inv) % mod
    # verify
    assert sum(c[j] * row[j] for j in range(m)) % mod == 0
    return c


# ---------------------------------------------------------------------------
# Basis of H^0(O_E(a O)) = L(a O), dimension a for a >= 1.
# Basis functions: x^i (pole order 2i) and y x^i (pole order 2i+3).
# We store (kind, i): kind=0 -> x^i, kind=1 -> y*x^i.
# ---------------------------------------------------------------------------
def pole_basis(a):
    items = []
    for i in range(a // 2 + 1):
        items.append((2 * i, 0, i))
    if a >= 3:
        for i in range((a - 3) // 2 + 1):
            items.append((2 * i + 3, 1, i))
    items.sort(key=lambda t: (t[0], t[1], t[2]))
    bas = [(kind, i) for (_, kind, i) in items]
    assert len(bas) == a, (a, len(bas))
    return bas


def eval_basis(bas, P, p):
    """Evaluate all basis sections at a non-O point P=(x,y)."""
    x, y = P
    xs = [1]
    for _ in range(max([i for (_, i) in bas] + [0])):
        xs.append((xs[-1] * x) % p)
    out = []
    for kind, i in bas:
        v = xs[i]
        if kind == 1:
            v = (v * y) % p
        out.append(v)
    return out


# ---------------------------------------------------------------------------
# F_{p^2} arithmetic for an exact point-count check on tiny fixtures
# Element (u, v) = u + v*s, s^2 = d (nonsquare d in F_p).
# ---------------------------------------------------------------------------
def fp2_find_nonsquare(p):
    for d in range(2, p):
        if legendre(d, p) == -1:
            return d
    raise RuntimeError("no nonsquare")


def fp2_mul(A, B, p, d):
    u1, v1 = A
    u2, v2 = B
    return ((u1 * u2 + d * v1 * v2) % p, (u1 * v2 + v1 * u2) % p)


def fp2_add(A, B, p):
    return ((A[0] + B[0]) % p, (A[1] + B[1]) % p)


def fp2_pow(A, e, p, d):
    R = (1, 0)
    B = A
    while e:
        if e & 1:
            R = fp2_mul(R, B, p, d)
        B = fp2_mul(B, B, p, d)
        e >>= 1
    return R


def count_E_fp2(p, a, b):
    d = fp2_find_nonsquare(p)
    q = p * p
    cnt = 1  # O
    for u in range(p):
        for v in range(p):
            x = (u, v)
            x2 = fp2_mul(x, x, p, d)
            x3 = fp2_mul(x2, x, p, d)
            rhs = fp2_add(fp2_add(x3, (a * u % p, a * v % p), p), (b, 0), p)
            if rhs == (0, 0):
                cnt += 1
            elif fp2_pow(rhs, (q - 1) // 2, p, d) == (1, 0):
                cnt += 2
    return cnt


# ---------------------------------------------------------------------------
# Intersection form on W = span(F1, F2, Delta)
# F1 = {O} x E, F2 = E x {O}, Delta = diagonal.
# F1.F2 = 1, F1^2 = F2^2 = Delta^2 = 0, F1.Delta = F2.Delta = 1.
# ---------------------------------------------------------------------------
def inter(u, v):
    # u, v = (a,b,c) in basis (F1,F2,Delta)
    a, b, c = u
    ap, bp, cp = v
    # Gram matrix [[0,1,1],[1,0,1],[1,1,0]]
    return (b * ap + c * ap) + (a * bp + c * bp) + (a * cp + b * cp)


def graph_class(m):
    """Class of graph Gamma_m of [m] on E x E, valid for integer m."""
    return (m * (m - 1), 1 - m, m)


F1 = (1, 0, 0)
F2 = (0, 1, 0)
DELTA = (0, 0, 1)


def fmt_vec(v):
    return f"({v[0]},{v[1]},{v[2]})"


def section_title(s):
    print()
    print("=" * 78)
    print(s)
    print("=" * 78)


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main():
    print("correspondence_divisors_toy.py")
    print("Idea 9: divisors/correspondences in E x E and low-degree data through (G,Q)")
    print(f"Deterministic; seed={SEED}; no O(n^(1/3))/ECDLP claim.")
    print("Convention: class aF1+bF2 is realized by pr1^*O(aO) tensor pr2^*O(bO),")
    print("  h^0 = a*b for a,b>=1; F1={O}xE, F2=Ex{O}, Delta=diagonal.")
    print("All exhaustive orbit/graph tables are diagnostics only.")

    data = {}
    section_title("0. Fixtures and exact verification")
    print(f"{'name':8s} {'p':>5s} {'a':>5s} {'b':>5s} {'n':>5s} {'G':>12s} "
          f"{'k_tgt':>5s} {'Q_tgt':>12s} {'t=p+1-n':>8s} {'ordinary?':>9s}")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        pts, Q = build_fixture(name, p, a, b, n, G, k_tgt)
        data[name] = dict(name=name, p=p, a=a, b=b, n=n, G=G, k=k_tgt,
                          Q=Q, pts=pts, t=p + 1 - n)
        # verify Q=[k]G
        assert ec_mul(k_tgt, G, p, a) == Q
        ordinary = (p + 1 - n) % p != 0
        print(f"{name:8s} {p:5d} {a:5d} {b:5d} {n:5d} {str(G):>12s} "
              f"{k_tgt:5d} {str(Q):>12s} {p + 1 - n:8d} {str(ordinary):>9s}")
        print(f"         verified #E(F_p)={n} prime, ord(G)=n, [k]G=Q; t odd nonzero => ordinary")
        print(f"         (already CM over Fbar_p): NS(E x E) rank 4 over Fbar_p and F_p; W rank 3 [theoretical/Tate]")

    # -----------------------------------------------------------------------
    # 1. Graph divisor class / intersection invariants
    # -----------------------------------------------------------------------
    section_title("1. Graph Gamma_m of [m]: class in W=<F1,F2,Delta> and intersections")
    print("Formula [Gamma_m] = m(m-1) F1 + (1-m) F2 + m Delta  [theoretical, derived")
    print("from Gamma_m.F1=1, Gamma_m.F2=m^2, Gamma_m.Delta=(m-1)^2 and the Gram matrix;")
    print("a=m(m-1) is quadratic in m while b=1-m and c=m are linear].")
    print("Gram matrix of (F1,F2,Delta): [[0,1,1],[1,0,1],[1,1,0]], det=2,")
    print("signature (1,2) [theoretical]; K_S=0 so Gamma_m^2=0 => arithmetic genus 1.")
    ok = True
    for m in range(-8, 9):
        D = graph_class(m)
        if inter(D, F1) != 1: ok = False
        if inter(D, F2) != m * m: ok = False
        if inter(D, DELTA) != (m - 1) ** 2: ok = False
        if inter(D, D) != 0: ok = False
        for l in range(-8, 9):
            if inter(D, graph_class(l)) != (m - l) ** 2:
                ok = False
    print(f"Exact interval check m,l in [-8,8]: class/intersection identities PASS={ok}")
    # Kunneth/RR h^0 checks: h^0(aF1+bF2) = a*b
    print("h^0(O(aO) x O(bO)) = a*b for a,b>=1 [theoretical RR/Kunneth]; checked basis sizes:")
    print("  " + ", ".join(f"h0({a},{b})={len(pole_basis(a))*len(pole_basis(b))}"
                             for (a, b) in [(1, 1), (1, 2), (2, 2), (2, 3), (3, 3),
                                            (3, 4), (4, 4), (8, 2), (18, 2)]))
    print()
    print("Sample graph classes/degrees (m as integer endomorphism; product polarization")
    print("L=O(3O) x O(3O)=3F1+3F2 gives degree L.Gamma_m = 3(1+m^2); division")
    print("polynomial psi_m has pole degree m^2-1 [theoretical]):")
    print(f"{'m':>4s} {'class (a,b,c)':>16s} {'G.F1':>5s} {'G.F2=m^2':>8s} "
          f"{'G.Delta':>7s} {'deg_L':>8s} {'psi_pole':>8s} {'G^2':>4s}")
    for m in [0, 1, 2, 3, 5, 10]:
        D = graph_class(m)
        psi_pole = (m * m - 1) if m >= 1 else 0
        print(f"{m:4d} {fmt_vec(D):>16s} {inter(D, F1):5d} {inter(D, F2):8d} "
              f"{inter(D, DELTA):7d} {3 * (1 + m * m):8d} {psi_pole:8d} {inter(D, D):4d}")
    print("As an equation/rational map, x o [m] : E -> P^1 has degree 2m^2 (deg[m]*deg x);")
    print("the induced Lattes map on the x-line P^1 -> P^1 has degree m^2. Division-")
    print("polynomial/Lattes data has Theta(m^2) coefficients; naive graph data is huge.")
    print()
    print("Balanced lift of target scalar: for k in Z/n, lift m_bal in [-n/2,n/2] gives")
    print("the lowest-degree curve Gamma_m with the SAME E(F_p) graph points. All lifts")
    print("m+tn share the E(F_p) graph point set but differ as algebraic curves over Fbar.")
    print(f"{'name':8s} {'n':>5s} {'k_tgt':>5s} {'m_bal':>6s} {'|m_bal|':>7s} "
          f"{'class(m_bal)':>18s} {'deg_L=3(1+m^2)':>15s} {'max_k deg_L':>12s}")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        d = data[name]
        pts = d['pts']
        m = k_tgt if k_tgt <= n // 2 else k_tgt - n
        max_m = (n - 1) // 2
        print(f"{name:8s} {n:5d} {k_tgt:5d} {m:6d} {abs(m):7d} "
              f"{fmt_vec(graph_class(m)):>18s} {3 * (1 + m * m):15d} "
              f"{3 * (1 + max_m * max_m):12d}")
    print("Target scalar classes can also use positive representative k_tgt:")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        D = graph_class(k_tgt)
        print(f"  {name:8s}: k_tgt={k_tgt:3d}, class={fmt_vec(D)}, m^2={k_tgt*k_tgt}, "
              f"deg_L={3 * (1 + k_tgt * k_tgt)}")
    print()
    print("Frobenius graph and rank-4 NS lattice [theoretical]:")
    print("Ordinary E/F_p is already CM over Fbar_p (End_Fbar_p(E) rank 2), so")
    print("NS(E x E)_Fbar_p has rank 4 too; W=<F1,F2,Delta> is a rank-3 sublattice of")
    print("NS (rank 4 over both Fbar_p and F_p by Deuring/Tate). Gamma_pi has deg pi=p,")
    print("deg(pi-id)=n, Gamma_pi^2=0, and is k-independent.")
    print("Its W-projection solves b+c=1, a+c=p, a+b=n, giving half-integral (a,b,c)")
    print("since t=p+1-n is odd; the extra NS component beyond W is fixed by E, not k.")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        t = p + 1 - n
        print(f"  {name:8s}: t={t:4d}, W-projection of Gamma_pi = "
              f"((2p-t)/2, 1-t/2, t/2) = ({p - t/2:.1f}, {1 - t/2:.1f}, {t/2:.1f})")

    # -----------------------------------------------------------------------
    # 2. Rational vs geometric intersection/point-count invariants
    # -----------------------------------------------------------------------
    section_title("2. Rational intersections and zeta point counts: k-blind data")
    print("Represent E(F_p) as indices i in Z/n with P_i=[i]G. Then the E(F_p) graph is")
    print("Gamma_k(F_p) = {(i, k i mod n) : i in Z/n}, size n for every k in Z/n.")
    print("Rational intersection sizes:")
    print(" |Gamma_k cap F1| = 1; |Gamma_k cap F2| = 1 if k!=0 else n;")
    print(" |Gamma_k cap Delta| = n if k==1 else 1;")
    print(" |Gamma_k cap Gamma_l| = n if k==l (same F_p point set) else 1.")
    print("For distinct k,l in Z/n, ALL rational intersections are exactly {(O,O)}:")
    print("n(n-1) pairs checked per fixture below (exact formula, verified explicitly on")
    print("small fixtures and via set intersections).  Geometric intersections use the")
    print("chosen integer lifts m(k), m(l) and equal 1, m^2, (m-1)^2, (m-l)^2.")
    print()
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        d = data[name]
        pts = d['pts']
        # explicit graph sets of index pairs for all k
        gsets = {}
        for k in range(n):
            gsets[k] = frozenset((i, (k * i) % n) for i in range(n))
            assert len(gsets[k]) == n
        # verify formula and set intersections (all k,l for tiny; formula all, sample sets big)
        bad = 0
        # check k=0,1,Delta etc
        for k in range(n):
            s = gsets[k]
            cF1 = sum(1 for (i, j) in s if i == 0)
            cF2 = sum(1 for (i, j) in s if j == 0)
            cD = sum(1 for (i, j) in s if i == j)
            if cF1 != 1: bad += 1
            if cF2 != (n if k == 0 else 1): bad += 1
            if cD != (n if k == 1 else 1): bad += 1
        # distinct graph set intersections: check all pairs for n<=31; formula/sample for big
        if n <= 31:
            for k in range(n):
                for l in range(k + 1, n):
                    if len(gsets[k] & gsets[l]) != 1: bad += 1
            pair_note = f"all {n*(n-1)//2} distinct-pair set intersections verified"
        else:
            rr = random.Random(SEED + n)
            sampled_pairs = set()
            checked_pairs = 0
            while checked_pairs < 2000:
                k = rr.randrange(n); l = rr.randrange(n)
                if k == l:
                    continue
                pair = (k, l) if k < l else (l, k)
                if pair in sampled_pairs:
                    continue
                sampled_pairs.add(pair)
                checked_pairs += 1
                if len(gsets[k] & gsets[l]) != 1:
                    bad += 1
            pair_note = ("2000 sampled distinct unordered k!=l pair set intersections "
                         "verified (without replacement); formula exact")
        print(f"{name:8s}: graph sets size={n}; F1/F2/Delta rational counts OK; "
              f"{pair_note}; violations={bad}")
    print()
    print("Example table E11_13 (n=13): k, balanced lift m, class(m), algebraic vs rational")
    print("intersections with F2/Delta (balanced lift used for algebraic columns):")
    d = data['E11_13']; n = d['n']; pts = d['pts']
    print(f"{'k':>2s} {'m_bal':>5s} {'class(m_bal)':>16s} {'alg.F2':>6s} {'rat.F2':>6s} "
          f"{'alg.Del':>7s} {'rat.Del':>7s} {'#graph':>6s}")
    for k in range(n):
        m = k if k <= n // 2 else k - n
        D = graph_class(m)
        ratF2 = n if k == 0 else 1
        ratDel = n if k == 1 else 1
        print(f"{k:2d} {m:5d} {fmt_vec(D):>16s} {m*m:6d} {ratF2:6d} "
              f"{(m-1)*(m-1):7d} {ratDel:7d} {n:6d}")
    print("Note e.g. k=12 has balanced lift m=-1: Gamma_{-1} has algebraic")
    print("intersections F2:1, Delta:4, but rational intersections F2:1, Delta:1; positive")
    print("lift m=12 is a different algebraic curve with the same 13 rational graph points.")
    print()
    print("Zeta/point counts: Gamma_m is isomorphic to E over F_p via pr1, so")
    print("#Gamma_m(F_{p^r}) = #E(F_{p^r}) for every m and r [theoretical]. Exact F_p and")
    print("F_{p^2} counts below verify the Frobenius formula for tiny fixtures:")
    print(f"{'name':8s} {'t':>4s} {'#E(Fp)=n':>9s} {'#E(Fp2) formula':>16s} "
          f"{'#E(Fp2) direct':>16s} {'#E(Fp3) formula':>16s}")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        t = p + 1 - n
        n1 = n
        n2 = p * p + 1 - (t * t - 2 * p)
        n3 = p ** 3 + 1 - (t ** 3 - 3 * p * t)
        if p <= 23:
            direct = count_E_fp2(p, a, b)
            assert direct == n2
            dstr = f"{direct:16d}"
        else:
            dstr = f"{'skipped(direct p>23)':>16s}"
        print(f"{name:8s} {t:4d} {n1:9d} {n2:16d} {dstr} {n3:16d}")
    print("All graphs of all lifts have identical rational point counts over every F_{p^r};")
    print("point counts cannot see m. Only the embedding/class (quadratic in m) can.")

    # -----------------------------------------------------------------------
    # 3. Low-degree divisors through (G,Q): count targets fitting
    # -----------------------------------------------------------------------
    section_title("3. Low-degree divisors in |aF1+bF2| through (G,Q): all targets fit")
    print("Linear system L(aO) x L(bO) has dim h^0=a*b. For Q_k=[k]G, k=1..n-1 (Q!=O),")
    print("eval row at (G,Q_k) has entries f_i(G)g_j(Q_k); exact rank over F_p:")
    print("rank=1 for every k, so solution space dim h^0-1 and projective dimension h^0-2.")
    print("For (1,1), h^0=1: the unique divisor is F1+F2, which contains (G,Q) iff Q=O")
    print("(k=0); thus 1 target fits. For every a,b>=1 with a*b>=2, curves through (G,Q_k)")
    print("exist for ALL k=1..n-1, plus k=0 (divisor aF1+bF2 contains (G,O)), so all n fit.")
    print("Plane-cubic bidegree (1,1) over |3O| is our (a,b)=(3,3): h^0=9, proj dim 7.")
    print()
    classes_ld = [(1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (3, 2), (3, 3), (4, 4)]
    basis_cache = {}
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        d = data[name]; pts = d['pts']
        Gpt = pts[1]
        print(f"--- {name}: p={p}, n={n} ---")
        print(f"{'(a,b)':>7s} {'h0':>4s} {'rank set(k!=0)':>15s} {'sol_dim':>7s} "
              f"{'proj_dim':>8s} {'#curves thru pt':>22s} {'#k!=0 fit':>9s} {'#all k fit':>10s}")
        for (aa, bb) in classes_ld:
            for x in (aa, bb):
                if x not in basis_cache:
                    basis_cache[x] = pole_basis(x)
            ba = basis_cache[aa]; bbp = basis_cache[bb]
            h0 = aa * bb
            ranks = set()
            for k in range(1, n):
                Qk = pts[k]
                va = eval_basis(ba, Gpt, p)
                vb = eval_basis(bbp, Qk, p)
                row = [(va[i] * vb[j]) % p for i in range(len(ba))
                       for j in range(len(bbp))]
                r = rank_mod([row], p)
                ranks.add(r)
            r = list(ranks)[0]
            assert ranks == {1}
            sol_dim = h0 - r
            proj_dim = sol_dim - 1
            if sol_dim == 0:
                ncurves = 0
            else:
                ncurves = (p ** sol_dim - 1) // (p - 1)
            k_nonzero_fit = (n - 1) if sol_dim > 0 else 0
            k_all_fit = n if sol_dim > 0 else 1  # (1,1): only k=0
            print(f"{str((aa,bb)):>7s} {h0:4d} {str(sorted(ranks)):>15s} {sol_dim:7d} "
                  f"{proj_dim:8d} {ncurves:22d} {k_nonzero_fit:9d} {k_all_fit:10d}")
        print()

    # Fiber-candidate diagnostics for explicit curves through (G,Q_target)
    print("Fiber rule [theoretical]: for C in |aF1+bF2| (class aF1+bF2), the intersection")
    print("C cap ({G}xE) is a degree-b divisor in |bO| on E. If Q in it, b=1 forces")
    print("Q=O or vertical-fiber containment; b=2 forces Q+(-Q) (only targets Q,-Q =>")
    print("scalar candidates k and n-k); b>=3 leaves a variable residual divisor.")
    print("Explicit horizontal sections through (G,Q) and their rational fibers over P=G:")
    print("(label-aware k lists use the exhaustive orbit table; the curve yields target")
    print(" POINTS, and converting a target point to its scalar is ECDLP -- true k appears")
    print(" in the list only because the diagnostic already has scalar labels.)")
    print(f"{'name':8s} {'class':>7s} {'section':>14s} {'deg b':>5s} {'#F_p fiber':>10s} "
          f"{'candidate k labels (incl true k)':>40s}")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        d = data[name]; pts = d['pts']; Q = d['Q']; xQ, yQ = Q
        # index lookup
        idx = {pts[i]: i for i in range(1, n)}
        idx[None] = 0
        # class (1,2) and (2,2): section x_2 - xQ
        for (aa, bb, secname) in [(1, 2, "x2-xQ"), (2, 2, "x2-xQ"),
                                  (2, 3, "y2-yQ"), (3, 3, "y2-yQ")]:
            fib = []
            for j in range(1, n):
                xj, yj = pts[j]
                if secname == "x2-xQ":
                    hit = (xj == xQ)
                else:
                    hit = (yj == yQ)
                if hit:
                    fib.append(j)
            # also check O: x/y functions have pole order = b here, no zero at O
            # sort labels
            fib_sorted = sorted(fib)
            assert k_tgt in fib_sorted
            assert len(fib_sorted) <= bb
            print(f"{name:8s} {str((aa,bb)):>7s} {secname:>14s} {bb:5d} {len(fib_sorted):10d} "
                  f"{str(fib_sorted):>40s}")
        # explicit check of (1,2) unique curve is horizontal x2-xQ:
        # evaluator space dim2: [1, xQ] on L(O) x L(2O) basis {1} x {1,x}.
    print("For b=2 the fiber labels are exactly {k_tgt, n-k_tgt} (both listed above).")
    print("For b=3 the rational fiber is the set of F_p points with y=y_Q: 1 or 3 points;")
    print("when it is 1, the only point is Q itself, so label-aware k-count is 1, but the")
    print("curve has revealed only the already-known point Q, not its discrete log.")

    # -----------------------------------------------------------------------
    # 4. Low-degree curve through (G,Q) vs graph: rational vs geometric counts
    # -----------------------------------------------------------------------
    section_title("4. A low-degree curve C through (G,Q) intersects Gamma_k: rational vs algebraic")
    print("C = section 1(x)(x2-xQ) in H^0(O(2O) x O(2O)), class 2F1+2F2, whose zero")
    print("divisor is 2F1 + E x {Q} + E x {-Q} (support F1 union two horizontal fibers).")
    print("Its fiber over G is Q+(-Q) as a degree-2 divisor. Rational support intersection")
    print("with Gamma_k: always (O,O) from F1, plus for k!=0 the two points")
    print("  P = +-[k^{-1} k_tgt]G (since [k] is a bijection on E(F_p)).")
    print("So rational support count is 3 for every k!=0 and 1 for k=0 (only (O,O)).")
    print("Algebraic intersection with Gamma_m is C.Gamma_m = 2*1+2*m^2 = 2+2m^2.")
    print(f"{'name':8s} {'n':>5s} {'k_tgt':>5s} {'rat support k=1..n-1':>22s} "
          f"{'rat k=0':>8s} {'alg C.Gamma_k_tgt':>18s}")
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        d = data[name]; pts = d['pts']; Q = d['Q']; xQ = Q[0]
        counts = {}
        for k in range(n):
            # support point (O,O) from the F1 component is on every Gamma_k
            c = 1
            for i in range(1, n):
                P = pts[i]
                Qk = pts[(k * i) % n]
                if Qk is not None and Qk[0] == xQ:
                    c += 1
            counts[k] = c
        nonzero_vals = sorted(set(counts[k] for k in range(1, n)))
        # algebraic intersection class (2,2) with Gamma_{k_tgt}: 2+2*k^2
        alg = 2 + 2 * k_tgt * k_tgt
        print(f"{name:8s} {n:5d} {k_tgt:5d} {str(nonzero_vals):>22s} "
              f"{counts[0]:8d} {alg:18d}")
    print("Every distinct nonzero target has the same rational support intersection count 3")
    print("with this fixed C; the algebraic intersection 2+2m^2 is quadratic in m and")
    print("invisible from rational points without enumerating the graph/non-rational torsion.")

    # -----------------------------------------------------------------------
    # 5. Curves containing the graph: corrected criterion and evaluation-rank tests
    # -----------------------------------------------------------------------
    section_title("5. Curves containing Gamma_m and low-degree graph detection controls")
    print("Corrected containment criterion [theoretical; repaired after audit]:")
    print("If D effective of class aF1+bF2 contains Gamma_m (m>=1), write")
    print("  x = a-m^2 = R.F2,  y = b-1 = R.F1,  R = D-Gamma_m = (x+m, y+m, -m).")
    print("Then R^2 = 2(xy-m^2) and R.Gamma_l = x + y l^2 + 2 m l.")
    print("R effective => nef => x>=0, y>=0, R^2>=0 => x,y>=1 and xy>=m^2; i.e.")
    print("  a >= m^2+1,  b >= 2,  (a-m^2)(b-1) >= m^2.")
    print("Conversely xy>m^2 => R^2>0, R.(F1+F2)=x+y>0 => R ample, h^0(R)=xy-m^2>0,")
    print("so D=Gamma_m+R is effective. Boundary xy=m^2: some classes effective")
    print("(e.g. (x,y)=(m^2,1) gives R=Gamma_{-m}; (m,m) gives R=m Gamma_{-1}).")
    print("Minimum h^0 survives: ab=(m^2+x)(y+1)>=4m^2 with equality iff (x,y)=(m^2,1),")
    print("uniquely (a,b)=(2m^2,2), D=Gamma_m union Gamma_{-m}, h^0=4m^2, x(Q)=x([m]P).")
    print("But (2m^2,2) is NOT the unique minimum class: m=2 counterexamples")
    print("(5,5),(5,6),(6,3),(7,3) contain Gamma_2 despite a<8; m=3 (10,10),(10,11),")
    print("(12,4) contain Gamma_3 despite a<18; min a is m^2+1 at (m^2+1,m^2+2),")
    print("min a+b is (m+1)^2 at (m^2+m,m+1). Containment requires m<=sqrt(a-1) and")
    print("b>=1+m^2/(a-m^2), not m<=sqrt(a/2). Overall barrier: a>=m^2+1, h^0>=4m^2.")
    print()
    print("Exact evaluation ranks of |aF1+bF2| on graph point sets S (P!=O rows, n-1 rows).")
    print("Rank < h0 means a nonzero curve in |aF1+bF2| vanishes on S.")
    print("Controls: actual graphs of small k (planted low-degree graphs), generic k, and")
    print("5 deterministic random permutation graphs (seed fixed, fixtures with n>=31).")

    def graph_points(pts, n, k):
        return [(pts[i], pts[(k * i) % n]) for i in range(1, n)]

    def perm_points(pts, n, perm):
        return [(pts[i], pts[perm[i]]) for i in range(1, n)]

    def eval_rank(points, aa, bb, p, ba, bbp):
        rows = []
        for (P, Q) in points:
            va = eval_basis(ba, P, p)
            vb = eval_basis(bbp, Q, p)
            row = []
            for i in range(len(ba)):
                for j in range(len(bbp)):
                    row.append((va[i] * vb[j]) % p)
            rows.append(row)
        return rank_mod(rows, p)

    # Exact rank tests of the corrected criterion / counterexample classes
    print()
    print("Exact containment rank tests on counterexample classes and negative controls:")
    print("Rows are the n-1 rational points of Gamma_k at k=m (P!=O). If rank<h0 and")
    print("D.Gamma_m=a+b*m^2 < n-1 rows, Bezout forces every kernel curve to contain")
    print("Gamma_m; the drop h0-rank equals h0(O(D-Gamma_m)) (xy-m^2 for ample R).")
    containment_cases = {
        2: [(5, 5), (5, 6), (6, 3), (7, 3), (5, 4)],
        3: [(10, 10), (10, 11), (12, 4), (10, 9)],
    }
    expected_drop = {
        (2, 5, 5): 1, (2, 5, 6): 1, (2, 6, 3): 2, (2, 7, 3): 2, (2, 5, 4): 0,
        (3, 10, 10): 1, (3, 10, 11): 1, (3, 12, 4): 3, (3, 10, 9): 0,
    }
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        d = data[name]; pts = d['pts']; rows_n = n - 1
        print(f"--- {name}: p={p}, n={n}, rows={rows_n} ---")
        print(f"{'m':>2s} {'(a,b)':>7s} {'(x,y)':>7s} {'h0':>4s} {'D.Gm':>4s} "
              f"{'rank':>4s} {'drop':>4s} {'R=(x+m,y+m,-m)':>15s} {'R^2':>4s} "
              f"{'xy-m^2':>6s} {'note':>19s}")
        for m in (2, 3):
            for (aa, bb) in containment_cases[m]:
                h0 = aa * bb
                DGamma = aa + bb * m * m
                if h0 > rows_n or DGamma >= rows_n:
                    reasons = []
                    if h0 > rows_n:
                        reasons.append("h0>rows")
                    if DGamma >= rows_n:
                        reasons.append("D.Gamma_m>=rows")
                    print(f"{m:2d} {str((aa,bb)):>7s}  skipped ({', '.join(reasons)}; "
                          f"uninformative for Bezout)")
                    continue
                x = aa - m * m
                y = bb - 1
                R = (x + m, y + m, -m)
                ba = pole_basis(aa); bbp = pole_basis(bb)
                r = eval_rank(graph_points(pts, n, m), aa, bb, p, ba, bbp)
                drop = h0 - r
                R2 = inter(R, R)
                assert R2 == 2 * (x * y - m * m)
                assert drop == expected_drop[(m, aa, bb)]
                if x >= 1 and y >= 1 and x * y >= m * m:
                    if x * y > m * m:
                        note = "ample R; xy>m^2"
                        assert drop == x * y - m * m
                    else:
                        note = "boundary xy=m^2"
                        assert drop >= 1
                else:
                    note = "xy<m^2: no contain"
                    assert drop == 0
                print(f"{m:2d} {str((aa,bb)):>7s} {str((x,y)):>7s} {h0:4d} {DGamma:4d} "
                      f"{r:4d} {drop:4d} {fmt_vec(R):>15s} {R2:4d} {x*y - m*m:6d} "
                      f"{note:>19s}")
    print("Boxed evidence: (5,5) at k=2 has h0=25, rank=24, drop=1, residual R=(3,6,-2)")
    print("with R^2=0 on E23_31/T101/T211; boundary (6,3) drop 2 = h0(O(2Gamma_{-1}))")
    print("and (12,4) drop 3 = h0(O(3Gamma_{-1})); controls (5,4),(10,9) (xy<m^2) full.")

    # classes chosen: (2,2) detects +-1, (8,2) detects +-2, (18,2) detects +-3
    all_detect_classes = [(2, 2), (2, 3), (3, 3), (2, 4), (8, 2), (18, 2)]
    for (name, p, a, b, n, G, k_tgt) in FIXTURES:
        if n < 31:
            print(f"--- {name}: n={n} < 31, rank-control section skipped "
                  f"(rows={n-1} too few for multi-class comparison; not part of the "
                  f"5/5 random-permutation claim) ---")
            continue
        d = data[name]; pts = d['pts']
        print(f"--- {name}: p={p}, n={n}, rows={n-1} ---")
        # Only classes with h0 <= rows are informative; skip the rest explicitly.
        detect_classes = [cl for cl in all_detect_classes if cl[0] * cl[1] <= n - 1]
        skipped = [cl for cl in all_detect_classes if cl[0] * cl[1] > n - 1]
        if skipped:
            print(f"  skipped classes (h0 > rows, rank<=rows always uninformative): {skipped}")
        bas = {}
        for (aa, bb) in detect_classes:
            for x in (aa, bb):
                if x not in bas:
                    bas[x] = pole_basis(x)
        # all k for E23_31; selected for larger
        if n == 31:
            k_list = list(range(1, n))
        else:
            cand = {1, 2, 3, 5, k_tgt, n - 1, n - 2, n - 3, n // 2}
            k_list = sorted(k for k in cand if 1 <= k < n)
        print(f"{'(a,b)':>7s} {'h0':>3s} {'rows':>4s} | "
              f"{'k values with rank<h0 (detected)':>55s} | {'full-rank k count':>17s}")
        for (aa, bb) in detect_classes:
            h0 = aa * bb
            det = []
            full = 0
            for k in k_list:
                r = eval_rank(graph_points(pts, n, k), aa, bb, p, bas[aa], bas[bb])
                if r < h0:
                    det.append((k, r))
                else:
                    full += 1
            detstr = str([(k, r) for (k, r) in det]) if det else "[]"
            print(f"{str((aa,bb)):>7s} {h0:3d} {n-1:4d} | {detstr:>55s} | {full:17d}")
        # random permutation controls
        print("Random permutation graph controls (5 permutations, seed fixed):")
        perm_ranks = {}
        for (aa, bb) in detect_classes:
            perm_ranks[(aa, bb)] = []
        rr = random.Random(SEED + n)
        for t in range(5):
            arr = list(range(1, n))
            rr.shuffle(arr)
            perm = [0] * n
            for idx_i, i in enumerate(range(1, n)):
                perm[i] = arr[idx_i]
            for (aa, bb) in detect_classes:
                r = eval_rank(perm_points(pts, n, perm), aa, bb, p,
                              bas[aa], bas[bb])
                perm_ranks[(aa, bb)].append(r)
        for (aa, bb) in detect_classes:
            h0 = aa * bb
            rs = perm_ranks[(aa, bb)]
            fullcnt = sum(1 for r in rs if r == h0)
            print(f"  {str((aa,bb)):>7s}: h0={h0:3d}, ranks={rs}, full_rank={fullcnt}/5")
        det_notes = []
        if (2, 2) in detect_classes:
            det_notes.append("Gamma_{+-1} in (2,2) (x1=x2)")
        if (8, 2) in detect_classes:
            det_notes.append("Gamma_{+-2} in (8,2) (x(Q)=x([2]P))")
        if (18, 2) in detect_classes:
            det_notes.append("Gamma_{+-3} in (18,2)")
        print("  Interpretation: planted low-degree graphs drop rank: " +
              "; ".join(det_notes) + ".")
        print("  These controls confirm containment of the planted graphs but do NOT prove")
        print("  minimality of (8,2) or (18,2): see smaller-a counterexamples above.")
        print("  Smaller |k| can also drop in larger classes (e.g. +-1 in (2,3)/(3,3)/(2,4)/")
        print("  (8,2)); generic graphs and all random permutation graphs have full rank")
        print("  (rank=h0) in every informative class. Random permutations: 5/5 only on")
        print("  E23_31/T101/T211; E11_13/E17_11 skipped (n<31).")
        print()

    # -----------------------------------------------------------------------
    # 6. Hecke correspondences: degrees independent of k
    # -----------------------------------------------------------------------
    section_title("6. Hecke correspondences: degree/class data unrelated to secret scalar k")
    print("The standard modular Hecke correspondence T_l lives on a modular curve /")
    print("universal elliptic curve, NOT inside E x E, and cannot be assigned a class in W")
    print("(on a modular curve C x C of genus g>1, Delta^2=2-2g != 0). For prime l its")
    print("bidegree is (l+1,l+1); l=1 is the identity (bidegree (1,1)); composite l have")
    print("degree sigma_1(l)=sum_{d|l} d (not l+1). Separately, a product-type divisor in")
    print("E x E of bidegree (d,d) has class d(F1+F2), h^0=d^2; it is k-blind and")
    print("unrelated to T_l. Fixed isogeny graphs Gamma_phi of degree l (phi in End(E),")
    print("e.g. Frobenius pi of degree p) have k-independent classes; ordinary E/F_p is")
    print("already CM over Fbar_p, with NS(E x E) rank 4 (W rank 3). Matching Gamma_m")
    print("projection degree m^2 needs d~m^2 or deg(phi)~m^2, hence Theta(m^2) data.")
    print(f"{'l':>4s} {'sigma1(l)':>9s} {'T_l bidegree':>13s} {'prod-type E x E class':>22s} "
          f"{'h0=d^2':>8s} {'status':>18s}")
    for ell in [1, 2, 3, 5, 10, 100]:
        d = sum(t for t in range(1, ell + 1) if ell % t == 0)
        if ell == 1:
            status = "identity (1,1)"
        elif is_prime(ell):
            status = "prime: l+1"
        else:
            status = "composite: sigma1"
        print(f"{ell:4d} {d:9d} {str((d,d)):>13s} {str((d,d,0)):>22s} "
              f"{d*d:8d} {status:>18s}")
    print("For comparison, Gamma_m has projection degrees (1,m^2) and class")
    print("(m(m-1),1-m,m); matching its second projection degree in a product-type class")
    print("needs d~m^2 (for prime l, l+1~m^2). At T101 k=37: m^2=1369, d~1370 has")
    print("product-type h0~1.88e6. At T211 k=73: m^2=5329, d~5330 has h0~2.84e7.")

    # -----------------------------------------------------------------------
    # 7. Cost accounting / stopping summary
    # -----------------------------------------------------------------------
    section_title("7. Cost accounting and stopping summary [theoretical/formulas]")
    print("- Fixed low-degree curve through (G,Q): evaluation linear algebra O(a*b) field")
    print("  ops; solving for one kernel vector O(a*b); factoring the degree-b fiber")
    print("  polynomial over F_p costs poly(b,log p) (or O(b) point tests if points known).")
    print("  It returns <=b target POINTS, not scalar k; converting them to k requires ECDLP.")
    print("- (1,1): no curve through (G,Q) unless Q=O.  (a,b) with ab>=2: all n target")
    print("  scalars fit; family size (p^{ab-1}-1)/(p-1) grows with p (huge for ab>=4).")
    print("- Graph class/divisor data: [Gamma_m] has coefficients (m(m-1),1-m,m), degree")
    print("  L.Gamma_m=3(1+m^2), x o [m]:E->P^1 degree 2m^2 (Lattes x-line degree m^2);")
    print("  division polynomial/Lattes equation size Theta(m^2). Balanced worst m~n/2")
    print("  gives Theta(n^2) coefficients.")
    print("- Product-type D~aF1+bF2 containing Gamma_m requires (a-m^2)(b-1)>=m^2,")
    print("  a>=m^2+1, b>=2; minimum h0=4m^2 uniquely at (2m^2,2) (Gamma_m union Gamma_-m),")
    print("  but smaller-a classes exist, e.g. (m^2+1,m^2+2). Data/degree Theta(m^2);")
    print("  fixed low-degree a=O(1) detects only m<=sqrt(a-1)=O(1) (BSGS regime).")
    print("- Full graph enumeration: n point additions + O(n) memory, equivalent to the")
    print("  full orbit table/preprocessing; excluded (Omega(n), no n^{1/3} or better).")
    print("- Modular Hecke T_l (not in E x E) costs poly(l) but is k-independent; product-")
    print("  type class d(F1+F2) matching m^2 costs d~m^2, h0~m^4. Intersection number")
    print("  D.Gamma_m=quadratic(m) is not observable from rational points (distinct graphs")
    print("  meet rationally only at O).")
    print("STOPPING RULE TRIGGERED: low-degree data through (G,Q) gives only generic linear")
    print("conditions (all targets fit) and fiber candidate points (<=b; scalar conversion")
    print("is ECDLP); actual k-dependence requires full graph/high-degree ~m^2 data.")
    print("No O(n^(1/3)), sub-rho, or practical ECDLP claim is made.")
    elapsed = time.time() - T0
    print()
    print(f"Internal runtime: {elapsed:.3f} s (deterministic output; Python {sys.version.split()[0]})")


if __name__ == "__main__":
    main()
