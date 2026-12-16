#!/usr/bin/env python3
"""
TROPICAL_SEMAEV_OPTION toy: exact Newton-polytope/support/mixed-volume stats
for tiny Semaev S3 chains and expanded S_{m+1} systems (m=3,4,5).

No existing files are modified.  Runtime is dominated by the m=4 S5 resultant
(~10 s on the research machine); everything else is <2 s.

Conventions: homogeneous Macaulay columns in n variables at degree D are
C(n+D-1,D); affine degree<=D monomials are C(n+D,D).  Mixed volumes are
normalized BKK mixed volumes (MV(cube,...,cube)=n! Vol(cube)).
"""
from __future__ import annotations

import itertools
import math
import time
from fractions import Fraction
import sympy as sp

T0 = time.perf_counter()


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def prim_plane(face):
    a, b, c = face
    n = cross(sub(b, a), sub(c, a))
    d = dot(n, a)
    g = 0
    for x in list(n) + [d]:
        g = math.gcd(g, abs(x))
    g = g or 1
    return (tuple(x // g for x in n), d // g)


def hull3(points):
    """Exact incremental 3D convex hull of integer points (triangulated)."""
    pts = sorted(set(points))
    p0 = pts[0]
    p1 = max(pts, key=lambda p: dot(sub(p, p0), sub(p, p0)))
    line = sub(p1, p0)

    def area2(p):
        v = cross(line, sub(p, p0))
        return dot(v, v)

    p2 = max(pts, key=area2)
    n0 = cross(sub(p1, p0), sub(p2, p0))

    def h6(p):
        return abs(dot(n0, sub(p, p0)))

    p3 = max(pts, key=h6)
    if area2(p2) == 0 or h6(p3) == 0:
        raise ValueError("points not 3-dimensional")
    center4 = tuple(sum(p[i] for p in (p0, p1, p2, p3)) for i in range(3))

    def orient(face):
        a, b, c = face
        n = cross(sub(b, a), sub(c, a))
        if dot(n, tuple(center4[i] - 4 * a[i] for i in range(3))) > 0:
            return (a, c, b)
        return (a, b, c)

    faces = [orient(f) for f in
             ((p0, p1, p2), (p0, p1, p3), (p0, p2, p3), (p1, p2, p3))]
    used = {p0, p1, p2, p3}
    for p in pts:
        if p in used:
            continue
        vis, keep = [], []
        for f in faces:
            n = cross(sub(f[1], f[0]), sub(f[2], f[0]))
            (vis if dot(n, sub(p, f[0])) > 0 else keep).append(f)
        if not vis:
            continue
        edges = {}
        for a, b, c in vis:
            for e in ((a, b), (b, c), (c, a)):
                rev = (e[1], e[0])
                if rev in edges:
                    del edges[rev]
                else:
                    edges[e] = True
        faces = keep + [(a, b, p) for (a, b) in edges]
        used.add(p)
    planes = sorted(set(prim_plane(f) for f in faces))
    vol6 = abs(sum(dot(f[0], cross(f[1], f[2])) for f in faces))
    return planes, vol6


def vertices_from_planes(planes):
    """Exact 3D vertices = feasible intersections of three facet planes."""
    verts = set()
    for (n1, d1), (n2, d2), (n3, d3) in itertools.combinations(planes, 3):
        M = [list(map(Fraction, n1)) + [Fraction(d1)],
             list(map(Fraction, n2)) + [Fraction(d2)],
             list(map(Fraction, n3)) + [Fraction(d3)]]
        # exact Gaussian elimination
        ok = True
        for col in range(3):
            piv = next((r for r in range(col, 3) if M[r][col] != 0), None)
            if piv is None:
                ok = False
                break
            M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            M[col] = [x / pv for x in M[col]]
            for r in range(3):
                if r != col and M[r][col] != 0:
                    fac = M[r][col]
                    M[r] = [M[r][j] - fac * M[col][j] for j in range(4)]
        if not ok:
            continue
        q = tuple(M[i][3] for i in range(3))
        if all(x.denominator == 1 for x in q):
            qi = tuple(int(x) for x in q)
            if all(dot(n, qi) <= d for n, d in planes):
                verts.add(qi)
    return sorted(verts)


def poly_support(expr, syms, p=None):
    P = sp.Poly(sp.expand(expr), *syms, modulus=p) if p else sp.Poly(sp.expand(expr), *syms)
    return sorted({tuple(int(q) for q in mon) for mon, c in P.terms()
                   if (not p or int(c) % p)})


def report_polytope(name, mons, box):
    planes, normvol = hull3(mons)
    verts = vertices_from_planes(planes)
    inside = [q for q in itertools.product(*[range(b + 1) for b in box])
              if all(dot(n, q) <= d for n, d in planes)]
    print(f"{name}: support={len(mons)} box_lattice_pts={len(inside)} "
          f"support_missing_inside={len(set(inside) - set(mons))} "
          f"hull_vertices={len(verts)} hull_facets={len(planes)} "
          f"normalized_volume(3!Vol)={normvol}")
    return verts, planes, normvol


# ---------------------------------------------------------------------------
# 1. f3 Newton polytope (generic a,b, variables A,B,C)
# ---------------------------------------------------------------------------
A, Bv, C, a, b = sp.symbols("A Bv C a b")
f3 = sp.expand((A - Bv) ** 2 * C ** 2
               - 2 * ((A + Bv) * (A * Bv + a) + 2 * b) * C
               + (A * Bv - a) ** 2 - 4 * b * (A + Bv))
f3_mons = poly_support(f3, (A, Bv, C))
print("== Exact Newton polytopes ==")
print("f3 support:", len(f3_mons), f3_mons)
v3, pl3, nv3 = report_polytope("f3 generic (A,B,C)", f3_mons, (2, 2, 2))
print("  f3 facets (outward N, d; N.p<=d):", pl3)
print("  f3 lattice hull points not in support:", sorted(
    set(q for q in itertools.product(range(3), repeat=3)
        if all(dot(n, q) <= d for n, d in pl3)) - set(f3_mons)))

# ---------------------------------------------------------------------------
# 2. Direct S4 (m=3) and S5 (m=4) over T101, T=55 (nonzero mod 101)
# ---------------------------------------------------------------------------
X1, X2, X3, X4, U, Tsym = sp.symbols("X1 X2 X3 X4 U Tsym")
ac, bc, p = 59, 6, 101


def F3(Av, Bvv, Cv):
    return sp.expand((Av - Bvv) ** 2 * Cv ** 2
                     - 2 * ((Av + Bvv) * (Av * Bvv + ac) + 2 * bc) * Cv
                     + (Av * Bvv - ac) ** 2 - 4 * bc * (Av + Bvv))


S4 = sp.resultant(F3(X1, X2, U), F3(X3, Tsym, U), U)
S4_sym = poly_support(S4, (X1, X2, X3, Tsym))
S4fix = sp.expand(S4.subs(Tsym, 55))
S4_mons = poly_support(S4fix, (X1, X2, X3), p)
print("S4 symbolic in (x1,x2,x3,T): terms=", len(S4_sym),
      "per-var max=", [max(q[i] for q in S4_sym) for i in range(4)],
      "total max=", max(sum(q) for q in S4_sym))
report_polytope("S4 T=55 mod101 (x1,x2,x3)", S4_mons, (4, 4, 4))

S4_4var = sp.resultant(F3(X1, X2, U), F3(X3, X4, U), U)
S5 = sp.resultant(S4_4var, F3(X4, sp.Integer(55), U), U)
S5_mons = poly_support(S5, (X1, X2, X3, X4), p)
S5_set = set(S5_mons)
print("S5 T=55 mod101 (x1..x4): terms=", len(S5_mons),
      "total_deg range=", (min(sum(q) for q in S5_mons), max(sum(q) for q in S5_mons)),
      "per_var_min=", [min(q[i] for q in S5_mons) for i in range(4)],
      "per_var_max=", [max(q[i] for q in S5_mons) for i in range(4)])
Q4 = [q for q in itertools.product(range(9), repeat=4) if sum(q) <= 24]
Q4v = [q for q in itertools.product((0, 8), repeat=4) if sum(q) <= 24]
print("  support inside box[0,8]^4 & sum<=24:", len(S5_set & set(Q4)),
      "box&sum<=24 lattice=", len(Q4), "missing_inside=", len(set(Q4) - S5_set),
      "outside_Q4=", len(S5_set - set(Q4)))
print("  Q4 box vertices absent from support:", [q for q in Q4v if q not in S5_set])
print("  selected support points:", {q: (q in S5_set) for q in
      ((8, 0, 0, 0), (6, 0, 0, 0), (8, 8, 8, 0), (8, 8, 0, 0), (8, 8, 8, 8))})
print("  coordinate widths (max-min):", [max(q[i] for q in S5_mons) - min(q[i] for q in S5_mons)
                                         for i in range(4)])

# ---------------------------------------------------------------------------
# 3. Chain initial support stats for prime-field S3 chain (generic coeffs)
# ---------------------------------------------------------------------------
f3_3 = set(f3_mons)  # coords (A,B,C)
f3_2_last = {(2, 2), (1, 1), (1, 0), (0, 1), (0, 0)}  # (A,B) with C=T constant


def chain_monomials(m, Bdeg):
    """Exact initial monomial union of the generic prime-field S3 chain."""
    n = 2 * m - 2
    if m == 2:
        eqs = [{(0, 0, *())}]
        mon_sets = []
        # single 2-variable last equation on x0,x1
        s = set()
        for (e0, e1) in f3_2_last:
            v = [0] * n
            v[0], v[1] = e0, e1
            s.add(tuple(v))
        mon_sets.append(s)
        for i in range(m):
            mon_sets.append({tuple(Bdeg if j == i else 0 for j in range(n)) if False else
                             tuple(k if j == i else 0 for j in range(n)) for k in range(Bdeg + 1)})
        return mon_sets
    mon_sets = []
    # E1: f3(x1=x0, x2=x1, s1=x_m)
    s = set()
    for (ea, eb, ec) in f3_3:
        v = [0] * n
        v[0], v[1], v[m] = ea, eb, ec
        s.add(tuple(v))
    mon_sets.append(s)
    # E_j for j=2..m-2: f3(s_{j-1}, x_{j+1}, s_j), x_{j+1} index j
    for j in range(2, m - 1):
        s = set()
        prev_s = m + j - 2
        xidx = j
        next_s = m + j - 1
        for (ea, eb, ec) in f3_3:
            v = [0] * n
            v[prev_s], v[xidx], v[next_s] = ea, eb, ec
            s.add(tuple(v))
        mon_sets.append(s)
    # last E_{m-1}: f3(s_{m-2}, x_m, T)
    s = set()
    sidx = 2 * m - 3
    xidx = m - 1
    for (ea, eb) in f3_2_last:
        v = [0] * n
        v[sidx], v[xidx] = ea, eb
        s.add(tuple(v))
    mon_sets.append(s)
    # L_S(x_i): 0..B in coordinate i
    for i in range(m):
        mon_sets.append({tuple(k if j == i else 0 for j in range(n)) for k in range(Bdeg + 1)})
    return mon_sets


print("\n== Chain initial monomial supports (generic prime-field coefficients) ==")
print("m B nvars neqs f3_terms L_terms sum_terms union_monomials formula_union")
for m in (3, 4, 5):
    for Bdeg in (2, 3, 4, 5):
        sets = chain_monomials(m, Bdeg)
        nvar = 2 * m - 2
        union = len(set().union(*sets))
        f3terms = (m - 2) * 13 + 5
        sumterms = sum(len(s) for s in sets)
        formula = m * Bdeg + 10 * m - 17
        print(m, Bdeg, nvar, len(sets), f3terms, Bdeg + 1, sumterms, union, formula)


# ---------------------------------------------------------------------------
# 4. Exact BKK/mixed-volume bounds and dense/Macaulay comparisons
# ---------------------------------------------------------------------------
def hom_cols(n, D):
    return math.comb(n + D - 1, D) if D >= 0 else 0


def aff_cols(n, D):
    return math.comb(n + D, D) if D >= 0 else 0


print("\n== Exact square-subsystem BKK bounds vs dense Bezout ==")
print("m B | direct: grid B^m dropL 2^(m-1)B^(m-1) min | chain: dropL 2^(m-1)B^(m-1) dropE 2^(m-2)B^m min | denseBez direct/dropL chain/dropL chain/dropE | MITM B^ceil(m/2)")
for m in (3, 4, 5):
    for Bdeg in (2, 3, 4):
        dB = Bdeg ** m
        dL = (2 ** (m - 1)) * (Bdeg ** (m - 1))
        cL = (2 ** (m - 1)) * (Bdeg ** (m - 1))
        cE = (2 ** (m - 2)) * (Bdeg ** m)
        d_dense = {3: 12, 4: 24, 5: 80}[m]
        print(m, Bdeg, "|", dB, dL, min(dB, dL), "|", cL, cE, min(cL, cE),
              "|", d_dense * (Bdeg ** (m - 1)), (4 ** (m - 1)) * (Bdeg ** (m - 1)),
              (4 ** (m - 2)) * (Bdeg ** m), "|", Bdeg ** ((m + 1) // 2))

print("\n== Homogeneous (and affine) dense Macaulay column counts ==")
for m in (3, 4, 5):
    n = 2 * m - 2
    print(f"chain m={m} n={n}:", ", ".join(
        f"D={D}: hom={hom_cols(n, D)} aff={aff_cols(n, D)}" for D in (4, 8, 12)))
for m, d in ((3, 12), (4, 24), (5, 80)):
    print(f"direct m={m} n={m} d={d}:", ", ".join(
        f"D={D}: hom={hom_cols(m, D)} aff={aff_cols(m, D)}" for D in (d, d + 2, 2 * d)))

print("\n== Known measured sparse-F4 sizes from workspace notes ==")
print("prime chain: m=4 B=2 maxcols179 rows318 t0.553s; B=3 maxcols590 rows996 t8.998s; B=4 timeout maxcols901")
print("prime chain: m=5 B=2 maxcols667 rows908 t18.902s; B=3 timeout maxcols1205")
print("prime direct: m=3 B=2/3/4 maxcols125 support; m=4 B=2 maxcols5163 support5157 t13.85s")
print("ext6 m=5 q=3 reduced direct F4 maxcols1101 t15.06s vs truth0.007s; q=5 timeout maxcols13308 vs truth0.144s")
print("ext6 m=5 chain: 23 vars/24 deg4 eqs, max481 terms/comp, sum5101, union1827; hom Macaulay D4=14950 D8=5852925 D12=548354040")
print("ext6 balanced m=6 chain: 30 vars/30 deg4 eqs; hom Macaulay D8=38608020")

print("\n== Reduced-on-F_q^5 grid/BKK reference ==")
for q in (3, 5, 7):
    print(f"q={q}: q^5={q**5} paths/table entries (truth-table reference); F4 q=3 1101 cols, q=5 13308 cols")
print("\nRuntime %.2fs" % (time.perf_counter() - T0))
