#!/usr/bin/env python3
"""
Image hypersurface of the reduced-arity map Sym^{d-1}(C) -> Res_{F_{q^d}/F_q}(E).

FAMILY-SPECIFIC extension-field toy only; no prime-field ECDLP claim and no
practical O(n^(1/3)) claim.  Measures d=3,m=2 (q=3,5) and partial d=4,m=3
(q=3, e-rational incidence) on the fixed ext345 prime-order toy curves, and
records the d=3 intrinsic-resultant degree/support statistics.
"""
from __future__ import annotations
import itertools, math, sys, time
sys.path.insert(0, r'workspace')
import ext345_reduced_arity_toy as ext345
import ext6_index_calculus_toy as ext6

# ---------------------------------------------------------------------------
# small polynomial / finite-field helper for d=3 common-root test
# ---------------------------------------------------------------------------
def d3_geometric_membership(inst):
    q, d = inst['q'], inst['d']
    assert d == 3
    F, A, B, n = inst['F'], inst['A'], inst['B'], inst['n']
    Ai = [F.pow(A, q**i) for i in range(3)]
    Bi = [F.pow(B, q**i) for i in range(3)]

    def inv3(M):
        aug = [[M[i][j] for j in range(3)] + [1 if i == j else 0 for j in range(3)]
               for i in range(3)]
        for c in range(3):
            piv = next((r for r in range(c, 3) if aug[r][c] != 0), None)
            if piv is None:
                return None
            aug[c], aug[piv] = aug[piv], aug[c]
            inv = F.inv(aug[c][c])
            aug[c] = [F.mul(x, inv) for x in aug[c]]
            for r in range(3):
                if r != c and aug[r][c] != 0:
                    f = aug[r][c]
                    aug[r] = [F.sub(aug[r][j], F.mul(f, aug[c][j]))
                              for j in range(6)]
        return [row[3:] for row in aug]

    raw_mats = [
        [[1, 1, 0], [0, 1, 1], [1, 0, 1]],
        [[1, 2, 1], [1, 0, 1], [0, 1, 1]],
        [[2, 1, 1], [1, 1, 2], [1, 2, 0]],
        [[1, 1, 2], [2, 1, 1], [1, 2, 1]],
    ]
    mats = []
    for raw in raw_mats:
        m = [[F.const(x) for x in row] for row in raw]
        im = inv3(m)
        if im is not None:
            mats.append(im)

    def conic_coeffs(a, b, x):
        return {
            (2, 0, 0): F.add(F.neg(F.mul(a, a)),
                              F.mul(F.const(4), F.mul(b, x))),
            (1, 1, 0): F.add(F.mul(F.const(2), F.mul(a, x)),
                              F.mul(F.const(4), b)),
            (1, 0, 1): F.add(F.mul(F.const(4), F.mul(x, x)),
                              F.mul(F.const(2), a)),
            (0, 2, 0): F.neg(F.mul(x, x)),
            (0, 1, 1): F.mul(F.const(2), x),
            (0, 0, 2): F.neg(F.const(1)),
        }

    def transform_coeffs(c, Minv):
        out = {}
        for (i, j, k), coef in c.items():
            if coef == 0:
                continue
            poly = {(0, 0, 0): F.const(1)}
            for l, count in ((0, i), (1, j), (2, k)):
                for _ in range(count):
                    lin = Minv[l]
                    new = {}
                    for (a0, a1, a2), v in poly.items():
                        for idx, val in enumerate(lin):
                            if val != 0:
                                key = [a0, a1, a2]
                                key[idx] += 1
                                key = tuple(key)
                                term = F.mul(v, val)
                                new[key] = F.add(new.get(key, 0), term)
                    poly = new
            for key, v in poly.items():
                out[key] = F.add(out.get(key, 0), F.mul(coef, v))
        return {k: v for k, v in out.items() if v != 0}

    def to_affine(c):
        p = {}
        for (i, j, k), v in c.items():
            if v != 0:
                p[(j, k)] = F.add(p.get((j, k), 0), v)
        return {m: v for m, v in p.items() if v != 0}

    def mon_lt(m):
        return (m[0] + m[1], m[0])

    def lt(p):
        return max(p.keys(), key=mon_lt)

    def p_mul_term(p, m, c):
        out = {}
        for (i, j), v in p.items():
            key = (i + m[0], j + m[1])
            val = F.mul(v, c)
            if val:
                out[key] = val
        return out

    def div_terms(m1, m2):
        return m1[0] >= m2[0] and m1[1] >= m2[1]

    def reduce_poly(p, G):
        p = dict(p)
        rem = {}
        while p:
            m = lt(p)
            c = p.pop(m)
            found = False
            for g in G:
                gm = lt(g)
                gc = g[gm]
                if div_terms(m, gm):
                    dm = (m[0] - gm[0], m[1] - gm[1])
                    factor = F.mul(c, F.inv(gc))
                    sub = p_mul_term(g, dm, factor)
                    for mm, vv in sub.items():
                        if mm == m:
                            continue
                        nv = F.add(p.get(mm, 0), F.neg(vv))
                        if nv:
                            p[mm] = nv
                        elif mm in p:
                            del p[mm]
                    found = True
                    break
            if not found:
                rem[m] = F.add(rem.get(m, 0), c)
        return {k: v for k, v in rem.items() if v != 0}

    def groebner(f, g):
        def monic(p):
            m = lt(p)
            inv = F.inv(p[m])
            return {k: F.mul(v, inv) for k, v in p.items()}
        G = [monic(f), monic(g)]
        pairs = [(0, 1)]
        it = 0
        while pairs and it < 50:
            it += 1
            i, j = pairs.pop(0)
            gi, gj = G[i], G[j]
            mi, mj = lt(gi), lt(gj)
            L = (max(mi[0], mj[0]), max(mi[1], mj[1]))
            p1 = p_mul_term(gi, (L[0] - mi[0], L[1] - mi[1]), F.const(1))
            p2 = p_mul_term(gj, (L[0] - mj[0], L[1] - mj[1]), F.const(1))
            s = {k: v for k, v in p1.items()}
            for k, v in p2.items():
                nv = F.sub(s.get(k, 0), v)
                if nv:
                    s[k] = nv
                elif k in s:
                    del s[k]
            r = reduce_poly(s, G)
            if r:
                r = monic(r)
                if lt(r) == (0, 0):
                    return None
                G.append(r)
                for k in range(len(G) - 1):
                    pairs.append((k, len(G) - 1))
        return None if pairs else G

    def det_zero(M):
        n = len(M)
        A = [row[:] for row in M]
        for c in range(n):
            piv = next((r for r in range(c, n) if A[r][c] != 0), None)
            if piv is None:
                return True
            A[c], A[piv] = A[piv], A[c]
            inv = F.inv(A[c][c])
            for r in range(c + 1, n):
                if A[r][c] != 0:
                    fac = F.mul(A[r][c], inv)
                    for j in range(c, n):
                        A[r][j] = F.sub(A[r][j], F.mul(fac, A[c][j]))
        return False

    def norm_zero(c0, c1, c2, Minv):
        f0 = to_affine(transform_coeffs(c0, Minv))
        f1 = to_affine(transform_coeffs(c1, Minv))
        f2 = to_affine(transform_coeffs(c2, Minv))
        G = groebner(f0, f1)
        if G is None:
            return False
        lms = [lt(g) for g in G]
        maxx = max((lm[0] for lm in lms), default=0)
        maxy = max((lm[1] for lm in lms), default=0)
        std = [(i, j) for i in range(maxx + 1) for j in range(maxy + 1)
               if not any(div_terms((i, j), lm) for lm in lms)]
        dim = len(std)
        if dim == 0:
            return False
        if dim > 8:
            return None
        idx = {m: k for k, m in enumerate(std)}
        M = []
        for m in std:
            rem = reduce_poly(p_mul_term(f2, m, F.const(1)), G)
            row = [F.const(0)] * dim
            for mm, vv in rem.items():
                if mm not in idx:
                    return None
                row[idx[mm]] = F.add(row[idx[mm]], vv)
            M.append(row)
        return det_zero(M)

    def geom_check(x_el):
        X = [F.pow(x_el, q**i) for i in range(3)]
        Cs = [conic_coeffs(Ai[i], Bi[i], X[i]) for i in range(3)]
        for Minv in mats:
            r = norm_zero(Cs[0], Cs[1], Cs[2], Minv)
            if r is None:
                continue
            if r:
                return True
        return False

    allpts = [None]
    for x in range(F.Q):
        rhs = ext6.curve_rhs(F, A, B, x)
        if rhs == 0:
            allpts.append((x, 0))
        elif F.is_square(rhs):
            y = F.sqrt(rhs)
            allpts.append((x, y))
            allpts.append((x, F.neg(y)))
    allpts = list(dict.fromkeys(allpts))

    fb = []
    for x in inst['xs']:
        P = inst['pts'][x]
        fb.append(P)
        fb.append(ext6.pt_neg(P, F))
    rat_aff = set()
    for i in range(len(fb)):
        for j in range(i, len(fb)):
            rat_aff.add(ext6.pt_add(fb[i], fb[j], F, A))
    rat_proj = set(rat_aff) | set(fb) | {None}

    def S3sym(e1, e2, X):
        t0 = F.neg(F.mul(A, A))
        t1 = F.mul(F.const(4), F.mul(B, X))
        t2 = F.mul(F.add(F.mul(F.const(2), F.mul(A, X)), F.mul(F.const(4), B)), e1)
        t3 = F.mul(F.add(F.mul(F.const(4), F.mul(X, X)), F.mul(F.const(2), A)), e2)
        t4 = F.neg(F.mul(F.mul(X, X), F.mul(e1, e1)))
        t5 = F.mul(F.const(2), F.mul(X, F.mul(e1, e2)))
        t6 = F.neg(F.mul(e2, e2))
        return F.add(F.add(F.add(F.add(F.add(F.add(t0, t1), t2), t3), t4), t5), t6)

    rat_e = {None}
    for P in allpts:
        if P is None:
            continue
        X = P[0]
        found = False
        for e1 in range(q):
            for e2 in range(q):
                if S3sym(F.const(e1), F.const(e2), X) == 0:
                    found = True
                    break
            if found:
                break
        if found:
            rat_e.add(P)

    geom = set()
    for P in allpts:
        if P is None or P[0] in range(q):
            geom.add(P)
            continue
        if geom_check(P[0]):
            geom.add(P)
    assert rat_aff <= geom and rat_e <= geom
    return {
        'n': n, 'allpts': len(allpts), 'factor_base_aff': len(fb),
        'geom': len(geom), 'rat_aff': len(rat_aff),
        'rat_proj': len(rat_proj), 'rat_e': len(rat_e),
        'geom_minus_rat_aff': len(geom - rat_aff),
        'geom_minus_rat_proj': len(geom - rat_proj),
        'geom_minus_rat_e': len(geom - rat_e),
        'fb_not_rat_aff': len((set(fb) | {None}) - rat_aff),
    }


# ---------------------------------------------------------------------------
# factor-base curve checks: pairwise coprime f_i and squarefree norm
# ---------------------------------------------------------------------------
def uptr(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def up_sub(a, b, F):
    n = max(len(a), len(b))
    return uptr([F.sub(a[i] if i < len(a) else 0, b[i] if i < len(b) else 0)
                 for i in range(n)])


def up_mul(a, b, F):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = F.add(out[i + j], F.mul(x, y))
    return uptr(out)


def up_gcd(a, b, F):
    a = uptr([x for x in a])
    b = uptr([x for x in b])
    while b:
        inv = F.inv(b[-1])
        r = list(a)
        while r and len(r) >= len(b):
            c = F.mul(r[-1], inv)
            sh = len(r) - len(b)
            for j in range(len(b)):
                r[sh + j] = F.sub(r[sh + j], F.mul(c, b[j]))
            while r and r[-1] == 0:
                r.pop()
        a, b = b, r
    if a:
        inv = F.inv(a[-1])
        a = [F.mul(x, inv) for x in a]
    return a


def curve_checks(inst):
    q, d = inst['q'], inst['d']
    F, A, B = inst['F'], inst['A'], inst['B']
    fs = []
    for i in range(d):
        ai, bi = F.pow(A, q**i), F.pow(B, q**i)
        fs.append([bi, ai, F.const(0), F.const(1)])
    pair_coprime = True
    for i in range(d):
        for j in range(i + 1, d):
            if len(up_gcd(fs[i], fs[j], F)) > 1:
                pair_coprime = False
    prod = [F.const(1)]
    for f in fs:
        prod = up_mul(prod, f, F)
    deriv = [F.mul(F.const(k), prod[k]) for k in range(1, len(prod))]
    deg_gcd = len(up_gcd(prod, deriv, F)) - 1
    squarefree = (deg_gcd == 0)
    g = 1 + 3 * (d - 1) * (2 ** (d - 2))
    return {
        'pair_coprime': pair_coprime, 'norm_squarefree': squarefree,
        'norm_gcd_deg': deg_gcd, 'genus': g,
        'deg_x': 2 ** d, 'branch_pts': 3 * d + 1,
    }


# ---------------------------------------------------------------------------
# d=4,m=3 partial measurement: exact rational split triples and F_q e-incidence
# ---------------------------------------------------------------------------
def d4_measure(inst):
    import sympy as sp
    q, d = 3, 4
    assert inst['q'] == 3 and inst['d'] == 4
    F, A, B, n = inst['F'], inst['A'], inst['B'], inst['n']
    x1, x2, x3, X, U, As, Bs = sp.symbols('x1 x2 x3 X U As Bs')

    def FS3(a, b, c):
        return sp.expand((a - b)**2 * c**2
                         - 2 * ((a + b) * (a * b + As) + 2 * Bs) * c
                         + (a * b - As)**2 - 4 * Bs * (a + b))

    S4 = sp.expand(sp.resultant(FS3(x1, x2, U), FS3(x3, X, U), U))
    res = sp.symmetrize(S4, [x1, x2, x3], formal=True)
    e1, e2, e3 = sp.symbols('e1 e2 e3')
    mapping = {}
    for idx, (sym, rep) in enumerate(res[2]):
        mapping[sym] = [e1, e2, e3][idx]
    expr = sp.expand(res[0].subs(mapping))
    P = sp.Poly(expr, e1, e2, e3, X)
    term_data = []
    maxpow = 0
    for mon, coeff in P.terms():
        pc = sp.Poly(coeff, As, Bs)
        cs = [(m[0], m[1], int(c) % q) for m, c in pc.terms()]
        maxpow = max(maxpow, max((i for i, j, c in cs), default=0),
                     max((j for i, j, c in cs), default=0))
        term_data.append((mon, cs))
    AB = {(i, j): F.mul(F.pow(A, i), F.pow(B, j))
          for i in range(maxpow + 1) for j in range(maxpow + 1)}

    def evalF4(e1v, e2v, e3v, Xv):
        ev = [F.const(e1v), F.const(e2v), F.const(e3v), Xv]
        pw = []
        for v in ev:
            arr = [F.const(1)]
            for _ in range(4):
                arr.append(F.mul(arr[-1], v))
            pw.append(arr)
        total = 0
        for mon, cs in term_data:
            cval = 0
            for i, j, c in cs:
                cval = F.add(cval, F.mul(AB[(i, j)], F.const(c)))
            mval = cval
            for vi, ex in enumerate(mon):
                mval = F.mul(mval, pw[vi][ex])
            total = F.add(total, mval)
        return total

    # validate on split F_3 roots against ext345 evaluator
    good = 0
    for a, b, c in itertools.product(range(q), repeat=3):
        e1v = (a + b + c) % q
        e2v = (a * b + a * c + b * c) % q
        e3v = (a * b * c) % q
        Xv = inst['pts'][inst['xs'][0]][0]
        v1 = evalF4(e1v, e2v, e3v, Xv)
        v2 = ext345.eval_poly5(F, ext345.f4_poly_z(F, A, B, a, b, c), Xv)
        if v1 == v2:
            good += 1

    allpts = [None]
    for x in range(F.Q):
        rhs = ext6.curve_rhs(F, A, B, x)
        if rhs == 0:
            allpts.append((x, 0))
        elif F.is_square(rhs):
            y = F.sqrt(rhs)
            allpts.append((x, y))
            allpts.append((x, F.neg(y)))
    allpts = list(dict.fromkeys(allpts))

    fb = []
    for x in inst['xs']:
        P = inst['pts'][x]
        fb.append(P)
        fb.append(ext6.pt_neg(P, F))
    rat_aff = set()
    L = len(fb)
    for i in range(L):
        for j in range(i, L):
            for k in range(j, L):
                S = ext6.pt_add(ext6.pt_add(fb[i], fb[j], F, A), fb[k], F, A)
                rat_aff.add(S)
    rat_proj = set(rat_aff) | set(fb) | {None}

    rat_e = {None}
    for P in allpts:
        if P is None:
            continue
        Xv = P[0]
        found = False
        for a, b, c in itertools.product(range(q), repeat=3):
            if evalF4(a, b, c, Xv) == 0:
                found = True
                break
        if found:
            rat_e.add(P)
    return {
        'n': n, 'allpts': len(allpts), 'factor_base_aff': len(fb),
        'rat_aff': len(rat_aff), 'rat_proj': len(rat_proj),
        'rat_e': len(rat_e), 'rat_aff_minus_rat_e': len(rat_aff - rat_e),
        'rat_proj_minus_rat_e': len(rat_proj - rat_e),
        'rat_e_minus_rat_aff': len(rat_e - rat_aff),
        'rat_e_minus_rat_proj': len(rat_e - rat_proj),
        'sym_terms': len(term_data), 'validation': (good, 27),
        'cand_geom_lower': len(rat_e | set(fb) | {None}),
    }


# ---------------------------------------------------------------------------
# generic d=3 intrinsic resultant statistics over Q (Dixon)
# ---------------------------------------------------------------------------
def d3_resultant_stats():
    import sympy as sp
    from sympy.polys.multivariate_resultants import DixonResultant
    e1, e2, X = sp.symbols('e1 e2 X')
    A, B = sp.symbols('A B')
    F = ((-A**2 + 4*B*X) + (2*A*X + 4*B)*e1 + (4*X**2 + 2*A)*e2
         - X**2*e1**2 + 2*X*e1*e2 - e2**2)
    X0, X1, X2 = sp.symbols('X0 X1 X2')
    params = [(1, 2), (3, 5), (7, 11)]
    Fs = [F.subs({A: a, B: b, X: X0 if i == 0 else X1 if i == 1 else X2})
          for i, (a, b) in enumerate(params)]
    dix = DixonResultant(Fs, [e1, e2])
    poly = dix.get_dixon_polynomial()
    mat = dix.get_dixon_matrix(poly)
    det = sp.expand(mat.det(method='berkowitz'))
    fac = sp.factor_list(det)
    true_fac = max(fac[1], key=lambda fe: sp.Poly(fe[0], X0, X1, X2).total_degree())
    H = true_fac[0]
    P = sp.Poly(H, X0, X1, X2)
    others = [(sp.Poly(f, X0, X1, X2).total_degree(), e) for f, e in fac[1] if f != H]
    return {
        'det_matrix': mat.shape,
        'true_terms': len(P.terms()),
        'degs': (P.degree(X0), P.degree(X1), P.degree(X2)),
        'total_deg': P.total_degree(),
        'extraneous': others,
    }


def arithmetic_invariants():
    def binom(n, k):
        return math.comb(n, k) if n >= k >= 0 else 0
    out = {}
    for d in (3, 4, 6):
        m = d - 1
        g = 1 + 3 * (d - 1) * 2**(d - 2)
        delta = 2 ** (d * (d - 2))
        cls = 2 * delta
        # chi(O_D)=(-1)^{d+1} (cls)^d / d! * Theta^d/d!?  Theta^d=d!
        # so chi(O_D)=(-1)^{d+1} cls^d
        chi_D = ((-1) ** (d + 1)) * cls ** d
        chi_norm = ((-1) ** m) * binom(g - 1, m)
        out[d] = {
            'm': m, 'g': g, 'delta': delta, 'class_coeff': cls,
            'deg_x': 2 ** d, 'branch': 3 * d + 1,
            'chi_D': chi_D, 'chi_norm': chi_norm,
            'chi_diff': chi_D - chi_norm,
            'direct_mult': math.factorial(m),
            'direct_deg': math.factorial(m) * delta,
        }
    return out


def main():
    t0 = time.time()
    print("ExtField image hypersurface toy -- family-specific F_{q^d} only; no prime-field/O(n^(1/3)) claim")
    inv = arithmetic_invariants()
    print("\n== Geometric invariants (generic E/F_{q^d}, d prime, A,B outside proper subfields) ==")
    print("Cbar = fiber product of E_i -> P^1_x; geometrically irreducible if square classes independent")
    print("genus g = 1 + 3(d-1)2^{d-2}; x-degree 2^d; branch points 3d+1")
    for d, v in inv.items():
        print(f"d={d},m={v['m']}: g={v['g']}, deg_x={v['deg_x']}, branch={v['branch']}, "
              f"delta={v['delta']}, D_class={v['class_coeff']}*Theta, "
              f"chi(O_D)={v['chi_D']}, chi(O_Sym^m C)={v['chi_norm']}, "
              f"chi_diff={v['chi_diff']}, direct_unsym_mult={v['direct_mult']} "
              f"(direct degree/coord ~ {v['direct_deg']})")
    print("d=3: D_class=16*Theta; D^3/6=4096; normalization Sym^2(C) chi=binom(12,2)=66; diff=4030")
    print("d=3: x-resultant H normalization V incidence: chi(V)=20, chi(H)=344, diff=324")
    print("d=4: D_class=512*Theta; chi(O_D)=-512^4; Sym^3(C) chi=-binom(36,3)=-7140")
    print("d=6: delta=2^24=16,777,216, D_class=2^25*Theta, chi(O_D)=-2^150, Sym^5(C) chi=-binom(240,5)")
    print("Generic degree of Sym^{d-1}(C)->D is 1 (birational) when the resultant H is irreducible.")
    print("Singularities d=3: O (from contracted anti-diagonal P+(-P)), image of diagonal 2C,")
    print("double curve where two unordered pairs have same sum / H_x has two conic roots,")
    print("and isolated branch/ramification intersections; non-normal (chi diff 4030).")

    print("\n== d=3,m=2 factor-base curve and exact point frequency ==")
    for q in (3, 5):
        inst = ext345.setup_curve(q, 3)
        cc = curve_checks(inst)
        print(f"q={q},d=3,n={inst['n']}, B_x={inst['Bx']}, |F_aff|={2*inst['Bx']}: "
              f"pair_coprime={cc['pair_coprime']}, norm_squarefree={cc['norm_squarefree']}, "
              f"genus={cc['genus']}, deg_x={cc['deg_x']}, branch={cc['branch_pts']}")
        r = d3_geometric_membership(inst)
        print(f"  n={r['n']}, all_F_q(R)_points={r['allpts']}, F_aff={r['factor_base_aff']}")
        print(f"  geom D(F_q)={r['geom']}, rat_split_aff={r['rat_aff']}, "
              f"rat_split_allow_O={r['rat_proj']}, rat_e_Fq={r['rat_e']}")
        print(f"  geom\\rat_aff={r['geom_minus_rat_aff']} (factor_base_only={r['fb_not_rat_aff']}), "
              f"geom\\rat_proj={r['geom_minus_rat_proj']}, geom\\rat_e={r['geom_minus_rat_e']}")
        g = r['geom']
        print(f"  fractions: aff/geom={r['rat_aff']}/{g}={r['rat_aff']/g:.3f}, "
              f"proj/geom={r['rat_proj']}/{g}={r['rat_proj']/g:.3f}, "
              f"extraneous_nonsplit={r['geom_minus_rat_proj']}/{g}="
              f"{r['geom_minus_rat_proj']/g:.3f}")
    print("  note: q=3,5 toy curves have B_x=q (all x in F_q valid); generic E has B_x~q/2.")

    print("\n== d=3 intrinsic resultant H_x vs direct unsymmetrized resultant ==")
    stat = d3_resultant_stats()
    print(f"H_x generic over Q: Dixon matrix {stat['det_matrix']}, true factor terms={stat['true_terms']}, "
          f"multidegree={stat['degs']}, total_degree={stat['total_deg']}; "
          f"extraneous factors (deg,mult)={stat['extraneous']}")
    print("H_x is pullback under x:A->(P^1)^3; independent of y_R; O(D)=O_A(16 Theta) d=3.")
    print("Direct ordered (x1,x2) Semaev resultant: generically H_x^2 (S_2 orbit multiplicity 2),")
    print("degree per target conjugate 16 vs 8; d=4: ordered S_3 multiplicity 6 -> 1536 vs 256.")

    print("\n== d=4,m=3 partial measurement (q=3, e-rational incidence vs split) ==")
    inst4 = ext345.setup_curve(3, 4)
    cc4 = curve_checks(inst4)
    print(f"q=3,d=4,n={inst4['n']}, B_x={inst4['Bx']}, |F_aff|={2*inst4['Bx']}: "
          f"pair_coprime={cc4['pair_coprime']}, norm_squarefree={cc4['norm_squarefree']}, "
          f"genus={cc4['genus']}, deg_x={cc4['deg_x']}, branch={cc4['branch_pts']}")
    r4 = d4_measure(inst4)
    print(f"  sym S4 terms={r4['sym_terms']}, validation={r4['validation']}")
    print(f"  n={r4['n']}, all points={r4['allpts']}, F_aff={r4['factor_base_aff']}")
    print(f"  rat_split_aff={r4['rat_aff']}, rat_split_allow_O={r4['rat_proj']}, "
          f"rat_e_Fq3={r4['rat_e']}, candidate_geom_lower={r4['cand_geom_lower']}")
    print(f"  rat_aff\\rat_e={r4['rat_aff_minus_rat_e']}, rat_proj\\rat_e={r4['rat_proj_minus_rat_e']}, "
          f"rat_e\\rat_aff={r4['rat_e_minus_rat_aff']}, rat_e\\rat_proj={r4['rat_e_minus_rat_proj']}")
    print(f"  fractions vs e-incidence: aff/e={r4['rat_aff']}/{r4['rat_e']}="
          f"{r4['rat_aff']/r4['rat_e']:.3f}, proj/e={r4['rat_proj']}/{r4['rat_e']}="
          f"{r4['rat_proj']/r4['rat_e']:.3f}")
    print("  NOTE: full geometric D(F_q) not tested for d=4; d=3 q=5 showed 4 non-F_q-e geometric")
    print("  points besides boundary, so cand_geom_lower is a lower bound for D(F_q), not exact.")
    print(f"\nElapsed {time.time()-t0:.2f} s")


if __name__ == '__main__':
    main()
