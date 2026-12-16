#!/usr/bin/env python3
"""
c10_theta_decomposition_toy.py

Exact, deterministic truncated formal-series / q-series checks for the theta
quotient H_b(Z,t) = Theta(Z^b,t)/Theta(Z,t) for b = 3, 5, 7.

Conventions (from Zhang's TeX source tate.tex, lines 83-88):
    T_l = l(l-1)/2 for all l in Z,
    Theta(Z,t) = sum_{l in Z} (-1)^l t^{T_l} Z^l,
    Lambda(t) = prod_{a>=1} (1-t^a)^3,
    H_b(Z,t) = Theta(Z^b,t)/Theta(Z,t).
Jacobi triple product gives
    Theta(Z,t) = (1-Z) J(Z,t),
    J(Z,t) = prod_{a>=1} (1-t^a)(1-t^a Z)(1-t^a/Z) in 1 + t Z[Z,Z^{-1}][[t]],
so
    H_b(Z,t) = (1+Z+...+Z^{b-1}) J(Z^b,t)/J(Z,t)
is a power series in t with Laurent-polynomial coefficients in Z.

All arithmetic below is exact integer arithmetic over Z (no floating point).
The script is deterministic and uses only the Python standard library.
"""

import time
import sys
from collections import defaultdict
from math import isqrt

# A series is represented as dict tdeg -> dict zpow -> int (nonzero entries only).
# Laurent polynomial in Z at fixed t-degree is dict zpow -> int.

def clean_series(A):
    out = {}
    for d, p in A.items():
        q = {z: v for z, v in p.items() if v}
        if q:
            out[d] = q
    return out

def laurent_mul(p, q):
    if len(p) > len(q):
        p, q = q, p
    out = defaultdict(int)
    for z, v in p.items():
        for z2, w in q.items():
            out[z + z2] += v * w
    return {z: v for z, v in out.items() if v}

def series_mul(A, B, N):
    C = defaultdict(lambda: defaultdict(int))
    for da, pa in A.items():
        for db, pb in B.items():
            if da + db > N:
                continue
            pc = laurent_mul(pa, pb)
            tgt = C[da + db]
            for z, v in pc.items():
                tgt[z] += v
    return clean_series(C)

def mul_sparse(A, terms, N):
    """Multiply A by sum coeff * t^dt * Z^dz for (dt,dz,coeff) in terms."""
    C = defaultdict(lambda: defaultdict(int))
    for d, p in A.items():
        for z, v in p.items():
            for dt, dz, c in terms:
                nd = d + dt
                if nd <= N:
                    C[nd][z + dz] += v * c
    return clean_series(C)

def theta_series(b, N):
    """Direct theta series Theta(Z^b,t) = sum_l (-1)^l t^{T_l} Z^{b l}, truncated t^N."""
    # Need l(l-1)/2 <= N.  Use a generous finite range.
    L = isqrt(2 * N) + 4
    C = defaultdict(lambda: defaultdict(int))
    for l in range(-L, L + 1):
        T = l * (l - 1) // 2
        if T <= N:
            C[T][b * l] += 1 if (l % 2 == 0) else -1
    return clean_series(C)

def J_series(N):
    """J(Z,t) = Theta(Z,t)/(1-Z) = prod_{a>=1}(1-t^a)(1-t^a Z)(1-t^a/Z) mod t^{N+1}."""
    A = {0: {0: 1}}
    for a in range(1, N + 1):
        A = mul_sparse(A, [(0, 0, 1), (a, 0, -1)], N)
        A = mul_sparse(A, [(0, 0, 1), (a, 1, -1)], N)
        A = mul_sparse(A, [(0, 0, 1), (a, -1, -1)], N)
    return A

def inv_series(A, N):
    """Invert A in Z[Z,Z^{-1}][[t]] mod t^{N+1}; requires A[0] = 1."""
    assert A.get(0) == {0: 1}
    B = {0: {0: 1}}
    for n in range(1, N + 1):
        acc = defaultdict(int)
        for da, pa in A.items():
            if da == 0:
                continue
            db = n - da
            if db < 0 or db not in B:
                continue
            prod = laurent_mul(pa, B[db])
            for z, v in prod.items():
                acc[z] += v
        B[n] = {z: -v for z, v in acc.items() if v}
    return {d: p for d, p in B.items() if p}

def H_series(b, N):
    """Exact H_b(Z,t) mod t^{N+1} using the triple-product J representation."""
    J = J_series(N)
    Ji = inv_series(J, N)
    Jb = {d: {b * z: v for z, v in p.items()} for d, p in J.items()}
    ratio = series_mul(Jb, Ji, N)
    H = mul_sparse(ratio, [(0, j, 1) for j in range(b)], N)
    return H, J

def lambda_series_from_J(J):
    """Lambda(t) = J(1,t) (sum over z coefficients of J)."""
    out = {}
    for d, p in J.items():
        s = sum(p.values())
        if s:
            out[d] = s
    return out

def lambda_series_product(N):
    """Independent product prod_{a>=1}(1-t^a)^3."""
    A = {0: 1}
    for a in range(1, N + 1):
        # multiply by (1 - t^a)^3 = 1 - 3 t^a + 3 t^{2a} - t^{3a}
        B = defaultdict(int)
        for d, v in A.items():
            B[d] += v
            if d + a <= N: B[d + a] -= 3 * v
            if d + 2 * a <= N: B[d + 2 * a] += 3 * v
            if d + 3 * a <= N: B[d + 3 * a] -= v
        A = {d: v for d, v in B.items() if v}
    return A

def scalar_t_mul(L, H, N):
    """Multiply t-series scalar dict L by two-dimensional series H."""
    C = defaultdict(lambda: defaultdict(int))
    for dl, vl in L.items():
        for dh, ph in H.items():
            if dl + dh > N:
                continue
            tgt = C[dl + dh]
            for z, v in ph.items():
                tgt[z] += vl * v
    return clean_series(C)

def cone_coeff_for_n(b, n, N):
    """
    Coefficient of Z^n in Lambda(t) H_b(Z,t) from Zhang's signed-cone formula:
      sum_{l,nu,k} (-1)^{l+nu} chi(nu,k) t^{T_l+T_{nu+1}+nu k} Z^{b l+k},
      chi(nu,k)=1_{nu>=0}-1_{k<0}.
    For fixed n, k = n - b l.  chi is nonzero only when (nu>=0,k>=0) or
    (nu<0,k<0), where the exponent is nonnegative and the sum is finite at
    each t-degree.
    """
    res = defaultdict(int)
    L = isqrt(2 * N) + 4
    for l in range(-L, L + 1):
        Tl = l * (l - 1) // 2
        if Tl > N:
            continue
        k = n - b * l
        sl = 1 if (l % 2 == 0) else -1
        if k >= 0:
            nu = 0
            while True:
                Tnu1 = (nu + 1) * nu // 2  # T_{nu+1} for nu>=0
                E = Tl + Tnu1 + nu * k
                if E > N:
                    break
                s = sl * (1 if (nu % 2 == 0) else -1)
                res[E] += s          # chi = +1 for nu>=0, k>=0
                nu += 1
        else:
            m = 1
            while True:
                # nu = -m, k<0, chi = -1 for nu<0
                Tnu1 = m * (m - 1) // 2   # T_{1-m}
                E = Tl + Tnu1 + m * (-k)  # (-m)*k = m*(-k)
                if E > N:
                    break
                s = sl * (1 if (m % 2 == 0) else -1)  # (-1)^{-m}=(-1)^m
                res[E] -= s               # multiply by chi = -1
                m += 1
    return {E: v for E, v in res.items() if v}

def poly_to_C(H, N):
    """Convert t->z table to n->t table C[n][k] = [t^k Z^n] H."""
    C = defaultdict(dict)
    for d, p in H.items():
        for z, v in p.items():
            if v:
                C[z][d] = v
    return C

def get_c(C, n):
    return C.get(n, {})

def shift_up(c, E):
    return {k + E: v for k, v in c.items()} if E >= 0 else None

def eq_trunc(a, b, N, shift=0):
    """Check a(t) == t^shift b(t) through t^N using known coefficients <=N."""
    # coefficient of t^k in a equals coeff of t^{k-shift} in b
    for k in range(N + 1):
        av = a.get(k, 0)
        j = k - shift
        bv = b.get(j, 0) if 0 <= j <= N else 0
        if av != bv:
            return False
    return True

def first_nonzero_t(c, N):
    for k in range(N + 1):
        if c.get(k, 0) != 0:
            return k
    return None

def rank_mod_prime(rows, p=1000000007):
    """Exact lower-bound rank over Q via row reduction mod prime p."""
    if not rows:
        return 0
    A = [[x % p for x in row] for row in rows]
    m = len(A)
    n = len(A[0])
    rank = 0
    for col in range(n):
        piv = None
        for r in range(rank, m):
            if A[r][col] % p:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], p - 2, p)
        A[rank] = [(x * inv) % p for x in A[rank]]
        for r in range(m):
            if r != rank and A[r][col] % p:
                fac = A[r][col]
                A[r] = [(A[r][j] - fac * A[rank][j]) % p for j in range(n)]
        rank += 1
        if rank == m:
            break
    return rank

def run_b(b, N):
    t0 = time.time()
    d = b * b - 1
    c = b * (b - 1) // 2          # b(b-1)/2
    lo = -c
    hi = lo + d - 1
    center = (b - 1) // 2

    H, J = H_series(b, N)

    # 1. Theta triple product check: (1-Z) J(Z,t) == Theta(Z,t)
    one_minus_Z_J = mul_sparse(J, [(0, 0, 1), (0, 1, -1)], N)
    Theta_direct = theta_series(1, N)
    triple_ok = (one_minus_Z_J == Theta_direct)

    # Lambda from J and direct product
    Lam = lambda_series_from_J(J)
    Lam2 = lambda_series_product(N)
    lambda_ok = all(Lam.get(k, 0) == Lam2.get(k, 0) for k in range(N + 1))

    LH = scalar_t_mul(Lam, H, N)

    # 2. Cone comparison coefficientwise in Z.
    C = poly_to_C(H, N)
    CL = poly_to_C(LH, N)
    all_n = set(C.keys()) | set(CL.keys())
    nmin = min(all_n) if all_n else 0
    nmax = max(all_n) if all_n else 0
    cone_checked = 0
    cone_mismatch = 0
    for n in range(nmin - 2, nmax + 3):
        actual = CL.get(n, {})
        cone = cone_coeff_for_n(b, n, N)
        if actual != cone:
            cone_mismatch += 1
        cone_checked += 1

    # 3. Recurrence, symmetry, transformation-law checks
    # recurrence c_{n+d}=t^{n+c} c_n; check all n with n+c>=0 and within support
    rec_checked = 0
    rec_bad = 0
    for n in range(max(nmin - 2, -c), nmax + 2):
        E = n + c
        if E < 0:
            continue
        # both c_n and c_{n+d} known through N; if outside stored range they are 0 truncations
        cn = get_c(C, n)
        cnd = get_c(C, n + d)
        if not eq_trunc(cnd, cn, N, shift=E):
            rec_bad += 1
        rec_checked += 1
    sym_checked = 0
    sym_bad = 0
    for n in range(nmin - 2, nmax + 3):
        cn = get_c(C, n)
        cm = get_c(C, b - 1 - n)
        if cn != cm:
            sym_bad += 1
        sym_checked += 1
    # H_b(1,t) == b (constant series)
    eval1 = {}
    for k in range(N + 1):
        s = 0
        for z, v in H.get(k, {}).items():
            s += v
        eval1[k] = s
    H_at_1_ok = (eval1.get(0, 0) == b and all(eval1.get(k, 0) == 0 for k in range(1, N + 1)))

    # 4. Valuations in centered interval [lo,hi]
    vals = {}
    missing = []
    for rho in range(lo, hi + 1):
        cr = get_c(C, rho)
        v = first_nonzero_t(cr, N)
        vals[rho] = v
        if v is None:
            missing.append(rho)
    expected_missing = [rho for rho in range(lo, hi + 1) if rho % (b + 1) == b]
    missing_ok = (missing == expected_missing)
    nonzero_res = [rho for rho in range(lo, hi + 1) if vals[rho] is not None]
    N_nonzero = len(nonzero_res)
    full_t_support = all(
        all(get_c(C, rho).get(k, 0) != 0 for k in range(vals[rho], N + 1))
        for rho in nonzero_res
    )

    # 5. Reflection symmetry on centered reps and orbit decomposition
    def refl(rho):
        return (b - 1 - rho - lo) % d + lo
    # Check centered symmetry c_rho == c_{refl(rho)} (no t-shift needed)
    centered_sym_bad = 0
    for rho in range(lo, hi + 1):
        if get_c(C, rho) != get_c(C, refl(rho)):
            centered_sym_bad += 1
    # Orbits among nonzero residues
    seen = set()
    orbits = []
    for rho in nonzero_res:
        if rho in seen:
            continue
        orb = sorted({rho, refl(rho)})
        for x in orb:
            seen.add(x)
        orbits.append(orb)
    R_ind = len(orbits)
    fixed_orbits = [orb[0] for orb in orbits if len(orb) == 1]
    pair_orbits = [orb for orb in orbits if len(orb) == 2]
    # Representative with minimal valuation (then smallest abs) for each orbit
    reps = []
    for orb in orbits:
        rep = min(orb, key=lambda x: (vals[x], abs(x), x))
        reps.append(rep)

    # Distinctness of independent coefficient sequences modulo t-shift,
    # and Q-rank of their coefficient vectors.
    norm_series = {}
    for rho in reps:
        cr = get_c(C, rho)
        v = vals[rho]
        norm_series[rho] = tuple(cr.get(k + v, 0) for k in range(N - v + 1))
    distinct_classes = len(set(norm_series.values())) == len(reps)
    # Full coefficient vectors up to N (include zeros) row rank mod p
    rows = []
    for rho in reps:
        cr = get_c(C, rho)
        rows.append([cr.get(k, 0) for k in range(N + 1)])
    rank_coeffs = rank_mod_prime(rows)

    # 6. Holomorphic theta decomposition check:
    # H_b = sum_{rho} c_rho(t) Z^rho sum_m t^{Q_rho(m)} Z^{d m},
    # Q_rho(m)= d/2 m^2 + (rho-center) m = d*m(m-1)/2 + m*(rho+c).
    thetaR = defaultdict(lambda: defaultdict(int))
    Q_min_nonneg = True
    theta_rel_checked = 0
    theta_rel_bad = 0
    # m range: Q <= N plus small margin; Q grows like d/2 m^2
    M = isqrt(2 * (N + 4 * d) // max(d, 1)) + 4
    for rho in range(lo, hi + 1):
        cr = get_c(C, rho)
        lam = rho - center
        for m in range(-M - 2, M + 3):
            Q = (d // 2) * m * m + lam * m
            if Q < 0:
                Q_min_nonneg = False
            n = rho + d * m
            # relation c_{rho+md} = t^Q c_rho, only check when Q>=0 (always expected)
            if Q >= 0 and abs(m) <= 6:
                if not eq_trunc(get_c(C, n), cr, N, shift=Q):
                    theta_rel_bad += 1
                theta_rel_checked += 1
            if Q <= N:
                for k, v in cr.items():
                    if k + Q <= N:
                        thetaR[k + Q][n] += v
    thetaR = clean_series(thetaR)
    theta_decomp_ok = (thetaR == H) and Q_min_nonneg and (theta_rel_bad == 0)

    # 7. Single unary characteristic impossible by support-size/coset test
    # Support S nonzero residues mod d has size N_nonzero=b(b-1); a single coset
    # of a subgroup of Z/dZ has size dividing d.
    support_size_not_divisor = (d % N_nonzero != 0)
    single_coset_possible = not support_size_not_divisor

    # 8. Single-quotient direct computation complexity measures
    term_count = sum(len(p) for p in H.values())
    # Count nonzero coeffs in cone vs H? Not needed; report term count/time.
    elapsed = time.time() - t0

    # Assemble report values
    report = {
        'b': b, 'N': N, 'd': d, 'c': c, 'lo': lo, 'hi': hi, 'center': center,
        'triple_ok': triple_ok, 'lambda_ok': lambda_ok,
        'nmin': nmin, 'nmax': nmax, 'cone_checked': cone_checked, 'cone_mismatch': cone_mismatch,
        'rec_checked': rec_checked, 'rec_bad': rec_bad,
        'sym_checked': sym_checked, 'sym_bad': sym_bad,
        'H_at_1_ok': H_at_1_ok,
        'missing': missing, 'missing_expected': expected_missing, 'missing_ok': missing_ok,
        'N_nonzero': N_nonzero, 'full_t_support': full_t_support,
        'vals': vals, 'refl_bad': centered_sym_bad,
        'orbits': orbits, 'R_ind': R_ind, 'fixed_orbits': fixed_orbits,
        'pair_count': len(pair_orbits), 'reps': reps,
        'norm_distinct': distinct_classes, 'rank_coeffs': rank_coeffs,
        'theta_decomp_ok': theta_decomp_ok, 'Q_min_nonneg': Q_min_nonneg,
        'theta_rel_checked': theta_rel_checked, 'theta_rel_bad': theta_rel_bad,
        'theta_terms': sum(len(p) for p in thetaR.values()),
        'support_size_not_divisor': support_size_not_divisor,
        'single_coset_possible': single_coset_possible,
        'term_count': term_count, 'elapsed': elapsed,
        'expected_R': (b * b - b + 2) // 2,
    }
    return report

def main():
    t_start = time.time()
    N = 24
    print("=" * 78)
    print("C10 theta decomposition toy: exact truncated checks for b=3,5,7")
    print("=" * 78)
    print("Theta convention: T_l=l(l-1)/2, Theta(Z,t)=sum_l (-1)^l t^{T_l} Z^l")
    print("J=Theta/(1-Z)=prod_{a>=1}(1-t^a)(1-t^a Z)(1-t^a/Z); H_b=Theta(Z^b)/Theta(Z)")
    print("Truncation order in t: N = %d (all computations exact integer arithmetic)" % N)
    print("Centered residue interval for mod d=b^2-1: rho in [-b(b-1)/2, -b(b-1)/2 + d - 1]")
    print()

    reports = {}
    for b in (3, 5, 7):
        R = run_b(b, N)
        reports[b] = R
        print("-" * 78)
        print("b = %d   d=b^2-1=%d   c=b(b-1)/2=%d   centered interval [%d,%d]" %
              (b, R['d'], R['c'], R['lo'], R['hi']))
        print("-" * 78)
        print("Theta triple product (1-Z)J == Theta direct:      %s" % R['triple_ok'])
        print("Lambda = J(1,t) == prod (1-t^a)^3:                 %s" % R['lambda_ok'])
        print("Direct quotient coefficient Z-range at t<=N:      [%d,%d]" % (R['nmin'], R['nmax']))
        print("Cone formula comparison: %d Z-coefficients checked, %d mismatches" %
              (R['cone_checked'], R['cone_mismatch']))
        print("Recurrence c_{n+d}=t^{n+c} c_n: %d checks, %d failures (E=n+c>=0)" %
              (R['rec_checked'], R['rec_bad']))
        print("Reflection c_n=c_{b-1-n}:         %d checks, %d failures" %
              (R['sym_checked'], R['sym_bad']))
        print("Centered symmetry c_rho=c_{refl(rho)} on [lo,hi]: %d failures" % R['refl_bad'])
        print("H_b(1,t) == b:                                    %s" % R['H_at_1_ok'])
        print("Missing residue classes (zero through t^%d):         %s" % (N, R['missing']))
        print("Expected rho == -1 mod (b+1):                     %s  (match=%s)" %
              (R['missing_expected'], R['missing_ok']))
        print("Nonzero residue classes N(b)=b(b-1):              %d" % R['N_nonzero'])
        print("Full t-support from valuation to N for all nonzero:%s" % R['full_t_support'])
        print("Valuations v_rho (None = zero through t^%d):" % N)
        # print in blocks of 12
        items = [(rho, R['vals'][rho]) for rho in range(R['lo'], R['hi'] + 1)]
        for i in range(0, len(items), 12):
            chunk = items[i:i + 12]
            print("   " + "  ".join("%4d:%s" % (rho, 'zero' if v is None else str(v))
                                    for rho, v in chunk))
        print("Reflection orbits on nonzero residues: R(b)=%d "
              "(fixed=%d, pairs=%d; expected (b^2-b+2)/2=%d)" %
              (R['R_ind'], len(R['fixed_orbits']), R['pair_count'], R['expected_R']))
        print("Fixed orbit representatives: %s" % R['fixed_orbits'])
        print("All orbit reps (min val): %s" % R['reps'])
        print("Normalized coefficient series distinct mod t^m:  %s" % R['norm_distinct'])
        print("Q-rank of truncated coefficient matrix (mod p):   %d (R=%d)" %
              (R['rank_coeffs'], R['R_ind']))
        print("Holomorphic theta decomposition H=sum c_rho Z^rho theta_rho checked: %s" %
              R['theta_decomp_ok'])
        print("  Q_rho(m)= (d/2)m^2 + (rho-(b-1)/2)m >= 0 on tested m: %s" %
              R['Q_min_nonneg'])
        print("  Recurrence c_{rho+md}=t^{Q_rho(m)}c_rho: %d checks, %d failures" %
              (R['theta_rel_checked'], R['theta_rel_bad']))
        print("  Common positive-definite quadratic coefficient d/2=%d, dimension=1" %
              (R['d'] // 2))
        print("Support size b(b-1)=%d does not divide d=%d: %s => single unary characteristic coset impossible: %s" %
              (R['N_nonzero'], R['d'], R['support_size_not_divisor'],
               not R['single_coset_possible']))
        print("Direct single-quotient computation: %d nonzero (t,Z) terms, %.4f s" %
              (R['term_count'], R['elapsed']))
        print()

    # Summary table
    print("=" * 78)
    print("SUMMARY")
    print("=" * 78)
    print(" b | d=b^2-1 | nonzero chars | independent R(b) | fixed | pairs | common Q | theta decomp | cone | rec | sym")
    print("---+---------+---------------+---------------+-------+-------+----------+--------------+------+-----+----")
    for b in (3, 5, 7):
        R = reports[b]
        print(" %d |   %2d    |      %2d       |       %2d      |   %d   |  %2d   |   d/2=%d  |     %s      |  %s  |  %s  |  %s" %
              (b, R['d'], R['N_nonzero'], R['R_ind'], len(R['fixed_orbits']),
               R['pair_count'], R['d'] // 2, R['theta_decomp_ok'],
               R['cone_mismatch'] == 0, R['rec_bad'] == 0, R['sym_bad'] == 0))
    print()
    print("Total validations: triple-product=%s, lambda=%s, cone=%s, recurrence=%s, symmetry=%s, theta-decomp=%s" %
          (all(r['triple_ok'] for r in reports.values()),
           all(r['lambda_ok'] for r in reports.values()),
           all(r['cone_mismatch'] == 0 for r in reports.values()),
           all(r['rec_bad'] == 0 for r in reports.values()),
           all(r['sym_bad'] == 0 and r['refl_bad'] == 0 for r in reports.values()),
           all(r['theta_decomp_ok'] for r in reports.values())))
    print("Total script runtime: %.4f s" % (time.time() - t_start))

if __name__ == '__main__':
    main()
