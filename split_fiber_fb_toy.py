#!/usr/bin/env python3
"""Small exact diagnostics for split-fiber factor bases on prime-order toy curves.

Pure stdlib, diagnostic only (uses known scalar labels / point table to measure
coverage, additive energy, formal fiber relations and toy DLP recovery).
No existing files are modified.  Runtime target: < 60 s.
"""
import math
import random
import time

# ---------------------------------------------------------------- basic EC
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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def legendre(v, p):
    v %= p
    if v == 0:
        return 0
    r = pow(v, (p - 1) // 2, p)
    return 1 if r == 1 else -1

def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif legendre(rhs, p) == 1:
            cnt += 2
    return cnt

def make_fixture(p, a, b, n, G):
    assert point_count(p, a, b) == n, "point count mismatch"
    pts = [None] * n
    cur = None
    for k in range(n):
        pts[k] = cur
        cur = ec_add(cur, G, p, a)
    assert cur is None and len(set(pts)) == n, "G order mismatch"
    x_to_k = {}
    for k in range(1, n):
        x, y = pts[k]
        canon = min(k, n - k)
        if x in x_to_k:
            assert x_to_k[x] == canon
        x_to_k[x] = canon
    assert len(x_to_k) == (n - 1) // 2
    # x-value of each canonical x-orbit
    k_to_x = {}
    for k in range(1, n):
        x, y = pts[k]
        k_to_x[k] = x
    return dict(p=p, a=a, b=b, n=n, G=G, pts=pts, x_to_k=x_to_k,
                k_to_x=k_to_x, xorbits=(n - 1) // 2)

# ---------------------------------------------------------------- coverage/energy
def symmetric_S(ks, n):
    S = []
    for k in ks:
        k %= n
        assert k != 0
        S.append(k)
        S.append(n - k)
    return S

def coverage_stats(ks, n, m_max=4):
    """Exact x-orbit coverage of exact-length signed m-sums (repetition allowed)."""
    S = symmetric_S(ks, n)
    Sset = set(S)
    cur = set(Sset)
    res = {}
    for m in range(1, m_max + 1):
        if m > 1:
            nxt = set()
            for a in cur:
                for b in S:
                    nxt.add((a + b) % n)
            cur = nxt
        reached = set()
        for s in cur:
            if s != 0:
                reached.add(min(s, n - s))
        res[m] = len(reached) / ((n - 1) // 2)
    return res

def energy_triples(ks, n):
    S = symmetric_S(ks, n)
    hist = {}
    for a in S:
        for b in S:
            s = (a + b) % n
            hist[s] = hist.get(s, 0) + 1
    energy = sum(v * v for v in hist.values())
    triples = sum(hist.get((-c) % n, 0) for c in S)
    return energy, triples

# ---------------------------------------------------------------- polynomial helpers
def poly_mul(A, B, p):
    """Dense coefficient lists low->high mod p."""
    C = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                if b:
                    C[i + j] = (C[i + j] + a * b) % p
    return C

def root_poly(xs, p):
    """prod (X - x)."""
    P = [1]
    for x in xs:
        P = poly_mul(P, [(-x) % p, 1], p)
    return P

def trim_terms(P, p):
    return sum(1 for c in P if c % p != 0)

# ---------------------------------------------------------------- constructions
def divisors_of(n):
    return [d for d in range(2, n + 1) if n % d == 0]

def xD_fibers_by_D(fx, D):
    """For D | p-1, group all nonzero x in F_p by s=x^D. Return list of records."""
    p = fx['p']
    groups = {}
    for x in range(1, p):
        s = pow(x, D, p)
        groups.setdefault(s, []).append(x)
    recs = []
    for s, xs in sorted(groups.items()):
        ks = [fx['x_to_k'][x] for x in xs if x in fx['x_to_k']]
        recs.append(dict(D=D, s=s, roots=xs, ks=sorted(ks), oncurve=len(ks),
                         offcurve=len(xs) - len(ks)))
    return recs

def xD_sets_of_size(fx, B, max_sets=8):
    """Find single split x^D fibers with exactly B on-curve x-orbits."""
    p = fx['p']
    cands = []
    for D in divisors_of(p - 1):
        if D < B or D > min(p - 1, 3 * B + 12):
            continue
        recs = xD_fibers_by_D(fx, D)
        for r in recs:
            if r['oncurve'] == B:
                cands.append(r)
    # deterministic ordering: prefer smaller D, then smaller s
    cands.sort(key=lambda r: (r['D'], r['s']))
    return cands[:max_sets], len(cands)

def cubic_y_fibers(fx):
    """Split fibers of f=y: squares c=t^2 whose cubic g(x)=c splits into 3 roots."""
    p, a, b = fx['p'], fx['a'], fx['b']
    gvals = {}
    for x in range(p):
        c = (x * x * x + a * x + b) % p
        gvals.setdefault(c, []).append(x)
    fibers = []
    for c, xs in sorted(gvals.items()):
        if c == 0 or legendre(c, p) != 1:
            continue  # need y^2=c, i.e. t in F_p; c=0 is 2-torsion (none on prime odd n)
        if len(xs) == 3:
            ks = sorted(fx['x_to_k'][x] for x in xs if x in fx['x_to_k'])
            if len(ks) == 3:
                fibers.append(dict(c=c, xs=xs, ks=ks))
    return fibers

def fiber_relation_row(ks, n):
    """Find signs eps_i in {+, -} with sum eps_i*ks_i == 0 mod n; verify unique-ish."""
    if len(ks) == 3:
        k1, k2, k3 = ks
        for s1 in (1, -1):
            for s2 in (1, -1):
                for s3 in (1, -1):
                    if (s1 * k1 + s2 * k2 + s3 * k3) % n == 0:
                        return [s1, s2, s3]
    return None

# ---------------------------------------------------------------- linear algebra mod prime n
def solve_linear(rows, n):
    """rows: list (coeffs length nv, rhs). Return (rank, sol or None if underdetermined/inconsistent)."""
    A = [([c % n for c in coeffs], rhs % n) for coeffs, rhs in rows]
    if not A:
        return 0, [0] * 0
    nv = len(A[0][0])
    m = len(A)
    pivots = []
    r = 0
    for c in range(nv):
        piv = None
        for i in range(r, m):
            if A[i][0][c] % n != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][0][c], -1, n)
        A[r] = [([v * inv % n for v in A[r][0]]), A[r][1] * inv % n]
        for i in range(m):
            if i != r and A[i][0][c] % n != 0:
                f = A[i][0][c] % n
                A[i] = ([((A[i][0][j] - f * A[r][0][j]) % n) for j in range(nv)],
                        (A[i][1] - f * A[r][1]) % n)
        pivots.append(c)
        r += 1
        if r == m:
            break
    # inconsistency 0 = nonzero
    for i in range(r, m):
        if A[i][1] % n != 0:
            return r, None
    if len(pivots) < nv:
        return r, None  # underdetermined
    sol = [0] * nv
    for i, c in enumerate(pivots):
        sol[c] = A[i][1] % n
    return r, sol

def dlp_toy(fx, ks, n, m=3, r_hom=None, alpha_true=None, seed=12345, max_attempts=2000):
    """Toy direct-table DLP using signed m-sums of x-orbits.

    Unknowns [lambda_1..lambda_B, alpha].  Target R = uG + vQ yields
    sum c_i lambda_i - v alpha = u.  Optional homogeneous fiber rows on lambda.
    """
    B = len(ks)
    n = fx['n']
    G = fx['G']
    # verify alpha true
    Q = None
    cur = G
    # brute Q = [alpha_true]G
    Q = fx['pts'][alpha_true % n]
    # direct signed m-sum table over x-orbit representatives k_i and -k_i
    # table key: sum mod n -> coefficient vector (tuple length B) for one witness
    S = []
    for i, k in enumerate(ks):
        S.append((k, i, 1))
        S.append(((n - k) % n, i, -1))
    table = {}
    # exact ordered tuples length m; B<=3, m=3 => 6^3=216
    import itertools
    for tup in itertools.product(S, repeat=m):
        s = sum(t[0] for t in tup) % n
        if s in table:
            continue
        coeff = [0] * B
        for _, i, sg in tup:
            coeff[i] = (coeff[i] + sg) % n
        table[s] = coeff
    rng = random.Random(seed)
    rows = []
    hom_rows = []
    if r_hom:
        for hr in r_hom:
            hom_rows.append((list(hr) + [0], 0))
    used_rows = [(list(hr) + [0], 0) for hr in (r_hom or [])]
    attempts = 0
    target_rows = 0
    solved = False
    rnk = None
    alpha_rec = None
    target_attempts = []
    while attempts < max_attempts and not solved:
        attempts += 1
        u = rng.randrange(n)
        v = rng.randrange(n)
        # target scalar r = u + v*alpha_true mod n
        r = (u + v * alpha_true) % n
        if r in table:
            coeff = table[r]
            # row: coeff . lambda - v alpha = u
            row = [(c % n) for c in coeff] + [(-v) % n]
            rows.append((row, u))
            used_rows.append((row, u))
            target_rows += 1
            target_attempts.append(attempts)
            rnk, sol = solve_linear(used_rows, n)
            if sol is not None and rnk == B + 1:
                # full rank; alpha is last variable
                if sol[B] == alpha_true % n:
                    alpha_rec = sol[B]
                    solved = True
                else:
                    # should never happen; actual rows are consistent
                    alpha_rec = sol[B]
                    solved = True
    return dict(solved=solved, attempts=attempts, target_rows=target_rows,
                table_distinct=len(table), rank=rnk, alpha_rec=alpha_rec,
                alpha_true=alpha_true, r_hom=len(r_hom or []))


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    FIX = {
        'T101': (101, 59, 6, 107, (78, 4), 37),
        'T211': (211, 166, 158, 227, (155, 121), 73),
        'T1009': (1009, 1, 14, 1013, (0, 425), 701),
    }
    print("SPLIT-FIBER FACTOR BASE TOY (pure stdlib, exact, diagnostic only)")
    print("=" * 78)
    fx_all = {}
    for name, (p, a, b, n, G, alpha) in FIX.items():
        fx = make_fixture(p, a, b, n, G)
        fx['alpha'] = alpha
        fx_all[name] = fx
        print(f"{name}: p={p}, a={a}, b={b}, n={n}, G={G}, x-orbits={(n-1)//2}, "
              f"#E={point_count(p,a,b)}, alpha={alpha}")
    print()

    # ---- Section 1: fiber size distributions / splitting fractions
    print("SECTION 1: FIBER SIZE DISTRIBUTIONS ON E(F_p) (x-orbit counts per fiber)")
    print("x^D split fibers (D | p-1), all nonzero D-th-power target values;")
    print("binomial reference: mean D/2, sd sqrt(D)/2, full-split prob ~ 2^-D.")
    for name, fx in fx_all.items():
        print(f"--- {name} (p-1={fx['p']-1}) ---")
        for D in [d for d in [5, 6, 7, 8, 10, 12, 14, 20, 28, 36, 48, 56, 63, 72, 84]
                  if d < fx['p'] - 1 and (fx['p'] - 1) % d == 0][:9]:
            recs = xD_fibers_by_D(fx, D)
            sz = [r['oncurve'] for r in recs]
            mean = sum(sz) / len(sz)
            sd = math.sqrt(sum((v - mean) ** 2 for v in sz) / len(sz))
            full = sum(1 for v in sz if v == D)
            print(f"  D={D:2d}: #fib={len(recs):3d}, mean={mean:5.2f} (D/2={D/2:4.1f}), "
                  f"sd={sd:4.2f}, min={min(sz):2d}, max={max(sz):2d} "
                  f"(max/D={max(sz)/D:.2f}), full-split={full}, off-curve roots total={sum(r['offcurve'] for r in recs)}")
        # cubic y fibers
        cf = cubic_y_fibers(fx)
        print(f"  f=y (degree 3): split 3-point fibers with square c: {len(cf)} "
              f"out of {(fx['p']-1)//2} square c values = {len(cf)/((fx['p']-1)/2):.3f} "
              f"(S3 prediction ~1/6); each gives 3 x-orbits and a sum-zero triple.")
    print()

    # availability on a safe prime p=107 (p-1=2*53)
    print("Availability check for safe prime p=107 (p-1=2*53):")
    gs = []
    for D in range(2, 54):
        g = math.gcd(D, 106)
        gs.append((D, g))
    print("  D=2..53: max gcd(D,p-1) for D<53 is",
          max(g for D, g in gs if D < 53), "; at D=53 gcd=53; at D=106 gcd=106.")
    print("  Thus for D<53, every x^D fiber has at most g<=2 rational x-roots")
    print("  (<=2 x-orbits, O(1) after the on-curve filter); at D=53 the two fibers")
    print("  have ~53 x-roots each (B~p/4, quadratic-residue cosets); medium D ~")
    print("  n^{1/6} with large split fiber does NOT exist unless p-1 (or p+1 for")
    print("  Chebyshev/torus) has a large divisor.")
    print()

    # ---- Section 2: coverage / energy on T1009 for B=3,4,6 (less saturation)
    print("SECTION 2: EXACT COVERAGE / ADDITIVE ENERGY / TRIPLE COLLISIONS")
    print("coverage = fraction of (n-1)/2 finite x-orbits reached by exact signed m-sums;")
    print("energy E = sum_s r(s)^2 over symmetric point set (2B points); T3 = #ordered")
    print("zero-sum triples in symmetric point set.  Controls: random B-subsets and")
    print("small-x interval_0.  Fiber stats are means over up to 8 available sets.")
    print()

    def eval_sets(fx, sets, m_max=4):
        n = fx['n']
        covs = {m: [] for m in range(2, m_max + 1)}
        ens = []
        t3s = []
        for ks in sets:
            cv = coverage_stats(ks, n, m_max)
            en, t3 = energy_triples(ks, n)
            for m in covs:
                covs[m].append(cv[m])
            ens.append(en)
            t3s.append(t3)
        return covs, ens, t3s

    def mean_sd(v):
        if not v:
            return (float('nan'), float('nan'))
        mu = sum(v) / len(v)
        if len(v) < 2:
            return mu, 0.0
        sd = math.sqrt(sum((x - mu) ** 2 for x in v) / (len(v) - 1))
        return mu, sd

    summary_lines = []
    for name in ['T1009', 'T101', 'T211']:
        fx = fx_all[name]
        n = fx['n']; p = fx['p']
        print(f"--- {name} (n={n}, |X|={fx['xorbits']}) ---")
        Bs = [3, 4, 6] if name == 'T1009' else [3, 4]
        for B in Bs:
            rng = random.Random(20261215 + 100 * B + sum(ord(c) for c in name))
            n_rand = 36 if name == 'T1009' else 24
            rand_sets = [sorted(rng.sample(range(1, (n - 1) // 2 + 1), B)) for _ in range(n_rand)]
            # interval_0: on-curve x-values with smallest actual x value
            x_orbits_by_x = sorted((fx['k_to_x'][k], k) for k in range(1, (n - 1) // 2 + 1))
            interval_ks = [k for x, k in x_orbits_by_x[:B]]
            # x^D single fibers of exact size B
            all_xD, n_cand = xD_sets_of_size(fx, B, max_sets=10000)
            xD_sets = all_xD[:8]
            xD_ks_list = [r['ks'] for r in xD_sets]
            xD_metas = xD_sets
            partial_sets = [r for r in all_xD if r['offcurve'] > 0][:8]
            # cubic y fibers for B multiple of 3
            cub_ks_list = []
            cub_meta = None
            if B % 3 == 0:
                cf = cubic_y_fibers(fx)
                kfib = B // 3
                if len(cf) >= kfib:
                    # deterministic spread of combinations
                    combos = []
                    if kfib == 1:
                        combos = [[r] for r in cf[:8]]
                    else:
                        for j in range(min(8, len(cf) - kfib + 1)):
                            combos.append([cf[j + t] for t in range(kfib)])
                    for comb in combos:
                        ks = sorted(sum((r['ks'] for r in comb), []))
                        if len(ks) == B:  # disjoint automatically (distinct c)
                            cub_ks_list.append(ks)
                    cub_meta = cf
            fam_rows = []
            cov_r, en_r, t3_r = eval_sets(fx, rand_sets)
            mu_cov_rand = {m: mean_sd(cov_r[m])[0] for m in cov_r}
            en_r_mu = mean_sd(en_r)[0]
            t3_r_mu = mean_sd(t3_r)[0]
            # interval
            cov_i, en_i, t3_i = eval_sets(fx, [interval_ks])
            fam_rows.append(('random', len(rand_sets), 0, '-', '-', cov_r, en_r, t3_r))
            fam_rows.append(('interval_0', 1, 0, '-', '-', cov_i, en_i, t3_i))
            if xD_ks_list:
                cov_x, en_x, t3_x = eval_sets(fx, xD_ks_list)
                # representative natural poly info
                r0 = xD_metas[0]
                ex_poly = root_poly([fx['k_to_x'][k] for k in xD_metas[0]['ks']], p)
                ex_terms = trim_terms(ex_poly, p)
                n_full = sum(1 for r in xD_metas if r['offcurve'] == 0)
                nat = (f"x^{r0['D']}-s (deg {r0['D']}, 2 terms; roots {r0['D']}, "
                       f"off {r0['offcurve']}); exact L_S deg {B}, {ex_terms} terms; "
                       f"full-split selected {n_full}/{len(xD_metas)}")
                fam_rows.append(('x^D fiber', len(xD_ks_list), 0, nat,
                                 f"deg {B}, {ex_terms} terms", cov_x, en_x, t3_x))
            if partial_sets:
                cov_p, en_p, t3_p = eval_sets(fx, [r['ks'] for r in partial_sets])
                r0p = partial_sets[0]
                ex_poly_p = root_poly([fx['k_to_x'][k] for k in r0p['ks']], p)
                ex_terms_p = trim_terms(ex_poly_p, p)
                natp = (f"x^{r0p['D']}-s (deg {r0p['D']}, 2 terms; roots {r0p['D']}, "
                        f"off {r0p['offcurve']}); exact L_S deg {B}, {ex_terms_p} terms")
                fam_rows.append(('x^D partial', len(partial_sets), 0, natp,
                                 f"deg {B}, {ex_terms_p} terms", cov_p, en_p, t3_p))
            if cub_ks_list:
                cov_c, en_c, t3_c = eval_sets(fx, cub_ks_list)
                kfib = B // 3
                # construct representative first combination fibers and relations
                rels = []
                first_comb = cub_meta[:kfib]
                for r in first_comb:
                    rels.append(fiber_relation_row(r['ks'], n))
                rank_h = sum(1 for rr in rels if rr is not None)
                # natural polynomial prod (x^3+a x+b - c_j)
                Pnat = [1]
                for r in first_comb:
                    Pnat = poly_mul(Pnat, [((fx['b'] - r['c']) % p), fx['a'] % p, 0, 1], p)
                nat_terms = trim_terms(Pnat, p)
                nat = (f"Q(g(x)), deg {3*kfib}, {kfib+1} terms in g; "
                       f"x-expanded deg {3*kfib}, {nat_terms} terms")
                fam_rows.append(('cubic y fiber', len(cub_ks_list), rank_h, nat,
                                 f"deg {B}, {nat_terms} terms (exact)", cov_c, en_c, t3_c))
            print(f" B={B}: xD single-fiber candidates of exact size: {n_cand}")
            print("  family          sets r_h  coverage m2      m3          m4       ratio_m3 ratio_m4  E/E_rand T3/T3_rand  natural_defining_poly")
            for fam, nsets, rh, nat, exinfo, cov, ens, t3s in fam_rows:
                cm = {m: mean_sd(cov[m])[0] for m in cov}
                cm2 = {m: mean_sd(cov[m])[1] for m in cov}
                em = mean_sd(ens)[0]
                tm = mean_sd(t3s)[0]
                ratio3 = cm[3] / mu_cov_rand[3] if mu_cov_rand[3] > 0 else float('nan')
                ratio4 = cm[4] / mu_cov_rand[4] if mu_cov_rand[4] > 0 else float('nan')
                print(f"  {fam:<15s} {nsets:4d} {rh:3d}  "
                      f"{cm[2]:.3f}+/-{cm2[2]:.2f}  {cm[3]:.3f}+/-{cm2[3]:.2f}  {cm[4]:.3f}+/-{cm2[4]:.2f}  "
                      f"{ratio3:6.3f}  {ratio4:6.3f}  {em/en_r_mu:7.2f}  {tm/t3_r_mu if t3_r_mu else float('inf'):8.2f}  {nat}")
                summary_lines.append((name, B, fam, nsets, rh, cm[3], cm[4], ratio3, ratio4,
                                      em / en_r_mu, tm / t3_r_mu if t3_r_mu else float('inf')))
            print()

    # ---- Section 3: relation algebra / end-to-end toy DLP T101/T211/T1009 B=3 m=3
    print("SECTION 3: EXACT RELATION ROWS AND TOY DLP RECOVERY (B=3, m=3 signed x-orbits)")
    print("Unknowns [lambda_1,lambda_2,lambda_3,alpha]; direct signed 3-sum table.")
    print("cubic y fiber has 1 homogeneous divisor relation (sum of its 3 points = O),")
    print("so it needs one fewer target row (3 instead of 4 for full rank B+1=4).")
    for name in ['T101', 'T211', 'T1009']:
        fx = fx_all[name]
        p, n = fx['p'], fx['n']
        # select deterministic families of B=3
        rng = random.Random(777 + n)
        rand_ks = sorted(rng.sample(range(1, (n - 1) // 2 + 1), 3))
        x_orbits_by_x = sorted((fx['k_to_x'][k], k) for k in range(1, (n - 1) // 2 + 1))
        int_ks = [k for x, k in x_orbits_by_x[:3]]
        xD_sets, _ = xD_sets_of_size(fx, 3, max_sets=2)
        cf = cubic_y_fibers(fx)
        fams = [('random', rand_ks, []), ('interval_0', int_ks, [])]
        if xD_sets:
            fams.append(('x^D fiber', xD_sets[0]['ks'], []))
        if cf:
            ks3 = cf[0]['ks']
            rel = fiber_relation_row(ks3, n)
            fams.append(('cubic y fiber', ks3, [rel] if rel else []))
        print(f"--- {name} (n={n}, alpha={fx['alpha']}) ---")
        for fam, ks, rels in fams:
            # with fiber relations if present
            out1 = dlp_toy(fx, ks, n, m=3, r_hom=rels, alpha_true=fx['alpha'], seed=4242)
            out0 = dlp_toy(fx, ks, n, m=3, r_hom=None, alpha_true=fx['alpha'], seed=4242)
            relstr = str(rels) if rels else 'none'
            print(f"  {fam:<14s} ks={ks} hom={relstr}")
            print(f"    with_hom: solved={out1['solved']} attempts={out1['attempts']} "
                  f"target_rows={out1['target_rows']} rank={out1['rank']} "
                  f"alpha_rec={out1['alpha_rec']} verify={out1['alpha_rec']==fx['alpha']} "
                  f"table_distinct={out1['table_distinct']}")
            print(f"    no_hom:   solved={out0['solved']} attempts={out0['attempts']} "
                  f"target_rows={out0['target_rows']} rank={out0['rank']} "
                  f"alpha_rec={out0['alpha_rec']} verify={out0['alpha_rec']==fx['alpha']}")
            if rels:
                # verify relation against true logs ks
                ok = all(sum(r[i] * ks[i] for i in range(3)) % n == 0 for r in rels)
                print(f"    homogeneous fiber relation verified against true logs: {ok}")
        print()

    # ---- Section 4: sparse natural polynomial vs exact L_S summary
    print("SECTION 4: NATURAL SPLIT-FIBER POLYNOMIAL vs EXACT ON-CURVE L_S")
    print("For a single x^D fiber of size B: natural Q=x^D-s has 2 terms and degree D;")
    print("the on-curve subset has exact L_S of degree B.  If the fiber is only partial")
    print("(off-curve/twist roots present), filtering to on-curve roots generally gives")
    print("a dense L_S; if the fiber is fully split on E (off=0), L_S=Q is still sparse.")
    for name in ['T101', 'T211', 'T1009']:
        fx = fx_all[name]; p = fx['p']
        for B in [3, 4]:
            sets, nc = xD_sets_of_size(fx, B, max_sets=10000)
            if not sets:
                continue
            # show one partial (off>0) if available, else first full; and first full
            partial = next((r for r in sets if r['offcurve'] > 0), None)
            full = next((r for r in sets if r['offcurve'] == 0), None)
            for tag, r0 in [('partial', partial), ('full', full)]:
                if r0 is None:
                    continue
                L = root_poly([fx['k_to_x'][k] for k in r0['ks']], p)
                print(f"  {name} B={B} {tag:7s}: D={r0['D']}, natural deg={r0['D']} terms=2, "
                      f"on-curve roots={r0['oncurve']}, off-curve roots={r0['offcurve']}, "
                      f"exact L_S deg={len(L)-1} terms={trim_terms(L,p)}")
    print()
    print(f"Runtime: {time.time()-t0:.2f} s")
    print("Diagnostic only: known labels/logs used for measurements; no ECDLP claim.")


if __name__ == '__main__':
    main()
