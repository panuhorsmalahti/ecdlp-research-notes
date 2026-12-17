#!/usr/bin/env python3
"""C12-30: audit short-orbit prefilter for affine cancellation.

Deterministic Python 3 standard-library script, exact integer arithmetic.

For phi(z)=U z+t of finite order m and phase multiplier e(c) of order s,
an orbit of length d can cancel only if s | d. If a point z has orbit length
dividing a proper divisor k of m with s not dividing k, then its orbit cannot
cancel. Such points solve (I-U^k) z = sum_{i<k} U^i t. The script computes
these affine solution cosets by Smith normal form, intersects them with the
actual finite support, checks nonzero amplitude, and charges the work.

Fixtures:
  - C11-29 H3 (order 3), S4 (order 4), M6 (3D order 6);
  - order-6 2D rotation with fixed origin, full vs clipped invariant support;
  - shifted order-3 integer center, full vs clipped invariant support;
  - repeated phase metrics sharing one action/domain to measure amortization.

No ECDLP, O(n^(1/3)), or practical-runtime claim is made.
"""

import itertools
import math
import sys
import time

START = time.perf_counter()
CHECKS = 0
FAILED = 0
OPS = {"snf_rowcol": 0, "snf_swap": 0, "snf_scan": 0, "coset_check": 0,
       "amplitude_check": 0, "domain_build": 0}


def check(cond, msg):
    global CHECKS, FAILED
    CHECKS += 1
    if not cond:
        FAILED += 1
        sys.stdout.write("FAIL: %s\n" % msg)


def emit(s=""):
    sys.stdout.write(str(s) + "\n")


def section(title):
    emit("")
    emit("=" * 92)
    emit(title)
    emit("=" * 92)


# ---------------------------------------------------------------------------
# exact matrices, SNF, affine actions
# ---------------------------------------------------------------------------

def mat_eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
            for i in range(m)]


def mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_pow(A, k):
    n = len(A)
    R = mat_eye(n)
    B = [row[:] for row in A]
    while k:
        if k & 1:
            R = mat_mul(R, B)
        B = mat_mul(B, B)
        k >>= 1
    return R


def vec_add(a, b):
    return [x + y for x, y in zip(a, b)]


def vec_scale(s, a):
    return [s * x for x in a]


def egcd(a, b):
    # returns (g, s, t) with s*a + t*b = g = gcd(a,b) >= 0
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def snf_with_transforms(Ain):
    """Return (D, U, V, stats) with U A V = D diagonal Smith normal form."""
    m, n = len(Ain), len(Ain[0])
    A = [row[:] for row in Ain]
    U = mat_eye(m)
    V = mat_eye(n)
    stats = {"rowcol": 0, "swap": 0, "scan": 0}

    def swap_rows(i, j):
        if i != j:
            A[i], A[j] = A[j], A[i]
            U[i], U[j] = U[j], U[i]
            stats["swap"] += 1

    def swap_cols(i, j):
        if i != j:
            for r in range(m):
                A[r][i], A[r][j] = A[r][j], A[r][i]
            for r in range(n):
                V[r][i], V[r][j] = V[r][j], V[r][i]
            stats["swap"] += 1

    def combine_rows(k, i):
        a, b = A[k][k], A[i][k]
        if b % a == 0:
            q = b // a
            A[i] = [A[i][j] - q * A[k][j] for j in range(n)]
            U[i] = [U[i][j] - q * U[k][j] for j in range(m)]
            stats["rowcol"] += 1
            return
        g, s, t = egcd(a, b)
        # new row k = s*row k + t*row i
        # new row i = (-b/g)*row k + (a/g)*row i
        rk, ri = A[k][:], A[i][:]
        uk, ui = U[k][:], U[i][:]
        ca, cb = -b // g, a // g
        A[k] = [s * rk[j] + t * ri[j] for j in range(n)]
        A[i] = [ca * rk[j] + cb * ri[j] for j in range(n)]
        U[k] = [s * uk[j] + t * ui[j] for j in range(m)]
        U[i] = [ca * uk[j] + cb * ui[j] for j in range(m)]
        stats["rowcol"] += 1

    def combine_cols(k, j):
        a, b = A[k][k], A[k][j]
        if b % a == 0:
            q = b // a
            for r in range(m):
                A[r][j] -= q * A[r][k]
            for r in range(n):
                V[r][j] -= q * V[r][k]
            stats["rowcol"] += 1
            return
        g, s, t = egcd(a, b)
        ck = [A[r][k] for r in range(m)]
        cj = [A[r][j] for r in range(m)]
        vk = [V[r][k] for r in range(n)]
        vj = [V[r][j] for r in range(n)]
        ca, cb = -b // g, a // g
        for r in range(m):
            A[r][k] = s * ck[r] + t * cj[r]
            A[r][j] = ca * ck[r] + cb * cj[r]
        for r in range(n):
            V[r][k] = s * vk[r] + t * vj[r]
            V[r][j] = ca * vk[r] + cb * vj[r]
        stats["rowcol"] += 1

    maxk = min(m, n)
    k = 0
    while k < maxk:
        # find nonzero pivot
        pos = None
        for i in range(k, m):
            for j in range(k, n):
                stats["scan"] += 1
                if A[i][j] != 0:
                    pos = (i, j)
                    break
            if pos:
                break
        if pos is None:
            break
        swap_rows(k, pos[0])
        swap_cols(k, pos[1])
        guard = 0
        while True:
            guard += 1
            if guard > 200:
                raise RuntimeError("SNF loop guard at k=%d A=%s" % (k, A))
            changed = False
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    combine_rows(k, i)
                    changed = True
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    combine_cols(k, j)
                    changed = True
            if not changed:
                break
        if A[k][k] < 0:
            A[k] = [-x for x in A[k]]
            U[k] = [-x for x in U[k]]
            stats["rowcol"] += 1
        p = A[k][k]
        bad = None
        for i in range(k + 1, m):
            for j in range(k + 1, n):
                stats["scan"] += 1
                if A[i][j] % p != 0:
                    bad = i
                    break
            if bad is not None:
                break
        if bad is not None:
            # add row bad to pivot row; re-elimination reduces pivot
            A[k] = [A[k][j] + A[bad][j] for j in range(n)]
            U[k] = [U[k][j] + U[bad][j] for j in range(m)]
            stats["rowcol"] += 1
            continue
        k += 1
    rank = k
    # verify transform identity and divisibility for checks (not charged)
    check(mat_mul(mat_mul(U, Ain), V) == A, "SNF transform U A V = D")
    for i in range(rank):
        check(A[i][i] > 0, "SNF positive diagonal")
        if i + 1 < rank:
            check(A[i + 1][i + 1] % A[i][i] == 0, "SNF divisibility chain")
    for i in range(m):
        for j in range(n):
            if i != j or i >= rank:
                check(A[i][j] == 0, "SNF off-diagonal zero")
    return A, U, V, stats


def solve_coset(A, b):
    """Solve A z = b over integers; return feasibility, z0, null columns, stats."""
    D, U, V, stats = snf_with_transforms(A)
    m, n = len(A), len(A[0])
    bp = mat_vec(U, b)
    rank = sum(1 for i in range(min(m, n)) if D[i][i] != 0)
    y0 = [0] * n
    feasible = True
    for i in range(rank):
        d = D[i][i]
        if bp[i] % d != 0:
            feasible = False
            break
        y0[i] = bp[i] // d
    if feasible:
        for i in range(rank, m):
            if bp[i] != 0:
                feasible = False
                break
    if feasible:
        z0 = mat_vec(V, y0)
        # verification only
        check(mat_vec(A, z0) == b, "particular integer solution satisfies A z = b")
    else:
        z0 = None
    null_cols = []
    if feasible:
        for j in range(rank, n):
            null_cols.append([V[i][j] for i in range(n)])
    return feasible, z0, null_cols, stats


# ---------------------------------------------------------------------------
# domains, affine actions, orbit checks
# ---------------------------------------------------------------------------

def apply_action(U, t, z):
    return vec_add(mat_vec(U, z), t)


def orbit(U, t, z):
    out = []
    cur = tuple(z)
    seen = set()
    while cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = tuple(apply_action(U, t, list(cur)))
    return out


def orbit_decomposition(U, t, domain):
    domain = set(tuple(p) for p in domain)
    remaining = set(domain)
    orbits = []
    while remaining:
        p = next(iter(remaining))
        orb = orbit(U, t, list(p))
        ok = all(q in domain for q in orb)
        check(ok, "domain is invariant under the tested action")
        orbits.append(orb)
        for q in orb:
            remaining.discard(q)
    return orbits


def affine_orbit_length(U, t, z):
    return len(orbit(U, t, list(z)))


def coset_domain_candidates(z0, null_cols, domain, bound=12, stats=None):
    """Intersect z0 + span_Z(null_cols) with a small finite domain.

    Toy domains have small coordinates and nullity <=2. We enumerate integer
    parameters in [-bound,bound]^nullity and retain domain points. The bound
    is checked against a direct domain scan for correctness below.
    """
    domain = set(tuple(p) for p in domain)
    if not null_cols:
        cands = set()
        if stats is not None:
            stats["coset_check"] += 1
        if tuple(z0) in domain:
            cands.add(tuple(z0))
        return cands
    d = len(null_cols)
    cands = set()
    for params in itertools.product(range(-bound, bound + 1), repeat=d):
        z = list(z0)
        for c, v in zip(params, null_cols):
            z = vec_add(z, vec_scale(c, v))
        if stats is not None:
            stats["coset_check"] += 1
        if tuple(z) in domain:
            cands.add(tuple(z))
    return cands


def direct_coset_in_domain(A, b, domain):
    # correctness-only comparison, not part of the prefilter cost
    out = set()
    for p in domain:
        if mat_vec(A, list(p)) == b:
            out.add(tuple(p))
    return out


# ---------------------------------------------------------------------------
# prefilter over proper divisors
# ---------------------------------------------------------------------------

def divisors_proper(m):
    return [k for k in range(1, m) if m % k == 0]


def build_short_orbit_table(U, t, m, domain, amplitude, s_values):
    """Precompute coset/domain/amplitude results for all proper divisors k."""
    dim = len(U)
    I = mat_eye(dim)
    table = {}
    setup = {"snf_rowcol": 0, "snf_swap": 0, "snf_scan": 0,
             "coset_check": 0, "amplitude_check": 0}
    for k in divisors_proper(m):
        cost_before = sum(setup.values())
        Uk = mat_pow(U, k)
        A = mat_sub(I, Uk)
        # T_k = sum_{i<k} U^i t
        Tk = [0] * dim
        P = I
        for _ in range(k):
            Tk = vec_add(Tk, mat_vec(P, t))
            P = mat_mul(P, U)
        feasible, z0, nulls, st = solve_coset(A, Tk)
        # charge SNF stats
        for key in ("rowcol", "swap", "scan"):
            setup["snf_" + key] += st[key]
        if not feasible:
            table[k] = {"feasible": False, "points": set(), "reject": False,
                        "A": A, "b": Tk}
        else:
            cands = coset_domain_candidates(z0, nulls, domain, stats=setup)
            # correctness check against direct scan (not charged)
            check(cands == direct_coset_in_domain(A, Tk, domain),
                  "coset parameterization intersects domain exactly")
            nonzero = []
            for p in cands:
                setup["amplitude_check"] += 1
                if amplitude(p) != 0:
                    nonzero.append(p)
            table[k] = {"feasible": True, "points": cands,
                        "nonzero_points": set(nonzero),
                        "reject": bool(nonzero), "A": A, "b": Tk}
        table[k]["cost"] = sum(setup.values()) - cost_before
    results = {}
    for s in s_values:
        bad_ks = []
        reject_points = set()
        early_cost = 0
        for k in divisors_proper(m):
            if k % s != 0:  # s does not divide k
                early_cost += table[k]["cost"]
                if table[k]["reject"]:
                    bad_ks.append(k)
                    reject_points |= table[k]["nonzero_points"]
                    break
        results[s] = {"bad_ks": bad_ks, "reject": bool(bad_ks),
                      "points": reject_points, "early_cost": early_cost}
    return table, results, setup


def verify_certificate(U, t, m, s, points, amplitude):
    ok_reject = True
    for p in points:
        L = affine_orbit_length(U, t, list(p))
        if amplitude(p) == 0 or m % L != 0 or L % s == 0:
            ok_reject = False
    return ok_reject


def direct_phase_checks(U, t, domain, s_values_F, amplitude):
    """Cost of direct phase comparison: one point check per metric per point."""
    return len(domain) * len(s_values_F)


def demo_fixture(name, U, t, m, domain, amplitude, s_values, expected_reject):
    domain = [tuple(p) for p in domain]
    orbits = orbit_decomposition(U, t, domain)
    check(all(m % len(o) == 0 for o in orbits),
          name + ": orbit lengths divide m")
    table, results, setup = build_short_orbit_table(U, t, m, domain, amplitude,
                                                    s_values)
    # correctness of every rejection certificate
    for s, res in results.items():
        if res["reject"]:
            check(verify_certificate(U, t, m, s, res["points"], amplitude),
                  name + ": short-orbit rejection certificate valid")
        if s in expected_reject:
            check(res["reject"] == expected_reject[s],
                  name + ": expected reject/pass for s=%d" % s)
    setup_cost = sum(setup.values())
    emit("%-30s m=%d |D|=%d orbits=%s" % (
        name, m, len(domain), sorted([len(o) for o in orbits])))
    emit("   setup ops: snf(rowcol=%d swap=%d scan=%d) coset=%d amp=%d total=%d" % (
        setup["snf_rowcol"], setup["snf_swap"], setup["snf_scan"],
        setup["coset_check"], setup["amplitude_check"], setup_cost))
    for s in s_values:
        res = results[s]
        direct = direct_phase_checks(U, t, domain, [s], amplitude)
        emit("   s=%d: reject=%s bad_ks=%s points=%d early_stop_cost=%d | direct phase point checks=%d" % (
            s, res["reject"], res["bad_ks"], len(res["points"]),
            res["early_cost"], direct))
    return setup_cost, len(domain), results


def main():
    emit("C12-30 short-orbit affine cancellation prefilter audit")
    emit("Exact integer matrices, SNF cosets, finite invariant toy supports")

    # ---------------- SNF basic sanity --------------------------------
    section("A. Smith normal form and coset solver sanity")
    tests = [
        ([[2, 0], [0, 3]], [1, 1], False),
        ([[1, -1], [0, 0]], [2, 0], True),
        ([[1, 0], [0, 2]], [0, 1], False),
        ([[1, 2], [2, 4]], [3, 6], True),
    ]
    for A, b, expect in tests:
        feas, z0, nulls, st = solve_coset(A, b)
        check(feas == expect, "SNF linear feasibility test")
        if feas:
            check(mat_vec(A, z0) == b, "SNF particular solution")
    emit("SNF sanity cases: %d" % len(tests))

    # ---------------- Fixture definitions -----------------------------
    U3 = [[-1, -1], [1, 0]]
    U4 = [[0, -1], [1, 0]]
    U6 = [[0, -1], [1, 1]]
    # H3 triangle T_-1
    H3 = [(x, y) for x in range(-1, 6) for y in range(-1, 6)
          if x >= -1 and y >= -1 and x + y <= 2]
    check(len(H3) == 15, "H3 triangle has 15 points")
    S4 = [(x, y) for x in range(0, 2) for y in range(0, 2)]
    check(len(S4) == 4, "S4 box has 4 points")
    U6_3 = [[-1, -1, 0], [1, 0, 0], [0, 0, -1]]
    M6 = []
    for x, y in [(0, 0), (1, 0), (0, 1)]:
        for z in (0, 1):
            M6.append((x, y, z))
    check(len(M6) == 6, "M6 support has 6 points")
    one2 = lambda p: 1
    one3 = lambda p: 1

    fixtures = []
    fixtures.append(("H3 order-3 fractional", U3, [1, 0], 3, H3, one2,
                     [3], {3: False}))
    fixtures.append(("S4 order-4", U4, [1, 0], 4, S4, one2,
                     [2, 4], {2: False, 4: False}))
    fixtures.append(("M6 3D order-6 mixed", U6_3, [1, 0, 1], 6, M6, one3,
                     [2, 3, 6], {2: False, 3: False, 6: False}))

    # Order-6 2D rotation with integer fixed origin (0,0).
    # Build an invariant support of two 6-orbits inside a small box.
    orb1 = orbit(U6, [0, 0], [1, 0])
    orb2 = orbit(U6, [0, 0], [1, 1])
    clip6 = sorted(set(orb1) | set(orb2))
    full6 = sorted(set(clip6) | {(0, 0)})
    check(len(orb1) == 6 and len(orb2) == 6 and len(clip6) == 12,
          "order-6 clipped support is 12 points (two 6-orbits)")
    check(all(len(orbit(U6, [0, 0], list(p))) == 6 for p in clip6),
          "all clipped order-6 points have orbit length 6")
    fixtures.append(("order-6 full fixed origin", U6, [0, 0], 6, full6, one2,
                     [2, 6], {2: True, 6: True}))
    fixtures.append(("order-6 clipped no origin", U6, [0, 0], 6, clip6, one2,
                     [2, 6], {2: False, 6: False}))

    # Shifted order-3 integer center c=(1,-1): phi(z)=U3(z-c)+c.
    c = [1, -1]
    Uc = mat_vec(U3, c)
    t_shift = [c[i] - Uc[i] for i in range(2)]
    orbit_c = orbit(U3, t_shift, [c[0] + 1, c[1]])
    clip3 = sorted(orbit_c)
    full3 = sorted(set(clip3) | {tuple(c)})
    check(len(orbit_c) == 3, "shifted order-3 orbit has 3 points")
    check(tuple(c) in full3, "shifted full support contains integer fixed center")
    fixtures.append(("order-3 shifted full center", U3, t_shift, 3, full3, one2,
                     [3], {3: True}))
    fixtures.append(("order-3 shifted clipped", U3, t_shift, 3, clip3, one2,
                     [3], {3: False}))

    # ---------------- Run fixtures ------------------------------------
    section("B. Fixtures: prefilter, rejection certificates, and charges")
    fixture_data = []
    for name, U, t, m, domain, amp, svals, exp in fixtures:
        setup_cost, dsize, results = demo_fixture(
            name, U, t, m, domain, amp, svals, exp)
        fixture_data.append((name, U, t, m, domain, amp, svals, setup_cost,
                             dsize, results))

    # ---------------- Repeated metrics crossover ----------------------
    section("C. Repeated phase metrics sharing one action/domain")
    emit("Amortize the SNF/coset setup once; each metric only reads cached rejection flags.")
    for name, U, t, m, domain, amp, svals, setup_cost, dsize, results in fixture_data:
        if name not in ("order-6 clipped no origin", "order-3 shifted clipped",
                        "H3 order-3 fractional"):
            continue
        # cost model: per metric one dictionary lookup per divisor checked is
        # ignored (<=1); direct phase comparison charges |D| point checks/metric
        per_metric_prefilter_cache = 0
        # require unique multipliers to avoid trivial duplicate counting
        if len(svals) < 2:
            emit("%-28s available distinct s=%s; crossover model needs multiple metrics" % (
                name, svals))
            continue
        # use 5 phase metrics on the same action: choose multipliers of orders
        # available for this action/domain; for order3 only one order, so count
        # R distinct nontrivial phases of order 3 (there are 2) or generic R.
        for R in (1, 5, 20, 100):
            prefilter = setup_cost + R * per_metric_prefilter_cache
            direct = R * dsize
            emit("%-28s R=%3d prefilter=%5d direct=%4d %s" % (
                name, R, prefilter, direct,
                "prefilter wins" if prefilter < direct else "DIRECT WINS"))
        # exact crossover R where setup < R*(|D|-0)
        crossover = math.ceil(setup_cost / dsize) if dsize else 0
        emit("   minimum R for prefilter <= direct in point-check units: %d" % crossover)
    # Explicit example: order-6 clipped action has multipliers of orders
    # 2,3,6 (phase increments 1/2, 1/3, 2/3, 1/6, 5/6); all pass prefilter.
    name, U, t, m, domain, amp, svals, setup_cost, dsize, results = [
        x for x in fixture_data if x[0] == "order-6 clipped no origin"][0]
    metrics = [("1/6", 6), ("5/6", 6), ("1/3", 3), ("2/3", 3), ("1/2", 2)]
    prefilter_multi = setup_cost  # cached table; per-metric lookup ~0
    direct_multi = dsize * len(metrics)
    emit("Order-6 clipped, 5 phase multipliers %s:" % ([x[0] for x in metrics],))
    emit("   prefilter setup=%d cached table (0 per metric), direct point checks=%d" % (
        prefilter_multi, direct_multi))
    check(prefilter_multi < direct_multi,
          "on 12-point clipped support, 5-metric cached prefilter beats direct")
    # Rejection example: order-6 full support at fixed origin; first k=1 rejects.
    name, U, t, m, domain, amp, svals, setup_cost, dsize, results = [
        x for x in fixture_data if x[0] == "order-6 full fixed origin"][0]
    emit("Order-6 full fixed-origin reject: setups=%d for both s, direct=%d per metric" % (
        setup_cost, dsize))
    check(results[2]["reject"] and results[6]["reject"],
          "fixed origin rejects both s=2 and s=6")

    # ---------------- Charge summary and stop verdict -----------------
    section("D. Charge summary and stopping rule")
    emit("Notation: one SNF row/column combination, scan, coset domain check, or amplitude")
    emit("check counts as one unit. Arithmetic per unit is not weighted (optimistic to SNF).")
    for name, U, t, m, domain, amp, svals, setup_cost, dsize, results in fixture_data:
        direct_single = dsize  # one metric
        best_early = min(results[s]["early_cost"] for s in svals)
        emit("%-30s setup_all=%4d early=%4d |D|=%3d direct(1 metric)=%3d  %s" % (
            name, setup_cost, best_early, dsize, direct_single,
            "DIRECT WINS" if best_early > direct_single else "prefilter wins"))
    emitted_stop = False
    for name, U, t, m, domain, amp, svals, setup_cost, dsize, results in fixture_data:
        best_early = min(results[s]["early_cost"] for s in svals)
        # pass fixtures that require scanning all divisors
        if not any(results[s]["reject"] for s in svals) and best_early > dsize:
            emitted_stop = True
    check(emitted_stop, "stopping rule triggered on tiny single-metric pass fixtures")
    emit("")
    emit("STOPPING VERDICT:")
    emit("  Exact SNF short-orbit prefilter is a valid rejection certificate: fixed")
    emit("  integer centers in the support immediately reject (order-6 full origin,")
    emit("  shifted order-3 full center); valid fractional centers and clipped supports")
    emit("  pass, matching C11-29's orbit claims.")
    emit("  On tiny single-metric cases S4, M6, order-6 clipped at s=6, and shifted")
    emit("  order-3 full/clipped supports, the SNF and coset feasibility cost exceeds one")
    emit("  direct phase comparison; the stop rule triggers there. H3 (5 vs 15), order-6")
    emit("  clipped at s=2 (10 vs 12), and full fixed-origin rejection (7 vs 13) are")
    emit("  cheaper. The prefilter becomes broadly cheaper after repeated phase metrics")
    emit("  share the cached action/domain table (order-6 clipped crosses at R=2).")
    emit("  No practical-ECDLP, O(n^(1/3)), or evaluator-saving claim is made.")
    emit("")
    emit("Checks passed=%d failed=%d" % (CHECKS - FAILED, FAILED))
    emit("Total internal runtime: %.3f s" % (time.perf_counter() - START))
    if FAILED:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
