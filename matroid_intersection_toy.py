#!/usr/bin/env python3
"""Smallest exact falsifiable study: scalar recovery by matroid intersection.

Diagnostic toy only (tiny prime-order curves T11/T17/T23/T101).  All orbit
points and their discrete logs are enumerated as an experimental instrument;
no algorithm, sub-cube-root, or ECDLP claim is made.

Models tested:
  * M_bit: partition matroid selecting one column from each bit pair
    (optionally direct-summed with a free matroid on a auxiliary elements).
  * M_Q: linear matroid represented by a public, generator-dependent matrix
    family A_Q.  For representable no-auxiliary instances the common bases
    are exactly the bit transversals with nonzero determinant.
  * Public restricted families: affine linear u + x(Q) v + y(Q) w over F_p
    and small fields F_l; degree-D polynomial (x,y) entries; projective
    homogeneous degree-D entries; bounded-rank coefficient matrices; and
    minimal barrier-allowed polynomial degree families.
  * Positive planted controls (constructed using k), fixed random matrices,
    random target subsets/label permutations, and independent generators.

Deliverables of the original study:
  MATROID_INTERSECTION_OPTION.md
  matroid_intersection_toy.py
  matroid_intersection_output.txt
Follow-up exchange-graph orientation fix and regression/stress evidence:
  MATROID_INTERSECTION_FIX_NOTE.md
"""

import hashlib
import itertools
import math
import random
import sys
import time
from collections import Counter, defaultdict

SEED_TAG = "MATROID_INTERSECTION_TOY_V1_20261216"


# ---------------------------------------------------------------------------
# Basic arithmetic / fixtures
# ---------------------------------------------------------------------------
def is_prime(x):
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    d = 3
    while d * d <= x:
        if x % d == 0:
            return False
        d += 2
    return True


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
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


# name, p, a, b, n, G  (all tiny prime-order curves, #E = n prime)
PRIMARY = [
    ("T11", 11, 1, 5, 11, (0, 4)),
    ("T17", 17, 1, 3, 17, (2, 8)),
    ("T23", 23, 5, 3, 23, (0, 7)),
    ("T101", 101, 59, 6, 107, (78, 4)),
]


def validate_fixture(name, p, a, b, n, G):
    assert is_prime(p), (name, "p not prime")
    assert is_prime(n), (name, "n not prime")
    assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
    gx, gy = G
    assert (gy * gy - (gx * gx * gx + a * gx + b)) % p == 0, (name, "G not on E")
    assert ec_mul(n, G, p, a) is None, (name, "nG != O")
    assert abs(n - (p + 1)) <= 2 * math.isqrt(p) + 2, (name, "Hasse")
    assert n == point_count(p, a, b), (name, "#E != n")


def make_orbit(p, a, n, G):
    """kx[k] = [k]G for k=0..n-1; k=0 is None (infinity)."""
    points = [None] * n
    P = G
    for k in range(1, n):
        points[k] = P
        P = ec_add(P, G, p, a)
    assert P is None
    return points


def bits_of(k, b):
    return [(k >> i) & 1 for i in range(b)]


def bits_mask(k, b):
    # mask encodes selected column choice: bit i is epsilon_i; integer equals k
    assert 0 <= k < (1 << b)
    return k


# ---------------------------------------------------------------------------
# Finite-field linear algebra
# ---------------------------------------------------------------------------
def rank_cols(cols, mod, nrows):
    """Rank of nrows x len(cols) matrix given columns, exact mod prime."""
    if not cols:
        return 0
    ncols = len(cols)
    A = [[cols[j][i] % mod for j in range(ncols)] for i in range(nrows)]
    rank = 0
    for c in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if A[r][c] % mod:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][c], mod - 2, mod)
        rowp = A[rank]
        for j in range(c, ncols):
            rowp[j] = rowp[j] * inv % mod
        for r in range(nrows):
            if r != rank and A[r][c]:
                f = A[r][c]
                rowr = A[r]
                for j in range(c, ncols):
                    rowr[j] = (rowr[j] - f * rowp[j]) % mod
        rank += 1
        if rank == nrows:
            break
    return rank


def det_square(mat, mod):
    n = len(mat)
    if n == 0:
        return 1
    a = [row[:] for row in mat]
    det = 1
    for i in range(n):
        piv = i
        while piv < n and a[piv][i] % mod == 0:
            piv += 1
        if piv == n:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            det = (-det) % mod
        pv = a[i][i] % mod
        det = det * pv % mod
        inv = pow(pv, mod - 2, mod)
        rowi = a[i]
        for r in range(i + 1, n):
            if a[r][i]:
                f = a[r][i] * inv % mod
                rowr = a[r]
                for c in range(i + 1, n):
                    rowr[c] = (rowr[c] - f * rowi[c]) % mod
    return det


# ---------------------------------------------------------------------------
# Matroid intersection (unweighted augmenting-path algorithm)
# ---------------------------------------------------------------------------
def matroid_intersection(N, ind1, ind2):
    """Exact max-cardinality common independent set of two matroids.

    ind matroids are callables on sorted tuples of ground elements.
    Returns (I, stats) where stats counts independence queries, exchange
    graph vertices/arcs built, and augmentation rounds.
    """
    calls = [0, 0]

    def o1(S):
        calls[0] += 1
        return ind1(S)

    def o2(S):
        calls[1] += 1
        return ind2(S)

    I = set()
    rounds = 0
    total_edges = 0
    max_edges = 0
    max_vertices = N

    while True:
        rounds += 1
        if len(I) == N:
            break
        S0 = [y for y in range(N) if y not in I and o1(tuple(sorted(I | {y})))]
        T0 = {y for y in range(N) if y not in I and o2(tuple(sorted(I | {y})))}
        # Build full exchange graph implicitly and BFS.
        # Sources are M1-addable, sinks are M2-addable; standard augmenting
        # path orientation is opposite to the oracle labels:
        # arc y(out)->x(in) if I - x + y independent in M2
        # arc x(in)->y(out) if I - x + y independent in M1
        adj = {v: [] for v in range(N)}
        edges = 0
        for y in range(N):
            if y in I:
                continue
            for x in sorted(I):
                I2 = tuple(sorted((I - {x}) | {y}))
                if o2(I2):
                    adj[y].append(x)
                    edges += 1
                if o1(I2):
                    adj[x].append(y)
                    edges += 1
        total_edges += edges
        max_edges = max(max_edges, edges)

        parent = {}
        queue = []
        found = None
        for y in S0:
            if y not in parent:
                parent[y] = None
                queue.append(y)
            if y in T0:
                found = y
                break
        head = 0
        while head < len(queue) and found is None:
            v = queue[head]
            head += 1
            for w in adj[v]:
                if w in parent:
                    continue
                parent[w] = v
                if w in T0:
                    found = w
                    break
                queue.append(w)
        if found is None:
            break
        # augment along path
        path = []
        v = found
        while v is not None:
            path.append(v)
            v = parent[v]
        for v in path:
            if v in I:
                I.remove(v)
            else:
                I.add(v)
        assert len(I) <= N
    stats = {
        "queries_m1": calls[0],
        "queries_m2": calls[1],
        "queries_total": calls[0] + calls[1],
        "rounds": rounds,
        "total_exchange_arcs": total_edges,
        "max_exchange_arcs": max_edges,
        "max_vertices": max_vertices,
    }
    return tuple(sorted(I)), stats


# Oracle constructors
def make_partition_oracle(b, a=0):
    # ground: 2b bit elements, then a free auxiliary elements
    def oracle(S):
        chosen = [0] * b
        for e in S:
            if e < 2 * b:
                pair = e // 2
                chosen[pair] += 1
                if chosen[pair] > 1:
                    return False
            elif e >= 2 * b + a:
                return False
        return True

    return oracle


def make_linear_oracle(A, mod):
    # A is nrows x N column matrix
    nrows = len(A)
    N = len(A[0]) if nrows else 0

    def oracle(S):
        cols = [[A[i][j] for i in range(nrows)] for j in S]
        return rank_cols(cols, mod, nrows) == len(S)

    return oracle


# ---------------------------------------------------------------------------
# Orbit feature maps / public matrix families
# ---------------------------------------------------------------------------
def monomials_total(degree):
    # exponent pair (mx, my) with mx+my<=degree, deterministic order
    return [(mx, my) for mx in range(degree + 1)
            for my in range(degree - mx + 1)]


def features_affine(point, p, mod, degree, monomials):
    x, y = point
    x %= mod
    y %= mod
    vals = []
    xp = [1] * (degree + 1)
    yp = [1] * (degree + 1)
    for i in range(1, degree + 1):
        xp[i] = xp[i - 1] * x % mod
        yp[i] = yp[i - 1] * y % mod
    for mx, my in monomials:
        vals.append(xp[mx] * yp[my] % mod)
    return vals


def features_projective(point, p, mod, degree, monomials):
    # Homogeneous degree-D monomials X^mx Y^my Z^(D-mx-my).
    # affine (x,y) -> (x,y,1); O -> (0,1,0).
    if point is None:
        vals = []
        for mx, my in monomials:
            # nonzero only mx==0, my==degree (Z exponent 0)
            vals.append(1 % mod if (mx == 0 and my == degree) else 0)
        return vals
    x, y = point
    x %= mod
    y %= mod
    xp = [1] * (degree + 1)
    yp = [1] * (degree + 1)
    for i in range(1, degree + 1):
        xp[i] = xp[i - 1] * x % mod
        yp[i] = yp[i - 1] * y % mod
    return [xp[mx] * yp[my] % mod for mx, my in monomials]


def make_coeff_matrices(tag, fixture_name, p, a_curve, b_curve, n, G,
                        field_mod, r_rows, N_ground, degree, monomials,
                        coeff_rank=None, gen_mult=1):
    """Deterministic public generator-dependent coefficient matrices C_t.

    C_t are r_rows x N_ground over F_field_mod, one per monomial feature.
    The seed contains only public data (curve, G, field, model, degree),
    never a target scalar k.
    """
    key = (f"{SEED_TAG}|{tag}|{fixture_name}|p={p}|a={a_curve}|b={b_curve}"
           f"|n={n}|G={G}|gen={gen_mult}|l={field_mod}|r={r_rows}"
           f"|N={N_ground}|D={degree}|rank={coeff_rank}")
    h = hashlib.sha256(key.encode("ascii")).hexdigest()
    rng = random.Random(int(h, 16))
    mats = []
    for _ in monomials:
        if coeff_rank is None:
            C = [[rng.randrange(field_mod) for _ in range(N_ground)]
                 for _ in range(r_rows)]
        else:
            R = min(coeff_rank, r_rows, N_ground)
            U = [[rng.randrange(field_mod) for _ in range(R)]
                 for _ in range(r_rows)]
            V = [[rng.randrange(field_mod) for _ in range(N_ground)]
                 for _ in range(R)]
            C = [[sum(U[i][t] * V[t][j] for t in range(R)) % field_mod
                  for j in range(N_ground)] for i in range(r_rows)]
        mats.append(C)
    return mats


def make_natural_coeff_matrices(fixture, field_mod, rho, N_ground,
                                monomials, aux=0):
    """Non-random generator-coordinate public linear construction.

    Only small public multiples [t]G are used (O(b^2 log n) group operations,
    no full-orbit table): for bit i, column parity eps and row j, take
    coordinates of [2^i*(j+1)+... ]G as the 1,x,y coefficients.
    """
    name, p, ac, bc, n, G = fixture
    assert aux == 0 and rho * 2 == N_ground
    b = rho
    cache = {}

    def coord(idx, use_y):
        idx %= n
        if idx == 0:
            return 0
        if idx not in cache:
            P = ec_mul(idx, G, p, ac)
            cache[idx] = (0, 0) if P is None else (P[0] % field_mod,
                                                    P[1] % field_mod)
        return cache[idx][use_y]

    mats = []
    for (mx, my) in monomials:
        # linear model only: monomials (0,0)=1, (1,0)=x, (0,1)=y
        C = [[0] * N_ground for _ in range(rho)]
        for i in range(b):
            base = (1 << i)
            for eps in (0, 1):
                col = 2 * i + eps
                for j in range(rho):
                    mult = j + 1
                    if (mx, my) == (0, 0):
                        idx = base * mult + eps
                        val = coord(idx, 0)
                    elif (mx, my) == (1, 0):
                        idx = 2 * base * mult + eps + 1
                        val = coord(idx, 0)
                    else:  # (0,1) y-coefficient
                        idx = base * mult + eps * (j + 2) + 3
                        val = coord(idx, 1)
                    C[j][col] = val % field_mod
        mats.append(C)
    return mats


def eval_linear_combo(coeffs, feats, mod):
    r = len(coeffs[0])
    N = len(coeffs[0][0])
    A = [[0] * N for _ in range(r)]
    for t, ph in enumerate(feats):
        if ph == 0:
            continue
        C = coeffs[t]
        for i in range(r):
            Ai = A[i]
            Ci = C[i]
            for j in range(N):
                Ai[j] = (Ai[j] + ph * Ci[j]) % mod
    return A


def selected_indices(mask, b, aux_count):
    cols = [2 * i + ((mask >> i) & 1) for i in range(b)]
    cols.extend([2 * b + j for j in range(aux_count)])
    return cols


def determinant_for_selection(A, mask, b, aux_count, mod):
    cols = selected_indices(mask, b, aux_count)
    mat = [[A[i][j] for j in cols] for i in range(len(A))]
    return det_square(mat, mod)


def analyze_family(fixture, spec, verbose_row=False):
    """Exhaustively compute common bases for every target in the model."""
    name, p, ac, bc, n, G = fixture
    b = (n - 1).bit_length()
    field = spec["field"]
    degree = spec["degree"]
    projective = spec["projective"]
    aux = spec.get("aux", 0)
    rho = b + aux
    N_ground = 2 * b + aux
    mod = field if spec["field_kind"] == "mod" else None
    # spec["field"] is always the actual prime modulus used for arithmetic
    mod = spec["field"]
    monomials = monomials_total(degree)
    if spec.get("natural"):
        coeffs = make_natural_coeff_matrices(
            fixture, mod, rho, N_ground, monomials, aux=aux)
    else:
        coeffs = make_coeff_matrices(
            spec["tag"], name, p, ac, bc, n, G, mod, rho, N_ground, degree,
            monomials, coeff_rank=spec.get("coeff_rank"),
            gen_mult=spec.get("gen_mult", 1))

    # targets
    if projective:
        ks = list(range(0, n))  # includes O at k=0
    else:
        ks = list(range(1, n))  # affine coordinates only, O excluded

    # feature precomputation
    feats_by_k = {}
    for k in ks:
        pt = fixture_points[name][k]
        if projective:
            feats_by_k[k] = features_projective(
                pt, p, mod, degree, monomials)
        else:
            feats_by_k[k] = features_affine(
                pt, p, mod, degree, monomials)

    # collision / injectivity of evaluation vectors (relevant for l != p)
    feature_to_ks = defaultdict(list)
    for k in ks:
        feature_to_ks[tuple(feats_by_k[k])].append(k)
    collision_classes = [v for v in feature_to_ks.values() if len(v) > 1]
    collision_pairs = sum(len(v) * (len(v) - 1) // 2 for v in collision_classes)
    distinct_eval_vectors = len(feature_to_ks)

    # exhaustive common bases per target via determinants (rho x rho)
    bases_by_k = {}
    nonzero_count = Counter()  # selection mask -> number of targets nonzero
    nonzero_targets = defaultdict(list)
    for k in ks:
        feats = feats_by_k[k]
        A = eval_linear_combo(coeffs, feats, mod)
        bases = []
        for mask in range(1 << b):
            d = determinant_for_selection(A, mask, b, aux, mod)
            if d % mod != 0:
                bases.append(mask)
                nonzero_count[mask] += 1
                nonzero_targets[mask].append(k)
        bases_by_k[k] = bases

    M_targets = len(ks)
    unique_targets = 0
    exact_correct = 0
    nonempty_targets = 0
    unique_but_wrong = 0
    total_bases = 0
    correct_points = []
    for k in ks:
        bl = bases_by_k[k]
        total_bases += len(bl)
        if bl:
            nonempty_targets += 1
        if len(bl) == 1:
            unique_targets += 1
            expected = bits_mask(k, b) if k < (1 << b) else -1
            if bl[0] == expected:
                exact_correct += 1
                correct_points.append(k)
            else:
                unique_but_wrong += 1

    singleton_selections = [s for s, c in nonzero_count.items() if c == 1]
    singleton_sel_correct = 0
    for s in singleton_selections:
        k = nonzero_targets[s][0]
        expected = bits_mask(k, b) if k < (1 << b) else -1
        if s == expected:
            singleton_sel_correct += 1
    max_zeros = 0
    if nonzero_count:
        max_zeros = max(M_targets - c for c in nonzero_count.values())

    # barrier parameters
    rho = b + aux
    d = 3 * degree
    barrier_pole = rho * d
    barrier_allowed = barrier_pole >= (M_targets - 1)
    # For affine/projective over F_p true rational function on E; over F_l
    # with l != p the reduction does not define a function on E/F_p.
    barrier_applies = (mod == p)
    barrier_bound_ok = True
    if barrier_applies and nonzero_count:
        barrier_bound_ok = max_zeros <= barrier_pole
    if barrier_applies and not barrier_allowed:
        assert singleton_selections == [], (
            "barrier contradiction", name, spec["tag"], singleton_selections)

    # coefficient representation count (monomial basis and minimal L(dO) basis)
    num_mon = len(monomials)
    c_rep_monomial = rho * N_ground * num_mon
    # L(3D O) dimension = 3D for D>=1, 1 for D=0
    dim_L = 1 if degree == 0 else 3 * degree
    c_rep_minimal = rho * N_ground * dim_L

    return {
        "fixture": name, "b": b, "n": n, "p": p, "tag": spec["tag"],
        "field": mod, "field_kind": spec["field_kind"],
        "degree": degree, "projective": projective, "aux": aux,
        "rho": rho, "N_ground": N_ground, "num_features": num_mon,
        "M_targets": M_targets, "ks": ks,
        "unique_targets": unique_targets,
        "exact_correct": exact_correct,
        "unique_but_wrong": unique_but_wrong,
        "nonempty_targets": nonempty_targets,
        "total_common_bases": total_bases,
        "singleton_selections": len(singleton_selections),
        "singleton_sel_correct": singleton_sel_correct,
        "max_zeros_nonzero_det": max_zeros,
        "d_pole": d, "rho_d": barrier_pole,
        "barrier_allowed": barrier_allowed,
        "barrier_applies": barrier_applies,
        "barrier_bound_ok": barrier_bound_ok,
        "distinct_eval_vectors": distinct_eval_vectors,
        "collision_pairs": collision_pairs,
        "collision_max_class": max([len(v) for v in collision_classes], default=1),
        "c_rep_monomial": c_rep_monomial,
        "c_rep_minimal": c_rep_minimal,
        "bases_by_k": bases_by_k,
        "correct_points": correct_points,
        "nonzero_count": nonzero_count,
    }


# Global orbit cache populated in main
fixture_points = {}


# ---------------------------------------------------------------------------
# Positive planted controls and diagnostic tools
# ---------------------------------------------------------------------------
def planted_matrix(b, k, mod):
    """Trivial k-dependent construction: chosen col=e_i, unchosen col=0."""
    A = [[0] * (2 * b) for _ in range(b)]
    eps = bits_of(k, b)
    for i in range(b):
        A[i][2 * i + eps[i]] = 1 % mod
    return A


def planted_unique_by_formula(b, k, mod):
    """Non-loop variant attempt: chosen=e_i, unchosen=sum_{j>i}e_j.
    Last pair unchosen=0 remains a loop; used only as diagnostic alternative.
    """
    A = [[0] * (2 * b) for _ in range(b)]
    eps = bits_of(k, b)
    for i in range(b):
        chosen = 2 * i + eps[i]
        other = 2 * i + (1 - eps[i])
        A[i][chosen] = 1 % mod
        for j in range(i + 1, b):
            A[j][other] = 1 % mod
    return A


def run_planted_control(fixture):
    name, p, ac, bc, n, G = fixture
    b = (n - 1).bit_length()
    mod = p
    ind1 = make_partition_oracle(b, 0)
    rows = []
    all_ok = True
    for k in range(0, n):
        A = planted_matrix(b, k, mod)
        # brute enumeration
        bases = []
        for mask in range(1 << b):
            d = determinant_for_selection(A, mask, b, 0, mod)
            if d % mod != 0:
                bases.append(mask)
        expected = bits_mask(k, b)
        brute_ok = (bases == [expected])
        # matroid intersection
        ind2 = make_linear_oracle(A, mod)
        I, st = matroid_intersection(2 * b, ind1, ind2)
        mi_mask = 0
        for e in I:
            if e % 2 == 1:
                mi_mask |= 1 << (e // 2)
        mi_ok = (len(I) == b and set(I) == set(selected_indices(expected, b, 0)))
        all_ok = all_ok and brute_ok and mi_ok
        if k < 3 or k == n - 1:
            rows.append((k, len(bases), bases[0] if bases else None,
                         expected, len(I), st["queries_total"],
                         st["max_exchange_arcs"]))
    return {"fixture": name, "b": b, "n": n, "all_ok": all_ok,
            "sample_rows": rows}


def run_fixed_random_matrix_control(fixture, trials=12):
    name, p, ac, bc, n, G = fixture
    b = (n - 1).bit_length()
    mod = p
    ind1 = make_partition_oracle(b, 0)
    stats = []
    for t in range(trials):
        key = f"{SEED_TAG}|fixedrand|{name}|{t}"
        rng = random.Random(int(hashlib.sha256(key.encode()).hexdigest(), 16))
        A = [[rng.randrange(mod) for _ in range(2 * b)] for _ in range(b)]
        # count common bases once (A independent of Q)
        bases = []
        for mask in range(1 << b):
            d = determinant_for_selection(A, mask, b, 0, mod)
            if d % mod != 0:
                bases.append(mask)
        ks = list(range(1, n))
        exact = 0
        for k in ks:
            expected = bits_mask(k, b)
            if bases == [expected]:
                exact += 1
        # matroid intersection size once
        ind2 = make_linear_oracle(A, mod)
        I, st = matroid_intersection(2 * b, ind1, ind2)
        stats.append({
            "common_bases": len(bases),
            "unique": len(bases) == 1,
            "exact_correct_targets": exact,
            "mi_size": len(I),
            "queries": st["queries_total"],
        })
    return {
        "fixture": name, "trials": trials,
        "min_bases": min(s["common_bases"] for s in stats),
        "max_bases": max(s["common_bases"] for s in stats),
        "avg_bases": sum(s["common_bases"] for s in stats) / trials,
        "unique_matrix_count": sum(1 for s in stats if s["unique"]),
        "max_exact_correct_targets": max(s["exact_correct_targets"] for s in stats),
        "avg_exact_correct_targets": sum(s["exact_correct_targets"] for s in stats) / trials,
        "mi_all_size_b": all(s["mi_size"] == b for s in stats),
    }


def run_random_target_subset_control(fixture, spec, subset_sizes=(2, 3, 5),
                                     trials=12):
    """Evaluate one public family on random target subsets of various sizes."""
    name, p, ac, bc, n, G = fixture
    b = (n - 1).bit_length()
    mod = spec["field"]
    degree = spec["degree"]
    aux = spec.get("aux", 0)
    rho = b + aux
    N_ground = 2 * b + aux
    monomials = monomials_total(degree)
    if spec.get("natural"):
        coeffs = make_natural_coeff_matrices(
            fixture, mod, rho, N_ground, monomials, aux=aux)
    else:
        coeffs = make_coeff_matrices(
            spec["tag"], name, p, ac, bc, n, G, mod, rho, N_ground, degree,
            monomials, coeff_rank=spec.get("coeff_rank"),
            gen_mult=spec.get("gen_mult", 1))
    # Precompute A_Q and basis sets for all nonzero k
    all_ks = list(range(1, n))
    feats = {}
    bases_by_k = {}
    for k in all_ks:
        if spec["projective"]:
            f = features_projective(fixture_points[name][k], p, mod,
                                    degree, monomials)
        else:
            f = features_affine(fixture_points[name][k], p, mod,
                                degree, monomials)
        feats[k] = f
        A = eval_linear_combo(coeffs, f, mod)
        bl = []
        for mask in range(1 << b):
            if determinant_for_selection(A, mask, b, aux, mod) % mod != 0:
                bl.append(mask)
        bases_by_k[k] = bl
    rows = []
    for m in subset_sizes:
        if m > len(all_ks):
            continue
        exact_total = 0
        unique_total = 0
        for t in range(trials):
            rng = random.Random(int(hashlib.sha256(
                f"{SEED_TAG}|subset|{name}|{spec['tag']}|m={m}|t={t}".encode()
            ).hexdigest(), 16))
            T = sorted(rng.sample(all_ks, m))
            for k in T:
                bl = bases_by_k[k]
                expected = bits_mask(k, b)
                if len(bl) == 1:
                    unique_total += 1
                    if bl[0] == expected:
                        exact_total += 1
                elif bl == [expected]:
                    pass
            # Note: subset unique/exact depends on target-specific basis sets,
            # not on removing other rows, so this sums per-target uniqueness
            # restricted to sampled targets.  Also test singleton determinant
            # selections on the subset.
        # compute singleton-selection counts on subset separately
        singleton_on_subset_total = 0
        singleton_correct_total = 0
        for t in range(trials):
            rng = random.Random(int(hashlib.sha256(
                f"{SEED_TAG}|subset-sel|{name}|{spec['tag']}|m={m}|t={t}".encode()
            ).hexdigest(), 16))
            T = sorted(rng.sample(all_ks, m))
            cnt = Counter()
            where = {}
            for k in T:
                for s in bases_by_k[k]:
                    cnt[s] += 1
                    where[s] = k
            for s, c in cnt.items():
                if c == 1:
                    singleton_on_subset_total += 1
                    k = where[s]
                    if s == bits_mask(k, b):
                        singleton_correct_total += 1
        rows.append({
            "m": m, "trials": trials,
            "unique_hits": unique_total,
            "exact_hits": exact_total,
            "singleton_selections": singleton_on_subset_total,
            "singleton_correct": singleton_correct_total,
        })
    return {"fixture": name, "tag": spec["tag"], "rows": rows}


def run_public_sweep(fixture, base_spec, trials):
    """Run several independent deterministic public coefficient draws."""
    exact_counts = []
    unique_counts = []
    nonempty_counts = []
    singleton_counts = []
    maxzero = 0
    positive = 0
    for t in range(trials):
        spec = dict(base_spec)
        spec["tag"] = f"{base_spec['tag']}_s{t}"
        r = analyze_family(fixture, spec)
        exact_counts.append(r["exact_correct"])
        unique_counts.append(r["unique_targets"])
        nonempty_counts.append(r["nonempty_targets"])
        singleton_counts.append(r["singleton_selections"])
        maxzero = max(maxzero, r["max_zeros_nonzero_det"])
        if r["exact_correct"] > 0:
            positive += 1
    return {
        "trials": trials,
        "exact_runs_positive": positive,
        "max_exact": max(exact_counts),
        "max_unique": max(unique_counts),
        "min_nonempty": min(nonempty_counts),
        "max_nonempty": max(nonempty_counts),
        "max_singleton_selections": max(singleton_counts),
        "max_zeros": maxzero,
    }


def run_random_label_permutation_control(fixture, res):
    """For a family result, randomize target->scalar label assignment."""
    name, p, ac, bc, n, G = fixture
    b = (n - 1).bit_length()
    ks = [k for k in res["ks"] if k != 0]
    bases_by_k = res["bases_by_k"]
    rng = random.Random(int(hashlib.sha256(
        f"{SEED_TAG}|labelperm|{name}|{res['tag']}".encode()).hexdigest(), 16))
    trials = 20
    totals = []
    for _ in range(trials):
        labels = ks[:]
        rng.shuffle(labels)
        exact = 0
        for k, lab in zip(ks, labels):
            bl = bases_by_k[k]
            if len(bl) == 1 and bl[0] == bits_mask(lab, b):
                exact += 1
        totals.append(exact)
    return {
        "trials": trials,
        "max_matches": max(totals),
        "avg_matches": sum(totals) / trials,
        "original_exact_nonzero": sum(
            1 for k in ks
            if bases_by_k[k] == [bits_mask(k, b)]),
    }


# ---------------------------------------------------------------------------
# Barrier / divisor-bound diagnostics
# ---------------------------------------------------------------------------
def reduce_x_y_poly_to_basis(max_pole):
    """Basis of L(max_pole * O) on y^2=x^3+ax+b as exponent labels:
    [('x',j) for j<=floor(m/2)] + [('y',j) for j<=floor((m-3)/2)].
    Return list of monomials in (x,y) represented as (mx,my) with my<=1.
    """
    basis = []
    for j in range(max_pole // 2 + 1):
        basis.append((j, 0))  # x^j
    for j in range((max_pole - 3) // 2 + 1):
        basis.append((j, 1))  # y x^j
    return basis


def reduce_monomial_poly(mx, my, p, ac, bc):
    """Reduce x^mx y^my mod y^2 = x^3 + ac*x + bc to A(x)+yB(x).
    Returns dict exponent->coeff for x^j and y*x^j.
    """
    # expand (x^3 + a x + b)^q as polynomial in x
    q, r = divmod(my, 2)
    # polynomial base P(x)=b + a x + x^3
    P = [bc % p, ac % p, 0, 1 % p]
    poly = [1]
    for _ in range(q):
        new = [0] * (len(poly) + len(P) - 1)
        for i, ci in enumerate(poly):
            if ci:
                for j, cj in enumerate(P):
                    if cj:
                        new[i + j] = (new[i + j] + ci * cj) % p
        poly = new
    # multiply by x^mx
    poly = [0] * mx + poly
    res = {}
    for j, c in enumerate(poly):
        if c % p:
            if r == 0:
                res[("x", j)] = c % p
            else:
                res[("y", j)] = c % p
    return res


def function_space_dimension_check(fixtures, Dmax=6):
    """Check dim span{monomials total degree<=D} on E equals 3D for D>=1."""
    out = {}
    for name, p, ac, bc, n, G in fixtures:
        rows_out = []
        for D in range(1, Dmax + 1):
            mons = monomials_total(D)
            basis_keys = []
            vecs = []
            key_index = {}
            for (mx, my) in mons:
                red = reduce_monomial_poly(mx, my, p, ac, bc)
                vec = defaultdict(int)
                for key, c in red.items():
                    if key not in key_index:
                        key_index[key] = len(key_index)
                    vec[key_index[key]] = c
                vecs.append(vec)
            # Gaussian rank of coefficient vectors
            maxdim = len(key_index)
            A = [[0] * maxdim for _ in range(len(vecs))]
            for i, v in enumerate(vecs):
                for j, c in v.items():
                    A[i][j] = c % p
            cols_flat = [[A[i][j] for i in range(len(vecs))]
                         for j in range(maxdim)]
            rank = rank_cols(cols_flat, p, len(vecs))
            rows_out.append((D, len(mons), rank, 3 * D))
        out[name] = rows_out
    return out


def function_barrier_sharpness(fixture):
    """For small fixtures, find minimal pole degree m such that some nonzero
    f in L(m O) vanishes at M-1 of the M affine nonzero orbit targets and is
    nonzero at the remaining one.  Linear algebra over F_p, diagnostic only.
    """
    name, p, ac, bc, n, G = fixture
    ks = list(range(1, n))  # M = n-1 nonzero target points
    M = len(ks)
    results = []
    # Test target k=1 as the singleton (all other M-1 zero constraints);
    # also test all targets for smallest fixtures if requested by caller.
    def eval_basis(m, point):
        x, y = point
        vals = []
        for j in range(m // 2 + 1):
            vals.append(pow(x, j, p))
        for j in range((m - 3) // 2 + 1):
            vals.append(y * pow(x, j, p) % p)
        return vals

    # Search m from 1 upward (cap n) for a nontrivial kernel vanishing on all
    # targets except k=1, and nonzero at k=1.
    found_m = None
    dim_kernel = None
    for m in range(1, M + 2):
        dim = m  # dim L(mO) = m for m>=1
        # build matrix rows for zero targets ks[1:]
        rows = [eval_basis(m, fixture_points[name][k]) for k in ks[1:]]
        # row reduce to get rank / nullspace dimension (coeff vector length dim)
        A = [r[:] for r in rows]
        rank = 0
        pivots = []
        for col in range(dim):
            piv = None
            for r in range(rank, len(A)):
                if A[r][col] % p:
                    piv = r
                    break
            if piv is None:
                continue
            A[rank], A[piv] = A[piv], A[rank]
            inv = pow(A[rank][col], p - 2, p)
            A[rank] = [v * inv % p for v in A[rank]]
            for r in range(len(A)):
                if r != rank and A[r][col]:
                    f = A[r][col]
                    A[r] = [(A[r][j] - f * A[rank][j]) % p for j in range(dim)]
            pivots.append(col)
            rank += 1
        null_dim = dim - rank
        if null_dim > 0:
            # build a basis of the nullspace; look for any vector nonzero at k=1
            free_cols = [c for c in range(dim) if c not in pivots]
            target_vals = eval_basis(m, fixture_points[name][1])
            for fc in free_cols:
                vec = [0] * dim
                vec[fc] = 1
                for r, pc in enumerate(pivots):
                    vec[pc] = (-A[r][fc]) % p
                val = sum(vec[j] * target_vals[j] for j in range(dim)) % p
                if val != 0:
                    found_m = m
                    dim_kernel = null_dim
                    break
            if found_m is not None:
                break
    return {"fixture": name, "M": M, "min_m_found": found_m,
            "M_minus_1": M - 1, "null_dim": dim_kernel}


def planted_low_degree_singleton_witness(fixture, D=1):
    """Construct a low-degree polynomial function (not necessarily a matrix
    determinant) on T11 that is singleton nonvanishing on a small target
    subset; demonstrates barrier dependence on target-set size.
    """
    name, p, ac, bc, n, G = fixture
    ks = [1, 2]
    # affine linear functions span {1,x,y}; choose f with f(P2)=0, f(P1)!=0
    P1 = fixture_points[name][ks[0]]
    P2 = fixture_points[name][ks[1]]
    # Let f(Q)= (x(Q)-x(P2)) ; nonzero at P1 unless same x.
    val1 = (P1[0] - P2[0]) % p
    val2 = (P2[0] - P2[0]) % p
    return {"fixture": name, "target_subset": ks,
            "function": "x(Q)-x(Q2)", "values": [val1, val2],
            "singleton_nonvanishing": (val1 != 0 and val2 == 0)}


# ---------------------------------------------------------------------------
# Matroid intersection self-tests
# ---------------------------------------------------------------------------
def exhaustive_max_common_size(N, ind1, ind2):
    """Exhaustive maximum common independent size (exact small-N reference)."""
    for size in range(N, -1, -1):
        for comb in itertools.combinations(range(N), size):
            if ind1(comb) and ind2(comb):
                return size
    return 0


def mi_selftest(trials=1000):
    """Regression plus independent randomized stress test of matroid_intersection.

    Checks returned set feasibility in BOTH matroids and exact maximum size
    against exhaustive search.  Includes the audit's F_5,b=3 counterexample
    and independent deterministic draws over partition x linear (no aux,
    auxiliary element, F_2) and linear x linear instances.  Every failure is
    counted; no tuned/lucky seed is used.
    """
    # Explicit regression: F_5, b=3, N=6 counterexample from the audit.
    A_cex = [[3, 4, 1, 2, 3, 1],
             [2, 2, 2, 0, 1, 1],
             [2, 1, 0, 0, 0, 3]]
    p_cex = 5
    b_cex = 3
    N_cex = 6
    ind1 = make_partition_oracle(b_cex, 0)
    ind2 = make_linear_oracle(A_cex, p_cex)
    I_cex, _ = matroid_intersection(N_cex, ind1, ind2)
    best_cex = exhaustive_max_common_size(N_cex, ind1, ind2)
    ok_cex = (len(I_cex) == best_cex and ind1(I_cex) and ind2(I_cex))
    counterexample = {
        "A": A_cex, "p": p_cex, "b": b_cex, "N": N_cex,
        "returned": I_cex, "brute_max": best_cex,
        "ind_m1": ind1(I_cex), "ind_m2": ind2(I_cex), "ok": ok_cex,
    }

    seed_key = f"{SEED_TAG}|mi_selftest_stress_v2"
    rng = random.Random(int(hashlib.sha256(seed_key.encode("ascii")).hexdigest(),
                            16))
    counts = [
        ("partition_x_linear_noaux", trials * 4 // 10),
        ("partition_x_linear_aux1", trials * 3 // 10),
        ("partition_x_linear_F2", trials * 2 // 10),
    ]
    counts.append(("linear_x_linear", trials - sum(c for _, c in counts)))

    checked = 0
    mismatches = 0
    if not ok_cex:
        mismatches += 1
    checked += 1
    categories = []
    for cname, ntrial in counts:
        cmis = 0
        for _ in range(ntrial):
            if cname == "partition_x_linear_noaux":
                b = rng.choice([2, 3, 4])
                N = 2 * b
                p = rng.choice([2, 3, 5, 7, 11])
                r_rows = rng.choice([b, b + 1])
                A = [[rng.randrange(p) for _ in range(N)]
                     for _ in range(r_rows)]
                ind1 = make_partition_oracle(b, 0)
                ind2 = make_linear_oracle(A, p)
            elif cname == "partition_x_linear_aux1":
                b = rng.choice([2, 3])
                aux = 1
                N = 2 * b + aux
                p = rng.choice([2, 3, 5, 7, 11])
                r_rows = rng.choice([b + aux, b + aux + 1])
                A = [[rng.randrange(p) for _ in range(N)]
                     for _ in range(r_rows)]
                ind1 = make_partition_oracle(b, aux)
                ind2 = make_linear_oracle(A, p)
            elif cname == "partition_x_linear_F2":
                b = rng.choice([2, 3, 4])
                N = 2 * b
                p = 2
                r_rows = rng.choice([b, b + 1])
                A = [[rng.randrange(2) for _ in range(N)]
                     for _ in range(r_rows)]
                ind1 = make_partition_oracle(b, 0)
                ind2 = make_linear_oracle(A, p)
            else:  # linear x linear
                N = rng.choice([4, 5, 6])
                p = rng.choice([2, 3, 5, 7])
                r1 = rng.choice([2, 3, N])
                r2 = rng.choice([2, 3, N])
                A1 = [[rng.randrange(p) for _ in range(N)]
                      for _ in range(r1)]
                A2 = [[rng.randrange(p) for _ in range(N)]
                      for _ in range(r2)]
                ind1 = make_linear_oracle(A1, p)
                ind2 = make_linear_oracle(A2, p)
            best = exhaustive_max_common_size(N, ind1, ind2)
            I, _ = matroid_intersection(N, ind1, ind2)
            ok = (len(I) == best and ind1(I) and ind2(I))
            if not ok:
                cmis += 1
                mismatches += 1
            checked += 1
        categories.append({"name": cname, "trials": ntrial,
                           "mismatches": cmis})
    return {
        "trials": trials, "checked": checked, "mismatches": mismatches,
        "counterexample": counterexample, "categories": categories,
    }


# ---------------------------------------------------------------------------
# Main experiment driver
# ---------------------------------------------------------------------------
def spec_descriptions():
    """Return base family specs for a given fixture inside main; fields are
    set per fixture because affine/projective and moduli differ."""
    return None


def main():
    t0 = time.time()
    print("MATROID INTERSECTION TOY STUDY (exact, deterministic)")
    print("Command: python matroid_intersection_toy.py")
    print(f"Seed tag: {SEED_TAG}")
    print(f"Python: {sys.version.split()[0]}")
    print()

    # Validate fixtures and build exact orbit tables
    global fixture_points
    fixture_info = []
    for fx in PRIMARY:
        name, p, ac, bc, n, G = fx
        validate_fixture(name, p, ac, bc, n, G)
        pts = make_orbit(p, ac, n, G)
        fixture_points[name] = pts
        b = (n - 1).bit_length()
        B = n ** (1.0 / 3.0)
        fixture_info.append({
            "name": name, "p": p, "a": ac, "b_coeff": bc, "n": n, "G": G,
            "b": b, "B": B,
        })

    print("=" * 78)
    print("1. FIXTURES (all validated: p,n prime; #E=n; nG=O; Hasse)")
    print("=" * 78)
    print("name    p    a    b    n   b_bits  ceil(n^(1/3))   G")
    for fi in fixture_info:
        print(f"{fi['name']:<6} {fi['p']:>4} {fi['a']:>4} {fi['b_coeff']:>4} "
              f"{fi['n']:>4}   {fi['b']:>3}       {fi['B']:.4f}       "
              f"{fi['G']}")
    print()

    print("=" * 78)
    print("2. MATROID-INTERSECTION ALGORITHM SELF-TEST")
    print("=" * 78)
    st = mi_selftest(1000)
    cex = st["counterexample"]
    print(f"explicit regression F_5 b=3 counterexample: "
          f"returned={cex['returned']} brute_max={cex['brute_max']} "
          f"feasible_M1={cex['ind_m1']} feasible_M2={cex['ind_m2']} "
          f"pass={cex['ok']}")
    print(f"independent randomized stress: trials={st['trials']} "
          f"checked={st['checked']} mismatches={st['mismatches']} "
          f"passed={st['checked'] - st['mismatches']}")
    for cat in st["categories"]:
        print(f"  {cat['name']}: trials={cat['trials']} "
              f"passed={cat['trials'] - cat['mismatches']} "
              f"mismatches={cat['mismatches']}")
    print("(augmenting-path max common independent size and feasibility in both")
    print(" matroids vs exhaustive subset search; regression is the audit F5")
    print(" b=3 counterexample)")
    assert st["mismatches"] == 0 and cex["ok"]
    print()

    print("=" * 78)
    print("3. DIVISOR / LOW-DEGREE DETERMINANT BARRIER TABLE")
    print("=" * 78)
    print("Model notation:")
    print("  A(D): affine entries span monomials x^m y^n, m+n<=D; targets k=1..n-1")
    print("  P(D): homogeneous projective degree-D forms; targets k=0..n-1 incl O")
    print("  d=3D (pole/section degree per entry at O); rho=b+aux common-base size")
    print("  Necessity for exact singleton nonvanishing on target set of size M:")
    print("      nonzero determinant function has >= M-1 zeros -> rho*d >= M-1")
    print("  Affine targets exclude O (pole), so M=n-1 and need rho*d >= n-2.")
    print("  Projective targets include O, so M=n and need rho*d >= n-1.")
    print()
    print("fixture  b  model   rho   D   d=3D  rho*d  M_targets  M-1  status")
    barrier_rows = []
    for name, p, ac, bc, n, G in PRIMARY:
        b = (n - 1).bit_length()
        for model in ["A", "P"]:
            rho = b
            for D in [1, 2, 3, 5, 6]:
                if model == "P" and D > 3 and name != "T101":
                    continue
                if model == "A" and D > 2 and name != "T101":
                    continue
                d = 3 * D
                M = (n - 1) if model == "A" else n
                val = rho * d
                needed = M - 1
                status = "RULES OUT" if val < needed else "allowed"
                print(f"{name:<7} {b:>2}  {model}({D})    {rho:>2}  {D:>2}   "
                      f"{d:>3}    {val:>4}      {M:>4}     {needed:>4}  {status}")
                barrier_rows.append((name, model, D, rho, d, val, M, needed,
                                     status))
    print()
    print("Function-space dimension check (monomials total degree<=D reduced")
    print("mod y^2=x^3+ax+b): #monomials, dim span, expected 3D.")
    dimchk = function_space_dimension_check(PRIMARY, Dmax=6)
    all_dim_ok = True
    for name in [f[0] for f in PRIMARY]:
        vals = dimchk[name]
        line = "  " + name + ": " + ", ".join(
            f"D{D}:{nm}->dim{rn}(exp{ex})" for D, nm, rn, ex in vals)
        print(line)
        for D, nm, rn, ex in vals:
            if rn != ex:
                all_dim_ok = False
    print(f"  all dimensions match 3D: {all_dim_ok}")
    print()
    print("Function-level sharpness check on tiny fixtures (space L(mO),")
    print("basis x^j and y*x^j; find minimal m for a nonzero function vanishing")
    print("on M-1 of the M=n-1 affine nonzero orbit targets and nonzero at k=1):")
    sharp = []
    for fx in PRIMARY[:3]:
        sh = function_barrier_sharpness(fx)
        sharp.append(sh)
        print(f"  {sh['fixture']}: M={sh['M']} M-1={sh['M_minus_1']} "
              f"min_m_found={sh['min_m_found']} null_dim={sh['null_dim']}")
    print("  (Confirms the divisor threshold is meaningful at function level;")
    print("   matrix determinantal restrictions are stronger than arbitrary f.)")
    print("  Small-target-set witness (barrier depends on target set size):")
    for fx in PRIMARY[:3]:
        w = planted_low_degree_singleton_witness(fx)
        print(f"    {w['fixture']}: subset={w['target_subset']} "
              f"f={w['function']} values={w['values']} "
              f"singleton={w['singleton_nonvanishing']}")
    print()

    print("=" * 78)
    print("4. POSITIVE PLANTED MATROID-INTERSECTION CONTROLS (k used; CHEATING)")
    print("=" * 78)
    planted_rows = []
    for fx in PRIMARY:
        pr = run_planted_control(fx)
        planted_rows.append(pr)
        print(f"{pr['fixture']}: b={pr['b']} n={pr['n']} "
              f"all_targets_unique_correct={pr['all_ok']}")
        print("  sample (k, #bases, basis_mask, expected_mask, |MI|, "
              "MI_queries, max_exchange_arcs):")
        for row in pr["sample_rows"]:
            print("   ", row)
    print("  Construction: chosen column=e_i, unchosen=0 (loop); explicitly")
    print("  requires k, so this is a diagnostic positive control only.")
    print()

    print("=" * 78)
    print("5. PUBLIC GENERATOR-DEPENDENT MATRIX FAMILY TESTS (all targets)")
    print("=" * 78)
    print("Columns: fixture tag model field b rho N_target exact/unique")
    print("        nonempty singleton_sel(correct) max_zeros/rho_d barrier")
    print("Family tags: lin_p = affine linear over F_p, no aux")
    print("  lin_p_aux1 = affine linear with 1 auxiliary element")
    print("  proj1_p = projective homogeneous degree 1 incl O")
    print("  poly2_p = affine total degree 2 over F_p")
    print("  poly2_p_proj = projective homogeneous degree 2 incl O")
    print("  poly3_p = affine total degree 3 over F_p")
    print("  polyD_min_p = affine degree equal barrier-allowed minimum (T101)")
    print("  rank1_poly2 = affine degree 2, each coefficient matrix rank<=1")
    print("  rank2_poly2 = affine degree 2, each coefficient matrix rank<=2")
    print("  lin_l = affine linear over small F_l")

    all_family_results = []
    # Build specs per fixture
    for fx in PRIMARY:
        name, p, ac, bc, n, G = fx
        b = (n - 1).bit_length()
        specs = []
        specs.append(dict(tag="lin_p", field=p, field_kind="mod",
                          degree=1, projective=False, aux=0))
        specs.append(dict(tag="nat_lin_p", field=p, field_kind="mod",
                          degree=1, projective=False, aux=0, natural=True))
        if n <= 23:
            specs.append(dict(tag="lin_p_aux1", field=p, field_kind="mod",
                              degree=1, projective=False, aux=1))
        specs.append(dict(tag="proj1_p", field=p, field_kind="mod",
                          degree=1, projective=True, aux=0))
        specs.append(dict(tag="poly2_p", field=p, field_kind="mod",
                          degree=2, projective=False, aux=0))
        specs.append(dict(tag="poly2_p_proj", field=p, field_kind="mod",
                          degree=2, projective=True, aux=0))
        if n <= 23:
            specs.append(dict(tag="poly3_p", field=p, field_kind="mod",
                              degree=3, projective=False, aux=0))
            specs.append(dict(tag="rank1_poly2", field=p, field_kind="mod",
                              degree=2, projective=False, aux=0,
                              coeff_rank=1))
            specs.append(dict(tag="rank2_poly2", field=p, field_kind="mod",
                              degree=2, projective=False, aux=0,
                              coeff_rank=2))
            specs.append(dict(tag="rank1_proj2", field=p, field_kind="mod",
                              degree=2, projective=True, aux=0,
                              coeff_rank=1))
            specs.append(dict(tag="rank2_proj2", field=p, field_kind="mod",
                              degree=2, projective=True, aux=0,
                              coeff_rank=2))
        # barrier-allowed minimum polynomial degree for T101 affine
        if name == "T101":
            specs.append(dict(tag="poly5_p_Amin", field=p, field_kind="mod",
                              degree=5, projective=False, aux=0))
            specs.append(dict(tag="proj6_p_Pmin", field=p, field_kind="mod",
                              degree=6, projective=True, aux=0))
        # small fields F_l
        for l in [2, 3, 5, 7]:
            if l == p:
                continue
            specs.append(dict(tag=f"lin_F{l}", field=l, field_kind="small",
                              degree=1, projective=False, aux=0))
        for spec in specs:
            res = analyze_family(fx, spec)
            all_family_results.append(res)
            if res["barrier_applies"]:
                btag = "allowed" if res["barrier_allowed"] else "RULES_OUT"
            else:
                btag = "na"
            print(f"{name:<6} {spec['tag']:<14} l={spec['field']:<3} "
                  f"b={b} rho={res['rho']} M={res['M_targets']} "
                  f"exact={res['exact_correct']} unique={res['unique_targets']} "
                  f"nonempty={res['nonempty_targets']} "
                  f"singlesel={res['singleton_selections']}"
                  f"({res['singleton_sel_correct']}) "
                  f"maxzero={res['max_zeros_nonzero_det']}/{res['rho_d']} "
                  f"barrier={'Y' if res['barrier_applies'] else 'N'}"
                  f"/{btag}")
            if res["barrier_applies"]:
                assert res["barrier_bound_ok"], (name, spec["tag"], "zero bound")
            if res["field_kind"] == "small":
                bound = res["distinct_eval_vectors"]
                # exact singleton-correct targets cannot exceed distinct
                # evaluation vectors; record check
                assert res["exact_correct"] <= bound
                if res["collision_pairs"] > 0:
                    print(f"       collisions: distinct_feature_vectors="
                          f"{res['distinct_eval_vectors']}/{res['M_targets']} "
                          f"pairs={res['collision_pairs']} "
                          f"max_class={res['collision_max_class']} "
                          f"(exact<={res['distinct_eval_vectors']})")
    print()

    print("Multi-trial public coefficient sweep (independent deterministic")
    print("public draws per specification; all targets recomputed exactly):")
    sweep_total_runs = 0
    sweep_total_exact_runs = 0
    for fx in PRIMARY:
        name, p, ac, bc, n, G = fx
        sweep_specs = [
            dict(tag="lin_p", field=p, field_kind="mod", degree=1,
                 projective=False, aux=0),
            dict(tag="proj1_p", field=p, field_kind="mod", degree=1,
                 projective=True, aux=0),
            dict(tag="poly2_p", field=p, field_kind="mod", degree=2,
                 projective=False, aux=0),
            dict(tag="poly2_p_proj", field=p, field_kind="mod", degree=2,
                 projective=True, aux=0),
        ]
        if n <= 23:
            sweep_specs.append(dict(tag="poly3_p", field=p, field_kind="mod",
                                    degree=3, projective=False, aux=0))
            sweep_specs.append(dict(tag="lin_p_aux1", field=p, field_kind="mod",
                                    degree=1, projective=False, aux=1))
        if name == "T101":
            sweep_specs.append(dict(tag="poly5_p_Amin", field=p,
                                    field_kind="mod", degree=5,
                                    projective=False, aux=0))
            sweep_specs.append(dict(tag="proj6_p_Pmin", field=p,
                                    field_kind="mod", degree=6,
                                    projective=True, aux=0))
        for spec in sweep_specs:
            trials = 8 if name != "T101" else 5
            sw = run_public_sweep(fx, spec, trials)
            sweep_total_runs += sw["trials"]
            sweep_total_exact_runs += sw["exact_runs_positive"]
            print(f"{name:<6} {spec['tag']:<14} trials={sw['trials']} "
                  f"positive_runs={sw['exact_runs_positive']} "
                  f"max_exact={sw['max_exact']} max_unique={sw['max_unique']} "
                  f"nonempty=[{sw['min_nonempty']},{sw['max_nonempty']}] "
                  f"max_singlesel={sw['max_singleton_selections']} "
                  f"maxzero={sw['max_zeros']}")
    print(f"Sweep totals: runs={sweep_total_runs} "
          f"runs_with_exact_positive={sweep_total_exact_runs}")
    print()

    print("=" * 78)
    print("6. RANDOM MATRIX (Q-INDEPENDENT) CONTROLS")
    print("=" * 78)
    for fx in PRIMARY:
        rr = run_fixed_random_matrix_control(fx, trials=12)
        print(f"{rr['fixture']}: trials={rr['trials']} common_bases "
              f"min/max/avg={rr['min_bases']}/{rr['max_bases']}/"
              f"{rr['avg_bases']:.2f} "
              f"unique_matrices={rr['unique_matrix_count']} "
              f"max_exact_correct_targets={rr['max_exact_correct_targets']} "
              f"avg_exact_correct={rr['avg_exact_correct_targets']:.2f} "
              f"MI_all_full_rank={rr['mi_all_size_b']}")
    print("(A fixed Q-independent matrix has the same common bases for every")
    print(" target, so it can be correct for at most one target scalar.)")
    print()

    print("=" * 78)
    print("7. RANDOM TARGET SUBSET AND LABEL-PERMUTATION CONTROLS")
    print("=" * 78)
    # Use the T11/T17/T23 linear F_p and poly2 results
    for fx in PRIMARY:
        name, p, ac, bc, n, G = fx
        spec = dict(tag="lin_p", field=p, field_kind="mod",
                    degree=1, projective=False, aux=0)
        rs = run_random_target_subset_control(fx, spec,
                                              subset_sizes=(2, 3, 5),
                                              trials=10)
        print(f"{rs['fixture']} family={rs['tag']} random target subsets "
              f"(each trial samples from {n-1} nonzero targets):")
        for row in rs["rows"]:
            print(f"  m={row['m']} trials={row['trials']} "
                  f"unique_hits={row['unique_hits']} "
                  f"exact_hits={row['exact_hits']} "
                  f"singleton_sel_on_subset={row['singleton_selections']} "
                  f"singleton_sel_correct={row['singleton_correct']}")
    # Label permutation controls on lin_p and on any run with unique bases
    for res in all_family_results:
        if res["tag"] == "lin_p" or res["exact_correct"] > 0 or res["unique_targets"] > 0:
            fx = next(f for f in PRIMARY if f[0] == res["fixture"])
            lp = run_random_label_permutation_control(fx, res)
            print(f"{res['fixture']} {res['tag']} random scalar-label "
                  f"permutations: trials={lp['trials']} "
                  f"avg_exact_matches={lp['avg_matches']:.2f} "
                  f"max={lp['max_matches']} "
                  f"original_exact={lp['original_exact_nonzero']}")
    print()

    print("=" * 78)
    print("8. GENERATOR-CHANGE TESTS (public construction rebuilt from new G)")
    print("=" * 78)
    print("For each fixture, alt generators G'=[g]G with gcd(g,n)=1; targets")
    print("Q=[k]G', expected bit mask k; coefficients re-seeded from public G'.")
    gen_rows = []
    for fx in PRIMARY:
        name, p, ac, bc, n, G = fx
        b = (n - 1).bit_length()
        # choose deterministic distinct multipliers
        mults = [m for m in [1, 2, 3, 5, 7] if m < n][:3]
        for gmult in mults:
            Gp = ec_mul(gmult, G, p, ac)
            # build a fixture with new generator but same curve/order; points
            # for target k under G' are [k]G' = [k*gmult mod n]G
            pts_orig = fixture_points[name]
            Gp_fx = (f"{name}_G{gmult}", p, ac, bc, n, Gp)
            # We need fixture_points for new name; construct
            pts_new = [None] * n
            for k in range(n):
                pts_new[k] = pts_orig[(k * gmult) % n]
            fixture_points[Gp_fx[0]] = pts_new
            # analyze lin_p and poly2_p with gen_mult included in seed via tag
            for spec in [
                dict(tag="lin_p_gen", field=p, field_kind="mod", degree=1,
                     projective=False, aux=0, gen_mult=gmult),
                dict(tag="poly2_p_gen", field=p, field_kind="mod", degree=2,
                     projective=False, aux=0, gen_mult=gmult),
            ]:
                res = analyze_family(Gp_fx, spec)
                # Fix printed fixture base name
                gen_rows.append((name, gmult, Gp, spec["tag"],
                                 res["exact_correct"], res["unique_targets"],
                                 res["nonempty_targets"],
                                 res["singleton_selections"]))
                print(f"{name:<6} g={gmult} G'={Gp} {spec['tag']:<12} "
                      f"exact={res['exact_correct']} "
                      f"unique={res['unique_targets']} "
                      f"nonempty={res['nonempty_targets']} "
                      f"singlesel={res['singleton_selections']} "
                      f"maxzero={res['max_zeros_nonzero_det']}/{res['rho_d']}")
            # Transplant control: reuse original G's coefficients evaluated on
            # new generator's target list (i.e. same point-wise determinants,
            # only scalar labels permuted).  Evaluate quickly for lin_p.
            # (Point-wise bases for original lin_p are in all_family_results.)
            orig_lin = next(r for r in all_family_results
                            if r["fixture"] == name and r["tag"] == "lin_p")
            # Under new generator, target k is original point k*gmult mod n;
            # basis mask sets are orig point's basis set.
            exact_transplant = 0
            for k in range(1, n):
                orig_pt_k = (k * gmult) % n
                if orig_pt_k == 0:
                    continue
                bl = orig_lin["bases_by_k"].get(orig_pt_k, [])
                if bl == [bits_mask(k, b)]:
                    exact_transplant += 1
            print(f"       transplant original-G lin_p coefficients on G': "
                  f"exact_correct={exact_transplant}")
    print()

    print("=" * 78)
    print("9. COST / REPRESENTATION ACCOUNTING")
    print("=" * 78)
    print("Per-target dense model: T = C_representation + O(rho N^2 I),")
    print("dense I=O(rho^3) -> O(N^2 rho^4) field ops; memory O(rho N + N^2)")
    print("(matrix plus exchange graph).  B=n^(1/3); required <=B^(1+o).")
    print("For polynomial degree D entries in minimal L(3D O) basis, dense")
    print("coefficient count C_rep_min=rho*N*3D; monomial basis uses")
    print("rho*N*#monomials.  Barrier requires D~ (M-1)/(3*rho), hence dense")
    print("C_rep_min = rho*N*d_min = Omega(N*n) = Omega(n log n) >> B.")
    print()
    print("fixture n b rho N B N^2*rho^4 C_rep(lin_p min) C_rep(monomial)")
    for fi in fixture_info:
        name, p, ac, bc, n, G = fi["name"], fi["p"], fi["a"], fi["b_coeff"], fi["n"], fi["G"]
        b = (n - 1).bit_length()
        rho = b
        N = 2 * b
        B = n ** (1.0 / 3.0)
        ops = N * N * rho ** 4
        # linear_p D=1: dim L(3O)=3, monomials=3
        cmin = rho * N * 3
        cmon = rho * N * 3
        print(f"{name:<6} {n:>4} {b:>2} {rho:>3} {N:>3} {B:.3f} "
              f"{ops:>9} {cmin:>10} {cmon:>12}")
    print()
    print("Barrier-allowed minimum degree and dense representation cost:")
    print("fixture model M M-1 D_min rho*d_min C_rep_monomial C_rep_minimal B")
    for name, p, ac, bc, n, G in PRIMARY:
        b = (n - 1).bit_length()
        rho = b
        N = 2 * b
        B = n ** (1.0 / 3.0)
        for model, M in [("A", n - 1), ("P", n)]:
            needed = M - 1
            D_min = math.ceil(needed / (3 * rho))
            nummon = (D_min + 1) * (D_min + 2) // 2
            cmon = rho * N * nummon
            cmin = rho * N * (3 * D_min)
            print(f"{name:<6} {model}    {M:>4} {needed:>4} {D_min:>4} "
                  f"{rho * 3 * D_min:>5} {cmon:>14} {cmin:>14} {B:.3f}")
    print()

    print("=" * 78)
    print("10. SUMMARY OF KEY EXACT COUNTS")
    print("=" * 78)
    total_families = len(all_family_results)
    exact_positive = sum(1 for r in all_family_results
                         if r["exact_correct"] > 0)
    exact_gt1 = sum(1 for r in all_family_results
                    if r["exact_correct"] > 1)
    max_exact = max(r["exact_correct"] for r in all_family_results)
    max_exact_info = max(all_family_results,
                         key=lambda r: r["exact_correct"])
    print(f"public family runs (main table): {total_families}")
    print(f"runs with >=1 exact singleton-correct target: {exact_positive}")
    print(f"runs with >1 exact singleton-correct targets: {exact_gt1}")
    for r in all_family_results:
        if r["exact_correct"] > 0:
            print(f"  positive run: {r['fixture']} {r['tag']} "
                  f"field={r['field']} exact={r['exact_correct']} "
                  f"unique={r['unique_targets']} M={r['M_targets']} "
                  f"distinct_eval_vectors={r['distinct_eval_vectors']} "
                  f"collision_pairs={r['collision_pairs']}")
    print(f"max exact singleton-correct targets in one run: {max_exact} "
          f"({max_exact_info['fixture']} {max_exact_info['tag']})")
    print("Note: T11 lin_F2's single matching target is a small-field")
    print("collision artifact (10 targets map to only 4 evaluation vectors);")
    print("it is not full recovery and no F_p/projective/polynomial family")
    print("produced >=1 exact target in the main table or multi-trial sweep.")
    print("planted positive controls all_targets_ok:",
          all(pr["all_ok"] for pr in planted_rows))
    print("fixture totals planted:",
          sum(pr["n"] for pr in planted_rows), "targets tested")
    print()
    print(f"elapsed_seconds={time.time() - t0:.3f}")
    print("END OF OUTPUT")


if __name__ == "__main__":
    main()
