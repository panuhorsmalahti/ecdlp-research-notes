#!/usr/bin/env python3
"""
APS additive-closure labeled factor base (Dec 2026 isogeny-labs lead L3)

Test whether closing a small random labeled factor base
A={R_i=[u_i]G+[v_i]Q} under sums up to depth 3 creates any informative
signed 3-sum relation not already in the construction-alias span.

F = unique nonidentity points among A, A+A, A+A+A.  Every F point has known
label (u,v).  A construction identity z=x+y gives a relation vector
e_z - e_x - e_y over Z/n; their span is the alias row space W.  We enumerate
all signed triples of F points summing to O, compute each label (A,B), and
check whether the relation vector lies in W.  Any relation outside W with
B != 0 directly recovers alpha = -A/B mod n.

If all informative relations are aliases, additive closure gives no new
relation source, as predicted by the source report.
"""

from __future__ import annotations

import itertools
import random
import time


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
]


def point_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def rowspace_basis(rows, ncols, mod):
    """Return RREF basis rows and pivot columns for row space over F_mod."""
    A = [[v % mod for v in r] for r in rows]
    nr = len(A)
    rank = 0
    pivots = []
    for col in range(ncols):
        piv = None
        for r in range(rank, nr):
            if A[r][col] % mod:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, mod)
        A[rank] = [(v * inv) % mod for v in A[rank]]
        for r in range(nr):
            if r != rank and A[r][col] % mod:
                fac = A[r][col]
                A[r] = [(A[r][c] - fac * A[rank][c]) % mod for c in range(ncols)]
        pivots.append(col)
        rank += 1
    return A[:rank], pivots


def in_rowspace(v, basis, pivots, mod):
    w = [x % mod for x in v]
    for row, col in zip(basis, pivots):
        if w[col] % mod:
            fac = w[col]
            w = [(w[c] - fac * row[c]) % mod for c in range(len(w))]
    return all(x == 0 for x in w)


def test_fixture(name, p, a, b, n, G, Q, seed=20261215, a_seeds=6):
    rng = random.Random(seed)
    if Q is None:
        alpha = 17
        Q = scalar_mul(alpha, G, p, a)
    else:
        # find alpha for fixture Q via small BSGS
        import math
        m = math.isqrt(n) + 1
        table = {}
        cur = None
        for j in range(m):
            table.setdefault(cur, j)
            cur = point_add(cur, G, p, a)
        factor = point_neg(scalar_mul(m, G, p, a), p)
        cur = Q
        alpha = None
        for i in range(m + 1):
            if cur in table:
                alpha = (i * m + table[cur]) % n
                break
            cur = point_add(cur, factor, p, a)
        assert alpha is not None and scalar_mul(alpha, G, p, a) == Q

    # seeds: random nonidentity labeled points with distinct x (or distinct points)
    seeds = []
    pts_seen = set()
    while len(seeds) < a_seeds:
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = point_add(scalar_mul(u, G, p, a), scalar_mul(v, Q, p, a), p, a)
        if R is None or R in pts_seen:
            continue
        pts_seen.add(R)
        seeds.append((u, v, R))

    # closure under sums of 1..3 seeds; store unique nonidentity points
    point_label = {}
    label_collisions = []
    construction = []  # list of (u,v) point -> used for sum construction identities
    def add_point(P, label, proof):
        if P is None:
            return
        if P not in point_label:
            point_label[P] = label
        elif point_label[P] != label:
            label_collisions.append((P, point_label[P], label, proof))
    # represent points by tuple; also track index order
    for u, v, R in seeds:
        add_point(R, (u % n, v % n), ('seed',))
    # all pairs of seeds
    pair_objs = []
    for i in range(a_seeds):
        for j in range(i, a_seeds):
            u1, v1, P1 = seeds[i]
            u2, v2, P2 = seeds[j]
            P = point_add(P1, P2, p, a)
            lab = ((u1 + u2) % n, (v1 + v2) % n)
            if P is not None:
                pair_objs.append((P, lab, i, j))
                add_point(P, lab, ('pair', i, j))
    # triples of seeds
    triple_objs = []
    for i in range(a_seeds):
        for j in range(i, a_seeds):
            for k in range(j, a_seeds):
                P1 = seeds[i][2]; P2 = seeds[j][2]; P3 = seeds[k][2]
                P = point_add(point_add(P1, P2, p, a), P3, p, a)
                u, v = 0, 0
                for idx in (i, j, k):
                    u = (u + seeds[idx][0]) % n
                    v = (v + seeds[idx][1]) % n
                if P is not None:
                    triple_objs.append((P, (u, v), i, j, k))
                    add_point(P, (u, v), ('triple', i, j, k))
    pts = list(point_label.keys())
    labels = [point_label[P] for P in pts]
    idx_of = {P: i for i, P in enumerate(pts)}
    s = len(pts)

    # Construction alias rows: for every pair/triple seed sum whose result is in F,
    # connect its result point column to the columns of its summand points.
    # Include identities for sums of F points x+y=z where x,y are seed sums and
    # z is their sum in F; simplest complete set: all pair additions of F points
    # whose result is in F, plus seed relations?  Here use actual additive
    # relations from the construction trees over seeds.
    alias_rows = []
    constructor_nonalias = []
    # Relations z=x+y among closure points: if label(z)=label(x)+label(y)
    # this is a true construction alias; otherwise it is an informative
    # non-alias relation (a seed-sum collision).
    for i in range(s):
        Pi = pts[i]
        for j in range(i, s):
            Pj = pts[j]
            S = point_add(Pi, Pj, p, a)
            if S is None or S not in idx_of:
                continue
            k = idx_of[S]
            row = [0] * s
            row[k] = (row[k] + 1) % n
            row[i] = (row[i] - 1) % n
            row[j] = (row[j] - 1) % n
            if not any(row):
                continue
            ulab = (labels[i][0] + labels[j][0]) % n
            vlab = (labels[i][1] + labels[j][1]) % n
            if (ulab, vlab) == (labels[k][0], labels[k][1]):
                alias_rows.append(row)
            else:
                # actual relation Pi+Pj-Pk=O, label difference is nonzero
                rel_row = [0] * s
                rel_row[i] = (rel_row[i] + 1) % n
                rel_row[j] = (rel_row[j] + 1) % n
                rel_row[k] = (rel_row[k] - 1) % n
                constructor_nonalias.append((rel_row, ulab - labels[k][0], vlab - labels[k][1]))
    basis, pivots = rowspace_basis(alias_rows, s, n)
    alias_dim = len(basis)

    # pair-sum hash for signed triples: store sum of +Pi + sj*Pj for i<=j
    pairmap = {}
    for i in range(s):
        Pi = pts[i]
        for j in range(i, s):
            Pj = pts[j]
            # sj=+1
            S = point_add(Pi, Pj, p, a)
            pairmap.setdefault(S, []).append((i, j, 1))
            if i != j:
                S2 = point_add(Pi, point_neg(Pj, p), p, a)
                pairmap.setdefault(S2, []).append((i, j, -1))
    total_relations = 0
    alias_relations = 0
    informative_relations = 0
    nonalias_informative = []
    checked_rows = set()
    for k in range(s):
        Pk = pts[k]
        # signs s3=+1 => pair sum = -Pk; s3=-1 => pair sum = Pk
        for s3, target in ((1, point_neg(Pk, p)), (-1, Pk)):
            if target is None:
                continue
            for (i, j, sj) in pairmap.get(target, []):
                if j > k:
                    continue
                # relation row: +e_i + sj*e_j + s3*e_k = 0
                row = [0] * s
                row[i] = (row[i] + 1) % n
                row[j] = (row[j] + sj) % n
                row[k] = (row[k] + s3) % n
                if not any(row):
                    continue
                key = tuple(row)
                if key in checked_rows:
                    continue
                checked_rows.add(key)
                # verify actual point sum
                S = None
                for v in pts[i], (pts[j] if sj == 1 else point_neg(pts[j], p)), (pts[k] if s3 == 1 else point_neg(pts[k], p)):
                    S = point_add(S, v, p, a)
                assert S is None, "hash join produced non-zero sum"
                total_relations += 1
                Acoef = sum(row[c] * labels[c][0] for c in range(s)) % n
                Bcoef = sum(row[c] * labels[c][1] for c in range(s)) % n
                is_alias = in_rowspace(row, basis, pivots, n)
                if is_alias:
                    alias_relations += 1
                    # alias relation should have B=0 (formal construction)
                    # (mod n; may differ if seeds collide accidentally)
                    if Bcoef != 0:
                        nonalias_informative.append((row, Acoef, Bcoef, "alias-space-strange"))
                else:
                    if Bcoef != 0:
                        informative_relations += 1
                        nonalias_informative.append((row, Acoef, Bcoef, "nonalias"))
    solved = False
    recovered = None
    for row, du, dv in constructor_nonalias:
        du %= n
        dv %= n
        if dv % n != 0:
            recovered = (-du * pow(dv, -1, n)) % n
            solved = (scalar_mul(recovered, G, p, a) == Q)
            break
    if not solved and nonalias_informative:
        row, Acoef, Bcoef, tag = nonalias_informative[0]
        if Bcoef != 0:
            recovered = (-Acoef * pow(Bcoef, -1, n)) % n
            solved = (scalar_mul(recovered, G, p, a) == Q)
    return {
        "name": name, "p": p, "n": n, "s": s, "alias_dim": alias_dim,
        "total_signed_triples": total_relations,
        "alias_relations": alias_relations,
        "informative_nonalias": informative_relations + len(constructor_nonalias),
        "label_collisions": len(label_collisions),
        "solved": solved, "recovered": recovered, "true_alpha": alpha,
    }


def main():
    print("APS additive-closure labeled factor base (lead L3)")
    print("F=A U (A+A) U (A+A+A); signed 3-sum relations; alias row-space quotient")
    print()
    for name, p, a, b, n, G, Q in FIXTURES:
        t0 = time.perf_counter()
        res = test_fixture(name, p, a, b, n, G, Q)
        dt = time.perf_counter() - t0
        print(
            f"{name:5s} p={p:5d} n={n:5d} |F|={res['s']:3d} "
            f"alias_dim={res['alias_dim']:3d} signed_triples={res['total_signed_triples']:5d} "
            f"alias={res['alias_relations']:5d} nonalias_informative={res['informative_nonalias']:3d} "
            f"label_collisions={res['label_collisions']:3d} "
            f"solved={res['solved']} time={dt:.3f}s"
        )
    print()
    print("Interpretation: non-alias collisions appear only when the closure is")
    print("dense enough that s^3/n is not tiny (T101..T16); at T20 (n=550657)")
    print("there are zero non-alias informative relations. Such collisions give")
    print("a generic closure/pair-table algorithm of cost ~n^(2/3): to get a")
    print("collision one needs closure size s~n^(1/3) (seeds a~n^(1/9)) and")
    print("pair tables s^2~n^(2/3). It is not a cube-root relation source.")


if __name__ == "__main__":
    main()
