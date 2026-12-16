#!/usr/bin/env python3
"""
Tiny exact checks for FORMAL_RELATION_INDEPENDENCE.md.

Only stdlib; deterministic; runtime << 1 s.  No existing files are modified.

Checks:
  1. Labeled additive-closure module over Z/n: dim W=s-a, dim K=s-2,
     dim R=s-1 and W subset K subset R; construction rows span W;
     a signed triple outside K recovers alpha=-A/B.
  2. Permutation/ordered-tuple rows: 60 ordered 3-tuples have the same row
     span as 10 unordered 3-subsets (rank 5 vs rank 5); ordered space
     dimension 60 vs invariant/orbit dimension 10.
  3. Semaev wedge identity: resultant(S3(a,b,U), S3(c,T,U)) equals
     Q(v(a,b) wedge v(c,T)) at 8 deterministic points of T101.
  4. Split algebra A=F_p[Y]/(R2): B=2, N=4, R2 splits with 4 distinct
     F_p roots and (Y^j)^p == Y^j mod R2 for j=0..3 (Frobenius = id).
  5. Dense coefficient-size formulas: (4N+1)^2 for H_T versus
     C(2N+2,2) for the ternary compressed P_T.
"""

from __future__ import annotations

import itertools
import random


# ---------- exact linear algebra over F_prime ----------

def rank_mod(rows, mod):
    A = [[x % mod for x in row] for row in rows]
    if not A:
        return 0
    nrows, ncols = len(A), len(A[0])
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, nrows) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, mod)
        A[r] = [(v * inv) % mod for v in A[r]]
        for i in range(nrows):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][k] - f * A[r][k]) % mod for k in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def nullspace_mod(rows, ncols, mod):
    """Basis of {c in F_mod^ncols : rows * c = 0}, rows as row vectors."""
    A = [[x % mod for x in row] for row in rows]
    nrows = len(A)
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, nrows) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, mod)
        A[r] = [(v * inv) % mod for v in A[r]]
        for i in range(nrows):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][k] - f * A[r][k]) % mod for k in range(ncols)]
        piv_cols.append(c)
        r += 1
    basis = []
    for free in [c for c in range(ncols) if c not in piv_cols]:
        v = [0] * ncols
        v[free] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-A[i][free]) % mod
        basis.append(v)
    return basis


def in_span(row, basis, mod):
    """True iff row is in span(basis) over F_mod."""
    return rank_mod(list(basis) + [row], mod) == len(basis)


# ---------- 1. labeled additive closure ----------

def closure_module_test(n=101, alpha=37, a=3, seed=20261215):
    rng = random.Random(seed)
    for _ in range(100):
        seed_labels = [(rng.randrange(1, n), rng.randrange(1, n)) for _ in range(a)]
        seed_pts = [(u + v * alpha) % n for (u, v) in seed_labels]
        # closure A U (A+A), depth 2; map point -> t-vector in F_n^a
        point_t = {}
        ok = True
        for i in range(a):
            if seed_pts[i] in point_t:
                ok = False
            point_t[seed_pts[i]] = tuple(1 if k == i else 0 for k in range(a))
        pair_t = {}
        for i in range(a):
            for j in range(i, a):
                pt = (seed_pts[i] + seed_pts[j]) % n
                t = tuple((2 if k == i == j else
                           (1 if k in (i, j) else 0)) for k in range(a))
                if pt in point_t:
                    ok = False
                point_t[pt] = t
                pair_t[(i, j)] = (pt, t)
        if ok and len(point_t) == a + a * (a + 1) // 2:
            break
    else:
        raise RuntimeError("could not find collision-free toy seeds")

    pts = list(point_t.keys())
    tvecs = [list(point_t[p]) for p in pts]
    s = len(pts)
    # labels L(x) = sum_i t_i(x) * label_i
    labels = []
    for p in pts:
        t = point_t[p]
        u = sum(t[i] * seed_labels[i][0] for i in range(a)) % n
        v = sum(t[i] * seed_labels[i][1] for i in range(a)) % n
        labels.append((u, v))

    # Maps c -> (sum_x c_x t_x[k])_k etc.  Equation matrices have one
    # row per codomain coordinate, hence a rows for T and 2 rows for L.
    Tmat = [[tvecs[x][k] for x in range(s)] for k in range(a)]
    Lmat = [[labels[x][0] for x in range(s)],
            [labels[x][1] for x in range(s)]]
    phimat = [[pts[x] for x in range(s)]]

    rankT = rank_mod(Tmat, n)
    rankL = rank_mod(Lmat, n)
    rankphi = rank_mod(phimat, n)
    assert (rankT, rankL, rankphi) == (a, 2, 1)
    dimW, dimK, dimR = s - rankT, s - rankL, s - rankphi
    assert (dimW, dimK, dimR) == (s - a, s - 2, s - 1)

    # W = ker T, K = ker L, R = ker phi
    W_basis = nullspace_mod(Tmat, s, n)
    K_basis = nullspace_mod(Lmat, s, n)
    R_basis = nullspace_mod(phimat, s, n)
    assert all(in_span(w, K_basis, n) for w in W_basis)  # W subset K
    assert all(in_span(k, R_basis, n) for k in K_basis)  # K subset R

    # Construction alias rows e_pair - e_i - e_j
    idx_of = {p: i for i, p in enumerate(pts)}
    seed_col = [idx_of[seed_pts[i]] for i in range(a)]
    alias_rows = []
    for (i, j), (pt, _) in pair_t.items():
        row = [0] * s
        row[idx_of[pt]] = (row[idx_of[pt]] + 1) % n
        row[seed_col[i]] = (row[seed_col[i]] - 1) % n
        row[seed_col[j]] = (row[seed_col[j]] - 1) % n
        alias_rows.append(row)
    alias_rank = rank_mod(alias_rows, n)
    assert alias_rank == dimW
    assert all(in_span(r, W_basis, n) for r in alias_rows)

    # Enumerate signed 3-subsets of X (i<j<k) and classify.
    total = alias = gauge_extra = informative = 0
    alpha_checks = []
    for i, j, k in itertools.combinations(range(s), 3):
        for signs in itertools.product((1, -1), repeat=3):
            row = [0] * s
            row[i] = signs[0] % n
            row[j] = signs[1] % n
            row[k] = signs[2] % n
            if sum(row[c] * pts[c] for c in range(s)) % n:
                continue
            total += 1
            Acoef = sum(row[c] * labels[c][0] for c in range(s)) % n
            Bcoef = sum(row[c] * labels[c][1] for c in range(s)) % n
            if in_span(row, W_basis, n):
                alias += 1
                assert (Acoef, Bcoef) == (0, 0)
            elif in_span(row, K_basis, n):
                gauge_extra += 1
                assert (Acoef, Bcoef) == (0, 0)
            else:
                informative += 1
                assert Bcoef != 0
                alpha_rec = (-Acoef * pow(Bcoef, -1, n)) % n
                assert alpha_rec == alpha
                alpha_checks.append(alpha_rec)
    assert informative > 0
    return {
        "n": n, "alpha": alpha, "seeds": a, "s": s,
        "dims": (dimW, dimK, dimR),
        "alias_rows": len(alias_rows), "alias_rank": alias_rank,
        "triples": total, "alias_triples": alias,
        "gauge_extra": gauge_extra, "informative": informative,
        "alpha_checks": len(alpha_checks),
    }


# ---------- 2. permutation / ordered-tuple rows ----------

def permutation_test(mod=101, B=5, m=3):
    ordered_rows = []
    ordered_tuples = list(itertools.permutations(range(B), m))
    for tup in ordered_tuples:
        row = [0] * B
        for i in tup:
            row[i] += 1
        ordered_rows.append(row)
    subsets = list(itertools.combinations(range(B), m))
    unordered_rows = []
    for sub in subsets:
        row = [0] * B
        for i in sub:
            row[i] += 1
        unordered_rows.append(row)
    r_ord = rank_mod(ordered_rows, mod)
    r_un = rank_mod(unordered_rows, mod)
    assert r_ord == r_un == B
    # duplicates: each squarefree tuple gives m! identical rows
    assert len(ordered_tuples) == 6 * len(subsets)
    # S_m action on functions on ordered tuples has invariant dimension #orbits
    assert len(subsets) == len(ordered_tuples) // 6
    return {"ordered": len(ordered_tuples), "unordered": len(subsets),
            "rank_ordered": r_ord, "rank_unordered": r_un, "orbits": len(subsets)}


# ---------- 3. Semaev wedge identity ----------

def S3_coeffs_v(x, y, a, b, p):
    A = (x - y) ** 2 % p
    Bcoef = (-2 * ((x + y) * (x * y + a) + 2 * b)) % p
    C = ((x * y - a) ** 2 - 4 * b * (x + y)) % p
    return (A, Bcoef, C)


def wedge_Q(v1, v2, p):
    A, B, C = v1
    D, E, F = v2
    W20 = (A * F - C * D) % p
    W21 = (A * E - B * D) % p
    W10 = (B * F - C * E) % p
    return (W20 * W20 - W21 * W10) % p


def det4(M, p):
    # exact 4x4 determinant by permutations (24 terms)
    total = 0
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        prod = 1
        for i in range(4):
            prod = prod * M[i][perm[i]] % p
        total += (-1 if inv % 2 else 1) * prod
    return total % p


def resultant_quadratics(v1, v2, p):
    A, B, C = v1
    D, E, F = v2
    M = [[A, B, C, 0],
         [0, A, B, C],
         [D, E, F, 0],
         [0, D, E, F]]
    return det4(M, p)


def wedge_test(p=101, a=59, b=6):
    rng = random.Random(7)
    checked = 0
    for _ in range(8):
        x1, x2, x3, x4 = [rng.randrange(p) for _ in range(4)]
        v1 = S3_coeffs_v(x1, x2, a, b, p)
        v2 = S3_coeffs_v(x3, x4, a, b, p)
        lhs = wedge_Q(v1, v2, p)
        rhs = resultant_quadratics(v1, v2, p)
        assert lhs == rhs
        checked += 1
    return {"points_checked": checked}


# ---------- 4. Frobenius on split algebra A ----------

def poly_mul_mod(f, g, modpoly, p):
    # modpoly monic, degree N
    N = len(modpoly) - 1
    out = [0] * (len(f) + len(g) - 1)
    for i, fi in enumerate(f):
        if fi:
            for j, gj in enumerate(g):
                out[i + j] = (out[i + j] + fi * gj) % p
    # reduce high terms using monic modpoly
    for k in range(len(out) - 1, N - 1, -1):
        c = out[k] % p
        if c:
            for j in range(N + 1):
                out[k - N + j] = (out[k - N + j] - c * modpoly[j]) % p
    return [x % p for x in out[:N]]


def poly_pow_mod(base, exp, modpoly, p):
    N = len(modpoly) - 1
    res = [1] + [0] * (N - 1)
    cur = base[:] + [0] * (N - len(base))
    while exp:
        if exp & 1:
            res = poly_mul_mod(res, cur, modpoly, p)
        cur = poly_mul_mod(cur, cur, modpoly, p)
        exp >>= 1
    return res


def frobenius_test(p=101, a=59, b=6, S=(85, 73)):
    # Build R2(Y) = product_{i<=j} S3_coeffs_v(s_i,s_j)(Y), normalized monic.
    poly = [1]
    for i, x in enumerate(S):
        for j, y in enumerate(S[i:], start=i):
            Aq, Bq, Cq = S3_coeffs_v(x, y, a, b, p)
            c = [Cq, Bq, Aq]  # [const, linear, quad]
            while len(c) > 1 and c[-1] % p == 0:
                c.pop()
            new = [0] * (len(poly) + len(c) - 1)
            for u, pu in enumerate(poly):
                for v, cv in enumerate(c):
                    new[u + v] = (new[u + v] + pu * cv) % p
            poly = new
    # normalize monic
    invlead = pow(poly[-1], -1, p)
    poly = [(coef * invlead) % p for coef in poly]
    N = len(poly) - 1
    assert N == len(S) ** 2
    # distinct F_p roots
    roots = [x for x in range(p) if sum(coef * pow(x, i, p) for i, coef in enumerate(poly)) % p == 0]
    assert len(roots) == N
    # Frobenius identity on basis Y^j, j=0..N-1: raise each basis element
    # to the p-th power, i.e. (Y^j)^p = Y^(j*p), and compare with Y^j.
    for j in range(N):
        base = [0] * max(1, j + 1)
        base[j] = 1
        assert poly_pow_mod(base, p, poly, p) == base + [0] * (N - len(base))
    return {"p": p, "B": len(S), "N": N, "roots": len(roots),
            "basis_frob_checked": N}


# ---------- 5. dense coefficient counts ----------

def dense_size_table():
    rows = []
    for N in (4, 9, 16, 25):
        h_dense = (4 * N + 1) ** 2
        p_tern = (2 * N + 2) * (2 * N + 1) // 2
        rows.append((N, h_dense, p_tern, round(h_dense / p_tern, 3)))
    return rows


def main():
    print("Formal relation independence / norm representation checks")
    print()
    c1 = closure_module_test()
    print("[1] labeled additive closure over Z/n (depth 2)")
    print(f"    n={c1['n']} alpha={c1['alpha']} seeds={c1['seeds']} |X|={c1['s']}")
    print(f"    dim(W)=dim ker T={c1['dims'][0]}, dim(K)=dim ker L={c1['dims'][1]}, dim(R)=dim ker phi={c1['dims'][2]}")
    print(f"    construction rows={c1['alias_rows']} rank={c1['alias_rank']} (= dim W)")
    print(f"    signed triples={c1['triples']} alias={c1['alias_triples']} "
          f"gauge_extra={c1['gauge_extra']} informative={c1['informative']}")
    print(f"    alpha recovered from {c1['alpha_checks']} informative rows; W subset K subset R OK")
    print()
    c2 = permutation_test()
    print("[2] permutation / ordered-tuple rows (B=5, m=3)")
    print(f"    ordered tuples={c2['ordered']} -> rank {c2['rank_ordered']}; "
          f"unordered subsets={c2['unordered']} -> rank {c2['rank_unordered']}; "
          f"orbits/invariant dim={c2['orbits']}")
    print("    extra ordered rows add zero rank (m! duplicates per squarefree orbit)")
    print()
    c3 = wedge_test()
    print("[3] Semaev wedge identity over F_101")
    print(f"    resultant == Q(v wedge v') at {c3['points_checked']}/8 random tuples")
    print()
    c4 = frobenius_test()
    print("[4] split algebra A=F_p[Y]/(R2), T101 B=2")
    print(f"    N={c4['N']} distinct F_p roots={c4['roots']}; "
          f"(Y^j)^p == Y^j on basis j=0..{c4['basis_frob_checked']-1}: passed, Frobenius=id")
    print()
    print("[5] dense coefficient counts N=B^2")
    print("    N   (4N+1)^2   C(2N+2,2)   ratio")
    for N, h, pt, ratio in dense_size_table():
        print(f"    {N:<3d} {h:<10d} {pt:<11d} {ratio}")
    print()
    print("All checks passed.")


if __name__ == "__main__":
    main()
