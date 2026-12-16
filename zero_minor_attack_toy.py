#!/usr/bin/env python3
"""Exact tiny toy for Mahalanobis arXiv:2607.09814v2 (zero-minor / signature attack).

Curve: E: y^2 = x^3 + 2 over F_13, #E(F_13)=19 (prime, so E is cyclic).
Degree n'=2 (even), l=3n'=6, m=l'=l/2=3, 2l=12 distinct points.
The field is F_13 while the group order is p=19, so 1/q and 1/p are
distinguishable in the probability tests.

Everything is exact integer arithmetic; stdlib only.
"""
from __future__ import annotations

import itertools
import math
import random
import sys
import time
from collections import Counter

Q = 13
A_CURVE = 0
B_CURVE = 2
P_ORDER = 19
N_PRIME = 2
L = 3 * N_PRIME          # 6
M_HALF = L // 2          # 3
DLP_M = 7                # fixed target Q = 7P
SEED = 20261215


# ----------------------------- F_q linear algebra -----------------------------
def inv_mod(a, mod):
    return pow(a % mod, -1, mod)


def mat_copy(A):
    return [row[:] for row in A]


def transpose(A):
    return [list(col) for col in zip(*A)] if A else []


def mat_mul(A, B, q):
    if not A or not B:
        return []
    n, k, m = len(A), len(B), len(B[0])
    out = [[0] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(m):
                    out[i][j] = (out[i][j] + a * Bt[j]) % q
    return out


def mat_vec(A, v, q):
    return [sum(a * b for a, b in zip(row, v)) % q for row in A]


def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def rref(A, q, want_transform=False):
    """RREF over F_q. Returns (R, pivots, rank) or with U (U*A=R)."""
    R = mat_copy(A)
    rows = len(R)
    cols = len(R[0]) if rows else 0
    U = eye(rows) if want_transform else None
    pivots = []
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if R[i][c] % q), None)
        if piv is None:
            continue
        if piv != r:
            R[r], R[piv] = R[piv], R[r]
            if U is not None:
                U[r], U[piv] = U[piv], U[r]
        iv = inv_mod(R[r][c], q)
        R[r] = [(x * iv) % q for x in R[r]]
        if U is not None:
            U[r] = [(x * iv) % q for x in U[r]]
        for i in range(rows):
            if i != r and R[i][c] % q:
                f = R[i][c] % q
                R[i] = [(x - f * y) % q for x, y in zip(R[i], R[r])]
                if U is not None:
                    U[i] = [(x - f * y) % q for x, y in zip(U[i], U[r])]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    if want_transform:
        return R, pivots, r, U
    return R, pivots, r


def rank(A, q):
    if not A or not A[0]:
        return 0
    return rref(A, q)[2]


def nullspace(A, q):
    """Basis rows for {x: A x = 0}."""
    if not A:
        return []
    cols = len(A[0])
    R, pivots, r = rref(A, q)
    pset = set(pivots)
    free = [c for c in range(cols) if c not in pset]
    basis = []
    for f in free:
        v = [0] * cols
        v[f] = 1
        for i, p in enumerate(pivots):
            v[p] = (-R[i][f]) % q
        basis.append(v)
    return basis


def det(A, q):
    n = len(A)
    if n == 0:
        return 1
    R = [row[:] for row in A]
    sign = 1
    ans = 1
    for c in range(n):
        piv = next((i for i in range(c, n) if R[i][c] % q), None)
        if piv is None:
            return 0
        if piv != c:
            R[c], R[piv] = R[piv], R[c]
            sign = -sign
        pv = R[c][c] % q
        ans = (ans * pv) % q
        iv = inv_mod(pv, q)
        for i in range(c + 1, n):
            if R[i][c] % q:
                f = (R[i][c] * iv) % q
                for j in range(c, n):
                    R[i][j] = (R[i][j] - f * R[c][j]) % q
    return (ans * sign) % q


def inverse(A, q):
    n = len(A)
    aug = [A[i][:] + eye(n)[i] for i in range(n)]
    R, pivots, r = rref(aug, q)
    if r < n or pivots[:n] != list(range(n)):
        return None
    return [row[n:] for row in R]


def normalize(v, q):
    for x in v:
        if x % q:
            iv = inv_mod(x, q)
            return [(y * iv) % q for y in v]
    return None


def columns(A, idxs):
    return [[A[i][j] for j in idxs] for i in range(len(A))]


# ------------------------------- elliptic curve -------------------------------
def ec_add(P, Qp, q=Q, a=A_CURVE):
    if P is None:
        return Qp
    if Qp is None:
        return P
    x1, y1 = P
    x2, y2 = Qp
    if x1 == x2 and (y1 + y2) % q == 0:
        return None
    if P == Qp:
        lam = ((3 * x1 * x1 + a) * inv_mod(2 * y1, q)) % q
    else:
        lam = ((y2 - y1) * inv_mod(x2 - x1, q)) % q
    x3 = (lam * lam - x1 - x2) % q
    y3 = (lam * (x1 - x3) - y1) % q
    return (x3, y3)


def ec_neg(P, q=Q):
    if P is None:
        return None
    return (P[0], (-P[1]) % q)


def ec_mul(k, P, q=Q, a=A_CURVE):
    k %= P_ORDER
    R = None
    X = P
    while k:
        if k & 1:
            R = ec_add(R, X, q, a)
        X = ec_add(X, X, q, a)
        k >>= 1
    return R


def enumerate_curve(q=Q, a=A_CURVE, b=B_CURVE):
    pts = [None]
    for x in range(q):
        rhs = (x * x * x + a * x + b) % q
        for y in range(q):
            if y * y % q == rhs:
                pts.append((x, y))
    return pts


def degree_monomials(n):
    return [(i, j, n - i - j) for i in range(n, -1, -1) for j in range(n - i, -1, -1)]


def eval_monomials(pt, monomials, q=Q):
    if pt is None:
        # O = (0:1:0)
        return [1 if (i == 0 and j == n and k == 0) else 0
                for (i, j, k) in monomials for n in [sum((i, j, k))]]
    x, y = pt
    return [(pow(x, i, q) * pow(y, j, q)) % q for (i, j, k) in monomials]


# ------------------------------- toy construction -----------------------------
class Instance:
    pass


def build_instance(rng, nP, nQ, pts_P, pts_Q):
    """nP, nQ: lists of l scalars. pts_P[i]=nP_i P, pts_Q[j]=-nQ_j Q."""
    ins = Instance()
    ins.nP = list(nP)
    ins.nQ = list(nQ)
    ins.pts_P = list(pts_P)
    ins.pts_Q = list(pts_Q)
    monomials = degree_monomials(N_PRIME)
    ins.monomials = monomials
    ins.point_exps_P = [x % P_ORDER for x in nP]                 # n_i
    ins.point_exps_Q = [(-DLP_M * x) % P_ORDER for x in nQ]      # -m n_j
    pts = pts_P + pts_Q
    ins.points = pts
    M = [eval_monomials(p, monomials, Q) for p in pts]
    ins.M = M
    ins.rankM = rank(M, Q)
    Kraw = nullspace(transpose(M), Q)           # l x 2l
    ins.Kraw = Kraw
    ins.Qblock = columns(Kraw, list(range(L, 2 * L)))
    U = inverse(ins.Qblock, Q)
    if U is None:
        return None
    K = mat_mul(U, Kraw, Q)                      # [A | I_l]
    # sanity
    assert mat_mul(K, M, Q) == [[0] * len(M[0]) for _ in range(L)]
    assert columns(K, list(range(L, 2 * L))) == eye(L)
    ins.K = K
    ins.A = columns(K, list(range(L)))
    # column metadata 0..2l-1: P columns 0..l-1, standard sparse Q columns l..2l-1
    meta = []
    for a in range(L):
        meta.append(dict(kind="P", pidx=a, ncoef=nP[a], point_exp=ins.point_exps_P[a],
                         point=pts_P[a], col=a))
    for s in range(L):
        # K = [A | I_l]: sparse column l+s is e_s and belongs to Q_s.
        j = s
        meta.append(dict(kind="Q", qidx=j, srow=s, ncoef=nQ[j], point_exp=ins.point_exps_Q[j],
                         point=pts_Q[j], col=L + s))
    ins.meta = meta
    return ins


def sample_instance(rng):
    """Sample 12 distinct points with Q-block invertible. Returns (instance, tries)."""
    all_pts = [p for p in enumerate_curve() if p is not None]
    tries = 0
    while True:
        tries += 1
        vals = rng.sample(range(1, P_ORDER), 2 * L)
        nP = vals[:L]
        nQ = vals[L:]
        pts_P = [ec_mul(n, GEN) for n in nP]
        pts_Q = [ec_mul((-DLP_M * n) % P_ORDER, GEN) for n in nQ]
        if len(set(pts_P + pts_Q)) != 2 * L or None in pts_P or None in pts_Q:
            continue
        ins = build_instance(rng, nP, nQ, pts_P, pts_Q)
        if ins is None:
            continue
        return ins, tries


# ------------------------------- recovery helpers -----------------------------
def recover_from_support(ins, supp_cols):
    """Use Bezout: a zero maximal minor with support T gives sum_{p in T} p = O."""
    sp = sum(ins.meta[c]["ncoef"] for c in supp_cols if ins.meta[c]["kind"] == "P") % P_ORDER
    sq = sum(ins.meta[c]["ncoef"] for c in supp_cols if ins.meta[c]["kind"] == "Q") % P_ORDER
    expsum = sum(ins.meta[c]["point_exp"] for c in supp_cols) % P_ORDER
    if expsum != 0:
        return None, (sp, sq, expsum)
    if sq == 0:
        return None, (sp, sq, expsum)
    return (sp * inv_mod(sq, P_ORDER)) % P_ORDER, (sp, sq, expsum)


def from_Rbig(ins, a, Rbig):
    """Rbig: m-subset of K0 rows = columns of B; returns zero-max-minor S and support T."""
    a = list(a)
    R = set(Rbig)
    # K=[A|I_l]: zero max minor columns are dense P columns a plus sparse
    # columns l+s (Q_s) for s not in Rbig.
    S = list(a) + [L + s for s in range(L) if s not in R]
    T = [c for c in range(2 * L) if c not in set(S)]
    return sorted(S), sorted(T)


def check_Rbig(ins, a, Rbig):
    """Verify the zero max minor of K0 associated with (a,Rbig) and recover m.

    zero_ok means det=0 and the support sum is O (a genuine zero minor).
    mrec is None when sum_Q = 0 mod p (an uninformative zero minor).
    """
    S, T = from_Rbig(ins, a, Rbig)
    dval = det(columns(ins.K, S), Q) if len(S) == L else 1
    mrec, info = recover_from_support(ins, T)
    zero_ok = (dval == 0 and info[2] == 0)
    return zero_ok, dval, mrec, S, T, info


# ------------------------------- reduction (paper) ----------------------------
def reduce_for_a(ins, a):
    """First (recursive) step: B=K0[:,a]^T -> K1=[C|I_m]."""
    B = transpose(columns(ins.K, a))    # m x l
    rb = rank(B, Q)
    if rb < M_HALF:
        return dict(kind="B_rank_drop", B=B, C=None, U=None)
    last = columns(B, list(range(M_HALF, L)))
    if det(last, Q) == 0:
        return dict(kind="block_singular", B=B, C=None, U=None)
    U = inverse(last, Q)
    C = mat_mul(U, columns(B, list(range(M_HALF))), Q)
    K1 = [C[i] + eye(M_HALF)[i] for i in range(M_HALF)]
    assert mat_mul(U, B, Q) == K1
    return dict(kind="ok", B=B, C=C, U=U)


def paper_signature_from_rref(col, T, q):
    """Signature as defined in paper Theorem 3 (RREF of stack(H^T,T^T))."""
    m = len(col)
    H = nullspace(transpose([[x] for x in col]), q)   # (m-1) x m
    Ht = transpose(H)
    Tt = transpose(T)
    U = [Ht[i] + Tt[i] for i in range(m)]              # m x (m-1+d)
    R, piv, r = rref(U, q)
    s = [0] * len(T[0])
    for row in R:
        if all(x % q == 0 for x in row[:m - 1]):
            s = row[m - 1:]
    return normalize(s, q)


def determine_for_a(ins, a, d=2, want_Rbig_on_success_only=True):
    """Run determine step for fixed a, defect d. Returns result dict."""
    red = reduce_for_a(ins, a)
    res = dict(a=tuple(a), d=d, red_kind=red["kind"], success=False, method=None,
               recovered=None, Rbig=None, b=None, sigma=None, details={})
    if red["kind"] == "block_singular":
        Rbig = tuple(range(M_HALF, L))
        ok, dv, mrec, S, T, info = check_Rbig(ins, a, Rbig)
        assert ok
        res.update(success=True, method="block_singular", Rbig=Rbig, recovered=mrec,
                   details=dict(detK=dv, ok=ok, S=S, T=T, info=info))
        return res
    if red["kind"] == "B_rank_drop":
        B = red["B"]
        for Rbig in itertools.combinations(range(L), M_HALF):
            if det(columns(B, list(Rbig)), Q) == 0:
                ok, dv, mrec, S, T, info = check_Rbig(ins, a, Rbig)
                assert ok
                res.update(success=True, method="B_rank_drop", Rbig=Rbig, recovered=mrec,
                           details=dict(detK=dv, ok=ok, S=S, T=T, info=info))
                return res
        raise AssertionError("B rank drop without zero m-minor")
    C = red["C"]
    B = red["B"]
    # Optional check of the simplified signature T*c vs paper RREF signature
    res["details"]["reduction_checks"] = 0
    for b in itertools.combinations(range(M_HALF), M_HALF - d):
        Mmat = columns(C, list(b))
        if rank(Mmat, Q) < M_HALF - d:
            # M itself dependent -> b plus any d sparse columns gives zero m-minor
            labels = list(b) + [M_HALF + s for s in range(d)]
            if len(set(labels)) != M_HALF:
                labels = list(b) + [M_HALF + s for s in range(M_HALF) if M_HALF + s not in b][:d]
            Rbig = tuple(sorted(labels))
            ok, dv, mrec, S, T, info = check_Rbig(ins, a, Rbig)
            assert ok
            res.update(success=True, method="M_rank_drop", b=tuple(b), Rbig=Rbig,
                       recovered=mrec, details=dict(detK=dv, ok=ok, S=S, T=T, info=info))
            return res
        T = eye(M_HALF) if len(b) == 0 else nullspace(transpose(Mmat), Q)
        if len(T) != d:
            res["details"].setdefault("non_general_T", []).append((b, len(T)))
            continue
        dense_comp = [j for j in range(M_HALF) if j not in b]
        # D rows: dense complement columns, then sparse columns 0..m-1
        labels = [("dense", j) for j in dense_comp] + [("sparse", s) for s in range(M_HALF)]
        raw = []
        for j in dense_comp:
            raw.append(mat_vec(T, [C[i][j] for i in range(M_HALF)], Q))
        for s in range(M_HALF):
            raw.append([T[i][s] for i in range(d)])
        # Verify T*c == normalized RREF signature for two rows (full is cheap for m=3)
        if not res["details"].get("sig_formula_checked"):
            for idx in range(min(4, len(labels))):
                if labels[idx][0] == "dense":
                    colvec = [C[i][labels[idx][1]] for i in range(M_HALF)]
                else:
                    colvec = [1 if i == labels[idx][1] else 0 for i in range(M_HALF)]
                s1 = normalize(raw[idx], Q)
                s2 = paper_signature_from_rref(colvec, T, Q)
                assert s1 == s2, (b, idx, s1, s2)
            res["details"]["sig_formula_checked"] = True
        # Enumerate (d-1)-subsets of D rows
        seen = {}
        Nrows = len(raw)
        for x in itertools.combinations(range(Nrows), d - 1):
            X = [raw[i] for i in x]
            rx = rank(X, Q)
            if rx < d - 1:
                # dependent (d-1) rows -> extend by any extra row to a zero d-minor
                extra = next(i for i in range(Nrows) if i not in x)
                Gamma = tuple(sorted(list(x) + [extra]))
                Rbig = tuple(sorted(list(b) + [
                    (labels[i][1] if labels[i][0] == "dense" else M_HALF + labels[i][1])
                    for i in Gamma]))
                ok, dv, mrec, S, Tt, info = check_Rbig(ins, a, Rbig)
                assert ok
                res.update(success=True, method="sig_rank_deficient", b=tuple(b), Rbig=Rbig,
                           recovered=mrec, sigma=Gamma,
                           details=dict(detK=dv, ok=ok, S=S, T=Tt, rank_x=rx, x=x, info=info))
                return res
            ker = nullspace(X, Q)
            assert len(ker) == 1
            v = tuple(normalize(ker[0], Q))
            if v in seen:
                prev = seen[v]
                union = sorted(set(prev) | set(x))
                Gamma = tuple(union[:d])   # any d rows from union lie in v^\perp
                Rbig = tuple(sorted(list(b) + [
                    (labels[i][1] if labels[i][0] == "dense" else M_HALF + labels[i][1])
                    for i in Gamma]))
                ok, dv, mrec, S, Tt, info = check_Rbig(ins, a, Rbig)
                assert ok
                res.update(success=True, method="sig_duplicate", b=tuple(b), Rbig=Rbig,
                           recovered=mrec, sigma=Gamma,
                           details=dict(detK=dv, ok=ok, S=S, T=Tt, x_prev=prev, x=x,
                                        union_size=len(union), vector=v, info=info))
                return res
            seen[v] = x
    return res


# ------------------------------- diagnostics ----------------------------------
def structural_checks(ins):
    """All C(2l,l) maximal minors vs. Bezout point sums."""
    out = dict(total=0, zero=0, mismatch=0, zero_by_k=Counter(), recover_ok=0,
               recover_fail=0, no_info=0, zero_by_pq=Counter(), dense_zero_entries=0,
               min_weight_issue=0)
    out["dense_zero_entries"] = sum(1 for row in ins.A for x in row if x % Q == 0)
    allcols = set(range(2 * L))
    for S in itertools.combinations(range(2 * L), L):
        out["total"] += 1
        iszero = det(columns(ins.K, list(S)), Q) == 0
        T = sorted(allcols - set(S))
        sumzero = sum(ins.meta[c]["point_exp"] for c in T) % P_ORDER == 0
        if iszero != sumzero:
            out["mismatch"] += 1
        if not iszero:
            continue
        out["zero"] += 1
        kdense = sum(1 for c in S if c < L)
        np = sum(1 for c in T if ins.meta[c]["kind"] == "P")
        nq = L - np
        out["zero_by_k"][kdense] += 1
        out["zero_by_pq"][(np, nq)] += 1
        mrec, info = recover_from_support(ins, T)
        sp, sq, ex = info
        if ex != 0:
            out["recover_fail"] += 1
        elif sq == 0:
            out["no_info"] += 1
        elif mrec == DLP_M:
            out["recover_ok"] += 1
        else:
            out["recover_fail"] += 1
    return out


def entry_zero_rows(ins):
    """Rows with a zero in dense part A; returns row info and check if they solve."""
    rows = []
    for i in range(L):
        zeros = [j for j in range(L) if ins.A[i][j] % Q == 0]
        if zeros:
            # support of row i of K=[A|I_l]
            supp = [j for j in range(L) if ins.A[i][j] % Q != 0] + [L + i]
            mrec, info = recover_from_support(ins, supp)
            rows.append((i, zeros, len(supp), info[2], mrec == DLP_M))
    return rows


def covered_counts(ins, a, d):
    """Exact counts of sum-zero Rbig subsets, total and algorithm-covered."""
    a = list(a)
    acomp = [i for i in range(L) if i not in set(a)]
    sumP = sum(ins.nP[i] for i in acomp) % P_ORDER
    total_zero = 0
    covered_zero = 0
    covered_total = 0
    for Rbig in itertools.combinations(range(L), M_HALF):
        # With K=[A|I_l], the K0 rows in Rbig are the Q indices in Rbig.
        sumQ = sum(ins.nQ[s] for s in Rbig) % P_ORDER
        z = ((sumP - DLP_M * sumQ) % P_ORDER == 0)
        high = sum(1 for s in Rbig if s >= M_HALF)   # K1 sparse columns
        cov = high <= d
        if cov:
            covered_total += 1
            if z:
                covered_zero += 1
        if z:
            total_zero += 1
    return total_zero, covered_zero, covered_total


def main():
    global GEN
    rng = random.Random(SEED)
    t0 = time.time()
    print("=" * 78)
    print("ZERO-MINOR / SIGNATURE ATTACK TOY  (arXiv:2607.09814v2)")
    print("=" * 78)
    pts = enumerate_curve()
    print(f"Curve E: y^2 = x^3 + {A_CURVE}x + {B_CURVE} over F_{Q};  #E(F_{Q}) = {len(pts)} (prime p)")
    assert len(pts) == P_ORDER
    GEN = pts[1]
    print(f"Generator P = {GEN}; target Q = {DLP_M}P = {ec_mul(DLP_M, GEN)}")
    print(f"n' = {N_PRIME}, l = 3n' = {L}, l' = {M_HALF}, 2l = {2 * L} points, degree monomials = {math.comb(N_PRIME + 2, 2)}")
    print(f"field q={Q}, group order p={P_ORDER}, q != p:  linear algebra mod {Q}, point sums mod {P_ORDER}")
    print()

    # ---------- one fully inspected instance ----------
    ins = None
    tries_total = 0
    while True:
        ins, tr = sample_instance(rng)
        tries_total += tr
        if not entry_zero_rows(ins):
            break
    print("[A] Inspected instance with NO zero entry in the dense part A")
    print("    nP =", ins.nP)
    print("    nQ =", ins.nQ)
    print("    points (P_i then Q_j) =", ins.points)
    print("    rank(M) =", ins.rankM, "(expected l =", L, ")")
    print("    K = [A | I_l], A =")
    for row in ins.A:
        print("       ", row)
    print("    K[:, l:] = I_l verified; dense entries all nonzero:",
          all(x % Q for row in ins.A for x in row))
    st = structural_checks(ins)
    print("    Exact all-minors check (C(12,6)=924 subsets S):")
    print("      zero minors =", st["zero"], " mismatches vs sum(support)=O:", st["mismatch"])
    print("      zero minors by dense-part size k:", dict(sorted(st["zero_by_k"].items())))
    print("      zero-minor supports by (#P,#Q):", dict(sorted(st["zero_by_pq"].items())))
    print("      DLP recovered from all informative supports:", st["recover_ok"],
          " failed:", st["recover_fail"], " no-info (sum Q = 0):", st["no_info"])
    assert st["mismatch"] == 0 and st["recover_fail"] == 0
    # Show a concrete zero-minor -> DLP recovery, and anti-diagonal equivalence
    shown = 0
    for S in itertools.combinations(range(2 * L), L):
        T = tuple(sorted(set(range(2 * L)) - set(S)))
        mrec, info = recover_from_support(ins, list(T))
        if det(columns(ins.K, list(S)), Q) == 0 and mrec is not None and shown < 2:
            print(f"      example zero minor S={S} (k_P={sum(c < L for c in S)}), support T={T},")
            print(f"        sum q-point exponents mod p = {info[2]}, sum n_P={info[0]}, sum n_Q={info[1]}, recovered m={mrec}")
            shown += 1
    # Paper's anti-diagonal format: reverse last l columns
    dense_cols = columns(ins.K, list(range(L)))
    rev_sparse = columns(ins.K, list(range(2 * L - 1, L - 1, -1)))
    Kanti = [dense_cols[i] + rev_sparse[i] for i in range(L)]
    anti_ok = all(Kanti[i][L + j] == (1 if i + j == L - 1 else 0)
                  for i in range(L) for j in range(L))
    print("    Anti-diagonal format (last l columns reversed) verified:", anti_ok)
    # all a choices for inspected instance: signature algorithm exact equivalence
    print()
    print("[B] First reduction + signature/determine on all C(6,3)=20 choices of a")
    for d in (2, 3):
        succ = 0
        agree = 0
        methods = Counter()
        for a in itertools.combinations(range(L), M_HALF):
            tot_z, cov_z, cov_tot = covered_counts(ins, a, d)
            r = determine_for_a(ins, a, d=d)
            exp = (r["red_kind"] != "ok") or (cov_z > 0)
            assert r["success"] == exp, (a, d, r, cov_z)
            if r["success"]:
                succ += 1
                methods[r["method"]] += 1
                assert r["recovered"] in (DLP_M, None)
                ok, dv, mrec, S, T, info = check_Rbig(ins, a, r["Rbig"])
                assert ok, (a, r["Rbig"], dv, mrec, info)
            agree += 1
        print(f"    d={d}: zero-minor successes={succ}/20; algorithm==(reduction shortcut OR covered-sum-zero) for {agree}/20 a's; methods={dict(methods)}")
    print()

    # ---------- randomized exact statistics over all a ----------
    NTRIALS = 600
    print(f"[C] Randomized {NTRIALS} instances x all 20 choices of a (both d=2 and d=3)")
    stat = {}
    for d in (2, 3):
        stat[d] = dict(instance_success=0, a_tests=0, a_success=0, a_success_clean=0,
                       a_clean=0, mismatches=0, methods=Counter(), zero_sums=0,
                       cov_zero_sum=0, cov_total=0, shortcut=0, red_ok=0,
                       red_ok_success=0, red_ok_cov_success=0,
                       clean_red_ok=0, clean_red_ok_success=0,
                       uninformative=0, a_informative=0)
    stat_clean = {2: dict(a_tests=0, a_success=0), 3: dict(a_tests=0, a_success=0)}
    trials = 0
    total_draws = 0
    trials_with_entry_zero = 0
    structural_zero_sum = Counter()
    structural_mismatch = 0
    structural_checked = 0
    structural_recover_fail = 0
    structural_recover_ok = 0
    structural_noinfo = 0
    zero_entries_total = 0
    rankdrop_counts = Counter()
    t1 = time.time()
    while trials < NTRIALS:
        ins2, tr = sample_instance(rng)
        total_draws += tr
        trials += 1
        ez = entry_zero_rows(ins2)
        has_ez = len(ez) > 0
        if has_ez:
            trials_with_entry_zero += 1
            assert all(e[4] for e in ez), ("entry zero row did not solve", ez)
        zero_entries_total += len(ez)
        # all-minor structural checks on first 25 instances
        if structural_checked < 25:
            s2 = structural_checks(ins2)
            structural_mismatch += s2["mismatch"]
            structural_recover_fail += s2["recover_fail"]
            structural_recover_ok += s2["recover_ok"]
            structural_noinfo += s2["no_info"]
            structural_zero_sum[s2["zero"]] += 1
            structural_checked += 1
        for a in itertools.combinations(range(L), M_HALF):
            for d in (2, 3):
                tot_z, cov_z, cov_tot = covered_counts(ins2, a, d)
                r = determine_for_a(ins2, a, d=d)
                shortcut = r["red_kind"] != "ok"
                exp = shortcut or (cov_z > 0)
                if r["success"] != exp:
                    stat[d]["mismatches"] += 1
                    print("MISMATCH", a, d, tot_z, cov_z, cov_tot, r)
                stat[d]["a_tests"] += 1
                stat[d]["zero_sums"] += tot_z
                stat[d]["cov_zero_sum"] += cov_z
                stat[d]["cov_total"] += cov_tot
                if shortcut:
                    stat[d]["shortcut"] += 1
                else:
                    stat[d]["red_ok"] += 1
                    if r["success"]:
                        stat[d]["red_ok_success"] += 1
                    if cov_z > 0:
                        stat[d]["red_ok_cov_success"] += 1
                    assert r["success"] == (cov_z > 0)
                    if not has_ez:
                        stat[d]["clean_red_ok"] += 1
                        if r["success"]:
                            stat[d]["clean_red_ok_success"] += 1
                if r["success"]:
                    stat[d]["a_success"] += 1
                    stat[d]["methods"][r["method"]] += 1
                    ok, dv, mrec, S, T, info = check_Rbig(ins2, a, r["Rbig"])
                    assert ok, ("bad success certificate", r)
                    if r["recovered"] is None:
                        stat[d]["uninformative"] += 1
                    else:
                        assert r["recovered"] == DLP_M, r
                        stat[d]["a_informative"] += 1
                    if r["method"] in ("B_rank_drop", "block_singular", "M_rank_drop"):
                        rankdrop_counts[r["method"]] += 1
                if not has_ez:
                    stat[d]["a_clean"] += 1
                    stat_clean[d]["a_tests"] += 1
                    if r["success"]:
                        stat[d]["a_success_clean"] += 1
                        stat_clean[d]["a_success"] += 1
        if has_ez:
            # paper algorithm checks dense entries before recursion and solves
            for d in (2, 3):
                stat[d]["instance_success"] += 1
    t2 = time.time()
    print(f"    runtime stats pass = {t2 - t1:.2f}s")
    print(f"    sampled instances={trials}, total resample draws={total_draws}, "
          f"with >=1 zero in dense A: {trials_with_entry_zero} ({trials_with_entry_zero / trials:.3f}), "
          f"zero entries total={zero_entries_total}, avg={zero_entries_total / trials:.2f}")
    print(f"    lowest-rank reduction shortcuts encountered: {dict(rankdrop_counts)}")
    print(f"    all-minor checks on {structural_checked} instances: sum-zero-minor mismatches={structural_mismatch}, "
          f"recovered={structural_recover_ok}, failed={structural_recover_fail}, no-info={structural_noinfo}")
    for d in (2, 3):
        s = stat[d]
        D = sum(math.comb(M_HALF, s_) ** 2 for s_ in range(d + 1))
        Npairs = math.comb(M_HALF, d) * math.comb(M_HALF + d, d)
        Ntable = math.comb(M_HALF, d) * math.comb(M_HALF + d, d - 1)
        Pdist = 1 - math.exp(-D / P_ORDER)
        Ppair = 1 - math.exp(-Npairs / P_ORDER)
        print()
        print(f"    --- defect d={d} ---")
        print(f"      a-tests={s['a_tests']}, zero-minor successes={s['a_success']} "
              f"({s['a_success'] / s['a_tests']:.4f}), informative DLP successes={s['a_informative']} "
              f"({s['a_informative'] / s['a_tests']:.4f}), uninformative={s['uninformative']}, "
              f"mismatches vs covered/shortcut={s['mismatches']}")
        print(f"      reduction shortcut a's (B rank drop or last m-cols singular): {s['shortcut']} "
              f"({s['shortcut'] / s['a_tests']:.4f}); red-ok a's={s['red_ok']}, "
              f"signature-route successes={s['red_ok_success']} ({s['red_ok_success'] / s['red_ok']:.4f}), "
              f"covered-sum-zero={s['red_ok_cov_success']} ({s['red_ok_cov_success'] / s['red_ok']:.4f})")
        print(f"      red-ok clean (no dense zero entry): {s['clean_red_ok_success']}/{s['clean_red_ok']} = "
              f"{s['clean_red_ok_success'] / max(1, s['clean_red_ok']):.4f}")
        print(f"      all a's clean (no dense zero entry): {s['a_success_clean']}/{s['a_clean']} = "
              f"{s['a_success_clean'] / max(1, s['a_clean']):.4f}")
        print(f"      methods={dict(s['methods'])}")
        print(f"      avg # sum-zero Rbig per a (total) = {s['zero_sums'] / s['a_tests']:.4f} "
              f"(expect C(2m,m)/p = {math.comb(2 * M_HALF, M_HALF) / P_ORDER:.4f})")
        print(f"      avg # covered sum-zero Rbig per a = {s['cov_zero_sum'] / s['a_tests']:.4f} "
              f"(distinct count D/p = {D}/{P_ORDER} = {D / P_ORDER:.4f})")
        print(f"      distinct candidates D={D}, covered_total check={s['cov_total'] // s['a_tests']} (expect {D})")
        print(f"      signature-route red-ok empirical={s['red_ok_success'] / s['red_ok']:.4f} "
              f"vs Poisson distinct-candidate 1-exp(-D/p)={Pdist:.4f} "
              f"vs paper pair-count 1-exp(-Npairs/p)={Ppair:.4f}")
        print(f"      Npairs=C(m,d)C(m+d,d)={Npairs}; table entries per a=C(m,d)C(m+d,d-1)={Ntable}")
    print()

    # ---------- a worked signature-duplicate example ----------
    print("[D] Worked d=2 signature-duplicate example (first clean instance/a with that method)")
    found = False
    for a in itertools.combinations(range(L), M_HALF):
        r = determine_for_a(ins, a, d=2)
        if r["success"] and r["recovered"] == DLP_M and r["method"] == "sig_duplicate":
            red = reduce_for_a(ins, a)
            print(f"    a={a}, C={red['C']}, b={r['b']}")
            b = r["b"]
            Mmat = columns(red["C"], list(b))
            T = nullspace(transpose(Mmat), Q)
            print(f"    M=C[:,b]={transpose(Mmat)}; T (left-kernel basis)={T}")
            dense_comp = [j for j in range(M_HALF) if j not in b]
            rows = []
            labels = []
            for j in dense_comp:
                rows.append(normalize(mat_vec(T, [red['C'][i][j] for i in range(M_HALF)], Q), Q))
                labels.append(f"dense col {j}")
            for s in range(M_HALF):
                rows.append(normalize([T[i][s] for i in range(2)], Q))
                labels.append(f"sparse col {M_HALF + s}")
            print("    signature matrix rows (normalized):")
            for lab, row in zip(labels, rows):
                print(f"      {lab}: {row}")
            print(f"    duplicated kernels at row-index sets {r['details']['x_prev']} and {r['details']['x']}, "
                  f"kernel vector={r['details']['vector']}, union size={r['details']['union_size']}")
            print(f"    Gamma={r['sigma']}, Rbig={r['Rbig']}, zero max minor columns S={r['details']['S']}")
            print(f"    det K0[:,S]={r['details']['detK']}, recovered m={r['recovered']} (true {DLP_M})")
            found = True
            break
    if not found:
        print("    (none in this instance)")
    print()
    print(f"TOTAL runtime = {time.time() - t0:.2f}s")
    print("VERDICT: exact toy validates the reduction/signature/duplicate machinery and")
    print("         DLP recovery.  The mean number of covered sum-zero minors matches the")
    print("         DISTINCT count D=19 (0.997/a), not the pair count 30 (paper eq. 4).")
    print("         At p=19 small-prime correlations make both Poisson formulas inaccurate;")
    print("         measured all-a zero-minor success is 0.766 (red-ok 0.753), not a proof.")
    print("         The attack remains far worse than rho/BSGS; no breakthrough claim.")
    print("=" * 78)


if __name__ == "__main__":
    main()
