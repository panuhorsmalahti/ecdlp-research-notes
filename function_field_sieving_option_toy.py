#!/usr/bin/env python3
"""
Exact toy checks for FUNCTION_FIELD_SIEVING_OPTION.md.

Stdlib only, deterministic, no existing files modified.

Model tested (genus 1, prime field):
  E/F_p, L(wO) = {a(x)+b(x)y : deg a <= floor(w/2), deg b <= floor((w-3)/2)}.
  A factor base of B_x x-orbits gives B_pts = 2 B_x signed rational points.
  For a pencil f_t = u + t v in a d-dimensional subspace of L(wO) obtained by
  prescribing k = w-d factor-base zeros (d >= 2), each factor-base point P
  marks the one t = -u(P)/v(P).  A bin t hit by d distinct factor-base points
  is an exact S-smooth function: its w = k+d zeros are exactly prescribed +
  marked points, hence their geometric sum is O.

Checks:
  1. Line-pencil sieve for (d,k) = (2,1), (3,0), (4,0), (5,0) on
     T101/T211/T1009.  Every accepted row is verified by exact EC addition and
     against independently tabulated logs; the relation matrix has rank B_x-1,
     its 1-D nullspace recovers alpha with [alpha]G=Q.
  2. Direct random-function control (evaluation test): same cost units (marks
     = FB evaluations) and measured smooth hits; line sieve is ~p times better.
  3. Random-ball occupancy control: random t labels reproduce the bin-count
     rate but its candidate bins are not zeros of f_t (false candidates).
  4. Formal-identity control: pencils inside the even subspace L(4O) cap
     span{1,x,x^2} produce only inverse-pair candidate rows; the row builder
     cancels them to the zero row and rejects all of them.
"""

from __future__ import annotations

import math
import random
import time


# ----------------------------- curve basics -----------------------------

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
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul(k, P, p, a):
    R = None
    B = P
    while k:
        if k & 1:
            R = ec_add(R, B, p, a)
        B = ec_add(B, B, p, a)
        k >>= 1
    return R


def ec_sum(points, p, a):
    R = None
    for P in points:
        R = ec_add(R, P, p, a)
    return R


# ----------------------------- linear algebra -----------------------------

def nullspace_basis(rows, ncols, mod):
    """Basis of {x in F_mod^ncols : rows*x = 0}, rectangular dense RREF."""
    A = [[v % mod for v in row] for row in rows]
    m = len(A)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, mod)
        Ar = A[r]
        for k in range(ncols):
            Ar[k] = Ar[k] * inv % mod
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                Ai = A[i]
                for k in range(ncols):
                    Ai[k] = (Ai[k] - f * Ar[k]) % mod
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][fc]) % mod
        basis.append(v)
    return basis


def echelon_rank_null1(rows, ncols, mod):
    """Rank and (if rank=ncols-1) the 1-D nullspace vector. Forward echelon."""
    A = [[v % mod for v in row] for row in rows]
    m = len(A)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, mod)
        Ar = A[r]
        # scale from c onward; entries before c are already zero in row r
        for k in range(c, ncols):
            Ar[k] = Ar[k] * inv % mod
        for i in range(r + 1, m):
            if A[i][c]:
                f = A[i][c]
                Ai = A[i]
                for k in range(c, ncols):
                    Ai[k] = (Ai[k] - f * Ar[k]) % mod
        pivots.append(c)
        r += 1
        if r == m:
            break
    if r != ncols - 1:
        return r, None
    free = [c for c in range(ncols) if c not in pivots]
    assert len(free) == 1
    v = [0] * ncols
    v[free[0]] = 1
    for i in range(r - 1, -1, -1):
        pc = pivots[i]
        s = 0
        Ai = A[i]
        for k in range(pc + 1, ncols):
            if Ai[k] and v[k]:
                s += Ai[k] * v[k]
        v[pc] = (-s) % mod
    return r, v


# ----------------------------- setup helpers -----------------------------

def curve_data(p, a, b):
    ys = {}
    for y in range(p):
        ys.setdefault((y * y) % p, []).append(y)
    xinfo = {}
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        yy = ys.get(rhs, [])
        if len(yy) == 2:              # two distinct nonzero y-values
            xinfo[x] = tuple(yy)
    return ys, xinfo


def build_fb(fix, Bx, rng):
    p, a, b, n, G, Q = (fix[k] for k in ("p", "a", "b", "n", "G", "Q"))
    ys, xinfo = fix["ys"], fix["xinfo"]
    xG, xQ = G[0], Q[0]
    assert xG != xQ
    allx = sorted(xinfo)
    rest = [x for x in allx if x not in (xG, xQ)]
    rng.shuffle(rest)
    X = [xG, xQ] + rest[:Bx - 2]
    rng.shuffle(X)
    canon = []
    for x in X:
        if x == xG:
            canon.append(G)
        elif x == xQ:
            canon.append(Q)
        else:
            y0, y1 = xinfo[x]
            canon.append((x, min(y0, y1)))
    idxG = X.index(xG)
    idxQ = X.index(xQ)
    # independent logs of the canonical points (verification only)
    logs = {}
    P = None
    for k in range(n):
        logs[P] = k
        P = ec_add(P, G, p, a)
    lam = [logs[P] for P in canon]
    return X, canon, idxG, idxQ, lam


def eval_setup(X, canon, w, p):
    da = w // 2
    db = (w - 3) // 2
    assert da + 1 + db + 1 == w
    powx = [[pow(x, k, p) for k in range(max(da, db) + 1)] for x in X]
    ev = []
    for i, x in enumerate(X):
        y = canon[i][1]
        for s in (0, 1):
            yy = y if s == 0 else (-y) % p
            row = [powx[i][k] for k in range(da + 1)]
            row += [powx[i][k] * yy % p for k in range(db + 1)]
            ev.append(row)
    return ev


def random_vec(w, p, rng):
    return [rng.randrange(p) for _ in range(w)]


def linear_combo(basis, p, rng):
    w = len(basis[0])
    out = [0] * w
    for vec in basis:
        c = rng.randrange(p)
        if c:
            for k in range(w):
                out[k] = (out[k] + c * vec[k]) % p
    return out


def proportional(u, v, p):
    """True if u and v are proportional (including one zero vector)."""
    k = None
    for i in range(len(u)):
        if u[i] or v[i]:
            k = i
            break
    if k is None:
        return True
    if u[k] == 0 or v[k] == 0:
        return False
    inv = pow(v[k], -1, p)
    ratio = u[k] * inv % p
    return all((u[i] - ratio * v[i]) % p == 0 for i in range(len(u)))


# ----------------------------- line-pencil sieve -----------------------------

def run_sieve(fix, w, d, k, Bx, rng, target_extra=None, max_lines=200000):
    assert w == d + k and d >= 2 and (k == 0 or k == 1)
    p, a, n = fix["p"], fix["a"], fix["n"]
    X, canon, idxG, idxQ, lam = build_fb(fix, Bx, rng)
    ev = eval_setup(X, canon, w, p)
    inv = fix["inv"]
    Nfree = 2 * Bx - k
    target_rows = Bx + (target_extra if target_extra is not None else max(8, Bx // 4 + 4))

    rows = []
    lines = 0
    candidates = 0
    zero_rows = 0
    overfull = 0
    deg_resamples = 0
    geom_fail = 0
    log_fail = 0
    fzero_fail = 0
    t0 = time.perf_counter()
    rank, nullvec = 0, None

    # Two-phase collection: grow the row set until the sparse relation matrix
    # has rank Bx-1 (random hypergraphs can have a few isolated components
    # before that threshold).
    while lines < max_lines:
        phase_target = target_rows
        while len(rows) < phase_target and lines < max_lines:
            fix_idx = rng.randrange(Bx) if k == 1 else None
            if k == 0:
                basis = [[1 if j == i else 0 for j in range(w)] for i in range(w)]
                fixed_code = None
            else:
                fixed_code = 2 * fix_idx          # canonical signed point
                basis = nullspace_basis([ev[fixed_code]], w, p)
                assert len(basis) == w - 1
            # random line in the subspace, rejecting proportional lines
            for _ in range(50):
                u = linear_combo(basis, p, rng)
                v = linear_combo(basis, p, rng)
                if not proportional(u, v, p):
                    break
            else:
                raise RuntimeError("could not sample line")
            # marks
            marks = {}
            degenerate = False
            for code in range(2 * Bx):
                if code == fixed_code:
                    continue
                e = ev[code]
                du = 0
                dv = 0
                for j in range(w):
                    du += u[j] * e[j]
                    dv += v[j] * e[j]
                du %= p
                dv %= p
                if du == 0 and dv == 0:
                    degenerate = True
                    break
                if dv == 0:
                    continue
                t = (-du * inv[dv]) % p
                lst = marks.get(t)
                if lst is None:
                    marks[t] = [code]
                else:
                    lst.append(code)
            if degenerate:
                deg_resamples += 1
                continue
            lines += 1

            for t, codes in marks.items():
                lc = len(codes)
                if lc < d:
                    continue
                if lc > d:
                    overfull += 1
                    continue
                candidates += 1
                cvec = [(u[j] + t * v[j]) % p for j in range(w)]
                # 1) marked points really are zeros
                ok = True
                for code in codes:
                    e = ev[code]
                    s = 0
                    for j in range(w):
                        s += cvec[j] * e[j]
                    if s % p:
                        ok = False
                        break
                if not ok:
                    fzero_fail += 1
                    continue
                # 2) build signed geometric divisor
                pts = []
                row = [0] * Bx
                if k == 1:
                    pts.append(canon[fix_idx])
                    row[fix_idx] = (row[fix_idx] + 1) % n
                for code in codes:
                    i = code >> 1
                    s = 1 if (code & 1) == 0 else -1
                    pts.append(canon[i] if s == 1 else ec_neg(canon[i], p))
                    row[i] = (row[i] + s) % n
                if all(vv == 0 for vv in row):
                    zero_rows += 1
                    continue
                # 3) exact group sum must be O
                if ec_sum(pts, p, a) is not None:
                    geom_fail += 1
                    continue
                # 4) independent true-log orthogonality
                dot = sum(row[i] * lam[i] for i in range(Bx)) % n
                if dot:
                    log_fail += 1
                    continue
                rows.append(row)
        rank, nullvec = echelon_rank_null1(rows, Bx, n)
        if rank == Bx - 1:
            break
        target_rows += max(10, Bx // 4)

    elapsed = time.perf_counter() - t0
    alpha_rec = None
    dlog_ok = False
    null_matches_true = False
    if nullvec is not None and nullvec[idxG] % n:
        alpha_rec = nullvec[idxQ] * pow(nullvec[idxG], -1, n) % n
        dlog_ok = (ec_mul(alpha_rec, fix["G"], p, a) == fix["Q"])
        # compare nullvec with true lambda up to the same normalization
        g = nullvec[idxG]
        invg = pow(g, -1, n)
        null_matches_true = all(
            (nullvec[i] * invg - lam[i] * pow(lam[idxG], -1, n)) % n == 0
            for i in range(Bx)
        )
    h_pred = (Nfree ** d) / (math.factorial(d) * n * (p ** (d - 2)))
    return {
        "w": w, "d": d, "k": k, "Bx": Bx, "Nfree": Nfree,
        "pred_hits_per_line": h_pred,
        "lines": lines, "marks": lines * Nfree, "candidates": candidates,
        "rows": len(rows), "zero_rows": zero_rows, "overfull": overfull,
        "deg_resamples": deg_resamples,
        "geom_fail": geom_fail, "log_fail": log_fail, "fzero_fail": fzero_fail,
        "rank": rank, "nullvec": nullvec, "alpha_rec": alpha_rec,
        "dlog_ok": dlog_ok, "null_matches_true": null_matches_true,
        "expected_rank": Bx - 1, "elapsed": elapsed,
        "rows_per_mark": len(rows) / max(1, lines * Nfree),
        "hits_per_line": candidates / max(1, lines),
        "X": X, "ev": ev, "idxG": idxG, "idxQ": idxQ,
    }


# ----------------------------- controls -----------------------------

def direct_random_control(p, ev, w, N, rng):
    """Sample N random f in P(L(wO)); detect w FB zeros by FB evaluation.
    Cost unit = one FB evaluation mark per signed point (same as line sieve).
    """
    hits = 0
    for _ in range(N):
        c = [rng.randrange(p) for _ in range(w)]
        if not any(c):
            continue
        cnt = 0
        for e in ev:
            s = 0
            for j in range(w):
                s += c[j] * e[j]
            if s % p == 0:
                cnt += 1
        if cnt == w:
            hits += 1
    return hits, N * len(ev)


def random_ball_control(p, ev_allowed, d, nlines, w, rng):
    """Random t labels on the real signed FB points; test candidates for zeros."""
    cand = 0
    coincidences = 0
    for _ in range(nlines):
        u = random_vec(w, p, rng)
        v = random_vec(w, p, rng)
        bins = {}
        eidx = list(range(len(ev_allowed)))
        rng.shuffle(eidx)
        for j in eidx:
            t = rng.randrange(p)
            lst = bins.get(t)
            if lst is None:
                bins[t] = [j]
            else:
                lst.append(j)
        for t, ids in bins.items():
            if len(ids) != d:
                continue
            cand += 1
            cvec = [(u[k] + t * v[k]) % p for k in range(w)]
            ok = True
            for j in ids:
                e = ev_allowed[j]
                s = 0
                for k in range(w):
                    s += cvec[k] * e[k]
                if s % p:
                    ok = False
                    break
            if ok:
                coincidences += 1
    return cand, coincidences


def formal_even_control(fix, Bx, rng, nlines=1500):
    """Line sieve inside the even subspace span{1,x,x^2} of L(4O)."""
    p, a, n = fix["p"], fix["a"], fix["n"]
    X, canon, idxG, idxQ, lam = build_fb(fix, Bx, rng)
    ev = eval_setup(X, canon, 4, p)
    inv = fix["inv"]
    candidates = 0
    nonzero_rows = 0
    zero_rows = 0
    for _ in range(nlines):
        # coefficients [a0,a1,a2,b0]; even means b0=0
        u = [rng.randrange(p), rng.randrange(p), rng.randrange(p), 0]
        v = [rng.randrange(p), rng.randrange(p), rng.randrange(p), 0]
        if proportional(u, v, p):
            continue
        marks = {}
        for code in range(2 * Bx):
            e = ev[code]
            du = sum(u[j] * e[j] for j in range(4)) % p
            dv = sum(v[j] * e[j] for j in range(4)) % p
            if dv == 0:
                continue
            t = (-du * inv[dv]) % p
            marks.setdefault(t, []).append(code)
        for t, codes in marks.items():
            if len(codes) != 4:
                continue
            candidates += 1
            row = [0] * Bx
            for code in codes:
                i = code >> 1
                s = 1 if (code & 1) == 0 else -1
                row[i] = (row[i] + s) % n
            if all(vv == 0 for vv in row):
                zero_rows += 1
            else:
                nonzero_rows += 1
    return candidates, zero_rows, nonzero_rows, nlines * 2 * Bx


# ----------------------------- main -----------------------------

def main():
    t_start = time.perf_counter()
    fixtures = {}
    specs = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ]
    for name, p, a, b, n, G in specs:
        ys, xinfo = curve_data(p, a, b)
        Q = ec_mul(17, G, p, a)
        assert ec_mul(n, G, p, a) is None
        assert Q is not None
        inv = [0] * p
        for x in range(1, p):
            inv[x] = pow(x, p - 2, p)
        fixtures[name] = dict(name=name, p=p, a=a, b=b, n=n, G=G, Q=Q,
                              ys=ys, xinfo=xinfo, inv=inv)

    rng = random.Random(20261215)
    # (fixture, w, d, k, Bx)
    configs = [
        ("T101", 3, 2, 1, 30),
        ("T101", 3, 3, 0, 30),
        ("T101", 4, 4, 0, 25),
        ("T101", 5, 5, 0, 25),
        ("T211", 3, 2, 1, 40),
        ("T211", 3, 3, 0, 50),
        ("T211", 4, 4, 0, 50),
        ("T211", 5, 5, 0, 50),
        ("T1009", 3, 2, 1, 60),
        ("T1009", 3, 3, 0, 100),
        ("T1009", 4, 4, 0, 100),
        ("T1009", 5, 5, 0, 150),
    ]

    print("=" * 100)
    print("FUNCTION-FIELD DIVISOR-SIEVE TOY (exact genus-1 line-pencil sieve)")
    print("=" * 100)
    print("Curves: T101(p=101,n=107), T211(p=211,n=227), T1009(p=1009,n=1013); Q=[17]G on each.")
    print("L(wO) basis: a(x)+b(x)y, deg a<=floor(w/2), deg b<=floor((w-3)/2).")
    print("Factor base: Bx x-orbits = 2*Bx signed points; x(G), x(Q) included.")
    print()
    print("A. LINE-PENCIL SIEVE: exact relation collection, rank, DLP recovery")
    header = ("fix   w d k  Bx  lines    marks  cand  rows zero  rank/null  alpha  "
              "geom/log/fail  hits/line(obs/pred)  sec")
    print(header)
    print("-" * len(header))
    results = []
    for name, w, d, k, Bx in configs:
        fix = fixtures[name]
        # target extra: enlarge slightly for the largest Bx to ensure full rank
        extra = max(10, Bx // 4 + 4)
        res = run_sieve(fix, w, d, k, Bx, rng, target_extra=extra)
        results.append((name, res))
        alpha_s = "None" if res["alpha_rec"] is None else str(res["alpha_rec"])
        rank_s = f"{res['rank']}/{Bx-1}/{1 if res['nullvec'] else 0}"
        print(f"{name:5s} {w:2d} {d:2d} {k:2d} {Bx:3d} {res['lines']:7d} "
              f"{res['marks']:8d} {res['candidates']:5d} {res['rows']:5d} "
              f"{res['zero_rows']:4d}  {rank_s:10s} {alpha_s:5s}  "
              f"{res['geom_fail']}/{res['log_fail']}/{res['fzero_fail']}   "
              f"{res['hits_per_line']:.4f}/{res['pred_hits_per_line']:.4f}      "
              f"{res['elapsed']:.2f}")
    print()
    print("Verification summary: all DLP recoveries valid =",
          all(r["dlog_ok"] for _, r in results), "; all 1-D nullspaces equal true log line =",
          all(r["null_matches_true"] for _, r in results), "; total rows =",
          sum(r["rows"] for _, r in results), "; total formal zero rows in generic sieve =",
          sum(r["zero_rows"] for _, r in results), "; total verifier failures =",
          sum(r["geom_fail"] + r["log_fail"] + r["fzero_fail"] for _, r in results))
    print("Note: T101/T211/T1009 columns are independent toy runs; not a scaling fit.")
    print()

    # B. Direct random function control on T101/T211 for all d (same mark unit)
    print("B. DIRECT RANDOM-FUNCTION CONTROL (FB-evaluation smoothness test)")
    print("   Cost unit = one FB evaluation mark. Line sieve costs Nfree marks/line and")
    print("   implicitly tests p functions; direct sampling tests 1 function per Npts marks.")
    print("fix   d  w  N_random  Npts  hits  direct_marks/hit  line_marks/hit  ratio(line better)")
    direct_cfgs = [
        ("T101", 3, 25), ("T101", 4, 25), ("T101", 5, 25),
        ("T211", 3, 50), ("T211", 4, 50), ("T211", 5, 50),
    ]
    for name, d, Bx in direct_cfgs:
        fix = fixtures[name]
        p, n = fix["p"], fix["n"]
        # fresh FB same construction but deterministic
        X, canon, idxG, idxQ, lam = build_fb(fix, Bx, rng)
        ev = eval_setup(X, canon, d, p)
        Npts = len(ev)
        Nfree = Npts
        h_pred = (Nfree ** d) / (math.factorial(d) * n * (p ** (d - 2)))
        N = min(25000, max(50, int(math.ceil(5.0 * p / max(h_pred, 1e-12)))))
        hits, marks = direct_random_control(p, ev, d, N, rng)
        d_marks_per_hit = marks / hits if hits else float("inf")
        # line sieve efficiency from a matched run (use prior T101/T211 result for d>=3;
        # for d=2 use the d=2 result on that fixture)
        line_res = None
        for nm, rr in results:
            if nm == name and rr["d"] == d:
                line_res = rr
                break
        if line_res is not None:
            l_mph = line_res["marks"] / max(1, line_res["candidates"])
            ratio = d_marks_per_hit / l_mph if hits else float("inf")
            print(f"{name:5s} {d:2d} {d:2d} {N:8d} {Npts:5d} {hits:5d} "
                  f"{d_marks_per_hit:17.3f} {l_mph:14.3f} {ratio:16.1f}")
        else:
            print(f"{name:5s} {d:2d} {d:2d} {N:8d} {Npts:5d} {hits:5d} "
                  f"{d_marks_per_hit:17.3f} {'n/a':>14s} {'n/a':>16s}")
    print()

    # C. Random-ball occupancy control
    print("C. RANDOM-BALL CONTROL (same bins, random t labels; candidates are not zeros)")
    print("fix   w d k  control_lines  random_cand  random_cands/line  real_hits/line  coincidental_true_zeros")
    for name, w, d, k, Bx in configs:
        fix = fixtures[name]
        p = fix["p"]
        # rebuild a fresh eval set / allowed points (fixed index irrelevant for occupancy)
        X, canon, idxG, idxQ, lam = build_fb(fix, Bx, rng)
        ev = eval_setup(X, canon, w, p)
        ev_allowed = ev[:] if k == 0 else ev[1:]  # drop canonical point at index 0 style
        # for k=1 actual fixed point varies; any one signed point exclusion is equivalent
        if k == 1:
            ev_allowed = ev[:]
            del ev_allowed[0]
        nlines = 500
        cand, coinc = random_ball_control(p, ev_allowed, d, nlines, w, rng)
        real = None
        for nm, rr in results:
            if nm == name and rr["d"] == d and rr["k"] == k:
                real = rr
                break
        real_h = real["hits_per_line"] if real else float("nan")
        print(f"{name:5s} {w:2d} {d:2d} {k:2d} {nlines:12d} {cand:12d} "
              f"{cand/nlines:18.4f} {real_h:15.4f} {coinc:22d}")
    print()

    # D. Formal identity control: even subspace of L(4O)
    print("D. FORMAL-IDENTITY CONTROL: even pencils span{1,x,x^2} subset L(4O)")
    print("   Inverse-pair zero divisors must cancel to the zero row and be rejected.")
    print("fix   Bx  lines   candidate_bins  zero_rows(formal)  nonzero_rows")
    for name, Bx, nl in (("T101", 25, 1500), ("T211", 50, 1500), ("T1009", 100, 500)):
        fix = fixtures[name]
        cand, zero_rows, nonzero_rows, marks = formal_even_control(fix, Bx, rng, nlines=nl)
        print(f"{name:5s} {Bx:3d} {nl:6d} {cand:15d} {zero_rows:17d} {nonzero_rows:13d}")
        assert nonzero_rows == 0, "formal even control produced a nonzero row"
    print()

    # E. small exact consistency: norm identity on accepted T101 d=3 run
    print("E. NORM / RESULTANT SANITY (a+by has norm a(x)^2-f(x)b(x)^2; roots = x-zero set)")
    name, res = results[1]  # T101 d=3
    fix = fixtures[name]
    p, a, b = fix["p"], fix["a"], fix["b"]
    # rebuild a line and check the norm's roots on one accepted candidate from scratch
    X, canon, idxG, idxQ, lam = build_fb(fix, res["Bx"], rng)
    ev = eval_setup(X, canon, 3, p)
    # find one smooth function by a few random lines and verify norm factorization
    found = None
    inv = fix["inv"]
    for _ in range(500):
        u = random_vec(3, p, rng)
        v = random_vec(3, p, rng)
        if proportional(u, v, p):
            continue
        marks = {}
        degen = False
        for code in range(len(ev)):
            e = ev[code]
            du = sum(u[j] * e[j] for j in range(3)) % p
            dv = sum(v[j] * e[j] for j in range(3)) % p
            if du == 0 and dv == 0:
                degen = True
                break
            if dv:
                marks.setdefault((-du * inv[dv]) % p, []).append(code)
        if degen:
            continue
        for t, codes in marks.items():
            if len(codes) == 3:
                found = (t, u, v, codes)
                break
        if found:
            break
    assert found is not None
    t, u, v, codes = found
    c = [(u[j] + t * v[j]) % p for j in range(3)]
    # w=3 basis 1,x,y -> a(x)=c0+c1 x, b(x)=c2
    a0, a1, b0 = c
    # norm = (a0+a1 x)^2 - (x^3+a x+b) b0^2, coefficients low->high
    norm = [(a0 * a0 - b * b0 * b0) % p,
            (2 * a0 * a1 - a * b0 * b0) % p,
            (a1 * a1) % p,
            (-b0 * b0) % p]
    # evaluate norm at the x-coordinates of the three marked zeros
    roots = sorted({X[code >> 1] for code in codes})
    vals = [sum(norm[k] * pow(x, k, p) for k in range(4)) % p for x in roots]
    print(f"   accepted t={t}; zero x-values={roots}; norm coefficients={norm}; norm(x)= {vals}")
    assert all(vv == 0 for vv in vals)
    # degree of norm is 3 with leading coefficient -b0^2 != 0
    assert b0 != 0 and len(roots) == 3
    print("   norm has degree 3, exactly the three distinct FB roots: PASS")
    print()
    print(f"Total wall time: {time.perf_counter() - t_start:.2f} s")
    print("No existing files modified; this is a toy, not an ECDLP solver.")


if __name__ == "__main__":
    main()
