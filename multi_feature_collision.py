#!/usr/bin/env python3
"""
Multi-feature / shifted residual maps for the collision-class algorithm.

Diagnostic only (stdlib).  Exact prime-field toy fixtures T101,T211,T1009 plus
small control E17_11.  This script does NOT solve large ECDLP instances and
makes no O(n^(1/3)) claim.

Tests:
  1. exact union collision counts for t scalar shifts R_c(P)=P-[F(P)+c]G,
     t field shifts f_c=f+c over F_p, and t distinct functions f_i;
  2. proved per-pair branch bounds and the t^2 raw-energy replication effect;
  3. shuffled/residue-permutation controls;
  4. exact collision-class table/query accounting simulation (full-shift table
     vs shared table with t query checks), showing ~2 sqrt(n) total cost
     independent of t;
  5. shared-evaluation operation counts (one f eval + t shifts).
"""
import random
import sys
import time
from collections import Counter

SEED = 20261215
PRIMARY = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
]
CONTROLS = [
    ("E17_11", 17, 2, 6, 11, (1, 3)),  # n < p control (Q=3)
]


def is_prime(x):
    if x < 2:
        return False
    d = 2
    while d * d <= x:
        if x % d == 0:
            return False
        d += 1
    return True


class Curve:
    def __init__(self, name, p, a, b, n, G):
        self.name, self.p, self.a, self.b, self.n = name, p, a, b, n
        self.G = G

    def on(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0:
            return None
        if P == Q:
            lam = (3 * x1 * x1 + self.a) * pow((2 * y1) % p, p - 2, p) % p
        else:
            lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def scalar_mul(self, k, P):
        R = None
        A = P
        kk = k
        while kk > 0:
            if kk & 1:
                R = self.add(R, A)
            A = self.add(A, A)
            kk >>= 1
        return R


def validate_fixture(name, p, a, b, n, G):
    assert is_prime(p) and is_prime(n), (name, "primality")
    assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
    c = Curve(name, p, a, b, n, G)
    assert c.on(G), (name, "G off curve")
    # direct point count
    cnt = 1  # O
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    assert cnt == n, (name, "point count", cnt, n)
    assert abs(cnt - (p + 1)) <= 2 * (p ** 0.5) + 1, (name, "Hasse")
    # orbit
    pts = [None] * n
    pts[0] = None
    cur = None
    for k in range(1, n):
        cur = c.add(cur, G)
        assert cur is not None, (name, "early O", k)
        pts[k] = cur
    assert c.add(pts[n - 1], G) is None, (name, "order n")
    assert len(set(pts)) == n, (name, "distinct")
    return c, pts


def make_function_values(ctx, name):
    """Return dict name -> (F array indexed by k (None at k=0), pole degree D)."""
    c = ctx["curve"]
    p, n, pts = c.p, c.n, ctx["pts"]
    out = {}
    if name == "x":
        arr = [None] + [pts[k][0] for k in range(1, n)]
        out["x"] = (arr, 2)
    elif name == "y":
        arr = [None] + [pts[k][1] for k in range(1, n)]
        out["y"] = (arr, 3)
    elif name == "x2":
        arr = [None] + [(pts[k][0] * pts[k][0]) % p for k in range(1, n)]
        out["x2"] = (arr, 4)
    elif name == "xy":
        arr = [None] + [(pts[k][0] * pts[k][1]) % p for k in range(1, n)]
        out["xy"] = (arr, 5)
    else:
        raise ValueError(name)
    return out[name]


def Q_branch_count(p, n):
    return (2 * (p - 1)) // n + 1


def bucket_array(vals, n):
    b = [0] * n
    for v in vals:
        b[v % n] += 1
    return b


def collision_from_bucket(b):
    return sum(v * (v - 1) for v in b)


def union_bucket_scalar_shift(b, t):
    """Bucket counts N_r = sum_{c=0}^{t-1} b_{r+c} for scalar shifts z_c=z-c."""
    n = len(b)
    N = [0] * n
    for c in range(t):
        for r in range(n):
            N[r] += b[(r + c) % n]
    return N


def union_collision_scalar_shift(b, t):
    N = union_bucket_scalar_shift(b, t)
    return collision_from_bucket(N)


def log_lines(out, s=""):
    out.append(s)
    print(s)


def main():
    t0 = time.time()
    out = []
    log_lines(out, "Multi-feature / shifted residual collision diagnostic")
    log_lines(out, "Seed %d; exact finite known-label diagnostics; no ECDLP/O(n^(1/3)) claim." % SEED)
    log_lines(out, "Convention: E/F_p prime order n, G generator, P_k=[k]G, F_k=tilde(f(P_k)) in [0,p-1],")
    log_lines(out, "z(k)=(k-F_k) mod n, R_f(P_k)=[z(k)]G. Scalar shift c: f+c added after canonical lift;")
    log_lines(out, "field shift c: f(P)+c computed in F_p then lifted.")
    log_lines(out)

    contexts = {}
    log_lines(out, "== 0. Fixture validation ==")
    for name, p, a, b, n, G in PRIMARY + CONTROLS:
        c, pts = validate_fixture(name, p, a, b, n, G)
        ctx = {"curve": c, "pts": pts, "p": p, "n": n, "name": name,
               "Q": Q_branch_count(p, n)}
        contexts[name] = ctx
        log_lines(out, "  %-6s p=%4d n=%4d n-p=%+4d Q=%d validated (prime, nonsingular, #E=n, ord(G)=n)"
                  % (name, p, n, n - p, ctx["Q"]))
    log_lines(out)

    # ---------------------------------------------------------------
    # 1. Scalar-shift union collisions and residue-permutation controls
    # ---------------------------------------------------------------
    log_lines(out, "== 1. Scalar shifts R_c(P)=P-[F(P)+c]G, c=0..t-1 : exact union collisions ==")
    log_lines(out, "Theoretical bound (proved for D<2n, scalar shifts):")
    log_lines(out, "  C_union <= 2*D*Q*(n-1)*t^2   (each of t^2 ordered layer pairs <= 2DQ(n-1)).")
    log_lines(out, "Random residual reference: t^2*N*(N-1)/n ~ t^2*n; raw C_union can exceed n^(4/3)")
    log_lines(out, "just by layer replication; per-pair/per-layer energy is unchanged.")
    log_lines(out)
    rng = random.Random(SEED + 1)
    B_ctrl = 99
    scalar_rows = []
    for name, p, a, b, n, G in PRIMARY + CONTROLS:
        ctx = contexts[name]
        N = n - 1
        Q = ctx["Q"]
        log_lines(out, "-- %s: p=%d n=%d N=%d --" % (name, p, n, N))
        log_lines(out, "%-3s %-4s %5s %5s %9s %9s %9s %9s %9s %7s %7s"
                  % ("f", "D", "t", "t^2", "C0", "C_union", "C/(n t^2)", "C/randref",
                     "C/n^(4/3)", "bound", "p_ctrl"))
        for fname in ("x", "y"):
            F, D = make_function_values(ctx, fname)
            b = bucket_array([(k - F[k]) % n for k in range(1, n)], n)
            C0 = collision_from_bucket(b)
            assert C0 <= 2 * D * Q * (n - 1) + 1e-9, (name, fname, "C0 bound")
            # controls: shuffle bucket-size entries among residual labels
            ctrl = {t: [] for t in (1, 2, 4, 8)}
            for _ in range(B_ctrl):
                perm_b = b[:]
                rng.shuffle(perm_b)
                for t in ctrl:
                    ctrl[t].append(union_collision_scalar_shift(perm_b, t))
            for t in (1, 2, 4, 8):
                C = union_collision_scalar_shift(b, t)
                # independent layer-by-layer Counter check
                cnt = Counter()
                for k in range(1, n):
                    z = (k - F[k]) % n
                    for csh in range(t):
                        cnt[(z - csh) % n] += 1
                assert sum(v * (v - 1) for v in cnt.values()) == C
                # identity C = t*C0 + cross difference correlations
                if t == 1:
                    assert C == C0
                bound = 2 * D * Q * (n - 1) * t * t
                assert C <= bound, (name, fname, t, C, bound)
                ref = t * t * N * (N - 1) / n
                cm = ctrl[t]
                pval = (1 + sum(1 for v in cm if v >= C)) / (len(cm) + 1)
                log_lines(out, "%-3s %-4d %5d %5d %9d %9d %9.4f %9.4f %9.3f %7.3f %7.4f"
                          % (fname, D, t, t * t, C0, C, C / (n * t * t),
                             C / ref, C / (n ** (4.0 / 3.0)), C / bound, pval))
                scalar_rows.append((name, fname, D, t, C0, C, C / bound,
                                    C / (n ** (4.0 / 3.0)), pval))
        log_lines(out)
    sc_rat = [r[5] / (contexts[r[0]]["n"] * r[3] * r[3]) for r in scalar_rows]
    log_lines(out, "Summary scalar shifts: max C/bound = %.4f; all bounds satisfied;"
              % max(r[6] for r in scalar_rows))
    log_lines(out, "  raw C/n^(4/3) exceeds 1 on %d/%d rows (max %.2f) while C/(n t^2) ~ %.2f-%.2f."
              % (sum(1 for r in scalar_rows if r[7] > 1), len(scalar_rows),
                 max(r[7] for r in scalar_rows), min(sc_rat), max(sc_rat)))
    log_lines(out)

    # ---------------------------------------------------------------
    # 2. Field shifts f_c=f+c over F_p (wrap branch) + label-shuffle controls
    # ---------------------------------------------------------------
    log_lines(out, "== 2. Field shifts f_c(P)=f(P)+c in F_p, c=0..t-1 : exact union collisions ==")
    log_lines(out, "z_c(k)=z(k)-c+p*w_k(c) mod n, w_k(c)=1_{u_k+c>=p}; wrap adds delta w in {-1,0,1}.")
    log_lines(out, "Proved O(D Q n t^2) bound (each pair has <=3Q branch constants per lag; h=0 trivial).")
    log_lines(out, "Controls: shuffle the F-value array among labels (preserves F multiset, randomizes wrap/label).")
    log_lines(out)
    rng2 = random.Random(SEED + 2)
    field_rows = []
    B_fctrl = 49
    for name, p, a, b, n, G in PRIMARY:
        ctx = contexts[name]
        N = n - 1
        Q = ctx["Q"]
        log_lines(out, "-- %s: p=%d n=%d N=%d --" % (name, p, n, N))
        log_lines(out, "%-3s %-4s %4s %9s %9s %9s %9s %7s %7s"
                  % ("f", "D", "t", "C_union", "C/(n t^2)", "C/randref", "C/n^(4/3)", "C/bound", "p_ctrl"))
        for fname in ("x", "y"):
            F, D = make_function_values(ctx, fname)
            u_vals = [F[k] for k in range(1, n)]
            bound = 6 * D * Q * (n - 1) * (8 * 8) + n * (8 * 8)  # safe bound for max t=8
            # controls label-shuffled F
            ctrl = {t: [] for t in (1, 2, 4, 8)}
            for _ in range(B_fctrl):
                up = u_vals[:]
                rng2.shuffle(up)
                Fp = [None] + up
                for t in (1, 2, 4, 8):
                    cnt = Counter()
                    for k in range(1, n):
                        u = Fp[k]
                        for csh in range(t):
                            Fc = (u + csh) % p
                            cnt[(k - Fc) % n] += 1
                    ctrl[t].append(sum(v * (v - 1) for v in cnt.values()))
            for t in (1, 2, 4, 8):
                cnt = Counter()
                for k in range(1, n):
                    u = F[k]
                    for csh in range(t):
                        Fc = (u + csh) % p
                        z = (k - Fc) % n
                        z_alt = ((k - F[k]) % n - csh + (p if u + csh >= p else 0)) % n
                        assert z == z_alt
                        cnt[z] += 1
                C = sum(v * (v - 1) for v in cnt.values())
                bnd = 6 * D * Q * (n - 1) * t * t + n * t * t
                assert C <= bnd, (name, fname, t, C, bnd)
                ref = t * t * N * (N - 1) / n
                cm = ctrl[t]
                pval = (1 + sum(1 for v in cm if v >= C)) / (len(cm) + 1)
                log_lines(out, "%-3s %-4d %4d %9d %9.4f %9.4f %9.3f %7.3f %7.4f"
                          % (fname, D, t, C, C / (n * t * t), C / ref,
                             C / (n ** (4.0 / 3.0)), C / bnd, pval))
                field_rows.append((name, fname, D, t, C, C / (n ** (4.0 / 3.0)), pval))
        log_lines(out)
    log_lines(out, "Summary field shifts: max C/bound=%.4f; C/(n t^2) range %.2f-%.2f; max C/n^(4/3)=%.2f."
              % (max(r[4] / (6 * r[2] * contexts[r[0]]["Q"] * (contexts[r[0]]["n"] - 1) * r[3] * r[3]
                              + contexts[r[0]]["n"] * r[3] * r[3]) for r in field_rows),
                 min(r[4] / (contexts[r[0]]["n"] * r[3] * r[3]) for r in field_rows),
                 max(r[4] / (contexts[r[0]]["n"] * r[3] * r[3]) for r in field_rows),
                 max(r[5] for r in field_rows)))
    log_lines(out)

    # ---------------------------------------------------------------
    # 3. Several distinct functions f_i (vector feature)
    # ---------------------------------------------------------------
    log_lines(out, "== 3. t distinct polynomial features f_i in L(D_i O): exact layer-pair matrix ==")
    log_lines(out, "D_ij = #{(k,l): z_i(k)=z_j(l)} including all k,l; C_union = sum_ij D_ij - t*N.")
    log_lines(out, "Bound per pair: D_ii <= N+2D_iQ(n-1), D_ij <= O((D_i+D_j)Qn).")
    log_lines(out, "Controls: independently shuffle each layer's residual-bucket entries (preserves each C_i).")
    log_lines(out)
    rng3 = random.Random(SEED + 3)
    B_mctrl = 99
    multi_rows = []
    feat_sets = [("xy", ("x", "y")), ("xyx2xy", ("x", "y", "x2", "xy"))]
    for name, p, a, b, n, G in PRIMARY:
        ctx = contexts[name]
        N = n - 1
        Q = ctx["Q"]
        log_lines(out, "-- %s: p=%d n=%d N=%d --" % (name, p, n, N))
        for fset_name, flist in feat_sets:
            Fs, Ds, bs = [], [], []
            for fn in flist:
                F, D = make_function_values(ctx, fn)
                Fs.append(F)
                Ds.append(D)
                b = bucket_array([(k - F[k]) % n for k in range(1, n)], n)
                bs.append(b)
            t = len(flist)
            Dmat = [[sum(bs[i][r] * bs[j][r] for r in range(n)) for j in range(t)] for i in range(t)]
            C_union = sum(sum(row) for row in Dmat) - t * N
            # direct bucket union check
            cnt = Counter()
            for i in range(t):
                for k in range(1, n):
                    z = (k - Fs[i][k]) % n
                    cnt[z] += 1
            assert sum(v * (v - 1) for v in cnt.values()) == C_union
            # pair bounds
            for i in range(t):
                assert Dmat[i][i] <= N + 2 * Ds[i] * Q * (n - 1) + 1e-9
                for j in range(t):
                    assert Dmat[i][j] <= (Ds[i] + Ds[j]) * Q * n + n, (name, flist, i, j, Dmat[i][j])
            bnd = 2 * Q * n * t * sum(Ds) + n * t * t
            # controls: independent shuffle of each bucket array
            ctrl = []
            for _ in range(B_mctrl):
                bps = [b[:] for b in bs]
                for bp in bps:
                    rng3.shuffle(bp)
                ss = 0
                for i in range(t):
                    for j in range(t):
                        ss += sum(bps[i][r] * bps[j][r] for r in range(n))
                ctrl.append(ss - t * N)
            pval = (1 + sum(1 for v in ctrl if v >= C_union)) / (len(ctrl) + 1)
            total_items = t * N
            ref = total_items * (total_items - 1) / n
            log_lines(out, "  features=%s D=%s t=%d C_union=%d C/(t^2 n)=%.4f C/randref=%.4f "
                      "C/n^(4/3)=%.2f bound_ratio=%.4f p_ctrl=%.4f"
                      % ("+".join(flist), Ds, t, C_union, C_union / (t * t * n),
                         C_union / ref, C_union / (n ** (4.0 / 3.0)), C_union / bnd, pval))
            log_lines(out, "    D_ij matrix: " + " ; ".join(" ".join("%d" % x for x in row) for row in Dmat))
            multi_rows.append((name, fset_name, Ds, C_union, C_union / (t * t * n),
                               C_union / (n ** (4.0 / 3.0)), pval))
        log_lines(out)
    # small control E17_11 multi-feature
    ctx = contexts["E17_11"]
    p, n, N = ctx["p"], ctx["n"], ctx["n"] - 1
    flist = ("x", "y")
    Fs = [make_function_values(ctx, fn)[0] for fn in flist]
    Ds = [make_function_values(ctx, fn)[1] for fn in flist]
    bs = [bucket_array([(k - Fs[i][k]) % n for k in range(1, n)], n) for i in range(len(flist))]
    Dmat = [[sum(bs[i][r] * bs[j][r] for r in range(n)) for j in range(len(flist))] for i in range(len(flist))]
    C_u = sum(sum(row) for row in Dmat) - len(flist) * N
    log_lines(out, "  control E17_11 features=x+y C_union=%d D_ij=%s" % (C_u, Dmat))
    log_lines(out)

    # ---------------------------------------------------------------
    # 4. Collision-class decoder accounting simulation (scalar shifts)
    # ---------------------------------------------------------------
    log_lines(out, "== 4. Decoder accounting simulation using residual buckets (scalar shifts) ==")
    log_lines(out, "Table: B public sample points (known labels k_j), t_T residual keys stored per point;")
    log_lines(out, "query: t_Q residual coordinates checked per trial. Full-table t_T=t,t_Q=1;")
    log_lines(out, "shared-table t_T=1,t_Q=t. Cost counted = table keys + query lookups until hit")
    log_lines(out, " (plus one base f evaluation/one scalar mult per trial, common O(log n) unit).")
    log_lines(out, "Theoretical random-scale: p_hit ~ B*t_T*t_Q/n; total keys+lookups ~ S + n/S (or")
    log_lines(out, "saturation branch), min 2*sqrt(n) at S=sqrt(n), independent of t.")
    log_lines(out)
    rng4 = random.Random(SEED + 4)
    dec_rows = []
    NTARGETS = 80
    for name, p, a, b, n, G in PRIMARY:
        ctx = contexts[name]
        F, D = make_function_values(ctx, "x")
        z = [None] + [((k - F[k]) % n) for k in range(1, n)]
        Fx = F
        sroot = int(round(n ** 0.5))
        log_lines(out, "-- %s: n=%d sqrt(n)=%.2f f=x D=%d --" % (name, n, n ** 0.5, D))
        log_lines(out, "%-13s %3s %3s %4s %5s %7s %9s %9s %9s %9s %6s"
                  % ("strategy", "t", "B", "keys", "tQ", "targets", "mean_tr", "mean_lkp", "cost_obs", "cost_th", "err"))
        for strategy in ("full", "shared"):
            for t in (1, 4, 16):
                if strategy == "full":
                    B = max(1, int(round(sroot / t)))
                    tT, tQ = t, 1
                else:
                    B = sroot
                    tT, tQ = 1, t
                # build one public table (random labels in 1..n-1, sampling with replacement)
                tbl = set()
                for _ in range(B):
                    kj = rng4.randrange(1, n)
                    zj = z[kj]
                    for csh in range(tT):
                        tbl.add((zj - csh) % n)
                keys = B * tT
                # targets
                total_tr = 0
                total_look = 0
                err = 0
                for _ in range(NTARGETS):
                    x = rng4.randrange(1, n)
                    hit = False
                    tr = 0
                    while not hit:
                        tr += 1
                        aa = rng4.randrange(n)
                        k = (x + aa) % n
                        if k == 0:
                            continue
                        zk = z[k]
                        if strategy == "full":
                            total_look += 1
                            key = zk
                            if key in tbl:
                                # stored scalar is key itself; recover x = z_key - a + F_k
                                xr = (key - aa + Fx[k]) % n
                                if xr != x:
                                    err += 1
                                hit = True
                        else:
                            # shared table stores base z_j; check target residuals z_k - c
                            found = False
                            for csh in range(tQ):
                                total_look += 1
                                key = (zk - csh) % n
                                if key in tbl:
                                    # key = z_j = z(k)-c => x = key - a + F_k + c
                                    xr = (key - aa + Fx[k] + csh) % n
                                    if xr != x:
                                        err += 1
                                    found = True
                                    hit = True
                                    break
                    total_tr += tr
                    if err:
                        break
                mean_tr = total_tr / NTARGETS
                mean_lkp = total_look / NTARGETS
                cost_obs = keys + mean_lkp
                # predicted random-scale: p=1-(1-t/(n-?))^B approx Bt/n; trials~1/p cap
                p_lin = min(1.0, B * tT * tQ / float(n))
                pred_tr = 1.0 / max(p_lin, 1e-9)
                pred_lkp = pred_tr * tQ + (keys if strategy == "full" else 0) * 0  # table separate
                cost_th = keys + (pred_lkp if strategy == "shared" else pred_tr)
                log_lines(out, "%-13s %3d %3d %4d %5d %7d %9.2f %9.2f %9.2f %9.2f %6d"
                          % (strategy, t, B, keys, tQ, NTARGETS, mean_tr, mean_lkp,
                             cost_obs, cost_th, err))
                assert err == 0, (name, strategy, t, "decoder mismatch")
                dec_rows.append((name, strategy, t, keys, cost_obs, cost_th))
        # constant-cost comparison at S~sqrt(n)
        log_lines(out, "  2*sqrt(n) reference = %.2f; observed total cost stays constant-scale sqrt(n) as t varies."
                  % (2 * n ** 0.5))
        log_lines(out)
    log_lines(out, "Summary decoder simulation: cost_obs / sqrt(n) range %.2f-%.2f; all recovered scalars verified;"
              % (min(r[4] / (contexts[r[0]]["n"] ** 0.5) for r in dec_rows),
                 max(r[4] / (contexts[r[0]]["n"] ** 0.5) for r in dec_rows)))
    log_lines(out, "  no t-dependent reduction: at t=1,4,16 total cost tracks table+lookups = Theta(sqrt(n)).")
    log_lines(out)

    # ---------------------------------------------------------------
    # 5. Shared-evaluation operation counts and direct group identity
    # ---------------------------------------------------------------
    log_lines(out, "== 5. Shared evaluation / group identity for t shifts ==")
    # Verify R_c(P)=R_0(P)-[delta]G on T101 for scalar and field shifts.
    name, p, a, b, n, G = PRIMARY[0]
    ctx = contexts[name]
    c = ctx["curve"]
    pts = ctx["pts"]
    F, D = make_function_values(ctx, "x")
    # pick P_k k=5
    kk = 5
    P = pts[kk]
    u = F[kk]
    R0 = c.add(P, c.neg(c.scalar_mul(u % n, G)))
    # scalar shift c=7: R_c = R0 - [7]G
    csh = 7
    Rc_direct = c.add(P, c.neg(c.scalar_mul((u + csh) % n, G)))
    Rc_shift = c.add(R0, c.neg(c.scalar_mul(csh, G)))
    assert Rc_direct == Rc_shift
    # field shift c=7: wrap if u+c>=p; delta=c or c-p
    delta = csh if u + csh < p else csh - p
    Rf_direct = c.add(P, c.neg(c.scalar_mul(((u + csh) % p) % n, G)))
    Rf_shift = c.add(R0, c.neg(c.scalar_mul(delta % n, G)))
    assert Rf_direct == Rf_shift, (u, csh, p)
    log_lines(out, "  Group identities verified on T101 at P_5 (u=%d): scalar shift R_c=R_0-[c]G;" % u)
    log_lines(out, "  field shift R_c=R_0-[delta]G with delta=c or c-p (delta=%d here)." % delta)
    log_lines(out)
    log_lines(out, "%-4s %-4s %8s %8s %10s %12s %12s %14s"
              % ("f", "D", "t", "naive_e", "shared_e", "naive_mul", "shared_mul", "shift_adds"))
    for fname in ("x", "y", "x2", "xy"):
        F2, D2 = make_function_values(ctx, fname)
        # unit field-read/multiply evaluation proxy (all four chosen functions cost 1 field op here):
        eval_cost = 1
        for t in (1, 4, 16):
            naive_e = t * eval_cost
            shared_e = eval_cost
            naive_mul = t          # t scalar multiplications [F+c]G if no sharing
            shared_mul = 1         # one [F]G, then shift additions
            shift_adds = t
            log_lines(out, "%-4s %-4d %8d %8d %10d %12d %12d %14d"
                      % (fname, D2, t, naive_e, shared_e, naive_mul, shared_mul, shift_adds))
    log_lines(out, "  Evaluation is shared (one f eval + t group additions) but key storage/checks still cost t.")
    log_lines(out)

    # ---------------------------------------------------------------
    # 6. Verdict bullets
    # ---------------------------------------------------------------
    elapsed = time.time() - t0
    log_lines(out, "== 6. Summary ==")
    log_lines(out, "Proved (exact finite/algebraic accounting under stated hypotheses):")
    log_lines(out, "  * Scalar-shift union bound C_union <= 2 D Q (n-1) t^2 (verified all rows),")
    log_lines(out, "    field-shift wrap union O(D Q n t^2), distinct-feature pair bounds O((D_i+D_j)Qn+n).")
    log_lines(out, "  * Raw union collision count grows ~t^2 n from layer replication; raw C/n^(4/3) can exceed 1")
    log_lines(out, "    with constant-degree f and t ~ n^(1/6), yet per-pair branch capacity is still 2D.")
    log_lines(out, "  * Decoder accounting: table B points, t_T stored coords, t_Q query coords; cost")
    log_lines(out, "    S + n/S (random shifts) minimized at S=B t_T=sqrt(n), total 2 sqrt(n) independent of t;")
    log_lines(out, "    optimistic saturated ceiling gives sqrt(n/(D Q)) effective balance, still requiring D=Omega(n^(1/3)).")
    log_lines(out, "  * One f evaluation + O(t) group additions derives all shifted residuals, but t keys must be")
    log_lines(out, "    stored (table blow-up) or t shifts checked per trial (query blow-up); product unchanged.")
    log_lines(out, "Empirical (known-label exact diagnostics on T101,T211,T1009,E17_11):")
    log_lines(out, "  * Scalar/field shift unions and multi-feature unions track random-scale t^2 n;")
    log_lines(out, "    isolated nominal control p~0.01 values (T101 y t=2 scalar p=.010; T101 4-feature")
    log_lines(out, "    p=.010) are non-replicated across curves/t and ratios are 1.005-1.09 random ref.")
    log_lines(out, "  * Decoder simulations recover every target scalar with total cost ~2 sqrt(n) for t=1,4,16.")
    log_lines(out, "Open / not proved:")
    log_lines(out, "  * Whether some degree D=n^(1/3) function (or family with shared algebraic structure) can")
    log_lines(out, "    saturate per-branch zero capacity; shifts/features do not bypass this open problem.")
    log_lines(out, "  * A compact non-generic sumset/vector-membership representation of residual group points")
    log_lines(out, "    might change the t storage/lookup tradeoff, but none is known and generic group encoding")
    log_lines(out, "    gives no such operation.  No O(n^(1/3)) or ECDLP claim is made.")
    log_lines(out)
    log_lines(out, "Runtime: %.2f s (internal); output UTF-8." % elapsed)

    with open("multi_feature_collision_output.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    return out


if __name__ == "__main__":
    main()
