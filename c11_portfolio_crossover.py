#!/usr/bin/env python3
# c11_portfolio_crossover.py
# C11-30: finite compatibility / cost certificate for the verified portfolio.
# Deterministic, standard library only.  No file is modified by this script.
#
# Evidence labels used in the output:
#   [EXACT]      exact integer or exact parameter-rule arithmetic
#   [LOG-INT]    certified log2 interval computed by exact integer squaring
#   [PROVED-UB]  proved upper bound with symbolic hidden factor D* kept symbolic
#   [PROVED-LB]  proved lower bound
#   [TOY]        exact finite fixture / toy measurement (not a proof at scale)
#   [HEURISTIC]  declared proxy / optimistic estimate, not an exact cost
#   [UNRESOLVED] first unresolved dependency; row stops here
#   [CONFLICT]   direct mathematical or interface conflict
#   [STOPPED]    invalid, refuted, or stopped claim (not included in the portfolio)

import math
import time

T0 = time.perf_counter()

# ---------------------------------------------------------------------------
# Exact integer helpers
# ---------------------------------------------------------------------------

def ceil_div(x, y):
    return (x + y - 1) // y

def ceil_log2_int(n):
    return (n - 1).bit_length()

def ceil_sqrt_int(n):
    r = math.isqrt(n)
    return r if r * r == n else r + 1

def ceil_sqrt_ratio(num, den):
    # least positive integer d with d^2 * den >= num, exact
    d = math.isqrt((num + den - 1) // den)
    while d * d * den < num:
        d += 1
    while d > 0 and (d - 1) * (d - 1) * den >= num:
        d -= 1
    return d

def floor_sqrt_bounds(n):
    s = math.isqrt(n)
    if s * s == n:
        return (s, s)
    return (s, s + 1)

# ---------------------------------------------------------------------------
# Certified log2 intervals by exact integer fixed-point squaring.
# Returns (lo, hi) floats with log2(x) in [lo,hi]; width = 2^-P.
# ---------------------------------------------------------------------------

_LOGCACHE = {}

def log2_interval(x, P=36):
    if x <= 0:
        raise ValueError("log2_interval requires x>0")
    if x == 1:
        return (0.0, 2.0 ** (-P))
    if x in _LOGCACHE:
        return _LOGCACHE[x]
    e = x.bit_length() - 1
    Q = 128
    while True:
        if Q >= e:
            lo = x << (Q - e)
            hi = lo
        else:
            sh = e - Q
            lo = x >> sh
            frac = x & ((1 << sh) - 1)
            hi = lo + (1 if frac else 0)
        bits = 0
        ok = True
        for _ in range(P):
            lo2 = lo * lo
            hi2 = hi * hi
            thresh = 2 << (2 * Q)  # 2 * 2^(2Q)
            if lo2 >= thresh:
                b = 1
            elif hi2 < thresh:
                b = 0
            else:
                ok = False
                break
            shift = Q + b
            lo = lo2 >> shift
            hi = (hi2 + ((1 << shift) - 1)) >> shift
            bits = (bits << 1) | b
        if ok:
            step = 1 << P
            ans = (e + bits / step, e + (bits + 1) / step)
            _LOGCACHE[x] = ans
            return ans
        Q *= 2

def iadd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def imul_pos(a, c):
    # multiply interval by positive exact integer/float scalar
    return (a[0] * c, a[1] * c)

def imax(a, b):
    return (max(a[0], b[0]), max(a[1], b[1]))

def iscale_log_pair(iv, p, q):
    # (p/q) * iv for positive integers p,q
    return (iv[0] * p / q, iv[1] * p / q)

def fmt_iv(iv, nd=12):
    return "[" + ("%." + str(nd) + "f") % iv[0] + "," + ("%." + str(nd) + "f") % iv[1] + "]"

def mid(iv):
    return 0.5 * (iv[0] + iv[1])

# ---------------------------------------------------------------------------
# Parameter rules (CODEX9 cost modeller convention: field bits M, Zhang n=3+M)
# ---------------------------------------------------------------------------

FIELD_SIZES = [256, 384, 521, 1024, 4096, 16384]

def base_params(M):
    n = 3 + M
    L = ceil_log2_int(n)
    a = ceil_sqrt_int(n)
    e_rad = ceil_div(n, 2 * a)
    A = 1 << e_rad
    B = A * A + 1
    return dict(M=M, n=n, L=L, a=a, e_rad=e_rad, A=A, B=B)

def make_schedule(M, c=12, cm=False):
    p = base_params(M)
    n, L, a, A, B = p['n'], p['L'], p['a'], p['A'], p['B']
    d = ceil_sqrt_ratio(c * n, L)
    g = ceil_div(a, d)
    Y = pow(B, g)
    # exact inequality flags
    b_odd = (B % 2 == 1)
    ba_gt = pow(B, a) > (1 << n)
    yd_ge = pow(Y, d) >= pow(B, a)
    gd_le = (g * d <= a + d)
    logB = log2_interval(B)
    logY = log2_interval(Y)
    logn = log2_interval(n)
    # exact dominance check:
    # generic: long >= local iff B^(8g) >= n^d
    # CM:      long >= local iff B^(16g) >= n^d
    expB = 8 * g if not cm else 16 * g
    long_dom = pow(B, expB) >= pow(n, d)
    long_iv = imul_pos(logY, 10.0)
    if not cm:
        local_iv = iadd(imul_pos(logY, 6.0), imul_pos(logn, d / 2.0))
    else:
        local_iv = iadd(imul_pos(logY, 6.0), imul_pos(logn, d / 4.0))
    joint_iv = long_iv if long_dom else local_iv
    # local term integer where possible
    return dict(p, c=c, cm=cm, d=d, g=g, Y=Y, logB=logB, logY=logY, logn=logn,
                b_odd=b_odd, ba_gt=ba_gt, yd_ge=yd_ge, gd_le=gd_le,
                flags=(b_odd and ba_gt and yd_ge and gd_le),
                long_dom=long_dom, long_iv=long_iv, local_iv=local_iv,
                joint_iv=joint_iv, Xn=math.sqrt(n * L))

# ---------------------------------------------------------------------------
# C9-2 finite-size radix sweep (charged parameter optimization)
# ---------------------------------------------------------------------------

def min_even_A_for(n, a):
    # least even A>=2 with (A^2+1)^a > 2^n; A=2k.
    # hi=2^(ceil(n/(2a))) is guaranteed sufficient.
    e_a = ceil_div(n, 2 * a)
    lo, hi = 1, 1 << e_a
    target = 1 << n
    while lo < hi:
        midk = (lo + hi) // 2
        if pow((2 * midk) ** 2 + 1, a) > target:
            hi = midk
        else:
            lo = midk + 1
    return 2 * lo

def log2_float_big(x):
    bl = x.bit_length()
    if bl <= 53:
        return math.log2(x)
    sh = bl - 53
    return math.log2(x >> sh) + sh

def radix_sweep(M, c=12):
    t0 = time.perf_counter()
    p = base_params(M)
    n, L, a0, e0, Ap = p['n'], p['L'], p['a'], p['e_rad'], p['A']
    acands = set(range(max(1, a0 - 15), a0 + 8))
    for k in range(max(1, e0 - 10), e0 + 6):
        ak = ceil_div(n, 2 * k)
        for da in (-1, 0, 1):
            if ak + da >= 1:
                acands.add(ak + da)
    acands = sorted(acands)
    configs = 0
    passed = 0
    pow_checks = 0
    best_pow2 = None
    best_any = None
    logn = math.log2(n)
    for a in acands:
        Ame = min_even_A_for(n, a)
        A_pow_rule = 1 << ceil_div(n, 2 * a)
        Acand = set()
        for A in (Ap // 2, Ap, Ap * 2, A_pow_rule // 2, A_pow_rule,
                  A_pow_rule * 2, Ap - 2, Ap + 2, Ame - 2, Ame, Ame + 2):
            if A >= 2 and A % 2 == 0:
                Acand.add(A)
        for A in sorted(Acand):
            B = A * A + 1
            pow_checks += 1
            ok_pow = pow(B, a) > (1 << n)
            if not ok_pow:
                # still count d configurations for charged sweep
                configs += a
                continue
            logB = log2_float_big(B)
            is_pow2 = (A & (A - 1)) == 0
            for d in range(1, a + 1):
                g = ceil_div(a, d)
                configs += 1
                if g * d < a or g * d > a + d:
                    continue
                passed += 1
                logY = g * logB
                long = 10.0 * logY
                local = 6.0 * logY + 0.5 * d * logn
                joint = long if long >= local else local
                rec = dict(M=M, n=n, L=L, a=a, A=A, e_rad=ceil_div(n, 2 * a),
                           B=B, d=d, g=g, joint=joint, long=long, local=local,
                           Y=pow(B, g), logY_float=logY)
                if is_pow2 and (best_pow2 is None or joint < best_pow2['joint']):
                    best_pow2 = rec
                if best_any is None or joint < best_any['joint']:
                    best_any = rec
    best_pub = best_pow2
    elapsed = time.perf_counter() - t0
    for rec in (best_pub, best_any):
        if rec is not None:
            # certified values for finalists
            logB = log2_interval(rec['B'])
            logY = imul_pos(logB, rec['g'])
            logn = log2_interval(n)
            long_iv = imul_pos(logY, 10.0)
            local_iv = iadd(imul_pos(logY, 6.0), imul_pos(logn, rec['d'] / 2.0))
            dom = pow(rec['B'], 8 * rec['g']) >= pow(n, rec['d'])
            rec['logB_iv'] = logB
            rec['logY_iv'] = logY
            rec['long_iv'] = long_iv
            rec['local_iv'] = local_iv
            rec['joint_iv'] = long_iv if dom else local_iv
            rec['long_dom'] = dom
            rec['flags'] = (rec['B'] % 2 == 1 and pow(rec['B'], rec['a']) > (1 << n)
                            and rec['g'] * rec['d'] >= rec['a']
                            and rec['g'] * rec['d'] <= rec['a'] + rec['d'])
    return dict(acands=acands, configs=configs, passed=passed,
                pow_checks=pow_checks, elapsed=elapsed,
                best_pub=best_pub, best_any=best_any)

# ---------------------------------------------------------------------------
# Per-schedule exact ledger quantities
# ---------------------------------------------------------------------------

def schedule_ledger(M, c=12, cm=False):
    s = make_schedule(M, c=c, cm=cm)
    n, a, B, Y, d, g = s['n'], s['a'], s['B'], s['Y'], s['d'], s['g']
    logY, logn = s['logY'], s['logn']
    Jstar = a * (B - 1) * (B - 1) // 4
    logJ = log2_interval(Jstar + 1)
    R = math.isqrt(Jstar)
    Lmult = (2 * R) // B + 1
    mmax = pow(Lmult, a - 2) if a >= 2 else 1
    logm = log2_interval(mmax)
    # generic h1 bound and CM h1 bound
    h1_generic = d
    # CM: m places s.t. Y^m >= 2^(n/2) (conservative integer m), h1 <= m+1
    m_places = 0
    target = 1 << n
    cur = 1
    while cur * cur <= target:
        cur *= Y
        m_places += 1
    h1_cm = m_places + 1
    h1_bound = h1_cm if cm else h1_generic
    # H_h values and dense certificate buffers
    H1 = (4 * B * B) // 3
    H2 = (8 * B * B) // 3
    H3 = 4 * B * B
    logH1p = log2_interval(H1 + 1)
    # K / s / N proxies
    s_proxy = a + g * d
    h0_u = 4 * d - 1
    if cm:
        h1_proxy = h1_bound
    else:
        h1_proxy = d
    e0_u = (h0_u + 9 * h1_proxy) * Y * Y
    e0_signed = (2 * d + 1 + 9 * h1_proxy) * Y * Y
    K_proxy_u = max(4 * Y * Y, 128 * s_proxy * s_proxy * (e0_u + 1))
    e0_loc_u = (h0_u + h1_proxy) * Y * Y
    K_loc_proxy = max(4 * Y * Y, 34 * (e0_loc_u + 1))
    K_lower = 4 * Y * Y
    N_lower = K_lower + 1
    C0_proxy = K_proxy_u // (2 * B * B)
    J0_proxy = C0_proxy * C0_proxy + 1
    pair_old_proxy = 3 * K_proxy_u * J0_proxy
    pair_new_proxy = (2 * J0_proxy - 1) * K_proxy_u
    # frequency products
    Y2 = Y * Y
    Y4 = Y2 * Y2
    Y6 = Y4 * Y2
    Y8 = Y4 * Y4
    Y10 = Y8 * Y2
    # query bounds (C10-1)
    NC_safe = 8 * a * B + 2
    Nord = (a - 1) * (8 * a * B - 4 * a + 2)
    prefix_witness = (a - 1) * (2 * R + 1)
    sphere_log_scan = NC_safe * (Jstar + 1)
    ball_detect = NC_safe
    ball_prefix_one = NC_safe + prefix_witness
    ball_prefix_all = NC_safe + NC_safe * prefix_witness
    # shell determinant bit-length bound (paper Big-O expression evaluated exactly in log)
    sqrtH1 = floor_sqrt_bounds(H1)
    # log2(1+2*sqrt(H1)) interval
    low_arg = 1 + 2 * sqrtH1[0]
    high_arg = 1 + 2 * sqrtH1[1]
    log_1p2sqrt = (log2_interval(low_arg)[0], log2_interval(high_arg)[1])
    # log2 of the paper bound (H_h+2)*2h*log2(1+2 sqrt(H_h)) bits
    loglog_lo = math.log2(max(1e-300, log_1p2sqrt[0])) - 1e-12
    loglog_hi = math.log2(max(1e-300, log_1p2sqrt[1])) + 1e-12
    log_det1_bits = (log2_interval(H1 + 2)[0] + math.log2(2.0) + loglog_lo,
                     log2_interval(H1 + 2)[1] + math.log2(2.0) + loglog_hi)
    out = dict(s)
    out.update(dict(
        Jstar=Jstar, logJ=logJ, R=R, Lmult=Lmult, mmax=mmax, logm=logm,
        h1_bound=h1_bound, h1_cm=h1_cm, h1_generic=h1_generic,
        H1=H1, H2=H2, H3=H3, logH1p=logH1p,
        H1_buffer_bytes=(H1 + 1) * 8, H1_3buffers_bytes=3 * (H1 + 1) * 8,
        H1_dense_table_entries=B * (H1 + 1),
        s_proxy=s_proxy, K_lower=K_lower, N_lower=N_lower,
        K_proxy_u=K_proxy_u, K_loc_proxy=K_loc_proxy,
        logK_lower=log2_interval(K_lower),
        logK_proxy=log2_interval(K_proxy_u),
        logK_loc_proxy=log2_interval(K_loc_proxy),
        logN_lower=log2_interval(N_lower),
        C0_proxy=C0_proxy, J0_proxy=J0_proxy,
        pair_old_proxy=pair_old_proxy, pair_new_proxy=pair_new_proxy,
        log_pair_old=log2_interval(pair_old_proxy),
        log_pair_new=log2_interval(pair_new_proxy),
        Y2=Y2, Y4=Y4, Y6=Y6, Y8=Y8, Y10=Y10,
        logY2=log2_interval(Y2), logY4=log2_interval(Y4),
        logY6=log2_interval(Y6), logY8=log2_interval(Y8),
        logY10=log2_interval(Y10),
        NC_safe=NC_safe, Nord=Nord, prefix_witness=prefix_witness,
        sphere_log_scan=sphere_log_scan,
        log_sphere_scan=log2_interval(sphere_log_scan),
        log_NC=log2_interval(NC_safe), log_Nord=log2_interval(Nord),
        log_prefix=log2_interval(prefix_witness),
        log_ball_prefix_one=log2_interval(ball_prefix_one),
        log_ball_prefix_all=log2_interval(ball_prefix_all),
        ball_detect=ball_detect, ball_prefix_one=ball_prefix_one,
        ball_prefix_all=ball_prefix_all,
        log_det1_bits=log_det1_bits,
        interior_flag_mmax_lt_p=(mmax < (1 << (M - 1))),
    ))
    return out

# ---------------------------------------------------------------------------
# Option metadata and compatibility matrix
# ---------------------------------------------------------------------------

OPTIONS = [
    (1,  "C9-1", "Interpolation inverse-removal / strict-positivity shifts"),
    (2,  "C9-2", "Radix selection (finite-size parameter sweep, rounding cliffs)"),
    (3,  "C10-1", "Ball aggregation (one-solution balls, multiplicity)"),
    (4,  "C10-2", "Signed odd-step annihilator chains"),
    (5,  "C10-3", "Anisotropic top-digit / range-tiling (center elimination)"),
    (6,  "C10-4", "Exact pole-divisor local net denominators"),
    (7,  "C10-E8", "Branch negation pairing (C10-6 Part A)"),
    (8,  "C10-E9", "Local p-integral Lemma 6.1 shell weights (C10-6 Part B)"),
    (9,  "C10-E15", "Quadratic exponent reduction on exact scalar sphere"),
    (10, "C10-E18c", "Corrected h0-only column planning (h=t removal excluded)"),
    (11, "C11-01", "Radial ball table merging E15 with C10-1"),
    (12, "C11-04", "Section-8 exact oracle fixture (verification only)"),
    (13, "C11-08", "Transposed final specialization functional"),
    (14, "C11-09", "Shell polynomial identity certificates (verification)"),
    (15, "C11-10", "Adaptive conformal-circle extrapolation (Section 9)"),
    (16, "C11-19", "Base-complexity height accounting (individual/centred/support)"),
    (17, "C11-20L", "Localized certified Stage-1 rejection / coarse acceptance"),
    (18, "CM-sqrt6", "CM matrix gate sqrt6 for ordinary j=0 / j=1728 families"),
]

# Default relation: compatible under shared standing hypotheses, no joint implementation proof.
REL = {}

def setrel(i, j, code_ij, code_ji, note):
    REL[(i, j)] = (code_ij, code_ji, note)

# --- explicit relations (i<j) ---
setrel(1, 3, "C", "C", "C9-1 bounds valid on full ball domain; recompute bounds")
setrel(1, 9, "C", "C", "E15 reduces active pairs; compare W_red+1 vs W_C9; shared shifts/undo")
setrel(1, 11, "d", "D", "C11-01 uses C9-1 positive shifts and group unit undo")
setrel(1, 18, "C", "C", "C9-1 algebra applies to rank-4 paired query; M_J/J factors add fixed bases absorbed in D*")
setrel(2, 8, "P", "P", "radix changes B,a,H_h; shell-weight construction/e_p must be redone")
setrel(2, 14, "P", "P", "radix changes H_h and certificate buffer sizes")
setrel(2, 18, "P", "P", "CM uses d24=ceil sqrt(24n/L); joint finite-size radix/CM sweep not audited; generic envelope stays sqrt12")
setrel(3, 5, "P", "P", "cap/full-ellipsoid and prefix/moment mode change verdict; arbitrary centers unproven; moment extraction reverses L=2 conclusion")
setrel(3, 7, "P", "P", "rank-2 search sign +1 compatible; rank-1 order ball mixes radii parity; split parity or use exact spheres")
setrel(3, 9, "X", "X", "CONFLICT: E15 Q_J=0 fails on ball interior; no nonzero quadratic identity on ball J>=2; only shell-by-shell or C11-01 radial merge")
setrel(3, 11, "D", "d", "C11-01 is the compatible radial-table merge of C10-1 and E15; fallback plain C10-1")
setrel(3, 16, "C", "C", "first-moment amplitude adds O(log J*) bits; charge c_mom and height bookkeeping")
setrel(3, 17, "P", "P", "ball/prefix sum with staged certified precision not tested")
setrel(3, 18, "P", "P", "scalar index remains single scalar; rank-4 J_T/M_J factors must be carried; not tested on ball/prefix evaluator")
setrel(4, 10, "C", "C", "valid h0-only removal leaves max h0=2t-1 for t>=3; combined factor count exact")
setrel(4, 18, "P", "P", "CM generalized gate allows negative digits, but signed recoding of mixed I/J chain not independently verified")
setrel(5, 7, "P", "P", "order-phase parity mixing over weighted/top-digit ball; search sign +1 remains")
setrel(5, 9, "X", "X", "CONFLICT: weighted ellipsoid/ball inequality incompatible with E15 exact-sphere identity")
setrel(5, 11, "P", "P", "C11-01 proven for unweighted R(z)<=J; weighted-ellipsoid extension unverified")
setrel(5, 13, "C", "C", "node values feed transposed functional; no new interpolation node count")
setrel(5, 18, "P", "P", "rank-4 generalized gate with arbitrary top-digit centers not tested")
setrel(5, 16, "P", "P", "dimension D=p+1 changes norms and height bounds; not tested")
setrel(5, 17, "P", "P", "weighted top-ball evaluator with staged precision not tested")
setrel(6, 8, "C", "C", "different denominators: net clearing Q(S) vs Lemma 6.1 D_w/M0; compatible, do not double-count; both preproc charged")
setrel(6, 9, "C", "C", "K_loc uses index bounds; E15 reduces unit-exponent pair count W,N; independent objects")
setrel(6, 10, "C", "C", "recompute local pair maxima after column plan; s^2 factor removed only in paper K, not K_loc")
setrel(6, 18, "P", "P", "pole clearing for generalized rank-4 CM gate not independently verified")
setrel(7, 9, "C", "C", "parity sign constant on exact sphere; E15 preserves sphere values")
setrel(7, 10, "C", "C", "branch count 2^s -> 2^(s-1); s reductions interact with one-bit saving")
setrel(7, 13, "C", "C", "combine branch weights W_eps + sign W_-eps before folding into gamma; compatible")
setrel(7, 18, "C", "C", "parity checked: D_(i,0,-1,0)=i^2+i+1=1 mod2 (search), D_(i,0)=i^2=i (order); exact-sphere order sign per sphere")
setrel(8, 11, "C", "C", "D_w/cleared scalar weight enters radial table T_j; compatible conditional on e_p/table interface")
setrel(8, 14, "P", "P", "shell certificate verifies candidate R_h; does not construct p-integral weights or e_p=0 at scale")
setrel(8, 17, "P", "P", "e=0 modulus reduction changes staged precision p-adic ledger; not tested together")
setrel(8, 18, "P", "P", "Lemma 6.1 shell system unchanged by rank 4; combined execution not tested")
setrel(9, 10, "C", "C", "re-optimize lambda breakpoints after column plan changes affine index maps")
setrel(9, 11, "D", "d", "C11-01 requires E15 reduction; W_eff=W_red+1; reject if W_eff>=W_C9")
setrel(9, 12, "P", "V", "C11-04 oracle did not implement E15; verification fixture is independent")
setrel(9, 18, "P", "P", "E15 reduction on rank-4 generalized gate/M_J exponents not verified")
setrel(10, 18, "P", "P", "support-adaptive pruning on CM paired columns not verified; CM note fixes 4 columns")
setrel(11, 13, "P", "P", "ring-valued node values in transposed accumulator require full M0; interface untested")
setrel(11, 15, "P", "P", "compressed ring-table geometric sum under optimized extrapolation precision untested")
setrel(11, 16, "P", "P", "ring table extra degree m-1 and (m M0) factor must be retained in height ledger")
setrel(11, 17, "P", "P", "radial ring table with staged certified precision untested")
setrel(11, 18, "P", "P", "E15+C10-1 radial table on rank-4 CM scalar query not verified")
setrel(12, 13, "V", "V", "C11-04 oracle is verification-only; does not modify transposed step")
setrel(13, 16, "C", "C", "transposed stores R-records; height accounting on bases/node values compatible; scalar divisibility check weaker")
setrel(13, 17, "P", "P", "staged rejection/coarse acceptance must certify mod-M0 node values; untested")
setrel(13, 18, "P", "P", "rank-4 generalized gate node values + branch postmap; transposition algebra independent but untested")
setrel(14, 8, "P", "P", "certificate verifies shell weights but still needs H_h dense buffers and e_p construction")
setrel(15, 17, "P", "P", "optimized extrapolation precision vs staged coarse levels not tested")
setrel(15, 18, "C", "C", "CM changes h1/interval count; extrapolation per scale group unchanged but re-derive parameters")
setrel(16, 17, "P", "P", "height accounting with staged certificate trace not tested")
setrel(16, 18, "P", "P", "CM adds J/M_J fixed bases to height product; not computed")
setrel(17, 18, "P", "P", "localized staged precision on rank-4 CM node evaluator not tested")

VERIFY_ONLY = {12, 14}

def relation(i, j):
    if i == j:
        return ("-", "-", "")
    if i < j:
        if (i, j) in REL:
            return REL[(i, j)]
        if i in VERIFY_ONLY or j in VERIFY_ONLY:
            return ("V", "V", "verification-only/preprocessing certificate; no algorithm-state change")
        return ("C", "C", "compatible on shared standing hypotheses; no independent joint implementation test")
    else:
        a, b, note = relation(j, i)
        return (b, a, note)

# ---------------------------------------------------------------------------
# Print helpers
# ---------------------------------------------------------------------------

def hr(title):
    print()
    print("=" * 100)
    print(title)
    print("=" * 100)

def print_param_row(label, s):
    p = s
    print("%-16s M=%-5d n=%-5d L=%-2d a=%-3d A_rad=%-20d B=A^2+1=%-40d d=%-3d g=%-2d Y=B^g=%s"
          % (label, p['M'], p['n'], p['L'], p['a'], p['A'], p['B'], p['d'], p['g'], str(p['Y'])))
    print("   flags: B_odd=%s B^a>2^n=%s Y^d>=B^a=%s gd<=a+d=%s ALL=%s | log2Y=%s | log2n=%s"
          % (p['b_odd'], p['ba_gt'], p['yd_ge'], p['gd_le'], p['flags'],
             fmt_iv(p['logY']), fmt_iv(p['logn'])))
    dom = "LONG" if p['long_dom'] else "LOCAL"
    print("   long=10log2Y=%s local=%s dominant=%s joint_max=%s joint_max/Xn=%.9f"
          % (fmt_iv(p['long_iv']), fmt_iv(p['local_iv']), dom, fmt_iv(p['joint_iv']),
             mid(p['joint_iv']) / p['Xn']))

# ===========================================================================
# MAIN OUTPUT
# ===========================================================================

hr("C11-30 PORTFOLIO COMPATIBILITY / COST CERTIFICATE")
print("Deterministic standard-library script. Field bit sizes M=256,384,521,1024,4096,16384.")
print("Zhang bit parameter convention: n = 3 + ceil(log2 q) = 3 + M; L = ceil(log2 n); a = ceil(sqrt n);")
print("A_rad = 2^ceil(n/(2a)); B = A_rad^2 + 1; d = ceil(sqrt(c n / L)) with c=12 (generic) or c=24 (CM);")
print("g = ceil(a/d); Y = B^g. D* = 2^{O(sqrt n)} is kept symbolic everywhere and is never set to zero or one.")
print("Evidence labels: [EXACT], [LOG-INT], [PROVED-UB], [PROVED-LB], [TOY], [HEURISTIC], [UNRESOLVED], [CONFLICT], [STOPPED].")
print()

hr("SECTION 1. PUBLISHED PARAMETER TUPLES, CM sqrt6 TUPLES, AND CHARGED RADIX SWEEP")
all_sched = {}
sweeps = {}
for M in FIELD_SIZES:
    p12 = make_schedule(M, 12, False)
    p24 = make_schedule(M, 24, True)
    all_sched[(M, 'pub')] = p12
    all_sched[(M, 'cm')] = p24
    sw = radix_sweep(M, 12)
    sweeps[M] = sw
    print("-" * 100)
    print("M = %d" % M)
    print_param_row("PUB generic c=12", p12)
    print_param_row("CM special c=24", p24)
    bp = sw['best_pub']
    ba = sw['best_any']
    if bp is not None:
        print("   C9-2 best public-A passing config [EXACT sweep + certified finalist]:")
        print("      a=%d d=%d g=%d A=%d logB=%s logY=%s long=%s local=%s joint=%s"
              % (bp['a'], bp['d'], bp['g'], bp['A'], fmt_iv(bp['logB_iv']), fmt_iv(bp['logY_iv']),
                 fmt_iv(bp['long_iv']), fmt_iv(bp['local_iv']), fmt_iv(bp['joint_iv'])))
    if ba is not None:
        print("   C9-2 best arbitrary-even-A passing config [CONDITIONAL: non-power-of-two A proof-guide check]:")
        print("      a=%d d=%d g=%d A=%d logB=%s logY=%s long=%s local=%s joint=%s"
              % (ba['a'], ba['d'], ba['g'], ba['A'], fmt_iv(ba['logB_iv']), fmt_iv(ba['logY_iv']),
                 fmt_iv(ba['long_iv']), fmt_iv(ba['local_iv']), fmt_iv(ba['joint_iv'])))
    print("   Charged parameter optimization: a_candidates=%d configs_checked=%d passed_4_inequalities=%d bigint_pow_checks=%d elapsed=%.4fs"
          % (len(sw['acands']), sw['configs'], sw['passed'], sw['pow_checks'], sw['elapsed']))

# ---------------------------------------------------------------------------
hr("SECTION 2. PER-SIZE EXACT LEDGER CORE QUANTITIES (PUBLISHED GENERIC AND CM SPECIAL)")
ledgers = {}
for M in FIELD_SIZES:
    for key in ('pub', 'cm'):
        ledgers[(M, key)] = schedule_ledger(M, 12 if key == 'pub' else 24, key == 'cm')

for M in FIELD_SIZES:
    print("-" * 100)
    print("M = %d  (n = %d)" % (M, 3 + M))
    for key, name in (('pub', 'PUBLISHED GENERIC c=12'), ('cm', 'CM SPECIAL c=24 (j=0/1728 only)')):
        Lg = ledgers[(M, key)]
        print("  [%s]" % name)
        print("    params: a=%d A_rad=%d B=%d d=%d g=%d Y=%d"
              % (Lg['a'], Lg['A'], Lg['B'], Lg['d'], Lg['g'], Lg['Y']))
        print("    displayed: long=%s local=%s dominant=%s joint_max=%s Xn=%.9f joint/Xn=%.9f"
              % (fmt_iv(Lg['long_iv']), fmt_iv(Lg['local_iv']),
                 "LONG" if Lg['long_dom'] else "LOCAL", fmt_iv(Lg['joint_iv']),
                 Lg['Xn'], mid(Lg['joint_iv']) / Lg['Xn']))
        print("    h1 bound: %d (CM m_places+1=%d; generic d=%d) | s_proxy=a+gd=%d [HEURISTIC: constant in s unresolved]"
              % (Lg['h1_bound'], Lg['h1_cm'], Lg['h1_generic'], Lg['s_proxy']))
        print("    J*=%d log2(J*+1)=%s R=%d L_mult=%d m_max=L^(a-2)=%d log2=%s p>m_max_check=%s"
              % (Lg['Jstar'], fmt_iv(Lg['logJ']), Lg['R'], Lg['Lmult'], Lg['mmax'],
                 fmt_iv(Lg['logm']), Lg['interior_flag_mmax_lt_p']))
        print("    H1=%d log2(H1+1)=%s H1_64bit_buffer_bytes=%d 3buffers=%d dense_table_entries=%d"
              % (Lg['H1'], fmt_iv(Lg['logH1p']), Lg['H1_buffer_bytes'],
                 Lg['H1_3buffers_bytes'], Lg['H1_dense_table_entries']))
        print("    H2=%d H3=%d | shell determinant bit bound h=1: log2(bits)=%s (approx %.3e bits, %.2f GiB)"
              % (Lg['H2'], Lg['H3'], fmt_iv(Lg['log_det1_bits']),
                 math.pow(2.0, mid(Lg['log_det1_bits'])),
                 math.pow(2.0, mid(Lg['log_det1_bits'])) / (8.0 * (1 << 30))))
        print("    K: [PROVED-LB] K>=4Y^2=%d log2=%s ; [PROVED-UB] K<=D*Y^2 (D* not set)"
              % (Lg['K_lower'], fmt_iv(Lg['logK_lower'])))
        print("    K proxies [HEURISTIC: H_W=Y,H_C=1,sum b^2=h1*Y^2,s=a+gd]: paper=%s loc=%s"
              % (fmt_iv(Lg['logK_proxy']), fmt_iv(Lg['logK_loc_proxy'])))
        print("    N: [PROVED-LB] N>=K+1>=%d log2=%s ; [PROVED-UB] N<=D*Y^2 ; C9-1 N'<=1+E*+(2J0-1)K r0"
              % (Lg['N_lower'], fmt_iv(Lg['logN_lower'])))
        print("    J0 proxy=%d pair_old=3KJ0(r0=1)=%d log2=%s pair_new=(2J0-1)K(r0=1)=%d log2=%s ratio_bits=%.6f [HEURISTIC]"
              % (Lg['J0_proxy'], Lg['pair_old_proxy'], fmt_iv(Lg['log_pair_old']),
                 Lg['pair_new_proxy'], fmt_iv(Lg['log_pair_new']),
                 mid(Lg['log_pair_old']) - mid(Lg['log_pair_new'])))
        print("    W: [PROVED-UB] W_new<=sum(u+s)<=(2J0-1)r<=(2/3)W_old, 3J0r<=D* ; e unresolved, M0=p^(e+1) (M0>=p [PROVED-LB])")
        print("    frequencies: Y^2 log2=%s Y^4=%s Y^6=%s Y^8=%s Y^10=%s (Y^4 exact=%d)"
              % (fmt_iv(Lg['logY2']), fmt_iv(Lg['logY4']), fmt_iv(Lg['logY6']),
                 fmt_iv(Lg['logY8']), fmt_iv(Lg['logY10']), Lg['Y4']))
        print("    N_f<=D*Y^4 [PROVED-UB]; number of low tables=2g+2=%d; table periods<=B^2 n^{O(1)} [PROVED-UB]"
              % (2 * Lg['g'] + 2))
        print("    queries C10-1: N_C<=(8aB+2)=%d log2=%s ; N_ord=%d log2=%s ; sphere_scan=N_C*(J*+1)=%d log2=%s"
              % (Lg['NC_safe'], fmt_iv(Lg['log_NC']), Lg['Nord'], fmt_iv(Lg['log_Nord']),
                 Lg['sphere_log_scan'], fmt_iv(Lg['log_sphere_scan'])))
        print("      ball_detect=%d log2=%s ; prefix_per_witness=(a-1)(2R+1)=%d log2=%s ; ball+one_prefix=%d log2=%s"
              % (Lg['ball_detect'], fmt_iv(Lg['log_NC']), Lg['prefix_witness'],
                 fmt_iv(Lg['log_prefix']), Lg['ball_prefix_one'], fmt_iv(Lg['log_ball_prefix_one'])))
        print("      ball+prefix_all_centers=%d log2=%s ; moment mode adds O(sqrt a)c_mom weighted calls [UNVERIFIED evaluator]"
              % (Lg['ball_prefix_all'], fmt_iv(Lg['log_ball_prefix_all'])))
        print("    M0/e/U_Z/D_Z/auxiliary primes: [UNRESOLVED] e and M0=p^(e+1) unspecified by n;")
        print("      D_Z=(m-1)W, U_Z=(2C+1)^s M0^h(mM0)^W, ell>D_Z+sum deg V_j+2; auxiliary-prime count unresolved.")
        print("    interpolation memory: [PROVED-UB] S<=D*(K+N)<=D*Y^2 bits; transposed ~N+1 R-records; radial table (J*+1)(K+1)m log2 M0 bits [UNRESOLVED K,m,M0]")
        print("    lattice dimensions: scalar k0_max=a-1=%d ; s=a+gd proxy=%d ; intervals d'<=h1<=%d ; C10-3 D=p_top+1 unresolved"
              % (Lg['a'] - 1, Lg['s_proxy'], Lg['h1_bound']))
        print("    precision: paper extrapolation P=16*l0, l0=1024*Lambda0; C11-10 reduces per-scale-group (see Section 5);")
        print("      node ring modulus M0=p^(e+1) unresolved; C11-04 toy uses e=2,M0=27,dps=120; C11-20 uses E=1/4 or P=32 bits.")

# ---------------------------------------------------------------------------
hr("SECTION 3. COMPATIBILITY MATRIX (18 OPTIONS; structural, size-independent)")
print("Legend: C=compatible on shared standing hypotheses; D=row depends on column; d=column depends on row;")
print("        P=partially/conditionally compatible or cross-combination unverified; X=direct conflict;")
print("        V=verification-only/preprocessing certificate (no algorithm-state change); -=diagonal.")
print()
short = [o[1] for o in OPTIONS]
# header
print("row\\col".ljust(10) + "".join(s.rjust(10) for s in short))
for i, si, _ in OPTIONS:
    line = si.ljust(10)
    for j, sj, _ in OPTIONS:
        code = relation(i, j)[0]
        line += code.rjust(10)
    print(line)
print()
print("Explicit conflict/dependency notes (i<j):")
for (i, j), (cij, cji, note) in sorted(REL.items()):
    if cij in ('X', 'D', 'd') or cji in ('X', 'D', 'd') or cij == 'P' or cji == 'P' or 'CONFLICT' in note:
        print("  %-8s / %-8s : %s/%s : %s" % (OPTIONS[i - 1][1], OPTIONS[j - 1][1], cij, cji, note))

hr("SECTION 4. PER-SIZE OPTION STATUS AND INVALID/STOPPED CLAIMS")
print("Status codes: E=exact/parameter-checked at this size; C=conditional/unresolved or cross-combination unverified;")
print("              S=stopped/invalid claim at scale; V=verification-only fixture (size-independent).")
print("All six sizes have the same structural statuses; the table records size-specific exact checks where they exist.")
print()
print("%-10s %-24s %s" % ("option", "status", "first unresolved dependency / exclusion note"))
print("-" * 100)
status_lines = {
    1: ("E/C", "local algebra proof+toy; N/W/K-pair formulas exact; first unresolved: exact K/e0/s and D* for numeric N; compatible with ball only on full ball-domain bounds"),
    2: ("E/C", "exact finite-size sweep charged; public-A configuration exact-inequality valid; non-power-of-two A_rad needs proof-guide check; rounding cliff only, no leading constant"),
    3: ("C", "conditional on unproven Section-8 prefix/geometric table sum and moment evaluator; order-phase moment/multiplicity caveat; p>m_max holds at all six sizes (see checks below)"),
    4: ("E/C", "signed Prop 3.2 proof+toy; h0<=2d+1, h1<=d unchanged; e0 proxy only; first unresolved: exact s,e0 and D*"),
    5: ("C", "coverage/width verified; cap |y|<=Y vs full ellipsoid changes savings; arbitrary-center evaluator compatibility unproven; moment+center elimination tradeoff unresolved"),
    6: ("E/C", "local denominators proof+toy; K_loc formula exact relative to K_paper but numerical s=O(a+gd) constant unresolved; H_h,D_w,M0,frequency Y^4 unchanged"),
    7: ("E/C", "exactly one bit branch saving; rank-2 sign +1, rank-1 sphere sign (-1)^(1-C-J); order-phase ball parity needs split/exact spheres"),
    8: ("S", "STOPPED at scale: e_p=0 verified only toy grid B=5,17 h<=3; no uniform construction; H_h dense buffers at B=65537; cannot substitute e=0"),
    9: ("E/X", "exact-sphere proof+toy; conflicts with C10-1 ball and C10-3 ellipsoid; loses to C9-1 whole-pair in many rows; compare B_C9; D* only"),
    10: ("E/C", "only h=0 W_e=1 removal valid; h0 stays 2t-1 (5, not 3), savings 0.80-1.27 bits not 2.15-2.48; generic rank reduction STOPPED"),
    11: ("C/D", "requires E15+C10-1; W_eff=W_red+1; ring-valued table and compressed geometric Fourier sum unproven; improves only if W_eff<W_C9; fallback lambda=0"),
    12: ("V", "TOY oracle GR(27,3) 541 assertions; verification only, size-independent; does not verify full paper or rank-4 CM"),
    13: ("E/C", "PROOF+toy transposition; N unchanged; weight generation may offset O(N) accumulation; scalar divisibility check weaker on malformed input"),
    14: ("V/S", "PROOF+toy block certificate; dense H_h buffers at B=65537 (45.81 GB/buffer, 3 buffers 137.44 GB); STOP practical scalability claim only"),
    15: ("E/C", "rigorous conformal-circle extrapolation bounds + exact checks; hidden polynomial factors only; scenarios Lambda0=64,256,1024 exact; no leading change"),
    16: ("E/C", "individual/centred/support/degree/term-sum accounting verified toy; joint/ellipsoid STOPPED (0/dominated); shell folding/DP needed; first unresolved scale DP"),
    17: ("C/S", "GENERAL staged refinement STOPPED (P-mode calls worse); retain localized Stage-1 rejection+coarse acceptance in rounding/localized regimes only; interaction with extrapolation unverified"),
    18: ("E-special", "PROVED/verified only ordinary j=0/j=1728 families under CM matrix gate, odd-block/admissibility and Zhang Thm 1.2 hypotheses; generic stays sqrt12; no O(n^(1/3)) or practical claim"),
}
for i, si, name in OPTIONS:
    st, note = status_lines[i]
    print("%-10s %-24s %s" % (si, st, note))
print()
print("Size-specific exact checks for C10-1 interiority (require p > m_max; p>2^(M-1) for M-bit prime field):")
for M in FIELD_SIZES:
    Lg = ledgers[(M, 'pub')]
    print("  M=%-5d m_max=%d log2(m_max)=%s < M-1=%d : %s"
          % (M, Lg['mmax'], fmt_iv(Lg['logm']), M - 1, Lg['interior_flag_mmax_lt_p']))
print()
print("Invalid/stopped claims explicitly EXCLUDED from the portfolio (do not include or add their bit savings):")
excluded = [
    "E18 original h=t endpoint removal W_(Mv+e)=W_e=1 and W_(Mv+2e)=Z_1: FALSE (counterexample W_10=3, W_11=10); h0 5->3 and 2.15-2.48 bit savings INVALID.",
    "C11-03 leading-constant claim via first-decisive prefix: STOPPED (no cheap simultaneous quadratic encoding; residual comparison not short; w unchanged).",
    "C11-06 orbit-averaged Gamma_0(4B) shell cutoff H_0=h(B+1)/2: only averaged identity; pointwise restoration fails for B=17,37; STOPPED as pointwise shell replacement.",
    "C11-07 separate quotient precision: generic valuations zero, all-middle generic has M_i=K; STOPPED as generic precision saving/2g or Y^4 reduction.",
    "C11-12 fixed/sublinear-h lower bound for radial cutoff: STOPPED (only growing-h coverage bound H_min(h)>=h(sqrt(B)-1)^2/4 proved; no fixed-h Omega(B^2)).",
    "C11-14 exact permutation symmetry of interval scales: genuine fixtures have trivial colored-data automorphism group; STOPPED as generic w reduction.",
    "C11-15 exact Gaussian phase coupling decomposition: cross-block Hessian rank grows with quotient factors; finite-character interface grows as M^r; STOPPED.",
    "C11-16 Walsh support of branch projection: beyond known one-bit parity only C(s,floor((s-1)/2)) for one minimal family (~0.5 log2 s bits), other families full parity class; no exponential sparsity.",
    "C11-18 unrestricted interval approximation lower bound: no theorem without amplification bound; only restricted bounded-amplification Omega(log L) holds; not a general w lower bound.",
    "C11-20 general staged precision: STOPPED (wide +160%/+394% calls; P-mode -34% saved calls; only localized Stage-1 rejection/coarse acceptance retained).",
    "C10-1 weighted moment/prefix Section-8 implementation, C10-3 arbitrary-center evaluator and ~12% saving, C10-4 practical secp256k1 rescue, local shell e=0 at scale, C11-01 unconditional improvement: NOT proved / conditional; treated as unresolved dependencies.",
    "Any O(n^(1/3)), practical-ECDLP, or generic leading-constant improvement claim: NOT verified; only CM special-family j=0/j=1728 sqrt6 theorem is verified (conditional on Zhang framework), generic stays sqrt12.",
]
for e in excluded:
    print("  - " + e)

# ---------------------------------------------------------------------------
hr("SECTION 5. OPTION-BY-OPTION CORRECTED FIGURES AND CHARGES")
option_notes = {
1: [
 "PROOF+TOY PASS (472/472 assertions; audit PASS with minor fixes). N'=1+E*+sum K_i(u_i+s_i)<=1+E*+(2J0-1)K r0 vs old 1+E*+3KJ0r0.",
 "Uniform pair-addend ratio (2J0-1)/(3J0): saving log2(3/2)=0.584963 bits on secp256k1-floor subset; old log2 160.024237 -> 159.439274; W old 3J0 log2 85.211116 -> new 84.626153 (2/3).",
 "Audit correction: conservative E*=260944800398526321419117260820, log2=97.719659 (same to 6 decimals); CRT register length O(W^2), not linear; sparse bounds can save more; O(1)-bit claim needs uniform bound.",
 "No leading-constant or Y-power change. Charge: one group-level series inverse, one truncated multiply of K+1 low records, share lift bookkeeping.",
],
2: [
 "EXACT parameter rule (4.1) + sweep PASS (audit PASS). Published baselines: M=256 (17,19,1) joint 172.159811; M=4096 (65,62,2) joint 1280; M=16384 (129,115,2) joint 2560.",
 "Published->g=1 candidate at M=16384: drop 888.98 bits = published excess 900.76 (893.49 g-ceil + 6.52 A_rad + 0.75 shape) minus candidate excess 11.78 (0 + 5.81 + 5.97).",
 "M=4096 published excess 511.68 = 505.39 g-ceil + 5.90 A_rad + 0.40 shape; g=1 min-even gives 768.32. These are finite rounding cliffs, NOT lower asymptotic constant; envelope min sqrt12 at alpha=sqrt12.",
 "Audit corrections: hidden branch-log d log2(2g+4) over all passing rows ranges M256 [4.46,195.0], M4096 [6.64,243.0], M16384 [7.61,483.0]; top-row 345/333.5 values are near-optimal only. Denoms H_h=(4/3)hB^2, not just B^2.",
 "Charge parameter optimization: exact configs/checks printed in Section 1 (tiny vs D*); non-power-of-two A_rad requires independent proof-guide check; published A_rad remains safe fallback.",
],
3: [
 "PROOF conditional + TOY (1195 assertions; audit conditional PASS; Section-8 prefix/geometric table sum and weighted moment explicitly UNVERIFIED).",
 "At M=256 (n=259): a=17,B=65537,J*=18,253,611,008 (log2(J*+1)=34.087463), R=135,105,L_mult=5; corrected multiplicity m<=L^(a-2)=5^15=2^34.83 (not 5^16).",
 "Radius query saving = J*+1 factor per center (34.09 bits at 256); prefix extraction <=(a-1)(2R+1)=4,323,376 queries. At upper radix N_C<=65,523: ball+one prefix ~4.39e6 (~22.07 bits) vs sphere ~1.196e15 (~50.09 bits): ~28 bits, not 30-34.",
 "Moment extraction (unverified) gives ~34-bit query saving; worst all-balls prefix ~12 bits/center. Corrected all-ball totals with 4,323,376: 3.85e13 log/order and 6.17e14, not 4.09e13/6.55e14.",
 "Order phase: paper 'only r contributes' is false for high-k0/large-A; least-witness prefix extraction survives; F=0 not nonmembership. Small characteristic fails (F81 p=3,m=3 gives 3*46=0). Log-phase isolation/width<r and nonmembership proved. J*=2^{Theta(sqrt n)} so log2 J*=O(sqrt n)=o(X_n), not J*=o(X_n).",
],
4: [
 "PROOF+TOY PASS (789,444 exhaustive odd inputs + 12,000 random; audit PASS). Signed chain identity exact; t<=d+1 (odd; <=d if d odd), h0=2t-1<=2d+1 (<=2d-1 if d odd), h1<=d UNCHANGED.",
 "Quotient counts never smaller (q_less=0), often larger pointwise; average e0 proxy ratio 0.95-0.99 at d=8,12; >1 in 9/12 exhaustive rows. Worst-case e0 ratio (2d+1+9d)/(4d-1+9d)~0.852; K proxy n=256 57.36->57.13 saves 0.23 bits.",
 "No branch/column/normalization/Y-power change; no leading-constant change. Stopped as leading/practical lever; retain as modest input-dependent recoding.",
],
5: [
 "PROOF coverage/width + TOY 111/111 PASS with audit corrections. Full-ellipsoid RANGE_ALPHA1 saving 6.85% ball queries (not 11.99%); capped |y|<=Y ledger gave 11.99% but cap constraint cost in Section 8 unproven.",
 "L=2 weighted prefix mode is 8.96% worse than published tight (full ellipsoid); L<=256 full-E only 0.04% better than unweighted tuned (not ~1.5%). Combined with C10-1 moment extraction, L=2 becomes ~2+1 calls vs 65,523+1: query-count win but K^4 proxy 4.01-6.72x vs range-tuned and moment evaluator unverified.",
 "Corrected K^4 relative to range-tuned [4.01,6.72] (not [4,7.7]); arbitrary centers (C_l=lP+S) compatibility with Section 8 unproven; vacuous sentinel nonmembership control in toy.",
 "Leading constant sqrt12 unchanged; L=2 weighted center elimination stopped as total-work improvement in prefix-ball mode only.",
],
6: [
 "PROOF+TOY PASS (36 symbolic W, 6 branch, 6 C, 65 finite-field; audit PASS). Exact e_pq=[v_pv_q]_+ - 1{supp={p,q},v_p=v_q}, e^C_pq=(b^2-1)[v_pv_q]_+; all E_j exponents 0; no s^2 in K_loc.",
 "K_loc=ceil(max(4Y^2,34(e0_loc+1))) vs K_paper=max(4Y^2,128s^2(e0+1)); rho=K_paper/K_loc~128s^2/34=3.7647 s^2; N up to rho^3~s^6; W,D_Z,J0 up to rho^2; CRT register up to rho^4~s^8 (conditional on dominant term).",
 "e0_loc removes only (H_C+2)^2->H_C^2 boundary term; H_W,H_C,h0,h1,b_nu unchanged. H1 secp=5,726,797,825; level-1 determinant bit-length bound ~1.9709e11 bits (~24.64 GB), level-2 ~8.1126e11 (~101.41 GB); unchanged.",
 "Paper's s=O(a+gd) constant is NOT fixed: exact numeric K_loc requires s; audit illustrative s=36 gives rho=4.879e3, K0/rho=6.80e18, Nmin/rho^3=1.28e37 (log2 123.27). Stop at s constant; D_w,M0,Y^4,Y powers,sqrt12 unchanged.",
],
7: [
 "PROOF+TOY PASS (162/162 assertions; audit verified). Exact parity D_v=Q_v-e_2(v); W_v(-R)=(-1)^(1-D_v)W_v(R); Omega(-R)=(-1)^(1-D_v)Omega(R).",
 "Search v=(i,-1): D=i^2+i+1=1 mod2 -> sign +1 for all digits/radii; CM scalar search v=(i,0,-1,0) has D=i^2+i+1=1 mod2. Order v=i: sign (-1)^(1-C-J), constant per exact sphere; ball mixes radius parity.",
 "Pairs 2^s -> 2^(s-1): exactly ONE bit branch-dependent saving; both W_eps,W_-eps still formed; K,N,N_f,Y powers,sqrt12 unchanged. Conflict caveat: order-phase ball needs parity split or exact spheres.",
],
8: [
 "PROOF criterion + TOY (162/162; audit verified). HNF coordinate criterion e_p=min=max(0,-v_p(x_i)); all 30 grid cells B=5,17,h=1..3,p=2,3,5,7,11 have e=0 with integer solution.",
 "Example 6.2 published c=(1,-15,1/3) clears to (3,-45,1), e=1/level, two levels D_w=9=3^2, M0=27; integral alternative c=(1,0,1) support 2/67 denominator 1. B=17,h=3,H=1156 witness support 45/1157, max coefficient 2690 bits; pivot det 32, p=2 rank drop 34->30.",
 "Audit correction: p>|pivot det| suffices but gcd-of-minors/pivot-det equivalence is false; no gcd computed. e=0 removes only d_w p-part and late p^e division, not unit/interpolation/node-lift requirements.",
 "STOP at scale: B=65537 H1=5.73e9 dense HNF/preproc prohibitive; size bound ~1.97e11 bits >256 bits does not certify p>|minor|; random heuristic negligible is not proof. Do not substitute e=0.",
],
9: [
 "PROOF+TOY PASS (1933 assertions; audit PASS with minor fixes). P'=P-lambda(||z-a||^2-J) valid only on entire exact scalar sphere; integer lambda; breakpoints c_j/q_j.",
 "Strong wins: R2 C3 gamma W 23->6, N 47->13; R3 C3 gamma W 42->16, N 85->33; grid k=2,J=5: beats split 6204/9374, beats strong B_C9 only 2210, ties 1224, loses 5940; coefficient bit growth 5460.",
 "Audit correction: rank-3 D_v=1 trivial-W_v set is six vectors e_i,e_i+e_j (not only basis); shifted linear q_i=1-2a_i needs ||a||^2+J in bit-growth bound; test coverage wording tightened.",
 "CONFLICT with C10-1 ball: ball rank full for k=2,3,J=2 so only zero quadratic vanishes; tiny k=2,J=1 kernel x1x2; interior reps norms 9,11<12. Only exact-sphere or C11-01 radial table. No leading change.",
],
10: [
 "PROOF+TOY PASS (144/144 W-side net checks; audit found major false identity). Original h=t removal W_(Mv+e)=W_e and W_(Mv+2e)=Z_1 FALSE: W_1=1,W_2=4,W_9=0,W_10=3,W_11=10 on E/F13.",
 "Valid h=0 W_e=1 removal only: per-term h0=[5,3,3], max stays 5; raw->valid proxy drops 0.80-1.27 bits: F13 order 104.140->103.336 (0.804), F101 order 133.170->132.267 (0.903), F13 search 99.775->98.896 (0.879), F101 search 124.621->123.467 (1.154), F1009 order 127.618->126.348 (1.270), F1009 search 138.980->137.786 (1.194).",
 "Corrected best plan deltas: -3.762, 0, -4.425, 0, -2.859, -3.460 (old -4.040,0,-5.576,0,-3.218,-4.096); best/worst plan choices largely survive; C-identity not directly tested by 144 checks.",
 "STOP generic rank-reduction search; load-bearing drops raise H_W/K (+10..+91 bits proxy in controls); retain only support-adaptive boundary-column pruning and h0-only removal. Charge s(s+1)-2 tests and s^2-1 exclusions.",
],
11: [
 "PROOF+TOY PASS (244 assertions, 165 low-coeff equalities, 15 negative controls; no audit yet; conditional). Identity T_j=w_j prod_b V_b^{a_b(j-J)} merges E15 radial factor into ring-valued table; T_j=w_j invalid; node inversion illegal; Horner evaluation of truncated T_j required.",
 "N_rad<=1+E*+K(W_red+1); W_eff=W_red+1; D_Z<=(m-1)(W_red+1); U_Z gains mM0 factor; storage (J+1)(K+1)m log2 M0 bits; compressed geometric Fourier sum O(log J) needed else J-loop erases C10-1 saving.",
 "Toy: F1/F3 W_eff=8 vs W_C9=19 (N 17 vs39); F4 two-base 13 vs24 (N27 vs49); F2 forced 15>5 rejected; embedded J=4 W_eff=22=W_C9 (all saving restored); R3 W_v 17>9 loses.",
 "Conditional only where W_red+1<W_C9; adds one degree/W unit, ring interface and per-node Horner O(#radii*K); no leading change; unverified at scale; fallback lambda=0 plain C10-1.",
],
12: [
 "TOY exact oracle PASS (541/541 assertions, 27.45 s, peak 1.155 MiB). Fixture R=GR(27,3), p=3,e=2,m=3,M0=27,D_w=9; K=1,N'=18 (actual deg 16); E*=6; W=21; D_Z=42 (actual deg 33); U_Z_cert=857,263,183,593,750 (log2 49.6067, 50 bits).",
 "9 auxiliary primes [53,59,61,67,71,73,79,83,89], product log2 55.1015; 43 X-points/prime, 387 total; 11,610 outer support terms fast vs 1,880,820 unfactorized; Fourier 80*80*(ell-1), total 4,006,400 Cartesian tuples; 852,200 exact root-collapse steps.",
 "Damping: h=2,m=4,L'=80,B*=37,500 (16 bits), P_f=60/64, dps=120, radial tail 3.29e-81/1.15e-86, global error 6.11e-45<1/4; failed dps=25 charged (1.19e87). All five evaluations give (0,9,0); H_can mod3=(1,0).",
 "Surrogates: shell/outer decoupling, reconstructed reduced shell vector, finite outer box, no top-ball/scalar-sphere/curve/Tate/interval implementation; verification-only, no asymptotic claim.",
],
13: [
 "PROOF+TOY PASS (391/391 assertions, seed 20261216). Composite functional Y=mu e1^T M_W T diag((D')^-1) div_{p^e}(AH)=div_{p^e}(sum omega_j H_j); lifted numerator functional not k-linear mod p.",
 "Toy GR(27,5), K=4,8,16, N=8,12,20; ranks K+1 and 5(K+1); omega full support N mod27; min support theorem N-K attained (4/8,4/12,4/20) for arbitrary functional family, paper gamma dense N; no node-count reduction.",
 "Node evaluations, input series, lifted precision unchanged. Weight generation naive O(N^2+NK+K^2) or fast O(M(N)log N+K^2) plus O(N) inversions; accumulation N ring mults into one R-record.",
 "Storage: ordinary ~2N+K+1 R-records -> direct low-only N+K+1 -> transposed N+1 records; generation may offset O(N) saving; scalar divisibility check weaker (invalid polynomials pass 3/3 K while ordinary fails). No leading change.",
],
14: [
 "PROOF+TOY PASS (272/272 assertions; 12.71 s). Single-family polarization valid char0 or p>h; block polarization with h variable families equivalent to R_h over every commutative ring; one-sided Schwartz-Zippel error <=(h/|K|)^T.",
 "Toy all 8 fixtures pass; 24/24 perturbations detected; p<=h single-family blind 0/400 vs block 390-398/400; B=17,h=3,H=1156 fixture exact; product-span 340 mults, basis dim 34; all HNF e_p=0 verified.",
 "Cost: block trial O(hH_h+hM(H_h)+s_c); B=65537 H1=5,726,797,825: one 64-bit buffer 45.81 GB, 3 buffers 137.44 GB, lattice scan 1.80e10 pts, dense one-coord table 3.75e14 entries; H2 91.63 GB, H3 137.44 GB/buffer.",
 "STOP practical-scalability claim at B=65537; algebraic certificate valid; no uniform small support cutoff proved (H_min/B^2 ~0.023-0.11); no leading change.",
],
15: [
 "PROOF (Theorem 2 conformal circle) + exact arithmetic/interval checks + empirical tests (1.79 s). Möbius map w=z/(z+1/4), circle radius rho=theta*w1, theta=2, adaptive sigma=2^-s; error <=B e^0.02 q^N, weights <=e^0.03(1+theta)((1+theta)/theta)^(N-1).",
 "Scenario Lambda0=64,b+5d=20: paper N=65,537,P=1,048,576,log2 W=655,360,error -1429.6 -> adaptive N=104,P=702,log2 W=61.8,error -644.8 (630x nodes,1494x precision).",
 "Lambda0=256,b+5d=100: 262,145 / 4,194,304 / 2,621,440 / -5713.5 -> 318 / 2,748 / 187.0 / -2574.2 (824x nodes,1527x precision; vs slack 288-469x nodes,404-423x precision).",
 "Lambda0=1024,b+5d=500: 1,048,577 / 16,777,216 / 10,485,760 / -22768.9 -> 1,032 / 10,845 / 604.7 / -10246.9 (1016x nodes,1547x precision). Inner J 2.25e15->1.05e9, l1 1.34e8->9.19e4; adaptive rejects fixed sigma=2^-12 at Lambda0=64 (R0=1807>R_low=707, J x6.5).",
 "All reductions are hidden polynomial factors inside scale groups; leading exponents 2^{O(s+d log log(n+4))} n^{O(1)} unchanged; no leading-constant change. Empirical Gaussian errors and boundary probes are experiments only.",
],
16: [
 "PROOF inequalities + TOY PASS (356/356, 2.15 s). Individual bound ||Z||_1<=sum w(z)prod ||V_i||_1^{e_i(z)}; monomial norm1; centred representative; support-only; exact term-norm sum; individual degree D_max vs D_Z.",
 "Toy fixture GR(27,3): published S0 log2 U=158.9001, D=42, 24 primes, 1032 X-pts, 30,960 terms, CRT reg 7237 bits; C11-04 S1 49.6067, 9 primes, 387 pts, 11,610 terms; best S3e 33.8574, D=27, 7 primes [37..61], 196 pts, 5,880 terms, CRT 1171 bits.",
 "Savings S0->S3e: primes -70.8%, X-pts -81.0%, outer terms -81.0%; vs S1: primes 9->7, X-pts 387->196 (-49.4%). Centered inverse norm 51->3; support eliminates lambda^-1 factor; exact term sum saves 4.40 bits but S1e still needed 9 primes by 0.107-bit margin.",
 "Joint optimization adds exactly 0 bits on actual bases; ellipsoid relaxation worse than individual maxima on two-expensive-base controls; brute 2430-tuple norm enumeration 0.1742 s > 0.0552 s auxiliary saving -> require shell folding/DP; STOP joint/ellipsoid. No leading change.",
],
17: [
 "PROOF chain + certified interval computation (7050/7050 assertions, 78.61 s). Global ledger A+sum r_i<=E; Stage-1 geometric bound; exact rejection A+B_i^++(n-1)eta_floor<=E; coarse acceptance/final rounding certificate.",
 "MODE R (E=1/4): 65 cases, uniform 4584 calls -> staged 2062, saved calls 0.5502, saved term*dps 0.4084, Stage-1 rejects 3335, recompute 813, failed coarse passes 7.",
 "MODE P (P=32 bits): uniform 4584 -> staged 6143, saved calls -0.3401, saved term*dps -0.3678, rejects 1985, recompute 3544, failed coarse passes 35. Generic P loses 2x calls but saves 42.11% term*dps; wide +160% (R)/+394% (P) calls; cancel P 2x calls.",
 "130/130 final rounding certificates pass; cert bytes final 1.001x (R)/1.093x (P), full trace 1.59x/2.12x. STOP general staged refinement; retain localized Stage-1 rejection/coarse acceptance only; one-split leaves surrogate, not Zhang one-child recursion.",
],
18: [
 "PROVED/verified special-family theorem (note + verify/audit/redteam: audit 55,292 assertions 0 failures; redteam 12,569 gate vectors/5,000 rank-4 vectors/8,587 factor identities 0 failures). Ordinary j=0 (p=1 mod3) and j=1728 (p=1 mod4); T=(A-1)I+BJ kills paired columns; orientation A+B beta=0 mod p; étale at O.",
 "Chain steps Delta_h in {d_h I,d_h J}; h1<=m+1=d/2+O(1) vs d; rank 2->4 for order (P,phi(P)) and search (P,phi(P),Q,phi(Q)); scalar search index (x,0,-1,0); endpoint T kills rational columns; M_J fixed bases and column changes absorbed in D*=2^{O(sqrt n)}.",
 "Cost T<=D*(Y^10+Y^6 n^{d/4}); d=ceil sqrt(24n/L); optimized constant min max{10/alpha,6/alpha+alpha/4}=sqrt6 at alpha=sqrt24=4.898979; outer 10/sqrt24=2.041241<sqrt6. Rank-4 scalar search index parity D=i^2+i+1=1 mod2 keeps branch pairing sign +1.",
 "Verified special family only; generic curves retain sqrt12; conditional on Zhang Thm 1.2 framework, odd-block/admissibility, distinct admissible x coords/nonzero bounded bases; no practical attack, no O(n^(1/3)), no Lean formalization; rank4 cross-combinations with C10-1/E15/E18/C10-4/signed chain not independently verified.",
],
}
for i, si, name in OPTIONS:
    print("-" * 100)
    print("%-10s %s" % (si, name))
    for ln in option_notes[i]:
        print("  * " + ln)

# ---------------------------------------------------------------------------
hr("SECTION 6. THREE SEPARATE LEDGERS PER SIZE (STOPPED AT FIRST UNRESOLVED DEPENDENCY)")
print("Ledger 1 = published proof schedule (generic and CM special family).")
print("Ledger 2 = conventional random-access implementation (published safe params + compatible local options, exact sphere order + ball search prefix).")
print("Ledger 3 = optimistic lower-cost implementation with explicit assumptions; D* never set to zero; estimates labelled HEURISTIC.")

for M in FIELD_SIZES:
    Lg_pub = ledgers[(M, 'pub')]
    Lg_cm = ledgers[(M, 'cm')]
    sw = sweeps[M]
    ba = sw['best_any']
    bp = sw['best_pub']
    print("-" * 100)
    print("M = %d (n = %d)" % (M, 3 + M))
    # Ledger 1
    print("  LEDGER 1 [published proof schedule]:")
    print("    generic tuple (a,d,g)=(%d,%d,%d), A_rad=%d,B=%d,Y=%d; displayed T<=D*(Y^10+Y^6 n^{d/2})"
          % (Lg_pub['a'], Lg_pub['d'], Lg_pub['g'], Lg_pub['A'], Lg_pub['B'], Lg_pub['Y']))
    print("      exact displayed log terms: long=%s local=%s joint_max=%s; D* NOT set; K in [4Y^2=%d, D*Y^2]"
          % (fmt_iv(Lg_pub['long_iv']), fmt_iv(Lg_pub['local_iv']), fmt_iv(Lg_pub['joint_iv']), Lg_pub['K_lower']))
    print("      exact partial certificate: J*=%d, J*+1 log2=%s, H1=%d, N_C<=%d, N_ord=%d, Y^4 log2=%s, N>=%d."
          % (Lg_pub['Jstar'], fmt_iv(Lg_pub['logJ']), Lg_pub['H1'], Lg_pub['NC_safe'],
             Lg_pub['Nord'], fmt_iv(Lg_pub['logY4']), Lg_pub['N_lower']))
    print("      [UNRESOLVED FIRST] D* unspecified and hidden numeric K,N,W,e,M0,s,V_* not determined by n; row stops; no exact total cost claimed.")
    print("    CM special tuple (j=0/j=1728 only) (a,d24,g)=(%d,%d,%d), A_rad=%d,B=%d,Y=%d; h1<=m_places+1=%d; displayed T<=D*(Y^10+Y^6 n^{d/4})"
          % (Lg_cm['a'], Lg_cm['d'], Lg_cm['g'], Lg_cm['A'], Lg_cm['B'], Lg_cm['Y'], Lg_cm['h1_bound']))
    print("      exact displayed log terms: long=%s local=%s joint_max=%s joint/Xn=%.9f; leading constant sqrt6 only special family."
          % (fmt_iv(Lg_cm['long_iv']), fmt_iv(Lg_cm['local_iv']), fmt_iv(Lg_cm['joint_iv']),
             mid(Lg_cm['joint_iv']) / Lg_cm['Xn']))
    print("      [UNRESOLVED FIRST] same D*/hidden-factor dependency; row stops; sqrt6 is asymptotic special-family bound, not exact implementation cost.")
    # Ledger 2
    print("  LEDGER 2 [conventional random-access implementation]:")
    print("    stack: published generic params + C9-1 shifts + C10-2 signed chain (worst-case factors) + branch pairing (exact sphere order) +")
    print("           C10-1 ball aggregation in log phase (prefix extraction, not moment) + C11-08 transposed + C11-10 adaptive extrapolation + C11-19 cheap height accounting.")
    print("    exact partial certificate before unresolved dependency:")
    print("      C9-1 pair-addend ratio <=(2J0-1)/(3J0) ~2/3: uniform log2 saving ~%.6f bits; exact pair proxy log2 %s -> %s (r0=1,J0 proxy=%d) [HEURISTIC proxy]. "
          % (math.log2(1.5), fmt_iv(Lg_pub['log_pair_old']), fmt_iv(Lg_pub['log_pair_new']), Lg_pub['J0_proxy']))
    print("      C10-2: h0<=%d (unsigned proxy), h1<=%d; branch pairing halves branch calls 2^s->2^(s-1)."
          % (2 * Lg_pub['d'] + 1, Lg_pub['d']))
    print("      C10-1 exact query multiplicity: radius scan/center J*+1=%d (log2 %s) -> 1 ball query; prefix/witness <=%d (log2 %s);"
          % (Lg_pub['Jstar'] + 1, fmt_iv(Lg_pub['logJ']), Lg_pub['prefix_witness'], fmt_iv(Lg_pub['log_prefix'])))
    print("        detection saving ~%.6f bits/center (ball vs sphere); prefix worst-case all-balls saving ~%.6f bits/center."
          % (mid(Lg_pub['logJ']), mid(Lg_pub['logJ']) - mid(Lg_pub['log_prefix'])))
    print("      C11-08: node count unchanged N; accumulator 1 R-record vs N interpolant; weight gen O(N^2+NK+K^2) naive, storage ~N+1 records vs ~2N+K+1.")
    print("      C11-10: scenarios (Lambda0=64/256/1024): paper nodes 65537/262145/1048577 -> adaptive 104/318/1032; precision bits 1048576/4194304/16777216 -> 702/2748/10845.")
    print("      C11-19: toy S0->S3e log2 U 158.9001->33.8574, primes 24->7, X-pts 1032->196, outer terms 30960->5880 (toy fixture; scale DP unproven).")
    print("      [UNRESOLVED FIRST] exact shell denominator e/M0 at target scale (no p-integral shell weights proof) and s=O(a+gd) constant/e0 for K_loc;")
    print("        hence K,N,W,U_Z,D_Z,auxiliary-prime count and interpolation memory remain symbolic/D*-bounded; D* NOT set; row stops; no total cost claimed.")
    print("      [CONFLICT excluded from this stack] C10-1+E15 (ball/sphere identity conflict; C11-01 ring table conditional), C10-3 (cap/moment/center unverified),")
    print("        CM sqrt6 (special family not generic), C11-20 general (stopped), C11-01 unconditional (needs E15+C10-1 and W_eff<W_C9).")
    # Ledger 3
    print("  LEDGER 3 [optimistic lower-cost implementation, explicit assumptions; NOT exact cost]:")
    print("    assumptions: min-even A proof-guide check assumed passed (if better); e=0 with cheap uniform p-integral shell construction assumed;")
    print("      s=a+gd proxy assumed; compressed geometric radial/prefix table sum implemented and charged; C11-10 adaptive extrapolation and C11-19 DP height accounting available;")
    print("      CM sqrt6 j=0/j=1728 and cross-combinations (C10-2/C10-4/E15/C11-01) assumed verified; localized Stage-1 rejection allowed only in rounding/localized regime; D* KEPT SYMBOLIC.")
    if ba is not None:
        print("    best passing finite-size radix tuple (arbitrary even A, conditional): a=%d,d=%d,g=%d,A=%d,B=%d; displayed log long=%s local=%s joint=%s (D* excluded; HEURISTIC lower envelope)."
              % (ba['a'], ba['d'], ba['g'], ba['A'], ba['B'], fmt_iv(ba['long_iv']), fmt_iv(ba['local_iv']), fmt_iv(ba['joint_iv'])))
    else:
        print("    no arbitrary-A candidate found")
    Lg_best = Lg_cm
    print("    CM special-family displayed log terms (public parameters): long=%s local=%s joint=%s joint/Xn=%.9f."
          % (fmt_iv(Lg_best['long_iv']), fmt_iv(Lg_best['local_iv']), fmt_iv(Lg_best['joint_iv']),
             mid(Lg_best['joint_iv']) / Lg_best['Xn']))
    print("    resource multipliers (kept separate; DO NOT add as bits across resources):")
    print("      query multiplicity: J*+1=%d replaced by 1 ball query + extraction (C10-1); exact prefix/witness <=%d; order phase exact spheres or parity split."
          % (Lg_pub['Jstar'] + 1, Lg_pub['prefix_witness']))
    print("      interpolation pair addend: ratio <=2/3 (C9-1); N_rad adds +K table slot (C11-01) so W_eff=W_red+1 only if <W_C9.")
    print("      K: K_loc ratio ~3.7647 s^2 vs K_paper (C10-4, s proxy=%d -> factor ~%.4f [HEURISTIC]);"
          % (Lg_pub['s_proxy'], (128.0 * Lg_pub['s_proxy'] ** 2) / 34.0))
    print("      branches: factor 1/2 (one bit, C10-E8); outer samples: C11-10 precision/nodes polynomial reductions (not Y powers).")
    print("      height/auxiliary work: C11-19 toy factor 5.3-24x fewer outer terms (fixture only; scale DP assumed).")
    print("      [UNRESOLVED FIRST] D* remains an unspecified 2^{O(sqrt n)} multiplier; plus unverified compressed table/CM cross-combinations;")
    print("        no additive total cost or exact bit savings is formed; all totals remain D* times the stated separate resource expressions.")

# ---------------------------------------------------------------------------
hr("SECTION 7. CORRECTED SAVINGS SUMMARY AND BEST VALID FALLBACK PER SIZE")
print("Real (audit-corrected) savings that may be combined subject to the matrix:")
print("  * C9-1: uniform pair-addend ratio 2/3 -> 0.584963 bits; W ratio 2/3; exact node-count formula N'<=1+E*+(2J0-1)Kr0.")
print("  * C9-2: finite-size rounding cliff only (M=16384 published->candidate -888.98 displayed bits: 900.76=893.49+6.52+0.75 vs 11.78=0+5.81+5.97);")
print("          M=4096 drop 1280->768.32 min-even (or 774.03 public-A best); no leading-constant change.")
print("  * C10-1: removes radius multiplicity J*+1 (34.09 bits at M=256); prefix extraction leaves ~28 bits at upper radix (4.39e6 vs 1.196e15 calls);")
print("          moment extraction ~34 bits but UNVERIFIED; all-ball prefix worst ~12 bits/center; order-phase least-witness only.")
print("  * C10-2: h0 4d-1 -> 2d+1 (worst ~1/2), h1=d unchanged; e0/K worst proxy saves only ~0.23 bits at n=256; typical e0 ratio 0.95-0.99.")
print("  * C10-4: K_loc removes 128s^2 ->34 factor (rho~3.7647s^2; up to s^6 nodes, s^8 CRT only conditional); H1=5.727e9 and ~1.97e11-bit denom untouched.")
print("  * Branch pairing: exactly one bit 2^s->2^(s-1).")
print("  * Local shell weights: e=0 on 30/30 toy cells, would reduce M0=p^{e+1}->p; STOPPED at scale (dense H_h; no uniform proof).")
print("  * E15: exact-sphere only; strong wins (R2 C3 W23->6,N47->13; R3 C3 W42->16,N85->33); beats B_C9 in only 2210/9374 grid cases, loses 5940;")
print("          coefficient bit growth 5460/9374.")
print("  * E18 corrected: only h=0 W_e=1 removal; max h0 stays 5; savings 0.80-1.27 bits (not 2.15-2.48); generic rank reduction STOPPED.")
print("  * C11-01: W_eff=W_red+1; toy F1/F3 8 vs19, F4 13 vs24; rejected when W_eff>=W_C9; ring table interface + compressed Fourier sum required.")
print("  * C11-04: exact oracle 541 assertions; C11-08: no N reduction, min support N-K, dense paper weights; C11-09: dense H_h certificate, stop scale.")
print("  * C11-10: adaptive extrapolation 630-1016x fewer nodes, 1494-1547x fewer precision bits vs paper exact; hidden polynomial factors only.")
print("  * C11-19: toy S0->S3e 24->7 primes, 1032->196 X-points, 30960->5880 terms (-81%); joint optimization 0 bits; shell folding required.")
print("  * C11-20 localized: R-mode -55.02% calls / -40.84% term*dps; P-mode +34.01% calls; general staged STOPPED; defect/failed passes charged.")
print("  * CM sqrt6: verified special family j=0/j=1728 only; h1<=d/2+O(1); leading constant sqrt6 vs generic sqrt12; rank 4; no practical/ECDLP/O(n^(1/3)).")
print()
print("Best valid fallback per size (all exact parameter-rule arithmetic; D* NOT included):")
print("%-6s %-34s %-12s %-12s %-34s %-12s" % ("M", "published generic (a,d,g,A)", "long", "local", "CM special d24 tuple", "CM joint"))
print("-" * 120)
for M in FIELD_SIZES:
    Lp = ledgers[(M, 'pub')]
    Lc = ledgers[(M, 'cm')]
    print("%-6d %-34s %-12s %-12s %-34s %-12s"
          % (M,
             "(%d,%d,%d,%d)" % (Lp['a'], Lp['d'], Lp['g'], Lp['A']),
             "%.4f" % mid(Lp['long_iv']), "%.4f" % mid(Lp['local_iv']),
             "(%d,%d,%d,A=%d)" % (Lc['a'], Lc['d'], Lc['g'], Lc['A']),
             "%.4f" % mid(Lc['joint_iv'])))
print("Safe published fallback = (4.1) tuple with public A_rad; finite-size C9-2 public-A improved tuples are exact-inequality valid but")
print("do not change the asymptotic envelope (generic sqrt12; CM special sqrt6). Non-power-of-two A_rad is conditional on proof-guide check.")
print("No exact implementation total cost is asserted at any size: D* and the listed hidden/unresolved quantities remain unresolved.")

hr("SECTION 8. VERDICT AND NON-CLAIMS")
print("1. Compatibility: verified local algebraic/evaluation options are largely compatible on shared standing hypotheses, with explicit exceptions:")
print("   - C10-1 ball vs C10-E15 exact-sphere identity: CONFLICT (C11-01 radial table is the conditional merge, not universal).")
print("   - C10-1/C11-01 vs C10-3 weighted ellipsoid: unverified extension; cap/full-ellipsoid and prefix/moment change the tradeoff.")
print("   - C10-1 order-phase rank-1 ball vs branch pairing: parity varies with radius; split parity or use exact spheres.")
print("   - C10-4 pole clearing vs local shell weights: different denominators, compatible but no double-counting; both preprocessing charged.")
print("   - CM sqrt6 vs signed chain/E15/E18/pole/ball cross-combinations: not independently verified; mark conditional, do not add savings.")
print("2. No leading-constant change from any finite option: generic stays L[1/2,sqrt12]; only CM matrix gate j=0/j=1728 special family")
print("   reaches verified sqrt6 under Zhang Thm 1.2 framework and odd-block/admissibility hypotheses. No O(n^(1/3)), practical-ECDLP,")
print("   or exact total-cost claim is made. D* is never zero/one; additive bit savings across resource ledgers are misleading and not used.")
print("3. Best valid fallback per size: published (4.1) schedule (safe public A_rad) and, for ordinary j=0/j=1728 families only, the CM d24 schedule.")
print("4. Rigorous partial certificate preserved: exact parameter tuples, exact integer J*,H_h,query counts,Y powers; proved bounds on K,N,W,N_f,")
print("   D_Z,U_Z,memory; cert log intervals; explicit first unresolved dependency per ledger; toy measurements and heuristic estimates separated.")
print()
print("Elapsed seconds: %.3f" % (time.perf_counter() - T0))
print("Assertions/checks: internal exact-integer parameter checks executed; log2 intervals certified by exact integer squaring (width 2^-36).")
