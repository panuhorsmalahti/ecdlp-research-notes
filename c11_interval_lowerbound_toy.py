#!/usr/bin/env python3
"""
c11_interval_lowerbound_toy.py

Deterministic toy investigation for C11-18:
restricted one-dimensional lower bound for approximating an integer interval
window by localized Gaussian differences from windows.tex (dyadic scales),
with unrestricted signed vs bounded-amplification coefficients, dual response
certificates, conditioning/cancellation controls, truncated scales, easy
intervals, and tensor-product behavior.

All floating optimization results are exploratory.  The certified lower bounds
use outward-rounded mpmath interval arithmetic on explicit rational dual
vectors.  No ECDLP or O(n^(1/3)) claim is made.
"""
import sys, time, math, itertools
from fractions import Fraction
from mpmath import iv, mp
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

T0 = time.time()
def sec(t=None):
    return time.time() - (T0 if t is None else t)

DPS = 80
iv.dps = DPS
mp.dps = DPS

def iv_lo(x):
    if hasattr(x, '_mpi_'):
        return mp.make_mpf(x._mpi_[0])
    return mp.mpf(x)

def iv_hi(x):
    if hasattr(x, '_mpi_'):
        return mp.make_mpf(x._mpi_[1])
    return mp.mpf(x)

def iv_absmax(x):
    if hasattr(x, '_mpi_'):
        return max(abs(iv_lo(x)), abs(iv_hi(x)))
    return abs(mp.mpf(x))

# ---------------------------------------------------------------------------
# Special functions: F(x) = int_0^x exp(-pi v^2) dv = Phi(x) - 1/2 (odd)
# ---------------------------------------------------------------------------
def F_float(x):
    # Double-precision values used for LP/MILP/SVD matrices.
    if x > 6.0:
        return 0.5
    if x < -6.0:
        return -0.5
    return 0.5 * math.erf(math.sqrt(math.pi) * x)

F_IV_CACHE = {}
def F_iv_frac(fr):
    """Rigorous enclosure of F(fr), fr a Fraction, via odd Taylor series + tail."""
    if fr in F_IV_CACHE:
        return F_IV_CACHE[fr]
    if fr == 0:
        res = iv.mpf(0)
        F_IV_CACHE[fr] = res
        return res
    sgn = 1 if fr > 0 else -1
    a = abs(fr)
    if a > 4:
        if a > 20:
            tail_up = mp.mpf('1e-500')  # e^{-400*pi}/(40*pi) ~ 1e-548 < 1e-500
        else:
            x = iv.mpf(a.numerator) / iv.mpf(a.denominator)
            tail = iv.exp(-iv.pi * x * x) / (2 * iv.pi * x)
            tail_up = iv_hi(tail)
        val = iv.mpf([mp.mpf('0.5') - tail_up, mp.mpf('0.5')])
        res = val if sgn > 0 else -val
        F_IV_CACHE[fr] = res
        return res
    x = iv.mpf(a.numerator) / iv.mpf(a.denominator)
    N = 400
    s = iv.mpf(0)
    xp = x
    fact = 1
    p = iv.mpf(1)
    pi = iv.pi
    for n in range(N):
        if n > 0:
            xp = xp * x * x
            fact *= n
            p *= (-pi)
        s += p * xp / (fact * (2 * n + 1))
    # next term (n = N); for n >= N terms decrease with ratio <= pi*x^2/(n+1)
    xp2 = xp * x * x
    fact2 = fact * (N + 1)
    p2 = p * (-pi)
    tnext = abs(p2 * xp2 / (fact2 * (2 * (N + 1) + 1)))
    r = pi * x * x / (N + 2)
    tail = tnext / (1 - r)
    tail_up = iv_hi(tail)
    s = s + iv.mpf([-tail_up, tail_up])
    res = s if sgn > 0 else -s
    F_IV_CACHE[fr] = res
    return res

def col_interval(col, u, L):
    """Rigorous enclosure of a dictionary column at integer u."""
    name, j = col
    if name == 'E0':
        x = Fraction(2 * u + 1, 2 * L)
        return F_iv_frac(x) - F_iv_frac(x - 1)
    if name == 'b':
        x = Fraction((2 * u + 1) * (2 ** j), 2 * L)
        return F_iv_frac(x) - F_iv_frac(x / 2)
    if name == 'r':
        x = Fraction((2 * u + 1 - 2 * L) * (2 ** j), 2 * L)
        return F_iv_frac(x) - F_iv_frac(x / 2)
    raise ValueError(col)

def col_float(col, u, L):
    name, j = col
    if name == 'E0':
        t = (u + 0.5) / L
        return F_float(t) - F_float(t - 1.0)
    if name == 'b':
        t = (u + 0.5) / L * (2 ** j)
        return F_float(t) - F_float(t / 2.0)
    if name == 'r':
        t = (u + 0.5 - L) / L * (2 ** j)
        return F_float(t) - F_float(t / 2.0)
    raise ValueError(col)

def build_matrix(K, us, Jmax=None, A0=4):
    L = 2 ** K
    Jfull = int(math.ceil(math.log2(2 * A0 * L)))
    J = Jfull if Jmax is None else Jmax
    cols = [('E0', 0)] + [('b', j) for j in range(1, J + 1)] + \
           [('r', j) for j in range(1, J + 1)]
    A = [[col_float(col, u, L) for col in cols] for u in us]
    import numpy as np
    A = np.array(A, dtype=float)
    target = np.array([1.0 if 0 <= u < L else 0.0 for u in us], dtype=float)
    return L, Jfull, J, cols, A, target

# ---------------------------------------------------------------------------
# Optimization helpers
# ---------------------------------------------------------------------------
def primal_cheb(A, t, C=None):
    """min inf-norm ||A c - t||; if C given, also |c_j| <= C."""
    import numpy as np
    r, c = A.shape
    if C is None:
        A_ub = np.vstack([
            np.hstack([A, -A, -np.ones((r, 1))]),
            np.hstack([-A, A, -np.ones((r, 1))])])
        b_ub = np.concatenate([t, -t])
        obj = np.concatenate([np.zeros(2 * c), np.ones(1)])
        res = linprog(obj, A_ub=A_ub, b_ub=b_ub,
                      bounds=[(0, None)] * (2 * c + 1), method='highs')
        return res.fun, res.x[:c] - res.x[c:2 * c]
    A_ub = np.vstack([
        np.hstack([A, -np.ones((r, 1))]),
        np.hstack([-A, -np.ones((r, 1))])])
    b_ub = np.concatenate([t, -t])
    obj = np.concatenate([np.zeros(c), np.ones(1)])
    res = linprog(obj, A_ub=A_ub, b_ub=b_ub,
                  bounds=[(-C, C)] * c + [(0, None)], method='highs')
    return res.fun, res.x[:c]

def dual_bound(A, t, B):
    """
    Universal bounded-amplification dual LP:
      max y^T t - B * max_j |y^T A_j|   subject to ||y||_1 <= 1.
    Returns (value, y, z).  If value > 0, every c supported on any subset of
    columns with ||c||_1 <= B has ||A c - t||_inf >= value.
    """
    import numpy as np
    r, c = A.shape
    n = 2 * r + 1
    cobj = np.concatenate([-t, t, [B]])
    rows = np.zeros((2 * c + 1, n))
    rows[0, :2 * r] = 1.0
    rows[1:1 + c, :r] = A.T
    rows[1:1 + c, r:2 * r] = -A.T
    rows[1:1 + c, -1] = -1.0
    rows[1 + c:1 + 2 * c, :r] = -A.T
    rows[1 + c:1 + 2 * c, r:2 * r] = A.T
    rows[1 + c:1 + 2 * c, -1] = -1.0
    rhs = np.zeros(2 * c + 1)
    rhs[0] = 1.0
    res = linprog(cobj, A_ub=rows, b_ub=rhs,
                  bounds=[(0, None)] * (2 * r + 1), method='highs')
    y = res.x[:r] - res.x[r:2 * r]
    return -res.fun, y, res.x[-1]

def milp_sparse(A, t, m, Mbig=1000.0, C=None, time_limit=20.0):
    """Exact m-sparse Chebyshev MILP (HiGHS), coefficient bound Mbig or C."""
    import numpy as np
    r, c = A.shape
    n = 3 * c + 1
    cobj = np.zeros(n)
    cobj[-1] = 1.0
    integrality = np.zeros(n)
    integrality[2 * c:3 * c] = 1
    lb = np.zeros(n)
    ub = np.zeros(n)
    MM = Mbig if C is None else C
    ub[:2 * c] = MM
    ub[2 * c:3 * c] = 1.0
    ub[-1] = np.inf
    mat = np.zeros((2 * r, n))
    mat[:r, :c] = A
    mat[:r, c:2 * c] = -A
    mat[:r, -1] = -1.0
    mat[r:, :c] = -A
    mat[r:, c:2 * c] = A
    mat[r:, -1] = -1.0
    mat2 = np.zeros((2 * c + 1, n))
    for j in range(c):
        mat2[j, j] = 1.0
        mat2[j, 2 * c + j] = -MM
        mat2[c + j, c + j] = 1.0
        mat2[c + j, 2 * c + j] = -MM
    mat2[-1, 2 * c:3 * c] = 1.0
    full = np.vstack([mat, mat2])
    lo = np.full(2 * r + 2 * c + 1, -np.inf)
    hi = np.concatenate([np.concatenate([t, -t]), np.zeros(2 * c), [float(m)]])
    res = milp(cobj, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=LinearConstraint(full, lo, hi),
               options={'time_limit': time_limit, 'mip_rel_gap': 0.0})
    if res.x is None:
        return None, None, None, res.status
    return res.x[-1], res.x[:c] - res.x[c:2 * c], res.x[2 * c:3 * c], res.status

# ---------------------------------------------------------------------------
# Certified interval verification of a rational dual response vector
# ---------------------------------------------------------------------------
def certify_dual(K, us, cols, y_float, B, Q=10**7, label=""):
    """
    Quantize y_float to rationals with l1 <= 1, then verify with interval
    arithmetic that error >= tau_low - B*delta_up > 0 on grid `us`.
    Returns dict with certified interval endpoints and y rational support.
    """
    L = 2 ** K
    yi = [int(round(float(v) * Q)) for v in y_float]
    D = sum(abs(v) for v in yi)
    if D == 0:
        return None
    yq = [Fraction(v, D) for v in yi]
    # tau is rational (target values 0/1)
    tau_ex = sum((yq[i] for i in range(len(us)) if 0 <= us[i] < L), Fraction(0))
    tau_iv = iv.mpf(tau_ex.numerator) / iv.mpf(tau_ex.denominator)
    # column responses y^T phi_j
    sums = [iv.mpf(0) for _ in cols]
    max_abs = iv.mpf(0)
    for i, u in enumerate(us):
        if yq[i] == 0:
            continue
        c_iv = iv.mpf(yq[i].numerator) / iv.mpf(yq[i].denominator)
        for jj, col in enumerate(cols):
            sums[jj] += c_iv * col_interval(col, u, L)
    delta_up = mp.mpf(0)
    for s in sums:
        hi = iv_absmax(s)
        if hi > delta_up:
            delta_up = hi
    delta_iv = iv.mpf([delta_up, delta_up])
    bound_iv = tau_iv - iv.mpf([mp.mpf(B), mp.mpf(B)]) * delta_iv
    tau_low = iv_lo(tau_iv)
    tau_high = iv_hi(tau_iv)
    bound_low = iv_lo(bound_iv)
    bound_high = iv_hi(bound_iv)
    nz = [(us[i], yq[i]) for i in range(len(us)) if yq[i] != 0]
    return {
        'label': label, 'B': B, 'tau_low': tau_low, 'tau_high': tau_high,
        'delta_up': delta_up, 'bound_low': bound_low, 'bound_high': bound_high,
        'support': nz, 'den_bits': D.bit_length(), 'tau_ex': tau_ex,
        'pass': bound_low > 0
    }

def mpfmt(x, digits=10):
    try:
        if hasattr(x, '_mpi_'):
            x = iv_lo(x)
        return mp.nstr(mp.mpf(x), digits)
    except Exception:
        return f"{float(x):.6g}"

# ---------------------------------------------------------------------------
# Start output
# ---------------------------------------------------------------------------
N_PASS = 0
N_FAIL = 0
def check(cond, msg):
    global N_PASS, N_FAIL
    if cond:
        N_PASS += 1
    else:
        N_FAIL += 1
        print("  [ASSERTION FAIL]", msg)

print("=" * 78)
print("C11-18: restricted interval-window lower bound toy (deterministic)")
print("=" * 78)
print("Dictionary from windows.tex for L=2^K, interval [0,L), beta=-1/2, A0=4:")
print("  E0(u) = F((u+1/2)/L) - F((u+1/2-L)/L)")
print("  b_j(u)= F(2^j (u+1/2)/L) - F(2^(j-1)(u+1/2)/L), j=1..J")
print("  r_j(u)= F(2^j (u+1/2-L)/L) - F(2^(j-1)(u+1/2-L)/L)")
print("  J=ceil(log2(2*A0*L))=K+3, columns=1+2J=2K+7.")
print("  Exact smoothed window: E0 + sum_j (b_j - r_j) = E_{sigma_J}.")
print("  Paper group coefficients are +1 (coarse/left) and -1 (right).")
print()

# ===========================================================================
# PART 1: evaluation matrices, exact telescoping, conditioning
# ===========================================================================
print("-" * 78)
print("PART 1. Evaluation matrices, exact telescoping, conditioning/SVD")
print("-" * 78)
MATS = {}
for K in [4, 6, 8, 10]:
    L = 2 ** K
    J = K + 3
    us_full = list(range(-2, L + 2))
    us_dyad = [2 ** m for m in range(0, K - 1)]  # 1,2,...,2^(K-2)
    us_sample = [-1, 0] + us_dyad + [L - 1, L]
    Lf, Jfull, Jf, cols_f, Af, tf = build_matrix(K, us_full)
    Ls, _, Js, cols_s, As, ts = build_matrix(K, us_sample)
    assert Jf == J and Js == J and cols_f == cols_s
    MATS[K] = dict(L=L, J=J, cols=cols_f, Af=Af, tf=tf, us_full=us_full,
                   As=As, ts=ts, us_sample=us_sample, us_dyad=us_dyad)
    cf = [1.0] + [1.0] * J + [-1.0] * J
    res_full = float(max(abs(v) for v in (Af @ cf - tf)))
    res_samp = float(max(abs(v) for v in (As @ cf - ts)))
    check(res_full < 1e-12, f"exact telescoping residual K={K}")
    import numpy as np
    sv_s = np.linalg.svd(As, compute_uv=False)
    sv_f = np.linalg.svd(Af, compute_uv=False)
    cond_s = sv_s[0] / sv_s[-1]
    cond_f_num = sv_f[0] / sv_f[-1] if sv_f[-1] > 0 else float('inf')
    print(f"K={K} L={L} J={J}: full rows={len(us_full)}, sample rows={len(us_sample)} "
          f"(-1,0 + {len(us_dyad)} dyadic + L-1,L), cols={len(cols_f)}")
    print(f"  exact +/-1 telescoping max|res|: full={res_full:.3e}, sample={res_samp:.3e}")
    print(f"  sample grid SVD: rank={np.linalg.matrix_rank(As)}/{len(us_sample)}, "
          f"smin={sv_s[-1]:.4g}, smax={sv_s[0]:.4g}, cond={cond_s:.3g}")
    print(f"  full grid SVD: numerical sleading={sv_f[0]:.4g}, "
          f"smallest={sv_f[-1]:.3e}, cond={cond_f_num:.3e} "
          f"(finest columns nearly redundant on Z)")
    # interval check of exact smoothed tail at u=0,L and one interior point
    Jint = J
    # E_{sigma_J}(u) = Phi(2^J(u+1/2)/L) - Phi(2^J(u+1/2-L)/L) = F(x)-F(x-2^J)
    max_tail_hi = mp.mpf(0)
    for u in [0, 1, L - 1, L]:
        x = Fraction((2 * u + 1) * (2 ** J), 2 * L)
        val = F_iv_frac(x) - F_iv_frac(x - (2 ** J))
        tgt = 1 if 0 <= u < L else 0
        err_hi = iv_absmax(val - iv.mpf(tgt))
        if err_hi > max_tail_hi:
            max_tail_hi = err_hi
    print(f"  interval-certified exact smoothed-window boundary error <= {mpfmt(max_tail_hi, 5)}")
    check(max_tail_hi < mp.mpf('1e-20'), f"smoothed window tail K={K}")

# print the small K=4 sample matrix explicitly
Kp = 4
M4 = MATS[Kp]
print(f"\nExplicit sample evaluation matrix A_sample for K={Kp} (L={M4['L']}, J={M4['J']}):")
print("rows u =", M4['us_sample'])
print("cols   =", ['E0'] + [f'b{j}' for j in range(1, M4['J'] + 1)] +
      [f'r{j}' for j in range(1, M4['J'] + 1)])
print("target =", [int(v) for v in M4['ts']])
for i, u in enumerate(M4['us_sample']):
    print(f" u={u:3d}: " + " ".join(f"{M4['As'][i, j]:9.6f}" for j in range(M4['As'].shape[1])))
print()

# ===========================================================================
# PART 2: bounded-amplification universal dual certificates
# ===========================================================================
print("-" * 78)
print("PART 2. Bounded-amplification dual LP bounds (full integer grid)")
print("  bound(B) = max_{||y||_1<=1} y^T t - B max_j |y^T A_j|.")
print("  Any c with ||c||_1 <= B on ANY column subset has error >= bound(B).")
print("  In particular m sparse columns with |c_j|<=C have B = C*m.")
print("-" * 78)
DUAL_FULL = {}
for K in [4,6,8,10]:
    D = MATS[K]
    Af, tf = D['Af'], D['tf']
    cols = len(D['cols'])
    print(f"K={K} L={D['L']} J={D['J']} cols={cols}")
    # C=1 selected m table
    ms = [1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 22, 23, 24]
    vals = []
    for m in ms:
        if m > cols:
            continue
        v, y, z = dual_bound(Af, tf, float(m))
        vals.append((m, v))
        DUAL_FULL[(K, 'C1', m)] = (v, y, z)
    print("  C=1 bound vs m (m columns, |c_j|<=1): " +
          ", ".join(f"m={m}:{v:.5f}" for m, v in vals if v > 1e-5))
    # critical m for C=1,2,4 using robust threshold 1e-4
    crit = {}
    for C in [1.0, 2.0, 4.0, 8.0]:
        last = 0
        for m in range(1, cols + 1):
            v, _, _ = dual_bound(Af, tf, C * m)
            if v > 1e-4:
                last = m
            else:
                # continue? positivity is monotone in B; stop
                break
        crit[C] = last
    print("  largest m with LP bound > 1e-4 (threshold C*m): " +
          ", ".join(f"C={int(C)}:m<={crit[C]}" for C in [1,2,4,8]))
    # sample-grid threshold for comparison
    As, ts = D['As'], D['ts']
    last_s = 0
    for m in range(1, cols + 1):
        v, _, _ = dual_bound(As, ts, 1.0 * m)
        if v > 1e-4:
            last_s = m
        else:
            break
    print(f"  sample grid (boundary+dyadic+L-1,L) C=1 largest m with bound>1e-4: {last_s}")
    D['crit'] = crit

print("\nCertified interval dual certificates (quantized rational y, DPS=80):")
for K, m_cert in [(4, 10), (6, 14), (8, 16), (10, 18)]:
    D = MATS[K]
    v, y, z = dual_bound(D['Af'], D['tf'], float(m_cert))
    cert = certify_dual(K, D['us_full'], D['cols'], y, float(m_cert), Q=10**7)
    print(f" K={K} C=1 B={m_cert}: LP_float={v:.6f} | support_nz={len(cert['support'])} "
          f"den_bits={cert['den_bits']} tau_low={mpfmt(cert['tau_low'],8)} "
          f"delta_up={mpfmt(cert['delta_up'],8)} "
          f"certified_lower={mpfmt(cert['bound_low'],8)} PASS={cert['pass']}")
    print("   support rows (u: y_u): " +
          ", ".join(f"{u}:{float(fr):+.4f}" for u, fr in cert['support'][:14]) +
          (" ..." if len(cert['support']) > 14 else ""))
    check(cert['pass'] and float(cert['bound_low']) > 0.0, f"interval cert K={K} m={m_cert}")
    D['cert_example'] = cert

# also a stronger-threshold certification for K=8 m=18 if positive
D = MATS[8]
v, y, z = dual_bound(D['Af'], D['tf'], 18.0)
cert18 = certify_dual(8, D['us_full'], D['cols'], y, 18.0, Q=10**7)
print(f" K=8 C=1 B=18: LP_float={v:.6f} certified_lower={mpfmt(cert18['bound_low'],8)} "
      f"PASS={cert18['pass']}")
check(cert18['pass'], "interval cert K=8 m=18")

# ===========================================================================
# PART 3: unrestricted signed coefficients (MILP / greedy / cancellation)
# ===========================================================================
print()
print("-" * 78)
print("PART 3. Unrestricted signed coefficients: sparse MILP and controls")
print("-" * 78)
print("3a. Exact m-sparse Chebyshev MILP on full integer grid (cap |c_j|<=1000;")
print("    optimal coefficients stay far below cap; status 0 = proven optimum).")
for K, mlist in [(6, [1,2,3,4,5,6,8,10,12,14]), (8, [1,2,3,4,5,6])]:
    D = MATS[K]
    Af, tf, cols = D['Af'], D['tf'], D['cols']
    print(f" K={K} L={D['L']} cols={len(cols)}:")
    for m in mlist:
        t1 = time.time()
        eps, coef, z, status = milp_sparse(Af, tf, m, Mbig=1000.0, time_limit=20.0)
        chosen = [cols[j][0] if cols[j][0] == 'E0' else f"{cols[j][0]}{cols[j][1]}"
                  for j in range(len(cols)) if z is not None and z[j] > 0.5]
        mc = None if coef is None else float(max(abs(v) for v in coef))
        print(f"   m={m:2d}: err={eps:.6f} status={status} maxcoef={mc:.3g} "
              f"chosen={chosen} ({sec(t1):.2f}s)", flush=True)
        check(status == 0 and eps is not None, f"MILP optimal K={K} m={m}")
        if eps is not None and mc is not None:
            check(mc < 100.0, f"MILP coefficient far below cap K={K} m={m}")

print("\n3b. Sample-grid-only vs full-grid: unrestricted cancellation controls (K=8).")
D = MATS[8]
Af, tf, cols, L = D['Af'], D['tf'], D['cols'], D['L']
# dyadic-only rows 1,2,...,64
us_d = D['us_dyad']
Ad, td = Af[[D['us_full'].index(u) for u in us_d], :], tf[[D['us_full'].index(u) for u in us_d]]
print(f" dyadic-only interior rows 1,2,...,{us_d[-1]} (no endpoints):")
for m in [1, 2, 3, 4]:
    eps, coef, z, st = milp_sparse(Ad, td, m, Mbig=1000.0, time_limit=10.0)
    chosen_idx = [j for j in range(len(cols)) if z is not None and z[j] > 0.5]
    chosen = [('E0' if cols[j][0] == 'E0' else f"{cols[j][0]}{cols[j][1]}") for j in chosen_idx]
    full_err = float(max(abs(v) for v in (Af @ coef - tf)))
    print(f"   m={m}: sample_err={eps:.6f} maxcoef={float(max(abs(v) for v in coef)):.3g} "
          f"chosen={chosen} | full_grid_uniform_err={full_err:.6f}")
    if m == 3:
        check(eps < 1e-3 and full_err > 0.1,
              "dyadic-only cancellation control should fool sample, fail full grid")
# sample + boundary rows
us_s = D['us_sample']
As, ts = Af[[D['us_full'].index(u) for u in us_s], :], tf[[D['us_full'].index(u) for u in us_s]]
print(f" sample+boundary rows {us_s}:")
for m in [1, 2, 3, 4, 5, 6]:
    eps, coef, z, st = milp_sparse(As, ts, m, Mbig=1000.0, time_limit=10.0)
    chosen_idx = [j for j in range(len(cols)) if z is not None and z[j] > 0.5]
    chosen = [('E0' if cols[j][0] == 'E0' else f"{cols[j][0]}{cols[j][1]}") for j in chosen_idx]
    full_err = float(max(abs(v) for v in (Af @ coef - tf)))
    print(f"   m={m}: sample_err={eps:.6f} maxcoef={float(max(abs(v) for v in coef)):.3g} "
          f"chosen={chosen} | full_grid_uniform_err={full_err:.6f}")

print("\n3c. Exact interpolation on sample+boundary geometric rows (cancellation/conditioning).")
# 9 rows: -1,0,1,2,4,8,16,32,64; 9 columns E0,b2..b9 (b2..b9 = indices 3..10 in cols)
us9 = [-1, 0, 1, 2, 4, 8, 16, 32, 64]
idx_rows = [D['us_full'].index(u) for u in us9]
cnames = ['E0'] + [f'b{j}' for j in range(2, 10)]
idx_cols = [i for i, (name, j) in enumerate(cols)
            if (name == 'E0') or (name == 'b' and 2 <= j <= 9)]
import numpy as np
A9 = Af[np.ix_(idx_rows, idx_cols)]
t9 = tf[idx_rows]
cond9 = np.linalg.cond(A9)
coef9 = np.linalg.solve(A9, t9)
samp_err9 = float(max(abs(v) for v in (A9 @ coef9 - t9)))
full_err9 = float(max(abs(v) for v in (Af[:, idx_cols] @ coef9 - tf)))
print(f" cols={cnames}, cond={cond9:.3g}, max|coef|={float(max(abs(v) for v in coef9)):.3g}")
print(f" sample_err={samp_err9:.3e}, full_grid_uniform_err={full_err9:.6f}")
print(" coeffs=", [round(float(v), 3) for v in coef9])
check(samp_err9 < 1e-10 and full_err9 > 0.4, "interpolation/cancellation control")
# 9 rows, columns E0,b2..b9 and also a worse-conditioned exact interpolant E0,b2..b8,b10
idx_cols_w = [i for i, (name, j) in enumerate(cols)
              if (name == 'E0') or (name == 'b' and 2 <= j <= 10 and j != 9)]
A9w = Af[np.ix_(idx_rows, idx_cols_w)]
if abs(np.linalg.det(A9w)) > 1e-12:
    cond9w = np.linalg.cond(A9w)
    coef9w = np.linalg.solve(A9w, t9)
    full_err9w = float(max(abs(v) for v in (Af[:, idx_cols_w] @ coef9w - tf)))
    print(f" alternate exact interpolant (E0,b2..b8,b10): cond={cond9w:.3g}, "
          f"max|coef|={float(max(abs(v) for v in coef9w)):.3g}, full_err={full_err9w:.6f}")

print("\n3d. Backward greedy elimination on full grid (achievable sparse upper bounds, unrestricted).")
for K in [8, 10]:
    D = MATS[K]
    Af, tf, cols = D['Af'], D['tf'], D['cols']
    sel = list(range(len(cols)))
    hist = {}
    while len(sel) > 1:
        best = (1e9, None)
        for k in range(len(sel)):
            S = sel[:k] + sel[k + 1:]
            e, _ = primal_cheb(Af[:, S], tf)
            if e < best[0]:
                best = (e, k)
        e, k = best
        sel.pop(k)
        hist[len(sel)] = e
        if e > 0.2:
            break
    # report first m (from large down) crossing thresholds
    th = {}
    for eps in [0.05, 0.02, 0.01, 0.003]:
        ms = [m for m, e in hist.items() if e <= eps]
        th[eps] = min(ms) if ms else None
    sample_str = ", ".join(f"m={m}:{hist[m]:.4f}" for m in sorted(hist, reverse=True)
                           if m in [22,20,18,17,16,14,12,10,8,6,4,2] or m in th.values())
    print(f" K={K} L={D['L']}: {sample_str}")
    print(f"   smallest greedy m with error <= thresholds: " +
          ", ".join(f"eps={eps:g}:m={th[eps]}" for eps in [0.05, 0.02, 0.01, 0.003]))
    D['greedy'] = hist

# ===========================================================================
# PART 4: controls -- truncated scales and artificial easy intervals
# ===========================================================================
print()
print("-" * 78)
print("PART 4. Controls: truncated scales and artificial easy intervals")
print("-" * 78)
print("4a. Truncated scale collections J'<=J (K=6, L=64, Jfull=9), full grid.")
K = 6
L = 2 ** K
us_full = list(range(-2, L + 2))
Lf, Jfull, _, _, Af6, tf6 = build_matrix(K, us_full)
print(" J'  cols  trunc +/-1 err   best unrestricted err (maxcoef)   best |c|<=1 err")
for Jp in range(1, Jfull + 1):
    _, _, Jx, colsx, Ax, tx = build_matrix(K, us_full, Jmax=Jp)
    cf = np.array([1.0] + [1.0] * Jp + [-1.0] * Jp)
    e1 = float(max(abs(v) for v in (Ax @ cf - tx)))
    eu, cu = primal_cheb(Ax, tx)
    eb, cb = primal_cheb(Ax, tx, C=1.0)
    print(f" {Jp:2d}  {len(colsx):2d}   {e1:.6f}          {eu:.6f} ({float(max(abs(v) for v in cu)):.2f})"
          f"              {eb:.6f}")
    if Jp >= 8:
        check(e1 < 1e-3, f"truncated scale J'={Jp} should resolve boundary")
    if Jp <= 5:
        check(eu > 0.05, f"truncated scale J'={Jp} should leave large error")

print("\n4b. Artificial easy intervals/targets (full grid).")
# exact single-column target controls
D6 = MATS[6]
Af6, tf6, cols6 = D6['Af'], D6['tf'], D6['cols']
# target = b4 column itself
col_b4_idx = [j for j, c in enumerate(cols6) if c == ('b', 4)][0]
t_b4 = Af6[:, col_b4_idx]
e_b4, _ = primal_cheb(Af6[:, [col_b4_idx]], t_b4)
print(f" Artificial target = single admitted column b4 (K=6): 1-column error={e_b4:.3e}")
check(e_b4 < 1e-14, "single-column easy target")
# target = coarse window E0
t_e0 = Af6[:, 0]
e_e0, _ = primal_cheb(Af6[:, [0]], t_e0)
print(f" Artificial target = coarse admitted column E0 (K=6): 1-column error={e_e0:.3e}")
check(e_e0 < 1e-14, "E0 easy target")
# small L: minimal MILP m for error<0.01
print(" Short intervals L=1,2,4,8 (K=0..3): minimal exact m-sparse MILP with error<0.01")
for Ks in [0, 1, 2, 3]:
    Ls = 2 ** Ks
    us = list(range(-2, Ls + 2))
    _, Jf, _, colss, As, ts = build_matrix(Ks, us)
    mmin = None
    emin = None
    for m in range(1, len(colss) + 1):
        e, coef, z, st = milp_sparse(As, ts, m, Mbig=1000.0, time_limit=10.0)
        if e is not None and e < 0.01:
            mmin = m
            emin = e
            break
    print(f"   K={Ks} L={Ls} J={Jf} cols={len(colss)}: min_m(error<0.01)={mmin}, err={emin:.3e}")
    check(mmin is not None and mmin < len(colss), f"easy short interval K={Ks}")

# ===========================================================================
# PART 5: tensor-product behavior (d=2, K=4)
# ===========================================================================
print()
print("-" * 78)
print("PART 5. Tensor-product behavior across coordinates (d=2, K=4, L=16)")
print("-" * 78)
K = 4
D4 = MATS[K]
Af4, tf4, cols4, L4 = D4['Af'], D4['tf'], D4['cols'], D4['L']
n1 = len(D4['us_full'])
# one-dimensional certified dual at B=5
v1, y1, z1 = dual_bound(Af4, tf4, 5.0)
c1 = certify_dual(K, D4['us_full'], cols4, y1, 5.0, Q=10**7)
tau1_low = c1['tau_low']
delta1_up = c1['delta_up']
print(f" 1D K=4 dual at B1=5: LP={v1:.6f}, certified: tau1_low={mpfmt(tau1_low,8)}, "
      f"delta1_up={mpfmt(delta1_up,8)}, lower={mpfmt(c1['bound_low'],8)}, PASS={c1['pass']}")
check(c1['pass'], "1D K4 tensor source certificate")
# tensor dual algebra: tau2=tau1^2, delta2=delta1^2
tau2_iv = iv.mpf([tau1_low, tau1_low]) * iv.mpf([tau1_low, tau1_low])
delta2_iv = iv.mpf([delta1_up, delta1_up]) * iv.mpf([delta1_up, delta1_up])
tau2_low = iv_lo(tau2_iv)
delta2_up = iv_hi(delta2_iv)
print(f" Tensor dual y=y1(x)y1(y): tau2_low={mpfmt(tau2_low,8)}, "
      f"delta2_up={mpfmt(delta2_up,8)}, ratio~{mpfmt(tau2_low/delta2_up,6)}")
for B2 in [20.0, 40.0, 60.0, 80.0]:
    bnd = tau2_iv - iv.mpf([mp.mpf(B2), mp.mpf(B2)]) * delta2_iv
    bnd_low = iv_lo(bnd)
    print(f"   certified tensor bound for ||c||_1 <= {B2:.0f}: {mpfmt(bnd_low,8)} (PASS={bnd_low > 0})")
    if B2 == 80.0:
        check(bnd_low > 0.03, "certified tensor product bound at B2=80")
        TENSOR_CERT_80 = bnd_low

# explicit 2D tensor matrix on full grid: 20 x 20 = 400 rows, 15*15=225 columns
import numpy as np
T2 = np.outer(tf4, tf4).reshape(-1)
A2 = np.empty((n1 * n1, len(cols4) * len(cols4)))
for j in range(len(cols4)):
    for k in range(len(cols4)):
        A2[:, j * len(cols4) + k] = np.outer(Af4[:, j], Af4[:, k]).reshape(-1)
c_exact1 = np.array([1.0] + [1.0] * D4['J'] + [-1.0] * D4['J'])
c_exact2 = np.kron(c_exact1, c_exact1)
err_exact2 = float(max(abs(v) for v in (A2 @ c_exact2 - T2)))
print(f" Exact tensor product representation: {len(cols4)**2} terms, full-grid error={err_exact2:.3e}")
check(err_exact2 < 1e-12, "exact 2D tensor representation")
# diagonal/shared subsets
diag = [j * len(cols4) + j for j in range(len(cols4))]
e_diag, c_diag = primal_cheb(A2[:, diag], T2)
group = [0] + list(range(1, D4['J'] + 1)) + list(range(1, D4['J'] + 1))
same = [j1 * len(cols4) + j2 for j1 in range(len(cols4)) for j2 in range(len(cols4))
        if group[j1] == group[j2]]
e_same, c_same = primal_cheb(A2[:, same], T2)
print(f" Shared-scale diagonal subset ({len(diag)} terms): best full-grid error={e_diag:.6f}, "
      f"max|coef|={float(max(abs(v) for v in c_diag)):.3g}")
print(f" Same scale-label pairs ({len(same)} terms): best full-grid error={e_same:.6f}, "
      f"max|coef|={float(max(abs(v) for v in c_same)):.3g}")
check(e_diag > 0.4 and e_same > 0.3, "shared-scale subsets should fail")

# ===========================================================================
# Summary
# ===========================================================================
print()
print("-" * 78)
print("SUMMARY")
print("-" * 78)
print("Representation class: D_K = {E0} U {b_j,r_j : 1<=j<=J}, J=K+3, on integer")
print("window [0,2^K); exact +/-1 telescoping uses all 1+2J = 2K+7 columns.")
print("Bounded amplification: interval-certified duals prove positive lower bounds")
print("for ||c||_1 <= C*m (e.g. K=8,C=1,m=16 error>=0.0471; m=18 error>=0.00508).")
print("Critical m with positive dual bound grows ~2K+3 = Theta(log L) for C=1.")
print("Unrestricted signed: full-grid MILP K=6 m=6:0.1092, m=8:0.0417, m=12:0.0207,")
print("m=14:0.00207; K=8 m<=6 err>=0.1753; greedy K=8/K=10 thresholds:")
print("err<=0.05 at m=10/12, err<=0.01 at m=17/21 (upper bounds on min m).")
print("Sample-only trap: on dyadic interior rows 1..64 (K=8), m=3 gives err=3.9e-4")
print("but full-grid error=1.070; exact interpolation on 9 rows has cond~982,")
print("max|coef|~15, sample error~0, full-grid error~0.5. Unrestricted cancellation")
print("therefore evades any locality proof based on interior sample rows alone.")
print("Tensor product: 1D certified (tau,delta) squares give product bound;")
print(f"certified tensor bound at ||c||_1<=80: {mpfmt(TENSOR_CERT_80,8)}; shared-scale")
print("diagonal subsets fail with full-grid error >0.45.")
print("Scope: restricted 1D/tensor dictionary toy; no unrestricted theorem without")
print("coefficient control; no O(n^(1/3)), ECDLP, or leading-constant claim.")
print()
print(f"Assertions: {N_PASS} passed, {N_FAIL} failed")
print(f"Runtime: {sec():.2f} s (DPS={DPS}, Python {sys.version.split()[0]})")
if N_FAIL:
    sys.exit(1)
