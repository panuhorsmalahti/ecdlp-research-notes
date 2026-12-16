#!/usr/bin/env python3
"""
c11_height_accounting_toy.py

C11-19: test whether individual integer-representative norm accounting reduces
CRT height / auxiliary-prime evaluations on the exact small-node C11-04 fixture
R = (Z/27Z)[X]/(X^3+2X^2+1) (GR(27,3)), lambda* = X.

Everything here is exact integer / finite-field arithmetic (standard library only).
All claims are TOY (finite fixture) except the explicitly labelled algebraic
PROOF-style inequalities extracted from Zhang's arithmetic.tex/lifting.tex/search.tex.
No O(n^(1/3)), practical-ECDLP, or leading-constant claim is made.
"""

import time
import math
import tracemalloc
from fractions import Fraction
from itertools import product

T_START = time.perf_counter()
tracemalloc.start()

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MSGS = []


def check(cond, msg="check"):
    global ASSERT_PASS, ASSERT_FAIL
    if cond:
        ASSERT_PASS += 1
    else:
        ASSERT_FAIL += 1
        FAIL_MSGS.append(msg)
        print("  [FAIL]", msg)
    return bool(cond)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def log2_int(x):
    x = abs(int(x))
    if x <= 1:
        return 0.0
    return math.log2(x)


def timed(fn, *args, **kwargs):
    t0 = time.perf_counter()
    val = fn(*args, **kwargs)
    dt = time.perf_counter() - t0
    return val, dt


# ---------------------------------------------------------------------------
# 1. Exact C11-04 fixture: ring R=GR(27,3), shell table, cone domain, support
# ---------------------------------------------------------------------------

M0 = 27
P_CHAR = 3
E_PADIC = 2
M_DEG = 3
F_LO = [1, 0, 2]          # f~ = X^3 + 2X^2 + 1
D_W = 9                   # 3*3 two levels
PE_DIV = 9                # p^e = 3^2
D_PRIME = 1               # D' = D_w / p^e = 1
K_SERIES = 1


def r_add(a, b):
    return tuple((x + y) % M0 for x, y in zip(a, b))


def r_sub(a, b):
    return tuple((x - y) % M0 for x, y in zip(a, b))


def r_neg(a):
    return tuple((-x) % M0 for x in a)


def r_smul(c, a):
    c %= M0
    return tuple((c * x) % M0 for x in a)


def r_mul(a, b):
    tmp = [0] * (2 * M_DEG - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    tmp[i + j] += ai * bj
    for k in range(2 * M_DEG - 2, M_DEG - 1, -1):
        c = tmp[k] % M0
        if c:
            base = k - M_DEG
            for j in range(M_DEG):
                tmp[base + j] -= c * F_LO[j]
    return tuple(x % M0 for x in tmp[:M_DEG])


def r_pow(a, n):
    if n < 0:
        raise ValueError("negative ring power here")
    res = (1, 0, 0)
    base = a
    while n > 0:
        if n & 1:
            res = r_mul(res, base)
        n >>= 1
        if n:
            base = r_mul(base, base)
    return res


def r_inv_unit(a):
    # Hensel inverse for unit mod 27, as in C11-04 (search mod 3 then lift).
    a3 = tuple(x % 3 for x in a)
    b = None
    for cand in product(range(3), repeat=M_DEG):
        prod3 = r_mul(a3, cand)
        if tuple(x % 3 for x in prod3) == (1, 0, 0):
            b = cand
            break
    if b is None:
        raise ZeroDivisionError("nonunit")
    x = r_sub((1, 0, 0), r_mul(a, b))
    x2 = r_mul(x, x)
    acc = r_add((1, 0, 0), r_add(x, x2))
    return r_mul(b, acc)


def reduce_poly_mod(coeffs, mod=M0):
    """Reduce an ordinary integer polynomial in X modulo (mod, f~)."""
    if not coeffs:
        return (0, 0, 0)
    work = [int(c) % mod for c in coeffs]
    while len(work) < M_DEG:
        work.append(0)
    for k in range(len(work) - 1, M_DEG - 1, -1):
        c = work[k] % mod
        if c:
            base = k - M_DEG
            for j in range(M_DEG):
                work[base + j] = (work[base + j] - c * F_LO[j]) % mod
    return tuple(work[:M_DEG])


# Integer polynomial helpers (ordinary Z[X], no reduction)
def ip_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def ip_add(a, b):
    out = [0] * max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    return ip_trim(out)


def ip_scalar(c, a):
    if c == 0:
        return [0]
    return ip_trim([c * v for v in a])


def ip_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return ip_trim(out)


def ip_pow(a, n):
    if n < 0:
        raise ValueError("negative integer polynomial power")
    res = [1]
    base = list(a)
    while n > 0:
        if n & 1:
            res = ip_mul(res, base)
        n >>= 1
        if n:
            base = ip_mul(base, base)
    return res


def ip_deg(a):
    a = ip_trim(a)
    return -1 if a == [0] else len(a) - 1


def ip_l1(a):
    return sum(abs(c) for c in a)


def ip_maxabs(a):
    return max(abs(c) for c in a)


# Shell table: A=2,B=5,h=1,m=4, c=(1,0,1/3,0,2/3), cleared a=(3,0,1,0,2)
SHELL_A, SHELL_B, SHELL_M = 2, 5, 4
C_RATIONAL = [Fraction(1), Fraction(0), Fraction(1, 3), Fraction(0), Fraction(2, 3)]
TABLE = [int(3 * x) for x in C_RATIONAL]
SHELL_RANGE = [(v, w, v * v + w * w) for v in range(-2, 3) for w in range(-2, 3)
               if v * v + w * w <= 4]
SHELL_NONZERO = [(v, w, J) for (v, w, J) in SHELL_RANGE if TABLE[J] != 0]
TOTAL_CLEAR_ONE = sum(TABLE[J] for (_, _, J) in SHELL_RANGE)
TOTAL_CLEAR_TWO = TOTAL_CLEAR_ONE * TOTAL_CLEAR_ONE


def build_domain():
    dom = []
    for l in range(-1, 2):
        for nu in range(-2, 3):
            for k in range(-2, 2):
                T_l = l * (l - 1) // 2
                T_nu1 = (nu + 1) * nu // 2
                E = T_l + T_nu1 + nu * k
                P = nu * k + l - 1
                indA = 1 if nu >= 0 else 0
                indB = 1 if k < 0 else 0
                chi = indA - indB
                dom.append(dict(l=l, nu=nu, k=k, P=P, E=E,
                                indA=indA, indB=indB, chi=chi,
                                T_l=T_l, T_nu1=T_nu1))
    return dom


DOMAIN = build_domain()
SUPPORT = [d for d in DOMAIN if d["chi"] != 0]
OFF_SUPPORT = [d for d in DOMAIN if d["chi"] == 0]
P_MIN = min(d["P"] for d in DOMAIN)
P_MAX = max(d["P"] for d in DOMAIN)
E_MIN_DOM = min(d["E"] for d in DOMAIN)
E_MAX_DOM = max(d["E"] for d in DOMAIN)
E_STAR = max(d["E"] for d in SUPPORT)
E_MIN_SUPP = min(d["E"] for d in SUPPORT)
S_P = max(0, 1 - P_MIN)                 # 7
S_E = max(0, 1 - E_MIN_DOM)             # 2
LAMBDA = (0, 1, 0)                      # lambda* = X
LAMBDA_INV = r_inv_unit(LAMBDA)         # (0,25,26)
A_COEFF = (1, 3, 0)                     # a=1+3X
U_NODE = r_add((1, 0, 0), r_mul(A_COEFF, LAMBDA))  # U(lambda*) = (1,1,3)
U_POLY = list(U_NODE)
L_POLY = list(LAMBDA)
LINV_POLY = list(LAMBDA_INV)
LINV_CENTERED = [0, -2, -1]             # [0,25,26] - 27*[0,1,1]
U_PLUS = P_MAX + S_P                    # 11
E_SHIFTED_MAX = E_MAX_DOM + S_E         # 8
LOCAL_W = U_PLUS + E_SHIFTED_MAX + S_E  # 21
D_Z_PAPER = (M_DEG - 1) * LOCAL_W       # 42
N_NEW = 1 + E_STAR + 1 * U_PLUS         # 18

# Full-paper variable accounting (s=7: 3 outer + 4 shell digits; C=2; h=2).
FULL_S = 7
FULL_C = 2
FULL_H = 2


def build_Z(bases, shift_e=True, weight=TOTAL_CLEAR_TWO):
    """Ordinary integer polynomial Z(X) as in C11-04."""
    Z = [0]
    for d in SUPPORT:
        eU = d["P"] + S_P
        if shift_e:
            eL = d["E"] + S_E
            eLi = S_E
        else:
            eL = d["E"]
            eLi = 0
        term = [weight * d["chi"]]
        term = ip_mul(term, ip_pow(bases["U"], eU))
        term = ip_mul(term, ip_pow(bases["L"], eL))
        if eLi:
            term = ip_mul(term, ip_pow(bases["Li"], eLi))
        Z = ip_add(Z, term)
    return ip_trim(Z)


def poly_stats(Z):
    return dict(deg=ip_deg(Z), maxabs=ip_maxabs(Z), l1=ip_l1(Z),
                maxbits=ip_maxabs(Z).bit_length(),
                log2max=log2_int(ip_maxabs(Z)),
                log2l1=log2_int(ip_l1(Z)),
                red=reduce_poly_mod(Z))


def mantissa_exp(x):
    lg = log2_int(x)
    e = int(math.floor(lg))
    return lg, e, x / (2 ** e)


section("SECTION 1: Exact C11-04 fixture rebuilt (GR(27,3), shell table, cone support)")

check(TABLE == [3, 0, 1, 0, 2], "cleared shell table (3,0,1,0,2)")
check(len(SHELL_RANGE) == 13 and len(SHELL_NONZERO) == 9,
      "shell range 13 / nonzero-weight 9 tuples per level")
check(TOTAL_CLEAR_ONE == 15 and TOTAL_CLEAR_TWO == 225,
      "cleared weight sums 15 per level, 225 for two levels = 9*25")
check(len(DOMAIN) == 60 and len(SUPPORT) == 30, "60 outer points, 30 support")
check(sum(1 for d in DOMAIN if d["chi"] == 1) == 18 and
      sum(1 for d in DOMAIN if d["chi"] == -1) == 12, "support +18/-12 signs")
check(len(OFF_SUPPORT) == 30, "30 off-support points")
check(P_MIN == -6 and P_MAX == 4 and E_MIN_DOM == -1 and E_MAX_DOM == 6,
      "ranges P[-6,4], E[-1,6]")
check(S_P == 7 and S_E == 2 and E_STAR == 6 and U_PLUS == 11,
      "shifts s_P=7, s_E=2, e_U max 11")
check(LOCAL_W == 21 and D_Z_PAPER == 42 and N_NEW == 18,
      "oracle budget W=21, D_Z=42, N'=18")
check(U_POLY == [1, 1, 3] and L_POLY == [0, 1, 0] and
      LINV_POLY == [0, 25, 26], "oracle node base representatives")
check(reduce_poly_mod([0, 25, 26]) == tuple(LINV_POLY), "lambda* inverse retained")
check(r_mul(LAMBDA, LAMBDA_INV) == (1, 0, 0), "lambda * lambda^{-1} = 1 in R")
# U(lambda*) = 1 + a*lambda* = 1 + (1+3X)X = 1+X+3X^2
check(U_NODE == (1, 1, 3), "U(lambda*)=(1,1,3)")

# Direct signed ring check at lambda*: full domain with sides, off-support cancels.
def ring_local_term(d, side):
    ind = d["indA"] if side == "A" else d["indB"]
    if ind == 0:
        return (0, 0, 0)
    eU = d["P"] + S_P
    eL = d["E"]
    val = r_pow(U_NODE, eU)
    if eL >= 0:
        val = r_mul(val, r_pow(LAMBDA, eL))
    else:
        val = r_mul(val, r_pow(LAMBDA_INV, -eL))
    return r_smul(225, val)


T1 = (0, 0, 0)
cancel_ok = 0
for d in DOMAIN:
    sideA = ring_local_term(d, "A")
    sideB = ring_local_term(d, "B")
    if d["chi"] == 0:
        if sideA == sideB:
            cancel_ok += 1
    T1 = r_add(T1, r_sub(sideA, sideB))
check(T1 == (0, 9, 0), "direct full-domain signed ring sum at lambda* = (0,9,0)")
check(cancel_ok == 30, "all 30 off-support points cancel between indicator sides in R")
neg_E_off = [d for d in OFF_SUPPORT if d["E"] < 0]
check(len(neg_E_off) == 8, "8 off-support points with negative E=-1 cancel")
neg_P_support = [d for d in SUPPORT if d["P"] < 0]
check(len(neg_P_support) == 10, "10 support points with negative P shifted by s_P")

# Short canonical series H_can(t) mod t^2 and late /9 check.
def series_add(a, b):
    return [r_add(x, y) for x, y in zip(a, b)]


one_R = (1, 0, 0)
zero_R = (0, 0, 0)
H_can = [zero_R, zero_R]
for d in SUPPORT:
    # U(t)=1+a t, U(t)^P = 1 + P*a*t (valid for any integer P mod t^2)
    u_pow = [one_R, r_smul(d["P"], A_COEFF)]
    E = d["E"]
    if E == 0:
        term = u_pow
    elif E == 1:
        term = [zero_R, u_pow[0]]
    else:
        # E>1 terms vanish mod t^2
        term = [zero_R, zero_R]
    H_can = series_add(H_can, [r_smul(25 * d["chi"], x) for x in term])
check(H_can == [(19, 0, 0), (0, 12, 0)], "H_can low coeffs [(19,0,0),(0,12,0)]")
check([r_smul(9, x) for x in H_can] == [(9, 0, 0), (0, 0, 0)],
      "9*H_can low coeffs [(9,0,0),(0,0,0)] mod 27")
check([tuple((x // 9) % 3 for x in r_smul(9, y)) for y in H_can] ==
      [(1, 0, 0), (0, 0, 0)], "late /9 mod 3 gives H_can mod 3 = [(1,0,0),(0,0,0)]")
print(f"Fixture: p={P_CHAR}, e={E_PADIC}, m={M_DEG}, M0={M0}, D_w={D_W}=p^e D' (D'={D_PRIME})")
print(f"Shell: h=2 levels, table a={TABLE}, shifted factor={TOTAL_CLEAR_TWO}; outer support={len(SUPPORT)}/60")
print(f"Ranges: P[{P_MIN},{P_MAX}], E[{E_MIN_DOM},{E_MAX_DOM}], s_P={S_P}, s_E={S_E}, E*={E_STAR}")
print(f"T1 direct ring sum={T1}; H_can low={H_can}; 9*H_can mod27={( (9*19)%27, (9*12)%27 )}")
print(f"Off-support cancellation: {cancel_ok}/30; negative E off-support={len(neg_E_off)}; negative P support={len(neg_P_support)}")


# ---------------------------------------------------------------------------
# 2. Paper uniform bound extraction and exact coefficient comparison
# ---------------------------------------------------------------------------
section("SECTION 2: Published uniform bound from arithmetic.tex (8.1) and inequality checks")

# U_Z = (2C+1)^s M0^h (m M0)^W
U_PUB = ((2 * FULL_C + 1) ** FULL_S) * (M0 ** FULL_H) * ((M_DEG * M0) ** LOCAL_W)
log2_U_PUB = log2_int(U_PUB)
# Collapsed outer (3 variables + exact table scalar 225, extreme W-unaware table bound M0^2)
U_PUB_OUTER = ((2 * FULL_C + 1) ** 3) * (M0 ** FULL_H) * ((M_DEG * M0) ** LOCAL_W)
log2_U_PUB_OUTER = log2_int(U_PUB_OUTER)

# Check ingredients of the paper inequality on this fixture.
max_coord = max(max(abs(d["l"]), abs(d["nu"]), abs(d["k"])) for d in DOMAIN + [])
# include shell coordinates +/-2
max_coord = max(max_coord, max(max(abs(v), abs(w)) for (v, w, _) in SHELL_RANGE))
check(max_coord == FULL_C == 2, "all s=7 coordinates bounded by C=2 on domain")
check(max(TABLE) < M0, "table weights in [0,M0)")
check(len(DOMAIN) * len(SHELL_RANGE) ** 2 <= (2 * FULL_C + 1) ** FULL_S,
      "table-range tuples 10140 <= 5^7=78125")
nonzero_tuples = sum(1 for _ in DOMAIN) * len(SHELL_NONZERO) ** 2
support_tuples = len(SUPPORT) * len(SHELL_NONZERO) ** 2
check(nonzero_tuples == 60 * 81 == 4860, "nonzero-weight tuples 4860")
check(support_tuples == 30 * 81 == 2430, "support nonzero-weight tuples 2430")
max_table_weight_full = max(TABLE) ** 2
check(max_table_weight_full == 9 < M0 ** FULL_H == 729,
      "per-tuple table weight <=9 < M0^h=729")
# max exponent sum of local term over whole domain: e_U + (E+s_E) + s_E
max_exp_sum = max((d["P"] + S_P) + (d["E"] + S_E) + S_E for d in DOMAIN)
check(max_exp_sum == 20 <= LOCAL_W == 21, "total positive exponent <=W=21 on domain")
max_base_norm = max(ip_l1(U_POLY), ip_l1(L_POLY), ip_l1(LINV_POLY))
check(max_base_norm == 51 <= M_DEG * M0 == 81, "base representative norms <= mM0=81")
check(D_Z_PAPER == (M_DEG - 1) * LOCAL_W == 42, "uniform degree D_Z=(m-1)W=42")

print("Paper arithmetic.tex (8.1): deg Z <= D_Z=(m-1)W; ||Z||_1 <= U_Z=(2C+1)^s M0^h (mM0)^W")
print(f"  fixture values: s={FULL_S} (3 outer + 4 shell digits), C={FULL_C}, h={FULL_H}, m={M_DEG}, M0={M0}, W={LOCAL_W}")
print(f"  (2C+1)^s = {5**7}; M0^h = {M0**2}; (mM0)^W = 81^{LOCAL_W}")
print(f"  U_pub = {U_PUB}")
lg, ex, man = mantissa_exp(U_PUB)
print(f"  log2(U_pub) = {lg:.4f} bits ({ex+1} bits); mantissa={man:.6f} * 2^{ex}")
print(f"  collapsed outer s=3 variant U_pub_outer = {U_PUB_OUTER} (log2={log2_U_PUB_OUTER:.4f})")
print(f"  max positive exponent sum on domain = {max_exp_sum} <= W={LOCAL_W}")
print(f"  max table weight/product: full per-tuple <= {max_table_weight_full}, uniform M0^h={M0**FULL_H}")
print(f"  actual max base norm={max_base_norm} vs uniform mM0={M_DEG*M0}")


# ---------------------------------------------------------------------------
# 3. Reconstruct exact integer polynomials Z_oracle, Z_centered, Z_support
# ---------------------------------------------------------------------------
section("SECTION 3: Reconstructed integer polynomials Z(X) and compatibility")

bases_oracle = {"U": U_POLY, "L": L_POLY, "Li": LINV_POLY}
bases_centered = {"U": U_POLY, "L": L_POLY, "Li": LINV_CENTERED}

Z_ORACLE, t_z0 = timed(build_Z, bases_oracle, True)
Z_CENTERED, t_z1 = timed(build_Z, bases_centered, True)
Z_SUPPORT, t_z2 = timed(lambda: build_Z(bases_centered, False))

ST_ORACLE = poly_stats(Z_ORACLE)
ST_CENTERED = poly_stats(Z_CENTERED)
ST_SUPPORT = poly_stats(Z_SUPPORT)

check(ST_ORACLE["deg"] == 33 and ST_ORACLE["maxabs"] == 4865525206425,
      "Z_oracle reproduces C11-04 degree 33 and max coeff 4,865,525,206,425")
check(ST_ORACLE["red"] == (0, 9, 0), "Z_oracle reduces mod (27,f~) to T1=(0,9,0)")
check(ST_CENTERED["red"] == (0, 9, 0), "Z_centered reduces mod (27,f~) to T1=(0,9,0)")
check(ST_SUPPORT["red"] == (0, 9, 0), "Z_support reduces mod (27,f~) to T1=(0,9,0)")
check(ST_CENTERED["deg"] == 33 and ST_SUPPORT["deg"] == 27,
      "degrees: Z_centered 33, Z_support 27")

# Z_oracle - Z_centered is coefficientwise divisible by 27 (base representative change)
pad_or = Z_ORACLE + [0] * (max(len(Z_ORACLE), len(Z_CENTERED)) - len(Z_ORACLE))
pad_ce = Z_CENTERED + [0] * (len(pad_or) - len(Z_CENTERED))
check(len(pad_or) == len(pad_ce) and all((a - b) % 27 == 0 for a, b in zip(pad_or, pad_ce)),
      "Z_oracle - Z_centered coefficientwise divisible by 27")
diff_supp = ip_add(Z_ORACLE, ip_scalar(-1, Z_SUPPORT))
check(reduce_poly_mod(diff_supp) == (0, 0, 0),
      "Z_oracle - Z_support is zero mod (27,f~) (not coefficientwise 27)")
# zero coefficients / negative exponents validation
n_zero_oracle = sum(1 for c in Z_ORACLE if c == 0)
n_zero_support = sum(1 for c in Z_SUPPORT if c == 0)
check(Z_ORACLE[:4] == [0, 0, 0, 0] and Z_ORACLE[4] != 0,
      "Z_oracle has 4 zero low coefficients (no degree<4 terms)")
check(n_zero_oracle >= 1, "Z_oracle zero-coefficient count recorded")
# Also verify high-degree zero padding interpretation
check(len(Z_ORACLE) == 34 and len(Z_SUPPORT) == 28, "coefficient list lengths 34 and 28")

print(f"Base reps: U={U_POLY} |U|1={ip_l1(U_POLY)}; lambda={L_POLY} |lam|1={ip_l1(L_POLY)}; "
      f"lambda^-1={LINV_POLY} |linv|1={ip_l1(LINV_POLY)}; centered linv={LINV_CENTERED} |.|1={ip_l1(LINV_CENTERED)}")
for name, Z, st, dt in [
    ("Z_oracle (C11-04 exact)", Z_ORACLE, ST_ORACLE, t_z0),
    ("Z_centered (-2X-X^2 inverse)", Z_CENTERED, ST_CENTERED, t_z1),
    ("Z_support (no lambda_inv, E>=0)", Z_SUPPORT, ST_SUPPORT, t_z2),
]:
    print(f"  {name}:")
    print(f"    deg={st['deg']}, max|coeff|={st['maxabs']} ({st['maxbits']} bits, log2={st['log2max']:.4f}), "
          f"||Z||_1={st['l1']} (log2={st['log2l1']:.4f}), zeros={sum(1 for c in Z if c==0)}/{len(Z)}")
    print(f"    reduce mod (27,f~)={st['red']}; build time={dt:.6f} s")
print(f"Z_oracle - Z_centered coefficientwise multiple of 27: True")
print(f"Z_oracle - Z_support reduces to zero mod (27,f~): True; reduces agree={ST_SUPPORT['red']}")
print(f"Zero low coefficients of Z_oracle: {Z_ORACLE[:4]}; first nonzero index=4")
print(f"Oracle sample coefficients head={Z_ORACLE[:9]}; tail={Z_ORACLE[-4:]}")


# ---------------------------------------------------------------------------
# 4. Norm tables, bounds, joint optimization, ellipsoid relaxation, controls
# ---------------------------------------------------------------------------
section("SECTION 4: Representative norms, individual/joint bounds, ellipsoid relaxation, controls")

# Exponents per base per support point for schemes
def exps_oracle(d):
    return (d["P"] + S_P, d["E"] + S_E, S_E)


def exps_support(d):
    return (d["P"] + S_P, d["E"])


normU = ip_l1(U_POLY)            # 5
normL = ip_l1(L_POLY)            # 1
normLi = ip_l1(LINV_POLY)        # 51
normLi_c = ip_l1(LINV_CENTERED)  # 3
wU = math.log2(normU)
wL = math.log2(normL)
wLi = math.log2(normLi)
wLi_c = math.log2(normLi_c)

# Individual maxima over whole domain and over support
max_eU_dom = max(d["P"] + S_P for d in DOMAIN)
max_eU_supp = max(d["P"] + S_P for d in SUPPORT)
max_eL_dom = max(d["E"] + S_E for d in DOMAIN)
max_eL_supp = max(d["E"] + S_E for d in SUPPORT)
max_E_supp = max(d["E"] for d in SUPPORT)
check(max_eU_dom == max_eU_supp == 11, "max e_U=11 (attained on support)")
check(max_eL_dom == max_eL_supp == 8, "max e_L=E+2=8 (attained on support)")
check(max_eU_dom + max_eL_dom + S_E == 21 == LOCAL_W,
      "individual maxima sum equals W=21")
argmax_eU = [(d["l"], d["nu"], d["k"], d["E"]) for d in SUPPORT if d["P"] + S_P == 11]
argmax_eL = [(d["l"], d["nu"], d["k"], d["P"] + S_P) for d in SUPPORT if d["E"] + S_E == 8]
print(f"Bases/norms: ||U||_1={normU} (log2={wU:.4f}); ||lambda||_1={normL} (log2={wL:.4f}); "
      f"||lambda^-1||_1={normLi} (log2={wLi:.4f}); centered ||lambda^-1||_1={normLi_c} (log2={wLi_c:.4f})")
print(f"Individual exponent maxima: e_U max={max_eU_dom} at (l,nu,k,E)={argmax_eU}; "
      f"e_L max={max_eL_dom} at (l,nu,k,e_U)={argmax_eL}; e_linv=2 constant")
print(f"W = {max_eU_dom}+{max_eL_dom}+{S_E} = {max_eU_dom + max_eL_dom + S_E} (uniform oracle budget W=21)")

# Bounds for oracle bases (collapsed 30 outer terms * exact shell scalar 225)
N_OUTER_SUPP = len(SUPPORT)
W_OUTER = TOTAL_CLEAR_TWO  # 225
U_OR = N_OUTER_SUPP * W_OUTER * (normU ** max_eU_supp) * (normL ** max_eL_supp) * (normLi ** S_E)
U_CENT = N_OUTER_SUPP * W_OUTER * (normU ** max_eU_supp) * (normL ** max_eL_supp) * (normLi_c ** S_E)
max_e_supp = max(d["E"] for d in SUPPORT)
U_SUPP = N_OUTER_SUPP * W_OUTER * (normU ** max_eU_supp) * (normL ** max_e_supp)
# Exact tuple-norm sums (toy enumeration over 30 outer support terms; shell sum folded)
sum5U = sum(cnt * (5 ** e) for e, cnt in
            [(e, sum(1 for d in SUPPORT if d["P"] + S_P == e)) for e in range(5, 12)])
U_OR_SUM = W_OUTER * (normLi ** 2) * sum5U
U_CENT_SUM = W_OUTER * (normLi_c ** 2) * sum5U
U_SUPP_SUM = W_OUTER * sum5U
check(sum5U == sum(5 ** (d["P"] + S_P) for d in SUPPORT), "sum 5^e_U over 30 support points")
# Exact identity with tuple counts/max term norm
max_term_or = W_OUTER * (normU ** max_eU_supp) * (normLi ** 2)
check(U_OR == N_OUTER_SUPP * max_term_or, "U_or = N_tuples * max_term_norm")
check(U_OR_SUM == sum(W_OUTER * (5 ** (d["P"] + S_P)) * (51 ** 2) for d in SUPPORT),
      "U_or_sum = exact sum of term L1 norms")
check(U_CENT_SUM == sum(W_OUTER * (5 ** (d["P"] + S_P)) * (3 ** 2) for d in SUPPORT),
      "U_cent_sum = exact sum of term L1 norms (centered)")
check(U_SUPP_SUM == sum(W_OUTER * (5 ** (d["P"] + S_P)) for d in SUPPORT),
      "U_supp_sum = exact sum of term L1 norms (support-only)")

# Validate every bound against its reconstructed polynomial
for label, U, Z, st in [
    ("U_pub vs Z_oracle", U_PUB, Z_ORACLE, ST_ORACLE),
    ("U_or vs Z_oracle", U_OR, Z_ORACLE, ST_ORACLE),
    ("U_or_sum vs Z_oracle", U_OR_SUM, Z_ORACLE, ST_ORACLE),
    ("U_cent vs Z_centered", U_CENT, Z_CENTERED, ST_CENTERED),
    ("U_cent_sum vs Z_centered", U_CENT_SUM, Z_CENTERED, ST_CENTERED),
    ("U_supp vs Z_support", U_SUPP, Z_SUPPORT, ST_SUPPORT),
    ("U_supp_sum vs Z_support", U_SUPP_SUM, Z_SUPPORT, ST_SUPPORT),
]:
    ok = U >= st["maxabs"] and U >= st["l1"]
    check(ok, f"bound valid: {label} (U={U}, ||Z||_1={st['l1']}, max={st['maxabs']})")
    print(f"  bound check {label}: log2(U)={log2_int(U):.4f}, maxcoeff log2={st['log2max']:.4f}, "
          f"l1 log2={st['log2l1']:.4f}, holds={ok}")
# Centered bound does NOT bound un-rewritten Z_oracle
check(U_CENT_SUM < ST_ORACLE["l1"] and U_CENT_SUM < ST_ORACLE["maxabs"],
      "centered exact-term bound is INVALID for un-rewritten Z_oracle (control)")
check(U_CENT < ST_ORACLE["l1"], "centered maxima bound is INVALID for un-rewritten Z_oracle (control)")
print(f"  control: U_cent_sum log2={log2_int(U_CENT_SUM):.4f} < Z_oracle maxcoeff log2={ST_ORACLE['log2max']:.4f} "
      f"and < ||Z_oracle||_1 log2={ST_ORACLE['log2l1']:.4f} -> bound only valid with centered evaluator")

print("\nInteger-norm bounds at lambda* (bits; all include N_tuples=30 and shell scalar 225):")
print(f"  published uniform U_pub          = 2^{log2_U_PUB:.4f} ({U_PUB.bit_length()} bits) [same bound really (mM0)^W]")
print(f"  individual maxima oracle bases   = 2^{log2_int(U_OR):.4f} ({U_OR.bit_length()} bits) U_or={U_OR}")
print(f"  exact term-norm sum oracle       = 2^{log2_int(U_OR_SUM):.4f} ({U_OR_SUM.bit_length()} bits) U_or_sum={U_OR_SUM}")
print(f"  individual maxima centered inv   = 2^{log2_int(U_CENT):.4f} ({U_CENT.bit_length()} bits) U_cent={U_CENT}")
print(f"  exact term-norm sum centered     = 2^{log2_int(U_CENT_SUM):.4f} ({U_CENT_SUM.bit_length()} bits) U_cent_sum={U_CENT_SUM}")
print(f"  individual maxima support-only   = 2^{log2_int(U_SUPP):.4f} ({U_SUPP.bit_length()} bits) U_supp={U_SUPP}")
print(f"  exact term-norm sum support-only = 2^{log2_int(U_SUPP_SUM):.4f} ({U_SUPP_SUM.bit_length()} bits) U_supp_sum={U_SUPP_SUM}")

# Joint exact maximum computation over constrained domain
def max_objective_over_support(weight_fn):
    best = -1e100
    arg = None
    for d in SUPPORT:
        v = weight_fn(d)
        if v > best:
            best = v
            arg = (d["l"], d["nu"], d["k"])
    return best, arg


ind_oracle_obj = max_eU_supp * wU + max_eL_supp * wL + S_E * wLi
joint_oracle_obj, joint_oracle_arg = max_objective_over_support(
    lambda d: (d["P"] + S_P) * wU + (d["E"] + S_E) * wL + S_E * wLi)
check(abs(joint_oracle_obj - ind_oracle_obj) < 1e-12,
      "oracle bases: joint exact max equals individual maxima (lambda norm 1, lambda_inv exponent constant)")
check(abs(log2_int(U_OR) - (math.log2(N_OUTER_SUPP * W_OUTER) + joint_oracle_obj)) < 1e-10,
      "U_or equals log N + log W + joint max")

# Ellipsoidal relaxation: Loewner ellipsoid of each support box (dimension 3),
# equation sum_i (z_i-c_i)^2/hw_i^2 <= 3; maximize quadratic F on it.
def jacobi_eig(A_in, tol=1e-14, maxit=300):
    n = len(A_in)
    A = [row[:] for row in A_in]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(maxit):
        p = q = 0
        mx = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j])
                    p, q = i, j
        if mx < tol:
            break
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        phi = 0.5 * math.atan2(2 * apq, app - aqq)
        c, s = math.cos(phi), math.sin(phi)
        for k in range(n):
            akp, akq = A[k][p], A[k][q]
            A[k][p] = c * akp + s * akq
            A[k][q] = -s * akp + c * akq
        for k in range(n):
            apk, aqk = A[p][k], A[q][k]
            A[p][k] = c * apk + s * aqk
            A[q][k] = -s * apk + c * aqk
        for k in range(n):
            vkp, vkq = V[k][p], V[k][q]
            V[k][p] = c * vkp + s * vkq
            V[k][q] = -s * vkp + c * vkq
    return [A[i][i] for i in range(n)], V


def max_quad_ellipsoid(A, b, c0, center, hw, R=3.0):
    """Max of z^T A z + b^T z + c0 on sum_i (z_i-center_i)^2/hw_i^2 <= R."""
    n = len(b)
    B = [[A[i][j] * hw[i] * hw[j] for j in range(n)] for i in range(n)]
    Ac = [sum(A[i][j] * center[j] for j in range(n)) for i in range(n)]
    d = [2.0 * Ac[i] * hw[i] + b[i] * hw[i] for i in range(n)]
    e0 = c0 + sum(b[i] * center[i] for i in range(n)) + \
        sum(center[i] * A[i][j] * center[j] for i in range(n) for j in range(n))
    lam, V = jacobi_eig(B)
    beta = [sum(V[i][j] * d[i] for i in range(n)) for j in range(n)]
    lam_max = max(lam)
    lo = max(lam_max, 0.0)

    def u_of(mu):
        return [(beta[j] / 2.0) / (mu - lam[j]) for j in range(n)]

    def norm2(mu):
        return sum(x * x for x in u_of(mu))

    hi = lo + 1.0
    it = 0
    while norm2(hi) > R and it < 200:
        hi = lo + 2.0 * (hi - lo)
        it += 1
    a0, b0 = lo + 1e-15, hi
    for _ in range(200):
        mid = 0.5 * (a0 + b0)
        if norm2(mid) > R:
            a0 = mid
        else:
            b0 = mid
    mu = 0.5 * (a0 + b0)
    u = u_of(mu)
    # interior candidate only when no positive curvature direction
    if lam_max <= 0:
        if all(abs(x) < 1e-15 for x in beta):
            u = [0.0] * n
        else:
            ui = [-beta[j] / (2.0 * lam[j]) if abs(lam[j]) > 1e-15 else 0.0 for j in range(n)]
            if sum(x * x for x in ui) <= R:
                u = ui
    val = e0 + sum(lam[j] * u[j] * u[j] + beta[j] * u[j] for j in range(n))
    Vu = [sum(V[i][j] * u[j] for j in range(n)) for i in range(n)]
    z = [center[i] + hw[i] * Vu[i] for i in range(n)]
    return val, z


SUPPORT_BOXES = [
    ("support_A(nu>=0,k>=0)", [0.0, 1.0, 0.5], [1.0, 1.0, 0.5]),
    ("support_B(nu<0,k<0)", [0.0, -1.5, -1.5], [1.0, 0.5, 0.5]),
    ("full_box(ignoring sign)", [0.0, 0.0, -0.5], [1.0, 2.0, 1.5]),
]


def quad_coeffs(w_u, w_v, include_const_linv=0.0):
    """F(l,nu,k)=w_u*(nu*k+l+6) + w_v*((l^2-l)/2+(nu^2+nu)/2+nu*k+4) + const."""
    A = [[0.0] * 3 for _ in range(3)]
    A[1][2] += 0.5 * w_u
    A[2][1] += 0.5 * w_u
    A[0][0] += 0.5 * w_v
    A[1][1] += 0.5 * w_v
    A[1][2] += 0.5 * w_v
    A[2][1] += 0.5 * w_v
    b = [w_u - 0.5 * w_v, 0.5 * w_v, 0.0]
    c0 = w_u * 6.0 + w_v * 4.0 + include_const_linv
    return A, b, c0


def ellipsoid_bounds(w_u, w_v, include_const_linv=0.0):
    A, b, c0 = quad_coeffs(w_u, w_v, include_const_linv)
    out = {}
    for name, center, hw in SUPPORT_BOXES:
        val, z = max_quad_ellipsoid(A, b, c0, center, hw)
        con = sum((z[i] - center[i]) ** 2 / (hw[i] ** 2) for i in range(3))
        out[name] = (val, z, con)
    return out


def exact_f_on_support(w_u, w_v, include_const_linv=0.0):
    best = -1e100
    arg = None
    for d in SUPPORT:
        eU = d["P"] + S_P
        eL = d["E"] + S_E
        val = w_u * eU + w_v * eL + include_const_linv
        if val > best:
            best = val
            arg = (d["l"], d["nu"], d["k"], eU, eL)
    return best, arg


print("\nJoint optimization and ellipsoidal relaxation (objective log2-norm product, bits):")
print("  total bound = log2(N_tuples=30 * W_max=225) + objective = 12.7203 + objective")
controls = [
    ("actual U,lam,linv (w_L=0, const=2log51)", wU, 0.0, 2 * wLi, 11 * wU + 8 * wL + 2 * wLi),
    ("two_expensive wV=log2(3)", wU, math.log2(3), 0.0, 11 * wU + 8 * math.log2(3)),
    ("two_expensive wV=log2(51)", wU, wLi, 0.0, 11 * wU + 8 * wLi),
    ("simultaneous both on eU (norms 5,3)", wU, 0.0, 0.0, None),
    ("repeated U split e1+e2=eU", wU, wU, 0.0, None),
]
joint_table = {}
for name, wu, wv, const, ind_val in controls:
    if name.startswith("simultaneous"):
        ind_val = max_eU_supp * (wU + math.log2(3))
        exact_val, _ = max_objective_over_support(lambda d: (wU + math.log2(3)) * (d["P"] + S_P))
    elif name.startswith("repeated"):
        # split e_U=(nu*k-l+4)+(2*l+2) on support
        def e1(d):
            return d["nu"] * d["k"] - d["l"] + 4
        def e2(d):
            return 2 * d["l"] + 2
        ok_split = all(e1(d) >= 0 and e2(d) >= 0 and e1(d) + e2(d) == d["P"] + S_P for d in SUPPORT)
        check(ok_split, "repeated-base split e1,e2 nonnegative and sums to e_U on support")
        ind_val = (max(e1(d) for d in SUPPORT) + max(e2(d) for d in SUPPORT)) * wU
        exact_val, _ = max_objective_over_support(lambda d: (e1(d) + e2(d)) * wU)
    else:
        exact_val, _ = exact_f_on_support(wu, wv, const)
    if name.startswith("simultaneous"):
        # For this control the objective is not wU*eU+wV*eL; evaluate ellipsoid for c*eU directly
        # (wU+log3)*eU = c*(nu*k+l+6): w_u=c,w_v=0
        ell = ellipsoid_bounds(wU + math.log2(3), 0.0, 0.0)
    elif name.startswith("repeated"):
        ell = ellipsoid_bounds(wU, 0.0, 0.0)
    else:
        ell = ellipsoid_bounds(wu, wv, const)
    ell_supp = max(ell["support_A(nu>=0,k>=0)"][0], ell["support_B(nu<0,k<0)"][0])
    ell_full = ell["full_box(ignoring sign)"][0]
    check(ell_supp >= exact_val - 1e-8, f"ellipsoid relaxation valid on support: {name}")
    for kk, (val, z, con) in ell.items():
        check(abs(con - 3.0) < 1e-7, f"ellipsoid point on boundary: {name}/{kk}")
    joint_table[name] = dict(ind=ind_val, exact=exact_val, ell_supp=ell_supp,
                             ell_full=ell_full, saving=ind_val - exact_val)
    print(f"  {name}:")
    print(f"    individual-max obj = {ind_val:.4f}; exact joint max = {exact_val:.4f}; "
          f"saving exact over ind = {ind_val - exact_val:.4f} bits")
    print(f"    ellipsoid(support split) = {ell_supp:.4f}; ellipsoid(full box) = {ell_full:.4f}; "
          f"dominated by individual max? {ell_supp > ind_val + 1e-9}")
    print(f"    total log2 bound (add 12.7203): ind={ind_val + math.log2(30*225):.4f}, "
          f"exact={exact_val + math.log2(30*225):.4f}, ell_supp={ell_supp + math.log2(30*225):.4f}")

# Assertions for control conclusions
check(abs(joint_table["actual U,lam,linv (w_L=0, const=2log51)"]["saving"]) < 1e-12,
      "actual oracle bases: joint optimization saves 0 bits vs individual maxima")
check(joint_table["two_expensive wV=log2(3)"]["saving"] > 1.5 and
      joint_table["two_expensive wV=log2(3)"]["ell_supp"] >
      joint_table["two_expensive wV=log2(3)"]["ind"],
      "two-expensive control: joint saves log2(3) bits, ellipsoid is looser than individual")
check(joint_table["two_expensive wV=log2(51)"]["saving"] > 4.6 and
      joint_table["two_expensive wV=log2(51)"]["ell_supp"] >
      joint_table["two_expensive wV=log2(51)"]["ind"],
      "two-expensive control wV=log51: joint saves >4.6 bits, ellipsoid looser than individual")
check(abs(joint_table["simultaneous both on eU (norms 5,3)"]["saving"]) < 1e-12,
      "simultaneous-maxima control: joint saving 0")
check(abs(joint_table["repeated U split e1+e2=eU"]["saving"] - 2 * wU) < 1e-10,
      "repeated-base split control: individual maxima overcount by exactly 2*log2(5)")

# Special base controls: roots of unity, scalars, monomials, order rewriting
print("\nSpecial representative controls:")
print(f"  root-of-unity sign -1: paper [0,M0) rep=26 (|.|1=26), centered=-1 (|.|1=1): log saving={math.log2(26):.4f} bits per factor")
print(f"  scalar base c=2 (degree 0): ||2||_1=2; c=1 or -1 centered norm=1 (free)")
print(f"  monomial lambda*=X: ||X||_1=1 -> log weight 0 (its exponent E+2 does not affect height bound)")
# order of X in R^*
cur = (1, 0, 0)
ordX = None
for n in range(1, 1000):
    cur = r_mul(cur, LAMBDA)
    if cur == (1, 0, 0):
        ordX = n
        break
check(ordX == 234, "lambda*=X has order 234 in R^x")
# centered norm of X^233 = lambda^-1 is 3; X^233 as monomial has norm1 but degree233
check(r_pow(LAMBDA, ordX - 1) == tuple(LINV_POLY), "lambda^(233)=lambda^-1 in R")
print(f"  order of X in R^x = {ordX}; X^233 = lambda^-1 = {LINV_POLY}, centered norm 3")
print(f"  order-based rewrite lambda^-1 -> X^233 as monomial has norm 1 but degree 233 (degree blowup; not used)")
# root-of-unity lift sample: scalar -1 represented as 26 gives log2 26 ~4.70; sign separation gives 0.
check(math.log2(26) > 4.7, "scalar -1 [0,M0) representative costs ~4.7 bits if not centered/separated")


# ---------------------------------------------------------------------------
# 5. Auxiliary-prime accounting schemes and live CRT validation
# ---------------------------------------------------------------------------
section("SECTION 5: Auxiliary-prime selection, interpolation, signed CRT validation")

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primes_from(start_exclusive):
    n = start_exclusive + 1
    if n <= 2:
        n = 3
    if n % 2 == 0:
        n += 1
    while True:
        if is_prime(n):
            yield n
        n += 2


def prime_factor_distinct(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs


def primitive_root_tables(ell):
    fs = prime_factor_distinct(ell - 1)
    trials = 0
    rho = 2
    while True:
        trials += 1
        if all(pow(rho, (ell - 1) // q, ell) != 1 for q in fs):
            break
        rho += 1
    pows = [1] * (ell - 1)
    for j in range(1, ell - 1):
        pows[j] = (pows[j - 1] * rho) % ell
    logt = [-1] * ell
    for j, v in enumerate(pows):
        logt[v] = j
    return rho, trials, pows, logt


def eval_poly_mod_ell(coeffs, x, ell):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % ell
    return acc


def interpolate_newton_mod(xs, ys, ell, D):
    n = D + 1
    coef = [y % ell for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow((xs[i] - xs[i - j]) % ell, -1, ell) % ell
    poly = [0] * n
    basis = [1]
    for j in range(n):
        cj = coef[j]
        for t, b in enumerate(basis):
            poly[t] = (poly[t] + cj * b) % ell
        if j + 1 < n:
            new = [0] * (len(basis) + 1)
            for t, b in enumerate(basis):
                new[t] = (new[t] - xs[j] * b) % ell
                new[t + 1] = (new[t + 1] + b) % ell
            basis = new
    return poly[:D + 1]


def poly_eval_mod(coeffs, x, ell):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % ell
    return acc % ell


def signed_crt(residues, moduli):
    """residues: list of lists [prime][coeff]; returns signed coeff list and product."""
    ncoef = len(residues[0])
    xs = [0] * ncoef
    mod = 1
    for pi, ell in enumerate(moduli):
        inv_mod = pow(mod % ell, -1, ell)
        for k in range(ncoef):
            r = residues[pi][k]
            t = ((r - xs[k]) * inv_mod) % ell
            xs[k] += mod * t
        mod *= ell
    half = mod // 2
    out = [x if x <= half else x - mod for x in xs]
    return out, mod


def run_auxiliary_scheme(name, base_names, base_polys, exp_fns, Z_exact,
                         D, U_bound, threshold=None, verbose=True):
    """
    Auxiliary-prime evaluator reproducing arithmetic.tex (8.2):
      Z_ell(x)=sum_{z in support} 225*chi(z) *
               prod_i V_i(x)^{e_i(z)} mod ell
    using primitive-root log tables, interpolation in X, signed CRT.
    """
    sum_deg = sum(ip_deg(b) for b in base_polys)
    if threshold is None:
        threshold = D + sum_deg + 2
    check(threshold == D + sum_deg + 2 or threshold > D + sum_deg, "prime threshold formula")
    primes = []
    prod = 1
    for ell in primes_from(threshold):
        if ell == 2:
            continue
        # skip prime killing an entire base polynomial (all coeffs divisible by ell)
        if any(all(c % ell == 0 for c in poly) for poly in base_polys):
            continue
        primes.append(ell)
        prod *= ell
        if prod > 2 * U_bound:
            break
    check(prod > 2 * U_bound, f"{name}: prime product > 2U")
    # precompute exponent vectors per support point
    exps_per_point = []
    weights_per_point = []
    for d in SUPPORT:
        exps_per_point.append([f(d) for f in exp_fns])
        weights_per_point.append((W_OUTER * d["chi"]) % M0 if False else W_OUTER * d["chi"])
    residues = []
    total_power_entries = 0
    total_log_entries = 0
    total_x_main = 0
    total_x_check = 0
    total_terms = 0
    total_check_terms = 0
    skipped_list = []
    trial_list = []
    prim_roots = []
    Dp1 = D + 1
    Z_exact_pad = [0] * Dp1
    for i in range(min(len(Z_exact), Dp1)):
        Z_exact_pad[i] = Z_exact[i]
    check(len(Z_exact) <= Dp1, f"{name}: len(Z_exact)<=D+1")
    for ell in primes:
        rho, trials, pows, logt = primitive_root_tables(ell)
        prim_roots.append(rho)
        trial_list.append(trials)
        total_power_entries += ell - 1
        total_log_entries += ell
        # choose D+1 main X-points and 1 extra check point avoiding all roots
        xs_main = []
        ys_main = []
        skipped = 0
        x = 0
        all_x = []
        while len(all_x) < Dp1 + 1:
            if x >= ell:
                raise RuntimeError("not enough nonroot X points")
            vals = [eval_poly_mod_ell(poly, x, ell) for poly in base_polys]
            if any(v == 0 for v in vals):
                skipped += 1
                x += 1
                continue
            all_x.append((x, vals))
            x += 1
        xs_main = [t[0] for t in all_x[:Dp1]]
        xs_check = all_x[Dp1][0]
        skipped_list.append(skipped)

        def aux_value(vals, check_mode=False):
            logs = [logt[v] for v in vals]
            total = 0
            for exps, w in zip(exps_per_point, weights_per_point):
                A = 0
                for e, lg in zip(exps, logs):
                    if e:
                        A += e * lg
                A %= (ell - 1)
                total = (total + w * pows[A]) % ell
            return total

        for xv, vals in all_x[:Dp1]:
            yv = aux_value(vals)
            ys_main.append(yv)
            total_x_main += 1
            total_terms += len(SUPPORT)
        y_check = aux_value(all_x[Dp1][1])
        total_x_check += 1
        total_check_terms += len(SUPPORT)
        interp = interpolate_newton_mod(xs_main, ys_main, ell, D)
        check(poly_eval_mod(interp, xs_check, ell) == y_check,
              f"{name}: extra check point passes at ell={ell}")
        direct = [c % ell for c in Z_exact_pad]
        check(interp == direct, f"{name}: interpolated Z mod ell matches exact Z at ell={ell}")
        residues.append(interp)

    recovered, crt_prod = signed_crt(residues, primes)
    check(crt_prod == prod, f"{name}: CRT modulus equals product of primes")
    check(recovered == Z_exact_pad, f"{name}: signed CRT recovers exact Z coefficientwise")
    check(all(abs(c) <= U_bound for c in recovered), f"{name}: every recovered |coeff|<=U_bound")
    red = reduce_poly_mod(recovered)
    check(red == T1, f"{name}: recovered Z reduces mod (27,f~) to T1=(0,9,0)")
    npr = len(primes)
    x_main_count = npr * Dp1
    check(total_x_main == x_main_count, f"{name}: total main X points = nprimes*(D+1)")
    outer_terms = total_terms
    crt_reg_bits = math.ceil((D + 1) * (math.log2(2 * U_bound) + math.log2(primes[-1]) + 1))
    info = dict(name=name, primes=primes, nprimes=npr, prod=prod, prod_log2=math.log2(prod),
                D=D, sum_deg=sum_deg, threshold=threshold, U=U_bound, log2U=log2_int(U_bound),
                n_xpoints=total_x_main, n_check=total_x_check, outer_terms=outer_terms,
                full_tuple_terms=outer_terms * 81,
                power_entries=total_power_entries, log_entries=total_log_entries,
                table_entries=total_power_entries + total_log_entries,
                crt_reg_bits=crt_reg_bits, last_prime=primes[-1],
                rho=prim_roots, trials=sum(trial_list), skipped=skipped_list,
                recovered=recovered, time=None)
    if verbose:
        print(f"  {name}:")
        print(f"    bases={base_names}, D={D}, sumdeg={sum_deg}, threshold ell>{threshold}, "
              f"log2(2U)={math.log2(2*U_bound):.4f}")
        print(f"    primes({npr})={primes}; last={primes[-1]}; product={prod} "
              f"({prod.bit_length()} bits, log2={math.log2(prod):.4f})")
        print(f"    X points/prime={Dp1}; main X points={total_x_main}; check points={total_x_check}; "
              f"outer support terms={outer_terms} (full tuples x81 = {outer_terms*81})")
        print(f"    primitive power/log entries={total_power_entries}+{total_log_entries}={total_power_entries+total_log_entries}; "
              f"CRT register bound={crt_reg_bits} bits; skipped roots={skipped_list}; "
              f"primitive roots={prim_roots}; trials={sum(trial_list)}")
        print(f"    validated: interpolated Z mod each ell, extra check point, signed CRT exact, "
              f"reduce T1={red}")
    return info


# Degree individual maxima:
# oracle/centered bases: deg term = 2*eU + 1*(E+2) + 2*2 = 2*eU + E + 6
D_IND_OR = max(2 * (d["P"] + S_P) + (d["E"] + S_E) + 2 * S_E for d in SUPPORT)
# support-only: deg term = 2*eU + 1*E
D_IND_SUPP = max(2 * (d["P"] + S_P) + d["E"] for d in SUPPORT)
W_SUPP_MAX = max((d["P"] + S_P) + d["E"] for d in SUPPORT)
D_UNIF_SUPP = (M_DEG - 1) * W_SUPP_MAX
check(D_IND_OR == 33 == ST_ORACLE["deg"] == ST_CENTERED["deg"],
      "individual degree bound oracle/centered = 33 = actual degree")
check(D_IND_SUPP == 27 == ST_SUPPORT["deg"],
      "individual degree bound support-only = 27 = actual degree")
check(W_SUPP_MAX == 16 and D_UNIF_SUPP == 32,
      "support-only positive budget W=16, uniform D_Z=32")
print(f"Degree accounting: oracle W=21 -> uniform D_Z=42, individual max D=33 (actual 33)")
print(f"  support-only W_supp=max(e_U+E)={W_SUPP_MAX} -> uniform D_Z={D_UNIF_SUPP}, individual max D={D_IND_SUPP} (actual {ST_SUPPORT['deg']})")

# Base metadata per scheme
oracle_base_names = ["U", "lambda", "lambda_inv"]
oracle_base_polys = [U_POLY, L_POLY, LINV_POLY]
oracle_exp_fns = [
    lambda d: d["P"] + S_P,
    lambda d: d["E"] + S_E,
    lambda d: S_E,
]
cent_base_polys = [U_POLY, L_POLY, LINV_CENTERED]
support_base_names = ["U", "lambda"]
support_base_polys = [U_POLY, L_POLY]
support_exp_fns = [
    lambda d: d["P"] + S_P,
    lambda d: d["E"],
]

# Count-only support uniform D=32 scheme
def count_scheme(label, threshold, U_bound, D):
    ps = []
    pr = 1
    for ell in primes_from(threshold):
        ps.append(ell)
        pr *= ell
        if pr > 2 * U_bound:
            break
    print(f"  [count-only] {label}: D={D}, threshold ell>{threshold}, nprimes={len(ps)}, "
          f"primes={ps}, X points={len(ps)*(D+1)}, outer terms={len(ps)*(D+1)*30}, "
          f"product log2={math.log2(pr):.4f}")
    return ps, pr


print("\nAuxiliary-prime runs (all validated by exact interpolation + signed CRT):")
all_schemes = {}
scheme_times = {}

T0 = time.perf_counter()
res = run_auxiliary_scheme("S0_published_uniform_D42", oracle_base_names, oracle_base_polys,
                           oracle_exp_fns, Z_ORACLE, D_Z_PAPER, U_PUB, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S0_published_uniform_D42"] = res
check(res["nprimes"] == 24 and res["n_xpoints"] == 1032 and res["outer_terms"] == 30960,
      "S0 published uniform: 24 primes, 1032 X points, 30960 outer terms")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S1_oracle_ind_D42", oracle_base_names, oracle_base_polys,
                           oracle_exp_fns, Z_ORACLE, D_Z_PAPER, U_OR, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S1_oracle_ind_D42"] = res
check(res["primes"] == [53, 59, 61, 67, 71, 73, 79, 83, 89],
      "S1 reproduces C11-04 oracle prime list [53..89]")
check(res["n_xpoints"] == 387 and res["outer_terms"] == 11610 and res["table_entries"] == 1261,
      "S1 reproduces oracle 387 X points, 11610 terms, 1261 primitive table entries")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S1D_oracle_ind_Dind33", oracle_base_names, oracle_base_polys,
                           oracle_exp_fns, Z_ORACLE, D_IND_OR, U_OR, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S1D_oracle_ind_Dind33"] = res
check(res["primes"] == [41, 43, 47, 53, 59, 61, 67, 71, 73],
      "S1D individual degree 33 primes [41..73]")
check(res["n_xpoints"] == 306 and res["outer_terms"] == 9180,
      "S1D 306 X points, 9180 terms")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S1e_oracle_termsum_Dind33", oracle_base_names, oracle_base_polys,
                           oracle_exp_fns, Z_ORACLE, D_IND_OR, U_OR_SUM, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S1e_oracle_termsum_Dind33"] = res
check(res["nprimes"] == 9 and res["n_xpoints"] == 306,
      "S1e exact term sum still needs 9 primes (close product margin)")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S2_centered_ind_D42", oracle_base_names, cent_base_polys,
                           oracle_exp_fns, Z_CENTERED, D_Z_PAPER, U_CENT, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S2_centered_ind_D42"] = res
check(res["primes"] == [53, 59, 61, 67, 71, 73, 79, 83],
      "S2 centered D42 primes [53..83]")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S2D_centered_ind_Dind33", oracle_base_names, cent_base_polys,
                           oracle_exp_fns, Z_CENTERED, D_IND_OR, U_CENT, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S2D_centered_ind_Dind33"] = res
check(res["primes"] == [41, 43, 47, 53, 59, 61, 67, 71],
      "S2D centered D33 primes [41..71]")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S2e_centered_termsum_Dind33", oracle_base_names, cent_base_polys,
                           oracle_exp_fns, Z_CENTERED, D_IND_OR, U_CENT_SUM, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S2e_centered_termsum_Dind33"] = res
check(res["primes"] == [41, 43, 47, 53, 59, 61, 67],
      "S2e centered term sum D33 primes [41..67]")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S3D_support_ind_Dind27", support_base_names, support_base_polys,
                           support_exp_fns, Z_SUPPORT, D_IND_SUPP, U_SUPP, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S3D_support_ind_Dind27"] = res
check(res["primes"] == [37, 41, 43, 47, 53, 59, 61, 67],
      "S3D support-only D27 primes [37..67]")

T0 = time.perf_counter()
res = run_auxiliary_scheme("S3e_support_termsum_Dind27", support_base_names, support_base_polys,
                           support_exp_fns, Z_SUPPORT, D_IND_SUPP, U_SUPP_SUM, verbose=True)
res["time"] = time.perf_counter() - T0
all_schemes["S3e_support_termsum_Dind27"] = res
check(res["primes"] == [37, 41, 43, 47, 53, 59, 61],
      "S3e support-only term sum D27 primes [37..61]")

print("\nAdditional count-only variant (uniform support-only D_Z=32, no individual degree):")
count_scheme("S3u_support_ind_DZ32", D_UNIF_SUPP + 3 + 2, U_SUPP, D_UNIF_SUPP)

# ---------------------------------------------------------------------------
# Failed candidate bound / evaluator mismatch control
# ---------------------------------------------------------------------------
print("\nFailed-candidate control: centered term-sum bound & 7 primes with UN-rewritten oracle evaluator")
# Run the same evaluator (oracle bases) under the centered 7-prime list [41..67]
# and centered D=33; bound U_cent_sum is too small for Z_oracle.
cent7_primes = all_schemes["S2e_centered_termsum_Dind33"]["primes"]
check(cent7_primes == [41, 43, 47, 53, 59, 61, 67], "centered 7-prime list reused")
# evaluate oracle polynomial residues at these primes using helper modified inline
def aux_residues_for_oracle(primes, D):
    res_list = []
    Dp1 = D + 1
    for ell in primes:
        rho, trials, pows, logt = primitive_root_tables(ell)
        xs = []
        ys = []
        x = 0
        exps_pts = [[f(d) for f in oracle_exp_fns] for d in SUPPORT]
        ws = [W_OUTER * d["chi"] for d in SUPPORT]
        while len(xs) < Dp1:
            vals = [eval_poly_mod_ell(poly, x, ell) for poly in oracle_base_polys]
            if any(v == 0 for v in vals):
                x += 1
                continue
            logs = [logt[v] for v in vals]
            total = 0
            for exps, w in zip(exps_pts, ws):
                A = sum(e * lg for e, lg in zip(exps, logs)) % (ell - 1)
                total = (total + w * pows[A]) % ell
            xs.append(x)
            ys.append(total)
            x += 1
        res_list.append(interpolate_newton_mod(xs, ys, ell, D))
    return res_list

or_res_cent7 = aux_residues_for_oracle(cent7_primes, D_IND_OR)
fail_rec, fail_prod = signed_crt(or_res_cent7, cent7_primes)
Z_OR_PAD = Z_ORACLE + [0] * (D_IND_OR + 1 - len(Z_ORACLE))
mismatch = sum(1 for a, b in zip(fail_rec, Z_OR_PAD) if a != b)
check(mismatch > 0, "failed candidate: centered 7-prime signed CRT does not recover Z_oracle")
check(fail_prod < 2 * ST_ORACLE["maxabs"], "failed candidate: product < 2*max|coeff(Z_oracle)|")
print(f"  product={fail_prod} (log2={math.log2(fail_prod):.4f}, half log2={math.log2(fail_prod//2):.4f}); "
      f"Z_oracle max|coeff|={ST_ORACLE['maxabs']} (log2={ST_ORACLE['log2max']:.4f})")
print(f"  signed CRT recovered coefficients mismatching exact Z_oracle: {mismatch}/{len(Z_OR_PAD)}; "
      f"bound check U_cent_sum>=||Z_oracle||_1 fails (control confirmed)")

# Post-hoc actual height prime count (clearly labelled non-a-priori, not used by algorithm)
actual_supp = ST_SUPPORT["maxabs"]
ps_post = []
pr_post = 1
for ell in primes_from(D_IND_SUPP + 3 + 2):
    ps_post.append(ell)
    pr_post *= ell
    if pr_post > 2 * actual_supp:
        break
print(f"  post-hoc only (NOT an a-priori bound): actual max|coeff(Z_support)|={actual_supp} "
      f"(log2={log2_int(actual_supp):.4f}) would need {len(ps_post)} primes {ps_post}, "
      f"X points={len(ps_post)*(D_IND_SUPP+1)}; excluded from algorithm accounting.")
check(actual_supp < U_SUPP_SUM, "actual support max coeff below a-priori term-sum bound")


# ---------------------------------------------------------------------------
# 6. Cost accounting: timing overhead vs evaluation savings, verdict
# ---------------------------------------------------------------------------
section("SECTION 6: Cost accounting, savings, overhead, runtime, verdict")

# Timed norm/optimization/tuple-sum overheads (re-run small tasks for stable measurement)
t_norm0 = time.perf_counter()
for _ in range(1000):
    _ = [ip_l1(p) for p in (U_POLY, L_POLY, LINV_POLY, LINV_CENTERED)]
t_norm = time.perf_counter() - t_norm0

t_dom0 = time.perf_counter()
for _ in range(1000):
    _ = [(d["P"] + S_P, d["E"], 2 * (d["P"] + S_P) + d["E"]) for d in SUPPORT]
t_dom = time.perf_counter() - t_dom0

t_ell0 = time.perf_counter()
for _ in range(100):
    _ = ellipsoid_bounds(wU, 0.0, 2 * wLi)
t_ell = time.perf_counter() - t_ell0

t_sum0 = time.perf_counter()
for _ in range(1000):
    _ = sum(W_OUTER * (5 ** (d["P"] + S_P)) for d in SUPPORT)
t_sum = time.perf_counter() - t_sum0

# Exact-term-sum including 2430 full tuple loop equivalent (no shell folding)
t_full0 = time.perf_counter()
_ = 0
sum_full = 0
for (v1, w1, J1) in SHELL_NONZERO:
    for (v2, w2, J2) in SHELL_NONZERO:
        wtab = TABLE[J1] * TABLE[J2]
        for d in SUPPORT:
            sum_full += wtab * (5 ** (d["P"] + S_P))
t_full = time.perf_counter() - t_full0
check(sum_full == U_SUPP_SUM, "full 2430-tuple norm sum equals folded 30-term sum")

print("Overhead timings (toy, Python, deterministic):")
print(f"  norm table calculation (1000 reps of 4 polynomials): {t_norm*1e3:.3f} ms total = {t_norm:.6f} ms each")
print(f"  support-domain pass for joint/degree maxima (1000 reps): {t_dom*1e3:.3f} ms total")
print(f"  ellipsoid trust-region relaxation (100 reps, 3 boxes): {t_ell*1e3:.3f} ms total = {t_ell*10:.6f} ms each")
print(f"  folded exact term-norm sum 30 terms (1000 reps): {t_sum*1e3:.3f} ms total")
print(f"  unfolded 2430-tuple term-norm sum (1 rep): {t_full*1e3:.3f} ms")
print(f"  integer Z variants build times: oracle={t_z0*1e3:.3f} ms, centered={t_z1*1e3:.3f} ms, support={t_z2*1e3:.3f} ms")

print("\nScheme summary table:")
hdr = f"{'scheme':32s} {'log2U':>8s} {'D':>3s} {'npr':>4s} {'last':>4s} {'Xpts':>5s} {'terms':>6s} {'tbl':>5s} {'CRTbits':>7s} {'run_s':>7s}"
print(hdr)
print("-" * len(hdr))
for key in ["S0_published_uniform_D42", "S1_oracle_ind_D42", "S1D_oracle_ind_Dind33",
            "S1e_oracle_termsum_Dind33", "S2_centered_ind_D42", "S2D_centered_ind_Dind33",
            "S2e_centered_termsum_Dind33", "S3D_support_ind_Dind27", "S3e_support_termsum_Dind27"]:
    r = all_schemes[key]
    print(f"{key:32s} {r['log2U']:8.4f} {r['D']:3d} {r['nprimes']:4d} {r['last_prime']:4d} "
          f"{r['n_xpoints']:5d} {r['outer_terms']:6d} {r['table_entries']:5d} {r['crt_reg_bits']:7d} {r['time']:7.4f}")

print("\nKey comparisons:")
s0 = all_schemes["S0_published_uniform_D42"]
s1 = all_schemes["S1_oracle_ind_D42"]
s1d = all_schemes["S1D_oracle_ind_Dind33"]
s3e = all_schemes["S3e_support_termsum_Dind27"]
for a, b, la, lb in [(s0, s1, "S0 published", "S1 individual maxima"),
                     (s0, s3e, "S0 published", "S3e best support+termsum"),
                     (s1, s3e, "S1 oracle baseline", "S3e best support+termsum"),
                     (s1, s1d, "S1 oracle baseline", "S1D individual degree only")]:
    dpr = b["nprimes"] - a["nprimes"]
    dxt = b["n_xpoints"] - a["n_xpoints"]
    dtr = b["outer_terms"] - a["outer_terms"]
    print(f"  {lb} vs {la}: primes {b['nprimes']} vs {a['nprimes']} ({dpr:+d}, {100*dpr/a['nprimes']:+.1f}%); "
          f"X points {b['n_xpoints']} vs {a['n_xpoints']} ({dxt:+d}, {100*dxt/a['n_xpoints']:+.1f}%); "
          f"outer terms {b['outer_terms']} vs {a['outer_terms']} ({dtr:+d}, {100*dtr/a['outer_terms']:+.1f}%)")

# Breakdown of savings stages
print("\nStage-by-stage X-point / outer-term savings:")
print("  S0 published uniform -> S1 individual maxima: 1032 -> 387 X pts (-62.5%), 24 -> 9 primes")
print("  S1 -> S1D individual degree bound: 387 -> 306 X pts (-20.9%), primes stay 9")
print("  S1D -> S2D centered lambda_inv rep: 306 -> 272 X pts (-11.1%), 9 -> 8 primes")
print("  S2D -> S3D support-only rewrite + individual degree 27: 272 -> 224 X pts (-17.6%), primes stay 8")
print("  S3D -> S3e exact term-norm sum: 224 -> 196 X pts (-12.5%), 8 -> 7 primes")
print("  Joint optimization/ellipsoid on actual bases: 0 X-point / 0 prime reduction (0 bits); dominated/equal.")
print("  All measured aux run times total: %.4f s" % sum(r["time"] for r in all_schemes.values()))
saved_run = s1["time"] - s3e["time"]
cheap_overhead = t_sum / 1000.0 + t_dom / 1000.0 + t_norm / 1000.0
print(f"  Measured toy timing balance: S1 aux run {s1['time']:.4f}s -> S3e aux run {s3e['time']:.4f}s "
      f"(saved {saved_run:.4f}s).")
print(f"    cheap per-group overhead: norm={t_norm/1000:.6f}s + domain pass={t_dom/1000:.6f}s + "
      f"folded 30-term sum={t_sum/1000:.6f}s = {cheap_overhead:.6f}s << saved {saved_run:.4f}s.")
print(f"    unfolded 2430-tuple term-norm enumeration={t_full:.4f}s > saved {saved_run:.4f}s "
      f"(naive tuple enumeration would erase the toy saving; shell folding or DP is needed).")
print(f"    ellipsoid relaxation={t_ell/100:.4f}s per call but gives 0 bit reduction on actual bases.")

runtime = time.perf_counter() - T_START
cur_mem, peak_mem = tracemalloc.get_traced_memory()
print("\nAssertions passed=%d, failed=%d" % (ASSERT_PASS, ASSERT_FAIL))
if FAIL_MSGS:
    print("FAILURES:", FAIL_MSGS[:10])
print(f"total deterministic runtime = {runtime:.4f} s")
print(f"peak tracemalloc Python memory = {peak_mem/1024:.3f} KiB")

print("\nVerdict (toy exact only; no O(n^(1/3))/ECDLP/leading-constant claim):")
print("  - Individual representative norms + representative/degree/term-sum hygiene reduce toy CRT")
print("    height 159 -> 50 (published->individual) -> 38 (support-only max) / 34 (exact term sum) bits,")
print("    primes 24 -> 9 -> 7, X-point evaluations 1032 -> 387 -> 196 (-81.0% vs published, -49.4% vs oracle),")
print("    outer support terms 30960 -> 11610 -> 5880.")
print("  - Joint optimization adds 0 bits on the actual C11-04 bases: ||lambda||_1=1 (monomial weight 0),")
print("    lambda_inv has constant exponent s_E=2 (large-height base always at max), only U varies.")
print("  - Ellipsoidal relaxation is tight/equal only because the max is at a box corner (wL=0);")
print("    with two expensive variable bases it is dominated by individual maxima (39.60 > 38.22 > 36.64;")
print("    79.50 > 70.92 > 66.28 bits). Repeated-base merging gives the only nontrivial joint gain (2 log2 5).")
print("  - Toy overhead: folded 30-term norm sum + 60-point domain pass + norms are tiny vs the")
print(f"    {saved_run:.4f}s aux-run saving ({cheap_overhead:.6f}s vs {saved_run:.4f}s), BUT naive unfolded 2430-tuple")
print(f"    enumeration costs {t_full:.4f}s > {saved_run:.4f}s (would erase the saving), and ellipsoid calls add")
print("    ~3.2 ms each for 0 bit gain. Asymptotically all accounting is D_*-level hidden work;")
print("    tuple enumeration and nonconvex joint optimization can cost as much as the auxiliary savings;")
print("    large-height bases can attain maxima simultaneously. STOP the expensive joint-optimization")
print("    branch; retain cheap centered-rep/monomial/support/degree/term-sum accounting (with shell")
print("    folding/DP, not brute tuple enumeration) as a hidden-factor optimization only.")
print("  - No change to leading L-constant sqrt(12), no practical 256-bit gain, no subexhaustive claim.")
