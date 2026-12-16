#!/usr/bin/env python3
"""
Tiny exact checks for the normalization of the reduced-arity image divisor D
of Sym^{d-1}(C) -> A = Res_{F_{q^d}/F_q}(E).

FAMILY-SPECIFIC F_{q^d} extension-field geometry only (generic A,B outside
proper subfields). No prime-field claim and no O(n^(1/3)) claim.
Runtime < 2 s; deterministic; modifies no existing file.
"""
import math
import time


def binom(n, k):
    return math.comb(n, k) if n >= k >= 0 else 0


def curve_invariants(d):
    """Generic d=3,4,6 invariants of C, Delta_- = C/(+-), and local contraction."""
    g = 1 + 3 * (d - 1) * 2 ** (d - 2)
    # involution iota: P -> -P on C; affine fixed points would need all y_i=0,
    # impossible since pairwise coprime f_i; all 2^{d-1} infinity branches are fixed.
    r = 2 ** (d - 1)
    # Riemann-Hurwitz: 2g-2 = 2(2g'-2) + r
    assert (2 * g + 2 - r) % 4 == 0
    gp = (2 * g + 2 - r) // 4
    assert gp == (g + 1 - 2 ** (d - 2)) // 2
    # q^* Delta_- = Gamma_iota in C x C; Gamma_iota^2 = 2-2g, deg q = 2
    Delta2 = 1 - g
    # adjunction consistency: K_S.Delta_- = (q^*K_S).Gamma / 2
    # q^*K_S = p1^*K_C + p2^*K_C - Delta_diag; Delta_diag.Gamma = r
    KdotDelta = ((2 * g - 2) + (2 * g - 2) - r) // 2
    assert 2 * gp - 2 == Delta2 + KdotDelta
    # formal functions: graded pieces O_Delta(-j Delta) have degree j(g-1);
    # H^1 vanishes for j>=1 since g-1 > 2gp-2.
    assert g - 1 > 2 * gp - 2
    # so local geometric genus of the contraction singularity = h^1(O_Delta)
    p_g = gp
    m = d - 1
    delta = 2 ** (d * (d - 2))
    cls = 2 * delta
    chi_D = ((-1) ** (d + 1)) * cls ** d
    chi_Sym = ((-1) ** m) * binom(g - 1, m)
    return {
        'd': d, 'm': m, 'g': g, 'r': r, 'gp': gp, 'Delta2': Delta2,
        'KdotDelta': KdotDelta, 'p_g': p_g, 'delta': delta, 'cls': cls,
        'chi_D': chi_D, 'chi_Sym': chi_Sym, 'chi_D_minus_Sym': chi_D - chi_Sym,
    }


def main():
    t0 = time.time()
    print("ExtField image normalization toy -- family-specific F_{q^d} only; no prime-field/O(n^(1/3)) claim")
    print("Generic C: g=1+3(d-1)2^{d-2}; iota=P->-P fixes r=2^{d-1} infinity branches;")
    print("Delta_-=C/iota has genus g'=(g+1-2^{d-2})/2 and Delta_-^2=1-g.")
    print("For d=3 contraction of Delta_- in Sym^2(C): p_g=h^1(O_Delta)=g'=6;")
    print("chi(O_Dnu)=chi(O_Sym^2C)+p_g=66+6=72; chi(O_D)-chi(O_Dnu)=4096-72=4024.")
    print("4030 = 4096-66 = 4024 (conductor/non-normal double locus) + 6 (p_g contraction).")

    inv = {d: curve_invariants(d) for d in (3, 4, 6)}
    print("\n== Exact arithmetic invariants ==")
    for d, v in inv.items():
        print(f"d={d},m={v['m']}: g={v['g']}, r={v['r']}, g(Delta_-)={v['gp']}, "
              f"Delta_-^2={v['Delta2']}, K.Delta_-={v['KdotDelta']}, local p_g={v['p_g']}, "
              f"delta={v['delta']}, [D]={v['cls']}*Theta, "
              f"chi(O_D)={v['chi_D']}, chi(O_Sym^m C)={v['chi_Sym']}, "
              f"chi(O_D)-chi(O_Sym^m C)={v['chi_D_minus_Sym']}")

    v3 = inv[3]
    chi_Dnu3 = v3['chi_Sym'] + v3['p_g']
    assert v3['g'] == 13 and v3['gp'] == 6 and v3['Delta2'] == -12 and v3['p_g'] == 6
    assert v3['chi_D'] == 4096 and v3['chi_Sym'] == 66 and chi_Dnu3 == 72
    assert v3['chi_D'] - chi_Dnu3 == 4024
    assert v3['chi_D'] - v3['chi_Sym'] == 4024 + v3['p_g']
    print("\n== d=3,m=2 proved normalization correction ==")
    print(f"chi(O_Dnu)={chi_Dnu3}; chi(O_D)-chi(O_Dnu)={v3['chi_D'] - chi_Dnu3}; "
          f"normalization correction vs Sym^2(C) = p_g = {v3['p_g']}")

    v4 = inv[4]
    assert v4['g'] == 37 and v4['gp'] == 17 and v4['Delta2'] == -36 and v4['p_g'] == 17
    assert v4['chi_D'] == -512 ** 4 and v4['chi_Sym'] == -binom(36, 3)
    # Conditional local-product estimate along C (rank = p_g =17 over C, genus 37)
    chi_R1_cond = v4['p_g'] * (1 - v4['g'])
    chi_Dnu4_cond = v4['chi_Sym'] + chi_R1_cond
    print("\n== d=4,m=3 structural/bounded invariants ==")
    print(f"fiber over generic T in C is Delta_- (genus {v4['gp']}), exceptional surface "
          f"E=Delta_- x C contracted to C; transverse Delta_-^2={v4['Delta2']}, local p_g={v4['p_g']}")
    print(f"R^1 f_*O rank generically {v4['p_g']} on C (g={v4['g']}); "
          f"if locally trivial/degree0: chi(R^1)=17*(1-37)={chi_R1_cond}, "
          f"chi(O_Dnu)={chi_Dnu4_cond} (CONDITIONAL, not proved globally)")
    print(f"chi(O_D)-chi(O_Sym^3C)={v4['chi_D_minus_Sym']}; "
          f"conditional chi(O_D)-chi(O_Dnu)={v4['chi_D'] - chi_Dnu4_cond}")

    print("\n== Scope ==")
    print("Proved (generic C, algebraic geometry): d=3 normalization contraction, p_g=6, chi(Dnu)=72.")
    print("Conditional/open: d=4 global R^1 twist/special-fiber torsion; no exact d=4 chi(Dnu) claimed.")
    print("No normalization-induced simpler equation or rational-split test; no prime-field/ECDlP claim.")
    print(f"Elapsed {time.time() - t0:.2f} s")


if __name__ == '__main__':
    main()
