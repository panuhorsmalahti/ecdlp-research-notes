#!/usr/bin/env python3
"""
Extrapolate the published Bernstein-Lange constants (INDOCRYPT 2012,
ePrint 2012/458) to deployed elliptic curves.

From the paper's abstract:
  "computing a discrete logarithm in a group of order l takes only
   1.77 * l^(1/3) multiplications on average using a table of size l^(1/3)
   precomputed with 1.24 * l^(2/3) multiplications."

With T = l^(1/3) and W ~= sqrt(l/T) = l^(1/3), that is:
  online time  ~ 1.77 * l^(1/3)  group operations
  precomputation ~ 1.24 * l^(2/3) group operations
  table size   = l^(1/3) entries

Table-entry size from Section 5 of the paper:
  - naive: group element + discrete log ~= 2*lg(l) bits per entry
  - compressed distinguished point (drop lg W = (1/3)lg l known zero bits):
    ~= (5/3)*lg(l) bits per entry, before the hashing/delta compression of
    Section 5.
"""

import math

CURVES = {
    "P-256 (secp256r1)": 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551,
    "secp256k1 (Bitcoin)": 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141,
    "Curve25519 / Ed25519": 0x1000000000000000000000000000000014DEF9DEA2F79CD65812631A5CF5D3ED,
    "P-384 (secp384r1)": 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973,
    "Curve448 / Ed448": 0x3FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF7CCA23E9C44EDB49AED63690216CC2728DC58F552378C292AB5844F3,
}

C_ONLINE = 1.77
C_PRECOMP = 1.24


def main():
    print(f"Constants (Bernstein-Lange 2012, full-group experiment): "
          f"online = {C_ONLINE}*n^(1/3), precompute = {C_PRECOMP}*n^(2/3)")
    print()
    header = (f"{'curve':<23} {'lg n':>7} {'n^(1/3)':>10} {'sec bits':>9} "
              f"{'lg pre':>8} {'lg T':>7} {'table bytes':>14} {'lg bytes':>9}")
    print(header)
    print("-" * len(header))
    for name, n in CURVES.items():
        lg = math.log2(n)
        online_bits = math.log2(C_ONLINE) + lg / 3.0
        pre_bits = math.log2(C_PRECOMP) + 2.0 * lg / 3.0
        t_entries = 2 ** (lg / 3.0)
        table_bits = t_entries * (5.0 / 3.0) * lg     # compressed DP + log
        table_bytes = table_bits / 8.0
        print(f"{name:<23} {lg:7.2f} {lg/3.0:10.2f} {online_bits:9.2f} "
              f"{pre_bits:8.2f} {lg/3.0:7.2f} {table_bytes:14.3e} "
              f"{math.log2(table_bytes):9.2f}")
    print()
    print("Notes:")
    print("  'n^(1/3)'      = log2(n^(1/3)), the paper's asymptotic online exponent")
    print("  'sec bits'     = log2(1.77 * n^(1/3)), concrete online work in group ops")
    print("  'lg pre'       = log2(1.24 * n^(2/3)), setup work in group ops")
    print("  'lg T'         = log2(n^(1/3)), number of table entries")
    print("  'table bytes'  = n^(1/3) entries * (5/3)*lg(n) bits / 8 (compressed DP)")
    print()
    for name in ("P-256 (secp256r1)", "Curve25519 / Ed25519"):
        n = CURVES[name]
        lg = math.log2(n)
        t_entries = 2 ** (lg / 3.0)
        naive_bytes = t_entries * 2.0 * lg / 8.0
        print(f"{name}: T = {t_entries:.3e} entries; "
              f"naive 2*lg(n)-bit entries = {naive_bytes:.3e} bytes "
              f"(~{naive_bytes / 1e21:.0f} zettabytes); "
              f"online ~ {C_ONLINE * n ** (1/3):.3e} ops "
              f"(~2^{math.log2(C_ONLINE) + lg/3.0:.2f}); "
              f"precompute ~ {C_PRECOMP * n ** (2/3):.3e} ops "
              f"(~2^{math.log2(C_PRECOMP) + 2*lg/3.0:.2f}).")


if __name__ == "__main__":
    main()
