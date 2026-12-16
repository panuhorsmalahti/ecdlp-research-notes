# Projective homogeneous Edwards quadratic-circuit representation test

Code: `projective_edwards_circuit_toy.py` · output: `projective_edwards_circuit_output.txt`

## Representation

Complete Edwards curve `x²+y² = 1 + d x² y²` (`d` nonsquare) with projective
coordinates `(X:Y:Z)` and complete addition formulas (c=1):
```
A=Z1Z2, B=A², C=X1X2, D=Y1Y2, E=dCD, F=B−E, G=B+E,
X3=A F ((X1+Y1)(X2+Y2)−C−D), Y3=A G (D−C), Z3=F G.
```
Every product is encoded by a fresh auxiliary variable and a **quadratic
equation** (straight-line circuit encoding), avoiding the degree-5
cleared-denominator equations of the affine Edwards chain
(`edwards_chain_toy.py`).  Factor-base points use affine normalization `Z=1`
(2 variables `x_i,y_i`, curve equation degree 4, `L_S(y_i)=0` degree B);
intermediate sums are projective 3-tuples determined by the circuit; the final
target condition is `Y_m − T_y Z_m = 0`.

Curve fixture: `p=101, d=27`, prime subgroup `n=23` (full order 92=4·23).
Sizes:
- `m=2, B=2`: **15 variables / 16 equations** (14 quadratic);
- `m=3, B=2/3`: **32 variables / 33 equations** (27–30 quadratic).

Solved with the sparse F4-style solver (`f4_chain_scaling_toy.py`); m=3 run in
a child process with a hard 30 s timeout.

## Results

| m,B | target | vars/eqs | F4 result | rows | max cols | basis | time | truth/unit |
|---|---|:--|:--|--:|--:|--:|--:|:--|
| 2,2 | reachable Ty=1 | 15/16 | qdim 4, unit False | 378 | 124 | 66 | 0.269 s | True / ok |
| 2,2 | nonreach Ty=70 | 15/16 | unit True | 322 | 189 | 65 | 0.194 s | False / ok |
| 3,2 | reachable Ty=10 | 32/33 | **TIMEOUT >30 s** | - | - | - | - | truth True |
| 3,3 | reachable Ty=1 | 32/33 | **TIMEOUT >30 s** | - | - | - | - | truth True |

All completed unit-ideal outcomes matched exhaustive reachable-y truth.

## Comparison at `m=3, B=2` (same sizings; Weierstrass T101, Edwards p=101)

| representation | vars | eqs / degree | time | outcome |
|---|--:|:--|--:|:--|
| Weierstrass x-only S3-chain | 4 | 5 / ≤4 | 0.013 s | complete |
| Weierstrass direct expanded `f4` | 3 | 4 / dense deg 12 | 0.018 s | complete |
| Complete Edwards affine cleared-denominator chain | 8 | 9 / ≤5 | 1.264 s | complete |
| **Projective Edwards quadratic circuit** | **32** | **33 / ≤4 (quadratic aux)** | **>30 s** | **timeout** |

- The circuit representation lowers equation degree to quadratic (quadratic
  equations 27–30), but introduces **32 variables** (vs 4/3/8), so F4 matrix
  growth explodes and even `m=3, B=2` cannot finish in 30 s.  At `m=2` it
  completes (0.27 s) and is correct, but still ~20× slower than the trivial
  Weierstrass m=2 chain.
- Random-encoding controls are not directly applicable to the coordinate
  algebraic system; generic baselines remain rho `n^{1/2}` / MITM `n^{2/3}`.
  Full accounting: all systems are exact zero-dimensional fixed-target
  elimination formulations; no preprocessing/attempt/LA/memory advantage.
- No sub-`B³` single-target decomposition or exponent gain; projective
  circuit and affine/theta-style complete models increase variables/terms
  and worsen elimination.  Theta-coordinate model proper was not implemented
  (no claim beyond tested projective Edwards circuit).

**Verdict:** negative; projective/quadratic-circuit encoding does not rescue
the algebraic elimination bottleneck.
