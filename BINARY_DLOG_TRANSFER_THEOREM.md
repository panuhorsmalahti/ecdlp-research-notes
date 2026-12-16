# Binary-field DLP primitives vs elliptic-curve DLP: transfer theorem, tiny diagnostics, and cost accounting

**Files (new only; no existing file modified):**

- `BINARY_DLOG_TRANSFER_THEOREM.md` (this note)
- `binary_dlog_transfer_toy.py`
- `binary_dlog_transfer_output.txt`

**Reproduction (from `workspace`):**

```text
python binary_dlog_transfer_toy.py > binary_dlog_transfer_output.txt
```

Recorded run on Python 3.13.14 (Windows, numpy 2.5.5): **internal runtime 13.08 s**, exit code 0.
The script is deterministic except the printed runtime line (all pseudo-randomness is seeded, `20261216`).
**No `O(n^(1/3))`, sub-rho, or practical ECDLP claim is made.** Small exhaustive orbit/field tables are used
for diagnostics only.

**Sources read.** Research Log Sec.284–285; `kzoacn/math` branch `binary-dlog-v1.3`:
`README.md`, binary-field `short-proof.md`, and `build/{overview,interpolation,parameters,circles,secants,solution,cost}.tex`;
the companion `ec-dlog-lean` / `ec-dlog` abstract/README (checked for scope only: existential `L_q[1/2,c]`, no practical
or `n^(1/3)` claim); workspace overlap docs `COORDINATE_RECURRENCE_{LOWER_BOUND,BOUND_AUDIT}.md`,
`SHORT_LIST_RESIDUAL_DECODING_OPTION.md`, `IMPLICIT_LIST_RECOVERY_OPTION.md`,
`SEMAEV_DIRECT_VS_CHAIN_TOY.md`, `TROPICAL_SEMAEV_OPTION.md`, `CENTRAL_EXTENSION_CHORD_OPTION.md`,
`CORRESPONDENCE_DIVISORS_OPTION.md`, plus `RESEARCH_LOG` §284–285.

Notation: **ℓ** is the binary-field degree (Zhang's `n`, so the target group `F_{2^ℓ}^×` has order `M=2^ℓ-1≈2^ℓ`);
**n** is the workspace ECDLP group prime order (`E(F_p)` or prime-order subgroup of `E(F_{2^b})`, bit length `b≈log_2 n`),
so our budget is `B=n^{1/3}` and the `m=6` summation factor base is `B_6=n^{1/6}`.

---

## 0. Verdict

1. **No core primitive transfers to ECDLP as an attack primitive.** The binary-field algorithm is not a general
   cyclic-group algorithm: it is a **field-multiplicative-group** algorithm. Its target is `J^×` for a huge auxiliary
   extension `J=F_{q^d}` (`d=2ℓ`, `q=s^2=Θ(ℓ^2)`, `[J:F_2]=Θ(ℓ log ℓ)`), and its geometry produces a linear system
   whose solutions are **discrete logarithms in `J^×`** (selected linear factors), not discrete logarithms of points in
   `E(F_p)`.
2. **Primitive-by-primitive:**

   | # | Binary-field primitive | Status for `E(F_p)` / `E(F_{2^b})` | Exact obstruction / hidden reliance |
   |---|---|---|---|
   | (a) | Common-unit congruence `x_g X=x_h mod L` | **Generic cyclic-group algebra; transfers vacuously** | Solves only the conditioning step once scaled logs are already available. The content is the decoder/table source, which uses `J^×`. |
   | (b) | Trace-subset interpolation + digit bounds | **No elliptic analog known or algebraically visible** | Needs a field multiplicative group with Frobenius exponentiation `(1+βz)^q=1+β^q z^q`, Artin–Schreier trace subset `Ω_c` of size `≈q/2`, base-`s` digit decomposition of an exponent in `J^×`. On `E(F_p)` Frobenius is identity on rational points; scalar multiplication `[x]P` has degree `~x^2`, not digit-shift structure. On `E(F_{2^b})` Frobenius is still the identity on rational points and additive on points, not exponentiation of point elements. |
   | (c) | Frobenius translation point `β` + elliptic quartic plane sections → linear system over `Z/L` | **Auxiliary geometry only; no target-map** | The curve `E/k` (`k=F_q`, `q=Θ(ℓ^2)`) and point `P∈E(J)` are an **auxiliary tool** to write relations among logs of rational functions in `J^×` via a conceptual homomorphism `Λ:J^×→Z/L`. There is no algebraic-group homomorphism from an elliptic curve to `G_m` carrying point logarithms; rational-function evaluations land in fields, not in target points. The circuitous construction is also far above `B=n^{1/3}` if sized to `n`. |
   | (d) | Weighted incidence / 2×2 minors proving kernel line primitive | **Transfers as an abstract linear-algebra lemma; specific instantiation does not** | The proof is a self-pairing argument over `Z/L^2`: `M_r^TWΨ=0`, `Ψ^TWΨ=L·unit`, `M_r^TWM_{r'}=M_{r'}^TWM_r`. Its coefficient `L·unit` and characteristic-2 tangent-plane weight `1+q` are engineered from `s^d-1` having exact `L`-adic valuation and from `q`-Frobenius quadric geometry. It supplies no source of ECDLP equations by itself. |
   | (e) | Composite-ring pivot updates / primitive generator selection | **Generic over any cyclic modulus; transfers unchanged** | Pure linear algebra over `Z/L` with unfactored `L` (gcd/extended-Euclid column ops, gcd selection of a unit-ideal generator, CRT). Useful engineering but target ECDLP has prime order `n`, so only trivial/unit simplification applies; it does not create relations or decoders. |

3. **Genuinely new primitive worth pursuing for ECDLP?** **None.** The two abstract reusable gadgets are (i) the
   composite-ring elimination + primitive-generator selection routine and (ii) the self-pairing comparison lemma.
   Neither gives a relation-generation or decoding mechanism for `E(F_p)`. The genuinely new mathematics in Zhang v1.3
   (two trace-subset interpolations decoding common powers; elliptic quartic/plane-section linear system for logs in
   `J^×`) is specific to multiplicative groups of fields of characteristic 2.
4. **Cost verdict.** Zhang's `\tilde O(ℓ^{14})` time / `\tilde O(ℓ^9)` space is polynomial in the **binary field
   degree** `ℓ=log_2|F_{2^ℓ}^×|`; it is not polynomial in a target ECDLP group order exponent (`n^{1/3}`). If one
   tried to instantiate the geometric parameters against a prime order `n` (`d=2n`), one gets `q=Ω(n^2)`, `Θ(n^6)`
   rows and `Θ(n^4)` columns (space `Θ(n^8)` entries), and the unit conditions (`q,q±1,m,ρ` invertible mod `n`) already
   fail; if one sets `ℓ≈log_2 n`, the construction only computes logs in an unrelated `J^×` of order
   `2^{Θ(ℓ logℓ)}=n^{Θ(log log n)}`. Neither is compatible with `B=n^{1/3}` or `m=6, B=n^{1/6}`.
5. **Stopping rule triggered for the transfer line.** No `O(n^{1/3})`/sub-rho/practical ECDLP claim is made; this is a
   structural feasibility study, not a lower bound on all ECDLP algorithms.

---

## 1. What the binary-field algorithm actually does

Let `F=F_{2^ℓ}`, `M=2^ℓ-1=S_0 L` where `S_0` contains all prime powers of `M` at primes `≤2q` (`q=Θ(ℓ^2)`), and
`L` is the unfactored large cofactor. Parameters:

```
d = 2ℓ,   s = least power of two ≥ 32d,   q=s^2=Θ(ℓ^2),   k=F_q,   k_i=F_{q^i},   J=F_{q^d},
N = |J|-1 = q^d - 1,      M | N,      R=Z/L,   Rhat=Z/L^2,   u=s mod L (u^2=q, u^d=1).
```

Because primes of `L` exceed `2q`, all small counts (`q`, `q±1`, `m=#E(k)`, `ρ=q+1`, `2d`, `|T_i|`, etc.) are units
mod `L`. The target problem is `g^x=h` in `F^×`, split by CRT into small prime powers of `S_0` and the large component
mod `L`.

**Task decomposition.** Recover `x_g=κ log_γ g`, `x_h=κ log_γ h mod L` with the same unknown unit `κ` for any
surjective `Λ=log_γ:J^×→Z/L`. Then `x_g X≡x_h mod L` is the large-component congruence; with `r=gcd(x_g,L)` it is
solvable iff `r|x_h` and gives the usual period `L/r`. The two subproblems are:

1. **Decode a common power (Theorem two / `interpolation.tex`).** Take `β∈J` of degree `d` over `k`, a trace subset
   `Ω_c={z∈k^×: η+Tr_{k/F_2}(z+c/z)=1}` of size `≈q/2`, and a table `R(z)=λ(1+βz)^x` (`z∈Ω_c`, `λ∈J^×` unknown).
   Solve `D(z^s)=R(z)A(z)` on `Ω_c` for polynomials `D,A∈J[T]` with `deg D,deg A≤ds`, `D(0)=1`; this is linear in
   the `2ds+2` coefficients. Writing `x=Σ_{i<d} x_i q^i`, `x_i=s a_i+b_i`, the canonical solution is
   `D=∏ g_i^{a_i+1}`, `A=λ^{-1}∏ f_i^{s-b_i}` with `f_i(Y)=1+β_iY`, `g_i(T)=1+β_i^s T`, `β_i=β^{q^i}`.
   The trace-subset interpolation lemma bounds all root orders modulo `s`: `[ν_i-a_i]_s≤e_0=4d+4`,
   `[μ_i+b_i+1]_s≤e_0`. A single simultaneous shift `H=Σ(su_i+v_i)q^i` centers all base-`s` digits near `s/2`;
   a second interpolation minimizing `deg D` recovers the digits exactly. Uniqueness also proves the ratios
   `(1+βz)/(1+βz_0)` generate `J^×`. Cost: `O(q^3)` field operations in `J` (two linear systems of size
   `|Ω_c|×O(ds)`).
2. **Construct the log table (Theorem table / `parameters.tex`,`circles.tex`,`secants.tex`,`solution.tex`).**
   Choose an ordinary elliptic curve `E/k` (`k=F_q`, char 2) of order `m` with `d | m` and a rational point `Q` of
   order `d` (more precisely `4d | m` and cyclic rational group); let `π` be `q`-Frobenius and choose `P` with
   `πP-P=Q`; then `P∈E(J)`, `α=x(P)` has degree `d` over `k`, and `β=1/α`. Take the quotient `φ:E→E_1=E/<Q>`,
   twist `X` of `E_1`, groups `T_1=X(k)`, `Γ=X(k_2)`, `T_0=2T_1`. Embed `X` via two degree-2 pencils into
   `P^1×P^1⊂P^3` as a smooth `(2,2)` quartic; each plane `B` gives a "circle" equation
   `B(x,x^q)=0` of degree `q+1` on `P^1(k_2)` with roots counted by multiplicities. Variables are scalar labels
   `d_a` (`a∈T_1`, size `≈q`) and `p_b(x)` (`x∈P^1(k_2)`, size `≈q^2`), columns `≤q^2+1+|T_1|=O(q^2)`. Rows are
   fiber equations (`|Γ|~q^2`) and plane-section/circle rows for all `r∈T_0\{O}`, `D,E'∈D` (`(|T_0|-1)(q+1)^2~q^3`
   rows), each with `≤q+5` nonzeros. A solution from actual logarithms exists by evaluating rational functions at `P`
   and summing orders against a weight `w` derived from `Λ:J^×→R`.
3. **Comparison (`secants.tex`).** For two solutions `(d,p)`,`(d',p')`, pair the equations with a diagonal weight `W`
   (special/tangent pairs get extra weight `q`). Over `Rhat=Z/L^2`, errors are divisible by `L` so their weighted
   pairing vanishes; three identities
   `M_r^TWΨ=0`, `M_r^TWM_{r'}=M_{r'}^TWM_r`, and `Ψ^TWΨ=L·unit` (engineered via `q-\hat u^2` being `L` times a
   unit in `Rhat`) give `d_a d'_{a'}=d_{a'}d'_a mod L` for all `a,a'∈T_0\{O}`. Thus every projected solution vector
   has all 2×2 minors zero and, since the true projection generates the unit ideal, the projected solution module is a
   free line generated by the true scalar vector up to a unit.
4. **Solve/extract (`solution.tex`).** Solve the homogeneous linear system over the composite ring `R=Z/L` by
   maintaining a `c×c` generator matrix `B`; for row `a`, put `w=aB`, use extended-Euclid unimodular column ops to
   write `wU=(r,0,…)`, and update `B←BU diag(L/gcd(r,L),1,…,1)`. Select a generator of the projected free line by
   keeping `m'=gcd(m,b^{ceil(log2 L)})` on each entry (`m` starts at `L`) and assembling by CRT. Return
   `b_z=2u^{-1}(d_{φU_z}-d_{φU_{z_0}}) mod L`. Then for target `w=g,h`,
   `w^{S_0 b_z}=(1+βz_0)^{-(N/L)x_w}(1+βz)^{(N/L)x_w}`; Theorem two decodes `(N/L)x_w`, and division by `N/L`
   gives `x_w`.

**Hidden structural reliance.** Every step after step (a) uses one or more of: (i) `J^×` is cyclic of order `N=q^d-1`
and contains `F^×`; (ii) `J` is a field extension of degree `d=2ℓ` over `k`, with a norm `N_{J/F}` and Frobenius
`q`-power as an **exponent** map; (iii) `F_{2^ℓ}×` multiplicative exponent arithmetic and trace/Artin–Schreier trace
subset in characteristic 2; (iv) the auxiliary elliptic curve `E/k` lives over a small field `k=F_q` with `q=Θ(ℓ^2)`,
and its group order `m≈q` is a unit mod `L`, not a target group containing `L`. The elliptic curve is a tool to
manufacture linear equations among logarithms of **functions evaluated at `P`**, not the group whose DLP is solved.

---

## 2. Transfer theorem / obstructions

We state the precise sense in which the primitives do and do not transfer. These are structural obstruction
propositions for the Zhang primitives, not an unconditional lower bound against all ECDLP algorithms.

### Proposition 2.1 (Common-unit congruence is generic; transfers without content)

Let `H` be any cyclic group of order `N`, `g,h∈H`, and let `L|N`. Suppose there is a surjective homomorphism
`Λ:H→Z/L` and integers `x_g,x_h,κ` with `κ∈(Z/L)^×` and `x_w≡κΛ(w) mod L` for `w=g,h`. Then for any `X` with
`[X]g=h` (or `X` solving on the `L`-component), `x_g X≡x_h mod L`. Conversely, if `x_g,x_h` are known, solving this
congruence determines the `L`-component up to `gcd(x_g,L)` (period `L/gcd(x_g,L)`), including the nonunit case.

**Proof.** Immediate from homomorphism: `Λ([X]g)=XΛ(g)`. Conversely dividing by `r=gcd(x_g,L)` reduces to an
invertible congruence mod `L/r`. ∎

*Remark.* Nothing in Proposition 2.1 uses multiplicative field structure; it applies verbatim to `E(F_p)` and
`E(F_{2^b})`. The difficulty is producing the scaled pair `(x_g,x_h)` without computing logs individually, i.e.,
the table/decoder. In Zhang, the table `b_z` is built from `Λ:J^×→R`; for `E(F_p)`, the only target homomorphism is
`log_G` on the point group, and no analogue of `J^×` evaluation at linear factors is available. Toy Part 1a verifies
the algebra, nonunit period, common-unit cancellation, failure when `r∤x_h`, and failure for separate units.

### Proposition 2.2 (No elliptic Frobenius digit/interpolation analog)

In Zhang's decoder, for `z∈k=F_q`, the identity `f_i(z)^s=g_i(z^s)` and the cyclic permutation
`∏_{i<d} f_i(z)^q=∏ f_i(z)` use that for `u(z)=1+βz`:
- raising to `q` is a **field automorphism and group exponentiation**: `u(z)^q=(1+βz)^q=1+β^qz^q=u(z)^q`, and on `k`,
  `z^q=z`;
- the exponent `x` lives modulo `N=q^d-1` and has a base-`q`/base-`s` digit expansion compatible with Frobenius
  (`x=Σ x_i q^i`);
- `Ω_c` is a large (`≈q/2`) subset cut by one absolute-trace equation `Tr_{k/F_2}(z+c/z)=η`; the indicator
  `U(T)+V(T^s)` and the local Artin–Schreier identity `U^2+U=f^s+f` produce the likelihood/root-multiplicity bound.

For an elliptic-curve target `E(F_p)` (or `E(F_{2^b})`), the group law is additive and there is no field
multiplication of group elements; the analogue of exponentiation `w^{b_z}` is scalar multiplication `[b_z]Q`.
Frobenius `π` acts as the identity on rational points `E(F_p)` (and on `E(F_{2^b})`), so it supplies no digit shift or
`q`-power exponent decomposition on the target group. On extension points `E(F_{p^d})`, `π` is an additive
endomorphism satisfying `π^2-tπ+p=0` (not scalar multiplication by `q`, except special/supersingular cases), and
trace `Tr:E(F_{p^d})→E(F_p)` is additive. Any rational family `z↦P_z` from a curve of genus 0 to an elliptic curve
is constant (no nonconstant morphism `P^1→E`); the multiplication map `[x]:E→E` has degree `x^2` (Lattès map
degree `x^2` on the `x`-line), so a family `[x]P_z` cannot be interpolated by `O(ds)`-degree polynomials in `z`
with `x` encoded as digits in the way `(1+βz)^x` is. ∎

*Proof sketch of the map-degree statement.* A nonconstant morphism `P^1→E` would induce an injection of function
fields and a nonzero holomorphic differential pulled back to `P^1`, impossible since `Ω^1_{P^1}=0` (or Riemann–Hurwitz:
genus 0 cannot cover genus 1). `[x]` is finite separable of degree `x^2` (for `p∤x`), and the induced map on
`x`-coordinates is the Lattès map of degree `x^2`; its coefficients are obtained from division polynomials with
`Θ(x^2)` coefficients (cf. `CORRESPONDENCE_DIVISORS_OPTION.md` Sec. 1.2). Thus `x` cannot be recovered from
low-degree linear interpolation in a field parameter. ∎

*Caveat.* This does not rule out other elliptic-curve algorithms; it identifies exactly why the trace/interpolation
digit decoder does not transfer. Toy Part 2 verifies the decoder itself (minimal theorem parameters `d=2,s=64,q=4096,
J=F_{2^24}`) with positive planted controls and negative controls; below-threshold `s=16` diagnostic is reported only
as a hypothesis-violation check.

### Proposition 2.3 (Norm vs trace: the multiplicative-to-additive gap)

Let `J/F` be the finite-field extension used by Zhang. The norm `N_{J/F}(z)=z^{(|J|-1)/(|F|-1)}` is a
group homomorphism `J^×→F^×` satisfying `N(z^x)=N(z)^x`; this is what converts a `J^×` ratio's unknown exponent
into an `F^×` power equation decoded by Theorem two. For an elliptic curve `E/F` and extension `J/F`, the trace
`Tr_{J/F}:E(J)→E(F)`, `P↦Σ π^iP`, is an additive homomorphism satisfying `Tr([x]P)=[x]Tr(P)` and lands in the
**same target group** `E(F)` whose DLP is being solved. There is no nontrivial algebraic-group homomorphism
`E→G_m` (any regular map from a projective connected elliptic curve to `G_m` is constant). Consequently there is no
elliptic norm map that turns a point-exponent equation into a new multiplicative power equation in a smaller known-base
group without already solving ECDLP in `E(F)`.

*Finite toy check (Part 1b).* On `E/F_{11}` (`E:y^2=x^3+x+6`, `#E(F_{121})=143=11·13`) the norm in `F_{121}^×`
satisfies `N(z^x)=N(z)^x` and reduces the exponent to a known instance in `F_{11}^×` (toy table size 10); a kernel
element `N(z)=1` loses `x` completely. On `E(F_{121})`, `Tr(P)=P+π(P)` has nonzero kernel size 10, all kernel points
lose `[x]P` completely, and a non-rational `P` with `Tr(P)=G` gives `Tr([x]P)=[x]G` — exactly the target point, with
no exponent decoder. ∎

### Proposition 2.4 (Weighted incidence comparison is abstract linear algebra with a sharp hypothesis)

Suppose `R=Z/L`, `M_r,W,Ψ` satisfy over `Rhat=Z/L^2`:
`M_r^TWΨ=0`, `M_r^TWM_{r'}=M_{r'}^TWM_r`, and `Ψ^TWΨ=L·u` with `u∈R^×`. If solutions `(d,p)` of
`M_rp=d_{2r}Ψ mod L` (and their lifts) satisfy `d_a d'_{a'}=d_{a'}d'_a`, then the projection module is controlled by
the self-pairing; the proof only pairs errors divisible by `L`. The hypothesis `Ψ^TWΨ=L·unit` is essential: if
`Ψ^TWΨ` is not `L` times a unit, the subtraction coefficient may vanish or be a zero divisor and nonproportional
projections can occur.

*Toy check (Part 3D).*
- Positive instance `L=15`, 15 rows, `W=I`, `Ψ=ones`, `M_r=c_r M_base` with `c=(1,2,3)` (column sums of `M_base`
  zero, `Ψ^TΨ=15 mod 225=15·1`, Gram symmetry exact): both identities and the norm unit hold; projected columns of the
  elimination solution module are all proportional to `(1,2,3)`; composite-ring elimination (`18` variables, `45`
  rows) returns a primitive line generator; second solution `λ=7` gives zero 2×2 minors mod 15.
- Negative control `L=2`, 4 rows, `Ψ=ones(4)`, `M_1=[1,0]`, `M_2=[0,1]`: orthogonality mod 4 and Gram symmetry hold
  but `Ψ^TΨ=4≡0 mod 4` is not `2·unit`; solutions with projections `(1,0)` and `(0,1)` have nonzero 2×2 minor `1
  mod 2`, so proportionality fails as predicted. Thus the comparison lemma cannot manufacture primitivity without a
  genuine primitive projection vector. ∎

### Proposition 2.5 (Cost/instantiation barrier for `E(F_p)`)

Consider any attempt to run Zhang's geometric table construction with modulus a prime order `n` of `E(F_p)`:
1. **Match the geometry to `n`** (`d=2n` analogous to `d=2ℓ`): then `s≥32d=Ω(n)`, `q=s^2=Ω(n^2)`, `k=F_q`,
   `J=F_{q^d}` has size `n^{Ω(n)}`. The circle system has `c=O(q^2)=Ω(n^4)` columns and `a=O(q^3)=Ω(n^6)` rows
   (each `O(q)=Ω(n^2)` nonzeros); storing `B` alone costs `Ω(n^8)` entries. This is far above `B=n^{1/3}` (and
   `B^2=n^{2/3}`). Moreover the unit hypothesis fails: modulo prime `n`, not all numbers up to `2q` (including
   `q,q+1,ρ,m,...`) are invertible; indeed `n=Θ(√q)≪2q`, and denominators like `ρ=q+1` or `2d` can vanish mod `n`
   for some `q`; one cannot reduce to a large cofactor `L` because `n` is prime and has no small-prime part to strip.
2. **Match the bit length** (`ℓ≈log_2 n=b`): then `d=2b`, `q=Θ(b^2)`, linear-algebra dimensions are polynomial in
   `b`, but the algorithm's log homomorphism is `Λ:J^×→Z/L` on `J=F_{q^d}` of order `q^d=2^{Θ(b log b)}=n^{Θ(log log n)}`.
   There is no homomorphism from `E(F_p)` into `J^×` that carries `log_G` to a linear-factor table; the table
   solves a different group's DLP and does not give `k` for `[k]G=Q`.
3. **`E(F_{2^b})` target**: same obstruction; characteristic 2 only changes which interpolation lemma is available
   in the surrounding field, not the additive elliptic target structure. The companion `ec-dlog`/`ec-dlog-lean`
   preprints prove an existential `L_q[1/2,c]` search result (machine-checked for a fixed machine), not a cube-root
   or practical algorithm, and are unrelated to this transfer. ∎

---

## 3. What the toy verifies (exact, diagnostic)

**Part 1 — common unit + norm/trace.**
- Abstract `Z/35`: common-unit cancellation over all 24 units; nonunit `x_g=5,x_h=10` gives period 7 and 5 solutions;
  failure `x_g=5,x_h=3`; separate units `κ_g=1,κ_h=2` gives wrong `X`.
- Toy `E(F_101)` (order 107, `G=(78,4)`, `Q=(28,28)`, `k=37`): generic congruence recovers `k` for tested units.
- `F_{11^2}` norm vs `E(F_{121})` trace: norm multiplicative/power identity PASS; kernel element loses exponent;
  trace equivariance `Tr([x]P)=[x]Tr(P)` PASS; trace kernel (10 nonzero points) loses all information; non-rational
  `P` with `Tr(P)=G` makes `Tr([x]P)=[x]G` the target point itself.

**Part 2 — exact two-interpolation digit decoder (`d=2,s=64,q=4096,k=F_{2^12},J=F_{2^24}`).**
Minimal admissible theorem parameters (`s=32d=64`), `|Ω_c|=2024>2ds=256`, `e0=12`, `|J|-1=16777215`.
- Positive control T1: planted `x=12345678`, `λ=(777,888)`: first solve consistent rank `256/257`, root residues
  `(ν−a mod 64, μ+b+1 mod 64)=[(1,1),(1,1)]` within `e0=12`; shift `H=12695187`; second solve rank `255`,
  `deg D=64`, `ν'=[32,32]`, `μ'=[30,31]`, digits `a'=[31,31], b'=[34,33]`, recovered `x=12345678` exactly.
- Positive control T2 (edge exponent `x=16777214=|J|−2`, `λ=(1,0)`): rank `252/257` first, second rank `256`,
  `deg D=66`, recovered `x=16777214` exactly.
- Negative diagnostics: single-entry corruption still admits a full-column-rank solution (rank `257/257`, `deg D`
  changes `64→65`) and happens to preserve root orders/decoded `x` — the root-order decoder is not a table-integrity
  check; bulk corruption (half entries random) and fully pseudorandom table both give inconsistent first interpolation
  (rank `257`, no solution) and are rejected.
- Below-threshold `d=2,s=16,q=256,J=F_{2^16}`: reported only as a hypothesis-violation check (`e0=12>s/2=8`); this
  seed still decodes (`x=40000`) and is not used as a theorem counterexample.

**Part 3 — char-2 geometry and abstract comparison.**
- `E/F_4: y^2+xy=x^3+1`: `#E(F_4)=8`, `#E(F_16)=16`; found `Q` order 2 and non-rational `P` with `πP−P=Q`,
  `α=x(P)` and `β=1/α` both degree 2 over `F_4` (tiny Frobenius translation-point mechanism).
- Smooth `(2,2)` quartic image `j(t)=(x(t),x(t−S))` (`S=(1,0)`, `2S≠O`) in `P^1×P^1`: 16 distinct images from
  `E(F_16)` (injective), implicit bidegree-(2,2) system rank 8/nullity 1, coefficients in `F_4`, vanishes on all
  16 points, no `F_16`-rational singular point.
- All 85 projective Hermitian plane/circle forms over `F_4`: total root multiplicity `q+1=5` PASS; root patterns
  rank-2 `(1,1,1,1,1)` for 68 forms; rank-1 tangent forms single root multiplicity 5 for 17 forms. Plane-section
  rational point counts on the quartic image are all `≤4` (distribution `{0:32,1:26,2:8,3:6,4:13}`), matching
  `(2,2)·(1,1)=4`.
- Weighted comparison positive/negative controls and composite-ring elimination as in Proposition 2.4.

**Caveats.** All finite fixtures are tiny and diagnostic; the toy does not implement the full 117-page circle system
or verify Zhang's general proof. The below-threshold run is not a counterexample to the theorem. Exhaustive field/curve
enumeration is for diagnostics only. No cryptographic-scale or asymptotic ECDLP claim is made.

---

## 4. Cost accounting and comparison with `n^(1/3)` and `m=6, B=n^(1/6)`

Let `ℓ` be the binary-field degree of Zhang's target `F_{2^ℓ}×` and `n` the workspace ECDLP group order.

| Object | Binary-field algorithm (Zhang v1.3) | Attempted `E(F_p)` target (prime order `n`) |
|---|---|---|
| Target group / order | `F_{2^ℓ}×`, `M=2^ℓ−1≈2^ℓ`; embeds in `J^×`, `N=q^d−1` | `E(F_p)` prime order `n≈p`, bit length `b=log_2 n`; no `J^×` surrogate |
| Extension / field degrees | `d=2ℓ`, `s=Θ(ℓ)` power of 2 (`≥32d`), `q=s^2=Θ(ℓ^2)`, `[J:F_2]=d log_2 q=Θ(ℓ logℓ)`, `|J|=q^d=2^{Θ(ℓ logℓ)}`, `|J|−1=N`, `M|N` | If match `n`: `d=2n, q=Ω(n^2), |J|=n^{Ω(n)}`; if match `b`: `J^×` order `2^{Θ(b log b)}=n^{Θ(log log n)}` unrelated to `E(F_p)` |
| Extension field needed beyond base `k` | `k=F_q`, `k_2=F_{q^2}`, `k_4=F_{q^4}` (proof uses `k_4`; construction enumerates `T,T_1,G,Γ` over `k_2`, size `≈q^2`), `J=F_{q^d}` | Same auxiliary geometry can be built over small `k` only as a table tool; no target log map |
| Trace subset / table length | `|Ω_c|≈q/2=Θ(ℓ^2)` values in `J^×` | No trace-subset/Frobenius-exponent analogue on `E(F_p)`; `E(F_{2^b})` Frobenius trivial on rational points |
| Interpolation system dimensions | Two systems: rows `|Ω_c|~q=Θ(ℓ^2)`, columns `2ds+2=Θ(ds)=Θ(ℓ^2)`; `O(q^3)=O(ℓ^6)` `J`-ops per system; `J` mult `\tilde O(ℓ^2)` bits | No decoder; if scalar-multiple family attempted, `[x]P_z` has degree `x^2` (`Θ(x^2)` coefficients) |
| Circle/linear-system dimensions | Columns `c≤q^2+1+|T_1|=O(q^2)=O(ℓ^4)`; rows `a≤|Γ|+(|T_0|−1)(q+1)^2+|T_1|=O(q^3)=O(ℓ^6)`; nonzeros per row `≤q+5=O(ℓ^2)`; entries `ℓ`-bit mod `L` | If `d=2n`: `c=Ω(n^4)`, `a=Ω(n^6)` rows, `Ω(n^2)` nonzeros/row, `B` memory `Ω(n^8)` entries; unit hypotheses fail mod prime `n` |
| Elimination time/space | Basic `\tilde O(ℓ^{14})` bit time, `\tilde O(ℓ^9)` bits; adaptive `ℓ^{9.6618+o(1)}` time, `\tilde O(ℓ^{8.486})` bits; matrix `B` `O(c^2ℓ)=O(ℓ^9)` bits, field systems `O(q^2 d\log q)` bits | `Ω(n^8)` matrix entries (`Ω(n^8 log n)` bits) at `d=2n`, vs budget `B^2=n^{2/3}`; at `ℓ=log_2 n` it would only solve a `J^×` DLP unrelated to `E(F_p)` |
| Preprocessing / construction | Finite field construction `k,k_2`, curve search `\tilde O(q^5)` bit, quotient/circle rows `\tilde O(q^6 ℓ^2)=\tilde O(ℓ^{14})`; interpolation `\tilde O(q^3·ℓ^3)=\tilde O(ℓ^9)`; small primes by digits | No public relation/table source for `E(F_p)`; `E(F_p)` factor-base/summation preprocessing would be separate (`B=n^{1/3}` or `n^{1/6}`) |
| Compare with workspace budget `B=n^{1/3}` | Polynomial in `ℓ=log_2|F_{2^ℓ}×|`; not a statement about `n^{1/3}` where `n` is an elliptic group order | `Θ(n^4)` columns, `Θ(n^6)` rows, `Θ(n^8)` memory ≫ `n^{1/3}`, `n^{2/3}`; unusable |
| Compare `m=6, B_6=n^{1/6}` | Zhang gives no bounded-decomposition/factor-base relation system (`B_6` plays no role); its table is `Θ(ℓ^2)` entries, a different regime | `m=6` Semaev BKK at large `B_6` is `32 B_6^5=32n^{5/6}` (`TROPICAL_SEMAEV_OPTION.md`), already `>n^{1/3}`; it is not improved by Zhang |

**Regime distinction.** In `F_{2^ℓ}×`, the field degree `ℓ` is logarithmic in the group size, so polynomial in `ℓ`
is polynomial in `log|group|`; the algorithm can afford `q^3=ℓ^6` rows and `J`-arithmetic of `\tilde O(ℓ^2)` bits.
In ordinary prime-field ECDLP, the group order `n` is exponential in the bit length `b`; `B=n^{1/3}` is
`2^{b/3}` group operations (still exponential in `b`, sub-rho but not polynomial), and `B_6=n^{1/6}` is `2^{b/6}`.
No dimension from Zhang's construction is `O(B^{1+o})` or `O(B_6^{1+o})` for a prime-field target. The companion
`ec-dlog`/`ec-dlog-lean` result is `L_q[1/2,c]` (existential constant, formalized for a fixed machine) and likewise
gives no `n^{1/3}` primitive.

---

## 5. Overlap with our existing workspace documents

- **`COORDINATE_RECURRENCE_LOWER_BOUND.md` / audit.** Proves any nonzero linear recurrence in translated
  coordinate observables `φ(P−iG)` (`φ=x`: pole degree 2, `φ=y`: degree 3) fitting `L` terms has order `d=Ω(L)`
  (e.g. `d >= ceil((L-2)/3)` for `x`, Abel-sharpened `ceil((L-1)/3)` for prime `n>L`). This is the elliptic analogue of the
  "no low-degree linear recurrence/interpolation in a coordinate parameter" obstruction in Proposition 2.2: in
  Zhang, `(1+βz)^x` has low-complexity Frobenius-digit interpolation because the ambient structure is `J^×`; elliptic
  coordinates have pole-degree-controlled zeros, forcing linear complexity `Ω(L)`. No contradiction or new source
  arises from Zhang.
- **`SHORT_LIST_RESIDUAL_DECODING_OPTION.md` and `IMPLICIT_LIST_RECOVERY_OPTION.md`.** List/residual decoding on
  `E(F_p)` requires a public feature `v(P)` and small set `S` with capture `K≈n^{2/3}` (`M=n^{1/3}`); observed capture
  is random baseline `~M`, and public algebraic features hit capacity/divisor or chance ceilings (implicit list
  recovery only fits at `D_eff≳n−1`; synthetic planted controls pass). Zhang's trace subset `Ω_c` is a genuine
  half-field subset (`|Ω_c|≈q/2`) on which a multiplicative exponential table has strong structure, but it is a subset
  of `k^×` in `J`, not a subset of point coordinates in `E(F_p)`; list-recovery ideas do not transfer to a public
  residual set on `E(F_p)`.
- **`SEMAEV_DIRECT_VS_CHAIN_TOY.md`, `TROPICAL_SEMAEV_OPTION.md`.** Bounded-decomposition `m=6` at `B=n^{1/6}` has
  tight BKK bound `2^{m-1}B^{m-1}` (`m=4: 8n^{1/2}`, `m=5: 16n^{2/3}`, `m=6: 32n^{5/6}`) and dense Semaev support
  explosion; `m≥4` direct representation is worse than auxiliary chain. Zhang's algorithm supplies no summation
  polynomial, no factor base, no `B=n^{1/6}` decomposition; its only algebraic equations are on an auxiliary small-field
  quartic/quadric for a log table in `J^×`.
- **`CENTRAL_EXTENSION_CHORD_OPTION.md`.** Chord-incidence cocycle low-rank completion on target `E(F_p)` yielded
  roots/carry interpretation for low-rank lookup tables, but rank-1 survivors required unrestricted length-`p` lookup
  tables and exhaustive scalar labels, rejected on cost/circularity; `E23_31` exact cert shows rank-1 infeasible.
  Zhang's circle system is likewise a large incidence matrix (`O(q^3)` rows) but it is populated by geometry over a
  small auxiliary field and has a true solution from `Λ:J^×→R`; it does not supply a compact target-curve formula for
  `E(F_p)` cocycles or table entries.
- **`CORRESPONDENCE_DIVISORS_OPTION.md`.** On `E×E` over `F_p`, low-degree divisors through `(G,Q)` give only generic
  linear conditions (all `n` targets fit for `ab≥2`), fibers yield at most `≤b` target points whose scalar conversion is
  ECDLP, and any product-type divisor containing `Γ_m` costs `h^0≥4m^2` (worst balanced `Θ(n^2)`); graph equations /
  division polynomials have `Θ(m^2)` coefficients. Zhang's plane sections cut an auxiliary quartic `X` in `E_1` over
  `k=F_q` and encode logs of functions at `P∈E(J)`; they are not divisors through `(G,Q)` on the target curve, and
  their size in terms of a target prime order `n` would be `Ω(n^4)/Ω(n^6)` as above, far beyond `n^{1/3}` and `m^2`-style
  barriers.

---

## 6. Stopping rule and bottom line

- **Stop the binary-DLP-to-ECDLP transfer line.** The five requested primitives were isolated and tested:
  (a) and (e) are generic group/ring algebra; (d) is an abstract comparison lemma with an essential norm-unit
  hypothesis; (b) and (c) are genuine binary-field multiplicative-group mechanisms with no elliptic target analogue.
- **No new primitive worth pursuing for `E(F_p)` ECDLP** (or `E(F_{2^b})` ECDLP) was identified. The reusable
  engineering pieces (composite-ring elimination with unit-generator CRT; self-pairing comparison template) do not
  address the missing relation/decoder source.
- **No `O(n^{1/3})`, sub-rho, or practical ECDLP claim is made.** The explicit small toys confirm finite identities and
  counterexamples only; the structural obstruction propositions are about failure of these primitives to transfer, not
  a lower bound against all elliptic-curve algorithms.
- **Existing workspace files were not modified.** Only the three deliverables
  `BINARY_DLOG_TRANSFER_THEOREM.md`, `binary_dlog_transfer_toy.py`, `binary_dlog_transfer_output.txt` were created.
