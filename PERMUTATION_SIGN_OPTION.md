# Priority 8 — Permutation-sign extraction through reversible synthesis

**Status:** clean obstruction theorem proved and finite-verified; no exponent-changing
mechanism found; stopping rule triggered. **No `O(n^(1/3))` or ECDLP claim is made.**

Deliverables (only these three files were created):

- `PERMUTATION_SIGN_OPTION.md` (this file)
- `permutation_sign_toy.py`
- `permutation_sign_output.txt`

Reproduction (deterministic, no randomness; Python 3.13.14; wall time about 0.04 s):

```text
python permutation_sign_toy.py > permutation_sign_output.txt
```

Inputs read: `CODEX_NEXT_IDEAS_4.md` Priority 8 (lines 820–907),
`RESEARCH_FRONTIER_STATUS_20261215.md`, and `RESEARCH_LOG.md` through §139.
No existing file was modified.

---

## 1. Executive summary

1. **Exact identity.** On `D = {0,…,n-1} × {0,1}`,
   `Pi_{Q,h}(s,t) = (s, t xor ([s]G=Q) h(s))` is a single transposition of
   `((k,0),(k,1))` when `h(k)=1` and the identity when `h(k)=0`, where
   `Q=[k]G`. Hence `sgn(Pi_{Q,h}) = (-1)^{h(k)}`. Verified exhaustively on
   small prime-order toys (`n=3,5,7`, all `2^n` predicates `h` and all `k`;
   1080 pairs, 0 mismatches), on `n=11,13` sampled predicates (184 checks),
   and on the actual curve `E/F_5: y^2=x^3+2x+1` of prime order 7 (14 checks).
2. **Exact reversible Boolean circuit obstruction.** If a gate on `m`
   register bits leaves at least one wire idle (equivalently, its action
   factors through a proper subset of the `m` wires), then as a permutation
   of all `2^m` states it is a direct product of `2^{m-|S|} ≥ 2` identical
   copies of its action on its support `S`, hence has sign `+1`. Therefore
   every circuit composed only of such gates is an **even** permutation of
   the full cube. In particular, for `m ≥ 4` every circuit over NOT, CNOT
   and (3-bit) Toffoli gates is even; embedding a 3-bit Toffoli in `m=4`
   gives 2 disjoint transpositions (even, moves 4 states), in `m=5` gives 4
   (even, moves 8 states), while a 3-bit Toffoli on exactly `m=3` bits is a
   single transposition (odd, moves 2 states). An `m`-bit generalized
   Toffoli touching all `m` bits is odd, but it is a global controlled
   operation, not a bounded-fan-in gate.
3. **What the obstruction does and does not say.** It does not forbid an odd
   *restricted* permutation on a valid subset `V` of the cube. It says any
   odd action on `V` realized by a local-gate circuit forces the complement
   `X \ V` to carry the same odd sign (`sgn(F) = sgn(F|_V) sgn(F|_{X\V}) = +1`).
   The unknown sign migrates to the invalid/ancilla domain. An odd gate on
   the full cube requires a full-support operation, e.g. a controlled gate
   whose control pattern encodes `k` or the predicate `[s]G=Q`; that is a
   hidden global controlled operation, not a compact local factorization.
4. **Sharper restricted-domain finding (important nuance).** For the clean
   ancilla valid set `V={s<n, t∈{0,1}, a=0}`, *all* Toffoli-type gates that
   preserve `V` have efficiently computable (`O(b)` digit-count) restricted
   signs; verified on every `V`-preserving gate (60 of 108 for `m=4`; 243 and
   255 of 405 for `m=5`, 0 formula mismatches). Partial scalar-pattern
   cylinders span all functions on `[0,n)` over `F_2` (rank `n` in every
   toy), and **given `k`** there is a compact `V`-preserving factorization of
   `Pi` into at most `b` such gates, each with cheap restricted sign
   (Section 6 of the toy; max 2, 3, 3 gates for `n=3,5,7`). **However**, the
   pattern list of that factorization is a function of `k` and uniquely
   determines `k`; constructing it from public `(E,G,Q,h)` without `k` is
   precisely the inverse problem. The public natural circuit
   (compute `[s]G=Q` into an ancilla, CNOT the target, uncompute) has factors
   that do *not* preserve `V`; local restricted signs do not multiply, its
   full sign is even, and its valid-domain sign equals its complement sign
   (odd). Computing that restricted sign by definition costs domain
   enumeration; no local formula shortcut was found.
5. **Stopping rule triggered.** Every natural public factorization examined
   either (a) needs a global controlled operation whose control pattern
   encodes `k`, (b) needs enumeration of the valid domain, or (c) needs a
   restricted/complement sign correction equivalent to the original inverse
   problem. No `O(n^(1/3))` speedup is obtained.

---

## 2. Exact identity and the factorization target

### 2.1 The identity

Let `E/F_p` be an elliptic curve, `G ∈ E(F_p)` a point of prime order `n`,
`Q = [k]G` with `0 ≤ k < n`, and `h : {0,…,n-1} → {0,1}` any predicate.
On

`D = {0,…,n-1} × {0,1}`

define

`Pi_{Q,h}(s,t) = ( s, t xor ( [s]G = Q ) · h(s) )`.

**Proposition 1.** For every `k` and `h`:

- if `h(k)=0`, `Pi_{Q,h}` is the identity on `D`;
- if `h(k)=1`, `Pi_{Q,h}` is exactly the transposition `((k,0) (k,1))`;
- consequently `sgn(Pi_{Q,h}) = (-1)^{h(k)}`.

**Proof.** Since `G` has order `n`, the map `s ↦ [s]G` is a bijection from
`{0,…,n-1}` onto `⟨G⟩`. Hence `[s]G = Q` holds for exactly one `s`, namely
`s=k`. For `s≠k` both points `(s,0)` and `(s,1)` are fixed. For `s=k`, the
second coordinate is toggled iff `h(k)=1`; if `h(k)=1` the two states `(k,0)`
and `(k,1)` are exchanged and all other points are fixed, giving one 2-cycle
(sign `-1`); if `h(k)=0` all points are fixed (sign `+1`). ∎

Choosing `h_j(s) =` the `j`-th bit of `s` (or any separating family of
predicates) and evaluating `(-1)^{h_j(k)}` for `j=0,…,b-1` recovers all `b`
bits of `k`; one final `[k]G = Q` check verifies the candidate. The identity
is exact for every prime-order group; no generic-group or elliptic-specific
property beyond bijectivity of `s ↦ [s]G` is used.

### 2.2 Factorization and sign multiplicativity target

Let `X = {0,1}^m`, `|X| = 2^m`, and write `ε(σ) ∈ F_2` for the sign bit of a
permutation `σ` of `X`, so `sgn(σ)=(-1)^{ε(σ)}`. Sign is multiplicative under
composition:

`ε(σ ∘ τ) = ε(σ) + ε(τ) (mod 2)`.

Encode `D` injectively into `X` (for `m = ⌈log_2(2n)⌉`, or into a clean
ancilla slice `V` of `m=b+2` bits via `s | (t<<b)`, ancilla `a=0`); let `V`
be the valid-domain image. If a permutation `F` of `X` preserves `V`, then
it restricts to permutations of `V` and `X\V`, and

`ε(F) = ε(F|_V) + ε(F|_{X\V}) (mod 2)`.  (1)

More generally, if `F` preserves a partition `X = ⊔_{j=1}^r X_j`, then
`ε(F) = Σ_j ε(F|_{X_j})`.

The Priority 8 target is a factorization

`F = f_L ∘ f_{L-1} ∘ ⋯ ∘ f_1`

of a permutation agreeing with `Pi_{Q,h}` on `V`, such that:

1. **Compact factorization:** the description length of `f_1,…,f_L` and the
   cost `C_fact` of constructing them from public `(E,G,Q,h)` are small
   (at most `n^{1/3+o(1)}` total, ideally `poly(b)`).
2. **Efficient factor signs:** each factor's sign on the relevant invariant
   domain (or the capability to compute its restricted sign) has cost `C_i`.
   If every partial composition preserves `V`, multiplicativity gives
   `ε(F|_V) = Σ_i ε(f_i|_V) mod 2`. If some factor does not preserve `V`,
   `f_i|_V` is not a self-map of `V`, its restricted sign is undefined, and
   the product formula does not apply.
3. **Efficient domain correction / no hidden operation:** the relation (1)
   together with ancilla-slice factorizations must be resolved without
   enumerating `V` or the complement, and no factor may amount to a global
   controlled operation whose control pattern is the unknown `k` (or whose
   sign already is the predicate `[s]G=Q`).
4. **Full cost:** with `b` predicate queries,

   `T = b ( C_fact + Σ_{i=1}^L C_i + C_domain ) + O(1)`,

   where `C_domain` includes computing the valid/complement/ancilla-slice
   restricted signs and corrections. The restricted-sign cost must be
   included; it cannot be absorbed into `O(1)`.

### 2.3 Why the identity alone gives no speedup

`Pi_{Q,h}` is defined by a single transposition at an unknown scalar `k`.
The identity `sgn(Pi)=(-1)^{h(k)}` merely restates the predicate as a sign.
A factorization into gates is easy to *write down* if one uses the predicate
`[s]G=Q` as an oracle, but that predicate is the object being computed. To
evaluate the sign via (1), one needs either:

- a factorization where every factor preserves `V` and each restricted sign
  is known without knowing `k`; or
- an efficient way to evaluate the restricted sign of the composite on `V`
  (equivalently, by (1), on `X\V`).

The second option is not supplied by the circuit's local structure: the
natural clean-ancilla implementation is globally even, so its sign on the
valid slice is exactly compensated on the invalid/ancilla complement.

---

## 3. Reversible Boolean circuit obstruction

### 3.1 Support, idle wires, and the replication lemma

Let `X={0,1}^m`. A gate `g` on `m` wires has **support** `S ⊆ {1,…,m}` if,
after reordering wires, `g = g_S × id_{S^c}` with `g_S` a permutation of
`{0,1}^{|S|}`. Equivalently, every wire outside `S` is **idle**: it is
neither changed nor read. Let `w=|S|`.

**Lemma 2 (slice replication).** If `w < m`, then `g` is an even permutation
of `X`, i.e. `ε(g)=0`. If `w=m`, then `ε(g)=ε(g_S)` can be either parity.

**Proof.** Reorder `X ≅ {0,1}^w × {0,1}^{m-w}`. Then
`g(y,z)=(g_S(y), z)`. Each cycle of `g_S` of length `ℓ` appears as `2^{m-w}`
disjoint `ℓ`-cycles of `g`, one for each `z`. Since sign is the product of
`(-1)^{ℓ-1}` over cycles,

`sgn(g) = sgn(g_S)^{2^{m-w}}`.

If `w<m`, then `m-w≥1`, so `2^{m-w}` is even and the sign is `+1`
(equivalently, every transposition of `g_S` is replicated an even number of
times). ∎

**Theorem 3 (even-circuit obstruction).** A circuit `F = g_t ∘ ⋯ ∘ g_1` on
`m` register bits in which every gate `g_i` has at least one idle wire
(`|S_i| < m`) induces an even permutation of `X`: `ε(F)=0`.

**Proof.** By Lemma 2, `ε(g_i)=0` for each `i`; by multiplicativity of sign,
`ε(F)=Σ_i ε(g_i)=0`. ∎

Immediate corollaries:

- **Bounded fan-in.** If every gate touches at most `w_max < m` wires, then
  `F` is even. For `m≥4`, the standard reversible library `{NOT, CNOT,
  3-bit Toffoli}` has `w_max=3<m`, so every circuit over that library is
  even. For `m=5`, even a 4-bit generalized Toffoli embedded in 5 wires has
  one idle wire and is even.
- **The `m=3` exception.** For `m=3`, a 3-bit Toffoli touches all `3` wires
  and is a single transposition (odd). NOT and CNOT on `m=3` are even. So
  odd permutations do exist for `m=3` with a full-support gate.
- **Embedded 3-bit Toffoli.** On `m=4` bits a 3-bit Toffoli has one idle
  wire and is two disjoint transpositions (moves 4 states, even); on `m=5` it
  is four disjoint transpositions (moves 8 states, even). It is *not* odd
  when embedded in more than 3 bits.
- **Full-support `m`-bit Toffoli.** A generalized Toffoli with `m-1`
  controls (all satisfied on one assignment) and one target bit is a single
  transposition of two states differing only in the target: odd. It touches
  all `m` wires. It is an unbounded-fan-in global controlled gate; its
  control pattern is a complete assignment of the other `m-1` wires.
- **Touching all bits is necessary but not sufficient for oddness.** A gate
  can touch all `m` wires and still be even (e.g. a product of two disjoint
  transpositions, or any permutation that merely depends on all bits in an
  even way). The exact criterion used here is factorization through a proper
  subset of wires (`|S|<m`), which forces evenness.

### 3.2 What this means for `Pi_{Q,h}`

Suppose `Pi_{Q,h}` is encoded on a valid subset `V⊂X` and extended by the
identity on `X\V`. If `h(k)=1`, the resulting full permutation of `X` is odd
(one transposition inside `V`). By Theorem 3, for `m≥4` no circuit over
gates with idle wires can realize this full permutation.

A polynomial-size reversible circuit can nevertheless implement the desired
*logical action on `V`* by using ancilla wires and a compute–copy–uncompute
pattern:

1. reversibly compute `c(s) = [s]G=Q` (or `c(s)=[s]G=Q · h(s)`) into an
   ancilla bit `c` using many local gates;
2. apply `t ← t xor c` (CNOT on two wires, embedded with idle wires);
3. uncompute `c(s)` to restore the ancilla.

Every gate has at least one idle wire (for `m≥4` with fan-in ≤3, or for the
`(b+1)`-bit Toffoli controlled on all scalar bits embedded in `m=b+2` with
the ancilla idle), so the full permutation `F` of `X` is **even**. On the
clean-ancilla valid slice `a=0`, `F|_V = Pi_{Q,h}` is odd when `h(k)=1`. By
(1), the complement restriction `F|_{X\V}` must also be odd. Thus the valid
slice sign is not visible in the full sign; the unknown bit has moved into
the complement/ancilla slices.

### 3.3 Why a full-support gate does not give a free speedup

The factorization `F = g_t ∘ ⋯ ∘ g_1` of an odd full-cube permutation must
contain at least one odd gate, which by Theorem 3 must touch all `m` wires
(and be odd on that full support). For an `m`-bit generalized Toffoli, the
control pattern is a specific assignment of `m-1` bits. To use it to flip the
target exactly at scalar `k`, the control pattern must encode `k` (e.g.
`bit_j(s)=bit_j(k)` for all scalar bits `j`, plus ancilla conditions). If the
gate is instead controlled by the predicate `[s]G=Q`, then the circuit needs
that predicate as a primitive; computing it reversibly is the hard scalar
multiplication/equality computation, and its local implemention returns to
the even-circuit situation above. In both cases the required odd gate is a
global controlled operation whose control data already encodes the unknown
predicate/scalar.

A standard parity-counting remark makes the same point: for a Boolean
predicate `C` on `b` bits, the permutation `(s,t) ↦ (s, t xor C(s))` has sign
`(-1)^{#{s : C(s)=1}}`. Evaluating full-cube permutation signs for succinct
permutations is therefore a parity-counting problem in general; in the
proper-subset-gate model the full-cube sign is forced to `+1` and carries no
information at all.

---

## 4. Restricted-domain signs: exact structure and finite verification

### 4.1 Partition and ancilla-slice identities

For any permutation `F` of `X` preserving `V`:

`ε(F) = ε(F|_V) + ε(F|_{X\V}) (mod 2)`.

If `F` also preserves ancilla slices `X_a = {x : a(x)=a}` (e.g. `a∈{0,1}`),
then

`ε(F) = ε(F|_{X_0}) + ε(F|_{X_1}) (mod 2)`,

and `ε(F|_V)` is not determined by `ε(F)` alone: if `ε(F)=0`, then
`ε(F|_V)=ε(F|_{X\V})`. If `V ⊂ X_0` differs from the whole slice only by
fixed invalid codes, then `ε(F|_V)=ε(F|_{X_0})`, and the compensation can be
in `X_1` or in other complement parts. In a clean-ancilla circuit with one
ancilla bit, the two slice signs are equal; both are odd in the toy
(Section 4.2). For more ancilla bits, the product of all slice signs is
`+1`; the target slice sign equals the product of all other slice signs, so
a restricted-sign correction still involves the other slices.

If `F = f_L ∘ ⋯ ∘ f_1` and every `f_i` preserves `V`, then

`ε(F|_V) = Σ_i ε(f_i|_V) (mod 2)`.

If some `f_i` does not preserve `V`, its restriction to `V` is not a
permutation of `V`, and there is no restricted-sign product formula over the
factors. One may only compute the sign of the composite on `V` (or track
images/partial domains explicitly); that is a global property of the whole
composition, not a local gate sign.

### 4.2 Public compute–Toffoli–uncompute circuit

The toy builds, for `m=b+2` bits (scalar bits `0..b-1`, target bit `t=b`,
ancilla bit `a=b+1`), the circuit for `h(k)=1`:

- X on scalar bits where `k` has a `0`;
- `(b+1)`-bit Toffoli with all scalar controls `1` onto `a`;
- inverse X's;
- `CNOT(a → t)`;
- X's, Toffoli, inverse X's (uncompute `a`).

Every gate has support `≤ b+1 = m-1`, so every gate has full sign `+1` on
`{0,1}^m`. The valid set is `V = {s<n, t∈{0,1}, a=0}`; `a` is the top bit,
so slices `a=0` and `a=1` each have `2^{m-1}` states.

Verified results (`permutation_sign_output.txt`, Section 4):

| toy | `|X|` | `|V|` | `|comp|` | `#gates` (max) | max support | full sign | `V` sign | comp sign | `a=0` slice | `a=1` slice |
|---|---:|---:|---:|---:|---:|---|---|---|---|---|
| `n=3,b=2,m=4` | 16 | 6 | 10 | 11 | 3 | even | odd | odd | odd | odd |
| `n=5,b=3,m=5` | 32 | 10 | 22 | 15 | 4 | even | odd | odd | odd | odd |
| `n=7,b=3,m=5` | 32 | 14 | 18 | 15 | 4 | even | odd | odd | odd | odd |

All `k` in each toy give the same pattern (`full=0, V=1, comp=1, slice0=1,
slice1=1`); `F|_V = Pi` with 0 mismatches; every individual gate has full
sign `+1` (`gate_full_odd=0`). For each case only 3 gates preserve `V`
(namely the two Toffolis on the valid slice where they act as identity, and
the CNOT on `a=0`), and each has restricted sign `+1`; the other gates
(4–12 gates depending on `k`) leave `V` at intermediate steps. Hence the
product of restricted signs of the `V`-preserving gates is `+1` (even),
while the composite restricted sign on `V` is `-1` (odd). This is a direct
finite demonstration of non-multiplicativity when intermediate factors leave
the valid domain.

### 4.3 All Toffoli-type gates on the valid slice

For `m=4` there are `4·3^3=108` gates of the form “choose a target wire;
each other wire is absent, required 0, or required 1”; for `m=5` there are
`5·3^4=405`. The toy enumerates all of them, computes full sign, whether
each preserves `V`, and its restricted sign on `V` (cycle count over `V`).

Summary (`permutation_sign_output.txt`, Section 5):

| toy | total gates | full-odd gates (= support `m`) | lemma mismatches | gates preserving `V` | odd full & preserving | odd restricted | odd full & odd restricted | odd restricted & even full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n=3,b=2,m=4` | 108 | 32 | 0 | 60 | 22 | 20 | 7 | 13 |
| `n=5,b=3,m=5` | 405 | 80 | 0 | 243 | 60 | 56 | 15 | 41 |
| `n=7,b=3,m=5` | 405 | 80 | 0 | 255 | 60 | 64 | 25 | 39 |

Every gate with odd full sign has support `m` (Lemma 2 verified). There are
many `V`-preserving gates with even full sign and odd restricted sign
(13, 41, 39); these are the finite analogue of an embedded controlled
operation acting on the valid slice but replicated on the ancilla slice.
Their restricted signs are **cheaply computable**:

- target `t`, controls on scalar bits with partial pattern `(mask,val)`:
  restricted sign = parity of `#{s<n : (s&mask)=val}`, a digit-count in
  `O(b)`;
- target scalar bit `j` (possibly controlled on `t` and scalar bits): on each
  active `t`-slice the gate is an involution `s ↔ s xor 2^j`; restricted
  sign = parity of the number of transposition endpoints with bit `j=0`,
  also an `O(b)` digit count;
- target ancilla, or ancilla control requiring `a=1` when preserving `V`:
  trivial sign `+1` (identity on `V`).

The toy checks this formula against exhaustive restricted-sign enumeration
for every `V`-preserving gate: 60/60, 243/243, 255/255 matches, 0 mismatches.
So **lack of cheap local restricted signs is not the obstruction in this
factor class.**

The obstruction is constructibility/selection. Over `F_2`, the indicators
of partial scalar-pattern cylinders (patterns missing at least one of the
`b` scalar bits) span **all** functions on `[0,n)` whenever `n<2^b`: the
full cube has even-weight subspace dimension `2^b-1`, and at least one
invalid code (`2^b-n ≥ 1`) absorbs parity. The toy confirms rank `n` for
`n=3,5,7` (pattern counts 5, 19, 19; every singleton `e_k` is in the span).
More concretely, Section 6 constructs, **given `k`**, a compact
`V`-preserving factorization of `Pi`:

- choose the invalid scalar code `z=2^b-1 ≥ n`;
- take any Hamming path `k=x_0, x_1, …, x_d=z` in the `b`-cube (flipping one
  scalar bit at a time, `d=Hamming(k,z) ≤ b`);
- for each edge `(x_{i-1}, x_i)` differing in bit `j_i`, use the cylinder
  fixing all scalar bits except `j_i` to the common values: indicator
  `C_i(s)=1` iff `s` matches those `b-1` bits. This cylinder contains
  `x_{i-1}` and `x_i` among all `2^b` codes;
- implement `t ← t xor C_i(s)` for each edge (a Toffoli with target `t` and
  `b-1` scalar controls; support `b=m-2`, idle wires = one scalar bit and
  the ancilla, so full sign is even);
- on `[0,n)`, `⊕_i C_i(s) = [s=x_0] = [s=k]` because the path telescopes and
  `z` is not a valid scalar. Each `C_i` is `V`-preserving, and its restricted
  sign is the digit-count parity of its valid matches in `O(b)`.

Toy results (Section 6): all `k` in `n=3,5,7` match `Pi` on `V` with 0
mismatches; max gate counts are 2 (`n=3`), 3 (`n=5`), 3 (`n=7`), all `≤b`;
product of restricted signs is odd; and the set of scalars with odd cylinder
count is exactly `{k}`.

**Why this is not a speedup.** The pattern list of the decomposition is a
function of `k`; its odd-count scalar is exactly `k`, so the factor list
determines `k`. A public algorithm that constructed this factorization from
`(E,G,Q,h)` alone would already recover `k` (for all `Q`) or solve the
predicate. Finding the list by scanning candidate scalars costs `Ω(n)`, the
enumeration of the valid domain. Equivalently, the full-pattern single gate
that isolates `k` has controls `bit_j = bit_j(k)` (and optionally `a=0`);
the toy enumerates those oracle gates per `k` (e.g. for `n=3,k=0`, two gates:
support 3 with controls `bit0=0,bit1=0`, full-odd=0; and support 4 with an
additional `bit3=0`, full-odd=1). The `k`-dependent control pattern is the
hidden controlled operation warned against in the Priority 8 stopping rule.

### 4.4 The finite toys in brief

All checks in `permutation_sign_output.txt` end with
`ALL SECTIONS: total assertion/result mismatches = 0`; runtime is about
`0.036–0.045 s`.

- **Section 1.** Prime-order cyclic toys `Z/n` for `n=3,5,7,11,13`, encoded
  in `m=3,4,4,5,5` bits; 184 sampled `(k,h)` checks, 0 mismatches; exhaustive
  all `2^n` predicates for `n=3,5,7` (1080 `(h,k)` pairs), 0 mismatches;
  actual elliptic curve `E/F_5: y^2=x^3+2x+1`, `#E(F_5)=7` prime, generator
  `G=(0,1)`, 7 multiples distinct, 14 checks (h=1 and h=bit0), 0 mismatches.
  For the identity extension outside the encoded domain, valid sign =
  `(-1)^{h(k)}`, complement sign `+1`, full sign = valid sign.
- **Section 2.** Planted odd transposition on a valid ancilla slice
  (`V={a=0}`, `m=4,5`): `F = g × id_a` has full sign even, `V` odd,
  complement odd. The controlled version `g` on `a=0` and identity on `a=1`
  has full sign odd, `V` odd, complement even; it touches all bits.
- **Section 3.** Microgate tables for `m=3,4,5`: for a canonical `w`-bit
  Toffoli embedded in `m` bits, full sign is odd iff `w=m`. Examples:
  `m=3,w=3`: moved 2, 2-cycles 1, odd; `m=4,w=3`: moved 4, 2-cycles 2,
  even; `m=5,w=3`: moved 8, 2-cycles 4, even; `m=4,w=4`: moved 2,
  2-cycles 1, odd; `m=5,w=5`: moved 2, 2-cycles 1, odd. Products of length
  `≤3` from `{NOT(0),CNOT(0,1),Toffoli(3)}`: 40 products, 18 odd for `m=3`,
  and 0 odd for `m=4` and `m=5`. Sign multiplicativity over 225 pairs per
  `m`: 0 mismatches.
- **Section 4.** Compute–Toffoli–uncompute circuit as in §4.2: full sign
  even, valid sign odd, complement sign odd, both ancilla slices odd,
  0 mismatches against `Pi`; 3 gates preserve `V` each with sign `+1`, the
  rest leak out of `V`.
- **Section 5.** Full enumeration of 108/405 Toffoli-type gates and the
  `O(b)` restricted-sign formulas; §4.3 table.
- **Section 6.** Compact `V`-preserving edge-cylinder factorization given
  `k`: ≤ `b` gates, all signs cheap, pattern list determines `k`.

---

## 5. Rigorous theorem and remaining open question

### 5.1 Theorem (established)

**Theorem 4 (full-cube obstruction for local reversible gates).**
Let `m≥1`, `X={0,1}^m`. A gate `g` on `m` wires is called *local* if it has
at least one idle wire, i.e. `g = g_S × id_{S^c}` for some `S ⊊ {1,…,m}`.
Then:

1. Every local gate is an even permutation of `X`.
2. Every circuit `F = g_t ∘ ⋯ ∘ g_1` of local gates is an even permutation
   of `X`.
3. If `F` preserves `V⊂X`, then `ε(F|_V) = ε(F|_{X\V})`.
4. In particular, if `m≥4`, every circuit over `{NOT, CNOT, 3-bit Toffoli}`
   is even; if `m≥k+1`, every circuit over gates touching at most `k` wires
   is even. A 3-bit Toffoli is odd on `m=3` bits but even when embedded in
   any `m≥4` bits.

**Proof.** Lemma 2 and multiplicativity of sign, as in §3.1. ∎

**Corollary 5 (hidden global operation).** If a circuit over local gates
implements a permutation `F` with `F|_V = Pi_{Q,h}` on a valid subset `V`
and `h(k)=1`, then `F|_{X\V}` is odd as well. The sign on `V` is paid for
by the complement; it cannot be read off from gate signs (all `+1`) or from
the full sign (always `+1`). Any factorization of an odd permutation of the
*whole* cube must contain at least one non-local (full-support) odd gate; an
`m`-bit controlled-NOT/generalized Toffoli with control pattern specifying
`k` (or the predicate `[s]G=Q`) is such a gate and is a global controlled
operation, not a compact local factor.

### 5.2 Open question (precise)

For the prime-order group setting of §2, let `b=⌈log_2 n⌉` and let
`V_b = {s<n, t∈{0,1}, a=0} ⊂ {0,1}^{b+2}` (or any injective encoding with
`O(1)` ancillas and a publicly specified valid set of size `2n`).
Does there exist a sequence of reversible permutations `F_b` of
`X_b={0,1}^{m_b}` (`m_b=b+O(1)`), a factorization
`F_b = f_L ∘ ⋯ ∘ f_1`, and algorithms that, given public
`(E,G,Q,h)` (and **not** `k`), satisfy all of:

1. `F_b` agrees with `Pi_{Q,h}` on `V_b` (or `F_b` preserves `V_b` and
   `F_b|_{V_b} = Pi_{Q,h}`);
2. the factorization and all needed signs/restricted signs are computed in
   costs `C_fact, C_i, C_domain` satisfying
   `T = b (C_fact + Σ_i C_i + C_domain) + O(1) ≤ n^{1/3+o(1)}`;
3. none of the factors is a hidden global controlled operation whose control
   pattern encodes `k` or whose construction already evaluates
   `[s]G=Q` pointwise; equivalently, the methods do not enumerate `V_b` or
   solve the discrete logarithm as a subroutine?

Equivalently, the missing object is one of:

- **(A)** a compact factorization into factors preserving `V_b` whose
  restricted signs are cheap, and whose construction from `(E,G,Q,h)` does
  not determine `k` (Section 6 shows such factorizations exist when `k` is
  given, but their pattern list determines `k`);
- **(B)** an `o(n)`-cost (ideally `poly(b)`, or total-budget
  `n^{1/3+o(1)}`) algorithm for the restricted sign
  `ε(F_b|_{V_b})` of the public compute–uncompute circuit, without
  enumerating `V_b` (for `h_j(s)=bit_j(s)`, this would yield the bits of
  `k`, so a `poly(b)` algorithm would in particular give polynomial-time
  ECDLP);
- **(C)** a restricted-domain sign formula for succinct reversible circuits
  that avoids both the full-cube evenness wall and the complement
  compensation, within the same total budget.

The finite toys establish that the natural public factorization is even
globally and that its restricted sign is not a product of its local factor
signs; they also show that cheap-sign `V`-preserving factors exist but carry
`k`-oracle data. They do **not** prove that no clever restricted-sign
algorithm exists; that is the open question.

### 5.3 Full cost accounting

For `b` scalar predicates (for example the `b` bit predicates `h_j`):

`T = b ( C_fact + Σ_{i=1}^L C_i + C_domain ) + O(1)`.

- `C_fact` includes constructing `f_1,…,f_L` from public `(E,G,Q,h)`; if it
  needs `k`, a scan over scalars, or a DLP subroutine, it is already
  disqualified.
- `C_i` is the cost of the *relevant* sign for factor `i`: a full-register
  sign if factor signs are multiplied globally, or the restricted sign on
  its invariant domain if factors preserve `V`/slices. Restricted-sign cost
  must be included; it cannot be hidden in `O(1)`.
- `C_domain` includes valid/complement/ancilla-slice corrections needed to
  pass from full signs to `ε(F_b|_{V_b})` (equation (1)). If this requires
  enumerating `V_b` or computing a complement sign of size `Θ(n)`, then
  `C_domain = Ω(n)`.
- The final candidate check `[k]G=Q` is `O(b^3)` field operations (or
  `O(log n)` group operations) and is the `+O(1)` term.

Consequences for the target `T ≤ n^{1/3+o(1)}`:

- `C_domain = Θ(n)` (enumerating the valid domain) gives
  `T = Θ(bn) = n^{1+o(1)}`, far above target.
- Even a single factor restricted-sign evaluation of cost `n^{1/3}` per bit
  gives `T ~ b n^{1/3}`; this is still `n^{1/3+o(1)}` as a bound, but no
  such evaluation method is known, and the target requires the total
  bracket to be within `n^{1/3+o(1)}/b` after all constants/log factors.
- The toy's local `O(b)` sign formulas for `V`-preserving Toffoli gates
  would be cheap enough, but the construction `C_fact` of the `k`-selecting
  patterns requires oracle `k`-data; a public construction from `Q` is the
  inverse problem.

### 5.4 Stopping rule (Priority 8) and outcome

Stop if the factorization requires:

1. a global controlled operation whose sign already encodes the unknown
   predicate;
2. enumeration of the valid domain;
3. a restricted-sign correction equivalent to the original inverse problem.

**Outcome:** all three triggers are realized by the natural constructions:

- The only full-cube odd factors are full-support gates; the `k`-selecting
  full-pattern Toffoli and the oracle gate `t ← t xor [s]G=Q` are global
  controlled operations (trigger 1).
- Evaluating the valid-domain sign of the public compute–uncompute circuit by
  cycle decomposition costs `Θ(|V|)=Θ(n)` evaluations (trigger 2).
- Because the public circuit has even full sign, `ε(F|_V) = ε(F|_{X\V})`;
  computing the complement/ancilla correction recovers the same unknown
  sign and is equivalent to the original problem (trigger 3).
- Section 6's compact, cheap-sign `V`-preserving factorization exists only
  with oracle access to `k`; its pattern list determines `k`.

Accordingly this direction is stopped with a clean, exact obstruction and no
asymptotic claim.

---

## 6. Caveats and scope

- **Finite toys only.** `m=3,4,5`; prime-order cyclic toys `n=3,5,7,11,13`;
  actual elliptic curve only `E/F_5` order 7. No cryptographic-scale or
  asymptotic verification is claimed.
- **The theorem is about full-register permutation sign of circuits with
  idle-wire gates.** It does not say restricted-domain signs are universally
  hard, nor that no non-local factorization exists. Indeed, for
  `V`-preserving Toffoli gates the restricted sign is cheap, and given `k`
  an `O(b)`-gate factorization exists (Section 6). The obstruction is the
  public construction / hidden controlled operation / complement
  compensation, not a blanket impossibility of compact local sign formulas.
- **`m=3` and full-support gates.** A 3-bit Toffoli on exactly 3 wires is
  odd; an `m`-bit generalized Toffoli on all `m` wires is odd. These are
  explicitly accounted for; the evenness statement requires every gate to
  have at least one idle wire. "Touching all wires" is necessary but not
  sufficient for oddness.
- **No complexity-theoretic lower bound proved for restricted-sign
  algorithms.** The reduction "restricted sign for `h_j = bit_j` gives the
  bits of `k`" is direct and conditional only in the sense that a
  polynomial-time restricted-sign algorithm would yield polynomial-time
  ECDLP; no claim is made about all conceivable algorithms or primitives.
- **No `O(n^(1/3))` algorithm, no ECDLP breakthrough, no
  cryptographic-scale estimate.** The main positive output is the exact
  full-cube even-circuit theorem plus the finite verification of sign
  migration, cheap local signs, and `k`-encoding factor lists.

## Audit note (`PERMUTATION_SIGN_AUDIT.md`, PASS with minor corrections)

Obstruction theorem and negative/stopping verdict stand; independent recomputation
matched all identity/even-circuit/sign-migration/gate-count/factorization claims
(script rerun0.0424s vs stored0.0380s, line-for-line after timing). Corrections:
1. §3.2 factual slip: (b+1)-bit compute Toffoli targets ancilla a; idle wire is
   t (bit b), not ancilla; evenness unchanged.
2. "All V-preserving gates" means only enumerated Toffoli-type gates on
   V={s<n,t in{0,1},a=0}, not arbitrary V-preserving permutations; O(b) is
   digit-DP/word-op cost (~O(b^2) strict bit ops).
3. §4 circuit h=1 restricted sign always odd gives no k info; ECDLP needs
   h_j-parameterized Pi_{Q,h_j} circuits, not explicitly toy-tested; wording fix.
4. Theorem forces an odd full-support factor, not that every full-support odd
   gate is "hidden global controlled operation" or rules out clever restricted-
   sign/full-support methods; "equivalently" informal; summary item3 needs
   "provided F preserves V".
5. Cost final check O(b^3) field ops/O(b) group ops; C_domain=Omega(n) evals;
   n=2/b=1 breaks n<2^b preconditions (toys odd primes>=3); output UTF-16LE;
   diagnostic label "scalars whose t flips" mislabels scalar-target gates
   (unused in MD claims). Stopping rule is research decision not formal LB.
