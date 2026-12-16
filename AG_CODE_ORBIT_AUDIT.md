# Adversarial audit: AG-code / list-recovery x-orbit study

Audited files: `AG_CODE_ORBIT_OPTION.md`, `ag_code_orbit_toy.py`,
`ag_code_orbit_output.txt`, and `RESEARCH_LOG.md` Sec. 244 (lines 6318-6328).
Only this audit file was created; no existing file was modified.

Method: line-by-line formalization and inequality check; independent fixture
recomputation; full script run directly and from a temporary copy; comparison
of normalized output. Direct run `43.424 s`, temp-copy run `42.902 s` (both
exit 0; machine-speed difference from saved `65.721 s`/`55.556 s`). Both runs
produced 240 lines; after replacing the runtime line all 239 non-runtime lines
were identical to the saved output. Fixture assertions and an independent
point-count/order check pass. Low-agreement rational and recurrence counts,
AG histograms, planted controls, and BW/GS outputs reproduce.

## Bottom line

**The negative/stopped verdict stands within the tested scope.** The exhaustive
counts, recurrence zero bound, trivial `C_2` self-evaluation codeword, planted
controls, tiny GS list, diagnostic-only accounting, and absence of any
`O(n^(1/3))`/ECDLP claim are correct. The following corrections and overclaims
should be fixed; none changes the stop decision.

## Verified items

- **Fixtures/formalization.** `E17_11`, `T101`, `T211` have the stated primes,
  nonsingular curves, `#E(F_p)=n`, prime-order generator, affine nonzero orbit,
  and x-pairing. Residue multiplicity tables, duplicated residues
  (`1..5`, `1..15`), equal-x duplicated residues (`3`, `8`), and arbitrary
  `k mod p` function maxima (`10/10`, `102/106`, `212/226`) are correct.
- **Polynomial/rational models.** Families `p^D` and `p^3` (with poles excluded)
  are counted correctly. The pairwise bounds `lambda=min(N,mult_max*(D-1))`
  and `lambda=min(N,2*mult_max)` are valid. All reported `A_max`, histograms,
  planted polynomial/rational recoveries, and low-agreement list sizes match
  the output. Rational oracle is cross-checked against brute force on
  `E17_11` and duplicate-residue synthetic words.
- **Thresholds used by the tables.** The code's polynomial/rational
  `t_uni = N - floor((N-lambda-1)/2) = floor((N+lambda)/2)+1` and
  `t_J = floor(sqrt(lambda*N))+1` are correct. Reported T101/T211 values
  (`t_J=15..31`, `t_uni=55..116` for nonconstant models) are correct.
- **Recurrences.** The pole-divisor proof gives the stated `2(d+1)` zero
  bound (with minor wording fix below). Exhaustive order-1/2 counts, saturation
  on T101/T211, and prefix BM values `27,53,57,113` reproduce; the BM lower
  bound table is arithmetically correct.
- **AG self-evaluation code.** `x in L(2O)`, `ev(x)=f`, `dim L(mO)=m`, and
  nonzero `F in L(mO)` has at most `m` zeros (`m=2,3`), so agreement of any
  `F!=x` is at most `2`/`3`. The closed form for `m=2`, the tiny exhaustive
  `m=3` histogram, zero-sum triple formula
  `(n-1)(n-5)/6` (`1802`, `8362` triples; `180,200`, `1,756,020` exact
  agreement-3 functions), and AG planted 3-point interpolation all verify.
- **BW/GS and controls.** Planted polynomial/rational/BW/GS recoveries match.
  Tiny GS at `t=6` returns `[(7,7,4),(13,15,11)]`, agreeing with the exact
  degree-`<3` histogram count `2` at agreement 6. Big distinct-residue BW
  controls recover planted quadratics and are inconsistent on the actual
  orbit words.
- **Diagnostic-only and scope.** All full-word label scans are explicitly
  labelled diagnostic/exhaustive and charged as `O(n)` preprocessing in Sec. 3.
  No hidden full-orbit table is used to claim an attack, and no
  `O(n^(1/3))` or ECDLP claim appears. Random permutation controls and the
  tiny GS coincidence are appropriately excluded from any algorithmic claim.

## Errors and corrections

1. **AG `m=2` unique-decoding threshold is off by one (substantive numeric
   bug).** Output lines 143/149/155 and note line 319 report `t_uni=6/54/114`
   for `E17_11/T101/T211` using `ceil((N+2)/2)`. The correct threshold is the
   smallest integer with `t > (N+lambda)/2`, i.e.
   `floor((N+lambda)/2)+1`: **`7/55/115`**. The same error is in script line
   960 (`math.ceil((N+2)/2)`). The `m=3` values `7/55/115` happen to be correct
   because `N+3` is odd. (The general clean-RS formula `ceil((N+D)/2)` is
   correct because `lambda=D-1` supplies the `+1` parity.)

2. **AG `list@2`/`list@3` omit the exact word and are not tail counts as
   defined.** With `L(t)=#{c in C: agreement>=t}`, including `F=x` gives:
   `m=2`: `L(>=2)=81, 5301, 23731`; `m=3`: `L(>=3)=161, 180201, 1756021`.
   The reported `80/5300/23730` and `160/180200/1756020` are exact agreement
   counts (or `F!=x` restricted counts). The exact-agreement-3 formula is
   correct, but output labels `list@2`/`list@3` and the summary should say
   "exact agreement" or "among `F!=x`" to avoid contradicting the definition
   of `L(t)`.

3. **Johnson-bound asymptotic and dimension examples are wrong.**
   - Note line 168 writes `L(t) <= N(t-lambda)/(t^2-lambda N) = O(1/tau^2)`.
     Substituting `t=tau*N` gives
     `(tau-lambda/N)/(tau^2-lambda/N)`, which for `lambda=0` is `1/tau`
     (as the parenthetical itself states), and for fixed `lambda` and large
     `t` is `O(1/tau)`, not `O(1/tau^2)`. The bound formula itself is right.
   - Note lines 180-183 use `D/N <= tau^2` instead of
     `(D-1)/N < tau^2` and ignore integer rounding. At `N=106`: for
     `tau=.05`, `D=1` still works trivially (their `D<1` is too strict);
     for `tau=.1`, `D=2` works (`t=11`, `121>106`); for `tau=.5`, `D=27`
     works (`53^2=2809 > 26*106=2756`; `D=28` fails). The qualitative
     obstruction (dimension must be an `Theta(tau^2 N)` fraction) is
     unchanged.

4. **`C_m` dimension and "secret scalar" wording.** `C_m` has dimension
   `m`, not 2; `ev(x)` lies in the 2-dimensional subcode `C_2` (or the
   `L(2O)` subcode) contained in every `C_m` for `m>=2`. Also, evaluating
   `x` at `P_k=[k]G` does **not** require a secret scalar: from public `k,G`,
   each point is public scalar multiplication (`O(log n)` per point, or
   `O(n)` sequentially for the whole orbit). The valid degeneracy point is
   that the code returns the coordinate function, not the index `k`, and
   full-orbit preprocessing is `O(n)` diagnostic, not an attack.

5. **BW `e=4` "nondivisible" failure is partly an implementation artifact.**
   At `N=10,k=2,e=4`, the BW system is consistent (rank 10, nullity 1):
   `Q=P*(z)E(z)` with `E(z)=prod_{r=1}^4 (z-r)` and `Q=P*E` satisfies all
   ten equations. The script fixes the sole free variable to 0, producing a
   non-divisible `Q/E`, and reports `nondivisible`. Thus `e=4` is indeed
   outside the unique-decoding radius (`2e=d_min=8`), but the reported
   failure does not prove nonexistence and is weaker than implied as a
   BW-vs-GS separation; the GS recovery of `P*` remains correct.

6. **List-explosion wording overclaims at the observed radius.** On T101/T211
   the observed maxima (`7..10` agreements, `tau≈0.031..0.0943`) have small
   lists (`2..15` for nonconstant polynomial/rational models). The huge lists
   (`90,908`, `874,798`, `92,303`, `881,600`, etc.) occur at threshold `t=3`
   (`tau≈0.028` on T101 and `0.013` on T211), below the observed maxima.
   Therefore abstract lines 46-50 ("lowering the agreement radius to the
   observed ~0.03..0.09 makes lists explode") and Sec. 3 lines 426-430
   ("list decoding at the actual ~0.03..0.09 agreement would require
   outputting huge lists") are inaccurate. Correct statement: the observed
   maxima are statistically null-scale and below decoding thresholds; at the
   lower fixed threshold `t=3` lists already explode. Also `0.094` should be
   `0.0944` (`10/106=0.09434`), and the "small (2..15)" list-at-max claim omits
   the constant `D=1` rows (`53`, `113`).

7. **Cost-accounting sentence is wrong.** Note lines 397-398 say the needed
   `D=O(tau^2 N)` implies "`C_model` is linear-to-quadratic in `N`". For
   fixed `tau`, `D=Theta(N)`; exhaustive enumeration `p^D` is exponential in
   `N`, and dense fitting `O(N D^2)` is `O(N^3)`. Only the model dimension
   (or a specially structured learner) is linear in `N`, not the stated
   generic `C_model` cost.

8. **Statistical controls are weaker than the prose suggests.** Trial counts
   are very small for expensive rows: T211 rational `1`, T211 poly `D=3` `3`,
   T101 rational `5`, T211 recurrence `d=2` `2`, T101 recurrence `d=2` `5`.
   The reported permutation `p_emp` values are therefore coarse (with one
   trial `p_emp` is only `0.5` or `1.0`), and shuffling destroys the x-pairing
   and cyclic index structure, so this is a sanity/randomization diagnostic,
   not a calibrated proof of equivalence. The tiny `p_emp=0.048` (recurrence
   `d=3` on E17) and `0.095` (poly `D=3` on E17) occur among many tests and
   are already fairly qualified; state the low power explicitly. Also the
   AG original-word sampler does not exclude `F=x` despite comment/output
   saying so; the fixed seed simply did not hit it.

9. **Minor scope/wording issues.**
   - Recurrence proof should say poles occur at `iG` only for coefficients
     `c_i!=0` (at most `d+1` poles), not at all `0..d` simultaneously; the
     `2(d+1)` bound is unaffected.
   - The Abel sharpening needs the prime `n>L` (and `d<L<n`) hypothesis; all
     tested prefixes satisfy it, but the note omits the hypothesis.
   - Auxiliary AG-code dimension `>=m-g+1` needs distinct evaluation points
     disjoint from the support of the divisor and `N>m` for injectivity. The
     claim that no other low-genus `F_p`-rational index map is "available" is
     a heuristic, not a theorem; keep it under scope caveats.
   - `RESEARCH_LOG.md` Sec. 244 overgeneralizes across fixtures: E17 `D=3`
     polynomial agreement `6/10` is *above* `t_J=5` (GS returns a 2-list), and
     recurrence saturation holds on T101/T211 for `d=1,2`, not all three
     fixtures; "dim2" should be "lies in the dim-2 `L(2O)` subcode". Qualify
     those clauses as T101/T211 (or "large fixtures").
   - Fixed-lag sparse/non-consecutive linear recurrences are listed as open
     here, although prior `SPARSE_RECURRENCE_BOUND_OPTION.md` covers their
     `2|J|` zero bound; clarify whether "open" means only this toy's tests.

## Verdict

**Pass with corrections; negative/stopped verdict stands.** For the tested
families on the three fixtures, the x-orbit word has no nondegenerate
low-complexity index-domain model beyond random/interpolation/divisor bounds:
T101/T211 polynomial, rational, and recurrence maxima are small and
statistically null-scale; only the trivial self-evaluation codeword `x` has
high agreement; planted controls and tiny GS confirm the machinery. The
off-by-one threshold/list-label bugs and wording/cost overclaims should be
corrected, but they do not affect the exhaustive counts or the stop decision.
