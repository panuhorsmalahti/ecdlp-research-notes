# S5 (m=4) Semaev symmetrization check on T101

Code: `s5_symmetrized_toy.py` · output: `s5_symmetrized_output.txt`

This closes the previously noted gap in the old symmetrized Semaev toy:
`m=4` (`S_5`, summation polynomial for four summands) was not assembled or
symmetrized there.  Here we assemble

```
S5(x1,x2,x3,x4,T)
  = Res_V( Res_U(S3(x1,x2,U), S3(x3,V,U)), S3(x4,T,V) )
```

at fixed reachable targets on T101 (`E:y²=x³+59x+6`, `p=101`, `n=107`,
`G=(78,4)`), symmetrize in `e1..e4`, and check exact witness/remainder
consistency.

## Measured results (three reachable targets, B=5 factor base)

| trial | factor base S | T | witness x's | direct S5 terms | direct total deg | sym terms | sym total deg | rem_zero | checks |
|---:|---|---:|---|---:|---:|---:|---:|:--:|:--:|
| 1 | [85,73,81,94,40] | 65 | [94,81,85,40] | 6477 | 32 | 490 | 8 | yes | all zero |
| 2 | [28,23,20,55,51] | 32 | [20,51,23,55] | 6513 | 32 | 491 | 8 | yes | all zero |
| 3 | [99,44,73,39,84] | 6 | [44,84,99,39] | 6472 | 32 | 487 | 8 | yes | all zero |

For each trial:

- direct `S5(witness)=0`;
- symmetrized `S5~(e(witness))=0`;
- all four remainder coefficients `[L_S(Z) mod g(Z)]` vanish at `e(witness)`;
- SymPy formal symmetric reduction returns zero remainder (`rem_zero=True`),
  confirming S5 is symmetric in `x1..x4` and the e-expression is exact.

Theorem/identity: `S_{m+1}` is symmetric in its m summand variables; for
`m=4`, `S_5` is symmetric in `x1..x4`; its ordinary total degree 32 in x's
becomes ordinary e-degree 8 in elementary symmetric variables (weighted
degree 32, since e_i has weight i).

## Accounting / scope

- Exact symbolic computation on one fixed target per trial; direct S5 has
  ~6,500 terms at fixed T.  The old ~5,193 symbolic (~5,157 mod 101) figure
  was not an S5 support count: audit traced it to the support of
  S4(x1..x4)^2 from the old tropical-toy resultant-variable bug (calling
  resultant on a term with no U), not to target/cancellation variation.
- **Runtime note:** the three fixed-target symbolic resultants were slow
  (`~615–698 s` build each in this script, though a small `T=40` ad hoc check
  built in ~0.5 s; symbolic resultant runtime is strongly target/coefficient
  sensitive).  Symmetrization took ~3.7–9.2 s.  No production-scale compute
  claim.
- This is an exact algebra/representation correctness check only.  It provides
  no solver, no cheap rejection, no asymptotic improvement, and no prime-field
  `O(n^(1/3))` claim.  It only closes the m=4 S5 symmetrization gap and
  confirms the old m=2/3 pattern (support shrinks strongly in e variables but
  remains dense/representation-bound).


## Audit note (`S5_SYMMETRIZATION_AUDIT.md`)

Core S5 construction, SymPy mapping, witnesses/remainders, count plausibility,
and scope check out. Verified quickly: deterministic trials/witnesses/e-values
match output; witnesses on curve/reachable; S4 symmetric (rem=0, 439 terms);
mapping ascending s_i->e_i correct; four remainder dicts vanish; numeric
S5(witness)=0 all 3 trials; fixed-T S5 symmetric for all 24 permutations on 3
integer samples; counts fit [0,8]^4/degree<=8 bounds. Full ~600s builds and
rem_zero not rerun (theory/output consistent only).
Corrections: old 5193/5157 support belongs to S4(x1..x4)^2 from old tropical
resultant-variable bug, not S5 target variation; T=40 ~0.5s unreproducible
(S4 alone 0.7-0.9s, T-independent); ordinary e-degree 8, weighted degree 32
(not ordinary deg8 with weighted8).
