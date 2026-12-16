# ECDLP research notes

This repository is a curated public snapshot of a working research notebook on elliptic-curve discrete-logarithm algorithms and related mathematical ideas, with substantial focus on Kaiyi Zhang's December 2026 L[1/2] preprint and its component arguments. It contains candidate constructions, adversarial audits, small deterministic verification scripts and their saved outputs, and many negative or stopped investigations. It is **not a paper**, has not been peer-reviewed, and makes **no claim of a practical ECDLP attack or a new proved leading-constant improvement**.

**Zhang's repository:** [github.com/kzoacn/math](https://github.com/kzoacn/math)  
**Preprint:** [Elliptic Curve Discrete Logarithms in L[1/2] Time](https://github.com/kzoacn/math/tree/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026)  
**Focused CM-family follow-up repo:** [ecdlp-cm-lhalf-improvements](https://github.com/panuhorsmalahti/ecdlp-cm-lhalf-improvements)

## What is in this repository

The files preserve the working notebook's flat naming convention so that notes, scripts, and outputs can be read together:

- `*_OPTION.md` - candidate mechanisms, derivations, experiments, cost ledgers, and stopping criteria.
- `*_AUDIT.md` - independent adversarial audits and correction reports for selected notes/scripts.
- `*_toy.py` and `*_output.txt` - small deterministic Python experiments and saved outputs (standard library only).
- `PAPER_*` and `*_IDEAS.md` - literature analyses and follow-up research directions.
- Other `*.md` files - implementation notes, verification notes, surveys, and correction records.

The work is exploratory. Many files record refuted hypotheses, negative results, obstruction proofs, or stopped directions; they are retained as part of the audit trail and to avoid repeating dead ends. Several investigations are conditional on components of Zhang's unreviewed preprint or on separately audited follow-up arguments, and finite toy checks do not establish asymptotic or deployed-size claims. Some notes reference an internal chronological research log that is not included in this public snapshot.

## Scope, formatting, and limitations

- This is a **special-family / research-notebook** collection. No generic-curve, practical-key-recovery, or practical `O(n^(1/3+o(1)))` ECDLP algorithm is claimed.
- There is no Lean formalization here. Verification consists of exact finite-field algebra and deterministic small-instance code where explicitly stated; runtime lines in saved outputs vary between runs.
- Local machine and temporary extraction paths appearing in some notes/outputs have been normalized for publication.
- Internal coordination/task logs, local agent state, third-party upstream mirrors and downloaded reference PDFs/HTML, the nested checkout of the focused CM repository, caches, and repository patch files are intentionally omitted.

## Running the checks

Scripts use only the Python standard library and are deterministic apart from reported wall-clock/runtime lines. A typical run is:

```text
python <script_name>_toy.py
```

Read the corresponding `*_OPTION.md`, `*_AUDIT.md`, and saved `*_output.txt` before interpreting a script's assertions.

## Provenance and status

This research notebook was prepared in an AI-assisted research workflow with separate independent audits of selected subclaims. It is offered for transparency and independent scrutiny. Corrections, counterexamples, and reproducibility reports are welcome. Nothing here should be cited as an established theorem without reading the specific hypotheses, open proof obligations, and independent audits.

## License

MIT; see `LICENSE`.
