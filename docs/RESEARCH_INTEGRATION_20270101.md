# Research integration, 2027-01-01

This research branch incorporates the previous draft PR #4 head
`be71b4aa8bf7ce28b37dc639ddaad5cddd96e27e` and the current stage head
`1c62a1ada906ec583e41156147e1c7624a25fadb` (R14). The merge retains both
histories, stage's numerical quantum-control research and the draft's
R28/R29 generic affine-ledger verification. No stage publication is implied.

## Independent verification gates

- Retain the Python 3.10/3.11/3.12 metrology matrix in addition to the unified,
  receipt and spectral jobs; retain R12/R13/R14 generic model tests.
- Include the omitted R10/R11 bounded quantum model tests (package and
  standalone test imports are supported).
- Run the R6 exact resource ledger in every metrology matrix job. The audit
  checks rational finite/tail decompositions, same-circuit and same-graph
  identity consistency for the d41 comparison, exact derived risk ratios,
  separate X/Z readout bases, and target/admission flags. Seventeen mutated
  records are rejected, including a change to the finite/tail split that
  preserves the overall bound. Hash syntax/internal consistency is checked;
  the source proof inputs themselves are not present in this repository and
  are not independently certified by this arithmetic checker.

## Local verification on the merged working tree

Python 3.12.16; NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, pytest 9.2.0.

- `OPENBLAS_NUM_THREADS=1 python verify_metrology.py`: **107/107** passed,
  zero failed/skipped.
- Focused five R10–R14 quantum-model test modules: **7/7** passed.
- `python research/nexus-qec/check.py`: original ledger accepted, all **17**
  adversarial controls rejected.
- `python -m metrology.benchmark_certificate_convergence --out <new-file>`:
  all **264** fixed-seed synthetic cases exactly reproduced the frozen
  per-case deterministic receipt and cohort totals (exclude timings only).
  Work proxy 3,991→1,927 replay products; certificate payload 13,897→3,228
  bytes. Search overhead, bounded-neighborhood scope and synthetic data
  prevent wall-time, global minimality or physical-performance claims.

The full hosted matrix must rerun on this new integrated head before a
stage merge. This is a research-only reproducibility and accounting update.
No physical hardware runs, force/gravity performance, device control,
active logical fault tolerance, or general fault-tolerant computation is
established. In particular distance 51 is a width/rounds tradeoff rather
than an unconditional resource-preserving improvement. R13 documents
worst-case model tradeoffs; there is no universal accuracy claim.
