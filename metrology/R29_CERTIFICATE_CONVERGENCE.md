# R29: bounded generic exact certificate convergence

Scope: mathematical validation of synthetic generic affine ledgers and
existing rational inconsistency proofs. No instrument or physical design,
actuator, or gravity-performance calculation is included. No measurement
record, hard interval, model coverage note, or decision is modified.

## Algorithm

The R28 baseline ledger API emits exact Farkas certificates over its original
inequalities. For a proof w >= 0, A^T w = 0 and b^T w < 0, evaluate the
lexicographic cost (coefficient and RHS multiplication count during replay,
nonzero weight count, canonical JSON payload bytes). All arithmetic is rational.
The candidate neighbourhood contains (1) single-equality box contradictions,
(2) signed pair combinations cancelling a shared coordinate, (3) positive
normalization by any current nonzero weight, and (4) both finite endpoints from
the first exact augmented-row dependence on the active support, if one exists.
For the last transformation, the augmented row includes the RHS, so the exact
contradiction margin is preserved by adding any feasible multiple of the
dependency. The new proof must also pass the original Farkas checker and a
separate direct coordinate-sum checker before strict cost acceptance.

The loop re-feeds the lowest-cost accepted candidate. It ends on no strict
improvement in this finite neighbourhood, or a hard search cap (32 rounds,
4,096 distinct pair cancellations, 100,000 sparse elimination operations).
A capped search is never marked a certified plateau. A plateau is **not**
proof that no cheaper certificate exists in another family. Consistent
witnesses are unchanged; unresolved or unverified inputs remain untouched.
The entire output is replayed against the full original ledger.

## Results (fixed seed 883007)

| cohort | records | infeasible | improved | replay products before/after | proof bytes before/after |
|---|---:|---:|---:|---:|---:|
| fresh general 2D determinant oracle | 120 | 58 | 37 | 516 / 499 | 1,650 / 1,531 |
| directed dense-to-sparse stress | 96 | 64 | 64 | 3,331 / 1,284 | 11,751 / 1,201 |
| sparse 16–256 variable witness/pair oracle | 48 | 24 | 0 | 144 / 144 | 496 / 496 |
| total | 264 | 146 | 101 | 3,991 / 1,927 | 13,897 / 3,228 |

All 264 baseline and optimized decisions matched the applicable independent
exact determinant, planted witness, boundary or explicit contradiction oracle.
All 264 full ledger replays succeeded for the optimized outputs. Empty-proof
forgery controls were rejected in all 264 cases. All 146 inconsistent models
reached the defined plateau, with 105 strict accepts over 251 loop rounds.
There were no changes to any consistent witness. The targeted dense cohort
intentionally exercises the new family and is **not** a representative estimate
of general performance. The large sparse proofs were already economical.
The added search took approximately 1.65 seconds across this run (as well
as the original baseline solver cost); it is not a wall-time acceleration
of the solver or replay. Deterministic work reduction is meaningful for
repeated independent proof checking, not evidence of lower energy or hardware
performance. Neither global optimality nor a tighter calibrated interval is
claimed.

Baseline head: `b48a39211219db8868259982551f63c4a7668950`.
Full per-model receipt:
[evidence/certificate-convergence/receipt.json](evidence/certificate-convergence/receipt.json).
It binds input and proof identities, per-round metrics, acceptance, independent
checks and plateau state. Representative measurements were purely synthetic.

## Reproduction

From the repository root:

```sh
python verify_metrology.py
python -m metrology.certificate_convergence generic_ledger.json --receipt trace.json
python -m metrology.benchmark_certificate_convergence --out receipt.json
```

The opt-in CLI prints the familiar scalable-ledger JSON and saves a separate
trace if requested. Original analyzer and replay APIs are unchanged.
All 107 scoped metrology tests passed locally, including eight new focused
tests. Hosted CI is not asserted until execution is observed.
