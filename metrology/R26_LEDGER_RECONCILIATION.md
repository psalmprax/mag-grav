# R26 generic conservation-ledger reconciliation

This standalone arithmetic checker validates declared measurement records. It
has no model of a physical device or claim that a real measurement ledger is
complete, accurate, or externally calibrated. It is not a new experimental
result. A declared conservation relation is a signed sum of measured
quantities (for example input minus output minus inventory change). All must
use the same declared unit. Each nominal quantity is represented as an affine
function of shared bounded nuisance variables; any independent measurement
uncertainty needs its own declared variable. No probability distribution,
independence, sample-size improvement, or instrument performance is assumed.

For balance coefficients `w`, nominal record `m`, and nuisance coefficient
matrix `A`, the residual is `w m + w A z`. Its exact box extrema use the signs
of **aggregated** coefficients before taking intervals. Repeated shared error
can neither disappear nor be divided by the number of records arbitrarily.
The output `aggregate_interval` is the algebraic sum of the supplied balances;
it is not a total physical quantity if balances overlap or are differently
weighted.

Individual intervals containing zero do not imply that one common assignment
can satisfy every balance. Joint consistency is checked by exact rational
Fourier–Motzkin elimination on all bound and balance inequalities. A feasible
result has a concrete rational nuisance assignment; an infeasible result has
nonnegative weights on the original inequalities whose coefficient sum is
zero and whose bound sum is strictly negative. `replay()` independently checks
these conditions, the record digest and exact intervals, without running the
search. Inconsistency means only that the declared data and model cannot all
hold simultaneously; it does not identify a cause or establish new physics.
A feasible result does not prove conservation holds outside the supplied model.

Strict schema checks reject omitted or duplicate expected quantities, unknown
nuisance variables, inconsistent units, zero balances, reversed uncertainty
bounds and unsafe numeric notation. All declared quantities must participate
in a balance; undeclared external channels cannot be detected. There are limits
of 8 nuisance variables, 64 quantities, 32 balances, 12,000 intermediate rows
and bounded rational sizes; the algorithm abstains rather than certify outside
its resource envelope. It is not a scalable general nonlinear, stochastic or
unbounded-domain method. The signed equations, bounds and expected quantity
roster require independent justification; an asserted roster/digest does not
establish external completeness or physical provenance.

Run from the repository root:

```
python -m metrology.ledger_reconciliation metrology/ledger_synthetic.json
python -m unittest metrology.test_ledger_reconciliation -v
OPENBLAS_NUM_THREADS=1 python verify_metrology.py
```

A seeded intentionally challenging synthetic 2-variable panel contains 120
ledgers. An independent exact intersection/vertex oracle classified 76
consistent and 44 inconsistent. Joint analysis matched 120/120, and all 120
certificates replayed. A marginal-only test accepted every record, including
all 44 inconsistent cases. The panel was designed to expose shared nuisance
constraints: the observed 44 failures are not a population error-rate estimate.
A separate control demonstrates opposite nominal residuals can have a
zero-containing aggregate while no common nuisance assignment satisfies both.
Ten focused tests cover the oracle cases, signed arithmetic, cancellation,
shared uncertainty, artifact controls, missing channels, unit mismatch,
tampering, and forced complexity abstention. The scoped metrology runner now
discovers all 84 tests (prior 74 plus 10 new). No other suite was run and no
remote repository was changed.
