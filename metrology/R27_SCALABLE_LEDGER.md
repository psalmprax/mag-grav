# R27 — scalable generic ledger verification

R26's exact Fourier–Motzkin ledger was intentionally capped at eight bounded
nuisances because inequality elimination can grow exponentially. R27 keeps
that module and its evidence unchanged, and adds a separate sparse verifier
for declared finite affine models over one common measurement ledger. It is
general-purpose measurement arithmetic only, not a model of a physical
system or a claim of a physical observation.

## Exact decisions

A row `A*x=b` is a supplied signed accounting balance in a common declared
unit; the nuisance box carries hard bounds. Compose the sparse coefficients
before computing exact marginal and aggregate intervals. A sparse exact
forward reduction determines a rational affine solution space. The midpoint
of the free coordinates is tried first; when that fails, SciPy HiGHS proposes
an admissible point, then exact reduction reconstructs a rational point. No
floating tolerance or solver success flag is a certificate.

Contradictory equalities produce exact sparse signed equation provenance;
its sign converts it to a nonnegative combination of the original paired
inequalities. This catches even an exact contradiction of size `10^-70`
without any floating solver. For inconsistency with the box constraints, a
separate sparse LP proposes nonnegative weights on the original inequalities
whose weighted coefficients vanish and whose weighted right side is negative.
We refine the proposed active support using exact rational reduction and
accept only a verified exact certificate. If no exact certificate is found,
the model abstains. The independent replay path uses neither reduction nor
LP. It verifies all equations and hard bounds for a feasible witness, or
verifies exact nonnegative-combination identities for an inconsistent model.

The limits are 1–256 nuisances, 1–1,024 quantities, 1–512 balances, 1–16 models,
100,000 assembled nonzero budget across models, exact reduction operation and
rational growth limits, and 10 seconds per numerical proposal. The dual
support reconstruction can abstain if a numerical proposal cannot be made
exact, even when a solution or contradiction exists. The caps are not a
promise that every dense problem at those dimensions can be certified.

## Explicit declared model coverage

Each ledger states the exact measurement roster and finite expected model
roster. Each model has its own rationale, named uncertainty roster, exact
hard bounds, all measurement-to-uncertainty coefficient mappings and a list
of quantities using each uncertainty. Shared uncertainties must occur in at
least two quantities, independent ones in exactly one; omissions, duplicate
IDs, unknown uncertainty channels and inconsistent sharing are rejected.
All alternatives share the same nominal observations, unit and balance rows.
No alternate model may silently replace observations or omit a balance.

A result is `all_declared_models_inconsistent` only when every declared model
has an exact inconsistency certificate. It is `some_declared_model_consistent`
when the entire declared panel is resolved and at least one model has a
feasible witness. Any abstention makes the overall headline `unresolved`.
The model-specific results remain available. Full replay requires a verified
certificate for every declared model; it does not certify unresolved output.
The record digest binds results to the supplied record, not to an external
authenticity or completeness claim. A model roster cannot establish that all
plausible alternatives or measurement errors have been enumerated. Unknown
unrecorded observations or biases are still outside the result's scope.

## Reproduction

```
python -m unittest metrology.test_scalable_ledger -v
OPENBLAS_NUM_THREADS=1 python verify_metrology.py
```

The held-out exact 2-D vertex oracle uses a new seed independent of R26, and
20 larger synthetic cases use independently planted rational witnesses or
explicit contradictory equation pairs at 16, 32, 64, 128 and 256 variables.
An additional test reaches 256 nuisances, 1,024 measured quantities and 512
balances using exact correlated cancellation. Tests exercise true bound
inconsistency, feasible LP recovery, tiny exact contradictions, alternate
models, tampering, malformed declarations, solver-free replay and abstention.
No hardware data, physical conservation result, or provenance claim is made.
All prior R26 code and evidence remain intact. No remote writes.
