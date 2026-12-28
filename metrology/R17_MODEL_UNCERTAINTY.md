# R17: finite-model uncertainty and scoped test evidence

R15 computes sharp exact contrast intervals for a *single* declared affine
calibration record. That is insufficient when several coefficient models are
plausible. R17's model_union module derives each model from one common ordered
observation record and common target coefficient vector, obtains independent
rational endpoint/infeasibility certificates, and preserves the exact union
of feasible target intervals. A disconnected set stays disconnected. Zero
is excluded only when all models are certified bounded or inconsistent, at
least one model is feasible, and no certified interval contains zero.
Unidentified or uncertified candidates prevent exclusion. Inconsistent model
rejection is conditional on the supplied hard bounds; null witnesses assert
structural nonidentifiability, not feasibility. The finite declared list must
cover all plausible models by external justification. This is not a physical
model validation, a gravity result, or a new levitation finding.

Run:
    OPENBLAS_NUM_THREADS=1 python verify_metrology.py
    python -m metrology.benchmark_model_union > model_union_receipts.json
    python -m metrology.model_union <record.json>

On the seeded synthetic panel 120/120 truths are enclosed by the exact union;
fixed positive signed-coefficient baseline encloses 65/120. Of 60 true-zero
controls, the fixed model falsely excludes 24; union excludes none. Of 60
nonzero controls, union excludes 54 versus fixed-model 58. 114 unions are
disconnected. All 240 union/baseline outputs independently replayed without
solver calls. This panel probes ambiguity intentionally; these counts do not
predict hardware incidence or superiority in settings with a known correct
model. An independent algebraic two-row oracle additionally matches 120/120
random exact cases. All 74 discovered metrology tests passed locally.

New verify_metrology.py is a scoped, fail-closed runnable entrypoint used by
the existing unified runner. It reports exact discovered identifiers and
pass/fail/skip totals. Draft PR #4 is **not merged**: static review shows draft
test modules not automatically covered by the existing explicit unittest
entrypoint. Its unrelated cross-project science remains out of scope; full
physics suite/hosted CI was not executed in this validation. No remote writes.
