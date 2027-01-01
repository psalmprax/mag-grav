# MAG-GRAV: bounded force metrology

This proposal contains analysis software for controlled weak-force records.
It does not operate instruments or establish altered gravity, a propulsion
effect, or any other physical result. Included observations are synthetic.

- `metrology/force_contrast.py` cancels declared quadratic-or-lower drift
  at actual timestamps and reports a hard-bounded interaction interval.
- `metrology/certified_minimax.py` checks rational primal and dual weights
  for minimum worst-case linear readout error under the specified model.
- `metrology/replication.py` checks a predeclared plan hash, calibration
  receipts and negative controls before interpreting repeated results.
- `metrology/reference_transfer.py` and `metrology/paired_budget.py` keep
  the uncertainty shared between reference and specimen separate from
  per-reading uncertainty. Repetition does not remove shared bias.

Install SciPy for the independent endpoint checks and optional optimizer.
From the repository root:

```sh
python -m unittest discover -s metrology -v
python metrology/paired_budget.py budget examples/paired_synthetic.json
python metrology/replication.py examples/synthetic_plan.json examples/synthetic_runs.json --expected-plan-sha256 9f7769624c6fbe459cf6fb6142370c71bc0253ed98c76ceadcb6c9f3ebed355a
```

A matching digest alone does not establish when a plan was sealed, the
authenticity of calibration, or independence of the data. A usable physical
result still requires separately calibrated synchronized force and phase
records, blinded controls, and independent replication. Published calibration
context: [Davis, magnetic properties of mass standards](https://pmc.ncbi.nlm.nih.gov/articles/PMC4887247/).

## Joint bounded calibration intervals (R15 research checkpoint)

`metrology/joint_interval.py` extends the existing fixed linear contrast
and interval-transfer routines with exact certificates for sharp endpoints
of a joint affine bounded-observation model. It retains shared calibrated
nuisances explicitly, checks the declared row space, and abstains if a
numerical proposal cannot be certified. A nullspace witness demonstrates
structural nonidentifiability (not feasibility), and a Farkas witness
certifies incompatible supplied bounds. See
[`metrology/R15_JOINT_CALIBRATION.md`](metrology/R15_JOINT_CALIBRATION.md)
for mathematical conditions, the matched synthetic benchmark and limits.

```sh
python -m metrology.joint_interval metrology/joint_calibration_synthetic.json
python -m unittest metrology.test_joint_interval -v
```

This is generic calibration-readout software. Entirely synthetic fixture
results do not demonstrate an actual physical force, altered gravity or
a physical system's performance.

## Model-form uncertainty and exact finite-set sensitivity (R17)

For alternative plausible affine models of one common observation record,
see [R17 model uncertainty](metrology/R17_MODEL_UNCERTAINTY.md).
Run the standalone `python verify_metrology.py` for the scoped and
enumerated test receipt, or the existing unified runner for the broader
inherited suite. This change does not certify external model assumptions.

## Exact generic conservation ledger (R26)

[Ledger reconciliation](metrology/R26_LEDGER_RECONCILIATION.md) checks
signed accounting identities with shared hard-bounded uncertainty, including
joint feasibility and independently replayable exact witnesses. This is
synthetic generic arithmetic validation only; it makes no physical claims.

## Sparse scalable generic ledger (R27)

[Scalable ledger verification](metrology/R27_SCALABLE_LEDGER.md) adds a
separate sparse exact verifier over explicitly declared finite uncertainty
models. Numerical proposals are accepted only after independent rational
certificate replay. The R26 capped exact implementation remains unchanged.

## Exact single-balance exclusion (R28)

[Exact box certificates](metrology/R28_EXACT_BOX_CERTIFICATES.md) remove an
avoidable floating-point abstention for individually impossible balances.
The existing rational replay checks every new proof, including gaps below
numerical solver tolerances. Results remain conditional on declared bounds.

## Autonomous exact certificate convergence (R29)

[Certificate convergence](metrology/R29_CERTIFICATE_CONVERGENCE.md) adds an
opt-in, bounded proof-only optimizer. It retains the full original record and
replaces an inconsistency certificate only on strict improvement in exact
replay work, support count, or payload size, after dual exact verification.
It neither revises the uncertainty model nor changes a ledger decision.
