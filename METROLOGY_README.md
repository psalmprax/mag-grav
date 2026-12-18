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
