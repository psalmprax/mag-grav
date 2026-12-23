# Continuous energy accounting and drive-off trace enclosure

23 December 2026. Numerical and analytic model study; no physical success claim.

The rational energy ledger bounds the bare-energy derivative from damping
and drives for the R32 resonant model. Resonant cubic interaction terms
cancel in that ledger. Bounds on total and lower-mode energy, integrated
loss and delayed observation follow by conservative rational inequalities.
The ledger does not yield validated phase-specific work or a full driven
coupled-state trajectory. Its cancellation assumptions must be checked
when extending the model.

For an isolated drive-off mode, continuous rate in [0.8, 1.2] and
preparation amplitude in [0.98, 1.02] are enclosed using rational outward
exponential bounds, 80 rate and four preparation cells, timing jitter,
common offset and observation error, and optional bounded residual power.
An independently checkable range planner from AXIOM-GTC designs observations
in the conservative independent-box model.

| Late observation error | Residual power | Box-model diameter floor | Feasible width and readings |
|---|---:|---:|---|
| 0.1000261 | 0 | 0.235 | 0.25 in two |
| 0.01 | 0 | 0.08 | 0.08 in two |
| 0.01 | 0.00001 | 0.09 | 0.12 in one |

The later decoder exploits a shared unknown offset and common energy rather
than treating each observation independently. Interval feasibility of
rational linear inequalities rejects a rate cell only if its relaxed
bounds cannot fit the entire trace. Unvisited cells remain in the returned
outer enclosure on budget exhaustion. It may retain infeasible cells;
a reported width is a conservative hull, not a confidence interval.
Twelve simulated traces for each error regime all retained the generating
continuous rate; mean width about 0.102 and 0.036 respectively.
No sample-based coverage inference or evidence of actual material behavior.

Reproduce with repository root and GTC src on PYTHONPATH:
```sh
python -m omega.continuous_energy
python -m omega.trace_enclosure
python -m unittest omega.test_continuous_energy omega.test_trace_enclosure
```
See adjacent JSON receipts and existing metrology controls. Driven-system
interval trajectories, calibrated material parameters and real blinded
measurements remain necessary; none of these simulations demonstrate
gravity modification, self-contained levitation or propulsion.
