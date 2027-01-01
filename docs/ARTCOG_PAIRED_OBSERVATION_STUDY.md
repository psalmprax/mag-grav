# ArtCog research handoff 005: normalized paired-observation controls

Base: stage 64188319240c679483e9e867f97016e9786573a6. The original phase_robustness source and frozen results are unchanged. This is a separate, generic mathematical fixture using dimensionless exponential scalar decay, not a physical apparatus, a real-world experiment, or a mechanism for gravity or force. No upstream ArtCog code is included. No model or parameter tuning for physical systems.

Run `python -m unittest omega.test_artcog_physics` and `python -m omega.artcog_physics --self-test`. Eight test functions passed in an isolated Python 3.12 in-memory harness of the exact source/test code; 750 seeded interior observations enclosed, 336 shared-gain corner cases. Both CLI modes exercised in-memory; --study exits 2 because no calibrated data available. Full baseline/hosted CI was not run and no live measurement exists. Read-only checkout prevents actual module invocation on disk.

| Relative amplitude error | Two independent raw bounds: unique | Independent ratio: unique | Shared-gain ratio: unique | Trials |
|---|---:|---:|---:|---:|
| 0 | 48 | 48 | 48 | 48 |
| 1% | 96 | 96 | 96 | 96 |
| 5% | 96 | 4 | 96 | 96 |
| 10% | 40 | 0 | 96 | 96 |

All arms charge two scalar observations. Zero wrong unique classifications in these fixtures. Shared cancellation is unsafe under independent resets: 34, 96, 96 exclusions respectively at 1%, 5%, 10% amplitude error in reset controls (distinct gain combinations). No benefit against equal-cost raw control at <=5%; at 10%, 40/96 to 96/96 for this deliberately constructed fixture. This is a hypothesis/model-only observation, not a general inferential guarantee. Positive denominator is required; undefined ratios abstain. No physical force, levitation or gravitational inference. Numerical Decimal padding is not a general formal interval certificate; no empirical calibration or external generalization. Existing original normalized simulation and planner were not modified or rerun.
