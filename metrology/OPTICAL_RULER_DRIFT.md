# Synthetic optical coordinate calibration with shared temporal drift

This is a generic synthetic optical calibration feasibility test only.
It neither models a device nor establishes physical measurement accuracy.
The previous stationary endpoint verifier and its evidence remain untouched.
Base PR #5 108e95e12cf42bd32f2632a222710497a20737c4.

For an exact interpolation position t in (0,1), and declared normalized
time tau in [-1,1], assume the two reference endpoint readings at time
zero have shared bounded errors a,b and the held-out optical reading
has bounded individual error u. Declare a common affine drift d with
|d| <= D in advance. The constraints on central residual r are

    |r - (1-t)*a - t*b - tau*d| <= u,  |a|,|b| <= u, |d| <= D.

Instead of fitting an independent calibration to each time, solve all
constraints simultaneously. Each nonzero tau yields affine lower and
upper functions for d in the two endpoint variables. Exact rational
Fourier-Motzkin elimination yields lower <= upper inequalities on a,b;
zero-time constraints remain ordinary strips. Clip the bounded polygon
and reconstruct a rational d, verifying every original inequality.
Retain degenerate point/segment feasibility. Refuse if infeasible.
At D=0 the stationary model is recovered. The synthetic protocol
seals the readings and predeclared model separately; seals do not
establish external provenance. Broad uncertainty remains inconclusive,
and even a compatible exact witness is not proof of actual accuracy.

## Fresh synthetic controls

The benchmark uses a fixed seed and disclosed data-generation protocol
recorded in evidence/optical-drift-v2/objective.txt. All 480 cases were
replayed with a separate exact 3D vertex enumeration reference, with
no disagreements from the new checker.

| Control family | Count (valid/invalid under declared model) | Stationary false rejections | Independent-epoch false admissions | Shared-drift wrong decisions |
| --- | ---: | ---: | ---: | ---: |
| Shared bounded linear drift and individual noise | 160/0 | 112 | 0 | 0 |
| Deliberately curved, time-inconsistent drift | 0/160 | 0 | 160 | 0 |
| Unselected random constraints | 63/97 | 16 | 18 | 0 |

Stationary calibration falsely rejects 128/223 model-valid controls;
it never falsely accepts an incompatible expanded model (d=0 is a
subset). Separately fitting epochs wrongly accepts 178/257 invalid
controls, and rejects 103/223 valid controls when drift exceeds its
stationary interval. The shared model has zero disagreements against
the exact reference on these finite synthetic cases. This is not a
real-world false-positive/negative-rate estimate. Model assumptions
may be wrong, so the verifier remains opt-in.

Total measured local time for 480 calls: stationary 0.081 s, new
projection 0.223 s, independent vertex enumeration 3.575 s (approximately
16x faster than the separate exact oracle, but slower than the simpler
stationary checker). Single runs; not a statistically robust performance
claim. The implementation uses Fraction throughout, supports up to 64
holdouts, and has no numerical approximation or tolerance changes.

## Reproduction

```sh
python -m unittest metrology.test_optical_ruler_holdout metrology.test_optical_ruler_drift -v
python -m metrology.benchmark_optical_ruler_drift --out fresh.jsonl
python -m metrology.optical_ruler_drift plan.json readings.json --plan-sha256 PLAN_HASH --readings-sha256 READINGS_HASH
```

All 8 scoped unit tests passed locally: 400 additional independent
3D vertex comparisons, 200 zero-drift equivalence checks, 64-row
compatible and contrary controls, exact degenerate and 1e-40 boundary
checks, seal/schema/domain rejection and original static tests.
Only the generic optical calibration checks were rerun, not unrelated
repository workflows or physical tests.
