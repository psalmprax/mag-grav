# Synthetic affine calibration: shared-endpoint falsification

This opt-in generic metrology verifier is not a device simulator, physical
measurement, gravity result or performance claim. It evaluates a sealed
synthetic calibration protocol with two endpoints and 2–64 internal
holdouts. Both the plan and the readings must match the supplied content
digests (these do not independently establish provenance).

For exact reference coordinate x in the calibrated interval, t=(x-x0)/(x1-x0).
Using central endpoint readings y0,y1, the central prediction is
y=(1-t)*y0+t*y1. With uniform reading uncertainty u, the isolated residual
interval is observed-y ± 2u. Isolated intervals containing zero are **not**
sufficient: the same endpoint errors a,b in [-u,u] must satisfy
|observed-y-((1-t)*a+t*b)| <= u for every held-out reading.

The implementation clips an exact rational two-dimensional polygon against
each holdout strip, returns a joint feasible endpoint witness, or falsifies
the declared model when the feasible set is empty. Broad uncertainty remains
inconclusive. For example, with u=0.05, two residuals +0.09 and -0.09 at
t=0.2 and t=0.8 each individually admit zero but have no common endpoint
witness; the verifier rejects them together.

Validation: 1,000 exact independent endpoint/reading-corner comparisons,
600 independent joint half-plane vertex enumeration comparisons including
degenerate intervals, malformed/tamper/scope controls, 4 focused tests.
The complete scoped metrology entry point passed 111/111 tests without
changing existing modules or thresholds.

Run: python -m unittest metrology.test_optical_ruler_holdout -v
Full existing gate: python verify_metrology.py
