# Synthetic optical coordinate calibration with continuous bounded piecewise temporal drift

Generic synthetic optical calibration only; not a measured instrument model, physical effect or accuracy claim. Base PR #5 7a27e08b885dee917459ec071c3b6220ee74df5d. Previous stationary and common affine code, tests and 480-case evidence unchanged. New model is explicitly opt-in and predeclared; fitting an unknown breakpoint or bounds to holdouts would invalidate the protocol.

At normalized time tau in [-1,1], with endpoints calibrated at time zero, define the correction

    q(t,tau) = (1-t)*a + t*b + tau*d_minus       if tau <= 0
             = (1-t)*a + t*b + tau*d_plus        if tau > 0

Require |a|,|b|<=u, |d_minus|,|d_plus|<=D, |d_plus-d_minus|<=J, 0<=J<=2D, and
|r_i-q(t_i,tau_i)|<=u for every held-out reading. The prior J=0 model is recovered exactly, and D=0 recovers the stationary endpoint model. Both branches share one intercept at tau=0, so no discontinuous time-zero correction can be fitted.

For fixed endpoints a,b, each branch's time constraints yield a closed slope interval [L_i(a,b),U_i(a,b)]. The exact existence criterion is

    L_- <= U_- and L_+ <= U_+
    L_- <= U_+ + J and L_+ <= U_- + J.

These four relations expand into pair inequalities between affine lower and upper functions on a,b. Clip the bounded two-dimensional calibration polygon rationally, including degenerate faces. Reconstruct the slope witness by choosing

    d_- = max(L_-, L_+ - J)
    d_+ = max(L_+, d_- - J).

The inequalities above establish membership in both intervals and |d_+-d_-|<=J. Finally verify every original inequality and all bounds against the witness. A non-compatible plan is refused, while broad residual uncertainty remains inconclusive even when compatible. This model cannot establish physical accuracy or external provenance; the separately sealed plan and readings only verify content identity.

## Fresh fixed synthetic panel

Preregistered generation protocol and SHA-256 are in evidence/optical-piecewise-v3/objective.txt and objective.sha256. Seed, counts, bounds, incompatibility design and success criteria were written before running the benchmark; no case selection. Full inputs and each independent oracle/candidate result, witness and timing recorded in cases.jsonl. Independent reference enumerates all rank-four plane intersections inside the bounded feasible polytope using integer Cramer determinants, without the candidate elimination or clipping. Rational plane coefficients are cleared to integers, then feasibility comparisons use a common positive determinant.

| Synthetic control family | Valid / invalid (declared model) | Stationary wrong rejections | Shared affine wrong rejections | Unbounded slope-change wrong admissions | New wrong decisions |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shared linear drift | 120 / 0 | 99 | 0 | 0 | 0 |
| Valid nonstationary two-slope drift | 120 / 0 | 120 | 120 | 0 | 0 |
| Excessive slope change | 0 / 120 | 0 | 0 | 120 | 0 |
| Unselected random constraints | 59 / 61 | 11 | 1 | 0 | 0 |
| **Total** | **299 / 181** | **230** | **121** | **120** | **0** |

All previous stationary/shared-affine false admissions are zero because they are subsets of the declared expanded model. The overly flexible J=2D control has zero wrong rejections, but wrongly accepts all 120 excessive-change controls. These are **model-compatibility results on deliberately generated synthetic inputs**, not empirical sensitivity/specificity or evidence of instrument performance.

Local single-run cost for 480 calls: stationary 0.087s, shared 0.276s, new 0.416s, unbounded-change 0.465s, independent 4D oracle 5.229s. New median 0.851ms, p95 1.547ms; 1.51x shared model cost, 12.57x faster than separate 4D oracle on this panel. Timings are not hardware-general or statistically robust. Worst-case pair inequalities grow quadratically in the number of unique affine constraints; bounded to 64 holdouts.

Thirteen scoped tests passed (existing eight plus five new). New tests include 120 additional independent exact 4D comparisons, 200 J=0 and 200 D=0 equivalence tests, compatible/incompatible 64-row controls, degenerate exact boundary beyond 1e-40, nonlinear same-half and discontinuous-intercept refusal, overly broad uncertainty abstention, malformed schema/scope/rational-domain/seal rejection. No unrelated repository workflows or physical tests were rerun locally.

## Reproduce

    sha256sum -c metrology/evidence/optical-piecewise-v3/objective.sha256
    python -m unittest metrology.test_optical_ruler_holdout metrology.test_optical_ruler_drift metrology.test_optical_ruler_piecewise -v
    python -m metrology.benchmark_optical_ruler_piecewise --out fresh.jsonl
    python -m metrology.optical_ruler_piecewise plan.json readings.json --plan-sha256 PLAN_HASH --readings-sha256 READINGS_HASH

Hosted verification workflow adds a separate synthetic test/replay step and artifact, leaving the previous optical drift checks in place. Hosted exact candidate run remains pending until branch publication; no push made.
