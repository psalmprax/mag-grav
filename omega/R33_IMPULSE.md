# Can internal motion imitate lift on a support?

Run `python -m metrology.window_impulse` and `python -m unittest discover -s metrology` from the repository root. This is a synthetic control for a supported system with fixed mass. It measures a sample × phase interaction, so constant lift cancels too.

For each contiguous window of duration T, positive up, compute

    residual = (P_end - P_start) / T - mean_support - mean_background

Background includes signed weight and other known external forces. P includes every moving component and field momentum in one inertial lab frame. An internal actuator can redistribute momentum while the support exchanges impulse with the apparatus. Do not infer P from the same support signal being tested.

The existing 24-slot force contrast cancels quadratic drift and both main effects. Equal window lengths keep window-averaged quadratic drift quadratic in start time. With weights w, boundary j contributes (w[j-1] - w[j])/T times P[j] using zero outside the record. Combine coefficients before applying absolute error bounds. Sum those bounds with weighted force errors and an independent interaction artifact allowance. No statistical independence assumption is needed.

## Inputs to contrast

Supply exact integers or rational strings. Times are exact in this model. Use 24 window records in the existing LABELS order with slot, sample, phase, start_s from zero, signed support_N and background_N averages and a combined absolute force_error_N. Supply duration_s, 25 endpoints with momentum_Ns and absolute error_Ns, and independent_artifact_bound_uN. Physical completeness and calibration require separate evidence.

## Synthetic checks

A one-second window, 1 kg fixture model uses a phase-correlated momentum rate of ±10 µN and quadratic readout drift. The two records differ only by an injected interaction. Hard bounds are 0.1 µN per window, 0.01 µN s per endpoint and 0.2 µN for the interaction artifact.

| Injection (µN) | Static estimate | Corrected | Bounded interval (µN) |
| ---: | ---: | ---: | ---: |
| 0 | 10 | 0 | −19/60 to 19/60 |
| 1 | 11 | 1 | 41/60 to 79/60 |

The total impulse over the record vanishes in the null case, but the weighted impulse does not. Tests also compare a direct sum for quarter-second windows, perturb endpoints to attain the error bound, reverse signal polarity and check the zero-touching decision. No measured force, calibrated uncertainty or new coupling is inferred.
