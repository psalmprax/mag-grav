# EDFI R0.2 — coupled passive circuit arrays

Preserves R0.1 and Q-CERT. Fixed geometry, magnetoquasistatic lumped circuit approximation, SI units, peak phasors. 1..32 primary and 1..32 secondary circuits. No calibrated physical geometry or anomalous gravity.

## Model

Prescribed complex primary current i, passive secondary current j=T i, T=-i_ imaginary*omega*(Rs+i_ imaginary*(omega Ls-K/omega))^-1 M^T, where K is the positive semidefinite inverse-capacitance matrix. Full block inductance is positive definite, both resistance matrices positive definite; symmetric real parameters and numerical conditioning checked. With G=dM/dz, average force is Re(i^H G j)/2, reaction defined as its negative for rigid common relative translation. F=(GT+(GT)^H)/4 is its Hermitian quadratic form. P=(Rp+T^H Rs T)/2 is the real power metric. The source voltage is (Rp+i_ imaginary*omega*(Lp+MT))i; input real power is checked against primary and secondary Joule loss. Reactive power is also returned. No independent full electromagnetic momentum proof; reaction is equal and opposite by construction in this reduced model. Primary/secondary self-inductances assumed invariant with relative translation.

The maximum signed force at a fixed positive real power equals that power times the largest generalized eigenvalue of (F,P). Real current vectors give the common-phase comparison (including opposite signs). scipy.linalg.eigh gives a numerical solution and residual, not an exact optimality certificate. No voltage/current caps, inverter efficiency, finite energy reservoir, thermal dynamics, source mass, displacement-current, radiation or geometry consistency certificate. Prescribed M and G need not arise from an actual device. A frequency scan is not a continuous global optimum.

## Synthetic two-primary, two-secondary benchmark

At 1000 rad/s and 1 W real power, RL optimum 0.0019803939638852784 N; RLC optimum 0.005568800427118488 N (2.812 times). The tuned common-phase optimum is 0.005568622840171275 N, so phase optimisation adds only about 0.00319% in this example. Main gain is tuning the external receiver, not rotating fields. Tuned primary heat 0.49159562671469426 W, secondary heat 0.5084043732853052 W, reactive power 45.258499470772136 var. This is a manufactured hypothetical receiver, not ordinary soil.

| angular frequency rad/s | RL N/W | RLC N/W |
|---:|---:|---:|
| 500 | .001968406 | -.000292632 |
| 800 | .001978135 | -.001475494 |
| 1000 | .001980394 | .005568800 |
| 1200 | .001981623 | .004097191 |
| 1500 | .001982630 | .003004047 |
| 2000 | .001983414 | .002459375 |
| 5000 | .001984261 | .002048218 |

Negative maximum signed force means every nonzero excitation is attractive at that frequency for the chosen matrices. Single loop at exact series resonance has zero mean force and positive heating. Resonance alone is not a lift criterion. No natural environmental force improvement demonstrated.

## Verification

python -m unittest edfi.test_arrays -v: 8 local tests passed in 0.037 s. Single-loop analytical reduction, exact resonance null, phase invariance, energy balance, zero coupling, power scaling, invalid domains, independent 4096-point cycle averaging, 500 seeded random current configurations tested against the eigenvalue optimum. Local source and tests published only after checking Git blob identities. Full unified CI separately required.

## Next

Finite-source geometry and natural-media response operator, then reactive/apparent-power and current/voltage/thermal and onboard mass constraints. Distinguish genuine rotating field effects from mere amplitude/tuning gains. Dynamic energy and momentum ledger and gravitational analogy still open. No new physical coupling, laboratory validation or scientific blocker closure.
