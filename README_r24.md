# MAG-GRAV R2.4 — finite moving-mirror recoil benchmark

## Scope
This is remediation, not progression to vehicle engineering. R2.3's coupled material model remains periodic; the new independent finite-domain benchmark uses two freely moving point mirrors with fixed positive rest mass and up to 64 incoherent 1D photons. It is not a mechanically bound enclosure, a continuum Maxwell solver, a material constitutive law, or a gravity solver. All quantities are normalized with c=1. No source of new physics is assumed.

## Implementation
`r24_enclosure.py` integrates exact free flights and resolves elastic reflections by on-shell energy and momentum conservation. For incoming photon energy e, direction s=+/-1, mirror rest mass m, momentum p and energy W=hypot(m,p), the outgoing energy is e' = e (W-sp)/(W+sp+2e). The outgoing photon reverses direction, mirror momentum becomes p+s(e+e'), and mirror energy is reconstructed independently from its mass shell. The small light-cone component is evaluated using m^2/(W+|p|). No momentum of either mirror is set from a prescribed total. The ledger independently sums all components and verifies the center-of-energy law X(t)=X(0)+P/E*t. Reflections are instantaneous and occur at a shared position. Opposite-wall simultaneous impacts are processed independently, including target-time impacts. Simultaneous impacts at one wall, wall contact, unsupported parameter domains and exhausted event budgets fail closed. No binding, rest-frame material response, photon interference, absorption or deformation are modelled.

## Reproduction
From this directory, with the installed pinned dependencies:

```
OPENBLAS_NUM_THREADS=1 python -m unittest -v r24_enclosure
OPENBLAS_NUM_THREADS=1 python verify_all.py
python run_r24.py
```

19 new tests cover rest and moving mirrors, mass-shell recoil, time reversal of scattering, boost covariance of individual scattering, multiple photons, opposite-wall simultaneous impacts, endpoint and initial-boundary impacts, zero-momentum center of energy, restart, translation, contact rejection, bad inputs and event budget. Boost test is for the local scattering law, not a general field-material covariance proof. The event-driven model has no spatial mesh or time step, but finite precision and near-degenerate event times still matter. The numerical results are sampled/event ledger residuals, not rigorous global floating-point certificates.

## Benchmark
Two mirrors of rest mass 10, initially at -1,+1; left momentum -0.5, right momentum zero, photon energy 0.5 moving right from x=0. Total initial momentum zero. At t=40, 7 reflections have occurred, the photon energy has fallen to 0.06682917765756029 and the two mirrors separate to x=-7.9851993118064595 and +7.994122670789842. The independent summed energy residual is at most 3.552713678800501e-15, momentum residual 1.8041124150158794e-16, center-of-energy residual 7.36064854900409e-16. Radiation pressure moves the individual mirrors and converts photon energy to wall kinetic energy; no whole-system acceleration or rest-mass reduction is demonstrated. See results_r24.json.

## Remaining limitations
All 14 master backlog workstreams remain open. M05/X02 partly advanced; the finite moving boundary benchmark does not integrate R2.3's deformable materials or R2.0's field PDE. Still need physical binding and stresses, continuum electromagnetic and elastic coupling, calibrated material laws, localized gravity, robust error certification and cross-platform CI. No laboratory tests or remote repository changes. Scientific blockers B01–B04 are unchanged, excluded from implementation limitations.

## Verification record
The inherited R2.3 archive (149 entries) passed CRC verification. The final combined R2.4 run passed all 513 tests in 38.216 seconds with process exit 0. An earlier run was interrupted by the tool execution limit; its partial log is retained separately and is not used as the completion evidence. The 19 new cases also passed in a dedicated run. See verification_r24.txt, verification_r24.exit, verification_r24_new.txt, and verification_r24_partial.txt. The inherited 494 cases were rerun as part of the final combined suite.
