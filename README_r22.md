# MAG-GRAV R2.2 — dynamic deformation and force-resolution checks

## Scope
This remediation extends R2.1 with a single dynamical elastic coordinate in the moving material's prescribed smooth electromagnetic profile. It is an illustrative Hamiltonian model on periodic, flat, one-dimensional space, not a calibrated physical composite or a covariant material theory. Translation uses the special-relativistic kinetic-energy expression while elastic and field terms remain reduced and are not combined into a Lorentz-covariant action. The existing low-speed restriction is retained. No claim of gravity control, inertial mass reduction or reactionless propulsion.

## Implementation
- `r22_deform.py`: coefficient `f=exp(logb+s*cos(4*pi*x/L)+g*q)`, canonical shape coordinate `s` and conjugate momentum `ps`, elastic energy `ps²/(2I)+K*s²/2`. Translational kinetic energy is evaluated stably as `pm*(pm/(hypot(M,pm)+M))`, with `pm=P_total-P_fields`.
- The shape force follows the energy derivative, including electromagnetic pressure. Total canonical momentum is fixed by construction. The continuum field force is independently compared with the derivative of the discrete field momentum at each evaluated integrator stage. The solver rejects a mismatch exceeding a user-set absolute tolerance; this detects the tested aliasing defect but is not a rigorous global error certificate or a universal aliasing detector.
- `verify_sharded.py`: runs each selected regression module in an independent subprocess with one BLAS thread, explicit timeout and exit status, individual logs and JSON summary. A deliberately tiny timeout was tested and correctly returned failure. The runner is not a substitute for one completed combined regression run.

## Verification
The attempted combined R2.1 regression run exceeded the tool execution limit during R2.0. Its retained log (`baseline_r22.txt`) records 438 successful individual tests, including all 425 R0.1–R1.9 tests and 13 R2.0 tests, with no reported failures before interruption. Separate complete module runs for R2.0 (18), R2.1 (20) and R2.2 (15) passed. This covers 478 distinct individual test cases, without claiming a completed combined run or an entire completed sharded run. Logs: `verification_r22_shards/`, `new_r22.txt`, `verification_r22_timeout_probe/`. All tests used the present Python environment; no cross-platform CI.

Run `python verify_sharded.py --timeout 120` for complete module-by-module execution; `python -m unittest -v r22_deform` for the new model alone. See previous README files for historical details.

## Synthetic benchmark
See `results_r22.json`. At normalized time 3 the shape changes from 0.04 to 0.0045814175, field momentum increases by 0.0076955251 and material momentum changes by the opposite amount. Maximum sampled energy drift is 2.78e-16; max stage force mismatch is 4.41e-17. These values reflect one smooth mathematical benchmark, not laboratory observations or a global accuracy guarantee.

## Open implementation work
All fourteen backlog workstreams remain open. M05 and X02 partially advanced. Remaining limitations include calibrated tensor material coefficients, multiple physical deformation modes, finite moving enclosure and wall reaction integration, continuum elastic stress/energy, fully covariant field–matter dynamics, localized gravitational coupling, general numerical error certification and cross-platform/combined regression verification. Scientific blockers B01–B04 are tracked separately and unchanged. No vehicle progression, laboratory experiment or external repository modification.
