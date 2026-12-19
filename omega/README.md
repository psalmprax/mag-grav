# MAG-GRAV OMEGA R1 — consolidated discovery foundation

[Active research priorities](CONSOLIDATED_RESEARCH_TODO.md) · [R33 impulse benchmark](R33_IMPULSE.md) · [R34 results](R34.md) · [MAX sphere solution](MAX_SPHERE.md) · [MAX cone solution](MAX_CONE.md)

Goal: complete self-contained sustained lift, stable hover and safe return with onboard activation energy, no manufactured external support, aerodynamic/ionic lift, expelled mass or directed radiation. Natural external exchange allowed, isolated center-of-energy acceleration is not. Gravity modification and conventional lift are distinct. No antigravity evidence, scientific blocker closure or superiority over other laboratories claimed.

## Implemented

- 17 research mechanism/method entries and three excluded control routes, with explicit boundary classification and next falsification test.
- Four scoped published references (registry in core.py). MICROSCOPE Ti/Pt differential eta = (-1.5 +/- 2.3 stat +/- 1.5 syst)e-15. Illustrative conservative linear three-times error envelope is not a statistical confidence interval; it applies only to a directly comparable prediction. No inference to untested excited states. Gravity Probe B measured frame-dragging precession, not lift. Geim et al. demonstrated external-field-supported diamagnetic stabilization. TU Dresden EMDrive work is an artifact/null control for that apparatus.
- Inverse mass, duration, stored energy, force and conditional N/W requirements. Linear force/watt projection is only a scale comparison, not valid extrapolation to enormous input power.
- Weak-field gravity baseline (Newtonian g and near-side tidal difference relative to center, equatorial gyroscope frame-dragging precession scale GJ/c^2 r^3, E/c^2 incremental mass, external point-source acceleration and mass requirement); not a covariant spacetime swimming solver or universal gravity limit.
- Diamagnetic external-field requirement includes the mass of the full target system. Scalar weak-material approximation only.
- R4.2 hypothetical inverse radial model enumerated over n=1..16. Positive relaxed radial stiffness is local two-coordinate stability, not full 3D hover, verified source law or new discovery.
- Hypothetical Yukawa point-source inverse strength; finite Earth integration and experimental fifth-force bounds remain to implement.
- Numerical energy and 3D impulse residual check on declared ledger; does not prove completeness of physical accounting. Exact constant-input lumped thermal update; no hotspot or safety certification.
- Bounded observation intervals, replication consistency check, power-law candidate selection with declared lab-disjoint held-out runs at new distances; no proof of actual independent laboratories, uncertainty calibration or new law. Floating arithmetic, not interval-certified.
- Live EDFI R0.1/R0.2 and exact Q-CERT R4.7 certificate replay. R0.6/R0.7 dynamic adapter available; full-check runner calls it separately. Local test scope excludes that last adapter because the required files were not in the local checkout.
- Numerical candidates never advance to physical success; unsupported mechanisms remain unquantified, internal mechanisms require external coupling, excluded mission routes remain excluded.

## Reference report

Run python -m omega.core (JSON). Example mass 100 kg, duration 60 s, onboard energy 1 MJ, nominal g=9.81. Target 981 N, energy/time 16666.67 W, required .05886 N/W. R0.6 Bi+graphite reference efficiency snapshot 1.792186731e-19 N/W gives conditional force 2.986977885e-15 N and target fraction 3.044829648e-18. Ratio of required to modeled efficiency 3.284e17. No extrapolation to required power of 5.47e21 W is credible.

Gravity scale estimates: spherical g=9.82025 m/s2; near-side difference over 1 m 3.0828e-6 m/s2, not net lift; equatorial weak-field frame-dragging rate 1.6828e-14 rad/s, not acceleration; added energy 1 MJ contributes 1.11265e-11 kg mass, not negative mass. A 1 m distant external Newtonian point source would need 1.4698e11 kg to provide 9.81 m/s2. 1 kg of Bi in a 100 kg system needs 70920 T^2/m field-gradient product in favorable external field. No feasible device predicted.

Synthetic inverse radial grid gives 15 local radial minima among 16 assumed force-law exponents, no calibrated coupling. Held-out synthetic inverse-square benchmark identifies only n=2; inconsistent validation rejects all 16. Live legacy controls reproduce ground force 8.551365e-13 N, ideal 3e-7 N, RL .001980394 N/W, tuned RLC .005568800 N/W (manufactured receiver), abstract Q-CERT interval [3/4,1] exact replay. Distinct geometries and units must not be conflated.

## Tests

python -m unittest omega.test_core omega.test_discovery -v: 15 local tests passed in .414 s with local legacy dependency blobs matching remote. Full unified CI remains separate. Live dynamic adapter is additionally invoked by unified runner and needs exact-head CI.

## Workstreams and gates

OMEGA-01 mechanism registry: initial, expand to independently sourced mechanisms, parameter domains.
OMEGA-02 evidence: initial four references; reproduce actual numerical data and material tensors, including OIST, Kiel/Fraunhofer, NRL and TU Dresden.
OMEGA-03 inverse requirements: initial; add control authority, state preparation, complete source mass, finite energy and thermal budgets.
OMEGA-04 constraints: initial; independent exact/bounded residuals, angular momentum, covariant stress-energy, uncertainty, causality and applicable experimental likelihoods pending.
OMEGA-05 gravity: scale estimates only; covariant finite-source and rotating-field solver pending.
OMEGA-06 cyclic deformation: registry only; covariant multipole dynamics and nonholonomic geometric control pending.
OMEGA-07 nonlinear multifunctional materials: prior linear DMCE retained; nonlinear calibrated constitutive and finite geometry/thermal field pending.
OMEGA-08 quantum: live Q-CERT exact finite-state certificate; physical charge operator, sparse and larger systems pending.
OMEGA-09 APEDP/SCIENTIA-X/AXIOM-GTC: proposed interfaces, not integrated. Need versioned equation/units schema, independent proof and performance tests.
OMEGA-10 hypothesis generation: bounded power-law/radial/Yukawa families only. General symbolic search and held-out experimental predictions pending.
OMEGA-11 metrology: existing bounded-force tools retained, initial observation consistency; calibration, artifact model and independently replicated measured data pending.
OMEGA-12 demonstrator: blocked by absence of viable calibrated mechanism and physical evidence. No hardware specification.

Acceptance stages B0 published reference reproduction; B1 predictive unseen configurations; B2 calibrated unexplained force; B3 independent replication; B4 verified mechanism; B5 scaling; B6 complete lift-off; B7 controlled hovering; B8 controlled motion and safe return. No stage is promoted solely by this software. No assumption of exhaustive physics or competitive superiority.

Research priority: covariant dynamics and scoped constraints, nonlinear material/exterior coupling and measured reference data; avoid incremental electromagnetic optimization without absolute feasibility. Preserve EDFI/DCFA/DMCE/Q-CERT/metrology; no branch merge.

## R2 extension

[Finite-source gravity, exact discovery and nonlinear controls](R2_ADVANCED.md): five executable screens, scoped evidence gates and updated limitations. No physical success.

## R3 extension

[Reciprocal dynamics and activation-dependent discovery](R3_COUPLED.md): coupled two-body induction, nonlinear mode and heat, Schwarzschild controls and exact two-coefficient search. No physical success.

## R4 extension

[Rotating geometry, finite-coil, energy and sparse discovery controls](R4_REFERENCE.md): scoped reference models, finite energy ledger and exact sparse monomial search. No physical success.

## R5 extension

[Finite forces, onboard integration and exact uncertain discovery](R5_INTEGRATION.md): independent force and torque sums, reservoir integration and bounded exact interval search. No physical success.

## R6 extension

[Bounded autonomous compositional discovery](R6_AUTONOMOUS.md): generated rational expression trees, exact held-out replay, reference equivalence and reciprocal potential construction. No physical success.

## R7 extension

[Variational interaction discovery and experiment discrimination](R7_VARIATIONAL.md): joint conjugate-force search, conservative dynamics, exact local stability and explicit Newtonian null control. No physical success.

## R8 extension

[Uncertain variational discovery, neighborhood bounds and scalar fields](R8_CERTIFICATION.md): exact coefficient regions, interval Hessian bounds and restricted canonical field-action recovery. No physical success.

## R9 extension

[Scalar evolution, stress-energy and homogeneous gravity](R9_FIELD_DYNAMICS.md): discovery-to-evolution bridge, nonlinear periodic PDE, FLRW constraint control and uncertain curvature. No physical success.

## R10 extension

[3D dynamics, localized spherical constraints and force boundaries](R10_LOCALIZED.md): 3D nonlinear scalar evolution, stress-energy, localized time-symmetric Einstein-scalar initial data and complete-system Newtonian controls. No physical success.

## R11 extension

[Localized spherical evolution and robust equilibrium existence](R11_EVOLUTION.md): constrained radial Einstein–scalar evolution and exact conditional energy barrier. No physical success.

## R12 extension

[Finite-source response and exact conditional feasibility](R12_FINITE_SOURCE.md): 3D reciprocal finite-source control, hypothetical activation-dependent Yukawa correction and exact uncertainty-constrained force gate. No physical success.

## R13 extension

[Certified source arithmetic and model-to-mission screening](R13_CERTIFIED_SOURCE.md): exact rational force enclosures, finite range comparison and reversible activation work accounting. No physical success.

## R14 extension

[Continuous support, range enclosure and energy-constrained screening](R14_CONTINUOUS_MISSION.md): continuous mass support bounds, continuous range exclusion and fixed-geometry joint force/energy feasibility. No physical success.

## R15 extension

[Density-specific models, mixed coupling discovery and mission budget](R15_DENSITY_COUPLING_BUDGET.md): certified spherical layer responses, cross-family hypothesis search and five-stage conditional energy accounting. No physical success.

## R16 extension

[Nonspherical density, mixed geometry-aware coupling and explicit actuator budget](R16_DENSITY_AUTHORITY.md): exact mass-preserving partitioning, conditional control authority and full-mass mission accounting. No physical success.
