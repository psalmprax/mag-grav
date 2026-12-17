# SELF-LIFT — R4.2 research requirements and first inverse benchmark

## Primary objective
A complete vehicle or physical system must use an onboard change of material state, structure or field configuration to achieve controllable lift-off, sustained hovering, altitude control and safe return to normal weight. No external manufactured equipment, support, aerodynamic lift, expelled reaction mass or directed radiation thrust. All activation energy is carried onboard. A change in the reading of a supported scale, local quasiparticle effective mass, internal force or temporary displacement of a subsystem is not success.

Self-contained is not the same as isolated: Earth can exchange momentum with a hypothetical gravity-coupled vehicle. A strictly isolated system cannot self-accelerate its center of energy under established conservation laws. No coupling that achieves the objective has been verified. Inertial mass modification is a separate optional research target, not a substitute for lift.

## Acceptance gates
1. Define the complete apparatus boundary, all reservoirs, external fields, and force/momentum exchange.
2. Establish net outward force at lift-off, zero total force at hover, and restoring behavior under altitude perturbation while internal degrees of freedom are allowed to respond.
3. Demonstrate bounded energy, positive physical inertia, causality and full 3D dynamical stability; account for state preparation, switching and dissipation.
4. Predict absolute SI observables using a physically calibrated material/source/probe model, constrained by applicable independent experiments.
5. Reject thermal, electromagnetic, buoyancy, vibration and measurement artifacts using the existing metrology module; require blind controls and independent replication.
6. Physical success requires unassisted repeatable hovering of the complete system, not a successful simulation.

## Inverse radial benchmark
All model quantities are dimensionless. x = r/R, R is a reference planetary radius, energy unit GMm/R and radial force unit GMm/R^2. The internal state s is an abstract coordinate, not a material property. The potential is U = -1/x + C*s/x^n + k*(s-b)^2/2. The second term is an assumed new repulsive Earth-dependent interaction, NOT predicted by established physics. n is an integer 1..16, k > 0, and positive radial and internal inertias are assumed. No practical source is specified.

For target x >= 1 and s > 0, solve both stationarity equations exactly:
- C = x^(n-1)/(n*s)
- b = s + C/(k*x^n)

At equilibrium, the radial Hessian entry is (n-1)/x^3 and the mixed entry is -1/(x^2*s). Eliminating the internal coordinate gives reduced stiffness K = (n-1)/x^3 - 1/(k*x^4*s^2). A positive K is necessary and sufficient for a positive definite two-coordinate Hessian. K=0 needs higher-order analysis; K<0 is unstable. For n>1 the threshold is k > 1/[x*s^2*(n-1)]. For n=1, fixed-state force cancellation is radially neutral, but with finite internal stiffness the coupled equilibrium is unstable.

Illustrative synthetic results, target x=1.01, s=1, k=4 (not a realistic altitude or a calibrated coupling):

| n | Reduced stiffness | Relaxed surface outward force | Classification |
|---|---:|---:|---|
| 1 | -0.240245 | -0.00247525 | unstable |
| 2 | 0.730345 | 0.0074875 | strict radial minimum |
| 3 | 1.700935 | 0.01754967 | strict radial minimum |
| 4 | 2.671525 | 0.02771224 | strict radial minimum |

A constant 89% passive gravitational charge reduction leaves a downward force of 11% of ordinary gravity. Zero charge gives neutral motion, not restoring altitude control. Negative charge is hypothetical. The inverse radial benchmark cannot establish realizability; angular directions are neutral in its spherical model. The bias and coupling are fixed model parameters, not a dynamically accounted activation device. Earth recoil, material law, finite energy reservoir, full relativistic stress-energy, actual hover dynamics, state switching, control, and experimental calibration are not implemented. The model may not be used to claim a device works.

## Workstreams
- SL01 active gravitational susceptibility: open, requires calibrated constitutive law.
- SL02 collective quantum-state modification: open, retain R3.9 benchmark as a rejection control.
- SL03 magnetite/superconductor interactions: open, microscopic source/probe model needed.
- SL04 nonlinear spacetime–matter coupling: open; retain R4.0–R4.1.
- SL05 self-generated geometry: open; external field and apparatus contribution must be distinguished.
- SL06 controllable passive gravitational mass: initial inverse radial screen only.
- SL07 independent inertial mass modification: open; distinguish effective from total inertia.
- SL08 stable levitation and feedback: local radial Hessian screen only.
- SL09 onboard energy accounting: open; autonomous state preparation and reservoir required.
- SL10 experimental verification: existing metrology retained; calibrated link and physical evidence open.

Next: replace the assumed interaction with a reciprocity-consistent field/matter action; model finite internal energy and three-dimensional stability; derive scoped observational constraints. No workstream or scientific blocker is closed. Run `python -m unittest self_lift.test_model -v` or the unified regression runner.

## R4.3 extension
See [autonomous reciprocal benchmark](R43_AUTONOMOUS.md) for two-body momentum, finite internal coordinate dynamics, and radial-shell confinement. The R4.2 limitations above describe that historical benchmark.

## R4.4 extension
See [canonical scalar exchange and finite sources](R44_FIELD_EXCHANGE.md). Static field/source self-energy and finite shell interactions are included. Signed material charge, physical switching and causal dynamics remain unverified.

## R4.5 extension
See [two-level material-response screen](R45_MATERIAL_RESPONSE.md) for a quantum spectral sign restriction, a necessary excitation-energy bound, closed rest-energy ledger and scoped MICROSCOPE reference. No physical scalar charge is inferred.

## R4.6 extension

The [exact finite-dimensional charge screen](certified_response.py) tests whether a
specified abstract Hamiltonian and energy budget exclude reversal of the modeled
charge. Its optional rational trial vector gives an independently replayable
upper bound on ground energy. When it cannot improve on the diagonal bound, the
screen keeps the diagonal fallback. For the rotated two-state example
`H=((1,-1),(-1,1))`, `Q=I-H`, and budget `1/4`, the trial `(1,1)`
improves the certified lower bound from −1/4 to the exact minimum +3/4.
This rejects reversal only in that synthetic model; it does not measure a
material coupling or test physical lift.


## R4.7 extension — complex Hermitian response

[Hermitian certificate module](hermitian_response.py) accepts rational real scalars or (real, imaginary) pairs and maps Hermitian A+iB to the symmetric block matrix [[A,-B],[B,A]]. This preserves the spectrum with doubled multiplicity and transports positive-semidefinite inequalities. The existing exact R4.6 verifier proves both charge bounds for every admissible complex density matrix. A floating eigenvector is only a proposal; its rational Rayleigh quotient is checked exactly, with the original diagonal fallback. Geometric multiplier expansion and local rational refinement retain the incumbent but do not certify global dual optimality.

In a synthetic two-level diagonal model with H=diag(0,1/16), Q=diag(1,-1), energy budget 1/64, the fixed multiplier set gives lower bound -13/16; six adaptive rounds give 4067/8192 (approximately 0.49646), versus exact optimum 1/2. A complex rotated two-level test certifies [3/4,1]. These are abstract charge bounds, not measured gravitational properties.

Run python -m unittest self_lift.test_hermitian_response -v or verify_unified.py. Six targeted tests passed locally against the byte-identical R4.6 dependency. Full exact-head CI is required separately. Limitations: dense realification doubles dimension, so complex input is limited to 16 states; rational bit growth, sparse scaling, global search optimality, physical calibration and all scientific blockers remain open.
