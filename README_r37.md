# MAG-GRAV R3.7 — broadened EXPLORER screening

Preserves the R3.6 Python implementation byte-for-byte; R3.7 adds `r37_breadth.py`, `run_r37.py`, results, evidence registry and tests. No laboratory measurement or new interaction discovery. No remote integration. R3.6 documentation is retained as README_r36.md.

## A03 Spin-dependent interactions

The reference magnetization 480 kA/m at 20 C is a bulk stoichiometric magnetite literature value. The conversion n_s = M / mu_B assumes spin-only magnetic moment g=2 and collinear net polarization. It is not a measurement of total microscopic spin population or the activated state. The electron-nucleon scalar-pseudoscalar pair potential is C sigma dot r_hat exp(-r/lambda)(1/r^2+1/(lambda*r)), C = hbar^2 g_s g_p/(8 pi m_e). Sign convention chooses positive coupling and spin axis toward the test point. For an infinite lateral source slab of thickness L and a parallel target slab of thickness T, with gap d, the average acceleration is

`a = (g_s g_p hbar^2 n_s / (4 m_e m_u)) exp(-d/lambda) (1-exp(-L/lambda)) (lambda/T)(1-exp(-T/lambda))`.

This is a static pairwise additive toy model with one nucleon per atomic mass unit, no finite lateral geometry, no spin backreaction and no magnetic background. Separate finite-cylinder on-axis point calculation integrates the radial Yukawa gradient analytically and is checked against independent nested quadrature of the force kernel. It is not a finite-volume target calculation. Numerical extremes can underflow, overflow or suffer subtraction loss; validation is limited to tested moderate geometries. Historical 2018 NV constraint 6.24e-15 at 20 um is applied only at that range/operator. Subsequent stronger limits are registered but not numerically imported. No claim of allowed coupling, measured acceleration, gravity shielding or best current bound. Static potential implies equal and opposite translational forces; a spin torque or support reaction is not propulsion. Full field stress dynamics and experimental backgrounds remain open.

## A04 Casimir energy

Ideal infinite-area approximation, zero temperature, perfect conductors: E=-pi^2 hbar c A/(720 d^3), F=-dE/dd. The reversible ledger stores the released energy in an ideal internal accumulator and tracks user-supplied support-energy changes; its reverse restores the initial state. No net extraction in a complete cycle. The static integrated Casimir spatial stresses are (-E,-E,3E), normal along z; total integrated material stresses are imposed equal and opposite as required by static Laue equilibrium. For a boost along an axis, integrated energy and momentum times c transform as gamma(E+beta^2 S), gamma beta(E+S). The sum recovers a closed four-vector. The material DEC necessary condition E_mat >= max(|S_mat|) is checked but is not sufficient for an actual stress distribution or material equilibrium. Idealized static ledger is not a mechanical construction; finite plates, real optical properties, thermal corrections, actuator losses, material strength and full local covariant stress tensor remain unimplemented. Exporting energy changes invariant mass only under the stipulated rest-frame zero-net-momentum energy transfer. Conventional negative interaction energy alone is not negative total apparatus mass.

## A05 Topological bands

SSH two-band Hamiltonian with off-diagonal t1+t2 exp(i k a) gives E_±=±sqrt(t1^2+t2^2+2 t1 t2 cos(k a)). In a fixed unit-cell convention, swapping intracell and intercell hopping changes winding 0 to 1 without changing either energy dispersion, group velocity or effective curvature mass. Gap closing and inadequately resolved winding are rejected. Numerical curvature checked against finite differences. Example a=0.4 nm, t1=1 eV,t2=2 eV (synthetic): upper-band mass is -0.71437 m_e at k=0 and +0.23812 m_e at k=pi/a. This is wavepacket response in a lattice, not actual electron rest mass or whole-body inertia. Complete apparatus invariant mass changes only according to rest-frame total energy under established physics; `com_mass_change` is a conversion, not a microscopic many-body calculation. Topological boundary states, lattice backreaction, realistic magnetite band modelling and apparatus dynamics remain outstanding.

## Reproduction

`OPENBLAS_NUM_THREADS=1 python -m unittest -v r37_breadth` (31 tests).
`python run_r37.py` regenerates results_r37.json.
`OPENBLAS_NUM_THREADS=1 python verify_all.py` runs full suite. Separate retained baseline and new test logs: 740 + 31 passing, both exit 0. Inherited source compared against the CRC-checked R3.6 archive. See verification_r37_summary.txt. No combined rerun claimed unless separately logged.

## Research decisions

A03: retain as a precision short-range observable, not vehicle-scale lift; import operator-specific modern bounds and finite test volumes. A04: deprioritize conventional Casimir cycle as a mass-reduction mechanism. A05: deprioritize curvature/topology alone as whole-body inertia reduction; investigate many-body momentum accounting. A06/A07: prioritize independent covariant geometry and falsifiable quantum gravity observables, rather than indefinite refinement of uncalibrated scalar models. All 14 CORE workstreams remain open, and B01–B04 scientific blockers unchanged. No calibration or experiment demonstrates any new interaction.
