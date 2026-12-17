# OMEGA R10 — 3D field dynamics, localized spherical constraints and force boundaries

R9 exact-head unified CI passed at 704ef71edb30a1ddc45897445a86919c61a853d2 (run 50047495309). All existing research engines preserved. No new physical law or antigravity evidence.

## 3D nonlinear field dynamics

Two real canonical scalar fields with the R8/R9 five-term nonnegative potential coefficient convention. Cartesian periodic 3D grid, 4..64 points per spatial axis (up to 262144 cells), normalized c=1. Centered finite difference Laplacian, velocity Verlet, discrete link Hamiltonian and conservative step guards. No open boundaries, material source coupling, local curved metric evolution or global nonlinear numerical stability proof. The maximum grid is an input limit, not a measured performance benchmark. Full symmetric sampled continuum T^{mu nu} in Minkowski signature (+---), all spatial gradients. Tests check symmetry, selected null directions and energy flux, not an exhaustive numerical energy-condition or covariant conservation certificate.

Synthetic 12^3 grid, period 2*pi along each axis, phi=.2 sin(x+y+z), chi=.3 cos(x-y+z), zero time derivatives, V=phi^2+2 phi^2 chi^2. 200 steps of .005: initial energy 29.04487963555656, final 29.044332753154347, maximum relative drift 2.3153165157663302e-5. Free 3D Fourier mode shows second-order temporal convergence against exact semidiscrete solution. No independent nonlinear solver or spatial convergence certificate. Compatible with recovered R9 coefficient format; live discovery-to-R10 bridge not separately tested.

## Localized spherical Einstein-scalar initial data

Time-symmetric slice with K_ij=0 and zero scalar normal momenta. G=c=1 geometric units. Areal radius r, A=1-2m(r)/r, spatial line element dr^2/A+r^2 dOmega^2. Compact prescribed profiles q_i=a_i (1-(r/R)^2)^2 for r<=R, zero outside. Hamiltonian mass constraint:
m'=4*pi*r^2*(A*sum(q_i'^2)/2+V), m(0)=0.
Momentum constraint trivial for these time-symmetric data. Reference for scalar spherical mass constraint: https://arxiv.org/abs/1507.01806 .

Conservative analytic untrapped-domain guard: rho_max=8 sum(a_i^2)/R^2+V(a), compactness <= 8*pi*R^2*rho_max/3, require upper bound < .5. For positive V and A this follows by bounding density above by flat-gradient density and integrating; continuous bound is mathematical in the specified model, floating integration is not interval-certified. Numerical solve_ivp mass integration and independently integrated density using same dense solution, plus tighter tolerance comparison and weak-field check. Vacuum exterior has constant Misner-Sharp mass. This is a constraint-satisfying initial-data model, not an equilibrium, not full Einstein-scalar time evolution, no external Earth field, no hardware or gravitational repulsion claim.

Synthetic a=(.01,.02), R=1, V as above: exterior mass .0013206261142070747 geometric units; sampled max 2m/r .00283659505180478; conservative upper .03434874988568117; mass integral residual -4.577544940320699e-14. Positive exterior mass yields conventional attractive exterior Schwarzschild gravity. No SI material calibration.

## Complete boundary and SI source scale

Newtonian point-mass force ledger for up to 256 positive onboard masses and one external positive point source. Onboard pair forces computed, summed internal residual separated from external net force and COM acceleration. External reaction reported by momentum balance. No internal pair net propulsion, no relativistic field momentum or finite apparatus mechanics. Separate incremental additional energy source control uses E/c^2 and G*delta_m/d^2, far-field point-source approximation. For 1 MJ added energy, 1 m external separation: additional mass 1.1126500560536185e-11 kg, attraction 7.426160269118665e-22 m/s^2, energy giving 9.81 m/s^2 in formal point-source formula 1.3210056939916069e28 J. This is an illustrative Newtonian scaling comparison, not a universal bound on all possible gravity couplings or a vehicle engineering proposal. Additional energy must not be double counted in total mass.

## Verification and remaining work

Nine new local tests passed in .540 s (NumPy 2.3.5, SciPy 1.17.0); exact source/test blob identity checked before push. Unified runner adds nine tests (92 OMEGA cases). R10 full CI separate. Remaining implementation limits: dynamic spherical and nonspherical Einstein PDE, localized material and electromagnetic coupling, tensor-action discovery and dimensional certification, boundary conditions and independently verified numerical bounds, calibrated measurements, external research-engine live integration and complete vehicle feasibility. No scientific blocker closed, no claim of superiority or actual antigravity. Stage unchanged.
