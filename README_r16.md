# MAG-GRAV R1.6 — self-interacting massive spherical scalar evolution

R1.5 baseline independently reproduced: 354 passing tests. R1.6 full regression: 374 passing (20 additions), no failures. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. See verification_r16.txt and baseline_r16.txt. All 14 master backlog workstreams remain open. No vehicle progression.

## Implementation

`r16_potential.py` extends the R1.5 constrained spherical polar-areal solver without changing its original module. In normalized geometrized units G=c=1, with the initial compact support radius as the length scale, the metric is `ds²=-alpha² dt²+a² dr²+r² dOmega²`. Define `C=2m/r`, `v=alpha/a`, `P=q_t/v`, `D=q_r`, `W=P²+D²`, and `V(q)=mu² q²/2 + lambda q⁴/4`. The canonical scalar stress tensor and wave equation imply:

- `m_r=2 pi r² (1-C) W+4 pi r² V`.
- `d log(v)/dr=(C/r-8 pi r V)/(1-C)`.
- Equivalently `d log(v/(1-C))/dr=4 pi r W`, using the exterior vacuum normalization.
- `q_t=v P`, `P_t=r^(-2) d_r(r² v D)-alpha a V'(q)`.
- `m_t=4 pi r² v (1-C) P D` (the potential has no independent radial momentum flux).

The mass integrator uses frozen midpoint sources and an exponential integrating factor, with `-expm1(-z)/z` extended continuously to 1 at z=0. This avoids division by zero for potential energy at zero field gradient and momentum. Gravitational constraints are updated at each RK4 stage via the inherited evolution. The new RHS normalizes input arrays before arithmetic. Geometry and RHS methods can evaluate noncompact test data locally with an imposed outer normalization; the Schwarzschild exterior interpretation applies only to compact data with vacuum beyond the boundary. The supported `evolve` method starts with compact time-symmetric data and monitors its outer buffer.

## Independent verification

- Exact massless limit compared to unchanged R1.5.
- Quadratic initial data compared to R1.4 independent integration; quartic initial data compared to independent continuum integrating-factor quadrature.
- Weak-field massive evolution compared to independently computed Fourier sine modes for u=r*q; discrete projection of smooth initial data, not a rigorous continuum error certificate.
- Radial mass and lapse residuals estimated using independent numerical derivatives; resolution and time-step refinement, interior mass flux and outer mass drift.
- Vacuum, zero-gradient potential, origin source, exterior normalization, sign symmetry, quartic response, invalid parameters, list input and strong-field rejection.

`results_r16.json` records synthetic benchmarks. For amplitude 0.04, mu=2, lambda=20, time=0.6, spatial cells 100/200/400/800 give mass drifts 1.08078e-5, 2.72230e-6, 6.81928e-7, 1.70567e-7. The weak-field massive comparison at 600 cells has max field difference / initial amplitude 4.32924e-5. No observational data are used. The mass drift is a numerical conservation diagnostic, not mass reduction. The finite outer mass approximates ADM mass given vacuum exterior.

## Reproduction

```
python -m pip install -r requirements.txt
python verify_all.py
python run_r16.py
```

References for the established equations: Gundlach & Martín-García, Critical Phenomena in Gravitational Collapse (massless spherical limit), https://doi.org/10.12942/lrr-2007-5 ; Liebling & Palenzuela, Dynamical Boson Stars (spherical scalar potentials, complex field convention), https://doi.org/10.1007/s41114-023-00043-4 . R1.6 uses a real canonical scalar with the explicit potential convention above.

## Limitations and gate

Restricted to a real canonical scalar with nonnegative quadratic/quartic potential, 0<=mu<=4 and 0<=lambda<=20 in normalized units; compact polynomial initial data, weak fields (sampled C<0.2), short times and spherical symmetry. Couplings are illustrative; no linkage to a measured magnetite or other material interaction. No exact continuous-time error or stability certificate, horizon evolution, spatial nonminimal coupling, charged/electromagnetic sources, nonspherical geometry, dynamic warp creation, cross-platform CI, laboratory measurements, or remote repository modification. All prior outstanding materials, quantum, gravitational, warp and experimental workstreams are retained in RESEARCH_MASTER.md. B01–B04 scientific blockers unchanged. No claim that this model supports gravity shielding, reduced inertial mass or isolated thrust.
