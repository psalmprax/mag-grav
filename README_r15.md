# MAG-GRAV R1.5 — constrained spherical Einstein–scalar evolution

R1.4 baseline independently reproduced: 334 passing tests. R1.5: 354 passing tests (20 additions). See verification_r15.txt. The archive retains previous modules and documents. All 14 backlog workstreams remain open; B01–B04 scientific blockers unchanged. No vehicle progression.

## New implementation

`r15_spherical.py` couples a minimally coupled massless scalar to its spherical polar-areal metric on each Runge–Kutta stage. In normalized geometrized units G=c=1 and with the initial compact support radius as the length scale, the metric is `ds²=-alpha² dt²+a² dr²+r² dOmega²`. Define `C=2m/r`, `v=alpha/a`, `P=q_t/v`, `D=q_r`. The constraints and evolution used are:

- `m_r=2 pi r² (1-C)(P²+D²)` and `a=(1-C)^(-1/2)`.
- `d log(v)/dr=C/[r(1-C)]` with exterior Schwarzschild time normalization `v(R)=1-C(R)`.
- `q_t=v P`, `P_t=r^(-2) d_r(r² v D)`.
- Independent mass flux identity `m_t=4 pi r² v (1-C) P D`.

The mass equation is linear for fixed matter data and is integrated with a piecewise-constant midpoint integrating factor. The equivalent relation `d log(v/(1-C))/dr=4 pi r(P²+D²)` reuses this integrating factor and gives exact discrete vacuum exterior lapse normalization. The earlier trapezoidal lapse integration failed a tighter exterior benchmark and was replaced, not accepted as-is. The matter solver uses second-order radial shell divergence, a regular central half-cell, and RK4 time stepping. The radial constraint tests use independent centered derivative estimates on refined grids; a preliminary too-tight coarse-grid test was replaced by a convergence test plus a fine-grid absolute threshold, both passed.

Reference: Gundlach & Martín-García, *Critical Phenomena in Gravitational Collapse*, Living Reviews in Relativity (2007), spherical massless scalar equations, https://doi.org/10.12942/lrr-2007-5 . The implementation is a restricted educational/research numerical model of that established system, not a new theory.

## Reproduction

```
python -m pip install -r requirements.txt
python verify_all.py
python run_r15.py
```

See `results_r15.json` for four-resolution benchmark results. Spatial field differences and mass/flux residuals decrease approximately quadratically. Tests independently compare R1.4 initial-data integration, exact flat radial-wave limit, exterior vacuum metric, mass conservation, interior flux balance, spatial and temporal refinement, spherical origin, amplitude sign symmetry, invalid data and compactness rejection. These are synthetic mathematical benchmarks, not experimental measurements. The mass at the finite outer boundary is an approximation to the ADM mass under the assumed vacuum exterior; the reported drift is not exact discrete conservation.

## Limitations and gate

Supported scope: time-symmetric compact polynomial initial data, massless canonical scalar, spherical symmetry, finite grid, weak fields (sampled C<0.2), early time with outer buffer monitored. No proof of general numerical stability, continuous-time compactness, exact boundary isolation or global error bounds. No horizon evolution, nonminimal dynamics, massive scalar evolution, electromagnetic evolution, calibrated material source, nonspherical geometry or directional propulsion. Numerical field energy can propagate beyond the initial support; flux must be counted across a proposed vehicle boundary. Spherical symmetry precludes directed thrust. The new model does not demonstrate gravity shielding or actual mass reduction. No laboratory work, external repo modification or cross-platform CI. All remaining M/Q/G/W/X workstream acceptance criteria remain in RESEARCH_MASTER.md. Continue remediation, not vehicle engineering.
