# MAG-GRAV R1.7 — spatial nonminimal scalar–tensor evolution

R1.6 baseline independently rerun: 374 passing tests. R1.7 adds 15 regression tests. See verification_r17.txt for the full run. All 14 master backlog workstreams remain open; scientific blockers B01–B04 are unchanged. No vehicle progression.

## Exact restricted model

`r17_frames.py` extends the existing spherical evolution through an exact invertible conformal/field transformation, not a new Jordan-frame discretization. In geometrized units G=c=1, Jordan action density is `A(phi) R_J/(16 pi) - (grad phi)^2/2 - U(phi)`. Define the Einstein-frame scalar chi, beta with |beta|<=1, and `c0=1-3 beta²/(4 pi)>0`. Use

- `phi=sqrt(c0) expm1(beta chi)/beta` (continuous beta=0 limit).
- `A(phi)=(1+beta phi/sqrt(c0))²=exp(2 beta chi)` on the positive branch.
- `g_E=A g_J`, `U(phi)=A² V(chi)`, `V=mu² chi²/2+lambda chi⁴/4`.
- `K(phi)=1/A+3 (A_phi/A)²/(16 pi)`; `K (dphi/dchi)²=1`.

The transformed vacuum scalar action is exactly canonical Einstein–Klein–Gordon up to a boundary term. The existing R1.6 solver evolves chi and g_E; `evolve_frames` transforms the final slice to Jordan fields, lapse, radial metric coefficient and areal radius. Initial amplitude refers to chi, not a fixed physical Jordan material configuration. The coupling family and illustrative beta are not inferred from material data. No electromagnetic, ordinary matter or external Earth field is present. The parameter choices deliberately admit an analytic invertible transformation; they do not represent every scalar–tensor theory.

## Local mass versus total mass

With Einstein areal coordinate r, metric lapse alpha and radial coefficient a, `R_J=r exp(-beta chi)`, `alpha_J=alpha exp(-beta chi)`, `a_J=a exp(-beta chi)`. The geometric Misner–Sharp mass is `M_J=R_J [1+(R_J,t/alpha_J)²-(R_J,r/a_J)²]/2`. In expanded form, `2 M_J/R_J=C+(1-C)[2 beta r D-(beta r D)²+(beta r P)²]` with `C=2m_E/r`, `D=chi_r`, `P=chi_t/(alpha/a)`. The expansion avoids cancellation. This is a geometric quasilocal quantity, not a universally defined physical energy in modified gravity. In the compact vacuum exterior chi=0 and the two metrics and masses coincide; the exterior mass approximates ADM mass. A negative interior geometric mass parameter therefore does NOT imply negative rest mass, gravity shielding, reduced total inertia, or isolated thrust.

## Verification

- Exact symbolic nonminimal FLRW benchmark, independently tested against R1.2 Jordan equations: Einstein metric `diag(-1,t^(2/3),t^(2/3),t^(2/3))`, chi=log(t)/sqrt(12 pi), beta=sqrt(12 pi)/8, U=0. Jordan metric is multiplied by t^(-1/4); Einstein and scalar residuals exactly zero for t>0.
- Independent spatial Jordan Hamiltonian constraint on time-symmetric initial data: `A R^(3)_J/2=8 pi rho+Delta_J A`. Compute intrinsic scalar curvature directly from radial metric and areal radius, not from the Einstein constraint. Sample away from center and outer boundary. For 200,400,800,1600 cells the max absolute residual is 0.00336646,0.00101146,0.00027800,0.00007293 in normalized units. This is numerical convergence evidence, not a rigorous continuum certificate.
- Test canonical kinetic identity, potential and derivative, scalar round trips including tiny beta, minimal and vacuum limits, exterior matching, sign symmetry, derivative checks, invariant local mass formula, and invalid parameter rejection.
- The first test run found a roundoff-level discrepancy (2.17e-19) when recomputing mass in the minimal limit; replaced inappropriate bitwise equality with a tight relative tolerance. Stable expm1/log1p ratios handle tiny beta without a direct division by beta.

## Synthetic result

For chi amplitude 0.04, beta=1, mu=2, lambda=10 and 400 cells, initial A ranges from 1 to 1.0832871; minimum interior Jordan geometric mass is -0.0189501 while both exterior masses are +0.00397681. At t=0.6 both exterior masses are +0.00397633; maximum outer numerical drift over the evolution is 6.82007e-7. The local values and outer drift are not physical mass reduction. No material mechanism or independent laboratory data were used. See results_r17.json.

## Reproduction

```
python -m pip install -r requirements.txt
python verify_all.py
python run_r17.py
```

References for the established frame transformation: https://doi.org/10.1140/epjc/s10052-023-11619-3 and https://doi.org/10.1140/epjc/s10052-025-14447-9 . Our restricted coupling choice and numerical benchmarks are explicitly specified above.

## Limitations

Restricted exact frame-equivalent family, inherited weak-field/short-time spherical solver and compact initial data; no independent Jordan time integrator or full dynamical Jordan residual certificate, no generic nonminimal coupling solver, Maxwell or material dynamics, external gravity, general stability/global error bounds, nonspherical geometry, laboratory calibration, cross-platform CI, or external repository modification. G01/G02/W02/X02 partially advanced; no backlog closure. B01–B04 unchanged.
