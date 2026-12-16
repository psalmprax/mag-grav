# MAG-GRAV R2.5 — mechanically bound enclosure and stress accounting

## Scope
R2.5 retains all R2.4 research code. It adds `r25_bound.py`, a finite two-mirror, single-photon (or vacuum) benchmark with an instantaneous Hooke spring in one preferred inertial frame. Each mirror's momentum is integrated independently between exact R2.4 reflection events. It also adds a **separate stationary continuum stress ledger**. These two models are not a fully relativistic dynamic elastic continuum and are not integrated with the gravitational solvers. No measured material parameters, hardware tests, external repository modifications or vehicle engineering.

## Equations and verification
With c=1, L=x_R-x_L, U=k(L-L0)^2/2, F=k(L-L0), the Hamiltonian is H=sqrt(m_L^2+p_L^2)+sqrt(m_R^2+p_R^2)+E_photon+U. Between impacts, dp_L/dt=F and dp_R/dt=-F; dx_i/dt=p_i/sqrt(m_i^2+p_i^2). At impacts the original relativistic elastic reflection conserves the particle energy and momentum, and L is continuous. The solver uses DOP853 with event termination and exact reflection; event detection is not a rigorously certified root isolation method. One photon only; simultaneous multi-photon impacts are not supported. Contact, event budget exhaustion and unsupported states are rejected. Fixed tolerances and sampled velocity guard (|v|<0.95) are not a global stability certificate. A regression prevents premature reflection for an initial photon very near but not at a wall. 

### Why energy and momentum are insufficient
Place the instantaneous spring energy at the midpoint X_m=(x_L+x_R)/2 as a bookkeeping convention. With E total energy and P total momentum, the energy moment Q=E X_E obeys

    dQ/dt = P + (U-F L)(v_L+v_R)/2.

Derivation: the two mirror energy derivatives are F v_L and -F v_R; spring energy derivative is F(v_R-v_L). The weighted force terms are F v_L(x_L-X_m)-F v_R(x_R-X_m)=-FL(v_L+v_R)/2. Midpoint energy advection adds U(v_L+v_R)/2. Photon reflection preserves Q at a common position. The extra term is a model/localization defect, not anomalous propulsion. Its integral is tracked as an independent ODE variable; subtracting it from the center-of-energy residual verifies the derived identity, not physical Lorentz covariance. The spring action lacks causal stress propagation. It is not a physical closed relativistic stress-energy tensor.

### Stationary stress ledger
For a standing radiation population with adiabatic invariant J, U_rad=J/L, equilibrium k(L-L0)=J/L^2. The potential U_el+J/L is strictly convex for J>=0 and k>0. The integrated longitudinal radiation stress is S_rad=U_rad; supporting tensile stress is S_mat=-FL. At equilibrium these cancel. Support rest plus elastic energy must be >= |S_mat| (integrated inequality only). For a static sector with zero rest-frame flux, integrated boosted energy and momentum under a frame boost +v are E'=gamma(E+v^2 S), P'=-gamma v(E+S). Volume contraction is included. This is the stationary 1D version of the Laue stress cancellation, not a proof of local material admissibility or dynamical covariance. Omitting supporting stress changes the apparent four-momentum. Reference: M. Janssen, *Drawing the line between kinematics and dynamics in special relativity*, DOI 10.1016/j.shpsb.2008.06.004 (see discussion of Laue's theorem); https://doi.org/10.1016/j.shpsb.2008.06.004.

## Reproduction
From this directory, install `requirements-tested.txt` in a suitable isolated environment, then:

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest -v r25_bound
OPENBLAS_NUM_THREADS=1 python run_r25.py
OPENBLAS_NUM_THREADS=1 python verify_all.py
```

Evidence: `results_r25.json`, `verification_r25_new.txt`, `verification_r25.txt`. 20 new test cases: free R2.4 limit, energy/momentum, bounded length for the reference run, nonzero model defect and corrected identity, zero-momentum case, vacuum symmetry and equilibrium, linear small oscillation, endpoint/initial/near-wall events, contact and budget rejection, controls, static force balance, static boost, missing stress, support rejection, zero radiation and invariant mass. The reference bound model has max center defect ~0.000513 at zero total momentum; tightening solver tolerance leaves it unchanged while numerical energy error decreases. This is a structural deficiency of the preferred-frame model. The static radiation/support ledger restores four-momentum transformation, within rounding, in its restricted equilibrium case.

## Outstanding limitations and acceptance gate
All 14 master implementation workstreams remain open. R2.5 advances M05 and X02 only; G01/G02/W02 etc remain pending. A causal elastic material continuum, local stress-energy conservation, arbitrary polarization/coherent radiation in moving geometry, physical material calibration, independent platform testing, rigorous numerical bounds, and localized field–matter–gravity integration are not implemented. Do not treat this model as proof of isolated propulsion or gravity control. B01–B04 scientific blockers unchanged, separate from software limitations. Do not advance to vehicle engineering.

## Completed combined verification
533/533 tests passed in one run (513 inherited + 20 new), 38.198 s, exit 0. See `verification_r25.txt` and `verification_r25.exit`. Single environment only.
