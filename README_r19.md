# MAG-GRAV R1.9 — coupled anisotropic Einstein–Maxwell–scalar evolution

## Scope and gate
R1.8 baseline independently reproduced (407 tests, baseline_r19.txt). R1.9 adds 18 tests (see verification_r19.txt). This is remediation, not permission to proceed to vehicle engineering. The new module combines all three fields in a *homogeneous Bianchi I* benchmark. It does not merge the earlier spherical or periodic spatial PDEs, provide asymptotically flat initial data, or model a material or a vehicle. No global isolated-system energy/momentum or ADM mass is defined by this cosmological ansatz. Conservation here means local covariant stress-energy conservation; density need not be constant as the volume expands.

## Equations and conventions
Use G=c=1, metric signature -+++, rationalized electromagnetic normalization. The action is R/(16 pi) - (grad q)^2/2 - V(q) - f(q) F^2/4, with f=exp(g q) and V=mu^2 q^2/2 + lambda q^4/4. The metric is ds²=-dt²+sum_i exp(2 L_i) dx_i². H_i=dL_i/dt, theta=sum H_i. Parallel electric/magnetic fields along x are described by conserved fluxes D and B (no charges or currents), with densities e=D² exp(-g q-2(L_y+L_z))/2 and b=B² exp(g q-2(L_y+L_z))/2. They have pressures (-e-b,e+b,e+b). The scalar density is p²/2+V, pressure p²/2-V, p=dq/dt. Total rho and P_i are their sums.

Evolution: H_i'=4 pi (rho+2P_i-sum P_j)-theta H_i; q'=p; p'=-theta p-V'(q)+g(e-b). Hamiltonian constraint C=H_x H_y+H_y H_z+H_z H_x-8 pi rho. Exact symbolic identities verify rho'+sum H_i(rho+P_i)=0 and C'=-2 theta C, even off constraint. The latter is not a continuous-time numerical bound. Initial conditions enforce the constraint using trace-free shear. The evolution uses adaptive DOP853 and finite parameter guards.

## Verification
- Exact Minkowski, Kasner vacuum and isotropic stiff scalar solutions.
- Electric/magnetic duality, balanced fluxes, directional anisotropy, scalar activation, uncoupled limit, positive null energy and flux reconstruction.
- Exact symbolic continuity and constraint propagation; independent finite-difference density derivative.
- Independent unreduced covariant Einstein–Maxwell–scalar engine (r11_scalar_action) checks a local numerical jet, including exact Maxwell divergence and closure; electromagnetic field tensor is converted to Gaussian normalization by sqrt(4 pi). This is a local check, not a certificate over the entire solution.
- Tolerance refinement and invalid input rejection. No rigorous global error enclosure.

## Reproduction
From this directory: `python -m pip install -r requirements-tested.txt` in a suitable isolated environment; `python verify_all.py`; `python run_r19.py` produces results_r19.json. Tested environment recorded in verification_r19.txt. Older stage documentation retained as README_r*.md. No external repository changes.

## Results and limitations
See results_r19.json for the illustrative g=1.2, q_initial=0.7 benchmark (all parameters normalized, not measured). At t=1.5, scale factors x=2.99511088, y=z=3.25428965, with max sampled constraint residual 9.44889e-12 and local continuity residual 4.85723e-17. This is homogeneous anisotropic expansion, not a warp bubble, propulsion, or mass reduction. No laboratory experiments, cross-platform CI, general stability guarantee, material coupling, spatial localization, nonminimal coupling in this solver, or general 3D fields. G01/G02/X02 partially advanced; all 14 backlog IDs remain open. B01–B04 scientific blockers unchanged and not counted as implementation limitations.

## References
- https://link.springer.com/article/10.1140/epjc/s10052-019-7411-2 (Bianchi I magnetic anisotropy)
- https://doi.org/10.1103/PhysRevD.98.103512 (scalar-dependent electromagnetic coupling in cosmology)
- https://academic.oup.com/mnras/article/442/3/2331/1047227 (directional Hubble equations)
These support the mathematical framework, not the existence of antigravity.
