# MAG-GRAV R0.8 — multimaterial and restricted warp-source diagnostics

Start with [RESEARCH_MASTER.md](RESEARCH_MASTER.md) for all research directions, material candidates, evidence, constraints, limitations, blockers and next tasks. This is a local research prototype, not a working propulsion mechanism. No remote repository modified.

## Reproduction
Python 3.10+ and requirements.txt; exact tested versions and 174-test transcript in verification_r08.txt. R0.7 baseline independently passed 152 tests. R0.8 adds 22 tests.

```sh
python -m pip install -r requirements.txt
python -m unittest -v r01_consistency r02_verifier r03_spin_diagnostics r04_dynamics r04_inference r04_quantum r04_gravity r05_nv r05_screen r05_manybody r05_measurement r05_resonance r06_openquantum r06_nv_kinetics r06_magnetite r06_closed r07_trimeron r07_field r07_certificate r07_warp r08_materials r08_laminate r08_geometry
python run_r08.py > results_r08.json
```

## New functionality
- r08_materials.py: extensible qualitative 14-entry registry, 91 unique unordered pairs with 22 tagged by heuristic mechanisms. Missing references are explicitly empty. No material-specific coefficient estimation, geometry ranking or gravity predictions.
- r08_laminate.py: illustrative dimensionless nonlinear common-strain, fixed-control energy model. For layer fractions f_i, weighted elastic stiffness C, quartic B, piezoelectric P, piezomagnetic M and direct cross term A, stationarity is C*s+B*s³=P*E+M*H. Strict convexity (C>0,B>=0) gives a unique equilibrium. Mixed response A+P*M/(C+3B*s²) verified against finite differences and reciprocity. Example cross response 0.1447929386 at E=.4,H=.8, zero residual within numerical accuracy; not a measured magnetite/ZnO coefficient. The fixed-field energy omits uncoupled dielectric/magnetic terms, layer order, interfaces and Maxwell boundary conditions; it is not a complete constitutive or dynamic model.
- r08_geometry.py: analytic Cauchy–Schwarz bound for monotone or nonmonotone absolutely continuous radial shapes f(R)=1,f(R+d)=0 in the R0.7 prescribed metric. Integral I=∫r² f'² dr >= 1/(∫dr/r²)=R(R+d)/d. Equality f' proportional to -1/r² violates smooth endpoint matching to the constant regions; the bound is an infimum approached with tapering f'=-C*t(u)/r², not a generally attained smooth minimum. A smoothstep taper produces C2 matched profiles. At R=2m,d=.5m,v=100m/s, quintic magnitude 1.62494467e31 J; edge fraction .001 gives 1.12301409e31 J (30.889% reduction), analytic lower bound 1.12215910e31 J. Sharper tapers can increase derivatives and stresses; no curvature/stress limits imposed. This is a negative Eulerian energy volume integral, not ADM mass, fuel or universal warp bound. Local quintic density is independently integrated and checked against R0.7.
- Vacuum Maxwell stress-energy tensor in local orthonormal coordinates (-,+,+,+), x0=ct. T00=(eps0 E²+B²/mu0)/2>=0, T0i=-S_i/c and spatial stress T_ij=T00 δ_ij-eps0 E_i E_j-B_i B_j/mu0. Nonnegative density analytically excludes classical vacuum EM alone as a source of the negative Eulerian density in the original Alcubierre wall. Trace and sampled null contractions tested; not a general matter source solver or universal gravity no-go proof. Positive density is not sufficient for compatibility. No field configuration or matter model has been shown to generate the optimized geometry.

## Limitations and scientific blockers
See master backlog M01–X02. R0.8 does not implement full material models, geometry optimization with stress constraints, realistic interface conditions, coupled GR evolution, full covariant discovery or laboratory verification. Inherited numerical hardening and cross-platform tests remain outstanding; no claim of limitation-free code. Scientific blockers B01–B04 separately remain open. No experiment or external GitHub modification has been performed. All example coefficients and synthetic data are explicitly illustrative; all test results are mathematical/software validation only.
