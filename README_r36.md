# MAG-GRAV R3.6 — finite source and canonical exterior energy

New independent static spherical model, not a calibrated magnetite theory. R3.5 remains intact. Material order parameter q exists inside r/R<=1 only, with natural zero normal gradient at its surface. Scalar exterior has a positive quadratic mass term and decays at infinity. No time evolution or gravitational backreaction is implemented in this new solver.

## Model and verification

Inside the unit sphere, energy density (normalized) is

    |grad phi|²/2 + D |grad q|²/2 + (m2-g*q)*phi²/2
    + lambda*phi⁴/4 + K*(q-q0)²/2.

Sufficient coercivity: lambda > g²/(2K). Completing the square pointwise proves the bound, since gradient terms are nonnegative. The prescribed equilibrium bias q0 is not the physical cost of preparing a material phase. Outside, the density is (|grad phi|²+m² phi²)/2. Exact exterior phi(x)=phi_s exp[-m(x-1)]/x. Radial material derivative vanishes at x=1; scalar derivative matches -(1+m)*phi_s. Both fields regular at origin. Use u=x*phi and a variational radial grid with scalar and material gradient bond energies; exact exterior eliminated. The transformed interior gradient contains a boundary term which combines with the exterior energy to yield m*u(1)²/2 in the reduced scalar quadratic form. Material q is eliminated by positive definite linear solve; reduced Hessian uses the Schur complement. Positive reduced radial Hessian and positive material Hessian certify discrete local radial stability, not general nonlinear 3D dynamical stability. Near threshold disagreement is rejected. Independent collocation works directly in phi,q. Analytic onset k cot(k)=-m with k²=g*q0-m2; threshold q0=(critical(m)²+m2)/g. Baseline synthetic constants m=1, m2=1,g=8,K=40,D=2,lambda=1; no measured values.

The 512-grid surface is 2.017155304 vs 2.017157021 independent. Material surface 1.550128203 vs 1.550134804. Grid convergence near second order. The stable zero branch and nonzero branch are tested, including the local algebraic material-response limit D=0. Energy minimizer initially stalled at high resolution due to cancellation in the quadratic form, corrected using explicit bond energies and source work. Independent material surface comparison at 256 nodes exceeded 2e-5 absolute tolerance; increased resolution to 512 rather than claiming success at 256. The calculation is static; no causal switching, no physical preparation work, no nonspherical solution. Relative energy can be negative relative to the selected biased reference, not a negative total mass.

## SI normalization and exterior-only budget

Use dimensionless canonical Einstein-frame field chi=phi_c/Mpl, with reduced Planck normalization and bare Einstein-frame G. Static flat weak-field scalar energy density outside the source is c^4/(16*pi*G) [(grad chi)^2+mu^2 chi^2]. Physical conformal metric is A^2 g, with A=exp(beta*chi). Nonrelativistic test-body scalar acceleration at R is a=c² |beta| (1+mu R)|chi_s|/R. Exact exterior integration yields

    E_ext = c^4/(4G) R(1+mu R) chi_s²
          = a² R³/[4G beta²(1+mu R)].

This is positive energy stored in the exterior field only, not a bound on total apparatus mass or net switching energy; interior binding and preparation are unmodelled. At R=0.1 m, mu R=1, a=0.9*9.80665 m/s², beta=1, E_ext=1.45891725e8 J; beta=0.01 gives 1.45891725e12 J. Couplings illustrative and not asserted allowed by experiments. Force decays in space and points radially, so the result does not represent lift or force on the entire source. Source coupling, scalar energy budget and metric must ultimately be obtained from the same material action. Strong-field/screened probes and modified kinetic normalization are outside scope. Mathematical reference for conformal fifth force: https://doi.org/10.1088/0004-637X/779/1/39 (appendix A). No empirical fifth-force constraint newly implemented here.

## Material evidence

`material_markers_r36.json` records measured optical fluences, approximate strains and dynamics from https://doi.org/10.1073/pnas.2316438121 (Results and Fig. 2). The observations support a phase marker, not a scalar-gravity calibration. The two optical runs have different fluences; no direct causal comparison at matched deposited energy. Source reported ~5 nm electron diffraction sensitivity, not optical penetration depth. No laboratory work performed.

## Reproduction

    OPENBLAS_NUM_THREADS=1 python -m unittest -v r36_finite
    OPENBLAS_NUM_THREADS=1 python run_r36.py
    OPENBLAS_NUM_THREADS=1 python verify_all.py

See results_r36.json and regression logs. All 14 CORE workstreams remain open, all B01–B04 scientific blockers unchanged. No external repository integration or cross-platform tests. Next prioritize actual source action/physical material calibration and independent alternative research directions over more uncalibrated solver refinement.

Verification: 740 tests in 40.091 s, process exit 0. 91 inherited Python files byte-identical to R3.5.
