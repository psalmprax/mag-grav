# DMCE R0.7 — reciprocal dynamic material coupling

First linear biased lumped transducer model. Synthetic parameters, not fitted to Galfenol, BaTiO3, BiFeO3 or a fabricated laminate. No exterior force or gravity coupling. Preserves prior EDFI and Q-CERT.

Coordinates q=(coil charge C, mechanical displacement m, piezo circuit charge C). M=diag(L,m,Lp), D=diag(R,b,Rp), K=diag(1/Ccoil,k,1/Cpiezo) with symmetric piezo stiffness cross term beta. G has G01=alpha,G10=-alpha; biased magnetic transducer force alpha I, back emf alpha v. Reciprocal power conversion in the sense of equal and opposite energy transfer; does not assert symmetric transfer matrix at fixed magnetic bias. Equation M q''+(D+G)q'+K q=f, f=(drive voltage, generalized mechanical force, piezo voltage). Positive diagonal parameters and beta^2<k/Cpiezo ensure positive stored energy. G skew means zero net work. E=(v^T M v+q^T K q)/2; dE/dt=f^T v-v^T D v. Frequency-domain response uses diagonally scaled complex linear solve; peak phasors and mean real power. Midpoint integration satisfies the discrete quadratic energy identity for prescribed midpoint drive. Heat here is dissipated energy only, not a temperature field.

## Synthetic benchmark

example() uses L=.01 H, m=.02 kg, Lp=.1 H, R=1 ohm, b=.1 N s/m, Rp=100 ohm, coil inverse capacitance=1e4 F^-1, stiffness=2e4 N/m, piezo inverse capacitance=1e6 F^-1, alpha=2 N/A, beta=2e4 N/C. No actual material geometry, electrical safety or strain validity implied. Drive peak 1 V on coil only. Sample 500..3500 rad/s in 1 rad/s increments (3001 points). Maximum sampled displacement 0.7982 mm at 933 rad/s; input .4127795 W, piezo circuit dissipation .01316962 W (~3.19%). Maximum sampled piezo dissipation/input fraction 31.52% at 989 rad/s; input .01790291 W, piezo dissipation .00564238 W, displacement .48743 mm. These are distinct objectives; piezo resistor dissipation is not stored/recovered energy or net useful output unless modeled as a load. No continuous optimum certificate. No source-to-exterior conversion improvement established.

At 1000 rad/s input .0232690125 W, coil loss .0061728395 W, mechanical dissipation .0114908704 W, piezo resistor loss .0056053026 W. Sum equals input. All power supplied by external drive in model; no energy generation. The generalized mechanical coordinate is internal deformation, not center-of-mass motion.

## Verification

8 local tests passed in 0.136 s. Uncoupled closed form, coupled transfer, independent cycle averages over 2048 points, drive scaling, 2000 driven and 100 free midpoint steps, second-order convergence, invalid domains, 100 frequency passivity checks. Exact source and test Git blob match required before push. Full CI separately verified. No calibrated constitutive tensors, nonlinear saturation, finite geometry, explicit thermal state, independent full Maxwell/mechanical solver or physical experiment.

Next: connect deformation-dependent external field with reciprocal backreaction and momentum ledger; calibrated material tensors and bias, thermal state, finite geometry and force/weight controls. No scientific blocker closed.
