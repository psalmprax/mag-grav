# MAG-GRAV R3.5 — local material/scalar dynamics

R3.4's global material coordinate has been replaced in a new, separate toy model by a local field q(x,t). All inherited source files are retained. The model is a periodic 1D spatial continuum discretized by centered differences; normalized c=1. It is not a finite apparatus, a magnetite constitutive law, or a full covariant gravitational action.

## Equations and stability

Let p denote the scalar field (not momentum), v=p_t, w=q_t. The normalized energy density is

    e = (v²+p_x²)/2 + J(w²+c_m² q_x²)/2 + U(p,q)
    U = (m²-g q)p²/2 + lambda p⁴/4 + K(q-q0)²/2.

Euler-Lagrange equations: p_tt=p_xx-(m²-gq)p-lambda p³, and J q_tt=J c_m² q_xx-K(q-q0)+g p²/2. Their principal characteristic speeds are ±1 and ±c_m. The local interaction is derivative-free. This establishes finite propagation speeds for the continuum initial-value problem in its supported smooth regime, not strict compact support for a semi-discrete finite lattice. The latter can have small tails beyond the continuum wavefront. c_m=.35 is manufactured, not a measured material speed. The model has a preferred material frame and no covariant stress-energy or gravitational backreaction.

Completing the square gives

    U = (m²-g q0)p²/2 + (lambda-g²/(2K))p⁴/4
        + K(q-q0-g p²/(2K))²/2.

The implementation requires lambda-g²/(2K)>1e-8, a sufficient boundedness policy; marginal and other models are not certified. Homogeneous equilibria: p²=max(0,(g q0-m²)/(lambda-g²/(2K))), q=q0+g p²/(2K). The nonzero branch has two signs. q0=.7 is above the homogeneous instability threshold .5; the background of that entire periodic domain is unstable at p=0, not just the seeded region. q0=0 is below the threshold. Neither bias nor q is a measured phase fraction.

## Independent local work ledger

Allocate the interaction energy -g q p²/2 to the scalar subsystem. Continuum fluxes F_p=-p_t p_x and F_q=-J c_m² q_t q_x; exchange W=g p² q_t/2. Then e_p,t + F_p,x = -W and e_q,t + F_q,x = W. The material energy and scalar energy separately need not be positive or conserved; the total is bounded under the policy above. In the discrete model, assign half each adjacent bond energy to a site. Face flux uses the average of adjacent velocities times the bond gradient. With these definitions the site balances are exact for the semi-discrete ODE; time integration independently accumulates both fluxes and W. The tests also check the site identities with a centered directional derivative of the independently computed energies. Periodic fluxes telescope. Sampled residuals are not certified global error bounds.

## Reproduction and numerical evidence

Run `OPENBLAS_NUM_THREADS=1 python run_r35.py` to regenerate `results_r35.json` and `python -m unittest -v r35_local` for 17 new tests. `python verify_all.py` runs inherited and new tests. Cases use n=256, L=12, c_m=.35, m²=1, lambda=1, K=4, J=1, g=2; compact smooth seed .02 and initial material perturbation .8 with width 1.5, t=8. Both start with nearly equal Hamiltonian energy referenced to their respective q0, not a common physical preparation energy. Peak scalar amplitudes .02 and .29249848679; final gradients .01899476869 and .06698038220; sampled total energy residuals 9.02e-14 and 9.93e-14. Max site scalar residual 2.071e-13, max site material residual 8.004e-14. Net work into material in biased case -0.08132520792. Independent uncoupled Fourier mode matches the discrete dispersion relation; continuum frequency error decreases by approximately four per doubling of grid size. No convergence certification for all nonlinear trajectories.

## Conditional observable, not a gravity prediction

For an assumed weak conformal test-body metric with A=exp(beta*field_scale*p), the additional nonrelativistic acceleration of a stationary small test body is -c² beta*field_scale (dp/dx_normalized)/length_m. This is a separate phenomenological probe, not the gravitational field sourced by the solved model. It neglects the source's recoil, gravitational backreaction, the probe's backreaction, ordinary gravity, and the mechanism linking beta to the material or action. For length=.1 m and arbitrary beta*field_scale=1e-18 the final peak gradient of the biased case gives .0601989654 m/s². To reach .9g at that same gradient requires |beta*field_scale|=1.46613566e-16. These numbers are conditional sensitivity/required-coupling calculations, NOT evidence that either coupling is realizable or consistent with observations. No physical energy normalization or comparison to R3.2 is justified. The conformal probe does not predict isolated whole-body propulsion, actual inertial mass reduction or gravitational shielding.

## Open limitations

Periodic planar geometry, arbitrary dimensionless material constants and bias, no measured magnetite mapping, no activation preparation work or external heat/electromagnetic control, no momentum/complete apparatus ledger, no spatially finite source or exterior solution, no gravitational backreaction or covariant material action, no empirically constrained coupling, no rigorous nonlinear error bound, no laboratory or cross-platform validation. The 14 CORE and seven EXPLORER areas remain open; B01–B04 scientific blockers unchanged. No external repositories modified. Next: finite localized source with exterior field, physical constitutive data, source-to-probe action and experimental constraints; compare against ordinary thermal/magnetic forces before making claims.

Nonlinear biased-case grid check at t=8: central field values for n=64,128,256,512 are .237937583225, .238954950168, .239193448535, .239253042456. Successive difference ratios 4.266 and 4.002 support approximately second-order convergence for this sampled observable, not all trajectories. Combined regression: 724 tests passed in 69.650 s, exit 0. All 89 inherited Python files byte-identical to R3.4 archive.
