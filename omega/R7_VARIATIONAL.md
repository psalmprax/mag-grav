# OMEGA R7 — variational interaction discovery and experiment discrimination

R6 exact-head unified regression passed (65a29e8c527dc64a6ffe11d81c86c2924108e85b, run 50039060976). Existing engines preserved. R7 is a bounded conservative-model search, not evidence of a new force or gravity modification.

## Joint force-law discovery

Generate Laurent monomials r^n s^m, n=-3..2, m=0..2, exclude constant (gauge). Fixed normalized Newtonian reference -1/r; enumerate all supports with zero to three nonzero correction coefficients (834 structures). Normalized domain r>0, 0<=s<=1. Fit radial and activation conjugate forces simultaneously by exact rational elimination. The full-column-rank requirement avoids unidentifiable fits; no noisy fit or interval treatment in this new solver. Existing R5 interval solver retained. At most 32 records per partition, 128-bit input rational limits. SHA-256 digest binds ordered training rows. Held-out observations not provided to proposer. Recompute proposal and independently differentiate/substitute with SymPy; require declared lab/condition disjointness. No claim that labels authenticate independent measurements.

## Synthetic benchmark and local equilibrium

Nine training conditions, three unseen force conditions. Target fixture gives normalized forces -1/r^2+2s/r^3 and -1/r^2-6s+4. Target equation not passed to generator. Only one support survives training and all holdout conditions: u=-1/r+s/r^2+3s^2-4s. Both force components replay exactly and mixed partials agree by construction. Inconsistent holdout rejected, tampered proposal rejected. Explicit Newtonian-only null candidate also supported; separate synthetic control confirms it on holdout. This is recovery of a preselected synthetic target, not a discovery of unknown physics.

At r=1,s=1/2 the gradient is zero, Hessian [[1,-2],[-2,6]], determinant 2, relaxed radial stiffness 1/3. Strict local minimum of the two-coordinate potential only; no physical material coupling or 3D altitude stability. Newtonian baseline is a normalized reference term, not a calibrated Earth source law; r is a positive separation, not a specified altitude. No actual source identified.

Dimensionally explicit embedding uses U=E*u((z2-z1)/L,s), E in J, L in m, T=(m1*v1^2+m2*v2^2+J*w^2)/2 with J in J s^2 and w=ds/dt. Lagrangian T-U and energy T+U generated. Translation invariance gives equal/opposite forces exactly, not isolated thrust. Positive scales prescribed, not fitted; no general dimensional type checker, field dynamics, causal theory, energy reservoir or relativistic extended-body coupling.

Unseen synthetic trajectory starts (r,s)=(1.02,.49), zero velocities, unit normalized inertias, times 0..5 with 101 samples. Recovered potential differentiated by SymPy versus fixture force formula, both integrated by solve_ivp. State agreement tested atol=1e-9, rtol=1e-8; recovered trajectory energy drift below 1e-9 normalized units. Same numerical integrator for both, not independently measured trajectory or verified numerical enclosure.

## Experimental discrimination

Rank finite candidate/condition grids using minimum pairwise infinity-norm separation of normalized conjugate-force vectors. At most 16 candidates and 64 conditions. Equal componentwise absolute error bound specified in normalized coordinates; disjoint boxes require separation >2*error. Example null versus recovered model at r=1,s=.5 separation 1 and at r=2,s=.5 separation 3/4; both distinguishable with declared synthetic error .1. Identical candidates cannot be distinguished. No calibrated noise, feasibility constraints, measured data or laboratory procedure.

## Verification

Eight targeted local tests passed in 0.611 s, Python/SymPy/SciPy. Initial measurement-plan expectation in test was corrected: r=1 precedes r=2. Source/test blob identity checked before push. Unified runner adds eight tests (66 OMEGA cases). R7 full CI separate. Remaining implementation limitations: larger and nonpolynomial variational grammar, interval fitting jointly across conjugate forces, calibrated units/scales and source laws, independent integrators/verified bounds, experimental data, differential/tensor/relativistic field actions, live APEDP/SCIENTIA-X/AXIOM-GTC adapters. No scientific blocker closed, no claim of superiority or actual antigravity. No stage merge.
