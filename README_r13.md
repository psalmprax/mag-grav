# MAG-GRAV R1.3 — source-driven scalar cosmology and integrated null-curvature screening

## Scope and reproducibility
R1.2 baseline: 283 tests passed independently (`baseline_r13.txt`). R1.3: 306 tests passed (23 added). Run `python verify_all.py` and `python run_r13.py` in the extracted directory with the dependencies in requirements-tested.txt. Results are in results_r13.json; regression output in verification_r13.txt. No experimental data, external repository modifications or platform matrix verification.

## Source-driven evolution (G01, G02, W02 partial)
`r13_evolution.py` implements the homogeneous spatially flat FLRW reduction of the R1.2 Jordan-frame action, with G=c=1, F=0, A=1+xi*phi^2, V=V0+m2*phi^2/2 and finite nonnegative coefficients. For v=phi_dot, H=a_dot/a, evolve phi,v,H,log(a). The Friedmann constraint C=3 A H^2+3 H A' v-8 pi (v^2/2+V)=0 determines the initial expanding or contracting branch. The two equations solved for H_dot and v_dot are:

- 2 A H_dot+A' v_dot=-(8 pi+A'') v^2+H A' v.
- v_dot-3 A' H_dot/(8 pi)=-3 H v-V'+3 A' H^2/(4 pi).

The symbolic off-shell identity C_dot=3 H r1-8 pi v r2, with residuals r1,r2 defined by these equations, proves propagation for exact solutions. Numerical residuals are sampled, not rigorously bounded over all continuous time. Independent checks: flat vacuum, expanding/contracting massless scalar analytic solution, de Sitter, and an exact nonminimal constant-scalar de Sitter solution checked with R1.2's covariant verifier. The integration uses DOP853; tighter tolerance improves observed convergence. The tight solution is a reference, not a certified exact numerical solution. The example uses xi=2,m2=0.4,V0=0.01, phi0=0.2,v0=0.3 and time interval [0,3] in normalized units. Max constraint residual at rtol=1e-12 was 1.454e-12. This is a cosmology benchmark, not a spatially localized vehicle or an Einstein–Maxwell–material solver. No EM field, arbitrary A/V, perturbation stability or global evolution is provided. Literature context: https://doi.org/10.1140/epjc/s10052-022-10124-3 (scalar–tensor FLRW dynamics). Equations above derived from R1.2 action.

## Integrated null curvature (G02, W01 partial)
`r13_null.py` verifies an identity derived from R1.2. Along an affinely parametrized null geodesic with tangent k, assume A>0 and smooth, and the R1.2 field equations. Then A Rkk=8 pi Tkk + A'', with primes here denoting affine-parameter differentiation. Integrate:

    integral Rkk dl = 8 pi integral Tkk/A dl + [A'/A] + integral (A'/A)^2 dl.

If Tkk>=0 and the boundary term is nonnegative, the integrated null curvature cannot be negative. If A is constant near both ends, that boundary term is zero. This applies to the specific scalar–tensor field equations and hypotheses, not all gravity theories, all warp geometries or all types of shielding. The code accepts rational polynomial A,T profiles on rational finite intervals, proves signs conservatively with exact interval subdivision and computes the integrals with adaptive floating-point quadrature. A failed sign test means not certified, not necessarily false. Numerical error estimates are not rigorous enclosures. A=1+l^2(1-l)^2, T=0 on [0,1] gives curvature integral 0.01795618, zero endpoint term, with identity residual 9.02e-17. A=2-l^2 gives negative integrated curvature -1.24645048 because its boundary term is -2; it fails the nonnegative-integral certificate. These profiles are not complete spacetime solutions; they are tests of a conditional necessary relation. Quadrature warnings and nonfinite outputs are rejected. Fixed JSON serialization of SymPy BooleanTrue discovered during result generation and added regression.

## Release gate
All 14 implementation IDs in RESEARCH_MASTER.md remain open. R1.3 partially advances G01, G02, W01, W02, X02; no claim of completion. M01–M06, Q01–Q02, X01 and full X02 remain unresolved, as do general spatially varying dynamics, global source compatibility, discovery and rigorous error bounds. Scientific blockers B01–B04 are distinct and unchanged. Do not advance to vehicle engineering. Strict isolation, conservation and independently reproduced physical evidence are mandatory. No claimed gravity/inertia modulation or isolated propulsion.
