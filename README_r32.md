# MAG-GRAV R3.2 — linear action-to-observable mapping

CORE and R3.1 EXPLORER are preserved. Added `r32_predictions.py`, with 22 targeted unit tests, and `results_r32.json` (72 evaluations of all 12 R3.1 shortlisted parameterizations at six illustrative energy scales). This is an analytical and numerical investigation, not a physical discovery.

## Assumptions and equations
Natural units hbar=c=1; q=phi/M. The action is M_Pl² A(q) R/2 - M²(grad q)²/2 - V(q) - f(q) F²/4, with A=1+aq, f=1+bq, V=M^4(m2 q²/2+lambda q^4/4). All shortlisted a,b=±1/4. Assume a Minkowski vacuum q=0, minimally Jordan-coupled ideal test matter, no electromagnetic binding contribution to the test body's scalar charge, and a prescribed weak static EM invariant (not a self-consistent Maxwell or gravity solution). The Einstein metric is A times the Jordan metric. The canonical kinetic factor at the vacuum is D=M²+3 a² M_Pl²/2. Then d chi/dq=sqrt(D), canonical mass m=sqrt(m2) M²/sqrt(D), matter coupling alpha_m=-a/(2 sqrt(D)), electromagnetic coupling g_em=b/sqrt(D). The unscreened point-mass Yukawa strength relative to bare tensor gravity is 2 M_Pl² alpha_m². These follow from the action, not an independent arbitrary choice of couplings. Treat the standard SI G as the bare tensor reference value for this illustrative numerical conversion; a full experimental inference must distinguish measured and bare G.

For a uniform prescribed invariant u=F²/4 (SI equivalent u_B-u_E) in a sphere radius R, the static linear scalar obeys (Laplacian-m²)chi=S=g_em u. For x=mR, chi(0)=-S R² [1-(1+x)e^-x]/x² and chi(R)=-S R² e^-x(x cosh x-sinh x)/x³. The surface gradient is -chi(R)(1+x)/R. The radial scalar test acceleration is -c² alpha_m times the physical spatial gradient of chi. The exact massless factors are 1/2 and 1/3; the formulas use a small-x series to avoid cancellation. Independent quadrature verifies the shape functions. For a uniform-sign source the radial surface gradient magnitude is bounded by the massless gradient |S|R/3: for every source point the outward radial projection of the gradient of the Green kernel is nonnegative in magnitude, and the massive kernel's gradient is attenuated by (1+md)e^-md<=1. Since |alpha_m g_em|<=|b/a|/(3 M_Pl²), the SI acceleration bound is 8 pi G |u| R |b/a|/(9 c²). It holds for this linearized ideal-test observable, not nonlinear matter screening, arbitrary source geometries, gravitational shielding, or propulsion.

## Results
- 12 parameterizations reduce to six exact sign-equivalence classes under q->-q; at a fixed M four distinct linear predictions remain because the quartic term does not affect the vacuum linearization.
- Six scales: 1 eV, 1 keV, 1 MeV, 1 GeV, 1 TeV and reduced Planck energy. 72 evaluated rows, zero empirical validation.
- A 10 T equivalent invariant and 0.1 m radius gives |u|=3.9788736e7 J/m³. Maximum linear bound 8.251289189e-21 m/s², 8.414e-22 of standard g, about 1.070e21 below the illustrative 0.9g compensation target. Magnetic/electric invariant sign and a*b determine the sign of the test response. A vacuum plane wave has zero invariant; this benchmark is not an optical magnetite excitation model.
- All 72 rows pass a local small-field and quartic scale estimate diagnostic, not a rigorous global linearization certificate. No full matter/EM source, material coupling, nonlinear screening or solution for the Earth's field. For the massless quartic branch a global nonlinear calculation is especially important.
- Unscreened point-body strength is 0.02857 to 1/3 over the selected scales, relative to tensor gravity. For an unscreened universally coupled massless scalar and ideal metric photon propagation, PPN gamma=(1-alpha_Y)/(1+alpha_Y), i.e. gamma-1 about -0.5 to -0.05556 over these scales. The conditional predictions differ greatly from Cassini's reported (2.1±2.3)e-5. This is a warning, not a full exclusion of the nonlinear models: solar background, screening, material sensitivities and nonminimal EM propagation are unmodelled. Eot-Wash's 38.6 micrometre bound is for gravitational-strength interactions and must not be assigned directly to these weaker alpha_Y values. No automated empirical exclusion has been asserted.

## Research strategy
Deprioritize the tested linear vacuum EM mechanism for a vehicle-scale force. Keep the mathematical models as negative benchmarks. Next: phase-dependent microscopic matching, nonlinear environmental response, independent spin/parity-dependent operator families and measurement discrimination. None implies a route around closed-system conservation. No laboratory tests, external repository integration, cross-platform CI, or new physics discovery. CORE's 14 workstreams and B01–B04 remain open.

## Sources for interpretation (not calibration)
- Scalar–tensor conformal transformation: https://www.mdpi.com/2075-4434/2/4/520
- Scalar–tensor fifth forces / screening: https://academic.oup.com/ptep/article/2022/1/013E01/6409145
- Cassini PPN measurement reported in https://link.springer.com/article/10.1007/s41114-025-00059-y
- Lee et al. (2020) inverse-square-law experiment: https://pubmed.ncbi.nlm.nih.gov/32216404/
- Magnetite hidden-state measurements: https://pmc.ncbi.nlm.nih.gov/articles/PMC11214049/

## Reproduction
`OPENBLAS_NUM_THREADS=1 python -m unittest -v r32_predictions`
`OPENBLAS_NUM_THREADS=1 python run_r32.py`
`OPENBLAS_NUM_THREADS=1 python verify_all.py`
See verification_r32_new.txt and verification_r32.txt for test evidence. Small-x cancellation and NumPy scalar JSON serialization defects encountered during development were corrected; the final targeted suite and JSON generation succeeded.

Full combined verification: 663 tests in 152.389 s, OK, exit 0. Single platform. All 82 inherited Python files byte-identical to R3.1.
