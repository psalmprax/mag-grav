# MAG-GRAV R4.1 — disformal and coupled-mode screening

Preserves R4.0; new module `r41_derivative.py`. This release is theoretical screening, not an actual TR-3B reconstruction, material calibration or propulsion design.

## Reproduction

`OPENBLAS_NUM_THREADS=1 python -m unittest -v r41_derivative`

`OPENBLAS_NUM_THREADS=1 python -c 'import json,r41_derivative as r; print(json.dumps(r.benchmark(),indent=2,allow_nan=False))'`

`OPENBLAS_NUM_THREADS=1 python verify_all.py` (all modules).

## Models and derivations

All quantities in the new module are normalized (c=1); no SI mapping is supplied.

1. Constant coefficient disformal metric gtilde=C eta+D p p^T, p a constant covector, X=p^T eta p. C>0 and delta=1+DX/C>0 ensure same Lorentzian inertia by continuous rank-one deformation. determinant ratio=C^4 delta. Inverse=(eta-(D/C)/delta (eta p)(eta p)^T)/C. D>=0 gives nested matter causal cone: for any matter-null vector v, eta(v,v)=-(D/C)(p.v)^2. D<0 with nonzero p fails this conservative cone policy, not a universal proof of inconsistency. Constant metric is flat; homogeneous timelike p=(1,0,0,0), C=1 gives matter coordinate null speed sqrt(1-D). Near degeneracy rejected; no dynamical or derivative-dependent transformation invertibility theorem claimed. Reference: https://doi.org/10.1093/ptep/ptab151 (general derivative transformation context).
2. Frozen diagonal T=(rho,p1,p2,p3) in the kinetic action -1/2 (eta-dT) dphi dphi. K=1+d rho, G_i=1-d p_i, require all positive. Characteristic speeds squared G_i/K. This is a fixed-background principal-symbol test only; no coupled matter stability or experimental viability established. Superluminal relative to background is flagged, not a universal acausality proof.
3. Linear H q_tt-H laplacian q+M q=b J, positive definite H and positive semidefinite M (mass squared). Generalized eigenproblem M V=H V diag(m_j^2), V^T H V=I. Probe a^T q; A=V^T a and B=V^T b. Static response sum A_j B_j/(k²+m_j²), direct solve checked. Cauchy bound is sqrt(sum A²/den * sum B²/den). For H=I, M=diag(1,9), a=(1,1), b=(1,-1), a^T H^-1 b=0 yet response=8/((k²+1)(k²+9)), nonzero at finite k. Point-source kernel=(exp(-r)-exp(-3r))/(4 pi r), r>0. Cancellation only of leading high-k term; not a new force or gravity shielding. No general bound on EM couplings claimed. Floating-point near-cancellation and extreme-scale conditioning remain limitations.
4. Initially resting driven mode q_j''+f_j² q_j=B_j cos(omega t), f_j²=m_j²+k². Exact finite-time solution q_j=B_j t²/2 sinc((f_j+omega)t/2) sinc((f_j-omega)t/2), sinc(x)=sin(x)/x. On resonance q_j=B_j t sin(f_j t)/(2 f_j) for f_j>0. Independent DOP853 evolution integrates external work W'=b^T qdot cos(omega t), E=1/2(qdot^T H qdot+q^T(M+k²H)q). E=W for zero initial state. For positive modal frequencies |a^T q|² <= 2 E sum A_j²/f_j². No finite bound supplied for zero frequency. This is an externally driven undamped linear model, not an isolated apparatus; finite reservoir, damping and nonlinear saturation absent.

## Evidence and status

`results_r41.json` contains seven static response cases, five radial cases, five driven cases, seven metric cases and six medium cases. Independent static direct solves agree to floating-point accuracy on the listed cases. Maximum drive state error 1.484e-11; maximum external work discrepancy 3.212e-12 (normalized units). At t=40, probe=15.0874, stored energy=195.262, independent work=195.262, energy amplitude bound=20.8306. No conversion to gravitational force without a self-consistent calibrated source/probe action.

R4.0 baseline rerun 826 tests, new module 22 tests; both logs report OK and captured exit 0. These are separate runs, not a combined R4.1 run. No lab, external repo or cross-platform changes. All 14 CORE workstreams and B01–B04 remain open. Next: finite-source dynamic matter/field coupling with explicit energy reservoir and experimentally scoped constraints; no optimization of uncalibrated coupling toward vehicle performance.
