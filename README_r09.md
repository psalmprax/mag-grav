# MAG-GRAV R0.9 — inverse geometry and material constitutive verification

Research software only; no laboratory result or gravity-control mechanism. See RESEARCH_MASTER.md for the full program and outstanding backlog. R0.8 baseline independently rerun: 174 tests passed. R0.9: 200 tests passed (26 additions), Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. No external repository was modified.

## Reproduction
From this directory on a shell with Python installed:
```sh
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python -m unittest -v $(ls r[0-9][0-9]_*.py | sed 's/\.py$//')
python run_r09.py > results_r09.json
```
See verification_r09.txt for actual execution. Historical READMEs describe older releases. This package has not been tested on all supported platforms or dependency versions.

## New modules
- `r09_piezo.py`: SI linear, longitudinal, laterally clamped dielectric constitutive equations T=C*S-e*E, D=e*S+eps*E. Uniform axial traction and displacement field across ideal interfaces, voltage drop V=sum(t*E). Either voltage or displacement control. Stored energy per area U=sum(t*(C*S²+eps*E²)/2); tests verify work identity 2U=T*elongation+D*V, reciprocity, splitting, polarity and open-circuit stiffening. ZnO parameters from Table 2 of https://doi.org/10.3390/s100201232 (published FEM inputs, not our measured calibration): C33=208 GPa, e33=1.22 C/m², eps33=7.79e-11 F/m. A 1 mm layer at 100 V, zero axial traction and zero transverse strain gives 0.586538 nm elongation. Equal oppositely oriented layers cancel elongation under identical field, while storing positive energy. No conductivity, leakage, nonlinear constitutive behavior, losses, fringing, free transverse strain, temperature or gravity prediction. The numbers are model outputs, not experimental measurements. No material uncertainty calibration.
- `r09_source.py`: normalized necessary algebraic tests for a single classical vacuum Maxwell stress-energy tensor in local orthonormal coordinates. Symmetry, zero mixed trace, Rainich identity M²=(tr(M²)/4)I for M=eta*T, nonnegative tr(M²), and future causal energy flux in the given frame. Rejects incompatible sources even when density is positive (e.g. isotropic radiation fluid). Does not imply incompatible with arbitrary matter or averaged incoherent radiation. Passing is only 'not_excluded' within tolerance; no source reconstruction, differential Maxwell checks or rigorous floating-point certificate. Reference: https://arxiv.org/abs/gr-qc/0202092 and https://arxiv.org/abs/1606.08527.
- `r09_covariant.py`: symbolic metric-to-curvature and required-source calculation for 4D metric in geometrized units, G=c=1, Lambda=0. Computes connection, Ricci tensor/scalar, Einstein tensor, required T=G/(8*pi) and covariant divergence. Exact-expression benchmarks include Cartesian/spherical Minkowski, Schwarzschild vacuum, Reissner–Nordstrom electrovac, flat FLRW, and a planar shear shift. An indexing defect in initial development caused six test errors; fixed before release and all tests rerun. Coordinates must be in a nonsingular Lorentzian patch, supplied by caller; no automatic signature/domain proof, resource limit, forward PDE integration, matter equations, or general initial/boundary data verification.

## Geometry finding
For ds²=-dt²+(dx-b(y)dt)²+dy²+dz², Eulerian n=(1,b,0,0) yields rho=-b'(y)²/(32*pi). Every nonconstant differentiable shift has negative required density wherever b' is nonzero. The full orthonormal tensor and exact zero divergence are in results_r09.json. A local sample fails the Rainich, trace and causal-flux conditions. This is a planar prescribed geometry, not a localized or dynamical vehicle solution. A constant shift is flat and does not provide propulsion. Result does not exclude other geometries or alternative physical theories.

## Release gate
R0.9 advances M03/M05/G01/W01 partially; none is declared closed. M01, M02, remaining M03, M04, M05, M06, Q01, Q02, G01, G02, W01, W02, X01 and X02 remain open as specified in master backlog. Scientific blockers B01–B04 remain separate. No claim that all implementation limitations have been removed. No laboratory work, external integration, or external GitHub change. Do not advance to vehicle engineering on this evidence.
