# MAG-GRAV R1.1 — bismuth band model, covariant scalar coupling, and metric validation

This research prototype preserves the user's closed-system mission: no conventional lift, expelled propellant, directed radiation or external propulsion infrastructure. True isolated translation requires accounting for all momentum, including any field escaping the vehicle. Neither this release nor previous releases demonstrate gravity modification, actual inertial mass reduction or warp propulsion.

## Verification

- R1.0 independently rerun: 227 tests passed.
- R1.1: 254 tests passed (27 additional tests); see `verification_r11.txt` for exact environment and complete test output.
- Run `python verify_all.py` and `python run_r11.py` after installing the dependencies in `requirements.txt` (tested versions in `requirements-tested.txt`). No network access is required by these scripts. Historical READMEs and results are retained.

## 1. Elemental bismuth (M03, partial)

`r11_bismuth.py`: a single-valley, four-band, zero-field anisotropic Dirac/Wolff-type model. With Δ=Eg/2 and principal velocities v_i, H=Δβ+Σ ℏv_i k_i α_i. The Clifford matrices anticommute; E=±sqrt(Δ²+Σ(ℏv_i k_i)²), each doubly degenerate. The band-edge positive-branch mass is Δ/v_i² (Δ in joules). This is a carrier dispersion curvature, NOT the total inertial mass of a crystal or vehicle. The 15.3 meV direct gap is literature-based; the three example velocities are illustrative and NOT a fit. The model omits other valleys, hole pockets, magnetic Landau levels, temperature, disorder, full crystal structure, field-driven spin dynamics and interfaces. Tests independently compare matrix spectra, Clifford identities, finite-difference group velocity and curvature.

Sources: Fuseya, Ogata & Fukuyama, *Transport Properties and Diamagnetism of Dirac Electrons in Bismuth*, https://arxiv.org/abs/1407.2179 ; measured/material-context direct gap: https://doi.org/10.1038/s41598-018-38206-x . Neither source demonstrates antigravity.

## 2. Covariant scalar action (G01/G02/W01, partial)

`r11_scalar_action.py`: in G=c=1, metric signature -+++, action density R/(16π) − (∇φ)²/2 − V(φ) − f(φ)F²/(16π). Derives the scalar equation □φ−V'−f'F²/(16π)=0, modified Maxwell ∇_a(f F^{ab})=0, closure dF=0 and Einstein residual G−8πT. The full stress tensor is canonical scalar stress plus f times the classical Maxwell tensor. Off-shell check for closed F: ∇_a T^a_b = E_φ ∂_bφ + F_ba M^a/(4π). Verified examples include Reissner–Nordström with φ=0, de Sitter with constant potential, an off-shell interacting configuration and a scalar wave on a fixed flat background (rejected as a coupled solution because of its stress tensor). Coupling functions are user-supplied, not discovered or calibrated. Symbolic equality is only a local equation certificate on an assumed regular real Lorentzian patch, not a stability, global existence or physical realization certificate.

For real canonical scalar φ and f≥0, T_ab k^a k^b=(k·∂φ)²+ f/(4π) (F_ab k^a)(F_c{}^b k^c) ≥0 for any real null k: the second contracted vector is orthogonal to k and thus has nonnegative squared norm. V cancels from the null contraction. The restricted planar metric ds²=−dt²+(dx−b(y)dt)²+dy²+dz² has a null direction k=(1,b,0,1), and the required null stress is −b'(y)²/(16π). A nonconstant such shift cannot be sourced solely by the positive-kinetic scalar plus nonnegative-coupling Maxwell sector. This is a conditional, family-specific exclusion, not a theorem about every warp metric, modified gravity or quantum source. No matter activation or scalar source has been experimentally identified. A field that exports momentum would not meet strict isolation.

Related theory: https://doi.org/10.1140/epjc/s10052-019-7176-7 (different normalization); https://doi.org/10.1088/1674-1137/ac70ad .

## 3. Exact metric inertia and defect remediation (G01/X02, partial)

`r11_signature.py`: exact rational symmetric congruence elimination, including off-diagonal pivots. Computes counts of negative, zero and positive eigenvalues without floating point eigenvalue classification. `point_signature` certifies only a rational point; never claims a symbolic coordinate domain. R0.9 geometry formerly accepted constant Euclidean or wrong-signature metrics and could produce formally zero curvature without a physical Lorentzian patch. R1.1 integrates the rejection of known invalid constant metrics and provably nonreal entries into both geometry and Maxwell. This does not certify general symbolic domains or all undecidable cases. New tests include null coordinates, congruence, degeneracy and wrong signatures.

## Remaining limitations (not scientific blockers)

All 14 master backlog IDs remain open. No full microscopic crystal model, calibrated material/interface database, general many-body certificate, dynamical Einstein–Maxwell–matter solver, automated covariant action discovery or inverse warp design, global domain/stability certification, real-data validation or cross-platform CI. R1.1 makes finite, independently testable advances within M03/G01/G02/W01/X02 only. No external GitHub repository was modified. No laboratory experiments or real data fitting. Do not advance to vehicle engineering or claim the implementation is limitation-free.
