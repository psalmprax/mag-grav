# MAG-GRAV R0.4 — reduced-order verification and falsification tools

Research software; no experimentally demonstrated gravity control or isolated propulsion. No repository was modified. R0.1–R0.3 retained unmodified.

## Reproduction
Python 3.10+; NumPy and SciPy. Tested in the current Python environment (see verification.txt for exact versions). Install requirements, then:

```sh
python -m pip install -r requirements.txt
python -m unittest r01_consistency r02_verifier r03_spin_diagnostics r04_dynamics r04_inference r04_quantum r04_gravity
python run_r04.py
```

## Implementation
- R0.1: hypothetical switching-energy accounting, invariant mass and field energy.
- R0.2: constrained equilibrium model, finite candidate screening, reciprocal forces, exact flat-spacetime ledger.
- R0.3: ideal axial spin-force, gradient reversal, design rank, ideal weight/inertia estimates.
- R0.4 dynamics: driven overdamped phase equation; work/heat/energy ledger; adaptive numerical integration and convergence test. Prescribed drive and heat sink, not a closed system. Material coefficients are hypothetical; exact endpoints are absorbing; no thermal nucleation or microscopic model.
- R0.4 quantum: exact diagonalization of open finite spin-1/2 chain (1–8 spins); Hellmann–Feynman force verified by finite differences. Quasistatic magnetic reaction pair explicitly assigned from translationally invariant interaction with the source, not a full dynamical field momentum calculation. Not an NV spin-1 or realistic magnetite Hamiltonian.
- R0.4 inference: generalized least squares with known Gaussian covariance, rank and conditioning gates, deterministic additive artifact bounds, conservative interval for one prespecified contrast. Covariance and artifact bounds are assumptions; unknown orientation-correlated effects cannot be separated from gravity by this model. No real data, calibration-parameter uncertainty, multiple testing or unknown covariance estimation.
- R0.4 gravity: exact spherical Schwarzschild exterior quantities at fixed ADM mass, no cosmological constant. This is a narrow standard-GR benchmark, not a coupled Einstein–Maxwell–matter solver or a prediction of passive weight in Earth's field. Tiny lapse differences are below double precision at vehicle mass scales; compactness separately reported.

## Evidence and limits
All 63 tests passed in the current environment (39 inherited, 24 new); examples in results.json are synthetic. Five-nanonewton injected residual is distinguishable under stipulated ideal noise, but not with six-nanonewton bounded systematic error. Neither outcome is an experimental finding. No new physical coupling is validated. Remaining implementation scope: realistic material parameters, finite-temperature many-body dynamics, complete relativistic field solver including stress-energy, calibration uncertainties and experimental data ingestion; the finite grammar is not exhaustive. Earlier modules are retained as prototype baselines and have not undergone exhaustive numerical edge-case hardening. Scientific blockers: no measured anomalous mass change, no reproducible gravity shielding, and no known mechanism for strict isolated-system thrust. Do not advance to vehicle engineering on this evidence.

References: DOI 10.1126/sciadv.aeh0566 (spin force experiment); DOI 10.1103/PhysRevLett.119.240401 and DOI 10.1103/PhysRevLett.119.240402 (gravity-mediated entanglement proposals); https://link.springer.com/article/10.1007/s10714-018-2347-7 (spherical GR solutions).
