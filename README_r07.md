# MAG-GRAV R0.7 — reduced material dynamics, field momentum and warp benchmark

R0.6 baseline: 127 tests. R0.7: 152 tests pass, 25 additional. No experimental mass reduction, gravitational shielding or strictly isolated thrust is demonstrated. No external repository was modified.

## Reproduction
Python 3.10+; install requirements.txt. Run `python -m unittest -v r01_consistency r02_verifier r03_spin_diagnostics r04_dynamics r04_inference r04_quantum r04_gravity r05_nv r05_screen r05_manybody r05_measurement r05_resonance r06_openquantum r06_nv_kinetics r06_magnetite r06_closed r07_trimeron r07_field r07_certificate r07_warp` and `python run_r07.py`. Results are in results_r07.json, test log in verification_r07.txt. Prior implementation details retained in README_r06.md and earlier readmes.

## New scope
- r07_trimeron: one minority electron, three sites, two orbitals/site, two classical lattice distortion coordinates. Frozen core spins, illustrative parameters. Thermal free-energy force check and coupled Ehrenfest dynamics with conservation tests. Not full spin-lattice dynamics, microscopic magnetite or a bulk Verwey phase model.
- r07_field: dimensionless translation-invariant scalar-field Fourier-pair toy model with moving body and internal actuator. Explicit field and body Noether momentum and energy accounting. Not a relativistic gravity model; momentum transferred to the field is not reactionless propulsion.
- r07_certificate: exact rational LDL positive-definiteness and Rayleigh/Gershgorin ground-energy bounds, real symmetric rational matrices of dimension <=32. No arbitrary sparse complex certification or uniqueness claim.
- r07_warp: analytic and independently quadrature-checked Eulerian energy integral of prescribed flat-spatial-slice, unit-lapse Alcubierre metric. Smooth quintic shape f=1-10u^3+15u^4-6u^5 across R<=r<=R+d. E=-c^2 v^2/(12G) integral r^2 f'(r)^2 dr. This volume integral is not ADM energy, fuel consumption, or a universal lower bound. Example R=2m, d=0.5m, v=100m/s yields -1.62494e31 J. No physical source or acceleration mechanism is solved. Positive-energy constant-velocity alternatives do not solve self-starting propulsion.

## Sources
- Senn, Wright, Attfield, Nature 481, 173 (2012), https://doi.org/10.1038/nature10704
- DFT+U electronic orders, https://doi.org/10.1103/PhysRevB.85.125119
- Alcubierre, CQG 11 L73 (1994), https://doi.org/10.1088/0264-9381/11/5/001
- Bobrick and Martire (2021), https://arxiv.org/abs/2102.06824
- Fuchs et al. (2024), https://doi.org/10.1088/1361-6382/ad26aa

## Remaining limitations
Full magnetite lattice and quantum spin/charge/orbital/phonon dynamics, measured material parameters, general error certification and scalable open quantum simulation, full covariant Einstein-Maxwell-matter equations and source-driven metric evolution, systematic symbolic field discovery and experimental constraints, lab data validation, input robustness and platform CI. Warp benchmark is only a prescribed-metric diagnostic. No claim of limitation-free implementation.

## Scientific blockers
No verified mechanism for gravity shielding, large true inertial mass reduction or sustained strictly isolated thrust. Field recoil is not a loophole in total momentum conservation. No laboratory tests performed.
