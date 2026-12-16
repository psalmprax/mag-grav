# MAG-GRAV R0.6 — optical kinetics, finite quantum dynamics and closed-system null model

R0.5 baseline: 97 tests passed before modifications. R0.6: 127 tests passed, including 30 new tests. No experimental gravity reduction, inertial reduction or isolated propulsion is demonstrated. No external repository was modified. Earlier results are retained as historical snapshots.

## Reproduction
Python 3.10+ and requirements.txt; exact tested environment in verification_r06.txt. From package directory:

```sh
python -m pip install -r requirements.txt
python -m unittest r01_consistency r02_verifier r03_spin_diagnostics r04_dynamics r04_inference r04_quantum r04_gravity r05_nv r05_screen r05_manybody r05_measurement r05_resonance r06_openquantum r06_nv_kinetics r06_magnetite r06_closed
python run_r06.py
```

## Implemented scope
- r06_openquantum.py: finite GKSL density-matrix dynamics, constant generators, 1..16 levels, coherent evolution, amplitude damping, dephasing and energy-basis detailed-balance bath. Matrix exponential; finite stiffness guard, physicality checks and analytic tests. Phenomenological bath, not isolated; no detailed material-specific spectral density. Not an arbitrary time-dependent or large-scale solver.
- r06_nv_kinetics.py: seven-state incoherent optical pumping, radiative decay, intersystem crossing, singlet decay and thermal ground-state mixing. Rates in inverse microseconds. Table 1 of MacQuarrie et al. supplies example rate scales; each symmetric +/- branch has the stated rate in this model, and branching is configurable. The 19.1/us pump rate is an example from that study, not the OIST experiment. Independent analytic steady-state and dark-branching calculation verifies 59.195% spin-zero population after 10 us pump and 5 us dark for the chosen rates with ground-state mixing off. Not a complete optical coherence, strain, hyperfine, excited-state or charge-conversion model. No claim to reproduce measured NV polarization.
- r06_magnetite.py: minimal three-site formula-unit model, Fe3+ on A site and Fe3+/Fe2+ on B sites, spin magnitudes 5/2, 5/2, 2; 180 states, equal A-B bonds and illustrative exchange coefficients +2.38 and -0.3 meV in H=+J S_i.S_j convention. Magnitudes motivated by reported exchange hierarchy, NOT a direct fit or mapping of bulk exchange convention. Exact angular-momentum spectrum compared against all numerical eigenvalues. Ground spin 2 and model moment 4 Bohr magnetons per formula unit. No real lattice connectivity, charge/orbital ordering, Verwey transition, phonons or spin-orbit coupling.
- r06_closed.py: conservative nonrelativistic two-body system with internal actuator; independently monitored energy, total momentum and center of mass. Internal motion cannot accelerate COM for the specified translationally invariant potential. Not a GR solver or universal numerical proof.
- r05_manybody.py: fixed misleading sparse ground-state uniqueness flag. Ritz-pair residuals and separation cannot certify that all lower eigenvalues or degeneracies are resolved. unique_resolved now always false; ritz_gap_resolved records the heuristic only. Analytic full spectrum of the special 180-state cluster is a separate check, not a certificate for arbitrary sparse systems.

## Sources
- Robledo et al., New J. Phys. 13 025013 (2011), https://doi.org/10.1088/1367-2630/13/2/025013
- MacQuarrie et al., Nat. Commun. 8 14358 (2017), https://pmc.ncbi.nlm.nih.gov/articles/PMC5303879/ (Table 1 and optical-pumping example)
- Magnetite spin-wave exchange hierarchy: https://doi.org/10.1103/PhysRevLett.99.246401 ; https://doi.org/10.1021/acs.jctc.6c00115 ; https://www.mdpi.com/2412-382X/5/1/3

## Remaining implementation limitations
Full magnetite lattice, charge/orbital/spin Hamiltonian and calibrated exchange/optical parameters; coherent NV optical dynamics with material-specific relaxation and strain; scalable open quantum dynamics, rigorous general many-body error/eigenspectrum bounds; full coupled Einstein-Maxwell-matter solver; general covariant symbolic field discovery and experimental-bound screening; laboratory instrumentation and blinded-data pipeline; broad inherited input/numerical hardening and cross-platform CI. No claim of limitation-free software. This release intentionally confines its new models to small and testable reduced domains.

## Scientific blockers
No verified mechanism for gravity shielding, large true inertial mass reduction, or sustained strictly isolated thrust. Quantum subsystems exchanging energy/momentum with reservoirs are not isolated; include the reservoirs, source and field momentum in whole-system accounting. Numerical consistency does not establish a new physical interaction. Earth-field interactions may be relevant to passive gravity tests but do not constitute strictly isolated propulsion.
