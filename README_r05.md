# MAG-GRAV R0.5 — quantum and measurement consistency

Research prototype. No new gravitational coupling, gravitational shielding, inertial mass reduction or strictly isolated propulsion is demonstrated. R0.4 was audited and its 63 tests passed before changes. This release adds 34 tests, for 97 total. No GitHub repository was changed.

## Reproduction
Python 3.10+ and the packages in requirements.txt; exact tested versions in verification_r05.txt. Run from this directory:

```sh
python -m pip install -r requirements.txt
python -m unittest r01_consistency r02_verifier r03_spin_diagnostics r04_dynamics r04_inference r04_quantum r04_gravity r05_nv r05_screen r05_manybody r05_measurement r05_resonance
python run_r05.py
```

The latter regenerates synthetic_measurements.csv and prints deterministic numerical benchmarks (save as results_r05.json). Prior release outputs remain as historical snapshots. The CSV is simulated, never laboratory data.

## Changes and evidence
- `r05_nv.py`: ground-triplet NV spin-1 Hamiltonian with all four <111> axes, SI magnetic moments and gradient force, canonical thermal state, idealized dephased m_s=0 preparation. Tests include spin algebra, Zeeman levels, thermal free-energy derivative, state positivity and gradient reversal. This is not a seven-level optical pumping or relaxation model.
- `r05_manybody.py`: sparse mixed-spin Heisenberg clusters with graph-based exchange, exact finite-temperature equilibrium for dimension <=1024 by default, sparse low-eigenpair calculation with residual check (dimension cap 65536 by default). Twelve spin-1/2 example dimension 4096 vs prior dense cap 256. Sparse gap is a numerical estimate, not certified global spectral completeness. The examples are not fitted magnetite parameters; finite-temperature equilibrium is not finite-temperature real-time dynamics. No thermodynamic-limit guarantee.
- `r05_screen.py`: exact rational, sufficient Bernstein-coefficient monotonicity certificate for a finite polynomial grammar; 42 of 78 candidates certified, none supplies strict-isolation thrust. Uncertified does not necessarily mean nonmonotone in general. The model assumes an external scalar profile; it is not a self-consistent covariant theory or evidence of a field. Nonzero coupling remains speculative. 
- `r05_measurement.py`: strict-schema CSV input for synthetic or future real measurements, crossed activation/gradient/gravity-projection regression, common-mode noise and bounded gradient/force calibration errors. A moment bound must be independently justified. Design rank and covariance checked by the R0.4 solver. Single prespecified contrast, stipulated covariance; arbitrary unmodeled gravity-correlated interference can still confound the estimate. No laboratory calibration or data acquired.
- `r05_resonance.py`: linear supported oscillator response. At 128 mg, 17.6 Hz, Q=55, 5 nN sinusoidal amplitude implies 175.69 nm displacement at resonance; a 5 nN ideal square step at 48% duty implies 111.62 nm first-harmonic displacement. This is an order-of-magnitude benchmark, not a reconstruction of the experiment's full drive or a propulsion calculation.
- `r04_dynamics.py`: removed an irrelevant constant gravitational energy offset in the potential difference to avoid subtractive cancellation. Added a regression test with a large offset and beta=0. This is a reduced model at prescribed height; the test's extreme height is only a numerical stress test.

## References
Nayak et al., Science Advances (2026), DOI 10.1126/sciadv.aeh0566, https://pmc.ncbi.nlm.nih.gov/articles/PMC13644766/ — externally supported 128 mg oscillator, 17.6 Hz, Q=55, optical spin modulation and magnetic gradient.
NV Hamiltonian review: https://pubs.rsc.org/en/content/articlehtml/2022/tc/d2tc01258h . Approximate room-temperature D=2.87 GHz, gamma=28 GHz/T.
Magnetite magnetic exchange context: https://doi.org/10.1103/PhysRev.150.367 . No fitted microscopic exchange parameters used here.

## Remaining implementation scope (not complete)
Realistic magnetite crystal/charge/orbital/spin Hamiltonian and calibrated exchange parameters; open-system NV optical kinetics and finite-temperature dynamics; rigorous large-scale many-body convergence/error bounds; complete relativistic Einstein-Maxwell-matter solver; general symbolic covariant interaction discovery and comparison to experimental bounds; experimental instrument characterization, covariance estimation, blinded data and uncertainty propagation; exhaustive input/numerical hardening of inherited prototypes. The implemented tests establish only the stated reduced scope. R0.5 is a remediation release, not a declaration that all implementation limitations are removed.

## Scientific blockers
No verified mass reduction or gravitational shielding; no verified sustained isolated thrust. Internal energy redistributions and conventional spin forces cannot propel a complete isolated system under established physics. An external scalar coupling would fail the strict-isolation specification. Do not treat a finite candidate shape certificate, a synthetic statistical residual or a spin resonance measurement as evidence of new gravity physics.
