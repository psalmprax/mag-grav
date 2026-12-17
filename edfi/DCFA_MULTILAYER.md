# DCFA multilayer research — bismuth extension

Research plan and analytical screen; not an implemented solver, hardware construction specification or gravity modification result. Preserve EDFI R0.2 and Q-CERT.

## Materials and hypotheses

Elemental Bi (not bismuth ferrite BiFeO3) is diamagnetic. Representative room-temperature values for screening: volume susceptibility -1.7e-4 SI (orientation/sample dependent); density 9780 kg/m3; conductivity approximately 0.9 MS/m; thermal conductivity approximately 8 W/(m K); melting point approximately 271 C. These rounded literature values require sample calibration. Copper supplies excitation; aluminium provides a light conductive response; magnetite provides nonlinear magnetic response; electrically insulating ceramics provide thermal pathways. Pyrolytic graphite is an anisotropic diamagnetic comparison. Bismuth is dense, brittle, relatively resistive and a poor heat conductor; do not treat it as an insulator or winding coolant. Ceramic isolation is not proof of fire safety.

For a small weakly magnetic isotropic specimen in a prescribed external field, neglecting eddy currents and demagnetization corrections, F = chi V grad(B^2)/(2 mu0). To support the specimen's own weight via diamagnetism requires |B dB/dz| approximately mu0 rho g/|chi| = 709.20 T^2/m. At an illustrative product of 10 T^2/m, force/weight is 1.4100392282416114% (favorable direction). The mass of a complete apparatus further reduces its lift-to-weight ratio. A source fixed to the same assembly experiences reaction; this is not isolated levitation. This screen does not include finite geometry, magnetic anisotropy, material interaction or strong-field nonlinearities.

## Candidate configurations and controls

Compare equal geometry and equal total input-power configurations, also report equal-mass comparisons:
- A: Cu / ceramic / Al (reference).
- B: A plus magnetite backing.
- C: A plus elemental Bi layer.
- D: A plus magnetite and Bi, with ceramic isolation between conductive layers where required.
- E: D with segmented instead of continuous conductive layers.
- F: D substituting pyrolytic graphite for Bi as a diamagnetic control.
Test permutations of Bi and magnetite positions and orientation. Start with planar numerical coupons and then cylindrical/toroidal geometries. Continuous conducting shells can screen AC fields; toroidal winding can confine flux rather than increase external coupling. No configuration assumed superior.

## Proposed validation and gates

ML-01: frequency- and temperature-dependent conductivity, susceptibility tensor, magnetite complex permeability/hysteresis, density and thermal data with provenance and uncertainty.
ML-02: finite geometry electromagnetic solver; compare DC diamagnetism, AC eddy currents, flux shielding and external Maxwell-stress integration. Separate source/receiver/internal component forces and include external reaction and complete-system boundary. Compare equal power/mass and reject apparent gains due to force redistribution.
ML-03: coupled thermal model with Joule, eddy-current and magnetic losses; dielectric and interface properties, heat removal, temperature/current protection. No safe operating limits established by this note. Do not construct or energize an unvalidated apparatus.
ML-04: calibrated experimental controls (unpowered, material substitutions, polarity/frequency changes, matched mass, environmental force and thermal drift); vacuum comparison only with appropriate laboratory equipment, and account for external magnetic structures. Require blind replication for anomalous claims.

Metrics: external force per real watt, per complete mass, reactive power, field leakage, peak and steady temperature, energy and momentum residuals, numerical convergence, uncertainty. Internal stabilization or shell repulsion is not full-apparatus lift. No gravity modification or experimental validation claimed.

## Sources
- Geim et al., Magnet levitation at your fingertips (1999): https://www.nature.com/articles/22444
- Harvard diamagnetic levitation demonstration: https://sciencedemonstrations.fas.harvard.edu/presentations/diamagnetic-levitation
- Vacuum-levitated metal mechanical oscillator: https://www.nature.com/articles/s42005-025-02010-7
- General physical properties of pure metals: https://www.globalspec.com/reference/26177/203279/chapter-14-general-physical-properties
- Thermophysical values at 300 K: https://www.sciencedirect.com/topics/mathematics/transport-property

Next implementation: comparative material property and field/thermal numerical screens. This commit documents scope only, no source changes or tests.

## R0.3 implementation

[Planar multilayer electromagnetic screen](R03_MULTILAYER.md): first linear diffusion, absorbed flux, areal mass and thermal resistance comparisons. No lift or safety certification.

## R0.4 implementation

[Mass/thickness matched layer search](R04_STACK_SEARCH.md): finite order and uncertainty-grid comparisons, without force or safety claims.

## R0.5 implementation

[Aligned anisotropic passive material screen](R05_MATERIAL_SCREEN.md): graphite orientations, composite and ferrite proxies, AlN and bismuth ablation. Active material coupling deferred.

## R0.6 implementation

[External electromagnetic pressure and real-power comparison](R06_EXTERNAL_FORCE.md): planar current sheet and conducting halfspace with bare-source control. No finite-vehicle or gravity claim.

## R0.7 implementation

[Dynamic multifunctional coupling engine](R07_DMCE.md): reciprocal linear transducers, harmonic response and transient energy ledger. Synthetic internal coupling, not external lift.
