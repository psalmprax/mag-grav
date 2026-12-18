# MAG-GRAV R3.9 — collective current screening

## Research question
Can conventional quantum entrainment modify the total mass current or bulk inertia of an isolated homogeneous material? Can opposite mass currents cancel total angular momentum without canceling local frame dragging? This release extends R3.8, not a reconstruction of TR-3B. No confirmed anomalous gravitational coupling, plasma design or vehicle mechanism.

## Implementation
`r39_entrainment.py` implements a neutral two-fluid, low-velocity, co-spatial Galilean benchmark with lumped component masses m1,m2 and entrainment mass d. The quadratic kinetic matrix has diagonal m_i-d and off-diagonal d. Its row sums equal the component masses, as required by Galilean invariance. With M=m1+m2, reduced mass mu=m1*m2/M, common velocity V=P/M and relative phase velocity w=v1-v2, energy is M V²/2+(mu-d)w²/2. Strict positivity requires d<mu; implementation rejects within 1e-10 relative of this singular limit. Five symbolic residuals vanish, including the common-boost identity. Component currents are derivatives of the kinetic energy with respect to phase velocities; their sum is P. The bulk mass and co-spatial leading-order mass current are unchanged by d. No claim is made about a charged superconductor on a lattice, where electromagnetic and lattice momentum must be included.

The second benchmark uses the R3.8 weak-field ring kernel. Two thin circular currents with opposite angular momentum J and distinct radii have zero total angular momentum but a nonzero local axial precession. The paired kernel is evaluated with a factored difference to avoid far-field cancellation: 2 G J/c² [(R1²+z²)^(-3/2)-(R2²+z²)^(-3/2)]. Its leading large-|z| behavior is 3 G J (R2²-R1²)/(c² |z|^5). Independent vector quadrature is performed at four points. Equal-radius pairs cancel exactly. This is a linear stationary current contribution, not a full stress-energy solution; support stresses, energy currents at higher orders, and material preparation are unmodelled. No thrust or lift follows from local precession.

## Results
Synthetic masses 2 and 3 kg and phase velocities 0.03 and -0.01 m/s. At d/mu=0 and 0.99: component currents (0.06,-0.03) and (0.01248,0.01752) kg m/s; total 0.03 in both. Relative stiffness 1.2 and 0.012 kg. Kinetic energy 0.00105 and 0.0000996 J; fixed phase velocities do not imply fixed preparation energy. Co-spatial axis precession 4.45569616147e-29 rad/s in both. Balanced counterflow with zero net current has nonzero positive energy: 0.0015 to 0.000015 J over the sweep. The paired-current synthetic example has center precession 3.89873414129e-29 rad/s and 1 m axial precession 1.17679690518e-29 rad/s. At a mathematical far-field distance of 1e8 m, naive subtraction gives 9.2730e-69 rad/s versus the stable 2.00506e-68 result; the asymptotic formula confirms the latter. No physical experimental inputs were fitted.

## Evidence and scope
- Nespolo et al., *Andreev–Bashkin effect in superfluid cold gases mixtures*, New J Phys (2017), https://doi.org/10.1088/1367-2630/aa93a0 : motivates the Galilean row-sum constraint, not anomalous gravity.
- Graham et al. (2008), https://doi.org/10.1016/j.physc.2007.11.011 : null enhanced frame-dragging observation in lead.
- Tajmar (2011), https://doi.org/10.1088/0953-2048/24/12/125011 : scoped null constraints near rotating niobium and helium; no universal constraint on other states or materials.
- TU Dresden retrospective: https://tu-dresden.de/ing/maschinenwesen/ilr/rfs/forschung/forschungsfelder/raumfahrtantriebe-und-neue-konzepte/breakthrough-propulsion-physics : improved thermal/vibration isolation, important for artifact rejection.

## Reproduction
From project root, `OPENBLAS_NUM_THREADS=1 python -m unittest -v r39_entrainment`; `python r39_entrainment.py` emits JSON results; `python verify_all.py` discovers full suite. See verification logs and summary for actually completed runs. Initial exact floating-point equality test for radius swap failed at roundoff; changed to relative tolerance and reran. The new package excludes prior nested ZIPs and bytecode caches, which were not source. All original Python sources preserved. No external repository or laboratory changes. All 14 CORE areas and B01–B04 remain open.

## Next
Build a finite conserved covariant stress-energy model including supports, electromagnetic and lattice currents; evaluate real material parameters and measurable observables. Distinguish near-field multipoles from anomalous gravity and from propulsion. Do not equate synthetic softening with mass reduction.
