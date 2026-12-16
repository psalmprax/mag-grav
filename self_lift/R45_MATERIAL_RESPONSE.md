# R4.5 — two-level quantum material-response rejection screen

This is an abstract quantum-mechanical model, not a new material law, actual gravitational coupling, activation scheme, or levitation device. Its purpose is to reject unsupported charge-reversal claims before attempting material calibration.

Let H(phi)=H0+phi Q, with real symmetric 2x2 H0 and hypothetical scalar charge operator Q. At a fixed prescribed field phi the nondegenerate ground energy is E0=t-|v|, where t is the half trace and v is the vector of traceless real Pauli coefficients of H. Write Q=a I+w.sigma. Then the Hellmann–Feynman derivative is q0=a-v.w/|v|, the gap is Delta=2|v|, and dq0/dphi=-|v cross w|^2/|v|^3 <=0. This is a fixed-field spectral result, not a self-consistent field/material stability calculation.

For every physical density matrix rho, the expectation of Q lies between its minimum and maximum eigenvalues. Positive semidefinite Q excludes negative charge regardless of state preparation; indefinite Q permits both signs in principle but says nothing about accessibility, actual scalar charge of matter, or net force. For a positive scalar source in the R4.4 sign convention a negative charge would be necessary for a repulsive scalar force, not sufficient for lift.

For excitation energy E above the nondegenerate ground at the same phi, the excited population is <= min(1,E/Delta). The trace distance to the ground-state projector is <= sqrt(min(1,E/Delta)); subtracting the midpoint of the spectrum of Q bounds the charge difference by
|Tr(rho Q)-q0| <= (qmax-qmin)*sqrt(min(1,E/Delta)).
Intersect that interval with the spectral range. If q0>0 and width>0, negative charge requires E > Delta*(q0/width)^2. This is only a necessary lower bound on excitation energy at fixed field, not total work of a switch, a sufficient state preparation protocol, or a tight optimal bound. Floating-point decisions near zero, extreme scaling and degeneracy require further certification; exact interval arithmetic is not implemented.

## Synthetic benchmark
H0 entries (0,.2,2), Q entries (.5,.4,-.3), phi=0. All spectral quantities use arbitrary consistent normalized units; do not identify them with magnetite, superconductors or an observed scalar force.
- ground charge 0.41378581622109445
- gap 2.039607805437114
- susceptibility -0.21723633430691155
- charge spectrum [-0.46568542494923804,0.665685424949238]
- necessary strict excitation threshold for negative charge 0.2728273440905247
- budget .1: outer charge interval [0.16327201771047573,0.6642996147317132]; negative charge excluded within model
- budget 1: outer interval [-0.37840837237295777,0.665685424949238]; negative charge not excluded, not demonstrated

Exact rest-energy accounting separately verifies that transferring 500000 J between onboard subsystems in a fixed closed rest-frame budget adds 5.563250280268092e-12 kg to the material energy equivalent and removes exactly the same from the reservoir. No change in total mass-energy under the stated assumptions; no gravity shielding. External work, radiation and changing binding energy would have to enter a broader ledger.

## Experimental evidence and scope
MICROSCOPE final results (16 September 2022), Touboul et al., Phys. Rev. Lett. 129, 121102, https://doi.org/10.1103/PhysRevLett.129.121102: eta(Ti,Pt)=(-1.5 +/- 2.3 statistical +/- 1.5 systematic)*10^-15. This constrains differential acceleration of the specific titanium and platinum test masses in their tested states and environment; it is not a generic upper bound on activated materials, short-range fields or common-mode forces. No numerical constraint on Q or hypothetical Earth charge follows without a scoped source/probe mapping. No material candidate has been assigned a measured anomalous scalar charge.

11 new tests passed locally, comparing the closed-form response with NumPy diagonalization, finite differences and 300 seeded random density matrices, plus invalid-input and exact reservoir conservation checks. Run python -m unittest self_lift.test_material_response -v.

## Outstanding
SL01/SL02/SL03: microscopic material operator identification, measured constitutive parameters, finite temperature/many-body effects, calibrated fifth-force bounds. SL04/SL05: causal dynamical field completion and self-consistent source. SL08/SL09: complete switching dynamics, total energy including binding and environment, true 3D stability. SL10: blind physical validation. Uniform/stratified Earth source, absolute SI feasibility, and real magnetite–superconductor model remain outstanding. No SL workstream or scientific blocker is closed. Prioritize a calibrated microscopic operator and a scoped null-test framework over additional arbitrary repulsion models.
