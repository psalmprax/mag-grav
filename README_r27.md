# MAG-GRAV R2.7 — causal radiation loading

## Scope
Exact 1+1-dimensional hard-phase elastic rod (relaxed density 1, c=1) with a smooth incident null radiation pulse, perfect reflection and a moving interface. Initial rod occupies [0,L]; incoming radiation occupies [-T,0]. The solution is restricted to 0 <= t < L, before a compression characteristic reaches the initially stationary far end. The radiation is external to the rod, and both incident and reflected radiation are included in the global ledger. This is not a finite radiation-confined vehicle or calibrated electromagnetic material model.

## Equations
u=t+x, v=t-x; X=(u-V(v))/2; V'=b=1+A sin^2(pi v/T) for 0<v<T and b=1 otherwise. The left interface obeys u=V(v), velocity w=(b-1)/(b+1). The rod has E=(b^2+3)/4, P=S=(b^2-1)/4, proper pressure (b-1)/2. Incoming radiation intensity I=b(b-1)/4; reflected intensity J=I/b^2. The moving-interface fluxes P-wE and S-wP agree identically on both sides. Bulk rod conservation and the two interface identities are symbolically tested. The chosen pulse admits an exact primitive; the boundary is inverted numerically, and global quantities integrated by quadrature on common inertial slices.

Reference for the underlying elastic equation of state (not this particular radiation benchmark): Costa and Natario, Elastic shocks in relativistic rigid rods and balls, Proc. R. Soc. A (2019), DOI 10.1098/rspa.2018.0858, https://pmc.ncbi.nlm.nih.gov/articles/PMC6545059/.

## Reproduction
`OPENBLAS_NUM_THREADS=1 python -m unittest -v r27_radiation_rod`
`OPENBLAS_NUM_THREADS=1 python verify_all.py`
`python run_r27.py`

15 new tests passed; the combined run was interrupted at r21_recoil by the execution limit, then r21 through r27 passed (122 tests). The union of successful test identifiers covers all 565 discovered tests, with no missing IDs. This is not a completed single combined run. See verification_r27.txt (partial), verification_r27_tail.txt (completed) and verification_r27_coverage.txt. No changes were made to earlier numerical modules. Environment recorded in results_r27.json.

Reference benchmark L=3, T=0.6, A=0.8, end time 2.99: incident energy 0.096, reflected energy 0.060, rod energy gain 0.036, rod momentum gain 0.156. Total energy 3.096 and momentum 0.096 conserved. Invariant mass 3.09451126997463 conserved. Maximum sampled center-of-energy discrepancy 1.21e-15, energy drift 2.66e-15, interface momentum jump 8.33e-17. All units normalized. Nonzero initial total momentum means the global center of energy moves inertially; rod motion alone is not closed-system propulsion.

## Remaining limitations
R2.5's spring solver remains a noncovariant historical benchmark. R2.7 is separate, not integrated with that enclosure. No rear-end reflection, repeated cavity loading, subluminal calibrated constitutive law, thermal absorption, transverse modes, gravity, or general initial data. Sampled floating-point residuals are not rigorous continuous error bounds. All 14 master backlog workstreams remain open. No lab experiments, external repository changes or cross-platform testing. B01–B04 scientific blockers unchanged and excluded from implementation defects.
