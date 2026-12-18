# OMEGA R14 — continuous support, range enclosure and energy-constrained mission screening

R13 exact-head unified regression passed at 6a8a0668c7b661e937c2c326a384b73f8056bf3a (run 50077069856). Previous implementations preserved. No new physical law or antigravity evidence.

## Continuous mass support enclosure

For the prescribed Newtonian plus activation-scaled Yukawa interaction, model each body as up to 64 cells with exact positive total mass and axis-aligned rational support bounds. Each cell represents any nonnegative mass measure supported there, including continuous densities, not only a point quadrature or uniform density. Require provable positive pair separation. For each cell pair enclose all separation components, distance, and monotone radial kernel over the entire support and positive range interval. Multiply by mass product and interval displacement; integrate by positive-measure bounds and sum exactly. Nominal G=66743/10^15, not metrological uncertainty. Integer-square-root bounds and alternating-series exponential enclosures with dyadic rounding are standalone standard-library arithmetic. No floating transcendental. Cell subdivision with independently supplied mass totals tightens bounds in tested example. No automatic density reconstruction, geometry overlap/ownership authentication, material constitutive law, source calibration, covariant field dynamics or exact torque bound. Interval dependency can make enclosures loose. Public inputs rational <=128 bits, precision 32..96 bits; standalone helper functions are intended for validated internal inputs, not arbitrary arguments.

## Continuous interaction range screening

Dyadic subdivision covers the entire declared positive range interval, rather than sampling isolated values. For each box calculate conservative force bounds, then intersect exact alpha inequalities in negative and nonnegative domains. Preserve training-compatible interval before holdout. Exclusion means impossible within the specified model and input intervals; a nonempty compatible outer region can be spurious due to interval dependencies and does not establish a common feasible parameter. Robust inner regions suffice for all supplied uncertainties and all range values in a box. No statistical confidence or authenticated laboratory independence. Declared conditions distinct, exact repeated model inputs rejected across split; not a full geometry equivalence check. Depth <=7, <=16 records, worst-case training/holdout cell-pair evaluations capped at 50000. Candidate range is not assumed to be a discovered physical law.

Synthetic R13-style source 10^10 kg, probe 1 kg, source below probe, activation 1. Training distance 1 m observed [1.29,1.31] N, holdout distance 2 m [0.10,0.11] N. Starting range [0.5,2] m, alpha in [-10,10], depth 5: 11 terminal boxes, 3 surviving, outer range [0.921875,1.0625] m. Depth 7: 19 terminal boxes, 7 surviving, outer range [0.95703125,1.0390625] m. Excluded width 1.41796875 m (94.53125% of original range width). Closed endpoints may overlap. No uniqueness or continuous parameter point estimate asserted.

## Energy-constrained conditional mission

Fixed geometry, activation changes once from s0 to final s, conservative potential derivative D. Bound work W=alpha*(s-s0)*D. No regenerative credit. With declared delivered auxiliary power P, duration t, constant conversion efficiency eta, budget upper (max(0,W_upper)+P*t)/eta. Recompute robust evidence regions and clip alpha by worst-case vertical force and energy constraints simultaneously. Missing certified subset is inconclusive, not proof of infeasibility in general. Other external vertical forces must be explicitly supplied without double-counting gravity. Does not include motion/lift-off work, mass of real battery, peak power, variable losses, activation dynamics, thermal limits, control or hover stability. This is a fixed-configuration energy screen, not a flight mission optimizer.

Synthetic 1 m separation, alpha=-4, range=1 m, s0=0, s=1, prescribed auxiliary 1 W, duration 2 s, ideal efficiency: force 1.296840203368446 N, activation work .982135101684223 J, total upper budget 2.982135101684223 J (display rounded). 10 J passes target +1 N; 1 J fails budget despite force pass. Joint evidence-to-mission alpha subset at fixed range 1 m approximately [-4.026798342934667,-3.986070748603291] with 10 J. At distance 3 m, continuous range search depth 5 certifies no subset for +.1 N target. Source is a deliberately hypothetical massive external receiver, not an engineering proposal or empirical data.

## Verification and limits

Eight new local tests passed in .054 s, including exact point reference, independent high-precision Decimal exponential samples, support enclosure at 27 point/range combinations, subdivision, interval coverage, budget failure and joint evidence-to-mission. Initial publication attempt stopped on a source blob mismatch caused by one missing blank line; corrected before branch update and exact hashes checked. Unified runner adds eight tests (124 OMEGA cases). R14 full CI separate. Remaining implementation priorities: automatic continuous density/geometry reconstruction and adaptive subdivision, correlated and calibrated uncertainties, independent interval proof checker, general coupling grammar rather than fixed Yukawa, physical activation and complete mass/power/thermal dynamics, nonspherical relativistic field theory, actual APEDP/SCIENTIA-X/AXIOM-GTC execution, experimental evidence. No scientific blocker closed, no stage merge.

## Independent spherical geometry control

The exact-rational regression compares two synthetic, nonuniformly equivalent
geometries: a uniform solid sphere and a uniform thin shell with the same
positive mass and outer radius. At center distance (2R) and interaction
range (R), their Newtonian force on an exterior point probe is identical.
The assumed unit-coupling Yukawa force is respectively 0.4480836153 and
0.4771385592 of that Newtonian magnitude. Collapsing both sources to the
center gives 0.4060058497 and incorrectly erases their difference.

The regression uses independent radial-moment series with rational truncation
bounds, checks that the piecewise support intervals enclose both answers,
and checks that an eight-octant subdivision tightens the intervals. The
subdivision's normalized Yukawa interval is still about [0.0577, 3.2476].
Because the same coarse support and mass inputs describe both sources, this
interval cannot distinguish them. Narrowing or distinguishing them requires
additional geometry or within-cell density information, not higher arithmetic
precision alone. This is a numerical control, not a physical result.
