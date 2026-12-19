# MAX: a charged cone, and what shape does to the result

[Task specification](PRIORITY_SPECS.md) · [Sphere](MAX_SPHERE.md) · [Code](max_cone.py) · [Receipt](max_cone_results.json) · [Frequency scan](max_cone_scan.json) · [Tests](test_max_cone.py) · [Boundary-element cross-check](test_max_cone_reference.py)

Run `python -m omega.max_cone` from the repository root for the receipt, which takes about a minute, and `python -m unittest omega.test_max_cone omega.test_max_cone_reference` for the checks. `python -m omega.max_cone scan` rebuilds the frequency scan and takes about half an hour on one core. The module needs NumPy and SciPy.

The MAX row asks for the Maxwell boundary problem on a sphere and then on a cone. [MAX_SPHERE.md](MAX_SPHERE.md) is the sphere. This is the cone, and with it the spheroid, which has closed forms and turned out to matter. It is a calculation. It reports no measurement and models no device. No physical success.

## Result

Write the largest energy flux at the surface as a coefficient times ε₀E²v. E is the largest field anywhere on the surface, since that is where a material gives way first. The speed v is the vibration speed, or the rim speed for spin. The column headed Both takes the two motions at the same speed. The last two columns add a field of 10¹¹ V/m and a speed of 10⁴ m/s, each beyond any material.

| Body | Translation | Spin | Both | Largest flux, W/m² | Orders of magnitude below 10³³ |
| --- | --- | --- | --- | --- | --- |
| Sphere | 1 | 1/3 | `[receipt: omega/max_cone_results.json :: closed_form.sphere_combined_coefficient = 1.0541]` | `[receipt: omega/max_cone_results.json :: closed_form.sphere.flux_W_m2 = 9.3331e14]` | `[receipt: omega/max_cone_results.json :: closed_form.sphere.orders_below_claim = 18.030]` |
| Oblate spheroid, axes 1 : 2 | 1 | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_2.spin = 0.52720]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_2.combined = 1.1305]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_2.flux_W_m2 = 1.0009e15]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_2.orders_below_claim = 18.000]` |
| Oblate spheroid, axes 1 : 5 | 1 | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_5.spin = 0.75048]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_5.combined = 1.2503]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_5.flux_W_m2 = 1.1070e15]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_5.orders_below_claim = 17.956]` |
| Oblate spheroid, the flat limit | 1 | 1 | `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum_combined_coefficient = 1.4142]` | `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.flux_W_m2 = 1.2522e15]` | `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.orders_below_claim = 17.902]` |
| Prolate spheroid, axes 2 : 1 | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.prolate_2_to_1.translation = 0.44444]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.prolate_2_to_1.spin = 0.050104]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.prolate_2_to_1.combined = 0.44695]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.prolate_2_to_1.flux_W_m2 = 3.9574e14]` | `[receipt: omega/max_cone_results.json :: closed_form.spheroids.prolate_2_to_1.orders_below_claim = 18.403]` |
| Cone, half-angle 30° | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.translation.coefficient = 0.53314]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.spin.coefficient = 0.071312]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.combined.coefficient = 0.53322]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.flux_W_m2 = 4.7212e14]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.orders_below_claim = 18.326]` |
| Cone, half-angle 15° | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.translation.coefficient = 0.62278]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.spin.coefficient = 0.033421]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.combined.coefficient = 0.62280]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.flux_W_m2 = 5.5143e14]` | `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.orders_below_claim = 18.259]` |

The spheroid rows are closed forms. The cone rows are numerical and good to six figures.

Three statements follow from the table and from the frequency scan further down.

1. **The cone lowers the flux.** A cone gathers its field at the tip, and there the field points along the motion. A field carried along its own direction carries no flux. Both cones stay below the sphere, and so does the prolate spheroid.
2. **The sphere is not the best shape.** A flattened body does better. For an oblate spheroid the coefficient rises from the sphere's value towards √2 as the body flattens, a factor of at most `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum_over_sphere = 1.3416]`. The figure of 9.33 × 10¹⁴ W/m² that the sphere document gives for a solid moving rigidly is the sphere's figure. It is not a maximum over shapes.
3. **Frequency does not rescue the cone.** Beyond rigid motion the cone's coefficient swings with frequency. At the top of its largest swing it is `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.1.gain_over_rigid_limit = 1.1503]` times its slow value. The largest coefficient found on a cone at any frequency is `[receipt: omega/max_cone_results.json :: fitted.largest_cone_coefficient_any_frequency_solved = 0.66780]`. The conducting sphere reaches `[receipt: omega/max_cone_results.json :: closed_form.sphere_vibration_largest_coefficient = 1.4679]`.

Every body solved here stays more than 17.9 orders of magnitude below the claimed flux.

## Model

A perfect conductor with an axis of symmetry carries charge Q. It spins about the axis and vibrates along it. As in the sphere document the motion is prescribed, and it is treated to first order in the vibration amplitude and in v/c.

The cone is a right circular cone of base radius a. Its tip is a spherical cap of radius 0.05a and its base edge is rounded with radius 0.1a. Some rounding is unavoidable. A mathematically sharp tip or edge has an infinite field, so the largest field, and with it every coefficient here, would be undefined. One check below halves the tip radius.

Three linear problems follow, each with the symmetry of the body.

- **Rest.** The charge spreads until the surface is an equipotential. This gives the surface field.
- **Spin.** The charge is carried round as a surface current. Its magnetic field needs the inside of the body as well as the outside.
- **Vibration.** The field along the displaced surface must vanish. The field outside has an azimuthal magnetic component only, which obeys the scalar Helmholtz equation.

## Method

Each field is written as a sum over ring sources placed off the surface: inside the body for a field outside it, and outside for the field inside. The strengths are fitted to the boundary condition by least squares. Every such sum satisfies the field equations exactly, and the radiation condition, so the only error is in the boundary condition, and that is measured at points the fit never saw. Nodes and sources crowd towards the tip and towards the three places where the meridian changes curvature.

The kernels are the fields of a ring. The static ones are complete elliptic integrals. The oscillating ones take their non-smooth part in the same closed form and the rest by the trapezoid rule round the ring.

The spheroid needs none of this. Its charge density is Q/(4πa²c) (ρ²/a⁴ + z²/c⁴)^(−1/2). Spun, it carries the surface current of a uniformly magnetised spheroid with M = ωQ/(4πc), so the field inside is uniform and the tangential field just outside is μ₀NM times the sine of the angle between the normal and the axis. N is the demagnetising factor along the axis.

## Checks

| What | Checked against | Agreement |
| --- | --- | --- |
| Static ring kernels | The direct sum round the ring, and the field equations by finite differences | 1e-10 against the sum; 1e-6 for the equations, which the finite differences limit |
| Oscillating ring kernels | The direct sum round the ring, and the Helmholtz equation by finite differences | 1e-8 against the sum; 1e-5 for the equation |
| Spheroid closed forms | Quadrature of the charge density for the potential and the area, and the defining integral for N | 1e-9 |
| Fit on four spheroids, at rest and in spin | The closed forms: capacitance, peak field over mean field, the three coefficients, the uniform field inside | 1e-11; 1e-8 for the flattest, axes 1 : 5 |
| Fit on a vibrating sphere | The exact conducting sphere of `max_sphere.py`: gain, radiated power, mechanical power, complex self-force | 1e-9 |
| Fit on vibrating spheroids | Power radiated to infinity against power fed in at the surface | 1e-9 |
| Cones at rest and in spin | The same body with 1200 nodes in place of 800 | Translation `[receipt: omega/max_cone_results.json :: fitted.finer_cones.half_angle_30.translation_deviation = 2.5e-8]` and `[receipt: omega/max_cone_results.json :: fitted.finer_cones.half_angle_15.translation_deviation = 2.4e-7]`; spin `[receipt: omega/max_cone_results.json :: fitted.finer_cones.half_angle_30.spin_deviation = 1.6e-7]` and `[receipt: omega/max_cone_results.json :: fitted.finer_cones.half_angle_15.spin_deviation = 1.5e-6]` |
| Cones at rest | A boundary-element solve that shares only the outline of the body | Capacitance 2e-7; peak field and translation coefficient 5e-5 |
| Vibrating cones, slow | The rigid limit, which the solve must return | `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.0.gain_over_rigid_limit = 0.99993]` and `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_15.0.gain_over_rigid_limit = 0.99998]` of it |
| Vibrating cones | Power radiated to infinity against power fed in at the surface | `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.0.power_balance_residual = 6.4e-6]` to `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_15.0.power_balance_residual = 2.1e-5]` |
| Vibrating cones | The same body with 1200 nodes | Coefficient within 1e-4 |

The tolerances in the right-hand column without a citation are the bounds that `omega/test_max_cone.py` and `omega/test_max_cone_reference.py` assert. The measured differences are smaller.

The boundary-element solve is the one check of the cone that does not use this module's method. It cuts the surface into panels of constant charge density and finds the densities by collocation. Without it the cone would rest on one method, checked only against itself.

**Accuracy.** At rest and in spin the cone results are good to six figures. In vibration they are good to about three parts in ten thousand, and the reason is specific. The drive in the vibration problem is the gradient of the static field along the surface, which is logarithmically singular where the curvature jumps, and the fit follows it slowly. On the 30° cone more nodes help: the residual of the boundary condition falls from `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.1.boundary_residual = 5.2e-3]` at 800 nodes to `[receipt: omega/max_cone_scan.json :: half_angle_30.finer_body.rows.1.boundary_residual = 3.2e-4]` at 1200. On the 15° cone they do not: `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_15.1.boundary_residual = 3.8e-3]` at 800 nodes and `[receipt: omega/max_cone_scan.json :: half_angle_15.finer_body.rows.1.boundary_residual = 7.2e-3]` at 1200. An untracked run of that cone at 1000 and 1600 nodes returned 0.99986 and 1.00028 of the rigid limit at slow vibration, where the answer is 1.0000. The two tracked bodies agree with each other and each closes its power balance to better than 1e-4, and that, not a convergence rate, is what the vibration figures stand on.

The receipt differs between library versions in the tenth figure, because the fitted systems are ill-conditioned by design. `receipt_policy.json` declares a tolerance of 1e-6 for the fitted block and gives the reason. The closed forms are held to the strict rule.

## Findings

### The cone gathers its field where the surface faces the motion

The field on a cone is largest at the apex: `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.field_enhancement = 6.2228]` times the mean for the 30° cone and `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.field_enhancement = 9.3338]` times for the 15° cone. A body moving slowly along its axis carries its static field with it, and the flux at the surface is ε₀E²v times the sine of the angle between the normal and the axis. At the apex that sine is zero. The flux is largest part of the way down the cap, at a distance `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.translation.at_rho = 0.03633]` of the base radius from the axis on the 30° cone, where the field has already fallen. That is why the coefficient is about a half.

The coefficient belongs to the shape of the tip and not to its size. Halving the tip radius raises the peak field to `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30_sharper_tip.field_enhancement = 9.7786]` times the mean and moves the translation coefficient from `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.translation.coefficient = 0.53314]` to `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30_sharper_tip.translation.coefficient = 0.53165]`. A sharper tip does not help: with the field held at its ceiling it only carries less charge.

Spin does less still. Its flux is largest at the rounded base edge, where the surface moves fastest, and there the field is far below its peak: `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.spin.coefficient = 0.071312]` and `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.spin.coefficient = 0.033421]`. With the sharper tip it falls to `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30_sharper_tip.spin.coefficient = 0.028872]`, as the square of the peak field.

### Flattening helps, up to √2

For an oblate spheroid the field, the translation flux and the spin flux are all largest at the equator. The translation coefficient is 1 and the spin coefficient is N. For the sphere N is a third, which gives the `[receipt: omega/max_cone_results.json :: closed_form.sphere_combined_coefficient = 1.0541]` of the sphere document. It is `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_2.demagnetising_factor = 0.52720]` at axes 1 : 2 and `[receipt: omega/max_cone_results.json :: closed_form.spheroids.oblate_1_to_5.demagnetising_factor = 0.75048]` at 1 : 5, and it tends to 1 for a disc. The two fluxes are perpendicular, so the coefficient with equal speeds tends to √2. In the units of the table that is `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.flux_W_m2 = 1.2522e15]` W/m², `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.orders_below_claim = 17.902]` orders below the claim, against `[receipt: omega/max_cone_results.json :: closed_form.sphere.orders_below_claim = 18.030]` for the sphere.

What this does and does not show:

- The translation coefficient is at most 1 for a body of any shape, because the flux is ε₀E²v times a sine and E is the largest field on the body.
- The spin coefficient is below 1 for every spheroid and for both cones.
- No bound on the spin coefficient is proven here for an arbitrary body. √2 is the largest coefficient found, not a proven maximum.

### Beyond the rigid limit

As the vibration frequency rises the coefficient of the cone swings up and down. The scan covers the 30° cone from ka = 0.25 to 40 and the 15° cone to 24, in steps of 0.25, where k is the wavenumber and a the base radius. For the 30° cone the peaks come about 3 apart in ka. They rise to `[receipt: omega/max_cone_scan.json :: half_angle_30.largest_gain = 1.1501]` times the rigid-limit coefficient at ka = `[receipt: omega/max_cone_scan.json :: half_angle_30.largest_at_wavenumber_times_base_radius = 9.75]` and then fall, and at ka = 40 the coefficient is `[receipt: omega/max_cone_scan.json :: half_angle_30.rows.159.gain_over_rigid_limit = 0.74833]` of its slow value. For the 15° cone the largest gain in the scan is `[receipt: omega/max_cone_scan.json :: half_angle_15.largest_gain = 1.0687]`, at ka = `[receipt: omega/max_cone_scan.json :: half_angle_15.largest_at_wavenumber_times_base_radius = 6.75]`.

A step of 0.25 finds each peak but not its top. The scan record therefore resolves the largest peaks again in steps of 0.05, and the receipt solves each cone at the top of its largest peak, placed by a parabola through the three best of those solves. That is ka = `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.1.wavenumber_times_base_radius = 9.72]` for the 30° cone, where the gain is `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.1.gain_over_rigid_limit = 1.1503]`, or `[receipt: omega/max_cone_scan.json :: half_angle_30.finer_body.rows.1.gain_over_rigid_limit = 1.1504]` on the finer body. It is ka = `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_15.1.wavenumber_times_base_radius = 6.83]` for the 15° cone, where the gain is `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_15.1.gain_over_rigid_limit = 1.0723]`, or `[receipt: omega/max_cone_scan.json :: half_angle_15.finer_body.rows.1.gain_over_rigid_limit = 1.0722]` on the finer body. On the 15° cone the peak before that one, near ka = `[receipt: omega/max_cone_scan.json :: half_angle_15.tops.0.largest_at_wavenumber_times_base_radius = 5.1]`, reaches `[receipt: omega/max_cone_scan.json :: half_angle_15.tops.0.largest_gain = 1.0710]`. The two are a part in a thousand apart, a few times the accuracy of these figures, so which of them is the larger is only just settled.

So the largest coefficient on either cone at any scanned frequency is `[receipt: omega/max_cone_results.json :: fitted.largest_cone_coefficient_any_frequency_solved = 0.66780]`. That is below the sphere's slow value and well below the `[receipt: omega/max_cone_results.json :: closed_form.sphere_vibration_largest_coefficient = 1.4679]` that the conducting sphere reaches at its best frequency.

At those frequencies the cone hardly radiates. A slowly vibrating cone radiates the Larmor power of a point charge, `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.0.radiated_over_larmor = 1.0003]` and `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_15.0.radiated_over_larmor = 1.0013]` of it at ka = 0.02. At the top of its largest peak the 30° cone radiates `[receipt: omega/max_cone_results.json :: fitted.cone_vibration.half_angle_30.1.radiated_over_larmor = 0.00217]` of it, because the charge rearranges instead of following the motion, as on the sphere.

These frequencies are not available to a solid. Rigid motion needs ka below about `[receipt: omega/max_sphere_results.json :: rigid.kR_ceiling = 1.2042e-4]`, as the sphere document explains, so ka = 10 lies almost five orders of magnitude beyond it.

## Against the MAX specification

The specification is in [PRIORITY_SPECS.md](PRIORITY_SPECS.md). Its task reads: solve the boundary problem for a conducting sphere, then a cone. The cone is now solved, for two half-angles.

**Acceptance**, read for the cone.

1. Static limit: met. The spheroid takes the place of the rotating sphere, and the fit reproduces its closed forms, the uniform field inside included.
2. Radiative limit: met. At ka = 0.02 the cones radiate the Larmor power to within the expected correction of order (ka)².
3. Poynting's theorem: met in the cycle average, where the power fed in at the surface equals the power radiated to infinity. The balance at every instant, which the sphere document now has, is not evaluated for the cone.
4. Peak flux reported: the table above.

**Falsification.** For both cones the solved peak flux stays more than ten orders below the claim, within the rigid limit and at every frequency scanned. The cones stay below the sphere, `[receipt: omega/max_cone_results.json :: fitted.cones_below_sphere = true]`, and the sphere stays 18 orders below the claim. A spheroid of any flattening, moving rigidly, stays at least `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.orders_below_claim = 17.902]` orders below.

**Stop rule.** The rule says the cone adds geometry, not physics. That holds: the cone's flux is the sphere's physics with a smaller coefficient. Geometry does matter in the other direction, by the factor of at most `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum_over_sphere = 1.3416]` found for a flattened body.

The row has not been retired here. That decision is the maintainer's, and the open question recorded in the specification, whether the hollow-shell case of the sphere counts, is not touched by this result.

## Limits

- Two half-angles, one rounding of tip and edge, and one halved tip radius. No other cone is solved.
- A perfect conductor only. There is no bound-charge cone, so nothing here bears on the field inside a hollow shell, which the sphere document reports.
- Vibration figures are good to about three parts in ten thousand, as described under Checks, and the fit does not converge steadily on the 15° cone.
- The scans stop at ka = 40 and ka = 24. The peaks are falling there. Nothing is proven beyond.
- No bound on the spin coefficient of an arbitrary body is proven.
- The frequency scan is a tracked record that the receipt gate does not replay, because it takes half an hour. `omega/test_max_cone.py` recomputes rows of it.
- First order in the vibration amplitude and in v/c. The rigid-limit figures rest on the slow-motion argument of the sphere document, which was checked there for the sphere.
- The limits of the sphere document apply here too: prescribed motion, no material model, classical electrodynamics in vacuum.

## Sources

- Charge density and capacitance of a conducting ellipsoid, and the field of a uniformly magnetised one: Landau and Lifshitz, *Electrodynamics of Continuous Media*; Stratton, *Electromagnetic Theory*. The formulas used here were checked by quadrature, not taken from the books.
- Demagnetising factors: Osborn, Phys. Rev. 67, 351 (1945), https://doi.org/10.1103/PhysRev.67.351 (not read in full). The spheroid formula was checked against its defining integral.
- Fitting sources placed off the boundary is the method of fundamental solutions. No paper was consulted for this implementation, so none is cited.
- Rigid limit and the claimed flux: as cited in [MAX_SPHERE.md](MAX_SPHERE.md).
