# MAX: a charged sphere in prescribed rotation and vibration

[Task specification](PRIORITY_SPECS.md) · [Code](max_sphere.py) · [Receipt](max_sphere_results.json) · [Tests](test_max_sphere.py) · [NumPy and SciPy cross-check](test_max_sphere_reference.py) · [Cone and spheroid](MAX_CONE.md)

Run `python -m omega.max_sphere` from the repository root for the receipt, and `python -m unittest omega.test_max_sphere omega.test_max_sphere_reference` for the checks. The module uses the standard library only.

This is the Maxwell boundary problem that the MAX row asks for, solved in closed form for a sphere. It is a calculation. It reports no measurement and models no device. No physical success.

## Result

The largest energy flux at the surface of the sphere is

    S = (σ²/ε₀) · sqrt( (v_rot/3)² + (g · v_vib)² )

Here σ is the surface charge density, v_rot the equatorial spin speed and v_vib the vibration speed. The factor g depends only on kR, which compares the radius of the sphere with the wavelength of the vibration. It is 1 for a slow vibration. It never exceeds `[receipt: omega/max_sphere_results.json :: bound.surface_gain_maximum = 1.2157]` when the charge is bound to the surface, or `[receipt: omega/max_sphere_results.json :: conductor.surface_gain_maximum = 1.4679]` on a conductor.

So the flux is σ²/ε₀ times a speed no larger than about 1.5 times the surface speed. At a fixed speed it does not grow with frequency, and it does not build up with time.

With a surface field of 10¹¹ V/m and both speeds at 10⁴ m/s, each beyond any material:

| Case | Largest flux, W/m² | Orders of magnitude below 10³³ |
| --- | --- | --- |
| A sphere moving rigidly, either boundary condition | `[receipt: omega/max_sphere_results.json :: rigid.surface_peak_flux_W_m2 = 9.3331e14]` | `[receipt: omega/max_sphere_results.json :: rigid.orders_below_claim = 18.030]` |
| Bound charge, any frequency, at the surface | `[receipt: omega/max_sphere_results.json :: bound.surface_peak_flux_W_m2 = 1.1162e15]` | `[receipt: omega/max_sphere_results.json :: bound.orders_below_claim_at_surface = 17.952]` |
| Conductor, any frequency, anywhere | `[receipt: omega/max_sphere_results.json :: conductor.surface_peak_flux_W_m2 = 1.3328e15]` | `[receipt: omega/max_sphere_results.json :: conductor.smallest_orders_below_claim = 17.875]` |
| Inside a hollow bound-charge shell, 10 m radius at 10¹⁵ Hz | `[receipt: omega/max_sphere_results.json :: bound.focus.8.interior_flux_W_m2 = 1.0953e26]` | `[receipt: omega/max_sphere_results.json :: bound.smallest_orders_below_claim = 6.9604]` |

The same gap without any ceiling on the field: to reach 10³³ W/m² at 10⁴ m/s, the conductor would need a surface field of `[receipt: omega/max_sphere_results.json :: conductor.field_needed_for_claim_V_m = 8.662e19]` V/m. That is `[receipt: omega/max_sphere_results.json :: conductor.field_needed_over_schwinger = 65.46]` times the Schwinger field, at which the vacuum itself breaks down into pairs.

These are figures for a sphere, and shape changes the rigid one only a little. A cone lowers it by about half. A flattened spheroid raises it, by a factor of at most `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum_over_sphere = 1.3416]`, to `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.flux_W_m2 = 1.2522e15]` W/m², which is `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.orders_below_claim = 17.902]` orders below the claim. [MAX_CONE.md](MAX_CONE.md) has both.

The last row of the table is the one case that comes closer, and it is discussed under [Inside a hollow shell](#inside-a-hollow-shell). It needs in-phase vibration at a frequency times radius `[receipt: omega/max_sphere_results.json :: rigid.ten_orders_threshold_over_rigid_limit = 5.2588e10]` times beyond what rigid motion of a solid allows. A conductor has no vibration field inside at all.

## Model

A sphere of radius R carries uniform surface charge σ, so the field at its surface is σ/ε₀. It rotates about the z axis at angular velocity ω and vibrates along z with velocity Re[V exp(−iΩt)]. Write k = Ω/c. The motion is prescribed. The fields follow from Maxwell's equations and nothing else.

The vibration is treated to first order in its amplitude a = V/Ω, and both motions to first order in v/c. The neglected terms are of relative size a/R and (v/c)². Where the gains are largest, a/R is `[receipt: omega/max_sphere_results.json :: conductor.amplitude_over_radius_at_maximum = 3.8986e-5]` for the conductor and `[receipt: omega/max_sphere_results.json :: bound.amplitude_over_radius_at_maximum = 2.5947e-5]` for bound charge at the speed ceiling. The expansion is not small inside the rigid limit, and the section on that limit says what supports the result there.

Two boundary conditions are solved, because they differ once the sphere is not small against the wavelength.

- **Bound charge.** The charge is fixed to a thin hollow shell, as on an insulator. The current is the charge carried by the motion and nothing more.
- **Conductor.** The charge is free to move on a perfect conductor. Currents are induced until no field lies along the moving surface, and no vibration field enters the body.

The MAX task names a conducting sphere. The bound-charge shell was solved first. It is kept because it brackets the answer from the other side and because it has the interior field that the conductor lacks.

## Solution

The vibration field has the vector potential A = f(r) ẑ. Then B_φ = −f′ sin θ, and away from the surface E = (ic/k) ∇×B. Outside the sphere f = C exp(ikr)/r, with

    C = μ₀σVR² j₀(kR)                           bound charge
    C = μ₀σVR² exp(−ikR) / (1 − ikR − (kR)²)    conductor

Inside, the bound-charge shell holds the standing wave f = μ₀σVR exp(ikR) j₀(kr), and the conductor holds nothing. The conductor's constant follows from one condition: the field along the displaced surface must vanish, which requires E_θ = σa sin θ/(ε₀R) at r = R. Rotation adds a uniform interior field (2/3)μ₀σRω and a dipole outside. The charge adds a Coulomb field outside.

| Quantity | Bound charge | Conductor |
| --- | --- | --- |
| Surface gain g, the tangential field in units of μ₀σV | \|j₀(kR)\| sqrt(1 + (kR)²) | sqrt((1 + (kR)²)/(1 − (kR)² + (kR)⁴)) |
| Largest gain | 1.2157 at kR = `[receipt: omega/max_sphere_results.json :: bound.surface_gain_argmax_kR = 1.2855]` | 1.4679 at kR = `[receipt: omega/max_sphere_results.json :: conductor.surface_gain_argmax_kR = 0.85560]` |
| Radiated power over the Larmor power | j₀(kR)² | 1/(1 − (kR)² + (kR)⁴) |
| Self-force amplitude in units of Q²V/(12πε₀cR²) | exp(2ikR) − 1 | 2ikR/(1 − ikR − (kR)²) |
| Field inside | Standing wave | None |

The bound-charge self-force is the Sommerfeld–Page delay form, F(t) = Q²/(12πε₀cR²) [v(t − 2R/c) − v(t)]. Both self-forces reduce at low frequency to −m dv/dt plus the Abraham–Lorentz term, with the same electromagnetic mass m = (4/3)U/c², where U = Q²/(8πε₀R).

## Checks

Each closed form is compared with something that does not share its derivation. Every residual in the receipt is below 1e-9, and `omega/test_max_sphere.py` asserts that. The residuals are roundoff, so they are not quoted here as results.

| Closed form | Checked against |
| --- | --- |
| Rotation field | Biot–Savart quadrature over the surface current |
| Vibration potential | Quadrature of the retarded potential over the shell, with no multipole expansion |
| Vibration magnetic field, both boundary conditions | Retarded Biot–Savart quadrature of each surface current. For the conductor the same quadrature returns zero inside the body |
| Electric field | Faraday's law by finite differences. The field was built from Ampère's law, so this is independent |
| Conductor boundary condition | The tangential field on the displaced surface, evaluated directly |
| Radiated power | Flux integrals through spheres of three radii, and the Larmor limit |
| Self-force | The fields at the surface: the mean field on the charge when it is bound, the Maxwell stress on the conductor |
| Energy | Mechanical power fed to the sphere against radiated power, and the Poynting theorem at every instant in source-free shells |
| Energy with the sphere inside | The balance at every instant in a ball that contains the sphere, split as described under acceptance point 3 |
| Slow motion at any amplitude | The exact retarded field of a shell moved by up to its own radius, summed element by element, for the magnetic field in mid-swing and the electric field at a turning point |

`omega/test_max_sphere_reference.py` repeats the field, power and maximum checks with SciPy's Bessel functions, NumPy's quadrature rule and SciPy's root finder in place of the module's own. A further recomputation written without the module, with 40-digit arithmetic where differences are small, agreed with every figure cited in this document to eight digits or better. What remains is the difference between the 2018 and 2022 CODATA constants. The energy balance with the sphere inside the ball was recomputed the same way, in 30-digit arithmetic, and closes to the last digit, with all five of its terms of comparable size. Those runs are not tracked.

The receipt is the same on Python 3.12 and 3.13. On 3.10 and 3.11 five values differ at the level of roundoff, because `sum` changed in 3.12. `verify_receipts.py omega.max_sphere` passes on all four.

## Findings

### The surface flux has a bounded coefficient

Rotation alone gives `[receipt: omega/max_sphere_results.json :: rotation_surface_coefficient = 0.33333]` of σ²v/ε₀ at the equator. Vibration alone gives g of it. The two fluxes are perpendicular at the equator and add in quadrature. With equal speeds the coefficient is at most `[receipt: omega/max_sphere_results.json :: bound.combined_surface_coefficient = 1.2606]` for bound charge and `[receipt: omega/max_sphere_results.json :: conductor.combined_surface_coefficient = 1.5053]` for a conductor. A direct search of the full field over angle and phase returns the same values.

Outside the body the flux falls with distance at every frequency, so the surface value is the largest there is outside.

This flux is not radiated power. It is field energy carried round with the surface. The radiated intensity is smaller by a factor of order v/c.

### Inside the rigid limit the two bodies agree

The motion is prescribed as rigid at every frequency. A solid moves that way only below its first elastic resonance, where ΩR is of the order of its speed of sound. Trachenko and co-authors bound the speed of sound in condensed matter at ordinary pressure by α c sqrt(mₑ/2m_p) = `[receipt: omega/max_sphere_results.json :: rigid.sound_speed_bound_m_s = 3.6101e4]` m/s, about twice the speed in diamond. Taking ΩR equal to that bound is generous to the claim. It gives kR ≤ `[receipt: omega/max_sphere_results.json :: rigid.kR_ceiling = 1.2042e-4]`, or a frequency times radius of at most `[receipt: omega/max_sphere_results.json :: rigid.frequency_radius_ceiling_Hz_m = 5745.6]` Hz·m.

Within that limit the two boundary conditions agree. The gain differs from one by at most `[receipt: omega/max_sphere_results.json :: rigid.surface_gain_deviation = 1.45e-8]`, and out to three radii the magnetic field differs from v × E/c² by at most `[receipt: omega/max_sphere_results.json :: rigid.convected_field_deviation = 7.25e-8]`. That is the field of charge carried along with its static field, which is the Lorentz transformation of an electrostatic field and holds for a body of any shape. The flux for translation is then ε₀E²v times the sine of the angle between the field and the velocity. The coefficient with equal speeds is `[receipt: omega/max_sphere_results.json :: rigid.combined_surface_coefficient = 1.0541]`.

At the speed ceiling the vibration amplitude at this limit is `[receipt: omega/max_sphere_results.json :: rigid.amplitude_over_radius = 0.27700]` of the radius, and larger at lower frequency. The first-order expansion is therefore not what supports the rigid figures. They rest on the statement above: slow motion carries the static field with it at any amplitude, with corrections of order (kR)² and (v/c)². The first-order formulas reduce to exactly that field in this limit, which is why the module can evaluate them there. `omega/test_max_sphere_reference.py` checks the statement without any expansion, for bound charge, by summing the retarded field of every surface element. In mid-swing, at amplitudes of 0.3 and 1 radius, the departure of the magnetic field from v × E/c² falls a hundredfold for each tenfold drop in kR. At a turning point, where the shell is at rest and its acceleration is largest, the electric field is the Coulomb field of the shell where it now is plus a field set by the acceleration alone. That added field is the same at amplitudes of 0.01, 0.3 and 1 radius, and what is left over again falls a hundredfold for each tenfold drop in kR. So neither field of slow motion depends on how far the shell has moved.

The conductor cannot be summed that way, because its surface charge is part of the answer. Its case rests on an argument that is checked in two places. The field a conductor must cancel along its surface is that acceleration field. Cancelling it takes an induced charge of −2σ(aR/c²) cos θ, where a is the acceleration, and the full conductor solution carries exactly that charge at low frequency: the ratio of the two is `[receipt: omega/max_sphere_results.json :: conductor.induced_charge_over_slow_limit = 1.0012]` at kR = 0.05, the difference being of order (kR)². Since the acceleration field does not depend on the amplitude, neither does the charge that screens it. This is a derivation supported by those two checks. It is not a solution for a conductor moved through a large amplitude.

The larger gains in the table above need kR near one, thousands of times beyond the rigid limit.

### The back-reaction never feeds the motion

At every frequency and for both boundary conditions, the work done by the field on the vibrating sphere over a cycle is minus the radiated power. It is never positive. The self-force therefore cannot supply the negative damping that the MHO row examines. MHO's own task, an explicit external drive with radiation reaction, is not done here.

The bound-charge shell radiates nothing when kR is a multiple of π. Radiationless motions of rigid extended charges are a known class and not a finding of this work. The conductor has no such zeros. At a fixed speed its radiated power peaks at kR = 1 and then falls as 1/(kR)², because the charge rearranges instead of following the motion.

### Neither sphere approaches a free-standing sheet

A free-standing sheet carrying surface current K radiates μ₀cK²/8 to each side, averaged over a cycle. Compared with a sheet carrying the same current as its own equator:

- The bound-charge sphere sends 4 sin²(kR) times as much from its equator. The wave sent inward crosses the interior and interferes with the wave sent outward. The ratio is `[receipt: omega/max_sphere_results.json :: bound.sheet_ratio_at_antinode = 4.0000]` at an interior antinode, `[receipt: omega/max_sphere_results.json :: bound.sheet_ratio_cavity_average = 2.0000]` on average and zero when kR is a multiple of π.
- The conductor sends 4(kR)²/(1 + (kR)²) times as much, `[receipt: omega/max_sphere_results.json :: conductor.sheet_ratio_at_kR_40 = 3.9975]` at kR = 40. All of its field lies on one side, so its surface field is μ₀K where the sheet has μ₀K/2. At large kR its current falls as 1/kR and its radiated power as 1/(kR)².

### Inside a hollow shell

The standing wave inside a hollow bound-charge shell carries an oscillating flux that averages to zero over a cycle. Its peak is `[receipt: omega/max_sphere_results.json :: bound.interior_flux_coefficient = 0.084431]` × (kR)² σ²V²/(ε₀c), and c times the peak energy density is `[receipt: omega/max_sphere_results.json :: bound.interior_energy_coefficient = 0.22222]` in the same units. Both grow as the square of frequency times radius. This is a spherical source focusing on its own interior.

| Radius, m | Frequency, Hz | Interior flux, W/m² | Orders of magnitude below 10³³ |
| --- | --- | --- | --- |
| 0.1 | 10¹² | `[receipt: omega/max_sphere_results.json :: bound.focus.1.interior_flux_W_m2 = 1.0953e16]` | `[receipt: omega/max_sphere_results.json :: bound.focus.1.orders_below_claim = 16.960]` |
| 0.1 | 10¹⁵ | `[receipt: omega/max_sphere_results.json :: bound.focus.2.interior_flux_W_m2 = 1.0953e22]` | `[receipt: omega/max_sphere_results.json :: bound.focus.2.orders_below_claim = 10.960]` |
| 10 | 10¹² | `[receipt: omega/max_sphere_results.json :: bound.focus.7.interior_flux_W_m2 = 1.0953e20]` | `[receipt: omega/max_sphere_results.json :: bound.focus.7.orders_below_claim = 12.960]` |
| 10 | 10¹⁵ | `[receipt: omega/max_sphere_results.json :: bound.focus.8.interior_flux_W_m2 = 1.0953e26]` | `[receipt: omega/max_sphere_results.json :: bound.focus.8.orders_below_claim = 6.9604]` |

The interior flux comes within ten orders of the claim once frequency times radius exceeds `[receipt: omega/max_sphere_results.json :: bound.ten_orders_frequency_radius_Hz_m = 3.0215e14]` Hz·m. At the rigid limit it is `[receipt: omega/max_sphere_results.json :: rigid.interior_flux_W_m2 = 5.7302e-3]` W/m², against 9.3 × 10¹⁴ at the surface.

The rows above the rigid limit describe a shell whose every point is driven in phase at a frequency its own material could not carry across it. Nothing in Maxwell's equations forbids prescribing that, which is why it is reported. It is not a rigid solid.

## Against the MAX specification

The specification is in [PRIORITY_SPECS.md](PRIORITY_SPECS.md). Its acceptance, falsification and stop conditions are not changed by this result. Its baseline and first bound are updated, and the outcome is recorded there.

**Acceptance.**

1. Static limit: met. Biot–Savart quadrature reproduces the rotating sphere's field, the uniform interior value included, to better than 1e-9.
2. Radiative limits: met for the small sphere. At kR = 10⁻³ the radiated power is `[receipt: omega/max_sphere_results.json :: bound.larmor_limit_ratio = 0.99999967]` of the Larmor power for bound charge and `[receipt: omega/max_sphere_results.json :: conductor.larmor_limit_ratio = 1.0000010]` for the conductor, the differences being the expected corrections of order (kR)². The clause about a flat face approaching the sheet result was mis-specified. A sphere has no flat face, and the sheet value E = μ₀cK/2 belongs to a sheet that radiates to both sides. The section above gives what was computed instead.
3. Poynting's theorem: met. In the cycle average the mechanical power fed to the sphere equals the radiated power. At every instant the theorem holds in source-free shells on either side of the surface, and in a ball that contains the sphere. The last of these was open in the first version of this document, which said it needed second-order fields. It does not. Split the field into the Coulomb field of the charge where it now is and the rest. The Coulomb part changes its energy in the ball at a rate known in closed form, because the ball is no longer centred on the charge. Its cross term with the rest reduces to a surface integral of first-order fields. The rest is regular on the surface, so its energy and its flux can be integrated straight across. The second-order fields enter only through their flux through a sphere, and the enclosed charge fixes that. The five terms then sum to the power fed in, to roundoff, for both boundary conditions, for balls of two sizes and at every phase tested. The solution has no mesh or time step to halve. The tests refine the quadrature instead.
4. Peak flux reported: the tables above.

**Falsification.** The condition reads: the flux claim is retired under Maxwell–Lorentz electrodynamics if the solved peak flux, for every charge density and speed a solid can sustain, stays more than ten orders of magnitude below the claimed value.

- For the body the task names, a conducting sphere, the condition is met at every frequency and radius: `[receipt: omega/max_sphere_results.json :: conductor.ten_orders_met_everywhere = true]`.
- For a sphere moving rigidly, with either boundary condition, it is met: `[receipt: omega/max_sphere_results.json :: rigid.ten_orders_met = true]`. It is met as well for the cones and for spheroids of any flattening ([MAX_CONE.md](MAX_CONE.md)).
- For a hollow bound-charge shell driven in phase at any frequency, it is not met everywhere: `[receipt: omega/max_sphere_results.json :: bound.ten_orders_met_everywhere = false]`. It is met at the surface, `[receipt: omega/max_sphere_results.json :: bound.ten_orders_met_at_surface = true]`, and fails inside the shell beyond the frequency times radius given above.

The condition bounds charge density and speed. It was written before the interior field was known, it puts no limit on frequency times size, and it does not say whether the third case counts. The row has not been retired here. That decision is the maintainer's.

**Stop rule.** The rule reads: stop after the sphere if (3) closes and the peak flux respects the ceiling. Point (3) closes as described. The ceiling it refers to was not a ceiling, as the next section explains: the exact maximum is 1.5053 times it. With the exact maximum in its place the rule is reached. The cone has since been solved ([MAX_CONE.md](MAX_CONE.md)). It lowers the flux: its coefficient is `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.combined.coefficient = 0.53322]` at a half-angle of 30° and `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.combined.coefficient = 0.62280]` at 15°, against 1.0541 for the sphere. For translation that had to be so, because within the rigid limit the field is the static field carried along whatever the shape, and the flux is at most ε₀E²v for the largest field on the surface. For spin it did not have to be so, and it is not true of every shape: a flattened spheroid exceeds the sphere.

## Corrections to the first bound

`omega/priority_bounds.py` was written before this solution and was wrong in two statements and incomplete in a third.

- It called ε₀E²v a ceiling and said the tangential field at the surface is at most μ₀K. It is a scale. The exact coefficient is a third for rotation and up to 1.2157 or 1.4679 for vibration. The statement holds only in the static limit. The function is now `surface_flux_scale`.
- It called the unbounded sheet the most favourable radiator. Neither sphere approaches the sheet, and with the same surface current each sends up to four times the sheet's intensity from its equator.
- It did not consider the field inside a hollow shell, which grows as (kR)².

Three receipt keys in `omega/priority_bounds_results.json` were renamed so that none reads as a limit: `convective_flux_ceiling_W_m2` to `surface_flux_scale_W_m2`, `radiated_flux_ceiling_W_m2` to `sheet_radiated_flux_W_m2`, and `pais_flux_shortfall` to `claim_over_surface_scale`. Their values are unchanged. The order-of-magnitude conclusion at the surface is unchanged too: 17.9 to 18.0 orders, against the 18.05 first quoted.

## Limits

- First order in the vibration amplitude and in v/c.
- The motion is prescribed. Nothing here says how it is driven or what it costs to drive.
- A perfect conductor and an ideal thin insulating shell. No conductivity, permittivity or strength is modelled. A real metal stops screening above its plasma frequency.
- Uniform charge on a sphere. Cones and spheroids are in [MAX_CONE.md](MAX_CONE.md), as conductors only.
- The rigid figure for the conductor at large amplitude rests on the argument given under the rigid limit, not on a solution at large amplitude.
- Classical electrodynamics in vacuum. A claim that rests on physics beyond Maxwell and Lorentz is not tested here. The PAIS row gives the size of the leading vacuum correction at this field.
- The claimed 10³³ W/m² is the value recorded in [R34.md](R34.md). Reading equations 2–3 of the source against their own definitions is the PAIS row's task and is not done here.
- The bound on the speed of sound leaves out the pressure term and so holds at ordinary pressures.

## Sources

- Rotating charged shell and the self-force of a rigid charge: Griffiths, *Introduction to Electrodynamics*; Jackson, *Classical Electrodynamics*.
- Name and form of the Sommerfeld–Page equation for a uniformly charged shell: Silagadze, Am. J. Phys. 92, 864 (2024), https://doi.org/10.1119/5.0156685 (not read in full). The formula used here was checked against the fields, not taken from the paper.
- Radiationless motions of rigid extended charges: Goedecke, Phys. Rev. 135, B281 (1964), https://doi.org/10.1103/PhysRev.135.B281 (not read in full).
- Upper bound on the speed of sound: Trachenko, Monserrat, Pickard and Brazhkin, Sci. Adv. 6, eabc8662 (2020), https://doi.org/10.1126/sciadv.abc8662 , read in its arXiv version 2004.04818. It gives the bound as about 36,100 m/s, about twice the speed in diamond.
- Schwinger field: as cited in [PRIORITY_SPECS.md](PRIORITY_SPECS.md).
