# OMEGA priority task specifications

[Active priorities](CONSOLIDATED_RESEARCH_TODO.md) · [Original proposals](RESEARCH_ARCHIVE.md) · [R34 results and sources](R34.md) · [First-bound screens](priority_bounds.py) · [MAX sphere solution](MAX_SPHERE.md) · [MAX cone solution](MAX_CONE.md)

One specification per row of the active table. The archive keeps the original entries as short topic labels; the rows below are the units of work. Each states what would have to be true, what counts as done, what result retires the row, and when to stop without an answer. Nothing here reports a measurement or raises an evidence stage. No physical success.

## How a row leaves the table

A row leaves the active table in exactly one of three ways, and the way is recorded with it.

- **Accepted.** The acceptance condition is met. This closes the task. It supports the claim under test only where the specification says so, and no row goes beyond stage B1 without laboratory data.
- **Falsified.** The falsification condition is met. The row is retired with the result.
- **Stopped.** The stop rule is reached. The row is recorded as underdetermined, with what was missing.

Passing tests is not an exit. A green run shows that code does what it was written to do; only the three conditions above close a row.

## Blocking input

Each row names the hardest kind of input needed to close it.

| Class | Meaning | Rows |
| --- | --- | --- |
| in-repo | Computation on what the repository already holds | 7 |
| public-record | Openly published documents or data | 5 |
| archival | Records held by third parties, which may not exist | 4 |
| laboratory | A physical measurement | 3 |

## Numbers

A value cited in square brackets as `receipt:` followed by a file, a key and the value is read from that tracked receipt, and `omega/test_priority_specs.py` checks it to the digits quoted, here, in [MAX_SPHERE.md](MAX_SPHERE.md) and in [MAX_CONE.md](MAX_CONE.md). `verify_receipts.py` regenerates those receipts from their generators. First bounds come from `omega/priority_bounds.py`, whose assumptions are deliberately generous: a bound that falls orders of magnitude short of a claim closes it under the stated physics, and one that does not fall short proves nothing. A first bound is a screen, not a solution. The MAX solve found two wrong statements in one of them, recorded under [Recorded outcomes](#recorded-outcomes). Other numbers are quoted from the linked source and are not machine-checked.

## Summary

| Row | Priority | Blocking input | First bound |
| --- | --- | --- | --- |
| PAIS | P0 | public-record | Surface fields against the Schwinger field |
| MHO | P0 | in-repo | Energy identity only |
| MAX | P0 | in-repo | Surface flux, eighteen orders short |
| FD | P0 | public-record | One force scale from c and G |
| SPACETIME | P0 | in-repo | Existing R3.2 bound |
| VTX | P0 | in-repo | None |
| SO | P0 | public-record | Fixed target, not a bound |
| BEC | P0 | in-repo | None |
| GRB | P0 | archival | Casimir stress, internal |
| R33 | P0 | laboratory | Zero net force |
| COR | P0 | in-repo | None |
| LIT | P0 | archival | None |
| MAT | P1 | laboratory | None |
| GO | P1 | laboratory | Probe recoil negligible |
| RAD | P1 | in-repo | Irradiance times area |
| MOR | P1 | archival | Collector area |
| FUS | P1 | public-record | Ignition triple product |
| PCFD | P1 | public-record | As FUS |
| RICH | P2 | archival | None |

## PAIS · P0

- **Claim under test.** A charged surface under rapid spin and vibration produces an electromagnetic energy flux of order 10³³ W/m² (AIAA 2017-5343, eq. 2–3), enough to polarise the vacuum and reduce the inertial mass of the craft that carries it.
- **Baseline.** The unit-prefactor arithmetic leaves a factor of `[receipt: omega/r34_results.json :: pais_eq2_unit_prefactor_ratio = 1000000000000]` unexplained, and that factor carries units ([R34.md](R34.md)). The originating institution has reported on its own tests: NAWCAD stated that it tested the effect from October 2016 to September 2019 at a cost of about USD 508,000, could not prove it, has done no further research and has not passed the project to any other organisation ([The War Zone, 1 February 2021](https://www.twz.com/39012/the-navy-finally-speaks-up-about-its-bizarre-ufo-patent-experiments)). Test documents released under FOIA were described a week earlier ([The War Zone, 26 January 2021](https://www.twz.com/38937/navy-ufo-patent-documents-talk-of-spacetime-modification-weapon-detail-experimental-testing)).
- **Task.** (1) Tabulate every symbol in eq. 2–3 with its definition, unit and source page, and state whether any documented set of definitions makes the equations dimensionally consistent. (2) Obtain the released NAWCAD test documents themselves, not the reporting about them, and extract the test-article parameters and every measured quantity. (3) Evaluate eq. 2–3 and the MAX surface flux ([MAX_SPHERE.md](MAX_SPHERE.md)) for those parameters and compare both with what was measured.
- **Blocking input.** public-record
- **Acceptance.** A symbol table with no undefined entry; the primary test documents stored with content hashes; one table of claimed, Maxwell-predicted and measured values for the tested article. This closes the task at stage B0. It does not support the claim.
- **Falsification.** The row is retired as "tested by the originating institution, not demonstrated" if the released documents report no measurement above the Maxwell–Lorentz prediction for the test article. It is retired as "ill-posed" if no documented definitions make eq. 2–3 dimensionally consistent.
- **Stop rule.** If the primary documents cannot be obtained after one documented request for the released records, record the NAWCAD statement as the standing experimental result and stop. Do not build a model to fill the gap.
- **First bound.** Vacuum polarisation needs fields near the Schwinger field, `[receipt: omega/priority_bounds_results.json :: schwinger_field_V_m = 1.3233e18]` V/m. A surface field of 10¹¹ V/m, above the field at which any metal evaporates, is `[receipt: omega/priority_bounds_results.json :: surface_field_over_schwinger = 7.5569e-8]` of that. There the leading nonlinear vacuum term is `[receipt: omega/priority_bounds_results.json :: vacuum_nonlinearity_at_ceiling = 2.9478e-19]` of the Maxwell term.

## MHO · P0

- **Claim under test.** The oscillator in the Pais derivation gains energy through its own motion, written as negative damping x″ − 2g x′ + ω²x = 0, and that gain is available as power.
- **Baseline.** The reconstruction integrates stably and its energy growth equals the pump work, `[receipt: omega/r34_results.json :: unit_mass_negative_damping.pump_work = 26.458]` per unit mass with ledger residual `[receipt: omega/r34_results.json :: unit_mass_negative_damping.energy_residual = -3.1773e-10]`. Nothing identifies the pump.
- **Task.** Replace the −2g x′ term with an explicit electromagnetic drive: a charged mass on a spring in a prescribed external field, with radiation reaction in the Landau–Lifshitz form, which has no runaway solutions. Integrate the oscillator, the radiated energy and the work done by the external field together, in one ledger.
- **Blocking input.** in-repo
- **Acceptance.** (1) Mechanical energy plus radiated energy minus work done by the external field is constant to 1e-9 relative under step halving, with the Schott acceleration-energy term carried explicitly so that the balance holds at every instant and not only on average. (2) Cycle-averaged power into the oscillator equals power drawn from the field minus radiated power, to the same tolerance. (3) With the field switched off the energy decays at the radiation-damping rate q²ω²/(6πε₀mc³), checked against the closed form.
- **Falsification.** The power claim is retired if net energy gain never exceeds the energy drawn from the identified source in any tested drive. Under Maxwell–Lorentz dynamics that is the expected outcome, and reaching it reduces "negative damping" to an ordinary driven oscillator.
- **Stop rule.** If MHO-01 cannot recover a drive from the original derivation, test the two generic drives, a resonant field and a parametric modulation of stiffness, and stop. An unspecified pump is not a hypothesis.
- **First bound.** None is numeric until the derivation supplies parameters. The bound is the identity already in the receipt: growth at rate g costs 2g v² of pump power per unit mass at every instant.

## MAX · P0

- **Claim under test.** Maxwell's equations, applied to a charged surface in prescribed spin and vibration, give the flux scaling of PAIS eq. 2–3.
- **Baseline.** A dimension filter for generated terms (`omega/sparse_terms.py`) and an optical momentum control, `[receipt: omega/r34_results.json :: external_light_1W_1s.external_force_N = 3.3356e-9]` N per absorbed watt. The sphere is now solved in closed form, for bound charge and for a conductor ([MAX_SPHERE.md](MAX_SPHERE.md)). The cone is solved numerically as a conductor, with spheroids as its check ([MAX_CONE.md](MAX_CONE.md)).
- **Task.** Solve the Maxwell boundary problem for a uniformly charged conducting sphere, then a cone, with prescribed rotation and axial vibration: the fields everywhere outside, and the Poynting flux integrated over a closed surface around the body.
- **Blocking input.** in-repo
- **Acceptance.** (1) Static limit: the rotating sphere reproduces the uniform interior field (2/3)μ₀σRω to 1e-9. (2) Radiative limits: a rigidly vibrating sphere much smaller than the wavelength radiates the Larmor power q²a²/(6πε₀c³), and a flat face much larger than the wavelength approaches the sheet result E = μ₀cK/2. (3) Poynting's theorem closes: surface-integrated flux plus the rate of change of field energy equals the mechanical power fed to the moving charges, to 1e-6 under mesh and time-step halving. (4) The computed peak flux is reported against the two ceilings below.
- **Falsification.** The flux claim is retired under Maxwell–Lorentz electrodynamics if the solved peak flux, for every charge density and speed a solid can sustain, stays more than ten orders of magnitude below the claimed value. The first bound already places it eighteen orders below.
- **Stop rule.** Stop after the sphere if (3) closes and the peak flux respects the ceiling. The cone adds geometry, not physics.
- **First bound.** Take a surface field of 10¹¹ V/m and a speed of 10⁴ m/s, both beyond any material. The flux carried with the surface is of order ε₀E²v = `[receipt: omega/priority_bounds_results.json :: surface_flux_scale_W_m2 = 8.8542e14]` W/m², and the claim exceeds that by a factor of `[receipt: omega/priority_bounds_results.json :: claim_over_surface_scale = 1.1294e18]`. A free-standing sheet carrying the same current radiates `[receipt: omega/priority_bounds_results.json :: sheet_radiated_flux_W_m2 = 7.3836e9]` W/m² to each side. These are scales, not ceilings, as an earlier version of this bound called them: the solved sphere exceeds the first by a factor of at most `[receipt: omega/max_sphere_results.json :: conductor.combined_surface_coefficient = 1.5053]`.

## FD · P0

- **Claim under test.** A "Superforce" of magnitude c⁴/G is a physical agent with consequences beyond dimensional analysis, and the coefficients in the Pais papers follow from the primary sources they cite.
- **Baseline.** Two external comparisons are linked in [R34.md](R34.md): insulating LK-99 crystals and a null result for the weight of a spinning gyroscope. No coefficient has been traced to its source.
- **Task.** (1) For every numerical coefficient in the papers listed under FD-01 to FD-04, record the cited source, the page, and whether that source contains the value. (2) List each published version of the Superforce with its prefactor.
- **Blocking input.** public-record
- **Acceptance.** A coefficient table with one row per coefficient and a verdict from {traced, cited but absent, uncited}; a version table giving each prefactor as a pure number times c⁴/G.
- **Falsification.** The Superforce is retired as a restatement of the Planck force if every version reduces to a pure number times c⁴/G and none yields a prediction that differs from general relativity in a measurable quantity. A coefficient is struck from all downstream use if its cited source does not contain it.
- **Stop rule.** Stop at the version table if no version states a measurable prediction. A citation chain that returns to the same author (FD-18, FD-19) counts as uncited.
- **First bound.** c and G form exactly one force, c⁴/G = `[receipt: omega/priority_bounds_results.json :: planck_force_N = 1.2103e44]` N. The other forms in the literature differ only by a pure number: c⁴/4G = `[receipt: omega/priority_bounds_results.json :: planck_force_quarter_N = 3.0256e43]` N, the maximum-force conjecture, and c⁴/8πG = `[receipt: omega/priority_bounds_results.json :: planck_force_einstein_N = 4.8155e42]` N, the inverse Einstein coupling. Dimensional analysis cannot choose among them or supply a mechanism for any of them.

## SPACETIME · P0

- **Claim under test.** A material state can change how a body couples to gravity, or to a scalar partner of gravity, strongly enough to matter for lift without violating weak-field tests.
- **Baseline.** Exact reciprocal force enclosures for finite sources (`omega/r16.py`) and a bounded scalar–material action family with a Yukawa screen (`omega/r23_action.mjs`). The linear version of the mechanism is already closed: `[receipt: results_r32.json :: bound_m_s2 = 8.2513e-21]` m/s² for a 10 T-equivalent source, short of 0.9 g by a factor of `[receipt: results_r32.json :: gap_to_90pct_g = 1.0696e21]`.
- **Task.** Freeze the R23 action as fitted. Predict the vertical force for three geometries it has not seen (a sphere above a slab, two coaxial rings, a torsion-balance pair) with the R16 enclosures. Then impose the weak-field constraints as inequalities on the same parameters: the MICROSCOPE composition bound, the Cassini bound γ − 1 = (2.1 ± 2.3) × 10⁻⁵, and inverse-square tests at the model's range.
- **Blocking input.** in-repo
- **Acceptance.** Force intervals for the three held-out geometries from the frozen model, with source and probe exchanged to confirm reciprocity; the admissible parameter region after the constraints, stated as an interval, empty or not; the largest lift-to-weight ratio inside that region.
- **Falsification.** The row is retired if the largest admissible lift-to-weight ratio is below 1e-6, the reference signal of one milligram on the proposed 1 kg apparatus (RESEARCH_MASTER section 5). A coupling that survives only by being switched off in every tested state is recorded as untested, which is not the same as allowed.
- **Stop rule.** Stop if the frozen model cannot be evaluated on a held-out geometry without refitting. A model that must be refitted for each geometry has no predictive content to constrain.
- **First bound.** The R3.2 figure above. A state-dependent coupling escapes it only through nonlinearity or screening, and any such escape must still pay the activation energy that R3.6 accounts for separately.

## VTX · P0

- **Claim under test.** Vortex structure in a driven medium, identified by phase winding, is a robust state that could carry a force. Only the first half is testable now.
- **Baseline.** `omega.r34.winding` returns the winding of a sampled closed contour and refuses any adjacent phase jump within 1e-10 of π. It assumes non-zero samples and steps below π, so aliasing between samples goes undetected.
- **Task.** Generate complex fields with planted vortex charges on a grid (single vortices of charge ±1 and ±2, a dipole, a 4 × 4 lattice). Compute the winding of every plaquette and of large contours at three resolutions. Add an explicit test for contours that pass within one cell of a zero.
- **Blocking input.** in-repo
- **Acceptance.** (1) Total winding inside each large contour equals the planted charge at every resolution. (2) Plaquette windings sum exactly to the large-contour value. (3) Every contour passing within one cell of a core is rejected as ambiguous and none is assigned a wrong integer. (4) An under-sampled contour, with true steps above π, is detected by disagreement between resolutions.
- **Falsification.** The winding diagnostic is withdrawn from evidence use if any planted configuration returns a wrong integer without raising. As a force lead the row is retired if, after VTX-33, no candidate links a winding number to a force on the whole body that does not pass through an external fluid. Lift on a vortex in a fluid is aerodynamic lift, which the mission excludes.
- **Stop rule.** Stop at the method validation. Do not simulate vortex dynamics until a candidate states which measurable force depends on the winding.
- **First bound.** None. No force is claimed yet, so there is nothing to bound.

## SO · P0

- **Claim under test.** The equation generator recovers physical laws of self-organisation, not only normal forms it was built to contain.
- **Baseline.** From exact synthetic derivatives the generator returns dA/dt = rA − A³ (`[receipt: omega/r34_results.json :: synthetic_normal_form.0.passes = true]`). [R34.md](R34.md) states that this is a normal form and not a derivation of the Bénard threshold.
- **Task.** (1) Take published measurements of convective amplitude or heat transport against Rayleigh number near onset, between rigid plates, for two fluids of different Prandtl number. (2) Fit the generator on the first fluid only, with the Rayleigh number as an explicit dimensionless input, and read the onset from the fitted law. (3) Predict the onset for the second fluid before looking at its data.
- **Blocking input.** public-record
- **Acceptance.** The predicted critical Rayleigh number for the held-out fluid lies within the stated experimental uncertainty of its measured onset, and that interval also contains the linear-stability value `[receipt: omega/priority_bounds_results.json :: rayleigh_rigid_rigid = 1707.76]` at wavenumber `[receipt: omega/priority_bounds_results.json :: rayleigh_rigid_rigid_wavenumber = 3.1163]`, which the repository computes independently of the generator. The prediction must not vary with Prandtl number, because the linear threshold does not.
- **Falsification.** The generator is relabelled a normal-form fitter in every document, and the row leaves P0, if the held-out prediction falls outside that interval or varies with Prandtl number.
- **Stop rule.** Stop if no dataset states uncertainties for both fluids. A threshold read off a figure without error bars cannot test anything.
- **First bound.** A fixed target, not a bound: 1707.76 for rigid plates and 27π⁴/4 = `[receipt: omega/priority_bounds_results.json :: rayleigh_free_free = 657.511]` for stress-free ones. A generator that cannot tell these boundary conditions apart has not learned the physics.

## BEC · P0

- **Claim under test.** The coherent transfer in the R32 network reflects a collective quantum state, not only the phases imposed by its drives.
- **Baseline.** Two R32 drive settings share the same squared drive order, `[receipt: omega/r34_results.json :: r32_phase_counterexample.squared_drive_order = 0.5]`, yet transfer `[receipt: omega/r34_results.json :: r32_phase_counterexample.first.efficiency = 0.77410]` and `[receipt: omega/r34_results.json :: r32_phase_counterexample.second.efficiency = 0.0048260]` of the energy. A drive-phase order parameter therefore cannot identify the output. The model is five classical complex amplitudes and contains no condensate.
- **Task.** Build the smallest many-body version: the same five modes and three-wave couplings as boson operators, damping switched off in both versions. Three-wave mixing does not conserve particle number; it conserves M = 4n₀ + 2n₁ + 2n₂ + n₃ + n₄, so evolve exactly in a Fock space truncated at M, from coherent states carrying the R32 seed phases, for M as large as memory allows. Compute the one-body density matrix ⟨aᵢ†aⱼ⟩ and its largest eigenvalue divided by its trace, the Penrose–Onsager condensate fraction, through the same drive protocol.
- **Blocking input.** in-repo
- **Acceptance.** (1) The classical R32 trajectory is recovered as M grows with the coupling rescaled to hold the classical limit fixed, the difference shrinking monotonically over at least three values of M. (2) Condensate fraction and transfer efficiency are reported together for every drive phase. (3) A phase-randomised initial state with the same mean occupations is run as the control.
- **Falsification.** The label "BEC" is dropped from R32-type results if the phase-randomised control reproduces the transfer contrast under the same drive phases, or if efficiency shows no dependence on condensate fraction across the phase scan. Either outcome means the drives alone set the result.
- **Stop rule.** Stop if the Fock space exceeds memory before three values of M are reached, and report the largest M completed. Do not replace the exact solve with a mean-field one, which assumes the answer.
- **First bound.** None for force. A condensate does not weigh less than its constituents, and R3.9 already shows relative-flow stiffness softening with no change in bulk inertia.

## GRB · P0

- **Claim under test.** Ordered multi-cavity structures, the Grebennikov cavity structural effect, exert a force that depends on their geometry and can offset weight.
- **Baseline.** RU2061509C1 supports a device description and no demonstrated lift ([R34.md](R34.md)). The R16 scan shows that mutual forces reverse exactly when source and probe are exchanged, so the internal geometry of a rigid body cannot lift the body that contains it.
- **Task.** (1) Locate the original measurement tables: the 1985 discovery application, the Zolotarev manuscripts and the Omsk archive file (GRB-21 to GRB-38). Record for each one of: obtained, located but not obtained, not located. (2) If any table reports a weight change, extract mass, geometry, instrument and controls. (3) Specify the matched control whether or not data are found: a hollow specimen and a solid specimen of equal mass, outer shape and surface material.
- **Blocking input.** archival
- **Acceptance.** A document register with a status for every item in GRB-21 to GRB-38; an extracted data table, or an explicit statement that no quantitative measurement was found; a control protocol naming the artifact channels it bounds (electrostatic, air currents, thermal, magnetic).
- **Falsification.** The row is retired as "no quantitative evidence" if no recovered document reports a mass, a force and an instrument together. If a laboratory comparison is ever run, it is retired on a null at 1e-6 of specimen weight with the metrology gates passed.
- **Stop rule.** Stop after two documented requests per archive. Translations of secondary retellings do not count as recovery.
- **First bound.** The one established geometry-dependent vacuum force is the Casimir stress. Between ideal plates 100 nm apart it is `[receipt: results_r37.json :: casimir.gaps.1.force_N = -13.001]` N per square metre, attractive, comparable to the weight of a sheet of 1.3 kg/m². It is an internal stress, and the R3.7 static accounting pairs it with an equal and opposite stress in the supporting material.

## R33 · P0

- **Claim under test.** Adaptive phase feedback on a coherent network improves energy transfer under conditions it was not tuned for, and that transfer bears on external force.
- **Baseline.** `metrology/window_impulse.py` corrects a support reading for internal momentum change and bounds the residual; its synthetic null gives an interval of ±19/60 µN ([R33_IMPULSE.md](R33_IMPULSE.md)). The R32 ledger gives `[receipt: omega/r34_results.json :: illustrative_r32_budget.efficiency = 0.67215]` useful transfer per net input under assumed, unmeasured efficiencies.
- **Task.** In-repo part: freeze the R32 feedback policy, then evaluate it on detunings drawn from outside the range used to select it, against the fixed-phase control at the same second-stage norm. Laboratory part: measure preparation efficiency, actuator loss and clock error on real hardware and replace the three assumed numbers in the ledger.
- **Blocking input.** laboratory
- **Acceptance.** In-repo: transfer with and without feedback on at least 20 held-out detunings, the policy hash recorded before evaluation, and the clock term propagated through `absolute_force`. Laboratory: each of the three ledger inputs replaced by a measured value with an uncertainty and a calibration record.
- **Falsification.** The adaptive claim is retired if the frozen policy's mean advantage over the fixed-phase control on held-out detunings is not positive beyond the spread across detunings. Whatever that result, internal transfer earns no lift credit: the corrected window impulse of a closed apparatus is zero at any efficiency.
- **Stop rule.** Do not tune the policy after seeing held-out results. One evaluation per frozen policy; a second policy is a second experiment and is reported as one.
- **First bound.** For lift, zero. Redistributing momentum inside a supported apparatus leaves the time-averaged support force equal to its weight. The ledger efficiency accounts for internal energy only.

## COR · P0

- **Claim under test.** None. This row is infrastructure: every cited source and every tracked result is traceable and reproducible.
- **Baseline.** `omega/replay.mjs` regenerates 17 Node receipts and `verify_receipts.py` replays 39 Python ones; all reproduce, after three stale receipts were regenerated. Both verifiers compare relatively, with absolute floors confined to residuals and to the paths declared in `receipt_policy.json`, which also declares the few looser tolerances and the reason for each. Sources are cited inline in prose, with no registry.
- **Task.** (1) Build a source registry with one record per cited DOI, patent or URL: title, authors, date retrieved, and a content hash or the reason none is stored. (2) Add a check that every link in `omega/*.md` appears in the registry. (3) Resolve each name in the Literature scope against one authority identifier, or mark it unresolved.
- **Blocking input.** in-repo
- **Acceptance.** `verify_receipts.py` and `omega/replay.mjs` exit zero in CI; the link check passes; every name in the Literature scope carries an identifier or an explicit "unresolved".
- **Falsification.** Not applicable to infrastructure. The failure condition is a cited source or tracked value that cannot be reproduced, and such an item is removed from evidence use until it can be.
- **Stop rule.** Do not add a person, a document or a receipt to the corpus while an existing one fails its check. Coverage of what is already cited comes before breadth.
- **First bound.** None. Nothing physical is claimed.

## LIT · P0

- **Claim under test.** None directly. This row supplies the documents the other rows are tested against.
- **Baseline.** [R34.md](R34.md) separates primary from secondary leads for the sources it cites. The archive's Literature scope names the priority documents and asks that missing ones be recorded explicitly.
- **Task.** For each priority document (the Pais interview and Navy FOIA release, Grebennikov application 32-ОТ-11170 and RU2061509C1, the Zolotarev manuscripts, Tesla US685957 and US685958, Moray application 550611 and US2460707A) record one status from {obtained with hash, located not obtained, not located}. For each claim a document makes, search once for a published criticism or failed replication and record what was found.
- **Blocking input.** archival
- **Acceptance.** A register with a status for every priority document and, for every obtained document, at least one recorded search for contradicting evidence with its result, including "none found".
- **Falsification.** Not applicable to a collection task. A claim whose only support is a document with status "not located" is marked unsupported in every row that uses it.
- **Stop rule.** Two documented attempts per document, then record the status and move on. Do not widen the search to the full registry until the priority documents are settled.
- **First bound.** None. Nothing physical is claimed.

## MAT · P1

- **Claim under test.** The bonded-rod model predicts the resonance of a magnetoelectric laminate from independent material properties, so that an anomalous response could be recognised as anomalous.
- **Baseline.** Nominal properties predict `[receipt: omega/r34_results.json :: r25_rod.predicted_Hz = 63960]` Hz against a published reference near `[receipt: omega/r34_results.json :: r25_rod.reference_Hz = 62000]` Hz. Matching the reference exactly needs an effective modulus of `[receipt: omega/r34_results.json :: r25_rod.inferred_modulus_Pa = 2.4568e10]` Pa, just outside the illustrative 25–35 GPa range. One frequency cannot separate modulus, bonding and loss.
- **Task.** In-repo part: state the identifiability limit formally, as the rank of the sensitivity of the observables to modulus, bond stiffness and loss, for one resonance, for two lengths, and for two lengths with quality factor. Laboratory part: predict the resonance and quality factor of a second specimen of different length from the fitted modulus, before it is measured.
- **Blocking input.** laboratory
- **Acceptance.** In-repo: the sensitivity rank for each of the three observable sets, and the smallest set that reaches rank three. Laboratory: a prediction filed before measurement, then a measured resonance and quality factor with uncertainties.
- **Falsification.** The fitted modulus is discarded if the second specimen's resonance falls outside the predicted interval. For the LK-99 comparison nothing in this row can support superconductivity: that needs zero resistance and flux expulsion together, independently replicated, and [Puphal et al.](https://arxiv.org/abs/2308.06256) report insulating crystals.
- **Stop rule.** Stop the in-repo part once the rank result is stated. Do not fit further parameters to the single published frequency.
- **First bound.** None. The row tests a conventional model and claims no anomalous force.

## GO · P1

- **Claim under test.** An optical readout can resolve the displacement or force signals the other rows need without adding a comparable force or timing artifact of its own.
- **Baseline.** The impulse bound adds the rate bound times the time error at each window endpoint ([R34.md](R34.md)). Absorbed light pushes with `[receipt: omega/r34_results.json :: external_light_1W_1s.external_force_N = 3.3356e-9]` N per watt.
- **Task.** Calibrate one optical displacement readout against an independent record, a capacitive gauge or a calibrated piezo stage, across the range and bandwidth the force measurement uses. Measure its timing error against a reference clock.
- **Blocking input.** laboratory
- **Acceptance.** A calibration curve with residuals and uncertainty; a measured clock error; both inserted into `absolute_force` in place of assumed bounds; the probe-beam recoil stated for the power actually used.
- **Falsification.** The readout is rejected for this programme if its calibrated uncertainty, propagated through the window-impulse bound, exceeds one tenth of the smallest signal the plan pre-registers.
- **Stop rule.** Calibrate one readout fully before considering a second. Fibre gratings, gyroscopes and distributed sensing (GO-08 to GO-10) wait until a measurement needs them.
- **First bound.** A 1 mW probe beam, fully reflected, pushes with `[receipt: omega/priority_bounds_results.json :: probe_recoil_1mW_N = 6.6713e-12]` N, which is `[receipt: omega/priority_bounds_results.json :: probe_recoil_over_1mg_weight = 6.8028e-7]` of the weight of one milligram. Probe recoil is negligible at that power. Timing and calibration are the terms to measure.

## RAD · P1

- **Claim under test.** A collector of the kind in Tesla US685957 delivers more energy than the radiation incident on it.
- **Baseline.** The optical control treats an absorbed beam as an external source of momentum and energy. [R34.md](R34.md) notes that the patent describes incident radiation and cannot validate the output of any other device.
- **Task.** Model the circuit the patent describes: an insulated plate charged by incident radiation, a capacitor, and a periodic discharge into a load. Keep one ledger with three columns (radiant energy in, energy stored, energy delivered) and integrate it over many discharge cycles.
- **Blocking input.** in-repo
- **Acceptance.** The ledger closes to 1e-9 relative under time-step halving; delivered energy never exceeds absorbed radiant energy in any cycle; the photoelectric yield enters as an explicit, cited parameter and the result is reported as a function of it.
- **Falsification.** The over-unity reading of the patent is retired when the closed ledger shows output bounded by absorbed radiant input for every yield between zero and one. Any later claim of excess must name the additional source and add a fourth column for it.
- **Stop rule.** Stop at the closed ledger. Do not model the Gray or Bedini devices (RAD-07, RAD-08) until a primary document gives a circuit and a measurement.
- **First bound.** Output cannot exceed irradiance times area: at most `[receipt: omega/priority_bounds_results.json :: solar_constant_W_m2 = 1361]` W on a square metre in unattenuated sunlight, and far less for the photoelectric fraction of it.

## MOR · P1

- **Claim under test.** The Moray device delivered 50 kW (MOR-12) and, as a separate claim, ran for 158 hours (MOR-13), from ambient energy.
- **Baseline.** The two figures are tracked as separate claims with separate sources and are not multiplied together. No log or load record has been authenticated.
- **Task.** For each figure independently, find the earliest document that states it and record who measured, with what instrument, into what load, before which witnesses, and whether the document is contemporary or a later retelling.
- **Blocking input.** archival
- **Acceptance.** Two provenance records, one per figure, each ending in a contemporary document or in an explicit statement that the earliest source is a retelling, with its date. An energy figure is computed only if one authenticated document states power and duration for the same run.
- **Falsification.** A figure is retired as unsupported if its earliest source is a retelling that names no instrument and no load. The cosmic-energy reading (MOR-11) is retired on the first bound below whatever the provenance, because no bench device intercepts that power.
- **Stop rule.** Stop at the provenance records. Do not model the valve (MOR-06 to MOR-08) without a circuit from a primary document.
- **First bound.** Collecting 50 kW from an isotropic cosmic-ray background of 1 eV/cm³, a flux of `[receipt: omega/priority_bounds_results.json :: cosmic_ray_flux_ceiling_W_m2 = 1.2008e-5]` W/m², needs a perfect absorber of `[receipt: omega/priority_bounds_results.json :: moray_area_cosmic_m2 = 4.1639e9]` m². Full sunlight still needs `[receipt: omega/priority_bounds_results.json :: moray_area_sunlight_m2 = 36.738]` m² at perfect efficiency.

## FUS · P1

- **Claim under test.** A compact device can confine a fusion plasma stably enough for net energy, on the grounds given in the sources under FUS-24.
- **Baseline.** None. The review has not started.
- **Task.** Build the equation registry (FUS-01) for the equilibrium and stability models the sources invoke, each with its domain of validity. For each claimed equilibrium record the density, temperature and energy confinement time it states or implies, and the published stability results for that configuration class, negative ones included.
- **Blocking input.** public-record
- **Acceptance.** A table with one row per claimed configuration giving n, T, τ_E and their product, each marked stated, implied or absent; at least one independent published stability result per configuration class, with its sign.
- **Falsification.** A configuration is retired as untestable if its source states none of n, T and τ_E. It is retired as unsupported if the stated triple product is below the ignition requirement and no published mechanism closes the gap.
- **Stop rule.** Literature and registry only. No reactor modelling and nothing operational: FUS-24 restricts the audit to non-operational theory and FUS-30 puts safety first.
- **First bound.** Deuterium–tritium ignition needs a triple product nTτ_E of about 3 × 10²¹ keV s/m³ (Lawson criterion; Wesson, *Tokamaks*). Every claim is measured against that number before anything else.

## PCFD · P1

- **Claim under test.** The plasma compression fusion device of US 2019/0295733 A1 produces net fusion energy.
- **Baseline.** The claims are unvalidated. Google Patents lists the application as abandoned, noting that its status field is not a legal conclusion ([US20190295733A1](https://patents.google.com/patent/US20190295733A1)). The same concept is described in IEEE Transactions on Plasma Science, [DOI 10.1109/TPS.2019.2942997](https://doi.org/10.1109/TPS.2019.2942997).
- **Task.** (1) Confirm the legal status and read the examination history in the patent office's own register. (2) Build an evidence table in which every cited experiment has a column for the device actually tested and a verdict from {this device, analogous device, unrelated}. (3) Record whether the application or the paper reports any measurement.
- **Blocking input.** public-record
- **Acceptance.** The status and the examiner's stated grounds, taken from the register; an evidence table in which only rows marked "this device" count toward the claim.
- **Falsification.** The row is retired as "no experimental evidence" if no row is marked "this device". A published application is not a validation, and an abandoned one still less.
- **Stop rule.** Stop at the table. Results from other confinement concepts are not transferred to this one by analogy.
- **First bound.** The FUS triple-product requirement applies unchanged. The application states ranges for output and input power; record whether it states n, T and τ_E, and treat their absence as the result.

## RICH · P2

- **Claim under test.** None that can be stated. The lead is a remark attributed to Ben Rich in 1993, known here only from a secondary account.
- **Baseline.** [R34.md](R34.md): the account is secondary, supplies no equation to test, and supports no inference about classified technology.
- **Task.** Search for a primary record of the 1993 statement: a recording, a transcript or contemporaneous notes held by UCLA. Record where each secondary account says its wording comes from.
- **Blocking input.** archival
- **Acceptance.** A primary record with a hash, or a register of the searches made and the answer received from each archive.
- **Falsification.** Not applicable, because there is no quantitative claim. The row is closed as "anecdote, no testable content" if no primary record is found.
- **Stop rule.** One request to the university archive and one to its alumni office, then close. No equation, model or test is derived from this row without a primary source, and none of RICH-05 to RICH-12 starts before one exists.
- **First bound.** None. There is nothing quantitative to bound.

## Shared deliverables

- PAIS, MHO, MAX and FD examine one body of claims. MAX carries the computation, PAIS the records, MHO the energy ledger and FD the coefficients. If MAX meets its falsification condition, PAIS and MHO lose their physical premise and only their record-keeping tasks remain.
- BEC, VTX and R33 rest on the R32 network. None can produce an external force by itself, as the R33 first bound states, so they hold P0 as method validation only.
- RAD and MOR share one energy ledger. FUS and PCFD share the triple-product test. COR and LIT serve every other row.

## Suggested sequence

The table ranks twelve rows equally at P0. This order is a suggestion for working through them, cheapest decisive step first.

1. COR. Its receipt work is done: every tracked receipt now reproduces under both verifiers. The source registry remains.
2. MAX. The sphere and the cone are solved and the outcome is recorded below. Whether it retires the flux claim, and with it the physical premise of PAIS and MHO, is the open decision.
3. The remaining in-repo rows: SPACETIME, BEC, VTX, RAD, MHO. The reference solve SO needs is already in `priority_bounds.py`.
4. The public-record rows: PAIS, FD, SO, FUS, PCFD.
5. The archival rows, each bounded by its stop rule.
6. The laboratory rows wait for a plan sealed with `metrology/replication.py`. Their in-repo parts can proceed.

## Recorded outcomes

An outcome is recorded here when work on a row produces one. Recording it does not remove the row. A row leaves the table by the three exits above, and that decision is the maintainer's.

- **MAX, the solve.** The sphere is solved exactly for bound charge and for a conductor ([MAX_SPHERE.md](MAX_SPHERE.md)). The largest flux at the surface is σ²/ε₀ times a speed no larger than `[receipt: omega/max_sphere_results.json :: conductor.combined_surface_coefficient = 1.5053]` times the surface speed, at any frequency. Without a field ceiling, the claimed flux at 10⁴ m/s needs `[receipt: omega/max_sphere_results.json :: conductor.field_needed_over_schwinger = 65.46]` Schwinger fields at the surface.
- **MAX, acceptance.** (1) is met. (2) is met for the small sphere; its flat-face clause was mis-specified, because a sphere has no flat face and neither solved sphere approaches a free-standing sheet. (3) is met: in the cycle average, at every instant in source-free regions, and at every instant in a ball that contains the sphere. The last needs no second-order fields once the Coulomb field of the displaced charge is split off. (4) is reported.
- **MAX, falsification.** Met for the conducting sphere the task names, at every frequency and radius: `[receipt: omega/max_sphere_results.json :: conductor.ten_orders_met_everywhere = true]`, at `[receipt: omega/max_sphere_results.json :: conductor.smallest_orders_below_claim = 17.875]` orders below the claim. Met for a sphere moving rigidly, with either boundary condition: `[receipt: omega/max_sphere_results.json :: rigid.ten_orders_met = true]`, at `[receipt: omega/max_sphere_results.json :: rigid.orders_below_claim = 18.030]` orders below. Met for both cones and for spheroids of any flattening, the most favourable of which stays `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum.orders_below_claim = 17.902]` orders below. Not met everywhere for a hollow bound-charge shell driven in phase at any frequency: `[receipt: omega/max_sphere_results.json :: bound.ten_orders_met_everywhere = false]`. The standing wave inside such a shell comes within ten orders of the claim beyond a frequency times radius of `[receipt: omega/max_sphere_results.json :: bound.ten_orders_frequency_radius_Hz_m = 3.0215e14]` Hz·m, which is `[receipt: omega/max_sphere_results.json :: rigid.ten_orders_threshold_over_rigid_limit = 5.2588e10]` times beyond rigid motion of a solid. The condition bounds charge density and speed and does not say whether that case counts.
- **MAX, stop rule.** Reached, once the ceiling it names is replaced by the exact maximum. The cone is solved as well ([MAX_CONE.md](MAX_CONE.md)). It lowers the flux, to a coefficient of `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_30.combined.coefficient = 0.53322]` or `[receipt: omega/max_cone_results.json :: fitted.cones.half_angle_15.combined.coefficient = 0.62280]` against the sphere's `[receipt: omega/max_sphere_results.json :: rigid.combined_surface_coefficient = 1.0541]`, and to at most `[receipt: omega/max_cone_results.json :: fitted.largest_cone_coefficient_any_frequency_solved = 0.66780]` at any frequency scanned.
- **MAX, shape.** The sphere is not the most favourable shape. For a flattened spheroid the coefficient within the rigid limit rises towards √2, a factor of at most `[receipt: omega/max_cone_results.json :: closed_form.oblate_supremum_over_sphere = 1.3416]` above the sphere. The translation part is at most 1 for any body. No bound on the spin part of an arbitrary body is proven.
- **MAX, status.** Not retired. The open decision is whether the hollow-shell case counts against the falsification condition.
- **MAX, first bound corrected.** The first bound called ε₀E²v a ceiling and called the unbounded sheet the most favourable radiator. Both statements were wrong, and it did not consider the field inside a hollow shell. The MAX row above and `omega/priority_bounds.py` now say so. Three receipt keys were renamed and no value changed.

## Sources

- NAWCAD statement on the test programme: The War Zone, 1 February 2021, https://www.twz.com/39012/the-navy-finally-speaks-up-about-its-bizarre-ufo-patent-experiments . FOIA documents: The War Zone, 26 January 2021, https://www.twz.com/38937/navy-ufo-patent-documents-talk-of-spacetime-modification-weapon-detail-experimental-testing . Both are reporting; the task is to obtain the documents.
- Patent application status: https://patents.google.com/patent/US20190295733A1 . Concept paper: https://doi.org/10.1109/TPS.2019.2942997 .
- Schwinger field and the Euler–Heisenberg term: Heisenberg and Euler, Z. Phys. 98, 714 (1936); Schwinger, Phys. Rev. 82, 664 (1951). Field evaporation of metals at tens of V/nm: Miller and Forbes, *Atom-Probe Tomography* (2014).
- Rotating charged shell, radiating current sheet and radiation damping: Griffiths, *Introduction to Electrodynamics*; Jackson, *Classical Electrodynamics*.
- Maximum-force conjecture: Gibbons, Found. Phys. 32, 1891 (2002).
- MICROSCOPE: https://doi.org/10.1103/PhysRevLett.129.121102 . Cassini: Bertotti, Iess and Tortora, Nature 425, 374 (2003), https://doi.org/10.1038/nature01997 .
- Rayleigh–Bénard thresholds: Reid and Harris, Phys. Fluids 1, 102 (1958); Chandrasekhar, *Hydrodynamic and Hydromagnetic Stability* (1961), section 15.
- Condensate criterion: Penrose and Onsager, Phys. Rev. 104, 576 (1956).
- Total solar irradiance: Kopp and Lean, Geophys. Res. Lett. 38, L01706 (2011). Cosmic-ray energy density of order 1 eV/cm³: Longair, *High Energy Astrophysics*.
- Ignition triple product: Wesson, *Tokamaks*.
- LK-99 crystals: https://arxiv.org/abs/2308.06256 .
