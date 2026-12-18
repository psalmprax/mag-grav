# DCFA R0.6 — external electromagnetic pressure and real-power comparison

A planar infinite current sheet drives a passive multilayer, a vacuum gap, and a homogeneous nonmagnetic conducting halfspace. Sheet and all layers are the upper assembly. SI peak phasors exp(i omega t+i k x), z toward ground. One traveling spatial harmonic; lateral traction may exist and is not calculated. Not a finite coil, calibrated soil, complete vehicle, or gravitational model.

Reuse anisotropic diffusion admittance recursion from R0.5. Ground q=sqrt(k^2+i omega mu0 sigma); propagate admittance from ground to current sheet. Sheet boundary jump and vacuum above give A_sheet=mu0 K/(k+y_in) for real peak sheet current K. Actual ground amplitude A_g includes multiple reflections and loading. Mean vacuum Maxwell normal stress Tzz=(k^2 |A|^2-|A'|^2)/(4 mu0). Upward assembly pressure=-Tzz=|A_g|^2 (|q|^2-k^2)/(4 mu0), using continuity at nonmagnetic ground. Evaluate difference stably as b^2/(hypot(k^2,b)+k^2), b=omega mu0 sigma. Stress above assembly vanishes in this harmonic; opposing ground reaction follows from steady quasistatic stress balance, not an independent time-domain momentum simulation. No isolated thrust.

Ground flux omega |A_g|^2 Im(q)/(2 mu0). Stack losses via boundary flux differences; sheet ohmic loss R_sheet K^2/2. Total modeled real input per area equals sheet loss minus omega K Im(A_sheet)/2, checked against summed absorption. Finite reactive power, converter, source mass, lateral edge effects, displacement current, magnetic hysteresis and thermal feedback not modeled. Force per watt is pressure/input power density; because both scale quadratically in K, comparisons correspond to equal modeled real power, within linear assumptions only.

## Benchmark

k=100 1/m, 1000 Hz, gap .01 m, ground conductivity 1 S/m (synthetic, not measured soil), sheet resistance .01 ohm/square, K=1 A/m peak. All five stacks 1.5 mm, 7.765 kg/m2 excluding source. Bare-sheet control has .0115 m gap to preserve source-ground distance but no stack mass.

| stack | pressure Pa | input W/m2 | N/W |
|---|---:|---:|---:|
| reference | 5.884000108e-22 | .005007934146 | 1.174935599e-19 |
| Bi | 6.047391723e-22 | .005007923250 | 1.207564777e-19 |
| Bi+graphite | 8.976996045e-22 | .005008962455 | 1.792186731e-19 |
| magnetite | 4.822383931e-22 | .005008156047 | 9.629060847e-20 |
| Bi+graphite+AlN | 8.667636603e-22 | .005008937359 | 1.730434218e-19 |
| bare sheet | 2.454494380e-21 | .005000000000 | 4.908988760e-19 |

Bi+graphite improves modeled N/W by 52.53% relative to the reference stack but is inferior to bare sheet. At 1 W/m2 modeled input the Bi+graphite pressure/stack weight density ratio is 2.352733791e-21. Extrapolation outside the linear regime is invalid; no feasible hover or source mass budget shown. Removing ground conductivity gives zero normal force despite internal absorption. No claim of antigravity.

## Verification

8 local tests passed (0.001 s); independent bare-sheet closed form, ideal conductor limit, gap decay, vacuum null, vacuum layer equivalence, power/scale, matched benchmark and invalid domains. Inherited R0.5 material source blob matched GitHub. Unified regression extended; exact-head CI separate. Remaining limitations: no finite geometry, segmented conductors, nonlinear magnetite, active magnetoelectric coupling, calibrated materials, thermal temperatures, independently resolved field/receiver dynamics or laboratory validation. Next: finite-source comparison and coupled constitutive dynamics; use bare-source and matched mass controls, reject internal force redistribution.
