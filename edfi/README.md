# EDFI R0.1 — External Dynamic Field Inversion

Separate research direction, preserving Q-CERT R4.7. Goal: investigate whether onboard dynamic material/field configurations can produce net external upward force without manufactured external infrastructure, aerodynamic lift, expelled reaction mass or directed radiation. Distinguish self-contained from strictly isolated. Earth or another external medium may exchange momentum; internal forces cannot provide net isolated lift.

## Reference models (SI, synthetic)

1. Thin infinite nonmagnetic conducting tube, point dipole, resistive low-speed limit: F=-kv with k=45 mu0^2 m^2 sigma t/(1024 a^4), obtained by integrating squared flux derivative times ring conductance. At terminal speed the gravitational energy loss is dissipated as heat. Example m=1 A m^2, radius 0.0085 m, thickness 0.0005 m, conductivity 5.8e7 S/m, mass 0.012 kg: k=0.385526806 kg/s, terminal speed 0.305348 m/s. Illustrative parameters, not a calibrated magnet or verified validity of low-speed/point-dipole approximations for an actual apparatus.
2. Harmonic primary with prescribed peak current I, passive external RL loop: I2=-i omega M I/(R+i omega L). Mean force on primary = 0.5 M' Re(I I2*), where z increases away from receiver. Opposite reaction on receiver in quasistatic approximation. Primary real power delivered to secondary equals secondary Joule loss at fixed separation; primary losses and activation energy omitted. For omega=1000 rad/s, I=2 A, M=.001 H, M'=-.003 H/m, L=.01 H, R=.5 ohm: upward force .00059850374 N, receiver force negative of same, delivered power .00997506234 W. Reversing primary polarity does not reverse repulsion. This is a reduced circuit, not a coil design or a closed vehicle.
3. Vertical harmonic point dipole of peak moment m over homogeneous nonmagnetic conducting half-space at height h. Magnetoquasistatic reflection r=(k-q)/(k+q), q=sqrt(k^2+i omega mu0 sigma), principal root. Mean force = -mu0 m^2/(8 pi) integral_0^infty k^3 exp(-2kh) Re(r) dk. Ideal image limit = 3 mu0 m^2/(64 pi h^4). Differentiate reflected field at observation point with source position fixed; average peak phasors over a cycle. Dimensionless x=2kh and p=4h^2 omega mu0 sigma yield ratio integral x^3 exp(-x) [-Re(r)]/6. Stable integrand uses -Re(r)=2 Im(q)^2/|x+q|^2 in scaled variables. Quadrature error estimates are not certificates. Numerical domain guards omega h/c <= .01 and omega epsilon0/sigma <= .01 are screening heuristics, not universal model-error bounds.

## Natural environment screening

m=1 A m^2 peak, h=.5 m, f=1000 Hz, homogeneous half-space; conductivity values illustrative, not site measurements.

| conductivity S/m | mean upward force N |
| --- | --- |
| 0.01 | 1.7261707846414384e-16 |
| 0.1 | 1.2839713108874226e-14 |
| 1 | 8.551365031076659e-13 |
| 4 | 9.804815419090676e-12 |
| 5.8e7 | 2.9749231399673747e-7 |

Ideal image force 3e-7 N for these parameters. A poor conductor has a much weaker response than copper; no general no-go theorem for arbitrary field geometries follows. No power/lift-to-mass model for half-space yet; no real material data, vehicle or laboratory test. Electromagnetic reaction is conventional, not gravity modification.

## Verification

python -m unittest edfi.test_induction -v
Eight local tests passed; independent pipe integral, direct reflection integral, scaling, null cases, ideal limits, reaction balance by construction, fixed-separation power balance, invalid-domain rejection. Unified runner includes these tests. Full remote CI must be checked separately. No independent full Maxwell simulation or measured experiment. Numerical extreme parameter ranges and approximation errors remain open.

## Roadmap

EDFI-01 pipe reference: analytical implementation, calibration pending.
EDFI-02 external induction: reduced loop and half-space models, finite 3D geometry pending.
EDFI-03 natural media: homogeneous conductivity screen, stratification, permeability, finite size, realistic loss and source mass pending.
EDFI-04 field shaping: coupled coil arrays, phase/frequency and energy-constrained optimization pending.
EDFI-05 full-system reaction and energy: time-domain field/source/receiver and momentum ledger pending.
EDFI-06 gravitational analogue: distinguish established weak-field gravitomagnetism from speculative couplings; derive scoped predictions and external constraints, pending.
EDFI-07 discovery: symmetry-constrained interaction enumeration, independent certificates and metrology, pending.
EDFI-08 experiments: calibrated blind controls and independent replication, pending.

Prioritize finite-source field and power/mass budgets before hardware feasibility claims. No scientific blocker closed.

## References

COMSOL magnet falling through copper tube: https://doc.comsol.com/6.4/doc/com.comsol.help.models.acdc.falling_magnet/falling_magnet.html
Educational device for demonstrating Lenz's law: https://doi.org/10.1088/1361-6552/ad8e27
Vertical magnetic dipole conductive half-space field formalism: https://doi.org/10.1080/08123985.2021.2025358
The reference equations above are derived for the stated approximations; citations give physical background, not independent validation of EDFI predictions.

## R0.2 extension

[Coupled passive circuit arrays](R02_ARRAYS.md): fixed-power force optimisation, tuning and phase comparison. Synthetic external receiver only; natural-media enhancement remains open.

## DCFA multilayer investigation

[Multilayer experiment plan including elemental bismuth](DCFA_MULTILAYER.md): material comparison, diamagnetic analytical screen, controls and electrothermal modelling requirements. Documentation only.
