# Validated continuous R32 diamond trajectories (cycle 2)

A fixed-point integer interval Taylor method now validates the original
five-mode sinusoidal coupling equations for weighted bare energy, signed
modulation work and damping loss. Pulse switching times are exact rational
boundaries. Each active pulse is augmented as a harmonic oscillator;
pi is enclosed by Machin's identity with alternating rational series,
and the initial square root and all interval operations round outwards
at 10^36 ticks per unit. A Picard inclusion tube must enclose each whole
time step before interval Taylor coefficients and a tube-derived remainder
are evaluated. Failure to establish the tube, excessive width or a step
budget exhaustion raises an error. Bare-energy plus integrated damping
loss must enclose the initial 4.075 normalized energy units.

Point-parameter experiments include T=8, T=17 and T=24 pulses, and a
narrow non-point rate interval at T=8. Relative phase is specified
through exact rational points on the unit circle, rather than an
unverified floating-point angle. Independent complex RK4 at step .002
agrees within the declared numerical comparison tolerance, which is not
a second formal interval proof. Signed work may be near zero; narrow
interval endpoints are not justified by numerical agreement alone.

A continuous rate cover [0.8,1.2] at T=8, overlap 1/2 and phase
(cos,sin)=(3/5,4/5) subdivides into four certified cells after seven
attempts. Total target hull about [0.026954,0.028384], loss hull
[0.171001,0.254809]. Signed work hull includes zero. A budget-incomplete
cover reports pending cells and makes no global claim. The receipt stores
model parameters and exact integer endpoints; replay regenerates every
cell and checks complete coverage and hull equality. It is not a
general proof of the physical model or a proof supplied by another solver.

The cross-project GTC exact planner consumes the regenerated interval
cover with independent residual errors and synthetic acquisition costs.
A single loss reading costs one and certifies a worst-case damping-rate
diameter of 0.2 in the supplied conservative box model. This is the
exact minimax cost at that tolerance; the pair bound is 0.2. The
actual correlated continuous model could have a smaller floor.
Measurement errors and costs are assumed experimental inputs.

Run with MAG root and GTC src on PYTHONPATH:
python -m omega.bench_validated_diamond > omega/validated_diamond_results.json
python -m omega.validated_design > omega/validated_design_results.json
python -m unittest omega.test_validated_diamond
Current validation is restricted to fixed relative phase and a rate
interval; broad simultaneous parameter uncertainty, positive/negative
work separately, actual materials, full electromagnetic forces and
physical levitation remain unverified. No physical success claim.
