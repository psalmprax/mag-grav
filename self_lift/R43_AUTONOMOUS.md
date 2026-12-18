# R4.3 — autonomous reciprocal benchmark

This is a dimensionless Newtonian two-body model, not an observed gravitational interaction or a physical design. The vehicle carries two dynamic coordinates s and b (internal state and compliant bias), with finite positive inertias. The reference bias b0 is constant; there is no externally time-driven control. Preparation energy, an actual switchable onboard energy reservoir and a material mechanism are not modeled.

For relative position r (norm x >= 1), the potential is

U = -1/x + C*s/x^n + k*(s-b)^2/2 + h*(b-b0)^2/2.

The new term C*s/x^n is assumed, not derived from gravity or materials. Mass and time are normalized consistently with the energy and length units of the R4.2 model. The mass ratio 1000:1 is synthetic. Reduced translational mass is mu = Mm/(M+m); the center of mass moves uniformly. Equal and opposite pair forces follow from translation invariance, and the total orbital angular momentum is conserved because the interaction is central. This is reciprocal Newtonian mechanics, not a local relativistic field action.

Both internal variables can relax. With f=C/x^n, b=b0-f/h, s=b-f/k, and U_min=-1/x+f*b0-f^2*(1/k+1/h)/2. Completing squares shows that this minimum bounds the potential below for every s,b. For x>=1 it is bounded below by -1-|C*b0|-C^2*(1/k+1/h)/2. An energy below U_min at both boundaries of a radial shell prevents an exact continuous trajectory starting inside from crossing either boundary. Numerical calculations use floating point, not interval-certified arithmetic.

At a stationary radius x and state s>0, C=x^(n-1)/(n*s), b0=s+(C/x^n)*(1/k+1/h). The radial Schur-complement stiffness is

K = (n-1)/x^3 - (1/k+1/h)/(x^4*s^2).

Finite bias compliance reduces stability versus a clamped bias. At stationary points the 3D spatial Hessian has two tangential zero modes. Thus a radial minimum is NOT a fixed-position 3D hover; lateral drift and attitude control remain unsolved.

## Reproducible benchmark

n=3, x_target=1.1, s_target=1, k=h=8; initial position (1.105,0,0), relaxed internal state evaluated at x_target, initial relative velocity (0,.01,0), zero internal velocities. Velocity Verlet, dt=.01, 2000 steps.

- C=0.4033333333333334, b0=1.0757575757575757.
- Relaxed radial stiffness 1.3318762379618874.
- Hessian eigenvalues approximately 0, 0, 1.22333671, 3.32530194, 20.9539910.
- Initial shell barrier margin (1,1.2): 0.005463366575747419.
- Sampled radius range 1.0952166087782453 to 1.104999634412546.
- Maximum sampled energy error 8.689886588086893e-10.
- Maximum sampled orbital angular momentum error 8.673617379884035e-17.
- Relaxed radial force at x=1: +0.17965833333333325, conditional on assumed coupling, not a lift-off simulation.

All values dimensionless; no calibration or vehicle-sized effect claimed. Eleven targeted tests passed locally, including analytic gradients/Hessians against finite differences, momentum accounting, rotation covariance, angular neutral modes, barrier confinement and independent DOP853 integration. Run python -m unittest self_lift.test_autonomous -v.

## Open requirements
SL08: three-dimensional positional and attitude stability, rotating Earth and actual lift-off/landing. SL09: autonomous switching, finite physical reservoir, dissipation and state preparation. SL01/SL03/SL04/SL05: calibrated source/probe law and local causal field completion, not assumed repulsion. SL10: independently measured physical observables and blind replication. All scientific blockers remain open. No reactionless propulsion or actual self-levitation has been demonstrated.
