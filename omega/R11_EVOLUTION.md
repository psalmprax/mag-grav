# OMEGA R11 — localized spherical evolution and robust equilibrium existence

R10 was successfully published at 7508370f58cce4460571e334f9556a41f42bc8b3 despite interrupted user-facing reply. Exact-head unified CI passed, run 50055903328. R11 preserves R10 and all prior engines. No verified physical antigravity.

## Restricted dynamic Einstein–scalar model

Polar-areal spherical metric ds^2=alpha^2 dt^2-A^(-1)dr^2-r^2 dOmega^2, A=1-2m/r, geometric units G=c=1. Two canonical scalar fields with R8-R10 five-term nonnegative potential. State q and p=(alpha sqrt(A))^(-1) dq/dt, Phi=dq/dr. K=(sum(Phi^2+p^2))/2, density=A K+V, radial pressure=A K-V. Radial mass constraint m'=4*pi*r^2 density; lapse gradient (log alpha)'=(m/r^2+4*pi*r pressure)/A. Evolution q_t=alpha sqrt(A)*p, p_t=r^(-2) d_r(r^2 alpha sqrt(A) Phi)-alpha/sqrt(A)*grad V. Finite volume radial divergence, midpoint constraints, RK4 stages with metric re-solved each time, 16..1024 cell-centered radial samples. Reflecting outer field boundary, lapse normalized to sqrt(A) at outer edge (vacuum Schwarzschild normalization when exterior is vacuum). Regular center zero face flux. Numerical weak untrapped domain A>.5 at sampled centers and outer edge; not a continuous certified horizon bound. CFL guard only, no nonlinear timestep proof or stiff potential guard. No adaptive resolution or outgoing boundary. No nonspherical geometry, external Earth, material coupling, or physical scale calibration.

Test weak-amplitude compact radial wave against analytic flat-space massless solution with grid refinement; vacuum exact. Independent continuum mass evolution relation m_t=4*pi*r^2 A alpha sqrt(A) sum(Phi*p) checked by finite-difference time rate and separately evaluated face flux. Radial mass constraint residual is a consistency check of the discretization, not independent Einstein equation verification. Nonlinear compact synthetic initial q=(.01,.02)*max(0,1-r^2)^3, p=0, outer radius 2, V=phi^2+2 phi^2 chi^2, duration .2. Short duration before physical wave reaches outer boundary. No exact discrete mass conservation claimed.

| cells | initial outer mass | final outer mass | max relative mass drift | mass-rate/flux max abs residual |
|---:|---:|---:|---:|---:|
| 50 | .0009873471297731982 | .0009895325765477108 | .0022134533120226063 | 1.1277706425240862e-5 |
| 100 | .0009901774016168733 | .000990729005032204 | .0005570753426911157 | 2.802493799697629e-6 |
| 200 | .0009908926920857743 | .0009910309334792086 | .00013951197192030307 | 6.790338017391429e-7 |

Approximately second-order refinement of measured errors. Not a rigorous numerical enclosure. Positive mass; no repulsive gravitational sourcing inferred. No translation or propulsion possible from spherical symmetry.

## Robust equilibrium and energy barrier

R9 only certified positive curvature, not an actual equilibrium under varying coefficients. R11 uses exact rational Laurent derivative enclosures for each vertex of supplied coefficient hull, valid for convex combinations. Shifted Sylvester criterion certifies Hessian >= lambda I on bounding box of Euclidean ball radius a around center. Bound gradient norm by sum of component maxima g. For every boundary point, Taylor lower bound U(x)-U(center)>=lambda*a^2/2-g*a. If strictly positive and curvature certified, each fixed coefficient realization has a unique minimizer inside the ball. For a time-independent conservative model with positive kinetic energy, an initial interior state with total energy below U(center)+barrier cannot cross that ball boundary while the assumed dynamics hold. No proof under time-varying parameters, actuation, external disturbances or 3D geometry. No authentication of complete supplied coefficient hull. Barrier field returned only if curvature certified.

R7 synthetic potential -1/r+C*s/r^2+3*s^2-4*s, center (1,.5), a=.001, lambda=.2. C in [.99999,1.00001], exact gradient upper bound 1/50000, barrier 8/100000000 normalized energy units, interior equilibrium certified for each coefficient. C in [.99,1.01] fails this sufficient certificate; failure is inconclusive, not proof of instability. Initial test expectation for gradient and barrier corrected to the actual exact rational result (not a solver change); guard added so uncertified curvature cannot produce a claimed energy bound.

## Verification and limitations

Seven new targeted local tests passed in 1.108 s; exact source and tests compared by Git blob hashes before ref publication. Unified runner adds seven cases (99 OMEGA cases). R11 full CI separate. Remaining engineering limitations: independent nonlinear solver and verified error bounds, stiffness guard, open-boundary and nonspherical Einstein dynamics, calibrated local source/field coupling, direct integration with recovered coefficient and uncertainty regions, typed tensor discovery, APEDP/SCIENTIA-X/AXIOM-GTC live integration, physical evidence and complete vehicle feasibility. No scientific blocker closed, no claim of superiority, no stage merge.
