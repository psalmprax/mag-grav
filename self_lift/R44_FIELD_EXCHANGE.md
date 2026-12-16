# R4.4 — canonical scalar exchange, finite sources

This static mathematical screen replaces an assumed power-law potential with the Green function of a positive-energy scalar field. It assumes independently signed scalar charges on ideal uniform spherical shells, not a known property of matter. It does NOT derive levitation from magnetite, superconductivity or general relativity.

For a prescribed charge density rho, use the static energy functional
E = integral[(|grad psi|^2 + mu^2 psi^2)/(8 pi G) + rho psi] dV.
Variation gives (laplacian-mu^2)psi=4 pi G rho, with decaying boundary condition at infinity. Its Green function is -G exp(-mu*r)/r. On shell the positive field energy E_field=-integral(rho psi)/2; the source term is -2 E_field. The minimized field-plus-source energy is -E_field. This is a static effective energy, not a switching work or usable onboard energy estimate.

For disjoint spherical shells of radii R,a, center separation d>R+a, charges Q and q*s, define S(z)=(1-exp(-2z))/(2z), S(0)=1.
K(d)=G*S(mu R)*S(mu a)*exp[-mu(d-R-a)]/d.
The pair energy is -K(d)*Q*q*s. This yields equal and opposite static forces. Same-sign charges attract, opposite signs repel. The two shell self terms are -G Q^2 S(mu R)/(2R) and -G q^2 s^2 S(mu a)/(2a). Ordinary Newtonian attraction -GMm/d and bare internal energy k(s-b)^2/2 are also included.

The internal-state stiffness after eliminating the scalar is k_eff=k-G*q^2*S(mu a)/a. A nonpositive k_eff rejects a strict stable internal minimum. At force balance with s>0, Fg=GMm/d^2, the relaxed radial stiffness is
K_rad = Fg*mu^2*d/(1+mu*d) - (Fg/s)^2/k_eff.
This is a local two-coordinate static Hessian test, not a dynamical or full 3D stability proof. The massless limit cannot give a positive relaxed radial stiffness at equilibrium. The finite-range field can pass only if the assumed signed charges and material stiffness are sufficient.

## Synthetic benchmark
G=1, M=1000, m=1, R=1, a=.01, mu=10, Q=100, d=1.02, s=1, k=1e7; these are normalized, not SI material parameters. The inverse solves q and b:
- q=-21.77445467603658
- b=0.9957115224095233
- scalar self coefficient=42972.310918772404
- k_eff=9957027.689081227
- radial force residual=-1.1368683772161603e-13
- relaxed radial stiffness=8753.408617306539
- E_field=21648.62044486531, E_source=-43297.24088973062, bare spring energy=91.95520022010338, ordinary gravity energy=-980.3921568627451.

Nine local tests passed: finite shell kernel against independent double angular quadrature, derivatives, exact force-balance formula (numerical implementation), field/source ledger, same-sign attraction, massless limit, stiffness and invalid input rejection.

## Evidence and limits
Experimental searches constrain composition- and range-dependent extra forces; see University of Washington Eot-Wash results https://www.npl.washington.edu/eotwash/results and Will, Confrontation between General Relativity and Experiment https://doi.org/10.12942/lrr-2014-4. These do not license a generic new coupling. No calibration or parameter fit to these experiments is attempted here. The signed charge assumption is not implied by universally coupled scalar-tensor gravity. The shell geometry is not Earth's actual density distribution; support stresses and their gravitational contribution, dynamic scalar field momentum, causal activation, material charge sign reversal, physical onboard reservoir, absolute SI feasibility and experimental detection remain unresolved. The central interaction also leaves angular directions neutral. No SL workstream or scientific blocker is closed. Next prioritize calibrated composition-dependent source laws, uniform/stratified Earth volume sources and constraints; test candidate microscopic couplings rather than treating signed scalar charge as available hardware.
