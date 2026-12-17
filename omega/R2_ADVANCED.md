# OMEGA R2 — finite-source gravity, exact discovery and nonlinear controls

Preserves OMEGA R1 and all legacy engines. Five new executable screens, not a fully coupled physical theory. No antigravity evidence. R1 exact-head unified CI passed (run 50015950662).

## Finite Earth Yukawa screen (AG15)

Assumed repulsive Yukawa interaction with strength alpha relative to Newtonian gravity, homogeneous spherical Earth of radius R, point probe outside at r=R+h. Unit-strength force ratio to local Newtonian g = [3(x cosh x - sinh x)/x^3] (1+r/lambda) exp(-r/lambda), x=R/lambda. Implement log ratio using small-x series and scaled exponentials, avoiding overflow and loss of precision for short range. Inverse returns log(alpha) for specified fraction of g. Finite sphere form factor background: https://doi.org/10.1140/epjc/s10052-026-15933-4. No experimentally established coupling; Earth density profile, finite probe, nonlinear screening and scoped fifth-force data not included.

For 100% counteraction of local g in uniform-sphere model:

| interaction range m | required alpha at surface | at 1000 m altitude |
|---:|---:|---:|
| 1 | 4.24733e6 | exceeds floating exp range (log retained) |
| 100 | 42473.33 | 9.35391e8 |
| 10000 | 424.73438 | 469.33053 |
| 1000000 | 4.35460 | 4.35837 |
| 100000000 | 1.001543 | 1.001543 |

Not a proposal for a physical source. Existing equivalence tests must be applied to specific predictions in their scope, not assumed universal; see MICROSCOPE DOI 10.1103/PhysRevLett.129.121102.

## Finite-body Newtonian deformation bound (AG10 control)

For positive masses with COM at r, all mass within extent a, nonintersecting spherical Earth, compare mass-averaged gravitational acceleration with acceleration at COM. First-order Taylor term cancels because mass-weighted offsets sum to zero. Hessian norm for vector field -mu r/r^3 bounded by 24 mu/(r-a)^4, giving remainder <=12 mu a^2/(r-a)^4. At altitude equal to extent, a=.1,1,10 m: respectively 2.90328e-14, 2.90328e-12, 2.90328e-10 m/s^2. This bounds the instantaneous Newtonian finite-body correction relative to point COM, NOT all GR swimming or dynamical effects; two configurations may differ by up to twice the bound. Ordinary tides cannot be assumed to provide lift.

## Exact hypothesis tests (AG17)

Rational interval inputs (256-bit numerator/denominator, up to 256 records), finite n=1..16 force law F=A/r^n. Training amplitude interval via exact intersection. Held-out compatibility asks whether some allowed A meets all holdout intervals; robust containment asks whether every training-consistent A meets them. No holdout refit for robust condition. Distinct declared labs, unique runs and new distances required; labels do not establish true independence. Synthetic inverse-square training/holdout selects n=2; inconsistent holdout rejects all candidates. Cannot establish novel physical law or calibrated uncertainty from synthetic data.

## Nonlinear and thermal controls (AG03/04/07)

One internal Duffing coordinate with positive mass, positive linear stiffness, nonnegative quartic stiffness and damping. Discrete-gradient update balances change in kinetic + quadratic + quartic energy with midpoint drive work minus dissipation, solved by scalar bracketing. No material tensor or coupled external force. Thermal network up to 64 nodes with symmetric thermal links, positive heat capacities, constant input and ambient conductances. Matrix exponential propagation includes integrated ambient heat and a numerical energy ledger. No temperature-dependent coefficients, interface calibration, spatial hotspot resolution, material damage or safety qualification. Example synthetic 3-node network (capacity 10/20/30 J/K, links 2/1 W/K, final cooling 3 W/K, input 2/1/0 W, all initially 300 K): at 60 s 303.79256/302.92769/300.67792 K, net ambient heat 63.18298 J, energy residual 2.19e-10 J.

## Evidence gates

Eight declared criteria must all be true and data non-synthetic before eligibility for independent review. This is a checklist, not evidence authentication. Physical success always false in this screening engine. No automated assertion that a simulation is a verified device.

## Verification

26 local OMEGA tests passed in 0.276 s, including 11 new tests (closed-form finite source, asymptotic range, deformation bound, exact heldout, thermal analytic solutions, nonlinear energy/linear limit, fail-closed checklist and invalid domains). Live R0.6/R0.7 adapters also run locally: force efficiency 1.792186730581012e-19 N/W, dynamic input 0.023269012485811588 W and residual -6.94e-18 W. Core/discovery and live dependency blobs matched GitHub. Full R2 unified CI separate. Floating numerical results are not interval certificates; only finite rational law intersection is exact.

## Remaining work

R1 mechanism registry and evidence database retained; expand with actual measured datasets and benchmark replication. Finite-source GR, covariant deformation and rotation, calibrated nonlinear magnetoelectric tensors, full multiphysics force/thermal dynamics, angular momentum and causal stress-energy constraints, finite geometry, source mass and power, external experiment validation remain unimplemented or partial. APEDP, SCIENTIA-X and AXIOM-GTC remain proposed integrations, not implemented. Q-CERT remains available via live exact replay. No scientific blocker closed, no hardware build or physical success. Prioritize calibrated predictions, independent falsification and feasibility before any demonstrator.
