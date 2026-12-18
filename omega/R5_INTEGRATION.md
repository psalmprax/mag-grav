# OMEGA R5 — finite forces, onboard integration and exact uncertain discovery

R4 exact-head unified CI passed at 2042172f735b957cdf7c5c96a72ef8b13a11018d (run 50026868020). Existing engines preserved. No antigravity evidence.

## Finite circular filament interactions

Two circular loops of arbitrary center, normal, radius and prescribed static current; 32..512 quadrature points per loop. Independent Biot–Savart and Lorentz sums on each loop, torque about each center, total torque residual about a common reference, and Neumann mutual inductance. Near/intersecting discretized filaments rejected; not a certified geometric intersection/error bound. No finite wire section, material permeability, induction in natural ground, source power or field momentum at relativistic order. For fixed currents force is derivative of mutual coenergy; finite-difference comparison tested.

Coaxial synthetic pair (radii .2/.15 m, center separation .1 m, currents 2/3 A): M=1.489220955e-7 H, forces +7.81949491e-6 and -7.81949491e-6 N along z. Force residual norm approximately 3e-21 N. Reversing one current reverses force. Tilted synthetic pair (second center .02,.04,.3 m, normal proportional to .3,.4,1): force on first (-3.19794e-9,6.32789e-8,1.27673e-6) N; torque about first center (2.48510e-8,-1.75843e-8, approximately zero) N m. Total force and total torque residuals tested, refinement 128/256 at this sample. If both loops belong to vehicle, no net lift. No hardware specification.

## Transactional onboard energy

R5 wrapper runs the immutable R3 dynamics step, accounts for signed terminal work using the R4 reservoir, and refuses unaffordable proposed steps without committing state. Conversion heat exported, not added to device thermal nodes. Ledger includes battery energy, drive work and conversion heat. Net midpoint work only; no substep peak current, voltage limits, battery mass, auxiliaries, contact, or full flight mission. Local transaction test uses a stub; separate full-checkout integration test exercises actual R3 model across 100 steps and checks complete energy ledger. This additional test is not claimed locally passed.

## Exact interval discovery

Up to 5 library monomials, at most 3 coefficients, 12 records, exact rational bounded coefficient polytopes. Enumerate intersections of active constraints; bounded nonempty polytopes have vertices. Training parameter region fixed before held-out tests. Report compatibility (there exists a parameter) separately from robustness (all training-feasible parameters satisfy holdout). Declared lab and condition disjointness is not actual laboratory independence. Exact synthetic three-term control recovers (2+3s)/r^2+s^2/2 from seven candidate supports; inconsistent heldout rejects all. Uncertain one-term training [1,3] at r=1 predicts [1/4,3/4] at r=2; exact heldout 1/2 is compatible but not robust. No arbitrary symbolic equations, physical discovery, or validated experimental uncertainties.

## Integration survey and verification

Access verified to psalmprax/science (stage apedp package), psalmprax/non-neural-program-search (stage schemas directory with UMSD observation and candidate JSON schemas), psalmprax/AXIOM-GTC (master src/axiom_gtc). No external repo changed, no live adapter claimed. Need inspect versioned schemas, pin commits, implement independent contract tests and verify actual engine calls. No claim of API compatibility merely from repository availability.

Five targeted local tests passed in .239 s after correcting an absolute tolerance for near-zero torque in first run (difference about 5e-25 N m). Local R4 dependency blob 633e2166dcb38708bf5fcc54671c77e4fd86d312. Source and local test blobs checked before branch update. Unified runner adds these five plus one full-checkout integration test; exact-head CI separate. Remaining limitations: covariant extended-body and cyclic dynamics, calibrated nonlinear material laws, natural environmental geometry, complete mass/power budget, validated datasets, cross-project adapters, independent physical replication. No scientific blocker closed; no stage merge.
