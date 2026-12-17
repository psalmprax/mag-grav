# OMEGA R4 — rotating vacuum geometry, finite-coil control, energy and sparse discovery

Preserves all previous engines. R3 unified CI passed at f6bf973b928471f19332b27999a5a50cab36cefe (run 50025619762). R4 adds four scoped capabilities. No physical antigravity evidence.

## Rotating spacetime control

Equatorial circular timelike Kerr geodesic with signed dimensionless spin a and u=GM/(rc^2). Coordinate angular rate sqrt(GM/r^3)/(1+a*u^(3/2)); squared radial/vertical epicyclic rates multiply its square by 1-6u+8a*u^(3/2)-3a^2*u^2 and 1-4a*u^(3/2)+3a^2*u^2 respectively. Computes clock, specific energy, stability and nodal rate with cancellation-resistant expression. Rejects non-exterior and non-timelike domain. Prograde/retrograde contrast and Schwarzschild limit tested. Reference https://academic.oup.com/mnras/article/451/3/2575/1188320 . This is a Kerr vacuum black-hole reference, NOT an Earth rotating interior/exterior solution (Earth multipoles and spin differ), no extended body or spacetime swimming.

## Finite circular current filament

Biot-Savart vector quadrature in 3D at up to 256 observation points and 32..8192 azimuth samples. One circular filament in xy plane, prescribed static current; near-filament points rejected based on discretization distance. Validated axial closed form, off-axis symmetry and refinement at selected points. Reference https://openstax.org/books/university-physics-volume-2/pages/12-1-the-biot-savart-law . No general rigorous error bound, finite conductor cross-section, force integration, arbitrary winding, induction or coupled field backreaction.

## Finite onboard reservoir

Immutable energy capacity and remaining energy, signed terminal work, discharge and charge efficiencies, rejected overdraft, excess regeneration dissipated. Example synthetic 100 J capacity, 50 J initially, 80% discharge and 50% charge efficiencies: delivering 16 J uses 20 J, heat 4 J; returning 100 J raises state from 30 to 80 J with 50 J heat; another 100 J return saturates at 100 J with 80 J heat. Not yet wired to coupled dynamics; no battery mass, peak current, chemistry, thermal connection or voltage dynamics. No hardware specification.

## Sparse exact discovery

Search up to three nonzero terms drawn from 12 bounded monomials r^n s^m of dimensionless distance/activation and normalized force. Exact rational Gaussian elimination of training rows, reject rank deficiency and mismatch, no fit on held-out records, require distinct declared lab and conditions. 32 records and 128-bit input rational limits. Seven default monomials yield 63 models. Nine synthetic training records and two holdout conditions recover only F=(2+3s)/r^2+s^2/2; inconsistent holdout rejects all. No arbitrary symbolic equations, uncertain measurement fitting, verified lab independence, or external-engine adapter. This is separate from R2/R3 bounded-observation search; no calibrated physical inference.

## Verification

Seven targeted local tests passed in 0.019 s; exact published source/test blobs checked before branch update. Unified runner extended to 45 OMEGA test cases. R4 full exact-head CI separate. Remaining limitations include covariant extended-body and rotating Earth dynamics, finite conductor and natural environment, actual calibrated material tensors, reservoir integration and complete mass budget, uncertainty-aware higher-dimensional discovery, published datasets, independent experimental validation and APEDP/SCIENTIA-X/AXIOM-GTC integration. No physical success or claim of superiority. Stage unchanged.
