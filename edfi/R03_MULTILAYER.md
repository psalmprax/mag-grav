# DCFA R0.3 — planar multilayer electromagnetic screen

Preserves EDFI R0.2 and Q-CERT. Linear, isotropic, real positive permeability; one transverse Fourier harmonic of the magnetic vector potential Ay, exp(+i omega t). Both surrounding halfspaces vacuum. Prescribed incident potential; no active windings, self-consistent source impedance, finite edge geometry, displacement current, magnetite hysteresis/saturation, thermal boundary conditions or force computation. This is a material screening model, not an engineering or safety design.

For each layer q=sqrt(k^2+i omega mu0 mur sigma), admittance Y=q/mur. Continuity of A and A'/mur at interfaces. Define y=-A'/(mur A); starting with the vacuum exit y=k, propagate through each layer using e=exp(-2qd), denominator D=1+y/Y+(1-y/Y)e, entrance admittance Y*(1+y/Y-(1-y/Y)e)/D, transmission factor 2 exp(-qd)/D. Reflection at entrance (k-y)/(k+y). This avoids growing exponentials. Net inward real power flux omega |A|^2 Im(y)/(2 mu0); layer losses computed from boundary flux difference. Independent single-layer Joule quadrature in regression. Relative numerical tolerance permits tiny negative roundoff at lossless interfaces. Flux telescoping is not an independent full-system energy check. Thermal resistance is series d/kthermal per unit area only, not a temperature prediction.

## Synthetic benchmark

Each layer 0.5 mm; k=100 1/m, frequency 1000 Hz, incident peak A=.001 T m. Approximate material constants in source; magnetite permeability 10 and conductivity 1000 S/m are illustrative proxies, not calibrated. No safe operating point implied. Compare unequal mass and thickness at equal incident field, not equal source input power. Relative transmission means amplitude divided by vacuum amplitude over the same thickness; absolute transmission includes thickness. Loss is absorbed power per area, not total drive power.

| stack | relative amplitude | absolute amplitude | absorbed W/m2 | kg/m2 | series thermal resistance m2 K/W |
|---|---:|---:|---:|---:|---:|
| A Cu ceramic Al | .489616 | .421416 | 200974.267 | 7.765 | .0000233566 |
| B magnetite ceramic A | .363652 | .283212 | 90773.472 | 12.315 | .000143357 |
| C A ceramic Bi | .486725 | .379062 | 200050.818 | 14.605 | .000105857 |
| D B ceramic Bi | .361399 | .254673 | 90303.518 | 19.155 | .000225857 |
| D reverse | .361399 | .254673 | 166636.104 | 19.155 | .000225857 |

D transmits less than A and has higher areal mass and resistance. Reciprocity gives equal amplitude through D and reverse D under the prescribed excitation, but distinct absorption. The proxy absolute transmitted amplitude squared divided by absorbed flux is 8.8365e-7 for A, 7.1823e-7 for D, 3.8922e-7 for reverse D (m2/W); this is not total force per watt. No multilayer advantage established for external lift. Geometry/mass matched and actual source power comparisons remain pending.

## Verification

python -m unittest edfi.test_multilayer -v: 8 local tests passed. Vacuum limit, splitting a layer, independent Joule integration, reciprocity, passive flux balance, mass/thermal sums, scaling and domain rejection. First passivity test failed due to absolute tolerance on near-zero insulating interface loss; changed to relative tolerance consistent with the solver, reran successfully. No independent full Maxwell solver or rigorous error certificate. Full CI separately required.

Next: uncertainty on magnetic material response; frequency/ordering sweeps with mass/thickness controls; finite lateral geometry and active source with external receiver; thermal field solution with losses and boundary conditions. Segmentation and graphite controls not implemented. No physical experiment, antigravity evidence or fire-safety certification.
