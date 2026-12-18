# DCFA R0.5 — multifunctional passive material screen

Aligned anisotropic planar A_y mode with diagonal permeability and conductivity, q^2=k^2 mu_x/mu_z+i omega mu0 mu_x sigma_y, Y=q/mu_x. Same stable decaying-exponential recursion as R0.3. Real positive permeability only, no hysteresis, dielectric losses, thermal dynamics, finite geometry, force or active source model. Graphite orientations c-axis x,y,z and insulated composite proxy added. Composite susceptibility is 50% randomly oriented linear mixture; conductivity and thermal properties are illustrative, not homogenization results. NiZn and MnZn are hypothetical constant-property proxies, not validated grades. Graphite conductivity, density and thermal properties are illustrative. AlN thermal conductivity 170 W/m K is representative of commercial grades. No device safety claims.

## Reproducible benchmark

python -c "from edfi.material_screen import benchmark; print(benchmark())"

All stacks 1.5 mm, 7.765 kg/m2, k=100 1/m, 1000 Hz, incident peak A=.001 T m. Additional layers and separators fixed at .15 mm with Cu/Al adjusted; control separator .5 mm. Equal incident field, not equal source input power. No global optimization. Absorbed flux in kW/m2, not total drive power; illustrative values, not operating recommendations.

| family | absolute amplitude | absorbed kW/m2 |
|---|---:|---:|
| A | .421416123 | 200.974267 |
| Bi | .427227168 | 200.698260 |
| graphite c-z | .401915460 | 194.386974 |
| graphite c-x | .401917027 | 194.386843 |
| graphite c-y | .402104443 | 194.456312 |
| composite | .400440144 | 193.940764 |
| magnetite | .381509804 | 206.595091 |
| NiZn | .184266065 | 287.859000 |
| MnZn | .025767488 | 347.371458 |
| Bi+graphite c-z | .520523485 | 227.021633 |

Bi+graphite transmits 23.52% more amplitude than A but absorbs 12.96% more flux. These stacks differ in Cu/Al and separator allocation. Ablation of Bi susceptibility alone changes amplitude by -0.00010694% (relative); removal of Bi conductivity changes it by +0.2212635%. Thus no meaningful diamagnetic transmission advantage at this sampled point. This does not evaluate diamagnetic force in a gradient. AlN replacement in matched reference lowers through-thickness series resistance from 2.335658743e-5 to 6.214667098e-6 m2 K/W (73.39% lower), with amplitude .414266332 vs .421416123; Cu/Al allocation changes. Interface resistance and temperatures absent.

## Active material roadmap

ML-K Galfenol/BaTiO3 and Terfenol-D/Metglas magnetostrictive-piezoelectric laminates: future reciprocal elastic/electric/magnetic constitutive model with measured tensors, strain boundary conditions, loss and energy balance.
ML-L BiFeO3: separate multiferroic constitutive model, not elemental Bi.
ML-O REBCO: separate superconducting critical-state and cryogenic power/mass budget.
h-BN: anisotropic thermal data and dielectric/interface model pending. None of these active materials simulated in R0.5.

## Verification

8 targeted local tests passed in 0.003 s. Static anisotropic slab closed form, vacuum, mass/thickness, ablation, orientation, reciprocity/passivity/amplitude scaling, thermal and domain tests. No full Maxwell independent solution. Full unified CI separately required.

Sources for graphite susceptibility and composite concept:
https://pubs.aip.org/aip/apl/article/124/12/124002/3275770/Feedback-cooling-of-an-insulating-high-Q
https://pmc.ncbi.nlm.nih.gov/articles/PMC9661851/
https://www.nature.com/articles/s41378-025-01122-y
AlN thermal properties: https://www.coorstek.com/en/materials/aluminum-nitride/

Next: source/receiver force and finite geometry, material property ablation across frequencies, independent numerical convergence, thermal dynamics and reciprocal active couplings. No physical demonstration, anomalous gravity or scientific blocker closure.
