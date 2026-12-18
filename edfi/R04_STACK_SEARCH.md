# DCFA R0.4 — mass/thickness matched finite-grid layer search

Extends R0.3, which remains a prescribed-field planar diffusion model, not an external force solver. All stacks scaled to 1.5 mm total thickness, then Cu and Al thickness traded to obtain 7.765 kg/m2 total areal mass. Reject nonpositive thickness. This is one feasible allocation rule, not continuous thickness optimization. Enumerate 2, 6, 6, 24 permutations for A,B,C,D with dielectric separators retained. Sample 100,1000,10000 Hz and three illustrative magnetite (relative permeability, conductivity S/m) pairs (2,100),(10,1000),(50,10000). 342 evaluations including repeats for nonmagnetic families. No calibrated parameter uncertainty bounds, frequency-dependent law, nonlinear hysteresis, segmentation or graphite control. k=100 1/m, incident peak A=.001 T m. Same incident field, not same total input power.

Ranking maximizes minimum absolute transmitted amplitude over sampled conditions, breaking numerical ties by maximum absorbed flux (ascending). No continuous robustness or global optimality over arbitrary thicknesses or material parameters. Best numerical results:

| family | order (ceramic separators omitted) | worst amplitude | maximum absorbed W/m2 |
|---|---|---:|---:|
| A | Cu Al | .0389345116855 | 361655.4292 |
| B | Cu Al magnetite | .0312736855286 | 443556.3112 |
| C | Bi Al Cu | .0860366568129 | 466923.3651 |
| D | magnetite Bi Al Cu | .0593976139838 | 539934.8857 |

Reversal symmetry can give ties within numerical rounding. Do not treat a selected order as unique. C improves worst sampled transmission by 2.21x over A, D by 1.53x, but both increase maximum absorbed flux; altered thicknesses and dielectric fractions confound attribution to diamagnetism. No force-per-watt or safety conclusion. For original matched order (not optimized order), nominal 1000 Hz amplitude A .421416, B .475698, C .617935, D .620051. Nominal absorbed W/m2 respectively 200974.267,148599.386,235428.096,168357.811. These are different comparisons from the worst-case table.

Verification: 14 local tests passed in 0.032 s (8 existing multilayer, 6 new). Local inherited solver Git blob matched remote 3cbbdfa87c33dfaa2c739248026e1556fbdbd087. Unified runner extended; full exact-head CI remains separate. Next: isolate susceptibility from conductivity and thickness with ablation controls; actual external force with finite source/environment and independent energy/momentum accounting; thermal boundary model. No laboratory experiment or gravity modification demonstrated.
