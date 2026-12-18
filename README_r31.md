# MAG-GRAV R3.1 — CORE + EXPLORER

## Scope
This release changes research strategy, retaining the R3.0 implementation and adding an explicit discovery workstream. See EXPLORER_ROADMAP.md and RESEARCH_MASTER.md. No vehicle engineering or experimentally demonstrated anomalous gravity is claimed.

## New computational work
`r31_explorer.py` generates 845 parameter tuples in one scalar–tensor–Maxwell action grammar. In natural units q=phi/M, the action density is M_Pl^2 A(q) R/2 - (partial phi)^2/2 - M^4 [m2 q^2/2 + lambda q^4/4] - f(q) F^2/4. Both dimensionless coupling functions have form 1, 1+a q, or 1+a q^2, with a in {-2,-1,-1/4,1/4,1,2}; five dimensionless potential pairs. M and M_Pl positive. Exact rational minima on [-1,1] require strictly positive A and f. Canonical scalar Einstein-frame kinetic coefficient is then positive on this interval, but general perturbation stability and hyperbolicity are not certified. A negative m2 fails the chosen zero-field flat-vacuum requirement, and negative lambda fails the selected globally bounded Jordan-polynomial potential policy; neither is a general exclusion of all alternative models. No equivalence quotient under field redefinitions is attempted.

Results: 698 policy rejections; 147 pass necessary checks only. Of those, 42 have f'(0) nonzero and 12 also A'(0) nonzero. These derivatives permit linear scalar source terms when the relevant invariant F^2 or R is nonzero, not demonstrated material activation. No action-to-material matching, field solution, experimental fit or physical viability certificate for these candidates. All 845 parameter tuples and rejection reasons are in candidates_r31.json.

`evidence_r31.json` records five published results and their scopes. MICROSCOPE approximate Gaussian combined-error screen applies only to supplied Ti/Pt Earth-source eta predictions. The 95% illustrative interval is [-6.882e-15,3.882e-15]; systematic/statistical errors combined in quadrature, not official likelihood. No universal activated-magnetite bound inferred. Eot-Wash benchmark, magnetite diffraction, EMDrive and warp papers are recorded but not converted into automatic exclusions. No raw experimental data fitted.

A synthetic 16-row factorial design shows confounding between phase and heating gives rank 4/5, while independent columns give rank 5/5, condition number 3.186 and phase coefficient SE 0.001 given IID known sigma 0.002. Injected coefficient .001, estimated .00162348 (not significant at 95% under this model). This is an identifiability demonstration only; actual independent controls, noise distribution and achievable precision are unknown.

For a 1,000 kg target and 90% actual rest-mass reduction, equivalent energy difference 8.0888e19 J. 1 MJ is equivalent to 1.11265e-11 kg; redistributing energy within a closed system does not decrease its invariant mass. Distinct question: passive gravitational coupling changes, not modeled by the budget.

## Reproduction
`OPENBLAS_NUM_THREADS=1 python -m unittest -v r31_explorer` (28 cases); `OPENBLAS_NUM_THREADS=1 python run_r31.py` regenerates results and candidate JSON. `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify_all.py` runs the full suite. Existing version dependencies retained. All 14 CORE workstreams remain open. R3.0 prior README preserved. No new laboratory data, cross-platform CI, remote changes or integration with other projects. Scientific blockers B01–B04 remain separate.

## Verification
CORE baseline 613 tests passed (72.162 s, exit 0); EXPLORER 28 tests passed separately (0.152 s). 80 inherited Python files byte-identical to R3.0 archive. 641 passing cases across separate runs, not a single combined R3.1 run.
