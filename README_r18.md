# MAG-GRAV R1.8 — coupled scalar–electromagnetic dynamics

## Scope and gate

Remediation of R1.7, not vehicle engineering. The strict physical goal remains a self-contained electrically controlled gravity/inertia/propulsion system with no external lift or emitted momentum. No mechanism has been demonstrated. All 14 implementation backlog workstreams remain open; see RESEARCH_MASTER.md. B01–B04 are scientific blockers, not software defects. No laboratory tests, cross-platform CI, or external repository edits were performed.

## Reproduction

Use the dependency versions in requirements-tested.txt. Run `python verify_all.py` and `python run_r18.py` from this directory. Baseline R1.7: 389 passing tests (baseline_r18.txt). Expanded: 407 passing tests, 18 additional (verification_r18.txt). Results in results_r18.json. Existing release sources and historical reports are preserved.

## Mathematical model

R1.8 adds r18_scalar_em.py: a normalized, periodic one-dimensional flat-space reduction of a real scalar field coupled to one transverse Maxwell polarization. The Lagrangian is L = (q_t²-q_x²)/2 - V(q) + f(q)(a_t²-a_x²)/2, with V=mu² q²/2+lambda q⁴/4 and f=exp(g q)>0. Canonical momenta p=q_t and d=f a_t. This is a fixed-background model, not the Einstein–Maxwell–matter system, and not a calibrated magnetite or other material model. The scalar and electromagnetic sectors exchange energy internally, without an external source. Periodic boundaries do not constitute a physical enclosure.

On an equally spaced ring, define forward differences Q_i=(q_{i+1}-q_i)/h and B_i=(a_{i+1}-a_i)/h, f_i=exp(g q_i), f_e,i=exp(g(q_i+q_{i+1})/2). The discrete Hamiltonian is

H = h sum_i [p_i²/2+Q_i²/2+V(q_i)+d_i²/(2 f_i)+f_e,i B_i²/2].

Hamilton's equations (canonical weight h) give p_t=div Q - V' + g d²/(2f) - g(w_i+w_{i-1})/4, where w=f_e B²; a_t=d/f and d_t=div(f_e B). This conserves the semidiscrete Hamiltonian exactly by antisymmetry of the canonical equations. The sum of d is conserved by telescoping. The time integrator DOP853 is not an exact energy-preserving algorithm. Energy and exchange rates are verified independently by finite-difference differentiation of the Hamiltonian and sector energies. The continuum translation momentum estimate -integral(p q_x+d a_x) uses centered differences and is explicitly not an exact invariant of the lattice.

The homogeneous massless exact solution for initial q=p=a=0 and constant d is q=2 log(cosh(g d t/2))/g, p=d tanh(g d t/2), a=2 tanh(g d t/2)/g. The g=0 limit is handled separately. Free scalar and electromagnetic waves have independently known discrete frequencies. Smooth coupled data demonstrate second-order refinement of field errors and sampled continuum-momentum drift.

## Results

At 64 cells, normalized scalar energy rises from 0 to 0.04266998832422584, while EM energy falls from 0.6437111831458976 to 0.6010411948216716. Maximum sampled total energy drift 1.9206858326015208e-14. This is an exchange of energy, not newly generated energy or mass reduction. The homogeneous solution differs from the numerical solution by at most 9.259260025373806e-14. Coupled momentum estimate drift falls from 7.963934269021567e-4 (32 cells) to 1.2584777387044874e-5 (256 cells); see JSON for all values. Results are synthetic and normalized, not SI material predictions.

## Remaining limitations

G01/G02/X02 partially advanced, no workstream closed. Need coupling to dynamical gravity, charged matter and material-state-dependent constitutive equations; 3D Maxwell degrees of freedom, constraints and physical boundaries; general positive and causal couplings; rigorous error bounds, long-time stability and cross-platform tests. Continuous momentum conservation is only approximated at finite resolution. Input/workload limits are conservative, not proof of numerical stability. No exact global theorem of existence for arbitrary initial data is provided. No new physical interaction has been observed. All other material, quantum, inverse-geometry and experimental workstreams remain open. R1.7 frame solver is unchanged and separate.

## Literature

Herdeiro and Oliveira, electromagnetic dual Einstein–Maxwell–scalar models, https://doi.org/10.1007/JHEP07(2020)130 ; A class of solitons in Maxwell-scalar and Einstein–Maxwell-scalar models, https://doi.org/10.1140/epjc/s10052-019-7583-9 ; Spontaneous scalarization of a conducting sphere in Maxwell-scalar models, https://arxiv.org/abs/2009.06971 . These establish theoretical motivation for scalar-dependent Maxwell coupling, not experimental validation of this coupling or a device. R1.8 uses an illustrative exponential coupling with its own normalization; no parameter fit to those publications.
