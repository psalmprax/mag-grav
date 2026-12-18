# OMEGA R32 — adaptive spectral networks and coherent shared-target conversion

Parent 9b516a839bbccc7dffa0d31aa5aa6109bdc93121. No calibrated material or gravitational interaction. Two separate models: large packet-ensemble networks and a small coherent five-mode network. Neither is hardware.

Packet stage library: seeds [.001,.005,.01,.025,.05,.1,.25,1,4], couplings [.2,.4], durations [4,6,8,12,16,24,32], damping multipliers [1,.25,.05,2,4]. Reuse R31 resonant three-wave dynamics and damping-corrected Manley–Rowe checks. For each target ratio, dynamic programming over integer and fractional frequencies, split into two daughters preserving frequency; all integer splits for n<=12, restricted deterministic unequal split set otherwise. For each stage choose a library kernel and daughters to maximize target minus lambda*seed energy per unit parent action. Smaller daughter seeded, independent packet ensemble. 13 scalar penalties, select feasible seed ratio <=.1 and greatest gross efficiency among resulting policies. This is a finite Lagrangian search, not a proof of globally optimal constrained solution. Compare R31 incumbent (do not claim a regression is an improvement). Frequency-dependent damping stress: use 4x nominal when parent f>100 target units, 2x when >10, nominal otherwise; arbitrary sensitivity, not measured constitutive data. Accounting for seed energy, loss, remainder, unused parent energy; conservative lower bound max(0,target-seed)/source on source-attributed target energy (not tracking microscopic energy provenance). No control cost, elapsed time constraint, or physical frequency-dependent coupling; no phase coherence across packet tree. Kernel integration step .04; no full adaptive-policy refinement in this release.

Coherent small network: frequencies [4,2,2,1,1] in normalized units. Hamiltonian interaction sum 2 Re(c a_i* a_j a_k), edges (0,1,2), (1,3,4), (2,3,4). The last two edges share both targets, enabling interference. Initial actions [1,0,.025,0,.025], all seeds from start, seed cost 1.875% of source. Damping [.004,.012,.02,.008,.008] independently assumed. Pulses sin² with duration T, second stage starts T(1-overlap), peak coupling vector norm <=.4. Compare two shared paths with relative phase vs one path at equal second-stage squared norm. Sweep T [8,12,16,20,24], overlap [0,.25,.5,.75], 8 phases. No physical actuator or frequency-scale identification; small network does not validate large cascade. Canonical complex Hamilton dynamics with linear damping; track frequency-weighted action plus losses (resonant invariant), bare+interaction energy, signed modulation work, dissipation (sampled nonnegative), no negative-work credit in gross efficiency. Refine winning dual case .01 vs .04. Repeated recovery: 20 independent identical normalized packets, charge .98, recovery [0,.9,.99] of residual bare and negative work, no actual phase-preserving seed recycling or recovery electronics. No target reuse, energy ledger. Model assumes ideal preparation per packet; not physical pump costs. No lift, no measured force.

Benchmark executed in JS runtime before publishing, added to spectral CI. Stage unchanged.

## Frozen-policy replay and matched control

Each winning adaptive packet policy is selected once at step 0.04, then its
unchanged topology and kernels are replayed at 0.02 and 0.01. The gate requires
finite metrics, seed fraction at most 10%, normalized energy closure and
gross-efficiency and seed-fraction changes at most 0.000002. Across eight
winning policies the largest gross-efficiency change was 3.69e-9; the largest
seed-fraction change was 2.21e-10. This verifies time-discretization stability
on the selected finite policies, not search optimality or model validity.

At the dual-path winner's timing, the refined single-path comparison is
26.14% vs 77.41%, with the same initial conditions, damping and instantaneous
second-stage norm. The original independently optimized single path remains
36.09%; the matched comparison changes network topology, not phase alone.
All percentages are normalized modeled transfer. No measured force, physical
preparation costs, calibrated coupling or lift were shown.

The spectral CI compares the actual R32 CLI output to its committed receipt
with explicit floating-point tolerances and exact categorical decisions.

## Phase-reflection invariant and its limit

For the real initial seeds in this five-mode model, complex conjugation
combined with negating mode 1 (zero-based) changes the third drive phase
from phi to pi minus phi. It preserves all mode populations and reverses
signed control work. Therefore target energy is the same at reflected
phases, while positive and negative work swap. Gross efficiency divides
by initial energy plus positive work, so it need not be the same.
The phase scan now reports target, positive/negative work and efficiency
separately. The large contrast between pi/2 and 3pi/2 remains: those
angles are not a reflection pair under this mapping.

The regression checks 120 off-grid phase pairs over 20 timing/overlap
settings. It also checks a symmetry-breaking control: an initial seed
phase in mode 2 breaks the target-energy invariance if held fixed for both
drive phases, and conjugating that seed restores it. This is a result
about the synthetic equations, not an experiment or a lift claim.
