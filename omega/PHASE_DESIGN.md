# Which measurement identifies phase and damping?

Exploratory simulation, 23 December 2026. A synthetic generator and a finite model are the only evidence. Nothing in this study measures lift, external force, propulsion, material feasibility or gravity modification.

## Finding

For the widest error intervals, the shortest fixed schedule has **three** scalar readings. A policy that can condition its second action on the first observation needs **two** in the worst case. The only successful first action in the 128-row table is row 3. It reads the remaining bare energy 100 normalized time units after the drives finish, with pulse duration 24, overlap 0.75 and zero commanded phase offset.

The planner chooses one of rows 1, 4, 16, 44, 52 and 60 for the second reading depending on which states remain compatible. The strongest immediate split chooses row 4 first and still leaves up to two states after another measurement. The delayed measurement changes the future choices available. It can cost more elapsed time. Readings are counted equally and separate repetitions assume the same unknown phase and damping.

## Model and scope

The implementation in [phase_design.py](phase_design.py) independently integrates the [R32 equations](R32_ADAPTIVE_NETWORK.md) with vectorized complex RK4. It checks the damping ledger for bare energy at the final time. It compares signed work and target energy with eight archived JavaScript points. The largest discrepancy was 1.78e-15. Repeating at step 0.01 instead of 0.04 changed a prediction by at most 4.68e-9. These are numerical checks. The extra allowance of 1e-6 is an assumption, not a rigorous integration-error bound.

The 24 possible states combine phase offsets kπ/4 for k = 0 through 7 with loss multipliers 0.8, 1 and 1.2. The 32 controls combine (duration, overlap) in {(24, 0.75), (17, 0.375)} with offsets jπ/16 for j = 0 through 15. Each control has four scalar observations. Rows 4j through 4j+3 for the jth control are target energy, signed modulation work, integrated bare damping loss and delayed remaining bare energy. For the last channel, both couplings vanish after the pulses. Each mode's population then decays by exp(−100 × loss rate). Repeating the experiment assumes that the same state can be prepared again. There is no simultaneous free read of several channels.

| Energy radius | Work radius | Original channels, minimum fixed design | All channels, minimum fixed design |
|---:|---:|---|---|
| 0.01 | 0.0001 | 2 readings | 2 readings |
| 0.05 | 0.0002 | 2 readings | 2 readings |
| 0.10 | 0.0005 | Two pairs inseparable | 3 readings |

All units are normalized. The original channels are target energy and signed work. Adding integrated loss alone still leaves the two pairs (12,13) and (13,14) at the widest bounds. The choice of delay and the two-step analysis followed exploratory diagnostics. Generalization to another grid, timing error, unknown nuisance parameters or real sensor bounds remains open.

## Check the result

[phase_design_results.json](phase_design_results.json) contains the integer predictions and fixed panels. Coordinates use 10 million ticks per unit. Each radius gets 11 extra ticks for numerical allowance and rounding. An overlap is possible at equality. All 128 singletons and 8,128 unordered pairs were checked. At least 39 and 6 state pairs remain confusable respectively. The fixed panel (3, 8, 47) separates all 276 pairs, with minimum clearance 66,260 ticks in at least one coordinate for each pair. The finer solver reproduced unique identification in 648 boundary and centre trials.

[phase_policy.json](phase_policy.json) stores the contingent policy and an obstruction for each of the 127 excluded starting actions. For each obstruction the states can all give one common first reading, and every second action leaves at least one possible pair confused. [phase_policy.py](phase_policy.py) regenerates the predictions and checks the proof with Python sets and pairwise distances. The 59 endpoints and intervening finite open cells cover every possible first reading with nonempty support. The verifier also checks 216 combinations of finer-grid states and signed errors. The adaptive guarantee covers independent bounded errors for the discrete table. It says nothing about states outside the grid.

Run from this repository with NumPy. The first two commands need no GTC installation. The last regenerates the policy using the sibling AXIOM-GTC review branch.

```sh
python -m unittest -v omega.test_phase_design omega.test_phase_policy
python -m omega.phase_policy
PYTHONPATH=../axiom-gtc/src python -m omega.phase_policy --generate cpu
```

A GPU replay can use cuda-128 in place of cpu when CuPy and a CUDA device are present. No GPU performance was measured here.
