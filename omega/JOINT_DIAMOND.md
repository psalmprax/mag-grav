# Simultaneous uncertainty in the driven diamond model

The [solver](joint_diamond.py) covers damping multiplier 0.8–1.2, common
seed amplitude multiplier 0.98–1.02 and phase coordinate 0.45–0.55
simultaneously. The coordinate is u = tan(φ/2). On the chart from −1 to 1,
the sine is 2u/(1+u²) and the cosine is (1−u²)/(1+u²). Evaluating the
endpoints and the cosine maximum at zero where relevant gives conservative
rational bounds. The two seed modes share the preparation multiplier.
The initial energy interval encloses 4 + 0.075 times its square.

The experiment uses T = 8 and a half overlap. A 4 × 2 × 2 partition covers
the full product of the three intervals. Each cell uses the directed
fixed-point Taylor solver with Picard inclusion, pulse boundary splitting
and an energy ledger. A failed or unvisited cell prevents a global hull.
The measurement planner first regenerates every cell and compares the
entire receipt. A separate complex RK4 simulation at all corners and the
center of each cell agreed for all 144 checks within 2e-8 model units.
Adjacent cells share corners. Pointwise checks supplement interval coverage.

| Quantity | Lower bound | Upper bound |
| --- | ---: | ---: |
| Final target population | 0.02531546 | 0.03017992 |
| Integrated weighted loss | 0.16991090 | 0.25646748 |
| Signed work | −0.000150558 | 0.000147446 |

Bounds here are rounded outwards. The [machine-readable results](joint_diamond_results.json)
retain integer endpoints with scale 10^36. The work interval includes zero.

## What to measure

The four normalized observables are target, signed work, loss and bare
energy. The assumed additive errors are ±0.0001, ±0.00001, ±0.001 and
±0.001 respectively, in addition to a common fixed offset in ±0.003.
The digitizer step is 0.001 and both outcomes at a tie are allowed.
Costs are 2, 3, 1 and 1. AXIOM-GTC produces 244 compatible worlds.
Measuring loss once at cost 1 attains a worst-case damping interval
width of 0.2. Two compatible cells certify this floor for the specified
boxes. Within-cell dependencies are relaxed into intervals, so a tighter
model could improve the floor.

The parameters and calibration errors are simulation assumptions. None
of these observations establishes a lift force, gravitational change or
physical energy gain. Independent calibrated physical measurements remain
necessary. The receipt always sets physical_success to false.

Run from MAG-GRAV with a sibling AXIOM-GTC checkout and NumPy installed.

```sh
export PYTHONPATH=.:../axiom-gtc/src OPENBLAS_NUM_THREADS=1
python -m unittest omega.test_validated_diamond omega.test_joint_diamond
python -m omega.bench_joint_diamond
```

## Adaptive measurements

`adaptive_cover(domain, T=2, quadrant=2, max_width='1/100', max_cells=64)`
returns a `joint-adaptive-v1` receipt. The quadrant rotates the phase chart
by a multiple of π/2. The budget counts attempted boxes including parents.
The width threshold applies to target population within each accepted box.
A pending box prevents replay and planning.

Both `replay` and `design` regenerate the subdivision from the root, phase
chart, exact rational width, budget and integration settings. They compare
every saved leaf, enclosure and the hull. The planner uses regenerated
damping intervals and observables. The serial adaptive traversal preserves
the split order. The mapper argument accelerates uniform grids only.
Older uniform receipts remain readable. Earlier adaptive receipts omit
the subdivision settings, so regenerate them from the original experiment.
Replay verifies consistency with the supplied settings. It cannot establish
the origin of the experiment or validate physical lift.
