# When can the experiment identify damping?

The drive-off simulation now allows an unknown constant sensor offset shared by every reading in one trace. Each delayed measurement also has a separately bounded drift and timing error. The initial energy is shared by the entire trace. The rates, energy and delay use normalized simulation units.

For each pair of rates, a linear program finds the two initial energies and offset difference that give the smallest worst overlap slack. It enforces compatible initial readings and checks both interval directions for every delay. Only a strictly positive margin above numerical tolerance qualifies. A separate decoder fits one energy and offset to every observed reading under each candidate rate. A negative margin yields an explicit ambiguous trace that the decoder checks.

## Measured in simulation

The [replay record](joint_calibration_results.json) uses ±2% preparation error, ±0.001 initial precision, ±5 time jitter and ±0.1000261 late measurement error. The design grid spans 125 through 465 in increments of 20. It tries one delayed reading first and all pairs if necessary.

| Shared offset bound | Extra late drift | Best margin | Guaranteed on this grid under the model |
| ---: | ---: | ---: | --- |
| 0 | 0 | +0.001824 | Yes |
| 0.001 | 0 | +0.000346 | Yes |
| 0.002 | 0.0005 | −0.002027 | No |
| 0.005 | 0.001 | −0.007147 | No |

All 120 random trials per setting retained the correct rate. The same seed controls nuisance draws across settings. Sampling alone missed both failures. For example, initial energy reading 3.8456 and a reading of 1.1043435668 at delay 285 are compatible with rates 1.0 and 1.2 in the last setting.

`coupled_plan` accepts independently supplied R32 interval envelopes and adds a composite loss measurement to the GTC planner only after separation. Its cost includes all readings. The result remains conditional on the supplied envelope. The older empirical guard for the driven simulation has no continuous-time proof. The drive-off model assumes non-destructive repeated reads, and no experimental calibration was supplied.

## Force controls

`metrology.blind_pairs.evaluate` checks a frozen set of paired support-force records and the separately committed assignment reveal. Require at least two active and two sham pairs. The challenge record in each pair uses the existing active field. The blank is the matched supported control. The caller must arrange actual blinding, use a protected randomized assignment, and independently retain both digests before analysis. The checker rejects identical records, incompatible schedules within a pair, and different weight scales across runs. Distinct digests alone cannot establish independence.

A residual above the sham envelope calls for investigation. Simulated tests supply zero, injected and failed-sham controls. No result from this code establishes flight, gravity modification or an unexplained force.

```sh
export OPENBLAS_NUM_THREADS=1
python -m omega.joint_calibration
python -m unittest omega.test_joint_calibration metrology.test_blind_pairs
```
