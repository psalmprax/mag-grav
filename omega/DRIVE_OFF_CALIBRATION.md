# What calibration is enough to identify damping?

The previous [phase stress test](PHASE_ROBUSTNESS.md) assumed a perfectly prepared unit pump during the separate drive-off measurement. The new experiment lets its amplitude vary by ±2% while keeping the original coupled-experiment uncertainty model. These are normalized simulation units.

**The original extra measurement is insufficient under this change.** With timing error ±5 and late-read error ±0.1000261, the best single delay on the 96-point grid has worst separation −0.064388. Even measuring the initial energy to ±0.005 leaves a small overlap. With initial precision ±0.001 the optimal delay is 285 and the gap is +0.001824. The initial reading needs a much more precise channel than the late reading. Its physical availability is unknown.

## What is identified

For initial amplitude error bound a, the initial energy E lies in [4(1−a)², 4(1+a)²]. During this separate unforced measurement the late energy is E exp(−0.004 λ t) for λ in {0.8, 1, 1.2}. Both measurements must share the same initial energy. The initial reading is assumed instantaneous, with its uncertainty already included in the radius r.

A common initial reading for two candidate energies x and y requires |x−y| ≤ 2r. Let l denote the lower late decay factor for the slower candidate, h the upper factor for the faster, and e the late error radius. We minimize l x − h y − 2e over the compatible energies. For l > h take x at the minimum initial energy and y at the smaller of x+2r and the maximum initial energy. Otherwise take y at the maximum and x at the larger of y−2r and the minimum. The unpaired case allows the full energy span. A positive worst margin separates the hypotheses, with a 1e−11 numerical guard. Unit tests independently solve the same constraint problem by linear programming.

| Pump uncertainty | Initial reading | Pairwise separation on the delay grid |
| --- | --- | --- |
| Exact | Omitted | Possible |
| ±2% | Omitted | Impossible |
| ±2% | ±0.005 | Impossible |
| ±2% | ±0.001 | Possible |
| ±5% | Exact | Impossible |

The ±2% limit for the initial radius is approximately 0.004497. This is a grid-specific floating-point calculation. The three drive-off loss classes are independently checked in 5,049 deterministic cases.

## Acquisition cost and replay

The early and late readings form one composite action of price two. It returns a class only when exactly one damping value survives the intersection. The other actions cost one each. The solver cannot identify all 24 states within two actions. A three-action policy costs at most **four individual readings**. An independent checker covers all endpoint and intermediate cells of the selected boxes.

The additional replay uses the actual calibration decoder on reachable branches, 32 new perturbation sets and all 24 states, with negative, zero and positive sensor errors. All 51,416 generated terminal paths identified the correct state. They share inputs. They are neither independent trials nor a proof that the sampled, widened coupled boxes cover every continuous perturbation. Errors in the separate pump are independent of the coupled preparation in this model.

## Physical interpretation

The supported-force checks use synthetic paired records. A 100 µN apparent force disappears when the corresponding momentum change is accounted for. The normalized decay model is separate from those SI force checks. This study measures observability in a model. No real apparatus, lift or gravity modification was demonstrated.

Run from MAG-GRAV with the matching AXIOM-GTC source directory. NumPy and SciPy are required.

```sh
export PYTHONPATH=.:../axiom-gtc/src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest omega.test_drive_off_calibration
python -m omega.drive_off_calibration
```

[Stored results](drive_off_calibration_results.json) include the sensitivity grid, complete policy and simulated controls.
