# When the two-reading result breaks

The nominal R32 phase experiment still identifies 24 hidden states in two adaptive readings. That result depends on accurate preparation, phase and timing. Adding even the smallest tested perturbations leaves one pair of damping settings indistinguishable across all 128 original measurements under the independent interval model.

## Experimental change

A new drive-off calibration runs the pump with both couplings disabled and measures only mode 0 energy. The assumed initial pump amplitude is exactly one. Under the same equations the reading is

\[
E_0(t) = 4\exp(-0.004\,\lambda t).
\]

The initial seed error applies to modes 2 and 4. Pump calibration error, mode leakage and correlated sensor behavior would require another study. All times and energies in this section are normalized simulation quantities.

For each declared timing tolerance the algorithm scans delays 25 through 500 in steps of five and maximizes the smallest adjacent loss-class gap after endpoint errors and sensor uncertainty. This adds one action, index 128. It independently constrains damping, leaving phase discrimination to the coupled measurements. The policy does not need to use the calibration first.

| Phase ±rad | Seed amplitude ± | Delay ± | Added drift, ticks | Inseparable original pairs | Selected delay | Worst readings after extension | Failures on fresh paths |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.005 | 0.1% | 1 | 50 | 1 | 240 | 3 | 0/9,608 |
| 0.020 | 0.5% | 2 | 100 | 2 | 250 | 3 | 0/12,354 |
| 0.060 | 2.0% | 5 | 250 | 16 | 285 | 3 | 0/17,898 |

The worst case above is exact for the constructed observation boxes. It is an empirical finding for the underlying continuous parameter range. One tick is 0.0000001. Nominal sensor radii are 0.1 for energy and 0.0005 for signed work, plus 11 ticks for numerical and rounding allowance. A further independent drift radius is applied to each reading. All original inseparable pairs are listed in [the recorded policies](phase_robustness_results.json).

### How the first failure changed the experiment

1. A 27-point grid crossed negative, zero and positive errors in phase, preparation and timing. The solver used a 0.04 integration step. The drive-off response is monotone and can be bounded at the two timing endpoints.
2. With the new drive-off action, two probes were insufficient at every nonzero perturbation. Three succeeded inside the boxes. The widest unguarded boxes produced **one failed path in 12,408** when tested on 24 off-grid draws at step 0.02. The result remains in the JSON under `extended`.
3. After seeing that failure, the revised model added 10% of each state and channel's sampled range on each side of the nonlinear predictions. This heuristic does not modify the analytic row. The original cases all passed. A separate seed generated 32 further draws per tolerance and all 39,860 fresh terminal paths passed. Some branches stop after fewer readings. These paths share draws and states and are not independent statistical trials.

The GTC checker enumerates closed endpoints and intermediate open regions to verify policy coverage and cost. A separate simulation routes each noisy reading using only prior observations and checks the true state at termination. Sign choices cover negative, zero and positive measurement error. Inseparability applies to independent boxes. A joint model that estimates shared persistent nuisance parameters could change the result.

The unperturbed study also tests unequal acquisition prices. With hypothetical prices 1, 2, 1, 5 for target, work, loss and delayed energy, the planner selects an initial target measurement at index 4 and achieves worst total cost 6 within three readings. Prices have no physical or timing calibration.

## A separate SI force check

[weight_screen.py](../metrology/weight_screen.py) consumes active and equal-mass blank runs with 24 supported windows each. It reuses the synchronized momentum and force audit, requires all seven absolute error channels, and subtracts the blank interval conservatively. Nominal background is gravity alone. Common nominal weight cancels in the force contrast. Include uncertainty in mass matching and unequal apparatus in the error bounds. A supported blank inconsistent with zero invalidates the screen.

The [synthetic controls](../metrology/weight_screen_synthetic.json) include zero, 100 µN and weight-scale injections. A one-kilogram mass at 9.81 m/s² requires 9,810,000 µN to balance gravity. A regression test cancels an apparent support change using independently accounted momentum. These controls check the arithmetic. They provide no experimental evidence of thrust.

A measured record needs synchronized lab-frame momentum including internal moving parts and fields, support force, independent bounds, calibrated timing and controls. Even a residual comparable to weight demands scrutiny of ordinary forces and independent replication. This software never reports physical success. The force data and normalized R32 simulations are separate. No conversion between them has been established.

For measurement context, see [Tajmar, Neunzig and Weikert](https://doi.org/10.1007/s12567-021-00385-1). The published apparatus provides a distinct example of a null result and the importance of resolving systematic effects. Its measurements are not inputs to this study.

## Reproduce

Use Python with NumPy and the [matching GTC revision](https://github.com/psalmprax/axiom-gtc/commit/9c66cbd07df6c7a755214b9db7ccc8cea59dea34). The force screen runs without GTC. To inspect the exact paired input layout, print `metrology.weight_screen.fixture()` as JSON.

```sh
export PYTHONPATH=.:../axiom-gtc/src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m omega.phase_robustness
python -m metrology.weight_screen --synthetic
python -m unittest omega.test_phase_robustness metrology.test_weight_screen
```

For a real record, replace the synthetic flag with a JSON path containing mass_kg, gravity_m_s2, weight_error_uN, active and blank. Use integer quantities or decimal or rational strings, with the same keys and units as the fixture.
