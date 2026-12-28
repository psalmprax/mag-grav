# R15 joint calibration identified-set certificate

**Scope:** generic, offline analysis of bounded affine observation records. All included readouts are synthetic in normalized units. There are no physical test results, no modified-gravity claims and no apparatus design claims. The experiment is relative to the actual existing MAG-GRAV stage metrology code at commit `64188319240c679483e9e867f97016e9786573a6`.

## What is new in this repository

Existing `force_contrast.py` cancels declared polynomial drift, and `certified_minimax.py` certifies the best prechosen minimum-worst-case linear contrast; `reference_transfer.py` and `paired_budget.py` then transfer exact bounded intervals between independent channels. These are sound under their models. A fixed symmetric interval can still be wider than the full feasible parameter set given the actual observed readings.

Rather than collapse each observation group to one contrast before merging it, the R15 method retains every declared hard bound and all shared nuisance variables in a single affine feasibility model. It is an application of ordinary linear-programming duality, not a claim of new mathematical theory or physical discovery.

For observations with row vectors \(a_i\), unknown parameters \(x\), and independently specified closed intervals \([l_i,u_i]\), define

\[
\mathcal P=\{x:l_i\le a_i^Tx\le u_i\}.
\]

The target is \(c^Tx\). With the interleaved inequalities \(Ax\le b\), bounds are obtained as the exact minimum and maximum of \(c^Tx\) over \(\mathcal P\).

For an upper-bound certificate the independent verifier checks the rational witnesses \(x_+\) and \(\lambda_+\):
\[
Ax_+\le b,\quad \lambda_+\ge0,\quad A^T\lambda_+=c,\quad c^Tx_+=b^T\lambda_+.
\]
These identities prove both attainability and that every other feasible parameter vector has target at most the reported endpoint. The lower certificate uses \(-c\). No numerical solver is used to verify any certificate.

An exact null direction \(Av=0\), \(c^Tv\ne0\) shows that the target cannot be structurally identified from the declared observations; feasibility is **not** asserted by that result. An exact Farkas certificate \(\lambda\ge0, A^T\lambda=0, b^T\lambda<0\) shows the declared record is incompatible. The algorithm proposes bases with SciPy HiGHS, reconstructs exact rational endpoints and duals, and returns **abstain_unverified** whenever no proof can be reconstructed. Exact row reduction removes redundant parameter coordinates; the target's row-space membership is checked before projecting them out.

## Matched baseline and synthetic cases

The single-channel benchmark uses the actual stage's 24 crossed-readout contrast labels, jittered timestamps, bounded heterogeneous observation errors, quadratic nuisance drift and a declared shared transfer bound. The stage minimum-error linear contrast is evaluated unchanged. A second design simulates an independent reference readout with shared quadratic drift, separate channel offsets and other declared nuisances. The old baseline computes both stage minimax contrasts and combines their bounded intervals with the stage reference-transfer solver. The new joint solver receives the same raw synthetic observations and same supplied transfer bound; it additionally retains the fixture's known common drift rather than discarding it in separate summaries.

Fixed seeds were declared in the benchmark script, with 120 single-channel cases, 120 joint-reference cases and 40 dedicated zero-signal controls in each channel family. The data generator computes the declared polynomial directly and independently through its recursive finite-difference trajectory:
\[
d(t+h)-d(t) = d'(t)h + a_2h^2,\quad d'(t+h)=d'(t)+2a_2h.
\]
Every cumulative increment telescopes exactly to the direct polynomial minus its initial value. This is a mathematical accounting identity, **not a test of gravitational or mechanical conservation in a real apparatus**.

| Panel | Cases | Strictly narrower | Aggregate width reduction | Median width reduction |
|---|---:|---:|---:|---:|
| Single channel | 120 | 120 | 22.85% | 22.89% |
| Joint reference | 120 | 120 | 35.92% | 35.31% |
| Dedicated zero: single | 40 | 40 | 22.20% | 23.23% |
| Dedicated zero: joint | 40 | 40 | 36.61% | 37.32% |

All 480 incumbent minimax calls received exact certificates. The new method recovered a proved bounded interval in **320/320** cases, always containing the synthetic calibration truth and lying inside the incumbent interval. All 99 zero-truth records (80 explicit controls plus 19 naturally zero cases) retained zero. The new intervals preserve the entire independent transfer ambiguity floor, at least twice the fixed supplied half-bound; repeating a readout cannot make this floor disappear. The result demonstrated here is interval-width improvement, not lower physical detector noise.

The independent-reference model can be made stronger than the old baseline by using sharp endpoints while still allowing distinct channel drift slopes/curvatures. Across all **160** joint-reference records, using the fixture's common drift gave a further **6.07% aggregate / 5.27% median width reduction** relative to that independent-sharp ablation. Twelve deliberately violated common-drift fixtures all yielded exact Farkas incompatibility witnesses; relaxing that one assumption recovered the original compatible interval in all 12.

## Verification

- 320 full observation records and exact endpoint certificates are archived, independently replayed without the numerical solver.
- 160 independent-sharp ablation certificates and 12 paired inconsistency/recovery controls are archived separately.
- An independent tiny-polytope geometric oracle enumerates intersections and uses the Leibniz determinant and Cramer's rule, matching the exact endpoint bounds in 36 random two- or three-variable cases.
- Additional controls include missing reference/structural nullspace, rank-deficient identifiable sum, repeated shared systematic floor, omitted cubic drift, exact point intervals, invalid input and tampering.
- 11,520 exact direct/recursive evaluations and 11,520 telescoping checks.
- Targeted original stage tests remain unchanged.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest metrology.test_joint_interval metrology.test_forces metrology.test_minimax metrology.test_transfer metrology.test_paired -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m metrology.benchmark_joint_interval --count 120 --zero-count 40 --out benchmark-r15-full.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m metrology.ablate_joint_interval benchmark-r15-full.json ablation-r15.json
python -m metrology.replay_joint_interval benchmark-r15-full.json ablation-r15.json
```

## Limitations and admission criteria

A narrow certified interval is only conditional on the supplied data and bounds. It cannot certify input provenance, reference calibration, clock integrity, physical noise, causal interpretation or the correctness of a common-drift assumption. Contamination exactly aligned with the declared target can remain indistinguishable; a consistent model is not necessarily the right model. In particular, if arbitrary transfer is allowed without an independent bound or observations, the target can be structurally unidentifiable, not merely noisy.

No physical measurement has been conducted or verified here. Any application to actual calibration records needs independent validation of declared bounds and shared-nuisance assumptions, genuine controls, and independent replication. This software does not establish an effect on gravity, propulsion, or a physical instrument.
