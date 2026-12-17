# Q-CERT — Quantum State and Observable Certification Engine

Working component name, not a separately released package. Baseline: MAG-GRAV R4.7, commit 090ab6edf6dc1214c10f4cd51fd30ea23850df5f.

## Purpose and mathematical contract

For a fixed finite-dimensional Hermitian Hamiltonian H, Hermitian observable Q, and nonnegative excitation budget b, certify bounds on Tr(rho Q) for every positive semidefinite density matrix rho with Tr(rho)=1 and Tr(rho H)<=E0+b, where E0 is the minimum eigenvalue of H. H and Q must use consistent physical units; Q need not be a charge. An independently checked rational upper bound u>=E0 and multiplier lambda>=0 with Q+lambda H-sI positive semidefinite imply Tr(rho Q)>=s-lambda(u+b). Apply the same construction to -Q for the upper bound. This is a conservative outer interval, not a proof of attainability or a globally optimal dual solution.

The R4.6 engine performs exact rational spectral brackets using Schur complements; R4.7 realifies complex Hermitian matrices and proposes rational trial vectors from floating-point eigensolves. Exact Rayleigh quotients and PSD checks, not the floating-point proposals, support the certificate. Adaptive multiplier search retains the best bound found. No time evolution or physical state preparation is performed by this component.

## Implemented API and example

- self_lift/certified_response.py: lower_certificate, charge_bounds, verify; real symmetric dimension 1..32.
- self_lift/hermitian_response.py: bounds, replay, realify; complex Hermitian dimension 1..16. Input entries are integers, rational strings or Fraction objects, or pairs (real, imaginary) of these exact components. Native Python complex and float inputs are not accepted as exact values.
- self_lift/material_response.py: separate reduced two-level response model.
- Tests: python -m unittest self_lift.test_certified_response self_lift.test_hermitian_response -v

```python
from fractions import Fraction as F
from self_lift.hermitian_response import bounds, replay
H = ((1, (0,-1)), ((0,1), 1))
Q = ((0, (0,1)), ((0,-1), 0))
b = F(1,4)
c = bounds(H, Q, b)
assert replay(H, Q, b, c)
assert (c.lower.lower, -c.negative_upper.lower) == (F(3,4), F(1))
```

This example is the existing rotated two-state regression. Every admissible state has a strictly positive Q expectation. The operators are synthetic; Q is not a measured gravitational charge.

## Applications and readiness

| Application | Current scoped use | Required extension for broader application |
| --- | --- | --- |
| Quantum computing and VQE | Certify observables of small specified Hamiltonians under an excitation budget | Hardware noise and measurement uncertainty, circuit semantics, scalable local Hamiltonians |
| Quantum materials | Screen spin, magnetization, polarization or other supplied operators | Calibrated material Hamiltonians, many-body methods, finite temperature and parameter uncertainty |
| Quantum chemistry | Small active-space observable bounds with exact rational input | Integral generation, truncation and rounding error enclosures, larger active spaces |
| Superconductivity | Reduced quantum models with supplied observables | Calibrated many-body models, flux dynamics and experimental validation |
| Quantum energy storage | Bound supplied energy or other observables at fixed budget | Charging dynamics, ergotropy and reservoir accounting |
| Quantum sensors | Bound expectation of a specified small-system signal operator | Parameter-dependent Hamiltonians, response derivatives, noise, Fisher information and calibration |
| Entanglement witnesses | Certify expectation of a supplied Hermitian witness; a correctly defined witness may exclude separability when the entire certified interval is negative | Witness construction/validation, partition conventions and scaling |
| Quantum thermodynamics | Fixed-H energy-constrained observable bounds | Gibbs-state/entropy constraints, open-system dynamics |
| Quantum control | Reject target observables outside the certified interval | Reachability, control pulses, dynamics and robustness |
| MAG-GRAV | Reject modeled charge reversal where the certified lower bound is positive | Measured source/probe coupling, absolute SI force predictions, artifact control and independent replication |

A bound crossing zero is inconclusive, not proof of charge reversal. A positive lower bound excludes reversal only within the given Hamiltonian, observable and budget. Exact arithmetic does not validate physical model assumptions or discretization. The engine is not a quantum computer, universal quantum circuit simulator, cryptographic tool or established antigravity mechanism.

## Future roadmap (not implemented)

1. Native exact complex Hermitian LDL decomposition, sparse/block structure, bit-growth limits and benchmarks.
2. Certified dual optimality gaps and primal feasible witnesses, including zero-budget and degenerate cases.
3. Interval-valued operators and rigorous approximation/truncation uncertainty.
4. Multiple linear constraints, symmetry sectors and scalable local Hamiltonians.
5. Portable certificate schema, standalone API/package, reproducibility and adversarial tests.
6. Optional integration adapters for APEDP (candidate physical model discovery), SCIENTIA-X (symbolic/program hypothesis search), and AXIOM-GTC (tensor representation/optimisation). No integration or performance advantage is claimed.
7. Domain-specific calibration and benchmark comparisons with established solvers before making research or industrial claims.

## Project sequencing

Preserve the R4.7 implementation and unified regression coverage. Prioritize MAG-GRAV external dynamic field inversion (EDFI) as a separate research direction, not a replacement for Q-CERT. Use Q-CERT where a well-defined finite-dimensional energy/observable exclusion problem arises. No physical or commercial feasibility is implied. This documentation change does not add engine features or close outstanding implementation limitations.
