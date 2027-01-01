# R28: exact single-balance incompatibility certificates

## Scope and reproducibility

This is generic affine arithmetic, not a physical-system model. The stage
baseline was `5db5b2cf60a8163d654f2ae66f63d21e70e7e4fc` (R27).
Its exact replay was sound, but a balance wholly outside hard declared bounds
could still abstain when the floating-point proposal could not resolve the
small gap. The following addition removes that avoidable abstention without
changing the existing certificate schema or independent replay algorithm.

For `a*x = b` and `l_i <= x_i <= h_i`, compute exactly

```
L = sum(min(a_i*l_i, a_i*h_i))
H = sum(max(a_i*l_i, a_i*h_i))
```

If `b < L`, combine `a*x <= b` with bounds cancelling its coefficients;
if `b > H`, use `-a*x <= -b` instead. For each nonzero coefficient the
corresponding bound has nonnegative weight `abs(a_i)` and the selected
orientation of the equality has weight 1. The weighted coefficients vanish
and the weighted right-hand side is respectively `b-L` or `H-b`, strictly
negative. The existing independent exact Farkas checker must accept this
witness before publication. Equality at a boundary is not a contradiction.
Joint conflicts where every individual row intersects its box still use the
existing exact elimination / numerical proposal and replay routes. Resource
limits and possibility of abstention remain.

At the fixed seed 13790, 60 generated rational boxes with 1–5 dimensions
were checked against independently enumerated box corners. At each pair of
extrema, two infeasible offsets of `10^-23` and two feasible boundary controls
were tested against both the untouched R27 source and the candidate.

| Exact fixture | Frozen R27 | Candidate |
| --- | ---: | ---: |
| Infeasible certified | 0/120 | 120/120 |
| Infeasible unresolved | 120/120 | 0/120 |
| Feasible certified | 120/120 | 120/120 |
| Independently replayable certificates | 120/240 | 240/240 |

Both additional single-variable contradictions separated by `10^-35` were
unresolved in the frozen implementation and certified in the candidate.
Tampered proof and exact shared cancellation controls passed. No solver was
permitted to execute on the new incompatible-row path. One local timing
observation for the 240-case panel was 4.696 s frozen versus 1.287 s candidate;
this is not a hardware-independent speed claim. Focused tests: 15/15;
complete scoped generic metrology suite: 99/99, no skips/failures/errors.
Reproduce with:

```
OPENBLAS_NUM_THREADS=1 python -m unittest metrology.test_exact_bound_certificate metrology.test_scalable_ledger -v
OPENBLAS_NUM_THREADS=1 python verify_metrology.py
```

## Physical interpretation boundary

The existing [R33 impulse note](../omega/R33_IMPULSE.md) already derives
`P_end - P_start = integral F_ext dt` for momentum in an inertial frame,
including contributions of moving material and field momentum, rather than
inferring the change from the same force reading. Internal forces exchange
momentum; they do not supply a net external impulse to a closed total system.
For an isolated system with no momentum flux, total momentum is conserved.
A supported system is not isolated; gravity and other boundary interactions
must be included when applicable. Thus a sustained change in total momentum
in a truly isolated system is inconsistent with this standard balance.

The existing synthetic null example has a 10 µN apparent static interaction
before accounting for momentum, and exactly zero after accounting for it.
The null prediction could fail on independently calibrated real observations
with independently justified completeness and uncertainty bounds, but neither
these rational certificates nor that synthetic example establish such an
observation, a new coupling, gravitational modification or self-levitation.
A model inconsistency is conditional on the supplied data/model; it is not
proof of which assumptions failed. This work does not provide a physical
force design or establish a lift-producing term.
