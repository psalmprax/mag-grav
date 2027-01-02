from fractions import Fraction

from metrology.optical_ruler_holdout import minimal_conflict


def test_three_row_contradiction():
    # Both endpoints forced high, midpoint forced low. Every pair feasible.
    rows = [(0, 2), (1, 2), (Fraction(1, 2), -1)]
    assert minimal_conflict(iter(rows), 1) == (0, 1, 2)
    for i in range(3):
        assert minimal_conflict(rows[:i] + rows[i + 1:], 1) is None
