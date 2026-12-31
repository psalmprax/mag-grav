"""Reconcile modeled terminal-memory resource costs separately from hardware."""
from fractions import Fraction
import json
from pathlib import Path


def audit(summary):
    profiles = summary["profiles"]
    if len(profiles) != 3:
        raise ValueError("expected baseline, matched and frontier profiles")
    costs = []
    for row, d in zip(profiles, (41, 41, 51)):
        wires = 10_000_000 * (2*d*d - 1)
        for key, expected in (("distance", d), ("physical_wires", wires), ("extraction_rounds", d)):
            if type(row[key]) is not int or row[key] != expected:
                raise ValueError(key)
        if sorted(axis["basis"] for axis in row["axes"]) != ["x", "z"]:
            raise ValueError("expected separate X and Z profiles")
        axes = [Fraction(axis["upper"]) for axis in row["axes"]]
        if not all(0 <= value <= 1 for value in axes):
            raise ValueError("axis probability")
        risk = min(1, 10_000_000 * sum(axes))
        if risk != Fraction(row["risk_upper"]):
            raise ValueError("union bound")
        costs.append((risk, wires, d))
    baseline, matched, frontier = costs
    if not (frontier[0] < matched[0] < baseline[0] and matched[1:] == baseline[1:]
            and all(a > b for a, b in zip(frontier[1:], matched[1:]))):
        raise ValueError("resource ordering")
    if summary["d51_is_resource_tradeoff"] is not True:
        raise ValueError("frontier classification")
    return {"matched_wires": matched[1], "extra_wires": frontier[1]-matched[1],
            "extra_rounds": frontier[2]-matched[2], "scope": "modeled per basis, no hardware execution"}


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("summary.json").read_bytes())
    print(json.dumps(audit(data)))
