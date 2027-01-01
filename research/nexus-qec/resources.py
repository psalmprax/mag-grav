"""Reconcile a supplied R6 terminal-memory resource summary, not hardware.

This checks arithmetic and internal identity consistency only. The underlying
proof inputs must still be independently validated in their owning project.
"""
from fractions import Fraction
import json
from pathlib import Path


SCOPE = ("Direct noisy repeated extraction circuit memory, independent categorical p=.001 native RX/MRX, "
         "projected integer weighted matching, both readout bases, d rounds. No device or active logical gate claim.")
TARGET = Fraction(1, 10**23)


def exact(value):
    if type(value) is not str:
        raise ValueError("exact rational text required")
    f = Fraction(value)
    if str(f) != value:
        raise ValueError("canonical rational text required")
    return f


def hash_pin(value):
    if type(value) is not str or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
        raise ValueError("hash pin syntax")
    return value


def audit(summary):
    if summary.get("scope") != SCOPE or summary.get("passed") is not True:
        raise ValueError("unmatched summary scope/status")
    hash_pin(summary["extraction_source_sha256"])
    profiles = summary["profiles"]
    if len(profiles) != 3:
        raise ValueError("expected baseline, matched and frontier profiles")
    costs, axes_by_profile = [], []
    for row, d in zip(profiles, (41, 41, 51)):
        wires = 10_000_000 * (2*d*d - 1)
        for key, expected in (("distance", d), ("physical_wires", wires), ("extraction_rounds", d)):
            if type(row[key]) is not int or row[key] != expected:
                raise ValueError(key)
        if sorted(axis["basis"] for axis in row["axes"]) != ["x", "z"]:
            raise ValueError("expected separate X and Z profiles")
        axes = {}
        for axis in row["axes"]:
            upper, finite, tail = (exact(axis[k]) for k in ("upper", "finite_upper", "tail_upper"))
            if not (0 <= upper <= 1 and finite >= 0 and tail >= 0 and upper == min(1, finite + tail)):
                raise ValueError("axis probability decomposition")
            axes[axis["basis"]] = (upper, finite, tail, hash_pin(axis["circuit_sha256"]), hash_pin(axis["graph_sha256"]))
            hash_pin(axis["receipt_sha256"])
        risk = min(1, 10_000_000 * sum(axis[0] for axis in axes.values()))
        if risk != exact(row["risk_upper"]):
            raise ValueError("union bound")
        if row.get("target_1e_minus_23_met") is not (risk <= TARGET):
            raise ValueError("unmatched target admission")
        costs.append((risk, wires, d))
        axes_by_profile.append(axes)
    baseline, matched, frontier = costs
    if not (0 < frontier[0] < matched[0] < baseline[0] and matched[1:] == baseline[1:]
            and all(a > b for a, b in zip(frontier[1:], matched[1:]))):
        raise ValueError("resource ordering")
    for basis in ("x", "z"):
        before, after = (axes[basis] for axes in axes_by_profile[:2])
        if before[1] != after[1] or before[3:] != after[3:] or not after[2] < before[2]:
            raise ValueError("matched circuit, graph, finite sum or tail")
    if summary.get("d51_is_resource_tradeoff") is not True or summary.get("strict_same_resource_improvement") is not True:
        raise ValueError("frontier classification")
    if summary.get("target_admitted") is not any(cost[0] <= TARGET for cost in costs):
        raise ValueError("aggregate target admission")
    if exact(summary["d41_risk_reduction"]) != 1 - matched[0]/baseline[0] or exact(summary["d51_vs_d41_risk_ratio"]) != matched[0]/frontier[0]:
        raise ValueError("risk ratio")
    return {"matched_wires": matched[1], "extra_wires": frontier[1]-matched[1],
            "extra_rounds": frontier[2]-matched[2], "scope": "modeled per basis, no hardware execution"}


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("summary.json").read_bytes())
    print(json.dumps(audit(data)))
