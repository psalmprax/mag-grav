"""Positive and adversarial controls for the arithmetic-only R6 ledger."""
from pathlib import Path
from fractions import Fraction
import json
from resources import audit

source = Path(__file__).with_name("summary.json").read_bytes()
result = audit(json.loads(source))
assert result["extra_wires"] == 18_400_000_000 and result["extra_rounds"] == 10

mutations = [
    (("profiles", 2, "physical_wires"), 33_610_000_000),
    (("profiles", 2, "extraction_rounds"), 41),
    (("profiles", 2, "distance"), True),
    (("profiles", 2, "risk_upper"), "0"),
    (("profiles", 2, "target_1e_minus_23_met"), True),
    (("target_admitted",), True),
    (("strict_same_resource_improvement",), False),
    (("d51_is_resource_tradeoff",), False),
    (("d41_risk_reduction",), "0"),
    (("d51_vs_d41_risk_ratio",), "1"),
    (("profiles", 1, "axes", 0, "circuit_sha256"), "0"*64),
    (("profiles", 1, "axes", 0, "graph_sha256"), "0"*64),
    (("profiles", 1, "axes", 0, "tail_upper"), "0"),
    (("profiles", 1, "axes", 0, "upper"), 0.1),
    (("profiles", 1, "axes", 0, "basis"), "z"),
    (("scope",), "hardware demonstrated"),
]
for path, value in mutations:
    data = json.loads(source)
    target = data
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = value
    try:
        audit(data)
    except ValueError:
        continue
    raise AssertionError(path)
# Preserve sum and overall risk but change the finite/tail decomposition on the
# same matched circuit. The independent graph-bound audit must refuse this too.
data = json.loads(source)
axis = data["profiles"][1]["axes"][0]
shift = Fraction(axis["tail_upper"]) / 2
axis["finite_upper"] = str(Fraction(axis["finite_upper"]) + shift)
axis["tail_upper"] = str(Fraction(axis["tail_upper"]) - shift)
try:
    audit(data)
except ValueError:
    pass
else:
    raise AssertionError("altered matched finite sum")
print(f"R6 resource ledger and {len(mutations) + 1} mutation controls passed")
