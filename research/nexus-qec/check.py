from pathlib import Path
import json
from resources import audit

source = Path(__file__).with_name("summary.json").read_bytes()
result = audit(json.loads(source))
assert result["extra_wires"] == 18_400_000_000 and result["extra_rounds"] == 10
for key, value in (("physical_wires", 33_610_000_000), ("extraction_rounds", 41),
                   ("distance", True), ("risk_upper", "0")):
    data = json.loads(source)
    data["profiles"][2][key] = value
    try:
        audit(data)
    except ValueError:
        continue
    raise AssertionError(key)
print("R6 resource ledger and four mutation controls passed")
