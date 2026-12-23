"""Generate an adaptive design with GTC. Independently check it without GTC."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from omega.phase_design import predictions, run, SCALE

HERE = Path(__file__).parent
RADII = [1000011, 5011, 1000011, 1000011]*32


def problem():
    result = run()
    if (result["scenarios"][-1]["energy_error"] != .1 or
            result["scenarios"][-1]["work_error"] != .0005 or
            result["scenarios"][-1]["policies"]["plus_decay"]["fixed_design"]["smaller_panel_min_pairs"]
            != [39, 6]):
        raise ValueError("fixed comparison changed")
    table = result["predictions"]
    key = [table, RADII, result["channels"], result["controls"], result["states"], SCALE]
    return table, sha256(json.dumps(key, separators=(",", ":")).encode()).hexdigest()


def generate(plan):
    from axiom_gtc.adaptive_design import solve_two
    table, digest = problem()
    return dict(problem=digest, policy=solve_two(table, RADII, plan=plan))


def require(test):
    if not test:
        raise ValueError("invalid adaptive design certificate")


def compatible(values, radius, doubled_reading):
    return {i for i, x in enumerate(values) if abs(2*x-doubled_reading) <= 2*radius}


def decide(policy, live):
    if not live:
        raise ValueError("reading outside model")
    if len(live) == 1:
        return None
    for branch in policy["branches"]:
        if live <= set(branch["live"]):
            return branch["second"]
    raise ValueError("uncovered first observation")


def verify(record):
    """Cover every real-valued observation cell and prove uniqueness of the first move."""
    table, digest = problem()
    require(record["problem"] == digest)
    p = record["policy"]
    a = p["first"]
    require(type(a) is int and 0 <= a < len(table) and p["valid_first"] == [a])
    require(set(p["blocked"]) == {str(j) for j in range(len(table)) if j != a})

    def group(indices, first):
        require(isinstance(indices, list) and all(type(i) is int and 0 <= i < 24 for i in indices))
        require(len(indices) == len(set(indices)) and len(indices) > 1)
        vals = [table[first][i] for i in indices]
        require(max(vals) - min(vals) <= 2*RADII[first])

    def separates(i, ids):
        return all(abs(table[i][x]-table[i][y]) > 2*RADII[i] for x,y in combinations(ids, 2))

    # Each invalid first action has one legal simultaneous overlap for
    # which every possible follow-up leaves at least two states confused.
    for key, ids in p["blocked"].items():
        group(ids, int(key))
        require(not any(separates(j, ids) for j in range(len(table))))
    for b in p["branches"]:
        group(b["live"], a)
        j = b["second"]
        require(type(j) is int and j != a and 0 <= j < len(table) and separates(j, b["live"]))

    # Closed endpoints and one point in each open component are exhaustive.
    edges = sorted({x+s*RADII[a] for x in table[a] for s in (-1, 1)})
    points = [2*x for x in edges]+[x+y for x,y in zip(edges, edges[1:])]
    actions = set()
    for z in points:
        live = compatible(table[a], RADII[a], z)
        if live:
            j = decide(p, live)
            if j is not None:
                require(separates(j, live))
                actions.add(j)
    # The second observation is chosen after seeing the first noisy
    # reading. The hidden index is used only by the observation generator.
    fine, _ = predictions(.01)
    checked = 0
    for k in range(24):
        for s in (-1, 0, 1):
            def reading(j, sign):
                return 2*(round(fine[j,k]*SCALE) + sign*(RADII[j]-11))
            live = compatible(table[a], RADII[a], reading(a, s))
            j = decide(p, live)
            for u in (-1, 0, 1):
                left = live if j is None else live & compatible(table[j], RADII[j], reading(j,u))
                require(left == {k})
                checked += 1
    return dict(first=a, excluded_first_actions=len(p["blocked"]), followups=sorted(actions),
                cells_checked=len(points), fine_sign_combinations=checked, worst_readings=2,
                fixed_minimum=3, physical_success=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", metavar="GTC_PLAN")
    args = parser.parse_args()
    if args.generate:
        data = generate(args.generate)
        verify(data)
        print(json.dumps(data, indent=2))
    else:
        print(json.dumps(verify(json.loads((HERE/"phase_policy.json").read_text()))))
