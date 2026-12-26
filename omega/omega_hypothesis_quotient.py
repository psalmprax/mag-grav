"""Observational equivalence quotient for finite experiment design."""
from .omega_probe_design import choose_probe

def quotient_probe(predictions,costs):
    rows=tuple(tuple(r) for r in predictions)
    if not rows or not rows[0] or len(rows)>32 or len(rows[0])>16 or any(len(r)!=len(rows[0]) for r in rows):raise ValueError("bounded prediction matrix")
    classes={}
    for i,col in enumerate(zip(*rows)):classes.setdefault(col,[]).append(i)
    groups=tuple(tuple(v) for v in classes.values());reps=[g[0] for g in groups]
    reduced=[tuple(r[i] for i in reps) for r in rows]
    result=choose_probe(reduced,costs,range(len(groups)))
    return dict(result,observational_classes=groups,exact_only_on_provided_observations=True)
