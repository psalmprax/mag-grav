import json
from collections import Counter
from pathlib import Path
from r31_explorer import search, microscope, eta, target_budget, example_designs
p=Path(__file__).parent
rows=search(); kept=[r for r in rows if r['status'].startswith('passes')]
(p/'candidates_r31.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
res={'generated':len(rows),'rejected':len(rows)-len(kept),'passes_necessary_screen_only':len(kept),
     'rejection_reason_counts_overlapping':dict(Counter(reason for r in rows for reason in r['reasons'])),
     'survivors_linear_EM_source':sum(r['linear_EM_source'] for r in kept),
     'survivors_linear_both_sources':sum(r['linear_EM_source'] and r['linear_curvature_source'] for r in kept),
     'empirically_validated':0,'new_physics_discovered':0,
     'budget':target_budget(1000,.9,1e6),
     'hypothetical_Ti_Pt_90pct_differential':microscope(eta(.1,1),'MICROSCOPE_Ti_Pt_Earth_eta'),
     'null_Ti_Pt':microscope(0,'MICROSCOPE_Ti_Pt_Earth_eta'),
     'activated_magnetite':microscope(None,'activated_magnetite'),
     'identifiability':example_designs()}
(p/'results_r31.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print(json.dumps(res,indent=2))
