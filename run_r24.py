"""Reproducible finite moving-mirror benchmark."""
import json
from dataclasses import asdict
from pathlib import Path
from r24_enclosure import Mirror,Photon,State,evolve

def main():
    z=State(Mirror(-1,-.5,10),Mirror(1,0,10),(Photon(0,.5,1),))
    o=evolve(z,40)
    out={'units':'normalized c=1; synthetic; freely recoiling unbound point mirrors', 'initial':asdict(z),'final':asdict(o['state']), 'initial_ledger':dict(zip(('energy','momentum','center_of_energy'),z.ledger())), 'final_ledger':dict(zip(('energy','momentum','center_of_energy'),o['state'].ledger())), 'events':o['events'], **{k:v for k,v in o.items() if k.startswith('max_')}}
    Path(__file__).with_name('results_r24.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__': main()
