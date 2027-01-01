import json
from pathlib import Path
import numpy as np
if __package__:
    from .nexus_hardware_r11_control import Exchange,simulate
    from .nexus_hardware_r12_control import Pulse,coherent,scenarios,open_system,metrics,wave
else:
    from nexus_hardware_r11_control import Exchange,simulate
    from nexus_hardware_r12_control import Pulse,coherent,scenarios,open_system,metrics,wave

def test_block_and_channel_limit():
    s=scenarios(np.random.default_rng(23),3);p=Pulse()
    f,l=coherent(p,s,96)
    for i,sc in enumerate(s):
        r=simulate(Exchange(24,"flat",.995,0.),*sc[:4],steps=96)
        assert abs(r["infidelity"]-f[i])<1e-11
        assert abs(r["leakage"]-l[i])<1e-11
    s[:,4:]=1e20
    a=open_system(p,s,96);b=metrics((f,l))
    assert all(abs(a[k]-b[k])<1e-9 for k in a)

def test_frozen_candidate():
    d=json.loads((Path(__file__).parent/"evidence/nexus-hardware-r12-control.json").read_text())
    p=Pulse(**d["selected"]);assert wave(p,384) is not None
    s=scenarios(np.random.default_rng(120393),64)
    a=metrics(coherent(p,s,384))
    assert all(abs(a[k]-d["coherent_candidate"][k])<1e-10 for k in a)
    assert d["admission"] and all(d["open_candidate"][k]<d["open_baseline"][k] for k in a)
