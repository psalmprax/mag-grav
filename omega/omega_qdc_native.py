"""Experimental CX-only physical routing adapter; no hardware fidelity claim."""
from .omega_qdc_topology import edges_for,placements,route

def route_native(width,gates,kind,*,retain=False,degree_layout=False):
    edges=edges_for(kind,width);ls=placements(width,gates,edges);lay=ls[-1] if degree_layout else ls[0]
    routed=route(width,gates,edges,lay,retain=retain);out=[]
    for op,*q in routed:
        if op=='SWAP':a,b=q;out.extend((('CX',a,b),('CX',b,a),('CX',a,b)))
        else:out.append((op,*q))
    return list(lay),tuple(out)
