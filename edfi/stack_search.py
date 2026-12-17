"""Controlled planar stack comparisons; no lift or safety claim."""
from dataclasses import dataclass, replace
from itertools import permutations
from math import fsum, isfinite, pi
from edfi.multilayer import screen, CER, candidates


def match(layers, reference):
    """Match thickness and areal mass by scaling, then trading Cu and Al."""
    layers, reference = tuple(layers), tuple(reference)
    t = fsum(x.thickness for x in reference)
    m = fsum(x.thickness*x.density for x in reference)
    if not layers or not reference:
        raise ValueError('nonempty stacks required')
    a = [replace(x, thickness=x.thickness*t/fsum(y.thickness for y in layers)) for x in layers]
    cu = [i for i,x in enumerate(a) if x.name == 'Cu']
    al = [i for i,x in enumerate(a) if x.name == 'Al']
    if len(cu)!=1 or len(al)!=1:
        raise ValueError('one Cu and one Al required')
    i,j = cu[0],al[0]
    delta = (m-fsum(x.thickness*x.density for x in a))/(a[i].density-a[j].density)
    a[i] = replace(a[i], thickness=a[i].thickness+delta)
    a[j] = replace(a[j], thickness=a[j].thickness-delta)
    return tuple(a)


def orders(layers):
    """Enumerate nonceramic layer orders, retaining dielectric separators."""
    layers = tuple(layers)
    if not 1 <= len(layers) <= 7 or len(layers)%2 != 1 or any(x.name != CER.name for x in layers[1::2]):
        raise ValueError('expected alternating stack with up to four functional layers')
    if any(x.name == CER.name for x in layers[::2]):
        raise ValueError('unexpected ceramic layer')
    for p in permutations(layers[::2]):
        yield tuple(x for i,l in enumerate(p) for x in ((l,layers[2*i+1]) if i<len(p)-1 else (l,)))


def scenarios(layers):
    """Illustrative magnetite uncertainty scenarios, not measured bounds."""
    for mur,sigma in ((2.,100.),(10.,1000.),(50.,10000.)):
        yield tuple(replace(x,mur=mur,sigma=sigma) if x.name=='magnetite proxy' else x for x in layers)


@dataclass(frozen=True)
class Score:
    order: tuple
    worst_amplitude: float
    max_absorption: float
    areal_mass: float


def search(layers, frequencies=(100.,1000.,10000.), k=100.):
    """Rank finite grid by worst amplitude, then lowest maximum absorption."""
    frequencies = tuple(frequencies)
    if not 1<=len(frequencies)<=32 or any(not isfinite(f) or f<=0 for f in frequencies):
        raise ValueError('invalid frequency grid')
    results=[]
    for a in orders(layers):
        r=[screen(s,k,2*pi*f,.001) for s in scenarios(a) for f in frequencies]
        results.append(Score(tuple(x.name for x in a[::2]),min(abs(x.transmission) for x in r),
                             max(x.input_flux for x in r),r[0].areal_mass))
    return sorted(results,key=lambda x:(-x.worst_amplitude,x.max_absorption,x.order))


def benchmark():
    c=candidates()
    return {name:search(match(c[name],c['A'])) for name in ('A','B','C','D')}
