"""Minimum-cost counterexample panels for projected bilinear observables.

A probe cost is the Hamming weight of the changed right operand, with a single
left basis excitation. Enumerate increasing costs; report only bounded optima.
Mathematical test design, not an assertion about physical experiments.
"""
from itertools import combinations

def find_collision(T,rows,max_weight=4):
    n=len(T)
    if n==0 or any(len(r)!=n or any(not 0<=z<1<<n for z in r) for r in T):raise ValueError("tensor")
    if not rows or any(not 0<x<1<<n for x in rows):raise ValueError("rows")
    if not 1<=max_weight<=min(n,4):raise ValueError("bounded weight")
    projections=[[sum(((r&z).bit_count()&1)<<j for j,r in enumerate(rows)) for z in line] for line in T]
    tested=0
    for w in range(1,max_weight+1):
        for i,line in enumerate(projections):
            for js in combinations(range(n),w):
                tested+=1
                y=z=0
                for j in js:y^=line[j];z^=T[i][j]
                if not y and z:
                    return {"status":"MINIMUM_WITHIN_PROBE_FAMILY","left_basis":i,"right_mask":sum(1<<j for j in js),"full_difference":z,"projected_difference":0,"cost":w,"tested":tested}
    return {"status":"NO_COLLISION_WITHIN_BOUND","max_weight":max_weight,"tested":tested}
