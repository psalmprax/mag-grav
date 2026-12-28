"""Experimental topology-constrained routing, not physical hardware validation.
A 3-wire native abstract operation is allowed on a connected induced support.
No device fidelities, pulse or fault-tolerant effects are inferred.
"""
from collections import Counter,deque
from functools import lru_cache

def edges_for(kind,width):
    if not 1<=width<=128 or kind not in ('line','ring','grid'):raise ValueError('topology')
    edges={(i,i+1) for i in range(width-1)}
    if kind=='ring' and width>2:edges.add((0,width-1))
    if kind=='grid':
        cols=max(1,int(width**.5));edges={(i,i+1) for i in range(width-1) if i//cols==(i+1)//cols}
        edges|={(i,i+cols) for i in range(width-cols)}
    return tuple(sorted(edges))

def placements(width,gates,edges):
    counts=Counter(a for _,*q in gates if len(q)>1 for a in q);deg=Counter(x for e in edges for x in e)
    logical=sorted(range(width),key=lambda q:(-counts[q],q))
    physical=sorted(range(width),key=lambda q:(-deg[q],abs(2*q-width+1),q))
    p=[0]*width
    for a,b in zip(logical,physical):p[a]=b
    return tuple(dict.fromkeys((tuple(range(width)),tuple(p))))

def route(width,gates,edges,layout,*,max_states=20000,retain=False):
    graph=[set() for _ in range(width)]
    for a,b in edges:graph[a].add(b);graph[b].add(a)
    if sorted(layout)!=list(range(width)):raise ValueError('placement')
    def connected(s):
        if len(s)<=1:return True
        reached={s[0]};S=set(s)
        while True:
            nxt=reached|set().union(*(graph[q]&S for q in reached))
            if nxt==reached:return nxt==S
            reached=nxt
    @lru_cache(maxsize=16384)
    def path(src):
        if connected(src):return (),src
        queue=deque([src]);prev={src:None}
        while queue:
            s=queue.popleft()
            for a in s:
                for b in sorted(graph[a]):
                    t=tuple(b if q==a else a if q==b else q for q in s)
                    if t in prev:continue
                    prev[t]=(s,(a,b))
                    if len(prev)>max_states:raise ValueError('routing search exhausted')
                    if connected(t):
                        end=t;p=[]
                        while prev[t] is not None:t,e=prev[t];p.append(('SWAP',*e))
                        return tuple(reversed(p)),end
                    queue.append(t)
        raise ValueError('unreachable support')
    ops=[];current=list(layout);inverse=[0]*width
    for q,p in enumerate(current):inverse[p]=q
    desired=inverse[:]
    def swap(a,b):
        x,y=inverse[a],inverse[b];inverse[a],inverse[b]=y,x
        current[x],current[y]=b,a;ops.append(('SWAP',a,b))
    for op,*q in gates:
        src=tuple(current[i] for i in q);p,dst=path(src)
        if retain:
            for _,a,b in p:swap(a,b)
            if tuple(current[i] for i in q)!=dst:raise ValueError('layout tracking')
            ops.append((op,*dst))
            # A logical SWAP is an operation on values, not a relabeling.
        else:ops.extend(p+((op,*dst),)+p[::-1])
        if len(ops)>200000:raise ValueError('routed gate budget')
    if retain and current!=list(layout):
        # Restore the complete permutation via a spanning-tree leaf elimination.
        # Removing a settled leaf preserves connectivity of all remaining wires.
        tree=[set() for _ in range(width)];seen={0};queue=deque([0])
        while queue:
            a=queue.popleft()
            for b in sorted(graph[a]):
                if b not in seen:seen.add(b);tree[a].add(b);tree[b].add(a);queue.append(b)
        if len(seen)!=width:raise ValueError('disconnected topology')
        active=set(range(width))
        while len(active)>1:
            leaf=min(i for i in active if len(tree[i]&active)==1)
            src=current[desired[leaf]];queue=deque([src]);prev={src:None}
            while queue and leaf not in prev:
                a=queue.popleft()
                for b in sorted(tree[a]&active):
                    if b not in prev:prev[b]=a;queue.append(b)
            if leaf not in prev:raise ValueError('restore path')
            t=leaf;steps=[]
            while prev[t] is not None:steps.append((prev[t],t));t=prev[t]
            for a,b in reversed(steps):swap(a,b)
            active.remove(leaf)
        if current!=list(layout):raise ValueError('layout restoration')
    if len(ops)>200000:raise ValueError('routed gate budget')
    return tuple(ops)
