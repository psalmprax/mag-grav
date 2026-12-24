"""Independent integer and causal semantics. No compiler imports."""
from itertools import product


def verify_product(terms, target=((1, 0, 0, -1), (0, 1, 1, 0))):
    if type(terms) is not list or len(terms) > 4:
        raise ValueError("product limit")
    for term in terms:
        if (type(term) is not list or len(term) != 3 or
            any(type(v) is not list or len(v) != 2 or
                any(type(c) is not int or abs(c)>1 for c in v) for v in term)):
            raise ValueError("malformed term")
    # Bilinearity makes these four evaluations a complete basis, over exact scalars.
    for i, j in product(range(2), repeat=2):
        for out in range(2):
            if sum(a[i]*b[j]*c[out] for a,b,c in terms) != target[out][2*i+j]:
                raise ValueError("wrong coefficient")
    return True


def verify_graph(batch, graph):
    if (type(batch) not in (tuple,list) or not 1<=len(batch)<=64 or
            not 1<=len(batch[0])<=512 or any(len(row)!=len(batch[0]) or
            any(type(v) is not int or v<0 for v in row) for row in batch)):
        raise ValueError("invalid input batch")
    nodes, leaves, live = graph["nodes"], graph["leaves"], graph["final_queries"]
    stage = graph["pass_name"]
    if stage not in ("dense","common","live","synthesized"):
        raise ValueError("unknown transformation")
    if len(nodes) > sum(map(len, batch)) or len(leaves) != len(batch):
        raise ValueError("wrong graph size")
    paths = []
    for i, (p,t) in enumerate(nodes):
        if type(p) is not int or not -1 <= p < i or type(t) is not int or t < 0:
            raise ValueError("invalid causal dependency")
        paths.append((paths[p] if p>=0 else ())+ (t,))
    if (any(type(i) is not int or not 0 <= i < len(nodes) for i in leaves+live)
            or [paths[i] for i in leaves] != list(map(tuple,batch))):
        raise ValueError("readout mismatch")
    if stage == "dense":
        expected = [tuple(row[:j]) for row in batch for j in range(1,len(row)+1)]
        if paths != expected or leaves != list(range(len(batch[0])-1,len(paths),len(batch[0]))):
            raise ValueError("wrong dense graph")
    else:
        expected = {tuple(row[:j]) for row in batch for j in range(1,len(row)+1)}
        if set(paths)!=expected or len(set(paths))!=len(paths):
            raise ValueError("unmerged or extra prefix")
    required = list(range(len(nodes))) if stage in ("dense","common") else sorted(set(leaves))
    if live != required:
        raise ValueError("missing final-layer query")
    if stage=="synthesized":
        spec = graph["rotation"]
        if spec["products"]!=len(spec["terms"]):
            raise ValueError("incorrect product count")
        verify_product(spec["terms"])
    elif graph["rotation"] is not None:
        raise ValueError("unexpected rotation")
    return True
