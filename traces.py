"""Parse undirected WEBKNOSSOS paths without trusting file order."""
from pathlib import Path
from dataclasses import dataclass
from collections import Counter
import numpy as np
import defusedxml.ElementTree as ET

@dataclass
class Bundle:
    name: str
    paths: dict
    ids: dict
    scale: float
    unit: str
    skipped: Counter

def chain(t):
    nodes = t.findall("./nodes/node")
    p = {int(n.get("id")): tuple(float(n.get(k)) for k in "xyz") for n in nodes}
    if len(nodes)!=len(p):
        return "repeated_node_id"
    if len(p)<2:
        return "short"
    adj={i:[] for i in p}
    links=t.findall("./edges/edge")
    for edge in links:
        a,b=(int(edge.get(k)) for k in ("source","target"))
        if a not in adj or b not in adj or a==b:
            return "invalid_edge"
        adj[a].append(b)
        adj[b].append(a)
    ends=[i for i in adj if len(adj[i])==1]
    if len(ends)!=2 or any(len(v) not in (1,2) for v in adj.values()):
        return "branched_or_disconnected"
    start=min(ends,key=lambda i:(p[i],i))
    order=[start]
    seen={start}
    while order[-1] not in ends or len(order)==1:
        nxt=[i for i in adj[order[-1]] if i not in seen]
        if len(nxt)!=1:
            return "ambiguous"
        order += nxt
        seen.update(nxt)
    if len(order)!=len(p):
        return "disconnected"
    points=np.asarray([p[i] for i in order],float)
    # Collapse exact consecutive repeats for geometry. The source is never changed.
    keep=np.r_[True,np.any(np.diff(points,axis=0)!=0,axis=1)]
    if keep.sum()<2 or not np.isfinite(points).all():
        return "non_geometric"
    return points[keep],np.asarray(order)[keep]

def read_nml(path):
    path=Path(path)
    if path.stat().st_size>128*1024**2:
        raise ValueError("This tool targets small regional annotations")
    root=ET.parse(path,forbid_dtd=True).getroot()
    scale=root.find("./parameters/scale")
    if scale is None:
        raise ValueError("Expected explicit isotropic scale")
    unit=scale.get("unit","unspecified")
    dx,dy,dz=(float(scale.get(k)) for k in "xyz")
    if not (0<dx==dy==dz<np.inf):
        raise ValueError("Resample anisotropic coordinates first")
    paths,ids,skipped={},{},Counter()
    for thing in root.findall("thing"):
        key=int(thing.get("id"))
        if key in paths:
            raise ValueError("Ambiguous tree id")
        trace=chain(thing)
        if isinstance(trace,str):
            skipped[trace]+=1
            continue
        paths[key],ids[key]=trace
    return Bundle(path.name,paths,ids,dx,unit,skipped)
