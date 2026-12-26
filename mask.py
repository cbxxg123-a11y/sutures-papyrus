"""Controlled missing-span experiment. Keep the whole cut trace out of the reference set."""
import hashlib
import numpy as np
from span import arc, sample, norm
T = np.linspace(0.,1.,33)
LENGTHS = (48,96,144)

def cut(p,gap):
    s=arc(p)
    if s[-1]<gap+72 or len(s)<8:
        return None
    # Centre a gap in arc length, then snap its two endpoints to annotation nodes.
    i,j=(np.argmin(abs(s-x)) for x in [(s[-1]-gap)/2,(s[-1]+gap)/2])
    if i<2 or j+2>=len(p) or j-i<3 or norm(p[j]-p[i])<1.0:
        return None
    return i,j,p[i::-1],p[j:]

def score(path,true_path):
    distances=norm(sample(path,T)-sample(true_path,T))
    return [distances[1:-1].mean(),distances.max(),np.sqrt(np.mean(distances[1:-1]**2))]

def cc(x):
    return hashlib.sha256(x.read_bytes()).hexdigest()
