"""Distance-adaptive priors in voxel coordinates calibrated only on Scroll 1."""
import numpy as np
from span import Neighbors, endpoint_offsets, norm
T=np.linspace(0.,1.,33)
LABELS=('line','hermite12','tuned_ends','near_only','joint')
def adaptive(line,H,B,nw):
    """Line (n,t,xyz), Hermite offsets (n,3,t,xyz), support offsets (n,t,xyz)."""
    d=norm(line[:,-1]-line[:,0])
    # Fit approximate slopes on 48, 96, 144 voxel gaps. Apply to measured
    # endpoint separation at inference. Ground-truth arc length is unavailable.
    def mix(a,b,c):
        return np.interp(d,[48.,96.,144.],[a,b,c])[:,None,None]
    ends=H[:,0]*mix(.67,.75,.52)-H[:,1]*mix(0,.24,.31)+H[:,2]*mix(-.08,-.11,.12)
    pure=B*mix(.65,.84,.91)
    combo=(H[:,0]*mix(.60,.56,.30)-H[:,1]*mix(.02,.21,.14)-H[:,2]*mix(.15,.20,.19)
           +B*mix(.37,.69,.87))
    trust=np.minimum(1.,nw/.8)[:,None,None]
    joint=trust*combo+(1.-trust)*ends
    return np.stack([line,line+H[:,0],line+ends,line+pure,line+joint],axis=1)

def generate(left,right,lookup,ignore=()):
    left,right=np.asarray(left,float),np.asarray(right,float)
    for side in (left,right):
        if side.ndim!=2 or side.shape[1]!=3 or len(side)<2 or not np.isfinite(side).all():
            raise ValueError("Expected two finite XYZ stubs, directed away from the gap")
    d=right[0]-left[0]
    if norm(d)<1.:
        raise ValueError("Degenerate gap")
    line=left[0]+T[:,None]*d
    H=endpoint_offsets(left,right,T)
    ref=lookup.supports(left,right,T,ignore)
    mean=ref.mean(2.)
    curves=adaptive(line[None],H[None],mean[None],np.array([ref.weights.sum()]))[0]
    curves[:,0]=left[0]
    curves[:,-1]=right[0]
    return dict(zip(LABELS,curves)),ref
