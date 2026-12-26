"""Virtual supports for gaps in traced fibres. All distances are in isotropic voxels."""
import numpy as np
from scipy.spatial import cKDTree
from dataclasses import dataclass

def arc(p):
    return np.r_[0.0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]

def at(p,s,x):
    j=np.clip(np.searchsorted(s,x),1,len(p)-1)
    frac=(x-s[j-1]) / np.maximum(s[j]-s[j-1],1.e-12)
    return p[j-1]+frac[...,None]*(p[j]-p[j-1])

def sample(p,t):
    s=arc(p)
    return at(p,s,t*s[-1])

def norm(x):
    return np.sqrt(np.sum(x*x,axis=-1))

def unit(x):
    return x/np.maximum(1.e-10,norm(x))[...,None]

def away(stub,dist):
    s=arc(stub)
    return unit(at(stub,s,np.minimum(s[-1],np.array(dist,float)))-stub[0])

def endpoint_offsets(left,right,t,horizons=(12,24,48)):
    """Cubic Hermite through the gap with unit tangents on its visible sides.
    The two stub arrays point from the gap outwards.
    """
    d=right[0]-left[0]
    L=norm(d)
    u=unit(d)
    a=-away(left,horizons)
    b=away(right,horizons)
    h0=t*(1-t)**2
    h1=-t*t*(1-t)
    return L*((a-u)[:,None,:]*h0[:,None]+(b-u)[:,None,:]*h1[:,None])

@dataclass
class Supports:
    offsets: np.ndarray
    weights: np.ndarray
    names: np.ndarray
    dist: np.ndarray
    def mean(self,power=1):
        if len(self.names)==0:
            return np.zeros(self.offsets.shape[1:])
        w=self.weights**power
        return (w[:,None,None]*self.offsets).sum(axis=0)/max(1.e-12,w.sum())

class Neighbors:
    """Spatial lookup over visible reference paths, never along the unknown interior."""
    def __init__(self,paths):
        self.paths=dict(paths)
        if paths:
            points=np.concatenate(list(paths.values()))
            self.owner=np.repeat(list(paths),[len(x)for x in paths.values()])
        else:
            points,self.owner=np.empty((0,3)),np.empty(0,int)
        self.tree=cKDTree(points)

    def supports(self,left,right,t,ignore=()):
        a,b=left[0],right[0]
        L=norm(b-a)
        e=unit(b-a)
        excluded=set(ignore)
        ids=np.unique(self.owner[self.tree.query_ball_point((a+b)*.5,86.)])
        d0,d1,rows,keys=[],[],[],[]
        for k in ids:
            if k in excluded:
                continue
            p=self.paths[k]
            x=(p-a)@e
            # Traversal direction of neighbouring fibres carries no physical sign.
            if x[0]>x[-1]:
                x,p=x[::-1],p[::-1]
            if x[0]>0 or x[-1]<L:
                continue
            before=np.flatnonzero(x<=0)[-1]
            after=np.flatnonzero(x>=L)[0]
            if after<=before:
                continue
            q=p[before:after+1]
            s=x[before:after+1]
            if np.any(np.diff(s)<=0):
                continue
            # Positions where the neighbour intersects planes normal to the chord.
            y=at(q,s,t*L)
            da,db=y[0]-a,y[-1]-b
            if da@da+db@db>2*70**2:
                continue
            rows.append(y)
            d0.append(da)
            d1.append(db)
            keys.append(k)
        if not keys:
            return Supports(np.zeros((0,len(t),3)),np.empty(0),np.empty(0,int),np.zeros((0,2)))
        d0,d1,r=np.array(d0),np.array(d1),np.array(rows)
        sep2=(norm(d0)**2+norm(d1)**2)/2
        shear=norm(d1-d0)
        # Nematic alignment is (e.u)^2. A neighbour traversed backwards has the
        # same weight. Only its bending around its own chord is transferred.
        tangent=unit(np.diff(r[:,::4,:],axis=1))
        align=((tangent@e)**2).mean(axis=1)
        weight=np.exp(-.5*(sep2/32**2+(shear/(.15*L+6))**2))*align**2
        off=r-r[:,0:1]-t[:,None]*(r[:,-1:]-r[:,0:1])
        off[:,[0,-1]]=0.
        return Supports(off,weight,np.asarray(keys),np.column_stack([np.sqrt(sep2),shear]))
