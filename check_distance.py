"""Secondary checks after unblinding. No changes to candidate, masks or thresholds."""
from pathlib import Path
import numpy as np
from benchmark import confirm
from curves import generate
from span import Neighbors
from traces import read_nml
from mask import cut
from report import dump
import csv

def probes(poly,n=65):
    # Independent equal-arclength implementation. Remove repeated rounded points.
    poly=poly[np.r_[True,np.any(np.diff(poly,axis=0)!=0,axis=1)]]
    s=np.r_[0,np.cumsum(np.sqrt(np.sum(np.diff(poly,axis=0)**2,axis=1)))]
    v=np.linspace(0,s[-1],n)
    return np.column_stack([np.interp(v,s,p) for p in poly.T])

def point_path(a,b):
    # Orthogonal distances to the closest finite segment, including corners.
    u=a[:,None]-b[None,:-1]
    v=np.diff(b,axis=0)
    alpha=np.einsum('abc,bc->ab',u,v)/np.maximum(1.e-15,np.einsum('bc,bc->b',v,v))
    residual=u-np.clip(alpha,0.,1.)[:,:,None]*v
    return np.sqrt(np.einsum('abc,abc->ab',residual,residual).min(axis=1))

def secondary(path,folder):
    bundle=read_nml(path)
    lookup=Neighbors(bundle.paths)
    rows=[]
    with (folder/(path.stem+'.csv')).open()as f:
        records=[r for r in csv.DictReader(f)if r['length']=='96' and r['density']=='100']
    maxerr=0.
    for record in records:
        k=int(record['tree'])
        p=bundle.paths[k]
        i,j,left,right=cut(p,96)
        truth=p[i:j+1]
        ref=probes(truth)
        out,sup=generate(left,right,lookup,(k,))
        row=[]
        for key in ('tuned_ends','joint'):
            trace=out[key]
            q=probes(trace)
            e=np.sqrt(np.sum((q[2:-2:2]-ref[2:-2:2])**2,axis=1)).mean()
            err=abs(e-float(record[key+'_mean']))
            if err>1.e-6:raise ArithmeticError((key,k,e))
            maxerr=max(maxerr,err)
            rounded=np.rint(trace)
            emp=(point_path(probes(rounded)[1:-1],truth).mean()+point_path(ref[1:-1],rounded).mean())/2.
            round_arc=np.linalg.norm(probes(rounded)[1:-1]-ref[1:-1],axis=1).mean()
            row.extend([emp,round_arc])
        rows.append(row)
    a=np.array(rows)
    return dict(scroll=path.stem.split('_')[1],cube=path.stem,n=len(a),max_diff=maxerr,
                ends_closest=a[:,0].mean(),joint_closest=a[:,2].mean(),
                ends_rounded=a[:,1].mean(),joint_rounded=a[:,3].mean())

def main():
    confirm()
    rows=[]
    for group in ('s3','s5'):
        for f in sorted(Path('nml').glob('fibers_'+group+'_*')):
            rows.append(secondary(f,Path('results')))
            print(f.stem,rows[-1]['n'],flush=True)
    dump(Path('tables')/'secondary.csv',rows)
    for key in ('closest','rounded'):
        group_means=np.array([[np.mean([r[method+'_'+key]for r in rows if r['scroll']==group])
            for method in ('ends','joint')]for group in ('s3','s5')])
        print(key,group_means,group_means.mean(axis=0),100*(1-group_means[:,1].mean()/group_means[:,0].mean()))
    print("Maximum independent arithmetic difference",max(r['max_diff']for r in rows))

if __name__=='__main__':main()
