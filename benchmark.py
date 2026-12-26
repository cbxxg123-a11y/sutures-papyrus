"""Preregistered small-volume recovery experiment on the July skeleton release."""
import json, time, csv, argparse, sys
import numpy as np
from pathlib import Path
from curves import generate, LABELS
from span import Neighbors, norm
from mask import cut, score, cc, LENGTHS
from traces import read_nml

def confirm():
    doc=json.loads(Path('lock.json').read_bytes())
    for path,want in doc['frozen'].items():
        if cc(Path(path))!=want:
            raise ValueError(f'Implementation changed: {path}')
    if Path('skeletons.sha256').exists():
        for line in Path('skeletons.sha256').read_text().splitlines():
            want,name=line.split()
            p=Path('nml')/name
            if p.exists() and cc(p)!=want:
                raise ValueError(f'Annotation mismatch: {name}')

def rows(cube):
    lookup=Neighbors(cube.paths)
    keys=sorted(cube.paths)
    # A prespecified lower-density control. Assign groups without seeing the shapes.
    rp=np.random.default_rng(20261226).permutation(keys).tolist()
    half=[set(rp[::2]),set(rp[1::2])]
    for k in keys:
        p=cube.paths[k]
        for nominal in LENGTHS:
            cut_at=cut(p,nominal)
            if cut_at is None:
                continue
            i,j,a,b=cut_at
            for density in (100,50) if nominal==96 else (100,):
                excluded={k} if density==100 else half[int(k in half[1])]
                guess,ref=generate(a,b,lookup,excluded)
                if excluded.intersection(ref.names):
                    raise AssertionError("Masked path accessed")
                row=dict(tree=k,length=nominal,density=density,n_missing=j-i-1,
                         chord=f'{norm(b[0]-a[0]):.6f}',supports=len(ref.names),
                         weight=f'{ref.weights.sum():.6f}')
                truth=p[i:j+1]
                for name in LABELS:
                    curve=guess[name]
                    if not np.array_equal(curve[[0,-1]],truth[[0,-1]]):
                        raise AssertionError("Endpoint mismatch")
                    vals=score(curve,truth)
                    if not np.all(np.isfinite(vals)):
                        raise ArithmeticError("Nonfinite reconstruction")
                    for key,v in zip(('mean','max','rmse'),vals):
                        row[name+'_'+key]=f'{v:.7f}'
                yield row

def evaluate(p,d):
    data=read_nml(p)
    result=d/(p.stem+'.csv')
    done=result.with_suffix('.json')
    if done.exists():
        meta=json.loads(done.read_bytes())
        if cc(p)!=meta['source'] or cc(result)!=meta['csv'] or cc(Path('lock.json'))!=meta['lock']:
            raise ValueError('Cannot resume after changes')
        return
    tick=time.perf_counter()
    with result.open('w',newline='',encoding='utf8')as f:
        idx=0
        for row in rows(data):
            if idx==0:
                writer=csv.DictWriter(f,fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            idx+=1
        if idx==0:
            raise ValueError('No valid masks')
    print(p.stem,idx,round(time.perf_counter()-tick,1),flush=True)
    meta=dict(name=p.name,source=cc(p),csv=cc(result),lock=cc(Path('lock.json')),
              scale=data.scale,unit=data.unit,paths=len(data.paths),skipped=dict(data.skipped),rows=idx)
    done.write_text(json.dumps(meta,sort_keys=True,indent=2)+'\n')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('group',choices=['s1a','s3','s5'])
    ap.add_argument('--out',type=Path,default=Path('results'))
    args=ap.parse_args()
    confirm()
    d=args.out
    d.mkdir(exist_ok=True,parents=True)
    files=sorted(Path('nml').glob('fibers_'+args.group+'_*.nml'))
    if len(files)!={'s1a':8,'s3':8,'s5':15}[args.group]:
        raise ValueError("Run fetch.py for this scroll first")
    for p in files:
        evaluate(p,d)
if __name__=='__main__':main()
