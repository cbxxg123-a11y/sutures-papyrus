"""Compute the frozen comparisons. No per-probe or per-gap independence assumptions."""
from benchmark import confirm,cc,LABELS
from pathlib import Path
import numpy as np
import argparse,json,csv

def ratio(a,b):
    return 100*(1-b/a)

def process(d):
    summary=[];drops=[]
    for file in sorted(d.glob('fibers_*.json')):
        meta=json.loads(file.read_text())
        fp=file.with_suffix('.csv')
        if cc(fp)!=meta['csv'] or cc(Path('lock.json'))!=meta['lock']:
            raise ValueError("Frozen results modified")
        data=np.genfromtxt(fp,delimiter=',',names=True,dtype=float)
        group=fp.stem.split('_')[1]
        drops.append([group,meta['name'],meta['paths'],sum(meta['skipped'].values()),meta['scale'],meta['unit']])
        for gap,density in [(48,100),(96,100),(144,100),(96,50)]:
            x=data[(data['length']==gap)&(data['density']==density)]
            if not (0<len(x)==len(np.unique(x['tree']))):
                raise ArithmeticError('Empty stratum or repeated gap')
            row=dict(scroll=group,cube=fp.stem,gap=gap,density=density,n=len(x),unsupported=int(sum(x['supports']==0)))
            for method in LABELS:
                row[method]=x[method+'_mean'].mean()
            for method in ('tuned_ends','joint'):
                row[method+'_p95max']=np.percentile(x[method+'_max'],95)
                row[method+'_gt12']=int(sum(x[method+'_max']>12))
            row['joint_wins']=int(sum(x['joint_mean']<x['tuned_ends_mean']))
            row['joint_ties']=int(sum(x['joint_mean']==x['tuned_ends_mean']))
            row['gain_pct']=ratio(row['tuned_ends'],row['joint'])
            summary.append(row)
    return summary,drops

def dump(path,rows):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k:(f'{v:.7f}' if isinstance(v,(float,np.floating)) else v) for k,v in r.items()})

def main(d,out):
    confirm()
    rows,drops=process(d)
    if not rows:raise ValueError("No result files")
    out.mkdir(exist_ok=True,parents=True)
    dump(out/'cubes.csv',rows)
    with (out/'counts.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['scroll','file','paths','skipped','scale','unit']);w.writerows(drops)
    final=[]
    for group in ('s1a','s3','s5'):
        for gap,density in [(96,100),(48,100),(144,100),(96,50)]:
            z=[r for r in rows if (r['scroll'],r['gap'],r['density'])==(group,gap,density)]
            if not z:continue
            if len(z)!={'s1a':8,'s3':8,'s5':15}[group]:raise ValueError('Incomplete set')
            row=dict(scroll=group,gap=gap,density=density,cubes=len(z),better=sum(int(r['gain_pct']>0) for r in z))
            for k in ('n','unsupported','joint_wins','joint_ties','tuned_ends_gt12','joint_gt12'):
                row[k]=sum(r[k] for r in z)
            for k in LABELS+('tuned_ends_p95max','joint_p95max'):
                row[k]=np.mean([r[k] for r in z])
            row['gain_pct']=ratio(row['tuned_ends'],row['joint'])
            final.append(row)
            print(group,gap,density,row['n'],str(row['better'])+'/'+str(len(z)),
                  *(f'{row[k]:.3f}' for k in ('line','tuned_ends','joint','gain_pct')),
                  row['tuned_ends_gt12'],row['joint_gt12'])
    dump(out/'scrolls.csv',final)
    verdict=[]
    for gap,density in [(96,100),(48,100),(144,100),(96,50)]:
        z=[r for r in final if r['scroll'] in ('s3','s5') and (r['gap'],r['density'])==(gap,density)]
        if len(z)!=2:continue
        row=dict(gap=gap,density=density)
        for k in ('n','better','cubes','joint_wins','joint_ties','unsupported','tuned_ends_gt12','joint_gt12'):
            row[k]=sum(r[k] for r in z)
        for k in LABELS+('tuned_ends_p95max','joint_p95max'):
            row[k]=np.mean([r[k] for r in z])
        row['gain_pct']=ratio(row['tuned_ends'],row['joint'])
        if (gap,density)==(96,100):
            row['criterion']=str(bool(row['gain_pct']>=5 and all(r['gain_pct']>0 for r in z)))
            print('Primary outcome',row['criterion'],round(row['gain_pct'],4))
        else:
            row['criterion']='secondary'
        verdict.append(row)
    if verdict:dump(out/'unseen.csv',verdict)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=Path("results"))
    ap.add_argument('--out',type=Path,default=Path("tables"))
    args=ap.parse_args()
    main(args.input,args.out)
