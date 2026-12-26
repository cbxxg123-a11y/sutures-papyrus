"""Ensure a physically split annotation yields the same curve through the public CLI."""
import tempfile,sys,csv
from pathlib import Path
import xml.etree.ElementTree as xml
import numpy as np
import defusedxml.ElementTree as safe
from propose import run,sub
from mask import cut,cc
from traces import read_nml

def split(src,dest,k):
    cube=read_nml(src)
    c=cut(cube.paths[k],96)
    if c is None:raise ValueError("No central mask for this tree")
    i,j,a,b=c
    ids=cube.ids[k]
    root=safe.parse(src,forbid_dtd=True).getroot()
    for x in list(root):
        if x.tag not in ('parameters','thing'):
            root.remove(x)
    old=max(int(x.get('id'))for x in root.findall('thing'))+1
    tree=next(x for x in root.findall('thing')if int(x.get('id'))==k)
    root.remove(tree)
    for key,nodes,p in [(k,ids[i::-1],a),(old,ids[j:],b)]:
        thing=sub(root,'thing',id=key,name='split')
        nn=sub(thing,'nodes')
        ee=sub(thing,'edges')
        for node,pt in zip(nodes,p):
            sub(nn,'node',id=node,**dict(zip('xyz',pt)))
        for v,w in zip(nodes[:-1],nodes[1:]):
            sub(ee,'edge',source=v,target=w)
    xml.ElementTree(root).write(dest,encoding='utf-8',xml_declaration=True)
    return int(ids[i]),int(ids[j])

def main(paths):
    count=0
    for path in paths:
        src=Path(path)
        before=cc(src)
        cube=read_nml(src)
        k=next(k for k in sorted(cube.paths) if cut(cube.paths[k],96) is not None)
        with tempfile.TemporaryDirectory() as folder:
            temp=Path(folder)
            hidden=temp/'split.nml'
            endpoints=split(src,hidden,k)
            hidden_sig=cc(hidden)
            masks,real=temp/'masked',temp/'split'
            one=run(src,masks,example=k,controls=True)
            two=run(hidden,real,endpoints=endpoints,controls=True)
            if one['support_count']!=two['support_count']:raise AssertionError('Reference paths differ')
            np.testing.assert_equal(cc(real/'curves.csv'),cc(masks/'curves.csv'))
            overlay=read_nml(real/'review.nml')
            if len(overlay.paths)!=3:raise AssertionError('Overlay tree count')
            with (real/'curves.csv').open()as f:
                rows=list(csv.DictReader(f))
            for p,label in zip(overlay.paths.values(),('joint','tuned_ends','line')):
                q=np.array([[float(r[s])for s in 'xyz']for r in rows if r['method']==label])
                z=np.rint(q)
                z=z[np.r_[True,np.any(np.diff(z,axis=0)!=0,axis=1)]]
                if not np.array_equal(p,z):np.testing.assert_array_equal(p,z[::-1])
            if cc(src)!=before or cc(hidden)!=hidden_sig:raise AssertionError('Unexpected input modification')
            print(src.stem,k,*endpoints,two['support_count'],flush=True)
            count+=1
    print('Matched overlay roundtrips',count)

if __name__=='__main__':
    main(sys.argv[1:] or [sorted(Path('nml').glob('fibers_'+s+'_*'))[0] for s in ['s1a','s3','s5']])
