"""Create an isolated review overlay for two manually selected NML endpoints."""
from pathlib import Path
import argparse,csv,json
import numpy as np
import defusedxml.ElementTree as safe
from xml.etree import ElementTree as xml
from traces import read_nml
from span import Neighbors,norm
from curves import generate,T
from mask import cut,cc

def pick(cube,node):
    matches=[]
    for k,ids in cube.ids.items():
        if ids[0]==node:
            matches.append((k,cube.paths[k]))
        if ids[-1]==node:
            matches.append((k,cube.paths[k][::-1]))
    if len(matches)!=1:
        raise ValueError("Choose one unique, retained endpoint node of a simple path")
    return matches[0]

def sub(parent,tag,**a):
    return xml.SubElement(parent,tag,{k:str(v)for k,v in a.items()})

def overlay(source,curves):
    src=safe.parse(source,forbid_dtd=True).getroot()
    tx=max([int(t.get("id"))for t in src.findall('thing')]+[0])+1
    nx=max([int(t.get("id"))for t in src.findall('thing/nodes/node')]+[0])+1
    a=src.find('parameters/experiment')
    if a is None or not a.get('name'):
        raise ValueError("Missing NML experiment name")
    scale=src.find('parameters/scale')
    root=xml.Element("things")
    params=sub(root,"parameters")
    sub(params,"experiment",name=a.get('name'))
    sub(params,"scale",**{k:v for k,v in scale.attrib.items() if k in ('x','y','z','unit')})
    colors={'joint':(.08,.83,.73),'tuned_ends':(1.,.38,.12),'line':(.58,.58,.67)}
    for label in colors:
        if label not in curves:continue
        color={'color.'+c:v for c,v in zip('rgba',(*colors[label],1.))}
        tree=sub(root,"thing",id=tx,name="PROPOSAL ONLY - "+label,isVisible="true",**color)
        nodes,edges=sub(tree,"nodes"),sub(tree,"edges")
        last=None
        for xyz in np.rint(curves[label]).astype(np.int64):
            key=tuple(xyz)
            if min(key)<0:raise ValueError("Proposal outside nonnegative coordinates")
            if key==last:continue
            if nx>=2**31 or tx>=2**31:raise ValueError("Node or tree id exceeds limit")
            sub(nodes,"node",id=nx,x=key[0],y=key[1],z=key[2],radius="1.0",time="0",
                rotX="0.0",rotY="0.0",rotZ="0.0",inVp="0",inMag="1",bitDepth=8,interpolation="false")
            if last is not None:
                sub(edges,"edge",source=nx-1,target=nx)
            nx+=1
            last=key
        if len(nodes)<2:raise ValueError("Too few separate rounded points")
        tx+=1
    sub(root,"branchpoints")
    sub(root,"comments")
    sub(root,"groups")
    xml.indent(root)
    return xml.tostring(root,encoding="utf-8",xml_declaration=True)+b'\n'

def run(src,out,endpoints=None,example=None,gap=96,controls=False):
    if (endpoints is None)==(example is None):
        raise ValueError("Pick one real pair or one reproducible mask")
    data=read_nml(src)
    if endpoints is not None:
        k,a=pick(data,endpoints[0])
        l,b=pick(data,endpoints[1])
        if k==l:
            raise ValueError("Refusing to connect a path to itself")
        mode='manually selected pair'
    else:
        k=l=example
        c=cut(data.paths[k],gap)
        if c is None:raise ValueError("No mask possible here")
        i,j,a,b=c
        endpoints=[int(data.ids[k][i]),int(data.ids[k][j])]
        mode='demonstration mask, not a naturally missing span'
    others={j:p for j,p in data.paths.items() if j not in (k,l)}
    curves,sup=generate(a,b,Neighbors(others))
    selected={name:curves[name]for name in ('line','tuned_ends','joint') if controls or name=='joint'}
    raw=overlay(src,selected)
    dist=float(norm(a[0]-b[0]))
    warnings=['Review visually against the source volume, including adjacent sheets. Do not merge blindly.']
    if sup.weights.sum()<.8:warnings.append('Little support. The path tends toward the endpoint-only estimate.')
    if not 35<=dist<=160:warnings.append('Endpoint distance outside the usual test regime.')
    if np.any((np.diff(curves["joint"],axis=0)@(b[0]-a[0]))<=0):
        warnings.append('Non-monotone chord projection. Inspect reversals and loops.')
    report=dict(mode=mode,source_sha256=cc(Path(src)),endpoints=list(map(int,endpoints)),chord=dist,
                excluded_trees=[int(q)for q in sorted({k,l})],support_count=len(sup.names),
                support_weight=float(sup.weights.sum()),alerts=warnings,scale=data.scale,unit=data.unit,
                overlay='Rounded voxel coordinates. CSV has floating-point coordinates.')
    out=Path(out)
    out.mkdir(parents=True,exist_ok=False)
    (out/'review.nml').write_bytes(raw)
    with (out/'curves.csv').open('x',encoding='utf8',newline='')as f:
        w=csv.writer(f)
        w.writerow(['method','u','x','y','z'])
        for method,p in selected.items():
            w.writerows((method,u,*pt)for pt,u in zip(p,T))
    (out/'context.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    return report

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source",type=Path)
    ap.add_argument("out",type=Path,help="A new directory")
    mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--nodes",nargs=2,type=int,help="Two endpoint node IDs on different simple paths")
    mode.add_argument("--example",type=int,help="Mask the middle of the specified tree")
    ap.add_argument("--gap",type=int,choices=[48,96,144],default=96)
    ap.add_argument("--controls",action='store_true',help="Include line and tuned endpoint baselines")
    a=ap.parse_args()
    print(json.dumps(run(a.source,a.out,a.nodes,a.example,a.gap,a.controls),indent=2))
