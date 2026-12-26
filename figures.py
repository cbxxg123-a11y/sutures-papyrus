"""Plot numerical geometry and exact held-out statistics. No CT slices are required."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from curves import generate,T
from span import Neighbors,unit
from traces import read_nml
from mask import cut,score
INK='#172d35'; TEAL='#017b75'; CORAL='#bc4427'; PALE='#d8e2e4'; GREY='#51666e'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,
                     'axes.spines.top':False,'axes.edgecolor':PALE,'axes.labelcolor':GREY,
                     'text.color':INK,'xtick.color':GREY,'ytick.color':GREY,'axes.titleweight':'bold',
                     'svg.hashsalt':'sutures'})
dest=Path('figures')

def footer(fig,txt):
    fig.text(.05,.046,txt,color=GREY,fontsize=9)
    fig.text(.05,.019,'Data adapted from Vesuvius Challenge · WEBKNOSSOS fiber skeletons, July 2025 · CC BY-NC 4.0',color=GREY,fontsize=8.6)

def save(fig,name):
    dest.mkdir(exist_ok=True)
    fig.savefig(dest/(name+'.png'),dpi=158,metadata={'Software':'Matplotlib'})
    plt.close(fig)

def summary():
    with open('tables/cubes.csv') as f:
        r=[q for q in csv.DictReader(f) if q['scroll']!='s1a' and q['gap']=='96' and q['density']=='100']
    assert len(r)==23
    with open('tables/unseen.csv') as f:
        main=next(q for q in csv.DictReader(f) if q['gap']=='96' and q['density']=='100')
    vals=np.array([float(x['gain_pct']) for x in r])
    idx=np.arange(len(r))
    fig=plt.figure(figsize=(11,5.45))
    fig.text(.05,.922,'Does a neighbouring fibre help fill a gap?',fontsize=21,weight='bold')
    fig.text(.05,.856,f"{int(main['n']):,} masked spans  /  96-voxel target length  /  endpoints and all other traces visible",color=GREY,fontsize=11)
    fig.text(.05,.761,'Drop in mean error relative to tuned endpoints',weight='bold',fontsize=11.5)
    ax=fig.add_axes((.081,.222,.618,.49))
    ax.bar(idx,vals,width=.74,color=[TEAL if d>0 else CORAL for d in vals],zorder=3)
    ax.axhline(0,color=INK,lw=.8)
    ax.axvline(7.5,color=PALE,lw=1.3,ls='--')
    ax.set_ylim(-4,17)
    ax.set_xlim(-.8,len(idx)-.25)
    ax.set_xticks(idx,[str(i+1)for i in range(8)]+[str(i+1)for i in range(15)],fontsize=8.7)
    ax.set_yticks([0,5,10,15],['0%','5%','10%','15%'])
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='y',color=PALE,alpha=.75,lw=.85)
    ax.spines[['bottom','left']].set_visible(False)
    for x in [.185,.50]:
        fig.text(x,.134,'Scroll 3'if x<.3 else 'Scroll 5',ha='center',weight='bold',fontsize=10.5)
    for x in (8,10):
        ax.text(x,vals[x]-.36,f'{vals[x]:.1f}',ha='center',va='top',fontsize=7.7,color=CORAL)
    fig.add_artist(Line2D([.73,.73],[.14,.76],color=PALE,lw=1.2,transform=fig.transFigure))
    for y,big,small in [(.66,f"{float(main['gain_pct']):.1f}%",'less mean error'),(.468,
                                      f"{main['better']} of 23",'cubes improved'),
                  (.273,f"{float(main['tuned_ends']):.2f} → {float(main['joint']):.2f}",'voxels per probe')]:
        fig.text(.76,y,big,weight='bold',fontsize=20.4)
        fig.text(.76,y-.054,small,fontsize=10.4,color=GREY)
    footer(fig,'Each bar is one cube, ordered by file name within scroll. Summary gives each scroll equal weight, then each cube within it.')
    save(fig,'regions')

def cases():
    records=[]
    for f in sorted(Path('results').glob('fibers_s[35]_*.csv')):
        with f.open()as stream:
            for r in csv.DictReader(stream):
                if r['length']=='96' and r['density']=='100':
                    records.append((float(r['tuned_ends_mean'])-float(r['joint_mean']),f.stem,int(r['tree'])))
    records.sort()
    assert len(records)==7570
    fig=plt.figure(figsize=(12.,7.35))
    fig.text(.045,.933,'What changes when the local fibres disagree?',fontsize=21,weight='bold')
    fig.text(.045,.883,'Three real traces at fixed percentiles of the per-gap improvement. Both views use the same scale within each row.',fontsize=11,color=GREY)
    handles=[Line2D([],[],color=c,lw=w,ls=ls,label=txt)for c,w,ls,txt in [(INK,2.3,'-','Hidden trace'),
         (CORAL,2.,'--','Tuned endpoints'),(TEAL,2.2,'-','With neighbours')]]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.035,.864),ncol=3,frameon=False,fontsize=10.5,handlelength=2.7)
    fig.text(.354,.782,'Principal bend',ha='center',weight='bold')
    fig.text(.773,.782,'Orthogonal bend',ha='center',weight='bold')
    names=[]
    for j,pct in enumerate([90,50,10]):
        k=round(pct*.01*(len(records)-1))
        delta,name,tree=records[k]
        cube=read_nml(Path('nml')/(name+'.nml'))
        path=cube.paths[tree]
        lo,hi,a,b=cut(path,96)
        pred,ref=generate(a,b,Neighbors(cube.paths),{tree})
        mid=path[lo:hi+1]
        u=unit(b[0]-a[0])
        r=mid-a[0]
        v=np.linalg.svd(r-(r@u)[:,None]*u,full_matrices=False)[2][0]
        if v[np.argmax(abs(v))]<0:v=-v
        z=np.cross(u,v)
        C=[mid,pred['tuned_ends'],pred['joint']]
        H=max(3.,np.ceil(max(abs((q-a[0])@d).max() for q in C for d in (v,z))))
        before,after=[score(q,mid)[0]for q in C[1:]]
        assert abs((before-after)-delta)<2.e-7
        base=.585-.213*j
        names.append(dict(percentile=pct,file=name,tree=tree,endpointA=int(cube.ids[tree][lo]),
                          endpointB=int(cube.ids[tree][hi]),support=len(ref.names),before=before,after=after))
        fig.text(.045,base+.119,f'P{pct}',weight='bold',fontsize=13)
        fig.text(.045,base+.078,f'Scroll {name[8]} · #{tree}',fontsize=9,color=GREY)
        fig.text(.045,base+.024,f'{before:.2f} → {after:.2f}',weight='bold',fontsize=11.2,color=TEAL if after<before else CORAL)
        for col,d in enumerate((v,z)):
            ax=fig.add_axes([.182+.42*col,base,.347,.159])
            ax.axhline(0,color=PALE,lw=.9)
            for q,c,ls,w in zip(C,[INK,CORAL,TEAL],['-','--','-'],[2.55,1.9,1.95]):
                r=q-a[0]
                ax.plot(r@u,r@d,color=c,lw=w,ls=ls)
            ax.scatter([0,(b[0]-a[0])@u],[0.,0.],s=21,color=INK,zorder=5)
            ax.set_ylim(-1.1*H,1.1*H)
            ax.set_yticks([-H,0,H])
            ax.tick_params(length=0,pad=3,labelsize=8.6)
            ax.set_xticks([])
            ax.spines[['bottom','left']].set_visible(False)
    fig.text(.54,.111,'Position along the endpoint chord',ha='center',color=GREY,fontsize=10)
    footer(fig,'Coordinates and errors in voxels. Vertical displacements are enlarged. Left labels give the mean 3D error before and after.')
    dest.mkdir(exist_ok=True)
    with (dest/'examples.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(names[0]));w.writeheader();w.writerows(names)
    save(fig,'cases')
if __name__=='__main__':summary();cases()
