"""Two deliberately selected failure/success cases for understanding bend transfer."""
from figures import *
def contrast():
    entries=[]
    for f in sorted(Path('results').glob('fibers_s[35]_*.csv')):
        with f.open()as stream:
            for r in csv.DictReader(stream):
                if r['length']=='144' and r['density']=='100':
                    e=min(float(r['line_mean']),float(r['tuned_ends_mean']))-float(r['joint_mean'])
                    entries.append((e,f.stem,int(r['tree'])))
    assert len(entries)==6982
    fig=plt.figure(figsize=(11.9,6.58))
    fig.text(.046,.922,'Borrow a bend, or borrow a mistake?',fontsize=21,weight='bold')
    fig.text(.046,.859,'Two extremes among 6,982 long gaps. Each neighbour is measured relative to its own straight chord.',fontsize=10.8,color=GREY)
    handles=[Line2D([],[],color=c,lw=w,ls=ls,label=txt)for c,w,ls,txt in [(INK,2.6,'-','Hidden trace'),
         (CORAL,2.2,'--','Tuned endpoints'),(TEAL,2.3,'-','With neighbours'),('#91a7b0',1.6,'-','Individual neighbour')]]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.036,.829),ncol=4,frameon=False,fontsize=10.5)
    for j,(v,file,tree) in enumerate([max(entries),min(entries)]):
        cube=read_nml(Path('nml')/(file+'.nml'))
        p=cube.paths[tree]
        lo,hi,a,b=cut(p,144)
        y,r=generate(a,b,Neighbors(cube.paths),{tree})
        actual=p[lo:hi+1]
        u=unit(b[0]-a[0])
        length=np.linalg.norm(b[0]-a[0])
        z=actual-a[0]
        # Use a common transverse axis for all methods. Emphasise differences.
        v=unit(np.mean(y['joint']-y['tuned_ends'],axis=0))
        n=unit(v-u*(v@u))
        h=[score(y[m],actual)[0]for m in ('line','tuned_ends','joint')]
        print(file,tree,h,len(r.weights))
        left=.079+.476*j
        fig.text(left,.707,('Largest gain' if j==0 else 'Largest loss')+
                 f'   /   Scroll {file[8]}, tree {tree}',weight='bold',fontsize=11.6)
        ax=fig.add_axes((left,.269,.396,.391))
        ax.axhline(0,color='#bdcdd0',lw=1.1)
        for k in np.argsort(r.weights):
            ax.plot(T*length,r.offsets[k]@n,color='#72929f',lw=1.25,alpha=.20+.55*r.weights[k]/r.weights.max())
        for q,c,style,lw in [(actual,INK,'-',2.65),(y['tuned_ends'],CORAL,'--',2.0),(y['joint'],TEAL,'-',2.3)]:
            d=q-a[0]
            ax.plot(d@u,d@n,color=c,lw=lw,ls=style)
        ax.scatter([0,length],[0,0],s=24,color=INK,zorder=5)
        ax.spines[['bottom','left']].set_visible(False)
        ax.tick_params(length=0,pad=5,labelsize=9)
        ax.grid(axis='y',color=PALE,lw=.65,zorder=-5)
        ax.set_axisbelow(True)
        ax.set_xticks([0,length/2,length],['Left tip','Midpoint','Right tip'])
        fig.text(left,.168,f'3D error     line  {h[0]:.2f}      ends  {h[1]:.2f}      joint  {h[2]:.2f}',fontsize=10.3)
    footer(fig,'Largest change vs the better control. Each panel projects onto the mean transverse correction. Errors and offsets in voxels.')
    save(fig,'extremes')
if __name__=='__main__':contrast()
