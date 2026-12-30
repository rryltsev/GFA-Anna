"""Observed points and the highest scoring 20 percent of each ternary diagram."""
from dataio import *
from area import mass,eps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
out=P(sys.argv[1]);cfg=js(out/'config.json');d=read(out/'labels.csv')
a=read(out/'area.csv')
ks=['H','Z22_CNN','M11_NN','PHS_Gallego_gate']
a=a[(a['mode']=='area')&(a.cells==40000)&(a.q==.2)&(a.threshold==5)&a.model_id.isin(ks)&(a.good>0)]
groups=[(s,g) for s,g in a.groupby('series')if set(g.model_id)==set(ks)][:2]
if not groups:sys.exit(0)
xy=np.array([[0,0],[1,0],[.5,np.sqrt(3)/2]])
navy='#183954';tone='#007D78'
fig,axes=plt.subplots(len(groups),len(ks),squeeze=False,figsize=(11,3.15*len(groups)+.7),dpi=210)
for row,(sid,g) in zip(axes,groups):
    s=g.system.iat[0];d0=d[d.series_id==sid]
    m=d0[XYZ].values@xy
    with np.load(out/'maps'/f'{s}_200.npz')as data:
        x,y=(data['fractions']@xy).T
        for ax,k,lab in zip(row,ks,['H','Zhang · CNN','He · NN','PHS · 0,9–1,0']):
            z=g[g.model_id==k].iloc[0]
            w=mass(data[k],z.cut,z.boundary_weight,eps(k,cfg))
            assert abs(w.mean()-.2)<1.e-8
            ax.fill(*xy.T,color='#eff3f7',zorder=0)
            sel=w>0
            ax.scatter(x[sel],y[sel],s=1,lw=0,c=tone,alpha=w[sel],zorder=1)
            ax.plot(*np.vstack([xy,xy[0]]).T,lw=.85,c='#567083')
            for p,l,delta in zip(xy,s.split('-'),[(-.03,-.055),(.03,-.055),(0,.055)]):
                ax.text(*(p+delta),l,fontsize=11.7,ha='center',va='center',c=navy)
            for flag,shape,clr,sz,edge in [(False,'o','#ffffff',18,navy),(True,'D','#ec812d',31,'#653c18')]:
                b=m[(d0.low>=5).values==flag]
                ax.scatter(*b.T,marker=shape,c=clr,s=sz,edgecolors=edge,lw=.82,zorder=5)
            ax.text(.5,1.047,lab,fontsize=13.3,ha='center',color=navy,weight='bold')
            ax.text(.5,-.115,f'{z.R*z.good:g} из {z.good:d} при D ≥ 5 мм'.replace('.',','),ha='center',color=navy,fontsize=11.7)
            ax.axis('off');ax.set(xlim=(-.12,1.12),ylim=(-.15,1.11),aspect='equal')
handles=[Line2D([],[],marker=k,ms=7.6,mfc=c,mec=e,ls='',label=l) for k,c,e,l in [('s',tone,tone,'Верхние 20 % площади'),('D','#ec812d','#653c18','D ≥ 5 мм'),('o','white',navy,'D < 5 мм')]]
fig.legend(handles=handles,ncol=3,loc='lower center',frameon=False,fontsize=12,labelcolor=navy)
fig.subplots_adjust(top=.985,bottom=.62/(3.15*len(groups)+.7),wspace=.06,hspace=.17,left=.01,right=.99)
fig.savefig(out/'localization.png',facecolor='white',bbox_inches='tight',pad_inches=.05)
plt.close(fig)
