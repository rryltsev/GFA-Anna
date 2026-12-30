"""Series-averaged concordance and error for each system."""
from dataio import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
out=P(sys.argv[1])
u=read(out/'by_system.csv').query("variant=='strict'")
keys=['H','D05_Ward','M10_RF','Z22_CNN']
s=sorted(read(out/'labels.csv').system.unique())
colors=['#143852','#C04C21','#007F7C','#705790']
titles=['H','Ward','M10 · RF','Zhang · CNN']
h=max(3.2,.52*len(s)+1.55)
fig,ax=plt.subplots(1,2,figsize=(11.8,h),dpi=190,sharey=True)
for a,metric,lab in zip(ax,['C','mae'],['Доля верных пар, %','Средняя абсолютная ошибка, мм']):
    for i in range(0,len(s),2):a.axhspan(i-.5,i+.5,color='#eef4f6',zorder=0)
    for j,(k,shape,c) in enumerate(zip(keys,['o','D','s','^'],colors)):
        v=u[u.model_id==k].set_index('system').reindex(s)[metric].values
        a.scatter(v*(100 if metric=='C'else 1),np.arange(len(s))+(j-1.5)*.185,
            color=c,s=40,marker=shape,edgecolor='white',lw=.5,zorder=3)
    a.set_yticks(np.arange(len(s)),[k.replace('-','–') for k in s])
    a.set_ylim(len(s)-.48,-.52)
    a.set_title(lab,fontsize=14,fontweight='bold',color=colors[0],loc='left',pad=11)
    a.grid(axis='x',lw=.55,c='#bbcbd3',zorder=1)
    a.spines[:].set_visible(False)
    a.tick_params(length=0,labelsize=12,colors=colors[0],pad=6)
    if metric=='C':
        a.axvline(50,lw=1.25,ls='--',color='#617985')
        a.set_xticks([0,25,50,75,100]);a.set_xlim(-2,102)
    else:a.set_xlim(left=-.025*a.get_xlim()[1])
handles=[Line2D([],[],marker=k,ms=8,color=c,ls='',label=l)for k,c,l in zip('oDs^',colors,titles)]
fig.legend(handles=handles,ncol=4,loc='lower center',frameon=False,fontsize=12,labelcolor=colors[0],handletextpad=.23)
fig.subplots_adjust(left=.132,right=.974,top=1-.49/h,bottom=.86/h,wspace=.13)
fig.savefig(out/'systems.png',facecolor='white',bbox_inches='tight',pad_inches=.085)
plt.close(fig)


plt.close(fig)
d=read(out/'labels.csv').set_index('obs_id')
p=read(out/'predictions.csv').query("variant=='strict'").pivot(index='obs_id',columns='model_id',values='pred_mm').reindex(d.index)
fig,axes=plt.subplots(1,3,figsize=(11,3.65),dpi=210,sharey=True)
mx=np.ceil(max(d.low.max(),p[['D05_Ward','H','M10_RF']].max().max())+.2)
for ax,k,col,label in zip(axes,['D05_Ward','H','M10_RF'],['#C04C21','#143852','#007F7C'],['Ward','H','M10 · RF']):
    ax.plot([0,mx],[0,mx],ls='--',color='#899bab',lw=1.1)
    ax.axvline(5,lw=.9,c='#c6d3d9');ax.axhline(5,lw=.9,c='#c6d3d9')
    for mask,marker in [(d.low<5,'o'),(d.low>=5,'D')]:
        ax.scatter(d.low[mask],p.loc[mask,k],marker=marker,alpha=.68,c=col,s=33,edgecolor='white',lw=.43)
    ax.set_title(label,color=col,loc='left',weight='bold',fontsize=14)
    ax.set(xlim=(-.15,mx),ylim=(-.15,mx),xlabel='Измерено, мм')
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=11,colors='#163451')
axes[0].set_ylabel('Прогноз, мм',fontsize=11)
fig.tight_layout()
fig.savefig(out/'diameters.png',facecolor='white',bbox_inches='tight',pad_inches=.05)
plt.close(fig)
"""Observed points and the highest scoring 20 percent of each ternary diagram."""
from dataio import *
from area import mass,eps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
out=P(sys.argv[1]);cfg=js(out/'config.json');d=read(out/'labels.csv')
a=read(out/'area.csv')
ks=['H','D05_Ward','D05_GFA','M10_RF']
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
        for ax,k,lab in zip(row,ks,['H','Ward · Dmax','Ward · P(BMG)','M10 · RF']):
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
            ax.text(.5,-.115,f'Охват {z.R*100:.1f} %'.replace('.',','),ha='center',color=navy,fontsize=11.7)
            ax.axis('off');ax.set(xlim=(-.12,1.12),ylim=(-.15,1.11),aspect='equal')
handles=[Line2D([],[],marker=k,ms=7.6,mfc=c,mec=e,ls='',label=l) for k,c,e,l in [('s',tone,tone,'Верхние 20 % площади'),('D','#ec812d','#653c18','D ≥ 5 мм'),('o','white',navy,'D < 5 мм')]]
fig.legend(handles=handles,ncol=3,loc='lower center',frameon=False,fontsize=12,labelcolor=navy)
fig.subplots_adjust(top=.985,bottom=.62/(3.15*len(groups)+.7),wspace=.06,hspace=.17,left=.01,right=.99)
fig.savefig(out/'localization.png',facecolor='white',bbox_inches='tight',pad_inches=.05)
plt.close(fig)
