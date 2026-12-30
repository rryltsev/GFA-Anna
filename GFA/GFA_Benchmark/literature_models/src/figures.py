from dataio import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from scipy.stats import rankdata
def figs(out):
    d=read(out/'labels.csv');p=read(out/'predictions.csv').query("variant=='strict'");v=read(out/'by_system.csv').query("variant=='strict'")
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.7,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#90a4b2','text.color':'#18344a','xtick.color':'#18344a','ytick.color':'#18344a'})
    fig,ax=plt.subplots(1,3,figsize=(9,3.1),sharex=True,sharey=True)
    sub=p[p.model_id.isin(['RF','H','X20_RF'])];n=max(d.low.max(),sub.pred_mm.max())*1.055
    for j,k in enumerate(['H','RF','X20_RF']):
        g=sub[sub.model_id==k].merge(d[['obs_id','low']])
        a=ax[j];a.set_aspect('equal',adjustable='box');a.plot([0,n],[0,n],ls='--',lw=1,c='#627583')
        a.scatter(g.low,g.pred_mm,c=np.where(g.low>=5,'#c64326','#007c80'),s=17,alpha=.68,linewidths=.25,edgecolors='white')
        a.set(title=['H с калибровкой','RF раунда 9','X20_RF'][j],xlim=(-.15,n),ylim=(-.15,n),xlabel='Измерено, мм')
        a.grid(alpha=.18);a.set_axisbelow(True)
    ax[0].set_ylabel('Прогноз, мм');fig.tight_layout();fig.savefig(out/'diameters.png',dpi=230,bbox_inches='tight');plt.close(fig)
    keys=['H','negP','RF','X20_RF','M05_RQGPR']
    tab=v.pivot(index='system',columns='model_id',values='C').reindex(columns=keys)
    fig,ax=plt.subplots(figsize=(8.7,1.2+.345*len(tab)));y=np.arange(len(tab))
    ax.set_xlim(-2,102);ax.set_xticks(range(0,101,10))
    ax.axvline(50,c='#81909d',ls=':',lw=1)
    for i in range(len(tab)):
        if i%2==0:ax.axhspan(i-.5,i+.5,color='#eef3f6')
    for j,k in enumerate(keys):
        ax.scatter(tab[k]*100,y+(j-2)*.14,marker=['o','D','s','v','^'][j],color=['#007777','#172f53','#ba552b','#87538c','#b6810e'][j],s=32,label=['H','−P','RF','X20_RF','M05, GPR'][j],edgecolor='white',lw=.35)
    ax.set(yticks=y,yticklabels=[x.replace('-','–')for x in tab.index],ylim=(len(y)-.5,-.5),xlabel='Согласованность C, %')
    ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True);ax.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=5,frameon=False)
    fig.tight_layout();fig.savefig(out/'ranking.png',dpi=220,bbox_inches='tight');plt.close(fig)
    geo=js(out/'centres.json')
    ar=read(out/'area.csv');ar=ar[(ar['mode']=='area')&(ar.q==.2)&(ar.cells==40000)&(ar.threshold==5)]
    nrow=int(np.ceil(d.system.nunique()/3))
    fig,axs=plt.subplots(nrow,3,figsize=(9,nrow*2.33),squeeze=False)
    vertices=np.array([[0.,0.],[1.,0.],[.5,.8660254]])
    for a in axs.flat:a.axis('off')
    def plot(a,e,z,x,k,g,cut):
        from matplotlib.tri import Triangulation
        a.axis('off');a.set_aspect('equal');a.set_xlim(-.11,1.11);a.set_ylim(-.08,.975)
        tri=vertices[[0,1,2,0],:];a.plot(*tri.T,color='#617282',lw=.8,zorder=2)
        if np.isfinite(z).all() and cut is not None:
            from scipy.spatial import cKDTree
            # Raster of the nearest equal-area cell for display only. Metrics use true coordinates.
            yy,xx=np.mgrid[0:.866:260j,0:1:300j];inside=(xx>=yy/np.sqrt(3))&(xx<=1-yy/np.sqrt(3))
            idx=cKDTree(x@vertices).query(np.c_[xx[inside],yy[inside]])[1]
            image=np.full(xx.shape,np.nan);image[inside]=np.where(z[idx]>cut+1e-9,1,np.where(z[idx]<cut-1e-9,0,.58))
            a.imshow(image,extent=(0,1,0,.866),origin='lower',vmin=0,vmax=1,cmap=matplotlib.colors.LinearSegmentedColormap.from_list('map',['#e9eff3','#5ac0bc']))
        else:a.text(.5,.025,'нет полной карты',ha='center',fontsize=8)
        if k in ['H','W']:
            ctr=np.array(geo['-'.join(e)]['centres'][k])
            if len(ctr):a.scatter(*(ctr@vertices).T,c='#005954',s=42,marker='+',lw=1.35)
        for m,xy in zip(e,[(-.042,-.025),(1.042,-.025),(.5,.932)]):a.text(*xy,m,ha='center',va='center',weight='bold',fontsize=10)
        good=g.low.values>=5
        for sel,col,size in [(~good,'#173659',18),(good,'#c34222',34)]:
            a.scatter(*(g[XYZ].values[sel]@vertices).T,s=size,c=col,edgecolors='white',linewidths=.48,zorder=4)
    for axis,(s,g) in zip(axs.flat,d.groupby('system')):
        e=s.split('-')
        with np.load(out/'maps'/f'{s}_200.npz')as f:
            x=f['fractions'];cuts=ar[ar.system==s].groupby('model_id').cut.first().to_dict()
            plot(axis,e,f['H'],x,'H',g,cuts.get('H'))
            pic,subaxes=plt.subplots(2,3,figsize=(9,5.65))
            for a,k,name in zip(subaxes.flat,['H','negP','W','B_delta_Hmix','RF','X21_C'],['H','−P','W','B','RF','X21_C']):
                plot(a,e,f[k],x,k,g,cuts.get(k));a.set_title(name,fontsize=11,pad=4)
            pic.suptitle(s.replace('-','–')+'     Верхние 20% площади',fontsize=13,weight='bold')
            pic.text(.5,.017,'Тёмные точки — Dmax < 5 мм. Красные — Dmax ≥ 5 мм. Кресты — центры.',ha='center')
            pic.tight_layout(rect=[0,.045,1,.97]);pic.savefig(out/'maps'/f'{s}.png',dpi=165);plt.close(pic)
    fig.subplots_adjust(wspace=.025,hspace=.07,left=.01,right=.99,bottom=.01,top=.99);fig.savefig(out/'H_area.png',dpi=195,bbox_inches='tight');plt.close(fig)
