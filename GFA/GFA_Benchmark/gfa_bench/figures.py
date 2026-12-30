from .data import *
import os
os.environ.setdefault('MPLCONFIGDIR',str(P('cache/mpl').absolute()))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy.spatial import ConvexHull
TEAL='#00766F';ORANGE='#C05227';INK='#152F48';BLUE='#537CA4';GREY='#667E8F';PALE='#DFEEEF'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#CBD7DA','xtick.color':GREY,'ytick.color':GREY,'axes.spines.top':False,'axes.spines.right':False,'font.size':9.5})
def finish(fig,k):
    fig.savefig('figures/'+k+'.png',dpi=225,bbox_inches='tight',pad_inches=.11,facecolor='white');plt.close(fig)
def tri(a,g,mod):
    v=np.array([[0,0],[.5,.8660254],[1,0]])
    a.plot(*v[[0,1,2,0]].T,color=GREY,lw=1.1)
    for j in range(3):
        for t in [.2,.4,.6,.8]:
            ends=t*v[j]+(1-t)*v[[(j+1)%3,(j+2)%3]]
            a.plot(*ends.T,color=PALE,lw=.85,zorder=0)
    for i,s in enumerate(mod['elements']):
        a.text(*(v[i]+np.array([0,.055 if i==1 else -.065])),s,ha='center',va='center',weight='bold',fontsize=11)
    q=g[['x1','x2','x3']].to_numpy()@v
    if np.linalg.matrix_rank(q-q[0])==2:
        hull=q[ConvexHull(q).vertices]
        a.fill(*hull.T,color=BLUE,alpha=.19)
    else:a.plot(*q.T,color=BLUE,lw=1.15)
    best=g.low==g.low.max()
    a.scatter(*q.T,color=BLUE,s=28,edgecolors='white',lw=.5,zorder=2)
    a.scatter(*q[best].T,color=ORANGE,s=99,marker='*',edgecolors='white',lw=.4,zorder=4)
    a.scatter(*(np.array(mod['centres']['W'])@v).T,color=TEAL,marker='x',lw=2,s=69,zorder=5)
    a.set_aspect('equal',adjustable='box');a.set_xlim(-.07,1.07);a.set_ylim(-.12,1);a.axis('off')
def run():
    P('figures').mkdir(exist_ok=True)
    d=pd.read_parquet('data/analysis.parquet')
    models=js('data/solutions.json')
    sys=['Al-Ce-Cu','Ca-Cu-Mg','Cu-Ga-Zr']
    f,ax=plt.subplots(1,3,figsize=(10,3.35))
    for a,k in zip(ax,sys):tri(a,d[(d.track=='rod')&d.system.eq(k)],models[k])
    f.legend(handles=[Line2D([],[],marker=i,color=c,lw=0,label=l,markersize=9,markeredgewidth=1.5) for i,c,l in [('o',BLUE,'испытанный состав'),('*',ORANGE,'лидер по диаметру'),('x',TEAL,'центр W')]],loc='lower center',frameon=False,ncol=3,fontsize=11)
    f.subplots_adjust(bottom=.19,wspace=.12,left=.02,right=.98,top=.96)
    finish(f,'01_triangle')
    loo=pd.read_csv('leave_one_out.csv')
    zz=loo.query("scope=='new' and track=='meltspin' and A=='W' and B=='negP' and metric=='C'").sort_values(['difference','system'])
    save(zz,'data/forest_tapes.csv')
    f,ax=plt.subplots(1,2,figsize=(10,3.15),gridspec_kw={'width_ratios':[1.02,1.25]})
    a=ax[0];q=loo.query("scope=='primary' and track=='rod' and A=='W' and B=='negP' and metric=='C'").sort_values('system')
    a.axvline(0,color=GREY,lw=1)
    a.set_yticks([3,2,1,0],list(q.system)+['Макро-C'])
    for j,z in zip([3,2,1],q.difference):
        a.scatter(100*z,j,color=TEAL,s=48)
        a.text(100*z+2.1,j,'{:+.1f}'.format(z*100).replace('.',','),va='center')
    limits=pd.read_csv('paired_effects.csv').query("scope=='primary' and track=='rod' and A=='W' and B=='negP' and metric=='C'").iloc[0]
    a.plot([100*limits.low,100*limits.high],[0,0],color=ORANGE,lw=2)
    a.scatter(100*q.difference.mean(),0,color=ORANGE,marker='D',s=50,zorder=4)
    a.set_xlim(-3,59);a.set_ylim(-.55,3.55);a.set_xlabel('Диаметр  ·  разность C, п. п.')
    a=ax[1];q=zz.difference.to_numpy()*100
    a.bar(np.arange(len(q)),q,color=np.where(q<0,ORANGE,TEAL),width=.92)
    a.axhline(0,color=GREY,lw=.8);a.set_ylabel('Разность C, п. п.')
    a.set_xlabel('Ленты  ·  98 систем по возрастанию разности')
    a.set_xticks([0,24,49,74,97],[1,25,50,75,98]);a.set_xlim(-2,99)
    f.tight_layout(w_pad=2);finish(f,'02_forest')
    f,ax=plt.subplots(1,2,figsize=(10,3.2))
    q=pd.read_csv('diagnostics.csv').query("track=='meltspin' and not seen and pairs>0 and method=='W'")
    a=ax[0];a.scatter(q.major,q.W10_bound,s=22,c=BLUE,alpha=.75,edgecolors='none');a.axhline(5,c=ORANGE,ls='--',lw=1.2);a.axvline(100*(2-2**.5)+5,c=TEAL,ls='--',lw=1.2)
    a.set_xlabel('Минимум max c среди AM, ат.%');a.set_ylabel('Нижняя граница d для W10, ат.%')
    a.text(64.6,a.get_ylim()[1]*.89,'предел H',color=TEAL);a.text(41,6.7,'5 ат.%',color=ORANGE)
    g=pd.read_parquet('predictions_oof.parquet').query("track=='meltspin' and not seen")
    curves=[]
    for m,color,label in [('RF',TEAL,'RF'),('RF_P',BLUE,'RF + P'),('RF_PW',ORANGE,'RF + P + W')]:
        v=g.dropna(subset=[m]).copy()
        v['weight']=1/v.groupby('system')[m].transform('size')
        v['confidence']=abs(v[m]-.5)
        v['correct']=(v[m]>.5)==v.low
        v=v.sort_values('confidence',ascending=False)
        for level in np.arange(.05,1.01,.05):
            z=v.iloc[:int(np.ceil(level*len(v)))]
            curves.append(dict(method=m,retained=len(z)/len(g),correct=np.average(z.correct,weights=z.weight)))
        c=pd.DataFrame(curves[-20:]);ax[1].plot(100*c.retained,100*c.correct,color=color,label=label,lw=2)
    save(curves,'data/risk_coverage.csv')
    ax[1].legend(frameon=False);ax[1].set_xlabel('Охват составов, %');ax[1].set_ylabel('Доля верных ответов, %')
    f.tight_layout(w_pad=2);finish(f,'03_limits')
    q=pd.read_csv('series_metrics.csv')
    names=['meltspin','D01_sputter','sputter'];lbl=['Ленты D01','Плёнки D01','Плёнки Ren']
    A=np.zeros((3,3));N=np.zeros((3,3),int);out=[]
    for i,s in enumerate(names):
        for j,t in enumerate(names):
            w=q[q.track.eq(t)]
            w=w[w.method.eq('RF')] if i==j else w[w.method.isin(['transfer_'+s+'_to_'+t+'_'+suf for suf in ['novel','known']])]
            u=w.groupby('system').C.mean().dropna();A[i,j]=u.mean();N[i,j]=len(u)
            out.append(dict(train=s,test=t,macro_AUC=A[i,j],systems=N[i,j]))
    save(out,'data/process_matrix.csv')
    f,a=plt.subplots(figsize=(7.1,2.45));a.imshow(A,vmin=.3,vmax=1,cmap=LinearSegmentedColormap.from_list('custom',['#F5DACC','#FAFBFC','#0A746E']),aspect='auto')
    a.set_xticks(range(3),lbl);a.set_yticks(range(3),lbl);a.set_ylabel('Обучение');a.set_xlabel('Проверка')
    for i,j in np.ndindex(3,3):
        a.text(j,i,(f'{A[i,j]:.3f}   ({N[i,j]})'.replace('.',',') if N[i,j] else '—'),ha='center',va='center',color='white' if A[i,j]>.839 else INK,weight='bold')
    f.tight_layout();finish(f,'04_transfer')
    f,ax=plt.subplots(1,3,figsize=(10,3.4))
    for a,(_,row),label in zip(ax,zz.iloc[[0,(len(zz)-1)//2,-1]].iterrows(),['Нижний край','Середина','Верхний край']):
        k=row.system;g=d[(d.track=='meltspin')&d.system.eq(k)];tri(a,g,models[k])
        a.set_title(label+'   ΔC '+f'{row.difference:+.3f}'.replace('.',','),fontsize=10,pad=11)
    f.tight_layout();finish(f,'05_examples')
if __name__=='__main__':run()
