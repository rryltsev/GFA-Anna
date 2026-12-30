"""Analytic H15 sensitivity domain. Draw in atom percent, not as a phase diagram."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from round9.w05.ho_replay import *
def main():
    mod=js(prev/'structural/models.json')['core'][S];q=np.array(mod['radii']);q=q/q.mean()
    a=pd.read_csv(D/'ho_certificate.csv').query('case=="mask15" and centre==2').iloc[0]
    z=a[['Al','Co','Ho']].to_numpy(float)
    J=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
    t=np.linspace(0,2*np.pi,1001)
    xy=z[1:,None]+np.linalg.solve(np.linalg.cholesky(J.T@np.diag(q)@J).T,np.array([np.cos(t),np.sin(t)]))*np.sqrt(a.minimum)
    assert (xy.min()>0 and xy.sum(0).max()<1) and np.max(abs(((J@(xy-z[1:,None])).T**2)@q-a.minimum))<1e-11
    reg=pd.read_csv(W/'positions.csv').set_index('formula')
    pts=reg[['Co','Ho']].values*100
    novelty=pd.read_csv(D/'ho_candidate_distance.csv')
    obs=pd.read_csv(R/'observations.csv').query("system==@S")
    ink='#142d45';teal='#00776f';red='#b54b25';gray='#647787';lav='#544198'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a8b6c0'})
    fig=plt.figure(figsize=(12.9,7.5),facecolor='white')
    fig.text(.055,.936,'Влияние новых фаз на H15 в системе Al–Co–Ho',size=20,weight='bold')
    fig.text(.056,.889,'Структурный реестр с четырьмя добавлениями первой волны. Доля выделения 15 %, 17 опытных составов.',size=11,color=gray)
    left=fig.add_axes([.066,.235,.386,.55]);right=fig.add_axes([.535,.235,.416,.55])
    for index,ax in enumerate((left,right)):
        ax.set_axisbelow(True);ax.grid(color='#e5ebed',lw=.8)
        ax.set_xlabel('Co, ат.%');ax.set_ylabel('Ho, ат.%')
        ax.set_title(['Весь треугольник составов','Область второго центра'][index],size=13,loc='left',pad=12,weight='bold')
        ax.fill(100*xy[0],100*xy[1],fc='#daf2ed',ec=teal,lw=1.6,zorder=2)
        ax.scatter(*pts.T,c=gray,s=29,edgecolors='white',lw=.7,zorder=4,clip_on=bool(index))
        ax.scatter(obs.x2*100,obs.x3*100,s=29,facecolors='none',edgecolors=lav,lw=1.2,zorder=5)
        ax.scatter(*z[1:]*100,c=teal,s=110,marker='*',zorder=7)
        ax.scatter(novelty.Co,novelty.Ho,marker='X',s=51,c=red,lw=.45,edgecolors='white',zorder=8)
        ax.set_xlim([(0,100),(2,42)][index]);ax.set_ylim([(0,100),(31,76)][index])
    left.fill_between([0,100],[100,0],[100,100],color='#f8fafb',zorder=1)
    left.plot([0,100],[100,0],lw=1.1,color=gray,zorder=3)
    left.plot([0,200/3],[100/3]*2,color=red,lw=.9,ls='--')
    left.text(31,28,'Ho = 33⅓ %',size=9,color=red)
    left.text(44,72,'Al = 100 − Co − Ho',size=10,color=gray)
    left.annotate('Ho₃Co₄․₁₁Al₁₁․₈₉',xy=(100*4.11/19,100*3/19),xytext=(32,10),arrowprops={'arrowstyle':'-','color':red},color=red)
    left.text(2,90,'Ho',weight='bold');left.text(3,4,'Al',weight='bold');left.text(88,3,'Co',weight='bold')
    for i,(n,s,x,y)in enumerate([('Ho6Co2Al','Ho₆Co₂Al',26,70),('Ho2Co2Al','Ho₂Co₂Al',35.5,32.8),('Ho14Co3Al3','Ho₁₄Co₃Al₃',13,73),('Ho10CoAl3','Ho₁₀CoAl₃',4,73),('Ho3Co3Al','Ho₃Co₃Al',34,47)]):
        pt=reg.loc[n,['Co','Ho']].to_numpy()*100
        if pt[0]>42:continue
        right.annotate(s,xy=pt,xytext=(x,y),arrowprops={'arrowstyle':'-','color':gray,'lw':.9},size=10)
    right.plot([190/9,244/9],[200/3,200/3],color=teal,linewidth=2,zorder=3)
    right.text(4,36,'34,985–68,844 ат.% Ho',size=10,color=teal,weight='bold')
    right.annotate('Центр 2',xy=z[1:]*100,xytext=(27,46),arrowprops={'arrowstyle':'-','color':teal},color=teal)
    fig.legend(handles=[Patch(color='#daf2ed',ec=teal,label='Возможное влияние'),Line2D([],[],marker='o',color=gray,lw=0,label='Реестр и вершины'),Line2D([],[],marker='X',color=red,lw=0,label='10 уточнений'),Line2D([],[],marker='o',markerfacecolor='none',color=lav,lw=0,label='Измерен Dmax'),Line2D([],[],color=teal,lw=2,label='Условный интервал Ho₆')],loc='lower left',bbox_to_anchor=(.045,.082),ncol=5,frameon=False,handletextpad=.55,columnspacing=1.7)
    fig.text(.055,.045,'Вне заливки добавление точки не меняет оценок. Внутри заливки изменение рангов не гарантировано. Границы фаз здесь не показаны.',size=10,color=gray)
    fig.savefig(D/'region.png',dpi=150)
    plt.close(fig)
if __name__=='__main__':main()
