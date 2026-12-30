"""Original coordinate summaries. No interpolated region boundaries."""
from round9.w12.design import D
from round9.w12.rescan import rd
from round9.w12.ndla import formula
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np
import pandas as pd
def plot():
    ink='#172f42';blue='#166099';teal='#007a73';red='#c04921';grey='#4d6475';line='#dbe5ea'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey})
    fig=plt.figure(figsize=(12,6.25))
    fig.text(.045,.913,'Два вида фазовых данных',size=19,weight='bold')
    fig.text(.045,.852,'Fe–Ga–Nd   /   773 K',color=blue,size=14,weight='bold')
    fig.text(.547,.852,'Ce–Cu–Ga   /   20 ат.% Ce',color=blue,size=14,weight='bold')
    fig.text(.045,.807,'Координаты из рис. 8 и аннотации Li и др.',color=grey)
    fig.text(.547,.807,'Составы CeCuₓGa₄₋ₓ с разными режимами отжига',color=grey)
    ax=fig.add_axes([.038,.218,.448,.54])
    v=np.array([[0.,0.],[1.,0.],[.5,np.sqrt(3)/2]])
    ax.set_aspect('equal');ax.axis('off')
    ax.add_patch(Polygon(v,fc='#f7fbfc',ec='#9bb2c3'))
    for i in range(3):
        a,b,c=np.roll(v,i,axis=0)
        for k in [.2,.4,.6,.8]:
            p=np.stack((k*a+(1-k)*b,k*a+(1-k)*c))
            ax.plot(*p.T,lw=.65,color=line)
    ax.set(xlim=(-.13,1.13),ylim=(-.10,.96))
    for label,xy,offset in zip(['Fe','Ga','Nd'],v,[(-8,-10),(8,-10),(0,11)]):
        ax.annotate(label,xy,offset,ha='center',va='center',weight='bold',textcoords='offset points')
    coords=pd.read_csv(D/'Nd_773.csv')
    for name,t in coords.groupby('phase'):
        p=t[['Fe','Ga','Nd']].values@v
        if len(p)>1:ax.plot(*p.T,lw=4,color=teal,solid_capstyle='round')
        ax.scatter(*p.T,color=teal if len(p)>1 else blue,edgecolor='white',linewidth=.5,zorder=4,s=24)
        if name in ['alpha','beta','gamma']:
            text,off={'alpha':('α',(2,8)),'beta':('β',(0,8)),'gamma':('γ',(0,8))}[name]
            ax.annotate(text,p.mean(0),off,weight='bold',ha='center',textcoords='offset points')
    for s in rd(D/'patents/reserve.csv').formula:
        pos=formula(s,['Fe','Ga','Nd'])@v
        ax.scatter(*pos,s=50,color=red,marker='D',zorder=6)
        ax.annotate(s,pos,(-34,-3),ha='right',textcoords='offset points',color=red,size=9,arrowprops=dict(arrowstyle='-',color=red,lw=.7,shrinkB=6))
    ax.annotate('NdGa₆ ?',np.array([0,6,1])@v/7,(6,8),color=grey,textcoords='offset points',size=9,arrowprops=dict(arrowstyle='-',color=grey))
    fig.text(.045,.171,'Два образца Ø2 мм для магнитных измерений',color=red,weight='bold')
    fig.text(.045,.126,'Предел стеклования для них не установлен. Бирюзовым',size=9.5,color=grey)
    fig.text(.045,.093,'показаны четыре интервала. Подпись NdGa₆ требует сверки.',size=9.5,color=grey)
    bx=fig.add_axes([.627,.393,.316,.322])
    bx.set_xlim(0,40);bx.set_ylim(-.6,1.6)
    bx.set_yticks([0,1],['800 °C','600 °C']);bx.set_xticks(range(0,41,10))
    bx.set_xlabel('Cu, ат.%     ·     Ga = 80 − Cu, ат.%',labelpad=8)
    bx.grid(axis='x',color=line);bx.spines[['left','top','right']].set_visible(False);bx.spines['bottom'].set_color('#b2c4cf');bx.tick_params(axis='y',length=0,pad=10)
    for j,k in [(0,'Ce_samples'),(1,'Ce_segment600')]:
        x=np.sort(pd.read_csv(D/'phase'/(k+'.csv')).xCu.values*100)
        if j:bx.plot(x,[j,j],color=teal,lw=4)
        bx.scatter(x,np.repeat(j,len(x)),color=teal if j else blue,edgecolor='white',s=56,zorder=4)
        for n in [x[0],x[-1]]:bx.text(n,j+.21,'%g'%n,ha='center',weight='bold',color=teal if j else blue)
    fig.text(.547,.258,'600 °C   Границы гомогенности по Grin и др.',size=10,color=teal)
    fig.text(.547,.208,'800 °C   Однофазные образцы по Przybylski и др.',size=10,color=blue)
    fig.text(.547,.126,'В каждом случае сохраняется порядок H15 для восьми',size=9.5,color=grey)
    fig.text(.547,.093,'строгих точек. Перенос границ между температурами исключён.',size=9.5,color=grey)
    fig.text(.045,.029,'Источники    Li (2009)    /    US5725684A, рис. 18    /    Grin (1990)    /    Przybylski (2014), рис. 2',size=8,color=grey)
    fig.savefig(D/'sections.png',dpi=153)
    fig.savefig(D/'sections_small.png',dpi=78)
    plt.close(fig)
if __name__=='__main__':plot()
