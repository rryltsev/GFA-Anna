"""Local illustration of the two bounds. The slice is an illustration of the score function."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from round9.w06.geometry import inputs,curve,stats,D,f
def draw():
    m,d,ref,X,u,pts,new=inputs()
    h=np.array(m['centres']['H'][1]);r=np.array(m['radii']);q=r/r.mean()
    df=pd.read_csv(D/'centres.csv');dg=pd.read_csv(D/'variant_centres.csv')
    a=df.query("centre==2 & case=='R8'").iloc[0]
    b=dg.query("centre==2 & case=='He590'").iloc[0]
    v=pd.read_csv(D/'counterfactual.csv').iloc[0][['hypothetical_Mg','hypothetical_Yb','hypothetical_Zn']].to_numpy(float)
    t=(h-f*v)/(1-f)
    dark='#162e46';green='#007c6d';blue='#345aab';warm='#b64231'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.3,'axes.titleweight':'bold','axes.labelcolor':dark,'text.color':dark,'xtick.color':dark,'ytick.color':dark})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(12,5.4),gridspec_kw={'width_ratios':[1.11,1]})
    fig.subplots_adjust(left=.063,right=.976,wspace=.23,top=.77,bottom=.22)
    fig.text(.04,.912,'Mg–Yb–Zn    /    Когда меняется выбор лучшего состава',fontsize=18,weight='bold')
    fig.text(.04,.845,'16 испытанных составов из CN101736209B   •   H15 при f = 0,15   •   координаты в ат.%',fontsize=11,color='#45637b')
    for c in (ax,bx):
        for side in c.spines.values():side.set_visible(False)
        c.set_axisbelow(True);c.tick_params(length=0,pad=6);c.grid(color='#dce4ec',lw=.65)
    ax.set_title('Допустимое положение второго центра',fontsize=12,pad=11,loc='left')
    ax.set(xlim=[6.9,14.55],ylim=[46.7,56],xlabel='Mg',ylabel='Yb')
    ax.axvspan(6.9,7.5,color='#fce7df',zorder=1)
    ax.axvline(7.5,color=warm,ls='--',lw=1.1,zorder=3)
    for label,colour in [('YbZn2',blue),('YbZn',green)]:
        coord=pts.loc[label].to_numpy(float);mu=(h-f*f*coord)/(1-f*f)
        R=f*np.sqrt((h-coord)**2@q)/(1-f*f)
        k=q[0]+1/(1/q[1]+1/q[2])
        mg=np.linspace(mu[0]-R/np.sqrt(k),min(h[0]/(1-f),mu[0]+R/np.sqrt(k)),701)
        delta=np.sqrt(np.maximum(R*R-k*(mg-mu[0])**2,0)/(q[1]+q[2]))
        y0=mu[1]-(mg-mu[0])*q[2]/(q[1]+q[2])
        zs=np.vstack([mg,y0+delta,1-mg-y0-delta]);assert np.max(zs-h[:,None]/(1-f))<1e-12
        ax.fill_between(100*mg,100*(y0-delta),100*(y0+delta),facecolor=colour+'20',edgecolor=colour,lw=1.4)
    ax.text(8.27,51.70,'при YbZn₂',color=blue,weight='bold')
    ax.text(11.13,50.08,'при YbZn',color=green,weight='bold')
    for x,y,col,mark,name,dx,dy in [(100*a.z_Mg,100*a.z_Yb,green,'o','H15',.15,.15),(100*b.z_Mg,100*b.z_Yb,blue,'s','590 K',-.25,.30),(100*h[0],100*h[1],dark,'D','H',.13,.15),(100*t[0],100*t[1],warm,'*','пример',.18,.08)]:
        ax.scatter(x,y,s=85 if mark=='*' else 45,marker=mark,color=col,zorder=6,edgecolor='white',linewidth=.45)
        ax.text(x+dx,y+dy,name,fontsize=9.8,color=col,weight='bold')
    ax.text(7.6,47.25,'7,5',fontsize=10,color=warm)
    bx.set_title('Согласие при Yb = 51,154 ат.%',fontsize=12,pad=11,loc='left')
    bx.set(xlim=[9.38,13.69],ylim=[29.55,35.72],xticks=range(10,14),yticks=range(30,36),xlabel='Mg',ylabel='Балл за 39 пар')
    def score(mg):
        z=np.array([mg/100,a.z_Yb,1-mg/100-a.z_Yb])
        return stats(curve([z],X),u)[3]*39
    p=[9.646547276595,10,11,12,13,13.462518567355]
    for l,r in zip(p[:-1],p[1:]):
        w=score((l+r)/2)
        bx.plot([l,r],[w,w],color=green,lw=2.4,zorder=3)
        bx.scatter([l,r],[w,w],color='white',edgecolor=green,zorder=4,s=44)
    bx.scatter(p,list(map(score,p)),color=green,zorder=5,s=32)
    bx.scatter(100*h[0],score(100*h[0]),color=dark,s=61,marker='D',zorder=6)
    bx.text(11.44,33.47,'H',ha='center',weight='bold')
    bx.text(13.46,32.43,'H15',ha='right',weight='bold',color=green)
    bx.text(12.52,35.26,'35',ha='center',color=green,weight='bold')
    fig.text(.04,.079,'Слева показаны внешние границы, рассчитанные отдельно для каждой бинарной фазы. Звезда обозначает условный пример.',fontsize=9.6)
    fig.text(.04,.033,'Справа заполненные точки включают границу интервала. Для H показан тот же балл при проекции на выбранный уровень Yb.',fontsize=9.6)
    fig.savefig(D/'geometry.png',dpi=135)
if __name__=='__main__':draw()
