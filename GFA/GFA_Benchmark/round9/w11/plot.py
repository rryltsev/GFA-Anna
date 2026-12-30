"""Show measured markers and the envelope used only for sensitivity."""
from round9.w11.plan import *
from scipy.spatial import ConvexHull
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
def main():
    H,q=model('Co-Nb-Ni')
    a=pd.read_csv(D/'Co_map.csv');t=pd.read_csv(D/'Co_map_scores.csv')
    color={'bNb':'#7c888d','gamma':'#626a7c','alpha':'#5c708c','lambda':'#a1857a','lambda_prime':'#6e7578','alpha_prime':'#6e7578','mu':'#007663'}
    fig,ax=plt.subplots(1,2,figsize=(10.6,4.9))
    fig.subplots_adjust(top=.75,bottom=.24,wspace=.14,left=.09,right=.96)
    fig.text(.09,.91,'Co–Nb–Ni     /     Чувствительность H15 к границе μ',fontsize=15,color='#1e334b',weight='bold')
    fig.text(.09,.852,'Во всех 18 сценариях расчётный порядок пяти составов совпадает. Измерены только размеры образцов.',fontsize=9.5,color='#37465b')
    fmt=[('auto','o','#bb4934','H15 по маркерам'),('auto_mu_envelope','^','#8053ad','H15 с выпуклой оболочкой')]
    for u,T in zip(ax,[1200,1375]):
        g=a[(a.T_K==T)&(a.phase=='mu')]
        y=100*g[['Co','Nb']].values
        h=y[ConvexHull(y).vertices]
        u.fill(*h.T,color=color['mu'],alpha=.085)
        u.plot(*np.vstack([h,h[0]]).T,ls='--',lw=1,c=color['mu'],zorder=1)
        u.scatter(*y.T,s=34,color='white',edgecolor=color['mu'],zorder=2,lw=1.4)
        u.scatter(H[0,0]*100,H[0,1]*100,c='#14263d',marker='+',s=94,zorder=4,lw=1.9)
        for k,m,c,n in fmt:
            r=t[(t.T_K==T)&(t.scenario==k)].iloc[0]
            u.scatter(r.zCo*100,r.zNb*100,marker=m,c=c,zorder=3,s=62,edgecolor='white',linewidth=.8)
        u.set(xlim=(-1,57),ylim=(45.5,60.5),xlabel='Co, ат.%')
        if T==1200:u.set_ylabel('Nb, ат.%')
        u.set_title(str(T)+' K   ·   рис. '+('12'if T==1200 else '6'),loc='left',fontsize=11)
        u.spines[['right','top']].set_visible(False)
        u.tick_params(labelsize=9);u.set_axisbelow(True);u.grid(c='#e6ebf0')
    handles=[Line2D([],[],marker='o',mfc='white',mec=color['mu'],ls='--',color=color['mu'],label='Маркеры μ и оболочка'),
             Line2D([],[],marker='+',ms=9,color='#14263d',lw=0,label='H')]
    handles+=[Line2D([],[],marker=m,color=c,lw=0,label=n)for k,m,c,n in fmt]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.076,.044),ncol=4,frameon=False,fontsize=9,columnspacing=1.6,handletextpad=.55)
    fig.text(.09,.022,'Shaipov и др. (2018), DOI 10.1016/j.jallcom.2018.01.256. Фрагмент сечения. Ni до 100%. Оболочка служит для проверки допущения.',size=8.3,color='#4c5f71')
    fig.savefig(D/'Co.png',dpi=135)
    plt.close(fig)
if __name__=='__main__':main()
