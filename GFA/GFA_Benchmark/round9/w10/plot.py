"""Fixed-size bilingual symbol legend, no change to original figures."""
from round9.w10.plan import *
from round9.w10.ir import proj
from PIL import Image
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
ink='#193348';teal='#006e6d';ochre='#b95716';light='#e8eff2';purple='#593989'
def xy(z):
    a,b,c=np.array(z).T
    return np.array([a+.5*b,.866025404*b]).T
def init(ax,s):
    ax.axis('off');ax.set(aspect='equal',xlim=(-.07,1.07),ylim=(-.08,.94))
    ax.add_patch(Polygon(xy(np.eye(3)),closed=True,fill=False,ec=ink,lw=.95))
    for k in range(3):
        for a in np.arange(1,10)/10:
            u=np.array([[a,1-a,0],[a,0,1-a]])
            ax.plot(*xy(np.roll(u,k,axis=1)).T,c=light,lw=.6,zorder=-2)
    for (x,y),e in zip(xy(np.eye(3)),s.split('-')):
        ax.text(x,y+(.04 if y>.8 else -.04),e,ha='center',va='center',color=ink,fontsize=12,weight='bold')
def main():
    registration()
    fig,axes=plt.subplots(1,2,figsize=(12,6.65))
    fig.subplots_adjust(left=.025,right=.975,top=.835,bottom=.145,wspace=.05)
    fig.text(.054,.938,'Какие области состава определяют H15',color=ink,fontsize=19,weight='bold')
    fig.text(.054,.889,'Доли атомов. Шаг сетки 10 ат.%. Кружки и области показывают координаты фаз, ромбы — центры прогноза.',color=ink,fontsize=10.5)
    for ax,s,note in zip(axes,[s2,s3],['Ni–P–Ta   •   1070 K, ниже ⅔ P','Ir–Ni–Ta   •   температура не указана']):
        init(ax,s);ax.set_title(note,fontsize=12.5,color=ink,loc='left',pad=2)
        if s==s2:
            ax.plot([1/3,2/3],[.57735,.57735],color=ink,lw=.7,ls='--')
            ax.text(.5,.645,'нет карты',ha='center',fontsize=9,color=ink)
            df=pd.read_csv(A/'Ni-P-Ta.csv')
            for _,g in df.groupby('phase'):ax.plot(*xy(g[['xNi','xP','xTa']].values).T,'o-',c=teal,lw=2,markersize=3,zorder=2)
            p=pd.read_csv(D/'phosphides.csv');b=p[(p['mask']==0)&(p['mode']=='segments')];z=b[['zNi','zP','zTa']].values
            active=np.array([[0,.375,.625],[.09,.5,.41],[.5*b.substitution.values[1],.5,.5-.5*b.substitution.values[1]]])
            for (x,y),txt,dx,dy in zip(xy(active[:2]),['Ta₅P₃','TaP с Ni'],[-.065,-.09],[-.045,.058]):
                ax.annotate(txt,(x,y),(x+dx,y+dy),ha='right',color=ink,fontsize=9,arrowprops=dict(arrowstyle='-',lw=.6,color=ink))
        else:
            im=np.asarray(Image.open(J/'Ir1b.png'),float);v,u=np.where((im[:,:,0]<125)&(im[:,:,1]>100)&(im[:,:,2]>148))
            g=proj(u,v);g=g[(g.min(1)>=0)&(u>=90)&(v<750)]
            ax.scatter(*xy(g).T,c=teal,s=1.0,lw=0)
            b=pd.read_csv(D/'ir_support.csv');b=b[b['case']=='base'];z=b.drop_duplicates('centre')[['zIr','zNi','zTa']].values
            active=b[['Ir','Ni','Ta']].values
        ax.scatter(*xy(active).T,marker='o',s=59,c='white',edgecolors=ochre,lw=1.5,zorder=4)
        ax.scatter(*xy(z).T,marker='D',s=43,c=purple,edgecolors='white',lw=.7,zorder=5)
        for j,(x,y) in enumerate(xy(z)):
            ax.text(x+(-.05 if s==s3 else .018),y+.002,str(j+1),ha='left',va='center',color=purple,weight='bold',fontsize=10,zorder=6,bbox=dict(fc='white',ec='none',pad=.25))
    fig.legend([Line2D([],[],lw=2,c=teal,marker='o',ms=4),Line2D([],[],lw=0,marker='o',ms=7,mfc='white',mew=1.6,mec=ochre),Line2D([],[],lw=0,marker='D',ms=6,mfc=purple,mec=purple)],['Координаты из сечения','Составы в решении','Центры H15'],loc='lower center',bbox_to_anchor=(.5,.065),ncol=3,frameon=False,fontsize=10,labelcolor=ink)
    fig.text(.5,.036,'Слева проверены отрезки между концами растворов. Справа показаны синие области рис. 1b Li и др. Обе оценки предварительные.',ha='center',color=ink,fontsize=9.3)
    if '--record'in sys.argv:fig.savefig(D/'sections.png',dpi=180)
    plt.close(fig)
if __name__=='__main__':main()
