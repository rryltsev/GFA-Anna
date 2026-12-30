"""Local illustration only. Numeric check is independent of this rendering."""
from round9.w08.variants import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
def main():
    register();m,r,H,t,obs,x,y,i,j,ref=inputs()
    vac=pd.read_csv(D/'vacancy.csv');proof=pd.read_csv(D/'vacancy_proof.csv')
    u,v=proof.loc[proof.part=='AV',['xlo','xhi']].values[0]
    dark='#182C43';muted='#485B70';accent='#087676';red='#B74322'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':dark,'xtick.color':muted,'ytick.color':muted,'axes.labelcolor':muted,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#C3CBD3'})
    fig=plt.figure(figsize=(12.4,6.4),facecolor='white');g=fig.add_gridspec(2,2,width_ratios=[1,1.17],wspace=.30,hspace=.44,left=.075,right=.966,top=.745,bottom=.215)
    left=fig.add_subplot(g[0,0]);below=fig.add_subplot(g[1,0]);right=fig.add_subplot(g[:,1])
    fig.text(.05,.916,'Al–C–La   /   Что различает H15 при 10 ат.% C',fontsize=18,fontweight='bold')
    fig.text(.05,.855,'При изменении доли La диаметр падает с 3 до 2 мм. Обе модели дают одинаковый балл всем пяти составам.',fontsize=11,color=muted)
    fig.text(.075,.782,'Пять опытов Zhang и соавт.',fontweight='bold',fontsize=12)
    fig.text(.492,.782,'Чувствительность к составу La₃AlCₓ',fontweight='bold',fontsize=12)
    fmt=FuncFormatter(lambda n,pos:('%g'%n).replace('.',',').replace('-','−'))
    for a in [left,below,right]:
        a.grid(axis='y',color='#DFE6EC',lw=.8);a.set_axisbelow(True)
        a.xaxis.set_major_formatter(fmt);a.yaxis.set_major_formatter(fmt)
    for a in [left,below]:a.set_xticks(100*x[:,2]);a.set_xlim(56.6,70.5)
    left.set_ylim(1.5,3.55);left.set_yticks([2,3]);left.set_ylabel('Dmax, мм')
    left.scatter(100*x[:,2],y,c=red,s=57,zorder=3)
    for X,Y in zip(100*x[:,2],y):left.text(X,Y+.20,str(int(Y)),ha='center',color=red,fontweight='bold',fontsize=10)
    below.set_ylim(-29.5,-24.8);below.set_yticks([-29,-27,-25]);below.set_ylabel('Балл');below.set_xlabel('La, ат.%')
    for field,label,c in [('H','H',dark),('structural_core','H15',accent)]:
        below.plot(100*x[:,2],ref[field],'o-',c=c,lw=2,ms=6)
        below.text(68,ref[field].iloc[-1],label,color=c,fontweight='bold',va='center')
    right.set_xlim(0,1);right.set_ylim(-30,-20);right.set_ylabel('Общий балл пяти сплавов')
    right.set_xlabel('Условное заполнение x')
    right.axvspan(u,v,color=accent,alpha=.07)
    for z in [u,v]:
        right.axvline(z,color=accent,alpha=.5,lw=1,ls=':')
        right.text(z,-20.7,('%.3f'%z).replace('.',','),ha='center',color=accent)
    right.axhline(ref.H.iloc[0],color=dark,ls='--',lw=1.25)
    right.text(.04,-25.37,'H',color=dark,fontweight='bold')
    right.plot(vac.x,vac.score,c=accent,lw=2.4)
    right.scatter([u,v,1],[vac.score.max(),vac.score.min(),vac.score.iloc[-1]],c=accent,s=33,zorder=3,clip_on=False)
    right.text(.58,-27.8,'H15',fontweight='bold',color=accent)
    right.text(.03,-29.55,'Ни в одной точке порядок не меняется',fontsize=9,color=muted)
    fig.text(.05,.073,'Справа меняется только одна условная координата фазы. Диапазон x не установлен экспериментально.',color=muted,fontsize=10)
    fig.text(.05,.035,'Источник данных   Zhang и др., Intermetallics (2014), табл. 1.   •   Два центра H, f = 0,15.   •   C = 0,5 и Hit@2 = 0,9 при равных баллах.',color=muted,fontsize=9)
    fig.savefig(D/'plateau.png',dpi=145)
if __name__=='__main__':main()
