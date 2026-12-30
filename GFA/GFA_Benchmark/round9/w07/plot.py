"""Create the local research figure from the saved tables."""
from round9.w07.plane import D,np,pd,data
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
def draw():
    _,_,H,_,obs,x,y,*_=data()
    s=pd.read_csv(D/'moving.csv');pos=100*s.x.to_numpy()
    knots=pos[np.where(np.diff(s.part)>0)[0]]
    assert len(knots)==2
    green='#087a74';ink='#17364e';slate='#445e71';ochre='#c06915'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#cad5da','xtick.color':slate,'ytick.color':slate,'xtick.major.size':0,'ytick.major.size':0,'axes.spines.top':False,'axes.spines.right':False})
    fig=plt.figure(figsize=(12,5.35),dpi=125)
    fig.text(.063,.925,'Ca–Mg–Pd    /    Уточнение состава CaPd₂ и прогноз H15',fontsize=17,weight='bold')
    fig.text(.063,.863,'Фиксированные центры H   ·   доля кристаллов 15 %   ·   9 стержней Laws и др. (2017)',fontsize=11,color=slate)
    a=fig.add_axes((.064,.215,.453,.5));b=fig.add_axes((.615,.215,.358,.5))
    for ax in [a,b]:
        ax.set_axisbelow(True);ax.grid(axis='y',color='#e2ebec',lw=.9)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:('%g'%x).replace('.',',')))
    a.text(0,1.15,'Общий сдвиг оценки H15 − H, ат.%',transform=a.transAxes,weight='bold',fontsize=12)
    a.text(0,1.06,'Перемещается только одна точка на стороне Ca–Pd',transform=a.transAxes,color=slate)
    a.axvspan(72,pos.max(),color='#fcf1e2',zorder=-3)
    a.plot(pos,s['shift'],color=green,lw=2.75)
    for w in knots:
        a.axvline(w,ymax=.93,linestyle='--',color=slate,lw=1)
        a.text(w,.958,('%.3f'%w).replace('.',','),ha='center',transform=a.get_xaxis_transform(),fontsize=9)
    for w in [2/3,.70,.72]:
        row=s[np.isclose(s.x,w)].iloc[0]
        a.plot(100*w,row['shift'],'o',color=ink,ms=6)
        a.annotate(('%.3f'%row['shift']).replace('.',','),(100*w,row['shift']),xytext=(-3,-16),textcoords='offset points',ha='right')
    a.set(xlim=(65,pos.max()),ylim=(0,3.06),xticks=[65,66,67,68,69,70,71,72,73,74,75,76],yticks=[0,.5,1,1.5,2,2.5],xlabel='Содержание Pd в замещающей точке, ат.%')
    a.xaxis.labelpad=7
    b.text(0,1.15,'Измеренный Dmax, мм',transform=b.transAxes,weight='bold',fontsize=12)
    b.text(0,1.06,'Все добавления при сохранении CaPd дают те же ранги',transform=b.transAxes,color=slate,fontsize=9.4)
    b.axvspan(-.4,.4,color='#ebf6f4',zorder=-3)
    for k,v in enumerate([.675,.7,.725]):
        ix=np.where(np.isclose(x[:,1],v))[0];offsets=np.arange(len(ix))-(len(ix)-1)*.5
        for l,h in zip(ix,offsets):
            col=ochre if y[l]==np.max(y)else green if k==0 else ink
            b.scatter(k+.154*h,y[l],s=96,c=col,edgecolors='white',linewidths=1.1,zorder=3)
            b.text(k+.154*h,y[l]-.135,('%g'%(x[l,0]*100)).replace('.',','),ha='center',va='top',color=col,fontsize=9)
    b.text(0,2.82,'первые два',ha='center',color=green,weight='bold')
    b.text(1.13,3,'максимум',va='center',ha='left',color=ochre,weight='bold')
    b.set(xlim=(-.4,2.46),ylim=(.55,3.25),xticks=[0,1,2],xticklabels=['67,5','70','72,5'],yticks=[1,1.5,2,2.5,3],xlabel='Содержание Mg в сплаве, ат.%')
    b.xaxis.labelpad=7
    fig.text(.064,.053,'Штриховые линии разделяют наборы активных фаз. Область правее 72 % условна.',color=slate,fontsize=9)
    fig.text(.615,.053,'Числа у точек обозначают содержание Ca, ат.%.',color=slate,fontsize=9)
    fig.savefig(D/'CaMgPd.png',facecolor='white');plt.close(fig)
if __name__=='__main__':draw()
