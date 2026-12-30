"""Две иллюстрации по сохранённым прогнозам и результатам оценки."""
from common import BASE, read, ZR, XYZ, np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#193247'
muted='#465f72'
light='#d8e2e8'
teal='#007a72'
red='#c34329'
blue='#285aac'
ochre='#ffbf36'
purple='#913c89'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.edgecolor':light,
    'axes.labelcolor':ink,'text.color':ink,'xtick.color':muted,'ytick.color':muted,
    'mathtext.default':'regular','savefig.facecolor':'white','svg.hashsalt':'gfa'})
marks={
 'points':('Измерения','o','#738899','white',5,.6),
 'max':('Максимум серии','o',ochre,ink,9,1.1),
 'Gallego2':('Gallego, ранг 2','D','none',red,12,2),
 'Toop2':('Toop, ранг 2','o','none',purple,12,1.8),
 'Theta2':('Θ(H₀), ранг 2','x','none',teal,8,2.3),
 'P_HSS':('$P_{HSS}$','s',blue,'white',8,1),
 'Rc':('$R_c$','P','#7347a6','white',10,.9),
 'RF':('RF','^',ink,'white',10,.9)}

def mark(name,factor=1):
    label,s,fc,ec,size,lw=marks[name]
    return dict(label=label,marker=s,mfc=fc,mec=ec,ms=size*factor,mew=lw*factor,ls='none')
def draw(ax,pts,name,triangle):
    if not len(pts):
        return
    x,y,z=pts.T
    u,v=(y+z/2,z*np.sqrt(3)/2) if triangle else (x,z)
    ax.plot(u,v,**mark(name,.86 if triangle else 1.1),zorder=4+list(marks).index(name))

def triangles():
    points=read('data_audit.csv').query("id!='Wada01'")
    centers=read('predictions.csv').query("run=='base' and status=='ok'")
    fig=plt.figure(figsize=(15,8.6))
    fig.text(.045,.954,'Положение прогнозов в тройных системах',fontsize=21,weight='bold')
    fig.text(.045,.915,'Полные диаграммы составов с шагом сетки 1 ат. %. Внизу показаны составы вблизи экспериментальных максимумов.',fontsize=12,color=muted)
    handles=[Line2D([],[],**mark(name)) for name in marks]
    fig.legend(handles=handles,ncol=8,loc='center',bbox_to_anchor=(.50,.868),frameon=False,
               columnspacing=1.5,handletextpad=.3,fontsize=11)
    # Зум в физических координатах Zr,Al. Угол прямой, оси независимы.
    zoom=[((49.5,69.5),(6.7,25.3),[50,54,58,62,66],[8,12,16,20,24]),
          ((50,59.5),(14.3,20.1),[51,53,55,57,59],[15,16,17,18,19,20]),
          ((40.5,52.5),(.3,11.1),[42,44,46,48,50,52],[2,4,6,8,10])]
    for j,s in enumerate(ZR):
        left=.055+.322*j
        ax=fig.add_axes([left-.01,.424,.286,.355])
        ax.set(xlim=(-5,105),ylim=(-7,94),aspect='equal')
        ax.set_axis_off()
        h=50*np.sqrt(3)
        for q in [.2,.4,.6,.8]:
            ax.plot([50*q,100-50*q],[h*q,h*q],color=light,lw=.9)
            ax.plot([100*q,50+50*q],[0,(1-q)*h],color=light,lw=.9)
            ax.plot([100*q,50*q],[0,q*h],color=light,lw=.9)
            ax.text(q*100,-2.9,f'{q*100:.0f}',fontsize=9,va='top',ha='center',color=muted)
            ax.text(50*q-2,h*q,f'{100-100*q:.0f}',fontsize=9,va='center',ha='right',color=muted)
            ax.text(100-50*q+2,h*q,f'{q*100:.0f}',fontsize=9,va='center',ha='left',color=muted)
        ax.plot([0,100,50,0],[0,0,h,0],color=muted,lw=1.25)
        for x,y,lab in [(0,-4.8,'Zr'),(100,-4.8,s),(50,h+4.6,'Al')]:
            ax.text(x,y,lab,weight='bold',fontsize=11,ha='center',va='center')
        t=points[points.system==s]
        f=centers[centers.system==s]
        subtitle=['36 составов','8 составов','1 опорная точка'][j]
        fig.text(left+.133,.798,'Zr–'+s+'–Al',ha='center',fontsize=15,weight='bold')
        fig.text(left+.133,.389,subtitle+'    /    '+f'{t.mm.max():g} мм',ha='center',
                 fontsize=12,weight='bold',color=muted)
        zoomax=fig.add_axes([left,.137,.266,.216])
        xl,yl,xt,yt=zoom[j]
        zoomax.set(xlim=xl,ylim=yl,xticks=xt,yticks=yt,xlabel='Zr, ат. %',ylabel='Al, ат. %')
        zoomax.tick_params(length=0,pad=5,labelsize=10)
        zoomax.grid(color=light,lw=.7)
        zoomax.set_axisbelow(True)
        for a,tri in [(ax,True),(zoomax,False)]:
            draw(a,t.loc[~t.best,XYZ].values,'points',tri)
            draw(a,t.loc[t.best,XYZ].values,'max',tri)
            for name in list(marks)[2:]:
                draw(a,f.loc[f.model==name,XYZ].values,name,tri)
    fig.text(.045,.033,'В системе с Co прогноз Gallego совпадает с одним из двух максимумов. Для Cu показана только точка, подтверждённая у Zhou.',color=muted,fontsize=11)
    fig.savefig(BASE/'fig1_compositions.png',dpi=225)
    plt.close(fig)

def value(x):
    return f'{x:.2f}'.rstrip('0').rstrip('.').replace('.',',')
def losses():
    data=read('metrics.csv').query("task=='B' and run=='base' and rule=='direct'")
    methods=[('Gallego2','Gallego, ранг 2'),('Toop2','Toop, ранг 2'),('Theta2','Θ(H₀), ранг 2'),
             ('Theta1','Θ(H₀), ранг 1'),('P_HSS','$P_{HSS}$'),('P_HS','$P_{HS}$'),('H','H₀'),
             ('Rc','Gabski, $R_c$'),('RF','Случайный лес'),('Table_PHSS','$P_{HSS}$ из таблиц'),
             ('Medoid','Медоид'),('Random','Случайный выбор')]
    fig=plt.figure(figsize=(15,8.3))
    fig.text(.034,.941,'Потеря критического диаметра за одну и три попытки',fontsize=21,weight='bold')
    fig.text(.034,.888,'Из максимума серии вычитается лучший диаметр среди выбранных плавок. Нулевая потеря означает попадание в максимум.',fontsize=12,color=muted)
    for left,k,label,color,marker in [(.035,1,'Одна плавка',red,'o'),(.20,3,'Три плавки',teal,'s')]:
        fig.add_artist(Line2D([left+.005],[.831],marker=marker,color=color,ls='none',
                              ms=8,transform=fig.transFigure))
        fig.text(left+.02,.831,label,color=color,va='center',fontsize=12,weight='bold')
    fig.text(.37,.831,'Пустая точка обозначает открытую границу интервала, закрашенная — включённую.',fontsize=11,va='center',color=muted)
    for col,(s,title,limit,ticks) in enumerate([('Ni','Zr–Ni–Al',15,[0,3,6,9,12,15]),
                                               ('Co','Zr–Co–Al',5,[0,1,2,3,4,5]),
                                               ('Mg','Mg–Cu–Gd',5,[0,1,2,3,4,5])]):
        left=.18+col*.28
        ax=fig.add_axes([left,.16,.24,.563])
        tab=data[data.system==s].set_index(['model','k'])
        ax.set_title(title+f'    /    {data[data.system==s].D_star.iat[0]:g} мм',weight='bold',fontsize=14,pad=12)
        ax.set(xlim=(-.06*limit,1.2*limit),ylim=(len(methods)-.5,-.5),xticks=ticks,yticks=range(len(methods)))
        ax.tick_params(length=0,pad=7,labelsize=11)
        ax.set_yticklabels([m[1] for m in methods] if not col else ['']*len(methods))
        for i in [0,2,4]:
            ax.get_yticklabels()[i].set_weight('bold')
            ax.get_yticklabels()[i].set_color(ink)
        for side in ax.spines.values():
            side.set_visible(False)
        for i,(method,label) in enumerate(methods):
            if not i%2:
                ax.axhspan(i-.5,i+.5,color='#f1f5f8',zorder=-2,lw=0)
            if (method,1) not in tab.index:
                ax.text(.48*limit,i,'—',va='center',ha='center',color=muted,fontsize=12)
                continue
            for k,y,color,sym in [(1,i-.195,red,'o'),(3,i+.195,teal,'s')]:
                row=tab.loc[method,k]
                a,b=row.loss_lower,row.loss_upper
                txt=value(b)
                if row.censored:
                    ax.plot([a,b],[y,y],lw=2.3,color=color,zorder=3)
                    ax.plot(a,y,marker=sym,mfc='white',mec=color,mew=1.3,ms=6.3,zorder=4)
                    txt='('+value(a)+'; '+value(b)+']'
                ax.plot(b,y,marker=sym,mec=color,mfc=color,ms=5.8,zorder=5)
                xpos=b+limit*.05
                align='left'
                if row.censored and b>limit*.8:
                    xpos=a-limit*.05
                    align='right'
                ax.text(xpos,y,txt,ha=align,va='center',color=color,fontsize=9.6,weight='bold')
        ax.grid(axis='x',color=light,lw=.85,zorder=-1)
        ax.set_xlabel('ΔD, мм',labelpad=5)
        for y in [2.5,9.5]:
            ax.axhline(y,color='#c0ced8',lw=1.05)
    fig.text(.034,.040,'Ранжирование по собственному индексу или расстоянию до точки Θ. При равенстве оценок показаны средние. Шкалы панелей различаются.',fontsize=11,color=muted)
    fig.savefig(BASE/'fig2_loss.png',dpi=225)
    plt.close(fig)

def plot():
    triangles()
    losses()
if __name__=='__main__':
    plot()
