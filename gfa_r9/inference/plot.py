"""Plot the two paired bootstrap estimates for selected strict comparisons."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter,MaxNLocator
from matplotlib.lines import Line2D
HERE=Path(__file__).resolve().parent
with (HERE/'tables/paired.csv').open(encoding='utf8') as f:
    data={(r['other'],r['metric'],r['unit']):r for r in csv.DictReader(f) if r['variant']=='strict' and r['reference']=='H'}
models=[('D05_Ward','Ward 2018'),('D20_multi','D20_multi'),('X20_RF','X20_RF'),('delta','δ'),('RF','RF исходный'),
        ('negP','−P'),('B_delta_Hmix','B'),('Median','Медиана')]
ink='#142e45'
navy='#374f64'
palette=['#007874','#b3531a']
fig,axes=plt.subplots(1,3,figsize=(13.5,7.2))
fig.subplots_adjust(left=.146,right=.968,top=.765,bottom=.215,wspace=.22)
fig.text(.033,.915,'Насколько H отличается от других методов на R9',fontsize=19,color=ink,weight='bold')
fig.text(.033,.854,'Парные разности в режиме strict. Правее нуля — преимущество H. Горизонтальные отрезки показывают 95%-е интервалы.',fontsize=11.4,color=navy)
fig.text(.033,.783,'Соперник H',fontsize=11.3,color=ink,weight='bold')
for j,(ax,key,title) in enumerate(zip(axes,('C','hit2','mae'),('Прирост C, п. п.','Прирост Hit@2, п. п.','Снижение MAE, мм'))):
    scale=1 if key=='mae' else 100
    ax.axvline(0,color='#667f92',lw=1.1)
    for i,(m,label) in enumerate(models):
        if i%2==0:ax.axhspan(i-.48,i+.48,color='#f0f5f7',zorder=-2)
        for h,unit in enumerate(('system','source_group')):
            r=data[m,key,unit]
            x,lo,hi=[scale*float(r[k]) for k in ('effect','lo','hi')]
            color=palette[h]
            y=i+(h-.5)*.32
            ax.plot([lo,hi],[y,y],color=color,lw=1.65,solid_capstyle='round',zorder=2)
            ax.scatter(x,y,c=color,s=45,marker=['o','D'][h],edgecolors='white',linewidths=.8,zorder=3)
    ax.set_title(title,fontsize=11.3,color=ink,weight='bold',pad=10)
    ax.set_ylim(len(models)-.4,-.55)
    ax.set_yticks(range(len(models)),[n for _,n in models] if j==0 else ['']*len(models))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:format(x,'.3g').replace('.',',')))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.margins(x=.05)
    ax.tick_params(length=0,labelcolor=navy,labelsize=10.7,pad=7)
    ax.grid(axis='x',color='#d9e4eb',lw=.6,zorder=-1)
    for spine in ax.spines.values():spine.set_visible(False)
legend=[Line2D([],[],marker=m,color=palette[i],lw=1.65,ms=6,label=t) for i,(m,t) in
        enumerate([('o','Равные веса девяти систем'),('D','Равные веса семи источников')])]
fig.legend(handles=legend,ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.51,.087),fontsize=11)
fig.text(.5,.046,'Интервалы рассчитаны по отдельности при фиксированных прогнозах. Три системы Laws входят в один блок источника.',fontsize=10.8,ha='center',color=navy)
fig.savefig(HERE/'paired.png',dpi=139)
