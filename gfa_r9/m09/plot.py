"""Plot matched label experiments on the four strict R9 systems."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

base=Path(__file__).resolve().parent
with (base/'tables/by_system.csv').open(encoding='utf-8') as f:
    d={(r['group'],r['mode']):r for r in csv.DictReader(f) if r['variant']=='strict'}
systems=sorted({s for s,m in d})
ink='#17324a';grey='#506575';amber='#b75320';blue='#33668b';green='#087970'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':ink})
fig,(a,b)=plt.subplots(1,2,figsize=(11.2,5.7),gridspec_kw={'width_ratios':[1.35,1]})
fig.subplots_adjust(left=.145,right=.96,top=.735,bottom=.248,wspace=.14)
fig.text(.045,.91,'M09 на четырёх системах с общей парой Mg-Yb',fontsize=18,weight='bold')
fig.text(.046,.85,'R9   /   strict      •      64 состава      •      48 повторов с сохранением числа строк и каждого Dmax',color=grey)
for ax,k,title in ((a,'mae','Средняя абсолютная ошибка, мм'),(b,'best2','Лучший диаметр двух проб, мм')):
    ax.set_title(title,loc='left',pad=10,fontsize=12,weight='bold',color=ink)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7);ax.set_ylim(3.5,-.5)
    ax.grid(axis='x',color='#dce6e9',linewidth=.75);ax.set_axisbelow(True)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda n,_:format(n,'g').replace('.',',')))
    for i,s in enumerate(systems):
        if i%2==0:ax.axhspan(i-.48,i+.48,color='#f2f5f7',zorder=-1)
        x=d[s,'match100']
        ax.plot([float(x[k+u]) for u in ('_min','_max')],[i,i],linewidth=3,color=green,alpha=.43)
        for mode,shift,clr,mark,label in [('pruned',-.21,amber,'s','Без пары Mg-Yb'),('match100',0,green,'o','Замены при равном Dmax'),('full',.21,blue,'D','Полное обучение')]:
            ax.scatter(float(d[s,mode][k]),i+shift,color=clr,marker=mark,s=49,zorder=4,label=label if i==0 else '')
a.set_xlim(0,3.75);a.set_xticks([0,.5,1,1.5,2,2.5,3,3.5])
a.set_yticks(range(4),systems)
b.set_yticks([]);b.set_xlim(.84,3.66);b.set_xticks([1,1.5,2,2.5,3,3.5])
fig.legend(*a.get_legend_handles_labels(),ncol=3,loc='lower center',bbox_to_anchor=(.5,.09),frameon=False)
fig.text(.046,.045,'Зелёная точка — среднее по повторам. Отрезок показывает диапазон от минимума до максимума.',fontsize=10,color=grey)
fig.savefig(base/'matched.png',dpi=140,facecolor='white')
