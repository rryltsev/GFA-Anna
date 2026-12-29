"""Speed ratios at 20 percent and exact distribution under uniform tie resolution."""
from pathlib import Path
from collections import Counter
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
p=Path(__file__).resolve().parent
def read(n):
    with (p/'tables'/(n+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
warm={(r['domain'],r['method'],r['reuse']):float(r['speedup']) for r in read('times') if r['pct']=='20'}
cold={(r['domain'],r['method']):float(r['speedup']) for r in read('fresh_times') if r['system']=='all'}
def series(d):
    return [warm[d,'H','new'],cold[d,'H'],warm[d,'H','features'],warm[d,'H','predictions']]
def fmt(x):return f'{x:.2f}'.replace('.',',')
ink='#1f3853';muted='#4a6075';green='#027a70';red='#b34c1e'
fig,(a,b)=plt.subplots(1,2,figsize=(14,5.8),gridspec_kw={'width_ratios':[1.14,1.]})
fig.subplots_adjust(top=.735,bottom=.24,left=.176,right=.97,wspace=.25)
fig.text(.039,.908,'Сколько времени экономит H перед Ward при отборе 20 %',color=ink,fontsize=18,weight='bold')
fig.text(.039,.835,'Слева сравнивается время расчёта на девяти системах. Справа показан разброс результата двух плавок на систему при равных баллах H.',color=muted,fontsize=10.7)
a.set_title('Отношение времени без фильтра к времени с H',loc='left',pad=14,color=ink,fontsize=11.6,weight='bold')
a.axvline(1,c=red,lw=1.3,ls='--',zorder=4)
for d,lab,offset,col in [('grid','9 сеток по 40 000 ячеек',-.17,green),('panel','120 составов R9',.17,'#608bb0')]:
    values=series(d)
    a.barh([j+offset for j in range(4)],values,height=.28,color=col,zorder=3,label=lab)
    for j,x in enumerate(values):a.text(x+.07,j+offset,fmt(x)+'×',va='center',color=ink,fontsize=9)
a.set_yticks(range(4),['Новые признаки','Новая JVM','Признаки готовы','Прогнозы готовы'])
a.set_ylim(3.55,-.55);a.set_xlim(0,5.7)
a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.45,-.13),fontsize=9,ncol=2)
a.grid(axis='x',lw=.6,c='#dce3eb')
b.set_title('Вероятность исхода при выборе среди равных',loc='left',pad=14,color=ink,fontsize=11.6,weight='bold')
dist=Counter()
for r in read('distribution'):
    if r['pct']=='20':dist[float(r['best_mm'])]+=float(r['probability'])
for x,h in sorted(dist.items()):
    b.bar(x,h*100,width=.059,color=green,zorder=3)
    b.text(x,h*100+1.2,fmt(100*h)+' %',ha='center',color=ink,fontsize=8.6)
b.set_xlim(2.07,3.28);b.set_ylim(0,max(dist.values())*116)
b.set_xticks(sorted(dist));b.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x)))
b.yaxis.set_major_formatter(FuncFormatter(lambda y,pos:f'{y:g} %'))
b.grid(axis='y',lw=.6,c='#dce3eb')
b.set_xlabel('Средний лучший диаметр, мм',color=muted,fontsize=10,labelpad=10)
for ax in (a,b):
    ax.spines[:].set_visible(False);ax.tick_params(length=0,labelcolor=muted,pad=6,labelsize=9)
fig.text(.039,.034,'Пунктир — одинаковое время расчёта. Значения меньше единицы означают замедление. Для R9 оставлено 29 составов, возможны 7 000 списков.',color=muted,fontsize=10)
fig.savefig(p/'costs.png',dpi=135)
