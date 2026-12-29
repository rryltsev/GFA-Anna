"""System-weighted MAE and the role of variation within individual R9 systems."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
p=Path(__file__).resolve().parent
def rows(n):
    with (p/'tables'/(n+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
stats={r['model']:r for r in rows('summary') if r['variant']=='strict' and r['weight']=='system'}
per={(r['model'],r['system']):r for r in rows('by_system') if r['variant']=='strict'}
models=['delta','W14_margin','H','D05_Ward','RF']
systems=sorted({s for m,s in per})
ink='#183451';slate='#4b6078';green='#007a72';rust='#b44619'
fig,(a,b)=plt.subplots(1,2,figsize=(13.6,6),gridspec_kw={'width_ratios':[.95,1.05]})
fig.subplots_adjust(left=.115,right=.985,wspace=.31,top=.711,bottom=.226)
fig.text(.037,.91,'Какую часть выигрыша даёт различение составов одной системы',fontsize=17,weight='bold',color=ink)
fig.text(.037,.834,'R9, режим strict. Снижение MAE в миллиметрах, равные веса девяти систем. Положительное значение означает улучшение.',fontsize=11,color=slate)
def fmt(x):return f'{x:+.3f}'.replace('.',',').replace('-','−') if abs(x)>.0005 else '0'
a.set_title('Общий выигрыш и его составляющие',loc='left',pad=18,fontsize=12,weight='bold',color=ink)
for j,m in enumerate(models):
    row=stats[m]
    z=float(row['level_gain']);v=float(row['within_gain']);g=z+v
    a.barh(j-.13,z,.245,color='#94adc6',label='Средний прогноз системы' if not j else None,zorder=2)
    a.plot([z,g],[j+.16,j+.16],color=green if v>0 else rust,lw=3,zorder=3)
    a.plot([z,z],[j-.02,j+.16],color=slate,lw=.8,zorder=2)
    a.scatter(g,j+.16,c=green if v>0 else rust,s=40,zorder=3)
    a.text(max(z,g)+.012,j+.16,fmt(g),va='center',fontsize=10,color=ink)
a.set_xlim(0,.395);a.set_ylim(4.54,-.52)
a.set_yticks(range(5),['δ','W14_margin','H','Ward','RF'])
a.set_xticks([0,.1,.2,.3])
a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:format(x,'g').replace('.',',')))
a.grid(axis='x',c='#dfe5e9',lw=.75)
a.tick_params(length=0,pad=6,labelcolor=ink)
a.spines[:].set_visible(False)
a.text(0,-.225,'Полоса — переход от взвешенной медианы к среднему прогнозу.\nТочка — итог после учёта различий между составами.',transform=a.transAxes,color=slate,fontsize=9.4,linespacing=1.45)
b.set_title('Вклад различий внутри системы',loc='left',pad=18,color=ink,fontsize=12,weight='bold')
matrix=[[float(per[m,s]['within_gain']) for m in models] for s in systems]
from matplotlib.colors import LinearSegmentedColormap
cmap=LinearSegmentedColormap.from_list('balance',[rust,'#f3f6f7',green])
from matplotlib.colors import SymLogNorm
b.imshow(matrix,aspect='auto',cmap=cmap,norm=SymLogNorm(linthresh=.022,vmin=-.23,vmax=.23))
for i,row in enumerate(matrix):
    for j,x in enumerate(row):
        b.text(j,i,fmt(x),ha='center',va='center',fontsize=9.5,color='white' if abs(x)>.031 else ink)
b.set_yticks(range(len(systems)),systems);b.set_xticks(range(5),['δ','W14_margin','H','Ward','RF'])
b.tick_params(length=0,pad=7,labelcolor=ink,labelsize=9.5)
b.spines[:].set_visible(False)
for j in range(5):
    x=float(stats[models[j]]['within_gain'])
    b.text(j,9.87,fmt(x),ha='center',va='center',fontsize=10,weight='bold',color=green if x>0 else rust)
b.text(-.56,9.87,'Среднее',ha='right',va='center',fontsize=9.5,color=ink,weight='bold')
fig.text(.037,.028,'W14_margin — диагностическая адаптация. Для RF взят исходный лес из 500 деревьев. Значения округлены до 0,001 мм.',color=slate,fontsize=9.4)
fig.savefig(p/'levels.png',dpi=140)
