"""Visual comparison of conditional forecasts on the same measured R9 systems."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

p=Path(__file__).resolve().parent
with (p/'tables/systems.csv').open(encoding='utf8') as file:
    data={(r['variant'],r['system'],r['model']):r for r in csv.DictReader(file) if r['rep']=='0'}
systems=sorted({s for v,s,m in data},key=lambda s:(-float(data['strict',s,'X21_C']['frequency']),s))
ink='#142e47';blue='#51677e';red='#b84d18';teal='#047570'
fig,axes=plt.subplots(1,2,figsize=(13.5,6.4),sharey=True)
fig.subplots_adjust(left=.186,right=.98,top=.752,bottom=.214,wspace=.075)
fig.text(.036,.92,'Какие системы X21_C считает перспективными',color=ink,fontsize=18,weight='bold')
fig.text(.036,.858,'Частота Dmax ≥ 5 мм среди составов с Dmax ≥ 1 мм. Слева от графиков — число крупных диаметров и размер серии.',color=blue,fontsize=11)
for j,(ax,v,title) in enumerate(zip(axes,('strict','blocked'),('strict · без тестового источника','blocked · внешнее обучение'))):
    ax.axhspan(-.5,1.5,color='#fcf5ed')
    ax.set_xlim(-.025,.73)
    ax.set_ylim(len(systems)-.5,-.5)
    ax.set_xticks([i/10 for i in range(8)])
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
    ax.set_title(title,color=ink,fontsize=12,weight='bold',loc='left',pad=12)
    ax.axvline(.5,color='#9b887a',ls='--',lw=1.1,zorder=2)
    ax.grid(axis='x',color='#d9e1e6',linewidth=.6)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelcolor=ink)
    labels=[]
    for i,s in enumerate(systems):
        r=data[v,s,'X21_C']
        labels.append(f"{s}     {r['positive']}/{r['n']}")
        ax.plot([float(r[k]) for k in ('min_p','max_p')],[i,i],color='#91c6c2',lw=4,solid_capstyle='round')
        ax.scatter(float(r['mean_p']),i,s=48,color=teal,zorder=4)
        ax.scatter(float(r['frequency']),i-.18,s=42,marker='D',edgecolors=red,facecolors='white',lw=1.6,zorder=4)
        ax.scatter(float(data[v,s,'row_rate']['mean_p']),i+.17,s=48,marker='|',color=ink,lw=2.4,zorder=4)
    ax.set_yticks(range(len(labels)),labels)
fig.legend(handles=[Line2D([],[],color=red,marker='D',mfc='white',ls='',label='Измеренная доля'),
                    Line2D([],[],color='#91c6c2',lw=3,marker='o',mec=teal,mfc=teal,label='Средний прогноз и размах'),
                    Line2D([],[],color=ink,marker='|',mew=2.5,ms=10,ls='',label='Частота в обучении'),
                    Line2D([],[],color='#9b887a',ls='--',label='Порог 50 %')],
           loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.51,.062),fontsize=10.5)
fig.text(.036,.025,'Исходная тройка состояний. Отрезок показывает минимум и максимум прогноза в серии. Доля измерений относится только к исследованным составам.',color=blue,fontsize=9.3)
fig.savefig(p/'probability.png',dpi=135)
