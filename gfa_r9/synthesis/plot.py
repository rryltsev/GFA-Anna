"""Paired objectives for full-diameter strict variants at equal system weights."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
HERE=Path(__file__).resolve().parent
def read(key):
    with (HERE/'tables'/(key+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
points={r['model_id']:r for r in read('comparisons') if r['weight']=='system' and r['omit']==''}
assert len(points)==73
ink='#162e49';muted='#405b72';green='#08766f';red='#ae511e';grey='#879bab'
def num(x,_):return format(x,'.3g').replace('-', '−').replace('.',',')
fig,axes=plt.subplots(1,2,figsize=(13.3,6.9),gridspec_kw=dict(width_ratios=[1,1.1]))
fig.subplots_adjust(left=.077,right=.977,wspace=.235,top=.753,bottom=.241)
fig.text(.034,.913,'Какие варианты одновременно проходят две проверки',fontsize=18,weight='bold',color=ink)
fig.text(.034,.85,'Каждая точка — один из 73 полных прогнозов в режиме strict. Меньшая ошибка и лучший результат двух плавок лежат в зелёной области.',fontsize=10.6,color=muted)
for j,ax in enumerate(axes):
    def xy(m):
        r=points[m]
        return float(r['better_pair_vs_random_mm']),float(r['lower_mae_vs_H_mm'])
    ax.set_xlim(*[(-1.44,.61),(-.37,.55)][j])
    ax.set_ylim(*[(-2.42,.49),(-.355,.236)][j])
    ax.fill_between([0,1],0,1,color='#def0e8',zorder=0)
    ax.axhline(0,lw=1.1,color='#52718a')
    ax.axvline(0,lw=1.1,color='#52718a')
    ax.set_title(['Вся панель','Увеличенный фрагмент'][j],weight='bold',color=ink,fontsize=11.5,pad=11)
    ax.grid(color='#e8edf1',lw=.75)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_formatter(FuncFormatter(num))
    ax.yaxis.set_major_formatter(FuncFormatter(num))
    ax.tick_params(length=0,labelcolor=muted,pad=6,labelsize=9.5)
    ax.set_xlabel('Выигрыш относительно случайной пары, мм',color=ink,fontsize=10.5,labelpad=8)
    ax.set_ylabel('Снижение MAE относительно H, мм',color=ink,fontsize=10.5,labelpad=6)
    for sp in ax.spines.values():sp.set_visible(False)
    for m,r in points.items():
        key=2 if r['gate']!='eligible' else (0 if r['role']=='literature' else 1)
        ax.scatter(*xy(m),c=[green,grey,red][key],s=[42,30,45][key],marker=['o','s','^'][key],
                   edgecolors='white',lw=.65,alpha=.96,zorder=3)
    labels=[{'M13_CBNN':(-1.14,-.90),'Z22_CNN':(-.39,-2.02),'X20_RF':(.24,-1.27),'M09_RF16':(-.60,-.81)},
            {'H':(-.34,.045),'D05_Ward':(-.35,-.105),'D20_multi':(.246,-.225),'delta':(.225,.179),
             'M10_RF':(.186,.061),'W14_margin':(-.16,.153),'M12_random22':(.27,-.125)}][j]
    for m,t in labels.items():
        color=red if m=='W14_margin' else ink
        ax.annotate({'D05_Ward':'Ward','delta':'δ','Z22_CNN':'Z22_CNN / Z22_all'}.get(m,m),xy(m),xytext=t,
                    fontsize=9.25,color=color,weight='bold',arrowprops=dict(arrowstyle='-',lw=.85,color=muted,shrinkB=3),
                    bbox=dict(facecolor='white',alpha=.86,pad=1,edgecolor='none'),zorder=4)
legend=[Line2D([],[],ls='',marker=m,color=c,ms=7,label=lab) for m,c,lab in
        [('o',green,'Литературные варианты (30)'),('s',grey,'Контроли, компоненты и методы проекта (40)'),('^',red,'Оговорки и повтор метрик (3)')]]
fig.legend(handles=legend,ncol=3,loc='lower center',bbox_to_anchor=(.5,.071),frameon=False,fontsize=10)
fig.text(.5,.042,'Системы имеют равный вес. Совпадающие точки накладываются. Выполнение двух условий на R9 не гарантирует перенос на новые системы.',ha='center',fontsize=10,color=muted)
fig.savefig(HERE/'objectives.png',dpi=134)
