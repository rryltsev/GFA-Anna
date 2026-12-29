"""Render the paired Ward differences. Requires Matplotlib."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter,MaxNLocator
HERE=Path(__file__).resolve().parent
with (HERE/'tables/summary.csv').open(encoding='utf8') as f:
    stats={(r['case'],r['metric']):r for r in csv.DictReader(f)}
names={
    'all':'Все точки R9',
    'no_patent':'Патент Mg–Yb–Zn',
    'xrd':'Подпись XRD',
    'published':'Расхождение источников',
    'ten':'Оговорка о 10 мм',
    'boride':'Оговорка B–Co–W',
    'rounding':'Сумма 100,1 ат.%',
    'ho_range':'Ho = 50 ат.%',
    'ho_all':'Ho < 55 ат.%',
    'union':'Совместно (Ho = 50)',
    'union_no_patent':'То же + патент',
    'combined':'Совместно (Ho < 55)',
    'combined_no_patent':'То же + патент'
}
names.pop('all')
ink='#19324a'
blue='#086d78'
dark='#355268'
brown='#a74813'
fig,axes=plt.subplots(1,3,figsize=(13,7.1))
fig.subplots_adjust(top=.773,bottom=.19,left=.207,right=.976,wspace=.20)
fig.text(.035,.918,'Как меняется результат Ward при переобучении',fontsize=19,weight='bold',color=ink)
fig.text(.035,.858,'В каждой строке исключены указанные данные. По горизонтали — разность между повторным обучением и сохранённым прогнозом.',fontsize=10.7,color=dark)
fig.text(.035,.788,'Исключение',fontsize=11.5,weight='bold',color=ink)
for j,(ax,k,label,scale) in enumerate(zip(axes,['C','hit2','mae'],['C, п. п.','Hit@2, п. п.','MAE, мм'],[100,100,1])):
    ax.axvline(0,color='#8295a2',lw=1)
    for pos,c in enumerate(names):
        r=stats[c,k]
        lo,hi,m,b=[float(r[key])*scale for key in ('p05','p95','change_mean','original_change')]
        ax.plot([lo,hi],[pos,pos],lw=4,color='#a8cdcf',solid_capstyle='round')
        ax.scatter(m,pos,s=39,edgecolor='white',facecolor=blue,zorder=4)
        ax.scatter(b,pos-.17,s=36,edgecolor=brown,facecolor='white',lw=1.5,marker='D',zorder=5)
    ax.set_ylim(11.6,-.63)
    ax.set_yticks(range(12),list(names.values()) if not j else ['']*12)
    ax.set_title(label,color=ink,weight='bold',fontsize=11.5,pad=9)
    ax.margins(x=.07)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:format(x,'.3g').replace('.',',')))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5,symmetric=True))
    ax.tick_params(length=0,pad=7,labelcolor=dark,labelsize=10.3)
    ax.grid(axis='x',lw=.6,color='#e2e9ee')
    for gap in (7.5,9.5):ax.axhline(gap,lw=.8,color='#d8e1e9')
    for sp in ax.spines.values():sp.set_visible(False)
legend=[Line2D([],[],color='#a8cdcf',lw=4,label='5–95-й процентили по 4 060 тройкам'),
        Line2D([],[],ls='',marker='o',color=blue,ms=8,label='Среднее по тройкам'),
        Line2D([],[],ls='',marker='D',mec=brown,mew=1.4,mfc='white',ms=6.5,label='Исходная тройка LIT04')]
fig.legend(handles=legend,ncol=3,loc='lower center',bbox_to_anchor=(.50,.068),frameon=False,fontsize=10.6)
fig.text(.5,.035,'Для C и Hit@2 лучше правее нуля, для MAE — левее. Разброс отражает выбор состояний леса при фиксированной панели.',fontsize=10.3,ha='center',color=dark)
fig.savefig(HERE/'changes.png',dpi=145)
