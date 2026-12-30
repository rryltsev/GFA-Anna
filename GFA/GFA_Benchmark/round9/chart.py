from pathlib import Path
import os
P=Path('round9/ho')
os.environ['MPLCONFIGDIR']=str(Path('../.mpl').resolve())
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':'#192F3C','axes.labelcolor':'#192F3C','xtick.color':'#435D68','ytick.color':'#435D68'})
h=pd.read_csv(P/'summary.csv')
a=pd.read_csv(P/'range.csv')
q=a[(a.nodes==1)&(a.inside)]
f=plt.figure(figsize=(11.2,5.1),dpi=135,facecolor='white')
g=f.add_gridspec(1,2,left=.17,right=.965,top=.724,bottom=.257,wspace=.26,width_ratios=[.97,1.06])
l,r=[f.add_subplot(z) for z in g]
f.text(.035,.90,'Как структурные данные меняют H15 в Al–Co–Ho',weight='bold',fontsize=18)
f.text(.035,.835,'17 составов  /  108 пар с разным Dmax  /  f = 0,15  /  большее значение C означает более точное ранжирование',fontsize=10.4)
ink='#142D42';blue='#20647F';green='#007769';gold='#A34B1C'
for ax in (l,r):
    for s in ('right','top','left','bottom'):ax.spines[s].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.set_axisbelow(True)
fmt=FuncFormatter(lambda v,pos:f'{v:.2f}'.replace('.',','))
l.set_title('Изменение реестра',loc='left',weight='bold',pad=12,fontsize=12)
l.grid(axis='x',color='#e0e7eb');l.set_xlim(.54,.885);l.set_ylim(-.6,5.6)
l.set_xticks([.55,.60,.65,.70,.75,.80,.85]);l.xaxis.set_major_formatter(fmt)
vals=[h.C[0],.6990740740740741,h.C[1],h.C[2],h.C[4],h.C[15]]
l.set_yticks(range(5,-1,-1),['H15, исходный','H без коррекции','+ Ho₁₀CoAl₃','+ Ho₁₄Co₃Al₃','+ Ho₆Co₂Al','+ все четыре'])
for k,(v,col) in enumerate(zip(vals,[ink,gold,blue,blue,green,green])):
    y=5-k;l.hlines(y,.54,v,color=col,lw=2,alpha=.5);l.scatter(v,y,c=col,s=44)
    l.text(v+.012,y,f'{v:.3f}'.replace('.',','),va='center',fontsize=10,color=col,weight='bold')
l.set_xlabel('Согласованность C',labelpad=8)
r.set_title('Замещение в Ho₆Co₂₊ₓAl₁₋ₓ',loc='left',weight='bold',pad=12,fontsize=12)
r.grid(axis='y',color='#e0e7eb')
r.set_xlim(-.115,.45);r.set_ylim(.565,.82);r.set_yticks([.6,.65,.7,.75,.8]);r.yaxis.set_major_formatter(fmt)
r.set_xticks([-.10,0,.1,.2,.3,.44]);r.xaxis.set_major_formatter(fmt)
r.axhline(h.C[0],color=ink,ls='--',lw=1.2)
r.axhline(vals[1],color=gold,ls='--',lw=1.2)
r.text(.435,h.C[0]+.007,'H15, исходный',color=ink,ha='right')
r.text(.435,vals[1]+.007,'H без коррекции',color=gold,ha='right')
r.plot(q.start,q.C,marker='o',lw=1,ms=2.6,color=green)
r.scatter([0],[h.C[15]],marker='o',s=75,color=green,edgecolors='white',zorder=9)
r.set_xlabel('Параметр замещения x',labelpad=8)
f.text(.035,.083,'На рисунке статьи виден только угол Ho. Диапазон x оценён графически. В каждом расчёте справа изменена одна координата.',fontsize=9.5)
f.text(.035,.036,'При всех проверенных x экспериментальный лидер с Dmax = 7 мм остаётся за пределами первых двух рекомендаций.',fontsize=9.5,weight='bold',color=ink)
f.savefig(P/'Al-Co-Ho.png',dpi=135,facecolor='white')
