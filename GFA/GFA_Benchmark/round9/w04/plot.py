"""Plot measured composition envelopes against conservative H15 bounds, at f=.15."""
from pathlib import Path as P
import os
os.environ['MPLCONFIGDIR']=str(P('../.mpl').resolve())
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
d=P('round9/w04');a=pd.read_csv(d/'mg_limits.csv');z=pd.read_csv(d/'mg_test.csv').dropna()
ink='#12334a';light='#4B6375';obs='#0C7C74';mod='#3D5EAD';org='#AA4D17'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':light,
'xtick.color':light,'ytick.color':light,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
fig=plt.figure(figsize=(11.55,5.95),dpi=137,facecolor='white')
fig.text(.045,.915,'Почему H и H15 дают один порядок в трёх системах',fontsize=17,fontweight='bold')
fig.text(.045,.854,'При f = 0,15 для каждого из двух элементов все сплавы лежат левее обоих расчётных центров.',fontsize=11)
ax=fig.add_axes([.216,.225,.595,.53]);ax.set(xlim=(0,66),ylim=(0,8.4))
ax.set_xticks(range(0,61,10))
ax.set_yticks([]);ax.tick_params(length=0,pad=7)
ax.grid(axis='x',color='#dee7ec',lw=.8)
ax.set_xlabel('Содержание указанного элемента, ат.%',labelpad=8)
ax.plot([],[],color=obs,lw=5,label='Испытанные составы')
ax.plot([],[],color=mod,lw=5,label='Общий интервал возможных координат центров')
ax.legend(ncol=2,bbox_to_anchor=(-.30,1.18),loc='upper left',frameon=False,fontsize=10.2,columnspacing=2.8,handlelength=2.0)
ax.text(68,8.03,'Зазор, ат.%',color=light,fontsize=10)
def fmt(x):return f'{x:.2f}'.replace('.',',')
for j,s in enumerate(z.system):
 g=a[(a.system==s)&(a.element!='Mg')]
 y=7.18-3*j
 ax.text(-18.8,y-.51,s.replace('-','–'),va='center',fontsize=11.5,fontweight='bold')
 for i,(key,q) in enumerate(g.groupby('element')):
  yy=y-i;low,high=100*min(q.xmin),100*max(q.xmax)
  L,H=100*min(q.lo),100*max(q.hi);assert L>high
  ax.text(-2.1,yy,key,va='center',ha='right',color=light,fontsize=10.5)
  ax.plot([low,high],[yy,yy],color=obs,lw=6,solid_capstyle='butt')
  ax.plot([L,H],[yy,yy],color=mod,lw=6,solid_capstyle='butt')
  ax.plot([high,L],[yy,yy],color=org,lw=1.4,ls='--')
  ax.text(73,yy,fmt(L-high),va='center',ha='right',color=org,fontweight='bold'if abs(L-high-float(z.iloc[j].margin_atpct))<1e-7 else 'normal',fontsize=10.7)
 if j<2:ax.axhline(y-2,color='#d8e1e7',lw=.85,xmin=-.283,xmax=1.17,clip_on=False)
fig.text(.045,.058,'Поэтому оценка отличается от минус доли Mg только на общую для системы константу. Жирным выделен меньший зазор.',color=light,fontsize=9.6)
fig.savefig(d/'intervals.png',dpi=137)
