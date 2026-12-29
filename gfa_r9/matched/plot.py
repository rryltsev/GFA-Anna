"""R9 diagnostic plot. Run after evaluate.py."""
import csv,statistics as st
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
p=Path(__file__).resolve().parent
def data(n):
    with (p/'tables'/(n+'.csv')).open(encoding='utf8') as h:return list(csv.DictReader(h))
def num(x):return f'{x:.3f}'.replace('.',',')
navy='#213d57';teal='#007772';gold='#af4a16';gray='#526a7c'
fig,(a,b)=plt.subplots(1,2,figsize=(13.7,5.7),gridspec_kw={'width_ratios':[1,1.07]})
fig.subplots_adjust(left=.117,right=.975,wspace=.48,bottom=.21,top=.706)
fig.text(.035,.906,'Ward на R9. Как меняется ошибка прогноза диаметра',weight='bold',fontsize=18,color=navy)
fig.text(.035,.833,'Средняя абсолютная ошибка, мм. Девять систем имеют равный вес. Меньше — лучше.',fontsize=11,color=gray)
def style(ax,n,names,limits,title):
    ax.set_title(title,loc='left',weight='bold',color=navy,fontsize=12,pad=13)
    ax.set_yticks(range(n),names)
    ax.set_ylim(n-.48,-.5)
    ax.set_xlim(*limits)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda z,pos:format(z,'g').replace('.',',')))
    ax.tick_params(length=0,pad=8,labelsize=10,color=gray,labelcolor=navy)
    ax.grid(axis='x',c='#dfe5e9',lw=.7)
    for sp in ax.spines.values():sp.set_visible(False)
rows=[r for r in data('runs') if r['weight']=='system']
def main(m,c):return [float(r['mae']) for r in rows if r['model']==m and r['case']==c]
style(a,5,['Ward','RF_base','RF_BPH','H','Медиана'],(.97,2.86),'Объём обучения и состав выборки')
for i,m in enumerate(['D05_Ward','RF_base','RF_BPH','H','Median']):
    for j,(case,col) in enumerate(zip(['strict','strict41','blocked'],[navy,teal,gold])):
        vals=main(m,case);avg=st.fmean(vals)
        y=i+(j-1)*.215
        if len(vals)>1:a.plot([min(vals),max(vals)],[y,y],lw=3,c=col,alpha=.36)
        a.scatter(avg,y,s=49,c=col,zorder=4)
        if i==0:a.text(max(vals)+.05,y,num(avg),va='center',color=col,fontsize=9)
legend=[Line2D([],[],marker='o',ls='',ms=7,c=col,label=label) for col,label in [(navy,'strict'),(teal,'strict, 41'),(gold,'blocked, 41')]]
a.legend(handles=legend,ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.124),fontsize=10,columnspacing=1.25)
style(b,4,['Все 41','Без Cu-P-Pt','Без La-Mg-Ni','Предел 2,5 мм'],(.65,7.43),'Только Ward, внешнее обучение')
for i,c in enumerate(['blocked','drop_Cu35','drop_La35','clip_Cu41']):
    vals=[float(r['mae']) for r in data('sensitivity') if r['case']==c]
    b.scatter(vals,[i+(j-4.5)*.05 for j in range(10)],s=25,alpha=.62,color=teal,edgecolors='none',zorder=3)
    b.scatter(main('D05_Ward',c),i,s=60,marker='D',facecolor='white',edgecolor=navy,lw=1.5,zorder=4)
    b.text(max(vals)+.17,i,num(st.fmean(vals)),va='center',color=teal,weight='bold',fontsize=10)
b.legend(handles=[Line2D([],[],ls='',marker='D',mfc='white',mec=navy,label='Исходная тройка'),
                  Line2D([],[],ls='',marker='o',color=teal,label='Новые тройки')],ncol=2,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.124))
fig.text(.035,.018,'Слева отрезки показывают размах 20 подвыборок. Справа числа дают среднее по 10 новым тройкам начальных состояний.',color=gray,fontsize=10)
fig.savefig(p/'matched.png',dpi=140)
