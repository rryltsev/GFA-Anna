"""Figures from verified numeric tables. No web and no new parameter selection."""
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
from round9.w13.common import *
import io
navy='#162E46';teal='#007868';red='#AE421F';fog='#DDF2EB';muted='#466074'
mpl.rcParams.update({'font.size':11.5,'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':'#AABAC4','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.color':muted,'ytick.color':muted,'xtick.major.size':0,'ytick.major.size':0,'xtick.major.pad':6,'ytick.major.pad':6,'axes.axisbelow':True,'axes.titleweight':'bold'})
def dec(n):
    return FuncFormatter(lambda x,pos:f'{x:.{n}f}'.replace('.',','))
def savepic(fig,name,record):
    buf=io.BytesIO();fig.savefig(buf,format='png',dpi=165,facecolor='white')
    p=D/(name+'.png')
    if record:p.write_bytes(buf.getvalue())
    assert p.read_bytes()==buf.getvalue()
    plt.close(fig)
def reach(record):
    data=get('rank_intervals').query("set=='vertices'")
    a=get('envelope').set_index('set').loc['core']
    b=get('removals').set_index('variant').loc['core']
    fig,(ax,bx)=plt.subplots(2,1,figsize=(11,6.35),sharex=True,gridspec_kw={'height_ratios':[2,1]})
    fig.subplots_adjust(left=.123,right=.963,hspace=.24,top=.745,bottom=.185)
    fig.text(.033,.929,'B–Co–W    /    H15    /    17 СОСТАВОВ    /    82 ПАРЫ',weight='bold',color=teal,fontsize=11)
    fig.text(.033,.858,'Даже при произвольном добавлении фаз C ниже 0,5',weight='bold',fontsize=19)
    fig.text(.033,.797,'Зелёная полоса показывает достижимые значения при сохранении основных 15 координат.',fontsize=12)
    for q,k,label in [(ax,'C','C'),(bx,'hit2','Hit@2')]:
        q.axvspan(100*a.low,100*a.high,facecolor=fog,zorder=0)
        q.axvline(27,color=red,linestyle=':',linewidth=1.6)
        q.axvline(100*b.W1,color=teal,linewidth=1.6,linestyle='--')
        q.grid(axis='y',color='#D8E2E6',linewidth=.7)
        q.set_ylabel(label,rotation=0,ha='left',va='center',weight='bold')
        q.yaxis.set_label_coords(-.113,.54)
        for r in data.to_dict('records'):
            if r['interval']=='open':
                q.plot([100*r['left'],100*r['right']],[r[k]]*2,color=navy,lw=2.6,solid_capstyle='butt')
            else:q.scatter(r['W']*100,r[k],s=47,zorder=3,ec='white',lw=1.1,color=navy)
    ax.axhline(.5,ls='--',lw=1,color=muted)
    ax.set_yticks([.40,.425,.45,.475,.50]);ax.set_ylim(.385,.514);ax.yaxis.set_major_formatter(dec(3))
    ax.set_xlim(19.06,29.44);ax.text(23.96,.495,'Основной список',color=teal,fontsize=10.5,va='top')
    ax.text(27.5,.491,'40 / 82',ha='center',weight='bold',fontsize=11)
    bx.set_ylim(-.10,.65);bx.set_yticks([.0,.25,.50]);bx.yaxis.set_major_formatter(dec(2))
    bx.text(26.87,.41,'Порог попадания',ha='right',color=red,fontsize=10.5)
    bx.set_xticks(np.arange(20,30));bx.set_xlabel('Вольфрам в первом остаточном составе, ат.%',labelpad=9)
    fig.text(.033,.034,'Точки учитывают равные прогнозы. Отрезки между ними показывают результат на открытых интервалах.',fontsize=10.5,color=muted)
    savepic(fig,'reach',record)
def refits(record):
    t=get('sensitivity').pivot(index='case',columns='method',values='C')
    a=t.RF;b=t.RF_retrain;dif=b-a
    labels=['Все данные','Cu–Mg–Yb','Ce–Cu–Ga','Al–C–La','Al–Co–Ho','B–Co–W','Три системы Laws','Mg–Yb–Zn, патент','Две точки рис. 4']
    fig,ax=plt.subplots(figsize=(10.3,6.1))
    fig.subplots_adjust(left=.253,right=.881,top=.724,bottom=.164)
    fig.text(.044,.923,'СЛУЧАЙНЫЙ ЛЕС    /    7 ПЕРВОИСТОЧНИКОВ    /    3 ЗАПУСКА',weight='bold',color=teal,fontsize=10.5)
    fig.text(.044,.85,'Как меняется C при исключении данных',weight='bold',fontsize=19)
    fig.text(.044,.782,'○  Исходные прогнозы для оставшихся составов',color=muted,fontsize=11.3)
    fig.text(.576,.782,'●  Новое обучение на сокращённой базе',color=teal,fontsize=11.3)
    y=np.arange(len(t))
    ax.axvline(.5,linestyle='--',color=muted,lw=1)
    ax.grid(axis='x',color='#DEE7EB',lw=.7)
    ax.axhspan(-.45,.45,facecolor=fog,zorder=0)
    ax.hlines(y,np.minimum(a,b),np.maximum(a,b),colors='#6A8194',lw=2.1)
    ax.scatter(a,y,s=92,lw=1.5,ec=muted,fc='white',zorder=2)
    ax.scatter(b,y,s=44,ec='white',lw=.6,c=teal,zorder=3)
    ax.set_yticks(y,labels);ax.set_ylim(8.52,-.52);ax.set_xlim(.45,.655)
    ax.set_xticks(np.arange(.45,.651,.05));ax.xaxis.set_major_formatter(dec(2))
    ax.set_xlabel('C, равные веса систем',labelpad=6)
    fig.text(.916,.73,'ΔC',weight='bold',ha='center',fontsize=10)
    for j,z in enumerate(dif):
        ax.text(1.055,j,('0,000'if abs(z)<1.e-9 else f'{z:+.3f}'.replace('.',',').replace('-','−')),transform=ax.get_yaxis_transform(),ha='center',va='center',weight='bold',fontsize=10.8)
    fig.text(.044,.029,'В каждой строке ниже первой указаны исключённые данные. Обучение и тест разделены по публикации и тройке.',fontsize=10,color=muted)
    savepic(fig,'refits',record)
def main(record=False):reach(record);refits(record)
if __name__=='__main__':main('--record'in sys.argv)
