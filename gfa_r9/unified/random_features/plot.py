"""Plot the distribution of Hit@2 over 100 new feature tables. Requires matplotlib."""
from pathlib import Path
from collections import Counter
import argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from score import BASE,SEEDS,HERE,read,ensure

def draw(root):
    rows=[r for r in read(HERE/'tables/systems.csv') if r['variant']=='strict' and r['properties']=='22']
    trial={(int(r['table_seed']),r['system']):int(float(r['hit2'])) for r in rows}
    ensure(all(float(r['hit2']) in (0,1) for r in rows),'fractional outcomes need a different plot')
    chance={r['system']:float(r['hit']) for r in read(root/'unified/tables/by_system.csv')
            if r['variant']=='reference' and r['budget']=='k2'}
    count=Counter(sum(trial[j,s] for s in chance) for j in SEEDS)
    frequency={s:sum(trial[j,s] for j in SEEDS) for s in chance}
    order=sorted(chance,key=lambda s:-frequency[s])
    assert len(rows)==909 and sum(count.values())==100 and sum(trial[BASE,s] for s in chance)==6
    ink,muted,teal,red,gray,light='#13324a','#405e73','#087d77','#b74b19','#7c8e9e','#dde7ed'
    fig,(ax,bx)=plt.subplots(1,2,figsize=(12,5.8),gridspec_kw={'width_ratios':[.92,1.15]})
    fig.subplots_adjust(left=.069,right=.946,top=.746,bottom=.196,wspace=.435)
    fig.text(.042,.92,'На скольких системах найден максимум за две пробы?',fontsize=19,color=ink,weight='bold')
    fig.text(.042,.856,'R9     /     M12_random22     /     100 новых таблиц случайных свойств элементов     /     Для каждой таблицы лес обучен заново',fontsize=10,color=muted)
    for a in [ax,bx]:
        for sp in a.spines.values():sp.set_visible(False)
        a.set_axisbelow(True)
        a.tick_params(axis='both',length=0,labelsize=10,colors=muted,pad=6)
    ax.set_title('Число таблиц из 100',loc='left',pad=14,color=ink,weight='bold',fontsize=12)
    ax.set_xticks(range(1,7))
    ax.set_yticks(range(0,41,10))
    ax.set_ylim(0,40)
    ax.grid(axis='y',color=light,lw=.8)
    ax.bar(range(1,7),[count[i] for i in range(1,7)],color=[teal]*5+[red],width=.7)
    for i in range(1,7):ax.text(i,count[i]+1.1,str(count[i]),ha='center',color=red if i==6 else ink,weight='bold')
    ax.set_xlabel('Систем с попаданием из девяти',color=muted,fontsize=10,labelpad=9)
    bx.set_title('Доля попаданий по системам',loc='left',pad=14,color=ink,weight='bold',fontsize=12)
    bx.set_xlim(-2,107)
    bx.set_ylim(8.65,-.65)
    bx.set_xticks(range(0,101,20),[str(i)+'%' for i in range(0,101,20)])
    bx.grid(axis='x',color=light,lw=.8)
    bx.set_yticks(range(9),[k.replace('-','–') for k in order])
    for j,s in enumerate(order):
        a,b=frequency[s],100*chance[s]
        bx.plot([a,b],[j,j],color=gray,lw=1.5)
        bx.scatter([b],[j],s=43,marker='D',c='white',edgecolors=gray,lw=1.6,zorder=3)
        bx.scatter([a],[j],s=61,c=teal,edgecolors='white',lw=.65,zorder=4)
        bx.text(108,j,f'{a}%',color=teal,va='center',fontsize=10,weight='bold')
    fig.text(.047,.043,'Исходная таблица дала 6 из 9. Результат повторился один раз.',color=red,weight='bold',fontsize=10)
    handles=[Line2D([],[],marker='o',ls='',color=teal,markersize=7,label='Лес на случайных признаках'),
             Line2D([],[],marker='D',ls='',markeredgecolor=gray,markerfacecolor='white',markersize=6,label='Случайная пара')]
    fig.legend(handles=handles,loc='lower right',bbox_to_anchor=(.973,.021),ncol=2,frameon=False,labelcolor=muted,fontsize=9.5,columnspacing=1.4,handletextpad=.5)
    fig.savefig(HERE/'hit.png',dpi=150)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--root',type=Path,default=HERE.parents[1])
    draw(arg.parse_args().root)
