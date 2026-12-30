"""Draw figures from published tables. Matplotlib is only needed for plotting."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
R=Path('results')
def read(file):
    with file.open(encoding='utf-8') as f:return list(csv.DictReader(f))
def clean(ax):
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#aab4b9')
    ax.tick_params(colors='#465969',length=0,pad=6,labelsize=9)
    ax.grid(axis='y',color='#e1e7ea',linewidth=.8)
    ax.set_axisbelow(True)
def setup(n,m,title,subtitle,legend):
    fig,axes=plt.subplots(n,m,figsize=(11,2.45*n+1.85),squeeze=False)
    fig.subplots_adjust(top=1-1.22/fig.get_figheight(),bottom=.63/fig.get_figheight(),
                        wspace=.25,hspace=.48,right=.975,left=.086)
    fig.text(.045,1-.33/fig.get_figheight(),title,fontsize=16,color='#162e42',weight='bold')
    fig.text(.045,1-.62/fig.get_figheight(),subtitle,fontsize=10,color='#40596a')
    fig.legend(handles=legend,loc='upper right',bbox_to_anchor=(.989,.998),ncol=len(legend),frameon=False,handlelength=1.8)
    for ax in axes.ravel(): clean(ax)
    return fig,axes
def nve():
    if not (R/'nve.csv').is_file():return
    rows=read(R/'nve.csv'); curves=read(R/'nve_blocks.csv')
    systems=list(dict.fromkeys(r['system'] for r in rows))
    styles={'1.0':('#116886','1 фс'), '0.5':('#cc571d','0,5 фс')}
    used=set(r['dt_fs'] for r in rows)
    handles=[Line2D([0],[0],color=c,lw=2,label=s) for d,(c,s) in styles.items() if d in used]
    fig,axes=setup(len(systems),2,'Сохранение энергии за 5 пс в NVE',
       '400 атомов   ·   ΔE относительно начального кадра   ·   среднее и размах в блоках по 50 фс',handles)
    for i,system in enumerate(systems):
        a,b=axes[i];a.set_title(system.replace('_','  ·  ')+'     Изменение энергии, мэВ/атом',loc='left',fontsize=11)
        b.set_title('Кинетическая температура, К',loc='left',fontsize=11)
        for d,(c,_) in styles.items():
            data=[r for r in curves if r['system']==system and r['dt_fs']==d]
            if not data:continue
            x,y,lo,hi,T=np.asarray([[float(r[k]) for k in ('center_ps','mean_dE_meV_atom','min_dE_meV_atom','max_dE_meV_atom','mean_T_K')] for r in data]).T
            a.fill_between(x,lo,hi,color=c,alpha=.12,lw=0);a.plot(x,y,color=c,lw=1.25)
            b.plot(x,T,color=c,lw=1.25)
        a.axhline(0,lw=.8,color='#647682',ls='--')
        b.axhline(2300,lw=.8,color='#647682',ls='--')
        for ax in (a,b):
            ax.set_xlim(0,5);ax.yaxis.set_major_locator(MaxNLocator(5))
            if i==len(systems)-1:ax.set_xlabel('Время, пс',fontsize=9)
    fig.savefig('reports/nve.png',dpi=180)
    plt.close(fig)
def dynamics():
    if not (R/'dynamics.csv').is_file():return
    rows=read(R/'dynamics.csv')
    systems=list(dict.fromkeys(r['window'][:-5] for r in rows))
    colors={'Zr':'#125375','Ni':'#218161','Cu':'#cb581e','Al':'#8559a5'}
    handles=[Line2D([0],[0],color=c,lw=2,label=s) for s,c in colors.items() if any(r['element']==s for r in rows)]
    fig,axes=setup(len(systems),2,'Релаксация в коротких окнах NVT',
        'Собственная часть Fs(q, t) при первом максимуме S(q)   ·   пунктир соответствует 1/e',handles)
    for i,s in enumerate(systems):
        for j,T in enumerate(['1300','1600']):
            a=axes[i,j]
            a.set_title(f"{s}     {T} К",loc='left',fontsize=11)
            if not any(r['window']==s+'_'+T for r in rows):
                a.set_axis_off()
                a.text(.5,.5,'Окно ещё не обработано',ha='center',va='center',transform=a.transAxes,color='#637583')
                continue
            a.axhline(np.exp(-1),lw=.9,color='#647682',ls='--')
            for el,c in colors.items():
                data=[r for r in rows if r['window']==s+'_'+T and r['element']==el]
                if not data:continue
                t,y=np.array([(float(r['lag_fs'])/1000,float(r['Fs'])) for r in data]).T
                a.plot(t,y,color=c,lw=1.6)
            a.set_ylim(-.1,1.04);a.set_xlim(left=0)
            if not j:a.set_ylabel('Fs(q, t)',fontsize=9)
            if i==len(systems)-1:a.set_xlabel('Лаг, пс',fontsize=9)
    fig.savefig('reports/relaxation.png',dpi=180)
    plt.close(fig)
def structure():
    systems=['Ni_P1','Cu_P1','Ni_P2','Cu_P2']
    if not all((R/f'{s}_{t}/sq.csv').exists() for s in systems for t in (1300,1600)):return
    ts={1300:'#925121',1600:'#176f89'}
    keys=[Line2D([0],[0],color=c,lw=2,label=f'{t} К') for t,c in ts.items()]
    fig,axes=setup(4,2,'Локальная структура и рассеяние',
        'Парциальная радиальная функция Zr–X и сглаженный S(q) без весов рассеяния   ·   X соответствует Ni или Cu',keys)
    for i,s in enumerate(systems):
        x,y=axes[i]
        x.set_title(s+'    g(r) для Zr–'+s[:2],loc='left',fontsize=11)
        y.set_title('Структурный фактор S(q)',loc='left',fontsize=11)
        for t,c in ts.items():
            folder=R/f'{s}_{t}'
            rows=read(folder/'rdf.csv')
            r,g=np.array([(float(a['r_A']),float(a['g_Zr-'+s[:2]])) for a in rows]).T
            x.plot(r,g,lw=1.55,color=c)
            rows=read(folder/'sq.csv')
            q,sq=np.array([(float(a['q_Ainv']),float(a['S_smooth'])) for a in rows]).T
            y.plot(q,sq,lw=1.75,color=c)
        x.set_xlim(1.75,7.5); y.set_xlim(.3,6.5)
        x.set_ylim(bottom=0);y.set_ylim(bottom=0)
        if i==3:
            x.set_xlabel('r, Å'); y.set_xlabel('q, Å⁻¹')
    for j in [0,1]:
        top=max(ax.get_ylim()[1] for ax in axes[:,j])
        for ax in axes[:,j]:ax.set_ylim(0,top)
    fig.savefig('reports/structure.png',dpi=160)
    plt.close(fig)

if __name__=='__main__':nve();dynamics();structure()
