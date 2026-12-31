"""Build the two comparison figures from numerical data. Requires matplotlib."""
from calculate import value, load, OUT
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.right':False,
    'axes.spines.top':False,'axes.edgecolor':'#aebac0','axes.labelcolor':'#173245','xtick.color':'#324e5f',
    'ytick.color':'#324e5f','text.color':'#142d3d','svg.hashsalt':'AlFeGe1978','svg.fonttype':'path'})
blue='#136699';gray='#172a32'; rust='#bd5326'; green='#14816e'
fmt=FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',',').replace('-','−'))
def style(ax):
    ax.grid(axis='y',color='#dfe7eb',lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
    for axis in (ax.xaxis,ax.yaxis):axis.set_major_formatter(fmt)
def save(fig,name):
    fig.savefig(OUT/(name+'.svg'),metadata={'Date':None})
    svg_path=OUT/(name+'.svg')
    svg_path.write_bytes(('\n'.join(s.rstrip()for s in svg_path.read_text('utf8').splitlines())+'\n').encode('utf8'))
    fig.savefig(OUT/(name+'.png'),dpi=145)
    plt.close(fig)
def ternary():
    rows=load('results/calc.csv')
    scores={float(r['group']):float(r['MAE']) for r in load('results/scores.csv') if r['method']=='C2_exp' and r['group']!='all'}
    fig,axes=plt.subplots(1,3,figsize=(12,4.8),sharey=True)
    fig.subplots_adjust(top=.77,left=.08,right=.985,bottom=.28,wspace=.11)
    fig.text(.08,.92,'Энтальпия смешения жидких сплавов Al–Fe–Ge при 1740 К',size=16,weight='bold')
    for ax,q in zip(axes,[.70,.85,.50]):
        style(ax)
        sel=[r for r in rows if float(r['section'])==q]
        def seq(k):return [float(r[k]) for r in sel]
        x=seq('x_Al')
        ax.set_title(('Ge / (Fe + Ge) = %.2f    ·    MAE %.3f'%(q,scores[q])).replace('.',','),size=10,pad=10,loc='left')
        ax.plot(x,seq('C2_exp'),'-',lw=2.4,color=blue,marker='o',ms=4,label='C₂, Fe–Ge по Erdélyi')
        ax.plot(x,seq('H_1988_only'),'--',color=rust,lw=1.8,label='Вариант по H, Nunoue и Kato')
        ax.plot(x,seq('H_2003_only'),':',color=green,lw=2.5,label='Вариант по H, Kanibolotsky')
        ax.errorbar(x,seq('H_exp'),yerr=seq('reported_pm'),fmt='s',color=gray,ms=4.4,capsize=3,elinewidth=1.2,label='Данные C53')
        ax.set(xlabel='Мольная доля Al',ylim=(-21,-2),xlim=(.067,.635),xticks=[.1,.2,.3,.4,.5,.6])
    axes[0].set_ylabel('ΔH, кДж/моль атомов')
    h,l=axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=4,loc='lower center',frameon=False,bbox_to_anchor=(.51,.025),columnspacing=1.75)
    save(fig,'sections')
def binary():
    rows=load('results/versus1988.csv')
    c=load('../liquid2003/table1.csv')
    fig,(a,b)=plt.subplots(1,2,figsize=(11,5.3))
    fig.subplots_adjust(top=.77,left=.081,right=.99,bottom=.31,wspace=.25)
    fig.text(.081,.916,'Жидкая Fe–Ge. Проверка параметров Erdélyi и соавт.',size=16,weight='bold')
    for ax in [a,b]:
        style(ax)
        ax.set(xlabel='Мольная доля Ge',xlim=(-.02,1.02))
    a.set_title('Активности при 1823,15 К',weight='bold',loc='left',size=12,pad=10)
    b.set_title('Энтальпия смешения',weight='bold',loc='left',size=12,pad=10)
    a.set_ylabel('Активность')
    b.set_ylabel('ΔH, кДж/моль атомов')
    x=[i/300 for i in range(301)]
    y=[value(q,1823.15)for q in x]
    z=[float(r['x_Ge'])for r in rows]
    for k,color,m in [('a_Fe',blue,'o'),('a_Ge',rust,'s')]:
        a.plot(x,[r[k] for r in y],color=color,lw=2,label='Модель 1978, '+k[2:])
        a.plot(z,[float(r[k+'_1988'])for r in rows],m,ms=4.3,mfc='white',mec=color,label='Данные 1988, '+k[2:])
    b.plot(x,[r['H_J_mol']/1000 for r in y],color=blue,lw=2.3,label='Модель 1978, ΔH не зависит от T')
    b.plot(z,[float(r['Hmix_kJ_mol_1988'])for r in rows],'s',ms=4.4,color=rust,label='Nunoue и Kato, 1623–1873 К')
    b.errorbar([1-float(r['x_Fe'])for r in c],[-float(r['minus_H'])for r in c],
         yerr=[float(r['pm_H']or 0)for r in c],fmt='o',ms=4,color=green,capsize=3,label='Kanibolotsky и соавт., 1750 К по табл. 1')
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.26),frameon=False,ncol=2,fontsize=9.2)
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.23),frameon=False,ncol=1,fontsize=9.2)
    save(fig,'binary')
if __name__=='__main__':
    binary()
    ternary()
