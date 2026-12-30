"""Recreate local figures with --draw. Labels are deliberately absent from the phase plots."""
from round9.w09.section import *
def styles():
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    mpl.rcParams.update({'font.size':10,'axes.titlesize':12,'axes.titleweight':'semibold','axes.titlepad':13,
        'figure.facecolor':'white','axes.spines.right':False,'axes.spines.top':False,
        'xtick.color':'#435b70','ytick.color':'#435b70','axes.edgecolor':'#91a0ad',
        'text.color':'#193553','axes.labelcolor':'#193553','axes.titlecolor':'#193553','axes.labelpad':7,
        'axes.axisbelow':True,'grid.color':'#dfe5ea','grid.alpha':.9})
    return plt
blue='#183e65';green='#007571';orange='#c45510';calc='#7761ab'
def main():
    plt=styles()
    reg,_,_,h,r,q=get_models()
    fig=plt.figure(figsize=(12,6.25))
    fig.text(.065,.92,'Co–Ni–Ta   /   Как оцифровка области μ влияет на центр H15',weight='bold',fontsize=17)
    fig.text(.065,.867,'12 резервных составов   •   Пять температур рассмотрены раздельно   •   Без экспериментальных меток Dmax',fontsize=11)
    first=fig.add_axes([.072,.256,.38,.484]);a=fig.add_axes([.57,.256,.39,.484])
    first.set_title('Область μ при 1473 K',loc='left')
    first.set(xlim=(-20,26),ylim=(43,58.5),xlabel='Разность долей Ni и Co, п. п.',ylabel='Ta, ат.%')
    first.grid()
    first.set_xticks([-20,-10,0,10,20])
    d=pd.read_csv(A/'dots1473.csv');g=d[d.phase=='mu']
    u=pd.read_csv(A/'other.csv');b=groups(u[u.T_K==1473])['mu']
    first.fill(100*(b[:,1]-b[:,0]),100*b[:,2],color='#e2f3f3',ec=green,lw=1.8)
    first.scatter(100*(g.Ni-g.Co),100*g.Ta,c=orange,edgecolors='white',s=62,zorder=3)
    first.text(-17.5,50.6,'μ',color=green,fontsize=19)
    first.text(-12.9,49.75,'Область с рисунка 15',color=green,fontsize=10.3)
    first.scatter(100*(h[1]-h[0]),100*h[2],marker='*',c=blue,s=145,zorder=4)
    first.text(4.35,56.25,'H',color=blue,weight='bold')
    table=pd.read_csv(D/'bands.csv')
    p=table[(table.T_K==1473)&(table.case=='contours')].iloc[0]
    first.plot([100*(h[1]-h[0]),100*(p.pNi-p.pCo)],[100*h[2],100*p.pTa],lw=1,ls='--',color=blue)
    first.scatter(100*(p.pNi-p.pCo),100*p.pTa,marker='D',s=56,c=green,edgecolors='white',zorder=3)
    first.text(.0,-.292,'●  Составы фаз по меткам авторов',color=orange,transform=first.transAxes,fontsize=10)
    first.text(.0,-.391,'◆  Ближайшая точка границы μ в метрике H',color=green,transform=first.transAxes,fontsize=10)
    a.set_title('Доля Co в центре H15',loc='left')
    a.set_xlabel('Co, ат.%')
    a.set_xlim(18.97,21.15);a.set_ylim(-.61,4.55)
    a.axvspan(20,22,color='#eff6fa',zorder=0)
    a.axvline(20,c=blue,lw=1.3)
    a.axvline(h[0]*100,c=blue,ls=':',lw=1.4)
    a.text(h[0]*100+.04,4.24,'H',weight='bold')
    a.grid(axis='y')
    ts=sorted(table.T_K.unique())
    a.set_yticks(range(len(ts)),['%d K'%T for T in ts])
    cal=pd.read_csv(D/'cal_compare.csv').set_index('T_K')
    for i,T in enumerate(ts):
        rec=table[table.T_K==T].set_index('case')
        if 'markers' in rec.index:
            a.scatter(rec.loc['markers','zCo']*100,i+.17,s=53,c=orange,zorder=4)
        a.scatter(rec.loc['contours','zCo']*100,i,marker='D',s=43,c=green if T>=1200 else 'white',edgecolors=green,lw=1.4,zorder=4)
        a.scatter(cal.loc[T,'zCo']*100,i-.17,marker='s',s=32,c=calc,zorder=4)
    a.text(19.06,3.77,'7 изменений',color=orange,weight='bold')
    a.text(19.12,1.93,'порог 20 %  →',color=blue)
    a.text(.0,-.292,'●  Только точки',color=orange,transform=a.transAxes,fontsize=10)
    a.text(.344,-.292,'◆  Контур',color=green,transform=a.transAxes,fontsize=10)
    a.text(.59,-.292,'■  CALPHAD',color=calc,transform=a.transAxes,fontsize=10)
    a.text(.0,-.391,'◇  На сечениях Zhu границы μ даны пунктиром.',color=green,transform=a.transAxes,fontsize=10)
    fig.text(.066,.025,'Порядок всех 66 пар совпадает с H в интервале от 20 до 22 ат.% Co при выполнении условий по Ni и Ta. Границы интервала исключены.',fontsize=9.1)
    fig.savefig(D/'co.png',dpi=175);plt.close(fig)
    a=pd.read_csv(D/'method/ce.csv')
    fig=plt.figure(figsize=(11,5.2));fig.text(.075,.90,'Ce₇₀Ga₈Cu₂₂   /   Один номинал, 12 партий церия',fontsize=17,weight='bold')
    fig.text(.075,.84,'Патент CN104046929B, таблицы 1 и 3–6. Для партий 2–12 распределение подтверждено рисунками Zhou и соавт.',fontsize=10.5)
    b=fig.add_axes([.078,.235,.86,.515])
    b.set(ylabel='Диаметр, мм',xlabel='Чистота исходного церия по XRF, мас.%',ylim=(.78,32),xlim=(93.63,100.13),yscale='log')
    b.grid();b.set_yticks([1,1.5,2,3,4,6,10,12,20],['1','1,5','2','3','4','6','10','12','20']);b.minorticks_off()
    b.vlines(a.purity,a.D_mm,a.cryst_mm,colors='#91a0ad')
    b.scatter(a.purity,a.cryst_mm,c=orange,marker='x',s=56,zorder=3)
    b.scatter(a.purity,a.D_mm,c=green,s=49,zorder=4)
    for _,v in a.iterrows():
        if v.D_mm==20:b.annotate('',xy=(v.purity,29),xytext=(v.purity,20),arrowprops=dict(arrowstyle='->',lw=1.6,color=green))
    b.text(94.03,20,'Предел формы',color=green,fontsize=10.8)
    b.text(94.03,15.85,'не менее 20 мм',color=green,fontsize=10.8)
    b.text(94.09,2.1,'Только патент',fontsize=10)
    fig.text(.075,.045,'●  Максимальный стеклообразный стержень в опыте',color=green)
    fig.text(.54,.045,'×  Ближайший больший с кристаллическими пиками',color=orange)
    fig.savefig(D/'ce.png',dpi=170);plt.close(fig)
if __name__=='__main__'and '--draw'in sys.argv:main()
