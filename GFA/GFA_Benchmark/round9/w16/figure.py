"""Discrete empirical Dmax values, compared within composition systems only."""
from .results import *
def data():
    ss=rc(W/'Системы.csv');pts=rc(W/'Dmax.csv');cases=rows(V/'stress_by_system.csv')
    diam=sorted({num(t['Dmax, мм'])for t in pts})
    assert len(diam)==11
    ans=[]
    for r in sorted(ss,key=lambda v:-int(v['Составов'])):
        s=r['Система']
        u=Counter(num(v['Dmax, мм'])for v in pts if v['Система']==s)
        vals=[u[k]for k in diam];n=sum(vals);pair=sum(a*b for a,b in combinations(vals,2))
        assert n==int(r['Составов'])and pair==int(r['Пар'])
        ds={t['method']:num(t['C'])for t in cases if t['case']=='all'and t['system']==s}
        d=ds['W']-ds['negP']
        assert abs(d-(num(r['C(W)'])-num(r['C(−P)'])))<F('0.000001')
        ans.append((s,n,pair,vals,d))
    assert sum(x[1]for x in ans)==120 and sum(x[2]for x in ans)==641
    return diam,ans
def make(rec):
    diam,ans=data()
    labels=[fmt(z,1).removesuffix(',0')for z in diam]
    save('w16/Частоты.csv',['Система','Составов','Пар',*[x+' мм'for x in labels],'C(W) − C(−P)'],[[s,n,b,*v,fmt(delta,9)]for s,n,b,v,delta in ans],rec)
    if not rec:return
    import matplotlib as mpl
    mpl.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.patches import Rectangle
    mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'w16','pdf.fonttype':42})
    fig=plt.figure(figsize=(13.6,7.3),facecolor='white')
    ax=fig.add_axes([0,0,1,1]);ax.set_axis_off();ax.set_xlim(0,1360);ax.set_ylim(730,0)
    ink='#16334A';muted='#485F72';tint='#D5E1E8';green='#006B63';blue='#355F97';rust='#9D480C'
    def label(x,y,t,size=10,weight='normal',color=ink,ha='left'):
        ax.text(x,y,t,fontsize=size,color=color,va='center',ha=ha,fontweight=weight)
    def bar(x,y,w,h,c):ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='none'))
    label(39,43,'Критические диаметры в девяти тройных системах',20,'bold')
    label(40,83,'В каждой ячейке указано число составов с данным Dmax. Для оценки C учитываются только пары с разными диаметрами.',11,color=muted)
    label(40,131,'Строгая выборка',11,'bold');label(320,131,'Наблюдавшиеся значения Dmax, мм',11,'bold')
    label(950,131,'Разность C(W) − C(−P)',11,'bold')
    label(40,164,'Система',10,color=muted)
    for x0,l in [(196,'Составов'),(269,'Пар')]:label(x0,164,l,9.4,color=muted,ha='center')
    for i,l in enumerate(labels):label(345+i*52,164,l,10,'bold',ha='center')
    for j in range(10):bar(40,184+j*45,1280,1,tint)
    x=lambda d:1120+float(d)*323
    for dv in [-.5,-.25,0,.25]:
        label(x(dv),164,('0' if dv==0 else ('+'if dv>0 else '−')+fmt(abs(dv),2)),9,color=muted,ha='center')
        bar(x(dv),184,1.5 if dv==0 else .6,405,'#97AAB7'if dv==0 else tint)
    for i,(s,n,p,values,d)in enumerate(ans):
        y=207+45*i
        label(40,y,s.replace('-','–')+(' *' if s=='Mg-Yb-Zn' else ''),10.5,'bold')
        label(196,y,n,10,ha='center');label(269,y,p,10,ha='center')
        for j,v in enumerate(values):
            a=345+j*52
            col='#F2F6F7'if not v else('#DAEEE9'if v<3 else('#AADBD2'if v<5 else('#36827C'if v<9 else'#0F5F59')))
            special=s=='Ce-Cu-Ga'and diam[j]==10
            bar(a-24,y-19,48,38,'#FDE7C7'if special else col)
            if v:label(a,y,str(v)+(' †'if special else''),10.4,'bold',rust if special else('white'if v>=5 else ink),'center')
        c=blue if d<0 else(green if d>0 else muted)
        bar(min(x(0),x(d)),y-1.7,abs(x(d)-x(0)),3.4,c)
        ax.scatter([x(d)],[y],color=c,s=36,zorder=5)
        label(1318,y,('+'if d>0 else('−'if d<0 else''))+fmt(abs(d),3),10,'bold',c,'right')
    label(40,620,'120 составов, 641 пара',11,'bold')
    label(320,620,'Серый фон означает отсутствие наблюдений.',10,color=muted)
    label(950,620,'Выше у −P',10,'bold',blue)
    label(1220,620,'Выше у W',10,'bold',green,'right')
    label(40,663,'*  Mg–Yb–Zn взята из патента CN101736209B. Без этой серии остаются 104 состава и 602 пары.',10,color=muted)
    label(40,691,'†  Для трёх составов Ce–Cu–Ga на рис. 3a Xu указано 10 мм. В реферате приведена нижняя граница «не менее 10 мм».',10,color=rust)
    fig.savefig(W/'Dmax.png',dpi=150)
    fig.savefig(W/'Dmax.pdf',metadata={'CreationDate':None,'Title':'Dmax в девяти тройных системах'})
    plt.close(fig)
if __name__=='__main__':make('--record'in sys.argv)
