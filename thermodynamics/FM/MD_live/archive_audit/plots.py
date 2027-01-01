from frames import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.grid':True,'grid.alpha':.18,'axes.titleweight':'bold','font.size':10,'figure.dpi':130,'axes.titlelocation':'left','axes.labelcolor':'#203444','text.color':'#192f41','axes.edgecolor':'#82919d'})
D=OUT/'figures';D.mkdir(exist_ok=True)
blue,teal,rust,gold='#284883','#038376','#bf472a','#cb811c'
p0=[671,673,675,677]
def df(n):return pd.read_csv(OUT/(n+'.csv'))
def done(fig,name):
    fig.savefig(D/(name+'.png'),bbox_inches='tight',facecolor='white',dpi=150)
    plt.close(fig)
x=df('benchmark_C').dropna(subset=['archive_id']).sort_values('archive_id')
n=x.archive_id.to_numpy()
fig,ax=plt.subplots(3,1,figsize=(11,9),sharex=True,layout='constrained')
ax[0].bar(n-.18,x.alloy,.36,label='Сплав',color=blue)
ax[0].bar(n+.18,x.ref,.36,label='Опоры',color=gold)
ax[0].set_title('Вклады в разность ΔH новой серии и архива')
ax[1].plot(n,x.delta,'o-',label='ΔH новой серии − ΔH архива',color=rust)
ax[1].plot(n,x.residual,'o-',label='ΔH новой серии − ΔU архива',color=teal)
ax[1].set_title('После исключения архивного члена с напряжением')
ax[1].set_ylim(-1.8,5.3)
ax[2].plot(n,x.old,'.--',label='Архивная ΔH',color=rust)
ax[2].plot(n,x.U_archive,'o',mfc='none',label='ΔU архива',color=teal)
ax[2].plot(n,x.GRACE,'.-',label='Новая ΔH',color=blue)
ax[2].set_title('Сопоставление на одних и тех же составах')
for a in ax:
    a.legend(ncol=3,loc='lower left' if a==ax[2] else ('upper left' if a==ax[1] else 'upper right'),fontsize=9)
    a.set_ylabel('кДж/моль атомов')
    for i in p0:a.axvspan(i-.44,i+.44,color=gold,alpha=.08)
    if a!=ax[2]:a.axhline(0,color='0.3',lw=.7)
ax[-1].set_xticks(n,[s.replace('CN-','') for s in x.code],rotation=60)
ax[-1].set_xlabel('Код опыта CN')
done(fig,'CN29')
fig,axs=plt.subplots(2,2,figsize=(11,6.6),layout='constrained',sharex='col')
for j,(field,xl) in enumerate([('T_record','Средняя T архива, К'),('pVbarA3','Восстановленное ⟨pV⟩/N, бар·Å³')]):
    for i,(y,yl) in enumerate([('delta','ΔH новой серии − ΔH архива'),('residual','ΔH новой серии − ΔU архива')]):
        a=axs[i,j]
        a.scatter(x[field],x[y],color=np.where(x.archive_id.isin(p0),rust,teal),s=23)
        a.set_title(yl+'   r = %.3f'%x[field].corr(x[y]),fontsize=11)
        if i==1:a.set_xlabel(xl)
        a.set_ylabel('кДж/моль атомов')
        a.axhline(0,lw=.7,color='0.2')
        a.margins(.17)
        for z in x[x.archive_id.isin(p0)].to_dict('records'):
            a.annotate(str(int(z['archive_id'])),(z[field],z[y]),xytext=(4,5),textcoords='offset points',fontsize=8)
fig.suptitle('Cu–Ni–Zr  •  29 ячеек    |    ⟨pV⟩ восстановлено из H, E и T. Среднее p неизвестно.',fontsize=13)
done(fig,'residual')
q=df('phase_qc')
q['name']=q.source.str.split('/').str[-3]
for part,panel in enumerate([[('H','H₀, кДж/моль'),('T','T, К'),('p','p, бар'),('V','V/N, Å³')],[('Epot','U пот., кДж/моль'),('Ekin','U кин., кДж/моль'),('Hi','H мгн., кДж/моль'),('rho','ρ, г/см³')]]):
    fig,axs=plt.subplots(4,4,figsize=(14,9),layout='constrained',sharex=True)
    for j,sid in enumerate(p0):
        group=q[(q.name==str(sid))&q.source.str.endswith('frames.npz')].sort_values('source')
        assert len(group)==3
        for m,r in enumerate(group.to_dict('records')):
            y=np.load(CACHE/(r['sha']+'.npz'))
            for i,(key,yl) in enumerate(panel):
                a=axs[i,j];t=y['step']/1000
                v=y[key]*(EV/800 if key in ['Epot','Ekin'] else 1/800 if key=='V' else 1)
                color=[teal,blue,rust][m]
                a.plot(t,v,color=color,lw=.3,alpha=.09,rasterized=True)
                a.plot(t.reshape(-1,50).mean(1),v.reshape(-1,50).mean(1),lw=1.15,color=color,label='r'+str(m+1))
                if j==0:a.set_ylabel(yl)
                if i==0:a.set_title('№ %d'%sid)
                if i==3:a.set_xlabel('Время, пс')
                if m==0:a.axvspan(65,80,color='#d8dfe9',alpha=.36);a.set_xlim(50,80)
    axs[0,0].legend(ncol=3,fontsize=8,loc='upper center')
    fig.suptitle('Новая серия при 1566 К   •   Окно 50–80 пс, выделены последние 15 пс. Линии — средние за 0,5 пс.',fontsize=14)
    done(fig,'controls'+str(part+1))
st=df('structure')
st['series']=st.source.str.split('/').str[-3]
fig,ax=plt.subplots(1,3,figsize=(13,4.2),layout='constrained')
for z,color in zip(['BIN-04','BIN-05','BIN-06','TERN-01','TERN-02','TERN-03'],[blue,'#a15e96','#5d95ca',rust,teal,gold]):
    g=st[st.source.str.endswith(z+'/Zr/md_production.traj')]
    for a,k,title in zip(ax,['msd','ordered','cluster'],['MSD, Å²','Доля упорядоченных атомов','Крупнейший кластер, атомов']):
        a.plot(g.ps,g[k],label=z,c=color,lw=1.7)
        a.set_title(title);a.set_xlabel('Лаг, пс' if k=='msd' else 'Время накопления, пс')
ax[0].legend(fontsize=8,ncol=2)
fig.suptitle('Чистый Zr в серии B   •   BIN при 1373 К, TERN при 1565 К. По 200 атомов.',fontsize=13)
done(fig,'Zr')
a=df('energy_terms')
a=a[(a.series=='A')&a.H.notna()]
if len(a):
    q.index=q.source.to_numpy()
    loc=df('lineage').set_index('id')
    rr=[];fig,ax=plt.subplots(1,3,figsize=(12,4),layout='constrained')
    for z in a.to_dict('records'):
        p='grace_work/miedema_pipline/'+loc.loc[z['id'],'source_trajectory'].split('/miedema_pipline/')[-1]
        rr.append(q.loc[p,'p'])
    for i,(y,title) in enumerate([(a.H-a.H_record,'Поправка H₀ − H архива'),(a.H-a.U,'Остаток H₀ − U')]):
        ax[i].scatter(rr,y,s=10,c=teal if i else rust);ax[i].set_title(title);ax[i].set_xlabel('Среднее p сплава, бар');ax[i].set_ylabel('кДж/моль атомов')
    ax[2].scatter(a.H_record,a.H,s=10,c=blue);ax[2].set_xlabel('ΔH архива');ax[2].set_ylabel('ΔH₀');ax[2].set_title('Смешение на тех же кадрах')
    ax[2].axline((0,0),slope=1,lw=.7,c='black')
    fig.suptitle('Архив A • %d сплавов с полными траекториями и опорами. Только диагностика.'%len(a))
    done(fig,'A_frames')

pure=q[q.source.str.contains('md_triple/pure/(?:Ni|Zr|Cu)_1568K.traj')].sort_values('source')
assert len(pure)==3
fig,axs=plt.subplots(4,3,figsize=(12,8.5),layout='constrained',sharex=True)
for j,r in enumerate(pure.to_dict('records')):
    with np.load(CACHE/(r['sha']+'.npz')) as y:
        t=y['step']/1000
        for i,(field,label) in enumerate([('O','H, кДж/моль атомов'),('T','T, К'),('p','p, бар'),('V','V/N, Å³')]):
            ax=axs[i,j]
            ax.axvspan(15,30,color='#e6edf2')
            for k in (['O','H'] if i==0 else [field]):
                v=y[k]/(800 if k=='V' else 1)
                c=rust if k=='O' else teal
                ax.plot(t,v,color=c,alpha=.25,lw=.6)
                ax.plot(t[1:].reshape(-1,10).mean(1),v[1:].reshape(-1,10).mean(1),color=c,lw=1.5,label='Архив' if k=='O' else 'Внешнее p')
            if i==0:ax.set_title(Path(r['source']).name.split('_')[0])
            if i==3:ax.set_xlabel('Время накопления, пс')
            if j==0:ax.set_ylabel(label)
axs[0,0].legend(ncol=2,fontsize=8)
fig.suptitle('Архив A   •   Чистые опоры при 1568 К. Все 301 кадр и средние за 1 пс без первого кадра.',fontsize=14)
done(fig,'P0_references')
alerts=q[(q.phase_qc=='suspect')&q.source.str.contains('md_triple/')]
for start in range(0,len(alerts),5):
    fig,ax=plt.subplots(1,3,figsize=(13,4),layout='constrained')
    for k,r in enumerate(alerts.iloc[start:start+5].to_dict('records')):
        g=st[st.source==r['source']]
        for a,col,title in zip(ax,['msd','ordered','cluster'],['MSD, Å²','Доля упорядоченных атомов','Крупнейший кластер, атомов']):
            a.plot(g.ps,g[col],label=Path(r['source']).stem,c=[blue,teal,rust,gold,'#935192'][k])
            a.set_title(title,fontsize=11)
            a.set_xlabel('Лаг, пс' if col=='msd' else 'Время накопления, пс')
    ax[2].legend(fontsize=8,loc='upper left',bbox_to_anchor=(1.02,1))
    fig.suptitle('Архив A   •   Ряды с признаками структурных изменений')
    done(fig,'A_order_'+str(1+start//5))
