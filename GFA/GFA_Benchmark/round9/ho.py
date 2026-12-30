"""All 16 subsets of the four newly sourced structural positions for Al-Co-Ho."""
from round8.strict import *
from gfa_bench.phys_phases import _hull_calc,redistribute,phase_from_rows
from branch_H.method.hphase import import_phases
D=P('round9/ho');D.mkdir(exist_ok=True)
A=P('round9/phase/amendments.csv')
B=P('round6/phases/structural.csv')
path=D/'registration.json'
S='Al-Co-Ho'
def check_design():
    lock()
    if '--register' in sys.argv:
        assert not path.exists()
        files=['round9/ho.py',str(A),str(B),'round8/manifest.json','round8/observations.csv','round8/predictions.csv','round7/structural/models.json','gfa_bench/phys_phases.py','branch_H/method/hphase.py',*['round9/phase/V%d.jpg'%i for i in (1,2,3)]]
        write(path,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),purpose='Structural sensitivity only. No inference of complete equilibrium section. Strict Al-Co-Ho rods, f=0.15. All 16 subsets, primary comparison all versus none. Also both structures with Ho powder XRD panels. Disclose any solver failures. No optimization.',sha256={f:sha(f) for f in files}))
        (D/'registration.sha256').write_text(sha(path),encoding='utf8')
    assert (D/'registration.sha256').read_text()==sha(path)
    for k,h in js(path)['sha256'].items():assert sha(k)==h,k
def main():
    check_design()
    base=import_phases(B)
    m=js(prev/'structural/models.json')['core'][S]
    assert m['elements']==S.split('-')
    d=pd.read_csv(R/'observations.csv',float_precision='round_trip').query("system==@S").reset_index(drop=True)
    old=pd.read_csv(R/'predictions.csv',float_precision='round_trip').set_index('obs_id').loc[d.obs_id]
    X=d[['x1','x2','x3']].values;y=d.low.values
    i,j=np.where(y[:,None]<y)
    assert len(y)==17 and len(i)==108
    am=pd.read_csv(A).fillna('')
    assert len(am)==4 and set(am.system)=={S}
    assert (am['mode']=='structural').all() and (am.replace_formula=='').all()
    def marks(z):
        w=z[j]-z[i]
        return np.where(w>1e-9,1.,np.where(w< -1e-9,0.,.5))
    baseline=marks(old.structural_core.values)
    summary=[];centres=[];allrows=[];details=[];pvec=[]
    for mask in range(16):
        inc=am.loc[[(mask&(1<<k))!=0 for k in range(4)]]
        names,mat=phase_from_rows(m['elements'],base+inc.to_dict('records'),mode='core')
        assert len(names)==len(m['phase_names'])+len(inc)
        if mask==15:
            for n,a in zip(names,mat):pvec.append([n,*a])
        mod=dict(m,phases=mat.tolist(),phase_names=names)
        _hull_calc(mod)
        active=[];shift=[]
        for no,h in enumerate(m['centres']['H']):
            o=redistribute(h,mod['radii'],mod['planes'],f=.15)
            x=np.array(o['at_frac']);p=np.array(o['products'])
            res=abs(.85*x+.15*p-np.array(h)).max()
            assert o['status'] in ['ok','boundary'] and res<1e-8 and min(p)>-1e-7
            s=50*abs(x-m['details']['H15'][no]['at_frac']).sum()
            centres.append([mask,no+1,o['status'],*h,*x,*p,res,s])
            shift.append(s)
            if o['status']=='ok':active.append(x)
        assert active
        pred=-50*abs(X[:,None,:]-np.array(active)).sum(axis=2).min(1)
        if not mask:np.testing.assert_allclose(pred,old.structural_core.values,rtol=0,atol=1e-8)
        rank=marks(pred);change=rank-baseline
        for obs,score in zip(d.obs_id,pred):allrows.append([mask,obs,score])
        for k in np.where(change!=0)[0]:
            details.append([mask,d.formula[i[k]],d.formula[j[k]],baseline[k],rank[k]])
        summary.append([mask,' + '.join(inc.formula) or 'исходный',len(names)-3,rank.sum(),len(i),rank.mean(),100*change.mean(),sum(change>0),sum(change<0),top(pred,2,y==y.max()),max(shift)])
    result=pd.DataFrame(summary,columns='mask added phases correct pairs C delta_pp better worse Hit2 shift'.split())
    print('H',marks(old.H.values).mean(),'Hit2',top(old.H.values,2,y==y.max()))
    print(result.round(6).to_string(index=False))
    for name,rows,cols in [('centres',centres,'mask centre status h1 h2 h3 x1 x2 x3 p1 p2 p3 error shift'),('scores',allrows,'mask obs_id H15'),('changed',details,'mask lower higher old new'),('positions',pvec,'formula Al Co Ho')]:
        save(pd.DataFrame(rows,columns=cols.split()),D/(name+'.csv'))
    save(result,D/'summary.csv')
    result.columns=['Маска','Добавки к прежнему реестру','Координат без элементов','Верно с учётом равенств','Пар','C H15','Изменение, п. п.','Лучше','Хуже','Hit@2','Наибольший сдвиг центра, ат.%']
    result.to_csv(D/'H15_Al-Co-Ho.csv',sep=';',decimal=',',float_format='%.10g',index=False,encoding='utf-8-sig')
if __name__=='__main__':main()
