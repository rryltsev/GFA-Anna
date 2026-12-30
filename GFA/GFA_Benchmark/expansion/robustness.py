"""Sensitivity to source transcription and to dependence. No re-selection or refitting."""
from expansion.cohort import *
from expansion.score import evaluate_series
from gfa_bench.physics import score_compositions
from gfa_bench.metrics import binomtest
def analyze():
    data=read()
    d=data[~data.collection.isin(['thresholds','support'])].copy()
    model=js(R/'models.json')
    groups={}
    def keep(k,mask):groups[k]=d.loc[mask].copy()
    groups['main']=d
    keep('strict_sums',abs(d.sum_raw-100)<.0500001)
    keep('omit_T2.12',~(d.source.eq('Laws17')&d.location.eq('T2.12')))
    def within(row):
        v=parse(row.formula)
        if row.source=='CoMoB':return 18<=v['Mo']<=28 and 11<=v['B']<=17
        if row.source=='CoWB':return 15<=v['W']<=30 and 11<=v['B']<=19 and 54<=v['Co']<=69
        return True
    keep('Co_text_ranges',d.apply(within,axis=1))
    keep('direct_only',d.low==d.high)
    a=d.copy()
    a.loc[a.formula=='Ni62Nb36Zr2','high']=2.5
    groups['NiNbZr_closed_2_2.5']=a
    a=d.copy();a.loc[(a.source=='Laws17')&(a.location=='T4.4'),'high']=4
    groups['MgPdYb_as_printed']=a
    for name,f,s in [('Ce_patent','patent','Ce-Cu-Ga'),('Ce_patent_trim','sensitivity','Ce-Cu-Ga'),('La_6','graphs','La-Mg-Ni')]:
        replace=[]
        for r in csv.DictReader((R/'rare'/(f+'.tsv')).open(encoding='utf8'),delimiter='\t'):
            c=normalize(parse(r['formula']))
            if '-'.join(c)!=s:continue
            v=d[d.system==s].iloc[0].to_dict()
            v.update(r);v['x1'],v['x2'],v['x3']=c.values()
            v['low'],v['high'],v['open_low'],v['open_high']=interval(r['Dmm']);replace.append(v)
        assert len(replace)>=5
        groups[name]=pd.concat([d[d.system!=s],pd.DataFrame(replace)],ignore_index=True)
    # Already digitized independent re-read of the full, conflicting Ca–Mg–Cu graph.
    b=pd.read_csv('data/bulk.csv',low_memory=False)
    r=b.query("source=='JiaoFig'");assert len(r)==22
    extra=[]
    for _,row in r.iterrows():
        v=d[d.system=='Ca-Cu-Mg'].iloc[0].to_dict()
        v['x1'],v['x2'],v['x3']=normalize(json.loads(row.composition)).values()
        v.update(low=row.low,high=row.high,open_low=row.open_low,open_high=row.open_high)
        extra.append(v)
    groups['Ca_Fig2']=pd.concat([d[d.system!='Ca-Cu-Mg'],pd.DataFrame(extra)],ignore_index=True)
    z=[]
    for k,ds in groups.items():
        for s,g in ds.groupby('system'):
            if len(g)<5 or len(pairs(g)[0])<3:continue
            sc=score_compositions(g[['x1','x2','x3']].to_numpy(),model[s])
            tab=pd.DataFrame({n:sc[n] for n in ['H','W','negP','A0','entropy']})
            rows,_=evaluate_series(g,tab,model[s])
            for row in rows:z.append(dict(test=k,**row))
    a=pd.DataFrame(z);save(a,R/'source_sensitivity.csv')
    m=a.groupby(['test','method']).agg(N=('n','size'),n=('n','sum'),pairs=('pairs','sum'),C=('C','mean'),known=('hit2','count'),hit=('hit2','mean')).reset_index()
    t=m[m.method=='W'].drop(columns='method').rename(columns={'C':'W','hit':'W_hit'}).set_index('test')
    for n in ['negP','H','entropy']:
        y=m[m.method==n].set_index('test');t[n]=y.C;t[n+'_hit']=y.hit
    t['delta']=t.W-t.negP
    save(t.reset_index(),R/'sensitivity.csv')
    print(t[['N','n','pairs','known','W','negP','H','delta']].round(4).to_string())
    # Conservatively merge publications sharing a known author/team.
    x=pd.read_csv(R/'systems.csv')
    x=x[x.kind.isin(['primary','bounds','baseline'])].copy()
    blocks={'Laws17':'Laws_Shamlaye','Shamlaye17':'Laws_Shamlaye','CoWB':'Lai','CoMoB':'Lai','PtUS18':'Na','PtUS18b':'Na','Duan08Be':'Duan','Duan08Ag':'Duan'}
    x['author_group']=x.source.map(lambda i:blocks.get(i,i))
    save(x[['system','source','origin','author_group','W','negP','difference']],R/'author_groups.csv')
    outputs=[]
    for block in ['origin','author_group']:
        t=x.groupby(block).difference.agg(['sum','count','mean'])
        for mode in ['equal_blocks','equal_systems']:
            arr=t['mean'].to_numpy(); rng=np.random.default_rng(20261228)
            ix=rng.integers(0,len(t),(10000,len(t)))
            if mode=='equal_blocks':mu=arr.mean();z=arr[ix].mean(1)
            else:mu=x.difference.mean();z=t['sum'].to_numpy()[ix].sum(1)/t['count'].to_numpy()[ix].sum(1)
            lo,hi=np.quantile(z,[.025,.975]);outputs.append(dict(block=block,mode=mode,n=len(t),delta=mu,lo=lo,hi=hi))
    save(outputs,R/'cluster_checks.csv')
if __name__=='__main__':analyze()
