"""Original data and checks. No loading serialized estimators, test labels never enter fits."""
from dataio import *
import argparse
from parse_z22 import prepare,key,T
from zipfile import ZipFile
from io import BytesIO
from scipy.spatial.distance import cdist
COMMIT='f2714bea876eae687f19a26cf46ad64e8b47ba42'
# He et al., JNCS 690, 124254, Table 2, p. 9. (R2 mean, best, RMSE mean, best, MAE mean, best).
PRINT={
'Ours without HAGC':(.838,.841,2.448,2.423,1.630,1.604),
'Ours with Original GATv2':(.835,.842,2.469,2.419,1.665,1.638),
'Ours without Mamba':(.834,.840,2.476,2.434,1.720,1.689),
'Ours without AttnPooling':(.817,.821,2.605,2.575,1.804,1.795),
'Ours without GlobalDesc (z)':(.804,.813,2.692,2.627,1.892,1.857),
'Ours without GraphStats (t)':(.836,.841,2.462,2.424,1.739,1.712),
'Ours without Original XGB':(.841,.844,2.429,2.403,1.748,1.726),
'ours(fullmodel)':(.858,.867,2.285,2.221,1.613,1.564),
'ours_cutmix':(.868,.874,2.221,2.158,1.565,1.548),
'ours_mixup':(.882,.899,2.089,1.929,1.496,1.421)}
BASE={'RandomForest':(.775,2.942,2.095),'KNN':(.717,3.462,2.259),'GBDT':(.777,2.758,1.911),
      'CatBoost':(.752,2.792,2.115),'LightGBM':(.791,2.687,1.940),'XGBoost':(.793,2.631,1.910)}
def statistics(test,files,readz,out):
    a=[];b=[]
    for f in files:
        if not (f.startswith('checkpoints/')and f.endswith('.csv')and 'predictions_'in f):continue
        t=readz(f);k=f.split('/')[-2];seed=int(re.search(r'seed(\d+).csv',f)[1])
        assert k in PRINT and len(t)==len(test)
        np.testing.assert_allclose(t.y_true,test.Dmax,atol=2.e-6)
        for col in ['y_nn','y_pred']:
            mse=((t[col]-t.y_true)**2).mean()
            a.append(dict(model=k,seed=seed,stage=col,n=len(t),R2=1-mse/t.y_true.var(ddof=0),RMSE=mse**.5,MAE=abs(t[col]-t.y_true).mean()))
    write(out/'m11_scores.csv',a)
    a=pd.DataFrame(a);assert len(a)==140
    def compare(k,metric,stat,arch,pdf):
        b.append(dict(model=k,metric=metric,statistic=stat,archive=arch,article=pdf,delta=arch-pdf,same_3digits=abs(arch-pdf)<.0005000001))
    for k,t in a[a.stage=='y_pred'].groupby('model'):
        assert set(t.seed)==set(range(1,8))
        for j,m in enumerate(['R2','RMSE','MAE']):
            compare(k,m,'mean',t[m].mean(),PRINT[k][2*j])
            compare(k,m,'best',t[m].max() if j==0 else t[m].min(),PRINT[k][2*j+1])
    baselines=readz('baseline_models_comparison/table2_baseline_regressor_results.csv')
    for _,r in baselines.iterrows():
        for j,m in enumerate(['R2','RMSE','MAE']):
            compare(r.iloc[0],m,'baseline',r[m],BASE[r.iloc[0]][j])
    write(out/'m11_table2.csv',b)
    z=pd.DataFrame(b)
    print('Table2',len(z),int(z.same_3digits.sum()),'same within rounding')
    print(z[~z.same_3digits].groupby('model').size().to_dict())
def main(base,out):
    out.mkdir(parents=True,exist_ok=True)
    d=read(base/'labels.csv')
    zh=prepare(out)
    with ZipFile(T/'m11/GMR-Net.zip') as arc:
        root='GMR-Net-'+COMMIT+'/'
        files=[f[len(root):]for f in arc.namelist() if f.startswith(root) and not f.endswith('/')]
        def table(file):return pd.read_csv(BytesIO(arc.read(root+file)),float_precision='round_trip',encoding='utf-8-sig')
        data={k:table('data/'+k+'_data.csv') for k in ['train','test','mixup_train','cutmix_train']}
        statistics(data['test'],files,table,out)
    elements=list(data['test'].columns[1:-1]);assert len(elements)==45
    train=data['train'];test=data['test']
    assert len(train)==792 and len(test)==198
    info=[];dups=[];overlap=[];changes=[];aug=[]
    def group(v):return len(v.split('|')[0].split('-'))
    def formula(t):return ''.join(k+format(100*t[k],'.10g')for k in elements if t[k]>0)
    def scan(k,dataset):
        for system,p in d.groupby('system'):
            q=dataset[dataset.system.map(lambda r:set(system.split('-'))<=set(r.split('-')))]
            for t in q.itertuples():
                exact=p[p.key==t.key];same=t.system==system
                for r in list(exact.itertuples())or[None]:
                    overlap.append(dict(dataset=k,system=system,row=t.row,source_formula=t.formula,source_mm=t.Dmax,source_key=t.key,
                        kind='exact'if r else 'same_system'if same else 'superset',synthetic=k in ['mixup_train','cutmix_train']and t.row>792,
                        obs_id=r.obs_id if r else '',formula=r.formula if r else '',measured=r.low if r else np.nan,
                        agrees=(t.Dmax==r.low)if r else ''))
    scan('Z22',zh)
    a=zh.groupby('key').Dmax.agg(['size','min','max','nunique']).reset_index()
    write(out/'z22_repeats.csv',a[a['size']>1])
    for name,df in data.items():
        assert list(df.columns[1:-1])==elements and df['index'].is_unique
        v=df.sort_values('index').reset_index(drop=True);n=len(v)
        assert np.array_equal(v['index'],np.arange(1,n+1)) and v[elements].min().min()>=0
        props=pd.DataFrame([dict(row=int(row['index']),formula=formula(row),Dmax=row.Dmax,
                key=key({k:Fraction(str(row[k]))/sum(Fraction(str(row[j]))for j in elements)for k in elements if row[k]>0})) for _,row in v.iterrows()])
        props['system']=props.key.str.split('|',regex=False).str[0]
        scan(name,props);write(out/('m11_'+name+'.csv'),props)
        if name in ['train','test']:
            alt=read(L/'assets/xlit'/('M10_'+name+'_data2.csv'))
            np.testing.assert_allclose(alt[elements+['index']],v[elements+['index']],atol=0,rtol=0)
            for i in np.where(abs(v.Dmax-alt.Dmax)>1.e-10)[0]:
                changes.append(dict(part=name,row=int(v.iloc[i]['index']),formula=formula(v.iloc[i]),m11_mm=v.Dmax[i],m10_mm=alt.Dmax[i]))
        if 'mix' in name:
            assert n==942
            np.testing.assert_array_equal(v.Dmax[:792],train.Dmax)
            drift=abs(v[elements].values[:792]-train[elements].values)
            aug.append(dict(dataset=name,reference_rows=792,added_rows=n-792,max_difference_composition=drift.max(),unchanged_targets=len(train)))
        info.append(dict(dataset=name,n=n,unique=props.key.nunique(),n_elements=(v[elements].max()>0).sum(),Dmin=v.Dmax.min(),Dmax=v.Dmax.max(),sum_min=v[elements].sum(1).min(),sum_max=v[elements].sum(1).max()))
        if name!='test':
            A=v[elements].values;B=test[elements].values
            D=50*cdist(A/A.sum(1,keepdims=True),B/B.sum(1,keepdims=True),metric='cityblock')
            for i,j in zip(*np.where(D<=1.e-9)):
                dups.append(dict(training=name,train_row=i+1,test_row=j+1,formula=formula(v.iloc[i]),train_mm=v.Dmax.iloc[i],test_mm=test.Dmax.iloc[j],distance_atpct=D[i,j],synthetic=i>=792))
    obs=pd.DataFrame(overlap)
    write(out/'matches.csv',obs);write(out/'m11_input_report.csv',info);write(out/'m11_augmented.csv',aug)
    write(out/'m11_vs_m10.csv',changes);write(out/'m11_train_test.csv',dups)
    print(obs.groupby(['dataset','kind']).size().to_dict())
    print('label mismatches',obs[(obs.kind=='exact')&(obs.agrees==False)].groupby('dataset').size().to_dict())
    x=pd.concat([train,test],ignore_index=True);counts=(x[elements]>0).sum().sort_values(ascending=False)
    assert counts.iloc[:3].to_dict()==dict(Cu=567,Zr=376,Al=367)
    write(out/'m11_counts.csv',counts.rename('count').rename_axis('element').reset_index())
    q=pd.cut(x.Dmax,[0,5,10,20,35]).value_counts(sort=False)
    write(out/'m11_fig1.csv',pd.DataFrame(dict(interval=q.index.astype(str),rows=q.values,observed_pct=q.values/len(x)*100,printed_pct=[66.46,19.77,10.51,3.33])))
    write(out/'m11_test_leakage.csv',[dict(**r)for r in dups if r['training']=='train'])
    dump(out/'sources.json',dict(m11_commit=COMMIT,repository='https://github.com/YongChaoLiang/GMR-Net/tree/'+COMMIT,sha256_gmr=sha(T/'m11/GMR-Net.zip'),Z22_si='https://ars.els-cdn.com/content/image/1-s2.0-S0022309322004422-mmc1.csv',sha256_z22=sha(next((T/'papers').glob('*.csv'))),article_files=js(T/'papers/sources.json')))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',type=P,required=True);p.add_argument('--out',type=P,required=True)
    a=p.parse_args();main(a.base,a.out)
