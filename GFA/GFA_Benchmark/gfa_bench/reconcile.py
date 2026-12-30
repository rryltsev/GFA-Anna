from .data import *
def match():
    d=json.load(gzip.open('raw/glass_ternary_hipt.json.gz'))
    df=pd.DataFrame(d['data'],columns=d['columns'])
    z=df[df.system=='CoVZr']
    x=np.array([list(parse(s).values()) for s in z.formula])
    q=[]
    for p in sorted(P('raw/access').glob('D03-CLEANED*.dat')):
        a=pd.read_csv(p,skipinitialspace=True)
        for kind in ['','_adjusted','_WDS']:
            if 'Co'+kind not in a:continue
            xyz=a[[e+kind for e in ['Co','V','Zr']]].to_numpy()
            if np.nanmedian(xyz.sum(1))<2:xyz=100*xyz
            for i,v in enumerate(xyz):
                q.append([p.name,i+2,kind,*v,a.peak_width.iloc[i]])
    a=pd.DataFrame(q,columns=['file','line','adjust','Co','V','Zr','width'])
    vec=a[['Co','V','Zr']].to_numpy()
    la=pd.concat([a[(a.adjust=='_adjusted')&a.file.str.contains('Sample'+str(k)+'_')] for k in [9,10,18]],ignore_index=True)
    err=abs(la[['Co','V','Zr']].to_numpy()-x).max(1)
    la['row']=z.index;la['error']=err;la['label']=z.gfa.to_numpy()
    la['check']=(la.width>.57)==la.label
    assert la.check.all() and err.max()<.000501
    save(la,'data/D03_scan_match.csv')
    print(la.groupby(['file','adjust']).agg({'row':'size','error':'max','check':'mean'}))
    print('matches',sum(err<.00051),'mismatch',sum((err<.00051)&~la.check))
    for p in P('raw/access').glob('M06-*.xlsx.dat'):
        a=pd.read_excel(open(p,'rb'),header=None)
        if a.shape[1]!=7:continue
        def cm(c):return tuple(sorted((k,round(float(v),5)) for k,v in c.items()))
        orig={cm(parse(r.formula)):r.phase for r in df.itertuples()}
        q=[]
        for i,row in a.iterrows():
            k=cm(dict(zip(row.iloc[:6:2],row.iloc[1:6:2])))
            q.append([p.name,i+1,'-'.join(x[0] for x in k),str(k),row.iloc[6],orig.get(k,'')])
        y=pd.DataFrame(q,columns=['file','row','system','key','M06','D03'])
        print(p,len(y),y.D03.ne('').sum(),sum(y.D03==y.M06))
        save(y,'data/'+p.name+'.csv')
    print('Ward:',len(P('raw/access/M01-glass.data.dat').read_text().splitlines())-1)
if __name__=='__main__':match()
