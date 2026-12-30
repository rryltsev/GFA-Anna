"""Post hoc audit of the 39 signed pair margins at f=.15. No refitting."""
from round9.w06.geometry import D,inputs,f,curve,solve,np,pd,sys
from collections import Counter
def check():
    m,d,ref,X,y,pts,new=inputs()
    i,j=np.where(y[:,None]<y)
    codes=np.array(['loss','tie','win'])
    def signs(s):return np.sign(np.round(s[...,j]-s[...,i],9)).astype(int)
    def flags(v):return '|'.join(codes[np.unique(v)+1])
    def scores(z):return -50*abs(z[:,None,:]-X[None,:,:]).sum(2)
    def run(k):
        t=pd.read_csv(D/'centres.csv').query('case==@k').sort_values('centre')
        return curve(t[['z_Mg','z_Yb','z_Zn']].values,X)
    refh=curve(m['centres']['H'],X);ref8=run('R8')
    np.testing.assert_allclose(ref8,run('anchor'),rtol=0,atol=1e-9)
    b8=signs(ref8);bh=signs(refh)
    assert Counter(zip(bh,b8))=={(1,1):29,(0,0):4,(0,1):2,(0,-1):4}
    # Signs via the full composition metric, using the conservative projections.
    p=pd.read_csv(D/'partition.csv')[['Mg_probe','Yb_probe']].to_numpy()
    cover=signs(scores(np.column_stack([p,1-p.sum(1)])))
    # Independent construction of witnesses from strict support points.
    h=np.array(m['centres']['H'][1]);r=np.array(m['radii']);q=r/r.mean()
    a=np.array([(i,j,200-i-j)for i in range(201)for j in range(201-i)])/200
    z=(h-f*a)/(1-f)
    dv=((z-a)**2)@q
    c=np.ones(len(z),bool)
    for v in pts.values:c&=(((z-v)**2)@q-dv>=1e-9)
    c&=(z.min(1)>0)
    assert c.sum()==1458
    options=signs(scores(z[c]))
    rows=[]
    for k,(a0,b0)in enumerate(zip(i,j)):
        use=flags(cover[:,k]);found=flags(options[:,k])
        assert set(found.split('|'))<=set(use.split('|'))
        rows.append([d.formula.at[b0],d.formula.at[a0],refh[b0]-refh[a0],ref8[b0]-ref8[a0],codes[bh[k]+1],codes[b8[k]+1],int(bh[k]!=b8[k]),use,found])
    frame=pd.DataFrame(rows,columns='D2 D1 H_margin H15_margin H H15 changed outer_signs synthetic_witness'.split())
    # At exactly 10 at.% Mg the score of Yb70Zn25Mg5 ties both 20%-Zn leaders.
    extra=np.array([.10,.525,.375]);a0=(h-(1-f)*extra)/f
    assert min(a0)>0 and abs(sum(a0)-1)<1.e-12
    trial=pts.copy();trial.loc['synthetic_only']=a0
    sol=[solve(np.array(v),trial,m)[0]for v in m['centres']['H']]
    np.testing.assert_allclose(extra,sol[1],atol=1e-11,rtol=0)
    cases=np.vstack((options,signs(curve(sol,X))))
    assert all(flags(cases[:,l])==flags(cover[:,l]) for l in range(39))
    assert sum('|'in t for t in frame.outer_signs)==14
    print('Tie witness, theory only',a0)
    file=D/'pairs.csv'
    if '--record'in sys.argv:
        assert not file.exists()
        frame.to_csv(file,index=False)
    pd.testing.assert_frame_equal(frame,pd.read_csv(file),rtol=0,atol=1.e-9)
    print(frame.groupby(['outer_signs','synthetic_witness']).size().to_string())
    print(frame[frame.changed>0].to_string(index=False))
if __name__=='__main__':check()
