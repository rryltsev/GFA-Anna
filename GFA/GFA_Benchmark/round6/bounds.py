"""Independent rereading of two auxiliary threshold series. Never used for fitting."""
from round6.cohort import *
def main():
    d=read();q=check('design')
    data=pd.read_csv(R/'transition/thresholds.tsv',sep='\t')
    fixed=[('Nb-Ni-Sb',x,3,x in (0.2,0.5,1)) for x in (0.2,0.5,1,2,3,5,7.7)]
    fixed+=[('B-Fe-P',x,1.10 if x==13 else 1,x==13) for x in (4,8,12,13,16)]
    assert len(fixed)==len(data)
    rows=[]
    for row,(s,x,v,am) in zip(data.itertuples(),fixed):
        assert s not in set(q['excluded']+q['primary'])
        at={'Nb':(100-x)*5/13,'Ni':(100-x)*8/13,'Sb':x} if s=='Nb-Ni-Sb' else {'B':x,'Fe':80,'P':20-x}
        y=parse(row.formula);assert set(y)==set(at) and max(abs(y[k]-at[k]) for k in at)<1e-7
        a,b,lo,hi=interval(row.Dmm)
        if am:assert a==v and b==np.inf and not lo
        else:assert b==v and hi
        rows.append(dict(system=s,formula=row.formula,threshold=row.Dmm,low=a,high=b,open_low=lo,open_high=hi,doi=row.doi,location=row.location,
              XRD='halo' if am else 'weak peaks' if s=='B-Fe-P' and x in (8,12) else 'crystalline peaks',status='bounds only'))
    t=pd.DataFrame(rows).assign(target='Dmax_mm')
    assert {s:len(pairs(g)[0]) for s,g in t.groupby('system')}=={'Nb-Ni-Sb':12,'B-Fe-P':4}
    assert not set(t.doi)&set(d.originating_doi)
    save(t,R/'bounds_verified.csv')
    print('12 additional threshold observations, 16 pairs. Not included in the numerical series.')
if __name__=='__main__':main()
