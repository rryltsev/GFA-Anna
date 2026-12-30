from dataio import *
import argparse
T=L/'third'
def parse(s):
    tokens=re.findall(r'([A-Z][a-z]?)([0-9.]+)',s)
    assert tokens and ''.join(a+b for a,b in tokens)==s
    assert len(tokens)==len(set(a for a,b in tokens))
    assert all(a in ELEMENTS[:100] and Fraction(b)>=0 for a,b in tokens)
    vals={a:Fraction(b)for a,b in tokens if Fraction(b)>0}
    n=sum(vals.values())
    return {a:val/n for a,val in vals.items()},float(n),len(tokens)-len(vals)
def key(v):
    return '-'.join(sorted(v))+'|'+'|'.join(str(v[e])for e in sorted(v))
def prepare(out):
    src=T/'papers/1-s2.0-S0022309322004422-mmc1.csv'
    assert sha(src)=='061912f43c30ea732e53ea0985c80493b32be6a540c33a0353918fd0afb412d7'
    d=read(src).rename(columns={'Dmax(mm)':'Dmax'});d.insert(0,'row',np.arange(1,len(d)+1))
    assert d.shape==(1888,3) and d.Dmax.min()==1
    p=[parse(s) for s in d.formula]
    X=np.array([[float(v.get(e,0))for e in ELEMENTS[:100]] for v,_,_ in p])
    assert X.min()==0 and np.max(abs(X.sum(1)-1))<1e-14
    h=pd.concat([d,pd.DataFrame(X,columns=ELEMENTS[:100])],axis=1)
    write(out/'z22_matrix.csv',h)
    d['sum']=[n for _,n,_ in p];d['zero_terms']=[m for _,_,m in p]
    d['system']=['-'.join(sorted(v))for v,_,_ in p];d['key']=[key(v)for v,_,_ in p]
    d['review']=abs(d['sum']-100)>.5
    d['duplicate_composition']=d.duplicated('key',keep=False)
    d['normalization']=np.where(d['sum']<2,'fraction-like','at%-like')
    write(out/'z22_formulas.csv',d);write(out/'z22_anomalies.csv',d[(d['sum']!=100)|(d.zero_terms>0)|d.duplicate_composition])
    print(len(d),'rows',d.key.nunique(),'normalized,',d.duplicate_composition.sum(),'duplicate rows',d.review.sum(),'flagged',d.zero_terms.sum(),'zeros')
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=P,required=True);prepare(p.parse_args().out)
