"""Second readings after freeze. Do not change main calculations."""
from round8.strict import P,sha,js,write
import sys,pandas as pd,numpy as np
base=P('round9');r=base/'review10';d=base/'w10';i=d/'supp'
def main():
    z=pd.read_csv(d/'ir_regions.csv')
    a=z[(z['case']=='base')&z.label.notna()].reset_index(drop=True)
    assert len(z[z['case']=='base'])==14
    assert a.label.to_list()==['Ir4Ni11Ta5','Ir5Ni7Ta8','Ir8Ni7Ta5','Ir0.6Ni0.4Ta3']
    coords=np.array([[435,409],[405,530],[495,537],[291,656]])
    delta=coords-a[['xbar','ybar']].values
    err=np.linalg.norm(delta,axis=1)
    assert max(err)<1.41
    print('Ir centres',err.round(4))
    b=pd.read_csv(i/'Wu_Dc.csv')
    assert b.alloy.tolist()=='Al86Ni9Y5 Al86Ni9Gd5 Al86Ni9Sm5 Al86Ni9Ce5 Al86Co9Y5 Al86Ni9La5 Al86Fe9Y5 Al86Ni9Er5 Al86Ni9Pr5'.split()
    readings=np.array([695,648,619,567,554,486,426,408,305])
    assert np.max(abs(readings[:,None]-b[['Dc5_um','Dc4_um']].values))<.5
    print('Wu differences (um)',np.round(np.max(abs(readings[:,None]-b[['Dc5_um','Dc4_um']].values),axis=0),4))
    path=r/'sha256.json'
    if '--record'in sys.argv:
        assert not path.exists()
        hashes=js(d/'manifest.json')['sha256']
        docs=[d/'ir_regions.csv',i/'Ir1b.png',i/'Wu_Dc.csv',i/'3396_gr4_lrg.jpg',i/'3396_gr5_lrg.jpg',i/'Ir2.png',i/'Ir3.png',i/'Ir6part.png']
        assert all(sha(p)==hashes[p.as_posix()]for p in docs)
        write(path,{p.as_posix():sha(p) for p in docs+[d/'manifest.json',r/'compare.py',r/'README.md']})
    for p,h in js(path).items():assert sha(p)==h,p
if __name__=='__main__':main()
