"""Reconstruct the common factor of paired Theta, recalculate the Co section and Gallego map."""
import re
from pilot import *

def check_ni():
    q=pd.read_csv(data/'Ni.csv',encoding='utf-8')
    obs=read('observations').query("series=='Ni290'").reset_index(drop=True)
    rows=[]
    for i,t in q.iterrows():
        # The source table prints "Z" instead of "Zr" once.
        al,ni,zr=map(int,re.search(r'Al(\d+)Ni\s*(\d+)Zr?(\d+)',t.iloc[0]).groups())
        at=f'{zr}/{ni}/{al}'
        D=str(t.iloc[1]).replace('˂','<').replace(' ','')
        assert at==obs.at[i,'at'] and D==obs.at[i,'D']
        th1,th2=t['ΘNi-Zr'],t['ΘAl-Zr']
        abs_M=np.sqrt(th1*th2)
        rows.append(dict(row=i+1,at=at,D=D,theta_Ni=th1,theta_Al=th2,abs_M=abs_M,
                         G=t['ΔGmix'],H=t['ΔHmix'],P=t['PHSS'],
                         err_G=abs(abs_M-abs(t['ΔGmix'])),err_P=abs(abs_M-abs(t['PHSS']))))
    write('theta_Ni',rows)
    df=pd.DataFrame(rows)
    assert len(df)==36 and df.err_G.max()<.010
    print('Ni: maximum abs(abs_M-abs_G)',df.err_G.max())

def check_co():
    q=pd.read_csv(data/'Co.csv',encoding='utf-8',header=1,nrows=8)
    obs=read('observations').query("series=='Co306'").reset_index(drop=True)
    rz,rc,ra=System('Zr-Co-Al').r
    rows=[]
    for i,t in q.iterrows():
        x,y,z=map(int,re.search(r'Zr(\d+)Co(\d+)Al(\d+)',t.iloc[0]).groups())
        assert z==16 and x==51+i and y==84-x
        at=f'{x}/{y}/{z}'
        D=int(re.search(r'(\d+)\[306\]',t.iloc[1]).group(1))
        assert at==obs.at[i,'at'] and D==int(obs.at[i,'D'])
        sigma,sc,H=t.iloc[2:5]
        P=H*sigma*sc
        gamma=(y*rc-x*rz)/(z*ra-x*rz)
        rows.append(dict(at=at,Zr=x,D=D,sigma=sigma,sc=sc,H=H,P=P,gamma=gamma,theta=P*gamma,
                         P_printed=t.PHSS,theta_printed=t['Co-Zr']))
    write('theta_Co',rows)
    df=pd.DataFrame(rows)
    assert df.loc[df.theta.idxmin(),'Zr']==55 and np.all(np.diff(df.P)>0)
    print(df[['at','D','P','gamma','theta']].round(5).to_string(index=False))

def check_gallego():
    s='Zr-Ni-Al'
    m=System(s,'Gallego')
    old=read('candidates').query("system==@s and map=='Gallego'").reset_index(drop=True)
    actual=roots(m)
    costs=dist(pp(old)[:,None,:],pp(actual)[None,:,:])
    rows=[]
    for i,j in zip(*linear_sum_assignment(costs)):
        t=old.iloc[i];r=actual.iloc[j];p=m.P(parse(t['at']))
        rows.append(dict(branch=t.branch,reported=t['at'],P_reported=t.P,P_calc=p,
                         abs_err_P=abs(t.P-p),stationary=r['at'],mark=r.mark,
                         P_stationary=r.P,curv_u=r.curv_u,curv_v=r.curv_v,d=costs[i,j]))
    df=pd.DataFrame(rows)
    assert len(df)==6 and df.abs_err_P.max()<.038
    print(df.round(6).to_string(index=False))
    write('Gallego_Ni',df)

if __name__=='__main__':
    check_ni()
    check_co()
    check_gallego()
