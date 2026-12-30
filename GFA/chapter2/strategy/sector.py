from pilot import *
from scalar import Problem
def scalar_set(s,n=400):
    rr=pd.DataFrame(Problem(spec,s).sectors(n))
    rr['ref']=rr.mark.str[:-1];rr['side']=rr.mark.str[-1:].map({'+':'rich','−':'poor'})
    rr['mark']=rr.mark.str.replace('−','-')
    rr['rank']=rr.groupby('mode').P.rank().astype(int)
    return rr
def main():
    rows=pd.concat([scalar_set(s) for s in systems]);write('sector_roots',rows)
    for tag in ['alpha','third']:
        rr={s:g.sort_values('P').reset_index(drop=True) for s,g in rows[rows['mode']==tag].groupby('system',sort=False)}
        compare(rr,tag)
    a=get('A0_roots')
    for tag in ['alpha','third']:
        z=rows.loc[(rows['mode']==tag)&rows.system.isin(systems)].merge(a[['system','mark','at','beta']],on=['system','mark'],suffixes=('','_exact'))
        z['d_exact']=dist(pp(z),np.stack(z.at_exact.map(parse)))
        z['beta_relative']=z.beta/z.power
        print(tag,z[['d_exact','beta_relative']].describe())
        write(tag+'_error',z)
if __name__=='__main__':main()
