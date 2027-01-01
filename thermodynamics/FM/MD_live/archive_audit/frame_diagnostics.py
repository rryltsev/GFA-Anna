"""One-operation substitutions and approximate conditional uncertainty for A/B."""
from frames import *
import re
def records(s):return read(OUT/(s+'.csv'))
pc={r['source']:r for r in records('phase_qc')}
uc={r['source']:r for r in records('uncertainty') if r['quantity']=='H'}
cov={r['id']:r for r in records('coverage')}
orig={r['id']:r for r in records('lineage')}
state={}
series={};summ=[];table=[];coefs={};means={}
for i,r in orig.items():
    src=r['file']
    if src not in pc:continue
    t=pc[src];N=int(t['N'])
    assert t['sha']==r['sha'] and int(t['frames'])==301
    with np.load(CACHE/(t['sha']+'.npz')) as y:
        e,k,v,p=y['Epot'],y['Ekin'],y['V'],y['p']
        u=EV*(e+k)/N
        q=BAR*p*v/N
        o=y['O']
        exact=u-q
        sign=u+q
        h=y['H']
        # All shifts start from the same O at the old conversion constants.
        old_sign=legacy(e,k,-p,v,N)
        old_external=legacy(e,k,-1,v,N)
        post=h.mean()-o.mean()
        factors=dict(sign_only=(old_sign-o).mean(),constants_only=(exact-o).mean(),sign_and_constants=(sign-o).mean(),external_original_units=(old_external-o).mean(),external_all=post,
            extra_kin_pressure_if_doubled=2*EV*k.mean()/(3*N),instant_pV=q.mean(),pbar_times_Vbar=BAR*p.mean()*v.mean()/N,
            covariance_pV=BAR*np.mean((p-p.mean())*(v-v.mean()))/N,
            drop_zero=o[1:].mean()-o.mean(),thin_even=o[::2].mean()-o.mean(),thin_odd=o[1::2].mean()-o.mean(),
            last_only=o[-1]-o.mean(),last_external=h[-1]-h.mean(),interaction=(sign[-1]-h[-1])-(sign-h).mean())
        assert abs(factors['instant_pV']-factors['pbar_times_Vbar']-factors['covariance_pV'])<1e-10
        sem=float(uc[src]['sem_5ps'])
        flags=[]
        for name,key,target in [('p','p',1),('T','T',float(r['T_file'] or r['T_target'])),('H','H',None),('rho','rho',None)]:
            se,drift=block(y[key],50)
            if abs(drift)>3:flags.append(name+'_split')
            if target is not None and abs(y[key].mean()-target)>3*se:flags.append(name+'_target')
        if t['phase_qc']=='suspect':flags.append('structure')
        state[i]=dict(id=i,series=r['series'],flags='|'.join(flags),sem5=sem,source=src,**factors)
        series[i]=r['series']
        means[i]={k:float(t[k]) for k in ['H','O','U','E','K','PV','H_inst','pv_inst','H_prod']}
        summ.append(state[i])
save('operation_checks',summ)
for r in records('energy_terms'):
    if not r['H']:continue
    i=r['id'];c={e:float(n) for e,n in [p.split('=') for p in r['counts'].split()]}
    if r['series']=='A':
        alloy=i
        refs={s.split('/')[1]:s for s in cov[i]['refs'].split('|')}
    else:
        alloy=next(k for k in state if k.startswith(i+'/') and k.split('/')[1] not in c)
        refs={e:i+'/'+e for e in c}
    w={alloy:1,**{refs[e]:-v/sum(c.values()) for e,v in c.items()}}
    assert abs(sum(w.values()))<1e-12
    coefs[i]=w
    out=dict(series=r['series'],id=i,archive_id=r['archive_id'],T=r['T_file'],alloy=alloy,ref_weights=json.dumps({j:-w[j] for j in w if w[j]<0}),flags=' | '.join(j+' '+state[j]['flags'] for j in w if state[j]['flags']),sem5_if_independent=np.sqrt(sum((v*state[j]['sem5'])**2 for j,v in w.items())))
    for key in means[alloy]:
        out['alloy_'+key]=means[alloy][key]
        out['refs_'+key]=-sum(v*means[j][key] for j,v in w.items() if j!=alloy)
        out['delta_'+key]=out['alloy_'+key]-out['refs_'+key]
    for key in factors:out['mix_'+key]=sum(v*state[j][key] for j,v in w.items())
    out['weight_shift']=float(r['old_cell'])-float(r['H_record'])
    out['alloy_shift']=state[alloy]['external_all']
    out['refs_shift_signed']=out['mix_external_all']-out['alloy_shift']
    out['closure']=out['delta_H']-float(r['H_record'])-out['weight_shift']-out['alloy_shift']-out['refs_shift_signed']
    assert abs(out['closure'])<1e-6 and abs(float(r['H'])-out['delta_H'])<1e-8
    table.append(out)
save('frame_mixtures',table)
rows=[]
for i,x in coefs.items():
    for j,y in coefs.items():
        shared=sorted(x.keys()&y.keys())
        if shared:
            rows.append(dict(key1=i,key2=j,cov5_conditional=sum(x[k]*y[k]*state[k]['sem5']**2 for k in shared),shared='|'.join(shared)))
save('covariance_blocks_AB',rows)
print('Direct frame tests',len(summ),'states',len(table),'mixtures')

# Expose shared-endpoint alerts even for missing alloy trajectories.
items=records('coverage')
parents={r['id']:r['refs'].split('|') if r['refs'] else [] for r in items}
for key,w in coefs.items():
    if series[next(iter(w))]=='B':
        parents[next(iter(w))]=[k for k,v in w.items() if v<0]
for r in items:
    i=r['id']
    refs=parents[i]
    r['refs']='|'.join(refs)
    r['own_alerts_5ps']=state.get(i,{}).get('flags','')
    r['reference_alerts_5ps']=' | '.join(j+' '+state[j]['flags'] for j in refs if j in state and state[j]['flags'])
    r['reference_frames_missing']='|'.join(j for j in refs if j not in state)
    if r['own_alerts_5ps'] or r['reference_alerts_5ps']:
        r['reason']+=' | review trajectory or shared reference flags'
save('coverage',items)
