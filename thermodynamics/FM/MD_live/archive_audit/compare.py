from frames import *
import pandas as pd
from collections import defaultdict
def get(k):return read(OUT/(k+'.csv'))
def avg(a):return float(np.mean(list(a)))
def calc(x,r,p,keys):return {k:float(r[k])-sum(w*float(p[e][k]) for e,w in x.items()) for k in keys}
def test_samples():
    d=load(C/'series26/snapshots/20261231T210808Z/qc/qc.json')['replicas']
    cn={(r['state_id'],int(r['replica'])):r for r in d}
    an={(r['id'],int(r['replica'])):r for r in read(C/'al1565/review/thermal/replicas.csv')}
    records=[];byid=defaultdict(list);checkext=[]
    for t in get('pressure_volume'):
        if not t['source'].endswith('frames.npz'):continue
        path=(ROOT/t['source']).parent
        md=load(path/'meta.json');done=load(path/'done.json')
        i=md['state_id'];k=int(md['replica'])
        assert done['step']==80000 and done['status']=='completed'
        assert done['hashes']['frames.npz']==t['sha'] and done['hashes']['thermo.csv']==t['source_thermo'] and md['initial_sha256']==t['initial_hash']
        assert md['model_sha256']==load(C/'protocol.json')['model_sha256']
        assert {e:n for e,n in md['counts'].items() if n}=={e:int(n) for e,n in (z.split('=') for z in t['counts'].split())}
        row=dict(id=i,replica=k,seed=md['seed'],array=md['array_id'],slot=md['slot'],source=t['source'],counts=t['counts'],H_mean=float(t['H']),T_mean=float(t['T']),phase=t['phase_qc'],elapsed=done.get('elapsed_s'))
        if (i,k) not in cn and (i,k) not in an:
            with np.load(CACHE/(t['sha']+'.npz')) as series:
                flags=[]
                for key in ['H','rho','T','p']:
                    v=series[key];x=v-v.mean()
                    ac=np.correlate(x,x,'full')[len(v)-1:][:1500]
                    g=np.minimum.accumulate((ac/ac[0]).reshape(-1,2).sum(1))
                    g=max(1.,2*g[g>0].sum()-1.)
                    nb=2*(1500//math.ceil(5*g))
                    if nb<8:flags.append(key+':short');continue
                    se,ratio=block(v,3000//nb)
                    row[key+'_err']=se;row[key+'_ratio']=ratio
                    if abs(ratio)>3:flags.append(key+':drift')
                    if key in ['T','p'] and abs(v.mean()-(1565 if key=='T' else 1.01325))>3*se:flags.append(key+':off_target')
                row['flags']='|'.join(flags)
            checkext.append(row);continue
        use_cn=(i,k) in cn
        b=cn[i,k] if use_cn else an[i,k]
        assert md['seed']==int(b['seed']) and t['source_thermo']==b['thermo_sha256']
        with np.load(CACHE/(t['sha']+'.npz')) as y:
            for name,key in [('H','h'),('T','temperature_K'),('rho','density_g_cm3')]:
                width=int(b[key]['block_frames'] if use_cn else b[name+'_block_frames'])
                err,ratio=block(y[name],width)
                target=float(b[key]['mean'] if use_cn else b[name+'_mean'])
                referr=max(b[key]['sem'],b[key]['sem_2block']) if use_cn else max(float(b[name+'_sem']),float(b[name+'_sem_2block']))
                row[name+'_err']=err;row[name+'_ratio']=ratio;row[name+'_block']=width
                row[name+'_delta']=y[name].mean()-target
                assert abs(row[name+'_delta'])<1e-7 and abs(err-referr)<1e-7,(i,k,name,row[name+'_delta'],err,referr)
                row[name+'_n_over3']=sum(abs(block(y[name],b0)[1])>3 for b0 in (83,100,150,166,250,300,375,500))
            row['flags']='|'.join(b['flags']) if use_cn else b['flags']
            for w in [10,15,20,25,30]:t['last'+str(w)]=y['H'][-w*100:].mean()
        for field,alias in [('T','temperature_K' if use_cn else 'T'),('H','h' if use_cn else 'H'),('rho','density_g_cm3' if use_cn else 'rho')]:
            assert (abs(row[field+'_ratio'])>3)==(alias+':drift' in row['flags'])
        assert (abs(row['T_mean']-md['T_K'])>3*row['T_err'])==('off_target' in row['flags'])
        records.append(row);byid[i].append((t,row))
    assert len(records)==132 and len({a['seed'] for a in records})==132
    table={(v['id'],int(v['replica'])):v for v in read(C/'series26/final/blocks96.csv')}
    assert len(table)==96
    for r in records:
        if (r['id'],r['replica']) in table:
            b=table.pop((r['id'],r['replica']))
            for x in ['H','T']:
                r[x+'_vs_blocks96']=r[x+'_mean']-float(b[x+'_mean'])
                assert abs(r[x+'_vs_blocks96'])<1e-7
    assert not table
    save('replicas_C',records)
    if checkext:
        assert len(checkext)==93
        save('extension93',checkext)
    return byid,checkext
byid,ext=test_samples()
fields='E K U PV H O H_inst H_prod H_last Hi_last O_100 O_301 O_last interaction last10 last15 last20 last25 last30'.split()
def summarize(g):
    assert len(g)==3
    d={k:avg(float(t[k]) for t,row in g) for k in fields}
    d['sem_between']=np.std([r['H_mean'] for t,r in g],ddof=1)/3**.5
    d['sem_block']=np.linalg.norm([r['H_err'] for t,r in g])/3
    d['sem']=max(d['sem_between'],d['sem_block'])
    d['max_omit']=max(abs(d['H']-r['H_mean']) for t,r in g)/2
    return d
series={i:summarize(v) for i,v in byid.items()}
save('states_C',[dict(id=i,**v) for i,v in series.items()])
models=read(C/'series26/final/models29.csv')+read(C/'al1565/comparison/models9.csv')
old={r['code']:r for r in get('energy_terms') if r['series']=='A' and r['code']}
a_state={r['id']:r for r in get('replay_old') if r['series']=='A'}
mat=[];cov=[];coefs={};results=[];allc=[];delta=[]
obs=read(F/'r11b/observations129.csv')
miar=W/'MIAR_snapshot.csv'
wide={r['code']:r for r in read(miar) if r['coord']=='cell800'}
mkeys=['B-fixed','B-endmember','A-db','A-hybrid','B-ternary']
keys=['GRACE','M_V2','RK','CALPHAD']+mkeys
for r in models:
    i=r['id'];code=r.get('code',i);cn=i.isdigit();T=r['T_K']
    x={j:int(r['N_'+j])/800 for j in ('Cu' if cn else 'Al','Ni','Zr')}
    assert abs(sum(x.values())-1)<1e-12
    refs={j:f'REF-{j}-{T}' for j in x}
    coefs[code]={i:1,**{name:-x[j] for j,name in refs.items()}}
    new=calc(x,series[i],{j:series[l] for j,l in refs.items()},fields)
    sem=sum(w*w*series[l]['sem']**2 for l,w in coefs[code].items())**.5
    assert abs(sem-float(r.get('SEM_GRACE',r.get('SEM'))))<1e-7,(i,sem)
    assert abs(new['H']-float(r['GRACE']))<1e-7
    flags=r.get('thermal_flags',r.get('flags'))
    item=dict(delta_vs_release=new['H']-float(r['GRACE']),code=code,md_id=i,T=T,reference=float(r['experiment']),GRACE=new['H'],M_V2=float(r.get('M_V2_Muggianu',r.get('Miedema_V2'))),RK=float(r.get('RK',r.get('Deffrennes_V2_RK'))),CALPHAD=float(r['CALPHAD_A']),flags=flags,SEM=sem,**{k:wide[code][k] for k in mkeys})
    assert all(abs(float(wide[code][source])-item[dest])<1e-6 for source,dest in [('M','M_V2'),('RK','RK'),('CALPHAD','CALPHAD'),('GRACE','GRACE'),('reference','reference')])
    assert all(float(json.loads(wide[code]['x'])[j])==v for j,v in x.items())
    allc.append(dict(code=code,**new,sem=sem,closure=new['H']-new['E']-new['K']-new['PV'],max_omit=max(abs(w)*series[l]['max_omit'] for l,w in coefs[code].items())))
    if cn:
        a=old[code];z=a_state[a['id']]
        assert {j:int(n)/800 for j,n in (k.split('=') for k in a['counts'].split())}==x
        oldmix=float(a['H_record']);umix=float(a['U'])
        item.update(archive_id=i,old=oldmix,U_archive=umix,delta=new['H']-oldmix,processing=umix-oldmix,residual=new['H']-umix,alloy=series[i]['H']-float(z['H_record']),ref=new['H']-oldmix-series[i]['H']+float(z['H_record']),T_record=z['T_record'],pVbarA3=float(z['pV_inferred_bar_A3_atom']),dp_equiv_bar=float(z['pV_inferred_bar_A3_atom'])/avg(float(j['V']) for j,_ in byid[i]),PE_change=new['E']-float(a['E']),KE_change=new['K']-float(a['K']),PV_new=new['PV'])
        assert abs(item['residual']-item['PE_change']-item['KE_change']-new['PV'])<1e-9
        for role,A0,UA,OC,RC,OS,O301,RA in [
            ('alloy',float(z['H_record']),float(z['U']),series[i]['O'],series[i]['H'],series[i]['O_100'],series[i]['O_301'],None),
            ('refs',float(z['H_record'])-oldmix,float(z['U'])-umix,series[i]['O']-new['O'],series[i]['H']-new['H'],series[i]['O_100']-new['O_100'],series[i]['O_301']-new['O_301'],sum(v*float(a_state['triple/'+j+'/'+j+'_1568K']['H']) for j,v in x.items())),
            ('mix',oldmix,umix,new['O'],new['H'],new['O_100'],new['O_301'],None)]:
            mat.append(dict(id=i,role=role,RA_minus_OA=RA-A0 if RA is not None else None,RC_minus_RA=RC-RA if RA is not None else None,OA=A0,UA=UA,RA=RA,OC=OC,RC=RC,OC_300=OS,OC_301=O301,RC_minus_OC=RC-OC,UA_minus_OA=UA-A0,RC_minus_UA=RC-UA,RC_minus_OA=RC-A0,evidence='checkpoint; no alloy volumes' if role!='refs' else 'frames'))
    results.append(item)
for j in ('Cu','Ni','Zr'):
    a=a_state['triple/'+j+'/'+j+'_1568K'];c=series['REF-'+j+'-1566']
    mat.append(dict(id=j,role='pure',UA_minus_OA=float(a['U'])-float(a['O']),RC_minus_UA=c['H']-float(a['U']),RC_minus_OA=c['H']-float(a['O']),OA=a['O'],RA=a['H'],UA=a['U'],OC=c['O'],RC=c['H'],OC_300=c['O_100'],OC_301=c['O_301'],RC_minus_OC=c['H']-c['O'],RA_minus_OA=float(a['H'])-float(a['O']),RC_minus_RA=c['H']-float(a['H']),evidence='frames'))
for i,x in coefs.items():
    for j,y in coefs.items():
        if x.keys()&y.keys():
            cov.append(dict(code1=i,code2=j,covariance=sum(w*y.get(k,0)*series[k]['sem']**2 for k,w in x.items()),shared='|'.join(sorted(x.keys()&y.keys()))))
save('cross_replay',mat);save('covariance',cov);save('terms_C',allc);save('benchmark_C',results)
# Scores on common cells. Historical U is a diagnostic, not an accepted enthalpy.
scores=[];corr=[]
for family,group in [('CN',[x for x in results if x['code'].startswith('CN')]),('AN',[x for x in results if x['code'].startswith('AN')])]:
    for g in [group,[r for r in group if not r['flags']]]:
        for model in keys+(['old','U_archive'] if family=='CN' else []):
            sel=[z for z in g if z.get(model) not in ('',None)]
            if not sel:continue
            methods=[model] if len(sel)==len(g) else keys[:4]+[model]
            for m in methods:
                err=np.array([float(z[m])-z['reference'] for z in sel])
                scores.append(dict(set=family+str(len(g)),mask='full' if len(sel)==len(g) else model,method=m,n=len(sel),MAE=abs(err).mean(),RMSE=np.sqrt((err**2).mean()),bias=err.mean(),maxAE=abs(err).max(),worst=sel[abs(err).argmax()]['code'],status='different T, diagnostic' if m in ['old','U_archive'] else ('MIAR sensitivity' if m in mkeys else 'cell')))
    if family=='CN':
        for name,g in [('all',group),('no_flags',[z for z in group if not z['flags']]),('holdout',[z for z in group if int(z['archive_id']) not in (671,673,675,677)]),('except_671_673',[z for z in group if int(z['archive_id']) not in (671,673)])]:
            for y in ['alloy','delta','residual']:
                v=np.array([r[y] for r in g])
                corr.append(dict(mask=name,n=len(g),quantity=y,MAE=abs(v).mean(),RMSE=np.sqrt((v**2).mean()),max_abs=max(abs(v)),worst=g[np.argmax(abs(v))]['code'],r_T=np.corrcoef(v,[float(r['T_record']) for r in g])[0,1],r_inferred_pV=np.corrcoef(v,[r['pVbarA3'] for r in g])[0,1]))
save('scores',scores);save('sensitivity',corr)
# Local snapshot and the actual checkout. Do not pool technical singletons.
local=[];status=[];bench={z['code']:z for z in results}
for name,base in [('control',F),('working',OUT.parent)]:
    p=base/'production/r10'
    j=load(p/'summary.json')
    for f in p.glob('*/r*/thermo.csv'):
        d=f.parent;sid=d.parent.name;tab=pd.read_csv(f);q=d/'quality.json'
        row=dict(snapshot=name,id=sid,rep=d.name,step=tab.step.iloc[-1],source=f.relative_to(ROOT).as_posix(),use='diagnostic_only' if sid in j['single_controls'] else 'incomplete')
        if q.exists() and (d/'done.json').exists():
            qc=load(q);v=tab[tab.step>50000]
            assert len(v)==3000 and np.all(np.diff(v.step)==10)
            h=((v.Epot_eV+v.Ekin_eV)*EV/800+BAR*1.01325*v.V_A3_atom).mean()
            row.update(H=h,stored_H=qc['mean_h']*EV,error=h-qc['mean_h']*EV,cluster=qc['max_cluster'],msd10=qc['msd']['10ps']['all_A2'],flags=str(qc['flags']))
            if sid not in j['single_controls']:row['use']='approved_state' if j['states'][sid]['accepted'] else 'partial_group'
        local.append(row)
    for r in obs:
        sid=r['md_id'];s=j['states'].get(sid,{})
        status.append(dict(snapshot=name,**r,complete_extension_starts=sum(a['id']==sid for a in ext),local_reps=s.get('completed'),local_accepted=s.get('accepted'),verified=bench.get(r['code'],{}).get('GRACE',s.get('dH') if s.get('accepted') else None)))
assert len(obs)==129 and len(set(r['md_id'] for r in obs))==128
assert Counter(r['system'] for r in obs)=={'Al-Ni-Zr':75,'Cu-Ni-Zr':29,'Al-Cu-Zr':25}
save('observations',status);save('local_D',local)
for a in get('energy_terms'):
    oldmix=float(a['H_record']);code=a['code'];reference=float(a['old_reference']) if a['old_reference'] else None
    current=next((float(z['H_exp_kJ_mol']) for z in obs if z['code']==code),None)
    new=bench.get(code,{}).get('GRACE')
    delta.append(dict(series=a['series'],id=a['id'],code=code,archive_id=a['archive_id'],T_file=a['T_file'],T_new=bench.get(code,{}).get('T'),old=oldmix,recovered_cell=a['old_cell'],U=a['U'],external=a['H'],accepted_old=None,new_status='published' if new is not None else ('pending' if current is not None else 'unmatched'),new=new,delta=new-oldmix if new is not None else None,exp_old=reference,exp_current=current,exp_shift=current-reference if current is not None and reference is not None else None,bias_old=oldmix-reference if reference is not None else None,bias_fixed_new_exp=oldmix-current if current is not None else None,decision=a['decision']))
for r in obs:
    if r['code'] not in old:delta.append(dict(series=r['md_series'],code=r['code'],T_new=r['T_K'],exp_current=r['H_exp_kJ_mol'],new=bench.get(r['code'],{}).get('GRACE'),decision='accept' if r['code'] in bench else 'diagnostic_only',new_status='published' if r['code'] in bench else 'pending'))
save('benchmark_delta',delta)
print('Verified',len(results),'comparisons',len(cov),'within-group covariances')
