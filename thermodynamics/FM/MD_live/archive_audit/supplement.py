from frames import *
from collections import defaultdict
import pandas as pd,re,datetime as dt
def rows(n):return read(OUT/(n+'.csv'))
def data(n):return pd.read_csv(OUT/(n+'.csv'))
def score(g,col,mask,method):
    d=g[col].astype(float)-g.old_reference.astype(float)
    return dict(sample=mask,method=method,n=len(g),MAE=d.abs().mean(),RMSE=np.sqrt((d**2).mean()),bias=d.mean(),maxAE=d.abs().max(),worst=g.loc[d.abs().idxmax(),'id'])
e=data('energy_terms')
tab=[]
for kind in ['binary','triple','B']:
    sel=e[e.series=='B'] if kind=='B' else e[e.id.str.startswith(kind+'/')&e.archive_id.notna()]
    for tag,g in [('full',sel),('frames',sel.dropna(subset=['H'])),('after_screen',sel[(sel.decision=='reprocess')&sel.H.notna()])]:
        if g.empty:continue
        for col in ['H_record','old_cell','U','H']:
            if g[col].notna().all():tab.append(score(g,col,kind+'_'+tag,col))
save('historical_scores',tab)
T=S/'chapter1/audit/ChapterComparison/input'
rev94={r['code']:r for r in read(F/'r10/binary94.csv')}
mapping={r['id_A']:r for r in read(T/'CN119.csv') if r['id_A']}
mapping.update({r['matching_row']:r for r in read(T/'AN91.csv') if r['matching_row']})
archive={r['id']:r for r in read(T/'archive157.csv')}
index=[];groups=defaultdict(list)
for r in rows('lineage'):
    if r['series']!='A':continue
    ix=r['archive_id']
    c={j:int(n) for j,n in [z.split('=') for z in r['counts'].split()]}
    groups[r['block'] if 'block' in r else r['id'].split('/')[0],r['part']].append(r)
    t=rev94.get(ix,{})
    u=mapping.get(ix,{})
    b=archive.get(ix,{})
    second=b.get('pair','').split('-')[-1]
    x=c.get(second,0)/sum(c.values()) if second else None
    index.append(dict(uid=r['id'],id=ix,code=u.get('code',r['code']),T_archive=r['T_appendix'],T_file=r['T_file'],T_log=r['T_target'],T_revised=t.get('T',u.get('T_K',r['T_revised'])),xB_chapter=b.get('xB'),xB_revised=t.get('xB'),xB_generated=x,actual_counts=r['production_counts'] or r['melt_counts'],metadata_counts=r['counts'],revised_decision=t.get('decision'),sum_formula=r['formula_sum'],revised_cell_match=all(int(u['N_'+j])==n for j,n in c.items()) if u else None))
save('identity',index)
save('collisions',[dict(block=b,formula=f,keys=' | '.join(r['id'] for r in g),temperatures=' '.join(r['T_file'] for r in g),n=len(g)) for (b,f),g in groups.items() if len(g)>1])
# Check actually merged keys, repeated checkpoints and output after truncation.
base=load(M/'md_checkpoint_triple.json')
merged={k:v for k,v in base.items() if v['status']=='completed'}
for system in ['Ni-Zr-Al','Cu-Al-Zr','Cu-Ni-Zr','Y-Al-Ga','Y-Ga-Ge','Al-Ge-Fe','Ag-Cu-Ga','Zn-Ni-Sn','In-Au-Ga','Li-Ag-Sb']:
    p=M/f'md_checkpoint_triple_{system}.json'
    if p.exists():
        for k,v in load(p).items():
            if v['status']=='completed':merged.setdefault(k,v)
assert merged==load(M/'md_checkpoint_triple_full.json')
jobs=read(OUT/'lineage.csv')
sacct=pd.read_csv(W/'sacct.txt',sep='|')
paid=[]
for j in sacct[sacct.JobName=='md'].to_dict('records'):
    file=M/'logs/slurm_out'/('md_'+str(j['JobID'])+'.out')
    s=file.read_text(encoding='utf8',errors='replace')
    ids=[r for r in jobs if file.name+':' in r['log']]
    gpu=re.search(r'gres/gpu=(\d+)',j['AllocTRES'])
    j['State']=j['State'].split(' by ')[0]
    paid.append(dict(**j,series='triple' if 'md_triple' in s else ('binary' if 'stucture/md/' in s else 'unassigned'),outputs=len(ids),GPUh=j['ElapsedRaw']*int(gpu[1])/3600 if gpu else None))
save('slurm_A',paid)
save('slurm_C',[dict(zip(['job','state','code','elapsed_s','start','end','resources'],s.split('|'))) for s in (W/'jobsC.txt').read_text(encoding='utf8').splitlines() if re.match(r'^\d+_.*\|[A-Z]+\|\d+:\d+\|',s)])
r=data('replay_old')
raw=data('phase_qc')
# Candidate production rows in §4–5 canonical form; retain the full stress separately in each NPZ.
norm=W/'normalized';norm.mkdir(exist_ok=True)
rec=[];alerts=[];rd=[]
for row in rows('phase_qc'):
    p=ROOT/row['source'];n=int(row['N']);h=row['sha']
    if p.suffix=='.npz':
        md=load(p.parent/'meta.json')
        state=md['state_id'];run=md['array_id'];rep=md['replica']
    else:
        state=p.stem if 'md_triple' in row['source'] else p.parent.parent.name+'/'+p.parent.name
        run='A' if 'md_triple' in row['source'] else 'B'
        rep=1
    dest=norm/(h+'.csv.gz')
    with np.load(CACHE/(h+'.npz')) as a:
        if not dest.exists():
            tab=pd.DataFrame(dict(run_id=run,state_id=state,replica=rep,stage='production',step=a['step'].astype(int),time_fs=a['step'].astype(int),N=n,N_i=row['counts'],T_K=a['T'],Epot_eV=a['Epot'],Ekin_eV=a['Ekin'],V_A3=a['V'],p_bar=a['p'],p0_bar=row['p0'],O=a['O'],H_ext=a['H'],H_inst=a['Hi']))
            if 'p_conf' in a:
                tab['p_conf_bar']=a['p_conf']
                for name,v in zip(['xx','yy','zz','yz','xz','xy'],a['stress']):tab['stress_'+name+'_eV_A3']=v
            tab.to_csv(dest,index=False,compression={'method':'gzip','compresslevel':1,'mtime':0})
        rec.append(dict(source=row['source'],sha256=h,state=state,run=run,rep=rep,canonical_file=dest.name,canonical_sha=sha(dest),grid='index*100 inferred' if p.suffix=='.traj' else 'logged step'))
        if p.suffix!='.traj':continue
        y=a['p']; z=a['T']
        pc=block(y,50)[0];tc=block(z,50)[0]
        alerts.append(dict(state=state,run=run,p_bar=y.mean(),T_K=z.mean(),SE_p_5ps=pc,SE_T_5ps=tc,off_p_gt_3SE=abs(y.mean()-1)>3*pc,cor_p_T=np.corrcoef(y,z)[0,1],delta_split_p=block(y,50)[1],delta_split_H=block(a['H'],50)[1],O_sparse0=a['O'][::2].mean(),O_sparse1=a['O'][1::2].mean(),O=a['O'].mean(),H=a['H'].mean(),phase=row['phase_qc']))
        # Total RDF for pure references and flagged controls, no ad hoc shell selection.
        if len(row['counts'].split())>1 and row['phase_qc']!='suspect':continue
        edges=np.arange(0.,6.01,.05);vol=4*np.pi/3*np.diff(edges**3)
        with ulm.open(str(p)) as tr:
            for start in (0,100,200):
                vals=[]
                for k in range(start,start+100,20):
                    fr=tr[k];cell=np.array(fr.cell);L=np.diag(cell)
                    assert np.allclose(cell,np.diag(L)) and L.min()>12
                    tree=cKDTree((fr.positions%L)%L,boxsize=L)
                    pairs=tree.sparse_distance_matrix(tree,6,output_type='ndarray')
                    vals.append(np.histogram(pairs['v'][pairs['i']!=pairs['j']],edges)[0]*np.prod(L)/(n*(n-1)*vol))
                rd.extend(dict(run=run,state=state,first_ps=start/10,r_A=x,g=v) for x,v in zip((edges[1:]+edges[:-1])/2,np.mean(vals,axis=0)))
save('canonical_index',rec);save('pressure_checks',alerts);save('rdf',rd)
print('Summary',len(rec),len(tab) if isinstance(tab,list) else len(alerts))
