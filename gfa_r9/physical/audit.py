"""Offline calculations from derived local checks and the R9 union. Python 3.10+."""
from pathlib import Path
from itertools import combinations
from statistics import fmean
from collections import Counter
import argparse,sys,math,csv,hashlib

HERE=Path(__file__).resolve().parent
PINS={
'files':'8832B4063CB7C024A43B6F33FC17AE2431E09AB34E8C693EFA11333B8C3AB3AD',
'grids':'3E01A67DE88A32048E0229D1392F1F4AD6473C6F6FAA88F8FE9968202D53CD4B',
'neighbors':'A7BDD5A30D565DE2013FFFCC6AF0DAB3921D167CC35B4AFDC317368CAA137E04',
'phs':'E11458D425D83F0B3A832059CD4B9D3552C029553DEA624C7BBF10FBECFF323F',
'r9':'182DAF7208441B2DDC35D19251CA04262C7EC9BB8F6D072B5E46A5BCD2CF199C'}
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as file:return list(csv.DictReader(file))
def require(ok,name):
    if not ok:raise ValueError(name)
def eq(a,b):
    require(abs(float(a)-float(b))<2e-9,(a,b))
def load(name):
    src=HERE/'inputs'/(name+'.csv')
    require(hashlib.sha256(src.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==PINS[name],name)
    return read(src)
def sign(d):return 0 if abs(d)<=1e-9 else 1 if d>0 else -1
def stats(obs,y,v):
    pairs=[(a,b) for a,b in combinations(obs,2) if y[a]!=y[b]]
    c=fmean(.5+.5*sign(v[a]-v[b])*sign(y[a]-y[b]) for a,b in pairs)
    cut=sorted(v[i] for i in obs)[-2]
    above={i for i in obs if v[i]>cut+1e-9}
    best=[max(y[a],y[b]) for a,b in combinations(obs,2) if above<={a,b} and min(v[a],v[b])>=cut-1e-9]
    return dict(C=c,hit2=best.count(max(y[i] for i in obs))/len(best),best2=fmean(best))
def main(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    if not verify:out.mkdir(parents=True,exist_ok=True)
    def emit(key,data):make_csv(out/(key+'.csv'),data,verify)
    files=load('files')
    require(Counter(t['stage'] for t in files)=={'lit01':1,'lit03':14}
            and all(t['identical']=='True' for t in files),'frozen')
    source={(t['stage'],t['table']):t['sha256'] for t in read(root/'evidence/inputs/sources.csv')}
    for t in files:
        k=t['stage'],t['table']
        if k in source:require(source[k]==t['sha256'],k)
    phs=load('phs')
    base={r['table']:r for r in phs if r['xi']=='0.64' and r['heats']=='default'}
    require(sum(int(t['n']) for t in base.values())==88 and len(base)==9,'primary examples')
    require(int(base['R3']['below_001'])==15 and int(base['V1']['below_001'])==16,'PHS')
    detail=[]
    for r in phs:
        norm=base[r['table']]
        detail.append(dict(table=r['table'],heats=r['heats'],xi=r['xi'],n=r['n'],
            error_factor=float(r['mae'])/float(norm['mae']),below_001=int(r['below_001'])))
    emit('sensitivity',detail)
    neighbors=load('neighbors')
    local=[];grids=load('grids')
    for method in ('Table1','Miedema'):
        sel=[r for r in neighbors if r['method']==method]
        require(len(sel)==13,'neighbors')
        def gamma(r):return float(r['negHam'])/float(r['den'])
        def offset(r):return float(r['margin'])-(1.5*float(r['Cu'])-2.5*float(r['Y']))/100
        ref=sel[0]
        require([float(ref[k]) for k in ('Al','Cu','Y')]==[72,10,18],method)
        eq(gamma(ref),4.12449270624 if method=='Table1' else 2.75695523162)
        for t in sel:
            eq(sum(float(t[k]) for k in ('Al','Cu','Y')),100)
            require(min(float(t[k]) for k in ('margin','den'))>0,'domain')
            delta=gamma(t)-gamma(ref)
            fixed=t['Cu']==ref['Cu']
            # Holding Cu fixed makes E_sigma(Zbar) common if Z(Al)=Z(Y) and the branch stays fixed.
            diff=offset(t)-offset(ref) if fixed and method=='Table1' else None
            local.append(dict(method=method,Al=t['Al'],Cu=t['Cu'],Y=t['Y'],gamma=gamma(t),
                         delta_gamma=delta,exclusion_term_max=-float(t['margin']),
                         fixed_Cu_delta_corrected_margin=diff))
        subset=[t for t in grids if t['method']==method]
        require([float(t['step_pct']) for t in subset]==[2,1,.5,.25,.1],'steps')
        for t in subset:
            n=round(100/float(t['step_pct']))
            eq(t['interior'],(n-1)*(n-2)//2)
            eq(t['ref_gamma'],gamma(ref))
            eq(sum(float(t['peak_'+k]) for k in ('Al','Cu','Y')),100)
            require(1<int(t['rank'])<=int(t['admitted'])<=int(t['interior'])
                    and float(t['min_den'])>3 and float(t['peak_gamma'])>gamma(ref),'W14 peak')
            if method=='Table1':eq(t['peak_Cu'],t['step_pct'])
    witness=next(t for t in local if t['method']=='Table1' and t['Cu']=='10' and t['Y']=='18.1')
    require(witness['delta_gamma']>0 and witness['fixed_Cu_delta_corrected_margin']>0,'witness')
    emit('local',local)
    labels={t['obs_id']:t for t in read(root/'results/labels.csv')}
    raw={t['obs_id']:t for t in load('r9')}
    require(set(labels)==set(raw) and len(raw)==120,'R9')
    systems=sorted({t['system'] for t in labels.values()})
    ids={s:sorted(i for i,t in labels.items() if t['system']==s) for s in systems}
    y={i:float(t['low']) for i,t in labels.items()}
    scores={}
    for t in read(root/'all_rounds/predictions.csv'):
        if t['variant']=='strict' and t['score']!='':
            scores.setdefault(t['model_id'],{})[t['obs_id']]=float(t['score'])
    orig={(t['model_id'],t['system']):t for t in read(root/'all_rounds/by_system.csv') if t['variant']=='strict'}
    cross=[f'{radius}_{h}_{x}' for radius in ('atom','lee') for h in ('eq','gal') for x in (60,64,68)]
    for k in cross+['KIM']:scores[k]={i:float(t[k]) for i,t in raw.items() if t[k]}
    scores['KIM_mask']={i:int(a>.1) for i,a in scores['KIM'].items()}
    scores['GFR']={i:int(a>0) for i,a in scores['W14_margin'].items()}
    for i,t in raw.items():
        require(t['system']==labels[i]['system'] and float(t['den'])>0,i)
        eq(scores['lee_gal_64'][i],scores['PHS_Gallego'][i])
        eq(scores['atom_gal_64'][i],scores['PHS_Bhatt_Gallego'][i])
        for k,lower,m in [('lee_gal_64',.9,'PHS_Gallego_gate'),('atom_eq_64',.8,'PHS_Bhatt_gate')]:
            x=[float(labels[i][f'x{j}']) for j in range(1,4)]
            s=-sum(a*math.log(a) for a in x)
            eq(max(scores[k][i],0) if lower<=s<=1 else 0,scores[m][i])
        require((i in scores['W14_gamma'])==bool(scores['GFR'][i]),'GFR coverage')
        if scores['GFR'][i]:eq(scores['W14_gamma'][i],scores['W14_negHam'][i]/float(t['den']))
    groups={m:[s for s in systems if all(i in scores[m] for i in ids[s])]
            for m in ('H','W14_gamma','G20','H15')}
    require(list(map(len,groups.values()))==[9,8,6,1],'coverage')
    controls=['H','D05_Ward','W14_margin','W14_negHam','APE_mean','APE_cluster','LMF15_dev','LMF15_mask']
    choices={'H':controls+['GFR','PHS','PHSS_Gallego','PHS_Bhatt_gate','PHS_Gallego_gate']+cross,
             'W14_gamma':controls+['W14_gamma'],'G20':controls+['G20','G20_mask'],
             'H15':controls+['H15','KIM','KIM_mask']}
    summary=[];bysystem=[]
    for key,methods in choices.items():
        subset=groups[key]
        for m in methods:
            block=[]
            for s in subset:
                row=stats(ids[s],y,scores[m])
                if (m,s) in orig:
                    for field,v in row.items():eq(v,orig[m,s][field])
                bysystem.append(dict(panel=key,method=m,system=s,n=len(ids[s]),**row))
                block.append(row)
            summary.append(dict(panel=key,method=m,systems=len(block),n=sum(len(ids[s]) for s in subset),
                                **{f:fmean(r[f] for r in block) for f in block[0]}))
    emit('by_system',bysystem)
    emit('summary',summary)
    flips=[]
    tests=[(key[:-2]+'64',key) for key in cross if not key.endswith('64')]
    tests+=[('PHS','atom_eq_64'),('atom_eq_64','atom_gal_64'),('atom_eq_64','lee_eq_64'),
            ('atom_gal_64','lee_gal_64'),('lee_eq_64','lee_gal_64'),('lee_gal_64','PHSS_Gallego'),
            ('W14_margin','W14_gamma'),('W14_margin','W14_negHam'),('W14_negHam','W14_gamma')]
    for a,b in tests:
        v,z=scores[a],scores[b]
        subset=[s for s in systems if all(i in v and i in z for i in ids[s])]
        pairs=[(i,j) for s in subset for i,j in combinations(ids[s],2) if y[i]!=y[j]]
        ranks=[(sign(v[i]-v[j]),sign(z[i]-z[j])) for i,j in pairs]
        flips.append(dict(before=a,after=b,systems=len(subset),pairs=len(pairs),reversed=sum(u*w<0 for u,w in ranks),
                          tie_change=sum((u==0)!=(w==0) for u,w in ranks),
                          changed_best2=sum(stats(ids[s],y,v)['best2']!=stats(ids[s],y,z)['best2'] for s in subset)))
    emit('contrast',flips)
    masks=[];selection=[]
    for m in ['GFR','G20_mask','LMF15_mask','KIM_mask','PHS_Gallego_gate','PHS_Bhatt_gate']:
        obs=scores[m]
        mask={i for i,v in obs.items() if v>0}
        block=[]
        for s in systems:
            if not set(ids[s])<=obs.keys():continue
            admitted=[i for i in ids[s] if i in mask]
            winner=max(y[i] for i in ids[s])
            filled=stats(ids[s],y,obs)['hit2']
            if len(admitted)>=2:
                # All eligible scores are strictly above the scores of ineligible candidates.
                require(min(obs[i] for i in admitted)>1e-9,'gate boundary')
                strict=filled
            else:strict=float(any(y[i]==winner for i in admitted))
            random=fmean(max(y[i],y[j])==winner for i,j in combinations(ids[s],2))
            item=dict(mask=m,system=s,n=len(ids[s]),inside=len(admitted),
                      used_slots=min(len(admitted),2),hit_no_fill=strict,hit_fill=filled,hit_random=random)
            block.append(item)
            selection.append(item)
        masks.append(dict(mask=m,n=len(obs),inside=len(mask),available_ge5=sum(y[i]>=5 for i in obs),
                         retained_ge5=sum(y[i]>=5 for i in mask),
                         empty=sum(r['inside']==0 for r in block),used_slots=sum(r['used_slots'] for r in block),
                         hit_no_fill=fmean(r['hit_no_fill'] for r in block),hit_fill=fmean(r['hit_fill'] for r in block),
                         hit_random=fmean(r['hit_random'] for r in block),
                         available_maxima=sum(bool(set(ids[s])<=obs.keys()) for s in systems),
                         retained_maxima=sum(any(i in mask and y[i]==max(y[j] for j in ids[s]) for i in ids[s])
                             for s in systems if set(ids[s])<=obs.keys())))
    emit('masks',masks)
    emit('selection',selection)
    print('OK | 15 physical files, 88 PHS records, 10 Wang grids,',len(summary),'matched summaries')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=HERE.parent)
    parser.add_argument('--out',type=Path,default=HERE/'tables')
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    main(args.root.resolve(),args.out.resolve(),args.check)
