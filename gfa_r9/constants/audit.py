"""Sensitivity of 14 physical scores to radii, pair heats and printed composition."""
import argparse,sys,math
from collections import defaultdict,Counter
from fractions import Fraction
from statistics import fmean
from hashlib import sha256
from itertools import combinations,permutations
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from collect import read,check,CU,BC,YB,MODEL,matrix,SCENARIOS
HASH={
'centres':'50709790D5FC80FBB0863F2C00084A4F5FF2EC1C4696E1EB3D80BBC98F38D2BD',
'registry':'1EA6E2A2D5A686B4B810C2A1BFFD8ED55ED3D29CA1A8861EF718D0A12C84DFBB',
'scores':'4928B627716A70D853312BB26460908C3BAB805CCF4F37DE0016784C332D7E90'}
def load(name):
    p=HERE/'inputs'/(name+'.csv')
    check(sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==HASH[name],name)
    return read(p)
def eq(a,b):
    check(abs(float(a)-float(b))<1e-9,(a,b))
def tv(x,y):return 50*sum(abs(a-b) for a,b in zip(x,y))
def sign(x):return 0 if abs(x)<=1e-9 else (1 if x>0 else -1)
def metric(y,p):
    pairs=list(combinations(range(len(y)),2))
    order=[sign(p[i]-p[j])*sign(y[i]-y[j]) for i,j in pairs if y[i]!=y[j]]
    cut=sorted(p)[-2]
    need={i for i,v in enumerate(p) if v>cut+1e-9}
    top={(i,j) for i,j in pairs if need<={i,j} and min(p[i],p[j])>=cut-1e-9}
    results=[max(y[i],y[j]) for i,j in sorted(top)]
    return dict(C=fmean(.5+.5*z for z in order),hit2=results.count(max(y))/len(results),
                best2=fmean(results)),order,top
def main(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    if not verify:out.mkdir(exist_ok=True,parents=True)
    def emit(name,rows):make_csv(out/(name+'.csv'),rows,verify)
    group=defaultdict(list)
    for r in read(root/'results/labels.csv'):group[r['system']].append(r)
    systems=sorted(group)
    reg={r['record']:int(r['rows']) for r in load('registry')}
    check(reg['reviewed']==reg['accepted']+reg['missing_diameter']+reg['bad_sum']==32,'registry')
    check(len(group[CU])==reg['accepted']==28 and len(systems)==9,'R9')
    target=next(t for t in group[CU] if t['formula']=='Mg40.8Cu36.4Yb22.9')
    check(float(target['low'])==3.5 and target['key']==CU+'|4/11|408/1001|229/1001','leader')
    check(all(r['formula'] not in ('Mg40.8Cu36.36Yb22.9','Cu40.4Mg27.3Yb31.8') for r in group[CU]),'no additions')
    rounded={'Mg45.5Cu36.4Yb18.2','Mg40.8Cu36.4Yb22.9','Mg36.4Cu27.3Yb36.4'}
    check({r['formula'] for r in group[CU]}>=rounded and len(rounded)==reg['rounded_100_1'],'rounding')
    nominal=[]
    for loc,values,status in [('T1.8',('36.4','40.8','22.9'),'retained'),
                              ('text',('36.36','40.8','22.9'),'sensitivity_only'),
                              ('T2.6',('40.4','27.3','31.8'),'excluded')]:
        x=list(map(Fraction,values))
        tol=sum(Fraction(1,2*10**len(k.split('.')[1])) for k in values)
        ok=abs(sum(x)-100)<=tol
        check(ok==(status!='excluded'),loc)
        frac=[float(a/sum(x)) for a in x] if ok else [None]*3
        if ok:
            for a,b in zip(matrix([target],loc)[0],frac):eq(a,b)
        nominal.append(dict(record=loc,status=status,sum_at_pct=float(sum(x)),rounding_budget=float(tol),
                            compatible=ok,Cu=frac[0],Mg=frac[1],Yb=frac[2],
                            shift_at_pct=tv(matrix([target],'native')[0],frac) if ok else None))
    leader=matrix([target],'native')[0]
    check(tuple(round(a*100,n) for a,n in zip(leader,(2,1,1)))==(36.36,40.8,22.9),'joint rounding')
    emit('nominals',nominal)
    src={(r['obs_id'],r['model_id']):r['score'] for r in read(root/'all_rounds/predictions.csv')
         if r['variant']=='strict' and r['model_id'] in MODEL}
    orig={(r['system'],r['model_id']):r for r in read(root/'all_rounds/by_system.csv') if r['variant']=='strict'}
    g20=sorted(s for s in systems if (s,'G20') in orig)
    panels=dict(native=systems,common=systems,miracle=systems,yb190=YB,yb194=YB,metalloids=BC,
                article=[CU],text=[CU],gab_heat=g20)
    check(tuple(panels)==SCENARIOS and len(g20)==6,'schemes')
    raw=load('scores')
    inputs={(r['scenario'],r['obs_id']):r for r in raw}
    check(len(inputs)==len(raw)==sum(len(group[s]) for u in panels.values() for s in u),'inputs')
    locations=defaultdict(list)
    for t in load('centres'):
        xyz=[float(t[k]) for k in ('x1','x2','x3')]
        eq(sum(xyz),1)
        check(min(xyz)>0,t)
        locations[t['scenario'],t['system'],t['model']].append(xyz)
    vectors={};measures={};details=[];total=0;leader_rows=[]
    for scenario,frame in panels.items():
        for s in frame:
            rows=group[s]
            y=[float(t['low']) for t in rows]
            points=matrix(rows,scenario)
            sample=[inputs[scenario,t['obs_id']] for t in rows]
            for m in MODEL:
                if m.startswith('G20') and s not in g20:
                    check(all(not t[m] for t in sample),'domain')
                    continue
                p=[float(t[m]) for t in sample]
                check(all(map(math.isfinite,p)) and all(t['system']==s for t in sample),'data')
                if m in ('H','W'):
                    pts=locations[scenario,s,m]
                    check(len(pts)==2,'centres')
                    for x,a in zip(points,p):eq(a,-min(tv(x,z) for z in pts))
                if m in ('negP','PHSS_Gallego'):
                    for x,a,t in zip(points,p,sample):
                        eq(a,-sum(u*math.log(u) for u in x)*float(t['PHS' if m=='negP' else 'PHS_Gallego']))
                key=scenario,s,m
                vectors[key]=p
                result,order,top=measures[key]=metric(y,p)
                if s==CU:
                    j=rows.index(target)
                    check(y[j]==max(y) and y.count(y[j])==1,'leader')
                    first=1+sum(sign(a-p[j])>0 for a in p)
                    last=len(p)-sum(sign(a-p[j])<0 for a in p)
                    has_leader=sum(j in pair for pair in top)/len(top)
                    eq(has_leader,result['hit2'])
                    leader_rows.append(dict(scenario=scenario,model=m,obs_id=target['obs_id'],score=p[j],
                                       first_rank=first,last_rank=last,possible_pairs=len(top),hit2=has_leader,
                                       best2=result['best2']))
                if scenario=='native':
                    for a,t in zip(p,rows):eq(a,src[t['obs_id'],m])
                    total+=len(rows)
                    for k,v in result.items():eq(v,orig[s,m][k])
                details.append(dict(scenario=scenario,model=m,system=s,n=len(rows),pairs=len(order),**result,
                              ties=order.count(0),allowed_pairs=len(top),
                              retained=sum(p) if m.endswith('_mask') else None))
    check(total==1620 and len(locations)==2*sum(map(len,panels.values())),'reference')
    for scenario,models in [('miracle',['APE_mean','APE_cluster']),('gab_heat',['G20','G20_mask'])]:
        for m in models:
            for s in panels[scenario]:
                for a,b in zip(vectors['native',s,m],vectors[scenario,s,m]):eq(a,b)
    check(sum(t['retained'] for t in details if t['scenario']=='common' and t['model']=='LMF15_mask')==0,'LMF')
    emit('metrics',details)
    emit('leader',leader_rows)
    controls=[('native','common'),('common','miracle'),('common','yb190'),('common','yb194'),
              ('common','metalloids'),('common','article'),('yb194','article'),('native','article'),
              ('native','text'),('common','gab_heat')]
    compare=[];summary=[];moves=[];precision=[]
    for base,test in controls:
        for model in MODEL:
            block=[]
            for s in sorted(panels[test]):
                a=(base,s,model);b=(test,s,model)
                if a not in measures or b not in measures:
                    check(model.startswith('G20') and s not in g20,(a,b))
                    continue
                (u,c,z),(v,d,w)=measures[a],measures[b]
                row=dict(base=base,test=test,model=model,system=s,n=len(group[s]),pairs=len(c),
                         reversed=sum(i*j<0 for i,j in zip(c,d)),
                         tie_change=sum((i==0)!=(j==0) for i,j in zip(c,d)),
                         top2_changed=int(z!=w),best2_changed=int(abs(u['best2']-v['best2'])>1e-9),
                         changed_scores=sum(sign(i-j)!=0 for i,j in zip(vectors[a],vectors[b])),
                         **{'base_'+k:x for k,x in u.items()},**{'test_'+k:x for k,x in v.items()})
                compare.append(row);block.append(row)
                if test=='text':
                    j=group[s].index(target)
                    check(row['changed_scores']<=1,'text change')
                    for i,t in enumerate(group[s]):
                        if i!=j:eq(vectors[a][i],vectors[b][i])
                    precision.append(dict(model=model,table=vectors[a][j],text=vectors[b][j],
                                          delta=vectors[b][j]-vectors[a][j],**{k:row[k] for k in
                                          ('reversed','tie_change','top2_changed','best2_changed')}))
                if model in ('H','W'):
                    dist=min((sum(v),max(v)) for y in permutations(locations[b])
                             for v in [[tv(x,z) for x,z in zip(locations[a],y)]])
                    moves.append(dict(base=base,test=test,model=model,system=s,mean_shift=dist[0]/2,max_shift=dist[1]))
            summary.append(dict(base=base,test=test,model=model,systems=len(block),
                                **{k:sum(r[k] for r in block) for k in ('n','pairs','reversed','tie_change',
                                   'top2_changed','best2_changed','changed_scores')},
                                **{k:fmean(r[k] for r in block) for k in
                                   ('base_C','test_C','base_hit2','test_hit2','base_best2','test_best2')}))
    check(sum(t['top2_changed'] for t in precision)==0 and sum(t['reversed'] for t in precision)==2,'precision')
    check(all(not t['changed_scores'] for t in summary if t['base']=='native' and t['test']=='common'
              and t['model'] in MODEL[:6]),'project unchanged')
    check(all(not t['changed_scores'] for t in summary if t['test']=='gab_heat'
              and t['model'] in ('delta','APE_mean','APE_cluster','PHS_Gallego','PHSS_Gallego','LMF15_dev','LMF15_mask')),
              'heat isolation')
    emit('changes',compare)
    emit('summary',summary)
    emit('centres',moves)
    emit('precision',precision)
    print('OK |',len(inputs),'rows,',total,'baseline scores,',len(details),'system metrics,',len(summary),'comparisons')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=HERE.parent)
    parser.add_argument('--out',type=Path,default=HERE/'tables')
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    main(args.root.resolve(),args.out.resolve(),args.check)
