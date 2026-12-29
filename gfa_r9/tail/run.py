"""Diameter errors and Dmax >= 5 mm on the complete fixed R9 panels. Python 3.10+."""
import argparse,csv,io,math
from pathlib import Path
from collections import defaultdict
from statistics import fmean
TH=5.
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as s:return list(csv.DictReader(s))
def rate(a,n):return a/n if n else None
def require(ok,label):
    if not ok:raise ValueError(label)
def eq(x,z):
    require(math.isclose(float(x),float(z),abs_tol=2e-12,rel_tol=2e-12),(x,z))
def errors(sub):
    e=[pred-obs for _,obs,pred in sub]
    return dict(n=len(sub),mean_y=fmean(y for _,y,_ in sub),mean_pred=fmean(t for _,_,t in sub),
                mae=fmean(map(abs,e)),bias=fmean(e),rmse=math.sqrt(fmean(v*v for v in e)),
                min_pred=min(t for _,_,t in sub),max_pred=max(t for _,_,t in sub))
def confuse(a,t):
    tp=sum(y>=TH and p>=t for _,y,p in a)
    fp=sum(y<TH and p>=t for _,y,p in a)
    fn=sum(y>=TH and p<t for _,y,p in a)
    tn=sum(y<TH and p<t for _,y,p in a)
    require(tp+fp+fn+tn==len(a),'threshold')
    return dict(tp=tp,fn=fn,fp=fp,tn=tn,sensitivity=rate(tp,tp+fn),specificity=rate(tn,tn+fp),
                precision=rate(tp,tp+fp),hits_eligible=sum(any(y>=TH and p>=t for j,y,p in a if j==s)
                for s in set(j for j,_,_ in a)))
def run(root,out,check):
    labels={r['obs_id']:r for r in read(root/'results/labels.csv')}
    require(len(labels)==120 and all(float(r['low'])==float(r['high'])>=1 and int(r['open_low'])==int(r['open_high'])==0 for r in labels.values()),'requires exact R9 targets')
    allp=root/'all_rounds'
    src=read(allp/'predictions.csv')
    metrics={(r['variant'],r['model_id']):r for r in read(allp/'summary.csv')}
    groups=defaultdict(dict)
    for r in src:
        if r['variant'] not in ('strict','blocked'):continue
        i=r['obs_id']
        v=r['variant'],r['model_id']
        require(i not in groups[v] and r['system']==labels[i]['system'],v)
        groups[v][i]=r
    tables=defaultdict(list)
    for (variant,model),rows in sorted(groups.items()):
        require(rows.keys()==labels.keys(),'panel mismatch')
        record=dict(variant=variant,model_id=model)
        nt=sum(r['status']=='ok' and bool(r['pred_mm']) for r in rows.values())
        ntp=sum(r['status']=='ok' and bool(r['p_ge5']) for r in rows.values())
        tables['coverage'].append(dict(**record,n_mm=nt,n_probability=ntp))
        if ntp==len(rows):field,threshold='p_ge5',.5
        elif nt==len(rows):field,threshold='pred_mm',TH
        else:continue
        data=[(labels[i]['system'],float(labels[i]['low']),float(rows[i][field])) for i in sorted(rows)]
        require(all(math.isfinite(x) for _,_,x in data),model)
        systems={k:[r for r in data if r[0]==k] for k in sorted(set(r[0] for r in data))}
        hi=[v for v in data if v[1]>=TH]
        large=set(v[0] for v in hi)
        require(len(large)==2 and len(hi)==9 and len(systems)==9,model)
        cm=confuse(data,threshold)
        brier=None
        if field=='p_ge5':
            require(all(0<=x<=1 for _,_,x in data),'probability')
            brier=fmean((x-int(t>=TH))**2 for _,t,x in data)
        tables['threshold'].append(dict(**record,field=field,cut=threshold,**cm,
            max_on_positives=max(p for _,_,p in hi),min_on_positives=min(p for _,_,p in hi),
            brier_micro=brier))
        for i,r in sorted(rows.items()):
            if float(labels[i]['low'])>=TH:
                tables['high_points'].append(dict(**record,system=r['system'],obs_id=i,
                    formula=labels[i]['formula'],measured_mm=labels[i]['low'],field=field,prediction=r[field],
                    above_cut=int(float(r[field])>=threshold)))
        if field!='pred_mm':continue
        for title,sub in [('lt2',[v for v in data if v[1]<2]),
                          ('2_to_lt5',[v for v in data if 2<=v[1]<TH]),
                          ('ge5',hi),('all',data)]:
            tables['bands'].append(dict(**record,band=title,**errors(sub)))
        for s,sub in systems.items():
            tables['systems'].append(dict(**record,system=s,**errors(sub),**confuse(sub,TH)))
        macro=fmean(errors(q)['mae'] for q in systems.values())
        low7=fmean(errors(q)['mae'] for k,q in systems.items() if k not in large)
        high2=fmean(errors(q)['mae'] for k,q in systems.items() if k in large)
        high_macro=fmean(errors([r for r in systems[k] if r[1]>=TH])['mae'] for k in sorted(large))
        eq(high_macro,metrics[variant,model]['mae5'])
        eq(macro,metrics[variant,model]['mae'])
        eq(macro,(low7*7+high2*2)/9)
        # Contributions use the same denominator per system as the main macro MAE.
        contrib=sum(abs(p-y)/len(systems[k]) for k,y,p in hi)/9
        rest=sum(abs(p-y)/len(systems[k]) for k,y,p in data if y<TH)/9
        eq(macro,contrib+rest)
        tables['decomposition'].append(dict(**record,mae_macro=macro,mae_micro=errors(data)['mae'],
            mae_7=low7,mae_2=high2,share_2=rate(high2*2,9*macro),
            mae_ge5_macro=high_macro,mae_ge5_micro=errors(hi)['mae'],contribution_ge5=contrib,
            contribution_lt5=rest,share_ge5=rate(contrib,macro),negative=sum(p<0 for k,y,p in data)))
    if not check:out.mkdir(exist_ok=True,parents=True)
    for n,rows in tables.items():
        f=out/(n+'.csv')
        buf=io.StringIO()
        w=csv.DictWriter(buf,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
        if check:require(f.read_bytes()==buf.getvalue().encode(),n)
        else:f.write_bytes(buf.getvalue().encode())
    print('OK', {k:len(x) for k,x in tables.items()})
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True,help='gfa_r9 folder')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--check',action='store_true')
    o=p.parse_args()
    run(o.input,o.out,o.check)
