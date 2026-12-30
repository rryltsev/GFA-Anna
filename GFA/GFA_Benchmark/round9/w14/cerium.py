"""Reconcile three series and bound a purely diagnostic, interval-only ranking."""
from .draft import *
from datetime import datetime,timezone
def lock(register=False):
 p=D/'cerium.json';q=p.with_suffix('.sha256')
 if register:
    assert not p.exists()
    paths=[P('expansion/rare/patent.tsv'),D/'rare/Ce_review.csv',D/'rare/Ce_patent.csv',D/'rare/Ce_fig3a.csv',D/'rare/CeReviewCN2.pdf',D/'rare/CN102534434A.pdf',D/'rare/Ce1.jpg',D/'rare/Ce3.jpg',M/'supp/4691_mmc1.xlsx',D/'Сверка_Ce.csv',D/'cerium.py',B/'predictions.csv',D/'draft.py']
    p.write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),status='After R8 outcomes and publication comparison, before enumerating weak orders. Diagnostic only, no model selection or re-fit. For the eight Xu compositions only, assume success at size d implies critical size >=d, failure implies strictly <d, monotone. Include all possible ties and orderings for unknown continuous upper limits. Count admissible orders for bookkeeping, NOT as probabilities. Re-use fixed OOF scores. No new independent Dmax. No patent measurement substituted.',hashes={t.as_posix():sha(t)for t in paths}),indent=2),encoding='utf8')
    q.write_text(sha(p),encoding='ascii')
 assert q.read_text()==sha(p)
 for k,v in js(p)['hashes'].items():assert sha(k)==v
def thermal(rec=False):
 q=rows(D/'rare/Ce_patent.csv')
 previous={v['formula']:v for v in rows('expansion/rare/patent.tsv','\t')}
 summary={t['Состав']:list(t.values()) for t in rows(D/'Сверка_Ce.csv',';')}
 assert len(q)==len(previous)==len(summary)==9 and sha(D/'rare/CN102534434A.pdf')==sha('expansion/rare/CN102534434A.pdf')
 out=[]
 for v in q:
    c=v['formula'];a=previous[c];w=summary[c]
    assert all(v[k]==a[u] for k,u in [('Tg_K','Tg'),('Tx_K','Tx'),('Tl_K','Tl'),('Dmm','Dmm')])
    assert int(v['Tx_K'])-int(v['Tg_K'])==int(v['delta_Tx_K'])
    out.append([c,w[1],v['example'],v['Dmm'],v['diameter_on_XRD_mm'],w[2],w[7],v['Tg_K'],w[3],w[8],v['Tx_K'],w[5],w[9],v['Tl_K'],w[10]])
 assert [t[0]for t in out if t[3]!=t[5]]==['Ce70Ga8.5Cu21.5','Ce70Ga4Cu26']
 assert [t[0]for t in out if t[4]and t[3]!=t[4]]==['Ce70Ga12Cu18']
 assert [t[0]for t in out if t[10]!=t[11]]==['Ce70Ga8.5Cu21.5','Ce70Ga13Cu17','Ce70Ga15Cu15']
 save('Ce_источники.csv',['Состав','obs_id','Пример','D патент','Ø XRD патент','D обзор','D 4691','Tg патент','Tg обзор','Tg 4691','Tx патент','Tg+ΔTx обзор','Tx 4691','Tl патент','Tl 4691'],out,rec,';')
def orders(pending,less):
 # Each class contains a nonempty subset of the current minima. Half-open
 # intervals give an interval order. The running maximum of lower limits
 # stays below each current upper endpoint in any weak extension.
 if not pending:yield ();return
 allowed=sorted(i for i in pending if not less[i]&pending)
 for n in range(1,len(allowed)+1):
    for group in combinations(allowed,n):
        for tail in orders(pending-set(group),less):yield (group,)+tail
def ranges(rec=False):
 lab=rows(D/'rare/Ce_fig3a.csv')
 g={r['formula']:r for r in rows(B/'predictions.csv') if r['system']=='Ce-Cu-Ga'}
 x=[int(t['Ga_at_pct'])for t in lab];lo=[int(t['Dmm'])for t in lab]
 assert x==[4,6,8,10,11,12,13,15]and lo==[3,10,10,10,8,8,3,2]
 hi=[4,math.inf,14,math.inf,math.inf,math.inf,math.inf,3]
 a=range(8);less={j:{i for i in a if hi[i]<=lo[j]}for j in a}
 paths=[(i,j) for j in a for i in less[j]]
 assert len(paths)==12
 methods=['W','negP','H','RF','structural_core']
 fixed={m:[F(g[v['formula']][m])for v in lab]for m in methods}
 credit={};hit={}
 for m,z in fixed.items():
    eps=F('1e-9');lim=sorted(z)[-2]
    certain={i for i in a if z[i]>lim+eps};tie={i for i in a if abs(z[i]-lim)<=eps}
    sel=[certain|set(r) for r in combinations(tie,2-len(certain))]
    hit[m]={k:F(sum(bool(v.intersection(k))for v in sel),len(sel)) for n in range(1,9)for k in combinations(a,n)}
    credit[m]={(i,j):2 if z[i]+eps<z[j]else int(abs(z[i]-z[j])<=eps)for i in a for j in a}
 count=collections.Counter();best=collections.Counter();out=[];z0={};ex={}
 def record(m,col,val,proof):
    for direction in [-1,1]:
        k=m,col,direction
        if k not in z0 or (val-z0[k])*direction>0:z0[k]=val;ex[k]=proof
 for listing in orders(set(a),less):
    d={i:t for t,u in enumerate(listing)for i in u}
    # Construct a witness, leaving a strictly positive gap before every finite endpoint.
    r={};threshold=0
    for u in listing:
        threshold=max(threshold,max(lo[i]for i in u))
        for i in u:r[i]=threshold+d[i]/10;assert lo[i]<=r[i]<hi[i]
    branch=[(i,j) for i in a for j in a if d[i]<d[j]]
    assert all(r[i]<r[j]for i,j in branch) and set(paths).issubset(branch)
    k=len(branch);count[k]+=1;best[listing[-1]]+=1
    for m in methods:
        score=F(sum(credit[m][t]for t in branch),2*k)
        record(m,'C',score,listing);record(m,'hit2',hit[m][listing[-1]],listing)
 assert tuple(sorted({i for ids in best for i in ids}))==(1,2,3,4,5,6)
 for m in methods:
    base=metrics(lo,fixed[m]);xrd=F(sum(credit[m][ij]for ij in paths),2*len(paths))
    out.append([m,base[0],fmt(base[4]),fmt(base[5]),len(paths),fmt(xrd),*[fmt(z0[m,c,d])for c in ['C','hit2']for d in (-1,1)]])
 def encode(v):return '<'.join('='.join(str(x[i])for i in group)for group in v)
 save('Ce_orders.csv','method n_pairs_fig C_fig Hit2_fig n_pairs_XRD C_XRD C_min C_max hit_min hit_max',out,rec)
 save('Ce_proofs.csv','method metric direction exact ordered_Ga_percent',[[m,c,d,v,encode(ex[m,c,d])]for(m,c,d),v in z0.items()],rec)
 save('Ce_counts.csv','pairs possible_orders',sorted(count.items()),rec)
 print('Feasible weak orders',sum(count.values()),'distinct leaders sets',len(best),'strict pairs',min(count),max(count))
def main(rec=False):
 lock();thermal(rec);ranges(rec)
if __name__=='__main__':
 if '--register'in sys.argv:lock(True)
 else:main('--record'in sys.argv)
