"""Double-check duplicate phase labels and reachable limiting configurations.
The interior probes are actual feasible compositions, not just score probes.
"""
from independent import *
def novelty():
    r8=read('../../../round8/phase_points.csv')
    core=read('../../w12/B-Co-W_fixed.csv',';')
    rows=[]
    for system,file in [('Ce-Cu-Ga','COD_Ce-Cu-Ga.csv'),('Cu-Mg-Yb','COD_Cu-Mg-Yb.csv'),('Cu-Mg-Yb','COD_Cu-Yb.csv'),('B-Co-W','COD_CoWB.csv')]:
        if system=='B-Co-W':
            d={r['Фаза']:np.array([float(r[k]) for k in ('B','Co','W')]) for r in core}
        else:
            d={r['formula']:np.array([float(r[k]) for k in ('x1','x2','x3')]) for r in r8 if r['system']==system}
        assert all(max(abs(frac(k,system)-v))<1.e-9 for k,v in d.items())
        if file=='COD_Cu-Yb.csv':
            fb=read('../../w03/phase/replacement.csv')[0]['formula']
            assert fb=='YbCu6.5';d[fb]=frac(fb,system)
        entries=read(file); seen=set()
        for a in entries:
            name=re.sub(r'[\s-]','',a['formula']); c=frac(name,system)
            diff={key:100*sum(abs(v-c)) for key,v in d.items()}
            best=min(diff,key=diff.get)
            same=diff[best]<1.e-8
            if file=='COD_Ce-Cu-Ga.csv':assert same and c[0]<=.2
            if file=='COD_Cu-Yb.csv':assert same or best=='YbCu6.5'
            if system=='B-Co-W':assert same or name=='B3CoW3'
            rows.append([system,a['file'],name,*c.round(12),best,same,round(diff[best],7),a['title'],a['doi'],file,url(file)])
            seen.add(tuple(c.round(12)))
        assert (len(entries),len(seen))=={'COD_Ce-Cu-Ga.csv':(6,4),'COD_Cu-Mg-Yb.csv':(0,0),'COD_Cu-Yb.csv':(6,4),'COD_CoWB.csv':(4,4)}[file]
    save('novelty.csv','system COD formula x1 x2 x3 closest_old nominal_duplicate change_L1_pp title DOI file URL',rows)
def witnesses():
    # Check that the same arbitrary phase p suffices for each proposed z.
    # The second centre is immaterial by the dominance argument in independent.py.
    rows=[]
    for t in read('bounds_audit.csv'):
        name=t['set']; fixed=[coords(k) for k in sets[name]]
        left=extremum(fixed,0);right=extremum(fixed,1)
        cuts=[left]+[Dec(t)/100 for t in range(101) if left<Dec(t)/100<right]+[right]
        support=sorted(cuts+[(u+v)/2 for u,v in zip(cuts,cuts[1:])])
        values=[]
        for w in support:
            i,j=cut(fixed,w); b=(i+j)/2
            z=(b,1-w-b,w); p=tuple((u-m*v)/f for u,v in zip(h,z))
            balance(fixed,w)
            # Verify ranking directly by half-L1 from every observed composition.
            d=[sum(abs(Dec(v)/100-g) for v,g in zip(r[:3],z))/2 for r in sample]
            hgap=[Dec(r[1])/100-z[1]+max(Dec(0),Dec(r[2])/100-z[2]) for r in sample]
            assert all(abs(u-v)<Dec('1e-34') for u,v in zip(d,hgap))
            losses=0
            for k,l in itertools.combinations(range(len(sample)),2):
                y=sample[k][3]-sample[l][3]
                if y==0:continue
                delta=d[k]-d[l]
                losses+=(1 if abs(delta)<Dec('1e-30') else (2 if delta*y>0 else 0))
            cond='limit' if w in (left,right) else ('knot' if w in cuts else 'inside')
            tau=int(200*w) if cond=='knot' else 2*int(100*w)+1
            count,c,hit=perf(tau,sample)
            assert abs(1-losses/(2*count)-c)<1.e-12
            values.append((c,hit))
            # Preserve the exponent when a limiting component vanishes.
            serial=[str(v) for v in (*z,*p)]
            assert list(map(Dec,serial))==list((*z,*p))
            rows.append([name,cond,*serial,count,c,hit])
        assert max(i for i,j in values)==float(t['Cmax'])
        assert max(j for i,j in values)==float(t['hit_max'])
    save('witnesses.csv','set position z_B z_Co z_W p_B p_Co p_W comparisons C Hit2',rows)
    print('Realizable witnesses:',len(rows))
if __name__=='__main__':
    novelty()
    witnesses()
