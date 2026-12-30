"""Open secondary index searches. This is not a new source of equilibrium phases."""
from coverage import *
import pyarrow.parquet as pq
import html
from fractions import Fraction as Q
def norm(formula):
    e=re.findall(r'([A-Z][a-z]?)([0-9.]+)?',formula)
    assert ''.join(x+n for x,n in e)==formula,formula
    assert len({x for x,n in e})==len(e)
    z={x:Q(n or '1') for x,n in e}; den=sum(z.values())
    return tuple(sorted(z)),list(z[i]/den for i in sorted(z))
def convert(b):return '-'.join(b)
def pairs(s):return list(combinations(s.split('-'),2))
edges=sorted(set(q for s in systems for q in pairs(s)))
def mpds():
    path=D/'MPDS24.json'
    payload=path.read_bytes()
    index=json.loads((D/'MPDS24_dir.json').read_text(encoding='utf-8'))
    info=next(a for a in index if a['name']=='binaries.json')
    assert info['size']==len(payload)
    data=json.loads(payload)
    assert len(data)==13691
    known={k:set() for k in edges}
    for r in rows(D/'../../w13/phase_sites.csv'):
        if r['mode']!='core':continue
        edge,p=norm(r['phase'])
        if len(edge)==2: known[edge].add(r['phase'])
    out=[]; catalog={}
    for e in edges:
        ds=sorted(known[e])
        sy='|'.join(s for s in systems if e in pairs(s))
        got=defaultdict(list)
        for r in data:
            form=r['formula']['short']
            if tuple(sorted(set(re.findall(r'[A-Z][a-z]?',form))))!=e:continue
            e2,(x,y)=norm(form)
            assert e2==e
            got[x].append(r)
            k=min(ds,key=lambda f:abs(norm(f)[1][0]-x))
            diff=abs(norm(k)[1][0]-x)
            out.append([convert(e),sy,r['id'],form,float(x),float(y),r['spg'],r['pearson'],r['articles'],r['entries'],r['formula']['full'],k,round(100*float(diff),7),int(diff==0)])
        both=[k for k in ds if norm(k)[1][0] in got]
        missing=[k for k in ds if k not in both]
        others=['|'.join(sorted(set(v['formula']['short'] for v in vals))) for x,vals in got.items() if x not in {norm(k)[1][0] for k in ds}]
        catalog[convert(e)]=[convert(e),sy,len(ds),sum(map(len,got.values())),len(got),len(both),' '.join(missing),' '.join(others)]
    save('binary_index.csv','edge systems url formula x1 x2 space_group pearson papers entries label closest_core delta_x1_pp exact',out)
    save('edge_summary.csv','edge systems core_formulas MPDS_records MPDS_nominal exact_core unmatched_core unmatched_MPDS',catalog.values())
    print('Edges',len(edges),'MPDS entries',len(out),'unique',sum(k[4] for k in catalog.values()),'R8 coords',sum(k[2] for k in catalog.values()),'exact',sum(k[5] for k in catalog.values()))
    return catalog
# Screen references by assigned systems or by chemical element strings.
# Case matters for symbols C, B, Co, Ho, La, etc. English names can be lower case.
def orchid(catalog):
    names={'Ag':'silver','Mg':'magnesium','Yb':'ytterbium','Zn':'zinc','Al':'alumini?um','C':'carbon','La':'lanthanum','Ho':'holmium','Co':'cobalt','W':'tungsten|wolfram','B':'boron','Pd':'palladium','Ca':'calcium','Ce':'cerium','Cu':'copper','Ga':'gallium'}
    raw=pq.read_table(D/'orchid_papers.parquet',columns=['id','key','title','doi','systems','year','roles','citation'],use_threads=False).to_pylist()
    info=json.loads((D/'orchid_index.json').read_bytes())
    assert len(raw)==info['counts']['papers']
    refs=[];candidate=[]; allsys=Counter()
    def strip(t):return html.unescape(re.sub('<[^>]*>','',t or ''))
    def chem(t):
        y=set(re.findall(r'(?<![a-zA-Z])[A-Z][a-z]?(?![a-z])',t))
        for w in re.findall(r'(?<![a-zA-Z])(?:[A-Z][a-z]?[0-9.]*){2,}(?![a-z])',t):
            y.update(re.findall(r'[A-Z][a-z]?',w))
        for k,n in names.items():
            if re.search(r'\b(?:'+n+r')\b',t,re.I):y.add(k)
            if len(k)>1 and re.search(r'\b'+k.upper()+r'\b',t):y.add(k)
        return y
    for x in raw:
        sy={frozenset(name.upper().split('-')) for name in (x['systems'] or '').split(';')}
        title=strip(x['title'])
        terms=chem(title); uri='https://data.orchid-project.org/v2026.10.1/bibliography/pages/papers/'+x['key']+'.html'
        result=[x['year'],x['doi'],title,uri,x['systems'],x['roles']]
        for s in systems:
            comp=frozenset(s.upper().split('-'))
            exact=comp in sy
            sup=any(comp<=k for k in sy)
            words=set(s.split('-'))<=terms
            if exact or sup or words:
                candidate.append([s,int(exact),int(sup),int(words),*result])
        for edge in edges:
            if frozenset(q.upper() for q in edge) in sy:
                refs.append([convert(edge),*result]);allsys[convert(edge)]+=1
    save('orchid_candidates.csv','system exact_tag contains_tag title_hit year doi title catalog metadata_tags roles',candidate)
    save('orchid_binary.csv','edge year doi title catalog metadata_tags roles',refs)
    print('bibliography',len(raw),'candidates',len(candidate),'exact',sum(t[1] for t in candidate),'binary_refs',len(refs),'binary_edges',len(allsys))
    print('candidates',[(r[0],r[5],r[6][:105]) for r in candidate][:15])
    print('unmapped',sorted(set(catalog)-set(allsys)))
if __name__=='__main__':orchid(mpds())
